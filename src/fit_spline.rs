//! Interpolating, chord-length cubic splines for mixed polylines.
//!
//! Derived directly from cubic interpolation's second-derivative equations;
//! no application code or third-party implementation is used here (MIT).
use crate::{
    BezierCubic, Coordinate,
    segment::{PolySeg, polyline_segments},
};

mod offset;
pub use offset::OffsetFit;
mod intersections;
mod queries;

/// Interior through-points of one polyline segment; endpoints belong to its vertices.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct SplineSegment {
    /// Ordered interior fit points, never duplicated endpoint values.
    pub fit_points: Vec<Coordinate>,
}

/// Invalid input or a bounded computation that could not meet its tolerance.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FitError {
    /// Nonfinite coordinates, duplicate consecutive points, or invalid spline slots.
    InvalidInput,
    /// Interpolation was singular or produced a nonfinite result.
    Singular,
    /// Subdivision exhausted its budget; no approximation is returned as certified.
    Limit,
    /// Offset topology cannot be repaired and certified within this fit model.
    OffsetTopology,
}
impl std::fmt::Display for FitError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::InvalidInput => "Invalid spline fit points or segment data",
            Self::Singular => "Spline interpolation failed",
            Self::Limit => "Spline tolerance could not be reached within the geometry budget",
            Self::OffsetTopology => "Spline offset would create an unresolved cusp or loop",
        })
    }
}
impl std::error::Error for FitError {}

/// Evaluated cubic spans; derived geometry, not persisted control points.
#[derive(Clone, Debug, PartialEq)]
pub struct FitSpline {
    spans: Vec<BezierCubic>,
    intervals: Vec<f64>,
}

fn finite(p: Coordinate) -> bool {
    p.x().is_finite() && p.y().is_finite()
}
fn magnitude(p: Coordinate) -> f64 {
    p.x().hypot(p.y())
}
fn unit(p: Coordinate) -> Result<Coordinate, FitError> {
    let len = magnitude(p);
    if !finite(p) || !len.is_finite() || len <= 1e-14 {
        Err(FitError::InvalidInput)
    } else {
        Ok(p / len)
    }
}

/// Thomas solve. Inputs are private validated, diagonally dominant spline equations.
fn tridiagonal(
    lower: &[f64],
    diag: &[f64],
    upper: &[f64],
    rhs: &[Coordinate],
) -> Result<Vec<Coordinate>, FitError> {
    let n = diag.len();
    let mut d = diag.to_vec();
    let mut r = rhs.to_vec();
    for i in 1..n {
        if d[i - 1].abs() < f64::MIN_POSITIVE {
            return Err(FitError::Singular);
        }
        let factor = lower[i] / d[i - 1];
        d[i] -= factor * upper[i - 1];
        let prev = r[i - 1];
        r[i] = r[i] - prev * factor;
    }
    if d[n - 1].abs() < f64::MIN_POSITIVE {
        return Err(FitError::Singular);
    }
    r[n - 1] = r[n - 1] / d[n - 1];
    for i in (0..n - 1).rev() {
        r[i] = (r[i] - r[i + 1] * upper[i]) / d[i];
    }
    if r.iter().all(|p| finite(*p)) {
        Ok(r)
    } else {
        Err(FitError::Singular)
    }
}

impl FitSpline {
    /// Solve a natural or tangent-clamped interpolant. Directions are normalized;
    /// chord-length parameters make a unit endpoint derivative scale-independent.
    /// Closed input contains each point once (no duplicate seam endpoint).
    pub fn interpolate(
        points: &[Coordinate],
        start: Option<Coordinate>,
        end: Option<Coordinate>,
        closed: bool,
    ) -> Result<Self, FitError> {
        let n = points.len();
        if n < if closed { 3 } else { 2 } || !points.iter().all(|p| finite(*p)) {
            return Err(FitError::InvalidInput);
        }
        if closed && (start.is_some() || end.is_some()) {
            return Err(FitError::InvalidInput);
        }
        let start = start.map(unit).transpose()?;
        let end = end.map(unit).transpose()?;
        let count = if closed { n } else { n - 1 };
        let scale = points
            .iter()
            .map(|p| p.x().abs().max(p.y().abs()))
            .fold(1.0, f64::max);
        let epsilon = (scale * f64::EPSILON * 8.).max(1e-12);
        if closed {
            let mut distinct = Vec::<Coordinate>::new();
            for &p in points {
                if distinct.iter().all(|q| q.distance_to(&p) > epsilon) {
                    distinct.push(p);
                    if distinct.len() == 3 {
                        break;
                    }
                }
            }
            if distinct.len() < 3 {
                return Err(FitError::InvalidInput);
            }
        }
        let h: Vec<f64> = (0..count)
            .map(|i| points[i].distance_to(&points[(i + 1) % n]))
            .collect();
        if h.iter().any(|v| !v.is_finite() || *v <= epsilon) {
            return Err(FitError::InvalidInput);
        }
        let sec: Vec<Coordinate> = (0..count)
            .map(|i| (points[(i + 1) % n] - points[i]) / h[i])
            .collect();
        let mut lower = vec![0.; n];
        let mut diag = vec![0.; n];
        let mut upper = vec![0.; n];
        let mut rhs = vec![Coordinate::default(); n];
        for i in 0..n {
            if closed || (i > 0 && i + 1 < n) {
                let prev = (i + n - 1) % n;
                let next = i % count;
                lower[i] = h[prev];
                diag[i] = 2. * (h[prev] + h[next]);
                upper[i] = h[next];
                rhs[i] = (sec[next] - sec[prev]) * 6.;
            }
        }
        let second = if closed {
            // Sherman-Morrison reduction of the cyclic tridiagonal system.
            let corner = h[n - 1];
            let gamma = -diag[0];
            diag[0] -= gamma;
            diag[n - 1] -= corner * corner / gamma;
            let x = tridiagonal(&lower, &diag, &upper, &rhs)?;
            let mut u = vec![Coordinate::default(); n];
            u[0] = Coordinate::new(gamma, gamma);
            u[n - 1] = Coordinate::new(corner, corner);
            let z = tridiagonal(&lower, &diag, &upper, &u)?;
            let divisor = 1. + z[0].x() + corner * z[n - 1].x() / gamma;
            if !divisor.is_finite() || divisor.abs() < 1e-14 {
                return Err(FitError::Singular);
            }
            let factor = (x[0] + x[n - 1] * (corner / gamma)) / divisor;
            x.iter()
                .zip(z)
                .map(|(x, z)| *x - Coordinate::new(factor.x() * z.x(), factor.y() * z.y()))
                .collect::<Vec<_>>()
        } else {
            if let Some(d) = start {
                diag[0] = 2. * h[0];
                upper[0] = h[0];
                rhs[0] = (sec[0] - d) * 6.;
            } else {
                diag[0] = 1.;
            }
            if let Some(d) = end {
                lower[n - 1] = h[n - 2];
                diag[n - 1] = 2. * h[n - 2];
                rhs[n - 1] = (d - sec[n - 2]) * 6.;
            } else {
                diag[n - 1] = 1.;
            }
            tridiagonal(&lower, &diag, &upper, &rhs)?
        };
        let spans = (0..count)
            .map(|i| {
                let j = (i + 1) % n;
                let a = points[i];
                let b = points[j];
                let da = sec[i] - (second[i] * 2. + second[j]) * (h[i] / 6.);
                let db = sec[i] + (second[i] + second[j] * 2.) * (h[i] / 6.);
                BezierCubic::new(a, a + da * (h[i] / 3.), b - db * (h[i] / 3.), b)
            })
            .collect::<Vec<_>>();
        if spans
            .iter()
            .any(|b| ![b.p0, b.p1, b.p2, b.p3].into_iter().all(finite))
        {
            return Err(FitError::Singular);
        }
        Ok(Self {
            spans,
            intervals: h,
        })
    }

    /// Exact cubic spans, including true endpoints at every through-point.
    pub fn spans(&self) -> &[BezierCubic] {
        &self.spans
    }
    /// An exact subset of consecutive spans, used to preserve segment ownership in a run.
    pub fn span_range(&self, start: usize, end: usize) -> Self {
        Self {
            spans: self.spans[start..end].to_vec(),
            intervals: self.intervals[start..end].to_vec(),
        }
    }
    /// Same curve travelled in the opposite direction.
    pub fn reversed(&self) -> Self {
        Self {
            spans: self
                .spans
                .iter()
                .rev()
                .map(|b| BezierCubic::new(b.p3, b.p2, b.p1, b.p0))
                .collect(),
            intervals: self.intervals.iter().rev().copied().collect(),
        }
    }
    fn location(&self, t: f64) -> (usize, f64) {
        let total: f64 = self.intervals.iter().sum();
        let mut remaining = t.clamp(0., 1.) * total;
        for (i, h) in self.intervals.iter().enumerate() {
            if remaining <= *h || i + 1 == self.spans.len() {
                return (i, (remaining / h).clamp(0., 1.));
            }
            remaining -= h;
        }
        (0, 0.)
    }
    /// Evaluate in normalized chord-length parameter space.
    pub fn point_at(&self, t: f64) -> Coordinate {
        let (i, u) = self.location(t);
        self.spans[i].at(u)
    }
    /// Derivative with respect to total chord-length (direction is independent of run length).
    pub fn derivative(&self, t: f64) -> Coordinate {
        let (i, u) = self.location(t);
        derivative(self.spans[i], u) / self.intervals[i]
    }
    /// Exact axis-aligned bounds from each cubic's derivative roots.
    pub fn bounds(&self) -> (Coordinate, Coordinate) {
        let mut low = self.spans[0].p0;
        let mut high = low;
        for b in &self.spans {
            let mut ts = vec![0., 1.];
            for values in [
                [b.p0.x(), b.p1.x(), b.p2.x(), b.p3.x()],
                [b.p0.y(), b.p1.y(), b.p2.y(), b.p3.y()],
            ] {
                let [p0, p1, p2, p3] = values;
                let (q1, q2, q3) = (p1 - p0, p2 - p0, p3 - p0);
                let a = 3. * q1 - 3. * q2 + q3;
                let bb = 2. * (-2. * q1 + q2);
                let c = q1;
                if a.abs() <= f64::EPSILON * bb.abs().max(c.abs()).max(1.) {
                    if bb != 0. {
                        ts.push(-c / bb);
                    }
                } else {
                    let disc = bb * bb - 4. * a * c;
                    if disc >= 0. {
                        let q = -0.5 * (bb + disc.sqrt().copysign(bb));
                        if q != 0. {
                            ts.extend([q / a, c / q]);
                        } else {
                            ts.push(-bb / (2. * a));
                        }
                    }
                }
            }
            for t in ts.into_iter().filter(|t| *t >= 0. && *t <= 1.) {
                let p = b.at(t);
                low = Coordinate::new(low.x().min(p.x()), low.y().min(p.y()));
                high = Coordinate::new(high.x().max(p.x()), high.y().max(p.y()));
            }
        }
        (low, high)
    }
    /// Adaptive subdivision certified by the convex-hull distance to the finite chord.
    pub fn tessellate(&self, tolerance: f64) -> Result<Vec<Coordinate>, FitError> {
        valid_tolerance(tolerance)?;
        let mut out = vec![self.spans[0].p0];
        let mut budget = 1_000_000;
        for b in &self.spans {
            tessellate_span(*b, tolerance, 0, &mut budget, &mut out)?;
        }
        Ok(out)
    }
    /// Arc length to absolute tolerance, using cubic chord/control-polygon bounds.
    pub fn length(&self, tolerance: f64) -> Result<f64, FitError> {
        valid_tolerance(tolerance)?;
        let mut budget = 1_000_000;
        let mut sum = 0.;
        for b in &self.spans {
            sum += span_length(*b, tolerance / self.spans.len() as f64, 0, &mut budget)?;
        }
        Ok(sum)
    }
    /// Point halfway along true arc length, with a bounded length search.
    pub fn midpoint(&self, tolerance: f64) -> Result<Coordinate, FitError> {
        let target = self.length(tolerance * 0.125)? * 0.5;
        let mut consumed = 0.;
        let mut budget = 1_000_000;
        for b in &self.spans {
            let length = span_length(
                *b,
                tolerance * 0.125 / self.spans.len() as f64,
                0,
                &mut budget,
            )?;
            if consumed + length >= target {
                let mut lo = 0.;
                let mut hi = 1.;
                for _ in 0..64 {
                    let t = (lo + hi) * 0.5;
                    let left = split_at(*b, t).0;
                    let l = span_length(left, tolerance * 0.125, 0, &mut budget)?;
                    if (l - (target - consumed)).abs() <= tolerance * 0.5 {
                        return Ok(b.at(t));
                    }
                    if l < target - consumed {
                        lo = t;
                    } else {
                        hi = t;
                    }
                }
                return Err(FitError::Limit);
            }
            consumed += length;
        }
        Ok(self.spans.last().unwrap().p3)
    }
    /// Exact signed Green-integral area contribution (the closing edge is the caller's job).
    pub fn signed_area(&self) -> f64 {
        self.spans
            .iter()
            .map(|b| {
                let coeff = [
                    b.p0,
                    (b.p1 - b.p0) * 3.,
                    (b.p0 - b.p1 * 2. + b.p2) * 3.,
                    b.p3 - b.p0 + (b.p1 - b.p2) * 3.,
                ];
                let mut integral = 0.;
                for i in 0..4 {
                    for j in 1..4 {
                        let a = coeff[i];
                        let d = coeff[j] * j as f64;
                        integral += (a.x() * d.y() - a.y() * d.x()) / (i + j) as f64;
                    }
                }
                integral * 0.5
            })
            .sum()
    }
    /// True cubic intersections with a finite straight cutting edge. Tangencies
    /// are isolated using the derivative extrema before bisection, not mesh crossings.
    pub fn line_intersections(
        &self,
        a: Coordinate,
        b: Coordinate,
        tolerance: f64,
    ) -> Result<Vec<Coordinate>, FitError> {
        valid_tolerance(tolerance)?;
        let dir = unit(b - a)?;
        let length = a.distance_to(&b);
        let cross = |p: Coordinate| {
            let v = p - a;
            v.x() * dir.y() - v.y() * dir.x()
        };
        let mut out = Vec::new();
        for span in &self.spans {
            let v = [
                cross(span.p0),
                cross(span.p1),
                cross(span.p2),
                cross(span.p3),
            ];
            let coeff = [
                v[0],
                3. * (v[1] - v[0]),
                3. * (v[0] - 2. * v[1] + v[2]),
                -v[0] + 3. * v[1] - 3. * v[2] + v[3],
            ];
            let value = |t: f64| ((coeff[3] * t + coeff[2]) * t + coeff[1]) * t + coeff[0];
            let mut cuts = vec![0., 1.];
            cuts.extend(
                quadratic_roots(3. * coeff[3], 2. * coeff[2], coeff[1])
                    .into_iter()
                    .filter(|t| *t > 0. && *t < 1.),
            );
            cuts.sort_by(f64::total_cmp);
            let mut roots = Vec::new();
            for t in &cuts {
                if value(*t).abs() <= tolerance {
                    roots.push(*t);
                }
            }
            for pair in cuts.windows(2) {
                let (mut lo, mut hi) = (pair[0], pair[1]);
                let sign = value(lo).is_sign_positive();
                if sign == value(hi).is_sign_positive() {
                    continue;
                }
                for _ in 0..64 {
                    let mid = (lo + hi) * 0.5;
                    if value(mid).is_sign_positive() == sign {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                roots.push((lo + hi) * 0.5);
            }
            for t in roots {
                let p = span.at(t);
                let projected = (p - a).dot(&dir);
                if projected >= -tolerance
                    && projected <= length + tolerance
                    && !out
                        .iter()
                        .any(|q: &Coordinate| q.distance_to(&p) <= tolerance)
                {
                    out.push(p);
                }
            }
        }
        Ok(out)
    }
    /// Nearest true curve point, with an absolute bound on distance suboptimality.
    pub fn nearest(&self, p: Coordinate, tolerance: f64) -> Result<Coordinate, FitError> {
        valid_tolerance(tolerance)?;
        if !finite(p) {
            return Err(FitError::InvalidInput);
        }
        let mut best = self.spans[0].p0;
        let mut distance = best.distance_to(&p);
        let mut stack = self.spans.clone();
        let mut budget = 1_000_000;
        while let Some(b) = stack.pop() {
            consume(&mut budget, 0)?;
            let controls = [b.p0, b.p1, b.p2, b.p3];
            let mut low = b.p0;
            let mut high = b.p0;
            for q in controls {
                low = Coordinate::new(low.x().min(q.x()), low.y().min(q.y()));
                high = Coordinate::new(high.x().max(q.x()), high.y().max(q.y()));
            }
            let closest = Coordinate::new(
                p.x().clamp(low.x(), high.x()),
                p.y().clamp(low.y(), high.y()),
            );
            if closest.distance_to(&p) >= distance - tolerance {
                continue;
            }
            let mid = b.at(0.5);
            for q in [b.p0, mid, b.p3] {
                let d = q.distance_to(&p);
                if d < distance {
                    distance = d;
                    best = q;
                }
            }
            if low.distance_to(&high) > tolerance {
                let (a, b) = split(b);
                stack.push(b);
                stack.push(a);
            }
        }
        Ok(best)
    }
    /// Exact B-spline representation of the cubic spans (interior knots repeated three times).
    pub fn bspline_data(&self) -> (Vec<Coordinate>, Vec<f64>) {
        let mut points = vec![self.spans[0].p0];
        let mut knots = vec![0.; 4];
        let mut at = 0.;
        for (i, b) in self.spans.iter().enumerate() {
            points.extend([b.p1, b.p2, b.p3]);
            at += self.intervals[i];
            knots.extend(std::iter::repeat_n(
                at,
                if i + 1 == self.spans.len() { 4 } else { 3 },
            ));
        }
        (points, knots)
    }
}

fn valid_tolerance(t: f64) -> Result<(), FitError> {
    if t.is_finite() && t > 0. {
        Ok(())
    } else {
        Err(FitError::InvalidInput)
    }
}
fn consume(budget: &mut usize, depth: usize) -> Result<(), FitError> {
    if *budget == 0 || depth > 48 {
        Err(FitError::Limit)
    } else {
        *budget -= 1;
        Ok(())
    }
}
fn derivative(b: BezierCubic, t: f64) -> Coordinate {
    (b.p1 - b.p0) * (3. * (1. - t).powi(2))
        + (b.p2 - b.p1) * (6. * t * (1. - t))
        + (b.p3 - b.p2) * (3. * t * t)
}
fn quadratic_roots(a: f64, b: f64, c: f64) -> Vec<f64> {
    if a.abs() <= f64::EPSILON * b.abs().max(c.abs()).max(1.) {
        if b == 0. { vec![] } else { vec![-c / b] }
    } else {
        let d = b * b - 4. * a * c;
        if d < 0. {
            vec![]
        } else {
            let q = -0.5 * (b + d.sqrt().copysign(b));
            if q == 0. {
                vec![-b / (2. * a)]
            } else {
                vec![q / a, c / q]
            }
        }
    }
}
fn split(b: BezierCubic) -> (BezierCubic, BezierCubic) {
    split_at(b, 0.5)
}
fn split_at(b: BezierCubic, t: f64) -> (BezierCubic, BezierCubic) {
    let a = b.p0.lerp(&b.p1, t);
    let c = b.p1.lerp(&b.p2, t);
    let d = b.p2.lerp(&b.p3, t);
    let e = a.lerp(&c, t);
    let f = c.lerp(&d, t);
    let g = e.lerp(&f, t);
    (
        BezierCubic::new(b.p0, a, e, g),
        BezierCubic::new(g, f, d, b.p3),
    )
}
fn tessellate_span(
    b: BezierCubic,
    t: f64,
    depth: usize,
    budget: &mut usize,
    out: &mut Vec<Coordinate>,
) -> Result<(), FitError> {
    consume(budget, depth)?;
    let chord = PolySeg::Line { a: b.p0, b: b.p3 };
    if [b.p1, b.p2]
        .into_iter()
        .all(|p| chord.nearest(p).distance_to(&p) <= t)
    {
        out.push(b.p3);
        Ok(())
    } else {
        let (a, b) = split(b);
        tessellate_span(a, t, depth + 1, budget, out)?;
        tessellate_span(b, t, depth + 1, budget, out)
    }
}
fn span_length(b: BezierCubic, t: f64, depth: usize, budget: &mut usize) -> Result<f64, FitError> {
    consume(budget, depth)?;
    let lo = b.p0.distance_to(&b.p3);
    let hi = b.p0.distance_to(&b.p1) + b.p1.distance_to(&b.p2) + b.p2.distance_to(&b.p3);
    if hi - lo <= 2. * t {
        Ok((hi + lo) * 0.5)
    } else {
        let (a, b) = split(b);
        Ok(span_length(a, t / 2., depth + 1, budget)? + span_length(b, t / 2., depth + 1, budget)?)
    }
}

/// Owned mixed-curve API; the legacy Copy PolySeg API remains unchanged.
#[derive(Clone, Debug, PartialEq)]
pub enum CurveSegment {
    /// Analytic line or circular arc.
    Simple(PolySeg),
    /// A true interpolating spline run or part of a run.
    FitSpline(FitSpline),
}
impl CurveSegment {
    /// Point on the curve in its native normalized parameter.
    pub fn point_at(&self, t: f64) -> Coordinate {
        match self {
            Self::Simple(s) => s.point_at(t),
            Self::FitSpline(s) => s.point_at(t),
        }
    }
    /// Travel derivative, for consistent tangent direction at either endpoint.
    pub fn derivative(&self, t: f64) -> Coordinate {
        match self {
            Self::FitSpline(s) => s.derivative(t),
            Self::Simple(PolySeg::Line { a, b }) => *b - *a,
            Self::Simple(PolySeg::Arc { arc, .. }) => {
                let a = arc.start_angle + arc.sweep * t;
                Coordinate::new(-a.sin(), a.cos()) * (arc.radius * arc.sweep)
            }
        }
    }
    /// Analytic bounds, including curve extrema between fit points.
    pub fn bounds(&self) -> (Coordinate, Coordinate) {
        match self {
            Self::Simple(s) => s.bounds(),
            Self::FitSpline(s) => s.bounds(),
        }
    }
    /// Tolerance-bounded display/export approximation.
    pub fn tessellate(&self, t: f64) -> Result<Vec<Coordinate>, FitError> {
        valid_tolerance(t)?;
        match self {
            Self::Simple(s) => Ok(s.tessellate(t)),
            Self::FitSpline(s) => s.tessellate(t),
        }
    }
    /// Nearest point without using a display mesh.
    pub fn nearest(&self, p: Coordinate, t: f64) -> Result<Coordinate, FitError> {
        match self {
            Self::Simple(s) => Ok(s.nearest(p)),
            Self::FitSpline(s) => s.nearest(p, t),
        }
    }
}

/// Validate slots and solve each maximal spline run once, including wraparound.
pub fn polyline_curve_segments(
    vertices: &[Coordinate],
    bulges: &[f64],
    splines: &[Option<SplineSegment>],
    closed: bool,
) -> Result<Vec<CurveSegment>, FitError> {
    let n = vertices.len();
    let count = if closed { n } else { n.saturating_sub(1) };
    if !vertices.iter().all(|p| finite(*p))
        || !bulges.iter().all(|b| b.is_finite())
        || splines.iter().skip(count).any(Option::is_some)
    {
        return Err(FitError::InvalidInput);
    }
    let is_spline = |i: usize| splines.get(i).is_some_and(Option::is_some);
    if (0..count).any(|i| is_spline(i) && bulges.get(i).is_some_and(|b| *b != 0.)) {
        return Err(FitError::InvalidInput);
    }
    let simple = polyline_segments(vertices, bulges, closed);
    let mut result: Vec<_> = simple.iter().copied().map(CurveSegment::Simple).collect();
    if count == 0 || !(0..count).any(is_spline) {
        return Ok(result);
    }
    if n < 2 {
        return Err(FitError::InvalidInput);
    }
    let periodic = closed && (0..count).all(is_spline);
    let first = if periodic || !closed {
        0
    } else {
        ((0..count).find(|i| !is_spline(*i)).unwrap() + 1) % count
    };
    let mut pos = 0;
    while pos < count {
        let index = (first + pos) % count;
        if !is_spline(index) {
            pos += 1;
            continue;
        }
        let begin = pos;
        let mut points = vec![vertices[index]];
        let mut ranges = Vec::new();
        while pos < count && is_spline((first + pos) % count) {
            let i = (first + pos) % count;
            let start = points.len() - 1;
            points.extend_from_slice(&splines[i].as_ref().unwrap().fit_points);
            points.push(vertices[(i + 1) % n]);
            ranges.push((i, start, points.len() - 1));
            pos += 1;
        }
        if periodic {
            points.pop();
        }
        let prev = if begin == 0 && !closed {
            None
        } else {
            Some(simple[(index + count - 1) % count])
        };
        let next = if pos == count && !closed {
            None
        } else {
            Some(simple[(first + pos) % count])
        };
        let run = FitSpline::interpolate(
            &points,
            if periodic {
                None
            } else {
                prev.map(|s| CurveSegment::Simple(s).derivative(1.))
            },
            if periodic {
                None
            } else {
                next.map(|s| CurveSegment::Simple(s).derivative(0.))
            },
            periodic,
        )?;
        for (i, a, b) in ranges {
            result[i] = CurveSegment::FitSpline(run.span_range(a, b));
        }
    }
    Ok(result)
}
