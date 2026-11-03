//! Polynomial root isolation for true cubic snaps and cutting intersections.
use super::{FitError, FitSpline, finite, magnitude, unit, valid_tolerance};
use crate::{BezierCubic, Coordinate};

fn coefficients(b: BezierCubic, origin: Coordinate) -> [Coordinate; 4] {
    let a = b.p0 - origin;
    let c = b.p1 - origin;
    let d = b.p2 - origin;
    let e = b.p3 - origin;
    [a, (c - a) * 3., (a - c * 2. + d) * 3., e - a + (c - d) * 3.]
}
fn value(c: &[f64], t: f64) -> f64 {
    c.iter().rev().fold(0., |a, b| a * t + b)
}

/// Derivative roots partition the interval into monotone pieces. Testing the
/// partition boundaries retains even-multiplicity tangencies that chord
/// intersections and sign-change-only root searches cannot see.
fn roots(coefficients: &[f64], tolerance: f64) -> Vec<f64> {
    let scale = coefficients.iter().map(|c| c.abs()).sum::<f64>();
    let epsilon = scale * f64::EPSILON * 64.;
    let mut c = coefficients.to_vec();
    while c.len() > 1 && c.last().is_some_and(|v| v.abs() <= epsilon) {
        c.pop();
    }
    if c.len() <= 1 {
        return Vec::new();
    }
    if c.len() == 2 {
        let t = -c[0] / c[1];
        return if (0. ..=1.).contains(&t) {
            vec![t]
        } else {
            Vec::new()
        };
    }
    let derivative: Vec<_> = c
        .iter()
        .enumerate()
        .skip(1)
        .map(|(i, c)| *c * i as f64)
        .collect();
    let mut cuts = vec![0., 1.];
    cuts.extend(roots(
        &derivative,
        derivative.iter().map(|c| c.abs()).sum::<f64>() * f64::EPSILON * 64.,
    ));
    cuts.sort_by(f64::total_cmp);
    cuts.dedup_by(|a, b| (*a - *b).abs() < 1e-13);
    let mut out = Vec::new();
    for &t in &cuts {
        if value(&c, t).abs() <= tolerance + epsilon {
            out.push(t);
        }
    }
    for pair in cuts.windows(2) {
        let (mut lo, mut hi) = (pair[0], pair[1]);
        let left = value(&c, lo);
        let right = value(&c, hi);
        if left.abs() <= epsilon
            || right.abs() <= epsilon
            || left.is_sign_positive() == right.is_sign_positive()
        {
            continue;
        }
        for _ in 0..64 {
            let mid = (lo + hi) * 0.5;
            let v = value(&c, mid);
            if v == 0. {
                lo = mid;
                hi = mid;
                break;
            }
            if v.is_sign_positive() == left.is_sign_positive() {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        out.push((lo + hi) * 0.5);
    }
    out.sort_by(f64::total_cmp);
    out.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
    out
}
fn add_unique(out: &mut Vec<Coordinate>, point: Coordinate, tolerance: f64) {
    if !out.iter().any(|p| p.distance_to(&point) <= tolerance * 4.) {
        out.push(point);
    }
}

impl FitSpline {
    /// Analytic cubic span view, for primitive cutting boundaries. No fit solve
    /// or approximation occurs; the parameter interval is normalized to one.
    pub fn from_bezier(span: BezierCubic) -> Result<Self, FitError> {
        if ![span.p0, span.p1, span.p2, span.p3].into_iter().all(finite) {
            return Err(FitError::InvalidInput);
        }
        Ok(Self {
            spans: vec![span],
            intervals: vec![1.],
        })
    }
    /// Cubic intersections with the infinite support line through a and b.
    pub fn infinite_line_intersections(
        &self,
        a: Coordinate,
        b: Coordinate,
        tolerance: f64,
    ) -> Result<Vec<Coordinate>, FitError> {
        valid_tolerance(tolerance)?;
        let d = unit(b - a)?;
        let (lo, hi) = self.bounds();
        let ts = [
            lo,
            hi,
            Coordinate::new(lo.x(), hi.y()),
            Coordinate::new(hi.x(), lo.y()),
        ]
        .map(|p| (p - a).dot(&d));
        let min = ts.into_iter().fold(f64::INFINITY, f64::min) - tolerance;
        let max = ts.into_iter().fold(f64::NEG_INFINITY, f64::max) + tolerance;
        self.line_intersections(a + d * min, a + d * max, tolerance)
    }
    /// Intersections with a true circle, including grazing/tangent contact.
    pub fn circle_intersections(
        &self,
        center: Coordinate,
        radius: f64,
        tolerance: f64,
    ) -> Result<Vec<Coordinate>, FitError> {
        valid_tolerance(tolerance)?;
        if !finite(center) || !radius.is_finite() || radius <= 0. {
            return Err(FitError::InvalidInput);
        }
        let mut out = Vec::new();
        for b in &self.spans {
            let c = coefficients(*b, center);
            let mut polynomial = [0.; 7];
            for i in 0..4 {
                for j in 0..4 {
                    polynomial[i + j] += c[i].dot(&c[j]);
                }
            }
            polynomial[0] -= radius * radius;
            for t in roots(&polynomial, tolerance * (2. * radius + tolerance)) {
                let p = b.at(t);
                if (p.distance_to(&center) - radius).abs() <= tolerance * 4. {
                    add_unique(&mut out, p, tolerance);
                }
            }
        }
        Ok(out)
    }
    fn anchor_points(
        &self,
        anchor: Coordinate,
        tangent: bool,
        tolerance: f64,
    ) -> Result<Vec<Coordinate>, FitError> {
        valid_tolerance(tolerance)?;
        if !finite(anchor) {
            return Err(FitError::InvalidInput);
        }
        let mut out = Vec::new();
        for b in &self.spans {
            let c = coefficients(*b, anchor);
            let derivative = [c[1], c[2] * 2., c[3] * 3.];
            let mut polynomial = [0.; 6];
            for i in 0..4 {
                for j in 0..3 {
                    polynomial[i + j] += if tangent {
                        c[i].x() * derivative[j].y() - c[i].y() * derivative[j].x()
                    } else {
                        c[i].dot(&derivative[j])
                    };
                }
            }
            let speed = derivative.into_iter().map(magnitude).fold(0., f64::max);
            for t in roots(&polynomial, tolerance * speed) {
                if magnitude(super::derivative(*b, t)) > 1e-14 {
                    add_unique(&mut out, b.at(t), tolerance);
                }
            }
        }
        Ok(out)
    }
    /// Feet whose curve tangent is perpendicular to the line from anchor.
    pub fn perpendicular_points(
        &self,
        anchor: Coordinate,
        tolerance: f64,
    ) -> Result<Vec<Coordinate>, FitError> {
        self.anchor_points(anchor, false, tolerance)
    }
    /// Points whose curve tangent passes through anchor.
    pub fn tangent_points(
        &self,
        anchor: Coordinate,
        tolerance: f64,
    ) -> Result<Vec<Coordinate>, FitError> {
        self.anchor_points(anchor, true, tolerance)
    }
}
