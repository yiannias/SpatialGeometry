//! Tolerance-certified fits of normal offsets; authored for SpatialGeometry (MIT).
use super::{FitError, FitSpline, derivative, finite, magnitude, split_at, unit, valid_tolerance};
use crate::{BezierCubic, Coordinate, segment::PolySeg};

/// Offset fit inputs and evaluated curve. Sample ownership is deterministic:
/// each original cubic span contributes `subdivisions` new spans.
#[derive(Clone, Debug)]
pub struct OffsetFit {
    /// Through-points including both open endpoints; closed fits omit the duplicate seam.
    pub fit_points: Vec<Coordinate>,
    /// The certified derived curve, using the same boundary conditions as the final model.
    pub curve: FitSpline,
    /// Number of equal parameter subdivisions per source cubic span.
    pub subdivisions: usize,
}

fn normal(v: Coordinate) -> Result<Coordinate, FitError> {
    let u = unit(v)?;
    Ok(Coordinate::new(-u.y(), u.x()))
}
fn second(b: BezierCubic, t: f64) -> Coordinate {
    (b.p2 - b.p1 * 2. + b.p0) * (6. * (1. - t)) + (b.p3 - b.p2 * 2. + b.p1) * (6. * t)
}
fn cross(a: Coordinate, b: Coordinate) -> f64 {
    a.x() * b.y() - a.y() * b.x()
}
fn controls(b: BezierCubic) -> [Coordinate; 4] {
    [b.p0, b.p1, b.p2, b.p3]
}

// Bounds on velocity and signed curvature over an entire Bezier interval.
// Cross(v,a) is a degree-three Bernstein polynomial; its control ordinates
// bound the numerator. The derivative hull's AABB gives a speed lower bound.
fn curvature_interval(b: BezierCubic) -> Option<(f64, f64)> {
    let v = [(b.p1 - b.p0) * 3., (b.p2 - b.p1) * 3., (b.p3 - b.p2) * 3.];
    let a = [(v[1] - v[0]) * 2., (v[2] - v[1]) * 2.];
    let low = Coordinate::new(
        v.iter().map(|v| v.x()).fold(f64::INFINITY, f64::min),
        v.iter().map(|v| v.y()).fold(f64::INFINITY, f64::min),
    );
    let high = Coordinate::new(
        v.iter().map(|v| v.x()).fold(f64::NEG_INFINITY, f64::max),
        v.iter().map(|v| v.y()).fold(f64::NEG_INFINITY, f64::max),
    );
    let min_speed = magnitude(Coordinate::new(
        0f64.clamp(low.x(), high.x()),
        0f64.clamp(low.y(), high.y()),
    ));
    let max_speed = v.into_iter().map(magnitude).fold(0., f64::max);
    if min_speed <= 1e-14 || !max_speed.is_finite() {
        return None;
    }
    let mut ordinates = [0.; 4];
    for i in 0..3 {
        for j in 0..2 {
            let weight = [1., 2., 1.][i] / [1., 3., 3., 1.][i + j];
            ordinates[i + j] += weight * cross(v[i], a[j]);
        }
    }
    let lo = ordinates.into_iter().fold(f64::INFINITY, f64::min);
    let hi = ordinates.into_iter().fold(f64::NEG_INFINITY, f64::max);
    Some((
        lo / if lo < 0. {
            min_speed.powi(3)
        } else {
            max_speed.powi(3)
        },
        hi / if hi > 0. {
            min_speed.powi(3)
        } else {
            max_speed.powi(3)
        },
    ))
}

fn certify(
    source: BezierCubic,
    fit: BezierCubic,
    d: f64,
    tolerance: f64,
    depth: usize,
    budget: &mut usize,
) -> Result<bool, FitError> {
    if *budget == 0 || depth > 32 {
        return Err(FitError::Limit);
    }
    *budget -= 1;
    let v = derivative(source, 0.5);
    let speed = magnitude(v);
    if speed <= 1e-14 || !speed.is_finite() {
        return Err(FitError::OffsetTopology);
    }
    let curvature = cross(v, second(source, 0.5)) / speed.powi(3);
    if 1. - d * curvature <= 1e-10 {
        return Err(FitError::OffsetTopology);
    }
    let n = normal(v)?;
    let residual = source.at(0.5) + n * d - fit.at(0.5);
    if magnitude(residual) > tolerance * 0.9 {
        return Ok(false);
    }
    let velocities = [
        (source.p1 - source.p0) * 3.,
        (source.p2 - source.p1) * 3.,
        (source.p3 - source.p2) * 3.,
    ];
    let spread = velocities
        .into_iter()
        .map(|q| magnitude(q - v))
        .fold(0., f64::max);
    // Normalization is Lipschitz away from zero: |u(v)-u(w)| <= 2|v-w|/|w|.
    // Here w is the exact midpoint derivative, so its norm is known, not estimated.
    let normal_spread = (2. * spread / speed).min(2.);
    let polynomial_error = controls(source)
        .into_iter()
        .zip(controls(fit))
        .map(|(a, b)| magnitude(a - b + n * d))
        .fold(0., f64::max);
    let regular = curvature_interval(source)
        .is_some_and(|(lo, hi)| 1. - d * if d >= 0. { hi } else { lo } > 1e-10);
    if regular && polynomial_error + d.abs() * normal_spread <= tolerance * 0.95 {
        return Ok(true);
    }
    let (sa, sb) = split_at(source, 0.5);
    let (fa, fb) = split_at(fit, 0.5);
    Ok(certify(sa, fa, d, tolerance, depth + 1, budget)?
        && certify(sb, fb, d, tolerance, depth + 1, budget)?)
}

fn subspan(b: BezierCubic, from: f64, to: f64) -> BezierCubic {
    let right = if from == 0. { b } else { split_at(b, from).1 };
    split_at(right, (to - from) / (1. - from)).0
}

fn segment_distance(a: Coordinate, b: Coordinate, c: Coordinate, d: Coordinate) -> f64 {
    let v = b - a;
    let w = d - c;
    let denominator = cross(v, w);
    if denominator.abs() > 1e-24 {
        let t = cross(c - a, w) / denominator;
        let u = cross(c - a, v) / denominator;
        if (0. ..=1.).contains(&t) && (0. ..=1.).contains(&u) {
            return 0.;
        }
    }
    let x = PolySeg::Line { a, b };
    let y = PolySeg::Line { a: c, b: d };
    [
        x.nearest(c).distance_to(&c),
        x.nearest(d).distance_to(&d),
        y.nearest(a).distance_to(&a),
        y.nearest(b).distance_to(&b),
    ]
    .into_iter()
    .fold(f64::INFINITY, f64::min)
}

fn reject_unresolved_loops(
    curve: &FitSpline,
    tolerance: f64,
    closed: bool,
) -> Result<(), FitError> {
    let points = curve.tessellate(tolerance * 0.125)?;
    if points.len() > 8192 {
        return Err(FitError::Limit);
    }
    let count = points.len() - 1;
    for i in 0..count {
        for j in i + 3..count {
            if closed && count - j + i <= 2 {
                continue;
            }
            // Each chord is within tolerance/8 of its curve. A genuine crossing
            // cannot be ruled out when these separated chords are this close.
            if segment_distance(points[i], points[i + 1], points[j], points[j + 1])
                <= tolerance * 0.25
            {
                return Err(FitError::OffsetTopology);
            }
        }
    }
    Ok(())
}

impl FitSpline {
    /// Concatenate exact solved run parts without re-fitting their control points.
    pub fn concatenate(parts: &[Self]) -> Result<Self, FitError> {
        if parts.is_empty() || parts.iter().any(|s| s.spans.is_empty()) {
            return Err(FitError::InvalidInput);
        }
        let mut spans = Vec::new();
        let mut intervals = Vec::new();
        for part in parts {
            if let Some(previous) = spans.last() {
                let previous: &BezierCubic = previous;
                if previous.p3.distance_to(&part.spans[0].p0) > 1e-8 {
                    return Err(FitError::InvalidInput);
                }
            }
            spans.extend_from_slice(&part.spans);
            intervals.extend_from_slice(&part.intervals);
        }
        Ok(Self { spans, intervals })
    }

    /// Fit a signed normal offset with an interval certificate, not a sampled
    /// maximum. Endpoint conditions must match the intended containing polyline.
    pub fn offset(
        &self,
        distance: f64,
        tolerance: f64,
        closed: bool,
        start: Option<Coordinate>,
        end: Option<Coordinate>,
    ) -> Result<OffsetFit, FitError> {
        valid_tolerance(tolerance)?;
        if !distance.is_finite() {
            return Err(FitError::InvalidInput);
        }
        for subdivisions in [1, 2, 4, 8, 16, 32, 64, 128, 256, 512] {
            if self.spans.len() * subdivisions > 4096 {
                break;
            }
            let mut points = Vec::new();
            let mut pieces = Vec::new();
            for source in &self.spans {
                for i in 0..subdivisions {
                    let piece = subspan(
                        *source,
                        i as f64 / subdivisions as f64,
                        (i + 1) as f64 / subdivisions as f64,
                    );
                    if points.is_empty() {
                        points.push(piece.p0 + normal(derivative(piece, 0.))? * distance);
                    }
                    points.push(piece.p3 + normal(derivative(piece, 1.))? * distance);
                    pieces.push(piece);
                }
            }
            if closed {
                let last = points.pop().unwrap();
                if points[0].distance_to(&last) > tolerance * 0.01 {
                    return Err(FitError::InvalidInput);
                }
            }
            if !points.iter().copied().all(finite) {
                return Err(FitError::InvalidInput);
            }
            let curve = Self::interpolate(&points, start, end, closed)?;
            let mut budget = 1_000_000;
            let mut valid = true;
            for (source, fit) in pieces.into_iter().zip(curve.spans.iter().copied()) {
                if !certify(source, fit, distance, tolerance, 0, &mut budget)? {
                    valid = false;
                    break;
                }
            }
            if valid {
                reject_unresolved_loops(&curve, tolerance, closed)?;
                return Ok(OffsetFit {
                    fit_points: points,
                    curve,
                    subdivisions,
                });
            }
        }
        Err(FitError::Limit)
    }
}
