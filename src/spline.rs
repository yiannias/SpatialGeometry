//! B-spline evaluation.
//!
//! `Spline2D` has carried `degree`, `control_points`, `knot_points` and
//! `closed` since the entity was first added, but nothing ever evaluated
//! them: every render path drew the raw control polygon, so a spline was
//! indistinguishable from a polyline on screen and `closed` did nothing at
//! all (Chris, 2026-08-02: "hard corners, no curved or control lines").
//! This is what turns those fields into a curve.
//!
//! De Boor's algorithm, which is the standard way to evaluate a B-spline and
//! is numerically stabler than summing basis functions directly. DXF/DWG
//! splines are B-splines too, so this is also the right basis for import
//! fidelity rather than a display-only approximation.

use crate::coordinate::Coordinate;

/// Sample points per knot span. 16 is smooth well past the zoom levels a
/// drafting view uses; the cost is linear in span count, and a spline has
/// few spans.
pub const SAMPLES_PER_SPAN: usize = 16;

/// Evaluates a B-spline into a polyline through `SAMPLES_PER_SPAN` points per
/// span, ready to draw as straight segments.
///
/// Returns the control points unchanged when there is nothing to evaluate --
/// fewer than 2 points, or an effective degree of 1 (a degree-1 B-spline
/// *is* its control polygon). Callers can therefore always draw the result
/// as a chain without special-casing degenerate splines.
///
/// `knots` is honoured when it is the right length for a clamped
/// (non-periodic) spline; otherwise a uniform vector is generated. Splines
/// drawn in the app carry no knots at all, and a DXF import can carry a
/// vector that disagrees with its own control-point count, so falling back
/// rather than trusting the field is the safe default.
///
/// `closed` wraps the curve: the control polygon is extended by its own
/// first `degree` points and evaluated periodically, so the seam is as
/// smooth as every other joint rather than a corner.
pub fn sample_bspline(
    control_points: &[Coordinate],
    degree: u16,
    knots: &[f64],
    closed: bool,
) -> Vec<Coordinate> {
    sample_grid(control_points, None, degree, knots, closed)
}

/// Samples a rational (weighted) B-spline, also called a NURBS curve, into a
/// polyline on the same grid as [`sample_bspline`]. A weight above 1 pulls
/// the curve toward its control point, and a weight below 1 pushes it away.
/// Equal weights give the same curve as `sample_bspline`.
///
/// `weights` must have one entry per control point. If the lengths differ,
/// or any weight is zero, negative or not a finite number, the weights are
/// ignored and the result is exactly `sample_bspline(...)`. `closed` wraps
/// the weights the same way it wraps the points. Degree 1 is the control
/// polygon whatever the weights, as it is for `sample_bspline`.
pub fn sample_nurbs(
    control_points: &[Coordinate],
    degree: u16,
    knots: &[f64],
    weights: &[f64],
    closed: bool,
) -> Vec<Coordinate> {
    let usable = weights.len() == control_points.len()
        && weights.iter().all(|w| w.is_finite() && *w > 0.0);
    sample_grid(control_points, usable.then_some(weights), degree, knots, closed)
}

/// The shared sampler behind `sample_bspline` and `sample_nurbs`. With
/// `weights` set, each sample is evaluated as de Boor on the weighted points
/// divided by de Boor on the weights, which is the rational curve.
fn sample_grid(
    control_points: &[Coordinate],
    weights: Option<&[f64]>,
    degree: u16,
    knots: &[f64],
    closed: bool,
) -> Vec<Coordinate> {
    if control_points.len() < 2 {
        return control_points.to_vec();
    }

    // A closed curve needs `degree` wrapped points to come back round; an
    // open one is evaluated as-is. Weights wrap in step with the points.
    let wrap = (degree as usize).min(control_points.len());
    let (pts, wts): (Vec<Coordinate>, Option<Vec<f64>>) = if closed {
        let mut v = control_points.to_vec();
        v.extend(control_points.iter().take(wrap).copied());
        let w = weights.map(|w| {
            let mut wv = w.to_vec();
            wv.extend(w.iter().take(wrap).copied());
            wv
        });
        (v, w)
    } else {
        (control_points.to_vec(), weights.map(|w| w.to_vec()))
    };

    // Degree can't exceed one less than the control-point count, or there
    // are no spans to evaluate. A degree-3 spline with 2 points is a line.
    let p = (degree as usize).clamp(1, pts.len() - 1);
    if p < 2 {
        // Degree 1 interpolates its control points exactly: the polygon is
        // the curve. Closing still needs the seam segment.
        return pts;
    }

    let knots = resolve_knots(&pts, p, knots, closed);

    // The curve is only defined over [knots[p], knots[n]] -- outside that
    // range the basis functions don't sum to 1.
    let n = pts.len();
    let (t_start, t_end) = (knots[p], knots[n]);
    let spans = n - p;
    let steps = spans * SAMPLES_PER_SPAN;

    // Rational case: the weighted points and the bare weights, each run
    // through de Boor once. Their quotient is the point on the NURBS curve.
    let rational = wts.map(|w| {
        let weighted: Vec<Coordinate> = pts
            .iter()
            .zip(&w)
            .map(|(q, &wi)| Coordinate::new(q.x() * wi, q.y() * wi))
            .collect();
        let bare: Vec<Coordinate> = w.iter().map(|&wi| Coordinate::new(wi, 0.0)).collect();
        (weighted, bare)
    });
    let eval = |t: f64| match &rational {
        None => de_boor(&pts, p, &knots, t),
        Some((weighted, bare)) => {
            let num = de_boor(weighted, p, &knots, t);
            let den = de_boor(bare, p, &knots, t).x();
            Coordinate::new(num.x() / den, num.y() / den)
        }
    };

    let mut out = Vec::with_capacity(steps + 1);
    for i in 0..=steps {
        let t = t_start + (t_end - t_start) * (i as f64 / steps as f64);
        out.push(eval(t.min(t_end)));
    }
    out
}

/// The open B-spline's value at an arbitrary parameter `t`, via de Boor's
/// algorithm, in the same coordinate convention as [`sample_bspline`]
/// (absolute parameters of one open curve, `closed` wrapping the domain).
/// `t` is clamped into the curve's evaluation range, so callers can ask for
/// any interior parameter and get the same point the sample grid draws.
///
/// TASK-35.4 (fillet trim): the kit's split path needs point-at-parameter
/// solves to turn a fillet tangency into a trim parameter; sampling alone
/// could not answer "where on the curve is this?".
pub fn spline_point(
    control_points: &[Coordinate],
    degree: u16,
    knots: &[f64],
    closed: bool,
    t: f64,
) -> Coordinate {
    if control_points.len() < 2 {
        return control_points
            .first()
            .copied()
            .unwrap_or(Coordinate::new(0.0, 0.0));
    }
    let pts: Vec<Coordinate> = if closed {
        let mut v = control_points.to_vec();
        let wrap = (degree as usize).min(control_points.len());
        v.extend(control_points.iter().take(wrap).copied());
        v
    } else {
        control_points.to_vec()
    };
    let p = (degree as usize).clamp(1, pts.len() - 1);
    let resolved = resolve_knots(&pts, p, knots, closed);
    let n = pts.len();
    let (t_start, t_end) = (resolved[p], resolved[n]);
    de_boor(&pts, p, &resolved, t.clamp(t_start, t_end))
}

/// Central-difference derivative of the B-spline at parameter `t`. Used by
/// the closest-point solver; only meaningful on the open (clamped) domain,
/// which is also all the fillet path ever asks for.
pub fn spline_derivative(
    control_points: &[Coordinate],
    degree: u16,
    knots: &[f64],
    closed: bool,
    t: f64,
) -> Coordinate {
    if control_points.len() < 2 {
        return Coordinate::new(0.0, 0.0);
    }
    let pts: Vec<Coordinate> = if closed {
        let mut v = control_points.to_vec();
        let wrap = (degree as usize).min(control_points.len());
        v.extend(control_points.iter().take(wrap).copied());
        v
    } else {
        control_points.to_vec()
    };
    let p = (degree as usize).clamp(1, pts.len() - 1);
    let resolved = resolve_knots(&pts, p, knots, closed);
    let n = pts.len();
    let (t_start, t_end) = (resolved[p], resolved[n]);
    let span = (t_end - t_start).max(1e-9);
    let h = span * 1e-6;
    let t0 = t.clamp(t_start, t_end);
    let t_plus = (t0 + h).min(t_end);
    let t_minus = (t0 - h).max(t_start);
    let a = de_boor(&pts, p, &resolved, t_plus);
    let b = de_boor(&pts, p, &resolved, t_minus);
    Coordinate::new(
        (a.x() - b.x()) / (2.0 * h),
        (a.y() - b.y()) / (2.0 * h),
    )
}

/// Closest approach of `point` to the B-spline, returned with the parameter
/// that achieves it (TASK-35.4: the fillet trim needs the tangency parameter,
/// not just the point). Newton on the squared-distance derivative, seeded by
/// a coarse scan of the curve's parameter range -- the same shape the ellipse
/// closest-point solve uses. `None` for degenerate splines.
pub fn spline_closest(
    control_points: &[Coordinate],
    degree: u16,
    knots: &[f64],
    closed: bool,
    point: &Coordinate,
) -> Option<(f64, Coordinate)> {
    if control_points.len() < 2 || !point.x().is_finite() || !point.y().is_finite() {
        return None;
    }
    let samples = sample_bspline(control_points, degree, knots, closed);
    if samples.len() < 2 {
        return None;
    }
    // Seed: the sample grid maps linearly onto the curve's parameter range
    // ([knots[p], knots[n]] over `spans` spans of SAMPLES_PER_SPAN steps).
    let pts: Vec<Coordinate> = if closed {
        let mut v = control_points.to_vec();
        let wrap = (degree as usize).min(control_points.len());
        v.extend(control_points.iter().take(wrap).copied());
        v
    } else {
        control_points.to_vec()
    };
    let p = (degree as usize).clamp(1, pts.len() - 1);
    let resolved = resolve_knots(&pts, p, knots, closed);
    let n = pts.len();
    let (t_start, t_end) = (resolved[p], resolved[n]);
    let spans = n.saturating_sub(p);
    let steps = spans.saturating_mul(SAMPLES_PER_SPAN);
    let mut best_t = t_start;
    let mut best_d = f64::INFINITY;
    for i in 0..samples.len() {
        let t = t_start + (t_end - t_start) * (i as f64 / steps.max(1) as f64);
        let d = samples[i].distance_to(point);
        if d < best_d {
            best_d = d;
            best_t = t;
        }
    }
    let mut t = best_t;
    for _ in 0..50 {
        let pt = spline_point(control_points, degree, knots, closed, t);
        let dt = spline_derivative(control_points, degree, knots, closed, t);
        let diff = Coordinate::new(pt.x() - point.x(), pt.y() - point.y());
        let f = diff.x() * diff.x() + diff.y() * diff.y();
        let df = 2.0 * (diff.x() * dt.x() + diff.y() * dt.y());
        if df.abs() < 1e-18 {
            break;
        }
        let step = f / df;
        let next = t - step;
        if !next.is_finite() || step.abs() < 1e-12 {
            break;
        }
        t = next.clamp(t_start, t_end);
    }
    let point_at = spline_point(control_points, degree, knots, closed, t);
    Some((t, point_at))
}

/// An open B-spline split exactly at parameter `t` (Boehm's subdivision):
/// inserting `t` to multiplicity `degree + 1` makes one control point sit
/// *on* the curve, and the control points decompose into two smaller
/// splines whose union is the original curve to the last sample.
///
/// Used by 2D fillet/trim (TASK-35.4) whenever a curve must end at a
/// parameter instead of an endpoint: the left half keeps `[t0, t]`, the
/// right half keeps `[t, t1]`, both with their own (clamped) knot vectors.
#[derive(Clone, Debug, PartialEq)]
pub struct BsplineSplit {
    pub left_control: Vec<Coordinate>,
    pub left_knots: Vec<f64>,
    pub right_control: Vec<Coordinate>,
    pub right_knots: Vec<f64>,
    /// The point on the curve at `t` — the halves' shared end.
    pub point: Coordinate,
}

/// Splits an open (clamped or uniform) B-spline at `t`. Closed splines are
/// rejected: their wrapped points make the split's parameter bookkeeping a
/// different problem, and no caller needs it yet. `t` must be strictly
/// inside the curve's parameter range.
pub fn split_bspline(
    control_points: &[Coordinate],
    degree: u16,
    knots: &[f64],
    t: f64,
) -> Option<BsplineSplit> {
    if control_points.len() < 2 || !t.is_finite() {
        return None;
    }
    let p: usize = (degree as usize).clamp(1, control_points.len() - 1);
    let knots = resolve_knots(control_points, p, knots, false);
    let n = control_points.len();
    let knot_count = n + p + 1;
    if knots.len() != knot_count {
        return None;
    }
    let (t_start, t_end) = (knots[p], knots[n]);
    if t <= t_start || t >= t_end {
        return None;
    }

    // Boehm knot insertion (The NURBS Book A5.1), repeated until `t`
    // reaches multiplicity p+1: at that multiplicity one control point
    // sits exactly on the curve and the control array decomposes into the
    // two exact halves. A mid-span parameter starts at multiplicity 0, so
    // this is p+1 insertions, not p.
    let mut pts: Vec<Coordinate> = control_points.to_vec();
    let mut knots: Vec<f64> = knots;
    let insertions = (p + 1).saturating_sub(
        knots.iter().filter(|&&u| (u - t).abs() <= f64::EPSILON).count(),
    );
    for _ in 0..insertions {
        let n_last = pts.len() - 1;
        let mut k = p;
        while k < n_last && knots[k + 1] <= t {
            k += 1;
        }
        let mut next = Vec::with_capacity(pts.len() + 1);
        next.extend_from_slice(&pts[0..=k.saturating_sub(p)]);
        for i in (k.saturating_sub(p - 1))..=k {
            let denom = knots[i + p] - knots[i];
            let alpha = if denom.abs() < f64::EPSILON {
                0.0
            } else {
                (t - knots[i]) / denom
            };
            let left = pts[i - 1];
            let right = pts[i];
            next.push(Coordinate::new(
                (1.0 - alpha) * left.x() + alpha * right.x(),
                (1.0 - alpha) * left.y() + alpha * right.y(),
            ));
        }
        next.extend_from_slice(&pts[k..]);
        pts = next;
        knots.insert(k + 1, t);
    }

    // `t` now has multiplicity p+1; the split cuts the control array at
    // the end of that block.
    let m = knots
        .iter()
        .rposition(|&u| (u - t).abs() <= f64::EPSILON * 4.0)?;
    let mid = m.checked_sub(p)?;
    if mid == 0 || mid >= pts.len() {
        return None;
    }
    let left_control = pts[..mid].to_vec();
    let left_knots = knots[..=m].to_vec();
    let right_control = pts[mid..].to_vec();
    // Each half keeps its own control-count + degree + 1 knot entries:
    // left = (0..=m), right = (mid..end), and the inserted block of `t`
    // (multiplicity p+1) is exactly the clamped seam on both sides.
    let right_knots = knots[mid..].to_vec();
    Some(BsplineSplit {
        // With `t` at multiplicity p+1, the right half's first control
        // point sits exactly on the curve -- the halves' shared end.
        point: right_control[0],
        left_control,
        left_knots,
        right_control,
        right_knots,
    })
}

/// The knot vector to evaluate against: the stored one when it is usable,
/// otherwise a generated uniform vector.
///
/// Clamped (open) splines repeat the end knots `p + 1` times so the curve
/// starts and ends *on* its first and last control points, which is what
/// makes a drawn spline touch the points the user clicked. A closed spline
/// is uniform throughout instead -- clamping would defeat the wrap.
fn resolve_knots(pts: &[Coordinate], p: usize, stored: &[f64], closed: bool) -> Vec<f64> {
    let n = pts.len();
    let required = n + p + 1;
    if !closed && stored.len() == required && stored.windows(2).all(|w| w[0] <= w[1]) {
        return stored.to_vec();
    }
    if closed {
        // Uniform: 0, 1, 2, ... -- every span the same width.
        (0..required).map(|i| i as f64).collect()
    } else {
        let interior = n - p; // number of distinct spans
        let mut k = Vec::with_capacity(required);
        k.extend(std::iter::repeat_n(0.0, p + 1));
        for i in 1..interior {
            k.push(i as f64);
        }
        k.extend(std::iter::repeat_n(interior as f64, p + 1));
        k
    }
}

/// One point on the curve, by de Boor's algorithm.
fn de_boor(pts: &[Coordinate], p: usize, knots: &[f64], t: f64) -> Coordinate {
    let n = pts.len();
    // The span `k` such that knots[k] <= t < knots[k+1], clamped into the
    // valid evaluation range.
    let mut k = p;
    while k < n - 1 && t >= knots[k + 1] {
        k += 1;
    }

    // Working set: the p+1 control points that influence this span.
    let mut d: Vec<Coordinate> = (0..=p).map(|j| pts[k + j - p]).collect();
    for r in 1..=p {
        for j in (r..=p).rev() {
            let i = j + k - p;
            let denom = knots[i + p + 1 - r] - knots[i];
            let alpha = if denom.abs() < f64::EPSILON {
                0.0
            } else {
                (t - knots[i]) / denom
            };
            d[j] = Coordinate::new(
                (1.0 - alpha) * d[j - 1].x() + alpha * d[j].x(),
                (1.0 - alpha) * d[j - 1].y() + alpha * d[j].y(),
            );
        }
    }
    d[p]
}

#[cfg(test)]
mod tests {
    use super::*;

    fn c(x: f64, y: f64) -> Coordinate {
        Coordinate::new(x, y)
    }

    /// TASK-35.4: `spline_point` evaluates an arbitrary parameter (here the
    /// middle of a clamped quadratic) while `sample_bspline` only draws the
    /// grid -- the two must agree, or every trim solve built on point-at-
    /// parameter is solving the wrong curve.
    #[test]
    fn spline_point_matches_the_sample_grid_at_arbitrary_parameters() {
        // Clamped quadratic through (0,0) -> (10,0) with control (5,5): the
        // curve is B(t) = (10t, 10t(1 - t)), i.e. y = x - x^2 / 10.
        let cps = vec![c(0.0, 0.0), c(5.0, 5.0), c(10.0, 0.0)];
        for t in [0.0, 0.25, 1.0 / 3.0, 0.5, 0.75, 0.999] {
            let got = spline_point(&cps, 2, &[], false, t);
            assert!(
                (got.y() - (got.x() - got.x() * got.x() / 10.0)).abs() < 1e-9,
                "t {t}: {got:?} is off the quadratic"
            );
        }
        let mid = spline_point(&cps, 2, &[], false, 0.5);
        assert!(mid.distance_to(&c(5.0, 2.5)) < 1e-9, "mid {mid:?}");
    }

    /// TASK-35.4: the closest-point solve returns the parameter (and the
    /// point) of minimum distance, here the tangency-adjacent interior point
    /// of the same quadratic.
    #[test]
    fn spline_closest_returns_the_parameter_and_point() {
        let cps = vec![c(0.0, 0.0), c(5.0, 5.0), c(10.0, 0.0)];
        let (t, point) = spline_closest(&cps, 2, &[], false, &c(5.0, 2.5)).expect("closest point");
        assert!((t - 0.5).abs() < 1e-6, "t was {t}");
        assert!(point.distance_to(&c(5.0, 2.5)) < 1e-6, "point was {point:?}");
    }

    /// TASK-35.4: the derivative at a parameter is the analytic tangent for
    /// the symmetric quadratic: horizontal (tangent to the line y = const).
    #[test]
    fn spline_derivative_is_the_tangent_direction() {
        let cps = vec![c(0.0, 0.0), c(5.0, 5.0), c(10.0, 0.0)];
        let d = spline_derivative(&cps, 2, &[], false, 0.5);
        assert!(d.x().abs() > 9.9 && d.y().abs() < 1e-6, "derivative was {d:?}");
    }

    #[test]
    fn too_few_points_pass_straight_through() {
        assert_eq!(sample_bspline(&[], 3, &[], false).len(), 0);
        assert_eq!(sample_bspline(&[c(0.0, 0.0)], 3, &[], false).len(), 1);
    }

    /// Two control points can only ever be a straight line, whatever degree
    /// is asked for -- the clamp has to hold or de Boor indexes out of range.
    #[test]
    fn two_points_are_a_line_at_any_degree() {
        for degree in [1u16, 2, 3, 5] {
            let out = sample_bspline(&[c(0.0, 0.0), c(10.0, 0.0)], degree, &[], false);
            assert_eq!(out.len(), 2, "degree {degree}");
        }
    }

    /// A clamped spline must start and end exactly on its outer control
    /// points -- that's what makes the drawn curve meet the clicked points.
    #[test]
    fn a_clamped_spline_touches_its_first_and_last_control_point() {
        let cps = vec![c(0.0, 0.0), c(10.0, 20.0), c(20.0, -10.0), c(30.0, 5.0)];
        let out = sample_bspline(&cps, 3, &[], false);
        let first = out.first().unwrap();
        let last = out.last().unwrap();
        assert!(
            (first.x() - 0.0).abs() < 1e-9 && (first.y() - 0.0).abs() < 1e-9,
            "{first:?}"
        );
        assert!(
            (last.x() - 30.0).abs() < 1e-9 && (last.y() - 5.0).abs() < 1e-9,
            "{last:?}"
        );
    }

    /// The exactness of `split_bspline`: re-sampling the two halves must
    /// reproduce the original curve's own samples on each side, the halves
    /// must join at the split point, and the split point must sit on the
    /// original curve.
    #[test]
    fn split_reproduces_the_original_curve_on_both_sides() {
        for t_ratio in [0.25, 0.5, 0.7] {
            let cps = vec![
                c(0.0, 0.0),
                c(14.0, 22.0),
                c(24.0, -12.0),
                c(38.0, 7.0),
                c(52.0, -4.0),
            ];
            let original = sample_bspline(&cps, 3, &[], false);
            let p = 3usize.clamp(1, cps.len() - 1);
            let knots = resolve_knots(&cps, p, &[], false);
            let (lo, hi) = (knots[p], knots[cps.len()]);
            let t = lo + (hi - lo) * t_ratio;
            let split = split_bspline(&cps, 3, &[], t).expect("interior split");

            // The halves join at the split point.
            let left_end = sample_bspline(&split.left_control, 3, &split.left_knots, false);
            let right_start = sample_bspline(&split.right_control, 3, &split.right_knots, false);
            let joint = left_end.last().copied().expect("left sample");
            assert!(
                joint.distance_to(&right_start.first().copied().expect("right sample")) < 1e-9,
                "halves must share the split point, got {joint:?} vs {:?}",
                right_start.first()
            );
            assert!(joint.distance_to(&split.point) < 1e-9);

            // Each half re-samples its own parameter range; both ranges are
            // absolute parameters of one curve, so sample i of a half maps
            // to the original's de Boor value at that same absolute
            // parameter.
            let check_half = |control: &[Coordinate],
                              half_knots: &[f64],
                              range_start: f64,
                              range_end: f64,
                              label: &str| {
                let samples = sample_bspline(control, 3, half_knots, false);
                assert!(samples.len() >= 2, "{label} half must sample");
                let pc = 3usize.clamp(1, control.len() - 1);
                for i in 0..samples.len() {
                    let f = i as f64 / (samples.len() - 1) as f64;
                    let absolute = range_start + (range_end - range_start) * f;
                    let knots0 = resolve_knots(&cps, pc, &[], false);
                    let expected = de_boor(&cps, pc, &knots0, absolute);
                    let got = &samples[i];
                    assert!(
                        got.distance_to(&expected) < 1e-9,
                        "{label} half drifts at f {f} (abs {absolute:.4}): {got:?} vs {expected:?}"
                    );
                }
            };
            // Ranges: the left covers [lo, t], the right [t, hi]; both
            // halves keep the inserted knot block, degree p, so the range
            // bounds read from their own knot vectors.
            let left_lo = split.left_knots[3usize.clamp(1, split.left_control.len() - 1)];
            let left_hi = split.left_knots[split.left_knots.len() - 4];
            let right_lo = split.right_knots[3usize.clamp(1, split.right_control.len() - 1)];
            let right_hi = split.right_knots[split.right_knots.len() - 4];
            check_half(&split.left_control, &split.left_knots, left_lo, left_hi, "left");
            check_half(&split.right_control, &split.right_knots, right_lo, right_hi, "right");
        }
    }

    /// Degenerate inputs are refused rather than invented: endpoints,
    /// outside values, closed splines, and too-few points.
    #[test]
    fn split_refuses_degenerate_requests() {
        let cps = vec![c(0.0, 0.0), c(10.0, 20.0), c(20.0, -10.0), c(30.0, 5.0)];
        assert!(split_bspline(&cps, 3, &[], 0.0).is_none(), "start endpoint");
        assert!(split_bspline(&cps, 3, &[], 3.0).is_none(), "end endpoint");
        assert!(split_bspline(&cps, 3, &[], -1.0).is_none(), "before range");
        assert!(split_bspline(&cps, 3, &[], 99.0).is_none(), "past range");
        assert!(split_bspline(&cps, 3, &[], f64::NAN).is_none(), "nan");
        assert!(split_bspline(&[], 3, &[], 1.0).is_none(), "empty");
        let closed = vec![c(0.0, 0.0), c(10.0, 0.0), c(5.0, 8.0)];
        assert!(split_bspline(&closed, 3, &[], 1.5).is_none(), "closed");
    }


    /// The whole point of the change: the curve must not be the control
    /// polygon. With a real degree-3 basis the interior samples bow away
    /// from the straight chords.
    #[test]
    fn the_curve_departs_from_the_control_polygon() {
        let cps = vec![c(0.0, 0.0), c(10.0, 20.0), c(20.0, -10.0), c(30.0, 5.0)];
        let out = sample_bspline(&cps, 3, &[], false);
        assert!(
            out.len() > cps.len() * 4,
            "should be densely sampled, got {}",
            out.len()
        );
        // No interior sample should land on the middle control points --
        // a cubic B-spline approximates them, it doesn't interpolate them.
        let hits_a_control_point = out
            .iter()
            .any(|s| (s.x() - 10.0).abs() < 1e-6 && (s.y() - 20.0).abs() < 1e-6);
        assert!(
            !hits_a_control_point,
            "cubic B-spline should not pass through P1"
        );
    }

    /// Sampling has to stay inside the control points' bounding box --
    /// the convex-hull property. A blown index or bad knot vector shows up
    /// here as a wild coordinate.
    #[test]
    fn samples_stay_within_the_control_hull() {
        let cps = vec![
            c(0.0, 0.0),
            c(10.0, 20.0),
            c(20.0, -10.0),
            c(30.0, 5.0),
            c(40.0, 12.0),
        ];
        for closed in [false, true] {
            for degree in [2u16, 3, 4] {
                for s in sample_bspline(&cps, degree, &[], closed) {
                    assert!(
                        s.x() >= -1e-9 && s.x() <= 40.0 + 1e-9,
                        "x {} closed={closed} deg={degree}",
                        s.x()
                    );
                    assert!(
                        s.y() >= -10.0 - 1e-9 && s.y() <= 20.0 + 1e-9,
                        "y {} closed={closed} deg={degree}",
                        s.y()
                    );
                }
            }
        }
    }

    /// A closed spline comes back to where it started, and does it smoothly
    /// (the seam is an ordinary joint, not a corner).
    #[test]
    fn a_closed_spline_returns_to_its_start() {
        let cps = vec![c(0.0, 0.0), c(20.0, 0.0), c(20.0, 20.0), c(0.0, 20.0)];
        let out = sample_bspline(&cps, 3, &[], true);
        let first = out.first().unwrap();
        let last = out.last().unwrap();
        let gap = ((last.x() - first.x()).powi(2) + (last.y() - first.y()).powi(2)).sqrt();
        assert!(gap < 1e-6, "closed curve should meet itself, gap was {gap}");
    }

    /// A knot vector of the wrong length must be ignored rather than
    /// panicking -- DXF imports can and do carry inconsistent ones.
    #[test]
    fn a_bad_stored_knot_vector_falls_back_to_uniform() {
        let cps = vec![c(0.0, 0.0), c(10.0, 20.0), c(20.0, -10.0), c(30.0, 5.0)];
        let out = sample_bspline(&cps, 3, &[0.0, 1.0, 2.0], false);
        assert!(out.len() > 4);
        let first = out.first().unwrap();
        assert!((first.x()).abs() < 1e-9 && (first.y()).abs() < 1e-9);
    }

    fn max_radius_error(samples: &[Coordinate]) -> f64 {
        samples
            .iter()
            .map(|s| ((s.x() * s.x() + s.y() * s.y()).sqrt() - 1.0).abs())
            .fold(0.0, f64::max)
    }

    /// Weighted quarter circle: one rational quadratic arc is exact, so every
    /// sample sits on the unit circle and the middle lands on the 45 degree point.
    #[test]
    fn nurbs_quarter_circle_stays_on_the_unit_circle() {
        use std::f64::consts::FRAC_1_SQRT_2;
        let cps = vec![c(1.0, 0.0), c(1.0, 1.0), c(0.0, 1.0)];
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let out = sample_nurbs(&cps, 2, &knots, &[1.0, FRAC_1_SQRT_2, 1.0], false);
        for s in &out {
            assert!(
                (s.x() * s.x() + s.y() * s.y() - 1.0).abs() < 1e-12,
                "{s:?} is off the circle"
            );
        }
        let mid = out[out.len() / 2];
        assert!(
            mid.distance_to(&c(FRAC_1_SQRT_2, FRAC_1_SQRT_2)) < 1e-12,
            "middle was {mid:?}"
        );
        assert!(out[0].distance_to(&c(1.0, 0.0)) < 1e-12, "start {:?}", out[0]);
        let end = out.last().unwrap();
        assert!(end.distance_to(&c(0.0, 1.0)) < 1e-12, "end {end:?}");
    }

    /// The standard 9-point rational quadratic full circle: every sample must
    /// lie on the unit circle.
    #[test]
    fn nurbs_full_circle_stays_on_the_unit_circle() {
        use std::f64::consts::FRAC_1_SQRT_2 as R;
        let cps = vec![
            c(1.0, 0.0),
            c(1.0, 1.0),
            c(0.0, 1.0),
            c(-1.0, 1.0),
            c(-1.0, 0.0),
            c(-1.0, -1.0),
            c(0.0, -1.0),
            c(1.0, -1.0),
            c(1.0, 0.0),
        ];
        let weights = [1.0, R, 1.0, R, 1.0, R, 1.0, R, 1.0];
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let out = sample_nurbs(&cps, 2, &knots, &weights, false);
        assert!(out.len() > 100, "sampled {} points", out.len());
        let err = max_radius_error(&out);
        assert!(err < 1e-12, "largest radius error {err}");
    }

    /// Unit weights are an ordinary B-spline, open or closed.
    #[test]
    fn nurbs_with_unit_weights_matches_bspline() {
        let cps = vec![c(0.0, 0.0), c(10.0, 20.0), c(20.0, -10.0), c(30.0, 5.0), c(40.0, 12.0)];
        for closed in [false, true] {
            for degree in [2u16, 3] {
                let a = sample_nurbs(&cps, degree, &[], &[1.0; 5], closed);
                let b = sample_bspline(&cps, degree, &[], closed);
                assert_eq!(a.len(), b.len(), "deg {degree} closed {closed}");
                for (x, y) in a.iter().zip(&b) {
                    assert!(
                        x.distance_to(y) < 1e-12,
                        "deg {degree} closed {closed}: {x:?} vs {y:?}"
                    );
                }
            }
        }
    }

    /// Wrong-length, zero, negative and NaN weights fall back to sample_bspline
    /// exactly, open and closed.
    #[test]
    fn nurbs_bad_weights_fall_back_to_bspline_exactly() {
        let cps = vec![c(0.0, 0.0), c(10.0, 20.0), c(20.0, -10.0), c(30.0, 5.0)];
        let bad: [&[f64]; 4] = [
            &[1.0, 2.0, 3.0],
            &[1.0, 0.0, 1.0, 1.0],
            &[1.0, -2.0, 1.0, 1.0],
            &[1.0, f64::NAN, 1.0, 1.0],
        ];
        for closed in [false, true] {
            let want = sample_bspline(&cps, 3, &[], closed);
            for w in bad {
                let got = sample_nurbs(&cps, 3, &[], w, closed);
                assert_eq!(got, want, "weights {w:?} closed {closed}");
            }
        }
    }

    /// A closed weighted spline meets its own start, like the unweighted one.
    #[test]
    fn closed_nurbs_returns_to_its_start() {
        let cps = vec![c(0.0, 0.0), c(20.0, 0.0), c(20.0, 20.0), c(0.0, 20.0)];
        let out = sample_nurbs(&cps, 3, &[], &[1.0, 2.0, 1.0, 0.5], true);
        let first = out.first().unwrap();
        let last = out.last().unwrap();
        let gap = ((last.x() - first.x()).powi(2) + (last.y() - first.y()).powi(2)).sqrt();
        assert!(gap < 1e-6, "closed weighted curve gap was {gap}");
    }

    /// A heavier weight pulls the curve closer to its control point.
    #[test]
    fn heavier_weight_pulls_the_curve_toward_its_control_point() {
        let cps = vec![c(0.0, 0.0), c(20.0, 0.0), c(20.0, 20.0), c(0.0, 20.0)];
        let nearest = |w: &[f64]| {
            sample_nurbs(&cps, 3, &[], w, true)
                .iter()
                .map(|s| s.distance_to(&cps[0]))
                .fold(f64::INFINITY, f64::min)
        };
        let light = nearest(&[1.0, 1.0, 1.0, 1.0]);
        let heavy = nearest(&[4.0, 1.0, 1.0, 1.0]);
        assert!(heavy < light, "heavy {heavy} should be closer than light {light}");
    }
}
