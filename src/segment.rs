//! Polyline segments with arcs, expressed the DXF/AutoCAD way: each polyline
//! vertex carries a *bulge* `b = tan(sweep / 4)` describing the arc from that
//! vertex to the next (0 = straight, positive = counter-clockwise).
//!
//! Bulge is a compact storage form but a poor working form: rendering,
//! picking and snapping all want a centre, radius and angular range. This
//! module converts between the two and offers the AutoCAD polyline-arc input
//! methods (three point, tangent, centre/end, angle, radius) as functions that
//! each reduce to a bulge, so a tool only ever stores one number per segment.
//!
//! The centre formula is the standard DXF one; the tests re-derive it and
//! check hand-computed values as a cross-check.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use crate::Coordinate;

/// Bulges smaller than this are treated as straight: the radius would be
/// astronomically large and the arc indistinguishable from its chord.
const MIN_BULGE: f64 = 1e-9;

/// Two points closer than this are the same point.
const COINCIDENT: f64 = 1e-12;

/// A circular arc as centre, radius and signed sweep.
///
/// Angles are radians. `sweep` is signed (counter-clockwise positive) and
/// `|sweep| < 2*PI`; a full circle is not a polyline segment.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ArcSeg {
    /// Centre of the circle the arc lies on.
    pub center: Coordinate,
    /// Circle radius; always positive.
    pub radius: f64,
    /// Angle of the arc's first point as seen from the centre, radians.
    pub start_angle: f64,
    /// Signed angular extent, radians: positive is counter-clockwise.
    pub sweep: f64,
}

impl ArcSeg {
    fn point_at_angle(&self, angle: f64) -> Coordinate {
        Coordinate::new(
            self.center.x() + self.radius * angle.cos(),
            self.center.y() + self.radius * angle.sin(),
        )
    }

    /// True when `angle` lies within the swept range (inclusive).
    fn contains_angle(&self, angle: f64) -> bool {
        let rel = if self.sweep >= 0.0 {
            (angle - self.start_angle).rem_euclid(TAU)
        } else {
            (self.start_angle - angle).rem_euclid(TAU)
        };
        rel <= self.sweep.abs()
    }
}

/// One segment of a polyline: straight, or an arc from `a` to `b`.
///
/// The arc variant keeps the endpoints alongside the [`ArcSeg`] so callers get
/// exact vertex positions back instead of recomputed ones.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PolySeg {
    /// A straight segment.
    Line {
        /// First point.
        a: Coordinate,
        /// Last point.
        b: Coordinate,
    },
    /// A circular arc travelling from `a` to `b`.
    Arc {
        /// First point (the arc's start).
        a: Coordinate,
        /// Last point (the arc's end).
        b: Coordinate,
        /// The circle and sweep through `a` and `b`.
        arc: ArcSeg,
    },
}

/// The arc described by a bulge on the chord `a`->`b`.
///
/// Returns `None` when the segment is straight (`|bulge| < 1e-9`) or the
/// chord has no length, so callers can treat `None` as "draw a line".
///
/// The centre sits on the chord's left normal at `c/2 * (1-b^2) / (2b)` from
/// the midpoint; the sign of `b` flips it for clockwise arcs, and it passes
/// through the midpoint for a semicircle (`b = 1`).
pub fn bulge_to_arc(a: Coordinate, b: Coordinate, bulge: f64) -> Option<ArcSeg> {
    let chord = a.distance_to(&b);
    // `!is_finite` also rejects NaN, which every comparison below would let
    // through (NaN < x is false).
    if !bulge.is_finite() || !chord.is_finite() || bulge.abs() < MIN_BULGE || chord < COINCIDENT {
        return None;
    }
    let off = (chord / 2.0) * (1.0 - bulge * bulge) / (2.0 * bulge);
    let (nx, ny) = (-(b.y() - a.y()) / chord, (b.x() - a.x()) / chord);
    let mid = a.lerp(&b, 0.5);
    let center = Coordinate::new(mid.x() + nx * off, mid.y() + ny * off);
    Some(ArcSeg {
        center,
        radius: (chord / 2.0) * (1.0 + bulge * bulge) / (2.0 * bulge.abs()),
        start_angle: center.angle_to(&a),
        sweep: 4.0 * bulge.atan(),
    })
}

/// The bulge that reproduces `arc`'s sweep (`tan(sweep / 4)`).
pub fn arc_to_bulge(arc: &ArcSeg) -> f64 {
    (arc.sweep / 4.0).tan()
}

/// Bulge of the arc from `a` through `mid` to `b` (AutoCAD's "Second point").
///
/// The winding follows the order a -> mid -> b. `None` when the points are
/// collinear or coincident, since no finite circle passes through them.
pub fn bulge_from_three_points(a: Coordinate, mid: Coordinate, b: Coordinate) -> Option<f64> {
    if ![a, mid, b]
        .iter()
        .all(|p| p.x().is_finite() && p.y().is_finite())
    {
        return None;
    }
    let (u, v) = (mid - a, b - mid);
    let cross = u.x() * v.y() - u.y() * v.x();
    let scale = a.distance_to(&mid) * mid.distance_to(&b);
    if scale < COINCIDENT || cross.abs() <= 1e-12 * scale {
        return None;
    }
    // Circumcentre of a, mid, b.
    let (bx, by) = (mid.x() - a.x(), mid.y() - a.y());
    let (cx, cy) = (b.x() - a.x(), b.y() - a.y());
    let d = 2.0 * (bx * cy - by * cx);
    if d.abs() < COINCIDENT {
        return None;
    }
    let (b2, c2) = (bx * bx + by * by, cx * cx + cy * cy);
    let center = Coordinate::new(
        a.x() + (cy * b2 - by * c2) / d,
        a.y() + (bx * c2 - cx * b2) / d,
    );
    let sweep = directed_sweep(center.angle_to(&a), center.angle_to(&b), cross > 0.0)?;
    Some((sweep / 4.0).tan())
}

/// Bulge of the arc leaving `a` along `tangent_angle` and ending at `b`
/// (AutoCAD's "Direction" option, used to continue smoothly from a line).
///
/// The angle between the tangent and the chord is half the sweep. `None` when
/// the chord has no length or the tangent points directly away from `b`
/// (that would need a full circle). A tangent along the chord gives a straight
/// segment, bulge 0.
pub fn bulge_from_tangent(a: Coordinate, tangent_angle: f64, b: Coordinate) -> Option<f64> {
    let chord = a.distance_to(&b);
    if !tangent_angle.is_finite() || !chord.is_finite() || chord < COINCIDENT {
        return None;
    }
    let d = wrap_pi(a.angle_to(&b) - tangent_angle);
    if d.abs() > PI - 1e-9 {
        return None;
    }
    Some((d / 2.0).tan())
}

/// Bulge of the arc from `a` around `center` to the direction of `b`
/// (AutoCAD's "CEnter" then end point).
///
/// The radius is `|center a|`; `b` only fixes the end *direction* from the
/// centre. The returned bulge is applied to the chord `a`->`b`, so if `b` is
/// not on the circle the resulting arc keeps the sweep but not the centre.
/// Callers that need the centre preserved must project `b` onto the circle
/// first (the polyline tool passes the raw click, as AutoCAD's CEnter does,
/// so this function deliberately does not reject off-circle ends). `ccw` picks
/// the winding, which can mean the long way round. `None` when the radius is
/// zero or the end angle equals the start.
pub fn bulge_from_center_end(
    a: Coordinate,
    center: Coordinate,
    b: Coordinate,
    ccw: bool,
) -> Option<f64> {
    if center.distance_to(&a) < COINCIDENT || center.distance_to(&b) < COINCIDENT {
        return None;
    }
    let sweep = directed_sweep(center.angle_to(&a), center.angle_to(&b), ccw)?;
    Some((sweep / 4.0).tan())
}

/// Bulge for a signed included angle in radians (AutoCAD's "Angle" option).
///
/// `None` for a zero angle, a full turn or more, or a zero-length chord.
pub fn bulge_from_angle(a: Coordinate, b: Coordinate, included_angle: f64) -> Option<f64> {
    if !included_angle.is_finite()
        || !a.distance_to(&b).is_finite()
        || a.distance_to(&b) < COINCIDENT
        || included_angle.abs() < MIN_BULGE
        || included_angle.abs() >= TAU - 1e-9
    {
        return None;
    }
    Some((included_angle / 4.0).tan())
}

/// Bulge for an arc of the given `radius` from `a` to `b` (AutoCAD's
/// "Radius" option). `ccw` picks the winding and `major` the long way round.
///
/// `None` when the radius is not positive, the chord has no length, or the
/// radius is too small to span the chord (`radius < chord/2`). A radius equal
/// to half the chord within tolerance is accepted as a semicircle.
pub fn bulge_from_radius(
    a: Coordinate,
    b: Coordinate,
    radius: f64,
    ccw: bool,
    major: bool,
) -> Option<f64> {
    let chord = a.distance_to(&b);
    if !chord.is_finite()
        || !radius.is_finite()
        || chord < COINCIDENT
        || radius <= 0.0
        || radius < chord / 2.0 - 1e-9
    {
        return None;
    }
    let minor = 2.0 * (chord / (2.0 * radius)).min(1.0).asin();
    let sweep = if major { TAU - minor } else { minor };
    let bulge = (sweep / 4.0).tan();
    Some(if ccw { bulge } else { -bulge })
}

/// Splits a polyline into line and arc segments.
///
/// `bulges[i]` belongs to the segment leaving `vertices[i]`; an empty or
/// short slice means straight for the missing entries. A closed polyline adds
/// the segment from the last vertex back to the first, using the last
/// vertex's bulge. Fewer than two vertices yields no segments.
pub fn polyline_segments(vertices: &[Coordinate], bulges: &[f64], closed: bool) -> Vec<PolySeg> {
    let n = vertices.len();
    if n < 2 {
        return Vec::new();
    }
    let count = if closed { n } else { n - 1 };
    (0..count)
        .map(|i| {
            let (a, b) = (vertices[i], vertices[(i + 1) % n]);
            let bulge = bulges.get(i).copied().unwrap_or(0.0);
            match bulge_to_arc(a, b, bulge) {
                Some(arc) => PolySeg::Arc { a, b, arc },
                None => PolySeg::Line { a, b },
            }
        })
        .collect()
}

impl PolySeg {
    /// Point at parameter `t` (0 = start, 1 = end), linear in arc length.
    pub fn point_at(&self, t: f64) -> Coordinate {
        match self {
            PolySeg::Line { a, b } => a.lerp(b, t),
            PolySeg::Arc { arc, .. } => arc.point_at_angle(arc.start_angle + arc.sweep * t),
        }
    }

    /// Closest point on the segment to `p`.
    ///
    /// For an arc, a point outside the swept range snaps to the nearer
    /// endpoint rather than to the rest of the circle, which is not part of
    /// the polyline.
    pub fn nearest(&self, p: Coordinate) -> Coordinate {
        match self {
            PolySeg::Line { a, b } => {
                let d = *b - *a;
                let len2 = d.x() * d.x() + d.y() * d.y();
                if len2 < COINCIDENT * COINCIDENT {
                    return *a;
                }
                let t =
                    (((p.x() - a.x()) * d.x() + (p.y() - a.y()) * d.y()) / len2).clamp(0.0, 1.0);
                a.lerp(b, t)
            }
            PolySeg::Arc { a, b, arc } => {
                if p.distance_to(&arc.center) < COINCIDENT {
                    return *a;
                }
                let ang = arc.center.angle_to(&p);
                if arc.contains_angle(ang) {
                    arc.point_at_angle(ang)
                } else if p.distance_to(a) <= p.distance_to(b) {
                    *a
                } else {
                    *b
                }
            }
        }
    }

    /// Axis-aligned bounds as `(min, max)`. Arc bounds include any circle
    /// extremes (0, 90, 180, 270 degrees) inside the sweep, not just the ends.
    pub fn bounds(&self) -> (Coordinate, Coordinate) {
        let (a, b) = match self {
            PolySeg::Line { a, b } | PolySeg::Arc { a, b, .. } => (*a, *b),
        };
        let (mut lo, mut hi) = (
            Coordinate::new(a.x().min(b.x()), a.y().min(b.y())),
            Coordinate::new(a.x().max(b.x()), a.y().max(b.y())),
        );
        if let PolySeg::Arc { arc, .. } = self {
            for k in 0..4 {
                let ang = k as f64 * FRAC_PI_2;
                if arc.contains_angle(ang) {
                    let p = arc.point_at_angle(ang);
                    lo = Coordinate::new(lo.x().min(p.x()), lo.y().min(p.y()));
                    hi = Coordinate::new(hi.x().max(p.x()), hi.y().max(p.y()));
                }
            }
        }
        (lo, hi)
    }

    /// Midpoint along the segment (arc midpoint for arcs, not the chord's).
    pub fn midpoint(&self) -> Coordinate {
        self.point_at(0.5)
    }

    /// Polyline approximation whose chords deviate from the true arc by at
    /// most `max_sagitta`. Always starts exactly at `a` and ends exactly at
    /// `b`; a line is just its two endpoints.
    pub fn tessellate(&self, max_sagitta: f64) -> Vec<Coordinate> {
        match self {
            PolySeg::Line { a, b } => vec![*a, *b],
            PolySeg::Arc { a, b, arc } => {
                // sagitta s = r(1 - cos(step/2))  =>  step = 2 acos(1 - s/r)
                let ratio = (max_sagitta / arc.radius).clamp(1e-12, 1.0);
                let step = 2.0 * (1.0 - ratio).acos();
                let n = ((arc.sweep.abs() / step.max(1e-6)).ceil() as usize).clamp(1, 100_000);
                let mut pts = Vec::with_capacity(n + 1);
                pts.push(*a);
                for i in 1..n {
                    pts.push(arc.point_at_angle(arc.start_angle + arc.sweep * i as f64 / n as f64));
                }
                pts.push(*b);
                pts
            }
        }
    }

    /// Direction of travel at the segment's end, in radians. Lets the next
    /// segment (a tangent arc) continue smoothly from this one. Normalised to
    /// `(-PI, PI]`.
    pub fn end_tangent_angle(&self) -> f64 {
        match self {
            PolySeg::Line { a, b } => a.angle_to(b),
            PolySeg::Arc { arc, .. } => {
                let end = arc.start_angle + arc.sweep;
                let quarter = if arc.sweep >= 0.0 {
                    FRAC_PI_2
                } else {
                    -FRAC_PI_2
                };
                wrap_pi(end + quarter)
            }
        }
    }
}

/// Wraps an angle into `(-PI, PI]`.
fn wrap_pi(angle: f64) -> f64 {
    let w = (angle + PI).rem_euclid(TAU) - PI;
    if w <= -PI { PI } else { w }
}

/// Signed sweep from `start` to `end` going the given way round:
/// `[0, 2*PI)` counter-clockwise, `(-2*PI, 0]` clockwise. `None` for a
/// non-finite angle, a sweep that is (within 1e-9) zero, or one that rounds up
/// to a full turn: `rem_euclid` can return exactly `TAU` for a tiny negative
/// input, and `tan(TAU/4)` is ~1e16, an arc no one drew.
fn directed_sweep(start: f64, end: f64, ccw: bool) -> Option<f64> {
    let sweep = if ccw {
        (end - start).rem_euclid(TAU)
    } else {
        -(start - end).rem_euclid(TAU)
    };
    (sweep.is_finite() && sweep.abs() >= 1e-9 && sweep.abs() < TAU - 1e-9).then_some(sweep)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{FRAC_PI_2, PI};

    fn c(x: f64, y: f64) -> Coordinate {
        Coordinate::new(x, y)
    }
    fn close(a: Coordinate, b: Coordinate) -> bool {
        a.distance_to(&b) < 1e-9
    }

    #[test]
    fn bulge_round_trips_through_arc() {
        let (a, b) = (c(0.0, 0.0), c(4.0, 1.0));
        for bulge in [0.5, -0.5, 1.0, 0.001] {
            let arc = bulge_to_arc(a, b, bulge).unwrap();
            assert!((arc_to_bulge(&arc) - bulge).abs() < 1e-9, "bulge {bulge}");
            // Endpoints land on the chord ends.
            let seg = PolySeg::Arc { a, b, arc };
            assert!(close(seg.point_at(0.0), a));
            assert!(close(seg.point_at(1.0), b));
        }
    }

    #[test]
    fn semicircle_has_radius_half_chord() {
        let arc = bulge_to_arc(c(0.0, 0.0), c(6.0, 0.0), 1.0).unwrap();
        assert!((arc.radius - 3.0).abs() < 1e-9);
        assert!(close(arc.center, c(3.0, 0.0)));
        assert!((arc.sweep - PI).abs() < 1e-9);
    }

    #[test]
    fn tiny_bulge_is_straight() {
        assert!(bulge_to_arc(c(0.0, 0.0), c(1.0, 0.0), 1e-10).is_none());
        assert!(bulge_to_arc(c(1.0, 1.0), c(1.0, 1.0), 0.5).is_none());
    }

    #[test]
    fn bulge_centre_and_radius_match_hand_values() {
        // Chord (0,0)-(2,0): bulge 0.5 puts the centre 0.75 up the left
        // normal and gives radius 1.25 (3-4-5 triangle with half chord 1).
        let (a, b) = (c(0.0, 0.0), c(2.0, 0.0));
        let ccw = bulge_to_arc(a, b, 0.5).unwrap();
        assert!(close(ccw.center, c(1.0, 0.75)));
        assert!((ccw.radius - 1.25).abs() < 1e-9);
        assert!((ccw.start_angle - (-0.75_f64).atan2(-1.0)).abs() < 1e-9);
        // The negative bulge mirrors it below the chord.
        let cw = bulge_to_arc(a, b, -0.5).unwrap();
        assert!(close(cw.center, c(1.0, -0.75)));
        assert!((cw.sweep + ccw.sweep).abs() < 1e-9);
        // Bulge above 1 is a major arc: centre on the far side of the chord.
        let major = bulge_to_arc(a, b, 2.0).unwrap();
        assert!(close(major.center, c(1.0, -0.75)));
        assert!((major.radius - 1.25).abs() < 1e-9);
    }

    #[test]
    fn three_point_arc_passes_through_middle() {
        let r = 5.0;
        let (a, b) = (c(r, 0.0), c(0.0, r));
        let mid = c(r * (PI / 4.0).cos(), r * (PI / 4.0).sin());
        let bulge = bulge_from_three_points(a, mid, b).unwrap();
        let seg = PolySeg::Arc {
            a,
            b,
            arc: bulge_to_arc(a, b, bulge).unwrap(),
        };
        assert!(close(seg.point_at(0.5), mid));
        // Opposite winding gives the opposite sign.
        let rev = bulge_from_three_points(b, mid, a).unwrap();
        assert!((rev + bulge).abs() < 1e-9);
    }

    #[test]
    fn major_arc_three_point_has_large_bulge() {
        // a -> (0,5) -> (0,-5) on a r=5 circle sweeps 270 degrees ccw.
        let (a, mid, b) = (c(5.0, 0.0), c(0.0, 5.0), c(0.0, -5.0));
        let bulge = bulge_from_three_points(a, mid, b).unwrap();
        assert!((bulge - (3.0 * PI / 8.0).tan()).abs() < 1e-9);
        assert!(bulge > 1.0);
        let arc = bulge_to_arc(a, b, bulge).unwrap();
        assert!(close(arc.center, c(0.0, 0.0)));
        assert!((arc.sweep - 1.5 * PI).abs() < 1e-9);
    }

    #[test]
    fn tangent_along_chord_is_straight_and_away_is_none() {
        let (a, b) = (c(0.0, 0.0), c(3.0, 0.0));
        assert_eq!(bulge_from_tangent(a, 0.0, b), Some(0.0));
        assert!(bulge_from_tangent(a, PI, b).is_none());
        assert!(bulge_from_tangent(a, 0.3, a).is_none());
    }

    #[test]
    fn center_end_off_circle_end_keeps_sweep_not_centre() {
        // b is 5 from the centre but a is 2: only b's direction is used.
        let (center, a, b) = (c(0.0, 0.0), c(2.0, 0.0), c(0.0, 5.0));
        let bulge = bulge_from_center_end(a, center, b, true).unwrap();
        assert!((bulge - (PI / 8.0).tan()).abs() < 1e-9);
        let arc = bulge_to_arc(a, b, bulge).unwrap();
        assert!((arc.sweep - FRAC_PI_2).abs() < 1e-9);
        assert!(!close(arc.center, center), "documented: centre is not kept");
    }

    #[test]
    fn nearly_full_turn_sweeps_are_rejected() {
        // atan2 of a tiny negative y is a tiny negative angle, so a ccw sweep
        // from angle 0 rem_euclids to exactly TAU.
        let (center, a) = (c(0.0, 0.0), c(1.0, 0.0));
        assert!(bulge_from_center_end(a, center, c(1.0, -1e-17), true).is_none());
        assert!(bulge_from_center_end(a, center, c(1.0, 1e-17), false).is_none());
        assert!(bulge_from_angle(a, c(2.0, 0.0), TAU).is_none());
    }

    #[test]
    fn non_finite_inputs_give_none() {
        let (a, b) = (c(0.0, 0.0), c(2.0, 0.0));
        let nan = f64::NAN;
        let inf = f64::INFINITY;
        assert!(bulge_to_arc(a, b, nan).is_none());
        assert!(bulge_to_arc(a, b, inf).is_none());
        assert!(bulge_to_arc(a, c(nan, 0.0), 0.5).is_none());
        assert!(bulge_from_three_points(a, c(1.0, nan), b).is_none());
        assert!(bulge_from_tangent(a, nan, b).is_none());
        assert!(bulge_from_tangent(a, 0.0, c(inf, 0.0)).is_none());
        assert!(bulge_from_center_end(a, c(1.0, 1.0), c(nan, 0.0), true).is_none());
        assert!(bulge_from_angle(a, b, nan).is_none());
        assert!(bulge_from_radius(a, b, nan, true, false).is_none());
        assert!(bulge_from_radius(a, b, inf, true, false).is_none());
        assert!(bulge_from_radius(a, c(nan, 0.0), 1.0, true, false).is_none());
    }

    #[test]
    fn collinear_three_points_is_none() {
        assert!(bulge_from_three_points(c(0.0, 0.0), c(1.0, 1.0), c(2.0, 2.0)).is_none());
        assert!(bulge_from_three_points(c(0.0, 0.0), c(0.0, 0.0), c(2.0, 2.0)).is_none());
    }

    #[test]
    fn tangent_arc_leaves_start_along_tangent() {
        let (a, b) = (c(1.0, 1.0), c(4.0, 3.0));
        for t in [0.0_f64, 0.4, -0.9, 2.0] {
            let bulge = bulge_from_tangent(a, t, b).unwrap();
            let arc = bulge_to_arc(a, b, bulge).unwrap();
            let start_tan = arc.start_angle + arc.sweep.signum() * FRAC_PI_2;
            let d = (start_tan - t + PI).rem_euclid(2.0 * PI) - PI;
            assert!(d.abs() < 1e-9, "tangent {t}");
        }
    }

    #[test]
    fn center_end_matches_radius() {
        let center = c(2.0, 3.0);
        let a = c(5.0, 3.0);
        let b = c(2.0, 6.0);
        let bulge = bulge_from_center_end(a, center, b, true).unwrap();
        let arc = bulge_to_arc(a, b, bulge).unwrap();
        assert!((arc.radius - 3.0).abs() < 1e-9);
        assert!(close(arc.center, center));
        assert!((arc.sweep - FRAC_PI_2).abs() < 1e-9);
        // Clockwise takes the long way round.
        let cw = bulge_from_center_end(a, center, b, false).unwrap();
        let arc = bulge_to_arc(a, b, cw).unwrap();
        assert!((arc.sweep + 1.5 * PI).abs() < 1e-9);
        assert!(close(arc.center, center));
    }

    #[test]
    fn angle_and_radius_forms_agree() {
        let (a, b) = (c(0.0, 0.0), c(2.0, 0.0));
        let angle = FRAC_PI_2;
        let by_angle = bulge_from_angle(a, b, angle).unwrap();
        let radius = bulge_to_arc(a, b, by_angle).unwrap().radius;
        let by_radius = bulge_from_radius(a, b, radius, true, false).unwrap();
        assert!((by_angle - by_radius).abs() < 1e-9);
        let major = bulge_from_radius(a, b, radius, true, true).unwrap();
        assert!((bulge_to_arc(a, b, major).unwrap().sweep - (2.0 * PI - angle)).abs() < 1e-9);
        let cw = bulge_from_radius(a, b, radius, false, false).unwrap();
        assert!((cw + by_angle).abs() < 1e-9);
        assert!(bulge_from_radius(a, b, 0.5, true, false).is_none());
        assert!((bulge_from_angle(a, b, -angle).unwrap() + by_angle).abs() < 1e-9);
    }

    #[test]
    fn nearest_on_arc_is_on_the_arc_and_in_sweep() {
        // Upper semicircle from (-1,0) to (1,0) (clockwise over the top).
        let (a, b) = (c(-1.0, 0.0), c(1.0, 0.0));
        let arc = bulge_to_arc(a, b, -1.0).unwrap();
        let seg = PolySeg::Arc { a, b, arc };
        let n = seg.nearest(c(0.0, 5.0));
        assert!(close(n, c(0.0, 1.0)));
        // Below the chord the nearest point is an endpoint, not the lower circle.
        let n = seg.nearest(c(0.9, -3.0));
        assert!(close(n, b));
        let n = seg.nearest(c(-0.9, -3.0));
        assert!(close(n, a));
        let line = PolySeg::Line { a, b };
        assert!(close(line.nearest(c(0.5, 4.0)), c(0.5, 0.0)));
        assert!(close(line.nearest(c(9.0, 4.0)), b));
    }

    #[test]
    fn bounds_include_arc_extremes() {
        let (a, b) = (c(-1.0, 0.0), c(1.0, 0.0));
        let seg = PolySeg::Arc {
            a,
            b,
            arc: bulge_to_arc(a, b, -1.0).unwrap(),
        };
        let (lo, hi) = seg.bounds();
        assert!(close(lo, c(-1.0, 0.0)));
        assert!(close(hi, c(1.0, 1.0)));
        assert!(close(seg.midpoint(), c(0.0, 1.0)));
    }

    #[test]
    fn end_tangent_follows_direction() {
        let (a, b) = (c(-1.0, 0.0), c(1.0, 0.0));
        let line = PolySeg::Line { a, b };
        assert!(line.end_tangent_angle().abs() < 1e-9);
        // CW over the top ends heading straight down.
        let cw = PolySeg::Arc {
            a,
            b,
            arc: bulge_to_arc(a, b, -1.0).unwrap(),
        };
        assert!((cw.end_tangent_angle() + FRAC_PI_2).abs() < 1e-9);
        let ccw = PolySeg::Arc {
            a,
            b,
            arc: bulge_to_arc(a, b, 1.0).unwrap(),
        };
        assert!((ccw.end_tangent_angle() - FRAC_PI_2).abs() < 1e-9);
    }

    #[test]
    fn tessellation_stays_within_sagitta() {
        let (a, b) = (c(0.0, 0.0), c(10.0, 0.0));
        let arc = bulge_to_arc(a, b, 0.8).unwrap();
        let seg = PolySeg::Arc { a, b, arc };
        let sag = 0.01;
        let pts = seg.tessellate(sag);
        assert!(pts.len() > 3);
        assert!(close(pts[0], a));
        assert!(close(*pts.last().unwrap(), b));
        for w in pts.windows(2) {
            let half = w[0].distance_to(&w[1]) / 2.0;
            let s = arc.radius - (arc.radius * arc.radius - half * half).sqrt();
            assert!(s <= sag + 1e-9, "sagitta {s}");
        }
        for p in &pts {
            assert!((p.distance_to(&arc.center) - arc.radius).abs() < 1e-9);
        }
        let line = PolySeg::Line { a, b };
        assert_eq!(line.tessellate(sag).len(), 2);
    }

    #[test]
    fn polyline_segments_closed_uses_last_bulge() {
        let v = [c(0.0, 0.0), c(4.0, 0.0), c(4.0, 4.0)];
        let segs = polyline_segments(&v, &[0.0, 0.0, 0.5], true);
        assert_eq!(segs.len(), 3);
        assert!(matches!(segs[0], PolySeg::Line { .. }));
        match segs[2] {
            PolySeg::Arc { a, b, .. } => {
                assert!(close(a, v[2]));
                assert!(close(b, v[0]));
            }
            _ => panic!("closing segment should be an arc"),
        }
        let open = polyline_segments(&v, &[0.0, 0.0, 0.5], false);
        assert_eq!(open.len(), 2);
    }

    #[test]
    fn polyline_segments_empty_bulges_are_all_lines() {
        let v = [c(0.0, 0.0), c(4.0, 0.0), c(4.0, 4.0)];
        let segs = polyline_segments(&v, &[], true);
        assert_eq!(segs.len(), 3);
        assert!(segs.iter().all(|s| matches!(s, PolySeg::Line { .. })));
        assert!(polyline_segments(&v[..1], &[], true).is_empty());
    }
}
