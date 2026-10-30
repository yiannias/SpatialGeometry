//! Fillet/Chamfer geometry primitives for the `fillet`/`chamfer` CAD
//! commands (`sdb_cmd::commands::modify_advanced`), v1 restricted to
//! `Line2D`-`Line2D` corners. No ECS dependency -- see `tests/fillet.rs`.

use crate::Coordinate;
use crate::intersection;

#[derive(Debug, Clone, Copy)]
pub struct FilletResult {
    pub trim_a: Coordinate,
    pub trim_b: Coordinate,
    pub arc_center: Coordinate,
    pub arc_radius: f64,
    pub start_angle: f64,
    pub end_angle: f64,
    pub is_ccw: bool,
}

#[derive(Debug, Clone, Copy)]
pub struct ChamferResult {
    pub trim_a: Coordinate,
    pub trim_b: Coordinate,
}

/// Intersects the two infinite lines to find the corner `p`, then returns
/// unit direction vectors from `p` toward each line's pick-side endpoint
/// (whichever of `a1`/`a2` is nearer `pick_a`, and likewise for `b`).
/// `None` if the lines are parallel (no corner) or a line's pick-side
/// endpoint coincides with the corner (degenerate, no direction).
/// The direction, from `corner` along the line `p1`-`p2`, of the side the pick
/// is on -- the part of the line the fillet or chamfer keeps.
///
/// This used to take the line's *nearer endpoint* to the pick and point at it,
/// which breaks the common case: when the lines meet at an endpoint (an
/// ordinary corner) and the pick is nearer that end than the far one, the
/// "nearer endpoint" is the corner itself, the direction has no length, and the
/// command failed with "Lines are parallel or degenerate" -- Chris,
/// 2026-10-15: "fillet doesn't seem to work". Clicking anywhere along a line is
/// fine in AutoCAD, so the side is decided by which way the pick lies from the
/// corner instead.
pub fn side_direction(
    corner: Coordinate,
    p1: Coordinate,
    p2: Coordinate,
    pick: Coordinate,
) -> Coordinate {
    let (dx, dy) = (p2.x() - p1.x(), p2.y() - p1.y());
    let length = (dx * dx + dy * dy).sqrt();
    if length < 1e-12 {
        return Coordinate::new(0.0, 0.0);
    }
    let (ux, uy) = (dx / length, dy / length);
    let along = (pick.x() - corner.x()) * ux + (pick.y() - corner.y()) * uy;
    let sign = if along.abs() > 1e-9 {
        along.signum()
    } else {
        // The pick is at the corner itself: take the longer side.
        let to_p2 = (p2.x() - corner.x()) * ux + (p2.y() - corner.y()) * uy;
        let to_p1 = (p1.x() - corner.x()) * ux + (p1.y() - corner.y()) * uy;
        if to_p2.abs() >= to_p1.abs() {
            to_p2.signum()
        } else {
            to_p1.signum()
        }
    };
    Coordinate::new(ux * sign, uy * sign)
}

fn corner_and_dirs(
    a1: Coordinate,
    a2: Coordinate,
    pick_a: Coordinate,
    b1: Coordinate,
    b2: Coordinate,
    pick_b: Coordinate,
) -> Option<(Coordinate, Coordinate, Coordinate)> {
    let corner = intersection::line_line(&a1, &a2, &b1, &b2)?;
    let dir_a = side_direction(corner, a1, a2, pick_a);
    let dir_b = side_direction(corner, b1, b2, pick_b);
    let len_a = (dir_a.x() * dir_a.x() + dir_a.y() * dir_a.y()).sqrt();
    let len_b = (dir_b.x() * dir_b.x() + dir_b.y() * dir_b.y()).sqrt();
    if len_a < 1e-9 || len_b < 1e-9 {
        return None;
    }
    Some((corner, dir_a / len_a, dir_b / len_b))
}

/// Fillets two lines (`a1`-`a2`, `b1`-`b2`) with radius `radius`, keeping
/// the side of each line nearer its pick point. `radius <= 0.0` is the
/// AutoCAD-style "trim and join" special case: no arc, the two lines are
/// simply trimmed back to meet exactly at the corner.
///
/// Geometry: the arc center lies on the bisector of the angle between
/// `dir_a`/`dir_b` (the two pick-side direction unit vectors), at distance
/// `radius / sin(theta/2)` from the corner, where `theta` is the angle
/// between `dir_a` and `dir_b`; the tangent points lie at distance
/// `radius / tan(theta/2)` from the corner along each direction. This is
/// the standard closed-form construction for a circle tangent to two rays
/// from a shared point -- equivalent to (and simpler than) constructing
/// each line's own `radius`-offset parallel and intersecting the two
/// offsets, which is the phrasing used elsewhere for this same
/// construction.
pub fn fillet_lines(
    a1: Coordinate,
    a2: Coordinate,
    pick_a: Coordinate,
    b1: Coordinate,
    b2: Coordinate,
    pick_b: Coordinate,
    radius: f64,
) -> Option<FilletResult> {
    let (corner, dir_a, dir_b) = corner_and_dirs(a1, a2, pick_a, b1, b2, pick_b)?;

    if radius <= 0.0 {
        return Some(FilletResult {
            trim_a: corner,
            trim_b: corner,
            arc_center: corner,
            arc_radius: 0.0,
            start_angle: 0.0,
            end_angle: 0.0,
            is_ccw: true,
        });
    }

    let dot = (dir_a.x() * dir_b.x() + dir_a.y() * dir_b.y()).clamp(-1.0, 1.0);
    let theta = dot.acos();
    if theta < 1e-9 || (std::f64::consts::PI - theta).abs() < 1e-9 {
        // Collinear pick-side directions (dir_a == dir_b or dir_a == -dir_b):
        // no well-defined corner arc.
        return None;
    }
    let half = theta / 2.0;
    let tangent_len = radius / half.tan();
    let trim_a = corner + dir_a * tangent_len;
    let trim_b = corner + dir_b * tangent_len;

    let bisector_raw = dir_a + dir_b;
    let bis_len =
        (bisector_raw.x() * bisector_raw.x() + bisector_raw.y() * bisector_raw.y()).sqrt();
    if bis_len < 1e-12 {
        return None;
    }
    let bisector = bisector_raw / bis_len;
    let center_dist = radius / half.sin();
    let arc_center = corner + bisector * center_dist;

    let raw_start = arc_center.angle_to(&trim_a);
    let raw_end = arc_center.angle_to(&trim_b);
    // Normalize `end` relative to `start` so their difference is the true
    // (always < PI, by construction of the fillet) short sweep rather than
    // a raw atan2 difference that can appear as the reflex angle when the
    // two tangent points straddle the +-PI branch cut.
    let two_pi = std::f64::consts::TAU;
    let mut d = raw_end - raw_start;
    while d > std::f64::consts::PI {
        d -= two_pi;
    }
    while d <= -std::f64::consts::PI {
        d += two_pi;
    }
    let start_angle = raw_start;
    let end_angle = raw_start + d;

    let va = trim_a - arc_center;
    let vb = trim_b - arc_center;
    let cross = va.x() * vb.y() - va.y() * vb.x();
    let is_ccw = cross > 0.0;

    Some(FilletResult {
        trim_a,
        trim_b,
        arc_center,
        arc_radius: radius,
        start_angle,
        end_angle,
        is_ccw,
    })
}

/// Chamfers two lines with two independent trim distances (`dist_a` along
/// line `a`, `dist_b` along line `b`), measured from the corner along each
/// line's pick-side direction. No arc -- the caller connects `trim_a` to
/// `trim_b` with a new straight segment.
// Public API: eight geometric inputs (two lines, two picks, two distances) are inherent.
#[allow(clippy::too_many_arguments)]
pub fn chamfer_lines(
    a1: Coordinate,
    a2: Coordinate,
    pick_a: Coordinate,
    b1: Coordinate,
    b2: Coordinate,
    pick_b: Coordinate,
    dist_a: f64,
    dist_b: f64,
) -> Option<ChamferResult> {
    let (corner, dir_a, dir_b) = corner_and_dirs(a1, a2, pick_a, b1, b2, pick_b)?;
    let trim_a = corner + dir_a * dist_a;
    let trim_b = corner + dir_b * dist_b;
    Some(ChamferResult { trim_a, trim_b })
}
