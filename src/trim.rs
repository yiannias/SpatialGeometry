//! Trim/Extend geometry primitives, shared by the `trim`/`extend` CAD
//! commands (`sdb_cmd::commands::modify_advanced`). Operates purely on
//! `Coordinate`/angle math -- no ECS dependency, so it's independently unit
//! testable (see `tests/trim.rs`).

use crate::intersection;
use crate::{Coordinate, Vector2};

/// A cutting/extension edge. `Line`/`Arc` are bounded to their own extents
/// (a trim/extend target can't cross past either end); `InfiniteLine`/
/// `Circle` are unbounded (an infinite construction line, or a full circle
/// which has no "missing" arc to bound against). `Ray` is the ray-aware
/// variant for `ConstructionLine2D { is_ray: true }` boundaries -- not in
/// the originally sketched enum, added because filtering "is this
/// intersection actually on the forward half of the ray" is boundary-shape
/// math that belongs in this module next to the rest of the intersection
/// logic, rather than being reimplemented ad hoc at the ECS call site.
#[derive(Debug, Clone, Copy)]
pub enum Boundary {
    Line(Coordinate, Coordinate),
    InfiniteLine(Coordinate, Coordinate),
    Ray(Coordinate, Coordinate),
    Circle(Coordinate, f64),
    Arc(Coordinate, f64, f64, f64, bool),
}

/// Fraction of the way from `a` to `b` that `p` (assumed collinear with
/// `a`/`b`, up to fp error) sits at. `0.0` == `a`, `1.0` == `b`; can fall
/// outside `[0,1]` for points beyond either end.
pub(crate) fn t_along(p: &Coordinate, a: &Coordinate, b: &Coordinate) -> f64 {
    let dx = b.x() - a.x();
    let dy = b.y() - a.y();
    let len2 = dx * dx + dy * dy;
    if len2 < 1e-15 {
        return 0.0;
    }
    ((p.x() - a.x()) * dx + (p.y() - a.y()) * dy) / len2
}

pub(crate) fn normalize_angle(a: f64) -> f64 {
    let two_pi = std::f64::consts::TAU;
    let mut a = a % two_pi;
    if a < 0.0 {
        a += two_pi;
    }
    a
}

/// True if `angle` lies within the arc swept from `start` to `end` going in
/// the `is_ccw` direction (properly wraparound-aware, unlike
/// `area_select::sample_arc`'s min/max shortcut -- see this module's test
/// coverage for the wraparound case that shortcut gets wrong).
pub fn angle_in_arc_range(angle: f64, start: f64, end: f64, is_ccw: bool) -> bool {
    let a = normalize_angle(angle);
    let s = normalize_angle(start);
    let e = normalize_angle(end);
    const EPS: f64 = 1e-9;
    if is_ccw {
        if s <= e {
            a >= s - EPS && a <= e + EPS
        } else {
            a >= s - EPS || a <= e + EPS
        }
    } else if e <= s {
        a >= e - EPS && a <= s + EPS
    } else {
        a >= e - EPS || a <= s + EPS
    }
}

/// Positive sweep magnitude (in `[0, TAU)`) from `from` to `to`, travelling
/// in the `is_ccw` direction.
pub(crate) fn angle_diff_ccw(from: f64, to: f64, is_ccw: bool) -> f64 {
    let two_pi = std::f64::consts::TAU;
    let raw = if is_ccw { to - from } else { from - to };
    let mut r = raw % two_pi;
    if r < 0.0 {
        r += two_pi;
    }
    r
}

fn ray_filter_t_geq_0(
    base: &Coordinate,
    dir: &Coordinate,
    pts: Vec<Coordinate>,
) -> Vec<Coordinate> {
    let dd = dir.x() * dir.x() + dir.y() * dir.y();
    if dd < 1e-15 {
        return Vec::new();
    }
    pts.into_iter()
        .filter(|p| {
            let t = ((p.x() - base.x()) * dir.x() + (p.y() - base.y()) * dir.y()) / dd;
            t >= -1e-9
        })
        .collect()
}

/// All intersections of the infinite line through `a`/`b` against
/// `boundary`, restricted to `boundary`'s own extents where it has any
/// (`Line`/`Arc`).
pub fn line_boundary_intersections(
    a: Coordinate,
    b: Coordinate,
    boundary: &Boundary,
) -> Vec<Coordinate> {
    match boundary {
        Boundary::Line(p1, p2) => intersection::line_line(&a, &b, p1, p2)
            .filter(|p| {
                let t = t_along(p, p1, p2);
                (-1e-9..=1.0 + 1e-9).contains(&t)
            })
            .into_iter()
            .collect(),
        Boundary::InfiniteLine(p1, p2) => intersection::line_line(&a, &b, p1, p2)
            .into_iter()
            .collect(),
        Boundary::Ray(base, dir) => {
            let p2 = Coordinate::new(base.x() + dir.x(), base.y() + dir.y());
            let pts: Vec<Coordinate> = intersection::line_line(&a, &b, base, &p2)
                .into_iter()
                .collect();
            ray_filter_t_geq_0(base, dir, pts)
        }
        Boundary::Circle(center, radius) => intersection::line_circle(&a, &b, center, *radius),
        Boundary::Arc(center, radius, start, end, is_ccw) => {
            intersection::line_circle(&a, &b, center, *radius)
                .into_iter()
                .filter(|p| angle_in_arc_range(center.angle_to(p), *start, *end, *is_ccw))
                .collect()
        }
    }
}

/// All intersections of the full circle `(center, radius)` against
/// `boundary`, further restricted to the `[start,end]` (`is_ccw`) sweep of
/// the target arc itself -- used by `trim_arc`. `extend_arc` uses the
/// unfiltered variant internally (see below) since it must search *outside*
/// the current sweep.
pub fn arc_boundary_intersections(
    center: Coordinate,
    radius: f64,
    start: f64,
    end: f64,
    is_ccw: bool,
    boundary: &Boundary,
) -> Vec<Coordinate> {
    circle_boundary_intersections_raw(center, radius, boundary)
        .into_iter()
        .filter(|p| angle_in_arc_range(center.angle_to(p), start, end, is_ccw))
        .collect()
}

pub fn circle_boundary_intersections_raw(
    center: Coordinate,
    radius: f64,
    boundary: &Boundary,
) -> Vec<Coordinate> {
    match boundary {
        Boundary::Line(p1, p2) => intersection::line_circle(p1, p2, &center, radius)
            .into_iter()
            .filter(|p| {
                let t = t_along(p, p1, p2);
                (-1e-9..=1.0 + 1e-9).contains(&t)
            })
            .collect(),
        Boundary::InfiniteLine(p1, p2) => intersection::line_circle(p1, p2, &center, radius),
        Boundary::Ray(base, dir) => {
            intersection::ray_circle(base, &Vector2::new(dir.x(), dir.y()), &center, radius)
        }
        Boundary::Circle(c2, r2) => intersection::circle_circle(&center, radius, c2, *r2),
        Boundary::Arc(c2, r2, s2, e2, ccw2) => {
            intersection::circle_circle(&center, radius, c2, *r2)
                .into_iter()
                .filter(|p| angle_in_arc_range(c2.angle_to(p), *s2, *e2, *ccw2))
                .collect()
        }
    }
}

/// Trims `[start,end]` down to the sub-interval bracketing `pick`, cut at
/// the nearest boundary intersections on each side (or the original
/// endpoints, if no intersection lies between `pick` and that end).
/// Returns `None` if there's no boundary intersection anywhere on the
/// segment (nothing to trim against).
pub fn trim_line(
    start: Coordinate,
    end: Coordinate,
    pick: Coordinate,
    boundary: &Boundary,
) -> Option<(Coordinate, Coordinate)> {
    let raw = line_boundary_intersections(start, end, boundary);
    let mut ts: Vec<f64> = raw
        .iter()
        .map(|p| t_along(p, &start, &end))
        .filter(|t| *t > 1e-9 && *t < 1.0 - 1e-9)
        .collect();
    if ts.is_empty() {
        return None;
    }
    ts.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let pick_t = t_along(&pick, &start, &end).clamp(0.0, 1.0);
    let mut lo = 0.0_f64;
    let mut hi = 1.0_f64;
    for &t in &ts {
        if t <= pick_t {
            lo = t;
        } else {
            hi = t;
            break;
        }
    }
    if (hi - lo).abs() < 1e-9 {
        return None;
    }
    Some((start.lerp(&end, lo), start.lerp(&end, hi)))
}

/// Extends whichever endpoint of `[start,end]` is nearer `pick` out to the
/// nearest boundary intersection beyond that endpoint. `None` if there's no
/// such intersection.
pub fn extend_line(
    start: Coordinate,
    end: Coordinate,
    pick: Coordinate,
    boundary: &Boundary,
) -> Option<(Coordinate, Coordinate)> {
    extend_line_multi(start, end, pick, std::slice::from_ref(boundary))
}

/// [`extend_line`] against any number of cutting edges: the nearest
/// intersection beyond the picked end, over all of them, wins -- AutoCAD's
/// EXTEND stops at the first boundary it meets.
pub fn extend_line_multi(
    start: Coordinate,
    end: Coordinate,
    pick: Coordinate,
    boundaries: &[Boundary],
) -> Option<(Coordinate, Coordinate)> {
    let intersections = boundaries
        .iter()
        .flat_map(|b| line_boundary_intersections(start, end, b));
    extend_line_multi_at_intersections(start, end, pick, intersections)
}

/// The same operation with already evaluated cutting intersections. This
/// additive route lets true splines supply cuts without changing Boundary
/// or reimplementing the trim/extend selection algorithm in an application.
pub fn extend_line_multi_at_intersections(
    start: Coordinate,
    end: Coordinate,
    pick: Coordinate,
    intersections: impl IntoIterator<Item = Coordinate>,
) -> Option<(Coordinate, Coordinate)> {
    let extend_start = pick.distance_to(&start) < pick.distance_to(&end);
    let ts: Vec<f64> = intersections
        .into_iter()
        .map(|p| t_along(&p, &start, &end))
        .collect();
    if extend_start {
        let best = ts
            .iter()
            .cloned()
            .filter(|t| *t < -1e-9)
            .fold(None, |acc: Option<f64>, t| {
                Some(acc.map_or(t, |a| a.max(t)))
            })?;
        Some((start.lerp(&end, best), end))
    } else {
        let best = ts
            .iter()
            .cloned()
            .filter(|t| *t > 1.0 + 1e-9)
            .fold(None, |acc: Option<f64>, t| {
                Some(acc.map_or(t, |a| a.min(t)))
            })?;
        Some((start, start.lerp(&end, best)))
    }
}

/// Arc analogue of `trim_line`: `start`/`end`/`is_ccw` describe the arc's
/// current sweep; the result is a new `(start_angle, end_angle)` pair
/// bracketing `pick`'s angular position.
pub fn trim_arc(
    center: Coordinate,
    radius: f64,
    start: f64,
    end: f64,
    is_ccw: bool,
    pick: Coordinate,
    boundary: &Boundary,
) -> Option<(f64, f64)> {
    let arc_len = angle_diff_ccw(start, end, is_ccw);
    if arc_len < 1e-9 {
        return None;
    }
    let raw = arc_boundary_intersections(center, radius, start, end, is_ccw, boundary);
    let mut ts: Vec<f64> = raw
        .iter()
        .map(|p| angle_diff_ccw(start, center.angle_to(p), is_ccw) / arc_len)
        .filter(|t| *t > 1e-9 && *t < 1.0 - 1e-9)
        .collect();
    if ts.is_empty() {
        return None;
    }
    ts.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let pick_angle = center.angle_to(&pick);
    let pick_t = (angle_diff_ccw(start, pick_angle, is_ccw) / arc_len).clamp(0.0, 1.0);
    let mut lo = 0.0_f64;
    let mut hi = 1.0_f64;
    for &t in &ts {
        if t <= pick_t {
            lo = t;
        } else {
            hi = t;
            break;
        }
    }
    if (hi - lo).abs() < 1e-9 {
        return None;
    }
    let angle_at = |t: f64| {
        if is_ccw {
            start + arc_len * t
        } else {
            start - arc_len * t
        }
    };
    Some((angle_at(lo), angle_at(hi)))
}

/// Arc analogue of `extend_line`. Searches the boundary's intersections
/// with the arc's *full circle* (not just its current sweep -- that's
/// exactly the region being extended into), then extends whichever end is
/// nearer `pick` out to the nearest such intersection found outside the
/// current `[start,end]` sweep.
pub fn extend_arc(
    center: Coordinate,
    radius: f64,
    start: f64,
    end: f64,
    is_ccw: bool,
    pick: Coordinate,
    boundary: &Boundary,
) -> Option<(f64, f64)> {
    extend_arc_multi(
        center,
        radius,
        start,
        end,
        is_ccw,
        pick,
        std::slice::from_ref(boundary),
    )
}

/// [`extend_arc`] against any number of cutting edges (nearest wins).
pub fn extend_arc_multi(
    center: Coordinate,
    radius: f64,
    start: f64,
    end: f64,
    is_ccw: bool,
    pick: Coordinate,
    boundaries: &[Boundary],
) -> Option<(f64, f64)> {
    let intersections = boundaries
        .iter()
        .flat_map(|b| circle_boundary_intersections_raw(center, radius, b));
    extend_arc_multi_at_intersections(center, radius, start, end, is_ccw, pick, intersections)
}

/// The same operation with already evaluated cutting intersections. This
/// additive route lets true splines supply cuts without changing Boundary
/// or reimplementing the trim/extend selection algorithm in an application.
pub fn extend_arc_multi_at_intersections(
    center: Coordinate,
    radius: f64,
    start: f64,
    end: f64,
    is_ccw: bool,
    pick: Coordinate,
    intersections: impl IntoIterator<Item = Coordinate>,
) -> Option<(f64, f64)> {
    let arc_len = angle_diff_ccw(start, end, is_ccw);
    let two_pi = std::f64::consts::TAU;
    if arc_len < 1e-9 || arc_len > two_pi - 1e-9 {
        return None;
    }
    let start_pt = Coordinate::new(
        center.x() + radius * start.cos(),
        center.y() + radius * start.sin(),
    );
    let end_pt = Coordinate::new(
        center.x() + radius * end.cos(),
        center.y() + radius * end.sin(),
    );
    let extend_start = pick.distance_to(&start_pt) < pick.distance_to(&end_pt);

    let candidates: Vec<Coordinate> = intersections.into_iter().collect();
    let gap_ts: Vec<f64> = candidates
        .iter()
        .map(|p| angle_diff_ccw(start, center.angle_to(p), is_ccw) / arc_len)
        .filter(|t| *t > 1.0 + 1e-9 && *t < two_pi / arc_len - 1e-9)
        .collect();
    if gap_ts.is_empty() {
        return None;
    }
    let angle_at = |t: f64| {
        if is_ccw {
            start + arc_len * t
        } else {
            start - arc_len * t
        }
    };
    if extend_start {
        let best = gap_ts.iter().cloned().fold(f64::MIN, f64::max);
        Some((angle_at(best), end))
    } else {
        let best = gap_ts.iter().cloned().fold(f64::MAX, f64::min);
        Some((start, angle_at(best)))
    }
}
