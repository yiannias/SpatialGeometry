//! AutoCAD-style trim: the clicked portion is REMOVED, against any number of
//! cutting edges. (`trim::trim_line`/`trim_arc` keep the clicked portion
//! instead -- Revit's Trim/Extend Single Element convention -- and stay for
//! the two-pick `trim` command.)

use crate::Coordinate;
use crate::trim::{
    Boundary, angle_diff_ccw, arc_boundary_intersections, circle_boundary_intersections_raw,
    line_boundary_intersections, normalize_angle, t_along,
};

/// Result of removing the picked stretch of a line.
#[derive(Debug, Clone, PartialEq)]
pub struct LineTrim {
    /// What survives: one piece when the pick was at an end, two when it was
    /// between two cuts.
    pub kept: Vec<(Coordinate, Coordinate)>,
    /// The stretch that goes away -- also what the hover preview paints.
    pub removed: (Coordinate, Coordinate),
}

/// Result of removing the picked stretch of an arc or circle. Angles follow
/// the source arc's own `is_ccw` direction (start -> end); for a circle they
/// are counter-clockwise.
#[derive(Debug, Clone, PartialEq)]
pub struct ArcTrim {
    pub kept: Vec<(f64, f64)>,
    pub removed: (f64, f64),
}

/// Bracket `[lo, hi]` around `pick_t` given sorted interior cut parameters
/// (`0` and `1` stand in for the open ends).
fn bracket(ts: &[f64], pick_t: f64) -> (f64, f64) {
    let mut lo = 0.0_f64;
    let mut hi = 1.0_f64;
    for &t in ts {
        if t <= pick_t {
            lo = t;
        } else {
            hi = t;
            break;
        }
    }
    (lo, hi)
}

/// Removes the stretch of `[start,end]` that contains `pick`, bounded by the
/// nearest cutting-edge crossings on each side (or the line's own end when
/// no crossing lies that way). `None` when no edge crosses the line.
pub fn trim_line_remove(
    start: Coordinate,
    end: Coordinate,
    pick: Coordinate,
    boundaries: &[Boundary],
) -> Option<LineTrim> {
    let intersections = boundaries
        .iter()
        .flat_map(|b| line_boundary_intersections(start, end, b));
    trim_line_remove_at_intersections(start, end, pick, intersections)
}

/// The same operation with already evaluated cutting intersections. This
/// additive route lets true splines supply cuts without changing Boundary
/// or reimplementing the trim/extend selection algorithm in an application.
pub fn trim_line_remove_at_intersections(
    start: Coordinate,
    end: Coordinate,
    pick: Coordinate,
    intersections: impl IntoIterator<Item = Coordinate>,
) -> Option<LineTrim> {
    let mut ts: Vec<f64> = intersections
        .into_iter()
        .map(|p| t_along(&p, &start, &end))
        .filter(|t| *t > 1e-9 && *t < 1.0 - 1e-9)
        .collect();
    if ts.is_empty() {
        return None;
    }
    ts.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let pick_t = t_along(&pick, &start, &end).clamp(0.0, 1.0);
    let (lo, hi) = bracket(&ts, pick_t);
    if (hi - lo).abs() < 1e-9 {
        return None;
    }
    let (p_lo, p_hi) = (start.lerp(&end, lo), start.lerp(&end, hi));
    let mut kept = Vec::new();
    if lo > 1e-9 {
        kept.push((start, p_lo));
    }
    if hi < 1.0 - 1e-9 {
        kept.push((p_hi, end));
    }
    Some(LineTrim {
        kept,
        removed: (p_lo, p_hi),
    })
}

/// Arc counterpart of [`trim_line_remove`].
pub fn trim_arc_remove(
    center: Coordinate,
    radius: f64,
    start: f64,
    end: f64,
    is_ccw: bool,
    pick: Coordinate,
    boundaries: &[Boundary],
) -> Option<ArcTrim> {
    let intersections = boundaries
        .iter()
        .flat_map(|b| arc_boundary_intersections(center, radius, start, end, is_ccw, b));
    trim_arc_remove_at_intersections(center, start, end, is_ccw, pick, intersections)
}

/// The same operation with already evaluated cutting intersections. This
/// additive route lets true splines supply cuts without changing Boundary
/// or reimplementing the trim/extend selection algorithm in an application.
pub fn trim_arc_remove_at_intersections(
    center: Coordinate,
    start: f64,
    end: f64,
    is_ccw: bool,
    pick: Coordinate,
    intersections: impl IntoIterator<Item = Coordinate>,
) -> Option<ArcTrim> {
    let arc_len = angle_diff_ccw(start, end, is_ccw);
    if arc_len < 1e-9 {
        return None;
    }
    let mut ts: Vec<f64> = intersections
        .into_iter()
        .map(|p| angle_diff_ccw(start, center.angle_to(&p), is_ccw) / arc_len)
        .filter(|t| *t > 1e-9 && *t < 1.0 - 1e-9)
        .collect();
    if ts.is_empty() {
        return None;
    }
    ts.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let pick_t = (angle_diff_ccw(start, center.angle_to(&pick), is_ccw) / arc_len).clamp(0.0, 1.0);
    let (lo, hi) = bracket(&ts, pick_t);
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
    let (a_lo, a_hi) = (angle_at(lo), angle_at(hi));
    let mut kept = Vec::new();
    if lo > 1e-9 {
        kept.push((start, a_lo));
    }
    if hi < 1.0 - 1e-9 {
        kept.push((a_hi, end));
    }
    Some(ArcTrim {
        kept,
        removed: (a_lo, a_hi),
    })
}

/// Removes the arc of a full circle that contains `pick`, between the two
/// nearest cutting-edge crossings around the circle. Needs at least two
/// distinct crossings (AutoCAD refuses a circle with one). The survivor is a
/// counter-clockwise arc running from the far crossing round to the near one.
pub fn trim_circle_remove(
    center: Coordinate,
    radius: f64,
    pick: Coordinate,
    boundaries: &[Boundary],
) -> Option<ArcTrim> {
    let intersections = boundaries
        .iter()
        .flat_map(|b| circle_boundary_intersections_raw(center, radius, b));
    trim_circle_remove_at_intersections(center, pick, intersections)
}

/// The same operation with already evaluated cutting intersections. This
/// additive route lets true splines supply cuts without changing Boundary
/// or reimplementing the trim/extend selection algorithm in an application.
pub fn trim_circle_remove_at_intersections(
    center: Coordinate,
    pick: Coordinate,
    intersections: impl IntoIterator<Item = Coordinate>,
) -> Option<ArcTrim> {
    let mut angs: Vec<f64> = intersections
        .into_iter()
        .map(|p| normalize_angle(center.angle_to(&p)))
        .collect();
    angs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    angs.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    // 0 and TAU are the same point.
    if angs.len() >= 2 && (angs[0] + std::f64::consts::TAU - angs[angs.len() - 1]).abs() < 1e-9 {
        angs.pop();
    }
    if angs.len() < 2 {
        return None;
    }
    let pa = normalize_angle(center.angle_to(&pick));
    // Nearest crossing counter-clockwise (hi) and clockwise (lo) of the pick.
    let hi = angs.iter().cloned().find(|a| *a > pa).unwrap_or(angs[0]);
    let lo = angs
        .iter()
        .rev()
        .cloned()
        .find(|a| *a <= pa)
        .unwrap_or(angs[angs.len() - 1]);
    Some(ArcTrim {
        kept: vec![(hi, lo)],
        removed: (lo, hi),
    })
}
