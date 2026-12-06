//! Grouping arcs that lie on one circle and touch or overlap, the arc twin of
//! [`crate::collinear`], for clean-up commands that merge them (SDB TASK-711,
//! Overkill).

use std::f64::consts::TAU;

use crate::Coordinate;
use crate::segment::ArcSeg;

/// Arcs on one circle whose spans overlap, touch, or leave gaps no longer
/// than the tolerance, with the span of their union.
#[derive(Debug, Clone, PartialEq)]
pub struct ArcGroup {
    /// Indices into the input, ascending.
    pub members: Vec<usize>,
    /// The circle: the centre and radius of the group's longest member (the
    /// first one listed if several tie).
    pub center: Coordinate,
    pub radius: f64,
    /// Where the union starts, radians in `[0, 2π)`. The union always runs
    /// counter-clockwise from here, whatever way its members were drawn.
    pub start_angle: f64,
    /// The union's counter-clockwise extent, radians, in `(0, 2π]`.
    pub sweep: f64,
    /// The union goes all the way round (every gap within the tolerance);
    /// then `sweep` is `2π` and `start_angle` is `0`.
    pub full_circle: bool,
}

/// Groups `arcs` that lie on one circle within `tol` and whose spans overlap,
/// touch, or are separated by a gap of at most `tol`, measured along the arc.
///
/// Two arcs are on one circle when their centres are within `tol` of each
/// other and their radii differ by at most `tol`. Spans are compared
/// counter-clockwise, so an arc with a negative (clockwise) sweep covers the
/// same span as its reverse; angles may be given outside `[0, 2π)`, and a
/// span may wrap past `0`. Groups chain: A with B and B with C puts all three
/// together. Only groups of two or more come back, ordered by their first
/// member. Arcs with a radius of zero or less never group. `tol` of zero
/// means exact; a negative or NaN `tol` is treated as zero.
///
/// Checks every pair, so it suits the selections a clean-up command works on.
pub fn concentric_arc_groups(arcs: &[ArcSeg], tol: f64) -> Vec<ArcGroup> {
    let tol = if tol > 0.0 { tol } else { 0.0 };
    let n = arcs.len();
    let mut parent: Vec<usize> = (0..n).collect();
    for i in 0..n {
        for j in (i + 1)..n {
            if joins(&arcs[i], &arcs[j], tol) {
                let (a, b) = (root(&mut parent, i), root(&mut parent, j));
                if a != b {
                    parent[a.max(b)] = a.min(b);
                }
            }
        }
    }

    let mut by_root: Vec<Vec<usize>> = vec![Vec::new(); n];
    for i in 0..n {
        let r = root(&mut parent, i);
        by_root[r].push(i);
    }
    by_root
        .into_iter()
        .filter(|members| members.len() >= 2)
        .map(|members| union(arcs, members, tol))
        .collect()
}

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// An arc's span as a counter-clockwise (start in `[0, 2π)`, extent in
/// `[0, 2π]`).
fn ccw(arc: &ArcSeg) -> (f64, f64) {
    let (start, len) = if arc.sweep >= 0.0 {
        (arc.start_angle, arc.sweep)
    } else {
        (arc.start_angle + arc.sweep, -arc.sweep)
    };
    (wrap(start), len.min(TAU))
}

/// An angle in `[0, 2π)`, with a value a rounding step short of `2π` taken
/// as `0`.
fn wrap(angle: f64) -> f64 {
    let a = angle.rem_euclid(TAU);
    if TAU - a < 1e-12 { 0.0 } else { a }
}

fn joins(a: &ArcSeg, b: &ArcSeg, tol: f64) -> bool {
    if a.radius <= 0.0 || b.radius <= 0.0 {
        return false;
    }
    if a.center.distance_to(&b.center) > tol || (a.radius - b.radius).abs() > tol {
        return false;
    }
    // The tolerance as an angle on this circle.
    let g = tol / ((a.radius + b.radius) / 2.0);
    let ((sa, la), (sb, lb)) = (ccw(a), ccw(b));
    let t = (sb - sa).rem_euclid(TAU);
    // b starts after a ends, or a starts after b ends.
    let gap_after_a = t - la;
    let gap_after_b = TAU - t - lb;
    gap_after_a.min(gap_after_b) <= g
}

fn union(arcs: &[ArcSeg], members: Vec<usize>, tol: f64) -> ArcGroup {
    let longest = members.iter().copied().fold(members[0], |best, i| {
        let len = |k: usize| arcs[k].radius * ccw(&arcs[k]).1;
        if len(i) > len(best) { i } else { best }
    });
    let (center, radius) = (arcs[longest].center, arcs[longest].radius);
    let g = tol / radius;
    let spans: Vec<(f64, f64)> = members.iter().map(|&i| ccw(&arcs[i])).collect();

    // Cut the circle at an end no span runs through, so the spans can be
    // laid out on a line from there; with no such end, the circle is covered.
    let strictly_inside = |angle: f64, (s, l): (f64, f64)| {
        let rel = (angle - s).rem_euclid(TAU);
        rel > 0.0 && rel < l
    };
    let cut = spans
        .iter()
        .map(|&(s, l)| wrap(s + l))
        .find(|&end| !spans.iter().any(|&span| strictly_inside(end, span)));
    let full = |members: Vec<usize>| ArcGroup {
        members,
        center,
        radius,
        start_angle: 0.0,
        sweep: TAU,
        full_circle: true,
    };
    let Some(cut) = cut else {
        return full(members);
    };

    let mut laid: Vec<(f64, f64)> = spans.iter().map(|&(s, l)| (wrap(s - cut), l)).collect();
    laid.sort_by(|a, b| a.0.total_cmp(&b.0));
    // The gaps between covered runs, as (where the gap starts, its length),
    // measured from the cut; the last one runs back round to the cut.
    let mut gaps = Vec::new();
    let mut reach = 0.0_f64;
    for &(s, l) in &laid {
        if s > reach {
            gaps.push((reach, s - reach));
        }
        reach = reach.max(s + l);
    }
    if reach < TAU {
        gaps.push((reach, TAU - reach));
    }
    let widest = gaps
        .iter()
        .copied()
        .fold(None::<(f64, f64)>, |best, gap| match best {
            Some(b) if b.1 >= gap.1 => Some(b),
            _ => Some(gap),
        });
    match widest {
        Some((at, len)) if len > g => ArcGroup {
            members,
            center,
            radius,
            start_angle: wrap(cut + at + len),
            sweep: TAU - len,
            full_circle: false,
        },
        _ => full(members),
    }
}
