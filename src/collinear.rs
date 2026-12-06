//! Grouping straight segments that lie on one line and touch or overlap, for
//! clean-up commands that merge them (SDB TASK-711, Overkill).

use crate::Coordinate;
use crate::distance::point_to_line;

/// Segments that lie on one supporting line and overlap, touch, or leave gaps
/// no wider than the tolerance, with the two ends of their union.
#[derive(Debug, Clone, PartialEq)]
pub struct CollinearGroup {
    /// Indices into the input, ascending.
    pub members: Vec<usize>,
    /// The union's first end: an input endpoint, in the direction of the
    /// group's longest member (the first one listed if several tie).
    pub start: Coordinate,
    /// The union's other end, an input endpoint.
    pub end: Coordinate,
}

/// Groups `segments` that lie on one line within `tol` and whose extents along
/// it overlap, touch, or are separated by a gap of at most `tol`.
///
/// Two segments are on one line when every endpoint of each is within `tol`
/// of the other's line ([`point_to_line`], a distance, so long and short
/// segments are judged alike). Groups chain: A with B and B with C puts all
/// three together even if A and C are apart. Only groups of two or more come
/// back, ordered by their first member. A zero-length segment joins a line it
/// lies on; two coincident points group with each other. `tol` of zero means
/// exact; a negative or NaN `tol` is treated as zero.
///
/// Checks every pair, so it suits the selections a clean-up command works on
/// (thousands of segments), not whole drawings at once.
pub fn collinear_groups(segments: &[(Coordinate, Coordinate)], tol: f64) -> Vec<CollinearGroup> {
    let tol = if tol > 0.0 { tol } else { 0.0 };
    let n = segments.len();
    let mut parent: Vec<usize> = (0..n).collect();
    for i in 0..n {
        for j in (i + 1)..n {
            if joins(segments[i], segments[j], tol) {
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
        .map(|members| {
            let (start, end) = union_ends(segments, &members);
            CollinearGroup {
                members,
                start,
                end,
            }
        })
        .collect()
}

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

fn length((a, b): (Coordinate, Coordinate)) -> f64 {
    a.distance_to(&b)
}

/// Whether two segments lie on one line within `tol` and their extents along
/// it overlap, touch, or leave a gap of at most `tol`.
fn joins(s: (Coordinate, Coordinate), t: (Coordinate, Coordinate), tol: f64) -> bool {
    // Measure along the longer one; a zero-length pair is two points.
    let (s, t) = if length(s) >= length(t) {
        (s, t)
    } else {
        (t, s)
    };
    let len = length(s);
    if len == 0.0 {
        return s.0.distance_to(&t.0) <= tol;
    }
    let on_line =
        |p: &Coordinate, line: (Coordinate, Coordinate)| point_to_line(p, &line.0, &line.1) <= tol;
    if !(on_line(&t.0, s) && on_line(&t.1, s)) {
        return false;
    }
    if length(t) > 0.0 && !(on_line(&s.0, t) && on_line(&s.1, t)) {
        return false;
    }
    let dir = (s.1 - s.0) / len;
    let along = |p: Coordinate| (p - s.0).dot(&dir);
    let (t0, t1) = (along(t.0), along(t.1));
    let (lo, hi) = (t0.min(t1), t0.max(t1));
    let gap = (lo - len).max(-hi);
    gap <= tol
}

/// The two input endpoints farthest apart along the group's longest member,
/// in that member's direction.
fn union_ends(
    segments: &[(Coordinate, Coordinate)],
    members: &[usize],
) -> (Coordinate, Coordinate) {
    let longest = members.iter().copied().fold(members[0], |best, i| {
        if length(segments[i]) > length(segments[best]) {
            i
        } else {
            best
        }
    });
    let (a, b) = segments[longest];
    let len = length((a, b));
    let dir = if len > 0.0 {
        (b - a) / len
    } else {
        Coordinate::new(1.0, 0.0)
    };
    let along = |p: Coordinate| (p - a).dot(&dir);
    let mut start = a;
    let mut end = a;
    for &i in members {
        for p in [segments[i].0, segments[i].1] {
            if along(p) < along(start) {
                start = p;
            }
            if along(p) > along(end) {
                end = p;
            }
        }
    }
    (start, end)
}
