//! Polyline simplification: Ramer-Douglas-Peucker, for tidying a freehand
//! stroke down to the few points that carry its shape (SDB TASK-786, the
//! Revision Cloud's Freehand mode).

use crate::Coordinate;
use crate::distance::point_to_segment;

/// Simplifies a run of points with Ramer-Douglas-Peucker: drops every point
/// that lies within `tolerance` of the simplified line, so each dropped point
/// is at most `tolerance` from the result. Points come back in the input's
/// order.
///
/// - **Open** (`closed == false`): the first and last points are always kept.
/// - **Closed** (`closed == true`): the run is a ring (the last point joins
///   back to the first). No point is forced to stay, so a loop traced from the
///   middle of an edge still comes back as just its corners, and the result
///   keeps at least three points if the input had three. If the input repeats
///   its first point at the end, so does the result.
///
/// Zero, one, or two points come back unchanged. A `tolerance` that is zero,
/// negative, or not a number drops only exactly collinear points. Runs on a
/// work list, not recursion, so a long stroke cannot overflow the stack.
pub fn simplify_polyline(points: &[Coordinate], tolerance: f64, closed: bool) -> Vec<Coordinate> {
    let tol = if tolerance > 0.0 { tolerance } else { 0.0 };
    if points.len() <= 2 {
        return points.to_vec();
    }
    if !closed {
        let order: Vec<usize> = (0..points.len()).collect();
        let mut keep = vec![false; points.len()];
        keep[0] = true;
        keep[points.len() - 1] = true;
        mark(points, &order, tol, &mut keep);
        return kept(points, &keep);
    }

    let repeated = points[0] == points[points.len() - 1];
    let ring = if repeated {
        &points[..points.len() - 1]
    } else {
        points
    };
    if ring.len() < 3 {
        return points.to_vec();
    }
    let n = ring.len();
    // Split the ring at the first point and the point farthest from it, and
    // simplify the two halves as open runs.
    let far = (1..n)
        .max_by(|&a, &b| {
            ring[0]
                .distance_to(&ring[a])
                .total_cmp(&ring[0].distance_to(&ring[b]))
        })
        .unwrap_or(1);
    let mut keep = vec![false; n];
    keep[0] = true;
    keep[far] = true;
    let first_half: Vec<usize> = (0..=far).collect();
    let second_half: Vec<usize> = (far..n).chain(std::iter::once(0)).collect();
    mark(ring, &first_half, tol, &mut keep);
    mark(ring, &second_half, tol, &mut keep);

    if keep.iter().filter(|&&k| k).count() < 3 {
        // Everything lies near one line: keep the point farthest from it so
        // the ring stays a ring.
        let off = (0..n).filter(|&i| !keep[i]).max_by(|&a, &b| {
            point_to_segment(&ring[a], &ring[0], &ring[far])
                .total_cmp(&point_to_segment(&ring[b], &ring[0], &ring[far]))
        });
        if let Some(i) = off {
            keep[i] = true;
        }
    } else {
        // The two split points were forced; let either go if it sits on the
        // line between its kept neighbours (a loop started mid-edge).
        for forced in [0, far] {
            let count = keep.iter().filter(|&&k| k).count();
            if count <= 3 {
                break;
            }
            let prev = (1..n).map(|d| (forced + n - d) % n).find(|&i| keep[i]);
            let next = (1..n).map(|d| (forced + d) % n).find(|&i| keep[i]);
            // Every point from p round to q (through `forced`) must stay
            // within the tolerance of the new edge p to q.
            if let (Some(p), Some(q)) = (prev, next)
                && (p..)
                    .take_while(|&i| i % n != q)
                    .all(|i| point_to_segment(&ring[i % n], &ring[p], &ring[q]) <= tol)
            {
                keep[forced] = false;
            }
        }
    }

    let mut out = kept(ring, &keep);
    if repeated {
        out.push(out[0]);
    }
    out
}

/// Marks, in `keep`, the points of the open run `order` (indices into
/// `points`) that Ramer-Douglas-Peucker keeps; the run's ends are not marked
/// here.
fn mark(points: &[Coordinate], order: &[usize], tol: f64, keep: &mut [bool]) {
    let mut work = vec![(0, order.len() - 1)];
    while let Some((lo, hi)) = work.pop() {
        if hi <= lo + 1 {
            continue;
        }
        let (a, b) = (&points[order[lo]], &points[order[hi]]);
        let (mut worst, mut worst_d) = (lo, -1.0);
        for (k, &i) in order.iter().enumerate().take(hi).skip(lo + 1) {
            let d = point_to_segment(&points[i], a, b);
            if d > worst_d {
                worst = k;
                worst_d = d;
            }
        }
        if worst_d > tol {
            keep[order[worst]] = true;
            work.push((lo, worst));
            work.push((worst, hi));
        }
    }
}

fn kept(points: &[Coordinate], keep: &[bool]) -> Vec<Coordinate> {
    points
        .iter()
        .zip(keep)
        .filter(|(_, k)| **k)
        .map(|(p, _)| *p)
        .collect()
}
