//! Pairwise cubic intersection refinement using conservative Bezier hulls.
use super::{FitError, FitSpline, split_at, valid_tolerance};
use crate::{BezierCubic, Coordinate};

fn bounds(b: BezierCubic) -> (Coordinate, Coordinate) {
    let mut lo = b.p0;
    let mut hi = b.p0;
    for p in [b.p1, b.p2, b.p3] {
        lo = Coordinate::new(lo.x().min(p.x()), lo.y().min(p.y()));
        hi = Coordinate::new(hi.x().max(p.x()), hi.y().max(p.y()));
    }
    (lo, hi)
}
fn add(out: &mut Vec<Coordinate>, p: Coordinate, tol: f64) {
    if !out.iter().any(|q| q.distance_to(&p) <= tol * 2.) {
        out.push(p);
    }
}
impl FitSpline {
    /// True-curve intersections refined to absolute tolerance. Coincident
    /// control nets return overlap endpoints rather than an unbounded cloud.
    /// Work/depth caps return an error, never an uncertified approximation.
    pub fn intersections(&self, other: &Self, tolerance: f64) -> Result<Vec<Coordinate>, FitError> {
        valid_tolerance(tolerance)?;
        if self.spans == other.spans || self.reversed().spans == other.spans {
            let mut out = vec![self.spans[0].p0];
            add(&mut out, self.spans.last().unwrap().p3, tolerance);
            return Ok(out);
        }
        if self.spans.len().saturating_mul(other.spans.len()) > 1_000_000 {
            return Err(FitError::Limit);
        }
        let mut stack = Vec::new();
        let mut out = Vec::new();
        let mut budget = 1_000_000;
        for a in &self.spans {
            for b in &other.spans {
                stack.push((*a, *b, 0usize));
            }
        }
        while let Some((a, b, depth)) = stack.pop() {
            if budget == 0 || depth > 80 {
                return Err(FitError::Limit);
            }
            budget -= 1;
            let (al, ah) = bounds(a);
            let (bl, bh) = bounds(b);
            let epsilon = [al, ah, bl, bh]
                .into_iter()
                .map(|p| p.x().abs().max(p.y().abs()))
                .fold(1., f64::max)
                * f64::EPSILON
                * 8.;
            if al.x() > bh.x() + epsilon
                || bl.x() > ah.x() + epsilon
                || al.y() > bh.y() + epsilon
                || bl.y() > ah.y() + epsilon
            {
                continue;
            }
            if a == b || a == BezierCubic::new(b.p3, b.p2, b.p1, b.p0) {
                add(&mut out, a.p0, tolerance);
                add(&mut out, a.p3, tolerance);
                continue;
            }
            let da = al.distance_to(&ah);
            let db = bl.distance_to(&bh);
            if da.max(db) <= tolerance * 0.25 {
                let p = a.at(0.5);
                let q = b.at(0.5);
                if p.distance_to(&q) <= tolerance {
                    add(&mut out, p, tolerance);
                }
                continue;
            }
            if da >= db {
                let (x, y) = split_at(a, 0.5);
                stack.push((y, b, depth + 1));
                stack.push((x, b, depth + 1));
            } else {
                let (x, y) = split_at(b, 0.5);
                stack.push((a, y, depth + 1));
                stack.push((a, x, depth + 1));
            }
        }
        Ok(out)
    }
}
