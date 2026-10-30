use super::Coordinate;
use crate::area::Area;
use crate::math::{approx_zero, cross_product_2d};

pub fn line_line(
    p1: &Coordinate,
    p2: &Coordinate,
    p3: &Coordinate,
    p4: &Coordinate,
) -> Option<Coordinate> {
    let d1x = p2.x() - p1.x();
    let d1y = p2.y() - p1.y();
    let d2x = p4.x() - p3.x();
    let d2y = p4.y() - p3.y();
    let denom = d1x * d2y - d1y * d2x;
    if approx_zero(denom, 1e-10) {
        return None;
    }
    let t = ((p3.x() - p1.x()) * d2y - (p3.y() - p1.y()) * d2x) / denom;
    Some(Coordinate::new(p1.x() + t * d1x, p1.y() + t * d1y))
}

pub fn segment_segment(
    p1: &Coordinate,
    p2: &Coordinate,
    p3: &Coordinate,
    p4: &Coordinate,
) -> Option<Coordinate> {
    let d1x = p2.x() - p1.x();
    let d1y = p2.y() - p1.y();
    let d2x = p4.x() - p3.x();
    let d2y = p4.y() - p3.y();
    let denom = d1x * d2y - d1y * d2x;
    if approx_zero(denom, 1e-10) {
        if approx_zero(cross_product_2d(p1, p2, p3), 1e-10) {
            let dot = d1x * d1x + d1y * d1y;
            if approx_zero(dot, 1e-10) {
                return Some(*p1);
            }
            let t1 = ((p3.x() - p1.x()) * d1x + (p3.y() - p1.y()) * d1y) / dot;
            let t2 = ((p4.x() - p1.x()) * d1x + (p4.y() - p1.y()) * d1y) / dot;
            let t_min = t1.min(t2).max(0.0);
            let t_max = t1.max(t2).min(1.0);
            if t_min <= t_max + 1e-10 {
                let t = (t_min + t_max) / 2.0;
                return Some(Coordinate::new(p1.x() + t * d1x, p1.y() + t * d1y));
            }
        }
        return None;
    }
    let t = ((p3.x() - p1.x()) * d2y - (p3.y() - p1.y()) * d2x) / denom;
    let u = ((p3.x() - p1.x()) * d1y - (p3.y() - p1.y()) * d1x) / denom;
    if (-1e-10..=1.0 + 1e-10).contains(&t) && (-1e-10..=1.0 + 1e-10).contains(&u) {
        Some(Coordinate::new(p1.x() + t * d1x, p1.y() + t * d1y))
    } else {
        None
    }
}

pub fn line_circle(
    line_a: &Coordinate,
    line_b: &Coordinate,
    center: &Coordinate,
    radius: f64,
) -> Vec<Coordinate> {
    let dx = line_b.x() - line_a.x();
    let dy = line_b.y() - line_a.y();
    let a = dx * dx + dy * dy;
    if a < 1e-15 {
        let d = line_a.distance_to(center);
        if d <= radius + 1e-10 {
            return vec![*line_a];
        }
        return Vec::new();
    }
    let fx = line_a.x() - center.x();
    let fy = line_a.y() - center.y();
    let b = 2.0 * (fx * dx + fy * dy);
    let c = fx * fx + fy * fy - radius * radius;
    let disc = b * b - 4.0 * a * c;
    if disc < -1e-10 {
        return Vec::new();
    }
    if disc < 1e-10 {
        let t = -b / (2.0 * a);
        return vec![Coordinate::new(line_a.x() + t * dx, line_a.y() + t * dy)];
    }
    let sqrt_disc = disc.sqrt();
    let t1 = (-b + sqrt_disc) / (2.0 * a);
    let t2 = (-b - sqrt_disc) / (2.0 * a);
    vec![
        Coordinate::new(line_a.x() + t1 * dx, line_a.y() + t1 * dy),
        Coordinate::new(line_a.x() + t2 * dx, line_a.y() + t2 * dy),
    ]
}

pub fn circle_circle(c1: &Coordinate, r1: f64, c2: &Coordinate, r2: f64) -> Vec<Coordinate> {
    let dx = c2.x() - c1.x();
    let dy = c2.y() - c1.y();
    let d = (dx * dx + dy * dy).sqrt();
    if approx_zero(d, 1e-10) || d > r1 + r2 + 1e-10 || d < (r1 - r2).abs() - 1e-10 {
        return Vec::new();
    }
    if approx_zero(d - (r1 + r2), 1e-10) || approx_zero(d - (r1 - r2).abs(), 1e-10) {
        let t = r1 / d;
        return vec![Coordinate::new(c1.x() + dx * t, c1.y() + dy * t)];
    }
    let a = (r1 * r1 - r2 * r2 + d * d) / (2.0 * d);
    let h = (r1 * r1 - a * a).sqrt();
    let px = c1.x() + dx * a / d;
    let py = c1.y() + dy * a / d;
    vec![
        Coordinate::new(px + h * dy / d, py - h * dx / d),
        Coordinate::new(px - h * dy / d, py + h * dx / d),
    ]
}

/// Liang-Barsky segment-vs-AABB clip test: true if any part of segment
/// `[a, b]` lies within `area` (either endpoint inside, or the segment
/// crosses through it) -- used for "crossing" window selection, where an
/// entity counts as hit if its geometry merely touches the selection box
/// rather than being fully enclosed by it.
pub fn segment_intersects_area(a: &Coordinate, b: &Coordinate, area: &Area) -> bool {
    let (dx, dy) = (b.x() - a.x(), b.y() - a.y());
    let (mut t0, mut t1) = (0.0_f64, 1.0_f64);
    let p = [-dx, dx, -dy, dy];
    let q = [
        a.x() - area.min.x(),
        area.max.x() - a.x(),
        a.y() - area.min.y(),
        area.max.y() - a.y(),
    ];
    for i in 0..4 {
        if approx_zero(p[i], 1e-12) {
            if q[i] < 0.0 {
                return false; // parallel and outside this boundary
            }
        } else {
            let r = q[i] / p[i];
            if p[i] < 0.0 {
                if r > t1 {
                    return false;
                }
                if r > t0 {
                    t0 = r;
                }
            } else {
                if r < t0 {
                    return false;
                }
                if r < t1 {
                    t1 = r;
                }
            }
        }
    }
    t0 <= t1
}

pub fn ray_circle(
    origin: &Coordinate,
    direction: &crate::Vector2,
    center: &Coordinate,
    radius: f64,
) -> Vec<Coordinate> {
    let fx = origin.x() - center.x();
    let fy = origin.y() - center.y();
    let dx = direction.x();
    let dy = direction.y();
    let a = dx * dx + dy * dy;
    let b = 2.0 * (fx * dx + fy * dy);
    let c = fx * fx + fy * fy - radius * radius;
    let disc = b * b - 4.0 * a * c;
    if disc < -1e-10 {
        return Vec::new();
    }
    if disc < 1e-10 {
        let t = -b / (2.0 * a);
        if t >= 0.0 {
            return vec![Coordinate::new(origin.x() + t * dx, origin.y() + t * dy)];
        }
        return Vec::new();
    }
    let sqrt_disc = disc.sqrt();
    let t1 = (-b - sqrt_disc) / (2.0 * a);
    let t2 = (-b + sqrt_disc) / (2.0 * a);
    let mut results = Vec::new();
    if t1 >= 0.0 {
        results.push(Coordinate::new(origin.x() + t1 * dx, origin.y() + t1 * dy));
    }
    if t2 >= 0.0 {
        results.push(Coordinate::new(origin.x() + t2 * dx, origin.y() + t2 * dy));
    }
    results
}
