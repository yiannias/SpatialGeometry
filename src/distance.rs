use super::Coordinate;
use crate::math::cross_product_2d;

pub fn point_to_line(point: &Coordinate, line_a: &Coordinate, line_b: &Coordinate) -> f64 {
    let dist = line_a.distance_to(line_b);
    if dist < 1e-15 {
        return point.distance_to(line_a);
    }
    cross_product_2d(line_a, line_b, point).abs() / dist
}

pub fn signed_distance_to_line(
    point: &Coordinate,
    line_a: &Coordinate,
    line_b: &Coordinate,
) -> f64 {
    let dist = line_a.distance_to(line_b);
    if dist < 1e-15 {
        return 0.0;
    }
    cross_product_2d(line_a, line_b, point) / dist
}

pub fn point_to_segment(point: &Coordinate, seg_a: &Coordinate, seg_b: &Coordinate) -> f64 {
    let dx = seg_b.x() - seg_a.x();
    let dy = seg_b.y() - seg_a.y();
    let len2 = dx * dx + dy * dy;
    if len2 < 1e-15 {
        return point.distance_to(seg_a);
    }
    let t = ((point.x() - seg_a.x()) * dx + (point.y() - seg_a.y()) * dy) / len2;
    let t = t.clamp(0.0, 1.0);
    let proj_x = seg_a.x() + t * dx;
    let proj_y = seg_a.y() + t * dy;
    point.distance_to(&Coordinate::new(proj_x, proj_y))
}

pub fn closest_point_on_segment(
    point: &Coordinate,
    seg_a: &Coordinate,
    seg_b: &Coordinate,
) -> Coordinate {
    let dx = seg_b.x() - seg_a.x();
    let dy = seg_b.y() - seg_a.y();
    let len2 = dx * dx + dy * dy;
    if len2 < 1e-15 {
        return *seg_a;
    }
    let t = ((point.x() - seg_a.x()) * dx + (point.y() - seg_a.y()) * dy) / len2;
    let t = t.clamp(0.0, 1.0);
    Coordinate::new(seg_a.x() + t * dx, seg_a.y() + t * dy)
}

pub fn point_to_circle(point: &Coordinate, center: &Coordinate, radius: f64) -> f64 {
    point.distance_to(center) - radius
}

pub fn nearest_point_on_circle(point: &Coordinate, center: &Coordinate, radius: f64) -> Coordinate {
    let dx = point.x() - center.x();
    let dy = point.y() - center.y();
    let dist = (dx * dx + dy * dy).sqrt();
    if dist < 1e-15 {
        return Coordinate::new(center.x() + radius, center.y());
    }
    Coordinate::new(
        center.x() + dx / dist * radius,
        center.y() + dy / dist * radius,
    )
}
