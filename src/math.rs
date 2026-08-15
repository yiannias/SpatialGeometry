use super::Coordinate;
use std::f64::consts::{PI, TAU};

pub const DEFAULT_TOLERANCE: f64 = 1e-10;

pub fn approx_eq(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

pub fn approx_zero(a: f64, tol: f64) -> bool {
    a.abs() <= tol
}

pub fn correct_angle(a: f64) -> f64 {
    let a = a % TAU;
    if a > PI {
        a - TAU
    } else if a < -PI {
        a + TAU
    } else {
        a
    }
}

pub fn normalize_angle(a: f64) -> f64 {
    let a = a % TAU;
    if a < 0.0 { a + TAU } else { a }
}

pub fn is_angle_between(angle: f64, start: f64, end: f64, ccw: bool) -> bool {
    let angle = normalize_angle(angle);
    let start = normalize_angle(start);
    let end = normalize_angle(end);
    if ccw {
        if start < end {
            angle >= start && angle <= end
        } else {
            angle >= start || angle <= end
        }
    } else {
        if start > end {
            angle <= start && angle >= end
        } else {
            angle <= start || angle >= end
        }
    }
}

pub fn angle_difference(from: f64, to: f64) -> f64 {
    correct_angle(to - from)
}

pub fn angle_difference_short(a1: f64, a2: f64, ccw: bool) -> f64 {
    let diff = correct_angle(a2 - a1);
    if ccw {
        if diff >= 0.0 { diff } else { diff + TAU }
    } else {
        if diff <= 0.0 { diff } else { diff - TAU }
    }
}

pub fn angle_bisector(a: f64, b: f64) -> f64 {
    correct_angle(a + angle_difference_short(a, b, true) / 2.0)
}

pub fn cross_product_2d(p1: &Coordinate, p2: &Coordinate, p3: &Coordinate) -> f64 {
    (p2.x() - p1.x()) * (p3.y() - p1.y()) - (p2.y() - p1.y()) * (p3.x() - p1.x())
}

pub fn is_collinear(p1: &Coordinate, p2: &Coordinate, p3: &Coordinate, tol: f64) -> bool {
    approx_zero(cross_product_2d(p1, p2, p3), tol)
}

pub fn clamp<T: PartialOrd>(val: T, min: T, max: T) -> T {
    if val < min {
        min
    } else if val > max {
        max
    } else {
        val
    }
}
