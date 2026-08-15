use super::Coordinate;
use crate::distance::point_to_segment;
use crate::math::{approx_zero, cross_product_2d};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Winding {
    Clockwise,
    CounterClockwise,
    Collinear,
}

pub fn signed_area(vertices: &[Coordinate]) -> f64 {
    let n = vertices.len();
    if n < 3 {
        return 0.0;
    }
    let mut sum = 0.0;
    for i in 0..n {
        let j = (i + 1) % n;
        sum += vertices[i].x() * vertices[j].y();
        sum -= vertices[j].x() * vertices[i].y();
    }
    sum / 2.0
}

pub fn area(vertices: &[Coordinate]) -> f64 {
    signed_area(vertices).abs()
}

pub fn winding(vertices: &[Coordinate]) -> Winding {
    let a = signed_area(vertices);
    if approx_zero(a, 1e-10) {
        Winding::Collinear
    } else if a > 0.0 {
        Winding::CounterClockwise
    } else {
        Winding::Clockwise
    }
}

pub fn centroid(vertices: &[Coordinate]) -> Coordinate {
    let n = vertices.len();
    if n == 0 {
        return Coordinate::new(0.0, 0.0);
    }
    if n == 1 {
        return vertices[0];
    }
    if n == 2 {
        return vertices[0].midpoint(&vertices[1]);
    }
    let a = signed_area(vertices);
    if approx_zero(a, 1e-10) {
        return vertices
            .iter()
            .fold(Coordinate::new(0.0, 0.0), |acc, p| acc + *p)
            / n as f64;
    }
    let mut cx = 0.0;
    let mut cy = 0.0;
    for i in 0..n {
        let j = (i + 1) % n;
        let cross = vertices[i].x() * vertices[j].y() - vertices[j].x() * vertices[i].y();
        cx += (vertices[i].x() + vertices[j].x()) * cross;
        cy += (vertices[i].y() + vertices[j].y()) * cross;
    }
    let six_a = 6.0 * a;
    Coordinate::new(cx / six_a, cy / six_a)
}

pub fn is_point_in_polygon(point: &Coordinate, vertices: &[Coordinate]) -> bool {
    let n = vertices.len();
    if n < 3 {
        return false;
    }
    let mut inside = false;
    let mut j = n - 1;
    for i in 0..n {
        let yi = vertices[i].y();
        let yj = vertices[j].y();
        let xi = vertices[i].x();
        let xj = vertices[j].x();
        if ((yi > point.y()) != (yj > point.y()))
            && (point.x() < (xj - xi) * (point.y() - yi) / (yj - yi) + xi)
        {
            inside = !inside;
        }
        j = i;
    }
    inside
}

pub fn is_point_on_polygon_boundary(point: &Coordinate, vertices: &[Coordinate], tol: f64) -> bool {
    let n = vertices.len();
    if n < 2 {
        return false;
    }
    for i in 0..n {
        let j = (i + 1) % n;
        if point_to_segment(point, &vertices[i], &vertices[j]) <= tol {
            return true;
        }
    }
    false
}

pub fn is_polygon_convex(vertices: &[Coordinate]) -> bool {
    let n = vertices.len();
    if n < 3 {
        return false;
    }
    let mut sign: Option<bool> = None;
    for i in 0..n {
        let a = vertices[i];
        let b = vertices[(i + 1) % n];
        let c = vertices[(i + 2) % n];
        let cross = cross_product_2d(&a, &b, &c);
        if approx_zero(cross, 1e-10) {
            continue;
        }
        let current_sign = cross > 0.0;
        match sign {
            Some(s) if s != current_sign => return false,
            _ => sign = Some(current_sign),
        }
    }
    true
}
