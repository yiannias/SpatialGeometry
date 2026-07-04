use crate::Coordinate;
use crate::distance::*;
use crate::math::approx_eq;

#[test]
fn test_point_to_line_horizontal() {
    let p = Coordinate::new(0.0, 5.0);
    let a = Coordinate::new(0.0, 0.0);
    let b = Coordinate::new(10.0, 0.0);
    assert!(approx_eq(point_to_line(&p, &a, &b), 5.0, 1e-10));
}

#[test]
fn test_point_to_line_on_line() {
    let p = Coordinate::new(3.0, 0.0);
    let a = Coordinate::new(0.0, 0.0);
    let b = Coordinate::new(10.0, 0.0);
    assert!(approx_eq(point_to_line(&p, &a, &b), 0.0, 1e-10));
}

#[test]
fn test_signed_distance_to_line_positive() {
    let p = Coordinate::new(0.0, 5.0);
    let a = Coordinate::new(0.0, 0.0);
    let b = Coordinate::new(10.0, 0.0);
    let d = signed_distance_to_line(&p, &a, &b);
    assert!(d > 0.0);
}

#[test]
fn test_signed_distance_to_line_negative() {
    let p = Coordinate::new(0.0, -5.0);
    let a = Coordinate::new(0.0, 0.0);
    let b = Coordinate::new(10.0, 0.0);
    let d = signed_distance_to_line(&p, &a, &b);
    assert!(d < 0.0);
}

#[test]
fn test_point_to_segment_beyond_end() {
    let p = Coordinate::new(15.0, 0.0);
    let a = Coordinate::new(0.0, 0.0);
    let b = Coordinate::new(10.0, 0.0);
    assert!(approx_eq(point_to_segment(&p, &a, &b), 5.0, 1e-10));
}

#[test]
fn test_point_to_segment_perpendicular() {
    let p = Coordinate::new(5.0, 5.0);
    let a = Coordinate::new(0.0, 0.0);
    let b = Coordinate::new(10.0, 0.0);
    assert!(approx_eq(point_to_segment(&p, &a, &b), 5.0, 1e-10));
}

#[test]
fn test_closest_point_on_segment_middle() {
    let p = Coordinate::new(5.0, 5.0);
    let a = Coordinate::new(0.0, 0.0);
    let b = Coordinate::new(10.0, 0.0);
    let cp = closest_point_on_segment(&p, &a, &b);
    assert!(approx_eq(cp.x(), 5.0, 1e-10));
    assert!(approx_eq(cp.y(), 0.0, 1e-10));
}

#[test]
fn test_closest_point_on_segment_before() {
    let p = Coordinate::new(-5.0, 0.0);
    let a = Coordinate::new(0.0, 0.0);
    let b = Coordinate::new(10.0, 0.0);
    let cp = closest_point_on_segment(&p, &a, &b);
    assert!(approx_eq(cp.x(), 0.0, 1e-10));
    assert!(approx_eq(cp.y(), 0.0, 1e-10));
}

#[test]
fn test_closest_point_on_segment_after() {
    let p = Coordinate::new(15.0, 0.0);
    let a = Coordinate::new(0.0, 0.0);
    let b = Coordinate::new(10.0, 0.0);
    let cp = closest_point_on_segment(&p, &a, &b);
    assert!(approx_eq(cp.x(), 10.0, 1e-10));
    assert!(approx_eq(cp.y(), 0.0, 1e-10));
}

#[test]
fn test_point_to_circle_center() {
    let p = Coordinate::new(0.0, 0.0);
    let c = Coordinate::new(0.0, 0.0);
    assert!(approx_eq(point_to_circle(&p, &c, 5.0), -5.0, 1e-10));
}

#[test]
fn test_point_to_circle_outside() {
    let p = Coordinate::new(10.0, 0.0);
    let c = Coordinate::new(0.0, 0.0);
    assert!(approx_eq(point_to_circle(&p, &c, 5.0), 5.0, 1e-10));
}

#[test]
fn test_point_to_circle_on() {
    let p = Coordinate::new(5.0, 0.0);
    let c = Coordinate::new(0.0, 0.0);
    assert!(approx_eq(point_to_circle(&p, &c, 5.0), 0.0, 1e-10));
}

#[test]
fn test_point_to_line_degenerate() {
    let p = Coordinate::new(5.0, 5.0);
    let a = Coordinate::new(0.0, 0.0);
    let b = Coordinate::new(0.0, 0.0);
    let d = point_to_line(&p, &a, &b);
    let expected = p.distance_to(&a);
    assert!(approx_eq(d, expected, 1e-10));
}

#[test]
fn test_point_to_segment_degenerate() {
    let p = Coordinate::new(5.0, 5.0);
    let a = Coordinate::new(0.0, 0.0);
    let b = Coordinate::new(0.0, 0.0);
    let d = point_to_segment(&p, &a, &b);
    let expected = p.distance_to(&a);
    assert!(approx_eq(d, expected, 1e-10));
}

#[test]
fn test_nearest_point_on_circle() {
    let p = Coordinate::new(10.0, 0.0);
    let c = Coordinate::new(0.0, 0.0);
    let np = nearest_point_on_circle(&p, &c, 5.0);
    assert!(approx_eq(np.x(), 5.0, 1e-10));
    assert!(approx_eq(np.y(), 0.0, 1e-10));
}


#[test]
fn test_signed_distance_to_line_degenerate() {
    let p = Coordinate::new(5.0, 5.0);
    let a = Coordinate::new(0.0, 0.0);
    let b = Coordinate::new(0.0, 0.0);
    let d = signed_distance_to_line(&p, &a, &b);
    assert!(crate::math::approx_eq(d, 0.0, 1e-10));
}
