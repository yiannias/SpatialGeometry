use crate::Coordinate;
use crate::math::approx_eq;
use crate::polygon::*;

#[test]
fn test_signed_area_ccw_triangle() {
    let verts = vec![
        Coordinate::new(0.0, 0.0),
        Coordinate::new(1.0, 0.0),
        Coordinate::new(0.0, 1.0),
    ];
    let area = signed_area(&verts);
    assert!(area > 0.0);
    assert!(approx_eq(area, 0.5, 1e-10));
}

#[test]
fn test_signed_area_cw_triangle() {
    let verts = vec![
        Coordinate::new(0.0, 0.0),
        Coordinate::new(0.0, 1.0),
        Coordinate::new(1.0, 0.0),
    ];
    let area = signed_area(&verts);
    assert!(area < 0.0);
    assert!(approx_eq(area, -0.5, 1e-10));
}

#[test]
fn test_area_always_positive() {
    let verts = vec![
        Coordinate::new(0.0, 0.0),
        Coordinate::new(0.0, 1.0),
        Coordinate::new(1.0, 0.0),
    ];
    assert!(approx_eq(area(&verts), 0.5, 1e-10));
}

#[test]
fn test_winding_ccw() {
    let verts = vec![
        Coordinate::new(0.0, 0.0),
        Coordinate::new(1.0, 0.0),
        Coordinate::new(0.0, 1.0),
    ];
    assert!(matches!(winding(&verts), Winding::CounterClockwise));
}

#[test]
fn test_winding_cw() {
    let verts = vec![
        Coordinate::new(0.0, 0.0),
        Coordinate::new(0.0, 1.0),
        Coordinate::new(1.0, 0.0),
    ];
    assert!(matches!(winding(&verts), Winding::Clockwise));
}

#[test]
fn test_centroid_triangle() {
    let verts = vec![
        Coordinate::new(0.0, 0.0),
        Coordinate::new(1.0, 0.0),
        Coordinate::new(0.0, 1.0),
    ];
    let c = centroid(&verts);
    assert!(approx_eq(c.x(), 1.0 / 3.0, 1e-10));
    assert!(approx_eq(c.y(), 1.0 / 3.0, 1e-10));
}

#[test]
fn test_is_point_in_polygon_inside() {
    let verts = vec![
        Coordinate::new(0.0, 0.0),
        Coordinate::new(1.0, 0.0),
        Coordinate::new(1.0, 1.0),
        Coordinate::new(0.0, 1.0),
    ];
    assert!(is_point_in_polygon(&Coordinate::new(0.5, 0.5), &verts));
}

#[test]
fn test_is_point_in_polygon_outside() {
    let verts = vec![
        Coordinate::new(0.0, 0.0),
        Coordinate::new(1.0, 0.0),
        Coordinate::new(1.0, 1.0),
        Coordinate::new(0.0, 1.0),
    ];
    assert!(!is_point_in_polygon(&Coordinate::new(2.0, 2.0), &verts));
}

#[test]
fn test_is_point_on_polygon_boundary_true() {
    let verts = vec![
        Coordinate::new(0.0, 0.0),
        Coordinate::new(1.0, 0.0),
        Coordinate::new(1.0, 1.0),
        Coordinate::new(0.0, 1.0),
    ];
    assert!(is_point_on_polygon_boundary(
        &Coordinate::new(0.5, 0.0),
        &verts,
        1e-10
    ));
}

#[test]
fn test_is_polygon_convex_square() {
    let verts = vec![
        Coordinate::new(0.0, 0.0),
        Coordinate::new(1.0, 0.0),
        Coordinate::new(1.0, 1.0),
        Coordinate::new(0.0, 1.0),
    ];
    assert!(is_polygon_convex(&verts));
}

#[test]
fn test_is_polygon_convex_non_convex() {
    let verts = vec![
        Coordinate::new(0.0, 0.0),
        Coordinate::new(1.0, 0.0),
        Coordinate::new(0.5, 0.5),
        Coordinate::new(1.0, 1.0),
        Coordinate::new(0.0, 1.0),
    ];
    assert!(!is_polygon_convex(&verts));
}
