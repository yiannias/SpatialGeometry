use crate::Coordinate;
use crate::intersection::*;
use crate::math::approx_eq;

#[test]
fn test_line_line_intersecting() {
    let p1 = Coordinate::new(0.0, 0.0);
    let p2 = Coordinate::new(10.0, 0.0);
    let p3 = Coordinate::new(5.0, -5.0);
    let p4 = Coordinate::new(5.0, 5.0);
    let result = line_line(&p1, &p2, &p3, &p4);
    assert!(result.is_some());
    let pt = result.unwrap();
    assert!(approx_eq(pt.x(), 5.0, 1e-10));
    assert!(approx_eq(pt.y(), 0.0, 1e-10));
}

#[test]
fn test_line_line_parallel() {
    let p1 = Coordinate::new(0.0, 0.0);
    let p2 = Coordinate::new(10.0, 0.0);
    let p3 = Coordinate::new(0.0, 5.0);
    let p4 = Coordinate::new(10.0, 5.0);
    assert!(line_line(&p1, &p2, &p3, &p4).is_none());
}

#[test]
fn test_segment_segment_intersecting() {
    let p1 = Coordinate::new(0.0, 0.0);
    let p2 = Coordinate::new(10.0, 0.0);
    let p3 = Coordinate::new(5.0, -5.0);
    let p4 = Coordinate::new(5.0, 5.0);
    let result = segment_segment(&p1, &p2, &p3, &p4);
    assert!(result.is_some());
    let pt = result.unwrap();
    assert!(approx_eq(pt.x(), 5.0, 1e-10));
    assert!(approx_eq(pt.y(), 0.0, 1e-10));
}

#[test]
fn test_segment_segment_no_intersect() {
    let p1 = Coordinate::new(0.0, 0.0);
    let p2 = Coordinate::new(5.0, 0.0);
    let p3 = Coordinate::new(6.0, -5.0);
    let p4 = Coordinate::new(6.0, 5.0);
    assert!(segment_segment(&p1, &p2, &p3, &p4).is_none());
}

#[test]
fn test_segment_segment_endpoint_touch() {
    let p1 = Coordinate::new(0.0, 0.0);
    let p2 = Coordinate::new(5.0, 0.0);
    let p3 = Coordinate::new(5.0, 0.0);
    let p4 = Coordinate::new(10.0, 0.0);
    let result = segment_segment(&p1, &p2, &p3, &p4);
    assert!(result.is_some());
    let pt = result.unwrap();
    assert!(approx_eq(pt.x(), 5.0, 1e-10));
    assert!(approx_eq(pt.y(), 0.0, 1e-10));
}

#[test]
fn test_line_circle_two_intersections() {
    let a = Coordinate::new(-10.0, 0.0);
    let b = Coordinate::new(10.0, 0.0);
    let center = Coordinate::new(0.0, 0.0);
    let result = line_circle(&a, &b, &center, 5.0);
    assert_eq!(result.len(), 2);
    assert!(approx_eq(result[0].x(), -5.0, 1e-10) || approx_eq(result[0].x(), 5.0, 1e-10));
    assert!(approx_eq(result[1].x(), -5.0, 1e-10) || approx_eq(result[1].x(), 5.0, 1e-10));
}

#[test]
fn test_line_circle_tangent() {
    let a = Coordinate::new(0.0, 5.0);
    let b = Coordinate::new(10.0, 5.0);
    let center = Coordinate::new(0.0, 0.0);
    let result = line_circle(&a, &b, &center, 5.0);
    assert_eq!(result.len(), 1);
}

#[test]
fn test_line_circle_no_intersection() {
    let a = Coordinate::new(0.0, 10.0);
    let b = Coordinate::new(10.0, 10.0);
    let center = Coordinate::new(0.0, 0.0);
    let result = line_circle(&a, &b, &center, 5.0);
    assert_eq!(result.len(), 0);
}

#[test]
fn test_circle_circle_two_intersections() {
    let c1 = Coordinate::new(0.0, 0.0);
    let c2 = Coordinate::new(5.0, 0.0);
    let result = circle_circle(&c1, 5.0, &c2, 5.0);
    assert_eq!(result.len(), 2);
}

#[test]
fn test_circle_circle_tangent() {
    let c1 = Coordinate::new(0.0, 0.0);
    let c2 = Coordinate::new(10.0, 0.0);
    let result = circle_circle(&c1, 5.0, &c2, 5.0);
    assert_eq!(result.len(), 1);
    let pt = result[0];
    assert!(approx_eq(pt.x(), 5.0, 1e-10));
    assert!(approx_eq(pt.y(), 0.0, 1e-10));
}

#[test]
fn test_circle_circle_no_intersection() {
    let c1 = Coordinate::new(0.0, 0.0);
    let c2 = Coordinate::new(20.0, 0.0);
    let result = circle_circle(&c1, 5.0, &c2, 5.0);
    assert_eq!(result.len(), 0);
}

#[test]
fn test_circle_circle_concentric() {
    let c1 = Coordinate::new(0.0, 0.0);
    let c2 = Coordinate::new(0.0, 0.0);
    let result = circle_circle(&c1, 5.0, &c2, 3.0);
    assert_eq!(result.len(), 0);
}

#[test]
fn test_ray_circle_forward() {
    let origin = Coordinate::new(0.0, 0.0);
    let dir = crate::Vector2::new(1.0, 0.0);
    let center = Coordinate::new(10.0, 0.0);
    let result = ray_circle(&origin, &dir, &center, 5.0);
    assert_eq!(result.len(), 2);
    assert!(approx_eq(result[0].x(), 5.0, 1e-10));
    assert!(approx_eq(result[1].x(), 15.0, 1e-10));
}

#[test]
fn test_ray_circle_two_intersections() {
    let origin = Coordinate::new(-10.0, 0.0);
    let dir = crate::Vector2::new(1.0, 0.0);
    let center = Coordinate::new(0.0, 0.0);
    let result = ray_circle(&origin, &dir, &center, 5.0);
    assert_eq!(result.len(), 2);
}

#[test]
fn test_line_circle_degenerate_line() {
    let a = Coordinate::new(0.0, 0.0);
    let b = Coordinate::new(0.0, 0.0);
    let center = Coordinate::new(0.0, 0.0);
    let result = line_circle(&a, &b, &center, 5.0);
    assert_eq!(result.len(), 1);
    let pt = result[0];
    assert!(approx_eq(pt.x(), 0.0, 1e-10));
    assert!(approx_eq(pt.y(), 0.0, 1e-10));
}

#[test]
fn test_line_circle_degenerate_line_outside() {
    let a = Coordinate::new(10.0, 0.0);
    let b = Coordinate::new(10.0, 0.0);
    let center = Coordinate::new(0.0, 0.0);
    let result = line_circle(&a, &b, &center, 5.0);
    assert_eq!(result.len(), 0);
}

#[test]
fn test_ray_circle_behind() {
    let origin = Coordinate::new(20.0, 0.0);
    let dir = crate::Vector2::new(1.0, 0.0);
    let center = Coordinate::new(10.0, 0.0);
    let result = ray_circle(&origin, &dir, &center, 5.0);
    assert_eq!(result.len(), 0);
}

#[test]
fn test_segment_intersects_area_fully_inside() {
    let area = crate::Area::new(Coordinate::new(0.0, 0.0), Coordinate::new(10.0, 10.0));
    assert!(segment_intersects_area(
        &Coordinate::new(2.0, 2.0),
        &Coordinate::new(8.0, 8.0),
        &area
    ));
}

#[test]
fn test_segment_intersects_area_crossing_through() {
    let area = crate::Area::new(Coordinate::new(0.0, 0.0), Coordinate::new(10.0, 10.0));
    // Both endpoints outside, but the segment passes straight through.
    assert!(segment_intersects_area(
        &Coordinate::new(-5.0, 5.0),
        &Coordinate::new(15.0, 5.0),
        &area
    ));
}

#[test]
fn test_segment_intersects_area_fully_outside() {
    let area = crate::Area::new(Coordinate::new(0.0, 0.0), Coordinate::new(10.0, 10.0));
    assert!(!segment_intersects_area(
        &Coordinate::new(20.0, 20.0),
        &Coordinate::new(30.0, 30.0),
        &area
    ));
}

#[test]
fn test_segment_intersects_area_bbox_overlaps_but_segment_misses() {
    // Diagonal segment whose bounding box overlaps the area, but the
    // segment itself passes outside it (this is exactly the case a naive
    // bbox-vs-bbox test would get wrong).
    let area = crate::Area::new(Coordinate::new(4.0, 4.0), Coordinate::new(6.0, 6.0));
    assert!(!segment_intersects_area(
        &Coordinate::new(0.0, 10.0),
        &Coordinate::new(3.0, 7.0),
        &area
    ));
}
