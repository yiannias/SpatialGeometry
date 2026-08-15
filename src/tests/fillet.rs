use crate::Coordinate;
use crate::fillet::{chamfer_lines, fillet_lines};
use crate::math::approx_eq;

#[test]
fn perpendicular_fillet_has_correct_tangent_points_and_radius() {
    // Corner at origin: line a along +X (picked near (10,0)), line b along
    // +Y (picked near (0,10)). A 90-degree corner filleted with radius 2
    // should trim both lines back by exactly 2 units (tan(45deg) == 1).
    let a1 = Coordinate::new(0.0, 0.0);
    let a2 = Coordinate::new(10.0, 0.0);
    let pick_a = Coordinate::new(8.0, 0.0);
    let b1 = Coordinate::new(0.0, 0.0);
    let b2 = Coordinate::new(0.0, 10.0);
    let pick_b = Coordinate::new(0.0, 8.0);

    let result = fillet_lines(a1, a2, pick_a, b1, b2, pick_b, 2.0).expect("fillet should succeed");
    assert!(approx_eq(result.trim_a.x(), 2.0, 1e-9));
    assert!(approx_eq(result.trim_a.y(), 0.0, 1e-9));
    assert!(approx_eq(result.trim_b.x(), 0.0, 1e-9));
    assert!(approx_eq(result.trim_b.y(), 2.0, 1e-9));
    assert!(approx_eq(result.arc_radius, 2.0, 1e-9));
    // Arc center of a 90-degree corner fillet sits at (r, r) from the corner.
    assert!(approx_eq(result.arc_center.x(), 2.0, 1e-9));
    assert!(approx_eq(result.arc_center.y(), 2.0, 1e-9));
    // Tangent points must lie exactly `radius` from the arc center.
    assert!(approx_eq(
        result.arc_center.distance_to(&result.trim_a),
        2.0,
        1e-9
    ));
    assert!(approx_eq(
        result.arc_center.distance_to(&result.trim_b),
        2.0,
        1e-9
    ));
}

#[test]
fn acute_angle_fillet_tangent_points_at_correct_radius() {
    // A 60-degree corner (acute): line a along +X, line b at 60 degrees.
    let a1 = Coordinate::new(0.0, 0.0);
    let a2 = Coordinate::new(10.0, 0.0);
    let pick_a = Coordinate::new(8.0, 0.0);
    let angle_b = 60.0_f64.to_radians();
    let b1 = Coordinate::new(0.0, 0.0);
    let b2 = Coordinate::new(10.0 * angle_b.cos(), 10.0 * angle_b.sin());
    let pick_b = Coordinate::new(8.0 * angle_b.cos(), 8.0 * angle_b.sin());

    let result = fillet_lines(a1, a2, pick_a, b1, b2, pick_b, 1.0).expect("fillet should succeed");
    assert!(approx_eq(
        result.arc_center.distance_to(&result.trim_a),
        1.0,
        1e-9
    ));
    assert!(approx_eq(
        result.arc_center.distance_to(&result.trim_b),
        1.0,
        1e-9
    ));
    // Tangent points must lie on their respective source lines (y == 0 for a).
    assert!(approx_eq(result.trim_a.y(), 0.0, 1e-9));
}

#[test]
fn obtuse_angle_fillet_tangent_points_at_correct_radius() {
    // A 120-degree corner (obtuse): line a along +X, line b at 120 degrees.
    let a1 = Coordinate::new(0.0, 0.0);
    let a2 = Coordinate::new(10.0, 0.0);
    let pick_a = Coordinate::new(8.0, 0.0);
    let angle_b = 120.0_f64.to_radians();
    let b1 = Coordinate::new(0.0, 0.0);
    let b2 = Coordinate::new(10.0 * angle_b.cos(), 10.0 * angle_b.sin());
    let pick_b = Coordinate::new(8.0 * angle_b.cos(), 8.0 * angle_b.sin());

    let result = fillet_lines(a1, a2, pick_a, b1, b2, pick_b, 1.0).expect("fillet should succeed");
    assert!(approx_eq(
        result.arc_center.distance_to(&result.trim_a),
        1.0,
        1e-9
    ));
    assert!(approx_eq(
        result.arc_center.distance_to(&result.trim_b),
        1.0,
        1e-9
    ));
}

#[test]
fn zero_radius_fillet_trims_and_joins_at_corner() {
    let a1 = Coordinate::new(0.0, 0.0);
    let a2 = Coordinate::new(10.0, 0.0);
    let pick_a = Coordinate::new(8.0, 0.0);
    let b1 = Coordinate::new(0.0, 0.0);
    let b2 = Coordinate::new(0.0, 10.0);
    let pick_b = Coordinate::new(0.0, 8.0);

    let result = fillet_lines(a1, a2, pick_a, b1, b2, pick_b, 0.0)
        .expect("zero-radius fillet should succeed");
    assert!(approx_eq(result.trim_a.x(), 0.0, 1e-9));
    assert!(approx_eq(result.trim_a.y(), 0.0, 1e-9));
    assert_eq!(result.trim_a.x(), result.trim_b.x());
    assert_eq!(result.trim_a.y(), result.trim_b.y());
    assert_eq!(result.arc_radius, 0.0);
}

#[test]
fn parallel_lines_fillet_returns_none() {
    let a1 = Coordinate::new(0.0, 0.0);
    let a2 = Coordinate::new(10.0, 0.0);
    let b1 = Coordinate::new(0.0, 5.0);
    let b2 = Coordinate::new(10.0, 5.0);
    let pick_a = Coordinate::new(5.0, 0.0);
    let pick_b = Coordinate::new(5.0, 5.0);

    assert!(fillet_lines(a1, a2, pick_a, b1, b2, pick_b, 1.0).is_none());
}

#[test]
fn chamfer_equal_distances() {
    let a1 = Coordinate::new(0.0, 0.0);
    let a2 = Coordinate::new(10.0, 0.0);
    let pick_a = Coordinate::new(8.0, 0.0);
    let b1 = Coordinate::new(0.0, 0.0);
    let b2 = Coordinate::new(0.0, 10.0);
    let pick_b = Coordinate::new(0.0, 8.0);

    let result =
        chamfer_lines(a1, a2, pick_a, b1, b2, pick_b, 2.0, 2.0).expect("chamfer should succeed");
    assert!(approx_eq(result.trim_a.x(), 2.0, 1e-9));
    assert!(approx_eq(result.trim_a.y(), 0.0, 1e-9));
    assert!(approx_eq(result.trim_b.x(), 0.0, 1e-9));
    assert!(approx_eq(result.trim_b.y(), 2.0, 1e-9));
}

#[test]
fn chamfer_unequal_distances() {
    let a1 = Coordinate::new(0.0, 0.0);
    let a2 = Coordinate::new(10.0, 0.0);
    let pick_a = Coordinate::new(8.0, 0.0);
    let b1 = Coordinate::new(0.0, 0.0);
    let b2 = Coordinate::new(0.0, 10.0);
    let pick_b = Coordinate::new(0.0, 8.0);

    let result =
        chamfer_lines(a1, a2, pick_a, b1, b2, pick_b, 3.0, 1.0).expect("chamfer should succeed");
    assert!(approx_eq(result.trim_a.x(), 3.0, 1e-9));
    assert!(approx_eq(result.trim_a.y(), 0.0, 1e-9));
    assert!(approx_eq(result.trim_b.x(), 0.0, 1e-9));
    assert!(approx_eq(result.trim_b.y(), 1.0, 1e-9));
}

#[test]
fn chamfer_parallel_lines_returns_none() {
    let a1 = Coordinate::new(0.0, 0.0);
    let a2 = Coordinate::new(10.0, 0.0);
    let b1 = Coordinate::new(0.0, 5.0);
    let b2 = Coordinate::new(10.0, 5.0);
    let pick_a = Coordinate::new(5.0, 0.0);
    let pick_b = Coordinate::new(5.0, 5.0);

    assert!(chamfer_lines(a1, a2, pick_a, b1, b2, pick_b, 1.0, 1.0).is_none());
}
