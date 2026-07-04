use crate::Coordinate;
use crate::math::*;

#[test]
fn test_approx_eq_equal() {
    assert!(approx_eq(1.0, 1.0, 1e-10));
}

#[test]
fn test_approx_eq_within_tolerance() {
    assert!(approx_eq(1.0, 1.0 + 1e-11, 1e-10));
}

#[test]
fn test_approx_eq_outside_tolerance() {
    assert!(!approx_eq(1.0, 1.0 + 1e-9, 1e-10));
}

#[test]
fn test_approx_zero_zero() {
    assert!(approx_zero(0.0, 1e-10));
}

#[test]
fn test_approx_zero_near() {
    assert!(approx_zero(1e-11, 1e-10));
}

#[test]
fn test_approx_zero_not() {
    assert!(!approx_zero(1.0, 1e-10));
}

#[test]
fn test_correct_angle_pi() {
    let result = correct_angle(std::f64::consts::PI);
    assert!(approx_eq(result, std::f64::consts::PI, 1e-10));
}

#[test]
fn test_correct_angle_negative() {
    let result = correct_angle(-std::f64::consts::PI / 2.0);
    assert!(approx_eq(result, -std::f64::consts::PI / 2.0, 1e-10));
}

#[test]
fn test_correct_angle_wraps_above_pi() {
    let result = correct_angle(3.0 * std::f64::consts::PI / 2.0);
    assert!(approx_eq(result, -std::f64::consts::PI / 2.0, 1e-10));
}

#[test]
fn test_correct_angle_wraps_below_neg_pi() {
    let result = correct_angle(-3.0 * std::f64::consts::PI / 2.0);
    assert!(approx_eq(result, std::f64::consts::PI / 2.0, 1e-10));
}

#[test]
fn test_normalize_angle_zero_to_2pi() {
    let result = normalize_angle(3.0 * std::f64::consts::PI);
    assert!(approx_eq(result, std::f64::consts::PI, 1e-10));
}

#[test]
fn test_normalize_angle_negative() {
    let result = normalize_angle(-std::f64::consts::PI / 2.0);
    assert!(approx_eq(result, 3.0 * std::f64::consts::PI / 2.0, 1e-10));
}

#[test]
fn test_is_angle_between_ccw() {
    let angle = std::f64::consts::PI / 2.0;
    assert!(is_angle_between(angle, 0.0, std::f64::consts::PI, true));
}

#[test]
fn test_is_angle_between_not_ccw() {
    let angle = -std::f64::consts::PI / 2.0;
    assert!(!is_angle_between(angle, 0.0, std::f64::consts::PI, true));
}

#[test]
fn test_is_angle_between_cw() {
    let angle = -std::f64::consts::PI / 2.0;
    assert!(is_angle_between(angle, 0.0, -std::f64::consts::PI, false));
}

#[test]
fn test_angle_difference_positive() {
    let diff = angle_difference(0.0, std::f64::consts::PI / 2.0);
    assert!(approx_eq(diff, std::f64::consts::PI / 2.0, 1e-10));
}

#[test]
fn test_angle_difference_negative() {
    let diff = angle_difference(std::f64::consts::PI / 2.0, 0.0);
    assert!(approx_eq(diff, -std::f64::consts::PI / 2.0, 1e-10));
}

#[test]
fn test_angle_difference_short() {
    let diff = angle_difference_short(0.0, std::f64::consts::PI, true);
    assert!(approx_eq(diff, std::f64::consts::PI, 1e-10));
}

#[test]
fn test_angle_bisector() {
    let bisector = angle_bisector(0.0, std::f64::consts::PI / 2.0);
    assert!(approx_eq(bisector, std::f64::consts::PI / 4.0, 1e-10));
}

#[test]
fn test_cross_product_2d_ccw() {
    let p1 = Coordinate::new(0.0, 0.0);
    let p2 = Coordinate::new(1.0, 0.0);
    let p3 = Coordinate::new(0.0, 1.0);
    let cross = cross_product_2d(&p1, &p2, &p3);
    assert!(cross > 0.0);
}

#[test]
fn test_cross_product_2d_cw() {
    let p1 = Coordinate::new(0.0, 0.0);
    let p2 = Coordinate::new(0.0, 1.0);
    let p3 = Coordinate::new(1.0, 0.0);
    let cross = cross_product_2d(&p1, &p2, &p3);
    assert!(cross < 0.0);
}

#[test]
fn test_cross_product_2d_collinear() {
    let p1 = Coordinate::new(0.0, 0.0);
    let p2 = Coordinate::new(1.0, 1.0);
    let p3 = Coordinate::new(2.0, 2.0);
    let cross = cross_product_2d(&p1, &p2, &p3);
    assert!(approx_zero(cross, 1e-10));
}

#[test]
fn test_is_collinear_true() {
    let p1 = Coordinate::new(0.0, 0.0);
    let p2 = Coordinate::new(1.0, 1.0);
    let p3 = Coordinate::new(2.0, 2.0);
    assert!(is_collinear(&p1, &p2, &p3, 1e-10));
}

#[test]
fn test_is_collinear_false() {
    let p1 = Coordinate::new(0.0, 0.0);
    let p2 = Coordinate::new(1.0, 0.0);
    let p3 = Coordinate::new(0.0, 1.0);
    assert!(!is_collinear(&p1, &p2, &p3, 1e-10));
}

#[test]
fn test_clamp_within() {
    assert_eq!(clamp(0.5, 0.0, 1.0), 0.5);
}

#[test]
fn test_clamp_below() {
    assert_eq!(clamp(-0.5, 0.0, 1.0), 0.0);
}

#[test]
fn test_clamp_above() {
    assert_eq!(clamp(1.5, 0.0, 1.0), 1.0);
}
