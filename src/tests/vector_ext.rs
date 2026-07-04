use crate::Vector2;
use crate::math::approx_eq;
use std::f64::consts::PI;

#[test]
fn test_squared() {
    let v = Vector2::new(3.0, 4.0);
    assert!(approx_eq(v.squared(), 25.0, 1e-10));
}

#[test]
fn test_perp() {
    let v = Vector2::new(1.0, 0.0);
    let p = v.perp();
    assert!(approx_eq(p.x(), 0.0, 1e-10));
    assert!(approx_eq(p.y(), 1.0, 1e-10));
}

#[test]
fn test_project_onto() {
    let v = Vector2::new(3.0, 4.0);
    let onto = Vector2::new(1.0, 0.0);
    let p = v.project_onto(&onto);
    assert!(approx_eq(p.x(), 3.0, 1e-10));
    assert!(approx_eq(p.y(), 0.0, 1e-10));
}

#[test]
fn test_reject_onto() {
    let v = Vector2::new(3.0, 4.0);
    let onto = Vector2::new(1.0, 0.0);
    let r = v.reject_onto(&onto);
    assert!(approx_eq(r.x(), 0.0, 1e-10));
    assert!(approx_eq(r.y(), 4.0, 1e-10));
}

#[test]
fn test_angle_to() {
    let a = Vector2::new(1.0, 0.0);
    let b = Vector2::new(0.0, 1.0);
    assert!(approx_eq(a.angle_to(&b), PI / 2.0, 1e-10));
}

#[test]
fn test_angle_to_parallel() {
    let a = Vector2::new(1.0, 0.0);
    let b = Vector2::new(2.0, 0.0);
    assert!(approx_eq(a.angle_to(&b), 0.0, 1e-10));
}

#[test]
fn test_is_perpendicular_to_true() {
    let a = Vector2::new(1.0, 0.0);
    let b = Vector2::new(0.0, 1.0);
    assert!(a.is_perpendicular_to(&b, 1e-10));
}

#[test]
fn test_is_perpendicular_to_false() {
    let a = Vector2::new(1.0, 0.0);
    let b = Vector2::new(1.0, 1.0);
    assert!(!a.is_perpendicular_to(&b, 1e-10));
}
