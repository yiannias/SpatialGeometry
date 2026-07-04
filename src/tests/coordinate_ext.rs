use crate::Coordinate;
use crate::math::approx_eq;

#[test]
fn test_angle_origin() {
    let c = Coordinate::new(1.0, 0.0);
    assert!(approx_eq(c.angle(), 0.0, 1e-10));
}

#[test]
fn test_angle_90() {
    let c = Coordinate::new(0.0, 1.0);
    assert!(approx_eq(c.angle(), std::f64::consts::PI / 2.0, 1e-10));
}

#[test]
fn test_angle_negative() {
    let c = Coordinate::new(0.0, -1.0);
    assert!(approx_eq(c.angle(), -std::f64::consts::PI / 2.0, 1e-10));
}

#[test]
fn test_squared() {
    let c = Coordinate::new(3.0, 4.0);
    assert!(approx_eq(c.squared(), 25.0, 1e-10));
}

#[test]
fn test_dot() {
    let a = Coordinate::new(1.0, 2.0);
    let b = Coordinate::new(3.0, 4.0);
    assert!(approx_eq(a.dot(&b), 11.0, 1e-10));
}

#[test]
fn test_norm_unit_x() {
    let c = Coordinate::new(3.0, 0.0);
    let n = c.norm();
    assert!(approx_eq(n.x(), 1.0, 1e-10));
    assert!(approx_eq(n.y(), 0.0, 1e-10));
}

#[test]
fn test_norm_non_trivial() {
    let c = Coordinate::new(3.0, 4.0);
    let n = c.norm();
    assert!(approx_eq(n.x(), 0.6, 1e-10));
    assert!(approx_eq(n.y(), 0.8, 1e-10));
}

#[test]
fn test_norm_to() {
    let c = Coordinate::new(3.0, 4.0);
    let n = c.norm_to(10.0);
    assert!(approx_eq(n.x(), 6.0, 1e-10));
    assert!(approx_eq(n.y(), 8.0, 1e-10));
}

#[test]
fn test_flip_xy() {
    let c = Coordinate::new(2.0, 3.0);
    let f = c.flip_xy();
    assert!(approx_eq(f.x(), 3.0, 1e-10));
    assert!(approx_eq(f.y(), 2.0, 1e-10));
}

#[test]
fn test_rotate_90() {
    let c = Coordinate::new(1.0, 0.0);
    let r = c.rotate(std::f64::consts::PI / 2.0);
    assert!(approx_eq(r.x(), 0.0, 1e-10));
    assert!(approx_eq(r.y(), 1.0, 1e-10));
}

#[test]
fn test_rotate_180() {
    let c = Coordinate::new(1.0, 0.0);
    let r = c.rotate(std::f64::consts::PI);
    assert!(approx_eq(r.x(), -1.0, 1e-10));
    assert!(approx_eq(r.y(), 0.0, 1e-10));
}

#[test]
fn test_perp() {
    let c = Coordinate::new(1.0, 0.0);
    let p = c.perp();
    assert!(approx_eq(p.x(), 0.0, 1e-10));
    assert!(approx_eq(p.y(), 1.0, 1e-10));
}

#[test]
fn test_move_toward() {
    let c = Coordinate::new(0.0, 0.0);
    let m = c.move_toward(std::f64::consts::PI / 2.0, 5.0);
    assert!(approx_eq(m.x(), 0.0, 1e-10));
    assert!(approx_eq(m.y(), 5.0, 1e-10));
}

#[test]
fn test_move_to() {
    let start = Coordinate::new(0.0, 0.0);
    let target = Coordinate::new(3.0, 4.0);
    let m = start.move_to(&target, 5.0);
    assert!(approx_eq(m.x(), 3.0, 1e-10));
    assert!(approx_eq(m.y(), 4.0, 1e-10));
}

#[test]
fn test_move_to_partial() {
    let start = Coordinate::new(0.0, 0.0);
    let target = Coordinate::new(3.0, 4.0);
    let m = start.move_to(&target, 2.5);
    assert!(approx_eq(m.x(), 1.5, 1e-10));
    assert!(approx_eq(m.y(), 2.0, 1e-10));
}

#[test]
fn test_mirror_x_axis() {
    let c = Coordinate::new(1.0, 2.0);
    let axis1 = Coordinate::new(0.0, 0.0);
    let axis2 = Coordinate::new(1.0, 0.0);
    let m = c.mirror(&axis1, &axis2);
    assert!(approx_eq(m.x(), 1.0, 1e-10));
    assert!(approx_eq(m.y(), -2.0, 1e-10));
}

#[test]
fn test_transform2d() {
    let c = Coordinate::new(1.0, 0.0);
    let t = c.transform2d(2.0, 0.0, 0.0, 2.0, 1.0, 1.0);
    assert!(approx_eq(t.x(), 3.0, 1e-10));
    assert!(approx_eq(t.y(), 1.0, 1e-10));
}

#[test]
fn test_mirror_degenerate_axis() {
    let c = Coordinate::new(1.0, 2.0);
    let axis = Coordinate::new(3.0, 3.0);
    let m = c.mirror(&axis, &axis);
    assert_eq!(m, c);
}
