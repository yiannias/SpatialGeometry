use crate::Coordinate;
use crate::Vector2;
use crate::transform::Transform2D;
use crate::math::approx_eq;

#[test]
fn test_identity() {
    let t = Transform2D::identity();
    let p = t.transform_point(&Coordinate::new(3.0, 4.0));
    assert!(approx_eq(p.x(), 3.0, 1e-10));
    assert!(approx_eq(p.y(), 4.0, 1e-10));
}

#[test]
fn test_translate() {
    let t = Transform2D::translate(2.0, 3.0);
    let p = t.transform_point(&Coordinate::new(1.0, 1.0));
    assert!(approx_eq(p.x(), 3.0, 1e-10));
    assert!(approx_eq(p.y(), 4.0, 1e-10));
}

#[test]
fn test_rotate() {
    let t = Transform2D::rotate(std::f64::consts::PI / 2.0);
    let p = t.transform_point(&Coordinate::new(1.0, 0.0));
    assert!(approx_eq(p.x(), 0.0, 1e-10));
    assert!(approx_eq(p.y(), 1.0, 1e-10));
}

#[test]
fn test_scale() {
    let t = Transform2D::scale(2.0, 3.0);
    let p = t.transform_point(&Coordinate::new(1.0, 1.0));
    assert!(approx_eq(p.x(), 2.0, 1e-10));
    assert!(approx_eq(p.y(), 3.0, 1e-10));
}

#[test]
fn test_uniform_scale() {
    let t = Transform2D::uniform_scale(2.0);
    let p = t.transform_point(&Coordinate::new(1.0, 1.0));
    assert!(approx_eq(p.x(), 2.0, 1e-10));
    assert!(approx_eq(p.y(), 2.0, 1e-10));
}

#[test]
fn test_then_compose() {
    let t1 = Transform2D::translate(1.0, 0.0);
    let t2 = Transform2D::translate(0.0, 1.0);
    let combined = t1.then(&t2);
    let p = combined.transform_point(&Coordinate::new(0.0, 0.0));
    assert!(approx_eq(p.x(), 1.0, 1e-10));
    assert!(approx_eq(p.y(), 1.0, 1e-10));
}

#[test]
fn test_inverse_round_trip() {
    let t = Transform2D::translate(5.0, 10.0);
    let inv = t.inverse().unwrap();
    let p = Coordinate::new(3.0, 7.0);
    let transformed = t.transform_point(&p);
    let back = inv.transform_point(&transformed);
    assert!(approx_eq(back.x(), p.x(), 1e-10));
    assert!(approx_eq(back.y(), p.y(), 1e-10));
}

#[test]
fn test_decompose() {
    let t = Transform2D::translate(2.0, 3.0)
        .then(&Transform2D::rotate(std::f64::consts::PI / 2.0));
    let (trans, rot, (sx, sy)) = t.decompose();
    assert!(approx_eq(trans.x(), 2.0, 1e-10));
    assert!(approx_eq(trans.y(), 3.0, 1e-10));
    assert!(approx_eq(rot, std::f64::consts::PI / 2.0, 1e-10));
    assert!(approx_eq(sx, 1.0, 1e-10));
    assert!(approx_eq(sy, 1.0, 1e-10));
}

#[test]
fn test_transform_vector_no_translation() {
    let t = Transform2D::translate(5.0, 10.0);
    let v = Vector2::new(1.0, 0.0);
    let tv = t.transform_vector(&v);
    assert!(approx_eq(tv.x(), 1.0, 1e-10));
    assert!(approx_eq(tv.y(), 0.0, 1e-10));
}

#[test]
fn test_mirror_x_axis() {
    let axis1 = Coordinate::new(0.0, 0.0);
    let axis2 = Coordinate::new(1.0, 0.0);
    let t = Transform2D::mirror(&axis1, &axis2);
    let p = t.transform_point(&Coordinate::new(1.0, 2.0));
    assert!(approx_eq(p.x(), 1.0, 1e-10));
    assert!(approx_eq(p.y(), -2.0, 1e-10));
}

#[test]
fn test_inverse_zero_scale_returns_none() {
    let t = Transform2D::scale(0.0, 1.0);
    assert!(t.inverse().is_none());
}
