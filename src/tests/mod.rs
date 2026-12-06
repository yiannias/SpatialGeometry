use crate::{Area, Bezier, Coordinate, Vector2};

pub mod collinear;
pub mod concentric;
pub mod coordinate_ext;
pub mod distance;
pub mod fillet;
pub mod intersection;
pub mod math;
pub mod polygon;
pub mod region;
pub mod simplify;
pub mod transform;
pub mod trim;
pub mod trim_remove;
pub mod vector_ext;

#[test]
fn coordinate_distance() {
    let a = Coordinate::new(0.0, 0.0);
    let b = Coordinate::new(3.0, 4.0);
    assert!((a.distance_to(&b) - 5.0).abs() < 1e-10);
}

#[test]
fn coordinate_midpoint() {
    let a = Coordinate::new(0.0, 0.0);
    let b = Coordinate::new(2.0, 4.0);
    let m = a.midpoint(&b);
    assert!((m.x() - 1.0).abs() < 1e-10);
    assert!((m.y() - 2.0).abs() < 1e-10);
}

#[test]
fn coordinate_rotate_around() {
    let center = Coordinate::new(0.0, 0.0);
    let p = Coordinate::new(1.0, 0.0);
    let rotated = p.rotate_around(&center, std::f64::consts::PI / 2.0);
    assert!((rotated.x() - 0.0).abs() < 1e-10);
    assert!((rotated.y() - 1.0).abs() < 1e-10);
}

#[test]
fn area_merge() {
    let a = Area::new(Coordinate::new(0.0, 0.0), Coordinate::new(1.0, 1.0));
    let b = Area::new(Coordinate::new(2.0, 2.0), Coordinate::new(3.0, 3.0));
    let merged = a.merge(&b);
    assert_eq!(merged.min, Coordinate::new(0.0, 0.0));
    assert_eq!(merged.max, Coordinate::new(3.0, 3.0));
}

#[test]
fn vector_magnitude() {
    let v = Vector2::new(3.0, 4.0);
    assert!((v.magnitude() - 5.0).abs() < 1e-10);
}

#[test]
fn bezier_evaluate() {
    let b = Bezier::new(
        Coordinate::new(0.0, 0.0),
        Coordinate::new(0.5, 1.0),
        Coordinate::new(1.0, 0.0),
    );
    let mid = b.at(0.5);
    assert!((mid.x() - 0.5).abs() < 1e-10);
    assert!((mid.y() - 0.5).abs() < 1e-10);
}
