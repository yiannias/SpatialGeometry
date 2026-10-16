use crate::Coordinate;
use crate::math::approx_eq;
use crate::trim::{Boundary, extend_line_multi};
use crate::trim_remove::*;

fn c(x: f64, y: f64) -> Coordinate {
    Coordinate::new(x, y)
}
fn vline(x: f64) -> Boundary {
    Boundary::Line(c(x, -5.0), c(x, 5.0))
}

#[test]
fn clicked_end_piece_is_removed() {
    let r = trim_line_remove(c(0.0, 0.0), c(10.0, 0.0), c(2.0, 0.0), &[vline(5.0)]).unwrap();
    assert_eq!(r.kept.len(), 1);
    assert!(approx_eq(r.kept[0].0.x(), 5.0, 1e-9));
    assert!(approx_eq(r.kept[0].1.x(), 10.0, 1e-9));
    assert!(approx_eq(r.removed.0.x(), 0.0, 1e-9));
    assert!(approx_eq(r.removed.1.x(), 5.0, 1e-9));
}

#[test]
fn clicked_middle_splits_in_two() {
    let r = trim_line_remove(
        c(0.0, 0.0),
        c(10.0, 0.0),
        c(5.0, 0.0),
        &[vline(3.0), vline(7.0)],
    )
    .unwrap();
    assert_eq!(r.kept.len(), 2);
    assert!(approx_eq(r.kept[0].1.x(), 3.0, 1e-9));
    assert!(approx_eq(r.kept[1].0.x(), 7.0, 1e-9));
}

#[test]
fn no_crossing_is_none() {
    assert!(trim_line_remove(c(0.0, 0.0), c(2.0, 0.0), c(1.0, 0.0), &[vline(5.0)]).is_none());
}

#[test]
fn arc_middle_removed() {
    let b = [
        Boundary::InfiniteLine(c(0.5, 0.0), c(0.5, 1.0)),
        Boundary::InfiniteLine(c(-0.5, 0.0), c(-0.5, 1.0)),
    ];
    let r = trim_arc_remove(
        c(0.0, 0.0),
        1.0,
        0.0,
        std::f64::consts::PI,
        true,
        c(0.0, 1.0),
        &b,
    )
    .unwrap();
    assert_eq!(r.kept.len(), 2);
    assert!(approx_eq(r.removed.0, 60f64.to_radians(), 1e-9));
    assert!(approx_eq(r.removed.1, 120f64.to_radians(), 1e-9));
}

#[test]
fn circle_needs_two_crossings() {
    let one = [Boundary::Line(c(0.0, 0.0), c(5.0, 0.0))];
    assert!(trim_circle_remove(c(0.0, 0.0), 1.0, c(0.0, 1.0), &one).is_none());
    let two = [Boundary::InfiniteLine(c(-5.0, 0.0), c(5.0, 0.0))];
    let r = trim_circle_remove(c(0.0, 0.0), 1.0, c(0.0, 1.0), &two).unwrap();
    // Top half removed (0 -> pi), bottom half kept (pi -> 0 ccw).
    assert!(approx_eq(r.removed.0, 0.0, 1e-9));
    assert!(approx_eq(r.removed.1, std::f64::consts::PI, 1e-9));
    assert!(approx_eq(r.kept[0].0, std::f64::consts::PI, 1e-9));
    let r = trim_circle_remove(c(0.0, 0.0), 1.0, c(0.0, -1.0), &two).unwrap();
    assert!(approx_eq(r.removed.0, std::f64::consts::PI, 1e-9));
}

#[test]
fn extend_stops_at_nearest_of_many() {
    let (_, e) = extend_line_multi(
        c(0.0, 0.0),
        c(2.0, 0.0),
        c(2.0, 0.0),
        &[vline(9.0), vline(5.0)],
    )
    .unwrap();
    assert!(approx_eq(e.x(), 5.0, 1e-9));
}
