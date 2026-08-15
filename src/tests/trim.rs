use crate::Coordinate;
use crate::math::approx_eq;
use crate::trim::{Boundary, extend_line, trim_line};

#[test]
fn trim_against_line_boundary() {
    // Target: horizontal line from (0,0) to (10,0), crossed at x=5 by a
    // vertical boundary line from (5,-5) to (5,5). Picking near the left
    // half keeps [0,5].
    let start = Coordinate::new(0.0, 0.0);
    let end = Coordinate::new(10.0, 0.0);
    let boundary = Boundary::Line(Coordinate::new(5.0, -5.0), Coordinate::new(5.0, 5.0));
    let pick = Coordinate::new(2.0, 0.0);

    let (new_start, new_end) = trim_line(start, end, pick, &boundary).expect("trim should succeed");
    assert!(approx_eq(new_start.x(), 0.0, 1e-9));
    assert!(approx_eq(new_end.x(), 5.0, 1e-9));
}

#[test]
fn trim_pick_disambiguation_keeps_correct_side() {
    let start = Coordinate::new(0.0, 0.0);
    let end = Coordinate::new(10.0, 0.0);
    let boundary = Boundary::Line(Coordinate::new(5.0, -5.0), Coordinate::new(5.0, 5.0));
    // Picking near the right half should keep [5,10] instead.
    let pick = Coordinate::new(8.0, 0.0);

    let (new_start, new_end) = trim_line(start, end, pick, &boundary).expect("trim should succeed");
    assert!(approx_eq(new_start.x(), 5.0, 1e-9));
    assert!(approx_eq(new_end.x(), 10.0, 1e-9));
}

#[test]
fn trim_against_infinite_line_boundary() {
    let start = Coordinate::new(0.0, 0.0);
    let end = Coordinate::new(10.0, 0.0);
    // An "infinite" boundary line only defined between (5,-1)-(5,1) but
    // treated as unbounded -- still cuts at x=5 even though the target
    // crosses it far outside the boundary's own short segment.
    let boundary = Boundary::InfiniteLine(Coordinate::new(5.0, -1.0), Coordinate::new(5.0, 1.0));
    let pick = Coordinate::new(2.0, 0.0);

    let (new_start, new_end) = trim_line(start, end, pick, &boundary).expect("trim should succeed");
    assert!(approx_eq(new_start.x(), 0.0, 1e-9));
    assert!(approx_eq(new_end.x(), 5.0, 1e-9));
}

#[test]
fn trim_against_circle_boundary() {
    // Target passes straight through a circle of radius 3 centered at
    // origin; picking the middle of the line trims it down to the chord
    // inside the circle... actually here we pick outside so it trims to
    // the segment beyond the circle on the pick side.
    let start = Coordinate::new(-10.0, 0.0);
    let end = Coordinate::new(10.0, 0.0);
    let boundary = Boundary::Circle(Coordinate::new(0.0, 0.0), 3.0);
    let pick = Coordinate::new(-8.0, 0.0);

    let (new_start, new_end) = trim_line(start, end, pick, &boundary).expect("trim should succeed");
    assert!(approx_eq(new_start.x(), -10.0, 1e-9));
    assert!(approx_eq(new_end.x(), -3.0, 1e-9));
}

#[test]
fn trim_against_arc_boundary_respects_angle_range() {
    // The full circle x^2+y^2=25 crosses the horizontal line y=2 twice, at
    // x = +-sqrt(21). But the boundary here is only the quarter-arc
    // spanning 0..90 degrees (the positive-X/positive-Y quadrant), so only
    // the crossing at x = +sqrt(21) is a valid boundary hit -- the one at
    // x = -sqrt(21) sits at ~156 degrees, outside the arc's swept range,
    // and must be ignored. Picking near the left end should therefore trim
    // only against the right-hand crossing, not the (filtered-out) left one.
    let start = Coordinate::new(-10.0, 2.0);
    let end = Coordinate::new(10.0, 2.0);
    let boundary = Boundary::Arc(
        Coordinate::new(0.0, 0.0),
        5.0,
        0.0,
        std::f64::consts::FRAC_PI_2,
        true,
    );
    let pick = Coordinate::new(-5.0, 2.0);

    let (new_start, new_end) = trim_line(start, end, pick, &boundary).expect("trim should succeed");
    assert!(approx_eq(new_start.x(), -10.0, 1e-9));
    let expected_x = (5.0_f64 * 5.0 - 2.0 * 2.0).sqrt();
    assert!(approx_eq(new_end.x(), expected_x, 1e-6));
}

#[test]
fn trim_with_no_intersection_returns_none() {
    let start = Coordinate::new(0.0, 0.0);
    let end = Coordinate::new(10.0, 0.0);
    let boundary = Boundary::Line(Coordinate::new(50.0, -5.0), Coordinate::new(50.0, 5.0));
    let pick = Coordinate::new(5.0, 0.0);
    assert!(trim_line(start, end, pick, &boundary).is_none());
}

#[test]
fn extend_line_reaches_boundary() {
    let start = Coordinate::new(0.0, 0.0);
    let end = Coordinate::new(5.0, 0.0);
    let boundary = Boundary::Line(Coordinate::new(10.0, -5.0), Coordinate::new(10.0, 5.0));
    // Pick nearer `end`, so the `end` side extends out to x=10.
    let pick = Coordinate::new(5.0, 0.0);

    let (new_start, new_end) =
        extend_line(start, end, pick, &boundary).expect("extend should succeed");
    assert!(approx_eq(new_start.x(), 0.0, 1e-9));
    assert!(approx_eq(new_end.x(), 10.0, 1e-9));
}

#[test]
fn extend_line_with_no_intersection_returns_none() {
    let start = Coordinate::new(0.0, 0.0);
    let end = Coordinate::new(5.0, 0.0);
    // Boundary is parallel to the target -- extending never reaches it.
    let boundary = Boundary::Line(Coordinate::new(-5.0, 5.0), Coordinate::new(15.0, 5.0));
    let pick = Coordinate::new(5.0, 0.0);
    assert!(extend_line(start, end, pick, &boundary).is_none());
}

#[test]
fn extend_line_picks_correct_endpoint() {
    let start = Coordinate::new(0.0, 0.0);
    let end = Coordinate::new(5.0, 0.0);
    let boundary = Boundary::Line(Coordinate::new(-10.0, -5.0), Coordinate::new(-10.0, 5.0));
    // Pick nearer `start`, so the `start` side extends out to x=-10.
    let pick = Coordinate::new(0.0, 0.0);

    let (new_start, new_end) =
        extend_line(start, end, pick, &boundary).expect("extend should succeed");
    assert!(approx_eq(new_start.x(), -10.0, 1e-9));
    assert!(approx_eq(new_end.x(), 5.0, 1e-9));
}
