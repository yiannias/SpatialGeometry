use crate::Coordinate;
use crate::simplify::simplify_polyline;

fn c(x: f64, y: f64) -> Coordinate {
    Coordinate::new(x, y)
}

/// A small, repeatable wobble (no randomness in tests).
fn wobble(i: usize, amp: f64) -> f64 {
    amp * ((i as f64) * 1.7).sin()
}

/// A 10 x 10 square traced as a freehand loop starting mid-way along the
/// bottom edge, one point every 0.5, each off the true edge by up to 0.05.
fn noisy_square() -> Vec<Coordinate> {
    let mut pts = Vec::new();
    let mut i = 0;
    let mut push = |x: f64, y: f64, nx: f64, ny: f64| {
        let w = wobble(i, 0.05);
        pts.push(c(x + nx * w, y + ny * w));
        i += 1;
    };
    for k in 10..20 {
        push(k as f64 * 0.5, 0.0, 0.0, 1.0);
    }
    for k in 0..20 {
        push(10.0, k as f64 * 0.5, 1.0, 0.0);
    }
    for k in 0..20 {
        push(10.0 - k as f64 * 0.5, 10.0, 0.0, 1.0);
    }
    for k in 0..20 {
        push(0.0, 10.0 - k as f64 * 0.5, 1.0, 0.0);
    }
    for k in 0..10 {
        push(k as f64 * 0.5, 0.0, 0.0, 1.0);
    }
    pts
}

fn near(a: &Coordinate, b: &Coordinate, tol: f64) -> bool {
    a.distance_to(b) <= tol
}

fn is_corner(p: &Coordinate) -> bool {
    [c(0.0, 0.0), c(10.0, 0.0), c(10.0, 10.0), c(0.0, 10.0)]
        .iter()
        .any(|k| near(p, k, 0.1))
}

#[test]
fn a_straight_wobbly_run_collapses_to_its_ends() {
    let run: Vec<_> = (0..50)
        .map(|i| c(i as f64 * 0.2, wobble(i, 0.03)))
        .collect();
    let out = simplify_polyline(&run, 0.1, false);
    assert_eq!(out, vec![run[0], run[49]]);
}

#[test]
fn a_noisy_closed_square_keeps_only_its_four_corners() {
    let sq = noisy_square();
    let out = simplify_polyline(&sq, 0.2, true);
    assert_eq!(out.len(), 4, "{out:?}");
    assert!(out.iter().all(is_corner), "{out:?}");
    // Still in the input's order: around the square, not jumbled.
    for (a, b) in out.iter().zip(out.iter().cycle().skip(1)) {
        assert!((a.distance_to(b) - 10.0).abs() < 0.2, "{a:?} -> {b:?}");
    }
}

#[test]
fn a_closed_run_given_with_its_first_point_repeated_comes_back_closed_the_same_way() {
    let mut sq = noisy_square();
    sq.push(sq[0]);
    let out = simplify_polyline(&sq, 0.2, true);
    assert_eq!(out.len(), 5, "{out:?}");
    assert_eq!(out.first(), out.last());
    assert!(out.iter().all(is_corner), "{out:?}");
}

#[test]
fn the_same_square_open_keeps_its_two_ends_as_well_as_the_corners() {
    let sq = noisy_square();
    let out = simplify_polyline(&sq, 0.2, false);
    assert_eq!(out.len(), 6, "{out:?}");
    assert_eq!(out[0], sq[0]);
    assert_eq!(out[5], sq[sq.len() - 1]);
    assert!(out[1..5].iter().all(is_corner), "{out:?}");
}

#[test]
fn every_dropped_point_lies_within_the_tolerance_of_the_result() {
    let sq = noisy_square();
    for closed in [false, true] {
        let out = simplify_polyline(&sq, 0.2, closed);
        let mut segs: Vec<_> = out.windows(2).map(|w| (w[0], w[1])).collect();
        if closed {
            segs.push((out[out.len() - 1], out[0]));
        }
        for p in &sq {
            let d = segs
                .iter()
                .map(|(a, b)| crate::point_to_segment(p, a, b))
                .fold(f64::INFINITY, f64::min);
            assert!(d <= 0.2 + 1e-9, "closed {closed}: {p:?} is {d} away");
        }
    }
}

#[test]
fn zero_one_or_two_points_come_back_as_they_are() {
    for closed in [false, true] {
        assert!(simplify_polyline(&[], 1.0, closed).is_empty());
        assert_eq!(
            simplify_polyline(&[c(1.0, 2.0)], 1.0, closed),
            vec![c(1.0, 2.0)]
        );
        let two = [c(0.0, 0.0), c(0.01, 0.0)];
        assert_eq!(simplify_polyline(&two, 1.0, closed), two.to_vec());
    }
}

#[test]
fn a_closed_run_never_shrinks_below_a_triangle_unless_it_was_smaller() {
    // A thin sliver: every point is within the tolerance of the long edge.
    let sliver = [c(0.0, 0.0), c(5.0, 0.05), c(10.0, 0.0), c(5.0, -0.05)];
    let out = simplify_polyline(&sliver, 1.0, true);
    assert!(out.len() >= 3, "{out:?}");
}

#[test]
fn a_zero_or_unusable_tolerance_drops_only_exactly_collinear_points() {
    let run = [c(0.0, 0.0), c(1.0, 0.0), c(2.0, 0.0), c(2.0, 1.0)];
    for tol in [0.0, -1.0, f64::NAN] {
        assert_eq!(
            simplify_polyline(&run, tol, false),
            vec![c(0.0, 0.0), c(2.0, 0.0), c(2.0, 1.0)]
        );
    }
}

#[test]
fn a_very_long_stroke_does_not_overflow_the_stack() {
    let run: Vec<_> = (0..200_000)
        .map(|i| c(i as f64, ((i as f64) * 0.001).sin() * 1000.0))
        .collect();
    let out = simplify_polyline(&run, 0.5, false);
    assert!(out.len() > 2 && out.len() < run.len());
}
