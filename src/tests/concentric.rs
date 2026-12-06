use std::f64::consts::{FRAC_PI_2, PI, TAU};

use crate::Coordinate;
use crate::concentric::{ArcGroup, concentric_arc_groups};
use crate::segment::ArcSeg;

fn arc(cx: f64, cy: f64, r: f64, start_deg: f64, sweep_deg: f64) -> ArcSeg {
    ArcSeg {
        center: Coordinate::new(cx, cy),
        radius: r,
        start_angle: start_deg.to_radians(),
        sweep: sweep_deg.to_radians(),
    }
}

fn unit(start_deg: f64, sweep_deg: f64) -> ArcSeg {
    arc(0.0, 0.0, 10.0, start_deg, sweep_deg)
}

/// The group's span in whole degrees, start in [0, 360).
fn span(g: &ArcGroup) -> (f64, f64) {
    let round = |a: f64| (a.to_degrees() * 1e6).round() / 1e6;
    (round(g.start_angle), round(g.sweep))
}

#[test]
fn overlapping_arcs_on_one_circle_group_into_their_union() {
    let g = concentric_arc_groups(&[unit(0.0, 60.0), unit(40.0, 50.0)], 1e-6);
    assert_eq!(g.len(), 1);
    assert_eq!(g[0].members, vec![0, 1]);
    assert_eq!(span(&g[0]), (0.0, 90.0));
    assert!(!g[0].full_circle);
    assert_eq!(g[0].center, Coordinate::new(0.0, 0.0));
    assert_eq!(g[0].radius, 10.0);
}

#[test]
fn end_to_end_arcs_group() {
    let g = concentric_arc_groups(&[unit(0.0, 90.0), unit(90.0, 45.0)], 1e-6);
    assert_eq!(span(&g[0]), (0.0, 135.0));
}

#[test]
fn a_clockwise_arc_groups_with_a_counter_clockwise_one_and_the_union_runs_counter_clockwise() {
    // 120 down to 60 clockwise is the 60..120 span.
    let g = concentric_arc_groups(&[unit(0.0, 60.0), unit(120.0, -60.0)], 1e-6);
    assert_eq!(g[0].members, vec![0, 1]);
    assert_eq!(span(&g[0]), (0.0, 120.0));
}

#[test]
fn spans_that_wrap_past_zero_group_and_report_a_start_before_zero_as_its_angle_in_0_to_360() {
    let g = concentric_arc_groups(&[unit(330.0, 40.0), unit(10.0, 30.0)], 1e-6);
    assert_eq!(g[0].members, vec![0, 1]);
    assert_eq!(span(&g[0]), (330.0, 70.0));
    // Given as negative angles too.
    let g = concentric_arc_groups(&[unit(-30.0, 40.0), unit(370.0, 30.0)], 1e-6);
    assert_eq!(span(&g[0]), (330.0, 70.0));
}

#[test]
fn a_wrapping_arc_that_covers_a_gap_between_two_others_bridges_it() {
    // 10..20 and 40..50 are apart, but 300..420 (to 60) covers both.
    let g = concentric_arc_groups(
        &[unit(10.0, 10.0), unit(40.0, 10.0), unit(300.0, 120.0)],
        1e-6,
    );
    assert_eq!(g[0].members, vec![0, 1, 2]);
    assert_eq!(span(&g[0]), (300.0, 120.0));
}

#[test]
fn a_chain_of_three_given_out_of_order_is_one_group_and_another_circle_stays_out() {
    let arcs = [
        unit(100.0, 50.0),
        arc(0.0, 0.0, 12.0, 0.0, 90.0), // another radius
        unit(0.0, 50.0),
        unit(50.0, 50.0),
    ];
    let g = concentric_arc_groups(&arcs, 1e-6);
    assert_eq!(g.len(), 1);
    assert_eq!(g[0].members, vec![0, 2, 3]);
    assert_eq!(span(&g[0]), (0.0, 150.0));
}

#[test]
fn a_gap_up_to_the_tolerance_along_the_arc_groups_and_a_wider_one_does_not() {
    // Radius 10: a gap of length 0.5 along the arc is 0.05 rad.
    let tol = 0.5;
    let with_gap = |len: f64| {
        let gap_deg = (len / 10.0).to_degrees();
        [unit(0.0, 90.0), unit(90.0 + gap_deg, 45.0)]
    };
    assert_eq!(
        concentric_arc_groups(&with_gap(0.49), tol).len(),
        1,
        "below"
    );
    assert_eq!(
        concentric_arc_groups(&with_gap(0.5 - 1e-9), tol).len(),
        1,
        "at"
    );
    assert!(
        concentric_arc_groups(&with_gap(0.51), tol).is_empty(),
        "above"
    );
}

#[test]
fn centres_or_radii_further_apart_than_the_tolerance_stay_apart() {
    let shifted = [unit(0.0, 90.0), arc(0.2, 0.0, 10.0, 45.0, 90.0)];
    assert!(concentric_arc_groups(&shifted, 0.1).is_empty());
    assert_eq!(concentric_arc_groups(&shifted, 0.25).len(), 1);
    let bigger = [unit(0.0, 90.0), arc(0.0, 0.0, 10.2, 45.0, 90.0)];
    assert!(concentric_arc_groups(&bigger, 0.1).is_empty());
    assert_eq!(concentric_arc_groups(&bigger, 0.25).len(), 1);
}

#[test]
fn arcs_that_cover_the_whole_circle_are_a_full_circle() {
    let g = concentric_arc_groups(&[unit(0.0, 180.0), unit(180.0, 180.0)], 1e-6);
    assert!(g[0].full_circle);
    assert_eq!(g[0].sweep, TAU);
    // Three overlapping thirds, one clockwise, wrapping past zero.
    let g = concentric_arc_groups(
        &[unit(350.0, 130.0), unit(100.0, 130.0), unit(350.0, -130.0)],
        1e-6,
    );
    assert_eq!(g[0].members, vec![0, 1, 2]);
    assert!(g[0].full_circle);
    // A gap within the tolerance closes the ring too.
    let g = concentric_arc_groups(&[unit(0.0, 180.0), unit(180.0, 179.999)], 0.01);
    assert!(g[0].full_circle);
    // A wider one leaves a span.
    let g = concentric_arc_groups(&[unit(0.0, 180.0), unit(180.0, 170.0)], 0.01);
    assert!(!g[0].full_circle);
    assert_eq!(span(&g[0]), (0.0, 350.0));
}

#[test]
fn zero_tolerance_groups_only_exact_overlaps_and_touches() {
    let arcs = [
        ArcSeg {
            start_angle: 0.0,
            sweep: FRAC_PI_2,
            ..arc(0.0, 0.0, 10.0, 0.0, 0.0)
        },
        ArcSeg {
            start_angle: FRAC_PI_2,
            sweep: FRAC_PI_2,
            ..arc(0.0, 0.0, 10.0, 0.0, 0.0)
        },
        ArcSeg {
            start_angle: PI + 1e-6,
            sweep: 0.5,
            ..arc(0.0, 0.0, 10.0, 0.0, 0.0)
        },
        arc(0.0, 0.0, 10.0 + 1e-9, 0.0, 45.0),
    ];
    let g = concentric_arc_groups(&arcs, 0.0);
    assert_eq!(g.len(), 1);
    assert_eq!(g[0].members, vec![0, 1]);
    assert_eq!(span(&g[0]), (0.0, 180.0));
}

#[test]
fn an_arc_inside_another_groups_and_the_union_is_the_outer_one() {
    let g = concentric_arc_groups(&[unit(10.0, 100.0), unit(30.0, 20.0)], 1e-6);
    assert_eq!(span(&g[0]), (10.0, 100.0));
}

#[test]
fn no_arcs_one_arc_or_a_zero_radius_give_no_groups() {
    assert!(concentric_arc_groups(&[], 1.0).is_empty());
    assert!(concentric_arc_groups(&[unit(0.0, 90.0)], 1.0).is_empty());
    let dots = [arc(0.0, 0.0, 0.0, 0.0, 90.0), arc(0.0, 0.0, 0.0, 0.0, 90.0)];
    assert!(concentric_arc_groups(&dots, 1.0).is_empty());
}
