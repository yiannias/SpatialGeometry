use crate::Coordinate;
use crate::collinear::{CollinearGroup, collinear_groups};

fn c(x: f64, y: f64) -> Coordinate {
    Coordinate::new(x, y)
}

fn seg(x0: f64, y0: f64, x1: f64, y1: f64) -> (Coordinate, Coordinate) {
    (c(x0, y0), c(x1, y1))
}

fn group(members: &[usize], start: Coordinate, end: Coordinate) -> CollinearGroup {
    CollinearGroup {
        members: members.to_vec(),
        start,
        end,
    }
}

#[test]
fn overlapping_segments_on_one_line_group_into_their_union() {
    let segs = [seg(0.0, 0.0, 6.0, 0.0), seg(4.0, 0.0, 10.0, 0.0)];
    assert_eq!(
        collinear_groups(&segs, 1e-6),
        vec![group(&[0, 1], c(0.0, 0.0), c(10.0, 0.0))]
    );
}

#[test]
fn end_to_end_segments_group() {
    let segs = [seg(0.0, 0.0, 5.0, 5.0), seg(5.0, 5.0, 8.0, 8.0)];
    assert_eq!(
        collinear_groups(&segs, 1e-6),
        vec![group(&[0, 1], c(0.0, 0.0), c(8.0, 8.0))]
    );
}

#[test]
fn a_reversed_segment_still_groups_and_the_union_runs_the_longest_members_way() {
    // The longer member runs right to left, so the union does too.
    let segs = [seg(10.0, 0.0, 2.0, 0.0), seg(0.0, 0.0, 3.0, 0.0)];
    assert_eq!(
        collinear_groups(&segs, 1e-6),
        vec![group(&[0, 1], c(10.0, 0.0), c(0.0, 0.0))]
    );
}

#[test]
fn a_chain_of_three_given_out_of_order_is_one_group() {
    let segs = [
        seg(20.0, 0.0, 30.0, 0.0),
        seg(0.0, 5.0, 9.0, 5.0), // another line: left alone
        seg(0.0, 0.0, 10.0, 0.0),
        seg(10.0, 0.0, 20.0, 0.0),
    ];
    assert_eq!(
        collinear_groups(&segs, 1e-6),
        vec![group(&[0, 2, 3], c(0.0, 0.0), c(30.0, 0.0))]
    );
}

#[test]
fn a_gap_up_to_the_tolerance_groups_and_a_wider_one_does_not() {
    let tol = 0.5;
    let with_gap = |gap: f64| [seg(0.0, 0.0, 4.0, 0.0), seg(4.0 + gap, 0.0, 9.0, 0.0)];
    assert_eq!(collinear_groups(&with_gap(0.49), tol).len(), 1, "below");
    assert_eq!(
        collinear_groups(&with_gap(0.5), tol),
        vec![group(&[0, 1], c(0.0, 0.0), c(9.0, 0.0))],
        "at"
    );
    assert!(collinear_groups(&with_gap(0.51), tol).is_empty(), "above");
}

#[test]
fn parallel_segments_offset_by_more_than_the_tolerance_stay_apart() {
    let segs = [seg(0.0, 0.0, 10.0, 0.0), seg(2.0, 0.2, 8.0, 0.2)];
    assert!(collinear_groups(&segs, 0.1).is_empty());
    // Within the tolerance they are one line.
    assert_eq!(collinear_groups(&segs, 0.25).len(), 1);
}

#[test]
fn crossing_or_angled_segments_stay_apart() {
    let segs = [
        seg(0.0, 0.0, 10.0, 0.0),
        seg(5.0, -5.0, 5.0, 5.0),
        seg(0.0, 0.0, 10.0, 1.0),
    ];
    assert!(collinear_groups(&segs, 0.01).is_empty());
}

#[test]
fn zero_tolerance_groups_only_exact_overlaps_and_touches() {
    let segs = [
        seg(0.0, 0.0, 4.0, 0.0),
        seg(4.0, 0.0, 6.0, 0.0),
        seg(6.000001, 0.0, 8.0, 0.0),
        seg(0.0, 1e-9, 2.0, 1e-9),
    ];
    assert_eq!(
        collinear_groups(&segs, 0.0),
        vec![group(&[0, 1], c(0.0, 0.0), c(6.0, 0.0))]
    );
}

#[test]
fn a_segment_inside_another_groups_and_the_union_is_the_outer_one() {
    let segs = [seg(0.0, 0.0, 10.0, 0.0), seg(3.0, 0.0, 6.0, 0.0)];
    assert_eq!(
        collinear_groups(&segs, 1e-6),
        vec![group(&[0, 1], c(0.0, 0.0), c(10.0, 0.0))]
    );
}

#[test]
fn a_zero_length_segment_on_another_joins_it_and_two_coincident_points_group() {
    let segs = [seg(0.0, 0.0, 10.0, 0.0), seg(4.0, 0.0, 4.0, 0.0)];
    assert_eq!(
        collinear_groups(&segs, 1e-6),
        vec![group(&[0, 1], c(0.0, 0.0), c(10.0, 0.0))]
    );
    let points = [seg(1.0, 1.0, 1.0, 1.0), seg(1.0, 1.0, 1.0, 1.0)];
    assert_eq!(
        collinear_groups(&points, 0.0),
        vec![group(&[0, 1], c(1.0, 1.0), c(1.0, 1.0))]
    );
}

#[test]
fn no_segments_or_one_segment_give_no_groups() {
    assert!(collinear_groups(&[], 1.0).is_empty());
    assert!(collinear_groups(&[seg(0.0, 0.0, 1.0, 0.0)], 1.0).is_empty());
}
