use crate::Coordinate;
use crate::region::*;
use std::f64::consts::PI;

const TOL: f64 = 0.01;

fn line(a: Coordinate, b: Coordinate, source: usize) -> BoundaryCurve {
    BoundaryCurve {
        geometry: BoundaryGeometry::Line { a, b },
        source,
    }
}

fn assert_area_close(region: &Region, expected: f64) {
    let area = crate::polygon::area(&region.outer);
    assert!(
        (area - expected).abs() < expected.max(1.0) * 0.02,
        "area {area} not close to expected {expected}"
    );
}

// ---------------------------------------------------------------------
// Rectangle of 4 loose lines
// ---------------------------------------------------------------------

fn rectangle_lines(x0: f64, y0: f64, x1: f64, y1: f64, gap: f64) -> Vec<BoundaryCurve> {
    let p00 = Coordinate::new(x0, y0);
    let p10 = Coordinate::new(x1, y0);
    let p11 = Coordinate::new(x1, y1);
    let p01 = Coordinate::new(x0, y1);
    // Introduce a gap at the p00 corner: the left edge undershoots along
    // its own line (stops `gap` short of y0, still at x = x0), so the
    // open endpoint sits off of both neighboring segments' lines rather
    // than sliding along the bottom edge (which would just create a new,
    // still-touching T-junction instead of an isolated gap).
    let p00_short = Coordinate::new(x0, y0 + gap);
    vec![
        line(p00, p10, 0),
        line(p10, p11, 1),
        line(p11, p01, 2),
        line(p01, p00_short, 3),
    ]
}

fn square_loop(x0: f64, y0: f64, x1: f64, y1: f64, source: usize) -> BoundaryCurve {
    BoundaryCurve {
        geometry: BoundaryGeometry::Polyline {
            points: vec![
                Coordinate::new(x0, y0),
                Coordinate::new(x1, y0),
                Coordinate::new(x1, y1),
                Coordinate::new(x0, y1),
            ],
            bulges: Vec::new(),
            closed: true,
        },
        source,
    }
}

fn assert_clockwise(points: &[Coordinate]) {
    assert!(
        crate::polygon::signed_area(points) < 0.0,
        "hole must be clockwise"
    );
}

#[test]
fn rectangle_four_lines_closes_exactly() {
    let curves = rectangle_lines(0.0, 0.0, 10.0, 5.0, 0.0);
    let region = find_region_at_point(&curves, Coordinate::new(5.0, 2.5), TOL).unwrap();
    assert_area_close(&region, 50.0);
    assert_eq!(region.sources.len(), 4);
}

#[test]
fn rectangle_with_small_gap_still_closes() {
    // Gap well under tol (0.3 * tol) at one corner: fuzzy closure should
    // still treat this as closed.
    let curves = rectangle_lines(0.0, 0.0, 10.0, 5.0, 0.3 * TOL);
    let region = find_region_at_point(&curves, Coordinate::new(5.0, 2.5), TOL).unwrap();
    assert_area_close(&region, 50.0);
}

#[test]
fn rectangle_with_large_gap_reports_no_closed_region() {
    // Gap well over tol (2 * tol): should NOT be treated as closed, and
    // the error should carry a world-space gap location/size.
    let curves = rectangle_lines(0.0, 0.0, 10.0, 5.0, 2.0 * TOL);
    let err = find_region_at_point(&curves, Coordinate::new(5.0, 2.5), TOL).unwrap_err();
    match err {
        RegionError::NoClosedRegion { nearest_gap } => {
            let (_, size) = nearest_gap.expect("expected a reported gap");
            assert!(size > 0.5 * TOL, "gap size {size} looked too small");
        }
        other => panic!("expected NoClosedRegion, got {other:?}"),
    }
}

#[test]
fn point_pick_finds_inner_circle_island_but_pick_inside_circle_selects_it() {
    let mut curves = rectangle_lines(0.0, 0.0, 10.0, 10.0, 0.0);
    curves.push(BoundaryCurve {
        geometry: BoundaryGeometry::Circle {
            center: Coordinate::new(5.0, 5.0),
            radius: 1.0,
        },
        source: 4,
    });
    let between = find_region_at_point(&curves, Coordinate::new(2.0, 2.0), TOL).unwrap();
    assert_eq!(between.holes.len(), 1);
    assert!(between.sources.contains(&4));
    assert_clockwise(&between.holes[0]);

    let inside = find_region_at_point(&curves, Coordinate::new(5.0, 5.0), TOL).unwrap();
    assert!(inside.holes.is_empty());
    assert!(crate::polygon::area(&inside.outer) < 4.0);
}

#[test]
fn point_pick_finds_two_islands() {
    let mut curves = rectangle_lines(0.0, 0.0, 10.0, 10.0, 0.0);
    curves.push(square_loop(2.0, 2.0, 3.0, 3.0, 4));
    curves.push(square_loop(6.0, 6.0, 8.0, 8.0, 5));
    let region = find_region_at_point(&curves, Coordinate::new(1.0, 1.0), TOL).unwrap();
    assert_eq!(region.holes.len(), 2);
    assert!(region.sources.contains(&4) && region.sources.contains(&5));
    for hole in &region.holes {
        assert_clockwise(hole);
    }
}

#[test]
fn point_pick_only_reports_top_level_nested_island() {
    let mut curves = rectangle_lines(0.0, 0.0, 10.0, 10.0, 0.0);
    curves.push(square_loop(2.0, 2.0, 8.0, 8.0, 4));
    curves.push(BoundaryCurve {
        geometry: BoundaryGeometry::Circle {
            center: Coordinate::new(5.0, 5.0),
            radius: 1.0,
        },
        source: 5,
    });
    let region = find_region_at_point(&curves, Coordinate::new(1.0, 1.0), TOL).unwrap();
    assert_eq!(region.holes.len(), 1);
    assert!(region.sources.contains(&4));
    assert!(!region.sources.contains(&5));
}

#[test]
fn point_pick_does_not_report_island_touching_outer_boundary() {
    let mut curves = rectangle_lines(0.0, 0.0, 10.0, 10.0, 0.0);
    curves.push(square_loop(0.0, 3.0, 2.0, 5.0, 4));
    let region = find_region_at_point(&curves, Coordinate::new(7.0, 7.0), TOL).unwrap();
    assert!(region.holes.is_empty());
}

#[test]
fn point_pick_accepts_loose_inner_loop_with_sub_tolerance_gap() {
    let mut curves = rectangle_lines(0.0, 0.0, 10.0, 10.0, 0.0);
    curves.extend(rectangle_lines(2.0, 2.0, 4.0, 4.0, 0.3 * TOL));
    for curve in &mut curves[4..] {
        curve.source += 4;
    }
    let region = find_region_at_point(&curves, Coordinate::new(1.0, 1.0), TOL).unwrap();
    assert_eq!(region.holes.len(), 1);
    assert!(region.sources.contains(&7));
}

// ---------------------------------------------------------------------
// Tic-tac-toe grid: overshooting lines, 9 cells
// ---------------------------------------------------------------------

fn tic_tac_toe() -> Vec<BoundaryCurve> {
    // 3x3 grid of unit cells from (0,0) to (3,3); every line overshoots
    // past the outer edge by an amount well under tol so corners still
    // read as closed.
    let overshoot = 0.1 * TOL;
    let mut curves = Vec::new();
    let mut source = 0;
    // vertical lines at x = 0, 1, 2, 3
    for i in 0..=3 {
        let x = i as f64;
        curves.push(line(
            Coordinate::new(x, -overshoot),
            Coordinate::new(x, 3.0 + overshoot),
            source,
        ));
        source += 1;
    }
    // horizontal lines at y = 0, 1, 2, 3
    for i in 0..=3 {
        let y = i as f64;
        curves.push(line(
            Coordinate::new(-overshoot, y),
            Coordinate::new(3.0 + overshoot, y),
            source,
        ));
        source += 1;
    }
    curves
}

#[test]
fn tic_tac_toe_each_cell_picks_only_that_cell() {
    let curves = tic_tac_toe();
    for row in 0..3 {
        for col in 0..3 {
            let cx = col as f64 + 0.5;
            let cy = row as f64 + 0.5;
            let region = find_region_at_point(&curves, Coordinate::new(cx, cy), TOL)
                .unwrap_or_else(|e| panic!("cell ({col},{row}) failed: {e:?}"));
            assert_area_close(&region, 1.0);
        }
    }
}

// ---------------------------------------------------------------------
// Circle alone
// ---------------------------------------------------------------------

#[test]
fn circle_alone_point_mode() {
    let curves = vec![BoundaryCurve {
        geometry: BoundaryGeometry::Circle {
            center: Coordinate::new(0.0, 0.0),
            radius: 5.0,
        },
        source: 0,
    }];
    let region = find_region_at_point(&curves, Coordinate::new(0.0, 0.0), TOL).unwrap();
    assert_area_close(&region, PI * 25.0);
}

#[test]
fn circle_outside_point_errors() {
    let curves = vec![BoundaryCurve {
        geometry: BoundaryGeometry::Circle {
            center: Coordinate::new(0.0, 0.0),
            radius: 5.0,
        },
        source: 0,
    }];
    let err = find_region_at_point(&curves, Coordinate::new(100.0, 100.0), TOL).unwrap_err();
    assert!(matches!(err, RegionError::NoClosedRegion { .. }));
}

// ---------------------------------------------------------------------
// Two overlapping circles: lens vs crescent
// ---------------------------------------------------------------------

#[test]
fn two_overlapping_circles_lens_and_crescent() {
    let curves = vec![
        BoundaryCurve {
            geometry: BoundaryGeometry::Circle {
                center: Coordinate::new(-3.0, 0.0),
                radius: 5.0,
            },
            source: 0,
        },
        BoundaryCurve {
            geometry: BoundaryGeometry::Circle {
                center: Coordinate::new(3.0, 0.0),
                radius: 5.0,
            },
            source: 1,
        },
    ];
    // Lens: the overlap region, near the origin.
    let lens = find_region_at_point(&curves, Coordinate::new(0.0, 0.0), TOL).unwrap();
    assert_eq!(lens.sources.len(), 2);

    // Crescent: inside the left circle only, far from the overlap.
    let crescent = find_region_at_point(&curves, Coordinate::new(-7.0, 0.0), TOL).unwrap();
    assert_eq!(crescent.sources.len(), 2); // its boundary is part circle 0, part circle 1's arc... actually bounded by both

    assert!(crate::polygon::area(&lens.outer) < crate::polygon::area(&crescent.outer));
}

#[test]
fn overlapping_circles_cut_by_line_pick_the_smallest_face() {
    let curves = vec![
        BoundaryCurve {
            geometry: BoundaryGeometry::Circle {
                center: Coordinate::new(0.0, 0.0),
                radius: 10.0,
            },
            source: 0,
        },
        BoundaryCurve {
            geometry: BoundaryGeometry::Circle {
                center: Coordinate::new(11.0, 2.0),
                radius: 10.0,
            },
            source: 1,
        },
        line(Coordinate::new(-1.0, 13.2), Coordinate::new(23.0, -14.0), 2),
    ];
    let points = [
        Coordinate::new(-7.0, 0.0),
        Coordinate::new(2.6, 9.3),
        Coordinate::new(5.5, 7.0),
        Coordinate::new(5.5, 3.0),
        Coordinate::new(14.0, -7.0),
        Coordinate::new(18.0, 2.0),
    ];
    let regions: Vec<_> = points
        .iter()
        .map(|point| find_region_at_point(&curves, *point, 0.1).unwrap())
        .collect();
    for (point, region) in points.iter().zip(&regions) {
        assert!(
            crate::polygon::is_point_in_polygon(point, &region.outer),
            "selected region should contain {point:?}"
        );
    }
    let mut areas: Vec<_> = regions
        .iter()
        .map(|region| crate::polygon::area(&region.outer))
        .collect();
    areas.sort_by(f64::total_cmp);
    assert!(
        areas.windows(2).all(|pair| pair[1] - pair[0] > 1.0),
        "each pick should select a distinct smallest face, got {areas:?}"
    );
}

// ---------------------------------------------------------------------
// Arc + chord line: "D" shape
// ---------------------------------------------------------------------

#[test]
fn arc_plus_chord_forms_d_shape() {
    let center = Coordinate::new(0.0, 0.0);
    let radius = 5.0;
    let curves = vec![
        BoundaryCurve {
            geometry: BoundaryGeometry::Arc {
                center,
                radius,
                start_angle: -PI / 2.0,
                end_angle: PI / 2.0,
                is_ccw: true,
            },
            source: 0,
        },
        line(Coordinate::new(0.0, -5.0), Coordinate::new(0.0, 5.0), 1),
    ];
    let region = find_region_at_point(&curves, Coordinate::new(2.0, 0.0), TOL).unwrap();
    // Half a disc of radius 5.
    assert_area_close(&region, PI * 25.0 / 2.0);
    assert_eq!(region.sources.len(), 2);
}

// ---------------------------------------------------------------------
// Closed polyline with bulges (approximating a circle)
// ---------------------------------------------------------------------

#[test]
fn closed_polyline_with_bulges_point_mode() {
    // A square with all-bulging (1.0 => semicircle) sides bulging outward,
    // making a Reuleaux-ish blob; just check it resolves and reports a
    // sane area greater than the inscribed square.
    let points = vec![
        Coordinate::new(0.0, 0.0),
        Coordinate::new(4.0, 0.0),
        Coordinate::new(4.0, 4.0),
        Coordinate::new(0.0, 4.0),
    ];
    let bulges = vec![0.3, 0.3, 0.3, 0.3];
    let curves = vec![BoundaryCurve {
        geometry: BoundaryGeometry::Polyline {
            points,
            bulges,
            closed: true,
        },
        source: 0,
    }];
    let region = find_region_at_point(&curves, Coordinate::new(2.0, 2.0), TOL).unwrap();
    let area = crate::polygon::area(&region.outer);
    assert!(
        area > 16.0,
        "bulging sides should increase area past the plain square: {area}"
    );
}

// ---------------------------------------------------------------------
// Point outside everything
// ---------------------------------------------------------------------

#[test]
fn point_outside_everything_errors() {
    let curves = rectangle_lines(0.0, 0.0, 10.0, 5.0, 0.0);
    let err = find_region_at_point(&curves, Coordinate::new(500.0, 500.0), TOL).unwrap_err();
    assert!(matches!(err, RegionError::NoClosedRegion { .. }));
}

#[test]
fn empty_curve_list_errors() {
    let err = find_region_at_point(&[], Coordinate::new(0.0, 0.0), TOL).unwrap_err();
    assert_eq!(err, RegionError::Empty);
}

// ---------------------------------------------------------------------
// Selection mode
// ---------------------------------------------------------------------

#[test]
fn selection_chained_lines_forms_loop() {
    let curves = rectangle_lines(0.0, 0.0, 10.0, 5.0, 0.0);
    let region = find_region_from_selection(&curves, TOL).unwrap();
    assert_area_close(&region, 50.0);
}

#[test]
fn selection_single_closed_polyline_is_itself() {
    let points = vec![
        Coordinate::new(0.0, 0.0),
        Coordinate::new(4.0, 0.0),
        Coordinate::new(4.0, 4.0),
        Coordinate::new(0.0, 4.0),
    ];
    let curves = vec![BoundaryCurve {
        geometry: BoundaryGeometry::Polyline {
            points,
            bulges: Vec::new(),
            closed: true,
        },
        source: 7,
    }];
    let region = find_region_from_selection(&curves, TOL).unwrap();
    assert_area_close(&region, 16.0);
    assert_eq!(region.sources, vec![7]);
}

#[test]
fn selection_single_circle_is_itself() {
    let curves = vec![BoundaryCurve {
        geometry: BoundaryGeometry::Circle {
            center: Coordinate::new(0.0, 0.0),
            radius: 3.0,
        },
        source: 0,
    }];
    let region = find_region_from_selection(&curves, TOL).unwrap();
    assert_area_close(&region, PI * 9.0);
}

#[test]
fn selection_closed_inner_loop_becomes_hole() {
    let mut curves = rectangle_lines(0.0, 0.0, 10.0, 10.0, 0.0);
    curves.push(square_loop(3.0, 3.0, 7.0, 7.0, 4));
    let region = find_region_from_selection(&curves, TOL).unwrap();
    assert_eq!(region.holes.len(), 1);
    assert!(region.sources.contains(&4));
    assert_clockwise(&region.holes[0]);
}

#[test]
fn selection_unclosed_lists_the_gap() {
    // Three of the four rectangle sides only -- open on one side.
    let mut curves = rectangle_lines(0.0, 0.0, 10.0, 5.0, 0.0);
    curves.pop();
    let err = find_region_from_selection(&curves, TOL).unwrap_err();
    match err {
        RegionError::SelectionNotClosed { gaps } => {
            assert!(!gaps.is_empty(), "expected at least one reported gap");
        }
        other => panic!("expected SelectionNotClosed, got {other:?}"),
    }
}

#[test]
fn selection_spline_plus_line_closes() {
    // A flattened "spline" that's just an arc-like bulge of points from
    // (0,0) to (4,0), closed by a straight line back.
    let mut spline_points = Vec::new();
    for i in 0..=10 {
        let t = i as f64 / 10.0;
        let x = 4.0 * t;
        let y = (t * PI).sin() * 2.0;
        spline_points.push(Coordinate::new(x, y));
    }
    let curves = vec![
        BoundaryCurve {
            geometry: BoundaryGeometry::Spline {
                points: spline_points,
            },
            source: 0,
        },
        line(Coordinate::new(4.0, 0.0), Coordinate::new(0.0, 0.0), 1),
    ];
    let region = find_region_from_selection(&curves, TOL).unwrap();
    assert!(crate::polygon::area(&region.outer) > 0.0);
    assert_eq!(region.sources.len(), 2);
}

// ---------------------------------------------------------------------
// Performance (ignored by default -- run explicitly in release)
// ---------------------------------------------------------------------

#[test]
#[ignore]
fn point_pick_stays_interactive_on_10k_segments() {
    use std::time::Instant;
    // A fine grid of unit cells, each grid line broken into individual
    // unit-length `Line` curves (not a few long lines) so the curve count
    // -- and therefore the segment count the algorithm has to index --
    // actually reaches ~10k, matching what a large real drawing made of
    // many short wall/edge segments would hand in.
    let n: i64 = 71; // (n+1) grid lines each way, n unit segments per line => ~2*(n+1)*n ~= 10.3k curves
    let mut curves = Vec::new();
    let mut source = 0;
    for i in 0..=n {
        let x = i as f64;
        for j in 0..n {
            let y0 = j as f64;
            let y1 = (j + 1) as f64;
            curves.push(line(Coordinate::new(x, y0), Coordinate::new(x, y1), source));
            source += 1;
        }
    }
    for i in 0..=n {
        let y = i as f64;
        for j in 0..n {
            let x0 = j as f64;
            let x1 = (j + 1) as f64;
            curves.push(line(Coordinate::new(x0, y), Coordinate::new(x1, y), source));
            source += 1;
        }
    }
    let segment_count = curves.len();
    assert!(
        segment_count > 9000,
        "expected ~10k segments, got {segment_count}"
    );

    let point = Coordinate::new(n as f64 / 2.0 + 0.5, n as f64 / 2.0 + 0.5);
    let start = Instant::now();
    let region = find_region_at_point(&curves, point, TOL).unwrap();
    let elapsed = start.elapsed();
    assert_area_close(&region, 1.0);
    eprintln!(
        "point pick over {} segments took {:?}",
        segment_count, elapsed
    );
    assert!(
        elapsed.as_millis() < 200,
        "point pick took too long: {elapsed:?}"
    );
}
