use spatial_geometry::{
    Coordinate as C,
    fit_spline::{FitSpline, SplineSegment, polyline_curve_segments},
};

fn p(x: f64, y: f64) -> C {
    C::new(x, y)
}
fn near(a: C, b: C) {
    assert!(a.distance_to(&b) < 1e-8, "{a:?} != {b:?}");
}

#[test]
fn natural_fit_interpolates_and_has_hand_computed_midpoint() {
    let s = FitSpline::interpolate(&[p(0., 0.), p(1., 1.), p(2., 0.)], None, None, false).unwrap();
    near(s.spans()[0].at(0.), p(0., 0.));
    near(s.spans()[0].at(1.), p(1., 1.));
    near(s.spans()[1].at(1.), p(2., 0.));
    near(s.spans()[0].at(0.5), p(0.5, 0.6875));
}

#[test]
fn clamped_fit_honours_both_tangent_directions_and_reverses() {
    let pts = [p(0., 0.), p(1., 2.), p(4., 1.), p(5., 0.)];
    let s = FitSpline::interpolate(&pts, Some(p(1., 0.)), Some(p(0., -1.)), false).unwrap();
    near(s.derivative(0.).norm(), p(1., 0.));
    near(s.derivative(1.).norm(), p(0., -1.));
    let reverse = s.reversed();
    for i in 0..101 {
        let t = i as f64 / 100.;
        near(s.point_at(t), reverse.point_at(1. - t));
    }
}

#[test]
fn periodic_fit_is_smooth_at_seam_and_through_all_points() {
    let pts = [p(0., 0.), p(2., 0.), p(2., 2.), p(0., 2.)];
    let s = FitSpline::interpolate(&pts, None, None, true).unwrap();
    near(s.point_at(0.), s.point_at(1.));
    near(s.derivative(0.), s.derivative(1.));
    for (span, q) in s.spans().iter().zip(pts) {
        near(span.at(0.), q);
    }
}

#[test]
fn adaptive_tessellation_bounds_inflected_curve_error() {
    let s = FitSpline::interpolate(
        &[p(0., 0.), p(1., 8.), p(2., -8.), p(3., 0.)],
        None,
        None,
        false,
    )
    .unwrap();
    let tess = s.tessellate(0.001).unwrap();
    for i in 0..2001 {
        let q = s.point_at(i as f64 / 2000.);
        let distance = tess
            .windows(2)
            .map(|ab| {
                spatial_geometry::segment::PolySeg::Line { a: ab[0], b: ab[1] }
                    .nearest(q)
                    .distance_to(&q)
            })
            .fold(f64::INFINITY, f64::min);
        assert!(distance <= 0.00100001, "{distance}");
    }
    assert!(s.tessellate(0.).is_err());
    assert!(s.tessellate(f64::NAN).is_err());
}

#[test]
fn invalid_inputs_are_rejected_and_two_points_are_a_line() {
    for pts in [
        vec![],
        vec![p(0., 0.)],
        vec![p(0., 0.), p(0., 0.)],
        vec![p(0., 0.), p(f64::NAN, 0.)],
    ] {
        assert!(FitSpline::interpolate(&pts, None, None, false).is_err());
    }
    let s = FitSpline::interpolate(&[p(0., 0.), p(10., 0.)], None, None, false).unwrap();
    near(s.point_at(0.4), p(4., 0.));
    assert!((s.length(1e-7).unwrap() - 10.).abs() < 1e-7);
}

#[test]
fn mixed_polyline_constrains_spline_to_line_and_arc() {
    let vertices = [p(-2., 0.), p(0., 0.), p(4., 2.), p(6., 2.)];
    let splines = vec![
        None,
        Some(SplineSegment {
            fit_points: vec![p(1., 2.), p(3., 3.)],
        }),
        None,
        None,
    ];
    let segments = polyline_curve_segments(&vertices, &[0., 0., 0.5, 0.], &splines, false).unwrap();
    near(
        segments[1].derivative(0.).norm(),
        segments[0].derivative(1.).norm(),
    );
    near(
        segments[1].derivative(1.).norm(),
        segments[2].derivative(0.).norm(),
    );
}

#[test]
fn adjacent_spline_records_share_derivative_and_closed_runs_wrap() {
    let vertices = [p(0., 0.), p(2., 1.), p(4., 0.)];
    let splines = vec![
        Some(SplineSegment {
            fit_points: vec![p(1., 2.)],
        }),
        Some(SplineSegment {
            fit_points: vec![p(3., 2.)],
        }),
        None,
    ];
    let segments = polyline_curve_segments(&vertices, &[], &splines, false).unwrap();
    near(
        segments[0].derivative(1.).norm(),
        segments[1].derivative(0.).norm(),
    );
    let closed = polyline_curve_segments(
        &vertices,
        &[],
        &[
            Some(SplineSegment { fit_points: vec![] }),
            Some(SplineSegment { fit_points: vec![] }),
            Some(SplineSegment { fit_points: vec![] }),
        ],
        true,
    )
    .unwrap();
    near(
        closed[2].derivative(1.).norm(),
        closed[0].derivative(0.).norm(),
    );
}

#[test]
fn true_nearest_bounds_midpoint_area_and_tangent_intersection() {
    let s = FitSpline::interpolate(&[p(0., 0.), p(1., 1.), p(2., 0.)], None, None, false).unwrap();
    let (lo, hi) = s.bounds();
    near(lo, p(0., 0.));
    near(hi, p(2., 1.));
    let nearest = s.nearest(p(1., 4.), 1e-8).unwrap();
    assert!(nearest.distance_to(&p(1., 4.)) <= 3. + 1e-8);
    assert!(nearest.distance_to(&p(1., 1.)) < 1e-6);
    assert!(s.midpoint(1e-7).unwrap().distance_to(&p(1., 1.)) <= 1e-7);
    let hits = s.line_intersections(p(-1., 1.), p(3., 1.), 1e-9).unwrap();
    assert_eq!(hits.len(), 1);
    near(hits[0], p(1., 1.));
    assert!((s.signed_area() + 1.25).abs() < 1e-9);
}

#[test]
fn fit_bspline_representation_preserves_span_endpoints() {
    let s = FitSpline::interpolate(
        &[p(0., 0.), p(2., 4.), p(8., -1.), p(9., 0.)],
        None,
        None,
        false,
    )
    .unwrap();
    let (controls, knots) = s.bspline_data();
    assert_eq!(controls.len() + 4, knots.len());
    near(controls[0], p(0., 0.));
    near(*controls.last().unwrap(), p(9., 0.));
    let evaluated = spatial_geometry::sample_bspline(&controls, 3, &knots, false);
    for q in evaluated {
        assert!(s.nearest(q, 1e-7).unwrap().distance_to(&q) < 1e-6);
    }
}

#[test]
fn analytic_circle_tangent_and_perpendicular_queries_find_grazing_points() {
    let s = FitSpline::interpolate(&[p(0., 0.), p(1., 1.), p(2., 0.)], None, None, false).unwrap();
    let peak = p(1., 1.);
    assert!(
        s.perpendicular_points(p(1., 3.), 1e-8)
            .unwrap()
            .iter()
            .any(|q| q.distance_to(&peak) < 1e-6)
    );
    assert!(
        s.tangent_points(p(2., 1.), 1e-8)
            .unwrap()
            .iter()
            .any(|q| q.distance_to(&peak) < 1e-6)
    );
    assert!(
        s.circle_intersections(p(1., 2.), 1., 1e-8)
            .unwrap()
            .iter()
            .any(|q| q.distance_to(&peak) < 1e-6)
    );
}

#[test]
fn degenerate_closed_spline_topologies_return_errors_without_panicking() {
    assert!(
        FitSpline::interpolate(
            &[p(0., 0.), p(1., 0.), p(0., 0.), p(1., 0.)],
            None,
            None,
            true
        )
        .is_err()
    );
    assert!(
        polyline_curve_segments(&[p(0., 0.)], &[], &[Some(SplineSegment::default())], true)
            .is_err()
    );
}

#[test]
fn spline_pair_intersections_are_bounded_and_coincident_curves_do_not_explode() {
    let a = FitSpline::interpolate(&[p(0., 0.), p(1., 1.), p(2., 0.)], None, None, false).unwrap();
    let b = FitSpline::interpolate(&[p(0., 1.), p(1., 0.), p(2., 1.)], None, None, false).unwrap();
    let hits = a.intersections(&b, 1e-6).unwrap();
    assert_eq!(hits.len(), 2);
    for hit in hits {
        assert!(a.nearest(hit, 1e-7).unwrap().distance_to(&hit) < 2e-6);
        assert!(b.nearest(hit, 1e-7).unwrap().distance_to(&hit) < 2e-6);
    }
    assert_eq!(a.intersections(&a, 1e-6).unwrap().len(), 2);
    let tangent = FitSpline::interpolate(&[p(-1., 1.), p(3., 1.)], None, None, false).unwrap();
    let hits = a.intersections(&tangent, 1e-6).unwrap();
    assert_eq!(hits.len(), 1);
    assert!(hits[0].distance_to(&p(1., 1.)) < 2e-6);
}
