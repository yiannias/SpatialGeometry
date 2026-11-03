use spatial_geometry::{
    Coordinate as C,
    fit_spline::{FitError, FitSpline},
};
fn p(x: f64, y: f64) -> C {
    C::new(x, y)
}
fn normal(v: C) -> C {
    let v = v.norm();
    p(-v.y(), v.x())
}

#[test]
fn approximate_spline_offsets_are_fit_curves_with_measured_deviation_on_both_sides() {
    for points in [
        vec![p(0., 0.), p(10., 12.), p(25., -5.), p(40., 0.)],
        vec![p(0., 0.), p(20., 0.)],
        vec![p(0., 0.), p(5., 3.), p(30., 5.)],
    ] {
        let source = FitSpline::interpolate(&points, None, None, false).unwrap();
        for distance in [-0.2, 0., 0.2] {
            let result = source.offset(distance, 0.01, false, None, None).unwrap();
            for i in 0..=3000 {
                let t = i as f64 / 3000.;
                let truth = source.point_at(t) + normal(source.derivative(t)) * distance;
                let nearest = result.curve.nearest(truth, 0.0001).unwrap();
                assert!(truth.distance_to(&nearest) <= 0.0101);
            }
        }
    }
}

#[test]
fn offset_periodic_loop_remains_closed_and_cusp_is_refused() {
    let source = FitSpline::interpolate(
        &[p(0., 0.), p(10., 0.), p(10., 10.), p(0., 10.)],
        None,
        None,
        true,
    )
    .unwrap();
    let offset = source.offset(0.2, 0.01, true, None, None).unwrap();
    assert!(
        offset
            .curve
            .point_at(0.)
            .distance_to(&offset.curve.point_at(1.))
            < 1e-8
    );
    assert!(matches!(
        source.offset(100., 0.01, true, None, None),
        Err(FitError::OffsetTopology)
    ));
}
