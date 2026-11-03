use spatial_geometry::{Coordinate as C, fit_spline::FitSpline};

#[test]
fn spline_cut_points_drive_trim_and_extend_without_chord_substitution() {
    let s = FitSpline::interpolate(
        &[C::new(0., 0.), C::new(1., 1.), C::new(2., 0.)],
        None,
        None,
        false,
    )
    .unwrap();
    let a = C::new(-1., 1.);
    let b = C::new(3., 1.);
    let cuts = s.infinite_line_intersections(a, b, 1e-8).unwrap();
    assert_eq!(cuts.len(), 1);
    let result = spatial_geometry::trim_remove::trim_line_remove_at_intersections(
        a,
        b,
        C::new(0., 1.),
        cuts,
    )
    .unwrap();
    assert!(result.kept[0].0.distance_to(&C::new(1., 1.)) < 1e-6);
    let result = spatial_geometry::trim::extend_line_multi_at_intersections(
        C::new(-1., 1.),
        C::new(0., 1.),
        C::new(0., 1.),
        [C::new(1., 1.)],
    )
    .unwrap();
    assert_eq!(result.1, C::new(1., 1.));
}
