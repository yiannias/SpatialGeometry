//! Drift guard for the geometry that SpatialHatchKit mirrors
//! (`spatial_hatch_kit::model::geom`). The kit cannot depend on this crate, so
//! it carries copies; these tests run fixed inputs through both and demand
//! bit-identical outputs (same count, same order). Change both or neither.

use sdb_geometry as sg;
use spatial_hatch_kit::model::Coordinate as KitCoord;
use spatial_hatch_kit::model::geom as kit;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

fn sc(x: f64, y: f64) -> sg::Coordinate {
    sg::Coordinate::new(x, y)
}

fn kc(c: sg::Coordinate) -> KitCoord {
    c.into()
}

fn assert_same_points(name: &str, a: &[sg::Coordinate], b: &[KitCoord]) {
    assert_eq!(a.len(), b.len(), "{name}: result count");
    for (i, (p, q)) in a.iter().zip(b).enumerate() {
        assert_eq!(p.x().to_bits(), q.x().to_bits(), "{name}[{i}].x");
        assert_eq!(p.y().to_bits(), q.y().to_bits(), "{name}[{i}].y");
    }
}

fn assert_same_f64(name: &str, a: f64, b: f64) {
    assert_eq!(a.to_bits(), b.to_bits(), "{name}: {a} vs {b}");
}

#[test]
fn kit_parity_angular_distance() {
    let cases = [
        (0.0, 0.0),
        (0.1, TAU - 0.1),
        (FRAC_PI_4, -FRAC_PI_4),
        (-0.1, 0.1),
        (PI, -PI),
        (7.0, 0.7),
    ];
    for (a, b) in cases {
        assert_same_f64(
            "angular_distance",
            sg::angular_distance(a, b),
            kit::angular_distance(a, b),
        );
    }
}

#[test]
fn kit_parity_soft_snap_angle() {
    let designated = [0.0, FRAC_PI_4, FRAC_PI_2, 3.0 * FRAC_PI_4, PI];
    let cone = 4.0_f64.to_radians();
    let cases = [
        (FRAC_PI_4, cone),             // exactly on a snap step
        (FRAC_PI_4 + cone, cone),      // exactly on the cone edge
        (47.0_f64.to_radians(), cone), // inside the cone
        (20.0_f64.to_radians(), cone), // outside every cone
        (TAU - 0.01, cone),            // wraps to 0
        (1.0, 0.0),                    // zero cone never captures
    ];
    for (angle, cone) in cases {
        let a = sg::soft_snap_angle(angle, &designated, cone);
        let b = kit::soft_snap_angle(angle, &designated, cone);
        assert_eq!(a.map(f64::to_bits), b.map(f64::to_bits), "angle {angle}");
    }
}

#[test]
fn kit_parity_angle_in_arc_range() {
    let eps = 1e-9;
    let cases = [
        (0.1, TAU - 0.5, 0.5, true), // arc spanning the 0/2pi wrap
        (FRAC_PI_2, TAU - 0.5, 0.5, true),
        (-0.2, TAU - 0.5, 0.5, true),
        (0.5 + eps, TAU - 0.5, 0.5, true), // on the edge, inside the epsilon
        (0.5 + 3.0 * eps, 0.0, 0.5, true),
        (0.1, 0.5, TAU - 0.5, false), // clockwise across the wrap
        (PI, 0.0, PI, false),
    ];
    for (angle, start, end, ccw) in cases {
        assert_eq!(
            sg::trim::angle_in_arc_range(angle, start, end, ccw),
            kit::angle_in_arc_range(angle, start, end, ccw),
            "angle {angle} in {start}..{end} ccw={ccw}"
        );
    }
}

#[test]
fn kit_parity_line_line() {
    let cases = [
        ((0.0, 0.0), (10.0, 0.0), (5.0, -5.0), (5.0, 5.0)),
        ((0.1, 0.2), (7.3, 3.9), (-2.0, 8.5), (9.1, -4.4)),
        ((0.0, 0.0), (10.0, 0.0), (0.0, 5.0), (10.0, 5.0)), // parallel
        ((0.0, 0.0), (10.0, 0.0), (0.0, 1e-12), (10.0, 1e-12)), // near-parallel
        ((0.0, 0.0), (1e-3, 1e-3), (1.0, 0.0), (0.0, 1.0)),
    ];
    for (p1, p2, p3, p4) in cases {
        let a = sg::intersection::line_line(
            &sc(p1.0, p1.1),
            &sc(p2.0, p2.1),
            &sc(p3.0, p3.1),
            &sc(p4.0, p4.1),
        );
        let b = kit::intersection::line_line(
            &KitCoord::new(p1.0, p1.1),
            &KitCoord::new(p2.0, p2.1),
            &KitCoord::new(p3.0, p3.1),
            &KitCoord::new(p4.0, p4.1),
        );
        let a: Vec<_> = a.into_iter().collect();
        let b: Vec<_> = b.into_iter().collect();
        assert_same_points("line_line", &a, &b);
    }
}

#[test]
fn kit_parity_line_circle() {
    let o = (0.0, 0.0);
    let cases = [
        ((-10.0, 0.0), (10.0, 0.0), o, 5.0),               // two hits
        ((0.0, 5.0), (10.0, 5.0), o, 5.0),                 // tangent
        ((0.0, 5.0 + 1e-12), (10.0, 5.0 + 1e-12), o, 5.0), // near-tangent
        ((0.0, 10.0), (10.0, 10.0), o, 5.0),               // miss
        ((1.0, 1.0), (1.0, 1.0), o, 5.0),                  // degenerate line, inside
        ((0.3, -7.1), (2.9, 8.8), (0.7, 0.4), 3.3),        // oblique
    ];
    for (a, b, center, radius) in cases {
        let x = sg::intersection::line_circle(
            &sc(a.0, a.1),
            &sc(b.0, b.1),
            &sc(center.0, center.1),
            radius,
        );
        let y = kit::intersection::line_circle(
            &KitCoord::new(a.0, a.1),
            &KitCoord::new(b.0, b.1),
            &KitCoord::new(center.0, center.1),
            radius,
        );
        assert_same_points("line_circle", &x, &y);
    }
}

#[test]
fn kit_parity_circle_circle() {
    let cases = [
        ((0.0, 0.0), 5.0, (5.0, 0.0), 5.0),          // two hits
        ((0.0, 0.0), 5.0, (10.0, 0.0), 5.0),         // externally tangent
        ((0.0, 0.0), 5.0, (10.0 + 1e-12, 0.0), 5.0), // near-tangent
        ((0.0, 0.0), 5.0, (2.0, 0.0), 3.0),          // internally tangent
        ((0.0, 0.0), 5.0, (0.0, 0.0), 3.0),          // concentric
        ((0.3, 0.1), 4.4, (3.1, -2.2), 2.9),         // oblique
    ];
    for (c1, r1, c2, r2) in cases {
        let x = sg::intersection::circle_circle(&sc(c1.0, c1.1), r1, &sc(c2.0, c2.1), r2);
        let y = kit::intersection::circle_circle(
            &KitCoord::new(c1.0, c1.1),
            r1,
            &KitCoord::new(c2.0, c2.1),
            r2,
        );
        assert_same_points("circle_circle", &x, &y);
    }
}

#[test]
fn kit_parity_ray_circle() {
    let cases = [
        ((0.0, 0.0), (1.0, 0.0), (10.0, 0.0), 5.0), // forward, two hits
        ((20.0, 0.0), (1.0, 0.0), (10.0, 0.0), 5.0), // behind
        ((-10.0, 0.0), (1.0, 0.0), (0.0, 0.0), 5.0), // from outside
        ((0.0, 5.0), (1.0, 0.0), (0.0, 0.0), 5.0),  // tangent
        ((0.0, 5.0 + 1e-12), (1.0, 0.0), (0.0, 0.0), 5.0), // near-tangent
        ((0.2, -0.3), (0.6, 0.8), (3.0, 4.0), 2.5), // oblique
    ];
    for (origin, dir, center, radius) in cases {
        let x = sg::intersection::ray_circle(
            &sc(origin.0, origin.1),
            &sg::Vector2::new(dir.0, dir.1),
            &sc(center.0, center.1),
            radius,
        );
        let y = kit::intersection::ray_circle(
            &KitCoord::new(origin.0, origin.1),
            &kit::Vector2::new(dir.0, dir.1),
            &KitCoord::new(center.0, center.1),
            radius,
        );
        assert_same_points("ray_circle", &x, &y);
    }
}

/// Every boundary shape, as a pair (sdb_geometry, kit).
fn boundaries() -> Vec<(sg::trim::Boundary, kit::Boundary)> {
    let k = |x, y| KitCoord::new(x, y);
    vec![
        (
            sg::trim::Boundary::Line(sc(5.0, -5.0), sc(5.0, 5.0)),
            kit::Boundary::Line(k(5.0, -5.0), k(5.0, 5.0)),
        ),
        (
            sg::trim::Boundary::Line(sc(5.0, 1.0), sc(5.0, 5.0)), // short: misses
            kit::Boundary::Line(k(5.0, 1.0), k(5.0, 5.0)),
        ),
        (
            sg::trim::Boundary::InfiniteLine(sc(-3.0, 4.0), sc(9.0, -2.0)),
            kit::Boundary::InfiniteLine(k(-3.0, 4.0), k(9.0, -2.0)),
        ),
        (
            sg::trim::Boundary::Ray(sc(2.0, -3.0), sc(0.0, 1.0)),
            kit::Boundary::Ray(k(2.0, -3.0), k(0.0, 1.0)),
        ),
        (
            sg::trim::Boundary::Circle(sc(2.0, 1.0), 4.0),
            kit::Boundary::Circle(k(2.0, 1.0), 4.0),
        ),
        (
            // Arc spanning the 0/2pi wrap.
            sg::trim::Boundary::Arc(sc(0.0, 0.0), 6.0, TAU - 0.8, 0.8, true),
            kit::Boundary::Arc(k(0.0, 0.0), 6.0, TAU - 0.8, 0.8, true),
        ),
        (
            // Tangent to the unit-5 circle at (0, 5).
            sg::trim::Boundary::InfiniteLine(sc(-4.0, 5.0), sc(4.0, 5.0)),
            kit::Boundary::InfiniteLine(k(-4.0, 5.0), k(4.0, 5.0)),
        ),
    ]
}

#[test]
fn kit_parity_line_boundary_intersections() {
    let lines = [
        ((0.0, 0.0), (10.0, 0.0)),
        ((-8.0, -7.0), (9.0, 6.5)),
        ((0.0, 5.0), (10.0, 5.0)), // tangent to the circle at the origin
    ];
    for (i, (sb, kb)) in boundaries().iter().enumerate() {
        for (a, b) in lines {
            let x = sg::trim::line_boundary_intersections(sc(a.0, a.1), sc(b.0, b.1), sb);
            let y = kit::line_boundary_intersections(
                KitCoord::new(a.0, a.1),
                KitCoord::new(b.0, b.1),
                kb,
            );
            assert_same_points(&format!("line_boundary[{i}]"), &x, &y);
        }
    }
}

#[test]
fn kit_parity_arc_boundary_intersections() {
    // (center, radius, start, end, ccw); the second spans the 0/2pi wrap.
    let arcs = [
        ((0.0, 0.0), 5.0, 0.0, TAU - 1e-10, true),
        ((0.0, 0.0), 5.0, TAU - 0.6, 0.6, true),
        ((1.0, -1.0), 3.5, 0.2, 2.9, true),
        ((0.0, 0.0), 5.0, 2.0, 0.5, false),
    ];
    for (i, (sb, kb)) in boundaries().iter().enumerate() {
        for (c, r, s, e, ccw) in arcs {
            let x = sg::trim::arc_boundary_intersections(sc(c.0, c.1), r, s, e, ccw, sb);
            let y = kit::arc_boundary_intersections(KitCoord::new(c.0, c.1), r, s, e, ccw, kb);
            assert_same_points(&format!("arc_boundary[{i}]"), &x, &y);
        }
    }
    // Keep the conversion helper exercised for both directions.
    assert_eq!(kc(sc(1.5, -2.0)).x(), 1.5);
}

#[test]
fn kit_parity_coordinate_methods() {
    let pairs = [
        ((0.0, 0.0), (3.0, 4.0)),
        ((0.1, 0.2), (0.7, 0.9)),
        ((-2.5, 1e3), (1e-3, -7.0)),
        ((1.0, 1.0), (1.0, 1.0)),
    ];
    for (a, b) in pairs {
        let (sa, sb) = (sc(a.0, a.1), sc(b.0, b.1));
        let (ka, kb) = (KitCoord::new(a.0, a.1), KitCoord::new(b.0, b.1));
        assert_same_f64("angle_to", sa.angle_to(&sb), ka.angle_to(&kb));
        assert_same_f64("distance_to", sa.distance_to(&sb), ka.distance_to(&kb));
        for t in [0.0, 0.25, 1.0 / 3.0, 1.0, 1.7] {
            assert_same_points("lerp", &[sa.lerp(&sb, t)], &[ka.lerp(&kb, t)]);
        }
        for angle in [0.0, FRAC_PI_4, 2.1, -3.0, TAU] {
            assert_same_points(
                "rotate_around",
                &[sa.rotate_around(&sb, angle)],
                &[ka.rotate_around(&kb, angle)],
            );
        }
    }
}
