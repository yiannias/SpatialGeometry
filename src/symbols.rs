//! Drawing symbols: a center mark, a centerline and a break line (SDB TASK-709).
//! Every size is in paper units, passed in by the caller (the app scales them
//! to the sheet), so nothing here knows a scale or a zoom. Output is plain
//! geometry: strokes and points, deterministic for the same input.
//!
//! Invalid input (a negative size, a zero-length line, a non-finite number)
//! gives no geometry rather than a guess: an empty list, or `None`.

use crate::coordinate::Coordinate;

/// The break line's lead-in and lead-out: a straight run at each end, as
/// multiples of the zigzag's `height`.
pub const BREAK_LEAD_RATIO: f64 = 4.0;

/// The horizontal run of one zig or zag, as a multiple of `height`.
pub const BREAK_RUN_RATIO: f64 = 2.0;

/// One straight stroke, from `start` to `end`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stroke {
    pub start: Coordinate,
    pub end: Coordinate,
}

fn finite(c: Coordinate) -> bool {
    c.x().is_finite() && c.y().is_finite()
}

/// `origin` moved `distance` along the unit direction `(ux, uy)`.
fn along(origin: Coordinate, (ux, uy): (f64, f64), distance: f64) -> Coordinate {
    Coordinate::new(origin.x() + ux * distance, origin.y() + uy * distance)
}

/// The center mark of a circle: four arms on the centre's horizontal and
/// vertical axes, each `size` long and starting `gap` out from the centre, so
/// the centre itself stays clear. With `extension` above zero, each axis also
/// runs `extension` past the circle's edge: those are the extension lines.
///
/// Returns nothing for a negative or non-finite size, gap, radius or
/// extension, or a zero `size`. The arms come first (right, left, up, down),
/// then the extension lines in the same order.
pub fn center_mark(
    center: Coordinate,
    radius: f64,
    size: f64,
    gap: f64,
    extension: f64,
) -> Vec<Stroke> {
    let numbers = [radius, size, gap, extension];
    if !finite(center) || numbers.iter().any(|n| !n.is_finite() || *n < 0.0) || size == 0.0 {
        return Vec::new();
    }
    let axes = [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)];
    let mut strokes: Vec<Stroke> = axes
        .iter()
        .map(|&d| Stroke {
            start: along(center, d, gap),
            end: along(center, d, gap + size),
        })
        .collect();
    if extension > 0.0 {
        strokes.extend(axes.iter().map(|&d| Stroke {
            start: along(center, d, radius),
            end: along(center, d, radius + extension),
        }));
    }
    strokes
}

/// The centreline between two lines, from the midline of the two (see
/// [`centerline`]): `a` and `b` are the lines' segments as given, and the
/// result runs from the first projected end to the last, `overshoot` past each.
///
/// Parallel lines give the line halfway between them, along their direction.
/// Lines that cross give their bisector, through the crossing point. Returns
/// `None` for a zero-length segment, a non-finite point, or a negative
/// `overshoot`.
pub fn centerline(
    a: (Coordinate, Coordinate),
    b: (Coordinate, Coordinate),
    overshoot: f64,
) -> Option<Stroke> {
    let points = [a.0, a.1, b.0, b.1];
    if !points.iter().all(|p| finite(*p)) || !overshoot.is_finite() || overshoot < 0.0 {
        return None;
    }
    let unit = |p: (Coordinate, Coordinate)| -> Option<(f64, f64)> {
        let (dx, dy) = (p.1.x() - p.0.x(), p.1.y() - p.0.y());
        let len = dx.hypot(dy);
        (len > 0.0).then_some((dx / len, dy / len))
    };
    let (u1, u2) = (unit(a)?, unit(b)?);
    // The crossing (or, for parallel lines, the midline's origin), and the
    // direction the centreline runs.
    let cross = u1.0 * u2.1 - u1.1 * u2.0;
    let (origin, dir) = if cross.abs() < 1e-12 {
        // Parallel: the midline is halfway between the two, along `u1`.
        let normal = (-u1.1, u1.0);
        let offset = |p: Coordinate| normal.0 * p.x() + normal.1 * p.y();
        let mid = (offset(a.0) + offset(b.0)) / 2.0;
        (along(Coordinate::new(0.0, 0.0), normal, mid), u1)
    } else {
        // Crossing: solve a.0 + s * u1 = b.0 + t * u2 for the point.
        let (dx, dy) = (b.0.x() - a.0.x(), b.0.y() - a.0.y());
        let s = (dx * u2.1 - dy * u2.0) / cross;
        let point = along(a.0, u1, s);
        // The bisector of the two directions; the sign of `u2` makes it the
        // bisector of the acute angle, not the obtuse one.
        let sign = if u1.0 * u2.0 + u1.1 * u2.1 < 0.0 {
            -1.0
        } else {
            1.0
        };
        let sum = (u1.0 + sign * u2.0, u1.1 + sign * u2.1);
        let len = sum.0.hypot(sum.1);
        (point, (sum.0 / len, sum.1 / len))
    };
    let project = |p: Coordinate| (p.x() - origin.x()) * dir.0 + (p.y() - origin.y()) * dir.1;
    let low = points
        .iter()
        .map(|p| project(*p))
        .fold(f64::INFINITY, f64::min)
        - overshoot;
    let high = points
        .iter()
        .map(|p| project(*p))
        .fold(f64::NEG_INFINITY, f64::max)
        + overshoot;
    Some(Stroke {
        start: along(origin, dir, low),
        end: along(origin, dir, high),
    })
}

/// A break line between `a` and `b`: a straight lead-in, a zigzag of teeth
/// `height` either side of the line, and a straight lead-out. Proportions
/// are [`BREAK_LEAD_RATIO`] and [`BREAK_RUN_RATIO`] times `height`, and the
/// zigzag is whole teeth, starting and ending on the line.
///
/// Returns the polyline's points from `a` to `b`. A line too short for the
/// lead-ins gives just `[a, b]`; a `height` that is negative or not finite
/// gives an empty list.
pub fn break_line(a: Coordinate, b: Coordinate, height: f64) -> Vec<Coordinate> {
    if !finite(a) || !finite(b) || !height.is_finite() || height < 0.0 {
        return Vec::new();
    }
    let (dx, dy) = (b.x() - a.x(), b.y() - a.y());
    let length = dx.hypot(dy);
    let lead = BREAK_LEAD_RATIO * height;
    let run = BREAK_RUN_RATIO * height;
    let span = length - 2.0 * lead;
    if length == 0.0 || height == 0.0 || span <= 0.0 {
        return vec![a, b];
    }
    let dir = (dx / length, dy / length);
    let normal = (-dir.1, dir.0);
    // Teeth come in pairs (up, down), so the count of half-steps is even and
    // the last point is back on the line; at least one pair.
    let halves = (2.0 * (span / (2.0 * run)).round()).max(2.0) as usize;
    let mut points = vec![a];
    for i in 0..=halves {
        let along_line = lead + span * i as f64 / halves as f64;
        let side = if i == 0 || i == halves {
            0.0
        } else if i % 2 == 1 {
            height
        } else {
            -height
        };
        let base = along(a, dir, along_line);
        points.push(along(base, normal, side));
    }
    points.push(b);
    points
}

#[cfg(test)]
mod tests {
    use super::*;

    fn c(x: f64, y: f64) -> Coordinate {
        Coordinate::new(x, y)
    }

    fn close(a: Coordinate, b: Coordinate) -> bool {
        a.distance_to(&b) < 1e-9
    }

    #[test]
    fn a_center_mark_has_four_arms_clear_of_the_centre_and_extension_lines_past_the_circle() {
        // Radius 10, arms 5 long starting 2 out, extension 3 past the edge.
        let marks = center_mark(c(0.0, 0.0), 10.0, 5.0, 2.0, 3.0);
        assert_eq!(marks.len(), 8);
        assert!(close(marks[0].start, c(2.0, 0.0)) && close(marks[0].end, c(7.0, 0.0)));
        assert!(close(marks[1].start, c(-2.0, 0.0)) && close(marks[1].end, c(-7.0, 0.0)));
        assert!(close(marks[2].start, c(0.0, 2.0)) && close(marks[2].end, c(0.0, 7.0)));
        assert!(close(marks[3].start, c(0.0, -2.0)) && close(marks[3].end, c(0.0, -7.0)));
        // Extension lines run from the edge to 3 past it.
        assert!(close(marks[4].start, c(10.0, 0.0)) && close(marks[4].end, c(13.0, 0.0)));
        assert!(close(marks[7].start, c(0.0, -10.0)) && close(marks[7].end, c(0.0, -13.0)));
    }

    #[test]
    fn a_center_mark_without_extension_is_just_the_four_arms_and_moves_with_its_centre() {
        let marks = center_mark(c(100.0, 50.0), 10.0, 4.0, 1.0, 0.0);
        assert_eq!(marks.len(), 4);
        assert!(close(marks[0].start, c(101.0, 50.0)));
        assert!(close(marks[0].end, c(105.0, 50.0)));
    }

    #[test]
    fn a_center_mark_refuses_bad_input() {
        assert!(center_mark(c(0.0, 0.0), 10.0, -1.0, 2.0, 0.0).is_empty());
        assert!(center_mark(c(0.0, 0.0), 10.0, 0.0, 2.0, 0.0).is_empty());
        assert!(center_mark(c(0.0, 0.0), f64::NAN, 5.0, 2.0, 0.0).is_empty());
        assert!(center_mark(c(f64::INFINITY, 0.0), 10.0, 5.0, 2.0, 0.0).is_empty());
    }

    #[test]
    fn a_centreline_between_parallel_lines_is_the_midline_with_overshoot() {
        // y = 0 over x 0..10, and y = 4 over x 2..8: the midline is y = 2.
        let line = centerline((c(0.0, 0.0), c(10.0, 0.0)), (c(2.0, 4.0), c(8.0, 4.0)), 1.0)
            .expect("a centreline");
        assert!(close(line.start, c(-1.0, 2.0)), "{line:?}");
        assert!(close(line.end, c(11.0, 2.0)), "{line:?}");
    }

    #[test]
    fn a_centreline_between_crossing_lines_is_the_bisector_through_the_crossing() {
        // The x axis and the y axis cross at the origin: the bisector is y = x.
        let line = centerline(
            (c(-5.0, 0.0), c(5.0, 0.0)),
            (c(0.0, -5.0), c(0.0, 5.0)),
            0.0,
        )
        .expect("a centreline");
        // The four ends sit 5 out on the axes; their projections on the
        // diagonal reach 5 / sqrt(2) along it, which is 2.5 in each of x and y.
        let half = 2.5;
        assert!(close(line.start, c(-half, -half)), "{line:?}");
        assert!(close(line.end, c(half, half)), "{line:?}");
    }

    #[test]
    fn a_centreline_refuses_zero_length_lines_and_negative_overshoot() {
        assert!(centerline((c(0.0, 0.0), c(0.0, 0.0)), (c(0.0, 4.0), c(5.0, 4.0)), 0.0).is_none());
        assert!(centerline((c(0.0, 0.0), c(5.0, 0.0)), (c(0.0, 4.0), c(5.0, 4.0)), -1.0).is_none());
    }

    #[test]
    fn a_break_line_zigzags_at_standard_proportions_and_starts_and_ends_on_the_line() {
        // Height 2: lead-ins 8 each end, teeth run 4 apart at half-steps.
        let points = break_line(c(0.0, 0.0), c(100.0, 0.0), 2.0);
        assert_eq!(points.first().copied(), Some(c(0.0, 0.0)));
        assert_eq!(points.last().copied(), Some(c(100.0, 0.0)));
        assert!(close(points[1], c(8.0, 0.0)), "the lead-in ends at 8");
        let zig = &points[1..points.len() - 1];
        // The zig runs from 8 to 92 and never strays more than the height.
        assert!(close(zig[zig.len() - 1], c(92.0, 0.0)));
        assert!(zig.iter().all(|p| p.y().abs() <= 2.0 + 1e-9));
        assert!(zig.iter().any(|p| (p.y() - 2.0).abs() < 1e-9));
        assert!(zig.iter().any(|p| (p.y() + 2.0).abs() < 1e-9));
        // The teeth alternate: up, down, up ...
        let teeth: Vec<f64> = zig
            .iter()
            .map(|p| p.y())
            .filter(|y| y.abs() > 1e-9)
            .collect();
        assert!(teeth.windows(2).all(|w| w[0].signum() != w[1].signum()));
    }

    #[test]
    fn a_break_line_is_deterministic_and_follows_the_direction_of_its_ends() {
        let a = break_line(c(10.0, 10.0), c(10.0, 110.0), 2.0);
        let b = break_line(c(10.0, 10.0), c(10.0, 110.0), 2.0);
        assert_eq!(a, b);
        // Teeth sit 2 either side of the vertical line at x = 10.
        assert!(a.iter().all(|p| (p.x() - 10.0).abs() <= 2.0 + 1e-9));
        assert!(close(a[0], c(10.0, 10.0)));
        assert!(close(*a.last().unwrap(), c(10.0, 110.0)));
    }

    #[test]
    fn a_short_break_line_is_just_the_straight_line() {
        let points = break_line(c(0.0, 0.0), c(10.0, 0.0), 2.0);
        assert_eq!(points, vec![c(0.0, 0.0), c(10.0, 0.0)]);
    }
}
