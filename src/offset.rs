//! Offset (parallel) geometry primitives for the `offset` CAD command
//! (`sdb_cmd::commands::modify_advanced`).
//!
//! No ECS dependency -- pure coordinate math using `Coordinate` and
//! `Vector2`.
//!
//! **Sign convention** (matches AutoCAD's `OFFSET`):
//! - Positive `distance` = left side of entity direction.
//! - For circles/arcs: outward (larger radius).

use crate::Coordinate;
use crate::intersection;
use crate::vector::Vector2;

/// Offsets a line segment by `distance` (positive = left of `start`->`end`).
///
/// Returns the two new endpoints. A zero-length line returns both
/// endpoints displaced by `distance` along an arbitrary perpendicular
/// (Y-axis when the line has no direction).
pub fn offset_line(start: Coordinate, end: Coordinate, distance: f64) -> (Coordinate, Coordinate) {
    let dir = Vector2::from_points(&start, &end);
    let len = dir.magnitude();
    let perp = if len < 1e-12 {
        // Degenerate: no direction. Use a fixed perpendicular (Y-axis).
        Vector2::new(0.0, 1.0)
    } else {
        dir.normalize().perp()
    };
    let offset = Coordinate::new(perp.x() * distance, perp.y() * distance);
    (start + offset, end + offset)
}

/// Offsets a circle concentrically by `distance`.
///
/// Returns `(new_center, new_radius)`, or `None` if the resulting radius
/// would be non-positive (circle collapses inward to zero or negative).
pub fn offset_circle(center: Coordinate, radius: f64, distance: f64) -> Option<(Coordinate, f64)> {
    let new_radius = radius + distance;
    if new_radius <= 0.0 {
        return None;
    }
    Some((center, new_radius))
}

/// Offsets an arc concentrically by `distance`.
///
/// Returns `(new_center, new_radius, new_start_angle, new_end_angle, is_ccw)`,
/// or `None` if the resulting radius would be non-positive.
pub fn offset_arc(
    center: Coordinate,
    radius: f64,
    start_angle: f64,
    end_angle: f64,
    is_ccw: bool,
    distance: f64,
) -> Option<(Coordinate, f64, f64, f64, bool)> {
    let new_radius = radius + distance;
    if new_radius <= 0.0 {
        return None;
    }
    Some((center, new_radius, start_angle, end_angle, is_ccw))
}

/// Offsets a polyline by `distance` (positive = left of the direction of
/// travel).
///
/// Each edge is shifted by its own left-perpendicular. Adjacent offset
/// edges are joined at their intersection (miter join). If two adjacent
/// edges are parallel (collinear or offset parallel lines), the offset
/// vertices are connected directly.
///
/// Returns `None` if `vertices` has fewer than 2 points.
pub fn offset_polyline_vertices(
    vertices: &[Coordinate],
    closed: bool,
    distance: f64,
) -> Option<Vec<Coordinate>> {
    if vertices.len() < 2 {
        return None;
    }

    let n = vertices.len();

    // For each edge, compute the offset line as two points:
    //   edge_i_start_offset = vertices[i] + perp_i * distance
    //   edge_i_end_offset   = vertices[i+1] + perp_i * distance
    // We store these as (offset_start, offset_end) per edge.
    struct OffsetEdge {
        offset_start: Coordinate,
        offset_end: Coordinate,
    }

    let num_edges = if closed { n } else { n - 1 };
    let mut edges: Vec<OffsetEdge> = Vec::with_capacity(num_edges);

    for i in 0..num_edges {
        let j = (i + 1) % n;
        let dir = Vector2::from_points(&vertices[i], &vertices[j]);
        let len = dir.magnitude();
        let perp = if len < 1e-12 {
            // Degenerate edge: use the previous edge's perp if available,
            // otherwise a fixed perpendicular.
            if let Some(prev) = edges.last() {
                // Recover perp from previous edge's offset direction.
                let prev_dir = prev.offset_end - prev.offset_start;
                let plen = (prev_dir.x() * prev_dir.x() + prev_dir.y() * prev_dir.y()).sqrt();
                if plen > 1e-12 {
                    Vector2::new(prev_dir.x() / plen, prev_dir.y() / plen)
                } else {
                    Vector2::new(0.0, 1.0)
                }
            } else {
                Vector2::new(0.0, 1.0)
            }
        } else {
            dir.normalize().perp()
        };

        let dx = perp.x() * distance;
        let dy = perp.y() * distance;
        let offset = Coordinate::new(dx, dy);
        edges.push(OffsetEdge {
            offset_start: vertices[i] + offset,
            offset_end: vertices[j] + offset,
        });
    }

    // Now resolve each vertex (corner) by intersecting adjacent offset
    // edges. For a closed polyline, edge i ends at vertex (i+1)%n, which
    // is also where edge (i+1)%num_edges starts. For an open polyline,
    // the first and last vertices are the offset endpoints of the first
    // and last edges respectively.
    let mut result: Vec<Coordinate> = Vec::with_capacity(n);

    // First vertex (open polyline only): take it from the first edge's
    // offset start. For closed, we'll resolve it as a corner.
    if !closed {
        result.push(edges[0].offset_start);
    }

    // Middle vertices: intersect adjacent offset edges.
    let corner_count = if closed { num_edges } else { num_edges - 1 };
    for i in 0..corner_count {
        let j = (i + 1) % num_edges;
        let pt = intersection::line_line(
            &edges[i].offset_start,
            &edges[i].offset_end,
            &edges[j].offset_start,
            &edges[j].offset_end,
        );
        match pt {
            Some(pt) => result.push(pt),
            None => {
                // Parallel offset lines -- the two edges are collinear
                // (or nearly so). Use the shared endpoint's offset.
                // Both edges offset the same shared vertex; pick either
                // edge's endpoint at that vertex (they should be the
                // same for collinear edges).
                result.push(edges[i].offset_end);
            }
        }
    }

    // Last vertex (open polyline only): take it from the last edge's
    // offset end.
    if !closed {
        result.push(edges[num_edges - 1].offset_end);
    }

    Some(result)
}

/// Offsets a construction line (infinite) by `distance` (positive = left
/// of `direction`).
///
/// Returns `(new_base, direction)`.
pub fn offset_construction_line(
    base: Coordinate,
    direction: Coordinate,
    distance: f64,
) -> (Coordinate, Coordinate) {
    let dir = Vector2::new(direction.x(), direction.y());
    let len = dir.magnitude();
    let perp = if len < 1e-12 {
        Vector2::new(0.0, 1.0)
    } else {
        dir.normalize().perp()
    };
    let offset = Coordinate::new(perp.x() * distance, perp.y() * distance);
    (base + offset, direction)
}

/// Result of offsetting a polyline that preserves bulge (arc) data.
#[derive(Debug, Clone)]
pub struct OffsetPolylineResult {
    pub vertices: Vec<Coordinate>,
    pub bulges: Vec<f64>,
    pub closed: bool,
}

/// Internal representation of one offset edge (between two consecutive
/// output vertices) used during corner resolution.
enum OffsetEdge {
    Line {
        start: Coordinate,
        end: Coordinate,
    },
    Arc {
        start: Coordinate,
        end: Coordinate,
        center: Coordinate,
        radius: f64,
        /// Winding of the original arc, kept so the bulge sign and a major
        /// arc's extent survive trimming.
        ccw: bool,
    },
}

/// Bulge of the arc on `center` running from `p1` to `p2` in the given
/// winding. The sweep is measured in that winding, so a major arc stays major
/// and the sign always matches the winding (a chord-side test cannot tell a
/// major arc from a minor one). Returns 0 when the ends coincide or the arc
/// would be a full turn, since a polyline segment cannot express either.
fn bulge_from_arc(p1: Coordinate, p2: Coordinate, center: Coordinate, ccw: bool) -> f64 {
    let a1 = center.angle_to(&p1);
    let a2 = center.angle_to(&p2);
    let sweep = if ccw {
        (a2 - a1).rem_euclid(std::f64::consts::TAU)
    } else {
        -(a1 - a2).rem_euclid(std::f64::consts::TAU)
    };
    if sweep.abs() < 1e-12 || sweep.abs() > std::f64::consts::TAU - 1e-9 {
        return 0.0;
    }
    (sweep / 4.0).tan()
}

/// Offsets a polyline by `distance`, preserving bulge (arc) data through
/// the offset.
///
/// For each edge:
/// - Straight segments (bulge == 0) are offset as parallel lines.
/// - Arc segments (bulge != 0) are offset concentrically (radius - distance for a counter-clockwise arc, radius + distance for a
///   clockwise one: positive distance is left of travel, as for lines). The
///   arc keeps its winding and angular extent; if the radius would reach zero
///   it collapses to the chord offset like a straight segment.
///
/// Corners between adjacent offset edges are resolved via intersection:
/// - Line-Line: existing `line_line` intersection.
/// - Line-Arc: `line_circle` intersection, filtered to the arc's side.
/// - Arc-Arc: `circle_circle` intersection, picking the point nearest
///   the original corner.
///
/// The output bulge for each edge is recomputed from the (possibly trimmed)
/// endpoints on the offset arc's centre, measured in the original winding.
///
/// Returns `None` if `vertices` has fewer than 2 points.
pub fn offset_polyline_with_bulges(
    vertices: &[Coordinate],
    bulges: &[f64],
    closed: bool,
    distance: f64,
) -> Option<OffsetPolylineResult> {
    if vertices.len() < 2 {
        return None;
    }

    let n = vertices.len();
    let num_edges = if closed { n } else { n - 1 };

    // --- Phase 1: compute offset geometry for each edge ---
    let mut edges: Vec<OffsetEdge> = Vec::with_capacity(num_edges);

    for i in 0..num_edges {
        let j = (i + 1) % n;
        let p1 = vertices[i];
        let p2 = vertices[j];
        let b = bulges.get(i).copied().unwrap_or(0.0);

        if b.abs() < 1e-12 {
            // Straight segment — offset as parallel line.
            let dir = Vector2::from_points(&p1, &p2);
            let len = dir.magnitude();
            let perp = if len < 1e-12 {
                Vector2::new(0.0, 1.0)
            } else {
                dir.normalize().perp()
            };
            let offset = Coordinate::new(perp.x() * distance, perp.y() * distance);
            edges.push(OffsetEdge::Line {
                start: p1 + offset,
                end: p2 + offset,
            });
        } else {
            // Arc segment: offset concentrically. Positive distance is to the
            // left of travel (as for lines), which is toward the centre of a
            // counter-clockwise arc and away from it for a clockwise one.
            let Some(arc) = crate::segment::bulge_to_arc(p1, p2, b) else {
                edges.push(OffsetEdge::Line { start: p1, end: p2 });
                continue;
            };
            let ccw = arc.sweep > 0.0;
            let r_new = if ccw {
                arc.radius - distance
            } else {
                arc.radius + distance
            };
            if r_new <= 1e-12 {
                // The arc collapses to nothing. Fall back to the chord offset
                // like a straight segment so corner resolution still has an
                // edge to work with instead of a missing one.
                let dir = Vector2::from_points(&p1, &p2).normalize().perp();
                let off = Coordinate::new(dir.x() * distance, dir.y() * distance);
                edges.push(OffsetEdge::Line {
                    start: p1 + off,
                    end: p2 + off,
                });
                continue;
            }

            // Endpoints lie on the rays from the (unchanged) centre through
            // the original endpoints, so the angular extent is preserved.
            let on_ray = |p: Coordinate| {
                let ang = arc.center.angle_to(&p);
                Coordinate::new(
                    arc.center.x() + r_new * ang.cos(),
                    arc.center.y() + r_new * ang.sin(),
                )
            };
            edges.push(OffsetEdge::Arc {
                start: on_ray(p1),
                end: on_ray(p2),
                center: arc.center,
                radius: r_new,
                ccw,
            });
        }
    }

    // --- Phase 2: resolve corners ---
    let mut result_vertices: Vec<Coordinate> = Vec::with_capacity(n);
    let mut result_bulges: Vec<f64> = Vec::with_capacity(num_edges);

    // First vertex (open polyline): take from first edge's start.
    if !closed {
        result_vertices.push(match &edges[0] {
            OffsetEdge::Line { start, .. } | OffsetEdge::Arc { start, .. } => *start,
        });
    }

    if closed {
        // Vertex i of a closed result is the corner where edge i-1 meets
        // edge i, so result vertex i stays paired with input vertex i and
        // edge i runs from result vertex i to i+1 (as phase 3 assumes).
        for i in 0..num_edges {
            let prev = (i + num_edges - 1) % num_edges;
            result_vertices.push(resolve_corner(&edges[prev], &edges[i], vertices[i]));
        }
    } else {
        for i in 0..num_edges - 1 {
            let corner_pt = resolve_corner(&edges[i], &edges[i + 1], vertices[i + 1]);
            result_vertices.push(corner_pt);
        }
    }

    // Last vertex (open polyline): take from last edge's end.
    if !closed {
        result_vertices.push(match &edges[num_edges - 1] {
            OffsetEdge::Line { end, .. } | OffsetEdge::Arc { end, .. } => *end,
        });
    }

    // --- Phase 3: recompute bulges from offset geometry ---
    for i in 0..num_edges {
        let k = (i + 1) % result_vertices.len();
        let v1 = result_vertices[i];
        let v2 = result_vertices[k];

        match &edges[i] {
            OffsetEdge::Line { .. } => {
                result_bulges.push(0.0);
            }
            OffsetEdge::Arc { center, ccw, .. } => {
                result_bulges.push(bulge_from_arc(v1, v2, *center, *ccw));
            }
        }
    }

    Some(OffsetPolylineResult {
        vertices: result_vertices,
        bulges: result_bulges,
        closed,
    })
}

/// Resolve the corner between two adjacent offset edges. Returns the
/// intersection point (miter point) of the two offset geometries.
fn resolve_corner(prev: &OffsetEdge, curr: &OffsetEdge, original_corner: Coordinate) -> Coordinate {
    match (prev, curr) {
        // Line-Line: existing intersection.
        (OffsetEdge::Line { start: ps, end: pe }, OffsetEdge::Line { start: ns, end: ne }) => {
            intersection::line_line(ps, pe, ns, ne).unwrap_or(*pe)
        }

        // Line (prev) → Arc (curr): intersect prev's offset line with
        // curr's offset circle.
        (OffsetEdge::Line { start: ps, end: pe }, OffsetEdge::Arc { center, radius, .. }) => {
            let pts = intersection::line_circle(ps, pe, center, *radius);
            pick_closest(&pts, &original_corner).unwrap_or(*pe)
        }

        // Arc (prev) → Line (curr): intersect prev's offset circle with
        // curr's offset line.
        (OffsetEdge::Arc { center, radius, .. }, OffsetEdge::Line { start: ns, end: ne }) => {
            let pts = intersection::line_circle(ns, ne, center, *radius);
            pick_closest(&pts, &original_corner).unwrap_or(*ne)
        }

        // Arc (prev) → Arc (curr): intersect two offset circles, pick
        // the point nearest the original corner.
        (
            OffsetEdge::Arc {
                center: c1,
                radius: r1,
                ..
            },
            OffsetEdge::Arc {
                center: c2,
                radius: r2,
                ..
            },
        ) => {
            let pts = intersection::circle_circle(c1, *r1, c2, *r2);
            pick_closest(&pts, &original_corner).unwrap_or_else(|| {
                // Circles don't intersect — fall back to prev's end.
                prev.end_point()
            })
        }
    }
}

/// Pick the point from `candidates` nearest to `target`.
fn pick_closest(candidates: &[Coordinate], target: &Coordinate) -> Option<Coordinate> {
    candidates
        .iter()
        .min_by(|a, b| {
            a.distance_to(target)
                .partial_cmp(&b.distance_to(target))
                .unwrap()
        })
        .copied()
}

impl OffsetEdge {
    /// The end point of this offset edge.
    fn end_point(&self) -> Coordinate {
        match self {
            OffsetEdge::Line { end, .. } | OffsetEdge::Arc { end, .. } => *end,
        }
    }
}

// ---------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 1e-9;

    fn approx_eq(a: f64, b: f64) -> bool {
        (a - b).abs() < EPS
    }

    fn coord_eq(a: &Coordinate, b: &Coordinate) -> bool {
        approx_eq(a.x(), b.x()) && approx_eq(a.y(), b.y())
    }

    // -----------------------------------------------------------------
    // offset_line
    // -----------------------------------------------------------------

    #[test]
    fn offset_line_horizontal() {
        let (s, e) = offset_line(Coordinate::new(0.0, 0.0), Coordinate::new(10.0, 0.0), 5.0);
        // Direction is (1,0), perp is (0,1). Offset up by 5.
        assert!(coord_eq(&s, &Coordinate::new(0.0, 5.0)));
        assert!(coord_eq(&e, &Coordinate::new(10.0, 5.0)));
    }

    #[test]
    fn offset_line_vertical() {
        let (s, e) = offset_line(Coordinate::new(0.0, 0.0), Coordinate::new(0.0, 10.0), 3.0);
        // Direction is (0,1), perp is (-1,0). Offset left by 3.
        assert!(coord_eq(&s, &Coordinate::new(-3.0, 0.0)));
        assert!(coord_eq(&e, &Coordinate::new(-3.0, 10.0)));
    }

    #[test]
    fn offset_line_negative_distance() {
        let (s, e) = offset_line(Coordinate::new(0.0, 0.0), Coordinate::new(10.0, 0.0), -5.0);
        // Direction is (1,0), perp is (0,1). Negative distance = down.
        assert!(coord_eq(&s, &Coordinate::new(0.0, -5.0)));
        assert!(coord_eq(&e, &Coordinate::new(10.0, -5.0)));
    }

    #[test]
    fn offset_line_zero_distance() {
        let (s, e) = offset_line(Coordinate::new(0.0, 0.0), Coordinate::new(10.0, 0.0), 0.0);
        assert!(coord_eq(&s, &Coordinate::new(0.0, 0.0)));
        assert!(coord_eq(&e, &Coordinate::new(10.0, 0.0)));
    }

    #[test]
    fn offset_line_zero_length() {
        let (s, e) = offset_line(Coordinate::new(5.0, 5.0), Coordinate::new(5.0, 5.0), 3.0);
        // Zero-length line: perp defaults to (0,1). Both points offset up.
        assert!(coord_eq(&s, &Coordinate::new(5.0, 8.0)));
        assert!(coord_eq(&e, &Coordinate::new(5.0, 8.0)));
    }

    #[test]
    fn offset_line_preserves_length() {
        let (s, e) = offset_line(Coordinate::new(2.0, 3.0), Coordinate::new(8.0, 7.0), 4.0);
        let orig_len = Coordinate::new(2.0, 3.0).distance_to(&Coordinate::new(8.0, 7.0));
        let new_len = s.distance_to(&e);
        assert!(approx_eq(orig_len, new_len));
    }

    // -----------------------------------------------------------------
    // offset_circle
    // -----------------------------------------------------------------

    #[test]
    fn offset_circle_basic() {
        let (c, r) = offset_circle(Coordinate::new(0.0, 0.0), 10.0, 5.0).unwrap();
        assert!(coord_eq(&c, &Coordinate::new(0.0, 0.0)));
        assert!(approx_eq(r, 15.0));
    }

    #[test]
    fn offset_circle_inward() {
        let (_c, r) = offset_circle(Coordinate::new(0.0, 0.0), 10.0, -5.0).unwrap();
        assert!(approx_eq(r, 5.0));
    }

    #[test]
    fn offset_circle_collapses() {
        assert!(offset_circle(Coordinate::new(0.0, 0.0), 5.0, -10.0).is_none());
    }

    #[test]
    fn offset_circle_exact_zero() {
        assert!(offset_circle(Coordinate::new(0.0, 0.0), 5.0, -5.0).is_none());
    }

    #[test]
    fn offset_circle_zero_radius() {
        // Zero-radius circle expanded outward should work.
        let (_c, r) = offset_circle(Coordinate::new(0.0, 0.0), 0.0, 5.0).unwrap();
        assert!(approx_eq(r, 5.0));
    }

    // -----------------------------------------------------------------
    // offset_arc
    // -----------------------------------------------------------------

    #[test]
    fn offset_arc_basic() {
        let (c, r, sa, ea, ccw) =
            offset_arc(Coordinate::new(0.0, 0.0), 10.0, 0.0, 1.5, true, 3.0).unwrap();
        assert!(coord_eq(&c, &Coordinate::new(0.0, 0.0)));
        assert!(approx_eq(r, 13.0));
        assert!(approx_eq(sa, 0.0));
        assert!(approx_eq(ea, 1.5));
        assert!(ccw);
    }

    #[test]
    fn offset_arc_collapses() {
        assert!(offset_arc(Coordinate::new(0.0, 0.0), 5.0, 0.0, 1.0, true, -10.0).is_none());
    }

    // -----------------------------------------------------------------
    // offset_polyline_vertices
    // -----------------------------------------------------------------

    #[test]
    fn offset_polyline_triangle() {
        // Right triangle: (0,0) -> (10,0) -> (0,10) -> back to start (closed)
        let verts = vec![
            Coordinate::new(0.0, 0.0),
            Coordinate::new(10.0, 0.0),
            Coordinate::new(0.0, 10.0),
        ];
        let result = offset_polyline_vertices(&verts, true, 2.0).unwrap();
        assert_eq!(result.len(), 3);

        // All vertices should be moved outward (left of each edge direction).
        for pt in &result {
            assert!(pt.x() > -0.5 && pt.y() > -0.5);
        }
    }

    #[test]
    fn offset_polyline_open() {
        let verts = vec![Coordinate::new(0.0, 0.0), Coordinate::new(10.0, 0.0)];
        let result = offset_polyline_vertices(&verts, false, 3.0).unwrap();
        assert_eq!(result.len(), 2);
        assert!(coord_eq(&result[0], &Coordinate::new(0.0, 3.0)));
        assert!(coord_eq(&result[1], &Coordinate::new(10.0, 3.0)));
    }

    #[test]
    fn offset_polyline_single_vertex() {
        let verts = vec![Coordinate::new(0.0, 0.0)];
        assert!(offset_polyline_vertices(&verts, false, 5.0).is_none());
    }

    #[test]
    fn offset_polyline_empty() {
        assert!(offset_polyline_vertices(&[], false, 5.0).is_none());
    }

    #[test]
    fn offset_polyline_right_angle() {
        // L-shape: (0,0) -> (10,0) -> (10,5)
        //
        // Edge 0: (0,0)->(10,0), dir=(10,0), perp=(0,1)
        //   offset_start=(0,2), offset_end=(10,2)
        // Edge 1: (10,0)->(10,5), dir=(0,5), perp=(-1,0)
        //   offset_start=(8,0), offset_end=(8,5)
        //
        // Miter intersection: line y=2 meets line x=8 -> (8,2)
        // Last vertex: edge 1's offset end = (8,5)
        let verts = vec![
            Coordinate::new(0.0, 0.0),
            Coordinate::new(10.0, 0.0),
            Coordinate::new(10.0, 5.0),
        ];
        let result = offset_polyline_vertices(&verts, false, 2.0).unwrap();
        assert_eq!(result.len(), 3);

        // First vertex: offset of first edge's start, at (0, 2)
        assert!(coord_eq(&result[0], &Coordinate::new(0.0, 2.0)));
        // Middle vertex: miter intersection at (8, 2)
        assert!(coord_eq(&result[1], &Coordinate::new(8.0, 2.0)));
        // Last vertex: offset of last edge's end, at (8, 5)
        assert!(coord_eq(&result[2], &Coordinate::new(8.0, 5.0)));
    }

    #[test]
    fn offset_polyline_collinear_edges() {
        // Three collinear vertices: (0,0) -> (5,0) -> (10,0)
        let verts = vec![
            Coordinate::new(0.0, 0.0),
            Coordinate::new(5.0, 0.0),
            Coordinate::new(10.0, 0.0),
        ];
        let result = offset_polyline_vertices(&verts, false, 3.0).unwrap();
        assert_eq!(result.len(), 3);
        assert!(coord_eq(&result[0], &Coordinate::new(0.0, 3.0)));
        assert!(coord_eq(&result[1], &Coordinate::new(5.0, 3.0)));
        assert!(coord_eq(&result[2], &Coordinate::new(10.0, 3.0)));
    }

    // -----------------------------------------------------------------
    // offset_construction_line
    // -----------------------------------------------------------------

    #[test]
    fn offset_construction_line_horizontal() {
        let (base, dir) =
            offset_construction_line(Coordinate::new(0.0, 0.0), Coordinate::new(10.0, 0.0), 5.0);
        assert!(coord_eq(&base, &Coordinate::new(0.0, 5.0)));
        assert!(coord_eq(&dir, &Coordinate::new(10.0, 0.0)));
    }

    #[test]
    fn offset_construction_line_vertical() {
        let (base, dir) =
            offset_construction_line(Coordinate::new(0.0, 0.0), Coordinate::new(0.0, 10.0), 3.0);
        assert!(coord_eq(&base, &Coordinate::new(-3.0, 0.0)));
        assert!(coord_eq(&dir, &Coordinate::new(0.0, 10.0)));
    }

    // -----------------------------------------------------------------
    // offset_polyline_with_bulges
    // -----------------------------------------------------------------

    #[test]
    fn bulge_offset_straight_only_matches_vertices() {
        // A straight polyline (all-zero bulges) should produce the same
        // result as offset_polyline_vertices.
        let verts = vec![
            Coordinate::new(0.0, 0.0),
            Coordinate::new(10.0, 0.0),
            Coordinate::new(10.0, 10.0),
        ];
        let bulges = vec![0.0, 0.0];
        let result = offset_polyline_with_bulges(&verts, &bulges, false, 3.0).unwrap();
        let straight = offset_polyline_vertices(&verts, false, 3.0).unwrap();
        assert_eq!(result.vertices.len(), straight.len());
        for (a, b) in result.vertices.iter().zip(straight.iter()) {
            assert!(coord_eq(a, b), "{:?} != {:?}", a, b);
        }
        assert!(result.bulges.iter().all(|b| *b == 0.0));
    }

    /// Offsets a single arc segment and checks the exact result: endpoints,
    /// bulge, and that the arc is still concentric with the original.
    fn check_arc(
        verts: [Coordinate; 2],
        bulge: f64,
        distance: f64,
        want: [Coordinate; 2],
        want_bulge: f64,
        want_radius: f64,
    ) {
        let r = offset_polyline_with_bulges(&verts, &[bulge], false, distance).unwrap();
        assert_eq!(r.vertices.len(), 2);
        assert!(
            coord_eq(&r.vertices[0], &want[0]),
            "start {:?}",
            r.vertices[0]
        );
        assert!(
            coord_eq(&r.vertices[1], &want[1]),
            "end {:?}",
            r.vertices[1]
        );
        assert!(approx_eq(r.bulges[0], want_bulge), "bulge {}", r.bulges[0]);
        let orig = crate::segment::bulge_to_arc(verts[0], verts[1], bulge).unwrap();
        let got = crate::segment::bulge_to_arc(r.vertices[0], r.vertices[1], r.bulges[0]).unwrap();
        assert!(
            coord_eq(&got.center, &orig.center),
            "centre {:?}",
            got.center
        );
        assert!(approx_eq(got.radius, want_radius), "radius {}", got.radius);
    }

    #[test]
    fn bulge_offset_semicircle_both_sides() {
        let a = Coordinate::new(0.0, 0.0);
        let b = Coordinate::new(10.0, 0.0);
        // Left of travel is toward the centre of a CCW arc: radius 5 - 2.
        check_arc(
            [a, b],
            1.0,
            2.0,
            [Coordinate::new(2.0, 0.0), Coordinate::new(8.0, 0.0)],
            1.0,
            3.0,
        );
        check_arc(
            [a, b],
            1.0,
            -2.0,
            [Coordinate::new(-2.0, 0.0), Coordinate::new(12.0, 0.0)],
            1.0,
            7.0,
        );
    }

    #[test]
    fn bulge_offset_major_arc_stays_major() {
        // bulge 2: centre (5,-3.75), radius 6.25, sweep ~253.7 degrees.
        let a = Coordinate::new(0.0, 0.0);
        let b = Coordinate::new(10.0, 0.0);
        check_arc(
            [a, b],
            2.0,
            1.25,
            [Coordinate::new(1.0, -0.75), Coordinate::new(9.0, -0.75)],
            2.0,
            5.0,
        );
        check_arc(
            [a, b],
            2.0,
            -1.25,
            [Coordinate::new(-1.0, 0.75), Coordinate::new(11.0, 0.75)],
            2.0,
            7.5,
        );
        // Clockwise major arc keeps its negative sign.
        check_arc(
            [a, b],
            -2.0,
            -1.25,
            [Coordinate::new(1.0, 0.75), Coordinate::new(9.0, 0.75)],
            -2.0,
            5.0,
        );
    }

    #[test]
    fn bulge_offset_clockwise_arc() {
        let a = Coordinate::new(0.0, 0.0);
        let b = Coordinate::new(10.0, 0.0);
        // Left of travel is away from the centre of a CW arc.
        check_arc(
            [a, b],
            -1.0,
            2.0,
            [Coordinate::new(-2.0, 0.0), Coordinate::new(12.0, 0.0)],
            -1.0,
            7.0,
        );
        check_arc(
            [a, b],
            -1.0,
            -2.0,
            [Coordinate::new(2.0, 0.0), Coordinate::new(8.0, 0.0)],
            -1.0,
            3.0,
        );
    }

    #[test]
    fn bulge_offset_minor_arc() {
        // bulge 0.5: centre (5,3.75), radius 6.25.
        let a = Coordinate::new(0.0, 0.0);
        let b = Coordinate::new(10.0, 0.0);
        check_arc(
            [a, b],
            0.5,
            1.25,
            [Coordinate::new(1.0, 0.75), Coordinate::new(9.0, 0.75)],
            0.5,
            5.0,
        );
    }

    #[test]
    fn bulge_offset_collapsing_arc_becomes_offset_chord() {
        let verts = [Coordinate::new(0.0, 0.0), Coordinate::new(10.0, 0.0)];
        for d in [5.0, 6.0] {
            let r = offset_polyline_with_bulges(&verts, &[1.0], false, d).unwrap();
            assert_eq!(r.bulges, vec![0.0]);
            assert!(coord_eq(&r.vertices[0], &Coordinate::new(0.0, d)));
            assert!(coord_eq(&r.vertices[1], &Coordinate::new(10.0, d)));
        }
    }

    #[test]
    fn bulge_offset_line_then_arc() {
        // Line along +x, then a clockwise quarter arc about (10,-10), r 10.
        let verts = [
            Coordinate::new(0.0, 0.0),
            Coordinate::new(10.0, 0.0),
            Coordinate::new(20.0, -10.0),
        ];
        let quarter = -(2.0_f64.sqrt() - 1.0);
        let r = offset_polyline_with_bulges(&verts, &[0.0, quarter], false, 2.0).unwrap();
        assert_eq!(r.vertices.len(), 3);
        assert!(coord_eq(&r.vertices[0], &Coordinate::new(0.0, 2.0)));
        // The line meets the arc tangentially, so the corner solve is
        // ill-conditioned: allow sqrt(machine epsilon).
        assert!((r.vertices[1].x() - 10.0).abs() < 1e-6 && (r.vertices[1].y() - 2.0).abs() < 1e-6);
        assert!(coord_eq(&r.vertices[2], &Coordinate::new(22.0, -10.0)));
        assert_eq!(r.bulges[0], 0.0);
        assert!(
            (r.bulges[1] - quarter).abs() < 1e-6,
            "bulge {}",
            r.bulges[1]
        );
    }

    #[test]
    fn bulge_offset_closed_triangle_with_one_arc() {
        // Closed triangle where one edge is an arc.
        let verts = vec![
            Coordinate::new(0.0, 0.0),
            Coordinate::new(10.0, 0.0),
            Coordinate::new(5.0, 8.0),
        ];
        let bulges = vec![0.0, 0.0, 0.5]; // third edge is an arc
        let result = offset_polyline_with_bulges(&verts, &bulges, true, 1.0).unwrap();
        assert_eq!(result.vertices.len(), 3);
        assert_eq!(result.bulges.len(), 3);
        // First two edges should be straight (bulge = 0).
        assert!(result.bulges[0].abs() < 1e-6);
        assert!(result.bulges[1].abs() < 1e-6);
        // Third edge should retain a non-zero bulge.
        assert!(result.bulges[2].abs() > 0.01);
    }

    #[test]
    fn bulge_offset_too_few_vertices_returns_none() {
        let verts = vec![Coordinate::new(0.0, 0.0)];
        let result = offset_polyline_with_bulges(&verts, &[], false, 1.0);
        assert!(result.is_none());
    }

    // -----------------------------------------------------------------
    // offset_polyline_with_bulges
    // -----------------------------------------------------------------

    fn arc_of(r: &OffsetPolylineResult, i: usize) -> crate::segment::ArcSeg {
        let n = r.vertices.len();
        crate::segment::bulge_to_arc(r.vertices[i], r.vertices[(i + 1) % n], r.bulges[i])
            .expect("arc segment")
    }

    fn slot(bulge: f64) -> (Vec<Coordinate>, Vec<f64>) {
        (
            vec![
                Coordinate::new(200.0, 0.0),
                Coordinate::new(300.0, 0.0),
                Coordinate::new(300.0, 60.0),
                Coordinate::new(200.0, 60.0),
            ],
            vec![0.0, 0.0, bulge, 0.0],
        )
    }

    #[test]
    fn closed_polyline_arc_offsets_concentrically() {
        let (v, b) = slot(0.5);
        let src = crate::segment::bulge_to_arc(v[2], v[3], 0.5).unwrap();
        for (dist, radius) in [(5.0, src.radius - 5.0), (-5.0, src.radius + 5.0)] {
            let r = offset_polyline_with_bulges(&v, &b, true, dist).unwrap();
            assert_eq!(r.vertices.len(), 4);
            let a = arc_of(&r, 2);
            assert!(coord_eq(&a.center, &src.center), "{:?}", a.center);
            assert!((a.radius - radius).abs() < 1e-9, "{}", a.radius);
            // Vertex i stays paired with input vertex i.
            let d = dist.signum() * 5.0;
            assert!(approx_eq(r.vertices[0].x(), 200.0 + d));
            assert!(approx_eq(r.vertices[0].y(), d));
        }
    }

    #[test]
    fn closed_polyline_negative_bulge_offsets_concentrically() {
        let (v, b) = slot(-0.5);
        let src = crate::segment::bulge_to_arc(v[2], v[3], -0.5).unwrap();
        for (dist, radius) in [(5.0, src.radius + 5.0), (-5.0, src.radius - 5.0)] {
            let r = offset_polyline_with_bulges(&v, &b, true, dist).unwrap();
            let a = arc_of(&r, 2);
            assert!(coord_eq(&a.center, &src.center), "{:?}", a.center);
            assert!((a.radius - radius).abs() < 1e-9, "{}", a.radius);
            assert!(a.sweep < 0.0);
        }
    }
}
