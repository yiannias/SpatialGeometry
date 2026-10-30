//! Boundary/region detection for the interactive FILL tool.
//!
//! Given a pile of plain curves (lines, arcs, circles, ellipses, polylines,
//! flattened splines) this module finds the closed *face* of the planar
//! arrangement those curves form -- either the smallest face containing a
//! pick point, or the face implied by a user's selection. It is the
//! geometry engine only: callers extract [`BoundaryCurve`]s from ECS
//! entities (already in world space, groups/blocks already flattened) and
//! turn a [`Region`] back into a `FillPattern2D` boundary. Wiring the
//! interactive tool itself is a later task.
//!
//! # Fuzzy closure
//!
//! CAD geometry is never pixel-perfect: two lines meant to meet at a corner
//! usually have a hairline gap or a tiny overshoot. "Closed" here means
//! "closed to within `tol`", a **world-space** distance the caller derives
//! from the current view (`0.5 * world_units_per_pixel` is the rule of
//! thumb -- half an on-screen pixel). Endpoints within `tol` of each other
//! are merged, and an endpoint landing within `tol` of another segment's
//! *interior* splits that segment there (a T-junction/near-miss), so a
//! drawing that reads as closed on screen behaves as closed here too.
//!
//! # Algorithm
//!
//! 1. **Flatten** every curve to a polyline within `tol / 2` sagitta, so
//!    the flattened boundary never drifts more than half the closure
//!    tolerance from the true curve.
//! 2. **Snap** all segment endpoints within `tol` into vertex clusters
//!    (grid-hashed union-find), then **split** segments at near-miss
//!    T-junctions and genuine crossings (grid-accelerated pairwise
//!    intersection, not `O(n^2)`), merging collinear overlaps as they're
//!    found.
//! 3. **Trace faces** of the resulting planar graph by walking, at each
//!    vertex, to the next edge in angular order (the standard
//!    "rightmost turn" planar-face-tracing rule) -- this yields every
//!    bounded face plus the unbounded one(s), which are discarded by their
//!    (negative) signed area.
//! 4. Point mode picks the smallest bounded face containing the point;
//!    selection mode either recognizes a single closed input, chains open
//!    curves end-to-end, or falls back to the arrangement's bounded
//!    face(s).
//!
//! # Parallelization (ADR 0015)
//!
//! The per-grid-cell candidate-pair intersection test (`intersect_grid`,
//! below) is naturally partitionable: each grid cell's candidate pairs are
//! independent of every other cell's, with no shared mutable state (each
//! cell only ever writes splits for the segments whose bounding box
//! touches that cell, and a segment can be touched by several cells, but
//! each write is append-only to that segment's own split-point list, so
//! merging is a associative concat rather than a data race). `rayon` is
//! **not** a workspace dependency today (checked all `Cargo.toml`s), so
//! this ships sequential (`cells.iter()`), but the per-cell closure takes
//! no `&mut` captures and returns its results rather than mutating shared
//! state -- swapping `cells.iter()` for `cells.par_iter()` plus adding
//! `rayon` to `sdb_geometry/Cargo.toml` is the entire change needed later.
//! Point-mode queries additionally restrict face tracing to the connected
//! component(s) of the arrangement whose bounding box contains the pick
//! point (see `connected_components` + the filter in
//! `find_region_at_point`), so a large drawing is not fully processed on
//! every click -- this is a data-size reduction, not a threading one, and
//! stands on its own regardless of the rayon question above.
//!
//! # Deferred
//!
//! - **True arc boundaries:** every curve is flattened to straight
//!   segments before any topology work happens, so a returned `Region`'s
//!   loops are always polygons, never arcs/ellipses. This matches
//!   `FillPattern2D::boundaries`, which is already polygon-only.

use crate::coordinate::Coordinate;
use crate::math::approx_zero;
use crate::polygon::{is_point_in_polygon, signed_area};
use std::collections::HashMap;

// ---------------------------------------------------------------------
// Input types
// ---------------------------------------------------------------------

/// One piece of boundary geometry, already in world coordinates.
///
/// `source` is an opaque index the caller assigns (typically an index into
/// its own entity list); it is never interpreted here, only threaded
/// through into [`Region::sources`] so the caller can map a result back to
/// the entities that bound it.
#[derive(Debug, Clone)]
pub struct BoundaryCurve {
    pub geometry: BoundaryGeometry,
    pub source: usize,
}

/// The supported curve kinds. Arcs use the same
/// center/radius/start_angle/end_angle/is_ccw convention as
/// [`crate::trim`]'s arc helpers (radians, standard `atan2` frame).
#[derive(Debug, Clone, PartialEq)]
pub enum BoundaryGeometry {
    Line {
        a: Coordinate,
        b: Coordinate,
    },
    Arc {
        center: Coordinate,
        radius: f64,
        start_angle: f64,
        end_angle: f64,
        is_ccw: bool,
    },
    Circle {
        center: Coordinate,
        radius: f64,
    },
    /// Matches `Ellipse2D`'s convention: `major_p` is an absolute world
    /// point (the 0-parameter point), not an offset from `center`; the
    /// rotation is implied by `major_p - center`. `param_range` is
    /// `(start, end)` parametric angle in the ellipse's own frame; `None`
    /// means a full ellipse.
    Ellipse {
        center: Coordinate,
        major_p: Coordinate,
        minor_radius: f64,
        param_range: Option<(f64, f64)>,
    },
    /// A polyline, matching `Polyline2D`'s bulge convention: `bulges[i]` is
    /// `tan(quarter-arc-angle)` for the segment from `points[i]` to
    /// `points[i + 1]` (or, if `closed`, the closing segment after the
    /// last point); `0.0` or an empty `bulges` means straight. Positive
    /// bulge sweeps CCW.
    Polyline {
        points: Vec<Coordinate>,
        bulges: Vec<f64>,
        closed: bool,
    },
    /// A spline given pre-flattened by the caller (the crate's spline
    /// evaluation lives in `spline.rs`/`bezier.rs`; region detection just
    /// needs the resulting polyline).
    Spline {
        points: Vec<Coordinate>,
    },
}

// ---------------------------------------------------------------------
// Output types
// ---------------------------------------------------------------------

/// A closed face of the arrangement, flattened to a polygon.
///
/// `outer` is wound counter-clockwise and every hole clockwise, compatible
/// with `FillPattern2D::boundaries` (first loop = outer, later loops = holes).
/// `sources` lists (deduplicated, unspecified order) every input curve's
/// `source` that contributed an edge to the outer boundary or a reported hole.
#[derive(Debug, Clone, PartialEq)]
pub struct Region {
    pub outer: Vec<Coordinate>,
    pub holes: Vec<Vec<Coordinate>>,
    pub sources: Vec<usize>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum RegionError {
    /// No bounded face of the arrangement contains the pick point.
    /// `nearest_gap` carries the open-chain endpoint closest to closing --
    /// its world-space position and the world-space size of the gap --
    /// when the arrangement has any dangling endpoints at all. Both values
    /// are plain world-space data for the caller to draw with (e.g. circle
    /// the gap on the canvas) and format in the project's display units;
    /// nothing here formats a message or reasons about pixels.
    NoClosedRegion {
        nearest_gap: Option<(Coordinate, f64)>,
    },
    /// Selection mode: the selected curves don't form a single closed
    /// loop. `gaps` lists the dangling endpoint(s) found.
    SelectionNotClosed { gaps: Vec<Coordinate> },
    /// No curves were given at all.
    Empty,
}

// ---------------------------------------------------------------------
// Flattening
// ---------------------------------------------------------------------

/// A flattened, still-open-or-closed polyline traced back to one input
/// curve.
struct FlatChain {
    points: Vec<Coordinate>,
    closed: bool,
    source: usize,
}

/// Flatten a source in its own coordinate frame before applying a general
/// placement transform. Callers scale tolerance by the transform's norm so
/// nested/non-uniform Link placements retain world-space closure precision.
pub fn flatten_boundary_curve(curve: &BoundaryCurve, chord_tol: f64) -> (Vec<Coordinate>, bool) {
    let chain = flatten_curve(curve, chord_tol);
    (chain.points, chain.closed)
}

/// Segment count for a circular arc of `radius` sweeping `sweep` (>= 0)
/// radians, such that the sagitta of each sub-arc stays within
/// `chord_tol`. Capped so a huge circle at a tiny tolerance can't blow up
/// segment counts without bound.
fn arc_segment_count(radius: f64, sweep: f64, chord_tol: f64) -> usize {
    const MIN_SEGMENTS: usize = 4;
    const MAX_SEGMENTS: usize = 4096;
    if radius <= 1e-12 || sweep <= 0.0 {
        return MIN_SEGMENTS;
    }
    let chord_tol = chord_tol.max(1e-9);
    // sagitta s = r(1 - cos(theta/2)) <= chord_tol  =>  theta <= 2*acos(1 - chord_tol/r)
    let ratio = (1.0 - chord_tol / radius).clamp(-1.0, 1.0);
    let max_theta = 2.0 * ratio.acos();
    let max_theta = if max_theta <= 1e-9 {
        // chord_tol >= radius: one segment's worth of sweep is already
        // within tolerance for any angle up to a full turn.
        sweep
    } else {
        max_theta
    };
    let n = (sweep / max_theta).ceil() as usize;
    n.clamp(MIN_SEGMENTS, MAX_SEGMENTS)
}

fn flatten_arc(
    center: Coordinate,
    radius: f64,
    start_angle: f64,
    end_angle: f64,
    is_ccw: bool,
    chord_tol: f64,
) -> Vec<Coordinate> {
    let full_sweep = signed_sweep(start_angle, end_angle, is_ccw);
    let n = arc_segment_count(radius, full_sweep.abs(), chord_tol);
    let dir = if is_ccw { 1.0 } else { -1.0 };
    (0..=n)
        .map(|i| {
            let t = i as f64 / n as f64;
            let angle = start_angle + dir * full_sweep.abs() * t;
            Coordinate::new(
                center.x() + radius * angle.cos(),
                center.y() + radius * angle.sin(),
            )
        })
        .collect()
}

/// Sweep from `start` to `end`, going CCW or CW, always >= 0, in
/// `(0, 2*PI]` (a full circle when start == end).
fn signed_sweep(start: f64, end: f64, is_ccw: bool) -> f64 {
    use std::f64::consts::TAU;
    let mut d = if is_ccw { end - start } else { start - end };
    d %= TAU;
    if d <= 1e-12 {
        d += TAU;
    }
    d
}

fn ellipse_point(
    center: &Coordinate,
    major_p: &Coordinate,
    minor_radius: f64,
    angle: f64,
) -> Coordinate {
    // Mirrors sdb_render::mesh::compute_ellipse_point's convention
    // (major_p absolute, rotation implied by major_p - center); duplicated
    // here rather than shared because sdb_render depends on sdb_geometry,
    // not the other way around.
    let axis = crate::vector::Vector2::from_points(center, major_p);
    let major_radius = axis.magnitude();
    if major_radius < 1e-14 {
        return *center;
    }
    let cos_rot = axis.x() / major_radius;
    let sin_rot = axis.y() / major_radius;
    let (sin_a, cos_a) = angle.sin_cos();
    let x = center.x() + major_radius * cos_a * cos_rot - minor_radius * sin_a * sin_rot;
    let y = center.y() + major_radius * cos_a * sin_rot + minor_radius * sin_a * cos_rot;
    Coordinate::new(x, y)
}

fn flatten_ellipse(
    center: Coordinate,
    major_p: Coordinate,
    minor_radius: f64,
    param_range: Option<(f64, f64)>,
    chord_tol: f64,
) -> Vec<Coordinate> {
    use std::f64::consts::TAU;
    let major_radius = center.distance_to(&major_p);
    let max_radius = major_radius.max(minor_radius);
    let (start, sweep) = match param_range {
        Some((s, e)) => {
            let mut sw = e - s;
            if sw <= 1e-12 {
                sw += TAU;
            }
            (s, sw)
        }
        None => (0.0, TAU),
    };
    let n = arc_segment_count(max_radius, sweep, chord_tol);
    (0..=n)
        .map(|i| {
            let t = i as f64 / n as f64;
            ellipse_point(&center, &major_p, minor_radius, start + sweep * t)
        })
        .collect()
}

/// Flattens a bulge-carrying polyline edge (vertex `a` -> `b`) into
/// sub-points (excluding `a`, including `b`), matching the DWG bulge
/// convention documented on `Polyline2D::bulges`.
fn flatten_bulge_edge(a: Coordinate, b: Coordinate, bulge: f64, chord_tol: f64) -> Vec<Coordinate> {
    if approx_zero(bulge, 1e-12) {
        return vec![b];
    }
    let chord = a.distance_to(&b);
    if chord < 1e-12 {
        return vec![b];
    }
    let is_ccw = bulge > 0.0;
    let sweep = 4.0 * bulge.abs().atan(); // included angle from the bulge definition
    let sweep = sweep.clamp(1e-9, std::f64::consts::TAU - 1e-9);
    let radius = chord / (2.0 * (sweep / 2.0).sin());
    // Midpoint offset from the chord to find the center.
    let mid = a.midpoint(&b);
    let dir = crate::vector::Vector2::from_points(&a, &b).normalize();
    let normal_sign = if is_ccw { -1.0 } else { 1.0 };
    let normal = Coordinate::new(-dir.y(), dir.x());
    let h = (radius * radius - (chord / 2.0) * (chord / 2.0))
        .max(0.0)
        .sqrt();
    let center = Coordinate::new(
        mid.x() + normal_sign * normal.x() * h,
        mid.y() + normal_sign * normal.y() * h,
    );
    let start_angle = center.angle_to(&a);
    let end_angle = center.angle_to(&b);
    let pts = flatten_arc(center, radius, start_angle, end_angle, is_ccw, chord_tol);
    // Drop the first point (== a already emitted by the caller).
    pts.into_iter().skip(1).collect()
}

fn flatten_curve(curve: &BoundaryCurve, chord_tol: f64) -> FlatChain {
    let source = curve.source;
    match &curve.geometry {
        BoundaryGeometry::Line { a, b } => FlatChain {
            points: vec![*a, *b],
            closed: false,
            source,
        },
        BoundaryGeometry::Arc {
            center,
            radius,
            start_angle,
            end_angle,
            is_ccw,
        } => FlatChain {
            points: flatten_arc(
                *center,
                *radius,
                *start_angle,
                *end_angle,
                *is_ccw,
                chord_tol,
            ),
            closed: false,
            source,
        },
        BoundaryGeometry::Circle { center, radius } => {
            let pts = flatten_arc(*center, *radius, 0.0, 0.0, true, chord_tol);
            FlatChain {
                points: pts,
                closed: true,
                source,
            }
        }
        BoundaryGeometry::Ellipse {
            center,
            major_p,
            minor_radius,
            param_range,
        } => {
            let closed = param_range.is_none();
            FlatChain {
                points: flatten_ellipse(*center, *major_p, *minor_radius, *param_range, chord_tol),
                closed,
                source,
            }
        }
        BoundaryGeometry::Polyline {
            points,
            bulges,
            closed,
        } => {
            let mut out = Vec::with_capacity(points.len());
            if points.is_empty() {
                return FlatChain {
                    points: out,
                    closed: *closed,
                    source,
                };
            }
            out.push(points[0]);
            let n = points.len();
            let edge_count = if *closed { n } else { n - 1 };
            for i in 0..edge_count {
                let a = points[i];
                let b = points[(i + 1) % n];
                let bulge = bulges.get(i).copied().unwrap_or(0.0);
                out.extend(flatten_bulge_edge(a, b, bulge, chord_tol));
            }
            FlatChain {
                points: out,
                closed: *closed,
                source,
            }
        }
        BoundaryGeometry::Spline { points } => FlatChain {
            points: points.clone(),
            closed: false,
            source,
        },
    }
}

// ---------------------------------------------------------------------
// Graph construction: vertex clustering, splitting, segment build
// ---------------------------------------------------------------------

#[derive(Debug, Clone, Copy)]
struct Segment {
    a: Coordinate,
    b: Coordinate,
    source: usize,
}

/// Grid-hashed union-find over segment endpoints, so two endpoints within
/// `tol` end up in the same cluster without an `O(n^2)` all-pairs scan.
struct VertexClusterer {
    tol: f64,
    cell: f64,
    buckets: HashMap<(i64, i64), Vec<usize>>,
    points: Vec<Coordinate>,
    parent: Vec<usize>,
}

impl VertexClusterer {
    fn new(tol: f64) -> Self {
        Self {
            tol,
            cell: tol.max(1e-9),
            buckets: HashMap::new(),
            points: Vec::new(),
            parent: Vec::new(),
        }
    }

    fn cell_of(&self, p: &Coordinate) -> (i64, i64) {
        (
            (p.x() / self.cell).floor() as i64,
            (p.y() / self.cell).floor() as i64,
        )
    }

    /// Inserts `p`, unioning it with any existing point within `tol`.
    /// Returns the index (in `points`) of the newly inserted point; use
    /// `find` to get its cluster representative.
    fn insert(&mut self, p: Coordinate) -> usize {
        let idx = self.points.len();
        self.points.push(p);
        self.parent.push(idx);
        let (cx, cy) = self.cell_of(&p);
        let mut to_union = Vec::new();
        for dx in -1..=1 {
            for dy in -1..=1 {
                if let Some(bucket) = self.buckets.get(&(cx + dx, cy + dy)) {
                    for &other in bucket {
                        if self.points[other].distance_to(&p) <= self.tol {
                            to_union.push(other);
                        }
                    }
                }
            }
        }
        for other in to_union {
            self.union(idx, other);
        }
        self.buckets.entry((cx, cy)).or_default().push(idx);
        idx
    }

    fn find(&mut self, i: usize) -> usize {
        if self.parent[i] != i {
            self.parent[i] = self.find(self.parent[i]);
        }
        self.parent[i]
    }

    fn union(&mut self, a: usize, b: usize) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra != rb {
            self.parent[ra] = rb;
        }
    }

    /// Cluster representative position for `idx` -- the centroid of every
    /// point unioned into its cluster (stable regardless of insertion
    /// order, and close to every member since all are mutually within a
    /// small multiple of `tol`).
    fn finalize(mut self) -> (Vec<usize>, Vec<Coordinate>) {
        let n = self.points.len();
        let mut roots = vec![0usize; n];
        for (i, root) in roots.iter_mut().enumerate() {
            *root = self.find(i);
        }
        let mut sums: HashMap<usize, (f64, f64, usize)> = HashMap::new();
        for (i, &root) in roots.iter().enumerate() {
            let e = sums.entry(root).or_insert((0.0, 0.0, 0));
            e.0 += self.points[i].x();
            e.1 += self.points[i].y();
            e.2 += 1;
        }
        let mut root_to_final: HashMap<usize, usize> = HashMap::new();
        let mut final_points = Vec::new();
        for (root, (sx, sy, count)) in &sums {
            let idx = final_points.len();
            final_points.push(Coordinate::new(sx / *count as f64, sy / *count as f64));
            root_to_final.insert(*root, idx);
        }
        let mapping: Vec<usize> = roots.iter().map(|r| root_to_final[r]).collect();
        (mapping, final_points)
    }
}

/// A planar graph built from the (already flattened) input curves: nodes
/// are clustered vertices, edges are the segments after splitting at
/// crossings and T-junctions.
struct Graph {
    nodes: Vec<Coordinate>,
    /// (node_a, node_b, sources contributing to this edge)
    edges: Vec<(usize, usize, Vec<usize>)>,
    /// adjacency[node] = list of (edge_index, other_node)
    adjacency: Vec<Vec<(usize, usize)>>,
}

/// A grid cell size for `build_graph`'s spatial hash: the bounding box's
/// diagonal divided by `sqrt(segment count)`, which keeps the average
/// number of segments per cell roughly constant as the drawing grows,
/// floored at a small multiple of `tol` (see call site).
fn adaptive_cell_size(raw: &[Segment], tol: f64) -> f64 {
    let floor = tol.max(1e-6) * 8.0;
    if raw.is_empty() {
        return floor;
    }
    let mut min = raw[0].a;
    let mut max = raw[0].a;
    for s in raw {
        for p in [s.a, s.b] {
            min = Coordinate::new(min.x().min(p.x()), min.y().min(p.y()));
            max = Coordinate::new(max.x().max(p.x()), max.y().max(p.y()));
        }
    }
    let diagonal = min.distance_to(&max);
    if diagonal < 1e-9 {
        return floor;
    }
    let target = diagonal / (raw.len() as f64).sqrt().max(1.0);
    target.max(floor)
}

fn build_graph(chains: &[FlatChain], tol: f64) -> Graph {
    // 1. Raw segments.
    let mut raw: Vec<Segment> = Vec::new();
    for chain in chains {
        let pts = &chain.points;
        if pts.len() < 2 {
            continue;
        }
        let n = pts.len();
        let edge_count = if chain.closed { n } else { n - 1 };
        for i in 0..edge_count {
            let a = pts[i];
            let b = pts[(i + 1) % n];
            if a.distance_to(&b) < 1e-12 {
                continue; // degenerate zero-length segment
            }
            raw.push(Segment {
                a,
                b,
                source: chain.source,
            });
        }
    }

    // 2. Cluster endpoints (also registers every raw endpoint so later
    //    T-junction splits snap onto existing clusters where possible).
    let mut clusterer = VertexClusterer::new(tol);
    let endpoint_ids: Vec<(usize, usize)> = raw
        .iter()
        .map(|s| (clusterer.insert(s.a), clusterer.insert(s.b)))
        .collect();

    // 3. Grid-accelerated candidate pairs for intersections + T-junctions.
    //    Cell size is adaptive: large enough that a typical segment's
    //    bounding box touches only a handful of cells (a fixed
    //    `tol`-scaled cell would make a long segment in a large drawing
    //    touch thousands of cells -- proportional to drawing size, not
    //    segment count, which defeats the point of the grid), but never
    //    smaller than a small multiple of `tol` so near-miss/T-junction
    //    detection isn't split across too many neighboring cells.
    let cell = adaptive_cell_size(&raw, tol);
    let mut cell_index: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
    let cell_of = |p: &Coordinate| -> (i64, i64) {
        ((p.x() / cell).floor() as i64, (p.y() / cell).floor() as i64)
    };
    for (i, s) in raw.iter().enumerate() {
        let (x0, y0) = cell_of(&s.a);
        let (x1, y1) = cell_of(&s.b);
        for cx in x0.min(x1)..=x0.max(x1) {
            for cy in y0.min(y1)..=y0.max(y1) {
                cell_index.entry((cx, cy)).or_default().push(i);
            }
        }
    }

    // Per-segment split parameters (t in [0,1] along a->b) plus the split
    // point itself (kept separately so a near-miss split can use a
    // slightly-off-line point without perturbing the intersection math).
    let mut splits: Vec<Vec<(f64, Coordinate)>> = vec![Vec::new(); raw.len()];

    let cells: Vec<&Vec<usize>> = cell_index.values().collect();
    // See module doc: this loop's body has no shared mutable state across
    // cells (each cell only touches the segments listed in it, and a
    // result is appended to that segment's own `splits` entry), so it is
    // written to be trivially swappable for `cells.par_iter()` once rayon
    // is available.
    for members in cells {
        for (ii, &i) in members.iter().enumerate() {
            for &j in &members[ii + 1..] {
                if i == j {
                    continue;
                }
                process_pair(&raw, i, j, tol, &mut splits);
            }
        }
    }

    // 4. Build final edges: split each raw segment at its collected
    //    parameters, snapping each resulting sub-endpoint into the vertex
    //    clusterer (so new split points introduced by intersections join
    //    the same fuzzy-closure clustering as the original endpoints).
    let mut edge_map: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (i, seg) in raw.iter().enumerate() {
        let mut ts: Vec<f64> = splits[i].iter().map(|(t, _)| *t).collect();
        ts.retain(|t| *t > 1e-9 && *t < 1.0 - 1e-9);
        ts.sort_by(|a, b| a.partial_cmp(b).unwrap());
        ts.dedup_by(|a, b| (*a - *b).abs() < 1e-9);

        let (start_id, end_id) = endpoint_ids[i];
        let mut prev_cluster = start_id;
        let mut prev_point = seg.a;
        for t in ts {
            let p = seg.a.lerp(&seg.b, t);
            let cid = clusterer.insert(p);
            push_edge(&mut edge_map, prev_cluster, cid, seg.source, prev_point, p);
            prev_cluster = cid;
            prev_point = p;
        }
        push_edge(
            &mut edge_map,
            prev_cluster,
            end_id,
            seg.source,
            prev_point,
            seg.b,
        );
    }

    let (mapping, node_points) = clusterer.finalize();

    let mut edges: Vec<(usize, usize, Vec<usize>)> = Vec::new();
    let mut dedup: HashMap<(usize, usize), usize> = HashMap::new();
    for ((a, b), sources) in edge_map {
        let na = mapping[a];
        let nb = mapping[b];
        if na == nb {
            continue; // collapsed to zero length by clustering
        }
        let key = if na < nb { (na, nb) } else { (nb, na) };
        if let Some(&idx) = dedup.get(&key) {
            for s in sources {
                if !edges[idx].2.contains(&s) {
                    edges[idx].2.push(s);
                }
            }
        } else {
            dedup.insert(key, edges.len());
            edges.push((na, nb, sources));
        }
    }

    let mut adjacency = vec![Vec::new(); node_points.len()];
    for (idx, (a, b, _)) in edges.iter().enumerate() {
        adjacency[*a].push((idx, *b));
        adjacency[*b].push((idx, *a));
    }

    Graph {
        nodes: node_points,
        edges,
        adjacency,
    }
}

fn push_edge(
    edge_map: &mut HashMap<(usize, usize), Vec<usize>>,
    a: usize,
    b: usize,
    source: usize,
    pa: Coordinate,
    pb: Coordinate,
) {
    if a == b || pa.distance_to(&pb) < 1e-12 {
        return;
    }
    let key = (a, b);
    edge_map.entry(key).or_default().push(source);
}

/// Finds split points between raw segments `i` and `j`: genuine crossings
/// (ordinary segment intersection), near-miss T-junctions (an endpoint of
/// one lying within `tol` of the other's interior), and collinear overlap
/// (the shared sub-range's interior endpoints, so overlapping collinear
/// segments end up sharing edges after dedup).
fn process_pair(
    raw: &[Segment],
    i: usize,
    j: usize,
    tol: f64,
    splits: &mut [Vec<(f64, Coordinate)>],
) {
    let (si, sj) = (raw[i], raw[j]);
    let dix = si.b.x() - si.a.x();
    let diy = si.b.y() - si.a.y();
    let djx = sj.b.x() - sj.a.x();
    let djy = sj.b.y() - sj.a.y();
    let denom = dix * djy - diy * djx;
    let len_i2 = dix * dix + diy * diy;
    let len_j2 = djx * djx + djy * djy;
    if len_i2 < 1e-20 || len_j2 < 1e-20 {
        return;
    }

    if !approx_zero(denom, 1e-10) {
        // Ordinary (possibly outside [0,1]) intersection; only record if
        // it lands within both segments (with `tol` slack, to catch
        // near-endpoint overshoot/undershoot cases that fuzzy closure
        // should still treat as touching).
        let t = ((sj.a.x() - si.a.x()) * djy - (sj.a.y() - si.a.y()) * djx) / denom;
        let u = ((sj.a.x() - si.a.x()) * diy - (sj.a.y() - si.a.y()) * dix) / denom;
        let len_i = len_i2.sqrt();
        let len_j = len_j2.sqrt();
        let slack_i = tol / len_i;
        let slack_j = tol / len_j;
        if t >= -slack_i && t <= 1.0 + slack_i && u >= -slack_j && u <= 1.0 + slack_j {
            let tc = t.clamp(0.0, 1.0);
            let uc = u.clamp(0.0, 1.0);
            let p = Coordinate::new(si.a.x() + tc * dix, si.a.y() + tc * diy);
            splits[i].push((tc, p));
            let pj = Coordinate::new(sj.a.x() + uc * djx, sj.a.y() + uc * djy);
            splits[j].push((uc, pj));
        }
        return;
    }

    // Parallel. Collinear overlap: split each at the other's interior
    // endpoints so the shared middle becomes identical edges after dedup.
    if approx_zero(cross_2d(si.a, si.b, sj.a), tol.max(1e-9) * len_i2.sqrt()) {
        let dir = Coordinate::new(dix / len_i2.sqrt(), diy / len_i2.sqrt());
        let param = |p: Coordinate| -> f64 {
            ((p.x() - si.a.x()) * dir.x() + (p.y() - si.a.y()) * dir.y()) / len_i2.sqrt()
        };
        for p in [sj.a, sj.b] {
            let t = param(p);
            if t > 1e-9 && t < 1.0 - 1e-9 {
                splits[i].push((t, si.a.lerp(&si.b, t)));
            }
        }
        for p in [si.a, si.b] {
            let dj = (djx * djx + djy * djy).sqrt();
            let t = ((p.x() - sj.a.x()) * djx + (p.y() - sj.a.y()) * djy) / (dj * dj);
            if t > 1e-9 && t < 1.0 - 1e-9 {
                splits[j].push((t, sj.a.lerp(&sj.b, t)));
            }
        }
        return;
    }

    // Parallel, not collinear, but possibly within `tol` (near-parallel
    // near-miss): fall through to endpoint-vs-segment T-junction checks
    // below, same as the general non-parallel case would if it had failed
    // the crossing test.
    t_junction(si, i, sj.a, tol, splits);
    t_junction(si, i, sj.b, tol, splits);
    t_junction(sj, j, si.a, tol, splits);
    t_junction(sj, j, si.b, tol, splits);
}

fn t_junction(
    seg: Segment,
    seg_idx: usize,
    p: Coordinate,
    tol: f64,
    splits: &mut [Vec<(f64, Coordinate)>],
) {
    let dx = seg.b.x() - seg.a.x();
    let dy = seg.b.y() - seg.a.y();
    let len2 = dx * dx + dy * dy;
    if len2 < 1e-20 {
        return;
    }
    let t = ((p.x() - seg.a.x()) * dx + (p.y() - seg.a.y()) * dy) / len2;
    if t <= 1e-9 || t >= 1.0 - 1e-9 {
        return;
    }
    let proj = Coordinate::new(seg.a.x() + t * dx, seg.a.y() + t * dy);
    if proj.distance_to(&p) <= tol {
        splits[seg_idx].push((t, p));
    }
}

fn cross_2d(a: Coordinate, b: Coordinate, c: Coordinate) -> f64 {
    (b.x() - a.x()) * (c.y() - a.y()) - (b.y() - a.y()) * (c.x() - a.x())
}

// ---------------------------------------------------------------------
// Dangling-edge trimming
// ---------------------------------------------------------------------

/// Removes degree-1 (dangling) chains iteratively, returning the trimmed
/// edge-liveness mask and the set of dangling endpoints found (useful for
/// `RegionError` reporting before they're stripped).
fn trim_dangling(graph: &Graph) -> (Vec<bool>, Vec<usize>) {
    let mut degree: Vec<usize> = graph.adjacency.iter().map(|a| a.len()).collect();
    let mut alive = vec![true; graph.edges.len()];
    let mut dangling_nodes = Vec::new();
    let mut queue: Vec<usize> = (0..degree.len()).filter(|&n| degree[n] == 1).collect();
    let mut seen_dangling = vec![false; graph.nodes.len()];
    for &n in &queue {
        if !seen_dangling[n] {
            seen_dangling[n] = true;
            dangling_nodes.push(n);
        }
    }
    while let Some(n) = queue.pop() {
        if degree[n] != 1 {
            continue;
        }
        for &(edge_idx, other) in &graph.adjacency[n] {
            if alive[edge_idx] {
                alive[edge_idx] = false;
                degree[n] = degree[n].saturating_sub(1);
                degree[other] = degree[other].saturating_sub(1);
                if degree[other] == 1 {
                    queue.push(other);
                    if !seen_dangling[other] {
                        seen_dangling[other] = true;
                        dangling_nodes.push(other);
                    }
                }
                break;
            }
        }
    }
    (alive, dangling_nodes)
}

// ---------------------------------------------------------------------
// Face tracing
// ---------------------------------------------------------------------

#[derive(Clone)]
struct Face {
    loop_nodes: Vec<usize>,
    area: f64, // signed; positive = bounded (CCW), negative/zero = unbounded side
    sources: Vec<usize>,
}

/// Traces every face of the planar graph restricted to `alive` edges,
/// using the standard "next edge in angular order" rule: arriving at `v`
/// via `u -> v`, the next half-edge in the same face is the one
/// immediately clockwise from the reverse direction `v -> u` among `v`'s
/// other edges.
fn trace_faces(graph: &Graph, alive: &[bool]) -> Vec<Face> {
    // directed half-edges: (edge_idx, from, to)
    let mut half_edges: Vec<(usize, usize, usize)> = Vec::new();
    for (idx, &(a, b, _)) in graph.edges.iter().enumerate() {
        if !alive[idx] {
            continue;
        }
        half_edges.push((idx, a, b));
        half_edges.push((idx, b, a));
    }

    // For each node, its outgoing half-edges sorted by angle ascending.
    let mut by_node: Vec<Vec<usize>> = vec![Vec::new(); graph.nodes.len()];
    for (hidx, &(_, from, _)) in half_edges.iter().enumerate() {
        by_node[from].push(hidx);
    }
    for node_list in &mut by_node {
        node_list.sort_by(|&a, &b| {
            let angle = |h: usize| {
                let (_, from, to) = half_edges[h];
                graph.nodes[from].angle_to(&graph.nodes[to])
            };
            angle(a).partial_cmp(&angle(b)).unwrap()
        });
    }
    // position of each half-edge within its from-node's sorted list
    let mut pos_in_node: Vec<usize> = vec![0; half_edges.len()];
    for list in &by_node {
        for (pos, &h) in list.iter().enumerate() {
            pos_in_node[h] = pos;
        }
    }
    // the reverse half-edge index of each half-edge
    let mut reverse_of: HashMap<(usize, usize), usize> = HashMap::new();
    for (hidx, &(_, from, to)) in half_edges.iter().enumerate() {
        reverse_of.insert((from, to), hidx);
    }

    let mut visited = vec![false; half_edges.len()];
    let mut faces = Vec::new();
    for start in 0..half_edges.len() {
        if visited[start] {
            continue;
        }
        let mut loop_nodes = Vec::new();
        let mut edge_indices = Vec::new();
        let mut cur = start;
        loop {
            if visited[cur] {
                break;
            }
            visited[cur] = true;
            let (edge_idx, from, to) = half_edges[cur];
            loop_nodes.push(from);
            edge_indices.push(edge_idx);
            // reverse of (from -> to) is (to -> from); next half-edge
            // leaves `to`, immediately clockwise from that reverse
            // direction.
            let rev = *reverse_of
                .get(&(to, from))
                .expect("reverse half-edge must exist");
            let list = &by_node[to];
            let rev_pos = pos_in_node[rev];
            let next_pos = (rev_pos + list.len() - 1) % list.len();
            cur = list[next_pos];
            if cur == start {
                break;
            }
        }
        if loop_nodes.len() < 3 {
            continue;
        }
        let coords: Vec<Coordinate> = loop_nodes.iter().map(|&n| graph.nodes[n]).collect();
        let area = signed_area(&coords);
        let mut sources = Vec::new();
        for &e in &edge_indices {
            for &s in &graph.edges[e].2 {
                if !sources.contains(&s) {
                    sources.push(s);
                }
            }
        }
        faces.push(Face {
            loop_nodes,
            area,
            sources,
        });
    }
    faces
}

fn face_to_region(graph: &Graph, face: &Face) -> Region {
    let mut coords: Vec<Coordinate> = face.loop_nodes.iter().map(|&n| graph.nodes[n]).collect();
    if signed_area(&coords) < 0.0 {
        coords.reverse();
    }
    Region {
        outer: coords,
        holes: Vec::new(),
        sources: face.sources.clone(),
    }
}

// ---------------------------------------------------------------------
// Connected components (point-mode pre-filter)
// ---------------------------------------------------------------------

fn connected_components(graph: &Graph) -> Vec<Vec<usize>> {
    let n = graph.nodes.len();
    let mut visited = vec![false; n];
    let mut components = Vec::new();
    for start in 0..n {
        if visited[start] {
            continue;
        }
        let mut stack = vec![start];
        let mut comp = Vec::new();
        visited[start] = true;
        while let Some(node) = stack.pop() {
            comp.push(node);
            for &(_, other) in &graph.adjacency[node] {
                if !visited[other] {
                    visited[other] = true;
                    stack.push(other);
                }
            }
        }
        components.push(comp);
    }
    components
}

fn component_bbox(graph: &Graph, comp: &[usize]) -> (Coordinate, Coordinate) {
    let mut min = graph.nodes[comp[0]];
    let mut max = graph.nodes[comp[0]];
    for &n in comp {
        let p = graph.nodes[n];
        min = Coordinate::new(min.x().min(p.x()), min.y().min(p.y()));
        max = Coordinate::new(max.x().max(p.x()), max.y().max(p.y()));
    }
    (min, max)
}

fn point_segment_distance(point: Coordinate, a: Coordinate, b: Coordinate) -> f64 {
    let dx = b.x() - a.x();
    let dy = b.y() - a.y();
    let len2 = dx * dx + dy * dy;
    if len2 <= 1e-24 {
        return point.distance_to(&a);
    }
    let t = (((point.x() - a.x()) * dx + (point.y() - a.y()) * dy) / len2).clamp(0.0, 1.0);
    point.distance_to(&Coordinate::new(a.x() + t * dx, a.y() + t * dy))
}

/// Only strict, top-level child loops are holes. A tolerance-wide boundary
/// margin prevents a loop that touches or nearly touches the outer rim from
/// being counted twice when the arrangement already represents that contact.
fn strictly_contains_loop(container: &[Coordinate], candidate: &[Coordinate], tol: f64) -> bool {
    candidate.iter().all(|p| {
        is_point_in_polygon(p, container)
            && container.iter().enumerate().all(|(i, a)| {
                point_segment_distance(*p, *a, container[(i + 1) % container.len()]) > tol
            })
    })
}

fn region_with_islands(mut region: Region, faces: &[Face], graph: &Graph, tol: f64) -> Region {
    let mut candidates: Vec<(Vec<Coordinate>, &Face)> = faces
        .iter()
        .filter(|face| face.area > 1e-12)
        .map(|face| {
            (
                face.loop_nodes
                    .iter()
                    .map(|&n| graph.nodes[n])
                    .collect::<Vec<Coordinate>>(),
                face,
            )
        })
        .filter(|(loop_points, _)| strictly_contains_loop(&region.outer, loop_points, tol))
        .collect();
    candidates.sort_by(|a, b| signed_area(&a.0).total_cmp(&signed_area(&b.0)));

    for i in 0..candidates.len() {
        let loop_points = &candidates[i].0;
        // A candidate nested inside another candidate is an island within an
        // island and is filled again, so only direct children become holes.
        let nested = candidates.iter().enumerate().any(|(j, (parent, _))| {
            i != j
                && signed_area(parent) > signed_area(loop_points) + tol * tol
                && is_point_in_polygon(&loop_points[0], parent)
        });
        if nested {
            continue;
        }
        let mut hole = loop_points.clone();
        if signed_area(&hole) > 0.0 {
            hole.reverse();
        }
        for &source in &candidates[i].1.sources {
            if !region.sources.contains(&source) {
                region.sources.push(source);
            }
        }
        region.holes.push(hole);
    }
    region
}

// ---------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------

/// Finds the smallest closed face of the arrangement of `curves` that
/// contains `point`. `tol` is a world-space distance -- see the module
/// doc's "Fuzzy closure" section for how to derive it from the view.
pub fn find_region_at_point(
    curves: &[BoundaryCurve],
    point: Coordinate,
    tol: f64,
) -> Result<Region, RegionError> {
    if curves.is_empty() {
        return Err(RegionError::Empty);
    }
    let tol = tol.max(1e-9);
    let chains: Vec<FlatChain> = curves.iter().map(|c| flatten_curve(c, tol / 2.0)).collect();
    let graph = build_graph(&chains, tol);
    if graph.nodes.is_empty() {
        return Err(RegionError::Empty);
    }

    // Pre-filter: only the connected component(s) whose bbox contains the
    // point can possibly bound it.
    let components = connected_components(&graph);
    let relevant: Vec<&Vec<usize>> = components
        .iter()
        .filter(|c| {
            let (min, max) = component_bbox(&graph, c);
            point.x() >= min.x() - tol
                && point.x() <= max.x() + tol
                && point.y() >= min.y() - tol
                && point.y() <= max.y() + tol
        })
        .collect();

    if relevant.is_empty() {
        return Err(nearest_gap_error(&graph, point));
    }

    let mut node_mask = vec![false; graph.nodes.len()];
    for comp in &relevant {
        for &n in comp.iter() {
            node_mask[n] = true;
        }
    }
    let (dangle_alive, _) = trim_dangling(&graph);
    let mut alive = dangle_alive.clone();
    for (idx, &(a, b, _)) in graph.edges.iter().enumerate() {
        if !node_mask[a] || !node_mask[b] {
            alive[idx] = false;
        }
    }

    let faces = trace_faces(&graph, &alive);
    let mut best: Option<&Face> = None;
    for face in &faces {
        if face.area <= 1e-12 {
            continue; // unbounded side
        }
        let coords: Vec<Coordinate> = face.loop_nodes.iter().map(|&n| graph.nodes[n]).collect();
        if !is_point_in_polygon(&point, &coords) {
            continue;
        }
        if best.map(|b| face.area < b.area).unwrap_or(true) {
            best = Some(face);
        }
    }

    match best {
        Some(face) => {
            let region = face_to_region(&graph, face);
            let (outer_min, outer_max) = polygon_bbox(&region.outer);
            // Include disconnected components that can be islands, while
            // keeping unrelated geometry elsewhere in a large drawing out
            // of the second face-tracing pass.
            let mut island_nodes = vec![false; graph.nodes.len()];
            for &n in &face.loop_nodes {
                island_nodes[n] = true;
            }
            for comp in &components {
                let (min, max) = component_bbox(&graph, comp);
                if min.x() >= outer_min.x() - tol
                    && max.x() <= outer_max.x() + tol
                    && min.y() >= outer_min.y() - tol
                    && max.y() <= outer_max.y() + tol
                {
                    for &n in comp {
                        island_nodes[n] = true;
                    }
                }
            }
            let mut island_alive = dangle_alive;
            for (idx, &(a, b, _)) in graph.edges.iter().enumerate() {
                island_alive[idx] &= island_nodes[a] && island_nodes[b];
            }
            let island_faces = trace_faces(&graph, &island_alive);
            let region = region_with_islands(region, &island_faces, &graph, tol);
            Ok(region)
        }
        None => Err(nearest_gap_error(&graph, point)),
    }
}

fn polygon_bbox(points: &[Coordinate]) -> (Coordinate, Coordinate) {
    let mut min = points[0];
    let mut max = points[0];
    for &p in &points[1..] {
        min = Coordinate::new(min.x().min(p.x()), min.y().min(p.y()));
        max = Coordinate::new(max.x().max(p.x()), max.y().max(p.y()));
    }
    (min, max)
}

fn nearest_gap_error(graph: &Graph, point: Coordinate) -> RegionError {
    let (_, dangling) = trim_dangling(graph);
    if dangling.is_empty() {
        return RegionError::NoClosedRegion { nearest_gap: None };
    }
    // Nearest dangling endpoint to the pick point, paired with the
    // distance to *its* nearest other dangling endpoint (the gap it would
    // need to close).
    let mut best: Option<(Coordinate, f64)> = None;
    let mut best_dist_to_point = f64::INFINITY;
    for &n in &dangling {
        let p = graph.nodes[n];
        let d_to_point = p.distance_to(&point);
        let mut nearest_other = f64::INFINITY;
        for &m in &dangling {
            if m == n {
                continue;
            }
            nearest_other = nearest_other.min(p.distance_to(&graph.nodes[m]));
        }
        let gap = if nearest_other.is_finite() {
            nearest_other
        } else {
            0.0
        };
        if d_to_point < best_dist_to_point {
            best_dist_to_point = d_to_point;
            best = Some((p, gap));
        }
    }
    RegionError::NoClosedRegion { nearest_gap: best }
}

/// Resolves a user selection of curves to a single closed region:
/// 1. a single closed input (closed polyline, circle, full ellipse) is
///    itself the region;
/// 2. curves chaining end-to-end (within `tol`) into one loop;
/// 3. otherwise, the arrangement's one bounded face, or the single outer
///    boundary of the union of its bounded faces.
pub fn find_region_from_selection(
    curves: &[BoundaryCurve],
    tol: f64,
) -> Result<Region, RegionError> {
    if curves.is_empty() {
        return Err(RegionError::Empty);
    }
    let tol = tol.max(1e-9);

    // Case 1: single closed curve.
    if curves.len() == 1 {
        let chain = flatten_curve(&curves[0], tol / 2.0);
        if chain.closed && chain.points.len() >= 3 {
            let mut coords = chain.points.clone();
            if coords.first() == coords.last() {
                coords.pop();
            }
            if signed_area(&coords) < 0.0 {
                coords.reverse();
            }
            return Ok(Region {
                outer: coords,
                holes: Vec::new(),
                sources: vec![chain.source],
            });
        }
    }

    let chains: Vec<FlatChain> = curves.iter().map(|c| flatten_curve(c, tol / 2.0)).collect();

    // Case 2: chain open curves end-to-end into a single loop.
    if let Some(region) = try_chain(&chains, tol) {
        return Ok(region);
    }

    // Case 3: arrangement fallback.
    let graph = build_graph(&chains, tol);
    if graph.nodes.is_empty() {
        return Err(RegionError::Empty);
    }
    let (alive, dangling) = trim_dangling(&graph);
    let faces = trace_faces(&graph, &alive);
    let bounded: Vec<&Face> = faces.iter().filter(|f| f.area > 1e-12).collect();

    if bounded.is_empty() {
        let gaps = dangling.iter().map(|&n| graph.nodes[n]).collect();
        return Err(RegionError::SelectionNotClosed { gaps });
    }
    if bounded.len() == 1 {
        return Ok(region_with_islands(
            face_to_region(&graph, bounded[0]),
            &bounded.iter().map(|f| (*f).clone()).collect::<Vec<_>>(),
            &graph,
            tol,
        ));
    }

    // Multiple bounded faces: check whether their union has a single
    // outer boundary. An edge borders the union's outside when it is used
    // by exactly one bounded face (shared internal edges between two
    // bounded faces are used by two).
    let mut edge_bounded_count = vec![0usize; graph.edges.len()];
    for face in &bounded {
        for w in face.loop_nodes.windows(2).chain(std::iter::once(
            [*face.loop_nodes.last().unwrap(), face.loop_nodes[0]].as_slice(),
        )) {
            if let Some(idx) = find_edge(&graph, w[0], w[1]) {
                edge_bounded_count[idx] += 1;
            }
        }
    }
    let boundary_alive: Vec<bool> = alive
        .iter()
        .zip(edge_bounded_count.iter())
        .map(|(&a, &c)| a && c == 1)
        .collect();
    let boundary_faces = trace_faces(&graph, &boundary_alive);
    let outer_loops: Vec<&Face> = boundary_faces.iter().filter(|f| f.area > 1e-12).collect();

    if outer_loops.len() == 1 {
        // Sources should cover every input curve, not just the ones on the
        // final outer rim, so callers see the whole selection accounted
        // for.
        let mut region = face_to_region(&graph, outer_loops[0]);
        for face in &bounded {
            for &s in &face.sources {
                if !region.sources.contains(&s) {
                    region.sources.push(s);
                }
            }
        }
        return Ok(region_with_islands(
            region,
            &bounded.iter().map(|f| (*f).clone()).collect::<Vec<_>>(),
            &graph,
            tol,
        ));
    }

    // Separate nested selections (an outer boundary plus disconnected
    // island loops) do not share graph edges, so the union-boundary pass
    // correctly sees multiple loops. Treat the largest loop as the selected
    // region when every other selected loop lies strictly inside it.
    if let Some(outer) = bounded
        .iter()
        .copied()
        .max_by(|a, b| a.area.total_cmp(&b.area))
    {
        let outer_points: Vec<Coordinate> =
            outer.loop_nodes.iter().map(|&n| graph.nodes[n]).collect();
        let all_nested = bounded.iter().copied().all(|face| {
            std::ptr::eq(face, outer) || {
                let points: Vec<Coordinate> =
                    face.loop_nodes.iter().map(|&n| graph.nodes[n]).collect();
                strictly_contains_loop(&outer_points, &points, tol)
            }
        });
        if all_nested {
            let mut region = face_to_region(&graph, outer);
            for face in &bounded {
                for &source in &face.sources {
                    if !region.sources.contains(&source) {
                        region.sources.push(source);
                    }
                }
            }
            return Ok(region_with_islands(
                region,
                &bounded.iter().map(|f| (*f).clone()).collect::<Vec<_>>(),
                &graph,
                tol,
            ));
        }
    }

    let gaps = dangling.iter().map(|&n| graph.nodes[n]).collect();
    Err(RegionError::SelectionNotClosed { gaps })
}

fn find_edge(graph: &Graph, a: usize, b: usize) -> Option<usize> {
    graph
        .edges
        .iter()
        .position(|&(ea, eb, _)| (ea == a && eb == b) || (ea == b && eb == a))
}

/// Attempts to chain every flattened curve end-to-end (endpoints matching
/// within `tol`) into one closed loop using every curve exactly once.
fn try_chain(chains: &[FlatChain], tol: f64) -> Option<Region> {
    if chains.len() < 2 {
        return None;
    }
    let mut remaining: Vec<&FlatChain> = chains.iter().collect();
    if remaining.iter().any(|c| c.points.len() < 2) {
        return None;
    }
    let first = remaining.remove(0);
    let mut loop_points = first.points.clone();
    let mut sources = vec![first.source];

    while !remaining.is_empty() {
        let tail = *loop_points.last().unwrap();
        let mut found = None;
        for (i, chain) in remaining.iter().enumerate() {
            let a = *chain.points.first().unwrap();
            let b = *chain.points.last().unwrap();
            if a.distance_to(&tail) <= tol {
                found = Some((i, chain.points.clone(), false));
                break;
            }
            if b.distance_to(&tail) <= tol {
                found = Some((i, chain.points.clone(), true));
                break;
            }
        }
        match found {
            Some((i, mut pts, reversed)) => {
                if reversed {
                    pts.reverse();
                }
                loop_points.extend(pts.into_iter().skip(1));
                sources.push(remaining[i].source);
                remaining.remove(i);
            }
            None => return None,
        }
    }

    let head = *loop_points.first().unwrap();
    let tail = *loop_points.last().unwrap();
    if head.distance_to(&tail) > tol {
        return None;
    }
    loop_points.pop();
    if loop_points.len() < 3 {
        return None;
    }
    if signed_area(&loop_points) < 0.0 {
        loop_points.reverse();
    }
    Some(Region {
        outer: loop_points,
        holes: Vec::new(),
        sources,
    })
}
