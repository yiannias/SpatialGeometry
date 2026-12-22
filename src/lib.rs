//! Geometry primitives for SpatialDrawingBoard.
//!
//! Uses `glam` for vector math and provides CAD-specific types
//! like `Coordinate`, `Area`, and `Bezier` curves.

pub mod angle_snap;
pub mod area;
pub mod bezier;
pub mod collinear;
pub mod concentric;
pub mod coordinate;
pub mod distance;
pub mod fillet;
pub mod fit_spline;
mod grouping;
pub mod intersection;
pub mod math;
pub mod offset;
pub mod plane;
pub mod polygon;
pub mod region;
pub mod segment;
pub mod simplify;
pub mod snap;
pub mod spline;
pub mod symbols;
pub mod transform;
pub mod trim;
pub mod trim_remove;
pub mod vector;

pub use intersection::*;

pub use angle_snap::{angular_distance, soft_snap_angle};
pub use area::Area;
pub use bezier::{Bezier, BezierCubic};
pub use collinear::{CollinearGroup, collinear_groups};
pub use concentric::{ArcGroup, concentric_arc_groups};
pub use coordinate::Coordinate;
pub use distance::*;
pub use fillet::{ChamferResult, FilletResult, chamfer_lines, fillet_lines};
pub use math::*;
pub use offset::{
    OffsetPolylineResult, offset_arc, offset_circle, offset_construction_line, offset_line,
    offset_polyline_vertices, offset_polyline_with_bulges,
};
pub use plane::PlaneFrame;
pub use polygon::*;
pub use simplify::simplify_polyline;
pub use spline::{SAMPLES_PER_SPAN, sample_bspline, sample_nurbs};
pub use transform::Transform2D;
pub use trim::{
    Boundary, angle_in_arc_range, arc_boundary_intersections, circle_boundary_intersections_raw,
    extend_arc, extend_arc_multi, extend_line, extend_line_multi, line_boundary_intersections,
    trim_arc, trim_line,
};
pub use trim_remove::{ArcTrim, LineTrim, trim_arc_remove, trim_circle_remove, trim_line_remove};
pub use vector::Vector2;

#[cfg(test)]
mod tests;
