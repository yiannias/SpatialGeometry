//! Geometry primitives for SpatialDrawingBoard.
//!
//! Uses `glam` for vector math and provides CAD-specific types
//! like `Coordinate`, `Area`, and `Bezier` curves.

pub mod coordinate;
pub mod vector;
pub mod area;
pub mod bezier;
pub mod math;
pub mod distance;
pub mod intersection;
pub mod polygon;
pub mod transform;
pub mod fillet;
pub mod trim;
pub mod spline;

pub use intersection::*;

pub use coordinate::Coordinate;
pub use vector::Vector2;
pub use area::Area;
pub use bezier::{Bezier, BezierCubic};
pub use distance::*;
pub use math::*;
pub use polygon::*;
pub use transform::Transform2D;
pub use fillet::{FilletResult, ChamferResult, fillet_lines, chamfer_lines};
pub use spline::{sample_bspline, SAMPLES_PER_SPAN};
pub use trim::{Boundary, angle_in_arc_range, line_boundary_intersections, arc_boundary_intersections, trim_line, extend_line, trim_arc, extend_arc};

#[cfg(test)]
mod tests;
