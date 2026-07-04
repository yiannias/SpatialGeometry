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

pub use intersection::*;

pub use coordinate::Coordinate;
pub use vector::Vector2;
pub use area::Area;
pub use bezier::{Bezier, BezierCubic};
pub use distance::*;
pub use math::*;
pub use polygon::*;
pub use transform::Transform2D;

#[cfg(test)]
mod tests;
