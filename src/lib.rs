//! Geometry primitives for SpatialDrawingBoard.
//!
//! Uses `glam` for vector math and provides CAD-specific types
//! like `Coordinate`, `Area`, and `Bezier` curves.

pub mod coordinate;
pub mod vector;
pub mod area;
pub mod bezier;

pub use coordinate::Coordinate;
pub use vector::Vector2;
pub use area::Area;
pub use bezier::{Bezier, BezierCubic};

#[cfg(test)]
mod tests;
