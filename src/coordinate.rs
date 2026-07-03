use glam::DVec2;
use std::ops::{Add, Sub, Mul, Div, Neg};

/// A 2D coordinate using `f64` precision.
///
/// This is the fundamental position type in SpatialDrawingBoard.
/// It wraps `glam::DVec2` and adds CAD-specific methods.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Coordinate {
    pub inner: DVec2,
}

impl Coordinate {
    pub fn new(x: f64, y: f64) -> Self {
        Self { inner: DVec2::new(x, y) }
    }

    pub fn x(&self) -> f64 { self.inner.x }
    pub fn y(&self) -> f64 { self.inner.y }

    /// Distance to another coordinate.
    pub fn distance_to(&self, other: &Coordinate) -> f64 {
        self.inner.distance(other.inner)
    }

    /// Angle from this coordinate to another, in radians.
    pub fn angle_to(&self, other: &Coordinate) -> f64 {
        (other.y() - self.y()).atan2(other.x() - self.x())
    }

    /// Linear interpolation between two coordinates.
    pub fn lerp(&self, other: &Coordinate, t: f64) -> Coordinate {
        Coordinate { inner: self.inner.lerp(other.inner, t) }
    }

    /// Midpoint between two coordinates.
    pub fn midpoint(&self, other: &Coordinate) -> Coordinate {
        Coordinate { inner: (self.inner + other.inner) * 0.5 }
    }

    /// Rotate this coordinate around a center point by an angle in radians.
    pub fn rotate_around(&self, center: &Coordinate, angle: f64) -> Coordinate {
        let offset = self.inner - center.inner;
        let rotated = DVec2::new(
            offset.x * angle.cos() - offset.y * angle.sin(),
            offset.x * angle.sin() + offset.y * angle.cos(),
        );
        Coordinate { inner: center.inner + rotated }
    }

    /// Scale this coordinate relative to a center point.
    pub fn scale_around(&self, center: &Coordinate, scale: f64) -> Coordinate {
        let offset = self.inner - center.inner;
        Coordinate { inner: center.inner + offset * scale }
    }

    /// Translate by a delta.
    pub fn translate(&self, dx: f64, dy: f64) -> Coordinate {
        Coordinate { inner: self.inner + DVec2::new(dx, dy) }
    }
}

impl Add for Coordinate {
    type Output = Self;
    fn add(self, rhs: Self) -> Self::Output {
        Coordinate { inner: self.inner + rhs.inner }
    }
}

impl Sub for Coordinate {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self::Output {
        Coordinate { inner: self.inner - rhs.inner }
    }
}

impl Mul<f64> for Coordinate {
    type Output = Self;
    fn mul(self, rhs: f64) -> Self::Output {
        Coordinate { inner: self.inner * rhs }
    }
}

impl Div<f64> for Coordinate {
    type Output = Self;
    fn div(self, rhs: f64) -> Self::Output {
        Coordinate { inner: self.inner / rhs }
    }
}

impl Neg for Coordinate {
    type Output = Self;
    fn neg(self) -> Self::Output {
        Coordinate { inner: -self.inner }
    }
}
