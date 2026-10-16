use glam::DVec2;
use std::ops::{Add, Div, Mul, Neg, Sub};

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
        Self {
            inner: DVec2::new(x, y),
        }
    }

    pub fn x(&self) -> f64 {
        self.inner.x
    }
    pub fn y(&self) -> f64 {
        self.inner.y
    }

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
        Coordinate {
            inner: self.inner.lerp(other.inner, t),
        }
    }

    /// Midpoint between two coordinates.
    pub fn midpoint(&self, other: &Coordinate) -> Coordinate {
        Coordinate {
            inner: (self.inner + other.inner) * 0.5,
        }
    }

    /// Rotate this coordinate around a center point by an angle in radians.
    pub fn rotate_around(&self, center: &Coordinate, angle: f64) -> Coordinate {
        let offset = self.inner - center.inner;
        let rotated = DVec2::new(
            offset.x * angle.cos() - offset.y * angle.sin(),
            offset.x * angle.sin() + offset.y * angle.cos(),
        );
        Coordinate {
            inner: center.inner + rotated,
        }
    }

    /// Scale this coordinate relative to a center point.
    pub fn scale_around(&self, center: &Coordinate, scale: f64) -> Coordinate {
        let offset = self.inner - center.inner;
        Coordinate {
            inner: center.inner + offset * scale,
        }
    }

    /// Translate by a delta.
    pub fn translate(&self, dx: f64, dy: f64) -> Coordinate {
        Coordinate {
            inner: self.inner + DVec2::new(dx, dy),
        }
    }

    pub fn angle(&self) -> f64 {
        self.inner.y.atan2(self.inner.x)
    }

    pub fn squared(&self) -> f64 {
        self.inner.length_squared()
    }

    pub fn dot(&self, other: &Coordinate) -> f64 {
        self.inner.dot(other.inner)
    }

    pub fn norm(&self) -> Coordinate {
        Coordinate {
            inner: self.inner.normalize(),
        }
    }

    pub fn norm_to(&self, length: f64) -> Coordinate {
        Coordinate {
            inner: self.inner.normalize() * length,
        }
    }

    pub fn flip_xy(&self) -> Coordinate {
        Coordinate::new(self.inner.y, self.inner.x)
    }

    pub fn rotate(&self, angle: f64) -> Coordinate {
        let (sin, cos) = angle.sin_cos();
        Coordinate::new(
            self.inner.x * cos - self.inner.y * sin,
            self.inner.x * sin + self.inner.y * cos,
        )
    }

    pub fn perp(&self) -> Coordinate {
        Coordinate::new(-self.inner.y, self.inner.x)
    }

    pub fn move_toward(&self, direction: f64, distance: f64) -> Coordinate {
        let (sin, cos) = direction.sin_cos();
        Coordinate::new(self.inner.x + cos * distance, self.inner.y + sin * distance)
    }

    pub fn move_to(&self, target: &Coordinate, distance: f64) -> Coordinate {
        let dx = target.inner.x - self.inner.x;
        let dy = target.inner.y - self.inner.y;
        let len = (dx * dx + dy * dy).sqrt();
        if len < 1e-15 {
            return *self;
        }
        let t = (distance / len).min(1.0);
        Coordinate::new(self.inner.x + dx * t, self.inner.y + dy * t)
    }

    pub fn mirror(&self, axis1: &Coordinate, axis2: &Coordinate) -> Coordinate {
        let dx = axis2.inner.x - axis1.inner.x;
        let dy = axis2.inner.y - axis1.inner.y;
        let len2 = dx * dx + dy * dy;
        if len2 < 1e-15 {
            return *self;
        }
        let dot = (self.inner.x - axis1.inner.x) * dx + (self.inner.y - axis1.inner.y) * dy;
        let t = dot / len2;
        let px = axis1.inner.x + t * dx;
        let py = axis1.inner.y + t * dy;
        Coordinate::new(2.0 * px - self.inner.x, 2.0 * py - self.inner.y)
    }

    pub fn transform2d(&self, xx: f64, yx: f64, xy: f64, yy: f64, x0: f64, y0: f64) -> Coordinate {
        Coordinate::new(
            xx * self.inner.x + xy * self.inner.y + x0,
            yx * self.inner.x + yy * self.inner.y + y0,
        )
    }
}

impl Add for Coordinate {
    type Output = Self;
    fn add(self, rhs: Self) -> Self::Output {
        Coordinate {
            inner: self.inner + rhs.inner,
        }
    }
}

impl Sub for Coordinate {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self::Output {
        Coordinate {
            inner: self.inner - rhs.inner,
        }
    }
}

impl Mul<f64> for Coordinate {
    type Output = Self;
    fn mul(self, rhs: f64) -> Self::Output {
        Coordinate {
            inner: self.inner * rhs,
        }
    }
}

impl Div<f64> for Coordinate {
    type Output = Self;
    fn div(self, rhs: f64) -> Self::Output {
        Coordinate {
            inner: self.inner / rhs,
        }
    }
}

impl Neg for Coordinate {
    type Output = Self;
    fn neg(self) -> Self::Output {
        Coordinate { inner: -self.inner }
    }
}

/// Lossless conversions with the shared kit's `Coordinate` (the kit never
/// depends on `sdb_*`, so the impls live here).
impl From<spatial_hatch_kit::model::Coordinate> for Coordinate {
    fn from(c: spatial_hatch_kit::model::Coordinate) -> Self {
        Coordinate::new(c.x(), c.y())
    }
}

impl From<Coordinate> for spatial_hatch_kit::model::Coordinate {
    fn from(c: Coordinate) -> Self {
        spatial_hatch_kit::model::Coordinate::new(c.x(), c.y())
    }
}

#[cfg(test)]
mod kit_tests {
    use super::*;
    use spatial_hatch_kit::model::Coordinate as KitCoordinate;

    #[test]
    fn kit_coordinate_round_trip_is_bit_exact() {
        for (x, y) in [(0.1 + 0.2, -0.0), (f64::MIN_POSITIVE, 1e300)] {
            let sdb = Coordinate::new(x, y);
            let kit: KitCoordinate = sdb.into();
            assert_eq!(kit.x().to_bits(), x.to_bits());
            assert_eq!(kit.y().to_bits(), y.to_bits());
            let back: Coordinate = kit.into();
            assert_eq!(back.x().to_bits(), x.to_bits());
            assert_eq!(back.y().to_bits(), y.to_bits());
            let from_kit: Coordinate = KitCoordinate::new(x, y).into();
            assert_eq!(from_kit.x().to_bits(), x.to_bits());
            assert_eq!(from_kit.y().to_bits(), y.to_bits());
        }
    }
}
