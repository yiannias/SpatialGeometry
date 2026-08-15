use glam::DVec2;

/// A 2D vector for directional operations.
///
/// Distinct from `Coordinate` semantically: a vector has magnitude
/// and direction but no fixed position.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Vector2 {
    pub inner: DVec2,
}

impl Vector2 {
    pub fn new(x: f64, y: f64) -> Self {
        Self {
            inner: DVec2::new(x, y),
        }
    }

    pub fn from_points(start: &super::Coordinate, end: &super::Coordinate) -> Self {
        Self {
            inner: end.inner - start.inner,
        }
    }

    pub fn x(&self) -> f64 {
        self.inner.x
    }
    pub fn y(&self) -> f64 {
        self.inner.y
    }

    pub fn magnitude(&self) -> f64 {
        self.inner.length()
    }

    pub fn normalize(&self) -> Self {
        Self {
            inner: self.inner.normalize(),
        }
    }

    pub fn dot(&self, other: &Self) -> f64 {
        self.inner.dot(other.inner)
    }

    pub fn cross(&self, other: &Self) -> f64 {
        self.inner.perp_dot(other.inner)
    }

    pub fn angle(&self) -> f64 {
        self.y().atan2(self.x())
    }

    pub fn rotate(&self, angle: f64) -> Self {
        let cos_a = angle.cos();
        let sin_a = angle.sin();
        Self::new(
            self.x() * cos_a - self.y() * sin_a,
            self.x() * sin_a + self.y() * cos_a,
        )
    }

    pub fn is_parallel_to(&self, other: &Self, tolerance: f64) -> bool {
        self.cross(other).abs() < tolerance
    }

    pub fn squared(&self) -> f64 {
        self.inner.length_squared()
    }

    pub fn perp(&self) -> Vector2 {
        Vector2::new(-self.inner.y, self.inner.x)
    }

    pub fn project_onto(&self, other: &Vector2) -> Vector2 {
        let dot = self.inner.dot(other.inner);
        let len2 = other.inner.length_squared();
        if len2 < 1e-15 {
            return Vector2::new(0.0, 0.0);
        }
        let t = dot / len2;
        Vector2::new(other.inner.x * t, other.inner.y * t)
    }

    pub fn reject_onto(&self, other: &Vector2) -> Vector2 {
        let proj = self.project_onto(other);
        Vector2::new(self.inner.x - proj.inner.x, self.inner.y - proj.inner.y)
    }

    pub fn angle_to(&self, other: &Vector2) -> f64 {
        let dot = self.inner.dot(other.inner);
        let len = self.inner.length() * other.inner.length();
        if len < 1e-15 {
            return 0.0;
        }
        (dot / len).clamp(-1.0, 1.0).acos()
    }

    pub fn is_perpendicular_to(&self, other: &Vector2, tol: f64) -> bool {
        let dot = self.inner.dot(other.inner);
        dot.abs() < tol * self.inner.length() * other.inner.length()
    }
}
