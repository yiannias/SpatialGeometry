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
        Self { inner: DVec2::new(x, y) }
    }

    pub fn from_points(start: &super::Coordinate, end: &super::Coordinate) -> Self {
        Self { inner: end.inner - start.inner }
    }

    pub fn x(&self) -> f64 { self.inner.x }
    pub fn y(&self) -> f64 { self.inner.y }

    pub fn magnitude(&self) -> f64 {
        self.inner.length()
    }

    pub fn normalize(&self) -> Self {
        Self { inner: self.inner.normalize() }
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
}
