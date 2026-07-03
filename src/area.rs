use super::Coordinate;

/// An axis-aligned bounding box defined by minimum and maximum coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Area {
    pub min: Coordinate,
    pub max: Coordinate,
}

impl Area {
    pub fn new(min: Coordinate, max: Coordinate) -> Self {
        Self { min, max }
    }

    pub fn from_point(point: Coordinate) -> Self {
        Self { min: point, max: point }
    }

    pub fn width(&self) -> f64 {
        self.max.x() - self.min.x()
    }

    pub fn height(&self) -> f64 {
        self.max.y() - self.min.y()
    }

    pub fn center(&self) -> Coordinate {
        self.min.midpoint(&self.max)
    }

    pub fn is_empty(&self) -> bool {
        self.min.x() > self.max.x() || self.min.y() > self.max.y()
    }

    /// Expand this area to include another area.
    pub fn merge(&self, other: &Area) -> Area {
        Area {
            min: Coordinate::new(
                self.min.x().min(other.min.x()),
                self.min.y().min(other.min.y()),
            ),
            max: Coordinate::new(
                self.max.x().max(other.max.x()),
                self.max.y().max(other.max.y()),
            ),
        }
    }

    /// Expand this area to include a point.
    pub fn merge_point(&self, point: &Coordinate) -> Area {
        Area {
            min: Coordinate::new(
                self.min.x().min(point.x()),
                self.min.y().min(point.y()),
            ),
            max: Coordinate::new(
                self.max.x().max(point.x()),
                self.max.y().max(point.y()),
            ),
        }
    }

    pub fn contains(&self, point: &Coordinate) -> bool {
        point.x() >= self.min.x() && point.x() <= self.max.x()
            && point.y() >= self.min.y() && point.y() <= self.max.y()
    }

    pub fn intersects(&self, other: &Area) -> bool {
        self.min.x() <= other.max.x() && self.max.x() >= other.min.x()
            && self.min.y() <= other.max.y() && self.max.y() >= other.min.y()
    }
}
