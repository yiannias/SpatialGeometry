use super::Coordinate;

/// A quadratic Bezier curve (3 control points).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bezier {
    pub p0: Coordinate,
    pub p1: Coordinate,
    pub p2: Coordinate,
}

impl Bezier {
    pub fn new(p0: Coordinate, p1: Coordinate, p2: Coordinate) -> Self {
        Self { p0, p1, p2 }
    }

    /// Evaluate the curve at parameter t (0..1).
    pub fn at(&self, t: f64) -> Coordinate {
        let one_t = 1.0 - t;
        self.p0 * (one_t * one_t)
            + self.p1 * (2.0 * one_t * t)
            + self.p2 * (t * t)
    }

    /// Approximate bounding box by sampling.
    pub fn bounding_box(&self, samples: usize) -> super::Area {
        let mut area = super::Area::from_point(self.p0);
        for i in 0..=samples {
            let t = i as f64 / samples as f64;
            area = area.merge_point(&self.at(t));
        }
        area
    }
}

/// A cubic Bezier curve (4 control points).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BezierCubic {
    pub p0: Coordinate,
    pub p1: Coordinate,
    pub p2: Coordinate,
    pub p3: Coordinate,
}

impl BezierCubic {
    pub fn new(p0: Coordinate, p1: Coordinate, p2: Coordinate, p3: Coordinate) -> Self {
        Self { p0, p1, p2, p3 }
    }

    pub fn at(&self, t: f64) -> Coordinate {
        let one_t = 1.0 - t;
        let one_t2 = one_t * one_t;
        let t2 = t * t;
        self.p0 * (one_t2 * one_t)
            + self.p1 * (3.0 * one_t2 * t)
            + self.p2 * (3.0 * one_t * t2)
            + self.p3 * (t2 * t)
    }
}
