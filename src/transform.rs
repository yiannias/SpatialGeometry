use super::{Coordinate, Vector2};
use glam::DAffine2;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Transform2D {
    inner: DAffine2,
}

impl Transform2D {
    pub fn identity() -> Self {
        Transform2D {
            inner: DAffine2::IDENTITY,
        }
    }

    pub fn translate(dx: f64, dy: f64) -> Self {
        Transform2D {
            inner: DAffine2::from_translation(glam::DVec2::new(dx, dy)),
        }
    }

    pub fn rotate(angle: f64) -> Self {
        Transform2D {
            inner: DAffine2::from_angle(angle),
        }
    }

    pub fn scale(sx: f64, sy: f64) -> Self {
        Transform2D {
            inner: DAffine2::from_scale(glam::DVec2::new(sx, sy)),
        }
    }

    pub fn uniform_scale(s: f64) -> Self {
        Transform2D::scale(s, s)
    }

    pub fn mirror(axis1: &Coordinate, axis2: &Coordinate) -> Self {
        let dx = axis2.x() - axis1.x();
        let dy = axis2.y() - axis1.y();
        let len2 = dx * dx + dy * dy;
        if len2 < 1e-15 {
            return Transform2D::identity();
        }
        let len = len2.sqrt();
        let ux = dx / len;
        let uy = dy / len;
        let xx = 2.0 * ux * ux - 1.0;
        let xy = 2.0 * ux * uy;
        let yy = 2.0 * uy * uy - 1.0;
        let tx = (1.0 - xx) * axis1.x() - xy * axis1.y();
        let ty = -xy * axis1.x() + (1.0 - yy) * axis1.y();
        Transform2D {
            inner: DAffine2::from_cols(
                glam::DVec2::new(xx, xy),
                glam::DVec2::new(xy, yy),
                glam::DVec2::new(tx, ty),
            ),
        }
    }

    pub fn then(&self, other: &Transform2D) -> Transform2D {
        Transform2D {
            inner: self.inner * other.inner,
        }
    }

    pub fn transform_point(&self, point: &Coordinate) -> Coordinate {
        Coordinate {
            inner: self.inner.transform_point2(point.inner),
        }
    }

    pub fn transform_vector(&self, vector: &Vector2) -> Vector2 {
        Vector2 {
            inner: self.inner.transform_vector2(vector.inner),
        }
    }

    pub fn inverse(&self) -> Option<Transform2D> {
        if self.inner.matrix2.determinant().abs() < 1e-15 {
            return None;
        }
        Some(Transform2D {
            inner: self.inner.inverse(),
        })
    }

    pub fn decompose(&self) -> (Coordinate, f64, (f64, f64)) {
        let (scale, rotation, translation) = self.inner.to_scale_angle_translation();
        let trans = Coordinate { inner: translation };
        let sx = scale.x;
        let sy = scale.y;
        (trans, rotation, (sx, sy))
    }
}
