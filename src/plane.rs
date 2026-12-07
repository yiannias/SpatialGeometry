//! A construction plane's frame in 3D (SDB TASK-838).
//!
//! A frame is an origin and two unit axes, `x_axis` and `y_axis`, with the
//! plane's normal `z_axis = x_axis × y_axis`, so the frame is right-handed and
//! Z-up by convention (the same convention SketchPad's planes use). This module
//! only does the frame math. It has no notion of a drawing's own rules: a 2D
//! app that draws only on Z = 0 applies that rule itself, with
//! [`PlaneFrame::is_flat_on_z0`].
//!
//! The constructors return `None` for input that cannot make a frame (points
//! in a line, a zero normal, a non-finite value), so a caller never holds a
//! degenerate frame.

use glam::{DAffine3, DQuat, DVec3};

/// A plane as an origin and two perpendicular unit axes. Build one with
/// [`PlaneFrame::from_three_points`], [`PlaneFrame::from_origin_normal`] or
/// [`PlaneFrame::from_axes`]; the fields are public, but the constructors are
/// the way to a frame that is square and unit length.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlaneFrame {
    pub origin: DVec3,
    /// Unit length, perpendicular to `y_axis`.
    pub x_axis: DVec3,
    /// Unit length, perpendicular to `x_axis`.
    pub y_axis: DVec3,
}

/// Lengths below this (in model units) are treated as zero.
const LENGTH_EPS: f64 = 1e-12;

impl PlaneFrame {
    /// The world XY plane at the origin: the frame of a sketch on Z = 0.
    pub const WORLD_XY: PlaneFrame = PlaneFrame {
        origin: DVec3::ZERO,
        x_axis: DVec3::X,
        y_axis: DVec3::Y,
    };

    /// The plane's normal, `x_axis × y_axis` (unit length).
    pub fn z_axis(&self) -> DVec3 {
        self.x_axis.cross(self.y_axis)
    }

    /// Alias of [`Self::z_axis`].
    pub fn normal(&self) -> DVec3 {
        self.z_axis()
    }

    /// The plane-local to world transform: local (u, v, w) maps to
    /// `origin + u * x_axis + v * y_axis + w * z_axis`.
    pub fn to_affine3(&self) -> DAffine3 {
        DAffine3::from_cols(self.x_axis, self.y_axis, self.z_axis(), self.origin)
    }

    /// Whether the plane lies flat on Z = 0 and faces +Z: its origin is on
    /// Z = 0, both axes lie in the XY plane, and its normal points up, all to
    /// within `eps`. A mirrored frame (normal -Z) is not flat-up. A predicate
    /// only: it does not give out a 2D frame.
    pub fn is_flat_on_z0(&self, eps: f64) -> bool {
        self.origin.z.abs() <= eps
            && self.x_axis.z.abs() <= eps
            && self.y_axis.z.abs() <= eps
            && self.z_axis().z >= 1.0 - eps
    }

    /// The plane through three points: the origin at `p0`, `x_axis` toward
    /// `p1`, and the normal from the right-hand rule on `(p1 - p0) × (p2 - p0)`.
    /// `None` if the points are not finite, coincide, or lie on one line.
    pub fn from_three_points(p0: DVec3, p1: DVec3, p2: DVec3) -> Option<Self> {
        if ![p0, p1, p2].iter().all(|p| p.is_finite()) {
            return None;
        }
        let a = p1 - p0;
        let b = p2 - p0;
        let (la, lb) = (a.length(), b.length());
        if la < LENGTH_EPS || lb < LENGTH_EPS {
            return None;
        }
        let n = a.cross(b);
        if n.length() <= LENGTH_EPS * la * lb {
            return None;
        }
        let x = a / la;
        let z = n.normalize();
        let y = z.cross(x);
        Some(PlaneFrame {
            origin: p0,
            x_axis: x,
            y_axis: y,
        })
    }

    /// The plane through `origin` with the given `normal`. Its axes come from
    /// the shortest rotation that takes Z to the normal, applied to X and Y, so
    /// a normal of +Z gives the world XY axes. `None` if the normal is zero or
    /// not finite.
    pub fn from_origin_normal(origin: DVec3, normal: DVec3) -> Option<Self> {
        if !origin.is_finite() || !normal.is_finite() || normal.length() < LENGTH_EPS {
            return None;
        }
        let z = normal.normalize();
        let rotation = DQuat::from_rotation_arc(DVec3::Z, z);
        let x = rotation * DVec3::X;
        let y = z.cross(x);
        Some(PlaneFrame {
            origin,
            x_axis: x,
            y_axis: y,
        })
    }

    /// The plane with the given origin and axes, made square and unit length:
    /// `x_axis` is normalized, and `y_axis` has its component along `x_axis`
    /// removed and is normalized. The axes' order fixes the normal, so their
    /// handedness is kept (a mirrored pair stays mirrored). `None` if an axis
    /// is zero or not finite, or if the two axes are parallel.
    pub fn from_axes(origin: DVec3, x_axis: DVec3, y_axis: DVec3) -> Option<Self> {
        if !origin.is_finite() || !x_axis.is_finite() || !y_axis.is_finite() {
            return None;
        }
        if x_axis.length() < LENGTH_EPS || y_axis.length() < LENGTH_EPS {
            return None;
        }
        let x = x_axis.normalize();
        let y_perp = y_axis - x * x.dot(y_axis);
        if y_perp.length() < LENGTH_EPS {
            return None;
        }
        let y = y_perp.normalize();
        Some(PlaneFrame {
            origin,
            x_axis: x,
            y_axis: y,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 1e-9;

    fn assert_square(f: &PlaneFrame) {
        assert!(
            (f.x_axis.length() - 1.0).abs() < EPS,
            "x unit: {:?}",
            f.x_axis
        );
        assert!(
            (f.y_axis.length() - 1.0).abs() < EPS,
            "y unit: {:?}",
            f.y_axis
        );
        assert!(f.x_axis.dot(f.y_axis).abs() < EPS, "x . y = 0: {f:?}");
        assert!((f.z_axis().length() - 1.0).abs() < EPS, "z unit");
        // Right-handed: x × y is the normal, and y × z = x.
        assert!(
            f.y_axis.cross(f.z_axis()).distance(f.x_axis) < EPS,
            "right-handed: {f:?}"
        );
    }

    #[test]
    fn world_xy_is_the_identity_frame() {
        let f = PlaneFrame::WORLD_XY;
        assert_square(&f);
        assert!(f.z_axis().distance(DVec3::Z) < EPS);
        assert!(f.is_flat_on_z0(EPS));
        assert_eq!(f.to_affine3(), DAffine3::IDENTITY);
    }

    #[test]
    fn three_points_on_a_tilted_plane_give_a_square_frame_with_the_right_normal() {
        let p0 = DVec3::new(1.0, 2.0, 3.0);
        let p1 = DVec3::new(4.0, 2.0, 3.0);
        let p2 = DVec3::new(1.0, 2.0, 5.0);
        let f = PlaneFrame::from_three_points(p0, p1, p2).unwrap();
        assert_square(&f);
        assert_eq!(f.origin, p0);
        assert!(
            f.x_axis.distance(DVec3::X) < EPS,
            "x points at p1: {:?}",
            f.x_axis
        );
        // (p1-p0) x (p2-p0) = (3,0,0) x (0,0,2) = (0,-6,0): the normal is -Y.
        assert!(
            f.z_axis().distance(-DVec3::Y) < EPS,
            "normal: {:?}",
            f.z_axis()
        );
        // The local points land on the given world points.
        let m = f.to_affine3();
        assert!(m.transform_point3(DVec3::new(3.0, 0.0, 0.0)).distance(p1) < EPS);
        // p2 - p0 = (0, 0, 2), which is local (0, 2, 0): y = z x x = Z.
        assert!(m.transform_point3(DVec3::new(0.0, 2.0, 0.0)).distance(p2) < EPS);
        assert!(m.transform_point3(DVec3::ZERO).distance(p0) < EPS);
    }

    #[test]
    fn three_points_in_a_line_or_coincident_give_none() {
        let a = DVec3::new(0.0, 0.0, 0.0);
        let b = DVec3::new(1.0, 1.0, 1.0);
        let c = DVec3::new(2.0, 2.0, 2.0);
        assert!(
            PlaneFrame::from_three_points(a, b, c).is_none(),
            "collinear"
        );
        assert!(PlaneFrame::from_three_points(a, a, b).is_none(), "p0 = p1");
        assert!(PlaneFrame::from_three_points(a, b, b).is_none(), "p1 = p2");
        assert!(PlaneFrame::from_three_points(a, b, DVec3::new(f64::NAN, 0.0, 0.0)).is_none());
    }

    #[test]
    fn origin_and_normal_give_the_matching_frame() {
        for normal in [
            DVec3::Z,
            -DVec3::Z,
            DVec3::Y,
            DVec3::X,
            DVec3::new(1.0, 2.0, -0.5),
        ] {
            let f = PlaneFrame::from_origin_normal(DVec3::new(0.0, 0.0, 4.0), normal).unwrap();
            assert_square(&f);
            assert!(
                f.z_axis().distance(normal.normalize()) < 1e-9,
                "normal {normal:?}"
            );
        }
        // A +Z normal is the world XY plane's axes.
        let up = PlaneFrame::from_origin_normal(DVec3::ZERO, DVec3::Z).unwrap();
        assert!(up.x_axis.distance(DVec3::X) < EPS && up.y_axis.distance(DVec3::Y) < EPS);
    }

    #[test]
    fn a_zero_or_non_finite_normal_gives_none() {
        assert!(PlaneFrame::from_origin_normal(DVec3::ZERO, DVec3::ZERO).is_none());
        assert!(
            PlaneFrame::from_origin_normal(DVec3::ZERO, DVec3::new(f64::NAN, 0.0, 1.0)).is_none()
        );
        assert!(
            PlaneFrame::from_origin_normal(DVec3::new(f64::INFINITY, 0.0, 0.0), DVec3::Z).is_none()
        );
    }

    #[test]
    fn any_two_axes_are_made_square_and_unit() {
        // Not unit, not perpendicular.
        let f = PlaneFrame::from_axes(
            DVec3::ZERO,
            DVec3::new(3.0, 0.0, 0.0),
            DVec3::new(1.0, 2.0, 0.0),
        )
        .unwrap();
        assert_square(&f);
        assert!(f.x_axis.distance(DVec3::X) < EPS);
        assert!(
            f.y_axis.distance(DVec3::Y) < EPS,
            "the y axis keeps its side: {:?}",
            f.y_axis
        );
    }

    #[test]
    fn mirrored_axes_stay_mirrored() {
        // x = X, y = -Y: normal -Z. The handedness is what the caller gave.
        let f = PlaneFrame::from_axes(DVec3::ZERO, DVec3::X, -DVec3::Y).unwrap();
        assert!(
            f.z_axis().distance(-DVec3::Z) < EPS,
            "normal {:?}",
            f.z_axis()
        );
        assert!(
            !f.is_flat_on_z0(EPS),
            "lies flat but faces down, so not flat-up"
        );
        let up = PlaneFrame::from_axes(DVec3::ZERO, DVec3::X, DVec3::Y).unwrap();
        assert!(up.is_flat_on_z0(EPS));
    }

    #[test]
    fn parallel_or_zero_axes_give_none() {
        let o = DVec3::ZERO;
        assert!(
            PlaneFrame::from_axes(o, DVec3::X, DVec3::X).is_none(),
            "parallel"
        );
        assert!(
            PlaneFrame::from_axes(o, DVec3::X, -DVec3::X * 2.0).is_none(),
            "anti-parallel"
        );
        assert!(
            PlaneFrame::from_axes(o, DVec3::ZERO, DVec3::Y).is_none(),
            "zero x"
        );
        assert!(
            PlaneFrame::from_axes(o, DVec3::X, DVec3::ZERO).is_none(),
            "zero y"
        );
    }

    #[test]
    fn to_affine3_maps_local_points_to_world() {
        let origin = DVec3::new(10.0, -2.0, 7.0);
        let f = PlaneFrame::from_axes(
            origin,
            DVec3::new(0.0, 1.0, 0.0),
            DVec3::new(-1.0, 0.0, 0.0),
        )
        .unwrap();
        let m = f.to_affine3();
        // Local (2, 3, 0) is origin + 2 x + 3 y.
        let world = m.transform_point3(DVec3::new(2.0, 3.0, 0.0));
        assert!(world.distance(origin + f.x_axis * 2.0 + f.y_axis * 3.0) < EPS);
        // Local w is along the normal.
        let up = m.transform_point3(DVec3::new(0.0, 0.0, 5.0));
        assert!(up.distance(origin + f.z_axis() * 5.0) < EPS);
    }

    #[test]
    fn is_flat_on_z0_is_a_tolerance_predicate() {
        assert!(PlaneFrame::WORLD_XY.is_flat_on_z0(EPS));
        let raised = PlaneFrame {
            origin: DVec3::new(0.0, 0.0, 2.0),
            ..PlaneFrame::WORLD_XY
        };
        assert!(!raised.is_flat_on_z0(EPS), "origin off Z = 0");
        let tilted =
            PlaneFrame::from_origin_normal(DVec3::ZERO, DVec3::new(0.0, 1.0, 1.0)).unwrap();
        assert!(!tilted.is_flat_on_z0(EPS), "tilted");
        // A tiny tilt inside eps still counts as flat.
        let almost =
            PlaneFrame::from_origin_normal(DVec3::ZERO, DVec3::new(0.0, 1e-12, 1.0)).unwrap();
        assert!(almost.is_flat_on_z0(1e-9));
    }
}
