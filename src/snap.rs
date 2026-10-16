//! Grid and ortho snapping helpers shared by SpatialDrawingBoard and the kits.

use crate::Coordinate;

/// Snap a coordinate to the nearest grid intersection.
///
/// If the grid is rotated/offset (from an active construction plane), the coordinate
/// is first transformed to grid-local space, snapped, then transformed back.
pub fn snap_to_grid(
    coord: &Coordinate,
    spacing: f64,
    rotation: f64,
    offset: [f64; 2],
) -> Coordinate {
    if rotation.abs() < 1e-10 && offset[0].abs() < 1e-10 && offset[1].abs() < 1e-10 {
        // Fast path: no rotation/offset
        return Coordinate::new(
            (coord.x() / spacing).round() * spacing,
            (coord.y() / spacing).round() * spacing,
        );
    }
    // Transform to grid-local space
    let cos = rotation.cos();
    let sin = rotation.sin();
    let dx = coord.x() - offset[0];
    let dy = coord.y() - offset[1];
    let local_x = cos * dx + sin * dy;
    let local_y = -sin * dx + cos * dy;
    // Snap in local space
    let snapped_x = (local_x / spacing).round() * spacing;
    let snapped_y = (local_y / spacing).round() * spacing;
    // Transform back to world space
    Coordinate::new(
        cos * snapped_x - sin * snapped_y + offset[0],
        sin * snapped_x + cos * snapped_y + offset[1],
    )
}

/// Constrain `pos` to horizontal or vertical relative to `origin`,
/// whichever axis has the larger delta.
pub fn snap_ortho(pos: Coordinate, origin: Coordinate) -> Coordinate {
    let dx = pos.x() - origin.x();
    let dy = pos.y() - origin.y();
    if dx.abs() > dy.abs() {
        Coordinate::new(pos.x(), origin.y())
    } else {
        Coordinate::new(origin.x(), pos.y())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_snap_to_grid_rounds_down() {
        let c = Coordinate::new(3.7, 8.2);
        let snapped = snap_to_grid(&c, 10.0, 0.0, [0.0, 0.0]);
        assert!((snapped.x() - 0.0).abs() < 1e-10);
        assert!((snapped.y() - 10.0).abs() < 1e-10);
    }

    #[test]
    fn test_snap_to_grid_rounds_up() {
        let c = Coordinate::new(6.3, 2.9);
        let snapped = snap_to_grid(&c, 5.0, 0.0, [0.0, 0.0]);
        assert!((snapped.x() - 5.0).abs() < 1e-10);
        assert!((snapped.y() - 5.0).abs() < 1e-10);
    }

    #[test]
    fn test_snap_to_grid_with_rotation() {
        // 90° rotation: local X → world Y, local Y → world -X
        let c = Coordinate::new(1.0, 0.0);
        let snapped = snap_to_grid(&c, 10.0, std::f64::consts::FRAC_PI_2, [0.0, 0.0]);
        // In grid-local space, (1,0) is near (0,0) → snaps to (0,0)
        // Back in world: (0,0)
        assert!((snapped.x()).abs() < 1e-6);
        assert!((snapped.y()).abs() < 1e-6);
    }
}
