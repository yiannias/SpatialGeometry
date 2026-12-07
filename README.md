# spatial-geometry

Precision 2D geometry (`f64`) for the SpatialStudio suite. MIT. Shared by SpatialDrawingBoard (as `sdb_geometry`) and SpatialHatchKit. Working rules for changing it are in [AGENTS.md](AGENTS.md).

## Parts Catalog

Look here before writing geometry in an app or another kit. The Kit Keeper extends a kit part; an app never copies one.

### Types

| Module | Main parts | What it's for |
|---|---|---|
| `coordinate` | `Coordinate` | A point in drawing space. |
| `vector` | `Vector2` | A 2D direction or offset. |
| `transform` | `Transform2D` | Move, rotate, scale, and mirror. |
| `area` | `Area` | An axis-aligned box. |
| `bezier` | `Bezier`, `BezierCubic` | Quadratic and cubic Bezier curves. |
| `segment` | `PolySeg`, `ArcSeg`, `bulge_to_arc`, `arc_to_bulge`, `bulge_from_*` | Polyline segments with arcs stored as DXF-style bulges. |

### Measuring and Testing

| Module | Main parts | What it's for |
|---|---|---|
| `math` | `approx_eq`, `normalize_angle`, `angle_difference`, `DEFAULT_TOLERANCE` | Tolerances and angle arithmetic. |
| `distance` | `point_to_segment`, `closest_point_on_segment`, `point_to_circle` | Distances and nearest points. |
| `intersection` | `line_line`, `segment_segment`, `line_circle`, `circle_circle`, `ray_circle` | Where lines, segments, and circles cross. |
| `polygon` | `signed_area`, `centroid`, `winding`, `is_point_in_polygon`, `is_polygon_convex` | Polygon area, direction, and point tests. |
| `simplify` | `simplify_polyline` | Ramer-Douglas-Peucker on an open or closed run of points: drops points within a tolerance, keeps an open run's ends, keeps a closed run closed (tidying a freehand stroke to its corners). |
| `collinear` | `collinear_groups`, `CollinearGroup` | Straight segments on one line (within a tolerance) that overlap, touch, or leave a gap up to the tolerance, grouped with the two ends of their union (Overkill). |
| `concentric` | `concentric_arc_groups`, `ArcGroup` | The arc twin of `collinear`: arcs on one circle (centres and radii within a tolerance) whose spans overlap, touch, or leave a gap up to the tolerance along the arc, grouped with their union's counter-clockwise span or a full-circle flag (Overkill). |
| `plane` | `PlaneFrame` (`origin`, unit `x_axis` and `y_axis`; `z_axis`, `normal`, `to_affine3`, `is_flat_on_z0`; `from_three_points`, `from_origin_normal`, `from_axes`, `WORLD_XY`) | A construction plane's frame in 3D, right-handed and Z-up. Constructors return `None` for degenerate input (points in a line, a zero normal, a non-finite value). `is_flat_on_z0` is a predicate, not a 2D frame: an app that draws only on Z = 0 applies its own rule. |
| `region` | `find_region_at_point`, `find_region_from_selection`, `Region` | The closed boundary around a click or a selection, for the FILL tool. |

### Curves

| Module | Main parts | What it's for |
|---|---|---|
| `spline` | `sample_bspline`, `spline_point`, `spline_closest`, `split_bspline` | Evaluating, sampling, and splitting B-splines. |
| `fit_spline` | `FitSpline`, `polyline_curve_segments` | A smooth curve fitted through a polyline's points. |

### Drawing Assists

| Module | Main parts | What it's for |
|---|---|---|
| `snap` | `snap_to_grid`, `snap_ortho` | Grid and ortho snapping. |
| `angle_snap` | `soft_snap_angle`, `angular_distance` | The soft angle "cone" snap. |

### Edit Commands

| Module | Main parts | What it's for |
|---|---|---|
| `offset` | `offset_line`, `offset_circle`, `offset_arc`, `offset_polyline_with_bulges` | Parallel copies (the `offset` command). |
| `fillet` | `fillet_lines`, `chamfer_lines` | Fillet and chamfer between two lines. |
| `trim` | `trim_line`, `trim_arc`, `extend_line`, `Boundary` | Trim that keeps the clicked part, and extend. |
| `trim_remove` | `trim_line_remove`, `trim_arc_remove`, `trim_circle_remove` | AutoCAD-style trim that removes the clicked part. |

### Possible Duplicates (Listed, Not Changed)

1. **`trim` vs `trim_remove`.** Two trims with opposite rules (keep the clicked part, remove it). Both may be needed; worth confirming each has a caller.
2. **SpatialHatchKit's `model::editor::angle_snap` and `trim_extend`.** They call this crate but hold their own logic for tile curves; worth checking for overlap with `angle_snap` and `trim` here.

## License

MIT. See LICENSE.
