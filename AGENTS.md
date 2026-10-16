# SpatialGeometry

Precision 2D geometry (`f64`), MIT. Crate `spatial-geometry`, lib `spatial_geometry`.
Shared by SpatialDrawingBoard (SDB) and SpatialHatchKit.

## Rules

- **Never depend on any app's crates** (no `sdb_*`, no `spatial-hatch-kit`, no UI kit). Dependencies stay minimal (`glam`, optional `serde`).
- **MIT only.** Never copy GPL or unlicensed code in; record provenance of any borrowed code (SDB ADR 0016).
- **`f64` for every coordinate and operation.** Rust 2024 edition, MSRV 1.85, no `unsafe`.
- **Changes are additive and backward-compatible, and are pushed the same day** — a local working copy hides a break from the consumers.
- Public APIs carry `///` doc comments that say why.
- `cargo test`, `cargo test --features serialize` and `cargo clippy --all-targets` are warning-free before pushing.

## Consumers

- SDB uses this crate by path through a cargo rename (`sdb_geometry = { package = "spatial-geometry", path = ... }`).
- SpatialHatchKit uses it by git; SDB patches that to the local path.
