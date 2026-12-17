# Changelog

All notable changes to this modification are recorded here. DistMesh Mod V1.0 is an independent
modification of [official DistMesh](https://github.com/popersson/DistMesh) v1.2; its version name
does not replace or renumber the upstream release.

## [DistMesh Mod V1.0] - 2026-12-17

### Added

- Headless CPU optimization of the 2-D force-based solver, retaining the upstream input API and
  the meaning of its two mesh outputs.
- Optional third output `stats` from `distmesh2d` with iteration, retriangulation,
  density-removal and final-size counts.
- Internal polygon engine `dmPolyDist` with cached convex-polygon edge metadata, vectorized signed
  distance, analytic edge-interior gradients and a general-polygon fallback.
- English project README, complete Chinese manual (`docs/README.zh-CN.md`), this changelog,
  `VERSION`, and generic MATLAB regression tests in `tests/testDistMeshMod.m`.

### Changed

- `distmesh2d` no longer creates or updates figures while solving. Call `simpplot(p,t)` (or
  another visualization function) after the call when a plot is needed.
- The optimized 2-D path uses native `delaunay(p)` instead of the generic `delaunayn(p)`
  wrapper.
- Direct calls with `fd = @dpoly` and a numeric polygon parameter reuse cached convex distance
  data. Smooth boundary projections on convex polygons use analytic gradients; corners and
  non-convex polygons use the general fallback.
- Passing `@huniform` directly uses a scalar-target-length shortcut without evaluating a
  constant size function on every bar.
- `dsegment` computes distances with vectorized implicit expansion rather than scalar nested
  loops. Its signature and `NP`-by-`(NV-1)` output layout are unchanged, and zero-length segments
  are handled safely.
- `dpoly` keeps its upstream signature and delegates to `dmPolyDist`.
- Function reference entries for the four affected functions were updated.

### Compatibility and scope

- Two-output `[p,t] = distmesh2d(...)` calls remain supported with unchanged argument order.
- The 2-D solver returns the same kinds of arrays (`N`-by-2 nodes, `NT`-by-3 vertex indices), but
  meshes are not guaranteed to be point-for-point or element-for-element identical to upstream
  because of triangulation and floating-point path differences.
- The optimized 2-D path is CPU-only and headless. Native 3-D functions and all unrelated
  upstream geometry, examples, citation metadata and license text are left as upstream.
- Upstream `LICENSE`, citation files, tests and all original copyright notices in source files are
  retained; Mod V1.0 additions are identified separately.

[DistMesh Mod V1.0]: https://github.com/AaronQXF/DistMesh/releases/tag/mod-v1.0.0
