[![DistMesh CI](https://github.com/AaronQXF/DistMesh/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/AaronQXF/DistMesh/actions/workflows/ci.yml)

# DistMesh Mod V1.0

**A CPU-optimized, headless 2-D path for DistMesh — same function call, no automatic plotting.**

> **Project status:** DistMesh Mod V1.0 is an independent modification distributed from
> [AaronQXF/DistMesh](https://github.com/AaronQXF/DistMesh), built on the official
> [popersson/DistMesh](https://github.com/popersson/DistMesh) v1.2 source at commit
> [`4e4bc6a`](https://github.com/popersson/DistMesh/commit/4e4bc6ad04038e782ee151a0fc0f760def9885dc).
> It is **not an official upstream release**. DistMesh was created by Per-Olof Persson and
> Gilbert Strang; their authorship, citation information and MIT license are retained.

**完整中文说明书：** [docs/README.zh-CN.md](docs/README.zh-CN.md)

## What is in this version?

| | DistMesh Mod V1.0 |
|---|---|
| Upstream base | DistMesh v1.2 (pure MATLAB, MIT License) |
| Version | **DistMesh Mod V1.0**, dated 2026-12-17 |
| Primary validation | MATLAB R2023b (23.2.0.2365128), Windows x64 |
| Optimized path | 2-D `distmesh2d`, `dpoly` and `dsegment`; new internal helper `dmPolyDist` |
| Unchanged path | 3-D `distmeshnd`, `distmeshsurface`, geometry helpers and other upstream files |
| Runtime | CPU only; base MATLAB, no MEX build and no extra toolbox required |

The version string in `VERSION` is `DistMesh Mod V1.0`. It is distinct from the upstream v1.2
version number; see [CHANGELOG.md](CHANGELOG.md).

### What changed

1. **Headless 2-D solver.** `distmesh2d` no longer creates or updates figures during iteration.
   The caller decides whether and how to plot the returned mesh.
2. **Native 2-D triangulation.** `delaunay(p)` replaces the generic `delaunayn(p)` wrapper in the
   optimized path.
3. **Cached polygon engine.** For a directly supplied closed convex polygon, `@dpoly` reuses
   cached edge data, half-plane inside tests and analytic gradients. Smooth boundary projections
   use the analytic gradient; polygon corners and general non-convex polygons retain upstream-style
   fallback behavior.
4. **Uniform size shortcut.** Passing `@huniform` directly avoids constructing bar midpoints and
   evaluating the constant size function for every bar.
5. **Vectorized segment distance.** `dsegment` uses implicit expansion over all query points and
   supports degenerate zero-length segments. Its output layout is unchanged.
6. **Optional diagnostics.** `[p,t,stats] = distmesh2d(...)` can request a third output with
   iteration counts and final sizes. Existing two-output calls do not request or need it.

The force model, target-edge interpretation, random initialization and convergence thresholds are
not redefined. Mod V1.0 is an optimization of the original force-based solver, not a new meshing
algorithm.

## Installation and quick check

### From Git

```bash
git clone https://github.com/AaronQXF/DistMesh.git
cd DistMesh
```

In MATLAB, from the repository root:

```matlab
run('startup.m');                 % adds src/ and examples/
rehash;
which distmesh2d -all             % the first entry must be this checkout's src/distmesh2d.m
help distmesh2d                   % first line identifies DistMesh Mod V1.0
```

Or add only the source directory:

```matlab
addpath(fullfile(pwd, 'src'), '-begin');
rehash;
```

### From the release ZIP

Extract `DistMesh_Mod_V1.0.zip`. It contains a top-level `DistMesh_Mod_V1.0` directory with the
full public source tree. Change into that directory and run `startup.m`, or add its `src`
subdirectory as above. Use `savepath` only if you want to keep this checkout on the MATLAB path
between sessions. Do not place another DistMesh copy earlier on the path.

### Minimal example

```matlab
rand('state', 42);                       % optional: reproducible starting state
fd = @(p) sqrt(sum(p.^2, 2)) - 1;
[p, t] = distmesh2d(fd, @huniform, 0.2, [-1,-1; 1,1], []);

fprintf('%d nodes, %d triangles\n', size(p,1), size(t,1));
simpplot(p, t);                          % explicit visualization after solving
```

On R2023b with the seed above, this checkout gives 88 nodes and 143 triangles. Counts can vary
slightly with the random state, MATLAB release, triangulation or floating-point environment.

## Calling convention and behavior

```matlab
[p, t] = distmesh2d(fd, fh, h0, bbox, pfix, varargin{:})
[p, t, stats] = distmesh2d(fd, fh, h0, bbox, pfix, varargin{:})
```

The function name, input order, geometric definitions, `fd`/`fh` conventions and meaning of the
`p` and `t` outputs are the same as upstream. `varargin` is forwarded to `fd` and `fh`; for
example, the polygon example passes `pv` as both fixed vertices and the distance-function parameter.

| Output | Meaning |
|---|---|
| `p` | `N`-by-2 node coordinates |
| `t` | `NT`-by-3 triangle vertex indices into rows of `p` |
| `stats` | Optional Mod V1.0 extension when a third output is requested |

| `stats` field | Meaning |
|---|---|
| `iterations` | Main loop iterations |
| `retriangulations` | Times the loop refreshed its Delaunay triangulation |
| `densityRemovals` | Density-control cleanup events |
| `finalNodes` | Node count after `fixmesh` |
| `finalTriangles` | Triangle count after `fixmesh` |

### Intentional change: no automatic figure

Upstream `distmesh2d` draws into a figure while it iterates. Mod V1.0 performs no plotting inside
the solver. This is the principal reason batch calls become faster and is part of the documented
behavior, not an error.

```matlab
[p, t] = distmesh2d(fd, fh, h0, bbox, pfix, varargin{:});
simpplot(p, t);                          % if a visual check is wanted
% Alternatives: triplot(t(:,1),t(:,2),t(:,3),p(:,1),p(:,2)) or trimesh(...)
```

The bundled `examples/` scripts and the 3-D functions are retained from upstream. The 3-D
functions still follow upstream behavior, including interactive plotting. The first six 2-D
examples use the optimized headless solver, so they print mesh statistics but do not create a
plot unless you add `simpplot(p,t)` after the call. `simpplot` itself remains available.

> Note: `mip install distmesh` distributes the **official upstream** package, not this Mod. Use
> the Git or ZIP instructions above to obtain Mod V1.0.

## How the optimization works

| File under `src/` | Role in Mod V1.0 |
|---|---|
| `distmesh2d.m` | Same input API. Headless iteration, native `delaunay(p)`, optional uniform-size and cached-polygon fast paths, optional `stats`. Original force smoothing and thresholds remain. |
| `dmPolyDist.m` | New internal helper. Builds cached edge metadata for a closed polygon, computes signed distances in vectorized form, and supplies analytic outward gradients and smoothness flags for convex geometry. Non-convex or degenerate input falls back to vectorized segment distance plus `inpolygon`. |
| `dpoly.m` | Same `d = dpoly(p,pv)` interface. Delegates to `dmPolyDist(p,pv,false)`. |
| `dsegment.m` | Same `d = dsegment(p,pv)` interface and `NP`-by-`(NV-1)` output for `NV` polyline vertices. Replaces the scalar nested loop with vectorized operations. |

All other upstream `.m` files are retained unchanged. In particular, the original copyright and
MIT license notice in `LICENSE` is untouched; upstream copyright notices in the modified files are
retained verbatim, with Mod V1.0 changes identified separately in their comments.

### What benefits most?

- Workloads calling the 2-D solver repeatedly with modest point counts, where interactive drawing
  would otherwise dominate the wall time.
- Closed convex polygons passed directly as `@dpoly` with the numeric vertex list as the first
  extra parameter. Anonymous wrappers still work but take the generic distance path.
- Uniform meshes using the actual `@huniform` function handle.
- Non-uniform size functions and non-convex geometry remain fully callable; their speedup depends
  on the shape, number of boundary segments and cache reuse.

The 2-D `delaunay` triangulation may differ in edge orientation or diagonals from the generic
upstream wrapper. Analytic projections also take a different floating-point path. Fixed random
state makes calls repeatable within one implementation, but Mod V1.0 output is **not guaranteed
to be point-for-point or element-for-element identical** to upstream output.

## Measured performance

The following measurements were taken on one machine to document this implementation, not as a
cross-platform guarantee. Environment: MATLAB R2023b, Windows x64, AMD Ryzen 9 7940HX, fixed seed
42, MATLAB `tic`/`toc`, representative warmed single runs. Times are seconds.

Three versions are compared: upstream with its normal interactive plotting; a diagnostic upstream
control with only its drawing statements removed (not included in this repository); and the CPU
Mod V1.0 checkout. Meshes were checked after the timed call.

| Upstream 2-D example | Upstream interactive | Upstream headless control | Mod V1.0 | Headless control → Mod |
|---|---:|---:|---:|---:|
| ex01 unit circle | 2.2631 | 0.03055 | 0.01615 | 1.89× |
| ex02 rectangle with circular hole, graded boundary | 0.6045 | 0.14445 | 0.09591 | 1.51× |
| ex03 non-convex polygon | 0.3792 | 0.13435 | 0.10475 | 1.28× |
| ex04 ellipse | 0.2286 | 0.04486 | 0.02358 | 1.90× |
| ex05 square with point/line size sources | 3.5364 | 0.84954 | 0.29366 | 2.89× |
| ex06 NACA0012 airfoil | 5.2356 | 1.76726 | 0.74578 | 2.37× |

The two right-hand columns isolate solver improvements: the upstream control already skips all
plotting. The large difference between the first two columns shows why removing in-solver drawing
matters for batch work.

Mesh differences for the same seed (equal-sided triangle quality = 1):

| Example | Upstream interactive: nodes / triangles, minimum quality | Mod V1.0: nodes / triangles, minimum quality |
|---|---|---|
| ex01 | 88 / 143, 0.7298 | 88 / 143, 0.7302 |
| ex02 | 243 / 400, 0.1309 | 243 / 399, 0.2885 |
| ex03 | 230 / 378, 0.5379 | 230 / 378, 0.5379 |
| ex04 | 180 / 311, 0.8376 | 180 / 311, 0.8376 |
| ex05 | 215 / 389, 0.7141 | 218 / 393, 0.6939 |
| ex06 | 420 / 785, 0.6128 | 420 / 785, 0.7306 |

All six examples converged and produced valid finite meshes. Worst-element quality improved
noticeably for ex02 and ex06; ex05 produced slightly more nodes and a minimum quality lower by
about 0.02. These differences are why regression checks should use geometric quantities and
quality measures rather than element-wise equality across implementations.

**Scope of the numbers:** only the official 2-D example workflows above are reported here. They do
not include application-layer overhead, mesh generation for a particular product, visualization,
or any later numerical simulation.

## Requirements, scope and limitations

- **Validated on MATLAB R2023b on Windows x64.** The code uses base MATLAB functions and implicit
  expansion; no third-party package is required. Later MATLAB releases and other platforms are
  expected to run the standard tests but are not claimed as measured equivalents here.
- **2-D solver only.** `distmeshnd` and `distmeshsurface` are intentionally left as upstream.
- **CPU only.** No GPU implementation is included. R2023b's `delaunay` does not accept a GPU
  array, and small distance kernels are dominated by launch/synchronization costs. The delivered
  improvements target CPU execution.
- **Visualization is the caller's job.** Calls made inside loops should not expect figures to
  appear. Call `simpplot` only when a visual check is actually needed.
- **Convex analytic path conditions.** Pass `@dpoly` itself and place the numeric polygon vertex
  list first in the extra parameters. A custom wrapper around `dpoly` remains valid but uses the
  generic path. Non-convex polygons intentionally fall back; speedup is not guaranteed to match
  the convex fast path.
- **Upstream convergence caveats remain.** DistMesh is a force-based method, not an unconditional
  guarantee of termination for every signed-distance function or parameter choice. `h0` must be
  reasonable for the domain span, and `pfix` must contain suitable boundary points. Extremely large
  `h0`, very thin regions or approximate distance fields can still stall or yield poor elements.
- **`dmPolyDist` is internal.** Its return values support the optimized call paths and are not a
  promise of stable behavior for direct application use. The public polygon API is `dpoly`.

## Documentation and tests

- [Chinese user manual](docs/README.zh-CN.md) — full installation, compatibility, implementation,
  performance, limitations and the six 2-D examples.
- [Function reference](docs/funcref.md) — upstream reference with Mod V1.0 entries for
  `distmesh2d`, `dpoly`, `dsegment` and `dmPolyDist`.
- [CHANGELOG.md](CHANGELOG.md) — changes and compatibility notes for Mod V1.0.
- [tests/testDistMeshMod.m](tests/testDistMeshMod.m) — self-contained regression tests for
  distance kernels, polygon fallbacks, headless optional diagnostics, convex-polygon meshing and
  the six 2-D examples. The upstream test file is retained.

From the repository root:

```matlab
results = runtests('tests');
disp(table(results));
```

The workflow in `.github/workflows/ci.yml` is the upstream MATLAB test workflow and discovers the
tests under `tests/`.

## Examples (API unchanged)

The six 2-D examples below use only the public, unchanged call syntax. Mod V1.0 returns the mesh
without drawing it; call `simpplot(p,t)` afterwards if desired. Other scripts under `examples/`
retain their upstream definitions.

**Example: Uniform mesh on the unit circle**

```matlab
fd=@(p) sqrt(sum(p.^2,2))-1;
[p,t]=distmesh2d(fd,@huniform,0.2,[-1,-1;1,1],[]);
```

**Example: Rectangle with circular hole, refined at the circular boundary**

```matlab
fd=@(p) ddiff(drectangle(p,-1,1,-1,1),dcircle(p,0,0,0.5));
fh=@(p) 0.05+0.3*dcircle(p,0,0,0.5);
[p,t]=distmesh2d(fd,fh,0.05,[-1,-1;1,1],[-1,-1;-1,1;1,-1;1,1]);
```

**Example: Polygon** (non-convex input exercises the general `dpoly` fallback)

```matlab
pv=[-0.4 -0.5;0.4 -0.2;0.4 -0.7;1.5 -0.4;0.9 0.1;
    1.6 0.8;0.5 0.5;0.2 1;0.1 0.4;-0.7 0.7;-0.4 -0.5];
[p,t]=distmesh2d(@dpoly,@huniform,0.1,[-1,-1;2,1],pv,pv);
```

**Example: Ellipse**

```matlab
fd=@(p) p(:,1).^2/2^2+p(:,2).^2/1^2-1;
[p,t]=distmesh2d(fd,@huniform,0.2,[-2,-1;2,1],[]);
```

**Example: Square with point and line size sources**

```matlab
fd=@(p) drectangle(p,0,1,0,1);
fh=@(p) min(min(0.01+0.3*abs(dcircle(p,0,0,0)), ...
             0.025+0.3*abs(dpoly(p,[0.3,0.7;0.7,0.5]))),0.15);
[p,t]=distmesh2d(fd,fh,0.01,[0,0;1,1],[0,0;1,0;0,1;1,1]);
```

**Example: NACA0012 airfoil**

```matlab
hlead=0.01; htrail=0.04; hmax=2; circx=2; circr=4;
a=.12/.2*[0.2969,-0.1260,-0.3516,0.2843,-0.1036];

fd=@(p) ddiff(dcircle(p,circx,0,circr),(abs(p(:,2))-polyval([a(5:-1:2),0],p(:,1))).^2-a(1)^2*p(:,1));
fh=@(p) min(min(hlead+0.3*dcircle(p,0,0,0),htrail+0.3*dcircle(p,1,0,0)),hmax);

fixx=1-htrail*cumsum(1.3.^(0:4)');
fixy=a(1)*sqrt(fixx)+polyval([a(5:-1:2),0],fixx);
fix=[[circx+[-1,1,0,0]*circr; 0,0,circr*[-1,1]]'; 0,0; 1,0; fixx,fixy; fixx,-fixy];
box=[circx-circr,-circr; circx+circr,circr];
h0=min([hlead,htrail,hmax]);

[p,t]=distmesh2d(fd,fh,h0,box,fix);
```

The following upstream 3-D examples invoke the **unchanged** surface generator, which still
follows upstream plotting behavior. They are documented here to keep the upstream reference
intact; Mod V1.0's measured optimization does not cover them.

**Upstream example: Uniform mesh on the unit sphere**

```matlab
fd=@(p) dsphere(p,0,0,0,1);
[p,t]=distmeshsurface(fd,@huniform,0.2,1.1*[-1,-1,-1;1,1,1]);
```

**Upstream example: Graded mesh on the unit sphere**

```matlab
fd=@(p) dsphere(p,0,0,0,1);
fh=@(p) 0.05+0.5*dsphere(p,0,0,1,0);
[p,t]=distmeshsurface(fd,fh,0.15,1.1*[-1,-1,-1;1,1,1]);
```

**Upstream example: Uniform mesh on a torus**

```matlab
fd=@(p) (sum(p.^2,2)+.8^2-.2^2).^2-4*.8^2*(p(:,1).^2+p(:,2).^2);
[p,t]=distmeshsurface(fd,@huniform,0.1,[-1.1,-1.1,-.25;1.1,1.1,.25]);
```

**Upstream example: Uniform mesh on an ellipsoid**

```matlab
fd=@(p) p(:,1).^2/4+p(:,2).^2/1+p(:,3).^2/1.5^2-1;
[p,t]=distmeshsurface(fd,@huniform,0.2,[-2.1,-1.1,-1.6;2.1,1.1,1.6]);
```

Upstream gallery links: [images](https://persson.berkeley.edu/distmesh/gallery_images.html) and
[movies](https://persson.berkeley.edu/distmesh/gallery_movies.html).

## Authorship, citation, license and provenance

DistMesh was developed by [Per-Olof Persson](https://persson.berkeley.edu) (now at UC Berkeley)
and [Gilbert Strang](http://www-math.mit.edu/~gs) in MIT's Department of Mathematics. Its
geometries are specified by signed distance functions (negative inside, positive outside), and its
meshes are produced by Delaunay triangulation with force-based smoothing.

If you use DistMesh in research, please cite the original work. The upstream citation metadata is
retained unchanged in [CITATION.cff](CITATION.cff) and [CITATION.bib](CITATION.bib):

- P.-O. Persson, G. Strang, **A Simple Mesh Generator in MATLAB**, *SIAM Review* 46(2), 329–345,
  2004. [Project paper](https://persson.berkeley.edu/pub/persson04mesh_col.pdf), DOI
  `10.1137/S0036144503429121`.
- P.-O. Persson, **Mesh Generation for Implicit Geometries**, PhD thesis, MIT, 2004.
  [Thesis](https://persson.berkeley.edu/thesis/persson-thesis-color.pdf).
- [Official DistMesh repository](https://github.com/popersson/DistMesh) and its
  [upstream function reference](https://github.com/popersson/DistMesh/blob/main/docs/funcref.md).

### License

The upstream software and this modified distribution are provided under the **MIT License**.
The complete upstream license text is preserved unchanged in [LICENSE](LICENSE), including
`Copyright (c) 2004-2026 Per-Olof Persson`. Mod V1.0 does not replace upstream attribution or
citation information. Descriptions of Mod V1.0 changes, measurements and limitations represent the
modification only and do not imply endorsement by the original authors.

Upstream Julia implementation mentioned in the original README:
[DistMesh.jl](https://github.com/JuliaGeometry/DistMesh.jl).
