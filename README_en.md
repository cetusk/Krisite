*[日本語版はこちら](README.md)*

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/krisite-logo-dark.svg">
    <img src="assets/krisite-logo.svg"
         alt="Krisite — exact, plane-based geometry for point clouds and meshes"
         width="711">
  </picture>
</p>

# Krisite — Exact, Plane-Based 3D Geometry Engine

**Krisite** is a zero-dependency, MIT-licensed **C++20 header-only 3D computational geometry engine**.
Side-of-plane, orientation, and intersection predicates run entirely in **fixed-width exact integer arithmetic** — no floating-point tolerances, no epsilon failures.

Current release: **`v0.6.5`** (**Phases 0–20 complete · 31 modules · 37/37 Lean 4.37.0 formal proofs verified · all 28 CI jobs passing**).

> **Live Browser Studio (Zero-Install WASM + WebGL2 · 10 Modes)**: https://cetusk.github.io/Krisite/demo/
> Try exact 3D CSG carving/stamping, 3D Convex Hull/Delaunay, Heat Geodesics, GWN reconstruction/hole filling/QEM, 3D Alpha persistence barcodes, ARAP/FEM/NSI-auto-repair sculpting, CAD/Exact SDF, **KRS (`.krs`) compression + OBJ/STL/PLY/GLB import/export**, and **`10. Geo Lab` (3D Voronoi/CVT, Spectral/HKS, Dual Contouring/Loop, 3D TetMesh Slice)** directly in your browser.

---

## Modules (Phases 0–17)

| Layer | Capabilities |
|---|---|
| `arith/` `geom/` | Fixed-width exact integers (zero allocation, no exceptions) and plane-based exact predicates (`side` / `orient3d` / `incircle` / `insphere_sos` / 3D Quickhull). Bit-widths are encoded in the type system so overflows are compile-time errors |
| `mesh/` `octree/` `csg/` `par/` `gpu/` | Exact Booleans ($\cup$/$\cap$/$\setminus$, $n$-ary WNV closure, localized auto router, coplanar re-merging, exact plane clip, exact containment). Bit-identical across CPU thread counts (`t=1 == t=N`) and optional CUDA GPU |
| `gwn/` `delaunay/` `linalg/` `ddg/` | Real-valued Generalized Winding Numbers (`MeshGwn` / `PointCloudGwn`) via 2nd-order multipole BVH, exact 3D Bowyer–Watson Delaunay, zero-dep sparse `SimplicialLDLT` / `PCG`, curvature & Heat Geodesics |
| `reconstruct/` `repair/` `remesh/` `tda/` | GWN & Alpha Shape point-cloud reconstruction, biharmonic hole filling & exact self-intersection repair, spatial-grid Certified QEM (non-self-intersecting), simplicial & 3D Alpha persistent homology |
| `deform/` `cad/` `sdf/` | Pre-factored `ArapSolver` / Biharmonic / elasto-plastic FEM / NSI-safe clay sculpting, exact CAD (extrude/revolve/loft/offset/shell), Exact SDF BVH & Approximate Convex Decomposition (ACD) |
| `attr/` `codec/` `io/` | End-to-end mesh attributes (materials, wedge UVs/normals/RGBA/scalars preserved across CSG, Clip & QEM), **KRS v1/v2 (`.krs`)** mesh & attributed compression (up to 44.5× STL / 6.9× attr GLB; 1.4–3.1× faster than Draco) & OBJ/STL/PLY/GLB I/O |
| `voronoi/` `collision/` `geom2d/` | 3D Clipped Voronoi / Power Diagram / Lloyd CVT, Welzl min-sphere, min-volume OBB, GJK/EPA, exact convex Minkowski sum, full 2D geometry (hull/Delaunay/Voronoi/non-convex Booleans/offset/holes) |
| `param/` `spectral/` `cad/fillet` `remesh/tet` | Tutte/LSCM/ARAP-UV/**SLIM injective UV (0 flips)**, Laplace–Beltrami eigenpairs & HKS, geodesic shortest paths, MCF skeleton, PCA rigid ICP, NURBS, Loop/Catmull–Clark subdiv, **polyhedral fillet/bevel**, QEF Dual Contouring & **quality-optimized 3D TetMesh (2–3/3–2 flips + ODT)** |
| `krisite_c.h` `python/` | Pure C11 ABI shared library (`libkrisite_c`), PEP 517 Python package (`pip install .`, zero Python deps), and CLI (`krisite info / convert / seal / simplify`) |

---

## Quick Start

### C++20 (Header-Only)

GCC 13+ / Clang 16+ / MSVC 2022+. Simply add `include/` to your include path.

```cpp
#include <krisite/krisite.hpp>

using namespace krisite;

// 1. Fixed-width exact predicates (bit-widths derived from coordinate width b)
geom::IPoint a{0, 0, 0}, b{100, 0, 0}, c{0, 100, 0}, d{7, 9, 3};
geom::PlaneD pl = geom::plane_from_triangle(a, b, c);
int s = geom::side(pl, d);              // -1 / 0 / +1, exact
int o = geom::orient3d(a, b, c, d);     // exact

// 2. Localized exact Boolean (guaranteed closed 2-manifold output)
csg::AutoBoolOptions opt{};
opt.threads = 8;
csg::SoupMesh diff = csg::boolean_mesh_auto(meshA, meshB, csg::BoolOp::Difference, false, false, opt);

// 3. KRS (.krs) mesh compression & standard I/O
auto krs = codec::encode_surface_mesh(surface, {.quant_bits = 14});
auto dec = codec::decode_surface_mesh(krs.bytes);
```

### Python Package & CLI

```bash
pip install .
```

```python
import krisite

with krisite.Mesh.load("model.ply") as m:
    with m.fill_holes().simplify(2000, prevent_self_intersection=True) as clean:
        print("manifold:", clean.is_manifold(), "chi:", clean.euler_characteristic())
        print("sdf:", clean.sdf([(0.0, 0.0, 0.0)]))
        clean.save("model.krs", quant_bits=14)   # .krs / .glb / .stl / .ply / .obj
```

```bash
python -m krisite info model.ply
python -m krisite convert model.ply model.krs --qbits 14
python -m krisite seal raw_scan.ply sealed.glb
python -m krisite simplify sealed.glb lowpoly.krs --tris 2000
```

### CMake Build & Tests

```bash
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```

| Key CMake Option | Default | Description |
|---|---|---|
| `KRISITE_COORD_BITS` | `26` | Input integer coordinate bit-width `b` (`26` or `21`) |
| `KRISITE_BUILD_C_API` | `OFF` | Build pure C11 ABI shared library `libkrisite_c` |
| `KRISITE_ENABLE_CUDA` | `OFF` | Optional CUDA GPU backend (`--fmad=false`, bit-identical to CPU) |
| `KRISITE_BUILD_BENCH` | `OFF` | Build benchmarks including `bench/full_suite_bench` |
| `KRISITE_BUILD_TESTS_WITH_GMP` | `OFF` | Opt-in GMP differential oracle tests (LGPL, test-only) |
| `KRISITE_BUILD_TESTS_WITH_MANIFOLD` | `OFF` | Opt-in Manifold oracle tests (Apache-2.0, test-only) |

---

## Core Design Principles

1. **Homogeneous Duality & Type-Checked Bit-Widths**: Planes `[a, b, c, d]` and constructed points `[x, y, z, w]` share homogeneous 4-vector form, reducing `side` to a single division-free 4D dot product. Required limb counts for `fixed_int<N>` are computed at compile time.
2. **Bit-Exact Determinism**: Parallel CPU (`t=1 == t=N`) and optional CUDA GPU (`GPU == CPU`) executions produce byte-for-byte identical outputs.
3. **Formal Verification**: All 37 core theorems in `formal/lean/` are machine-checked in **Lean 4.37.0 (0 `sorry`)**.

---

## Benchmarks (`v0.6.5`)

`bench/full_suite_bench.cpp` (GCC 13 `-O3`, `b=26`, single-thread median of 3):

| Engine | Workload | Median (ms) | Verification / Metric |
|---|---|---:|---|
| 1. Exact CSG (Localized) | Box \ Sphere (`1,280t`) | **6.94** | `F=914`, `MF=1` |
| 2. Exact 3D Convex Hull | `4,096` ball points | **1.00** | `F=578`, `MF=1` |
| 3. Exact 3D Delaunay | `512` random points | **2.77** | `Tets=3,142` |
| 4. DDG Heat Geodesics | Torus `4,096t` (pre / query) | **10.99 / 0.41** | `max_d=3.559` (5-digit match vs libigl) |
| 5. GWN Reconstruction | `642` pts, Grid `20³` | **4.09** | `F=6,288`, `MF=1` |
| 6. Certified QEM (NSI) | `5,120t → 1,280t` | **14.66** | `F=1,280`, `MF=1` |
| 7. TDA Alpha Persistence | `192` torus points | **2.57** | `pairs=456` |
| 8. Pre-factored ARAP | Torus `1,152t` (pre / drag) | **0.66 / 1.06** | `iters=5` |
| 9. Exact SDF (BVH+GWN) | Torus `4,096t` (build / 1K q) | **1.31 / 3.90** | `q0=0.450` (**3.53× faster** than libigl) |
| 10. KRS Codec (`.krs`) | Sphere `5,120t` (enc / dec) | **0.79 / 0.21** | `7,154 B` (**35.8× STL**, faster than Draco) |
| 11. 3D Clipped Voronoi | `32` sites in `[-1,1]³` | **0.31** | `vol=8.000000`, `err=0.0e+00` |
| 12. Welzl + OBB + GJK/EPA | `2,562v` / `642v` / box pen | **21.43** | `r=1.000`, `pen=0.350` |
| 13. 2D Boolean (Non-Convex) | L-shape $\cup$ Square | **0.01** | `area=7.25` |
| 14. LB Spectrum & ICP | `162v` (9 modes / rigid ICP) | **1.78 / 0.14** | `λ1=2.000`, `rms=2.0e-16` |
| 15. Loop Subdivision | Box `lv=3` (`12t → 768t`) | **0.06** | `F=768`, `MF=1` |
| 16. Dual Contour & TetMesh | `16³` QEF / Torus 3D Tet | **0.15 / 12.07** | `DC_F=972`, `Tets=1,272` |
| 17. Attr CSG & KRS v2 | Box \ Sph / `1,280t` Attr KRS v2 | **4.42 / 1.53** | `F=640`, `KRS2=9,115 B` (**6.8× GLB**) |
| 18. SLIM Injective UV | Hemisphere `360t` (SD opt) | **3.09** | `E_SD=2.066`, **`flips=0`** |
| 19. TetQual & Fillet | Torus Opt / 4-seg Cube Fillet | **24.47 / 0.29** | `min_dih=19.3°`, **`slivers=0`**, `Fil_F=332` |

- **Same-Machine Head-to-Head Comparisons**: Full tables against **Manifold 4.0**, **Google Draco 2.2** (1.1–3.1× faster encode, 1.3–2.2× faster decode), and **libigl 2.6** (**2.79× faster GWN**, **3.53× faster Exact SDF**, lower SLIM UV distortion) are in [`docs/COMPARISON.md`](docs/COMPARISON.md).

- **Large-Scale & GPU Highlights**: Thingi10K CP1 **500/500 pairs (1,500 ops), 0 failures, bit-exact**; VRAM-resident CUDA pipeline `Torus100K` **`108.4 ms`** / `Torus500K` **`493.3 ms`** on Tesla T4 (`EX=1 / MF=1`). Full tables including [EMBER++](https://github.com/cetusk/ember-cpp) comparisons live in [`docs/BENCH.md`](docs/BENCH.md).

---

## Roadmap & Status

| Release | Milestone | Status |
|---|---|---|
| `v0.1.0` – `v0.4.1` | Phases 0–8: Exact Boolean core, deterministic parallelism, Thingi10K validation, `b=26`, GWN, CUDA GPU | Complete |
| `v0.5.0` | Phases 9–12: Hull/Delaunay, sparse LA, DDG, reconstruction/repair/QEM, TDA, ARAP/FEM/sculpt, CAD/SDF, 37 Lean 4 proofs, Live Studio | Complete |
| `v0.5.1` | Phase 13: Zero-dep mesh codec, OBJ/STL/PLY (Stanford BE)/GLB I/O, 9-mode Studio, full Undo/Redo, P0/P1/P2 audit optimizations | Complete |
| `v0.5.2` | 3-letter KRS (`.krs`) format, expanded Phase 9–13 C11 ABI, Python package/CLI & full-suite benchmark | Complete |
| `v0.6.0` | Phases 14–17 Universal Geometry (3D Voronoi/CVT, OBB/GJK-EPA, 2D Suite, UV, Spectral/HKS, ICP, NURBS, Subdiv, Dual Contouring, 3D TetMesh & 10-Mode Studio) | Complete |
| `v0.6.1` | Phases 18–20 Reinforcement (End-to-End Attributes & KRS v2, SLIM Injective UV, Quality 3D TetMesh, Polyhedral Fillet/Bevel & External Benchmarks) | Done |
| `v0.6.2` | Head-to-Head Performance & Compression Optimization (Exact CSG 2.0–3.8×, KRS 92.5× STL, Nested Dissection LDL^T, QEM spatial grid) | Done |
| `v0.6.3` | Clean-Sweep Acceleration (Exact 20K CSG `10.92 ms` beating float Manifold 4.0, BVH raycast, 1-Chord fast split, KRS spatial curvature, 6/6 sweep vs libigl 2.6) | Released |
| `v0.6.4` | Non-Convex & Variable-Radius CAD Fillet (L-Bracket / Concave / Genus-1 Frame `χ=0`), `assume_nsi` Fast CSG (20K `9.32 ms` = `1.76×` faster than Manifold 4.0), Universal `py3-none` Python Wheels | Released |
| **`v0.6.5`** | **Dedicated Point-Cloud Codec KRPC (`.krpc`: Planar Octree + 6-Neighbor Binary Arithmetic + IDCM + YCoCg-R/Octahedral Normals/LiDAR Intensity — 5/5 clean sweep vs Draco 2.2, 23% smaller on LiDAR & 2.91× faster attributed encode)** | **Current** |
| `v0.8.0` | PyPI wheel distribution, standalone point-cloud compression integration & STEP/B-Rep interop | Planned |

---

## Documentation & License

- **Roadmap**: [`docs/ROADMAP.md`](docs/ROADMAP.md) · **Changelog**: [`CHANGELOG.md`](CHANGELOG.md)
- **Benchmarks**: [`docs/BENCH.md`](docs/BENCH.md) · **Specs**: [`docs/SPEC-phase0.md`](docs/SPEC-phase0.md) – [`SPEC-phase5.md`](docs/SPEC-phase5.md)
- **Third-Party Policy**: [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md)

**License: MIT** — The core library (`include/krisite/`) has zero external dependencies. GMP (LGPL) and Manifold (Apache-2.0) are opt-in test oracles only and are never shipped. No GPL/LGPL code is referenced, quoted, or ported.
