# Krisite — exact, plane-based geometry for point clouds and meshes

*[日本語版はこちら](README.md)*

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/krisite-logo-dark.svg">
    <img src="assets/krisite-logo.svg"
         alt="Krisite — exact, plane-based geometry for point clouds and meshes"
         width="711">
  </picture>
</p>

---

`Krisite` is a header-only C++20 library for 3D data. The long-term goal is to unify
point-cloud compression, meshing, and exact boolean operations.

**Side-of-plane, orientation and intersection decisions are made in fixed-width exact
integer arithmetic** — no floating point, no tolerances.

**Phases 0–13 (exact boolean core, optional CUDA GPU backend, exact 3D Convex Hull/Delaunay, zero-dep sparse LDLT/PCG, DDG/Heat geodesics, GWN reconstruction/repair/certified QEM, TDA/persistent homology, ARAP/elasto-plastic FEM/NSI-auto-repair sculpting, exact CAD modeling, Exact SDF/ACD, zero-dep KRS (`.krs`) mesh codec, OBJ/STL/PLY/glTF I/O, and full C11 ABI + Python package/CLI; 37/37 Lean 4 theorems verified) are complete** (`v0.5.2`).

> **Live Browser Demo (Zero-Install WASM + WebGL2)**: https://cetusk.github.io/Krisite/demo/
> Try all 9 interactive modes in your browser: direct-touch 3D CSG carving/stamping, live 3D ARAP grab deformation, NSI-auto-repair clay sculpting, 3D Alpha Complex persistence barcodes, Exact SDF probing, and KRS (`.krs`) compression + OBJ/STL/PLY/GLB drag-and-drop import/export with full Undo/Redo.
[`docs/ROADMAP.md`](docs/ROADMAP.md) is the single source of truth for project status (Japanese).

## What exists today

| Layer | Contents | Spec |
|---|---|---|
| `arith/` | Fixed-width exact integer arithmetic (no allocation, no exceptions, no global state) | [`SPEC-phase0.md`](docs/SPEC-phase0.md) |
| `geom/` | Plane-based geometric predicates. **Widths live in the type**, so exceeding a bound is a compile error | [`SPEC-phase0.md`](docs/SPEC-phase0.md) |
| `mesh/` `octree/` `csg/` | Exact booleans ($\cup$ / $\cap$ / $\setminus$, **$n$-ary**), topology checks, adaptive subdivision, local BSP, **contact splitting** (including radial ordering about an edge), winding-vector classification, **degeneracy-free triangulation**, convex splitting at the entry | [`SPEC-phase1.md`](docs/SPEC-phase1.md) – [`SPEC-phase3.md`](docs/SPEC-phase3.md) |
| `par/` | Persistent thread pool. **Output is bit-identical regardless of thread count** | [`SPEC-phase4.md`](docs/SPEC-phase4.md) |
| `gwn/` | Real-valued Generalized Winding Numbers (`MeshGwn` / `PointCloudGwn`) via 2nd-order multipole BVH for open/cracked meshes and oriented point clouds | [`ROADMAP.md`](docs/ROADMAP.md) |
| `delaunay/` `linalg/` `ddg/` | Exact 3D Quickhull & Bowyer–Watson Delaunay, zero-dep sparse `SimplicialLDLT` / `PCG`, cotangent Laplacian, curvature & Heat Geodesics | [`ROADMAP.md`](docs/ROADMAP.md) |
| `reconstruct/` `repair/` `remesh/` `tda/` | GWN & Alpha Shape reconstruction, biharmonic hole filling, certified non-self-intersecting QEM, simplicial & persistent homology | [`ROADMAP.md`](docs/ROADMAP.md) |
| `deform/` `cad/` `sdf/` | Pre-factored ARAP / Biharmonic / elasto-plastic FEM, NSI-safe clay sculpt, exact CAD offset/shell/loft, Exact SDF BVH & ACD | [`ROADMAP.md`](docs/ROADMAP.md) |
| `codec/` `io/` | Zero-dependency **KRS (`.krs`)** mesh codec (Edgebreaker + Parallelogram + rANS, up to 35.8× vs STL) & OBJ/STL/PLY (incl. Stanford big-endian)/glTF `.glb` I/O | [`ROADMAP.md`](docs/ROADMAP.md) |
| `krisite_c.h` / `python/` | Pure C11 ABI (`libkrisite_c`), zero-dep Python package (`pip install .`), and CLI (`python -m krisite info / convert / seal / simplify`) | [`ROADMAP.md`](docs/ROADMAP.md) |

## Usage

```cpp
#include <krisite/krisite.hpp>

using namespace krisite::geom;

IPoint a{0, 0, 0}, b{100, 0, 0}, c{0, 100, 0}, d{7, 9, 3};

// Supporting plane of a triangle; the widths of N and d follow from b automatically
PlaneD pl = plane_from_triangle(a, b, c);

int s = side(pl, d);          // -1 / 0 / +1, exact
int o = orient3d(a, b, c, d); // likewise

// The intersection of three planes carries no coordinates: it stays a homogeneous point
HPointD v = intersect3(pl, other1, other2);
int s2 = side(pl, v);         // exact, with no division
```

Booleans sit on the same exactness.

```cpp
#include <krisite/csg/soup_boolean.hpp>  // n-ary boolean (PolySoup path)
#include <krisite/csg/to_mesh.hpp>
#include <krisite/par/thread_pool.hpp>

using namespace krisite;

mesh::TriMesh A = /* closed, oriented triangle mesh on integer coordinates */,
              B = /* ditto */, C = /* ditto */;

par::ThreadPool pool(8);
csg::BoolOptions opt;
opt.depth = 6;                 // octree depth: a runtime parameter, semantics unaffected
opt.threads = 8;
opt.pool = &pool;              // **reuse the pool** — creating one is expensive

// Intermediate results are never rounded (the type is closed under CSG)
csg::PolySoup s = csg::boolean(csg::from_mesh(A), csg::from_mesh(B), csg::BoolOp::Union, opt);
s = csg::boolean(s, csg::from_mesh(C), csg::BoolOp::Difference, opt);   // (A ∪ B) \ C

assert(s.source_count() == 3);                // all three inputs are still there
assert(s.sources[0].vertices == A.vertices);  // not one bit has changed

csg::ToMeshOptions tm;
tm.threads = 8;
tm.pool = &pool;               // the exit needs the pool too, or it runs single-threaded
const csg::SoupMesh out = csg::to_mesh(s, tm);  // stitching, T-junctions, splitting, triangulation
```

A `PolySoup` carries **the generation-zero input meshes themselves** (`sources`) and
**an expression tree for the indicator function** (`indicator`). Classification
applies that indicator to each point's winding vector
$\mathbf{w} \in \mathbb{Z}^n$, so chains that cross the same surface twice — such as
$(A \cup B) \setminus B = A \setminus B$ — are expressible.
**Bit widths do not grow along a chain**: CSG creates no new planes, so a constructed
point is always the intersection of three input planes, however deep the chain.

## Design notes

### Planes and points are both homogeneous 4-vectors

A plane is `[a, b, c, d]` meaning **`N·x + d = 0`** (`d = -N·p₁`); a constructed point
is `[x, y, z, w]` (real coordinates `V/w`). Under this convention `side` becomes

```
sign(w) · sign(a·x + b·y + c·z + d·w)
```

a **single four-dimensional dot product**. Projective duality shows up directly in the
types, and one primitive disappears.

### Bit widths live in the type

```cpp
template <std::size_t N, std::size_t M>
fixed_int<N + M> mul(const fixed_int<N>&, const fixed_int<M>&) noexcept;
```

Writing the predicate fixes the required limb count at compile time, and overflow is
prevented by the type system. The only place limb counts appear as numeric literals is
`include/krisite/geom/widths.hpp`.

### Parallelism does not change a single bit of the output

**Determinism is a requirement, not a by-product.** Each task writes only to the slot
at its own index and results are combined in index order. That makes the sequential
implementation (`threads = 1`) a complete oracle, so validation takes the strongest
possible form: **byte equality**, not "the volume and topology agree".

## Building

C++20; GCC 13+ / Clang 16+ / MSVC 2022+. Header-only, so adding `include/` is enough.

```bash
cmake -B build -G Ninja \
  -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DKRISITE_CHECKED_ARITH=ON \
  -DKRISITE_BUILD_TESTS_WITH_GMP=ON
cmake --build build
ctest --test-dir build --output-on-failure
```

### CMake options

| Option | Default | Meaning |
|---|---|---|
| `KRISITE_COORD_BITS` | **26** | Input coordinate bit width `b` (default 26; `21` remains selectable for 64-bit Morton codecs) |
| `KRISITE_CHECKED_ARITH` | ON in Debug | Overflow checking on every operation (independent of `NDEBUG`) |
| `KRISITE_BUILD_TESTS` | ON | Build the tests |
| `KRISITE_BUILD_TESTS_WITH_GMP` | **OFF** | GMP differential tests (LGPL, tests only) |
| `KRISITE_BUILD_TESTS_WITH_MANIFOLD` | **OFF** | Manifold oracle (Apache-2.0, tests only) |
| `KRISITE_BUILD_MUTANTS` | OFF | Mutation tests |
| `KRISITE_DEFAULT_ADAPTIVE` | OFF | Make adaptive subdivision the default |
| `KRISITE_DEFAULT_THREADS` | 1 | Default for `BoolOptions::threads` |
| `KRISITE_BUILD_BENCH` | OFF | Build the benchmarks |
| `KRISITE_BUILD_EXAMPLES` | OFF | Build usage examples (`examples/basic_boolean.cpp`) |
| `KRISITE_BUILD_C_API` | OFF | Build C ABI shared library (`krisite_c.h` / `libkrisite_c`, for Python `ctypes` etc.) |
| `KRISITE_ENABLE_CUDA` | **OFF** | Optional CUDA GPU backend (requires `nvcc`, `--fmad=false`, bit-exact with CPU) |
| `KRISITE_INSTALL` | ON when top-level | Generate header-only package install/export targets |

### Platform validation happens in CI

The Linux (GCC/Clang) / macOS (Apple Silicon) / Windows (MSVC) × `b = 21, 26` matrix
is defined by [`.github/workflows/ci.yml`](.github/workflows/ci.yml), which also runs
the portable fallback paths, UBSan/ASan, GMP differential tests, the Manifold oracle,
mutation tests, ThreadSanitizer, the parallel configuration, the $n$-ary path and the
benchmarks. The operational policy lives in [`docs/ROADMAP.md`](docs/ROADMAP.md).

## Documentation

| File | Contents |
|---|---|
| [`docs/ROADMAP.md`](docs/ROADMAP.md) | **Where the project stands. Read this first** |
| [`docs/CONTRACTS.md`](docs/CONTRACTS.md) | **Index of the settled contracts** — one page instead of five specs |
| [`docs/HANDOVER.md`](docs/HANDOVER.md) | **Hand-over summary**: how to read the records, and what is awaiting a decision |
| `docs/SPEC-phase<N>.md` | Per-phase specification (**the spec is authoritative**) |
| `docs/IMPL-phase<N>.md` | Per-phase implementation notes (decisions, and hypotheses that were ruled out) |
| [`docs/IMPL-v2.md`](docs/IMPL-v2.md) | **Notes of the second implementer** (from 2026-09-07) |
| [`docs/DESIGN-phase5-hotspots.md`](docs/DESIGN-phase5-hotspots.md) | Phase 5 performance deliberation log |
| [`docs/RESEARCH-perf.md`](docs/RESEARCH-perf.md) | Performance claims from the literature, and whether their premises hold for Krisite |
| [`docs/PERF.md`](docs/PERF.md) | The cost model, and how measurements are to be taken |
| [`docs/DECISION-core-contract.md`](docs/DECISION-core-contract.md) | How the core contract ($n$-ary, WNV, core/post-processing split) was decided |
| [`docs/LOG-phase3-design.md`](docs/LOG-phase3-design.md) | The deliberation log behind the Phase 3 spec |
| [`docs/LOG-phase5-checkpoints.md`](docs/LOG-phase5-checkpoints.md) | The Phase 5 checkpoint records |
| [`docs/BENCH.md`](docs/BENCH.md) | **Benchmarks and measurements** (Thingi10K & [EMBER++](https://github.com/cetusk/ember-cpp) comparison; numbers are authoritative here) |
| [`CHANGELOG.md`](CHANGELOG.md) | Release notes (`v0.1.0`) |
| [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md) | Third-party components and the machinery that enforces their constraints |
| [`docs/STYLE.md`](docs/STYLE.md) | Coding conventions |

Documentation is written in Japanese.

## Licence

**MIT**, and that constraint takes precedence over everything else.

The library itself (`include/krisite/`) has no external dependencies. GMP (LGPL) and
Manifold (Apache-2.0) are used **only as test oracles**, are disabled by default, and
are never part of a distribution. See
[`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md).

**No GPL/LGPL code (CGAL, Indirect_Predicates, OpenMeshCraft, VCGlib, …) has been
consulted, quoted, or ported.**

## Roadmap

| Phase | Contents | Status |
|---|---|---|
| 0 | Fixed-width exact integers + plane-based predicates | Complete (2026-08-26) |
| 1 | Minimal validation of output extraction (fixed-depth subdivision, single-threaded) | Complete (2026-08-27) — **verdict: continue** |
| 2 | Adaptive subdivision, constructed-point reuse, output semantics | Complete (2026-08-28) |
| 3 | Core redesign ($n$-ary, WNV, local BSP, convex split; single-threaded) | Complete (2026-08-29) |
| 4 | Parallelism (core + exit; **determinism required**) | Complete (2026-08-29) |
| **5** | **Thingi10K validation, holistic optimization, performance targets** | **Complete (2026-12-15, `v0.1.0`)** |
| **6 (`v0.2.0`)** | Library polish (`b=26` default, `quantize.hpp`, public API refresh, `slice`/point queries/`split_shells`, `examples/`) | **Complete (2026-12-16, `v0.2.0`)** |
| **7 (`v0.3.0`)** | Output quality & ecosystem (coplanar re-merging, snap rounding, C API / Python bindings, `DenseLeaf` exit tuning) | **Complete (2026-12-16, `v0.3.0`)** |
| **8 (`v0.4.0`)** | Geometric core extensions (GWN: real-valued generalized winding number for meshes & oriented point clouds) | **Complete (2026-12-16, `v0.4.0` ready)** |

### Phase 5 completion results (2026-12-15, `v0.1.0`)

- **Thingi10K real-data validation (`b=21, d=6, t=8, verify_delta=1`)**:
  - **CP1 (all 500 pairs, 1,500 ops)**: **500/500 passed, 0 failures, 0 stops, 500/500 bit-exact hash match**, total **37.2 min** (**3.77×** faster than pre-optimization 140.3 min).
  - **CP2b / CP3**: Against the 295/295 passing baselines, 15/15 stratified pairs each (including vertex-level pinch-repaired cases) verified **100% pass and bit-exact**.
  - **CP4 production benchmark (50 stratified CP1 pairs, verification OFF, Union, Colab 4 physical cores / 8 vCPU)**: `boolean` **p50 = 436.9 ms**, `to_mesh` **p50 = 153.3 ms**, verify ON/OFF ratio `1.00–1.10×`.

### Krisite vs [EMBER++](https://github.com/cetusk/ember-cpp)

[EMBER++](https://github.com/cetusk/ember-cpp) is a separate precursor repository developed as a benchmark baseline for Krisite. Below is a side-by-side overview of scope and same-VM CPU measurements (full tables including `t=1` in [`docs/BENCH.md`](docs/BENCH.md)).

#### Design & output scope

| Aspect | Krisite (`v0.1.0`) | [EMBER++](https://github.com/cetusk/ember-cpp) (`v0.1.0`) |
|---|---|---|
| Role | Primary active project (exact 3D geometry kernel) | Precursor / benchmark baseline (separate repository) |
| Packaging | Header-only C++20, zero external deps (MIT) | C++20 library + C API (MIT) |
| Core engine | Fixed-width exact integer plane-based, closed $n$-ary WNV | Fixed-width exact integer plane-based octree arrangements |
| Determinism | Bit-exact `t=1 == t=N` (TSan 0 races) | Multi-threaded CPU |
| Output mesh | **Manifold indexed triangle mesh** (T-junction resolution, contact splitting, vertex pinch repair) | **Fan-triangulated polygon soup** (`double` coords, no manifold repair) |
| GPU support | Optional CUDA GPU backend (default OFF, bit-exact `EX=1` with CPU) | Optional CUDA GPU backend |

#### Same-VM head-to-head benchmark (CPU `t=8`, identical integer inputs, Union, median of 3 runs)

Colab CPU High-RAM (8 vCPU / 4 physical cores, `g++ 13.3.0 -O3 -DNDEBUG -ffp-contract=off -pthread`). **Soup ratio** compares equivalent stages (Krisite `bool` vs EMBER++ `compute`); **Total ratio** compares Krisite full manifold extraction against EMBER++ fan-triangulated soup.

| Case | Input tris | Krisite `bool` (soup) | Krisite total (manifold) | EMBER++ `compute` (soup) | EMBER++ total (soup) | Soup (E/K) | Total (E/K) | Vol. rel. err | Krisite topology |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Box2_12+12` | 24 | **0.7 ms** | **1.0 ms** | 5.4 ms | 5.5 ms | **7.71×** | **5.50×** | `0.0e+00` | MANIFOLD |
| `Sphere8K_4K+4K` | 7,920 | **82.9 ms** | **135.4 ms** | 224.6 ms | 231.0 ms | **2.71×** | **1.71×** | `2.1e-15` | MANIFOLD |
| `Torus20K_10K+10K` | 20,000 | **216.8 ms** | **355.6 ms** | 799.7 ms | 816.7 ms | **3.69×** | **2.30×** | `2.0e-15` | MANIFOLD |
| `Torus50K_d6_NSI` | 51,200 | **972.5 ms** | **1,395.2 ms** | 2,114.0 ms | 2,159.0 ms | **2.17×** | **1.55×** | `2.0e-14` | MANIFOLD |
| `Torus50K_adapt` | 51,200 | **445.8 ms** | **752.4 ms** | 2,165.5 ms | 2,190.5 ms | **4.86×** | **2.91×** | `1.6e-14` | MANIFOLD |
| `Torus100K_adapt` | 100,000 | **750.6 ms** | **1,307.8 ms** | 4,781.2 ms | 4,843.8 ms | **6.37×** | **3.70×** | `4.8e-15` | MANIFOLD |
| `DenseLeaf_6.4K` (NSI=0) | 12,800 | **249.1 ms** | 461.7 ms | 383.3 ms | 392.6 ms | **1.54×** | 0.85× | `9.5e-15` | MANIFOLD |
| `Chain3_(A∪B)\C` | 23,960 | **541.0 ms** | **751.3 ms** | 2,031.1 ms | 2,090.8 ms | **3.75×** | **2.78×** | `5.5e-15` | MANIFOLD |


#### Same-VM Benchmark Comparison (GPU Tesla T4 + 2 vCPU, identical integer inputs, 3-run median)

Colab Tesla T4 (`sm_75`, CUDA 13.0, `--fmad=false`, 2 vCPU). All 7 workloads pass Krisite GPU == CPU bit-exact hash (`EX=1`) and watertight 2-manifold (`MF=1`). Full table (including `from_mesh` and CPU baselines) in [`docs/BENCH.md`](docs/BENCH.md).

| Case | Input tris | Krisite GPU `bool` | Krisite GPU total (manifold) | GPU/CPU (`bool`/total) | EMBER++ GPU `compute` | EMBER++ GPU total (soup) | GPU E/K (soup/total) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Box2_12+12` | 24 | **0.9 ms** | **1.3 ms** | 1.05× / 1.01× | 5.9 ms | 5.9 ms | **6.22× / 4.40×** |
| `Sphere8K_4K+4K` | 7,920 | **121.5 ms** | **219.7 ms** | **2.78× / 2.00×** | 347.9 ms | 375.6 ms | **2.86× / 1.71×** |
| `Torus20K_adapt` | 20,000 | **365.5 ms** | **597.4 ms** | **2.74× / 2.18×** | 705.1 ms | 752.3 ms | **1.93× / 1.26×** |
| `Torus50K_adapt` | 51,200 | **696.5 ms** | **1,135.5 ms** | **2.52× / 2.03×** | 2,077.3 ms | 2,138.9 ms | **2.98× / 1.88×** |
| `Torus100K_adapt` | 100,000 | **1,176.7 ms** | **1,987.5 ms** | **2.50× / 1.96×** | 4,243.2 ms | 4,346.3 ms | **3.61× / 2.19×** |
| `DenseLeaf_6.4K` | 6,144 | 459.6 ms | 500.2 ms | 1.10× / 1.10× | **94.5 ms** | **108.9 ms** | 0.21× / 0.22× |
| `Chain3_(A∪B)\C` | 23,960 | **866.2 ms** | **1,240.9 ms** | **2.85× / 2.34×** | 1,812.4 ms | 1,899.3 ms | **2.09× / 1.53×** |

> **Ecosystem separation**: Point-cloud/mesh I/O (PLY/PCD/LASzip), point-cloud codecs (`.kris`/G-PCC), and surface reconstruction (Manifold DC) are separated into companion projects so Krisite core remains a zero-dependency MIT exact geometry kernel. See [`docs/ROADMAP.md`](docs/ROADMAP.md).

> Pre-`v0.1.0` Phase 5 progress logs and GMP diagnostic records are archived in [`docs/archive/ROADMAP-v0.1.0-history.md`](docs/archive/ROADMAP-v0.1.0-history.md), [`docs/LOG-phase5-checkpoints.md`](docs/LOG-phase5-checkpoints.md), and [`docs/evidence/gmp_diag_r1/`](docs/evidence/gmp_diag_r1/README.md).

## References

| Short | Reference |
|---|---|
| **EMBER** | Trettner, Nehring-Wirxel, Kobbelt. *EMBER: Exact Mesh Booleans via Efficient & Robust Local Arrangements.* ACM TOG 41(4), SIGGRAPH 2022. |
| **OEBSP** | Nehring-Wirxel, Trettner, Kobbelt. *Fast Exact Booleans for Iterated CSG using Octree-Embedded BSPs.* CAD 135, 2021. |
| **FARMA** | Cherchi, Livesu, Scateni, Attene. *Fast and Robust Mesh Arrangements using Floating-point Arithmetic.* ACM TOG 39(6), 2020. |
| **Levy24** | Bruno Lévy. *Exact predicates, exact constructions and combinatorics for mesh CSG.* arXiv:2405.12949. |
| **Shewchuk97** | Shewchuk. *Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates.* DCG 18(3), 1997. |

**The references were a starting point, not a source**: the EMBER and OEBSP papers
were not obtained until just before Phase 3. What was adopted after reading them, and
what was derived independently, is recorded in
[`docs/LOG-phase3-design.md`](docs/LOG-phase3-design.md).
