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

**Phase 5 (Thingi10K validation, holistic optimization, and performance targets) is complete**, and **`v0.1.0`** is released.
[`docs/ROADMAP.md`](docs/ROADMAP.md) is the single source of truth for project status (Japanese).

## What exists today

| Layer | Contents | Spec |
|---|---|---|
| `arith/` | Fixed-width exact integer arithmetic (no allocation, no exceptions, no global state) | [`SPEC-phase0.md`](docs/SPEC-phase0.md) |
| `geom/` | Plane-based geometric predicates. **Widths live in the type**, so exceeding a bound is a compile error | [`SPEC-phase0.md`](docs/SPEC-phase0.md) |
| `mesh/` `octree/` `csg/` | Exact booleans ($\cup$ / $\cap$ / $\setminus$, **$n$-ary**), topology checks, adaptive subdivision, local BSP, **contact splitting** (including radial ordering about an edge), winding-vector classification, **degeneracy-free triangulation**, convex splitting at the entry | [`SPEC-phase1.md`](docs/SPEC-phase1.md) – [`SPEC-phase3.md`](docs/SPEC-phase3.md) |
| `par/` | Persistent thread pool. **Output is bit-identical regardless of thread count** | [`SPEC-phase4.md`](docs/SPEC-phase4.md) |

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
| `KRISITE_COORD_BITS` | 21 | Input coordinate bit width `b` |
| `KRISITE_CHECKED_ARITH` | ON in Debug | Overflow checking on every operation (independent of `NDEBUG`) |
| `KRISITE_BUILD_TESTS` | ON | Build the tests |
| `KRISITE_BUILD_TESTS_WITH_GMP` | **OFF** | GMP differential tests (LGPL, tests only) |
| `KRISITE_BUILD_TESTS_WITH_MANIFOLD` | **OFF** | Manifold oracle (Apache-2.0, tests only) |
| `KRISITE_BUILD_MUTANTS` | OFF | Mutation tests |
| `KRISITE_DEFAULT_ADAPTIVE` | OFF | Make adaptive subdivision the default |
| `KRISITE_DEFAULT_THREADS` | 1 | Default for `BoolOptions::threads` |
| `KRISITE_BUILD_BENCH` | OFF | Build the benchmarks |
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
| [`docs/BENCH.md`](docs/BENCH.md) | **Benchmarks and measurements** (Thingi10K & EMBER++ comparison; numbers are authoritative here) |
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
| 6+ | Point-cloud codec, GWN, meshing | Not started |

### Phase 5 completion & EMBER++ comparison (2026-12-15, `v0.1.0`)

- **Thingi10K real-data validation (`b=21, d=6, t=8, verify_delta=1`)**:
  - **CP1 (all 500 pairs, 1,500 ops)**: **500/500 passed, 0 failures, 0 stops, 500/500 bit-exact hash match**, total **37.2 min** (**3.77×** faster than pre-optimization 140.3 min).
  - **CP2b / CP3**: Against the 295/295 passing baselines, 15/15 stratified pairs each (including vertex-level pinch-repaired cases) verified **100% pass and bit-exact**.
  - **CP4 production benchmark (50 stratified CP1 pairs, verification OFF, Union, Colab 4 physical cores / 8 vCPU)**: `boolean` **p50 = 436.9 ms**, `to_mesh` **p50 = 153.3 ms**, verify ON/OFF ratio `1.00–1.10×`.
- **Krisite `v0.1.0` vs EMBER++ `v0.1.0` head-to-head (same VM, CPU `t=8`, Union, volume rel. error ≤ `2.0e-14`)**:
  - `Torus20K` (20K tris): Krisite `bool` **216.8 ms** (full manifold **355.6 ms**) vs EMBER++ `compute` 799.7 ms (total 816.7 ms) → **3.69×** soup / **2.30×** total.
  - `Torus100K` (100K tris): Krisite `bool` **750.6 ms** (full manifold **1,307.8 ms**) vs EMBER++ `compute` 4,781.2 ms (total 4,843.8 ms) → **6.37×** soup / **3.70×** total.
  - `Chain3 (A∪B)\C` (24K tris chained): Krisite `bool` **541.0 ms** (full manifold **751.3 ms**) vs EMBER++ 2,031.1 ms (total 2,090.8 ms) → **3.75×** soup / **2.78×** total.
  - All 8/8 Krisite outputs verified **edge- & vertex-manifold and consistently oriented** (EMBER++ `v0.1.0` outputs fan-triangulated soup and additionally offers an optional CUDA GPU backend). Full tables in [`docs/BENCH.md`](docs/BENCH.md).

#### Historical Phase 5 progress log (2026-09-15)

**Correctness first, performance second** — the order matters.
**The CP2/CP3 stratified runs and an additional five-pair GMP diagnostic are finished,
and the saved numerical results have been checked for consistency.** Designing an independent
check of the cause of identity 2's failures remains future work. This is neither full-population
validation nor completion of Phase 5.

| Stage | Scope | What it checks | Status |
|---|---|---|---|
| **CP1** | Solid, manifold, **non-self-intersecting** — 1,000 models → **500 pairs** | Initial real-data baseline | Initial run: 499 succeeded, 1 failed (historical version) |
| **CP1.5** | — | Performance work to make CP2/CP3 feasible | Improvements implemented; historical extrapolations are not current execution budgets |
| **CP2** | Inputs including self-intersections, under CP2 conditions | Real-data booleans and output checks | **295 stratified pairs finished; all passed the driver checks** |
| **CP3** | No constraint on solidity, manifoldness or self-intersection, under CP3 conditions | Entry validation and real-data output checks | **295 stratified pairs finished; all passed the driver checks** |
| **GMP diagnostic** | 2 CP2 pairs + 3 CP3 pairs | Exact volume consistency across four outputs | **Identity 1 residual recorded as zero for all five pairs**; not an independent correctness proof |
| **CP4 onwards** | — | **Setting and pursuing performance targets** | Not started (**no target has been set yet**) |

### Contact repair and sampled validation

Vertex-level contact repair is implemented alongside radial pairing for surfaces meeting
along an edge. The CP2/CP3 stratified runs on September 14–15, 2026 covered
**295 pairs each, or 590 executions**, with no driver failures or stops.
Repair was exercised in **20 executions on 132 edges**, with zero `unresolved` afterward.
These are observations on the sample, not guarantees for every input.

### What the GMP diagnostic established

For five additional pairs, a synthetically calibrated checker computed exact signed volumes
for four outputs ($A\cup B$, $A\cap B$, $A\setminus B$, and $B\setminus A$).
**Identity 1: $V_U = V_{A\setminus B} + V_{B\setminus A} + V_I$** had a recorded residual of zero.
All four outputs passed the topology checks and had zero `unresolved`.
The compatibility hashes for the original three operations matched the corresponding
CP2/CP3 records in **5 out of 5 cases**.
Residuals for both identities were independently recomputed from the saved rational values
and matched the records. Complete results and checksums are in
[`docs/evidence/gmp_diag_r1/`](docs/evidence/gmp_diag_r1/README.md).

**Identity 1 is not an independent oracle.** Common omissions and cancellation can escape it.
The input-based identity 2 ($V_U+V_I=V_A+V_B$) failed for all five pairs, but the winding-number
0/1 precondition for interpreting these as region volumes is unverified. The cause remains unresolved.

**The 261 executions selected by the floating-point filters are diagnostic candidates,
not completed exact checks.** Running the full candidate set is not approved.
See [`docs/ROADMAP.md`](docs/ROADMAP.md) for current status,
[`docs/SPEC-phase5.md`](docs/SPEC-phase5.md) §5.10.14.74 for validation limits, and
[`docs/DESIGN-phase5-vertex-level.md`](docs/DESIGN-phase5-vertex-level.md) §32 for the implementation report's corrections.

### Performance work (2026-09-07 to 09-08)

The following records describe the configurations used at that time, not guaranteed
runtime or execution budgets for the current version.

**Every one of these is guarded by a check that the output does not change.**
**Effects are measured in operation counts**, because wall-clock time moves by
±15% between runs on the same binary.

| Mechanism | Effect | Output |
|---|---|---|
| Split verification replaced by an equivalent incremental computation | Exit **1.8–2.4×**; the verification alone 11.9–36.4× | Byte-identical |
| T-junction matching done once per polygon, with a binary search over an interval | **7.3–26×** fewer `side` evaluations | Byte-identical |
| Output AABB narrowed to "the source polygon's box $\cap$ the cell box" | Leaves **−19 to −50%**; corner ray casts **−74 to −98.6%** | Byte-identical for a single operation (chains match in topology and volume) |
| Reachability-based early-out (EMBER §4.5.2) | Fragments built **−0.5 to −40.8%** (effective for $\setminus$ and $\cap$, not for $\cup$) | Byte-identical |
| **Fixing a defect in the float hint for representative points** | **Primary-path success rate 2.5–25.9% → 70.5–86.2%** | Byte-identical |

**The last of these had been broken since Phase 3.**
**The helper that converts a fixed-width integer to a `double` returned $2^{128}$
for _every negative value_.**

> **Exactness was never affected.** The hint only proposes a candidate; every decision
> is made in exact arithmetic. **A broken hint still gives the right answer — just slower.**
> **That is why no correctness test could find it.**
> The full account is in
> [`docs/DESIGN-phase5-hotspots.md`](docs/DESIGN-phase5-hotspots.md) §20.

Measurements are in [`docs/BENCH.md`](docs/BENCH.md); the reasoning behind each
decision is in [`docs/IMPL-phase5.md`](docs/IMPL-phase5.md) and
[`docs/IMPL-v2.md`](docs/IMPL-v2.md).
**[`docs/ROADMAP.md`](docs/ROADMAP.md) is the authoritative source for current status.**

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
