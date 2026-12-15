# Changelog

All notable changes to **Krisite** are documented in this file.

## [0.1.0] - 2026-12-15

Initial public release completing **Phases 0–5**: exact fixed-width integer plane-based geometry, deterministic parallel $n$-ary CSG, manifold mesh extraction, Thingi10K real-data validation, and holistic CPU optimization.

### Added
- **Phase 0 (`arith/`, `geom/`)**: Fixed-width exact integer arithmetic (`FixedInt<N>`, no heap allocation, no exceptions, no global state) and compile-time width-checked plane-based geometric predicates (`side`, `orient2d_h`, `orient3d`, `intersect3`, `cmp_h`, `lex_less`, `h_equal`). Supports configurable input bit width `KRISITE_COORD_BITS` (`b=21` default, `b=26` validated).
- **Phase 1–3 (`octree/`, `mesh/`, `csg/`)**:
  - `from_mesh : TriMesh -> PolySoup` with optional exact non-self-intersection check (`verify_nsi`) and vertex-manifoldness tagging (`verify_vertex_manifold`).
  - `boolean : PolySoup x ... -> PolySoup` supporting closed $n$-ary CSG ($\cup$, $\cap$, $\setminus$, arbitrary winding-number indicator), adaptive octree subdivision, local BSP arrangement, reachability early-out, and exact winding-number classification (`winding_split`).
  - `to_mesh : PolySoup -> SoupMesh` producing manifold indexed triangle meshes via exact vertex merging, T-junction resolution, degeneracy-free general triangulation, radial-sort non-manifold contact splitting, and vertex-level pinch subdivision repair (`repair_unresolved`).
- **Phase 4 (`par/`)**: Persistent `ThreadPool` with bit-identical determinism across thread counts (`t=1 == t=N`), verified under ThreadSanitizer (0 data races).
- **Phase 5 & Holistic Optimizations (PR #84–#91)**:
  - **Step 2 / 2B**: Parent-filtered octree DFS, binary64 FP filters with exact `BigInt` fallback (`-ffp-contract=off`), O(1) projective `PlaneTable`, dense-leaf local BSP, and `interior_point`/`raycast` prefilters.
  - **Step 3**: `orient2d_h` FP filter, inline 24-byte `RayItem` + O(1) cell locate, eliminated 11-way k-way merge in `raycast`, parallel pairwise `std::merge` and `ApproxPt` reuse in `to_mesh`/`tjunction`, parallel monotone-bucket `FlatEdgeMap` + flat CSR `FlatVertTris` in `split`, and parallel projective-hash sharding + flat monotone-bucket region grouping in `stitch`.
  - **Step 4**: Montgomery batch inversion for projective hashing (256 points per inversion), `ApproxPt` leaf-local boundary filter, flat CSR `raw` storage in `to_mesh`, and flat CSR grid + stamp deduplication + exact shared-edge/shared-vertex separation in `self_intersect` (**4.65–5.10×** faster `verify_nsi`).
- **Packaging**: Header-only CMake package (`Krisite::krisite`) with `VERSION 0.1.0` and `GNUInstallDirs` install/export rules (`KRISITE_INSTALL`).

### Verified
- **CI (28/28 jobs PASS)**: Linux (GCC / Clang), macOS arm64 (`macos-15`), Windows (MSVC) (`b=21, b=26`), GMP differential oracles (`55/55` tests), Manifold oracle, ThreadSanitizer (`0` races), UBSan/ASan, Mutation & GMP Mutation suites, Portable (`NO_INTRINSICS + NO_INT128`), Cutbits, Adaptive, Parallel, `n`-ary, Benchmark baseline, `clang-format==22.1.8` (`0` violations).
- **Thingi10K Real-Data Validation**:
  - **CP1 (500/500 pairs, 1,500 ops, `verify_delta=1`)**: `500/500` ok, `0` failures, `0` stops, `500/500` bit-exact hash match, `2,232.2 s` (`37.2 min`, **3.77×** faster than pre-opt `140.3 min`).
  - **CP2b / CP3**: `295/295` ok baselines + stratified `15/15` each verified **100% bit-exact** on latest `main`.
  - **CP4 (50 stratified CP1 pairs, production `verify=OFF`, `t=8`, Colab 4 physical cores)**: `boolean` p50 `436.9 ms` (`39.2K` tris/s), `to_mesh` p50 `153.3 ms`.
- **Head-to-Head vs EMBER++ `v0.1.0` (CPU, same VM, `t=8`, volume rel err ≤ `2.0e-14`)**: Krisite `boolean` **1.54×–7.71×** faster on all 8 workloads (including `Torus100K` **6.37×** soup / **3.70×** full manifold, 3-way chained CSG **3.75×** soup / **2.78×** full manifold), with `8/8` verified manifold indexed outputs.
