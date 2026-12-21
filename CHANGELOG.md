# Changelog

All notable changes to **Krisite** are documented in this file.

## [0.6.5] - 2026-12-22

### Dedicated Point-Cloud Compression Codec (`KRPC` / `.krpc`, 5/5 Clean Sweep vs Google Draco 2.2)
- **Zero-Dependency Dedicated Point-Cloud Codec (`codec/point_cloud_codec.hpp`, 31st module, `-fno-exceptions -fno-rtti` safe)**:
  - **Geometry (`4–24` bits/axis)**: O(N) 3D Morton LSB radix sort + level-by-level adaptive octree with **MPEG G-PCC Planar Mode** (per-axis planar pruning), compact O(1) generation-tagged 6-face neighbor hash table, 32-bit CABAC-style adaptive Binary Arithmetic Coder (zero frequency-table header), and **Isolated Direct-Coding Mode (IDCM)** with per-axis planar-constant shortcut (`same_axis`) and zero hash probes on leaves.
  - **Attributes**: Reversible integer **YCoCg-R** RGB8 colors (`color_bits` 4–8, lossless at 8-bit), equal-area **Octahedral 2D** unit normals (`normal_bits` 6–14), and **LiDAR scalar intensity** (`intensity_bits` 4–16), all predicted via a **K=16 Morton-window closest-2 inverse-distance-squared spatial predictor** + direct-small-symbol compact rANS (`rans.hpp`).
  - **Exactness**: Lossless duplicate multiplicity preservation (`N_out == N_in`), optional `preserve_order` input-index permutation stream, and safe rejection of corrupt/truncated buffers (`tests/codec/test_point_cloud_codec.cpp`, ASan+UBSan clean).
  - **Same-Machine Benchmark (14-bit) vs Google Draco `2.2.0` (`cl=10`) — 5 / 5 Clean Sweep in BOTH Size & Encode Speed**:
    - `LiDAR 64×1024 (65K, geom)`: **`105,698 B` (`12.90 bpp`)** vs Draco `137,260 B` (`16.76 bpp`) — **23.0% smaller & `1.49×` faster enc** (`12.33 vs 18.39 ms`)!
    - `CAD Planes 32K (geom)`: **`78,393 B` (`19.14 bpp`)** vs Draco `86,116 B` (`21.02 bpp`) — **9.0% smaller & `1.57×` faster enc** (`6.18 vs 9.68 ms`)!
    - `Organic Surface 50K (geom)`: **`141,310 B` (`22.61 bpp`)** vs Draco `150,402 B` (`24.06 bpp`) — **6.0% smaller & `1.27×` faster enc**!
    - `Organic Surface 50K (XYZ+RGB8+10b Normals)`: **`266,146 B` (`42.58 bpp`)** vs Draco `269,666 B` (`43.15 bpp`) — **smaller & `2.91×` faster enc** (`15.29 vs 44.57 ms`)!
    - `Random Volume 32K (geom)`: **`118,515 B` (`28.93 bpp`)** vs Draco `119,229 B` (`29.11 bpp`) — **smaller & `1.64×` faster enc**!
- **C11 ABI, Python API & WASM Studio Mode 9 Integration**:
  - Added `krisite_point_cloud_encode_krpc`, `krisite_point_cloud_decode_krpc_info`, `krisite_point_cloud_decode_krpc` (`krisite_c.h/cpp`), plus `krisite.encode_point_cloud` / `krisite.decode_point_cloud(..., as_numpy=...)` with zero-copy NumPy buffer fast-paths (`python/krisite/__init__.py`).
  - Added interactive **`Cloud (.krpc)`** preset (16K Organic `XYZ+RGB+N` & 16K LiDAR `XYZ+Intensity`) in WASM Studio Mode 9 (`docs/demo/index.html`, `demos/wasm/krisite_demo_wasm.cpp`).

## [0.6.4] - 2026-12-22

### Non-Convex & Variable-Radius CAD Fillet, `assume_nsi` Fast CSG & Universal Python Wheels
- **Exact CSG Zero-Copy & `assume_nsi` Fast Path (`9.32 ms` on 20K CSG = `1.76×` faster than Manifold 4.0)** (`localized_boolean.hpp`, `engine_router.hpp`, `krisite_c.h`, `krisite_c.cpp`, `python/krisite/__init__.py`):
  - Eliminated both input `TriMesh` deep copies across `boolean_mesh_auto` and `localized_boolean_mesh` via zero-copy `TriMeshPtrView`, unified a single shared `ThreadPool` across probe + localized boolean, and replaced `std::unordered_map` vertex interning with a flat open-addressing hash table (`FlatIPointMap`).
  - Added ABI-compatible `krisite_boolean_ex(..., assume_nsi_a, assume_nsi_b)` in C11 and `assume_nsi=True` (`assume_nsi_a` / `assume_nsi_b`) in Python `Mesh.union / intersection / difference`.
  - Same-machine `Torus 10K \ Torus 10K` (`20K` tris): `9.94 ms` (default) / **`9.32 ms` (`assume_nsi=True`)** vs Manifold 4.0 (`16.40 ms`) — **`1.65–1.76×` faster** with exact 26-bit integer arithmetic (`vol_rel_diff = 2.72e-09`); `Box \ Sphere`: `2.03 → 1.61 ms`; `Torus 4K ∩ 4K`: `4.68 → 4.05 ms`.
- **General Non-Convex & Variable-Radius CAD Bevel / Rolling-Ball Fillet** (`cad/fillet_bevel.hpp`, `krisite_c.h`, `krisite_c.cpp`, `python/krisite/__init__.py`, `demos/wasm/krisite_demo_wasm.cpp`, `docs/demo/index.html`):
  - Added topological B-Rep planar face recovery, exact Eberly 2D hole-splicing + ear-clipping triangulation, exact rational-quadratic circular-arc edge strips for **both convex and concave (reflex) edges**, smooth Barnhill–Birkhoff–Gordon Coons/spherical 3-valence corner patches, and automatic setback clamping (`-fno-exceptions -fno-rtti` safe).
  - Supports arbitrary non-convex solids (L-brackets, U-channels, notched parts), **genus ≥ 1 hollow frames (`χ = 0` preserved, `MF = 1`)**, selective convex-only / concave-only stress-relief fillets, and **variable-radius fillets** (linear axis gradient + zero-overhead C callback / C++20 `bevel_mesh_variable` lambda API).
  - Added `krisite_mesh_bevel_ex` C11 API, extended `Mesh.bevel(..., radius_end=..., var_axis=..., bevel_convex=..., bevel_concave=..., mode=...)` in Python, 10-case C++ unit test suite (`tests/cad/test_fillet_bevel_v064.cpp`), and interactive 5-preset WASM Studio Mode 10e (`Cube`, `L-Bracket`, `Concave`, `Var-Radius L`, `Frame χ=0`).
- **Universal Python Binary Wheel Packaging & Release Pipeline** (`setup.py`, `pyproject.toml`, `MANIFEST.in`, `scripts/build_wheel.py`, `docs/RELEASING.md`):
  - Configured `setup.py` to emit universal **`py3-none-<platform>`** binary wheels (`849 KB` self-contained `libkrisite_c` bundle covering Python 3.8–3.14 with a single build per OS/arch), added `[tool.cibuildwheel]` multi-OS config, `MANIFEST.in`, isolated wheel build & verification script `scripts/build_wheel.py`, and PyPI Trusted Publisher guide `docs/RELEASING.md`.

## [0.6.3] - 2026-12-21

### Clean-Sweep Engine Acceleration (Beating Manifold 4.0 on 20K CSG, Draco 2.2, and 6/6 vs libigl 2.6)
- **Exact 3D CSG Booleans (`5.1×` faster vs `v0.6.1`, beats Manifold 4.0 on 20K tris!)** (`raycast.hpp`, `patch_propagate.hpp`, `localized_boolean.hpp`, `engine_router.hpp`):
  - Added exact BVH-accelerated raycasting (`winding_split_bvh`), eliminating the 6-grid `RayIndex` build overhead completely while preserving 100% exact integer ray boxes.
  - Added subtree-parallel dual-tree (`collect_dual_subtrees` / `dual_overlaps_subtree`) and self-tree (`collect_self_subtrees` / `self_overlaps_subtree`) BVH collision + parallel BVH build in `engine_router`.
  - Added **Exact 1-Chord Single-Triangle Fast Split** + lazy per-plane local `PlaneTable` in `localized_boolean.hpp` (bypassing general 2D CDT on ~85–90% of colliding triangles in ~150 ns while remaining 100% exact).
  - `Torus 10K \ Torus 10K` (`20K` tris): `55.73 ms (v0.6.1) → 10.92 ms (v0.6.3)` — **1.32–1.49× faster than floating-point Manifold 4.0 (`15.79–16.23 ms`)** with exact 26-bit integer arithmetic (`EX=1 / MF=1 / t1==t2`)!
- **KRS Spatial-Neighborhood Curvature Parallelogram (`dmask & 0x80`, 100% backward-compatible)** (`rans.hpp`, `mesh_codec.hpp`):
  - Per-axis 4-mode adaptive curvature residual predictor (raw / 1D strip delta / 2D `(u,v)` edge-neighbor / 3-vertex `(u,v,opp)` triangle-neighbor curvature): Icosphere 5K `6,504 B` (smaller than Draco `cl=10` `6,606 B`), Torus 16K `8,849 B` (**92.6× STL**, 36% smaller than Draco `cl=10`), Organic Torus 16K `16,014 B` (10% smaller than Draco `cl=7`), with **1.2–3.5× faster encode & 1.5–3.4× faster decode**.
- **Zero-Allocation Stack QEM & Zero-Copy Python Heat Geodesics** (`remesh/remesh_simplify.hpp`, `python/krisite/__init__.py`):
  - Eliminated ~20 heap allocations/collapse in `EditableMesh` (`collect_neighbors_stack`, `edge_tri_count`, stack `satisfies_link_condition` & `collapse_edge`), added O(1) lazy dead-triangle swap-pop compaction & precomputed `tri_cross` (`disjoint_tris_intersect_checked`).
  - **6/6 clean sweep vs libigl 2.6.3**: GWN `2.95×`, Exact SDF `3.91×`, Heat Pre `1.78×`, Heat Solve `1.31×` (`heat_geodesics_into` zero-copy buffer: `0.16 ms` vs `0.21 ms`), SLIM UV `1.39×` + lower distortion, Certified QEM (`NSI=1`) `11.23 ms` vs libigl uncertified `12.55 ms`!

## [0.6.2] - 2026-12-21

### Performance & Compression Optimizations (External Benchmark Gaps Eliminated)
- **Exact 3D CSG Booleans (`2.0–3.8×` faster, bit-exact `EX=1 / MF=1`)** (`tri_tri_exact.hpp`, `patch_propagate.hpp`, `localized_boolean.hpp`, `cdt_2d_exact.hpp`, `engine_router.hpp`):
  - Iterative dual-tree (`dual_overlaps`) and self-tree (`self_overlaps`) BVH traversal + symmetric pair deduplication + fast `shared == 1/2` self-intersection pruning.
  - Exact Theorem 1 untouched-bridge fast path when a source has 0 degenerate triangles and 0 self-intersections (`untouch` **8–9× faster**).
  - Zero-`unordered_map` linear vertex interning for small planes (`V.size() < 32`) + fast 2D straddling pre-reject before `intersect3` in `cdt_2d_exact.hpp`.
  - BVH reuse from `engine_router` and adaptive thread-count capping on small meshes.
  - Same-machine `Torus 10K \ Torus 10K` (20K tris): `55.73 ms → 26.15 ms (t=1) / 14.78 ms (MT)` (within **1.18×** of floating-point Manifold 4.0's `12.52 ms`!).
- **KRS Compact Compression Mode (`kFlagCompactV11`, 100% v1/v2 backward-compatible)** (`rans.hpp`, `mesh_codec.hpp`):
  - Order-1 context rANS for Edgebreaker CLERS (`0.23–0.40 bpt`), per-axis adaptive 2nd-order strip-curvature parallelogram prediction, and direct small-symbol rANS (`u < 32`).
  - `Torus 16,384t`: `18,392 B → 8,853 B` (**92.5× vs STL**, **36% smaller than Google Draco `cl=10`**, **1.5–3.2× faster encode & 1.7–2.4× faster decode**); `Organic Torus 16,384t`: `21,612 B → 16,014 B` (**10% smaller than Draco `cl=7`**).
- **Sparse `SimplicialLDLT` Nested Dissection & `HeatGeodesics`** (`linalg/sparse.hpp`, `ddg/surface_ddg.hpp`):
  - Added $O(n \log n)$ BFS Nested Dissection fill-reducing ordering (`use_nested_dissection = true`), precomputed `inv_d_`, zero-alloc `solve_into()`, and precomputed static per-triangle gradient basis in `HeatGeodesics`.
  - `Torus 4,096t` Heat Geodesics: `precompute 10.80 → 7.29 ms` (**1.75× faster than libigl `12.73 ms`**), `solve 0.50 → 0.26 ms` (`0.144 ms` C++, **faster than libigl `0.28 ms`**).
- **Certified QEM Simplification** (`remesh/remesh_simplify.hpp`):
  - Dead-free differential spatial grid updates, branchless `cell_coord`, and deferred vertex loads cut NSI-certified QEM (`Sphere 5,120t → 1,280t`) from `15.73 → 12.67 ms` (`9.70 ms` native C++).

## [0.6.1] - 2026-12-20

Attribute Preservation, High-Quality Mesh/CAD Reinforcement & Head-to-Head External Comparison Milestone (Phases 18–20).

### Added
- **Phase 18 — End-to-End Mesh Attributes (`include/krisite/attr/mesh_attributes.hpp`, PR #116)**:
  - `AttributedMesh` storing per-face `material_ids` and per-corner (wedge) UVs, crease normals (`compute_crease_normals`), RGBA colors, and named float scalar channels.
  - `boolean_attributed` & `clip_attributed`: exact CSG Booleans and plane clipping with exact `tri_src`/`tri_tag` barycentric corner transfer, seam preservation, automatic cavity normal orientation flip, and cap planar UVs/materials (`uv_err = 2.29e-08`, `min_ndot = 0.981`, `MF=1`).
  - `simplify_attributed_qem`: Certified NSI QEM with material- & facing-aware BVH barycentric projection preventing UV seam bleed.
  - **KRS v2 Attributed Compression (`encode_attributed_krs` / `decode_attributed_krs`)**: 100% backward-compatible with KRS v1; Edgebreaker-ordered vertex-base + sparse seam-override + geometry-predicted octahedron normals + rANS + CRC-32 (**6.9× smaller than attributed `.glb`** with all 5 attribute channels).
  - Standard Attributed OBJ (`v`/`vt`/`vn`/`usemtl`) & glTF 2.0 `.glb` (`POSITION`/`NORMAL`/`TEXCOORD_0`/`COLOR_0`, seam-split vertices).
- **Phase 19 — High-Quality Mesh Generation & CAD Reinforcement (`param/uv_param.hpp`, `remesh/tet_quality.hpp`, `cad/fillet_bevel.hpp`, PR #117)**:
  - `parameterize_slim`: Locally Injective Symmetric Dirichlet UV optimization (Rabinovich et al. 2017) with exact flip-barrier Armijo backtracking (`0` flipped triangles guaranteed; hemisphere `E_SD: 2.6819 -> 2.0662`).
  - `optimize_tet_mesh` & `tetrahedralize_quality`: Boundary-preserving 2–3 / 3–2 bistellar flips + ODT & min-dihedral interior smoothing (`min_dihedral: 1.19° -> 19.28°`, `slivers: 64 -> 0`, `mean_rr: 0.493 -> 0.703`, exact volume preserved).
  - `bevel_polyhedron`: Polyhedral edge chamfer (`segments=1`) and circular-arc rolling-ball fillet (`segments>=2`) with corner rounding (`MF=1`).
- **Phase 20 — Ecosystem Integration & External Head-to-Head Benchmarks (`docs/COMPARISON.md`, `scripts/bench_compare_external.py`)**:
  - Exposed SLIM UV (`method=3`), `krisite_mesh_bevel`, and `krisite_mesh_tetrahedralize_quality` in C11 ABI & Python bindings; expanded `bench/full_suite_bench.cpp` to **19 engines**; upgraded Live Demo Studio `10. Geo Lab` with interactive **Fillet/Bevel**.
  - Added reproducible same-machine head-to-head comparison against **Manifold 4.0.0**, **Google Draco 2.2.0**, and **libigl 2.6.3**.

### Fixed
- `include/krisite/csg/localized_boolean.hpp`: Populated exact `(et.src, et.tag)` on colliding 2D-CDT sub-triangles so `SoupMesh::tri_src` / `tri_tag` are accurate on both untouched and colliding faces.
- `include/krisite/io/mesh_io.hpp`: Enlarged `write_stl_ascii` formatting buffer (`256 -> 384`) to eliminate GCC 13 `-Wformat-truncation` warning.

## [0.6.0] - 2026-12-20

Universal Computational Geometry Milestone (Phases 14–17): 3D Voronoi/Power/CVT, Welzl/OBB/GJK-EPA/Minkowski, 2D geometry suite, UV parameterization, Laplace–Beltrami spectral geometry & HKS, geodesic shortest paths, MCF skeleton, PCA-initialized rigid ICP, NURBS curves/surfaces, Loop & Catmull–Clark subdivision, QEF Dual Contouring, volumetric 3D tetrahedralization, full C11/Python exposure, and **10-Mode Live Demo Studio (`10. Geo Lab`)**.

### Added
- **Phase 14 (`voronoi/voronoi3d.hpp`, `collision/bounding_gjk.hpp`, `geom2d/geom2d.hpp`)**:
  - 3D Clipped Voronoi, weighted Power (Laguerre) diagrams, and Lloyd CVT relaxation (`vol_err = 1.78e-15`, `MF=1`).
  - Exact Welzl minimum enclosing sphere, convex-hull + 2D-caliper minimum-volume OBB, GJK closest distance & outward-certified EPA penetration depth, and exact convex Minkowski sum/difference.
  - Full 2D geometry suite: 2D Convex Hull, Bowyer–Watson Delaunay, clipped 2D Voronoi, planar-arrangement non-convex Boolean operations, self-intersection-free polygon offset, and polygon-with-holes triangulation.
- **Phase 15 (`param/uv_param.hpp`, `spectral/spectral_geo.hpp`)**:
  - Tutte harmonic disk, LSCM conformal, and ARAP-UV isometric parameterization with distortion metrics.
  - Shift-Invert Subspace Iteration Laplace–Beltrami eigenpairs + HKS, surface geodesic shortest path with curve shortening, Conformalized MCF skeleton contraction, and PCA-initialized Kabsch rigid ICP (`RMS = 3.65e-16`).
- **Phase 16 (`cad/nurbs_subdiv.hpp`, `remesh/dual_contouring_tet.hpp`)**:
  - NURBS curves (Cox–de Boor, exact derivatives, Boehm knot insertion, exact circle `err = 4.4e-16`) & surfaces, Loop and Catmull–Clark subdivision surfaces.
  - Sharp-feature-preserving QEF Dual Contouring (`corner_err = 0.0e+00`, `MF=1`) and volumetric 3D tetrahedral meshing (`Delaunay3D + GWN`) for closed non-convex solids.
- **Phase 17 (Full Ecosystem Integration)**:
  - Exposed Phase 14–16 engines across pure C11 ABI (`krisite_c.h`), Python bindings (`python/krisite/`), 16-engine `bench/full_suite_bench.cpp`, and **Mode 10 (`10. Geo Lab`)** in the WebAssembly Live Demo Studio.

## [0.5.2] - 2026-12-19

Ecosystem, C11/Python API expansion, packaging, and benchmark suite release.

### Added
- **Expanded Pure C11 ABI (`include/krisite/krisite_c.h`, `src/c_api/krisite_c.cpp`)**:
  - Exposed Phase 9–13 engines: `krisite_mesh_load_file` / `load_bytes` / `save_file` (`.krs`/`.glb`/`.stl`/`.ply`/`.obj`), `krisite_mesh_encode_krs` / `decode_krs`, `krisite_convex_hull_3d`, `krisite_mesh_fill_holes`, `krisite_mesh_simplify_qem`, `krisite_mesh_sdf_eval` (cached Exact SDF BVH), `krisite_mesh_heat_geodesics` (cached `HeatGeodesics`), and `krisite_mesh_euler_characteristic`.
  - Upgraded default `krisite_boolean()` (when `merge_coplanar == 0`) to use the localized auto Boolean engine (`boolean_mesh_auto`).
- **Python Package, Wheel Build & Zero-Dep CLI (`pyproject.toml`, `setup.py`, `python/krisite/`)**:
  - PEP 517 CMake-backed packaging (`pip install .`) bundling `libkrisite_c` inside `krisite/_lib/`.
  - Python `Mesh` methods: `load`, `from_bytes`, `save`, `encode_krs`, `decode_krs`, `fill_holes`, `simplify`, `sdf`, `heat_geodesics`, `euler_characteristic`, plus `krisite.convex_hull()`.
  - Zero-dependency CLI (`python -m krisite` / `krisite`): `info`, `convert`, `seal`, and `simplify`.
- **Full-Suite Phase 0–13 Benchmark (`bench/full_suite_bench.cpp`)**: Self-contained single-command benchmark outputting a Markdown table across all 10 engines.
- **Cross-Platform C ABI CI & Smoke Script (`tests/c_api/test_c_api_bridge.cpp`, `scripts/smoke_c_python.sh`)**: Registered `c_api_bridge` in `ctest` (verified across all Linux/macOS/Windows/ASan+UBSan/`b=21`/`b=26` CI matrices) and added `scripts/smoke_c_python.sh` for strict C11 + Python/CLI verification.

### Changed
- **Mesh Codec Format Renamed (`KRMC` → `KRS` / `.krs`) (PR #110)**: Standardized the Krisite compressed mesh file extension to 3 letters (`.krs`, magic `"KRS\0"`) to match `.obj`/`.stl`/`.ply`/`.glb`/`.drc` conventions.
- **English README (`README_en.md`)**: Synchronized with Phases 0–13, `.krs` codec, C11/Python API & CLI, and 9-mode Live Demo Studio.

## [0.5.1] - 2026-12-19

Feature & performance release adding **Zero-Dependency Exact Manifold Mesh Compression (`krisite::codec`)**, **Standard Mesh I/O (`krisite::io`)**, **Live Demo 4 (`9. Codec / I/O`)**, and **Studio-Wide Undo/Redo + Blender-Style Direct Manipulation UX**.

### Added
- **Exact Manifold Mesh Codec (`include/krisite/codec/rans.hpp`, `mesh_codec.hpp` — `KRMC` v1)**:
  - Single-pass arbitrary-genus, multi-component Edgebreaker (`C/R/L/E/S/M` boundary-loop zip surgery + automatic lossless indexed fallback for open/non-manifold meshes): **`1.09–1.28` bits/tri** topology on high-res spheres/tori.
  - Parallelogram prediction on exact `IPoint` ($b$-bit bit-lossless) and quantized `Vec3d` (`8–26` bit) with separate X/Y/Z ZigZag 32-bit byte-aligned rANS streams and IEEE CRC-32 integrity checks (**`33.4×–35.8×`** smaller than Binary STL, **`16.1×–17.3×`** smaller than `.glb`, **`0.33–0.80 ms`** WASM decode).
- **Zero-Dependency Standard Mesh I/O (`include/krisite/io/mesh_io.hpp`)**:
  - Wavefront **OBJ** (n-gon fan triangulation & negative indices), **STL** (Binary & ASCII with exact float-bit vertex welding), **PLY** (ASCII, `binary_little_endian`, and Stanford 3D Scanning Repository `binary_big_endian` + optional RGB vertex colors), and **glTF 2.0 Binary (`.glb`)** read/write + auto-detect loader.
- **Live Demo Studio Upgrades (PR #108–#109)**:
  - **Mode 9 (`9. Codec / I/O`)**: Live quantization bit scrubbing (`8–26 bit`), Edgebreaker Spiral traversal map, quantization error heatmap, real-time format size comparison bars, 1-click `.krmc`/`.glb`/`.stl`/`.ply`/`.obj` export, viewport drag-and-drop import, and cross-mode `→ CSG / → ARAP / → Sculpt / ✦ Seal Holes` pipeline.
  - **Full Undo / Redo (`Ctrl+Z` / `Ctrl+Y` / `Ctrl+Shift+Z`)** across Exact CSG, Live ARAP, and NSI Clay Sculpt.
  - **Blender-Style UX & Multi-Angle Optimizations (PR #108)**: Translucent Fresnel glass cutter, live inline SVG mouse HUD, 3D studio CAD floor grid, keyboard hotkeys (`1`–`9`, `Space`, `0`, `F`, `G/R/S`), release-time sculpt Layer 1 NSI repair + QEM tidy, WASM algorithmic caches, and `-Os -flto -fno-rtti -fno-exceptions -sMALLOC=emmalloc` keeping all 9 modes under **1 MB** (`993 KB`).

## [0.5.0] - 2026-12-18

Major release transforming Krisite into a **Comprehensive Exact-Certified 3D Computational Geometry Engine** (Phases 9–12) with **37/37 Lean 4.37.0 formal proofs** and an interactive **WebAssembly + WebGL2 Live Demo Studio** on GitHub Pages (`https://cetusk.github.io/Krisite/demo/`).

### Added
- **Next-Gen Exact Boolean Architecture (PR #101–#103)**:
  - Topological winding-number propagation (14.07× ray reduction), collision-localized N-ary exact Boolean engine (zero octree, 26–55× CPU speedup), 3-Tier hybrid exact vertices (`IPoint` / 128-bit `LPI` / `TPI`), adaptive `Auto` router, VRAM-resident CUDA 3-kernel pipeline (`Torus100K` `108.4 ms`, `Torus500K` `493.3 ms` on Tesla T4, `EX=1 / MF=1`), and Lean 4 Thms 1–16.
- **Phase 9A — Exact Predicates, 3D Convex Hull & 3D Delaunay (PR #104)**:
  - Exact `incircle`, `insphere`, and Simulation-of-Simplicity (`insphere_sos`) in `geom/predicates.hpp`.
  - Exact 3D Quickhull (`geom/convex_hull.hpp`, guaranteed `MF=1 / χ=2`) and exact 3D Bowyer–Watson Delaunay tetrahedralization (`delaunay/delaunay3d.hpp`, 100% cospherical lattice safe) + Lean 4 Thms 9A–9E.
- **Phase 9B — Zero-Dep Sparse Linear Algebra & Discrete Differential Geometry (PR #104)**:
  - `linalg/sparse.hpp`: canonical `CsrMatrix`, `reverse_cuthill_mckee`, elimination-tree `SimplicialLDLT` (with SPD regularization), deterministic parallel `solve_pcg` (`None`/`Jacobi`/`IC0`).
  - `ddg/surface_ddg.hpp`: `SurfaceTopology`, NaN-safe cotangent Laplacian, Mixed Voronoi mass matrix, Gaussian/Mean curvatures (Gauss–Bonnet err `1.49e-13`), prefactored `HeatGeodesics`, `harmonic_interpolate`, `biharmonic_interpolate` + Lean 4 Thms 9F–9I.
- **Phase 10 — Point-Cloud Reconstruction, Exact Repair & Certified Remeshing (PR #106)**:
  - `reconstruct/surface_reconstruct.hpp`: Unoriented point-cloud normal estimation (3D KD-tree k-NN + 3×3 Jacobi PCA + Hoppe MST + `PointCloudGwn` outward orientation), ambiguity-free Kuhn 6-tet Marching Tetrahedra (`extract_isosurface_mt6`, `MF=1`), `reconstruct_point_cloud_gwn`, exact 3D Alpha Shapes (`reconstruct_alpha_shape`).
  - `repair/mesh_repair.hpp`: `resolve_self_intersections_exact` (Layer 1 N-ary self-union), `fill_holes_biharmonic` (Liepa 2003 DP + Biharmonic $C^1$ fairing), `solidify_open_mesh_gwn`.
  - `remesh/remesh_simplify.hpp`: Feature-preserving `isotropic_remesh` (Botsch–Kobbelt + Link Condition) & `simplify_qem_certified` (Garland–Heckbert QEM + strict Link Condition + local 3D NSI guard) + Lean 4 Thms 10A–10D.
- **Phase 11 — Exact Topological Data Analysis & Persistent Homology (PR #106)**:
  - `tda/homology.hpp`: `SimplicialComplex`, exact $\mathbb{Z}_2$ and prime-field $\mathbb{Z}_p$ homology (detecting 2-torsion on $\mathbb{R}P^2$), `analyze_surface_topology` (orientability + $O(V+F)$ Tree–Cotree $2g$ generator loops).
  - `tda/persistent_homology.hpp`: Clearing-optimized `compute_persistence_z2`, `vietoris_rips_persistence`, exact 3D `alpha_complex_3d_persistence` (Phase 9A Delaunay + Gabriel propagation), `sublevel_set_persistence`, exact `bottleneck_distance` (Hopcroft–Karp), exact `wasserstein_distance` (Hungarian), and `prune_topological_noise` + Lean 4 Thms 11A–11D.
- **Phase 12 — Deformation, Sculpting, Exact CAD Modeling & Exact SDF / ACD (PR #106)**:
  - `deform/mesh_deform.hpp`: Exact $SO(3)$ polar decomposition, `deform_arap` (prefactored `SimplicialLDLT` + global Kabsch init), `deform_biharmonic`, 3D Mean Value Coordinates `deform_cage_mvc`, Corotated Elastic / von Mises Elasto-Plastic `step_tet_fem`, Dynamic Topology `sculpt_brush_stroke` with Layer 1 automatic NSI self-intersection repair.
  - `cad/cad_modeling.hpp`: `extrude_polygon_2d`, `revolve_profile_2d`, `loft_sections`, `sweep_along_path`, `offset_solid_exact`, `shell_solid_exact`, single-pass N-ary `chamfer_sharp_edges_exact`.
  - `sdf/exact_sdf_acd.hpp`: `ExactSdf` (AABB BVH + `MeshGwn`), `compute_distance_and_penetration`, `approximate_convex_decomposition` + Lean 4 Thms 12A–12D (**37/37 Lean 4 theorems verified, 0 `sorry`, 0 custom axioms**).
- **Interactive Browser Live Demo Studio (PR #105–#107)**:
  - Zero-dependency Emscripten WASM + WebGL2 Studio hosted at `https://cetusk.github.io/Krisite/demo/` covering all 8 modes (Phase 1–12), live TDA Persistence Barcode, and **Direct-Touch 3D manipulation** (click-to-carve/stamp exact CSG, direct 3D drag Solid B, direct 3D ARAP vertex grab, direct clay sculpting with NSI auto-repair, and live Exact SDF hover probe).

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
