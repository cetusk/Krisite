# Krisite — Formal Machine-Checked Proofs (Lean 4)

This directory contains standalone, zero-dependency **Lean 4** formal proofs for the mathematical foundations of Krisite's Next-Generation Exact Architecture:

- **Step 1**: Exact Topological Winding-Number Propagation (`include/krisite/csg/patch_propagate.hpp`)
- **Step 2**: Collision-Localized Exact Boolean Engine (`include/krisite/csg/tri_tri_exact.hpp`, `cdt_2d_exact.hpp`, `localized_boolean.hpp`)
- **Step 3**: 3-Tier Hybrid Exact Vertices (`IPoint`/`LPI`/`TPI`), Adaptive Hybrid `Auto` Router, and VRAM-Resident CUDA Localized Kernels (`include/krisite/geom/hybrid_point.hpp`, `include/krisite/csg/engine_router.hpp`, `src/gpu/cuda_localized.cu`)

## Verification Status

Verified with **Lean 4.37.0** (zero Mathlib, zero external dependencies, **0 `sorry`**, **0 custom axioms**):

```bash
lean formal/lean/KrisiteNextGenProofs.lean
```

All 37 exported theorems (16 in `KrisiteNextGenProofs.lean` + 5 in `KrisiteDelaunayProofs.lean` + 4 in `KrisiteLinalgDdgProofs.lean` + 4 in `KrisitePhase10Proofs.lean` + 4 in `KrisitePhase11Proofs.lean` + 4 in `KrisitePhase12Proofs.lean`) pass with exit code `0` and zero warnings; `#print axioms` confirms every theorem depends exclusively on standard Lean 4 core axioms (`propext`, `Classical.choice`, `Quot.sound`) or zero axioms.

## Theorem Traceability Matrix

| Theorem | Lean 4 Symbol | C++ Implementation | Axioms |
|---|---|---|---|
| **Theorem 1A** (Self-Shell Constant Winding) | `Krisite.Formal.thm1a_winding_constant_on_component` | `patch_propagate.hpp` (`PatchDsu`) | *(none)* |
| **Theorem 1B** (Chained CSG Orientation Flip) | `Krisite.Formal.thm1b_ref_vs_orig_flipped_sound` | `patch_propagate.hpp` (`ref_vs_orig_flipped`) | standard |
| **Theorem 1C** (2D Wedge Exclusion) | `Krisite.Formal.thm1c_wedge_2d_exclusion` | `patch_propagate.hpp` (`edge_is_isolated`) | standard |
| **Theorem 1D** (Plücker `orient3d` Miss) | `Krisite.Formal.thm1d_plucker_orient3d_miss` | `patch_propagate.hpp` (`edge_is_isolated`) | standard |
| **Theorem 2** (Off-Sheet Patch Invariance) | `Krisite.Formal.thm2_offsheet_patch_invariance` | `patch_propagate.hpp`, `localized_boolean.hpp` | *(none)* |
| **Theorem 3** (Zero Boundary Bleed / Zero T-Junctions) | `Krisite.Formal.thm3_zero_boundary_bleed` | `tri_tri_exact.hpp`, `localized_boolean.hpp` | *(none)* |
| **Theorem 4A** (Guigue–Devillers 2003 Exact Overlap) | `Krisite.Formal.thm4a_guigue_devillers_iff` | `tri_tri_exact.hpp` (`tri_tri_intersect_closed`) | standard |
| **Theorem 4B** (Convex Sub-Triangle Containment) | `Krisite.Formal.thm4b_convex_subtri_containment` | `cdt_2d_exact.hpp` (`build_cdt_2d_on_plane`) | standard |
| **Theorem 4C** (Shared-Plane Coplanar Cancellation) | `Krisite.Formal.thm4c_coplanar_exact_cases` | `localized_boolean.hpp` (`comp_emit`) | *(none)* |
| **Theorem 5A** (`HPointWide` Barycenter Interiority) | `Krisite.Formal.thm5a_barycenter_strictly_inside` | `cdt_2d_exact.hpp` (`exact_barycenter_wide`) | standard |
| **Theorem 5B** (Fixed-Width Overflow Freedom $b \in \{21, 26\}$) | `Krisite.Formal.thm5b_bitwidth_no_overflow` | `cdt_2d_exact.hpp` (`lift_dyadic_to_plane`, `HPointWide`) | *(none)* |
| **Theorem 6A** (`tag_exact` Split Preservation) | `Krisite.Formal.thm6a_tag_exact_preserved_by_split` | `polysoup.hpp`, `soup_boolean.hpp` | *(none)* |
| **Theorem 6B** (Convex-Merge Counterexample) | `Krisite.Formal.thm6b_convex_merge_breaks_tag_subset` | `polysoup.hpp` (`s.tag_exact`) | standard |
| **Theorem 7A** (Tier-1 `LPI` Exact Incidence & Collinearity) | `Krisite.Formal.thm7a_lpi_exact_incidence_and_collinearity` | `hybrid_point.hpp` (`lpi_from_edge_plane`) | standard |
| **Theorem 7B** (Tier-1 `LPI` 2-Limb 128-Bit Overflow Freedom) | `Krisite.Formal.thm7b_lpi_bitwidth_no_overflow` | `hybrid_point.hpp` (`LpiPoint`, `orient2d_lll`) | *(none)* |
| **Theorem 8** (Adaptive Hybrid `Auto` Router Exact Equivalence) | `Krisite.Formal.thm8_auto_router_sound` | `engine_router.hpp` (`boolean_mesh_auto`) | *(none)* |

### Phase 9A: Exact `incircle` / `insphere` / SoS / 3D Delaunay (`KrisiteDelaunayProofs.lean`)

| Theorem | Lean 4 Symbol | C++ Implementation | Axioms |
|---|---|---|---|
| **Theorem 9A** (2D `incircle` Exact Algebraic Sign Identity) | `Krisite.Formal.Delaunay.thm9a_incircle_exact_sign` | `predicates.hpp` (`incircle`) | standard |
| **Theorem 9B** (3D `insphere` Exact Algebraic Sign Identity) | `Krisite.Formal.Delaunay.thm9b_insphere_exact_sign` | `predicates.hpp` (`insphere`) | standard |
| **Theorem 9C** (`incircle`/`insphere` Bit-Width Overflow Freedom, $b \in \{21,26\}$) | `Krisite.Formal.Delaunay.thm9c_incircle_insphere_bitwidths` | `widths.hpp` (`kIncircle`, `kInsphere`) | standard |
| **Theorem 9D** (`insphere_sos` Strict Non-Degeneracy) | `Krisite.Formal.Delaunay.thm9d_insphere_sos_nondegenerate` | `predicates.hpp` (`insphere_sos`) | standard |
| **Theorem 9E** (`kTetFace[4][3]` Outward Orientation Parity) | `Krisite.Formal.Delaunay.thm9e_tet_face_outward_parity` | `delaunay3d.hpp` (`kTetFace`) | standard |

### Phase 9B: Sparse Linear Algebra & Discrete Differential Geometry (`KrisiteLinalgDdgProofs.lean`)

| Theorem | Lean 4 Symbol | C++ Implementation | Axioms |
|---|---|---|---|
| **Theorem 9F** ($LDL^T$ PSD / Strict SPD Quadratic Form) | `Krisite.Formal.LinalgDdg.thm9f_ldlt_quadratic_form_nonneg` / `_pos` | `linalg/sparse.hpp` (`SimplicialLDLT`) | standard |
| **Theorem 9G** (Cotangent Edge Nullspace & Dirichlet Energy) | `Krisite.Formal.LinalgDdg.thm9g_laplacian_edge_energy_and_constant_nullspace` | `ddg/surface_ddg.hpp` (`build_cotangent_laplacian`) | standard |
| **Theorem 9H** (Symmetric Dirichlet Elimination Equivalence) | `Krisite.Formal.LinalgDdg.thm9h_dirichlet_elimination_preserves_solution` | `linalg/sparse.hpp` (`apply_dirichlet_symmetric`) | standard |
| **Theorem 9I** (Discrete Gauss–Bonnet Identity) | `Krisite.Formal.LinalgDdg.thm9i_discrete_gauss_bonnet_identity` | `ddg/surface_ddg.hpp` (`compute_curvatures`) | standard |
