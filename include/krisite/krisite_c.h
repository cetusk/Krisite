/* Krisite — C ABI (Phase 0-17 / v0.6.5)
 *
 * Pure C99/C11 interface for Python, Rust, C#, and CAD/DCC plugins.
 * Enable building the library with -DKRISITE_BUILD_C_API=ON.
 */
#ifndef KRISITE_KRISITE_C_H
#define KRISITE_KRISITE_C_H

#include <stddef.h>
#include <stdint.h>

#if defined(_WIN32) || defined(__CYGWIN__)
#if defined(KRISITE_C_API_EXPORTS)
#define KRISITE_C_API __declspec(dllexport)
#elif defined(KRISITE_C_API_STATIC)
#define KRISITE_C_API
#else
#define KRISITE_C_API __declspec(dllimport)
#endif
#elif defined(__GNUC__) || defined(__clang__)
#define KRISITE_C_API __attribute__((visibility("default")))
#else
#define KRISITE_C_API
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef struct krisite_mesh krisite_mesh_t;

typedef enum krisite_bool_op {
    KRISITE_OP_UNION = 0,
    KRISITE_OP_INTERSECTION = 1,
    KRISITE_OP_DIFFERENCE = 2
} krisite_bool_op_t;

typedef struct krisite_bool_options {
    int threads;        /* 0 or 1 = sequential; >=2 = worker threads */
    int use_gpu;        /* 0 = CPU, non-zero = use CUDA GPU if available */
    int merge_coplanar; /* non-zero = run coplanar re-merging (SPEC §6.4) */
} krisite_bool_options_t;

KRISITE_C_API const char* krisite_version(void);
KRISITE_C_API int krisite_coord_bits(void);
KRISITE_C_API int krisite_gpu_available(void);
KRISITE_C_API const char* krisite_last_error(void);
KRISITE_C_API void krisite_free_bytes(uint8_t* data);

KRISITE_C_API krisite_bool_options_t krisite_bool_options_default(void);

/* Create a mesh from interleaved double[3 * vertex_count] and uint32_t[3 * triangle_count]. */
KRISITE_C_API krisite_mesh_t* krisite_mesh_create_double(const double* vertices_xyz,
                                                         size_t vertex_count,
                                                         const uint32_t* triangles_ijk,
                                                         size_t triangle_count);
KRISITE_C_API void krisite_mesh_destroy(krisite_mesh_t* mesh);

KRISITE_C_API size_t krisite_mesh_vertex_count(const krisite_mesh_t* mesh);
KRISITE_C_API size_t krisite_mesh_triangle_count(const krisite_mesh_t* mesh);

/* Copy vertex coordinates / triangle indices into caller-owned buffers. Returns 1 on success. */
KRISITE_C_API int krisite_mesh_copy_vertices_double(const krisite_mesh_t* mesh, double* out_xyz,
                                                    size_t max_vertices);
KRISITE_C_API int krisite_mesh_copy_triangles(const krisite_mesh_t* mesh, uint32_t* out_ijk,
                                              size_t max_triangles);

KRISITE_C_API int krisite_mesh_is_manifold(const krisite_mesh_t* mesh);
KRISITE_C_API int64_t krisite_mesh_euler_characteristic(const krisite_mesh_t* mesh);
KRISITE_C_API double krisite_mesh_signed_volume(const krisite_mesh_t* mesh);
KRISITE_C_API size_t krisite_mesh_shell_count(const krisite_mesh_t* mesh);

/* Exact point-in-solid & winding number queries in world double coordinates. */
KRISITE_C_API int krisite_mesh_contains_point(const krisite_mesh_t* mesh, double x, double y,
                                              double z, int include_boundary);
KRISITE_C_API int krisite_mesh_winding_number(const krisite_mesh_t* mesh, double x, double y,
                                              double z);
/* Real-valued Generalized Winding Number (works on open/cracked meshes). */
KRISITE_C_API double krisite_mesh_gwn(const krisite_mesh_t* mesh, double x, double y, double z,
                                      double beta);

/* Exact Boolean operation on two meshes. Returns NULL on error (see krisite_last_error()). */
KRISITE_C_API krisite_mesh_t* krisite_boolean(const krisite_mesh_t* a, const krisite_mesh_t* b,
                                              krisite_bool_op_t op,
                                              const krisite_bool_options_t* opt);

/* Exact Boolean operation with explicit non-self-intersecting input hints (assume_nsi_a/b != 0
 * skips self-intersection BVH traversal on clean manifold inputs while preserving exact 26-bit
 * integer arithmetic and manifold guarantees). */
KRISITE_C_API krisite_mesh_t* krisite_boolean_ex(const krisite_mesh_t* a, const krisite_mesh_t* b,
                                                 krisite_bool_op_t op,
                                                 const krisite_bool_options_t* opt,
                                                 int assume_nsi_a, int assume_nsi_b);

/* Exact plane clip keeping side (p - origin) . normal >= 0 (keep_positive != 0) or <= 0. */
KRISITE_C_API krisite_mesh_t* krisite_clip_plane(const krisite_mesh_t* mesh, double px, double py,
                                                 double pz, double nx, double ny, double nz,
                                                 int keep_positive, int merge_coplanar);

/* ---- Phase 13: Standard Mesh I/O (OBJ / STL / PLY / GLB / KRS) & KRS Codec ---- */

/* Auto-detect format (.krs / .glb / .stl / .ply / .obj) from file contents or path extension. */
KRISITE_C_API krisite_mesh_t* krisite_mesh_load_file(const char* path);
KRISITE_C_API krisite_mesh_t* krisite_mesh_load_bytes(const uint8_t* data, size_t size,
                                                      const char* filename_hint);

/* Save mesh by path extension (.krs / .glb / .stl / .ply / .obj). quant_bits (8..26) applies to
 * .krs (default 14 when <= 0). Returns 1 on success, 0 on error. */
KRISITE_C_API int krisite_mesh_save_file(const krisite_mesh_t* mesh, const char* path,
                                         int quant_bits);

/* Encode mesh to KRS compressed binary buffer. Free *out_data with krisite_free_bytes(). */
KRISITE_C_API int krisite_mesh_encode_krs(const krisite_mesh_t* mesh, int quant_bits,
                                          uint8_t** out_data, size_t* out_size);
KRISITE_C_API krisite_mesh_t* krisite_mesh_decode_krs(const uint8_t* data, size_t size);

/* ---- Phase 9-12: Convex Hull, Repair, Certified QEM, Exact SDF & Heat Geodesics ---- */

/* Exact 3D Quickhull from interleaved double[3 * point_count]. Guaranteed MF=1 / chi=2. */
KRISITE_C_API krisite_mesh_t* krisite_convex_hull_3d(const double* points_xyz, size_t point_count);

/* Fill open boundary holes (optionally C1 biharmonic-faired when fair_biharmonic != 0). */
KRISITE_C_API krisite_mesh_t* krisite_mesh_fill_holes(const krisite_mesh_t* mesh,
                                                      int fair_biharmonic);

/* Certified QEM mesh simplification (with optional local 3D self-intersection rejection). */
KRISITE_C_API krisite_mesh_t* krisite_mesh_simplify_qem(const krisite_mesh_t* mesh,
                                                        size_t target_triangles,
                                                        int prevent_self_intersection);

/* Batch Exact Signed Distance Field evaluation (negative inside, positive outside).
 * query_xyz has 3 * query_count doubles; out_sdf has query_count doubles. Returns 1 on success. */
KRISITE_C_API int krisite_mesh_sdf_eval(const krisite_mesh_t* mesh, const double* query_xyz,
                                        size_t query_count, double* out_sdf, int threads);

/* DDG Heat Method geodesic distances from source_vertex to every vertex (out_dist[max_vertices]).
 * Returns 1 on success. */
KRISITE_C_API int krisite_mesh_heat_geodesics(const krisite_mesh_t* mesh, uint32_t source_vertex,
                                              double* out_dist, size_t max_vertices);

/* ---- Phase 14-16: Bounding/GJK-EPA/Minkowski, UV, Spectral/HKS, Subdiv, MCF, ICP & TetMesh ----
 */

/* Welzl exact minimum enclosing sphere of mesh vertices. Returns 1 on success. */
KRISITE_C_API int krisite_mesh_bounding_sphere(const krisite_mesh_t* mesh, double out_center_xyz[3],
                                               double* out_radius);

/* Minimum-volume Oriented Bounding Box (axes stored row-major: 3 unit vectors). */
KRISITE_C_API int krisite_mesh_obb(const krisite_mesh_t* mesh, double out_center_xyz[3],
                                   double out_axes_9[9], double out_half_extents_3[3]);

/* GJK shortest distance / EPA penetration depth between two convex meshes. */
KRISITE_C_API int krisite_gjk_epa(const krisite_mesh_t* a, const krisite_mesh_t* b,
                                  int* out_intersecting, double* out_dist_or_pen,
                                  double out_normal_xyz[3], double out_closest_a_xyz[3],
                                  double out_closest_b_xyz[3]);

/* Exact convex Minkowski sum A (+) B (guaranteed MF=1 / chi=2). */
KRISITE_C_API krisite_mesh_t* krisite_minkowski_sum(const krisite_mesh_t* a,
                                                    const krisite_mesh_t* b);

/* UV parameterization for disk-topology open mesh:
 * method 0=Tutte, 1=LSCM, 2=ARAP-UV, 3=SLIM (Symmetric Dirichlet, 0 flips).
 * Writes interleaved [u, v] into out_uv_2v[2 * max_vertices]. Returns 1 on success. */
KRISITE_C_API int krisite_mesh_parameterize_uv(const krisite_mesh_t* mesh, int method,
                                               double* out_uv_2v, size_t max_vertices);

/* Smallest num_modes Laplace-Beltrami eigenvalues (0 <= lambda_0 <= ...). Returns 1 on success. */
KRISITE_C_API int krisite_mesh_laplace_eigenvalues(const krisite_mesh_t* mesh, size_t num_modes,
                                                   double* out_evals);

/* Heat Kernel Signature HKS(v, time_t) using num_modes Laplace-Beltrami eigenpairs. */
KRISITE_C_API int krisite_mesh_hks(const krisite_mesh_t* mesh, size_t num_modes, double time_t,
                                   double* out_hks, size_t max_vertices);

/* Loop triangle subdivision surface (levels >= 1). */
KRISITE_C_API krisite_mesh_t* krisite_mesh_subdivide_loop(const krisite_mesh_t* mesh, int levels);

/* Conformalized Mean Curvature Flow skeleton contraction. */
KRISITE_C_API krisite_mesh_t* krisite_mesh_mcf_skeleton(const krisite_mesh_t* mesh, int iterations);

/* PCA-initialized Kabsch rigid ICP registration (src -> dst). */
KRISITE_C_API int krisite_icp_rigid(const double* src_xyz, size_t src_count, const double* dst_xyz,
                                    size_t dst_count, double out_rot_9[9], double out_trans_3[3],
                                    double* out_rms);

/* Volumetric 3D tetrahedralization of a closed surface mesh (reports tet count & volume). */
KRISITE_C_API int krisite_mesh_tetrahedralize(const krisite_mesh_t* mesh, int grid_res,
                                              size_t* out_vert_count, size_t* out_tet_count,
                                              double* out_total_volume);

/* Quality-optimized 3D tetrahedralization (2-3/3-2 bistellar flips + ODT smoothing). */
KRISITE_C_API int krisite_mesh_tetrahedralize_quality(
    const krisite_mesh_t* mesh, int grid_res, int opt_iterations, size_t* out_vert_count,
    size_t* out_tet_count, double* out_total_volume, double* out_min_dihedral_deg,
    double* out_mean_radius_ratio, size_t* out_sliver_count);

/* Polyhedral edge chamfer bevel (segments=1) or circular-arc rolling-ball fillet (segments>=2).
 * Automatically supports both convex and non-convex closed polyhedra (MF=1). */
KRISITE_C_API krisite_mesh_t* krisite_mesh_bevel(const krisite_mesh_t* mesh, double radius,
                                                 int segments, double sharp_angle_deg,
                                                 int round_corners);

/* Extended general bevel / rolling-ball fillet with non-convex, selective convex/concave edge
 * filtering, and linear variable-radius interpolation along (axis_x, axis_y, axis_z).
 * mode: 0 = Auto, 1 = ConvexHalfSpace, 2 = GeneralMesh. */
KRISITE_C_API krisite_mesh_t* krisite_mesh_bevel_ex(const krisite_mesh_t* mesh, double radius,
                                                    double radius_end, int variable_radius,
                                                    double axis_x, double axis_y, double axis_z,
                                                    int segments, double sharp_angle_deg,
                                                    int round_corners, int bevel_convex,
                                                    int bevel_concave, int mode);

/* Dedicated Point-Cloud Compression Codec (KRPC / .krpc, v0.6.5):
 * Adaptive 3D Morton octree + MPEG G-PCC Planar Mode + 6-neighbor binary arithmetic coding +
 * IDCM + optional RGB8 (YCoCg-R), octahedral normals & LiDAR scalar intensities.
 * Caller owns *out_bytes and must release via krisite_free_bytes(). Returns 1 on success. */
KRISITE_C_API int krisite_point_cloud_encode_krpc(const double* points_xyz, size_t point_count,
                                                  const uint8_t* colors_rgb_or_null,
                                                  const double* normals_xyz_or_null,
                                                  const float* intensities_or_null, int coord_bits,
                                                  int color_bits, int normal_bits,
                                                  int intensity_bits, int preserve_order,
                                                  uint8_t** out_bytes, size_t* out_size);

/* Inspect header metadata of a .krpc buffer without full decoding. Returns 1 on success. */
KRISITE_C_API int krisite_point_cloud_decode_krpc_info(const uint8_t* data, size_t size,
                                                       size_t* out_point_count, int* out_coord_bits,
                                                       int* out_has_colors, int* out_has_normals,
                                                       int* out_has_intensities);

/* Decode a .krpc buffer into caller-owned buffers (optional attribute outputs may be NULL).
 * Returns 1 on success. */
KRISITE_C_API int krisite_point_cloud_decode_krpc(
    const uint8_t* data, size_t size, double* out_points_xyz, uint8_t* out_colors_rgb_or_null,
    double* out_normals_xyz_or_null, float* out_intensities_or_null, size_t max_points);

#ifdef __cplusplus
}
#endif

#endif /* KRISITE_KRISITE_C_H */
