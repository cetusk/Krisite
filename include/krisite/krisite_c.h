/* Krisite — C ABI (Phase 7 / v0.3.0)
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

/* Exact plane clip keeping side (p - origin) . normal >= 0 (keep_positive != 0) or <= 0. */
KRISITE_C_API krisite_mesh_t* krisite_clip_plane(const krisite_mesh_t* mesh, double px, double py,
                                                 double pz, double nx, double ny, double nz,
                                                 int keep_positive, int merge_coplanar);

#ifdef __cplusplus
}
#endif

#endif /* KRISITE_KRISITE_C_H */
