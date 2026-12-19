/* Pure C11 test suite for krisite_c.h (Phase 0-13 / v0.5.2) */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "krisite/krisite_c.h"

static krisite_mesh_t* make_box(double x0, double y0, double z0, double x1, double y1, double z1) {
    const double v[24] = {
        x0, y0, z0, x1, y0, z0, x1, y1, z0, x0, y1, z0,
        x0, y0, z1, x1, y0, z1, x1, y1, z1, x0, y1, z1,
    };
    const uint32_t t[36] = {
        0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4,
        3, 7, 6, 3, 6, 2, 0, 4, 7, 0, 7, 3, 1, 2, 6, 1, 6, 5,
    };
    return krisite_mesh_create_double(v, 8, t, 12);
}

int main(void) {
    printf("krisite_c version=%s b=%d gpu=%d\n", krisite_version(), krisite_coord_bits(),
           krisite_gpu_available());

    krisite_mesh_t* a = make_box(0.0, 0.0, 0.0, 2.0, 2.0, 2.0);
    krisite_mesh_t* b = make_box(1.0, 0.0, 0.0, 3.0, 2.0, 2.0);
    if (!a || !b) return 1;

    /* 1. Exact Boolean (default localized auto path + merge_coplanar=1 path) */
    krisite_bool_options_t opt_fast = krisite_bool_options_default();
    krisite_mesh_t* u_fast = krisite_boolean(a, b, KRISITE_OP_UNION, &opt_fast);
    if (!u_fast || !krisite_mesh_is_manifold(u_fast) ||
        fabs(krisite_mesh_signed_volume(u_fast) - 12.0) > 1e-4 ||
        krisite_mesh_euler_characteristic(u_fast) != 2) {
        fprintf(stderr, "fast boolean failed: %s\n", krisite_last_error());
        return 2;
    }

    krisite_bool_options_t opt = krisite_bool_options_default();
    opt.merge_coplanar = 1;
    krisite_mesh_t* u = krisite_boolean(a, b, KRISITE_OP_UNION, &opt);
    if (!u) {
        fprintf(stderr, "boolean failed: %s\n", krisite_last_error());
        return 2;
    }
    const double vu = krisite_mesh_signed_volume(u);
    const int mf = krisite_mesh_is_manifold(u);
    const size_t nt = krisite_mesh_triangle_count(u);
    printf("C11 union (merge_coplanar=1): T=%zu vol=%.6f manifold=%d chi=%lld\n", nt, vu, mf,
           (long long)krisite_mesh_euler_characteristic(u));
    if (!mf || fabs(vu - 12.0) > 1e-4 || nt != 12) return 3;

    /* 2. Plane clip, point queries, GWN & Exact SDF */
    krisite_mesh_t* cut = krisite_clip_plane(u, 1.5, 0.0, 0.0, 1.0, 0.0, 0.0, 1, 1);
    if (!cut || !krisite_mesh_is_manifold(cut) ||
        fabs(krisite_mesh_signed_volume(cut) - 6.0) > 1e-4) {
        return 4;
    }
    if (!krisite_mesh_contains_point(u, 1.5, 1.0, 1.0, 1)) return 5;
    if (krisite_mesh_contains_point(u, 5.0, 1.0, 1.0, 1)) return 6;
    if (fabs(krisite_mesh_gwn(u, 1.5, 1.0, 1.0, 2.0) - 1.0) > 1e-3) return 7;
    if (fabs(krisite_mesh_gwn(u, 5.0, 1.0, 1.0, 2.0)) > 1e-3) return 8;

    const double qpts[6] = {1.5, 1.0, 1.0, 5.0, 1.0, 1.0};
    double sdf_out[2] = {0.0, 0.0};
    if (!krisite_mesh_sdf_eval(u, qpts, 2, sdf_out, 1)) return 9;
    if (!(sdf_out[0] < -0.9 && sdf_out[0] > -1.1) || fabs(sdf_out[1] - 2.0) > 1e-4) {
        fprintf(stderr, "unexpected sdf: %.6f, %.6f\n", sdf_out[0], sdf_out[1]);
        return 10;
    }

    /* 3. Heat Geodesics */
    const size_t nv_u = krisite_mesh_vertex_count(u);
    double* gdist = (double*)calloc(nv_u, sizeof(double));
    if (!gdist || !krisite_mesh_heat_geodesics(u, 0, gdist, nv_u)) return 11;
    if (fabs(gdist[0]) > 1e-9) return 12;
    free(gdist);

    /* 4. KRS (.krs) Codec encode / decode round-trip */
    uint8_t* krs_bytes = NULL;
    size_t krs_size = 0;
    if (!krisite_mesh_encode_krs(u, 14, &krs_bytes, &krs_size) || krs_size < 12) return 13;
    if (krs_bytes[0] != 'K' || krs_bytes[1] != 'R' || krs_bytes[2] != 'S' || krs_bytes[3] != 0) {
        return 14;
    }
    krisite_mesh_t* dec = krisite_mesh_decode_krs(krs_bytes, krs_size);
    krisite_free_bytes(krs_bytes);
    if (!dec || !krisite_mesh_is_manifold(dec) || krisite_mesh_triangle_count(dec) != 12) return 15;

    /* 5. Exact 3D Convex Hull */
    const double hull_pts[27] = {
        0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 2.0, 2.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0,
        2.0, 2.0, 0.0, 2.0, 2.0, 2.0, 2.0, 0.0, 2.0, 2.0, 1.0, 1.0, 1.0,
    };
    krisite_mesh_t* hull = krisite_convex_hull_3d(hull_pts, 9);
    if (!hull || !krisite_mesh_is_manifold(hull) ||
        fabs(krisite_mesh_signed_volume(hull) - 8.0) > 1e-4) {
        return 16;
    }

    /* 6. Hole Filling Repair on open box */
    const double open_v[24] = {
        0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
        0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0,
    };
    const uint32_t open_t[30] = {
        0, 2, 1, 0, 3, 2, 0, 1, 5, 0, 5, 4, 3, 7, 6, 3, 6, 2, 0, 4, 7, 0, 7, 3, 1, 2, 6, 1, 6, 5,
    };
    krisite_mesh_t* open_box = krisite_mesh_create_double(open_v, 8, open_t, 10);
    if (!open_box || krisite_mesh_is_manifold(open_box)) return 17;
    krisite_mesh_t* sealed = krisite_mesh_fill_holes(open_box, 1);
    if (!sealed || !krisite_mesh_is_manifold(sealed) ||
        krisite_mesh_euler_characteristic(sealed) != 2) {
        return 18;
    }

    /* 7. Certified QEM Simplification */
    krisite_mesh_t* simp = krisite_mesh_simplify_qem(u_fast, 12, 1);
    if (!simp || !krisite_mesh_is_manifold(simp) ||
        krisite_mesh_triangle_count(simp) > krisite_mesh_triangle_count(u_fast)) {
        return 19;
    }

    krisite_mesh_destroy(simp);
    krisite_mesh_destroy(sealed);
    krisite_mesh_destroy(open_box);
    krisite_mesh_destroy(hull);
    krisite_mesh_destroy(dec);
    krisite_mesh_destroy(cut);
    krisite_mesh_destroy(u);
    krisite_mesh_destroy(u_fast);
    krisite_mesh_destroy(b);
    krisite_mesh_destroy(a);
    printf("test_c_api (Phase 0-13): PASS\n");
    return 0;
}
