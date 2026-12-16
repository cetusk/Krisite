/* Pure C11 smoke test for krisite_c.h */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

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
    printf("C11 union (merge_coplanar=1): T=%zu vol=%.6f manifold=%d\n", nt, vu, mf);
    if (!mf || fabs(vu - 12.0) > 1e-4 || nt != 12) return 3;

    krisite_mesh_t* cut = krisite_clip_plane(u, 1.5, 0.0, 0.0, 1.0, 0.0, 0.0, 1, 1);
    if (!cut || !krisite_mesh_is_manifold(cut) ||
        fabs(krisite_mesh_signed_volume(cut) - 6.0) > 1e-4) {
        return 4;
    }
    if (!krisite_mesh_contains_point(u, 1.5, 1.0, 1.0, 1)) return 5;
    if (krisite_mesh_contains_point(u, 5.0, 1.0, 1.0, 1)) return 6;
    if (fabs(krisite_mesh_gwn(u, 1.5, 1.0, 1.0, 2.0) - 1.0) > 1e-3) return 7;
    if (fabs(krisite_mesh_gwn(u, 5.0, 1.0, 1.0, 2.0)) > 1e-3) return 8;

    krisite_mesh_destroy(cut);
    krisite_mesh_destroy(u);
    krisite_mesh_destroy(b);
    krisite_mesh_destroy(a);
    printf("test_c_api: PASS\n");
    return 0;
}
