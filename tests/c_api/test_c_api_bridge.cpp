// Krisite — Cross-platform C ABI verification test (runs on all CI matrices: Linux/macOS/Windows,
// ASan+UBSan, b=21 & b=26) without requiring a separate shared-library link step.
#define KRISITE_C_API_STATIC
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "../../src/c_api/krisite_c.cpp"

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

int main() {
    if (std::strcmp(krisite_version(), "0.6.5") != 0) return 1;
    if (krisite_coord_bits() != KRISITE_COORD_BITS) return 2;

    krisite_mesh_t* a = make_box(0.0, 0.0, 0.0, 2.0, 2.0, 2.0);
    krisite_mesh_t* b = make_box(1.0, 0.0, 0.0, 3.0, 2.0, 2.0);
    if (!a || !b) return 3;

    // 1. Default fast localized auto Boolean + merge_coplanar path
    krisite_bool_options_t opt_fast = krisite_bool_options_default();
    krisite_mesh_t* u_fast = krisite_boolean(a, b, KRISITE_OP_UNION, &opt_fast);
    if (!u_fast || !krisite_mesh_is_manifold(u_fast) ||
        std::fabs(krisite_mesh_signed_volume(u_fast) - 12.0) > 1e-3 ||
        krisite_mesh_euler_characteristic(u_fast) != 2) {
        std::fprintf(stderr, "fast boolean failed: %s\n", krisite_last_error());
        return 4;
    }

    krisite_bool_options_t opt = krisite_bool_options_default();
    opt.merge_coplanar = 1;
    krisite_mesh_t* u = krisite_boolean(a, b, KRISITE_OP_UNION, &opt);
    if (!u || !krisite_mesh_is_manifold(u) || krisite_mesh_triangle_count(u) != 12 ||
        std::fabs(krisite_mesh_signed_volume(u) - 12.0) > 1e-3) {
        return 5;
    }

    // 2. Plane clip, point queries, GWN & Exact SDF
    krisite_mesh_t* cut = krisite_clip_plane(u, 1.5, 0.0, 0.0, 1.0, 0.0, 0.0, 1, 1);
    if (!cut || !krisite_mesh_is_manifold(cut) ||
        std::fabs(krisite_mesh_signed_volume(cut) - 6.0) > 1e-3) {
        return 6;
    }
    if (!krisite_mesh_contains_point(u, 1.5, 1.0, 1.0, 1)) return 7;
    if (krisite_mesh_contains_point(u, 5.0, 1.0, 1.0, 1)) return 8;
    if (std::fabs(krisite_mesh_gwn(u, 1.5, 1.0, 1.0, 2.0) - 1.0) > 1e-3) return 9;

    const double qpts[6] = {1.5, 1.0, 1.0, 5.0, 1.0, 1.0};
    double sdf_out[2] = {0.0, 0.0};
    if (!krisite_mesh_sdf_eval(u, qpts, 2, sdf_out, 1)) return 10;
    if (!(sdf_out[0] < -0.9 && sdf_out[0] > -1.1) || std::fabs(sdf_out[1] - 2.0) > 1e-3) return 11;

    // 3. Heat Geodesics
    const size_t nv_u = krisite_mesh_vertex_count(u);
    std::vector<double> gdist(nv_u, 0.0);
    if (!krisite_mesh_heat_geodesics(u, 0, gdist.data(), nv_u)) return 12;
    if (std::fabs(gdist[0]) > 1e-9) return 13;

    // 4. KRS (.krs) Codec encode / decode round-trip & load_bytes
    uint8_t* krs_bytes = nullptr;
    size_t krs_size = 0;
    if (!krisite_mesh_encode_krs(u, 14, &krs_bytes, &krs_size) || krs_size < 12) return 14;
    if (krs_bytes[0] != 'K' || krs_bytes[1] != 'R' || krs_bytes[2] != 'S' || krs_bytes[3] != 0) {
        return 15;
    }
    krisite_mesh_t* dec = krisite_mesh_load_bytes(krs_bytes, krs_size, "mesh.krs");
    krisite_free_bytes(krs_bytes);
    if (!dec || !krisite_mesh_is_manifold(dec) || krisite_mesh_triangle_count(dec) != 12) return 16;

    // 5. Exact 3D Convex Hull
    const double hull_pts[27] = {
        0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 2.0, 2.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0,
        2.0, 2.0, 0.0, 2.0, 2.0, 2.0, 2.0, 0.0, 2.0, 2.0, 1.0, 1.0, 1.0,
    };
    krisite_mesh_t* hull = krisite_convex_hull_3d(hull_pts, 9);
    if (!hull || !krisite_mesh_is_manifold(hull) ||
        std::fabs(krisite_mesh_signed_volume(hull) - 8.0) > 1e-3) {
        return 17;
    }

    // 6. Hole Filling Repair & Certified QEM
    const double open_v[24] = {
        0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
        0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0,
    };
    const uint32_t open_t[30] = {
        0, 2, 1, 0, 3, 2, 0, 1, 5, 0, 5, 4, 3, 7, 6, 3, 6, 2, 0, 4, 7, 0, 7, 3, 1, 2, 6, 1, 6, 5,
    };
    krisite_mesh_t* open_box = krisite_mesh_create_double(open_v, 8, open_t, 10);
    if (!open_box || krisite_mesh_is_manifold(open_box)) return 18;
    krisite_mesh_t* sealed = krisite_mesh_fill_holes(open_box, 1);
    if (!sealed || !krisite_mesh_is_manifold(sealed) ||
        krisite_mesh_euler_characteristic(sealed) != 2) {
        return 19;
    }

    krisite_mesh_t* simp = krisite_mesh_simplify_qem(u_fast, 12, 1);
    if (!simp || !krisite_mesh_is_manifold(simp) ||
        krisite_mesh_triangle_count(simp) > krisite_mesh_triangle_count(u_fast)) {
        return 20;
    }

    // 7. Phase 14-16 C ABI: Welzl, OBB, GJK-EPA, Minkowski, Loop Subdiv, MCF, LB Spectrum, TetMesh
    {
        double sph_c[3], sph_r = 0.0;
        if (!krisite_mesh_bounding_sphere(a, sph_c, &sph_r) ||
            std::fabs(sph_r - std::sqrt(3.0)) > 1e-4)
            return 21;

        double obb_c[3], obb_ax[9], obb_he[3];
        if (!krisite_mesh_obb(u, obb_c, obb_ax, obb_he) ||
            std::fabs(8.0 * obb_he[0] * obb_he[1] * obb_he[2] - 12.0) > 1e-3)
            return 22;

        int hit = 0;
        double pen = 0.0, norm[3];
        if (!krisite_gjk_epa(a, b, &hit, &pen, norm, nullptr, nullptr) || !hit ||
            std::fabs(pen - 1.0) > 1e-3)
            return 23;

        krisite_mesh_t* msum = krisite_minkowski_sum(a, b);
        if (!msum || !krisite_mesh_is_manifold(msum) ||
            std::fabs(krisite_mesh_signed_volume(msum) - 64.0) > 1e-2)
            return 24;

        krisite_mesh_t* sub = krisite_mesh_subdivide_loop(a, 1);
        if (!sub || !krisite_mesh_is_manifold(sub) || krisite_mesh_triangle_count(sub) != 48)
            return 25;

        double evals[4];
        if (!krisite_mesh_laplace_eigenvalues(sub, 4, evals) || evals[0] > 1e-3 || evals[1] <= 0.0)
            return 26;

        krisite_mesh_t* skel = krisite_mesh_mcf_skeleton(sub, 4);
        if (!skel || krisite_mesh_signed_volume(skel) >= krisite_mesh_signed_volume(sub)) return 27;

        size_t tv = 0, tt = 0;
        double tvol = 0.0;
        if (!krisite_mesh_tetrahedralize(sub, 4, &tv, &tt, &tvol) || tt < 10 || tvol <= 0.0)
            return 28;

        // Phase 19: Bevel/Fillet, SLIM UV & Quality TetMesh
        krisite_mesh_t* bev = krisite_mesh_bevel(a, 0.2, 3, 30.0, 1);
        if (!bev || !krisite_mesh_is_manifold(bev) || krisite_mesh_triangle_count(bev) < 60 ||
            krisite_mesh_signed_volume(bev) >= krisite_mesh_signed_volume(a))
            return 29;

        double slim_uv[16];
        if (!krisite_mesh_parameterize_uv(open_box, 3, slim_uv, 8)) return 30;

        size_t qv = 0, qt = 0, qsl = 0;
        double qvol = 0.0, qdih = 0.0, qrr = 0.0;
        if (!krisite_mesh_tetrahedralize_quality(sub, 4, 4, &qv, &qt, &qvol, &qdih, &qrr, &qsl) ||
            qt < 10 || qvol <= 0.0 || qrr <= 0.0)
            return 31;

        // v0.6.4: assume_nsi fast CSG path & non-convex / variable-radius CAD fillet
        krisite_mesh_t* u_nsi = krisite_boolean_ex(a, b, KRISITE_OP_UNION, &opt_fast, 1, 1);
        if (!u_nsi || !krisite_mesh_is_manifold(u_nsi) ||
            std::fabs(krisite_mesh_signed_volume(u_nsi) - krisite_mesh_signed_volume(u_fast)) >
                1e-4)
            return 32;

        // Non-convex L-bracket (extruded 2D L-shape along X in [-1, 1], vol = 6.0)
        const double lv[36] = {
            1,  -1, -1, 1,  1, -1, 1,  1, 0, 1,  0, 0, 1,  0, 1, 1,  -1, 1,
            -1, -1, -1, -1, 1, -1, -1, 1, 0, -1, 0, 0, -1, 0, 1, -1, -1, 1,
        };
        const uint32_t lt[60] = {
            0,  6, 7,  0, 7, 1,  1,  7, 8,  1, 8, 2,  2, 8, 9, 2,  9, 3, 3,  9,
            10, 3, 10, 4, 4, 10, 11, 4, 11, 5, 5, 11, 6, 5, 6, 0,  0, 1, 2,  0,
            2,  3, 0,  3, 4, 0,  4,  5, 6,  8, 7, 6,  9, 8, 6, 10, 9, 6, 11, 10,
        };
        krisite_mesh_t* lbr = krisite_mesh_create_double(lv, 12, lt, 20);
        if (!lbr || !krisite_mesh_is_manifold(lbr) ||
            std::fabs(krisite_mesh_signed_volume(lbr) - 6.0) > 1e-4)
            return 33;

        // Concave-only fillet adds material in the inner valley (vol > 6.0, MF=1, chi=2)
        krisite_mesh_t* lbr_ccv =
            krisite_mesh_bevel_ex(lbr, 0.22, 0.22, 0, 0, 0, 1, 4, 30.0, 1, 0, 1, 0);
        if (!lbr_ccv || !krisite_mesh_is_manifold(lbr_ccv) ||
            krisite_mesh_euler_characteristic(lbr_ccv) != 2 ||
            krisite_mesh_signed_volume(lbr_ccv) <= 6.0)
            return 34;

        // Variable-radius fillet across all convex + concave edges
        krisite_mesh_t* lbr_var =
            krisite_mesh_bevel_ex(lbr, 0.08, 0.22, 1, 1, 0, 0, 3, 30.0, 1, 1, 1, 0);
        if (!lbr_var || !krisite_mesh_is_manifold(lbr_var) ||
            krisite_mesh_euler_characteristic(lbr_var) != 2 ||
            krisite_mesh_signed_volume(lbr_var) <= 0.0)
            return 35;

        // v0.6.5: Dedicated Point-Cloud Codec (KRPC / .krpc)
        {
            uint8_t* krpc_bytes = nullptr;
            size_t krpc_sz = 0;
            const uint8_t cols[36] = {
                255, 0,   0,   0,   255, 0,   0,   0,   255, 128, 128, 0,
                0,   128, 128, 128, 0,   128, 64,  64,  64,  200, 100, 50,
                50,  200, 100, 100, 50,  200, 255, 255, 0,   0,   255, 255,
            };
            const float ints[12] = {0.1f, 0.2f, 0.3f, 0.4f, 0.5f, 0.6f,
                                    0.7f, 0.8f, 0.9f, 1.0f, 0.5f, 0.25f};
            if (!krisite_point_cloud_encode_krpc(lv, 12, cols, nullptr, ints, 14, 8, 10, 8, 1,
                                                 &krpc_bytes, &krpc_sz) ||
                krpc_bytes == nullptr || krpc_sz < 16)
                return 36;
            size_t pc_n = 0;
            int pc_qb = 0, pc_hc = 0, pc_hn = 0, pc_hi = 0;
            if (!krisite_point_cloud_decode_krpc_info(krpc_bytes, krpc_sz, &pc_n, &pc_qb, &pc_hc,
                                                      &pc_hn, &pc_hi) ||
                pc_n != 12 || pc_qb != 14 || !pc_hc || pc_hn || !pc_hi)
                return 37;
            double dec_p[36];
            uint8_t dec_c[36];
            float dec_i[12];
            if (!krisite_point_cloud_decode_krpc(krpc_bytes, krpc_sz, dec_p, dec_c, nullptr, dec_i,
                                                 12))
                return 38;
            for (int k = 0; k < 36; ++k) {
                if (dec_c[k] != cols[k]) return 39;
            }
            krisite_free_bytes(krpc_bytes);
        }

        krisite_mesh_destroy(lbr_var);
        krisite_mesh_destroy(lbr_ccv);
        krisite_mesh_destroy(lbr);
        krisite_mesh_destroy(u_nsi);
        krisite_mesh_destroy(bev);
        krisite_mesh_destroy(skel);
        krisite_mesh_destroy(sub);
        krisite_mesh_destroy(msum);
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
    std::printf("test_c_api_bridge (b=%d): PASS\n", KRISITE_COORD_BITS);
    return 0;
}
