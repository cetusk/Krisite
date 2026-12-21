// Krisite Phase 19 Tests — SLIM Injective Symmetric-Dirichlet UV,
// Boundary-Preserving Quality-Optimized 3D TetMesh (2-3/3-2 Flips + ODT),
// and Polyhedral Edge Chamfer Bevel & Multi-Segment Rolling-Ball Fillet.
#include <cmath>
#include <cstdio>
#include <unordered_map>
#include <vector>

#include "krisite/cad/fillet_bevel.hpp"
#include "krisite/param/uv_param.hpp"
#include "krisite/remesh/tet_quality.hpp"

using namespace krisite;

static int g_pass = 0;
static int g_fail = 0;

#define CHECK(cond, msg)                                          \
    do {                                                          \
        if (cond) {                                               \
            ++g_pass;                                             \
        } else {                                                  \
            ++g_fail;                                             \
            std::printf("FAIL [line %d]: %s\n", __LINE__, (msg)); \
        }                                                         \
    } while (0)

static ddg::SurfaceMesh make_hemisphere_mesh(int nr, int nt) {
    ddg::SurfaceMesh m;
    // Polar cap disk (hemisphere z = sqrt(1 - r^2), high Gaussian curvature!)
    m.vertices.push_back({0.0, 0.0, 1.0});
    constexpr double kPi = 3.14159265358979323846;
    for (int ir = 1; ir <= nr; ++ir) {
        const double phi = (static_cast<double>(ir) / static_cast<double>(nr)) * (0.48 * kPi);
        const double s = std::sin(phi);
        const double c = std::cos(phi);
        for (int it = 0; it < nt; ++it) {
            const double th = (2.0 * kPi * static_cast<double>(it)) / static_cast<double>(nt);
            m.vertices.push_back({s * std::cos(th), s * std::sin(th), c});
        }
    }
    for (int it = 0; it < nt; ++it) {
        const std::uint32_t a = 1 + static_cast<std::uint32_t>(it);
        const std::uint32_t b = 1 + static_cast<std::uint32_t>((it + 1) % nt);
        m.triangles.push_back({0, a, b});
    }
    for (int ir = 1; ir < nr; ++ir) {
        const std::uint32_t r0 = 1 + static_cast<std::uint32_t>((ir - 1) * nt);
        const std::uint32_t r1 = 1 + static_cast<std::uint32_t>(ir * nt);
        for (int it = 0; it < nt; ++it) {
            const std::uint32_t i0 = r0 + static_cast<std::uint32_t>(it);
            const std::uint32_t i1 = r0 + static_cast<std::uint32_t>((it + 1) % nt);
            const std::uint32_t j0 = r1 + static_cast<std::uint32_t>(it);
            const std::uint32_t j1 = r1 + static_cast<std::uint32_t>((it + 1) % nt);
            m.triangles.push_back({i0, j0, j1});
            m.triangles.push_back({i0, j1, i1});
        }
    }
    return m;
}

static ddg::SurfaceMesh make_box(double hx, double hy, double hz) {
    ddg::SurfaceMesh m;
    m.vertices = {{-hx, -hy, -hz}, {hx, -hy, -hz}, {hx, hy, -hz}, {-hx, hy, -hz},
                  {-hx, -hy, hz},  {hx, -hy, hz},  {hx, hy, hz},  {-hx, hy, hz}};
    m.triangles = {{0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4},
                   {2, 3, 7}, {2, 7, 6}, {1, 2, 6}, {1, 6, 5}, {3, 0, 4}, {3, 4, 7}};
    return m;
}

static ddg::SurfaceMesh make_torus(double R, double r, int nu, int nv) {
    ddg::SurfaceMesh m;
    constexpr double kTwoPi = 6.28318530717958647692;
    for (int i = 0; i < nu; ++i) {
        const double u = kTwoPi * static_cast<double>(i) / static_cast<double>(nu);
        const double cu = std::cos(u), su = std::sin(u);
        for (int j = 0; j < nv; ++j) {
            const double v = kTwoPi * static_cast<double>(j) / static_cast<double>(nv);
            const double cv = std::cos(v), sv = std::sin(v);
            const double rr = R + r * cv;
            m.vertices.push_back({rr * cu, rr * su, r * sv});
        }
    }
    for (int i = 0; i < nu; ++i) {
        const int ni = (i + 1) % nu;
        for (int j = 0; j < nv; ++j) {
            const int nj = (j + 1) % nv;
            const auto v00 = static_cast<std::uint32_t>(i * nv + j);
            const auto v10 = static_cast<std::uint32_t>(ni * nv + j);
            const auto v11 = static_cast<std::uint32_t>(ni * nv + nj);
            const auto v01 = static_cast<std::uint32_t>(i * nv + nj);
            m.triangles.push_back({v00, v10, v11});
            m.triangles.push_back({v00, v11, v01});
        }
    }
    return m;
}

static double surface_volume(const ddg::SurfaceMesh& m) {
    double s6 = 0.0;
    for (const auto& t : m.triangles) {
        s6 += ddg::v_dot(m.vertices[t[0]], ddg::v_cross(m.vertices[t[1]], m.vertices[t[2]]));
    }
    return s6 / 6.0;
}

static bool is_closed_manifold(const ddg::SurfaceMesh& m) {
    if (m.triangles.empty()) return false;
    std::unordered_map<std::uint64_t, int> dir;
    for (const auto& t : m.triangles) {
        for (int k = 0; k < 3; ++k) {
            const std::uint64_t e = (static_cast<std::uint64_t>(t[k]) << 32) | t[(k + 1) % 3];
            dir[e]++;
        }
    }
    for (const auto& [e, cnt] : dir) {
        if (cnt != 1) return false;
        const std::uint64_t rev = ((e & 0xFFFFFFFFULL) << 32) | (e >> 32);
        auto it = dir.find(rev);
        if (it == dir.end() || it->second != 1) return false;
    }
    return true;
}

int main() {
    // ------------------------------------------------------------------------
    // 1. SLIM / Symmetric Dirichlet Injective UV on High-Curvature Hemisphere
    // ------------------------------------------------------------------------
    {
        auto hemi = make_hemisphere_mesh(8, 24);
        auto tutte = param::parameterize_tutte_disk(hemi);
        param::SlimOptions sopt;
        sopt.iterations = 25;
        auto slim = param::parameterize_slim(hemi, sopt);

        CHECK(slim.ok, "SLIM parameterization succeeded");
        CHECK(slim.distortion.flipped_triangles == 0,
              "SLIM strictly guarantees 0 flipped triangles");
        CHECK(slim.final_sd_energy < slim.initial_sd_energy,
              "SLIM strictly reduces Symmetric Dirichlet energy");
        CHECK(slim.final_sd_energy < 2.20,
              "SLIM hemisphere Symmetric Dirichlet energy near isometric optimum (~2.1)");
        CHECK(slim.distortion.mean_conformal_error < tutte.distortion.mean_conformal_error,
              "SLIM beats Tutte conformal distortion");
        CHECK(std::abs(slim.distortion.mean_area_ratio - 1.0) < 0.05,
              "SLIM preserves global area ratio within 5%");
        std::printf("[SLIM UV] E_SD: %.4f -> %.4f (iters=%d, flips=%zu, conf=%.4f, area=%.4f) OK\n",
                    slim.initial_sd_energy, slim.final_sd_energy, slim.iterations_run,
                    slim.distortion.flipped_triangles, slim.distortion.mean_conformal_error,
                    slim.distortion.mean_area_ratio);
    }

    // Also test SLIM on a non-flat bumpy patch (high distortion challenge)
    {
        auto patch = make_hemisphere_mesh(6, 18);
        for (auto& p : patch.vertices) {
            const double r2 = p.x * p.x + p.y * p.y;
            p.z += 0.35 * std::exp(-4.0 * r2);
        }
        auto slim = param::parameterize_slim(patch);
        CHECK(slim.ok && slim.distortion.flipped_triangles == 0,
              "SLIM on steep Gaussian bump remains strictly flip-free");
        CHECK(slim.final_sd_energy < slim.initial_sd_energy,
              "SLIM strictly lowers energy on steep Gaussian bump");
    }

    // ------------------------------------------------------------------------
    // 2. 3D Volumetric TetMesh Quality Optimization (2-3 / 3-2 Flips + ODT)
    // ------------------------------------------------------------------------
    {
        auto torus = make_torus(1.0, 0.38, 16, 10);
        remesh::TetMeshOptions topt;
        topt.interior_grid_res = 7;
        remesh::TetOptimizeOptions qopt;
        qopt.iterations = 8;
        auto res = remesh::tetrahedralize_quality(torus, topt, qopt);

        CHECK(res.ok, "tetrahedralize_quality succeeded");
        CHECK(res.after.inverted_count == 0, "optimized TetMesh has 0 inverted tets");
        CHECK(res.after.num_tets > 500, "optimized TetMesh has substantial volumetric tets");
        CHECK(std::abs(res.after.total_volume - res.before.total_volume) < 1e-8,
              "TetMesh optimization preserves exact volume");
        CHECK(res.after.boundary_triangles == res.before.boundary_triangles,
              "TetMesh optimization preserves exact boundary triangle count");
        CHECK(res.after.mean_radius_ratio >= res.before.mean_radius_ratio,
              "TetMesh optimization improves or maintains mean radius ratio");
        CHECK(res.after.min_dihedral_deg >= res.before.min_dihedral_deg - 1e-6,
              "TetMesh optimization improves or maintains min dihedral angle");
        CHECK(res.after.sliver_count <= res.before.sliver_count,
              "TetMesh optimization reduces or maintains sliver count");
        CHECK(res.flips_23 + res.flips_32 + res.smoothed_moves > 0,
              "TetMesh optimizer actually performed quality improvements");
        std::printf(
            "[TetQual] tets=%zu->%zu min_dih=%.2f->%.2fdeg mean_rr=%.4f->%.4f slivers=%zu->%zu "
            "(2-3=%zu 3-2=%zu smooth=%zu) OK\n",
            res.before.num_tets, res.after.num_tets, res.before.min_dihedral_deg,
            res.after.min_dihedral_deg, res.before.mean_radius_ratio, res.after.mean_radius_ratio,
            res.before.sliver_count, res.after.sliver_count, res.flips_23, res.flips_32,
            res.smoothed_moves);
    }

    // ------------------------------------------------------------------------
    // 3. Polyhedral Edge Chamfer Bevel (seg=1) & Multi-Segment Fillet (seg=4)
    // ------------------------------------------------------------------------
    {
        auto cube = make_box(1.0, 1.0, 1.0);  // 2x2x2 cube, volume = 8.0
        const double r = 0.2;

        // 3a. Exact flat chamfer (segments = 1)
        cad::BevelOptions ch_opt;
        ch_opt.radius = r;
        ch_opt.segments = 1;
        ch_opt.round_corners = true;
        auto chamf = cad::bevel_polyhedron(cube, ch_opt);
        CHECK(chamf.ok, "cube chamfer bevel succeeded");
        CHECK(chamf.sharp_edges_beveled == 12, "cube has 12 sharp edges beveled");
        CHECK(chamf.corners_rounded == 8, "cube has 8 corners chamfered");
        CHECK(is_closed_manifold(chamf.mesh), "chamfered cube is closed 2-manifold (MF=1)");
        const double v_chamf = surface_volume(chamf.mesh);
        // Analytical volume of 2x2x2 cube with edge chamfer r=0.2 and corner chamfer:
        // 8 - 12 * (0.5 * r^2 * 2) + corner overlap ~ 7.5733
        CHECK(v_chamf > 7.50 && v_chamf < 7.65, "chamfered cube volume matches analytical range");

        // 3b. Smooth multi-segment circular-arc fillet (segments = 4)
        cad::BevelOptions fil_opt;
        fil_opt.radius = r;
        fil_opt.segments = 4;
        fil_opt.round_corners = true;
        auto fillet = cad::bevel_polyhedron(cube, fil_opt);
        CHECK(fillet.ok, "cube 4-segment fillet succeeded");
        CHECK(is_closed_manifold(fillet.mesh), "filleted cube is closed 2-manifold (MF=1)");
        const double v_fillet = surface_volume(fillet.mesh);
        // Analytical volume of exact rounded cube (side L=2, radius r=0.2):
        //   (L - 2r)^3 + 6*(L - 2r)^2*r + 3*pi*(L - 2r)*r^2 + (4/3)*pi*r^3
        //   = 1.6^3 + 6*1.6^2*0.2 + 3*pi*1.6*0.04 + (4/3)*pi*0.008 = 7.8047
        constexpr double kPi = 3.14159265358979323846;
        const double s = 2.0 - 2.0 * r;
        const double v_exact_round =
            s * s * s + 6.0 * s * s * r + 3.0 * kPi * s * r * r + (4.0 / 3.0) * kPi * r * r * r;
        CHECK(v_fillet > v_chamf && std::abs(v_fillet - v_exact_round) < 0.03,
              "4-segment filleted cube converges tightly to exact rounded-cube volume");
        CHECK(fillet.mesh.num_triangles() > chamf.mesh.num_triangles(),
              "multi-segment fillet produces richer smooth bevel mesh than chamfer");
        std::printf(
            "[Fillet/Bevel] chamfer F=%zu vol=%.4f | fillet(seg=4) F=%zu vol=%.4f "
            "(exact=%.4f, MF=1) OK\n",
            chamf.mesh.num_triangles(), v_chamf, fillet.mesh.num_triangles(), v_fillet,
            v_exact_round);
    }

    std::printf("Phase 19 checks: %d passed, %d failed\n", g_pass, g_fail);
    return (g_fail == 0) ? 0 : 1;
}
