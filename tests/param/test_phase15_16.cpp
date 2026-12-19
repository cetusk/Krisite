// Krisite — Phase 15 & 16 Unit & Verification Tests:
//   Phase 15: Tutte / LSCM / ARAP-UV, Laplace-Beltrami Spectrum & HKS,
//             Surface Geodesic Shortest Path, Conformalized MCF Skeleton, Rigid ICP
//   Phase 16: NURBS Curves/Derivatives/Knot Insertion/Surfaces, Loop & Catmull-Clark Subdivision,
//             Sharp-Feature Dual Contouring (QEF), Volumetric 3D Tetrahedral Meshing
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <utility>
#include <vector>

#include "krisite/cad/nurbs_subdiv.hpp"
#include "krisite/mesh/topology.hpp"
#include "krisite/param/uv_param.hpp"
#include "krisite/remesh/dual_contouring_tet.hpp"
#include "krisite/spectral/spectral_geo.hpp"

using namespace krisite;

namespace {

constexpr double kPi = 3.14159265358979323846;

int g_checks = 0;
int g_fails = 0;

void check(bool cond, const char* msg) {
    ++g_checks;
    if (!cond) {
        ++g_fails;
        std::fprintf(stderr, "FAIL: %s\n", msg);
    }
}

ddg::SurfaceMesh make_icosphere(double r, int sub) {
    const double phi = 0.5 * (1.0 + std::sqrt(5.0));
    ddg::SurfaceMesh m;
    m.vertices = {{-1, phi, 0}, {1, phi, 0}, {-1, -phi, 0}, {1, -phi, 0},
                  {0, -1, phi}, {0, 1, phi}, {0, -1, -phi}, {0, 1, -phi},
                  {phi, 0, -1}, {phi, 0, 1}, {-phi, 0, -1}, {-phi, 0, 1}};
    for (auto& v : m.vertices) v = ddg::v_normalize_safe(v);
    m.triangles = {{0, 11, 5}, {0, 5, 1},  {0, 1, 7},   {0, 7, 10}, {0, 10, 11},
                   {1, 5, 9},  {5, 11, 4}, {11, 10, 2}, {10, 7, 6}, {7, 1, 8},
                   {3, 9, 4},  {3, 4, 2},  {3, 2, 6},   {3, 6, 8},  {3, 8, 9},
                   {4, 9, 5},  {2, 4, 11}, {6, 2, 10},  {8, 6, 7},  {9, 8, 1}};
    for (int s = 0; s < sub; ++s) {
        std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint32_t> mid;
        auto get_mid = [&](std::uint32_t a, std::uint32_t b) -> std::uint32_t {
            const auto key = std::make_pair(std::min(a, b), std::max(a, b));
            auto it = mid.find(key);
            if (it != mid.end()) return it->second;
            const auto id = static_cast<std::uint32_t>(m.vertices.size());
            m.vertices.push_back(ddg::v_normalize_safe(ddg::v_add(m.vertices[a], m.vertices[b])));
            mid.emplace(key, id);
            return id;
        };
        std::vector<mesh::Tri> nt;
        for (const auto& t : m.triangles) {
            const auto ab = get_mid(t[0], t[1]);
            const auto bc = get_mid(t[1], t[2]);
            const auto ca = get_mid(t[2], t[0]);
            nt.push_back({t[0], ab, ca});
            nt.push_back({t[1], bc, ab});
            nt.push_back({t[2], ca, bc});
            nt.push_back({ab, bc, ca});
        }
        m.triangles = std::move(nt);
    }
    for (auto& v : m.vertices) v = ddg::v_scale(v, r);
    return m;
}

ddg::SurfaceMesh make_curved_patch(int nx, int ny, bool developable_cyl) {
    ddg::SurfaceMesh m;
    for (int j = 0; j < ny; ++j) {
        const double v = static_cast<double>(j) / static_cast<double>(ny - 1);
        for (int i = 0; i < nx; ++i) {
            const double u = static_cast<double>(i) / static_cast<double>(nx - 1);
            if (developable_cyl) {
                const double theta = (u - 0.5) * 1.4;
                m.vertices.push_back({std::sin(theta), v * 1.5, std::cos(theta)});
            } else {
                const double x = (u - 0.5) * 2.0;
                const double y = (v - 0.5) * 2.0;
                m.vertices.push_back({x, y, 0.35 * std::cos(x) * std::cos(y)});
            }
        }
    }
    for (int j = 0; j + 1 < ny; ++j) {
        for (int i = 0; i + 1 < nx; ++i) {
            const auto a = static_cast<std::uint32_t>(j * nx + i);
            const auto b = a + 1;
            const auto c = static_cast<std::uint32_t>((j + 1) * nx + i + 1);
            const auto d = static_cast<std::uint32_t>((j + 1) * nx + i);
            m.triangles.push_back({a, b, c});
            m.triangles.push_back({a, c, d});
        }
    }
    return m;
}

ddg::SurfaceMesh make_torus(double R, double r, int nu, int nv) {
    ddg::SurfaceMesh m;
    for (int i = 0; i < nu; ++i) {
        const double u = 2.0 * kPi * static_cast<double>(i) / static_cast<double>(nu);
        for (int j = 0; j < nv; ++j) {
            const double v = 2.0 * kPi * static_cast<double>(j) / static_cast<double>(nv);
            m.vertices.push_back({(R + r * std::cos(v)) * std::cos(u),
                                  (R + r * std::cos(v)) * std::sin(u), r * std::sin(v)});
        }
    }
    auto idx = [&](int i, int j) { return static_cast<std::uint32_t>((i % nu) * nv + (j % nv)); };
    for (int i = 0; i < nu; ++i) {
        for (int j = 0; j < nv; ++j) {
            m.triangles.push_back({idx(i, j), idx(i + 1, j), idx(i + 1, j + 1)});
            m.triangles.push_back({idx(i, j), idx(i + 1, j + 1), idx(i, j + 1)});
        }
    }
    return m;
}

void test_phase15_param_and_spectral() {
    // 1. Tutte, LSCM & ARAP-UV Parameterization
    const ddg::SurfaceMesh dome = make_curved_patch(10, 10, false);
    const ddg::SurfaceMesh cyl = make_curved_patch(10, 10, true);

    const auto tutte = param::parameterize_tutte_disk(dome, false);
    check(tutte.ok && tutte.distortion.flipped_triangles == 0,
          "Tutte disk parameterization bijective (0 flipped tris)");

    const auto lscm = param::parameterize_lscm(dome);
    check(lscm.ok && lscm.distortion.flipped_triangles == 0 &&
              lscm.distortion.mean_conformal_error < 1.05,
          "LSCM free-boundary parameterization low conformal distortion");

    const auto arap = param::parameterize_arap_uv(cyl, 12);
    check(arap.ok && arap.distortion.flipped_triangles == 0 &&
              arap.distortion.mean_conformal_error < 1.02 &&
              std::fabs(arap.distortion.mean_area_ratio - 1.0) < 0.03,
          "ARAP-UV isometric flattening on developable cylinder patch");

    // 2. Laplace-Beltrami Spectrum & HKS on Unit Sphere (analytical l=1 eigenvalue = 2.0)
    const ddg::SurfaceMesh sph = make_icosphere(1.0, 2);
    const auto spec = spectral::compute_laplace_beltrami_spectrum(sph, 9, 30);
    check(spec.ok && spec.eigenvalues.size() == 9, "Laplace-Beltrami spectrum solved");
    check(spec.eigenvalues[0] < 1e-4, "Trivial constant mode lambda_0 ~= 0");
    check(std::fabs(spec.eigenvalues[1] - 2.0) < 0.08 &&
              std::fabs(spec.eigenvalues[2] - 2.0) < 0.08 &&
              std::fabs(spec.eigenvalues[3] - 2.0) < 0.08,
          "Unit sphere 3-fold degenerate l=1 eigenvalues ~= 2.0");

    const auto hks = spectral::compute_hks(spec, 0.5);
    const double hmin = *std::min_element(hks.begin(), hks.end());
    const double hmax = *std::max_element(hks.begin(), hks.end());
    check(hmin > 0.0 && (hmax - hmin) / hmax < 0.15, "Sphere HKS nearly uniform across symmetry");

    // 3. Surface Geodesic Shortest Path on Unit Sphere
    const std::uint32_t v0 = 0;
    std::uint32_t v1 = 1;
    double best_ang = 0.0;
    for (std::uint32_t i = 1; i < static_cast<std::uint32_t>(sph.vertices.size()); ++i) {
        const double ang =
            std::acos(std::clamp(ddg::v_dot(sph.vertices[v0], sph.vertices[i]), -1.0, 1.0));
        if (ang > 1.3 && ang < 1.8) {
            best_ang = ang;
            v1 = i;
            break;
        }
    }
    const auto gpath = spectral::shortest_geodesic_path(sph, v0, v1, 20);
    check(gpath.ok && gpath.points.size() >= 3 && std::fabs(gpath.length - best_ang) < 0.05,
          "Geodesic shortest path matches sphere great-circle arc length");

    // 4. Conformalized MCF Skeleton Contraction
    const auto mcf = spectral::compute_mcf_skeleton(sph, 8, 2.5);
    check(mcf.ok && mcf.final_volume < mcf.initial_volume * 0.35,
          "Conformalized MCF smoothly contracts volume without blowup");

    // 5. Rigid ICP Registration (recover known rotation + translation to < 1e-5 RMS)
    const double ang1 = 0.24, ang2 = -0.19;
    const double c1 = std::cos(ang1), s1 = std::sin(ang1);
    const double c2 = std::cos(ang2), s2 = std::sin(ang2);
    const geom::Vec3d shift{0.22, -0.15, 0.18};
    std::vector<geom::Vec3d> src_pts;
    std::vector<geom::Vec3d> dst_pts;
    for (const auto& v : sph.vertices) {
        // Anisotropic stretch so shape has no rotational ambiguity
        const geom::Vec3d p{v.x * 1.4, v.y * 0.9, v.z * 0.6};
        src_pts.push_back(p);
        const geom::Vec3d r1{c1 * p.x - s1 * p.y, s1 * p.x + c1 * p.y, p.z};
        const geom::Vec3d r2{r1.x, c2 * r1.y - s2 * r1.z, s2 * r1.y + c2 * r1.z};
        dst_pts.push_back(ddg::v_add(r2, shift));
    }
    const auto icp = spectral::align_icp_rigid(src_pts, dst_pts, 60, 1e-10);
    check(icp.ok && icp.rms_error < 1e-5, "Rigid ICP recovers exact 3D pose (RMS < 1e-5)");

    std::printf(
        "[Phase15] UV(LSCM=%.3f ARAP_area=%.3f) LB(l1..3=%.3f,%.3f,%.3f) Geod=%.3f/%.3f ICP=%.2e "
        "OK\n",
        lscm.distortion.mean_conformal_error, arap.distortion.mean_area_ratio, spec.eigenvalues[1],
        spec.eigenvalues[2], spec.eigenvalues[3], gpath.length, best_ang, icp.rms_error);
}

void test_phase16_nurbs_subdiv_dc_tet() {
    // 1. Exact NURBS Circle + Analytical Derivative + Boehm Knot Insertion
    const double R = 2.5;
    const auto circ = cad::make_nurbs_circle(R, 0.5);
    const auto circ_ref = circ.insert_knot(0.125).insert_knot(0.625);
    check(circ_ref.control_points.size() == circ.control_points.size() + 2,
          "Boehm knot insertion adds 2 control points");

    double max_rad_err = 0.0, max_orth_err = 0.0, max_knot_err = 0.0;
    for (int i = 0; i <= 36; ++i) {
        const double u = static_cast<double>(i) / 36.0;
        const geom::Vec3d p = circ.eval(u);
        const geom::Vec3d dp = circ.derivative(u);
        const geom::Vec3d pr = circ_ref.eval(u);
        max_rad_err = std::max(max_rad_err, std::fabs(std::hypot(p.x, p.y) - R));
        const double ortho = std::fabs(p.x * dp.x + p.y * dp.y) / std::max(1e-12, ddg::v_norm(dp));
        max_orth_err = std::max(max_orth_err, ortho);
        max_knot_err = std::max(max_knot_err, ddg::v_norm(ddg::v_sub(p, pr)));
    }
    check(max_rad_err < 1e-12, "Exact rational NURBS circle radius error < 1e-12");
    check(max_orth_err < 1e-11, "NURBS analytical tangent orthogonal to circle radius");
    check(max_knot_err < 1e-12, "Boehm knot insertion preserves curve geometry identically");

    // NURBS Surface patch tessellation
    cad::NurbsSurface ns;
    ns.degree_u = 2;
    ns.degree_v = 2;
    ns.nu_ctrl = 3;
    ns.nv_ctrl = 3;
    ns.knots_u = {0, 0, 0, 1, 1, 1};
    ns.knots_v = {0, 0, 0, 1, 1, 1};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            const double x = static_cast<double>(i) - 1.0;
            const double y = static_cast<double>(j) - 1.0;
            ns.control_points.push_back({x, y, (i == 1 && j == 1) ? 1.0 : 0.0});
        }
    }
    const auto nmesh = ns.tessellate(10, 10);
    check(nmesh.vertices.size() == 100 && nmesh.triangles.size() == 162,
          "NURBS surface tessellation produces 10x10 grid mesh");

    // 2. Loop & Catmull-Clark Subdivision Surfaces
    ddg::SurfaceMesh oct;
    oct.vertices = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
    oct.triangles = {{0, 2, 4}, {2, 1, 4}, {1, 3, 4}, {3, 0, 4},
                     {2, 0, 5}, {1, 2, 5}, {3, 1, 5}, {0, 3, 5}};
    const auto loop2 = cad::subdivide_loop(oct, 2);
    check(loop2.triangles.size() == 128 && mesh::check_topology(loop2.triangles).ok(),
          "Loop subdivision (2 levels) yields 128 closed manifold triangles");

    cad::PolyMesh cube;
    cube.vertices = {{-1, -1, -1}, {1, -1, -1}, {1, 1, -1}, {-1, 1, -1},
                     {-1, -1, 1},  {1, -1, 1},  {1, 1, 1},  {-1, 1, 1}};
    cube.faces = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4},
                  {3, 7, 6, 2}, {0, 4, 7, 3}, {1, 2, 6, 5}};
    const auto cc2 = cad::subdivide_catmull_clark(cube, 2);
    const auto cc2_tri = cc2.to_surface_mesh();
    check(cc2.faces.size() == 96 && mesh::check_topology(cc2_tri.triangles).ok(),
          "Catmull-Clark subdivision (2 levels) yields 96 quads (closed manifold)");

    // 3. Sharp-Feature-Preserving Dual Contouring (QEF) on Cube SDF (exact corners +/-0.8)
    const double half_s = 0.8;
    auto box_sdf = [&](const geom::Vec3d& p) noexcept -> double {
        const double qx = std::fabs(p.x) - half_s;
        const double qy = std::fabs(p.y) - half_s;
        const double qz = std::fabs(p.z) - half_s;
        const double out_d = std::sqrt(std::max(qx, 0.0) * std::max(qx, 0.0) +
                                       std::max(qy, 0.0) * std::max(qy, 0.0) +
                                       std::max(qz, 0.0) * std::max(qz, 0.0));
        const double in_d = std::min(std::max({qx, qy, qz}), 0.0);
        return out_d + in_d;
    };
    auto box_grad = [&](const geom::Vec3d& p) noexcept -> geom::Vec3d {
        const double ax = std::fabs(p.x), ay = std::fabs(p.y), az = std::fabs(p.z);
        if (ax >= ay && ax >= az) return {(p.x >= 0.0) ? 1.0 : -1.0, 0.0, 0.0};
        if (ay >= ax && ay >= az) return {0.0, (p.y >= 0.0) ? 1.0 : -1.0, 0.0};
        return {0.0, 0.0, (p.z >= 0.0) ? 1.0 : -1.0};
    };
    remesh::DualContourOptions dcopt;
    dcopt.bmin = {-1.35, -1.35, -1.35};
    dcopt.bmax = {1.35, 1.35, 1.35};
    dcopt.nx = dcopt.ny = dcopt.nz = 16;
    const auto dc = remesh::extract_isosurface_dual_contouring(box_sdf, box_grad, dcopt);
    check(mesh::check_topology(dc.triangles).ok(), "Dual Contouring cube is closed 2-manifold");
    double dc_vol = 0.0;
    double best_corner_dist = 1e9;
    for (const auto& t : dc.triangles) {
        dc_vol +=
            ddg::v_dot(dc.vertices[t[0]], ddg::v_cross(dc.vertices[t[1]], dc.vertices[t[2]])) / 6.0;
    }
    for (const auto& v : dc.vertices) {
        best_corner_dist =
            std::min(best_corner_dist, ddg::v_norm(ddg::v_sub(v, {half_s, half_s, half_s})));
    }
    const double exact_vol = 8.0 * half_s * half_s * half_s;  // 4.096
    check(best_corner_dist < 1e-3, "Dual Contouring QEF recovers exact sharp 90-deg cube corner");
    check(std::fabs(dc_vol - exact_vol) < 0.02, "Dual Contouring cube volume matches 4.096");

    // 4. Volumetric 3D Tetrahedral Meshing of Non-Convex Torus (exact analytic volume 2*pi^2*R*r^2)
    const ddg::SurfaceMesh tor = make_torus(1.0, 0.38, 24, 14);
    remesh::TetMeshOptions topt;
    topt.interior_grid_res = 8;
    const auto tm = remesh::tetrahedralize_closed_mesh(tor, topt);
    double tor_surf_vol = 0.0;
    for (const auto& t : tor.triangles) {
        tor_surf_vol +=
            ddg::v_dot(tor.vertices[t[0]], ddg::v_cross(tor.vertices[t[1]], tor.vertices[t[2]])) /
            6.0;
    }
    check(tm.ok && tm.tets.size() > 200 && tm.min_tet_volume > 0.0,
          "Volumetric tetrahedralization generates positively-oriented interior tets");
    check(std::fabs(tm.total_volume - tor_surf_vol) / tor_surf_vol < 0.06,
          "Torus tetrahedral volume closely matches enclosed mesh volume");

    std::printf(
        "[Phase16] NURBS(rad=%.1e knot=%.1e) Loop=%zu CC=%zu DC(vol=%.3f corner=%.1e) Tet=%zu "
        "(vol=%.3f/%.3f) OK\n",
        max_rad_err, max_knot_err, loop2.triangles.size(), cc2.faces.size(), dc_vol,
        best_corner_dist, tm.tets.size(), tm.total_volume, tor_surf_vol);
}

}  // namespace

int main() {
    test_phase15_param_and_spectral();
    test_phase16_nurbs_subdiv_dc_tet();
    std::printf("Phase 15 & 16 checks: %d passed, %d failed\n", g_checks - g_fails, g_fails);
    return (g_fails == 0) ? 0 : 1;
}
