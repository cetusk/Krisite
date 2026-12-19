// Krisite — Phase 14 Unit & Stress Tests:
//   3D Clipped Voronoi / Power Diagram / Lloyd CVT,
//   Minimum Enclosing Sphere (Welzl) / Minimum-Volume OBB / GJK-EPA / Minkowski Sum,
//   2D Convex Hull / Delaunay / Voronoi / Boolean / Offset / Polygon-with-Holes Triangulation
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

#include "krisite/collision/bounding_gjk.hpp"
#include "krisite/geom2d/geom2d.hpp"
#include "krisite/mesh/topology.hpp"
#include "krisite/voronoi/voronoi3d.hpp"

using namespace krisite;

namespace {

int g_checks = 0;
int g_fails = 0;

void check(bool cond, const char* msg) {
    ++g_checks;
    if (!cond) {
        ++g_fails;
        std::fprintf(stderr, "FAIL: %s\n", msg);
    }
}

std::vector<geom::Vec3d> box_verts(double x0, double y0, double z0, double x1, double y1,
                                   double z1) {
    return {{x0, y0, z0}, {x1, y0, z0}, {x1, y1, z0}, {x0, y1, z0},
            {x0, y0, z1}, {x1, y0, z1}, {x1, y1, z1}, {x0, y1, z1}};
}

void test_voronoi_power_cvt() {
    std::mt19937 rng(1401);
    std::uniform_real_distribution<double> uni(-0.95, 0.95);
    std::vector<geom::Vec3d> sites(32);
    for (auto& s : sites) s = {uni(rng), uni(rng), uni(rng)};

    const geom::Vec3d bmin{-1.0, -1.0, -1.0};
    const geom::Vec3d bmax{1.0, 1.0, 1.0};

    // 1. 3D Clipped Voronoi volume conservation & manifoldness
    const auto vor = voronoi::compute_voronoi_3d(sites, bmin, bmax);
    check(vor.cells.size() == sites.size(), "Voronoi 3D cell count");
    check(std::fabs(vor.total_volume - 8.0) < 1e-6, "Voronoi 3D exact volume conservation == 8.0");

    bool all_mf = true;
    bool all_nearest = true;
    for (std::size_t i = 0; i < sites.size(); ++i) {
        const auto m = vor.cells[i].to_surface_mesh();
        if (!mesh::check_topology(m.triangles).ok()) all_mf = false;
        double v = 0.0;
        geom::Vec3d cen{0, 0, 0};
        vor.cells[i].volume_and_centroid(v, cen);
        const double d_self = ddg::v_norm2(ddg::v_sub(cen, sites[i]));
        for (std::size_t j = 0; j < sites.size(); ++j) {
            if (ddg::v_norm2(ddg::v_sub(cen, sites[j])) + 1e-8 < d_self) all_nearest = false;
        }
    }
    check(all_mf, "All 32 Voronoi 3D cells are closed 2-manifolds");
    check(all_nearest, "Every Voronoi 3D cell centroid is closest to its own site");

    // 2. 3D Power Diagram (Laguerre)
    std::vector<double> w(sites.size(), 0.0);
    w[0] = 0.45;  // Boost site 0 weight -> cell 0 must expand
    const auto pwr = voronoi::compute_power_diagram_3d(sites, w, bmin, bmax);
    check(std::fabs(pwr.total_volume - 8.0) < 1e-6, "Power Diagram 3D volume conservation == 8.0");
    check(pwr.cells[0].volume() > vor.cells[0].volume() * 1.2,
          "Weighted site expands in 3D Power Diagram");

    // 3. Lloyd CVT relaxation
    const auto cvt = voronoi::lloyd_cvt_3d(sites, bmin, bmax, 8);
    check(std::fabs(cvt.diagram.total_volume - 8.0) < 1e-6, "CVT 3D volume conservation == 8.0");
    check(cvt.energy_history.back() < cvt.energy_history.front(),
          "Lloyd CVT quantization shift energy strictly decreases");

    std::printf("[Voronoi3D] 32 cells vol=%.6f (err=%.2e) CVT energy %.4f -> %.4f OK\n",
                vor.total_volume, std::fabs(vor.total_volume - 8.0), cvt.energy_history.front(),
                cvt.energy_history.back());
}

void test_bounding_gjk_minkowski() {
    // 1. Welzl Minimum Enclosing Sphere
    std::mt19937 rng(1402);
    std::uniform_real_distribution<double> uni(-1.0, 1.0);
    const geom::Vec3d true_c{1.2, -2.3, 0.7};
    const double true_r = 2.5;
    std::vector<geom::Vec3d> ball_pts;
    while (ball_pts.size() < 400) {
        const double x = uni(rng), y = uni(rng), z = uni(rng);
        if (x * x + y * y + z * z <= 1.0) {
            ball_pts.push_back(
                {true_c.x + true_r * x, true_c.y + true_r * y, true_c.z + true_r * z});
        }
    }
    const auto sph = collision::minimum_enclosing_sphere(ball_pts);
    bool all_in = true;
    for (const auto& p : ball_pts) {
        if (!sph.contains(p, 1e-7)) all_in = false;
    }
    check(all_in, "Welzl sphere encloses all 400 points");
    check(sph.radius <= true_r + 1e-6, "Welzl radius <= true enclosing ball radius");

    // Regular cube vertices: exact circumradius = sqrt(3)
    const auto cube = box_verts(-1, -1, -1, 1, 1, 1);
    const auto cube_sph = collision::minimum_enclosing_sphere(cube);
    check(std::fabs(cube_sph.radius - std::sqrt(3.0)) < 1e-6, "Welzl exact cube circumradius");

    // 2. Minimum-Volume OBB on arbitrarily rotated 4 x 1 x 0.5 box (exact volume = 2.0)
    const double a1 = 0.645, a2 = 0.506;
    const double c1 = std::cos(a1), s1 = std::sin(a1);
    const double c2 = std::cos(a2), s2 = std::sin(a2);
    auto rot = [&](geom::Vec3d p) -> geom::Vec3d {
        geom::Vec3d q{c1 * p.x - s1 * p.y, s1 * p.x + c1 * p.y, p.z};
        return {q.x, c2 * q.y - s2 * q.z, s2 * q.y + c2 * q.z};
    };
    std::vector<geom::Vec3d> rot_box;
    for (const auto& v : box_verts(-2.0, -0.5, -0.25, 2.0, 0.5, 0.25)) rot_box.push_back(rot(v));
    const auto obb = collision::compute_obb(rot_box);
    bool obb_all_in = true;
    for (const auto& p : rot_box) {
        if (!obb.contains(p, 1e-6)) obb_all_in = false;
    }
    check(obb_all_in, "OBB encloses all rotated box points");
    check(std::fabs(obb.volume() - 2.0) < 1e-4, "Minimum-volume OBB recovers exact volume 2.0");

    // 3. GJK separated distance (axis-aligned & diagonal) + EPA penetration depth
    const auto box_a = box_verts(0.0, 0.0, 0.0, 2.0, 2.0, 2.0);
    const auto box_sep = box_verts(2.75, 0.0, 0.0, 4.75, 2.0, 2.0);
    const auto g1 = collision::gjk_epa_convex(box_a, box_sep);
    check(!g1.intersecting, "GJK detects separated boxes");
    check(std::fabs(g1.distance - 0.75) < 1e-6, "GJK exact axis separation == 0.75");
    check(std::fabs(ddg::v_norm(ddg::v_sub(g1.closest_b, g1.closest_a)) - 0.75) < 1e-6,
          "GJK closest point pair distance == 0.75");

    const auto box_diag = box_verts(2.5, 2.5, 0.0, 4.5, 4.5, 2.0);
    const auto g2 = collision::gjk_epa_convex(box_a, box_diag);
    check(!g2.intersecting, "GJK detects diagonally separated boxes");
    check(std::fabs(g2.distance - std::sqrt(0.5)) < 1e-6,
          "GJK exact diagonal distance == sqrt(0.5)");

    const auto box_pen = box_verts(1.65, 0.2, 0.2, 3.65, 1.8, 1.8);
    const auto g3 = collision::gjk_epa_convex(box_a, box_pen);
    check(g3.intersecting, "GJK/EPA detects intersecting boxes");
    check(std::fabs(g3.penetration_depth - 0.35) < 1e-5, "EPA exact penetration depth == 0.35");

    // 4. Exact Convex Minkowski Sum: [0,2]^3 (+) [0,1]^3 = [0,3]^3 (volume 27)
    const auto box_unit = box_verts(0.0, 0.0, 0.0, 1.0, 1.0, 1.0);
    const auto msum = collision::minkowski_sum_convex(box_a, box_unit);
    check(mesh::check_topology(msum.triangles).ok(), "Minkowski sum is closed 2-manifold (MF=1)");
    double mvol = 0.0;
    for (const auto& t : msum.triangles) {
        mvol += ddg::v_dot(msum.vertices[t[0]],
                           ddg::v_cross(msum.vertices[t[1]], msum.vertices[t[2]])) /
                6.0;
    }
    check(std::fabs(mvol - 27.0) < 1e-4, "Minkowski sum exact volume == 27.0");

    std::printf(
        "[Collision] Welzl r=%.4f OBB vol=%.4f GJK sep=%.4f EPA pen=%.4f Mink vol=%.4f OK\n",
        sph.radius, obb.volume(), g1.distance, g3.penetration_depth, mvol);
}

void test_geom2d_suite() {
    // 1. 2D Convex Hull
    std::mt19937 rng(1403);
    std::uniform_real_distribution<double> uni(0.05, 1.95);
    std::vector<geom2d::Pt2> pts = {{0, 0}, {2, 0}, {2, 2}, {0, 2}};
    for (int i = 0; i < 80; ++i) pts.push_back({uni(rng), uni(rng)});
    const auto hull = geom2d::convex_hull_2d(pts);
    check(hull.size() == 4 && std::fabs(geom2d::signed_area_2d(hull) - 4.0) < 1e-9,
          "2D Convex Hull exact 4 corners & area 4.0");

    // 2. 2D Bowyer-Watson Delaunay + empty circumcircle property
    std::vector<geom2d::Pt2> dpts;
    for (int i = 0; i < 40; ++i) dpts.push_back({uni(rng), uni(rng)});
    const auto dt = geom2d::delaunay_2d(dpts);
    check(!dt.triangles.empty(), "2D Delaunay non-empty");
    bool empty_circ = true;
    for (const auto& t : dt.triangles) {
        if (geom2d::cross2(dpts[t[0]], dpts[t[1]], dpts[t[2]]) <= 0.0) empty_circ = false;
        for (std::uint32_t pi = 0; pi < static_cast<std::uint32_t>(dpts.size()); ++pi) {
            if (pi == t[0] || pi == t[1] || pi == t[2]) continue;
            if (geom2d::in_circumcircle_2d(dpts[t[0]], dpts[t[1]], dpts[t[2]], dpts[pi])) {
                empty_circ = false;
            }
        }
    }
    check(empty_circ, "2D Delaunay satisfies strict empty circumcircle property");

    // 3. 2D Clipped Voronoi area conservation
    std::vector<geom2d::Pt2> vsites;
    for (int i = 0; i < 24; ++i) vsites.push_back({uni(rng), uni(rng)});
    const auto v2 = geom2d::compute_voronoi_2d(vsites, {0, 0}, {2, 2});
    check(std::fabs(v2.total_area - 4.0) < 1e-9, "2D Voronoi exact area conservation == 4.0");

    // 4. 2D Boolean Operations (non-convex L-shape vs overlapping square)
    const geom2d::Polygon2 lshape = {{0, 0}, {3, 0}, {3, 1}, {1, 1}, {1, 3}, {0, 3}};  // area = 5
    const geom2d::Polygon2 sq = {{0.5, 0.5}, {2.5, 0.5}, {2.5, 2.5}, {0.5, 2.5}};      // area = 4
    auto sum_area = [](const std::vector<geom2d::Polygon2>& loops) {
        double a = 0.0;
        for (const auto& l : loops) a += geom2d::signed_area_2d(l);
        return a;
    };
    const double a_u = sum_area(geom2d::boolean_2d(lshape, sq, geom2d::BoolOp2D::Union));
    const double a_i = sum_area(geom2d::boolean_2d(lshape, sq, geom2d::BoolOp2D::Intersection));
    const double a_d = sum_area(geom2d::boolean_2d(lshape, sq, geom2d::BoolOp2D::Difference));
    // Exact overlap of L-shape and [0.5,2.5]^2: [0.5,2.5]x[0.5,1] (1.0) + [0.5,1]x[1,2.5] (0.75)
    // = 1.75
    check(std::fabs(a_i - 1.75) < 1e-6, "2D Boolean Intersection exact area == 1.75");
    check(std::fabs(a_u - 7.25) < 1e-6, "2D Boolean Union exact area == 7.25");
    check(std::fabs(a_d - 3.25) < 1e-6, "2D Boolean Difference exact area == 3.25");
    check(std::fabs((a_u + a_i) - (5.0 + 4.0)) < 1e-6, "2D Boolean inclusion-exclusion identity");

    // 5. 2D Polygon Offset (outward & inward with non-convex self-intersection cleanup)
    const geom2d::Polygon2 box2 = {{0, 0}, {2, 0}, {2, 2}, {0, 2}};
    const double a_exp = sum_area(geom2d::offset_polygon_2d(box2, 0.5));
    const double a_shr = sum_area(geom2d::offset_polygon_2d(box2, -0.25));
    check(std::fabs(a_exp - 9.0) < 1e-6, "2D outward offset square area == 9.0");
    check(std::fabs(a_shr - 2.25) < 1e-6, "2D inward offset square area == 2.25");

    // 6. 2D Polygon-with-Holes Triangulation (4x4 outer - 2x2 hole => area 12.0)
    geom2d::PolygonWithHoles2 pwh;
    pwh.outer = {{0, 0}, {4, 0}, {4, 4}, {0, 4}};
    pwh.holes = {{{1, 1}, {1, 3}, {3, 3}, {3, 1}}};
    const auto tri = geom2d::triangulate_polygon_with_holes_2d(pwh);
    double tri_area = 0.0;
    for (const auto& t : tri.triangles) {
        tri_area +=
            0.5 * geom2d::cross2(tri.vertices[t[0]], tri.vertices[t[1]], tri.vertices[t[2]]);
    }
    check(tri.triangles.size() >= 8 && std::fabs(tri_area - 12.0) < 1e-6,
          "2D Polygon-with-Holes triangulation exact area == 12.0");

    std::printf("[Geom2D] Hull=4 DT=%zu tris Vor=%.4f Bool(U=%.2f I=%.2f D=%.2f) HoleTri=%.2f OK\n",
                dt.triangles.size(), v2.total_area, a_u, a_i, a_d, tri_area);
}

}  // namespace

int main() {
    test_voronoi_power_cvt();
    test_bounding_gjk_minkowski();
    test_geom2d_suite();
    std::printf("Phase 14 checks: %d passed, %d failed\n", g_checks - g_fails, g_fails);
    return (g_fails == 0) ? 0 : 1;
}
