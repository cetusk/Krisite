#include <cassert>
#include <cmath>
#include <cstdio>
#include <unordered_map>
#include <vector>

#include "krisite/cad/fillet_bevel.hpp"
#include "krisite/ddg/surface_ddg.hpp"

using namespace krisite;

struct MeshAudit {
    std::size_t V = 0;
    std::size_t E = 0;
    std::size_t F = 0;
    std::int64_t chi = 0;
    std::size_t boundary_edges = 0;
    std::size_t non_manifold_edges = 0;
    std::size_t degenerate_tris = 0;
    double signed_volume = 0.0;
    bool manifold = false;
};

static MeshAudit audit_mesh(const ddg::SurfaceMesh& m) {
    MeshAudit a{};
    a.V = m.vertices.size();
    a.F = m.triangles.size();
    auto dkey = [](std::uint32_t u, std::uint32_t v) -> std::uint64_t {
        return (static_cast<std::uint64_t>(u) << 32) | v;
    };
    auto ukey = [](std::uint32_t u, std::uint32_t v) -> std::uint64_t {
        if (u > v) std::swap(u, v);
        return (static_cast<std::uint64_t>(u) << 32) | v;
    };
    std::unordered_map<std::uint64_t, int> directed;
    std::unordered_map<std::uint64_t, int> undirected;
    double vol6 = 0.0;
    for (const auto& t : m.triangles) {
        if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0]) {
            ++a.degenerate_tris;
            continue;
        }
        const auto& p0 = m.vertices[t[0]];
        const auto& p1 = m.vertices[t[1]];
        const auto& p2 = m.vertices[t[2]];
        vol6 += ddg::v_dot(p0, ddg::v_cross(p1, p2));
        for (int k = 0; k < 3; ++k) {
            std::uint32_t u = t[k], v = t[(k + 1) % 3];
            ++directed[dkey(u, v)];
            ++undirected[ukey(u, v)];
        }
    }
    a.E = undirected.size();
    for (const auto& [k, cnt] : directed) {
        if (cnt != 1) ++a.non_manifold_edges;
        std::uint32_t u = static_cast<std::uint32_t>(k >> 32);
        std::uint32_t v = static_cast<std::uint32_t>(k & 0xFFFFFFFFULL);
        if (directed.find(dkey(v, u)) == directed.end()) ++a.boundary_edges;
    }
    for (const auto& [k, cnt] : undirected) {
        if (cnt > 2) ++a.non_manifold_edges;
    }
    a.signed_volume = vol6 / 6.0;
    // Count only referenced vertices for Euler characteristic
    std::vector<bool> used(m.vertices.size(), false);
    std::size_t v_used = 0;
    for (const auto& t : m.triangles) {
        for (int k = 0; k < 3; ++k) {
            if (!used[t[k]]) {
                used[t[k]] = true;
                ++v_used;
            }
        }
    }
    a.V = v_used;
    a.chi = static_cast<std::int64_t>(a.V) - static_cast<std::int64_t>(a.E) +
            static_cast<std::int64_t>(a.F);
    a.manifold =
        (a.F >= 4 && a.boundary_edges == 0 && a.non_manifold_edges == 0 && a.degenerate_tris == 0);
    return a;
}

static ddg::SurfaceMesh make_box(double sx, double sy, double sz) {
    ddg::SurfaceMesh m;
    double hx = 0.5 * sx, hy = 0.5 * sy, hz = 0.5 * sz;
    m.vertices = {
        {-hx, -hy, -hz}, {hx, -hy, -hz}, {hx, hy, -hz}, {-hx, hy, -hz},
        {-hx, -hy, hz},  {hx, -hy, hz},  {hx, hy, hz},  {-hx, hy, hz},
    };
    m.triangles = {
        {0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4},
        {2, 3, 7}, {2, 7, 6}, {0, 4, 7}, {0, 7, 3}, {1, 2, 6}, {1, 6, 5},
    };
    return m;
}

// Extrude a 2D simple CCW polygon (with optional CW hole) along X in [-hx, +hx]
static ddg::SurfaceMesh extrude_2d_x(const std::vector<std::array<double, 2>>& outer,
                                     const std::vector<std::array<double, 2>>& hole, double hx) {
    ddg::SurfaceMesh m;
    // Build vertices: front (+hx) and back (-hx)
    // Face +X has normal (+1, 0, 0), basis (b1 = +Y, b2 = +Z) -> (y, z) CCW gives +X normal!
    const std::size_t no = outer.size();
    const std::size_t nh = hole.size();
    // 0..no-1: front outer; no..2*no-1: back outer
    for (auto p : outer) m.vertices.push_back({hx, p[0], p[1]});
    for (auto p : outer) m.vertices.push_back({-hx, p[0], p[1]});
    // Hole vertices if any
    const std::size_t hf0 = m.vertices.size();
    for (auto p : hole) m.vertices.push_back({hx, p[0], p[1]});
    const std::size_t hb0 = m.vertices.size();
    for (auto p : hole) m.vertices.push_back({-hx, p[0], p[1]});

    // Side quads for outer loop
    for (std::size_t i = 0; i < no; ++i) {
        std::uint32_t i1 = static_cast<std::uint32_t>((i + 1) % no);
        std::uint32_t f0 = static_cast<std::uint32_t>(i);
        std::uint32_t f1 = i1;
        std::uint32_t b0 = static_cast<std::uint32_t>(no + i);
        std::uint32_t b1 = static_cast<std::uint32_t>(no + i1);
        // Outer CCW in (y, z): edge f0 -> f1 has outward side normal in (+Y,+Z) rotated -90 deg
        // Quad (f0, b0, b1, f1) has normal (b0-f0)x(f1-f0) = (-X)x(d) -> outward!
        m.triangles.push_back({f0, b0, b1});
        m.triangles.push_back({f0, b1, f1});
    }
    // Side quads for hole loop (CW in (y, z) -> same formula gives inward-to-hole =
    // outward-from-solid!)
    for (std::size_t i = 0; i < nh; ++i) {
        std::uint32_t i1 = static_cast<std::uint32_t>((i + 1) % nh);
        std::uint32_t f0 = static_cast<std::uint32_t>(hf0 + i);
        std::uint32_t f1 = static_cast<std::uint32_t>(hf0 + i1);
        std::uint32_t b0 = static_cast<std::uint32_t>(hb0 + i);
        std::uint32_t b1 = static_cast<std::uint32_t>(hb0 + i1);
        m.triangles.push_back({f0, b0, b1});
        m.triangles.push_back({f0, b1, f1});
    }

    // Triangulate front (+X, CCW) and back (-X, reversed!) faces using fillet_detail helpers
    std::vector<std::uint32_t> f_ids, b_ids;
    std::vector<cad::fillet_detail::Vec2d> f_pts, b_pts;
    for (std::size_t i = 0; i < no; ++i) {
        f_ids.push_back(static_cast<std::uint32_t>(i));
        f_pts.push_back({outer[i][0], outer[i][1]});
        b_ids.push_back(static_cast<std::uint32_t>(no + i));
        b_pts.push_back({outer[i][0], outer[i][1]});
    }
    if (nh >= 3) {
        std::vector<std::vector<std::uint32_t>> f_hids(1), b_hids(1);
        std::vector<std::vector<cad::fillet_detail::Vec2d>> f_hpts(1), b_hpts(1);
        for (std::size_t i = 0; i < nh; ++i) {
            f_hids[0].push_back(static_cast<std::uint32_t>(hf0 + i));
            f_hpts[0].push_back({hole[i][0], hole[i][1]});
            b_hids[0].push_back(static_cast<std::uint32_t>(hb0 + i));
            b_hpts[0].push_back({hole[i][0], hole[i][1]});
        }
        cad::fillet_detail::splice_holes_2d(f_ids, f_pts, f_hids, f_hpts);
        cad::fillet_detail::splice_holes_2d(b_ids, b_pts, b_hids, b_hpts);
    }
    std::vector<std::array<std::uint32_t, 3>> ftris, btris;
    cad::fillet_detail::triangulate_polygon_2d(f_ids, f_pts, ftris);
    cad::fillet_detail::triangulate_polygon_2d(b_ids, b_pts, btris);
    for (auto t : ftris) m.triangles.push_back(t);
    for (auto t : btris) m.triangles.push_back({t[0], t[2], t[1]});
    return m;
}

static void check_case(const char* name, const ddg::SurfaceMesh& in, const cad::BevelOptions& opt,
                       std::int64_t expected_chi, bool expect_general, int vol_sign) {
    auto in_a = audit_mesh(in);
    assert(in_a.manifold && in_a.chi == expected_chi);
    auto r = cad::bevel_mesh(in, opt);
    assert(r.ok);
    assert(r.used_general_mode == expect_general);
    auto a = audit_mesh(r.mesh);
    std::printf(
        "%-34s: ok=%d gen=%d MF=%d chi=%lld (exp %lld) V=%zu F=%zu edges=%zu(cvx=%zu,ccv=%zu) "
        "corners=%zu vol=%.4f (in=%.4f)\n",
        name, int(r.ok), int(r.used_general_mode), int(a.manifold), (long long)a.chi,
        (long long)expected_chi, a.V, a.F, r.sharp_edges_beveled, r.convex_edges_beveled,
        r.concave_edges_beveled, r.corners_rounded, a.signed_volume, in_a.signed_volume);
    assert(a.manifold);
    assert(a.chi == expected_chi);
    assert(a.signed_volume > 0.0);
    if (vol_sign < 0) assert(a.signed_volume < in_a.signed_volume);
    if (vol_sign > 0) assert(a.signed_volume > in_a.signed_volume);
}

int main() {
    auto cube = make_box(2.0, 2.0, 2.0);
    // L-bracket (non-convex, 1 reflex inner edge, volume = (2*2 - 1*1)*2 = 6.0)
    auto lbracket = extrude_2d_x({{-1, -1}, {1, -1}, {1, 0}, {0, 0}, {0, 1}, {-1, 1}}, {}, 1.0);
    // U-channel (non-convex, 2 reflex inner edges, volume = (3*2 - 1*1.2)*2 = 9.6)
    auto uchannel = extrude_2d_x({{-1.5, -1.0},
                                  {1.5, -1.0},
                                  {1.5, 1.0},
                                  {0.5, 1.0},
                                  {0.5, -0.2},
                                  {-0.5, -0.2},
                                  {-0.5, 1.0},
                                  {-1.5, 1.0}},
                                 {}, 1.0);
    // Genus-1 hollow frame (square 3x3 with 1.2x1.2 square through-hole, chi = 0, vol = (9
    // - 1.44)*1.6 = 12.096)
    auto frame = extrude_2d_x({{-1.5, -1.5}, {1.5, -1.5}, {1.5, 1.5}, {-1.5, 1.5}},
                              {{-0.6, -0.6}, {-0.6, 0.6}, {0.6, 0.6}, {0.6, -0.6}}, 0.8);

    // 1. Convex cube auto (uses ConvexHalfSpace)
    {
        cad::BevelOptions o;
        o.radius = 0.2;
        o.segments = 4;
        check_case("1. Cube Auto (ConvexHalfSpace)", cube, o, 2, false, -1);
    }
    // 2. Convex cube GeneralMesh uniform fillet
    {
        cad::BevelOptions o;
        o.radius = 0.2;
        o.segments = 4;
        o.mode = cad::BevelMode::GeneralMesh;
        check_case("2. Cube GeneralMesh fillet s=4", cube, o, 2, true, -1);
    }
    // 3. Convex cube Variable-Radius fillet (r: 0.08 -> 0.30 along Z)
    {
        cad::BevelOptions o;
        o.radius = 0.08;
        o.radius_end = 0.30;
        o.variable_radius = true;
        o.var_axis = {0.0, 0.0, 1.0};
        o.segments = 4;
        check_case("3. Cube Variable-Radius Z fillet", cube, o, 2, true, -1);
    }
    // 4. L-bracket Auto chamfer (s=1) — convex + concave
    {
        cad::BevelOptions o;
        o.radius = 0.15;
        o.segments = 1;
        check_case("4. L-Bracket Auto chamfer s=1", lbracket, o, 2, true, 0);
    }
    // 5. L-bracket Auto rolling-ball fillet (s=4) — convex + concave
    {
        cad::BevelOptions o;
        o.radius = 0.15;
        o.segments = 4;
        check_case("5. L-Bracket Auto fillet s=4", lbracket, o, 2, true, 0);
    }
    // 6. L-bracket CONCAVE-ONLY fillet (classic CAD internal stress-relief fillet -> volume MUST
    // INCREASE!)
    {
        cad::BevelOptions o;
        o.radius = 0.25;
        o.segments = 5;
        o.bevel_convex = false;
        o.bevel_concave = true;
        check_case("6. L-Bracket Concave-Only s=5", lbracket, o, 2, true, +1);
    }
    // 7. L-bracket Variable-Radius lambda fillet
    {
        cad::BevelOptions o;
        o.segments = 4;
        auto r = cad::bevel_mesh_variable(
            lbracket, o, [](const geom::Vec3d& p) { return 0.08 + 0.14 * 0.5 * (p.x + 1.0); });
        auto a = audit_mesh(r.mesh);
        std::printf(
            "%-34s: ok=%d gen=%d MF=%d chi=%lld V=%zu F=%zu edges=%zu(cvx=%zu,ccv=%zu) vol=%.4f\n",
            "7. L-Bracket Lambda Var-Radius", int(r.ok), int(r.used_general_mode), int(a.manifold),
            (long long)a.chi, a.V, a.F, r.sharp_edges_beveled, r.convex_edges_beveled,
            r.concave_edges_beveled, a.signed_volume);
        assert(r.ok && r.used_general_mode && a.manifold && a.chi == 2);
        assert(r.concave_edges_beveled == 1 && r.convex_edges_beveled > 0);
    }
    // 8. U-channel (2 concave edges + convex edges)
    {
        cad::BevelOptions o;
        o.radius = 0.14;
        o.segments = 3;
        check_case("8. U-Channel Auto fillet s=3", uchannel, o, 2, true, 0);
    }
    // 9. Genus-1 Hollow Frame (chi = 0, outer convex + inner concave/convex edges!)
    {
        cad::BevelOptions o;
        o.radius = 0.12;
        o.segments = 3;
        check_case("9. Genus-1 Hollow Frame s=3", frame, o, 0, true, 0);
    }
    // 10. Genus-1 Hollow Frame Concave-Only (4 inner hole wall corners -> volume increases!)
    {
        cad::BevelOptions o;
        o.radius = 0.18;
        o.segments = 4;
        o.bevel_convex = false;
        o.bevel_concave = true;
        check_case("10. Hollow Frame Concave-Only", frame, o, 0, true, +1);
    }

    std::printf("ALL_10_NONCONVEX_VAR_FILLET_TESTS_PASSED\n");
    return 0;
}
