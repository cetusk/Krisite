// Krisite — Phase 10 総合単体テスト
//
// 検証項目:
//   1. 法線なし点群の向き付き法線推定（PCA + MST + GWN 外向き検証）
//   2. PointCloudGwn + Kuhn MT6 水密サーフェス再構成（MF=1 / χ=2 / t=1==t=4 決定性）
//   3. 厳密 3D Delaunay ベース Alpha Shapes（共球格子＋球点群）
//   4. 厳密自己交差解消＆外皮抽出（Layer 1 localized_boolean_nary: MF=1 / 体積検証）
//   5. 穴埋め（Liepa DP）＋ Biharmonic 曲率連続フェアリング（MF=1 / χ: 1→2）
//   6. 欠損開曲面の MeshGwn ソリッド化（15% 欠損球 → MF=1 / χ=2）
//   7. 特徴稜線保持等方リメッシング（鋭角立方体の稜線・コーナー・MF=1 保存）
//   8. 非自己交差・多様体保証 QEM 簡略化（球 1280→200 面・トーラス種数 1 保存・厳密 verify_nsi
//   確認）
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <random>
#include <utility>
#include <vector>

#include "krisite/krisite.hpp"

namespace {

using namespace krisite;

int g_checks = 0;
int g_fails = 0;

void expect(bool cond, const char* msg) {
    ++g_checks;
    if (!cond) {
        ++g_fails;
        std::fprintf(stderr, "FAIL: %s\n", msg);
    }
}

ddg::SurfaceMesh make_icosphere(double radius, int subdivisions) {
    const double phi = (1.0 + std::sqrt(5.0)) * 0.5;
    ddg::SurfaceMesh m;
    m.vertices = {
        {-1, phi, 0},  {1, phi, 0},  {-1, -phi, 0}, {1, -phi, 0}, {0, -1, phi},  {0, 1, phi},
        {0, -1, -phi}, {0, 1, -phi}, {phi, 0, -1},  {phi, 0, 1},  {-phi, 0, -1}, {-phi, 0, 1},
    };
    for (auto& v : m.vertices) v = ddg::v_scale(ddg::v_normalize_safe(v), radius);
    m.triangles = {
        {0, 11, 5},  {0, 5, 1},  {0, 1, 7},  {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4},
        {11, 10, 2}, {10, 7, 6}, {7, 1, 8},  {3, 9, 4},  {3, 4, 2},   {3, 2, 6}, {3, 6, 8},
        {3, 8, 9},   {4, 9, 5},  {2, 4, 11}, {6, 2, 10}, {8, 6, 7},   {9, 8, 1},
    };
    for (int s = 0; s < subdivisions; ++s) {
        std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint32_t> mid;
        auto get_mid = [&](std::uint32_t a, std::uint32_t b) -> std::uint32_t {
            if (a > b) std::swap(a, b);
            const auto key = std::make_pair(a, b);
            auto it = mid.find(key);
            if (it != mid.end()) return it->second;
            const auto id = static_cast<std::uint32_t>(m.vertices.size());
            m.vertices.push_back(ddg::v_scale(
                ddg::v_normalize_safe(ddg::v_add(m.vertices[a], m.vertices[b])), radius));
            mid[key] = id;
            return id;
        };
        std::vector<mesh::Tri> nxt;
        nxt.reserve(m.triangles.size() * 4);
        for (const auto& t : m.triangles) {
            const std::uint32_t a = get_mid(t[0], t[1]);
            const std::uint32_t b = get_mid(t[1], t[2]);
            const std::uint32_t c = get_mid(t[2], t[0]);
            nxt.push_back({t[0], a, c});
            nxt.push_back({t[1], b, a});
            nxt.push_back({t[2], c, b});
            nxt.push_back({a, b, c});
        }
        m.triangles = std::move(nxt);
    }
    return m;
}

ddg::SurfaceMesh make_torus(double major_r, double minor_r, int nu, int nv) {
    ddg::SurfaceMesh m;
    for (int i = 0; i < nu; ++i) {
        const double u = 2.0 * ddg::kPi * static_cast<double>(i) / static_cast<double>(nu);
        for (int j = 0; j < nv; ++j) {
            const double v = 2.0 * ddg::kPi * static_cast<double>(j) / static_cast<double>(nv);
            const double rr = major_r + minor_r * std::cos(v);
            m.vertices.push_back({rr * std::cos(u), rr * std::sin(u), minor_r * std::sin(v)});
        }
    }
    auto id = [nv](int i, int j) { return static_cast<std::uint32_t>(i * nv + j); };
    for (int i = 0; i < nu; ++i) {
        const int i1 = (i + 1) % nu;
        for (int j = 0; j < nv; ++j) {
            const int j1 = (j + 1) % nv;
            m.triangles.push_back({id(i, j), id(i1, j), id(i1, j1)});
            m.triangles.push_back({id(i, j), id(i1, j1), id(i, j1)});
        }
    }
    return m;
}

ddg::SurfaceMesh make_box(geom::Vec3d lo, geom::Vec3d hi) {
    ddg::SurfaceMesh m;
    m.vertices = {
        {lo.x, lo.y, lo.z}, {hi.x, lo.y, lo.z}, {hi.x, hi.y, lo.z}, {lo.x, hi.y, lo.z},
        {lo.x, lo.y, hi.z}, {hi.x, lo.y, hi.z}, {hi.x, hi.y, hi.z}, {lo.x, hi.y, hi.z},
    };
    m.triangles = {
        {0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4},
        {2, 3, 7}, {2, 7, 6}, {1, 2, 6}, {1, 6, 5}, {3, 0, 4}, {3, 4, 7},
    };
    return m;
}

double signed_volume(const ddg::SurfaceMesh& m) {
    double v = 0.0;
    for (const auto& t : m.triangles) {
        v += ddg::v_dot(m.vertices[t[0]], ddg::v_cross(m.vertices[t[1]], m.vertices[t[2]])) / 6.0;
    }
    return v;
}

void test_normal_estimation_and_gwn_reconstruct() {
    // 1. Fibonacci 球点群 600 点（法線なし）
    const int n = 600;
    const double golden = ddg::kPi * (3.0 - std::sqrt(5.0));
    std::vector<geom::Vec3d> pts;
    pts.reserve(n);
    for (int i = 0; i < n; ++i) {
        const double y = 1.0 - 2.0 * (static_cast<double>(i) + 0.5) / static_cast<double>(n);
        const double r = std::sqrt(std::max(0.0, 1.0 - y * y));
        const double th = golden * static_cast<double>(i);
        pts.push_back({std::cos(th) * r, y, std::sin(th) * r});
    }

    const std::vector<gwn::OrientedPoint> oriented = reconstruct::estimate_oriented_normals(pts);
    expect(oriented.size() == pts.size(), "oriented normal count matches");
    int aligned = 0;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        if (ddg::v_dot(oriented[i].normal, pts[i]) > 0.9) ++aligned;
    }
    expect(aligned == n, "all 600 estimated sphere normals outward aligned (>0.9)");

    // 2. GWN 面再構成（逐次 vs 並列 4 スレッド ビット完全一致 + MF=1 / χ=2）
    reconstruct::GwnReconstructOptions opts;
    opts.resolution = 20;
    opts.iso = 0.5;
    opts.threads = 1;
    const ddg::SurfaceMesh m_seq = reconstruct::reconstruct_point_cloud_gwn(oriented, opts);
    opts.threads = 4;
    const ddg::SurfaceMesh m_par = reconstruct::reconstruct_point_cloud_gwn(oriented, opts);

    expect(!m_seq.empty(), "gwn reconstruct non-empty");
    expect(m_seq.vertices == m_par.vertices && m_seq.triangles == m_par.triangles,
           "gwn reconstruct t=1 == t=4 bit-identical");

    const ddg::SurfaceTopology topo = ddg::build_topology(m_seq);
    expect(topo.is_closed && topo.is_edge_manifold, "gwn reconstruct closed manifold (MF=1)");
    expect(topo.euler_characteristic == 2 && topo.genus == 0, "gwn sphere chi=2 genus=0");
    expect(signed_volume(m_seq) > 3.5, "gwn sphere outward positive volume (~4.19)");

    double avg_r = 0.0;
    for (const auto& v : m_seq.vertices) avg_r += ddg::v_norm(v);
    avg_r /= static_cast<double>(m_seq.vertices.size());
    expect(std::abs(avg_r - 1.0) < 0.05, "gwn sphere radius matches 1.0 (<5%)");

    std::printf("  [GWN Reconstruct] verts=%zu tris=%zu chi=%lld avg_r=%.4f vol=%.3f\n",
                m_seq.num_vertices(), m_seq.num_triangles(),
                static_cast<long long>(topo.euler_characteristic), avg_r, signed_volume(m_seq));
}

void test_alpha_shape_exact() {
    // 4x4x4 共球立方格子点群（退化入力）に対する厳密 3D Alpha Shape
    std::vector<geom::Vec3d> pts;
    for (int z = 0; z < 4; ++z) {
        for (int y = 0; y < 4; ++y) {
            for (int x = 0; x < 4; ++x) {
                pts.push_back(
                    {static_cast<double>(x), static_cast<double>(y), static_cast<double>(z)});
            }
        }
    }
    // 単位立方体セル対角線半径 = sqrt(3)/2 ≈ 0.866 → alpha = 1.0 で全セルが保持され 3x3x3
    // 立方体になる
    const reconstruct::AlphaShapeResult res = reconstruct::reconstruct_alpha_shape(pts, 1.0);
    expect(res.kept_alpha_tets == res.total_delaunay_tets && res.kept_alpha_tets > 0,
           "alpha=1.0 keeps all unit-cube tets");
    const ddg::SurfaceTopology topo = ddg::build_topology(res.surface);
    expect(topo.is_closed && topo.is_edge_manifold && topo.euler_characteristic == 2,
           "alpha shape closed manifold chi=2");
    expect(std::abs(signed_volume(res.surface) - 27.0) < 1e-4, "alpha shape exact volume == 27.0");

    // alpha を極小にすると四面体 0 個で安全終了
    const reconstruct::AlphaShapeResult empty_res = reconstruct::reconstruct_alpha_shape(pts, 0.1);
    expect(empty_res.kept_alpha_tets == 0 && empty_res.surface.empty(),
           "tiny alpha cleanly produces empty shape");
}

void test_self_intersection_resolution_and_hole_fill() {
    // 1. 2 つの重なり合う箱を 1 メッシュに結合（自己交差あり）→ Layer 1 厳密自己和で水密外皮化
    const ddg::SurfaceMesh b1 = make_box({0.0, 0.0, 0.0}, {2.0, 2.0, 2.0});
    const ddg::SurfaceMesh b2 = make_box({1.0, 0.0, 0.0}, {3.0, 2.0, 2.0});
    ddg::SurfaceMesh combined = b1;
    const auto off = static_cast<std::uint32_t>(combined.vertices.size());
    combined.vertices.insert(combined.vertices.end(), b2.vertices.begin(), b2.vertices.end());
    for (const auto& t : b2.triangles) {
        combined.triangles.push_back({t[0] + off, t[1] + off, t[2] + off});
    }
    const repair::ExactRepairResult rep = repair::resolve_self_intersections_exact(combined);
    expect(rep.watertight_manifold, "self-intersection resolution yields MF=1");
    expect(rep.topology.chi == 2, "resolved union chi=2");
    expect(std::abs(signed_volume(rep.surface) - 12.0) < 1e-4,
           "resolved overlapping boxes exact volume == 12.0");

    // 2. 細分球から 1 頂点の 1-ring 全体を削除（穴あり χ=1）→ Liepa DP + Biharmonic
    // で水密閉曲面へ修復
    const ddg::SurfaceMesh sph = make_icosphere(1.0, 2);
    ddg::SurfaceMesh holed;
    holed.vertices = sph.vertices;
    for (const auto& t : sph.triangles) {
        if (t[0] != 0 && t[1] != 0 && t[2] != 0) holed.triangles.push_back(t);
    }
    const ddg::SurfaceTopology t_before = ddg::build_topology(holed);
    expect(!t_before.is_closed && t_before.boundary_loops.size() == 1, "holed sphere has 1 hole");

    repair::HoleFillOptions hf_opts;
    hf_opts.subdivide_patch = true;
    hf_opts.fair_biharmonic = true;
    const repair::HoleFillResult hf = repair::fill_holes_biharmonic(holed, hf_opts);
    expect(hf.holes_detected == 1 && hf.holes_filled == 1, "1 hole detected & filled");
    const ddg::SurfaceTopology t_after = ddg::build_topology(hf.surface);
    expect(t_after.is_closed && t_after.is_edge_manifold, "hole-filled sphere is MF=1 closed");
    expect(t_after.euler_characteristic == 2 && t_after.genus == 0,
           "hole-filled sphere restores chi=2 genus=0");

    // 3. 15% 欠損した開曲面球を MeshGwn で水密ソリッド化
    ddg::SurfaceMesh damaged;
    damaged.vertices = sph.vertices;
    for (const auto& t : sph.triangles) {
        const double cz =
            (sph.vertices[t[0]].z + sph.vertices[t[1]].z + sph.vertices[t[2]].z) / 3.0;
        if (cz < 0.72) damaged.triangles.push_back(t);
    }
    reconstruct::GwnReconstructOptions sopts;
    sopts.resolution = 20;
    const ddg::SurfaceMesh solid = repair::solidify_open_mesh_gwn(damaged, sopts);
    const ddg::SurfaceTopology t_sol = ddg::build_topology(solid);
    expect(t_sol.is_closed && t_sol.is_edge_manifold && t_sol.euler_characteristic == 2,
           "solidified 15%-missing sphere is closed MF=1 chi=2");
    expect(signed_volume(solid) > 3.2, "solidified sphere positive volume");
}

void test_feature_preserving_remesh_and_certified_qem() {
    // 1. 鋭角立方体に対する特徴稜線保持リメッシング
    const ddg::SurfaceMesh cube = make_box({-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0});
    remesh::RemeshOptions ropts;
    ropts.target_edge_length = 0.55;
    ropts.iterations = 4;
    ropts.feature_angle_deg = 35.0;
    remesh::RemeshStats rstats{};
    const ddg::SurfaceMesh rm = remesh::isotropic_remesh(cube, ropts, &rstats);
    const ddg::SurfaceTopology t_rm = ddg::build_topology(rm);
    expect(t_rm.is_closed && t_rm.is_edge_manifold && t_rm.euler_characteristic == 2,
           "remeshed cube remains closed MF=1 chi=2");
    expect(rm.num_triangles() > cube.num_triangles(), "remeshed cube subdivided long edges");
    // バウンディングボックスと体積が鋭角のまま保存される
    expect(std::abs(signed_volume(rm) - 8.0) < 1e-6, "remeshed cube preserves exact volume 8.0");

    // 2. 細分球 (1280 面 → 200 面) の非自己交差・多様体保証 QEM 簡略化
    const ddg::SurfaceMesh sph = make_icosphere(1.0, 3);
    remesh::QemOptions qopts;
    qopts.target_triangles = 200;
    qopts.prevent_self_intersection = true;
    const remesh::QemResult q_sph = remesh::simplify_qem_certified(sph, qopts);
    const ddg::SurfaceTopology t_qs = ddg::build_topology(q_sph.surface);
    expect(q_sph.final_triangles <= 204 && q_sph.final_triangles >= 150,
           "qem sphere reached target ~200 tris");
    expect(t_qs.is_closed && t_qs.is_edge_manifold && t_qs.euler_characteristic == 2,
           "qem sphere preserves MF=1 chi=2");
    expect(std::abs(signed_volume(q_sph.surface) - signed_volume(sph)) / signed_volume(sph) < 0.03,
           "qem sphere volume preserved (<3%)");

    // Layer 1 厳密自己交差検査 (mesh::is_self_intersecting) でゼロ自己交差を独立検証！
    const geom::GridTransform xf = geom::GridTransform::from_points(q_sph.surface.vertices, 0.85);
    const mesh::TriMesh q_int =
        geom::quantize_mesh(q_sph.surface.vertices, q_sph.surface.triangles, xf).mesh;
    expect(!mesh::is_self_intersecting(q_int), "qem sphere verified strictly NSI-free by Layer 1!");

    // 3. トーラス (1440 面 → 300 面): 種数 1 (χ=0) の厳密保存
    const ddg::SurfaceMesh tor = make_torus(1.2, 0.4, 36, 20);
    qopts.target_triangles = 300;
    const remesh::QemResult q_tor = remesh::simplify_qem_certified(tor, qopts);
    const ddg::SurfaceTopology t_qt = ddg::build_topology(q_tor.surface);
    expect(q_tor.final_triangles <= 304 && q_tor.final_triangles >= 250,
           "qem torus reached target ~300 tris");
    expect(t_qt.is_closed && t_qt.is_edge_manifold && t_qt.euler_characteristic == 0 &&
               t_qt.genus == 1,
           "qem torus preserves MF=1 chi=0 genus=1");

    const geom::GridTransform xf_t = geom::GridTransform::from_points(q_tor.surface.vertices, 0.85);
    const mesh::TriMesh q_tor_int =
        geom::quantize_mesh(q_tor.surface.vertices, q_tor.surface.triangles, xf_t).mesh;
    expect(!mesh::is_self_intersecting(q_tor_int),
           "qem torus verified strictly NSI-free by Layer 1!");

    std::printf(
        "  [Remesh] cube 12->%zu tris (vol=%.6f) | [QEM] sph %zu->%zu (rej_si=%zu), "
        "tor %zu->%zu (genus=%lld, rej_si=%zu)\n",
        rm.num_triangles(), signed_volume(rm), q_sph.initial_triangles, q_sph.final_triangles,
        q_sph.rejected_self_intersect, q_tor.initial_triangles, q_tor.final_triangles,
        static_cast<long long>(t_qt.genus), q_tor.rejected_self_intersect);
}

}  // namespace

int main() {
    test_normal_estimation_and_gwn_reconstruct();
    test_alpha_shape_exact();
    test_self_intersection_resolution_and_hole_fill();
    test_feature_preserving_remesh_and_certified_qem();
    std::printf("test_phase10: %d checks, %d fails\n", g_checks, g_fails);
    return g_fails == 0 ? 0 : 1;
}
