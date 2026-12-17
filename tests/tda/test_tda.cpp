// Krisite — Phase 11 計算位相幾何（TDA / ホモロジー / パーシステントホモロジー）単体テスト
//
// 検証項目:
//   1. Z_2 / Z_3 / Z_5 単体ホモロジー: 球 S^2・トーラス T^2・実射影平面 RP^2 (2-ねじれ検出)・充填球
//   B^3
//   2. Tree-Cotree 分解による厳密 2g 本の独立ハンドル/トンネル基底ループ抽出
//   3. Vietoris-Rips パーシステントホモロジー（円 S^1 厳密死亡半径 sqrt(3)/2・正八面体 S^2 H_2
//   空洞）
//   4. 厳密 3D Alpha Complex パーシステントホモロジー（球 S^2 H_2・トーラス T^2
//   2×H_1+H_2・共球立方格子）
//   5. Sublevel-set パーシステンス（縦置きトーラスの高さ関数 Morse 臨界値）
//   6. 厳密 Bottleneck 距離 (W_inf) ＆ Wasserstein 距離 (W_2) ＋ 安定性定理 (d_B <= delta)
//   7. 位相保証付きノイズ修復（浮遊デブリ 2 成分＋ピンホール穴 1 個の自動修復 → 種数 1
//   トーラス復元）
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <random>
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

ddg::SurfaceMesh make_octahedron(double radius = 1.0) {
    ddg::SurfaceMesh m;
    m.vertices = {{radius, 0, 0},  {-radius, 0, 0}, {0, radius, 0},
                  {0, -radius, 0}, {0, 0, radius},  {0, 0, -radius}};
    m.triangles = {{0, 2, 4}, {2, 1, 4}, {1, 3, 4}, {3, 0, 4},
                   {2, 0, 5}, {1, 2, 5}, {3, 1, 5}, {0, 3, 5}};
    return m;
}

ddg::SurfaceMesh make_torus(double major_r, double minor_r, int nu, int nv,
                            bool stand_vertical = false) {
    ddg::SurfaceMesh m;
    for (int i = 0; i < nu; ++i) {
        const double u = 2.0 * ddg::kPi * static_cast<double>(i) / static_cast<double>(nu);
        for (int j = 0; j < nv; ++j) {
            const double v = 2.0 * ddg::kPi * static_cast<double>(j) / static_cast<double>(nv);
            const double rr = major_r + minor_r * std::cos(v);
            const double x = rr * std::cos(u);
            const double y = rr * std::sin(u);
            const double z = minor_r * std::sin(v);
            if (stand_vertical) {
                m.vertices.push_back({x, z, y});  // Z 軸方向に立つトーラス
            } else {
                m.vertices.push_back({x, y, z});
            }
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

void test_simplicial_homology_and_rp2_torsion() {
    // 1. 球 S^2 (正八面体)
    const ddg::SurfaceMesh sph = make_octahedron(1.0);
    const tda::SurfaceHomologyReport rs = tda::analyze_surface_topology(sph);
    expect(rs.is_closed && rs.is_edge_manifold && rs.is_orientable, "sphere orientable manifold");
    expect(rs.genus == 0 && rs.euler_characteristic == 2, "sphere genus=0 chi=2");
    expect(rs.z2.betti[0] == 1 && rs.z2.betti[1] == 0 && rs.z2.betti[2] == 1,
           "sphere Z2 betti=(1,0,1)");
    expect(rs.z3.betti[0] == 1 && rs.z3.betti[1] == 0 && rs.z3.betti[2] == 1,
           "sphere Z3 betti=(1,0,1)");
    expect(rs.generator_loops.empty(), "sphere has 0 H1 generator loops");

    // 2. トーラス T^2 -> beta=(1,2,1), genus=1, Tree-Cotree 独立ループ厳密に 2 本
    const ddg::SurfaceMesh tor = make_torus(1.5, 0.5, 24, 14);
    const tda::SurfaceHomologyReport rt = tda::analyze_surface_topology(tor);
    expect(rt.is_closed && rt.is_edge_manifold && rt.is_orientable, "torus orientable manifold");
    expect(rt.genus == 1 && rt.euler_characteristic == 0, "torus genus=1 chi=0");
    expect(rt.z2.betti[0] == 1 && rt.z2.betti[1] == 2 && rt.z2.betti[2] == 1,
           "torus Z2 betti=(1,2,1)");
    expect(rt.z3.betti[0] == 1 && rt.z3.betti[1] == 2 && rt.z3.betti[2] == 1,
           "torus Z3 betti=(1,2,1)");
    expect(rt.generator_loops.size() == 2, "torus tree-cotree extracts exactly 2=2g loops");
    for (const auto& lp : rt.generator_loops) {
        expect(lp.size() >= 3, "generator loop has >= 3 vertices");
    }

    // 3. 実射影平面 RP^2（6 頂点・15 辺・10 三角形の最小単体分割: 2-ねじれの標準テスト！）
    ddg::SurfaceMesh rp2;
    rp2.vertices.assign(6, {0, 0, 0});
    rp2.triangles = {
        {0, 1, 2}, {0, 2, 3}, {0, 3, 4}, {0, 4, 5}, {0, 5, 1},
        {1, 2, 4}, {2, 3, 5}, {3, 4, 1}, {4, 5, 2}, {5, 1, 3},
    };
    const tda::SurfaceHomologyReport rr = tda::analyze_surface_topology(rp2);
    expect(rr.is_closed && rr.is_edge_manifold && !rr.is_orientable,
           "RP2 is closed non-orientable manifold");
    expect(rr.euler_characteristic == 1, "RP2 chi=1");
    expect(rr.z2.betti[0] == 1 && rr.z2.betti[1] == 1 && rr.z2.betti[2] == 1,
           "RP2 Z2 betti=(1,1,1)");
    expect(rr.z3.betti[0] == 1 && rr.z3.betti[1] == 0 && rr.z3.betti[2] == 0,
           "RP2 Z3 betti=(1,0,0) detects 2-torsion!");
    const tda::HomologyResult rp2_z5 =
        tda::compute_homology_zp(tda::SimplicialComplex::from_surface(rp2), 5);
    expect(rp2_z5.betti[0] == 1 && rp2_z5.betti[1] == 0 && rp2_z5.betti[2] == 0,
           "RP2 Z5 betti=(1,0,0)");
    expect(rp2_z5.euler_f == rp2_z5.euler_betti, "Euler-Poincare holds for Z5");

    // 4. 充填四面体 (3-単体) -> beta=(1,0,0,0)
    tda::SimplicialComplex tet;
    tet.add_tetrahedron(0, 1, 2, 3);
    const tda::HomologyResult h_tet = tda::compute_homology_z2(tet);
    expect(h_tet.betti[0] == 1 && h_tet.betti[1] == 0 && h_tet.betti[2] == 0 && h_tet.betti[3] == 0,
           "filled tetrahedron contractible beta=(1,0,0,0)");
}

void test_vietoris_rips_and_stability() {
    // 1. 単位円上の正 16 角形: H_1 厳密理論 birth = sin(pi/16), death = sqrt(3)/2
    const int n = 16;
    std::vector<geom::Vec3d> circle;
    for (int i = 0; i < n; ++i) {
        const double th = 2.0 * ddg::kPi * static_cast<double>(i) / static_cast<double>(n);
        circle.push_back({std::cos(th), std::sin(th), 0.0});
    }
    const tda::PersistenceDiagram d_c = tda::vietoris_rips_persistence(circle, 1.05, 2);
    expect(d_c.essential_count(0) == 1, "circle VR has 1 essential H0");
    const auto h1 = d_c.by_dim(1, 0.1);
    expect(h1.size() == 1, "circle VR has exactly 1 prominent H1 loop");
    const double expect_b = std::sin(ddg::kPi / static_cast<double>(n));
    // 正 16 角形で原点を囲む最小三角形は弧長 (5,5,6) → 最長辺の半長 = sin(6*pi/16) = sin(3*pi/8) ≈
    // 0.92388
    const double expect_d = std::sin(6.0 * ddg::kPi / static_cast<double>(n));
    expect(std::abs(h1[0].birth - expect_b) < 1e-6, "circle VR H1 exact birth sin(pi/16)");
    expect(std::abs(h1[0].death - expect_d) < 1e-6, "circle VR H1 exact death sin(3*pi/8)");

    // 2. 正八面体 6 頂点 -> VR H_2 空洞 [sqrt(2)/2, 1.0]
    const std::vector<geom::Vec3d> oct_pts = {{1, 0, 0},  {-1, 0, 0}, {0, 1, 0},
                                              {0, -1, 0}, {0, 0, 1},  {0, 0, -1}};
    const tda::PersistenceDiagram d_oct = tda::vietoris_rips_persistence(oct_pts, 1.05, 3);
    const auto h2_oct = d_oct.by_dim(2, 0.05);
    expect(h2_oct.size() == 1, "octahedron VR detects 1 H2 void");
    expect(std::abs(h2_oct[0].birth - std::sqrt(2.0) * 0.5) < 1e-6 &&
               std::abs(h2_oct[0].death - 1.0) < 1e-6,
           "octahedron VR H2 exact [sqrt(2)/2, 1.0]");

    // 3. 安定性定理テスト: 頂点を最大 delta=0.03 摂動 -> Bottleneck 距離 <= delta
    std::mt19937_64 rng(20261218ULL);
    std::uniform_real_distribution<double> u(-0.02, 0.02);
    std::vector<geom::Vec3d> perturbed = circle;
    for (auto& p : perturbed) {
        p.x += u(rng);
        p.y += u(rng);
    }
    const tda::PersistenceDiagram d_p = tda::vietoris_rips_persistence(perturbed, 1.05, 2);
    const double db_self = tda::bottleneck_distance(d_c, d_c, 1);
    const double dw_self = tda::wasserstein_distance(d_c, d_c, 1, 2.0);
    const double db_pert = tda::bottleneck_distance(d_c, d_p, 1);
    const double dw_pert = tda::wasserstein_distance(d_c, d_p, 1, 2.0);
    expect(db_self == 0.0 && dw_self == 0.0, "zero distance for identical diagrams");
    expect(db_pert <= 0.035 && db_pert > 0.0, "stability theorem: d_B(circle, perturbed) <= delta");
    expect(dw_pert >= db_pert - 1e-12, "Wasserstein >= Bottleneck");

    std::printf("  [VR Circle] H1=[%.4f, %.4f], d_B(pert)=%.4f, W_2(pert)=%.4f\n", h1[0].birth,
                h1[0].death, db_pert, dw_pert);
}

void test_alpha_complex_3d_and_sublevel_set() {
    // 1. 単位球 Fibonacci 120 点の厳密 3D Alpha Complex -> H_2 空洞が半径 ~1.0 で消滅
    std::vector<geom::Vec3d> sph_pts;
    const int ns = 120;
    const double golden = ddg::kPi * (3.0 - std::sqrt(5.0));
    for (int i = 0; i < ns; ++i) {
        const double y = 1.0 - 2.0 * (static_cast<double>(i) + 0.5) / static_cast<double>(ns);
        const double r = std::sqrt(std::max(0.0, 1.0 - y * y));
        const double th = golden * static_cast<double>(i);
        sph_pts.push_back({std::cos(th) * r, y, std::sin(th) * r});
    }
    const tda::PersistenceDiagram d_sph = tda::alpha_complex_3d_persistence(sph_pts);
    expect(d_sph.essential_count(0) == 1 && d_sph.essential_count(1) == 0 &&
               d_sph.essential_count(2) == 0,
           "Alpha 3D sphere essential=(1,0,0)");
    const auto h2_sph = d_sph.by_dim(2, 0.5);
    expect(h2_sph.size() == 1, "Alpha 3D sphere has 1 dominant H2 void");
    expect(std::abs(h2_sph[0].death - 1.0) < 0.05, "Alpha 3D sphere H2 dies at R=1.0");

    // 2. トーラス点群 (R=1.5, r=0.5, 240 点) の厳密 3D Alpha Complex -> 2×H_1 + 1×H_2
    std::vector<geom::Vec3d> tor_pts;
    for (int i = 0; i < 24; ++i) {
        const double u = 2.0 * ddg::kPi * static_cast<double>(i) / 24.0;
        for (int j = 0; j < 10; ++j) {
            const double v = 2.0 * ddg::kPi * static_cast<double>(j) / 10.0;
            const double rr = 1.5 + 0.5 * std::cos(v);
            tor_pts.push_back({rr * std::cos(u), rr * std::sin(u), 0.5 * std::sin(v)});
        }
    }
    const tda::PersistenceDiagram d_tor = tda::alpha_complex_3d_persistence(tor_pts);
    const auto h1_tor = d_tor.by_dim(1, 0.2);
    const auto h2_tor = d_tor.by_dim(2, 0.15);
    expect(h1_tor.size() == 2, "Alpha 3D torus detects 2 dominant H1 loops");
    expect(h2_tor.size() == 1, "Alpha 3D torus detects 1 dominant H2 cavity");

    // 3. 100% 共球 4x4x4 立方格子に対する厳密 3D Alpha Complex（退化耐性）
    std::vector<geom::Vec3d> grid_pts;
    for (int z = 0; z < 4; ++z)
        for (int y = 0; y < 4; ++y)
            for (int x = 0; x < 4; ++x)
                grid_pts.push_back(
                    {static_cast<double>(x), static_cast<double>(y), static_cast<double>(z)});
    const tda::PersistenceDiagram d_grid = tda::alpha_complex_3d_persistence(grid_pts);
    expect(d_grid.essential_count(0) == 1 && d_grid.essential_count(1) == 0 &&
               d_grid.essential_count(2) == 0,
           "Alpha 3D 4x4x4 cospherical grid contractible");

    // 4. 縦置きトーラスの高さ関数 Sublevel-set Persistence（Morse 臨界値 -2.5, -1.5, +1.5, +2.5）
    const ddg::SurfaceMesh vtor = make_torus(2.0, 0.5, 32, 16, true);
    std::vector<double> zvals(vtor.num_vertices());
    for (std::size_t i = 0; i < vtor.num_vertices(); ++i) zvals[i] = vtor.vertices[i].z;
    const tda::PersistenceDiagram d_sub = tda::sublevel_set_persistence(vtor, zvals);
    expect(d_sub.essential_count(0) == 1 && d_sub.essential_count(1) == 2 &&
               d_sub.essential_count(2) == 1,
           "Sublevel-set vertical torus essential=(1,2,1)");

    std::printf(
        "  [Alpha3D] sph H2=[%.3f, %.3f] | tor H1_1=[%.3f, %.3f], H1_2=[%.3f, %.3f], "
        "H2=[%.3f, %.3f]\n",
        h2_sph[0].birth, h2_sph[0].death, h1_tor[0].birth, h1_tor[0].death, h1_tor[1].birth,
        h1_tor[1].death, h2_tor[0].birth, h2_tor[0].death);
}

void test_topological_noise_pruning() {
    // 健全なトーラスに (a) 1 頂点の 1-ring 削除による小穴、(b) 微小浮遊四面体デブリ 2 個を混入
    const ddg::SurfaceMesh clean_tor = make_torus(1.5, 0.5, 24, 14);
    ddg::SurfaceMesh noisy;
    noisy.vertices = clean_tor.vertices;
    for (const auto& t : clean_tor.triangles) {
        if (t[0] != 0 && t[1] != 0 && t[2] != 0) noisy.triangles.push_back(t);
    }
    auto add_debris_tet = [&](geom::Vec3d o) {
        const auto b = static_cast<std::uint32_t>(noisy.vertices.size());
        noisy.vertices.push_back(o);
        noisy.vertices.push_back({o.x + 0.05, o.y, o.z});
        noisy.vertices.push_back({o.x, o.y + 0.05, o.z});
        noisy.vertices.push_back({o.x, o.y, o.z + 0.05});
        noisy.triangles.push_back({b, b + 2, b + 1});
        noisy.triangles.push_back({b, b + 1, b + 3});
        noisy.triangles.push_back({b + 1, b + 2, b + 3});
        noisy.triangles.push_back({b + 2, b, b + 3});
    };
    add_debris_tet({5.0, 0.0, 0.0});
    add_debris_tet({-5.0, 0.0, 0.0});

    const tda::TopologicalCleanResult cr = tda::prune_topological_noise(noisy);
    expect(cr.removed_components == 2, "removed 2 tiny floating debris components");
    expect(cr.filled_small_holes == 1, "filled 1 small pinhole on torus");
    expect(cr.after_homology.is_closed && cr.after_homology.is_edge_manifold &&
               cr.after_homology.genus == 1 && cr.after_homology.z2.betti[0] == 1 &&
               cr.after_homology.z2.betti[1] == 2 && cr.after_homology.z2.betti[2] == 1,
           "restored exact closed genus-1 torus homology (1,2,1)");
}

}  // namespace

int main() {
    test_simplicial_homology_and_rp2_torsion();
    test_vietoris_rips_and_stability();
    test_alpha_complex_3d_and_sublevel_set();
    test_topological_noise_pruning();
    std::printf("test_tda: %d checks, %d fails\n", g_checks, g_fails);
    return g_fails == 0 ? 0 : 1;
}
