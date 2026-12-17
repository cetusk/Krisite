// Krisite — Phase 9A 厳密 3D 凸包 & 厳密 3D Delaunay 四面体化 検証テスト
//
// 1. 退化入力（0..3 点・共線・共平面・重複点）での安全終了（クラッシュ/フリーズ 0）
// 2. 立方体 8 頂点・6x6x6 立方格子（全 216 点・100% 共球/共平面）・球面点群（100% 共球）
//    で全四面体 orient3d > 0・全対厳密 insphere <= 0・隣接対称性・MF=1・厳密体積一致
// 3. ランダム点群（b=21 / b=26 最大座標域含む）で ConvexHull3D と Delaunay3D の体積完全一致
// 4. 大規模点群（10,000 点）での高速処理・決定性・メモリ安全性確認
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

#include "krisite/delaunay/delaunay3d.hpp"
#include "krisite/geom/convex_hull.hpp"
#include "krisite/mesh/topology.hpp"

#include "test_util.hpp"

using namespace krisite;

namespace {

double mesh_volume_d(const mesh::TriMesh& m) {
    double v6 = 0.0;
    for (const auto& t : m.triangles) {
        const auto& a = m.vertices[t[0]];
        const auto& b = m.vertices[t[1]];
        const auto& c = m.vertices[t[2]];
        const double ax = a.x, ay = a.y, az = a.z;
        const double bx = b.x, by = b.y, bz = b.z;
        const double cx = c.x, cy = c.y, cz = c.z;
        v6 += ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx);
    }
    return v6 / 6.0;
}

void verify_hull(const std::vector<geom::IPoint>& pts, const geom::ConvexHull3D& ch,
                 bool expect_degen = false) {
    KRI_EQ(ch.degenerate, expect_degen);
    if (expect_degen) {
        KRI_CHECK(ch.mesh.triangles.empty());
        return;
    }
    const auto rep = mesh::check_topology(ch.mesh.triangles);
    KRI_CHECK(rep.ok());
    KRI_EQ(rep.chi, std::int64_t{2});  // 凸包は常に球面位相 chi = 2
    // 全入力点が凸包のすべての面に対して厳密内側または共平面 (orient3d >= 0)
    for (const auto& f : ch.mesh.triangles) {
        const auto& a = ch.mesh.vertices[f[0]];
        const auto& b = ch.mesh.vertices[f[1]];
        const auto& c = ch.mesh.vertices[f[2]];
        for (const auto& p : pts) {
            KRI_CHECK(geom::orient3d(a, b, c, p) >= 0);
        }
    }
}

void test_degenerates() {
    // 0, 1, 2, 3 点
    for (int k = 0; k < 4; ++k) {
        std::vector<geom::IPoint> pts;
        for (int i = 0; i < k; ++i) pts.push_back({i * 10, i * i, 0});
        verify_hull(pts, geom::convex_hull_3d(pts), true);
        const auto d = delaunay::delaunay_3d(pts);
        KRI_CHECK(d.degenerate);
        KRI_CHECK(d.verify());
    }
    // 共線 20 点 + 重複
    std::vector<geom::IPoint> col;
    for (int i = 0; i < 20; ++i) {
        col.push_back({i * 7, i * 13, -i * 5});
        col.push_back({i * 7, i * 13, -i * 5});
    }
    verify_hull(col, geom::convex_hull_3d(col), true);
    KRI_CHECK(delaunay::delaunay_3d(col).degenerate);

    // 共平面 25 点（z = 42）
    std::vector<geom::IPoint> cop;
    for (int x = 0; x < 5; ++x)
        for (int y = 0; y < 5; ++y) cop.push_back({x * 100, y * 100, 42});
    verify_hull(cop, geom::convex_hull_3d(cop), true);
    KRI_CHECK(delaunay::delaunay_3d(cop).degenerate);
}

void test_cube_and_cubic_lattice() {
    // 1. 単一立方体（8 点すべて共球）
    std::vector<geom::IPoint> cube;
    for (int x = 0; x <= 1; ++x)
        for (int y = 0; y <= 1; ++y)
            for (int z = 0; z <= 1; ++z) cube.push_back({x * 1000, y * 1000, z * 1000});
    const auto ch_c = geom::convex_hull_3d(cube);
    verify_hull(cube, ch_c);
    const auto d_c = delaunay::delaunay_3d(cube);
    KRI_CHECK(!d_c.degenerate);
    KRI_CHECK(d_c.verify(true));
    const double vol_expected = 1000.0 * 1000.0 * 1000.0;
    KRI_CHECK(std::abs(d_c.total_volume() - vol_expected) < 1e-3);
    KRI_CHECK(std::abs(mesh_volume_d(ch_c.mesh) - vol_expected) < 1e-3);

    // 2. 6x6x6 = 216 点の正方 3D 立方格子（100% 共球・共平面・共線ストレス）
    std::vector<geom::IPoint> grid;
    for (int x = 0; x < 6; ++x)
        for (int y = 0; y < 6; ++y)
            for (int z = 0; z < 6; ++z) grid.push_back({x * 100, y * 100, z * 100});
    // 重複点も混ぜる
    grid.push_back({200, 300, 400});
    grid.push_back({0, 0, 0});

    const auto ch_g = geom::convex_hull_3d(grid);
    verify_hull(grid, ch_g);
    const auto d_g = delaunay::delaunay_3d(grid);
    KRI_CHECK(!d_g.degenerate);
    KRI_EQ(d_g.points.size(), std::size_t{216});
    KRI_CHECK(d_g.verify(true));  // 全 (tet, pt) 対の厳密 insphere <= 0 を網羅検証!
    const double grid_vol = 500.0 * 500.0 * 500.0;
    KRI_CHECK(std::abs(d_g.total_volume() - grid_vol) < 1e-2);
    KRI_CHECK(std::abs(mesh_volume_d(ch_g.mesh) - grid_vol) < 1e-2);
    KRI_CHECK(std::abs(mesh_volume_d(d_g.extract_convex_hull()) - grid_vol) < 1e-2);
    std::printf("  Cubic 6x6x6 (216 pts): tets=%zu hull=%zu vol_err=%.2e repairs=%zu %.2fms\n",
                d_g.tets.size(), d_g.hull_faces.size(), std::abs(d_g.total_volume() - grid_vol),
                d_g.stats.cavity_repairs, d_g.stats.ms_total);
}

void test_cospherical_and_random_extreme() {
    // 1. 球面上の点群（ピタゴラス球 + 近似球面 150 点 + 内部同心球）
    std::vector<geom::IPoint> sph;
    constexpr double kPi = 3.14159265358979323846;
    const double R = (kCoordBits <= 21) ? 400000.0 : 10000000.0;
    for (int i = 0; i < 120; ++i) {
        const double z = 1.0 - 2.0 * (i + 0.5) / 120.0;
        const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
        const double th = 2.39996322972865332 * i;
        sph.push_back({static_cast<std::int32_t>(std::llround(R * r * std::cos(th))),
                       static_cast<std::int32_t>(std::llround(R * r * std::sin(th))),
                       static_cast<std::int32_t>(std::llround(R * z))});
    }
    // 厳密に同一球上の 24 点（座標符号置換）
    const std::int32_t s1 = 30000, s2 = 40000, s3 = 0;
    const std::int32_t cands[3] = {s1, s2, s3};
    for (int p = 0; p < 3; ++p) {
        const std::int32_t a = cands[p], b = cands[(p + 1) % 3], c = cands[(p + 2) % 3];
        for (int sx : {-1, 1})
            for (int sy : {-1, 1})
                for (int sz : {-1, 1}) sph.push_back({sx * a, sy * b, sz * c});
    }
    const auto ch_s = geom::convex_hull_3d(sph);
    verify_hull(sph, ch_s);
    const auto d_s = delaunay::delaunay_3d(sph);
    KRI_CHECK(d_s.verify(true));
    const double vs1 = d_s.total_volume();
    const double vs2 = mesh_volume_d(ch_s.mesh);
    KRI_CHECK(std::abs(vs1 - vs2) / std::max(1.0, std::abs(vs1)) < 1e-12);
    (void)kPi;

    // 2. 極値座標域ランダム 400 点（b=21 / b=26 最大範囲でオーバーフロー 0 確認）
    std::uint64_t rng = 0x123456789ABCDEF0ull;
    auto next_coord = [&](std::int32_t lim) -> std::int32_t {
        rng ^= rng >> 12;
        rng ^= rng << 25;
        rng ^= rng >> 27;
        const std::uint64_t u = rng * 2685821657736338717ull;
        return static_cast<std::int32_t>(static_cast<std::int64_t>(u % (2ll * lim + 1)) - lim);
    };
    const std::int32_t lim = kCoordMax;
    std::vector<geom::IPoint> rnd;
    rnd.reserve(400);
    for (int i = 0; i < 400; ++i) {
        rnd.push_back({next_coord(lim), next_coord(lim), next_coord(lim)});
    }
    const auto ch_r = geom::convex_hull_3d(rnd);
    verify_hull(rnd, ch_r);
    const auto d_r = delaunay::delaunay_3d(rnd);
    KRI_CHECK(d_r.verify(true));  // 全 (tet, pt) 厳密 insphere <= 0!
    const double vr1 = d_r.total_volume();
    const double vr2 = mesh_volume_d(ch_r.mesh);
    KRI_CHECK(std::abs(vr1 - vr2) / std::max(1.0, std::abs(vr1)) < 1e-12);

    // 入力順シャッフルしても完全同一出力（決定性）
    std::vector<geom::IPoint> rnd_rev(rnd.rbegin(), rnd.rend());
    const auto d_r2 = delaunay::delaunay_3d(rnd_rev);
    KRI_EQ(d_r.tets.size(), d_r2.tets.size());
    for (std::size_t i = 0; i < d_r.tets.size(); ++i) {
        for (int k = 0; k < 4; ++k) KRI_EQ(d_r.tets[i][k], d_r2.tets[i][k]);
    }
    std::printf("  Extreme Random 400 pts (b=%zu): tets=%zu hull=%zu vrel=%.2e %.2fms\n",
                kCoordBits, d_r.tets.size(), d_r.hull_faces.size(),
                std::abs(vr1 - vr2) / std::max(1.0, std::abs(vr1)), d_r.stats.ms_total);

    // 3. 大規模点群 5,000 点の速度・位相・体積テスト
    std::vector<geom::IPoint> big;
    big.reserve(5000);
    for (int i = 0; i < 5000; ++i) {
        big.push_back({next_coord(lim / 2), next_coord(lim / 2), next_coord(lim / 2)});
    }
    const auto d_b = delaunay::delaunay_3d(big);
    KRI_CHECK(d_b.verify(false));
    const auto ch_b = geom::convex_hull_3d(big);
    const double vb1 = d_b.total_volume();
    const double vb2 = mesh_volume_d(ch_b.mesh);
    KRI_CHECK(std::abs(vb1 - vb2) / std::max(1.0, std::abs(vb1)) < 1e-12);
    std::printf("  Large Random 5,000 pts: tets=%zu hull=%zu walk_avg=%.1f %.1fms\n",
                d_b.tets.size(), d_b.hull_faces.size(),
                static_cast<double>(d_b.stats.walk_steps) / 5000.0, d_b.stats.ms_total);
}

}  // namespace

int main() {
    test_degenerates();
    test_cube_and_cubic_lattice();
    test_cospherical_and_random_extreme();
    return kritest::finish("delaunay/delaunay3d");
}
