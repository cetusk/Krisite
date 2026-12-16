// Krisite — Phase 8 実数値一般化巻き数（GWN: MeshGwn / PointCloudGwn）の単体テスト
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

#include "krisite/csg/query.hpp"
#include "krisite/gwn/mesh_gwn.hpp"
#include "krisite/gwn/point_cloud_gwn.hpp"

#include "test_util.hpp"

using namespace krisite;
using namespace krisite::geom;
using namespace krisite::mesh;
using namespace krisite::gwn;

namespace {

constexpr double kPi = 3.14159265358979323846;

std::pair<std::vector<Vec3d>, std::vector<Tri>> make_uv_sphere(int nlat, int nlon, double R) {
    std::vector<Vec3d> v;
    std::vector<Tri> t;
    v.push_back({0.0, 0.0, R});   // north pole = 0
    v.push_back({0.0, 0.0, -R});  // south pole = 1
    for (int i = 1; i < nlat; ++i) {
        const double phi = kPi * static_cast<double>(i) / static_cast<double>(nlat);
        const double sp = std::sin(phi), cp = std::cos(phi);
        for (int j = 0; j < nlon; ++j) {
            const double th = 2.0 * kPi * static_cast<double>(j) / static_cast<double>(nlon);
            v.push_back({R * sp * std::cos(th), R * sp * std::sin(th), R * cp});
        }
    }
    auto ring = [&](int i, int j) -> VertexId {
        return static_cast<VertexId>(2 + (i - 1) * nlon + (j % nlon));
    };
    for (int j = 0; j < nlon; ++j) {
        t.push_back({0, ring(1, j), ring(1, j + 1)});
        t.push_back({1, ring(nlat - 1, j + 1), ring(nlat - 1, j)});
    }
    for (int i = 1; i + 1 < nlat; ++i) {
        for (int j = 0; j < nlon; ++j) {
            const VertexId a = ring(i, j), b = ring(i + 1, j);
            const VertexId c = ring(i + 1, j + 1), d = ring(i, j + 1);
            t.push_back({a, b, c});
            t.push_back({a, c, d});
        }
    }
    return {v, t};
}

TriMesh make_int_box(std::int32_t x0, std::int32_t y0, std::int32_t z0, std::int32_t x1,
                     std::int32_t y1, std::int32_t z1) {
    TriMesh m;
    m.vertices = {
        {x0, y0, z0}, {x1, y0, z0}, {x1, y1, z0}, {x0, y1, z0},
        {x0, y0, z1}, {x1, y0, z1}, {x1, y1, z1}, {x0, y1, z1},
    };
    m.triangles = {
        {0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4},
        {3, 7, 6}, {3, 6, 2}, {0, 4, 7}, {0, 7, 3}, {1, 2, 6}, {1, 6, 5},
    };
    return m;
}

}  // namespace

int main() {
    std::printf("=== gwn テスト (b=%zu) ===\n", kCoordBits);

    // 1. 閉じた立方体: MeshGwn::eval_exact が厳密整数 WNV (csg::winding_number) と 1e-12 以内で一致
    {
        const TriMesh box = make_int_box(0, 0, 0, 100, 100, 100);
        const MeshGwn gwn = MeshGwn::from_tri_mesh(box);
        const csg::ExactMeshQuery exact_q(box);

        const std::vector<IPoint> pts = {
            {50, 50, 50}, {10, 20, 80}, {99, 1, 50}, {-10, 50, 50}, {150, 150, 150}, {50, 50, -1},
        };
        for (const IPoint& p : pts) {
            const Vec3d pd{static_cast<double>(p.x), static_cast<double>(p.y),
                           static_cast<double>(p.z)};
            const int wi = exact_q.winding_number(p);
            const double wr = gwn.eval_exact(pd);
            KRI_CHECK(std::abs(wr - static_cast<double>(wi)) < 1e-12);
            KRI_CHECK(gwn.is_inside(pd) == (wi > 0));
        }

        // 頂点・辺・面上の退化クエリでも NaN を返さない
        for (const Vec3d& deg : std::vector<Vec3d>{{0, 0, 0}, {50, 0, 0}, {50, 50, 0}}) {
            KRI_CHECK(std::isfinite(gwn.eval_exact(deg)));
            KRI_CHECK(std::isfinite(gwn.eval(deg)));
        }
    }

    // 2. 開曲面・微小欠損メッシュ（上面を 1 枚欠損させた箱 & 10% 欠損球）でのロバストな内外判定
    {
        auto [sv, st] = make_uv_sphere(24, 48, 10.0);
        // 極付近・赤道付近の三角形を 10% 取り除いて開曲面（穴だらけメッシュ）にする
        std::vector<Tri> open_tris;
        open_tris.reserve(st.size());
        for (std::size_t i = 0; i < st.size(); ++i) {
            if (i % 10 != 0) open_tris.push_back(st[i]);
        }
        const MeshGwn open_gwn(sv, open_tris);

        // 内部点群は w > 0.75 (> 0.5)、外部点群は w < 0.2 (< 0.5)
        for (const Vec3d& pin : std::vector<Vec3d>{{0, 0, 0}, {4, 0, 0}, {0, -5, 3}, {-3, 3, -3}}) {
            const double w = open_gwn.eval(pin, 2.0);
            KRI_CHECK(w > 0.75);
            KRI_CHECK(open_gwn.is_inside(pin));
        }
        for (const Vec3d& pout : std::vector<Vec3d>{{15, 0, 0}, {0, 20, 0}, {-12, -12, 12}}) {
            const double w = open_gwn.eval(pout, 2.0);
            KRI_CHECK(w < 0.2);
            KRI_CHECK(!open_gwn.is_inside(pout));
        }
    }

    // 3. 階層的 2 次多重極展開（MeshGwn::eval）の精度・高速性・t=1 == t=N 並列決定性（~9.6K 面球）
    {
        auto [sv, st] = make_uv_sphere(64, 80, 10.0);
        const MeshGwn gwn(sv, st, 16);

        kritest::Rng rng(20261216ULL);
        std::vector<Vec3d> queries;
        queries.reserve(400);
        for (int i = 0; i < 400; ++i) {
            const double x = static_cast<double>(rng.range(-2500, 2500)) / 100.0;
            const double y = static_cast<double>(rng.range(-2500, 2500)) / 100.0;
            const double z = static_cast<double>(rng.range(-2500, 2500)) / 100.0;
            const double r = std::sqrt(x * x + y * y + z * z);
            if (std::abs(r - 10.0) < 0.5) continue;  // 境界直上を除外
            queries.push_back({x, y, z});
        }

        const auto t0 = std::chrono::steady_clock::now();
        std::vector<double> w_exact(queries.size());
        for (std::size_t i = 0; i < queries.size(); ++i) w_exact[i] = gwn.eval_exact(queries[i]);
        const auto t1 = std::chrono::steady_clock::now();
        const std::vector<double> w_fast1 = gwn.eval_batch(queries, 2.0, 1);
        const auto t2 = std::chrono::steady_clock::now();
        const std::vector<double> w_fast2 = gwn.eval_batch(queries, 2.0, 2);
        const std::vector<double> w_b3 = gwn.eval_batch(queries, 3.0, 1);

        double max_err_b2 = 0.0, max_err_b3 = 0.0;
        for (std::size_t i = 0; i < queries.size(); ++i) {
            max_err_b2 = std::max(max_err_b2, std::abs(w_fast1[i] - w_exact[i]));
            max_err_b3 = std::max(max_err_b3, std::abs(w_b3[i] - w_exact[i]));
            KRI_CHECK(w_fast1[i] == w_fast2[i]);  // t=1 == t=2 ビット完全一致
            KRI_CHECK((w_fast1[i] > 0.5) == (w_exact[i] > 0.5));
        }
        const double ms_ex = std::chrono::duration<double, std::milli>(t1 - t0).count();
        const double ms_f1 = std::chrono::duration<double, std::milli>(t2 - t1).count();
        std::printf(
            "  MeshGwn (%zu tris, %zu queries): exact=%.1fms fast(b=2)=%.1fms (%.2fx) "
            "max_err(b=2)=%.2e max_err(b=3)=%.2e\n",
            st.size(), queries.size(), ms_ex, ms_f1, ms_ex / std::max(ms_f1, 1e-6), max_err_b2,
            max_err_b3);
        KRI_CHECK(max_err_b2 < 1e-2);
        KRI_CHECK(max_err_b3 < 1e-3);
        KRI_CHECK(max_err_b3 < 0.15 * max_err_b2);
    }

    // 4. 法線付き点群 GWN（PointCloudGwn）: 明示面積 + k-NN 自動面積推定の双方
    {
        // Fibonacci 球面一様点群（N=2048 点、半径 R=10）
        const std::size_t N = 2048;
        const double R = 10.0;
        const double total_area = 4.0 * kPi * R * R;
        const double golden = kPi * (3.0 - std::sqrt(5.0));

        std::vector<OrientedPoint> pts_known(N), pts_auto(N);
        for (std::size_t i = 0; i < N; ++i) {
            const double y = 1.0 - (2.0 * (static_cast<double>(i) + 0.5)) / static_cast<double>(N);
            const double rad = std::sqrt(std::max(0.0, 1.0 - y * y));
            const double th = golden * static_cast<double>(i);
            const Vec3d n{std::cos(th) * rad, y, std::sin(th) * rad};
            const Vec3d p{R * n.x, R * n.y, R * n.z};
            pts_known[i] = {p, n, total_area / static_cast<double>(N)};
            pts_auto[i] = {p, n, 0.0};  // k-NN 自動面積推定を検証
        }

        const PointCloudGwn pc_known(pts_known, 16);
        const PointCloudGwn pc_auto(pts_auto, 16, 8);

        // 内部点 w ≈ 1.0、外部点 w ≈ 0.0
        for (const Vec3d& pin : std::vector<Vec3d>{{0, 0, 0}, {3, 4, -2}, {-5, 2, 1}}) {
            const double wk_ex = pc_known.eval_exact(pin);
            const double wk_f = pc_known.eval(pin, 2.0);
            const double wk_f3 = pc_known.eval(pin, 3.0);
            const double wa_f = pc_auto.eval(pin, 2.0);
            KRI_CHECK(std::abs(wk_ex - 1.0) < 0.05);
            KRI_CHECK(std::abs(wk_f - wk_ex) < 1e-2);
            KRI_CHECK(std::abs(wk_f3 - wk_ex) < 1e-3);
            KRI_CHECK(pc_known.is_inside(pin));
            KRI_CHECK(wa_f > 0.75);
            KRI_CHECK(pc_auto.is_inside(pin));
        }
        for (const Vec3d& pout : std::vector<Vec3d>{{15, 0, 0}, {-14, 10, 5}, {0, 0, -20}}) {
            const double wk_ex = pc_known.eval_exact(pout);
            const double wk_f = pc_known.eval(pout, 2.0);
            const double wk_f3 = pc_known.eval(pout, 3.0);
            const double wa_f = pc_auto.eval(pout, 2.0);
            KRI_CHECK(std::abs(wk_ex) < 0.05);
            KRI_CHECK(std::abs(wk_f - wk_ex) < 1e-2);
            KRI_CHECK(std::abs(wk_f3 - wk_ex) < 1e-3);
            KRI_CHECK(!pc_known.is_inside(pout));
            KRI_CHECK(std::abs(wa_f) < 0.1);
            KRI_CHECK(!pc_auto.is_inside(pout));
        }

        // t=1 == t=2 決定性
        const std::vector<Vec3d> qs = {{0, 0, 0}, {5, 0, 0}, {15, 0, 0}, {-12, 5, 3}};
        const auto b1 = pc_known.eval_batch(qs, 2.0, 1);
        const auto b2 = pc_known.eval_batch(qs, 2.0, 2);
        for (std::size_t i = 0; i < qs.size(); ++i) KRI_CHECK(b1[i] == b2[i]);
    }

    return kritest::finish("gwn");
}
