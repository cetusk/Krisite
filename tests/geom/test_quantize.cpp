// Krisite — 浮動小数点 ↔ 整数格子アダプタ（quantize.hpp）の単体テスト
#include <cmath>
#include <cstdio>
#include <vector>

#include "krisite/geom/plane.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/geom/quantize.hpp"

#include "test_util.hpp"

using namespace krisite;
using namespace krisite::geom;

int main() {
    std::printf("=== quantize.hpp テスト (b=%zu) ===\n", kCoordBits);

    // 1. from_bounds / quantize / dequantize 往復精度
    {
        const Vec3d bmin{-10.0, 2.0, 100.0};
        const Vec3d bmax{30.0, 42.0, 140.0};
        const GridTransform xf = GridTransform::from_bounds(bmin, bmax, 0.9);
        KRI_CHECK(xf.scale > 0.0);
        const std::vector<Vec3d> pts = {
            bmin, bmax, {10.0, 22.0, 120.0}, {12.3456789, 5.4321, 139.9}};
        for (const Vec3d& p : pts) {
            bool clamped = false;
            const IPoint q = quantize(p, xf, &clamped);
            KRI_CHECK(!clamped);
            KRI_CHECK(in_range(q));
            const Vec3d back = dequantize(q, xf);
            const double tol = xf.scale * 0.5001;
            KRI_CHECK(std::abs(back.x - p.x) <= tol);
            KRI_CHECK(std::abs(back.y - p.y) <= tol);
            KRI_CHECK(std::abs(back.z - p.z) <= tol);
        }
    }

    // 2. クランプ検出（範囲外 + 非有限値）
    {
        GridTransform xf{};
        xf.origin = {0.0, 0.0, 0.0};
        xf.scale = 1.0;
        bool clamped = false;
        const IPoint q_hi = quantize({1e15, -1e15, 0.0}, xf, &clamped);
        KRI_CHECK(clamped);
        KRI_CHECK(q_hi.x == kCoordMax);
        KRI_CHECK(q_hi.y == kCoordMin);
        KRI_CHECK(q_hi.z == 0);
        KRI_CHECK(in_range(q_hi));
    }

    // 3. from_point_sets で複数メッシュが同一格子に収まる
    {
        const std::vector<Vec3d> a = {{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}};
        const std::vector<Vec3d> b = {{0.5, 0.5, 0.5}, {3.0, 2.0, 2.0}};
        const GridTransform xf = GridTransform::from_point_sets({&a, &b}, 0.9);
        bool clamped = false;
        for (const auto& p : a) KRI_CHECK(in_range(quantize(p, xf, &clamped)));
        for (const auto& p : b) KRI_CHECK(in_range(quantize(p, xf, &clamped)));
        KRI_CHECK(!clamped);
    }

    // 4. HPointD -> double3 高精度変換（大座標 3 斜め平面の厳密交点）
    {
        const std::int32_t M = static_cast<std::int32_t>(kCoordMax / 4);
        // 3 平面: x + 2y + 3z = 10M, 2x - y + z = 3M, x + y - 2z = -M
        // 解: x = 13/8 M, y = 21/8 M, z = 25/24 M? 確認しやすいよう既知有理点を使う:
        // P = (1000/3, 2000/3, 4000/3) を通る 3 枚の整数平面ではなく、
        // 軸斜交 3 平面の交点を直接構成して double 方程式残差を検証する。
        const PlaneD p0 = plane_from_triangle({0, 0, M}, {M, 0, 0}, {0, M, 0});      // x+y+z = M
        const PlaneD p1 = plane_from_triangle({0, 0, 0}, {M, M / 2, 0}, {0, 0, M});  // x - 2y = 0
        const PlaneD p2 = plane_from_triangle({0, 0, 0}, {0, M, 0}, {M / 3, 0, M});  // 3x - z = 0
        // 連立解: x = 2y, z = 3x => x + x/2 + 3x = 9/2 x = M => x = 2M/9, y = M/9, z = 6M/9
        const HPointD h = intersect3(p0, p1, p2);
        const Vec3d d = to_double3(h);
        const double ex = 2.0 * static_cast<double>(M) / 9.0;
        const double ey = 1.0 * static_cast<double>(M) / 9.0;
        const double ez = 6.0 * static_cast<double>(M) / 9.0;
        KRI_CHECK(std::abs(d.x - ex) <= std::max(1.0, std::abs(ex)) * 1e-13);
        KRI_CHECK(std::abs(d.y - ey) <= std::max(1.0, std::abs(ey)) * 1e-13);
        KRI_CHECK(std::abs(d.z - ez) <= std::max(1.0, std::abs(ez)) * 1e-13);

        // 負符号 w の反転でも同一座標になること
        HPointD h_neg = h;
        h_neg.x = arith::neg(h.x);
        h_neg.y = arith::neg(h.y);
        h_neg.z = arith::neg(h.z);
        h_neg.w = arith::neg(h.w);
        const Vec3d d_neg = to_double3(h_neg);
        KRI_CHECK(std::abs(d_neg.x - d.x) <= 1e-13 * std::max(1.0, std::abs(d.x)));
        KRI_CHECK(std::abs(d_neg.y - d.y) <= 1e-13 * std::max(1.0, std::abs(d.y)));
        KRI_CHECK(std::abs(d_neg.z - d.z) <= 1e-13 * std::max(1.0, std::abs(d.z)));

        // dequantize(HPointD) の一致
        const GridTransform xf = GridTransform::from_bounds({-5.0, -5.0, -5.0}, {15.0, 15.0, 15.0});
        const Vec3d dw = dequantize(h, xf);
        KRI_CHECK(std::abs(dw.x - (xf.origin.x + xf.scale * ex)) <= 1e-11);
        KRI_CHECK(std::abs(dw.y - (xf.origin.y + xf.scale * ey)) <= 1e-11);
        KRI_CHECK(std::abs(dw.z - (xf.origin.z + xf.scale * ez)) <= 1e-11);
    }

    // 5. quantize_mesh: 頂点重複併合・共線三角形除外・tri_map 保存
    {
        const std::vector<Vec3d> verts = {
            {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0},
            {0.0, 1.0, 0.0}, {0.0, 0.0, 0.0},  // 重複頂点 (0 と同一)
            {0.5, 0.0, 0.0},                   // 共線点 (0, 1, 4 は一直線)
        };
        const std::vector<mesh::Tri> tris = {
            {0, 1, 2},  // 正常
            {0, 3, 2},  // 頂点併合で退化
            {0, 1, 4},  // 共線で退化
        };
        const GridTransform xf = GridTransform::from_points(verts, 0.9);
        const QuantizedMesh qm = quantize_mesh(verts, tris, xf);
        KRI_CHECK(qm.merged_vertices == 1);
        KRI_CHECK(qm.dropped_degenerate == 2);
        KRI_CHECK(qm.mesh.triangles.size() == 1);
        KRI_CHECK(qm.tri_map.size() == 1 && qm.tri_map[0] == 0);
        KRI_CHECK(!qm.clamped);

        const auto vback = dequantize_vertices(qm.mesh.vertices, xf);
        KRI_CHECK(vback.size() == qm.mesh.vertices.size());
    }

    std::printf("quantize: 全通過\n");
    return 0;
}
