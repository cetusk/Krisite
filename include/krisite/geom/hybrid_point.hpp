// Krisite — 3 層ハイブリッド厳密頂点（Step 3: Tier 0 IPoint / Tier 1 LPI / Tier 2 TPI）
//
// docs/THEORY-nextgen-exact.md & formal/lean/KrisiteNextGenProofs.lean 定理 7A・7B:
// - Tier 0 (IPoint): 入力格子点 (int32 x 3, W = 1)。非衝突 ~95% は完全にここに留まる。
// - Tier 1 (LPI: Line-Plane Intersection): 辺 (u, v) と平面 π=(N, d) の厳密交点
//     P = (d1 * u - d0 * v ; d1 - d0),  d0 = N·u + d,  d1 = N·v + d.
//   b=21 / b=26 双方で W <= 3b+3 (<=81 bit)、XYZ <= 4b+4 (<=108 bit) であり、
//   全 4 成分が 2 リム固定幅整数 fixed_int<2>（__int128 相当・計 64B）に厳密収容される。
//   3 平面交点 intersect3 (194ns) に比べ ~12x 高速、かつ to_hpoint() は情報損失 0 の拡幅。
// - Tier 2 (TPI: Three-Plane Intersection): 2D CDT 内部の線分交点など 3 平面交点 (HPointD)。
#ifndef KRISITE_GEOM_HYBRID_POINT_HPP
#define KRISITE_GEOM_HYBRID_POINT_HPP

#include <cstddef>
#include <cstdint>

#include "krisite/arith/ops.hpp"
#include "krisite/geom/plane.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/predicates.hpp"

namespace krisite::geom {

enum class PointTier : std::uint8_t {
    IPoint = 0,
    LPI = 1,
    TPI = 2,
};

/// Tier 1: 線分-平面交点（Line-Plane Intersection）。
/// b=21, b=26 ともに 2 リム（128 bit 符号付き固定幅整数）でオーバーフローなし（Lean 4 定理 7B）。
struct LpiPoint {
    arith::fixed_int<2> x{};
    arith::fixed_int<2> y{};
    arith::fixed_int<2> z{};
    arith::fixed_int<2> w{};  ///< 常に w > 0 に正規化
};

KRISITE_HD inline LpiPoint lpi_from_ipoint(const IPoint& p) noexcept {
    LpiPoint lp;
    lp.x = arith::from_i64<2>(p.x);
    lp.y = arith::from_i64<2>(p.y);
    lp.z = arith::from_i64<2>(p.z);
    lp.w = arith::from_i64<2>(1);
    return lp;
}

/// 辺 (u, v) と平面 pl=(N, d) の厳密交点 P = (d1*u - d0*v ; d1 - d0) を 2 リムで直接計算する。
/// 前提: 辺 (u, v) が平面 pl を厳密横断する（d0 != d1, 典型的には d0 * d1 < 0）。
/// 定理 7A: N·P_xyz + d*P_w == 0 かつ (P_xyz - P_w*u) × (v - u) == 0 を Z 上で厳密に満たす。
KRISITE_HD inline LpiPoint lpi_from_edge_plane(const IPoint& u, const IPoint& v,
                                               const PlaneD& pl) noexcept {
    using namespace arith;
    auto eval_plane = [&](const IPoint& p) noexcept -> fixed_int<2> {
        auto acc = resize<2>(mul(pl.a, from_i64<1>(p.x)));
        acc = add(acc, resize<2>(mul(pl.b, from_i64<1>(p.y))));
        acc = add(acc, resize<2>(mul(pl.c, from_i64<1>(p.z))));
        acc = add(acc, resize<2>(pl.d));
        return acc;
    };
    const fixed_int<2> d0 = eval_plane(u);
    const fixed_int<2> d1 = eval_plane(v);
    fixed_int<2> w = sub(d1, d0);
    KRISITE_CHECK(!is_zero(w), "lpi_from_edge_plane: d1 == d0（辺が平面と平行）");

    // P_c = d1 * u_c - d0 * v_c（各積は <= 4b+3 bit -> 2 リム 128 bit に余裕で収まる）
    auto comb = [&](std::int64_t uc, std::int64_t vc) noexcept -> fixed_int<2> {
        const auto t1 = resize<2>(mul(d1, from_i64<1>(uc)));
        const auto t0 = resize<2>(mul(d0, from_i64<1>(vc)));
        return sub(t1, t0);
    };
    LpiPoint lp;
    lp.x = comb(u.x, v.x);
    lp.y = comb(u.y, v.y);
    lp.z = comb(u.z, v.z);
    lp.w = w;
    if (sign(lp.w) < 0) {
        lp.x = neg(lp.x);
        lp.y = neg(lp.y);
        lp.z = neg(lp.z);
        lp.w = neg(lp.w);
    }
    return lp;
}

/// LpiPoint -> HPointD の情報損失ゼロ拡幅変換（Lean 4 定理 7B で収容保証）。
KRISITE_HD inline HPointD to_hpoint(const LpiPoint& lp) noexcept {
    HPointD h{};
    h.x = arith::resize<limbs::kHomoXyz>(lp.x);
    h.y = arith::resize<limbs::kHomoXyz>(lp.y);
    h.z = arith::resize<limbs::kHomoXyz>(lp.z);
    h.w = arith::resize<limbs::kHomoW>(lp.w);
    return h;
}

/// 2 つの LpiPoint（w > 0 正規化済）の厳密 1 軸座標比較（2x2 = 4 リム乗算）。
KRISITE_HD inline int cmp_lpi(const LpiPoint& a, const LpiPoint& b, Axis ax) noexcept {
    const auto& ca = (ax == Axis::X) ? a.x : (ax == Axis::Y) ? a.y : a.z;
    const auto& cb = (ax == Axis::X) ? b.x : (ax == Axis::Y) ? b.y : b.z;
    const auto lhs = arith::mul(ca, b.w);
    const auto rhs = arith::mul(cb, a.w);
    return arith::sign(arith::sub(lhs, rhs));
}

KRISITE_HD inline bool lpi_eq(const LpiPoint& a, const LpiPoint& b) noexcept {
    return cmp_lpi(a, b, Axis::X) == 0 && cmp_lpi(a, b, Axis::Y) == 0 &&
           cmp_lpi(a, b, Axis::Z) == 0;
}

/// 3 つの LpiPoint（w > 0）の 2D 投影厳密向き符号（2 リム det3 -> 7 リム、HPointD 比約 4x 軽量）。
KRISITE_HD inline int orient2d_lll(const LpiPoint& p0, const LpiPoint& p1, const LpiPoint& p2,
                                   Axis dom) noexcept {
    const auto comp = [](const LpiPoint& p, Axis ax) noexcept -> const arith::fixed_int<2>& {
        return (ax == Axis::X) ? p.x : (ax == Axis::Y) ? p.y : p.z;
    };
    const Axis u = (dom == Axis::X) ? Axis::Y : (dom == Axis::Y) ? Axis::Z : Axis::X;
    const Axis v = (dom == Axis::X) ? Axis::Z : (dom == Axis::Y) ? Axis::X : Axis::Y;
    const arith::fixed_int<2> m[3][3] = {
        {comp(p0, u), comp(p0, v), p0.w},
        {comp(p1, u), comp(p1, v), p1.w},
        {comp(p2, u), comp(p2, v), p2.w},
    };
    return arith::sign(arith::det3(m));
}

}  // namespace krisite::geom

#endif  // KRISITE_GEOM_HYBRID_POINT_HPP
