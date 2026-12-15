// Krisite — 断片の相対内部の点（代表点）
//
// SPEC-phase3.md §2.1（段 0）。**構成を平面ベースに戻します。**
//
// Phase 1 / 2 は「頂点 → 対角線の中点 → 3 頂点の重心」の 3 段で代表点を選んでいました。
// 2 段目以降は**点を組み合わせる**操作で、被符号値が 21b+46（b=21 で 487 ビット）に
// 達し、`widths.hpp` に中点系・重心系の定数を 4 本抱えていました。
//
// EMBER §4.4 に倣い、代表点そのものを**平面の交点**として構成します。
//
//   主経路   多角形の重心を【浮動小数点】で求めて最近傍の整数 c に丸め、
//            支持平面の法線に最も近い軸に沿った軸平行直線と支持平面の交点を取る。
//            **判定はすべて厳密です。** float は候補を出すだけで、正しさに関与しません
//   予備経路 角を 1 つ取り、その 2 枚の辺平面を【内側へずらして】交点を取る
//
// **どちらも一般の 3 平面交点なので、`side` は 9b+20 のままです。**
// 主経路は軸平行 2 枚を含むのでさらに小さくなります（widths.hpp bits::kAxisPointXyz）。
#ifndef KRISITE_CSG_INTERIOR_HPP
#define KRISITE_CSG_INTERIOR_HPP

#include <cstddef>
#include <cstdint>
#include <vector>

#include "krisite/csg/fragment.hpp"
#include "krisite/csg/plane_table.hpp"
#include "krisite/geom/plane.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/predicates.hpp"

namespace krisite::csg {

/// §11 の記録用。**どちらの経路で決まったか**を数えます。
struct InteriorStats {
    std::size_t axis_line = 0;      ///< 主経路で決まった回数
    std::size_t corner_offset = 0;  ///< 予備経路で決まった回数
    std::size_t axis_failed = 0;    ///< 主経路が外れた回数
    /// **★ 主経路の失敗の内訳**（`DESIGN-phase5-hotspots.md` §20.2）。
    ///
    /// **「外れた」だけでは機構が決まりません**（`.claude/rules/deduction.md`）。
    ///
    ///   `axis_out_of_range` … 丸めた重心が座標範囲の外（`in_range` が偽）
    ///   `axis_outside`      … 交点が断片の相対内部に無い（`strictly_inside` が偽）
    ///   `axis_degenerate`   … 辺平面に内向きが無い（退化した断片）
    std::size_t axis_out_of_range = 0;
    std::size_t axis_outside = 0;
    std::size_t axis_degenerate = 0;
    /// **★ 範囲外で弾かれたときの $\max_i |c_i| / \mathrm{kCoordMax}$ の最大**（千分率）。
    ///
    /// **推測を止めて実際の値を見るための計器です**（§20.2）。
    /// **1000 前後なら座標範囲の端、桁違いなら `approx` の計算が壊れています。**
    std::size_t axis_range_max_permille = 0;
    std::size_t corner_tries = 0;  ///< 予備経路で試した角 x 倍率の総数
    /// **★ `side` の評価回数**（`SPEC-phase5.md` §5.10.9.3）。
    ///
    /// **代表点の構成が分類の費用のどれだけを占めるかを、演算回数で見るために要ります。**
    /// **レイキャストの `ray_tri_tests` と並べて比べてください。**
    std::size_t side_tests = 0;
    /// **構成した頂点の数**（`fragment_vertex`。`intersect3` の回数の下限）。
    std::size_t vertex_builds = 0;
    /// **候補を試した回数**（主経路 1 + 予備経路の試行）。`strictly_inside` の呼び出し数。
    std::size_t candidates = 0;
};

namespace detail {

/// 固定幅整数の**近似値**（float ヒント専用。正しさには関与しません）。
///
/// > **★ 初版は「符号反転を使わずに済ませます。最上位リムを符号付き、それ以外を
/// > 符号なしとして桁を積むだけなので、最小値でも破綻しません」と書いていました。**
/// > **誤りです。破綻するのは最小値ではなく【すべての負の値】でした**
/// > （`DESIGN-phase5-hotspots.md` §20.3。2026-09-08 に発覚）。
///
/// **機構**: $-1$（$N=4$）は `limb = {~0, ~0, ~0, ~0}`。
/// 最上位を `int64` にすると $-1$ ですが、次のリムは符号なしで
/// $2^{64}-1$ です。**double の仮数は 53 ビットなので $2^{64}-1$ は $2^{64}$ に丸められ、**
/// $-1 \cdot 2^{64} + 2^{64} = 0$ になります。**符号情報が消えます。**
/// **残りのリムを積むと $2^{128}$ になります。**
///
/// **実測**: $-1$, $-2$, $-1000$, $-1048575$ のすべてで $3.40 \times 10^{38} = 2^{128}$。
///
/// **したがって符号を先に外します。** 正の値なら上位リムから積んでもキャンセルは
/// 起きないので安全です。
template <std::size_t N>
inline double approx_abs(const arith::fixed_int<N>& x) noexcept {
    double r = 0.0;
    for (std::size_t i = N; i-- > 0;) {
        r = r * 18446744073709551616.0 + static_cast<double>(x.limb[i]);
    }
    return r;
}

template <std::size_t N>
inline double approx(const arith::fixed_int<N>& x) noexcept {
    if (arith::is_negative(x)) return -approx_abs(arith::neg(x));
    return approx_abs(x);
}

/// 辺平面 `e` について、断片の**内側の符号**を返す（頂点のうち載っていないものの符号）。
///
/// 凸多角形なので、辺の上に無い頂点はすべて同じ側にあります。
inline int inward_sign(const PlaneTable& t, const geom::HPointD* vs, std::size_t n,
                       std::size_t edge_idx, PlaneId e, std::size_t* side_tests) {
    // 頂点 edge_idx と (edge_idx+1)%n は辺平面 e 上に載る（side == 0）ため、
    // 対角側の頂点 (edge_idx+2)%n から試すことで side == 0 による多倍長フォールバックを避ける。
    const geom::PlaneD& ep = t.at(e);
    for (std::size_t j = 0; j < n; ++j) {
        const std::size_t idx = (edge_idx + 2 + j) % n;
        if (side_tests != nullptr) ++*side_tests;
        const int s = geom::side(ep, vs[idx]);
        if (s != 0) return s;
    }
    return 0;  // 全頂点が載っている = 退化した断片
}

/// 2 枚の軸平行平面と支持平面 sp の交点（geom::intersect3(a0, a1, sp) と符号含め完全一致）。
inline geom::HPointD intersect_axis_line_plane(std::size_t axis, const std::int64_t ic[3],
                                               const geom::PlaneD& sp) noexcept {
    using namespace arith;
    constexpr std::size_t LP = geom::limbs::kPlaneAabb;
    geom::HPointD h{};
    if (axis == 0) {
        // a0: Y - ic[1] = 0, a1: Z - ic[2] = 0 => w = +a, x = -(b*cy + c*cz + d), y = a*cy, z =
        // a*cz
        const auto cy = from_i64<geom::limbs::kAxisOffset>(ic[1]);
        const auto cz = from_i64<geom::limbs::kAxisOffset>(ic[2]);
        auto s = widen<LP>(mul(sp.b, cy));
        s = add(s, widen<LP>(mul(sp.c, cz)));
        s = add(s, widen<LP>(sp.d));
        h.w = resize<geom::limbs::kHomoW>(sp.a);
        h.x = resize<geom::limbs::kHomoXyz>(neg(s));
        h.y = resize<geom::limbs::kHomoXyz>(mul(sp.a, cy));
        h.z = resize<geom::limbs::kHomoXyz>(mul(sp.a, cz));
    } else if (axis == 1) {
        // a0: X - ic[0] = 0, a1: Z - ic[2] = 0 => w = -b, x = -b*cx, y = +(a*cx + c*cz + d), z =
        // -b*cz
        const auto cx = from_i64<geom::limbs::kAxisOffset>(ic[0]);
        const auto cz = from_i64<geom::limbs::kAxisOffset>(ic[2]);
        auto s = widen<LP>(mul(sp.a, cx));
        s = add(s, widen<LP>(mul(sp.c, cz)));
        s = add(s, widen<LP>(sp.d));
        const auto nb = neg(sp.b);
        h.w = resize<geom::limbs::kHomoW>(nb);
        h.x = resize<geom::limbs::kHomoXyz>(mul(nb, cx));
        h.y = resize<geom::limbs::kHomoXyz>(s);
        h.z = resize<geom::limbs::kHomoXyz>(mul(nb, cz));
    } else {
        // a0: X - ic[0] = 0, a1: Y - ic[1] = 0 => w = +c, x = c*cx, y = c*cy, z = -(a*cx + b*cy +
        // d)
        const auto cx = from_i64<geom::limbs::kAxisOffset>(ic[0]);
        const auto cy = from_i64<geom::limbs::kAxisOffset>(ic[1]);
        auto s = widen<LP>(mul(sp.a, cx));
        s = add(s, widen<LP>(mul(sp.b, cy)));
        s = add(s, widen<LP>(sp.d));
        h.w = resize<geom::limbs::kHomoW>(sp.c);
        h.x = resize<geom::limbs::kHomoXyz>(mul(sp.c, cx));
        h.y = resize<geom::limbs::kHomoXyz>(mul(sp.c, cy));
        h.z = resize<geom::limbs::kHomoXyz>(neg(s));
    }
    return h;
}

}  // namespace detail

/// 断片の**相対内部**の点を構成する（SPEC-phase3 §2.1）。
///
/// 返す点は、支持平面上にあり、**すべての辺平面に対して内側（符号が非零で内側と一致）**
/// です。相対内部の点は相手の平面配置のセルの内部にあるので、$\partial B$ には
/// 決して載りません（`SPEC-phase1.md` §6.1 の論証）。
inline geom::HPointD interior_point(const PlaneTable& t, const Fragment& f,
                                    PointCache* cache = nullptr, InteriorStats* st = nullptr,
                                    const PointCache* ro_cache = nullptr) {
    const std::size_t n = vertex_count(f);
    KRISITE_CHECK(n >= 3, "interior_point: 頂点が 3 未満");

    std::size_t* const sides = (st != nullptr) ? &st->side_tests : nullptr;
    if (st != nullptr) st->vertex_builds += n;

    detail::Scratch<geom::HPointD> vs_buf;
    geom::HPointD* const vs = vs_buf.get(n);
    for (std::size_t i = 0; i < n; ++i) {
        if (ro_cache != nullptr) {
            const PlaneId a = f.support;
            const PlaneId b = f.edge[(i + n - 1) % n];
            const PlaneId c = f.edge[i];
            if (const geom::HPointD* hp = ro_cache->find_const(a, b, c)) {
                vs[i] = *hp;
                continue;
            }
        }
        vs[i] = fragment_vertex(t, f, i, cache);
    }

    detail::Scratch<int> inward_buf;
    int* const inward = inward_buf.get(n);
    for (std::size_t k = 0; k < n; ++k) {
        inward[k] = detail::inward_sign(t, vs, n, k, f.edge[k], sides);
    }

    // 候補が相対内部にあるか。**辺平面すべてに対して内側で、かつ載っていないこと。**
    bool any_degenerate = false;
    for (std::size_t k = 0; k < n; ++k) {
        if (inward[k] == 0) any_degenerate = true;
    }
    auto strictly_inside = [&](const geom::HPointD& x) {
        if (st != nullptr) ++st->candidates;
        for (std::size_t k = 0; k < n; ++k) {
            if (inward[k] == 0) return false;  // 退化した断片
            if (sides != nullptr) ++*sides;
            if (geom::side(t.at(f.edge[k]), x) != inward[k]) return false;
        }
        return true;
    };

    const geom::PlaneD& sp = t.at(f.support);

    // ---- 主経路: float ヒント + 軸平行直線（EMBER §4.4）------------------------
    {
        double cx = 0.0, cy = 0.0, cz = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            const geom::HPointD& v = vs[i];
            const double w = detail::approx(v.w);
            cx += detail::approx(v.x) / w;
            cy += detail::approx(v.y) / w;
            cz += detail::approx(v.z) / w;
        }
        const double inv = 1.0 / static_cast<double>(n);
        const double cd[3] = {cx * inv, cy * inv, cz * inv};

        // 支持平面の法線に最も近い軸を選ぶ（**厳密に**比較する。float は座標だけ）
        const arith::fixed_int<geom::limbs::kNormal> nc[3] = {sp.a, sp.b, sp.c};
        std::size_t axis = 0;
        for (std::size_t i = 1; i < 3; ++i) {
            const auto ai = arith::is_negative(nc[i]) ? arith::neg(nc[i]) : nc[i];
            const auto ab = arith::is_negative(nc[axis]) ? arith::neg(nc[axis]) : nc[axis];
            if (arith::cmp(ai, ab) > 0) axis = i;
        }

        std::int64_t ic[3];
        bool in_range = true;
        for (std::size_t i = 0; i < 3; ++i) {
            const double r = (cd[i] >= 0.0) ? (cd[i] + 0.5) : (cd[i] - 0.5);
            if (!(r > static_cast<double>(kCoordMin) && r < static_cast<double>(kCoordMax))) {
                in_range = false;
                break;
            }
            ic[i] = static_cast<std::int64_t>(r);
        }
        if (in_range) {
#if defined(KRISITE_COUNT_PREDICATES)
            const geom::Axis other[3][2] = {{geom::Axis::Y, geom::Axis::Z},
                                            {geom::Axis::X, geom::Axis::Z},
                                            {geom::Axis::X, geom::Axis::Y}};
            const geom::PlaneD a0 =
                geom::plane_axis_aligned(other[axis][0], ic[static_cast<int>(other[axis][0])]);
            const geom::PlaneD a1 =
                geom::plane_axis_aligned(other[axis][1], ic[static_cast<int>(other[axis][1])]);
            const geom::HPointD x = geom::intersect3(a0, a1, sp);
#else
            const geom::HPointD x = detail::intersect_axis_line_plane(axis, ic, sp);
#endif
            if (strictly_inside(x)) {
                if (st != nullptr) ++st->axis_line;
                return x;
            }
        }
        if (st != nullptr) {
            ++st->axis_failed;
            if (!in_range) {
                ++st->axis_out_of_range;
                double mx = 0.0;
                for (std::size_t i = 0; i < 3; ++i) {
                    const double av = (cd[i] < 0.0) ? -cd[i] : cd[i];
                    if (av > mx) mx = av;
                }
                const double pm = 1000.0 * mx / static_cast<double>(kCoordMax);
                const std::size_t ipm =
                    (pm > 1e15) ? static_cast<std::size_t>(1e15) : static_cast<std::size_t>(pm);
                if (ipm > st->axis_range_max_permille) st->axis_range_max_permille = ipm;
            } else if (any_degenerate) {
                ++st->axis_degenerate;
            } else {
                ++st->axis_outside;
            }
        }
    }

    // ---- 予備経路: 角の 2 平面を内側へずらす（EMBER §4.4 の第 2 の方法）--------
    //
    // 辺平面を内側へ動かすと、交点はその角の近傍の**内部**に入ります。
    // 動かす量は d の +-1 が最小ですが、平面係数をスケールアップすれば
    // 幾何的な移動量を細かくできます（EMBER §4.4）。**幅の余裕の範囲で行います。**
    for (std::size_t i = 0; i < n; ++i) {
        const PlaneId ea = f.edge[(i + n - 1) % n];
        const PlaneId eb = f.edge[i];
        const std::size_t ka = (i + n - 1) % n, kb = i;
        if (inward[ka] == 0 || inward[kb] == 0) continue;

        for (int step = 0; step < 2; ++step) {
            const geom::PlaneD pa = geom::plane_scaled_for_shift(t.at(ea), step == 1);
            const geom::PlaneD pb = geom::plane_scaled_for_shift(t.at(eb), step == 1);
            // 内側が負なら d を増やすと平面が内側へ動く（side = N・x + d・w）
            const geom::PlaneD sa = geom::plane_shifted(pa, -inward[ka]);
            const geom::PlaneD sb = geom::plane_shifted(pb, -inward[kb]);
            if (st != nullptr) ++st->corner_tries;
            // ずらしても平面の向きは変わらないので、元の 3 枚が一点で交わるなら
            // ずらした 3 枚も交わります（法線の行列式は同じ）。角の 2 辺は
            // 支持平面上で交わるので退化しません。
            const geom::HPointD x = geom::intersect3(sp, sa, sb);
            if (strictly_inside(x)) {
                if (st != nullptr) ++st->corner_offset;
                return x;
            }
        }
    }

    KRISITE_CHECK(false,
                  "interior_point: 相対内部の点を構成できない"
                  "（主経路も予備経路も外れた。SPEC-phase3 §2.1）");
    return vs[0];
}

}  // namespace krisite::csg

#endif  // KRISITE_CSG_INTERIOR_HPP
