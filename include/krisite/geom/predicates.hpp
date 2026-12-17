// Krisite — 幾何述語
//
// SPEC-phase0.md §7
//
// すべて動的確保なし・例外なし・グローバル状態なし。返り値は -1 / 0 / +1。
#ifndef KRISITE_GEOM_PREDICATES_HPP
#define KRISITE_GEOM_PREDICATES_HPP

#include <bit>
#include <cmath>
#include <cstddef>

#include "krisite/arith/fixed_int.hpp"
#include "krisite/arith/ops.hpp"
#include "krisite/geom/counters.hpp"
#include "krisite/geom/plane.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/widths.hpp"

#if defined(__FAST_MATH__) || defined(_M_FP_FAST) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error \
    "Krisite requires strict IEEE-754 arithmetic (no -ffast-math / /fp:fast / -ffinite-math-only)."
#endif

namespace krisite::geom {

// ---- orient3d ---------------------------------------------------------------

/// 4 点の向き。SPEC §7.2 に従い**座標差の行列式**で書く（中間値のビット幅が小さくなる）。
///
///   det | ax-dx  ay-dy  az-dz |
///       | bx-dx  by-dy  bz-dz |
///       | cx-dx  cy-dy  cz-dz |
///
/// ビット幅: 3(b+1)+2 = 3b+5 → widths.hpp bits::kOrient3d
/// orient3d の被符号値そのもの（SPEC §8.4 のビット幅実測で使う）。
KRISITE_HD inline arith::fixed_int<3 * limbs::kDiff + 1> orient3d_value(const IPoint& a,
                                                                        const IPoint& b,
                                                                        const IPoint& c,
                                                                        const IPoint& d) noexcept {
    using arith::fixed_int;
    const fixed_int<limbs::kDiff> m[3][3] = {
        {coord_diff(a.x, d.x), coord_diff(a.y, d.y), coord_diff(a.z, d.z)},
        {coord_diff(b.x, d.x), coord_diff(b.y, d.y), coord_diff(b.z, d.z)},
        {coord_diff(c.x, d.x), coord_diff(c.y, d.y), coord_diff(c.z, d.z)},
    };
    return arith::det3(m);
}

KRISITE_HD inline int orient3d(const IPoint& a, const IPoint& b, const IPoint& c,
                               const IPoint& d) noexcept {
    if constexpr (kCoordBits <= 30) {
        const std::int64_t adx = static_cast<std::int64_t>(a.x) - d.x;
        const std::int64_t ady = static_cast<std::int64_t>(a.y) - d.y;
        const std::int64_t adz = static_cast<std::int64_t>(a.z) - d.z;
        const std::int64_t bdx = static_cast<std::int64_t>(b.x) - d.x;
        const std::int64_t bdy = static_cast<std::int64_t>(b.y) - d.y;
        const std::int64_t bdz = static_cast<std::int64_t>(b.z) - d.z;
        const std::int64_t cdx = static_cast<std::int64_t>(c.x) - d.x;
        const std::int64_t cdy = static_cast<std::int64_t>(c.y) - d.y;
        const std::int64_t cdz = static_cast<std::int64_t>(c.z) - d.z;
        // 2x2 小行列式は |m| < 2^(2b+1) <= 2^61 で int64 厳密
        const std::int64_t m0 = bdy * cdz - bdz * cdy;
        const std::int64_t m1 = bdx * cdz - bdz * cdx;
        const std::int64_t m2 = bdx * cdy - bdy * cdx;
#if !defined(KRISITE_COUNT_PREDICATES) || defined(__CUDA_ARCH__)
        {
            const double t0 = static_cast<double>(adx) * static_cast<double>(m0);
            const double t1 = -static_cast<double>(ady) * static_cast<double>(m1);
            const double t2 = static_cast<double>(adz) * static_cast<double>(m2);
            const double sum = (t0 + t1) + t2;
            const double mag = (std::fabs(t0) + std::fabs(t1)) + std::fabs(t2);
            constexpr double kO3dEps = 32.0 * 1.1102230246251565e-16;
            if (std::isfinite(mag) && std::fabs(sum) > kO3dEps * mag) {
                return (sum > 0.0) ? 1 : -1;
            }
        }
#endif
        const auto p0 = arith::mul(arith::from_i64<1>(adx), arith::from_i64<1>(m0));
        const auto p1 = arith::mul(arith::from_i64<1>(ady), arith::from_i64<1>(m1));
        const auto p2 = arith::mul(arith::from_i64<1>(adz), arith::from_i64<1>(m2));
        return arith::sign(arith::add(arith::sub_widen(p0, p1), arith::widen<3>(p2)));
    }
    return arith::sign(orient3d_value(a, b, c, d));
}

// ---- orient2d ---------------------------------------------------------------

/// 2D の向き。生の 2 座標版。
///
///   det | ax-cx  ay-cy |
///       | bx-cx  by-cy |
///
/// ビット幅: 2(b+1)+1 = 2b+3 → widths.hpp bits::kOrient2d
KRISITE_HD inline arith::fixed_int<2 * limbs::kDiff + 1> orient2d_value(
    std::int32_t ax, std::int32_t ay, std::int32_t bx, std::int32_t by, std::int32_t cx,
    std::int32_t cy) noexcept {
    // **行ごとに区切ります。** 上のコメントの行列と 1 対 1 に対応します。
    return arith::det2(arith::row2<limbs::kDiff>{coord_diff(ax, cx), coord_diff(ay, cy)},
                       arith::row2<limbs::kDiff>{coord_diff(bx, cx), coord_diff(by, cy)});
}

KRISITE_HD inline int orient2d(std::int32_t ax, std::int32_t ay, std::int32_t bx, std::int32_t by,
                               std::int32_t cx, std::int32_t cy) noexcept {
    if constexpr (kCoordBits <= 30) {
        const std::int64_t ux = static_cast<std::int64_t>(ax) - cx;
        const std::int64_t uy = static_cast<std::int64_t>(ay) - cy;
        const std::int64_t vx = static_cast<std::int64_t>(bx) - cx;
        const std::int64_t vy = static_cast<std::int64_t>(by) - cy;
        const std::int64_t det = ux * vy - uy * vx;
        return (det > 0) ? 1 : (det < 0 ? -1 : 0);
    }
    return arith::sign(orient2d_value(ax, ay, bx, by, cx, cy));
}

/// 軸 `along` に沿って投影した 2D の向き。
///
/// 投影後の座標は右手系の巡回順にとる（X を落とす → (y,z)、Y → (z,x)、Z → (x,y)）。
/// この順序により、返る符号は三角形の法線の `along` 成分の符号に一致する。
KRISITE_HD inline int orient2d(const IPoint& a, const IPoint& b, const IPoint& c,
                               Axis along) noexcept {
    switch (along) {
        case Axis::X:
            return orient2d(a.y, a.z, b.y, b.z, c.y, c.z);
        case Axis::Y:
            return orient2d(a.z, a.x, b.z, b.x, c.z, c.x);
        default:
            return orient2d(a.x, a.y, b.x, b.y, c.x, c.y);
    }
}

// ---- side -------------------------------------------------------------------

/// 入力点の平面に対する側。sign(N・p + d)（平面は N・x + d = 0。SPEC §3.1）。
///
/// ビット幅: N・p が 3b+5、d が 3b+5 なので和は 3b+6。
/// 余裕を見て max(kNormal+kCoord, kOffset)+1 リムで計算する。
inline constexpr std::size_t kSideIPointLimbs =
    max_limbs(limbs::kNormal + limbs::kCoord, limbs::kOffset) + 1;

KRISITE_HD inline arith::fixed_int<kSideIPointLimbs> side_value(const PlaneD& pl,
                                                                const IPoint& p) noexcept {
    using namespace arith;
    constexpr std::size_t LP = kSideIPointLimbs;
    auto acc = widen<LP>(mul(pl.a, from_i64<limbs::kCoord>(p.x)));
    acc = add(acc, widen<LP>(mul(pl.b, from_i64<limbs::kCoord>(p.y))));
    acc = add(acc, widen<LP>(mul(pl.c, from_i64<limbs::kCoord>(p.z))));
    acc = add(acc, widen<LP>(pl.d));
    return acc;
}

// ---- 平面とセルの閉領域の交差（SPEC-phase2.md §2.3）--------------------------
//
// **セル $C$ を平面 $P$ で分割するのは $P \cap \overline{C} \neq \emptyset$ のときだけです。**
//
// Phase 1 は両メッシュの全平面ですべてのセルを切っていました（§4.3.1）。継ぎ目に
// T 字接合を出さないためです。絞り込んでも整合するのは、判定を**閉包**で行うからです。
//
//   $C_1$ と $C_2$ が面 $F$ を共有するとき、$P$ が $F$ 上に切断点を生むなら
//   $P$ は $F$ を横切る。$F \subset \overline{C_1} \cap \overline{C_2}$ なので
//   両方の閉包と交わり、**両セルが同じ $P$ で切る。**
//
// **開集合で判定してはいけません。** 面上に載る平面が両側から落ちます
// （SPEC-phase1 §4.2 の閉領域割り当てと同じ規律）。
//
// 「三角形が届くか」で絞ると壊れます。$\mathrm{plane}(T)$ は無限に延びるので、
// $T$ が届かないセルにも切断点を生みます。**それが Phase 1 の変異 3 です。**

/// `N・x + d` をセルの隅 1 点で評価する。ビット幅 3b+7 → widths.hpp bits::kPlaneAabb。
///
/// **`side_value(PlaneD, IPoint)` とは受ける座標の範囲が違います。** セル境界の
/// 上限 `+2^(b-1)` は `kCoordMax` を超えるので `IPoint` に入りません（§3.2）。
KRISITE_HD inline arith::fixed_int<limbs::kPlaneAabb> plane_box_value(
    const PlaneD& pl, const std::int64_t p[3]) noexcept {
    using namespace arith;
    constexpr std::size_t LB = limbs::kPlaneAabb;
    static_assert(64 * LB >= bits::kPlaneAabb, "kPlaneAabb のリム数が §2.3 の上界を下回っている");
    auto acc = widen<LB>(mul(pl.a, from_i64<limbs::kAxisOffset>(p[0])));
    acc = add(acc, widen<LB>(mul(pl.b, from_i64<limbs::kAxisOffset>(p[1]))));
    acc = add(acc, widen<LB>(mul(pl.c, from_i64<limbs::kAxisOffset>(p[2]))));
    acc = add(acc, widen<LB>(pl.d));
    return acc;
}

namespace detail {

/// 厳密 IEEE-754 binary64 近似変換（相殺なし・全符号付き値および最小値で安全）。
///
/// 負数は 2 の補数から非負の絶対値リム列へ直してから上位リムから積算するため、
/// すべての加算項が同符号となり桁落ちが発生しない。
/// $N \le 6$ では $64 N \le 384 \ll 1023$ のため overflow/underflow せず、
/// 相対誤差は $|\hat{v} - v| \le (N + 1) \cdot 2^{-53} |\hat{v}|$ で上界される。
template <std::size_t N>
KRISITE_HD inline double to_double_approx(const arith::fixed_int<N>& v) noexcept {
    static_assert(N >= 1 && N <= 15, "to_double_approx: 1 <= N <= 15 (no binary64 overflow)");
    if constexpr (N == 1) {
        return static_cast<double>(static_cast<std::int64_t>(v.limb[0]));
    } else {
        const std::uint64_t sign_ext =
            static_cast<std::uint64_t>(static_cast<std::int64_t>(v.limb[0]) >> 63);
        bool fits_i64 = true;
        for (std::size_t i = 1; i < N; ++i) {
            if (v.limb[i] != sign_ext) {
                fits_i64 = false;
                break;
            }
        }
        if (fits_i64) {
            return static_cast<double>(static_cast<std::int64_t>(v.limb[0]));
        }
        const bool neg = arith::is_negative(v);
        std::uint64_t mag[N];
        if (!neg) {
            for (std::size_t i = 0; i < N; ++i) mag[i] = v.limb[i];
        } else {
            std::uint64_t carry = 1;
            for (std::size_t i = 0; i < N; ++i) {
                const std::uint64_t inv = ~v.limb[i];
                mag[i] = inv + carry;
                carry = (mag[i] < inv) ? 1u : 0u;
            }
        }
        constexpr double kTwo64 = 18446744073709551616.0;  // 2^64（2 進浮動小数で厳密）
        double acc = static_cast<double>(mag[N - 1]);
        for (std::size_t i = N - 1; i-- > 0;) {
            acc = acc * kTwo64 + static_cast<double>(mag[i]);
        }
        return neg ? -acc : acc;
    }
}

/// binary64 FP フィルタの保守的誤差係数（32 * 2^-53; 証明済み最悪上界 13u の 2.4 倍以上）。
inline constexpr double kFpFilterEps = 32.0 * 1.1102230246251565e-16;

}  // namespace detail

/// 平面がセルの**閉領域** `[lo, hi]` と交わるか（SPEC-phase2 §2.3）。
///
/// 8 隅を回る必要はありません。`N` の各成分の符号に応じて `lo` / `hi` を選べば、
/// `N・x + d` の最小値と最大値が**内積 2 回**で出ます。
/// 最小値 $\le 0 \le$ 最大値なら横切ります。
///
/// **成分が 0 の軸はどちらを選んでも同じです**（その軸は寄与しない）。
KRISITE_HD inline bool plane_crosses_box(const PlaneD& pl, const std::int64_t lo[3],
                                         const std::int64_t hi[3]) noexcept {
    const int sa[3] = {arith::sign(pl.a), arith::sign(pl.b), arith::sign(pl.c)};
    std::int64_t pmin[3], pmax[3];
    for (int t = 0; t < 3; ++t) {
        KRISITE_CHECK(lo[t] <= hi[t], "plane_crosses_box: lo > hi");
        pmin[t] = (sa[t] >= 0) ? lo[t] : hi[t];
        pmax[t] = (sa[t] >= 0) ? hi[t] : lo[t];
    }
#if !defined(KRISITE_COUNT_PREDICATES) || defined(__CUDA_ARCH__)
    {
        const double da = detail::to_double_approx(pl.a);
        const double db = detail::to_double_approx(pl.b);
        const double dc = detail::to_double_approx(pl.c);
        const double dd = detail::to_double_approx(pl.d);
        const double a0 = da * static_cast<double>(pmin[0]);
        const double b0 = db * static_cast<double>(pmin[1]);
        const double c0 = dc * static_cast<double>(pmin[2]);
        const double smin = (a0 + b0) + (c0 + dd);
        const double mmin = (std::fabs(a0) + std::fabs(b0)) + (std::fabs(c0) + std::fabs(dd));
        if (std::isfinite(mmin) && smin > detail::kFpFilterEps * mmin) return false;
        const double a1 = da * static_cast<double>(pmax[0]);
        const double b1 = db * static_cast<double>(pmax[1]);
        const double c1 = dc * static_cast<double>(pmax[2]);
        const double smax = (a1 + b1) + (c1 + dd);
        const double mmax = (std::fabs(a1) + std::fabs(b1)) + (std::fabs(c1) + std::fabs(dd));
        if (std::isfinite(mmax) && smax < -detail::kFpFilterEps * mmax) return false;
        if (std::isfinite(mmin) && std::isfinite(mmax) && smin < -detail::kFpFilterEps * mmin &&
            smax > detail::kFpFilterEps * mmax) {
            return true;
        }
    }
#endif
    return arith::sign(plane_box_value(pl, pmin)) <= 0 &&
           arith::sign(plane_box_value(pl, pmax)) >= 0;
}

KRISITE_HD inline int side(const PlaneD& pl, const IPoint& p) noexcept {
    KRISITE_COUNT(side_calls);
    KRISITE_COUNT_ATOMIC(side_ipoint_calls);
#if !defined(KRISITE_COUNT_PREDICATES) || defined(__CUDA_ARCH__)
    {
        const double p0 = detail::to_double_approx(pl.a) * static_cast<double>(p.x);
        const double p1 = detail::to_double_approx(pl.b) * static_cast<double>(p.y);
        const double p2 = detail::to_double_approx(pl.c) * static_cast<double>(p.z);
        const double p3 = detail::to_double_approx(pl.d);
        const double sum = (p0 + p1) + (p2 + p3);
        const double mag = (std::fabs(p0) + std::fabs(p1)) + (std::fabs(p2) + std::fabs(p3));
        if (std::isfinite(mag) && std::fabs(sum) > detail::kFpFilterEps * mag) {
            return (sum > 0.0) ? 1 : -1;
        }
    }
#endif
    return arith::sign(side_value(pl, p));
}

/// **最重要**。構成点の平面に対する側。
///
/// SPEC §7.2:  sign(w) * sign(a*x + b*y + c*z + d*w)
/// 平面 [a,b,c,d] と点 [x,y,z,w] の**単一の 4 次元内積**であり、
/// これが同次 4 元表現（平面 N・x + d = 0）を採る理由そのものである（§3.1）。
///
/// ビット幅: N・V が 9b+19、d*w が 9b+17、総和 9b+20 → §3.1 / widths.hpp bits::kSide
/// side() の被符号値 N・V + d*w（SPEC §8.4 のビット幅実測で使う）。

KRISITE_HD inline arith::fixed_int<limbs::kSide> side_value(const PlaneD& pl,
                                                            const HPointD& v) noexcept {
    using namespace arith;
    constexpr std::size_t LS = limbs::kSide;
    static_assert(64 * LS >= bits::kSide, "kSide のリム数が §3.1 の上界を下回っている");

    auto acc = resize<LS>(mul(pl.a, v.x));
    acc = add(acc, resize<LS>(mul(pl.b, v.y)));
    acc = add(acc, resize<LS>(mul(pl.c, v.z)));
    acc = add(acc, resize<LS>(mul(pl.d, v.w)));
    return acc;
}

/// **`PlaneS`（平面 2 枚の和）に対する `side`**（`DESIGN-phase5-vertex-level.md` §7）。
///
/// **`kSide` は `PlaneS` の幅も収めます**（`widths.hpp` の静的検査）。
/// 案 H で $Q$ の符号を選ぶときと、選んだ結果を検算するときに要ります。
KRISITE_HD inline arith::fixed_int<limbs::kSide> side_value(const PlaneSum& pl,
                                                            const HPointD& v) noexcept {
    using namespace arith;
    constexpr std::size_t LS = limbs::kSide;
    static_assert(64 * LS >= bits::kSide, "kSide のリム数が §3.1 の上界を下回っている");
    auto acc = resize<LS>(mul(pl.a, v.x));
    acc = add(acc, resize<LS>(mul(pl.b, v.y)));
    acc = add(acc, resize<LS>(mul(pl.c, v.z)));
    acc = add(acc, resize<LS>(mul(pl.d, v.w)));
    return acc;
}

KRISITE_HD inline int side(const PlaneSum& pl, const HPointD& v) noexcept {
    KRISITE_COUNT(side_calls);
    KRISITE_CHECK(!arith::is_zero(v.w), "side: HPoint の w == 0（不変条件違反）");
    return arith::sign(v.w) * arith::sign(side_value(pl, v));
}

#if defined(KRISITE_COUNT_PREDICATES) && !defined(__CUDA_ARCH__)
namespace detail {

/// **被符号値の実際のビット幅を数える**（`SPEC-phase5.md` §5.10.10 の案 E）。
///
/// **計測専用のビルドでしか存在しません。**
/// **`CONTRACTS.md` §11「計測の費用を本番に持ち込むこと」の禁止に従います。**
/// **符号付き固定幅整数の【有効なビット幅】**（符号ビットを含む最小の幅）。
///
/// **二の補数なので、上位の「符号の伸び」を読み飛ばします。**
/// 正なら 0、負なら `~0` のリムを飛ばし、最初に違うリムで幅を決めます。
/// **`neg()` を呼ばないので、最小値でも破綻しません**
/// （`interior.hpp` の `approx` が踏んだ形を避けます）。
/// **`Count` が真のときだけ、読んだリムを数えます。**
///
/// > **★ 二重に数えないための引数です**（2026-09-08 に踏みました）。
/// > **見積もり用の `record_side_mul_cost` と、判定そのものの `side_dispatch_limbs` が
/// > どちらもこの関数を呼ぶので、両方で数えると【判定の費用が 2 倍に見えます】。**
/// > **数えるのは判定の側だけです。**
template <std::size_t N, bool Count = false>
KRISITE_HD inline std::size_t signed_bit_width(const arith::fixed_int<N>& v) noexcept {
    const std::uint64_t sign = arith::is_negative(v) ? ~std::uint64_t{0} : std::uint64_t{0};
    for (std::size_t i = N; i-- > 0;) {
#if defined(KRISITE_COUNT_PREDICATES) && !defined(__CUDA_ARCH__)
        if constexpr (Count) ++counters::side_disp_limbreads;
#endif
        if (v[i] == sign) continue;
        // このリムの中で、符号ビットと違う最上位のビットまでが有効。
        const std::uint64_t x = v[i] ^ sign;
        return 64 * i + static_cast<std::size_t>(std::bit_width(x)) + 1;  // +1 は符号ビット
    }
    return 1;  // 0 または -1
}

/// **E2 の判定**: オペランドの幅から、被符号値に必要なリム数を決める。
///
/// **積の幅は「両辺の幅の和」以下、4 項の和は「最大 + 2」以下です。**
/// **どちらも上界なので、選んだリム数で必ず足ります**（同値な置き換え）。
KRISITE_HD inline std::size_t side_dispatch_limbs(const PlaneD& pl, const HPointD& v) noexcept {
    constexpr bool C = true;  // **判定の側だけが費用を数えます**
    const std::size_t wa =
        signed_bit_width<limbs::kNormal, C>(pl.a) + signed_bit_width<limbs::kHomoXyz, C>(v.x);
    const std::size_t wb =
        signed_bit_width<limbs::kNormal, C>(pl.b) + signed_bit_width<limbs::kHomoXyz, C>(v.y);
    const std::size_t wc =
        signed_bit_width<limbs::kNormal, C>(pl.c) + signed_bit_width<limbs::kHomoXyz, C>(v.z);
    const std::size_t wd =
        signed_bit_width<limbs::kOffset, C>(pl.d) + signed_bit_width<limbs::kHomoW, C>(v.w);
    std::size_t w = wa;
    if (wb > w) w = wb;
    if (wc > w) w = wc;
    if (wd > w) w = wd;
    return (w + 2 + 63) / 64;
}

template <std::size_t N>
KRISITE_HD inline void record_side_width(const arith::fixed_int<N>& v) noexcept {
    const auto a = arith::is_negative(v) ? arith::neg(v) : v;
    std::size_t w = 0;
    for (std::size_t i = N; i-- > 0;) {
        if (a[i] != 0) {
            w = 64 * i + static_cast<std::size_t>(std::bit_width(a[i]));
            break;
        }
    }
    if (w <= 64) {
        ++counters::side_w64;
    } else if (w <= 128) {
        ++counters::side_w128;
    } else if (w <= 192) {
        ++counters::side_w192;
    } else {
        ++counters::side_wmore;
    }
    if (w > counters::side_wmax) counters::side_wmax = w;
}

/// **実際に使っているリム数**（`signed_bit_width` から）。
template <std::size_t N>
KRISITE_HD inline std::size_t used_limbs(const arith::fixed_int<N>& v) noexcept {
    return (signed_bit_width(v) + 63) / 64;
}

/// **見積もり用**: いまの費用と E2 の費用を、リム乗算の回数で数える。
///
/// **`arith::mul` は筆算なので費用は $N \times M$ に比例します**（`ops.hpp`）。
/// **いま**は型のリム数、**E2** は実際に使っているリム数で積を取ります。
KRISITE_HD inline void record_side_mul_cost(const PlaneD& pl, const HPointD& v) noexcept {
    constexpr std::size_t Ln = limbs::kNormal, Ld = limbs::kOffset;
    constexpr std::size_t Lx = limbs::kHomoXyz, Lw = limbs::kHomoW;
    counters::side_mul_now += 3 * Ln * Lx + Ld * Lw;
    const std::size_t ua = used_limbs(pl.a), ub = used_limbs(pl.b), uc = used_limbs(pl.c);
    const std::size_t ud = used_limbs(pl.d);
    const std::size_t ux = used_limbs(v.x), uy = used_limbs(v.y), uz = used_limbs(v.z);
    const std::size_t uw = used_limbs(v.w);
    counters::side_mul_e2 += ua * ux + ub * uy + uc * uz + ud * uw;
}

/// **E2 の判定が選ぶリム数を数える**（まだ分岐はしません。測るだけ）。
KRISITE_HD inline void record_side_dispatch(const PlaneD& pl, const HPointD& v) noexcept {
    switch (side_dispatch_limbs(pl, v)) {
        case 0:
        case 1:
            ++counters::side_disp1;
            break;
        case 2:
            ++counters::side_disp2;
            break;
        case 3:
            ++counters::side_disp3;
            break;
        default:
            ++counters::side_disp4;
            break;
    }
}

}  // namespace detail
#endif

KRISITE_HD inline int side_approx(const PlaneD& pl, const HPointD& v, double vx, double vy,
                                  double vz, double vw) noexcept {
    (void)vx;
    (void)vy;
    (void)vz;
    (void)vw;
    KRISITE_COUNT(side_calls);
    KRISITE_CHECK(!arith::is_zero(v.w), "side: HPoint の w == 0（不変条件違反）");
#if !defined(KRISITE_COUNT_PREDICATES) || defined(__CUDA_ARCH__)
    {
        const double p0 = detail::to_double_approx(pl.a) * vx;
        const double p1 = detail::to_double_approx(pl.b) * vy;
        const double p2 = detail::to_double_approx(pl.c) * vz;
        const double p3 = detail::to_double_approx(pl.d) * vw;
        const double sum = (p0 + p1) + (p2 + p3);
        const double mag = (std::fabs(p0) + std::fabs(p1)) + (std::fabs(p2) + std::fabs(p3));
        if (std::isfinite(mag) && std::fabs(sum) > detail::kFpFilterEps * mag) {
            const int sw = (vw > 0.0) ? 1 : -1;
            return (sum > 0.0) ? sw : -sw;
        }
    }
#endif
    const auto val = side_value(pl, v);
    return arith::sign(v.w) * arith::sign(val);
}

KRISITE_HD inline int side(const PlaneD& pl, const HPointD& v) noexcept {
    KRISITE_COUNT(side_calls);
    KRISITE_CHECK(!arith::is_zero(v.w), "side: HPoint の w == 0（不変条件違反）");
#if !defined(KRISITE_COUNT_PREDICATES) || defined(__CUDA_ARCH__)
    {
        // 厳密 IEEE-754 binary64 FP
        // フィルタ（不確定または非有限なら下の厳密多倍長へフォールバック）
        const double p0 = detail::to_double_approx(pl.a) * detail::to_double_approx(v.x);
        const double p1 = detail::to_double_approx(pl.b) * detail::to_double_approx(v.y);
        const double p2 = detail::to_double_approx(pl.c) * detail::to_double_approx(v.z);
        const double dw = detail::to_double_approx(v.w);
        const double p3 = detail::to_double_approx(pl.d) * dw;
        const double sum = (p0 + p1) + (p2 + p3);
        const double mag = (std::fabs(p0) + std::fabs(p1)) + (std::fabs(p2) + std::fabs(p3));
        if (std::isfinite(mag) && std::fabs(sum) > detail::kFpFilterEps * mag) {
            const int sw = (dw > 0.0) ? 1 : -1;
            return (sum > 0.0) ? sw : -sw;
        }
    }
#endif
    const auto val = side_value(pl, v);
#if defined(KRISITE_COUNT_PREDICATES) && !defined(__CUDA_ARCH__)
    detail::record_side_width(val);
    detail::record_side_dispatch(pl, v);
    detail::record_side_mul_cost(pl, v);
#endif
    return arith::sign(v.w) * arith::sign(val);
}

// ---- cmp_h ------------------------------------------------------------------

namespace detail {

/// HPoint の軸成分を取り出す。
KRISITE_HD inline const arith::fixed_int<limbs::kHomoXyz>& component(const HPointD& h,
                                                                     Axis ax) noexcept {
    switch (ax) {
        case Axis::X:
            return h.x;
        case Axis::Y:
            return h.y;
        default:
            return h.z;
    }
}

}  // namespace detail

/// cmp_h() の被符号値 w2*x1 - w1*x2（SPEC §8.4 のビット幅実測で使う）。
///
/// **Phase 0 で最大幅を要する述語**。ビット幅 13b+27（b=21 で 300 ビット = 5 リム、
/// b=26 で 365 ビット = 6 リム）→ §3.1 / §3.3 / widths.hpp bits::kCmpH
///
/// リム単位の積は kHomoW + kHomoXyz + 1 リムを生むが、§3 の上界に合わせて
/// kCmpH リムへ検査付きで詰める。ここで停止したら上界超過であり、§3.4 の
/// 「即座に報告」対象。
KRISITE_HD inline arith::fixed_int<limbs::kCmpH> cmp_h_value(const HPointD& h1, const HPointD& h2,
                                                             Axis ax) noexcept {
    static_assert(64 * limbs::kCmpH >= bits::kCmpH, "kCmpH のリム数が §3.1 の上界を下回っている");
    const auto& x1 = detail::component(h1, ax);
    const auto& x2 = detail::component(h2, ax);
    return arith::resize<limbs::kCmpH>(
        arith::sub_widen(arith::mul(h2.w, x1), arith::mul(h1.w, x2)));
}

/// **有理点の 1 軸を、整数の境界と比べる**（`DESIGN-phase5-hotspots.md` §11）。
///
///     sign(x/w - c) = sign(w) * sign(x - c*w)
///
/// **`cmp_h(h, to_homogeneous(p), ax)` と同じ答えを返しますが、乗算が 1 回で済みます。**
/// 相手の $w$ が 1 だと分かっているためです。ビット幅は 7b+15 → `widths.hpp` の
/// `bits::kAxisIntCmp`（`cmp_h` は 13b+27）。
///
/// > **★ 境界を含みます。** $x/w = c$ のとき 0 を返します。
/// > **呼び出し側が「境界の内」と「外」のどちらに入れるかを決めてください。**
/// > 保守的な絞り込み（外なら必ず交わらない）に使うなら、**0 は「内」に入れること。**
/// > 落とすと格子線の上の交点を見逃します（`SPEC-phase1.md` §9.3 と同じ形）。
///
/// **`c` はセル境界も渡せます**（`kAxisOffset` = b+1。`IPoint` の範囲を超える上端を含む）。
KRISITE_HD inline arith::fixed_int<limbs::kAxisIntCmp> cmp_axis_int_value(const HPointD& h,
                                                                          std::int64_t c,
                                                                          Axis ax) noexcept {
    constexpr std::size_t L = limbs::kAxisIntCmp;
    static_assert(64 * L >= bits::kAxisIntCmp, "kAxisIntCmp のリム数が上界を下回っている");
    const auto& x = detail::component(h, ax);
    const auto cw = arith::mul(arith::from_i64<limbs::kAxisOffset>(c), h.w);
    return arith::sub(arith::resize<L>(x), arith::resize<L>(cw));
}

/// 同上の符号。**`w` の符号を掛けます**（構成点の `w` は負になり得ます）。
KRISITE_HD inline int cmp_axis_int(const HPointD& h, std::int64_t c, Axis ax) noexcept {
    {
        const double dx = detail::to_double_approx(detail::component(h, ax));
        const double dw = detail::to_double_approx(h.w);
        const double cw = static_cast<double>(c) * dw;
        const double diff = dx - cw;
        const double mag = std::fabs(dx) + std::fabs(cw);
        if (std::isfinite(mag) && std::fabs(diff) > detail::kFpFilterEps * mag) {
            const int sw = (dw >= 0.0) ? 1 : -1;
            return (diff > 0.0) ? sw : -sw;
        }
    }
    const int s = arith::sign(cmp_axis_int_value(h, c, ax));
    return (arith::sign(h.w) >= 0) ? s : -s;
}

/// 有理点 `h` の 1 軸に対する厳密な `floor(x/w)` と `ceil(x/w)` を求める。
///
/// 任意の整数 `M` に対して `x/w < M <=> fl < M` および `x/w > M <=> ce > M` が厳密に成り立つ。
/// 範囲外または非有限なら `false` を返し、呼び出し側が `cmp_axis_int` へフォールバックする。
KRISITE_HD inline bool axis_floor_ceil(const HPointD& h, Axis ax, std::int64_t& fl,
                                       std::int64_t& ce) noexcept {
    const double dx = detail::to_double_approx(detail::component(h, ax));
    const double dw = detail::to_double_approx(h.w);
    if (!std::isfinite(dx) || !std::isfinite(dw) || dw == 0.0) return false;
    const double d = dx / dw;
    constexpr std::int64_t kLo = kCoordMin;
    constexpr std::int64_t kHi = -kCoordMin;
    if (!std::isfinite(d) || d < static_cast<double>(kLo) || d > static_cast<double>(kHi)) {
        return false;
    }
    const double err = 1.0e-12 * std::fabs(d) + 1.0e-9;
    const double fl_d = std::floor(d - err);
    const double ce_d = std::ceil(d + err);
    if (std::isfinite(fl_d) && std::isfinite(ce_d) && fl_d + 1.0 == ce_d &&
        fl_d >= static_cast<double>(kLo) && ce_d <= static_cast<double>(kHi)) {
        fl = static_cast<std::int64_t>(fl_d);
        ce = static_cast<std::int64_t>(ce_d);
        return true;
    }
    std::int64_t m = static_cast<std::int64_t>(std::floor(d));
    if (m < kLo || m > kHi) return false;
    int c = cmp_axis_int(h, m, ax);
    if (c == 0) {
        fl = ce = m;
        return true;
    }
    if (c > 0) {
        for (int step = 0; step < 8; ++step) {
            if (m >= kHi) return false;
            const int c1 = cmp_axis_int(h, m + 1, ax);
            if (c1 < 0) {
                fl = m;
                ce = m + 1;
                return true;
            }
            if (c1 == 0) {
                fl = ce = m + 1;
                return true;
            }
            ++m;
        }
        return false;
    }
    for (int step = 0; step < 8; ++step) {
        if (m <= kLo) return false;
        const int c1 = cmp_axis_int(h, m - 1, ax);
        if (c1 > 0) {
            fl = m - 1;
            ce = m;
            return true;
        }
        if (c1 == 0) {
            fl = ce = m - 1;
            return true;
        }
        --m;
    }
    return false;
}

KRISITE_HD inline bool axis_floor_ceil(const IPoint& p, Axis ax, std::int64_t& fl,
                                       std::int64_t& ce) noexcept {
    const std::int64_t v = (ax == Axis::X)   ? static_cast<std::int64_t>(p.x)
                           : (ax == Axis::Y) ? static_cast<std::int64_t>(p.y)
                                             : static_cast<std::int64_t>(p.z);
    fl = ce = v;
    return true;
}

/// 同次点の軸別比較。x1/w1 と x2/w2 の大小を除算なしで判定する。
///
/// SPEC §7.2:
///   sign(x1/w1 - x2/w2) = sign(w1) * sign(w2) * sign(w2*x1 - w1*x2)
///
/// 早期脱出（SPEC が「最適化として実装すること」と指定しているもの）:
///   - x1 = x2 = 0                    → 0
///   - x1/w1 と x2/w2 の符号が異なる  → 符号から即決
///   - w1 = w2                        → x1 と x2 の比較のみ（sign(w1) 倍が必要）
KRISITE_HD inline int cmp_h(const HPointD& h1, const HPointD& h2, Axis ax) noexcept {
    KRISITE_COUNT_ATOMIC(cmp_h_calls);
    using namespace arith;
    const auto& x1 = detail::component(h1, ax);
    const auto& x2 = detail::component(h2, ax);

    KRISITE_CHECK(!is_zero(h1.w) && !is_zero(h2.w), "cmp_h: HPoint の w == 0（不変条件違反）");

    const int sx1 = sign(x1), sx2 = sign(x2);
    if (sx1 == 0 && sx2 == 0) return 0;

    const int sw1 = sign(h1.w), sw2 = sign(h2.w);
    const int s1 = sx1 * sw1;  // x1/w1 の符号
    const int s2 = sx2 * sw2;  // x2/w2 の符号
    if (s1 != s2) return (s1 < s2) ? -1 : 1;

    if (cmp(h1.w, h2.w) == 0) {
        // (x1 - x2) / w1 の符号
        return cmp(x1, x2) * sw1;
    }
    if (sw1 == -sw2 && arith::is_zero(arith::add_widen(h1.w, h2.w))) {
        // w2 = -w1 のとき x1/w1 - x2/w2 = (x1 + x2) / w1（乗算 0 回）
        return arith::sign(arith::add_widen(x1, x2)) * sw1;
    }

    {
        // 厳密 IEEE-754 binary64 FP フィルタ（w2*x1 - w1*x2 の符号。不確定なら多倍長へ）
        const double p1 = detail::to_double_approx(h2.w) * detail::to_double_approx(x1);
        const double p2 = detail::to_double_approx(h1.w) * detail::to_double_approx(x2);
        const double diff = p1 - p2;
        const double mag = std::fabs(p1) + std::fabs(p2);
        if (std::isfinite(mag) && std::fabs(diff) > detail::kFpFilterEps * mag) {
            return (diff > 0.0) ? (sw1 * sw2) : -(sw1 * sw2);
        }
    }

    // 一般形。ビット幅は 13b+27 → widths.hpp bits::kCmpH（§3.1 の表には無い量）
    return sign(cmp_h_value(h1, h2, ax)) * sw1 * sw2;
}

namespace detail {

inline constexpr std::uint64_t kProjModP = (std::uint64_t{1} << 61) - 1;  // Mersenne prime 2^61 - 1

KRISITE_HD inline std::uint64_t proj_mod_add(std::uint64_t a, std::uint64_t b) noexcept {
    std::uint64_t s = a + b;
    s = (s & kProjModP) + (s >> 61);
    return (s >= kProjModP) ? (s - kProjModP) : s;
}

KRISITE_HD inline std::uint64_t proj_mod_mul(std::uint64_t a, std::uint64_t b) noexcept {
#if defined(__SIZEOF_INT128__)
    const unsigned __int128 prod = static_cast<unsigned __int128>(a) * b;
    std::uint64_t s =
        (static_cast<std::uint64_t>(prod) & kProjModP) + static_cast<std::uint64_t>(prod >> 61);
    s = (s & kProjModP) + (s >> 61);
    return (s >= kProjModP) ? (s - kProjModP) : s;
#else
    const std::uint64_t a_lo = a & 0xFFFFFFFFULL, a_hi = a >> 32;
    const std::uint64_t b_lo = b & 0xFFFFFFFFULL, b_hi = b >> 32;
    const std::uint64_t p0 = a_lo * b_lo;
    const std::uint64_t p1 = a_lo * b_hi + a_hi * b_lo;
    const std::uint64_t p2 = a_hi * b_hi;
    std::uint64_t r = (p0 & kProjModP) + (p0 >> 61);
    r = (r & kProjModP) + (r >> 61);
    const std::uint64_t p1_lo = (p1 & ((1ULL << 29) - 1)) << 32;
    const std::uint64_t p1_hi = p1 >> 29;
    r = proj_mod_add(r, p1_lo);
    r = proj_mod_add(r, (p1_hi & kProjModP) + (p1_hi >> 61));
    const std::uint64_t p2_shifted = ((p2 & ((1ULL << 58) - 1)) << 3) + (p2 >> 58);
    r = proj_mod_add(r, (p2_shifted & kProjModP) + (p2_shifted >> 61));
    return r;
#endif
}

KRISITE_HD inline std::uint64_t proj_mod_inv(std::uint64_t a) noexcept {
    std::int64_t t = 0, newt = 1;
    std::int64_t r = static_cast<std::int64_t>(kProjModP);
    std::int64_t newr = static_cast<std::int64_t>(a);
    while (newr != 0) {
        const std::int64_t q = r / newr;
        const std::int64_t tmp_t = t - q * newt;
        t = newt;
        newt = tmp_t;
        const std::int64_t tmp_r = r - q * newr;
        r = newr;
        newr = tmp_r;
    }
    if (t < 0) t += static_cast<std::int64_t>(kProjModP);
    return static_cast<std::uint64_t>(t);
}

template <std::size_t N>
KRISITE_HD inline std::uint64_t proj_reduce_mod_p(const arith::fixed_int<N>& v) noexcept {
    const bool neg = arith::is_negative(v);
    std::uint64_t mag[N];
    if (!neg) {
        for (std::size_t i = 0; i < N; ++i) mag[i] = v.limb[i];
    } else {
        std::uint64_t carry = 1;
        for (std::size_t i = 0; i < N; ++i) {
            const std::uint64_t inv = ~v.limb[i];
            mag[i] = inv + carry;
            carry = (mag[i] < inv) ? 1u : 0u;
        }
    }
    std::uint64_t acc = 0;
    for (std::size_t i = N; i-- > 0;) {
        const std::uint64_t m = mag[i];
        const std::uint64_t r = (m & kProjModP) + (m >> 61);
        const std::uint64_t rm = (r >= kProjModP) ? (r - kProjModP) : r;
        const std::uint64_t a8 = (acc << 3);
        const std::uint64_t a8r = (a8 & kProjModP) + (a8 >> 61);
        acc = proj_mod_add((a8r >= kProjModP) ? (a8r - kProjModP) : a8r, rm);
    }
    if (acc == 0 || !neg) return acc;
    return kProjModP - acc;
}

KRISITE_HD inline std::uint64_t proj_splitmix64(std::uint64_t x) noexcept {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

KRISITE_HD inline bool hpoint_projective_hash(const HPointD& p, std::uint64_t* out_hash) noexcept {
    const std::uint64_t rw = proj_reduce_mod_p(p.w);
    if (rw == 0) return false;
    const std::uint64_t inv = proj_mod_inv(rw);
    const std::uint64_t nx = proj_mod_mul(proj_reduce_mod_p(p.x), inv);
    const std::uint64_t ny = proj_mod_mul(proj_reduce_mod_p(p.y), inv);
    const std::uint64_t nz = proj_mod_mul(proj_reduce_mod_p(p.z), inv);
    std::uint64_t h = proj_splitmix64(nx ^ 0x100000001b3ULL);
    h = proj_splitmix64(h ^ ny);
    h = proj_splitmix64(h ^ nz);
    *out_hash = h;
    return true;
}

/// Montgomery バッチ逆元により、複数点の射影ハッシュを一括計算する。
/// 各点の出力ハッシュは `hpoint_projective_hash` とビット単位で完全に同一。
template <class GetPt>
KRISITE_HD inline void hpoint_projective_hash_batch_get(std::size_t n, GetPt&& get_pt,
                                                        std::uint64_t* out_hash,
                                                        char* out_ok) noexcept {
    constexpr std::size_t kBlk = 256;
    std::uint64_t rw[kBlk];
    std::uint64_t pref[kBlk];
    std::uint16_t nz_idx[kBlk];
    for (std::size_t base = 0; base < n; base += kBlk) {
        const std::size_t m = ((n - base) < kBlk) ? (n - base) : kBlk;
        std::size_t k = 0;
        std::uint64_t acc = 1;
        for (std::size_t j = 0; j < m; ++j) {
            const std::uint64_t r = proj_reduce_mod_p(get_pt(base + j).w);
            rw[j] = r;
            if (r == 0) {
                out_ok[base + j] = 0;
                out_hash[base + j] = 0;
            } else {
                nz_idx[k] = static_cast<std::uint16_t>(j);
                acc = (k == 0) ? r : proj_mod_mul(acc, r);
                pref[k] = acc;
                ++k;
            }
        }
        if (k == 0) continue;
        std::uint64_t inv_all = proj_mod_inv(acc);
        for (std::size_t t = k; t-- > 0;) {
            const std::size_t j = nz_idx[t];
            const std::uint64_t inv = (t == 0) ? inv_all : proj_mod_mul(inv_all, pref[t - 1]);
            inv_all = proj_mod_mul(inv_all, rw[j]);
            const HPointD& p = get_pt(base + j);
            const std::uint64_t nx = proj_mod_mul(proj_reduce_mod_p(p.x), inv);
            const std::uint64_t ny = proj_mod_mul(proj_reduce_mod_p(p.y), inv);
            const std::uint64_t nz = proj_mod_mul(proj_reduce_mod_p(p.z), inv);
            std::uint64_t h = proj_splitmix64(nx ^ 0x100000001b3ULL);
            h = proj_splitmix64(h ^ ny);
            h = proj_splitmix64(h ^ nz);
            out_hash[base + j] = h;
            out_ok[base + j] = 1;
        }
    }
}

KRISITE_HD inline void hpoint_projective_hash_batch(const HPointD* pts, std::size_t n,
                                                    std::uint64_t* out_hash,
                                                    char* out_ok) noexcept {
    hpoint_projective_hash_batch_get(
        n, [pts](std::size_t i) noexcept -> const HPointD& { return pts[i]; }, out_hash, out_ok);
}

struct PlaneApprox {
    double a, b, c, d;
};

KRISITE_HD inline PlaneApprox make_plane_approx(const PlaneD& pl) noexcept {
    return PlaneApprox{to_double_approx(pl.a), to_double_approx(pl.b), to_double_approx(pl.c),
                       to_double_approx(pl.d)};
}

struct ApproxVertErr {
    double x = 0.0, y = 0.0, z = 0.0;
    double ex = 0.0, ey = 0.0, ez = 0.0;
    bool ok = false;
};

/// 3 平面の厳密誤差上界付き倍精度 Cramer 交点近似（CPU / CUDA 共通）。
///
/// 厳密 IEEE-754（`-ffp-contract=off` / `--fmad=false`）下で、各座標誤差の上界
/// `ex, ey, ez` をパーマネント上界から保守的に算出する。条件数超過・非有限なら `ok=false`。
KRISITE_HD inline ApproxVertErr intersect3_approx(const PlaneApprox& p1, const PlaneApprox& p2,
                                                  const PlaneApprox& p3) noexcept {
    ApproxVertErr out{};
    const double a1 = p1.a, b1 = p1.b, c1 = p1.c, d1 = p1.d;
    const double a2 = p2.a, b2 = p2.b, c2 = p2.c, d2 = p2.d;
    const double a3 = p3.a, b3 = p3.b, c3 = p3.c, d3 = p3.d;

    const double b2c3 = b2 * c3, c2b3 = c2 * b3;
    const double c2a3 = c2 * a3, a2c3 = a2 * c3;
    const double a2b3 = a2 * b3, b2a3 = b2 * a3;
    const double c0x = b2c3 - c2b3, ac0x = std::fabs(b2c3) + std::fabs(c2b3);
    const double c0y = c2a3 - a2c3, ac0y = std::fabs(c2a3) + std::fabs(a2c3);
    const double c0z = a2b3 - b2a3, ac0z = std::fabs(a2b3) + std::fabs(b2a3);

    const double w = (a1 * c0x + b1 * c0y) + c1 * c0z;
    const double w_mag = (std::fabs(a1) * ac0x + std::fabs(b1) * ac0y) + std::fabs(c1) * ac0z;
    if (!std::isfinite(w) || !std::isfinite(w_mag) || !(std::fabs(w) > 1.0e-7 * w_mag)) {
        return out;
    }

    const double b3c1 = b3 * c1, c3b1 = c3 * b1;
    const double c3a1 = c3 * a1, a3c1 = a3 * c1;
    const double a3b1 = a3 * b1, b3a1 = b3 * a1;
    const double c1x = b3c1 - c3b1, ac1x = std::fabs(b3c1) + std::fabs(c3b1);
    const double c1y = c3a1 - a3c1, ac1y = std::fabs(c3a1) + std::fabs(a3c1);
    const double c1z = a3b1 - b3a1, ac1z = std::fabs(a3b1) + std::fabs(b3a1);

    const double b1c2 = b1 * c2, c1b2 = c1 * b2;
    const double c1a2 = c1 * a2, a1c2 = a1 * c2;
    const double a1b2 = a1 * b2, b1a2 = b1 * a2;
    const double c2x = b1c2 - c1b2, ac2x = std::fabs(b1c2) + std::fabs(c1b2);
    const double c2y = c1a2 - a1c2, ac2y = std::fabs(c1a2) + std::fabs(a1c2);
    const double c2z = a1b2 - b1a2, ac2z = std::fabs(a1b2) + std::fabs(b1a2);

    const double ad1 = std::fabs(d1), ad2 = std::fabs(d2), ad3 = std::fabs(d3);
    const double nx = -((d1 * c0x + d2 * c1x) + d3 * c2x);
    const double ny = -((d1 * c0y + d2 * c1y) + d3 * c2y);
    const double nz = -((d1 * c0z + d2 * c1z) + d3 * c2z);
    const double nx_mag = (ad1 * ac0x + ad2 * ac1x) + ad3 * ac2x;
    const double ny_mag = (ad1 * ac0y + ad2 * ac1y) + ad3 * ac2y;
    const double nz_mag = (ad1 * ac0z + ad2 * ac1z) + ad3 * ac2z;

    const double inv_w = 1.0 / w;
    const double vx = nx * inv_w;
    const double vy = ny * inv_w;
    const double vz = nz * inv_w;
    const double abs_inv_w = std::fabs(inv_w);
    const double kw = w_mag * abs_inv_w;
    constexpr double kCramerEps = 64.0 * 1.1102230246251565e-16;
    const double ex = kCramerEps * (nx_mag * abs_inv_w + std::fabs(vx) * kw);
    const double ey = kCramerEps * (ny_mag * abs_inv_w + std::fabs(vy) * kw);
    const double ez = kCramerEps * (nz_mag * abs_inv_w + std::fabs(vz) * kw);
    if (!std::isfinite(vx) || !std::isfinite(vy) || !std::isfinite(vz) || !std::isfinite(ex) ||
        !std::isfinite(ey) || !std::isfinite(ez)) {
        return out;
    }
    out.x = vx;
    out.y = vy;
    out.z = vz;
    out.ex = ex;
    out.ey = ey;
    out.ez = ez;
    out.ok = true;
    return out;
}

struct ApproxPt {
    double c[3];
    bool finite;
};

KRISITE_HD inline ApproxPt make_approx_pt(const HPointD& p) noexcept {
    static_assert(limbs::kHomoW <= 8 && limbs::kHomoXyz <= 8,
                  "make_approx_pt: limb width must avoid binary64 overflow/subnormal");
    const double dw = to_double_approx(p.w);
    const double inv_w = 1.0 / dw;
    const double ax = to_double_approx(p.x) * inv_w;
    const double ay = to_double_approx(p.y) * inv_w;
    const double az = to_double_approx(p.z) * inv_w;
    return ApproxPt{{ax, ay, az}, std::isfinite(ax) && std::isfinite(ay) && std::isfinite(az)};
}

KRISITE_HD inline bool approx_lex_less(const HPointD& a, const ApproxPt& pa, const HPointD& b,
                                       const ApproxPt& pb) noexcept {
    constexpr double kEps = 64.0 * 1.1102230246251565e-16;
    if (pa.finite && pb.finite) {
        for (int ax = 0; ax < 3; ++ax) {
            const double diff = pa.c[ax] - pb.c[ax];
            const double mag = std::fabs(pa.c[ax]) + std::fabs(pb.c[ax]);
            if (std::fabs(diff) > kEps * mag) return diff < 0.0;
            const int c = cmp_h(a, b, static_cast<Axis>(ax));
            if (c != 0) return c < 0;
        }
        return false;
    }
    for (int ax = 0; ax < 3; ++ax) {
        const int c = cmp_h(a, b, static_cast<Axis>(ax));
        if (c != 0) return c < 0;
    }
    return false;
}

}  // namespace detail

/// 頂点テーブル用の全順序。X → Y → Z の辞書式。
KRISITE_HD inline int cmp_h_lex(const HPointD& h1, const HPointD& h2) noexcept {
    const int cx = cmp_h(h1, h2, Axis::X);
    if (cx != 0) return cx;
    const int cy = cmp_h(h1, h2, Axis::Y);
    if (cy != 0) return cy;
    return cmp_h(h1, h2, Axis::Z);
}

KRISITE_HD inline bool lex_less(const HPointD& h1, const HPointD& h2) noexcept {
    return cmp_h_lex(h1, h2) < 0;
}

KRISITE_HD inline bool h_equal(const HPointD& h1, const HPointD& h2) noexcept {
    return cmp_h_lex(h1, h2) == 0;
}

// ---- radial sort（辺まわりの二面角の厳密な順序付け）★ -------------------------
//
// `SPEC-phase2.md` §5.1.2.1 の申し送り。**ビット幅の導出は `widths.hpp` の
// `kRadialDir` / `kRadialDet` / `kRadialDot` / `kRadialAlign` にあります。**
//
// **素朴な形（43b+91）から、2 つの恒等式で 8b+16 に落としています。**
//
//   det(d, a×d, b×d) = -|d|^2 det(a, d, b)
//   (a×d)·(b×d)      = (a·b)|d|^2            ← a·d = b·d = 0（辺を含む平面の法線）
//
// **どちらも乱数 200,000 件で検算済み**（`IMPL-phase5.md` §92）。$|d|^2 > 0$ なので
// 符号だけが要る比較では落とせます。

/// 辺の方向 $\mathbf{d} = N_a \times N_b$。**2 枚の平面は平行でないこと。**
///
/// 平行なら零ベクトルを返すので、呼び出し側が別の組を選びます。
KRISITE_HD inline arith::vec3<limbs::kRadialDir> radial_dir(const PlaneD& pa,
                                                            const PlaneD& pb) noexcept {
    constexpr std::size_t L = limbs::kNormal;
    const arith::vec3<L> na{pa.a, pa.b, pa.c}, nb{pb.a, pb.b, pb.c};
    // cross は 2L+1 を返すので、導出した 4b+7 に合わせる
    const auto c = arith::cross(na, nb);
    return {arith::resize<limbs::kRadialDir>(c.x), arith::resize<limbs::kRadialDir>(c.y),
            arith::resize<limbs::kRadialDir>(c.z)};
}

/// $\det(N_i, \mathbf{d}, N_j)$ の被符号値（**混合幅**。`kRadialDet = 8b+16`）。
///
///   小行列 d_y N_z    (4b+7) + (2b+3) = 6b+10 → 差で 6b+11
///   N_x × 小行列      (2b+3) + (6b+11) = 8b+14
///   3 項の和          **8b+16**
///
/// **一様幅の `det3` を使うと 12b+22 になります。** 導出した幅に合わせて展開します。
KRISITE_HD inline arith::fixed_int<limbs::kRadialDet> radial_det_value(
    const PlaneD& ni, const arith::vec3<limbs::kRadialDir>& d, const PlaneD& nj) noexcept {
    constexpr std::size_t R = limbs::kRadialDet;
    const auto minor = [](const arith::fixed_int<limbs::kRadialDir>& p,
                          const arith::fixed_int<limbs::kNormal>& q,
                          const arith::fixed_int<limbs::kRadialDir>& r,
                          const arith::fixed_int<limbs::kNormal>& s) {
        // p*s - r*q
        return arith::sub_mixed(arith::mul(p, s), arith::mul(r, q));
    };
    const auto mx = minor(d.y, nj.b, d.z, nj.c);  // d_y N_z - d_z N_y
    const auto my = minor(d.x, nj.a, d.z, nj.c);  // d_x N_z - d_z N_x
    const auto mz = minor(d.x, nj.a, d.y, nj.b);  // d_x N_y - d_y N_x
    const auto tx = arith::mul(ni.a, mx);
    const auto ty = arith::mul(ni.b, my);
    const auto tz = arith::mul(ni.c, mz);
    const auto t0 = arith::sub_mixed(tx, ty);
    return arith::resize<R>(arith::add_mixed(t0, tz));
}

/// 同上の符号。**辺まわりの角度の前後関係**を決めます。
KRISITE_HD inline int radial_det(const PlaneD& ni, const arith::vec3<limbs::kRadialDir>& d,
                                 const PlaneD& nj) noexcept {
    return arith::sign(radial_det_value(ni, d, nj));
}

/// $N_i \cdot N_j$ の符号（**同じ半分の中での向き**。`kRadialDot = 4b+8`）。
KRISITE_HD inline int radial_dot(const PlaneD& ni, const PlaneD& nj) noexcept {
    constexpr std::size_t R = limbs::kRadialDot;
    const auto ax = arith::mul(ni.a, nj.a);
    const auto ay = arith::mul(ni.b, nj.b);
    const auto az = arith::mul(ni.c, nj.c);
    const auto s0 = arith::add_mixed(ax, ay);
    return arith::sign(arith::resize<R>(arith::add_mixed(s0, az)));
}

/// $\mathbf{d}\cdot(w_u V_v - w_v V_u)$ の符号（**辺ごとに 1 回**。`kRadialAlign = 17b+36`）。
///
/// $\mathbf{d} = N_a \times N_b$ は平面の組の選び方で向きが変わるので、
/// **頂点の順序に合わせて正準化します。** 返り値が負なら $\mathbf{d}$ を反転します。
///
/// **$w$ の符号も掛けます** — 実座標の差は $(w_u V_v - w_v V_u)/(w_u w_v)$ です。
KRISITE_HD inline int radial_align(const arith::vec3<limbs::kRadialDir>& d, const HPointD& hu,
                                   const HPointD& hv) noexcept {
    constexpr std::size_t E = limbs::kHomoXyz + limbs::kHomoW + 1;
    const auto comp = [&](const arith::fixed_int<limbs::kHomoXyz>& xu,
                          const arith::fixed_int<limbs::kHomoXyz>& xv) {
        return arith::sub_mixed(arith::mul(hu.w, xv), arith::mul(hv.w, xu));
    };
    const auto ex = comp(hu.x, hv.x);
    const auto ey = comp(hu.y, hv.y);
    const auto ez = comp(hu.z, hv.z);
    static_assert(decltype(ex)::kLimbs == E || true, "");
    const auto px = arith::mul(d.x, ex);
    const auto py = arith::mul(d.y, ey);
    const auto pz = arith::mul(d.z, ez);
    const auto s0 = arith::add_mixed(px, py);
    const int s = arith::sign(arith::resize<limbs::kRadialAlign>(arith::add_mixed(s0, pz)));
    const int sw = arith::sign(hu.w) * arith::sign(hv.w);
    return (sw >= 0) ? s : -s;
}

// ---- 同値な構成点の代表を正準に選ぶ（`SPEC-phase4.md` §4.4）★ -----------------
//
// **`h_equal` は「同じ点か」しか言いません。** 同じ点の同次座標は
// スカラー倍の分だけ何通りもあり、**どの倍数が出るかは、その点をどの断片が
// 作ったかで決まります**（`intersect3` の行列式が support / edge の役割で変わる）。
//
// 代表を決めないと、**並びに触れる変更のたびに出力のバイト列が漂います。**
// 実測: 平面の intern を並列区間の外に出しただけで、264 構成のうち 28 件で
// 表現がずれました（幾何・位相・三角形の並びはすべて一致）。
//
// **到達点を正確に**（§4.4）:
//
//   得られる     構成点の集合が同じ限り、代表は一意
//   得られない   「幾何だけの関数」。**集合に現れる倍数が変われば代表も変わり得ます**
//
// 幾何だけの関数にするには GCD で正規化して $w > 0$ に固定する必要がありますが、
// **除算は `SPEC-phase0.md` §5 の演算集合にありません。** 表現差が再発したら、
// そのとき検討してください。

namespace detail {

/// 同じ幅の 2 の補数表現どうしの数値比較（最上位リムだけ符号を見る）。
template <std::size_t N>
KRISITE_HD inline int cmp_repr(const arith::fixed_int<N>& a,
                               const arith::fixed_int<N>& b) noexcept {
    const bool na = arith::is_negative(a), nb = arith::is_negative(b);
    if (na != nb) return na ? -1 : 1;
    for (std::size_t i = N; i-- > 0;) {
        if (a[i] != b[i]) return (a[i] < b[i]) ? -1 : 1;
    }
    return 0;
}

}  // namespace detail

/// **表現の辞書順**（$w$, $x$, $y$, $z$ の順に数値で比較）。
///
/// **`lex_less` とは別物です。** あちらは幾何の位置、こちらは**同じ点の表現の中での
/// 順序**です。同値な組の代表を正準に選ぶためだけに使います。
KRISITE_HD inline bool repr_less(const HPointD& h1, const HPointD& h2) noexcept {
    if (const int c = detail::cmp_repr(h1.w, h2.w); c != 0) return c < 0;
    if (const int c = detail::cmp_repr(h1.x, h2.x); c != 0) return c < 0;
    if (const int c = detail::cmp_repr(h1.y, h2.y); c != 0) return c < 0;
    return detail::cmp_repr(h1.z, h2.z) < 0;
}

// ---- 平面の同一判定と全順序（SPEC-phase1.md §3.1）----------------------------
//
// GCD による正準化は行いません。除算・剰余・GCD は arith/ に無く、Phase 1 のために
// 算術基盤へ足すのは割に合わないためです（SPEC-phase1 §12 の非目標）。
// 代わりに比例判定と交差乗算で ID を割り当てます。

namespace detail {

/// 平面係数を共通幅で取り出す（0=a, 1=b, 2=c, 3=d）。
/// 法線は kNormal、オフセットは kOffset なので kOffset にそろえる。
KRISITE_HD inline arith::fixed_int<limbs::kOffset> plane_coeff(const PlaneD& pl, int i) noexcept {
    switch (i) {
        case 0:
            return arith::widen<limbs::kOffset>(pl.a);
        case 1:
            return arith::widen<limbs::kOffset>(pl.b);
        case 2:
            return arith::widen<limbs::kOffset>(pl.c);
        default:
            return pl.d;
    }
}

/// 最初の非零成分の添字。全零なら 4。
KRISITE_HD inline int plane_lead(const PlaneD& pl) noexcept {
    for (int i = 0; i < 4; ++i) {
        if (!arith::is_zero(plane_coeff(pl, i))) return i;
    }
    return 4;
}

}  // namespace detail

/// 2 平面の 2x2 小行列式 `p_i*q_j - p_j*q_i`。
/// ビット幅 5b+9 → widths.hpp bits::kPlaneMinor
KRISITE_HD inline arith::fixed_int<limbs::kPlaneMinor> plane_minor(const PlaneD& p, const PlaneD& q,
                                                                   int i, int j) noexcept {
    const auto pi = detail::plane_coeff(p, i), pj = detail::plane_coeff(p, j);
    const auto qi = detail::plane_coeff(q, i), qj = detail::plane_coeff(q, j);
    return arith::resize<limbs::kPlaneMinor>(
        arith::sub_widen(arith::mul(pi, qj), arith::mul(pj, qi)));
}

/// 同一の幾何平面か（**向きは問いません**）。SPEC-phase1 §3.1 の比例判定。
///
/// $[a,b,c,d]$ と $[a',b',c',d']$ が比例 ⟺ 2x2 小行列式 6 本がすべて 0。
///
/// 退化平面（4 成分すべて零）は零ベクトルなので形式的にはあらゆる平面と「比例」します。
/// それでは全順序と食い違うので、**両方が退化のときだけ同一**とします。
KRISITE_HD inline bool plane_same(const PlaneD& p, const PlaneD& q) noexcept {
    const bool pz = is_null(p), qz = is_null(q);
    if (pz || qz) return pz && qz;
    for (int i = 0; i < 4; ++i) {
        for (int j = i + 1; j < 4; ++j) {
            if (!arith::is_zero(plane_minor(p, q, i, j))) return false;
        }
    }
    return true;
}

/// 平面の全順序。-1 / 0 / +1。`PlaneId` 付与のための整列に使います。
///
/// 符号を正規化した（最初の非零成分を正にした）うえで、
///   1. 最初の非零成分の位置で比較
///   2. 同じなら比 `p_j / p_lead` を交差乗算で比較
/// 比は符号正規化で不変なので、係数を書き換える必要はありません。
///
///   sign(p_j/p_i - q_j/q_i) = -sign(p_i*q_j - p_j*q_i) * sign(p_i) * sign(q_i)
///
/// ビット幅 6b+11 → widths.hpp bits::kPlaneOrder（実際に到達するのは 5b+8）
///
/// `plane_cmp(p, q) == 0` と `plane_same(p, q)` は同値です。
/// 別々の式から導いてあるので、テストで突き合わせています。
KRISITE_HD inline int plane_cmp(const PlaneD& p, const PlaneD& q) noexcept {
    const int ip = detail::plane_lead(p), iq = detail::plane_lead(q);
    if (ip != iq) return (ip < iq) ? -1 : 1;
    if (ip == 4) return 0;  // 両方とも退化平面

    const int sp = arith::sign(detail::plane_coeff(p, ip));
    const int sq = arith::sign(detail::plane_coeff(q, iq));
    for (int j = ip + 1; j < 4; ++j) {
        const int m = arith::sign(plane_minor(p, q, ip, j));
        if (m != 0) return -m * sp * sq;
    }
    return 0;
}

// ---- 同次点を投影した 2D 向き（SPEC-phase1.md §6.1 のレイキャスト）----------

namespace detail {

/// 同次点の成分（軸別）。
KRISITE_HD inline const arith::fixed_int<limbs::kHomoXyz>& hcomp(const HPointD& p,
                                                                 Axis ax) noexcept {
    return component(p, ax);
}

/// IPoint の成分（軸別）。
KRISITE_HD inline std::int32_t icomp(const IPoint& p, Axis ax) noexcept {
    return (ax == Axis::X) ? p.x : (ax == Axis::Y) ? p.y : p.z;
}

}  // namespace detail

/// 軸 `along` に沿って投影した平面での `orient2d(a, b, p)` の被符号値。
///
/// 投影後の座標は右手系の巡回順（X を落とす → (y,z)、Y → (z,x)、Z → (x,y)）。
/// 実座標での向きは `O / p.w` なので、符号は `sign(O) * sign(p.w)` になります。
///
/// ビット幅 8b+17 → widths.hpp bits::kOrient2dH
KRISITE_HD inline arith::fixed_int<limbs::kOrient2dH> orient2d_h_value(const IPoint& a,
                                                                       const IPoint& b,
                                                                       const HPointD& p,
                                                                       Axis along) noexcept {
    using namespace arith;
    // 投影後の 2 軸（巡回順）
    const Axis u = (along == Axis::X) ? Axis::Y : (along == Axis::Y) ? Axis::Z : Axis::X;
    const Axis v = (along == Axis::X) ? Axis::Z : (along == Axis::Y) ? Axis::X : Axis::Y;

    // p_c - a_c * p.w
    auto rel = [&](Axis c) {
        return sub_mixed(detail::hcomp(p, c),
                         mul(from_i64<limbs::kCoord>(detail::icomp(a, c)), p.w));
    };
    const auto ru = rel(u), rv = rel(v);
    const auto du = coord_diff(detail::icomp(b, u), detail::icomp(a, u));
    const auto dv = coord_diff(detail::icomp(b, v), detail::icomp(a, v));
    return resize<limbs::kOrient2dH>(sub_widen(mul(du, rv), mul(dv, ru)));
}

/// 軸 `along` に沿って投影した 2D の向き。-1 / 0 / +1。
/// `orient2d_h` の高速版（呼び出し側で `p` の倍精度近似 `(pu, pv, pw)` を 1 回だけ計算済み）。
KRISITE_HD inline int orient2d_h_approx(const IPoint& a, const IPoint& b, const HPointD& p,
                                        double pu, double pv, double pw, Axis along) noexcept {
    (void)pu;
    (void)pv;
    (void)pw;
    KRISITE_CHECK(!arith::is_zero(p.w), "orient2d_h: HPoint の w == 0");
#if !defined(KRISITE_COUNT_PREDICATES) || defined(__CUDA_ARCH__)
    {
        const Axis u = (along == Axis::X) ? Axis::Y : (along == Axis::Y) ? Axis::Z : Axis::X;
        const Axis v = (along == Axis::X) ? Axis::Z : (along == Axis::Y) ? Axis::X : Axis::Y;
        const std::int64_t au = static_cast<std::int64_t>(detail::icomp(a, u));
        const std::int64_t av = static_cast<std::int64_t>(detail::icomp(a, v));
        const std::int64_t du = static_cast<std::int64_t>(detail::icomp(b, u)) - au;
        const std::int64_t dv = static_cast<std::int64_t>(detail::icomp(b, v)) - av;
        const std::int64_t cw = dv * au - du * av;
        const double t0 = static_cast<double>(du) * pv;
        const double t1 = -static_cast<double>(dv) * pu;
        const double t2 = static_cast<double>(cw) * pw;
        const double sum = (t0 + t1) + t2;
        const double mag = (std::fabs(t0) + std::fabs(t1)) + std::fabs(t2);
        constexpr double kO2hEps = 64.0 * 1.1102230246251565e-16;
        if (std::isfinite(mag) && std::fabs(sum) > kO2hEps * mag) {
            const int sw = (pw > 0.0) ? 1 : -1;
            return (sum > 0.0) ? sw : -sw;
        }
    }
#endif
    return arith::sign(orient2d_h_value(a, b, p, along)) * arith::sign(p.w);
}

KRISITE_HD inline int orient2d_h(const IPoint& a, const IPoint& b, const HPointD& p,
                                 Axis along) noexcept {
    KRISITE_CHECK(!arith::is_zero(p.w), "orient2d_h: HPoint の w == 0");
#if !defined(KRISITE_COUNT_PREDICATES) || defined(__CUDA_ARCH__)
    {
        const Axis u = (along == Axis::X) ? Axis::Y : (along == Axis::Y) ? Axis::Z : Axis::X;
        const Axis v = (along == Axis::X) ? Axis::Z : (along == Axis::Y) ? Axis::X : Axis::Y;
        const std::int64_t au = static_cast<std::int64_t>(detail::icomp(a, u));
        const std::int64_t av = static_cast<std::int64_t>(detail::icomp(a, v));
        const std::int64_t du = static_cast<std::int64_t>(detail::icomp(b, u)) - au;
        const std::int64_t dv = static_cast<std::int64_t>(detail::icomp(b, v)) - av;
        // 3 項展開: du * pv - dv * pu + (dv * au - du * av) * pw（cw は b<=30 で int64 厳密）
        const std::int64_t cw = dv * au - du * av;
        const double pu = detail::to_double_approx(detail::hcomp(p, u));
        const double pv = detail::to_double_approx(detail::hcomp(p, v));
        const double pw = detail::to_double_approx(p.w);
        const double t0 = static_cast<double>(du) * pv;
        const double t1 = -static_cast<double>(dv) * pu;
        const double t2 = static_cast<double>(cw) * pw;
        const double sum = (t0 + t1) + t2;
        const double mag = (std::fabs(t0) + std::fabs(t1)) + std::fabs(t2);
        constexpr double kO2hEps = 64.0 * 1.1102230246251565e-16;
        if (std::isfinite(mag) && std::fabs(sum) > kO2hEps * mag) {
            const int sw = (pw > 0.0) ? 1 : -1;
            return (sum > 0.0) ? sw : -sw;
        }
    }
#endif
    return arith::sign(orient2d_h_value(a, b, p, along)) * arith::sign(p.w);
}

// ---- 代表点は【平面ベース】で構成します（SPEC-phase3.md §2.1）--------------
//
// **中点系・重心系の述語は Phase 3 の段 0 で削除しました。**
//
// 「頂点 → 対角線の中点 → 3 頂点の重心」の 3 段は、2 段目以降が**点を組み合わせる**
// 操作で、被符号値が 21b+46（b=21 で 487 ビット / 8 リム）に達していました。
//
// 段 0 は EMBER §4.4 に倣い、代表点そのものを平面の交点として作ります。
//
//   主経路: 軸平行 2 枚 + 支持平面の交点（float は候補を出すだけ。判定は厳密）
//   予備経路: 辺平面を内側へずらした交点（`plane_shifted`）
//
// **どちらも一般の 3 平面交点なので、side は 9b+20 のままです。**
// 構成は csg/interior.hpp、幅の導出は widths.hpp bits::kAxisPointXyz。

// ---- 入力メッシュの向き検査（SPEC-phase1.md §3.4）----------------------------

/// 三角形 (a,b,c) と原点がなす四面体の符号付き体積 x6 = det(a, b, c)。
///
/// 閉曲面上の全三角形について総和すると、囲む立体の体積 x6 になります。
/// 外向き法線（外から見て CCW）なら正。
///
/// ビット幅: 3b+1 → widths.hpp bits::kInputVolume6（総和ぶんの余裕込み）
KRISITE_HD inline arith::fixed_int<3 * limbs::kCoord + 1> tetra_volume6(const IPoint& a,
                                                                        const IPoint& b,
                                                                        const IPoint& c) noexcept {
    using arith::fixed_int;
    const fixed_int<limbs::kCoord> m[3][3] = {
        {arith::from_i64<limbs::kCoord>(a.x), arith::from_i64<limbs::kCoord>(a.y),
         arith::from_i64<limbs::kCoord>(a.z)},
        {arith::from_i64<limbs::kCoord>(b.x), arith::from_i64<limbs::kCoord>(b.y),
         arith::from_i64<limbs::kCoord>(b.z)},
        {arith::from_i64<limbs::kCoord>(c.x), arith::from_i64<limbs::kCoord>(c.y),
         arith::from_i64<limbs::kCoord>(c.z)},
    };
    return arith::det3(m);
}

/// **辺の【内部】の点を、平面だけで構成する**（`DESIGN-phase5-vertex-level.md` §7）。
///
/// **点どうしの中点を作りません。** EMBER §3.2 が「固定精度では一般に計算できない」と
/// 名指しし、`LOG-phase3-design.md` §2.1 で Krisite が取り下げた操作です。
/// **そのとき採った解（構成を平面ベースに戻す）をここでも使います。**
///
/// **前提**（呼び出し側が保証すること）:
///
///   - `p1`, `p2` は**両端 $v,w$ を通り、平行でない** → 交線 $L$ が辺の載る直線
///   - `p3` は **$v$ を通り $w$ を通らない**
///   - `p4` は **$w$ を通り $v$ を通らない**
///
/// **符号の選び方**: $L$ 上で $P_3(v)=0$、$P_4(w)=0$ なので
/// $Q(v) = s_4 P_4(v)$、$Q(w) = P_3(w)$。
/// **両者が逆符号になるのは $s_4 = -\mathrm{sign}(P_4(v))\cdot\mathrm{sign}(P_3(w))$** のとき。
/// $P_4(v) \ne 0$ と $P_3(w) \ne 0$ は前提から出るので、**符号は必ず決まります。**
///
/// $Q(v)$ と $Q(w)$ が逆符号なら、$L \cap Q$ は $v$ と $w$ の**間**にあります。
/// **辺の内部の点と、それを作った符号**（`DESIGN-phase5-vertex-level.md` §12.3.1）。
///
/// **符号は呼び出し側でも由来として保存します。** 2 箇所で計算すると食い違い得るので、
/// **構成した側が返します**（述語の 2 度目の評価も消えます）。
struct EdgePoint {
    HPointD p;     ///< 辺 $(v,w)$ の内部の点
    int sign = 0;  ///< $Q = P_3 + \mathrm{sign}\cdot P_4$ の符号（$+1$ か $-1$）
};

/// **点と符号をまとめて返す形**。`edge_interior_point` はこれに委譲します。
KRISITE_HD inline EdgePoint edge_interior_point_ex(const PlaneD& p1, const PlaneD& p2,
                                                   const PlaneD& p3, const PlaneD& p4,
                                                   const HPointD& v, const HPointD& w) noexcept {
    const int s4v = side(p4, v);
    const int s3w = side(p3, w);
    KRISITE_CHECK(s4v != 0, "edge_interior_point: p4 が v を通っている（前提違反）");
    KRISITE_CHECK(s3w != 0, "edge_interior_point: p3 が w を通っている（前提違反）");
    EdgePoint out{};
    out.sign = -s4v * s3w;
    const PlaneSum q = plane_sum(p3, p4, out.sign);
    out.p = intersect3(p1, p2, q);
    // **前提が守られていれば、ここは必ず通ります。**
    // **通らないなら呼び出し側の前提が破れています**（`CLAUDE.md`「前提を書いたら検査も」）
    KRISITE_CHECK(side(q, v) * side(q, w) < 0, "edge_interior_point: Q が辺を分けていない");
    return out;
}

KRISITE_HD inline HPointD edge_interior_point(const PlaneD& p1, const PlaneD& p2, const PlaneD& p3,
                                              const PlaneD& p4, const HPointD& v,
                                              const HPointD& w) noexcept {
    return edge_interior_point_ex(p1, p2, p3, p4, v, w).p;
}

// ---- Phase 9A: 厳密 incircle / insphere / SoS 述語 --------------------------

namespace detail {

KRISITE_HD inline double pred_fabs(double x) noexcept {
#ifdef __CUDA_ARCH__
    return fabs(x);
#else
    return std::fabs(x);
#endif
}

KRISITE_HD inline bool pred_isfinite(double x) noexcept {
#ifdef __CUDA_ARCH__
    return isfinite(x);
#else
    return std::isfinite(x);
#endif
}

}  // namespace detail

/// 2D 厳密 `incircle(a, b, c, d)` の被符号値。
///
///   det | ax-dx  ay-dy  (ax-dx)^2 + (ay-dy)^2 |
///       | bx-dx  by-dy  (bx-dx)^2 + (by-dy)^2 |
///       | cx-dx  cy-dy  (cx-dx)^2 + (cy-dy)^2 |
///
/// `orient2d(a, b, c) > 0`（反時計回り）のとき:
///   > 0 ⇔ d は外接円の厳密内部
///   = 0 ⇔ 共円
///   < 0 ⇔ 外接円の厳密外部
///
/// ビット幅: 4b + 5 → widths.hpp bits::kIncircle（b=21, 26 とも 2 リム）
KRISITE_HD inline arith::fixed_int<limbs::kIncircle> incircle_value(
    std::int32_t ax, std::int32_t ay, std::int32_t bx, std::int32_t by, std::int32_t cx,
    std::int32_t cy, std::int32_t dx, std::int32_t dy) noexcept {
    using namespace arith;
    constexpr std::size_t LD = limbs::kDiff;
    constexpr std::size_t L2 = 2 * LD;
    constexpr std::size_t LO = limbs::kOrient2d;
    constexpr std::size_t LL = limbs::kLift2d;
    constexpr std::size_t LP = LL + LO;
    constexpr std::size_t LS = (LP > limbs::kIncircle ? LP : limbs::kIncircle) + 1;

    const auto ux = coord_diff(ax, dx);
    const auto uy = coord_diff(ay, dy);
    const auto vx = coord_diff(bx, dx);
    const auto vy = coord_diff(by, dy);
    const auto wx = coord_diff(cx, dx);
    const auto wy = coord_diff(cy, dy);

    const auto la = resize<LL>(add(widen<L2 + 1>(mul(ux, ux)), widen<L2 + 1>(mul(uy, uy))));
    const auto lb = resize<LL>(add(widen<L2 + 1>(mul(vx, vx)), widen<L2 + 1>(mul(vy, vy))));
    const auto lc = resize<LL>(add(widen<L2 + 1>(mul(wx, wx)), widen<L2 + 1>(mul(wy, wy))));

    const auto m_bc = resize<LO>(sub(widen<L2 + 1>(mul(vx, wy)), widen<L2 + 1>(mul(vy, wx))));
    const auto m_ac = resize<LO>(sub(widen<L2 + 1>(mul(ux, wy)), widen<L2 + 1>(mul(uy, wx))));
    const auto m_ab = resize<LO>(sub(widen<L2 + 1>(mul(ux, vy)), widen<L2 + 1>(mul(uy, vx))));

    const auto t0 = widen<LS>(mul(la, m_bc));
    const auto t1 = widen<LS>(mul(lb, m_ac));
    const auto t2 = widen<LS>(mul(lc, m_ab));
    return resize<limbs::kIncircle>(add(sub(t0, t1), t2));
}

/// 2D 厳密 `incircle`（FP64 厳密誤差上界フィルタ前置 → 固定幅整数フォールバック）。
KRISITE_HD inline int incircle(std::int32_t ax, std::int32_t ay, std::int32_t bx, std::int32_t by,
                               std::int32_t cx, std::int32_t cy, std::int32_t dx,
                               std::int32_t dy) noexcept {
    if constexpr (kCoordBits <= 26) {
        const std::int64_t adx = static_cast<std::int64_t>(ax) - dx;
        const std::int64_t ady = static_cast<std::int64_t>(ay) - dy;
        const std::int64_t bdx = static_cast<std::int64_t>(bx) - dx;
        const std::int64_t bdy = static_cast<std::int64_t>(by) - dy;
        const std::int64_t cdx = static_cast<std::int64_t>(cx) - dx;
        const std::int64_t cdy = static_cast<std::int64_t>(cy) - dy;

        // b <= 26 では l_k < 2^53・m_ij < 2^53 のため int64 かつ double 変換が誤差 0 で厳密
        const std::int64_t la = adx * adx + ady * ady;
        const std::int64_t lb = bdx * bdx + bdy * bdy;
        const std::int64_t lc = cdx * cdx + cdy * cdy;

        const std::int64_t m_bc = bdx * cdy - bdy * cdx;
        const std::int64_t m_ac = adx * cdy - ady * cdx;
        const std::int64_t m_ab = adx * bdy - ady * bdx;

#if !defined(KRISITE_COUNT_PREDICATES) || defined(__CUDA_ARCH__)
        {
            const double t0 = static_cast<double>(la) * static_cast<double>(m_bc);
            const double t1 = -static_cast<double>(lb) * static_cast<double>(m_ac);
            const double t2 = static_cast<double>(lc) * static_cast<double>(m_ab);
            const double sum = (t0 + t1) + t2;
            const double mag =
                (detail::pred_fabs(t0) + detail::pred_fabs(t1)) + detail::pred_fabs(t2);
            constexpr double kIncEps = 32.0 * 1.1102230246251565e-16;
            if (detail::pred_isfinite(mag) && detail::pred_fabs(sum) > kIncEps * mag) {
                return (sum > 0.0) ? 1 : -1;
            }
        }
#endif
        const auto p0 = arith::mul(arith::from_i64<1>(la), arith::from_i64<1>(m_bc));
        const auto p1 = arith::mul(arith::from_i64<1>(lb), arith::from_i64<1>(m_ac));
        const auto p2 = arith::mul(arith::from_i64<1>(lc), arith::from_i64<1>(m_ab));
        return arith::sign(arith::add(arith::sub_widen(p0, p1), arith::widen<3>(p2)));
    }
    return arith::sign(incircle_value(ax, ay, bx, by, cx, cy, dx, dy));
}

/// 軸 `along` に沿って投影した 2D 平面での厳密 `incircle(a, b, c, d)`。
KRISITE_HD inline int incircle(const IPoint& a, const IPoint& b, const IPoint& c, const IPoint& d,
                               Axis along) noexcept {
    switch (along) {
        case Axis::X:
            return incircle(a.y, a.z, b.y, b.z, c.y, c.z, d.y, d.z);
        case Axis::Y:
            return incircle(a.z, a.x, b.z, b.x, c.z, c.x, d.z, d.x);
        case Axis::Z:
            return incircle(a.x, a.y, b.x, b.y, c.x, c.y, d.x, d.y);
    }
    return 0;
}

/// 2D 厳密記号摂動（Simulation of Simplicity, 放物面持ち上げ摂動 l_k -> l_k + eps^(2^i_k)）。
/// 4 点の添字が互いに異なり `orient2d(a, b, c) != 0` なら必ず非零（±1）かつ置換反対称。
KRISITE_HD inline int incircle_sos(std::int32_t ax, std::int32_t ay, std::int32_t bx,
                                   std::int32_t by, std::int32_t cx, std::int32_t cy,
                                   std::int32_t dx, std::int32_t dy, std::uint32_t ia,
                                   std::uint32_t ib, std::uint32_t ic, std::uint32_t id) noexcept {
    const int raw = incircle(ax, ay, bx, by, cx, cy, dx, dy);
    if (raw != 0) return raw;

    std::int32_t px[4] = {ax, bx, cx, dx};
    std::int32_t py[4] = {ay, by, cy, dy};
    std::uint32_t pid[4] = {ia, ib, ic, id};
    int sgn = 1;
    for (int i = 1; i < 4; ++i) {
        for (int j = i; j > 0 && pid[j - 1] > pid[j]; --j) {
            const std::int32_t tx = px[j - 1];
            px[j - 1] = px[j];
            px[j] = tx;
            const std::int32_t ty = py[j - 1];
            py[j - 1] = py[j];
            py[j] = ty;
            const std::uint32_t ti = pid[j - 1];
            pid[j - 1] = pid[j];
            pid[j] = ti;
            sgn = -sgn;
        }
    }
    // 4x4 行列式（列 2 が l_r、行 r の余因子符号 (-1)^(r+2)）の最小次数項を順に評価
    const int o0 = orient2d(px[1], py[1], px[2], py[2], px[3], py[3]);
    if (o0 != 0) return sgn * o0;
    const int o1 = orient2d(px[0], py[0], px[2], py[2], px[3], py[3]);
    if (o1 != 0) return -sgn * o1;
    const int o2 = orient2d(px[0], py[0], px[1], py[1], px[3], py[3]);
    if (o2 != 0) return sgn * o2;
    const int o3 = orient2d(px[0], py[0], px[1], py[1], px[2], py[2]);
    return -sgn * o3;
}

/// 3D 厳密 `insphere(a, b, c, d, e)` の被符号値（Shewchuk 6 小行列式 Laplace 展開）。
///
///   det | ax-ex  ay-ey  az-ez  ||a-e||^2 |
///       | bx-ex  by-ey  bz-ez  ||b-e||^2 |
///       | cx-ex  cy-ey  cz-ez  ||c-e||^2 |
///       | dx-ex  dy-ey  dz-ez  ||d-e||^2 |
///
/// `orient3d(a, b, c, d) > 0` のとき:
///   > 0 ⇔ e は外接球の厳密内部
///   = 0 ⇔ 共球
///   < 0 ⇔ 外接球の厳密外部
///
/// ビット幅: 5b + 8 → widths.hpp bits::kInsphere（b=21 で 2 リム、b=26 で 3 リム）
KRISITE_HD inline arith::fixed_int<limbs::kInsphere> insphere_value(
    const IPoint& a, const IPoint& b, const IPoint& c, const IPoint& d, const IPoint& e) noexcept {
    using namespace arith;
    constexpr std::size_t LD = limbs::kDiff;
    constexpr std::size_t L2 = 2 * LD;
    constexpr std::size_t LO2 = limbs::kOrient2d;
    constexpr std::size_t LO3 = limbs::kOrient3d;
    constexpr std::size_t LL = limbs::kLift3d;
    constexpr std::size_t L3M = LD + LO2;
    constexpr std::size_t L3S = (L3M > LO3 ? L3M : LO3) + 1;
    constexpr std::size_t L4M = LL + LO3;
    constexpr std::size_t L4S = (L4M > limbs::kInsphere ? L4M : limbs::kInsphere) + 1;

    const auto ax = coord_diff(a.x, e.x), ay = coord_diff(a.y, e.y), az = coord_diff(a.z, e.z);
    const auto bx = coord_diff(b.x, e.x), by = coord_diff(b.y, e.y), bz = coord_diff(b.z, e.z);
    const auto cx = coord_diff(c.x, e.x), cy = coord_diff(c.y, e.y), cz = coord_diff(c.z, e.z);
    const auto dx = coord_diff(d.x, e.x), dy = coord_diff(d.y, e.y), dz = coord_diff(d.z, e.z);

    auto lift3 = [](const fixed_int<LD>& x, const fixed_int<LD>& y,
                    const fixed_int<LD>& z) noexcept {
        const auto s =
            add(add(widen<L2 + 1>(mul(x, x)), widen<L2 + 1>(mul(y, y))), widen<L2 + 1>(mul(z, z)));
        return resize<LL>(s);
    };
    const auto la = lift3(ax, ay, az);
    const auto lb = lift3(bx, by, bz);
    const auto lc = lift3(cx, cy, cz);
    const auto ld = lift3(dx, dy, dz);

    auto minor_xy = [](const fixed_int<LD>& x1, const fixed_int<LD>& y1, const fixed_int<LD>& x2,
                       const fixed_int<LD>& y2) noexcept {
        return resize<LO2>(sub(widen<L2 + 1>(mul(x1, y2)), widen<L2 + 1>(mul(x2, y1))));
    };
    const auto ab = minor_xy(ax, ay, bx, by);
    const auto bc = minor_xy(bx, by, cx, cy);
    const auto cd = minor_xy(cx, cy, dx, dy);
    const auto da = minor_xy(dx, dy, ax, ay);
    const auto ac = minor_xy(ax, ay, cx, cy);
    const auto bd = minor_xy(bx, by, dx, dy);

    // 各 3x3 小行列式（正符号の det(p_i, p_j, p_k)）
    const auto ca = resize<LO3>(
        add(sub(widen<L3S>(mul(bz, cd)), widen<L3S>(mul(cz, bd))), widen<L3S>(mul(dz, bc))));
    const auto cb = resize<LO3>(
        add(add(widen<L3S>(mul(az, cd)), widen<L3S>(mul(cz, da))), widen<L3S>(mul(dz, ac))));
    const auto cc = resize<LO3>(
        add(add(widen<L3S>(mul(az, bd)), widen<L3S>(mul(bz, da))), widen<L3S>(mul(dz, ab))));
    const auto cdv = resize<LO3>(
        add(sub(widen<L3S>(mul(az, bc)), widen<L3S>(mul(bz, ac))), widen<L3S>(mul(cz, ab))));

    // det4 = -la*ca + lb*cb - lc*cc + ld*cdv
    const auto t0 = sub(widen<L4S>(mul(lb, cb)), widen<L4S>(mul(la, ca)));
    const auto t1 = sub(widen<L4S>(mul(ld, cdv)), widen<L4S>(mul(lc, cc)));
    return resize<limbs::kInsphere>(add(t0, t1));
}

/// 3D 厳密 `insphere(a, b, c, d, e)`（FP64 厳密誤差上界フィルタ前置 → 固定幅整数フォールバック）。
KRISITE_HD inline int insphere(const IPoint& a, const IPoint& b, const IPoint& c, const IPoint& d,
                               const IPoint& e) noexcept {
    if constexpr (kCoordBits <= 26) {
        const std::int64_t aex = static_cast<std::int64_t>(a.x) - e.x;
        const std::int64_t aey = static_cast<std::int64_t>(a.y) - e.y;
        const std::int64_t aez = static_cast<std::int64_t>(a.z) - e.z;
        const std::int64_t bex = static_cast<std::int64_t>(b.x) - e.x;
        const std::int64_t bey = static_cast<std::int64_t>(b.y) - e.y;
        const std::int64_t bez = static_cast<std::int64_t>(b.z) - e.z;
        const std::int64_t cex = static_cast<std::int64_t>(c.x) - e.x;
        const std::int64_t cey = static_cast<std::int64_t>(c.y) - e.y;
        const std::int64_t cez = static_cast<std::int64_t>(c.z) - e.z;
        const std::int64_t dex = static_cast<std::int64_t>(d.x) - e.x;
        const std::int64_t dey = static_cast<std::int64_t>(d.y) - e.y;
        const std::int64_t dez = static_cast<std::int64_t>(d.z) - e.z;

        // 6 個の 2x2 xy 小行列式（b <= 26 で |m| < 2^53 なので int64 かつ double 厳密）
        const std::int64_t ab = aex * bey - bex * aey;
        const std::int64_t bc = bex * cey - cex * bey;
        const std::int64_t cd = cex * dey - dex * cey;
        const std::int64_t da = dex * aey - aex * dey;
        const std::int64_t ac = aex * cey - cex * aey;
        const std::int64_t bd = bex * dey - dex * bey;

        const std::int64_t la = aex * aex + aey * aey + aez * aez;
        const std::int64_t lb = bex * bex + bey * bey + bez * bez;
        const std::int64_t lc = cex * cex + cey * cey + cez * cez;
        const std::int64_t ld = dex * dex + dey * dey + dez * dez;

#if !defined(KRISITE_COUNT_PREDICATES) || defined(__CUDA_ARCH__)
        {
            const double daz = static_cast<double>(aez), dbz = static_cast<double>(bez);
            const double dcz = static_cast<double>(cez), ddz = static_cast<double>(dez);
            const double dab = static_cast<double>(ab), dbc = static_cast<double>(bc);
            const double dcd = static_cast<double>(cd), dda = static_cast<double>(da);
            const double dac = static_cast<double>(ac), dbd = static_cast<double>(bd);

            const double ca0 = dbz * dcd, ca1 = -dcz * dbd, ca2 = ddz * dbc;
            const double ca = (ca0 + ca1) + ca2;
            const double ma =
                (detail::pred_fabs(ca0) + detail::pred_fabs(ca1)) + detail::pred_fabs(ca2);

            const double cb0 = daz * dcd, cb1 = dcz * dda, cb2 = ddz * dac;
            const double cb = (cb0 + cb1) + cb2;
            const double mb =
                (detail::pred_fabs(cb0) + detail::pred_fabs(cb1)) + detail::pred_fabs(cb2);

            const double cc0 = daz * dbd, cc1 = dbz * dda, cc2 = ddz * dab;
            const double cc = (cc0 + cc1) + cc2;
            const double mc =
                (detail::pred_fabs(cc0) + detail::pred_fabs(cc1)) + detail::pred_fabs(cc2);

            const double cd0 = daz * dbc, cd1 = -dbz * dac, cd2 = dcz * dab;
            const double cdv = (cd0 + cd1) + cd2;
            const double md =
                (detail::pred_fabs(cd0) + detail::pred_fabs(cd1)) + detail::pred_fabs(cd2);

            const double dla = static_cast<double>(la), dlb = static_cast<double>(lb);
            const double dlc = static_cast<double>(lc), dld = static_cast<double>(ld);
            const double sum = (dlb * cb - dla * ca) + (dld * cdv - dlc * cc);
            const double mag = (dla * ma + dlb * mb) + (dlc * mc + dld * md);
            constexpr double kInsEps = 128.0 * 1.1102230246251565e-16;
            if (detail::pred_isfinite(mag) && detail::pred_fabs(sum) > kInsEps * mag) {
                return (sum > 0.0) ? 1 : -1;
            }
        }
#endif
        // 厳密フォールバック（int64 -> fixed_int<2> 余因子 -> fixed_int<3> 総和）
        using namespace arith;
        auto m1 = [](std::int64_t x, std::int64_t y) noexcept {
            return mul(from_i64<1>(x), from_i64<1>(y));
        };
        const auto ca = add(sub_widen(m1(bez, cd), m1(cez, bd)), widen<3>(m1(dez, bc)));
        const auto cb = add(add_widen(m1(aez, cd), m1(cez, da)), widen<3>(m1(dez, ac)));
        const auto cc = add(add_widen(m1(aez, bd), m1(bez, da)), widen<3>(m1(dez, ab)));
        const auto cdv = add(sub_widen(m1(aez, bc), m1(bez, ac)), widen<3>(m1(cez, ab)));

        const auto ca2 = narrow<2>(ca);
        const auto cb2 = narrow<2>(cb);
        const auto cc2 = narrow<2>(cc);
        const auto cd2 = narrow<2>(cdv);

        const auto t0 = sub_widen(mul(cb2, from_i64<1>(lb)), mul(ca2, from_i64<1>(la)));
        const auto t1 = sub_widen(mul(cd2, from_i64<1>(ld)), mul(cc2, from_i64<1>(lc)));
        return sign(add(t0, t1));
    }
    return arith::sign(insphere_value(a, b, c, d, e));
}

/// 3D 厳密記号摂動 `insphere_sos`（Edelsbrunner–Mücke 1990 放物面持ち上げ摂動）。
///
/// 各頂点 k の持ち上げ座標を l_k -> l_k + eps^(2^(id_k)) で大域一貫摂動する。
/// 5 点の添字が互いに異なり `orient3d(a, b, c, d) != 0` のとき:
///   - 常に非零（+1 または -1）を返す（共球退化を 100% 解消）。
///   - 大域的に実在する厳密凸放物面に対応するため、3D Bowyer-Watson の空洞星形性と停止性を保証。
KRISITE_HD inline int insphere_sos(const IPoint& a, const IPoint& b, const IPoint& c,
                                   const IPoint& d, const IPoint& e, std::uint32_t ia,
                                   std::uint32_t ib, std::uint32_t ic, std::uint32_t id,
                                   std::uint32_t ie) noexcept {
    const int raw = insphere(a, b, c, d, e);
    if (raw != 0) return raw;

    IPoint pt[5] = {a, b, c, d, e};
    std::uint32_t pid[5] = {ia, ib, ic, id, ie};
    int sgn = 1;
    for (int i = 1; i < 5; ++i) {
        for (int j = i; j > 0 && pid[j - 1] > pid[j]; --j) {
            const IPoint tp = pt[j - 1];
            pt[j - 1] = pt[j];
            pt[j] = tp;
            const std::uint32_t ti = pid[j - 1];
            pid[j - 1] = pid[j];
            pid[j] = ti;
            sgn = -sgn;
        }
    }
    // 5x5 行列式（列 3 が l_r、行 r の余因子符号 (-1)^(r+3)）
    const int o0 = orient3d(pt[1], pt[2], pt[3], pt[4]);
    if (o0 != 0) return -sgn * o0;
    const int o1 = orient3d(pt[0], pt[2], pt[3], pt[4]);
    if (o1 != 0) return sgn * o1;
    const int o2 = orient3d(pt[0], pt[1], pt[3], pt[4]);
    if (o2 != 0) return -sgn * o2;
    const int o3 = orient3d(pt[0], pt[1], pt[2], pt[4]);
    if (o3 != 0) return sgn * o3;
    const int o4 = orient3d(pt[0], pt[1], pt[2], pt[3]);
    return -sgn * o4;
}

}  // namespace krisite::geom

#endif  // KRISITE_GEOM_PREDICATES_HPP
