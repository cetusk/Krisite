// Krisite — 平面ベース表現と構成
//
// SPEC-phase0.md §6
//
// **符号の約束**（SPEC §3.1）
//   平面は同次 4 元ベクトル [a,b,c,d] として `N・x + d = 0` の形で保持する。
//   すなわち d = -N・p1。
//   この流儀により、平面と点がどちらも同次 4 元ベクトルになり、side が単一の
//   4 次元内積 sign(w) * sign(N・V + d*w) で書ける。
//
//   注意: 3 平面の交点は `N・X = -d` を解くので、Cramer の置換列は **-d** である
//   （§3.1 の表は「1 列を d ベクトルに置換」と書いているが、d = -N・p1 の定義下では
//   置換すべき右辺は -d。intersect3 のコメント参照）。
#ifndef KRISITE_GEOM_PLANE_HPP
#define KRISITE_GEOM_PLANE_HPP

#include "krisite/arith/fixed_int.hpp"
#include "krisite/arith/ops.hpp"
#include "krisite/geom/counters.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/widths.hpp"

namespace krisite::geom {

/// 平面 a*x + b*y + c*z + d = 0（同次 4 元ベクトル [a,b,c,d]）。
template <std::size_t NB, std::size_t DB>
struct Plane {
    arith::fixed_int<NB> a, b, c;  ///< 法線
    arith::fixed_int<DB> d;        ///< オフセット
};

/// Phase 0 の既定の平面型（リム数は §3 から導出）。
using PlaneD = Plane<limbs::kNormal, limbs::kOffset>;

/// **平面 2 枚の【和】**（`DESIGN-phase5-vertex-level.md` §7）。
///
/// **`PlaneD` と別の型です。** `PlaneD` の幅の主張（$2b{+}3$ / $3b{+}5$）は
/// 「入力三角形から作った平面」に対するもので、**和はそれを 1 ビット超えます。**
/// 同じ型に入れると、`side` などの導出が黙って破れます
/// （`CLAUDE.md`「型でビット幅を表現する」）。
///
/// > **★ `Plane<kSumNormal, kSumOffset>` という別名では足りません。**
/// > **リム数が `PlaneD` と同じなので、別名は同じ型に潰れます**
/// > （$b{=}21$ / $b{=}26$ のどちらでも）。**別の構造体にして初めて型が分かれます。**
struct PlaneSum {
    arith::fixed_int<limbs::kSumNormal> a, b, c;  ///< 法線（$2b{+}4$）
    arith::fixed_int<limbs::kSumOffset> d;        ///< オフセット（$3b{+}6$）
};

/// **2 枚の平面の和**（`sign` は $+1$ か $-1$）。
///
/// $Q = P_3 + \mathrm{sign}\cdot P_4$。**係数どうしの和なので 1 ビット増えます。**
KRISITE_HD inline PlaneSum plane_sum(const PlaneD& p3, const PlaneD& p4, int sign) noexcept {
    using namespace arith;
    const auto combine = [sign](const auto& x, const auto& y) {
        return (sign >= 0) ? add_widen(x, y) : sub_widen(x, y);
    };
    PlaneSum q{};
    q.a = resize<limbs::kSumNormal>(combine(p3.a, p4.a));
    q.b = resize<limbs::kSumNormal>(combine(p3.b, p4.b));
    q.c = resize<limbs::kSumNormal>(combine(p3.c, p4.c));
    q.d = resize<limbs::kSumOffset>(combine(p3.d, p4.d));
    return q;
}

/// 法線が零ベクトル（= 退化三角形から作られた平面）か。
template <std::size_t NB, std::size_t DB>
KRISITE_HD inline bool is_degenerate(const Plane<NB, DB>& pl) noexcept {
    return arith::is_zero(pl.a) && arith::is_zero(pl.b) && arith::is_zero(pl.c);
}

/// 座標差を fixed_int<kDiff> で返す。|a-b| < 2^b なので b+1 ビットに収まる（§3.1）。
KRISITE_HD inline arith::fixed_int<limbs::kDiff> coord_diff(std::int32_t a,
                                                            std::int32_t b) noexcept {
    return arith::from_i64<limbs::kDiff>(static_cast<arith::i64>(a) - static_cast<arith::i64>(b));
}

/// 三角形 (p1,p2,p3) の支持平面。
///
/// N = (p2-p1) x (p3-p1)、d = -N・p1（SPEC §3.1。平面は N・x + d = 0）。
/// 退化三角形（面積 0）では N = 0, d = 0 となる。これは誤りではなく、
/// 呼び出し側が is_degenerate() で判定する。
KRISITE_HD inline PlaneD plane_from_triangle(const IPoint& p1, const IPoint& p2,
                                             const IPoint& p3) noexcept {
    using namespace arith;
    KRISITE_CHECK(in_range(p1) && in_range(p2) && in_range(p3),
                  "plane_from_triangle: 座標が §2 の範囲外");

    if constexpr (kCoordBits <= 30 && limbs::kNormal == 1 && limbs::kOffset == 2) {
        // 座標差は |u|,|v| < 2^b なので外積 |u_y v_z - u_z v_y| < 2^(2b+1) <= 2^61 で int64 厳密
        const i64 ux = static_cast<i64>(p2.x) - static_cast<i64>(p1.x);
        const i64 uy = static_cast<i64>(p2.y) - static_cast<i64>(p1.y);
        const i64 uz = static_cast<i64>(p2.z) - static_cast<i64>(p1.z);
        const i64 vx = static_cast<i64>(p3.x) - static_cast<i64>(p1.x);
        const i64 vy = static_cast<i64>(p3.y) - static_cast<i64>(p1.y);
        const i64 vz = static_cast<i64>(p3.z) - static_cast<i64>(p1.z);
        const i64 nx = uy * vz - uz * vy;
        const i64 ny = uz * vx - ux * vz;
        const i64 nz = ux * vy - uy * vx;
        PlaneD pl{};
        pl.a = from_i64<1>(nx);
        pl.b = from_i64<1>(ny);
        pl.c = from_i64<1>(nz);
        const auto px = from_i64<1>(static_cast<i64>(p1.x));
        const auto py = from_i64<1>(static_cast<i64>(p1.y));
        const auto pz = from_i64<1>(static_cast<i64>(p1.z));
        auto acc = mul(pl.a, px);
        acc = add(acc, mul(pl.b, py));
        acc = add(acc, mul(pl.c, pz));
        pl.d = neg(acc);
        return pl;
    } else {
        const auto ux = coord_diff(p2.x, p1.x);
        const auto uy = coord_diff(p2.y, p1.y);
        const auto uz = coord_diff(p2.z, p1.z);
        const auto vx = coord_diff(p3.x, p1.x);
        const auto vy = coord_diff(p3.y, p1.y);
        const auto vz = coord_diff(p3.z, p1.z);

        // N = u x v。ビット幅 2b+3 → §3.1
        const auto n = arith::cross(arith::vec3<limbs::kDiff>{ux, uy, uz},
                                    arith::vec3<limbs::kDiff>{vx, vy, vz});
        PlaneD pl{};
        pl.a = resize<limbs::kNormal>(n.x);
        pl.b = resize<limbs::kNormal>(n.y);
        pl.c = resize<limbs::kNormal>(n.z);

        // d = -N・p1。ビット幅 3b+5 → §3.1
        const auto px = from_i64<limbs::kCoord>(p1.x);
        const auto py = from_i64<limbs::kCoord>(p1.y);
        const auto pz = from_i64<limbs::kCoord>(p1.z);
        auto acc = resize<limbs::kOffset>(mul(pl.a, px));
        acc = add(acc, resize<limbs::kOffset>(mul(pl.b, py)));
        acc = add(acc, resize<limbs::kOffset>(mul(pl.c, pz)));
        pl.d = neg(acc);  // |N・p1| < 2^(3b+4) なので符号反転はオーバーフローしない
        return pl;
    }
}

/// 軸平行平面 `axis = coord`（SPEC-phase1.md §3.2）。
///
/// 法線は +1 の単位ベクトル、d = -coord。平面は `N・x + d = 0` なので
/// `side(plane, p) > 0` は「coord より大きい側」を意味します。
///
/// **セル境界の座標は `IPoint` ではありません。** 深度 k の境界は
/// `-2^(b-1) + m*2^(b-k)`（m = 0..2^k）で、最大値 `+2^(b-1)` は
/// `kCoordMax = 2^(b-1)-1` を超えます。だから `std::int64_t` で受けます。
/// `plane_from_triangle` では作れない平面です。
///
/// ビット幅: d が b+1 で kOffset に自明に収まる → widths.hpp bits::kAxisOffset
KRISITE_HD inline PlaneD plane_axis_aligned(Axis axis, std::int64_t coord) noexcept {
    KRISITE_CHECK(coord >= kCoordMin && coord <= -kCoordMin,
                  "plane_axis_aligned: 座標が [-2^(b-1), 2^(b-1)] の外");
    PlaneD pl{};
    const auto one = arith::from_i64<limbs::kNormal>(1);
    const auto nil = arith::zero<limbs::kNormal>();
    pl.a = (axis == Axis::X) ? one : nil;
    pl.b = (axis == Axis::Y) ? one : nil;
    pl.c = (axis == Axis::Z) ? one : nil;
    pl.d = arith::from_i64<limbs::kOffset>(-coord);
    return pl;
}

/// **辺平面**（`SPEC-phase3.md` §3.1）。辺 $(p_1, p_2)$ の直線を含み、支持平面と一致しない平面。
///
/// 支持平面上の点しか分類しないので、辺平面には自由度があります。**軸方向との外積を
/// 使ってください**（同 §3.1.2 の案 B）。
///
///     N_e = (p2 - p1) x e_k        e_k は軸方向の単位ベクトル
///     d_e = -N_e・p1
///
/// **相手が単位ベクトルなので乗算が起きず、幅が支持平面より小さくなります**
/// （N が b+1、d が 2b+2。`widths.hpp` bits::kEdgeNormal / kEdgeOffset）。
/// $N_s \times (p_2-p_1)$ を使うと $3b+5$ に伸び、`side` が b=26 で 6 リムに増えます。
///
/// **軸の選択は正準に決めます**（条件を満たす最小の k）。実行ごとに違う k を選ぶと
/// 出力が非決定的になります（§3.1.3）。
///
/// 条件は 2 つ。どちらも厳密な整数演算で判定できます。
///
///   1. N != 0                （Δ が e_k と平行だと退化）
///   2. N が N_s と平行でない  （支持平面と一致してはいけない）
///
/// **少なくとも 1 つの k が必ず成立します。** $(\Delta \times e_i) \times (\Delta \times e_j)
/// = (\Delta \cdot (e_i \times e_j))\,\Delta$ なので、$\Delta$ の第 k 成分が 0 のときは
/// i と j が平行になり候補方向は 2 つに減りますが、$N_s$ に平行になり得るのは
/// そのうち高々 1 つです。
///
/// `ns` には支持平面の法線を渡します（条件 2 の判定に使う）。
KRISITE_HD inline PlaneD plane_from_edge(const IPoint& p1, const IPoint& p2, const PlaneD& support,
                                         Axis* chosen = nullptr) noexcept {
    const std::int64_t dx = static_cast<std::int64_t>(p2.x) - p1.x;
    const std::int64_t dy = static_cast<std::int64_t>(p2.y) - p1.y;
    const std::int64_t dz = static_cast<std::int64_t>(p2.z) - p1.z;
    // Δ x e_x = (0, dz, -dy) / Δ x e_y = (-dz, 0, dx) / Δ x e_z = (dy, -dx, 0)
    const std::int64_t cand[3][3] = {{0, dz, -dy}, {-dz, 0, dx}, {dy, -dx, 0}};

    // 条件 2 の判定は **固定幅で行います。** N_e が b+1、N_s が 2b+3 なので
    // 外積の項は 3b+4、差で 3b+5 → kOffset の幅にちょうど収まります。
    // **int64 では溢れます**（b=26 で 82 ビット）。
    using W = arith::fixed_int<limbs::kOffset>;
    const W nsx = arith::resize<limbs::kOffset>(support.a);
    const W nsy = arith::resize<limbs::kOffset>(support.b);
    const W nsz = arith::resize<limbs::kOffset>(support.c);

    int pick = -1;
#if defined(KRISITE_MUTATION_EDGE_AXIS_LAST)
    // SPEC-phase3 §10.5 の変異 14: 軸の選択を非正準にする（最小ではなく最大を選ぶ）。
    //
    // **幾何としては正しい平面が返ります。** 辺の直線を含み支持平面と一致しない、
    // という条件は満たすので、位相も体積も変わりません。壊れるのは**決定性**だけです。
    // 検出するのは `interior` の正準性の検査だけのはずです。
    for (int k = 2; k >= 0; --k) {
#else
    for (int k = 0; k < 3 && pick < 0; ++k) {
#endif
        const std::int64_t* n = cand[k];
        if (n[0] == 0 && n[1] == 0 && n[2] == 0) continue;  // 条件 1: N != 0
        const W nx = arith::from_i64<limbs::kOffset>(n[0]);
        const W ny = arith::from_i64<limbs::kOffset>(n[1]);
        const W nz = arith::from_i64<limbs::kOffset>(n[2]);
        // 条件 2: N x N_s != 0（支持平面と平行でない）。**固定幅で書くこと** —
        // 2b+3 と b+1 の積は b=26 で 82 ビットあり、`int64` では溢れます。
        const auto c = arith::cross(arith::vec3<limbs::kOffset>{nx, ny, nz},
                                    arith::vec3<limbs::kOffset>{nsx, nsy, nsz});
        if (arith::is_zero(c.x) && arith::is_zero(c.y) && arith::is_zero(c.z)) continue;
        pick = k;
#if defined(KRISITE_MUTATION_EDGE_AXIS_LAST)
        break;
#endif
    }
    KRISITE_CHECK(pick >= 0, "plane_from_edge: 3 通りすべてが退化または支持平面と平行");
    if (chosen != nullptr) *chosen = static_cast<Axis>(pick);

    PlaneD pl{};
    pl.a = arith::from_i64<limbs::kNormal>(cand[pick][0]);
    pl.b = arith::from_i64<limbs::kNormal>(cand[pick][1]);
    pl.c = arith::from_i64<limbs::kNormal>(cand[pick][2]);
    // d = -N・p1。各項は (b+1) + b = 2b+1 なので int64 に収まる（b <= 31）
    auto acc = arith::from_i64<limbs::kOffset>(0);
    acc = arith::add(acc, arith::from_i64<limbs::kOffset>(cand[pick][0] * std::int64_t{p1.x}));
    acc = arith::add(acc, arith::from_i64<limbs::kOffset>(cand[pick][1] * std::int64_t{p1.y}));
    acc = arith::add(acc, arith::from_i64<limbs::kOffset>(cand[pick][2] * std::int64_t{p1.z}));
    pl.d = arith::neg(acc);
    return pl;
}

/// 平面係数を**桁上げ**する（`SPEC-phase3.md` §2.1.2 の刻みを細かくする操作）。
///
/// 平面 $(N, d)$ と $(2^s N, 2^s d)$ は同じ平面です。係数を上げてから $d$ を 1 動かすと、
/// **幾何的な移動量が $2^{-s}$ になります。** `fine = false` なら何もしません。
///
/// 上げ幅は **`kNormal` / `kOffset` の余裕の範囲**に限ります（型を変えないため）。
KRISITE_HD inline PlaneD plane_scaled_for_shift(const PlaneD& pl, bool fine) noexcept {
    if (!fine) return pl;
    const std::size_t na = arith::min_bits(pl.a), nb = arith::min_bits(pl.b),
                      nc = arith::min_bits(pl.c), nd = arith::min_bits(pl.d);
    const std::size_t nmax = na > nb ? (na > nc ? na : nc) : (nb > nc ? nb : nc);
    if (nmax == 0 || nd == 0) return pl;
    // 余裕の小さいほうに合わせる。ずらし幅（1）ぶんを 1 ビット残す
    const std::size_t room_n = (bits::kNormal > nmax) ? bits::kNormal - nmax : 0;
    const std::size_t room_d = (bits::kOffset > nd + 1) ? bits::kOffset - nd - 1 : 0;
    const std::size_t s = room_n < room_d ? room_n : room_d;
    if (s == 0) return pl;
    PlaneD out{};
    out.a = arith::shl_bits(pl.a, s);
    out.b = arith::shl_bits(pl.b, s);
    out.c = arith::shl_bits(pl.c, s);
    out.d = arith::shl_bits(pl.d, s);
    return out;
}

/// 平面を法線方向に**平行移動**する（`SPEC-phase3.md` §2.1.2 の予備経路）。
///
/// `N・x + d = 0` に対し `d' = d + delta`。**delta > 0 は「side が負の側」を狭めます。**
/// 内側が負の辺平面なら、正の delta で平面が内側へ動きます。
///
/// ずらし幅は $2^{kShiftLog2}$ までに制限します（`widths.hpp` bits::kOffsetShifted）。
KRISITE_HD inline PlaneD plane_shifted(const PlaneD& pl, std::int64_t delta) noexcept {
    KRISITE_CHECK(delta != 0, "plane_shifted: delta == 0");
    KRISITE_CHECK(delta > -(std::int64_t{1} << bits::kShiftLog2) &&
                      delta < (std::int64_t{1} << bits::kShiftLog2),
                  "plane_shifted: ずらし幅が上限を超える");
    PlaneD out = pl;
    out.d = arith::add(pl.d, arith::from_i64<limbs::kOffset>(delta));
    return out;
}

/// 4 成分すべてが零か（退化三角形から作られた平面。比例判定で特別扱いが要る）。
template <std::size_t NB, std::size_t DB>
KRISITE_HD inline bool is_null(const Plane<NB, DB>& pl) noexcept {
    return is_degenerate(pl) && arith::is_zero(pl.d);
}

/// 3 平面の交点（Cramer）。
///
/// 平面は N・x + d = 0 なので、連立は
///   [a1 b1 c1] [X]   [-d1]
///   [a2 b2 c2] [Y] = [-d2]       （X = x/w など）
///   [a3 b3 c3] [Z]   [-d3]
/// である。w = det(N1,N2,N3)、x = det(1 列目を **-d** に置換)、... とすると
/// X = x/w が成り立つ。ビット幅は w が 6b+12、x,y,z が 7b+14 → §3.1
///
/// SPEC §3.1 の表は「1 列を d ベクトルに置換」と書いているが、d = -N・p1 の定義下では
/// 右辺は -d である。d をそのまま置換すると符号が反転した点が返る。
///
/// 前提: 3 平面が一点で交わること（呼び出し側が保証）。
/// w == 0 は契約違反であり、検査ビルドでは停止する。
/// **3 枚目だけ型が違ってよい**（`PlaneS` を渡すため。`DESIGN-phase5-vertex-level.md` §7）。
///
/// **リムの並びは `widths.hpp` の静的検査で `PlaneD` と同じことが保証されています。**
/// 幅の主張が違うだけなので、行列式の計算はそのまま使えます。
template <class P3>
KRISITE_HD inline HPointD intersect3(const PlaneD& p1, const PlaneD& p2, const P3& p3) noexcept {
    KRISITE_COUNT(intersect3_calls);
    using namespace arith;
    // 余因子展開（Cramer の 4 行列式とビット完全同値）:
    //   c0 = N2 x N3,  c1 = N3 x N1,  c2 = N1 x N2
    //   w  = N1 . c0
    //   X  = (-d1)*c0 + (-d2)*c1 + (-d3)*c2
    // 法線幅（LN=1 リム）とオフセット幅（LD=2 リム）を分離することで、
    // 216 回の 64bit 乗算を 60 回へ削減しつつ 1 ビットも変えずに厳密評価する。
    constexpr std::size_t LN = max_limbs(limbs::kNormal, std::decay_t<decltype(p3.a)>::kLimbs);
    constexpr std::size_t LD = max_limbs(limbs::kOffset, std::decay_t<decltype(p3.d)>::kLimbs);
    // 外積成分の上界: (2b+3)+(2b+4)+1 = 4b+8 ビット（b=26 で 112 <= 127 → 2 リム）
    constexpr std::size_t LC =
        (4 * kCoordBits + 9 + 63) / 64 < 2 * LN + 1 ? (4 * kCoordBits + 9 + 63) / 64 : 2 * LN + 1;

    const vec3<LN> n1{widen<LN>(p1.a), widen<LN>(p1.b), widen<LN>(p1.c)};
    const vec3<LN> n2{widen<LN>(p2.a), widen<LN>(p2.b), widen<LN>(p2.c)};
    const vec3<LN> n3{widen<LN>(p3.a), widen<LN>(p3.b), widen<LN>(p3.c)};

    auto cross_compact = [](const vec3<LN>& u, const vec3<LN>& v) noexcept -> vec3<LC> {
        const auto c = cross(u, v);
        return {resize<LC>(c.x), resize<LC>(c.y), resize<LC>(c.z)};
    };
    const vec3<LC> c0 = cross_compact(n2, n3);
    const vec3<LC> c1 = cross_compact(n3, n1);
    const vec3<LC> c2 = cross_compact(n1, n2);

    HPointD h{};
    {
        constexpr std::size_t LW = (LN + LC + 1 > limbs::kHomoW) ? (LN + LC + 1) : limbs::kHomoW;
        auto w_acc = widen<LW>(mul(n1.x, c0.x));
        w_acc = add(w_acc, widen<LW>(mul(n1.y, c0.y)));
        w_acc = add(w_acc, widen<LW>(mul(n1.z, c0.z)));
        h.w = resize<limbs::kHomoW>(w_acc);
    }

    const fixed_int<LD> nd1 = neg(widen<LD>(p1.d));
    const fixed_int<LD> nd2 = neg(widen<LD>(p2.d));
    const fixed_int<LD> nd3 = neg(widen<LD>(p3.d));
    constexpr std::size_t LX = (LD + LC + 1 > limbs::kHomoXyz) ? (LD + LC + 1) : limbs::kHomoXyz;
    auto comb = [&](const fixed_int<LC>& v0, const fixed_int<LC>& v1,
                    const fixed_int<LC>& v2) noexcept {
        auto acc = widen<LX>(mul(nd1, v0));
        acc = add(acc, widen<LX>(mul(nd2, v1)));
        acc = add(acc, widen<LX>(mul(nd3, v2)));
        return resize<limbs::kHomoXyz>(acc);
    };
    h.x = comb(c0.x, c1.x, c2.x);
    h.y = comb(c0.y, c1.y, c2.y);
    h.z = comb(c0.z, c1.z, c2.z);

    KRISITE_CHECK(!is_zero(h.w), "intersect3: w == 0（3 平面が一点で交わっていない）");
    return h;
}

}  // namespace krisite::geom

#endif  // KRISITE_GEOM_PLANE_HPP
