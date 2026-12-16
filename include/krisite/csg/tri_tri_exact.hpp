// Krisite — 厳密閉集合 三角形-三角形交差判定 & 厳密交差線分抽出（Step 2）
//
// docs/DESIGN-nextgen-exact.md 定理 3・定理 4:
// - `tri_tri_intersect_closed`: 整数三角形どうしの閉集合交差（横断 / 共平面 / 辺・頂点接触）を
//   FP64 前フィルタ + 厳密 `side` / `orient3d` / `orient2d`（Guigue-Devillers 2003）で
//   除算ゼロ・100% 厳密に判定する。
// - `tri_tri_segment_exact`: 横断交差する 2 三角形の厳密交差線分 T_A ∩ T_B を
//   3 平面交点 `HPointD` の 2 端点として抽出する（単一点接触は p0 == p1）。
#ifndef KRISITE_CSG_TRI_TRI_EXACT_HPP
#define KRISITE_CSG_TRI_TRI_EXACT_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

#include "krisite/arith/ops.hpp"
#include "krisite/geom/plane.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::csg::detail {

enum class TriTriRel : std::uint8_t {
    Disjoint = 0,
    Transversal = 1,
    Coplanar = 2,
};

inline geom::Axis tri_dominant_axis(const geom::PlaneD& pl) noexcept {
    const double ax = std::abs(geom::detail::to_double_approx(pl.a));
    const double ay = std::abs(geom::detail::to_double_approx(pl.b));
    const double az = std::abs(geom::detail::to_double_approx(pl.c));
    if (ax >= ay && ax >= az && arith::sign(pl.a) != 0) return geom::Axis::X;
    if (ay >= az && arith::sign(pl.b) != 0) return geom::Axis::Y;
    if (arith::sign(pl.c) != 0) return geom::Axis::Z;
    if (arith::sign(pl.a) != 0) return geom::Axis::X;
    return geom::Axis::Y;
}

inline int side_fast(const geom::PlaneD& pl, const geom::detail::PlaneApprox& ap,
                     const geom::IPoint& p) noexcept {
    constexpr double kSideIpEps = 64.0 * 1.1102230246251565e-16;
    const double p0 = ap.a * static_cast<double>(p.x);
    const double p1 = ap.b * static_cast<double>(p.y);
    const double p2 = ap.c * static_cast<double>(p.z);
    const double sum = (p0 + p1) + (p2 + ap.d);
    const double mag = (std::fabs(p0) + std::fabs(p1)) + (std::fabs(p2) + std::fabs(ap.d));
    const double tol = kSideIpEps * mag;
    if (sum > tol) return +1;
    if (sum < -tol) return -1;
    return geom::side(pl, p);
}

inline bool point_in_tri_2d_closed(const geom::IPoint& p, const geom::IPoint& a,
                                   const geom::IPoint& b, const geom::IPoint& c,
                                   geom::Axis ax) noexcept {
    const int o_abc = geom::orient2d(a, b, c, ax);
    if (o_abc == 0) return false;
    const int o0 = geom::orient2d(a, b, p, ax) * o_abc;
    if (o0 < 0) return false;
    const int o1 = geom::orient2d(b, c, p, ax) * o_abc;
    if (o1 < 0) return false;
    const int o2 = geom::orient2d(c, a, p, ax) * o_abc;
    return o2 >= 0;
}

inline bool point_on_seg_2d_closed(const geom::IPoint& p, const geom::IPoint& a,
                                   const geom::IPoint& b, geom::Axis ax) noexcept {
    if (geom::orient2d(a, b, p, ax) != 0) return false;
    const std::int64_t pa[3] = {a.x, a.y, a.z};
    const std::int64_t pb[3] = {b.x, b.y, b.z};
    const std::int64_t pp[3] = {p.x, p.y, p.z};
    for (int k = 0; k < 3; ++k) {
        if (k == static_cast<int>(ax)) continue;
        const std::int64_t lo = std::min(pa[k], pb[k]);
        const std::int64_t hi = std::max(pa[k], pb[k]);
        if (pp[k] < lo || pp[k] > hi) return false;
    }
    return true;
}

inline bool seg_seg_2d_closed(const geom::IPoint& a0, const geom::IPoint& a1,
                              const geom::IPoint& b0, const geom::IPoint& b1,
                              geom::Axis ax) noexcept {
    const int o1 = geom::orient2d(a0, a1, b0, ax);
    const int o2 = geom::orient2d(a0, a1, b1, ax);
    const int o3 = geom::orient2d(b0, b1, a0, ax);
    const int o4 = geom::orient2d(b0, b1, a1, ax);
    if (((o1 > 0 && o2 < 0) || (o1 < 0 && o2 > 0)) && ((o3 > 0 && o4 < 0) || (o3 < 0 && o4 > 0))) {
        return true;
    }
    if (o1 == 0 && point_on_seg_2d_closed(b0, a0, a1, ax)) return true;
    if (o2 == 0 && point_on_seg_2d_closed(b1, a0, a1, ax)) return true;
    if (o3 == 0 && point_on_seg_2d_closed(a0, b0, b1, ax)) return true;
    if (o4 == 0 && point_on_seg_2d_closed(a1, b0, b1, ax)) return true;
    return false;
}

inline bool tri_tri_2d_closed(const geom::IPoint a[3], const geom::IPoint b[3],
                              geom::Axis ax) noexcept {
    for (int i = 0; i < 3; ++i) {
        if (point_in_tri_2d_closed(a[i], b[0], b[1], b[2], ax)) return true;
        if (point_in_tri_2d_closed(b[i], a[0], a[1], a[2], ax)) return true;
    }
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            if (seg_seg_2d_closed(a[i], a[(i + 1) % 3], b[j], b[(j + 1) % 3], ax)) return true;
        }
    }
    return false;
}

/// 2D 厳密「開内部または共有辺を跨ぐ」共平面重複判定（同一ソース自己交差検査用）。
/// 頂点・辺を 1 つだけ共有して外側で接する正常な隣接三角形は false を返す。
inline bool tri_tri_2d_interior_overlap(const geom::IPoint a[3], const geom::IPoint b[3],
                                        geom::Axis ax) noexcept {
    const int oa = geom::orient2d(a[0], a[1], a[2], ax);
    const int ob = geom::orient2d(b[0], b[1], b[2], ax);
    if (oa == 0 || ob == 0) return false;

    // 1. 一方の頂点が他方の【厳密内部】にある
    auto strictly_inside = [&](const geom::IPoint& p, const geom::IPoint t[3], int ot) {
        return geom::orient2d(t[0], t[1], p, ax) * ot > 0 &&
               geom::orient2d(t[1], t[2], p, ax) * ot > 0 &&
               geom::orient2d(t[2], t[0], p, ax) * ot > 0;
    };
    for (int i = 0; i < 3; ++i) {
        if (strictly_inside(a[i], b, ob) || strictly_inside(b[i], a, oa)) return true;
    }
    // 2. 2 辺が【厳密交差】する
    for (int i = 0; i < 3; ++i) {
        const geom::IPoint& p0 = a[i];
        const geom::IPoint& p1 = a[(i + 1) % 3];
        for (int j = 0; j < 3; ++j) {
            const geom::IPoint& q0 = b[j];
            const geom::IPoint& q1 = b[(j + 1) % 3];
            const int s1 = geom::orient2d(p0, p1, q0, ax);
            const int s2 = geom::orient2d(p0, p1, q1, ax);
            const int s3 = geom::orient2d(q0, q1, p0, ax);
            const int s4 = geom::orient2d(q0, q1, p1, ax);
            if (((s1 > 0 && s2 < 0) || (s1 < 0 && s2 > 0)) &&
                ((s3 > 0 && s4 < 0) || (s3 < 0 && s4 > 0))) {
                return true;
            }
        }
    }
    // 3. 一方の辺の中点が他方の厳密内部にある、または完全に一致・折り重なる
    //    辺 (a[i], a[i+1]) の 2 倍重心/中点テストの代わりに、同一直線・同一半平面の判定:
    //    任意の点 (2*x) を使う代わりに、各辺の内側方向を確認する。
    //    a の 3 頂点がすべて closed(b) に含まれる → a ⊆ b なので内部重複あり。
    //    b の 3 頂点がすべて closed(a) に含まれる → b ⊆ a なので内部重複あり。
    bool a_in_b = true, b_in_a = true;
    for (int i = 0; i < 3; ++i) {
        if (!point_in_tri_2d_closed(a[i], b[0], b[1], b[2], ax)) a_in_b = false;
        if (!point_in_tri_2d_closed(b[i], a[0], a[1], a[2], ax)) b_in_a = false;
    }
    if (a_in_b || b_in_a) return true;
    // 4. 辺が一部だけ折り重なる（1 頂点・2 頂点共有で同側に折り返す）ケース:
    //    a の辺 e=(p0,p1) が b の辺 f=(q0,q1) と同一直線上で重なり、
    //    a の対向頂点 p2 と b の対向頂点 q2 が e の【同じ側】にある。
    for (int i = 0; i < 3; ++i) {
        const geom::IPoint& p0 = a[i];
        const geom::IPoint& p1 = a[(i + 1) % 3];
        const geom::IPoint& p2 = a[(i + 2) % 3];
        for (int j = 0; j < 3; ++j) {
            const geom::IPoint& q0 = b[j];
            const geom::IPoint& q1 = b[(j + 1) % 3];
            const geom::IPoint& q2 = b[(j + 2) % 3];
            if (geom::orient2d(p0, p1, q0, ax) != 0 || geom::orient2d(p0, p1, q1, ax) != 0)
                continue;
            // 共線辺どうしが開区間で重なるか
            const int uax = (ax == geom::Axis::X) ? 1 : 0;
            const int vax = (ax == geom::Axis::Z) ? 1 : 2;
            const std::int64_t ap0[3] = {p0.x, p0.y, p0.z}, ap1[3] = {p1.x, p1.y, p1.z};
            const std::int64_t bq0[3] = {q0.x, q0.y, q0.z}, bq1[3] = {q1.x, q1.y, q1.z};
            const int cmp_ax = (ap0[uax] != ap1[uax]) ? uax : vax;
            const std::int64_t alo = std::min(ap0[cmp_ax], ap1[cmp_ax]);
            const std::int64_t ahi = std::max(ap0[cmp_ax], ap1[cmp_ax]);
            const std::int64_t blo = std::min(bq0[cmp_ax], bq1[cmp_ax]);
            const std::int64_t bhi = std::max(bq0[cmp_ax], bq1[cmp_ax]);
            if (std::max(alo, blo) < std::min(ahi, bhi)) {
                const int sp = geom::orient2d(p0, p1, p2, ax);
                const int sq = geom::orient2d(p0, p1, q2, ax);
                if (sp * sq > 0) return true;
            }
        }
    }
    return false;
}

/// 閉集合としての厳密三角形-三角形交差判定（Guigue-Devillers 2003）。
/// 退化三角形（平面が退化）は Disjoint を返す。
inline TriTriRel tri_tri_intersect_closed(const geom::IPoint a[3], const geom::PlaneD& plA,
                                          const geom::detail::PlaneApprox& apA,
                                          const geom::IPoint b[3], const geom::PlaneD& plB,
                                          const geom::detail::PlaneApprox& apB) noexcept {
    int sA[3] = {side_fast(plB, apB, a[0]), side_fast(plB, apB, a[1]), side_fast(plB, apB, a[2])};
    if ((sA[0] > 0 && sA[1] > 0 && sA[2] > 0) || (sA[0] < 0 && sA[1] < 0 && sA[2] < 0)) {
        return TriTriRel::Disjoint;
    }
    if (sA[0] == 0 && sA[1] == 0 && sA[2] == 0) {
        const geom::Axis ax = tri_dominant_axis(plA);
        return tri_tri_2d_closed(a, b, ax) ? TriTriRel::Coplanar : TriTriRel::Disjoint;
    }

    int sB[3] = {side_fast(plA, apA, b[0]), side_fast(plA, apA, b[1]), side_fast(plA, apA, b[2])};
    if ((sB[0] > 0 && sB[1] > 0 && sB[2] > 0) || (sB[0] < 0 && sB[1] < 0 && sB[2] < 0)) {
        return TriTriRel::Disjoint;
    }
    if (sB[0] == 0 && sB[1] == 0 && sB[2] == 0) {
        const geom::Axis ax = tri_dominant_axis(plB);
        return tri_tri_2d_closed(a, b, ax) ? TriTriRel::Coplanar : TriTriRel::Disjoint;
    }

    // 単一頂点が相手平面に載り、残り 2 頂点が同じ厳密側にある（1 点接触）ケース
    auto single_zero_idx = [](const int s[3]) -> int {
        for (int k = 0; k < 3; ++k) {
            const int s1 = s[(k + 1) % 3], s2 = s[(k + 2) % 3];
            if (s[k] == 0 && ((s1 > 0 && s2 > 0) || (s1 < 0 && s2 < 0))) return k;
        }
        return -1;
    };
    const int za = single_zero_idx(sA);
    if (za >= 0) {
        const geom::Axis axB = tri_dominant_axis(plB);
        return point_in_tri_2d_closed(a[za], b[0], b[1], b[2], axB) ? TriTriRel::Transversal
                                                                    : TriTriRel::Disjoint;
    }
    const int zb = single_zero_idx(sB);
    if (zb >= 0) {
        const geom::Axis axA = tri_dominant_axis(plA);
        return point_in_tri_2d_closed(b[zb], a[0], a[1], a[2], axA) ? TriTriRel::Transversal
                                                                    : TriTriRel::Disjoint;
    }

    // 一般横断ケース（辺が相手平面に載る 2 頂点ゼロケースも含む）:
    // 孤立頂点 p0 (s[p0] != 0 かつ残り 2 頂点は反対側または 0) を先頭に置く
    auto pick_lone = [](const int s[3]) -> int {
        for (int k = 0; k < 3; ++k) {
            if (s[k] == 0) continue;
            const int s1 = s[(k + 1) % 3], s2 = s[(k + 2) % 3];
            if (s[k] > 0 && s1 <= 0 && s2 <= 0) return k;
            if (s[k] < 0 && s1 >= 0 && s2 >= 0) return k;
        }
        return 0;
    };
    const int ia = pick_lone(sA);
    const int ib = pick_lone(sB);
    geom::IPoint p0 = a[ia], p1 = a[(ia + 1) % 3], p2 = a[(ia + 2) % 3];
    geom::IPoint q0 = b[ib], q1 = b[(ib + 1) % 3], q2 = b[(ib + 2) % 3];

    // orient3d(p0, p1, p2, q0) > 0 かつ orient3d(q0, q1, q2, p0) > 0 に正規化
    if (geom::orient3d(p0, p1, p2, q0) < 0) std::swap(p1, p2);
    if (geom::orient3d(q0, q1, q2, p0) < 0) std::swap(q1, q2);

    // Guigue-Devillers (2003): T_A ∩ T_B != ∅ ⇔ orient3d(p0,p1,q0,q1) <= 0 ∧ orient3d(p0,p2,q2,q0)
    // <= 0
    if (geom::orient3d(p0, p1, q0, q1) <= 0 && geom::orient3d(p0, p2, q2, q0) <= 0) {
        return TriTriRel::Transversal;
    }
    return TriTriRel::Disjoint;
}

/// 同一ソース内の非自明な自己交差判定（共有辺・共有頂点のみの正常接続は Disjoint）。
inline TriTriRel tri_tri_self_intersect(const mesh::Tri& ta, const mesh::Tri& tb,
                                        const std::vector<geom::IPoint>& verts,
                                        const geom::PlaneD& plA,
                                        const geom::detail::PlaneApprox& apA,
                                        const geom::PlaneD& plB,
                                        const geom::detail::PlaneApprox& apB) noexcept {
    int shared = 0;
    int sa_idx[3] = {-1, -1, -1}, sb_idx[3] = {-1, -1, -1};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            if (ta[i] == tb[j]) {
                sa_idx[shared] = i;
                sb_idx[shared] = j;
                ++shared;
            }
        }
    }
    const geom::IPoint a[3] = {verts[ta[0]], verts[ta[1]], verts[ta[2]]};
    const geom::IPoint b[3] = {verts[tb[0]], verts[tb[1]], verts[tb[2]]};
    if (shared == 0) {
        return tri_tri_intersect_closed(a, plA, apA, b, plB, apB);
    }
    if (shared == 3) {
        return TriTriRel::Coplanar;  // 同一三角形重複
    }
    // 1 または 2 頂点共有: まず共平面チェック
    const int sA0 = side_fast(plB, apB, a[0]);
    const int sA1 = side_fast(plB, apB, a[1]);
    const int sA2 = side_fast(plB, apB, a[2]);
    if (sA0 == 0 && sA1 == 0 && sA2 == 0) {
        const geom::Axis ax = tri_dominant_axis(plA);
        return tri_tri_2d_interior_overlap(a, b, ax) ? TriTriRel::Coplanar : TriTriRel::Disjoint;
    }
    if (shared == 2) {
        // 非共平面で 2 頂点（1 辺）を共有 → 正常な二面角接続、交差は共有辺のみ
        return TriTriRel::Disjoint;
    }
    // shared == 1: 1 頂点のみ共有。非共有辺が相手三角形を貫通／接触するか検査
    const int ua = sa_idx[0];
    const int ub = sb_idx[0];
    const int sA[3] = {sA0, sA1, sA2};
    const int a_opp1 = (ua + 1) % 3, a_opp2 = (ua + 2) % 3;
    const int b_opp1 = (ub + 1) % 3, b_opp2 = (ub + 2) % 3;
    // a の対向辺が plB の厳密片側かつ b の対向辺も plA の厳密片側 → 共有頂点のみで接触
    const int sB1 = side_fast(plA, apA, b[b_opp1]);
    const int sB2 = side_fast(plA, apA, b[b_opp2]);
    if (sA[a_opp1] * sA[a_opp2] > 0 && sB1 * sB2 > 0) return TriTriRel::Disjoint;

    // 対向辺が相手平面を跨ぐ、または非共有頂点が相手平面に載る場合:
    // 共有頂点以外の点が相手三角形と交差するかをチェック
    auto seg_hits_tri_beyond_shared = [&](const geom::IPoint& e0, const geom::IPoint& e1, int se0,
                                          int se1, const geom::IPoint t[3],
                                          const geom::PlaneD& plT) -> bool {
        const geom::Axis axT = tri_dominant_axis(plT);
        if (se0 == 0 && point_in_tri_2d_closed(e0, t[0], t[1], t[2], axT)) return true;
        if (se1 == 0 && point_in_tri_2d_closed(e1, t[0], t[1], t[2], axT)) return true;
        if ((se0 > 0 && se1 < 0) || (se0 < 0 && se1 > 0)) {
            // Plucker orient3d test for segment (e0, e1) hitting closed triangle t
            const int o0 = geom::orient3d(e0, e1, t[0], t[1]);
            const int o1 = geom::orient3d(e0, e1, t[1], t[2]);
            const int o2 = geom::orient3d(e0, e1, t[2], t[0]);
            if ((o0 >= 0 && o1 >= 0 && o2 >= 0) || (o0 <= 0 && o1 <= 0 && o2 <= 0)) return true;
        }
        return false;
    };
    if (seg_hits_tri_beyond_shared(a[a_opp1], a[a_opp2], sA[a_opp1], sA[a_opp2], b, plB)) {
        return TriTriRel::Transversal;
    }
    if (seg_hits_tri_beyond_shared(b[b_opp1], b[b_opp2], sB1, sB2, a, plA)) {
        return TriTriRel::Transversal;
    }
    return TriTriRel::Disjoint;
}

inline bool hpoint_eq(const geom::HPointD& p, const geom::HPointD& q) noexcept {
    return geom::cmp_h(p, q, geom::Axis::X) == 0 && geom::cmp_h(p, q, geom::Axis::Y) == 0 &&
           geom::cmp_h(p, q, geom::Axis::Z) == 0;
}

/// 横断交差する整数三角形 A, B の厳密交差線分 T_A ∩ T_B を抽出する。
/// 戻り値: true なら [out_p0, out_p1] が有効（1 点接触は out_p0 == out_p1）。
inline bool tri_tri_segment_exact(const geom::IPoint a[3], const geom::PlaneD& plA,
                                  const geom::detail::PlaneApprox& apA, const geom::IPoint b[3],
                                  const geom::PlaneD& plB, const geom::detail::PlaneApprox& apB,
                                  geom::HPointD* out_p0, geom::HPointD* out_p1) noexcept {
    // 1. T_A ∩ plB の端点列（最大 2 点）
    auto tri_plane_pts = [](const geom::IPoint t[3], const geom::PlaneD& plT,
                            const geom::PlaneD& plCut, const geom::detail::PlaneApprox& apCut,
                            geom::HPointD pts[2]) -> int {
        const int s[3] = {side_fast(plCut, apCut, t[0]), side_fast(plCut, apCut, t[1]),
                          side_fast(plCut, apCut, t[2])};
        int cnt = 0;
        auto push = [&](const geom::HPointD& h) {
            for (int i = 0; i < cnt; ++i) {
                if (hpoint_eq(pts[i], h)) return;
            }
            if (cnt < 2) pts[cnt++] = h;
        };
        for (int k = 0; k < 3; ++k) {
            if (s[k] == 0) push(geom::to_homogeneous(t[k]));
        }
        for (int k = 0; k < 3; ++k) {
            const int kn = (k + 1) % 3;
            if ((s[k] > 0 && s[kn] < 0) || (s[k] < 0 && s[kn] > 0)) {
                const geom::PlaneD ep = geom::plane_from_edge(t[k], t[kn], plT);
                geom::HPointD h = geom::intersect3(plT, plCut, ep);
                if (arith::sign(h.w) < 0) {
                    h.x = arith::neg(h.x);
                    h.y = arith::neg(h.y);
                    h.z = arith::neg(h.z);
                    h.w = arith::neg(h.w);
                }
                push(h);
            }
        }
        return cnt;
    };

    geom::HPointD pa[2], pb[2];
    const int na = tri_plane_pts(a, plA, plB, apB, pa);
    const int nb = tri_plane_pts(b, plB, plA, apA, pb);
    if (na == 0 || nb == 0) return false;
    if (na == 1) pa[1] = pa[0];
    if (nb == 1) pb[1] = pb[0];

    // 2. 交線方向 N_A × N_B の最大軸（または pa/pb の差が非零な軸）で 1D 厳密区間交差
    geom::Axis lax = geom::Axis::X;
    bool found_axis = false;
    if (na == 2) {
        for (int k = 0; k < 3; ++k) {
            const auto ak = static_cast<geom::Axis>(k);
            if (geom::cmp_h(pa[0], pa[1], ak) != 0) {
                lax = ak;
                found_axis = true;
                break;
            }
        }
    }
    if (!found_axis && nb == 2) {
        for (int k = 0; k < 3; ++k) {
            const auto ak = static_cast<geom::Axis>(k);
            if (geom::cmp_h(pb[0], pb[1], ak) != 0) {
                lax = ak;
                found_axis = true;
                break;
            }
        }
    }
    if (!found_axis) {
        // 双方 1 点
        if (!hpoint_eq(pa[0], pb[0])) return false;
        *out_p0 = pa[0];
        *out_p1 = pa[0];
        return true;
    }

    if (geom::cmp_h(pa[0], pa[1], lax) > 0) std::swap(pa[0], pa[1]);
    if (geom::cmp_h(pb[0], pb[1], lax) > 0) std::swap(pb[0], pb[1]);
    const geom::HPointD& lo = (geom::cmp_h(pa[0], pb[0], lax) >= 0) ? pa[0] : pb[0];
    const geom::HPointD& hi = (geom::cmp_h(pa[1], pb[1], lax) <= 0) ? pa[1] : pb[1];
    if (geom::cmp_h(lo, hi, lax) > 0) return false;
    *out_p0 = lo;
    *out_p1 = hi;
    return true;
}

}  // namespace krisite::csg::detail

#endif  // KRISITE_CSG_TRI_TRI_EXACT_HPP
