// Krisite — Step 2/3 厳密閉集合 三角形-三角形交差判定 & Tier-1 LPI 交差線分抽出
//
// Guigue-Devillers (2003) の 3D 厳密判定 + 共平面 2D 閉交差判定をすべて固定幅厳密整数演算
// (`orient3d`, `orient2d`, `side`) + binary64 厳密誤差上界フィルタで実装する。
// Step 3: コア閉交差述語はすべて `KRISITE_HD` 化されており、CPU と CUDA GPU で
// 100% 同一の数式・ビット完全一致を共有する。
#ifndef KRISITE_CSG_TRI_TRI_EXACT_HPP
#define KRISITE_CSG_TRI_TRI_EXACT_HPP

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

#include "krisite/arith/fixed_int.hpp"
#include "krisite/geom/hybrid_point.hpp"
#include "krisite/geom/plane.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::csg::detail {

enum class TriTriRel : std::uint8_t {
    Disjoint = 0,
    Transversal = 1,  ///< 非共平面で閉集合として交差（1 点・辺接触・横断線分）
    Coplanar = 2,     ///< 共平面かつ 2D 閉集合として重なりあり
};

KRISITE_HD inline std::int64_t hd_min_i64(std::int64_t a, std::int64_t b) noexcept {
    return (a < b) ? a : b;
}

KRISITE_HD inline std::int64_t hd_max_i64(std::int64_t a, std::int64_t b) noexcept {
    return (a > b) ? a : b;
}

KRISITE_HD inline double hd_fabs(double x) noexcept {
#ifdef __CUDA_ARCH__
    return fabs(x);
#else
    return std::fabs(x);
#endif
}

KRISITE_HD inline bool hd_isfinite(double x) noexcept {
#ifdef __CUDA_ARCH__
    return isfinite(x);
#else
    return std::isfinite(x);
#endif
}

KRISITE_HD inline void hd_swap_ip(geom::IPoint& a, geom::IPoint& b) noexcept {
    const geom::IPoint t = a;
    a = b;
    b = t;
}

/// FP64 厳密フィルタ前置 `side(pl, pt)`（CPU / CUDA 共通）。
KRISITE_HD inline int side_fast(const geom::PlaneD& pl, const geom::detail::PlaneApprox& pa,
                                const geom::IPoint& pt) noexcept {
    constexpr double kEps = 64.0 * 1.1102230246251565e-16;
    const double p0 = pa.a * static_cast<double>(pt.x);
    const double p1 = pa.b * static_cast<double>(pt.y);
    const double p2 = pa.c * static_cast<double>(pt.z);
    const double sum = (p0 + p1) + (p2 + pa.d);
    const double mag = (hd_fabs(p0) + hd_fabs(p1)) + (hd_fabs(p2) + hd_fabs(pa.d));
    if (hd_isfinite(mag) && hd_fabs(sum) > kEps * mag) return (sum > 0.0) ? 1 : -1;
    return geom::side(pl, pt);
}

/// 平面の主軸（|nx|, |ny|, |nz| 最大、同点は X > Y > Z の厳密タイブレーク）。
KRISITE_HD inline geom::Axis tri_dominant_axis(const geom::PlaneD& pl) noexcept {
    const auto ax = arith::is_negative(pl.a) ? arith::neg(pl.a) : pl.a;
    const auto ay = arith::is_negative(pl.b) ? arith::neg(pl.b) : pl.b;
    const auto az = arith::is_negative(pl.c) ? arith::neg(pl.c) : pl.c;
    if (arith::cmp(ax, ay) >= 0 && arith::cmp(ax, az) >= 0) return geom::Axis::X;
    if (arith::cmp(ay, az) >= 0) return geom::Axis::Y;
    return geom::Axis::Z;
}

/// 2D 投影（軸 `ax` を落とす）での閉三角形内包判定。
KRISITE_HD inline bool point_in_tri_2d_closed(const geom::IPoint& p, const geom::IPoint& a,
                                              const geom::IPoint& b, const geom::IPoint& c,
                                              geom::Axis ax) noexcept {
    const int o0 = geom::orient2d(a, b, p, ax);
    const int o1 = geom::orient2d(b, c, p, ax);
    const int o2 = geom::orient2d(c, a, p, ax);
    const bool has_pos = (o0 > 0 || o1 > 0 || o2 > 0);
    const bool has_neg = (o0 < 0 || o1 < 0 || o2 < 0);
    return !(has_pos && has_neg);
}

/// 2D 投影での閉線分上判定（前提: p, a, b は共線）。
KRISITE_HD inline bool point_on_seg_2d_closed(const geom::IPoint& p, const geom::IPoint& a,
                                              const geom::IPoint& b, geom::Axis ax) noexcept {
    const int u = (ax == geom::Axis::X) ? 1 : 0;
    const int v = (ax == geom::Axis::Z) ? 1 : 2;
    const std::int64_t ap[3] = {p.x, p.y, p.z};
    const std::int64_t aa[3] = {a.x, a.y, a.z};
    const std::int64_t ab[3] = {b.x, b.y, b.z};
    return ap[u] >= hd_min_i64(aa[u], ab[u]) && ap[u] <= hd_max_i64(aa[u], ab[u]) &&
           ap[v] >= hd_min_i64(aa[v], ab[v]) && ap[v] <= hd_max_i64(aa[v], ab[v]);
}

/// 2D 投影での閉線分-閉線分交差判定。
KRISITE_HD inline bool seg_seg_2d_closed(const geom::IPoint& a0, const geom::IPoint& a1,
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

KRISITE_HD inline bool tri_tri_2d_closed(const geom::IPoint a[3], const geom::IPoint b[3],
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

KRISITE_HD inline bool strictly_inside_2d(const geom::IPoint& p, const geom::IPoint t[3], int ot,
                                          geom::Axis ax) noexcept {
    return geom::orient2d(t[0], t[1], p, ax) * ot > 0 &&
           geom::orient2d(t[1], t[2], p, ax) * ot > 0 && geom::orient2d(t[2], t[0], p, ax) * ot > 0;
}

/// 2D 厳密「開内部または共有辺を跨ぐ」共平面重複判定（同一ソース自己交差検査用）。
KRISITE_HD inline bool tri_tri_2d_interior_overlap(const geom::IPoint a[3], const geom::IPoint b[3],
                                                   geom::Axis ax) noexcept {
    const int oa = geom::orient2d(a[0], a[1], a[2], ax);
    const int ob = geom::orient2d(b[0], b[1], b[2], ax);
    if (oa == 0 || ob == 0) return false;

    for (int i = 0; i < 3; ++i) {
        if (strictly_inside_2d(a[i], b, ob, ax) || strictly_inside_2d(b[i], a, oa, ax)) return true;
    }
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
    bool a_in_b = true, b_in_a = true;
    for (int i = 0; i < 3; ++i) {
        if (!point_in_tri_2d_closed(a[i], b[0], b[1], b[2], ax)) a_in_b = false;
        if (!point_in_tri_2d_closed(b[i], a[0], a[1], a[2], ax)) b_in_a = false;
    }
    if (a_in_b || b_in_a) return true;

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
            const int uax = (ax == geom::Axis::X) ? 1 : 0;
            const int vax = (ax == geom::Axis::Z) ? 1 : 2;
            const std::int64_t ap0[3] = {p0.x, p0.y, p0.z}, ap1[3] = {p1.x, p1.y, p1.z};
            const std::int64_t bq0[3] = {q0.x, q0.y, q0.z}, bq1[3] = {q1.x, q1.y, q1.z};
            const int cmp_ax = (ap0[uax] != ap1[uax]) ? uax : vax;
            const std::int64_t alo = hd_min_i64(ap0[cmp_ax], ap1[cmp_ax]);
            const std::int64_t ahi = hd_max_i64(ap0[cmp_ax], ap1[cmp_ax]);
            const std::int64_t blo = hd_min_i64(bq0[cmp_ax], bq1[cmp_ax]);
            const std::int64_t bhi = hd_max_i64(bq0[cmp_ax], bq1[cmp_ax]);
            if (hd_max_i64(alo, blo) < hd_min_i64(ahi, bhi)) {
                const int sp = geom::orient2d(p0, p1, p2, ax);
                const int sq = geom::orient2d(p0, p1, q2, ax);
                if (sp * sq > 0) return true;
            }
        }
    }
    return false;
}

KRISITE_HD inline int single_zero_idx_hd(const int s[3]) noexcept {
    for (int k = 0; k < 3; ++k) {
        const int s1 = s[(k + 1) % 3], s2 = s[(k + 2) % 3];
        if (s[k] == 0 && ((s1 > 0 && s2 > 0) || (s1 < 0 && s2 < 0))) return k;
    }
    return -1;
}

KRISITE_HD inline int pick_lone_hd(const int s[3]) noexcept {
    for (int k = 0; k < 3; ++k) {
        if (s[k] == 0) continue;
        const int s1 = s[(k + 1) % 3], s2 = s[(k + 2) % 3];
        if (s[k] > 0 && s1 <= 0 && s2 <= 0) return k;
        if (s[k] < 0 && s1 >= 0 && s2 >= 0) return k;
    }
    return 0;
}

/// 閉集合としての厳密三角形-三角形交差判定（Guigue-Devillers 2003, CPU / CUDA 共通）。
KRISITE_HD inline TriTriRel tri_tri_intersect_closed(
    const geom::IPoint a[3], const geom::PlaneD& plA, const geom::detail::PlaneApprox& apA,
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

    const int za = single_zero_idx_hd(sA);
    if (za >= 0) {
        const geom::Axis axB = tri_dominant_axis(plB);
        return point_in_tri_2d_closed(a[za], b[0], b[1], b[2], axB) ? TriTriRel::Transversal
                                                                    : TriTriRel::Disjoint;
    }
    const int zb = single_zero_idx_hd(sB);
    if (zb >= 0) {
        const geom::Axis axA = tri_dominant_axis(plA);
        return point_in_tri_2d_closed(b[zb], a[0], a[1], a[2], axA) ? TriTriRel::Transversal
                                                                    : TriTriRel::Disjoint;
    }

    const int ia = pick_lone_hd(sA);
    const int ib = pick_lone_hd(sB);
    geom::IPoint p0 = a[ia], p1 = a[(ia + 1) % 3], p2 = a[(ia + 2) % 3];
    geom::IPoint q0 = b[ib], q1 = b[(ib + 1) % 3], q2 = b[(ib + 2) % 3];

    if (geom::orient3d(p0, p1, p2, q0) < 0) hd_swap_ip(p1, p2);
    if (geom::orient3d(q0, q1, q2, p0) < 0) hd_swap_ip(q1, q2);

    if (geom::orient3d(p0, p1, q0, q1) <= 0 && geom::orient3d(p0, p2, q2, q0) <= 0) {
        return TriTriRel::Transversal;
    }
    return TriTriRel::Disjoint;
}

KRISITE_HD inline bool seg_hits_tri_beyond_shared_hd(const geom::IPoint& e0, const geom::IPoint& e1,
                                                     int se0, int se1, const geom::IPoint t[3],
                                                     const geom::PlaneD& plT) noexcept {
    const geom::Axis axT = tri_dominant_axis(plT);
    if (se0 == 0 && point_in_tri_2d_closed(e0, t[0], t[1], t[2], axT)) return true;
    if (se1 == 0 && point_in_tri_2d_closed(e1, t[0], t[1], t[2], axT)) return true;
    if ((se0 > 0 && se1 < 0) || (se0 < 0 && se1 > 0)) {
        const int o0 = geom::orient3d(e0, e1, t[0], t[1]);
        const int o1 = geom::orient3d(e0, e1, t[1], t[2]);
        const int o2 = geom::orient3d(e0, e1, t[2], t[0]);
        if ((o0 >= 0 && o1 >= 0 && o2 >= 0) || (o0 <= 0 && o1 <= 0 && o2 <= 0)) return true;
    }
    return false;
}

/// 同一ソース内の非自明な自己交差判定（ポインタ版、CPU / CUDA 共通）。
KRISITE_HD inline TriTriRel tri_tri_self_intersect_ptr(
    const mesh::Tri& ta, const mesh::Tri& tb, const geom::IPoint* verts, const geom::PlaneD& plA,
    const geom::detail::PlaneApprox& apA, const geom::PlaneD& plB,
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
        return TriTriRel::Coplanar;
    }
    if (shared == 2) {
        // 2 shared vertices lie identically on plB (side == 0); only test the 1 unshared vertex!
        const int ua_only = 3 - sa_idx[0] - sa_idx[1];
        if (side_fast(plB, apB, a[ua_only]) != 0) return TriTriRel::Disjoint;
        const geom::Axis ax = tri_dominant_axis(plA);
        return tri_tri_2d_interior_overlap(a, b, ax) ? TriTriRel::Coplanar : TriTriRel::Disjoint;
    }
    // shared == 1: shared vertex a[ua] == b[ub] lies identically on both plA and plB (side == 0).
    const int ua = sa_idx[0];
    const int ub = sb_idx[0];
    const int a_opp1 = (ua + 1) % 3, a_opp2 = (ua + 2) % 3;
    const int sA1 = side_fast(plB, apB, a[a_opp1]);
    const int sA2 = side_fast(plB, apB, a[a_opp2]);
    // If both unshared vertices of ta lie strictly on the same side of plB, ta ∩ plB == {a[ua]}!
    if ((sA1 > 0 && sA2 > 0) || (sA1 < 0 && sA2 < 0)) return TriTriRel::Disjoint;
    if (sA1 == 0 && sA2 == 0) {
        const geom::Axis ax = tri_dominant_axis(plA);
        return tri_tri_2d_interior_overlap(a, b, ax) ? TriTriRel::Coplanar : TriTriRel::Disjoint;
    }
    const int b_opp1 = (ub + 1) % 3, b_opp2 = (ub + 2) % 3;
    const int sB1 = side_fast(plA, apA, b[b_opp1]);
    const int sB2 = side_fast(plA, apA, b[b_opp2]);
    if ((sB1 > 0 && sB2 > 0) || (sB1 < 0 && sB2 < 0)) return TriTriRel::Disjoint;

    if (seg_hits_tri_beyond_shared_hd(a[a_opp1], a[a_opp2], sA1, sA2, b, plB)) {
        return TriTriRel::Transversal;
    }
    if (seg_hits_tri_beyond_shared_hd(b[b_opp1], b[b_opp2], sB1, sB2, a, plA)) {
        return TriTriRel::Transversal;
    }
    return TriTriRel::Disjoint;
}

/// 同一ソース内の非自明な自己交差判定（vector オーバーロード）。
inline TriTriRel tri_tri_self_intersect(const mesh::Tri& ta, const mesh::Tri& tb,
                                        const std::vector<geom::IPoint>& verts,
                                        const geom::PlaneD& plA,
                                        const geom::detail::PlaneApprox& apA,
                                        const geom::PlaneD& plB,
                                        const geom::detail::PlaneApprox& apB) noexcept {
    return tri_tri_self_intersect_ptr(ta, tb, verts.data(), plA, apA, plB, apB);
}

inline bool hpoint_eq(const geom::HPointD& p, const geom::HPointD& q) noexcept {
    return geom::cmp_h(p, q, geom::Axis::X) == 0 && geom::cmp_h(p, q, geom::Axis::Y) == 0 &&
           geom::cmp_h(p, q, geom::Axis::Z) == 0;
}

/// 横断交差する整数三角形 A, B の厳密交差線分 T_A ∩ T_B を Tier 0 (IPoint) / Tier 1 (LPI)
/// で抽出する。 Step 3: 3 平面交点 intersect3 (194ns) を完全に排し、2 リム LPI (~15ns) + cmp_lpi
/// で厳密抽出。
inline bool tri_tri_segment_lpi(const geom::IPoint a[3], const geom::PlaneD& plA,
                                const geom::detail::PlaneApprox& apA, const geom::IPoint b[3],
                                const geom::PlaneD& plB, const geom::detail::PlaneApprox& apB,
                                geom::LpiPoint* out_l0, geom::LpiPoint* out_l1,
                                bool* out_ip0 = nullptr, geom::IPoint* out_p0_ip = nullptr,
                                bool* out_ip1 = nullptr,
                                geom::IPoint* out_p1_ip = nullptr) noexcept {
    struct EndPt {
        geom::LpiPoint lp{};
        bool is_ip = false;
        geom::IPoint ip{};
    };
    auto tri_plane_pts = [](const geom::IPoint t[3], const geom::PlaneD& plCut,
                            const geom::detail::PlaneApprox& apCut, EndPt pts[2]) -> int {
        const int s[3] = {side_fast(plCut, apCut, t[0]), side_fast(plCut, apCut, t[1]),
                          side_fast(plCut, apCut, t[2])};
        int cnt = 0;
        auto push = [&](const EndPt& ep) {
            for (int i = 0; i < cnt; ++i) {
                if (geom::lpi_eq(pts[i].lp, ep.lp)) {
                    if (ep.is_ip && !pts[i].is_ip) {
                        pts[i].is_ip = true;
                        pts[i].ip = ep.ip;
                    }
                    return;
                }
            }
            if (cnt < 2) pts[cnt++] = ep;
        };
        for (int k = 0; k < 3; ++k) {
            if (s[k] == 0) push(EndPt{geom::lpi_from_ipoint(t[k]), true, t[k]});
        }
        for (int k = 0; k < 3; ++k) {
            const int kn = (k + 1) % 3;
            if ((s[k] > 0 && s[kn] < 0) || (s[k] < 0 && s[kn] > 0)) {
                push(EndPt{geom::lpi_from_edge_plane(t[k], t[kn], plCut), false, {}});
            }
        }
        return cnt;
    };

    EndPt pa[2], pb[2];
    const int na = tri_plane_pts(a, plB, apB, pa);
    const int nb = tri_plane_pts(b, plA, apA, pb);
    if (na == 0 || nb == 0) return false;
    if (na == 1) pa[1] = pa[0];
    if (nb == 1) pb[1] = pb[0];

    geom::Axis lax = geom::Axis::X;
    bool found_axis = false;
    if (na == 2) {
        for (int k = 0; k < 3; ++k) {
            const auto ak = static_cast<geom::Axis>(k);
            if (geom::cmp_lpi(pa[0].lp, pa[1].lp, ak) != 0) {
                lax = ak;
                found_axis = true;
                break;
            }
        }
    }
    if (!found_axis && nb == 2) {
        for (int k = 0; k < 3; ++k) {
            const auto ak = static_cast<geom::Axis>(k);
            if (geom::cmp_lpi(pb[0].lp, pb[1].lp, ak) != 0) {
                lax = ak;
                found_axis = true;
                break;
            }
        }
    }
    if (!found_axis) {
        if (!geom::lpi_eq(pa[0].lp, pb[0].lp)) return false;
        const EndPt& r = pa[0].is_ip ? pa[0] : pb[0];
        *out_l0 = r.lp;
        *out_l1 = r.lp;
        if (out_ip0) *out_ip0 = r.is_ip;
        if (out_p0_ip) *out_p0_ip = r.ip;
        if (out_ip1) *out_ip1 = r.is_ip;
        if (out_p1_ip) *out_p1_ip = r.ip;
        return true;
    }

    if (geom::cmp_lpi(pa[0].lp, pa[1].lp, lax) > 0) std::swap(pa[0], pa[1]);
    if (geom::cmp_lpi(pb[0].lp, pb[1].lp, lax) > 0) std::swap(pb[0], pb[1]);
    const int c_lo = geom::cmp_lpi(pa[0].lp, pb[0].lp, lax);
    const EndPt& lo = (c_lo > 0) ? pa[0] : (c_lo < 0) ? pb[0] : (pa[0].is_ip ? pa[0] : pb[0]);
    const int c_hi = geom::cmp_lpi(pa[1].lp, pb[1].lp, lax);
    const EndPt& hi = (c_hi < 0) ? pa[1] : (c_hi > 0) ? pb[1] : (pa[1].is_ip ? pa[1] : pb[1]);
    if (geom::cmp_lpi(lo.lp, hi.lp, lax) > 0) return false;
    *out_l0 = lo.lp;
    *out_l1 = hi.lp;
    if (out_ip0) *out_ip0 = lo.is_ip;
    if (out_p0_ip) *out_p0_ip = lo.ip;
    if (out_ip1) *out_ip1 = hi.is_ip;
    if (out_p1_ip) *out_p1_ip = hi.ip;
    return true;
}

/// 互換ラッパ: HPointD として厳密交差線分 T_A ∩ T_B を返す（内部は 2 リム LPI を使用）。
inline bool tri_tri_segment_exact(const geom::IPoint a[3], const geom::PlaneD& plA,
                                  const geom::detail::PlaneApprox& apA, const geom::IPoint b[3],
                                  const geom::PlaneD& plB, const geom::detail::PlaneApprox& apB,
                                  geom::HPointD* out_p0, geom::HPointD* out_p1) noexcept {
    geom::LpiPoint l0{}, l1{};
    if (!tri_tri_segment_lpi(a, plA, apA, b, plB, apB, &l0, &l1)) return false;
    *out_p0 = geom::to_hpoint(l0);
    *out_p1 = geom::to_hpoint(l1);
    return true;
}

}  // namespace krisite::csg::detail

#endif  // KRISITE_CSG_TRI_TRI_EXACT_HPP
