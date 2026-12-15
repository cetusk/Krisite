// Krisite — 自己交差の検査（`SPEC-phase3.md` §5.6 の NSI）
//
// **NSI は呼び出し側が宣言するフラグ**ですが、**実データで宣言が偽になりました**
// （`IMPL-phase5.md` §25.2）。この検査は「宣言してよいか」を機械的に確かめます。
//
// ## 何を「自己交差」と呼ぶか
//
// 最適化の安全性が要求するのは、正確には
//
// > **三角形 $T_1$ の相対内部を、同じ source の他の三角形 $T_2$ が横切らない**
//
// です。**隣接三角形が共有辺・共有頂点で接するのは自己交差ではありません。**
// 素朴な三角形–三角形交差判定では**全隣接対が引っかかります。**
//
// ## 健全側に倒します
//
// | | |
// |---|---|
// | **偽陽性**（適正なのに交差と報告） | **許容**。NSI を切るだけ |
// | **偽陰性**（交差を見逃す） | **許さない**。誤って NSI を有効にする |
//
// ## 新しい述語は要りません
//
// `orient3d`（$3b+5$）と `side(edge_plane, IPoint)` だけで組めます。
// **ビット幅の再導出も `widths.hpp` の追加も不要です。**
#ifndef KRISITE_MESH_SELF_INTERSECT_HPP
#define KRISITE_MESH_SELF_INTERSECT_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <vector>

#include "krisite/geom/plane.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::mesh {

/// §5.6 の検査の記録。**「何件を厳密に判定し、何件を保守的に落としたか」**を分けます。
struct SelfIntersectStats {
    std::size_t pairs_broad = 0;       ///< 広域の絞り込みを通った対
    std::size_t rejected_by_side = 0;  ///< 片側にあるので即棄却
    std::size_t coplanar_exact = 0;    ///< 共面として**厳密に**判定した対
    std::size_t shared_edge_ok = 0;    ///< 辺を共有し、対頂点が厳密に片側
    std::size_t shared_vertex_ok = 0;  ///< 頂点のみ共有し、他 2 点が厳密に同じ側
    std::size_t general_exact = 0;     ///< 頂点を共有せず、辺–三角形で厳密に判定
    std::size_t conservative = 0;      ///< **厳密に判定せず、保守的に交差と報告**
    std::size_t hits = 0;              ///< 自己交差と判定した対
};

namespace detail {

/// 三角形の AABB（`int64`）。
struct TriBox {
    std::int64_t lo[3], hi[3];
};

inline TriBox tri_box(const TriMesh& m, const Tri& t) noexcept {
    TriBox b{{0, 0, 0}, {0, 0, 0}};
    for (int k = 0; k < 3; ++k) {
        const geom::IPoint& p = m.vertices[t[static_cast<std::size_t>(k)]];
        const std::int64_t c[3] = {p.x, p.y, p.z};
        for (int a = 0; a < 3; ++a) {
            if (k == 0 || c[a] < b.lo[a]) b.lo[a] = c[a];
            if (k == 0 || c[a] > b.hi[a]) b.hi[a] = c[a];
        }
    }
    return b;
}

inline bool boxes_overlap(const TriBox& x, const TriBox& y) noexcept {
    for (int a = 0; a < 3; ++a) {
        if (x.hi[a] < y.lo[a] || y.hi[a] < x.lo[a]) return false;
    }
    return true;
}

/// 点 `p`（`t` の平面上）が三角形の**どこにあるか**。辺平面の符号で見ます。
///
/// **向きは第 3 頂点で決めます** — `plane_from_edge` は向きを保証しないので、
/// **規約に頼らず実測します。**
///
///   1  … **相対内部**（厳密に中）
///   0  … 境界の上
///  -1  … 外
inline int point_vs_triangle_coplanar(const TriMesh& m, const Tri& t, const geom::PlaneD& sp,
                                      const geom::IPoint& p) noexcept {
    int on_boundary = 0;
    for (int e = 0; e < 3; ++e) {
        const geom::IPoint& a = m.vertices[t[static_cast<std::size_t>(e)]];
        const geom::IPoint& b = m.vertices[t[static_cast<std::size_t>((e + 1) % 3)]];
        const geom::IPoint& c = m.vertices[t[static_cast<std::size_t>((e + 2) % 3)]];
        const geom::PlaneD ep = geom::plane_from_edge(a, b, sp);
        const int inside = geom::side(ep, c);  // 第 3 頂点の側が「内側」
        if (inside == 0) return 0;             // 退化。**保守的に境界とみなす**
        const int sp2 = geom::side(ep, p) * inside;
        if (sp2 < 0) return -1;
        if (sp2 == 0) on_boundary = 1;
    }
    return on_boundary ? 0 : 1;
}

/// 共面の線分 `pq` が三角形 `t` の**相対内部**と交わるか。
///
/// **辺平面で分離できれば交わりません**（等号を許すので、`t` の辺そのものは分離されます）。
inline bool coplanar_segment_hits_interior(const TriMesh& m, const Tri& t, const geom::PlaneD& sp,
                                           const geom::IPoint& p, const geom::IPoint& q) noexcept {
    for (int e = 0; e < 3; ++e) {
        const geom::IPoint& a = m.vertices[t[static_cast<std::size_t>(e)]];
        const geom::IPoint& b = m.vertices[t[static_cast<std::size_t>((e + 1) % 3)]];
        const geom::IPoint& c = m.vertices[t[static_cast<std::size_t>((e + 2) % 3)]];
        const geom::PlaneD ep = geom::plane_from_edge(a, b, sp);
        const int inside = geom::side(ep, c);
        if (inside == 0) continue;
        if (geom::side(ep, p) * inside <= 0 && geom::side(ep, q) * inside <= 0) return false;
    }
    return true;
}

/// 共面な 2 三角形の**相対内部が重なるか**。分離軸（辺平面）で厳密に判定します。
///
/// **2 次元の凸多角形では、両者の辺法線を試せば分離軸定理は完全**です。
/// 共有辺で接する隣接三角形は、その辺の平面が分離軸になります（等号を許すため）。
inline bool coplanar_overlap(const TriMesh& m, const Tri& t1, const geom::PlaneD& sp1,
                             const Tri& t2) noexcept {
    const auto separates = [&](const Tri& ta, const geom::PlaneD& spa, const Tri& tb) {
        for (int e = 0; e < 3; ++e) {
            const geom::IPoint& a = m.vertices[ta[static_cast<std::size_t>(e)]];
            const geom::IPoint& b = m.vertices[ta[static_cast<std::size_t>((e + 1) % 3)]];
            const geom::IPoint& c = m.vertices[ta[static_cast<std::size_t>((e + 2) % 3)]];
            const geom::PlaneD ep = geom::plane_from_edge(a, b, spa);
            const int inside = geom::side(ep, c);
            if (inside == 0) continue;  // 退化した辺。分離軸にしない
            bool all_out = true;
            for (int k = 0; k < 3 && all_out; ++k) {
                if (geom::side(ep, m.vertices[tb[static_cast<std::size_t>(k)]]) * inside > 0) {
                    all_out = false;
                }
            }
            if (all_out) return true;
        }
        return false;
    };
    if (separates(t1, sp1, t2)) return false;
    const geom::PlaneD sp2 =
        geom::plane_from_triangle(m.vertices[t2[0]], m.vertices[t2[1]], m.vertices[t2[2]]);
    if (geom::is_degenerate(sp2)) return true;  // 退化。**保守的に重なりとみなす**
    return !separates(t2, sp2, t1);
}

/// 同次点 `h` が三角形 `t`（の平面上）の**相対内部**にあるか。
///
/// **交線の端点は有理点**になるので、整数版とは別に要ります。
inline int hpoint_vs_triangle(const TriMesh& m, const Tri& t, const geom::PlaneD& sp,
                              const geom::HPointD& h) noexcept {
    int on_boundary = 0;
    for (int e = 0; e < 3; ++e) {
        const geom::IPoint& a = m.vertices[t[static_cast<std::size_t>(e)]];
        const geom::IPoint& b = m.vertices[t[static_cast<std::size_t>((e + 1) % 3)]];
        const geom::IPoint& c = m.vertices[t[static_cast<std::size_t>((e + 2) % 3)]];
        const geom::PlaneD ep = geom::plane_from_edge(a, b, sp);
        const int inside = geom::side(ep, c);
        if (inside == 0) return 0;
        const int sh = geom::side(ep, h) * inside;
        if (sh < 0) return -1;
        if (sh == 0) on_boundary = 1;
    }
    return on_boundary ? 0 : 1;
}

/// 交線（同次座標の端点 2 つ）が三角形の**相対内部**と交わるか。
///
/// **分離軸で判定します。** ある辺平面について両端が閉じた外側にあれば交わりません。
inline bool hsegment_hits_interior(const TriMesh& m, const Tri& t, const geom::PlaneD& sp,
                                   const geom::HPointD& h0, const geom::HPointD& h1) noexcept {
    for (int e = 0; e < 3; ++e) {
        const geom::IPoint& a = m.vertices[t[static_cast<std::size_t>(e)]];
        const geom::IPoint& b = m.vertices[t[static_cast<std::size_t>((e + 1) % 3)]];
        const geom::IPoint& c = m.vertices[t[static_cast<std::size_t>((e + 2) % 3)]];
        const geom::PlaneD ep = geom::plane_from_edge(a, b, sp);
        const int inside = geom::side(ep, c);
        if (inside == 0) continue;
        if (geom::side(ep, h0) * inside <= 0 && geom::side(ep, h1) * inside <= 0) return false;
    }
    return true;
}

/// **`t2` が `t1` の相対内部と交わるか**（非共面の場合）。
///
/// **辺の交差だけを見ると落とします。** 交線の端点が両方とも `t1` の境界に載る配置が
/// あり、そこでは辺の交差がすべて境界上になります（十字に交差した 2 板で実際に踏みました）。
///
/// **交線そのものを構成して判定します。** 端点は
/// `intersect3(support1, support2, edge_plane)` で厳密に作れます。**新しい述語は要りません。**
inline bool crosses_interior(const TriMesh& m, const Tri& t1, const geom::PlaneD& sp1,
                             const Tri& t2, const geom::PlaneD& sp2, const int s2[3]) {
    geom::HPointD ends[2];
    int ne = 0;
    for (int k = 0; k < 3 && ne < 2; ++k) {
        if (s2[k] == 0) {
            ends[ne++] = geom::to_homogeneous(m.vertices[t2[static_cast<std::size_t>(k)]]);
        }
    }
    for (int k = 0; k < 3 && ne < 2; ++k) {
        const int u = k, v = (k + 1) % 3;
        if (s2[u] == 0 || s2[v] == 0 || s2[u] == s2[v]) continue;
        const geom::IPoint& p = m.vertices[t2[static_cast<std::size_t>(u)]];
        const geom::IPoint& q = m.vertices[t2[static_cast<std::size_t>(v)]];
        const geom::PlaneD ep = geom::plane_from_edge(p, q, sp2);
        ends[ne++] = geom::intersect3(sp1, sp2, ep);
    }
    if (ne == 0) return false;
    if (ne == 1) return hpoint_vs_triangle(m, t1, sp1, ends[0]) > 0;
    return hsegment_hits_interior(m, t1, sp1, ends[0], ends[1]);
}

}  // namespace detail

/// **自己交差しているか**（`SPEC-phase3.md` §5.6）。**健全側に倒します。**
///
/// 真を返したら「NSI を宣言してはいけない」。偽なら宣言してよい。
inline bool is_self_intersecting(const TriMesh& m, SelfIntersectStats* stats = nullptr) {
    SelfIntersectStats st;
    const std::size_t nt = m.triangles.size();
    if (nt < 2) {
        if (stats != nullptr) *stats = st;
        return false;
    }

    std::vector<detail::TriBox> boxes(nt);
    std::vector<geom::PlaneD> planes(nt);
    std::int64_t lo[3] = {0, 0, 0}, hi[3] = {0, 0, 0};
    for (std::size_t i = 0; i < nt; ++i) {
        boxes[i] = detail::tri_box(m, m.triangles[i]);
        const Tri& t = m.triangles[i];
        planes[i] = geom::plane_from_triangle(m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]]);
        for (int a = 0; a < 3; ++a) {
            if (i == 0 || boxes[i].lo[a] < lo[a]) lo[a] = boxes[i].lo[a];
            if (i == 0 || boxes[i].hi[a] > hi[a]) hi[a] = boxes[i].hi[a];
        }
    }

    // ---- 広域の絞り込み（3 次元の一様格子）----
    std::uint32_t r = 1;
    while (static_cast<std::size_t>(r) * r * r < nt && r < 64) ++r;
    std::int64_t step[3];
    for (int a = 0; a < 3; ++a) {
        const std::int64_t span = hi[a] - lo[a];
        step[a] = (span + r - 1) / r;
        if (step[a] < 1) step[a] = 1;
    }
    const auto cell_of = [&](std::int64_t x, int a) -> std::uint32_t {
        if (x <= lo[a]) return 0;
        const std::uint64_t k =
            static_cast<std::uint64_t>(x - lo[a]) / static_cast<std::uint64_t>(step[a]);
        return (k >= r) ? (r - 1) : static_cast<std::uint32_t>(k);
    };
    const std::size_t ncells =
        static_cast<std::size_t>(r) * static_cast<std::size_t>(r) * static_cast<std::size_t>(r);
    struct CellSpan {
        std::uint8_t x0, x1, y0, y1, z0, z1;
    };
    std::vector<CellSpan> spans(nt);
    std::vector<std::uint32_t> cell_off(ncells + 1, 0);
    for (std::size_t i = 0; i < nt; ++i) {
        const auto x0 = static_cast<std::uint8_t>(cell_of(boxes[i].lo[0], 0));
        const auto x1 = static_cast<std::uint8_t>(cell_of(boxes[i].hi[0], 0));
        const auto y0 = static_cast<std::uint8_t>(cell_of(boxes[i].lo[1], 1));
        const auto y1 = static_cast<std::uint8_t>(cell_of(boxes[i].hi[1], 1));
        const auto z0 = static_cast<std::uint8_t>(cell_of(boxes[i].lo[2], 2));
        const auto z1 = static_cast<std::uint8_t>(cell_of(boxes[i].hi[2], 2));
        spans[i] = CellSpan{x0, x1, y0, y1, z0, z1};
        for (std::uint32_t z = z0; z <= z1; ++z) {
            const std::uint32_t zr = z * r;
            for (std::uint32_t y = y0; y <= y1; ++y) {
                const std::uint32_t base = (zr + y) * r;
                for (std::uint32_t x = x0; x <= x1; ++x) ++cell_off[base + x + 1];
            }
        }
    }
    for (std::size_t c = 0; c < ncells; ++c) cell_off[c + 1] += cell_off[c];
    std::vector<std::uint32_t> cell_tris(cell_off[ncells]);
    std::vector<std::uint32_t> cell_cur(cell_off.begin(),
                                        cell_off.begin() + static_cast<std::ptrdiff_t>(ncells));
    for (std::size_t i = 0; i < nt; ++i) {
        const CellSpan sp = spans[i];
        const auto ti = static_cast<std::uint32_t>(i);
        for (std::uint32_t z = sp.z0; z <= sp.z1; ++z) {
            const std::uint32_t zr = z * r;
            for (std::uint32_t y = sp.y0; y <= sp.y1; ++y) {
                const std::uint32_t base = (zr + y) * r;
                for (std::uint32_t x = sp.x0; x <= sp.x1; ++x) {
                    cell_tris[cell_cur[base + x]++] = ti;
                }
            }
        }
    }

    std::vector<char> plane_degen(nt);
#if !defined(KRISITE_COUNT_PREDICATES)
    struct PlaneApproxD {
        double a, b, c, d;
    };
    std::vector<PlaneApproxD> pl_approx(nt);
    for (std::size_t i = 0; i < nt; ++i) {
        plane_degen[i] = geom::is_degenerate(planes[i]) ? 1 : 0;
        pl_approx[i] = PlaneApproxD{geom::detail::to_double_approx(planes[i].a),
                                    geom::detail::to_double_approx(planes[i].b),
                                    geom::detail::to_double_approx(planes[i].c),
                                    geom::detail::to_double_approx(planes[i].d)};
    }
    auto fast_side_ip = [&](std::size_t pi, const geom::IPoint& pt) noexcept -> int {
        const PlaneApproxD& pa = pl_approx[pi];
        const double p0 = pa.a * static_cast<double>(pt.x);
        const double p1 = pa.b * static_cast<double>(pt.y);
        const double p2 = pa.c * static_cast<double>(pt.z);
        const double sum = (p0 + p1) + (p2 + pa.d);
        const double mag = (std::fabs(p0) + std::fabs(p1)) + (std::fabs(p2) + std::fabs(pa.d));
        constexpr double kEps = 64.0 * 1.1102230246251565e-16;
        if (std::isfinite(mag) && std::fabs(sum) > kEps * mag) return (sum > 0.0) ? +1 : -1;
        return geom::side(planes[pi], pt);
    };
#else
    for (std::size_t i = 0; i < nt; ++i) plane_degen[i] = geom::is_degenerate(planes[i]) ? 1 : 0;
    auto fast_side_ip = [&](std::size_t pi, const geom::IPoint& pt) noexcept -> int {
        return geom::side(planes[pi], pt);
    };
#endif

    // ---- 対ごとの厳密な判定（フラット CSR 格子 + スタンプ重複排除）----
    std::vector<std::uint32_t> seen(nt, 0);
    std::vector<std::uint32_t> cand;
    std::uint32_t stamp = 0;
    for (std::size_t i = 0; i < nt; ++i) {
        ++stamp;
        if (stamp == 0) {
            seen.assign(nt, 0);
            stamp = 1;
        }
        cand.clear();
        const CellSpan sp = spans[i];
        const detail::TriBox& bi = boxes[i];
        for (std::uint32_t z = sp.z0; z <= sp.z1; ++z) {
            const std::uint32_t zr = z * r;
            for (std::uint32_t y = sp.y0; y <= sp.y1; ++y) {
                const std::uint32_t base = (zr + y) * r;
                for (std::uint32_t x = sp.x0; x <= sp.x1; ++x) {
                    const std::uint32_t cidx = base + x;
                    const std::uint32_t cb = cell_off[cidx];
                    const std::uint32_t ce = cell_off[cidx + 1];
                    for (std::uint32_t p = cb; p < ce; ++p) {
                        const std::uint32_t j = cell_tris[p];
                        if (j <= i || seen[j] == stamp) continue;
                        seen[j] = stamp;
                        if (detail::boxes_overlap(bi, boxes[j])) cand.push_back(j);
                    }
                }
            }
        }

        const Tri& t1 = m.triangles[i];
        const bool deg_i = (plane_degen[i] != 0);
        for (std::uint32_t j : cand) {
            ++st.pairs_broad;
            const Tri& t2 = m.triangles[j];
            if (deg_i || plane_degen[j] != 0) {
                ++st.conservative;
                ++st.hits;
                continue;
            }
            int s2[3];
            int nz = 0, npos = 0, nneg = 0;
            for (int k2 = 0; k2 < 3; ++k2) {
                s2[k2] = fast_side_ip(i, m.vertices[t2[static_cast<std::size_t>(k2)]]);
                if (s2[k2] == 0) {
                    ++nz;
                } else if (s2[k2] > 0) {
                    ++npos;
                } else {
                    ++nneg;
                }
            }
            if (nz == 0 && (npos == 3 || nneg == 3)) {  // 厳密に片側
                ++st.rejected_by_side;
                continue;
            }
            if (nz == 3) {  // 共面 → 厳密に 2D の重なりを見る
                ++st.coplanar_exact;
                if (detail::coplanar_overlap(m, t1, planes[i], t2)) ++st.hits;
                continue;
            }
            int n_shared = 0;
            for (int a = 0; a < 3; ++a) {
                const VertexId va = t1[static_cast<std::size_t>(a)];
                if (va == t2[0] || va == t2[1] || va == t2[2]) ++n_shared;
            }
            if (n_shared == 2 && nz == 2) {
                // 共有辺上の 2 頂点のみが平面上にあり、第 3 頂点は厳密に片側 →
                // 共有辺以外で交わらない
                ++st.shared_edge_ok;
                continue;
            }
            if (n_shared == 1 && nz == 1 && (npos == 2 || nneg == 2)) {
                // 共有頂点 1 点のみが平面上にあり、残る 2 頂点は厳密に同側 →
                // 共有頂点以外で交わらない
                ++st.shared_vertex_ok;
                continue;
            }
            int s1[3];
            int nz1 = 0, npos1 = 0, nneg1 = 0;
            for (int k2 = 0; k2 < 3; ++k2) {
                s1[k2] = fast_side_ip(j, m.vertices[t1[static_cast<std::size_t>(k2)]]);
                if (s1[k2] == 0) {
                    ++nz1;
                } else if (s1[k2] > 0) {
                    ++npos1;
                } else {
                    ++nneg1;
                }
            }
            if (nz1 == 0 && (npos1 == 3 || nneg1 == 3)) {
                ++st.rejected_by_side;
                continue;
            }
            if (n_shared == 1 && nz1 == 1 && (npos1 == 2 || nneg1 == 2)) {
                ++st.shared_vertex_ok;
                continue;
            }

            // **交線を構成して、相手の相対内部に入るかを見ます。厳密です。**
            ++st.general_exact;
            const bool hit = detail::crosses_interior(m, t1, planes[i], t2, planes[j], s2) ||
                             detail::crosses_interior(m, t2, planes[j], t1, planes[i], s1);
            if (hit) ++st.hits;
        }
        if (st.hits != 0) break;  // **1 件見つかれば十分**（宣言できない）
    }
    if (stats != nullptr) *stats = st;
    return st.hits != 0;
}

}  // namespace krisite::mesh

#endif  // KRISITE_MESH_SELF_INTERSECT_HPP
