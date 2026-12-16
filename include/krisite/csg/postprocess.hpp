// Krisite — 出力メッシュ後処理: 共平面の再併合（§6.4）と安全な Snap Rounding（§6.5）
//
// Phase 7 (v0.3.0):
// - merge_coplanar(): 同一支持平面上の細分化三角形を厳密 2D 耳切り（orient2d_hhh）で
//   再併合し、水密な 2-多様体位相と厳密幾何（および任意で由来タグ境界）を保ったまま面数を削減。
// - snap_round_integer() / to_float_mesh(): 構成点 HPointD を整数格子・浮動小数点へ
//   丸め戻し、面反転・退化・自己交差・位相破綻を厳密検査・報告（任意で反復修復）する。
#ifndef KRISITE_CSG_POSTPROCESS_HPP
#define KRISITE_CSG_POSTPROCESS_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "krisite/arith/ops.hpp"
#include "krisite/csg/polysoup.hpp"
#include "krisite/csg/to_mesh.hpp"
#include "krisite/geom/plane.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/geom/quantize.hpp"
#include "krisite/mesh/self_intersect.hpp"
#include "krisite/mesh/topology.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::csg {

namespace post_detail {

/// 3 つの同次構成点 HPointD の投影面 (proj_axis 垂直面) における厳密 2D 向き符号 (+1 / 0 / -1)。
///
/// 巡回軸 (u, v) = ((ax+1)%3, (ax+2)%3) に対し、
///   det([[u0, v0, w0], [u1, v1, w1], [u2, v2, w2]]) * sign(w0) * sign(w1) * sign(w2)
/// の符号を固定幅厳密整数 arith::det3 で計算する（丸め誤差ゼロ）。
inline int orient2d_hhh(const geom::HPointD& p0, const geom::HPointD& p1, const geom::HPointD& p2,
                        geom::Axis proj_axis) noexcept {
    constexpr std::size_t L = geom::limbs::kHomoXyz;
    const auto comp_axis = [](const geom::HPointD& p, geom::Axis ax) noexcept {
        return (ax == geom::Axis::X) ? p.x : (ax == geom::Axis::Y) ? p.y : p.z;
    };
    const geom::Axis u = (proj_axis == geom::Axis::X)   ? geom::Axis::Y
                         : (proj_axis == geom::Axis::Y) ? geom::Axis::Z
                                                        : geom::Axis::X;
    const geom::Axis v = (proj_axis == geom::Axis::X)   ? geom::Axis::Z
                         : (proj_axis == geom::Axis::Y) ? geom::Axis::X
                                                        : geom::Axis::Y;
    arith::fixed_int<L> m[3][3] = {
        {comp_axis(p0, u), comp_axis(p0, v), arith::resize<L>(p0.w)},
        {comp_axis(p1, u), comp_axis(p1, v), arith::resize<L>(p1.w)},
        {comp_axis(p2, u), comp_axis(p2, v), arith::resize<L>(p2.w)},
    };
    const int d_sgn = arith::sign(arith::det3(m));
    if (d_sgn == 0) return 0;
    const int w_sgn = arith::sign(p0.w) * arith::sign(p1.w) * arith::sign(p2.w);
    return d_sgn * w_sgn;
}

/// 平面の主投影軸（法線成分の絶対値最大）と、外向き法線 (flipped 反映後) に対する CCW 符号
/// (+1/-1)。
inline std::pair<geom::Axis, int> plane_proj_axis(const geom::PlaneD& pl, bool flipped) noexcept {
    const double ax = std::abs(geom::fixed_to_double(pl.a));
    const double ay = std::abs(geom::fixed_to_double(pl.b));
    const double az = std::abs(geom::fixed_to_double(pl.c));
    const geom::Axis dom = (ax >= ay && ax >= az) ? geom::Axis::X
                           : (ay >= az)           ? geom::Axis::Y
                                                  : geom::Axis::Z;
    int s = (dom == geom::Axis::X)   ? arith::sign(pl.a)
            : (dom == geom::Axis::Y) ? arith::sign(pl.b)
                                     : arith::sign(pl.c);
    if (flipped) s = -s;
    return {dom, s};
}

/// 3 点 a, v, b が 3 次元で厳密に共線かつ v が線分 (a, b) の厳密内部にあるか。
inline bool strictly_between_collinear(const geom::HPointD& a, const geom::HPointD& v,
                                       const geom::HPointD& b) noexcept {
    if (orient2d_hhh(a, v, b, geom::Axis::X) != 0) return false;
    if (orient2d_hhh(a, v, b, geom::Axis::Y) != 0) return false;
    if (orient2d_hhh(a, v, b, geom::Axis::Z) != 0) return false;
    // a != b の非退化軸を探し、a < v < b または b < v < a を厳密判定
    for (geom::Axis ax : {geom::Axis::X, geom::Axis::Y, geom::Axis::Z}) {
        const int cab = geom::cmp_h(a, b, ax);
        if (cab == 0) continue;
        const int cav = geom::cmp_h(a, v, ax);
        const int cvb = geom::cmp_h(v, b, ax);
        return (cab < 0) ? (cav < 0 && cvb < 0) : (cav > 0 && cvb > 0);
    }
    return false;
}

inline std::uint64_t uedge_key(mesh::VertexId a, mesh::VertexId b) noexcept {
    const std::uint64_t lo = std::min(a, b);
    const std::uint64_t hi = std::max(a, b);
    return (lo << 32) | hi;
}

/// 単純多角形（頂点列 poly、CCW 符号 ccw_sign）を厳密 2D 耳切りで三角形分割する。
/// 出力三角形の面積がすべて正（orient2d_hhh * ccw_sign > 0）であり、かつ
/// すべての新規対角線が existing_edges に衝突しない場合のみ true を返す。
inline bool ear_clip_exact(const std::vector<geom::HPointD>& verts,
                           const std::vector<mesh::VertexId>& poly, geom::Axis dom, int ccw_sign,
                           const std::unordered_map<std::uint64_t, int>& edge_deg,
                           std::vector<mesh::Tri>& out_tris) {
    out_tris.clear();
    if (poly.size() < 3 || ccw_sign == 0) return false;

    std::vector<mesh::VertexId> ring = poly;
    std::unordered_set<std::uint64_t> added_diags;
    out_tris.reserve(poly.size() - 2);

    while (ring.size() > 3) {
        const std::size_t n = ring.size();
        bool clipped = false;
        for (std::size_t i = 0; i < n; ++i) {
            const mesh::VertexId prev = ring[(i + n - 1) % n];
            const mesh::VertexId cur = ring[i];
            const mesh::VertexId next = ring[(i + 1) % n];
            if (prev == next || prev == cur || cur == next) return false;

            const int o = orient2d_hhh(verts[prev], verts[cur], verts[next], dom) * ccw_sign;
            if (o <= 0) continue;  // 反射角または共線

            // 新規対角線 (prev, next) が既存メッシュ辺や既追加対角線と衝突しないこと
            const std::uint64_t dk = uedge_key(prev, next);
            if (added_diags.count(dk) != 0) continue;
            if (const auto it = edge_deg.find(dk); it != edge_deg.end() && it->second > 0) {
                continue;
            }

            // 他のすべての頂点が三角形 (prev, cur, next) の閉包に入っていないこと
            bool empty_ear = true;
            for (std::size_t j = 0; j < n; ++j) {
                const mesh::VertexId q = ring[j];
                if (q == prev || q == cur || q == next) continue;
                const int o0 = orient2d_hhh(verts[prev], verts[cur], verts[q], dom) * ccw_sign;
                const int o1 = orient2d_hhh(verts[cur], verts[next], verts[q], dom) * ccw_sign;
                const int o2 = orient2d_hhh(verts[next], verts[prev], verts[q], dom) * ccw_sign;
                if (o0 >= 0 && o1 >= 0 && o2 >= 0) {
                    empty_ear = false;
                    break;
                }
            }
            if (!empty_ear) continue;

            out_tris.push_back({prev, cur, next});
            added_diags.insert(dk);
            ring.erase(ring.begin() + static_cast<std::ptrdiff_t>(i));
            clipped = true;
            break;
        }
        if (!clipped) return false;
    }

    const int last_o = orient2d_hhh(verts[ring[0]], verts[ring[1]], verts[ring[2]], dom) * ccw_sign;
    if (last_o <= 0) return false;
    out_tris.push_back({ring[0], ring[1], ring[2]});
    return true;
}

/// 頂点 v の周りの三角形集合から、単一の閉じた有向リンク列 (w_0, w_1, ..., w_{k-1}) を抽出する。
/// 各三角形 (v, u, w) に対し有向辺 u -> w を辿って単純閉路になれば true。
inline bool extract_vertex_link_cycle(mesh::VertexId v, const std::vector<mesh::Tri>& tris,
                                      const std::vector<std::uint32_t>& incident,
                                      std::vector<mesh::VertexId>& cycle,
                                      std::vector<std::uint32_t>& ordered_tris) {
    cycle.clear();
    ordered_tris.clear();
    const std::size_t k = incident.size();
    if (k < 3) return false;

    std::unordered_map<mesh::VertexId, std::pair<mesh::VertexId, std::uint32_t>> next_of;
    next_of.reserve(k * 2);
    for (std::uint32_t ti : incident) {
        const mesh::Tri& t = tris[ti];
        mesh::VertexId u = 0, w = 0;
        if (t[0] == v) {
            u = t[1];
            w = t[2];
        } else if (t[1] == v) {
            u = t[2];
            w = t[0];
        } else if (t[2] == v) {
            u = t[0];
            w = t[1];
        } else {
            return false;
        }
        if (u == w || u == v || w == v) return false;
        if (!next_of.emplace(u, std::make_pair(w, ti)).second) return false;
    }

    mesh::VertexId start = next_of.begin()->first;
    mesh::VertexId cur = start;
    std::unordered_set<mesh::VertexId> seen;
    seen.reserve(k * 2);
    cycle.reserve(k);
    ordered_tris.reserve(k);
    for (std::size_t step = 0; step < k; ++step) {
        if (!seen.insert(cur).second) return false;
        const auto it = next_of.find(cur);
        if (it == next_of.end()) return false;
        cycle.push_back(cur);
        ordered_tris.push_back(it->second.second);
        cur = it->second.first;
    }
    return cur == start && cycle.size() == k;
}

}  // namespace post_detail

// ============================================================================
// 1. 共平面の再併合（SPEC-phase3 §6.4）
// ============================================================================

struct MergeCoplanarOptions {
    /// true のとき (tri_src, tri_tag) が異なる三角形を跨いで併合しない（マテリアル/UV
    /// 境界を保護）。
    bool preserve_attributes = true;
    /// true のとき 2 平面の稜線上に載る共線頂点も両側同時に除去する。
    bool simplify_creases = true;
    /// 最大反復パス数。
    int max_passes = 8;
};

struct MergeCoplanarStats {
    std::size_t input_triangles = 0;
    std::size_t output_triangles = 0;
    std::size_t removed_interior_vertices = 0;
    std::size_t removed_crease_vertices = 0;
};

/// SoupMesh の同一平面上にある細分化三角形を厳密再併合する（SPEC-phase3 §6.4）。
///
/// 水密な 2-多様体位相および厳密な 3D 表面形状を 100% 保存する。
inline SoupMesh merge_coplanar(const SoupMesh& in, const PolySoup& soup,
                               const MergeCoplanarOptions& opt = {},
                               MergeCoplanarStats* stats = nullptr) {
    MergeCoplanarStats st{};
    st.input_triangles = in.triangles.size();
    st.output_triangles = in.triangles.size();
    if (in.triangles.empty() || in.tri_poly.size() != in.triangles.size()) {
        if (stats != nullptr) *stats = st;
        return in;
    }

    struct PocketKey {
        PlaneId support = kNoPlane;
        bool flipped = false;
        int src = -1;
        std::uint32_t tag = static_cast<std::uint32_t>(-1);
        bool operator==(const PocketKey& o) const noexcept {
            return support == o.support && flipped == o.flipped && src == o.src && tag == o.tag;
        }
        bool operator!=(const PocketKey& o) const noexcept { return !(*this == o); }
    };

    const bool has_src = (in.tri_src.size() == in.triangles.size());
    const bool has_tag = (in.tri_tag.size() == in.triangles.size());

    std::vector<mesh::Tri> tris = in.triangles;
    std::vector<int> tri_src = has_src ? in.tri_src : std::vector<int>(tris.size(), -1);
    std::vector<std::uint32_t> tri_tag =
        has_tag ? in.tri_tag
                : std::vector<std::uint32_t>(tris.size(), static_cast<std::uint32_t>(-1));
    std::vector<std::uint32_t> tri_poly = in.tri_poly;
    std::vector<PocketKey> keys(tris.size());
    std::vector<std::uint8_t> alive(tris.size(), 1);

    for (std::size_t i = 0; i < tris.size(); ++i) {
        const std::uint32_t pi = tri_poly[i];
        if (pi < soup.polys.size()) {
            const Fragment& f = soup.polys[pi].frag;
            keys[i].support = f.support;
            keys[i].flipped = f.flipped;
        }
        if (opt.preserve_attributes) {
            keys[i].src = tri_src[i];
            keys[i].tag = tri_tag[i];
        }
    }

    const std::size_t nv = in.vertices.size();
    std::vector<std::vector<std::uint32_t>> v_tris(nv);
    std::unordered_map<std::uint64_t, int> edge_deg;
    edge_deg.reserve(tris.size() * 2);

    auto add_tri_refs = [&](std::uint32_t ti) {
        const mesh::Tri& t = tris[ti];
        for (int k = 0; k < 3; ++k) {
            v_tris[t[k]].push_back(ti);
            ++edge_deg[post_detail::uedge_key(t[k], t[(k + 1) % 3])];
        }
    };
    auto remove_tri_refs = [&](std::uint32_t ti) {
        alive[ti] = 0;
        const mesh::Tri& t = tris[ti];
        for (int k = 0; k < 3; ++k) {
            auto& vt = v_tris[t[k]];
            const auto it = std::find(vt.begin(), vt.end(), ti);
            if (it != vt.end()) {
                *it = vt.back();
                vt.pop_back();
            }
            auto eit = edge_deg.find(post_detail::uedge_key(t[k], t[(k + 1) % 3]));
            if (eit != edge_deg.end()) --eit->second;
        }
    };

    for (std::uint32_t ti = 0; ti < static_cast<std::uint32_t>(tris.size()); ++ti) {
        add_tri_refs(ti);
    }

    std::vector<mesh::VertexId> cycle;
    std::vector<std::uint32_t> ordered;
    std::vector<mesh::Tri> rep_a, rep_b;

    for (int pass = 0; pass < opt.max_passes; ++pass) {
        bool changed = false;

        // Pass A: 同一ポケットの厳密内部頂点（全隣接面が同一 PocketKey）を除去
        for (mesh::VertexId v = 0; v < static_cast<mesh::VertexId>(nv); ++v) {
            const auto& inc = v_tris[v];
            if (inc.size() < 3) continue;
            const PocketKey pk = keys[inc[0]];
            if (pk.support == kNoPlane) continue;

            bool all_same = true;
            for (std::size_t i = 1; i < inc.size(); ++i) {
                if (keys[inc[i]] != pk) {
                    all_same = false;
                    break;
                }
            }
            if (!all_same) continue;

            if (!post_detail::extract_vertex_link_cycle(v, tris, inc, cycle, ordered)) continue;

            // v から出るすべての放射辺のグローバル次数がちょうど 2（非多様体辺に触れない）
            bool manifold_star = true;
            for (mesh::VertexId w : cycle) {
                const auto it = edge_deg.find(post_detail::uedge_key(v, w));
                if (it == edge_deg.end() || it->second != 2) {
                    manifold_star = false;
                    break;
                }
            }
            if (!manifold_star) continue;

            const auto [dom, ccw] =
                post_detail::plane_proj_axis(soup.table.at(pk.support), pk.flipped);
            if (!post_detail::ear_clip_exact(in.vertices, cycle, dom, ccw, edge_deg, rep_a)) {
                continue;
            }
            if (rep_a.size() >= ordered.size()) continue;

            const std::uint32_t rep_src_tri = ordered[0];
            const int keep_src = tri_src[rep_src_tri];
            const std::uint32_t keep_tag = tri_tag[rep_src_tri];
            const std::uint32_t keep_poly = tri_poly[rep_src_tri];

            for (std::uint32_t ti : ordered) remove_tri_refs(ti);
            for (const mesh::Tri& nt : rep_a) {
                const auto new_id = static_cast<std::uint32_t>(tris.size());
                tris.push_back(nt);
                tri_src.push_back(keep_src);
                tri_tag.push_back(keep_tag);
                tri_poly.push_back(keep_poly);
                keys.push_back(pk);
                alive.push_back(1);
                add_tri_refs(new_id);
            }
            ++st.removed_interior_vertices;
            changed = true;
        }

        // Pass B: ちょうど 2 ポケットの共線稜線上に載る頂点を両側同時に除去
        if (opt.simplify_creases) {
            for (mesh::VertexId v = 0; v < static_cast<mesh::VertexId>(nv); ++v) {
                const auto& inc = v_tris[v];
                if (inc.size() < 4) continue;
                if (!post_detail::extract_vertex_link_cycle(v, tris, inc, cycle, ordered)) continue;

                // すべての放射辺のグローバル次数が 2
                bool manifold_star = true;
                for (mesh::VertexId w : cycle) {
                    const auto it = edge_deg.find(post_detail::uedge_key(v, w));
                    if (it == edge_deg.end() || it->second != 2) {
                        manifold_star = false;
                        break;
                    }
                }
                if (!manifold_star) continue;

                // ordered 上の PocketKey がちょうど 2 つの連続区間に分かれるか検査
                const std::size_t k = ordered.size();
                std::vector<std::size_t> transitions;
                for (std::size_t i = 0; i < k; ++i) {
                    const std::size_t prev_i = (i + k - 1) % k;
                    if (keys[ordered[prev_i]] != keys[ordered[i]]) {
                        transitions.push_back(i);
                    }
                }
                if (transitions.size() != 2) continue;
                const std::size_t i0 = transitions[0];
                const std::size_t i1 = transitions[1];
                const PocketKey pk0 = keys[ordered[i0]];
                const PocketKey pk1 = keys[ordered[i1]];
                if (pk0.support == kNoPlane || pk1.support == kNoPlane) continue;
                if (pk0.support == pk1.support && pk0.flipped == pk1.flipped) continue;

                const mesh::VertexId a = cycle[i0];
                const mesh::VertexId b = cycle[i1];
                if (a == b) continue;
                if (!post_detail::strictly_between_collinear(in.vertices[a], in.vertices[v],
                                                             in.vertices[b])) {
                    continue;
                }
                // 新規稜線 (a, b) が既存辺と衝突しないこと
                if (const auto it = edge_deg.find(post_detail::uedge_key(a, b));
                    it != edge_deg.end() && it->second > 0) {
                    continue;
                }

                // 2 つの区間をそれぞれ単純多角形化（どちらも頂点数 >= 3）
                std::vector<mesh::VertexId> poly0, poly1;
                for (std::size_t idx = i0; idx != i1; idx = (idx + 1) % k)
                    poly0.push_back(cycle[idx]);
                poly0.push_back(b);
                for (std::size_t idx = i1; idx != i0; idx = (idx + 1) % k)
                    poly1.push_back(cycle[idx]);
                poly1.push_back(a);
                if (poly0.size() < 3 || poly1.size() < 3) continue;

                const auto [dom0, ccw0] =
                    post_detail::plane_proj_axis(soup.table.at(pk0.support), pk0.flipped);
                const auto [dom1, ccw1] =
                    post_detail::plane_proj_axis(soup.table.at(pk1.support), pk1.flipped);
                if (!post_detail::ear_clip_exact(in.vertices, poly0, dom0, ccw0, edge_deg, rep_a)) {
                    continue;
                }
                if (!post_detail::ear_clip_exact(in.vertices, poly1, dom1, ccw1, edge_deg, rep_b)) {
                    continue;
                }
                // poly0 と poly1 の新規内部対角線同士が共有辺 (a, b) 以外で衝突しないこと
                const std::uint64_t ab_key = post_detail::uedge_key(a, b);
                std::unordered_set<std::uint64_t> edges_a;
                for (const mesh::Tri& t : rep_a) {
                    for (int e = 0; e < 3; ++e) {
                        const std::uint64_t ek = post_detail::uedge_key(t[e], t[(e + 1) % 3]);
                        if (ek != ab_key) edges_a.insert(ek);
                    }
                }
                bool cross_conflict = false;
                for (const mesh::Tri& t : rep_b) {
                    for (int e = 0; e < 3; ++e) {
                        const std::uint64_t ek = post_detail::uedge_key(t[e], t[(e + 1) % 3]);
                        if (ek != ab_key && edges_a.count(ek) != 0) {
                            const auto it = edge_deg.find(ek);
                            if (it == edge_deg.end() || it->second == 0) {
                                cross_conflict = true;
                                break;
                            }
                        }
                    }
                    if (cross_conflict) break;
                }
                if (cross_conflict) continue;
                if (rep_a.size() + rep_b.size() >= ordered.size()) continue;

                const std::uint32_t t0_ref = ordered[i0];
                const std::uint32_t t1_ref = ordered[i1];
                const int src0 = tri_src[t0_ref], src1 = tri_src[t1_ref];
                const std::uint32_t tag0 = tri_tag[t0_ref], tag1 = tri_tag[t1_ref];
                const std::uint32_t poly_id0 = tri_poly[t0_ref], poly_id1 = tri_poly[t1_ref];

                for (std::uint32_t ti : ordered) remove_tri_refs(ti);
                const auto push_rep = [&](const std::vector<mesh::Tri>& reps, int s,
                                          std::uint32_t tg, std::uint32_t pid,
                                          const PocketKey& pk) {
                    for (const mesh::Tri& nt : reps) {
                        const auto new_id = static_cast<std::uint32_t>(tris.size());
                        tris.push_back(nt);
                        tri_src.push_back(s);
                        tri_tag.push_back(tg);
                        tri_poly.push_back(pid);
                        keys.push_back(pk);
                        alive.push_back(1);
                        add_tri_refs(new_id);
                    }
                };
                push_rep(rep_a, src0, tag0, poly_id0, pk0);
                push_rep(rep_b, src1, tag1, poly_id1, pk1);
                ++st.removed_crease_vertices;
                changed = true;
            }
        }

        if (!changed) break;
    }

    // 生存三角形のみを詰めて頂点配列を再番号付けする
    SoupMesh out{};
    const bool has_vkey = (in.vertex_key.size() == in.vertices.size());
    const bool has_vsplit = (in.vertex_split_src.size() == in.vertices.size());
    std::vector<mesh::VertexId> vmap(nv, static_cast<mesh::VertexId>(-1));
    for (std::size_t ti = 0; ti < tris.size(); ++ti) {
        if (!alive[ti]) continue;
        mesh::Tri nt{};
        for (int k = 0; k < 3; ++k) {
            const mesh::VertexId ov = tris[ti][k];
            if (vmap[ov] == static_cast<mesh::VertexId>(-1)) {
                vmap[ov] = static_cast<mesh::VertexId>(out.vertices.size());
                out.vertices.push_back(in.vertices[ov]);
                if (has_vkey) out.vertex_key.push_back(in.vertex_key[ov]);
                if (has_vsplit) out.vertex_split_src.push_back(in.vertex_split_src[ov]);
            }
            nt[k] = vmap[ov];
        }
        out.triangles.push_back(nt);
        if (has_src) out.tri_src.push_back(tri_src[ti]);
        if (has_tag) out.tri_tag.push_back(tri_tag[ti]);
        out.tri_poly.push_back(tri_poly[ti]);
    }
    st.output_triangles = out.triangles.size();
    if (stats != nullptr) *stats = st;
    return out;
}

// ============================================================================
// 2. 安全な Snap Rounding（SPEC-phase3 §6.5）
// ============================================================================

struct SnapOptions {
    bool check_self_intersection = true;  ///< 厳密自己交差検査を実行するか
    bool iterative_repair = true;  ///< 反転・自己交差を検出した非格子頂点を ±1 探索で修復試行するか
    int max_repair_rounds = 4;
};

struct SnapReport {
    std::size_t collapsed_vertices = 0;  ///< 同一格子点へ併合された構成点数
    std::size_t dropped_degenerate = 0;  ///< 丸め後に面積 0 となり除外した三角形数
    std::size_t flipped_triangles = 0;   ///< 元の厳密法線に対して向きが反転した三角形数
    std::size_t self_intersections = 0;  ///< 検出された自己交差三角形対数
    std::size_t repaired_vertices = 0;   ///< 反復修復で移動した頂点数
    mesh::TopologyReport topology{};

    /// 黙って壊れたメッシュを出さないための健全性判定。
    bool clean() const noexcept {
        return topology.ok() && flipped_triangles == 0 && self_intersections == 0;
    }
};

struct SnapResult {
    mesh::TriMesh mesh;
    SnapReport report;
};

namespace post_detail {

inline bool is_exact_integer_hpoint(const geom::HPointD& h,
                                    geom::IPoint* out_ip = nullptr) noexcept {
    if (arith::is_zero(h.w)) return false;
    const geom::Vec3d d = geom::to_double3(h);
    const double rx = std::nearbyint(d.x);
    const double ry = std::nearbyint(d.y);
    const double rz = std::nearbyint(d.z);
    if (rx < static_cast<double>(kCoordMin) || rx > static_cast<double>(kCoordMax) ||
        ry < static_cast<double>(kCoordMin) || ry > static_cast<double>(kCoordMax) ||
        rz < static_cast<double>(kCoordMin) || rz > static_cast<double>(kCoordMax)) {
        return false;
    }
    const geom::IPoint ip{static_cast<std::int32_t>(rx), static_cast<std::int32_t>(ry),
                          static_cast<std::int32_t>(rz)};
    const geom::HPointD hp = geom::to_homogeneous(ip);
    if (geom::cmp_h(h, hp, geom::Axis::X) == 0 && geom::cmp_h(h, hp, geom::Axis::Y) == 0 &&
        geom::cmp_h(h, hp, geom::Axis::Z) == 0) {
        if (out_ip != nullptr) *out_ip = ip;
        return true;
    }
    return false;
}

inline geom::IPoint round_hpoint_to_ipoint(const geom::HPointD& h) noexcept {
    const geom::Vec3d d = geom::to_double3(h);
    const auto r1 = [](double v) noexcept -> std::int32_t {
        const double lo = static_cast<double>(kCoordMin);
        const double hi = static_cast<double>(kCoordMax);
        const double r = std::nearbyint(v);
        if (!std::isfinite(r)) return 0;
        return static_cast<std::int32_t>(r < lo ? lo : (r > hi ? hi : r));
    };
    return {r1(d.x), r1(d.y), r1(d.z)};
}

inline double normal_dot_d(const geom::PlaneD& a, const geom::PlaneD& b) noexcept {
    return geom::fixed_to_double(a.a) * geom::fixed_to_double(b.a) +
           geom::fixed_to_double(a.b) * geom::fixed_to_double(b.b) +
           geom::fixed_to_double(a.c) * geom::fixed_to_double(b.c);
}

inline geom::Vec3d tri_normal_d(const geom::Vec3d& a, const geom::Vec3d& b,
                                const geom::Vec3d& c) noexcept {
    const double ux = b.x - a.x, uy = b.y - a.y, uz = b.z - a.z;
    const double vx = c.x - a.x, vy = c.y - a.y, vz = c.z - a.z;
    return {uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx};
}

}  // namespace post_detail

/// 構成点メッシュ SoupMesh を整数格子 TriMesh へ丸め、反転・位相・自己交差を厳密検証・報告する。
inline SnapResult snap_round_integer(const SoupMesh& in, const PolySoup* soup = nullptr,
                                     const SnapOptions& opt = {}) {
    SnapResult res{};
    if (in.triangles.empty()) return res;

    // 各頂点を最近傍整数点へ丸めつつ、元から厳密整数格子上の頂点を記録（修復時は動かさない）
    std::vector<geom::IPoint> raw_pts(in.vertices.size());
    std::vector<std::uint8_t> pinned(in.vertices.size(), 0);
    for (std::size_t i = 0; i < in.vertices.size(); ++i) {
        geom::IPoint exact_ip{};
        if (post_detail::is_exact_integer_hpoint(in.vertices[i], &exact_ip)) {
            raw_pts[i] = exact_ip;
            pinned[i] = 1;
        } else {
            raw_pts[i] = post_detail::round_hpoint_to_ipoint(in.vertices[i]);
        }
    }

    // 元の厳密法線方向（soup が与えられた場合は支持平面、それ以外は HPointD の double 外積）
    std::vector<geom::Vec3d> orig_normals(in.triangles.size());
    std::vector<geom::PlaneD> orig_planes;
    const bool have_soup_planes = (soup != nullptr && in.tri_poly.size() == in.triangles.size());
    if (have_soup_planes) {
        orig_planes.resize(in.triangles.size());
        for (std::size_t ti = 0; ti < in.triangles.size(); ++ti) {
            const std::uint32_t pi = in.tri_poly[ti];
            if (pi < soup->polys.size()) {
                geom::PlaneD pl = soup->table.at(soup->polys[pi].frag.support);
                if (soup->polys[pi].frag.flipped) {
                    pl.a = arith::neg(pl.a);
                    pl.b = arith::neg(pl.b);
                    pl.c = arith::neg(pl.c);
                    pl.d = arith::neg(pl.d);
                }
                orig_planes[ti] = pl;
            }
        }
    } else {
        std::vector<geom::Vec3d> hp_d(in.vertices.size());
        for (std::size_t i = 0; i < in.vertices.size(); ++i)
            hp_d[i] = geom::to_double3(in.vertices[i]);
        for (std::size_t ti = 0; ti < in.triangles.size(); ++ti) {
            const mesh::Tri& t = in.triangles[ti];
            orig_normals[ti] = post_detail::tri_normal_d(hp_d[t[0]], hp_d[t[1]], hp_d[t[2]]);
        }
    }

    auto build_and_eval = [&](const std::vector<geom::IPoint>& pts,
                              std::vector<std::uint32_t>* bad_orig_verts) -> SnapResult {
        SnapResult sr{};
        std::unordered_map<geom::IPoint, mesh::VertexId, geom::detail::IPointKeyHash> seen;
        seen.reserve(pts.size());
        std::vector<mesh::VertexId> vmap(pts.size());
        std::vector<std::vector<std::uint32_t>> merged_back;
        for (std::size_t i = 0; i < pts.size(); ++i) {
            auto [it, ins] =
                seen.emplace(pts[i], static_cast<mesh::VertexId>(sr.mesh.vertices.size()));
            if (ins) {
                sr.mesh.vertices.push_back(pts[i]);
                merged_back.emplace_back();
            } else {
                ++sr.report.collapsed_vertices;
            }
            vmap[i] = it->second;
            merged_back[it->second].push_back(static_cast<std::uint32_t>(i));
        }

        std::unordered_set<std::uint32_t> bad_set;
        sr.mesh.triangles.reserve(in.triangles.size());
        for (std::size_t ti = 0; ti < in.triangles.size(); ++ti) {
            const mesh::Tri& t = in.triangles[ti];
            const mesh::VertexId a = vmap[t[0]], b = vmap[t[1]], c = vmap[t[2]];
            if (a == b || b == c || c == a) {
                ++sr.report.dropped_degenerate;
                continue;
            }
            const geom::PlaneD pl = geom::plane_from_triangle(
                sr.mesh.vertices[a], sr.mesh.vertices[b], sr.mesh.vertices[c]);
            if (geom::is_degenerate(pl)) {
                ++sr.report.dropped_degenerate;
                continue;
            }
            bool flipped = false;
            if (have_soup_planes && !geom::is_degenerate(orig_planes[ti])) {
                flipped = (post_detail::normal_dot_d(pl, orig_planes[ti]) < 0.0);
            } else {
                const geom::Vec3d& on = orig_normals[ti];
                const double dot = geom::fixed_to_double(pl.a) * on.x +
                                   geom::fixed_to_double(pl.b) * on.y +
                                   geom::fixed_to_double(pl.c) * on.z;
                flipped = (dot < 0.0);
            }
            if (flipped) {
                ++sr.report.flipped_triangles;
                if (bad_orig_verts != nullptr) {
                    for (int k = 0; k < 3; ++k) bad_set.insert(t[k]);
                }
            }
            sr.mesh.triangles.push_back({a, b, c});
        }

        sr.report.topology = mesh::check_topology(sr.mesh.triangles);
        if (opt.check_self_intersection && !sr.mesh.triangles.empty()) {
            mesh::SelfIntersectStats si_st{};
            const bool has_si = mesh::is_self_intersecting(sr.mesh, &si_st);
            sr.report.self_intersections = has_si ? std::max<std::size_t>(1, si_st.hits) : 0;
            if (has_si && bad_orig_verts != nullptr) {
                // 非格子頂点（pinned==0）を修復候補へ登録
                for (std::uint32_t ov = 0; ov < static_cast<std::uint32_t>(pts.size()); ++ov) {
                    if (!pinned[ov]) bad_set.insert(ov);
                }
            }
        }
        if (bad_orig_verts != nullptr) {
            bad_orig_verts->assign(bad_set.begin(), bad_set.end());
            std::sort(bad_orig_verts->begin(), bad_orig_verts->end());
        }
        return sr;
    };

    std::vector<std::uint32_t> bad_verts;
    res = build_and_eval(raw_pts, &bad_verts);

    if (opt.iterative_repair && !res.report.clean() && !bad_verts.empty()) {
        static constexpr std::int32_t kOffsets[6][3] = {
            {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1},
        };
        auto score = [](const SnapReport& r) noexcept {
            return std::tuple<int, std::size_t, std::size_t, std::size_t>(
                r.topology.ok() ? 0 : 1, r.flipped_triangles, r.self_intersections,
                r.dropped_degenerate);
        };
        for (int round = 0; round < opt.max_repair_rounds && !res.report.clean(); ++round) {
            bool improved = false;
            for (std::uint32_t vi : bad_verts) {
                if (pinned[vi]) continue;
                const geom::IPoint orig_p = raw_pts[vi];
                for (const auto& d : kOffsets) {
                    const geom::IPoint cand{orig_p.x + d[0], orig_p.y + d[1], orig_p.z + d[2]};
                    if (!geom::in_range(cand)) continue;
                    raw_pts[vi] = cand;
                    std::vector<std::uint32_t> next_bad;
                    SnapResult cand_res = build_and_eval(raw_pts, &next_bad);
                    if (score(cand_res.report) < score(res.report)) {
                        const std::size_t prev_rep = res.report.repaired_vertices;
                        res = std::move(cand_res);
                        res.report.repaired_vertices = prev_rep + 1;
                        bad_verts = std::move(next_bad);
                        improved = true;
                        break;
                    }
                    raw_pts[vi] = orig_p;
                }
                if (res.report.clean()) break;
            }
            if (!improved) break;
        }
    }
    return res;
}

/// 浮動小数点（double）メッシュへの安全変換結果（SPEC-phase3 §6.5 `to_float_mesh`）。
struct FloatMeshResult {
    std::vector<geom::Vec3d> vertices;
    std::vector<mesh::Tri> triangles;
    std::size_t degenerate_triangles = 0;
    std::size_t flipped_triangles = 0;
    mesh::TopologyReport topology{};

    bool clean() const noexcept {
        return topology.ok() && degenerate_triangles == 0 && flipped_triangles == 0;
    }
};

/// SoupMesh を実空間 double 座標メッシュへ変換し、丸め後の退化・反転・位相を検査報告する。
inline FloatMeshResult to_float_mesh(const SoupMesh& in, const geom::GridTransform& xform,
                                     const PolySoup* soup = nullptr) {
    FloatMeshResult out{};
    out.vertices = geom::dequantize_vertices(in.vertices, xform);
    out.triangles = in.triangles;
    out.topology = mesh::check_topology(out.triangles);

    const bool have_soup = (soup != nullptr && in.tri_poly.size() == in.triangles.size());
    for (std::size_t ti = 0; ti < out.triangles.size(); ++ti) {
        const mesh::Tri& t = out.triangles[ti];
        const geom::Vec3d n =
            post_detail::tri_normal_d(out.vertices[t[0]], out.vertices[t[1]], out.vertices[t[2]]);
        const double len2 = n.x * n.x + n.y * n.y + n.z * n.z;
        if (!(len2 > 0.0) || !std::isfinite(len2)) {
            ++out.degenerate_triangles;
            continue;
        }
        if (have_soup && in.tri_poly[ti] < soup->polys.size()) {
            const Fragment& f = soup->polys[in.tri_poly[ti]].frag;
            const geom::PlaneD& pl = soup->table.at(f.support);
            double dot = n.x * geom::fixed_to_double(pl.a) + n.y * geom::fixed_to_double(pl.b) +
                         n.z * geom::fixed_to_double(pl.c);
            if (f.flipped) dot = -dot;
            if (dot < 0.0) ++out.flipped_triangles;
        }
    }
    return out;
}

}  // namespace krisite::csg

#endif  // KRISITE_CSG_POSTPROCESS_HPP
