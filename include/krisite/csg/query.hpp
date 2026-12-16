// Krisite — 既存幾何核を活かした実用クエリ・演算（Phase 6）
//
// - 点の内外判定・厳密巻き数クエリ（ExactMeshQuery / classify_point / winding_number / contains）
// - 厳密平面切断（slice / clip：軸平行・任意斜交平面の両対応、閉じた多様体 PolySoup を出力）
// - 連結成分（シェル）分離（connected_components / split_shells）
// - 厳密バウンディングボックス・符号付き体積（bounding_box / exact_bounding_box / signed_volume）
// - 由来タグ（tri_src / tri_tag）による面属性・頂点角属性の引き継ぎヘルパー
#ifndef KRISITE_CSG_QUERY_HPP
#define KRISITE_CSG_QUERY_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "krisite/csg/fragment.hpp"
#include "krisite/csg/interior.hpp"
#include "krisite/csg/plane_table.hpp"
#include "krisite/csg/point_cache.hpp"
#include "krisite/csg/polysoup.hpp"
#include "krisite/csg/ray_index.hpp"
#include "krisite/csg/raycast.hpp"
#include "krisite/csg/soup_boolean.hpp"
#include "krisite/csg/to_mesh.hpp"
#include "krisite/geom/plane.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/geom/quantize.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::csg {

/// 元の入力三角形を持たない面（断面キャップ等）を示す由来タグセンチネル。
inline constexpr std::uint32_t kNoPolyTag = static_cast<std::uint32_t>(-1);

// ============================================================================
// 1. 点の内外判定・厳密巻き数クエリ
// ============================================================================

/// 閉メッシュに対する点の位置分類。
enum class PointLocation : int { Outside = -1, OnBoundary = 0, Inside = 1 };

namespace query_detail {

inline bool point_on_triangle_h(const geom::PlaneD& pl, const geom::IPoint& a,
                                const geom::IPoint& b, const geom::IPoint& c,
                                const geom::HPointD& p) noexcept {
    if (geom::is_degenerate(pl)) return false;
    if (geom::side(pl, p) != 0) return false;
    const geom::Axis ax = (arith::sign(pl.a) != 0)   ? geom::Axis::X
                          : (arith::sign(pl.b) != 0) ? geom::Axis::Y
                                                     : geom::Axis::Z;
    const int o1 = geom::orient2d_h(a, b, p, ax);
    const int o2 = geom::orient2d_h(b, c, p, ax);
    const int o3 = geom::orient2d_h(c, a, p, ax);
    const bool has_neg = (o1 < 0) || (o2 < 0) || (o3 < 0);
    const bool has_pos = (o1 > 0) || (o2 > 0) || (o3 > 0);
    return !(has_neg && has_pos);
}

inline std::uint64_t edge_key_undirected(mesh::VertexId u, mesh::VertexId v) noexcept {
    const std::uint64_t a = std::min(u, v);
    const std::uint64_t b = std::max(u, v);
    return (a << 32) | b;
}

}  // namespace query_detail

/// 同一メッシュに対する多数の点クエリ（contains / classify / winding_number）を
/// RayIndex により O(log n) で高速化する再利用可能なクエリ索引。
class ExactMeshQuery {
public:
    ExactMeshQuery() = default;

    explicit ExactMeshQuery(mesh::TriMesh m) : mesh_(std::move(m)) { build_index(); }

    const mesh::TriMesh& mesh() const noexcept { return mesh_; }

    /// 点 p がメッシュの境界（三角形内部・辺・頂点）上に載っているか厳密判定する。
    bool on_boundary(const geom::HPointD& p) const {
        if (mesh_.triangles.empty()) return false;
        const RayIndex& idx = indices_[0];
        if (idx.ready()) {
            std::int64_t fl[3] = {0, 0, 0}, ce[3] = {0, 0, 0};
            const bool have_fc = geom::axis_floor_ceil(p, geom::Axis::X, fl[0], ce[0]) &&
                                 geom::axis_floor_ceil(p, geom::Axis::Y, fl[1], ce[1]) &&
                                 geom::axis_floor_ceil(p, geom::Axis::Z, fl[2], ce[2]);
            const RayIndex::RayItem* cur[kRayIndexMaxLevels];
            const RayIndex::RayItem* end[kRayIndexMaxLevels];
            const std::size_t nl = idx.candidates_levels();
            idx.candidates(p, cur, end, have_fc, fl);
            for (std::size_t l = 0; l < nl; ++l) {
                for (const RayIndex::RayItem* it = cur[l]; it != end[l]; ++it) {
                    if (have_fc && (fl[1] < static_cast<std::int64_t>(it->ulo) ||
                                    ce[1] > static_cast<std::int64_t>(it->uhi) ||
                                    fl[2] < static_cast<std::int64_t>(it->vlo) ||
                                    ce[2] > static_cast<std::int64_t>(it->vhi))) {
                        continue;
                    }
                    const std::size_t j = it->tri;
                    const mesh::Tri& t = mesh_.triangles[j];
                    if (query_detail::point_on_triangle_h(planes_[j], mesh_.vertices[t[0]],
                                                          mesh_.vertices[t[1]],
                                                          mesh_.vertices[t[2]], p)) {
                        return true;
                    }
                }
            }
            return false;
        }
        for (std::size_t j = 0; j < mesh_.triangles.size(); ++j) {
            const mesh::Tri& t = mesh_.triangles[j];
            if (query_detail::point_on_triangle_h(planes_[j], mesh_.vertices[t[0]],
                                                  mesh_.vertices[t[1]], mesh_.vertices[t[2]], p)) {
                return true;
            }
        }
        return false;
    }

    bool on_boundary(const geom::IPoint& p) const { return on_boundary(geom::to_homogeneous(p)); }

    /// 厳密な整数巻き数（PWN 閉メッシュで内部 > 0、外部 = 0）。
    int winding_number(const geom::HPointD& p) const {
        if (mesh_.triangles.empty()) return 0;
        RaySupport sup{};
        sup.planes = planes_.data();
        sup.index[0] = &indices_[0];
        sup.index[1] = &indices_[1];
        sup.index[2] = &indices_[2];
        sup.prefilter = true;
        int w_other = 0, c_front = 0, c_back = 0;
        const geom::PlaneD ref = geom::plane_axis_aligned(geom::Axis::X, 0);
        winding_split(mesh_, p, ref, &w_other, &c_front, &c_back, sup);
        return w_other + c_front;
    }

    int winding_number(const geom::IPoint& p) const {
        return winding_number(geom::to_homogeneous(p));
    }

    /// 点 p を Inside / OnBoundary / Outside へ厳密分類する（Krisite 規約: 内部 ⟺ w > 0）。
    PointLocation classify(const geom::HPointD& p) const {
        if (mesh_.triangles.empty()) return PointLocation::Outside;
        if (on_boundary(p)) return PointLocation::OnBoundary;
        return (winding_number(p) > 0) ? PointLocation::Inside : PointLocation::Outside;
    }

    PointLocation classify(const geom::IPoint& p) const {
        return classify(geom::to_homogeneous(p));
    }

    /// 点 p が立体の内部（include_boundary=true なら境界も含む）にあるか。
    bool contains(const geom::HPointD& p, bool include_boundary = true) const {
        const PointLocation loc = classify(p);
        if (loc == PointLocation::Inside) return true;
        return include_boundary && (loc == PointLocation::OnBoundary);
    }

    bool contains(const geom::IPoint& p, bool include_boundary = true) const {
        return contains(geom::to_homogeneous(p), include_boundary);
    }

private:
    void build_index() {
        const std::size_t nt = mesh_.triangles.size();
        planes_.resize(nt);
        for (std::size_t j = 0; j < nt; ++j) {
            const mesh::Tri& t = mesh_.triangles[j];
            planes_[j] = geom::plane_from_triangle(mesh_.vertices[t[0]], mesh_.vertices[t[1]],
                                                   mesh_.vertices[t[2]]);
        }
        if (nt > 0) {
            indices_[0].build(mesh_, geom::Axis::X);
            indices_[1].build(mesh_, geom::Axis::Y);
            indices_[2].build(mesh_, geom::Axis::Z);
        }
    }

    mesh::TriMesh mesh_;
    std::vector<geom::PlaneD> planes_;
    RayIndex indices_[3];
};

inline PointLocation classify_point(const mesh::TriMesh& m, const geom::HPointD& p) {
    return ExactMeshQuery(m).classify(p);
}
inline PointLocation classify_point(const mesh::TriMesh& m, const geom::IPoint& p) {
    return ExactMeshQuery(m).classify(p);
}
inline int winding_number(const mesh::TriMesh& m, const geom::HPointD& p) {
    return ExactMeshQuery(m).winding_number(p);
}
inline int winding_number(const mesh::TriMesh& m, const geom::IPoint& p) {
    return ExactMeshQuery(m).winding_number(p);
}
inline bool contains(const mesh::TriMesh& m, const geom::HPointD& p, bool include_boundary = true) {
    return ExactMeshQuery(m).contains(p, include_boundary);
}
inline bool contains(const mesh::TriMesh& m, const geom::IPoint& p, bool include_boundary = true) {
    return ExactMeshQuery(m).contains(p, include_boundary);
}

// ============================================================================
// 2. 厳密平面切断（slice / clip）
// ============================================================================

/// 平面切断の結果。positive は N・p + d >= 0 側、negative は N・p + d <= 0 側。
/// どちらも断面キャップ付きの閉じた PolySoup であり、そのまま to_mesh() へ渡せる。
struct SliceResult {
    PolySoup positive;
    PolySoup negative;
};

namespace query_detail {

inline Fragment make_cap_quad(PlaneTable& planes, PlaneId q_id, const geom::IPoint& lo,
                              const geom::IPoint& hi) {
    const geom::PlaneD qpl = planes.at(q_id);
    const double ax = std::abs(geom::fixed_to_double(qpl.a));
    const double ay = std::abs(geom::fixed_to_double(qpl.b));
    const double az = std::abs(geom::fixed_to_double(qpl.c));
    const geom::Axis dom = (ax >= ay && ax >= az) ? geom::Axis::X
                           : (ay >= az)           ? geom::Axis::Y
                                                  : geom::Axis::Z;
    const geom::Axis u = detail::proj_u(dom);
    const geom::Axis v = detail::proj_v(dom);

    const auto coord_of = [](const geom::IPoint& pt, geom::Axis a) noexcept -> std::int64_t {
        return (a == geom::Axis::X) ? pt.x : (a == geom::Axis::Y) ? pt.y : pt.z;
    };
    const std::int64_t u_lo = coord_of(lo, u);
    const std::int64_t u_hi = coord_of(hi, u);
    const std::int64_t v_lo = coord_of(lo, v);
    const std::int64_t v_hi = coord_of(hi, v);
    const std::int64_t d_lo = coord_of(lo, dom);
    const std::int64_t d_hi = coord_of(hi, dom);

    const PlaneId p_ulo = planes.intern(geom::plane_axis_aligned(u, u_lo)).id;
    const PlaneId p_uhi = planes.intern(geom::plane_axis_aligned(u, u_hi)).id;
    const PlaneId p_vlo = planes.intern(geom::plane_axis_aligned(v, v_lo)).id;
    const PlaneId p_vhi = planes.intern(geom::plane_axis_aligned(v, v_hi)).id;

    const int n_dom = detail::normal_comp_sign(qpl, dom);
    Fragment f{};
    f.support = q_id;
    f.flipped = false;
    if (n_dom > 0) {
        f.edge = {p_vlo, p_uhi, p_vhi, p_ulo};
    } else {
        f.edge = {p_vlo, p_ulo, p_vhi, p_uhi};
    }

    const PlaneRef r_dlo = planes.intern(geom::plane_axis_aligned(dom, d_lo));
    const PlaneRef r_dhi = planes.intern(geom::plane_axis_aligned(dom, d_hi));
    if (!clip_fragment(planes, f, r_dlo.id, r_dlo.flipped ? -1 : +1)) {
        f.edge.clear();
        return f;
    }
    if (!clip_fragment(planes, f, r_dhi.id, r_dhi.flipped ? +1 : -1)) {
        f.edge.clear();
        return f;
    }
    return f;
}

}  // namespace query_detail

/// 閉じた PolySoup を任意の厳密平面 `plane`（N・p + d = 0）で両側へ厳密切断する。
inline SliceResult slice(const PolySoup& input, const geom::PlaneD& plane) {
    KRISITE_CHECK(!geom::is_degenerate(plane), "slice: 退化した切断平面は使用できない");
    SliceResult res{};
    if (input.polys.empty() || input.sources.empty()) return res;

    PlaneTable shared_planes = input.table;
    const PlaneRef qref = shared_planes.intern(plane);
    const PlaneId q_id = qref.id;
    const bool q_flipped = qref.flipped;

    PointCache cache;
    std::vector<Poly> pos_polys;
    std::vector<Poly> neg_polys;
    std::unordered_set<PlaneId> cut_set;

    for (const Poly& poly : input.polys) {
        if (poly.frag.support == q_id) {
            for (PlaneId eid : poly.frag.edge) cut_set.insert(eid);
            continue;
        }
        const SplitResult sr = split_fragment(shared_planes, poly.frag, q_id, &cache);
        if (sr.has_pos && sr.has_neg) {
            cut_set.insert(poly.frag.support);
        } else {
            const std::size_t nv = poly.frag.edge.size();
            for (std::size_t i = 0; i < nv; ++i) {
                const geom::HPointD v = fragment_vertex(shared_planes, poly.frag, i, &cache);
                if (geom::side(shared_planes.at(q_id), v) == 0) {
                    cut_set.insert(poly.frag.support);
                    break;
                }
            }
        }

        const auto push_side = [&](const Fragment& f, bool to_pos) {
            Poly out_p{};
            out_p.frag = f;
            out_p.aabb = poly.aabb;
            out_p.src = poly.src;
            out_p.tag = poly.tag;
            if (to_pos) {
                pos_polys.push_back(std::move(out_p));
            } else {
                neg_polys.push_back(std::move(out_p));
            }
        };
        if (sr.has_pos) push_side(sr.pos, !q_flipped);
        if (sr.has_neg) push_side(sr.neg, q_flipped);
    }

    geom::IPoint bb_lo{static_cast<std::int32_t>(kCoordMax), static_cast<std::int32_t>(kCoordMax),
                       static_cast<std::int32_t>(kCoordMax)};
    geom::IPoint bb_hi{static_cast<std::int32_t>(kCoordMin), static_cast<std::int32_t>(kCoordMin),
                       static_cast<std::int32_t>(kCoordMin)};
    bool have_pts = false;
    for (const mesh::TriMesh& s : input.sources) {
        for (const geom::IPoint& pt : s.vertices) {
            bb_lo.x = std::min(bb_lo.x, pt.x);
            bb_lo.y = std::min(bb_lo.y, pt.y);
            bb_lo.z = std::min(bb_lo.z, pt.z);
            bb_hi.x = std::max(bb_hi.x, pt.x);
            bb_hi.y = std::max(bb_hi.y, pt.y);
            bb_hi.z = std::max(bb_hi.z, pt.z);
            have_pts = true;
        }
    }
    if (have_pts) {
        const auto pad_lo = [](std::int32_t v) noexcept -> std::int32_t {
            return (v > static_cast<std::int32_t>(kCoordMin)) ? (v - 1) : v;
        };
        const auto pad_hi = [](std::int32_t v) noexcept -> std::int32_t {
            return (v < static_cast<std::int32_t>(kCoordMax)) ? (v + 1) : v;
        };
        bb_lo = {pad_lo(bb_lo.x), pad_lo(bb_lo.y), pad_lo(bb_lo.z)};
        bb_hi = {pad_hi(bb_hi.x), pad_hi(bb_hi.y), pad_hi(bb_hi.z)};

        const octree::Aabb cap_aabb{{bb_lo.x, bb_lo.y, bb_lo.z}, {bb_hi.x, bb_hi.y, bb_hi.z}};
        Fragment cap0 = query_detail::make_cap_quad(shared_planes, q_id, bb_lo, bb_hi);
        if (cap0.edge.size() >= 3) {
            std::vector<PlaneId> cuts(cut_set.begin(), cut_set.end());
            std::sort(cuts.begin(), cuts.end());

            std::vector<Fragment> cells;
            cells.push_back(std::move(cap0));
            std::vector<Fragment> next_cells;
            for (PlaneId cid : cuts) {
                if (cid == q_id) continue;
                next_cells.clear();
                for (Fragment& cf : cells) {
                    split_fragment_into(shared_planes, std::move(cf), cid, &cache, next_cells);
                }
                cells.swap(next_cells);
                if (cells.empty()) break;
            }

            const std::size_t n_src = input.sources.size();
            std::vector<std::vector<geom::PlaneD>> src_planes(n_src);
            std::vector<std::array<RayIndex, 3>> src_idx(n_src);
            for (std::size_t s = 0; s < n_src; ++s) {
                const mesh::TriMesh& sm = input.sources[s];
                src_planes[s].resize(sm.triangles.size());
                for (std::size_t j = 0; j < sm.triangles.size(); ++j) {
                    const mesh::Tri& t = sm.triangles[j];
                    src_planes[s][j] = geom::plane_from_triangle(
                        sm.vertices[t[0]], sm.vertices[t[1]], sm.vertices[t[2]]);
                }
                if (!sm.triangles.empty()) {
                    src_idx[s][0].build(sm, geom::Axis::X);
                    src_idx[s][1].build(sm, geom::Axis::Y);
                    src_idx[s][2].build(sm, geom::Axis::Z);
                }
            }

            std::vector<std::int32_t> w_pos(n_src), w_neg(n_src);
            for (const Fragment& cell : cells) {
                if (cell.edge.size() < 3) continue;
                const geom::HPointD pt = interior_point(shared_planes, cell);
                for (std::size_t s = 0; s < n_src; ++s) {
                    RaySupport sup{};
                    sup.planes = src_planes[s].data();
                    sup.index[0] = &src_idx[s][0];
                    sup.index[1] = &src_idx[s][1];
                    sup.index[2] = &src_idx[s][2];
                    sup.prefilter = true;
                    int w_other = 0, c_front = 0, c_back = 0;
                    winding_split(input.sources[s], pt, plane, &w_other, &c_front, &c_back, sup);
                    w_pos[s] = w_other + c_front;
                    w_neg[s] = w_other + c_back;
                }
                const bool in_pos = input.indicator.eval(w_pos);
                const bool in_neg = input.indicator.eval(w_neg);
                if (in_pos) {
                    Poly cap{};
                    cap.frag.support = q_id;
                    cap.frag.flipped = !q_flipped;
                    cap.frag.edge = cell.edge;
                    if (cap.frag.flipped) std::reverse(cap.frag.edge.begin(), cap.frag.edge.end());
                    cap.aabb = cap_aabb;
                    cap.src = kNoPolyTag;
                    cap.tag = kNoPolyTag;
                    pos_polys.push_back(std::move(cap));
                }
                if (in_neg) {
                    Poly cap{};
                    cap.frag.support = q_id;
                    cap.frag.flipped = q_flipped;
                    cap.frag.edge = cell.edge;
                    if (cap.frag.flipped) std::reverse(cap.frag.edge.begin(), cap.frag.edge.end());
                    cap.aabb = cap_aabb;
                    cap.src = kNoPolyTag;
                    cap.tag = kNoPolyTag;
                    neg_polys.push_back(std::move(cap));
                }
            }
        }
    }

    res.positive.table = shared_planes;
    res.positive.polys = std::move(pos_polys);
    res.positive.sources = input.sources;
    res.positive.indicator = input.indicator;

    res.negative.table = std::move(shared_planes);
    res.negative.polys = std::move(neg_polys);
    res.negative.sources = input.sources;
    res.negative.indicator = input.indicator;
    return res;
}

inline SliceResult slice(const mesh::TriMesh& input, const geom::PlaneD& plane) {
    return slice(from_mesh(input), plane);
}

/// 平面の片側（keep_positive=true なら N・p + d >= 0、false なら <= 0）だけを残す厳密切断。
inline PolySoup clip(const PolySoup& input, const geom::PlaneD& plane, bool keep_positive = true) {
    SliceResult sr = slice(input, plane);
    return keep_positive ? std::move(sr.positive) : std::move(sr.negative);
}

inline PolySoup clip(const mesh::TriMesh& input, const geom::PlaneD& plane,
                     bool keep_positive = true) {
    return clip(from_mesh(input), plane, keep_positive);
}

// ============================================================================
// 3. 連結成分（シェル）分離
// ============================================================================

struct ComponentMap {
    std::vector<std::uint32_t> tri_component;
    std::size_t num_components = 0;
};

/// 共有辺（無向）で連結な三角形の連結成分 ID を決定的に割り当てる。
inline ComponentMap connected_components(const std::vector<mesh::Tri>& triangles) {
    ComponentMap cm{};
    const std::size_t nt = triangles.size();
    cm.tri_component.assign(nt, static_cast<std::uint32_t>(-1));
    if (nt == 0) return cm;

    std::unordered_map<std::uint64_t, std::vector<std::uint32_t>> edge_tris;
    edge_tris.reserve(nt * 2);
    for (std::size_t ti = 0; ti < nt; ++ti) {
        const mesh::Tri& t = triangles[ti];
        for (int e = 0; e < 3; ++e) {
            edge_tris[query_detail::edge_key_undirected(t[e], t[(e + 1) % 3])].push_back(
                static_cast<std::uint32_t>(ti));
        }
    }

    std::queue<std::uint32_t> q;
    std::uint32_t comp_id = 0;
    for (std::size_t start = 0; start < nt; ++start) {
        if (cm.tri_component[start] != static_cast<std::uint32_t>(-1)) continue;
        cm.tri_component[start] = comp_id;
        q.push(static_cast<std::uint32_t>(start));
        while (!q.empty()) {
            const std::uint32_t cur = q.front();
            q.pop();
            const mesh::Tri& t = triangles[cur];
            for (int e = 0; e < 3; ++e) {
                const auto it =
                    edge_tris.find(query_detail::edge_key_undirected(t[e], t[(e + 1) % 3]));
                if (it == edge_tris.end()) continue;
                for (std::uint32_t nb : it->second) {
                    if (cm.tri_component[nb] == static_cast<std::uint32_t>(-1)) {
                        cm.tri_component[nb] = comp_id;
                        q.push(nb);
                    }
                }
            }
        }
        ++comp_id;
    }
    cm.num_components = comp_id;
    return cm;
}

/// TriMesh を辺連結シェルごとに分離する（頂点配列もシェルごとに詰める）。
inline std::vector<mesh::TriMesh> split_shells(const mesh::TriMesh& m) {
    const ComponentMap cm = connected_components(m.triangles);
    std::vector<mesh::TriMesh> shells(cm.num_components);
    if (cm.num_components == 0) return shells;

    std::vector<std::unordered_map<mesh::VertexId, mesh::VertexId>> vmaps(cm.num_components);
    for (std::size_t ti = 0; ti < m.triangles.size(); ++ti) {
        const std::uint32_t cid = cm.tri_component[ti];
        mesh::TriMesh& dst = shells[cid];
        auto& vm = vmaps[cid];
        mesh::Tri out_t{};
        for (int k = 0; k < 3; ++k) {
            const mesh::VertexId old_v = m.triangles[ti][k];
            auto [it, ins] = vm.emplace(old_v, static_cast<mesh::VertexId>(dst.vertices.size()));
            if (ins) dst.vertices.push_back(m.vertices[old_v]);
            out_t[k] = it->second;
        }
        dst.triangles.push_back(out_t);
    }
    return shells;
}

/// SoupMesh を辺連結シェルごとに分離する（由来タグ tri_src / tri_tag / tri_poly 等も保持）。
inline std::vector<SoupMesh> split_shells(const SoupMesh& m) {
    const ComponentMap cm = connected_components(m.triangles);
    std::vector<SoupMesh> shells(cm.num_components);
    if (cm.num_components == 0) return shells;

    const bool has_src = (m.tri_src.size() == m.triangles.size());
    const bool has_tag = (m.tri_tag.size() == m.triangles.size());
    const bool has_poly = (m.tri_poly.size() == m.triangles.size());
    const bool has_vplanes = (m.vertex_key.size() == m.vertices.size());
    const bool has_vsplit = (m.vertex_split_src.size() == m.vertices.size());

    std::vector<std::unordered_map<mesh::VertexId, mesh::VertexId>> vmaps(cm.num_components);
    for (std::size_t ti = 0; ti < m.triangles.size(); ++ti) {
        const std::uint32_t cid = cm.tri_component[ti];
        SoupMesh& dst = shells[cid];
        auto& vm = vmaps[cid];
        mesh::Tri out_t{};
        for (int k = 0; k < 3; ++k) {
            const mesh::VertexId old_v = m.triangles[ti][k];
            auto [it, ins] = vm.emplace(old_v, static_cast<mesh::VertexId>(dst.vertices.size()));
            if (ins) {
                dst.vertices.push_back(m.vertices[old_v]);
                if (has_vplanes) dst.vertex_key.push_back(m.vertex_key[old_v]);
                if (has_vsplit) dst.vertex_split_src.push_back(m.vertex_split_src[old_v]);
            }
            out_t[k] = it->second;
        }
        dst.triangles.push_back(out_t);
        if (has_src) dst.tri_src.push_back(m.tri_src[ti]);
        if (has_tag) dst.tri_tag.push_back(m.tri_tag[ti]);
        if (has_poly) dst.tri_poly.push_back(m.tri_poly[ti]);
    }
    return shells;
}

// ============================================================================
// 4. バウンディングボックス・符号付き体積
// ============================================================================

struct ExactBBoxI {
    geom::IPoint min{0, 0, 0};
    geom::IPoint max{0, 0, 0};
    bool valid = false;
};

struct ExactBBoxH {
    geom::HPointD min_x{}, max_x{};
    geom::HPointD min_y{}, max_y{};
    geom::HPointD min_z{}, max_z{};
    bool valid = false;
};

struct BBoxD {
    geom::Vec3d min{0.0, 0.0, 0.0};
    geom::Vec3d max{0.0, 0.0, 0.0};
    bool valid = false;
};

inline ExactBBoxI bounding_box(const mesh::TriMesh& m) noexcept {
    ExactBBoxI bb{};
    if (m.vertices.empty()) return bb;
    bb.min = m.vertices[0];
    bb.max = m.vertices[0];
    bb.valid = true;
    for (std::size_t i = 1; i < m.vertices.size(); ++i) {
        const geom::IPoint& p = m.vertices[i];
        bb.min.x = std::min(bb.min.x, p.x);
        bb.min.y = std::min(bb.min.y, p.y);
        bb.min.z = std::min(bb.min.z, p.z);
        bb.max.x = std::max(bb.max.x, p.x);
        bb.max.y = std::max(bb.max.y, p.y);
        bb.max.z = std::max(bb.max.z, p.z);
    }
    return bb;
}

/// SoupMesh の各軸最小・最大同次頂点を厳密比較 `geom::cmp_h` で求める。
inline ExactBBoxH exact_bounding_box(const SoupMesh& m) noexcept {
    ExactBBoxH bb{};
    if (m.vertices.empty()) return bb;
    bb.min_x = bb.max_x = bb.min_y = bb.max_y = bb.min_z = bb.max_z = m.vertices[0];
    bb.valid = true;
    for (std::size_t i = 1; i < m.vertices.size(); ++i) {
        const geom::HPointD& p = m.vertices[i];
        if (geom::cmp_h(p, bb.min_x, geom::Axis::X) < 0) bb.min_x = p;
        if (geom::cmp_h(p, bb.max_x, geom::Axis::X) > 0) bb.max_x = p;
        if (geom::cmp_h(p, bb.min_y, geom::Axis::Y) < 0) bb.min_y = p;
        if (geom::cmp_h(p, bb.max_y, geom::Axis::Y) > 0) bb.max_y = p;
        if (geom::cmp_h(p, bb.min_z, geom::Axis::Z) < 0) bb.min_z = p;
        if (geom::cmp_h(p, bb.max_z, geom::Axis::Z) > 0) bb.max_z = p;
    }
    return bb;
}

/// SoupMesh のバウンディングボックスを整数格子座標系の倍精度 Vec3d で返す。
inline BBoxD bounding_box_d(const SoupMesh& m) noexcept {
    const ExactBBoxH eb = exact_bounding_box(m);
    if (!eb.valid) return {};
    BBoxD bb{};
    bb.valid = true;
    bb.min = {geom::to_double3(eb.min_x).x, geom::to_double3(eb.min_y).y,
              geom::to_double3(eb.min_z).z};
    bb.max = {geom::to_double3(eb.max_x).x, geom::to_double3(eb.max_y).y,
              geom::to_double3(eb.max_z).z};
    return bb;
}

/// TriMesh の符号付き体積（整数格子単位系、厳密整数 signed_volume6 を高精度 double 化）。
inline double signed_volume(const mesh::TriMesh& m) noexcept {
    if (m.triangles.empty()) return 0.0;
    return geom::fixed_to_double(mesh::signed_volume6(m)) / 6.0;
}

/// SoupMesh の符号付き体積（整数格子単位系、各 HPointD を 53bit 精度で double 化して積算）。
inline double signed_volume(const SoupMesh& m) noexcept {
    if (m.triangles.empty()) return 0.0;
    std::vector<geom::Vec3d> pts;
    pts.reserve(m.vertices.size());
    for (const geom::HPointD& h : m.vertices) pts.push_back(geom::to_double3(h));
    double sum6 = 0.0;
    for (const mesh::Tri& t : m.triangles) {
        const geom::Vec3d& a = pts[t[0]];
        const geom::Vec3d& b = pts[t[1]];
        const geom::Vec3d& c = pts[t[2]];
        const double cx = b.y * c.z - b.z * c.y;
        const double cy = b.z * c.x - b.x * c.z;
        const double cz = b.x * c.y - b.y * c.x;
        sum6 += a.x * cx + a.y * cy + a.z * cz;
    }
    return sum6 / 6.0;
}

// ============================================================================
// 5. 由来タグ（tri_src / tri_tag）による属性引き継ぎヘルパー
// ============================================================================

/// 出力三角形ごとの面属性（マテリアル ID・面法線・グループ ID 等）を
/// `SoupMesh::tri_src` と `SoupMesh::tri_tag` から自動引き継ぎする。
template <typename T>
inline std::vector<T> transfer_face_attributes(const SoupMesh& out,
                                               const std::vector<std::vector<T>>& source_attrs,
                                               const T& fallback = T{}) {
    const std::size_t nt = out.triangles.size();
    std::vector<T> result(nt, fallback);
    if (out.tri_src.size() != nt || out.tri_tag.size() != nt) return result;
    for (std::size_t i = 0; i < nt; ++i) {
        const int s = out.tri_src[i];
        const std::uint32_t tag = out.tri_tag[i];
        if (s < 0 || tag == kNoPolyTag) continue;
        const std::size_t si = static_cast<std::size_t>(s);
        if (si < source_attrs.size() && tag < source_attrs[si].size()) {
            result[i] = source_attrs[si][tag];
        }
    }
    return result;
}

/// 三角形 (a, b, c) 上の点 p に対する重心座標 (u, v, w)（p = u*a + v*b + w*c, u+v+w=1）。
struct BarycentricWeights {
    double u = 0.0;
    double v = 0.0;
    double w = 0.0;
    bool valid = false;
};

inline BarycentricWeights barycentric_on_triangle(const geom::Vec3d& p, const geom::Vec3d& a,
                                                  const geom::Vec3d& b,
                                                  const geom::Vec3d& c) noexcept {
    const double v0x = b.x - a.x, v0y = b.y - a.y, v0z = b.z - a.z;
    const double v1x = c.x - a.x, v1y = c.y - a.y, v1z = c.z - a.z;
    const double v2x = p.x - a.x, v2y = p.y - a.y, v2z = p.z - a.z;

    const double d00 = v0x * v0x + v0y * v0y + v0z * v0z;
    const double d01 = v0x * v1x + v0y * v1y + v0z * v1z;
    const double d11 = v1x * v1x + v1y * v1y + v1z * v1z;
    const double d20 = v2x * v0x + v2y * v0y + v2z * v0z;
    const double d21 = v2x * v1x + v2y * v1y + v2z * v1z;
    const double denom = d00 * d11 - d01 * d01;
    if (std::abs(denom) <= 1e-30) return {};

    const double inv = 1.0 / denom;
    const double v = (d11 * d20 - d01 * d21) * inv;
    const double w = (d00 * d21 - d01 * d20) * inv;
    const double u = 1.0 - v - w;
    return {u, v, w, true};
}

/// 出力三角形の各角（3 頂点）の属性（UV・頂点法線・頂点色等）を、
/// 元メッシュの対応三角形上の重心補間で引き継ぐ。
template <typename T, typename LerpFn>
inline std::vector<std::array<T, 3>> transfer_corner_attributes(
    const SoupMesh& out, const std::vector<mesh::TriMesh>& sources,
    const std::vector<std::vector<std::array<T, 3>>>& source_corner_attrs, LerpFn lerp,
    const T& fallback = T{}) {
    const std::size_t nt = out.triangles.size();
    std::vector<std::array<T, 3>> result(nt, {fallback, fallback, fallback});
    if (out.tri_src.size() != nt || out.tri_tag.size() != nt) return result;

    std::vector<geom::Vec3d> out_pts;
    out_pts.reserve(out.vertices.size());
    for (const geom::HPointD& h : out.vertices) out_pts.push_back(geom::to_double3(h));

    const auto ip_to_vec = [](const geom::IPoint& p) noexcept -> geom::Vec3d {
        return {static_cast<double>(p.x), static_cast<double>(p.y), static_cast<double>(p.z)};
    };

    for (std::size_t i = 0; i < nt; ++i) {
        const int s = out.tri_src[i];
        const std::uint32_t tag = out.tri_tag[i];
        if (s < 0 || tag == kNoPolyTag) continue;
        const std::size_t si = static_cast<std::size_t>(s);
        if (si >= sources.size() || si >= source_corner_attrs.size()) continue;
        if (tag >= sources[si].triangles.size() || tag >= source_corner_attrs[si].size()) continue;

        const mesh::Tri& st = sources[si].triangles[tag];
        const geom::Vec3d sa = ip_to_vec(sources[si].vertices[st[0]]);
        const geom::Vec3d sb = ip_to_vec(sources[si].vertices[st[1]]);
        const geom::Vec3d sc = ip_to_vec(sources[si].vertices[st[2]]);
        const auto& ca = source_corner_attrs[si][tag];

        for (int k = 0; k < 3; ++k) {
            const BarycentricWeights bw =
                barycentric_on_triangle(out_pts[out.triangles[i][k]], sa, sb, sc);
            if (bw.valid) {
                result[i][k] = lerp(ca[0], ca[1], ca[2], bw.u, bw.v, bw.w);
            }
        }
    }
    return result;
}

}  // namespace krisite::csg

#endif  // KRISITE_CSG_QUERY_HPP
