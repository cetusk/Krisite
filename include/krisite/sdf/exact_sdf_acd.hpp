// Krisite — 厳密符号付き距離場（Exact SDF）・貫通深度クエリ・近似凸分解（ACD）（Phase 12）
//
// Layer 2 (Exact-Certified Spatial Queries & Convex Decomposition):
//   - `ExactSdf`: 3D AABB BVH ＋ Ericson (2005) 厳密 Voronoi 点-三角形最近接点 ＋ Phase 8
//     `MeshGwn` 符号による高速・厳密符号付き距離場（決定論的並列バッチ評価 `t=1 == t=N`）
//   - `compute_distance_and_penetration`: 2 立体間の最小距離 / 最大貫通深度クエリ
//   - `approximate_convex_decomposition`: Layer 1 厳密平面切断 (`csg::slice`) ＋ Phase 9A
//     厳密 3D 凸包 (`geom::convex_hull_3d`) による凹率制御付き近似凸分解（全出力が水密凸多面体
//     `MF=1`）
//
// 品質保証憲章:
//   - 外部依存ゼロ・MIT ライセンス・純 C++20 ヘッダオンリー
#ifndef KRISITE_SDF_EXACT_SDF_ACD_HPP
#define KRISITE_SDF_EXACT_SDF_ACD_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

#include "krisite/csg/query.hpp"
#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/geom/convex_hull.hpp"
#include "krisite/geom/quantize.hpp"
#include "krisite/gwn/mesh_gwn.hpp"
#include "krisite/par/parallel_for.hpp"

namespace krisite::sdf {

// ---------------------------------------------------------------------------
// 1. 厳密点-三角形最近接点（Ericson 2005 全 7 Voronoi 領域）
// ---------------------------------------------------------------------------

inline geom::Vec3d closest_point_on_triangle(const geom::Vec3d& p, const geom::Vec3d& a,
                                             const geom::Vec3d& b, const geom::Vec3d& c) noexcept {
    const geom::Vec3d ab = ddg::v_sub(b, a);
    const geom::Vec3d ac = ddg::v_sub(c, a);
    const geom::Vec3d ap = ddg::v_sub(p, a);

    const double d1 = ddg::v_dot(ab, ap);
    const double d2 = ddg::v_dot(ac, ap);
    if (d1 <= 0.0 && d2 <= 0.0) return a;  // Voronoi A

    const geom::Vec3d bp = ddg::v_sub(p, b);
    const double d3 = ddg::v_dot(ab, bp);
    const double d4 = ddg::v_dot(ac, bp);
    if (d3 >= 0.0 && d4 <= d3) return b;  // Voronoi B

    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
        const double v = d1 / (d1 - d3);
        return ddg::v_add(a, ddg::v_scale(ab, v));  // Voronoi AB
    }

    const geom::Vec3d cp = ddg::v_sub(p, c);
    const double d5 = ddg::v_dot(ab, cp);
    const double d6 = ddg::v_dot(ac, cp);
    if (d6 >= 0.0 && d5 <= d6) return c;  // Voronoi C

    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
        const double w = d2 / (d2 - d6);
        return ddg::v_add(a, ddg::v_scale(ac, w));  // Voronoi AC
    }

    const double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
        const double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return ddg::v_add(b, ddg::v_scale(ddg::v_sub(c, b), w));  // Voronoi BC
    }

    const double denom = 1.0 / (va + vb + vc);
    const double v = vb * denom;
    const double w = vc * denom;
    return ddg::v_add(a, ddg::v_add(ddg::v_scale(ab, v), ddg::v_scale(ac, w)));  // Face interior
}

// ---------------------------------------------------------------------------
// 2. ExactSdf（BVH 最近接距離 ＋ Phase 8 MeshGwn 巻き数符号）
// ---------------------------------------------------------------------------

struct SdfQueryResult {
    double signed_distance = 0.0;    ///< 内部で負 (< 0)、外部で正 (> 0)
    double unsigned_distance = 0.0;  ///< 非負ユークリッド距離
    geom::Vec3d closest_point{0, 0, 0};
    std::uint32_t closest_triangle = 0;
    bool inside = false;
};

class ExactSdf {
public:
    ExactSdf() = default;

    explicit ExactSdf(const ddg::SurfaceMesh& m, std::size_t leaf_size = 8)
        : mesh_(m), gwn_(m.vertices, m.triangles), leaf_size_(leaf_size > 0 ? leaf_size : 8) {
        build_bvh();
    }

    bool empty() const noexcept { return mesh_.empty() || nodes_.empty(); }

    /// 単一点 `q` に対する厳密符号付き距離・最近接点・内外判定を O(log F) で計算する。
    SdfQueryResult query(const geom::Vec3d& q, double gwn_beta = 2.0) const noexcept {
        SdfQueryResult res;
        if (empty()) return res;

        double best_d2 = std::numeric_limits<double>::infinity();
        geom::Vec3d best_pt{0, 0, 0};
        std::uint32_t best_tri = 0;
        traverse(0, q, best_d2, best_pt, best_tri);

        const double dist = std::sqrt(std::max(0.0, best_d2));
        const double w = gwn_.eval(q, gwn_beta);
        const bool is_in = (w > 0.5);
        res.unsigned_distance = dist;
        res.signed_distance = is_in ? -dist : dist;
        res.closest_point = best_pt;
        res.closest_triangle = best_tri;
        res.inside = is_in;
        return res;
    }

    /// 複数クエリ点の決定論的並列評価（`t=1 == t=N` ビット完全一致）。
    std::vector<double> eval_batch(const std::vector<geom::Vec3d>& queries, unsigned threads = 1,
                                   double gwn_beta = 2.0) const {
        const std::size_t n = queries.size();
        std::vector<double> out(n, 0.0);
        if (empty() || n == 0) return out;
        par::parallel_for(n, threads, [&](std::size_t i, unsigned) {
            out[i] = query(queries[i], gwn_beta).signed_distance;
        });
        return out;
    }

private:
    struct Box {
        geom::Vec3d lo{0, 0, 0};
        geom::Vec3d hi{0, 0, 0};

        double dist2_to(const geom::Vec3d& p) const noexcept {
            const double dx = (p.x < lo.x) ? (lo.x - p.x) : (p.x > hi.x ? p.x - hi.x : 0.0);
            const double dy = (p.y < lo.y) ? (lo.y - p.y) : (p.y > hi.y ? p.y - hi.y : 0.0);
            const double dz = (p.z < lo.z) ? (lo.z - p.z) : (p.z > hi.z ? p.z - hi.z : 0.0);
            return dx * dx + dy * dy + dz * dz;
        }
    };

    struct Node {
        Box box;
        std::uint32_t left = 0;
        std::uint32_t right = 0;
        std::uint32_t begin = 0;
        std::uint32_t count = 0;
        bool is_leaf() const noexcept { return count > 0; }
    };

    void build_bvh() {
        const std::size_t nt = mesh_.num_triangles();
        if (nt == 0) return;
        tri_ids_.resize(nt);
        std::iota(tri_ids_.begin(), tri_ids_.end(), 0u);
        tri_boxes_.resize(nt);
        tri_centers_.resize(nt);
        for (std::size_t i = 0; i < nt; ++i) {
            const mesh::Tri& t = mesh_.triangles[i];
            const geom::Vec3d& a = mesh_.vertices[t[0]];
            const geom::Vec3d& b = mesh_.vertices[t[1]];
            const geom::Vec3d& c = mesh_.vertices[t[2]];
            tri_boxes_[i] = {
                {std::min({a.x, b.x, c.x}), std::min({a.y, b.y, c.y}), std::min({a.z, b.z, c.z})},
                {std::max({a.x, b.x, c.x}), std::max({a.y, b.y, c.y}), std::max({a.z, b.z, c.z})}};
            tri_centers_[i] = {(a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0,
                               (a.z + b.z + c.z) / 3.0};
        }
        nodes_.reserve(nt * 2);
        build_node(0, static_cast<std::uint32_t>(nt));
    }

    std::uint32_t build_node(std::uint32_t beg, std::uint32_t end) {
        const auto nid = static_cast<std::uint32_t>(nodes_.size());
        nodes_.emplace_back();

        Box b{{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(),
               std::numeric_limits<double>::infinity()},
              {-std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(),
               -std::numeric_limits<double>::infinity()}};
        for (std::uint32_t i = beg; i < end; ++i) {
            const Box& tb = tri_boxes_[tri_ids_[i]];
            b.lo = {std::min(b.lo.x, tb.lo.x), std::min(b.lo.y, tb.lo.y),
                    std::min(b.lo.z, tb.lo.z)};
            b.hi = {std::max(b.hi.x, tb.hi.x), std::max(b.hi.y, tb.hi.y),
                    std::max(b.hi.z, tb.hi.z)};
        }
        nodes_[nid].box = b;

        const std::uint32_t cnt = end - beg;
        if (cnt <= leaf_size_) {
            nodes_[nid].begin = beg;
            nodes_[nid].count = cnt;
            return nid;
        }

        const double ex = b.hi.x - b.lo.x;
        const double ey = b.hi.y - b.lo.y;
        const double ez = b.hi.z - b.lo.z;
        const int ax = (ex >= ey && ex >= ez) ? 0 : (ey >= ez ? 1 : 2);
        const std::uint32_t mid = beg + cnt / 2;
        std::nth_element(tri_ids_.begin() + beg, tri_ids_.begin() + mid, tri_ids_.begin() + end,
                         [&](std::uint32_t i, std::uint32_t j) {
                             const geom::Vec3d& ci = tri_centers_[i];
                             const geom::Vec3d& cj = tri_centers_[j];
                             const double vi = ax == 0 ? ci.x : (ax == 1 ? ci.y : ci.z);
                             const double vj = ax == 0 ? cj.x : (ax == 1 ? cj.y : cj.z);
                             return (vi != vj) ? (vi < vj) : (i < j);
                         });
        const std::uint32_t l = build_node(beg, mid);
        const std::uint32_t r = build_node(mid, end);
        nodes_[nid].left = l;
        nodes_[nid].right = r;
        return nid;
    }

    void traverse(std::uint32_t nid, const geom::Vec3d& q, double& best_d2, geom::Vec3d& best_pt,
                  std::uint32_t& best_tri) const noexcept {
        const Node& nd = nodes_[nid];
        if (nd.box.dist2_to(q) >= best_d2) return;
        if (nd.is_leaf()) {
            for (std::uint32_t i = nd.begin; i < nd.begin + nd.count; ++i) {
                const std::uint32_t ti = tri_ids_[i];
                const mesh::Tri& t = mesh_.triangles[ti];
                const geom::Vec3d cp = closest_point_on_triangle(
                    q, mesh_.vertices[t[0]], mesh_.vertices[t[1]], mesh_.vertices[t[2]]);
                const double d2 = ddg::v_norm2(ddg::v_sub(q, cp));
                if (d2 < best_d2) {
                    best_d2 = d2;
                    best_pt = cp;
                    best_tri = ti;
                }
            }
            return;
        }
        const double dl = nodes_[nd.left].box.dist2_to(q);
        const double dr = nodes_[nd.right].box.dist2_to(q);
        if (dl <= dr) {
            if (dl < best_d2) traverse(nd.left, q, best_d2, best_pt, best_tri);
            if (dr < best_d2) traverse(nd.right, q, best_d2, best_pt, best_tri);
        } else {
            if (dr < best_d2) traverse(nd.right, q, best_d2, best_pt, best_tri);
            if (dl < best_d2) traverse(nd.left, q, best_d2, best_pt, best_tri);
        }
    }

    ddg::SurfaceMesh mesh_;
    gwn::MeshGwn gwn_;
    std::size_t leaf_size_ = 8;
    std::vector<std::uint32_t> tri_ids_;
    std::vector<Box> tri_boxes_;
    std::vector<geom::Vec3d> tri_centers_;
    std::vector<Node> nodes_;
};

// ---------------------------------------------------------------------------
// 3. 2 立体間の最小距離・貫通深度クエリ
// ---------------------------------------------------------------------------

struct PairDistanceResult {
    /// 最小符号付き距離（分離時は正、貫通時は負）
    double min_signed_distance = 0.0;
    /// 最大貫通深度（>= 0、非接触なら 0）
    double penetration_depth = 0.0;
    bool penetrating = false;
};

/// 2 つの閉ソリッド `a`・`b` 間の最小距離および最大貫通深度を評価する。
inline PairDistanceResult compute_distance_and_penetration(const ddg::SurfaceMesh& a,
                                                           const ddg::SurfaceMesh& b) {
    PairDistanceResult res;
    if (a.empty() || b.empty()) return res;
    const ExactSdf sdf_a(a);
    const ExactSdf sdf_b(b);

    double min_sd = std::numeric_limits<double>::infinity();
    for (const auto& p : b.vertices) {
        min_sd = std::min(min_sd, sdf_a.query(p).signed_distance);
    }
    for (const auto& p : a.vertices) {
        min_sd = std::min(min_sd, sdf_b.query(p).signed_distance);
    }
    res.min_signed_distance = min_sd;
    if (min_sd < 0.0) {
        res.penetrating = true;
        res.penetration_depth = -min_sd;
    }
    return res;
}

// ---------------------------------------------------------------------------
// 4. 厳密保証付き近似凸分解（ACD: Layer 1 csg::slice ＋ Phase 9A 厳密 3D 凸包）
// ---------------------------------------------------------------------------

struct AcdOptions {
    /// 許容する凹率上限 `(Vol(CH) - Vol(P)) / Vol(CH)`（既定 0.05 = 5%）。
    double max_concavity_ratio = 0.05;
    /// 最大再帰分割深さ（有界上限 6）。
    int max_depth = 4;
    /// 出力凸パーツ数の上限。
    std::size_t max_hulls = 16;
};

struct AcdResult {
    /// 各凸パーツの厳密 3D 凸包メッシュ（全件閉じた凸 2-多様体 `MF=1`, χ=2）。
    std::vector<ddg::SurfaceMesh> convex_hulls;
    double initial_concavity = 0.0;
    double max_part_concavity = 0.0;
};

namespace detail {

inline double surface_signed_volume(const ddg::SurfaceMesh& m) noexcept {
    double v = 0.0;
    for (const mesh::Tri& t : m.triangles) {
        v += ddg::v_dot(m.vertices[t[0]], ddg::v_cross(m.vertices[t[1]], m.vertices[t[2]])) / 6.0;
    }
    return v;
}

inline ddg::SurfaceMesh soup_to_surface(const csg::PolySoup& s, const geom::GridTransform& xf) {
    const csg::SoupMesh sm = csg::to_mesh(s);
    ddg::SurfaceMesh out;
    out.vertices.resize(sm.vertices.size());
    for (std::size_t i = 0; i < sm.vertices.size(); ++i) {
        out.vertices[i] = geom::dequantize(sm.vertices[i], xf);
    }
    out.triangles = sm.triangles;
    return out;
}

inline ddg::SurfaceMesh exact_hull_of_surface(const ddg::SurfaceMesh& m,
                                              const geom::GridTransform& xf) {
    std::vector<geom::IPoint> ipts(m.vertices.size());
    for (std::size_t i = 0; i < m.vertices.size(); ++i) {
        ipts[i] = geom::quantize(m.vertices[i], xf);
    }
    const geom::ConvexHull3D ch = geom::convex_hull_3d(ipts);
    ddg::SurfaceMesh out;
    out.vertices.resize(ch.mesh.vertices.size());
    for (std::size_t i = 0; i < ch.mesh.vertices.size(); ++i) {
        out.vertices[i] = geom::dequantize(ch.mesh.vertices[i], xf);
    }
    out.triangles = ch.mesh.triangles;
    return out;
}

}  // namespace detail

/// 凹閉ソリッドを Layer 1 厳密平面切断（`csg::slice`）＋ Phase 9A 厳密 3D 凸包により、
/// 凹率 `max_concavity_ratio` 以下の水密凸パーツ群へ分解する。
inline AcdResult approximate_convex_decomposition(const ddg::SurfaceMesh& solid,
                                                  const AcdOptions& opts = {}) {
    AcdResult res;
    if (solid.empty()) return res;

    const geom::GridTransform xf = geom::GridTransform::from_points(solid.vertices, 0.85);
    const mesh::TriMesh q = geom::quantize_mesh(solid.vertices, solid.triangles, xf).mesh;
    csg::PolySoup root = csg::from_mesh(q);

    struct Piece {
        csg::PolySoup soup;
        ddg::SurfaceMesh surf;
        ddg::SurfaceMesh hull;
        double concavity = 0.0;
        int depth = 0;
    };

    auto make_piece = [&](csg::PolySoup s, int depth) -> Piece {
        Piece p;
        p.soup = std::move(s);
        p.depth = depth;
        p.surf = detail::soup_to_surface(p.soup, xf);
        if (p.surf.empty()) return p;
        p.hull = detail::exact_hull_of_surface(p.surf, xf);
        const double vp = std::max(0.0, detail::surface_signed_volume(p.surf));
        const double vh = std::max(1e-18, detail::surface_signed_volume(p.hull));
        p.concavity = std::max(0.0, (vh - vp) / vh);
        return p;
    };

    std::vector<Piece> queue;
    queue.push_back(make_piece(std::move(root), 0));
    if (queue[0].surf.empty()) return res;
    res.initial_concavity = queue[0].concavity;

    const int max_d = std::clamp(opts.max_depth, 0, 6);
    const std::size_t max_h = std::max<std::size_t>(1, opts.max_hulls);

    while (queue.size() < max_h) {
        // 最も凹率が大きく、さらに分割可能なピースを選択
        std::size_t best_i = queue.size();
        double best_c = opts.max_concavity_ratio;
        for (std::size_t i = 0; i < queue.size(); ++i) {
            if (queue[i].depth < max_d && queue[i].concavity > best_c) {
                best_c = queue[i].concavity;
                best_i = i;
            }
        }
        if (best_i == queue.size()) break;

        Piece cur = std::move(queue[best_i]);
        queue.erase(queue.begin() + static_cast<std::ptrdiff_t>(best_i));

        // 3 軸中央切断平面のうち、分割後の合計凸包体積を最も小さくする平面を選ぶ
        geom::Vec3d bmin{std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::infinity()};
        geom::Vec3d bmax{-std::numeric_limits<double>::infinity(),
                         -std::numeric_limits<double>::infinity(),
                         -std::numeric_limits<double>::infinity()};
        for (const auto& v : cur.surf.vertices) {
            bmin = {std::min(bmin.x, v.x), std::min(bmin.y, v.y), std::min(bmin.z, v.z)};
            bmax = {std::max(bmax.x, v.x), std::max(bmax.y, v.y), std::max(bmax.z, v.z)};
        }
        const geom::Vec3d mid{0.5 * (bmin.x + bmax.x), 0.5 * (bmin.y + bmax.y),
                              0.5 * (bmin.z + bmax.z)};
        const std::array<geom::Vec3d, 3> axes = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
        const std::array<geom::Vec3d, 3> t1s = {{{0, 1, 0}, {0, 0, 1}, {1, 0, 0}}};
        const std::array<geom::Vec3d, 3> t2s = {{{0, 0, 1}, {1, 0, 0}, {0, 1, 0}}};

        double best_hull_vol = std::numeric_limits<double>::infinity();
        Piece best_pos, best_neg;
        bool found_split = false;
        const double span = 0.25 * xf.scale * static_cast<double>(kCoordMax);

        for (int ax = 0; ax < 3; ++ax) {
            (void)axes[static_cast<std::size_t>(ax)];
            const geom::IPoint p0 = geom::quantize(mid, xf);
            const geom::IPoint p1 = geom::quantize(
                ddg::v_add(mid, ddg::v_scale(t1s[static_cast<std::size_t>(ax)], span)), xf);
            const geom::IPoint p2 = geom::quantize(
                ddg::v_add(mid, ddg::v_scale(t2s[static_cast<std::size_t>(ax)], span)), xf);
            if (p0 == p1 || p1 == p2 || p2 == p0) continue;
            const geom::PlaneD pl = geom::plane_from_triangle(p0, p1, p2);
            if (arith::is_zero(pl.a) && arith::is_zero(pl.b) && arith::is_zero(pl.c)) continue;

            csg::SliceResult sr = csg::slice(cur.soup, pl);
            if (sr.positive.polys.empty() || sr.negative.polys.empty()) continue;

            Piece pp = make_piece(std::move(sr.positive), cur.depth + 1);
            Piece pn = make_piece(std::move(sr.negative), cur.depth + 1);
            if (pp.surf.empty() || pn.surf.empty()) continue;

            const double hv =
                detail::surface_signed_volume(pp.hull) + detail::surface_signed_volume(pn.hull);
            if (hv < best_hull_vol) {
                best_hull_vol = hv;
                best_pos = std::move(pp);
                best_neg = std::move(pn);
                found_split = true;
            }
        }

        if (!found_split) {
            cur.depth = max_d;
            queue.push_back(std::move(cur));
            break;
        }
        queue.push_back(std::move(best_pos));
        queue.push_back(std::move(best_neg));
    }

    res.max_part_concavity = 0.0;
    for (auto& p : queue) {
        if (!p.hull.empty()) {
            res.max_part_concavity = std::max(res.max_part_concavity, p.concavity);
            res.convex_hulls.push_back(std::move(p.hull));
        }
    }
    return res;
}

}  // namespace krisite::sdf

#endif  // KRISITE_SDF_EXACT_SDF_ACD_HPP
