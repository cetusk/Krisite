#pragma once
// Krisite — Step 1: 厳密位相巻き数伝播（docs/DESIGN-nextgen-exact.md）
//
// 定理 1（自己シェル定数巻き数）および定理 2（AABB 非交差パッチ不変性）により、
// `classify` におけるレイキャスト回数を 100% ビット完全一致のまま大幅削減する。
//
// 外部依存ゼロ・ヘッダオンリー・スレッド数非依存決定性を保証。

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <utility>
#include <vector>

#include "krisite/csg/fragment.hpp"
#include "krisite/csg/plane_table.hpp"
#include "krisite/geom/plane.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/mesh/tri_mesh.hpp"
#include "krisite/octree/uniform_grid.hpp"
#include "krisite/par/thread_pool.hpp"

namespace krisite::csg::detail {

/// 閉整数 AABB の厳密交差判定。
inline bool aabb_overlaps_closed(const octree::Aabb& a, const octree::Aabb& b) noexcept {
    return !(a.hi[0] < b.lo[0] || b.hi[0] < a.lo[0] || a.hi[1] < b.lo[1] || b.hi[1] < a.lo[1] ||
             a.hi[2] < b.lo[2] || b.hi[2] < a.lo[2]);
}

/// 元の三角形の法線（`orig_pl`）に対し、`refpl` の法線が逆向きか（厳密 3 符号比較）。
/// 連鎖 CSG で `f.flipped` が書き換わっていても、支持平面同士の平行性から厳密に一意。
inline bool ref_vs_orig_flipped(const geom::PlaneD& refpl, const geom::PlaneD& orig_pl) noexcept {
    const int sa = arith::sign(orig_pl.a);
    if (sa != 0) return arith::sign(refpl.a) != sa;
    const int sb = arith::sign(orig_pl.b);
    if (sb != 0) return arith::sign(refpl.b) != sb;
    const int sc = arith::sign(orig_pl.c);
    return arith::sign(refpl.c) != sc;
}

/// 単純・高速な Disjoint Set Union（経路圧縮付き）。
struct PatchDsu {
    std::vector<std::uint32_t> parent;

    explicit PatchDsu(std::size_t n = 0) : parent(n) {
        std::iota(parent.begin(), parent.end(), std::uint32_t{0});
    }

    std::uint32_t find(std::uint32_t x) noexcept {
        std::uint32_t r = x;
        while (parent[r] != r) r = parent[r];
        while (parent[x] != r) {
            const std::uint32_t nx = parent[x];
            parent[x] = r;
            x = nx;
        }
        return r;
    }

    void unite(std::uint32_t a, std::uint32_t b) noexcept {
        a = find(a);
        b = find(b);
        if (a == b) return;
        if (a < b) {
            parent[b] = a;
        } else {
            parent[a] = b;
        }
    }
};

/// 厳密整数 AABB に基づくフラット空間 BVH（外部依存ゼロ・ヒープ断片化なし）。
class TriAabbBvh {
public:
    static constexpr std::uint32_t kNone = 0xFFFFFFFFu;
    static constexpr std::uint32_t kLeafSize = 8;

    struct Node {
        octree::Aabb box;
        std::uint32_t left = kNone;
        std::uint32_t right = kNone;
        std::uint32_t begin = 0;
        std::uint32_t end = 0;
    };

    void build(const std::vector<octree::Aabb>& aabbs) {
        nodes_.clear();
        order_.clear();
        aabbs_ = &aabbs;
        const std::size_t n = aabbs.size();
        if (n == 0) return;
        order_.resize(n);
        std::iota(order_.begin(), order_.end(), std::uint32_t{0});
        nodes_.reserve(2 * n / kLeafSize + 8);
        build_node(0, static_cast<std::uint32_t>(n));
    }

    bool empty() const noexcept { return nodes_.empty(); }
    const octree::Aabb& root_box() const noexcept { return nodes_[0].box; }

    struct SubtreePair {
        std::uint32_t a, b;
    };

    /// Expand top BVH levels of dual_overlaps into independent subtree pairs for parallel
    /// traversal.
    void collect_dual_subtrees(const TriAabbBvh& other, std::vector<SubtreePair>& out,
                               std::size_t target_tasks = 128) const {
        out.clear();
        if (nodes_.empty() || other.nodes_.empty()) return;
        if (!aabb_overlaps_closed(nodes_[0].box, other.nodes_[0].box)) return;
        std::vector<SubtreePair> cur = {{0, 0}};
        std::vector<SubtreePair> nxt;
        while (cur.size() < target_tasks) {
            nxt.clear();
            bool split_any = false;
            for (const SubtreePair& p : cur) {
                const Node& na = nodes_[p.a];
                const Node& nb = other.nodes_[p.b];
                const bool la = (na.left == kNone);
                const bool lb = (nb.left == kNone);
                if (la && lb) {
                    nxt.push_back(p);
                } else if (la || (!lb && (nb.end - nb.begin) > (na.end - na.begin))) {
                    split_any = true;
                    if (aabb_overlaps_closed(na.box, other.nodes_[nb.left].box)) {
                        nxt.push_back({p.a, nb.left});
                    }
                    if (aabb_overlaps_closed(na.box, other.nodes_[nb.right].box)) {
                        nxt.push_back({p.a, nb.right});
                    }
                } else {
                    split_any = true;
                    if (aabb_overlaps_closed(nodes_[na.left].box, nb.box)) {
                        nxt.push_back({na.left, p.b});
                    }
                    if (aabb_overlaps_closed(nodes_[na.right].box, nb.box)) {
                        nxt.push_back({na.right, p.b});
                    }
                }
            }
            cur.swap(nxt);
            if (!split_any || cur.empty()) break;
        }
        out = std::move(cur);
    }

    template <class Fn>
    void dual_overlaps_subtree(const TriAabbBvh& other, std::uint32_t root_a, std::uint32_t root_b,
                               Fn&& fn) const noexcept {
        const auto& aabbsA = *aabbs_;
        const auto& aabbsB = *other.aabbs_;
        SubtreePair stk[128];
        int top = 0;
        stk[top++] = {root_a, root_b};
        while (top > 0) {
            const SubtreePair p = stk[--top];
            const Node& na = nodes_[p.a];
            const Node& nb = other.nodes_[p.b];
            const bool la = (na.left == kNone);
            const bool lb = (nb.left == kNone);
            if (la && lb) {
                for (std::uint32_t i = na.begin; i < na.end; ++i) {
                    const std::uint32_t ti = order_[i];
                    const octree::Aabb& ba = aabbsA[ti];
                    if (!aabb_overlaps_closed(ba, nb.box)) continue;
                    for (std::uint32_t j = nb.begin; j < nb.end; ++j) {
                        const std::uint32_t tj = other.order_[j];
                        if (aabb_overlaps_closed(ba, aabbsB[tj])) fn(ti, tj);
                    }
                }
            } else if (la || (!lb && (nb.end - nb.begin) > (na.end - na.begin))) {
                if (aabb_overlaps_closed(na.box, other.nodes_[nb.right].box)) {
                    stk[top++] = {p.a, nb.right};
                }
                if (aabb_overlaps_closed(na.box, other.nodes_[nb.left].box)) {
                    stk[top++] = {p.a, nb.left};
                }
            } else {
                if (aabb_overlaps_closed(nodes_[na.right].box, nb.box)) {
                    stk[top++] = {na.right, p.b};
                }
                if (aabb_overlaps_closed(nodes_[na.left].box, nb.box)) {
                    stk[top++] = {na.left, p.b};
                }
            }
        }
    }

    void collect_self_subtrees(std::vector<SubtreePair>& out,
                               std::size_t target_tasks = 128) const {
        out.clear();
        if (nodes_.empty()) return;
        std::vector<SubtreePair> cur = {{0, 0}};
        std::vector<SubtreePair> nxt;
        while (cur.size() < target_tasks) {
            nxt.clear();
            bool split_any = false;
            for (const SubtreePair& p : cur) {
                if (p.a == p.b) {
                    const Node& nd = nodes_[p.a];
                    if (nd.left == kNone) {
                        nxt.push_back(p);
                    } else {
                        split_any = true;
                        nxt.push_back({nd.left, nd.left});
                        nxt.push_back({nd.right, nd.right});
                        if (aabb_overlaps_closed(nodes_[nd.left].box, nodes_[nd.right].box)) {
                            nxt.push_back({nd.left, nd.right});
                        }
                    }
                } else {
                    const Node& na = nodes_[p.a];
                    const Node& nb = nodes_[p.b];
                    const bool la = (na.left == kNone);
                    const bool lb = (nb.left == kNone);
                    if (la && lb) {
                        nxt.push_back(p);
                    } else if (la || (!lb && (nb.end - nb.begin) > (na.end - na.begin))) {
                        split_any = true;
                        if (aabb_overlaps_closed(na.box, nodes_[nb.left].box)) {
                            nxt.push_back({p.a, nb.left});
                        }
                        if (aabb_overlaps_closed(na.box, nodes_[nb.right].box)) {
                            nxt.push_back({p.a, nb.right});
                        }
                    } else {
                        split_any = true;
                        if (aabb_overlaps_closed(nodes_[na.left].box, nb.box)) {
                            nxt.push_back({na.left, p.b});
                        }
                        if (aabb_overlaps_closed(nodes_[na.right].box, nb.box)) {
                            nxt.push_back({na.right, p.b});
                        }
                    }
                }
            }
            cur.swap(nxt);
            if (!split_any || cur.empty()) break;
        }
        out = std::move(cur);
    }

    template <class Fn>
    void self_overlaps_subtree(std::uint32_t root_a, std::uint32_t root_b, Fn&& fn) const noexcept {
        const auto& aabbs = *aabbs_;
        SubtreePair stk[128];
        int top = 0;
        stk[top++] = {root_a, root_b};
        while (top > 0) {
            const SubtreePair p = stk[--top];
            if (p.a == p.b) {
                const Node& nd = nodes_[p.a];
                if (nd.left == kNone) {
                    for (std::uint32_t i = nd.begin; i < nd.end; ++i) {
                        const std::uint32_t ti = order_[i];
                        const octree::Aabb& ba = aabbs[ti];
                        for (std::uint32_t j = i + 1; j < nd.end; ++j) {
                            const std::uint32_t tj = order_[j];
                            if (aabb_overlaps_closed(ba, aabbs[tj])) fn(ti, tj);
                        }
                    }
                } else {
                    if (aabb_overlaps_closed(nodes_[nd.left].box, nodes_[nd.right].box)) {
                        stk[top++] = {nd.left, nd.right};
                    }
                    stk[top++] = {nd.right, nd.right};
                    stk[top++] = {nd.left, nd.left};
                }
            } else {
                const Node& na = nodes_[p.a];
                const Node& nb = nodes_[p.b];
                const bool la = (na.left == kNone);
                const bool lb = (nb.left == kNone);
                if (la && lb) {
                    for (std::uint32_t i = na.begin; i < na.end; ++i) {
                        const std::uint32_t ti = order_[i];
                        const octree::Aabb& ba = aabbs[ti];
                        if (!aabb_overlaps_closed(ba, nb.box)) continue;
                        for (std::uint32_t j = nb.begin; j < nb.end; ++j) {
                            const std::uint32_t tj = order_[j];
                            if (aabb_overlaps_closed(ba, aabbs[tj])) fn(ti, tj);
                        }
                    }
                } else if (la || (!lb && (nb.end - nb.begin) > (na.end - na.begin))) {
                    if (aabb_overlaps_closed(na.box, nodes_[nb.right].box)) {
                        stk[top++] = {p.a, nb.right};
                    }
                    if (aabb_overlaps_closed(na.box, nodes_[nb.left].box)) {
                        stk[top++] = {p.a, nb.left};
                    }
                } else {
                    if (aabb_overlaps_closed(nodes_[na.right].box, nb.box)) {
                        stk[top++] = {na.right, p.b};
                    }
                    if (aabb_overlaps_closed(nodes_[na.left].box, nb.box)) {
                        stk[top++] = {na.left, p.b};
                    }
                }
            }
        }
    }

    /// Iterative dual-tree BVH overlap traversal between `this` and `other`.
    /// Calls `fn(ti, tj)` for every overlapping triangle pair (ti in this, tj in other).
    template <class Fn>
    void dual_overlaps(const TriAabbBvh& other, Fn&& fn) const noexcept {
        if (nodes_.empty() || other.nodes_.empty()) return;
        if (!aabb_overlaps_closed(nodes_[0].box, other.nodes_[0].box)) return;
        const auto& aabbsA = *aabbs_;
        const auto& aabbsB = *other.aabbs_;
        struct Pair {
            std::uint32_t a, b;
        };
        Pair stk[128];
        int top = 0;
        stk[top++] = {0, 0};
        while (top > 0) {
            const Pair p = stk[--top];
            const Node& na = nodes_[p.a];
            const Node& nb = other.nodes_[p.b];
            const bool la = (na.left == kNone);
            const bool lb = (nb.left == kNone);
            if (la && lb) {
                for (std::uint32_t i = na.begin; i < na.end; ++i) {
                    const std::uint32_t ti = order_[i];
                    const octree::Aabb& ba = aabbsA[ti];
                    if (!aabb_overlaps_closed(ba, nb.box)) continue;
                    for (std::uint32_t j = nb.begin; j < nb.end; ++j) {
                        const std::uint32_t tj = other.order_[j];
                        if (aabb_overlaps_closed(ba, aabbsB[tj])) fn(ti, tj);
                    }
                }
            } else if (la || (!lb && (nb.end - nb.begin) > (na.end - na.begin))) {
                if (aabb_overlaps_closed(na.box, other.nodes_[nb.right].box)) {
                    stk[top++] = {p.a, nb.right};
                }
                if (aabb_overlaps_closed(na.box, other.nodes_[nb.left].box)) {
                    stk[top++] = {p.a, nb.left};
                }
            } else {
                if (aabb_overlaps_closed(nodes_[na.right].box, nb.box)) {
                    stk[top++] = {na.right, p.b};
                }
                if (aabb_overlaps_closed(nodes_[na.left].box, nb.box)) {
                    stk[top++] = {na.left, p.b};
                }
            }
        }
    }

    /// Iterative self-overlap BVH traversal: visits each unordered overlapping triangle pair
    /// (ti, tj) with ti != tj ONCE without redundant top-down root descents.
    template <class Fn>
    void self_overlaps(Fn&& fn) const noexcept {
        if (nodes_.empty()) return;
        const auto& aabbs = *aabbs_;
        struct Pair {
            std::uint32_t a, b;
        };
        Pair stk[128];
        int top = 0;
        stk[top++] = {0, 0};
        while (top > 0) {
            const Pair p = stk[--top];
            if (p.a == p.b) {
                const Node& nd = nodes_[p.a];
                if (nd.left == kNone) {
                    for (std::uint32_t i = nd.begin; i < nd.end; ++i) {
                        const std::uint32_t ti = order_[i];
                        const octree::Aabb& ba = aabbs[ti];
                        for (std::uint32_t j = i + 1; j < nd.end; ++j) {
                            const std::uint32_t tj = order_[j];
                            if (aabb_overlaps_closed(ba, aabbs[tj])) fn(ti, tj);
                        }
                    }
                } else {
                    if (aabb_overlaps_closed(nodes_[nd.left].box, nodes_[nd.right].box)) {
                        stk[top++] = {nd.left, nd.right};
                    }
                    stk[top++] = {nd.right, nd.right};
                    stk[top++] = {nd.left, nd.left};
                }
            } else {
                const Node& na = nodes_[p.a];
                const Node& nb = nodes_[p.b];
                const bool la = (na.left == kNone);
                const bool lb = (nb.left == kNone);
                if (la && lb) {
                    for (std::uint32_t i = na.begin; i < na.end; ++i) {
                        const std::uint32_t ti = order_[i];
                        const octree::Aabb& ba = aabbs[ti];
                        if (!aabb_overlaps_closed(ba, nb.box)) continue;
                        for (std::uint32_t j = nb.begin; j < nb.end; ++j) {
                            const std::uint32_t tj = order_[j];
                            if (aabb_overlaps_closed(ba, aabbs[tj])) fn(ti, tj);
                        }
                    }
                } else if (la || (!lb && (nb.end - nb.begin) > (na.end - na.begin))) {
                    if (aabb_overlaps_closed(na.box, nodes_[nb.right].box)) {
                        stk[top++] = {p.a, nb.right};
                    }
                    if (aabb_overlaps_closed(na.box, nodes_[nb.left].box)) {
                        stk[top++] = {p.a, nb.left};
                    }
                } else {
                    if (aabb_overlaps_closed(nodes_[na.right].box, nb.box)) {
                        stk[top++] = {na.right, p.b};
                    }
                    if (aabb_overlaps_closed(nodes_[na.left].box, nb.box)) {
                        stk[top++] = {na.left, p.b};
                    }
                }
            }
        }
    }
    const std::vector<Node>& nodes() const noexcept { return nodes_; }
    const std::vector<std::uint32_t>& order() const noexcept { return order_; }

    /// 閉整数 AABB `q` と重なる三角形が 1 つでも存在するか（反復・ヒープ確保 0）。
    /// 任意の整数 AABB q と重なる全三角形添字 ti をコールバック fn(ti) へ列挙する。
    template <class Fn>
    void query_overlaps(const octree::Aabb& q, Fn&& fn) const noexcept {
        if (nodes_.empty()) return;
        const auto& aabbs = *aabbs_;
        std::uint32_t stk[64];
        int top = 0;
        if (!aabb_overlaps_closed(nodes_[0].box, q)) return;
        stk[top++] = 0;
        while (top > 0) {
            const Node& nd = nodes_[stk[--top]];
            if (nd.left == kNone) {
                for (std::uint32_t i = nd.begin; i < nd.end; ++i) {
                    const std::uint32_t ti = order_[i];
                    if (aabb_overlaps_closed(aabbs[ti], q)) fn(ti);
                }
            } else {
                if (aabb_overlaps_closed(nodes_[nd.right].box, q)) stk[top++] = nd.right;
                if (aabb_overlaps_closed(nodes_[nd.left].box, q)) stk[top++] = nd.left;
            }
        }
    }

    bool any_overlap(const octree::Aabb& q) const noexcept {
        if (nodes_.empty()) return false;
        const auto& aabbs = *aabbs_;
        std::uint32_t stk[64];
        int top = 0;
        if (!aabb_overlaps_closed(nodes_[0].box, q)) return false;
        stk[top++] = 0;
        while (top > 0) {
            const Node& nd = nodes_[stk[--top]];
            if (nd.left == kNone) {
                for (std::uint32_t i = nd.begin; i < nd.end; ++i) {
                    if (aabb_overlaps_closed(aabbs[order_[i]], q)) return true;
                }
            } else {
                if (aabb_overlaps_closed(nodes_[nd.left].box, q)) stk[top++] = nd.left;
                if (aabb_overlaps_closed(nodes_[nd.right].box, q)) stk[top++] = nd.right;
            }
        }
        return false;
    }

    /// 定理 1 の開辺孤立性判定（FP64 厳密フィルタ前置で 99.99% を数命令で判定）:
    /// 辺 e=(u, v) を共有する (t1, t2) 以外の全三角形 t3 について、
    /// aabb(t3) が aabb(e) と重なるなら「ちょうど 1 端点のみ共有かつ他端点が t3 の平面外」
    /// であることを厳密確認する。
    bool edge_is_isolated(std::uint32_t u, std::uint32_t v, std::uint32_t t1, std::uint32_t t2,
                          const mesh::TriMesh& m, const std::vector<geom::PlaneD>& tplanes,
                          const std::vector<geom::detail::PlaneApprox>& papprox,
                          const std::vector<std::uint8_t>& degen) const noexcept {
        if (nodes_.empty()) return false;
        const geom::IPoint pu = m.vertices[u];
        const geom::IPoint pv = m.vertices[v];
        octree::Aabb eb;
        eb.lo[0] = std::min<std::int64_t>(pu.x, pv.x);
        eb.hi[0] = std::max<std::int64_t>(pu.x, pv.x);
        eb.lo[1] = std::min<std::int64_t>(pu.y, pv.y);
        eb.hi[1] = std::max<std::int64_t>(pu.y, pv.y);
        eb.lo[2] = std::min<std::int64_t>(pu.z, pv.z);
        eb.hi[2] = std::max<std::int64_t>(pu.z, pv.z);

        const auto& aabbs = *aabbs_;
        std::uint32_t stk[64];
        int top = 0;
        if (!aabb_overlaps_closed(nodes_[0].box, eb)) return true;
        stk[top++] = 0;
        constexpr double kSideIpEps = 64.0 * 1.1102230246251565e-16;
        while (top > 0) {
            const Node& nd = nodes_[stk[--top]];
            if (nd.left == kNone) {
                for (std::uint32_t i = nd.begin; i < nd.end; ++i) {
                    const std::uint32_t t3 = order_[i];
                    if (t3 == t1 || t3 == t2) continue;
                    if (!aabb_overlaps_closed(aabbs[t3], eb)) continue;
                    const mesh::Tri& tr = m.triangles[t3];
                    const bool hu = (tr[0] == u || tr[1] == u || tr[2] == u);
                    const bool hv = (tr[0] == v || tr[1] == v || tr[2] == v);
                    if (degen[t3] != 0) return false;
                    if (hu && hv) return false;  // 同一辺を共有する第 3 の三角形 → 非多様体
                    const geom::detail::PlaneApprox& pa = papprox[t3];
                    auto fast_side = [&](const geom::IPoint& pt) noexcept -> int {
                        const double p0 = pa.a * static_cast<double>(pt.x);
                        const double p1 = pa.b * static_cast<double>(pt.y);
                        const double p2 = pa.c * static_cast<double>(pt.z);
                        const double sum = (p0 + p1) + (p2 + pa.d);
                        const double mag =
                            (std::fabs(p0) + std::fabs(p1)) + (std::fabs(p2) + std::fabs(pa.d));
                        if (std::isfinite(mag) && std::fabs(sum) > kSideIpEps * mag) {
                            return (sum > 0.0) ? 1 : -1;
                        }
                        return geom::side(tplanes[t3], pt);
                    };
                    if (!hu && !hv) {
                        // 非接続三角形 t3 の支持平面の厳密片側に辺 e=(u,v) が収まれば e ∩ t3 = ∅
                        const int su = fast_side(pu);
                        const int sv = fast_side(pv);
                        if (su != 0 && su == sv) continue;
                        // su != sv（辺が t3 の支持平面を横断）: Plücker 符号付き体積（厳密
                        // orient3d）で 交点が閉三角形 t3 の厳密外側にあることを O(1) 判定
                        if (su != 0 && sv != 0) {
                            const geom::IPoint& a = m.vertices[tr[0]];
                            const geom::IPoint& b = m.vertices[tr[1]];
                            const geom::IPoint& c = m.vertices[tr[2]];
                            const int o0 = geom::orient3d(pu, pv, a, b);
                            const int o1 = geom::orient3d(pu, pv, b, c);
                            const int o2 = geom::orient3d(pu, pv, c, a);
                            const bool has_pos = (o0 > 0 || o1 > 0 || o2 > 0);
                            const bool has_neg = (o0 < 0 || o1 < 0 || o2 < 0);
                            if (has_pos && has_neg) continue;
                        }
                        return false;
                    }
                    const geom::IPoint& other = hu ? pv : pu;
                    if (fast_side(other) == 0) {
                        // 共平面の隣接三角形 t3 = (pivot, p, q) に対し、開線分 (pivot, other) が
                        // 頂点 pivot の 2D 扇（∠p-pivot-q）の外側にあれば t3 ∩ int(e) = ∅（厳密）
                        const std::uint32_t piv_id = hu ? u : v;
                        const geom::IPoint& piv = hu ? pu : pv;
                        geom::IPoint p{}, q{};
                        if (tr[0] == piv_id) {
                            p = m.vertices[tr[1]];
                            q = m.vertices[tr[2]];
                        } else if (tr[1] == piv_id) {
                            p = m.vertices[tr[2]];
                            q = m.vertices[tr[0]];
                        } else {
                            p = m.vertices[tr[0]];
                            q = m.vertices[tr[1]];
                        }
                        const double ax0 = std::fabs(pa.a), ax1 = std::fabs(pa.b),
                                     ax2 = std::fabs(pa.c);
                        const geom::Axis proj = (ax0 >= ax1 && ax0 >= ax2)   ? geom::Axis::X
                                                : (ax1 >= ax0 && ax1 >= ax2) ? geom::Axis::Y
                                                                             : geom::Axis::Z;
                        const int s_tri = geom::orient2d(piv, p, q, proj);
                        if (s_tri == 0) return false;
                        const int s1 = geom::orient2d(piv, p, other, proj) * s_tri;
                        const int s2 = geom::orient2d(piv, other, q, proj) * s_tri;
                        if (s1 >= 0 && s2 >= 0) return false;
                    }
                }
            } else {
                if (aabb_overlaps_closed(nodes_[nd.left].box, eb)) stk[top++] = nd.left;
                if (aabb_overlaps_closed(nodes_[nd.right].box, eb)) stk[top++] = nd.right;
            }
        }
        return true;
    }

private:
    std::uint32_t build_node(std::uint32_t begin, std::uint32_t end) {
        const std::uint32_t nid = static_cast<std::uint32_t>(nodes_.size());
        nodes_.push_back(Node{});
        const auto& aabbs = *aabbs_;
        octree::Aabb box = aabbs[order_[begin]];
        std::int64_t clo[3] = {box.lo[0] + box.hi[0], box.lo[1] + box.hi[1], box.lo[2] + box.hi[2]};
        std::int64_t chi[3] = {clo[0], clo[1], clo[2]};
        for (std::uint32_t i = begin + 1; i < end; ++i) {
            const octree::Aabb& b = aabbs[order_[i]];
            for (int ax = 0; ax < 3; ++ax) {
                if (b.lo[ax] < box.lo[ax]) box.lo[ax] = b.lo[ax];
                if (b.hi[ax] > box.hi[ax]) box.hi[ax] = b.hi[ax];
                const std::int64_t c2 = b.lo[ax] + b.hi[ax];
                if (c2 < clo[ax]) clo[ax] = c2;
                if (c2 > chi[ax]) chi[ax] = c2;
            }
        }
        nodes_[nid].box = box;
        const std::uint32_t cnt = end - begin;
        if (cnt <= kLeafSize) {
            nodes_[nid].left = kNone;
            nodes_[nid].right = kNone;
            nodes_[nid].begin = begin;
            nodes_[nid].end = end;
            return nid;
        }
        int axis = 0;
        std::int64_t best_span = chi[0] - clo[0];
        for (int ax = 1; ax < 3; ++ax) {
            const std::int64_t sp = chi[ax] - clo[ax];
            if (sp > best_span) {
                best_span = sp;
                axis = ax;
            }
        }
        const std::uint32_t mid = begin + cnt / 2;
        std::nth_element(order_.begin() + begin, order_.begin() + mid, order_.begin() + end,
                         [&](std::uint32_t a, std::uint32_t b) {
                             return (aabbs[a].lo[axis] + aabbs[a].hi[axis]) <
                                    (aabbs[b].lo[axis] + aabbs[b].hi[axis]);
                         });
        const std::uint32_t l = build_node(begin, mid);
        const std::uint32_t r = build_node(mid, end);
        nodes_[nid].left = l;
        nodes_[nid].right = r;
        return nid;
    }

    const std::vector<octree::Aabb>* aabbs_ = nullptr;
    std::vector<Node> nodes_;
    std::vector<std::uint32_t> order_;
};

/// Step 1 位相巻き数伝播の結果（各 `(ri, i2)` の確定巻き数と未解決領域一覧）。
struct PatchPropResult {
    bool active = false;
    std::vector<std::uint8_t> known;            ///< size = n_reg * n_src (1: 確定済み)
    std::vector<std::int32_t> wf;               ///< size = n_reg * n_src
    std::vector<std::int32_t> wb;               ///< size = n_reg * n_src
    std::vector<std::uint32_t> unresolved_ris;  ///< 1 つ以上の source が未解決の領域添字
    std::size_t rep_raycasts = 0;               ///< 代表点で実際に撃ったレイキャスト数
};

/// 定理 1（自己シェル）＋定理 2（AABB 非交差パッチ）を実行し、
/// 大半の `(ri, i2)` の厳密巻き数を事前に確定させる。
template <class EvalRepFn>
inline PatchPropResult build_patch_propagation(
    const std::vector<mesh::TriMesh>& sources, const std::vector<std::uint8_t>& nsi,
    const std::vector<std::uint8_t>& tag_exact,
    const std::vector<std::vector<octree::Aabb>>& src_aabb,
    const std::vector<std::vector<geom::PlaneD>>& ray_planes, const PlaneTable& table,
    const std::vector<Fragment>& frags, const std::vector<std::uint32_t>& frag_src,
    const std::vector<std::uint32_t>& frag_tag,
    const std::vector<std::vector<std::int32_t>>& frag_forced,
    const std::vector<std::vector<char>>& frag_forced_known,
    const std::vector<std::size_t>& region_pick, par::ThreadPool& pool, unsigned nthreads,
    EvalRepFn&& eval_rep) {
    PatchPropResult res;
    const std::size_t n_src = sources.size();
    const std::size_t n_reg = region_pick.size();
    if (n_src == 0 || n_reg < 64) return res;

    using Clk = std::chrono::steady_clock;
    const auto t0 = Clk::now();
    auto lap = [&](Clk::time_point& tp) {
        const auto n = Clk::now();
        const double ms = std::chrono::duration<double, std::milli>(n - tp).count();
        tp = n;
        return ms;
    };
    auto tp = t0;

    res.active = true;
    res.known.assign(n_reg * n_src, 0);
    res.wf.assign(n_reg * n_src, 0);
    res.wb.assign(n_reg * n_src, 0);

    // 0. 既存の early-out forced 値をコピー + 由来 source ごとの領域一覧を構築
    std::vector<std::vector<std::uint32_t>> regs_by_src(n_src);
    for (std::size_t s = 0; s < n_src; ++s) regs_by_src[s].reserve(n_reg / n_src + 64);
    for (std::uint32_t ri = 0; ri < static_cast<std::uint32_t>(n_reg); ++ri) {
        const std::size_t pick = region_pick[ri];
        const std::uint32_t fs = frag_src[pick];
        if (fs < n_src) regs_by_src[fs].push_back(ri);
        const std::size_t base = static_cast<std::size_t>(ri) * n_src;
        for (std::size_t i2 = 0; i2 < n_src; ++i2) {
            if (frag_forced_known[pick][i2] != 0) {
                res.known[base + i2] = 1;
                res.wf[base + i2] = frag_forced[pick][i2];
                res.wb[base + i2] = frag_forced[pick][i2];
            }
        }
    }
    const double ms_init = lap(tp);

    bool any_exact = false;
    for (std::size_t s = 0; s < n_src; ++s) {
        if (!regs_by_src[s].empty() && s < tag_exact.size() && tag_exact[s] != 0) {
            any_exact = true;
            break;
        }
    }
    if (!any_exact) {
        res.unresolved_ris.reserve(n_reg);
        for (std::uint32_t ri = 0; ri < static_cast<std::uint32_t>(n_reg); ++ri) {
            const std::size_t base = static_cast<std::size_t>(ri) * n_src;
            for (std::size_t i2 = 0; i2 < n_src; ++i2) {
                if (res.known[base + i2] == 0) {
                    res.unresolved_ris.push_back(ri);
                    break;
                }
            }
        }
        return res;
    }

    // 1. 各 source の厳密整数 AABB BVH を並列構築
    std::vector<TriAabbBvh> bvhs(n_src);
    if (nthreads > 1 && n_src >= 2) {
        pool.run(n_src, [&](std::size_t s, unsigned) { bvhs[s].build(src_aabb[s]); }, 1);
    } else {
        for (std::size_t s = 0; s < n_src; ++s) bvhs[s].build(src_aabb[s]);
    }
    const double ms_bvh = lap(tp);

    // 2. 定理 1: 自己ソース (i2 == s) の孤立多様体シェル伝播（nsi[s] != 0 のとき厳密成立）
    for (std::size_t s = 0; s < n_src; ++s) {
        const auto& rlist = regs_by_src[s];
        if (rlist.empty() || s >= tag_exact.size() || tag_exact[s] == 0 || s >= nsi.size() ||
            nsi[s] == 0)
            continue;
        const mesh::TriMesh& m = sources[s];
        const std::size_t nt = m.triangles.size();
        const std::size_t nv = m.vertices.size();
        if (nt < 4 || nv == 0) continue;

        // 平面近似と退化フラグを並列事前計算
        std::vector<geom::detail::PlaneApprox> papprox(nt);
        std::vector<std::uint8_t> degen(nt, 0);
        const auto prep_pl = [&](std::size_t ti, unsigned) {
            const geom::PlaneD& pl = ray_planes[s][ti];
            degen[ti] = geom::is_degenerate(pl) ? 1u : 0u;
            papprox[ti] = geom::detail::make_plane_approx(pl);
        };
        if (nthreads > 1 && nt >= 2048) {
            pool.run(nt, prep_pl);
        } else {
            for (std::size_t ti = 0; ti < nt; ++ti) prep_pl(ti, 0u);
        }

        // O(T) カウンティングバケット（min 頂点 u ごとに無向辺を集約、大域 std::sort 不要）
        struct HalfRec {
            std::uint32_t v;
            std::uint32_t tri;
            std::uint8_t dir;
        };
        std::vector<std::uint32_t> u_cnt(nv, 0);
        for (std::uint32_t ti = 0; ti < static_cast<std::uint32_t>(nt); ++ti) {
            if (degen[ti] != 0) continue;
            const mesh::Tri& tr = m.triangles[ti];
            for (int e = 0; e < 3; ++e) {
                const std::uint32_t a = tr[e], b = tr[(e + 1) % 3];
                if (a == b) continue;
                ++u_cnt[(a < b) ? a : b];
            }
        }
        std::vector<std::uint32_t> u_off(nv + 1, 0);
        for (std::size_t u = 0; u < nv; ++u) u_off[u + 1] = u_off[u] + u_cnt[u];
        std::vector<HalfRec> hrecs(u_off[nv]);
        std::vector<std::uint32_t> u_pos(u_off.begin(),
                                         u_off.begin() + static_cast<std::ptrdiff_t>(nv));
        for (std::uint32_t ti = 0; ti < static_cast<std::uint32_t>(nt); ++ti) {
            if (degen[ti] != 0) continue;
            const mesh::Tri& tr = m.triangles[ti];
            for (int e = 0; e < 3; ++e) {
                const std::uint32_t a = tr[e], b = tr[(e + 1) % 3];
                if (a == b) continue;
                if (a < b) {
                    hrecs[u_pos[a]++] = HalfRec{b, ti, 0};
                } else {
                    hrecs[u_pos[b]++] = HalfRec{a, ti, 1};
                }
            }
        }

        struct CandBridge {
            std::uint32_t u, v, t1, t2;
        };
        std::vector<CandBridge> cands;
        cands.reserve(nt * 3 / 2);
        for (std::uint32_t u = 0; u < static_cast<std::uint32_t>(nv); ++u) {
            const std::uint32_t b = u_off[u], e = u_off[u + 1];
            if (e - b < 2) continue;
            // 各頂点 u の次数は通常 6〜12 程度 → 極小挿入ソートで十分高速
            for (std::uint32_t i = b + 1; i < e; ++i) {
                const HalfRec key = hrecs[i];
                std::uint32_t j = i;
                while (j > b && hrecs[j - 1].v > key.v) {
                    hrecs[j] = hrecs[j - 1];
                    --j;
                }
                hrecs[j] = key;
            }
            for (std::uint32_t i = b; i < e;) {
                std::uint32_t j = i + 1;
                while (j < e && hrecs[j].v == hrecs[i].v) ++j;
                if (j - i == 2 && hrecs[i].dir != hrecs[i + 1].dir &&
                    hrecs[i].tri != hrecs[i + 1].tri) {
                    cands.push_back(CandBridge{u, hrecs[i].v, hrecs[i].tri, hrecs[i + 1].tri});
                }
                i = j;
            }
        }

        // 全域森フィルタ:
        // まず極大全域森の辺のみ並列検証し、失敗した辺があった場合のみ残余辺を追加検証
        PatchDsu span_dsu(nt);
        std::vector<std::uint32_t> primary_idx, backup_idx;
        primary_idx.reserve(nt);
        backup_idx.reserve(cands.size());
        for (std::uint32_t ci = 0; ci < static_cast<std::uint32_t>(cands.size()); ++ci) {
            if (span_dsu.find(cands[ci].t1) != span_dsu.find(cands[ci].t2)) {
                span_dsu.unite(cands[ci].t1, cands[ci].t2);
                primary_idx.push_back(ci);
            } else {
                backup_idx.push_back(ci);
            }
        }
        std::vector<std::uint8_t> ok_primary(primary_idx.size(), 0);
        const auto test_primary = [&](std::size_t k, unsigned) {
            const CandBridge& cb = cands[primary_idx[k]];
            if (bvhs[s].edge_is_isolated(cb.u, cb.v, cb.t1, cb.t2, m, ray_planes[s], papprox,
                                         degen)) {
                ok_primary[k] = 1;
            }
        };
        if (nthreads > 1 && primary_idx.size() >= 1024) {
            pool.run(primary_idx.size(), test_primary);
        } else {
            for (std::size_t k = 0; k < primary_idx.size(); ++k) test_primary(k, 0u);
        }

        PatchDsu dsu(nt);
        bool any_failed = false;
        for (std::size_t k = 0; k < primary_idx.size(); ++k) {
            if (ok_primary[k] != 0) {
                const CandBridge& cb = cands[primary_idx[k]];
                dsu.unite(cb.t1, cb.t2);
            } else {
                any_failed = true;
            }
        }
        if (any_failed && !backup_idx.empty()) {
            std::vector<std::uint32_t> need_backup;
            for (std::uint32_t ci : backup_idx) {
                if (dsu.find(cands[ci].t1) != dsu.find(cands[ci].t2)) need_backup.push_back(ci);
            }
            if (!need_backup.empty()) {
                std::vector<std::uint8_t> ok_b(need_backup.size(), 0);
                const auto test_b = [&](std::size_t k, unsigned) {
                    const CandBridge& cb = cands[need_backup[k]];
                    if (bvhs[s].edge_is_isolated(cb.u, cb.v, cb.t1, cb.t2, m, ray_planes[s],
                                                 papprox, degen)) {
                        ok_b[k] = 1;
                    }
                };
                if (nthreads > 1 && need_backup.size() >= 1024) {
                    pool.run(need_backup.size(), test_b);
                } else {
                    for (std::size_t k = 0; k < need_backup.size(); ++k) test_b(k, 0u);
                }
                for (std::size_t k = 0; k < need_backup.size(); ++k) {
                    if (ok_b[k] != 0) {
                        const CandBridge& cb = cands[need_backup[k]];
                        dsu.unite(cb.t1, cb.t2);
                    }
                }
            }
        }

        constexpr std::uint32_t kNoRep = 0xFFFFFFFFu;
        std::vector<std::uint32_t> comp_rep(nt, kNoRep);
        std::vector<std::uint32_t> comp_cnt(nt, 0);
        std::vector<std::uint32_t> active_comps;
        for (std::uint32_t ri : rlist) {
            if (res.known[static_cast<std::size_t>(ri) * n_src + s] != 0) continue;
            const std::uint32_t ti = frag_tag[region_pick[ri]];
            if (ti >= nt || degen[ti] != 0) continue;
            const std::uint32_t root = dsu.find(ti);
            if (comp_rep[root] == kNoRep) {
                comp_rep[root] = ri;
                active_comps.push_back(root);
            }
            ++comp_cnt[root];
        }

        std::vector<std::uint8_t> comp_done(nt, 0);
        std::vector<std::int32_t> comp_wout(nt, 0), comp_win(nt, 0);
        for (std::uint32_t root : active_comps) {
            if (comp_cnt[root] < 2) continue;
            const std::uint32_t rep_ri = comp_rep[root];
            const std::size_t rep_pick = region_pick[rep_ri];
            const std::uint32_t rep_ti = frag_tag[rep_pick];
            std::int32_t rwf = 0, rwb = 0;
            eval_rep(rep_ri, s, &rwf, &rwb);
            ++res.rep_raycasts;
            const bool fl =
                ref_vs_orig_flipped(table.at(frags[rep_pick].support), ray_planes[s][rep_ti]);
            comp_wout[root] = fl ? rwb : rwf;
            comp_win[root] = fl ? rwf : rwb;
            comp_done[root] = 1;
        }

        for (std::uint32_t ri : rlist) {
            const std::size_t slot = static_cast<std::size_t>(ri) * n_src + s;
            if (res.known[slot] != 0) continue;
            const std::size_t pick = region_pick[ri];
            const std::uint32_t ti = frag_tag[pick];
            if (ti >= nt) continue;
            const std::uint32_t root = dsu.find(ti);
            if (comp_done[root] == 0) continue;
            const bool fl = ref_vs_orig_flipped(table.at(frags[pick].support), ray_planes[s][ti]);
            res.wf[slot] = fl ? comp_win[root] : comp_wout[root];
            res.wb[slot] = fl ? comp_wout[root] : comp_win[root];
            res.known[slot] = 1;
        }
    }
    const double ms_thm1 = lap(tp);

    // 3. 定理 2: 異ソース (i2 != s) の AABB 非交差パッチ伝播（自己交差・一般 PWN・連鎖でも厳密）
    for (std::size_t s = 0; s < n_src; ++s) {
        const auto& rlist = regs_by_src[s];
        if (rlist.empty() || s >= tag_exact.size() || tag_exact[s] == 0) continue;
        const mesh::TriMesh& m = sources[s];
        const std::size_t nt = m.triangles.size();
        const std::size_t nv = m.vertices.size();
        if (nt == 0) continue;

        for (std::size_t i2 = 0; i2 < n_src; ++i2) {
            if (i2 == s) continue;
            std::vector<std::uint8_t> disj(nt, 0);
            const auto check_disj = [&](std::size_t ti, unsigned) {
                if (!bvhs[i2].any_overlap(src_aabb[s][ti])) disj[ti] = 1;
            };
            if (nthreads > 1 && nt >= 1024) {
                pool.run(nt, check_disj);
            } else {
                for (std::size_t ti = 0; ti < nt; ++ti) check_disj(ti, 0u);
            }

            constexpr std::uint32_t kNoTri = 0xFFFFFFFFu;
            std::vector<std::uint32_t> v_first(nv, kNoTri);
            PatchDsu dsu(nt);
            for (std::uint32_t ti = 0; ti < static_cast<std::uint32_t>(nt); ++ti) {
                if (disj[ti] == 0) continue;
                const mesh::Tri& tr = m.triangles[ti];
                for (int k = 0; k < 3; ++k) {
                    const std::uint32_t v = tr[k];
                    if (v >= nv) continue;
                    if (v_first[v] == kNoTri) {
                        v_first[v] = ti;
                    } else {
                        dsu.unite(v_first[v], ti);
                    }
                }
            }

            constexpr std::uint32_t kNoRep = 0xFFFFFFFFu;
            std::vector<std::uint8_t> comp_has_val(nt, 0);
            std::vector<std::int32_t> comp_val(nt, 0);
            std::vector<std::uint32_t> comp_rep(nt, kNoRep);
            std::vector<std::uint32_t> comp_need_cnt(nt, 0);
            std::vector<std::uint32_t> active_comps;

            for (std::uint32_t ri : rlist) {
                const std::size_t pick = region_pick[ri];
                const std::uint32_t ti = frag_tag[pick];
                if (ti >= nt || disj[ti] == 0) continue;
                const std::uint32_t root = dsu.find(ti);
                const std::size_t slot = static_cast<std::size_t>(ri) * n_src + i2;
                if (res.known[slot] != 0) {
                    if (comp_has_val[root] == 0) {
                        comp_has_val[root] = 1;
                        comp_val[root] = res.wf[slot];
                    }
                } else {
                    if (comp_rep[root] == kNoRep) {
                        comp_rep[root] = ri;
                        active_comps.push_back(root);
                    }
                    ++comp_need_cnt[root];
                }
            }

            for (std::uint32_t root : active_comps) {
                if (comp_has_val[root] != 0) continue;
                if (comp_need_cnt[root] < 2) continue;
                const std::uint32_t rep_ri = comp_rep[root];
                std::int32_t rwf = 0, rwb = 0;
                eval_rep(rep_ri, i2, &rwf, &rwb);
                ++res.rep_raycasts;
                comp_has_val[root] = 1;
                comp_val[root] = rwf;
            }

            for (std::uint32_t ri : rlist) {
                const std::size_t slot = static_cast<std::size_t>(ri) * n_src + i2;
                if (res.known[slot] != 0) continue;
                const std::uint32_t ti = frag_tag[region_pick[ri]];
                if (ti >= nt || disj[ti] == 0) continue;
                const std::uint32_t root = dsu.find(ti);
                if (comp_has_val[root] == 0) continue;
                res.wf[slot] = comp_val[root];
                res.wb[slot] = comp_val[root];
                res.known[slot] = 1;
            }
        }
    }
    const double ms_thm2 = lap(tp);

    // 4. 依然として 1 つ以上の source が未解決な領域のみを列挙
    res.unresolved_ris.reserve(n_reg / 8 + 16);
    for (std::uint32_t ri = 0; ri < static_cast<std::uint32_t>(n_reg); ++ri) {
        const std::size_t base = static_cast<std::size_t>(ri) * n_src;
        bool any_unk = false;
        for (std::size_t i2 = 0; i2 < n_src; ++i2) {
            if (res.known[base + i2] == 0) {
                any_unk = true;
                break;
            }
        }
        if (any_unk) res.unresolved_ris.push_back(ri);
    }
    const double ms_fin = lap(tp);
    if (const char* e = std::getenv("KRISITE_GPU_PROFILE"); e && e[0] == '1') {
        std::fprintf(stderr,
                     "  [patch_prop] reg=%zu->%zu reps=%zu | init=%.1f bvh=%.1f thm1=%.1f "
                     "thm2=%.1f fin=%.1f (tot=%.1fms)\n",
                     n_reg, res.unresolved_ris.size(), res.rep_raycasts, ms_init, ms_bvh, ms_thm1,
                     ms_thm2, ms_fin, ms_init + ms_bvh + ms_thm1 + ms_thm2 + ms_fin);
    }
    return res;
}

}  // namespace krisite::csg::detail
