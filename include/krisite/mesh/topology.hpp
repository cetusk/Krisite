// Krisite — 位相検査
//
// SPEC-phase1.md §10.1
//
//   - すべての辺がちょうど 2 枚の面に接する（watertight かつ辺多様体）
//   - すべての頂点まわりの面が単一の扇をなす（頂点多様体）
//   - 向きが大域的に整合する
//   - χ = V - E + F = 2(C - g_total)
//   - 出力が空のとき χ は未定義。V = E = F = 0 を代わりに検査する
//
// **この検査器は出力より先に用意します。** 検査器が無いと CP1 の合否を判定できません。
//
// 幾何は一切見ません。**純粋に組合せ的**な検査なので、頂点座標の表現（IPoint か
// 構成点か）に依存しません。§10.2.1 の深度不変性がこの上に載ります。
#ifndef KRISITE_MESH_TOPOLOGY_HPP
#define KRISITE_MESH_TOPOLOGY_HPP

#include <algorithm>
#include <cstdint>
#include <map>
#include <set>
#include <utility>
#include <vector>

#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::mesh {

/// 位相検査の結果。
struct TopologyReport {
    bool empty = false;  ///< V = E = F = 0

    std::size_t v = 0;  ///< 参照されている頂点数
    std::size_t e = 0;  ///< 無向辺数
    std::size_t f = 0;  ///< 面数

    bool edge_manifold = false;    ///< すべての無向辺がちょうど 2 面に接する
    bool vertex_manifold = false;  ///< すべての頂点まわりが単一の扇
    /// **向きの整合。判定は「各辺で $\#(u,v) = \#(v,u)$」**（SPEC-phase1 §9.3.0.1）。
    ///
    /// 「共有辺を一方が $(u,v)$、他方が $(v,u)$ で辿る」という形は**次数 2 を前提**に
    /// しており、辺に 4 枚の面が接する接触辺では向きが正しくても必ず false になります。
    /// 一般形なら多様体辺で $1=1$、次数 4 の接触辺で $2=2$ となり、
    /// **向きが本当に狂っていれば $\#(u,v)=2,\ \#(v,u)=0$ のように必ず崩れる**ので
    /// 検出力は落ちません。除外を 1 つ減らせます。
    bool oriented = false;
    bool no_degenerate = false;  ///< 同一頂点を 2 度使う三角形が無い

    std::size_t components = 0;  ///< 連結成分（シェル）数 C
    long long chi = 0;           ///< V - E + F
    long long genus_total = 0;   ///< C - χ/2
    bool chi_even = false;       ///< χ が偶数（そうでなければ g が半整数になり異常）

    /// **非多様体辺の次数**（SPEC-phase1 §10.1 の恒久的診断）。
    ///
    /// $\chi$ は「面が余分」なのか「面が欠けている」のかを区別しません。次数は区別します。
    ///
    ///   次数 1 … その辺の片側に面が無い → **面が欠けている**
    ///   次数 3 以上 … 同じ辺に面が集まりすぎ → **面が余分**、または非多様体な接触
    ///
    /// 落ちたときはこの 2 つを必ず記録してください。デバッグの初手が変わります。
    std::size_t edges_deficient = 0;  ///< 1 面にしか接しない辺の数
    std::size_t edges_excess = 0;     ///< 3 面以上に接する辺の数
    std::size_t max_edge_degree = 0;  ///< 辺の次数の最大
    /// **次数が奇数の辺の数**（SPEC-phase1 §9.3.1）。
    ///
    /// 奇数次数はその辺で曲面に境界があることを意味し、**面の過不足の直接的な証拠**です。
    /// 次数 1 はこれに含まれ、さらに次数 3・5 という「接触では説明できない異常」も
    /// 同時に弾けます。**接触の種類を知らなくても判定できる**のが要点です。
    std::size_t edges_odd_degree = 0;

    /// **落ちている頂点のリンク構造**（SPEC-phase1 §9.3.2）。
    ///
    /// 頂点 $v$ に接する三角形 $(v,a,b)$ はリンク上の有向辺 $a \to b$ を与えます。
    /// 辺多様体な閉曲面ならリンクは閉路の直和になり、その本数が**扇の数** $k_v$ です。
    ///
    ///   $k_v = 1$ … 多様体
    ///   $k_v \ge 2$ … 錐が $k_v$ 個出会っている
    ///
    /// **$k_v$ 分裂すると $\chi$ は $k_v - 1$ 増えます**（頂点が $k_v - 1$ 個増え、
    /// 辺と面は変わらない）。`chi_after_split` はその予測値です。
    ///
    /// **扇の数だけでは「ピンチ点」と「円環」を区別できません。** どちらも曲面上では
    /// 閉路 2 本に見えます。区別の手がかりは連結性で、扇が別々の連結成分に属するなら
    /// 錐は分離しており、分裂で多様体化できます。同一成分なら円環の疑いがあり、
    /// **その場合は頂点を複製しても円板になりません**（§9.3.2）。
    std::size_t nonmanifold_vertices = 0;  ///< リンクが単一閉路でない頂点の数
    /// 非多様体な頂点のうち、**接触で説明できない**ものの数（SPEC-phase1 §9.3.1）。
    ///
    /// 説明がつくのは次の 2 つのいずれかです。
    ///
    ///   - **次数 3 以上の辺に接している** … 2 つの立体が辺で接すると、その辺の上の
    ///     頂点でも 4 枚の面が出会うので、リンクが単純閉路の直和になりません
    ///   - **リンクが $k \ge 2$ 個の扇（単純閉路の直和）である** … 頂点接触。
    ///     $k$ 分裂で多様体化できます
    ///
    /// ここが 0 でないなら、接触では説明できない非多様体性が別にあります。
    std::size_t nonmanifold_vertices_unexplained = 0;
    std::size_t max_vertex_fans = 0;  ///< 頂点まわりの扇の最大数
    long long extra_fans = 0;         ///< Σ(k_v − 1)。分裂で増える χ
    long long chi_after_split = 0;    ///< χ + extra_fans（分裂後の予測 χ）
    /// 扇が**同一の連結成分**に属する頂点の数。**円環の疑いはここに出ます。**
    std::size_t vertices_fans_in_one_component = 0;

    /// SPEC §10.1 のすべてを満たすか。空メッシュは V=E=F=0 だけを見る。
    bool ok() const noexcept {
        if (empty) return v == 0 && e == 0 && f == 0;
        return edge_manifold && vertex_manifold && oriented && no_degenerate && chi_even;
    }
};

namespace detail {

inline std::pair<VertexId, VertexId> undirected(VertexId a, VertexId b) noexcept {
    return (a < b) ? std::pair<VertexId, VertexId>{a, b} : std::pair<VertexId, VertexId>{b, a};
}

/// 素集合（面の連結成分を数える）。
class DisjointSet {
public:
    explicit DisjointSet(std::size_t n) : parent_(n) {
        for (std::size_t i = 0; i < n; ++i) parent_[i] = i;
    }
    std::size_t find(std::size_t x) {
        while (parent_[x] != x) {
            parent_[x] = parent_[parent_[x]];
            x = parent_[x];
        }
        return x;
    }
    void unite(std::size_t a, std::size_t b) {
        a = find(a);
        b = find(b);
        if (a != b) parent_[a] = b;
    }

private:
    std::vector<std::size_t> parent_;
};

}  // namespace detail

/// 三角形リストの位相を検査する。頂点座標は見ない。
inline TopologyReport check_topology(const std::vector<Tri>& tris) {
    TopologyReport r;
    r.f = tris.size();
    if (tris.empty()) {
        r.empty = true;
        return r;
    }

    // ---- 退化三角形 ----
    r.no_degenerate = true;
    for (const Tri& t : tris) {
        if (t[0] == t[1] || t[1] == t[2] || t[0] == t[2]) r.no_degenerate = false;
    }

    // ---- 辺の集計（フラット配列ソート・赤黒木ゼロ）----
    const std::size_t nf = tris.size();
    std::vector<VertexId> used_verts;
    used_verts.reserve(nf * 3u);
    struct RawEdge {
        std::uint64_t ukey;
        std::uint32_t face;
        bool fwd;
    };
    std::vector<RawEdge> raw_edges;
    raw_edges.reserve(nf * 3u);

    for (std::size_t fi = 0; fi < nf; ++fi) {
        const Tri& t = tris[fi];
        used_verts.push_back(t[0]);
        used_verts.push_back(t[1]);
        used_verts.push_back(t[2]);
        for (int k = 0; k < 3; ++k) {
            const VertexId a = t[k], b = t[(k + 1) % 3];
            const bool fwd = (a < b);
            const VertexId lo = fwd ? a : b;
            const VertexId hi = fwd ? b : a;
            raw_edges.push_back(
                {(static_cast<std::uint64_t>(lo) << 32u) | static_cast<std::uint64_t>(hi),
                 static_cast<std::uint32_t>(fi), fwd});
        }
    }
    std::sort(used_verts.begin(), used_verts.end());
    used_verts.erase(std::unique(used_verts.begin(), used_verts.end()), used_verts.end());
    const std::size_t nv = used_verts.size();
    r.v = nv;

    // 頂点 ID -> 0..nv-1 への高速変換（密 ID なら O(1)、疎 ID なら O(log V)）
    const bool dense_v = (!used_verts.empty() && used_verts.back() <= nv * 4u + 64u);
    std::vector<std::uint32_t> dense_map;
    if (dense_v) {
        dense_map.assign(static_cast<std::size_t>(used_verts.back()) + 1u,
                         std::numeric_limits<std::uint32_t>::max());
        for (std::size_t i = 0; i < nv; ++i)
            dense_map[used_verts[i]] = static_cast<std::uint32_t>(i);
    }
    auto vid_to_dense = [&](VertexId v) noexcept -> std::uint32_t {
        if (dense_v) return dense_map[v];
        const auto it = std::lower_bound(used_verts.begin(), used_verts.end(), v);
        return static_cast<std::uint32_t>(it - used_verts.begin());
    };

    std::sort(raw_edges.begin(), raw_edges.end(),
              [](const RawEdge& a, const RawEdge& b) { return a.ukey < b.ukey; });

    r.edge_manifold = true;
    r.oriented = true;
    detail::DisjointSet ds(nf);
    std::vector<std::uint8_t> on_excess_edge(nv, 0);
    std::size_t unique_edges = 0;

    for (std::size_t i = 0; i < raw_edges.size();) {
        const std::uint64_t key = raw_edges[i].ukey;
        std::size_t j = i + 1u;
        int fwd = raw_edges[i].fwd ? 1 : 0;
        int bwd = raw_edges[i].fwd ? 0 : 1;
        while (j < raw_edges.size() && raw_edges[j].ukey == key) {
            if (raw_edges[j].fwd)
                ++fwd;
            else
                ++bwd;
            ++j;
        }
        ++unique_edges;
        const int cnt = static_cast<int>(j - i);
        if (cnt != 2) r.edge_manifold = false;
        if (cnt == 1) ++r.edges_deficient;
        if (cnt >= 3) {
            ++r.edges_excess;
            on_excess_edge[vid_to_dense(static_cast<VertexId>(key >> 32u))] = 1;
            on_excess_edge[vid_to_dense(static_cast<VertexId>(key & 0xFFFFFFFFu))] = 1;
        }
        if (cnt % 2 != 0) ++r.edges_odd_degree;
        r.max_edge_degree = std::max(r.max_edge_degree, static_cast<std::size_t>(cnt));
        if (fwd != bwd) r.oriented = false;
        if (cnt == 2) ds.unite(raw_edges[i].face, raw_edges[i + 1u].face);
        i = j;
    }
    r.e = unique_edges;

    // ---- 連結成分 ----
    std::vector<std::uint32_t> roots(nf);
    for (std::size_t i = 0; i < nf; ++i) roots[i] = static_cast<std::uint32_t>(ds.find(i));
    std::sort(roots.begin(), roots.end());
    roots.erase(std::unique(roots.begin(), roots.end()), roots.end());
    r.components = roots.size();

    // ---- 頂点多様体（フラット CSR リンク走査・赤黒木ゼロ）----
    {
        struct Arc {
            VertexId from;
            VertexId to;
            std::uint32_t tri;
        };
        std::vector<std::uint32_t> deg(nv, 0);
        for (std::size_t ti = 0; ti < nf; ++ti) {
            const Tri& t = tris[ti];
            ++deg[vid_to_dense(t[0])];
            ++deg[vid_to_dense(t[1])];
            ++deg[vid_to_dense(t[2])];
        }
        std::vector<std::uint32_t> head(nv + 1u, 0);
        for (std::size_t i = 0; i < nv; ++i) head[i + 1u] = head[i] + deg[i];
        std::vector<std::uint32_t> cur_pos = head;
        std::vector<Arc> arcs_flat(nf * 3u);
        for (std::size_t ti = 0; ti < nf; ++ti) {
            const Tri& t = tris[ti];
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t dv = vid_to_dense(t[k]);
                arcs_flat[cur_pos[dv]++] =
                    Arc{t[(k + 1) % 3], t[(k + 2) % 3], static_cast<std::uint32_t>(ti)};
            }
        }

        r.vertex_manifold = true;
        std::vector<std::uint8_t> vis;
        std::vector<std::size_t> fan_comps;
        std::vector<VertexId> sorted_to;

        for (std::size_t dv = 0; dv < nv; ++dv) {
            const std::uint32_t beg = head[dv];
            const std::uint32_t end = head[dv + 1u];
            const std::size_t m = static_cast<std::size_t>(end - beg);
            if (m == 0) continue;

            // Sort local arcs by `from` so lookup & out-degree check are O(m log m) with zero heap
            // maps!
            auto ab = arcs_flat.begin() + static_cast<std::ptrdiff_t>(beg);
            auto ae = arcs_flat.begin() + static_cast<std::ptrdiff_t>(end);
            std::sort(ab, ae, [](const Arc& x, const Arc& y) { return x.from < y.from; });

            bool ok = true;
            sorted_to.resize(m);
            for (std::size_t i = 0; i < m; ++i) {
                if (i > 0 && ab[static_cast<std::ptrdiff_t>(i)].from ==
                                 ab[static_cast<std::ptrdiff_t>(i - 1u)].from) {
                    ok = false;  // 出次数 > 1
                    break;
                }
                sorted_to[i] = ab[static_cast<std::ptrdiff_t>(i)].to;
            }
            if (!ok) {
                r.vertex_manifold = false;
                ++r.nonmanifold_vertices;
                if (!on_excess_edge[dv]) ++r.nonmanifold_vertices_unexplained;
                continue;
            }
            // In-degree == 1 iff sorted_to matches sorted_from identically!
            std::sort(sorted_to.begin(), sorted_to.end());
            for (std::size_t i = 0; i < m; ++i) {
                if (sorted_to[i] != ab[static_cast<std::ptrdiff_t>(i)].from) {
                    ok = false;
                    break;
                }
            }
            if (!ok) {
                r.vertex_manifold = false;
                ++r.nonmanifold_vertices;
                if (!on_excess_edge[dv]) ++r.nonmanifold_vertices_unexplained;
                continue;
            }

            // Count disjoint cycles (fans) via binary search in local sorted `ab..ae` (typically m
            // ~= 6)
            vis.assign(m, 0);
            fan_comps.clear();
            std::size_t fans = 0;
            std::size_t vis_cnt = 0;
            for (std::size_t i = 0; i < m; ++i) {
                if (vis[i]) continue;
                ++fans;
                std::size_t idx = i;
                std::size_t steps = 0;
                do {
                    vis[idx] = 1;
                    ++vis_cnt;
                    fan_comps.push_back(ds.find(ab[static_cast<std::ptrdiff_t>(idx)].tri));
                    const VertexId nxt_v = ab[static_cast<std::ptrdiff_t>(idx)].to;
                    auto it = std::lower_bound(
                        ab, ae, nxt_v, [](const Arc& a, VertexId val) { return a.from < val; });
                    if (it == ae || it->from != nxt_v) {
                        ok = false;
                        break;
                    }
                    idx = static_cast<std::size_t>(it - ab);
                    ++steps;
                } while (idx != i && steps <= m);
                if (!ok || idx != i) break;
            }
            if (!ok || vis_cnt != m) {
                r.vertex_manifold = false;
                ++r.nonmanifold_vertices;
                if (!on_excess_edge[dv]) ++r.nonmanifold_vertices_unexplained;
                continue;
            }
            r.max_vertex_fans = std::max(r.max_vertex_fans, fans);
            if (fans != 1) {
                r.vertex_manifold = false;
                ++r.nonmanifold_vertices;
                r.extra_fans += static_cast<long long>(fans) - 1;
                std::sort(fan_comps.begin(), fan_comps.end());
                fan_comps.erase(std::unique(fan_comps.begin(), fan_comps.end()), fan_comps.end());
                if (fan_comps.size() == 1) ++r.vertices_fans_in_one_component;
            }
        }
    }

    // ---- オイラー標数と種数 ----
    r.chi = static_cast<long long>(r.v) - static_cast<long long>(r.e) + static_cast<long long>(r.f);
    r.chi_even = (r.chi % 2 == 0);
    // χ = 2(C - g_total) → g_total = C - χ/2
    r.genus_total = static_cast<long long>(r.components) - r.chi / 2;
    // 分裂後の予測 χ（§9.3.2）。k 分裂で頂点が k-1 個増え、辺と面は変わらない
    r.chi_after_split = r.chi + r.extra_fans;
    return r;
}

/// **入力が PWN か**（`SPEC-phase3.md` §4.0）。向き付き 2 次鎖として $\partial S = 0$。
///
/// 各無向辺について、接する面が入れる向き付き係数の和が 0 であることを見ます。
/// **PWN の必要十分条件で、しかも安い**（$O(F)$、整数の数え上げのみ）。
///
/// | 入力 | $\partial S$ | |
/// |---|---|---|
/// | 閉多様体 | 0 | 受け入れ |
/// | **自己交差した閉曲面** | **0** | **受け入れ**（self-union で修復できます） |
/// | **辺を共有して貼り合わせた 2 つの閉曲面** | **0** | **受け入れ**（非多様体だが PWN） |
/// | 1 辺に 3 枚 | $\ne 0$ | 拒否（奇数個の $\pm1$ の和） |
/// | 開曲面 | $\ne 0$ | 拒否 |
///
/// > **`edge_manifold` とは別の検査です。** あちらは「各辺がちょうど 2 枚」で、
/// > 非多様体な PWN 入力を落としてしまいます。**受け入れる範囲が違います。**
inline bool boundary_is_zero(const std::vector<Tri>& tris) {
    std::map<std::pair<VertexId, VertexId>, int> acc;
    for (const Tri& t : tris) {
        for (int i = 0; i < 3; ++i) {
            const VertexId a = t[i], b = t[(i + 1) % 3];
            if (a == b) continue;  // 退化辺は寄与しません
            acc[detail::undirected(a, b)] += (a < b) ? +1 : -1;
        }
    }
    for (const auto& kv : acc) {
        if (kv.second != 0) return false;
    }
    return true;
}

inline bool boundary_is_zero(const TriMesh& m) {
    return boundary_is_zero(m.triangles);
}

inline TopologyReport check_topology(const TriMesh& m) {
    return check_topology(m.triangles);
}

}  // namespace krisite::mesh

#endif  // KRISITE_MESH_TOPOLOGY_HPP
