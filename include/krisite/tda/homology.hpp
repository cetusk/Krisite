// Krisite — 単体ホモロジー（Z_2 / Z_p）・ベッチ数・種数・ハンドル/トンネル基底ループ（Phase 11）
//
// Layer 1 (Exact Computational Topology / TDA):
//   - `SimplicialComplex`: 0〜3 次元（頂点・辺・三角形・四面体）有限抽象単体複体
//   - `compute_homology_z2`: 厳密 $\mathbb{Z}_2$ 疎列ガウス消去によるベッチ数 $(\beta_0, \beta_1,
//   \beta_2, \beta_3)$
//   - `compute_homology_zp`: 任意素数体 $\mathbb{Z}_p$（$p=3,5,7,\dots$）上の厳密疎列消去
//     （$\mathbb{R}P^2$ の 2-ねじれ・非向き付け可能性を完全検出）
//   - `analyze_surface_topology`: 曲面メッシュのベッチ数・種数・向き付け可能性・
//     Tree–Cotree 分解（Eppstein 2003 / Erickson–Whittlesey 2005）による厳密 $2g$ 本の
//     独立ハンドル/トンネル基底ループ抽出
//
// 品質保証憲章:
//   - 外部依存ゼロ・MIT ライセンス・純 C++20 ヘッダオンリー
//   - すべてのホモロジー計算が厳密整数/有限体演算で閉じ、丸め誤差ゼロ・決定的
#ifndef KRISITE_TDA_HOMOLOGY_HPP
#define KRISITE_TDA_HOMOLOGY_HPP

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <queue>
#include <unordered_map>
#include <utility>
#include <vector>

#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::tda {

// ---------------------------------------------------------------------------
// 1. 有限抽象単体複体（0〜3 次元）
// ---------------------------------------------------------------------------

struct SimplicialComplex {
    std::uint32_t num_vertices = 0;
    /// 正規化（頂点昇順・重複なし）辺・三角形・四面体配列
    std::vector<std::array<std::uint32_t, 2>> edges;
    std::vector<std::array<std::uint32_t, 3>> triangles;
    std::vector<std::array<std::uint32_t, 4>> tetrahedra;

    /// 単体を追加する（重複・順序は `finalize()` で正規化・自動閉包する）。
    void add_edge(std::uint32_t a, std::uint32_t b) {
        if (a == b) return;
        if (a > b) std::swap(a, b);
        num_vertices = std::max(num_vertices, b + 1);
        edges.push_back({a, b});
    }

    void add_triangle(std::uint32_t a, std::uint32_t b, std::uint32_t c) {
        std::array<std::uint32_t, 3> t = {a, b, c};
        std::sort(t.begin(), t.end());
        if (t[0] == t[1] || t[1] == t[2]) return;
        num_vertices = std::max(num_vertices, t[2] + 1);
        triangles.push_back(t);
        edges.push_back({t[0], t[1]});
        edges.push_back({t[0], t[2]});
        edges.push_back({t[1], t[2]});
    }

    void add_tetrahedron(std::uint32_t a, std::uint32_t b, std::uint32_t c, std::uint32_t d) {
        std::array<std::uint32_t, 4> q = {a, b, c, d};
        std::sort(q.begin(), q.end());
        if (q[0] == q[1] || q[1] == q[2] || q[2] == q[3]) return;
        num_vertices = std::max(num_vertices, q[3] + 1);
        tetrahedra.push_back(q);
        add_triangle(q[0], q[1], q[2]);
        add_triangle(q[0], q[1], q[3]);
        add_triangle(q[0], q[2], q[3]);
        add_triangle(q[1], q[2], q[3]);
    }

    /// 単体列を辞書順ソート＋重複除去して正規化する。
    void finalize() {
        std::sort(edges.begin(), edges.end());
        edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
        std::sort(triangles.begin(), triangles.end());
        triangles.erase(std::unique(triangles.begin(), triangles.end()), triangles.end());
        std::sort(tetrahedra.begin(), tetrahedra.end());
        tetrahedra.erase(std::unique(tetrahedra.begin(), tetrahedra.end()), tetrahedra.end());
    }

    /// 単体複体の Euler 標数 $\chi = V - E + F - T$。
    std::int64_t euler_characteristic() const noexcept {
        return static_cast<std::int64_t>(num_vertices) - static_cast<std::int64_t>(edges.size()) +
               static_cast<std::int64_t>(triangles.size()) -
               static_cast<std::int64_t>(tetrahedra.size());
    }

    static SimplicialComplex from_surface(const ddg::SurfaceMesh& m) {
        SimplicialComplex sc;
        sc.num_vertices = static_cast<std::uint32_t>(m.vertices.size());
        sc.triangles.reserve(m.triangles.size());
        sc.edges.reserve(m.triangles.size() * 3);
        for (const mesh::Tri& t : m.triangles) sc.add_triangle(t[0], t[1], t[2]);
        sc.finalize();
        return sc;
    }

    static SimplicialComplex from_trimesh(const mesh::TriMesh& m) {
        SimplicialComplex sc;
        sc.num_vertices = static_cast<std::uint32_t>(m.vertices.size());
        sc.triangles.reserve(m.triangles.size());
        sc.edges.reserve(m.triangles.size() * 3);
        for (const mesh::Tri& t : m.triangles) sc.add_triangle(t[0], t[1], t[2]);
        sc.finalize();
        return sc;
    }
};

// ---------------------------------------------------------------------------
// 2. 厳密ホモロジー計算（Z_2 および 任意素数体 Z_p）
// ---------------------------------------------------------------------------

struct HomologyResult {
    std::int64_t prime = 2;
    std::array<std::size_t, 4> f_vector{0, 0, 0, 0};  ///< (V, E, F, T)
    std::array<std::size_t, 4> ranks{0, 0, 0, 0};     ///< (0, rank d1, rank d2, rank d3)
    std::array<std::size_t, 4> betti{0, 0, 0, 0};     ///< (beta_0, beta_1, beta_2, beta_3)
    std::int64_t euler_f = 0;                         ///< V - E + F - T
    std::int64_t euler_betti = 0;                     ///< b0 - b1 + b2 - b3
};

namespace detail {

inline std::uint64_t pack_edge2(std::uint32_t a, std::uint32_t b) noexcept {
    return (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint64_t>(b);
}

struct TriHash {
    std::size_t operator()(const std::array<std::uint32_t, 3>& t) const noexcept {
        std::uint64_t h = t[0];
        h = (h * 0x9e3779b97f4a7c15ULL) ^ t[1];
        h = (h * 0xbf58476d1ce4e5b9ULL) ^ t[2];
        h ^= h >> 31;
        return static_cast<std::size_t>(h);
    }
};

inline std::int64_t mod_pos(std::int64_t a, std::int64_t p) noexcept {
    std::int64_t r = a % p;
    return r < 0 ? (r + p) : r;
}

inline std::int64_t mod_inv(std::int64_t a, std::int64_t p) noexcept {
    // 拡張ユークリッド互除法による Z_p の厳密逆元（p は素数、1 <= a < p）
    std::int64_t t = 0;
    std::int64_t new_t = 1;
    std::int64_t r = p;
    std::int64_t new_r = mod_pos(a, p);
    while (new_r != 0) {
        const std::int64_t q = r / new_r;
        const std::int64_t tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        const std::int64_t tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    return mod_pos(t, p);
}

/// Z_2 上の疎列行列の厳密ランク（ピボット = 最大行添字、対称差縮約）。
inline std::size_t sparse_rank_z2(std::vector<std::vector<std::uint32_t>> cols) {
    std::unordered_map<std::uint32_t, std::size_t> pivot_to_col;
    pivot_to_col.reserve(cols.size() * 2 + 16);
    std::vector<std::uint32_t> merged;

    for (std::size_t j = 0; j < cols.size(); ++j) {
        auto& col = cols[j];
        std::sort(col.begin(), col.end());
        while (!col.empty()) {
            const std::uint32_t low = col.back();
            auto it = pivot_to_col.find(low);
            if (it == pivot_to_col.end()) {
                pivot_to_col.emplace(low, j);
                break;
            }
            const auto& pcol = cols[it->second];
            merged.clear();
            std::set_symmetric_difference(col.begin(), col.end(), pcol.begin(), pcol.end(),
                                          std::back_inserter(merged));
            col.swap(merged);
        }
    }
    return pivot_to_col.size();
}

/// 素数体 Z_p 上の疎列行列の厳密ランク（各列は行昇順の `(row, coeff in [1..p-1])`）。
inline std::size_t sparse_rank_zp(
    std::vector<std::vector<std::pair<std::uint32_t, std::int64_t>>> cols, std::int64_t p) {
    std::unordered_map<std::uint32_t, std::size_t> pivot_to_col;
    pivot_to_col.reserve(cols.size() * 2 + 16);
    std::vector<std::pair<std::uint32_t, std::int64_t>> next_col;

    for (std::size_t j = 0; j < cols.size(); ++j) {
        auto& col = cols[j];
        std::sort(col.begin(), col.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        while (!col.empty()) {
            const std::uint32_t low = col.back().first;
            const std::int64_t low_val = col.back().second;
            auto it = pivot_to_col.find(low);
            if (it == pivot_to_col.end()) {
                // ピボット係数を 1 に正規化して登録
                const std::int64_t inv = mod_inv(low_val, p);
                for (auto& [r, c] : col) c = mod_pos(c * inv, p);
                pivot_to_col.emplace(low, j);
                break;
            }
            const auto& pcol = cols[it->second];
            // col <- col - low_val * pcol (mod p)
            next_col.clear();
            std::size_t ia = 0;
            std::size_t ib = 0;
            while (ia < col.size() && ib < pcol.size()) {
                if (col[ia].first < pcol[ib].first) {
                    next_col.push_back(col[ia++]);
                } else if (pcol[ib].first < col[ia].first) {
                    const std::int64_t v = mod_pos(-low_val * pcol[ib].second, p);
                    if (v != 0) next_col.emplace_back(pcol[ib].first, v);
                    ++ib;
                } else {
                    const std::int64_t v = mod_pos(col[ia].second - low_val * pcol[ib].second, p);
                    if (v != 0) next_col.emplace_back(col[ia].first, v);
                    ++ia;
                    ++ib;
                }
            }
            while (ia < col.size()) next_col.push_back(col[ia++]);
            while (ib < pcol.size()) {
                const std::int64_t v = mod_pos(-low_val * pcol[ib].second, p);
                if (v != 0) next_col.emplace_back(pcol[ib].first, v);
                ++ib;
            }
            col.swap(next_col);
        }
    }
    return pivot_to_col.size();
}

}  // namespace detail

/// 有限単体複体（正規化済み）の $\mathbb{Z}_2$ 係数ホモロジー（厳密ベッチ数 $\beta_0 \dots
/// \beta_3$）を計算する。
inline HomologyResult compute_homology_z2(SimplicialComplex sc) {
    sc.finalize();
    HomologyResult res;
    res.prime = 2;
    res.f_vector = {sc.num_vertices, sc.edges.size(), sc.triangles.size(), sc.tetrahedra.size()};

    // 境界作用素 d1: E -> V
    std::vector<std::vector<std::uint32_t>> d1(sc.edges.size());
    std::unordered_map<std::uint64_t, std::uint32_t> edge_id;
    edge_id.reserve(sc.edges.size() * 2 + 16);
    for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(sc.edges.size()); ++i) {
        const auto& e = sc.edges[i];
        d1[i] = {e[0], e[1]};
        edge_id.emplace(detail::pack_edge2(e[0], e[1]), i);
    }

    // 境界作用素 d2: F -> E
    std::vector<std::vector<std::uint32_t>> d2(sc.triangles.size());
    std::unordered_map<std::array<std::uint32_t, 3>, std::uint32_t, detail::TriHash> tri_id;
    tri_id.reserve(sc.triangles.size() * 2 + 16);
    for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(sc.triangles.size()); ++i) {
        const auto& t = sc.triangles[i];
        d2[i] = {edge_id.at(detail::pack_edge2(t[0], t[1])),
                 edge_id.at(detail::pack_edge2(t[0], t[2])),
                 edge_id.at(detail::pack_edge2(t[1], t[2]))};
        tri_id.emplace(t, i);
    }

    // 境界作用素 d3: T -> F
    std::vector<std::vector<std::uint32_t>> d3(sc.tetrahedra.size());
    for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(sc.tetrahedra.size()); ++i) {
        const auto& q = sc.tetrahedra[i];
        d3[i] = {tri_id.at({q[0], q[1], q[2]}), tri_id.at({q[0], q[1], q[3]}),
                 tri_id.at({q[0], q[2], q[3]}), tri_id.at({q[1], q[2], q[3]})};
    }

    const std::size_t r1 = detail::sparse_rank_z2(std::move(d1));
    const std::size_t r2 = detail::sparse_rank_z2(std::move(d2));
    const std::size_t r3 = detail::sparse_rank_z2(std::move(d3));
    res.ranks = {0, r1, r2, r3};
    res.betti = {
        res.f_vector[0] - r1,
        res.f_vector[1] - r1 - r2,
        res.f_vector[2] - r2 - r3,
        res.f_vector[3] - r3,
    };
    res.euler_f = sc.euler_characteristic();
    res.euler_betti =
        static_cast<std::int64_t>(res.betti[0]) - static_cast<std::int64_t>(res.betti[1]) +
        static_cast<std::int64_t>(res.betti[2]) - static_cast<std::int64_t>(res.betti[3]);
    return res;
}

/// 有限単体複体の素数体 $\mathbb{Z}_p$（$p \ge 2$ の素数）係数ホモロジーを計算する。
///
/// $p = 2$ と奇素数 $p \ge 3$ の比較により、$\mathbb{R}P^2$ やクラインの壺のような
/// 2-ねじれ（非向き付け可能性）を厳密検出できる。
inline HomologyResult compute_homology_zp(SimplicialComplex sc, std::int64_t p) {
    if (p <= 2) return compute_homology_z2(std::move(sc));
    sc.finalize();
    HomologyResult res;
    res.prime = p;
    res.f_vector = {sc.num_vertices, sc.edges.size(), sc.triangles.size(), sc.tetrahedra.size()};

    const std::int64_t neg1 = p - 1;
    std::vector<std::vector<std::pair<std::uint32_t, std::int64_t>>> d1(sc.edges.size());
    std::unordered_map<std::uint64_t, std::uint32_t> edge_id;
    edge_id.reserve(sc.edges.size() * 2 + 16);
    for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(sc.edges.size()); ++i) {
        const auto& e = sc.edges[i];
        // d1([v0, v1]) = v1 - v0
        d1[i] = {{e[0], neg1}, {e[1], 1}};
        edge_id.emplace(detail::pack_edge2(e[0], e[1]), i);
    }

    std::vector<std::vector<std::pair<std::uint32_t, std::int64_t>>> d2(sc.triangles.size());
    std::unordered_map<std::array<std::uint32_t, 3>, std::uint32_t, detail::TriHash> tri_id;
    tri_id.reserve(sc.triangles.size() * 2 + 16);
    for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(sc.triangles.size()); ++i) {
        const auto& t = sc.triangles[i];
        // d2([v0, v1, v2]) = [v1, v2] - [v0, v2] + [v0, v1]
        d2[i] = {{edge_id.at(detail::pack_edge2(t[0], t[1])), 1},
                 {edge_id.at(detail::pack_edge2(t[0], t[2])), neg1},
                 {edge_id.at(detail::pack_edge2(t[1], t[2])), 1}};
        tri_id.emplace(t, i);
    }

    std::vector<std::vector<std::pair<std::uint32_t, std::int64_t>>> d3(sc.tetrahedra.size());
    for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(sc.tetrahedra.size()); ++i) {
        const auto& q = sc.tetrahedra[i];
        // d3([v0, v1, v2, v3]) = [v1,v2,v3] - [v0,v2,v3] + [v0,v1,v3] - [v0,v1,v2]
        d3[i] = {{tri_id.at({q[0], q[1], q[2]}), neg1},
                 {tri_id.at({q[0], q[1], q[3]}), 1},
                 {tri_id.at({q[0], q[2], q[3]}), neg1},
                 {tri_id.at({q[1], q[2], q[3]}), 1}};
    }

    const std::size_t r1 = detail::sparse_rank_zp(std::move(d1), p);
    const std::size_t r2 = detail::sparse_rank_zp(std::move(d2), p);
    const std::size_t r3 = detail::sparse_rank_zp(std::move(d3), p);
    res.ranks = {0, r1, r2, r3};
    res.betti = {
        res.f_vector[0] - r1,
        res.f_vector[1] - r1 - r2,
        res.f_vector[2] - r2 - r3,
        res.f_vector[3] - r3,
    };
    res.euler_f = sc.euler_characteristic();
    res.euler_betti =
        static_cast<std::int64_t>(res.betti[0]) - static_cast<std::int64_t>(res.betti[1]) +
        static_cast<std::int64_t>(res.betti[2]) - static_cast<std::int64_t>(res.betti[3]);
    return res;
}

// ---------------------------------------------------------------------------
// 3. 曲面トポロジー解析 ＆ Tree–Cotree ハンドル/トンネル基底ループ抽出
// ---------------------------------------------------------------------------

struct SurfaceHomologyReport {
    HomologyResult z2;
    HomologyResult z3;
    bool is_edge_manifold = false;
    bool is_closed = false;
    bool is_orientable = false;
    std::int64_t euler_characteristic = 0;
    std::int64_t genus = -1;
    /// Tree–Cotree 分解により抽出した $H_1$ 独立生成ループ（閉向き付け可能多様体では厳密に $2g$
    /// 本）。
    std::vector<std::vector<std::uint32_t>> generator_loops;
};

/// 曲面メッシュのホモロジー（$\mathbb{Z}_2$ / $\mathbb{Z}_3$）・向き付け可能性・種数・
/// Tree–Cotree 独立ハンドル/トンネル基底ループを一括解析する。
inline SurfaceHomologyReport analyze_surface_topology(const ddg::SurfaceMesh& m) {
    SurfaceHomologyReport rep;
    if (m.empty()) return rep;

    const ddg::SurfaceTopology topo = ddg::build_topology(m);
    rep.is_edge_manifold = topo.is_edge_manifold;
    rep.is_closed = topo.is_closed;
    rep.euler_characteristic = topo.euler_characteristic;

    // 活性頂点のみコンパクト化して単体複体を作成（孤立頂点が beta_0 を水増ししないように）
    const std::size_t nv = m.vertices.size();
    std::vector<std::uint32_t> v_map(nv, std::numeric_limits<std::uint32_t>::max());
    std::vector<std::uint32_t> inv_v;
    SimplicialComplex sc;
    for (const mesh::Tri& t : m.triangles) {
        mesh::Tri ct{};
        for (int k = 0; k < 3; ++k) {
            const std::uint32_t u = t[static_cast<std::size_t>(k)];
            if (v_map[u] == std::numeric_limits<std::uint32_t>::max()) {
                v_map[u] = static_cast<std::uint32_t>(inv_v.size());
                inv_v.push_back(u);
            }
            ct[static_cast<std::size_t>(k)] = v_map[u];
        }
        sc.add_triangle(ct[0], ct[1], ct[2]);
    }
    sc.num_vertices = static_cast<std::uint32_t>(inv_v.size());
    sc.finalize();

    rep.z2 = compute_homology_z2(sc);
    rep.z3 = compute_homology_zp(sc, 3);

    // 向き付け可能性: 閉多様体なら Z_3 の beta_2 == beta_0（各連結成分に基本類が存在）、
    // 開多様体も含め辺跨ぎ BFS で直接検証する
    const std::size_t nf = m.triangles.size();
    struct FaceAdj {
        std::uint32_t nb_face;
        bool same_dir;  // 共有辺が同方向なら隣接面を反転させる必要がある
    };
    std::unordered_map<std::uint64_t, std::vector<std::pair<std::uint32_t, bool>>> edge_faces;
    edge_faces.reserve(nf * 2 + 16);
    for (std::uint32_t fi = 0; fi < static_cast<std::uint32_t>(nf); ++fi) {
        const mesh::Tri& t = m.triangles[fi];
        for (int k = 0; k < 3; ++k) {
            const std::uint32_t a = t[static_cast<std::size_t>(k)];
            const std::uint32_t b = t[static_cast<std::size_t>((k + 1) % 3)];
            const bool fwd = a < b;
            const std::uint64_t key = detail::pack_edge2(fwd ? a : b, fwd ? b : a);
            edge_faces[key].emplace_back(fi, fwd);
        }
    }

    bool orientable = topo.is_edge_manifold;
    if (orientable) {
        std::vector<std::vector<FaceAdj>> f_adj(nf);
        for (const auto& [ek, lst] : edge_faces) {
            if (lst.size() == 2) {
                const bool same = (lst[0].second == lst[1].second);
                f_adj[lst[0].first].push_back({lst[1].first, same});
                f_adj[lst[1].first].push_back({lst[0].first, same});
            }
        }
        std::vector<std::int8_t> sign(nf, 0);
        std::queue<std::uint32_t> q;
        for (std::uint32_t seed = 0; seed < static_cast<std::uint32_t>(nf) && orientable; ++seed) {
            if (sign[seed] != 0) continue;
            sign[seed] = 1;
            q.push(seed);
            while (!q.empty() && orientable) {
                const std::uint32_t u = q.front();
                q.pop();
                for (const FaceAdj& adj : f_adj[u]) {
                    const std::int8_t want =
                        adj.same_dir ? static_cast<std::int8_t>(-sign[u]) : sign[u];
                    if (sign[adj.nb_face] == 0) {
                        sign[adj.nb_face] = want;
                        q.push(adj.nb_face);
                    } else if (sign[adj.nb_face] != want) {
                        orientable = false;
                        break;
                    }
                }
            }
        }
    }
    rep.is_orientable = orientable;
    if (rep.is_edge_manifold && rep.is_closed && rep.is_orientable) {
        const std::int64_t two_g =
            2 * static_cast<std::int64_t>(rep.z2.betti[0]) - rep.euler_characteristic;
        if (two_g >= 0 && (two_g % 2) == 0) rep.genus = two_g / 2;
    }

    // Tree–Cotree 分解（閉多様体上の厳密 2g 本の独立 H_1 基底ループ抽出）
    if (rep.is_edge_manifold && rep.is_closed) {
        // 1. 主全域森 T（頂点 BFS、親・深さを記録してループ復元を高速化）
        const std::size_t n_act = inv_v.size();
        std::vector<std::vector<std::uint32_t>> v_adj(n_act);
        for (const auto& e : sc.edges) {
            v_adj[e[0]].push_back(e[1]);
            v_adj[e[1]].push_back(e[0]);
        }
        std::vector<std::int32_t> parent(n_act, -1);
        std::vector<std::int32_t> depth(n_act, -1);
        std::unordered_map<std::uint64_t, bool> in_primal_tree;
        in_primal_tree.reserve(sc.edges.size() * 2 + 16);

        for (std::uint32_t seed = 0; seed < static_cast<std::uint32_t>(n_act); ++seed) {
            if (depth[seed] >= 0) continue;
            depth[seed] = 0;
            std::queue<std::uint32_t> q;
            q.push(seed);
            while (!q.empty()) {
                const std::uint32_t u = q.front();
                q.pop();
                for (std::uint32_t w : v_adj[u]) {
                    if (depth[w] < 0) {
                        depth[w] = depth[u] + 1;
                        parent[w] = static_cast<std::int32_t>(u);
                        in_primal_tree[detail::pack_edge2(std::min(u, w), std::max(u, w))] = true;
                        q.push(w);
                    }
                }
            }
        }

        // 2. 双対全域森 T*（T に含まれない辺のみで面の連結成分を張る）
        std::vector<std::vector<std::pair<std::uint32_t, std::uint64_t>>> dual_adj(nf);
        for (const auto& [ek, lst] : edge_faces) {
            if (lst.size() != 2) continue;
            const auto u_orig = static_cast<std::uint32_t>(ek >> 32);
            const auto v_orig = static_cast<std::uint32_t>(ek & 0xFFFFFFFFu);
            const std::uint32_t uc = v_map[u_orig];
            const std::uint32_t vc = v_map[v_orig];
            const std::uint64_t ck = detail::pack_edge2(std::min(uc, vc), std::max(uc, vc));
            if (in_primal_tree[ck]) continue;
            dual_adj[lst[0].first].emplace_back(lst[1].first, ck);
            dual_adj[lst[1].first].emplace_back(lst[0].first, ck);
        }

        std::vector<std::uint8_t> f_vis(nf, 0);
        std::unordered_map<std::uint64_t, bool> in_dual_tree;
        in_dual_tree.reserve(sc.edges.size() * 2 + 16);
        for (std::uint32_t seed = 0; seed < static_cast<std::uint32_t>(nf); ++seed) {
            if (f_vis[seed]) continue;
            f_vis[seed] = 1;
            std::queue<std::uint32_t> q;
            q.push(seed);
            while (!q.empty()) {
                const std::uint32_t f = q.front();
                q.pop();
                for (const auto& [nf_id, ck] : dual_adj[f]) {
                    if (!f_vis[nf_id]) {
                        f_vis[nf_id] = 1;
                        in_dual_tree[ck] = true;
                        q.push(nf_id);
                    }
                }
            }
        }

        // 3. 残余辺 E \ (T ∪ T*) の各辺が独立な生成ループを一意に定める
        for (const auto& e : sc.edges) {
            const std::uint64_t ck = detail::pack_edge2(e[0], e[1]);
            if (in_primal_tree[ck] || in_dual_tree[ck]) continue;
            // T 上で e[0] と e[1] の最小共通祖先 (LCA) までの経路を結合して閉ループ構築
            std::vector<std::uint32_t> path_a, path_b;
            std::uint32_t a = e[0];
            std::uint32_t b = e[1];
            while (depth[a] > depth[b]) {
                path_a.push_back(inv_v[a]);
                a = static_cast<std::uint32_t>(parent[a]);
            }
            while (depth[b] > depth[a]) {
                path_b.push_back(inv_v[b]);
                b = static_cast<std::uint32_t>(parent[b]);
            }
            while (a != b) {
                path_a.push_back(inv_v[a]);
                path_b.push_back(inv_v[b]);
                a = static_cast<std::uint32_t>(parent[a]);
                b = static_cast<std::uint32_t>(parent[b]);
            }
            path_a.push_back(inv_v[a]);
            for (auto it = path_b.rbegin(); it != path_b.rend(); ++it) {
                path_a.push_back(*it);
            }
            rep.generator_loops.push_back(std::move(path_a));
        }
    }

    return rep;
}

}  // namespace krisite::tda

#endif  // KRISITE_TDA_HOMOLOGY_HPP
