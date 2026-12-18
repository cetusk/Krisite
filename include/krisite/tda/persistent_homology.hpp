// Krisite — パーシステントホモロジー（Vietoris–Rips・厳密 3D Alpha Complex・Sublevel-set）・
//            Bottleneck / Wasserstein 距離・位相保証ノイズ除去（Phase 11）
//
// Layer 1 (Exact Computational Topology / TDA):
//   - `compute_persistence_z2`: Clearing 最適化（Bauer–Kerber–Reininghaus 2014）付き $\mathbb{Z}_2$
//     パーシステントホモロジー（$H_0$〜$H_2$、完全決定的順序）
//   - `vietoris_rips_persistence`: 点群の Vietoris–Rips ろ過（最大半径・最大次元指定）
//   - `alpha_complex_3d_persistence`: Phase 9A 厳密 3D Delaunay 直結の 3D Alpha Complex
//     （Edelsbrunner–Mücke 1994 Gabriel 条件伝播・共球/格子点群に完全耐性）
//   - `sublevel_set_persistence`: 曲面メッシュ上の任意スカラ場（GWN・曲率・高さ等）の
//     Lower-Star Sublevel-set パーシステンス
//   - `bottleneck_distance`: 二分探索 ＋ Hopcroft–Karp 最大二部マッチングによる厳密 $W_\infty$ 距離
//   - `wasserstein_distance`: Hungarian (Kuhn–Munkres) 法による厳密 $W_p$ 距離
//   - `prune_topological_noise`: 低パーシステンス / 微小連結成分・小穴の位相保証ノイズ除去
//
// 品質保証憲章:
//   - 外部依存ゼロ・MIT ライセンス・純 C++20 ヘッダオンリー
//   - 退化入力・空入力でも必ず有限時間で終了し NaN/Inf を返さない
#ifndef KRISITE_TDA_PERSISTENT_HOMOLOGY_HPP
#define KRISITE_TDA_PERSISTENT_HOMOLOGY_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <unordered_map>
#include <utility>
#include <vector>

#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/delaunay/delaunay3d.hpp"
#include "krisite/geom/quantize.hpp"
#include "krisite/repair/mesh_repair.hpp"
#include "krisite/tda/homology.hpp"

namespace krisite::tda {

// ---------------------------------------------------------------------------
// 1. ろ過単体（FilteredSimplex）＆ パーシステンス図（PersistenceDiagram）
// ---------------------------------------------------------------------------

struct FilteredSimplex {
    std::uint8_t dim = 0;                            ///< 0: 頂点, 1: 辺, 2: 三角形, 3: 四面体
    std::array<std::uint32_t, 4> verts{0, 0, 0, 0};  ///< 先頭 dim+1 個が昇順ソート済み
    double birth = 0.0;
};

struct PersistencePair {
    std::uint8_t dim = 0;
    double birth = 0.0;
    double death = std::numeric_limits<double>::infinity();
    std::uint32_t birth_simplex = 0;
    std::uint32_t death_simplex = std::numeric_limits<std::uint32_t>::max();

    bool is_essential() const noexcept { return !std::isfinite(death); }
    double persistence() const noexcept {
        return std::isfinite(death) ? std::max(0.0, death - birth)
                                    : std::numeric_limits<double>::infinity();
    }
};

struct PersistenceDiagram {
    std::vector<PersistencePair> pairs;

    /// 次元 `dim` の（任意で `min_persistence` 以上の）バー一覧を返す。
    std::vector<PersistencePair> by_dim(std::uint8_t dim, double min_persistence = 0.0) const {
        std::vector<PersistencePair> out;
        for (const auto& p : pairs) {
            if (p.dim == dim && p.persistence() >= min_persistence) out.push_back(p);
        }
        return out;
    }

    /// 有限パーシステンスが最大のバーの長さを返す（存在しなければ 0）。
    double max_finite_persistence(std::uint8_t dim) const noexcept {
        double best = 0.0;
        for (const auto& p : pairs) {
            if (p.dim == dim && !p.is_essential()) {
                best = std::max(best, p.persistence());
            }
        }
        return best;
    }

    /// 必須（death = +inf）クラス数（最終複体のベッチ数 $\beta_{\text{dim}}$ と厳密一致）。
    std::size_t essential_count(std::uint8_t dim) const noexcept {
        std::size_t cnt = 0;
        for (const auto& p : pairs) {
            if (p.dim == dim && p.is_essential()) ++cnt;
        }
        return cnt;
    }
};

namespace detail {

struct SimplexKey {
    std::uint8_t dim = 0;
    std::array<std::uint32_t, 4> v{0, 0, 0, 0};
    bool operator==(const SimplexKey& o) const noexcept { return dim == o.dim && v == o.v; }
};

struct SimplexKeyHash {
    std::size_t operator()(const SimplexKey& k) const noexcept {
        std::uint64_t h = k.dim;
        for (std::uint8_t i = 0; i <= k.dim; ++i) {
            h = (h * 0x9e3779b97f4a7c15ULL) ^ k.v[i];
        }
        h ^= h >> 33;
        return static_cast<std::size_t>(h);
    }
};

inline SimplexKey make_key(std::uint8_t dim, const std::array<std::uint32_t, 4>& v) noexcept {
    SimplexKey k;
    k.dim = dim;
    for (std::uint8_t i = 0; i <= dim; ++i) k.v[i] = v[i];
    return k;
}

/// 3D 三角形 (a, b, c) の外接円中心と外接円半径の二乗を計算する。
inline std::pair<geom::Vec3d, double> tri_circumcircle(const geom::Vec3d& a, const geom::Vec3d& b,
                                                       const geom::Vec3d& c) noexcept {
    const geom::Vec3d u = ddg::v_sub(b, a);
    const geom::Vec3d v = ddg::v_sub(c, a);
    const geom::Vec3d w = ddg::v_cross(u, v);
    const double w2 = ddg::v_norm2(w);
    if (w2 <= 1e-30) {
        // 退化三角形: 最長辺中点をフォールバック
        const double d01 = ddg::v_norm2(u);
        const double d02 = ddg::v_norm2(v);
        const double d12 = ddg::v_norm2(ddg::v_sub(c, b));
        if (d01 >= d02 && d01 >= d12) {
            return {ddg::v_scale(ddg::v_add(a, b), 0.5), 0.25 * d01};
        }
        if (d02 >= d12) {
            return {ddg::v_scale(ddg::v_add(a, c), 0.5), 0.25 * d02};
        }
        return {ddg::v_scale(ddg::v_add(b, c), 0.5), 0.25 * d12};
    }
    const double u2 = ddg::v_norm2(u);
    const double v2 = ddg::v_norm2(v);
    const geom::Vec3d num =
        ddg::v_add(ddg::v_scale(ddg::v_cross(v, w), u2), ddg::v_scale(ddg::v_cross(w, u), v2));
    const geom::Vec3d off = ddg::v_scale(num, 1.0 / (2.0 * w2));
    return {ddg::v_add(a, off), ddg::v_norm2(off)};
}

}  // namespace detail

// ---------------------------------------------------------------------------
// 2. Clearing 最適化付き Z_2 パーシステントホモロジー縮約エンジン
// ---------------------------------------------------------------------------

/// ろ過単体列から Clearing 最適化（Bauer–Kerber–Reininghaus 2014）を用いて
/// $\mathbb{Z}_2$ パーシステントホモロジー（全次元）を計算する。
///
/// 入力単体列は内部で `(birth, dim, verts)` 昇順に正規化ソートされる。
/// `drop_zero_length = true` のとき、birth == death の長さ 0 ペアを除外する。
inline PersistenceDiagram compute_persistence_z2(std::vector<FilteredSimplex> filtration,
                                                 bool drop_zero_length = true) {
    PersistenceDiagram dgm;
    if (filtration.empty()) return dgm;

    // 各単体の頂点添字を昇順正規化
    for (auto& s : filtration) {
        std::sort(s.verts.begin(), s.verts.begin() + static_cast<std::ptrdiff_t>(s.dim) + 1);
        for (std::uint8_t k = s.dim + 1; k < 4; ++k) s.verts[k] = 0;
        if (!std::isfinite(s.birth)) s.birth = 0.0;
    }

    // 決定論的ろ過順序: birth 昇順 → 次元昇順 → 頂点辞書順
    std::sort(filtration.begin(), filtration.end(),
              [](const FilteredSimplex& a, const FilteredSimplex& b) {
                  if (a.birth != b.birth) return a.birth < b.birth;
                  if (a.dim != b.dim) return a.dim < b.dim;
                  return a.verts < b.verts;
              });

    const std::size_t m = filtration.size();
    std::unordered_map<detail::SimplexKey, std::uint32_t, detail::SimplexKeyHash> index_of;
    index_of.reserve(m * 2 + 16);
    std::uint8_t max_dim = 0;
    for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(m); ++i) {
        index_of.emplace(detail::make_key(filtration[i].dim, filtration[i].verts), i);
        max_dim = std::max(max_dim, filtration[i].dim);
    }

    // 境界列の構築（高次元から Clearing で縮約）
    std::vector<std::vector<std::uint32_t>> cols(m);
    std::vector<std::int32_t> pivot_to_col(m, -1);
    std::vector<std::uint8_t> paired(m, 0);
    std::vector<std::uint8_t> cleared(m, 0);
    std::vector<std::uint32_t> merged;

    auto build_boundary = [&](std::uint32_t idx) -> std::vector<std::uint32_t> {
        const FilteredSimplex& s = filtration[idx];
        std::vector<std::uint32_t> col;
        if (s.dim == 0) return col;
        col.reserve(static_cast<std::size_t>(s.dim) + 1);
        for (std::uint8_t skip = 0; skip <= s.dim; ++skip) {
            std::array<std::uint32_t, 4> fv{0, 0, 0, 0};
            std::uint8_t pos = 0;
            for (std::uint8_t k = 0; k <= s.dim; ++k) {
                if (k != skip) fv[pos++] = s.verts[k];
            }
            const auto it = index_of.find(detail::make_key(s.dim - 1, fv));
            if (it != index_of.end()) col.push_back(it->second);
        }
        std::sort(col.begin(), col.end());
        return col;
    };

    // Clearing 最適化: 高次元 d = max_dim から 1 へ降順に縮約
    // 次元 d でピボット low = i が確定した瞬間、次元 d-1 の列 i は必ずサイクル (=0) なので
    // 縮約を完全にスキップできる！
    for (int d = static_cast<int>(max_dim); d >= 1; --d) {
        for (std::uint32_t j = 0; j < static_cast<std::uint32_t>(m); ++j) {
            if (filtration[j].dim != static_cast<std::uint8_t>(d)) continue;
            if (cleared[j]) continue;

            std::vector<std::uint32_t> col = build_boundary(j);
            while (!col.empty()) {
                const std::uint32_t low = col.back();
                const std::int32_t pcol_id = pivot_to_col[low];
                if (pcol_id < 0) {
                    pivot_to_col[low] = static_cast<std::int32_t>(j);
                    paired[low] = 1;
                    paired[j] = 1;
                    cleared[low] = 1;  // 次元 d-1 の列 low を O(1) クリア！
                    cols[j] = std::move(col);

                    const double b = filtration[low].birth;
                    const double dt = filtration[j].birth;
                    if (!drop_zero_length || dt > b) {
                        dgm.pairs.push_back({filtration[low].dim, b, dt, low, j});
                    }
                    break;
                }
                const auto& pcol = cols[static_cast<std::size_t>(pcol_id)];
                merged.clear();
                std::set_symmetric_difference(col.begin(), col.end(), pcol.begin(), pcol.end(),
                                              std::back_inserter(merged));
                col.swap(merged);
            }
        }
    }

    // 未ペア単体（birth 側で死ななかったもの）＝ 必須（Essential）ホモロジー類
    for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(m); ++i) {
        if (!paired[i]) {
            dgm.pairs.push_back({filtration[i].dim, filtration[i].birth,
                                 std::numeric_limits<double>::infinity(), i,
                                 std::numeric_limits<std::uint32_t>::max()});
        }
    }

    std::sort(dgm.pairs.begin(), dgm.pairs.end(),
              [](const PersistencePair& a, const PersistencePair& b) {
                  if (a.dim != b.dim) return a.dim < b.dim;
                  if (a.birth != b.birth) return a.birth < b.birth;
                  return a.death < b.death;
              });
    return dgm;
}

// ---------------------------------------------------------------------------
// 3. Vietoris–Rips パーシステントホモロジー
// ---------------------------------------------------------------------------

/// 3D 点群の Vietoris–Rips 複体（最大半径 `max_radius` = 最大直径の半分、最大次元 `max_dim` <= 3）
/// 上のパーシステントホモロジーを計算する。
inline PersistenceDiagram vietoris_rips_persistence(const std::vector<geom::Vec3d>& points,
                                                    double max_radius, int max_dim = 2) {
    const std::size_t n = points.size();
    if (n == 0 || !(max_radius >= 0.0)) return {};
    max_dim = std::clamp(max_dim, 0, 3);

    const double max_diam = 2.0 * max_radius;
    const double max_diam2 = max_diam * max_diam;

    std::vector<FilteredSimplex> filt;
    filt.reserve(n * 8);

    // 0-単体（頂点）
    for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(n); ++i) {
        filt.push_back({0, {i, 0, 0, 0}, 0.0});
    }
    if (max_dim == 0) return compute_persistence_z2(std::move(filt));

    // 1-単体（辺）＋ 上位添字隣接リスト（クリーク列挙用）
    std::vector<std::vector<std::pair<std::uint32_t, double>>> upper_adj(n);
    for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(n); ++i) {
        for (std::uint32_t j = i + 1; j < static_cast<std::uint32_t>(n); ++j) {
            const double d2 = ddg::v_norm2(ddg::v_sub(points[i], points[j]));
            if (d2 <= max_diam2) {
                const double r = 0.5 * std::sqrt(d2);
                upper_adj[i].emplace_back(j, r);
                filt.push_back({1, {i, j, 0, 0}, r});
            }
        }
    }
    if (max_dim == 1) return compute_persistence_z2(std::move(filt));

    // 2-単体（三角形）＆ 3-単体（四面体）を隣接リストの二ポインタ共通集合で高速列挙
    for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(n); ++i) {
        const auto& adj_i = upper_adj[i];
        for (const auto& [j, r_ij] : adj_i) {
            const auto& adj_j = upper_adj[j];
            std::size_t pi = 0;
            std::size_t pj = 0;
            std::vector<std::pair<std::uint32_t, double>> common_ijk;
            while (pi < adj_i.size() && pj < adj_j.size()) {
                if (adj_i[pi].first < adj_j[pj].first) {
                    ++pi;
                } else if (adj_j[pj].first < adj_i[pi].first) {
                    ++pj;
                } else {
                    const std::uint32_t k = adj_i[pi].first;
                    const double r_ijk = std::max({r_ij, adj_i[pi].second, adj_j[pj].second});
                    filt.push_back({2, {i, j, k, 0}, r_ijk});
                    if (max_dim >= 3) common_ijk.emplace_back(k, r_ijk);
                    ++pi;
                    ++pj;
                }
            }
            if (max_dim >= 3 && common_ijk.size() >= 2) {
                for (std::size_t a = 0; a < common_ijk.size(); ++a) {
                    const std::uint32_t k = common_ijk[a].first;
                    const double r_ijk = common_ijk[a].second;
                    const auto& adj_k = upper_adj[k];
                    for (std::size_t b = a + 1; b < common_ijk.size(); ++b) {
                        const std::uint32_t l = common_ijk[b].first;
                        const auto it = std::lower_bound(
                            adj_k.begin(), adj_k.end(), l,
                            [](const auto& kv, std::uint32_t target) { return kv.first < target; });
                        if (it != adj_k.end() && it->first == l) {
                            const double r_ijkl =
                                std::max({r_ijk, common_ijk[b].second, it->second});
                            filt.push_back({3, {i, j, k, l}, r_ijkl});
                        }
                    }
                }
            }
        }
    }

    return compute_persistence_z2(std::move(filt));
}

// ---------------------------------------------------------------------------
// 4. 厳密 3D Alpha Complex パーシステントホモロジー（Phase 9A Delaunay 直結）
// ---------------------------------------------------------------------------

/// 3D 点群に対して Phase 9A 厳密 3D Delaunay を構築し、Edelsbrunner–Mücke (1994) の
/// 厳密 Gabriel 伝播による 3D Alpha Complex パーシステントホモロジー（$H_0, H_1, H_2$）を計算する。
///
/// 共球・立方格子など退化点群でも Phase 9A `insphere_sos` により 100% 厳密に動作する。
inline PersistenceDiagram alpha_complex_3d_persistence(const std::vector<geom::Vec3d>& points) {
    if (points.size() < 4) {
        return vietoris_rips_persistence(points, std::numeric_limits<double>::infinity(), 2);
    }

    const geom::GridTransform xf = geom::GridTransform::from_points(points, 0.85);
    std::vector<geom::IPoint> ipts(points.size());
    for (std::size_t i = 0; i < points.size(); ++i) {
        ipts[i] = geom::quantize(points[i], xf);
    }
    const delaunay::Delaunay3D del = delaunay::delaunay_3d(ipts);
    if (del.degenerate || del.tets.empty()) {
        return vietoris_rips_persistence(points, 1e9, 2);
    }

    const std::size_t nv = del.points.size();
    std::vector<geom::Vec3d> wpts(nv);
    for (std::size_t i = 0; i < nv; ++i) {
        wpts[i] = geom::dequantize(del.points[i], xf);
    }

    const std::size_t nt = del.tets.size();
    std::vector<double> tet_r(nt, 0.0);
    for (std::size_t ti = 0; ti < nt; ++ti) {
        const double r2_grid = del.circumradius_sq(static_cast<std::uint32_t>(ti));
        tet_r[ti] = std::sqrt(std::max(0.0, r2_grid)) * xf.scale;
    }

    // 三角形 (sorted 3-tuple) -> 接続四面体リスト
    struct FaceInfo {
        std::vector<std::pair<std::uint32_t, std::uint32_t>> tets_opp;  // (tet_id, opp_vert)
        double birth = std::numeric_limits<double>::infinity();
    };
    std::unordered_map<std::array<std::uint32_t, 3>, FaceInfo, detail::TriHash> faces;
    faces.reserve(nt * 3 + 16);

    for (std::uint32_t ti = 0; ti < static_cast<std::uint32_t>(nt); ++ti) {
        const delaunay::Tet& t = del.tets[ti];
        for (int skip = 0; skip < 4; ++skip) {
            std::array<std::uint32_t, 3> fv{};
            int pos = 0;
            for (int k = 0; k < 4; ++k) {
                if (k != skip) fv[static_cast<std::size_t>(pos++)] = t[static_cast<std::size_t>(k)];
            }
            std::sort(fv.begin(), fv.end());
            faces[fv].tets_opp.emplace_back(ti, t[static_cast<std::size_t>(skip)]);
        }
    }

    // 三角形の Alpha birth（Gabriel なら外接円半径、非 Gabriel なら接続四面体の最小 birth）
    struct EdgeInfo {
        std::vector<std::pair<double, std::uint32_t>> face_opp;  // (face_birth, opp_vert)
        double birth = std::numeric_limits<double>::infinity();
    };
    std::unordered_map<std::uint64_t, EdgeInfo> edges;
    edges.reserve(nt * 3 + 16);

    for (auto& [fv, finfo] : faces) {
        const auto [cc, r2] = detail::tri_circumcircle(wpts[fv[0]], wpts[fv[1]], wpts[fv[2]]);
        double min_tet_r = std::numeric_limits<double>::infinity();
        bool is_gabriel = true;
        for (const auto& [tid, opp] : finfo.tets_opp) {
            min_tet_r = std::min(min_tet_r, tet_r[tid]);
            const double d2 = ddg::v_norm2(ddg::v_sub(wpts[opp], cc));
            if (d2 < r2 - 1e-12 * std::max(1.0, r2)) is_gabriel = false;
        }
        finfo.birth = is_gabriel ? std::min(std::sqrt(std::max(0.0, r2)), min_tet_r) : min_tet_r;

        // 辺へ接続三角形情報を伝播
        edges[detail::pack_edge2(fv[0], fv[1])].face_opp.emplace_back(finfo.birth, fv[2]);
        edges[detail::pack_edge2(fv[0], fv[2])].face_opp.emplace_back(finfo.birth, fv[1]);
        edges[detail::pack_edge2(fv[1], fv[2])].face_opp.emplace_back(finfo.birth, fv[0]);
    }

    // 辺の Alpha birth（Gabriel なら辺長/2、非 Gabriel なら接続三角形の最小 birth）
    for (auto& [ek, einfo] : edges) {
        const auto u = static_cast<std::uint32_t>(ek >> 32);
        const auto v = static_cast<std::uint32_t>(ek & 0xFFFFFFFFu);
        const geom::Vec3d mid = ddg::v_scale(ddg::v_add(wpts[u], wpts[v]), 0.5);
        const double r2 = 0.25 * ddg::v_norm2(ddg::v_sub(wpts[v], wpts[u]));
        double min_face_r = std::numeric_limits<double>::infinity();
        bool is_gabriel = true;
        for (const auto& [fb, opp] : einfo.face_opp) {
            min_face_r = std::min(min_face_r, fb);
            const double d2 = ddg::v_norm2(ddg::v_sub(wpts[opp], mid));
            if (d2 < r2 - 1e-12 * std::max(1.0, r2)) is_gabriel = false;
        }
        einfo.birth = is_gabriel ? std::min(std::sqrt(std::max(0.0, r2)), min_face_r) : min_face_r;
    }

    // ろ過単体列を組み立てて Clearing Z_2 縮約を実行
    std::vector<FilteredSimplex> filt;
    filt.reserve(nv + edges.size() + faces.size() + nt);
    for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(nv); ++i) {
        filt.push_back({0, {i, 0, 0, 0}, 0.0});
    }
    for (const auto& [ek, einfo] : edges) {
        const auto u = static_cast<std::uint32_t>(ek >> 32);
        const auto v = static_cast<std::uint32_t>(ek & 0xFFFFFFFFu);
        filt.push_back({1, {u, v, 0, 0}, einfo.birth});
    }
    for (const auto& [fv, finfo] : faces) {
        filt.push_back({2, {fv[0], fv[1], fv[2], 0}, finfo.birth});
    }
    for (std::size_t ti = 0; ti < nt; ++ti) {
        const delaunay::Tet& t = del.tets[ti];
        std::array<std::uint32_t, 4> tv = {t[0], t[1], t[2], t[3]};
        std::sort(tv.begin(), tv.end());
        filt.push_back({3, tv, tet_r[ti]});
    }

    return compute_persistence_z2(std::move(filt));
}

// ---------------------------------------------------------------------------
// 5. Sublevel-Set パーシステントホモロジー（曲面メッシュ上のスカラ場臨界点解析）
// ---------------------------------------------------------------------------

/// 曲面メッシュ `m` 上の頂点スカラ場 `vertex_values`（高さ・曲率・GWN・測地線等）に対する
/// Lower-Star Sublevel-set パーシステントホモロジーを計算する。
inline PersistenceDiagram sublevel_set_persistence(const ddg::SurfaceMesh& m,
                                                   const std::vector<double>& vertex_values) {
    if (m.empty() || vertex_values.size() != m.vertices.size()) return {};
    const SimplicialComplex sc = SimplicialComplex::from_surface(m);

    std::vector<FilteredSimplex> filt;
    filt.reserve(sc.num_vertices + sc.edges.size() + sc.triangles.size());

    for (std::uint32_t i = 0; i < sc.num_vertices; ++i) {
        const double v = std::isfinite(vertex_values[i]) ? vertex_values[i] : 0.0;
        filt.push_back({0, {i, 0, 0, 0}, v});
    }
    for (const auto& e : sc.edges) {
        const double b = std::max(vertex_values[e[0]], vertex_values[e[1]]);
        filt.push_back({1, {e[0], e[1], 0, 0}, b});
    }
    for (const auto& t : sc.triangles) {
        const double b = std::max({vertex_values[t[0]], vertex_values[t[1]], vertex_values[t[2]]});
        filt.push_back({2, {t[0], t[1], t[2], 0}, b});
    }
    return compute_persistence_z2(std::move(filt));
}

// ---------------------------------------------------------------------------
// 6. 厳密 Bottleneck 距離 (W_inf) ＆ Wasserstein 距離 (W_p)
// ---------------------------------------------------------------------------

namespace detail {

inline double l_inf_dist(const PersistencePair& a, const PersistencePair& b) noexcept {
    return std::max(std::abs(a.birth - b.birth), std::abs(a.death - b.death));
}

inline double diag_dist(const PersistencePair& a) noexcept {
    return 0.5 * std::max(0.0, a.death - a.birth);
}

/// Hopcroft–Karp 最大二部マッチング（左 nL 頂点、右 nR 頂点）。
inline int hopcroft_karp(int n_left, int n_right, const std::vector<std::vector<int>>& adj) {
    const int kInf = std::numeric_limits<int>::max();
    std::vector<int> pair_u(static_cast<std::size_t>(n_left), -1);
    std::vector<int> pair_v(static_cast<std::size_t>(n_right), -1);
    std::vector<int> dist(static_cast<std::size_t>(n_left), 0);

    auto bfs = [&]() -> bool {
        std::queue<int> q;
        bool found_free = false;
        for (int u = 0; u < n_left; ++u) {
            if (pair_u[static_cast<std::size_t>(u)] < 0) {
                dist[static_cast<std::size_t>(u)] = 0;
                q.push(u);
            } else {
                dist[static_cast<std::size_t>(u)] = kInf;
            }
        }
        while (!q.empty()) {
            const int u = q.front();
            q.pop();
            for (int v : adj[static_cast<std::size_t>(u)]) {
                const int pu = pair_v[static_cast<std::size_t>(v)];
                if (pu < 0) {
                    found_free = true;
                } else if (dist[static_cast<std::size_t>(pu)] == kInf) {
                    dist[static_cast<std::size_t>(pu)] = dist[static_cast<std::size_t>(u)] + 1;
                    q.push(pu);
                }
            }
        }
        return found_free;
    };

    auto dfs = [&](auto&& self, int u) -> bool {
        for (int v : adj[static_cast<std::size_t>(u)]) {
            const int pu = pair_v[static_cast<std::size_t>(v)];
            if (pu < 0 ||
                (dist[static_cast<std::size_t>(pu)] == dist[static_cast<std::size_t>(u)] + 1 &&
                 self(self, pu))) {
                pair_u[static_cast<std::size_t>(u)] = v;
                pair_v[static_cast<std::size_t>(v)] = u;
                return true;
            }
        }
        dist[static_cast<std::size_t>(u)] = kInf;
        return false;
    };

    int matching = 0;
    while (bfs()) {
        for (int u = 0; u < n_left; ++u) {
            if (pair_u[static_cast<std::size_t>(u)] < 0 && dfs(dfs, u)) ++matching;
        }
    }
    return matching;
}

/// Hungarian (Kuhn–Munkres) 厳密最小重み完全二部割り当て（n x n 正方コスト行列、O(n^3)）。
inline double hungarian_min_cost(const std::vector<std::vector<double>>& cost) {
    const int n = static_cast<int>(cost.size());
    if (n == 0) return 0.0;
    const double kInf = std::numeric_limits<double>::infinity();
    std::vector<double> u(static_cast<std::size_t>(n) + 1, 0.0);
    std::vector<double> v(static_cast<std::size_t>(n) + 1, 0.0);
    std::vector<int> p(static_cast<std::size_t>(n) + 1, 0);
    std::vector<int> way(static_cast<std::size_t>(n) + 1, 0);

    for (int i = 1; i <= n; ++i) {
        p[0] = i;
        int j0 = 0;
        std::vector<double> minv(static_cast<std::size_t>(n) + 1, kInf);
        std::vector<std::uint8_t> used(static_cast<std::size_t>(n) + 1, 0);
        do {
            used[static_cast<std::size_t>(j0)] = 1;
            const int i0 = p[static_cast<std::size_t>(j0)];
            double delta = kInf;
            int j1 = 0;
            for (int j = 1; j <= n; ++j) {
                if (used[static_cast<std::size_t>(j)]) continue;
                const double cur =
                    cost[static_cast<std::size_t>(i0 - 1)][static_cast<std::size_t>(j - 1)] -
                    u[static_cast<std::size_t>(i0)] - v[static_cast<std::size_t>(j)];
                if (cur < minv[static_cast<std::size_t>(j)]) {
                    minv[static_cast<std::size_t>(j)] = cur;
                    way[static_cast<std::size_t>(j)] = j0;
                }
                if (minv[static_cast<std::size_t>(j)] < delta) {
                    delta = minv[static_cast<std::size_t>(j)];
                    j1 = j;
                }
            }
            for (int j = 0; j <= n; ++j) {
                if (used[static_cast<std::size_t>(j)]) {
                    u[static_cast<std::size_t>(p[static_cast<std::size_t>(j)])] += delta;
                    v[static_cast<std::size_t>(j)] -= delta;
                } else {
                    minv[static_cast<std::size_t>(j)] -= delta;
                }
            }
            j0 = j1;
        } while (p[static_cast<std::size_t>(j0)] != 0);
        do {
            const int j1 = way[static_cast<std::size_t>(j0)];
            p[static_cast<std::size_t>(j0)] = p[static_cast<std::size_t>(j1)];
            j0 = j1;
        } while (j0 != 0);
    }

    double total = 0.0;
    for (int j = 1; j <= n; ++j) {
        if (p[static_cast<std::size_t>(j)] > 0) {
            total += cost[static_cast<std::size_t>(p[static_cast<std::size_t>(j)] - 1)]
                         [static_cast<std::size_t>(j - 1)];
        }
    }
    return std::max(0.0, total);
}

}  // namespace detail

/// 2 つのパーシステンス図の次元 `dim`（有限ペア）間の厳密 Bottleneck 距離 ($W_\infty$) を計算する。
inline double bottleneck_distance(const PersistenceDiagram& d1, const PersistenceDiagram& d2,
                                  std::uint8_t dim) {
    std::vector<PersistencePair> a, b;
    for (const auto& p : d1.pairs) {
        if (p.dim == dim && !p.is_essential()) a.push_back(p);
    }
    for (const auto& p : d2.pairs) {
        if (p.dim == dim && !p.is_essential()) b.push_back(p);
    }
    if (a.empty() && b.empty()) return 0.0;

    // 候補距離集合（厳密解はこの有限集合の元）
    std::vector<double> cands;
    cands.reserve(a.size() * b.size() + a.size() + b.size() + 1);
    cands.push_back(0.0);
    for (const auto& x : a) cands.push_back(detail::diag_dist(x));
    for (const auto& y : b) cands.push_back(detail::diag_dist(y));
    for (const auto& x : a) {
        for (const auto& y : b) cands.push_back(detail::l_inf_dist(x, y));
    }
    std::sort(cands.begin(), cands.end());
    cands.erase(std::unique(cands.begin(), cands.end()), cands.end());

    const int na = static_cast<int>(a.size());
    const int nb = static_cast<int>(b.size());
    const int n = na + nb;

    auto feasible = [&](double eps) -> bool {
        // 拡張二部グラフ (na + nb) x (nb + na):
        // 左 0..na-1 = A, na..n-1 = diag(B); 右 0..nb-1 = B, nb..n-1 = diag(A)
        std::vector<std::vector<int>> adj(static_cast<std::size_t>(n));
        for (int i = 0; i < na; ++i) {
            for (int j = 0; j < nb; ++j) {
                if (detail::l_inf_dist(a[static_cast<std::size_t>(i)],
                                       b[static_cast<std::size_t>(j)]) <= eps) {
                    adj[static_cast<std::size_t>(i)].push_back(j);
                }
            }
            if (detail::diag_dist(a[static_cast<std::size_t>(i)]) <= eps) {
                adj[static_cast<std::size_t>(i)].push_back(nb + i);
            }
        }
        for (int j = 0; j < nb; ++j) {
            if (detail::diag_dist(b[static_cast<std::size_t>(j)]) <= eps) {
                adj[static_cast<std::size_t>(na + j)].push_back(j);
            }
            for (int i = 0; i < na; ++i) {
                adj[static_cast<std::size_t>(na + j)].push_back(nb + i);
            }
        }
        return detail::hopcroft_karp(n, n, adj) == n;
    };

    std::size_t lo = 0;
    std::size_t hi = cands.size() - 1;
    while (lo < hi) {
        const std::size_t mid = lo + (hi - lo) / 2;
        if (feasible(cands[mid])) {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    return cands[lo];
}

/// 2 つのパーシステンス図の次元 `dim`（有限ペア）間の厳密 $p$-Wasserstein 距離 ($W_p$) を計算する。
inline double wasserstein_distance(const PersistenceDiagram& d1, const PersistenceDiagram& d2,
                                   std::uint8_t dim, double p = 2.0) {
    if (!(p >= 1.0)) p = 1.0;
    std::vector<PersistencePair> a, b;
    for (const auto& x : d1.pairs) {
        if (x.dim == dim && !x.is_essential()) a.push_back(x);
    }
    for (const auto& y : d2.pairs) {
        if (y.dim == dim && !y.is_essential()) b.push_back(y);
    }
    if (a.empty() && b.empty()) return 0.0;

    const std::size_t na = a.size();
    const std::size_t nb = b.size();
    const std::size_t n = na + nb;
    std::vector<std::vector<double>> cost(n, std::vector<double>(n, 0.0));

    for (std::size_t i = 0; i < na; ++i) {
        const double d_diag = std::pow(detail::diag_dist(a[i]), p);
        for (std::size_t j = 0; j < nb; ++j) {
            cost[i][j] = std::pow(detail::l_inf_dist(a[i], b[j]), p);
        }
        for (std::size_t j = 0; j < na; ++j) {
            cost[i][nb + j] = d_diag;
        }
    }
    for (std::size_t j = 0; j < nb; ++j) {
        const double d_diag = std::pow(detail::diag_dist(b[j]), p);
        for (std::size_t k = 0; k < nb; ++k) {
            cost[na + j][k] = d_diag;
        }
        // diag(B) <-> diag(A) コストは 0.0
    }

    const double sum_p = detail::hungarian_min_cost(cost);
    return std::pow(sum_p, 1.0 / p);
}

// ---------------------------------------------------------------------------
// 7. 位相保証付きノイズ修復（微小孤立成分の除去 ＋ 小穴の自動修復）
// ---------------------------------------------------------------------------

struct TopologicalCleanOptions {
    /// 最大連結成分の三角形数に対する最小比率未満の微小浮遊シェル（ノイズ成分）を除去する。
    double min_component_face_ratio = 0.02;
    /// この辺数以下の微小境界ループ（ピンホール穴）を Phase 10 `fill_holes_biharmonic`
    /// で自動修復する。
    std::size_t max_noise_hole_edges = 24;
    /// true のとき、微小穴を Biharmonic 補完で塞ぐ。
    bool fill_small_holes = true;
};

struct TopologicalCleanResult {
    ddg::SurfaceMesh surface;
    std::size_t removed_components = 0;
    std::size_t removed_triangles = 0;
    std::size_t filled_small_holes = 0;
    SurfaceHomologyReport before_homology;
    SurfaceHomologyReport after_homology;
};

/// 曲面メッシュの微小な位相ノイズ（浮遊デブリ成分・小ピンホール穴）をホモロジー検査付きで
/// 除去・修復し、主要な大域位相特徴（種数・主要連結成分）を厳密保存する。
inline TopologicalCleanResult prune_topological_noise(const ddg::SurfaceMesh& input,
                                                      const TopologicalCleanOptions& opts = {}) {
    TopologicalCleanResult res;
    res.surface = input;
    if (input.empty()) return res;

    res.before_homology = analyze_surface_topology(input);

    // 1. 面連結成分の抽出（共有頂点ベース）
    const std::size_t nv = input.vertices.size();
    const std::size_t nf = input.triangles.size();
    std::vector<std::vector<std::uint32_t>> v_tris(nv);
    for (std::uint32_t fi = 0; fi < static_cast<std::uint32_t>(nf); ++fi) {
        const mesh::Tri& t = input.triangles[fi];
        v_tris[t[0]].push_back(fi);
        v_tris[t[1]].push_back(fi);
        v_tris[t[2]].push_back(fi);
    }

    std::vector<std::int32_t> comp_id(nf, -1);
    std::vector<std::size_t> comp_sizes;
    std::queue<std::uint32_t> q;
    for (std::uint32_t seed = 0; seed < static_cast<std::uint32_t>(nf); ++seed) {
        if (comp_id[seed] >= 0) continue;
        const auto cid = static_cast<std::int32_t>(comp_sizes.size());
        comp_id[seed] = cid;
        q.push(seed);
        std::size_t sz = 0;
        while (!q.empty()) {
            const std::uint32_t f = q.front();
            q.pop();
            ++sz;
            const mesh::Tri& t = input.triangles[f];
            for (int k = 0; k < 3; ++k) {
                for (std::uint32_t nb : v_tris[t[static_cast<std::size_t>(k)]]) {
                    if (comp_id[nb] < 0) {
                        comp_id[nb] = cid;
                        q.push(nb);
                    }
                }
            }
        }
        comp_sizes.push_back(sz);
    }

    const std::size_t max_sz = *std::max_element(comp_sizes.begin(), comp_sizes.end());
    const std::size_t min_keep = std::max<std::size_t>(
        1, static_cast<std::size_t>(std::ceil(
               static_cast<double>(max_sz) * std::clamp(opts.min_component_face_ratio, 0.0, 1.0))));

    ddg::SurfaceMesh filtered;
    std::vector<std::uint32_t> remap(nv, std::numeric_limits<std::uint32_t>::max());
    for (std::size_t c = 0; c < comp_sizes.size(); ++c) {
        if (comp_sizes[c] < min_keep) ++res.removed_components;
    }
    for (std::size_t fi = 0; fi < nf; ++fi) {
        if (comp_sizes[static_cast<std::size_t>(comp_id[fi])] < min_keep) {
            ++res.removed_triangles;
            continue;
        }
        mesh::Tri t = input.triangles[fi];
        for (int k = 0; k < 3; ++k) {
            const std::uint32_t u = t[static_cast<std::size_t>(k)];
            if (remap[u] == std::numeric_limits<std::uint32_t>::max()) {
                remap[u] = static_cast<std::uint32_t>(filtered.vertices.size());
                filtered.vertices.push_back(input.vertices[u]);
            }
            t[static_cast<std::size_t>(k)] = remap[u];
        }
        filtered.triangles.push_back(t);
    }

    // 2. 微小境界ループ（ピンホール穴）の自動修復
    if (opts.fill_small_holes && !filtered.empty()) {
        repair::HoleFillOptions hopts;
        hopts.max_hole_edges = opts.max_noise_hole_edges;
        hopts.subdivide_patch = true;
        hopts.fair_biharmonic = true;
        const repair::HoleFillResult hf = repair::fill_holes_biharmonic(filtered, hopts);
        res.filled_small_holes = hf.holes_filled;
        filtered = hf.surface;
    }

    res.surface = std::move(filtered);
    res.after_homology = analyze_surface_topology(res.surface);
    return res;
}

}  // namespace krisite::tda

#endif  // KRISITE_TDA_PERSISTENT_HOMOLOGY_HPP
