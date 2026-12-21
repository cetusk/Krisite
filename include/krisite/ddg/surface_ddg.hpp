// Krisite — 離散微分幾何（DDG: トポロジー・Cotangent Laplacian・曲率・Heat
// 測地線・調和/重調和補間）（Phase 9B）
//
// Layer 2 (Numerical Backbone):
//   - `SurfaceMesh`（`geom::Vec3d` 頂点 ＋ `mesh::Tri` 三角形、`mesh::TriMesh` からの変換）
//   - `SurfaceTopology`（1-ring 隣接・境界頂点/境界辺・順序付き境界ループ抽出・連結成分・Euler
//   標数・種数）
//   - NaN 安全 `build_cotangent_laplacian`（PSD 対称コタンジェント作用素）＆ `build_mass_matrix`
//     （Barycentric / Meyer et al. 2003 混合 Voronoi 質量行列）
//   - `compute_vertex_normals` / `compute_curvatures`（角度欠損ガウス曲率・平均曲率・主曲率 k1,
//   k2）
//   - `HeatGeodesics`（Crane et al. 2013 Heat Method: `SimplicialLDLT`
//   事前分解による多始点高速測地線距離）
//   - `harmonic_interpolate` / `biharmonic_interpolate`（Phase 10 穴補完・Phase 12 変形の直接基盤）
//
// 品質保証憲章:
//   - 外部依存ゼロ・MIT ライセンス・純 C++20 ヘッダオンリー
//   - 退化/極薄スリバー三角形や孤立頂点でも 0 除算・NaN/Inf を起こさない
#ifndef KRISITE_DDG_SURFACE_DDG_HPP
#define KRISITE_DDG_SURFACE_DDG_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <unordered_map>
#include <utility>
#include <vector>

#include "krisite/geom/quantize.hpp"
#include "krisite/linalg/sparse.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::ddg {

constexpr double kPi = 3.141592653589793238462643383279502884;

// ---------------------------------------------------------------------------
// Vec3d 補助演算
// ---------------------------------------------------------------------------

inline geom::Vec3d v_add(const geom::Vec3d& a, const geom::Vec3d& b) noexcept {
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}
inline geom::Vec3d v_sub(const geom::Vec3d& a, const geom::Vec3d& b) noexcept {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}
inline geom::Vec3d v_scale(const geom::Vec3d& a, double s) noexcept {
    return {a.x * s, a.y * s, a.z * s};
}
inline double v_dot(const geom::Vec3d& a, const geom::Vec3d& b) noexcept {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
inline geom::Vec3d v_cross(const geom::Vec3d& a, const geom::Vec3d& b) noexcept {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double v_norm2(const geom::Vec3d& a) noexcept {
    return v_dot(a, a);
}
inline double v_norm(const geom::Vec3d& a) noexcept {
    return std::sqrt(v_norm2(a));
}
inline geom::Vec3d v_normalize_safe(const geom::Vec3d& a, double eps = 1e-30) noexcept {
    const double n = v_norm(a);
    if (!std::isfinite(n) || n <= eps) return {0.0, 0.0, 0.0};
    return v_scale(a, 1.0 / n);
}

// ---------------------------------------------------------------------------
// SurfaceMesh 表現
// ---------------------------------------------------------------------------

/// 離散微分幾何・連続最適化向けの倍精度三角形サーフェスメッシュ。
struct SurfaceMesh {
    std::vector<geom::Vec3d> vertices;
    std::vector<mesh::Tri> triangles;

    std::size_t num_vertices() const noexcept { return vertices.size(); }
    std::size_t num_triangles() const noexcept { return triangles.size(); }
    bool empty() const noexcept { return vertices.empty() || triangles.empty(); }
};

/// 厳密整数格子メッシュ `mesh::TriMesh` を `GridTransform` 経由で `SurfaceMesh` へ変換する。
inline SurfaceMesh surface_from_trimesh(const mesh::TriMesh& m, const geom::GridTransform& xf) {
    SurfaceMesh out;
    out.vertices.resize(m.vertices.size());
    for (std::size_t i = 0; i < m.vertices.size(); ++i) {
        out.vertices[i] = geom::dequantize(m.vertices[i], xf);
    }
    out.triangles = m.triangles;
    return out;
}

/// 厳密整数格子メッシュ `mesh::TriMesh` を直接 double 座標の `SurfaceMesh` へ変換する。
inline SurfaceMesh surface_from_trimesh(const mesh::TriMesh& m) {
    SurfaceMesh out;
    out.vertices.resize(m.vertices.size());
    for (std::size_t i = 0; i < m.vertices.size(); ++i) {
        out.vertices[i] = {static_cast<double>(m.vertices[i].x),
                           static_cast<double>(m.vertices[i].y),
                           static_cast<double>(m.vertices[i].z)};
    }
    out.triangles = m.triangles;
    return out;
}

// ---------------------------------------------------------------------------
// SurfaceTopology: 隣接・1-ring・境界ループ・位相不変量
// ---------------------------------------------------------------------------

struct UndirectedEdge {
    std::uint32_t v0 = 0;
    std::uint32_t v1 = 0;
    std::uint32_t incident_count = 0;
    bool is_boundary() const noexcept { return incident_count == 1; }
    bool is_manifold() const noexcept { return incident_count == 1 || incident_count == 2; }
};

struct SurfaceTopology {
    std::size_t num_vertices = 0;
    std::size_t num_edges = 0;
    std::size_t num_faces = 0;
    std::size_t num_components = 0;
    std::size_t boundary_edges = 0;
    std::size_t non_manifold_edges = 0;
    std::int64_t euler_characteristic = 0;
    /// 閉じた多様体（単一または複数成分）の合計種数（境界ありまたは非多様体なら -1）。
    std::int64_t genus = -1;
    bool is_edge_manifold = true;
    bool is_closed = true;

    std::vector<std::vector<std::uint32_t>> vertex_neighbors;
    std::vector<std::vector<std::uint32_t>> vertex_triangles;
    std::vector<std::uint8_t> is_boundary_vertex;
    std::vector<UndirectedEdge> edges;
    /// 向き付き境界辺を辿って抽出した境界ループ（各ループは頂点添字列）。
    std::vector<std::vector<std::uint32_t>> boundary_loops;
};

/// 任意の三角形メッシュから決定論的に `SurfaceTopology` を構築する。
inline SurfaceTopology build_topology(const SurfaceMesh& m) {
    SurfaceTopology topo;
    const std::size_t nv = m.vertices.size();
    const std::size_t nf = m.triangles.size();
    topo.num_vertices = nv;
    topo.num_faces = nf;
    topo.vertex_neighbors.resize(nv);
    topo.vertex_triangles.resize(nv);
    topo.is_boundary_vertex.assign(nv, 0);

    auto pack_edge = [](std::uint32_t a, std::uint32_t b) noexcept -> std::uint64_t {
        if (a > b) std::swap(a, b);
        return (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint64_t>(b);
    };
    auto pack_dir_edge = [](std::uint32_t a, std::uint32_t b) noexcept -> std::uint64_t {
        return (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint64_t>(b);
    };

    (void)pack_edge;
    struct RawEdge {
        std::uint64_t ukey;
        std::uint32_t u;
        std::uint32_t v;
    };
    std::vector<RawEdge> raw_edges;
    raw_edges.reserve(nf * 3u);

    for (std::uint32_t fi = 0; fi < static_cast<std::uint32_t>(nf); ++fi) {
        const mesh::Tri& t = m.triangles[fi];
        if (t[0] >= nv || t[1] >= nv || t[2] >= nv) continue;
        for (int k = 0; k < 3; ++k) {
            const std::uint32_t u = t[static_cast<std::size_t>(k)];
            const std::uint32_t v = t[static_cast<std::size_t>((k + 1) % 3)];
            topo.vertex_triangles[u].push_back(fi);
            if (u != v) {
                const std::uint32_t a = (u < v) ? u : v;
                const std::uint32_t b = (u < v) ? v : u;
                raw_edges.push_back(
                    {(static_cast<std::uint64_t>(a) << 32u) | static_cast<std::uint64_t>(b), u, v});
            }
        }
    }

    // 1 回のフラットソートで無向辺集計・1-ring 隣接構築・境界有向辺抽出を同時完了（ハッシュゼロ！）
    std::sort(raw_edges.begin(), raw_edges.end(),
              [](const RawEdge& a, const RawEdge& b) { return a.ukey < b.ukey; });

    std::vector<std::pair<std::uint32_t, std::uint32_t>> bnd_dir_edges;
    topo.edges.reserve(nf * 3u / 2u + 8u);
    for (std::size_t i = 0; i < raw_edges.size();) {
        const std::uint64_t key = raw_edges[i].ukey;
        std::size_t j = i + 1u;
        while (j < raw_edges.size() && raw_edges[j].ukey == key) ++j;
        const auto cnt = static_cast<std::uint32_t>(j - i);
        const auto v0 = static_cast<std::uint32_t>(key >> 32u);
        const auto v1 = static_cast<std::uint32_t>(key & 0xFFFFFFFFu);
        topo.edges.push_back({v0, v1, cnt});
        topo.vertex_neighbors[v0].push_back(v1);
        topo.vertex_neighbors[v1].push_back(v0);
        if (cnt == 1) {
            ++topo.boundary_edges;
            topo.is_boundary_vertex[v0] = 1;
            topo.is_boundary_vertex[v1] = 1;
            bnd_dir_edges.emplace_back(raw_edges[i].u, raw_edges[i].v);
        } else if (cnt > 2) {
            ++topo.non_manifold_edges;
            topo.is_edge_manifold = false;
        }
        i = j;
    }
    for (auto& nbrs : topo.vertex_neighbors) {
        std::sort(nbrs.begin(), nbrs.end());
    }
    topo.num_edges = topo.edges.size();
    topo.is_closed = (topo.boundary_edges == 0) && (nf > 0);

    // 境界ループ抽出（閉メッシュ時はマップ確保ゼロ！）
    std::unordered_map<std::uint32_t, std::vector<std::uint32_t>> bnd_next;
    std::sort(bnd_dir_edges.begin(), bnd_dir_edges.end());
    for (const auto& [u, v] : bnd_dir_edges) {
        bnd_next[u].push_back(v);
    }
    std::unordered_map<std::uint64_t, bool> used_bnd;
    used_bnd.reserve(bnd_dir_edges.size() * 2 + 8);
    for (const auto& [u0, v0] : bnd_dir_edges) {
        const std::uint64_t start_key = pack_dir_edge(u0, v0);
        if (used_bnd[start_key]) continue;
        std::vector<std::uint32_t> loop;
        loop.push_back(u0);
        used_bnd[start_key] = true;
        std::uint32_t cur = v0;
        const std::size_t max_steps = bnd_dir_edges.size() + 1;
        for (std::size_t step = 0; step < max_steps && cur != u0; ++step) {
            loop.push_back(cur);
            auto it = bnd_next.find(cur);
            if (it == bnd_next.end()) break;
            bool advanced = false;
            for (std::uint32_t nxt : it->second) {
                const std::uint64_t ek = pack_dir_edge(cur, nxt);
                if (!used_bnd[ek]) {
                    used_bnd[ek] = true;
                    cur = nxt;
                    advanced = true;
                    break;
                }
            }
            if (!advanced) break;
        }
        topo.boundary_loops.push_back(std::move(loop));
    }

    // 連結成分数（面を持つ頂点のみカウント、全孤立なら 0）
    std::vector<std::uint8_t> seen(nv, 0);
    std::vector<std::uint32_t> q;
    std::size_t active_vertices = 0;
    for (std::size_t v = 0; v < nv; ++v) {
        if (!topo.vertex_triangles[v].empty()) ++active_vertices;
    }
    for (std::size_t seed = 0; seed < nv; ++seed) {
        if (seen[seed] || topo.vertex_triangles[seed].empty()) continue;
        ++topo.num_components;
        q.clear();
        q.push_back(static_cast<std::uint32_t>(seed));
        seen[seed] = 1;
        for (std::size_t head = 0; head < q.size(); ++head) {
            const std::uint32_t u = q[head];
            for (std::uint32_t nb : topo.vertex_neighbors[u]) {
                if (!seen[nb]) {
                    seen[nb] = 1;
                    q.push_back(nb);
                }
            }
        }
    }

    topo.euler_characteristic = static_cast<std::int64_t>(active_vertices) -
                                static_cast<std::int64_t>(topo.num_edges) +
                                static_cast<std::int64_t>(topo.num_faces);
    if (topo.is_edge_manifold && topo.is_closed) {
        const std::int64_t two_g =
            2 * static_cast<std::int64_t>(topo.num_components) - topo.euler_characteristic;
        if (two_g >= 0 && (two_g % 2) == 0) {
            topo.genus = two_g / 2;
        }
    }
    return topo;
}

// ---------------------------------------------------------------------------
// Cotangent Laplacian & 質量行列（NaN 安全）
// ---------------------------------------------------------------------------

struct CotangentOptions {
    /// 極薄スリバー三角形による cot 発散を抑えるクランプ上限。
    double max_abs_cot = 1e6;
    /// true にすると負のコタンジェント重みを 0 にクランプし M-行列（厳格最大値原理）を保証する。
    bool clamp_negative_weights = false;
};

enum class MassType : std::uint8_t {
    Barycentric = 0,
    MixedVoronoi = 1,
};

namespace detail {

/// 頂点 a における角度 $\angle(b - a, c - a)$ の $\cot\theta$ を NaN 安全に計算する。
inline double safe_cotangent(const geom::Vec3d& a, const geom::Vec3d& b, const geom::Vec3d& c,
                             double max_abs_cot) noexcept {
    const geom::Vec3d u = v_sub(b, a);
    const geom::Vec3d v = v_sub(c, a);
    const double d = v_dot(u, v);
    const double cr = v_norm(v_cross(u, v));
    if (!std::isfinite(d) || !std::isfinite(cr) || cr <= 1e-30) {
        return 0.0;
    }
    const double cot_val = d / cr;
    if (!std::isfinite(cot_val)) return 0.0;
    return std::clamp(cot_val, -max_abs_cot, max_abs_cot);
}

/// 頂点 a における内角 $\angle(b - a, c - a) \in [0, \pi]$ を NaN 安全に計算する。
inline double safe_angle(const geom::Vec3d& a, const geom::Vec3d& b,
                         const geom::Vec3d& c) noexcept {
    const geom::Vec3d u = v_sub(b, a);
    const geom::Vec3d v = v_sub(c, a);
    const double cr = v_norm(v_cross(u, v));
    const double d = v_dot(u, v);
    if (!std::isfinite(cr) || !std::isfinite(d) || (cr == 0.0 && d == 0.0)) return 0.0;
    return std::atan2(cr, d);
}

}  // namespace detail

/// 対称半正定値 Cotangent Laplacian $L$ を構築する。
///
/// 規約: 非対角 $L_{ij} = -\frac{1}{2}(\cot\alpha_{ij} + \cot\beta_{ij})$、
/// 対角 $L_{ii} = -\sum_{j \neq i} L_{ij}$。
/// すべての行和が 0（定数ベクトル $\mathbf{1}$ が厳密に核 $L \mathbf{1} = \mathbf{0}$ に属す）
/// かつエネルギー $u^T L u = \frac{1}{2} \sum_{(i,j)} w_{ij} (u_i - u_j)^2$ を表す。
inline linalg::CsrMatrix build_cotangent_laplacian(const SurfaceMesh& m,
                                                   const CotangentOptions& opts = {}) {
    const auto nv = static_cast<std::int32_t>(m.vertices.size());
    if (nv <= 0) return {};

    std::vector<linalg::Triplet> trips;
    trips.reserve(m.triangles.size() * 12);

    for (const mesh::Tri& t : m.triangles) {
        if (t[0] >= m.vertices.size() || t[1] >= m.vertices.size() || t[2] >= m.vertices.size()) {
            continue;
        }
        const auto i = static_cast<std::int32_t>(t[0]);
        const auto j = static_cast<std::int32_t>(t[1]);
        const auto k = static_cast<std::int32_t>(t[2]);
        const geom::Vec3d& pi = m.vertices[t[0]];
        const geom::Vec3d& pj = m.vertices[t[1]];
        const geom::Vec3d& pk = m.vertices[t[2]];

        auto add_edge = [&](std::int32_t u, std::int32_t v, double cot_opp) {
            double w = 0.5 * cot_opp;
            if (opts.clamp_negative_weights && w < 0.0) w = 0.0;
            if (w == 0.0 || !std::isfinite(w)) return;
            trips.push_back({u, u, w});
            trips.push_back({v, v, w});
            trips.push_back({u, v, -w});
            trips.push_back({v, u, -w});
        };

        add_edge(j, k, detail::safe_cotangent(pi, pj, pk, opts.max_abs_cot));
        add_edge(k, i, detail::safe_cotangent(pj, pk, pi, opts.max_abs_cot));
        add_edge(i, j, detail::safe_cotangent(pk, pi, pj, opts.max_abs_cot));
    }

    return linalg::CsrMatrix::from_triplets(nv, nv, trips, 0.0);
}

/// 対角集中質量ベクトル $M$（Barycentric または Meyer et al. 2003 混合 Voronoi 面積）を構築する。
///
/// すべての成分は正の下限 `min_area` で保護され、孤立頂点や退化三角形でも $M^{-1}$ が安全。
inline std::vector<double> build_mass_vector(const SurfaceMesh& m,
                                             MassType type = MassType::MixedVoronoi,
                                             double min_area = 1e-18) {
    const std::size_t nv = m.vertices.size();
    std::vector<double> mass(nv, 0.0);

    for (const mesh::Tri& t : m.triangles) {
        if (t[0] >= nv || t[1] >= nv || t[2] >= nv) continue;
        const geom::Vec3d& p0 = m.vertices[t[0]];
        const geom::Vec3d& p1 = m.vertices[t[1]];
        const geom::Vec3d& p2 = m.vertices[t[2]];

        const geom::Vec3d e01 = v_sub(p1, p0);
        const geom::Vec3d e12 = v_sub(p2, p1);
        const geom::Vec3d e20 = v_sub(p0, p2);
        const double area = 0.5 * v_norm(v_cross(e01, v_scale(e20, -1.0)));
        if (!std::isfinite(area) || area <= 0.0) continue;

        if (type == MassType::Barycentric) {
            const double third = area / 3.0;
            mass[t[0]] += third;
            mass[t[1]] += third;
            mass[t[2]] += third;
            continue;
        }

        // Mixed Voronoi (Meyer et al. 2003)
        const double d0 = v_dot(e01, v_scale(e20, -1.0));  // (p1-p0).(p2-p0)
        const double d1 = v_dot(e12, v_scale(e01, -1.0));  // (p2-p1).(p0-p1)
        const double d2 = v_dot(e20, v_scale(e12, -1.0));  // (p0-p2).(p1-p2)
        if (d0 < 0.0) {
            mass[t[0]] += 0.5 * area;
            mass[t[1]] += 0.25 * area;
            mass[t[2]] += 0.25 * area;
        } else if (d1 < 0.0) {
            mass[t[1]] += 0.5 * area;
            mass[t[2]] += 0.25 * area;
            mass[t[0]] += 0.25 * area;
        } else if (d2 < 0.0) {
            mass[t[2]] += 0.5 * area;
            mass[t[0]] += 0.25 * area;
            mass[t[1]] += 0.25 * area;
        } else {
            // 鋭角 / 直角三角形: 正確な Voronoi セル面積
            const double cot0 = detail::safe_cotangent(p0, p1, p2, 1e6);
            const double cot1 = detail::safe_cotangent(p1, p2, p0, 1e6);
            const double cot2 = detail::safe_cotangent(p2, p0, p1, 1e6);
            const double l01_sq = v_norm2(e01);
            const double l12_sq = v_norm2(e12);
            const double l20_sq = v_norm2(e20);
            mass[t[0]] += 0.125 * (l01_sq * cot2 + l20_sq * cot1);
            mass[t[1]] += 0.125 * (l12_sq * cot0 + l01_sq * cot2);
            mass[t[2]] += 0.125 * (l20_sq * cot1 + l12_sq * cot0);
        }
    }

    for (double& a : mass) {
        if (!std::isfinite(a) || a < min_area) a = min_area;
    }
    return mass;
}

inline linalg::CsrMatrix build_mass_matrix(const SurfaceMesh& m,
                                           MassType type = MassType::MixedVoronoi,
                                           double min_area = 1e-18) {
    return linalg::CsrMatrix::diagonal(build_mass_vector(m, type, min_area));
}

// ---------------------------------------------------------------------------
// 頂点法線・離散曲率（ガウス / 平均 / 主曲率）
// ---------------------------------------------------------------------------

/// 面積重み付き単位頂点法線（NaN 安全）。
inline std::vector<geom::Vec3d> compute_vertex_normals(const SurfaceMesh& m) {
    const std::size_t nv = m.vertices.size();
    std::vector<geom::Vec3d> normals(nv, {0.0, 0.0, 0.0});
    for (const mesh::Tri& t : m.triangles) {
        if (t[0] >= nv || t[1] >= nv || t[2] >= nv) continue;
        const geom::Vec3d e1 = v_sub(m.vertices[t[1]], m.vertices[t[0]]);
        const geom::Vec3d e2 = v_sub(m.vertices[t[2]], m.vertices[t[0]]);
        const geom::Vec3d fn = v_cross(e1, e2);  // 長さ = 2 * 面積
        normals[t[0]] = v_add(normals[t[0]], fn);
        normals[t[1]] = v_add(normals[t[1]], fn);
        normals[t[2]] = v_add(normals[t[2]], fn);
    }
    for (geom::Vec3d& n : normals) {
        n = v_normalize_safe(n);
    }
    return normals;
}

struct CurvatureReport {
    /// 頂点ごとの積分ガウス曲率（角度欠損: 内部点 $2\pi - \sum\theta$、境界点 $\pi -
    /// \sum\theta$）。 閉じた多様体上では離散 Gauss–Bonnet 定理 $\sum_v K_v = 2\pi \chi$
    /// が成立する。
    std::vector<double> angle_defect;
    /// 点ごとのガウス曲率 $K_v^{\text{pt}} = K_v / M_v$。
    std::vector<double> gaussian;
    /// 符号付き平均曲率 $H_v$（外向き凸球半径 $R$ で $H \approx +1/R$）。
    std::vector<double> mean;
    /// 主曲率 $k_1 \ge k_2$。
    std::vector<double> k1;
    std::vector<double> k2;
    /// 離散 Gauss–Bonnet 総和 $\sum_v K_v$。
    double total_angle_defect = 0.0;
};

/// 離散ガウス曲率（角度欠損）・符号付き平均曲率（Cotangent Laplacian）・主曲率を計算する。
inline CurvatureReport compute_curvatures(const SurfaceMesh& m) {
    CurvatureReport rep;
    const std::size_t nv = m.vertices.size();
    rep.angle_defect.assign(nv, 0.0);
    rep.gaussian.assign(nv, 0.0);
    rep.mean.assign(nv, 0.0);
    rep.k1.assign(nv, 0.0);
    rep.k2.assign(nv, 0.0);
    if (m.empty()) return rep;

    const SurfaceTopology topo = build_topology(m);
    const std::vector<double> mass = build_mass_vector(m, MassType::MixedVoronoi);
    const std::vector<geom::Vec3d> normals = compute_vertex_normals(m);
    const linalg::CsrMatrix lap = build_cotangent_laplacian(m);

    // 1. 角度和の集計
    std::vector<double> angle_sum(nv, 0.0);
    for (const mesh::Tri& t : m.triangles) {
        if (t[0] >= nv || t[1] >= nv || t[2] >= nv) continue;
        const geom::Vec3d& p0 = m.vertices[t[0]];
        const geom::Vec3d& p1 = m.vertices[t[1]];
        const geom::Vec3d& p2 = m.vertices[t[2]];
        angle_sum[t[0]] += detail::safe_angle(p0, p1, p2);
        angle_sum[t[1]] += detail::safe_angle(p1, p2, p0);
        angle_sum[t[2]] += detail::safe_angle(p2, p0, p1);
    }

    double total_defect = 0.0;
    for (std::size_t v = 0; v < nv; ++v) {
        if (topo.vertex_triangles[v].empty()) continue;
        const double target = topo.is_boundary_vertex[v] ? kPi : (2.0 * kPi);
        const double defect = target - angle_sum[v];
        rep.angle_defect[v] = defect;
        rep.gaussian[v] = defect / mass[v];
        total_defect += defect;
    }
    rep.total_angle_defect = total_defect;

    // 2. 平均曲率法線 (L x)_v / (2 M_v)（外向き凸曲面で Lx は外向き法線と同方向 → H > 0）
    std::vector<double> vx(nv), vy(nv), vz(nv);
    for (std::size_t v = 0; v < nv; ++v) {
        vx[v] = m.vertices[v].x;
        vy[v] = m.vertices[v].y;
        vz[v] = m.vertices[v].z;
    }
    std::vector<double> lx, ly, lz;
    linalg::spmv(lap, vx, lx);
    linalg::spmv(lap, vy, ly);
    linalg::spmv(lap, vz, lz);

    for (std::size_t v = 0; v < nv; ++v) {
        const geom::Vec3d hn = {lx[v] / (2.0 * mass[v]), ly[v] / (2.0 * mass[v]),
                                lz[v] / (2.0 * mass[v])};
        const double h_mag = v_norm(hn);
        const double sgn = (v_dot(hn, normals[v]) >= 0.0) ? 1.0 : -1.0;
        const double h = sgn * h_mag;
        rep.mean[v] = h;
        const double disc = std::max(0.0, h * h - rep.gaussian[v]);
        const double sq = std::sqrt(disc);
        rep.k1[v] = h + sq;
        rep.k2[v] = h - sq;
    }
    return rep;
}

// ---------------------------------------------------------------------------
// Heat Method 測地線距離（Crane et al. 2013）
// ---------------------------------------------------------------------------

/// Heat Method による多始点高速測地線距離ソルバ。
///
/// `precompute()` で熱拡散行列 $(M + t L)$ と Poisson 行列 $L$ を一度だけ `SimplicialLDLT`
/// 分解し、以後は任意の始点集合に対して $O(\text{nnz}(L))$ で測地線距離場を即時計算できる。
class HeatGeodesics {
public:
    /// 熱拡散行列 $(M + t L)$ と Poisson 行列 $L$ を事前分解する。
    bool precompute(const SurfaceMesh& m, double time_scale = 1.0) {
        ready_ = false;
        mesh_ = m;
        if (m.empty()) return false;

        // 平均辺長 h の算出
        double sum_len = 0.0;
        std::size_t count = 0;
        for (const mesh::Tri& t : m.triangles) {
            if (t[0] >= m.vertices.size() || t[1] >= m.vertices.size() ||
                t[2] >= m.vertices.size()) {
                continue;
            }
            sum_len += v_norm(v_sub(m.vertices[t[1]], m.vertices[t[0]]));
            sum_len += v_norm(v_sub(m.vertices[t[2]], m.vertices[t[1]]));
            sum_len += v_norm(v_sub(m.vertices[t[0]], m.vertices[t[2]]));
            count += 3;
        }
        const double h = (count > 0) ? (sum_len / static_cast<double>(count)) : 1.0;
        const double t_step = std::max(time_scale * h * h, 1e-18);

        lap_ = build_cotangent_laplacian(m);
        const linalg::CsrMatrix mass = build_mass_matrix(m, MassType::MixedVoronoi);
        const linalg::CsrMatrix heat_mat = linalg::CsrMatrix::add(mass, 1.0, lap_, t_step);

        linalg::LdltOptions opts;
        opts.use_rcm = true;
        opts.regularize_if_singular = true;
        opts.enforce_spd = true;

        if (heat_solver_.compute(heat_mat, opts) == linalg::FactorizationStatus::InvalidInput ||
            !heat_solver_.is_factored()) {
            return false;
        }
        // Poisson 行列 L は連結成分ごとに定数核を持つため、極小対角シフトで正定値化して分解する
        const double diag_max = [&] {
            double mx = 0.0;
            for (double d : lap_.diag()) mx = std::max(mx, std::abs(d));
            return (mx > 0.0) ? mx : 1.0;
        }();
        const linalg::CsrMatrix lap_reg = linalg::CsrMatrix::add(
            lap_, 1.0, linalg::CsrMatrix::identity(lap_.rows), 1e-11 * diag_max);
        if (poisson_solver_.compute(lap_reg, opts) == linalg::FactorizationStatus::InvalidInput ||
            !poisson_solver_.is_factored()) {
            return false;
        }

        // 各三角形の静的勾配・発散基底ベクトル h_k = 0.5 * (n_hat × e_opp) を事前キャッシュ
        const std::size_t nv = m.vertices.size();
        tri_grads_.clear();
        tri_grads_.reserve(m.triangles.size());
        for (const mesh::Tri& t : m.triangles) {
            if (t[0] >= nv || t[1] >= nv || t[2] >= nv) continue;
            const geom::Vec3d& p0 = m.vertices[t[0]];
            const geom::Vec3d& p1 = m.vertices[t[1]];
            const geom::Vec3d& p2 = m.vertices[t[2]];
            const geom::Vec3d e01 = v_sub(p1, p0);
            const geom::Vec3d e12 = v_sub(p2, p1);
            const geom::Vec3d e20 = v_sub(p0, p2);
            const geom::Vec3d n_raw = v_cross(e01, v_sub(p2, p0));
            const double two_area = v_norm(n_raw);
            if (!std::isfinite(two_area) || two_area <= 1e-30) continue;
            const geom::Vec3d n_half = v_scale(n_raw, 0.5 / two_area);
            const geom::Vec3d h0 = v_cross(n_half, e12);
            const geom::Vec3d h1 = v_cross(n_half, e20);
            const geom::Vec3d h2 = v_cross(n_half, e01);
            tri_grads_.push_back(
                {t[0], t[1], t[2], h0.x, h0.y, h0.z, h1.x, h1.y, h1.z, h2.x, h2.y, h2.z});
        }

        ready_ = true;
        return true;
    }

    /// 任意の始点頂点集合からの近似測地線距離 $\phi_v \ge 0$ を計算する。
    std::vector<double> compute_distance(const std::vector<std::int32_t>& source_vertices) const {
        const std::size_t nv = mesh_.vertices.size();
        std::vector<double> dist(nv, 0.0);
        if (!ready_ || source_vertices.empty()) return dist;

        // Step 1: 短時間熱拡散 (M + t L) u = u_0（バッファ再利用）
        std::vector<double> rhs(nv, 0.0);
        bool any_valid = false;
        for (std::int32_t s : source_vertices) {
            if (s >= 0 && static_cast<std::size_t>(s) < nv) {
                rhs[static_cast<std::size_t>(s)] = 1.0;
                any_valid = true;
            }
        }
        if (!any_valid) return dist;

        std::vector<double> u(nv, 0.0);
        std::vector<double> z_buf(nv, 0.0);
        heat_solver_.solve_into(rhs.data(), u.data(), z_buf);

        // Step 2 & 3: 事前計算済み h_k を用いて正規化勾配と変分発散を一括集計
        std::fill(rhs.begin(), rhs.end(), 0.0);
        double* rhs_p = rhs.data();
        const double* u_p = u.data();
        for (const TriGrad& tg : tri_grads_) {
            const double u0 = u_p[tg.v0];
            const double u1 = u_p[tg.v1];
            const double u2 = u_p[tg.v2];
            const double gx = tg.h0x * u0 + tg.h1x * u1 + tg.h2x * u2;
            const double gy = tg.h0y * u0 + tg.h1y * u1 + tg.h2y * u2;
            const double gz = tg.h0z * u0 + tg.h1z * u1 + tg.h2z * u2;
            const double g2 = gx * gx + gy * gy + gz * gz;
            if (!(g2 > 1e-60) || !std::isfinite(g2)) continue;
            const double inv_n = -1.0 / std::sqrt(g2);
            const double xx = gx * inv_n;
            const double xy = gy * inv_n;
            const double xz = gz * inv_n;
            rhs_p[tg.v0] += xx * tg.h0x + xy * tg.h0y + xz * tg.h0z;
            rhs_p[tg.v1] += xx * tg.h1x + xy * tg.h1y + xz * tg.h1z;
            rhs_p[tg.v2] += xx * tg.h2x + xy * tg.h2y + xz * tg.h2z;
        }

        // Step 4: Poisson 方程式 L phi = rhs を解き、始点での値を 0 にシフト
        poisson_solver_.solve_into(rhs.data(), dist.data(), z_buf);
        double min_src = std::numeric_limits<double>::infinity();
        for (std::int32_t s : source_vertices) {
            if (s >= 0 && static_cast<std::size_t>(s) < nv) {
                min_src = std::min(min_src, dist[static_cast<std::size_t>(s)]);
            }
        }
        if (std::isfinite(min_src)) {
            for (double& d : dist) {
                d -= min_src;
                if (d < 0.0 || !std::isfinite(d)) d = 0.0;
            }
        }
        return dist;
    }

    bool ready() const noexcept { return ready_; }

private:
    struct TriGrad {
        std::uint32_t v0, v1, v2;
        double h0x, h0y, h0z;
        double h1x, h1y, h1z;
        double h2x, h2y, h2z;
    };

    SurfaceMesh mesh_;
    linalg::CsrMatrix lap_;
    linalg::SimplicialLDLT heat_solver_;
    linalg::SimplicialLDLT poisson_solver_;
    std::vector<TriGrad> tri_grads_;
    bool ready_ = false;
};

// ---------------------------------------------------------------------------
// 調和補間（Harmonic）＆ 重調和補間（Biharmonic）
// ---------------------------------------------------------------------------

/// スカラ場の調和補間: $L u = 0$ subject to $u_i = \text{fixed\_vals}[i]$（`is_fixed[i] != 0`）。
inline std::vector<double> harmonic_interpolate(const SurfaceMesh& m,
                                                const std::vector<std::uint8_t>& is_fixed,
                                                const std::vector<double>& fixed_vals,
                                                const CotangentOptions& opts = {}) {
    const std::size_t nv = m.vertices.size();
    if (nv == 0 || is_fixed.size() != nv || fixed_vals.size() != nv) return {};
    const linalg::CsrMatrix lap = build_cotangent_laplacian(m, opts);
    std::vector<double> rhs(nv, 0.0);
    const linalg::CsrMatrix sys =
        linalg::CsrMatrix::apply_dirichlet_symmetric(lap, is_fixed, fixed_vals, rhs);
    linalg::SimplicialLDLT solver;
    solver.compute(sys);
    return solver.solve(rhs);
}

/// スカラ場の重調和補間（$C^1$ 滑らか）:
/// $L M^{-1} L u = 0$ subject to $u_i = \text{fixed\_vals}[i]$（`is_fixed[i] != 0`）。
inline std::vector<double> biharmonic_interpolate(const SurfaceMesh& m,
                                                  const std::vector<std::uint8_t>& is_fixed,
                                                  const std::vector<double>& fixed_vals,
                                                  const CotangentOptions& opts = {}) {
    const std::size_t nv = m.vertices.size();
    if (nv == 0 || is_fixed.size() != nv || fixed_vals.size() != nv) return {};
    const linalg::CsrMatrix lap = build_cotangent_laplacian(m, opts);
    const std::vector<double> mass = build_mass_vector(m, MassType::MixedVoronoi);
    std::vector<double> inv_mass(nv, 1.0);
    for (std::size_t i = 0; i < nv; ++i) inv_mass[i] = 1.0 / mass[i];
    const linalg::CsrMatrix m_inv = linalg::CsrMatrix::diagonal(inv_mass);
    const linalg::CsrMatrix bih =
        linalg::CsrMatrix::multiply(lap, linalg::CsrMatrix::multiply(m_inv, lap));

    std::vector<double> rhs(nv, 0.0);
    const linalg::CsrMatrix sys =
        linalg::CsrMatrix::apply_dirichlet_symmetric(bih, is_fixed, fixed_vals, rhs);
    linalg::SimplicialLDLT solver;
    solver.compute(sys);
    return solver.solve(rhs);
}

}  // namespace krisite::ddg

#endif  // KRISITE_DDG_SURFACE_DDG_HPP
