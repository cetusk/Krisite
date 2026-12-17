// Krisite — 点群からのサーフェス再構成（Phase 10）
//
// Layer 2 (Exact-Certified Surface Reconstruction):
//   - 法線なし点群の向き付き法線推定（PCA 最小固有ベクトル ＋ Hoppe MST 伝播 ＋ GWN 外向き検証）
//   - Kuhn 6-四面体 Marching Tetrahedra (MT6) による曖昧性ゼロ・水密 2-多様体等値面抽出（`MF=1`
//   保証）
//   - Phase 8 `PointCloudGwn` / `MeshGwn` 直結の GWN 面再構成（並列決定性 `t=1 == t=N`）
//   - Phase 9A 厳密 3D Delaunay 直結の 3D Alpha Shapes 再構成（退化・共球入力に完全耐性）
//
// 品質保証憲章:
//   - 外部依存ゼロ・MIT ライセンス・純 C++20 ヘッダオンリー
//   - すべての反復処理に有界上限、ゼロ除算/NaN/退化入力の完全防護
#ifndef KRISITE_RECONSTRUCT_SURFACE_RECONSTRUCT_HPP
#define KRISITE_RECONSTRUCT_SURFACE_RECONSTRUCT_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <queue>
#include <unordered_map>
#include <utility>
#include <vector>

#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/delaunay/delaunay3d.hpp"
#include "krisite/geom/quantize.hpp"
#include "krisite/gwn/mesh_gwn.hpp"
#include "krisite/gwn/point_cloud_gwn.hpp"
#include "krisite/par/thread_pool.hpp"

namespace krisite::reconstruct {

// ---------------------------------------------------------------------------
// 1. 法線なし点群の向き付き法線推定（PCA + MST 伝播 + GWN 外向き検証）
// ---------------------------------------------------------------------------

struct NormalEstimationOptions {
    /// 各点の局所 PCA および Riemannian グラフに用いる近傍点数。
    std::size_t k_neighbors = 12;
    /// true のとき、Phase 8 `PointCloudGwn` を用いて全体の法線向きが外向きかを検証し、
    /// 内向きなら自動反転する。
    bool verify_outward_with_gwn = true;
};

namespace detail {

/// 3x3 対称行列の最小固有値に対応する単位固有ベクトルを Jacobi 回転法（有界 24 スイープ）で求める。
inline geom::Vec3d smallest_eigenvector_sym3(double a00, double a01, double a02, double a11,
                                             double a12, double a22) noexcept {
    double a[3][3] = {{a00, a01, a02}, {a01, a11, a12}, {a02, a12, a22}};
    double v[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};

    for (int sweep = 0; sweep < 24; ++sweep) {
        int p = 0;
        int q = 1;
        double max_off = std::abs(a[0][1]);
        if (std::abs(a[0][2]) > max_off) {
            max_off = std::abs(a[0][2]);
            p = 0;
            q = 2;
        }
        if (std::abs(a[1][2]) > max_off) {
            max_off = std::abs(a[1][2]);
            p = 1;
            q = 2;
        }
        if (max_off <= 1e-15) break;

        const double app = a[p][p];
        const double aqq = a[q][q];
        const double apq = a[p][q];
        const double tau = (aqq - app) / (2.0 * apq);
        const double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                      : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
        const double c = 1.0 / std::sqrt(1.0 + t * t);
        const double s = t * c;

        a[p][p] = app - t * apq;
        a[q][q] = aqq + t * apq;
        a[p][q] = a[q][p] = 0.0;
        for (int r = 0; r < 3; ++r) {
            if (r == p || r == q) continue;
            const double arp = a[r][p];
            const double arq = a[r][q];
            a[r][p] = a[p][r] = c * arp - s * arq;
            a[r][q] = a[q][r] = s * arp + c * arq;
        }
        for (int r = 0; r < 3; ++r) {
            const double vrp = v[r][p];
            const double vrq = v[r][q];
            v[r][p] = c * vrp - s * vrq;
            v[r][q] = s * vrp + c * vrq;
        }
    }

    int min_col = 0;
    if (a[1][1] < a[min_col][min_col]) min_col = 1;
    if (a[2][2] < a[min_col][min_col]) min_col = 2;
    const geom::Vec3d n{v[0][min_col], v[1][min_col], v[2][min_col]};
    const geom::Vec3d u = ddg::v_normalize_safe(n);
    return (ddg::v_norm2(u) > 0.5) ? u : geom::Vec3d{0.0, 0.0, 1.0};
}

/// 決定論的 k-NN 探索（軽量 3D KD-tree による O(N log N) 探索、距離同率時は添字昇順）。
class SimpleKdTree3D {
public:
    explicit SimpleKdTree3D(const std::vector<geom::Vec3d>& pts) : pts_(pts) {
        idx_.resize(pts.size());
        std::iota(idx_.begin(), idx_.end(), 0u);
        if (!pts.empty()) {
            nodes_.reserve(pts.size());
            build(0, pts.size(), 0);
        }
    }

    std::vector<std::uint32_t> knn(const geom::Vec3d& q, std::size_t k) const {
        if (nodes_.empty() || k == 0) return {};
        struct Cand {
            double d2;
            std::uint32_t id;
            bool operator<(const Cand& o) const noexcept {
                if (d2 != o.d2) return d2 < o.d2;
                return id < o.id;
            }
        };
        std::priority_queue<Cand> heap;
        search(0, q, k, heap);
        std::vector<std::uint32_t> out;
        out.reserve(heap.size());
        while (!heap.empty()) {
            out.push_back(heap.top().id);
            heap.pop();
        }
        std::reverse(out.begin(), out.end());
        return out;
    }

private:
    struct Node {
        std::uint32_t pt_id = 0;
        std::uint8_t axis = 0;
        std::int32_t left = -1;
        std::int32_t right = -1;
    };

    static double coord(const geom::Vec3d& p, std::uint8_t ax) noexcept {
        return ax == 0 ? p.x : (ax == 1 ? p.y : p.z);
    }

    std::int32_t build(std::size_t beg, std::size_t end, int depth) {
        if (beg >= end) return -1;
        const auto ax = static_cast<std::uint8_t>(depth % 3);
        const std::size_t mid = beg + (end - beg) / 2;
        std::nth_element(idx_.begin() + static_cast<std::ptrdiff_t>(beg),
                         idx_.begin() + static_cast<std::ptrdiff_t>(mid),
                         idx_.begin() + static_cast<std::ptrdiff_t>(end),
                         [&](std::uint32_t a, std::uint32_t b) {
                             const double ca = coord(pts_[a], ax);
                             const double cb = coord(pts_[b], ax);
                             if (ca != cb) return ca < cb;
                             return a < b;
                         });
        const auto nid = static_cast<std::int32_t>(nodes_.size());
        nodes_.push_back({idx_[mid], ax, -1, -1});
        const std::int32_t l = build(beg, mid, depth + 1);
        const std::int32_t r = build(mid + 1, end, depth + 1);
        nodes_[static_cast<std::size_t>(nid)].left = l;
        nodes_[static_cast<std::size_t>(nid)].right = r;
        return nid;
    }

    template <class Heap>
    void search(std::int32_t nid, const geom::Vec3d& q, std::size_t k, Heap& heap) const {
        if (nid < 0) return;
        const Node& nd = nodes_[static_cast<std::size_t>(nid)];
        const geom::Vec3d& p = pts_[nd.pt_id];
        const double d2 = ddg::v_norm2(ddg::v_sub(p, q));
        if (heap.size() < k) {
            heap.push({d2, nd.pt_id});
        } else if (d2 < heap.top().d2 || (d2 == heap.top().d2 && nd.pt_id < heap.top().id)) {
            heap.pop();
            heap.push({d2, nd.pt_id});
        }
        const double diff = coord(q, nd.axis) - coord(p, nd.axis);
        const std::int32_t first = (diff <= 0.0) ? nd.left : nd.right;
        const std::int32_t second = (diff <= 0.0) ? nd.right : nd.left;
        search(first, q, k, heap);
        if (heap.size() < k || diff * diff <= heap.top().d2) {
            search(second, q, k, heap);
        }
    }

    const std::vector<geom::Vec3d>& pts_;
    std::vector<std::uint32_t> idx_;
    std::vector<Node> nodes_;
};

}  // namespace detail

/// 法線なし 3D 点群から一貫した外向き法線付き点群を推定する。
inline std::vector<gwn::OrientedPoint> estimate_oriented_normals(
    const std::vector<geom::Vec3d>& points, const NormalEstimationOptions& opts = {}) {
    const std::size_t n = points.size();
    std::vector<gwn::OrientedPoint> out(n);
    if (n == 0) return out;
    for (std::size_t i = 0; i < n; ++i) {
        out[i].position = points[i];
        out[i].normal = {0.0, 0.0, 1.0};
        out[i].area = 0.0;
    }
    if (n < 3) return out;

    const std::size_t k =
        std::clamp<std::size_t>(opts.k_neighbors, 3, std::min<std::size_t>(n, 48));
    detail::SimpleKdTree3D kd(points);

    std::vector<std::vector<std::uint32_t>> nbrs(n);
    for (std::size_t i = 0; i < n; ++i) {
        nbrs[i] = kd.knn(points[i], k);
        geom::Vec3d mean{0.0, 0.0, 0.0};
        for (std::uint32_t j : nbrs[i]) mean = ddg::v_add(mean, points[j]);
        mean = ddg::v_scale(mean, 1.0 / static_cast<double>(nbrs[i].size()));

        double c00 = 0, c01 = 0, c02 = 0, c11 = 0, c12 = 0, c22 = 0;
        for (std::uint32_t j : nbrs[i]) {
            const geom::Vec3d d = ddg::v_sub(points[j], mean);
            c00 += d.x * d.x;
            c01 += d.x * d.y;
            c02 += d.x * d.z;
            c11 += d.y * d.y;
            c12 += d.y * d.z;
            c22 += d.z * d.z;
        }
        out[i].normal = detail::smallest_eigenvector_sym3(c00, c01, c02, c11, c12, c22);
    }

    // 対称 k-NN 隣接グラフ構築（Riemannian graph）
    std::vector<std::vector<std::uint32_t>> adj(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::uint32_t j : nbrs[i]) {
            if (j != static_cast<std::uint32_t>(i)) {
                adj[i].push_back(j);
                adj[j].push_back(static_cast<std::uint32_t>(i));
            }
        }
    }
    for (auto& a : adj) {
        std::sort(a.begin(), a.end());
        a.erase(std::unique(a.begin(), a.end()), a.end());
    }

    // Prim MST による法線向き伝播（各連結成分の最大 X 端点を外向き種とする）
    std::vector<std::uint8_t> oriented(n, 0);
    struct Edge {
        double cost;
        std::uint32_t u;
        std::uint32_t v;
        bool operator>(const Edge& o) const noexcept {
            if (cost != o.cost) return cost > o.cost;
            if (u != o.u) return u > o.u;
            return v > o.v;
        }
    };

    for (;;) {
        std::size_t seed = n;
        for (std::size_t i = 0; i < n; ++i) {
            if (oriented[i]) continue;
            if (seed == n || points[i].x > points[seed].x ||
                (points[i].x == points[seed].x && points[i].y > points[seed].y) ||
                (points[i].x == points[seed].x && points[i].y == points[seed].y &&
                 points[i].z > points[seed].z)) {
                seed = i;
            }
        }
        if (seed == n) break;

        if (out[seed].normal.x < 0.0) {
            out[seed].normal = ddg::v_scale(out[seed].normal, -1.0);
        }
        oriented[seed] = 1;

        std::priority_queue<Edge, std::vector<Edge>, std::greater<Edge>> pq;
        for (std::uint32_t nb : adj[seed]) {
            if (!oriented[nb]) {
                const double w = 1.0 - std::abs(ddg::v_dot(out[seed].normal, out[nb].normal));
                pq.push({w, static_cast<std::uint32_t>(seed), nb});
            }
        }
        while (!pq.empty()) {
            const Edge e = pq.top();
            pq.pop();
            if (oriented[e.v]) continue;
            if (ddg::v_dot(out[e.u].normal, out[e.v].normal) < 0.0) {
                out[e.v].normal = ddg::v_scale(out[e.v].normal, -1.0);
            }
            oriented[e.v] = 1;
            for (std::uint32_t nb : adj[e.v]) {
                if (!oriented[nb]) {
                    const double w = 1.0 - std::abs(ddg::v_dot(out[e.v].normal, out[nb].normal));
                    pq.push({w, e.v, nb});
                }
            }
        }
    }

    // GWN 外向き一貫性チェック（全体が内向きなら一括反転）
    if (opts.verify_outward_with_gwn && n >= 8) {
        const gwn::PointCloudGwn pcg(out, 16, std::min<std::size_t>(8, n - 1));
        geom::Vec3d centroid{0.0, 0.0, 0.0};
        for (const auto& p : points) centroid = ddg::v_add(centroid, p);
        centroid = ddg::v_scale(centroid, 1.0 / static_cast<double>(n));

        // 点群の重心および各点から法線逆向きへ微小オフセットした点の GWN 符号を多数決
        double sum_signed = pcg.eval(centroid, 2.0);
        const std::size_t step = std::max<std::size_t>(1, n / 16);
        double min_nn_r = 0.0;
        for (std::size_t i = 0; i < n; i += step) {
            const double r = (nbrs[i].size() >= 2)
                                 ? ddg::v_norm(ddg::v_sub(points[nbrs[i][1]], points[i]))
                                 : 0.05;
            min_nn_r = std::max(r, 1e-4);
            const geom::Vec3d q_in = ddg::v_sub(points[i], ddg::v_scale(out[i].normal, min_nn_r));
            const geom::Vec3d q_out = ddg::v_add(points[i], ddg::v_scale(out[i].normal, min_nn_r));
            sum_signed += (pcg.eval(q_in, 2.0) - pcg.eval(q_out, 2.0));
        }
        if (sum_signed < 0.0) {
            for (auto& op : out) op.normal = ddg::v_scale(op.normal, -1.0);
        }
    }
    return out;
}

// ---------------------------------------------------------------------------
// 2. Kuhn 6-四面体 Marching Tetrahedra (MT6): 曖昧性ゼロ・MF=1 保証等値面抽出
// ---------------------------------------------------------------------------

struct IsosurfaceGridSpec {
    geom::Vec3d bmin{0.0, 0.0, 0.0};
    geom::Vec3d bmax{1.0, 1.0, 1.0};
    /// X/Y/Z 方向のボクセル解像度（各軸 >= 2、外周 1 層を自動で外部パディング）。
    std::int32_t nx = 32;
    std::int32_t ny = 32;
    std::int32_t nz = 32;
    /// 等値面しきい値（`field >= iso` を内部とみなす）。
    double iso = 0.5;
    /// 境界パディング比率（バウンディングボックス最大辺長に対する余裕）。
    double pad_ratio = 0.15;
};

/// 任意のスカラー場配列 `values`（サイズ `(nx+1)*(ny+1)*(nz+1)`、X 優先）から、
/// Kuhn 6-四面体分割（MT6）により**位相的曖昧性ゼロ・水密 2-多様体 (`MF=1`)** の
/// 等値面メッシュを抽出する。
///
/// 外周境界層の全格子点が `val < iso` となるよう自動クランプすることで、
/// 任意の入力場でも開境界や非多様体辺を一切生じさせない。
inline ddg::SurfaceMesh extract_isosurface_mt6(const IsosurfaceGridSpec& spec,
                                               std::vector<double> values) {
    ddg::SurfaceMesh out;
    const std::int32_t nx = std::max<std::int32_t>(2, spec.nx);
    const std::int32_t ny = std::max<std::int32_t>(2, spec.ny);
    const std::int32_t nz = std::max<std::int32_t>(2, spec.nz);
    const std::int32_t gx = nx + 1;
    const std::int32_t gy = ny + 1;
    const std::int32_t gz = nz + 1;
    const std::size_t total =
        static_cast<std::size_t>(gx) * static_cast<std::size_t>(gy) * static_cast<std::size_t>(gz);
    if (values.size() != total) return out;

    auto gid = [gx, gy](std::int32_t ix, std::int32_t iy, std::int32_t iz) noexcept -> std::size_t {
        return (static_cast<std::size_t>(iz) * static_cast<std::size_t>(gy) +
                static_cast<std::size_t>(iy)) *
                   static_cast<std::size_t>(gx) +
               static_cast<std::size_t>(ix);
    };

    // 外周境界層は厳密に外部（iso - 1.0）にして閉曲面 MF=1 を数学的に保証する
    for (std::int32_t iz = 0; iz < gz; ++iz) {
        for (std::int32_t iy = 0; iy < gy; ++iy) {
            for (std::int32_t ix = 0; ix < gx; ++ix) {
                const std::size_t id = gid(ix, iy, iz);
                if (!std::isfinite(values[id]) || ix == 0 || ix == nx || iy == 0 || iy == ny ||
                    iz == 0 || iz == nz) {
                    values[id] = spec.iso - 1.0;
                }
            }
        }
    }

    const double dx = (spec.bmax.x - spec.bmin.x) / static_cast<double>(nx);
    const double dy = (spec.bmax.y - spec.bmin.y) / static_cast<double>(ny);
    const double dz = (spec.bmax.z - spec.bmin.z) / static_cast<double>(nz);

    auto gpos = [&](std::size_t id) noexcept -> geom::Vec3d {
        const std::size_t ix = id % static_cast<std::size_t>(gx);
        const std::size_t rem = id / static_cast<std::size_t>(gx);
        const std::size_t iy = rem % static_cast<std::size_t>(gy);
        const std::size_t iz = rem / static_cast<std::size_t>(gy);
        return {spec.bmin.x + static_cast<double>(ix) * dx,
                spec.bmin.y + static_cast<double>(iy) * dy,
                spec.bmin.z + static_cast<double>(iz) * dz};
    };

    std::unordered_map<std::uint64_t, std::uint32_t> edge_vert;
    edge_vert.reserve(total / 2 + 64);

    auto interp_edge = [&](std::size_t u, std::size_t v) -> std::uint32_t {
        std::size_t a = u;
        std::size_t b = v;
        if (a > b) std::swap(a, b);
        const std::uint64_t key =
            (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint64_t>(b);
        auto it = edge_vert.find(key);
        if (it != edge_vert.end()) return it->second;

        const double fa = values[a] - spec.iso;
        const double fb = values[b] - spec.iso;
        const double denom = fa - fb;
        double t = (std::abs(denom) > 1e-30) ? (fa / denom) : 0.5;
        // 格子点と完全重複して面積 0 三角形になるのを防ぐ
        t = std::clamp(t, 1e-4, 1.0 - 1e-4);
        const geom::Vec3d pa = gpos(a);
        const geom::Vec3d pb = gpos(b);
        const geom::Vec3d p{pa.x + t * (pb.x - pa.x), pa.y + t * (pb.y - pa.y),
                            pa.z + t * (pb.z - pa.z)};
        const auto vid = static_cast<std::uint32_t>(out.vertices.size());
        out.vertices.push_back(p);
        edge_vert.emplace(key, vid);
        return vid;
    };

    // 正体積（det(v1-v0, v2-v0, v3-v0) > 0）かつ全面対角線整合の Kuhn 6 四面体
    static constexpr std::array<std::array<int, 4>, 6> kKuhnTets = {{
        {0, 1, 3, 7},
        {0, 1, 7, 5},
        {0, 2, 6, 7},
        {0, 2, 7, 3},
        {0, 4, 5, 7},
        {0, 4, 7, 6},
    }};

    auto emit_tet = [&](std::array<std::size_t, 4> tv) {
        std::uint8_t mask = 0;
        for (int k = 0; k < 4; ++k) {
            if (values[tv[static_cast<std::size_t>(k)]] >= spec.iso) {
                mask |= static_cast<std::uint8_t>(1u << k);
            }
        }
        if (mask == 0 || mask == 15) return;

        // 偶置換のみで内側/外側を分離した向き付き配列を作る
        // 元の tv は det(tv1-tv0, tv2-tv0, tv3-tv0) > 0
        auto emit_one_in = [&](int i0, int i1, int i2, int i3, bool flip) {
            // (i0, i1, i2, i3) が元の正の向きになるよう flip で調整
            const std::uint32_t p01 =
                interp_edge(tv[static_cast<std::size_t>(i0)], tv[static_cast<std::size_t>(i1)]);
            const std::uint32_t p02 =
                interp_edge(tv[static_cast<std::size_t>(i0)], tv[static_cast<std::size_t>(i2)]);
            const std::uint32_t p03 =
                interp_edge(tv[static_cast<std::size_t>(i0)], tv[static_cast<std::size_t>(i3)]);
            if (!flip) {
                out.triangles.push_back({p01, p02, p03});
            } else {
                out.triangles.push_back({p01, p03, p02});
            }
        };
        auto emit_two_in = [&](int a, int b, int c, int d) {
            // 仮定: (a, b, c, d) は正の向き（元の偶置換）
            const std::uint32_t pac =
                interp_edge(tv[static_cast<std::size_t>(a)], tv[static_cast<std::size_t>(c)]);
            const std::uint32_t pad =
                interp_edge(tv[static_cast<std::size_t>(a)], tv[static_cast<std::size_t>(d)]);
            const std::uint32_t pbd =
                interp_edge(tv[static_cast<std::size_t>(b)], tv[static_cast<std::size_t>(d)]);
            const std::uint32_t pbc =
                interp_edge(tv[static_cast<std::size_t>(b)], tv[static_cast<std::size_t>(c)]);
            out.triangles.push_back({pac, pad, pbd});
            out.triangles.push_back({pac, pbd, pbc});
        };

        // 各マスク（1..14）は正の向き偶置換で直接分岐
        switch (mask) {
            case 0x1:
                emit_one_in(0, 1, 2, 3, false);
                break;  // (0,1,2,3) even
            case 0x2:
                emit_one_in(1, 0, 3, 2, false);
                break;  // (1,0,3,2) even
            case 0x4:
                emit_one_in(2, 0, 1, 3, false);
                break;  // (2,0,1,3) even
            case 0x8:
                emit_one_in(3, 0, 2, 1, false);
                break;  // (3,0,2,1) even
            case 0xE:
                emit_one_in(0, 1, 2, 3, true);
                break;  // 0 out
            case 0xD:
                emit_one_in(1, 0, 3, 2, true);
                break;  // 1 out
            case 0xB:
                emit_one_in(2, 0, 1, 3, true);
                break;  // 2 out
            case 0x7:
                emit_one_in(3, 0, 2, 1, true);
                break;  // 3 out
            case 0x3:
                emit_two_in(0, 1, 2, 3);
                break;  // (0,1,2,3) even
            case 0x5:
                emit_two_in(0, 2, 3, 1);
                break;  // (0,2,3,1) even
            case 0x9:
                emit_two_in(0, 3, 1, 2);
                break;  // (0,3,1,2) even
            case 0x6:
                emit_two_in(1, 2, 0, 3);
                break;  // (1,2,0,3) even
            case 0xA:
                emit_two_in(1, 3, 2, 0);
                break;  // (1,3,2,0) even
            case 0xC:
                emit_two_in(2, 3, 0, 1);
                break;  // (2,3,0,1) even
            default:
                break;
        }
    };

    for (std::int32_t iz = 0; iz < nz; ++iz) {
        for (std::int32_t iy = 0; iy < ny; ++iy) {
            for (std::int32_t ix = 0; ix < nx; ++ix) {
                const std::array<std::size_t, 8> c = {
                    gid(ix, iy, iz),         gid(ix + 1, iy, iz),         gid(ix, iy + 1, iz),
                    gid(ix + 1, iy + 1, iz), gid(ix, iy, iz + 1),         gid(ix + 1, iy, iz + 1),
                    gid(ix, iy + 1, iz + 1), gid(ix + 1, iy + 1, iz + 1),
                };
                for (const auto& kt : kKuhnTets) {
                    emit_tet(
                        {c[static_cast<std::size_t>(kt[0])], c[static_cast<std::size_t>(kt[1])],
                         c[static_cast<std::size_t>(kt[2])], c[static_cast<std::size_t>(kt[3])]});
                }
            }
        }
    }
    return out;
}

// ---------------------------------------------------------------------------
// 3. GWN 点群サーフェス再構成（Phase 8 PointCloudGwn 直結）
// ---------------------------------------------------------------------------

struct GwnReconstructOptions {
    /// 最大軸の格子解像度（ボクセル数）。
    std::int32_t resolution = 32;
    /// 等値面しきい値（既定 0.5）。
    double iso = 0.5;
    /// GWN 多重極展開パラメータ $\beta$（既定 2.0、0 以下で厳密和）。
    double gwn_beta = 2.0;
    /// 境界パディング比率（バウンディングボックス最大辺長比）。
    double pad_ratio = 0.18;
    /// 並列評価スレッド数（1 で逐次、並列時も t=1 == t=N 完全決定性）。
    unsigned threads = 1;
};

/// 向き付き点群から Phase 8 `PointCloudGwn` + MT6 により水密 2-多様体曲面を再構成する。
inline ddg::SurfaceMesh reconstruct_point_cloud_gwn(
    const std::vector<gwn::OrientedPoint>& oriented_points,
    const GwnReconstructOptions& opts = {}) {
    if (oriented_points.size() < 4) return {};

    geom::Vec3d bmin{std::numeric_limits<double>::infinity(),
                     std::numeric_limits<double>::infinity(),
                     std::numeric_limits<double>::infinity()};
    geom::Vec3d bmax{-std::numeric_limits<double>::infinity(),
                     -std::numeric_limits<double>::infinity(),
                     -std::numeric_limits<double>::infinity()};
    for (const auto& op : oriented_points) {
        bmin.x = std::min(bmin.x, op.position.x);
        bmin.y = std::min(bmin.y, op.position.y);
        bmin.z = std::min(bmin.z, op.position.z);
        bmax.x = std::max(bmax.x, op.position.x);
        bmax.y = std::max(bmax.y, op.position.y);
        bmax.z = std::max(bmax.z, op.position.z);
    }
    const double max_ext = std::max({bmax.x - bmin.x, bmax.y - bmin.y, bmax.z - bmin.z, 1e-6});
    const double pad = max_ext * std::max(0.05, opts.pad_ratio);
    bmin = {bmin.x - pad, bmin.y - pad, bmin.z - pad};
    bmax = {bmax.x + pad, bmax.y + pad, bmax.z + pad};

    const std::int32_t res = std::clamp<std::int32_t>(opts.resolution, 6, 160);
    const double h =
        std::max({bmax.x - bmin.x, bmax.y - bmin.y, bmax.z - bmin.z}) / static_cast<double>(res);

    IsosurfaceGridSpec spec;
    spec.bmin = bmin;
    spec.bmax = bmax;
    spec.nx =
        std::max<std::int32_t>(4, static_cast<std::int32_t>(std::ceil((bmax.x - bmin.x) / h)));
    spec.ny =
        std::max<std::int32_t>(4, static_cast<std::int32_t>(std::ceil((bmax.y - bmin.y) / h)));
    spec.nz =
        std::max<std::int32_t>(4, static_cast<std::int32_t>(std::ceil((bmax.z - bmin.z) / h)));
    spec.iso = opts.iso;

    const std::int32_t gx = spec.nx + 1;
    const std::int32_t gy = spec.ny + 1;
    const std::int32_t gz = spec.nz + 1;
    const double dx = (spec.bmax.x - spec.bmin.x) / static_cast<double>(spec.nx);
    const double dy = (spec.bmax.y - spec.bmin.y) / static_cast<double>(spec.ny);
    const double dz = (spec.bmax.z - spec.bmin.z) / static_cast<double>(spec.nz);

    const std::size_t total =
        static_cast<std::size_t>(gx) * static_cast<std::size_t>(gy) * static_cast<std::size_t>(gz);
    std::vector<geom::Vec3d> queries;
    queries.reserve(total);
    for (std::int32_t iz = 0; iz < gz; ++iz) {
        for (std::int32_t iy = 0; iy < gy; ++iy) {
            for (std::int32_t ix = 0; ix < gx; ++ix) {
                queries.push_back({spec.bmin.x + static_cast<double>(ix) * dx,
                                   spec.bmin.y + static_cast<double>(iy) * dy,
                                   spec.bmin.z + static_cast<double>(iz) * dz});
            }
        }
    }

    const gwn::PointCloudGwn pcg(oriented_points, 16,
                                 std::min<std::size_t>(8, oriented_points.size() - 1));
    std::vector<double> vals = pcg.eval_batch(queries, opts.gwn_beta, opts.threads);
    return extract_isosurface_mt6(spec, std::move(vals));
}

/// 法線なし点群に対して法線推定 → GWN 水密面再構成を一括実行する。
inline ddg::SurfaceMesh reconstruct_unoriented_point_cloud(
    const std::vector<geom::Vec3d>& points, const NormalEstimationOptions& norm_opts = {},
    const GwnReconstructOptions& rec_opts = {}) {
    const std::vector<gwn::OrientedPoint> oriented = estimate_oriented_normals(points, norm_opts);
    return reconstruct_point_cloud_gwn(oriented, rec_opts);
}

// ---------------------------------------------------------------------------
// 4. 厳密 3D Delaunay ベース Alpha Shapes（Phase 9A 直結・Phase 11 共用）
// ---------------------------------------------------------------------------

struct AlphaShapeResult {
    ddg::SurfaceMesh surface;
    std::size_t total_delaunay_tets = 0;
    std::size_t kept_alpha_tets = 0;
    /// 各四面体の外接球半径の二乗（Phase 11 Alpha Complex ろ過と共用可能）。
    std::vector<double> tet_circumradius_sq;
};

/// 3D 点群に対して Phase 9A 厳密 3D Delaunay を構築し、外接球半径 $R_T \le \alpha$ を満たす
/// 四面体和の外向き境界面（3D Alpha Shape）を抽出する。
inline AlphaShapeResult reconstruct_alpha_shape(const std::vector<geom::Vec3d>& points,
                                                double alpha) {
    AlphaShapeResult res;
    if (points.size() < 4 || !(alpha > 0.0) || !std::isfinite(alpha)) return res;

    const geom::GridTransform xf = geom::GridTransform::from_points(points, 0.85);
    std::vector<geom::IPoint> ipts(points.size());
    for (std::size_t i = 0; i < points.size(); ++i) {
        ipts[i] = geom::quantize(points[i], xf);
    }

    const delaunay::Delaunay3D del = delaunay::delaunay_3d(ipts);
    res.total_delaunay_tets = del.tets.size();
    if (del.degenerate || del.tets.empty()) return res;

    std::vector<geom::Vec3d> world_pts(del.points.size());
    for (std::size_t i = 0; i < del.points.size(); ++i) {
        world_pts[i] = geom::dequantize(del.points[i], xf);
    }

    const double alpha_grid_sq = (alpha / xf.scale) * (alpha / xf.scale);
    const double scale_sq = xf.scale * xf.scale;
    const std::size_t nt = del.tets.size();
    res.tet_circumradius_sq.resize(nt, std::numeric_limits<double>::infinity());
    std::vector<std::uint8_t> keep(nt, 0);

    for (std::size_t ti = 0; ti < nt; ++ti) {
        const double r2_grid = del.circumradius_sq(static_cast<std::uint32_t>(ti));
        res.tet_circumradius_sq[ti] = r2_grid * scale_sq;
        if (std::isfinite(r2_grid) && r2_grid <= alpha_grid_sq) {
            keep[ti] = 1;
            ++res.kept_alpha_tets;
        }
    }

    // Krisite `orient3d(p0,p1,p2,p3) > 0` に対応する外向き CCW 4 面
    static constexpr int kOutFace[4][3] = {{1, 3, 2}, {0, 2, 3}, {0, 3, 1}, {0, 1, 2}};
    std::vector<std::uint32_t> remap(world_pts.size(), delaunay::kNoTet);

    for (std::size_t ti = 0; ti < nt; ++ti) {
        if (!keep[ti]) continue;
        const delaunay::Tet& t = del.tets[ti];
        for (int f = 0; f < 4; ++f) {
            const std::uint32_t nb = del.neighbors[ti][static_cast<std::size_t>(f)];
            if (nb != delaunay::kNoTet && nb < nt && keep[nb]) continue;
            mesh::Tri tri{};
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t u = t[static_cast<std::size_t>(kOutFace[f][k])];
                if (remap[u] == delaunay::kNoTet) {
                    remap[u] = static_cast<std::uint32_t>(res.surface.vertices.size());
                    res.surface.vertices.push_back(world_pts[u]);
                }
                tri[static_cast<std::size_t>(k)] = remap[u];
            }
            res.surface.triangles.push_back(tri);
        }
    }
    return res;
}

}  // namespace krisite::reconstruct

#endif  // KRISITE_RECONSTRUCT_SURFACE_RECONSTRUCT_HPP
