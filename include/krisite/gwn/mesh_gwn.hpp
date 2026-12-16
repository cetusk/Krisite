// Krisite — 三角メッシュ向け階層的一般化巻き数（MeshGwn、Phase 8 / v0.4.0）
//
// 開曲面・微小欠損・自己交差を含む任意の三角メッシュに対し、
// - eval_exact(): Van Oosterom & Strackee 立体角和による O(F) 厳密評価
// - eval():       空間 BVH + 2 次多重極展開（Barill et al. 2018）による O(log F) 高速評価
// - eval_batch(): 永続 ThreadPool による決定的並列評価（t=1 == t=N）
// を提供する。Phase 3 の整数 WNV（閉メッシュ向け厳密処理）とは独立。
#ifndef KRISITE_GWN_MESH_GWN_HPP
#define KRISITE_GWN_MESH_GWN_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

#include "krisite/csg/to_mesh.hpp"
#include "krisite/geom/quantize.hpp"
#include "krisite/gwn/solid_angle.hpp"
#include "krisite/mesh/tri_mesh.hpp"
#include "krisite/par/parallel_for.hpp"

namespace krisite::gwn {

class MeshGwn {
public:
    MeshGwn() = default;

    MeshGwn(std::vector<geom::Vec3d> vertices, std::vector<mesh::Tri> triangles,
            std::size_t leaf_size = 16)
        : vertices_(std::move(vertices)),
          triangles_(std::move(triangles)),
          leaf_size_(leaf_size > 0 ? leaf_size : 16) {
        build();
    }

    static MeshGwn from_tri_mesh(const mesh::TriMesh& m, std::size_t leaf_size = 16) {
        std::vector<geom::Vec3d> vs;
        vs.reserve(m.vertices.size());
        for (const geom::IPoint& p : m.vertices) {
            vs.push_back(
                {static_cast<double>(p.x), static_cast<double>(p.y), static_cast<double>(p.z)});
        }
        return MeshGwn(std::move(vs), m.triangles, leaf_size);
    }

    static MeshGwn from_soup_mesh(const csg::SoupMesh& m, std::size_t leaf_size = 16) {
        std::vector<geom::Vec3d> vs;
        vs.reserve(m.vertices.size());
        for (const geom::HPointD& h : m.vertices) vs.push_back(geom::to_double3(h));
        return MeshGwn(std::move(vs), m.triangles, leaf_size);
    }

    bool empty() const noexcept { return triangles_.empty(); }
    std::size_t triangle_count() const noexcept { return triangles_.size(); }
    std::size_t node_count() const noexcept { return nodes_.size(); }

    /// O(F) 直接立体角和による基準評価（開曲面・欠損メッシュでも厳密な調和関数）。
    double eval_exact(const geom::Vec3d& q) const noexcept {
        double sum = 0.0;
        for (const mesh::Tri& t : triangles_) {
            sum += triangle_winding_number(vertices_[t[0]], vertices_[t[1]], vertices_[t[2]], q);
        }
        return sum;
    }

    /// 階層的 2 次多重極展開（Barnes–Hut 分離係数 beta、既定 2.0）による高速評価。
    /// beta <= 0 を指定した場合は厳密評価へフォールバックする。
    double eval(const geom::Vec3d& q, double beta = 2.0) const noexcept {
        if (nodes_.empty()) return 0.0;
        if (!(beta > 0.0)) return eval_exact(q);
        const double beta2 = beta * beta;

        double sum = 0.0;
        std::uint32_t stack[128];
        std::size_t sp = 0;
        stack[sp++] = 0;
        while (sp > 0) {
            const Node& nd = nodes_[stack[--sp]];
            if (nd.is_leaf()) {
                for (std::uint32_t k = nd.begin; k < nd.end; ++k) {
                    const mesh::Tri& t = triangles_[order_[k]];
                    sum += triangle_winding_number(vertices_[t[0]], vertices_[t[1]],
                                                   vertices_[t[2]], q);
                }
                continue;
            }
            const double dx = nd.moments.p_tilde.x - q.x;
            const double dy = nd.moments.p_tilde.y - q.y;
            const double dz = nd.moments.p_tilde.z - q.z;
            const double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 > beta2 * nd.r_max2) {
                sum += multipole_winding_number(nd.moments, q);
            } else {
                if (nd.right != kNoNode) stack[sp++] = nd.right;
                if (nd.left != kNoNode) stack[sp++] = nd.left;
            }
        }
        return sum;
    }

    /// GWN 閾値（標準 0.5）による内外判定。開曲面・欠損メッシュでも連続的に判定可能。
    bool is_inside(const geom::Vec3d& q, double threshold = 0.5, double beta = 2.0) const noexcept {
        return eval(q, beta) > threshold;
    }

    /// クエリ点列に対する一括評価（threads > 1 で永続 ThreadPool による決定的並列実行）。
    std::vector<double> eval_batch(const std::vector<geom::Vec3d>& queries, double beta = 2.0,
                                   unsigned threads = 1) const {
        const std::size_t n = queries.size();
        std::vector<double> out(n, 0.0);
        if (n == 0 || nodes_.empty()) return out;
        if (threads <= 1 || n < 256) {
            for (std::size_t i = 0; i < n; ++i) out[i] = eval(queries[i], beta);
            return out;
        }
        par::parallel_for(n, threads,
                          [&](std::size_t i, unsigned) { out[i] = eval(queries[i], beta); });
        return out;
    }

private:
    static constexpr std::uint32_t kNoNode = static_cast<std::uint32_t>(-1);

    struct TriInfo {
        geom::Vec3d centroid{};
        geom::Vec3d area_normal{};  ///< A_i * n_i = 0.5 * (b-a) x (c-a)
        double area = 0.0;
        double cov[6] = {};  ///< (1/12) sum_j (v_j - centroid)(v_j - centroid)^T
    };

    struct Node {
        std::uint32_t left = kNoNode;
        std::uint32_t right = kNoNode;
        std::uint32_t begin = 0;
        std::uint32_t end = 0;
        MultipoleMoments moments{};
        double r_max2 = 0.0;
        bool is_leaf() const noexcept { return left == kNoNode && right == kNoNode; }
    };

    void build() {
        const std::size_t nt = triangles_.size();
        nodes_.clear();
        order_.resize(nt);
        if (nt == 0) return;

        std::iota(order_.begin(), order_.end(), std::uint32_t{0});
        std::vector<TriInfo> info(nt);
        for (std::size_t i = 0; i < nt; ++i) {
            const mesh::Tri& t = triangles_[i];
            const geom::Vec3d& a = vertices_[t[0]];
            const geom::Vec3d& b = vertices_[t[1]];
            const geom::Vec3d& c = vertices_[t[2]];
            const double ux = b.x - a.x, uy = b.y - a.y, uz = b.z - a.z;
            const double vx = c.x - a.x, vy = c.y - a.y, vz = c.z - a.z;
            const double nx = 0.5 * (uy * vz - uz * vy);
            const double ny = 0.5 * (uz * vx - ux * vz);
            const double nz = 0.5 * (ux * vy - uy * vx);
            const geom::Vec3d cen{(a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0,
                                  (a.z + b.z + c.z) / 3.0};
            info[i].centroid = cen;
            info[i].area_normal = {nx, ny, nz};
            info[i].area = std::sqrt(nx * nx + ny * ny + nz * nz);
            const geom::Vec3d vs[3] = {a, b, c};
            for (int j = 0; j < 3; ++j) {
                const double ex = vs[j].x - cen.x;
                const double ey = vs[j].y - cen.y;
                const double ez = vs[j].z - cen.z;
                info[i].cov[0] += ex * ex;
                info[i].cov[1] += ey * ey;
                info[i].cov[2] += ez * ez;
                info[i].cov[3] += ex * ey;
                info[i].cov[4] += ex * ez;
                info[i].cov[5] += ey * ez;
            }
            for (int k = 0; k < 6; ++k) info[i].cov[k] *= (1.0 / 12.0);
        }

        nodes_.reserve(2 * nt / std::max<std::size_t>(1, leaf_size_) + 4);
        build_node(0, static_cast<std::uint32_t>(nt), info);
    }

    std::uint32_t build_node(std::uint32_t begin, std::uint32_t end,
                             const std::vector<TriInfo>& info) {
        const auto id = static_cast<std::uint32_t>(nodes_.size());
        nodes_.emplace_back();

        double total_area = 0.0;
        geom::Vec3d p_acc{0.0, 0.0, 0.0};
        geom::Vec3d n_acc{0.0, 0.0, 0.0};
        geom::Vec3d cmin{std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::infinity()};
        geom::Vec3d cmax{-std::numeric_limits<double>::infinity(),
                         -std::numeric_limits<double>::infinity(),
                         -std::numeric_limits<double>::infinity()};
        for (std::uint32_t k = begin; k < end; ++k) {
            const TriInfo& ti = info[order_[k]];
            total_area += ti.area;
            p_acc.x += ti.area * ti.centroid.x;
            p_acc.y += ti.area * ti.centroid.y;
            p_acc.z += ti.area * ti.centroid.z;
            n_acc.x += ti.area_normal.x;
            n_acc.y += ti.area_normal.y;
            n_acc.z += ti.area_normal.z;
            cmin.x = std::min(cmin.x, ti.centroid.x);
            cmin.y = std::min(cmin.y, ti.centroid.y);
            cmin.z = std::min(cmin.z, ti.centroid.z);
            cmax.x = std::max(cmax.x, ti.centroid.x);
            cmax.y = std::max(cmax.y, ti.centroid.y);
            cmax.z = std::max(cmax.z, ti.centroid.z);
        }

        MultipoleMoments mom{};
        if (total_area > 0.0) {
            mom.p_tilde = {p_acc.x / total_area, p_acc.y / total_area, p_acc.z / total_area};
        } else {
            mom.p_tilde = {0.5 * (cmin.x + cmax.x), 0.5 * (cmin.y + cmax.y),
                           0.5 * (cmin.z + cmax.z)};
        }
        mom.n_tilde = n_acc;

        double r_max2 = 0.0;
        for (std::uint32_t k = begin; k < end; ++k) {
            const std::uint32_t idx = order_[k];
            const TriInfo& ti = info[idx];
            const geom::Vec3d delta{ti.centroid.x - mom.p_tilde.x, ti.centroid.y - mom.p_tilde.y,
                                    ti.centroid.z - mom.p_tilde.z};
            const double m_sym[6] = {
                delta.x * delta.x + ti.cov[0], delta.y * delta.y + ti.cov[1],
                delta.z * delta.z + ti.cov[2], delta.x * delta.y + ti.cov[3],
                delta.x * delta.z + ti.cov[4], delta.y * delta.z + ti.cov[5],
            };
            mom.add_element(ti.area_normal, delta, m_sym);

            const mesh::Tri& t = triangles_[idx];
            for (int vi = 0; vi < 3; ++vi) {
                const geom::Vec3d& vp = vertices_[t[vi]];
                const double rx = vp.x - mom.p_tilde.x;
                const double ry = vp.y - mom.p_tilde.y;
                const double rz = vp.z - mom.p_tilde.z;
                r_max2 = std::max(r_max2, rx * rx + ry * ry + rz * rz);
            }
        }

        nodes_[id].begin = begin;
        nodes_[id].end = end;
        nodes_[id].moments = mom;
        nodes_[id].r_max2 = r_max2;

        const std::uint32_t count = end - begin;
        if (count <= leaf_size_) return id;

        const double ex = cmax.x - cmin.x;
        const double ey = cmax.y - cmin.y;
        const double ez = cmax.z - cmin.z;
        const int axis = (ex >= ey && ex >= ez) ? 0 : (ey >= ez ? 1 : 2);
        const std::uint32_t mid = begin + count / 2;
        std::nth_element(order_.begin() + static_cast<std::ptrdiff_t>(begin),
                         order_.begin() + static_cast<std::ptrdiff_t>(mid),
                         order_.begin() + static_cast<std::ptrdiff_t>(end),
                         [&](std::uint32_t ia, std::uint32_t ib) {
                             const geom::Vec3d& ca = info[ia].centroid;
                             const geom::Vec3d& cb = info[ib].centroid;
                             const double va = (axis == 0) ? ca.x : (axis == 1 ? ca.y : ca.z);
                             const double vb = (axis == 0) ? cb.x : (axis == 1 ? cb.y : cb.z);
                             return (va != vb) ? (va < vb) : (ia < ib);
                         });

        const std::uint32_t l_id = build_node(begin, mid, info);
        const std::uint32_t r_id = build_node(mid, end, info);
        nodes_[id].left = l_id;
        nodes_[id].right = r_id;
        return id;
    }

    std::vector<geom::Vec3d> vertices_;
    std::vector<mesh::Tri> triangles_;
    std::size_t leaf_size_ = 16;
    std::vector<std::uint32_t> order_;
    std::vector<Node> nodes_;
};

}  // namespace krisite::gwn

#endif  // KRISITE_GWN_MESH_GWN_HPP
