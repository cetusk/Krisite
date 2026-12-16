// Krisite — 法線付き点群向け階層的一般化巻き数（PointCloudGwn、Phase 8 / v0.4.0）
//
// Barill et al. (SIGGRAPH 2018) に基づく法線付き点群の一般化巻き数評価。
// 各点の表面積重み `area` が未指定（<= 0）の場合は、BVH k-NN による局所円盤面積
// A_i = (π r_k^2) / k を自動推定する。
#ifndef KRISITE_GWN_POINT_CLOUD_GWN_HPP
#define KRISITE_GWN_POINT_CLOUD_GWN_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

#include "krisite/geom/quantize.hpp"
#include "krisite/gwn/solid_angle.hpp"
#include "krisite/par/parallel_for.hpp"

namespace krisite::gwn {

/// 法線付き点群の 1 要素。`normal` は外向き単位法線、`area` は局所表面積（未指定なら 0）。
struct OrientedPoint {
    geom::Vec3d position{0.0, 0.0, 0.0};
    geom::Vec3d normal{0.0, 0.0, 1.0};
    double area = 0.0;
};

class PointCloudGwn {
public:
    PointCloudGwn() = default;

    explicit PointCloudGwn(std::vector<OrientedPoint> points, std::size_t leaf_size = 16,
                           std::size_t auto_area_k = 8)
        : points_(std::move(points)), leaf_size_(leaf_size > 0 ? leaf_size : 16) {
        normalize_and_prepare(auto_area_k);
    }

    bool empty() const noexcept { return points_.empty(); }
    std::size_t point_count() const noexcept { return points_.size(); }
    const std::vector<OrientedPoint>& points() const noexcept { return points_; }

    /// O(N) 直接ダイポール和による基準評価。
    double eval_exact(const geom::Vec3d& q) const noexcept {
        double sum = 0.0;
        for (const OrientedPoint& p : points_) {
            sum += point_dipole_winding_number(p.position, p.normal, p.area, q);
        }
        return sum;
    }

    /// 階層的 2 次多重極展開（Barnes–Hut 分離係数 beta、既定 2.0）による高速評価。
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
                    const OrientedPoint& p = points_[order_[k]];
                    sum += point_dipole_winding_number(p.position, p.normal, p.area, q);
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

    bool is_inside(const geom::Vec3d& q, double threshold = 0.5, double beta = 2.0) const noexcept {
        return eval(q, beta) > threshold;
    }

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

    struct Node {
        std::uint32_t left = kNoNode;
        std::uint32_t right = kNoNode;
        std::uint32_t begin = 0;
        std::uint32_t end = 0;
        geom::Vec3d bmin{}, bmax{};
        MultipoleMoments moments{};
        double r_max2 = 0.0;
        bool is_leaf() const noexcept { return left == kNoNode && right == kNoNode; }
    };

    void normalize_and_prepare(std::size_t auto_area_k) {
        if (points_.empty()) return;
        bool need_area = false;
        for (OrientedPoint& p : points_) {
            const double nl = std::sqrt(p.normal.x * p.normal.x + p.normal.y * p.normal.y +
                                        p.normal.z * p.normal.z);
            if (nl > 0.0 && std::isfinite(nl)) {
                p.normal.x /= nl;
                p.normal.y /= nl;
                p.normal.z /= nl;
            } else {
                p.normal = {0.0, 0.0, 0.0};
            }
            if (!(p.area > 0.0)) need_area = true;
        }

        order_.resize(points_.size());
        std::iota(order_.begin(), order_.end(), std::uint32_t{0});
        nodes_.clear();
        nodes_.reserve(2 * points_.size() / std::max<std::size_t>(1, leaf_size_) + 4);
        build_topology(0, static_cast<std::uint32_t>(points_.size()));

        if (need_area && points_.size() >= 2) {
            const std::size_t k =
                std::min<std::size_t>(std::max<std::size_t>(1, auto_area_k), points_.size() - 1);
            constexpr double kPi = 3.14159265358979323846;
            for (std::size_t i = 0; i < points_.size(); ++i) {
                if (points_[i].area > 0.0) continue;
                const double rk2 = kth_neighbor_dist2(i, k);
                points_[i].area = (kPi * rk2) / static_cast<double>(k);
            }
        }
        compute_moments(0);
    }

    std::uint32_t build_topology(std::uint32_t begin, std::uint32_t end) {
        const auto id = static_cast<std::uint32_t>(nodes_.size());
        nodes_.emplace_back();
        geom::Vec3d bmin{std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::infinity()};
        geom::Vec3d bmax{-std::numeric_limits<double>::infinity(),
                         -std::numeric_limits<double>::infinity(),
                         -std::numeric_limits<double>::infinity()};
        for (std::uint32_t k = begin; k < end; ++k) {
            const geom::Vec3d& p = points_[order_[k]].position;
            bmin.x = std::min(bmin.x, p.x);
            bmin.y = std::min(bmin.y, p.y);
            bmin.z = std::min(bmin.z, p.z);
            bmax.x = std::max(bmax.x, p.x);
            bmax.y = std::max(bmax.y, p.y);
            bmax.z = std::max(bmax.z, p.z);
        }
        nodes_[id].begin = begin;
        nodes_[id].end = end;
        nodes_[id].bmin = bmin;
        nodes_[id].bmax = bmax;

        const std::uint32_t count = end - begin;
        if (count <= leaf_size_) return id;

        const double ex = bmax.x - bmin.x;
        const double ey = bmax.y - bmin.y;
        const double ez = bmax.z - bmin.z;
        const int axis = (ex >= ey && ex >= ez) ? 0 : (ey >= ez ? 1 : 2);
        const std::uint32_t mid = begin + count / 2;
        std::nth_element(order_.begin() + static_cast<std::ptrdiff_t>(begin),
                         order_.begin() + static_cast<std::ptrdiff_t>(mid),
                         order_.begin() + static_cast<std::ptrdiff_t>(end),
                         [&](std::uint32_t ia, std::uint32_t ib) {
                             const geom::Vec3d& pa = points_[ia].position;
                             const geom::Vec3d& pb = points_[ib].position;
                             const double va = (axis == 0) ? pa.x : (axis == 1 ? pa.y : pa.z);
                             const double vb = (axis == 0) ? pb.x : (axis == 1 ? pb.y : pb.z);
                             return (va != vb) ? (va < vb) : (ia < ib);
                         });
        const std::uint32_t l_id = build_topology(begin, mid);
        const std::uint32_t r_id = build_topology(mid, end);
        nodes_[id].left = l_id;
        nodes_[id].right = r_id;
        return id;
    }

    static double aabb_dist2(const geom::Vec3d& p, const geom::Vec3d& lo,
                             const geom::Vec3d& hi) noexcept {
        const auto d1 = [](double v, double a, double b) noexcept {
            return (v < a) ? (a - v) : (v > b ? (v - b) : 0.0);
        };
        const double dx = d1(p.x, lo.x, hi.x);
        const double dy = d1(p.y, lo.y, hi.y);
        const double dz = d1(p.z, lo.z, hi.z);
        return dx * dx + dy * dy + dz * dz;
    }

    double kth_neighbor_dist2(std::size_t self_idx, std::size_t k) const {
        const geom::Vec3d& q = points_[self_idx].position;
        std::vector<double> best;
        best.reserve(k + 1);
        double max_d2 = std::numeric_limits<double>::infinity();

        std::uint32_t stack[128];
        std::size_t sp = 0;
        stack[sp++] = 0;
        while (sp > 0) {
            const Node& nd = nodes_[stack[--sp]];
            if (aabb_dist2(q, nd.bmin, nd.bmax) >= max_d2) continue;
            if (nd.is_leaf()) {
                for (std::uint32_t idx = nd.begin; idx < nd.end; ++idx) {
                    const std::uint32_t pi = order_[idx];
                    if (pi == self_idx) continue;
                    const geom::Vec3d& p = points_[pi].position;
                    const double dx = p.x - q.x, dy = p.y - q.y, dz = p.z - q.z;
                    const double d2 = dx * dx + dy * dy + dz * dz;
                    if (best.size() < k) {
                        best.push_back(d2);
                        std::push_heap(best.begin(), best.end());
                        if (best.size() == k) max_d2 = best.front();
                    } else if (d2 < max_d2) {
                        std::pop_heap(best.begin(), best.end());
                        best.back() = d2;
                        std::push_heap(best.begin(), best.end());
                        max_d2 = best.front();
                    }
                }
            } else {
                const double dl = aabb_dist2(q, nodes_[nd.left].bmin, nodes_[nd.left].bmax);
                const double dr = aabb_dist2(q, nodes_[nd.right].bmin, nodes_[nd.right].bmax);
                if (dl < dr) {
                    if (dr < max_d2) stack[sp++] = nd.right;
                    if (dl < max_d2) stack[sp++] = nd.left;
                } else {
                    if (dl < max_d2) stack[sp++] = nd.left;
                    if (dr < max_d2) stack[sp++] = nd.right;
                }
            }
        }
        return best.empty() ? 0.0 : best.front();
    }

    void compute_moments(std::uint32_t id) {
        Node& nd = nodes_[id];
        double total_area = 0.0;
        geom::Vec3d p_acc{0.0, 0.0, 0.0};
        geom::Vec3d n_acc{0.0, 0.0, 0.0};
        for (std::uint32_t k = nd.begin; k < nd.end; ++k) {
            const OrientedPoint& p = points_[order_[k]];
            total_area += p.area;
            p_acc.x += p.area * p.position.x;
            p_acc.y += p.area * p.position.y;
            p_acc.z += p.area * p.position.z;
            n_acc.x += p.area * p.normal.x;
            n_acc.y += p.area * p.normal.y;
            n_acc.z += p.area * p.normal.z;
        }
        MultipoleMoments mom{};
        mom.p_tilde =
            (total_area > 0.0)
                ? geom::Vec3d{p_acc.x / total_area, p_acc.y / total_area, p_acc.z / total_area}
                : geom::Vec3d{0.5 * (nd.bmin.x + nd.bmax.x), 0.5 * (nd.bmin.y + nd.bmax.y),
                              0.5 * (nd.bmin.z + nd.bmax.z)};
        mom.n_tilde = n_acc;

        double r_max2 = 0.0;
        for (std::uint32_t k = nd.begin; k < nd.end; ++k) {
            const OrientedPoint& p = points_[order_[k]];
            const geom::Vec3d delta{p.position.x - mom.p_tilde.x, p.position.y - mom.p_tilde.y,
                                    p.position.z - mom.p_tilde.z};
            r_max2 = std::max(r_max2, delta.x * delta.x + delta.y * delta.y + delta.z * delta.z);
            const geom::Vec3d an{p.area * p.normal.x, p.area * p.normal.y, p.area * p.normal.z};
            const double m_sym[6] = {
                delta.x * delta.x, delta.y * delta.y, delta.z * delta.z,
                delta.x * delta.y, delta.x * delta.z, delta.y * delta.z,
            };
            mom.add_element(an, delta, m_sym);
        }
        nd.moments = mom;
        nd.r_max2 = r_max2;
        if (!nd.is_leaf()) {
            compute_moments(nd.left);
            compute_moments(nd.right);
        }
    }

    std::vector<OrientedPoint> points_;
    std::size_t leaf_size_ = 16;
    std::vector<std::uint32_t> order_;
    std::vector<Node> nodes_;
};

}  // namespace krisite::gwn

#endif  // KRISITE_GWN_POINT_CLOUD_GWN_HPP
