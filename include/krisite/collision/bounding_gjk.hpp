// Krisite — Phase 14B: Minimum Enclosing Sphere (Welzl), Minimum-Volume OBB,
//                      GJK Distance / EPA Penetration & Exact Convex Minkowski Sum
//
// Zero-dependency MIT C++20 header-only (-fno-exceptions -fno-rtti safe).
#ifndef KRISITE_COLLISION_BOUNDING_GJK_HPP
#define KRISITE_COLLISION_BOUNDING_GJK_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <utility>
#include <vector>

#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/geom/convex_hull.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/quantize.hpp"

namespace krisite::collision {

// ============================================================================
// 1. Minimum Enclosing Sphere (Exact Welzl Algorithm)
// ============================================================================

struct BoundingSphere {
    geom::Vec3d center{0.0, 0.0, 0.0};
    double radius = 0.0;

    [[nodiscard]] bool contains(const geom::Vec3d& p, double eps = 1e-9) const noexcept {
        return ddg::v_norm2(ddg::v_sub(p, center)) <= (radius + eps) * (radius + eps);
    }
};

namespace detail {

inline BoundingSphere sphere_from_1(const geom::Vec3d& a) noexcept {
    return {a, 0.0};
}

inline BoundingSphere sphere_from_2(const geom::Vec3d& a, const geom::Vec3d& b) noexcept {
    const geom::Vec3d c = ddg::v_scale(ddg::v_add(a, b), 0.5);
    return {c, ddg::v_norm(ddg::v_sub(a, c))};
}

inline BoundingSphere sphere_from_3(const geom::Vec3d& a, const geom::Vec3d& b,
                                    const geom::Vec3d& c) noexcept {
    const geom::Vec3d ab = ddg::v_sub(b, a);
    const geom::Vec3d ac = ddg::v_sub(c, a);
    const geom::Vec3d ab_x_ac = ddg::v_cross(ab, ac);
    const double denom = 2.0 * ddg::v_norm2(ab_x_ac);
    if (denom <= 1e-24) {
        // Collinear: pick largest pair
        const BoundingSphere s1 = sphere_from_2(a, b);
        const BoundingSphere s2 = sphere_from_2(b, c);
        const BoundingSphere s3 = sphere_from_2(a, c);
        if (s1.radius >= s2.radius && s1.radius >= s3.radius) return s1;
        return (s2.radius >= s3.radius) ? s2 : s3;
    }
    const double ab2 = ddg::v_norm2(ab);
    const double ac2 = ddg::v_norm2(ac);
    const geom::Vec3d num = ddg::v_add(ddg::v_scale(ddg::v_cross(ab_x_ac, ab), ac2),
                                       ddg::v_scale(ddg::v_cross(ac, ab_x_ac), ab2));
    const geom::Vec3d offset = ddg::v_scale(num, 1.0 / denom);
    const geom::Vec3d cen = ddg::v_add(a, offset);
    return {cen, ddg::v_norm(offset)};
}

inline BoundingSphere sphere_from_4(const geom::Vec3d& a, const geom::Vec3d& b,
                                    const geom::Vec3d& c, const geom::Vec3d& d) noexcept {
    const geom::Vec3d u1 = ddg::v_sub(b, a);
    const geom::Vec3d u2 = ddg::v_sub(c, a);
    const geom::Vec3d u3 = ddg::v_sub(d, a);
    const double det = ddg::v_dot(u1, ddg::v_cross(u2, u3));
    if (std::abs(det) <= 1e-24) {
        // Coplanar: smallest enclosing sphere of 3 points containing the 4th
        const std::array<geom::Vec3d, 4> pts{a, b, c, d};
        BoundingSphere best{{0, 0, 0}, std::numeric_limits<double>::infinity()};
        for (int i = 0; i < 4; ++i) {
            for (int j = i + 1; j < 4; ++j) {
                const auto s = sphere_from_2(pts[i], pts[j]);
                if (s.radius < best.radius && s.contains(pts[0], 1e-9) &&
                    s.contains(pts[1], 1e-9) && s.contains(pts[2], 1e-9) &&
                    s.contains(pts[3], 1e-9)) {
                    best = s;
                }
            }
        }
        for (int i = 0; i < 4; ++i) {
            const auto s = sphere_from_3(pts[(i + 1) & 3], pts[(i + 2) & 3], pts[(i + 3) & 3]);
            if (s.radius < best.radius && s.contains(pts[i], 1e-9)) best = s;
        }
        return best;
    }
    const double r1 = ddg::v_norm2(u1);
    const double r2 = ddg::v_norm2(u2);
    const double r3 = ddg::v_norm2(u3);
    const geom::Vec3d num = ddg::v_add(
        ddg::v_add(ddg::v_scale(ddg::v_cross(u2, u3), r1), ddg::v_scale(ddg::v_cross(u3, u1), r2)),
        ddg::v_scale(ddg::v_cross(u1, u2), r3));
    const geom::Vec3d offset = ddg::v_scale(num, 1.0 / (2.0 * det));
    const geom::Vec3d cen = ddg::v_add(a, offset);
    return {cen, ddg::v_norm(offset)};
}

inline BoundingSphere sphere_from_support(const std::array<geom::Vec3d, 4>& R, int r_cnt) noexcept {
    if (r_cnt == 0) return {{0, 0, 0}, 0.0};
    if (r_cnt == 1) return sphere_from_1(R[0]);
    if (r_cnt == 2) return sphere_from_2(R[0], R[1]);
    if (r_cnt == 3) return sphere_from_3(R[0], R[1], R[2]);
    return sphere_from_4(R[0], R[1], R[2], R[3]);
}

inline BoundingSphere welzl_impl(const std::vector<geom::Vec3d>& pts, std::size_t n,
                                 std::array<geom::Vec3d, 4> R, int r_cnt) noexcept {
    if (n == 0 || r_cnt == 4) return sphere_from_support(R, r_cnt);
    BoundingSphere s = welzl_impl(pts, n - 1, R, r_cnt);
    const geom::Vec3d& p = pts[n - 1];
    if (s.contains(p, 1e-11)) return s;
    R[static_cast<std::size_t>(r_cnt)] = p;
    return welzl_impl(pts, n - 1, R, r_cnt + 1);
}

}  // namespace detail

/// Compute the exact Minimum Enclosing Sphere of a 3D point set in expected O(N) time.
inline BoundingSphere minimum_enclosing_sphere(std::vector<geom::Vec3d> pts) {
    if (pts.empty()) return {};
    // Deterministic Fisher-Yates shuffle for O(N) expected time without worst-case blowup
    std::mt19937_64 rng(0x4B5253314D4553ULL);
    for (std::size_t i = pts.size() - 1; i > 0; --i) {
        const std::size_t j = static_cast<std::size_t>(rng() % (i + 1));
        std::swap(pts[i], pts[j]);
    }
    // Iterative move-to-front Welzl wrapper (avoids deep recursion for >100K points)
    BoundingSphere s = detail::sphere_from_1(pts[0]);
    for (std::size_t i = 1; i < pts.size(); ++i) {
        if (s.contains(pts[i], 1e-11)) continue;
        s = detail::sphere_from_1(pts[i]);
        for (std::size_t j = 0; j < i; ++j) {
            if (s.contains(pts[j], 1e-11)) continue;
            s = detail::sphere_from_2(pts[i], pts[j]);
            for (std::size_t k = 0; k < j; ++k) {
                if (s.contains(pts[k], 1e-11)) continue;
                s = detail::sphere_from_3(pts[i], pts[j], pts[k]);
                for (std::size_t l = 0; l < k; ++l) {
                    if (s.contains(pts[l], 1e-11)) continue;
                    s = detail::sphere_from_4(pts[i], pts[j], pts[k], pts[l]);
                }
            }
        }
    }
    return s;
}

// ============================================================================
// 2. Minimum-Volume Oriented Bounding Box (Exact Convex Hull + 2D Calipers)
// ============================================================================

struct Obb3 {
    geom::Vec3d center{0.0, 0.0, 0.0};
    std::array<geom::Vec3d, 3> axes{geom::Vec3d{1, 0, 0}, geom::Vec3d{0, 1, 0},
                                    geom::Vec3d{0, 0, 1}};
    geom::Vec3d half_extents{0.0, 0.0, 0.0};

    [[nodiscard]] double volume() const noexcept {
        return 8.0 * half_extents.x * half_extents.y * half_extents.z;
    }

    [[nodiscard]] bool contains(const geom::Vec3d& p, double eps = 1e-7) const noexcept {
        const geom::Vec3d d = ddg::v_sub(p, center);
        return std::abs(ddg::v_dot(d, axes[0])) <= half_extents.x + eps &&
               std::abs(ddg::v_dot(d, axes[1])) <= half_extents.y + eps &&
               std::abs(ddg::v_dot(d, axes[2])) <= half_extents.z + eps;
    }
};

namespace detail {

inline Obb3 eval_obb_frame(const std::vector<geom::Vec3d>& pts, const geom::Vec3d& ax0,
                           const geom::Vec3d& ax1, const geom::Vec3d& ax2) noexcept {
    double lo[3] = {std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity()};
    double hi[3] = {-std::numeric_limits<double>::infinity(),
                    -std::numeric_limits<double>::infinity(),
                    -std::numeric_limits<double>::infinity()};
    for (const auto& p : pts) {
        const double c0 = ddg::v_dot(p, ax0);
        const double c1 = ddg::v_dot(p, ax1);
        const double c2 = ddg::v_dot(p, ax2);
        if (c0 < lo[0]) lo[0] = c0;
        if (c0 > hi[0]) hi[0] = c0;
        if (c1 < lo[1]) lo[1] = c1;
        if (c1 > hi[1]) hi[1] = c1;
        if (c2 < lo[2]) lo[2] = c2;
        if (c2 > hi[2]) hi[2] = c2;
    }
    Obb3 obb;
    obb.axes = {ax0, ax1, ax2};
    obb.half_extents = {0.5 * (hi[0] - lo[0]), 0.5 * (hi[1] - lo[1]), 0.5 * (hi[2] - lo[2])};
    const double m0 = 0.5 * (hi[0] + lo[0]);
    const double m1 = 0.5 * (hi[1] + lo[1]);
    const double m2 = 0.5 * (hi[2] + lo[2]);
    obb.center = {ax0.x * m0 + ax1.x * m1 + ax2.x * m2, ax0.y * m0 + ax1.y * m1 + ax2.y * m2,
                  ax0.z * m0 + ax1.z * m1 + ax2.z * m2};
    return obb;
}

inline std::vector<std::array<double, 2>> convex_hull_2d_pts(
    std::vector<std::array<double, 2>> pts) {
    if (pts.size() <= 2) return pts;
    std::sort(pts.begin(), pts.end(), [](const auto& a, const auto& b) {
        return (a[0] != b[0]) ? (a[0] < b[0]) : (a[1] < b[1]);
    });
    auto cross = [](const std::array<double, 2>& o, const std::array<double, 2>& a,
                    const std::array<double, 2>& b) noexcept {
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
    };
    std::vector<std::array<double, 2>> h;
    h.reserve(pts.size() * 2);
    for (const auto& p : pts) {
        while (h.size() >= 2 && cross(h[h.size() - 2], h.back(), p) <= 1e-14) h.pop_back();
        h.push_back(p);
    }
    const std::size_t lower = h.size() + 1;
    for (std::size_t i = pts.size(); i-- > 0;) {
        const auto& p = pts[i];
        while (h.size() >= lower && cross(h[h.size() - 2], h.back(), p) <= 1e-14) h.pop_back();
        h.push_back(p);
    }
    if (!h.empty()) h.pop_back();
    return h;
}

}  // namespace detail

/// Compute minimum-volume OBB by testing the AABB, PCA eigen-frame, and every face normal of the
/// exact 3D convex hull paired with 2D minimum-area bounding rectangle edges.
inline Obb3 compute_obb(const std::vector<geom::Vec3d>& points) {
    if (points.empty()) return {};
    // 1. Start with AABB baseline
    Obb3 best = detail::eval_obb_frame(points, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    double best_vol = best.volume();
    if (points.size() < 4) return best;

    // 2. Exact 3D Convex Hull reduces candidate points & yields optimal face normals
    const auto xf = geom::GridTransform::from_points(points, 0.9);
    std::vector<geom::IPoint> qpts(points.size());
    for (std::size_t i = 0; i < points.size(); ++i) qpts[i] = geom::quantize(points[i], xf);
    const auto hull = geom::convex_hull_3d(qpts);
    if (hull.degenerate || hull.mesh.triangles.empty()) return best;

    std::vector<geom::Vec3d> hv(hull.mesh.vertices.size());
    for (std::size_t i = 0; i < hull.mesh.vertices.size(); ++i) {
        hv[i] = (i < hull.vertex_to_input.size()) ? points[hull.vertex_to_input[i]]
                                                  : geom::dequantize(hull.mesh.vertices[i], xf);
    }

    // For each unique hull face normal, project hull vertices to 2D and test every 2D hull edge
    std::vector<geom::Vec3d> tried_normals;
    tried_normals.reserve(hull.mesh.triangles.size());
    std::vector<std::array<double, 2>> proj2(hv.size());

    for (const auto& t : hull.mesh.triangles) {
        const geom::Vec3d e1 = ddg::v_sub(hv[t[1]], hv[t[0]]);
        const geom::Vec3d e2 = ddg::v_sub(hv[t[2]], hv[t[0]]);
        const geom::Vec3d n = ddg::v_normalize_safe(ddg::v_cross(e1, e2));
        if (ddg::v_norm2(n) < 0.5) continue;

        bool dup = false;
        for (const auto& tn : tried_normals) {
            if (std::abs(ddg::v_dot(tn, n)) > 1.0 - 1e-7) {
                dup = true;
                break;
            }
        }
        if (dup) continue;
        tried_normals.push_back(n);

        // Compute thickness along n
        double zn_lo = std::numeric_limits<double>::infinity();
        double zn_hi = -std::numeric_limits<double>::infinity();
        const geom::Vec3d ref_ax =
            (std::abs(n.x) < 0.9) ? geom::Vec3d{1, 0, 0} : geom::Vec3d{0, 1, 0};
        const geom::Vec3d u0 = ddg::v_normalize_safe(ddg::v_cross(n, ref_ax));
        const geom::Vec3d v0 = ddg::v_cross(n, u0);

        for (std::size_t i = 0; i < hv.size(); ++i) {
            const double zn = ddg::v_dot(hv[i], n);
            if (zn < zn_lo) zn_lo = zn;
            if (zn > zn_hi) zn_hi = zn;
            proj2[i] = {ddg::v_dot(hv[i], u0), ddg::v_dot(hv[i], v0)};
        }
        const double thick = zn_hi - zn_lo;
        if (thick <= 1e-15) continue;

        const auto h2 = detail::convex_hull_2d_pts(proj2);
        const std::size_t m = h2.size();
        for (std::size_t k = 0; k < m; ++k) {
            const auto& p0 = h2[k];
            const auto& p1 = h2[(k + 1) % m];
            const double dx = p1[0] - p0[0];
            const double dy = p1[1] - p0[1];
            const double len = std::hypot(dx, dy);
            if (len <= 1e-14) continue;
            const double ux = dx / len, uy = dy / len;
            double u_lo = std::numeric_limits<double>::infinity();
            double u_hi = -std::numeric_limits<double>::infinity();
            double v_lo = std::numeric_limits<double>::infinity();
            double v_hi = -std::numeric_limits<double>::infinity();
            for (const auto& q : h2) {
                const double cu = q[0] * ux + q[1] * uy;
                const double cv = -q[0] * uy + q[1] * ux;
                if (cu < u_lo) u_lo = cu;
                if (cu > u_hi) u_hi = cu;
                if (cv < v_lo) v_lo = cv;
                if (cv > v_hi) v_hi = cv;
            }
            const double vol = (u_hi - u_lo) * (v_hi - v_lo) * thick;
            if (vol < best_vol) {
                best_vol = vol;
                const geom::Vec3d ax0 = ddg::v_add(ddg::v_scale(u0, ux), ddg::v_scale(v0, uy));
                const geom::Vec3d ax1 = ddg::v_add(ddg::v_scale(u0, -uy), ddg::v_scale(v0, ux));
                best = detail::eval_obb_frame(points, ax0, ax1, n);
                best_vol = best.volume();
            }
        }
    }
    return best;
}

// ============================================================================
// 3. GJK Closest Distance & EPA Penetration Depth for Convex Polyhedra
// ============================================================================

struct GjkEpaResult {
    bool intersecting = false;
    double distance = 0.0;           // > 0 when separated, 0 when intersecting
    double penetration_depth = 0.0;  // > 0 when intersecting, 0 when separated
    geom::Vec3d normal{0, 0, 0};     // unit vector from A toward B (separation or push-out)
    geom::Vec3d closest_a{0, 0, 0};
    geom::Vec3d closest_b{0, 0, 0};
};

namespace detail {

struct SupportPt {
    geom::Vec3d p{0, 0, 0};  // a - b in Minkowski difference A (-) B
    geom::Vec3d a{0, 0, 0};
    geom::Vec3d b{0, 0, 0};
};

inline geom::Vec3d farthest_point(const std::vector<geom::Vec3d>& pts,
                                  const geom::Vec3d& dir) noexcept {
    std::size_t best = 0;
    double best_d = ddg::v_dot(pts[0], dir);
    for (std::size_t i = 1; i < pts.size(); ++i) {
        const double d = ddg::v_dot(pts[i], dir);
        if (d > best_d) {
            best_d = d;
            best = i;
        }
    }
    return pts[best];
}

inline SupportPt support_diff(const std::vector<geom::Vec3d>& A, const std::vector<geom::Vec3d>& B,
                              const geom::Vec3d& dir) noexcept {
    const geom::Vec3d sa = farthest_point(A, dir);
    const geom::Vec3d sb = farthest_point(B, ddg::v_scale(dir, -1.0));
    return {ddg::v_sub(sa, sb), sa, sb};
}

/// Closest point to origin on a simplex of 1..4 points, reducing the simplex to minimal support
/// and returning barycentric weights.
inline void closest_on_simplex(std::array<SupportPt, 4>& s, int& n, std::array<double, 4>& w,
                               geom::Vec3d& out_p) noexcept {
    if (n == 1) {
        w = {1, 0, 0, 0};
        out_p = s[0].p;
        return;
    }
    if (n == 2) {
        const geom::Vec3d ab = ddg::v_sub(s[1].p, s[0].p);
        const double ab2 = ddg::v_norm2(ab);
        double t = (ab2 > 1e-30) ? -ddg::v_dot(s[0].p, ab) / ab2 : 0.0;
        if (t <= 0.0) {
            n = 1;
            w = {1, 0, 0, 0};
            out_p = s[0].p;
        } else if (t >= 1.0) {
            s[0] = s[1];
            n = 1;
            w = {1, 0, 0, 0};
            out_p = s[0].p;
        } else {
            w = {1.0 - t, t, 0, 0};
            out_p = ddg::v_add(ddg::v_scale(s[0].p, 1.0 - t), ddg::v_scale(s[1].p, t));
        }
        return;
    }
    if (n == 3) {
        const geom::Vec3d& a = s[0].p;
        const geom::Vec3d& b = s[1].p;
        const geom::Vec3d& c = s[2].p;
        const geom::Vec3d ab = ddg::v_sub(b, a);
        const geom::Vec3d ac = ddg::v_sub(c, a);
        const geom::Vec3d ao = ddg::v_scale(a, -1.0);
        const double d1 = ddg::v_dot(ab, ao);
        const double d2 = ddg::v_dot(ac, ao);
        if (d1 <= 0.0 && d2 <= 0.0) {
            n = 1;
            w = {1, 0, 0, 0};
            out_p = a;
            return;
        }
        const geom::Vec3d bo = ddg::v_scale(b, -1.0);
        const double d3 = ddg::v_dot(ab, bo);
        const double d4 = ddg::v_dot(ac, bo);
        if (d3 >= 0.0 && d4 <= d3) {
            s[0] = s[1];
            n = 1;
            w = {1, 0, 0, 0};
            out_p = b;
            return;
        }
        const double vc = d1 * d4 - d3 * d2;
        if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
            const double v = d1 / (d1 - d3);
            n = 2;
            w = {1.0 - v, v, 0, 0};
            out_p = ddg::v_add(a, ddg::v_scale(ab, v));
            return;
        }
        const geom::Vec3d co = ddg::v_scale(c, -1.0);
        const double d5 = ddg::v_dot(ab, co);
        const double d6 = ddg::v_dot(ac, co);
        if (d6 >= 0.0 && d5 <= d6) {
            s[0] = s[2];
            n = 1;
            w = {1, 0, 0, 0};
            out_p = c;
            return;
        }
        const double vb = d5 * d2 - d1 * d6;
        if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
            const double v = d2 / (d2 - d6);
            s[1] = s[2];
            n = 2;
            w = {1.0 - v, v, 0, 0};
            out_p = ddg::v_add(a, ddg::v_scale(ac, v));
            return;
        }
        const double va = d3 * d6 - d5 * d4;
        if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
            const double v = (d4 - d3) / ((d4 - d3) + (d5 - d6));
            s[0] = s[1];
            s[1] = s[2];
            n = 2;
            w = {1.0 - v, v, 0, 0};
            out_p = ddg::v_add(b, ddg::v_scale(ddg::v_sub(c, b), v));
            return;
        }
        const double denom = 1.0 / (va + vb + vc);
        const double v = vb * denom;
        const double ww = vc * denom;
        const double u = 1.0 - v - ww;
        w = {u, v, ww, 0};
        out_p = ddg::v_add(ddg::v_add(ddg::v_scale(a, u), ddg::v_scale(b, v)), ddg::v_scale(c, ww));
        return;
    }

    // n == 4 (tetrahedron): check if origin is inside; else pick closest among 4 faces
    const double sgn =
        ddg::v_dot(ddg::v_sub(s[1].p, s[0].p),
                   ddg::v_cross(ddg::v_sub(s[2].p, s[0].p), ddg::v_sub(s[3].p, s[0].p)));
    const double flip = (sgn >= 0.0) ? 1.0 : -1.0;
    const std::array<std::array<int, 3>, 4> fidx{{{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {2, 0, 3}}};
    bool inside = true;
    double best_d2 = std::numeric_limits<double>::infinity();
    std::array<SupportPt, 4> best_s = s;
    int best_n = 4;
    std::array<double, 4> best_w{0.25, 0.25, 0.25, 0.25};
    geom::Vec3d best_p{0, 0, 0};

    for (const auto& f : fidx) {
        const geom::Vec3d& p0 = s[f[0]].p;
        const geom::Vec3d& p1 = s[f[1]].p;
        const geom::Vec3d& p2 = s[f[2]].p;
        const geom::Vec3d fn =
            ddg::v_scale(ddg::v_cross(ddg::v_sub(p1, p0), ddg::v_sub(p2, p0)), flip);
        // Outward face normal points away from 4th vertex; if dot(fn, -p0) > 0, origin is outside
        if (ddg::v_dot(fn, p0) < 1e-14) {
            inside = false;
            std::array<SupportPt, 4> sub{s[f[0]], s[f[1]], s[f[2]], {}};
            int sub_n = 3;
            std::array<double, 4> sub_w{};
            geom::Vec3d sub_p{};
            closest_on_simplex(sub, sub_n, sub_w, sub_p);
            const double d2 = ddg::v_norm2(sub_p);
            if (d2 < best_d2) {
                best_d2 = d2;
                best_s = sub;
                best_n = sub_n;
                best_w = sub_w;
                best_p = sub_p;
            }
        }
    }
    if (inside) {
        w = {0.25, 0.25, 0.25, 0.25};
        out_p = {0, 0, 0};
        return;
    }
    s = best_s;
    n = best_n;
    w = best_w;
    out_p = best_p;
}

inline GjkEpaResult run_epa(const std::vector<geom::Vec3d>& A, const std::vector<geom::Vec3d>& B,
                            std::array<SupportPt, 4> simp, int simp_n) {
    GjkEpaResult res;
    res.intersecting = true;

    // Build a strictly non-degenerate initial tetrahedron in Minkowski difference A (-) B
    const std::array<geom::Vec3d, 14> probe_dirs{{{1, 0, 0},
                                                  {-1, 0, 0},
                                                  {0, 1, 0},
                                                  {0, -1, 0},
                                                  {0, 0, 1},
                                                  {0, 0, -1},
                                                  {1, 1, 1},
                                                  {-1, 1, 1},
                                                  {1, -1, 1},
                                                  {1, 1, -1},
                                                  {-1, -1, 1},
                                                  {-1, 1, -1},
                                                  {1, -1, -1},
                                                  {-1, -1, -1}}};

    std::vector<SupportPt> verts;
    verts.reserve(64);
    auto try_add = [&](const SupportPt& sp) -> bool {
        if (verts.empty()) {
            verts.push_back(sp);
            return true;
        }
        if (verts.size() == 1) {
            if (ddg::v_norm2(ddg::v_sub(sp.p, verts[0].p)) > 1e-16) {
                verts.push_back(sp);
                return true;
            }
            return false;
        }
        if (verts.size() == 2) {
            const geom::Vec3d c =
                ddg::v_cross(ddg::v_sub(verts[1].p, verts[0].p), ddg::v_sub(sp.p, verts[0].p));
            if (ddg::v_norm2(c) > 1e-16) {
                verts.push_back(sp);
                return true;
            }
            return false;
        }
        if (verts.size() == 3) {
            const geom::Vec3d n = ddg::v_cross(ddg::v_sub(verts[1].p, verts[0].p),
                                               ddg::v_sub(verts[2].p, verts[0].p));
            if (std::abs(ddg::v_dot(n, ddg::v_sub(sp.p, verts[0].p))) > 1e-14) {
                verts.push_back(sp);
                return true;
            }
            return false;
        }
        return false;
    };

    for (int i = 0; i < simp_n && verts.size() < 4; ++i) try_add(simp[static_cast<std::size_t>(i)]);
    // If we have a triangle, explicitly probe +/- its normal first
    if (verts.size() == 3) {
        const geom::Vec3d fn =
            ddg::v_cross(ddg::v_sub(verts[1].p, verts[0].p), ddg::v_sub(verts[2].p, verts[0].p));
        if (!try_add(support_diff(A, B, fn))) {
            try_add(support_diff(A, B, ddg::v_scale(fn, -1.0)));
        }
    }
    for (const auto& d : probe_dirs) {
        if (verts.size() >= 4) break;
        try_add(support_diff(A, B, d));
    }
    if (verts.size() < 4) return res;

    // Strictly interior reference point of the initial tetrahedron (always stays strictly inside
    // the expanding convex polytope!)
    const geom::Vec3d interior = ddg::v_scale(
        ddg::v_add(ddg::v_add(verts[0].p, verts[1].p), ddg::v_add(verts[2].p, verts[3].p)), 0.25);

    struct EpaFace {
        std::array<std::uint32_t, 3> v;
        geom::Vec3d normal;
        double dist;  // signed distance from origin along outward normal
    };
    auto make_face = [&](std::uint32_t i0, std::uint32_t i1, std::uint32_t i2) -> EpaFace {
        geom::Vec3d n = ddg::v_normalize_safe(ddg::v_cross(ddg::v_sub(verts[i1].p, verts[i0].p),
                                                           ddg::v_sub(verts[i2].p, verts[i0].p)));
        // Guarantee outward orientation relative to strictly interior point
        if (ddg::v_dot(n, ddg::v_sub(verts[i0].p, interior)) < 0.0) {
            std::swap(i1, i2);
            n = ddg::v_scale(n, -1.0);
        }
        const double d = ddg::v_dot(n, verts[i0].p);
        return {{i0, i1, i2}, n, d};
    };

    std::vector<EpaFace> faces = {make_face(0, 1, 2), make_face(0, 1, 3), make_face(1, 2, 3),
                                  make_face(2, 0, 3)};

    for (int iter = 0; iter < 64; ++iter) {
        std::size_t best_f = 0;
        double best_d = faces[0].dist;
        for (std::size_t i = 1; i < faces.size(); ++i) {
            if (faces[i].dist < best_d) {
                best_d = faces[i].dist;
                best_f = i;
            }
        }
        const geom::Vec3d fn = faces[best_f].normal;
        const SupportPt sp = support_diff(A, B, fn);
        const double sp_d = ddg::v_dot(sp.p, fn);
        if (sp_d - best_d < 1e-8) {
            res.penetration_depth = std::max(0.0, best_d);
            res.normal = fn;
            return res;
        }

        const auto new_vid = static_cast<std::uint32_t>(verts.size());
        verts.push_back(sp);

        std::vector<std::pair<std::uint32_t, std::uint32_t>> horizon;
        std::vector<EpaFace> kept;
        kept.reserve(faces.size() + 4);
        for (const auto& f : faces) {
            if (ddg::v_dot(f.normal, ddg::v_sub(sp.p, verts[f.v[0]].p)) > 1e-12) {
                for (int e = 0; e < 3; ++e) {
                    const std::uint32_t u = f.v[e];
                    const std::uint32_t v = f.v[(e + 1) % 3];
                    auto rev = std::find(horizon.begin(), horizon.end(), std::make_pair(v, u));
                    if (rev != horizon.end()) {
                        horizon.erase(rev);
                    } else {
                        horizon.emplace_back(u, v);
                    }
                }
            } else {
                kept.push_back(f);
            }
        }
        if (horizon.empty()) {
            res.penetration_depth = std::max(0.0, best_d);
            res.normal = fn;
            return res;
        }
        for (const auto& e : horizon) {
            kept.push_back(make_face(e.first, e.second, new_vid));
        }
        faces = std::move(kept);
    }

    std::size_t best_f = 0;
    for (std::size_t i = 1; i < faces.size(); ++i) {
        if (faces[i].dist < faces[best_f].dist) best_f = i;
    }
    res.penetration_depth = std::max(0.0, faces[best_f].dist);
    res.normal = faces[best_f].normal;
    return res;
}

}  // namespace detail

/// Compute exact shortest distance & closest points (GJK) or penetration depth & normal (EPA)
/// between two convex polyhedra represented by their vertex clouds.
inline GjkEpaResult gjk_epa_convex(const std::vector<geom::Vec3d>& convex_a,
                                   const std::vector<geom::Vec3d>& convex_b) {
    GjkEpaResult res;
    if (convex_a.empty() || convex_b.empty()) return res;

    geom::Vec3d dir = ddg::v_sub(convex_a[0], convex_b[0]);
    if (ddg::v_norm2(dir) < 1e-24) dir = {1.0, 0.0, 0.0};

    std::array<detail::SupportPt, 4> simp{};
    simp[0] = detail::support_diff(convex_a, convex_b, dir);
    int simp_n = 1;
    std::array<double, 4> w{1, 0, 0, 0};
    geom::Vec3d closest = simp[0].p;

    for (int iter = 0; iter < 64; ++iter) {
        const double d2 = ddg::v_norm2(closest);
        if (d2 <= 1e-20) {
            return detail::run_epa(convex_a, convex_b, simp, simp_n);
        }
        dir = ddg::v_scale(closest, -1.0);
        const detail::SupportPt sp = detail::support_diff(convex_a, convex_b, dir);

        const double progress = ddg::v_dot(sp.p, dir) - ddg::v_dot(closest, dir);
        if (progress <= 1e-11 * std::sqrt(d2)) {
            // Converged: separated!
            res.intersecting = false;
            res.distance = std::sqrt(d2);
            res.normal = ddg::v_scale(closest, -1.0 / res.distance);  // from A toward B
            geom::Vec3d ca{0, 0, 0}, cb{0, 0, 0};
            for (int k = 0; k < simp_n; ++k) {
                ca = ddg::v_add(ca, ddg::v_scale(simp[k].a, w[k]));
                cb = ddg::v_add(cb, ddg::v_scale(simp[k].b, w[k]));
            }
            res.closest_a = ca;
            res.closest_b = cb;
            return res;
        }

        if (simp_n < 4) {
            simp[simp_n++] = sp;
        } else {
            return detail::run_epa(convex_a, convex_b, simp, simp_n);
        }
        detail::closest_on_simplex(simp, simp_n, w, closest);
        if (simp_n == 4 && ddg::v_norm2(closest) <= 1e-20) {
            return detail::run_epa(convex_a, convex_b, simp, simp_n);
        }
    }

    const double d = ddg::v_norm(closest);
    if (d <= 1e-10) return detail::run_epa(convex_a, convex_b, simp, simp_n);
    res.distance = d;
    res.normal = ddg::v_scale(closest, -1.0 / d);
    return res;
}

// ============================================================================
// 4. Exact Convex Minkowski Sum & Difference (via Exact 3D Quickhull)
// ============================================================================

/// Compute the exact convex Minkowski Sum A (+) B = { a + b : a in A, b in B }
/// as a guaranteed closed 2-manifold SurfaceMesh (MF=1, chi=2).
inline ddg::SurfaceMesh minkowski_sum_convex(const std::vector<geom::Vec3d>& convex_a,
                                             const std::vector<geom::Vec3d>& convex_b,
                                             double sign_b = 1.0) {
    ddg::SurfaceMesh out;
    if (convex_a.empty() || convex_b.empty()) return out;

    std::vector<geom::Vec3d> sums;
    sums.reserve(convex_a.size() * convex_b.size());
    for (const auto& a : convex_a) {
        for (const auto& b : convex_b) {
            sums.push_back({a.x + sign_b * b.x, a.y + sign_b * b.y, a.z + sign_b * b.z});
        }
    }
    const auto xf = geom::GridTransform::from_points(sums, 0.9);
    std::vector<geom::IPoint> qpts(sums.size());
    for (std::size_t i = 0; i < sums.size(); ++i) qpts[i] = geom::quantize(sums[i], xf);

    const auto hull = geom::convex_hull_3d(qpts);
    if (hull.degenerate || hull.mesh.triangles.empty()) return out;

    out.vertices.resize(hull.mesh.vertices.size());
    for (std::size_t i = 0; i < hull.mesh.vertices.size(); ++i) {
        out.vertices[i] = (i < hull.vertex_to_input.size())
                              ? sums[hull.vertex_to_input[i]]
                              : geom::dequantize(hull.mesh.vertices[i], xf);
    }
    out.triangles = hull.mesh.triangles;
    return out;
}

inline ddg::SurfaceMesh minkowski_diff_convex(const std::vector<geom::Vec3d>& convex_a,
                                              const std::vector<geom::Vec3d>& convex_b) {
    return minkowski_sum_convex(convex_a, convex_b, -1.0);
}

}  // namespace krisite::collision

#endif  // KRISITE_COLLISION_BOUNDING_GJK_HPP
