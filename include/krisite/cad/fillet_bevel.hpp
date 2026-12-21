// Krisite — Phase 19C / v0.6.4: General Non-Convex Polyhedral Edge Bevel,
// Multi-Segment Rolling-Ball Fillet & Variable-Radius Fillet
//
// Produces guaranteed watertight, closed 2-manifold (`MF=1`) beveled & filleted solids
// for BOTH convex and arbitrary non-convex polyhedra (L-brackets, U-channels, notched CAD
// parts, genus >= 1 hollow frames) with:
//   - Convex half-space rolling-ball tangent-plane formulation (`BevelMode::ConvexHalfSpace`)
//   - General topological B-Rep face-inset + rational-quadratic exact circular-arc edge strips
//     (both convex & concave/reflex edges!) + smooth Coons/spherical corner patches
//     (`BevelMode::GeneralMesh`)
//   - Variable-radius filleting along edges (linear axis gradient or custom C callback / lambda)
//   - Selective convex-only / concave-only sharp-edge filtering
//
// Zero-dependency MIT C++20 header-only (-fno-exceptions -fno-rtti safe).
#ifndef KRISITE_CAD_FILLET_BEVEL_HPP
#define KRISITE_CAD_FILLET_BEVEL_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/voronoi/voronoi3d.hpp"

namespace krisite::cad {

enum class BevelMode : std::uint8_t {
    /// Automatically choose ConvexHalfSpace for strictly convex uniform-radius polyhedra,
    /// and GeneralMesh for non-convex solids, selective convex/concave filtering, or
    /// variable-radius fillets.
    Auto = 0,
    /// Exact rolling-ball tangent half-space clipping (convex polyhedra only).
    ConvexHalfSpace = 1,
    /// Topological B-Rep face-inset + exact circular-arc strips + smooth corner patches
    /// (supports convex, non-convex, concave/reflex edges, genus >= 1 holes, variable radius).
    GeneralMesh = 2,
};

struct BevelOptions {
    /// Fillet radius / chamfer setback distance (> 0).
    double radius = 0.15;
    /// Number of bevel segments per edge: 1 = flat chamfer bevel, >= 2 = circular-arc fillet.
    int segments = 3;
    /// Minimum dihedral angle (degrees) to classify an edge as sharp.
    double sharp_angle_deg = 30.0;
    /// When true, round 3+ edge corners smoothly.
    bool round_corners = true;
    /// Bevel engine mode (Auto preserves convex half-space path and upgrades to GeneralMesh
    /// automatically for non-convex or variable-radius inputs).
    BevelMode mode = BevelMode::Auto;
    /// Enable beveling of convex sharp edges.
    bool bevel_convex = true;
    /// Enable beveling of concave (reflex) sharp edges (requires GeneralMesh / Auto).
    bool bevel_concave = true;
    /// Enable linear variable-radius interpolation from `radius` to `radius_end` along `var_axis`.
    bool variable_radius = false;
    /// Target radius at the maximum projection along `var_axis` when `variable_radius == true`.
    double radius_end = 0.15;
    /// Axis along which linear variable-radius interpolation is evaluated.
    geom::Vec3d var_axis{0.0, 0.0, 1.0};
    /// Optional custom spatial radius callback `r = radius_cb(point, radius_user)`.
    /// Overrides `radius` / `variable_radius` when non-null. (-fno-exceptions safe).
    double (*radius_cb)(const geom::Vec3d&, void*) = nullptr;
    void* radius_user = nullptr;
    /// Cosine threshold for merging coplanar triangles into B-Rep planar faces.
    double coplanar_cos_tol = 0.99996;
};

struct BevelResult {
    ddg::SurfaceMesh mesh;
    std::size_t sharp_edges_beveled = 0;
    std::size_t convex_edges_beveled = 0;
    std::size_t concave_edges_beveled = 0;
    std::size_t corners_rounded = 0;
    bool used_general_mode = false;
    bool ok = false;
};

namespace fillet_detail {

constexpr double kPi = 3.14159265358979323846;

struct PlaneEq {
    geom::Vec3d n{0.0, 0.0, 1.0};  // outward unit normal
    double d = 0.0;                // plane equation: dot(n, x) <= d
};

struct Vec2d {
    double x = 0.0;
    double y = 0.0;
};

inline double cross2(const Vec2d& a, const Vec2d& b) noexcept {
    return a.x * b.y - a.y * b.x;
}
inline Vec2d sub2(const Vec2d& a, const Vec2d& b) noexcept {
    return {a.x - b.x, a.y - b.y};
}

inline bool same_plane(const PlaneEq& a, const PlaneEq& b) noexcept {
    return ddg::v_dot(a.n, b.n) > 0.9999 && std::abs(a.d - b.d) < 1e-6;
}

/// Extract unique supporting planes (coplanar-merged) and bounding box of a closed polyhedron.
inline std::vector<PlaneEq> extract_supporting_planes(const ddg::SurfaceMesh& m, geom::Vec3d& lo,
                                                      geom::Vec3d& hi) {
    lo = {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(),
          std::numeric_limits<double>::infinity()};
    hi = {-std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(),
          -std::numeric_limits<double>::infinity()};
    for (const auto& p : m.vertices) {
        lo.x = std::min(lo.x, p.x);
        lo.y = std::min(lo.y, p.y);
        lo.z = std::min(lo.z, p.z);
        hi.x = std::max(hi.x, p.x);
        hi.y = std::max(hi.y, p.y);
        hi.z = std::max(hi.z, p.z);
    }

    std::vector<PlaneEq> planes;
    for (const auto& t : m.triangles) {
        const geom::Vec3d& a = m.vertices[t[0]];
        const geom::Vec3d& b = m.vertices[t[1]];
        const geom::Vec3d& c = m.vertices[t[2]];
        const geom::Vec3d cr = ddg::v_cross(ddg::v_sub(b, a), ddg::v_sub(c, a));
        const double len = ddg::v_norm(cr);
        if (len <= 1e-15) continue;
        const geom::Vec3d n = ddg::v_scale(cr, 1.0 / len);
        const double d = ddg::v_dot(n, a);
        PlaneEq pe{n, d};
        bool dup = false;
        for (const auto& ex : planes) {
            if (same_plane(ex, pe)) {
                dup = true;
                break;
            }
        }
        if (!dup) planes.push_back(pe);
    }
    return planes;
}

/// Check if a closed mesh is strictly convex (all vertices lie on/inside all supporting planes).
inline bool is_convex_polyhedron(const ddg::SurfaceMesh& m,
                                 const std::vector<PlaneEq>& planes) noexcept {
    if (planes.size() < 4 || m.vertices.empty()) return false;
    double diag = 0.0;
    geom::Vec3d lo = m.vertices[0];
    geom::Vec3d hi = m.vertices[0];
    for (const auto& p : m.vertices) {
        lo.x = std::min(lo.x, p.x);
        lo.y = std::min(lo.y, p.y);
        lo.z = std::min(lo.z, p.z);
        hi.x = std::max(hi.x, p.x);
        hi.y = std::max(hi.y, p.y);
        hi.z = std::max(hi.z, p.z);
    }
    diag = ddg::v_norm(ddg::v_sub(hi, lo));
    const double eps = std::max(1e-6, diag * 1e-5);
    for (const auto& pl : planes) {
        for (const auto& p : m.vertices) {
            if (ddg::v_dot(pl.n, p) - pl.d > eps) return false;
        }
    }
    return true;
}

/// Solve 3x3 linear system [n0; n1; n2] * x = [d0; d1; d2].
inline bool intersect_3_planes(const PlaneEq& p0, const PlaneEq& p1, const PlaneEq& p2,
                               geom::Vec3d& out) noexcept {
    const geom::Vec3d c12 = ddg::v_cross(p1.n, p2.n);
    const double det = ddg::v_dot(p0.n, c12);
    if (std::abs(det) <= 1e-12) return false;
    const geom::Vec3d c20 = ddg::v_cross(p2.n, p0.n);
    const geom::Vec3d c01 = ddg::v_cross(p0.n, p1.n);
    out = ddg::v_scale(ddg::v_add(ddg::v_scale(c12, p0.d),
                                  ddg::v_add(ddg::v_scale(c20, p1.d), ddg::v_scale(c01, p2.d))),
                       1.0 / det);
    return true;
}

/// Build an orthonormal right-handed basis (b1, b2) in the plane perpendicular to unit normal `n`.
inline void make_plane_basis(const geom::Vec3d& n, geom::Vec3d& b1, geom::Vec3d& b2) noexcept {
    const geom::Vec3d ref =
        (std::abs(n.x) < 0.9) ? geom::Vec3d{1.0, 0.0, 0.0} : geom::Vec3d{0.0, 1.0, 0.0};
    b1 = ddg::v_normalize_safe(ddg::v_cross(n, ref));
    b2 = ddg::v_normalize_safe(ddg::v_cross(n, b1));
}

inline double signed_area_2d(const std::vector<Vec2d>& poly) noexcept {
    double a = 0.0;
    const std::size_t n = poly.size();
    for (std::size_t i = 0; i < n; ++i) {
        const Vec2d& p = poly[i];
        const Vec2d& q = poly[(i + 1) % n];
        a += p.x * q.y - q.x * p.y;
    }
    return 0.5 * a;
}

inline bool point_in_tri_2d(const Vec2d& p, const Vec2d& a, const Vec2d& b,
                            const Vec2d& c) noexcept {
    const double c1 = cross2(sub2(b, a), sub2(p, a));
    const double c2 = cross2(sub2(c, b), sub2(p, b));
    const double c3 = cross2(sub2(a, c), sub2(p, c));
    return (c1 >= -1e-12 && c2 >= -1e-12 && c3 >= -1e-12);
}

/// Splice inner CW hole loops into an outer CCW polygon via mutually visible horizontal bridges
/// (Eberly 2002), producing a single simple CCW polygon (preserving original vertex IDs).
inline void splice_holes_2d(std::vector<std::uint32_t>& outer_ids, std::vector<Vec2d>& outer_pts,
                            std::vector<std::vector<std::uint32_t>>& hole_ids,
                            std::vector<std::vector<Vec2d>>& hole_pts) {
    const std::size_t nh = hole_ids.size();
    if (nh == 0) return;

    // Order holes by descending maximum X coordinate
    std::vector<std::pair<double, std::size_t>> order;
    order.reserve(nh);
    for (std::size_t h = 0; h < nh; ++h) {
        double mx = -std::numeric_limits<double>::infinity();
        for (const auto& p : hole_pts[h]) mx = std::max(mx, p.x);
        order.push_back({mx, h});
    }
    std::sort(order.begin(), order.end(),
              [](const auto& a, const auto& b) { return a.first > b.first; });

    for (const auto& [_, h] : order) {
        const auto& hids = hole_ids[h];
        const auto& hpts = hole_pts[h];
        const std::size_t hn = hids.size();
        if (hn < 3) continue;

        // Rightmost vertex M of hole
        std::size_t m_idx = 0;
        for (std::size_t i = 1; i < hn; ++i) {
            if (hpts[i].x > hpts[m_idx].x ||
                (hpts[i].x == hpts[m_idx].x && hpts[i].y > hpts[m_idx].y)) {
                m_idx = i;
            }
        }
        const Vec2d M = hpts[m_idx];

        // Cast ray +X from M against outer polygon edges to find closest intersection I
        const std::size_t on = outer_pts.size();
        double best_x = std::numeric_limits<double>::infinity();
        std::size_t best_edge = 0;
        bool found_edge = false;
        for (std::size_t i = 0; i < on; ++i) {
            const Vec2d& a = outer_pts[i];
            const Vec2d& b = outer_pts[(i + 1) % on];
            // Only edges crossing y = M.y with interior on the left (a.y <= M.y < b.y or vice
            // versa)
            if ((a.y <= M.y && b.y > M.y) || (b.y <= M.y && a.y > M.y)) {
                const double t = (M.y - a.y) / (b.y - a.y);
                const double ix = a.x + t * (b.x - a.x);
                if (ix >= M.x - 1e-12 && ix < best_x) {
                    best_x = ix;
                    best_edge = i;
                    found_edge = true;
                }
            }
        }

        std::size_t bridge_outer = 0;
        if (found_edge) {
            const std::size_t ea = best_edge;
            const std::size_t eb = (best_edge + 1) % on;
            std::size_t P_idx = (outer_pts[ea].x >= outer_pts[eb].x) ? ea : eb;
            const Vec2d I{best_x, M.y};
            const Vec2d P = outer_pts[P_idx];

            // Check if any reflex vertex of outer lies strictly inside triangle (M, I, P)
            double best_angle = std::numeric_limits<double>::infinity();
            double best_dist2 = std::numeric_limits<double>::infinity();
            bool has_inside = false;
            const bool mip_ccw = cross2(sub2(I, M), sub2(P, M)) > 0.0;
            for (std::size_t i = 0; i < on; ++i) {
                if (i == P_idx) continue;
                const Vec2d& v = outer_pts[i];
                if (v.x < M.x - 1e-12) continue;
                const Vec2d& vp = outer_pts[(i + on - 1) % on];
                const Vec2d& vn = outer_pts[(i + 1) % on];
                // Reflex vertex test on CCW outer polygon
                if (cross2(sub2(v, vp), sub2(vn, v)) >= 1e-12) continue;
                const bool in_tri =
                    mip_ccw ? point_in_tri_2d(v, M, I, P) : point_in_tri_2d(v, M, P, I);
                if (!in_tri) continue;
                const double dx = v.x - M.x;
                const double dy = v.y - M.y;
                const double ang = std::abs(std::atan2(dy, dx));
                const double d2 = dx * dx + dy * dy;
                if (!has_inside || ang < best_angle - 1e-12 ||
                    (std::abs(ang - best_angle) <= 1e-12 && d2 < best_dist2)) {
                    has_inside = true;
                    best_angle = ang;
                    best_dist2 = d2;
                    P_idx = i;
                }
            }
            bridge_outer = P_idx;
        } else {
            // Fallback: closest outer vertex to M
            double best_d2 = std::numeric_limits<double>::infinity();
            for (std::size_t i = 0; i < on; ++i) {
                const double dx = outer_pts[i].x - M.x;
                const double dy = outer_pts[i].y - M.y;
                const double d2 = dx * dx + dy * dy;
                if (d2 < best_d2) {
                    best_d2 = d2;
                    bridge_outer = i;
                }
            }
        }

        // Splice: outer[0..bridge] -> hole[m..m+hn-1] -> hole[m] -> outer[bridge..end]
        std::vector<std::uint32_t> new_ids;
        std::vector<Vec2d> new_pts;
        new_ids.reserve(on + hn + 2);
        new_pts.reserve(on + hn + 2);
        for (std::size_t i = 0; i <= bridge_outer; ++i) {
            new_ids.push_back(outer_ids[i]);
            new_pts.push_back(outer_pts[i]);
        }
        for (std::size_t k = 0; k <= hn; ++k) {
            const std::size_t hi = (m_idx + k) % hn;
            new_ids.push_back(hids[hi]);
            new_pts.push_back(hpts[hi]);
        }
        for (std::size_t i = bridge_outer; i < on; ++i) {
            new_ids.push_back(outer_ids[i]);
            new_pts.push_back(outer_pts[i]);
        }
        outer_ids.swap(new_ids);
        outer_pts.swap(new_pts);
    }
}

/// Robust 2D ear-clipping triangulation for an arbitrary simple CCW polygon (handles non-convex
/// shapes like L-brackets, U-channels, notched faces, and spliced hole polygons).
inline void triangulate_polygon_2d(const std::vector<std::uint32_t>& ids,
                                   const std::vector<Vec2d>& pts,
                                   std::vector<std::array<std::uint32_t, 3>>& out_tris) {
    const std::size_t n0 = ids.size();
    if (n0 < 3) return;
    if (n0 == 3) {
        if (ids[0] != ids[1] && ids[1] != ids[2] && ids[2] != ids[0]) {
            out_tris.push_back({ids[0], ids[1], ids[2]});
        }
        return;
    }

    std::vector<std::size_t> ring(n0);
    for (std::size_t i = 0; i < n0; ++i) ring[i] = i;

    std::size_t guard = n0 * n0 + 16;
    while (ring.size() > 3 && guard-- > 0) {
        const std::size_t m = ring.size();
        std::size_t best_ear = m;
        double best_score = -1.0;

        for (std::size_t i = 0; i < m; ++i) {
            const std::size_t ia = ring[(i + m - 1) % m];
            const std::size_t ib = ring[i];
            const std::size_t ic = ring[(i + 1) % m];
            const Vec2d& a = pts[ia];
            const Vec2d& b = pts[ib];
            const Vec2d& c = pts[ic];
            const double area2 = cross2(sub2(b, a), sub2(c, a));
            if (area2 <= 1e-13) continue;

            bool empty = true;
            for (std::size_t j = 0; j < m; ++j) {
                const std::size_t ij = ring[j];
                if (ij == ia || ij == ib || ij == ic) continue;
                // Skip coincident bridge vertices with identical vertex IDs
                if (ids[ij] == ids[ia] || ids[ij] == ids[ib] || ids[ij] == ids[ic]) continue;
                if (point_in_tri_2d(pts[ij], a, b, c)) {
                    empty = false;
                    break;
                }
            }
            if (!empty) continue;

            // Prefer well-shaped ears (high area / perimeter^2)
            const double lab = std::hypot(b.x - a.x, b.y - a.y);
            const double lbc = std::hypot(c.x - b.x, c.y - b.y);
            const double lca = std::hypot(a.x - c.x, a.y - c.y);
            const double p2 = (lab + lbc + lca) * (lab + lbc + lca);
            const double score = (p2 > 1e-24) ? (area2 / p2) : 0.0;
            if (score > best_score) {
                best_score = score;
                best_ear = i;
            }
        }

        if (best_ear == m) {
            // Degenerate/collinear fallback: clip the smallest non-negative area ear
            double best_a2 = -std::numeric_limits<double>::infinity();
            for (std::size_t i = 0; i < m; ++i) {
                const std::size_t ia = ring[(i + m - 1) % m];
                const std::size_t ib = ring[i];
                const std::size_t ic = ring[(i + 1) % m];
                const double a2 = cross2(sub2(pts[ib], pts[ia]), sub2(pts[ic], pts[ia]));
                if (a2 > best_a2) {
                    best_a2 = a2;
                    best_ear = i;
                }
            }
            if (best_ear == m) break;
        }

        const std::uint32_t va = ids[ring[(best_ear + m - 1) % m]];
        const std::uint32_t vb = ids[ring[best_ear]];
        const std::uint32_t vc = ids[ring[(best_ear + 1) % m]];
        if (va != vb && vb != vc && vc != va) {
            out_tris.push_back({va, vb, vc});
        }
        ring.erase(ring.begin() + static_cast<std::ptrdiff_t>(best_ear));
    }

    if (ring.size() == 3) {
        const std::uint32_t va = ids[ring[0]];
        const std::uint32_t vb = ids[ring[1]];
        const std::uint32_t vc = ids[ring[2]];
        if (va != vb && vb != vc && vc != va) {
            out_tris.push_back({va, vb, vc});
        }
    }
}

/// Evaluate rational quadratic Bezier point at t in [0, 1] with middle weight `w = cos(phi/2)`.
/// Produces an EXACT circular arc tangent to (P0 -> P1) at P0 and (P1 -> P2) at P2 for BOTH
/// convex and concave edges!
inline geom::Vec3d eval_rational_quad_arc(const geom::Vec3d& p0, const geom::Vec3d& p1,
                                          const geom::Vec3d& p2, double w, double t) noexcept {
    const double u = 1.0 - t;
    const double b0 = u * u;
    const double b1 = 2.0 * u * t * w;
    const double b2 = t * t;
    const double denom = b0 + b1 + b2;
    if (denom <= 1e-18) return ddg::v_add(ddg::v_scale(p0, u), ddg::v_scale(p2, t));
    const double inv = 1.0 / denom;
    return {
        (b0 * p0.x + b1 * p1.x + b2 * p2.x) * inv,
        (b0 * p0.y + b1 * p1.y + b2 * p2.y) * inv,
        (b0 * p0.z + b1 * p1.z + b2 * p2.z) * inv,
    };
}

/// Intersect two 2D lines (a1 -> b1) and (a2 -> b2). Returns false if nearly parallel.
inline bool intersect_lines_2d(const Vec2d& a1, const Vec2d& b1, const Vec2d& a2, const Vec2d& b2,
                               Vec2d& out) noexcept {
    const Vec2d d1 = sub2(b1, a1);
    const Vec2d d2 = sub2(b2, a2);
    const double det = cross2(d1, d2);
    const double len1 = std::hypot(d1.x, d1.y);
    const double len2 = std::hypot(d2.x, d2.y);
    if (std::abs(det) <= 1e-9 * std::max(1e-12, len1 * len2)) return false;
    const double t = cross2(sub2(a2, a1), d2) / det;
    out = {a1.x + t * d1.x, a1.y + t * d1.y};
    return true;
}

/// Evaluate configured fillet radius at a 3D point.
inline double eval_radius_at(const BevelOptions& opt, const geom::Vec3d& p, double axis_min,
                             double axis_span, const geom::Vec3d& axis_unit) noexcept {
    if (opt.radius_cb != nullptr) {
        return std::max(0.0, opt.radius_cb(p, opt.radius_user));
    }
    if (opt.variable_radius && axis_span > 1e-12) {
        const double t = std::clamp((ddg::v_dot(p, axis_unit) - axis_min) / axis_span, 0.0, 1.0);
        return std::max(0.0, opt.radius * (1.0 - t) + opt.radius_end * t);
    }
    return std::max(0.0, opt.radius);
}

/// General topological B-Rep bevel & rolling-ball fillet supporting convex & non-convex meshes,
/// concave/reflex edges, variable radii, and genus >= 1 hollow faces (`MF=1` guaranteed).
inline BevelResult bevel_mesh_general_impl(const ddg::SurfaceMesh& m, const BevelOptions& opt) {
    BevelResult res;
    res.used_general_mode = true;
    if (m.empty()) return res;

    const std::size_t nv = m.vertices.size();
    const std::size_t nt = m.triangles.size();
    if (nv < 4 || nt < 4) return res;

    // 1. Compute axis range for variable-radius interpolation
    const geom::Vec3d axis_unit = (ddg::v_norm2(opt.var_axis) > 1e-18)
                                      ? ddg::v_normalize_safe(opt.var_axis)
                                      : geom::Vec3d{0.0, 0.0, 1.0};
    double axis_min = std::numeric_limits<double>::infinity();
    double axis_max = -std::numeric_limits<double>::infinity();
    for (const auto& p : m.vertices) {
        const double pr = ddg::v_dot(p, axis_unit);
        axis_min = std::min(axis_min, pr);
        axis_max = std::max(axis_max, pr);
    }
    const double axis_span = axis_max - axis_min;

    // 2. Build directed half-edge adjacency and triangle normals
    const auto dkey = [](std::uint32_t a, std::uint32_t b) noexcept -> std::uint64_t {
        return (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint64_t>(b);
    };
    const auto ukey = [](std::uint32_t a, std::uint32_t b) noexcept -> std::uint64_t {
        if (a > b) std::swap(a, b);
        return (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint64_t>(b);
    };

    std::vector<geom::Vec3d> tnorm(nt);
    std::vector<double> tarea(nt, 0.0);
    std::unordered_map<std::uint64_t, std::uint32_t> he_tri;
    he_tri.reserve(nt * 3);
    for (std::size_t ti = 0; ti < nt; ++ti) {
        const auto& t = m.triangles[ti];
        const geom::Vec3d cr = ddg::v_cross(ddg::v_sub(m.vertices[t[1]], m.vertices[t[0]]),
                                            ddg::v_sub(m.vertices[t[2]], m.vertices[t[0]]));
        const double len = ddg::v_norm(cr);
        tarea[ti] = 0.5 * len;
        tnorm[ti] = (len > 1e-18) ? ddg::v_scale(cr, 1.0 / len) : geom::Vec3d{0.0, 0.0, 1.0};
        for (int k = 0; k < 3; ++k) {
            const std::uint32_t u = t[k];
            const std::uint32_t v = t[(k + 1) % 3];
            if (!he_tri.emplace(dkey(u, v), static_cast<std::uint32_t>(ti)).second) {
                return res;  // non-manifold input
            }
        }
    }

    // Verify closed 2-manifold input (every directed edge has an opposite twin)
    std::vector<std::array<std::uint32_t, 3>> tri_adj(nt);
    for (std::size_t ti = 0; ti < nt; ++ti) {
        const auto& t = m.triangles[ti];
        for (int k = 0; k < 3; ++k) {
            const auto it = he_tri.find(dkey(t[(k + 1) % 3], t[k]));
            if (it == he_tri.end()) return res;  // open boundary
            tri_adj[ti][k] = it->second;
        }
    }

    // 3. Flood-fill coplanar triangles into B-Rep planar faces
    std::vector<std::uint32_t> tri_face(nt, 0xFFFFFFFFu);
    std::vector<geom::Vec3d> face_normal;
    std::vector<geom::Vec3d> face_origin;
    std::vector<std::vector<std::uint32_t>> face_tris;
    std::vector<std::uint32_t> bfs;
    bfs.reserve(nt);

    for (std::size_t ti = 0; ti < nt; ++ti) {
        if (tri_face[ti] != 0xFFFFFFFFu) continue;
        const auto fid = static_cast<std::uint32_t>(face_normal.size());
        const geom::Vec3d seed_n = tnorm[ti];
        tri_face[ti] = fid;
        bfs.clear();
        bfs.push_back(static_cast<std::uint32_t>(ti));
        std::size_t head = 0;
        geom::Vec3d n_sum{0.0, 0.0, 0.0};
        std::vector<std::uint32_t> ftris;
        while (head < bfs.size()) {
            const std::uint32_t cur = bfs[head++];
            ftris.push_back(cur);
            n_sum = ddg::v_add(n_sum, ddg::v_scale(tnorm[cur], std::max(tarea[cur], 1e-12)));
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t nb = tri_adj[cur][k];
                if (tri_face[nb] != 0xFFFFFFFFu) continue;
                if (ddg::v_dot(tnorm[nb], seed_n) >= opt.coplanar_cos_tol) {
                    tri_face[nb] = fid;
                    bfs.push_back(nb);
                }
            }
        }
        face_normal.push_back(ddg::v_normalize_safe(n_sum));
        face_origin.push_back(m.vertices[m.triangles[ti][0]]);
        face_tris.push_back(std::move(ftris));
    }

    const std::size_t n_faces = face_normal.size();
    if (n_faces < 4) return res;

    // Count distinct B-Rep faces incident to each original vertex
    std::vector<std::vector<std::uint32_t>> orig_vert_faces(nv);
    for (std::size_t ti = 0; ti < nt; ++ti) {
        const std::uint32_t fid = tri_face[ti];
        for (int k = 0; k < 3; ++k) {
            auto& vf = orig_vert_faces[m.triangles[ti][k]];
            if (std::find(vf.begin(), vf.end(), fid) == vf.end()) vf.push_back(fid);
        }
    }

    // 4. Extract simplified boundary loops per B-Rep face (preserving all >= 3-face corner
    // vertices and direction changes; supports outer CCW + inner CW hole loops!)
    struct BRepLoop {
        std::vector<std::uint32_t> verts;      // original vertex IDs
        std::vector<std::uint32_t> adj_faces;  // adjacent B-Rep face across edge (verts[k] -> next)
        std::vector<std::uint32_t> edge_ids;   // canonical B-Rep edge index
        bool is_hole = false;
    };
    struct BRepFace {
        geom::Vec3d n{0.0, 0.0, 1.0};
        geom::Vec3d origin{0.0, 0.0, 0.0};
        geom::Vec3d b1{1.0, 0.0, 0.0};
        geom::Vec3d b2{0.0, 1.0, 0.0};
        std::vector<BRepLoop> loops;
    };
    std::vector<BRepFace> bfaces(n_faces);

    for (std::size_t f = 0; f < n_faces; ++f) {
        BRepFace& bf = bfaces[f];
        bf.n = face_normal[f];
        bf.origin = face_origin[f];
        make_plane_basis(bf.n, bf.b1, bf.b2);

        struct BdEdge {
            std::uint32_t u;
            std::uint32_t v;
            std::uint32_t adj_f;
            bool used = false;
        };
        std::vector<BdEdge> bedges;
        std::unordered_map<std::uint32_t, std::vector<std::size_t>> out_map;
        for (std::uint32_t ti : face_tris[f]) {
            const auto& t = m.triangles[ti];
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t nb_f = tri_face[tri_adj[ti][k]];
                if (nb_f == f) continue;
                const std::uint32_t u = t[k];
                const std::uint32_t v = t[(k + 1) % 3];
                const std::size_t idx = bedges.size();
                bedges.push_back({u, v, nb_f, false});
                out_map[u].push_back(idx);
            }
        }

        // Chain boundary edges into closed loops
        for (std::size_t i = 0; i < bedges.size(); ++i) {
            if (bedges[i].used) continue;
            std::vector<std::uint32_t> lverts;
            std::vector<std::uint32_t> ladj;
            std::size_t cur = i;
            const std::uint32_t start_v = bedges[i].u;
            std::size_t guard = bedges.size() + 2;
            while (guard-- > 0) {
                bedges[cur].used = true;
                lverts.push_back(bedges[cur].u);
                ladj.push_back(bedges[cur].adj_f);
                const std::uint32_t nxt_v = bedges[cur].v;
                if (nxt_v == start_v) break;
                const auto it = out_map.find(nxt_v);
                if (it == out_map.end()) return res;
                // Choose next unused outgoing edge (if pinch vertex, pick tightest CCW turn)
                std::size_t next_idx = bedges.size();
                if (it->second.size() == 1) {
                    if (!bedges[it->second[0]].used) next_idx = it->second[0];
                } else {
                    const geom::Vec3d prev_dir = ddg::v_normalize_safe(
                        ddg::v_sub(m.vertices[bedges[cur].u], m.vertices[nxt_v]));
                    const double a0 =
                        std::atan2(ddg::v_dot(prev_dir, bf.b2), ddg::v_dot(prev_dir, bf.b1));
                    double best_da = 10.0;
                    for (std::size_t cand : it->second) {
                        if (bedges[cand].used) continue;
                        const geom::Vec3d nd = ddg::v_normalize_safe(
                            ddg::v_sub(m.vertices[bedges[cand].v], m.vertices[nxt_v]));
                        double da = std::atan2(ddg::v_dot(nd, bf.b2), ddg::v_dot(nd, bf.b1)) - a0;
                        while (da <= 0.0) da += 2.0 * kPi;
                        if (da < best_da) {
                            best_da = da;
                            next_idx = cand;
                        }
                    }
                }
                if (next_idx >= bedges.size()) return res;
                cur = next_idx;
            }
            if (lverts.size() < 3) continue;

            // Simplify collinear intermediate vertices that belong to only 2 B-Rep faces and have
            // the same adjacent face on both sides
            bool changed = true;
            while (changed && lverts.size() > 3) {
                changed = false;
                const std::size_t mlen = lverts.size();
                for (std::size_t k = 0; k < mlen; ++k) {
                    const std::size_t kp = (k + mlen - 1) % mlen;
                    const std::size_t kn = (k + 1) % mlen;
                    const std::uint32_t vk = lverts[k];
                    if (orig_vert_faces[vk].size() != 2) continue;
                    if (ladj[kp] != ladj[k]) continue;
                    const geom::Vec3d d1 = ddg::v_sub(m.vertices[vk], m.vertices[lverts[kp]]);
                    const geom::Vec3d d2 = ddg::v_sub(m.vertices[lverts[kn]], m.vertices[vk]);
                    const double l1 = ddg::v_norm(d1);
                    const double l2 = ddg::v_norm(d2);
                    if (l1 > 1e-12 && l2 > 1e-12 && ddg::v_dot(d1, d2) / (l1 * l2) > 0.999999) {
                        lverts.erase(lverts.begin() + static_cast<std::ptrdiff_t>(k));
                        ladj.erase(ladj.begin() + static_cast<std::ptrdiff_t>(k));
                        changed = true;
                        break;
                    }
                }
            }

            std::vector<Vec2d> p2d;
            p2d.reserve(lverts.size());
            for (std::uint32_t vid : lverts) {
                const geom::Vec3d rel = ddg::v_sub(m.vertices[vid], bf.origin);
                p2d.push_back({ddg::v_dot(rel, bf.b1), ddg::v_dot(rel, bf.b2)});
            }
            BRepLoop lp;
            lp.verts = std::move(lverts);
            lp.adj_faces = std::move(ladj);
            lp.is_hole = (signed_area_2d(p2d) < 0.0);
            bf.loops.push_back(std::move(lp));
        }
    }

    // 5. Build canonical B-Rep edges between distinct faces
    struct BRepEdge {
        std::uint32_t u = 0;
        std::uint32_t v = 0;
        std::uint32_t face_L = 0;  // traverses u -> v
        std::uint32_t face_R = 0;  // traverses v -> u
        bool has_L = false;
        bool has_R = false;
        bool is_convex = true;
        bool beveled = false;
        double phi = 0.0;
        double len = 0.0;
        double r_u = 0.0;
        double r_v = 0.0;
        double s_u = 0.0;  // tangent setback at u
        double s_v = 0.0;  // tangent setback at v
        // Shared output vertex IDs along edge strip (at u and at v, size segs + 1 from L to R)
        std::vector<std::uint32_t> arc_u;
        std::vector<std::uint32_t> arc_v;
    };
    std::vector<BRepEdge> bedges;
    std::unordered_map<std::uint64_t, std::uint32_t> edge_map;

    for (std::size_t f = 0; f < n_faces; ++f) {
        for (auto& lp : bfaces[f].loops) {
            const std::size_t klen = lp.verts.size();
            lp.edge_ids.resize(klen);
            for (std::size_t k = 0; k < klen; ++k) {
                const std::uint32_t a = lp.verts[k];
                const std::uint32_t b = lp.verts[(k + 1) % klen];
                const std::uint64_t ek = ukey(a, b);
                auto it = edge_map.find(ek);
                std::uint32_t eid = 0;
                if (it == edge_map.end()) {
                    eid = static_cast<std::uint32_t>(bedges.size());
                    BRepEdge e;
                    e.u = std::min(a, b);
                    e.v = std::max(a, b);
                    e.len = ddg::v_norm(ddg::v_sub(m.vertices[e.v], m.vertices[e.u]));
                    bedges.push_back(e);
                    edge_map.emplace(ek, eid);
                } else {
                    eid = it->second;
                }
                lp.edge_ids[k] = eid;
                if (a == bedges[eid].u && b == bedges[eid].v) {
                    bedges[eid].face_L = static_cast<std::uint32_t>(f);
                    bedges[eid].has_L = true;
                } else {
                    bedges[eid].face_R = static_cast<std::uint32_t>(f);
                    bedges[eid].has_R = true;
                }
            }
        }
    }

    const double sharp_rad = opt.sharp_angle_deg * kPi / 180.0;
    const int segs = std::clamp(opt.segments, 1, 16);

    // Track minimum incident edge length per original vertex for safe setback clamping
    std::vector<double> min_vert_edge_len(nv, std::numeric_limits<double>::infinity());
    for (const auto& e : bedges) {
        if (!e.has_L || !e.has_R) return res;
        min_vert_edge_len[e.u] = std::min(min_vert_edge_len[e.u], e.len);
        min_vert_edge_len[e.v] = std::min(min_vert_edge_len[e.v], e.len);
    }

    // Also compute per-face minimum non-adjacent edge separation (thin-wall guard)
    std::vector<double> face_max_inset(n_faces, std::numeric_limits<double>::infinity());
    for (std::size_t f = 0; f < n_faces; ++f) {
        const auto& bf = bfaces[f];
        for (const auto& lp : bf.loops) {
            const std::size_t klen = lp.verts.size();
            for (std::size_t k = 0; k < klen; ++k) {
                const double el = bedges[lp.edge_ids[k]].len;
                face_max_inset[f] = std::min(face_max_inset[f], 0.42 * el);
            }
        }
    }

    // Classify every B-Rep edge (convex vs concave, sharp vs smooth, variable radius & setback)
    std::size_t any_beveled = 0;
    for (auto& e : bedges) {
        const geom::Vec3d& nL = bfaces[e.face_L].n;
        const geom::Vec3d& nR = bfaces[e.face_R].n;
        const double cos_phi = std::clamp(ddg::v_dot(nL, nR), -1.0, 1.0);
        e.phi = std::acos(cos_phi);
        const geom::Vec3d dir = ddg::v_sub(m.vertices[e.v], m.vertices[e.u]);
        // face_L traverses u -> v, face_R traverses v -> u:
        // dot(nL x nR, v - u) > 0 => CONVEX, < 0 => CONCAVE (REFLEX)
        e.is_convex = (ddg::v_dot(ddg::v_cross(nL, nR), dir) >= 0.0);

        const bool want =
            (e.phi >= sharp_rad) && (e.phi < kPi - 1e-4) &&
            ((e.is_convex && opt.bevel_convex) || (!e.is_convex && opt.bevel_concave));
        if (!want) continue;

        double ru = eval_radius_at(opt, m.vertices[e.u], axis_min, axis_span, axis_unit);
        double rv = eval_radius_at(opt, m.vertices[e.v], axis_min, axis_span, axis_unit);
        if (ru <= 1e-9 && rv <= 1e-9) continue;

        const double tan_half = std::tan(0.5 * e.phi);
        double su = ru * tan_half;
        double sv = rv * tan_half;

        // Safe geometric clamping against adjacent edges & face width
        const double lim_face = std::min(face_max_inset[e.face_L], face_max_inset[e.face_R]);
        const double lim_u = std::min(lim_face, 0.42 * min_vert_edge_len[e.u]);
        const double lim_v = std::min(lim_face, 0.42 * min_vert_edge_len[e.v]);
        if (su > lim_u && su > 1e-12) {
            ru *= lim_u / su;
            su = lim_u;
        }
        if (sv > lim_v && sv > 1e-12) {
            rv *= lim_v / sv;
            sv = lim_v;
        }
        if (su + sv > 0.85 * e.len && (su + sv) > 1e-12) {
            const double sc = (0.85 * e.len) / (su + sv);
            su *= sc;
            sv *= sc;
            ru *= sc;
            rv *= sc;
        }
        if (su <= 1e-9 && sv <= 1e-9) continue;

        e.beveled = true;
        e.r_u = ru;
        e.r_v = rv;
        e.s_u = su;
        e.s_v = sv;
        ++any_beveled;
        ++res.sharp_edges_beveled;
        if (e.is_convex) {
            ++res.convex_edges_beveled;
        } else {
            ++res.concave_edges_beveled;
        }
    }

    if (any_beveled == 0) {
        res.mesh = m;
        res.ok = true;
        return res;
    }

    // 6. Compute exact inset corner positions p_{face, loop, k} on each B-Rep face plane
    // First compute raw inset points for every (face, loop, k)
    std::vector<std::vector<std::vector<geom::Vec3d>>> face_inset_pos(n_faces);
    for (std::size_t f = 0; f < n_faces; ++f) {
        const auto& bf = bfaces[f];
        face_inset_pos[f].resize(bf.loops.size());
        auto to2d = [&](const geom::Vec3d& p) noexcept -> Vec2d {
            const geom::Vec3d r = ddg::v_sub(p, bf.origin);
            return {ddg::v_dot(r, bf.b1), ddg::v_dot(r, bf.b2)};
        };
        auto to3d = [&](const Vec2d& q) noexcept -> geom::Vec3d {
            return ddg::v_add(bf.origin,
                              ddg::v_add(ddg::v_scale(bf.b1, q.x), ddg::v_scale(bf.b2, q.y)));
        };

        for (std::size_t li = 0; li < bf.loops.size(); ++li) {
            const auto& lp = bf.loops[li];
            const std::size_t klen = lp.verts.size();
            face_inset_pos[f][li].resize(klen);

            // Offset segment endpoints for each edge k = (verts[k] -> verts[k+1])
            std::vector<Vec2d> seg_a(klen), seg_b(klen);
            for (std::size_t k = 0; k < klen; ++k) {
                const std::uint32_t va = lp.verts[k];
                const std::uint32_t vb = lp.verts[(k + 1) % klen];
                const auto& e = bedges[lp.edge_ids[k]];
                const double sa = e.beveled ? ((va == e.u) ? e.s_u : e.s_v) : 0.0;
                const double sb = e.beveled ? ((vb == e.u) ? e.s_u : e.s_v) : 0.0;

                const Vec2d pa = to2d(m.vertices[va]);
                const Vec2d pb = to2d(m.vertices[vb]);
                const double dx = pb.x - pa.x;
                const double dy = pb.y - pa.y;
                const double l = std::hypot(dx, dy);
                // Inward normal in right-handed (b1, b2) for CCW outer / CW hole: (-dy, dx) / l
                const Vec2d uin = (l > 1e-15) ? Vec2d{-dy / l, dx / l} : Vec2d{0.0, 0.0};
                seg_a[k] = {pa.x + sa * uin.x, pa.y + sa * uin.y};
                seg_b[k] = {pb.x + sb * uin.x, pb.y + sb * uin.y};
            }

            for (std::size_t k = 0; k < klen; ++k) {
                const std::size_t kp = (k + klen - 1) % klen;
                Vec2d inter{};
                if (intersect_lines_2d(seg_a[kp], seg_b[kp], seg_a[k], seg_b[k], inter)) {
                    face_inset_pos[f][li][k] = to3d(inter);
                } else {
                    const Vec2d mid{0.5 * (seg_b[kp].x + seg_a[k].x),
                                    0.5 * (seg_b[kp].y + seg_a[k].y)};
                    face_inset_pos[f][li][k] = to3d(mid);
                }
            }
        }
    }

    // Map (face, orig_vert) -> (loop_idx, corner_idx) for fast lookup
    struct LoopRef {
        std::uint32_t loop_idx = 0;
        std::uint32_t k_idx = 0;
    };
    std::vector<std::unordered_map<std::uint32_t, LoopRef>> face_vref(n_faces);
    for (std::size_t f = 0; f < n_faces; ++f) {
        for (std::size_t li = 0; li < bfaces[f].loops.size(); ++li) {
            const auto& lp = bfaces[f].loops[li];
            for (std::size_t k = 0; k < lp.verts.size(); ++k) {
                face_vref[f][lp.verts[k]] = {static_cast<std::uint32_t>(li),
                                             static_cast<std::uint32_t>(k)};
            }
        }
    }

    // 7. Build cyclic fan of incident edges & faces around every B-Rep vertex
    // Collect active B-Rep vertices (those appearing in at least one loop)
    std::vector<std::vector<std::uint32_t>> vert_inc_edges(nv);
    for (std::uint32_t eid = 0; eid < static_cast<std::uint32_t>(bedges.size()); ++eid) {
        vert_inc_edges[bedges[eid].u].push_back(eid);
        vert_inc_edges[bedges[eid].v].push_back(eid);
    }

    // Output mesh buffers
    ddg::SurfaceMesh out;
    auto add_vert = [&](const geom::Vec3d& p) -> std::uint32_t {
        const auto id = static_cast<std::uint32_t>(out.vertices.size());
        out.vertices.push_back(p);
        return id;
    };

    // For every (face, loop, k), store the vertex IDs replacing corner k in the inset face loop.
    // Normally 1 vertex ID; for an unbeveled-unbeveled cap face at a vertex with 1 beveled edge,
    // it receives the exact arc vertices (s + 1 IDs), making partial/concave-only fillets 100%
    // planar and watertight!
    std::vector<std::vector<std::vector<std::vector<std::uint32_t>>>> face_corner_vids(n_faces);
    for (std::size_t f = 0; f < n_faces; ++f) {
        face_corner_vids[f].resize(bfaces[f].loops.size());
        for (std::size_t li = 0; li < bfaces[f].loops.size(); ++li) {
            face_corner_vids[f][li].resize(bfaces[f].loops[li].verts.size());
        }
    }

    // Allocate exact shared vertex IDs for every corner around each B-Rep vertex `v`
    struct CornerFan {
        // Cyclic CCW order around v: edge_i separates face_i (incoming to v on edge_i) and
        // face_{i+1} (outgoing from v on edge_i).
        std::vector<std::uint32_t> faces;
        std::vector<std::uint32_t> edges;
        bool valid = false;
    };
    std::vector<CornerFan> vert_fans(nv);

    // Helper: for an edge `eid` leaving vertex `v`, return (face_right, face_left) where
    // face_right traverses (other -> v) and face_left traverses (v -> other).
    auto edge_lr_from = [&](std::uint32_t eid,
                            std::uint32_t v) noexcept -> std::pair<std::uint32_t, std::uint32_t> {
        const auto& e = bedges[eid];
        if (e.u == v) {
            return {e.face_R, e.face_L};
        }
        return {e.face_L, e.face_R};
    };

    // Per-vertex cyclic ordering & shared vertex allocation
    for (std::uint32_t v = 0; v < static_cast<std::uint32_t>(nv); ++v) {
        const auto& inc = vert_inc_edges[v];
        if (inc.empty()) continue;

        // Walk the cyclic fan around v: from edge e_cur -> left face f_next -> edge entering v on
        // f_next? Let's trace:
        // On face F, corner v has incoming edge e_in (entering v: other -> v) and outgoing edge
        // e_out (leaving v: v -> other2).
        // Therefore: face F is `face_right` of e_in, and `face_left` of e_out!
        // Wait: check! If e_in enters v on F (so F traverses other -> v), then viewed from
        // v->other, F is on the RIGHT (`face_right` of e_in). And F traverses v -> other2 on e_out,
        // so viewed from v->other2, F is on the LEFT (`face_left` of e_out). Let's order fan so:
        //   face[i] has incoming edge = edge[i] and outgoing edge = edge[(i+1) % d] !
        // Wait: across edge[i] (viewed from v outward), face[i] is on the RIGHT (traverses
        // other->v) and face[(i-1+d)%d] is on the LEFT (traverses v->other)! Let's build: map
        // face_id -> outgoing edge from v on face_id.
        const std::size_t d = inc.size();
        CornerFan fan;
        fan.edges.reserve(d);
        fan.faces.reserve(d);

        std::uint32_t cur_e = inc[0];
        bool ok_cycle = true;
        for (std::size_t step = 0; step < d; ++step) {
            const auto [f_right, f_left] = edge_lr_from(cur_e, v);
            fan.edges.push_back(cur_e);
            fan.faces.push_back(f_right);  // f_right has incoming edge cur_e!
            // Find outgoing edge of f_right at vertex v
            const auto it_ref = face_vref[f_right].find(v);
            if (it_ref == face_vref[f_right].end()) {
                ok_cycle = false;
                break;
            }
            const auto& lp = bfaces[f_right].loops[it_ref->second.loop_idx];
            const std::uint32_t next_e = lp.edge_ids[it_ref->second.k_idx];
            cur_e = next_e;
        }
        if (!ok_cycle || cur_e != inc[0]) {
            // Non-simple pinch vertex fallback: abort general bevel safely
            return res;
        }
        fan.valid = true;

        std::size_t n_bev = 0;
        for (std::uint32_t eid : fan.edges) {
            if (bedges[eid].beveled) ++n_bev;
        }

        // Case 0: no incident beveled edges -> share one original vertex ID
        if (n_bev == 0) {
            const std::uint32_t vid = add_vert(m.vertices[v]);
            for (std::size_t i = 0; i < d; ++i) {
                const std::uint32_t f = fan.faces[i];
                const auto ref = face_vref[f][v];
                face_corner_vids[f][ref.loop_idx][ref.k_idx] = {vid};
            }
            vert_fans[v] = std::move(fan);
            continue;
        }

        // Compute exact shared corner vertex position for every face f_i in the fan, ensuring
        // any two faces separated by an UNBEVELED edge share the exact same vertex ID!
        // Group consecutive faces connected by unbeveled edges into equivalence classes.
        // Note: fan.edges[i] lies between fan.faces[(i + d - 1) % d] (left) and fan.faces[i]
        // (right).
        std::vector<int> group_id(d, -1);
        int n_groups = 0;
        // Start right after a beveled edge so groups don't wrap around
        std::size_t start_i = 0;
        for (std::size_t i = 0; i < d; ++i) {
            if (bedges[fan.edges[i]].beveled) {
                start_i = i;
                break;
            }
        }
        for (std::size_t step = 0; step < d; ++step) {
            const std::size_t i = (start_i + step) % d;
            if (step == 0 || bedges[fan.edges[i]].beveled) {
                group_id[i] = n_groups++;
            } else {
                group_id[i] = n_groups - 1;
            }
        }

        // Special clean case: single beveled edge at a 3-valence vertex (e.g. concave-only fillet
        // on an L-bracket!). Here d == 3, n_bev == 1, so n_groups == 1? No: there is 1 beveled
        // edge `e_bev = fan.edges[start_i]`, separating:
        //   f_L = fan.faces[(start_i + d - 1) % d]  (left of e_bev)
        //   f_R = fan.faces[start_i]                (right of e_bev)
        //   f_cap = fan.faces[(start_i + 1) % d]    (neither incoming nor outgoing is beveled!)
        // Wait: on f_R, incoming edge is e_bev (beveled) and outgoing edge is e1 (unbeveled) ->
        //   inset point p_R slides along e1!
        // On f_L, incoming edge is e2 (unbeveled) and outgoing edge is e_bev (beveled) ->
        //   inset point p_L slides along e2!
        // On f_cap, incoming edge is e1 (unbeveled) and outgoing edge is e2 (unbeveled) ->
        //   f_cap directly absorbs the circular arc from p_R to p_L!
        if (n_bev == 1 && d == 3) {
            const std::uint32_t eid = fan.edges[start_i];
            auto& e = bedges[eid];
            const std::uint32_t f_R = fan.faces[start_i];
            const std::uint32_t f_cap = fan.faces[(start_i + 1) % 3];
            const std::uint32_t f_L = fan.faces[(start_i + 2) % 3];

            const auto ref_R = face_vref[f_R][v];
            const auto ref_L = face_vref[f_L][v];
            const auto ref_cap = face_vref[f_cap][v];

            const geom::Vec3d p_R = face_inset_pos[f_R][ref_R.loop_idx][ref_R.k_idx];
            const geom::Vec3d p_L = face_inset_pos[f_L][ref_L.loop_idx][ref_L.k_idx];
            const double w = std::cos(0.5 * e.phi);

            // Build arc from L -> R (edge's canonical face_L to face_R order!)
            // Wait: edge_lr_from(eid, v) gave f_R on right and f_L on left of (v -> other).
            // If e.u == v: edge u->v is (v -> other), so e.face_L == f_L and e.face_R == f_R!
            // If e.v == v: edge u->v is (other -> v), so e.face_L == f_R and e.face_R == f_L!
            const std::uint32_t vid_L = add_vert(p_L);
            const std::uint32_t vid_R = add_vert(p_R);
            std::vector<std::uint32_t> arc_R_to_L(static_cast<std::size_t>(segs) + 1);
            arc_R_to_L[0] = vid_R;
            arc_R_to_L[static_cast<std::size_t>(segs)] = vid_L;
            for (int s = 1; s < segs; ++s) {
                const double t = static_cast<double>(s) / static_cast<double>(segs);
                const geom::Vec3d pt = eval_rational_quad_arc(p_R, m.vertices[v], p_L, w, t);
                arc_R_to_L[static_cast<std::size_t>(s)] = add_vert(pt);
            }

            // Store canonical arc (face_L -> face_R) on edge `e`
            auto& dst_arc = (e.u == v) ? e.arc_u : e.arc_v;
            dst_arc.resize(static_cast<std::size_t>(segs) + 1);
            if (e.u == v) {
                // e.face_L == f_L, e.face_R == f_R -> reverse of arc_R_to_L
                for (int s = 0; s <= segs; ++s) {
                    dst_arc[static_cast<std::size_t>(s)] =
                        arc_R_to_L[static_cast<std::size_t>(segs - s)];
                }
            } else {
                // e.face_L == f_R, e.face_R == f_L -> same as arc_R_to_L
                dst_arc = arc_R_to_L;
            }

            face_corner_vids[f_R][ref_R.loop_idx][ref_R.k_idx] = {vid_R};
            face_corner_vids[f_L][ref_L.loop_idx][ref_L.k_idx] = {vid_L};
            // On f_cap: incoming edge is e1 (from f_R -> vid_R), outgoing edge is e2 (to f_L ->
            // vid_L), so f_cap traverses vid_R -> ... -> vid_L!
            face_corner_vids[f_cap][ref_cap.loop_idx][ref_cap.k_idx] = arc_R_to_L;
            // Mark fan invalid so no separate corner patch is emitted at v
            fan.valid = false;
            vert_fans[v] = std::move(fan);
            continue;
        }

        // General case (n_bev >= 2, or d >= 4):
        // Each equivalence group of faces separated by unbeveled edges gets ONE shared vertex ID!
        // For a group containing 1 face, its position is that face's exact inset position.
        // For a group containing >= 2 faces (separated by unbeveled edge(s)), take the position
        // from the face adjacent to a beveled edge (or average if both ends of the group touch
        // beveled edges).
        std::vector<std::uint32_t> group_vid(static_cast<std::size_t>(n_groups), 0xFFFFFFFFu);
        for (int g = 0; g < n_groups; ++g) {
            geom::Vec3d p_sum{0.0, 0.0, 0.0};
            int p_cnt = 0;
            for (std::size_t i = 0; i < d; ++i) {
                if (group_id[i] != g) continue;
                const std::uint32_t f = fan.faces[i];
                const auto ref = face_vref[f][v];
                const bool in_bev = bedges[fan.edges[i]].beveled;
                const bool out_bev = bedges[fan.edges[(i + 1) % d]].beveled;
                if (in_bev || out_bev) {
                    p_sum = ddg::v_add(p_sum, face_inset_pos[f][ref.loop_idx][ref.k_idx]);
                    ++p_cnt;
                }
            }
            if (p_cnt == 0) {
                for (std::size_t i = 0; i < d; ++i) {
                    if (group_id[i] != g) continue;
                    const std::uint32_t f = fan.faces[i];
                    const auto ref = face_vref[f][v];
                    p_sum = ddg::v_add(p_sum, face_inset_pos[f][ref.loop_idx][ref.k_idx]);
                    ++p_cnt;
                }
            }
            group_vid[static_cast<std::size_t>(g)] =
                add_vert(ddg::v_scale(p_sum, 1.0 / static_cast<double>(std::max(1, p_cnt))));
        }

        for (std::size_t i = 0; i < d; ++i) {
            const std::uint32_t f = fan.faces[i];
            const auto ref = face_vref[f][v];
            face_corner_vids[f][ref.loop_idx][ref.k_idx] = {
                group_vid[static_cast<std::size_t>(group_id[i])]};
        }

        // Allocate interior arc vertices for every incident beveled edge at vertex v
        for (std::size_t i = 0; i < d; ++i) {
            const std::uint32_t eid = fan.edges[i];
            auto& e = bedges[eid];
            if (!e.beveled) continue;

            // fan.edges[i] separates f_left = fan.faces[(i+d-1)%d] and f_right = fan.faces[i]
            const std::uint32_t vid_fL =
                group_vid[static_cast<std::size_t>(group_id[(i + d - 1) % d])];
            const std::uint32_t vid_fR = group_vid[static_cast<std::size_t>(group_id[i])];
            const geom::Vec3d p_fL = out.vertices[vid_fL];
            const geom::Vec3d p_fR = out.vertices[vid_fR];

            // Compute exact tangent control point P_C on the sharp edge line for rational circular
            // arc: project midpoint of (p_fL, p_fR) onto original edge line (u -> v)
            const geom::Vec3d ed =
                ddg::v_normalize_safe(ddg::v_sub(m.vertices[e.v], m.vertices[e.u]));
            const geom::Vec3d mid = ddg::v_scale(ddg::v_add(p_fL, p_fR), 0.5);
            const double proj = ddg::v_dot(ddg::v_sub(mid, m.vertices[v]), ed);
            const geom::Vec3d p_ctrl = ddg::v_add(m.vertices[v], ddg::v_scale(ed, proj));
            const double w = std::cos(0.5 * e.phi);

            // Build arc in canonical (e.face_L -> e.face_R) order
            const bool same_order = (e.u == v);  // e.face_L == f_left, e.face_R == f_right
            const std::uint32_t v0 = same_order ? vid_fL : vid_fR;
            const std::uint32_t v1 = same_order ? vid_fR : vid_fL;
            const geom::Vec3d& q0 = out.vertices[v0];
            const geom::Vec3d& q1 = out.vertices[v1];

            auto& dst_arc = (e.u == v) ? e.arc_u : e.arc_v;
            dst_arc.resize(static_cast<std::size_t>(segs) + 1);
            dst_arc[0] = v0;
            dst_arc[static_cast<std::size_t>(segs)] = v1;
            for (int s = 1; s < segs; ++s) {
                const double t = static_cast<double>(s) / static_cast<double>(segs);
                const geom::Vec3d pt = eval_rational_quad_arc(q0, p_ctrl, q1, w, t);
                dst_arc[static_cast<std::size_t>(s)] = add_vert(pt);
            }
        }

        vert_fans[v] = std::move(fan);
    }

    // 8. Emit triangulated inset B-Rep faces (handles arbitrary non-convex polygons & holes!)
    for (std::size_t f = 0; f < n_faces; ++f) {
        const auto& bf = bfaces[f];
        auto to2d = [&](const geom::Vec3d& p) noexcept -> Vec2d {
            const geom::Vec3d r = ddg::v_sub(p, bf.origin);
            return {ddg::v_dot(r, bf.b1), ddg::v_dot(r, bf.b2)};
        };

        std::vector<std::uint32_t> outer_ids;
        std::vector<Vec2d> outer_pts;
        std::vector<std::vector<std::uint32_t>> hole_ids;
        std::vector<std::vector<Vec2d>> hole_pts;

        for (std::size_t li = 0; li < bf.loops.size(); ++li) {
            const auto& lp = bf.loops[li];
            std::vector<std::uint32_t> lids;
            std::vector<Vec2d> lpts;
            for (std::size_t k = 0; k < lp.verts.size(); ++k) {
                for (std::uint32_t vid : face_corner_vids[f][li][k]) {
                    if (!lids.empty() && lids.back() == vid) continue;
                    lids.push_back(vid);
                    lpts.push_back(to2d(out.vertices[vid]));
                }
            }
            if (lids.size() >= 2 && lids.front() == lids.back()) {
                lids.pop_back();
                lpts.pop_back();
            }
            if (lids.size() < 3) continue;

            if (lp.is_hole) {
                hole_ids.push_back(std::move(lids));
                hole_pts.push_back(std::move(lpts));
            } else {
                if (outer_ids.empty()) {
                    outer_ids = std::move(lids);
                    outer_pts = std::move(lpts);
                } else {
                    // Rare multi-outer disconnected planar face: triangulate immediately
                    triangulate_polygon_2d(lids, lpts, out.triangles);
                }
            }
        }
        if (!outer_ids.empty()) {
            if (!hole_ids.empty()) {
                splice_holes_2d(outer_ids, outer_pts, hole_ids, hole_pts);
            }
            triangulate_polygon_2d(outer_ids, outer_pts, out.triangles);
        }
    }

    // 9. Emit beveled edge strips (exact half-edge cancellation with face_L and face_R!)
    // On edge e = (u -> v):
    //   face_L uses half-edge (arc_u[0] -> arc_v[0]), so strip uses (arc_v[0] -> arc_u[0])!
    //   face_R uses half-edge (arc_v[s] -> arc_u[s]), so strip uses (arc_u[s] -> arc_v[s])!
    //   Each quad strip k in [0..segs-1] has vertices:
    //     a = arc_u[k], b = arc_u[k+1], c = arc_v[k+1], d = arc_v[k]
    //   Orientation (a, b, c) and (a, c, d):
    //     at k = 0: uses (d -> a) = (arc_v[0] -> arc_u[0]) -> EXACT OPPOSITE of face_L!
    //     at k = segs-1: uses (b -> c) = (arc_u[s] -> arc_v[s]) -> EXACT OPPOSITE of face_R!
    //     at u end: uses (arc_u[k] -> arc_u[k+1]) -> corner patch at u uses (arc_u[k+1] ->
    //     arc_u[k])! at v end: uses (arc_v[k+1] -> arc_v[k]) -> corner patch at v uses (arc_v[k] ->
    //     arc_v[k+1])!
    for (const auto& e : bedges) {
        if (!e.beveled) continue;
        if (e.arc_u.size() != static_cast<std::size_t>(segs) + 1 ||
            e.arc_v.size() != static_cast<std::size_t>(segs) + 1) {
            return res;
        }
        for (int k = 0; k < segs; ++k) {
            const std::uint32_t a = e.arc_u[static_cast<std::size_t>(k)];
            const std::uint32_t b = e.arc_u[static_cast<std::size_t>(k + 1)];
            const std::uint32_t c = e.arc_v[static_cast<std::size_t>(k + 1)];
            const std::uint32_t d = e.arc_v[static_cast<std::size_t>(k)];
            if (a != b && b != c && c != a) out.triangles.push_back({a, b, c});
            if (a != c && c != d && d != a) out.triangles.push_back({a, c, d});
        }
    }

    // 10. Emit watertight corner patches at every vertex `v` with >= 2 beveled incident edges
    // Check orientation around `v`:
    //   Walking fan order i = 0 .. d-1:
    //   Edge `e = fan.edges[i]` separates `f_left = fan.faces[(i+d-1)%d]` and `f_right =
    //   fan.faces[i]`.
    //   - If e.u == v: edge strip at u used `(arc_u[k] -> arc_u[k+1])` (from f_left to f_right).
    //     Wait: our fan walks i -> i+1 which moves from f_right of edge[i] to f_right of edge[i+1],
    //     i.e., across edge[i] from f_left to f_right!
    //     So the boundary loop of the corner patch in REVERSE fan order (or going f_right -> f_left
    //     across every beveled edge!) cancels the edge strip half-edges EXACTLY!
    //   Let's verify both cases:
    //     Case e.u == v: e.face_L = f_left, e.face_R = f_right.
    //       Strip uses `arc_u[0] -> arc_u[1] -> ... -> arc_u[s]` (f_left -> f_right).
    //       So corner patch MUST traverse `arc_u[s] -> ... -> arc_u[1] -> arc_u[0]` (f_right ->
    //       f_left)!
    //     Case e.v == v: e.face_L = f_right, e.face_R = f_left.
    //       Strip uses `arc_v[s] -> ... -> arc_v[1] -> arc_v[0]` (f_left -> f_right).
    //       So corner patch MUST traverse `arc_v[0] -> arc_v[1] -> ... -> arc_v[s]` (f_right ->
    //       f_left)!
    //   IN BOTH CASES: traversing the fan in REVERSE (`i = d-1` down to `0`) moves `f_right ->
    //   f_left` across EVERY beveled edge, giving exact opposite half-edges to EVERY strip!
    for (std::uint32_t v = 0; v < static_cast<std::uint32_t>(nv); ++v) {
        const auto& fan = vert_fans[v];
        if (!fan.valid) continue;
        const std::size_t d = fan.edges.size();

        // Collect beveled sides in corner-patch boundary order (reverse fan: f_right -> f_left)
        std::vector<std::vector<std::uint32_t>> sides;
        for (std::size_t step = 0; step < d; ++step) {
            const std::size_t i = (d - 1) - step;
            const std::uint32_t eid = fan.edges[i];
            const auto& e = bedges[eid];
            if (!e.beveled) continue;
            std::vector<std::uint32_t> side(static_cast<std::size_t>(segs) + 1);
            if (e.u == v) {
                for (int s = 0; s <= segs; ++s) {
                    side[static_cast<std::size_t>(s)] = e.arc_u[static_cast<std::size_t>(segs - s)];
                }
            } else {
                for (int s = 0; s <= segs; ++s) {
                    side[static_cast<std::size_t>(s)] = e.arc_v[static_cast<std::size_t>(s)];
                }
            }
            sides.push_back(std::move(side));
        }

        if (sides.empty()) continue;

        // Build closed cyclic vertex loop around the corner
        std::vector<std::uint32_t> loop;
        for (const auto& sd : sides) {
            for (std::size_t k = 0; k + 1 < sd.size(); ++k) {
                if (!loop.empty() && loop.back() == sd[k]) continue;
                loop.push_back(sd[k]);
            }
        }
        if (loop.size() < 3) continue;

        if (sides.size() == 3 && segs >= 2 && opt.round_corners) {
            // Smooth 3-sided Coons / spherical triangular patch with `(segs+1)*(segs+2)/2` grid!
            // Side 0: A(0..s) from V0 to V1
            // Side 1: B(0..s) from V1 to V2
            // Side 2: C(0..s) from V2 to V0
            // Grid indexed by (i, j) with i >= 0, j >= 0, i + j <= s (k = s - i - j):
            //   - j = 0: Side 0, index i       (i = 0..s -> V0..V1)
            //   - k = 0 (i+j = s): Side 1, idx j (j = 0..s -> V1..V2)
            //   - i = 0: Side 2, idx (s - j)   (j = s..0 -> V2..V0)
            const auto& S0 = sides[0];
            const auto& S1 = sides[1];
            const auto& S2 = sides[2];
            const geom::Vec3d& P0 = out.vertices[S0[0]];
            const geom::Vec3d& P1 = out.vertices[S1[0]];
            const geom::Vec3d& P2 = out.vertices[S2[0]];

            // Optional exact rolling-ball sphere center for uniform convex 3-face corners
            bool have_sphere = false;
            geom::Vec3d c_ball{};
            double r_ball = 0.0;
            if (d == 3) {
                bool all_conv = true;
                double r_min = 1e30, r_max = 0.0;
                for (std::uint32_t eid : fan.edges) {
                    const auto& e = bedges[eid];
                    if (!e.is_convex) all_conv = false;
                    const double rv = (e.u == v) ? e.r_u : e.r_v;
                    r_min = std::min(r_min, rv);
                    r_max = std::max(r_max, rv);
                }
                if (all_conv && r_min > 1e-9 && (r_max - r_min) < 1e-4 * r_max) {
                    const double r0 = 0.5 * (r_min + r_max);
                    const PlaneEq q0{bfaces[fan.faces[0]].n,
                                     ddg::v_dot(bfaces[fan.faces[0]].n, m.vertices[v]) - r0};
                    const PlaneEq q1{bfaces[fan.faces[1]].n,
                                     ddg::v_dot(bfaces[fan.faces[1]].n, m.vertices[v]) - r0};
                    const PlaneEq q2{bfaces[fan.faces[2]].n,
                                     ddg::v_dot(bfaces[fan.faces[2]].n, m.vertices[v]) - r0};
                    if (intersect_3_planes(q0, q1, q2, c_ball)) {
                        have_sphere = true;
                        r_ball = r0;
                    }
                }
            }

            std::vector<std::vector<std::uint32_t>> grid(static_cast<std::size_t>(segs) + 1);
            for (int i = 0; i <= segs; ++i) {
                grid[static_cast<std::size_t>(i)].resize(static_cast<std::size_t>(segs - i + 1));
            }
            for (int i = 0; i <= segs; ++i) {
                for (int j = 0; j <= segs - i; ++j) {
                    const int k = segs - i - j;
                    if (j == 0) {
                        grid[static_cast<std::size_t>(i)][0] = S0[static_cast<std::size_t>(i)];
                    } else if (k == 0) {
                        grid[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] =
                            S1[static_cast<std::size_t>(j)];
                    } else if (i == 0) {
                        grid[static_cast<std::size_t>(0)][static_cast<std::size_t>(j)] =
                            S2[static_cast<std::size_t>(segs - j)];
                    } else {
                        // Interior vertex: exact Coons triangular blend of the 3 boundary arcs
                        const double u = static_cast<double>(i) / static_cast<double>(segs);
                        const double wv = static_cast<double>(j) / static_cast<double>(segs);
                        const double wk = static_cast<double>(k) / static_cast<double>(segs);
                        // Linear boundary points along each side at proportional parameter
                        auto sample_side = [&](const std::vector<std::uint32_t>& sd,
                                               double t) -> geom::Vec3d {
                            const double pos = std::clamp(t, 0.0, 1.0) * static_cast<double>(segs);
                            const int idx = std::clamp(static_cast<int>(pos), 0, segs - 1);
                            const double f = pos - static_cast<double>(idx);
                            return ddg::v_add(
                                ddg::v_scale(out.vertices[sd[static_cast<std::size_t>(idx)]],
                                             1.0 - f),
                                ddg::v_scale(out.vertices[sd[static_cast<std::size_t>(idx + 1)]],
                                             f));
                        };
                        const geom::Vec3d b0 = sample_side(S0, u / (u + wk));
                        const geom::Vec3d b1 = sample_side(S1, wv / (u + wv));
                        const geom::Vec3d b2 = sample_side(S2, wk / (wv + wk));
                        const geom::Vec3d lin =
                            ddg::v_add(ddg::v_scale(P0, wk),
                                       ddg::v_add(ddg::v_scale(P1, u), ddg::v_scale(P2, wv)));
                        // Barnhill-Birkhoff-Gordon triangular Coons patch (C0 exact on all 3 sides)
                        geom::Vec3d pt = ddg::v_sub(
                            ddg::v_add(
                                ddg::v_scale(b0, 1.0 - wv),
                                ddg::v_add(ddg::v_scale(b1, 1.0 - wk), ddg::v_scale(b2, 1.0 - u))),
                            lin);
                        if (have_sphere) {
                            const geom::Vec3d dir = ddg::v_normalize_safe(ddg::v_sub(pt, c_ball));
                            if (ddg::v_norm2(dir) > 0.25) {
                                pt = ddg::v_add(c_ball, ddg::v_scale(dir, r_ball));
                            }
                        }
                        grid[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] =
                            add_vert(pt);
                    }
                }
            }

            // Emit upward & downward triangles of the triangular grid
            // Check boundary orientation of (0,0) -> (1,0) -> (0,1):
            //   (0,0) = S0[0], (1,0) = S0[1], (0,1) = S2[s-1].
            //   Boundary edge along j=0 is (i,0) -> (i+1,0) = S0[i] -> S0[i+1] (EXACT corner loop!)
            //   Boundary edge along k=0 is (i,s-i) -> (i-1,s-i+1) = S1[j] -> S1[j+1] (EXACT!)
            //   Boundary edge along i=0 is (0,j) -> (0,j-1) = S2[s-j] -> S2[s-j+1] (EXACT!)
            for (int i = 0; i < segs; ++i) {
                for (int j = 0; j < segs - i; ++j) {
                    const std::uint32_t v00 =
                        grid[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
                    const std::uint32_t v10 =
                        grid[static_cast<std::size_t>(i + 1)][static_cast<std::size_t>(j)];
                    const std::uint32_t v01 =
                        grid[static_cast<std::size_t>(i)][static_cast<std::size_t>(j + 1)];
                    out.triangles.push_back({v00, v10, v01});
                    if (i + j + 1 < segs) {
                        const std::uint32_t v11 =
                            grid[static_cast<std::size_t>(i + 1)][static_cast<std::size_t>(j + 1)];
                        out.triangles.push_back({v10, v11, v01});
                    }
                }
            }
            ++res.corners_rounded;
        } else if (loop.size() == 3) {
            out.triangles.push_back({loop[0], loop[1], loop[2]});
            ++res.corners_rounded;
        } else {
            // General m-gon corner patch: smooth centroid fan matching exact loop orientation
            geom::Vec3d c{0.0, 0.0, 0.0};
            for (std::uint32_t vid : loop) c = ddg::v_add(c, out.vertices[vid]);
            c = ddg::v_scale(c, 1.0 / static_cast<double>(loop.size()));
            if (segs >= 2 && opt.round_corners) {
                // Gently nudge centroid along corner outward/inward blend toward original vertex
                // for smooth convex/concave dome rounding
                const double alpha = 0.25 * (1.0 - 1.0 / static_cast<double>(segs));
                c = ddg::v_add(ddg::v_scale(c, 1.0 - alpha), ddg::v_scale(m.vertices[v], alpha));
            }
            const std::uint32_t vc = add_vert(c);
            const std::size_t ln = loop.size();
            for (std::size_t k = 0; k < ln; ++k) {
                const std::uint32_t a = loop[k];
                const std::uint32_t b = loop[(k + 1) % ln];
                if (a != b) out.triangles.push_back({a, b, vc});
            }
            ++res.corners_rounded;
        }
    }

    res.mesh = std::move(out);
    res.ok = !res.mesh.triangles.empty();
    return res;
}

}  // namespace fillet_detail

/// Bevel (chamfer, `segments == 1`) or circular-arc fillet (`segments >= 2`) all sharp edges
/// (and optionally round corners) of a closed polyhedron.
///
/// - For strictly convex uniform-radius polyhedra (`mode == Auto` or `ConvexHalfSpace`), uses
///   exact rolling-ball tangent half-space clipping (`MF=1`, `chi=2`, zero self-intersections).
/// - For non-convex polyhedra (L-brackets, U-channels, notched solids, genus >= 1 hollow frames),
///   variable-radius fillets, or selective convex/concave filtering, automatically uses the
///   general topological B-Rep face-inset + exact rational-quadratic circular-arc strip + smooth
///   Coons/spherical corner patch engine (`MF=1`, exact Euler characteristic preserved).
inline BevelResult bevel_polyhedron(const ddg::SurfaceMesh& m, const BevelOptions& opt = {}) {
    BevelResult res;
    if (m.empty()) return res;
    if (opt.radius_cb == nullptr && opt.radius <= 0.0 &&
        (!opt.variable_radius || opt.radius_end <= 0.0)) {
        return res;
    }

    geom::Vec3d lo{}, hi{};
    const auto base_planes = fillet_detail::extract_supporting_planes(m, lo, hi);
    if (base_planes.size() < 4) return res;

    const bool need_general =
        (opt.mode == BevelMode::GeneralMesh) || opt.variable_radius || (opt.radius_cb != nullptr) ||
        !opt.bevel_convex || !opt.bevel_concave ||
        (opt.mode == BevelMode::Auto && !fillet_detail::is_convex_polyhedron(m, base_planes));

    if (need_general) {
        return fillet_detail::bevel_mesh_general_impl(m, opt);
    }

    // ---- Convex Half-Space Rolling-Ball Tangent-Plane Path ----
    const double pad = std::max({hi.x - lo.x, hi.y - lo.y, hi.z - lo.z, 1.0}) * 0.5;
    voronoi::ConvexCell poly = voronoi::detail::make_box_cell({lo.x - pad, lo.y - pad, lo.z - pad},
                                                              {hi.x + pad, hi.y + pad, hi.z + pad});
    for (const auto& pl : base_planes) {
        voronoi::detail::clip_convex_cell(poly, pl.n, pl.d, -1);
    }
    if (poly.faces.size() < 4) return res;

    const std::size_t np = poly.faces.size();
    std::vector<fillet_detail::PlaneEq> fplanes(np);
    for (std::size_t f = 0; f < np; ++f) {
        const auto& fv = poly.faces[f];
        if (fv.size() < 3) continue;
        const geom::Vec3d& a = poly.vertices[fv[0]];
        const geom::Vec3d& b = poly.vertices[fv[1]];
        const geom::Vec3d& c = poly.vertices[fv[2]];
        const geom::Vec3d n =
            ddg::v_normalize_safe(ddg::v_cross(ddg::v_sub(b, a), ddg::v_sub(c, a)));
        fplanes[f] = {n, ddg::v_dot(n, a)};
    }

    const auto ekey = [](std::uint32_t a, std::uint32_t b) noexcept -> std::uint64_t {
        if (a > b) std::swap(a, b);
        return (static_cast<std::uint64_t>(a) << 32) | b;
    };
    std::unordered_map<std::uint64_t, std::vector<std::uint32_t>> edge_faces;
    std::vector<std::vector<std::uint32_t>> vert_faces(poly.vertices.size());
    for (std::size_t f = 0; f < np; ++f) {
        const auto& fv = poly.faces[f];
        for (std::size_t k = 0; k < fv.size(); ++k) {
            const std::uint32_t u = fv[k];
            const std::uint32_t v = fv[(k + 1) % fv.size()];
            edge_faces[ekey(u, v)].push_back(static_cast<std::uint32_t>(f));
            vert_faces[u].push_back(static_cast<std::uint32_t>(f));
        }
    }

    const double cos_sharp = std::cos(opt.sharp_angle_deg * fillet_detail::kPi / 180.0);
    const int segs = std::clamp(opt.segments, 1, 16);
    const double r = opt.radius;

    std::vector<fillet_detail::PlaneEq> clip_planes;
    for (const auto& [ek, flist] : edge_faces) {
        if (flist.size() != 2) continue;
        const auto& p1 = fplanes[flist[0]];
        const auto& p2 = fplanes[flist[1]];
        const double cos_phi = std::clamp(ddg::v_dot(p1.n, p2.n), -1.0, 1.0);
        if (cos_phi > cos_sharp) continue;

        const auto u_id = static_cast<std::uint32_t>(ek >> 32);
        const auto v_id = static_cast<std::uint32_t>(ek & 0xFFFFFFFFULL);
        const geom::Vec3d p_edge =
            ddg::v_scale(ddg::v_add(poly.vertices[u_id], poly.vertices[v_id]), 0.5);

        const double phi = std::acos(cos_phi);
        if (phi < 1e-4 || phi > fillet_detail::kPi - 1e-4) continue;

        const geom::Vec3d e1 = p1.n;
        const geom::Vec3d e2 = ddg::v_normalize_safe(ddg::v_sub(p2.n, ddg::v_scale(e1, cos_phi)));
        const double sin_phi = std::sin(phi);
        const double t_tan = (1.0 - cos_phi) / sin_phi;
        const geom::Vec3d c_cyl =
            ddg::v_sub(p_edge, ddg::v_add(ddg::v_scale(e1, r), ddg::v_scale(e2, r * t_tan)));

        if (segs == 1) {
            const geom::Vec3d nm = ddg::v_normalize_safe(ddg::v_add(p1.n, p2.n));
            const geom::Vec3d p_cut = ddg::v_sub(p_edge, ddg::v_scale(e2, r * t_tan / sin_phi));
            clip_planes.push_back({nm, ddg::v_dot(nm, p_cut)});
        } else {
            for (int j = 0; j < segs; ++j) {
                const double theta =
                    (static_cast<double>(j) + 0.5) / static_cast<double>(segs) * phi;
                const geom::Vec3d nj = ddg::v_normalize_safe(ddg::v_add(
                    ddg::v_scale(e1, std::cos(theta)), ddg::v_scale(e2, std::sin(theta))));
                clip_planes.push_back({nj, ddg::v_dot(nj, c_cyl) + r});
            }
        }
        ++res.sharp_edges_beveled;
        ++res.convex_edges_beveled;
    }

    if (opt.round_corners) {
        for (std::size_t vi = 0; vi < poly.vertices.size(); ++vi) {
            const auto& vf = vert_faces[vi];
            if (vf.size() < 3) continue;
            geom::Vec3d c_ball{};
            bool solved = false;
            for (std::size_t a = 0; a < vf.size() && !solved; ++a) {
                for (std::size_t b = a + 1; b < vf.size() && !solved; ++b) {
                    for (std::size_t c = b + 1; c < vf.size() && !solved; ++c) {
                        fillet_detail::PlaneEq q0{fplanes[vf[a]].n, fplanes[vf[a]].d - r};
                        fillet_detail::PlaneEq q1{fplanes[vf[b]].n, fplanes[vf[b]].d - r};
                        fillet_detail::PlaneEq q2{fplanes[vf[c]].n, fplanes[vf[c]].d - r};
                        if (fillet_detail::intersect_3_planes(q0, q1, q2, c_ball)) {
                            solved = true;
                        }
                    }
                }
            }
            if (!solved) continue;

            geom::Vec3d n_avg{0.0, 0.0, 0.0};
            for (std::uint32_t fi : vf) n_avg = ddg::v_add(n_avg, fplanes[fi].n);
            n_avg = ddg::v_normalize_safe(n_avg);
            if (ddg::v_norm2(n_avg) < 0.25) continue;

            if (segs == 1) {
                const geom::Vec3d& pv = poly.vertices[vi];
                const double avg_proj = ddg::v_dot(n_avg, fplanes[vf[0]].n);
                clip_planes.push_back({n_avg, ddg::v_dot(n_avg, pv) - r * avg_proj});
            } else {
                clip_planes.push_back({n_avg, ddg::v_dot(n_avg, c_ball) + r});
                if (segs >= 3) {
                    for (std::uint32_t fi : vf) {
                        const geom::Vec3d nm =
                            ddg::v_normalize_safe(ddg::v_add(n_avg, fplanes[fi].n));
                        clip_planes.push_back({nm, ddg::v_dot(nm, c_ball) + r});
                    }
                }
            }
            ++res.corners_rounded;
        }
    }

    for (const auto& cp : clip_planes) {
        voronoi::detail::clip_convex_cell(poly, cp.n, cp.d, -1);
        if (poly.faces.size() < 4) return res;
    }

    res.mesh = poly.to_surface_mesh();
    res.ok = !res.mesh.triangles.empty();
    return res;
}

/// Convenience alias for general (convex & non-convex) mesh bevel/fillet.
inline BevelResult bevel_mesh(const ddg::SurfaceMesh& m, const BevelOptions& opt = {}) {
    return bevel_polyhedron(m, opt);
}

/// Variable-radius bevel/fillet accepting any C++ callable `double fn(const geom::Vec3d& p)`
/// without `std::function` overhead (100% `-fno-exceptions -fno-rtti` safe).
template <class RadiusFn>
inline BevelResult bevel_mesh_variable(const ddg::SurfaceMesh& m, BevelOptions opt,
                                       RadiusFn&& radius_fn) {
    auto trampoline = [](const geom::Vec3d& p, void* user) -> double {
        return (*static_cast<std::remove_reference_t<RadiusFn>*>(user))(p);
    };
    opt.mode = BevelMode::GeneralMesh;
    opt.radius_cb = trampoline;
    opt.radius_user = const_cast<void*>(static_cast<const void*>(&radius_fn));
    return bevel_polyhedron(m, opt);
}

}  // namespace krisite::cad

#endif  // KRISITE_CAD_FILLET_BEVEL_HPP
