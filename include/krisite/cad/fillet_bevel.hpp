// Krisite — Phase 19C: Polyhedral Edge Chamfer Bevel & Multi-Segment Rolling-Ball Fillet
// (v0.6.1)
//
// Produces guaranteed watertight, closed 2-manifold (`MF=1`) beveled & filleted solids
// from polyhedra (convex half-space rolling-ball tangent-plane formulation, plus general
// sharp-edge detection & selective edge beveling).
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

struct BevelOptions {
    /// Fillet radius / chamfer setback distance (> 0).
    double radius = 0.15;
    /// Number of bevel segments per edge: 1 = flat chamfer bevel, >= 2 = circular-arc fillet.
    int segments = 3;
    /// Minimum dihedral angle (degrees) to classify an edge as sharp.
    double sharp_angle_deg = 30.0;
    /// When true, also round 3+ edge corners with rolling-ball tangent planes for smooth corners.
    bool round_corners = true;
};

struct BevelResult {
    ddg::SurfaceMesh mesh;
    std::size_t sharp_edges_beveled = 0;
    std::size_t corners_rounded = 0;
    bool ok = false;
};

namespace fillet_detail {

constexpr double kPi = 3.14159265358979323846;

struct PlaneEq {
    geom::Vec3d n{0.0, 0.0, 1.0};  // outward unit normal
    double d = 0.0;                // plane equation: dot(n, x) <= d
};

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

}  // namespace fillet_detail

/// Bevel (chamfer, `segments == 1`) or circular-arc fillet (`segments >= 2`) all sharp edges
/// (and optionally round corners) of a closed convex polyhedron via exact rolling-ball
/// tangent half-space clipping (`MF=1`, `chi=2`, zero self-intersections).
///
/// Exact geometry guarantee:
///   - For an edge shared by faces `(n1, d1)` and `(n2, d2)` with exterior dihedral angle `phi`,
///     a rolling cylinder of radius `r` tangent to both faces has axis passing through `c_edge`
///     satisfying `dot(n1, c_edge) = d1 - r`, `dot(n2, c_edge) = d2 - r`.
///   - Every bevel plane with unit normal `u` in `span(n1, n2)` satisfies:
///       `dot(u, x) <= dot(u, c_edge) + r` (for fillet, `segments >= 2`),
///     or for flat chamfer (`segments == 1`): passes directly through both setback lines
///     at distance `r` from the sharp edge (`d_chamfer = dot(n_mid, p_edge) - r * sin(phi/2)`
///     for orthogonal faces: exact setback `r` along each face!).
inline BevelResult bevel_polyhedron(const ddg::SurfaceMesh& m, const BevelOptions& opt = {}) {
    BevelResult res;
    if (m.empty() || opt.radius <= 0.0) return res;

    geom::Vec3d lo{}, hi{};
    const auto base_planes = fillet_detail::extract_supporting_planes(m, lo, hi);
    if (base_planes.size() < 4) return res;

    // Start from an exact oversized bounding box and clip by all original supporting planes
    const double pad = std::max({hi.x - lo.x, hi.y - lo.y, hi.z - lo.z, 1.0}) * 0.5;
    voronoi::ConvexCell poly = voronoi::detail::make_box_cell({lo.x - pad, lo.y - pad, lo.z - pad},
                                                              {hi.x + pad, hi.y + pad, hi.z + pad});
    for (const auto& pl : base_planes) {
        voronoi::detail::clip_convex_cell(poly, pl.n, pl.d, -1);
    }
    if (poly.faces.size() < 4) return res;

    // Map each polyhedron face to its plane equation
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

    // Build edge -> adjacent faces adjacency on the clean polygonal polyhedron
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
        if (cos_phi > cos_sharp) continue;  // smooth edge, skip

        const auto u_id = static_cast<std::uint32_t>(ek >> 32);
        const auto v_id = static_cast<std::uint32_t>(ek & 0xFFFFFFFFULL);
        const geom::Vec3d p_edge =
            ddg::v_scale(ddg::v_add(poly.vertices[u_id], poly.vertices[v_id]), 0.5);

        const double phi = std::acos(cos_phi);  // exterior angle in (0, pi)
        if (phi < 1e-4 || phi > fillet_detail::kPi - 1e-4) continue;

        // Orthonormal basis in plane spanned by (p1.n, p2.n): e1 = p1.n, e2 perp to p1.n toward
        // p2.n
        const geom::Vec3d e1 = p1.n;
        const geom::Vec3d e2 = ddg::v_normalize_safe(ddg::v_sub(p2.n, ddg::v_scale(e1, cos_phi)));

        // Rolling-ball cylinder center in the plane perpendicular to the edge:
        //   dot(p1.n, c) = p1.d - r   and   dot(p2.n, c) = p2.d - r
        // Since p_edge lies on both planes (dot(p1.n, p_edge)=p1.d, dot(p2.n, p_edge)=p2.d):
        //   c = p_edge - r * e1 - r * ((1 - cos_phi) / sin_phi) * e2
        const double sin_phi = std::sin(phi);
        const double t_tan = (1.0 - cos_phi) / sin_phi;  // == tan(phi / 2)
        const geom::Vec3d c_cyl =
            ddg::v_sub(p_edge, ddg::v_add(ddg::v_scale(e1, r), ddg::v_scale(e2, r * t_tan)));

        if (segs == 1) {
            // Flat chamfer cutting exact setback `r * tan(phi/2)` on each face
            // (for 90 deg cube edge: tan(45 deg) = 1 -> exact setback `r` on both faces!)
            const geom::Vec3d nm = ddg::v_normalize_safe(ddg::v_add(p1.n, p2.n));
            // Point on face 1 inset by setback `r * t_tan` from edge along face 1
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
    }

    // Corner rounding via rolling-ball sphere tangent planes at sharp 3+ face vertices
    if (opt.round_corners) {
        for (std::size_t vi = 0; vi < poly.vertices.size(); ++vi) {
            const auto& vf = vert_faces[vi];
            if (vf.size() < 3) continue;
            // Find 3 linearly independent planes meeting at this corner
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

            // Average outward corner direction + sub-directions for smooth spherical corner
            geom::Vec3d n_avg{0.0, 0.0, 0.0};
            for (std::uint32_t fi : vf) n_avg = ddg::v_add(n_avg, fplanes[fi].n);
            n_avg = ddg::v_normalize_safe(n_avg);
            if (ddg::v_norm2(n_avg) < 0.25) continue;

            if (segs == 1) {
                // Single corner chamfer plane passing through the 3 inset points
                const geom::Vec3d& pv = poly.vertices[vi];
                // Compute exact plane through inset points along edges: d = dot(n_avg, c_ball) +
                // r * (1/sqrt(3) for cube -> exact triangle chamfer matching edge chamfers)
                // Actually for cube: corner chamfer passes through (1-r,1,1), (1,1-r,1), (1,1,1-r)
                // whose dot with (1,1,1)/sqrt(3) is (3 - r)/sqrt(3) = dot(n_avg, pv) - r/sqrt(3)!
                const double avg_proj = ddg::v_dot(n_avg, fplanes[vf[0]].n);
                clip_planes.push_back({n_avg, ddg::v_dot(n_avg, pv) - r * avg_proj});
            } else {
                clip_planes.push_back({n_avg, ddg::v_dot(n_avg, c_ball) + r});
                // Add intermediate spherical-patch planes between n_avg and each incident face
                // normal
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

    // Apply all bevel & corner planes to the convex polyhedron
    for (const auto& cp : clip_planes) {
        voronoi::detail::clip_convex_cell(poly, cp.n, cp.d, -1);
        if (poly.faces.size() < 4) return res;
    }

    // Convert clean convex polygon mesh to watertight closed 2-manifold SurfaceMesh
    res.mesh = poly.to_surface_mesh();
    res.ok = !res.mesh.triangles.empty();
    return res;
}

}  // namespace krisite::cad

#endif  // KRISITE_CAD_FILLET_BEVEL_HPP
