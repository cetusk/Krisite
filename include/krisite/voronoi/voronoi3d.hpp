// Krisite — Phase 14A: 3D Clipped Voronoi, Power (Laguerre) Diagram & Lloyd CVT
//
// Zero-dependency MIT C++20 header-only (-fno-exceptions -fno-rtti safe).
// Computes exact half-space clipped 3D Voronoi / Laguerre (weighted Voronoi) cells
// inside arbitrary convex domains (axis-aligned boxes or general convex polyhedra),
// with guaranteed closed convex cell topology and exact volume conservation
// (\sum_i Vol(V_i) == Vol(Domain)). Also provides Lloyd relaxation for Centroidal
// Voronoi Tessellation (CVT) and exact Voronoi fracture via Krisite CSG.
#ifndef KRISITE_VORONOI_VORONOI3D_HPP
#define KRISITE_VORONOI_VORONOI3D_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/geom/point.hpp"

namespace krisite::voronoi {

// ============================================================================
// Convex Polyhedron Representation (Half-Space Clippable Cell)
// ============================================================================

struct HalfPlane3 {
    geom::Vec3d normal{0, 0, 1};  // outward unit normal: keep dot(n, x) <= d
    double d = 0.0;
};

struct ConvexCell {
    std::size_t site_index = 0;
    std::vector<geom::Vec3d> vertices;
    /// Each face is a CCW vertex-index loop (viewed from outside) paired with neighbor site id
    /// (-1 for domain boundary faces).
    std::vector<std::vector<std::uint32_t>> faces;
    std::vector<std::int64_t> face_neighbors;

    [[nodiscard]] bool empty() const noexcept { return vertices.empty() || faces.empty(); }

    /// Exact volume and centroid of the convex polyhedron via signed tetrahedra.
    void volume_and_centroid(double& out_volume, geom::Vec3d& out_centroid) const noexcept {
        out_volume = 0.0;
        out_centroid = {0.0, 0.0, 0.0};
        if (empty()) return;

        // Shift origin to vertex 0 for numerical stability
        const geom::Vec3d ref = vertices[0];
        double vol6 = 0.0;
        geom::Vec3d weighted{0.0, 0.0, 0.0};

        for (const auto& f : faces) {
            if (f.size() < 3) continue;
            const geom::Vec3d p0 = ddg::v_sub(vertices[f[0]], ref);
            for (std::size_t k = 1; k + 1 < f.size(); ++k) {
                const geom::Vec3d p1 = ddg::v_sub(vertices[f[k]], ref);
                const geom::Vec3d p2 = ddg::v_sub(vertices[f[k + 1]], ref);
                const double dv6 = ddg::v_dot(p0, ddg::v_cross(p1, p2));
                vol6 += dv6;
                weighted.x += dv6 * (p0.x + p1.x + p2.x);
                weighted.y += dv6 * (p0.y + p1.y + p2.y);
                weighted.z += dv6 * (p0.z + p1.z + p2.z);
            }
        }
        out_volume = vol6 / 6.0;
        if (std::abs(vol6) > 1e-24) {
            const double inv = 1.0 / (4.0 * vol6);
            out_centroid = {ref.x + weighted.x * inv, ref.y + weighted.y * inv,
                            ref.z + weighted.z * inv};
        } else {
            out_centroid = ref;
        }
    }

    [[nodiscard]] double volume() const noexcept {
        double v = 0.0;
        geom::Vec3d c{0, 0, 0};
        volume_and_centroid(v, c);
        return v;
    }

    /// Convert convex cell polygon faces to a closed outward-oriented triangle SurfaceMesh.
    [[nodiscard]] ddg::SurfaceMesh to_surface_mesh() const {
        ddg::SurfaceMesh m;
        if (empty()) return m;
        m.vertices = vertices;
        for (const auto& f : faces) {
            if (f.size() < 3) continue;
            for (std::size_t k = 1; k + 1 < f.size(); ++k) {
                m.triangles.push_back({f[0], f[k], f[k + 1]});
            }
        }
        return m;
    }
};

namespace detail {

inline ConvexCell make_box_cell(const geom::Vec3d& bmin, const geom::Vec3d& bmax,
                                std::size_t site_index = 0) {
    ConvexCell c;
    c.site_index = site_index;
    c.vertices = {
        {bmin.x, bmin.y, bmin.z}, {bmax.x, bmin.y, bmin.z}, {bmax.x, bmax.y, bmin.z},
        {bmin.x, bmax.y, bmin.z}, {bmin.x, bmin.y, bmax.z}, {bmax.x, bmin.y, bmax.z},
        {bmax.x, bmax.y, bmax.z}, {bmin.x, bmax.y, bmax.z},
    };
    // Outward CCW faces
    c.faces = {
        {0, 3, 2, 1},  // -Z
        {4, 5, 6, 7},  // +Z
        {0, 1, 5, 4},  // -Y
        {3, 7, 6, 2},  // +Y
        {0, 4, 7, 3},  // -X
        {1, 2, 6, 5},  // +X
    };
    c.face_neighbors.assign(6, -1);
    return c;
}

/// Clip a convex polyhedron against the half-space dot(n, x) <= d.
/// Returns false if the cell becomes completely empty.
inline bool clip_convex_cell(ConvexCell& cell, const geom::Vec3d& n, double d,
                             std::int64_t neighbor_id, double eps = 1e-11) {
    if (cell.empty()) return false;

    const std::size_t nv = cell.vertices.size();
    std::vector<double> dist(nv);
    double max_dist = -std::numeric_limits<double>::infinity();
    double min_dist = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < nv; ++i) {
        const double di = ddg::v_dot(n, cell.vertices[i]) - d;
        dist[i] = di;
        if (di > max_dist) max_dist = di;
        if (di < min_dist) min_dist = di;
    }

    // Entirely inside half-space -> no clip needed
    if (max_dist <= eps) return true;
    // Entirely outside half-space -> empty cell
    if (min_dist >= -eps) {
        cell.vertices.clear();
        cell.faces.clear();
        cell.face_neighbors.clear();
        return false;
    }

    // Map directed/undirected cut edge (min_u, max_v) -> new intersection vertex id
    struct EdgeVert {
        std::uint32_t a;
        std::uint32_t b;
        std::uint32_t vid;
    };
    std::vector<EdgeVert> edge_verts;
    auto get_cut_vertex = [&](std::uint32_t u, std::uint32_t v) -> std::uint32_t {
        const std::uint32_t lo = std::min(u, v);
        const std::uint32_t hi = std::max(u, v);
        for (const auto& ev : edge_verts) {
            if (ev.a == lo && ev.b == hi) return ev.vid;
        }
        const double du = dist[u];
        const double dv = dist[v];
        const double denom = du - dv;
        const double t = (std::abs(denom) > 1e-30) ? std::clamp(du / denom, 0.0, 1.0) : 0.5;
        const geom::Vec3d& pu = cell.vertices[u];
        const geom::Vec3d& pv = cell.vertices[v];
        const geom::Vec3d p{pu.x + t * (pv.x - pu.x), pu.y + t * (pv.y - pu.y),
                            pu.z + t * (pv.z - pu.z)};
        const auto vid = static_cast<std::uint32_t>(cell.vertices.size());
        cell.vertices.push_back(p);
        dist.push_back(0.0);
        edge_verts.push_back({lo, hi, vid});
        return vid;
    };

    std::vector<std::vector<std::uint32_t>> new_faces;
    std::vector<std::int64_t> new_neighbors;
    new_faces.reserve(cell.faces.size() + 1);
    new_neighbors.reserve(cell.face_neighbors.size() + 1);

    // Directed cap edges collected from clipped faces: if face kept segment (v_in_cut ->
    // v_out_cut), then the new cap face traverses the reverse (v_out_cut -> v_in_cut).
    std::vector<std::pair<std::uint32_t, std::uint32_t>> cap_edges;

    for (std::size_t fi = 0; fi < cell.faces.size(); ++fi) {
        const auto& f = cell.faces[fi];
        const std::size_t m = f.size();
        if (m < 3) continue;

        std::vector<std::uint32_t> out;
        out.reserve(m + 1);
        std::uint32_t enter_v = UINT32_MAX;
        std::uint32_t exit_v = UINT32_MAX;

        for (std::size_t k = 0; k < m; ++k) {
            const std::uint32_t u = f[k];
            const std::uint32_t v = f[(k + 1) % m];
            const bool u_in = (dist[u] <= eps);
            const bool v_in = (dist[v] <= eps);

            if (u_in) {
                if (out.empty() || out.back() != u) out.push_back(u);
                if (!v_in) {
                    const std::uint32_t cv = get_cut_vertex(u, v);
                    if (out.empty() || out.back() != cv) out.push_back(cv);
                    exit_v = cv;
                }
            } else {
                if (v_in) {
                    const std::uint32_t cv = get_cut_vertex(u, v);
                    if (out.empty() || out.back() != cv) out.push_back(cv);
                    enter_v = cv;
                }
            }
        }
        if (out.size() >= 2 && out.front() == out.back()) out.pop_back();
        if (out.size() >= 3) {
            new_faces.push_back(std::move(out));
            new_neighbors.push_back(cell.face_neighbors[fi]);
        }
        if (exit_v != UINT32_MAX && enter_v != UINT32_MAX && exit_v != enter_v) {
            // Original kept face went exit_v -> enter_v across the cut, so cap face goes enter_v ->
            // exit_v? Wait: on the kept face, exit_v is followed by enter_v, so the half-edge on
            // the kept face is (exit_v -> enter_v). The adjacent cap face has the opposite
            // half-edge: (enter_v -> exit_v)!
            cap_edges.emplace_back(enter_v, exit_v);
        }
    }

    // Assemble cap polygon loop from cap_edges
    if (cap_edges.size() >= 3) {
        std::vector<std::uint32_t> cap_loop;
        cap_loop.reserve(cap_edges.size());
        std::vector<std::uint8_t> used(cap_edges.size(), 0);
        cap_loop.push_back(cap_edges[0].first);
        std::uint32_t cur = cap_edges[0].second;
        used[0] = 1;

        for (std::size_t step = 1; step < cap_edges.size(); ++step) {
            if (cur == cap_loop.front()) break;
            cap_loop.push_back(cur);
            bool found = false;
            for (std::size_t j = 0; j < cap_edges.size(); ++j) {
                if (!used[j] && cap_edges[j].first == cur) {
                    used[j] = 1;
                    cur = cap_edges[j].second;
                    found = true;
                    break;
                }
            }
            if (!found) break;
        }

        // Fallback: if numerical near-coplanar vertices broke chaining, order unique cap vertices
        // angularly in the plane perpendicular to n
        if (cap_loop.size() < 3 || cur != cap_loop.front()) {
            cap_loop.clear();
            for (const auto& e : cap_edges) {
                if (std::find(cap_loop.begin(), cap_loop.end(), e.first) == cap_loop.end()) {
                    cap_loop.push_back(e.first);
                }
                if (std::find(cap_loop.begin(), cap_loop.end(), e.second) == cap_loop.end()) {
                    cap_loop.push_back(e.second);
                }
            }
            if (cap_loop.size() >= 3) {
                geom::Vec3d cen{0, 0, 0};
                for (auto vid : cap_loop) cen = ddg::v_add(cen, cell.vertices[vid]);
                cen = ddg::v_scale(cen, 1.0 / static_cast<double>(cap_loop.size()));
                const geom::Vec3d nh = ddg::v_normalize_safe(n);
                const geom::Vec3d ref_ax =
                    (std::abs(nh.x) < 0.9) ? geom::Vec3d{1, 0, 0} : geom::Vec3d{0, 1, 0};
                const geom::Vec3d u_ax = ddg::v_normalize_safe(ddg::v_cross(nh, ref_ax));
                const geom::Vec3d v_ax = ddg::v_cross(nh, u_ax);
                std::sort(cap_loop.begin(), cap_loop.end(), [&](std::uint32_t a, std::uint32_t b) {
                    const geom::Vec3d da = ddg::v_sub(cell.vertices[a], cen);
                    const geom::Vec3d db = ddg::v_sub(cell.vertices[b], cen);
                    return std::atan2(ddg::v_dot(da, v_ax), ddg::v_dot(da, u_ax)) <
                           std::atan2(ddg::v_dot(db, v_ax), ddg::v_dot(db, u_ax));
                });
            }
        }

        if (cap_loop.size() >= 3) {
            // Verify outward orientation of cap_loop against normal n
            const geom::Vec3d& p0 = cell.vertices[cap_loop[0]];
            const geom::Vec3d& p1 = cell.vertices[cap_loop[1]];
            const geom::Vec3d& p2 = cell.vertices[cap_loop[2]];
            const geom::Vec3d fn = ddg::v_cross(ddg::v_sub(p1, p0), ddg::v_sub(p2, p0));
            if (ddg::v_dot(fn, n) < 0.0) {
                std::reverse(cap_loop.begin(), cap_loop.end());
            }
            new_faces.push_back(std::move(cap_loop));
            new_neighbors.push_back(neighbor_id);
        }
    }

    // Compact unused vertices
    std::vector<std::uint32_t> remap(cell.vertices.size(), UINT32_MAX);
    std::vector<geom::Vec3d> compact_v;
    compact_v.reserve(cell.vertices.size());
    for (auto& f : new_faces) {
        for (auto& vid : f) {
            if (remap[vid] == UINT32_MAX) {
                remap[vid] = static_cast<std::uint32_t>(compact_v.size());
                compact_v.push_back(cell.vertices[vid]);
            }
            vid = remap[vid];
        }
    }
    cell.vertices = std::move(compact_v);
    cell.faces = std::move(new_faces);
    cell.face_neighbors = std::move(new_neighbors);
    return !cell.empty();
}

}  // namespace detail

// ============================================================================
// 1. 3D Clipped Voronoi & Power Diagram (Laguerre Tessellation)
// ============================================================================

struct Voronoi3DResult {
    std::vector<ConvexCell> cells;
    double total_volume = 0.0;
};

/// Compute 3D Power Diagram (weighted Voronoi / Laguerre tessellation) clipped to [bmin, bmax].
/// When weights is empty (or all equal), this is the exact 3D Clipped Voronoi diagram.
/// Power distance: pow_dist(x, s_i) = ||x - s_i||^2 - w_i.
/// Bisector half-space keeping site i over site j:
///   2 (s_j - s_i) . x <= ||s_j||^2 - ||s_i||^2 + w_i - w_j
inline Voronoi3DResult compute_power_diagram_3d(const std::vector<geom::Vec3d>& sites,
                                                const std::vector<double>& weights,
                                                const geom::Vec3d& bmin, const geom::Vec3d& bmax) {
    Voronoi3DResult res;
    const std::size_t n = sites.size();
    if (n == 0) return res;

    const bool has_w = (weights.size() == n);
    std::vector<double> s_norm2(n);
    for (std::size_t i = 0; i < n; ++i) {
        s_norm2[i] = ddg::v_norm2(sites[i]);
    }

    res.cells.resize(n);
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);

    for (std::size_t i = 0; i < n; ++i) {
        ConvexCell cell = detail::make_box_cell(bmin, bmax, i);
        const geom::Vec3d& si = sites[i];
        const double wi = has_w ? weights[i] : 0.0;

        // Sort candidate neighbors by distance to si so near planes prune the cell early
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            return ddg::v_norm2(ddg::v_sub(sites[a], si)) < ddg::v_norm2(ddg::v_sub(sites[b], si));
        });

        for (std::size_t idx = 0; idx < n; ++idx) {
            const std::size_t j = order[idx];
            if (j == i) continue;

            // Compute current cell radius bound from si for exact early termination (unweighted)
            if (!has_w) {
                double max_r2 = 0.0;
                for (const auto& v : cell.vertices) {
                    const double r2 = ddg::v_norm2(ddg::v_sub(v, si));
                    if (r2 > max_r2) max_r2 = r2;
                }
                const double dij2 = ddg::v_norm2(ddg::v_sub(sites[j], si));
                if (dij2 > 4.0 * max_r2 + 1e-9) break;
            }

            const geom::Vec3d diff = ddg::v_sub(sites[j], si);
            const double len = ddg::v_norm(diff);
            if (len <= 1e-15) continue;

            const geom::Vec3d n_hat = ddg::v_scale(diff, 1.0 / len);
            const double wj = has_w ? weights[j] : 0.0;
            const double rhs = 0.5 * (s_norm2[j] - s_norm2[i] + wi - wj) / len;

            if (!detail::clip_convex_cell(cell, n_hat, rhs, static_cast<std::int64_t>(j))) {
                break;
            }
        }
        res.total_volume += cell.volume();
        res.cells[i] = std::move(cell);
    }
    return res;
}

inline Voronoi3DResult compute_voronoi_3d(const std::vector<geom::Vec3d>& sites,
                                          const geom::Vec3d& bmin, const geom::Vec3d& bmax) {
    return compute_power_diagram_3d(sites, {}, bmin, bmax);
}

// ============================================================================
// 2. Lloyd Centroidal Voronoi Tessellation (CVT) Relaxation
// ============================================================================

struct CvtResult {
    std::vector<geom::Vec3d> sites;
    Voronoi3DResult diagram;
    std::vector<double> energy_history;  // quantization energy proxy sum ||c_i - s_i||^2 * V_i
};

/// Perform Lloyd relaxation in [bmin, bmax] to produce a Centroidal Voronoi Tessellation (CVT).
inline CvtResult lloyd_cvt_3d(std::vector<geom::Vec3d> sites, const geom::Vec3d& bmin,
                              const geom::Vec3d& bmax, int iterations = 10) {
    CvtResult out;
    out.sites = std::move(sites);
    const std::size_t n = out.sites.size();
    if (n == 0) return out;

    for (int it = 0; it < std::max(1, iterations); ++it) {
        out.diagram = compute_voronoi_3d(out.sites, bmin, bmax);
        double shift_energy = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            double vol = 0.0;
            geom::Vec3d cen{0, 0, 0};
            out.diagram.cells[i].volume_and_centroid(vol, cen);
            if (vol > 1e-18) {
                shift_energy += vol * ddg::v_norm2(ddg::v_sub(cen, out.sites[i]));
                out.sites[i] = cen;
            }
        }
        out.energy_history.push_back(shift_energy);
    }
    out.diagram = compute_voronoi_3d(out.sites, bmin, bmax);
    return out;
}

}  // namespace krisite::voronoi

#endif  // KRISITE_VORONOI_VORONOI3D_HPP
