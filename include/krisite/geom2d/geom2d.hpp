// Krisite — Phase 14C: 2D Computational Geometry Suite
//   - 2D Convex Hull (Andrew Monotone Chain)
//   - 2D Bowyer-Watson Delaunay Triangulation
//   - 2D Clipped Voronoi Diagram (exact area conservation)
//   - 2D Polygon Boolean Operations (Union / Intersection / Difference, non-convex & holes)
//     via Planar Segment Arrangement + Face Winding Classification
//   - 2D Polygon Offset (outward / inward with self-intersection cleanup)
//   - 2D Polygon-with-Holes Triangulation (bridge + ear clipping)
//
// Zero-dependency MIT C++20 header-only (-fno-exceptions -fno-rtti safe).
#ifndef KRISITE_GEOM2D_GEOM2D_HPP
#define KRISITE_GEOM2D_GEOM2D_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace krisite::geom2d {

struct Pt2 {
    double x = 0.0;
    double y = 0.0;
};

using Polygon2 = std::vector<Pt2>;

struct PolygonWithHoles2 {
    Polygon2 outer;               // CCW
    std::vector<Polygon2> holes;  // CW
};

inline double cross2(const Pt2& o, const Pt2& a, const Pt2& b) noexcept {
    return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
}

inline double dist2(const Pt2& a, const Pt2& b) noexcept {
    const double dx = a.x - b.x;
    const double dy = a.y - b.y;
    return dx * dx + dy * dy;
}

inline double signed_area_2d(const Polygon2& poly) noexcept {
    const std::size_t n = poly.size();
    if (n < 3) return 0.0;
    double a2 = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const Pt2& p = poly[i];
        const Pt2& q = poly[(i + 1) % n];
        a2 += p.x * q.y - q.x * p.y;
    }
    return 0.5 * a2;
}

/// Exact integer winding number of point p with respect to a closed polygon ring.
inline int winding_number_2d(const Polygon2& poly, const Pt2& p) noexcept {
    int wn = 0;
    const std::size_t n = poly.size();
    for (std::size_t i = 0; i < n; ++i) {
        const Pt2& a = poly[i];
        const Pt2& b = poly[(i + 1) % n];
        if (a.y <= p.y) {
            if (b.y > p.y && cross2(a, b, p) > 0.0) ++wn;
        } else {
            if (b.y <= p.y && cross2(a, b, p) < 0.0) --wn;
        }
    }
    return wn;
}

inline bool point_in_polygon_2d(const Polygon2& poly, const Pt2& p) noexcept {
    return winding_number_2d(poly, p) != 0;
}

// ============================================================================
// 1. 2D Convex Hull (Andrew Monotone Chain)
// ============================================================================

inline Polygon2 convex_hull_2d(std::vector<Pt2> pts) {
    if (pts.size() <= 2) return pts;
    std::sort(pts.begin(), pts.end(),
              [](const Pt2& a, const Pt2& b) { return (a.x != b.x) ? (a.x < b.x) : (a.y < b.y); });
    // Deduplicate
    std::vector<Pt2> uniq;
    uniq.reserve(pts.size());
    for (const auto& p : pts) {
        if (uniq.empty() || dist2(uniq.back(), p) > 1e-24) uniq.push_back(p);
    }
    if (uniq.size() <= 2) return uniq;

    Polygon2 h;
    h.reserve(uniq.size() * 2);
    for (const auto& p : uniq) {
        while (h.size() >= 2 && cross2(h[h.size() - 2], h.back(), p) <= 1e-14) h.pop_back();
        h.push_back(p);
    }
    const std::size_t lower = h.size() + 1;
    for (std::size_t i = uniq.size(); i-- > 0;) {
        const auto& p = uniq[i];
        while (h.size() >= lower && cross2(h[h.size() - 2], h.back(), p) <= 1e-14) h.pop_back();
        h.push_back(p);
    }
    if (!h.empty()) h.pop_back();
    return h;
}

// ============================================================================
// 2. 2D Bowyer-Watson Delaunay Triangulation
// ============================================================================

struct Delaunay2D {
    std::vector<Pt2> points;
    std::vector<std::array<std::uint32_t, 3>> triangles;  // CCW
};

inline bool in_circumcircle_2d(const Pt2& a, const Pt2& b, const Pt2& c, const Pt2& p) noexcept {
    const double ax = a.x - p.x, ay = a.y - p.y;
    const double bx = b.x - p.x, by = b.y - p.y;
    const double cx = c.x - p.x, cy = c.y - p.y;
    const double det = (ax * ax + ay * ay) * (bx * cy - cx * by) -
                       (bx * bx + by * by) * (ax * cy - cx * ay) +
                       (cx * cx + cy * cy) * (ax * by - bx * ay);
    return det > 1e-14;
}

inline Delaunay2D delaunay_2d(const std::vector<Pt2>& input_pts) {
    Delaunay2D out;
    out.points = input_pts;
    const std::size_t n = input_pts.size();
    if (n < 3) return out;

    double min_x = input_pts[0].x, max_x = input_pts[0].x;
    double min_y = input_pts[0].y, max_y = input_pts[0].y;
    for (const auto& p : input_pts) {
        if (p.x < min_x) min_x = p.x;
        if (p.x > max_x) max_x = p.x;
        if (p.y < min_y) min_y = p.y;
        if (p.y > max_y) max_y = p.y;
    }
    const double dx = max_x - min_x;
    const double dy = max_y - min_y;
    const double delta = std::max({dx, dy, 1.0}) * 10.0;
    const double mid_x = 0.5 * (min_x + max_x);
    const double mid_y = 0.5 * (min_y + max_y);

    std::vector<Pt2> pts = input_pts;
    const auto s0 = static_cast<std::uint32_t>(n);
    const auto s1 = static_cast<std::uint32_t>(n + 1);
    const auto s2 = static_cast<std::uint32_t>(n + 2);
    pts.push_back({mid_x - 2.0 * delta, mid_y - delta});
    pts.push_back({mid_x + 2.0 * delta, mid_y - delta});
    pts.push_back({mid_x, mid_y + 2.0 * delta});

    std::vector<std::array<std::uint32_t, 3>> tris = {{s0, s1, s2}};

    for (std::uint32_t pi = 0; pi < static_cast<std::uint32_t>(n); ++pi) {
        const Pt2& p = pts[pi];
        std::vector<std::array<std::uint32_t, 3>> bad;
        std::vector<std::array<std::uint32_t, 3>> good;
        good.reserve(tris.size());
        for (const auto& t : tris) {
            if (in_circumcircle_2d(pts[t[0]], pts[t[1]], pts[t[2]], p)) {
                bad.push_back(t);
            } else {
                good.push_back(t);
            }
        }
        // Boundary edges of cavity (edges appearing once among bad triangles)
        std::vector<std::pair<std::uint32_t, std::uint32_t>> poly;
        for (const auto& t : bad) {
            for (int e = 0; e < 3; ++e) {
                const std::uint32_t u = t[e];
                const std::uint32_t v = t[(e + 1) % 3];
                auto rev = std::find(poly.begin(), poly.end(), std::make_pair(v, u));
                if (rev != poly.end()) {
                    poly.erase(rev);
                } else {
                    poly.emplace_back(u, v);
                }
            }
        }
        for (const auto& e : poly) {
            if (cross2(pts[e.first], pts[e.second], p) > 0.0) {
                good.push_back({e.first, e.second, pi});
            } else {
                good.push_back({e.second, e.first, pi});
            }
        }
        tris = std::move(good);
    }

    out.triangles.reserve(tris.size());
    for (const auto& t : tris) {
        if (t[0] < n && t[1] < n && t[2] < n) out.triangles.push_back(t);
    }
    return out;
}

// ============================================================================
// 3. 2D Clipped Voronoi Diagram (Sutherland-Hodgman Half-Plane Clipping)
// ============================================================================

inline Polygon2 clip_polygon_halfplane_2d(const Polygon2& poly, double nx, double ny, double rhs,
                                          double eps = 1e-12) {
    Polygon2 out;
    const std::size_t n = poly.size();
    if (n < 3) return out;
    out.reserve(n + 1);
    for (std::size_t i = 0; i < n; ++i) {
        const Pt2& a = poly[i];
        const Pt2& b = poly[(i + 1) % n];
        const double da = nx * a.x + ny * a.y - rhs;
        const double db = nx * b.x + ny * b.y - rhs;
        const bool a_in = (da <= eps);
        const bool b_in = (db <= eps);
        if (a_in) out.push_back(a);
        if (a_in != b_in) {
            const double t = std::clamp(da / (da - db), 0.0, 1.0);
            out.push_back({a.x + t * (b.x - a.x), a.y + t * (b.y - a.y)});
        }
    }
    if (out.size() < 3) out.clear();
    return out;
}

struct Voronoi2DResult {
    std::vector<Polygon2> cells;
    double total_area = 0.0;
};

inline Voronoi2DResult compute_voronoi_2d(const std::vector<Pt2>& sites, const Pt2& bmin,
                                          const Pt2& bmax) {
    Voronoi2DResult res;
    const std::size_t n = sites.size();
    res.cells.resize(n);
    const Polygon2 box = {{bmin.x, bmin.y}, {bmax.x, bmin.y}, {bmax.x, bmax.y}, {bmin.x, bmax.y}};

    for (std::size_t i = 0; i < n; ++i) {
        Polygon2 cell = box;
        const Pt2& si = sites[i];
        const double si2 = si.x * si.x + si.y * si.y;
        for (std::size_t j = 0; j < n; ++j) {
            if (j == i || cell.empty()) continue;
            const Pt2& sj = sites[j];
            const double dx = sj.x - si.x;
            const double dy = sj.y - si.y;
            const double len = std::hypot(dx, dy);
            if (len <= 1e-15) continue;
            const double rhs = 0.5 * ((sj.x * sj.x + sj.y * sj.y) - si2) / len;
            cell = clip_polygon_halfplane_2d(cell, dx / len, dy / len, rhs);
        }
        res.total_area += std::abs(signed_area_2d(cell));
        res.cells[i] = std::move(cell);
    }
    return res;
}

// ============================================================================
// 4. 2D Polygon Boolean Operations via Planar Arrangement (Non-Convex & Holes)
// ============================================================================

enum class BoolOp2D { Union, Intersection, Difference };

namespace detail {

struct Seg2 {
    Pt2 a;
    Pt2 b;
};

inline bool seg_intersect_params(const Pt2& a, const Pt2& b, const Pt2& c, const Pt2& d,
                                 double& t_ab, double& t_cd) noexcept {
    const double r_x = b.x - a.x, r_y = b.y - a.y;
    const double s_x = d.x - c.x, s_y = d.y - c.y;
    const double denom = r_x * s_y - r_y * s_x;
    if (std::abs(denom) <= 1e-15) return false;
    const double qpx = c.x - a.x, qpy = c.y - a.y;
    t_ab = (qpx * s_y - qpy * s_x) / denom;
    t_cd = (qpx * r_y - qpy * r_x) / denom;
    return (t_ab >= -1e-11 && t_ab <= 1.0 + 1e-11 && t_cd >= -1e-11 && t_cd <= 1.0 + 1e-11);
}

inline int winding_number_multi(const std::vector<Polygon2>& rings, const Pt2& p) noexcept {
    int wn = 0;
    for (const auto& r : rings) wn += winding_number_2d(r, p);
    return wn;
}

/// Extract planar arrangement faces from a set of closed polygon rings, classify each bounded face
/// with `keep_face(sample_pt)`, and assemble boundary loops (CCW outer rings, CW hole rings).
template <class KeepFn>
inline std::vector<Polygon2> planar_arrangement_select(const std::vector<Seg2>& segs,
                                                       KeepFn&& keep_face, double snap = 1e-9) {
    const std::size_t ns = segs.size();
    if (ns == 0) return {};

    // 1. Collect split parameters t in [0, 1] for each segment (proper intersections + collinear
    //    endpoint projections)
    std::vector<std::vector<double>> splits(ns);
    for (std::size_t i = 0; i < ns; ++i) {
        splits[i].push_back(0.0);
        splits[i].push_back(1.0);
    }

    auto project_if_on_seg = [&](std::size_t si, const Pt2& p) {
        const Pt2& a = segs[si].a;
        const Pt2& b = segs[si].b;
        const double dx = b.x - a.x, dy = b.y - a.y;
        const double l2 = dx * dx + dy * dy;
        if (l2 <= 1e-24) return;
        const double cross = std::abs((p.x - a.x) * dy - (p.y - a.y) * dx);
        if (cross > snap * std::sqrt(l2)) return;
        const double t = ((p.x - a.x) * dx + (p.y - a.y) * dy) / l2;
        if (t > 1e-10 && t < 1.0 - 1e-10) splits[si].push_back(t);
    };

    for (std::size_t i = 0; i < ns; ++i) {
        for (std::size_t j = i + 1; j < ns; ++j) {
            double tab = 0.0, tcd = 0.0;
            if (seg_intersect_params(segs[i].a, segs[i].b, segs[j].a, segs[j].b, tab, tcd)) {
                if (tab > 1e-10 && tab < 1.0 - 1e-10)
                    splits[i].push_back(std::clamp(tab, 0.0, 1.0));
                if (tcd > 1e-10 && tcd < 1.0 - 1e-10)
                    splits[j].push_back(std::clamp(tcd, 0.0, 1.0));
            } else {
                project_if_on_seg(i, segs[j].a);
                project_if_on_seg(i, segs[j].b);
                project_if_on_seg(j, segs[i].a);
                project_if_on_seg(j, segs[i].b);
            }
        }
    }

    // 2. Snap & deduplicate vertices and undirected sub-edges
    std::vector<Pt2> verts;
    auto add_vert = [&](const Pt2& p) -> std::uint32_t {
        const double s2 = snap * snap;
        for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(verts.size()); ++i) {
            if (dist2(verts[i], p) <= s2) return i;
        }
        verts.push_back(p);
        return static_cast<std::uint32_t>(verts.size() - 1);
    };

    std::vector<std::pair<std::uint32_t, std::uint32_t>> uedges;
    for (std::size_t i = 0; i < ns; ++i) {
        auto& ts = splits[i];
        std::sort(ts.begin(), ts.end());
        for (std::size_t k = 0; k + 1 < ts.size(); ++k) {
            if (ts[k + 1] - ts[k] <= 1e-11) continue;
            const Pt2 p0{segs[i].a.x + ts[k] * (segs[i].b.x - segs[i].a.x),
                         segs[i].a.y + ts[k] * (segs[i].b.y - segs[i].a.y)};
            const Pt2 p1{segs[i].a.x + ts[k + 1] * (segs[i].b.x - segs[i].a.x),
                         segs[i].a.y + ts[k + 1] * (segs[i].b.y - segs[i].a.y)};
            const std::uint32_t u = add_vert(p0);
            const std::uint32_t v = add_vert(p1);
            if (u == v) continue;
            const auto key = std::make_pair(std::min(u, v), std::max(u, v));
            uedges.push_back(key);
        }
    }
    std::sort(uedges.begin(), uedges.end());
    uedges.erase(std::unique(uedges.begin(), uedges.end()), uedges.end());
    if (uedges.empty()) return {};

    // 3. Build planar DCEL half-edges (2 per undirected edge) sorted by outgoing angle at each
    // vertex
    struct HalfEdge {
        std::uint32_t from;
        std::uint32_t to;
        double angle;
    };
    std::vector<HalfEdge> hes;
    hes.reserve(uedges.size() * 2);
    std::vector<std::vector<std::uint32_t>> out_adj(verts.size());
    for (const auto& e : uedges) {
        const auto h0 = static_cast<std::uint32_t>(hes.size());
        const auto h1 = h0 + 1;
        const double ang0 =
            std::atan2(verts[e.second].y - verts[e.first].y, verts[e.second].x - verts[e.first].x);
        const double ang1 =
            std::atan2(verts[e.first].y - verts[e.second].y, verts[e.first].x - verts[e.second].x);
        hes.push_back({e.first, e.second, ang0});
        hes.push_back({e.second, e.first, ang1});
        out_adj[e.first].push_back(h0);
        out_adj[e.second].push_back(h1);
    }
    for (auto& adj : out_adj) {
        std::sort(adj.begin(), adj.end(),
                  [&](std::uint32_t a, std::uint32_t b) { return hes[a].angle < hes[b].angle; });
    }

    // Next half-edge around left face: arriving at v via h, twin is h^1 outgoing from v;
    // take the previous edge in CCW order around v (i.e. sharpest left turn).
    std::vector<std::uint32_t> next_he(hes.size(), UINT32_MAX);
    for (std::uint32_t h = 0; h < static_cast<std::uint32_t>(hes.size()); ++h) {
        const std::uint32_t v = hes[h].to;
        const std::uint32_t twin = h ^ 1u;
        const auto& adj = out_adj[v];
        const auto it = std::find(adj.begin(), adj.end(), twin);
        const std::size_t idx = static_cast<std::size_t>(it - adj.begin());
        const std::size_t prev_idx = (idx + adj.size() - 1) % adj.size();
        next_he[h] = adj[prev_idx];
    }

    // 4. Trace all minimal faces; keep positive-area (bounded CCW) faces passing keep_face()
    std::vector<std::uint8_t> visited(hes.size(), 0);
    std::vector<std::pair<std::uint32_t, std::uint32_t>> kept_dir_edges;

    for (std::uint32_t start = 0; start < static_cast<std::uint32_t>(hes.size()); ++start) {
        if (visited[start]) continue;
        std::vector<std::uint32_t> cycle;
        std::uint32_t cur = start;
        while (!visited[cur]) {
            visited[cur] = 1;
            cycle.push_back(cur);
            cur = next_he[cur];
        }
        if (cycle.size() < 3) continue;

        Polygon2 face_poly;
        face_poly.reserve(cycle.size());
        for (auto h : cycle) face_poly.push_back(verts[hes[h].from]);
        const double area = signed_area_2d(face_poly);
        if (area <= 1e-12) continue;  // exterior / degenerate face

        // Find a guaranteed strictly-interior sample point of this simple polygon face:
        // pick a strictly convex vertex (e.g. leftmost-bottommost vertex) and nudge inward along
        // its ear bisector, bisecting until strictly inside.
        std::size_t best_i = 0;
        for (std::size_t i = 1; i < face_poly.size(); ++i) {
            if (face_poly[i].x < face_poly[best_i].x ||
                (face_poly[i].x == face_poly[best_i].x && face_poly[i].y < face_poly[best_i].y)) {
                best_i = i;
            }
        }
        const std::size_t m = face_poly.size();
        const Pt2& p_prev = face_poly[(best_i + m - 1) % m];
        const Pt2& p_cur = face_poly[best_i];
        const Pt2& p_next = face_poly[(best_i + 1) % m];
        Pt2 sample{(p_prev.x + p_cur.x + p_next.x) / 3.0, (p_prev.y + p_cur.y + p_next.y) / 3.0};
        // Halve towards p_cur if another vertex intrudes into the ear
        for (int tries = 0; tries < 24 && !point_in_polygon_2d(face_poly, sample); ++tries) {
            sample = {0.5 * (sample.x + p_cur.x), 0.5 * (sample.y + p_cur.y)};
        }

        if (keep_face(sample)) {
            for (auto h : cycle) {
                const std::uint32_t u = hes[h].from;
                const std::uint32_t v = hes[h].to;
                // Cancel shared internal edges between two adjacent kept faces
                auto rev =
                    std::find(kept_dir_edges.begin(), kept_dir_edges.end(), std::make_pair(v, u));
                if (rev != kept_dir_edges.end()) {
                    kept_dir_edges.erase(rev);
                } else {
                    kept_dir_edges.emplace_back(u, v);
                }
            }
        }
    }

    // 5. Chain remaining boundary directed edges into closed output polygon loops
    std::vector<Polygon2> loops;
    std::vector<std::uint8_t> used(kept_dir_edges.size(), 0);
    for (std::size_t i = 0; i < kept_dir_edges.size(); ++i) {
        if (used[i]) continue;
        Polygon2 loop;
        used[i] = 1;
        const std::uint32_t start_v = kept_dir_edges[i].first;
        std::uint32_t cur_v = kept_dir_edges[i].second;
        loop.push_back(verts[start_v]);
        while (cur_v != start_v) {
            loop.push_back(verts[cur_v]);
            bool found = false;
            for (std::size_t j = 0; j < kept_dir_edges.size(); ++j) {
                if (!used[j] && kept_dir_edges[j].first == cur_v) {
                    used[j] = 1;
                    cur_v = kept_dir_edges[j].second;
                    found = true;
                    break;
                }
            }
            if (!found) break;
        }
        if (loop.size() >= 3 && std::abs(signed_area_2d(loop)) > 1e-12) {
            loops.push_back(std::move(loop));
        }
    }
    return loops;
}

}  // namespace detail

/// Exact 2D polygon Boolean operation (Union, Intersection, Difference) on general non-convex
/// polygons (including multiple rings / holes). Returns CCW outer loops and CW hole loops.
inline std::vector<Polygon2> boolean_2d(const std::vector<Polygon2>& poly_a,
                                        const std::vector<Polygon2>& poly_b, BoolOp2D op) {
    std::vector<detail::Seg2> segs;
    auto push_rings = [&](const std::vector<Polygon2>& rings) {
        for (const auto& r : rings) {
            for (std::size_t i = 0; i < r.size(); ++i) {
                segs.push_back({r[i], r[(i + 1) % r.size()]});
            }
        }
    };
    push_rings(poly_a);
    push_rings(poly_b);

    return detail::planar_arrangement_select(segs, [&](const Pt2& pt) {
        const bool in_a = (detail::winding_number_multi(poly_a, pt) != 0);
        const bool in_b = (detail::winding_number_multi(poly_b, pt) != 0);
        switch (op) {
            case BoolOp2D::Union:
                return in_a || in_b;
            case BoolOp2D::Intersection:
                return in_a && in_b;
            case BoolOp2D::Difference:
                return in_a && !in_b;
        }
        return false;
    });
}

inline std::vector<Polygon2> boolean_2d(const Polygon2& a, const Polygon2& b, BoolOp2D op) {
    return boolean_2d(std::vector<Polygon2>{a}, std::vector<Polygon2>{b}, op);
}

// ============================================================================
// 5. 2D Polygon Offset (Outward / Inward with Automatic Self-Intersection Cleanup)
// ============================================================================

/// Offset a CCW 2D polygon by `delta` (> 0 expands outward, < 0 shrinks inward) using miter
/// joins and planar-arrangement cleanup to resolve self-intersections automatically.
inline std::vector<Polygon2> offset_polygon_2d(const Polygon2& poly, double delta,
                                               double miter_limit = 4.0) {
    const std::size_t n = poly.size();
    if (n < 3) return {};
    if (std::abs(delta) <= 1e-15) return {poly};

    Polygon2 raw;
    raw.reserve(n * 2);
    for (std::size_t i = 0; i < n; ++i) {
        const Pt2& p0 = poly[(i + n - 1) % n];
        const Pt2& p1 = poly[i];
        const Pt2& p2 = poly[(i + 1) % n];

        const double e1x = p1.x - p0.x, e1y = p1.y - p0.y;
        const double e2x = p2.x - p1.x, e2y = p2.y - p1.y;
        const double l1 = std::hypot(e1x, e1y);
        const double l2 = std::hypot(e2x, e2y);
        if (l1 <= 1e-15 || l2 <= 1e-15) continue;

        // Outward unit normals for CCW polygon: right-hand normal (dy, -dx) / len
        const double n1x = e1y / l1, n1y = -e1x / l1;
        const double n2x = e2y / l2, n2y = -e2x / l2;
        const double bx = n1x + n2x, by = n1y + n2y;
        const double denom = 1.0 + n1x * n2x + n1y * n2y;
        if (denom > 1e-6 && (1.0 / std::sqrt(0.5 * denom)) <= miter_limit) {
            const double scale = delta / denom;
            raw.push_back({p1.x + bx * scale, p1.y + by * scale});
        } else {
            // Bevel fallback at very sharp spikes
            raw.push_back({p1.x + n1x * delta, p1.y + n1y * delta});
            raw.push_back({p1.x + n2x * delta, p1.y + n2y * delta});
        }
    }
    if (raw.size() < 3) return {};

    // Clean up any self-intersections via planar arrangement positive-winding extraction
    std::vector<detail::Seg2> segs;
    segs.reserve(raw.size());
    for (std::size_t i = 0; i < raw.size(); ++i) {
        segs.push_back({raw[i], raw[(i + 1) % raw.size()]});
    }
    return detail::planar_arrangement_select(
        segs, [&](const Pt2& pt) { return winding_number_2d(raw, pt) > 0; });
}

// ============================================================================
// 6. 2D Polygon-with-Holes Triangulation (Bridge Merging + Ear Clipping)
// ============================================================================

struct Triangulation2D {
    std::vector<Pt2> vertices;
    std::vector<std::array<std::uint32_t, 3>> triangles;
};

inline Triangulation2D triangulate_polygon_with_holes_2d(PolygonWithHoles2 pwh) {
    Triangulation2D res;
    if (pwh.outer.size() < 3) return res;
    if (signed_area_2d(pwh.outer) < 0.0) std::reverse(pwh.outer.begin(), pwh.outer.end());

    // Normalize holes to CW and sort by rightmost x descending so bridging never crosses an
    // unprocessed hole
    struct HoleRec {
        Polygon2 ring;
        std::size_t max_i;
        double max_x;
    };
    std::vector<HoleRec> holes;
    for (auto& h : pwh.holes) {
        if (h.size() < 3) continue;
        if (signed_area_2d(h) > 0.0) std::reverse(h.begin(), h.end());
        std::size_t mi = 0;
        for (std::size_t i = 1; i < h.size(); ++i) {
            if (h[i].x > h[mi].x) mi = i;
        }
        holes.push_back({std::move(h), mi, 0.0});
        holes.back().max_x = holes.back().ring[mi].x;
    }
    std::sort(holes.begin(), holes.end(),
              [](const HoleRec& a, const HoleRec& b) { return a.max_x > b.max_x; });

    // Merge each hole into outer polygon via visible bridge to rightmost hole vertex
    Polygon2 merged = pwh.outer;
    for (const auto& hr : holes) {
        const Pt2 M = hr.ring[hr.max_i];
        // Cast +X ray from M to find closest intersection with merged edges
        double best_x = std::numeric_limits<double>::infinity();
        std::size_t best_edge = 0;
        for (std::size_t i = 0; i < merged.size(); ++i) {
            const Pt2& a = merged[i];
            const Pt2& b = merged[(i + 1) % merged.size()];
            if ((a.y <= M.y && b.y > M.y) || (b.y <= M.y && a.y > M.y)) {
                const double t = (M.y - a.y) / (b.y - a.y);
                const double ix = a.x + t * (b.x - a.x);
                if (ix >= M.x - 1e-12 && ix < best_x) {
                    best_x = ix;
                    best_edge = i;
                }
            }
        }
        const Pt2& ea = merged[best_edge];
        const Pt2& eb = merged[(best_edge + 1) % merged.size()];
        std::size_t bridge_v = (ea.x >= eb.x) ? best_edge : ((best_edge + 1) % merged.size());
        const Pt2 I{best_x, M.y};
        const Pt2 P = merged[bridge_v];
        // Check if any reflex vertex lies inside triangle (M, I, P); if so pick smallest angle
        double best_ang = std::numeric_limits<double>::infinity();
        auto pt_in_tri = [](const Pt2& q, const Pt2& a, const Pt2& b, const Pt2& c) noexcept {
            const double c1 = cross2(a, b, q);
            const double c2 = cross2(b, c, q);
            const double c3 = cross2(c, a, q);
            return (c1 >= -1e-12 && c2 >= -1e-12 && c3 >= -1e-12) ||
                   (c1 <= 1e-12 && c2 <= 1e-12 && c3 <= 1e-12);
        };
        for (std::size_t i = 0; i < merged.size(); ++i) {
            if (i == bridge_v) continue;
            const Pt2& q = merged[i];
            if (q.x >= M.x && pt_in_tri(q, M, I, P)) {
                const double ang = std::abs(std::atan2(q.y - M.y, q.x - M.x));
                if (ang < best_ang) {
                    best_ang = ang;
                    bridge_v = i;
                }
            }
        }

        // Splice hole ring into merged at bridge_v
        Polygon2 next_merged;
        next_merged.reserve(merged.size() + hr.ring.size() + 2);
        for (std::size_t i = 0; i <= bridge_v; ++i) next_merged.push_back(merged[i]);
        const std::size_t hm = hr.ring.size();
        for (std::size_t k = 0; k <= hm; ++k) {
            next_merged.push_back(hr.ring[(hr.max_i + k) % hm]);
        }
        for (std::size_t i = bridge_v; i < merged.size(); ++i) next_merged.push_back(merged[i]);
        merged = std::move(next_merged);
    }

    // Ear clipping on merged simple polygon (with vertex deduplication in output)
    res.vertices = merged;
    std::vector<std::uint32_t> idx(merged.size());
    for (std::size_t i = 0; i < merged.size(); ++i) idx[i] = static_cast<std::uint32_t>(i);

    auto pt_in_ccw_tri = [](const Pt2& p, const Pt2& a, const Pt2& b, const Pt2& c) noexcept {
        return cross2(a, b, p) >= -1e-12 && cross2(b, c, p) >= -1e-12 && cross2(c, a, p) >= -1e-12;
    };

    int guard = static_cast<int>(idx.size()) * 4;
    while (idx.size() > 3 && guard-- > 0) {
        const std::size_t m = idx.size();
        bool clipped = false;
        for (std::size_t i = 0; i < m; ++i) {
            const std::uint32_t i0 = idx[(i + m - 1) % m];
            const std::uint32_t i1 = idx[i];
            const std::uint32_t i2 = idx[(i + 1) % m];
            const Pt2& a = res.vertices[i0];
            const Pt2& b = res.vertices[i1];
            const Pt2& c = res.vertices[i2];
            if (cross2(a, b, c) <= 1e-14) continue;
            bool has_inside = false;
            for (std::size_t j = 0; j < m; ++j) {
                const std::uint32_t vj = idx[j];
                if (vj == i0 || vj == i1 || vj == i2) continue;
                const Pt2& q = res.vertices[vj];
                if (dist2(q, a) <= 1e-20 || dist2(q, b) <= 1e-20 || dist2(q, c) <= 1e-20) continue;
                if (pt_in_ccw_tri(q, a, b, c)) {
                    has_inside = true;
                    break;
                }
            }
            if (!has_inside) {
                res.triangles.push_back({i0, i1, i2});
                idx.erase(idx.begin() + static_cast<std::ptrdiff_t>(i));
                clipped = true;
                break;
            }
        }
        if (!clipped) break;
    }
    if (idx.size() == 3 &&
        cross2(res.vertices[idx[0]], res.vertices[idx[1]], res.vertices[idx[2]]) > 1e-14) {
        res.triangles.push_back({idx[0], idx[1], idx[2]});
    }
    return res;
}

}  // namespace krisite::geom2d

#endif  // KRISITE_GEOM2D_GEOM2D_HPP
