// Krisite — End-to-End Mesh Attributes, Attributed CSG/QEM, KRS v2 Codec & OBJ/GLB I/O
// (Phase 18 / v0.6.2)
//
// Preserves per-face material IDs and per-corner (wedge) UV coordinates, normals (creases),
// RGBA vertex/corner colors, and arbitrary named float channels across:
//   - Exact CSG Booleans (`boolean_attributed`) & Exact Plane Clipping (`clip_attributed`)
//   - Certified Non-Self-Intersecting QEM Simplification (`simplify_attributed_qem`)
//   - Zero-Dependency KRS v2 Attributed Compression (`encode_attributed_krs` /
//   `decode_attributed_krs`)
//   - Standard Attributed OBJ (`v`/`vt`/`vn`/`usemtl`) & glTF 2.0 `.glb`
//   (`POSITION`/`NORMAL`/`TEXCOORD_0`/`COLOR_0`)
//
// MIT License · Zero External Dependencies · C++20 · -fno-exceptions -fno-rtti safe.
#ifndef KRISITE_ATTR_MESH_ATTRIBUTES_HPP
#define KRISITE_ATTR_MESH_ATTRIBUTES_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numeric>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include "krisite/codec/mesh_codec.hpp"
#include "krisite/codec/rans.hpp"
#include "krisite/csg/engine_router.hpp"
#include "krisite/csg/query.hpp"
#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/geom/quantize.hpp"
#include "krisite/io/mesh_io.hpp"
#include "krisite/remesh/remesh_simplify.hpp"

namespace krisite::attr {

// ============================================================================
// 1. Core Data Structures
// ============================================================================

using Vec2f = std::array<float, 2>;
using Vec3f = std::array<float, 3>;
using Vec4f = std::array<float, 4>;

struct ScalarChannel {
    std::string name;
    std::vector<std::array<float, 3>> corner_values;  // size == num_triangles()
};

/// Mesh with optional per-face materials and per-corner (wedge) attributes.
/// Per-corner storage cleanly preserves UV seams, sharp crease normals, and color boundaries
/// without duplicating topological vertices.
struct AttributedMesh {
    ddg::SurfaceMesh surface;
    std::vector<std::uint32_t> material_ids;           // 0 or F
    std::vector<std::array<Vec2f, 3>> corner_uvs;      // 0 or F
    std::vector<std::array<Vec3f, 3>> corner_normals;  // 0 or F
    std::vector<std::array<Vec4f, 3>> corner_colors;   // 0 or F
    std::vector<ScalarChannel> scalar_channels;        // each 0 or F

    [[nodiscard]] std::size_t num_vertices() const noexcept { return surface.vertices.size(); }
    [[nodiscard]] std::size_t num_triangles() const noexcept { return surface.triangles.size(); }

    [[nodiscard]] bool has_materials() const noexcept {
        return !surface.triangles.empty() && material_ids.size() == surface.triangles.size();
    }
    [[nodiscard]] bool has_uvs() const noexcept {
        return !surface.triangles.empty() && corner_uvs.size() == surface.triangles.size();
    }
    [[nodiscard]] bool has_normals() const noexcept {
        return !surface.triangles.empty() && corner_normals.size() == surface.triangles.size();
    }
    [[nodiscard]] bool has_colors() const noexcept {
        return !surface.triangles.empty() && corner_colors.size() == surface.triangles.size();
    }
    [[nodiscard]] bool has_any_attributes() const noexcept {
        if (has_materials() || has_uvs() || has_normals() || has_colors()) return true;
        for (const auto& ch : scalar_channels) {
            if (!ch.corner_values.empty() && ch.corner_values.size() == surface.triangles.size()) {
                return true;
            }
        }
        return false;
    }

    void set_uniform_material(std::uint32_t mat_id) {
        material_ids.assign(surface.triangles.size(), mat_id);
    }

    void set_vertex_uvs(const std::vector<Vec2f>& v_uvs) {
        const std::size_t nf = surface.triangles.size();
        corner_uvs.resize(nf);
        for (std::size_t f = 0; f < nf; ++f) {
            const auto& t = surface.triangles[f];
            for (int k = 0; k < 3; ++k) {
                const std::size_t vi = t[static_cast<std::size_t>(k)];
                corner_uvs[f][static_cast<std::size_t>(k)] =
                    (vi < v_uvs.size()) ? v_uvs[vi] : Vec2f{0.0f, 0.0f};
            }
        }
    }

    void set_vertex_colors(const std::vector<Vec4f>& v_cols) {
        const std::size_t nf = surface.triangles.size();
        corner_colors.resize(nf);
        for (std::size_t f = 0; f < nf; ++f) {
            const auto& t = surface.triangles[f];
            for (int k = 0; k < 3; ++k) {
                const std::size_t vi = t[static_cast<std::size_t>(k)];
                corner_colors[f][static_cast<std::size_t>(k)] =
                    (vi < v_cols.size()) ? v_cols[vi] : Vec4f{1.0f, 1.0f, 1.0f, 1.0f};
            }
        }
    }

    /// Compute area-weighted per-corner normals splitting smooth groups across sharp creases
    /// whose dihedral angle exceeds `crease_angle_deg`.
    void compute_crease_normals(double crease_angle_deg = 45.0) {
        const std::size_t nv = surface.vertices.size();
        const std::size_t nf = surface.triangles.size();
        corner_normals.assign(nf, {{{0.0f, 0.0f, 1.0f}, {0.0f, 0.0f, 1.0f}, {0.0f, 0.0f, 1.0f}}});
        if (nv == 0 || nf == 0) return;

        const double cos_thresh = std::cos(crease_angle_deg * 3.14159265358979323846 / 180.0);
        std::vector<geom::Vec3d> f_norm(nf);
        std::vector<double> f_area(nf, 0.0);
        std::vector<std::vector<std::uint32_t>> v_faces(nv);

        for (std::size_t f = 0; f < nf; ++f) {
            const auto& t = surface.triangles[f];
            const geom::Vec3d c =
                ddg::v_cross(ddg::v_sub(surface.vertices[t[1]], surface.vertices[t[0]]),
                             ddg::v_sub(surface.vertices[t[2]], surface.vertices[t[0]]));
            const double len = ddg::v_norm(c);
            f_area[f] = 0.5 * len;
            f_norm[f] = (len > 1e-18) ? ddg::v_scale(c, 1.0 / len) : geom::Vec3d{0.0, 0.0, 1.0};
            for (int k = 0; k < 3; ++k) {
                v_faces[t[static_cast<std::size_t>(k)]].push_back(static_cast<std::uint32_t>(f));
            }
        }

        for (std::size_t f = 0; f < nf; ++f) {
            const auto& t = surface.triangles[f];
            const geom::Vec3d nf_dir = f_norm[f];
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t vi = t[static_cast<std::size_t>(k)];
                geom::Vec3d acc{0.0, 0.0, 0.0};
                for (std::uint32_t of : v_faces[vi]) {
                    if (ddg::v_dot(nf_dir, f_norm[of]) >= cos_thresh) {
                        acc =
                            ddg::v_add(acc, ddg::v_scale(f_norm[of], std::max(f_area[of], 1e-12)));
                    }
                }
                const geom::Vec3d u = ddg::v_normalize_safe(acc);
                corner_normals[f][static_cast<std::size_t>(k)] = {
                    static_cast<float>(u.x), static_cast<float>(u.y), static_cast<float>(u.z)};
            }
        }
    }
};

// ============================================================================
// 2. Internal Math & Spatial Helpers
// ============================================================================

namespace detail {

inline Vec3f normalize_f3(const Vec3f& v) noexcept {
    const double len =
        std::sqrt(static_cast<double>(v[0]) * v[0] + static_cast<double>(v[1]) * v[1] +
                  static_cast<double>(v[2]) * v[2]);
    if (len <= 1e-15) return {0.0f, 0.0f, 1.0f};
    const double inv = 1.0 / len;
    return {static_cast<float>(v[0] * inv), static_cast<float>(v[1] * inv),
            static_cast<float>(v[2] * inv)};
}

inline Vec2f lerp_f2(const Vec2f& a, const Vec2f& b, const Vec2f& c, double u, double v,
                     double w) noexcept {
    return {static_cast<float>(u * a[0] + v * b[0] + w * c[0]),
            static_cast<float>(u * a[1] + v * b[1] + w * c[1])};
}

inline Vec3f lerp_n3(const Vec3f& a, const Vec3f& b, const Vec3f& c, double u, double v, double w,
                     bool flip) noexcept {
    Vec3f r = normalize_f3({static_cast<float>(u * a[0] + v * b[0] + w * c[0]),
                            static_cast<float>(u * a[1] + v * b[1] + w * c[1]),
                            static_cast<float>(u * a[2] + v * b[2] + w * c[2])});
    if (flip) {
        r[0] = -r[0];
        r[1] = -r[1];
        r[2] = -r[2];
    }
    return r;
}

inline Vec4f lerp_f4_clamped(const Vec4f& a, const Vec4f& b, const Vec4f& c, double u, double v,
                             double w) noexcept {
    auto cl = [](double x) noexcept -> float {
        return static_cast<float>(std::clamp(x, 0.0, 1.0));
    };
    return {cl(u * a[0] + v * b[0] + w * c[0]), cl(u * a[1] + v * b[1] + w * c[1]),
            cl(u * a[2] + v * b[2] + w * c[2]), cl(u * a[3] + v * b[3] + w * c[3])};
}

inline geom::Vec3d face_normal_d(const geom::Vec3d& a, const geom::Vec3d& b,
                                 const geom::Vec3d& c) noexcept {
    return ddg::v_normalize_safe(ddg::v_cross(ddg::v_sub(b, a), ddg::v_sub(c, a)));
}

/// Closest point on triangle (a, b, c) to query point p (Ericson, Real-Time Collision Detection).
struct ClosestTriResult {
    geom::Vec3d closest{};
    double u = 1.0, v = 0.0, w = 0.0;
    double dist2 = 0.0;
};

inline ClosestTriResult closest_point_on_triangle(const geom::Vec3d& p, const geom::Vec3d& a,
                                                  const geom::Vec3d& b,
                                                  const geom::Vec3d& c) noexcept {
    const geom::Vec3d ab = ddg::v_sub(b, a);
    const geom::Vec3d ac = ddg::v_sub(c, a);
    const geom::Vec3d ap = ddg::v_sub(p, a);
    const double d1 = ddg::v_dot(ab, ap);
    const double d2 = ddg::v_dot(ac, ap);
    if (d1 <= 0.0 && d2 <= 0.0) {
        return {a, 1.0, 0.0, 0.0, ddg::v_norm2(ap)};
    }

    const geom::Vec3d bp = ddg::v_sub(p, b);
    const double d3 = ddg::v_dot(ab, bp);
    const double d4 = ddg::v_dot(ac, bp);
    if (d3 >= 0.0 && d4 <= d3) {
        return {b, 0.0, 1.0, 0.0, ddg::v_norm2(bp)};
    }

    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
        const double v = d1 / (d1 - d3);
        const geom::Vec3d q = ddg::v_add(a, ddg::v_scale(ab, v));
        return {q, 1.0 - v, v, 0.0, ddg::v_norm2(ddg::v_sub(p, q))};
    }

    const geom::Vec3d cp = ddg::v_sub(p, c);
    const double d5 = ddg::v_dot(ab, cp);
    const double d6 = ddg::v_dot(ac, cp);
    if (d6 >= 0.0 && d5 <= d6) {
        return {c, 0.0, 0.0, 1.0, ddg::v_norm2(cp)};
    }

    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
        const double w = d2 / (d2 - d6);
        const geom::Vec3d q = ddg::v_add(a, ddg::v_scale(ac, w));
        return {q, 1.0 - w, 0.0, w, ddg::v_norm2(ddg::v_sub(p, q))};
    }

    const double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
        const double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        const geom::Vec3d q = ddg::v_add(b, ddg::v_scale(ddg::v_sub(c, b), w));
        return {q, 0.0, 1.0 - w, w, ddg::v_norm2(ddg::v_sub(p, q))};
    }

    const double denom = 1.0 / (va + vb + vc);
    const double v = vb * denom;
    const double w = vc * denom;
    const double u = 1.0 - v - w;
    const geom::Vec3d q = ddg::v_add(a, ddg::v_add(ddg::v_scale(ab, v), ddg::v_scale(ac, w)));
    return {q, u, v, w, ddg::v_norm2(ddg::v_sub(p, q))};
}

/// Lightweight deterministic BVH for closest-triangle projection (attribute transfer).
struct ClosestTriBvh {
    struct Node {
        geom::Vec3d lo{0, 0, 0};
        geom::Vec3d hi{0, 0, 0};
        std::uint32_t left = 0;
        std::uint32_t right = 0;
        std::uint32_t start = 0;
        std::uint32_t count = 0;
    };

    const ddg::SurfaceMesh* mesh = nullptr;
    std::vector<geom::Vec3d> face_normals;
    std::vector<std::uint32_t> order;
    std::vector<Node> nodes;

    static double box_dist2(const geom::Vec3d& p, const geom::Vec3d& lo,
                            const geom::Vec3d& hi) noexcept {
        double d2 = 0.0;
        if (p.x < lo.x)
            d2 += (lo.x - p.x) * (lo.x - p.x);
        else if (p.x > hi.x)
            d2 += (p.x - hi.x) * (p.x - hi.x);
        if (p.y < lo.y)
            d2 += (lo.y - p.y) * (lo.y - p.y);
        else if (p.y > hi.y)
            d2 += (p.y - hi.y) * (p.y - hi.y);
        if (p.z < lo.z)
            d2 += (lo.z - p.z) * (lo.z - p.z);
        else if (p.z > hi.z)
            d2 += (p.z - hi.z) * (p.z - hi.z);
        return d2;
    }

    void build(const ddg::SurfaceMesh& m) {
        mesh = &m;
        const std::size_t nf = m.triangles.size();
        order.resize(nf);
        face_normals.resize(nf);
        std::vector<geom::Vec3d> centroids(nf);
        for (std::size_t f = 0; f < nf; ++f) {
            order[f] = static_cast<std::uint32_t>(f);
            const auto& t = m.triangles[f];
            const auto& a = m.vertices[t[0]];
            const auto& b = m.vertices[t[1]];
            const auto& c = m.vertices[t[2]];
            face_normals[f] = face_normal_d(a, b, c);
            centroids[f] = {(a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0,
                            (a.z + b.z + c.z) / 3.0};
        }
        nodes.clear();
        if (nf == 0) return;
        nodes.reserve(nf * 2);

        auto build_rec = [&](auto& self, std::uint32_t start,
                             std::uint32_t count) -> std::uint32_t {
            const auto idx = static_cast<std::uint32_t>(nodes.size());
            nodes.push_back(Node{});
            geom::Vec3d lo{std::numeric_limits<double>::infinity(),
                           std::numeric_limits<double>::infinity(),
                           std::numeric_limits<double>::infinity()};
            geom::Vec3d hi{-std::numeric_limits<double>::infinity(),
                           -std::numeric_limits<double>::infinity(),
                           -std::numeric_limits<double>::infinity()};
            for (std::uint32_t i = start; i < start + count; ++i) {
                const auto& t = m.triangles[order[i]];
                for (int k = 0; k < 3; ++k) {
                    const auto& p = m.vertices[t[static_cast<std::size_t>(k)]];
                    lo.x = std::min(lo.x, p.x);
                    lo.y = std::min(lo.y, p.y);
                    lo.z = std::min(lo.z, p.z);
                    hi.x = std::max(hi.x, p.x);
                    hi.y = std::max(hi.y, p.y);
                    hi.z = std::max(hi.z, p.z);
                }
            }
            nodes[idx].lo = lo;
            nodes[idx].hi = hi;
            if (count <= 8) {
                nodes[idx].start = start;
                nodes[idx].count = count;
                return idx;
            }
            const double ex = hi.x - lo.x, ey = hi.y - lo.y, ez = hi.z - lo.z;
            const int axis = (ex >= ey && ex >= ez) ? 0 : (ey >= ez ? 1 : 2);
            const std::uint32_t mid = start + count / 2;
            std::nth_element(order.begin() + static_cast<std::ptrdiff_t>(start),
                             order.begin() + static_cast<std::ptrdiff_t>(mid),
                             order.begin() + static_cast<std::ptrdiff_t>(start + count),
                             [&](std::uint32_t lhs, std::uint32_t rhs) {
                                 const auto& ca = centroids[lhs];
                                 const auto& cb = centroids[rhs];
                                 const double va = (axis == 0) ? ca.x : (axis == 1 ? ca.y : ca.z);
                                 const double vb = (axis == 0) ? cb.x : (axis == 1 ? cb.y : cb.z);
                                 return (va != vb) ? (va < vb) : (lhs < rhs);
                             });
            const std::uint32_t l = self(self, start, mid - start);
            const std::uint32_t r = self(self, mid, start + count - mid);
            nodes[idx].left = l;
            nodes[idx].right = r;
            return idx;
        };
        build_rec(build_rec, 0, static_cast<std::uint32_t>(nf));
    }

    struct QueryHit {
        std::uint32_t tri = 0;
        double u = 1.0, v = 0.0, w = 0.0;
        double dist2 = std::numeric_limits<double>::infinity();
        bool found = false;
    };

    /// Find closest triangle to `p`, optionally filtering by material ID and/or normal alignment.
    QueryHit query(const geom::Vec3d& p, const geom::Vec3d& pref_normal, bool require_facing,
                   const std::vector<std::uint32_t>* mat_ids = nullptr, std::uint32_t req_mat = 0,
                   bool filter_mat = false) const {
        QueryHit best;
        if (!mesh || nodes.empty()) return best;

        std::vector<std::uint32_t> stack;
        stack.reserve(64);
        stack.push_back(0);
        while (!stack.empty()) {
            const Node& nd = nodes[stack.back()];
            stack.pop_back();
            if (box_dist2(p, nd.lo, nd.hi) > best.dist2) continue;
            if (nd.count > 0) {
                for (std::uint32_t i = nd.start; i < nd.start + nd.count; ++i) {
                    const std::uint32_t f = order[i];
                    if (filter_mat && mat_ids && (*mat_ids)[f] != req_mat) continue;
                    if (require_facing && ddg::v_dot(face_normals[f], pref_normal) <= 0.15) {
                        continue;
                    }
                    const auto& t = mesh->triangles[f];
                    const ClosestTriResult ct = closest_point_on_triangle(
                        p, mesh->vertices[t[0]], mesh->vertices[t[1]], mesh->vertices[t[2]]);
                    if (ct.dist2 < best.dist2) {
                        best.tri = f;
                        best.u = ct.u;
                        best.v = ct.v;
                        best.w = ct.w;
                        best.dist2 = ct.dist2;
                        best.found = true;
                    }
                }
            } else {
                const double dl = box_dist2(p, nodes[nd.left].lo, nodes[nd.left].hi);
                const double dr = box_dist2(p, nodes[nd.right].lo, nodes[nd.right].hi);
                if (dl < dr) {
                    if (dr <= best.dist2) stack.push_back(nd.right);
                    if (dl <= best.dist2) stack.push_back(nd.left);
                } else {
                    if (dl <= best.dist2) stack.push_back(nd.left);
                    if (dr <= best.dist2) stack.push_back(nd.right);
                }
            }
        }
        return best;
    }
};

// Octahedron normal encoding / decoding (Cigolle et al. 2014) for compact KRS v2 normal streams.
inline std::array<double, 2> oct_encode(const Vec3f& n_in) noexcept {
    const Vec3f n = normalize_f3(n_in);
    const double l1 = std::abs(n[0]) + std::abs(n[1]) + std::abs(n[2]);
    double x = (l1 > 1e-15) ? (n[0] / l1) : 0.0;
    double y = (l1 > 1e-15) ? (n[1] / l1) : 0.0;
    if (n[2] < 0.0) {
        const double ox = x;
        const double oy = y;
        x = (1.0 - std::abs(oy)) * (ox >= 0.0 ? 1.0 : -1.0);
        y = (1.0 - std::abs(ox)) * (oy >= 0.0 ? 1.0 : -1.0);
    }
    return {x * 0.5 + 0.5, y * 0.5 + 0.5};  // [0, 1]^2
}

inline Vec3f oct_decode(double u01, double v01) noexcept {
    double x = u01 * 2.0 - 1.0;
    double y = v01 * 2.0 - 1.0;
    const double z = 1.0 - std::abs(x) - std::abs(y);
    if (z < 0.0) {
        const double ox = x;
        const double oy = y;
        x = (1.0 - std::abs(oy)) * (ox >= 0.0 ? 1.0 : -1.0);
        y = (1.0 - std::abs(ox)) * (oy >= 0.0 ? 1.0 : -1.0);
    }
    return normalize_f3({static_cast<float>(x), static_cast<float>(y), static_cast<float>(z)});
}

/// Helper: encode a quantized `D`-component per-corner attribute using Edgebreaker-ordered
/// per-vertex base values (`nv` entries, optionally predicted from `pred_base`) + sparse
/// per-corner seam overrides (`nf * 3` binary mask + differing corner residuals).
template <std::size_t D>
inline void encode_corner_attr_stream(
    const ddg::SurfaceMesh& dec,
    const std::vector<std::array<std::array<std::int64_t, D>, 3>>& qcorners,
    const std::vector<std::array<std::int64_t, D>>* pred_base, codec::ByteWriter& out) {
    const std::size_t nv = dec.vertices.size();
    const std::size_t nf = dec.triangles.size();

    std::vector<std::array<std::int64_t, D>> base(nv);
    std::vector<std::uint8_t> seen(nv, 0);
    for (std::size_t f = 0; f < nf; ++f) {
        const auto& t = dec.triangles[f];
        for (int k = 0; k < 3; ++k) {
            const std::uint32_t v = t[static_cast<std::size_t>(k)];
            if (!seen[v]) {
                seen[v] = 1;
                base[v] = qcorners[f][static_cast<std::size_t>(k)];
            }
        }
    }

    // Encode per-vertex base stream (either geometry-predicted residual or delta in EB vertex
    // order)
    for (std::size_t d = 0; d < D; ++d) {
        std::vector<std::int64_t> res(nv);
        std::int64_t prev = 0;
        for (std::size_t v = 0; v < nv; ++v) {
            if (pred_base) {
                res[v] = base[v][d] - (*pred_base)[v][d];
            } else {
                res[v] = base[v][d] - prev;
                prev = base[v][d];
            }
        }
        codec::encode_signed_residuals(res, out);
    }

    // Check if any corner differs from its vertex base (UV seam / sharp crease)
    std::vector<std::uint8_t> seam_mask(nf * 3, 0);
    std::size_t n_seams = 0;
    for (std::size_t f = 0; f < nf; ++f) {
        const auto& t = dec.triangles[f];
        for (int k = 0; k < 3; ++k) {
            const std::uint32_t v = t[static_cast<std::size_t>(k)];
            if (qcorners[f][static_cast<std::size_t>(k)] != base[v]) {
                seam_mask[f * 3 + static_cast<std::size_t>(k)] = 1;
                ++n_seams;
            }
        }
    }
    if (n_seams == 0) {
        out.u8(0u);
    } else {
        out.u8(1u);
        codec::rans_encode_symbols(seam_mask, 2, out);
        for (std::size_t d = 0; d < D; ++d) {
            std::vector<std::int64_t> sres;
            sres.reserve(n_seams);
            for (std::size_t f = 0; f < nf; ++f) {
                const auto& t = dec.triangles[f];
                for (int k = 0; k < 3; ++k) {
                    if (seam_mask[f * 3 + static_cast<std::size_t>(k)]) {
                        const std::uint32_t v = t[static_cast<std::size_t>(k)];
                        sres.push_back(qcorners[f][static_cast<std::size_t>(k)][d] - base[v][d]);
                    }
                }
            }
            codec::encode_signed_residuals(sres, out);
        }
    }
}

template <std::size_t D>
inline bool decode_corner_attr_stream(
    const ddg::SurfaceMesh& dec, const std::vector<std::array<std::int64_t, D>>* pred_base,
    codec::ByteReader& in, std::vector<std::array<std::array<std::int64_t, D>, 3>>& qcorners) {
    const std::size_t nv = dec.vertices.size();
    const std::size_t nf = dec.triangles.size();

    std::vector<std::array<std::int64_t, D>> base(nv);
    for (std::size_t d = 0; d < D; ++d) {
        std::vector<std::int64_t> res;
        if (!codec::decode_signed_residuals(in, res) || res.size() != nv) return false;
        std::int64_t acc = 0;
        for (std::size_t v = 0; v < nv; ++v) {
            if (pred_base) {
                base[v][d] = (*pred_base)[v][d] + res[v];
            } else {
                acc += res[v];
                base[v][d] = acc;
            }
        }
    }

    qcorners.resize(nf);
    for (std::size_t f = 0; f < nf; ++f) {
        const auto& t = dec.triangles[f];
        for (int k = 0; k < 3; ++k) {
            qcorners[f][static_cast<std::size_t>(k)] = base[t[static_cast<std::size_t>(k)]];
        }
    }

    const std::uint8_t has_seams = in.u8();
    if (!in.ok) return false;
    if (has_seams) {
        std::vector<std::uint8_t> seam_mask;
        if (!codec::rans_decode_symbols(in, seam_mask) || seam_mask.size() != nf * 3) return false;
        std::size_t n_seams = 0;
        for (std::uint8_t b : seam_mask) n_seams += (b != 0 ? 1u : 0u);
        for (std::size_t d = 0; d < D; ++d) {
            std::vector<std::int64_t> sres;
            if (!codec::decode_signed_residuals(in, sres) || sres.size() != n_seams) return false;
            std::size_t si = 0;
            for (std::size_t f = 0; f < nf; ++f) {
                for (int k = 0; k < 3; ++k) {
                    if (seam_mask[f * 3 + static_cast<std::size_t>(k)]) {
                        qcorners[f][static_cast<std::size_t>(k)][d] += sres[si++];
                    }
                }
            }
        }
    }
    return true;
}

/// Compute area-weighted smooth vertex normals from decoded geometry for normal prediction.
inline std::vector<std::array<std::int64_t, 2>> predict_oct_vertex_normals(
    const ddg::SurfaceMesh& m, std::int64_t qmax) {
    const std::size_t nv = m.vertices.size();
    std::vector<geom::Vec3d> acc(nv, {0.0, 0.0, 0.0});
    for (const auto& t : m.triangles) {
        const geom::Vec3d c = ddg::v_cross(ddg::v_sub(m.vertices[t[1]], m.vertices[t[0]]),
                                           ddg::v_sub(m.vertices[t[2]], m.vertices[t[0]]));
        for (int k = 0; k < 3; ++k) {
            acc[t[static_cast<std::size_t>(k)]] =
                ddg::v_add(acc[t[static_cast<std::size_t>(k)]], c);
        }
    }
    std::vector<std::array<std::int64_t, 2>> pred(nv);
    for (std::size_t v = 0; v < nv; ++v) {
        const geom::Vec3d n = ddg::v_normalize_safe(acc[v]);
        const auto oc =
            oct_encode({static_cast<float>(n.x), static_cast<float>(n.y), static_cast<float>(n.z)});
        pred[v] = {std::clamp<std::int64_t>(static_cast<std::int64_t>(std::llround(oc[0] * qmax)),
                                            0, qmax),
                   std::clamp<std::int64_t>(static_cast<std::int64_t>(std::llround(oc[1] * qmax)),
                                            0, qmax)};
    }
    return pred;
}

}  // namespace detail

// ============================================================================
// 3. Attribute-Preserving Exact CSG Booleans & Plane Clipping
// ============================================================================

struct AttributedBoolOptions {
    csg::AutoBoolOptions bool_opt{};
    /// When true, compute crease normals automatically if neither input carried normals.
    bool auto_normals_if_missing = false;
    double auto_crease_angle_deg = 45.0;
};

/// Execute exact 3D Boolean operation on two `AttributedMesh`es and transfer all per-face
/// materials and per-corner UVs, normals (with automatic orientation flip on inverted cavity
/// faces), RGBA colors, and matching named scalar channels via exact `tri_src` / `tri_tag`
/// barycentrics.
inline AttributedMesh boolean_attributed(const AttributedMesh& a, const AttributedMesh& b,
                                         csg::BoolOp op, const AttributedBoolOptions& opt = {}) {
    AttributedMesh res;
    if (a.surface.triangles.empty() && b.surface.triangles.empty()) return res;

    // 1. Unified GridTransform covering both meshes
    geom::Vec3d lo{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(),
                   std::numeric_limits<double>::infinity()};
    geom::Vec3d hi{-std::numeric_limits<double>::infinity(),
                   -std::numeric_limits<double>::infinity(),
                   -std::numeric_limits<double>::infinity()};
    auto expand = [&](const ddg::SurfaceMesh& m) {
        for (const auto& p : m.vertices) {
            lo.x = std::min(lo.x, p.x);
            lo.y = std::min(lo.y, p.y);
            lo.z = std::min(lo.z, p.z);
            hi.x = std::max(hi.x, p.x);
            hi.y = std::max(hi.y, p.y);
            hi.z = std::max(hi.z, p.z);
        }
    };
    expand(a.surface);
    expand(b.surface);

    const geom::GridTransform xf = geom::GridTransform::from_bounds(lo, hi);
    const auto to_tri_mesh = [&](const ddg::SurfaceMesh& sm) {
        mesh::TriMesh tm;
        tm.vertices.resize(sm.vertices.size());
        for (std::size_t i = 0; i < sm.vertices.size(); ++i) {
            tm.vertices[i] = geom::quantize(sm.vertices[i], xf);
        }
        tm.triangles = sm.triangles;
        return tm;
    };

    const mesh::TriMesh ta = to_tri_mesh(a.surface);
    const mesh::TriMesh tb = to_tri_mesh(b.surface);

    // 2. Exact Boolean
    const csg::SoupMesh out = csg::boolean_mesh_auto(ta, tb, op, false, false, opt.bool_opt);
    const std::size_t nv = out.vertices.size();
    const std::size_t nf = out.triangles.size();

    res.surface.vertices.resize(nv);
    std::vector<geom::Vec3d> out_qpts(nv);
    for (std::size_t i = 0; i < nv; ++i) {
        out_qpts[i] = geom::to_double3(out.vertices[i]);
        res.surface.vertices[i] = {xf.origin.x + xf.scale * out_qpts[i].x,
                                   xf.origin.y + xf.scale * out_qpts[i].y,
                                   xf.origin.z + xf.scale * out_qpts[i].z};
    }
    res.surface.triangles = out.triangles;

    if (nf == 0) return res;

    // 3. Attribute transfer using exact tri_src / tri_tag
    const bool want_mat = a.has_materials() || b.has_materials();
    const bool want_uv = a.has_uvs() || b.has_uvs();
    const bool want_nrm = a.has_normals() || b.has_normals();
    const bool want_col = a.has_colors() || b.has_colors();

    if (want_mat) res.material_ids.assign(nf, 0u);
    if (want_uv) res.corner_uvs.assign(nf, {{{0.0f, 0.0f}, {0.0f, 0.0f}, {0.0f, 0.0f}}});
    if (want_nrm) {
        res.corner_normals.assign(nf,
                                  {{{0.0f, 0.0f, 1.0f}, {0.0f, 0.0f, 1.0f}, {0.0f, 0.0f, 1.0f}}});
    }
    if (want_col) {
        res.corner_colors.assign(
            nf, {{{1.0f, 1.0f, 1.0f, 1.0f}, {1.0f, 1.0f, 1.0f, 1.0f}, {1.0f, 1.0f, 1.0f, 1.0f}}});
    }

    // Collect union of named scalar channels
    std::vector<std::string> ch_names;
    auto register_ch = [&](const std::vector<ScalarChannel>& chs) {
        for (const auto& ch : chs) {
            if (std::find(ch_names.begin(), ch_names.end(), ch.name) == ch_names.end()) {
                ch_names.push_back(ch.name);
            }
        }
    };
    register_ch(a.scalar_channels);
    register_ch(b.scalar_channels);
    res.scalar_channels.resize(ch_names.size());
    std::vector<const ScalarChannel*> ch_a(ch_names.size(), nullptr);
    std::vector<const ScalarChannel*> ch_b(ch_names.size(), nullptr);
    for (std::size_t ci = 0; ci < ch_names.size(); ++ci) {
        res.scalar_channels[ci].name = ch_names[ci];
        res.scalar_channels[ci].corner_values.assign(nf, {0.0f, 0.0f, 0.0f});
        for (const auto& ch : a.scalar_channels) {
            if (ch.name == ch_names[ci] && ch.corner_values.size() == a.num_triangles()) {
                ch_a[ci] = &ch;
            }
        }
        for (const auto& ch : b.scalar_channels) {
            if (ch.name == ch_names[ci] && ch.corner_values.size() == b.num_triangles()) {
                ch_b[ci] = &ch;
            }
        }
    }

    const auto ip_to_d = [](const geom::IPoint& p) noexcept -> geom::Vec3d {
        return {static_cast<double>(p.x), static_cast<double>(p.y), static_cast<double>(p.z)};
    };

    const bool have_tags = (out.tri_src.size() == nf && out.tri_tag.size() == nf);
    for (std::size_t i = 0; i < nf; ++i) {
        const auto& ot = out.triangles[i];
        const geom::Vec3d o_nrm = detail::face_normal_d(
            res.surface.vertices[ot[0]], res.surface.vertices[ot[1]], res.surface.vertices[ot[2]]);
        if (!have_tags) {
            if (want_nrm) {
                const Vec3f fn{static_cast<float>(o_nrm.x), static_cast<float>(o_nrm.y),
                               static_cast<float>(o_nrm.z)};
                res.corner_normals[i] = {fn, fn, fn};
            }
            continue;
        }
        const int src = out.tri_src[i];
        const std::uint32_t tag = out.tri_tag[i];
        if ((src != 0 && src != 1) || tag == csg::kNoPolyTag) {
            if (want_nrm) {
                const Vec3f fn{static_cast<float>(o_nrm.x), static_cast<float>(o_nrm.y),
                               static_cast<float>(o_nrm.z)};
                res.corner_normals[i] = {fn, fn, fn};
            }
            continue;
        }

        const AttributedMesh& src_m = (src == 0) ? a : b;
        const mesh::TriMesh& src_tm = (src == 0) ? ta : tb;
        if (tag >= src_tm.triangles.size()) continue;

        if (want_mat) {
            res.material_ids[i] =
                src_m.has_materials() ? src_m.material_ids[tag] : static_cast<std::uint32_t>(src);
        }

        const mesh::Tri& st = src_tm.triangles[tag];
        const geom::Vec3d sa = ip_to_d(src_tm.vertices[st[0]]);
        const geom::Vec3d sb = ip_to_d(src_tm.vertices[st[1]]);
        const geom::Vec3d sc = ip_to_d(src_tm.vertices[st[2]]);
        const geom::Vec3d s_nrm = detail::face_normal_d(sa, sb, sc);
        const bool flipped = (ddg::v_dot(o_nrm, s_nrm) < 0.0);

        for (int k = 0; k < 3; ++k) {
            const csg::BarycentricWeights bw =
                csg::barycentric_on_triangle(out_qpts[ot[static_cast<std::size_t>(k)]], sa, sb, sc);
            const double bu = bw.valid ? bw.u : (1.0 / 3.0);
            const double bv = bw.valid ? bw.v : (1.0 / 3.0);
            const double bw_w = bw.valid ? bw.w : (1.0 / 3.0);

            if (want_uv && src_m.has_uvs()) {
                const auto& uvs = src_m.corner_uvs[tag];
                res.corner_uvs[i][static_cast<std::size_t>(k)] =
                    detail::lerp_f2(uvs[0], uvs[1], uvs[2], bu, bv, bw_w);
            }
            if (want_nrm) {
                if (src_m.has_normals()) {
                    const auto& ns = src_m.corner_normals[tag];
                    res.corner_normals[i][static_cast<std::size_t>(k)] =
                        detail::lerp_n3(ns[0], ns[1], ns[2], bu, bv, bw_w, flipped);
                } else {
                    res.corner_normals[i][static_cast<std::size_t>(k)] = {
                        static_cast<float>(o_nrm.x), static_cast<float>(o_nrm.y),
                        static_cast<float>(o_nrm.z)};
                }
            }
            if (want_col && src_m.has_colors()) {
                const auto& cs = src_m.corner_colors[tag];
                res.corner_colors[i][static_cast<std::size_t>(k)] =
                    detail::lerp_f4_clamped(cs[0], cs[1], cs[2], bu, bv, bw_w);
            }
            for (std::size_t ci = 0; ci < ch_names.size(); ++ci) {
                const ScalarChannel* sc_ptr = (src == 0) ? ch_a[ci] : ch_b[ci];
                if (sc_ptr) {
                    const auto& vals = sc_ptr->corner_values[tag];
                    res.scalar_channels[ci].corner_values[i][static_cast<std::size_t>(k)] =
                        static_cast<float>(bu * vals[0] + bv * vals[1] + bw_w * vals[2]);
                }
            }
        }
    }

    if (!want_nrm && opt.auto_normals_if_missing) {
        res.compute_crease_normals(opt.auto_crease_angle_deg);
    }
    return res;
}

/// Exact plane clipping of an `AttributedMesh` preserving original attributes on cut faces
/// and generating clean planar UVs, cap normal, and `cap_material_id` on newly created cap faces.
inline AttributedMesh clip_attributed(const AttributedMesh& m, const geom::Vec3d& plane_normal,
                                      double plane_offset, bool keep_positive = true,
                                      std::uint32_t cap_material_id = 0) {
    AttributedMesh res;
    if (m.surface.triangles.empty()) return res;

    geom::Vec3d lo{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(),
                   std::numeric_limits<double>::infinity()};
    geom::Vec3d hi{-std::numeric_limits<double>::infinity(),
                   -std::numeric_limits<double>::infinity(),
                   -std::numeric_limits<double>::infinity()};
    for (const auto& p : m.surface.vertices) {
        lo.x = std::min(lo.x, p.x);
        lo.y = std::min(lo.y, p.y);
        lo.z = std::min(lo.z, p.z);
        hi.x = std::max(hi.x, p.x);
        hi.y = std::max(hi.y, p.y);
        hi.z = std::max(hi.z, p.z);
    }
    const geom::GridTransform xf = geom::GridTransform::from_bounds(lo, hi);

    mesh::TriMesh tm;
    tm.vertices.resize(m.surface.vertices.size());
    for (std::size_t i = 0; i < m.surface.vertices.size(); ++i) {
        tm.vertices[i] = geom::quantize(m.surface.vertices[i], xf);
    }
    tm.triangles = m.surface.triangles;

    // Build exact plane in quantized space from 3 non-collinear points on `dot(n, x) + d = 0`
    const geom::Vec3d nn = ddg::v_normalize_safe(plane_normal);
    if (ddg::v_norm2(nn) < 0.25) return res;
    const geom::Vec3d ref = (std::abs(nn.x) < 0.9) ? geom::Vec3d{1, 0, 0} : geom::Vec3d{0, 1, 0};
    const geom::Vec3d t1 = ddg::v_normalize_safe(ddg::v_cross(nn, ref));
    const geom::Vec3d t2 = ddg::v_cross(nn, t1);
    const geom::Vec3d p0 = ddg::v_scale(nn, -plane_offset);
    const double span = std::max({hi.x - lo.x, hi.y - lo.y, hi.z - lo.z, 1.0}) * 0.25;
    const geom::IPoint q0 = geom::quantize(p0, xf);
    const geom::IPoint q1 = geom::quantize(ddg::v_add(p0, ddg::v_scale(t1, span)), xf);
    const geom::IPoint q2 = geom::quantize(ddg::v_add(p0, ddg::v_scale(t2, span)), xf);
    const geom::PlaneD pl = geom::plane_from_triangle(q0, q1, q2);
    if (geom::is_degenerate(pl)) return res;

    const csg::PolySoup clipped = csg::clip(tm, pl, keep_positive);
    const csg::SoupMesh out = csg::to_mesh(clipped);

    const std::size_t nv = out.vertices.size();
    const std::size_t nf = out.triangles.size();
    res.surface.vertices.resize(nv);
    std::vector<geom::Vec3d> out_qpts(nv);
    for (std::size_t i = 0; i < nv; ++i) {
        out_qpts[i] = geom::to_double3(out.vertices[i]);
        res.surface.vertices[i] = {xf.origin.x + xf.scale * out_qpts[i].x,
                                   xf.origin.y + xf.scale * out_qpts[i].y,
                                   xf.origin.z + xf.scale * out_qpts[i].z};
    }
    res.surface.triangles = out.triangles;
    if (nf == 0) return res;

    const bool want_mat = m.has_materials() || cap_material_id != 0;
    const bool want_uv = m.has_uvs();
    const bool want_nrm = m.has_normals();
    const bool want_col = m.has_colors();

    if (want_mat) res.material_ids.assign(nf, cap_material_id);
    if (want_uv) res.corner_uvs.assign(nf, {{{0, 0}, {0, 0}, {0, 0}}});
    if (want_nrm) res.corner_normals.assign(nf, {{{0, 0, 1}, {0, 0, 1}, {0, 0, 1}}});
    if (want_col) {
        res.corner_colors.assign(nf, {{{1, 1, 1, 1}, {1, 1, 1, 1}, {1, 1, 1, 1}}});
    }
    res.scalar_channels.resize(m.scalar_channels.size());
    for (std::size_t ci = 0; ci < m.scalar_channels.size(); ++ci) {
        res.scalar_channels[ci].name = m.scalar_channels[ci].name;
        res.scalar_channels[ci].corner_values.assign(nf, {0.0f, 0.0f, 0.0f});
    }

    const auto ip_to_d = [](const geom::IPoint& p) noexcept -> geom::Vec3d {
        return {static_cast<double>(p.x), static_cast<double>(p.y), static_cast<double>(p.z)};
    };
    const double uv_scale = 1.0 / std::max(span * 4.0, 1e-6);

    for (std::size_t i = 0; i < nf; ++i) {
        const auto& ot = out.triangles[i];
        const geom::Vec3d o_nrm = detail::face_normal_d(
            res.surface.vertices[ot[0]], res.surface.vertices[ot[1]], res.surface.vertices[ot[2]]);
        const bool is_cap = (i >= out.tri_tag.size() || out.tri_tag[i] == csg::kNoPolyTag ||
                             out.tri_tag[i] >= tm.triangles.size());
        if (is_cap) {
            if (want_mat) res.material_ids[i] = cap_material_id;
            for (int k = 0; k < 3; ++k) {
                const geom::Vec3d rel =
                    ddg::v_sub(res.surface.vertices[ot[static_cast<std::size_t>(k)]], p0);
                if (want_uv) {
                    res.corner_uvs[i][static_cast<std::size_t>(k)] = {
                        static_cast<float>(ddg::v_dot(rel, t1) * uv_scale + 0.5),
                        static_cast<float>(ddg::v_dot(rel, t2) * uv_scale + 0.5)};
                }
                if (want_nrm) {
                    res.corner_normals[i][static_cast<std::size_t>(k)] = {
                        static_cast<float>(o_nrm.x), static_cast<float>(o_nrm.y),
                        static_cast<float>(o_nrm.z)};
                }
            }
            continue;
        }
        const std::uint32_t tag = out.tri_tag[i];
        if (want_mat) res.material_ids[i] = m.has_materials() ? m.material_ids[tag] : 0u;
        const mesh::Tri& st = tm.triangles[tag];
        const geom::Vec3d sa = ip_to_d(tm.vertices[st[0]]);
        const geom::Vec3d sb = ip_to_d(tm.vertices[st[1]]);
        const geom::Vec3d sc = ip_to_d(tm.vertices[st[2]]);
        const bool flipped = (ddg::v_dot(o_nrm, detail::face_normal_d(sa, sb, sc)) < 0.0);
        for (int k = 0; k < 3; ++k) {
            const csg::BarycentricWeights bw =
                csg::barycentric_on_triangle(out_qpts[ot[static_cast<std::size_t>(k)]], sa, sb, sc);
            const double bu = bw.valid ? bw.u : (1.0 / 3.0);
            const double bv = bw.valid ? bw.v : (1.0 / 3.0);
            const double bw_w = bw.valid ? bw.w : (1.0 / 3.0);
            if (want_uv) {
                const auto& uvs = m.corner_uvs[tag];
                res.corner_uvs[i][static_cast<std::size_t>(k)] =
                    detail::lerp_f2(uvs[0], uvs[1], uvs[2], bu, bv, bw_w);
            }
            if (want_nrm) {
                const auto& ns = m.corner_normals[tag];
                res.corner_normals[i][static_cast<std::size_t>(k)] =
                    detail::lerp_n3(ns[0], ns[1], ns[2], bu, bv, bw_w, flipped);
            }
            if (want_col) {
                const auto& cs = m.corner_colors[tag];
                res.corner_colors[i][static_cast<std::size_t>(k)] =
                    detail::lerp_f4_clamped(cs[0], cs[1], cs[2], bu, bv, bw_w);
            }
            for (std::size_t ci = 0; ci < m.scalar_channels.size(); ++ci) {
                if (m.scalar_channels[ci].corner_values.size() == m.num_triangles()) {
                    const auto& vals = m.scalar_channels[ci].corner_values[tag];
                    res.scalar_channels[ci].corner_values[i][static_cast<std::size_t>(k)] =
                        static_cast<float>(bu * vals[0] + bv * vals[1] + bw_w * vals[2]);
                }
            }
        }
    }
    return res;
}

// ============================================================================
// 4. Attribute-Preserving Certified QEM Simplification
// ============================================================================

struct AttributedQemResult {
    AttributedMesh mesh;
    remesh::QemResult qem_stats;
};

/// Simplify an `AttributedMesh` using Certified Non-Self-Intersecting QEM
/// (`simplify_qem_certified`) and transfer all per-face materials and per-corner
/// UVs/normals/colors/scalar channels via facing-aware & material-aware BVH barycentric projection
/// (preventing UV seam bleed).
inline AttributedQemResult simplify_attributed_qem(const AttributedMesh& src,
                                                   std::size_t target_triangles,
                                                   const remesh::QemOptions& qem_opt = {}) {
    AttributedQemResult res;
    remesh::QemOptions opt = qem_opt;
    opt.target_triangles = target_triangles;
    res.qem_stats = remesh::simplify_qem_certified(src.surface, opt);
    res.mesh.surface = res.qem_stats.surface;

    const std::size_t nf = res.mesh.num_triangles();
    if (nf == 0 || !src.has_any_attributes()) return res;

    detail::ClosestTriBvh bvh;
    bvh.build(src.surface);

    const bool has_mat = src.has_materials();
    const bool has_uv = src.has_uvs();
    const bool has_nrm = src.has_normals();
    const bool has_col = src.has_colors();

    if (has_mat) res.mesh.material_ids.resize(nf, 0u);
    if (has_uv) res.mesh.corner_uvs.resize(nf);
    if (has_nrm) res.mesh.corner_normals.resize(nf);
    if (has_col) res.mesh.corner_colors.resize(nf);
    res.mesh.scalar_channels.resize(src.scalar_channels.size());
    for (std::size_t ci = 0; ci < src.scalar_channels.size(); ++ci) {
        res.mesh.scalar_channels[ci].name = src.scalar_channels[ci].name;
        res.mesh.scalar_channels[ci].corner_values.assign(nf, {0.0f, 0.0f, 0.0f});
    }

    for (std::size_t f = 0; f < nf; ++f) {
        const auto& t = res.mesh.surface.triangles[f];
        const geom::Vec3d& pa = res.mesh.surface.vertices[t[0]];
        const geom::Vec3d& pb = res.mesh.surface.vertices[t[1]];
        const geom::Vec3d& pc = res.mesh.surface.vertices[t[2]];
        const geom::Vec3d fn = detail::face_normal_d(pa, pb, pc);
        const geom::Vec3d cen{(pa.x + pb.x + pc.x) / 3.0, (pa.y + pb.y + pc.y) / 3.0,
                              (pa.z + pb.z + pc.z) / 3.0};

        auto chit = bvh.query(cen, fn, true);
        if (!chit.found) chit = bvh.query(cen, fn, false);
        const std::uint32_t face_mat = (has_mat && chit.found) ? src.material_ids[chit.tri] : 0u;
        if (has_mat) res.mesh.material_ids[f] = face_mat;

        for (int k = 0; k < 3; ++k) {
            const geom::Vec3d& qp = res.mesh.surface.vertices[t[static_cast<std::size_t>(k)]];
            // Bias slightly toward face centroid when querying to stay inside the triangle's own
            // UV chart / crease side across sharp seam boundaries.
            const geom::Vec3d probe = ddg::v_add(ddg::v_scale(qp, 0.999), ddg::v_scale(cen, 0.001));
            auto hit = bvh.query(probe, fn, true, has_mat ? &src.material_ids : nullptr, face_mat,
                                 has_mat);
            if (!hit.found) hit = bvh.query(qp, fn, true);
            if (!hit.found) hit = bvh.query(qp, fn, false);
            if (!hit.found) continue;

            // Evaluate exact clamped barycentrics at true corner `qp` on the selected source face
            const auto& st = src.surface.triangles[hit.tri];
            const detail::ClosestTriResult exact_c = detail::closest_point_on_triangle(
                qp, src.surface.vertices[st[0]], src.surface.vertices[st[1]],
                src.surface.vertices[st[2]]);

            if (has_uv) {
                const auto& uvs = src.corner_uvs[hit.tri];
                res.mesh.corner_uvs[f][static_cast<std::size_t>(k)] =
                    detail::lerp_f2(uvs[0], uvs[1], uvs[2], exact_c.u, exact_c.v, exact_c.w);
            }
            if (has_nrm) {
                const auto& ns = src.corner_normals[hit.tri];
                res.mesh.corner_normals[f][static_cast<std::size_t>(k)] =
                    detail::lerp_n3(ns[0], ns[1], ns[2], exact_c.u, exact_c.v, exact_c.w, false);
            }
            if (has_col) {
                const auto& cs = src.corner_colors[hit.tri];
                res.mesh.corner_colors[f][static_cast<std::size_t>(k)] =
                    detail::lerp_f4_clamped(cs[0], cs[1], cs[2], exact_c.u, exact_c.v, exact_c.w);
            }
            for (std::size_t ci = 0; ci < src.scalar_channels.size(); ++ci) {
                if (src.scalar_channels[ci].corner_values.size() == src.num_triangles()) {
                    const auto& vals = src.scalar_channels[ci].corner_values[hit.tri];
                    res.mesh.scalar_channels[ci].corner_values[f][static_cast<std::size_t>(k)] =
                        static_cast<float>(exact_c.u * vals[0] + exact_c.v * vals[1] +
                                           exact_c.w * vals[2]);
                }
            }
        }
    }
    return res;
}

// ============================================================================
// 5. KRS v2 Attributed Compression Codec (100% Backward Compatible with KRS v1)
// ============================================================================

struct AttributedEncodeOptions {
    codec::MeshEncodeOptions mesh_opt{};
    int uv_bits = 12;      // 8..16 (12-bit = sub-pixel on 4K texture)
    int normal_bits = 10;  // 8..14 (10-bit octahedron < 0.08 deg error)
    int scalar_bits = 12;  // 8..16
};

struct AttributedCodecStats {
    bool ok = false;
    bool is_v2_attributed = false;
    codec::MeshCodecStats geom_stats{};
    std::size_t total_bytes = 0;
    std::size_t geom_bytes = 0;
    std::size_t attr_bytes = 0;
    std::uint8_t attr_flags = 0;
};

struct AttributedEncodeResult {
    std::vector<std::uint8_t> bytes;
    AttributedCodecStats stats;
};

struct AttributedDecodeResult {
    AttributedMesh mesh;
    AttributedCodecStats stats;
    bool ok = false;
};

namespace detail {

static constexpr std::uint8_t kKrsVersionAttr = 2u;
static constexpr std::uint8_t kAttrFlagMaterials = 1u << 0u;
static constexpr std::uint8_t kAttrFlagUvs = 1u << 1u;
static constexpr std::uint8_t kAttrFlagNormals = 1u << 2u;
static constexpr std::uint8_t kAttrFlagColors = 1u << 3u;
static constexpr std::uint8_t kAttrFlagScalars = 1u << 4u;

/// Build an exact mapping from decoded KRS v1 triangles back to input `(face_idx, corner_rot)`
/// so Edgebreaker's deterministic triangle/vertex reordering preserves exact face & corner
/// attributes.
inline void match_decoded_to_input_faces(const ddg::SurfaceMesh& orig, const ddg::SurfaceMesh& dec,
                                         std::vector<std::uint32_t>& dec_to_orig_face,
                                         std::vector<std::uint8_t>& dec_to_orig_rot) {
    const std::size_t nf_dec = dec.triangles.size();
    const std::size_t nf_orig = orig.triangles.size();
    dec_to_orig_face.assign(nf_dec, 0u);
    dec_to_orig_rot.assign(nf_dec, 0u);
    if (nf_dec == 0 || nf_orig == 0) return;

    // Fast path: identical vertex/triangle layout
    bool identical = (nf_dec == nf_orig && dec.vertices.size() == orig.vertices.size());
    if (identical) {
        for (std::size_t f = 0; f < nf_dec; ++f) {
            if (dec.triangles[f] != orig.triangles[f]) {
                identical = false;
                break;
            }
        }
    }
    if (identical) {
        for (std::size_t f = 0; f < nf_dec; ++f)
            dec_to_orig_face[f] = static_cast<std::uint32_t>(f);
        return;
    }

    // General path (Edgebreaker reordered vertices & faces): match each decoded triangle centroid
    // and corner coordinates via BVH on the original mesh.
    ClosestTriBvh bvh;
    bvh.build(orig);
    for (std::size_t f = 0; f < nf_dec; ++f) {
        const auto& dt = dec.triangles[f];
        const geom::Vec3d& d0 = dec.vertices[dt[0]];
        const geom::Vec3d& d1 = dec.vertices[dt[1]];
        const geom::Vec3d& d2 = dec.vertices[dt[2]];
        const geom::Vec3d cen{(d0.x + d1.x + d2.x) / 3.0, (d0.y + d1.y + d2.y) / 3.0,
                              (d0.z + d1.z + d2.z) / 3.0};
        const geom::Vec3d fn = face_normal_d(d0, d1, d2);
        auto hit = bvh.query(cen, fn, true);
        if (!hit.found) hit = bvh.query(cen, fn, false);
        const std::uint32_t of = hit.found ? hit.tri : 0u;
        dec_to_orig_face[f] = of;

        // Match cyclic corner rotation minimizing corner distance sum
        const auto& ot = orig.triangles[of];
        const geom::Vec3d oq[3] = {orig.vertices[ot[0]], orig.vertices[ot[1]],
                                   orig.vertices[ot[2]]};
        std::uint8_t best_rot = 0;
        double best_err = std::numeric_limits<double>::infinity();
        for (std::uint8_t rot = 0; rot < 3; ++rot) {
            const double err = ddg::v_norm2(ddg::v_sub(d0, oq[rot % 3])) +
                               ddg::v_norm2(ddg::v_sub(d1, oq[(rot + 1) % 3])) +
                               ddg::v_norm2(ddg::v_sub(d2, oq[(rot + 2) % 3]));
            if (err < best_err) {
                best_err = err;
                best_rot = rot;
            }
        }
        dec_to_orig_rot[f] = best_rot;
    }
}

}  // namespace detail

/// Encode an `AttributedMesh` into KRS format (`.krs`).
/// - Geometry-only meshes emit standard KRS v1 bytes directly (zero overhead).
/// - Attributed meshes emit KRS v2 (`"KRS\0"`, version=2, CRC-32) combining KRS v1 geometry with
///   delta-predicted + rANS-compressed materials, UVs, octahedron normals, RGBA8 colors & scalars.
inline AttributedEncodeResult encode_attributed_krs(const AttributedMesh& m,
                                                    const AttributedEncodeOptions& opt = {}) {
    AttributedEncodeResult res;
    auto geom_enc = codec::encode_surface_mesh(m.surface, opt.mesh_opt);
    if (!geom_enc.stats.ok) return res;

    res.stats.geom_stats = geom_enc.stats;
    res.stats.geom_bytes = geom_enc.bytes.size();

    if (!m.has_any_attributes()) {
        res.bytes = std::move(geom_enc.bytes);
        res.stats.ok = true;
        res.stats.is_v2_attributed = false;
        res.stats.total_bytes = res.bytes.size();
        return res;
    }

    // Align attributes to decoded KRS v1 triangle & corner ordering
    auto dec_geom = codec::decode_surface_mesh(geom_enc.bytes);
    if (!dec_geom.ok) return res;

    const std::size_t nf = dec_geom.mesh.triangles.size();
    std::vector<std::uint32_t> dec_to_orig;
    std::vector<std::uint8_t> dec_rot;
    detail::match_decoded_to_input_faces(m.surface, dec_geom.mesh, dec_to_orig, dec_rot);

    std::uint8_t flags = 0;
    if (m.has_materials()) flags |= detail::kAttrFlagMaterials;
    if (m.has_uvs()) flags |= detail::kAttrFlagUvs;
    if (m.has_normals()) flags |= detail::kAttrFlagNormals;
    if (m.has_colors()) flags |= detail::kAttrFlagColors;
    std::vector<std::size_t> active_scalars;
    for (std::size_t ci = 0; ci < m.scalar_channels.size(); ++ci) {
        if (m.scalar_channels[ci].corner_values.size() == m.num_triangles()) {
            active_scalars.push_back(ci);
        }
    }
    if (!active_scalars.empty()) flags |= detail::kAttrFlagScalars;

    codec::ByteWriter payload;
    payload.varint(geom_enc.bytes.size());
    payload.bytes(geom_enc.bytes.data(), geom_enc.bytes.size());
    payload.u8(flags);

    // 1. Materials: delta-predicted signed residuals via rANS
    if (flags & detail::kAttrFlagMaterials) {
        std::vector<std::int64_t> deltas(nf);
        std::int64_t prev = 0;
        for (std::size_t f = 0; f < nf; ++f) {
            const std::int64_t v = static_cast<std::int64_t>(m.material_ids[dec_to_orig[f]]);
            deltas[f] = v - prev;
            prev = v;
        }
        codec::encode_signed_residuals(deltas, payload);
    }

    // 2. Corner UVs: quantized to `uv_bits` with Vertex-Base + Seam-Override + rANS
    if (flags & detail::kAttrFlagUvs) {
        const int qbits = std::clamp(opt.uv_bits, 8, 16);
        const std::int64_t qmax = (std::int64_t{1} << qbits) - 1;
        double umin = std::numeric_limits<double>::infinity();
        double vmin = std::numeric_limits<double>::infinity();
        double umax = -std::numeric_limits<double>::infinity();
        double vmax = -std::numeric_limits<double>::infinity();
        for (std::size_t f = 0; f < nf; ++f) {
            const auto& cu = m.corner_uvs[dec_to_orig[f]];
            for (int k = 0; k < 3; ++k) {
                umin = std::min<double>(umin, cu[static_cast<std::size_t>(k)][0]);
                umax = std::max<double>(umax, cu[static_cast<std::size_t>(k)][0]);
                vmin = std::min<double>(vmin, cu[static_cast<std::size_t>(k)][1]);
                vmax = std::max<double>(vmax, cu[static_cast<std::size_t>(k)][1]);
            }
        }
        const double uspan = (umax - umin > 1e-12) ? (umax - umin) : 1.0;
        const double vspan = (vmax - vmin > 1e-12) ? (vmax - vmin) : 1.0;
        payload.u8(static_cast<std::uint8_t>(qbits));
        payload.f64(umin);
        payload.f64(uspan);
        payload.f64(vmin);
        payload.f64(vspan);

        std::vector<std::array<std::array<std::int64_t, 2>, 3>> quv(nf);
        for (std::size_t f = 0; f < nf; ++f) {
            const auto& cu = m.corner_uvs[dec_to_orig[f]];
            const std::uint8_t rot = dec_rot[f];
            for (int k = 0; k < 3; ++k) {
                const auto& uv = cu[(rot + static_cast<std::uint8_t>(k)) % 3u];
                quv[f][static_cast<std::size_t>(k)] = {
                    std::clamp<std::int64_t>(
                        static_cast<std::int64_t>(std::llround((uv[0] - umin) / uspan * qmax)), 0,
                        qmax),
                    std::clamp<std::int64_t>(
                        static_cast<std::int64_t>(std::llround((uv[1] - vmin) / vspan * qmax)), 0,
                        qmax)};
            }
        }
        detail::encode_corner_attr_stream<2>(dec_geom.mesh, quv, nullptr, payload);
    }

    // 3. Corner Normals: Geometry-Predicted Octahedron + Vertex-Base + Seam-Override + rANS
    if (flags & detail::kAttrFlagNormals) {
        const int nbits = std::clamp(opt.normal_bits, 8, 14);
        const std::int64_t qmax = (std::int64_t{1} << nbits) - 1;
        payload.u8(static_cast<std::uint8_t>(nbits));
        const auto pred_n = detail::predict_oct_vertex_normals(dec_geom.mesh, qmax);
        std::vector<std::array<std::array<std::int64_t, 2>, 3>> qn(nf);
        for (std::size_t f = 0; f < nf; ++f) {
            const auto& cn = m.corner_normals[dec_to_orig[f]];
            const std::uint8_t rot = dec_rot[f];
            for (int k = 0; k < 3; ++k) {
                const auto oc = detail::oct_encode(cn[(rot + static_cast<std::uint8_t>(k)) % 3u]);
                qn[f][static_cast<std::size_t>(k)] = {
                    std::clamp<std::int64_t>(static_cast<std::int64_t>(std::llround(oc[0] * qmax)),
                                             0, qmax),
                    std::clamp<std::int64_t>(static_cast<std::int64_t>(std::llround(oc[1] * qmax)),
                                             0, qmax)};
            }
        }
        detail::encode_corner_attr_stream<2>(dec_geom.mesh, qn, &pred_n, payload);
    }

    // 4. Corner Colors: RGBA8 Vertex-Base + Seam-Override + rANS
    if (flags & detail::kAttrFlagColors) {
        std::vector<std::array<std::array<std::int64_t, 4>, 3>> qc(nf);
        for (std::size_t f = 0; f < nf; ++f) {
            const auto& cc = m.corner_colors[dec_to_orig[f]];
            const std::uint8_t rot = dec_rot[f];
            for (int k = 0; k < 3; ++k) {
                const auto& col = cc[(rot + static_cast<std::uint8_t>(k)) % 3u];
                for (int c = 0; c < 4; ++c) {
                    qc[f][static_cast<std::size_t>(k)][static_cast<std::size_t>(c)] =
                        std::clamp<std::int64_t>(
                            static_cast<std::int64_t>(std::llround(
                                std::clamp(col[static_cast<std::size_t>(c)], 0.0f, 1.0f) * 255.0f)),
                            0, 255);
                }
            }
        }
        detail::encode_corner_attr_stream<4>(dec_geom.mesh, qc, nullptr, payload);
    }

    // 5. Named Scalar Channels: Vertex-Base + Seam-Override + rANS
    if (flags & detail::kAttrFlagScalars) {
        const int sbits = std::clamp(opt.scalar_bits, 8, 16);
        const std::int64_t qmax = (std::int64_t{1} << sbits) - 1;
        payload.varint(active_scalars.size());
        payload.u8(static_cast<std::uint8_t>(sbits));
        for (std::size_t ci : active_scalars) {
            const auto& ch = m.scalar_channels[ci];
            payload.varint(ch.name.size());
            payload.bytes(reinterpret_cast<const std::uint8_t*>(ch.name.data()), ch.name.size());
            double smin = std::numeric_limits<double>::infinity();
            double smax = -std::numeric_limits<double>::infinity();
            for (std::size_t f = 0; f < nf; ++f) {
                const auto& cv = ch.corner_values[dec_to_orig[f]];
                for (int k = 0; k < 3; ++k) {
                    smin = std::min<double>(smin, cv[static_cast<std::size_t>(k)]);
                    smax = std::max<double>(smax, cv[static_cast<std::size_t>(k)]);
                }
            }
            const double span = (smax - smin > 1e-12) ? (smax - smin) : 1.0;
            payload.f64(smin);
            payload.f64(span);
            std::vector<std::array<std::array<std::int64_t, 1>, 3>> qs(nf);
            for (std::size_t f = 0; f < nf; ++f) {
                const auto& cv = ch.corner_values[dec_to_orig[f]];
                const std::uint8_t rot = dec_rot[f];
                for (int k = 0; k < 3; ++k) {
                    const double v = cv[(rot + static_cast<std::uint8_t>(k)) % 3u];
                    qs[f][static_cast<std::size_t>(k)][0] = std::clamp<std::int64_t>(
                        static_cast<std::int64_t>(std::llround((v - smin) / span * qmax)), 0, qmax);
                }
            }
            detail::encode_corner_attr_stream<1>(dec_geom.mesh, qs, nullptr, payload);
        }
    }

    const std::uint32_t crc = codec::crc32_ieee(payload.buf.data(), payload.buf.size());
    codec::ByteWriter container;
    container.u32(codec::detail::kKrsMagic);
    container.u8(detail::kKrsVersionAttr);
    container.u32(crc);
    container.bytes(payload.buf.data(), payload.buf.size());

    res.bytes = std::move(container.buf);
    res.stats.ok = true;
    res.stats.is_v2_attributed = true;
    res.stats.total_bytes = res.bytes.size();
    res.stats.attr_bytes =
        (res.bytes.size() > res.stats.geom_bytes) ? (res.bytes.size() - res.stats.geom_bytes) : 0;
    res.stats.attr_flags = flags;
    return res;
}

/// Decode either KRS v1 (geometry-only) or KRS v2 (geometry + attributes) into `AttributedMesh`.
inline AttributedDecodeResult decode_attributed_krs(const std::uint8_t* data, std::size_t size) {
    AttributedDecodeResult res;
    if (!data || size < 12) return res;

    codec::ByteReader r(data, size);
    const std::uint32_t magic = r.u32();
    const std::uint8_t ver = r.u8();
    if (!r.ok || magic != codec::detail::kKrsMagic) return res;

    if (ver == codec::detail::kKrsVersion) {
        auto g = codec::decode_surface_mesh(data, size);
        if (!g.ok) return res;
        res.mesh.surface = std::move(g.mesh);
        res.stats.ok = true;
        res.stats.is_v2_attributed = false;
        res.stats.geom_stats = g.stats;
        res.stats.total_bytes = size;
        res.stats.geom_bytes = size;
        res.ok = true;
        return res;
    }

    if (ver != detail::kKrsVersionAttr) return res;

    const std::uint32_t expected_crc = r.u32();
    if (!r.ok) return res;
    const std::uint32_t actual_crc = codec::crc32_ieee(data + r.pos, size - r.pos);
    if (actual_crc != expected_crc) return res;

    const std::uint64_t geom_len = r.varint();
    if (!r.ok || geom_len == 0 || geom_len > r.remaining()) return res;
    auto g = codec::decode_surface_mesh(data + r.pos, static_cast<std::size_t>(geom_len));
    if (!g.ok) return res;
    r.pos += static_cast<std::size_t>(geom_len);

    res.mesh.surface = std::move(g.mesh);
    const std::size_t nf = res.mesh.num_triangles();
    const std::uint8_t flags = r.u8();
    if (!r.ok) return res;

    if (flags & detail::kAttrFlagMaterials) {
        std::vector<std::int64_t> deltas;
        if (!codec::decode_signed_residuals(r, deltas) || deltas.size() != nf) return res;
        res.mesh.material_ids.resize(nf);
        std::int64_t acc = 0;
        for (std::size_t f = 0; f < nf; ++f) {
            acc += deltas[f];
            res.mesh.material_ids[f] = static_cast<std::uint32_t>(std::max<std::int64_t>(0, acc));
        }
    }

    if (flags & detail::kAttrFlagUvs) {
        const std::uint8_t qbits = r.u8();
        const double umin = r.f64();
        const double uspan = r.f64();
        const double vmin = r.f64();
        const double vspan = r.f64();
        if (!r.ok || qbits < 1 || qbits > 24) return res;
        std::vector<std::array<std::array<std::int64_t, 2>, 3>> quv;
        if (!detail::decode_corner_attr_stream<2>(res.mesh.surface, nullptr, r, quv)) return res;
        const double inv_q = 1.0 / static_cast<double>((std::int64_t{1} << qbits) - 1);
        res.mesh.corner_uvs.resize(nf);
        for (std::size_t f = 0; f < nf; ++f) {
            for (int k = 0; k < 3; ++k) {
                res.mesh.corner_uvs[f][static_cast<std::size_t>(k)] = {
                    static_cast<float>(umin +
                                       static_cast<double>(quv[f][static_cast<std::size_t>(k)][0]) *
                                           inv_q * uspan),
                    static_cast<float>(vmin +
                                       static_cast<double>(quv[f][static_cast<std::size_t>(k)][1]) *
                                           inv_q * vspan)};
            }
        }
    }

    if (flags & detail::kAttrFlagNormals) {
        const std::uint8_t nbits = r.u8();
        if (!r.ok || nbits < 1 || nbits > 20) return res;
        const std::int64_t qmax = (std::int64_t{1} << nbits) - 1;
        const auto pred_n = detail::predict_oct_vertex_normals(res.mesh.surface, qmax);
        std::vector<std::array<std::array<std::int64_t, 2>, 3>> qn;
        if (!detail::decode_corner_attr_stream<2>(res.mesh.surface, &pred_n, r, qn)) return res;
        const double inv_q = 1.0 / static_cast<double>(qmax);
        res.mesh.corner_normals.resize(nf);
        for (std::size_t f = 0; f < nf; ++f) {
            for (int k = 0; k < 3; ++k) {
                res.mesh.corner_normals[f][static_cast<std::size_t>(k)] = detail::oct_decode(
                    static_cast<double>(qn[f][static_cast<std::size_t>(k)][0]) * inv_q,
                    static_cast<double>(qn[f][static_cast<std::size_t>(k)][1]) * inv_q);
            }
        }
    }

    if (flags & detail::kAttrFlagColors) {
        std::vector<std::array<std::array<std::int64_t, 4>, 3>> qc;
        if (!detail::decode_corner_attr_stream<4>(res.mesh.surface, nullptr, r, qc)) return res;
        res.mesh.corner_colors.resize(nf);
        for (std::size_t f = 0; f < nf; ++f) {
            for (int k = 0; k < 3; ++k) {
                for (int c = 0; c < 4; ++c) {
                    res.mesh.corner_colors[f][static_cast<std::size_t>(k)]
                                          [static_cast<std::size_t>(c)] =
                        static_cast<float>(std::clamp<std::int64_t>(
                            qc[f][static_cast<std::size_t>(k)][static_cast<std::size_t>(c)], 0,
                            255)) /
                        255.0f;
                }
            }
        }
    }

    if (flags & detail::kAttrFlagScalars) {
        const std::uint64_t nch = r.varint();
        const std::uint8_t sbits = r.u8();
        if (!r.ok || nch > 64 || sbits < 1 || sbits > 24) return res;
        const double inv_q = 1.0 / static_cast<double>((std::int64_t{1} << sbits) - 1);
        res.mesh.scalar_channels.resize(static_cast<std::size_t>(nch));
        for (std::size_t ci = 0; ci < static_cast<std::size_t>(nch); ++ci) {
            const std::uint64_t nlen = r.varint();
            if (!r.ok || nlen > r.remaining() || nlen > 256) return res;
            res.mesh.scalar_channels[ci].name.assign(reinterpret_cast<const char*>(data + r.pos),
                                                     static_cast<std::size_t>(nlen));
            r.pos += static_cast<std::size_t>(nlen);
            const double smin = r.f64();
            const double span = r.f64();
            std::vector<std::array<std::array<std::int64_t, 1>, 3>> qs;
            if (!r.ok || !detail::decode_corner_attr_stream<1>(res.mesh.surface, nullptr, r, qs)) {
                return res;
            }
            res.mesh.scalar_channels[ci].corner_values.resize(nf);
            for (std::size_t f = 0; f < nf; ++f) {
                for (int k = 0; k < 3; ++k) {
                    res.mesh.scalar_channels[ci].corner_values[f][static_cast<std::size_t>(k)] =
                        static_cast<float>(
                            smin + static_cast<double>(qs[f][static_cast<std::size_t>(k)][0]) *
                                       inv_q * span);
                }
            }
        }
    }

    res.stats.ok = true;
    res.stats.is_v2_attributed = true;
    res.stats.geom_stats = g.stats;
    res.stats.total_bytes = size;
    res.stats.geom_bytes = static_cast<std::size_t>(geom_len);
    res.stats.attr_bytes = (size > res.stats.geom_bytes) ? (size - res.stats.geom_bytes) : 0;
    res.stats.attr_flags = flags;
    res.ok = true;
    return res;
}

inline AttributedDecodeResult decode_attributed_krs(const std::vector<std::uint8_t>& bytes) {
    return decode_attributed_krs(bytes.data(), bytes.size());
}

// ============================================================================
// 6. Standard Attributed I/O: Wavefront OBJ (v/vt/vn/usemtl) & glTF 2.0 GLB
// ============================================================================

inline std::string write_obj_attributed(const AttributedMesh& m) {
    std::string out;
    out.reserve(m.num_vertices() * 40 + m.num_triangles() * 64 + 128);
    out += "# Krisite AttributedMesh OBJ\n";
    char buf[160];
    for (const auto& v : m.surface.vertices) {
        std::snprintf(buf, sizeof(buf), "v %.9g %.9g %.9g\n", v.x, v.y, v.z);
        out += buf;
    }

    const bool has_uv = m.has_uvs();
    const bool has_nrm = m.has_normals();
    const bool has_mat = m.has_materials();
    const std::size_t nf = m.num_triangles();

    if (has_uv) {
        for (std::size_t f = 0; f < nf; ++f) {
            for (int k = 0; k < 3; ++k) {
                const auto& uv = m.corner_uvs[f][static_cast<std::size_t>(k)];
                std::snprintf(buf, sizeof(buf), "vt %.7g %.7g\n", uv[0], uv[1]);
                out += buf;
            }
        }
    }
    if (has_nrm) {
        for (std::size_t f = 0; f < nf; ++f) {
            for (int k = 0; k < 3; ++k) {
                const auto& n = m.corner_normals[f][static_cast<std::size_t>(k)];
                std::snprintf(buf, sizeof(buf), "vn %.7g %.7g %.7g\n", n[0], n[1], n[2]);
                out += buf;
            }
        }
    }

    std::uint32_t cur_mat = std::numeric_limits<std::uint32_t>::max();
    for (std::size_t f = 0; f < nf; ++f) {
        if (has_mat && m.material_ids[f] != cur_mat) {
            cur_mat = m.material_ids[f];
            std::snprintf(buf, sizeof(buf), "usemtl mat_%u\n", cur_mat);
            out += buf;
        }
        const auto& t = m.surface.triangles[f];
        const std::size_t v0 = t[0] + 1, v1 = t[1] + 1, v2 = t[2] + 1;
        const std::size_t c0 = f * 3 + 1, c1 = f * 3 + 2, c2 = f * 3 + 3;
        if (has_uv && has_nrm) {
            std::snprintf(buf, sizeof(buf), "f %zu/%zu/%zu %zu/%zu/%zu %zu/%zu/%zu\n", v0, c0, c0,
                          v1, c1, c1, v2, c2, c2);
        } else if (has_uv) {
            std::snprintf(buf, sizeof(buf), "f %zu/%zu %zu/%zu %zu/%zu\n", v0, c0, v1, c1, v2, c2);
        } else if (has_nrm) {
            std::snprintf(buf, sizeof(buf), "f %zu//%zu %zu//%zu %zu//%zu\n", v0, c0, v1, c1, v2,
                          c2);
        } else {
            std::snprintf(buf, sizeof(buf), "f %zu %zu %zu\n", v0, v1, v2);
        }
        out += buf;
    }
    return out;
}

struct AttributedIoResult {
    AttributedMesh mesh;
    bool ok = false;
    std::string format;
};

inline AttributedIoResult read_obj_attributed(std::string_view text) {
    AttributedIoResult res;
    res.format = "obj";
    std::vector<Vec2f> uvs;
    std::vector<Vec3f> nrms;
    std::unordered_map<std::string, std::uint32_t> mat_table;
    std::uint32_t cur_mat = 0;
    bool seen_mat = false;
    bool seen_uv = false;
    bool seen_nrm = false;

    std::vector<std::array<std::int64_t, 3>> f_uv_idx;
    std::vector<std::array<std::int64_t, 3>> f_nrm_idx;

    auto resolve = [](std::int64_t idx, std::size_t count) -> std::int64_t {
        if (idx > 0 && static_cast<std::size_t>(idx) <= count) return idx - 1;
        if (idx < 0 && static_cast<std::size_t>(-idx) <= count) {
            return static_cast<std::int64_t>(count) + idx;
        }
        return -1;
    };

    std::size_t pos = 0;
    while (pos < text.size()) {
        std::size_t nl = text.find('\n', pos);
        if (nl == std::string_view::npos) nl = text.size();
        std::string_view line = text.substr(pos, nl - pos);
        pos = (nl < text.size()) ? (nl + 1) : text.size();

        while (!line.empty() && (line.front() == ' ' || line.front() == '\t')) {
            line.remove_prefix(1);
        }
        while (!line.empty() &&
               (line.back() == '\r' || line.back() == ' ' || line.back() == '\t')) {
            line.remove_suffix(1);
        }
        if (line.empty() || line.front() == '#') continue;

        if (line.size() >= 2 && line[0] == 'v' && (line[1] == ' ' || line[1] == '\t')) {
            double x = 0, y = 0, z = 0;
            if (std::sscanf(std::string(line.substr(2)).c_str(), "%lf %lf %lf", &x, &y, &z) == 3) {
                res.mesh.surface.vertices.push_back({x, y, z});
            }
        } else if (line.size() >= 3 && line[0] == 'v' && line[1] == 't' &&
                   (line[2] == ' ' || line[2] == '\t')) {
            float u = 0, v = 0;
            if (std::sscanf(std::string(line.substr(3)).c_str(), "%f %f", &u, &v) >= 2) {
                uvs.push_back({u, v});
            }
        } else if (line.size() >= 3 && line[0] == 'v' && line[1] == 'n' &&
                   (line[2] == ' ' || line[2] == '\t')) {
            float x = 0, y = 0, z = 0;
            if (std::sscanf(std::string(line.substr(3)).c_str(), "%f %f %f", &x, &y, &z) == 3) {
                nrms.push_back(detail::normalize_f3({x, y, z}));
            }
        } else if (line.size() > 7 && line.substr(0, 7) == "usemtl ") {
            std::string mname(line.substr(7));
            seen_mat = true;
            // Parse "mat_<N>" directly if formatted by Krisite, else assign sequential ID
            if (mname.size() > 4 && mname.substr(0, 4) == "mat_") {
                char* endp = nullptr;
                unsigned long v = std::strtoul(mname.c_str() + 4, &endp, 10);
                if (endp && *endp == '\0') {
                    cur_mat = static_cast<std::uint32_t>(v);
                    mat_table[mname] = cur_mat;
                    continue;
                }
            }
            auto it = mat_table.find(mname);
            if (it == mat_table.end()) {
                const auto id = static_cast<std::uint32_t>(mat_table.size());
                mat_table[mname] = id;
                cur_mat = id;
            } else {
                cur_mat = it->second;
            }
        } else if (line.size() >= 2 && line[0] == 'f' && (line[1] == ' ' || line[1] == '\t')) {
            struct FCorner {
                std::int64_t v = -1;
                std::int64_t vt = -1;
                std::int64_t vn = -1;
            };
            std::vector<FCorner> poly;
            std::string_view rest = line.substr(2);
            while (!rest.empty()) {
                while (!rest.empty() && (rest.front() == ' ' || rest.front() == '\t')) {
                    rest.remove_prefix(1);
                }
                if (rest.empty()) break;
                std::size_t sp = rest.find_first_of(" \t");
                std::string_view tok = (sp == std::string_view::npos) ? rest : rest.substr(0, sp);
                rest = (sp == std::string_view::npos) ? std::string_view{} : rest.substr(sp);

                FCorner fc;
                const std::size_t s1 = tok.find('/');
                auto parse_i64 = [](std::string_view s) -> std::int64_t {
                    if (s.empty()) return 0;
                    return std::strtoll(std::string(s).c_str(), nullptr, 10);
                };
                if (s1 == std::string_view::npos) {
                    fc.v = resolve(parse_i64(tok), res.mesh.surface.vertices.size());
                } else {
                    fc.v = resolve(parse_i64(tok.substr(0, s1)), res.mesh.surface.vertices.size());
                    const std::size_t s2 = tok.find('/', s1 + 1);
                    if (s2 == std::string_view::npos) {
                        fc.vt = resolve(parse_i64(tok.substr(s1 + 1)), uvs.size());
                    } else {
                        fc.vt = resolve(parse_i64(tok.substr(s1 + 1, s2 - s1 - 1)), uvs.size());
                        fc.vn = resolve(parse_i64(tok.substr(s2 + 1)), nrms.size());
                    }
                }
                if (fc.v >= 0) poly.push_back(fc);
            }
            for (std::size_t k = 1; k + 1 < poly.size(); ++k) {
                const FCorner c[3] = {poly[0], poly[k], poly[k + 1]};
                res.mesh.surface.triangles.push_back({static_cast<mesh::VertexId>(c[0].v),
                                                      static_cast<mesh::VertexId>(c[1].v),
                                                      static_cast<mesh::VertexId>(c[2].v)});
                res.mesh.material_ids.push_back(cur_mat);
                f_uv_idx.push_back({c[0].vt, c[1].vt, c[2].vt});
                f_nrm_idx.push_back({c[0].vn, c[1].vn, c[2].vn});
                if (c[0].vt >= 0 || c[1].vt >= 0 || c[2].vt >= 0) seen_uv = true;
                if (c[0].vn >= 0 || c[1].vn >= 0 || c[2].vn >= 0) seen_nrm = true;
            }
        }
    }

    const std::size_t nf = res.mesh.num_triangles();
    if (!seen_mat) res.mesh.material_ids.clear();
    if (seen_uv) {
        res.mesh.corner_uvs.resize(nf);
        for (std::size_t f = 0; f < nf; ++f) {
            for (int k = 0; k < 3; ++k) {
                const std::int64_t idx = f_uv_idx[f][static_cast<std::size_t>(k)];
                res.mesh.corner_uvs[f][static_cast<std::size_t>(k)] =
                    (idx >= 0) ? uvs[static_cast<std::size_t>(idx)] : Vec2f{0.0f, 0.0f};
            }
        }
    }
    if (seen_nrm) {
        res.mesh.corner_normals.resize(nf);
        for (std::size_t f = 0; f < nf; ++f) {
            for (int k = 0; k < 3; ++k) {
                const std::int64_t idx = f_nrm_idx[f][static_cast<std::size_t>(k)];
                res.mesh.corner_normals[f][static_cast<std::size_t>(k)] =
                    (idx >= 0) ? nrms[static_cast<std::size_t>(idx)] : Vec3f{0.0f, 0.0f, 1.0f};
            }
        }
    }
    res.ok = !res.mesh.surface.triangles.empty();
    return res;
}

/// Write an `AttributedMesh` to standard glTF 2.0 binary `.glb` including
/// `POSITION`, `NORMAL`, `TEXCOORD_0`, and `COLOR_0` (cleanly splitting seam vertices).
inline std::vector<std::uint8_t> write_glb_attributed(const AttributedMesh& m) {
    const std::size_t nf = m.num_triangles();
    if (nf == 0) return {};

    const bool has_uv = m.has_uvs();
    const bool has_nrm = m.has_normals();
    const bool has_col = m.has_colors();

    // Seam-split vertex deduplication keyed by (vid, quantized uv, normal, color)
    struct Key {
        std::uint32_t v = 0;
        std::int32_t u = 0, w = 0;
        std::int32_t nx = 0, ny = 0, nz = 0;
        std::uint32_t rgba = 0;
        bool operator==(const Key& o) const noexcept {
            return v == o.v && u == o.u && w == o.w && nx == o.nx && ny == o.ny && nz == o.nz &&
                   rgba == o.rgba;
        }
    };
    struct KeyHash {
        std::size_t operator()(const Key& k) const noexcept {
            std::size_t h = std::hash<std::uint32_t>{}(k.v);
            auto mix = [&](std::uint64_t x) {
                h ^= std::hash<std::uint64_t>{}(x) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
            };
            mix(static_cast<std::uint64_t>(static_cast<std::uint32_t>(k.u)) |
                (static_cast<std::uint64_t>(static_cast<std::uint32_t>(k.w)) << 32));
            mix(static_cast<std::uint64_t>(static_cast<std::uint32_t>(k.nx)) ^
                (static_cast<std::uint64_t>(static_cast<std::uint32_t>(k.ny)) << 21) ^
                (static_cast<std::uint64_t>(static_cast<std::uint32_t>(k.nz)) << 42));
            mix(k.rgba);
            return h;
        }
    };

    std::unordered_map<Key, std::uint32_t, KeyHash> vmap;
    vmap.reserve(nf * 2);
    std::vector<Vec3f> out_pos;
    std::vector<Vec3f> out_nrm;
    std::vector<Vec2f> out_uv;
    std::vector<Vec4f> out_col;
    std::vector<std::uint32_t> out_idx;
    out_idx.reserve(nf * 3);

    float minp[3] = {std::numeric_limits<float>::infinity(), std::numeric_limits<float>::infinity(),
                     std::numeric_limits<float>::infinity()};
    float maxp[3] = {-std::numeric_limits<float>::infinity(),
                     -std::numeric_limits<float>::infinity(),
                     -std::numeric_limits<float>::infinity()};

    for (std::size_t f = 0; f < nf; ++f) {
        const auto& t = m.surface.triangles[f];
        for (int k = 0; k < 3; ++k) {
            const std::uint32_t vi = t[static_cast<std::size_t>(k)];
            Key key{};
            key.v = vi;
            Vec2f uv{0.0f, 0.0f};
            Vec3f nr{0.0f, 0.0f, 1.0f};
            Vec4f cl{1.0f, 1.0f, 1.0f, 1.0f};
            if (has_uv) {
                uv = m.corner_uvs[f][static_cast<std::size_t>(k)];
                key.u = static_cast<std::int32_t>(std::llround(uv[0] * 1e5));
                key.w = static_cast<std::int32_t>(std::llround(uv[1] * 1e5));
            }
            if (has_nrm) {
                nr = m.corner_normals[f][static_cast<std::size_t>(k)];
                key.nx = static_cast<std::int32_t>(std::llround(nr[0] * 1e4));
                key.ny = static_cast<std::int32_t>(std::llround(nr[1] * 1e4));
                key.nz = static_cast<std::int32_t>(std::llround(nr[2] * 1e4));
            }
            if (has_col) {
                cl = m.corner_colors[f][static_cast<std::size_t>(k)];
                const auto r8 =
                    static_cast<std::uint32_t>(std::clamp(cl[0], 0.0f, 1.0f) * 255.0f + 0.5f);
                const auto g8 =
                    static_cast<std::uint32_t>(std::clamp(cl[1], 0.0f, 1.0f) * 255.0f + 0.5f);
                const auto b8 =
                    static_cast<std::uint32_t>(std::clamp(cl[2], 0.0f, 1.0f) * 255.0f + 0.5f);
                const auto a8 =
                    static_cast<std::uint32_t>(std::clamp(cl[3], 0.0f, 1.0f) * 255.0f + 0.5f);
                key.rgba = r8 | (g8 << 8u) | (b8 << 16u) | (a8 << 24u);
            }
            auto it = vmap.find(key);
            if (it != vmap.end()) {
                out_idx.push_back(it->second);
            } else {
                const auto nid = static_cast<std::uint32_t>(out_pos.size());
                vmap.emplace(key, nid);
                const auto& p = m.surface.vertices[vi];
                const Vec3f pf{static_cast<float>(p.x), static_cast<float>(p.y),
                               static_cast<float>(p.z)};
                for (int a = 0; a < 3; ++a) {
                    minp[a] = std::min(minp[a], pf[static_cast<std::size_t>(a)]);
                    maxp[a] = std::max(maxp[a], pf[static_cast<std::size_t>(a)]);
                }
                out_pos.push_back(pf);
                if (has_nrm) out_nrm.push_back(nr);
                if (has_uv) out_uv.push_back(uv);
                if (has_col) out_col.push_back(cl);
                out_idx.push_back(nid);
            }
        }
    }

    // Build BIN buffer: [indices][positions][normals?][uvs?][colors?]
    std::vector<std::uint8_t> bin;
    const std::size_t idx_off = 0;
    const std::size_t idx_bytes = out_idx.size() * 4u;
    for (std::uint32_t id : out_idx) io::detail::append_u32_le(bin, id);

    const std::size_t pos_off = bin.size();
    const std::size_t pos_bytes = out_pos.size() * 12u;
    for (const auto& p : out_pos) {
        io::detail::append_f32_le(bin, p[0]);
        io::detail::append_f32_le(bin, p[1]);
        io::detail::append_f32_le(bin, p[2]);
    }

    std::size_t nrm_off = 0, nrm_bytes = 0;
    if (has_nrm) {
        nrm_off = bin.size();
        nrm_bytes = out_nrm.size() * 12u;
        for (const auto& n : out_nrm) {
            io::detail::append_f32_le(bin, n[0]);
            io::detail::append_f32_le(bin, n[1]);
            io::detail::append_f32_le(bin, n[2]);
        }
    }
    std::size_t uv_off = 0, uv_bytes = 0;
    if (has_uv) {
        uv_off = bin.size();
        uv_bytes = out_uv.size() * 8u;
        for (const auto& u : out_uv) {
            io::detail::append_f32_le(bin, u[0]);
            io::detail::append_f32_le(bin, u[1]);
        }
    }
    std::size_t col_off = 0, col_bytes = 0;
    if (has_col) {
        col_off = bin.size();
        col_bytes = out_col.size() * 16u;
        for (const auto& c : out_col) {
            io::detail::append_f32_le(bin, c[0]);
            io::detail::append_f32_le(bin, c[1]);
            io::detail::append_f32_le(bin, c[2]);
            io::detail::append_f32_le(bin, c[3]);
        }
    }
    while (bin.size() % 4u != 0u) bin.push_back(0u);

    // Build glTF 2.0 JSON
    std::string bv_json, acc_json, attr_json;
    int next_id = 0;
    auto add_view_acc = [&](std::size_t off, std::size_t len, int target, int comp_type,
                            std::size_t count, const char* type_str, const char* extra_acc) -> int {
        const int id = next_id++;
        char b1[256], b2[320];
        if (target != 0) {
            std::snprintf(b1, sizeof(b1),
                          "{\"buffer\":0,\"byteOffset\":%zu,\"byteLength\":%zu,\"target\":%d}", off,
                          len, target);
        } else {
            std::snprintf(b1, sizeof(b1), "{\"buffer\":0,\"byteOffset\":%zu,\"byteLength\":%zu}",
                          off, len);
        }
        std::snprintf(b2, sizeof(b2),
                      "{\"bufferView\":%d,\"componentType\":%d,\"count\":%zu,\"type\":\"%s\"%s}",
                      id, comp_type, count, type_str, extra_acc);
        if (!bv_json.empty()) bv_json += ",";
        bv_json += b1;
        if (!acc_json.empty()) acc_json += ",";
        acc_json += b2;
        return id;
    };

    const int idx_acc = add_view_acc(idx_off, idx_bytes, 34963, 5125, out_idx.size(), "SCALAR", "");
    char minmax[192];
    std::snprintf(minmax, sizeof(minmax), ",\"min\":[%.7g,%.7g,%.7g],\"max\":[%.7g,%.7g,%.7g]",
                  minp[0], minp[1], minp[2], maxp[0], maxp[1], maxp[2]);
    const int pos_acc =
        add_view_acc(pos_off, pos_bytes, 34962, 5126, out_pos.size(), "VEC3", minmax);
    attr_json += "\"POSITION\":" + std::to_string(pos_acc);
    if (has_nrm) {
        const int n_acc = add_view_acc(nrm_off, nrm_bytes, 34962, 5126, out_nrm.size(), "VEC3", "");
        attr_json += ",\"NORMAL\":" + std::to_string(n_acc);
    }
    if (has_uv) {
        const int u_acc = add_view_acc(uv_off, uv_bytes, 34962, 5126, out_uv.size(), "VEC2", "");
        attr_json += ",\"TEXCOORD_0\":" + std::to_string(u_acc);
    }
    if (has_col) {
        const int c_acc = add_view_acc(col_off, col_bytes, 34962, 5126, out_col.size(), "VEC4", "");
        attr_json += ",\"COLOR_0\":" + std::to_string(c_acc);
    }

    std::string json =
        "{\"asset\":{\"version\":\"2.0\",\"generator\":\"Krisite v0.6.2\"},"
        "\"scene\":0,\"scenes\":[{\"nodes\":[0]}],\"nodes\":[{\"mesh\":0}],"
        "\"meshes\":[{\"primitives\":[{\"attributes\":{" +
        attr_json + "},\"indices\":" + std::to_string(idx_acc) +
        "}]}],\"buffers\":[{\"byteLength\":" + std::to_string(bin.size()) + "}],\"bufferViews\":[" +
        bv_json + "],\"accessors\":[" + acc_json + "]}";
    while (json.size() % 4u != 0u) json.push_back(' ');

    const std::uint32_t total_len = 12u + 8u + static_cast<std::uint32_t>(json.size()) + 8u +
                                    static_cast<std::uint32_t>(bin.size());
    std::vector<std::uint8_t> glb;
    glb.reserve(total_len);
    io::detail::append_u32_le(glb, 0x46546C67u);  // "glTF"
    io::detail::append_u32_le(glb, 2u);
    io::detail::append_u32_le(glb, total_len);
    io::detail::append_u32_le(glb, static_cast<std::uint32_t>(json.size()));
    io::detail::append_u32_le(glb, 0x4E4F534Au);  // "JSON"
    glb.insert(glb.end(), json.begin(), json.end());
    io::detail::append_u32_le(glb, static_cast<std::uint32_t>(bin.size()));
    io::detail::append_u32_le(glb, 0x004E4942u);  // "BIN\0"
    glb.insert(glb.end(), bin.begin(), bin.end());
    return glb;
}

}  // namespace krisite::attr

#endif  // KRISITE_ATTR_MESH_ATTRIBUTES_HPP
