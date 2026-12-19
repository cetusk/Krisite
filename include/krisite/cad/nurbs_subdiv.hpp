// Krisite — Phase 16A: NURBS / B-Spline Curves & Surfaces + Loop & Catmull-Clark Subdivision
//
// Zero-dependency MIT C++20 header-only (-fno-exceptions -fno-rtti safe).
#ifndef KRISITE_CAD_NURBS_SUBDIV_HPP
#define KRISITE_CAD_NURBS_SUBDIV_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/geom/point.hpp"

namespace krisite::cad {

// ============================================================================
// 1. NURBS / B-Spline Basis (Cox-de Boor) & Curves
// ============================================================================

namespace nurbs_detail {

inline int find_knot_span(int n_ctrl, int degree, double u, const std::vector<double>& knots) {
    const int n = n_ctrl - 1;
    if (u >= knots[static_cast<std::size_t>(n + 1)]) return n;
    if (u <= knots[static_cast<std::size_t>(degree)]) return degree;
    int low = degree;
    int high = n + 1;
    int mid = (low + high) / 2;
    while (u < knots[static_cast<std::size_t>(mid)] ||
           u >= knots[static_cast<std::size_t>(mid + 1)]) {
        if (u < knots[static_cast<std::size_t>(mid)]) {
            high = mid;
        } else {
            low = mid;
        }
        mid = (low + high) / 2;
    }
    return mid;
}

/// Evaluate non-vanishing B-spline basis functions N_{span-p..span, p}(u) and optionally their
/// first derivatives dN/du.
inline void basis_funs_and_derivs(int span, double u, int p, const std::vector<double>& U,
                                  std::vector<double>& N, std::vector<double>* dN = nullptr) {
    const std::size_t psz = static_cast<std::size_t>(p + 1);
    std::vector<double> ndu(psz * psz, 0.0);
    std::vector<double> left(psz, 0.0), right(psz, 0.0);
    ndu[0] = 1.0;

    for (int j = 1; j <= p; ++j) {
        left[static_cast<std::size_t>(j)] = u - U[static_cast<std::size_t>(span + 1 - j)];
        right[static_cast<std::size_t>(j)] = U[static_cast<std::size_t>(span + j)] - u;
        double saved = 0.0;
        for (int r = 0; r < j; ++r) {
            const double denom =
                right[static_cast<std::size_t>(r + 1)] + left[static_cast<std::size_t>(j - r)];
            ndu[static_cast<std::size_t>(j) * psz + static_cast<std::size_t>(r)] = denom;
            const double temp =
                (std::abs(denom) > 1e-30)
                    ? (ndu[static_cast<std::size_t>(r) * psz + static_cast<std::size_t>(j - 1)] /
                       denom)
                    : 0.0;
            ndu[static_cast<std::size_t>(r) * psz + static_cast<std::size_t>(j)] =
                saved + right[static_cast<std::size_t>(r + 1)] * temp;
            saved = left[static_cast<std::size_t>(j - r)] * temp;
        }
        ndu[static_cast<std::size_t>(j) * psz + static_cast<std::size_t>(j)] = saved;
    }

    N.resize(psz);
    for (int j = 0; j <= p; ++j) {
        N[static_cast<std::size_t>(j)] =
            ndu[static_cast<std::size_t>(j) * psz + static_cast<std::size_t>(p)];
    }

    if (dN != nullptr) {
        dN->assign(psz, 0.0);
        if (p == 0) return;
        for (int r = 0; r <= p; ++r) {
            double d = 0.0;
            if (r > 0) {
                const double denom =
                    ndu[static_cast<std::size_t>(p) * psz + static_cast<std::size_t>(r - 1)];
                if (std::abs(denom) > 1e-30) {
                    d += ndu[static_cast<std::size_t>(r - 1) * psz +
                             static_cast<std::size_t>(p - 1)] /
                         denom;
                }
            }
            if (r < p) {
                const double denom =
                    ndu[static_cast<std::size_t>(p) * psz + static_cast<std::size_t>(r)];
                if (std::abs(denom) > 1e-30) {
                    d -= ndu[static_cast<std::size_t>(r) * psz + static_cast<std::size_t>(p - 1)] /
                         denom;
                }
            }
            (*dN)[static_cast<std::size_t>(r)] = static_cast<double>(p) * d;
        }
    }
}

}  // namespace nurbs_detail

struct NurbsCurve {
    int degree = 3;
    std::vector<geom::Vec3d> control_points;
    std::vector<double> weights;  // empty => all 1.0 (non-rational B-spline)
    std::vector<double> knots;    // size == control_points.size() + degree + 1

    [[nodiscard]] bool valid() const noexcept {
        return degree >= 1 && !control_points.empty() &&
               knots.size() == control_points.size() + static_cast<std::size_t>(degree) + 1u &&
               (weights.empty() || weights.size() == control_points.size());
    }

    [[nodiscard]] geom::Vec3d eval(double u) const {
        if (!valid()) return {0, 0, 0};
        const int n = static_cast<int>(control_points.size());
        const int span = nurbs_detail::find_knot_span(n, degree, u, knots);
        std::vector<double> N;
        nurbs_detail::basis_funs_and_derivs(span, u, degree, knots, N);

        geom::Vec3d num{0, 0, 0};
        double denom = 0.0;
        for (int i = 0; i <= degree; ++i) {
            const auto cid = static_cast<std::size_t>(span - degree + i);
            const double w = weights.empty() ? 1.0 : weights[cid];
            const double bw = N[static_cast<std::size_t>(i)] * w;
            num.x += bw * control_points[cid].x;
            num.y += bw * control_points[cid].y;
            num.z += bw * control_points[cid].z;
            denom += bw;
        }
        return (std::abs(denom) > 1e-30) ? ddg::v_scale(num, 1.0 / denom) : geom::Vec3d{0, 0, 0};
    }

    /// Exact analytical first derivative dC(u)/du via quotient rule on homogeneous coordinates.
    [[nodiscard]] geom::Vec3d derivative(double u) const {
        if (!valid()) return {0, 0, 0};
        const int n = static_cast<int>(control_points.size());
        const int span = nurbs_detail::find_knot_span(n, degree, u, knots);
        std::vector<double> N, dN;
        nurbs_detail::basis_funs_and_derivs(span, u, degree, knots, N, &dN);

        geom::Vec3d A{0, 0, 0}, dA{0, 0, 0};
        double W = 0.0, dW = 0.0;
        for (int i = 0; i <= degree; ++i) {
            const auto cid = static_cast<std::size_t>(span - degree + i);
            const double w = weights.empty() ? 1.0 : weights[cid];
            const double bw = N[static_cast<std::size_t>(i)] * w;
            const double dbw = dN[static_cast<std::size_t>(i)] * w;
            A = ddg::v_add(A, ddg::v_scale(control_points[cid], bw));
            dA = ddg::v_add(dA, ddg::v_scale(control_points[cid], dbw));
            W += bw;
            dW += dbw;
        }
        if (std::abs(W) <= 1e-30) return {0, 0, 0};
        const geom::Vec3d C = ddg::v_scale(A, 1.0 / W);
        return ddg::v_scale(ddg::v_sub(dA, ddg::v_scale(C, dW)), 1.0 / W);
    }

    /// Boehm knot insertion: inserts knot `u_new` without altering curve geometry.
    [[nodiscard]] NurbsCurve insert_knot(double u_new) const {
        if (!valid()) return *this;
        const int n = static_cast<int>(control_points.size());
        const int p = degree;
        const int k = nurbs_detail::find_knot_span(n, p, u_new, knots);

        NurbsCurve out;
        out.degree = p;
        out.knots.reserve(knots.size() + 1);
        for (int i = 0; i <= k; ++i) out.knots.push_back(knots[static_cast<std::size_t>(i)]);
        out.knots.push_back(u_new);
        for (int i = k + 1; i < static_cast<int>(knots.size()); ++i) {
            out.knots.push_back(knots[static_cast<std::size_t>(i)]);
        }

        out.control_points.resize(static_cast<std::size_t>(n + 1));
        out.weights.resize(static_cast<std::size_t>(n + 1));
        auto hw = [&](int idx) -> std::array<double, 4> {
            const double w = weights.empty() ? 1.0 : weights[static_cast<std::size_t>(idx)];
            const auto& pt = control_points[static_cast<std::size_t>(idx)];
            return {pt.x * w, pt.y * w, pt.z * w, w};
        };

        for (int i = 0; i <= k - p; ++i) {
            const auto q = hw(i);
            out.weights[static_cast<std::size_t>(i)] = q[3];
            out.control_points[static_cast<std::size_t>(i)] = {q[0] / q[3], q[1] / q[3],
                                                               q[2] / q[3]};
        }
        for (int i = k - p + 1; i <= k; ++i) {
            const double denom =
                knots[static_cast<std::size_t>(i + p)] - knots[static_cast<std::size_t>(i)];
            const double alpha = (std::abs(denom) > 1e-30)
                                     ? (u_new - knots[static_cast<std::size_t>(i)]) / denom
                                     : 0.0;
            const auto q0 = hw(i - 1);
            const auto q1 = hw(i);
            const double w = (1.0 - alpha) * q0[3] + alpha * q1[3];
            out.weights[static_cast<std::size_t>(i)] = w;
            out.control_points[static_cast<std::size_t>(i)] = {
                ((1.0 - alpha) * q0[0] + alpha * q1[0]) / w,
                ((1.0 - alpha) * q0[1] + alpha * q1[1]) / w,
                ((1.0 - alpha) * q0[2] + alpha * q1[2]) / w,
            };
        }
        for (int i = k + 1; i <= n; ++i) {
            const auto q = hw(i - 1);
            out.weights[static_cast<std::size_t>(i)] = q[3];
            out.control_points[static_cast<std::size_t>(i)] = {q[0] / q[3], q[1] / q[3],
                                                               q[2] / q[3]};
        }
        return out;
    }
};

/// Exact quadratic rational NURBS full circle of radius `r` in the XY plane (9 control points).
inline NurbsCurve make_nurbs_circle(double r = 1.0, double z = 0.0) {
    const double w = std::sqrt(0.5);
    NurbsCurve c;
    c.degree = 2;
    c.control_points = {{r, 0, z},   {r, r, z},  {0, r, z},  {-r, r, z}, {-r, 0, z},
                        {-r, -r, z}, {0, -r, z}, {r, -r, z}, {r, 0, z}};
    c.weights = {1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0};
    c.knots = {0, 0, 0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1, 1, 1};
    return c;
}

// ============================================================================
// 2. Tensor-Product NURBS Surface & Tessellation
// ============================================================================

struct NurbsSurface {
    int degree_u = 2;
    int degree_v = 2;
    std::size_t nu_ctrl = 0;
    std::size_t nv_ctrl = 0;
    std::vector<geom::Vec3d> control_points;  // row-major [iu * nv_ctrl + iv]
    std::vector<double> weights;              // empty => all 1.0
    std::vector<double> knots_u;
    std::vector<double> knots_v;

    [[nodiscard]] bool valid() const noexcept {
        return degree_u >= 1 && degree_v >= 1 && nu_ctrl > 0 && nv_ctrl > 0 &&
               control_points.size() == nu_ctrl * nv_ctrl &&
               knots_u.size() == nu_ctrl + static_cast<std::size_t>(degree_u) + 1u &&
               knots_v.size() == nv_ctrl + static_cast<std::size_t>(degree_v) + 1u &&
               (weights.empty() || weights.size() == control_points.size());
    }

    [[nodiscard]] geom::Vec3d eval(double u, double v) const {
        if (!valid()) return {0, 0, 0};
        const int su =
            nurbs_detail::find_knot_span(static_cast<int>(nu_ctrl), degree_u, u, knots_u);
        const int sv =
            nurbs_detail::find_knot_span(static_cast<int>(nv_ctrl), degree_v, v, knots_v);
        std::vector<double> Nu, Nv;
        nurbs_detail::basis_funs_and_derivs(su, u, degree_u, knots_u, Nu);
        nurbs_detail::basis_funs_and_derivs(sv, v, degree_v, knots_v, Nv);

        geom::Vec3d num{0, 0, 0};
        double denom = 0.0;
        for (int i = 0; i <= degree_u; ++i) {
            const auto iu = static_cast<std::size_t>(su - degree_u + i);
            for (int j = 0; j <= degree_v; ++j) {
                const auto iv = static_cast<std::size_t>(sv - degree_v + j);
                const std::size_t idx = iu * nv_ctrl + iv;
                const double w = weights.empty() ? 1.0 : weights[idx];
                const double bw =
                    Nu[static_cast<std::size_t>(i)] * Nv[static_cast<std::size_t>(j)] * w;
                num = ddg::v_add(num, ddg::v_scale(control_points[idx], bw));
                denom += bw;
            }
        }
        return (std::abs(denom) > 1e-30) ? ddg::v_scale(num, 1.0 / denom) : geom::Vec3d{0, 0, 0};
    }

    [[nodiscard]] ddg::SurfaceMesh tessellate(int samples_u = 16, int samples_v = 16) const {
        ddg::SurfaceMesh m;
        if (!valid() || samples_u < 2 || samples_v < 2) return m;
        const double u0 = knots_u[static_cast<std::size_t>(degree_u)];
        const double u1 = knots_u[nu_ctrl];
        const double v0 = knots_v[static_cast<std::size_t>(degree_v)];
        const double v1 = knots_v[nv_ctrl];

        m.vertices.reserve(static_cast<std::size_t>(samples_u * samples_v));
        for (int i = 0; i < samples_u; ++i) {
            const double u =
                u0 + (u1 - u0) * static_cast<double>(i) / static_cast<double>(samples_u - 1);
            for (int j = 0; j < samples_v; ++j) {
                const double v =
                    v0 + (v1 - v0) * static_cast<double>(j) / static_cast<double>(samples_v - 1);
                m.vertices.push_back(eval(u, v));
            }
        }
        for (int i = 0; i + 1 < samples_u; ++i) {
            for (int j = 0; j + 1 < samples_v; ++j) {
                const auto a = static_cast<std::uint32_t>(i * samples_v + j);
                const auto b = static_cast<std::uint32_t>((i + 1) * samples_v + j);
                const auto c = static_cast<std::uint32_t>((i + 1) * samples_v + (j + 1));
                const auto d = static_cast<std::uint32_t>(i * samples_v + (j + 1));
                m.triangles.push_back({a, b, c});
                m.triangles.push_back({a, c, d});
            }
        }
        return m;
    }
};

// ============================================================================
// 3. Loop Triangle Subdivision Surface (C2 smooth, C1 at extraordinary vertices)
// ============================================================================

inline ddg::SurfaceMesh subdivide_loop(const ddg::SurfaceMesh& input, int levels = 1) {
    ddg::SurfaceMesh cur = input;
    for (int lv = 0; lv < std::max(0, levels); ++lv) {
        if (cur.empty()) break;
        const std::size_t nv = cur.vertices.size();
        const std::size_t nf = cur.triangles.size();

        // Build undirected edge table storing up to 2 opposite vertices
        struct EdgeRec {
            std::uint64_t key;
            std::uint32_t u;
            std::uint32_t v;
            std::uint32_t opp0;
            std::uint32_t opp1;
            std::uint32_t mid_vid;
            int count;
        };
        std::vector<std::pair<std::uint64_t, std::array<std::uint32_t, 3>>> raw_edges;
        raw_edges.reserve(nf * 3);
        for (const auto& t : cur.triangles) {
            for (int e = 0; e < 3; ++e) {
                const std::uint32_t a = t[static_cast<std::size_t>(e)];
                const std::uint32_t b = t[static_cast<std::size_t>((e + 1) % 3)];
                const std::uint32_t opp = t[static_cast<std::size_t>((e + 2) % 3)];
                const std::uint32_t lo = std::min(a, b);
                const std::uint32_t hi = std::max(a, b);
                const std::uint64_t key = (static_cast<std::uint64_t>(lo) << 32u) | hi;
                raw_edges.push_back({key, {lo, hi, opp}});
            }
        }
        std::sort(raw_edges.begin(), raw_edges.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });

        std::vector<EdgeRec> edges;
        edges.reserve(raw_edges.size() / 2 + 16);
        std::vector<std::vector<std::uint32_t>> all_nbrs(nv);
        std::vector<std::vector<std::uint32_t>> bnd_nbrs(nv);

        for (std::size_t i = 0; i < raw_edges.size();) {
            std::size_t j = i + 1;
            while (j < raw_edges.size() && raw_edges[j].first == raw_edges[i].first) ++j;
            const auto& r0 = raw_edges[i].second;
            EdgeRec er{raw_edges[i].first,     r0[0], r0[1], r0[2], UINT32_MAX, 0,
                       static_cast<int>(j - i)};
            if (j - i >= 2) er.opp1 = raw_edges[i + 1].second[2];
            all_nbrs[er.u].push_back(er.v);
            all_nbrs[er.v].push_back(er.u);
            if (er.count == 1) {
                bnd_nbrs[er.u].push_back(er.v);
                bnd_nbrs[er.v].push_back(er.u);
            }
            edges.push_back(er);
            i = j;
        }

        // 1. Update even (original) vertices with Loop / Warren weights
        ddg::SurfaceMesh next;
        next.vertices.resize(nv + edges.size());
        for (std::size_t i = 0; i < nv; ++i) {
            if (bnd_nbrs[i].size() == 2) {
                // Boundary crease rule: 3/4 v + 1/8 (n0 + n1)
                next.vertices[i] = ddg::v_add(ddg::v_scale(cur.vertices[i], 0.75),
                                              ddg::v_scale(ddg::v_add(cur.vertices[bnd_nbrs[i][0]],
                                                                      cur.vertices[bnd_nbrs[i][1]]),
                                                           0.125));
            } else {
                const std::size_t deg = all_nbrs[i].size();
                if (deg == 0) {
                    next.vertices[i] = cur.vertices[i];
                } else {
                    const double beta =
                        (deg == 3) ? (3.0 / 16.0) : (3.0 / (8.0 * static_cast<double>(deg)));
                    geom::Vec3d sum{0, 0, 0};
                    for (auto nb : all_nbrs[i]) sum = ddg::v_add(sum, cur.vertices[nb]);
                    next.vertices[i] = ddg::v_add(
                        ddg::v_scale(cur.vertices[i], 1.0 - static_cast<double>(deg) * beta),
                        ddg::v_scale(sum, beta));
                }
            }
        }

        // 2. Compute odd (edge midpoint) vertices
        for (std::size_t ei = 0; ei < edges.size(); ++ei) {
            edges[ei].mid_vid = static_cast<std::uint32_t>(nv + ei);
            const geom::Vec3d& pu = cur.vertices[edges[ei].u];
            const geom::Vec3d& pv = cur.vertices[edges[ei].v];
            if (edges[ei].count == 2) {
                const geom::Vec3d& o0 = cur.vertices[edges[ei].opp0];
                const geom::Vec3d& o1 = cur.vertices[edges[ei].opp1];
                next.vertices[nv + ei] = ddg::v_add(ddg::v_scale(ddg::v_add(pu, pv), 0.375),
                                                    ddg::v_scale(ddg::v_add(o0, o1), 0.125));
            } else {
                next.vertices[nv + ei] = ddg::v_scale(ddg::v_add(pu, pv), 0.5);
            }
        }

        auto find_mid = [&](std::uint32_t a, std::uint32_t b) -> std::uint32_t {
            const std::uint64_t key =
                (static_cast<std::uint64_t>(std::min(a, b)) << 32u) | std::max(a, b);
            auto it = std::lower_bound(edges.begin(), edges.end(), key,
                                       [](const EdgeRec& e, std::uint64_t k) { return e.key < k; });
            return it->mid_vid;
        };

        // 3. Emit 4 subdivided triangles per face
        next.triangles.reserve(nf * 4);
        for (const auto& t : cur.triangles) {
            const auto m01 = find_mid(t[0], t[1]);
            const auto m12 = find_mid(t[1], t[2]);
            const auto m20 = find_mid(t[2], t[0]);
            next.triangles.push_back({t[0], m01, m20});
            next.triangles.push_back({t[1], m12, m01});
            next.triangles.push_back({t[2], m20, m12});
            next.triangles.push_back({m01, m12, m20});
        }
        cur = std::move(next);
    }
    return cur;
}

// ============================================================================
// 4. Catmull-Clark Quad/Polygon Subdivision Surface
// ============================================================================

struct PolyMesh {
    std::vector<geom::Vec3d> vertices;
    std::vector<std::vector<std::uint32_t>> faces;

    [[nodiscard]] ddg::SurfaceMesh to_surface_mesh() const {
        ddg::SurfaceMesh m;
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

inline PolyMesh subdivide_catmull_clark(const PolyMesh& input, int levels = 1) {
    PolyMesh cur = input;
    for (int lv = 0; lv < std::max(0, levels); ++lv) {
        if (cur.vertices.empty() || cur.faces.empty()) break;
        const std::size_t nv = cur.vertices.size();
        const std::size_t nf = cur.faces.size();

        // 1. Face points
        std::vector<geom::Vec3d> fpts(nf, {0, 0, 0});
        for (std::size_t fi = 0; fi < nf; ++fi) {
            for (auto vid : cur.faces[fi]) fpts[fi] = ddg::v_add(fpts[fi], cur.vertices[vid]);
            if (!cur.faces[fi].empty()) {
                fpts[fi] = ddg::v_scale(fpts[fi], 1.0 / static_cast<double>(cur.faces[fi].size()));
            }
        }

        // 2. Undirected edge table (incident faces)
        struct CcEdge {
            std::uint64_t key;
            std::uint32_t u;
            std::uint32_t v;
            std::uint32_t f0;
            std::uint32_t f1;
            int count;
            geom::Vec3d edge_pt;
            std::uint32_t eid;
        };
        std::vector<std::pair<std::uint64_t, std::array<std::uint32_t, 3>>> raw;
        for (std::size_t fi = 0; fi < nf; ++fi) {
            const auto& f = cur.faces[fi];
            for (std::size_t k = 0; k < f.size(); ++k) {
                const auto a = f[k];
                const auto b = f[(k + 1) % f.size()];
                const auto lo = std::min(a, b);
                const auto hi = std::max(a, b);
                raw.push_back({(static_cast<std::uint64_t>(lo) << 32u) | hi,
                               {lo, hi, static_cast<std::uint32_t>(fi)}});
            }
        }
        std::sort(raw.begin(), raw.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });

        std::vector<CcEdge> edges;
        std::vector<geom::Vec3d> sum_f(nv, {0, 0, 0});
        std::vector<int> cnt_f(nv, 0);
        for (std::size_t fi = 0; fi < nf; ++fi) {
            for (auto vid : cur.faces[fi]) {
                sum_f[vid] = ddg::v_add(sum_f[vid], fpts[fi]);
                ++cnt_f[vid];
            }
        }

        std::vector<geom::Vec3d> sum_e(nv, {0, 0, 0});
        std::vector<int> cnt_e(nv, 0);
        std::vector<geom::Vec3d> sum_bnd(nv, {0, 0, 0});
        std::vector<int> cnt_bnd(nv, 0);

        for (std::size_t i = 0; i < raw.size();) {
            std::size_t j = i + 1;
            while (j < raw.size() && raw[j].first == raw[i].first) ++j;
            const auto& r0 = raw[i].second;
            CcEdge ce{raw[i].first, r0[0], r0[1], r0[2], UINT32_MAX, static_cast<int>(j - i),
                      {0, 0, 0},    0};
            if (j - i >= 2) ce.f1 = raw[i + 1].second[2];
            const geom::Vec3d mid =
                ddg::v_scale(ddg::v_add(cur.vertices[ce.u], cur.vertices[ce.v]), 0.5);
            if (ce.count == 2) {
                ce.edge_pt =
                    ddg::v_scale(ddg::v_add(ddg::v_add(cur.vertices[ce.u], cur.vertices[ce.v]),
                                            ddg::v_add(fpts[ce.f0], fpts[ce.f1])),
                                 0.25);
            } else {
                ce.edge_pt = mid;
                sum_bnd[ce.u] = ddg::v_add(sum_bnd[ce.u], mid);
                sum_bnd[ce.v] = ddg::v_add(sum_bnd[ce.v], mid);
                ++cnt_bnd[ce.u];
                ++cnt_bnd[ce.v];
            }
            sum_e[ce.u] = ddg::v_add(sum_e[ce.u], mid);
            sum_e[ce.v] = ddg::v_add(sum_e[ce.v], mid);
            ++cnt_e[ce.u];
            ++cnt_e[ce.v];
            edges.push_back(ce);
            i = j;
        }

        // 3. Build subdivided vertices: [0..nv-1] updated original, [nv..nv+nf-1] face pts,
        //    [nv+nf..nv+nf+ne-1] edge pts
        PolyMesh next;
        next.vertices.resize(nv + nf + edges.size());
        for (std::size_t i = 0; i < nv; ++i) {
            if (cnt_bnd[i] == 2) {
                next.vertices[i] =
                    ddg::v_add(ddg::v_scale(cur.vertices[i], 0.5), ddg::v_scale(sum_bnd[i], 0.25));
            } else if (cnt_f[i] > 0 && cnt_e[i] > 0) {
                const double n_val = static_cast<double>(cnt_e[i]);
                const geom::Vec3d F = ddg::v_scale(sum_f[i], 1.0 / static_cast<double>(cnt_f[i]));
                const geom::Vec3d R = ddg::v_scale(sum_e[i], 1.0 / n_val);
                next.vertices[i] =
                    ddg::v_scale(ddg::v_add(ddg::v_add(F, ddg::v_scale(R, 2.0)),
                                            ddg::v_scale(cur.vertices[i], n_val - 3.0)),
                                 1.0 / n_val);
            } else {
                next.vertices[i] = cur.vertices[i];
            }
        }
        for (std::size_t fi = 0; fi < nf; ++fi) next.vertices[nv + fi] = fpts[fi];
        for (std::size_t ei = 0; ei < edges.size(); ++ei) {
            edges[ei].eid = static_cast<std::uint32_t>(nv + nf + ei);
            next.vertices[nv + nf + ei] = edges[ei].edge_pt;
        }

        auto find_eid = [&](std::uint32_t a, std::uint32_t b) -> std::uint32_t {
            const std::uint64_t key =
                (static_cast<std::uint64_t>(std::min(a, b)) << 32u) | std::max(a, b);
            auto it = std::lower_bound(edges.begin(), edges.end(), key,
                                       [](const CcEdge& e, std::uint64_t k) { return e.key < k; });
            return it->eid;
        };

        // 4. Emit one quad per corner of every original face
        for (std::size_t fi = 0; fi < nf; ++fi) {
            const auto& f = cur.faces[fi];
            const std::size_t m = f.size();
            const auto fvid = static_cast<std::uint32_t>(nv + fi);
            for (std::size_t k = 0; k < m; ++k) {
                const auto v_prev = f[(k + m - 1) % m];
                const auto v_cur = f[k];
                const auto v_next = f[(k + 1) % m];
                const auto e_prev = find_eid(v_prev, v_cur);
                const auto e_next = find_eid(v_cur, v_next);
                next.faces.push_back({v_cur, e_next, fvid, e_prev});
            }
        }
        cur = std::move(next);
    }
    return cur;
}

}  // namespace krisite::cad

#endif  // KRISITE_CAD_NURBS_SUBDIV_HPP
