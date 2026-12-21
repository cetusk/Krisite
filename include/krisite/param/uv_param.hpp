// Krisite — Phase 15A: Surface UV Parameterization (Tutte Disk, LSCM, ARAP-UV) & Distortion Metrics
//
// Zero-dependency MIT C++20 header-only (-fno-exceptions -fno-rtti safe).
// Built directly on Krisite's zero-dep SimplicialLDLT sparse solver & cotangent Laplacian.
#ifndef KRISITE_PARAM_UV_PARAM_HPP
#define KRISITE_PARAM_UV_PARAM_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/linalg/sparse.hpp"

namespace krisite::param {

struct Uv2 {
    double u = 0.0;
    double v = 0.0;
};

struct UvDistortionReport {
    std::size_t flipped_triangles = 0;
    double mean_conformal_error = 0.0;  // mean of 0.5 * (s1/s2 + s2/s1) >= 1.0 (1.0 = conformal)
    double mean_area_ratio = 0.0;
    double total_uv_area = 0.0;
    double total_3d_area = 0.0;
};

struct UvParamResult {
    std::vector<Uv2> uvs;
    UvDistortionReport distortion;
    bool ok = false;
};

namespace detail {

constexpr double kTwoPi = 6.283185307179586476925286766559;

/// Build orthonormal 2D local frame (x0, x1, x2) for a 3D triangle (p0, p1, p2).
inline bool local_tri_frame_2d(const geom::Vec3d& p0, const geom::Vec3d& p1, const geom::Vec3d& p2,
                               double out_x[3], double out_y[3], double& out_area) noexcept {
    const geom::Vec3d e1 = ddg::v_sub(p1, p0);
    const geom::Vec3d e2 = ddg::v_sub(p2, p0);
    const double l1 = ddg::v_norm(e1);
    if (l1 <= 1e-18) return false;
    const geom::Vec3d u_ax = ddg::v_scale(e1, 1.0 / l1);
    const geom::Vec3d n = ddg::v_cross(u_ax, e2);
    const double h = ddg::v_norm(n);
    if (h <= 1e-18) return false;
    const double x2 = ddg::v_dot(e2, u_ax);
    out_x[0] = 0.0;
    out_y[0] = 0.0;
    out_x[1] = l1;
    out_y[1] = 0.0;
    out_x[2] = x2;
    out_y[2] = h;
    out_area = 0.5 * l1 * h;
    return true;
}

/// 2x2 SVD singular values s1 >= s2 (signed s2 < 0 if det < 0) and optimal SO(2) rotation R.
inline void svd_and_so2_2x2(double a, double b, double c, double d, double& s1, double& s2,
                            double& r00, double& r01, double& r10, double& r11) noexcept {
    // Closest SO(2) rotation to [[a, b], [c, d]] has angle atan2(c - b, a + d)
    const double cos_num = a + d;
    const double sin_num = c - b;
    const double len = std::hypot(cos_num, sin_num);
    if (len > 1e-24) {
        const double ca = cos_num / len;
        const double sa = sin_num / len;
        r00 = ca;
        r01 = -sa;
        r10 = sa;
        r11 = ca;
    } else {
        r00 = 1.0;
        r01 = 0.0;
        r10 = 0.0;
        r11 = 1.0;
    }

    const double det = a * d - b * c;
    const double frob2 = a * a + b * b + c * c + d * d;
    const double disc = std::sqrt(std::max(0.0, frob2 * frob2 - 4.0 * det * det));
    s1 = std::sqrt(std::max(0.0, 0.5 * (frob2 + disc)));
    const double s2_abs = std::sqrt(std::max(0.0, 0.5 * (frob2 - disc)));
    s2 = (det >= 0.0) ? s2_abs : -s2_abs;
}

inline std::vector<std::uint32_t> longest_boundary_loop(const ddg::SurfaceMesh& m) {
    const auto topo = ddg::build_topology(m);
    if (topo.boundary_loops.empty()) return {};
    std::size_t best = 0;
    for (std::size_t i = 1; i < topo.boundary_loops.size(); ++i) {
        if (topo.boundary_loops[i].size() > topo.boundary_loops[best].size()) best = i;
    }
    return topo.boundary_loops[best];
}

}  // namespace detail

/// Evaluate UV distortion (flipped count, quasi-conformal ratio, area preservation).
inline UvDistortionReport evaluate_uv_distortion(const ddg::SurfaceMesh& m,
                                                 const std::vector<Uv2>& uvs) noexcept {
    UvDistortionReport rep;
    if (m.empty() || uvs.size() != m.vertices.size()) return rep;

    double w_conf = 0.0;
    for (const auto& t : m.triangles) {
        double lx[3], ly[3], area3 = 0.0;
        if (!detail::local_tri_frame_2d(m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]], lx,
                                        ly, area3)) {
            continue;
        }
        const Uv2& q0 = uvs[t[0]];
        const Uv2& q1 = uvs[t[1]];
        const Uv2& q2 = uvs[t[2]];
        const double du1 = q1.u - q0.u, dv1 = q1.v - q0.v;
        const double du2 = q2.u - q0.u, dv2 = q2.v - q0.v;
        const double area2 = 0.5 * (du1 * dv2 - dv1 * du2);
        rep.total_3d_area += area3;
        rep.total_uv_area += area2;
        if (area2 <= 0.0) {
            ++rep.flipped_triangles;
        }
        // Jacobian J mapping local 2D frame -> UV: J * [lx1, lx2; 0, ly2] = [du1, du2; dv1, dv2]
        const double inv_l1 = 1.0 / lx[1];
        const double inv_h = 1.0 / ly[2];
        const double j00 = du1 * inv_l1;
        const double j10 = dv1 * inv_l1;
        const double j01 = (du2 - j00 * lx[2]) * inv_h;
        const double j11 = (dv2 - j10 * lx[2]) * inv_h;
        double s1 = 0, s2 = 0, r00 = 0, r01 = 0, r10 = 0, r11 = 0;
        detail::svd_and_so2_2x2(j00, j01, j10, j11, s1, s2, r00, r01, r10, r11);
        const double s2p = std::max(1e-12, std::abs(s2));
        const double s1p = std::max(1e-12, s1);
        w_conf += area3 * 0.5 * (s1p / s2p + s2p / s1p);
    }
    if (rep.total_3d_area > 1e-24) {
        rep.mean_conformal_error = w_conf / rep.total_3d_area;
        rep.mean_area_ratio = rep.total_uv_area / rep.total_3d_area;
    }
    return rep;
}

// ============================================================================
// 1. Tutte Harmonic Disk Parameterization (Guaranteed Bijective for Disk Topology)
// ============================================================================

inline UvParamResult parameterize_tutte_disk(const ddg::SurfaceMesh& m,
                                             bool use_cotangent_weights = false) {
    UvParamResult res;
    const std::size_t nv = m.vertices.size();
    if (m.empty()) return res;

    const auto loop = detail::longest_boundary_loop(m);
    if (loop.size() < 3) return res;

    // Arc-length parameterization of boundary loop onto unit circle
    std::vector<double> arc(loop.size() + 1, 0.0);
    for (std::size_t i = 0; i < loop.size(); ++i) {
        const auto u = loop[i];
        const auto v = loop[(i + 1) % loop.size()];
        arc[i + 1] = arc[i] + ddg::v_norm(ddg::v_sub(m.vertices[v], m.vertices[u]));
    }
    const double perim = std::max(1e-18, arc.back());

    std::vector<std::uint8_t> is_bnd(nv, 0);
    res.uvs.assign(nv, {0.0, 0.0});
    for (std::size_t i = 0; i < loop.size(); ++i) {
        const double theta = detail::kTwoPi * arc[i] / perim;
        is_bnd[loop[i]] = 1;
        res.uvs[loop[i]] = {std::cos(theta), std::sin(theta)};
    }

    // Build SPD Laplacian matrix L (uniform weights guarantee strict Tutte bijectivity;
    // clamped cotangent weights give harmonic disk map)
    linalg::CsrMatrix L;
    if (use_cotangent_weights) {
        ddg::CotangentOptions copts;
        copts.clamp_negative_weights = true;
        L = ddg::build_cotangent_laplacian(m, copts);
    } else {
        std::vector<linalg::Triplet> trips;
        const auto topo = ddg::build_topology(m);
        for (std::size_t i = 0; i < nv; ++i) {
            const auto& nbrs = topo.vertex_neighbors[i];
            trips.push_back({static_cast<std::int32_t>(i), static_cast<std::int32_t>(i),
                             static_cast<double>(nbrs.size())});
            for (auto j : nbrs) {
                trips.push_back({static_cast<std::int32_t>(i), static_cast<std::int32_t>(j), -1.0});
            }
        }
        L = linalg::CsrMatrix::from_triplets(static_cast<std::int32_t>(nv),
                                             static_cast<std::int32_t>(nv), trips);
    }

    // Extract interior free-vertex reduced system A_ii x_i = -A_ib x_b
    std::vector<std::int32_t> free_id(nv, -1);
    std::int32_t nfree = 0;
    for (std::size_t i = 0; i < nv; ++i) {
        if (!is_bnd[i]) free_id[i] = nfree++;
    }
    if (nfree > 0) {
        std::vector<linalg::Triplet> atrips;
        std::vector<double> rhs_u(static_cast<std::size_t>(nfree), 0.0);
        std::vector<double> rhs_v(static_cast<std::size_t>(nfree), 0.0);
        for (std::size_t i = 0; i < nv; ++i) {
            if (is_bnd[i]) continue;
            const std::int32_t ri = free_id[i];
            for (std::int32_t p = L.row_ptr[i]; p < L.row_ptr[i + 1]; ++p) {
                const auto j = static_cast<std::size_t>(L.col_idx[static_cast<std::size_t>(p)]);
                const double val = L.values[static_cast<std::size_t>(p)];
                if (is_bnd[j]) {
                    rhs_u[static_cast<std::size_t>(ri)] -= val * res.uvs[j].u;
                    rhs_v[static_cast<std::size_t>(ri)] -= val * res.uvs[j].v;
                } else {
                    atrips.push_back({ri, free_id[j], val});
                }
            }
        }
        const auto A = linalg::CsrMatrix::from_triplets(nfree, nfree, atrips);
        linalg::SimplicialLDLT solver;
        solver.analyze(A);
        solver.factorize(A);
        if (!solver.is_factored()) return res;
        const auto sol_u = solver.solve(rhs_u);
        const auto sol_v = solver.solve(rhs_v);
        for (std::size_t i = 0; i < nv; ++i) {
            if (!is_bnd[i]) {
                res.uvs[i] = {sol_u[static_cast<std::size_t>(free_id[i])],
                              sol_v[static_cast<std::size_t>(free_id[i])]};
            }
        }
    }

    res.distortion = evaluate_uv_distortion(m, res.uvs);
    // Flip V if overall orientation is negative (CW boundary loop)
    if (res.distortion.total_uv_area < 0.0) {
        for (auto& uv : res.uvs) uv.v = -uv.v;
        res.distortion = evaluate_uv_distortion(m, res.uvs);
    }
    res.ok = true;
    return res;
}

// ============================================================================
// 2. LSCM (Least Squares Conformal Maps — Free-Boundary Conformal Parameterization)
// ============================================================================

inline UvParamResult parameterize_lscm(const ddg::SurfaceMesh& m) {
    UvParamResult res;
    const std::size_t nv = m.vertices.size();
    if (m.empty()) return res;

    const auto loop = detail::longest_boundary_loop(m);
    if (loop.size() < 3) return res;

    // Pick two farthest boundary vertices as pin anchors (fixes translation, rotation & scale)
    std::uint32_t pin0 = loop[0];
    std::uint32_t pin1 = loop[loop.size() / 2];
    double best_d2 = -1.0;
    for (std::size_t i = 0; i < loop.size(); ++i) {
        for (std::size_t j = i + 1; j < loop.size(); ++j) {
            const double d2 = ddg::v_norm2(ddg::v_sub(m.vertices[loop[i]], m.vertices[loop[j]]));
            if (d2 > best_d2) {
                best_d2 = d2;
                pin0 = loop[i];
                pin1 = loop[j];
            }
        }
    }
    const double pin_dist = std::sqrt(std::max(1e-18, best_d2));

    // Variable indexing: each free vertex gets 2 DOFs (u, v)
    std::vector<std::int32_t> vid_to_free(nv, -1);
    std::int32_t nfree_v = 0;
    for (std::size_t i = 0; i < nv; ++i) {
        if (i != pin0 && i != pin1) vid_to_free[i] = nfree_v++;
    }
    const std::int32_t ndof = 2 * nfree_v;
    res.uvs.assign(nv, {0.0, 0.0});
    res.uvs[pin0] = {0.0, 0.0};
    res.uvs[pin1] = {pin_dist, 0.0};

    if (ndof == 0) {
        res.distortion = evaluate_uv_distortion(m, res.uvs);
        res.ok = true;
        return res;
    }

    // LSCM energy per triangle T:
    //   Re(grad(u + i v)) = 0 => (M_r u - M_i v)^2 + (M_i u + M_r v)^2 = 0
    // Specifically:
    //   r1 = sum_k (dx_k * u_k - dy_k * v_k)  where dx_k = x_{k+2} - x_{k+1}, dy_k = y_{k+2} -
    //   y_{k+1} r2 = sum_k (dy_k * u_k + dx_k * v_k) E_T = (r1^2 + r2^2) / (4 * area_T)
    std::vector<linalg::Triplet> trips;
    trips.reserve(m.triangles.size() * 36);
    std::vector<double> rhs(static_cast<std::size_t>(ndof), 0.0);

    for (const auto& t : m.triangles) {
        double lx[3], ly[3], area3 = 0.0;
        if (!detail::local_tri_frame_2d(m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]], lx,
                                        ly, area3)) {
            continue;
        }
        const double inv_sqrt_a = 1.0 / std::sqrt(4.0 * area3);
        // Gradient of barycentric basis functions (times 2*area):
        // grad(phi_k) = (1/(2A)) * [y_{k+1} - y_{k+2}, x_{k+2} - x_{k+1}]
        // Cauchy-Riemann: du/dx - dv/dy = 0, du/dy + dv/dx = 0
        double gx[3], gy[3];
        for (int k = 0; k < 3; ++k) {
            gx[k] = (ly[(k + 1) % 3] - ly[(k + 2) % 3]) * inv_sqrt_a;
            gy[k] = (lx[(k + 2) % 3] - lx[(k + 1) % 3]) * inv_sqrt_a;
        }

        // Two linear residuals:
        //   row0: sum_k (gx[k]*u_k - gy[k]*v_k)
        //   row1: sum_k (gy[k]*u_k + gx[k]*v_k)
        std::array<std::pair<std::int32_t, double>, 6> r0_free, r1_free;
        int c0 = 0, c1 = 0;
        double b0 = 0.0, b1 = 0.0;

        for (int k = 0; k < 3; ++k) {
            const std::uint32_t vid = t[static_cast<std::size_t>(k)];
            const std::int32_t fv = vid_to_free[vid];
            if (fv < 0) {
                b0 -= gx[k] * res.uvs[vid].u - gy[k] * res.uvs[vid].v;
                b1 -= gy[k] * res.uvs[vid].u + gx[k] * res.uvs[vid].v;
            } else {
                const std::int32_t ui = 2 * fv;
                const std::int32_t vi = 2 * fv + 1;
                r0_free[static_cast<std::size_t>(c0++)] = {ui, gx[k]};
                r0_free[static_cast<std::size_t>(c0++)] = {vi, -gy[k]};
                r1_free[static_cast<std::size_t>(c1++)] = {ui, gy[k]};
                r1_free[static_cast<std::size_t>(c1++)] = {vi, gx[k]};
            }
        }
        for (int a = 0; a < c0; ++a) {
            rhs[static_cast<std::size_t>(r0_free[static_cast<std::size_t>(a)].first)] +=
                r0_free[static_cast<std::size_t>(a)].second * b0;
            for (int b = 0; b < c0; ++b) {
                trips.push_back({r0_free[static_cast<std::size_t>(a)].first,
                                 r0_free[static_cast<std::size_t>(b)].first,
                                 r0_free[static_cast<std::size_t>(a)].second *
                                     r0_free[static_cast<std::size_t>(b)].second});
            }
        }
        for (int a = 0; a < c1; ++a) {
            rhs[static_cast<std::size_t>(r1_free[static_cast<std::size_t>(a)].first)] +=
                r1_free[static_cast<std::size_t>(a)].second * b1;
            for (int b = 0; b < c1; ++b) {
                trips.push_back({r1_free[static_cast<std::size_t>(a)].first,
                                 r1_free[static_cast<std::size_t>(b)].first,
                                 r1_free[static_cast<std::size_t>(a)].second *
                                     r1_free[static_cast<std::size_t>(b)].second});
            }
        }
    }
    // Tiny diagonal Tikhonov guard for numerical SPD stability
    for (std::int32_t i = 0; i < ndof; ++i) trips.push_back({i, i, 1e-12});

    const auto A = linalg::CsrMatrix::from_triplets(ndof, ndof, trips);
    linalg::SimplicialLDLT solver;
    solver.analyze(A);
    solver.factorize(A);
    if (!solver.is_factored()) return res;
    const auto sol = solver.solve(rhs);

    for (std::size_t i = 0; i < nv; ++i) {
        const std::int32_t fv = vid_to_free[i];
        if (fv >= 0) {
            res.uvs[i] = {sol[static_cast<std::size_t>(2 * fv)],
                          sol[static_cast<std::size_t>(2 * fv + 1)]};
        }
    }

    res.distortion = evaluate_uv_distortion(m, res.uvs);
    res.ok = true;
    return res;
}

// ============================================================================
// 3. ARAP-UV Parameterization (Local-Global Isometric Distortion Minimization)
// ============================================================================

inline UvParamResult parameterize_arap_uv(const ddg::SurfaceMesh& m, int iterations = 10) {
    // Initialize with LSCM (or Tutte if LSCM produced flips)
    UvParamResult res = parameterize_lscm(m);
    if (!res.ok || res.distortion.flipped_triangles > 0) {
        res = parameterize_tutte_disk(m, false);
        if (!res.ok) return res;
    }

    const std::size_t nv = m.vertices.size();
    const std::size_t nf = m.triangles.size();

    // Precompute local 2D frames and cotangent weights per triangle
    struct TriLocal {
        double lx[3];
        double ly[3];
        double cot[3];  // cot[k] opposite vertex k (for edge (k+1, k+2))
        double area;
        bool valid;
    };
    std::vector<TriLocal> tloc(nf);
    std::vector<linalg::Triplet> ltrips;
    ltrips.reserve(nf * 12);

    // Pin vertex 0 at origin to remove global 2D translation nullspace
    const std::size_t pin_v = 0;
    for (std::size_t fi = 0; fi < nf; ++fi) {
        const auto& t = m.triangles[fi];
        TriLocal& tl = tloc[fi];
        tl.valid = detail::local_tri_frame_2d(m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]],
                                              tl.lx, tl.ly, tl.area);
        if (!tl.valid) continue;
        for (int k = 0; k < 3; ++k) {
            const int i1 = (k + 1) % 3;
            const int i2 = (k + 2) % 3;
            const double ux = tl.lx[i1] - tl.lx[k], uy = tl.ly[i1] - tl.ly[k];
            const double vx = tl.lx[i2] - tl.lx[k], vy = tl.ly[i2] - tl.ly[k];
            const double cross = std::abs(ux * vy - uy * vx);
            const double dot = ux * vx + uy * vy;
            tl.cot[k] = (cross > 1e-18) ? std::max(1e-6, dot / cross) : 1e-6;
            const auto a = t[static_cast<std::size_t>(i1)];
            const auto b = t[static_cast<std::size_t>(i2)];
            const double w = tl.cot[k];
            if (a != pin_v) {
                ltrips.push_back({static_cast<std::int32_t>(a), static_cast<std::int32_t>(a), w});
                if (b != pin_v) {
                    ltrips.push_back(
                        {static_cast<std::int32_t>(a), static_cast<std::int32_t>(b), -w});
                }
            }
            if (b != pin_v) {
                ltrips.push_back({static_cast<std::int32_t>(b), static_cast<std::int32_t>(b), w});
                if (a != pin_v) {
                    ltrips.push_back(
                        {static_cast<std::int32_t>(b), static_cast<std::int32_t>(a), -w});
                }
            }
        }
    }
    ltrips.push_back({static_cast<std::int32_t>(pin_v), static_cast<std::int32_t>(pin_v), 1.0});
    for (std::size_t i = 0; i < nv; ++i) {
        ltrips.push_back({static_cast<std::int32_t>(i), static_cast<std::int32_t>(i), 1e-12});
    }

    const auto A = linalg::CsrMatrix::from_triplets(static_cast<std::int32_t>(nv),
                                                    static_cast<std::int32_t>(nv), ltrips);
    linalg::SimplicialLDLT solver;
    solver.analyze(A);
    solver.factorize(A);
    if (!solver.is_factored()) return res;

    std::vector<double> rhs_u(nv), rhs_v(nv);
    for (int iter = 0; iter < std::max(1, iterations); ++iter) {
        std::fill(rhs_u.begin(), rhs_u.end(), 0.0);
        std::fill(rhs_v.begin(), rhs_v.end(), 0.0);

        for (std::size_t fi = 0; fi < nf; ++fi) {
            const TriLocal& tl = tloc[fi];
            if (!tl.valid) continue;
            const auto& t = m.triangles[fi];
            // Local step: fit closest SO(2) rotation R_t to current UV triangle
            const Uv2& q0 = res.uvs[t[0]];
            const Uv2& q1 = res.uvs[t[1]];
            const Uv2& q2 = res.uvs[t[2]];
            const double du1 = q1.u - q0.u, dv1 = q1.v - q0.v;
            const double du2 = q2.u - q0.u, dv2 = q2.v - q0.v;
            const double inv_l1 = 1.0 / tl.lx[1];
            const double inv_h = 1.0 / tl.ly[2];
            const double j00 = du1 * inv_l1;
            const double j10 = dv1 * inv_l1;
            const double j01 = (du2 - j00 * tl.lx[2]) * inv_h;
            const double j11 = (dv2 - j10 * tl.lx[2]) * inv_h;
            double s1 = 0, s2 = 0, r00 = 0, r01 = 0, r10 = 0, r11 = 0;
            detail::svd_and_so2_2x2(j00, j01, j10, j11, s1, s2, r00, r01, r10, r11);

            // Global RHS contribution: sum over edges of cot * R_t * (x_a - x_b)
            for (int k = 0; k < 3; ++k) {
                const int i1 = (k + 1) % 3;
                const int i2 = (k + 2) % 3;
                const auto a = t[static_cast<std::size_t>(i1)];
                const auto b = t[static_cast<std::size_t>(i2)];
                const double dx = tl.lx[i1] - tl.lx[i2];
                const double dy = tl.ly[i1] - tl.ly[i2];
                const double rx = tl.cot[k] * (r00 * dx + r01 * dy);
                const double ry = tl.cot[k] * (r10 * dx + r11 * dy);
                if (a != pin_v) {
                    rhs_u[a] += rx;
                    rhs_v[a] += ry;
                }
                if (b != pin_v) {
                    rhs_u[b] -= rx;
                    rhs_v[b] -= ry;
                }
            }
        }
        rhs_u[pin_v] = res.uvs[pin_v].u;
        rhs_v[pin_v] = res.uvs[pin_v].v;

        const auto sol_u = solver.solve(rhs_u);
        const auto sol_v = solver.solve(rhs_v);
        for (std::size_t i = 0; i < nv; ++i) {
            res.uvs[i] = {sol_u[i], sol_v[i]};
        }
    }

    res.distortion = evaluate_uv_distortion(m, res.uvs);
    res.ok = true;
    return res;
}

// ============================================================================
// 4. SLIM / Symmetric Dirichlet Injective UV Parameterization (Phase 19 / v0.6.1)
// ============================================================================

struct SlimOptions {
    int iterations = 25;
    double energy_tol = 1e-7;
    double step_shrink = 0.5;
    int max_line_search = 24;
};

struct SlimResult {
    std::vector<Uv2> uvs;
    UvDistortionReport distortion;
    double initial_sd_energy = 0.0;
    double final_sd_energy = 0.0;
    int iterations_run = 0;
    bool ok = false;
};

namespace detail {

/// Exact signed 2x2 SVD: J = U * diag(s1, s2) * V^T with det(U) = det(V) = +1, s1 >= |s2|.
inline void svd_signed_2x2(double j00, double j01, double j10, double j11, double& u00, double& u01,
                           double& u10, double& u11, double& s1, double& s2, double& v00,
                           double& v01, double& v10, double& v11) noexcept {
    // Polar decomposition J = R * S first, then symmetric 2x2 eigendecomposition of S
    double r00 = 1.0, r01 = 0.0, r10 = 0.0, r11 = 1.0;
    double dummy1 = 0.0, dummy2 = 0.0;
    svd_and_so2_2x2(j00, j01, j10, j11, dummy1, dummy2, r00, r01, r10, r11);

    // S = R^T * J (symmetric 2x2)
    const double sym00 = r00 * j00 + r10 * j10;
    const double sym01 = 0.5 * ((r00 * j01 + r10 * j11) + (r01 * j00 + r11 * j10));
    const double sym11 = r01 * j01 + r11 * j11;

    // Eigenvectors V of symmetric 2x2 S with det(V) = +1
    const double theta = 0.5 * std::atan2(2.0 * sym01, sym00 - sym11);
    const double cv = std::cos(theta);
    const double sv = std::sin(theta);
    v00 = cv;
    v01 = -sv;
    v10 = sv;
    v11 = cv;

    // Eigenvalues = V^T * S * V
    double e1 = cv * cv * sym00 + 2.0 * cv * sv * sym01 + sv * sv * sym11;
    double e2 = sv * sv * sym00 - 2.0 * cv * sv * sym01 + cv * cv * sym11;

    // Ensure s1 >= |s2| while keeping det(V) = +1
    if (std::abs(e2) > std::abs(e1)) {
        std::swap(e1, e2);
        // Rotate V by +90 deg: [v0, v1] -> [v1, -v0]
        const double nv00 = v01, nv10 = v11;
        const double nv01 = -v00, nv11 = -v10;
        v00 = nv00;
        v10 = nv10;
        v01 = nv01;
        v11 = nv11;
    }
    if (e1 < 0.0) {
        e1 = -e1;
        e2 = -e2;
        v00 = -v00;
        v01 = -v01;
        v10 = -v10;
        v11 = -v11;
    }
    s1 = e1;
    s2 = e2;

    // U = R * V (automatically SO(2) with det(U) = +1)
    u00 = r00 * v00 + r01 * v10;
    u01 = r00 * v01 + r01 * v11;
    u10 = r10 * v00 + r11 * v10;
    u11 = r10 * v01 + r11 * v11;
}

}  // namespace detail

/// Locally Injective Symmetric Dirichlet UV Parameterization (Rabinovich et al. 2017 SLIM).
/// Starts from a guaranteed flip-free Tutte convex disk, minimizes the area-weighted Symmetric
/// Dirichlet isometric energy 0.5 * (s1^2 + s2^2 + s1^-2 + s2^-2) via reweighted SPD proxy solves
/// and exact flip-barrier Armijo backtracking, strictly guaranteeing 0 flipped triangles.
inline SlimResult parameterize_slim(const ddg::SurfaceMesh& m, const SlimOptions& opt = {}) {
    SlimResult res;
    const std::size_t nv = m.vertices.size();
    const std::size_t nf = m.triangles.size();
    if (nv < 3 || nf == 0) return res;

    // 1. Guaranteed flip-free convex Tutte initialization
    auto init = parameterize_tutte_disk(m);
    if (!init.ok || init.distortion.flipped_triangles > 0) return res;
    res.uvs = std::move(init.uvs);

    // Rescale initial UVs so total UV area matches total 3D surface area (singular values ~ 1)
    if (init.distortion.total_uv_area > 1e-18 && init.distortion.total_3d_area > 1e-18) {
        const double sc = std::sqrt(init.distortion.total_3d_area / init.distortion.total_uv_area);
        for (auto& uv : res.uvs) {
            uv.u *= sc;
            uv.v *= sc;
        }
    }

    // 2. Precompute per-triangle local 2D frames and linear gradient basis vectors
    //    grad_u = sum_k u_k * [gx_k, gy_k]^T  =>  J = [grad_u^T; grad_v^T]
    struct TriGrad {
        double gx[3]{};
        double gy[3]{};
        double area = 0.0;
        bool valid = false;
    };
    std::vector<TriGrad> tg(nf);
    double total_area = 0.0;
    for (std::size_t f = 0; f < nf; ++f) {
        const auto& t = m.triangles[f];
        double lx[3], ly[3], area3 = 0.0;
        if (!detail::local_tri_frame_2d(m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]], lx,
                                        ly, area3)) {
            continue;
        }
        const double inv2a = 1.0 / (2.0 * area3);
        for (int k = 0; k < 3; ++k) {
            tg[f].gx[k] = (ly[(k + 1) % 3] - ly[(k + 2) % 3]) * inv2a;
            tg[f].gy[k] = (lx[(k + 2) % 3] - lx[(k + 1) % 3]) * inv2a;
        }
        tg[f].area = area3;
        tg[f].valid = true;
        total_area += area3;
    }
    if (total_area <= 1e-18) return res;
    const double inv_total_area = 1.0 / total_area;

    auto eval_sd = [&](const std::vector<Uv2>& uvs, std::size_t& out_flips) -> double {
        out_flips = 0;
        double e_sum = 0.0;
        for (std::size_t f = 0; f < nf; ++f) {
            if (!tg[f].valid) continue;
            const auto& t = m.triangles[f];
            double j00 = 0.0, j01 = 0.0, j10 = 0.0, j11 = 0.0;
            for (int k = 0; k < 3; ++k) {
                const Uv2& q = uvs[t[static_cast<std::size_t>(k)]];
                j00 += q.u * tg[f].gx[k];
                j01 += q.u * tg[f].gy[k];
                j10 += q.v * tg[f].gx[k];
                j11 += q.v * tg[f].gy[k];
            }
            const double det = j00 * j11 - j01 * j10;
            if (det <= 1e-15) {
                ++out_flips;
                return std::numeric_limits<double>::infinity();
            }
            const double frob2 = j00 * j00 + j01 * j01 + j10 * j10 + j11 * j11;
            // 0.5 * (||J||_F^2 + ||J^-1||_F^2) = 0.5 * frob2 * (1 + 1/det^2)
            e_sum += tg[f].area * 0.5 * frob2 * (1.0 + 1.0 / (det * det));
        }
        return e_sum * inv_total_area;
    };

    std::size_t flips = 0;
    double cur_energy = eval_sd(res.uvs, flips);
    res.initial_sd_energy = cur_energy;
    if (flips > 0 || !std::isfinite(cur_energy)) return res;

    // Pin one vertex to remove translation nullspace (free boundary rotation & scale!)
    const std::uint32_t pin_v = 0u;
    std::vector<linalg::Triplet> trips;
    std::vector<double> rhs_u(nv), rhs_v(nv);
    std::vector<Uv2> cand(nv);

    for (int iter = 0; iter < std::max(1, opt.iterations); ++iter) {
        trips.clear();
        trips.reserve(nf * 9 + nv + 1);
        std::fill(rhs_u.begin(), rhs_u.end(), 0.0);
        std::fill(rhs_v.begin(), rhs_v.end(), 0.0);

        for (std::size_t f = 0; f < nf; ++f) {
            if (!tg[f].valid) continue;
            const auto& t = m.triangles[f];
            double j00 = 0.0, j01 = 0.0, j10 = 0.0, j11 = 0.0;
            for (int k = 0; k < 3; ++k) {
                const Uv2& q = res.uvs[t[static_cast<std::size_t>(k)]];
                j00 += q.u * tg[f].gx[k];
                j01 += q.u * tg[f].gy[k];
                j10 += q.v * tg[f].gx[k];
                j11 += q.v * tg[f].gy[k];
            }
            double u00, u01, u10, u11, s1, s2, v00, v01, v10, v11;
            detail::svd_signed_2x2(j00, j01, j10, j11, u00, u01, u10, u11, s1, s2, v00, v01, v10,
                                   v11);
            s1 = std::max(s1, 1e-4);
            s2 = std::max(s2, 1e-4);

            // Closest SO(2) target rotation R = U * V^T
            const double r00 = u00 * v00 + u01 * v01;
            const double r01 = u00 * v10 + u01 * v11;
            const double r10 = u10 * v00 + u11 * v01;
            const double r11 = u10 * v10 + u11 * v11;

            // Exact SLIM Symmetric-Dirichlet reweighting M = V * diag(l1, l2) * V^T > 0
            // where l_i = (s_i^2 + 1)(s_i + 1) / s_i^3 (no singularity at s_i = 1!)
            auto slim_w = [](double s) noexcept -> double {
                const double s3 = s * s * s;
                return std::min(((s * s + 1.0) * (s + 1.0)) / std::max(s3, 1e-12), 1e6);
            };
            const double l1 = slim_w(s1);
            const double l2 = slim_w(s2);
            const double m00 = tg[f].area * (l1 * v00 * v00 + l2 * v01 * v01);
            const double m01 = tg[f].area * (l1 * v00 * v10 + l2 * v01 * v11);
            const double m11 = tg[f].area * (l1 * v10 * v10 + l2 * v11 * v11);

            // M * r_row for RHS (u uses row 0 [r00, r01], v uses row 1 [r10, r11])
            const double mr_u0 = m00 * r00 + m01 * r01;
            const double mr_u1 = m01 * r00 + m11 * r01;
            const double mr_v0 = m00 * r10 + m01 * r11;
            const double mr_v1 = m01 * r10 + m11 * r11;

            for (int a = 0; a < 3; ++a) {
                const std::uint32_t va = t[static_cast<std::size_t>(a)];
                if (va == pin_v) continue;
                const double gxa = tg[f].gx[a];
                const double gya = tg[f].gy[a];
                rhs_u[va] += gxa * mr_u0 + gya * mr_u1;
                rhs_v[va] += gxa * mr_v0 + gya * mr_v1;
                for (int b = 0; b < 3; ++b) {
                    const std::uint32_t vb = t[static_cast<std::size_t>(b)];
                    const double gxb = tg[f].gx[b];
                    const double gyb = tg[f].gy[b];
                    const double val =
                        gxa * (m00 * gxb + m01 * gyb) + gya * (m01 * gxb + m11 * gyb);
                    if (vb == pin_v) {
                        rhs_u[va] -= val * res.uvs[pin_v].u;
                        rhs_v[va] -= val * res.uvs[pin_v].v;
                    } else {
                        trips.push_back(
                            {static_cast<std::int32_t>(va), static_cast<std::int32_t>(vb), val});
                    }
                }
            }
        }
        trips.push_back({static_cast<std::int32_t>(pin_v), static_cast<std::int32_t>(pin_v), 1.0});
        rhs_u[pin_v] = res.uvs[pin_v].u;
        rhs_v[pin_v] = res.uvs[pin_v].v;
        for (std::size_t i = 0; i < nv; ++i) {
            trips.push_back({static_cast<std::int32_t>(i), static_cast<std::int32_t>(i), 1e-10});
        }

        const auto A = linalg::CsrMatrix::from_triplets(static_cast<std::int32_t>(nv),
                                                        static_cast<std::int32_t>(nv), trips);
        linalg::SimplicialLDLT solver;
        solver.analyze(A);
        solver.factorize(A);
        if (!solver.is_factored()) break;

        const auto su = solver.solve(rhs_u);
        const auto sv = solver.solve(rhs_v);

        // Exact analytical flip-barrier max step size alpha_max in (0, 1]
        double alpha = 1.0;
        for (std::size_t f = 0; f < nf; ++f) {
            if (!tg[f].valid) continue;
            const auto& t = m.triangles[f];
            double j00 = 0.0, j01 = 0.0, j10 = 0.0, j11 = 0.0;
            double d00 = 0.0, d01 = 0.0, d10 = 0.0, d11 = 0.0;
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t vi = t[static_cast<std::size_t>(k)];
                const double du = su[vi] - res.uvs[vi].u;
                const double dv = sv[vi] - res.uvs[vi].v;
                j00 += res.uvs[vi].u * tg[f].gx[k];
                j01 += res.uvs[vi].u * tg[f].gy[k];
                j10 += res.uvs[vi].v * tg[f].gx[k];
                j11 += res.uvs[vi].v * tg[f].gy[k];
                d00 += du * tg[f].gx[k];
                d01 += du * tg[f].gy[k];
                d10 += dv * tg[f].gx[k];
                d11 += dv * tg[f].gy[k];
            }
            // det(J + alpha * D) = qa * alpha^2 + qb * alpha + qc = 0
            const double qa = d00 * d11 - d01 * d10;
            const double qb = j00 * d11 + d00 * j11 - j01 * d10 - d01 * j10;
            const double qc = j00 * j11 - j01 * j10;
            if (std::abs(qa) < 1e-18) {
                if (qb < -1e-18) {
                    const double root = -qc / qb;
                    if (root > 0.0 && root < alpha) alpha = 0.8 * root;
                }
            } else {
                const double disc = qb * qb - 4.0 * qa * qc;
                if (disc >= 0.0) {
                    const double sd = std::sqrt(disc);
                    const double r1 = (-qb - sd) / (2.0 * qa);
                    const double r2 = (-qb + sd) / (2.0 * qa);
                    if (r1 > 0.0 && r1 < alpha) alpha = 0.8 * r1;
                    if (r2 > 0.0 && r2 < alpha) alpha = 0.8 * r2;
                }
            }
        }

        // Backtracking line search ensuring strict energy decrease & 0 flips
        bool accepted = false;
        double next_energy = cur_energy;
        for (int ls = 0; ls < opt.max_line_search; ++ls) {
            for (std::size_t i = 0; i < nv; ++i) {
                cand[i] = {res.uvs[i].u + alpha * (su[i] - res.uvs[i].u),
                           res.uvs[i].v + alpha * (sv[i] - res.uvs[i].v)};
            }
            std::size_t cflips = 0;
            const double ce = eval_sd(cand, cflips);
            if (cflips == 0 && ce < cur_energy) {
                next_energy = ce;
                res.uvs.swap(cand);
                accepted = true;
                break;
            }
            alpha *= opt.step_shrink;
            if (alpha < 1e-10) break;
        }
        res.iterations_run = iter + 1;
        if (!accepted) break;
        const double rel_drop = (cur_energy - next_energy) / std::max(cur_energy, 1.0);
        cur_energy = next_energy;
        if (rel_drop < opt.energy_tol) break;
    }

    res.final_sd_energy = cur_energy;
    res.distortion = evaluate_uv_distortion(m, res.uvs);
    res.ok = (res.distortion.flipped_triangles == 0);
    return res;
}

}  // namespace krisite::param

#endif  // KRISITE_PARAM_UV_PARAM_HPP
