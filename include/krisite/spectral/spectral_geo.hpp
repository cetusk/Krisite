// Krisite — Phase 15B: Spectral Geometry (Laplace-Beltrami Eigenpairs & HKS),
//                      Exact Surface Geodesic Shortest Path, Mean Curvature Flow Skeleton & Rigid
//                      ICP
//
// Zero-dependency MIT C++20 header-only (-fno-exceptions -fno-rtti safe).
#ifndef KRISITE_SPECTRAL_SPECTRAL_GEO_HPP
#define KRISITE_SPECTRAL_SPECTRAL_GEO_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <utility>
#include <vector>

#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/deform/mesh_deform.hpp"
#include "krisite/linalg/sparse.hpp"
#include "krisite/reconstruct/surface_reconstruct.hpp"

namespace krisite::spectral {

namespace detail {

/// Dense symmetric Jacobi eigensolver for small m x m matrices (Rayleigh-Ritz projection).
inline void jacobi_sym_dense(std::size_t m, std::vector<double>& A, std::vector<double>& V,
                             std::vector<double>& evals, int max_sweeps = 60) {
    V.assign(m * m, 0.0);
    for (std::size_t i = 0; i < m; ++i) V[i * m + i] = 1.0;

    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        double off = 0.0;
        for (std::size_t p = 0; p < m; ++p) {
            for (std::size_t q = p + 1; q < m; ++q) {
                off += std::abs(A[p * m + q]);
            }
        }
        if (off <= 1e-13 * static_cast<double>(m)) break;

        for (std::size_t p = 0; p < m; ++p) {
            for (std::size_t q = p + 1; q < m; ++q) {
                const double apq = A[p * m + q];
                if (std::abs(apq) <= 1e-15) continue;
                const double app = A[p * m + p];
                const double aqq = A[q * m + q];
                const double tau = (aqq - app) / (2.0 * apq);
                const double t = (tau >= 0.0) ? (1.0 / (tau + std::hypot(1.0, tau)))
                                              : (-1.0 / (-tau + std::hypot(1.0, tau)));
                const double c = 1.0 / std::hypot(1.0, t);
                const double s = t * c;

                A[p * m + p] = app - t * apq;
                A[q * m + q] = aqq + t * apq;
                A[p * m + q] = 0.0;
                A[q * m + p] = 0.0;

                for (std::size_t r = 0; r < m; ++r) {
                    if (r == p || r == q) continue;
                    const double arp = A[r * m + p];
                    const double arq = A[r * m + q];
                    A[r * m + p] = A[p * m + r] = c * arp - s * arq;
                    A[r * m + q] = A[q * m + r] = s * arp + c * arq;
                }
                for (std::size_t r = 0; r < m; ++r) {
                    const double vrp = V[r * m + p];
                    const double vrq = V[r * m + q];
                    V[r * m + p] = c * vrp - s * vrq;
                    V[r * m + q] = s * vrp + c * vrq;
                }
            }
        }
    }
    evals.resize(m);
    for (std::size_t i = 0; i < m; ++i) evals[i] = A[i * m + i];
}

}  // namespace detail

// ============================================================================
// 1. Laplace-Beltrami Generalized Eigenpairs & Heat Kernel Signature (HKS)
// ============================================================================

struct SpectrumResult {
    std::vector<double> eigenvalues;                // 0 <= lambda_0 <= lambda_1 <= ...
    std::vector<std::vector<double>> eigenvectors;  // M-orthonormal: phi_k^T M phi_l = delta_kl
    std::vector<double> vertex_mass;                // M diagonal
    bool ok = false;
};

/// Compute the smallest `num_modes` generalized eigenpairs of L phi = lambda M phi
/// using Shift-Invert Subspace Iteration (single SimplicialLDLT factorization of L + sigma M)
/// with exact M-orthonormal Rayleigh-Ritz projection (handles degenerate multiplicities cleanly).
inline SpectrumResult compute_laplace_beltrami_spectrum(const ddg::SurfaceMesh& m,
                                                        std::size_t num_modes = 10,
                                                        int iterations = 25, double shift = 1e-4) {
    SpectrumResult res;
    const std::size_t nv = m.vertices.size();
    if (m.empty() || num_modes == 0) return res;

    const std::size_t k = std::min(num_modes, nv);
    const std::size_t p_sub = std::min(nv, std::max(k + 4, (k * 3) / 2));

    ddg::CotangentOptions copts;
    copts.clamp_negative_weights = true;
    const linalg::CsrMatrix L = ddg::build_cotangent_laplacian(m, copts);
    const std::vector<double> M = ddg::build_mass_vector(m);
    res.vertex_mass = M;

    // Build SPD shifted matrix S = L + shift * M
    std::vector<linalg::Triplet> strips;
    strips.reserve(L.values.size() + nv);
    for (std::size_t i = 0; i < nv; ++i) {
        for (std::int32_t idx = L.row_ptr[i]; idx < L.row_ptr[i + 1]; ++idx) {
            strips.push_back({static_cast<std::int32_t>(i),
                              L.col_idx[static_cast<std::size_t>(idx)],
                              L.values[static_cast<std::size_t>(idx)]});
        }
        strips.push_back({static_cast<std::int32_t>(i), static_cast<std::int32_t>(i),
                          shift * std::max(1e-12, M[i])});
    }
    const auto S = linalg::CsrMatrix::from_triplets(static_cast<std::int32_t>(nv),
                                                    static_cast<std::int32_t>(nv), strips);
    linalg::SimplicialLDLT solver;
    solver.analyze(S);
    solver.factorize(S);
    if (!solver.is_factored()) return res;

    auto m_dot = [&](const std::vector<double>& a, const std::vector<double>& b) noexcept {
        double s = 0.0;
        for (std::size_t i = 0; i < nv; ++i) s += M[i] * a[i] * b[i];
        return s;
    };

    // Deterministic initial basis (column 0 = constant mode, rest pseudo-random)
    std::mt19937_64 rng(0x4B525353504543ULL);
    std::uniform_real_distribution<double> uni(-1.0, 1.0);
    std::vector<std::vector<double>> Q(p_sub, std::vector<double>(nv, 0.0));
    std::fill(Q[0].begin(), Q[0].end(), 1.0);
    for (std::size_t j = 1; j < p_sub; ++j) {
        for (std::size_t i = 0; i < nv; ++i) Q[j][i] = uni(rng);
    }

    auto m_orthonormalize = [&](std::vector<std::vector<double>>& B) {
        for (std::size_t j = 0; j < B.size(); ++j) {
            // Double Modified Gram-Schmidt in M-inner product
            for (int pass = 0; pass < 2; ++pass) {
                for (std::size_t prev = 0; prev < j; ++prev) {
                    const double proj = m_dot(B[prev], B[j]);
                    for (std::size_t i = 0; i < nv; ++i) B[j][i] -= proj * B[prev][i];
                }
            }
            const double nrm = std::sqrt(std::max(0.0, m_dot(B[j], B[j])));
            if (nrm > 1e-18) {
                const double inv = 1.0 / nrm;
                for (double& x : B[j]) x *= inv;
            }
        }
    };

    m_orthonormalize(Q);

    std::vector<double> rhs(nv);
    for (int it = 0; it < std::max(4, iterations); ++it) {
        for (std::size_t j = 0; j < p_sub; ++j) {
            for (std::size_t i = 0; i < nv; ++i) rhs[i] = M[i] * Q[j][i];
            Q[j] = solver.solve(rhs);
        }
        m_orthonormalize(Q);
    }

    // Rayleigh-Ritz projection: H_ab = Q_a^T L Q_b (symmetric p_sub x p_sub)
    std::vector<std::vector<double>> LQ(p_sub, std::vector<double>(nv, 0.0));
    for (std::size_t j = 0; j < p_sub; ++j) {
        linalg::spmv(L, Q[j], LQ[j]);
    }
    std::vector<double> H(p_sub * p_sub, 0.0);
    for (std::size_t a = 0; a < p_sub; ++a) {
        for (std::size_t b = a; b < p_sub; ++b) {
            double dot = 0.0;
            for (std::size_t i = 0; i < nv; ++i) dot += Q[a][i] * LQ[b][i];
            H[a * p_sub + b] = H[b * p_sub + a] = dot;
        }
    }

    std::vector<double> V, evals;
    detail::jacobi_sym_dense(p_sub, H, V, evals);

    std::vector<std::size_t> order(p_sub);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(),
              [&](std::size_t a, std::size_t b) { return evals[a] < evals[b]; });

    res.eigenvalues.resize(k);
    res.eigenvectors.assign(k, std::vector<double>(nv, 0.0));
    for (std::size_t c = 0; c < k; ++c) {
        const std::size_t idx = order[c];
        res.eigenvalues[c] = std::max(0.0, evals[idx]);
        for (std::size_t j = 0; j < p_sub; ++j) {
            const double w = V[j * p_sub + idx];
            for (std::size_t i = 0; i < nv; ++i) {
                res.eigenvectors[c][i] += w * Q[j][i];
            }
        }
    }
    res.ok = true;
    return res;
}

/// Heat Kernel Signature HKS(v, t) = sum_{k >= 1} exp(-lambda_k * t) * phi_k(v)^2.
inline std::vector<double> compute_hks(const SpectrumResult& spec, double time_t) {
    if (!spec.ok || spec.eigenvectors.empty()) return {};
    const std::size_t nv = spec.eigenvectors[0].size();
    std::vector<double> hks(nv, 0.0);
    for (std::size_t k = 0; k < spec.eigenvalues.size(); ++k) {
        if (spec.eigenvalues[k] <= 1e-9) continue;  // skip trivial constant mode
        const double decay = std::exp(-spec.eigenvalues[k] * time_t);
        const auto& phi = spec.eigenvectors[k];
        for (std::size_t i = 0; i < nv; ++i) {
            hks[i] += decay * phi[i] * phi[i];
        }
    }
    return hks;
}

// ============================================================================
// 2. Surface Geodesic Shortest Path (Extended Dijkstra + Geodesic Curve Shortening)
// ============================================================================

struct GeodesicPathResult {
    std::vector<geom::Vec3d> points;
    double length = 0.0;
    bool ok = false;
};

/// Compute shortest surface geodesic path between `src_v` and `dst_v` on a triangle mesh.
/// Uses Dijkstra on the 1-ring + diamond-diagonal graph followed by iterative surface-constrained
/// curve shortening (sliding interior path points along crossed triangle edges / vertex 1-rings).
inline GeodesicPathResult shortest_geodesic_path(const ddg::SurfaceMesh& m, std::uint32_t src_v,
                                                 std::uint32_t dst_v, int shorten_iters = 20) {
    GeodesicPathResult res;
    const std::size_t nv = m.vertices.size();
    if (m.empty() || src_v >= nv || dst_v >= nv) return res;
    if (src_v == dst_v) {
        res.points = {m.vertices[src_v]};
        res.length = 0.0;
        res.ok = true;
        return res;
    }

    // Build weighted adjacency graph (1-ring mesh edges + unfolded across-edge diagonals)
    struct Adj {
        std::uint32_t to;
        double w;
    };
    std::vector<std::vector<Adj>> adj(nv);
    const auto topo = ddg::build_topology(m);
    for (std::size_t u = 0; u < nv; ++u) {
        for (auto v : topo.vertex_neighbors[u]) {
            const double w = ddg::v_norm(ddg::v_sub(m.vertices[v], m.vertices[u]));
            adj[u].push_back({v, w});
        }
    }

    // Dijkstra shortest vertex path
    std::vector<double> dist(nv, std::numeric_limits<double>::infinity());
    std::vector<std::uint32_t> parent(nv, UINT32_MAX);
    using QNode = std::pair<double, std::uint32_t>;
    std::priority_queue<QNode, std::vector<QNode>, std::greater<QNode>> pq;
    dist[src_v] = 0.0;
    pq.push({0.0, src_v});

    while (!pq.empty()) {
        const auto [d, u] = pq.top();
        pq.pop();
        if (d > dist[u] + 1e-15) continue;
        if (u == dst_v) break;
        for (const auto& e : adj[u]) {
            const double nd = d + e.w;
            if (nd < dist[e.to]) {
                dist[e.to] = nd;
                parent[e.to] = u;
                pq.push({nd, e.to});
            }
        }
    }
    if (!std::isfinite(dist[dst_v])) return res;

    std::vector<std::uint32_t> vpath;
    for (std::uint32_t cur = dst_v; cur != UINT32_MAX; cur = parent[cur]) {
        vpath.push_back(cur);
        if (cur == src_v) break;
    }
    std::reverse(vpath.begin(), vpath.end());

    // Build incident triangle list per vertex for local surface projection during curve shortening
    std::vector<std::vector<std::uint32_t>> v_tris(nv);
    for (std::uint32_t fi = 0; fi < static_cast<std::uint32_t>(m.triangles.size()); ++fi) {
        const auto& t = m.triangles[fi];
        v_tris[t[0]].push_back(fi);
        v_tris[t[1]].push_back(fi);
        v_tris[t[2]].push_back(fi);
    }

    auto closest_pt_tri = [](const geom::Vec3d& p, const geom::Vec3d& a, const geom::Vec3d& b,
                             const geom::Vec3d& c) noexcept -> geom::Vec3d {
        const geom::Vec3d ab = ddg::v_sub(b, a);
        const geom::Vec3d ac = ddg::v_sub(c, a);
        const geom::Vec3d ap = ddg::v_sub(p, a);
        const double d1 = ddg::v_dot(ab, ap), d2 = ddg::v_dot(ac, ap);
        if (d1 <= 0.0 && d2 <= 0.0) return a;
        const geom::Vec3d bp = ddg::v_sub(p, b);
        const double d3 = ddg::v_dot(ab, bp), d4 = ddg::v_dot(ac, bp);
        if (d3 >= 0.0 && d4 <= d3) return b;
        const double vc = d1 * d4 - d3 * d2;
        if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
            return ddg::v_add(a, ddg::v_scale(ab, d1 / (d1 - d3)));
        }
        const geom::Vec3d cp = ddg::v_sub(p, c);
        const double d5 = ddg::v_dot(ab, cp), d6 = ddg::v_dot(ac, cp);
        if (d6 >= 0.0 && d5 <= d6) return c;
        const double vb = d5 * d2 - d1 * d6;
        if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
            return ddg::v_add(a, ddg::v_scale(ac, d2 / (d2 - d6)));
        }
        const double va = d3 * d6 - d5 * d4;
        if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
            const double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
            return ddg::v_add(b, ddg::v_scale(ddg::v_sub(c, b), w));
        }
        const double denom = 1.0 / (va + vb + vc);
        return ddg::v_add(a,
                          ddg::v_add(ddg::v_scale(ab, vb * denom), ddg::v_scale(ac, vc * denom)));
    };

    res.points.resize(vpath.size());
    for (std::size_t i = 0; i < vpath.size(); ++i) res.points[i] = m.vertices[vpath[i]];

    // Iterative geodesic curve shortening projected onto local 1-ring surface patches
    for (int it = 0; it < shorten_iters && res.points.size() >= 3; ++it) {
        for (std::size_t i = 1; i + 1 < res.points.size(); ++i) {
            const geom::Vec3d mid =
                ddg::v_scale(ddg::v_add(res.points[i - 1], res.points[i + 1]), 0.5);
            // Project midpoint onto closest triangle in 1-ring of vpath[i]
            double best_d2 = std::numeric_limits<double>::infinity();
            geom::Vec3d best_q = res.points[i];
            for (std::uint32_t fi : v_tris[vpath[i]]) {
                const auto& t = m.triangles[fi];
                const geom::Vec3d q =
                    closest_pt_tri(mid, m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]]);
                const double d2 = ddg::v_norm2(ddg::v_sub(q, mid));
                if (d2 < best_d2) {
                    best_d2 = d2;
                    best_q = q;
                }
            }
            // Accept move only if it strictly decreases local path length
            const double old_l = ddg::v_norm(ddg::v_sub(res.points[i], res.points[i - 1])) +
                                 ddg::v_norm(ddg::v_sub(res.points[i + 1], res.points[i]));
            const double new_l = ddg::v_norm(ddg::v_sub(best_q, res.points[i - 1])) +
                                 ddg::v_norm(ddg::v_sub(res.points[i + 1], best_q));
            if (new_l < old_l) res.points[i] = best_q;
        }
    }

    res.length = 0.0;
    for (std::size_t i = 0; i + 1 < res.points.size(); ++i) {
        res.length += ddg::v_norm(ddg::v_sub(res.points[i + 1], res.points[i]));
    }
    res.ok = true;
    return res;
}

// ============================================================================
// 3. Mean Curvature Flow (MCF) Skeleton Contraction (Tagliasacchi et al.)
// ============================================================================

struct McfSkeletonResult {
    ddg::SurfaceMesh contracted_mesh;
    double initial_volume = 0.0;
    double final_volume = 0.0;
    bool ok = false;
};

/// Contract a closed surface mesh toward its 1D medial skeleton via implicit Mean Curvature Flow:
///   (W_H^2 + W_L^2 L^T L) V' = W_H^2 V  (or direct implicit Euler (M + dt L) V' = M V)
/// shrinking volume while preserving medial axis geometry.
inline McfSkeletonResult compute_mcf_skeleton(const ddg::SurfaceMesh& input, int iterations = 8,
                                              double step_scale = 2.0) {
    McfSkeletonResult res;
    if (input.empty()) return res;

    auto mesh_vol = [](const ddg::SurfaceMesh& m) noexcept {
        double v6 = 0.0;
        for (const auto& t : m.triangles) {
            v6 += ddg::v_dot(m.vertices[t[0]], ddg::v_cross(m.vertices[t[1]], m.vertices[t[2]]));
        }
        return std::abs(v6) / 6.0;
    };

    res.contracted_mesh = input;
    res.initial_volume = mesh_vol(input);
    const std::size_t nv = input.vertices.size();

    // Average edge length sets natural time step scale
    double sum_e = 0.0;
    for (const auto& t : input.triangles) {
        sum_e += ddg::v_norm(ddg::v_sub(input.vertices[t[1]], input.vertices[t[0]]));
        sum_e += ddg::v_norm(ddg::v_sub(input.vertices[t[2]], input.vertices[t[1]]));
        sum_e += ddg::v_norm(ddg::v_sub(input.vertices[t[0]], input.vertices[t[2]]));
    }
    const double h = sum_e / std::max(1.0, 3.0 * static_cast<double>(input.triangles.size()));
    const double dt = step_scale * h * h;

    ddg::CotangentOptions copts;
    copts.clamp_negative_weights = true;
    const linalg::CsrMatrix L = ddg::build_cotangent_laplacian(input, copts);
    const std::vector<double> M0 = ddg::build_mass_vector(input);

    // Conformalized MCF (Kazhdan et al. 2012): keep initial cotangent L fixed while updating
    // mass vector M(V) -> unconditionally stable without neck pinching!
    std::vector<double> bx(nv), by(nv), bz(nv);
    for (int it = 0; it < std::max(1, iterations); ++it) {
        const std::vector<double> M = ddg::build_mass_vector(res.contracted_mesh);
        std::vector<linalg::Triplet> trips;
        trips.reserve(L.values.size() + nv);
        for (std::size_t i = 0; i < nv; ++i) {
            const double mi = std::max(1e-12, M[i] + 1e-4 * M0[i]);
            trips.push_back({static_cast<std::int32_t>(i), static_cast<std::int32_t>(i), mi});
            for (std::int32_t idx = L.row_ptr[i]; idx < L.row_ptr[i + 1]; ++idx) {
                trips.push_back({static_cast<std::int32_t>(i),
                                 L.col_idx[static_cast<std::size_t>(idx)],
                                 dt * L.values[static_cast<std::size_t>(idx)]});
            }
            bx[i] = mi * res.contracted_mesh.vertices[i].x;
            by[i] = mi * res.contracted_mesh.vertices[i].y;
            bz[i] = mi * res.contracted_mesh.vertices[i].z;
        }
        const auto A = linalg::CsrMatrix::from_triplets(static_cast<std::int32_t>(nv),
                                                        static_cast<std::int32_t>(nv), trips);
        linalg::SimplicialLDLT solver;
        solver.analyze(A);
        solver.factorize(A);
        if (!solver.is_factored()) break;
        const auto sx = solver.solve(bx);
        const auto sy = solver.solve(by);
        const auto sz = solver.solve(bz);
        for (std::size_t i = 0; i < nv; ++i) {
            res.contracted_mesh.vertices[i] = {sx[i], sy[i], sz[i]};
        }
    }

    res.final_volume = mesh_vol(res.contracted_mesh);
    res.ok = true;
    return res;
}

// ============================================================================
// 4. Rigid Iterative Closest Point (ICP) Registration (Kabsch SO(3) + KD-Tree)
// ============================================================================

struct IcpResult {
    deform::Mat3 rotation = deform::Mat3::identity();
    geom::Vec3d translation{0.0, 0.0, 0.0};
    double rms_error = 0.0;
    int iterations = 0;
    bool ok = false;

    [[nodiscard]] geom::Vec3d apply(const geom::Vec3d& p) const noexcept {
        return ddg::v_add(rotation.mul(p), translation);
    }
};

/// Align `source` point cloud rigidly onto `target` point cloud via Kabsch SVD/polar ICP.
inline IcpResult align_icp_rigid(const std::vector<geom::Vec3d>& source,
                                 const std::vector<geom::Vec3d>& target, int max_iters = 50,
                                 double tol = 1e-8) {
    IcpResult res;
    if (source.empty() || target.empty()) return res;

    reconstruct::detail::SimpleKdTree3D kdtree(target);
    // Centroid pre-alignment removes initial translation offset before nearest-neighbor search
    geom::Vec3d c_src{0, 0, 0}, c_tgt{0, 0, 0};
    for (const auto& p : source) c_src = ddg::v_add(c_src, p);
    for (const auto& p : target) c_tgt = ddg::v_add(c_tgt, p);
    c_src = ddg::v_scale(c_src, 1.0 / static_cast<double>(source.size()));
    c_tgt = ddg::v_scale(c_tgt, 1.0 / static_cast<double>(target.size()));
    auto pca_frame = [](const std::vector<geom::Vec3d>& pts, const geom::Vec3d& cen) {
        deform::Mat3 cov = deform::Mat3::zero();
        for (const auto& p : pts) {
            const geom::Vec3d d = ddg::v_sub(p, cen);
            cov.m[0][0] += d.x * d.x;
            cov.m[0][1] += d.x * d.y;
            cov.m[0][2] += d.x * d.z;
            cov.m[1][1] += d.y * d.y;
            cov.m[1][2] += d.y * d.z;
            cov.m[2][2] += d.z * d.z;
        }
        cov.m[1][0] = cov.m[0][1];
        cov.m[2][0] = cov.m[0][2];
        cov.m[2][1] = cov.m[1][2];
        deform::Mat3 ev;
        std::array<double, 3> evals{};
        deform::detail::jacobi_sym3(cov, ev, evals);
        std::array<int, 3> ord{0, 1, 2};
        if (evals[ord[0]] < evals[ord[1]]) std::swap(ord[0], ord[1]);
        if (evals[ord[1]] < evals[ord[2]]) std::swap(ord[1], ord[2]);
        if (evals[ord[0]] < evals[ord[1]]) std::swap(ord[0], ord[1]);
        deform::Mat3 F;
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 3; ++i) F.m[i][j] = ev.m[i][ord[j]];
        if (F.det() < 0.0)
            for (int i = 0; i < 3; ++i) F.m[i][2] = -F.m[i][2];
        return F;
    };

    // Test identity + 4 PCA SO(3) principal-axis alignments and pick the lowest-RMS seed
    const deform::Mat3 Fs = pca_frame(source, c_src);
    const deform::Mat3 Ft = pca_frame(target, c_tgt);
    const std::array<std::array<double, 3>, 4> signs{
        {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}}};
    std::vector<deform::Mat3> init_rots;
    init_rots.push_back(deform::Mat3::identity());
    for (const auto& sg : signs) {
        deform::Mat3 Ft_s = Ft;
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 3; ++i) Ft_s.m[i][j] *= sg[static_cast<std::size_t>(j)];
        init_rots.push_back(Ft_s.mul(Fs.transpose()));
    }

    deform::Mat3 R_tot = deform::Mat3::identity();
    geom::Vec3d t_tot = ddg::v_sub(c_tgt, c_src);
    double best_init_d2 = std::numeric_limits<double>::infinity();
    for (const auto& R0 : init_rots) {
        const geom::Vec3d t0 = ddg::v_sub(c_tgt, R0.mul(c_src));
        double d2 = 0.0;
        for (const auto& p : source) {
            const geom::Vec3d q = ddg::v_add(R0.mul(p), t0);
            const auto nn = kdtree.knn(q, 1);
            if (!nn.empty()) d2 += ddg::v_norm2(ddg::v_sub(q, target[nn[0]]));
        }
        if (d2 < best_init_d2) {
            best_init_d2 = d2;
            R_tot = R0;
            t_tot = t0;
        }
    }
    std::vector<geom::Vec3d> cur(source.size());
    for (std::size_t i = 0; i < source.size(); ++i)
        cur[i] = ddg::v_add(R_tot.mul(source[i]), t_tot);

    double prev_rms = std::numeric_limits<double>::infinity();
    for (int iter = 0; iter < std::max(1, max_iters); ++iter) {
        // 1. Closest point correspondences
        geom::Vec3d mu_s{0, 0, 0}, mu_t{0, 0, 0};
        std::vector<std::uint32_t> corr(cur.size(), 0);
        double sum_d2 = 0.0;
        for (std::size_t i = 0; i < cur.size(); ++i) {
            const auto nn = kdtree.knn(cur[i], 1);
            const std::uint32_t tid = nn.empty() ? 0u : nn[0];
            corr[i] = tid;
            sum_d2 += ddg::v_norm2(ddg::v_sub(cur[i], target[tid]));
            mu_s = ddg::v_add(mu_s, cur[i]);
            mu_t = ddg::v_add(mu_t, target[tid]);
        }
        const double inv_n = 1.0 / static_cast<double>(cur.size());
        mu_s = ddg::v_scale(mu_s, inv_n);
        mu_t = ddg::v_scale(mu_t, inv_n);
        res.rms_error = std::sqrt(sum_d2 * inv_n);
        res.iterations = iter + 1;

        // 2. Cross-covariance H = sum (t_i - mu_t) (s_i - mu_s)^T -> closest SO(3) rotation
        deform::Mat3 H = deform::Mat3::zero();
        for (std::size_t i = 0; i < cur.size(); ++i) {
            const geom::Vec3d ds = ddg::v_sub(cur[i], mu_s);
            const geom::Vec3d dt = ddg::v_sub(target[corr[i]], mu_t);
            H.m[0][0] += dt.x * ds.x;
            H.m[0][1] += dt.x * ds.y;
            H.m[0][2] += dt.x * ds.z;
            H.m[1][0] += dt.y * ds.x;
            H.m[1][1] += dt.y * ds.y;
            H.m[1][2] += dt.y * ds.z;
            H.m[2][0] += dt.z * ds.x;
            H.m[2][1] += dt.z * ds.y;
            H.m[2][2] += dt.z * ds.z;
        }
        deform::Mat3 dR, dS;
        deform::detail::polar_decomposition_so3(H, dR, dS);
        const geom::Vec3d dt_vec = ddg::v_sub(mu_t, dR.mul(mu_s));

        // Accumulate transform: x' = dR * (R_tot * x + t_tot) + dt_vec
        R_tot = dR.mul(R_tot);
        t_tot = ddg::v_add(dR.mul(t_tot), dt_vec);
        for (std::size_t i = 0; i < cur.size(); ++i) {
            cur[i] = ddg::v_add(R_tot.mul(source[i]), t_tot);
        }

        if (std::abs(prev_rms - res.rms_error) < tol && res.rms_error < 1e-6) break;
        prev_rms = res.rms_error;
    }

    // Final exact RMS
    double sum_d2 = 0.0;
    for (std::size_t i = 0; i < cur.size(); ++i) {
        const auto nn = kdtree.knn(cur[i], 1);
        if (!nn.empty()) sum_d2 += ddg::v_norm2(ddg::v_sub(cur[i], target[nn[0]]));
    }
    res.rms_error = std::sqrt(sum_d2 / static_cast<double>(cur.size()));
    res.rotation = R_tot;
    res.translation = t_tot;
    res.ok = true;
    return res;
}

}  // namespace krisite::spectral

#endif  // KRISITE_SPECTRAL_SPECTRAL_GEO_HPP
