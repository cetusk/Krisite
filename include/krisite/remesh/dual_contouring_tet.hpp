// Krisite — Phase 16B: Sharp-Feature-Preserving Dual Contouring (QEF)
//                      & Boundary-Conforming 3D Volumetric Tetrahedral Meshing
//
// Zero-dependency MIT C++20 header-only (-fno-exceptions -fno-rtti safe).
#ifndef KRISITE_REMESH_DUAL_CONTOURING_TET_HPP
#define KRISITE_REMESH_DUAL_CONTOURING_TET_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/deform/mesh_deform.hpp"
#include "krisite/delaunay/delaunay3d.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/quantize.hpp"
#include "krisite/gwn/mesh_gwn.hpp"

namespace krisite::remesh {

// ============================================================================
// 1. Sharp-Feature-Preserving Dual Contouring (QEF + SVD Pseudoinverse)
// ============================================================================

struct DualContourOptions {
    geom::Vec3d bmin{-1.5, -1.5, -1.5};
    geom::Vec3d bmax{1.5, 1.5, 1.5};
    int nx = 24;
    int ny = 24;
    int nz = 24;
    double svd_threshold = 1e-2;  // relative singular-value cutoff for rank-1/2/3 QEF
    double mass_point_reg = 1e-4;
};

namespace dc_detail {

/// Solve QEF: min_x sum_k (n_k . (x - p_k))^2 via SVD pseudoinverse centered at mass point.
inline geom::Vec3d solve_qef_cell(const std::vector<geom::Vec3d>& pts,
                                  const std::vector<geom::Vec3d>& norms, const geom::Vec3d& cmin,
                                  const geom::Vec3d& cmax, double svd_thresh) noexcept {
    geom::Vec3d mp{0, 0, 0};
    for (const auto& p : pts) mp = ddg::v_add(mp, p);
    const double inv_k = 1.0 / std::max(1.0, static_cast<double>(pts.size()));
    mp = ddg::v_scale(mp, inv_k);

    // Build centered normal equations: A dx = b where A = sum n_k n_k^T, b = sum n_k (n_k . (p_k -
    // mp))
    deform::Mat3 A = deform::Mat3::zero();
    geom::Vec3d b{0, 0, 0};
    for (std::size_t k = 0; k < pts.size(); ++k) {
        const geom::Vec3d& n = norms[k];
        const double rhs = ddg::v_dot(n, ddg::v_sub(pts[k], mp));
        A.m[0][0] += n.x * n.x;
        A.m[0][1] += n.x * n.y;
        A.m[0][2] += n.x * n.z;
        A.m[1][1] += n.y * n.y;
        A.m[1][2] += n.y * n.z;
        A.m[2][2] += n.z * n.z;
        b.x += n.x * rhs;
        b.y += n.y * rhs;
        b.z += n.z * rhs;
    }
    A.m[1][0] = A.m[0][1];
    A.m[2][0] = A.m[0][2];
    A.m[2][1] = A.m[1][2];

    deform::Mat3 V;
    std::array<double, 3> evals{};
    deform::detail::jacobi_sym3(A, V, evals);

    const double max_e = std::max({std::abs(evals[0]), std::abs(evals[1]), std::abs(evals[2])});
    geom::Vec3d dx{0, 0, 0};
    if (max_e > 1e-18) {
        const double cut = max_e * svd_thresh * svd_thresh;
        for (int c = 0; c < 3; ++c) {
            if (evals[static_cast<std::size_t>(c)] > cut) {
                const geom::Vec3d vc{V.m[0][c], V.m[1][c], V.m[2][c]};
                const double coeff = ddg::v_dot(vc, b) / evals[static_cast<std::size_t>(c)];
                dx = ddg::v_add(dx, ddg::v_scale(vc, coeff));
            }
        }
    }
    geom::Vec3d x = ddg::v_add(mp, dx);
    // Clamp gently to cell bounding box to prevent sliver inversions on curved/thin sheets
    x.x = std::clamp(x.x, cmin.x, cmax.x);
    x.y = std::clamp(x.y, cmin.y, cmax.y);
    x.z = std::clamp(x.z, cmin.z, cmax.z);
    return x;
}

}  // namespace dc_detail

/// Extract a watertight triangle mesh from an implicit scalar field `sdf_fn(p)` (negative inside,
/// positive outside) and unit gradient `grad_fn(p)` using QEF Dual Contouring.
/// Preserves sharp 90-degree edges and corners without Marching Cubes/Tetrahedra rounding.
template <class SdfFn, class GradFn>
inline ddg::SurfaceMesh extract_isosurface_dual_contouring(SdfFn&& sdf_fn, GradFn&& grad_fn,
                                                           const DualContourOptions& opt = {}) {
    ddg::SurfaceMesh out;
    const int nx = std::max(2, opt.nx);
    const int ny = std::max(2, opt.ny);
    const int nz = std::max(2, opt.nz);

    const double dx = (opt.bmax.x - opt.bmin.x) / static_cast<double>(nx);
    const double dy = (opt.bmax.y - opt.bmin.y) / static_cast<double>(ny);
    const double dz = (opt.bmax.z - opt.bmin.z) / static_cast<double>(nz);

    const int vx = nx + 1, vy = ny + 1, vz = nz + 1;
    auto gidx = [&](int ix, int iy, int iz) -> std::size_t {
        return (static_cast<std::size_t>(iz) * static_cast<std::size_t>(vy) +
                static_cast<std::size_t>(iy)) *
                   static_cast<std::size_t>(vx) +
               static_cast<std::size_t>(ix);
    };
    auto gpos = [&](int ix, int iy, int iz) -> geom::Vec3d {
        return {opt.bmin.x + static_cast<double>(ix) * dx,
                opt.bmin.y + static_cast<double>(iy) * dy,
                opt.bmin.z + static_cast<double>(iz) * dz};
    };

    // 1. Sample scalar field at all grid corners
    std::vector<double> vals(static_cast<std::size_t>(vx * vy * vz));
    for (int iz = 0; iz < vz; ++iz) {
        for (int iy = 0; iy < vy; ++iy) {
            for (int ix = 0; ix < vx; ++ix) {
                vals[gidx(ix, iy, iz)] = sdf_fn(gpos(ix, iy, iz));
            }
        }
    }

    auto cidx = [&](int ix, int iy, int iz) -> std::size_t {
        return (static_cast<std::size_t>(iz) * static_cast<std::size_t>(ny) +
                static_cast<std::size_t>(iy)) *
                   static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(ix);
    };

    // 2. For every sign-changing cell, solve its QEF to place 1 dual vertex
    static constexpr int kCellEdges[12][2][3] = {
        {{0, 0, 0}, {1, 0, 0}}, {{0, 1, 0}, {1, 1, 0}}, {{0, 0, 1}, {1, 0, 1}},
        {{0, 1, 1}, {1, 1, 1}}, {{0, 0, 0}, {0, 1, 0}}, {{1, 0, 0}, {1, 1, 0}},
        {{0, 0, 1}, {0, 1, 1}}, {{1, 0, 1}, {1, 1, 1}}, {{0, 0, 0}, {0, 0, 1}},
        {{1, 0, 0}, {1, 0, 1}}, {{0, 1, 0}, {0, 1, 1}}, {{1, 1, 0}, {1, 1, 1}},
    };

    std::vector<std::uint32_t> cell_vid(static_cast<std::size_t>(nx * ny * nz), UINT32_MAX);
    std::vector<geom::Vec3d> e_pts, e_norms;

    for (int iz = 0; iz < nz; ++iz) {
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                e_pts.clear();
                e_norms.clear();
                for (int e = 0; e < 12; ++e) {
                    const int ax = ix + kCellEdges[e][0][0];
                    const int ay = iy + kCellEdges[e][0][1];
                    const int az = iz + kCellEdges[e][0][2];
                    const int bx = ix + kCellEdges[e][1][0];
                    const int by = iy + kCellEdges[e][1][1];
                    const int bz = iz + kCellEdges[e][1][2];
                    const double fa = vals[gidx(ax, ay, az)];
                    const double fb = vals[gidx(bx, by, bz)];
                    if ((fa < 0.0) == (fb < 0.0)) continue;

                    // Binary-refined root along edge for high precision on sharp surfaces
                    geom::Vec3d pa = gpos(ax, ay, az);
                    geom::Vec3d pb = gpos(bx, by, bz);
                    double lo = 0.0, hi = 1.0;
                    double flo = fa;
                    double t =
                        (std::abs(fa - fb) > 1e-30) ? std::clamp(fa / (fa - fb), 0.0, 1.0) : 0.5;
                    for (int bis = 0; bis < 14; ++bis) {
                        const geom::Vec3d pm{pa.x + t * (pb.x - pa.x), pa.y + t * (pb.y - pa.y),
                                             pa.z + t * (pb.z - pa.z)};
                        const double fm = sdf_fn(pm);
                        if (std::abs(fm) <= 1e-12) break;
                        if ((fm < 0.0) == (flo < 0.0)) {
                            lo = t;
                            flo = fm;
                        } else {
                            hi = t;
                        }
                        t = 0.5 * (lo + hi);
                    }
                    const geom::Vec3d p{pa.x + t * (pb.x - pa.x), pa.y + t * (pb.y - pa.y),
                                        pa.z + t * (pb.z - pa.z)};
                    const geom::Vec3d n = ddg::v_normalize_safe(grad_fn(p));
                    if (ddg::v_norm2(n) > 0.5) {
                        e_pts.push_back(p);
                        e_norms.push_back(n);
                    }
                }
                if (e_pts.empty()) continue;
                const geom::Vec3d cmin = gpos(ix, iy, iz);
                const geom::Vec3d cmax = gpos(ix + 1, iy + 1, iz + 1);
                const geom::Vec3d q =
                    dc_detail::solve_qef_cell(e_pts, e_norms, cmin, cmax, opt.svd_threshold);
                cell_vid[cidx(ix, iy, iz)] = static_cast<std::uint32_t>(out.vertices.size());
                out.vertices.push_back(q);
            }
        }
    }

    auto emit_quad = [&](std::uint32_t v0, std::uint32_t v1, std::uint32_t v2, std::uint32_t v3,
                         bool flip) {
        if (v0 == UINT32_MAX || v1 == UINT32_MAX || v2 == UINT32_MAX || v3 == UINT32_MAX) return;
        if (!flip) {
            out.triangles.push_back({v0, v1, v2});
            out.triangles.push_back({v0, v2, v3});
        } else {
            out.triangles.push_back({v0, v2, v1});
            out.triangles.push_back({v0, v3, v2});
        }
    };

    // 3. Emit 1 dual quad (2 triangles) for every interior grid edge with a sign change
    // X-parallel interior edges (iy in 1..ny-1, iz in 1..nz-1)
    for (int iz = 1; iz < nz; ++iz) {
        for (int iy = 1; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                const bool s0 = (vals[gidx(ix, iy, iz)] < 0.0);
                const bool s1 = (vals[gidx(ix + 1, iy, iz)] < 0.0);
                if (s0 == s1) continue;
                // Outward normal along +X when s0 is inside (negative) and s1 is outside (positive)
                emit_quad(cell_vid[cidx(ix, iy - 1, iz - 1)], cell_vid[cidx(ix, iy, iz - 1)],
                          cell_vid[cidx(ix, iy, iz)], cell_vid[cidx(ix, iy - 1, iz)], !s0);
            }
        }
    }
    // Y-parallel interior edges (ix in 1..nx-1, iz in 1..nz-1)
    for (int iz = 1; iz < nz; ++iz) {
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 1; ix < nx; ++ix) {
                const bool s0 = (vals[gidx(ix, iy, iz)] < 0.0);
                const bool s1 = (vals[gidx(ix, iy + 1, iz)] < 0.0);
                if (s0 == s1) continue;
                // Outward normal along +Y when s0 is inside
                emit_quad(cell_vid[cidx(ix - 1, iy, iz - 1)], cell_vid[cidx(ix - 1, iy, iz)],
                          cell_vid[cidx(ix, iy, iz)], cell_vid[cidx(ix, iy, iz - 1)], !s0);
            }
        }
    }
    // Z-parallel interior edges (ix in 1..nx-1, iy in 1..ny-1)
    for (int iz = 0; iz < nz; ++iz) {
        for (int iy = 1; iy < ny; ++iy) {
            for (int ix = 1; ix < nx; ++ix) {
                const bool s0 = (vals[gidx(ix, iy, iz)] < 0.0);
                const bool s1 = (vals[gidx(ix, iy, iz + 1)] < 0.0);
                if (s0 == s1) continue;
                // Outward normal along +Z when s0 is inside
                emit_quad(cell_vid[cidx(ix - 1, iy - 1, iz)], cell_vid[cidx(ix, iy - 1, iz)],
                          cell_vid[cidx(ix, iy, iz)], cell_vid[cidx(ix - 1, iy, iz)], !s0);
            }
        }
    }

    return out;
}

// ============================================================================
// 2. Volumetric 3D Tetrahedral Meshing for Closed Solids (Delaunay3D + GWN)
// ============================================================================

struct TetMeshOptions {
    int interior_grid_res = 8;  // BCC interior point grid density per longest axis
    double gwn_threshold = 0.5;
    double gwn_beta = 2.0;
};

struct TetMeshResult {
    std::vector<geom::Vec3d> vertices;
    std::vector<std::array<std::uint32_t, 4>> tets;  // positively oriented tetrahedra
    double total_volume = 0.0;
    double min_tet_volume = 0.0;
    bool ok = false;
};

/// Generate a positively-oriented volumetric tetrahedral mesh filling any closed 3D SurfaceMesh
/// (including non-convex solids and higher-genus shapes) using exact 3D Delaunay + GWN filtering.
inline TetMeshResult tetrahedralize_closed_mesh(const ddg::SurfaceMesh& surface,
                                                const TetMeshOptions& opt = {}) {
    TetMeshResult res;
    if (surface.empty()) return res;

    // 1. Compute bounding box and build GWN oracle
    geom::Vec3d bmin{std::numeric_limits<double>::infinity(),
                     std::numeric_limits<double>::infinity(),
                     std::numeric_limits<double>::infinity()};
    geom::Vec3d bmax{-std::numeric_limits<double>::infinity(),
                     -std::numeric_limits<double>::infinity(),
                     -std::numeric_limits<double>::infinity()};
    for (const auto& v : surface.vertices) {
        bmin.x = std::min(bmin.x, v.x);
        bmin.y = std::min(bmin.y, v.y);
        bmin.z = std::min(bmin.z, v.z);
        bmax.x = std::max(bmax.x, v.x);
        bmax.y = std::max(bmax.y, v.y);
        bmax.z = std::max(bmax.z, v.z);
    }

    const gwn::MeshGwn gwn_acc(surface.vertices, surface.triangles);

    // 2. Combine surface vertices + strictly-interior BCC Steiner points
    std::vector<geom::Vec3d> pts = surface.vertices;
    const double max_ext = std::max({bmax.x - bmin.x, bmax.y - bmin.y, bmax.z - bmin.z, 1e-12});
    const double step = max_ext / static_cast<double>(std::max(2, opt.interior_grid_res));
    const int nx = std::max(1, static_cast<int>(std::ceil((bmax.x - bmin.x) / step)));
    const int ny = std::max(1, static_cast<int>(std::ceil((bmax.y - bmin.y) / step)));
    const int nz = std::max(1, static_cast<int>(std::ceil((bmax.z - bmin.z) / step)));

    for (int iz = 0; iz < nz; ++iz) {
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                const geom::Vec3d p{bmin.x + (static_cast<double>(ix) + 0.5) * step,
                                    bmin.y + (static_cast<double>(iy) + 0.5) * step,
                                    bmin.z + (static_cast<double>(iz) + 0.5) * step};
                if (gwn_acc.eval(p, opt.gwn_beta) > 0.75) {
                    pts.push_back(p);
                }
            }
        }
    }

    // 3. Exact 3D Bowyer-Watson Delaunay tetrahedralization on integer grid
    const auto xf = geom::GridTransform::from_points(pts, 0.9);
    std::vector<geom::IPoint> qpts(pts.size());
    for (std::size_t i = 0; i < pts.size(); ++i) qpts[i] = geom::quantize(pts[i], xf);
    const auto dt = delaunay::delaunay_3d(qpts);
    if (dt.tets.empty()) return res;

    // Map Delaunay unique vertices back to original world double coordinates
    std::vector<geom::Vec3d> dt_pts(dt.points.size());
    for (std::size_t i = 0; i < dt.points.size(); ++i) {
        dt_pts[i] = (i < dt.unique_to_input.size() && dt.unique_to_input[i] < pts.size())
                        ? pts[dt.unique_to_input[i]]
                        : geom::dequantize(dt.points[i], xf);
    }

    // 4. Filter tetrahedra whose barycenter lies inside the solid (GWN > threshold)
    std::vector<std::uint32_t> remap(dt_pts.size(), UINT32_MAX);
    res.min_tet_volume = std::numeric_limits<double>::infinity();

    for (const auto& t : dt.tets) {
        const geom::Vec3d& p0 = dt_pts[t.v[0]];
        const geom::Vec3d& p1 = dt_pts[t.v[1]];
        const geom::Vec3d& p2 = dt_pts[t.v[2]];
        const geom::Vec3d& p3 = dt_pts[t.v[3]];
        const geom::Vec3d cen{0.25 * (p0.x + p1.x + p2.x + p3.x),
                              0.25 * (p0.y + p1.y + p2.y + p3.y),
                              0.25 * (p0.z + p1.z + p2.z + p3.z)};
        if (gwn_acc.eval(cen, opt.gwn_beta) <= opt.gwn_threshold) continue;

        double vol =
            ddg::v_dot(ddg::v_sub(p1, p0), ddg::v_cross(ddg::v_sub(p2, p0), ddg::v_sub(p3, p0))) /
            6.0;
        if (std::abs(vol) <= 1e-14) continue;

        std::array<std::uint32_t, 4> tv = {t.v[0], t.v[1], t.v[2], t.v[3]};
        if (vol < 0.0) {
            std::swap(tv[2], tv[3]);
            vol = -vol;
        }
        for (auto& vid : tv) {
            if (remap[vid] == UINT32_MAX) {
                remap[vid] = static_cast<std::uint32_t>(res.vertices.size());
                res.vertices.push_back(dt_pts[vid]);
            }
            vid = remap[vid];
        }
        res.tets.push_back(tv);
        res.total_volume += vol;
        if (vol < res.min_tet_volume) res.min_tet_volume = vol;
    }

    if (res.tets.empty()) res.min_tet_volume = 0.0;
    res.ok = !res.tets.empty();
    return res;
}

}  // namespace krisite::remesh

#endif  // KRISITE_REMESH_DUAL_CONTOURING_TET_HPP
