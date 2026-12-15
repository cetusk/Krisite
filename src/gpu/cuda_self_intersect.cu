#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "krisite/geom/plane.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/gpu/gpu_backend.hpp"

#include "cuda_common.cuh"

namespace krisite::gpu {

namespace {

struct GpuTriBox {
    std::int32_t lo[3];
    std::int32_t hi[3];
};

struct GpuPlaneApprox {
    double a, b, c, d;
};

struct GpuCellSpan {
    std::uint8_t x0, x1, y0, y1, z0, z1;
};

__device__ inline bool d_boxes_overlap(const GpuTriBox& x, const GpuTriBox& y) noexcept {
    return !(x.hi[0] < y.lo[0] || y.hi[0] < x.lo[0] || x.hi[1] < y.lo[1] || y.hi[1] < x.lo[1] ||
             x.hi[2] < y.lo[2] || y.hi[2] < x.lo[2]);
}

__device__ inline int d_fast_side_ip(const geom::PlaneD& pl, const GpuPlaneApprox& pa,
                                     const geom::IPoint& pt) noexcept {
    const double p0 = pa.a * static_cast<double>(pt.x);
    const double p1 = pa.b * static_cast<double>(pt.y);
    const double p2 = pa.c * static_cast<double>(pt.z);
    const double sum = (p0 + p1) + (p2 + pa.d);
    const double mag = (fabs(p0) + fabs(p1)) + (fabs(p2) + fabs(pa.d));
    constexpr double kEps = 64.0 * 1.1102230246251565e-16;
    if (isfinite(mag) && fabs(sum) > kEps * mag) return (sum > 0.0) ? +1 : -1;
    return geom::side(pl, pt);
}

__device__ inline bool d_separates(const geom::IPoint* verts, const mesh::Tri& ta,
                                   const geom::PlaneD& spa, const mesh::Tri& tb) noexcept {
    for (int e = 0; e < 3; ++e) {
        const geom::IPoint a = verts[ta[e]];
        const geom::IPoint b = verts[ta[(e + 1) % 3]];
        const geom::IPoint c = verts[ta[(e + 2) % 3]];
        const geom::PlaneD ep = geom::plane_from_edge(a, b, spa);
        const int inside = geom::side(ep, c);
        if (inside == 0) continue;
        bool all_out = true;
        for (int k = 0; k < 3 && all_out; ++k) {
            if (geom::side(ep, verts[tb[k]]) * inside > 0) all_out = false;
        }
        if (all_out) return true;
    }
    return false;
}

__device__ inline bool d_coplanar_overlap(const geom::IPoint* verts, const mesh::Tri& t1,
                                          const geom::PlaneD& sp1, const mesh::Tri& t2,
                                          const geom::PlaneD& sp2) noexcept {
    if (d_separates(verts, t1, sp1, t2)) return false;
    if (geom::is_degenerate(sp2)) return true;
    return !d_separates(verts, t2, sp2, t1);
}

__device__ inline int d_hpoint_vs_triangle(const geom::IPoint* verts, const mesh::Tri& t,
                                           const geom::PlaneD& sp,
                                           const geom::HPointD& h) noexcept {
    int on_boundary = 0;
    for (int e = 0; e < 3; ++e) {
        const geom::IPoint a = verts[t[e]];
        const geom::IPoint b = verts[t[(e + 1) % 3]];
        const geom::IPoint c = verts[t[(e + 2) % 3]];
        const geom::PlaneD ep = geom::plane_from_edge(a, b, sp);
        const int inside = geom::side(ep, c);
        if (inside == 0) return 0;
        const int s = geom::side(ep, h) * inside;
        if (s < 0) return -1;
        if (s == 0) on_boundary = 1;
    }
    return on_boundary ? 0 : 1;
}

__device__ inline bool d_hsegment_hits_interior(const geom::IPoint* verts, const mesh::Tri& t,
                                                const geom::PlaneD& sp, const geom::HPointD& p,
                                                const geom::HPointD& q) noexcept {
    for (int e = 0; e < 3; ++e) {
        const geom::IPoint a = verts[t[e]];
        const geom::IPoint b = verts[t[(e + 1) % 3]];
        const geom::IPoint c = verts[t[(e + 2) % 3]];
        const geom::PlaneD ep = geom::plane_from_edge(a, b, sp);
        const int inside = geom::side(ep, c);
        if (inside == 0) continue;
        if (geom::side(ep, p) * inside <= 0 && geom::side(ep, q) * inside <= 0) return false;
    }
    return true;
}

__device__ inline bool d_crosses_interior(const geom::IPoint* verts, const mesh::Tri& t1,
                                          const geom::PlaneD& sp1, const mesh::Tri& t2,
                                          const geom::PlaneD& sp2, const int s2[3]) noexcept {
    geom::HPointD ends[2];
    int ne = 0;
    for (int k = 0; k < 3 && ne < 2; ++k) {
        if (s2[k] == 0) ends[ne++] = geom::to_homogeneous(verts[t2[k]]);
    }
    for (int k = 0; k < 3 && ne < 2; ++k) {
        const int u = k, v = (k + 1) % 3;
        if (s2[u] == 0 || s2[v] == 0 || s2[u] == s2[v]) continue;
        const geom::IPoint p = verts[t2[u]];
        const geom::IPoint q = verts[t2[v]];
        const geom::PlaneD ep = geom::plane_from_edge(p, q, sp2);
        ends[ne++] = geom::intersect3(sp1, sp2, ep);
    }
    if (ne == 0) return false;
    if (ne == 1) return d_hpoint_vs_triangle(verts, t1, sp1, ends[0]) > 0;
    return d_hsegment_hits_interior(verts, t1, sp1, ends[0], ends[1]);
}

__global__ void k_prep_planes(const geom::IPoint* __restrict__ verts,
                              const mesh::Tri* __restrict__ tris, std::uint32_t nt,
                              geom::PlaneD* __restrict__ planes,
                              GpuPlaneApprox* __restrict__ papprox,
                              std::uint8_t* __restrict__ degen) {
    const std::uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nt) return;
    const mesh::Tri t = tris[i];
    const geom::PlaneD pl = geom::plane_from_triangle(verts[t[0]], verts[t[1]], verts[t[2]]);
    planes[i] = pl;
    degen[i] = geom::is_degenerate(pl) ? 1u : 0u;
    papprox[i] =
        GpuPlaneApprox{geom::detail::to_double_approx(pl.a), geom::detail::to_double_approx(pl.b),
                       geom::detail::to_double_approx(pl.c), geom::detail::to_double_approx(pl.d)};
}

__global__ void k_self_intersect(
    const geom::IPoint* __restrict__ verts, const mesh::Tri* __restrict__ tris,
    const GpuTriBox* __restrict__ boxes, const GpuCellSpan* __restrict__ spans,
    const geom::PlaneD* __restrict__ planes, const GpuPlaneApprox* __restrict__ papprox,
    const std::uint8_t* __restrict__ degen, const std::uint32_t* __restrict__ cell_off,
    const std::uint32_t* __restrict__ cell_tris, std::uint32_t nt, std::uint32_t r,
    int* __restrict__ d_found) {
    const std::uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nt) return;
    if (*d_found != 0) return;

    const GpuCellSpan spi = spans[i];
    const GpuTriBox bi = boxes[i];
    const mesh::Tri t1 = tris[i];
    const bool deg_i = (degen[i] != 0);
    const geom::PlaneD pl_i = planes[i];
    const GpuPlaneApprox pa_i = papprox[i];

    for (std::uint32_t z = spi.z0; z <= spi.z1; ++z) {
        const std::uint32_t zr = z * r;
        for (std::uint32_t y = spi.y0; y <= spi.y1; ++y) {
            const std::uint32_t base = (zr + y) * r;
            for (std::uint32_t x = spi.x0; x <= spi.x1; ++x) {
                if (*d_found != 0) return;
                const std::uint32_t cidx = base + x;
                const std::uint32_t cb = cell_off[cidx];
                const std::uint32_t ce = cell_off[cidx + 1];
                for (std::uint32_t p = cb; p < ce; ++p) {
                    const std::uint32_t j = cell_tris[p];
                    if (j <= i) continue;
                    // 正規重複排除: (i, j) の最初の共通セルでのみ判定
                    const GpuCellSpan spj = spans[j];
                    const std::uint32_t fx = (spi.x0 > spj.x0) ? spi.x0 : spj.x0;
                    const std::uint32_t fy = (spi.y0 > spj.y0) ? spi.y0 : spj.y0;
                    const std::uint32_t fz = (spi.z0 > spj.z0) ? spi.z0 : spj.z0;
                    if (x != fx || y != fy || z != fz) continue;
                    if (!d_boxes_overlap(bi, boxes[j])) continue;

                    if (deg_i || degen[j] != 0) {
                        atomicOr(d_found, 1);
                        return;
                    }
                    const mesh::Tri t2 = tris[j];
                    int s2[3];
                    int nz = 0, npos = 0, nneg = 0;
                    for (int k2 = 0; k2 < 3; ++k2) {
                        s2[k2] = d_fast_side_ip(pl_i, pa_i, verts[t2[k2]]);
                        if (s2[k2] == 0)
                            ++nz;
                        else if (s2[k2] > 0)
                            ++npos;
                        else
                            ++nneg;
                    }
                    if (nz == 0 && (npos == 3 || nneg == 3)) continue;
                    const geom::PlaneD pl_j = planes[j];
                    if (nz == 3) {
                        if (d_coplanar_overlap(verts, t1, pl_i, t2, pl_j)) {
                            atomicOr(d_found, 1);
                            return;
                        }
                        continue;
                    }
                    int n_shared = 0;
                    for (int a = 0; a < 3; ++a) {
                        const std::uint32_t va = t1[a];
                        if (va == t2[0] || va == t2[1] || va == t2[2]) ++n_shared;
                    }
                    if (n_shared == 2 && nz == 2) continue;
                    if (n_shared == 1 && nz == 1 && (npos == 2 || nneg == 2)) continue;

                    const GpuPlaneApprox pa_j = papprox[j];
                    int s1[3];
                    int nz1 = 0, npos1 = 0, nneg1 = 0;
                    for (int k2 = 0; k2 < 3; ++k2) {
                        s1[k2] = d_fast_side_ip(pl_j, pa_j, verts[t1[k2]]);
                        if (s1[k2] == 0)
                            ++nz1;
                        else if (s1[k2] > 0)
                            ++npos1;
                        else
                            ++nneg1;
                    }
                    if (nz1 == 0 && (npos1 == 3 || nneg1 == 3)) continue;
                    if (n_shared == 2 && nz1 == 2) continue;
                    if (n_shared == 1 && nz1 == 1 && (npos1 == 2 || nneg1 == 2)) continue;

                    if (d_crosses_interior(verts, t1, pl_i, t2, pl_j, s2) ||
                        d_crosses_interior(verts, t2, pl_j, t1, pl_i, s1)) {
                        atomicOr(d_found, 1);
                        return;
                    }
                }
            }
        }
    }
}

struct SiPool {
    detail::DevBuf<geom::IPoint> verts;
    detail::DevBuf<mesh::Tri> tris;
    detail::DevBuf<GpuTriBox> boxes;
    detail::DevBuf<GpuCellSpan> spans;
    detail::DevBuf<geom::PlaneD> planes;
    detail::DevBuf<GpuPlaneApprox> papprox;
    detail::DevBuf<std::uint8_t> degen;
    detail::DevBuf<std::uint32_t> cell_off;
    detail::DevBuf<std::uint32_t> cell_tris;
    detail::DevBuf<int> found;
};

}  // namespace

bool verify_nsi(const geom::IPoint* verts, std::size_t nv, const mesh::Tri* tris, std::size_t nt,
                bool* out_has_si) noexcept {
    if (!available() || nt < 1024 || out_has_si == nullptr) return false;
    try {
        // CPU 側で軽量な AABB + 3D CSR 格子だけ構築（nt=50K でも ~1-2 ms）
        std::vector<GpuTriBox> boxes(nt);
        std::int64_t lo[3] = {0, 0, 0}, hi[3] = {0, 0, 0};
        for (std::size_t i = 0; i < nt; ++i) {
            const mesh::Tri& t = tris[i];
            const geom::IPoint& p0 = verts[t[0]];
            const geom::IPoint& p1 = verts[t[1]];
            const geom::IPoint& p2 = verts[t[2]];
            GpuTriBox b;
            b.lo[0] = std::min({p0.x, p1.x, p2.x});
            b.lo[1] = std::min({p0.y, p1.y, p2.y});
            b.lo[2] = std::min({p0.z, p1.z, p2.z});
            b.hi[0] = std::max({p0.x, p1.x, p2.x});
            b.hi[1] = std::max({p0.y, p1.y, p2.y});
            b.hi[2] = std::max({p0.z, p1.z, p2.z});
            boxes[i] = b;
            for (int a = 0; a < 3; ++a) {
                if (i == 0 || b.lo[a] < lo[a]) lo[a] = b.lo[a];
                if (i == 0 || b.hi[a] > hi[a]) hi[a] = b.hi[a];
            }
        }
        std::uint32_t r = 1;
        while (static_cast<std::size_t>(r) * r * r < nt && r < 64) ++r;
        std::int64_t step[3];
        for (int a = 0; a < 3; ++a) {
            const std::int64_t span = hi[a] - lo[a];
            step[a] = (span + r - 1) / r;
            if (step[a] < 1) step[a] = 1;
        }
        const auto cell_of = [&](std::int64_t x, int a) -> std::uint32_t {
            if (x <= lo[a]) return 0;
            const std::uint64_t k =
                static_cast<std::uint64_t>(x - lo[a]) / static_cast<std::uint64_t>(step[a]);
            return (k >= r) ? (r - 1) : static_cast<std::uint32_t>(k);
        };
        const std::size_t ncells = static_cast<std::size_t>(r) * r * r;
        std::vector<GpuCellSpan> spans(nt);
        std::vector<std::uint32_t> cell_off(ncells + 1, 0);
        for (std::size_t i = 0; i < nt; ++i) {
            const auto x0 = static_cast<std::uint8_t>(cell_of(boxes[i].lo[0], 0));
            const auto x1 = static_cast<std::uint8_t>(cell_of(boxes[i].hi[0], 0));
            const auto y0 = static_cast<std::uint8_t>(cell_of(boxes[i].lo[1], 1));
            const auto y1 = static_cast<std::uint8_t>(cell_of(boxes[i].hi[1], 1));
            const auto z0 = static_cast<std::uint8_t>(cell_of(boxes[i].lo[2], 2));
            const auto z1 = static_cast<std::uint8_t>(cell_of(boxes[i].hi[2], 2));
            spans[i] = GpuCellSpan{x0, x1, y0, y1, z0, z1};
            for (std::uint32_t z = z0; z <= z1; ++z) {
                const std::uint32_t zr = z * r;
                for (std::uint32_t y = y0; y <= y1; ++y) {
                    const std::uint32_t base = (zr + y) * r;
                    for (std::uint32_t x = x0; x <= x1; ++x) ++cell_off[base + x + 1];
                }
            }
        }
        for (std::size_t c = 0; c < ncells; ++c) cell_off[c + 1] += cell_off[c];
        std::vector<std::uint32_t> cell_tris(cell_off[ncells]);
        std::vector<std::uint32_t> cursor(cell_off.begin(), cell_off.begin() + ncells);
        for (std::size_t i = 0; i < nt; ++i) {
            const GpuCellSpan sp = spans[i];
            for (std::uint32_t z = sp.z0; z <= sp.z1; ++z) {
                const std::uint32_t zr = z * r;
                for (std::uint32_t y = sp.y0; y <= sp.y1; ++y) {
                    const std::uint32_t base = (zr + y) * r;
                    for (std::uint32_t x = sp.x0; x <= sp.x1; ++x) {
                        cell_tris[cursor[base + x]++] = static_cast<std::uint32_t>(i);
                    }
                }
            }
        }

        std::lock_guard<std::mutex> lk(detail::gpu_mutex());
        static SiPool pool;
        if (!pool.verts.ensure(nv) || !pool.tris.ensure(nt) || !pool.boxes.ensure(nt) ||
            !pool.spans.ensure(nt) || !pool.planes.ensure(nt) || !pool.papprox.ensure(nt) ||
            !pool.degen.ensure(nt) || !pool.cell_off.ensure(ncells + 1) ||
            !pool.cell_tris.ensure(cell_tris.size() + 1) || !pool.found.ensure(1)) {
            return false;
        }
        if (cudaMemcpy(pool.verts.data(), verts, nv * sizeof(geom::IPoint),
                       cudaMemcpyHostToDevice) != cudaSuccess ||
            cudaMemcpy(pool.tris.data(), tris, nt * sizeof(mesh::Tri), cudaMemcpyHostToDevice) !=
                cudaSuccess ||
            cudaMemcpy(pool.boxes.data(), boxes.data(), nt * sizeof(GpuTriBox),
                       cudaMemcpyHostToDevice) != cudaSuccess ||
            cudaMemcpy(pool.spans.data(), spans.data(), nt * sizeof(GpuCellSpan),
                       cudaMemcpyHostToDevice) != cudaSuccess ||
            cudaMemcpy(pool.cell_off.data(), cell_off.data(), (ncells + 1) * sizeof(std::uint32_t),
                       cudaMemcpyHostToDevice) != cudaSuccess ||
            (!cell_tris.empty() && cudaMemcpy(pool.cell_tris.data(), cell_tris.data(),
                                              cell_tris.size() * sizeof(std::uint32_t),
                                              cudaMemcpyHostToDevice) != cudaSuccess) ||
            cudaMemset(pool.found.data(), 0, sizeof(int)) != cudaSuccess) {
            return false;
        }
        const std::uint32_t nt32 = static_cast<std::uint32_t>(nt);
        const std::uint32_t blk = 128;
        const std::uint32_t grd = (nt32 + blk - 1) / blk;
        k_prep_planes<<<grd, blk>>>(pool.verts.data(), pool.tris.data(), nt32, pool.planes.data(),
                                    pool.papprox.data(), pool.degen.data());
        k_self_intersect<<<grd, blk>>>(pool.verts.data(), pool.tris.data(), pool.boxes.data(),
                                       pool.spans.data(), pool.planes.data(), pool.papprox.data(),
                                       pool.degen.data(), pool.cell_off.data(),
                                       pool.cell_tris.data(), nt32, r, pool.found.data());
        int h_found = 0;
        if (cudaMemcpy(&h_found, pool.found.data(), sizeof(int), cudaMemcpyDeviceToHost) !=
            cudaSuccess) {
            return false;
        }
        *out_has_si = (h_found != 0);
        return true;
    } catch (...) {
        return false;
    }
}

}  // namespace krisite::gpu
