#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

#include "krisite/geom/plane.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/gpu/gpu_backend.hpp"

#include "cuda_common.cuh"

namespace krisite::gpu {

namespace {

constexpr int kMaxArrEdges = 12;
constexpr int kMaxArrPieces = 12;
constexpr double kCutFpEps = 128.0 * 1.1102230246251565e-16;

struct GpuPlaneApprox {
    double a, b, c, d;
};

struct SmallPoly {
    std::uint32_t edge[kMaxArrEdges];
    double vx[kMaxArrEdges];
    double vy[kMaxArrEdges];
    double vz[kMaxArrEdges];
    std::uint8_t vfin[kMaxArrEdges];
    std::uint8_t n;
};

__global__ void k_plane_approx(const geom::PlaneD* __restrict__ planes, std::uint32_t n_planes,
                               GpuPlaneApprox* __restrict__ out) {
    const std::uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_planes) return;
    const geom::PlaneD pl = planes[i];
    out[i] =
        GpuPlaneApprox{geom::detail::to_double_approx(pl.a), geom::detail::to_double_approx(pl.b),
                       geom::detail::to_double_approx(pl.c), geom::detail::to_double_approx(pl.d)};
}

__device__ inline void d_make_vert_approx(const geom::PlaneD& sp,
                                          const geom::PlaneD* __restrict__ table,
                                          std::uint32_t e_prev, std::uint32_t e_curr, double* ox,
                                          double* oy, double* oz, std::uint8_t* ofin) noexcept {
    const geom::HPointD h = geom::intersect3(sp, table[e_prev], table[e_curr]);
    const geom::detail::ApproxPt ap = geom::detail::make_approx_pt(h);
    *ox = ap.c[0];
    *oy = ap.c[1];
    *oz = ap.c[2];
    *ofin = ap.finite ? 1u : 0u;
}

__device__ inline int d_side_vert(const geom::PlaneD& sp, const geom::PlaneD* __restrict__ table,
                                  std::uint32_t q_pid, const GpuPlaneApprox& qa, double aqa,
                                  double aqb, double aqc, double aqd, const SmallPoly& p,
                                  int vi) noexcept {
    if (p.vfin[vi] != 0) {
        const double x = p.vx[vi], y = p.vy[vi], z = p.vz[vi];
        const double sum = (qa.a * x + qa.b * y) + (qa.c * z + qa.d);
        const double mag = (aqa * fabs(x) + aqb * fabs(y)) + (aqc * fabs(z) + aqd);
        if (isfinite(mag) && fabs(sum) > kCutFpEps * mag) {
            return (sum > 0.0) ? +1 : -1;
        }
    }
    const int n = p.n;
    const std::uint32_t e_prev = p.edge[(vi + n - 1) % n];
    const std::uint32_t e_curr = p.edge[vi];
    const geom::HPointD h = geom::intersect3(sp, table[e_prev], table[e_curr]);
    return geom::side(table[q_pid], h);
}

__device__ inline int d_clip_poly_side(const geom::PlaneD& sp,
                                       const geom::PlaneD* __restrict__ table, const SmallPoly& src,
                                       const int* s, int k, std::uint32_t q_pid,
                                       SmallPoly* dst) noexcept {
    const int n = src.n;
    std::uint8_t keep[kMaxArrEdges];
    for (int i = 0; i < n; ++i) {
        const int a = s[i] * k, b = s[(i + 1) % n] * k;
        keep[i] = (a > 0 || b > 0) ? 1u : 0u;
    }
    int exit_edge = n;
    for (int i = 0; i < n; ++i) {
        if (s[i] * k > 0 && s[(i + 1) % n] * k <= 0) {
            exit_edge = i;
            break;
        }
    }
    if (exit_edge == n) return 0;

    int start = n;
    for (int j = 1; j <= n; ++j) {
        const int i = (exit_edge + j) % n;
        if (keep[i]) {
            start = i;
            break;
        }
    }
    if (start == n) return 0;

    int m = 0;
    int orig_idx[kMaxArrEdges];
    for (int j = 0; j < n; ++j) {
        const int i = (start + j) % n;
        if (!keep[i]) break;
        if (m + 1 >= kMaxArrEdges) return -1;
        dst->edge[m] = src.edge[i];
        orig_idx[m] = i;
        ++m;
    }
    dst->edge[m] = q_pid;
    const int new_n = m + 1;
    if (new_n < 3) return 0;
    dst->n = static_cast<std::uint8_t>(new_n);

    d_make_vert_approx(sp, table, q_pid, dst->edge[0], &dst->vx[0], &dst->vy[0], &dst->vz[0],
                       &dst->vfin[0]);
    for (int j = 1; j < m; ++j) {
        const int oi = orig_idx[j];
        dst->vx[j] = src.vx[oi];
        dst->vy[j] = src.vy[oi];
        dst->vz[j] = src.vz[oi];
        dst->vfin[j] = src.vfin[oi];
    }
    d_make_vert_approx(sp, table, dst->edge[m - 1], q_pid, &dst->vx[m], &dst->vy[m], &dst->vz[m],
                       &dst->vfin[m]);
    return 1;
}

__global__ void k_arrange_clip_cut(
    const geom::PlaneD* __restrict__ table, const GpuPlaneApprox* __restrict__ papprox,
    const GpuArrangeTask* __restrict__ tasks, const std::uint32_t* __restrict__ init_edges,
    const GpuCutEntry* __restrict__ cut_entries, const GpuTriAabb* __restrict__ cut_tri_boxes,
    std::uint32_t n_tasks, GpuArrangeTaskOut* __restrict__ task_out,
    GpuArrangeFragOut* __restrict__ out_frags, std::uint32_t max_frags,
    std::uint32_t* __restrict__ out_edges, std::uint32_t max_edges,
    std::uint32_t* __restrict__ d_frag_cur, std::uint32_t* __restrict__ d_edge_cur) {
    const std::uint32_t tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= n_tasks) return;

    const GpuArrangeTask tk = tasks[tid];
    if (tk.init_edge_count < 3 || tk.init_edge_count > kMaxArrEdges) {
        task_out[tid] = GpuArrangeTaskOut{0, 0, 1, 0};
        return;
    }

    const geom::PlaneD sp = table[tk.support];
    SmallPoly pieces[kMaxArrPieces];
    int n_pieces = 1;
    pieces[0].n = tk.init_edge_count;
    for (int i = 0; i < tk.init_edge_count; ++i) {
        pieces[0].edge[i] = init_edges[tk.init_edge_begin + i];
    }
    for (int i = 0; i < tk.init_edge_count; ++i) {
        const std::uint32_t ep = pieces[0].edge[(i + tk.init_edge_count - 1) % tk.init_edge_count];
        const std::uint32_t ec = pieces[0].edge[i];
        d_make_vert_approx(sp, table, ep, ec, &pieces[0].vx[i], &pieces[0].vy[i], &pieces[0].vz[i],
                           &pieces[0].vfin[i]);
    }

    // ---- 1. セル平面クリップ（0..6 枚、clip_fragment と完全同値）-----------
    for (int ci = 0; ci < tk.cp_count; ++ci) {
        const std::uint32_t cp_pid = tk.cp_id[ci];
        if (cp_pid == tk.support) continue;
        const int keep_dir = ((tk.cp_keep_mask >> ci) & 1u) ? +1 : -1;
        const GpuPlaneApprox qa = papprox[cp_pid];
        const double aqa = fabs(qa.a), aqb = fabs(qa.b), aqc = fabs(qa.c), aqd = fabs(qa.d);

        int s[kMaxArrEdges];
        bool any_pos = false, any_neg = false;
        const int n = pieces[0].n;
        for (int i = 0; i < n; ++i) {
            s[i] = d_side_vert(sp, table, cp_pid, qa, aqa, aqb, aqc, aqd, pieces[0], i);
            if (s[i] > 0)
                any_pos = true;
            else if (s[i] < 0)
                any_neg = true;
        }
        if (!any_neg) {
            if (keep_dir < 0) {
                task_out[tid] = GpuArrangeTaskOut{0, 0, 0, 0};
                return;
            }
            continue;
        }
        if (!any_pos) {
            if (keep_dir > 0) {
                task_out[tid] = GpuArrangeTaskOut{0, 0, 0, 0};
                return;
            }
            continue;
        }

        SmallPoly clipped;
        const int rc = d_clip_poly_side(sp, table, pieces[0], s, keep_dir, cp_pid, &clipped);
        if (rc < 0) {
            task_out[tid] = GpuArrangeTaskOut{0, 0, 1, 0};
            return;
        }
        if (rc == 0) {
            task_out[tid] = GpuArrangeTaskOut{0, 0, 0, 0};
            return;
        }
        pieces[0] = clipped;
    }

    // ---- 2. クリップ後断片の厳密 AABB（skip_mode >= 2、CPU compute_frag_fc と完全同値）--
    bool fc_ready = false;
    bool have_frag_fc = false;
    std::int64_t frag_min_ce[3] = {0, 0, 0};
    std::int64_t frag_max_fl[3] = {0, 0, 0};

    // ---- 3. 局所 BSP 切断（pos → neg 順を厳密に保持）------------------------
    for (std::uint32_t ci = tk.cut_begin; ci < tk.cut_end; ++ci) {
        const GpuCutEntry ce = cut_entries[ci];
        if (ce.tb_begin < ce.tb_end) {
            if (!fc_ready) {
                fc_ready = true;
                have_frag_fc = true;
                const int n0 = pieces[0].n;
                for (int i = 0; i < n0 && have_frag_fc; ++i) {
                    const std::uint32_t ep = pieces[0].edge[(i + n0 - 1) % n0];
                    const std::uint32_t ec = pieces[0].edge[i];
                    const geom::HPointD h = geom::intersect3(sp, table[ep], table[ec]);
                    for (int ax = 0; ax < 3; ++ax) {
                        std::int64_t fl = 0, cl = 0;
                        if (!geom::axis_floor_ceil(h, static_cast<geom::Axis>(ax), fl, cl)) {
                            have_frag_fc = false;
                            break;
                        }
                        if (i == 0 || cl < frag_min_ce[ax]) frag_min_ce[ax] = cl;
                        if (i == 0 || fl > frag_max_fl[ax]) frag_max_fl[ax] = fl;
                    }
                }
            }
            if (!have_frag_fc) {
                task_out[tid] = GpuArrangeTaskOut{0, 0, 1, 0};
                return;
            }
            bool touches = false;
            for (std::uint32_t ti = ce.tb_begin; ti < ce.tb_end; ++ti) {
                const GpuTriAabb tb = cut_tri_boxes[ti];
                if (!(frag_max_fl[0] < tb.lo[0] || frag_min_ce[0] > tb.hi[0] ||
                      frag_max_fl[1] < tb.lo[1] || frag_min_ce[1] > tb.hi[1] ||
                      frag_max_fl[2] < tb.lo[2] || frag_min_ce[2] > tb.hi[2])) {
                    touches = true;
                    break;
                }
            }
            if (!touches) continue;
        }

        const std::uint32_t q_pid = ce.pid;
        if (q_pid == tk.support) continue;
        const GpuPlaneApprox qa = papprox[q_pid];
        const double aqa = fabs(qa.a), aqb = fabs(qa.b), aqc = fabs(qa.c), aqd = fabs(qa.d);

        int pi = 0;
        while (pi < n_pieces) {
            const int n = pieces[pi].n;
            int s[kMaxArrEdges];
            bool any_pos = false, any_neg = false;
            for (int i = 0; i < n; ++i) {
                s[i] = d_side_vert(sp, table, q_pid, qa, aqa, aqb, aqc, aqd, pieces[pi], i);
                if (s[i] > 0)
                    any_pos = true;
                else if (s[i] < 0)
                    any_neg = true;
            }
            if (!any_pos || !any_neg) {
                ++pi;
                continue;
            }
            SmallPoly pos_p, neg_p;
            const int rpos = d_clip_poly_side(sp, table, pieces[pi], s, +1, q_pid, &pos_p);
            const int rneg = d_clip_poly_side(sp, table, pieces[pi], s, -1, q_pid, &neg_p);
            if (rpos < 0 || rneg < 0) {
                task_out[tid] = GpuArrangeTaskOut{0, 0, 1, 0};
                return;
            }
            if (rpos > 0 && rneg > 0) {
                if (n_pieces + 1 > kMaxArrPieces) {
                    task_out[tid] = GpuArrangeTaskOut{0, 0, 1, 0};
                    return;
                }
                for (int mv = n_pieces; mv > pi + 1; --mv) pieces[mv] = pieces[mv - 1];
                pieces[pi] = pos_p;
                pieces[pi + 1] = neg_p;
                ++n_pieces;
                pi += 2;
            } else if (rpos > 0) {
                pieces[pi] = pos_p;
                ++pi;
            } else if (rneg > 0) {
                pieces[pi] = neg_p;
                ++pi;
            } else {
                for (int mv = pi; mv + 1 < n_pieces; ++mv) pieces[mv] = pieces[mv + 1];
                --n_pieces;
            }
        }
        if (n_pieces == 0) {
            task_out[tid] = GpuArrangeTaskOut{0, 0, 0, 0};
            return;
        }
    }

    // ---- 4. 出力プールへ原子的追記 -----------------------------------------
    std::uint32_t tot_e = 0;
    for (int pi = 0; pi < n_pieces; ++pi) tot_e += pieces[pi].n;
    const std::uint32_t f0 = atomicAdd(d_frag_cur, static_cast<std::uint32_t>(n_pieces));
    const std::uint32_t e0 = atomicAdd(d_edge_cur, tot_e);
    if (f0 + static_cast<std::uint32_t>(n_pieces) > max_frags || e0 + tot_e > max_edges) {
        task_out[tid] = GpuArrangeTaskOut{0, 0, 1, 0};
        return;
    }
    std::uint32_t ec = e0;
    for (int pi = 0; pi < n_pieces; ++pi) {
        const std::uint16_t ne = pieces[pi].n;
        out_frags[f0 + pi] = GpuArrangeFragOut{ec, ne, 0};
        for (std::uint16_t k = 0; k < ne; ++k) out_edges[ec + k] = pieces[pi].edge[k];
        ec += ne;
    }
    task_out[tid] = GpuArrangeTaskOut{f0, static_cast<std::uint16_t>(n_pieces), 0, 0};
}

struct ArrPool {
    detail::DevBuf<geom::PlaneD> table_planes;
    detail::DevBuf<GpuPlaneApprox> papprox;
    detail::DevBuf<GpuArrangeTask> tasks;
    detail::DevBuf<std::uint32_t> init_edges;
    detail::DevBuf<GpuCutEntry> cut_entries;
    detail::DevBuf<GpuTriAabb> cut_tri_boxes;
    detail::DevBuf<GpuArrangeTaskOut> task_out;
    detail::DevBuf<GpuArrangeFragOut> out_frags;
    detail::DevBuf<std::uint32_t> out_edges;
    detail::DevBuf<std::uint32_t> cursors;
};

}  // namespace

bool arrange_clip_cut(const GpuArrangeInput& in, GpuArrangeOutput* out) noexcept {
    if (!available() || out == nullptr || in.n_tasks < 512 || in.n_table_planes == 0) return false;
    std::lock_guard<std::mutex> lk(detail::gpu_mutex());
    static ArrPool pool;
    if (!pool.table_planes.ensure(in.n_table_planes) || !pool.papprox.ensure(in.n_table_planes) ||
        !pool.tasks.ensure(in.n_tasks) || !pool.init_edges.ensure(in.n_init_edges + 1) ||
        !pool.cut_entries.ensure(in.n_cut_entries + 1) ||
        !pool.cut_tri_boxes.ensure(in.n_cut_tri_boxes + 1) || !pool.task_out.ensure(in.n_tasks) ||
        !pool.out_frags.ensure(out->max_frags) || !pool.out_edges.ensure(out->max_edges) ||
        !pool.cursors.ensure(2)) {
        return false;
    }

    const bool prof = (std::getenv("KRISITE_GPU_PROFILE") != nullptr);
    const auto t0 = std::chrono::steady_clock::now();
    auto h2d = [](void* dst, const void* src, std::size_t bytes) noexcept -> bool {
        if (bytes == 0) return true;
        return cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice) == cudaSuccess;
    };
    if (!h2d(pool.table_planes.data(), in.table_planes, in.n_table_planes * sizeof(geom::PlaneD)) ||
        !h2d(pool.tasks.data(), in.tasks, in.n_tasks * sizeof(GpuArrangeTask)) ||
        !h2d(pool.init_edges.data(), in.init_edges, in.n_init_edges * sizeof(std::uint32_t)) ||
        !h2d(pool.cut_entries.data(), in.cut_entries, in.n_cut_entries * sizeof(GpuCutEntry)) ||
        !h2d(pool.cut_tri_boxes.data(), in.cut_tri_boxes,
             in.n_cut_tri_boxes * sizeof(GpuTriAabb)) ||
        cudaMemset(pool.cursors.data(), 0, 2 * sizeof(std::uint32_t)) != cudaSuccess) {
        return false;
    }
    const auto t1 = std::chrono::steady_clock::now();

    const std::uint32_t np32 = static_cast<std::uint32_t>(in.n_table_planes);
    const std::uint32_t nt32 = static_cast<std::uint32_t>(in.n_tasks);
    k_plane_approx<<<(np32 + 127) / 128, 128>>>(pool.table_planes.data(), np32,
                                                pool.papprox.data());
    k_arrange_clip_cut<<<(nt32 + 127) / 128, 128>>>(
        pool.table_planes.data(), pool.papprox.data(), pool.tasks.data(), pool.init_edges.data(),
        pool.cut_entries.data(), pool.cut_tri_boxes.data(), nt32, pool.task_out.data(),
        pool.out_frags.data(), out->max_frags, pool.out_edges.data(), out->max_edges,
        pool.cursors.data(), pool.cursors.data() + 1);
    if (cudaDeviceSynchronize() != cudaSuccess) return false;
    const auto t2 = std::chrono::steady_clock::now();

    std::uint32_t h_cur[2] = {0, 0};
    if (cudaMemcpy(h_cur, pool.cursors.data(), 2 * sizeof(std::uint32_t), cudaMemcpyDeviceToHost) !=
        cudaSuccess) {
        return false;
    }
    out->used_frags = (h_cur[0] > out->max_frags) ? out->max_frags : h_cur[0];
    out->used_edges = (h_cur[1] > out->max_edges) ? out->max_edges : h_cur[1];

    if (cudaMemcpy(out->task_out, pool.task_out.data(), in.n_tasks * sizeof(GpuArrangeTaskOut),
                   cudaMemcpyDeviceToHost) != cudaSuccess ||
        (out->used_frags > 0 &&
         cudaMemcpy(out->frags, pool.out_frags.data(), out->used_frags * sizeof(GpuArrangeFragOut),
                    cudaMemcpyDeviceToHost) != cudaSuccess) ||
        (out->used_edges > 0 &&
         cudaMemcpy(out->edges, pool.out_edges.data(), out->used_edges * sizeof(std::uint32_t),
                    cudaMemcpyDeviceToHost) != cudaSuccess)) {
        return false;
    }
    const auto t3 = std::chrono::steady_clock::now();
    if (prof) {
        std::size_t nov = 0;
        for (std::size_t i = 0; i < in.n_tasks; ++i)
            if (out->task_out[i].overflow) ++nov;
        auto dms = [](auto a, auto b) {
            return std::chrono::duration<double, std::milli>(b - a).count();
        };
        std::fprintf(stderr,
                     "  [gpu_arr] tasks=%zu cuts=%zu tbs=%zu frags=%u/%u edges=%u/%u | h2d=%.1fms "
                     "kern=%.1fms d2h=%.1fms | ov=%zu (%.2f%%)\n",
                     in.n_tasks, in.n_cut_entries, in.n_cut_tri_boxes, out->used_frags,
                     out->max_frags, out->used_edges, out->max_edges, dms(t0, t1), dms(t1, t2),
                     dms(t2, t3), nov, 100.0 * nov / in.n_tasks);
    }
    return true;
}

}  // namespace krisite::gpu
