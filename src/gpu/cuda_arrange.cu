#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "krisite/geom/plane.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/gpu/gpu_backend.hpp"

#include "cuda_common.cuh"

namespace krisite::gpu {

namespace {

constexpr int kMaxArrEdges = 12;
constexpr int kMaxArrPieces = 12;
constexpr int kMaxOvRounds = 24;
constexpr double kCutFpEps = 128.0 * 1.1102230246251565e-16;

using GpuPlaneApprox = geom::detail::PlaneApprox;

struct SmallPoly {
    std::uint32_t edge[kMaxArrEdges];
    double vx[kMaxArrEdges];
    double vy[kMaxArrEdges];
    double vz[kMaxArrEdges];
    double verr[kMaxArrEdges];  // max(ex, ey, ez) の保守的誤差上界
    std::uint8_t vfin[kMaxArrEdges];
    std::uint8_t n;
};

struct OvTaskFc {
    std::int64_t min_ce[3];
    std::int64_t max_fl[3];
    std::uint8_t ready;
    std::uint8_t valid;
};

struct OvFrag {
    std::uint32_t tid;
    std::uint32_t ov_idx;
    std::uint32_t next_cut;
    SmallPoly poly;
};

__global__ void k_plane_approx(const geom::PlaneD* __restrict__ planes, std::uint32_t n_planes,
                               GpuPlaneApprox* __restrict__ out) {
    const std::uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_planes) return;
    out[i] = geom::detail::make_plane_approx(planes[i]);
}

__device__ inline void d_make_vert_approx(const geom::PlaneD& sp, const GpuPlaneApprox& spa,
                                          const geom::PlaneD* __restrict__ table,
                                          const GpuPlaneApprox* __restrict__ papprox,
                                          std::uint32_t e_prev, std::uint32_t e_curr, double* ox,
                                          double* oy, double* oz, double* oerr,
                                          std::uint8_t* ofin) noexcept {
    // まず厳密パーマネント誤差上界付き倍精度 Cramer（99% で exact intersect3 を完全回避）
    const geom::detail::ApproxVertErr av =
        geom::detail::intersect3_approx(spa, papprox[e_prev], papprox[e_curr]);
    if (av.ok) {
        *ox = av.x;
        *oy = av.y;
        *oz = av.z;
        double e = av.ex;
        if (av.ey > e) e = av.ey;
        if (av.ez > e) e = av.ez;
        *oerr = e;
        *ofin = 1u;
        return;
    }
    const geom::HPointD h = geom::intersect3(sp, table[e_prev], table[e_curr]);
    const geom::detail::ApproxPt ap = geom::detail::make_approx_pt(h);
    *ox = ap.c[0];
    *oy = ap.c[1];
    *oz = ap.c[2];
    *oerr = 0.0;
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
        const double tol = kCutFpEps * mag + (aqa + aqb + aqc) * p.verr[vi];
        if (isfinite(tol) && fabs(sum) > tol) {
            return (sum > 0.0) ? +1 : -1;
        }
    }
    const int n = p.n;
    const std::uint32_t e_prev = p.edge[(vi + n - 1) % n];
    const std::uint32_t e_curr = p.edge[vi];
    const geom::HPointD h = geom::intersect3(sp, table[e_prev], table[e_curr]);
    return geom::side(table[q_pid], h);
}

__device__ inline int d_clip_poly_side(const geom::PlaneD& sp, const GpuPlaneApprox& spa,
                                       const geom::PlaneD* __restrict__ table,
                                       const GpuPlaneApprox* __restrict__ papprox,
                                       const SmallPoly& src, const int* s, int k,
                                       std::uint32_t q_pid, SmallPoly* dst) noexcept {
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

    d_make_vert_approx(sp, spa, table, papprox, q_pid, dst->edge[0], &dst->vx[0], &dst->vy[0],
                       &dst->vz[0], &dst->verr[0], &dst->vfin[0]);
    for (int j = 1; j < m; ++j) {
        const int oi = orig_idx[j];
        dst->vx[j] = src.vx[oi];
        dst->vy[j] = src.vy[oi];
        dst->vz[j] = src.vz[oi];
        dst->verr[j] = src.verr[oi];
        dst->vfin[j] = src.vfin[oi];
    }
    d_make_vert_approx(sp, spa, table, papprox, dst->edge[m - 1], q_pid, &dst->vx[m], &dst->vy[m],
                       &dst->vz[m], &dst->verr[m], &dst->vfin[m]);
    return 1;
}

__device__ inline int d_clip_task_cell(const GpuArrangeTask& tk, const geom::PlaneD& sp,
                                       const GpuPlaneApprox& spa,
                                       const geom::PlaneD* __restrict__ table,
                                       const GpuPlaneApprox* __restrict__ papprox,
                                       const std::uint32_t* __restrict__ init_edges,
                                       SmallPoly* out_poly) noexcept {
    if (tk.init_edge_count < 3 || tk.init_edge_count > kMaxArrEdges) return -1;
    out_poly->n = tk.init_edge_count;
    for (int i = 0; i < tk.init_edge_count; ++i) {
        out_poly->edge[i] = init_edges[tk.init_edge_begin + i];
    }
    for (int i = 0; i < tk.init_edge_count; ++i) {
        const std::uint32_t ep = out_poly->edge[(i + tk.init_edge_count - 1) % tk.init_edge_count];
        const std::uint32_t ec = out_poly->edge[i];
        d_make_vert_approx(sp, spa, table, papprox, ep, ec, &out_poly->vx[i], &out_poly->vy[i],
                           &out_poly->vz[i], &out_poly->verr[i], &out_poly->vfin[i]);
    }
    for (int ci = 0; ci < tk.cp_count; ++ci) {
        const std::uint32_t cp_pid = tk.cp_id[ci];
        if (cp_pid == tk.support) continue;
        const int keep_dir = ((tk.cp_keep_mask >> ci) & 1u) ? +1 : -1;
        const GpuPlaneApprox qa = papprox[cp_pid];
        const double aqa = fabs(qa.a), aqb = fabs(qa.b), aqc = fabs(qa.c), aqd = fabs(qa.d);

        int s[kMaxArrEdges];
        bool any_pos = false, any_neg = false;
        const int n = out_poly->n;
        for (int i = 0; i < n; ++i) {
            s[i] = d_side_vert(sp, table, cp_pid, qa, aqa, aqb, aqc, aqd, *out_poly, i);
            if (s[i] > 0)
                any_pos = true;
            else if (s[i] < 0)
                any_neg = true;
        }
        if (!any_neg) {
            if (keep_dir < 0) return 0;
            continue;
        }
        if (!any_pos) {
            if (keep_dir > 0) return 0;
            continue;
        }
        SmallPoly clipped;
        const int rc =
            d_clip_poly_side(sp, spa, table, papprox, *out_poly, s, keep_dir, cp_pid, &clipped);
        if (rc <= 0) return rc;
        *out_poly = clipped;
    }
    return 1;
}

__device__ inline bool d_compute_frag_fc(const geom::PlaneD& sp,
                                         const geom::PlaneD* __restrict__ table, const SmallPoly& p,
                                         std::int64_t min_ce[3], std::int64_t max_fl[3]) noexcept {
    const int n0 = p.n;
    for (int i = 0; i < n0; ++i) {
        const std::uint32_t ep = p.edge[(i + n0 - 1) % n0];
        const std::uint32_t ec = p.edge[i];
        const geom::HPointD h = geom::intersect3(sp, table[ep], table[ec]);
        for (int ax = 0; ax < 3; ++ax) {
            std::int64_t fl = 0, cl = 0;
            if (!geom::axis_floor_ceil(h, static_cast<geom::Axis>(ax), fl, cl)) return false;
            if (i == 0 || cl < min_ce[ax]) min_ce[ax] = cl;
            if (i == 0 || fl > max_fl[ax]) max_fl[ax] = fl;
        }
    }
    return true;
}

// ---- Pass 1: 高速単一カーネル（<= 12 断片の通常タスクを 1 パスで完了）--------
__global__ void k_arrange_clip_cut(
    const geom::PlaneD* __restrict__ table, const GpuPlaneApprox* __restrict__ papprox,
    const GpuArrangeTask* __restrict__ tasks, const std::uint32_t* __restrict__ init_edges,
    const GpuCutEntry* __restrict__ cut_entries, const GpuTriAabb* __restrict__ cut_tri_boxes,
    std::uint32_t n_tasks, GpuArrangeTaskOut* __restrict__ task_out,
    GpuArrangeFragOut* __restrict__ out_frags, std::uint32_t max_frags,
    std::uint32_t* __restrict__ out_edges, std::uint32_t max_edges,
    std::uint32_t* __restrict__ d_frag_cur, std::uint32_t* __restrict__ d_edge_cur,
    std::uint32_t* __restrict__ d_ov_tids, std::uint32_t* __restrict__ d_ov_cnt) {
    const std::uint32_t tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= n_tasks) return;

    const GpuArrangeTask tk = tasks[tid];
    const geom::PlaneD sp = table[tk.support];
    const GpuPlaneApprox spa = papprox[tk.support];

    SmallPoly pieces[kMaxArrPieces];
    const int clip_rc = d_clip_task_cell(tk, sp, spa, table, papprox, init_edges, &pieces[0]);
    if (clip_rc < 0) {
        task_out[tid] = GpuArrangeTaskOut{0, 0, 1, 0};
        return;
    }
    if (clip_rc == 0) {
        task_out[tid] = GpuArrangeTaskOut{0, 0, 0, 0};
        return;
    }
    int n_pieces = 1;

    bool fc_ready = false;
    bool have_frag_fc = false;
    std::int64_t frag_min_ce[3] = {0, 0, 0};
    std::int64_t frag_max_fl[3] = {0, 0, 0};

    for (std::uint32_t ci = tk.cut_begin; ci < tk.cut_end; ++ci) {
        const GpuCutEntry ce = cut_entries[ci];
        if (ce.tb_begin < ce.tb_end) {
            if (!fc_ready) {
                fc_ready = true;
                have_frag_fc = d_compute_frag_fc(sp, table, pieces[0], frag_min_ce, frag_max_fl);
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
            const int rpos =
                d_clip_poly_side(sp, spa, table, papprox, pieces[pi], s, +1, q_pid, &pos_p);
            const int rneg =
                d_clip_poly_side(sp, spa, table, papprox, pieces[pi], s, -1, q_pid, &neg_p);
            if (rpos < 0 || rneg < 0) {
                task_out[tid] = GpuArrangeTaskOut{0, 0, 1, 0};
                return;
            }
            if (rpos > 0 && rneg > 0) {
                if (n_pieces + 1 > kMaxArrPieces) {
                    // Pass 2 動的 GPU multicut へ送る（CPU フォールバックさせない）
                    const std::uint32_t oi = atomicAdd(d_ov_cnt, 1u);
                    d_ov_tids[oi] = tid;
                    task_out[tid] = GpuArrangeTaskOut{0, 0, 2, 0};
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

    std::uint32_t tot_e = 0;
    for (int pi = 0; pi < n_pieces; ++pi) tot_e += pieces[pi].n;
    const std::uint32_t f0 = atomicAdd(d_frag_cur, static_cast<std::uint32_t>(n_pieces));
    const std::uint32_t e0 = atomicAdd(d_edge_cur, tot_e);
    if (f0 + static_cast<std::uint32_t>(n_pieces) > max_frags || e0 + tot_e > max_edges) {
        const std::uint32_t oi = atomicAdd(d_ov_cnt, 1u);
        d_ov_tids[oi] = tid;
        task_out[tid] = GpuArrangeTaskOut{0, 0, 2, 0};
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

// ---- Pass 2: 断片並列 動的 GPU multicut（pos → neg DFS 順完全保存）-----------
__global__ void k_ov_init(const geom::PlaneD* __restrict__ table,
                          const GpuPlaneApprox* __restrict__ papprox,
                          const GpuArrangeTask* __restrict__ tasks,
                          const std::uint32_t* __restrict__ init_edges,
                          const std::uint32_t* __restrict__ ov_tids, std::uint32_t n_ov,
                          OvFrag* __restrict__ cur_frags, OvTaskFc* __restrict__ ov_fc,
                          std::uint8_t* __restrict__ ov_fail) {
    const std::uint32_t oi = blockIdx.x * blockDim.x + threadIdx.x;
    if (oi >= n_ov) return;
    const std::uint32_t tid = ov_tids[oi];
    const GpuArrangeTask tk = tasks[tid];
    const geom::PlaneD sp = table[tk.support];
    const GpuPlaneApprox spa = papprox[tk.support];

    OvFrag f{};
    f.tid = tid;
    f.ov_idx = oi;
    f.next_cut = tk.cut_begin;
    const int rc = d_clip_task_cell(tk, sp, spa, table, papprox, init_edges, &f.poly);
    ov_fc[oi].ready = 0;
    ov_fc[oi].valid = 0;
    if (rc < 0) {
        ov_fail[oi] = 1;
        f.next_cut = tk.cut_end;
        f.poly.n = 0;
    } else if (rc == 0) {
        ov_fail[oi] = 0;
        f.next_cut = tk.cut_end;
        f.poly.n = 0;
    } else {
        ov_fail[oi] = 0;
        // 必要なら fc を 1 回だけ事前計算
        bool need_fc = false;
        for (std::uint32_t ci = tk.cut_begin; ci < tk.cut_end; ++ci) {
            // tb check は k_ov_advance 側で参照するためここで全タスク分計算しておく
            need_fc = true;
            break;
        }
        if (need_fc) {
            ov_fc[oi].ready = 1;
            ov_fc[oi].valid =
                d_compute_frag_fc(sp, table, f.poly, ov_fc[oi].min_ce, ov_fc[oi].max_fl) ? 1u : 0u;
        }
    }
    cur_frags[oi] = f;
}

__global__ void k_ov_advance(
    const geom::PlaneD* __restrict__ table, const GpuPlaneApprox* __restrict__ papprox,
    const GpuArrangeTask* __restrict__ tasks, const GpuCutEntry* __restrict__ cut_entries,
    const GpuTriAabb* __restrict__ cut_tri_boxes, const OvTaskFc* __restrict__ ov_fc,
    std::uint8_t* __restrict__ ov_fail, OvFrag* __restrict__ cur_frags, std::uint32_t n_cur,
    OvFrag* __restrict__ split_pos, OvFrag* __restrict__ split_neg,
    std::uint32_t* __restrict__ out_cnt, std::uint32_t* __restrict__ d_active) {
    const std::uint32_t fi = blockIdx.x * blockDim.x + threadIdx.x;
    if (fi >= n_cur) return;

    OvFrag f = cur_frags[fi];
    const std::uint32_t oi = f.ov_idx;
    if (f.poly.n < 3 || ov_fail[oi] != 0) {
        out_cnt[fi] = 0;
        return;
    }
    const GpuArrangeTask tk = tasks[f.tid];
    if (f.next_cut >= tk.cut_end) {
        split_pos[fi] = f;
        out_cnt[fi] = 1;
        return;
    }

    const geom::PlaneD sp = table[tk.support];
    const GpuPlaneApprox spa = papprox[tk.support];
    const OvTaskFc fc = ov_fc[oi];

    for (std::uint32_t ci = f.next_cut; ci < tk.cut_end; ++ci) {
        const GpuCutEntry ce = cut_entries[ci];
        if (ce.tb_begin < ce.tb_end) {
            if (!fc.valid) {
                ov_fail[oi] = 1;
                out_cnt[fi] = 0;
                return;
            }
            bool touches = false;
            for (std::uint32_t ti = ce.tb_begin; ti < ce.tb_end; ++ti) {
                const GpuTriAabb tb = cut_tri_boxes[ti];
                if (!(fc.max_fl[0] < tb.lo[0] || fc.min_ce[0] > tb.hi[0] ||
                      fc.max_fl[1] < tb.lo[1] || fc.min_ce[1] > tb.hi[1] ||
                      fc.max_fl[2] < tb.lo[2] || fc.min_ce[2] > tb.hi[2])) {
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

        const int n = f.poly.n;
        int s[kMaxArrEdges];
        bool any_pos = false, any_neg = false;
        for (int i = 0; i < n; ++i) {
            s[i] = d_side_vert(sp, table, q_pid, qa, aqa, aqb, aqc, aqd, f.poly, i);
            if (s[i] > 0)
                any_pos = true;
            else if (s[i] < 0)
                any_neg = true;
        }
        if (!any_pos || !any_neg) continue;

        SmallPoly pos_p, neg_p;
        const int rpos = d_clip_poly_side(sp, spa, table, papprox, f.poly, s, +1, q_pid, &pos_p);
        const int rneg = d_clip_poly_side(sp, spa, table, papprox, f.poly, s, -1, q_pid, &neg_p);
        if (rpos < 0 || rneg < 0) {
            ov_fail[oi] = 1;
            out_cnt[fi] = 0;
            return;
        }
        if (rpos > 0 && rneg > 0) {
            OvFrag fp = f;
            fp.next_cut = ci + 1;
            fp.poly = pos_p;
            OvFrag fn = f;
            fn.next_cut = ci + 1;
            fn.poly = neg_p;
            split_pos[fi] = fp;
            split_neg[fi] = fn;
            out_cnt[fi] = 2;
            atomicAdd(d_active, 1u);
            return;
        } else if (rpos > 0) {
            f.poly = pos_p;
        } else if (rneg > 0) {
            f.poly = neg_p;
        } else {
            out_cnt[fi] = 0;
            return;
        }
    }
    f.next_cut = tk.cut_end;
    split_pos[fi] = f;
    out_cnt[fi] = 1;
}

__global__ void k_ov_compact(const OvFrag* __restrict__ split_pos,
                             const OvFrag* __restrict__ split_neg,
                             const std::uint32_t* __restrict__ out_cnt,
                             const std::uint32_t* __restrict__ out_off, std::uint32_t n_cur,
                             OvFrag* __restrict__ next_frags) {
    const std::uint32_t fi = blockIdx.x * blockDim.x + threadIdx.x;
    if (fi >= n_cur) return;
    const std::uint32_t c = out_cnt[fi];
    if (c == 0) return;
    const std::uint32_t dst = out_off[fi];
    next_frags[dst] = split_pos[fi];
    if (c == 2) next_frags[dst + 1] = split_neg[fi];
}

struct OvOutMeta {
    std::uint32_t tid;
    std::uint32_t ov_idx;
    std::uint16_t n_edges;
    std::uint16_t _pad;
    std::uint32_t edge[kMaxArrEdges];
};

__global__ void k_ov_pack_out(const OvFrag* __restrict__ frags, std::uint32_t n_frags,
                              OvOutMeta* __restrict__ out) {
    const std::uint32_t fi = blockIdx.x * blockDim.x + threadIdx.x;
    if (fi >= n_frags) return;
    const OvFrag& f = frags[fi];
    OvOutMeta m{};
    m.tid = f.tid;
    m.ov_idx = f.ov_idx;
    m.n_edges = f.poly.n;
    for (int k = 0; k < f.poly.n; ++k) m.edge[k] = f.poly.edge[k];
    out[fi] = m;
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
    detail::DevBuf<std::uint32_t> ov_tids;
    // Pass 2 buffers
    detail::DevBuf<OvTaskFc> ov_fc;
    detail::DevBuf<std::uint8_t> ov_fail;
    detail::DevBuf<OvFrag> ov_buf_a;
    detail::DevBuf<OvFrag> ov_buf_b;
    detail::DevBuf<OvFrag> ov_split_pos;
    detail::DevBuf<OvFrag> ov_split_neg;
    detail::DevBuf<std::uint32_t> ov_cnt;
    detail::DevBuf<std::uint32_t> ov_off;
    detail::DevBuf<OvOutMeta> ov_out;
};

}  // namespace

bool arrange_clip_cut(const GpuArrangeInput& in, GpuArrangeOutput* out) noexcept {
    if (!available() || out == nullptr || in.n_tasks < 512 || in.n_table_planes == 0) return false;
    std::lock_guard<std::mutex> lk(detail::gpu_mutex());
    static ArrPool pool;
    const std::uint32_t p1_max_frags =
        (out->frags_vec != nullptr && out->max_frags == 0)
            ? static_cast<std::uint32_t>(std::max<std::size_t>(in.n_tasks * 4, 4096))
            : out->max_frags;
    const std::uint32_t p1_max_edges =
        (out->edges_vec != nullptr && out->max_edges == 0) ? (p1_max_frags * 5) : out->max_edges;

    if (!pool.table_planes.ensure(in.n_table_planes) || !pool.papprox.ensure(in.n_table_planes) ||
        !pool.tasks.ensure(in.n_tasks) || !pool.init_edges.ensure(in.n_init_edges + 1) ||
        !pool.cut_entries.ensure(in.n_cut_entries + 1) ||
        !pool.cut_tri_boxes.ensure(in.n_cut_tri_boxes + 1) || !pool.task_out.ensure(in.n_tasks) ||
        !pool.out_frags.ensure(p1_max_frags) || !pool.out_edges.ensure(p1_max_edges) ||
        !pool.cursors.ensure(4) || !pool.ov_tids.ensure(in.n_tasks)) {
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
        cudaMemset(pool.cursors.data(), 0, 4 * sizeof(std::uint32_t)) != cudaSuccess) {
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
        pool.out_frags.data(), p1_max_frags, pool.out_edges.data(), p1_max_edges,
        pool.cursors.data(), pool.cursors.data() + 1, pool.ov_tids.data(), pool.cursors.data() + 2);
    if (cudaDeviceSynchronize() != cudaSuccess) return false;
    const auto t2 = std::chrono::steady_clock::now();

    std::uint32_t h_cur[4] = {0, 0, 0, 0};
    if (cudaMemcpy(h_cur, pool.cursors.data(), 4 * sizeof(std::uint32_t), cudaMemcpyDeviceToHost) !=
        cudaSuccess) {
        return false;
    }
    std::uint32_t p1_frags = (h_cur[0] > p1_max_frags) ? p1_max_frags : h_cur[0];
    std::uint32_t p1_edges = (h_cur[1] > p1_max_edges) ? p1_max_edges : h_cur[1];
    const std::uint32_t n_ov = h_cur[2];

    if (cudaMemcpy(out->task_out, pool.task_out.data(), in.n_tasks * sizeof(GpuArrangeTaskOut),
                   cudaMemcpyDeviceToHost) != cudaSuccess) {
        return false;
    }
    if (out->frags_vec != nullptr && out->edges_vec != nullptr) {
        out->frags_vec->resize(p1_frags);
        out->edges_vec->resize(p1_edges);
        if ((p1_frags > 0 && cudaMemcpy(out->frags_vec->data(), pool.out_frags.data(),
                                        p1_frags * sizeof(GpuArrangeFragOut),
                                        cudaMemcpyDeviceToHost) != cudaSuccess) ||
            (p1_edges > 0 &&
             cudaMemcpy(out->edges_vec->data(), pool.out_edges.data(),
                        p1_edges * sizeof(std::uint32_t), cudaMemcpyDeviceToHost) != cudaSuccess)) {
            return false;
        }
    } else {
        if ((p1_frags > 0 &&
             cudaMemcpy(out->frags, pool.out_frags.data(), p1_frags * sizeof(GpuArrangeFragOut),
                        cudaMemcpyDeviceToHost) != cudaSuccess) ||
            (p1_edges > 0 &&
             cudaMemcpy(out->edges, pool.out_edges.data(), p1_edges * sizeof(std::uint32_t),
                        cudaMemcpyDeviceToHost) != cudaSuccess)) {
            return false;
        }
    }
    out->used_frags = p1_frags;
    out->used_edges = p1_edges;

    // ---- Pass 2: 動的 GPU multicut（超過タスクが存在するときのみ実行）----------
    const auto t_p2_0 = std::chrono::steady_clock::now();
    std::size_t p2_rounds = 0;
    std::uint32_t p2_final_frags = 0;
    if (n_ov > 0 && out->frags_vec != nullptr && out->edges_vec != nullptr) {
        bool p2_ok = pool.ov_fc.ensure(n_ov) && pool.ov_fail.ensure(n_ov) &&
                     pool.ov_buf_a.ensure(n_ov) && pool.ov_buf_b.ensure(n_ov);
        std::vector<std::uint32_t> h_ov_tids(n_ov);
        if (p2_ok && cudaMemcpy(h_ov_tids.data(), pool.ov_tids.data(), n_ov * sizeof(std::uint32_t),
                                cudaMemcpyDeviceToHost) != cudaSuccess) {
            p2_ok = false;
        }
        if (p2_ok) {
            k_ov_init<<<(n_ov + 127) / 128, 128>>>(pool.table_planes.data(), pool.papprox.data(),
                                                   pool.tasks.data(), pool.init_edges.data(),
                                                   pool.ov_tids.data(), n_ov, pool.ov_buf_a.data(),
                                                   pool.ov_fc.data(), pool.ov_fail.data());
            if (cudaDeviceSynchronize() != cudaSuccess) p2_ok = false;
        }

        std::uint32_t n_cur = n_ov;
        bool use_a = true;
        bool finished_all = false;
        std::vector<std::uint32_t> h_cnt, h_off;
        for (int rd = 0; p2_ok && rd < kMaxOvRounds && n_cur > 0; ++rd) {
            ++p2_rounds;
            if (!pool.ov_split_pos.ensure(n_cur) || !pool.ov_split_neg.ensure(n_cur) ||
                !pool.ov_cnt.ensure(n_cur) || !pool.ov_off.ensure(n_cur + 1) ||
                cudaMemset(pool.cursors.data() + 3, 0, sizeof(std::uint32_t)) != cudaSuccess) {
                p2_ok = false;
                break;
            }
            OvFrag* cur_ptr = use_a ? pool.ov_buf_a.data() : pool.ov_buf_b.data();
            k_ov_advance<<<(n_cur + 127) / 128, 128>>>(
                pool.table_planes.data(), pool.papprox.data(), pool.tasks.data(),
                pool.cut_entries.data(), pool.cut_tri_boxes.data(), pool.ov_fc.data(),
                pool.ov_fail.data(), cur_ptr, n_cur, pool.ov_split_pos.data(),
                pool.ov_split_neg.data(), pool.ov_cnt.data(), pool.cursors.data() + 3);
            std::uint32_t h_active = 0;
            h_cnt.resize(n_cur);
            if (cudaMemcpy(&h_active, pool.cursors.data() + 3, sizeof(std::uint32_t),
                           cudaMemcpyDeviceToHost) != cudaSuccess ||
                cudaMemcpy(h_cnt.data(), pool.ov_cnt.data(), n_cur * sizeof(std::uint32_t),
                           cudaMemcpyDeviceToHost) != cudaSuccess) {
                p2_ok = false;
                break;
            }
            h_off.resize(n_cur + 1);
            std::uint32_t sum = 0;
            for (std::uint32_t i = 0; i < n_cur; ++i) {
                h_off[i] = sum;
                sum += h_cnt[i];
            }
            h_off[n_cur] = sum;
            if (sum > 4000000u) {  // 安全上限（4M 断片超なら CPU へ）
                p2_ok = false;
                break;
            }
            if (sum > 0) {
                auto& dst_buf = use_a ? pool.ov_buf_b : pool.ov_buf_a;
                if (!dst_buf.ensure(sum) || cudaMemcpy(pool.ov_off.data(), h_off.data(),
                                                       (n_cur + 1) * sizeof(std::uint32_t),
                                                       cudaMemcpyHostToDevice) != cudaSuccess) {
                    p2_ok = false;
                    break;
                }
                k_ov_compact<<<(n_cur + 127) / 128, 128>>>(
                    pool.ov_split_pos.data(), pool.ov_split_neg.data(), pool.ov_cnt.data(),
                    pool.ov_off.data(), n_cur, dst_buf.data());
                if (cudaDeviceSynchronize() != cudaSuccess) {
                    p2_ok = false;
                    break;
                }
            }
            n_cur = sum;
            use_a = !use_a;
            if (h_active == 0) {
                finished_all = true;
                break;
            }
        }

        if (p2_ok && finished_all) {
            std::vector<std::uint8_t> h_fail(n_ov, 1);
            if (cudaMemcpy(h_fail.data(), pool.ov_fail.data(), n_ov, cudaMemcpyDeviceToHost) ==
                cudaSuccess) {
                // 全オーバーフロータスクを一旦 0 断片で初期化（fail=1 は CPU フォールバックへ）
                for (std::uint32_t oi = 0; oi < n_ov; ++oi) {
                    const std::uint32_t tid = h_ov_tids[oi];
                    out->task_out[tid] =
                        GpuArrangeTaskOut{0, 0, h_fail[oi] ? std::uint8_t{1} : std::uint8_t{0}, 0};
                }
                if (n_cur > 0 && pool.ov_out.ensure(n_cur)) {
                    OvFrag* fin_ptr = use_a ? pool.ov_buf_a.data() : pool.ov_buf_b.data();
                    k_ov_pack_out<<<(n_cur + 127) / 128, 128>>>(fin_ptr, n_cur, pool.ov_out.data());
                    std::vector<OvOutMeta> h_meta(n_cur);
                    if (cudaMemcpy(h_meta.data(), pool.ov_out.data(), n_cur * sizeof(OvOutMeta),
                                   cudaMemcpyDeviceToHost) == cudaSuccess) {
                        p2_final_frags = n_cur;
                        std::size_t add_e = 0;
                        for (std::uint32_t i = 0; i < n_cur; ++i) {
                            if (h_fail[h_meta[i].ov_idx] == 0) add_e += h_meta[i].n_edges;
                        }
                        out->frags_vec->reserve(out->frags_vec->size() + n_cur);
                        out->edges_vec->reserve(out->edges_vec->size() + add_e);
                        for (std::uint32_t i = 0; i < n_cur;) {
                            const std::uint32_t oi = h_meta[i].ov_idx;
                            const std::uint32_t tid = h_meta[i].tid;
                            std::uint32_t j = i + 1;
                            while (j < n_cur && h_meta[j].ov_idx == oi) ++j;
                            const std::uint32_t cnt = j - i;
                            if (h_fail[oi] == 0 && cnt <= 65535u) {
                                const auto fbeg =
                                    static_cast<std::uint32_t>(out->frags_vec->size());
                                for (std::uint32_t k = i; k < j; ++k) {
                                    const auto ebeg =
                                        static_cast<std::uint32_t>(out->edges_vec->size());
                                    const std::uint16_t ne = h_meta[k].n_edges;
                                    out->frags_vec->push_back(GpuArrangeFragOut{ebeg, ne, 0});
                                    for (std::uint16_t e = 0; e < ne; ++e) {
                                        out->edges_vec->push_back(h_meta[k].edge[e]);
                                    }
                                }
                                out->task_out[tid] =
                                    GpuArrangeTaskOut{fbeg, static_cast<std::uint16_t>(cnt), 0, 0};
                            } else {
                                out->task_out[tid] = GpuArrangeTaskOut{0, 0, 1, 0};
                            }
                            i = j;
                        }
                        out->used_frags = static_cast<std::uint32_t>(out->frags_vec->size());
                        out->used_edges = static_cast<std::uint32_t>(out->edges_vec->size());
                    }
                }
            }
        } else {
            // Pass 2 未完時は overflow=2 → 1 (CPU フォールバック) へ安全変換
            for (std::uint32_t oi = 0; oi < n_ov; ++oi) {
                out->task_out[h_ov_tids[oi]].overflow = 1;
            }
        }
    } else if (n_ov > 0) {
        for (std::size_t i = 0; i < in.n_tasks; ++i) {
            if (out->task_out[i].overflow == 2) out->task_out[i].overflow = 1;
        }
    }
    const auto t3 = std::chrono::steady_clock::now();

    if (prof) {
        std::size_t rem_ov = 0;
        for (std::size_t i = 0; i < in.n_tasks; ++i)
            if (out->task_out[i].overflow) ++rem_ov;
        auto dms = [](auto a, auto b) {
            return std::chrono::duration<double, std::milli>(b - a).count();
        };
        std::fprintf(stderr,
                     "  [gpu_arr] tasks=%zu cuts=%zu frags=%u edges=%u | h2d=%.1fms p1=%.1fms "
                     "p2=%.1fms(ov=%u->%zu rds=%zu p2f=%u) | fb=%.2f%%\n",
                     in.n_tasks, in.n_cut_entries, out->used_frags, out->used_edges, dms(t0, t1),
                     dms(t1, t2), dms(t_p2_0, t3), n_ov, rem_ov, p2_rounds, p2_final_frags,
                     100.0 * rem_ov / in.n_tasks);
    }
    return true;
}

}  // namespace krisite::gpu
