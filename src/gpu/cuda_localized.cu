// Krisite — Step 3 VRAM 常駐型ローカライズド厳密ブール演算 CUDA カーネル
//
// 1. `localized_upload_scene`: 多ソース頂点・三角形・厳密平面・AABB・フラット BVH を 1 回だけ
//    VRAM の再利用バッファへ転送する（以後の 3 カーネルで再転送ゼロ）。
// 2. `k_loc_collide_count` / `k_loc_collide_write`: CPU と 100% 同一の `KRISITE_HD`
//    `tri_tri_intersect_closed` / `tri_tri_self_intersect_ptr` による 2 パス動的出力。
// 3. `k_loc_edge_isolated`: 定理 1（Lemma 1c 2D Wedge + Lemma 1d Plücker orient3d）を
//    VRAM 常駐 BVH 上で 1 辺 1 スレッド並列実行（Torus100K で ~150K 辺を数 ms で完了）。
// 4. `k_loc_classify_rays`: VRAM 常駐 BVH 上での厳密 SoS `winding_split`（axis_floor_ceil
//    保守枝刈り + orient2d_h_approx + side_approx + sheet_edge_max_j）。
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "krisite/csg/tri_tri_exact.hpp"
#include "krisite/geom/plane.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/gpu/gpu_backend.hpp"

#include "cuda_common.cuh"

namespace krisite::gpu {

namespace {

constexpr std::uint32_t kBvhLeaf = 0xFFFFFFFFu;

struct LocalizedSceneState {
    bool valid = false;
    std::uint32_t n_src = 0;
    std::size_t n_verts = 0;
    std::size_t n_tris = 0;
    std::size_t n_nodes = 0;
    std::size_t n_order = 0;

    std::vector<std::uint32_t> h_vert_off;
    std::vector<std::uint32_t> h_tri_off;
    std::vector<std::uint32_t> h_node_off;
    std::vector<std::uint32_t> h_order_off;

    detail::DevBuf<std::uint32_t> d_vert_off;
    detail::DevBuf<std::uint32_t> d_tri_off;
    detail::DevBuf<std::uint32_t> d_node_off;
    detail::DevBuf<std::uint32_t> d_order_off;
    detail::DevBuf<std::uint8_t> d_nsi;

    detail::DevBuf<geom::IPoint> d_verts;
    detail::DevBuf<mesh::Tri> d_tris;
    detail::DevBuf<geom::PlaneD> d_planes;
    detail::DevBuf<geom::detail::PlaneApprox> d_papprox;
    detail::DevBuf<std::uint8_t> d_degen;
    detail::DevBuf<GpuTriAabb> d_aabbs;
    detail::DevBuf<GpuBvhNode> d_nodes;
    detail::DevBuf<std::uint32_t> d_order;

    // 衝突 2 パス用ワークスペース
    detail::DevBuf<std::uint32_t> d_hit_cnt;
    detail::DevBuf<std::uint32_t> d_hit_off;
    detail::DevBuf<GpuColliderHit> d_hits;

    // 孤立辺チェック用ワークスペース
    detail::DevBuf<GpuIsoEdge> d_iso_edges;
    detail::DevBuf<std::uint8_t> d_iso_ok;

    // レイキャスト一括分類用ワークスペース
    detail::DevBuf<GpuRayQuery> d_queries;
    detail::DevBuf<std::int32_t> d_wf;
    detail::DevBuf<std::int32_t> d_wb;
};

LocalizedSceneState& loc_state() noexcept {
    static LocalizedSceneState st;
    return st;
}

__device__ inline bool d_aabb_overlap(const GpuTriAabb& a, const GpuTriAabb& b) noexcept {
    return !(a.hi[0] < b.lo[0] || b.hi[0] < a.lo[0] || a.hi[1] < b.lo[1] || b.hi[1] < a.lo[1] ||
             a.hi[2] < b.lo[2] || b.hi[2] < a.lo[2]);
}

__device__ inline bool d_node_overlap(const GpuBvhNode& nd, const GpuTriAabb& q) noexcept {
    return !(nd.hi[0] < q.lo[0] || q.hi[0] < nd.lo[0] || nd.hi[1] < q.lo[1] || q.hi[1] < nd.lo[1] ||
             nd.hi[2] < q.lo[2] || q.hi[2] < nd.lo[2]);
}

__device__ inline std::uint32_t d_find_src(std::uint32_t gti, const std::uint32_t* tri_off,
                                           std::uint32_t n_src) noexcept {
    std::uint32_t s = 0;
    while (s + 1 < n_src && gti >= tri_off[s + 1]) ++s;
    return s;
}

template <bool WriteMode>
__device__ inline void d_collide_triangle(
    std::uint32_t gti, std::uint32_t n_src, const std::uint32_t* __restrict__ vert_off,
    const std::uint32_t* __restrict__ tri_off, const std::uint32_t* __restrict__ node_off,
    const std::uint32_t* __restrict__ order_off, const std::uint8_t* __restrict__ nsi,
    const geom::IPoint* __restrict__ verts, const mesh::Tri* __restrict__ tris,
    const geom::PlaneD* __restrict__ planes, const geom::detail::PlaneApprox* __restrict__ papprox,
    const std::uint8_t* __restrict__ degen, const GpuTriAabb* __restrict__ aabbs,
    const GpuBvhNode* __restrict__ nodes, const std::uint32_t* __restrict__ order,
    std::uint32_t* __restrict__ out_cnt, const std::uint32_t* __restrict__ hit_off,
    GpuColliderHit* __restrict__ out_hits) noexcept {
    if (degen[gti] != 0) {
        if constexpr (!WriteMode) out_cnt[gti] = 0;
        return;
    }
    const std::uint32_t s = d_find_src(gti, tri_off, n_src);
    const std::uint32_t ti = gti - tri_off[s];
    const geom::IPoint* const vA = verts + vert_off[s];
    const mesh::Tri tA = tris[gti];
    const geom::IPoint a[3] = {vA[tA[0]], vA[tA[1]], vA[tA[2]]};
    const geom::PlaneD plA = planes[gti];
    const geom::detail::PlaneApprox apA = papprox[gti];
    const GpuTriAabb boxA = aabbs[gti];

    std::uint32_t count = 0;
    std::uint32_t wpos = 0;
    if constexpr (WriteMode) {
        wpos = hit_off[gti];
        if (wpos == hit_off[gti + 1]) return;
    }

    std::uint32_t stk[64];

    // 1. 異ソースとの厳密閉交差
    for (std::uint32_t s2 = 0; s2 < n_src; ++s2) {
        if (s2 == s) continue;
        const std::uint32_t nb2 = node_off[s2];
        const std::uint32_t ne2 = node_off[s2 + 1];
        if (nb2 == ne2) continue;
        const GpuBvhNode* const bnodes = nodes + nb2;
        const std::uint32_t* const border = order + order_off[s2];
        const std::uint32_t tb2 = tri_off[s2];
        const geom::IPoint* const vB = verts + vert_off[s2];
        if (!d_node_overlap(bnodes[0], boxA)) continue;

        int top = 0;
        stk[top++] = 0;
        while (top > 0) {
            const GpuBvhNode nd = bnodes[stk[--top]];
            if (nd.left == kBvhLeaf) {
                for (std::uint32_t k = nd.begin; k < nd.end; ++k) {
                    const std::uint32_t tj = border[k];
                    const std::uint32_t gtj = tb2 + tj;
                    if (degen[gtj] != 0) continue;
                    if (!d_aabb_overlap(aabbs[gtj], boxA)) continue;
                    const mesh::Tri tB = tris[gtj];
                    const geom::IPoint b[3] = {vB[tB[0]], vB[tB[1]], vB[tB[2]]};
                    const csg::detail::TriTriRel rel = csg::detail::tri_tri_intersect_closed(
                        a, plA, apA, b, planes[gtj], papprox[gtj]);
                    if (rel != csg::detail::TriTriRel::Disjoint) {
                        if constexpr (WriteMode) {
                            out_hits[wpos++] =
                                GpuColliderHit{s2, tj, static_cast<std::uint8_t>(rel), {0, 0, 0}};
                        } else {
                            ++count;
                        }
                    }
                }
            } else {
                if (d_node_overlap(bnodes[nd.right], boxA)) stk[top++] = nd.right;
                if (d_node_overlap(bnodes[nd.left], boxA)) stk[top++] = nd.left;
            }
        }
    }

    // 2. 同一ソース自己交差（nsi[s] == 0 のとき）
    if (nsi[s] == 0) {
        const std::uint32_t nb = node_off[s];
        const std::uint32_t ne = node_off[s + 1];
        if (nb < ne) {
            const GpuBvhNode* const bnodes = nodes + nb;
            const std::uint32_t* const border = order + order_off[s];
            const std::uint32_t tb = tri_off[s];
            if (d_node_overlap(bnodes[0], boxA)) {
                int top = 0;
                stk[top++] = 0;
                while (top > 0) {
                    const GpuBvhNode nd = bnodes[stk[--top]];
                    if (nd.left == kBvhLeaf) {
                        for (std::uint32_t k = nd.begin; k < nd.end; ++k) {
                            const std::uint32_t tj = border[k];
                            if (tj == ti) continue;
                            const std::uint32_t gtj = tb + tj;
                            if (degen[gtj] != 0) continue;
                            if (!d_aabb_overlap(aabbs[gtj], boxA)) continue;
                            const csg::detail::TriTriRel rel =
                                csg::detail::tri_tri_self_intersect_ptr(tA, tris[gtj], vA, plA, apA,
                                                                        planes[gtj], papprox[gtj]);
                            if (rel != csg::detail::TriTriRel::Disjoint) {
                                if constexpr (WriteMode) {
                                    out_hits[wpos++] = GpuColliderHit{
                                        s, tj, static_cast<std::uint8_t>(rel), {0, 0, 0}};
                                } else {
                                    ++count;
                                }
                            }
                        }
                    } else {
                        if (d_node_overlap(bnodes[nd.right], boxA)) stk[top++] = nd.right;
                        if (d_node_overlap(bnodes[nd.left], boxA)) stk[top++] = nd.left;
                    }
                }
            }
        }
    }

    if constexpr (!WriteMode) {
        out_cnt[gti] = count;
    }
}

__global__ void k_loc_collide_count(
    std::uint32_t n_tris, std::uint32_t n_src, const std::uint32_t* __restrict__ vert_off,
    const std::uint32_t* __restrict__ tri_off, const std::uint32_t* __restrict__ node_off,
    const std::uint32_t* __restrict__ order_off, const std::uint8_t* __restrict__ nsi,
    const geom::IPoint* __restrict__ verts, const mesh::Tri* __restrict__ tris,
    const geom::PlaneD* __restrict__ planes, const geom::detail::PlaneApprox* __restrict__ papprox,
    const std::uint8_t* __restrict__ degen, const GpuTriAabb* __restrict__ aabbs,
    const GpuBvhNode* __restrict__ nodes, const std::uint32_t* __restrict__ order,
    std::uint32_t* __restrict__ out_cnt) {
    const std::uint32_t gti = blockIdx.x * blockDim.x + threadIdx.x;
    if (gti >= n_tris) return;
    d_collide_triangle<false>(gti, n_src, vert_off, tri_off, node_off, order_off, nsi, verts, tris,
                              planes, papprox, degen, aabbs, nodes, order, out_cnt, nullptr,
                              nullptr);
}

__global__ void k_loc_collide_write(
    std::uint32_t n_tris, std::uint32_t n_src, const std::uint32_t* __restrict__ vert_off,
    const std::uint32_t* __restrict__ tri_off, const std::uint32_t* __restrict__ node_off,
    const std::uint32_t* __restrict__ order_off, const std::uint8_t* __restrict__ nsi,
    const geom::IPoint* __restrict__ verts, const mesh::Tri* __restrict__ tris,
    const geom::PlaneD* __restrict__ planes, const geom::detail::PlaneApprox* __restrict__ papprox,
    const std::uint8_t* __restrict__ degen, const GpuTriAabb* __restrict__ aabbs,
    const GpuBvhNode* __restrict__ nodes, const std::uint32_t* __restrict__ order,
    const std::uint32_t* __restrict__ hit_off, GpuColliderHit* __restrict__ out_hits) {
    const std::uint32_t gti = blockIdx.x * blockDim.x + threadIdx.x;
    if (gti >= n_tris) return;
    d_collide_triangle<true>(gti, n_src, vert_off, tri_off, node_off, order_off, nsi, verts, tris,
                             planes, papprox, degen, aabbs, nodes, order, nullptr, hit_off,
                             out_hits);
}

// 定理 1（Lemma 1c 2D Wedge + Lemma 1d Plücker orient3d Miss）の VRAM 常駐 BVH 版
__global__ void k_loc_edge_isolated(
    std::uint32_t n_edges, const GpuIsoEdge* __restrict__ edges,
    const geom::IPoint* __restrict__ verts, const mesh::Tri* __restrict__ tris,
    const geom::PlaneD* __restrict__ planes, const geom::detail::PlaneApprox* __restrict__ papprox,
    const std::uint8_t* __restrict__ degen, const GpuTriAabb* __restrict__ aabbs,
    const GpuBvhNode* __restrict__ nodes, std::uint32_t n_nodes,
    const std::uint32_t* __restrict__ order, std::uint8_t* __restrict__ out_ok) {
    const std::uint32_t eid = blockIdx.x * blockDim.x + threadIdx.x;
    if (eid >= n_edges) return;
    if (n_nodes == 0) {
        out_ok[eid] = 0;
        return;
    }
    const GpuIsoEdge e = edges[eid];
    const geom::IPoint pu = verts[e.u];
    const geom::IPoint pv = verts[e.v];
    GpuTriAabb eb;
    eb.lo[0] = (pu.x < pv.x) ? pu.x : pv.x;
    eb.hi[0] = (pu.x > pv.x) ? pu.x : pv.x;
    eb.lo[1] = (pu.y < pv.y) ? pu.y : pv.y;
    eb.hi[1] = (pu.y > pv.y) ? pu.y : pv.y;
    eb.lo[2] = (pu.z < pv.z) ? pu.z : pv.z;
    eb.hi[2] = (pu.z > pv.z) ? pu.z : pv.z;

    if (!d_node_overlap(nodes[0], eb)) {
        out_ok[eid] = 1;
        return;
    }

    std::uint32_t stk[64];
    int top = 0;
    stk[top++] = 0;
    while (top > 0) {
        const GpuBvhNode nd = nodes[stk[--top]];
        if (nd.left == kBvhLeaf) {
            for (std::uint32_t k = nd.begin; k < nd.end; ++k) {
                const std::uint32_t t3 = order[k];
                if (t3 == e.t1 || t3 == e.t2) continue;
                if (!d_aabb_overlap(aabbs[t3], eb)) continue;
                const mesh::Tri tr = tris[t3];
                const bool hu = (tr[0] == e.u || tr[1] == e.u || tr[2] == e.u);
                const bool hv = (tr[0] == e.v || tr[1] == e.v || tr[2] == e.v);
                if (degen[t3] != 0) {
                    out_ok[eid] = 0;
                    return;
                }
                if (hu && hv) {
                    out_ok[eid] = 0;
                    return;
                }
                const geom::detail::PlaneApprox pa = papprox[t3];
                if (!hu && !hv) {
                    const int su = csg::detail::side_fast(planes[t3], pa, pu);
                    const int sv = csg::detail::side_fast(planes[t3], pa, pv);
                    if (su != 0 && su == sv) continue;
                    if (su != 0 && sv != 0) {
                        const geom::IPoint a = verts[tr[0]];
                        const geom::IPoint b = verts[tr[1]];
                        const geom::IPoint c = verts[tr[2]];
                        const int o0 = geom::orient3d(pu, pv, a, b);
                        const int o1 = geom::orient3d(pu, pv, b, c);
                        const int o2 = geom::orient3d(pu, pv, c, a);
                        const bool has_pos = (o0 > 0 || o1 > 0 || o2 > 0);
                        const bool has_neg = (o0 < 0 || o1 < 0 || o2 < 0);
                        if (has_pos && has_neg) continue;
                    }
                    out_ok[eid] = 0;
                    return;
                }
                const geom::IPoint other = hu ? pv : pu;
                if (csg::detail::side_fast(planes[t3], pa, other) == 0) {
                    const std::uint32_t piv_id = hu ? e.u : e.v;
                    const geom::IPoint piv = hu ? pu : pv;
                    geom::IPoint p{}, q{};
                    if (tr[0] == piv_id) {
                        p = verts[tr[1]];
                        q = verts[tr[2]];
                    } else if (tr[1] == piv_id) {
                        p = verts[tr[2]];
                        q = verts[tr[0]];
                    } else {
                        p = verts[tr[0]];
                        q = verts[tr[1]];
                    }
                    const double ax0 = fabs(pa.a), ax1 = fabs(pa.b), ax2 = fabs(pa.c);
                    const geom::Axis proj = (ax0 >= ax1 && ax0 >= ax2)   ? geom::Axis::X
                                            : (ax1 >= ax0 && ax1 >= ax2) ? geom::Axis::Y
                                                                         : geom::Axis::Z;
                    const int s_tri = geom::orient2d(piv, p, q, proj);
                    if (s_tri == 0) {
                        out_ok[eid] = 0;
                        return;
                    }
                    const int s1 = geom::orient2d(piv, p, other, proj) * s_tri;
                    const int s2 = geom::orient2d(piv, other, q, proj) * s_tri;
                    if (s1 >= 0 && s2 >= 0) {
                        out_ok[eid] = 0;
                        return;
                    }
                }
            }
        } else {
            if (d_node_overlap(nodes[nd.left], eb)) stk[top++] = nd.left;
            if (d_node_overlap(nodes[nd.right], eb)) stk[top++] = nd.right;
        }
    }
    out_ok[eid] = 1;
}

// ---- Kernel 3: VRAM 常駐 BVH 上での厳密 SoS `winding_split` -----------------

__device__ inline std::int32_t d_loc_comp(const geom::IPoint& p, geom::Axis a) noexcept {
    return (a == geom::Axis::X) ? p.x : (a == geom::Axis::Y) ? p.y : p.z;
}

__device__ inline geom::Axis d_loc_proj_u(geom::Axis along) noexcept {
    return (along == geom::Axis::X)   ? geom::Axis::Y
           : (along == geom::Axis::Y) ? geom::Axis::Z
                                      : geom::Axis::X;
}

__device__ inline geom::Axis d_loc_proj_v(geom::Axis along) noexcept {
    return (along == geom::Axis::X)   ? geom::Axis::Z
           : (along == geom::Axis::Y) ? geom::Axis::X
                                      : geom::Axis::Y;
}

__device__ inline int d_loc_normal_sign(const geom::PlaneD& pl, geom::Axis along) noexcept {
    return (along == geom::Axis::X)   ? arith::sign(pl.a)
           : (along == geom::Axis::Y) ? arith::sign(pl.b)
                                      : arith::sign(pl.c);
}

__device__ inline int d_loc_perturbed_orient(int raw, const geom::IPoint& a, const geom::IPoint& b,
                                             geom::Axis along) noexcept {
    if (raw != 0) return raw;
    const geom::Axis u = d_loc_proj_u(along), v = d_loc_proj_v(along);
    if (d_loc_comp(b, v) != d_loc_comp(a, v)) return (d_loc_comp(a, v) > d_loc_comp(b, v)) ? 1 : -1;
    if (d_loc_comp(b, u) != d_loc_comp(a, u)) return (d_loc_comp(b, u) > d_loc_comp(a, u)) ? 1 : -1;
    return 0;
}

__device__ inline bool d_ray_hits_box(const GpuBvhNode& nd, int ai, int ui, int vi,
                                      std::int64_t ce_a, std::int64_t fl_u, std::int64_t ce_u,
                                      std::int64_t fl_v, std::int64_t ce_v) noexcept {
    if (ce_a > static_cast<std::int64_t>(nd.hi[ai]) ||
        fl_u < static_cast<std::int64_t>(nd.lo[ui]) ||
        ce_u > static_cast<std::int64_t>(nd.hi[ui]) ||
        fl_v < static_cast<std::int64_t>(nd.lo[vi]) ||
        ce_v > static_cast<std::int64_t>(nd.hi[vi])) {
        return false;
    }
    return true;
}

__device__ inline bool d_ray_hits_tri_box(const GpuTriAabb& bx, int ai, int ui, int vi,
                                          std::int64_t ce_a, std::int64_t fl_u, std::int64_t ce_u,
                                          std::int64_t fl_v, std::int64_t ce_v) noexcept {
    if (ce_a > static_cast<std::int64_t>(bx.hi[ai]) ||
        fl_u < static_cast<std::int64_t>(bx.lo[ui]) ||
        ce_u > static_cast<std::int64_t>(bx.hi[ui]) ||
        fl_v < static_cast<std::int64_t>(bx.lo[vi]) ||
        ce_v > static_cast<std::int64_t>(bx.hi[vi])) {
        return false;
    }
    return true;
}

__global__ void k_loc_classify_rays(
    std::uint32_t n_queries, std::uint32_t n_src, const GpuRayQuery* __restrict__ queries,
    const std::uint32_t* __restrict__ vert_off, const std::uint32_t* __restrict__ tri_off,
    const std::uint32_t* __restrict__ node_off, const std::uint32_t* __restrict__ order_off,
    const geom::IPoint* __restrict__ all_verts, const mesh::Tri* __restrict__ all_tris,
    const geom::PlaneD* __restrict__ all_planes, const std::uint8_t* __restrict__ all_degen,
    const GpuTriAabb* __restrict__ all_aabbs, const GpuBvhNode* __restrict__ all_nodes,
    const std::uint32_t* __restrict__ all_order, std::int32_t* __restrict__ out_wf,
    std::int32_t* __restrict__ out_wb) {
    const std::uint64_t tid = static_cast<std::uint64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    const std::uint64_t total = static_cast<std::uint64_t>(n_queries) * n_src;
    if (tid >= total) return;

    const std::uint32_t qi = static_cast<std::uint32_t>(tid / n_src);
    const std::uint32_t s = static_cast<std::uint32_t>(tid % n_src);

    const std::uint32_t nb = node_off[s];
    const std::uint32_t ne = node_off[s + 1];
    if (nb == ne) {
        out_wf[tid] = 0;
        out_wb[tid] = 0;
        return;
    }

    const geom::HPointD p = queries[qi].pt;
    const geom::PlaneD ref = queries[qi].ref;
    const geom::Axis along = (arith::sign(ref.a) != 0)   ? geom::Axis::X
                             : (arith::sign(ref.b) != 0) ? geom::Axis::Y
                                                         : geom::Axis::Z;
    const int ai = static_cast<int>(along);
    const int ui = static_cast<int>(d_loc_proj_u(along));
    const int vi = static_cast<int>(d_loc_proj_v(along));

    std::int64_t p_fl[3] = {0, 0, 0}, p_ce[3] = {0, 0, 0};
    const bool have_fc = geom::axis_floor_ceil(p, geom::Axis::X, p_fl[0], p_ce[0]) &&
                         geom::axis_floor_ceil(p, geom::Axis::Y, p_fl[1], p_ce[1]) &&
                         geom::axis_floor_ceil(p, geom::Axis::Z, p_fl[2], p_ce[2]);
    const double pd[4] = {geom::detail::to_double_approx(p.x), geom::detail::to_double_approx(p.y),
                          geom::detail::to_double_approx(p.z), geom::detail::to_double_approx(p.w)};

    const geom::IPoint* const verts = all_verts + vert_off[s];
    const std::uint32_t tb = tri_off[s];
    const GpuBvhNode* const nodes = all_nodes + nb;
    const std::uint32_t* const order = all_order + order_off[s];

    int w_other = 0;
    int sheet_strict = 0, n_strict = 0, sheet_edge = 0;
    bool any_edge = false;
    std::uint32_t sheet_edge_max_j = 0;

    if (!have_fc ||
        d_ray_hits_box(nodes[0], ai, ui, vi, p_ce[ai], p_fl[ui], p_ce[ui], p_fl[vi], p_ce[vi])) {
        std::uint32_t stk[64];
        int top = 0;
        stk[top++] = 0;
        while (top > 0) {
            const GpuBvhNode nd = nodes[stk[--top]];
            if (nd.left == kBvhLeaf) {
                for (std::uint32_t k = nd.begin; k < nd.end; ++k) {
                    const std::uint32_t j = order[k];
                    const std::uint32_t gj = tb + j;
                    if (all_degen[gj] != 0) continue;
                    if (have_fc && !d_ray_hits_tri_box(all_aabbs[gj], ai, ui, vi, p_ce[ai],
                                                       p_fl[ui], p_ce[ui], p_fl[vi], p_ce[vi])) {
                        continue;
                    }
                    const mesh::Tri t = all_tris[gj];
                    const geom::IPoint a = verts[t[0]];
                    const geom::IPoint b = verts[t[1]];
                    const geom::IPoint c = verts[t[2]];

                    const int r1 = geom::orient2d_h_approx(a, b, p, pd[ui], pd[vi], pd[3], along);
                    const int r2 = geom::orient2d_h_approx(b, c, p, pd[ui], pd[vi], pd[3], along);
                    if ((r1 > 0 && r2 < 0) || (r1 < 0 && r2 > 0)) continue;
                    const int r3 = geom::orient2d_h_approx(c, a, p, pd[ui], pd[vi], pd[3], along);
                    const bool has_neg = (r1 < 0) || (r2 < 0) || (r3 < 0);
                    const bool has_pos = (r1 > 0) || (r2 > 0) || (r3 > 0);
                    if (has_neg && has_pos) continue;

                    const geom::PlaneD pl = all_planes[gj];
                    const int nx = d_loc_normal_sign(pl, along);

                    bool on_face = false, strict = false;
                    if (nx != 0) {
                        const int sp = geom::side_approx(pl, p, pd[0], pd[1], pd[2], pd[3]);
                        if (sp == 0) {
                            on_face = true;
                            strict = (r1 != 0) && (r2 != 0) && (r3 != 0);
                        } else {
                            const int o1 = d_loc_perturbed_orient(r1, a, b, along);
                            const int o2 = d_loc_perturbed_orient(r2, b, c, along);
                            const int o3 = d_loc_perturbed_orient(r3, c, a, along);
                            if (o1 != 0 && o1 == o2 && o2 == o3 && sp != nx) {
                                w_other += nx;
                            }
                            continue;
                        }
                    } else {
                        if (geom::side_approx(pl, p, pd[0], pd[1], pd[2], pd[3]) == 0) {
                            const geom::Axis ax = (arith::sign(pl.a) != 0)   ? geom::Axis::X
                                                  : (arith::sign(pl.b) != 0) ? geom::Axis::Y
                                                                             : geom::Axis::Z;
                            const int au = static_cast<int>(d_loc_proj_u(ax));
                            const int av = static_cast<int>(d_loc_proj_v(ax));
                            const int o1 =
                                geom::orient2d_h_approx(a, b, p, pd[au], pd[av], pd[3], ax);
                            const int o2 =
                                geom::orient2d_h_approx(b, c, p, pd[au], pd[av], pd[3], ax);
                            const int o3 =
                                geom::orient2d_h_approx(c, a, p, pd[au], pd[av], pd[3], ax);
                            const bool neg = (o1 < 0) || (o2 < 0) || (o3 < 0);
                            const bool pos = (o1 > 0) || (o2 > 0) || (o3 > 0);
                            on_face = !(neg && pos);
                            strict = (o1 != 0) && (o2 != 0) && (o3 != 0);
                        }
                        if (!on_face) continue;
                    }
                    const int contrib = nx;
                    if (strict) {
                        sheet_strict += contrib;
                        ++n_strict;
                    } else {
                        if (!any_edge || j >= sheet_edge_max_j) {
                            any_edge = true;
                            sheet_edge_max_j = j;
                            sheet_edge = contrib;
                        }
                    }
                }
            } else {
                if (!have_fc || d_ray_hits_box(nodes[nd.right], ai, ui, vi, p_ce[ai], p_fl[ui],
                                               p_ce[ui], p_fl[vi], p_ce[vi])) {
                    stk[top++] = nd.right;
                }
                if (!have_fc || d_ray_hits_box(nodes[nd.left], ai, ui, vi, p_ce[ai], p_fl[ui],
                                               p_ce[ui], p_fl[vi], p_ce[vi])) {
                    stk[top++] = nd.left;
                }
            }
        }
    }

    const int sheet = sheet_strict + ((n_strict == 0 && any_edge) ? sheet_edge : 0);
    const int xn = d_loc_normal_sign(ref, along);
    int c_front = 0, c_back = 0;
    if (xn < 0)
        c_front = sheet;
    else if (xn > 0)
        c_back = sheet;
    out_wf[tid] = w_other + c_front;
    out_wb[tid] = w_other + c_back;
}

}  // namespace

bool localized_upload_scene(const GpuLocalizedScene& scene) noexcept {
    if (!available()) return false;
    if (scene.n_src == 0 || scene.n_tris == 0 || scene.n_verts == 0) return false;

    std::lock_guard<std::mutex> lk(detail::gpu_mutex());
    LocalizedSceneState& st = loc_state();
    st.valid = false;

    const std::size_t np1 = static_cast<std::size_t>(scene.n_src) + 1;
    if (!st.d_vert_off.ensure(np1) || !st.d_tri_off.ensure(np1) || !st.d_node_off.ensure(np1) ||
        !st.d_order_off.ensure(np1) || !st.d_nsi.ensure(scene.n_src) ||
        !st.d_verts.ensure(scene.n_verts) || !st.d_tris.ensure(scene.n_tris) ||
        !st.d_planes.ensure(scene.n_tris) || !st.d_papprox.ensure(scene.n_tris) ||
        !st.d_degen.ensure(scene.n_tris) || !st.d_aabbs.ensure(scene.n_tris) ||
        !st.d_nodes.ensure(std::max<std::size_t>(1, scene.n_bvh_nodes)) ||
        !st.d_order.ensure(std::max<std::size_t>(1, scene.n_bvh_order))) {
        return false;
    }

    if (cudaMemcpy(st.d_vert_off.data(), scene.src_vert_off, np1 * sizeof(std::uint32_t),
                   cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(st.d_tri_off.data(), scene.src_tri_off, np1 * sizeof(std::uint32_t),
                   cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(st.d_node_off.data(), scene.src_node_off, np1 * sizeof(std::uint32_t),
                   cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(st.d_order_off.data(), scene.src_order_off, np1 * sizeof(std::uint32_t),
                   cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(st.d_nsi.data(), scene.nsi, scene.n_src * sizeof(std::uint8_t),
                   cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(st.d_verts.data(), scene.verts, scene.n_verts * sizeof(geom::IPoint),
                   cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(st.d_tris.data(), scene.tris, scene.n_tris * sizeof(mesh::Tri),
                   cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(st.d_planes.data(), scene.planes, scene.n_tris * sizeof(geom::PlaneD),
                   cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(st.d_papprox.data(), scene.papprox,
                   scene.n_tris * sizeof(geom::detail::PlaneApprox),
                   cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(st.d_degen.data(), scene.degen, scene.n_tris * sizeof(std::uint8_t),
                   cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(st.d_aabbs.data(), scene.aabbs, scene.n_tris * sizeof(GpuTriAabb),
                   cudaMemcpyHostToDevice) != cudaSuccess) {
        return false;
    }
    if (scene.n_bvh_nodes > 0 &&
        cudaMemcpy(st.d_nodes.data(), scene.bvh_nodes, scene.n_bvh_nodes * sizeof(GpuBvhNode),
                   cudaMemcpyHostToDevice) != cudaSuccess) {
        return false;
    }
    if (scene.n_bvh_order > 0 &&
        cudaMemcpy(st.d_order.data(), scene.bvh_order, scene.n_bvh_order * sizeof(std::uint32_t),
                   cudaMemcpyHostToDevice) != cudaSuccess) {
        return false;
    }

    st.n_src = scene.n_src;
    st.n_verts = scene.n_verts;
    st.n_tris = scene.n_tris;
    st.n_nodes = scene.n_bvh_nodes;
    st.n_order = scene.n_bvh_order;
    st.h_vert_off.assign(scene.src_vert_off, scene.src_vert_off + np1);
    st.h_tri_off.assign(scene.src_tri_off, scene.src_tri_off + np1);
    st.h_node_off.assign(scene.src_node_off, scene.src_node_off + np1);
    st.h_order_off.assign(scene.src_order_off, scene.src_order_off + np1);
    st.valid = true;
    return true;
}

bool localized_collide_uploaded(std::vector<std::uint32_t>* out_off,
                                std::vector<GpuColliderHit>* out_hits) noexcept {
    if (!out_off || !out_hits) return false;
    std::lock_guard<std::mutex> lk(detail::gpu_mutex());
    LocalizedSceneState& st = loc_state();
    if (!st.valid || st.n_tris == 0) return false;

    const std::uint32_t nt = static_cast<std::uint32_t>(st.n_tris);
    if (!st.d_hit_cnt.ensure(nt) || !st.d_hit_off.ensure(static_cast<std::size_t>(nt) + 1)) {
        return false;
    }

    constexpr unsigned kBlock = 128;
    const unsigned grid = (nt + kBlock - 1) / kBlock;
    k_loc_collide_count<<<grid, kBlock>>>(
        nt, st.n_src, st.d_vert_off.data(), st.d_tri_off.data(), st.d_node_off.data(),
        st.d_order_off.data(), st.d_nsi.data(), st.d_verts.data(), st.d_tris.data(),
        st.d_planes.data(), st.d_papprox.data(), st.d_degen.data(), st.d_aabbs.data(),
        st.d_nodes.data(), st.d_order.data(), st.d_hit_cnt.data());
    if (cudaGetLastError() != cudaSuccess) return false;

    std::vector<std::uint32_t> counts(nt);
    if (cudaMemcpy(counts.data(), st.d_hit_cnt.data(), nt * sizeof(std::uint32_t),
                   cudaMemcpyDeviceToHost) != cudaSuccess) {
        return false;
    }

    out_off->assign(static_cast<std::size_t>(nt) + 1, 0);
    std::uint64_t total_hits = 0;
    for (std::uint32_t i = 0; i < nt; ++i) {
        total_hits += counts[i];
        (*out_off)[i + 1] = static_cast<std::uint32_t>(total_hits);
    }
    if (total_hits > 0x7FFFFFFFu) return false;

    out_hits->resize(static_cast<std::size_t>(total_hits));
    if (total_hits == 0) return true;

    if (!st.d_hits.ensure(static_cast<std::size_t>(total_hits))) return false;
    if (cudaMemcpy(st.d_hit_off.data(), out_off->data(),
                   (static_cast<std::size_t>(nt) + 1) * sizeof(std::uint32_t),
                   cudaMemcpyHostToDevice) != cudaSuccess) {
        return false;
    }

    k_loc_collide_write<<<grid, kBlock>>>(
        nt, st.n_src, st.d_vert_off.data(), st.d_tri_off.data(), st.d_node_off.data(),
        st.d_order_off.data(), st.d_nsi.data(), st.d_verts.data(), st.d_tris.data(),
        st.d_planes.data(), st.d_papprox.data(), st.d_degen.data(), st.d_aabbs.data(),
        st.d_nodes.data(), st.d_order.data(), st.d_hit_off.data(), st.d_hits.data());
    if (cudaGetLastError() != cudaSuccess) return false;

    if (cudaMemcpy(out_hits->data(), st.d_hits.data(),
                   static_cast<std::size_t>(total_hits) * sizeof(GpuColliderHit),
                   cudaMemcpyDeviceToHost) != cudaSuccess) {
        return false;
    }
    return true;
}

bool localized_edge_isolated_uploaded(std::uint32_t src_idx, const GpuIsoEdge* edges,
                                      std::size_t n_edges, std::uint8_t* out_ok) noexcept {
    if (!edges || !out_ok || n_edges == 0) return true;
    std::lock_guard<std::mutex> lk(detail::gpu_mutex());
    LocalizedSceneState& st = loc_state();
    if (!st.valid || src_idx >= st.n_src) return false;

    if (!st.d_iso_edges.ensure(n_edges) || !st.d_iso_ok.ensure(n_edges)) return false;
    if (cudaMemcpy(st.d_iso_edges.data(), edges, n_edges * sizeof(GpuIsoEdge),
                   cudaMemcpyHostToDevice) != cudaSuccess) {
        return false;
    }

    const std::uint32_t vb = st.h_vert_off[src_idx];
    const std::uint32_t tb = st.h_tri_off[src_idx];
    const std::uint32_t nb = st.h_node_off[src_idx];
    const std::uint32_t ne = st.h_node_off[src_idx + 1];
    const std::uint32_t ob = st.h_order_off[src_idx];

    constexpr unsigned kBlock = 128;
    const unsigned grid =
        static_cast<unsigned>((n_edges + kBlock - 1) / static_cast<std::size_t>(kBlock));
    k_loc_edge_isolated<<<grid, kBlock>>>(
        static_cast<std::uint32_t>(n_edges), st.d_iso_edges.data(), st.d_verts.data() + vb,
        st.d_tris.data() + tb, st.d_planes.data() + tb, st.d_papprox.data() + tb,
        st.d_degen.data() + tb, st.d_aabbs.data() + tb, st.d_nodes.data() + nb, ne - nb,
        st.d_order.data() + ob, st.d_iso_ok.data());
    if (cudaGetLastError() != cudaSuccess) return false;

    if (cudaMemcpy(out_ok, st.d_iso_ok.data(), n_edges * sizeof(std::uint8_t),
                   cudaMemcpyDeviceToHost) != cudaSuccess) {
        return false;
    }
    return true;
}

bool localized_classify_rays_uploaded(const GpuRayQuery* queries, std::size_t n_queries,
                                      std::int32_t* out_wf, std::int32_t* out_wb) noexcept {
    if (!queries || !out_wf || !out_wb || n_queries == 0) return true;
    std::lock_guard<std::mutex> lk(detail::gpu_mutex());
    LocalizedSceneState& st = loc_state();
    if (!st.valid || st.n_src == 0) return false;

    const std::size_t total = n_queries * static_cast<std::size_t>(st.n_src);
    if (!st.d_queries.ensure(n_queries) || !st.d_wf.ensure(total) || !st.d_wb.ensure(total)) {
        return false;
    }
    if (cudaMemcpy(st.d_queries.data(), queries, n_queries * sizeof(GpuRayQuery),
                   cudaMemcpyHostToDevice) != cudaSuccess) {
        return false;
    }

    constexpr unsigned kBlock = 128;
    const unsigned grid =
        static_cast<unsigned>((total + kBlock - 1) / static_cast<std::size_t>(kBlock));
    k_loc_classify_rays<<<grid, kBlock>>>(
        static_cast<std::uint32_t>(n_queries), st.n_src, st.d_queries.data(), st.d_vert_off.data(),
        st.d_tri_off.data(), st.d_node_off.data(), st.d_order_off.data(), st.d_verts.data(),
        st.d_tris.data(), st.d_planes.data(), st.d_degen.data(), st.d_aabbs.data(),
        st.d_nodes.data(), st.d_order.data(), st.d_wf.data(), st.d_wb.data());
    if (cudaGetLastError() != cudaSuccess) return false;

    if (cudaMemcpy(out_wf, st.d_wf.data(), total * sizeof(std::int32_t), cudaMemcpyDeviceToHost) !=
            cudaSuccess ||
        cudaMemcpy(out_wb, st.d_wb.data(), total * sizeof(std::int32_t), cudaMemcpyDeviceToHost) !=
            cudaSuccess) {
        return false;
    }
    return true;
}

}  // namespace krisite::gpu
