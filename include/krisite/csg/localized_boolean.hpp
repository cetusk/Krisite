// Krisite — Step 2 衝突局所化厳密ブール演算エンジン（ゼロ八分木・ゼロ T 頂点・単一パス n 項対応）
//
// docs/DESIGN-nextgen-exact.md Step 2（定理 3・定理 4・定理 5）:
// 1. 整数 AABB BVH 広域判定 + 厳密閉集合 `tri_tri_intersect_closed`（Guigue-Devillers）で
//    全入力三角形を Untouched（~92-95%）と Colliding（~5-8%）に厳密分割する。
// 2. Untouched 三角形は一切分割せず（定理 3: 境界辺に Steiner 点ゼロ）、連結パッチ単位で
//    代表点 1 回の `winding_split` により一括分類して IPoint のまま直接出力する。
// 3. Colliding 三角形のみ正準支持平面 `PlaneId` ごとに集約し、同一平面上の全衝突三角形を
//    単一の厳密 2D 制約付き三角形分割（`cdt_2d_exact.hpp`）で並列細分化する（定理 4）。
// 4. 非拘束辺で結合したシームパッチ単位で 1 点だけ厳密分類（整数/二進格子 + HPointWide
//    厳密重心フォールバック、定理 5）。
// 5. 大域頂点重複排除 + `mesh::split_contacts`（radial sort 付き）により閉 2-多様体 MF=1 を保証。
#ifndef KRISITE_CSG_LOCALIZED_BOOLEAN_HPP
#define KRISITE_CSG_LOCALIZED_BOOLEAN_HPP

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

#include "krisite/csg/boolean.hpp"
#include "krisite/csg/cdt_2d_exact.hpp"
#include "krisite/csg/patch_propagate.hpp"
#include "krisite/csg/plane_table.hpp"
#include "krisite/csg/polysoup.hpp"
#include "krisite/csg/ray_index.hpp"
#include "krisite/csg/raycast.hpp"
#include "krisite/csg/to_mesh.hpp"
#include "krisite/csg/tri_tri_exact.hpp"
#include "krisite/geom/plane.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/gpu/gpu_backend.hpp"
#include "krisite/mesh/split.hpp"
#include "krisite/mesh/tri_mesh.hpp"
#include "krisite/octree/uniform_grid.hpp"
#include "krisite/par/thread_pool.hpp"

namespace krisite::csg {

struct LocalizedOptions {
    unsigned threads = 0;
    bool split_contacts = true;
    bool radial_sort = true;
    bool ray_index = true;
    std::uint32_t ray_index_fine_cells = 32;
    bool use_gpu = false;
    std::size_t gpu_min_tris = 2048;
    const std::vector<std::vector<octree::Aabb>>* pre_aabbs = nullptr;
    const std::vector<detail::TriAabbBvh>* pre_bvhs = nullptr;
    par::ThreadPool* pre_pool = nullptr;
};

struct LocalizedStats {
    std::size_t input_tris = 0;
    std::size_t colliding_tris = 0;
    std::size_t untouched_tris = 0;
    std::size_t active_planes = 0;
    std::size_t cdt_subtris = 0;
    std::size_t untouched_patches = 0;
    std::size_t seam_patches = 0;
    std::size_t raycasts = 0;
    std::size_t wide_bary_fallbacks = 0;
    double ms_prep = 0.0;
    double ms_collide = 0.0;
    double ms_untouched = 0.0;
    double ms_cdt = 0.0;
    double ms_classify = 0.0;
    double ms_assemble = 0.0;
    double ms_total = 0.0;
    bool used_gpu = false;
};

/// 複数の世代 0 整数メッシュ `sources` と任意指示関数 `indicator` に対する
/// 衝突局所化厳密ブール演算（単一パスで 2 項・n 項・連鎖式 `(A ∪ B) \ C` を直接評価）。
namespace loc_detail {
struct TriMeshPtrView {
    const std::vector<const mesh::TriMesh*>& ptrs;
    std::size_t size() const noexcept { return ptrs.size(); }
    const mesh::TriMesh& operator[](std::size_t i) const noexcept { return *ptrs[i]; }
};
}  // namespace loc_detail

inline SoupMesh localized_boolean_nary_ptrs(const std::vector<const mesh::TriMesh*>& source_ptrs,
                                            const std::vector<std::uint8_t>& nsi,
                                            const Indicator& indicator,
                                            const LocalizedOptions& opt = {},
                                            LocalizedStats* stats = nullptr) {
    const loc_detail::TriMeshPtrView sources{source_ptrs};
    using Clock = std::chrono::steady_clock;
    const auto t_enter = Clock::now();
    auto t_stage = t_enter;
    auto lap = [](Clock::time_point& t0) -> double {
        const auto t1 = Clock::now();
        const double ms =
            std::chrono::duration_cast<std::chrono::duration<double, std::milli>>(t1 - t0).count();
        t0 = t1;
        return ms;
    };

    LocalizedStats st{};
    SoupMesh out;
    const std::size_t n_src = sources.size();
    if (n_src == 0) {
        if (stats) *stats = st;
        return out;
    }

    // ---- 1. 前処理: 各 source の三角形平面・PlaneApprox・AABB・BVH・2D RayIndex を構築 ----
    std::vector<std::uint32_t> src_off(n_src + 1, 0);
    for (std::size_t s = 0; s < n_src; ++s) {
        src_off[s + 1] = src_off[s] + static_cast<std::uint32_t>(sources[s].triangles.size());
    }
    const std::size_t total_tris = src_off[n_src];

    unsigned nthreads = opt.threads;
    if (nthreads == 0) {
        nthreads = std::thread::hardware_concurrency();
        if (nthreads == 0) nthreads = 1;
    }
    if (total_tris < 2048) {
        nthreads = 1;
    } else {
        const unsigned max_useful =
            static_cast<unsigned>(std::max<std::size_t>(2, total_tris / 1024));
        if (nthreads > max_useful) nthreads = max_useful;
    }
    std::optional<par::ThreadPool> own_pool;
    par::ThreadPool* pool_ptr = opt.pre_pool;
    if (pool_ptr == nullptr) {
        own_pool.emplace(nthreads);
        pool_ptr = &(*own_pool);
    }
    par::ThreadPool& pool = *pool_ptr;
    st.input_tris = total_tris;
    if (total_tris == 0) {
        if (stats) *stats = st;
        return out;
    }

    std::vector<std::vector<geom::PlaneD>> src_planes(n_src);
    std::vector<std::vector<geom::detail::PlaneApprox>> src_papprox(n_src);
    std::vector<std::vector<std::uint8_t>> src_degen(n_src);
    std::vector<std::uint8_t> src_any_degen(n_src, 0);
    const bool have_pre_bvh = (opt.pre_aabbs != nullptr && opt.pre_bvhs != nullptr &&
                               opt.pre_aabbs->size() == n_src && opt.pre_bvhs->size() == n_src);
    std::vector<std::vector<octree::Aabb>> own_aabb;
    std::vector<detail::TriAabbBvh> own_bvhs;
    if (!have_pre_bvh) {
        own_aabb.resize(n_src);
        own_bvhs.resize(n_src);
    }
    const auto& src_aabb = have_pre_bvh ? *opt.pre_aabbs : own_aabb;
    const auto& bvhs = have_pre_bvh ? *opt.pre_bvhs : own_bvhs;
    // Raycasting uses existing TriAabbBvh directly (zero RayIndex build overhead!)

    for (std::size_t s = 0; s < n_src; ++s) {
        const mesh::TriMesh& m = sources[s];
        const std::size_t nt = m.triangles.size();
        src_planes[s].resize(nt);
        src_papprox[s].resize(nt);
        src_degen[s].assign(nt, 0);
        if (!have_pre_bvh) own_aabb[s].resize(nt);
        std::atomic<std::uint8_t> has_deg{0};
        auto prep_tri = [&](std::size_t ti, unsigned) {
            const mesh::Tri& tr = m.triangles[ti];
            const geom::IPoint& a = m.vertices[tr[0]];
            const geom::IPoint& b = m.vertices[tr[1]];
            const geom::IPoint& c = m.vertices[tr[2]];
            const geom::PlaneD pl = geom::plane_from_triangle(a, b, c);
            src_planes[s][ti] = pl;
            if (geom::is_degenerate(pl)) {
                src_degen[s][ti] = 1u;
                has_deg.store(1u, std::memory_order_relaxed);
            }
            src_papprox[s][ti] = geom::detail::make_plane_approx(pl);
            if (!have_pre_bvh) {
                octree::Aabb bx;
                bx.lo[0] = std::min({a.x, b.x, c.x});
                bx.hi[0] = std::max({a.x, b.x, c.x});
                bx.lo[1] = std::min({a.y, b.y, c.y});
                bx.hi[1] = std::max({a.y, b.y, c.y});
                bx.lo[2] = std::min({a.z, b.z, c.z});
                bx.hi[2] = std::max({a.z, b.z, c.z});
                own_aabb[s][ti] = bx;
            }
        };
        if (nthreads > 1 && nt >= 1024) {
            pool.run(nt, prep_tri);
        } else {
            for (std::size_t ti = 0; ti < nt; ++ti) prep_tri(ti, 0u);
        }
        src_any_degen[s] = has_deg.load(std::memory_order_relaxed);
    }

    if (!have_pre_bvh) {
        if (nthreads > 1 && n_src >= 2) {
            pool.run(n_src, [&](std::size_t s, unsigned) { own_bvhs[s].build(own_aabb[s]); }, 1);
        } else {
            for (std::size_t s = 0; s < n_src; ++s) own_bvhs[s].build(own_aabb[s]);
        }
    }
    // GPU VRAM 常駐シーンの 1 回アップロード（opt.use_gpu && gpu::available()）
    bool gpu_ready = false;
    if (opt.use_gpu && gpu::available() && total_tris >= opt.gpu_min_tris) {
        std::vector<std::uint32_t> v_off(n_src + 1, 0);
        std::vector<std::uint32_t> n_off(n_src + 1, 0);
        std::vector<std::uint32_t> o_off(n_src + 1, 0);
        std::vector<std::uint8_t> nsi_u8(n_src, 0);
        for (std::size_t s = 0; s < n_src; ++s) {
            v_off[s + 1] = v_off[s] + static_cast<std::uint32_t>(sources[s].vertices.size());
            n_off[s + 1] = n_off[s] + static_cast<std::uint32_t>(bvhs[s].nodes().size());
            o_off[s + 1] = o_off[s] + static_cast<std::uint32_t>(bvhs[s].order().size());
            nsi_u8[s] = (s < nsi.size() && nsi[s] != 0) ? 1u : 0u;
        }
        std::vector<geom::IPoint> flat_verts;
        flat_verts.reserve(v_off[n_src]);
        std::vector<mesh::Tri> flat_tris;
        flat_tris.reserve(total_tris);
        std::vector<geom::PlaneD> flat_planes;
        flat_planes.reserve(total_tris);
        std::vector<geom::detail::PlaneApprox> flat_papprox;
        flat_papprox.reserve(total_tris);
        std::vector<std::uint8_t> flat_degen;
        flat_degen.reserve(total_tris);
        std::vector<gpu::GpuTriAabb> flat_aabbs;
        flat_aabbs.reserve(total_tris);
        std::vector<gpu::GpuBvhNode> flat_nodes;
        flat_nodes.reserve(n_off[n_src]);
        std::vector<std::uint32_t> flat_order;
        flat_order.reserve(o_off[n_src]);

        for (std::size_t s = 0; s < n_src; ++s) {
            flat_verts.insert(flat_verts.end(), sources[s].vertices.begin(),
                              sources[s].vertices.end());
            flat_tris.insert(flat_tris.end(), sources[s].triangles.begin(),
                             sources[s].triangles.end());
            flat_planes.insert(flat_planes.end(), src_planes[s].begin(), src_planes[s].end());
            flat_papprox.insert(flat_papprox.end(), src_papprox[s].begin(), src_papprox[s].end());
            flat_degen.insert(flat_degen.end(), src_degen[s].begin(), src_degen[s].end());
            for (const auto& bx : src_aabb[s]) {
                flat_aabbs.push_back(gpu::GpuTriAabb{
                    {static_cast<std::int32_t>(bx.lo[0]), static_cast<std::int32_t>(bx.lo[1]),
                     static_cast<std::int32_t>(bx.lo[2])},
                    {static_cast<std::int32_t>(bx.hi[0]), static_cast<std::int32_t>(bx.hi[1]),
                     static_cast<std::int32_t>(bx.hi[2])}});
            }
            for (const auto& nd : bvhs[s].nodes()) {
                flat_nodes.push_back(gpu::GpuBvhNode{{static_cast<std::int32_t>(nd.box.lo[0]),
                                                      static_cast<std::int32_t>(nd.box.lo[1]),
                                                      static_cast<std::int32_t>(nd.box.lo[2])},
                                                     {static_cast<std::int32_t>(nd.box.hi[0]),
                                                      static_cast<std::int32_t>(nd.box.hi[1]),
                                                      static_cast<std::int32_t>(nd.box.hi[2])},
                                                     nd.left,
                                                     nd.right,
                                                     nd.begin,
                                                     nd.end});
            }
            flat_order.insert(flat_order.end(), bvhs[s].order().begin(), bvhs[s].order().end());
        }

        gpu::GpuLocalizedScene gscene{};
        gscene.n_src = static_cast<std::uint32_t>(n_src);
        gscene.src_vert_off = v_off.data();
        gscene.src_tri_off = src_off.data();
        gscene.src_node_off = n_off.data();
        gscene.src_order_off = o_off.data();
        gscene.nsi = nsi_u8.data();
        gscene.verts = flat_verts.data();
        gscene.n_verts = flat_verts.size();
        gscene.tris = flat_tris.data();
        gscene.n_tris = flat_tris.size();
        gscene.planes = flat_planes.data();
        gscene.papprox = flat_papprox.data();
        gscene.degen = flat_degen.data();
        gscene.aabbs = flat_aabbs.data();
        gscene.bvh_nodes = flat_nodes.data();
        gscene.n_bvh_nodes = flat_nodes.size();
        gscene.bvh_order = flat_order.data();
        gscene.n_bvh_order = flat_order.size();
        gpu_ready = gpu::localized_upload_scene(gscene);
        st.used_gpu = gpu_ready;
    }

    auto make_ray_sup = [&](std::size_t i2) -> RaySupport {
        RaySupport rs{};
        rs.planes = src_planes[i2].data();
        rs.prefilter = true;
        return rs;
    };
    auto eval_winding_exact = [&](std::size_t i2, const geom::HPointD& q, const geom::PlaneD& ref,
                                  int* wo, int* cf, int* cb) {
        const auto& bvh = bvhs[i2];
        if (!bvh.empty()) {
            winding_split_bvh(
                sources[i2], q, ref,
                [&](const std::int64_t qlo[3], const std::int64_t qhi[3], auto&& fn) {
                    octree::Aabb qb;
                    qb.lo[0] = qlo[0];
                    qb.lo[1] = qlo[1];
                    qb.lo[2] = qlo[2];
                    qb.hi[0] = qhi[0];
                    qb.hi[1] = qhi[1];
                    qb.hi[2] = qhi[2];
                    bvh.query_overlaps(qb, fn);
                },
                wo, cf, cb, make_ray_sup(i2));
        } else {
            winding_split(sources[i2], q, ref, wo, cf, cb, make_ray_sup(i2));
        }
    };
    st.ms_prep = lap(t_stage);

    // ---- 2. 厳密閉集合 広域+狭域衝突判定（VRAM 常駐 GPU または並列 CPU）----
    struct ColliderRef {
        std::uint32_t src;
        std::uint32_t tri;
        detail::TriTriRel rel;
    };
    std::vector<std::vector<ColliderRef>> colliders(total_tris);

    bool gpu_collided = false;
    if (gpu_ready) {
        std::vector<std::uint32_t> hit_off;
        std::vector<gpu::GpuColliderHit> hits;
        if (gpu::localized_collide_uploaded(&hit_off, &hits)) {
            gpu_collided = true;
            for (std::size_t gti = 0; gti < total_tris; ++gti) {
                const std::uint32_t b = hit_off[gti];
                const std::uint32_t e = hit_off[gti + 1];
                if (b == e) continue;
                auto& dst = colliders[gti];
                dst.reserve(e - b);
                for (std::uint32_t k = b; k < e; ++k) {
                    dst.push_back(ColliderRef{hits[k].src, hits[k].tri,
                                              static_cast<detail::TriTriRel>(hits[k].rel)});
                }
                std::sort(dst.begin(), dst.end(), [](const ColliderRef& x, const ColliderRef& y) {
                    return std::tie(x.src, x.tri) < std::tie(y.src, y.tri);
                });
            }
        }
    }

    std::vector<std::uint8_t> src_has_self_hit(n_src, 0);
    if (gpu_collided) {
        for (std::size_t s = 0; s < n_src; ++s) {
            for (std::uint32_t ti = 0; ti < static_cast<std::uint32_t>(sources[s].triangles.size());
                 ++ti) {
                for (const auto& cr : colliders[src_off[s] + ti]) {
                    if (cr.src == s) {
                        src_has_self_hit[s] = 1;
                        break;
                    }
                }
                if (src_has_self_hit[s]) break;
            }
        }
    }

    if (!gpu_collided) {
        struct SymHit {
            std::uint32_t gA, sA, tA;
            std::uint32_t gB, sB, tB;
            detail::TriTriRel rel;
        };
        const std::size_t n_buckets = (nthreads > 1 && total_tris >= 512) ? nthreads : 1u;
        std::vector<std::vector<SymHit>> tl_hits(n_buckets);

        auto collide_one = [&](std::size_t gti, unsigned tid) {
            std::size_t s = 0;
            while (s + 1 < n_src && gti >= src_off[s + 1]) ++s;
            const std::uint32_t ti = static_cast<std::uint32_t>(gti - src_off[s]);
            if (src_degen[s][ti] != 0) return;

            const mesh::TriMesh& mA = sources[s];
            const mesh::Tri& tA = mA.triangles[ti];
            const geom::IPoint a[3] = {mA.vertices[tA[0]], mA.vertices[tA[1]], mA.vertices[tA[2]]};
            const geom::PlaneD& plA = src_planes[s][ti];
            const geom::detail::PlaneApprox& apA = src_papprox[s][ti];
            const octree::Aabb& boxA = src_aabb[s][ti];
            auto& out_buf = tl_hits[tid < n_buckets ? tid : 0u];

            for (std::size_t s2 = s + 1; s2 < n_src; ++s2) {
                if (bvhs[s2].empty() || !detail::aabb_overlaps_closed(boxA, bvhs[s2].root_box())) {
                    continue;
                }
                const mesh::TriMesh& mB = sources[s2];
                const std::uint32_t baseB = src_off[s2];
                bvhs[s2].query_overlaps(boxA, [&](std::uint32_t tj) {
                    if (src_degen[s2][tj] != 0) return;
                    const mesh::Tri& tB = mB.triangles[tj];
                    const geom::IPoint b[3] = {mB.vertices[tB[0]], mB.vertices[tB[1]],
                                               mB.vertices[tB[2]]};
                    const detail::TriTriRel rel = detail::tri_tri_intersect_closed(
                        a, plA, apA, b, src_planes[s2][tj], src_papprox[s2][tj]);
                    if (rel != detail::TriTriRel::Disjoint) {
                        out_buf.push_back(SymHit{static_cast<std::uint32_t>(gti),
                                                 static_cast<std::uint32_t>(s), ti, baseB + tj,
                                                 static_cast<std::uint32_t>(s2), tj, rel});
                    }
                });
            }
            const bool is_nsi = (s < nsi.size() && nsi[s] != 0);
            if (!is_nsi) {
                const std::uint32_t baseA = src_off[s];
                bvhs[s].query_overlaps(boxA, [&](std::uint32_t tj) {
                    if (tj <= ti || src_degen[s][tj] != 0) return;
                    const detail::TriTriRel rel =
                        detail::tri_tri_self_intersect(tA, mA.triangles[tj], mA.vertices, plA, apA,
                                                       src_planes[s][tj], src_papprox[s][tj]);
                    if (rel != detail::TriTriRel::Disjoint) {
                        out_buf.push_back(SymHit{static_cast<std::uint32_t>(gti),
                                                 static_cast<std::uint32_t>(s), ti, baseA + tj,
                                                 static_cast<std::uint32_t>(s), tj, rel});
                    }
                });
            }
        };

        (void)collide_one;
        if (nthreads > 1 && total_tris >= 512) {
            struct ParBvhJob {
                std::uint32_t sA, sB, nA, nB;
                bool is_self;
            };
            std::vector<ParBvhJob> bvh_jobs;
            std::vector<detail::TriAabbBvh::SubtreePair> sp;
            const std::size_t target = static_cast<std::size_t>(nthreads) * 16u;
            for (std::size_t s = 0; s < n_src; ++s) {
                for (std::size_t s2 = s + 1; s2 < n_src; ++s2) {
                    bvhs[s].collect_dual_subtrees(bvhs[s2], sp, target);
                    for (const auto& p : sp) {
                        bvh_jobs.push_back(ParBvhJob{static_cast<std::uint32_t>(s),
                                                     static_cast<std::uint32_t>(s2), p.a, p.b,
                                                     false});
                    }
                }
                const bool is_nsi = (s < nsi.size() && nsi[s] != 0);
                if (!is_nsi) {
                    bvhs[s].collect_self_subtrees(sp, target);
                    for (const auto& p : sp) {
                        bvh_jobs.push_back(ParBvhJob{static_cast<std::uint32_t>(s),
                                                     static_cast<std::uint32_t>(s), p.a, p.b,
                                                     true});
                    }
                }
            }
            pool.run(
                bvh_jobs.size(),
                [&](std::size_t ji, unsigned tid) {
                    const ParBvhJob& jb = bvh_jobs[ji];
                    auto& out_buf = tl_hits[tid < n_buckets ? tid : 0u];
                    const mesh::TriMesh& mA = sources[jb.sA];
                    const std::uint32_t baseA = src_off[jb.sA];
                    if (!jb.is_self) {
                        const mesh::TriMesh& mB = sources[jb.sB];
                        const std::uint32_t baseB = src_off[jb.sB];
                        bvhs[jb.sA].dual_overlaps_subtree(
                            bvhs[jb.sB], jb.nA, jb.nB, [&](std::uint32_t ti, std::uint32_t tj) {
                                if (src_degen[jb.sA][ti] != 0 || src_degen[jb.sB][tj] != 0) return;
                                const mesh::Tri& tA = mA.triangles[ti];
                                const mesh::Tri& tB = mB.triangles[tj];
                                const geom::IPoint a[3] = {mA.vertices[tA[0]], mA.vertices[tA[1]],
                                                           mA.vertices[tA[2]]};
                                const geom::IPoint b[3] = {mB.vertices[tB[0]], mB.vertices[tB[1]],
                                                           mB.vertices[tB[2]]};
                                const detail::TriTriRel rel = detail::tri_tri_intersect_closed(
                                    a, src_planes[jb.sA][ti], src_papprox[jb.sA][ti], b,
                                    src_planes[jb.sB][tj], src_papprox[jb.sB][tj]);
                                if (rel != detail::TriTriRel::Disjoint) {
                                    out_buf.push_back(
                                        SymHit{baseA + ti, jb.sA, ti, baseB + tj, jb.sB, tj, rel});
                                }
                            });
                    } else {
                        bvhs[jb.sA].self_overlaps_subtree(
                            jb.nA, jb.nB, [&](std::uint32_t ti, std::uint32_t tj) {
                                if (src_degen[jb.sA][ti] != 0 || src_degen[jb.sA][tj] != 0) return;
                                const detail::TriTriRel rel = detail::tri_tri_self_intersect(
                                    mA.triangles[ti], mA.triangles[tj], mA.vertices,
                                    src_planes[jb.sA][ti], src_papprox[jb.sA][ti],
                                    src_planes[jb.sA][tj], src_papprox[jb.sA][tj]);
                                if (rel != detail::TriTriRel::Disjoint) {
                                    out_buf.push_back(
                                        SymHit{baseA + ti, jb.sA, ti, baseA + tj, jb.sA, tj, rel});
                                }
                            });
                    }
                },
                1);
        } else {
            // Single-thread dual-tree & self-tree BVH traversal: prunes entire subtrees in O(1)!
            auto& out_buf = tl_hits[0];
            for (std::size_t s = 0; s < n_src; ++s) {
                const mesh::TriMesh& mA = sources[s];
                const std::uint32_t baseA = src_off[s];
                for (std::size_t s2 = s + 1; s2 < n_src; ++s2) {
                    const mesh::TriMesh& mB = sources[s2];
                    const std::uint32_t baseB = src_off[s2];
                    bvhs[s].dual_overlaps(bvhs[s2], [&](std::uint32_t ti, std::uint32_t tj) {
                        if (src_degen[s][ti] != 0 || src_degen[s2][tj] != 0) return;
                        const mesh::Tri& tA = mA.triangles[ti];
                        const mesh::Tri& tB = mB.triangles[tj];
                        const geom::IPoint a[3] = {mA.vertices[tA[0]], mA.vertices[tA[1]],
                                                   mA.vertices[tA[2]]};
                        const geom::IPoint b[3] = {mB.vertices[tB[0]], mB.vertices[tB[1]],
                                                   mB.vertices[tB[2]]};
                        const detail::TriTriRel rel = detail::tri_tri_intersect_closed(
                            a, src_planes[s][ti], src_papprox[s][ti], b, src_planes[s2][tj],
                            src_papprox[s2][tj]);
                        if (rel != detail::TriTriRel::Disjoint) {
                            out_buf.push_back(SymHit{baseA + ti, static_cast<std::uint32_t>(s), ti,
                                                     baseB + tj, static_cast<std::uint32_t>(s2), tj,
                                                     rel});
                        }
                    });
                }
                const bool is_nsi = (s < nsi.size() && nsi[s] != 0);
                if (!is_nsi) {
                    bvhs[s].self_overlaps([&](std::uint32_t ti, std::uint32_t tj) {
                        if (src_degen[s][ti] != 0 || src_degen[s][tj] != 0) return;
                        const detail::TriTriRel rel = detail::tri_tri_self_intersect(
                            mA.triangles[ti], mA.triangles[tj], mA.vertices, src_planes[s][ti],
                            src_papprox[s][ti], src_planes[s][tj], src_papprox[s][tj]);
                        if (rel != detail::TriTriRel::Disjoint) {
                            out_buf.push_back(SymHit{baseA + ti, static_cast<std::uint32_t>(s), ti,
                                                     baseA + tj, static_cast<std::uint32_t>(s), tj,
                                                     rel});
                        }
                    });
                }
            }
        }

        for (const auto& bucket : tl_hits) {
            for (const SymHit& h : bucket) {
                colliders[h.gA].push_back(ColliderRef{h.sB, h.tB, h.rel});
                colliders[h.gB].push_back(ColliderRef{h.sA, h.tA, h.rel});
                if (h.sA == h.sB) src_has_self_hit[h.sA] = 1;
            }
        }
        for (std::size_t gti = 0; gti < total_tris; ++gti) {
            auto& dst = colliders[gti];
            if (dst.size() > 1) {
                std::sort(dst.begin(), dst.end(), [](const ColliderRef& x, const ColliderRef& y) {
                    return std::tie(x.src, x.tri) < std::tie(y.src, y.tri);
                });
            }
        }
    }

    std::vector<std::uint8_t> is_colliding(total_tris, 0);
    for (std::size_t gti = 0; gti < total_tris; ++gti) {
        if (!colliders[gti].empty()) {
            is_colliding[gti] = 1;
            ++st.colliding_tris;
        }
    }
    st.untouched_tris = total_tris - st.colliding_tris;
    st.ms_collide = lap(t_stage);

    // 出力三角形の中間バッファ
    struct EmittedTri {
        std::array<geom::HPointD, 3> v;
        std::array<bool, 3> is_ip;
        std::array<geom::IPoint, 3> ip;
        geom::PlaneD outward_plane;
        int src = 0;
        std::uint32_t tag = 0;
    };

    // ---- 3. Untouched 三角形（~92-95%）の無分割パッチ一括分類 ----
    struct UntouchedEmit {
        std::uint32_t s;
        std::uint32_t ti;
        bool flip;
    };
    std::vector<UntouchedEmit> untouched_emit;
    untouched_emit.reserve(st.untouched_tris);
    std::atomic<std::size_t> ray_cnt{0};
    std::atomic<std::size_t> wide_cnt{0};

    auto eval_tri_winding_ip = [&](const geom::IPoint tv[3], const geom::PlaneD& pl, std::size_t i2,
                                   std::int32_t* out_wf, std::int32_t* out_wb) {
        const geom::Axis dom = detail::tri_dominant_axis(pl);
        const int ccw_s = (dom == geom::Axis::X)   ? arith::sign(pl.a)
                          : (dom == geom::Axis::Y) ? arith::sign(pl.b)
                                                   : arith::sign(pl.c);
        detail::HPointVert hv[3] = {
            detail::make_hpoint_vert(geom::to_homogeneous(tv[0]), dom, true, tv[0]),
            detail::make_hpoint_vert(geom::to_homogeneous(tv[1]), dom, true, tv[1]),
            detail::make_hpoint_vert(geom::to_homogeneous(tv[2]), dom, true, tv[2]),
        };
        if (detail::orient2d_hv(hv[0], hv[1], hv[2], dom) * ccw_s < 0) std::swap(hv[1], hv[2]);
        geom::HPointD q{};
        int wo = 0, cf = 0, cb = 0;
        if (detail::try_tri_interior_hpoint(hv[0], hv[1], hv[2], pl, dom, ccw_s, &q)) {
            eval_winding_exact(i2, q, pl, &wo, &cf, &cb);
        } else {
            const detail::HPointWide bw = detail::exact_barycenter_wide(hv[0].h, hv[1].h, hv[2].h);
            detail::winding_split_wide(sources[i2], bw, pl, src_planes[i2], &wo, &cf, &cb);
            wide_cnt.fetch_add(1, std::memory_order_relaxed);
        }
        ray_cnt.fetch_add(1, std::memory_order_relaxed);
        *out_wf = wo + cf;
        *out_wb = wo + cb;
    };

    for (std::size_t s = 0; s < n_src; ++s) {
        const mesh::TriMesh& m = sources[s];
        const std::size_t nt = m.triangles.size();
        const std::size_t nv = m.vertices.size();
        if (nt == 0 || nv == 0) continue;

        // Untouched な非退化三角形を列挙
        std::vector<std::uint32_t> u_tris;
        u_tris.reserve(nt);
        for (std::uint32_t ti = 0; ti < static_cast<std::uint32_t>(nt); ++ti) {
            if (src_degen[s][ti] == 0 && is_colliding[src_off[s] + ti] == 0) {
                u_tris.push_back(ti);
            }
        }
        if (u_tris.empty()) continue;

        // (a) 異ソース i2 != s 用: 全 Untouched 三角形は他ソースと厳密非交差なので、
        //     共有頂点 DSU で連結したパッチ全体で w[i2] が厳密定数（定理 2 強化版）。
        constexpr std::uint32_t kNoTri = 0xFFFFFFFFu;
        std::vector<std::uint32_t> v_first(nv, kNoTri);
        detail::PatchDsu off_dsu(nt);
        for (std::uint32_t ti : u_tris) {
            const mesh::Tri& tr = m.triangles[ti];
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t v = tr[k];
                if (v >= nv) continue;
                if (v_first[v] == kNoTri) {
                    v_first[v] = ti;
                } else {
                    off_dsu.unite(v_first[v], ti);
                }
            }
        }

        // (b) 自己ソース i2 == s 用: 孤立多様体橋 DSU（定理 1）。
        //     Untouched 同士の次数 2・同向き共有辺を edge_is_isolated で厳密検証。
        detail::PatchDsu self_dsu(nt);
        {
            struct HRec {
                std::uint32_t v, tri;
                std::uint8_t dir;
            };
            std::vector<std::uint32_t> u_cnt(nv, 0);
            for (std::uint32_t ti = 0; ti < static_cast<std::uint32_t>(nt); ++ti) {
                if (src_degen[s][ti] != 0) continue;
                const mesh::Tri& tr = m.triangles[ti];
                for (int e = 0; e < 3; ++e) {
                    const std::uint32_t a = tr[e], b = tr[(e + 1) % 3];
                    if (a != b) ++u_cnt[(a < b) ? a : b];
                }
            }
            std::vector<std::uint32_t> u_off(nv + 1, 0);
            for (std::size_t u = 0; u < nv; ++u) u_off[u + 1] = u_off[u] + u_cnt[u];
            std::vector<HRec> hrecs(u_off[nv]);
            std::vector<std::uint32_t> u_pos(u_off.begin(),
                                             u_off.begin() + static_cast<std::ptrdiff_t>(nv));
            for (std::uint32_t ti = 0; ti < static_cast<std::uint32_t>(nt); ++ti) {
                if (src_degen[s][ti] != 0) continue;
                const mesh::Tri& tr = m.triangles[ti];
                for (int e = 0; e < 3; ++e) {
                    const std::uint32_t a = tr[e], b = tr[(e + 1) % 3];
                    if (a == b) continue;
                    if (a < b)
                        hrecs[u_pos[a]++] = HRec{b, ti, 0};
                    else
                        hrecs[u_pos[b]++] = HRec{a, ti, 1};
                }
            }
            struct Cand {
                std::uint32_t u, v, t1, t2;
            };
            std::vector<Cand> cands;
            cands.reserve(u_tris.size() * 3 / 2);
            for (std::uint32_t u = 0; u < static_cast<std::uint32_t>(nv); ++u) {
                const std::uint32_t b = u_off[u], e = u_off[u + 1];
                if (e - b < 2) continue;
                for (std::uint32_t i = b + 1; i < e; ++i) {
                    const HRec key = hrecs[i];
                    std::uint32_t j = i;
                    while (j > b && hrecs[j - 1].v > key.v) {
                        hrecs[j] = hrecs[j - 1];
                        --j;
                    }
                    hrecs[j] = key;
                }
                for (std::uint32_t i = b; i < e;) {
                    std::uint32_t j = i + 1;
                    while (j < e && hrecs[j].v == hrecs[i].v) ++j;
                    if (j - i == 2 && hrecs[i].dir != hrecs[i + 1].dir &&
                        hrecs[i].tri != hrecs[i + 1].tri &&
                        is_colliding[src_off[s] + hrecs[i].tri] == 0 &&
                        is_colliding[src_off[s] + hrecs[i + 1].tri] == 0) {
                        cands.push_back(Cand{u, hrecs[i].v, hrecs[i].tri, hrecs[i + 1].tri});
                    }
                    i = j;
                }
            }
            detail::PatchDsu span(nt);
            std::vector<std::uint32_t> prim, back;
            for (std::uint32_t ci = 0; ci < static_cast<std::uint32_t>(cands.size()); ++ci) {
                if (span.find(cands[ci].t1) != span.find(cands[ci].t2)) {
                    span.unite(cands[ci].t1, cands[ci].t2);
                    prim.push_back(ci);
                } else {
                    back.push_back(ci);
                }
            }
            if (src_any_degen[s] == 0 && src_has_self_hit[s] == 0) {
                for (std::size_t k = 0; k < prim.size(); ++k) {
                    self_dsu.unite(cands[prim[k]].t1, cands[prim[k]].t2);
                }
            } else {
                std::vector<std::uint8_t> ok_p(prim.size(), 0);
                bool gpu_iso_done = false;
                if (gpu_ready && !prim.empty() && (prim.size() >= 512 || opt.gpu_min_tris <= 64)) {
                    std::vector<gpu::GpuIsoEdge> gedges(prim.size());
                    for (std::size_t k = 0; k < prim.size(); ++k) {
                        const Cand& cb = cands[prim[k]];
                        gedges[k] = gpu::GpuIsoEdge{cb.u, cb.v, cb.t1, cb.t2};
                    }
                    gpu_iso_done = gpu::localized_edge_isolated_uploaded(
                        static_cast<std::uint32_t>(s), gedges.data(), gedges.size(), ok_p.data());
                }
                if (!gpu_iso_done) {
                    auto test_p = [&](std::size_t k, unsigned) {
                        const Cand& cb = cands[prim[k]];
                        if (bvhs[s].edge_is_isolated(cb.u, cb.v, cb.t1, cb.t2, m, src_planes[s],
                                                     src_papprox[s], src_degen[s])) {
                            ok_p[k] = 1;
                        }
                    };
                    if (nthreads > 1 && prim.size() >= 1024)
                        pool.run(prim.size(), test_p);
                    else
                        for (std::size_t k = 0; k < prim.size(); ++k) test_p(k, 0u);
                }
                bool any_fail = false;
                for (std::size_t k = 0; k < prim.size(); ++k) {
                    if (ok_p[k])
                        self_dsu.unite(cands[prim[k]].t1, cands[prim[k]].t2);
                    else
                        any_fail = true;
                }
                if (any_fail && !back.empty()) {
                    for (std::uint32_t ci : back) {
                        const Cand& cb = cands[ci];
                        if (self_dsu.find(cb.t1) != self_dsu.find(cb.t2) &&
                            bvhs[s].edge_is_isolated(cb.u, cb.v, cb.t1, cb.t2, m, src_planes[s],
                                                     src_papprox[s], src_degen[s])) {
                            self_dsu.unite(cb.t1, cb.t2);
                        }
                    }
                }
            }
        }

        // 自己シェル成分ごとの (w_out, w_in)
        std::vector<std::uint8_t> self_done(nt, 0);
        std::vector<std::int32_t> self_wout(nt, 0), self_win(nt, 0);
        // 異ソース成分ごとの w[i2]
        std::vector<std::uint8_t> off_done(nt * n_src, 0);
        std::vector<std::int32_t> off_w(nt * n_src, 0);

        // GPU 常駐 BVH がある場合、未接触パッチ代表点の全レイを 1 回のカーネルで一括評価する
        if (gpu_ready) {
            std::vector<std::uint32_t> self_rep(nt, kNoTri);
            std::vector<std::uint32_t> off_rep(nt, kNoTri);
            std::vector<std::uint32_t> uniq_reps;
            std::vector<std::uint8_t> rep_seen(nt, 0);
            for (std::uint32_t ti : u_tris) {
                const std::uint32_t rs = self_dsu.find(ti);
                if (self_rep[rs] == kNoTri) {
                    self_rep[rs] = ti;
                    if (!rep_seen[ti]) {
                        rep_seen[ti] = 1;
                        uniq_reps.push_back(ti);
                    }
                }
                const std::uint32_t ro = off_dsu.find(ti);
                if (off_rep[ro] == kNoTri) {
                    off_rep[ro] = ti;
                    if (!rep_seen[ti]) {
                        rep_seen[ti] = 1;
                        uniq_reps.push_back(ti);
                    }
                }
            }
            std::vector<gpu::GpuRayQuery> uq;
            std::vector<std::uint32_t> uq_tri;
            uq.reserve(uniq_reps.size());
            uq_tri.reserve(uniq_reps.size());
            for (std::uint32_t ti : uniq_reps) {
                const mesh::Tri& tr = m.triangles[ti];
                const geom::IPoint tv[3] = {m.vertices[tr[0]], m.vertices[tr[1]],
                                            m.vertices[tr[2]]};
                const geom::PlaneD& pl = src_planes[s][ti];
                const geom::Axis dom = detail::tri_dominant_axis(pl);
                const int ccw_s = (dom == geom::Axis::X)   ? arith::sign(pl.a)
                                  : (dom == geom::Axis::Y) ? arith::sign(pl.b)
                                                           : arith::sign(pl.c);
                detail::HPointVert hv[3] = {
                    detail::make_hpoint_vert(geom::to_homogeneous(tv[0]), dom, true, tv[0]),
                    detail::make_hpoint_vert(geom::to_homogeneous(tv[1]), dom, true, tv[1]),
                    detail::make_hpoint_vert(geom::to_homogeneous(tv[2]), dom, true, tv[2])};
                geom::HPointD q{};
                if (detail::try_tri_interior_hpoint(hv[0], hv[1], hv[2], pl, dom, ccw_s, &q)) {
                    uq.push_back(gpu::GpuRayQuery{q, pl});
                    uq_tri.push_back(ti);
                }
            }
            if (!uq.empty()) {
                std::vector<std::int32_t> g_wf(uq.size() * n_src, 0);
                std::vector<std::int32_t> g_wb(uq.size() * n_src, 0);
                if (gpu::localized_classify_rays_uploaded(uq.data(), uq.size(), g_wf.data(),
                                                          g_wb.data())) {
                    ray_cnt.fetch_add(uq.size() * n_src, std::memory_order_relaxed);
                    for (std::size_t qi = 0; qi < uq_tri.size(); ++qi) {
                        const std::uint32_t ti = uq_tri[qi];
                        const std::uint32_t rs = self_dsu.find(ti);
                        if (self_rep[rs] == ti && !self_done[rs]) {
                            self_wout[rs] = g_wf[qi * n_src + s];
                            self_win[rs] = g_wb[qi * n_src + s];
                            self_done[rs] = 1;
                            ++st.untouched_patches;
                        }
                        const std::uint32_t ro = off_dsu.find(ti);
                        if (off_rep[ro] == ti) {
                            for (std::size_t i2 = 0; i2 < n_src; ++i2) {
                                if (i2 == s) continue;
                                const std::size_t slot = static_cast<std::size_t>(ro) * n_src + i2;
                                if (!off_done[slot]) {
                                    off_w[slot] = g_wf[qi * n_src + i2];
                                    off_done[slot] = 1;
                                    ++st.untouched_patches;
                                }
                            }
                        }
                    }
                }
            }
        }

        std::vector<std::int32_t> wf(n_src), wb(n_src);
        for (std::uint32_t ti : u_tris) {
            const std::uint32_t r_self = self_dsu.find(ti);
            if (!self_done[r_self]) {
                const mesh::Tri& tr = m.triangles[ti];
                const geom::IPoint tv[3] = {m.vertices[tr[0]], m.vertices[tr[1]],
                                            m.vertices[tr[2]]};
                eval_tri_winding_ip(tv, src_planes[s][ti], s, &self_wout[r_self],
                                    &self_win[r_self]);
                self_done[r_self] = 1;
                ++st.untouched_patches;
            }
            const std::uint32_t r_off = off_dsu.find(ti);
            for (std::size_t i2 = 0; i2 < n_src; ++i2) {
                if (i2 == s) {
                    wf[i2] = self_wout[r_self];
                    wb[i2] = self_win[r_self];
                } else {
                    const std::size_t slot = static_cast<std::size_t>(r_off) * n_src + i2;
                    if (!off_done[slot]) {
                        const mesh::Tri& tr = m.triangles[ti];
                        const geom::IPoint tv[3] = {m.vertices[tr[0]], m.vertices[tr[1]],
                                                    m.vertices[tr[2]]};
                        std::int32_t twf = 0, twb = 0;
                        eval_tri_winding_ip(tv, src_planes[s][ti], i2, &twf, &twb);
                        off_w[slot] = twf;
                        off_done[slot] = 1;
                        ++st.untouched_patches;
                    }
                    wf[i2] = off_w[slot];
                    wb[i2] = off_w[slot];
                }
            }
            const bool in_f = indicator.eval(wf);
            const bool in_b = indicator.eval(wb);
            if (in_f == in_b) continue;

            untouched_emit.push_back(UntouchedEmit{static_cast<std::uint32_t>(s), ti, in_f});
        }
    }
    st.ms_untouched = lap(t_stage);

    // ---- 4. Colliding 三角形（~5-8%）の正準平面グルーピング & 並列厳密 2D CDT ----
    PlaneTable table;
    struct PlaneWork {
        PlaneId sup = kNoPlane;
        std::vector<detail::CdtOrigTri> orig_tris;
        std::vector<std::pair<std::uint32_t, std::uint32_t>> tri_refs;  // (src, ti)
        std::vector<detail::CdtConstraintSeg> raw_segs;
    };
    std::vector<PlaneWork> plane_works;
    std::vector<std::uint32_t> sup_to_work;
    std::vector<PlaneId> tri_sup(total_tris, kNoPlane);

    // 4a. 全 Colliding 三角形の支持平面 + 辺平面を正準登録（逐次・全衝突面 ~5-8% のみなので数 ms）
    for (std::size_t s = 0; s < n_src; ++s) {
        const mesh::TriMesh& m = sources[s];
        const std::size_t nt = m.triangles.size();
        for (std::uint32_t ti = 0; ti < static_cast<std::uint32_t>(nt); ++ti) {
            const std::size_t gti = src_off[s] + ti;
            if (!is_colliding[gti]) continue;
            const PlaneRef pref = table.intern(src_planes[s][ti]);
            tri_sup[gti] = pref.id;
            if (pref.id >= sup_to_work.size()) sup_to_work.resize(pref.id + 1, 0xFFFFFFFFu);
            if (sup_to_work[pref.id] == 0xFFFFFFFFu) {
                sup_to_work[pref.id] = static_cast<std::uint32_t>(plane_works.size());
                PlaneWork pw;
                pw.sup = pref.id;
                plane_works.push_back(std::move(pw));
            }
            PlaneWork& pw = plane_works[sup_to_work[pref.id]];
            const mesh::Tri& tr = m.triangles[ti];
            detail::CdtOrigTri ot;
            ot.v[0] = m.vertices[tr[0]];
            ot.v[1] = m.vertices[tr[1]];
            ot.v[2] = m.vertices[tr[2]];
            ot.src = static_cast<std::uint32_t>(s);
            ot.tag = ti;
            ot.flipped = pref.flipped;
            pw.orig_tris.push_back(ot);
            pw.tri_refs.emplace_back(static_cast<std::uint32_t>(s), ti);

            // Edge planes are built lazily inside parallel run_plane_cdt only when general CDT is
            // needed.
        }
    }

    // 4b. 横断衝突ペアの厳密交差線分抽出 + 並列 2D 厳密 CDT + シームパッチ代表点構築
    st.active_planes = plane_works.size();
    std::vector<std::vector<EmittedTri>> plane_emits(plane_works.size());
    std::atomic<std::size_t> cdt_sub_cnt{0};
    std::atomic<std::size_t> seam_patch_cnt{0};

    struct PlaneCdtData {
        detail::CdtResult cdt;
        std::vector<std::uint32_t> tri_root;
        std::vector<std::uint32_t> roots;
        std::vector<geom::HPointD> rep_q;
        std::vector<std::uint8_t> rep_have_h;
        std::vector<detail::HPointWide> rep_bw;
        geom::PlaneD pl_sup{};
    };
    std::vector<PlaneCdtData> plane_cdts(plane_works.size());

    auto run_plane_cdt = [&](std::size_t wi, unsigned) {
        PlaneWork& pw = plane_works[wi];
        PlaneCdtData& pd = plane_cdts[wi];
        const geom::PlaneD& pl_sup = table.at(pw.sup);
        pd.pl_sup = pl_sup;
        const geom::Axis dom = detail::tri_dominant_axis(pl_sup);
        const int ccw_s = (dom == geom::Axis::X)   ? arith::sign(pl_sup.a)
                          : (dom == geom::Axis::Y) ? arith::sign(pl_sup.b)
                                                   : arith::sign(pl_sup.c);

        std::vector<detail::CdtConstraintSeg> trans_segs;
        for (const auto& [sA, tiA] : pw.tri_refs) {
            const std::size_t gA = src_off[sA] + tiA;
            const mesh::TriMesh& mA = sources[sA];
            const mesh::Tri& tA = mA.triangles[tiA];
            const geom::IPoint a[3] = {mA.vertices[tA[0]], mA.vertices[tA[1]], mA.vertices[tA[2]]};
            const geom::PlaneD& plA = src_planes[sA][tiA];
            const geom::detail::PlaneApprox& apA = src_papprox[sA][tiA];

            for (const ColliderRef& cr : colliders[gA]) {
                if (cr.rel != detail::TriTriRel::Transversal) continue;
                const std::size_t gB = src_off[cr.src] + cr.tri;
                const PlaneId supB = tri_sup[gB];
                if (supB == pw.sup || supB == kNoPlane) continue;
                const mesh::TriMesh& mB = sources[cr.src];
                const mesh::Tri& tB = mB.triangles[cr.tri];
                const geom::IPoint b[3] = {mB.vertices[tB[0]], mB.vertices[tB[1]],
                                           mB.vertices[tB[2]]};
                geom::LpiPoint l0{}, l1{};
                bool ip0_flag = false, ip1_flag = false;
                geom::IPoint ip0_v{}, ip1_v{};
                if (detail::tri_tri_segment_lpi(a, plA, apA, b, src_planes[cr.src][cr.tri],
                                                src_papprox[cr.src][cr.tri], &l0, &l1, &ip0_flag,
                                                &ip0_v, &ip1_flag, &ip1_v)) {
                    detail::CdtConstraintSeg cs;
                    cs.lpi0 = l0;
                    cs.lpi1 = l1;
                    cs.p0_ip = ip0_flag;
                    cs.p1_ip = ip1_flag;
                    cs.ip0 = ip0_v;
                    cs.ip1 = ip1_v;
                    cs.p0_lpi = !ip0_flag;
                    cs.p1_lpi = !ip1_flag;
                    cs.cut_plane = supB;
                    trans_segs.push_back(cs);
                }
            }
        }

        // Exact 1-Chord Single-Triangle Fast Split (~150ns vs ~8us general 2D CDT):
        // When a single original triangle is split by 1 chord whose endpoints lie strictly inside
        // 2 distinct edges, emit the exact 3 CCW sub-triangles and 2 patches directly!
        bool fast_done = false;
        std::vector<std::uint32_t> best_tri;
        if (pw.orig_tris.size() == 1 && trans_segs.size() == 1 && ccw_s != 0) {
            const auto& ot = pw.orig_tris[0];
            const auto& cs = trans_segs[0];
            detail::HPointVert tv[3] = {
                detail::make_hpoint_vert(geom::to_homogeneous(ot.v[0]), dom, true, ot.v[0]),
                detail::make_hpoint_vert(geom::to_homogeneous(ot.v[1]), dom, true, ot.v[1]),
                detail::make_hpoint_vert(geom::to_homogeneous(ot.v[2]), dom, true, ot.v[2]),
            };
            auto o2d = [&](const detail::HPointVert& x, const detail::HPointVert& y,
                           const detail::HPointVert& z) noexcept {
                return detail::orient2d_hv(x, y, z, dom) * ccw_s;
            };
            if (o2d(tv[0], tv[1], tv[2]) < 0) std::swap(tv[1], tv[2]);
            const detail::HPointVert hp0 =
                detail::make_hpoint_vert(cs.p0, dom, cs.p0_ip, cs.ip0, cs.p0_lpi, cs.lpi0);
            const detail::HPointVert hp1 =
                detail::make_hpoint_vert(cs.p1, dom, cs.p1_ip, cs.ip1, cs.p1_lpi, cs.lpi1);
            auto strict_edge_of = [&](const detail::HPointVert& p) noexcept -> int {
                const int s0 = o2d(tv[0], tv[1], p);
                const int s1 = o2d(tv[1], tv[2], p);
                const int s2 = o2d(tv[2], tv[0], p);
                if (s0 == 0 && s1 > 0 && s2 > 0) return 0;
                if (s1 == 0 && s2 > 0 && s0 > 0) return 1;
                if (s2 == 0 && s0 > 0 && s1 > 0) return 2;
                return -1;
            };
            const int e0 = strict_edge_of(hp0);
            const int e1 = strict_edge_of(hp1);
            if (e0 >= 0 && e1 >= 0 && e0 != e1) {
                // Find corner k shared by edges e0 and e1: edges incident to k are k and (k+2)%3.
                int k = -1;
                detail::HPointVert q0{}, q1{};
                for (int c = 0; c < 3; ++c) {
                    const int ep = (c + 2) % 3;
                    if (e0 == c && e1 == ep) {
                        k = c;
                        q0 = hp0;
                        q1 = hp1;
                        break;
                    }
                    if (e1 == c && e0 == ep) {
                        k = c;
                        q0 = hp1;
                        q1 = hp0;
                        break;
                    }
                }
                if (k >= 0) {
                    const int k1 = (k + 1) % 3;
                    const int k2 = (k + 2) % 3;
                    pd.cdt.verts = {tv[k], tv[k1], tv[k2], q0, q1};
                    // Patch 0: corner tri (0, 3, 4); Patch 1: quad (3, 1, 2) + (3, 2, 4)
                    pd.cdt.tris = {{0u, 3u, 4u}, {3u, 1u, 2u}, {3u, 2u, 4u}};
                    pd.cdt.tri_const_mask = {7u, 5u, 6u};
                    pd.tri_root = {0u, 1u, 1u};
                    pd.roots = {0u, 1u};
                    const auto area2 = [&](std::uint32_t a, std::uint32_t b, std::uint32_t c) {
                        const auto& pa = pd.cdt.verts[a];
                        const auto& pb = pd.cdt.verts[b];
                        const auto& pc = pd.cdt.verts[c];
                        return std::abs((pb.u - pa.u) * (pc.v - pa.v) -
                                        (pb.v - pa.v) * (pc.u - pa.u));
                    };
                    best_tri = {0u, (area2(3, 1, 2) >= area2(3, 2, 4)) ? 1u : 2u};
                    cdt_sub_cnt.fetch_add(3u, std::memory_order_relaxed);
                    seam_patch_cnt.fetch_add(2u, std::memory_order_relaxed);
                    fast_done = true;
                }
            }
        }

        if (!fast_done) {
            PlaneTable local_table;
            std::vector<detail::CdtConstraintSeg> all_segs;
            all_segs.reserve(pw.orig_tris.size() * 3 + trans_segs.size());
            for (const auto& ot : pw.orig_tris) {
                for (int k = 0; k < 3; ++k) {
                    const geom::IPoint& e0 = ot.v[k];
                    const geom::IPoint& e1 = ot.v[(k + 1) % 3];
                    const PlaneId ep_id =
                        local_table.intern(geom::plane_from_edge(e0, e1, pl_sup)).id;
                    detail::CdtConstraintSeg cs;
                    cs.p0 = geom::to_homogeneous(e0);
                    cs.p1 = geom::to_homogeneous(e1);
                    cs.cut_plane = ep_id;
                    cs.p0_ip = true;
                    cs.p1_ip = true;
                    cs.ip0 = e0;
                    cs.ip1 = e1;
                    all_segs.push_back(cs);
                }
            }
            for (detail::CdtConstraintSeg cs : trans_segs) {
                if (cs.cut_plane != kNoPlane) {
                    cs.cut_plane = local_table.intern(table.at(cs.cut_plane)).id;
                }
                all_segs.push_back(cs);
            }

            pd.cdt = detail::build_cdt_2d_on_plane(pl_sup, local_table, pw.orig_tris, all_segs);
            const std::size_t n_sub = pd.cdt.tris.size();
            if (n_sub == 0) return;
            cdt_sub_cnt.fetch_add(n_sub, std::memory_order_relaxed);

            detail::PatchDsu pdsu(n_sub);
            struct EdgeRef {
                std::uint32_t u, v, tri;
            };
            std::vector<EdgeRef> non_const;
            non_const.reserve(n_sub * 3);
            for (std::uint32_t t = 0; t < static_cast<std::uint32_t>(n_sub); ++t) {
                for (int k = 0; k < 3; ++k) {
                    if ((pd.cdt.tri_const_mask[t] & (1u << k)) != 0) continue;
                    std::uint32_t u = pd.cdt.tris[t][k];
                    std::uint32_t v = pd.cdt.tris[t][(k + 1) % 3];
                    if (u > v) std::swap(u, v);
                    non_const.push_back(EdgeRef{u, v, t});
                }
            }
            std::sort(non_const.begin(), non_const.end(), [](const EdgeRef& x, const EdgeRef& y) {
                return std::tie(x.u, x.v) < std::tie(y.u, y.v);
            });
            for (std::size_t i = 0; i + 1 < non_const.size(); ++i) {
                if (non_const[i].u == non_const[i + 1].u && non_const[i].v == non_const[i + 1].v) {
                    pdsu.unite(non_const[i].tri, non_const[i + 1].tri);
                }
            }

            pd.tri_root.resize(n_sub);
            best_tri.assign(n_sub, 0xFFFFFFFFu);
            std::vector<double> best_area(n_sub, -1.0);
            for (std::uint32_t t = 0; t < static_cast<std::uint32_t>(n_sub); ++t) {
                const std::uint32_t r = pdsu.find(t);
                pd.tri_root[t] = r;
                const auto& tv = pd.cdt.tris[t];
                const auto& v0 = pd.cdt.verts[tv[0]];
                const auto& v1 = pd.cdt.verts[tv[1]];
                const auto& v2 = pd.cdt.verts[tv[2]];
                const double area =
                    std::abs((v1.u - v0.u) * (v2.v - v0.v) - (v1.v - v0.v) * (v2.u - v0.u));
                if (best_tri[r] == 0xFFFFFFFFu) {
                    pd.roots.push_back(r);
                    best_tri[r] = t;
                    best_area[r] = area;
                } else if (area > best_area[r]) {
                    best_tri[r] = t;
                    best_area[r] = area;
                }
            }
            seam_patch_cnt.fetch_add(pd.roots.size(), std::memory_order_relaxed);
        }

        const std::size_t nr = pd.roots.size();
        pd.rep_q.resize(nr);
        pd.rep_have_h.assign(nr, 0);
        pd.rep_bw.resize(nr);
        for (std::size_t ri = 0; ri < nr; ++ri) {
            const std::uint32_t rt = best_tri[pd.roots[ri]];
            const auto& tv = pd.cdt.tris[rt];
            const auto& v0 = pd.cdt.verts[tv[0]];
            const auto& v1 = pd.cdt.verts[tv[1]];
            const auto& v2 = pd.cdt.verts[tv[2]];
            geom::HPointD q{};
            if (detail::try_tri_interior_hpoint(v0, v1, v2, pl_sup, dom, ccw_s, &q)) {
                pd.rep_q[ri] = q;
                pd.rep_have_h[ri] = 1;
            } else {
                pd.rep_bw[ri] = detail::exact_barycenter_wide(v0.h, v1.h, v2.h);
                wide_cnt.fetch_add(1, std::memory_order_relaxed);
            }
        }
    };

    if (nthreads > 1 && plane_works.size() >= 8) {
        pool.run(plane_works.size(), run_plane_cdt, 1);
    } else {
        for (std::size_t wi = 0; wi < plane_works.size(); ++wi) run_plane_cdt(wi, 0u);
    }
    st.ms_cdt = lap(t_stage);

    // ---- 5. シームパッチ一括厳密巻き数分類（VRAM 常駐 GPU または並列 CPU）----
    struct SeamJob {
        std::uint32_t wi;
        std::uint32_t ri;
        std::uint32_t qidx;  // 0xFFFFFFFFu == wide_bary CPU fallback
    };
    std::vector<SeamJob> jobs;
    std::vector<gpu::GpuRayQuery> h_queries;
    for (std::size_t wi = 0; wi < plane_cdts.size(); ++wi) {
        const auto& pd = plane_cdts[wi];
        for (std::size_t ri = 0; ri < pd.roots.size(); ++ri) {
            if (pd.rep_have_h[ri]) {
                const std::uint32_t qidx = static_cast<std::uint32_t>(h_queries.size());
                h_queries.push_back(gpu::GpuRayQuery{pd.rep_q[ri], pd.pl_sup});
                jobs.push_back(
                    SeamJob{static_cast<std::uint32_t>(wi), static_cast<std::uint32_t>(ri), qidx});
            } else {
                jobs.push_back(SeamJob{static_cast<std::uint32_t>(wi),
                                       static_cast<std::uint32_t>(ri), 0xFFFFFFFFu});
            }
        }
    }

    const std::size_t n_hq = h_queries.size();
    std::vector<std::int32_t> hq_wf(n_hq * n_src, 0);
    std::vector<std::int32_t> hq_wb(n_hq * n_src, 0);
    bool gpu_cls_done = false;
    if (gpu_ready && n_hq > 0 && (n_hq * n_src >= 256 || opt.gpu_min_tris <= 64)) {
        gpu_cls_done = gpu::localized_classify_rays_uploaded(h_queries.data(), n_hq, hq_wf.data(),
                                                             hq_wb.data());
        if (gpu_cls_done) {
            ray_cnt.fetch_add(n_hq * n_src, std::memory_order_relaxed);
        }
    }
    if (!gpu_cls_done && n_hq > 0) {
        auto eval_hq = [&](std::size_t qi, unsigned) {
            const auto& q = h_queries[qi];
            for (std::size_t i2 = 0; i2 < n_src; ++i2) {
                int wo = 0, cf = 0, cb = 0;
                eval_winding_exact(i2, q.pt, q.ref, &wo, &cf, &cb);
                hq_wf[qi * n_src + i2] = wo + cf;
                hq_wb[qi * n_src + i2] = wo + cb;
            }
            ray_cnt.fetch_add(n_src, std::memory_order_relaxed);
        };
        if (nthreads > 1 && n_hq >= 16) {
            pool.run(n_hq, eval_hq);
        } else {
            for (std::size_t qi = 0; qi < n_hq; ++qi) eval_hq(qi, 0u);
        }
    }

    // 平面ごとのシームパッチ決定と出力三角形の生成
    std::vector<std::vector<std::int8_t>> plane_root_emit(plane_cdts.size());
    for (std::size_t wi = 0; wi < plane_cdts.size(); ++wi) {
        plane_root_emit[wi].assign(plane_cdts[wi].cdt.tris.size(), 0);
    }
    std::vector<std::int32_t> wf_tmp(n_src), wb_tmp(n_src);
    for (const SeamJob& jb : jobs) {
        const auto& pd = plane_cdts[jb.wi];
        const std::uint32_t r = pd.roots[jb.ri];
        if (jb.qidx != 0xFFFFFFFFu) {
            for (std::size_t i2 = 0; i2 < n_src; ++i2) {
                wf_tmp[i2] = hq_wf[static_cast<std::size_t>(jb.qidx) * n_src + i2];
                wb_tmp[i2] = hq_wb[static_cast<std::size_t>(jb.qidx) * n_src + i2];
            }
        } else {
            for (std::size_t i2 = 0; i2 < n_src; ++i2) {
                int wo = 0, cf = 0, cb = 0;
                detail::winding_split_wide(sources[i2], pd.rep_bw[jb.ri], pd.pl_sup, src_planes[i2],
                                           &wo, &cf, &cb);
                wf_tmp[i2] = wo + cf;
                wb_tmp[i2] = wo + cb;
            }
            ray_cnt.fetch_add(n_src, std::memory_order_relaxed);
        }
        const bool in_f = indicator.eval(wf_tmp);
        const bool in_b = indicator.eval(wb_tmp);
        if (in_f != in_b) {
            plane_root_emit[jb.wi][r] =
                in_f ? static_cast<std::int8_t>(-1) : static_cast<std::int8_t>(+1);
        }
    }

    for (std::size_t wi = 0; wi < plane_cdts.size(); ++wi) {
        const auto& pw = plane_works[wi];
        const auto& pd = plane_cdts[wi];
        const std::size_t n_sub = pd.cdt.tris.size();
        if (n_sub == 0) continue;
        const auto& comp_emit = plane_root_emit[wi];
        auto& emit = plane_emits[wi];
        emit.reserve(n_sub);
        const geom::PlaneD neg_pl{arith::neg(pd.pl_sup.a), arith::neg(pd.pl_sup.b),
                                  arith::neg(pd.pl_sup.c), arith::neg(pd.pl_sup.d)};
        const geom::Axis dom = detail::tri_dominant_axis(pd.pl_sup);
        auto proj2 = [dom](double x, double y, double z) noexcept -> std::array<double, 2> {
            if (dom == geom::Axis::X) return {y, z};
            if (dom == geom::Axis::Y) return {z, x};
            return {x, y};
        };
        auto find_orig_tri = [&](const std::array<std::uint32_t, 3>& tv,
                                 std::int8_t dir) -> std::pair<int, std::uint32_t> {
            if (pw.orig_tris.empty()) return {-1, static_cast<std::uint32_t>(-1)};
            if (pw.orig_tris.size() == 1) {
                return {static_cast<int>(pw.orig_tris[0].src), pw.orig_tris[0].tag};
            }
            // Match sub-triangle centroid against coplanar original triangles on this plane.
            double cx = 0.0, cy = 0.0, cz = 0.0;
            for (int k = 0; k < 3; ++k) {
                const auto& hv = pd.cdt.verts[tv[k]];
                if (hv.is_ipoint) {
                    cx += static_cast<double>(hv.ip.x);
                    cy += static_cast<double>(hv.ip.y);
                    cz += static_cast<double>(hv.ip.z);
                } else {
                    const double iw = 1.0 / detail::approx(hv.h.w);
                    cx += detail::approx(hv.h.x) * iw;
                    cy += detail::approx(hv.h.y) * iw;
                    cz += detail::approx(hv.h.z) * iw;
                }
            }
            const auto cp = proj2(cx / 3.0, cy / 3.0, cz / 3.0);
            int best_src = static_cast<int>(pw.orig_tris[0].src);
            std::uint32_t best_tag = pw.orig_tris[0].tag;
            double best_margin = -1e300;
            bool best_orient_match = false;
            for (const auto& ot : pw.orig_tris) {
                const auto p0 =
                    proj2(static_cast<double>(ot.v[0].x), static_cast<double>(ot.v[0].y),
                          static_cast<double>(ot.v[0].z));
                const auto p1 =
                    proj2(static_cast<double>(ot.v[1].x), static_cast<double>(ot.v[1].y),
                          static_cast<double>(ot.v[1].z));
                const auto p2 =
                    proj2(static_cast<double>(ot.v[2].x), static_cast<double>(ot.v[2].y),
                          static_cast<double>(ot.v[2].z));
                const double area2 =
                    (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0]);
                if (std::abs(area2) <= 1e-18) continue;
                const double inv = 1.0 / area2;
                const double u =
                    ((p1[0] - cp[0]) * (p2[1] - cp[1]) - (p1[1] - cp[1]) * (p2[0] - cp[0])) * inv;
                const double v =
                    ((p2[0] - cp[0]) * (p0[1] - cp[1]) - (p2[1] - cp[1]) * (p0[0] - cp[0])) * inv;
                const double w = 1.0 - u - v;
                const double margin = std::min({u, v, w});
                const bool orient_match = (dir > 0) ? !ot.flipped : ot.flipped;
                const bool inside = (margin >= -1e-6);
                const bool best_inside = (best_margin >= -1e-6);
                if ((inside && !best_inside) ||
                    (inside && best_inside && orient_match && !best_orient_match) ||
                    (!inside && !best_inside && margin > best_margin)) {
                    best_margin = margin;
                    best_orient_match = orient_match;
                    best_src = static_cast<int>(ot.src);
                    best_tag = ot.tag;
                }
            }
            return {best_src, best_tag};
        };

        for (std::size_t t = 0; t < n_sub; ++t) {
            const std::int8_t dir = comp_emit[pd.tri_root[t]];
            if (dir == 0) continue;
            const auto& tv = pd.cdt.tris[t];
            EmittedTri et{};
            const auto [orig_src, orig_tag] = find_orig_tri(tv, dir);
            et.src = orig_src;
            et.tag = orig_tag;
            if (dir > 0) {
                for (int k = 0; k < 3; ++k) {
                    et.v[k] = pd.cdt.verts[tv[k]].h;
                    et.is_ip[k] = pd.cdt.verts[tv[k]].is_ipoint;
                    et.ip[k] = pd.cdt.verts[tv[k]].ip;
                }
                et.outward_plane = pd.pl_sup;
            } else {
                const int ord[3] = {0, 2, 1};
                for (int k = 0; k < 3; ++k) {
                    et.v[k] = pd.cdt.verts[tv[ord[k]]].h;
                    et.is_ip[k] = pd.cdt.verts[tv[ord[k]]].is_ipoint;
                    et.ip[k] = pd.cdt.verts[tv[ord[k]]].ip;
                }
                et.outward_plane = neg_pl;
            }
            emit.push_back(et);
        }
    }

    st.cdt_subtris = cdt_sub_cnt.load(std::memory_order_relaxed);
    st.seam_patches = seam_patch_cnt.load(std::memory_order_relaxed);
    st.raycasts = ray_cnt.load(std::memory_order_relaxed);
    st.wide_bary_fallbacks = wide_cnt.load(std::memory_order_relaxed);
    st.ms_classify = lap(t_stage);

    // ---- 5. 大域頂点重複排除 & 閉 2-多様体接触分裂（split_contacts）----
    std::size_t est_tris = untouched_emit.size();
    for (const auto& pv : plane_emits) est_tris += pv.size();
    out.vertices.reserve(est_tris / 2 + 64);
    out.triangles.reserve(est_tris);
    out.tri_src.reserve(est_tris);
    out.tri_tag.reserve(est_tris);
    std::vector<geom::PlaneD> tri_normal;
    tri_normal.reserve(est_tris);

    // 厳密頂点索引: (a) 整数 IPoint 高速フラット開番地ハッシュ + (b) 一般 HPointD 1/64 量子化
    struct FlatIPointMap {
        enum : std::uint32_t { kEmpty = 0xFFFFFFFFu };
        struct Slot {
            geom::IPoint key{0, 0, 0};
            std::uint32_t val = kEmpty;
        };
        std::vector<Slot> tab;
        std::size_t mask = 0;
        std::size_t count = 0;

        static std::size_t hash_ip(const geom::IPoint& p) noexcept {
            std::uint64_t h = static_cast<std::uint64_t>(p.x) * 0x9E3779B97F4A7C15ULL;
            h ^= static_cast<std::uint64_t>(p.y) * 0xBF58476D1CE4E5B9ULL;
            h ^= static_cast<std::uint64_t>(p.z) * 0x94D049BB133111EBULL;
            return static_cast<std::size_t>(h ^ (h >> 30));
        }

        void reserve(std::size_t expected) {
            std::size_t cap = 64;
            while (cap < expected * 2) cap <<= 1;
            if (cap <= tab.size()) return;
            std::vector<Slot> old = std::move(tab);
            tab.assign(cap, Slot{});
            mask = cap - 1;
            count = 0;
            for (const Slot& s : old) {
                if (s.val != kEmpty) emplace(s.key, s.val);
            }
        }

        std::uint32_t find_val(const geom::IPoint& k) const noexcept {
            if (tab.empty()) return kEmpty;
            std::size_t idx = hash_ip(k) & mask;
            while (true) {
                const Slot& s = tab[idx];
                if (s.val == kEmpty) return kEmpty;
                if (s.key.x == k.x && s.key.y == k.y && s.key.z == k.z) return s.val;
                idx = (idx + 1) & mask;
            }
        }

        void emplace(const geom::IPoint& k, std::uint32_t v) {
            if ((count + 1) * 2 > tab.size()) {
                reserve(std::max<std::size_t>(32, tab.size()));
            }
            std::size_t idx = hash_ip(k) & mask;
            while (true) {
                Slot& s = tab[idx];
                if (s.val == kEmpty) {
                    s.key = k;
                    s.val = v;
                    ++count;
                    return;
                }
                if (s.key.x == k.x && s.key.y == k.y && s.key.z == k.z) return;
                idx = (idx + 1) & mask;
            }
        }
    };
    FlatIPointMap ip_map;
    std::unordered_map<std::int64_t, std::vector<std::uint32_t>> hp_grid;
    ip_map.reserve(est_tris / 2 + 64);

    auto cell_key = [](std::int64_t qx, std::int64_t qy, std::int64_t qz) noexcept {
        std::uint64_t h = static_cast<std::uint64_t>(qx) * 0x9E3779B97F4A7C15ULL;
        h ^= static_cast<std::uint64_t>(qy) * 0xBF58476D1CE4E5B9ULL;
        h ^= static_cast<std::uint64_t>(qz) * 0x94D049BB133111EBULL;
        return static_cast<std::int64_t>(h ^ (h >> 30));
    };

    auto intern_global = [&](const geom::HPointD& h_in, bool is_ip,
                             const geom::IPoint& ip) -> std::uint32_t {
        if (is_ip) {
            const std::uint32_t hit = ip_map.find_val(ip);
            if (hit != FlatIPointMap::kEmpty) return hit;
            const geom::HPointD h = geom::to_homogeneous(ip);
            if (!hp_grid.empty()) {
                const std::int64_t qx = static_cast<std::int64_t>(ip.x) * 64;
                const std::int64_t qy = static_cast<std::int64_t>(ip.y) * 64;
                const std::int64_t qz = static_cast<std::int64_t>(ip.z) * 64;
                for (int dx = -1; dx <= 1; ++dx) {
                    for (int dy = -1; dy <= 1; ++dy) {
                        for (int dz = -1; dz <= 1; ++dz) {
                            const auto gi = hp_grid.find(cell_key(qx + dx, qy + dy, qz + dz));
                            if (gi == hp_grid.end()) continue;
                            for (std::uint32_t id : gi->second) {
                                if (detail::hpoint_eq(out.vertices[id], h)) {
                                    ip_map.emplace(ip, id);
                                    return id;
                                }
                            }
                        }
                    }
                }
            }
            const auto id = static_cast<std::uint32_t>(out.vertices.size());
            out.vertices.push_back(h);
            ip_map.emplace(ip, id);
            return id;
        }
        const geom::HPointD h = detail::normalize_hpoint_pos_w(h_in);
        const double inv_w = 1.0 / detail::approx(h.w);
        const double x = detail::approx(h.x) * inv_w;
        const double y = detail::approx(h.y) * inv_w;
        const double z = detail::approx(h.z) * inv_w;
        // 3 平面交点が偶然既存の整数頂点に一致するケースを O(1) で厳密捕捉
        const double rx = std::round(x), ry = std::round(y), rz = std::round(z);
        if (std::abs(x - rx) < 1e-4 && std::abs(y - ry) < 1e-4 && std::abs(z - rz) < 1e-4 &&
            std::abs(rx) <= static_cast<double>(kCoordMax) &&
            std::abs(ry) <= static_cast<double>(kCoordMax) &&
            std::abs(rz) <= static_cast<double>(kCoordMax)) {
            const geom::IPoint cand{static_cast<std::int32_t>(rx), static_cast<std::int32_t>(ry),
                                    static_cast<std::int32_t>(rz)};
            const std::uint32_t hit = ip_map.find_val(cand);
            if (hit != FlatIPointMap::kEmpty && detail::hpoint_eq(out.vertices[hit], h)) {
                return hit;
            }
        }
        const std::int64_t qx = static_cast<std::int64_t>(std::floor(x * 64.0));
        const std::int64_t qy = static_cast<std::int64_t>(std::floor(y * 64.0));
        const std::int64_t qz = static_cast<std::int64_t>(std::floor(z * 64.0));
        for (int dx = -1; dx <= 1; ++dx) {
            for (int dy = -1; dy <= 1; ++dy) {
                for (int dz = -1; dz <= 1; ++dz) {
                    const auto gi = hp_grid.find(cell_key(qx + dx, qy + dy, qz + dz));
                    if (gi == hp_grid.end()) continue;
                    for (std::uint32_t id : gi->second) {
                        if (detail::hpoint_eq(out.vertices[id], h)) return id;
                    }
                }
            }
        }
        const auto id = static_cast<std::uint32_t>(out.vertices.size());
        out.vertices.push_back(h);
        hp_grid[cell_key(qx, qy, qz)].push_back(id);
        return id;
    };

    auto push_emitted = [&](const EmittedTri& et) {
        const std::uint32_t i0 = intern_global(et.v[0], et.is_ip[0], et.ip[0]);
        const std::uint32_t i1 = intern_global(et.v[1], et.is_ip[1], et.ip[1]);
        const std::uint32_t i2 = intern_global(et.v[2], et.is_ip[2], et.ip[2]);
        if (i0 == i1 || i1 == i2 || i2 == i0) return;
        out.triangles.push_back(mesh::Tri{i0, i1, i2});
        out.tri_src.push_back(et.src);
        out.tri_tag.push_back(et.tag);
        tri_normal.push_back(et.outward_plane);
    };

    // Untouched 三角形: (s, local_vid) ごとの O(1) フラット表で重複探索ゼロ!
    // まず衝突シーム三角形を先に登録して hp_grid へ入れるのは非 IPoint のみで十分。
    // IPoint 同士は ip_map で O(1) 厳密一致（整数座標は HPointD(x,y,z,1) と 1対1）。
    std::vector<std::vector<std::uint32_t>> src_vmap(n_src);
    for (std::size_t s = 0; s < n_src; ++s) {
        src_vmap[s].assign(sources[s].vertices.size(), 0xFFFFFFFFu);
    }
    auto intern_ip_fast = [&](std::uint32_t s, std::uint32_t lvid) -> std::uint32_t {
        std::uint32_t& cached = src_vmap[s][lvid];
        if (cached != 0xFFFFFFFFu) return cached;
        const geom::IPoint& ip = sources[s].vertices[lvid];
        const std::uint32_t hit = ip_map.find_val(ip);
        if (hit != FlatIPointMap::kEmpty) {
            cached = hit;
            return cached;
        }
        const auto id = static_cast<std::uint32_t>(out.vertices.size());
        out.vertices.push_back(geom::to_homogeneous(ip));
        ip_map.emplace(ip, id);
        cached = id;
        return id;
    };
    for (const UntouchedEmit& ue : untouched_emit) {
        const mesh::Tri& tr = sources[ue.s].triangles[ue.ti];
        const std::uint32_t i0 = intern_ip_fast(ue.s, tr[0]);
        const std::uint32_t i1 = intern_ip_fast(ue.s, ue.flip ? tr[2] : tr[1]);
        const std::uint32_t i2 = intern_ip_fast(ue.s, ue.flip ? tr[1] : tr[2]);
        if (i0 == i1 || i1 == i2 || i2 == i0) continue;
        out.triangles.push_back(mesh::Tri{i0, i1, i2});
        out.tri_src.push_back(static_cast<int>(ue.s));
        out.tri_tag.push_back(ue.ti);
        geom::PlaneD pl = src_planes[ue.s][ue.ti];
        if (ue.flip) {
            pl.a = arith::neg(pl.a);
            pl.b = arith::neg(pl.b);
            pl.c = arith::neg(pl.c);
            pl.d = arith::neg(pl.d);
        }
        tri_normal.push_back(pl);
    }
    // 衝突シームの頂点のみ hp_grid に投入（非整数 HPointD が既存整数頂点と一致する稀なケースも
    // 整数丸め＋ip_map 厳密確認で O(1) 捕捉 → 全 Untouched 頂点を hp_grid に入れる必要ゼロ!）
    for (const auto& pv : plane_emits) {
        for (const EmittedTri& et : pv) push_emitted(et);
    }

    if (opt.split_contacts && !out.triangles.empty()) {
        std::vector<std::uint32_t> origin;
        mesh::SplitOptions sopt;
        sopt.radial_sort = opt.radial_sort;
        mesh::RadialGeom rg;
        rg.vertices = &out.vertices;
        rg.normal = &tri_normal;
        out.triangles =
            mesh::split_contacts(out.triangles, out.vertices.size(), &origin, nullptr, nullptr,
                                 nullptr, &pool, sopt, opt.radial_sort ? &rg : nullptr);
        for (std::uint32_t o : origin) out.vertices.push_back(out.vertices[o]);
    }

    st.ms_assemble = lap(t_stage);
    st.ms_total = std::chrono::duration_cast<std::chrono::duration<double, std::milli>>(
                      Clock::now() - t_enter)
                      .count();
    if (stats != nullptr) *stats = st;
    return out;
}

/// 複数の世代 0 整数メッシュ `sources` と任意指示関数 `indicator` に対する
/// 衝突局所化厳密ブール演算（コピーなしポインタ版への薄いラッパ）。
inline SoupMesh localized_boolean_nary(const std::vector<mesh::TriMesh>& sources,
                                       const std::vector<std::uint8_t>& nsi,
                                       const Indicator& indicator, const LocalizedOptions& opt = {},
                                       LocalizedStats* stats = nullptr) {
    std::vector<const mesh::TriMesh*> ptrs;
    ptrs.reserve(sources.size());
    for (const auto& m : sources) ptrs.push_back(&m);
    return localized_boolean_nary_ptrs(ptrs, nsi, indicator, opt, stats);
}

/// 2 項整数メッシュ向け 衝突局所化厳密ブール演算（`TriMesh × TriMesh → SoupMesh`、ゼロコピー）。
inline SoupMesh localized_boolean_mesh(const mesh::TriMesh& A, const mesh::TriMesh& B, BoolOp op,
                                       bool nsi_a = false, bool nsi_b = false,
                                       const LocalizedOptions& opt = {},
                                       LocalizedStats* stats = nullptr) {
    const std::vector<const mesh::TriMesh*> srcs = {&A, &B};
    const std::vector<std::uint8_t> nsi = {static_cast<std::uint8_t>(nsi_a ? 1u : 0u),
                                           static_cast<std::uint8_t>(nsi_b ? 1u : 0u)};
    Indicator ia, ib;
    ia.nodes.push_back(Indicator::Node{Indicator::Kind::Source, 0u, 0u, 0u});
    ib.nodes.push_back(Indicator::Node{Indicator::Kind::Source, 0u, 0u, 0u});
    const Compose how = (op == BoolOp::Union)          ? Compose::Union
                        : (op == BoolOp::Intersection) ? Compose::Intersection
                                                       : Compose::Difference;
    const Indicator ind = compose(ia, ib, 1u, how);
    return localized_boolean_nary_ptrs(srcs, nsi, ind, opt, stats);
}

}  // namespace krisite::csg

#endif  // KRISITE_CSG_LOCALIZED_BOOLEAN_HPP
