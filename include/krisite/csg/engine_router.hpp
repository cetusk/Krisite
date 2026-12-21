// Krisite — Step 3 適応ハイブリッド Auto ルータ（Localized ⇄ Octree/GPU Multicut）
//
// docs/THEORY-nextgen-exact.md & formal/lean/KrisiteNextGenProofs.lean 定理 8:
// - 一般曲面・CAD・連鎖 CSG（衝突密度が局所的: max_colliders_per_tri <= 128 かつ
//   max_tris_per_plane <= 64）は Step 2+3 衝突局所化厳密エンジン（IPoint/LPI/TPI + GPU）へ直送。
// - DenseLeaf_Single6K のような極端高密度共平面・単一葉密集ケースは既存の
//   八分木 + 2 パス GPU multicut エンジンへ自動委譲し、最悪ケースでも回帰ゼロを保証する。
#ifndef KRISITE_CSG_ENGINE_ROUTER_HPP
#define KRISITE_CSG_ENGINE_ROUTER_HPP

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include "krisite/csg/boolean.hpp"
#include "krisite/csg/localized_boolean.hpp"
#include "krisite/csg/patch_propagate.hpp"
#include "krisite/csg/polysoup.hpp"
#include "krisite/csg/soup_boolean.hpp"
#include "krisite/csg/to_mesh.hpp"
#include "krisite/csg/tri_tri_exact.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::csg {

enum class BoolEngine : std::uint8_t {
    Auto = 0,
    Localized = 1,
    Octree = 2,
};

struct AutoBoolOptions {
    BoolEngine engine = BoolEngine::Auto;
    unsigned threads = 0;
    bool use_gpu = false;
    std::size_t gpu_min_tris = 2048;
    bool split_contacts = true;
    bool radial_sort = true;
    bool ray_index = true;
    /// 1 三角形あたりの AABB 重なり衝突候補上限（超過で極端高密度と判定し Octree へ自動委譲）
    std::size_t max_colliders_per_tri_localized = 128;
    /// 全入力に対する衝突比率上限（かつ衝突総数が閾値超のとき極端密集と判定）
    double max_dense_ratio_localized = 0.65;
    std::size_t min_dense_tris_threshold = 2048;
    unsigned octree_depth = 6;
    bool octree_adaptive = true;
    bool octree_early_out = true;
};

struct AutoBoolStats {
    BoolEngine chosen_engine = BoolEngine::Localized;
    std::size_t sampled_max_overlaps = 0;
    double sampled_overlap_ratio = 0.0;
    LocalizedStats localized{};
    BoolStats octree_bool{};
    ToMeshStats octree_to_mesh{};
    double ms_route = 0.0;
    double ms_total = 0.0;
};

namespace router_detail {

/// 高速 AABB 密度プローブ（O(N log N) の軽量 BVH + サンプリング判定、数 ms 未満）。
/// 1 三角形あたりの異ソース AABB 重なり度合いを計測し、極端密集（DenseLeaf 等）を検出する。
inline BoolEngine choose_engine_probe(const std::vector<const mesh::TriMesh*>& sources,
                                      const AutoBoolOptions& opt, std::size_t* out_max_ov,
                                      double* out_ov_ratio,
                                      std::vector<std::vector<octree::Aabb>>* out_aabbs = nullptr,
                                      std::vector<detail::TriAabbBvh>* out_bvhs = nullptr,
                                      par::ThreadPool* shared_pool = nullptr) {
    if (opt.engine != BoolEngine::Auto) return opt.engine;
    const std::size_t n_src = sources.size();
    std::size_t total_tris = 0;
    for (const mesh::TriMesh* m : sources) total_tris += m->triangles.size();
    if (n_src < 2 || total_tris < opt.min_dense_tris_threshold) {
        return BoolEngine::Localized;
    }

    // 各 source の三角形 AABB と全体 AABB を計算
    std::vector<std::vector<octree::Aabb>> aabbs(n_src);
    std::vector<detail::TriAabbBvh> bvhs(n_src);
    auto build_src = [&](std::size_t s, unsigned) {
        const mesh::TriMesh& m = *sources[s];
        const std::size_t nt = m.triangles.size();
        aabbs[s].resize(nt);
        for (std::size_t ti = 0; ti < nt; ++ti) {
            const mesh::Tri& tr = m.triangles[ti];
            const geom::IPoint& a = m.vertices[tr[0]];
            const geom::IPoint& b = m.vertices[tr[1]];
            const geom::IPoint& c = m.vertices[tr[2]];
            octree::Aabb bx;
            bx.lo[0] = std::min({a.x, b.x, c.x});
            bx.hi[0] = std::max({a.x, b.x, c.x});
            bx.lo[1] = std::min({a.y, b.y, c.y});
            bx.hi[1] = std::max({a.y, b.y, c.y});
            bx.lo[2] = std::min({a.z, b.z, c.z});
            bx.hi[2] = std::max({a.z, b.z, c.z});
            aabbs[s][ti] = bx;
        }
        bvhs[s].build(aabbs[s]);
    };
    if (shared_pool != nullptr && n_src >= 2 && total_tris >= 4096) {
        shared_pool->run(n_src, build_src, 1);
    } else if (opt.threads != 1 && n_src >= 2 && total_tris >= 4096) {
        par::ThreadPool bpool(static_cast<unsigned>(std::min<std::size_t>(
            n_src,
            (opt.threads == 0) ? std::max(1u, std::thread::hardware_concurrency()) : opt.threads)));
        bpool.run(n_src, build_src, 1);
    } else {
        for (std::size_t s = 0; s < n_src; ++s) build_src(s, 0u);
    }

    // 等間隔に最大 512 三角形をサンプリングして異ソース AABB 重なり次数を評価
    const std::size_t stride = std::max<std::size_t>(1, total_tris / 512);
    std::size_t max_ov = 0;
    std::size_t sampled = 0;
    std::size_t sampled_hit = 0;
    const std::size_t cap = opt.max_colliders_per_tri_localized + 1;

    std::size_t g_idx = 0;
    for (std::size_t s = 0; s < n_src; ++s) {
        const std::size_t nt = sources[s]->triangles.size();
        for (std::size_t ti = 0; ti < nt; ++ti, ++g_idx) {
            if (g_idx % stride != 0) continue;
            ++sampled;
            std::size_t cnt = 0;
            for (std::size_t s2 = 0; s2 < n_src && cnt < cap; ++s2) {
                if (s2 == s) continue;
                bvhs[s2].query_overlaps(aabbs[s][ti], [&](std::uint32_t) {
                    if (cnt < cap) ++cnt;
                });
            }
            if (cnt > 0) ++sampled_hit;
            if (cnt > max_ov) max_ov = cnt;
        }
    }
    const double ratio =
        (sampled > 0) ? (static_cast<double>(sampled_hit) / static_cast<double>(sampled)) : 0.0;
    if (out_max_ov) *out_max_ov = max_ov;
    if (out_ov_ratio) *out_ov_ratio = ratio;

    if (out_aabbs) *out_aabbs = std::move(aabbs);
    if (out_bvhs) *out_bvhs = std::move(bvhs);
    if (max_ov > opt.max_colliders_per_tri_localized && ratio >= opt.max_dense_ratio_localized) {
        return BoolEngine::Octree;
    }
    return BoolEngine::Localized;
}

}  // namespace router_detail

/// 2 項整数メッシュ向け 適応ハイブリッド厳密ブール演算（Localized ⇄ Octree/GPU 自動選択）。
inline SoupMesh boolean_mesh_auto(const mesh::TriMesh& A, const mesh::TriMesh& B, BoolOp op,
                                  bool nsi_a = false, bool nsi_b = false,
                                  const AutoBoolOptions& opt = {}, AutoBoolStats* stats = nullptr) {
    using Clock = std::chrono::steady_clock;
    const auto t0 = Clock::now();
    AutoBoolStats st{};

    const std::vector<const mesh::TriMesh*> srcs = {&A, &B};
    const std::size_t total_tris = A.triangles.size() + B.triangles.size();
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
    std::optional<par::ThreadPool> shared_pool;
    if (nthreads > 1 && opt.engine != BoolEngine::Octree) {
        shared_pool.emplace(nthreads);
    }

    std::vector<std::vector<octree::Aabb>> probe_aabbs;
    std::vector<detail::TriAabbBvh> probe_bvhs;
    st.chosen_engine = router_detail::choose_engine_probe(
        srcs, opt, &st.sampled_max_overlaps, &st.sampled_overlap_ratio, &probe_aabbs, &probe_bvhs,
        shared_pool ? &(*shared_pool) : nullptr);
    st.ms_route = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();

    SoupMesh out;
    if (st.chosen_engine == BoolEngine::Localized) {
        LocalizedOptions lo;
        lo.threads = nthreads;
        lo.split_contacts = opt.split_contacts;
        lo.radial_sort = opt.radial_sort;
        lo.ray_index = opt.ray_index;
        lo.use_gpu = opt.use_gpu;
        lo.gpu_min_tris = opt.gpu_min_tris;
        if (probe_aabbs.size() == 2 && probe_bvhs.size() == 2) {
            lo.pre_aabbs = &probe_aabbs;
            lo.pre_bvhs = &probe_bvhs;
        }
        if (shared_pool) lo.pre_pool = &(*shared_pool);
        out = localized_boolean_mesh(A, B, op, nsi_a, nsi_b, lo, &st.localized);
    } else {
        FromMeshOptions fopt;
        fopt.verify_nsi = false;
        PolySoup sa = from_mesh(A, fopt);
        PolySoup sb = from_mesh(B, fopt);
        sa.nsi.assign(1, nsi_a ? 1u : 0u);
        sb.nsi.assign(1, nsi_b ? 1u : 0u);
        BoolOptions bo;
        bo.threads = opt.threads;
        bo.use_gpu = opt.use_gpu;
        bo.depth = opt.octree_depth;
        bo.adaptive = opt.octree_adaptive;
        bo.early_out = opt.octree_early_out;
        ToMeshOptions tm;
        tm.threads = opt.threads;
        tm.use_gpu = opt.use_gpu;
        tm.split_contacts = opt.split_contacts;
        tm.radial_sort = opt.radial_sort;
        out = to_mesh(boolean(sa, sb, op, bo, &st.octree_bool), tm, &st.octree_to_mesh);
    }

    st.ms_total = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
    if (stats) *stats = st;
    return out;
}

}  // namespace krisite::csg

#endif  // KRISITE_CSG_ENGINE_ROUTER_HPP
