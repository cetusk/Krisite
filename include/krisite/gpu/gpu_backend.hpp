// Krisite — オプションの CUDA GPU バックエンド C++ 境界
//
// KRISITE_ENABLE_CUDA が未定義または 0 のとき、全関数は即座に false を返す
// ヘッダオンリースタブとなり、CUDA 依存は一切発生しません。
#ifndef KRISITE_GPU_GPU_BACKEND_HPP
#define KRISITE_GPU_GPU_BACKEND_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "krisite/geom/plane.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::gpu {

struct GpuRayItem {
    std::uint32_t tri;
    std::int32_t amax;
    std::int32_t ulo;
    std::int32_t uhi;
    std::int32_t vlo;
    std::int32_t vhi;
};

struct GpuRayAxisDesc {
    std::int64_t u0 = 0;
    std::int64_t v0 = 0;
    std::int64_t du0 = 1;
    std::int64_t dv0 = 1;
    std::uint32_t res0 = 0;
    std::uint32_t n_levels = 0;
    std::uint32_t level_res[12] = {};
    std::uint32_t level_off_base[12] = {};
    std::uint32_t level_item_base[12] = {};
};

struct GpuSourceDesc {
    std::uint32_t vert_base = 0;
    std::uint32_t tri_base = 0;
    std::uint32_t tri_count = 0;
    GpuRayAxisDesc axis[3];
};

struct GpuRegionDesc {
    std::uint32_t support = 0;
    std::uint32_t edge_begin = 0;
    std::uint32_t edge_end = 0;
};

struct GpuClassifyInput {
    const geom::PlaneD* table_planes = nullptr;
    std::size_t n_table_planes = 0;

    std::size_t n_src = 0;
    const GpuSourceDesc* sources = nullptr;
    const geom::IPoint* all_verts = nullptr;
    std::size_t n_all_verts = 0;
    const mesh::Tri* all_tris = nullptr;
    std::size_t n_all_tris = 0;
    const geom::PlaneD* all_tri_planes = nullptr;

    const std::uint32_t* all_offsets = nullptr;
    std::size_t n_all_offsets = 0;
    const GpuRayItem* all_items = nullptr;
    std::size_t n_all_items = 0;

    std::size_t n_reg = 0;
    const GpuRegionDesc* regions = nullptr;
    const std::uint32_t* reg_edges = nullptr;
    std::size_t n_reg_edges = 0;
    const std::int32_t* forced = nullptr;        // [n_reg * n_src]
    const std::uint8_t* forced_known = nullptr;  // [n_reg * n_src]
};

struct GpuArrangeTask {
    std::uint32_t support = 0;
    std::uint32_t init_edge_begin = 0;
    std::uint8_t init_edge_count = 0;
    std::uint8_t cp_count = 0;
    std::uint8_t cp_keep_mask = 0;  // bit k == 1 => keep=+1, 0 => keep=-1
    std::uint8_t _pad = 0;
    std::uint32_t cp_id[6] = {};
    std::uint32_t cut_begin = 0;
    std::uint32_t cut_end = 0;
};

struct GpuArrangeTaskOut {
    std::uint32_t frag_begin = 0;
    std::uint16_t frag_count = 0;
    std::uint8_t overflow = 0;
    std::uint8_t _pad = 0;
};

struct GpuArrangeFragOut {
    std::uint32_t edge_begin = 0;
    std::uint16_t edge_count = 0;
    std::uint16_t _pad = 0;
};

struct GpuCutEntry {
    std::uint32_t pid = 0;
    std::uint32_t tb_begin = 0;
    std::uint32_t tb_end = 0;
};

struct GpuTriAabb {
    std::int32_t lo[3];
    std::int32_t hi[3];
};

struct GpuArrangeInput {
    const geom::PlaneD* table_planes = nullptr;
    std::size_t n_table_planes = 0;
    const GpuArrangeTask* tasks = nullptr;
    std::size_t n_tasks = 0;
    const std::uint32_t* init_edges = nullptr;
    std::size_t n_init_edges = 0;
    const GpuCutEntry* cut_entries = nullptr;
    std::size_t n_cut_entries = 0;
    const GpuTriAabb* cut_tri_boxes = nullptr;
    std::size_t n_cut_tri_boxes = 0;
};

struct GpuArrangeOutput {
    GpuArrangeTaskOut* task_out = nullptr;  // [n_tasks]
    GpuArrangeFragOut* frags = nullptr;     // [max_frags]
    std::uint32_t max_frags = 0;
    std::uint32_t* edges = nullptr;  // [max_edges]
    std::uint32_t max_edges = 0;
    std::uint32_t used_frags = 0;
    std::uint32_t used_edges = 0;
    // 任意: 非 null のとき GPU 2 パス動的 multicut が必要サイズへ自動拡張して格納する
    std::vector<GpuArrangeFragOut>* frags_vec = nullptr;
    std::vector<std::uint32_t>* edges_vec = nullptr;
};

struct GpuBvhNode {
    std::int32_t lo[3];
    std::int32_t hi[3];
    std::uint32_t left;  // 0xFFFFFFFFu == 葉
    std::uint32_t right;
    std::uint32_t begin;
    std::uint32_t end;
};

struct GpuLocalizedScene {
    std::uint32_t n_src = 0;
    const std::uint32_t* src_vert_off = nullptr;   // [n_src + 1]
    const std::uint32_t* src_tri_off = nullptr;    // [n_src + 1]
    const std::uint32_t* src_node_off = nullptr;   // [n_src + 1]
    const std::uint32_t* src_order_off = nullptr;  // [n_src + 1]
    const std::uint8_t* nsi = nullptr;             // [n_src]

    const geom::IPoint* verts = nullptr;
    std::size_t n_verts = 0;
    const mesh::Tri* tris = nullptr;
    std::size_t n_tris = 0;
    const geom::PlaneD* planes = nullptr;
    const geom::detail::PlaneApprox* papprox = nullptr;
    const std::uint8_t* degen = nullptr;
    const GpuTriAabb* aabbs = nullptr;

    const GpuBvhNode* bvh_nodes = nullptr;
    std::size_t n_bvh_nodes = 0;
    const std::uint32_t* bvh_order = nullptr;
    std::size_t n_bvh_order = 0;
};

struct GpuColliderHit {
    std::uint32_t src;
    std::uint32_t tri;
    std::uint8_t rel;  // 1 = Transversal, 2 = Coplanar
    std::uint8_t _pad[3];
};

struct GpuIsoEdge {
    std::uint32_t u;
    std::uint32_t v;
    std::uint32_t t1;
    std::uint32_t t2;
};

struct GpuRayQuery {
    geom::HPointD pt;
    geom::PlaneD ref;
};

#if defined(KRISITE_ENABLE_CUDA) && KRISITE_ENABLE_CUDA

/// CUDA GPU が利用可能か。
bool available() noexcept;

/// 利用可能な GPU デバイス名（利用不可なら空文字）。
const char* device_name() noexcept;

/// CUDA コンテキストと再利用バッファを事前初期化する。
bool warmup() noexcept;

/// 厳密自己交差判定（mesh::is_self_intersecting と結果同値）。
/// GPU で処理した場合 true を返し *out_has_si に結果を書き込む。
/// GPU 未使用・エラー・小規模入力では false を返す（CPU 経路へフォールバック）。
bool verify_nsi(const geom::IPoint* verts, std::size_t nv, const mesh::Tri* tris, std::size_t nt,
                bool* out_has_si) noexcept;

/// 平面 3 つ組配列から構成点・ApproxPt・射影ハッシュを一括計算する（CPU とビット完全一致）。
bool batch_construct_points(const geom::PlaneD* planes, std::size_t n_planes,
                            const std::array<std::uint32_t, 3>* keys, std::size_t n_keys,
                            geom::HPointD* out_pts, geom::detail::ApproxPt* out_approx,
                            std::uint64_t* out_hash, char* out_hashed) noexcept;

/// 領域ごとの代表点構成 + 厳密レイキャスト巻き数分類を GPU で一括実行する。
/// out_fallback[ri] != 0 の領域は呼び出し側で CPU フォールバックを実行すること。
bool classify_regions(const GpuClassifyInput& in, std::int32_t* out_wf, std::int32_t* out_wb,
                      std::uint8_t* out_fallback) noexcept;

/// 葉ごとの (poly) セルクリップ + 局所 BSP 切断を GPU で一括実行する。
/// task_out[t].overflow != 0 のタスクは呼び出し側で CPU フォールバックを実行すること。
bool arrange_clip_cut(const GpuArrangeInput& in, GpuArrangeOutput* out) noexcept;

/// Step 3: ローカライズド・ブール用の多ソース幾何・平面・BVH を VRAM に一括常駐アップロードする。
bool localized_upload_scene(const GpuLocalizedScene& scene) noexcept;

/// Step 3: VRAM 常駐シーンに対し 2
/// パス動的出力で厳密閉交差ペア（横断/共平面/自己交差）を全列挙する。
bool localized_collide_uploaded(std::vector<std::uint32_t>* out_off,
                                std::vector<GpuColliderHit>* out_hits) noexcept;

/// Step 3: VRAM 常駐シーンのソース `src_idx` に対し定理 1（開辺孤立性: 2D Wedge +
/// Plücker）を一括判定する。
bool localized_edge_isolated_uploaded(std::uint32_t src_idx, const GpuIsoEdge* edges,
                                      std::size_t n_edges, std::uint8_t* out_ok) noexcept;

/// Step 3: VRAM 常駐シーンの全ソースに対しシーム代表点の厳密 SoS 巻き数分離を一括実行する。
bool localized_classify_rays_uploaded(const GpuRayQuery* queries, std::size_t n_queries,
                                      std::int32_t* out_wf, std::int32_t* out_wb) noexcept;

#else

inline bool available() noexcept {
    return false;
}
inline const char* device_name() noexcept {
    return "";
}
inline bool warmup() noexcept {
    return false;
}

inline bool verify_nsi(const geom::IPoint*, std::size_t, const mesh::Tri*, std::size_t,
                       bool*) noexcept {
    return false;
}

inline bool batch_construct_points(const geom::PlaneD*, std::size_t,
                                   const std::array<std::uint32_t, 3>*, std::size_t, geom::HPointD*,
                                   geom::detail::ApproxPt*, std::uint64_t*, char*) noexcept {
    return false;
}

inline bool classify_regions(const GpuClassifyInput&, std::int32_t*, std::int32_t*,
                             std::uint8_t*) noexcept {
    return false;
}

inline bool arrange_clip_cut(const GpuArrangeInput&, GpuArrangeOutput*) noexcept {
    return false;
}

inline bool localized_upload_scene(const GpuLocalizedScene&) noexcept {
    return false;
}

inline bool localized_collide_uploaded(std::vector<std::uint32_t>*,
                                       std::vector<GpuColliderHit>*) noexcept {
    return false;
}

inline bool localized_edge_isolated_uploaded(std::uint32_t, const GpuIsoEdge*, std::size_t,
                                             std::uint8_t*) noexcept {
    return false;
}

inline bool localized_classify_rays_uploaded(const GpuRayQuery*, std::size_t, std::int32_t*,
                                             std::int32_t*) noexcept {
    return false;
}

#endif

}  // namespace krisite::gpu

#endif  // KRISITE_GPU_GPU_BACKEND_HPP
