// Krisite — 中核（`SPEC-phase3.md` §5 / §14 の CP2）
//
//     boolean : PolySoup × PolySoup → PolySoup     ★ CSG について閉じる
//
// **CP2 で入口と出口を分離し、CP3 で分類を WNV（$\mathbb{Z}^n$）へ移しました。**
// **CP4 で過剰分割を局所 BSP に置き換えます**（§5.4）。
//
// ---
//
// ## なぜ分類の台を移すのか
//
// 現在の二項実装は「断片の代表点から**相手メッシュ**へレイキャストする」形で、
// **相手が整数座標の三角メッシュであること**に依存しています。連鎖の 2 段目では
// 相手が構成点のスープになり、レイの平面のオフセットが有理数になるので
// **固定幅で表せません**（EMBER §3.2 と同じ壁）。
//
// **台を生成 0 の整数メッシュに移すと、何段連鎖してもレイキャストが厳密に行えます。**
//
// > **代償: 分類が一時的に「より大域的」になります。** 相手 1 枚へのレイキャストから
// > sources 全部へのレイキャストに変わるので、**連鎖の段数に比例してコストが増えます。**
// > **これは通過点であって目的地ではありません。** CP3 のセグメントトレース（§5.5）が
// > 参照点の伝播で局所化します。
#ifndef KRISITE_CSG_SOUP_BOOLEAN_HPP
#define KRISITE_CSG_SOUP_BOOLEAN_HPP

#include <algorithm>
#include <array>
#include <chrono>
#include <map>
#include <mutex>
#include <tuple>
#include <unordered_map>
#include <vector>
#if defined(KRISITE_DEBUG_SOUP)
#include <cstdio>
#endif

#include "krisite/csg/boolean.hpp"  // BoolOp / BoolOptions / BoolStats
#include "krisite/csg/interior.hpp"
#include "krisite/csg/polysoup.hpp"
#include "krisite/csg/raycast.hpp"
#include "krisite/geom/counters.hpp"
#include "krisite/octree/adaptive.hpp"
#include "krisite/par/thread_pool.hpp"

namespace krisite::csg {

namespace detail {

/// 平面表を移し替える。**係数は変わりません**（`PlaneTable` は代表を正準化するだけ）。
inline std::vector<PlaneRef> remap_planes(const PlaneTable& from, PlaneTable& to) {
    std::vector<PlaneRef> m(from.size());
    for (std::size_t i = 0; i < from.size(); ++i) {
        m[i] = to.intern(from.at(static_cast<PlaneId>(i)));
    }
    return m;
}

/// 三角形が平面に触れる（またはまたぐ）か。**厳密に片側なら false。**
///
/// 局所 BSP の切断条件です（`SPEC-phase3.md` §5.4）。平面 `pl` の上に載る断片 $t$ と
/// 三角形 $v$ が交わるのは、$v$ が `pl` に触れるときだけです。厳密に片側に居る $v$ は
/// $t$ と交わらないので、$t$ を $v$ の平面で切る必要がありません。
///
/// **新しい述語ではありません。** `geom::side` を整数点に対して呼ぶだけで、
/// 幅は $3b+6$（`widths.hpp` の `kSide` に収まります）。
inline bool tri_touches_plane(const geom::PlaneD& pl, const mesh::TriMesh& m, const mesh::Tri& t) {
    int acc = 0;
    for (int v = 0; v < 3; ++v) {
        const int sg = geom::side(pl, geom::to_homogeneous(m.vertices[t[v]]));
        if (sg == 0) return true;  // 平面上の頂点がある = 触れている
        if (acc == 0) {
            acc = sg;
        } else if (acc != sg) {
            return true;  // またいでいる
        }
    }
    return false;
}

/// 断片が箱と**分離している**か（どれかの軸で厳密に外側にあるか）。
///
/// **最適化の候補**であって変異ではありません（`ROADMAP.md`「切断候補の絞り込み」）。
/// **軸平行平面に対する `side` だけ**で判定できます。
inline bool fragment_outside_box(const PlaneTable& t, const Fragment& f, const octree::Aabb& box,
                                 PointCache* cache) {
    const std::size_t n = vertex_count(f);
    for (int k = 0; k < 3; ++k) {
        const auto ax = static_cast<geom::Axis>(k);
        // 箱の lo 面より手前（side < 0）に全頂点があるか
        for (int side_sel = 0; side_sel < 2; ++side_sel) {
            const geom::PlaneD pl =
                geom::plane_axis_aligned(ax, side_sel == 0 ? box.lo[k] : box.hi[k]);
            const int want = (side_sel == 0) ? -1 : +1;
            bool all = true;
            for (std::size_t i = 0; i < n && all; ++i) {
                if (geom::side(pl, fragment_vertex(t, f, i, cache)) != want) all = false;
            }
            if (all) return true;
        }
    }
    return false;
}

/// スレッド局所に貯めた統計を集約する（`SPEC-phase4.md` §1.1）。
///
/// **和と最大を取り違えないこと。** 最大の項目を足すと、スレッド数に比例して
/// 増える値になり、**決定性の検査を素通りしたまま数字だけが壊れます。**
inline void merge_stats(BoolStats& a, const BoolStats& b) {
    // ---- 和 ----
    a.active_cells += b.active_cells;
    a.empty_cells += b.empty_cells;
    a.early_out_cells += b.early_out_cells;
    a.early_out_raycasts += b.early_out_raycasts;
    a.early_out_negative += b.early_out_negative;
    a.assign_rejected_plane += b.assign_rejected_plane;
    a.split_plane_slots += b.split_plane_slots;
    a.split_planes_used += b.split_planes_used;
    a.bsp_cut_slots += b.bsp_cut_slots;
    a.bsp_skip_box += b.bsp_skip_box;
    a.bsp_skip_exact += b.bsp_skip_exact;
    a.bsp_skip_boxside += b.bsp_skip_boxside;
    a.bsp_split_attempts += b.bsp_split_attempts;
    a.bsp_split_actual += b.bsp_split_actual;
    a.frags_uncut += b.frags_uncut;
    a.bsp_cuts_used += b.bsp_cuts_used;
    a.bsp_cuts_skipped += b.bsp_cuts_skipped;
    a.regions += b.regions;
    a.regions_negative_w += b.regions_negative_w;
    a.regions_w_ge2 += b.regions_w_ge2;
    a.raycasts += b.raycasts;
    a.out_aabb_narrowed += b.out_aabb_narrowed;
    a.interior.axis_line += b.interior.axis_line;
    a.interior.corner_offset += b.interior.corner_offset;
    a.interior.axis_failed += b.interior.axis_failed;
    a.interior.corner_tries += b.interior.corner_tries;
    a.interior.side_tests += b.interior.side_tests;
    a.interior.vertex_builds += b.interior.vertex_builds;
    a.interior.candidates += b.interior.candidates;
    a.interior.axis_out_of_range += b.interior.axis_out_of_range;
    a.interior.axis_outside += b.interior.axis_outside;
    a.interior.axis_degenerate += b.interior.axis_degenerate;
    a.interior.axis_range_max_permille =
        std::max(a.interior.axis_range_max_permille, b.interior.axis_range_max_permille);
    a.side_calls_arrange += b.side_calls_arrange;
    a.side_calls_classify += b.side_calls_classify;
    a.intersect3_arrange += b.intersect3_arrange;
    a.intersect3_classify += b.intersect3_classify;
    a.side_w64_arrange += b.side_w64_arrange;
    a.side_w128_arrange += b.side_w128_arrange;
    a.side_w192_arrange += b.side_w192_arrange;
    a.side_wmore_arrange += b.side_wmore_arrange;
    a.side_w64_classify += b.side_w64_classify;
    a.side_w128_classify += b.side_w128_classify;
    a.side_w192_classify += b.side_w192_classify;
    a.side_wmore_classify += b.side_wmore_classify;
    a.side_wmax = std::max(a.side_wmax, b.side_wmax);
    a.side_disp1 += b.side_disp1;
    a.side_disp2 += b.side_disp2;
    a.side_disp3 += b.side_disp3;
    a.side_disp4 += b.side_disp4;
    a.side_mul_now += b.side_mul_now;
    a.side_mul_e2 += b.side_mul_e2;
    a.side_disp_limbreads += b.side_disp_limbreads;
    a.cache_hits += b.cache_hits;
    a.cache_misses += b.cache_misses;
    a.cache_entries += b.cache_entries;
    a.cache_bytes += b.cache_bytes;
    a.leaf_input_total += b.leaf_input_total;
    a.leaf_input_sq += b.leaf_input_sq;
    a.leaf_poly_sq += b.leaf_poly_sq;
    a.leaf_poly_total += b.leaf_poly_total;
    a.eo_forced_leaves += b.eo_forced_leaves;
    a.eo_const_leaves += b.eo_const_leaves;
    a.eo_const_input += b.eo_const_input;
    a.eo_const_input_sq += b.eo_const_input_sq;
    a.eo_const_polys += b.eo_const_polys;
    a.eo_const_poly_sq += b.eo_const_poly_sq;
    a.eo_const_bsp_slots += b.eo_const_bsp_slots;
    a.eo_const_frags += b.eo_const_frags;
    a.eo_dropped_leaves += b.eo_dropped_leaves;
    a.frag_edges_total += b.frag_edges_total;
    a.frag_edges_count += b.frag_edges_count;
    a.frag_edges_max = std::max(a.frag_edges_max, b.frag_edges_max);
    a.leaf_planes_total += b.leaf_planes_total;
    a.ms_arr_gather += b.ms_arr_gather;
    a.ms_arr_present += b.ms_arr_present;
    a.ms_arr_prep += b.ms_arr_prep;
    a.ms_arr_frag += b.ms_arr_frag;
    a.ms_arr_coplanar += b.ms_arr_coplanar;
    a.ms_arr_stitch += b.ms_arr_stitch;
    a.ms_fr_clip += b.ms_fr_clip;
    a.ms_fr_prep += b.ms_fr_prep;
    a.ms_fr_cut += b.ms_fr_cut;
    a.ms_fr_commit += b.ms_fr_commit;
    a.leaf_nonempty += b.leaf_nonempty;
    a.leaf_single_src += b.leaf_single_src;
    a.bsp_cut_slots_single += b.bsp_cut_slots_single;
    a.bsp_cuts_used_single += b.bsp_cuts_used_single;
    a.bsp_cells_skipped_nsi += b.bsp_cells_skipped_nsi;
    a.single_src_splits += b.single_src_splits;
    a.ray_tri_tests += b.ray_tri_tests;
    a.ray_tri_hits += b.ray_tri_hits;
    a.ray_tri_kept += b.ray_tri_kept;
    a.ray_tri_aabb += b.ray_tri_aabb;
    a.ray_tri_fwd += b.ray_tri_fwd;
    a.ray_tri_fwd_only += b.ray_tri_fwd_only;
    a.ray_cheap_tests += b.ray_cheap_tests;
    for (int l = 0; l < 12; ++l) {
        a.ray_cand_level[l] += b.ray_cand_level[l];
        a.ray_items_level[l] += b.ray_items_level[l];
    }
    a.ray_levels_max = std::max(a.ray_levels_max, b.ray_levels_max);
    for (int l = 0; l < 12; ++l) {
        a.ray_tri_level[l] += b.ray_tri_level[l];
        a.ray_fit1_level[l] += b.ray_fit1_level[l];
        a.ray_cells0_level[l] += b.ray_cells0_level[l];
    }
    for (int k = 0; k < 6; ++k) {
        a.ray_hist_tri[k] += b.ray_hist_tri[k];
        a.ray_hist_cells[k] += b.ray_hist_cells[k];
    }
    // ---- 最大 ----
    a.max_planes_per_cell = std::max(a.max_planes_per_cell, b.max_planes_per_cell);
    a.leaf_input_max = std::max(a.leaf_input_max, b.leaf_input_max);
    a.leaf_single_src_input_max =
        std::max(a.leaf_single_src_input_max, b.leaf_single_src_input_max);
    a.leaf_both_input_max = std::max(a.leaf_both_input_max, b.leaf_both_input_max);
}

}  // namespace detail

/// 2 つのスープのブール演算（CP2）。**出力もスープなので連鎖できます。**
inline PolySoup boolean(const PolySoup& X, const PolySoup& Y, BoolOp op, const BoolOptions& opt,
                        BoolStats* stats = nullptr) {
    BoolStats st;
    // **段ごとの時間を測ります**（`SPEC-phase4.md` §9）。
    using Clock = std::chrono::steady_clock;
    const auto t_begin = Clock::now();
    auto lap = [](Clock::time_point& t0) {
        const auto t1 = Clock::now();
        const double ms =
            std::chrono::duration_cast<std::chrono::duration<double, std::milli>>(t1 - t0).count();
        t0 = t1;
        return ms;
    };
    auto t_stage = t_begin;

    PolySoup out;
    // ---- 1. sources と指示関数の合成（§5.2）----------------------------------
    out.sources = X.sources;
    out.sources.insert(out.sources.end(), Y.sources.begin(), Y.sources.end());
    // **NSI / NNC の宣言も連結します**（`SPEC-phase3.md` §5.6）。
    // **長さが足りなければ偽で埋めます**（宣言が無い = 従来どおり）。
    out.nsi = X.nsi;
    out.nsi.insert(out.nsi.end(), Y.nsi.begin(), Y.nsi.end());
    out.nnc = X.nnc;
    out.nnc.insert(out.nnc.end(), Y.nnc.begin(), Y.nnc.end());
    out.vm = X.vm;
    out.vm.insert(out.vm.end(), Y.vm.begin(), Y.vm.end());
    out.nsi.resize(out.sources.size(), 0);
    out.nnc.resize(out.sources.size(), 0);
    out.vm.resize(out.sources.size(), 0);
    // **印を数えて統計に残します**（案 B）。**拒否はしません。**
    for (std::uint8_t f : out.vm) {
        if (f == 2u) ++st.inputs_vertex_nonmanifold;
        if (f == 0u) ++st.inputs_vertex_unchecked;
    }
    const auto off = static_cast<std::uint32_t>(X.sources.size());
    const Compose how = (op == BoolOp::Union)          ? Compose::Union
                        : (op == BoolOp::Intersection) ? Compose::Intersection
                                                       : Compose::Difference;
    out.indicator = compose(X.indicator, Y.indicator, off, how);

    // ---- 2. 平面表を 1 つにまとめ、多角形を移す ------------------------------
    KRISITE_ALLOC_TAG(1);  // 前処理（平面表の統合、多角形の複製、source の平面・AABB）
    auto t_pre = Clock::now();
    const auto pre_lap = [&t_pre]() {
        const auto n = Clock::now();
        const double ms = std::chrono::duration<double, std::milli>(n - t_pre).count();
        t_pre = n;
        return ms;
    };
    std::vector<Poly> polys;
    polys.reserve(X.polys.size() + Y.polys.size());
    for (int which = 0; which < 2; ++which) {
        const PolySoup& s = (which == 0) ? X : Y;
        const std::vector<PlaneRef> m = detail::remap_planes(s.table, out.table);
        for (const Poly& q : s.polys) {
            Poly r = q;
            r.frag.support = m[q.frag.support].id;
            r.frag.flipped = (q.frag.flipped != m[q.frag.support].flipped);
            for (PlaneId& e : r.frag.edge) e = m[e].id;
            r.src = q.src + (which == 0 ? 0u : off);
            r.frag.owner = which;
            polys.push_back(std::move(r));
        }
    }
    const std::size_t n_src = out.sources.size();

    // source ごとの支持平面（分類のキーに使う。§4.3.2 の符号ベクトルの一般化）。
    //
    // **残った多角形からではなく、source のメッシュ全体から作ります。** 連鎖では
    // 前段で消えた面があるので、多角形から集めると平面が抜け、符号ベクトルが
    // 粗くなって別々の領域が同じキーに落ちます（**実際に踏みました**）。
    //
    // **符号ベクトルは代表点で取ります**（CP4 で変更）。過剰分割の下では断片全体が
    // 各 source の平面配置の 1 セルに収まっていたので、断片の頂点から取れました。
    // 局所 BSP は**シートが横切らない**ことしか保証しないので、断片が平面をまたぎ得ます。
    //
    // **代表点で取れば、どちらの分割方式でも意味が変わりません。**
    // 分類が断片上で一定であること（＝代表点 1 点で足りること）は、
    // 「断片の相対内部をシートが横切らない」ことから従います。平面をまたいでも、
    // その平面上にシートが無ければ巻き数は変わりません。
    //
    // キーとしての妥当性: 閉多様体なら三角形の辺は隣接三角形との共有辺なので、
    // **平面配置は三角形分割を細分します。** よって同じ符号ベクトルの点は
    // 「同じ三角形の内側／外側」まで一致し、$w$ も $c_{front}, c_{back}$ も一致します。
    st.ms_pre_copy += pre_lap();
    std::vector<std::vector<PlaneId>> planes_of_src(n_src);
    // 三角形ごとの平面 ID（退化は `kNoPlane`）。**局所 BSP の切断候補**（§5.4）。
    // `planes_of_src` と違って**重複を潰しません。** どの三角形がどのセルに居るかで
    // 切断候補が決まるので、三角形の添字で引ける必要があります。
    std::vector<std::vector<PlaneId>> tri_plane(n_src);
    for (std::size_t i = 0; i < n_src; ++i) {
        const mesh::TriMesh& m = out.sources[i];
        tri_plane[i].reserve(m.triangles.size());
        for (const mesh::Tri& t : m.triangles) {
            const geom::PlaneD pl =
                geom::plane_from_triangle(m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]]);
            if (geom::is_degenerate(pl)) {
                tri_plane[i].push_back(kNoPlane);
                continue;
            }
            const PlaneId id = out.table.intern(pl).id;
            tri_plane[i].push_back(id);
            planes_of_src[i].push_back(id);
        }
    }
    for (std::vector<PlaneId>& v : planes_of_src) {
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
    }
    // **レイキャストが使う支持平面を、source ごとに一度だけ作ります**
    // （`SPEC-phase5.md` の CP1.5）。
    //
    // **intern した平面は使えません。** `PlaneTable::intern` は
    // `orientation_differs` を返すので、**表の平面は符号が逆のことがあります。**
    // 生の `plane_from_triangle` の結果でなければ `side` の符号が変わります。
    //
    // 実測: 1 レイあたり source の全三角形を走査するので、作り直すと
    // **$n$ = 7,620 で 14.7 億回**の平面構成になります（`IMPL-phase5.md` §9）。
    st.ms_pre_intern += pre_lap();
    std::vector<std::vector<geom::PlaneD>> ray_planes(n_src);
    for (std::size_t i = 0; i < n_src; ++i) {
        const mesh::TriMesh& m = out.sources[i];
        ray_planes[i].reserve(m.triangles.size());
        for (const mesh::Tri& t : m.triangles) {
            ray_planes[i].push_back(
                geom::plane_from_triangle(m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]]));
        }
    }

    // **レイキャストの 2 次元索引**（`SPEC-phase5.md` §6.3、CP1.5 の 2）。
    //
    // レイは軸平行なので、判定点の (u, v) セルにある三角形だけを見れば足ります。
    // **どの軸を使うかは基準平面ごとに変わる**ので 3 軸ぶん作ります。
    // 構築は $O(n)$ で、レイあたり $O(n)$ の走査に対して無視できます。
    st.ms_pre_rayplanes += pre_lap();
    std::vector<std::array<RayIndex, 3>> ray_index(n_src);
    if (opt.ray_index) {
        for (std::size_t i = 0; i < n_src; ++i) {
            for (int ax = 0; ax < 3; ++ax) {
                ray_index[i][static_cast<std::size_t>(ax)].build(
                    out.sources[i], static_cast<geom::Axis>(ax), opt.ray_index_fine_cells,
                    opt.ray_index_fine_budget, opt.ray_index_fine_bytes / sizeof(std::uint32_t));
                {
                    const std::size_t k = ray_index[i][static_cast<std::size_t>(ax)].fine_cap();
                    if (i == 0 && ax == 0) st.ray_fine_cap_min = st.ray_fine_cap_max = k;
                    st.ray_fine_cap_min = std::min(st.ray_fine_cap_min, k);
                    st.ray_fine_cap_max = std::max(st.ray_fine_cap_max, k);
                }
                if (opt.record_ray_levels) {
                    const RayIndex& ix = ray_index[i][static_cast<std::size_t>(ax)];
                    st.ray_levels_max = std::max(st.ray_levels_max, ix.levels());
                    RayIndex::Granularity g;
                    ix.granularity(out.sources[i], g);
                    for (int l = 0; l < 12; ++l) {
                        st.ray_tri_level[l] += g.tri[l];
                        st.ray_fit1_level[l] += g.fit1[l];
                        st.ray_cells0_level[l] += g.cells0[l];
                    }
                    for (int k = 0; k < 6; ++k) {
                        st.ray_hist_tri[k] += g.hist_tri[k];
                        st.ray_hist_cells[k] += g.hist_cells[k];
                    }
                    for (std::size_t l = 0; l < ix.levels() && l < 12; ++l) {
                        st.ray_items_level[l] += ix.items_at(l);
                    }
                }
            }
        }
    }
    auto ray_support = [&](std::size_t i, std::size_t* tested, std::size_t* hits = nullptr,
                           std::size_t* kept = nullptr, std::size_t* aabb = nullptr,
                           std::size_t* fwd = nullptr, std::size_t* fwd1 = nullptr,
                           std::size_t* cheap = nullptr, std::size_t* per_level = nullptr) {
        RaySupport sup;
        if (opt.record_ray_levels) sup.per_level = per_level;
        sup.planes = ray_planes[i].data();
        sup.tested = tested;
        sup.hits = hits;
        sup.kept = kept;
        sup.prefilter = opt.ray_prefilter;
        // **計測は既定で切ります。** 旗を立てたときだけ数えます（費用が要るため）
        if (opt.record_ray_filter) {
            sup.aabb_pass = aabb;
            sup.fwd_pass = fwd;
            sup.fwd_only = fwd1;
            sup.cheap_tests = cheap;
        }
        if (opt.ray_index) {
            for (std::size_t ax = 0; ax < 3; ++ax) sup.index[ax] = &ray_index[i][ax];
        }
        return sup;
    };

    st.ms_pre_rayindex += pre_lap();
    std::vector<PlaneId> all_split;
    for (const std::vector<PlaneId>& v : planes_of_src) {
        all_split.insert(all_split.end(), v.begin(), v.end());
    }
    std::sort(all_split.begin(), all_split.end());
    all_split.erase(std::unique(all_split.begin(), all_split.end()), all_split.end());

    // source ごとの三角形の AABB。**early-out の判定に使います。**
    //
    // **多角形の有無で判定してはいけません。** 連鎖では前段で消えた面があるので、
    // 「この source の多角形が無い = この source の曲面が無い」は成り立ちません。
    // 曲面が横切っているのに「内外が一定」と決めつけると分類が壊れます
    // （**実際に踏みました**）。
    st.ms_pre_split += pre_lap();
    std::vector<std::vector<octree::Aabb>> src_aabb(n_src);
    for (std::size_t i = 0; i < n_src; ++i) {
        const mesh::TriMesh& m = out.sources[i];
        src_aabb[i].reserve(m.triangles.size());
        for (const mesh::Tri& t : m.triangles) {
            octree::Aabb r{};
            for (int k = 0; k < 3; ++k) {
                r.lo[k] = krisite::kCoordMax;
                r.hi[k] = krisite::kCoordMin;
            }
            for (int v = 0; v < 3; ++v) {
                const geom::IPoint& p = m.vertices[t[v]];
                const std::int64_t cc[3] = {p.x, p.y, p.z};
                for (int k = 0; k < 3; ++k) {
                    r.lo[k] = std::min(r.lo[k], cc[k]);
                    r.hi[k] = std::max(r.hi[k], cc[k]);
                }
            }
            src_aabb[i].push_back(r);
        }
    }

    st.ms_pre_aabb += pre_lap();
    st.ms_prepare = lap(t_stage);
    if (opt.verbose_stages) {
        std::fprintf(stderr, "      [段] 前処理 完了 %.2f s（葉 %zu / 断片 %zu）\n",
                     st.ms_prepare / 1000, st.leaf_nonempty, st.raw_fragments);
        std::fflush(stderr);
    }

    // ---- 3. 葉の列挙（§3.1。固定深度は「常に最大深度」の特別な場合）----------
    const octree::SubdivisionPolicy policy{opt.depth, !opt.adaptive, opt.leaf_threshold,
                                           opt.single_src_sq};
    KRISITE_ALLOC_TAG(2);  // 葉の列挙
    std::vector<std::size_t> src_tri_counts(n_src);
    for (std::size_t i = 0; i < n_src; ++i) src_tri_counts[i] = src_aabb[i].size();
#if defined(KRISITE_MUTATION_HALF_OPEN_PRESENCE)
    constexpr bool kHalfOpenPresence = true;
#else
    constexpr bool kHalfOpenPresence = false;
#endif
    const auto t_leaves_cnt = Clock::now();
    std::vector<octree::FilteredLeaf> filtered_leaves = octree::build_leaves_filtered(
        policy, polys.size(),
        [&](std::uint32_t idx) -> const octree::Aabb& { return polys[idx].aabb; },
        [&](std::uint32_t idx) -> int { return polys[idx].frag.owner; },
        [&](std::uint32_t idx) -> std::uint32_t { return polys[idx].src; }, out.nsi, src_tri_counts,
        [&](std::uint32_t s, std::uint32_t j) -> const octree::Aabb& { return src_aabb[s][j]; },
        kHalfOpenPresence, &st.single_src_splits, &st.leaves_count_calls, &st.leaves_count_tests);
    st.ms_leaves_count =
        std::chrono::duration<double, std::milli>(Clock::now() - t_leaves_cnt).count();
    std::vector<octree::Cell> leaves;
    leaves.reserve(filtered_leaves.size());
    for (const auto& fl : filtered_leaves) leaves.push_back(fl.cell);
    st.leaf_depth_min = opt.depth;
    for (const octree::Cell& c : leaves) {
        st.leaf_depth_min = std::min(st.leaf_depth_min, c.depth);
        st.leaf_depth_max = std::max(st.leaf_depth_max, c.depth);
    }
    st.total_cells = leaves.size();

    st.ms_leaves = lap(t_stage);
    if (opt.verbose_stages) {
        std::fprintf(stderr, "      [段] 葉の列挙 完了 %.2f s（葉 %zu / 断片 %zu）\n",
                     st.ms_leaves / 1000, st.leaf_nonempty, st.raw_fragments);
        std::fflush(stderr);
    }

    // ---- 4. セルごとの arrangement（**並列**。`SPEC-phase4.md` §2）-------------
    //
    // **葉は先に列挙されているので、タスクは最初から全部そろっています。**
    // 中央同期キューはアトミックな添字 1 本で足り、**burn-in がありません**
    // （EMBER §5.3 の burn-in は再帰でタスクを生む構造に由来します）。
    //
    // **決定性のために、各葉は自分のスロットにだけ書きます**（§4.2）。
    // 結合は葉の順（`build_leaves` が返す正準な順序）で行うので、
    // **スレッド数に依らず出力はビット単位で同一**です。
    // NSI で切断を省くときの空の切断集合（`SPEC-phase3.md` §5.6）
    const std::vector<PlaneId> kNoCuts;

    std::vector<Fragment> frags;
    std::vector<octree::Cell> frag_cell;
    std::vector<std::uint32_t> frag_src, frag_tag;
    /// **断片ごとの「元の多角形の外接箱」**（§5.10.6）。`frag_cell` と対で使います。
    std::vector<octree::Aabb> frag_box;
    std::vector<char> frag_uncut;
    /// セルで「多角形が 1 枚も無かった source」の内外（-1 = 未確定）。§3.2 の early-out
    std::vector<std::vector<std::int32_t>> frag_forced;
    /// **その source の巻き数が確定しているか**（`frag_forced` と同じ形）。
    /// **符号のある量に負を番人の値として使わないため**（`IMPL-phase5.md` §55.2）
    std::vector<std::vector<char>> frag_forced_known;

    // **セル面の平面は先に登録します。** 平面表は葉の処理中に伸ばせません
    // （共有される可変状態になります）。セルだけで決まるので前に出せます。
    struct CellPlane {
        PlaneId id;
        int keep;
    };
    std::vector<std::vector<CellPlane>> cell_planes_of(leaves.size());
    for (std::size_t li = 0; li < leaves.size(); ++li) {
        if (leaves[li].depth == 0) continue;
        const auto ps = octree::cell_planes(leaves[li]);
        for (int k = 0; k < 6; ++k) {
            const PlaneRef r = out.table.intern(ps[k]);
            const int base = (k % 2 == 0) ? +1 : -1;
            cell_planes_of[li].push_back({r.id, r.flipped ? -base : base});
        }
    }

    /// 1 つの葉が出すもの。**スロットに書いて、あとで葉の順に結合します。**
    struct LeafOut {
        std::vector<Fragment> frags;
        std::vector<std::uint32_t> src, tag;
        /// **★ 断片のもとになった多角形の外接箱**（`SPEC-phase5.md` §5.10.6）。
        ///
        /// **出力の `Poly::aabb` を「元の箱 ∩ セル箱」にするために持ちます。**
        /// 断片 $\subseteq$ 元の多角形 $\cap$ セル なので、この交差は保守的です。
        std::vector<octree::Aabb> box;
        std::vector<char> uncut;  ///< 切断平面に一度も分けられなかった断片（O2 の前提の計数）
        std::vector<std::int32_t> forced;
        std::vector<char> forced_known;
        // **★ 縫合の葉ごとの部分**（§5.10.13.3。`opt.stitch_parallel`）: 葉の中で鍵の重複を除き、
        // 値で整列・併合した【類】の代表点、境界に載るかの印、断片の各頂点の類（葉の中の番号）
        std::vector<geom::HPointD> cls_pt;
        std::vector<char> cls_bd;
        std::vector<std::uint32_t> lraw_off, lraw_items;
        bool empty_cell = false;
        bool active = false;
    };
    std::vector<LeafOut> leaf_out(leaves.size());
#if defined(KRISITE_FRAGMENT_CUTBITS)
    constexpr bool kCutbitsBuild = true;
#else
    constexpr bool kCutbitsBuild = false;
#endif
    // **縫合を葉ごとに始めるか**（§5.10.13.3）。縫合そのものが要らない構成（切断の符号列で仕分ける）では偽
    const bool stitch_par =
        opt.stitch_parallel && (!(opt.region_key_cuts && kCutbitsBuild) || opt.verify_region_key);
    // **O3 と切断の符号列の鍵は両立しません**（`SPEC-phase5.md` §5.10.14.28）。符号列の鍵は
    // 「同じ支持平面なら同じ切断集合」に依り、O3 は多角形ごとに切る平面を変えます。
    // 頂点集合の鍵は共平面の揃え（C4）で一致しますが、符号列は切り方の履歴そのものです。
    // **符号列の鍵を使う、または突き合わせる構成では O3 を切ります**（`cutbits` の CI
    // 検査を保つため）。
    const int skip_mode = kCutbitsBuild ? 0 : opt.bsp_skip_disjoint;
    // 箱が片側なら飛ばす前判定（7
    // 例目）も、切断の符号列を残さないので符号列の鍵と両立しない。同じ扱い
    const bool skip_boxside = kCutbitsBuild ? false : opt.bsp_skip_boxside;
    // **検査用の書き出し**（`BoolOptions::leaf_cull_out`）。葉ごとに 1 スロットなので競合しません
    if (opt.leaf_cull_out != nullptr) {
        opt.leaf_cull_out->assign(leaves.size(), BoolOptions::kNotReached);
    }

    // **プールは持ち回します。** 渡されなければこの呼び出しの間だけ作ります
    // （生成コストは 8 スレッドで 0.2 ms。呼び出しが多い場面では `opt.pool` を渡すこと）
    const unsigned nthreads =
        (opt.pool != nullptr) ? opt.pool->size() : ((opt.threads <= 1) ? 1u : opt.threads);
    par::ThreadPool local_pool(opt.pool != nullptr ? 1u : nthreads);
    par::ThreadPool& pool = (opt.pool != nullptr) ? *opt.pool : local_pool;
    // **断片の生成の内訳の時計**（`opt.measure_frag`）。スレッドごとに 4 区分の CPU を足す
    std::vector<std::array<double, 4>> tl_fr(nthreads, std::array<double, 4>{0.0, 0.0, 0.0, 0.0});
    struct FrTimer {
        bool on;
        std::array<double, 4>& acc;
        Clock::time_point t;
        int seg;
        void mark(int s) {
            if (!on) return;
            const auto n = Clock::now();
            acc[seg] += std::chrono::duration<double, std::milli>(n - t).count();
            t = n;
            seg = s;
        }
        ~FrTimer() {
            if (!on) return;
            acc[seg] += std::chrono::duration<double, std::milli>(Clock::now() - t).count();
        }
    };
    // **可変な器はスレッド局所に持ちます**（§1.1）。共有した瞬間に競合が入ります
    std::vector<PointCache> tl_cache(nthreads, PointCache(opt.point_cache_map));
    std::vector<BoolStats> tl_stats(nthreads);

    pool.run(leaves.size(), [&](std::size_t li, unsigned tid) {
        const octree::Cell& cell = leaves[li];
        LeafOut& outl = leaf_out[li];
#if defined(KRISITE_MUTATION_SHARE_STATS)
        // 変異 22: **統計を共有カウンタにする**（§7.5）。TSan が検出します
        BoolStats& st = tl_stats[0];
#else
        BoolStats& st = tl_stats[tid];
#endif
#if defined(KRISITE_MUTATION_SHARE_CACHE)
        // 変異 21: **構成点キャッシュをスレッド間で共有する**（§7.5）。
        // 命中率は上がりますが、`std::map` への同時挿入で壊れます。TSan が検出します
        PointCache* const cache = opt.cache_points ? &tl_cache[0] : nullptr;
#else
        PointCache* const cache = opt.cache_points ? &tl_cache[tid] : nullptr;
#endif
        const octree::CellBox cbox = octree::box_of(cell);
        KRISITE_ALLOC_TAG(3);  // arrange の設定（here / cell_tri_by_plane / 切断集合）
                               // **★ 述語の計数**（`KRISITE_COUNT_PREDICATES` のときだけ）。
                               // **`thread_local` なので、同じスレッドでの差分を取れば正確です。**
#if defined(KRISITE_COUNT_PREDICATES)
        const std::uint64_t pc_side0 = geom::counters::side_calls;
        const std::uint64_t pc_i30 = geom::counters::intersect3_calls;
        const std::uint64_t pc_w0[11] = {
            geom::counters::side_w64,           geom::counters::side_w128,
            geom::counters::side_w192,          geom::counters::side_wmore,
            geom::counters::side_disp1,         geom::counters::side_disp2,
            geom::counters::side_disp3,         geom::counters::side_disp4,
            geom::counters::side_mul_now,       geom::counters::side_mul_e2,
            geom::counters::side_disp_limbreads};
        struct PredGuard {
            BoolStats& s;
            std::uint64_t s0, i0;
            const std::uint64_t* w0;
            ~PredGuard() {
                s.side_calls_arrange += geom::counters::side_calls - s0;
                s.intersect3_arrange += geom::counters::intersect3_calls - i0;
                s.side_w64_arrange += geom::counters::side_w64 - w0[0];
                s.side_w128_arrange += geom::counters::side_w128 - w0[1];
                s.side_w192_arrange += geom::counters::side_w192 - w0[2];
                s.side_wmore_arrange += geom::counters::side_wmore - w0[3];
                s.side_wmax = std::max(s.side_wmax, geom::counters::side_wmax);
                s.side_disp1 += geom::counters::side_disp1 - w0[4];
                s.side_disp2 += geom::counters::side_disp2 - w0[5];
                s.side_disp3 += geom::counters::side_disp3 - w0[6];
                s.side_disp4 += geom::counters::side_disp4 - w0[7];
                s.side_mul_now += geom::counters::side_mul_now - w0[8];
                s.side_mul_e2 += geom::counters::side_mul_e2 - w0[9];
                s.side_disp_limbreads += geom::counters::side_disp_limbreads - w0[10];
            }
        } pred_guard{st, pc_side0, pc_i30, pc_w0};
#endif
        std::vector<Fragment> local;
        std::vector<std::uint32_t> local_src, local_tag;
        std::vector<char> local_uncut;
        std::vector<octree::Aabb> local_box;

        // **arrange を段に刻みます**（`PERF.md` §1.1）。葉の粒度なので計時は無視できます
        using aclk = std::chrono::steady_clock;
        auto a_t = aclk::now();
        const auto a_lap = [&a_t]() {
            const auto now = aclk::now();
            const double ms = std::chrono::duration<double, std::milli>(now - a_t).count();
            a_t = now;
            return ms;
        };

        const auto& pre_polys = filtered_leaves[li].poly_ids;
        std::vector<std::size_t> here;
        here.reserve(pre_polys.size());
        for (std::uint32_t i : pre_polys) {
            if (opt.exact_assign) {
                const geom::PlaneD& pl = out.table.at(polys[i].frag.support);
                if (!geom::is_degenerate(pl) && !geom::plane_crosses_box(pl, cbox.lo, cbox.hi)) {
                    ++st.assign_rejected_plane;
                    continue;
                }
            }
            here.push_back(i);
        }
        st.leaf_poly_sq += here.size() * here.size();
        st.leaf_poly_total += here.size();
        st.ms_arr_gather += a_lap();
        if (here.empty()) {
            ++st.empty_cells;
            outl.empty_cell = true;
            return;
        }

        // **曲面が 1 枚も横切らない source は、セル全体で内外が一定です。**
        // 隅 1 点（整数点）で決まります（§3.2 の early-out の一般化）。
        // **このセルに居る source の三角形**を、平面ごとに集めます。
        // early-out の判定（`count`）と局所 BSP の切断候補（§5.4）の両方に使います。
        //
        // **閉領域で見ます**（`overlaps_cell`）。割り当てに使う `assign_to_cell` は
        // 重複を避けるため半開区間ですが、ここで問うているのは
        // 「この曲面はこのセルに存在するか」で、**閉じたセルの上での話**です。
        //
        // 半開区間で見ると、面がセルの上側境界にちょうど乗る配置で
        // 「存在しない」と答えてしまい、early-out が**面の上の点を「曲面なし」として
        // 分類します**（`IMPL-phase3.md` §7.1。実際に踏みました）。
        std::vector<std::size_t> count(n_src, 0);
        bool single_src_cell = false;
        std::size_t single_src_index = 0;
        struct TriPlaneRef {
            PlaneId pid;
            std::uint32_t src;
            std::uint32_t tri;
        };
        const auto& pre_tris = filtered_leaves[li].src_tris;
        std::vector<TriPlaneRef> flat_tri_planes;
        flat_tri_planes.reserve(pre_tris.size());
        for (const auto& ref : pre_tris) {
            ++count[ref.first];
            const PlaneId pid = tri_plane[ref.first][ref.second];
            if (pid != kNoPlane) {
                flat_tri_planes.push_back(TriPlaneRef{pid, ref.first, ref.second});
            }
        }
        std::sort(flat_tri_planes.begin(), flat_tri_planes.end(),
                  [](const TriPlaneRef& a, const TriPlaneRef& b) {
                      if (a.pid != b.pid) return a.pid < b.pid;
                      if (a.src != b.src) return a.src < b.src;
                      return a.tri < b.tri;
                  });
        struct PlaneGroupRange {
            PlaneId pid;
            std::uint32_t begin;
            std::uint32_t end;
        };
        std::vector<PlaneGroupRange> cell_tri_groups;
        for (std::uint32_t idx = 0; idx < static_cast<std::uint32_t>(flat_tri_planes.size());) {
            const PlaneId pid = flat_tri_planes[idx].pid;
            std::uint32_t jdx = idx + 1;
            while (jdx < flat_tri_planes.size() && flat_tri_planes[jdx].pid == pid) ++jdx;
            cell_tri_groups.push_back(PlaneGroupRange{pid, idx, jdx});
            idx = jdx;
        }
        // **無次元群**（`PERF.md` §1.8）: この葉に居る**相異なる支持平面**の数
        st.leaf_planes_total += cell_tri_groups.size();
        st.ms_arr_present += a_lap();
        // **葉に入った三角形の数を記録します**（`SPEC-phase5.md` の CP1.5）。
        // **EMBER §4.5.3 が最適化しているのはこの量**（部分問題の多角形数）で、
        // $P$ でも深度でもありません。ここで持たないと比較になりません。
        std::size_t in_leaf = 0;
        {
            std::size_t n_present = 0;
            for (std::size_t i = 0; i < n_src; ++i) {
                in_leaf += count[i];
                if (count[i] > 0) {
                    ++n_present;
                    single_src_index = i;
                }
            }
            single_src_cell = (n_present == 1);
            if (in_leaf > 0) {
                st.leaf_input_total += in_leaf;
                st.leaf_input_sq += in_leaf * in_leaf;
                ++st.leaf_nonempty;
                st.leaf_input_max = std::max(st.leaf_input_max, in_leaf);
                if (single_src_cell) {
                    ++st.leaf_single_src;
                    st.leaf_single_src_input_max = std::max(st.leaf_single_src_input_max, in_leaf);
                } else {
                    st.leaf_both_input_max = std::max(st.leaf_both_input_max, in_leaf);
                }
            }
        }

        // **未確定は別の変数で持ちます**（`IMPL-phase5.md` §55.2）。
        //
        // > **符号のある量に「負を番人の値として使う」設計が誤りでした。**
        // > 以前は `-1` を未確定の印にしており、**巻き数が $-1$ の領域と
        // > 区別できませんでした。** 自己交差した入力では巻き数が負になります。
        //
        // **`std::int8_t` もやめます。** 巻き数は入力の面数まで大きくなり得ます。
        std::vector<std::int32_t> forced(n_src, 0);
        std::vector<char> forced_known(n_src, 0);
        if (opt.early_out) {
            KRISITE_ALLOC_TAG(13);  // early-out の隅のレイキャスト
            const geom::IPoint corner{static_cast<std::int32_t>(cbox.lo[0]),
                                      static_cast<std::int32_t>(cbox.lo[1]),
                                      static_cast<std::int32_t>(cbox.lo[2])};
            bool any = false;
            for (std::size_t i = 0; i < n_src; ++i) {
                if (count[i] > 0) continue;
                int wo = 0, cf = 0, cb = 0;
                winding_split(out.sources[i], geom::to_homogeneous(corner),
                              out.table.at(all_split.empty() ? PlaneId{0} : all_split.front()), &wo,
                              &cf, &cb, ray_support(i, &st.ray_tri_tests));
                KRISITE_CHECK(cf == 0 && cb == 0,
                              "early-out: セルの隅が source の曲面に載っている"
                              "（曲面が無いはずのセル）");
                forced[i] = wo;
                forced_known[i] = 1;
                if (wo < 0) ++st.early_out_negative;  // **欠陥が届く範囲を数えます**
                ++st.early_out_raycasts;
                any = true;
            }
            if (any) ++st.early_out_cells;
        }

        // ---- ★ 到達可能性解析の【測定】（`SPEC-phase5.md` §5.10.8）--------------
        //
        // **判定するだけで、まだ捨てていません。出力は 1 ビットも変わりません。**
        //
        // **指示関数が「このセルに居る source」に依存しないなら、
        // その葉のどの断片も `in_front == in_back` になり、1 枚も出力されません。**
        // **したがって葉ごと捨てられます**（EMBER §4.5.2 の規則）。
        //
        // **費用は葉あたり指示関数の節点数**（数十命令）で、葉の仕事に比べて無視できます。
        bool eo_const_here = false;
        {
            bool any_known = false;
            for (std::size_t i = 0; i < n_src; ++i) {
                if (forced_known[i] != 0) any_known = true;
            }
            if (any_known) {
                ++st.eo_forced_leaves;
                const int abs_v = out.indicator.eval_abstract(forced, forced_known);
                if (abs_v != Indicator::kAbsUnknown) {
                    eo_const_here = true;
                    ++st.eo_const_leaves;
                    st.eo_const_input += in_leaf;
                    st.eo_const_input_sq += in_leaf * in_leaf;
                    st.eo_const_polys += here.size();
                    st.eo_const_poly_sq += here.size() * here.size();
                }
            }
        }
        // **★ 定値なら、この葉は 1 枚も出力しません。葉ごと捨てます**（§5.10.8）。
        //
        // **論証**: 出力されるのは `in_front != in_back` の領域だけ。
        // $w_{front}$ と $w_{back}$ が違うのは**断片に載っている面の source** の成分だけで、
        // その source はこのセルに三角形を持つ（＝ `forced_known` が偽）。
        // **確定した成分だけで指示関数の値が決まるなら、表裏は必ず一致します。**
        if (eo_const_here && opt.early_out_reachability) {
            ++st.eo_dropped_leaves;
            ++st.empty_cells;
            outl.empty_cell = true;
            return;
        }
        // **★ 定値の葉で実際に使う仕事を測ります**（代理ではなく、省ける量そのもの）。
        // **捨てる旗が立っていると、ここには来ません**（測定は旗を落として行います）。
        const std::size_t eo_slots0 = st.bsp_cut_slots;
        const std::size_t eo_frags0 = st.frag_edges_count;

        // セル面の平面（保持側つき）。**登録は並列区間の前で済ませています**
        const std::vector<CellPlane>& cps = cell_planes_of[li];

        // 分割平面の絞り込み（`SPEC-phase2.md` §2.3）
        std::vector<PlaneId> culled;
        const bool need_global_split = !opt.local_bsp || (opt.leaf_cull_out != nullptr);
        if (need_global_split) {
            if (opt.cull_planes) {
                const std::int64_t* clo = cbox.lo;
                const std::int64_t* chi = cbox.hi;
                for (PlaneId q : all_split) {
                    if (geom::plane_crosses_box(out.table.at(q), clo, chi)) culled.push_back(q);
                }
            }
            const std::vector<PlaneId>& sp_ref = opt.cull_planes ? culled : all_split;
            st.split_plane_slots += all_split.size();
            st.split_planes_used += sp_ref.size();
            if (opt.leaf_cull_out != nullptr) (*opt.leaf_cull_out)[li] = sp_ref.size();
        }
        // max_planes_per_cell は診断フック（leaf_cull_out）の有無に依らず一定の意味論を保つ
        st.max_planes_per_cell =
            std::max(st.max_planes_per_cell,
                     opt.local_bsp ? cell_tri_groups.size()
                                   : (opt.cull_planes ? culled.size() : all_split.size()));
        const std::vector<PlaneId>& split_planes = opt.cull_planes ? culled : all_split;

        // ---- 局所 BSP の切断集合（`SPEC-phase3.md` §5.4）★ ----------------------
        //
        // 断片 $t$ を切るのは、**このセルに実際に居る三角形**のうち
        // $t$ の支持平面に触れるものの平面だけです。過剰分割は「箱を横切る全平面」で
        // 切っていました（`SPEC-phase1.md` §4.3.1）。
        //
        // **多角形からではなく source の三角形から作ります。** 連鎖では前段で消えた面が
        // あるので、多角形から集めると**共平面シートの境界を切り落とせません**
        // （`planes_of_src` を source から作っているのと同じ理由）。共平面シートの境界は
        // 隣接三角形との共有辺なので、その隣接三角形の平面で切られます。
        //
        // **保守的に平面まるごとで切ります**（EMBER Fig. 7）。交差線分だけを入れると
        // 断片が凸でなくなります。
        //
        // 切断集合は**支持平面だけで決まります。** セル内でメモ化することで、
        // 同じ平面に載る別々の多角形が必ず同じ切り方をすることが保証されます
        // （`region_key` で潰すために要ります）。
        std::unordered_map<PlaneId, std::vector<PlaneId>> cuts_memo;
        auto cuts_for = [&](PlaneId sup) -> const std::vector<PlaneId>& {
            const auto it = cuts_memo.find(sup);
            if (it != cuts_memo.end()) return it->second;
            const geom::PlaneD& sp = out.table.at(sup);
            std::vector<PlaneId> cs;
            for (const auto& grp : cell_tri_groups) {
                if (grp.pid == sup) continue;  // 共平面は §5.4.1（全順序）の担当
                ++st.bsp_cut_slots;
                if (single_src_cell) ++st.bsp_cut_slots_single;
                bool touch = false;
#if defined(KRISITE_MUTATION_BSP_NEVER_CUT)
                // 変異 16: **局所 BSP の切断条件を常に偽にする**（1 枚も切らない）。
                // 断片の相対内部をシートが横切るので、代表点 1 点の分類が壊れます。
#else
                for (std::uint32_t k = grp.begin; k < grp.end; ++k) {
                    const auto& ref = flat_tri_planes[k];
                    const mesh::TriMesh& m = out.sources[ref.src];
                    if (detail::tri_touches_plane(sp, m, m.triangles[ref.tri])) {
                        touch = true;
                        break;
                    }
                }
#endif
                if (touch) {
                    cs.push_back(grp.pid);
                    ++st.bsp_cuts_used;
                    if (single_src_cell) ++st.bsp_cuts_used_single;
                } else {
                    ++st.bsp_cuts_skipped;
                }
            }
            return cuts_memo.emplace(sup, std::move(cs)).first->second;
        };

        st.ms_arr_prep += a_lap();

        KRISITE_ALLOC_TAG(4);  // 断片の生成（クリップ + 局所 BSP）
        // **★ G1: 切断ループの器を葉の外で持ち、`clear()` で容量を使い回します**（§5.10.12.4）。
        // **従来は多角形 × 切断ごとに `next` を新しく作っていました**（確保の 17.7%）。
        // **`opt.alloc_reuse & 1` が偽なら従来どおり**（正解器）。
        const bool reuse_pieces = (opt.alloc_reuse & 1u) != 0;
        std::vector<Fragment> pieces_buf, next_buf;
        for (std::size_t idx : here) {
            FrTimer frt{opt.measure_frag, tl_fr[tid], Clock::now(), 0};
            Fragment frag = polys[idx].frag;
            const octree::Aabb& paabb = polys[idx].aabb;
            bool alive = true;
            for (std::size_t ci = 0; ci < cps.size(); ++ci) {
                const CellPlane& cp = cps[ci];
                if (cp.id == frag.support) continue;
#if !defined(KRISITE_FRAGMENT_CUTBITS) && !defined(KRISITE_EXPERIMENT_REGION_HIST) && \
    !defined(KRISITE_COUNT_PREDICATES)
                if (cps.size() == 6) {
                    const int ax = static_cast<int>(ci >> 1);
                    if ((ci & 1u) == 0u) {
                        if (paabb.lo[ax] >= cbox.lo[ax] && paabb.hi[ax] > cbox.lo[ax]) continue;
                    } else {
                        if (paabb.hi[ax] <= cbox.hi[ax] && paabb.lo[ax] < cbox.hi[ax]) continue;
                    }
                }
#endif
                if (!clip_fragment(out.table, frag, cp.id, cp.keep, cache)) {
                    alive = false;
                    break;
                }
            }
            if (!alive) continue;
            frt.mark(1);

            // **局所 BSP**（§5.4）。`local_bsp` を切ると過剰分割に戻ります
            // （CP3 までの挙動 = §10.1 の正解器）。
            //
            // **NSI が宣言されていれば、単一 source のセルでは切りません**
            // （`SPEC-phase3.md` §5.4.1、EMBER §4.5.1）。
            //
            // **根拠**: 定理 7.2 が要求するのは「断片の相対内部を曲面が横切らない」こと。
            // このセルに居る曲面はその source のものだけで、**自己交差が無いなら
            // 三角形どうしは交わりません。** 平面まるごとで切っているのは保守的な
            // 近似（EMBER Fig. 7）なので、**交わらないと分かっていれば省けます。**
            //
            // **宣言が無ければ従来どおり切ります**（既定は偽。安全側）。
            const bool skip_bsp =
                single_src_cell && single_src_index < out.nsi.size() && out.nsi[single_src_index];
            if (skip_bsp) ++st.bsp_cells_skipped_nsi;
            const std::vector<PlaneId>& cut_planes =
                !opt.local_bsp ? split_planes : (skip_bsp ? kNoCuts : cuts_for(frag.support));
            // 変異「局所 BSP の交差線分を 1 本落とす」（`SPEC-phase3.md` §10.5）。
            //
            // **落とすと断片が相手の曲面をまたいだまま残ります。** 代表点 1 点で
            // 分類できる前提（定理 7.2）が崩れるので、位相か体積に出るはずです。
            // **過剰分割の側では落としません**（そちらは正解器なので）。
            std::size_t cut_begin = 0;
#if defined(KRISITE_MUTATION_BSP_DROP_ONE_CUT)
            if (opt.local_bsp && !cut_planes.empty()) cut_begin = 1;
#endif
            std::vector<Fragment> pieces_own;
            std::vector<Fragment>& pieces = reuse_pieces ? pieces_buf : pieces_own;
            pieces.clear();
            // **O3（`opt.bsp_skip_disjoint`）の材料**: 断片は「多角形の箱 ∩
            // セルの箱」の中にある（整数）。
            // 切る三角形の箱がこれと交わらなければ、その平面で切る必要はありません（超集合を切るだけ）。
            octree::Aabb fbox = polys[idx].aabb;
            for (int t = 0; t < 3; ++t) {
                fbox.lo[t] = std::max(fbox.lo[t], cbox.lo[t]);
                fbox.hi[t] = std::min(fbox.hi[t], cbox.hi[t]);
            }
            // 厳密な比較（値 2）は元の断片を読むので、そのときだけ複製を残す
            const Fragment frag_keep = (skip_mode >= 2) ? frag : Fragment{};
            pieces.push_back(std::move(frag));
            frt.mark(2);
            KRISITE_ALLOC_TAG(14);  // 切断ループ（切断ごとの next と、split の中身）
            for (std::size_t ci = cut_begin; ci < cut_planes.size(); ++ci) {
                const PlaneId q = cut_planes[ci];
                // ---- ★ 多角形の箱が平面の片側に完全にあれば、頂点を評価せずに飛ばす（7 例目）----
                //
                // 断片は fbox（多角形の箱 ∩ セルの箱）の中にある。fbox の 2
                // つの極値の隅（平面の法線の向きで選ぶ）が
                // 同じ符号なら箱全体がその側にあり、`split_fragment_into` は全断片で早期 return
                // する。
                // **同じ判定を整数点 2 つの `side` で済ませる**（出力は不変）。
                if (skip_boxside) {
                    const geom::PlaneD& qp = out.table.at(q);
                    const int sa = arith::sign(qp.a), sb2 = arith::sign(qp.b),
                              sc = arith::sign(qp.c);
                    const geom::IPoint lo{
                        static_cast<std::int32_t>(sa >= 0 ? fbox.lo[0] : fbox.hi[0]),
                        static_cast<std::int32_t>(sb2 >= 0 ? fbox.lo[1] : fbox.hi[1]),
                        static_cast<std::int32_t>(sc >= 0 ? fbox.lo[2] : fbox.hi[2])};
                    const geom::IPoint hi{
                        static_cast<std::int32_t>(sa >= 0 ? fbox.hi[0] : fbox.lo[0]),
                        static_cast<std::int32_t>(sb2 >= 0 ? fbox.hi[1] : fbox.lo[1]),
                        static_cast<std::int32_t>(sc >= 0 ? fbox.hi[2] : fbox.lo[2])};
                    const int s_lo = geom::side(qp, lo);
                    if (s_lo != 0 && s_lo == geom::side(qp, hi)) {
                        st.bsp_skip_boxside += pieces.size();
                        continue;
                    }
                }
                // ---- ★ O3: 切る三角形が触れない断片は切らない（`SPEC-phase5.md` §5.10.14.24）----
                //
                // 三角形が断片と交わらないなら、その断片をその平面で切る必要はありません
                // （分類については健全。定理 7.2 の前提は保たれます）。
                // **残る懸念は「共平面に載る別々の多角形が違う切り方をして `region_key`
                // が潰せなくなる」**で、 証明かコーパスケースが要ります（条件
                // 1。仕様側）。**それまで既定は 0。**
                //
                // 値 1: 整数の箱どうし（多角形の箱 ∩ セルの箱 と 三角形の箱）だけ。安い。
                // 値 2: 1 で交わるときは、断片の頂点と三角形の箱の厳密な比較（Phase 3 の実験）。
                if (skip_mode != 0) {
                    bool touches = false;
                    bool need_exact = false;
                    const auto it = std::lower_bound(
                        cell_tri_groups.begin(), cell_tri_groups.end(), q,
                        [](const PlaneGroupRange& g, PlaneId pid) { return g.pid < pid; });
                    if (it != cell_tri_groups.end() && it->pid == q) {
                        for (std::uint32_t k = it->begin; k < it->end; ++k) {
                            const auto& ref = flat_tri_planes[k];
                            const octree::Aabb& tb = src_aabb[ref.src][ref.tri];
                            bool ov = true;
                            for (int t = 0; t < 3 && ov; ++t) {
                                ov = fbox.lo[t] <= tb.hi[t] && tb.lo[t] <= fbox.hi[t];
                            }
                            if (!ov) continue;
                            if (skip_mode >= 2) {
                                need_exact = true;
                                if (!detail::fragment_outside_box(out.table, frag_keep, tb,
                                                                  cache)) {
                                    touches = true;
                                    break;
                                }
                            } else {
                                touches = true;
                                break;
                            }
                        }
                    }
                    if (!touches) {
                        // **`bsp_cuts_skipped` には足しません。** あちらは（支持平面 ×
                        // 候補平面）の単位で `bsp_cut_slots == used + skipped`
                        // の恒等式（`test_soup.cpp`）を守っています。 O3 の飛ばしは（断片 ×
                        // 平面）の単位なので、別の計数で持ちます。
                        if (need_exact) {
                            ++st.bsp_skip_exact;
                        } else {
                            ++st.bsp_skip_box;
                        }
                        continue;
                    }
                }
                std::vector<Fragment> next_own;
                std::vector<Fragment>& next = reuse_pieces ? next_buf : next_own;
                next.clear();
                // **切ると 1 個が 2 個になるので、`pieces.size()` の予約では溢れます**
                // （§5.10.12.4 の刻みで、`next` の伸長が新 `edge` より多いと分かりました）。
                next.reserve(2 * pieces.size());
                for (Fragment& p : pieces) {
                    // **★ 既定は移動で積みます**（`split_fragment_into`。§5.10.12.4）。
                    // **従来の形は `opt.split_legacy` で残しています**（正解器）。
                    KRISITE_ALLOC_TAG(15);  // split_fragment_into の中身（新 edge）
                    if (opt.split_legacy) {
                        if (q == p.support) {
                            next.push_back(p);
                            continue;
                        }
                        const SplitResult r = split_fragment(out.table, p, q, cache);
                        if (r.has_pos) next.push_back(r.pos);
                        if (r.has_neg) next.push_back(r.neg);
                    } else {
                        split_fragment_into(out.table, std::move(p), q, cache, next);
                    }
                }
                // **実際に分けた数**（切断で 1 個が 2 個になった数 = 増えた分）
                st.bsp_split_attempts += pieces.size();
                st.bsp_split_actual += next.size() - pieces.size();
                pieces.swap(next);
            }
            frt.mark(3);
            // **切断平面に一度も分けられなかった断片**（= 1 個のまま）。O2 の前提の計数
            if (pieces.size() == 1) ++st.frags_uncut;
            const bool uncut_here = (pieces.size() == 1);
            for (Fragment& p : pieces) {
                local_uncut.push_back(uncut_here ? 1 : 0);
                // **無次元群**（`PERF.md` §1.8）。辺数 = 頂点数
                st.frag_edges_total += p.edge.size();
                ++st.frag_edges_count;
                st.frag_edges_max = std::max(st.frag_edges_max, p.edge.size());
                local.push_back(std::move(p));
                local_src.push_back(polys[idx].src);
                local_tag.push_back(polys[idx].tag);
                local_box.push_back(polys[idx].aabb);
            }
        }

        st.ms_arr_frag += a_lap();

        // ---- 共平面重複を【互いの辺平面で切って揃える】（EMBER §4.3 の C4）------
        //
        // **面併合をやめた代償です**（§3.1.4）。同じ平面に載る面が別々の三角形分割を
        // 持つと、重なりの領域が一致せず、`region_key` で潰せません。
        //
        // 支持平面が同じ断片どうしを、**相手の辺平面**で切ると領域が揃います。
        // 自分の辺平面で切っても no-op なので、まとめて適用して構いません。
        {
            KRISITE_ALLOC_TAG(5);  // 共平面重複の揃え
            std::map<PlaneId, std::vector<std::size_t>> by_sup;
            for (std::size_t i = 0; i < local.size(); ++i) by_sup[local[i].support].push_back(i);

            // **新しい配列を組み立てます。** 元の配列を消しながら回すと、
            // 2 つ目のグループ以降で添字が無効になります（実際に踏みました）。
            std::vector<Fragment> nl;
            std::vector<std::uint32_t> ns, nt;
            std::vector<octree::Aabb> nb;
            std::vector<char> nu;
            for (const auto& g : by_sup) {
                // 由来が 1 つだけなら、同じ多角形の断片どうしなので揃っています
                bool multi = false;
                for (std::size_t i : g.second) {
                    if (local_src[i] != local_src[g.second.front()] ||
                        local_tag[i] != local_tag[g.second.front()]) {
                        multi = true;
                        break;
                    }
                }
                if (g.second.size() < 2 || !multi) {
                    for (std::size_t i : g.second) {
                        nl.push_back(local[i]);
                        ns.push_back(local_src[i]);
                        nt.push_back(local_tag[i]);
                        nb.push_back(local_box[i]);
                        nu.push_back(local_uncut[i]);
                    }
                    continue;
                }
                std::vector<PlaneId> es;
                for (std::size_t i : g.second) {
                    es.insert(es.end(), local[i].edge.begin(), local[i].edge.end());
                }
                std::sort(es.begin(), es.end());
                es.erase(std::unique(es.begin(), es.end()), es.end());

                std::vector<Fragment> pieces_buf2, next_buf2;  // G1（共平面の揃えでも使い回す）
                for (std::size_t i : g.second) {
                    std::vector<Fragment> pieces_own;
                    std::vector<Fragment>& pieces = reuse_pieces ? pieces_buf2 : pieces_own;
                    pieces.clear();
                    pieces.push_back(local[i]);
                    for (PlaneId q : es) {
                        std::vector<Fragment> next_own;
                        std::vector<Fragment>& next = reuse_pieces ? next_buf2 : next_own;
                        next.clear();
                        next.reserve(2 * pieces.size());
                        for (Fragment& p : pieces) {
                            if (opt.split_legacy) {
                                if (q == p.support) {
                                    next.push_back(p);
                                    continue;
                                }
                                const SplitResult r = split_fragment(out.table, p, q, cache);
                                if (r.has_pos) next.push_back(r.pos);
                                if (r.has_neg) next.push_back(r.neg);
                            } else {
                                split_fragment_into(out.table, std::move(p), q, cache, next);
                            }
                        }
                        pieces.swap(next);
                    }
                    // 揃えで分かれたら「分けられた」側に数える
                    const char u2 = (pieces.size() == 1) ? local_uncut[i] : 0;
                    for (Fragment& p : pieces) {
                        nl.push_back(std::move(p));
                        ns.push_back(local_src[i]);
                        nt.push_back(local_tag[i]);
                        nb.push_back(local_box[i]);
                        nu.push_back(u2);
                    }
                }
            }
            local.swap(nl);
            local_src.swap(ns);
            local_tag.swap(nt);
            local_box.swap(nb);
            local_uncut.swap(nu);
        }

        st.ms_arr_coplanar += a_lap();

        KRISITE_ALLOC_TAG(6);  // 葉の出力へ移す
        outl.frags = std::move(local);
        outl.src = std::move(local_src);
        outl.tag = std::move(local_tag);
        outl.box = std::move(local_box);
        outl.uncut = std::move(local_uncut);
        outl.forced = forced;
        outl.forced_known = forced_known;
        // ---- ★ 縫合の葉ごとの部分（`SPEC-phase5.md` §5.10.13.3）-------------------------
        //
        // **葉の中で閉じる仕事をここで済ませます**（並列。スレッド局所の構成点キャッシュを使う）。
        //   1. 平面 3 つ組の鍵で重複を除く（従来は大域の `std::map`）
        //   2. 値で整列し、`h_equal` の区分を【類】にする（従来は大域の整列）
        //   3. 類の代表点が葉の閉じた箱の【境界】に載るかを印す
        //      （§12.1 の補題の対偶: 内部の点は他の葉と併合され得ない。実測 16/16 で違反 0）
        // **大域に残るのは、境界の類だけの整列と、札の配布です。**
        if (stitch_par) {
            KRISITE_ALLOC_TAG(7);
            struct LKeySlot {
                std::array<PlaneId, 3> key{kNoPlane, kNoPlane, kNoPlane};
                std::uint32_t id = 0xFFFFFFFFu;
            };
            auto hash_lkey = [](const std::array<PlaneId, 3>& k) noexcept -> std::size_t {
                std::uint64_t x = static_cast<std::uint64_t>(k[0]) * 0x9e3779b97f4a7c15ULL;
                x ^= static_cast<std::uint64_t>(k[1]) * 0xbf58476d1ce4e5b9ULL;
                x ^= static_cast<std::uint64_t>(k[2]) * 0x94d049bb133111ebULL;
                x ^= x >> 30;
                x *= 0xbf58476d1ce4e5b9ULL;
                return static_cast<std::size_t>(x ^ (x >> 27));
            };
            std::size_t lcap = 16;
            const std::size_t lest = outl.frags.size() * 4;
            while (lcap < lest) lcap <<= 1;
            std::vector<LKeySlot> ltab(lcap);
            std::vector<geom::HPointD> lp;
            lp.reserve(outl.frags.size() * 2);
            outl.lraw_off.reserve(outl.frags.size() + 1);
            for (const Fragment& f : outl.frags) {
                outl.lraw_off.push_back(static_cast<std::uint32_t>(outl.lraw_items.size()));
                const std::size_t n = vertex_count(f);
                for (std::size_t i = 0; i < n; ++i) {
                    const auto k = detail::vertex_key(f, i);
                    if ((lp.size() + 1) * 10 >= ltab.size() * 7) {
                        std::vector<LKeySlot> nt(ltab.size() * 2);
                        const std::size_t nmask = nt.size() - 1;
                        for (const LKeySlot& sl : ltab) {
                            if (sl.id == 0xFFFFFFFFu) continue;
                            std::size_t pos = hash_lkey(sl.key) & nmask;
                            while (nt[pos].id != 0xFFFFFFFFu) pos = (pos + 1) & nmask;
                            nt[pos] = sl;
                        }
                        ltab.swap(nt);
                    }
                    const std::size_t mask = ltab.size() - 1;
                    std::size_t pos = hash_lkey(k) & mask;
                    std::uint32_t pid = 0;
                    while (true) {
                        LKeySlot& sl = ltab[pos];
                        if (sl.id == 0xFFFFFFFFu) {
                            pid = static_cast<std::uint32_t>(lp.size());
                            sl.key = k;
                            sl.id = pid;
                            lp.push_back(fragment_vertex(out.table, f, i, cache));
                            break;
                        }
                        if (sl.key == k) {
                            pid = sl.id;
                            break;
                        }
                        pos = (pos + 1) & mask;
                    }
                    outl.lraw_items.push_back(pid);
                }
            }
            outl.lraw_off.push_back(static_cast<std::uint32_t>(outl.lraw_items.size()));

            struct PSlot {
                std::uint64_t hash = 0;
                std::uint32_t rep = 0xFFFFFFFFu;
            };
            std::size_t pcap = 16;
            while (pcap < lp.size() * 2) pcap <<= 1;
            std::vector<PSlot> ptab(pcap);
            const std::size_t pmask = pcap - 1;
            std::vector<std::uint32_t> uniq_reps;
            uniq_reps.reserve(lp.size());
            std::vector<std::uint32_t> lp_to_u(lp.size());
            std::vector<std::uint32_t> fallback_u;
            for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(lp.size()); ++i) {
                std::uint64_t h = 0;
                if (geom::detail::hpoint_projective_hash(lp[i], &h)) {
                    std::size_t pos = static_cast<std::size_t>(h) & pmask;
                    std::uint32_t found = 0xFFFFFFFFu;
                    while (true) {
                        PSlot& sl = ptab[pos];
                        if (sl.rep == 0xFFFFFFFFu) break;
                        if (sl.hash == h && geom::h_equal(lp[uniq_reps[sl.rep]], lp[i])) {
                            found = sl.rep;
                            break;
                        }
                        pos = (pos + 1) & pmask;
                    }
                    if (found == 0xFFFFFFFFu) {
                        for (std::uint32_t fu : fallback_u) {
                            if (geom::h_equal(lp[uniq_reps[fu]], lp[i])) {
                                found = fu;
                                break;
                            }
                        }
                    }
                    if (found == 0xFFFFFFFFu) {
                        const auto uid = static_cast<std::uint32_t>(uniq_reps.size());
                        uniq_reps.push_back(i);
                        ptab[pos] = PSlot{h, uid};
                        lp_to_u[i] = uid;
                    } else {
                        lp_to_u[i] = found;
                        ++st.merged_by_value;
                    }
                } else {
                    std::uint32_t found = 0xFFFFFFFFu;
                    for (std::uint32_t u = 0; u < static_cast<std::uint32_t>(uniq_reps.size());
                         ++u) {
                        if (geom::h_equal(lp[uniq_reps[u]], lp[i])) {
                            found = u;
                            break;
                        }
                    }
                    if (found == 0xFFFFFFFFu) {
                        const auto uid = static_cast<std::uint32_t>(uniq_reps.size());
                        uniq_reps.push_back(i);
                        fallback_u.push_back(uid);
                        lp_to_u[i] = uid;
                    } else {
                        lp_to_u[i] = found;
                        ++st.merged_by_value;
                    }
                }
            }
            std::vector<geom::detail::ApproxPt> uapprox(uniq_reps.size());
            std::vector<std::uint32_t> uord(uniq_reps.size());
            for (std::uint32_t u = 0; u < static_cast<std::uint32_t>(uniq_reps.size()); ++u) {
                uord[u] = u;
                uapprox[u] = geom::detail::make_approx_pt(lp[uniq_reps[u]]);
            }
            std::sort(uord.begin(), uord.end(), [&](std::uint32_t a, std::uint32_t b) {
                return geom::detail::approx_lex_less(lp[uniq_reps[a]], uapprox[a], lp[uniq_reps[b]],
                                                     uapprox[b]);
            });
            std::vector<std::uint32_t> u_to_cid(uniq_reps.size());
            const octree::CellBox bx = octree::box_of(leaves[li]);
            outl.cls_pt.reserve(uniq_reps.size());
            outl.cls_bd.reserve(uniq_reps.size());
            for (std::uint32_t cid = 0; cid < static_cast<std::uint32_t>(uord.size()); ++cid) {
                const std::uint32_t u = uord[cid];
                u_to_cid[u] = cid;
                const geom::HPointD& hp = lp[uniq_reps[u]];
                bool on_bd = false;
                for (int t = 0; t < 3 && !on_bd; ++t) {
                    const auto ax = static_cast<geom::Axis>(t);
                    on_bd = geom::cmp_axis_int(hp, bx.lo[t], ax) == 0 ||
                            geom::cmp_axis_int(hp, bx.hi[t], ax) == 0;
                }
                outl.cls_pt.push_back(hp);
                outl.cls_bd.push_back(on_bd ? 1 : 0);
            }
            for (std::uint32_t& v : outl.lraw_items) v = u_to_cid[lp_to_u[v]];
            st.ms_arr_stitch += a_lap();
        }
        outl.active = !outl.frags.empty();
        if (outl.active) ++st.active_cells;
        if (eo_const_here) {
            st.eo_const_bsp_slots += st.bsp_cut_slots - eo_slots0;
            st.eo_const_frags += st.frag_edges_count - eo_frags0;
        }
    });

    for (unsigned k = 0; k < nthreads; ++k) {
        st.ms_fr_clip += tl_fr[k][0];
        st.ms_fr_prep += tl_fr[k][1];
        st.ms_fr_cut += tl_fr[k][2];
        st.ms_fr_commit += tl_fr[k][3];
    }
    // **葉の順に結合します**（§4.2 の正準な順序）。
    //
    // > **中核の出力は、実はこの順序に依存しません。** 縫合（§5）が構成点を
    // > `lex_less` で整列してから番号を振り直すので、**下流で正準化されます。**
    // > それでも葉の順で結合するのは、**依存していないことを確かめずに済ませない**
    // > ためです（順序を変えても同じ、を偶然に頼らない）。
    // >
    // > **依存が残っているのは分類の結合のほうです**（出力の多角形の並びが変わります）。
    KRISITE_ALLOC_TAG(6);  // 葉の出力を平坦化（frags / frag_cell / frag_box）
    for (std::size_t li = 0; li < leaves.size(); ++li) {
        LeafOut& o = leaf_out[li];
        for (std::size_t i = 0; i < o.frags.size(); ++i) {
            frags.push_back(std::move(o.frags[i]));
            frag_cell.push_back(leaves[li]);
            frag_src.push_back(o.src[i]);
            frag_tag.push_back(o.tag[i]);
            frag_box.push_back(o.box[i]);
            frag_uncut.push_back(i < o.uncut.size() ? o.uncut[i] : 0);
            frag_forced.push_back(o.forced);
            frag_forced_known.push_back(o.forced_known);
        }
    }
    // **★ arrange 側の構成点キャッシュの統計を集めます**（`SPEC-phase5.md` §5.10.11）。
    //
    // > **2026-09-09 まで、集めていたのは【分類側】（`tl_cache2`）だけでした。**
    // > **`split_fragment` は頂点ごとに `fragment_vertex` を呼ぶので、
    // > 探索の大半は arrange 側にあります。**
    // > **`CLAUDE.md`「計装がどちらにあるかも確かめてください」の 3 度目です。**
    for (unsigned k = 0; k < nthreads; ++k) {
        tl_stats[k].cache_hits = tl_cache[k].hits();
        tl_stats[k].cache_misses = tl_cache[k].misses();
        tl_stats[k].cache_entries = tl_cache[k].entries();
        tl_stats[k].cache_bytes = tl_cache[k].bytes();
    }
    for (const BoolStats& t : tl_stats) detail::merge_stats(st, t);
    st.raw_fragments = frags.size();
    // **未分割の断片を持つ元の三角形の数**（O2 の群の数の下界。`frags_uncut - frags_uncut_tris`
    // がレイの削減の上界）
    {
        std::vector<std::vector<char>> seen(n_src);
        for (std::size_t i = 0; i < n_src; ++i) seen[i].assign(out.sources[i].triangles.size(), 0);
        std::size_t uncut = 0, tris = 0;
        for (std::size_t fi = 0; fi < frags.size(); ++fi) {
            if (frag_uncut[fi] == 0) continue;
            ++uncut;
            std::vector<char>& sv = seen[frag_src[fi]];
            if (frag_tag[fi] < sv.size() && sv[frag_tag[fi]] == 0) {
                sv[frag_tag[fi]] = 1;
                ++tris;
            }
        }
        st.frags_uncut = uncut;  // 葉ごとの和と同じ値のはず（揃えの後の印で数え直す）
        st.frags_uncut_tris = tris;
    }

    st.ms_arrange = lap(t_stage);
    if (opt.verbose_stages) {
        std::fprintf(stderr, "      [段] arrange 完了 %.2f s（葉 %zu / 断片 %zu）\n",
                     st.ms_arrange / 1000, st.leaf_nonempty, st.raw_fragments);
        std::fflush(stderr);
    }

    // ---- 5. 縫合（重複の仕分けに要る）----------------------------------------
    //
    // **ここが中核の逐次部分です**（実測 14.7%）。全構成点を大域の表に入れて
    // 値で併合するので、そのままでは並列にできません。**中核だけを並列化したときの
    // 上限は $1/0.161 = 6.2$ 倍**で、これは出口の頂点併合（`SPEC-phase4.md` §3.1）と
    // 同じ形の問題です。**並列整列 + 区分ごとの併合**で崩せますが、CP1 では扱いません。
    // ---- ★ 縫合は【検査のときだけ】走ります（`DESIGN-phase5-hotspots.md` §14）----
    //
    // **共平面重複の仕分けに頂点 ID を使うのをやめました。**
    // **鍵は `(セル, 支持平面, 切断の符号列)` です**（`detail::RegionKey2`）。
    //
    // **`opt.verify_region_key` が真のときだけ、従来の鍵も作って突き合わせます。**
    // **既定は偽です。** この段は実測で中核の 29.2% を占めていました。
    // **既定では従来どおり縫合します**（`opt.region_key_cuts` が偽）。
    // **真にすると新しい鍵（切断の符号列）で仕分け、従来の鍵とも突き合わせます。**
#if defined(KRISITE_FRAGMENT_CUTBITS)
    constexpr bool kFragmentCutbits = true;
#else
    constexpr bool kFragmentCutbits = false;
#endif
    const bool use_cuts = opt.region_key_cuts && kFragmentCutbits;
    const bool do_stitch = !use_cuts || opt.verify_region_key;
    PointCache stitch_cache(opt.point_cache_map);
    PointCache* const cache = opt.cache_points ? &stitch_cache : nullptr;
    std::map<std::array<PlaneId, 3>, std::uint32_t> by_key;
    std::vector<geom::HPointD> points;
    // **併合グループの空間的な広がり**（`SPEC-phase4.md` §2.6 / §5.4）。
    //
    // > **★ この計数は二項メッシュ経路にしか無く、スープ経路では一度も測られて
    // > いませんでした**（2026-09-05 に発覚。`DESIGN-phase5-hotspots.md` §9.4）。
    // > **「広がりが 1 セルとその隣接に収まる」は、縫合をセル並列にできるかの前提**で、
    // > **実際に使う経路で測っていなければ根拠になりません。**
    //
    // 点ごとに、その点を参照した断片のセル添字（最大深度に正規化）の範囲を持ちます。
    std::vector<std::array<std::uint32_t, 3>> pt_lo, pt_hi;
    // **並列化の前提の確認**（`opt.measure_stitch`。§5.10.13.3）: 点ごとに最初に参照した葉と、
    // 別の葉・別の深度から参照されたかの印
    std::vector<octree::Cell> pt_first_cell;
    std::vector<char> pt_multi, pt_mixed, pt_bd;
    // **断片の各頂点の【札】**（両経路が作る。仕分けと突き合わせはこれだけを読む）。
    // 従来経路では札 = 値の順位（0 から密）、葉ごとの経路では札 = (葉 << 32) | 類。
    std::vector<std::uint32_t> lab_off;
    std::vector<std::uint64_t> lab_items;
    auto t_st3 = Clock::now();
    if (!stitch_par) {
        const auto t_st0 = Clock::now();
        KRISITE_ALLOC_TAG(7);  // 縫合（構成点・by_key・整列・remap）
        // **★ G3: 断片ごとの頂点 ID 列を【平坦な配列 + 区切り】で持ちます**（§5.10.12.4）。
        // **従来は `std::vector<std::vector<>>` で、断片ごとに 1
        // 回確保していました**（確保の 9.7%）。
        // **縫合は逐次部分なので、壁時計に直に効きます。** `opt.alloc_reuse & 4`
        // が偽なら従来どおり。
        const bool raw_flat = (opt.alloc_reuse & 4u) != 0;
        std::vector<std::vector<std::uint32_t>> raw_nested((do_stitch && !raw_flat) ? frags.size()
                                                                                    : 0);
        std::vector<std::uint32_t> raw_items;
        std::vector<std::uint32_t> raw_off((do_stitch && raw_flat) ? frags.size() + 1 : 0, 0);
        if (do_stitch && raw_flat) raw_items.reserve(st.frag_edges_total);
        const auto raw_size = [&](std::size_t fi) -> std::size_t {
            return raw_flat ? (raw_off[fi + 1] - raw_off[fi]) : raw_nested[fi].size();
        };
        const auto raw_begin = [&](std::size_t fi) -> const std::uint32_t* {
            return raw_flat ? raw_items.data() + raw_off[fi] : raw_nested[fi].data();
        };
        for (std::size_t fi = 0; do_stitch && fi < frags.size(); ++fi) {
            const Fragment& f = frags[fi];
            const std::size_t n = vertex_count(f);
            if (raw_flat) {
                raw_off[fi] = static_cast<std::uint32_t>(raw_items.size());
            } else {
                raw_nested[fi].reserve(n);
            }
            for (std::size_t i = 0; i < n; ++i) {
                const auto k = detail::vertex_key(f, i);
                std::uint32_t cix[3];
                octree::normalized_index(frag_cell[fi], opt.depth, cix);
                auto it = by_key.find(k);
                if (it == by_key.end()) {
                    const auto id = static_cast<std::uint32_t>(points.size());
                    points.push_back(fragment_vertex(out.table, f, i, cache));
                    pt_lo.push_back({cix[0], cix[1], cix[2]});
                    pt_hi.push_back({cix[0], cix[1], cix[2]});
                    if (opt.measure_stitch) {
                        pt_first_cell.push_back(frag_cell[fi]);
                        pt_multi.push_back(0);
                        pt_mixed.push_back(0);
                        // **葉の閉じた箱の境界に載っているか**（§12.1 の補題の対偶: 内部の点は
                        // 他の葉と併合され得ない。**境界の点だけが大域の併合の候補**）
                        const octree::CellBox bx = octree::box_of(frag_cell[fi]);
                        const geom::HPointD& hp = points.back();
                        bool on_bd = false;
                        for (int t = 0; t < 3 && !on_bd; ++t) {
                            const auto ax = static_cast<geom::Axis>(t);
                            on_bd = geom::cmp_axis_int(hp, bx.lo[t], ax) == 0 ||
                                    geom::cmp_axis_int(hp, bx.hi[t], ax) == 0;
                        }
                        if (on_bd) ++st.pt_on_boundary;
                        pt_bd.push_back(on_bd ? 1 : 0);
                    }
                    it = by_key.emplace(k, id).first;
                } else if (opt.measure_stitch) {
                    const octree::Cell& c0 = pt_first_cell[it->second];
                    const octree::Cell& c1 = frag_cell[fi];
                    if (c0.depth != c1.depth || c0.i != c1.i || c0.j != c1.j || c0.k != c1.k) {
                        pt_multi[it->second] = 1;
                        if (c0.depth != c1.depth) pt_mixed[it->second] = 1;
                    }
                }
                if (raw_flat) {
                    raw_items.push_back(it->second);
                } else {
                    raw_nested[fi].push_back(it->second);
                }
                {
                    const std::uint32_t id2 = it->second;
                    for (int t = 0; t < 3; ++t) {
                        if (cix[t] < pt_lo[id2][t]) pt_lo[id2][t] = cix[t];
                        if (cix[t] > pt_hi[id2][t]) pt_hi[id2][t] = cix[t];
                    }
                }
            }
        }
        if (do_stitch && raw_flat)
            raw_off[frags.size()] = static_cast<std::uint32_t>(raw_items.size());
        st.constructed_points = points.size();
        st.ms_st_points = std::chrono::duration<double, std::milli>(Clock::now() - t_st0).count();
        const auto t_st1 = Clock::now();
        std::vector<std::uint32_t> order(points.size());
        (void)cache;
        for (std::uint32_t i = 0; i < order.size(); ++i) order[i] = i;
        std::sort(order.begin(), order.end(), [&](std::uint32_t a, std::uint32_t b) {
            return geom::lex_less(points[a], points[b]);
        });
        st.ms_st_sort = std::chrono::duration<double, std::milli>(Clock::now() - t_st1).count();
        const auto t_st2 = Clock::now();
        std::vector<std::uint32_t> remap(points.size());
        std::size_t merged_count = 0;
        for (std::size_t i = 0; i < order.size();) {
            std::size_t j = i;
            const auto id = static_cast<std::uint32_t>(merged_count++);
            while (j < order.size() && geom::h_equal(points[order[i]], points[order[j]])) {
                remap[order[j]] = id;
                ++j;
            }
            if (j - i > 1) st.merged_by_value += (j - i - 1);
            i = j;
        }
        st.merged_points = merged_count;
        st.ms_st_remap = std::chrono::duration<double, std::milli>(Clock::now() - t_st2).count();
        if (do_stitch) {
            lab_off.assign(frags.size() + 1, 0);
            for (std::size_t fi = 0; fi < frags.size(); ++fi) {
                lab_off[fi] = static_cast<std::uint32_t>(lab_items.size());
                for (const std::uint32_t* pv = raw_begin(fi); pv != raw_begin(fi) + raw_size(fi);
                     ++pv) {
                    lab_items.push_back(remap[*pv]);
                }
            }
            lab_off[frags.size()] = static_cast<std::uint32_t>(lab_items.size());
        }
    }  // !stitch_par（従来の縫合）
    if (stitch_par) {
        // ---- ★ 縫合の大域の部分（`SPEC-phase5.md` §5.10.13.3）------------------------
        //
        // **葉ごとの類に札 `(葉 << 32) | 類` を与え、境界に載る類だけを集めて値で併合します。**
        // 併合された類は最小の札を取ります。**札は葉の列挙順（整列済み）と葉の中の整列だけで
        // 決まるので、スレッド数に依りません**（決定性。§30.2）。
        KRISITE_ALLOC_TAG(7);
        const auto t_p0 = Clock::now();
        struct BdRef {
            std::uint64_t lab;
            const geom::HPointD* p;
        };
        std::vector<std::vector<std::uint64_t>> cls_lab(leaves.size());
        std::vector<BdRef> bd;
        std::size_t n_cls = 0;
        for (std::size_t li = 0; li < leaves.size(); ++li) {
            const LeafOut& o = leaf_out[li];
            cls_lab[li].resize(o.cls_pt.size());
            for (std::size_t c = 0; c < o.cls_pt.size(); ++c) {
                const std::uint64_t lab = (static_cast<std::uint64_t>(li) << 32) | c;
                cls_lab[li][c] = lab;
                if (o.cls_bd[c] != 0) bd.push_back(BdRef{lab, &o.cls_pt[c]});
            }
            n_cls += o.cls_pt.size();
        }
        st.constructed_points = n_cls;
        st.stitch_classes = n_cls;
        st.stitch_boundary_classes = bd.size();
        st.ms_st_points = std::chrono::duration<double, std::milli>(Clock::now() - t_p0).count();
        const auto t_p1 = Clock::now();
        std::sort(bd.begin(), bd.end(),
                  [](const BdRef& a, const BdRef& b) { return geom::lex_less(*a.p, *b.p); });
        st.ms_st_sort = std::chrono::duration<double, std::milli>(Clock::now() - t_p1).count();
        const auto t_p2 = Clock::now();
        std::size_t merged_across = 0;
        for (std::size_t i = 0; i < bd.size();) {
            std::size_t j = i;
            std::uint64_t mn = bd[i].lab;
            while (j < bd.size() && geom::h_equal(*bd[i].p, *bd[j].p)) {
                mn = std::min(mn, bd[j].lab);
                ++j;
            }
            for (std::size_t k = i; k < j; ++k) {
                cls_lab[bd[k].lab >> 32][bd[k].lab & 0xffffffffu] = mn;
            }
            merged_across += (j - i - 1);
            i = j;
        }
        st.merged_by_value += merged_across;
        st.merged_points = n_cls - merged_across;
        // **札を断片の頂点に配ります**（葉の順。`frags` の平坦化と同じ順）
        lab_off.assign(frags.size() + 1, 0);
        lab_items.reserve(st.frag_edges_total);
        std::size_t fi = 0;
        for (std::size_t li = 0; li < leaves.size(); ++li) {
            const LeafOut& o = leaf_out[li];
            for (std::size_t i = 0; i + 1 < o.lraw_off.size(); ++i) {
                lab_off[fi++] = static_cast<std::uint32_t>(lab_items.size());
                for (std::uint32_t k = o.lraw_off[i]; k < o.lraw_off[i + 1]; ++k) {
                    lab_items.push_back(cls_lab[li][o.lraw_items[k]]);
                }
            }
        }
        KRISITE_CHECK(fi == frags.size(), "縫合: 葉ごとの断片数と平坦化した断片数が合わない");
        lab_off[frags.size()] = static_cast<std::uint32_t>(lab_items.size());
        st.ms_st_remap = std::chrono::duration<double, std::milli>(Clock::now() - t_p2).count();
    }
    t_st3 = Clock::now();

    // ---- 6. 重複の仕分け（§4.3.3 / §5.5）-------------------------------------
    //
    // 同じ領域の断片は、(支持平面, 頂点集合) が一致します。**共平面重複は
    // 全順序で 1 枚だけ残します**（`SPEC-phase3.md` §5.4.1 / EMBER §4.3 の C4）。
    // **鍵は 2 通りあります**（`DESIGN-phase5-hotspots.md` §14）。
    //
    //   従来（既定）  (支持平面, 頂点 ID の整列集合)   ← 縫合が要る
    //   新しい        (セル, 支持平面, 切断の符号列)   ← 縫合が要らない。**連鎖で不可**
    //
    // **`RegionKey2` に統一して持ちます。** 従来の鍵は、
    // **頂点 ID の列を `cutbits` の位置に詰めて**表します（型を 2 つ持たないため）。
    KRISITE_ALLOC_TAG(8);  // 重複の仕分け（regions の map。鍵に vector）
    std::map<detail::RegionKey2, std::vector<std::size_t>> regions;
    for (std::size_t fi = 0; fi < frags.size(); ++fi) {
#if defined(KRISITE_FRAGMENT_CUTBITS)
        if (use_cuts) {
            if (vertex_count(frags[fi]) < 3) continue;
            regions[detail::RegionKey2{detail::cell_key(frag_cell[fi]), frags[fi].support,
                                       frags[fi].cutbits, frags[fi].ncuts}]
                .push_back(fi);
        } else {
#else
        {
#endif
            const std::size_t nv = lab_off[fi + 1] - lab_off[fi];
            if (nv < 3) continue;
            std::vector<std::uint64_t> packed(lab_items.begin() + lab_off[fi],
                                              lab_items.begin() + lab_off[fi + 1]);
            std::sort(packed.begin(), packed.end());
            packed.erase(std::unique(packed.begin(), packed.end()), packed.end());
            const auto np = static_cast<std::uint32_t>(packed.size());
            {
                KRISITE_ALLOC_TAG(16);  // 仕分け: map の節点と値の vector
                regions[detail::RegionKey2{0, frags[fi].support, std::move(packed), np}].push_back(
                    fi);
            }
        }
    }

    // ---- ★ 従来の鍵（頂点 ID）との突き合わせ（`opt.verify_region_key`）------------
    //
    // **置き換えが正しいことを示すのは、この検査だけです。**
    // **旗を外すと、示すものが無くなります**（§14.3.2）。
    //
    // **検査は「群の対応が両方向とも関数か」で行います。**
    // **群の数の一致では足りません**（違う断片が同じ群に入り得ます）。
    // **★ 突き合わせは `KRISITE_FRAGMENT_CUTBITS` のビルドでだけ走ります**（§5.10.5）。
    // **旗が無ければ符号列そのものが存在しないので、比較の材料がありません。**
    // **★ 突き合わせのうち、符号列を要するのは【食い違いの判定】だけです**（§5.10.5）。
    //
    // > **セルまたぎの計数（`region_cross_cell`）は頂点 ID の群とセルだけで決まるので、
    // > `KRISITE_FRAGMENT_CUTBITS` が無くても走ります。**
    // > **`SPEC-phase5.md` §5.10.6 の論証（箱を狭めるとまたぎが消える）の対偶は、
    // > 既定のビルドで守り続けます。**
    if (use_cuts || opt.verify_region_key) {
        std::map<detail::RegionKey, std::vector<std::size_t>> old_regions;
        // **札を密な番号に直します**（`RegionKey` は 32 ビットの番号を取る）
        std::vector<std::uint64_t> uniq(lab_items);
        std::sort(uniq.begin(), uniq.end());
        uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
        for (std::size_t fi = 0; fi < frags.size(); ++fi) {
            if (vertex_count(frags[fi]) < 3) continue;
            std::vector<std::uint32_t> ids;
            ids.reserve(lab_off[fi + 1] - lab_off[fi]);
            for (std::size_t k = lab_off[fi]; k < lab_off[fi + 1]; ++k) {
                ids.push_back(static_cast<std::uint32_t>(
                    std::lower_bound(uniq.begin(), uniq.end(), lab_items[k]) - uniq.begin()));
            }
            old_regions[detail::region_key(frags[fi].support, std::move(ids))].push_back(fi);
        }
        std::vector<std::size_t> g_old(frags.size(), 0), g_new(frags.size(), 0);
        std::size_t ko = 1;
        for (const auto& kv : old_regions) {
            for (std::size_t fi : kv.second) g_old[fi] = ko;
            ++ko;
        }
        // **`use_cuts` なら `regions` が既に新しい鍵。**
        // **そうでなければ、突き合わせのために新しい鍵を別に作ります。**
        std::map<detail::RegionKey2, std::vector<std::size_t>> cut_regions;
#if defined(KRISITE_FRAGMENT_CUTBITS)
        if (!use_cuts) {
            for (std::size_t fi = 0; fi < frags.size(); ++fi) {
                if (vertex_count(frags[fi]) < 3) continue;
                cut_regions[detail::RegionKey2{detail::cell_key(frag_cell[fi]), frags[fi].support,
                                               frags[fi].cutbits, frags[fi].ncuts}]
                    .push_back(fi);
            }
        }
#endif
        const auto& new_regions = use_cuts ? regions : cut_regions;
        std::size_t kn = 1;
        for (const auto& kv : new_regions) {
            for (std::size_t fi : kv.second) g_new[fi] = kn;
            ++kn;
        }
#if defined(KRISITE_FRAGMENT_CUTBITS)
        std::vector<std::size_t> o2n(old_regions.size() + 1, 0), n2o(new_regions.size() + 1, 0);
        std::vector<char> bad(old_regions.size() + 1, 0);
        for (std::size_t fi = 0; fi < frags.size(); ++fi) {
            if (g_old[fi] == 0) continue;
            const std::size_t a = g_old[fi], b = g_new[fi];
            if (o2n[a] == 0) {
                o2n[a] = b;
            } else if (o2n[a] != b) {
                bad[a] = 1;
            }
            if (n2o[b] == 0) {
                n2o[b] = a;
            } else if (n2o[b] != a) {
                bad[a] = 1;
            }
        }
        for (const auto& kv : old_regions) {
            ++st.region_cmp_groups;
            if (kv.second.size() >= 2) ++st.region_cmp_multi;
            if (bad[g_old[kv.second.front()]] != 0) ++st.region_cmp_mismatch;
        }
#else
        (void)g_new;
        (void)new_regions;
#endif
        // **群がセルをまたいでいないこと**（またぐと、新しい鍵で 2 つに割れます）
        //
        // **★ またいだ群については、【なぜまたぐか】まで降ります**
        // （`.claude/rules/deduction.md` §2.1。「またいだ」は 1 段目です）。
        //
        //   同じ辺平面集合か  … 同じ多角形が 2 つのセルに割り当てられた
        //   支持平面が軸平行か … その多角形がセル境界面に乗っている
        for (const auto& kv : old_regions) {
            const octree::Cell& c0 = frag_cell[kv.second.front()];
            bool cross = false;
            for (std::size_t fi : kv.second) {
                const octree::Cell& c1 = frag_cell[fi];
                if (c1.depth != c0.depth || c1.i != c0.i || c1.j != c0.j || c1.k != c0.k) {
                    cross = true;
                    break;
                }
            }
            if (!cross) continue;
            ++st.region_cross_cell;
            // **辺平面は集合として比べます。** 回転や始点の違いで列は変わり得ます。
            std::vector<PlaneId> e0 = frags[kv.second.front()].edge;
            std::sort(e0.begin(), e0.end());
            bool same_edges = true;
            for (std::size_t fi : kv.second) {
                std::vector<PlaneId> e1 = frags[fi].edge;
                std::sort(e1.begin(), e1.end());
                if (e1 != e0) {
                    same_edges = false;
                    break;
                }
            }
            if (same_edges) ++st.region_cross_cell_same_edges;
            const geom::PlaneD& sp0 = out.table.at(frags[kv.second.front()].support);
            const int nz = (arith::is_zero(sp0.a) ? 0 : 1) + (arith::is_zero(sp0.b) ? 0 : 1) +
                           (arith::is_zero(sp0.c) ? 0 : 1);
            if (nz == 1) ++st.region_cross_cell_axis_support;
        }
        st.region_hist_count = frags.size();
        for (const Fragment& f : frags) {
#if defined(KRISITE_FRAGMENT_CUTBITS)
            st.region_hist_total += f.ncuts;
            st.region_hist_max = std::max(st.region_hist_max, std::size_t{f.ncuts});
            if (f.ncuts > 256) ++st.region_bits_overflow;
#else
            (void)f;
#endif
        }
    }

    st.ms_st_regions = std::chrono::duration<double, std::milli>(Clock::now() - t_st3).count();
    // **並列化の前提の確認**（§5.10.13.3）: 葉をまたぐ点と、深度が混ざる点、接する葉の対
    if (opt.measure_stitch) {
        for (std::size_t i = 0; i < pt_multi.size(); ++i) {
            if (pt_multi[i] != 0) ++st.pt_multi_leaf;
            if (pt_mixed[i] != 0) ++st.pt_mixed_depth;
            // **補題の対偶の検査**: 葉をまたぐのに境界に無い点は 0 のはず
            if (pt_multi[i] != 0 && pt_bd[i] == 0) ++st.pt_multi_not_boundary;
        }
        // **閉じた箱が接する対**。$O(L^2)$ だが計測のときだけ
        // **空でない葉だけ**（固定深度では `leaves` に空の葉も全部入っているので、
        // 全部数えると 8^6 のセルの 26 近傍を数えることになり、対象と違います）
        std::vector<std::size_t> act;
        for (std::size_t li = 0; li < leaves.size(); ++li) {
            if (leaf_out[li].active) act.push_back(li);
        }
        std::vector<octree::CellBox> lb(act.size());
        for (std::size_t a = 0; a < act.size(); ++a) lb[a] = octree::box_of(leaves[act[a]]);
        std::vector<std::size_t> deg(act.size(), 0);
        for (std::size_t a = 0; a < act.size(); ++a) {
            for (std::size_t b = a + 1; b < act.size(); ++b) {
                bool touch = true;
                for (int t = 0; t < 3 && touch; ++t) {
                    touch = lb[a].lo[t] <= lb[b].hi[t] && lb[b].lo[t] <= lb[a].hi[t];
                }
                if (!touch) continue;
                ++st.leaf_adj_pairs;
                if (leaves[act[a]].depth != leaves[act[b]].depth) ++st.leaf_adj_mixed;
                ++deg[a];
                ++deg[b];
            }
        }
        for (std::size_t d : deg) st.leaf_adj_max = std::max(st.leaf_adj_max, d);
    }
    // **広がりの集計**（`SPEC-phase4.md` §2.6 の前提を、実際に使う経路で測る）
    for (std::size_t i = 0; i < pt_lo.size(); ++i) {
        std::size_t span = 0;
        for (int t = 0; t < 3; ++t) span = std::max(span, std::size_t{pt_hi[i][t] - pt_lo[i][t]});
        if (span > 0) ++st.merge_groups;
        st.max_merge_span = std::max(st.max_merge_span, span);
    }

    st.ms_stitch = lap(t_stage);
    if (opt.verbose_stages) {
        std::fprintf(stderr, "      [段] 縫合 完了 %.2f s（葉 %zu / 断片 %zu）\n",
                     st.ms_stitch / 1000, st.leaf_nonempty, st.raw_fragments);
        std::fflush(stderr);
    }

    // ---- 7. 分類（WNV。`SPEC-phase3.md` §5.1 / §14 の CP3 の変更 1）--------------
    //
    // **内外の 1 ビットではなく巻き数で持ちます。** 同じ曲面を 2 度跨ぐ配置
    // （同じメッシュを 2 度使う連鎖、入れ子、自己交差）は、真偽値では表せません。
    //
    // 断片の表裏の巻き数は `winding_split` が 3 つに分けて返します。
    //
    //   w_other  断片に載っていない面から決まる分（表裏で共通）
    //   c_front  法線の側（+N）で、載っている面が寄与する分
    //   c_back   反対側（-N）で寄与する分
    //
    // **載っている面を除いてからレイキャストする**のが要点です。境界上から飛ばすと
    // 契約（`point_on_boundary` でないこと）が破れます。
    struct Wnd {
        int w_other, c_front, c_back;
    };

    // **順序非依存の検査**（§14 の CP3 の判定）。分類が可変な共有状態に依存していれば、
    // 逆順にすると結果が変わります。依存していなければ幾何の多重集合は同じです。
    std::vector<const std::pair<const detail::RegionKey2, std::vector<std::size_t>>*> region_order;
    region_order.reserve(regions.size());
    for (const auto& kv : regions) region_order.push_back(&kv);
    if (opt.reverse_regions) std::reverse(region_order.begin(), region_order.end());

    // **分類も並列です**（`SPEC-phase4.md` §2）。領域は互いに独立で、
    // source メッシュへの読み取り専用アクセスしかありません。
    //
    // **メモ化（`PointCache`）はスレッド局所に持ちます**（§1.1）。
    // 命中率のために共有した瞬間に競合が入ります。**出力は 1 ビットも変わりません**
    // （キャッシュの有無で結果が変わらないことは Phase 2 で確かめてあります）。
    std::vector<PointCache> tl_cache2(nthreads, PointCache(opt.point_cache_map));
    // **分類の内訳の時計**（`opt.measure_classify`）。スレッドごとに 4 区分の CPU を足す
    std::vector<std::array<double, 4>> tl_cl(nthreads, std::array<double, 4>{0.0, 0.0, 0.0, 0.0});
    struct ClTimer {
        bool on;
        std::array<double, 4>& acc;
        Clock::time_point t;
        int seg;
        void mark(int s) {
            if (!on) return;
            const auto n = Clock::now();
            acc[seg] += std::chrono::duration<double, std::milli>(n - t).count();
            t = n;
            seg = s;
        }
        ~ClTimer() {
            if (!on) return;
            acc[seg] += std::chrono::duration<double, std::milli>(Clock::now() - t).count();
        }
    };
    const auto t_cl_par = Clock::now();
    std::vector<BoolStats> tl_stats2(nthreads);
    // **領域ごとのスロット。** 結合は `region_order` の順で行うので、
    // スレッド数に依らず出力はビット単位で同一になります（§4.2）
    std::vector<Poly> region_poly(region_order.size());
    std::vector<char> region_emit(region_order.size(), 0);
    // **診断の旗が立っているときだけ確保します**（`IMPL-phase5.md` §52）。
    // 切っておけば空のままで、費用はゼロです
    std::vector<std::vector<std::int32_t>> region_wf(opt.record_winding ? region_order.size() : 0),
        region_wb(opt.record_winding ? region_order.size() : 0);
#if defined(KRISITE_MUTATION_JOIN_ORDER)
    // 変異 20: **結合時の正準な整列を外す**（`SPEC-phase4.md` §7.5）。
    //
    // スロットに書かず、**完了した順に共有の器へ直接積みます。** 排他は取るので
    // 競合はありませんが、**並びがスレッドのスケジューリングに依存**します。
    // 幾何は同じなので位相も体積も区別しません。**決定性の検査でしか捕まりません。**
    std::mutex emit_mutex;
#endif

    pool.run(region_order.size(), [&](std::size_t ri, unsigned tid) {
        KRISITE_ALLOC_TAG(9);  // 分類の準備（代表の選択、巻き数の器）
        ClTimer clt{opt.measure_classify, tl_cl[tid], Clock::now(), 0};
        const auto* kvp = region_order[ri];
#if defined(KRISITE_MUTATION_SHARE_STATS)
        BoolStats& st = tl_stats2[0];
#else
        BoolStats& st = tl_stats2[tid];
#endif
#if defined(KRISITE_MUTATION_SHARE_CACHE)
        PointCache* const cache = opt.cache_points ? &tl_cache2[0] : nullptr;
#else
        PointCache* const cache = opt.cache_points ? &tl_cache2[tid] : nullptr;
#endif
#if defined(KRISITE_COUNT_PREDICATES)
        const std::uint64_t pc_side0 = geom::counters::side_calls;
        const std::uint64_t pc_i30 = geom::counters::intersect3_calls;
        const std::uint64_t pc_w0[11] = {
            geom::counters::side_w64,           geom::counters::side_w128,
            geom::counters::side_w192,          geom::counters::side_wmore,
            geom::counters::side_disp1,         geom::counters::side_disp2,
            geom::counters::side_disp3,         geom::counters::side_disp4,
            geom::counters::side_mul_now,       geom::counters::side_mul_e2,
            geom::counters::side_disp_limbreads};
        struct PredGuard {
            BoolStats& s;
            std::uint64_t s0, i0;
            const std::uint64_t* w0;
            ~PredGuard() {
                s.side_calls_classify += geom::counters::side_calls - s0;
                s.intersect3_classify += geom::counters::intersect3_calls - i0;
                s.side_w64_classify += geom::counters::side_w64 - w0[0];
                s.side_w128_classify += geom::counters::side_w128 - w0[1];
                s.side_w192_classify += geom::counters::side_w192 - w0[2];
                s.side_wmore_classify += geom::counters::side_wmore - w0[3];
                s.side_wmax = std::max(s.side_wmax, geom::counters::side_wmax);
                s.side_disp1 += geom::counters::side_disp1 - w0[4];
                s.side_disp2 += geom::counters::side_disp2 - w0[5];
                s.side_disp3 += geom::counters::side_disp3 - w0[6];
                s.side_disp4 += geom::counters::side_disp4 - w0[7];
                s.side_mul_now += geom::counters::side_mul_now - w0[8];
                s.side_mul_e2 += geom::counters::side_mul_e2 - w0[9];
                s.side_disp_limbreads += geom::counters::side_disp_limbreads - w0[10];
            }
        } pred_guard{st, pc_side0, pc_i30, pc_w0};
#endif
        const auto& kv = *kvp;
        // 同じ領域に複数の断片が載っていても、出力するのは 1 枚です（§5.4.1）。
        // **巻き数は source のメッシュから決まる**ので、どの断片を代表に取っても同じです。
        const std::size_t pick = *std::min_element(
            kv.second.begin(), kv.second.end(), [&](std::size_t a, std::size_t b) {
                return std::make_tuple(frag_src[a], frag_tag[a], a) <
                       std::make_tuple(frag_src[b], frag_tag[b], b);
            });
        const Fragment& f = frags[pick];
        const geom::PlaneD& refpl = out.table.at(f.support);

        bool need_point = false;
        for (std::size_t i2 = 0; i2 < n_src; ++i2) {
            if (frag_forced_known[pick][i2] == 0) need_point = true;
        }
        geom::HPointD rep{};
        clt.mark(1);
        {
            KRISITE_ALLOC_TAG(10);  // 代表点の構成
            if (need_point) rep = interior_point(out.table, f, cache, &st.interior);
        }
        clt.mark(2);
        KRISITE_ALLOC_TAG(11);  // 分類のレイキャスト

        // **★ G2: 巻き数の器をその場に**（§5.10.12.4。領域ごとに 2 回の確保が消えます）。
        // **`opt.alloc_reuse & 2` が偽なら従来どおり `std::vector`**（正解器）。
        const bool wscratch = (opt.alloc_reuse & 2u) != 0;
        std::vector<std::int32_t> wf_own, wb_own;
        detail::Scratch<std::int32_t> wf_s, wb_s;
        std::int32_t* w_front;
        std::int32_t* w_back;
        if (wscratch) {
            w_front = wf_s.get(n_src);
            w_back = wb_s.get(n_src);
            for (std::size_t i2 = 0; i2 < n_src; ++i2) w_front[i2] = w_back[i2] = 0;
        } else {
            wf_own.assign(n_src, 0);
            wb_own.assign(n_src, 0);
            w_front = wf_own.data();
            w_back = wb_own.data();
        }
        for (std::size_t i2 = 0; i2 < n_src; ++i2) {
            if (frag_forced_known[pick][i2] != 0) {
                // セルに曲面が無い source。隅で決めた巻き数が全体で一定
                w_front[i2] = frag_forced[pick][i2];
                w_back[i2] = frag_forced[pick][i2];
                continue;
            }
            // **巻き数のメモ化は撤去しました**（`SPEC-phase5.md` の CP1.5）。
            //
            // **キーは「代表点が source の全平面のどちら側か」の符号ベクトル**でした。
            // これは点をシーン全体で同定するのに等しいので、**異なる領域はほぼ必ず
            // 異なるキーになります。** 実測で命中率 0%（エントリ 112,084 / 領域 112,084）。
            //
            // それでいて費用は領域あたり $O(\text{シーン})$ です。
            //
            //   空間  8,500 バイトのキー × 70 万件 = 6.1 GB
            //   時間  領域ごとに全平面へ side() = 1.2 × 10^10 回
            //
            // **節約ゼロでシーン規模の費用を両方払う構造**でした。
            // 撤去でピークが 8,242 → 1,438 MB。**出力はバイト一致、時間は不変。**
            Wnd v{};
            winding_split(out.sources[i2], rep, refpl, &v.w_other, &v.c_front, &v.c_back,
                          ray_support(i2, &st.ray_tri_tests, &st.ray_tri_hits, &st.ray_tri_kept,
                                      &st.ray_tri_aabb, &st.ray_tri_fwd, &st.ray_tri_fwd_only,
                                      &st.ray_cheap_tests, st.ray_cand_level));
            ++st.raycasts;
            ++st.regions;
            w_front[i2] = v.w_other + v.c_front;
            w_back[i2] = v.w_other + v.c_back;
        }

        // **巻き数の分布を数えます**（`SPEC-phase5.md` §2.9 の第四段階）。
        // **捨てる領域も含めて数えます。** 訂正が効いたかの証拠なので、
        // 出力に残ったものだけでは足りません。
        clt.mark(3);
        {
            bool neg = false, ge2 = false;
            for (std::size_t i2 = 0; i2 < n_src; ++i2) {
                if (w_front[i2] < 0 || w_back[i2] < 0) neg = true;
                if (w_front[i2] >= 2 || w_back[i2] >= 2) ge2 = true;
            }
            if (neg) ++st.regions_negative_w;
            if (ge2) ++st.regions_w_ge2;
        }

        const bool in_front = out.indicator.eval(w_front, n_src);
        const bool in_back = out.indicator.eval(w_back, n_src);
#if defined(KRISITE_DEBUG_SOUP)
        {
            std::fprintf(stderr, "region src=%u tag=%u n=%zu wF=[", frag_src[pick], frag_tag[pick],
                         kv.second.size());
            for (std::size_t i2 = 0; i2 < n_src; ++i2) std::fprintf(stderr, "%d ", w_front[i2]);
            std::fprintf(stderr, "] wB=[");
            for (std::size_t i2 = 0; i2 < n_src; ++i2) std::fprintf(stderr, "%d ", w_back[i2]);
            std::fprintf(stderr, "] → %d/%d %s\n", (int)in_front, (int)in_back,
                         in_front == in_back ? "捨てる" : "出力");
        }
#endif
        if (in_front == in_back) return;  // (in,in) / (out,out) は捨てる（§5.2）

        KRISITE_ALLOC_TAG(12);  // 出力の多角形（frag の複製、反転）
        Poly q;
        q.frag = f;
        // **断片の巻き順は「元の三角形の法線」基準**で、`f.flipped` がそれが支持平面の
        // 法線と逆かを記録しています（`from_mesh` が設定し、切断は保存します）。
        // 出力の巻き順は**外向き法線**基準にしたいので、
        //
        //     反転が要るのは (目標 = in_front) と (現在 = f.flipped) が食い違うとき
        //
        // です。**`in_front` だけで判定すると `f.flipped` が真の面で向きが狂います。**
        // (C, χ) は向きの反転で変わらないので、**体積でしか出ません**（§10.1）。
#if defined(KRISITE_MUTATION_ORIENT_IGNORE_FLIPPED)
        // 変異 15: **`f.flipped` を見ずに `in_front` だけで反転する**（実際の誤り）。
        // 位相は (C, χ) が向きの反転で変わらないので素通りします。**体積でしか出ません。**
        const bool need_reverse = in_front;
#else
        const bool need_reverse = (in_front != f.flipped);
#endif
        q.frag.flipped = in_front;  // 外向き法線が支持平面の法線と逆か
        q.src = frag_src[pick];
        q.tag = frag_tag[pick];
        // **★ 切断の履歴は、この演算の中でしか意味を持ちません**
        // （`DESIGN-phase5-hotspots.md` §14.8）。
        //
        // **連鎖では、次の段の切断が前の段の履歴の後ろに積まれます。**
        // **前の段の履歴は次の段のセル分割とも切断集合とも無関係なので、
        // 同じ領域が違う鍵になります**（実測: `(A∪B)\D` で $\chi$ が 2 → 12）。
        //
        // **出力を作るときに捨てます。** 次の段は空から積み直します。
#if defined(KRISITE_FRAGMENT_CUTBITS)
        q.frag.cutbits.clear();
        q.frag.ncuts = 0;
#endif
        // **★ 外接箱は「元の多角形の箱 ∩ セル箱」です**（`SPEC-phase5.md` §5.10.6）。
        //
        // **以前はセル箱をそのまま入れていました。** それは保守的ですが緩すぎて、
        // **連鎖の 2 段目で割り当てが膨らみ、適応分割の判定まで歪みます**
        // （`DESIGN-phase5-hotspots.md` §15.4。固定深度でも非空の葉が 400 → 429）。
        //
        // **正しさ**: 断片は「元の多角形をセルでクリップしたもの」なので
        // $\text{断片} \subseteq \text{元の多角形} \cap \text{セル}$、
        // したがって断片の真の箱はこの交差に含まれます。**保守性は保たれます。**
        //
        // **費用**: 整数の比較 6 回。新しい述語も `geom` への追加も要りません。
        const octree::CellBox cb2 = octree::box_of(frag_cell[pick]);
        const octree::Aabb& ob = frag_box[pick];
        bool narrowed = false;
        for (int k = 0; k < 3; ++k) {
            // **旗を落とすと完全に従来どおり**（セル箱）になります（`opt.tight_out_aabb`）。
            q.aabb.lo[k] = opt.tight_out_aabb ? std::max(ob.lo[k], cb2.lo[k]) : cb2.lo[k];
            q.aabb.hi[k] = opt.tight_out_aabb ? std::min(ob.hi[k], cb2.hi[k]) : cb2.hi[k];
            if (q.aabb.lo[k] > cb2.lo[k] || q.aabb.hi[k] < cb2.hi[k]) narrowed = true;
        }
        // **番人**（§5.10.6）。**1 個も狭まらないなら、この機構は空回りしています。**
        if (narrowed) ++st.out_aabb_narrowed;
        // **★ 葉の深度は別に持ちます**（`polysoup.hpp` の `Poly::cell_depth`）。
        // **箱を狭めると、箱の辺の長さから深度を逆算できません**（A-3 が退避します）。
        q.cell_depth = static_cast<std::uint8_t>(frag_cell[pick].depth);
        // **立体は in の側にあります。** 外向き法線は立体から外を向くので、
        // +N 側が in なら外向き法線は -N です（§5.2）。
        if (need_reverse) {
            std::vector<std::uint32_t> dummy(vertex_count(q.frag), 0);
            std::vector<PlaneId> e = q.frag.edge;
            detail::reverse_polygon(dummy, e);
            q.frag.edge = std::move(e);
        }
#if defined(KRISITE_MUTATION_JOIN_ORDER)
        {
            const std::lock_guard<std::mutex> g(emit_mutex);
            out.polys.push_back(std::move(q));
        }
        (void)ri;
#else
        region_poly[ri] = std::move(q);
        region_emit[ri] = 1;
        // **診断の旗が立っているときだけ、領域の巻き数を控えます**（§52）
        if (opt.record_winding) {
            region_wf[ri].assign(w_front, w_front + n_src);
            region_wb[ri].assign(w_back, w_back + n_src);
        }
#endif
    });
    st.ms_cl_par_wall = std::chrono::duration<double, std::milli>(Clock::now() - t_cl_par).count();
    for (unsigned k = 0; k < nthreads; ++k) {
        st.ms_cl_prep += tl_cl[k][0];
        st.ms_cl_rep += tl_cl[k][1];
        st.ms_cl_ray += tl_cl[k][2];
        st.ms_cl_out += tl_cl[k][3];
    }

    // **領域の順に結合します**（§4.2）。**ここが出力の多角形の並びを決めます。**
#if !defined(KRISITE_MUTATION_JOIN_ORDER)
    for (std::size_t ri = 0; ri < region_order.size(); ++ri) {
        if (region_emit[ri] != 0) {
            if (opt.record_winding) {
                out.poly_w_front.push_back(std::move(region_wf[ri]));
                out.poly_w_back.push_back(std::move(region_wb[ri]));
            }
            out.polys.push_back(std::move(region_poly[ri]));
        }
    }
#endif
    for (unsigned k = 0; k < nthreads; ++k) {
        tl_stats2[k].cache_hits = tl_cache2[k].hits();
        tl_stats2[k].cache_misses = tl_cache2[k].misses();
        tl_stats2[k].cache_entries = tl_cache2[k].entries();
        tl_stats2[k].cache_bytes = tl_cache2[k].bytes();
        detail::merge_stats(st, tl_stats2[k]);
    }
    st.ms_classify = lap(t_stage);
    st.fragments = out.polys.size();
    if (stats != nullptr) *stats = st;
    return out;
}

}  // namespace krisite::csg

#endif  // KRISITE_CSG_SOUP_BOOLEAN_HPP
