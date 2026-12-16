// Krisite — 出口（`SPEC-phase3.md` §6）
//
//     to_mesh : PolySoup → TriMesh
//
// **Phase 1 / 2 で作った機構がここに移動します。新規実装ではありません。**
//
//   1. 頂点の併合（平面3つ組 + 値ベースの第2段）   SPEC-phase1 §5.3
//   2. T 頂点の解決（案 D）                        SPEC-phase2 §2.4
//   3. 接触の分裂（辺・頂点）                      SPEC-phase2 §5
//   4. 三角形化                                    SPEC-phase1 §2.4.4
//
// **共平面の再併合（§6.4）と snap rounding（§6.5）は CP2 の範囲外です。**
//
// ---
//
// **縫合はここで独立に実装しています。** `boolean.hpp` の二項実装（§10.1 の正解器）が
// 同じ規則を持っていますが、**同じコードを共有すると正解器になりません**
// （`CLAUDE.md`「正解器は被検体と別経路で書く」）。規則は仕様（§5.3）が正です。
#ifndef KRISITE_CSG_TO_MESH_HPP
#define KRISITE_CSG_TO_MESH_HPP

#if defined(KRISITE_MUTATION_REPAIR_DANGLING_REF)
#include <cstdio>  // 負の対照でだけ使います（既定のビルドには入りません）
#endif

#include <algorithm>
#include <array>
#include <chrono>
#include <map>
#include <vector>

#include "krisite/csg/polysoup.hpp"
#include "krisite/csg/tjunction.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/gpu/gpu_backend.hpp"
#include "krisite/mesh/split.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::csg {

/// 出力メッシュ（構成点 + 三角形）。`boolean.hpp` の `BoolMesh` と同じ形です。
/// **細分した辺 1 本の由来**（`DESIGN-phase5-vertex-level.md` §9.3）。
struct EdgeSplitSource {
    std::uint32_t v = 0, w = 0;            ///< 細分した辺の両端（細分の【前】の番号）
    PlaneId p1 = kNoPlane, p2 = kNoPlane;  ///< 辺の載る直線を張る 2 枚
    PlaneId p3 = kNoPlane, p4 = kNoPlane;  ///< v だけ / w だけを通る 1 枚ずつ
    std::int8_t sign = 0;                  ///< $Q = P_3 + \mathrm{sign}\cdot P_4$
};
/// `vertex_split_src` の「細分点ではない」印。
inline constexpr std::uint32_t kNoEdgeSplit = static_cast<std::uint32_t>(-1);

struct SoupMesh {
    std::vector<geom::HPointD> vertices;
    std::vector<mesh::Tri> triangles;
    /// **三角形ごとの由来 source**（`SPEC-phase3.md` §4.3 の由来タグ）。
    ///
    /// `triangles` と同じ長さ。**接触の分裂は三角形の順序と個数を変えない**ので
    /// （`split_contacts` は `out = tris` から始めて置き換えるだけ）、
    /// 分裂の後もそのまま対応します。
    ///
    /// **次数 4 の辺で「4 枚がどの source から来たか」を数えるのに要ります** —
    /// 自己接触（A/A・B/B）か 2 立体の接触（A–B）かは、これでしか分かりません。
    std::vector<int> tri_src;
    /// **三角形ごとの由来タグ**（`SPEC-phase3.md` §4.3。**元の多角形 ID**）。
    ///
    /// `tri_src` は「どちらの入力メッシュか」しか区別しません。
    /// **「元の何番目の三角形か」は、ここでしか分かりません。**
    ///
    /// **異常な辺に接する面が、同じ入力三角形から 3 枚以上出ていないか**を
    /// 調べるのに要ります（`IMPL-phase5.md` §50）。
    std::vector<std::uint32_t> tri_tag;
    /// **三角形ごとの、スープの多角形の添字**（`triangles` と同じ長さ）。
    ///
    /// **これがあると、出力の三角形から支持平面・向き・領域まで辿れます。**
    /// 由来タグ（元の多角形 ID）とは別で、**こちらは演算後の多角形**を指します。
    ///
    /// **異常な辺に接する面が、どの領域から出たか**を調べるのに要ります
    /// （`IMPL-phase5.md` §52）。
    std::vector<std::uint32_t> tri_poly;
    /// **頂点ごとの平面 3 つ組**（`vertices` と同じ長さ）。
    ///
    /// 頂点は「支持平面 1 枚 + 隣り合う辺平面 2 枚」の交点として作られます。
    /// **その 3 つ組が、頂点の同一性の第 1 段の鍵**です。
    ///
    /// **値で併合された頂点では、代表の 3 つ組だけが残ります。**
    /// 何個の 3 つ組がその頂点に落ちたかは `vertex_merged` が持ちます。
    std::vector<std::array<PlaneId, 3>> vertex_key;
    /// **その頂点に落ちた平面 3 つ組の数**（1 なら併合されていない）。
    ///
    /// **2 以上なら「4 枚以上の平面が 1 点で交わった」**ということです。
    /// **別位置の 2 本の辺が 1 本に束ねられていないか**を調べるのに要ります。
    std::vector<std::uint32_t> vertex_merged;
    /// **細分した辺の由来**（`DESIGN-phase5-vertex-level.md` §9.3）。
    ///
    /// **$Q = P_3 \pm P_4$ そのものは持ちません** — 4 枚と符号から復元できます。
    /// `PlaneTable` は `PlaneD` の表なので、`PlaneSum` は入れられません。
    std::vector<EdgeSplitSource> edge_split;
    /// **頂点 → `edge_split` の添字**（細分点でなければ `kNoEdgeSplit`）。
    ///
    /// **細分点の `vertex_key` は 2 枚しか持ちません**（3 枚目が表に無い型のため）。
    /// **位置を復元するには、こちらを辿って 4 枚と符号を得てください。**
    std::vector<std::uint32_t> vertex_split_src;
    bool empty() const noexcept { return triangles.empty(); }
};

/// §11 の記録。
struct ToMeshStats {
    /// **段ごとの時間**（`SPEC-phase4.md` §3.2 / §9）。ミリ秒。
    ///
    /// **バリアの数が並列効率の上限を決めます。** 各段の実行時間が偏ると、
    /// バリアで待つ時間が増えます。**まず内訳を測ってから並列化すること。**
    /// **`to_mesh` の入り口から出口まで**（下の 5 段の和と比べるため）。
    ///
    /// > **内部で整合するはずの量を並べて出すと、自分で自分を検査します**
    /// > （`CLAUDE.md`）。**5 段の和と一致しなければ、計時されていない段があります。**
    double ms_total = 0;
    double ms_construct = 0;  ///< 構成点を作る（平面3つ組でメモ化）
    double ms_merge = 0;      ///< 値で併合する（整列 + 区分）
    double ms_index = 0;      ///< 平面ごとの頂点索引（T 解決の下ごしらえ）
    double ms_tri = 0;        ///< T 頂点の解決 + 三角形化
    double ms_split = 0;      ///< 接触の分裂

    std::size_t constructed_points = 0;  ///< 第1段（平面3つ組）で作った点
    std::size_t merged_points = 0;       ///< 第2段（値）の併合後
    std::size_t merged_by_value = 0;
    /// §4.4 の正準化で、**最初に来た点以外が代表になった回数**。
    ///
    /// **0 なら機構が空回りしています**（`CLAUDE.md`「足した機構が実際に発火した
    /// ことを、テスト自身に確かめさせること」）。
    std::size_t canonical_swaps = 0;  ///< 第2段が併合した数
    /// **A-3（セルで区切った索引）の (葉, 支持平面) の組の数**（`ToMeshOptions::cell_index`）。
    ///
    /// **0 なら退避しています**（箱がセルの箱でなかった、または旗が偽）。
    /// **スープ経路（`boolean` の出力）で 0 なら、機構が空回りしています。**
    std::size_t cell_index_groups = 0;
    /// **A-3 の位置決め（頂点をセルに割り振る二分探索）が走った回数**。
    /// **Morton なら不要になります**（`DESIGN-phase5-hotspots.md` §9.3 の恩恵 3）。
    std::size_t cell_index_locate_tests = 0;
    /// **A-3 の (葉, 平面) ごとの照合が走った回数**（索引の本体）。
    std::size_t cell_index_group_tests = 0;
    TJunctionStats t{};
    mesh::SplitStats split{};
};

struct ToMeshOptions {
    /// **radial sort で次数 4 の辺を分ける**（`SPEC-phase2.md` §5.1.2.1）。
    ///
    /// **偽にすると完全に外れ、連結成分だけの従来の挙動に戻ります**（比較の基準側）。
    bool radial_sort = true;
    /// **スレッド数**（`SPEC-phase4.md` §3）。0 か 1 なら逐次。
    ///
    /// 出口は**段ごと + バリア**で並列化します。中核（再帰タスク木）とは
    /// **構造が違います** — work-stealing のプールはそのままでは当たりません。
#if defined(KRISITE_DEFAULT_THREADS)
    unsigned threads = KRISITE_DEFAULT_THREADS;
#else
    unsigned threads = 1;
#endif
    /// 持ち回すプール。`nullptr` なら呼び出しごとに作ります。
    par::ThreadPool* pool = nullptr;
    bool split_contacts = true;  ///< §6.3。既定 ON、フラグで無効化可
    /// **扇の計算を逆順で回す**（`SPEC-phase4.md` §7.5）。`mesh::SplitOptions` へ渡します。
    ///
    /// **出力はバイト単位で変わってはいけません。** 変わるなら、ID の割り当てが
    /// 扇の計算順に依存しています（＝変異 23 と同じ欠陥）。
    /// **スケジューラに依存しない番人**で、1 スレッドでも効きます。
    bool reverse_fan = false;
    bool resolve_t = true;  ///< §6.2 の T 頂点解決
    /// **三角形化の一般解**（`SPEC-phase2.md` §2.4.4 (2)）。**退化三角形を 1 枚も作りません。**
    ///
    /// **偽にすると完全に外れ、従来の扇分割（退化を残す）に戻ります**（比較の基準側）。
    bool general_triangulation = true;
    /// **分裂後の多様体性を検査する**（`SplitOptions::verify_manifold`）。
    ///
    /// **`unresolved` の事後の加算に要ります**（`SPEC-phase5.md` §3.-1 の失敗判定）。
    /// **既定は真です。** 中身は同値な増分計算なので、費用は小さい。
    bool verify_split_manifold = true;
    /// **§5.5 の予測との突き合わせ**（`SplitOptions::verify_delta`）。**純粋な診断**。
    ///
    /// > **既定は偽です**（`HANDOVER.md` §5.1）。**`SPEC-phase5.md` §3.2 は
    /// > CP1〜CP3 で ON を要求している**ので、**実データの駆動プログラムは
    /// > 明示的に真にしてください。**
    bool verify_split_delta = false;
    /// **検証に従来の経路（`check_topology` を 2 回）を使う**（`SplitOptions::verify_naive`）。
    ///
    /// **正解器です。** 既定の増分計算と答えが一致することを検査するために残しています。
    bool verify_split_naive = false;
    /// **解けずに残った辺の構造を記録する**（`SplitOptions::diag_unresolved`）。
    ///
    /// **純粋な診断で、既定は偽です。** 本番の経路には乗せません。
    bool diag_unresolved = false;
    /// **解けずに残った次数 4 の辺を、細分して直す**（`DESIGN-phase5-vertex-level.md` §9）。
    ///
    /// **既定は真です。** **偽にすると完全に外れ、従来の失敗が再現します**
    /// （`CLAUDE.md`「機構を追加したら、それを外す経路も用意してください」）。
    ///
    /// **失敗したときだけ走ります。** 分裂の後に非多様体な辺が残らなければ、
    /// **1 バイトも費用が増えません。**
    bool repair_unresolved = true;
    /// **T 字接合の索引をセルで区切る**（`DESIGN-phase5-hotspots.md` §6.3 の A-3）。
    ///
    /// 平面ごとに全頂点を走査する代わりに、**多角形が属する葉の【閉じた箱】に
    /// 入る頂点だけ**を候補にします。**厳密な絞り込みで、落ちる T 頂点はありません。**
    ///
    /// **偽にすると完全に外れます**（`CLAUDE.md`「機構を追加したら、それを外す経路も
    /// 用意してください」）。**正しさの検査は真偽の両方で同じ出力を要求します。**
    ///
    /// **効くのはスープ経路だけです。二項メッシュ経路は意図的に素朴なまま**で、
    /// この旗を見ません（正解器は被検体と別経路で書く）。
    bool cell_index = true;
    /// **T 解決の照合で、候補集合を【辺ごとに】走査する**（`SPEC-phase5.md` §5.11）。
    ///
    /// **既定は偽で、多角形あたり 1 回だけ走査します。** 候補集合は
    /// (葉, 支持平面) 群で共有されるので**多角形の中で同じ**だからです。
    ///
    /// **判定は 1 つも変わりません。走査の順序だけが違います。**
    /// **真にすると従来の形に戻ります**（**比較の基準側**）。
    /// **両方で出力がバイト一致することを検査してください。**
    bool scan_per_edge = false;
    /// **候補を X 軸で整列し、多角形の区間を二分探索で絞る**
    /// （`DESIGN-phase5-hotspots.md` §13 の案 (b2)）。
    ///
    /// **厳密な絞り込みです。** 辺は多角形の境界上にあるので、
    /// **多角形の X 区間の外にある候補は、どの辺の相対内部にも載りません。**
    ///
    /// **偽にすると完全に外れます**（整列もしません。**比較の基準側**）。
    /// **出力はバイト単位で変わってはいけません。**
    bool sort_candidates = true;
    /// **案 (b)（多角形の箱で候補を落とす）の効果を数える**（`SPEC-phase5.md` §5.11）。
    ///
    /// **数えるだけで、実際には落としません。** 出力は 1 ビットも変わりません。
    /// **既定は偽です** — 箱を作るのに `cmp_h` を多角形あたり $3(n-1)$ 回払うので、
    /// **計測の費用が小さくありません**（`CLAUDE.md`「計測の費用を本番に持ち込まない」）。
    bool count_box_reject = false;
    /// **段の内訳を計時する**（`TJunctionStats::ms_insert_t` / `ms_fan_tri`）。
    ///
    /// **既定は偽です。** 多角形ごとに時計を 2 回読むので、
    /// **計測の費用を本番の経路に持ち込みません**（`CLAUDE.md`「計測の機構にも
    /// 外す経路を用意してください」）。**測るときだけ真にしてください。**
    ///
    /// > **採れるのは CPU 時間です。** 壁時計に直すには並列効率で割ること。
    bool time_stages = false;
    /// CUDA GPU バックエンドが有効なとき、構成点・射影ハッシュ計算を GPU で実行する。
    bool use_gpu = false;
};

/// スープを三角メッシュにする（`SPEC-phase3.md` §6）。
namespace detail {

/// **解けずに残った次数 4 の辺を細分して直す**（`DESIGN-phase5-vertex-level.md` §9）。
///
/// **辺 1 本につき、頂点 2 個・三角形 4 枚が増えます。**
/// $v$ も $w$ も複製しません — **扇は 1 個のままが正しい**（§3.4.4）。
///
/// **点どうしの中点は作りません。** 平面の和 $Q = P_3 \pm P_4$ の交点です（§7）。
inline void repair_unresolved_edges(const PolySoup& s, SoupMesh& out, ToMeshStats& st) {
    const std::size_t merged = st.merged_points;
    /// **修復で足した中点**（`DESIGN-phase5-vertex-level.md` §12.4）。
    ///
    /// **前半 `[0, merged_points)` は整列済み**なので二分探索できますが、
    /// **ここで足す点はどちらの整列にも入りません。**
    /// **「追加しても整列が保たれる」とは扱わず、別に持って線形に照合します。**
    std::vector<geom::HPointD> added_mid;
    /// **既存の頂点と幾何として一致しないか**を二分探索で確かめる。
    ///
    /// **`out.vertices` の先頭 `merged_points` 個は `lex_less` で整列済み**です
    /// （値による併合が整列順に代表を積むため）。
    /// **その後ろは分裂の複製なので、位置は必ず先頭の中に居ます。**
    const auto collides = [&](const geom::HPointD& m) {
        ++st.split.repair_collide_probes;
        std::size_t lo = 0, hi = merged;
        while (lo < hi) {
            const std::size_t mid = lo + (hi - lo) / 2;
            if (geom::lex_less(out.vertices[mid], m)) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        if (lo < merged && geom::h_equal(out.vertices[lo], m)) return true;
        // **修復で足した中点との照合**（線形。$O(k)$）。
        // **同じ辺の 2 つの複製は、追加の【前】に照合するので当たりません。**
        for (const geom::HPointD& q : added_mid) {
            ++st.split.repair_collide_probes;
            if (geom::h_equal(q, m)) return true;
        }
        return false;
    };

    // **長さを `vertices` にそろえます**（`SoupMesh` の不変条件）
    out.vertex_split_src.assign(out.vertices.size(), kNoEdgeSplit);
#if defined(KRISITE_MUTATION_REPAIR_TIGHT_CAPACITY)
    // **試験用**: 容量を長さに詰め、**最初の `push_back` で再確保を必ず起こす**。
    //
    // **`shrink_to_fit` は拘束力がありません**（`CLAUDE.md`「判定の結果を決め打ちで
    // 出力しない」）。**縮んだことを確かめ、駄目なら複製と swap で詰め直します。**
    // **それでも詰まらなければ計数を 0 のままにし、試験側が失敗させます。**
    out.vertices.shrink_to_fit();
    if (out.vertices.capacity() != out.vertices.size()) {
        std::vector<geom::HPointD>(out.vertices).swap(out.vertices);
    }
#endif
    for (const auto& ue : st.split.unresolved_detail) {
        // **組が 2 つ作れていない辺は細分しても直りません**（4 枚が 1 つの中点に寄る）。
        // `unsplit_edges` に数えられた辺がこれに当たります
        if (ue.pair_groups != 2) {
            ++st.split.repair_no_pair;
            continue;
        }
        const std::uint32_t a = ue.out_a, b = ue.out_b;
        if (a >= out.vertices.size() || b >= out.vertices.size()) continue;
        // ---- 候補の平面を集める ----
        //
        // **頂点の 3 つ組だけでは足りません**（値による併合で代表しか残らないため。
        // 実測で 34 / 67）。**4 枚の三角形の支持平面を足すと 67 / 67** になります。
        // **辺は 4 枚すべてに含まれるので、その支持平面にも必ず載ります。**
        std::vector<PlaneId> ids;
        const auto push_id = [&ids](PlaneId p) {
            if (p == kNoPlane) return;
            for (PlaneId q : ids) {
                if (q == p) return;
            }
            ids.push_back(p);
        };
        if (a < out.vertex_key.size() && b < out.vertex_key.size()) {
            for (int k = 0; k < 3; ++k) {
                push_id(out.vertex_key[a][static_cast<std::size_t>(k)]);
                push_id(out.vertex_key[b][static_cast<std::size_t>(k)]);
            }
        }
        std::vector<std::size_t> tris4;
        for (std::size_t t = 0; t < out.triangles.size(); ++t) {
            const mesh::Tri& tr = out.triangles[t];
            bool ha = false, hb = false;
            for (int k = 0; k < 3; ++k) {
                if (tr[static_cast<std::size_t>(k)] == a) ha = true;
                if (tr[static_cast<std::size_t>(k)] == b) hb = true;
            }
            if (!ha || !hb) continue;
            tris4.push_back(t);
            if (t < out.tri_poly.size()) push_id(s.polys[out.tri_poly[t]].frag.support);
        }
        if (tris4.size() != 4) {
            ++st.split.repair_no_planes;
            continue;
        }
        // ---- 線を張る 2 枚と、片側だけを通る 1 枚ずつ ----
        const geom::HPointD& V = out.vertices[a];
        const geom::HPointD& W = out.vertices[b];
        std::vector<PlaneId> both, only_a, only_b;
        for (PlaneId pid : ids) {
            const geom::PlaneD& pl = s.table.at(pid);
            const bool oa = geom::side(pl, V) == 0;
            const bool ob = geom::side(pl, W) == 0;
            if (oa && ob) {
                both.push_back(pid);
            } else if (oa) {
                only_a.push_back(pid);
            } else if (ob) {
                only_b.push_back(pid);
            }
        }
        // **平行でない組を総当たりで探します。** 先頭 2 枚が平行なこともあります
        PlaneId i1 = kNoPlane, i2 = kNoPlane;
        for (std::size_t i = 0; i < both.size() && i2 == kNoPlane; ++i) {
            for (std::size_t j = i + 1; j < both.size() && i2 == kNoPlane; ++j) {
                const auto d = geom::radial_dir(s.table.at(both[i]), s.table.at(both[j]));
                if (!arith::is_zero(d.x) || !arith::is_zero(d.y) || !arith::is_zero(d.z)) {
                    i1 = both[i];
                    i2 = both[j];
                }
            }
        }
        const geom::PlaneD* p1 = (i1 != kNoPlane) ? &s.table.at(i1) : nullptr;
        const geom::PlaneD* p2 = (i2 != kNoPlane) ? &s.table.at(i2) : nullptr;
        const PlaneId i3 = only_a.empty() ? kNoPlane : only_a.front();
        const PlaneId i4 = only_b.empty() ? kNoPlane : only_b.front();
        const geom::PlaneD* p3 = (i3 != kNoPlane) ? &s.table.at(i3) : nullptr;
        const geom::PlaneD* p4 = (i4 != kNoPlane) ? &s.table.at(i4) : nullptr;
        if (p1 == nullptr || p2 == nullptr || p3 == nullptr || p4 == nullptr) {
            ++st.split.repair_no_planes;
            continue;
        }
        // **符号も一緒に受け取ります**（`DESIGN-phase5-vertex-level.md` §12.3.1）。
        // **頂点を足すと `V` / `W` は無効になり得るので、ここで必要な値を確定させます。**
        const geom::EdgePoint res = geom::edge_interior_point_ex(*p1, *p2, *p3, *p4, V, W);
        const geom::HPointD m = res.p;
        const auto sign_now = static_cast<std::int8_t>(res.sign);
        // ---- 同一視の検査（§9.4）----
        //
        // **見つかったら併合してはいけません。** 併合すると辺が分かれず修復になりません。
        // **記録して諦めます**（`CLAUDE.md`「後段で埋める機構は上流の誤りを覆い隠す」）
        if (collides(m)) {
            ++st.split.repair_collisions;
            continue;
        }
        // ---- 細分する ----
        //
        // **★ ここから下で `out.vertices` が再確保され得ます。**
        // **`V` / `W` は【この行より下で読みません】**（`SPEC-phase5.md` §5.10.14.74 の 1）。
        const auto m1 = static_cast<std::uint32_t>(out.vertices.size());
        const auto m2 = static_cast<std::uint32_t>(out.vertices.size() + 1);
        const geom::HPointD* const data_before = out.vertices.data();
        const std::size_t cap_before = out.vertices.capacity();
        for (int rep = 0; rep < 2; ++rep) {
            out.vertices.push_back(m);
            // **3 つ組は 2 枚しか持てません**（$Q$ は `PlaneTable` に無い型）。
            // **由来は `edge_split` が持ちます**
            out.vertex_key.push_back(std::array<PlaneId, 3>{i1, i2, kNoPlane});
            out.vertex_merged.push_back(1);
            out.vertex_split_src.push_back(static_cast<std::uint32_t>(out.edge_split.size()));
        }
        if (out.vertices.data() != data_before) ++st.split.repair_vertices_realloc;
        added_mid.push_back(m);
        EdgeSplitSource src{};
        src.v = a;
        src.w = b;
        src.p1 = i1;
        src.p2 = i2;
        src.p3 = i3;
        src.p4 = i4;
#if defined(KRISITE_MUTATION_REPAIR_DANGLING_REF)
        // **負の対照**（`DESIGN-phase5-vertex-level.md` §12.5）。**既定では存在しません。**
        //
        // **旧経路を復元します** — 追加の【後】に `V` / `W` を読みます。
        // **問題の読み出しより【前】に、発火の証拠を出して流します**
        // （異常終了の後の集計に頼らないため。`SPEC-phase5.md` §5.10.14.74 の 1）。
        std::fprintf(
            stderr, "NEGCTL realloc=%d cap_before=%zu cap_after=%zu added=2 site=to_mesh.hpp\n",
            (out.vertices.data() != data_before) ? 1 : 0, cap_before, out.vertices.capacity());
        std::fflush(stderr);
        src.sign = static_cast<std::int8_t>(-geom::side(*p4, V) * geom::side(*p3, W));
#else
        (void)cap_before;
        src.sign = sign_now;
#endif
        out.edge_split.push_back(src);

        for (std::size_t t : tris4) {
            // **組で m1 / m2 を決めます**（`radial_pair` が作った組）
            const bool first =
                (ue.pair_groups >= 2) && (t == ue.pair_tris[0] || t == ue.pair_tris[1]);
            const std::uint32_t mm = first ? m1 : m2;
            // **参照では持ちません**（下で `out.triangles` に追加するため）。
            // **値で取り出し、添字で書き戻します**（同じ罠を残さないため）
            const mesh::Tri tri = out.triangles[t];
            int i = -1;
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t x = tri[static_cast<std::size_t>(k)];
                const std::uint32_t y = tri[static_cast<std::size_t>((k + 1) % 3)];
                if ((x == a && y == b) || (x == b && y == a)) i = k;
            }
            if (i < 0) continue;
            const std::uint32_t x = tri[static_cast<std::size_t>(i)];
            const std::uint32_t y = tri[static_cast<std::size_t>((i + 1) % 3)];
            const std::uint32_t z = tri[static_cast<std::size_t>((i + 2) % 3)];
            // **向きを保ちます**: (x,y,z) → (x,m,z) と (m,y,z)
            out.triangles[t] = mesh::Tri{x, mm, z};
            out.triangles.push_back(mesh::Tri{mm, y, z});
            // **添えた配列も親から複製します**（洗い出しの結果、枚数に依る検査は 0 件）
            if (t < out.tri_src.size()) out.tri_src.push_back(out.tri_src[t]);
            if (t < out.tri_tag.size()) out.tri_tag.push_back(out.tri_tag[t]);
            if (t < out.tri_poly.size()) out.tri_poly.push_back(out.tri_poly[t]);
        }
        ++st.split.repair_edges;
    }
}

}  // namespace detail

inline SoupMesh to_mesh(const PolySoup& s, const ToMeshOptions& opt = {},
                        ToMeshStats* stats = nullptr) {
    ToMeshStats st;
    using Clock = std::chrono::steady_clock;
    const auto t_enter = Clock::now();
    auto t_stage = t_enter;
    const auto lap = [](Clock::time_point& t0) {
        const auto t1 = Clock::now();
        const double ms =
            std::chrono::duration_cast<std::chrono::duration<double, std::milli>>(t1 - t0).count();
        t0 = t1;
        return ms;
    };
    // **プールは持ち回します**（生成コストは 8 スレッドで 0.2 ms）
    const unsigned nthreads =
        (opt.pool != nullptr) ? opt.pool->size() : ((opt.threads <= 1) ? 1u : opt.threads);
    par::ThreadPool local_pool(opt.pool != nullptr ? 1u : nthreads);
    par::ThreadPool& pool = (opt.pool != nullptr) ? *opt.pool : local_pool;
    SoupMesh out;
    if (s.polys.empty()) {
        st.ms_total = std::chrono::duration_cast<std::chrono::duration<double, std::milli>>(
                          Clock::now() - t_enter)
                          .count();
        if (stats != nullptr) *stats = st;
        return out;
    }

    // ---- 1. 縫合（§5.3）------------------------------------------------------
    //
    // 第1段: 平面3つ組をキーに引く。第2段: 値が厳密に等しい点を併合する。
    // **4 平面以上が 1 点で交わると 3つ組が違っても同じ点になる**ので、第2段が要ります。
    struct TripleSlot {
        std::array<PlaneId, 3> key{kNoPlane, kNoPlane, kNoPlane};
        std::uint32_t id = 0xFFFFFFFFu;
    };
    auto hash_triple = [](const std::array<PlaneId, 3>& k) noexcept -> std::size_t {
        std::uint64_t x = static_cast<std::uint64_t>(k[0]) * 0x9e3779b97f4a7c15ULL;
        x ^= static_cast<std::uint64_t>(k[1]) * 0xbf58476d1ce4e5b9ULL;
        x ^= static_cast<std::uint64_t>(k[2]) * 0x94d049bb133111ebULL;
        x ^= x >> 30;
        x *= 0xbf58476d1ce4e5b9ULL;
        return static_cast<std::size_t>(x ^ (x >> 27));
    };
    std::size_t init_cap = 64;
    const std::size_t est = s.polys.size() * 4;
    while (init_cap < est) init_cap <<= 1;
    std::vector<TripleSlot> key_table(init_cap);
    std::vector<std::array<PlaneId, 3>> point_key;
    point_key.reserve(s.polys.size() * 2);
    std::vector<std::uint32_t> raw_off(s.polys.size() + 1, 0);
    std::vector<std::uint32_t> raw_items;
    raw_items.reserve(s.polys.size() * 4);

    auto intern_key = [&](const std::array<PlaneId, 3>& k) -> std::uint32_t {
        if ((point_key.size() + 1) * 10 >= key_table.size() * 7) {
            std::vector<TripleSlot> nt(key_table.size() * 2);
            const std::size_t nmask = nt.size() - 1;
            for (const TripleSlot& sl : key_table) {
                if (sl.id == 0xFFFFFFFFu) continue;
                std::size_t idx = hash_triple(sl.key) & nmask;
                while (nt[idx].id != 0xFFFFFFFFu) idx = (idx + 1) & nmask;
                nt[idx] = sl;
            }
            key_table.swap(nt);
        }
        const std::size_t mask = key_table.size() - 1;
        std::size_t idx = hash_triple(k) & mask;
        while (true) {
            TripleSlot& sl = key_table[idx];
            if (sl.id == 0xFFFFFFFFu) {
                const auto id = static_cast<std::uint32_t>(point_key.size());
                point_key.push_back(k);
                sl.key = k;
                sl.id = id;
                return id;
            }
            if (sl.key == k) return sl.id;
            idx = (idx + 1) & mask;
        }
    };

    for (std::size_t pi = 0; pi < s.polys.size(); ++pi) {
        raw_off[pi] = static_cast<std::uint32_t>(raw_items.size());
        const Fragment& f = s.polys[pi].frag;
        const std::size_t n = vertex_count(f);
        for (std::size_t i = 0; i < n; ++i) {
            std::array<PlaneId, 3> k{f.support, f.edge[(i + n - 1) % n], f.edge[i]};
            std::sort(k.begin(), k.end());
            raw_items.push_back(intern_key(k));
        }
    }
    raw_off[s.polys.size()] = static_cast<std::uint32_t>(raw_items.size());

    std::vector<geom::HPointD> points(point_key.size());
    std::vector<geom::detail::ApproxPt> approx(point_key.size());
    std::vector<std::uint64_t> pt_hash(point_key.size());
    std::vector<char> pt_hashed(point_key.size());
    const std::size_t n_pk = point_key.size();
    const std::size_t c_chunks =
        (nthreads > 1 && n_pk >= 256) ? std::min<std::size_t>(nthreads * 4, n_pk / 64) : 1;
    const auto construct_chunk = [&](std::size_t c, unsigned) {
        const std::size_t lo = (n_pk * c) / c_chunks;
        const std::size_t hi = (n_pk * (c + 1)) / c_chunks;
        for (std::size_t id = lo; id < hi; ++id) {
            const auto& k = point_key[id];
            const geom::HPointD p =
                geom::intersect3(s.table.at(k[0]), s.table.at(k[1]), s.table.at(k[2]));
            KRISITE_CHECK(!arith::is_zero(p.w), "to_mesh: 構成点の w == 0（退化交点）");
            points[id] = p;
            approx[id] = geom::detail::make_approx_pt(p);
        }
        geom::detail::hpoint_projective_hash_batch(points.data() + lo, hi - lo, pt_hash.data() + lo,
                                                   pt_hashed.data() + lo);
    };
    const bool gpu_pts_ok =
        opt.use_gpu &&
        gpu::batch_construct_points(s.table.data(), s.table.size(), point_key.data(), n_pk,
                                    points.data(), approx.data(), pt_hash.data(), pt_hashed.data());
    if (!gpu_pts_ok) {
        if (c_chunks > 1) {
            pool.run(c_chunks, construct_chunk, 1);
        } else if (n_pk > 0) {
            construct_chunk(0, 0u);
        }
    }
    st.constructed_points = points.size();
    st.ms_construct = lap(t_stage);

    // ---- 並列シャード射影ハッシュ重複排除（O(N) 期待時間・厳密 h_equal 照合）----
    struct MergeGroup {
        std::uint32_t best_id = 0;
        std::uint32_t first_id = 0;
        std::uint32_t count = 0;
    };
    const std::size_t n_pts = points.size();
    std::size_t n_shards = 1;
    if (nthreads > 1 && n_pts >= 2048) {
        while (n_shards < 256 && n_shards * 2 <= static_cast<std::size_t>(nthreads) * 2)
            n_shards <<= 1;
    }
    const std::size_t shard_mask = n_shards - 1;
    std::vector<std::vector<std::uint32_t>> shard_ids(n_shards);
    std::vector<std::uint32_t> unhashed_ids;
    for (std::size_t sidx = 0; sidx < n_shards; ++sidx) {
        shard_ids[sidx].reserve(n_pts / n_shards + 16);
    }
    for (std::uint32_t id = 0; id < static_cast<std::uint32_t>(n_pts); ++id) {
        if (pt_hashed[id]) {
            shard_ids[static_cast<std::size_t>(pt_hash[id] >> 56) & shard_mask].push_back(id);
        } else {
            unhashed_ids.push_back(id);
        }
    }

    std::vector<std::vector<MergeGroup>> shard_groups(n_shards);
    std::vector<std::uint32_t> pt_local_grp(n_pts, 0);
    const auto dedup_shard = [&](std::size_t sidx, unsigned) {
        const auto& ids = shard_ids[sidx];
        auto& grps = shard_groups[sidx];
        if (ids.empty()) return;
        struct Slot {
            std::uint64_t hash = 0;
            std::uint32_t g = 0xFFFFFFFFu;
        };
        std::size_t cap = 16;
        while (cap < ids.size() * 2) cap <<= 1;
        std::vector<Slot> tab(cap);
        const std::size_t mask = cap - 1;
        grps.reserve(ids.size());
        for (std::uint32_t id : ids) {
            const std::uint64_t h = pt_hash[id];
            std::size_t pos = static_cast<std::size_t>(h) & mask;
            std::uint32_t found = 0xFFFFFFFFu;
            while (true) {
                Slot& sl = tab[pos];
                if (sl.g == 0xFFFFFFFFu) break;
                if (sl.hash == h && geom::h_equal(points[grps[sl.g].best_id], points[id])) {
                    found = sl.g;
                    break;
                }
                pos = (pos + 1) & mask;
            }
            if (found == 0xFFFFFFFFu) {
                const auto gid = static_cast<std::uint32_t>(grps.size());
                grps.push_back(MergeGroup{id, id, 1u});
                tab[pos] = Slot{h, gid};
                pt_local_grp[id] = gid;
            } else {
                MergeGroup& mg = grps[found];
                ++mg.count;
#if !defined(KRISITE_MUTATION_NO_CANONICAL_REPR)
                if (geom::repr_less(points[id], points[mg.best_id])) mg.best_id = id;
#endif
                pt_local_grp[id] = found;
            }
        }
    };
    if (n_shards > 1) {
        pool.run(n_shards, dedup_shard);
    } else {
        dedup_shard(0, 0u);
    }

    std::vector<std::uint32_t> shard_base(n_shards + 1, 0);
    for (std::size_t sidx = 0; sidx < n_shards; ++sidx) {
        shard_base[sidx + 1] =
            shard_base[sidx] + static_cast<std::uint32_t>(shard_groups[sidx].size());
    }
    std::vector<MergeGroup> groups;
    groups.reserve(shard_base[n_shards] + unhashed_ids.size());
    for (std::size_t sidx = 0; sidx < n_shards; ++sidx) {
        groups.insert(groups.end(), shard_groups[sidx].begin(), shard_groups[sidx].end());
    }
    std::vector<std::uint32_t> pt_group(n_pts);
    for (std::size_t sidx = 0; sidx < n_shards; ++sidx) {
        const std::uint32_t base = shard_base[sidx];
        for (std::uint32_t id : shard_ids[sidx]) pt_group[id] = base + pt_local_grp[id];
    }
    for (std::uint32_t id : unhashed_ids) {
        std::uint32_t found = 0xFFFFFFFFu;
        for (std::uint32_t g = 0; g < static_cast<std::uint32_t>(groups.size()); ++g) {
            if (geom::h_equal(points[groups[g].best_id], points[id])) {
                found = g;
                break;
            }
        }
        if (found == 0xFFFFFFFFu) {
            const auto gid = static_cast<std::uint32_t>(groups.size());
            groups.push_back(MergeGroup{id, id, 1u});
            pt_group[id] = gid;
        } else {
            MergeGroup& mg = groups[found];
            ++mg.count;
#if !defined(KRISITE_MUTATION_NO_CANONICAL_REPR)
            if (geom::repr_less(points[id], points[mg.best_id])) mg.best_id = id;
#endif
            pt_group[id] = found;
        }
    }

    std::vector<std::uint32_t> g_order(groups.size());
    for (std::uint32_t g = 0; g < static_cast<std::uint32_t>(groups.size()); ++g) g_order[g] = g;
    const auto cmp_grp = [&](std::uint32_t a, std::uint32_t b) {
        const std::uint32_t ia = groups[a].best_id;
        const std::uint32_t ib = groups[b].best_id;
        return geom::detail::approx_lex_less(points[ia], approx[ia], points[ib], approx[ib]);
    };
    if (nthreads > 1 && g_order.size() >= 2048) {
        const std::size_t chunks = std::min<std::size_t>(nthreads, g_order.size() / 512);
        std::vector<std::size_t> cuts(chunks + 1);
        for (std::size_t c = 0; c <= chunks; ++c) cuts[c] = (g_order.size() * c) / chunks;
        pool.run(chunks, [&](std::size_t c, unsigned) {
            std::sort(g_order.begin() + static_cast<std::ptrdiff_t>(cuts[c]),
                      g_order.begin() + static_cast<std::ptrdiff_t>(cuts[c + 1]), cmp_grp);
        });
        std::vector<std::uint32_t> g_tmp(g_order.size());
        for (std::size_t step = 1; step < chunks; step <<= 1) {
            const std::size_t stride = step * 2;
            const std::size_t npairs = (chunks + stride - 1) / stride;
            auto merge_pair = [&](std::size_t p, unsigned) {
                const std::size_t c = p * stride;
                const std::size_t lo = cuts[c];
                if (c + step >= chunks) {
                    const std::size_t hi = cuts[chunks];
                    std::copy(g_order.begin() + static_cast<std::ptrdiff_t>(lo),
                              g_order.begin() + static_cast<std::ptrdiff_t>(hi),
                              g_tmp.begin() + static_cast<std::ptrdiff_t>(lo));
                    return;
                }
                const std::size_t mid = cuts[c + step];
                const std::size_t hi = cuts[std::min(c + stride, chunks)];
                std::merge(g_order.begin() + static_cast<std::ptrdiff_t>(lo),
                           g_order.begin() + static_cast<std::ptrdiff_t>(mid),
                           g_order.begin() + static_cast<std::ptrdiff_t>(mid),
                           g_order.begin() + static_cast<std::ptrdiff_t>(hi),
                           g_tmp.begin() + static_cast<std::ptrdiff_t>(lo), cmp_grp);
            };
            if (npairs > 1) {
                pool.run(npairs, merge_pair, 1);
            } else {
                merge_pair(0, 0u);
            }
            g_order.swap(g_tmp);
        }
    } else {
        std::sort(g_order.begin(), g_order.end(), cmp_grp);
    }

    std::vector<std::uint32_t> grp_to_vid(groups.size());
    std::vector<geom::detail::ApproxPt> out_approx;
    out.vertices.reserve(groups.size());
    out_approx.reserve(groups.size());
    out.vertex_key.reserve(groups.size());
    out.vertex_merged.reserve(groups.size());
    for (std::uint32_t vid = 0; vid < static_cast<std::uint32_t>(g_order.size()); ++vid) {
        const MergeGroup& mg = groups[g_order[vid]];
        grp_to_vid[g_order[vid]] = vid;
        if (mg.best_id != mg.first_id) ++st.canonical_swaps;
        out.vertices.push_back(points[mg.best_id]);
        out_approx.push_back(approx[mg.best_id]);
        out.vertex_key.push_back(point_key[mg.best_id]);
        out.vertex_merged.push_back(mg.count);
        if (mg.count > 1) st.merged_by_value += (mg.count - 1);
    }
    std::vector<std::uint32_t> remap(n_pts);
    for (std::size_t id = 0; id < n_pts; ++id) remap[id] = grp_to_vid[pt_group[id]];
    st.merged_points = out.vertices.size();
    st.ms_merge = lap(t_stage);

    // ---- 2. T 頂点の解決（§6.2）+ 3. 三角形化 --------------------------------
    PlaneVertexIndex index;
    CellPlaneVertexIndex cell_index;
    bool used_cell_index = false;
    if (opt.cell_index) {
        // **A-3（`DESIGN-phase5-hotspots.md` §6.3）。セルで区切って候補を絞ります。**
        // 実測の削減は 3〜391 倍で、**出力が占めるセルの数**で決まります（`BENCH.md`）。
        std::vector<octree::Aabb> box;
        std::vector<PlaneId> sup;
        // **★ 葉の深度は多角形が持っています**（`Poly::cell_depth`。§5.10.6）。
        // **箱の辺の長さから逆算する形はやめました**（箱を狭めたので逆算できません）。
        std::vector<std::uint8_t> cdep;
        box.reserve(s.polys.size());
        sup.reserve(s.polys.size());
        cdep.reserve(s.polys.size());
        for (const Poly& q : s.polys) {
            box.push_back(q.aabb);
            sup.push_back(q.frag.support);
            cdep.push_back(q.cell_depth);
        }
        used_cell_index = cell_index.build(s.table, out.vertices, box, sup, cdep, &pool,
                                           &st.cell_index_locate_tests, &st.cell_index_group_tests,
                                           opt.sort_candidates, out_approx.data());
    }
    if (!used_cell_index) {
        std::vector<PlaneId> sup;
        sup.reserve(s.polys.size());
        for (const Poly& q : s.polys) sup.push_back(q.frag.support);
        std::sort(sup.begin(), sup.end());
        sup.erase(std::unique(sup.begin(), sup.end()), sup.end());
        // **平面ごとに独立**（§3）。**A-3 を外したときの経路です。**
        index.build(s.table, out.vertices, sup, &pool);
    }
    st.cell_index_groups = used_cell_index ? cell_index.groups() : 0;
    st.ms_index = lap(t_stage);

    // **多角形ごとに独立**（§3）。**スロットに書いて、あとで多角形の順に結合します**
    // （§4.2。スレッド数に依らず同じ三角形の列になります）。
    std::vector<std::vector<mesh::Tri>> poly_tris(s.polys.size());
    std::vector<TJunctionStats> tl_t(nthreads);
    std::vector<std::vector<std::uint32_t>> tl_poly(nthreads);
    pool.run(s.polys.size(), [&](std::size_t pi, unsigned tid) {
        const Fragment& f = s.polys[pi].frag;
        std::vector<std::uint32_t>& poly = tl_poly[tid];
        const std::uint32_t rb = raw_off[pi];
        const std::uint32_t re = raw_off[pi + 1];
        poly.resize(re - rb);
        for (std::uint32_t ri = rb; ri < re; ++ri) poly[ri - rb] = remap[raw_items[ri]];
        if (poly.size() < 3) return;
        const std::vector<PlaneId>& edge = f.edge;
        TJunctionStats& t = tl_t[tid];
        if (opt.resolve_t) {
            static const std::vector<std::uint32_t> kEmptyCand;
            const std::vector<std::uint32_t>* cand = nullptr;
            if (used_cell_index) {
                cand = &cell_index.candidates(pi);
            } else {
                const std::vector<std::uint32_t>* c = index.find(f.support);
                cand = (c == nullptr) ? &kEmptyCand : c;
            }
            // **計時は旗で囲みます**（`ToMeshOptions::time_stages`）。
            // **本番の経路に時計を持ち込みません。**
            const auto t0 = opt.time_stages ? Clock::now() : Clock::time_point{};
            const TPolygon tp = insert_t_vertices_with(
                s.table, out.vertices, *cand, edge, poly, &t, nullptr, opt.scan_per_edge,
                opt.count_box_reject, used_cell_index && cell_index.sorted(), out_approx.data());
            const auto t1 = opt.time_stages ? Clock::now() : Clock::time_point{};
            fan_triangulate(tp, poly_tris[pi], &t, opt.general_triangulation);
            if (opt.time_stages) {
                const auto t2 = Clock::now();
                using ms = std::chrono::duration<double, std::milli>;
                t.ms_insert_t += std::chrono::duration_cast<ms>(t1 - t0).count();
                t.ms_fan_tri += std::chrono::duration_cast<ms>(t2 - t1).count();
            }
        } else {
            TPolygon tp;
            tp.corners = static_cast<std::uint32_t>(poly.size());
            tp.vertex = poly;
            tp.is_corner.assign(poly.size(), 1);
            for (std::uint32_t i = 0; i < poly.size(); ++i) tp.orig.push_back(i);
            fan_triangulate(tp, poly_tris[pi], &t, opt.general_triangulation);
        }
    });
    std::size_t total_tris = 0;
    for (std::size_t pi = 0; pi < s.polys.size(); ++pi) total_tris += poly_tris[pi].size();
    out.triangles.reserve(total_tris);
    out.tri_src.reserve(total_tris);
    out.tri_tag.reserve(total_tris);
    out.tri_poly.reserve(total_tris);
    for (std::size_t pi = 0; pi < s.polys.size(); ++pi) {
        const std::size_t cnt = poly_tris[pi].size();
        if (cnt == 0) continue;
        out.triangles.insert(out.triangles.end(), poly_tris[pi].begin(), poly_tris[pi].end());
        out.tri_src.insert(out.tri_src.end(), cnt, static_cast<int>(s.polys[pi].src));
        out.tri_tag.insert(out.tri_tag.end(), cnt, s.polys[pi].tag);
        out.tri_poly.insert(out.tri_poly.end(), cnt, static_cast<std::uint32_t>(pi));
    }
    for (const TJunctionStats& t : tl_t) detail::merge_tjunction_stats(st.t, t);

    st.ms_tri = lap(t_stage);

    // ---- 4. 接触の分裂（§6.3）------------------------------------------------
    if (opt.split_contacts && !out.triangles.empty()) {
        std::vector<std::uint32_t> origin;
        // **頂点ごとに独立**（§3）。ID の割り当ては逐次なので決定的です
        mesh::SplitOptions sopt;
        sopt.reverse_fan = opt.reverse_fan;
        // **修復には `unresolved_detail` が要ります**（辺の両端と、組の三角形）。
        // **収集は「分裂の後に非多様体だった」ときだけ走る**ので、費用は失敗時のみです
        sopt.diag_unresolved = opt.diag_unresolved || opt.repair_unresolved;
        // **radial sort に要る幾何を渡します**（`SPEC-phase2.md` §5.1.2.1）。
        //
        // **外向き法線をここで揃えます** — `Fragment::flipped` は
        // 「外向き法線が support の法線と逆か」なので、真なら反転します。
        // **規約を 2 箇所に分けないため、`split_contacts` の側では触りません。**
        std::vector<geom::PlaneD> tri_normal;
        mesh::RadialGeom rg;
        if (opt.radial_sort) {
            tri_normal.resize(out.triangles.size());
            const std::size_t nt = out.triangles.size();
            const std::size_t nc = (nthreads > 1 && nt >= 4096) ? nthreads : 1;
            auto fill_norm = [&](std::size_t c, unsigned) {
                const std::size_t t0 = (nt * c) / nc;
                const std::size_t t1 = (nt * (c + 1)) / nc;
                for (std::size_t t = t0; t < t1; ++t) {
                    const Poly& q = s.polys[out.tri_poly[t]];
                    geom::PlaneD pl = s.table.at(q.frag.support);
                    if (q.frag.flipped) {
                        pl.a = arith::neg(pl.a);
                        pl.b = arith::neg(pl.b);
                        pl.c = arith::neg(pl.c);
                        pl.d = arith::neg(pl.d);
                    }
                    tri_normal[t] = pl;
                }
            };
            if (nc > 1) {
                pool.run(nc, fill_norm, 1);
            } else {
                fill_norm(0, 0u);
            }
            rg.vertices = &out.vertices;
            rg.normal = &tri_normal;
        }
        sopt.radial_sort = opt.radial_sort;
        sopt.verify_manifold = opt.verify_split_manifold;
        sopt.verify_delta = opt.verify_split_delta;
        sopt.verify_naive = opt.verify_split_naive;
        out.triangles =
            mesh::split_contacts(out.triangles, out.vertices.size(), &origin, &st.split, nullptr,
                                 nullptr, &pool, sopt, opt.radial_sort ? &rg : nullptr);
        // **分裂で複製された頂点は、元の頂点と同じ位置・同じ 3 つ組**です。
        // **添えた情報も一緒に複製しないと、長さが合わなくなります**
        for (std::uint32_t o : origin) {
            out.vertices.push_back(out.vertices[o]);
            out.vertex_key.push_back(out.vertex_key[o]);
            out.vertex_merged.push_back(out.vertex_merged[o]);
        }
        // ---- 5. 修復: 解けずに残った次数 4 の辺を細分する（§9.5）------------
        //
        // **辺の 2 枚のシートは【剥がすべきで、頂点は割るべきではありません】**
        // （`DESIGN-phase5-vertex-level.md` §3.4.4）。
        // 索引付き三角形メッシュで表すには、**辺の途中に頂点が要ります。**
        //
        // **点どうしの中点は作りません**（EMBER §3.2 / `LOG-phase3-design.md` §2.1）。
        // **平面の和 $Q = P_3 \pm P_4$ の交点**として作ります（§7）。
        st.split.unresolved_before_repair = st.split.unresolved_detail.size();
        if (opt.repair_unresolved && !st.split.unresolved_detail.empty()) {
            detail::repair_unresolved_edges(s, out, st);
            // **修復の後は、増分計算の前提（`out` は `tris` の複製）が崩れます。**
            // **素直に検査し直します**（走るのは失敗したときだけなので安い）
            const mesh::TopologyReport after = mesh::check_topology(out.triangles);
            if (after.edge_manifold && after.vertex_manifold) {
                // **`split_contacts` が事後の検査で加えた 1 件を取り下げます**
                if (st.split.unresolved_post > 0) {
                    --st.split.unresolved_post;
                    if (st.split.unresolved > 0) --st.split.unresolved;
                }
            }
        }
    }

    st.ms_split = lap(t_stage);
    st.ms_total = std::chrono::duration_cast<std::chrono::duration<double, std::milli>>(
                      Clock::now() - t_enter)
                      .count();
    if (stats != nullptr) *stats = st;
    return out;
}

}  // namespace krisite::csg

#endif  // KRISITE_CSG_TO_MESH_HPP
