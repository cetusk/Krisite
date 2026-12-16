// Krisite — 接触の分裂（非多様体出力の意味論）
//
// SPEC-phase2.md §5
//
// **正則化ブールは一般に多様体出力を保証できません**（`SPEC-phase1.md` §9.3.2）。
// 辺だけ・頂点だけを共有する接触が出力に残ります。Phase 2 はこれを**分裂**させて
// 多様体化します。既定は分裂側です（§5.2。Phase 5 のメッシュ化と GWN が多様体を
// 前提にできると扱いが楽なため）。
//
// **壊れる検査は接触の次元で決まるので、分裂も 2 種類が要ります**（§5.1）。
//
//   辺（次数 4）        `edge_manifold`     辺と、その上の頂点を分裂
//   頂点（k 個の扇）    `vertex_manifold`   頂点を k 個に分裂
//
// ---
//
// ## 実装: 頂点まわりの「扇」で分ける
//
// **両方を 1 つの規則で扱えます。** 頂点 $v$ に接する三角形を、
// **次数 2 の辺だけを辿って**併合します。その同値類が扇です。
//
//   扇が 1 個   多様体な頂点。分裂しない
//   扇が k 個   $k$ 個に複製する
//
// **次数 4 の辺は扇を繋ぎません**（次数 2 でないため）。したがって辺の両端で扇が
// 分かれ、**辺そのものが 2 本に複製されます。** §5.1.1 が言う「辺 → 頂点の順」は、
// この規則では順序の問題が起きません。**扇の計算が辺の次数を見ているからです。**
//
// > **§5.1.2 は「面の連結成分で分ける」と書いています。** ここでは連結性を
// > **頂点のまわりで局所的に**見ています。大域の連結成分より細かく、
// > 「2 枚のシートが別の場所で繋がっている」配置（§5.1.2.1）でも分けられます。
// > **owner では分けません**（§5.1.2）。自己接触で組がシートをまたぎます。
//
// **分裂しても多様体にならない配置は停止させます**（§5.1.2.1）。黙って片方に寄せると
// §5.5.1 の $C$ 不変性で検出はされますが、原因の特定に手間がかかります。
#ifndef KRISITE_MESH_SPLIT_HPP
#define KRISITE_MESH_SPLIT_HPP

#include <chrono>
#include <cstdint>
#include <map>
#include <mutex>
#include <set>
#include <utility>
#include <vector>

#include "krisite/geom/predicates.hpp"
#include "krisite/mesh/topology.hpp"
#include "krisite/mesh/tri_mesh.hpp"
#include "krisite/par/thread_pool.hpp"

namespace krisite::mesh {

/// §5.5 の予測と実測（**事前に予測して事後と突き合わせる**）。
///
/// $\Delta\chi = \Delta V - \Delta E$ は $\Delta F = 0$ からの恒等式なので、
/// **そのまま書いても検査になりません。** 分裂の**前に**診断から予測します。
struct SplitStats {
    // ---- radial sort（§5.1.2.1）----
    /// **連結成分では分けられず、radial sort に回した辺**
    std::size_t radial_attempted = 0;
    /// **radial sort が組を作れた辺**（`unresolved` に数えません）
    std::size_t radial_resolved = 0;
    /// radial sort でも決まらなかった辺の内訳
    std::size_t radial_all_coplanar = 0;     ///< 全部の平面が平行（方向が作れない）
    std::size_t radial_same_angle = 0;       ///< 同じ角度の半平面が 2 枚以上
    std::size_t radial_not_alternating = 0;  ///< 向きが交互になっていない

    // ---- 診断から立てた予測 ----
    std::size_t predicted_delta_v = 0;  ///< Σ(扇の数 − 1)
    std::size_t predicted_delta_e = 0;  ///< Σ(辺の次数/2 − 1)。次数 4 の辺は 1 本増える
    long long predicted_delta_chi = 0;  ///< 上の 2 つの差

    // ---- 分裂後の実測 ----
    std::size_t actual_delta_v = 0;
    std::size_t actual_delta_e = 0;
    long long actual_delta_chi = 0;

    /// **扇の計算に実際に使われたスレッドの数**（`SPEC-phase4.md` §7.3 と同じ形）。
    ///
    /// **1 なら、並列の経路が踏まれていません。** ディスパッチの下限を外しても
    /// 「他のスレッドが実際に取る」ことは保証されないので、**数えるしかありません。**
    ///
    /// **変異 23（出口のバリアを外す）は、ここが 2 以上でなければ検出されません。**
    /// 検出が確率的だったのはこれが原因です（`IMPL-phase5.md` §24.5 / §27）。
    std::size_t fan_threads_used = 0;
    std::size_t split_vertices = 0;    ///< 分裂した頂点の数
    std::size_t max_fans = 0;          ///< 扇の個数 k の最大
    std::size_t excess_edges = 0;      ///< 次数 3 以上の辺の本数
    std::size_t excess_endpoints = 0;  ///< その端点の数（重複を除く）
    /// **分裂しても多様体にならなかった配置の数**（§5.1.2.1）。
    /// **radial sort を実装する必要性の判断材料です。** 0 でなければ報告すること。
    std::size_t unresolved = 0;
    /// **事後の検査（分裂の【後】に非多様体だった）で `unresolved` に加えた回数**。
    ///
    /// **`unresolved` は 2 箇所で加算されます** — 対応付けできなかった辺（`unsplit_edges`）と、
    /// **この事後の検査**です。**分けて数えないと、機構が働いたかが分かりません**
    /// （`SPEC-phase5.md` §1.5.0.1「解けなかった数だけでは、機構が働いたか分かりません」）。
    ///
    /// **`IMPL-phase5.md` §98 の残件は、こちらで数えられたものです。**
    std::size_t unresolved_post = 0;
    /// **増分計算が前提を検査して従来経路（`check_topology`）に落ちた回数**。
    ///
    /// 増分計算は「出力に退化三角形（同じ頂点を 2 度使う三角形）が無い」ことを
    /// 前提にします（下記 `split_topology` の同値性の論証）。**前提は実行時に検査し、
    /// 破れたらその場で正解器を呼びます。**
    ///
    /// **一般解（`SPEC-phase2.md` §2.4.4 (2)）が入っている限り 0 のはずです。**
    /// 非零になったら、**上流で退化三角形が出ています。**
    std::size_t verify_fallback = 0;
    /// **対応付けができず、分裂させずに残した辺の数**（`SPEC-phase2.md` §5.1.2.2）。
    ///
    /// **拒否でも失敗でもなく、契約に適合した出力です。** 次数 4 のまま残すので
    /// $\partial S = 0$ が保たれ、§9.3.1 の除外条件（次数が偶数、最大 4）を満たします。
    ///
    /// **実データで何割に出るかが radial sort の優先度を決めます。** 必ず記録すること。
    std::size_t unsplit_edges = 0;

    /// **解けずに残った辺 1 本ぶんの構造**（`SplitOptions::diag_unresolved` のときだけ）。
    ///
    /// **頂点番号は分裂の【前】のもの**です（出力の番号から `origin` で戻します）。
    struct UnresolvedEdge {
        /// **出力での両端**（分裂の【後】の番号）。**修復の段はこちらを使います** —
        /// 分裂で複製された頂点があると、`a` / `b`（分裂前）とは違う番号になります
        VertexId out_a = 0, out_b = 0;
        VertexId a = 0, b = 0;                   ///< 分裂前の両端
        std::size_t degree = 0;                  ///< 出力での辺の次数
        std::size_t inc_a = 0, inc_b = 0;        ///< 分裂前に接する三角形の数
        std::size_t excess_a = 0, excess_b = 0;  ///< 接する過剰辺（次数 ≥3）の本数
        std::size_t fans2_a = 0, fans2_b = 0;    ///< **次数 2 の辺だけ**で数えた扇
        std::size_t fans_a = 0, fans_b = 0;      ///< **組も入れて**数えた扇（実際の値）
        /// **radial sort が作った組**（次数 4 なら 2 組 × 2 枚）。
        /// **三角形の番号は分裂の前後で変わりません**（`split_contacts` は添字を
        /// 書き換えるだけ）。呼び出し側で分裂前のメッシュと突き合わせられます
        std::size_t pair_tris[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        std::size_t pair_groups = 0;  ///< 組の数（0 なら組が作られていない）
    };
    /// **診断の旗が真のときだけ積みます。** 既定では空です
    std::vector<UnresolvedEdge> unresolved_detail;

    // ---- 修復の段（`DESIGN-phase5-vertex-level.md` §9.5）----
    //
    // **後段で埋める機構は、上流の誤りを覆い隠します**（`CLAUDE.md`）。
    // **だから「修復の前」も記録します。** 無いと「修復で隠れた」のか
    // 「そもそも起きなかった」のかが区別できません。
    /// **修復の【前】に残っていた非多様体の辺の数**
    std::size_t unresolved_before_repair = 0;
    /// **実際に細分した辺の数**
    std::size_t repair_edges = 0;
    /// **細分点が既存の頂点と幾何として一致したので諦めた辺の数**
    std::size_t repair_collisions = 0;
    /// **平面が足りず諦めた辺の数**（線を張る 2 枚、片側だけの 1 枚ずつが揃わない）
    std::size_t repair_no_planes = 0;
    /// **組が 2 つ作れていないので諦めた辺の数**（`unsplit_edges` に当たる辺）
    std::size_t repair_no_pair = 0;
    /// **修復の中で `vertices` の再確保が起きた回数**（辺ごとに `data()` を比べる）。
    ///
    /// **参照が再確保をまたぐ欠陥の、発火の証拠**です
    /// （`DESIGN-phase5-vertex-level.md` §12.3.2）。
    std::size_t repair_vertices_realloc = 0;
    /// **衝突の照合を行った回数**（二分探索 1 回 + 追加済み中点との線形走査の回数）。
    ///
    /// **費用は $O(r \cdot k)$**（$r$ = 候補の辺、$k$ = 採用した辺）。
    /// **「無視できる」と決めつけず、数えて報告します。**
    std::size_t repair_collide_probes = 0;

    /// **early-out で arrangement を省いたセル由来の三角形に接する頂点が分裂した回数**
    /// （SPEC-phase2 §13 の CP5）。
    ///
    /// CP5 の相互作用「early-out × 分裂」が**実際に通ったこと**の指標です。
    /// 省いたセルの断片は分割されないまま分裂に回るので、単独の検査では通りません。
    std::size_t split_from_early_out = 0;

    // ---- 段ごとの時間（`SPEC-phase4.md` §6.2。**逐次部分を見るため**） ----
    double ms_edges = 0.0;  ///< 辺→三角形 / 頂点→三角形の表を作る（逐次）
    double ms_diag = 0.0;   ///< 診断と成分分け（逐次）
    double ms_fan = 0.0;    ///< 扇の計算（**並列**）
    double ms_apply = 0.0;  ///< ID の割り当てと書き戻し（逐次）
    /// §5.5 の検算（`check_topology` を 2 回）。**仕事ではなく検査です。**
    /// 分けて計上しないと、並列化の余地を見誤ります（`IMPL-phase4.md` §2.3）
    double ms_verify = 0.0;
};

namespace detail {

/// 頂点まわりの三角形をまとめる素集合。
class SmallDsu {
public:
    explicit SmallDsu(std::size_t n) : parent_(n) {
        for (std::size_t i = 0; i < n; ++i) parent_[i] = i;
    }
    std::size_t find(std::size_t x) {
        while (parent_[x] != x) x = parent_[x] = parent_[parent_[x]];
        return x;
    }
    void unite(std::size_t a, std::size_t b) {
        a = find(a);
        b = find(b);
        if (a != b) parent_[a] = b;
    }

private:
    std::vector<std::size_t> parent_;
};

}  // namespace detail

/// `split_contacts` の設定（`SPEC-phase4.md` §7.5）。
///
/// **構造体で渡します。** 位置引数に `bool` を足すと、ポインタが暗黙に `bool` へ
/// 変換されて**取り違えがコンパイルを通ります**（`CLAUDE.md`「位置引数が多く型が
/// 同じ小関数は、規律ではなく設計で守ってください」）。
/// **radial sort に要る幾何**（`SPEC-phase2.md` §5.1.2.1）。
///
/// `split_contacts` はもともと**三角形の索引だけ**を受け取ります（幾何を持ちません）。
/// **だから連結成分でしか組を作れませんでした。** 辺まわりの角度で分けるには
/// 頂点と面の法線が要ります。
///
/// **`normal` は外向き法線です**（`Fragment::flipped` を適用済み）。
/// 呼び出し側で向きを揃えてください。**ここで揃え直すと規約が 2 箇所に分かれます。**
struct RadialGeom {
    const std::vector<geom::HPointD>* vertices = nullptr;
    /// 三角形ごとの**外向き**支持平面。`tris` と同じ長さ
    const std::vector<geom::PlaneD>* normal = nullptr;
    bool valid(std::size_t n) const {
        return vertices != nullptr && normal != nullptr && normal->size() == n;
    }
};

namespace detail {

/// **辺 (u,v) のまわりで、接する面を角度順に並べて 2 枚ずつの組にする**
/// （`SPEC-phase2.md` §5.1.2.1）。
///
/// **理屈**（`IMPL-phase5.md` §93）:
///
///   1. 辺の方向 $\mathbf{d}$ を、接する 2 枚の平面の法線の外積で作る
///      （**辺を含む平面なので、法線は辺の方向と直交します**）
///   2. $\mathbf{d}$ を頂点の順序に合わせて正準化する（`radial_align`）
///   3. 面 $i$ の半平面の向きは $\mathbf{m}_i \propto \tau_i (N_i \times \mathbf{d})$。
///      $\tau_i$ は**その三角形が辺を $u\to v$ に辿るか**で決まる**組合せ的な量**です
///   4. $\mathbf{m}_i$ を $\mathbf{d}$ まわりの角度で並べる
///   5. **$\mathbf{d}$ の向きに反時計回りで、面 $i$ の直後の扇形が立体の内側なのは
///      $\tau_i = -1$ のとき**です。その扇形を挟む 2 枚を組にします
///
/// **正しい出力では $\tau$ が交互に並びます。** 並ばなければ組にできないので、
/// **偽を返して従来どおり分裂させません**（§5.1.2.2）。
///
/// **比較は $\det(N_i,\mathbf{d},N_j)$ と $N_i\cdot N_j$ の符号だけ**で行います
/// （`geom::radial_det` / `geom::radial_dot`。簡約の導出は `widths.hpp`）。
template <class TriList>
inline bool radial_pair(const TriList& tris, const RadialGeom& g, VertexId u, VertexId v,
                        const std::vector<std::size_t>& inc,
                        std::vector<std::vector<std::size_t>>* out, SplitStats* st) {
    const std::size_t n = inc.size();
    if (n < 4 || (n % 2) != 0) return false;
    const auto& N = *g.normal;

    // ---- 1. 方向 d（平行でない 2 枚を探す）----
    arith::vec3<geom::limbs::kRadialDir> d{};
    bool have = false;
    for (std::size_t i = 0; i < n && !have; ++i) {
        for (std::size_t j = i + 1; j < n && !have; ++j) {
            const auto c = geom::radial_dir(N[inc[i]], N[inc[j]]);
            if (arith::is_zero(c.x) && arith::is_zero(c.y) && arith::is_zero(c.z)) continue;
            d = c;
            have = true;
        }
    }
    if (!have) {
        ++st->radial_all_coplanar;
        return false;
    }
    // ---- 2. 頂点の順序に合わせて正準化 ----
    const auto& V = *g.vertices;
    if (geom::radial_align(d, V[u], V[v]) < 0) {
        d.x = arith::neg(d.x);
        d.y = arith::neg(d.y);
        d.z = arith::neg(d.z);
    }

    // ---- 3. τ（組合せ的）----
    std::vector<int> tau(n, 0);
    for (std::size_t i = 0; i < n; ++i) {
        const auto& t = tris[inc[i]];
        int s = 0;
        for (int k = 0; k < 3; ++k) {
            if (t[static_cast<std::size_t>(k)] == u &&
                t[static_cast<std::size_t>((k + 1) % 3)] == v) {
                s = 1;
            } else if (t[static_cast<std::size_t>(k)] == v &&
                       t[static_cast<std::size_t>((k + 1) % 3)] == u) {
                s = -1;
            }
        }
        if (s == 0) return false;  // 辺を含まない三角形が混ざっている（あり得ない）
        tau[i] = s;
    }

    // ---- 4. 角度順に並べる ----
    //
    // **基準は最初の面**。角度の類を 0..3 に分け、同じ類の中では外積の符号で比べます。
    //
    //   0  基準と同じ向き（角度 0）
    //   1  上半分（0 < 角度 < π）
    //   2  基準と逆向き（角度 π）
    //   3  下半分（π < 角度 < 2π）
    const auto det_m = [&](std::size_t i, std::size_t j) {
        // sign(det(d, m_i, m_j)) = -ε_i ε_j sign(det(N_i, d, N_j))
        return -tau[i] * tau[j] * geom::radial_det(N[inc[i]], d, N[inc[j]]);
    };
    const auto dot_m = [&](std::size_t i, std::size_t j) {
        // sign(m_i・m_j) = ε_i ε_j sign(N_i・N_j)
        return tau[i] * tau[j] * geom::radial_dot(N[inc[i]], N[inc[j]]);
    };
    std::vector<int> cls(n, 0);
    for (std::size_t i = 0; i < n; ++i) {
        const int s = det_m(0, i);
        if (s > 0) {
            cls[i] = 1;
        } else if (s < 0) {
            cls[i] = 3;
        } else {
            cls[i] = (dot_m(0, i) > 0) ? 0 : 2;
        }
    }
    std::vector<std::size_t> ord(n);
    for (std::size_t i = 0; i < n; ++i) ord[i] = i;
    bool tie = false;
    std::sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) {
        if (cls[a] != cls[b]) return cls[a] < cls[b];
        const int s = det_m(a, b);
        if (s == 0) {
            // **同じ角度の半平面が 2 枚**。radial sort でも決められません
            if (a != b) tie = true;
            return a < b;
        }
        return s > 0;
    });
    if (tie) {
        ++st->radial_same_angle;
        return false;
    }

    // ---- 5. τ が交互か確かめて組にする ----
    for (std::size_t k = 0; k < n; ++k) {
        if (tau[ord[k]] == tau[ord[(k + 1) % n]]) {
            ++st->radial_not_alternating;
            return false;
        }
    }
    out->clear();
    for (std::size_t k = 0; k < n; ++k) {
        if (tau[ord[k]] != -1) continue;
        out->push_back({inc[ord[k]], inc[ord[(k + 1) % n]]});
    }
    if (out->size() != n / 2) {
        ++st->radial_not_alternating;
        out->clear();
        return false;
    }
    ++st->radial_resolved;
    return true;
}

/// **分裂の前後の位相のうち、検算に要るものだけ**（`split_topology` の戻り値）。
struct SplitTopo {
    bool edge_manifold = true;    ///< 出力のすべての無向辺がちょうど 2 面に接する
    bool vertex_manifold = true;  ///< 出力のすべての頂点まわりが単一の扇
    std::size_t v_before = 0;     ///< 分裂の前に参照されている頂点数
    std::size_t v_after = 0;      ///< 分裂の後に参照されている頂点数
    std::size_t e_before = 0;     ///< 分裂の前の無向辺数
    std::size_t e_after = 0;      ///< 分裂の後の無向辺数
    /// **前提（出力に退化三角形が無い）が破れた。** 呼び出し側は正解器に落とすこと
    bool degenerate = false;
};

/// **分裂の前後の位相を、`check_topology` を呼ばずに求める**（同値な増分計算）。
///
/// **`check_topology` を 2 回呼ぶ従来の経路と同じ答えを返します。** 置き換えの根拠は
/// 次の 4 点です（`IMPL-v2.md` §2）。
///
/// **第一に、`out` は `tris` の複製で、分裂した頂点の ID だけが書き換わります。**
/// 新しい ID は既存 ID と衝突しないので（`next_id` は `vertex_count` から始まる）、
/// **相異なる元の辺が 1 本に併合されることはありません。** したがって出力の辺は
/// **元の辺ごとに分かれて**でき、元の辺 1 本の中で数え直せば足ります。
///
/// **第二に、分裂した頂点に接しない辺は、次数も向きも変わりません。**
///
/// **第三に、「すべての辺が次数 2 で、各辺を 2 枚が逆向きに辿る」なら、
/// 各頂点のリンクは閉路の直和になり、閉路の本数はその頂点に接する三角形の
/// 連結成分の数に等しくなります。** よって `vertex_manifold` は
/// **「頂点ごとに成分が 1 個か」**と同値です。逆に向きが破れていれば、その頂点で
/// リンクの出次数か入次数が 2 になるので、`check_topology` も
/// `vertex_manifold = false` を返します。**片側だけが真になることはありません。**
///
/// **第四に、`check_topology` の `v` は「参照されている頂点 ID の個数」、
/// `e` は「無向辺の本数」**なので、$\Delta V$ / $\Delta E$ も同じ枠組みで出せます。
/// $F$ は不変なので $\Delta\chi = \Delta V - \Delta E$ です。
///
/// > **★ 第三の論証は「退化三角形が無い」ことを前提にします。** 同じ頂点を 2 度使う
/// > 三角形があるとリンクの議論が崩れます。**前提は実行時に検査し**（`degenerate`）、
/// > 破れたら呼び出し側が従来の経路に落ちます。**保守的に倒しているのではなく、
/// > 同値性の前提が成り立たない場合だけ正解器を呼ぶ**という形です。
/// > **一般解（`SPEC-phase2.md` §2.4.4 (2)）が入っている限り、ここは踏みません。**
///
/// **費用**: 新しい大域の `std::map` を作りません。`edge_tris` を 1 回走査し、
/// 三角形の角（$3F$ 個）の素集合を 1 本作るだけです。
template <class EdgeMap>
inline SplitTopo split_topology(const std::vector<Tri>& tris, const std::vector<Tri>& out,
                                const EdgeMap& edge_tris, std::size_t id_count) {
    SplitTopo r;
    if (tris.empty()) return r;

    // ---- 0. 前提の検査: 出力に退化三角形が無いこと ----
    for (const Tri& t : out) {
        if (t[0] == t[1] || t[1] == t[2] || t[0] == t[2]) {
            r.degenerate = true;
            return r;
        }
    }

    // ---- 1. 参照されている頂点の数（`check_topology` の `v` と同じ定義）----
    {
        std::vector<char> seen(id_count, 0);
        for (const Tri& t : tris) {
            for (int k = 0; k < 3; ++k) seen[t[static_cast<std::size_t>(k)]] = 1;
        }
        for (char c : seen) r.v_before += (c != 0) ? 1u : 0u;
        std::fill(seen.begin(), seen.end(), 0);
        for (const Tri& t : out) {
            for (int k = 0; k < 3; ++k) seen[t[static_cast<std::size_t>(k)]] = 1;
        }
        for (char c : seen) r.v_after += (c != 0) ? 1u : 0u;
    }
    r.e_before = edge_tris.size();

    // ---- 2. 出力側の辺を、元の辺ごとに数え直す ----
    //
    // **三角形の角の素集合**を同時に作ります。スロットは `3t + k`（`out[t][k]` の角）。
    // 次数 2 の辺は、その両端で 2 枚の角を繋ぎます。
    std::vector<std::uint32_t> parent(3 * out.size());
    for (std::uint32_t i = 0; i < parent.size(); ++i) parent[i] = i;
    const auto find = [&parent](std::uint32_t x) {
        while (parent[x] != x) x = parent[x] = parent[parent[x]];
        return x;
    };
    const auto unite = [&parent, &find](std::uint32_t a, std::uint32_t b) {
        a = find(a);
        b = find(b);
        if (a != b) parent[a] = b;
    };

    /// 元の辺 1 本の中の、出力側の辺 1 本。
    struct Grp {
        VertexId u = 0, w = 0;     ///< 出力側の端点（`u < w` に正準化）
        std::uint32_t slot_u = 0;  ///< 最初の出現の、`u` 側の角
        std::uint32_t slot_w = 0;  ///< 同じ出現の、`w` 側の角
        std::size_t n = 0;         ///< 接する面数
        int fwd = 0, bwd = 0;      ///< `#(u,w)` と `#(w,u)`
    };
    std::vector<Grp> g;
    for (const auto& kv : edge_tris) {
        g.clear();
        // **同じ三角形が 1 本の辺に 2 度現れるのは退化三角形のときだけ**で、
        // それは手順 0 が弾いています。**角の添字は 1 つに決まります。**
        for (std::size_t t : kv.second) {
            int k = -1;
            for (int c = 0; c < 3; ++c) {
                if (detail::undirected(tris[t][static_cast<std::size_t>(c)],
                                       tris[t][static_cast<std::size_t>((c + 1) % 3)]) ==
                    kv.first) {
                    k = c;
                    break;
                }
            }
            if (k < 0) continue;  // 起こりません（`edge_tris` はこの辺から作られている）
            const auto ka = static_cast<std::size_t>(k);
            const auto kb = static_cast<std::size_t>((k + 1) % 3);
            const VertexId a = out[t][ka], b = out[t][kb];
            const auto key = detail::undirected(a, b);
            const auto slot_a = static_cast<std::uint32_t>(3 * t + ka);
            const auto slot_b = static_cast<std::uint32_t>(3 * t + kb);
            const std::uint32_t su = (a == key.first) ? slot_a : slot_b;
            const std::uint32_t sw = (a == key.first) ? slot_b : slot_a;
            std::size_t gi = g.size();
            for (std::size_t i = 0; i < g.size(); ++i) {
                if (g[i].u == key.first && g[i].w == key.second) {
                    gi = i;
                    break;
                }
            }
            if (gi == g.size()) {
                g.push_back(Grp{key.first, key.second, su, sw, 0, 0, 0});
            } else {
                unite(g[gi].slot_u, su);
                unite(g[gi].slot_w, sw);
            }
            ++g[gi].n;
            if (a < b) {
                ++g[gi].fwd;
            } else {
                ++g[gi].bwd;
            }
        }
        r.e_after += g.size();
        for (const Grp& q : g) {
            if (q.n != 2) r.edge_manifold = false;
            // **向きが破れていれば、その頂点でリンクの出次数か入次数が 2 になります。**
            // `check_topology` も `vertex_manifold = false` を返します（上記の第三）
            if (q.fwd != q.bwd) r.vertex_manifold = false;
        }
    }

    // ---- 3. 頂点まわりの成分が 1 個か（`vertex_manifold` と同値。上記の第三）----
    if (r.edge_manifold && r.vertex_manifold) {
        constexpr std::uint32_t kNone = 0xFFFFFFFFu;
        std::vector<std::uint32_t> root_of(id_count, kNone);
        for (std::size_t t = 0; t < out.size() && r.vertex_manifold; ++t) {
            for (int k = 0; k < 3; ++k) {
                const VertexId x = out[t][static_cast<std::size_t>(k)];
                const std::uint32_t rt =
                    find(static_cast<std::uint32_t>(3 * t) + static_cast<std::uint32_t>(k));
                if (root_of[x] == kNone) {
                    root_of[x] = rt;
                } else if (root_of[x] != rt) {
                    r.vertex_manifold = false;
                    break;
                }
            }
        }
    }
    return r;
}

}  // namespace detail

struct SplitOptions {
    /// **radial sort で組を作る**（`SPEC-phase2.md` §5.1.2.1）。
    ///
    /// **偽にすると完全に外れ、連結成分だけの従来の挙動に戻ります**
    /// （`CLAUDE.md`「性能のための機構は完全に外れる形にすること」と同じ規律を、
    /// 正しさの機構にも適用します。**比較の基準側が要るため**）。
    ///
    /// **幾何（`RadialGeom`）が渡されていなければ、真でも何もしません。**
    bool radial_sort = true;
    /// **分裂後の多様体性を検査する**（`unresolved` の事後の加算に要る）。
    ///
    /// **`check_topology` を 1 回呼びます。** 出力が大きいと高くつきます。
    bool verify_manifold = true;
    /// **§5.5 の予測との突き合わせ**（`actual_delta_*`）。**純粋な診断です。**
    ///
    /// **`verify_manifold` が偽なら、これも効きません**（同じ増分計算から出るため）。
    ///
    /// > **既定は偽です**（`HANDOVER.md` §5.1 の判断）。**計測の費用を本番の経路に
    /// > 置かない**という原則の側です（`CLAUDE.md`）。
    /// > **`SPEC-phase5.md` §3.2 は CP1〜CP3 で ON を要求している**ので、
    /// > **実データの駆動プログラムは明示的に真にしてください。**
    /// > 増分計算なので、真にしても費用はほとんど増えません。
    bool verify_delta = false;
    /// **検証に従来の経路（`check_topology` を 2 回）を使う**（**正解器**）。
    ///
    /// 既定の経路は `detail::split_topology`（同値な増分計算）です。
    /// **この旗はそれを完全に外し、置き換える前の実装に戻します。**
    ///
    /// > **`CLAUDE.md`「機構を追加したら、それを外す経路も用意してください」。**
    /// > そして**「正解器は被検体と別経路で書く」** — 従来経路は大域の `std::map` で
    /// > 辺と頂点リンクを作る、まったく別の実装です。
    /// > **両者が一致することを `test_split_semantics.cpp` が検査します。**
    bool verify_naive = false;

    /// **扇の計算を頂点の逆順で回す**（`SPEC-phase4.md` §7.5。仕様担当の承認済み）。
    ///
    /// **番人をスケジューラから切り離すための旗**です。
    /// `BoolOptions::reverse_regions` と同じ形で、前例があります。
    ///
    /// 正しい実装では **`compute` は `plan[v]` にしか書かず、ID は `assign_ids` が
    /// 頂点の順に配る**ので、**呼ぶ順序を変えても出力はバイト単位で同一**です。
    ///
    /// **変異 23（出口のバリアを外す）では ID が完了順に配られる**ので、
    /// 順序を変えると**バイトが変わります。1 スレッドでも確定的に捕まります。**
    ///
    /// > §27 の案 A は `fan_threads_used > 1` を数えていましたが、
    /// > **「機構が動く」こと自体がスケジューラ依存**でした（`IMPL-phase5.md` §37）。
    /// > **確率性は消えず、番人の側へ移っていただけ**です。
    bool reverse_fan = false;

    /// **解けずに残った辺の構造を記録する**（`IMPL-phase5.md` §98 との突き合わせ）。
    ///
    /// **既定は偽です。純粋な診断で、本番の経路には乗せません**
    /// （`CLAUDE.md`「計測の機構にも外す経路を用意してください」）。
    ///
    /// 真にすると `SplitStats::unresolved_detail` に、分裂の【後】に非多様体だった
    /// 辺ごとに、**分裂の前の**両端の頂点の扇の数と過剰辺の本数を積みます。
    bool diag_unresolved = false;
};

/// 接触を分裂させ、新しい三角形列を返す（§5.1）。
///
/// 新しく作った頂点の元 ID は `origin` に積みます（座標を複製するのは呼び出し側）。
///
/// `owner` は **§9.3 の変異 9 のためだけ**に受け取ります。既定（`nullptr`）では使いません。
/// **owner で分けてはいけません**（§5.1.2）。$A \setminus B$ のように結果が自分自身に
/// 接触する配置で、組がシートをまたぎます。
inline std::vector<Tri> split_contacts(
    const std::vector<Tri>& tris, std::size_t vertex_count, std::vector<std::uint32_t>* origin,
    SplitStats* stats = nullptr, const std::vector<int>* owner = nullptr,
    const std::vector<char>* from_early_out = nullptr, par::ThreadPool* pool = nullptr,
    const SplitOptions& sopt = {}, const RadialGeom* geom = nullptr) {
    using clk = std::chrono::steady_clock;
    const auto ms_since = [](clk::time_point a) {
        return std::chrono::duration<double, std::milli>(clk::now() - a).count();
    };
    auto t_edges = clk::now();

    // ---- 無向辺 → 接する三角形（フラット CSR 配列。std::map のノード確保を排除）----
    struct TriSpan {
        const std::size_t* ptr = nullptr;
        std::size_t len = 0;
        const std::size_t* begin() const noexcept { return ptr; }
        const std::size_t* end() const noexcept { return ptr + len; }
        std::size_t size() const noexcept { return len; }
        bool empty() const noexcept { return len == 0; }
        std::size_t operator[](std::size_t i) const noexcept { return ptr[i]; }
    };
    struct FlatEdgeEntry {
        std::pair<VertexId, VertexId> first;
        TriSpan second;
    };
    struct FlatEdgeMap {
        FlatEdgeMap() = default;
        FlatEdgeMap(const FlatEdgeMap&) = delete;
        FlatEdgeMap& operator=(const FlatEdgeMap&) = delete;
        FlatEdgeMap(FlatEdgeMap&&) = delete;
        FlatEdgeMap& operator=(FlatEdgeMap&&) = delete;
        std::vector<std::size_t> tri_data;
        std::vector<FlatEdgeEntry> entries;
        void build(const std::vector<Tri>& ts, std::size_t vertex_count, par::ThreadPool* pool) {
            entries.clear();
            tri_data.clear();
            const std::size_t n_raw = ts.size() * 3;
            if (n_raw == 0) return;
            struct RawE {
                VertexId a, b;
                std::uint32_t tri;
            };
            const auto cmp_raw = [](const RawE& x, const RawE& y) {
                if (x.a != y.a) return x.a < y.a;
                if (x.b != y.b) return x.b < y.b;
                return x.tri < y.tri;
            };
            std::vector<RawE> raw(n_raw);
            const bool use_par = (pool != nullptr && pool->size() > 1 && ts.size() >= 2048 &&
                                  vertex_count > 0 && ts.size() <= 0xFFFFFFFFu);
            if (use_par) {
                // 単調バケット分割（a の範囲で分割するためマージ不要）+ 並列ソート
                const std::size_t nb = std::min<std::size_t>(pool->size() * 4, vertex_count);
                auto bkt_of = [nb, vertex_count](VertexId a) noexcept -> std::size_t {
                    const std::size_t b =
                        static_cast<std::size_t>((static_cast<std::uint64_t>(a) * nb) /
                                                 static_cast<std::uint64_t>(vertex_count));
                    return (b < nb) ? b : (nb - 1);
                };
                const std::size_t nchunks = pool->size();
                std::vector<std::vector<std::size_t>> ccounts(nchunks,
                                                              std::vector<std::size_t>(nb, 0));
                pool->run(
                    nchunks,
                    [&](std::size_t c, unsigned) {
                        const std::size_t t0 = (ts.size() * c) / nchunks;
                        const std::size_t t1 = (ts.size() * (c + 1)) / nchunks;
                        auto& cnt = ccounts[c];
                        for (std::size_t t = t0; t < t1; ++t) {
                            const Tri& tr = ts[t];
                            for (int k = 0; k < 3; ++k) {
                                const auto u = detail::undirected(tr[k], tr[(k + 1) % 3]);
                                ++cnt[bkt_of(u.first)];
                            }
                        }
                    },
                    1);
                std::vector<std::size_t> b_off(nb + 1, 0);
                std::vector<std::vector<std::size_t>> cpos(nchunks,
                                                           std::vector<std::size_t>(nb, 0));
                std::size_t acc = 0;
                for (std::size_t b = 0; b < nb; ++b) {
                    b_off[b] = acc;
                    for (std::size_t c = 0; c < nchunks; ++c) {
                        cpos[c][b] = acc;
                        acc += ccounts[c][b];
                    }
                }
                b_off[nb] = acc;
                pool->run(
                    nchunks,
                    [&](std::size_t c, unsigned) {
                        const std::size_t t0 = (ts.size() * c) / nchunks;
                        const std::size_t t1 = (ts.size() * (c + 1)) / nchunks;
                        auto& pos = cpos[c];
                        for (std::size_t t = t0; t < t1; ++t) {
                            const Tri& tr = ts[t];
                            const auto ti = static_cast<std::uint32_t>(t);
                            for (int k = 0; k < 3; ++k) {
                                const auto u = detail::undirected(tr[k], tr[(k + 1) % 3]);
                                raw[pos[bkt_of(u.first)]++] = RawE{u.first, u.second, ti};
                            }
                        }
                    },
                    1);
                pool->run(
                    nb,
                    [&](std::size_t b, unsigned) {
                        std::sort(raw.begin() + static_cast<std::ptrdiff_t>(b_off[b]),
                                  raw.begin() + static_cast<std::ptrdiff_t>(b_off[b + 1]), cmp_raw);
                    },
                    1);
            } else {
                std::size_t p = 0;
                for (std::size_t t = 0; t < ts.size(); ++t) {
                    for (int k = 0; k < 3; ++k) {
                        const auto u = detail::undirected(ts[t][k], ts[t][(k + 1) % 3]);
                        raw[p++] = RawE{u.first, u.second, static_cast<std::uint32_t>(t)};
                    }
                }
                std::sort(raw.begin(), raw.end(), cmp_raw);
            }
            tri_data.resize(n_raw);
            for (std::size_t i = 0; i < n_raw; ++i) tri_data[i] = raw[i].tri;
            entries.reserve(n_raw / 2 + 1);
            const std::size_t* base = tri_data.data();
            for (std::size_t i = 0; i < n_raw;) {
                std::size_t j = i + 1;
                while (j < n_raw && raw[j].a == raw[i].a && raw[j].b == raw[i].b) ++j;
                entries.push_back(FlatEdgeEntry{{raw[i].a, raw[i].b}, TriSpan{base + i, j - i}});
                i = j;
            }
        }
        std::size_t size() const noexcept { return entries.size(); }
        auto begin() const noexcept { return entries.begin(); }
        auto end() const noexcept { return entries.end(); }
        auto find(const std::pair<VertexId, VertexId>& key) const noexcept {
            auto it = std::lower_bound(
                entries.begin(), entries.end(), key,
                [](const FlatEdgeEntry& e, const std::pair<VertexId, VertexId>& k) {
                    return e.first < k;
                });
            if (it != entries.end() && it->first == key) return it;
            return entries.end();
        }
    };
    FlatEdgeMap edge_tris;
    edge_tris.build(tris, vertex_count, pool);

    // ---- 頂点 → 接する三角形（フラット CSR 配列。頂点ごとのヒープ確保を排除）----
    struct FlatVertTris {
        std::vector<std::size_t> off;
        std::vector<std::size_t> data;
        void build(const std::vector<Tri>& ts, std::size_t vcnt) {
            off.assign(vcnt + 1, 0);
            for (std::size_t t = 0; t < ts.size(); ++t) {
                ++off[ts[t][0] + 1];
                ++off[ts[t][1] + 1];
                ++off[ts[t][2] + 1];
            }
            for (std::size_t v = 0; v < vcnt; ++v) off[v + 1] += off[v];
            data.resize(off[vcnt]);
            std::vector<std::size_t> cur(off.begin(),
                                         off.begin() + static_cast<std::ptrdiff_t>(vcnt));
            for (std::size_t t = 0; t < ts.size(); ++t) {
                data[cur[ts[t][0]]++] = t;
                data[cur[ts[t][1]]++] = t;
                data[cur[ts[t][2]]++] = t;
            }
        }
        TriSpan operator[](std::size_t v) const noexcept {
            return TriSpan{data.data() + off[v], off[v + 1] - off[v]};
        }
    };
    FlatVertTris at;
    at.build(tris, vertex_count);

    SplitStats st;
    st.ms_edges = ms_since(t_edges);
    auto t_diag = clk::now();
    // 次数 3 以上の辺の診断（§5.5 の予測に使う）
    std::vector<char> endpoint_of_excess(vertex_count, 0);
    bool all_edges_deg2 = true;
    for (const auto& kv : edge_tris) {
        if (kv.second.size() != 2) {
            all_edges_deg2 = false;
        } else if (all_edges_deg2) {
            const VertexId u = kv.first.first, v = kv.first.second;
            auto is_fwd = [&](std::size_t ti) noexcept -> bool {
                const Tri& t = tris[ti];
                return (t[0] == u && t[1] == v) || (t[1] == u && t[2] == v) ||
                       (t[2] == u && t[0] == v);
            };
            if (is_fwd(kv.second[0]) == is_fwd(kv.second[1])) all_edges_deg2 = false;
        }
        if (kv.second.size() <= 2) continue;
        ++st.excess_edges;
        st.predicted_delta_e += kv.second.size() / 2 - 1;
        endpoint_of_excess[kv.first.first] = 1;
        endpoint_of_excess[kv.first.second] = 1;
    }
    for (std::size_t v = 0; v < vertex_count; ++v) {
        st.excess_endpoints += static_cast<std::size_t>(endpoint_of_excess[v]);
    }

    // ---- 次数 3 以上の辺のまわりで、面を【連結成分】で組にする（§5.1.2）★ ----
    //
    // **局所の連結性だけでは足りません。** 接触辺の途中の頂点では、同じ立体の 2 面が
    // その接触辺でしか繋がっていないことがあります（深度 ≥2 の 11b がまさにこれ）。
    // 局所規則だと 4 つの扇に分かれ、**辺が裂けて次数 1 の辺が出ます。実際に踏みました。**
    //
    // **owner で分けてはいけません**（§5.1.2）。$A \setminus B$ のように結果が自分自身に
    // 接触する配置では、各シートが A の面 1 枚と B の面 1 枚から成り、組がシートを
    // またぎます。**正しい基準は面の連結成分です。**
    // 過剰な辺 → 「同じ組に属する三角形の対」
    std::map<std::pair<VertexId, VertexId>, std::vector<std::vector<std::size_t>>> edge_groups;
    /// **対応付けができなかった辺。** ここでは分裂させません（§5.1.2.2）
    std::set<std::pair<VertexId, VertexId>> unsplit;
    if (st.excess_edges > 0) {
        detail::SmallDsu comp(owner != nullptr ? 0 : tris.size());
        if (owner == nullptr) {
            for (const auto& kv : edge_tris) {
                if (kv.second.size() == 2) comp.unite(kv.second[0], kv.second[1]);
            }
        }
        for (const auto& kv : edge_tris) {
            if (kv.second.size() <= 2) continue;
            std::map<std::size_t, std::vector<std::size_t>> by_key;
            for (std::size_t t : kv.second) {
                const std::size_t key =
                    (owner != nullptr) ? static_cast<std::size_t>((*owner)[t]) : comp.find(t);
                by_key[key].push_back(t);
            }
            bool ok = by_key.size() == kv.second.size() / 2;
            for (const auto& gk : by_key) {
                if (gk.second.size() != 2) ok = false;
            }
            if (!ok && geom != nullptr && sopt.radial_sort && geom->valid(tris.size())) {
                // **★ 連結成分では分けられない配置**（§5.1.2.1）。
                // **辺まわりの角度で分け直します**（`IMPL-phase5.md` §93）。
                //
                // **実データが要求してきた機構です** — CP1 で 1 対、CP2 で 12 対が
                // ここに到達しています。**Phase 2 では「到達するか分からない」配置でした。**
                ++st.radial_attempted;
                std::vector<std::vector<std::size_t>> groups;
                if (detail::radial_pair(
                        tris, *geom, kv.first.first, kv.first.second,
                        std::vector<std::size_t>(kv.second.begin(), kv.second.end()), &groups,
                        &st)) {
                    edge_groups[kv.first] = std::move(groups);
                    continue;
                }
            }
            if (!ok) {
                // **§5.1.2.2: 分裂させずに次数 4 のまま残します**（案 A）。
                //
                // 2 枚のシートが別の場所で繋がっていると 4 枚が同一成分に入り、
                // 連結成分では分けられません（§5.1.2.1）。
                //
                // **ここで辺を扱いから外してはいけません。** 外すと扇がまったく併合されず、
                // **次数 4 の辺が次数 1 の辺 4 本に裂けます**（実測: 欠損辺 32 本、
                // $\partial S \ne 0$）。**分裂を諦めたほうが、諦め方を誤るより良い。**
                //
                // 残せば非多様体ではありますが**閉じたまま**で、§9.3.1 の除外条件
                // （次数が偶数、最大 4、向きの整合）を満たす契約適合の出力です。
                //
                // **適用はこの辺だけに限ります**（§9.3.1 の「広げすぎない」規律）。
                ++st.unresolved;
                ++st.unsplit_edges;
                unsplit.insert(kv.first);
                // **予測から取り下げます。** この辺は分裂しないので $\Delta E$ に寄与しません。
                // 取り下げないと §5.5 の検算が「予測と実測が違う」と言い続けます
                st.predicted_delta_e -= kv.second.size() / 2 - 1;
                continue;
            }
            for (const auto& gk : by_key) edge_groups[kv.first].push_back(gk.second);
        }
    }

    // ---- 頂点ごとに扇を数え、複製の割り当てを決める ----
    //
    // **扇の計算は頂点ごとに独立です**（`SPEC-phase4.md` §3）。読むのは `tris` /
    // `edge_tris` / `edge_groups` だけで、書くのは自分のスロットだけ。
    //
    // **ID の割り当ては逐次で行います。** `next_id++` は共有の状態なので、
    // 並列に配ると番号がスケジューリングに依存します（§4.2）。
    // **頂点の順に配れば、スレッド数に依らず同じ番号になります。**
    std::vector<Tri> out = tris;
    std::vector<std::uint32_t> new_origin;
    auto next_id = static_cast<std::uint32_t>(vertex_count);

    /// 頂点ごとの扇の割り当て（`fan_of[i]` = `at[v][i]` が属する扇の番号）。
    struct FanPlan {
        std::vector<std::uint32_t> fan_of;
        std::size_t fans = 0;
    };
    std::vector<FanPlan> plan(vertex_count);
    st.ms_diag = ms_since(t_diag);

    // **スレッド局所のスクラッチ**（`SPEC-phase4.md` §1.1）。
    //
    // **頂点ごとに `std::map` と `std::vector` を作ってはいけません。** 頂点数が
    // 数万になると、確保だけで並列化の利得が消えます（実測: 並列化しても 1.19 倍。
    // `IMPL-phase4.md` §2.3）。**器を使い回せば確保は 1 スレッドあたり数回**です。
    struct Scratch {
        std::vector<std::size_t> parent;                    ///< DSU
        std::vector<std::size_t> root;                      ///< 初出順の根
        std::vector<std::pair<VertexId, std::size_t>> adj;  ///< 非過剰頂点の高速局所辺照合用
    };
    const unsigned nthreads = (pool != nullptr) ? pool->size() : 1u;
    std::vector<Scratch> tl(nthreads);
    // **どのスレッドが扇の計算を担ったか。** 競合を避けるためスロットに書きます
    std::vector<char> fan_tid_seen(nthreads, 0);

    const auto compute = [&](std::size_t v, unsigned tid) {
        fan_tid_seen[tid] = 1;
        const TriSpan inc = at[v];
        if (inc.size() < 2) return;
#if defined(KRISITE_MUTATION_NO_EDGE_SPLIT)
        // SPEC-phase2 §9.3 の変異 8a: **辺の分裂だけを無効化**（頂点分裂は残す）。
        // **頂点分裂だけでは 11b が直りません**（§5.1）。扇の最大が 1 で適用対象がない
        if (endpoint_of_excess[v]) return;
#endif
#if defined(KRISITE_MUTATION_NO_VERTEX_SPLIT)
        // 変異 8b: **頂点の分裂だけを無効化**（辺分裂は残す）。4T / 4T′ が直らなくなる
        if (!endpoint_of_excess[v]) return;
#endif
        Scratch& sc = tl[tid];
        const std::size_t n = inc.size();
        // **`inc` は小さい**（頂点まわりの三角形数）ので、線形探索が表より速い
        const auto index_of = [&inc, n](std::size_t t) {
            for (std::size_t i = 0; i < n; ++i) {
                if (inc[i] == t) return i;
            }
            return n;
        };
        sc.parent.resize(n);
        for (std::size_t i = 0; i < n; ++i) sc.parent[i] = i;
        const auto find = [&sc](std::size_t x) {
            while (sc.parent[x] != x) x = sc.parent[x] = sc.parent[sc.parent[x]];
            return x;
        };
        const auto unite = [&sc, &find](std::size_t a, std::size_t b) {
            a = find(a);
            b = find(b);
            if (a != b) sc.parent[a] = b;
        };

        if (!endpoint_of_excess[v]) {
            // 過剰辺に接続しない頂点（99.9%）では全辺が次数 <= 2 のため、
            // 同じ対向頂点 w を共有する 2 三角形を L1 局所照合で直接結合できる（二分探索 0 回）。
            sc.adj.clear();
            sc.adj.reserve(n * 2);
            for (std::size_t i = 0; i < n; ++i) {
                const Tri& tr = tris[inc[i]];
                if (tr[0] != v) sc.adj.emplace_back(tr[0], i);
                if (tr[1] != v) sc.adj.emplace_back(tr[1], i);
                if (tr[2] != v) sc.adj.emplace_back(tr[2], i);
            }
            if (sc.adj.size() <= 32) {
                for (std::size_t i = 0; i < sc.adj.size(); ++i) {
                    const VertexId w = sc.adj[i].first;
                    const std::size_t ti = sc.adj[i].second;
                    for (std::size_t j = i + 1; j < sc.adj.size(); ++j) {
                        if (sc.adj[j].first == w) {
                            unite(ti, sc.adj[j].second);
                            break;
                        }
                    }
                }
            } else {
                std::sort(sc.adj.begin(), sc.adj.end(),
                          [](const auto& x, const auto& y) { return x.first < y.first; });
                for (std::size_t i = 0; i + 1 < sc.adj.size(); ++i) {
                    if (sc.adj[i].first == sc.adj[i + 1].first) {
                        unite(sc.adj[i].second, sc.adj[i + 1].second);
                    }
                }
            }
        } else {
            for (std::size_t t : inc) {
                for (int k = 0; k < 3; ++k) {
                    const VertexId a = tris[t][k], b = tris[t][(k + 1) % 3];
                    if (a != v && b != v) continue;  // v に接する辺だけ
                    const auto key = detail::undirected(a, b);
                    const auto eit = edge_tris.find(key);
                    if (eit == edge_tris.end()) continue;
                    const auto& sh = eit->second;
                    if (sh.size() == 2) {
                        const std::size_t i0 = index_of(sh[0]), i1 = index_of(sh[1]);
                        if (i0 < n && i1 < n) unite(i0, i1);
                    } else if (unsplit.count(key) != 0) {
                        const std::size_t i0 = index_of(sh[0]);
                        if (i0 < n) {
                            for (std::size_t j = 1; j < sh.size(); ++j) {
                                const std::size_t ij = index_of(sh[j]);
                                if (ij < n) unite(i0, ij);
                            }
                        }
                    } else {
                        const auto it = edge_groups.find(key);
                        if (it == edge_groups.end()) continue;
                        for (const auto& grp : it->second) {
                            const std::size_t i0 = index_of(grp[0]);
                            if (i0 >= n) continue;
                            for (std::size_t j = 1; j < grp.size(); ++j) {
                                const std::size_t ij = index_of(grp[j]);
                                if (ij < n) unite(i0, ij);
                            }
                        }
                    }
                }
            }
        }

        // **扇の番号は `inc` の順で初出順に振ります**（正準な順序）
        sc.root.clear();
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t r = find(i);
            bool seen = false;
            for (std::size_t k = 0; k < sc.root.size() && !seen; ++k) {
                if (sc.root[k] == r) seen = true;
            }
            if (!seen) sc.root.push_back(r);
        }
        // **扇が 1 つなら何も残しません。** ほとんどの頂点がこれで、
        // ここで確保しないことが効きます
        if (sc.root.size() <= 1) return;

        FanPlan& fp = plan[v];
        fp.fans = sc.root.size();
        fp.fan_of.resize(n);
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t r = find(i);
            for (std::size_t k = 0; k < sc.root.size(); ++k) {
                if (sc.root[k] == r) {
                    fp.fan_of[i] = static_cast<std::uint32_t>(k);
                    break;
                }
            }
        }
    };

    /// **1 頂点分の ID を配ります。** 呼ぶ順序が番号を決めるので、
    /// 既定では**頂点の順**に呼びます（§4.2。スレッド数に依らず同じ番号）。
    const auto assign_ids = [&](std::size_t v) {
        const FanPlan& fp = plan[v];
        if (fp.fans <= 1) return;
        const TriSpan inc = at[v];

        ++st.split_vertices;
        st.max_fans = std::max(st.max_fans, fp.fans);
        // §13 の CP5:「early-out × 分裂」を通った回数
        if (from_early_out != nullptr) {
            for (std::size_t i = 0; i < inc.size(); ++i) {
                if (inc[i] < from_early_out->size() && (*from_early_out)[inc[i]] != 0) {
                    ++st.split_from_early_out;
                    break;
                }
            }
        }
        st.predicted_delta_v += fp.fans - 1;

        std::vector<std::uint32_t> id_of(fp.fans, 0);
        id_of[0] = static_cast<std::uint32_t>(v);  // 最初の扇は元の ID を使う
        for (std::size_t k = 1; k < fp.fans; ++k) {
            id_of[k] = next_id++;
            new_origin.push_back(static_cast<std::uint32_t>(v));
        }
        for (std::size_t i = 0; i < inc.size(); ++i) {
            const std::uint32_t id = id_of[fp.fan_of[i]];
            for (auto& vid : out[inc[i]]) {
                if (vid == v) vid = id;
            }
        }
    };

#if defined(KRISITE_MUTATION_NO_EXIT_BARRIER)
    // 変異 23: **扇の計算と ID の割り当ての間のバリアを外す**（`SPEC-phase4.md` §7.5）。
    //
    // 排他は取るので**競合はありません。** 番号が**完了した順**に配られるだけです。
    // 幾何は同じなので位相も体積も区別せず、**決定性でしか捕まりません。**
    std::mutex mut_id;
    const auto compute_fused = [&](std::size_t v, unsigned tid) {
        compute(v, tid);
        const FanPlan& fp = plan[v];
        if (fp.fans <= 1) return;
        const std::lock_guard<std::mutex> g(mut_id);
        assign_ids(v);
    };
#endif
    auto t_fan = clk::now();
    // **扇の計算だけを逆順にします**（`SplitOptions::reverse_fan`）。
    // ID は `assign_ids` が頂点の順に配るので、**正しい実装では出力が変わりません。**
    // **変異 23 では ID が計算順に配られるので、ここで確定的に落ちます。**
    //
    // **プールより優先します。** プールに任せると添字順で回り、1 スレッドでは
    // 順序が変わらないので**番人が空回りします**（実際に空回りしました）。
#if defined(KRISITE_MUTATION_NO_EXIT_BARRIER)
    // **反転はプールより優先します。** プールに任せると添字順で回るので、
    // **1 スレッドでは順序が変わらず、番人が空回りします**（実際に空回りしました）
    if (sopt.reverse_fan) {
        for (std::size_t v = vertex_count; v-- > 0;) compute_fused(v, 0u);
    } else if (pool != nullptr) {
        pool->run(vertex_count, compute_fused, 256);
    } else {
        for (std::size_t v = 0; v < vertex_count; ++v) compute_fused(v, 0u);
    }
    st.ms_fan = ms_since(t_fan);
    for (char c : fan_tid_seen) st.fan_threads_used += (c != 0) ? 1u : 0u;
    auto t_apply = clk::now();
#else
    if (sopt.reverse_fan) {
        for (std::size_t v = vertex_count; v-- > 0;) compute(v, 0u);
    } else if (pool != nullptr) {
        // **扇は 1 項目あたりが軽い**（0.6 µs）ので、下限を既定より上げます
        // （損益分岐 ≈ 50。`SPEC-phase4.md` §6.3）
        pool->run(vertex_count, compute, 256);
    } else {
        for (std::size_t v = 0; v < vertex_count; ++v) compute(v, 0u);
    }
    st.ms_fan = ms_since(t_fan);
    for (char c : fan_tid_seen) st.fan_threads_used += (c != 0) ? 1u : 0u;
    auto t_apply = clk::now();

    // ---- ID の割り当て（**逐次**。頂点の順に配るので決定的）----
    for (std::size_t v = 0; v < vertex_count; ++v) assign_ids(v);
#endif

    st.predicted_delta_chi =
        static_cast<long long>(st.predicted_delta_v) - static_cast<long long>(st.predicted_delta_e);

    st.ms_apply = ms_since(t_apply);
    auto t_verify = clk::now();

    // ---- §5.5 の検算: 予測と実測を突き合わせる ----
    //
    // **★ この段は「仕事ではなく検査」なのに、既定で本番に乗っていました。**
    // **実測で `split_contacts` の 71〜75%、出口全体の 43〜77% の大半を占めます**
    // （`HANDOVER.md` §4.3。**`IMPL-phase5.md` §99 への参照は空振りでした** —
    // その節は書かれていません。`IMPL-v2.md` §2
    // に測り直した数字があります）。`CLAUDE.md`「計測の機構にも外す経路を用意してください。
    // **計測の費用を本番に持ち込まないこと**」の 2 度目の実例です。
    //
    // **3 段に分けました。**
    //
    //   (1) 面が増減しないこと      **O(1)**。`out` は `tris` から添字を書き換えるだけ
    //   (2) 分裂後の多様体性        **`unresolved` に要る**
    //   (3) 予測との突き合わせ      **純粋な診断**
    //
    // **(1) は常に、(2) は `verify_manifold`、(3) は `verify_delta` で制御します。**
    //
    // **★ (2)(3) の中身は同値な増分計算に置き換えました**（`detail::split_topology`）。
    // **検査を弱めていません** — 従来の `check_topology` 2 回と同じ答えを返します。
    // 論証はその関数の説明、比較の検査は `test_split_semantics.cpp`。
    // **`verify_naive` で従来経路（正解器）に戻せます。**

    // (1) **面は増えません**（§5.1.3）。境界の点集合は変わらず、組合せ的な表現だけが
    // 変わります。**`out` は `tris` の複製から添字を書き換えるだけなので O(1) で見られます。**
    KRISITE_CHECK(out.size() == tris.size(), "split_contacts: 面が増減した（§5.1.3 に反する）");

    if (sopt.verify_manifold) {
        bool ok_manifold = true;
        bool have_delta = false;
        std::size_t dv = 0, de = 0;
        if (!sopt.verify_naive && all_edges_deg2 && st.excess_edges == 0 &&
            st.split_vertices == 0 && next_id == vertex_count) {
            // 全辺の次数が 2 かつ全頂点が単一扇かつ頂点変更なし → 退化三角形が無い限り多様体確定
            bool any_degen = false;
            for (const Tri& tr : out) {
                if (tr[0] == tr[1] || tr[1] == tr[2] || tr[2] == tr[0]) {
                    any_degen = true;
                    break;
                }
            }
            if (!any_degen) {
                ok_manifold = true;
                dv = 0;
                de = 0;
                have_delta = true;
            }
        }
        if (!have_delta && !sopt.verify_naive) {
            const detail::SplitTopo tp = detail::split_topology(tris, out, edge_tris, next_id);
            if (tp.degenerate) {
                // **同値性の前提が破れました**（出力に退化三角形がある）。
                // **その場だけ正解器を呼びます。** 一般解が入っている限り踏みません
                ++st.verify_fallback;
            } else {
                ok_manifold = tp.edge_manifold && tp.vertex_manifold;
                dv = tp.v_after - tp.v_before;
                de = tp.e_after - tp.e_before;
                have_delta = true;
            }
        }
        if (!have_delta) {
            const TopologyReport after = check_topology(out);
            ok_manifold = after.edge_manifold && after.vertex_manifold;
            if (sopt.verify_delta) {
                const TopologyReport before = check_topology(tris);
                dv = after.v - before.v;
                de = after.e - before.e;
            }
        }
        // (2) **分裂しても多様体にならない配置を記録**（§5.1.2.1）。
        // 推測して片方に寄せると §5.5.1 の C 不変性で検出はされますが、原因の特定に
        // 手間がかかります。**到達した配置を記録してください**
        if (!tris.empty() && !ok_manifold) {
            ++st.unresolved;
            ++st.unresolved_post;
            // **純粋な診断**（`SplitOptions::diag_unresolved`。既定では走りません）。
            // 出力で非多様体な辺を拾い、**分裂の前の**頂点に戻して構造を記録します。
            // `IMPL-phase5.md` §98 が言う「複数の辺の組が扇を推移的に繋ぐ」形かを、
            // **過剰辺の本数**と**2 通りの扇の数**の差で見分けるためのものです。
            if (sopt.diag_unresolved) {
                const auto orig = [&](VertexId x) {
                    const std::size_t xx = static_cast<std::size_t>(x);
                    return (xx < vertex_count) ? x : new_origin[xx - vertex_count];
                };
                std::map<std::pair<VertexId, VertexId>, std::size_t> deg;
                for (const Tri& tr : out) {
                    for (int k = 0; k < 3; ++k) {
                        ++deg[detail::undirected(tr[k], tr[(k + 1) % 3])];
                    }
                }
                const auto fill = [&](VertexId v, std::size_t* inc, std::size_t* excess,
                                      std::size_t* fans2, std::size_t* fans) {
                    const std::size_t vv = static_cast<std::size_t>(v);
                    if (vv >= vertex_count) return;
                    const TriSpan lst = at[vv];
                    *inc = lst.size();
                    const auto idx = [&lst](std::size_t t) {
                        for (std::size_t i = 0; i < lst.size(); ++i) {
                            if (lst[i] == t) return i;
                        }
                        return lst.size();
                    };
                    detail::SmallDsu d(lst.size());
                    std::set<std::pair<VertexId, VertexId>> seen;
                    for (std::size_t t : lst) {
                        for (int k = 0; k < 3; ++k) {
                            const VertexId a = tris[t][k], b = tris[t][(k + 1) % 3];
                            if (a != v && b != v) continue;
                            const auto key = detail::undirected(a, b);
                            if (!seen.insert(key).second) continue;
                            const auto it = edge_tris.find(key);
                            if (it == edge_tris.end()) continue;
                            if (it->second.size() > 2) {
                                ++*excess;
                            } else if (it->second.size() == 2) {
                                const std::size_t i0 = idx(it->second[0]);
                                const std::size_t i1 = idx(it->second[1]);
                                if (i0 < lst.size() && i1 < lst.size()) d.unite(i0, i1);
                            }
                        }
                    }
                    std::set<std::size_t> roots;
                    for (std::size_t i = 0; i < lst.size(); ++i) roots.insert(d.find(i));
                    *fans2 = roots.size();
                    *fans = (plan[vv].fans == 0) ? 1 : plan[vv].fans;
                };
                for (const auto& kv : deg) {
                    if (kv.second == 2) continue;
                    SplitStats::UnresolvedEdge ue;
                    ue.out_a = kv.first.first;
                    ue.out_b = kv.first.second;
                    ue.a = orig(kv.first.first);
                    ue.b = orig(kv.first.second);
                    ue.degree = kv.second;
                    fill(ue.a, &ue.inc_a, &ue.excess_a, &ue.fans2_a, &ue.fans_a);
                    fill(ue.b, &ue.inc_b, &ue.excess_b, &ue.fans2_b, &ue.fans_b);
                    const auto git = edge_groups.find(detail::undirected(ue.a, ue.b));
                    if (git != edge_groups.end()) {
                        ue.pair_groups = git->second.size();
                        std::size_t gi = 0;
                        for (const auto& grp : git->second) {
                            for (std::size_t t : grp) {
                                if (gi < 8) ue.pair_tris[gi++] = t;
                            }
                        }
                    }
                    st.unresolved_detail.push_back(ue);
                }
            }
        }
        if (sopt.verify_delta) {
            // (3) **純粋な診断**（§5.5 の予測との突き合わせ）。
            // **$F$ は不変なので $\Delta\chi = \Delta V - \Delta E$ です**（§5.5 の恒等式）
            st.actual_delta_v = dv;
            st.actual_delta_e = de;
            st.actual_delta_chi = static_cast<long long>(dv) - static_cast<long long>(de);
        }
    }

    st.ms_verify = ms_since(t_verify);
    if (origin != nullptr) *origin = std::move(new_origin);
    if (stats != nullptr) *stats = st;
    return out;
}

}  // namespace krisite::mesh

#endif  // KRISITE_MESH_SPLIT_HPP
