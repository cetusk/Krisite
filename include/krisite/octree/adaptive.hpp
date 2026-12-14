// Krisite — 適応分割
//
// SPEC-phase2.md §3.1（分割の判定）, §3.2（early-out）
//
// **セル $C$ を分割するのは、分割によって仕事が減るときだけです**（§3.1）。
//
//   $C$ が $A$ と $B$ の両方の三角形を含む   交差の可能性がある。分割の候補
//   $C$ が片方しか含まない                   分割不要（§3.2 の early-out）
//   $C$ が含む三角形数が閾値以下             分割の利得より木の管理コストが上回る
//   最大深度に達した                         打ち切り
//
// **閾値と最大深度は実行時パラメータです**（§3.1）。そして
// **固定深度は「常に最大深度まで分割する」という特別な場合**として残します。
// これが §0.1 の正解器（Phase 1 の挙動）であり、**消してはいけない資産**です。
//
// `UniformGrid`（`uniform_grid.hpp`）は深度を 1 つ固定した木で、ここでの
// `SubdivisionPolicy{max_depth, uniform = true}` と同じものを表します。
// **セル境界は同じ 2 の冪の格子座標**なので、両者の葉は完全に一致します。
#ifndef KRISITE_OCTREE_ADAPTIVE_HPP
#define KRISITE_OCTREE_ADAPTIVE_HPP

#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>

#include "krisite/config.hpp"
#include "krisite/geom/plane.hpp"
#include "krisite/octree/uniform_grid.hpp"

namespace krisite::octree {

/// 適応分割の葉。**深度ごとに添字の意味が変わる**ので、深度も持ちます。
struct Cell {
    unsigned depth = 0;
    std::uint32_t i = 0, j = 0, k = 0;
};

inline bool operator<(const Cell& a, const Cell& b) noexcept {
    if (a.depth != b.depth) return a.depth < b.depth;
    if (a.i != b.i) return a.i < b.i;
    if (a.j != b.j) return a.j < b.j;
    return a.k < b.k;
}

/// セルの閉領域 [lo, hi]。
struct CellBox {
    std::int64_t lo[3], hi[3];
};

/// 深度 `depth` の軸方向の境界座標 `-2^(b-1) + m * 2^(b-depth)`。
///
/// **`IPoint` ではありません。** m = 2^depth のとき `+2^(b-1)` になり `kCoordMax` を
/// 超えます（`SPEC-phase1.md` §3.2）。
inline std::int64_t cell_bound(unsigned depth, std::uint32_t m) noexcept {
    KRISITE_CHECK(depth + 1 <= kCoordBits, "cell_bound: 深度が b-1 を超えている");
    return kCoordMin + (static_cast<std::int64_t>(m) << (kCoordBits - depth));
}

inline CellBox box_of(const Cell& c) noexcept {
    const std::uint32_t idx[3] = {c.i, c.j, c.k};
    CellBox r{};
    for (int t = 0; t < 3; ++t) {
        r.lo[t] = cell_bound(c.depth, idx[t]);
        r.hi[t] = cell_bound(c.depth, idx[t] + 1);
    }
    return r;
}

/// セルの 6 面の平面。法線は +1 の単位ベクトルで、d = -境界座標。
///
/// **隣り合うセルは共有面について同一の平面を得ます**（同じ境界座標から作るため）。
/// 深さが違っても、粗い側の面は細かい側の面の一部と同一平面です。
inline std::array<geom::PlaneD, 6> cell_planes(const Cell& c) noexcept {
    using geom::Axis;
    using geom::plane_axis_aligned;
    const CellBox b = box_of(c);
    return {
        plane_axis_aligned(Axis::X, b.lo[0]), plane_axis_aligned(Axis::X, b.hi[0]),
        plane_axis_aligned(Axis::Y, b.lo[1]), plane_axis_aligned(Axis::Y, b.hi[1]),
        plane_axis_aligned(Axis::Z, b.lo[2]), plane_axis_aligned(Axis::Z, b.hi[2]),
    };
}

/// **半開区間 `[lo, hi)` での割り当て**（SPEC-phase2 §3.4）。
///
/// > **各セルは各軸で $[\mathrm{lo}, \mathrm{hi})$ を占める。領域は正確に分割される。**
///
/// `SPEC-phase1.md` §4.2 の閉領域割り当てを置き換えたものです。閉領域だと
/// **セル境界平面に完全に乗る面が両側のセルに入り**、適応分割では粗い側の 1 枚と
/// 細かい側の 4 枚が入れ子になって併合されず、**同じ面積が二重に出力されます**（§3.4.1）。
///
/// **§4.2 の目的は維持されます**（§3.4.2）。挙動が変わるのは境界平面に**完全に乗る**面
/// だけで、接するだけの三角形は引き続き両側に入ります。開領域のように
/// **両側から落ちることはありません。**
///
/// | 三角形 | 閉領域 | 半開 |
/// |---|---|---|
/// | $x = m$ をまたぐ | 両セル | 両セル |
/// | $x = m$ に**接する** | 両セル | **両セル** |
/// | $x = m$ に**完全に乗る** | 両セル | **上側のみ** |
///
/// 幾何を失う経路もありません。入力座標は $2^{b-1}-1$ までなので、最上位のセル境界
/// $+2^{b-1}$ に面が乗ることはありません。
inline bool assign_to_cell(const Aabb& tri, const CellBox& c) noexcept {
    for (int t = 0; t < 3; ++t) {
        if (tri.hi[t] < c.lo[t]) return false;
#if defined(KRISITE_MUTATION_CLOSED_CELLS)
        // SPEC-phase2 §9.3 の変異 12: §3.4 の割り当てを閉領域に戻す。
        // **適応分割 × 面がセル境界に乗るケースでしか検出できません**（C が破裂する）。
        if (tri.lo[t] > c.hi[t]) return false;
#else
        if (tri.lo[t] >= c.hi[t]) return false;
#endif
    }
    return true;
}

/// **閉領域**での重なり判定。**割り当てには使いません。**
///
/// `assign_to_cell` は「この多角形をどのセルで処理するか」を決めるもので、
/// **重複を避けるために半開区間**です（`SPEC-phase2.md` §3.4）。
///
/// 一方「この曲面はこのセルに存在するか」を問うときは**閉領域で見なければなりません。**
/// 面がセルの上側境界にちょうど乗る配置では、半開区間は「存在しない」と答えますが、
/// **閉じたセルの上には存在します。** early-out（`SPEC-phase2.md` §3.2）や
/// 局所 BSP の切断候補（`SPEC-phase3.md` §5.4）は後者の問いです。
///
/// **役割が違う 2 つの問いに同じ述語を使うと、境界に乗る配置で静かに壊れます。**
inline bool overlaps_cell(const Aabb& tri, const CellBox& c) noexcept {
    for (int t = 0; t < 3; ++t) {
        if (tri.hi[t] < c.lo[t]) return false;
        if (tri.lo[t] > c.hi[t]) return false;
    }
    return true;
}

/// 開領域で判定する版。**本来使ってはいけません**（§10.5 の変異 2）。
inline bool assign_to_cell_open(const Aabb& tri, const CellBox& c) noexcept {
    for (int t = 0; t < 3; ++t) {
        if (tri.hi[t] <= c.lo[t]) return false;
        if (tri.lo[t] >= c.hi[t]) return false;
    }
    return true;
}

/// `SubdivisionPolicy::single_src_sq` の「割らない」印。
inline constexpr std::size_t kNoSingleSplit = static_cast<std::size_t>(-1);

/// §3.1 の分割方針。**すべて実行時パラメータです。**
struct SubdivisionPolicy {
    unsigned max_depth = 0;
    /// **固定深度モード。** 真なら常に最大深度まで分割する（Phase 1 の挙動 = 正解器）。
    bool uniform = true;
    /// セルが含む三角形数がこれ以下なら分割しない。0 なら閾値では打ち切らない。
    std::size_t leaf_threshold = 0;
    /// **★ 単一 source のセルを割る閾値**（`IMPL-phase5.md` §80。**$P_\ell^2$ で比べます**）。
    ///
    /// **`(na > 0 && nb > 0)` の AND だけだと、片方しか居ない領域は
    /// どれだけ三角形が入っていても割られません。** そこで局所 BSP が
    /// **保守的な全平面切断を $O(P_\ell^2)$ で走ります。**
    ///
    /// **実測**: 2 つの入力がどの葉も共有しない対（`934258x111599`）で、
    /// 深度 6 なのに葉が 21 個しかできず、1 葉に 8,212 三角形が入りました。
    /// **NSI を宣言できれば 0.4 秒、できないと 7,488 秒以上（18,700 倍）。**
    ///
    /// > **`SPEC-phase1.md` §3.1 の「片方しか無いセルを割っても交差は生まれず、
    /// > 断片が増えるだけ」は、【割らない場合の費用】を勘定に入れていませんでした。**
    /// > **交差が生まれないことと、仕事が増えないことは別です。**
    /// > §3.1 を書いたのは Phase 1 で、**局所 BSP はまだありませんでした。**
    ///
    /// **費用が 2 乗で効くので、判定も 2 乗で書きます。**
    /// $P_\ell^2 >$ この値なら割ります。**`kNoSingleSplit` なら従来どおり割りません。**
    std::size_t single_src_sq = kNoSingleSplit;
};

/// §3.1 の判定で葉を列挙する。
///
/// `count(cell, &na, &nb)` はそのセルの**閉領域**に割り当たる A / B の三角形数を返す
/// こと。**閉領域であることが要点です**（`SPEC-phase1.md` §4.2）。
///
/// 返す葉は `Cell` の全順序で整列します。**出力の再現性のためです。**
/// 固定深度モードでは `UniformGrid` の三重ループ（i, j, k）と同じ順序になります。
template <class CountFn>
inline std::vector<Cell> build_leaves(const SubdivisionPolicy& p, CountFn count,
                                      std::size_t* single_src_splits = nullptr) {
    std::vector<Cell> leaves;
    std::vector<Cell> stack{Cell{0, 0, 0, 0}};
    while (!stack.empty()) {
        const Cell c = stack.back();
        stack.pop_back();

        bool split = false;
        if (c.depth < p.max_depth) {
            if (p.uniform) {
                split = true;  // 固定深度: 常に最大深度まで
            } else {
                std::size_t na = 0, nb = 0;
                bool bsp_skipped = false;
                count(c, &na, &nb, &bsp_skipped);
                const std::size_t n = na + nb;
                if (na > 0 && nb > 0) {
                    // **両方を含むときは分割します**（§3.1）
                    split = (n > p.leaf_threshold);
                } else {
                    // **★ 片方しか居ないときも、多すぎれば割ります**（§3.1 の訂正。
                    // `IMPL-phase5.md` §80）。**交差は生まれませんが、
                    // 局所 BSP が $O(P_\ell^2)$ を払います。**
                    //
                    // **ただし局所 BSP が NSI で省かれる葉では割りません。**
                    // 割る理由は $O(P_\ell^2)$ を減らすことだけなので、
                    // その費用が最初から無いなら、割っても格子の切断が増えるだけです
                    // （実測: NSI を宣言した対で 0.40 → 0.70 秒。`IMPL-phase5.md` §81）。
                    split = (n > 0) && !bsp_skipped && (p.single_src_sq != kNoSingleSplit) &&
                            (n * n > p.single_src_sq);
                    // **この規則が実際に発火した回数**。0 なら機構が空回りしています
                    // （`CLAUDE.md`「足した機構が発火したことを、テスト自身に確かめさせる」）
                    if (split && single_src_splits != nullptr) ++*single_src_splits;
                }
            }
        }
        if (!split) {
            leaves.push_back(c);
            continue;
        }
        for (int t = 0; t < 8; ++t) {
            stack.push_back(Cell{c.depth + 1, c.i * 2 + static_cast<std::uint32_t>(t & 1),
                                 c.j * 2 + static_cast<std::uint32_t>((t >> 1) & 1),
                                 c.k * 2 + static_cast<std::uint32_t>((t >> 2) & 1)});
        }
    }
    std::sort(leaves.begin(), leaves.end());
    return leaves;
}

/// 親セルから子セルへ多角形・ソース三角形の添字を伝搬させながら葉を列挙する。
///
/// `assign_to_cell` / `overlaps_cell` の単調性（子に属する ⟹ 親にも属する）により、
/// `build_leaves` と**同一の葉集合・同一の順序・同一の割り当て**を $O(\text{leaves} \cdot N)$ を
/// 避けて得る。
struct FilteredLeaf {
    Cell cell;
    std::vector<std::uint32_t> poly_ids;
    /// `poly_ids` が非空の葉のみ格納される（空の葉は呼び出し側で即リターンするため省略）。
    std::vector<std::pair<std::uint32_t, std::uint32_t>> src_tris;
};

template <class PolyAabbFn, class PolyOwnerFn, class PolySrcFn, class SrcAabbFn>
inline std::vector<FilteredLeaf> build_leaves_filtered(
    const SubdivisionPolicy& p, std::size_t n_polys, PolyAabbFn poly_aabb, PolyOwnerFn poly_owner,
    PolySrcFn poly_src, const std::vector<std::uint8_t>& nsi,
    const std::vector<std::size_t>& src_tri_counts, SrcAabbFn src_aabb,
    bool half_open_presence = false, std::size_t* single_src_splits = nullptr,
    std::size_t* count_calls = nullptr, std::size_t* count_tests = nullptr) {
    struct Node {
        Cell cell;
        std::vector<std::uint32_t> poly_ids;
        std::vector<std::pair<std::uint32_t, std::uint32_t>> src_tris;
    };

    const Cell root_cell{0, 0, 0, 0};
    const CellBox root_box = box_of(root_cell);

    Node root;
    root.cell = root_cell;
    root.poly_ids.reserve(n_polys);
    for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(n_polys); ++i) {
        if (assign_to_cell(poly_aabb(i), root_box)) root.poly_ids.push_back(i);
    }
    if (!root.poly_ids.empty()) {
        std::size_t total_tris = 0;
        for (std::size_t c : src_tri_counts) total_tris += c;
        root.src_tris.reserve(total_tris);
        for (std::uint32_t s = 0; s < static_cast<std::uint32_t>(src_tri_counts.size()); ++s) {
            const std::uint32_t nt = static_cast<std::uint32_t>(src_tri_counts[s]);
            for (std::uint32_t j = 0; j < nt; ++j) {
                const Aabb& bb = src_aabb(s, j);
                const bool hit =
                    half_open_presence ? assign_to_cell(bb, root_box) : overlaps_cell(bb, root_box);
                if (hit) root.src_tris.emplace_back(s, j);
            }
        }
    }

    std::vector<FilteredLeaf> leaves;
    std::vector<Node> stack;
    stack.push_back(std::move(root));

    while (!stack.empty()) {
        Node node = std::move(stack.back());
        stack.pop_back();
        const Cell c = node.cell;

        bool split = false;
        if (c.depth < p.max_depth) {
            if (p.uniform) {
                split = true;
            } else {
                if (count_calls != nullptr) ++*count_calls;
                if (count_tests != nullptr) *count_tests += node.poly_ids.size();
                std::size_t na = 0, nb = 0;
                constexpr std::uint32_t kNoSrc = static_cast<std::uint32_t>(-1);
                std::uint32_t only_src = kNoSrc;
                bool single_src = true;
                for (std::uint32_t pid : node.poly_ids) {
                    if (poly_owner(pid) == 0) {
                        ++na;
                    } else {
                        ++nb;
                    }
                    const std::uint32_t s = poly_src(pid);
                    if (only_src == kNoSrc) {
                        only_src = s;
                    } else if (only_src != s) {
                        single_src = false;
                    }
                }
                const bool bsp_skipped =
                    single_src && only_src != kNoSrc && only_src < nsi.size() && nsi[only_src] != 0;
                const std::size_t n = na + nb;
                if (na > 0 && nb > 0) {
                    split = (n > p.leaf_threshold);
                } else {
                    split = (n > 0) && !bsp_skipped && (p.single_src_sq != kNoSingleSplit) &&
                            (n * n > p.single_src_sq);
                    if (split && single_src_splits != nullptr) ++*single_src_splits;
                }
            }
        }

        if (!split) {
            leaves.push_back(
                FilteredLeaf{c, std::move(node.poly_ids), std::move(node.src_tris)});
            continue;
        }

        // 1 パスで 8 子へ振り分け（各軸の中点との 6 比較）
        const CellBox pbox = box_of(c);
        const std::int64_t mid[3] = {
            pbox.lo[0] + ((pbox.hi[0] - pbox.lo[0]) >> 1),
            pbox.lo[1] + ((pbox.hi[1] - pbox.lo[1]) >> 1),
            pbox.lo[2] + ((pbox.hi[2] - pbox.lo[2]) >> 1),
        };

        std::array<Node, 8> child;
        for (int t = 0; t < 8; ++t) {
            child[t].cell =
                Cell{c.depth + 1, c.i * 2 + static_cast<std::uint32_t>(t & 1),
                     c.j * 2 + static_cast<std::uint32_t>((t >> 1) & 1),
                     c.k * 2 + static_cast<std::uint32_t>((t >> 2) & 1)};
        }

        for (std::uint32_t pid : node.poly_ids) {
            const Aabb& bb = poly_aabb(pid);
#if defined(KRISITE_MUTATION_CLOSED_CELLS)
            const int x0 = (bb.lo[0] <= mid[0]) ? 0 : 1;
            const int y0 = (bb.lo[1] <= mid[1]) ? 0 : 1;
            const int z0 = (bb.lo[2] <= mid[2]) ? 0 : 1;
#else
            const int x0 = (bb.lo[0] < mid[0]) ? 0 : 1;
            const int y0 = (bb.lo[1] < mid[1]) ? 0 : 1;
            const int z0 = (bb.lo[2] < mid[2]) ? 0 : 1;
#endif
            const int x1 = (bb.hi[0] >= mid[0]) ? 1 : 0;
            const int y1 = (bb.hi[1] >= mid[1]) ? 1 : 0;
            const int z1 = (bb.hi[2] >= mid[2]) ? 1 : 0;
            for (int zz = z0; zz <= z1; ++zz)
                for (int yy = y0; yy <= y1; ++yy)
                    for (int xx = x0; xx <= x1; ++xx)
                        child[xx | (yy << 1) | (zz << 2)].poly_ids.push_back(pid);
        }

        // poly_ids が空の子は soup_boolean で即リターンするため src_tris は不要
        unsigned active_mask = 0;
        for (int t = 0; t < 8; ++t) {
            if (!child[t].poly_ids.empty()) active_mask |= (1u << t);
        }
        if (active_mask != 0) {
            for (const auto& ref : node.src_tris) {
                const Aabb& bb = src_aabb(ref.first, ref.second);
                int x0, y0, z0;
                if (half_open_presence) {
#if defined(KRISITE_MUTATION_CLOSED_CELLS)
                    x0 = (bb.lo[0] <= mid[0]) ? 0 : 1;
                    y0 = (bb.lo[1] <= mid[1]) ? 0 : 1;
                    z0 = (bb.lo[2] <= mid[2]) ? 0 : 1;
#else
                    x0 = (bb.lo[0] < mid[0]) ? 0 : 1;
                    y0 = (bb.lo[1] < mid[1]) ? 0 : 1;
                    z0 = (bb.lo[2] < mid[2]) ? 0 : 1;
#endif
                } else {
                    x0 = (bb.lo[0] <= mid[0]) ? 0 : 1;
                    y0 = (bb.lo[1] <= mid[1]) ? 0 : 1;
                    z0 = (bb.lo[2] <= mid[2]) ? 0 : 1;
                }
                const int x1 = (bb.hi[0] >= mid[0]) ? 1 : 0;
                const int y1 = (bb.hi[1] >= mid[1]) ? 1 : 0;
                const int z1 = (bb.hi[2] >= mid[2]) ? 1 : 0;
                for (int zz = z0; zz <= z1; ++zz)
                    for (int yy = y0; yy <= y1; ++yy)
                        for (int xx = x0; xx <= x1; ++xx) {
                            const int idx = xx | (yy << 1) | (zz << 2);
                            if (active_mask & (1u << idx)) child[idx].src_tris.push_back(ref);
                        }
            }
        }

        for (int t = 0; t < 8; ++t) {
            stack.push_back(std::move(child[t]));
        }
    }

    std::sort(leaves.begin(), leaves.end(),
              [](const FilteredLeaf& a, const FilteredLeaf& b) { return a.cell < b.cell; });
    return leaves;
}

/// 葉の添字を**最大深度の解像度**に正規化する（`SPEC-phase1.md` §5.4 の局所性）。
///
/// 深さが混ざると添字がそのままでは比べられません。最大深度の格子に写して比べます。
/// **固定深度モードでは恒等写像**なので、Phase 1 の数値がそのまま再現されます。
inline void normalized_index(const Cell& c, unsigned max_depth, std::uint32_t out[3]) noexcept {
    KRISITE_CHECK(c.depth <= max_depth, "normalized_index: 葉の深度が最大深度を超えている");
    const unsigned s = max_depth - c.depth;
    out[0] = c.i << s;
    out[1] = c.j << s;
    out[2] = c.k << s;
}

}  // namespace krisite::octree

#endif  // KRISITE_OCTREE_ADAPTIVE_HPP
