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
#include <cmath>
#include <cstring>
#include <deque>
#include <map>
#include <mutex>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <vector>
#if defined(KRISITE_DEBUG_SOUP)
#include <cstdio>
#endif

#include "krisite/csg/boolean.hpp"  // BoolOp / BoolOptions / BoolStats
#include "krisite/csg/interior.hpp"
#include "krisite/csg/patch_propagate.hpp"
#include "krisite/csg/polysoup.hpp"
#include "krisite/csg/raycast.hpp"
#include "krisite/geom/counters.hpp"
#include "krisite/gpu/gpu_backend.hpp"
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
        const int sg = geom::side(pl, m.vertices[t[v]]);
        if (sg == 0) return true;  // 平面上の頂点がある = 触れている
        if (acc == 0) {
            acc = sg;
        } else if (acc != sg) {
            return true;  // またいでいる
        }
    }
    return false;
}

/// 事前計算した倍精度平面係数を用いた tri_touches_plane の高速版（不確定時は厳密 side へ）。
inline bool tri_touches_plane_fast(const geom::PlaneD& pl, double da, double db, double dc,
                                   double dd, const mesh::TriMesh& m, const mesh::Tri& t) noexcept {
    int acc = 0;
    for (int v = 0; v < 3; ++v) {
        const geom::IPoint& p = m.vertices[t[v]];
        const double p0 = da * static_cast<double>(p.x);
        const double p1 = db * static_cast<double>(p.y);
        const double p2 = dc * static_cast<double>(p.z);
        const double sum = (p0 + p1) + (p2 + dd);
        const double mag = (std::fabs(p0) + std::fabs(p1)) + (std::fabs(p2) + std::fabs(dd));
        int sg;
        if (std::isfinite(mag) && std::fabs(sum) > geom::detail::kFpFilterEps * mag) {
            sg = (sum > 0.0) ? 1 : -1;
        } else {
            sg = geom::side(pl, p);
        }
        if (sg == 0) return true;
        if (acc == 0) {
            acc = sg;
        } else if (acc != sg) {
            return true;
        }
    }
    return false;
}

// ---- CutPiece: 局所 BSP / 共平面揃えの切断ループ内でのみ使う頂点キャッシュ + 保守的倍精度箱 ----
inline constexpr double kCutFpEps = 128.0 * 1.1102230246251565e-16;

struct CutVert {
    const geom::HPointD* ptr = nullptr;
    PlaneId pa = kNoPlane, pb = kNoPlane, pc = kNoPlane;
    double x = 0.0, y = 0.0, z = 0.0;
    double ex = 0.0, ey = 0.0, ez = 0.0;
    bool finite = false;
};

inline const geom::HPointD* resolve_cut_vert(CutVert& cv, const PlaneTable& table,
                                             PointCache* cache,
                                             std::deque<geom::HPointD>& local_verts) {
    if (cv.ptr != nullptr) return cv.ptr;
    if (cache != nullptr) {
        cv.ptr = &cache->get(table, cv.pa, cv.pb, cv.pc);
    } else {
        std::array<PlaneId, 3> k{cv.pa, cv.pb, cv.pc};
        std::sort(k.begin(), k.end());
        local_verts.push_back(geom::intersect3(table.at(k[0]), table.at(k[1]), table.at(k[2])));
        cv.ptr = &local_verts.back();
    }
    return cv.ptr;
}

inline CutVert make_cut_vert(const PlaneTable& table, PlaneId a, PlaneId b, PlaneId c,
                             PointCache* cache, std::deque<geom::HPointD>& local_verts) {
    CutVert cv;
    cv.pa = a;
    cv.pb = b;
    cv.pc = c;
    // まず倍精度 Cramer + 厳密パーマネント誤差上界で近似構成（99% で exact intersect3 不要）
    const geom::detail::ApproxVertErr av = geom::detail::intersect3_approx(
        geom::detail::make_plane_approx(table.at(a)), geom::detail::make_plane_approx(table.at(b)),
        geom::detail::make_plane_approx(table.at(c)));
    if (av.ok) {
        cv.x = av.x;
        cv.y = av.y;
        cv.z = av.z;
        cv.ex = av.ex;
        cv.ey = av.ey;
        cv.ez = av.ez;
        cv.finite = true;
        return cv;
    }
    // 条件数超過時のみ厳密 intersect3 にフォールバック
    const geom::HPointD* hp = resolve_cut_vert(cv, table, cache, local_verts);
    const double dx = geom::detail::to_double_approx(hp->x);
    const double dy = geom::detail::to_double_approx(hp->y);
    const double dz = geom::detail::to_double_approx(hp->z);
    const double dw = geom::detail::to_double_approx(hp->w);
    if (std::isfinite(dx) && std::isfinite(dy) && std::isfinite(dz) && std::isfinite(dw) &&
        dw != 0.0) {
        const double inv_w = 1.0 / dw;
        const double vx = dx * inv_w;
        const double vy = dy * inv_w;
        const double vz = dz * inv_w;
        if (std::isfinite(vx) && std::isfinite(vy) && std::isfinite(vz)) {
            cv.x = vx;
            cv.y = vy;
            cv.z = vz;
            cv.ex = 0.0;
            cv.ey = 0.0;
            cv.ez = 0.0;
            cv.finite = true;
        }
    }
    return cv;
}

struct SmallCutVerts {
    static constexpr std::size_t kInline = 8;
    CutVert inline_buf[kInline];
    std::vector<CutVert> heap;
    std::size_t sz = 0;

    void resize(std::size_t n) {
        sz = n;
        if (n > kInline) {
            heap.resize(n);
        } else {
            heap.clear();
        }
    }
    std::size_t size() const noexcept { return sz; }
    bool empty() const noexcept { return sz == 0; }
    CutVert* data() noexcept { return (sz <= kInline) ? inline_buf : heap.data(); }
    const CutVert* data() const noexcept { return (sz <= kInline) ? inline_buf : heap.data(); }
    CutVert& operator[](std::size_t i) noexcept { return data()[i]; }
    const CutVert& operator[](std::size_t i) const noexcept { return data()[i]; }
};

struct CutPiece {
    Fragment frag;
    SmallCutVerts verts;
    double lo[3] = {0.0, 0.0, 0.0};
    double hi[3] = {0.0, 0.0, 0.0};
    double ax_max[3] = {0.0, 0.0, 0.0};
    bool bb_valid = false;

    void recompute_bb() noexcept {
        const std::size_t n = verts.size();
        if (n == 0) {
            bb_valid = false;
            return;
        }
        const CutVert* const vd = verts.data();
        bool ok = vd[0].finite;
        lo[0] = vd[0].x - vd[0].ex;
        hi[0] = vd[0].x + vd[0].ex;
        lo[1] = vd[0].y - vd[0].ey;
        hi[1] = vd[0].y + vd[0].ey;
        lo[2] = vd[0].z - vd[0].ez;
        hi[2] = vd[0].z + vd[0].ez;
        for (std::size_t i = 1; i < n && ok; ++i) {
            if (!vd[i].finite) {
                ok = false;
                break;
            }
            const double lx = vd[i].x - vd[i].ex, hx = vd[i].x + vd[i].ex;
            const double ly = vd[i].y - vd[i].ey, hy = vd[i].y + vd[i].ey;
            const double lz = vd[i].z - vd[i].ez, hz = vd[i].z + vd[i].ez;
            if (lx < lo[0]) lo[0] = lx;
            if (hx > hi[0]) hi[0] = hx;
            if (ly < lo[1]) lo[1] = ly;
            if (hy > hi[1]) hi[1] = hy;
            if (lz < lo[2]) lo[2] = lz;
            if (hz > hi[2]) hi[2] = hz;
        }
        bb_valid = ok;
        if (ok) {
            for (int k = 0; k < 3; ++k) {
                ax_max[k] = std::max(std::fabs(lo[k]), std::fabs(hi[k]));
            }
        }
    }
};

/// 平面 (qa,qb,qc,qd) が保守的 AABB (lo, hi, ax_max) から厳密に片側へ外れているか。
/// 親断片の初期箱で外れていれば、その子断片集合のどれとも交わらない（厳密に安全）。
inline bool plane_misses_cut_bb(double qa, double qb, double qc, double qd, const double lo[3],
                                const double hi[3], const double ax_max[3]) noexcept {
    const double mbox = (std::fabs(qa) * ax_max[0] + std::fabs(qb) * ax_max[1]) +
                        (std::fabs(qc) * ax_max[2] + std::fabs(qd));
    if (!std::isfinite(mbox)) return false;
    const double tol = kCutFpEps * mbox;
    const double pmin0 = (qa >= 0.0) ? lo[0] : hi[0];
    const double pmin1 = (qb >= 0.0) ? lo[1] : hi[1];
    const double pmin2 = (qc >= 0.0) ? lo[2] : hi[2];
    const double smin = (qa * pmin0 + qb * pmin1) + (qc * pmin2 + qd);
    if (smin > tol) return true;
    const double pmax0 = (qa >= 0.0) ? hi[0] : lo[0];
    const double pmax1 = (qb >= 0.0) ? hi[1] : lo[1];
    const double pmax2 = (qc >= 0.0) ? hi[2] : lo[2];
    const double smax = (qa * pmax0 + qb * pmax1) + (qc * pmax2 + qd);
    return smax < -tol;
}

inline CutPiece init_cut_piece(const PlaneTable& table, Fragment&& f, PointCache* cache,
                               std::deque<geom::HPointD>& local_verts) {
    CutPiece cp;
    cp.frag = std::move(f);
    const std::size_t n = cp.frag.edge.size();
    cp.verts.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        cp.verts[i] = make_cut_vert(table, cp.frag.support, cp.frag.edge[(i + n - 1) % n],
                                    cp.frag.edge[i], cache, local_verts);
    }
    cp.recompute_bb();
    return cp;
}

inline void split_cut_piece_into(const PlaneTable& table, CutPiece&& p, PlaneId q,
                                 const geom::PlaneD& qp, double qa, double qb, double qc, double qd,
                                 PointCache* cache, std::deque<geom::HPointD>& local_verts,
                                 std::vector<CutPiece>& out) {
    if (q == p.frag.support) {
        out.push_back(std::move(p));
        return;
    }
    if (p.bb_valid) {
        const double mbox = (std::fabs(qa) * p.ax_max[0] + std::fabs(qb) * p.ax_max[1]) +
                            (std::fabs(qc) * p.ax_max[2] + std::fabs(qd));
        if (std::isfinite(mbox)) {
            const double tol = kCutFpEps * mbox;
            const double pmin0 = (qa >= 0.0) ? p.lo[0] : p.hi[0];
            const double pmin1 = (qb >= 0.0) ? p.lo[1] : p.hi[1];
            const double pmin2 = (qc >= 0.0) ? p.lo[2] : p.hi[2];
            const double smin = (qa * pmin0 + qb * pmin1) + (qc * pmin2 + qd);
            if (smin > tol) {
                out.push_back(std::move(p));
                return;
            }
            const double pmax0 = (qa >= 0.0) ? p.hi[0] : p.lo[0];
            const double pmax1 = (qb >= 0.0) ? p.hi[1] : p.lo[1];
            const double pmax2 = (qc >= 0.0) ? p.hi[2] : p.lo[2];
            const double smax = (qa * pmax0 + qb * pmax1) + (qc * pmax2 + qd);
            if (smax < -tol) {
                out.push_back(std::move(p));
                return;
            }
        }
    }
    const std::size_t n = p.frag.edge.size();
    Scratch<int> s_buf;
    int* const s = s_buf.get(n);
    bool any_pos = false, any_neg = false;
    const double aqa = std::fabs(qa), aqb = std::fabs(qb), aqc = std::fabs(qc), aqd = std::fabs(qd);
    for (std::size_t i = 0; i < n; ++i) {
        CutVert& cv = p.verts[i];
        int si;
        if (cv.finite) {
            const double a0 = qa * cv.x;
            const double a1 = qb * cv.y;
            const double a2 = qc * cv.z;
            const double sum = (a0 + a1) + (a2 + qd);
            const double mag = (std::fabs(a0) + std::fabs(a1)) + (std::fabs(a2) + aqd);
            const double err = (aqa * cv.ex + aqb * cv.ey) + aqc * cv.ez;
            const double tol = kCutFpEps * mag + err;
            if (std::isfinite(tol) && std::fabs(sum) > tol) {
                si = (sum > 0.0) ? 1 : -1;
            } else {
                si = geom::side(qp, *resolve_cut_vert(cv, table, cache, local_verts));
            }
        } else {
            si = geom::side(qp, *resolve_cut_vert(cv, table, cache, local_verts));
        }
        s[i] = si;
        if (si > 0) any_pos = true;
        if (si < 0) any_neg = true;
    }
    if (!any_neg || !any_pos) {
        out.push_back(std::move(p));
        return;
    }

    Scratch<char> keep_buf;
    char* const keep = keep_buf.get(n);
    for (int k : {+1, -1}) {
        for (std::size_t i = 0; i < n; ++i) {
            const int a = s[i] * k, b = s[(i + 1) % n] * k;
            keep[i] = (a > 0 || b > 0) ? 1 : 0;
        }
        std::size_t exit_edge = n;
        for (std::size_t i = 0; i < n; ++i) {
            if (s[i] * k > 0 && s[(i + 1) % n] * k <= 0) {
                exit_edge = i;
                break;
            }
        }
        if (exit_edge == n) continue;
        std::size_t start = n;
        for (std::size_t j = 1; j <= n; ++j) {
            const std::size_t i = (exit_edge + j) % n;
            if (keep[i]) {
                start = i;
                break;
            }
        }
        if (start == n) continue;
        std::size_t kept = 0;
        for (std::size_t j = 0; j < n; ++j) {
            if (!keep[(start + j) % n]) break;
            ++kept;
        }
        if (kept + 1 < 3) continue;

        CutPiece piece;
        piece.frag.support = p.frag.support;
        piece.frag.flipped = p.frag.flipped;
        piece.frag.owner = p.frag.owner;
        piece.frag.edge.reserve(kept + 1);
        for (std::size_t j = 0; j < kept; ++j) {
            piece.frag.edge.push_back(p.frag.edge[(start + j) % n]);
        }
        piece.frag.edge.push_back(q);

        piece.verts.resize(kept + 1);
        piece.verts[0] =
            make_cut_vert(table, piece.frag.support, q, piece.frag.edge[0], cache, local_verts);
        for (std::size_t j = 1; j < kept; ++j) {
            piece.verts[j] = p.verts[(start + j) % n];
        }
        piece.verts[kept] = make_cut_vert(table, piece.frag.support, piece.frag.edge[kept - 1], q,
                                          cache, local_verts);
        piece.recompute_bb();
        out.push_back(std::move(piece));
    }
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
inline PolySoup boolean(const PolySoup& X, const PolySoup& Y, BoolOp op,
                        const BoolOptions& opt = {}, BoolStats* stats = nullptr) {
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
    out.tag_exact.assign(out.sources.size(), 0);
    for (std::size_t i = 0; i < X.sources.size() && i < X.tag_exact.size(); ++i)
        out.tag_exact[i] = X.tag_exact[i];
    for (std::size_t i = 0; i < Y.sources.size() && i < Y.tag_exact.size(); ++i)
        out.tag_exact[X.sources.size() + i] = Y.tag_exact[i];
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

    std::vector<Fragment> frags;
    std::vector<octree::Cell> frag_cell;
    std::vector<std::uint32_t> frag_src, frag_tag;
    std::vector<std::uint16_t> frag_tid;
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
        unsigned producer_tid = 0;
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
        std::vector<std::array<PlaneId, 3>> lkeys;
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
    const bool gpu_leaf_stitch = stitch_par && opt.use_gpu && gpu::available() &&
                                 (leaves.size() >= 16 || polys.size() >= 512);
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

    std::vector<std::size_t> active_order;
    active_order.reserve(leaves.size());
    std::size_t pre_empty_cells = 0;
    for (std::size_t li = 0; li < leaves.size(); ++li) {
        if (filtered_leaves[li].poly_ids.empty()) {
            ++pre_empty_cells;
            leaf_out[li].empty_cell = true;
        } else {
            active_order.push_back(li);
        }
    }
    if (nthreads > 1 && active_order.size() > 1) {
        std::sort(active_order.begin(), active_order.end(), [&](std::size_t a, std::size_t b) {
            const std::size_t wa =
                filtered_leaves[a].poly_ids.size() * (filtered_leaves[a].src_tris.size() + 1);
            const std::size_t wb =
                filtered_leaves[b].poly_ids.size() * (filtered_leaves[b].src_tris.size() + 1);
            if (wa != wb) return wa > wb;
            return a < b;
        });
    }
    st.empty_cells += pre_empty_cells;

    const bool gpu_arrange_en =
        opt.use_gpu && gpu::available() && opt.local_bsp && !opt.split_legacy && !kCutbitsBuild &&
        opt.leaf_cull_out == nullptr && (active_order.size() >= 16 || polys.size() >= 512);

    if (gpu_arrange_en) {
        struct GpuLeafPrep {
            bool dropped = false;
            std::vector<std::int32_t> forced;
            std::vector<char> forced_known;
            std::vector<std::uint32_t> here;
            std::vector<gpu::GpuArrangeTask> tasks;
            std::vector<std::uint32_t> init_edges;
            std::vector<gpu::GpuCutEntry> cut_entries;
            std::vector<gpu::GpuTriAabb> cut_tri_boxes;
            std::size_t task_base = 0;
        };
        std::vector<GpuLeafPrep> leaf_prep(leaves.size());

        // ---- Pass 1: 並列で各葉の early-out・切断集合・GPU タスクを構築 ----
        pool.run(active_order.size(), [&](std::size_t ai, unsigned tid) {
            const std::size_t li = active_order[ai];
            const octree::Cell& cell = leaves[li];
            LeafOut& outl = leaf_out[li];
            outl.producer_tid = tid;
            BoolStats& st_l = tl_stats[tid];
            auto& prep = leaf_prep[li];

            const auto& fl = filtered_leaves[li];
            const octree::CellBox cbox = octree::box_of(cell);
            const auto& pre_polys = fl.poly_ids;
            std::vector<std::uint32_t> here;
            here.reserve(pre_polys.size());
            for (std::uint32_t i : pre_polys) {
                if (opt.exact_assign) {
                    const geom::PlaneD& pl = out.table.at(polys[i].frag.support);
                    if (!geom::is_degenerate(pl) &&
                        !geom::plane_crosses_box(pl, cbox.lo, cbox.hi)) {
                        ++st_l.assign_rejected_plane;
                        continue;
                    }
                }
                here.push_back(i);
            }
            st_l.leaf_poly_sq += here.size() * here.size();
            st_l.leaf_poly_total += here.size();
            if (here.empty()) {
                ++st_l.empty_cells;
                outl.empty_cell = true;
                prep.dropped = true;
                return;
            }
            const auto& leaf_tris = fl.src_tris;

            std::vector<std::size_t> count(n_src, 0);
            struct TriPlaneRef {
                PlaneId pid;
                std::uint32_t src;
                std::uint32_t tri;
            };
            std::vector<TriPlaneRef> flat_tp;
            flat_tp.reserve(leaf_tris.size());
            for (const auto& sr : leaf_tris) {
                ++count[sr.first];
                const PlaneId pid = tri_plane[sr.first][sr.second];
                if (pid != kNoPlane) {
                    flat_tp.push_back(TriPlaneRef{pid, sr.first, sr.second});
                }
            }
            std::sort(flat_tp.begin(), flat_tp.end(),
                      [](const TriPlaneRef& a, const TriPlaneRef& b) {
                          if (a.pid != b.pid) return a.pid < b.pid;
                          if (a.src != b.src) return a.src < b.src;
                          return a.tri < b.tri;
                      });
            struct PlaneGroup {
                PlaneId pid;
                std::uint32_t begin;
                std::uint32_t end;
            };
            std::vector<PlaneGroup> cell_tri_groups;
            std::vector<octree::Aabb> cell_group_aabb;
            struct GroupFast {
                double a, b, c, d, aa, ab, ac, ad;
                double lo[3], hi[3], ax_max[3];
            };
            std::vector<GroupFast> cell_group_fast;
            for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(flat_tp.size());) {
                const PlaneId pid = flat_tp[i].pid;
                std::uint32_t j = i + 1;
                while (j < static_cast<std::uint32_t>(flat_tp.size()) && flat_tp[j].pid == pid) ++j;
                cell_tri_groups.push_back(PlaneGroup{pid, i, j});
                octree::Aabb gb = src_aabb[flat_tp[i].src][flat_tp[i].tri];
                for (std::uint32_t k = i + 1; k < j; ++k) {
                    const octree::Aabb& tb = src_aabb[flat_tp[k].src][flat_tp[k].tri];
                    for (int ax = 0; ax < 3; ++ax) {
                        gb.lo[ax] = std::min(gb.lo[ax], tb.lo[ax]);
                        gb.hi[ax] = std::max(gb.hi[ax], tb.hi[ax]);
                    }
                }
                cell_group_aabb.push_back(gb);
                const geom::PlaneD& qp = out.table.at(pid);
                GroupFast gf{};
                gf.a = geom::detail::to_double_approx(qp.a);
                gf.b = geom::detail::to_double_approx(qp.b);
                gf.c = geom::detail::to_double_approx(qp.c);
                gf.d = geom::detail::to_double_approx(qp.d);
                gf.aa = std::fabs(gf.a);
                gf.ab = std::fabs(gf.b);
                gf.ac = std::fabs(gf.c);
                gf.ad = std::fabs(gf.d);
                for (int ax = 0; ax < 3; ++ax) {
                    gf.lo[ax] = static_cast<double>(gb.lo[ax]);
                    gf.hi[ax] = static_cast<double>(gb.hi[ax]);
                    gf.ax_max[ax] = std::max(std::fabs(gf.lo[ax]), std::fabs(gf.hi[ax]));
                }
                cell_group_fast.push_back(gf);
                i = j;
            }

            std::size_t n_present = 0;
            std::size_t in_leaf = 0;
            for (std::size_t i = 0; i < n_src; ++i) {
                if (count[i] > 0) {
                    ++n_present;
                    in_leaf += count[i];
                }
            }
            const bool single_src_cell = (n_present == 1);
            if (in_leaf > 0) {
                st_l.leaf_input_total += in_leaf;
                st_l.leaf_input_sq += in_leaf * in_leaf;
                ++st_l.leaf_nonempty;
                st_l.leaf_input_max = std::max(st_l.leaf_input_max, in_leaf);
                if (single_src_cell) {
                    ++st_l.leaf_single_src;
                    st_l.leaf_single_src_input_max =
                        std::max(st_l.leaf_single_src_input_max, in_leaf);
                } else {
                    st_l.leaf_both_input_max = std::max(st_l.leaf_both_input_max, in_leaf);
                }
            }

            prep.forced.assign(n_src, 0);
            prep.forced_known.assign(n_src, 0);
            if (opt.early_out) {
                const geom::IPoint corner{static_cast<std::int32_t>(cbox.lo[0]),
                                          static_cast<std::int32_t>(cbox.lo[1]),
                                          static_cast<std::int32_t>(cbox.lo[2])};
                bool any = false;
                for (std::size_t i = 0; i < n_src; ++i) {
                    if (count[i] > 0) continue;
                    int wo = 0, cf = 0, cb = 0;
                    winding_split(out.sources[i], geom::to_homogeneous(corner),
                                  out.table.at(all_split.empty() ? PlaneId{0} : all_split.front()),
                                  &wo, &cf, &cb, ray_support(i, &st_l.ray_tri_tests));
                    prep.forced[i] = wo;
                    prep.forced_known[i] = 1;
                    if (wo < 0) ++st_l.early_out_negative;
                    ++st_l.early_out_raycasts;
                    any = true;
                }
                if (any) ++st_l.early_out_cells;
            }
            bool eo_const_here = false;
            {
                bool any_known = false;
                for (std::size_t i = 0; i < n_src; ++i) {
                    if (prep.forced_known[i] != 0) any_known = true;
                }
                if (any_known) {
                    ++st_l.eo_forced_leaves;
                    const int abs_v = out.indicator.eval_abstract(prep.forced, prep.forced_known);
                    if (abs_v != Indicator::kAbsUnknown) {
                        eo_const_here = true;
                        ++st_l.eo_const_leaves;
                    }
                }
            }
            if (eo_const_here && opt.early_out_reachability) {
                ++st_l.eo_dropped_leaves;
                ++st_l.empty_cells;
                outl.empty_cell = true;
                prep.dropped = true;
                return;
            }

            struct CutEntry {
                PlaneId pid;
                std::uint32_t grp_idx;
            };
            // skip_mode >= 1 では fbox ∩ gbox == ∅ の群は直後に必ず棄却されるため、
            // 支持平面 sup に属する全多角形の fbox 合併 sup_aabb と X 区間索引で O(G^2) を削減
            struct GrpX {
                std::int64_t lo0, hi0, max_hi0;
                std::uint32_t gi;
            };
            std::vector<GrpX> grp_x;
            std::unordered_map<PlaneId, octree::Aabb> sup_aabb;
            const bool use_sup_x = (skip_mode >= 1) && (cell_tri_groups.size() >= 16);
            if (use_sup_x) {
                grp_x.resize(cell_tri_groups.size());
                for (std::uint32_t gi = 0; gi < static_cast<std::uint32_t>(cell_tri_groups.size());
                     ++gi) {
                    const octree::Aabb& gb = cell_group_aabb[gi];
                    grp_x[gi] = GrpX{gb.lo[0], gb.hi[0], gb.hi[0], gi};
                }
                std::sort(grp_x.begin(), grp_x.end(),
                          [](const GrpX& a, const GrpX& b) { return a.lo0 < b.lo0; });
                std::int64_t run_hi = grp_x[0].hi0;
                for (auto& gx : grp_x) {
                    if (gx.hi0 > run_hi) run_hi = gx.hi0;
                    gx.max_hi0 = run_hi;
                }
                sup_aabb.reserve(here.size());
                for (std::size_t idx : here) {
                    const PlaneId spid = polys[idx].frag.support;
                    const octree::Aabb& pa = polys[idx].aabb;
                    octree::Aabb fb;
                    for (int ax = 0; ax < 3; ++ax) {
                        fb.lo[ax] = std::max(pa.lo[ax], cbox.lo[ax]);
                        fb.hi[ax] = std::min(pa.hi[ax], cbox.hi[ax]);
                    }
                    auto it = sup_aabb.find(spid);
                    if (it == sup_aabb.end()) {
                        sup_aabb.emplace(spid, fb);
                    } else {
                        for (int ax = 0; ax < 3; ++ax) {
                            if (fb.lo[ax] < it->second.lo[ax]) it->second.lo[ax] = fb.lo[ax];
                            if (fb.hi[ax] > it->second.hi[ax]) it->second.hi[ax] = fb.hi[ax];
                        }
                    }
                }
            }
            std::unordered_map<PlaneId, std::vector<CutEntry>> cuts_memo;
            auto cuts_for = [&](PlaneId sup) -> const std::vector<CutEntry>& {
                const auto it = cuts_memo.find(sup);
                if (it != cuts_memo.end()) return it->second;
                const geom::PlaneD& sp = out.table.at(sup);
                const double da = geom::detail::to_double_approx(sp.a);
                const double db = geom::detail::to_double_approx(sp.b);
                const double dc = geom::detail::to_double_approx(sp.c);
                const double dd = geom::detail::to_double_approx(sp.d);
                const double ada = std::fabs(da), adb = std::fabs(db), adc = std::fabs(dc),
                             add = std::fabs(dd);
                std::vector<CutEntry> cs;
                auto test_gi = [&](std::uint32_t gi) {
                    const auto& grp = cell_tri_groups[gi];
                    if (grp.pid == sup) return;
                    const GroupFast& gf = cell_group_fast[gi];
                    const double mbox =
                        (ada * gf.ax_max[0] + adb * gf.ax_max[1]) + (adc * gf.ax_max[2] + add);
                    bool box_disjoint = false;
                    if (std::isfinite(mbox)) {
                        const double tol = geom::detail::kFpFilterEps * mbox;
                        const double pmin0 = (da >= 0.0) ? gf.lo[0] : gf.hi[0];
                        const double pmin1 = (db >= 0.0) ? gf.lo[1] : gf.hi[1];
                        const double pmin2 = (dc >= 0.0) ? gf.lo[2] : gf.hi[2];
                        const double smin = (da * pmin0 + db * pmin1) + (dc * pmin2 + dd);
                        if (smin > tol) {
                            box_disjoint = true;
                        } else {
                            const double pmax0 = (da >= 0.0) ? gf.hi[0] : gf.lo[0];
                            const double pmax1 = (db >= 0.0) ? gf.hi[1] : gf.lo[1];
                            const double pmax2 = (dc >= 0.0) ? gf.hi[2] : gf.lo[2];
                            const double smax = (da * pmax0 + db * pmax1) + (dc * pmax2 + dd);
                            if (smax < -tol) box_disjoint = true;
                        }
                    }
                    bool touch = false;
                    if (!box_disjoint) {
                        for (std::uint32_t k = grp.begin; k < grp.end; ++k) {
                            const auto& ref = flat_tp[k];
                            const mesh::TriMesh& m = out.sources[ref.src];
                            if (detail::tri_touches_plane_fast(sp, da, db, dc, dd, m,
                                                               m.triangles[ref.tri])) {
                                touch = true;
                                break;
                            }
                        }
                    }
                    if (touch) cs.push_back(CutEntry{grp.pid, gi});
                };
                if (use_sup_x) {
                    const octree::Aabb& sa = sup_aabb.at(sup);
                    auto first = std::lower_bound(
                        grp_x.begin(), grp_x.end(), sa.lo[0],
                        [](const GrpX& gx, std::int64_t val) { return gx.max_hi0 < val; });
                    for (auto git = first; git != grp_x.end() && git->lo0 <= sa.hi[0]; ++git) {
                        if (git->hi0 < sa.lo[0]) continue;
                        const octree::Aabb& gb = cell_group_aabb[git->gi];
                        if (gb.lo[1] > sa.hi[1] || gb.hi[1] < sa.lo[1] || gb.lo[2] > sa.hi[2] ||
                            gb.hi[2] < sa.lo[2]) {
                            continue;
                        }
                        test_gi(git->gi);
                    }
                    std::sort(cs.begin(), cs.end(), [](const CutEntry& a, const CutEntry& b) {
                        return a.grp_idx < b.grp_idx;
                    });
                } else {
                    for (std::uint32_t gi = 0;
                         gi < static_cast<std::uint32_t>(cell_tri_groups.size()); ++gi) {
                        test_gi(gi);
                    }
                }
                return cuts_memo.emplace(sup, std::move(cs)).first->second;
            };

            const std::vector<CellPlane>& cps = cell_planes_of[li];
            prep.here = here;
            prep.tasks.reserve(here.size());
            prep.init_edges.reserve(here.size() * 4);
            for (std::size_t idx : here) {
                const Fragment& f = polys[idx].frag;
                const octree::Aabb& paabb = polys[idx].aabb;
                gpu::GpuArrangeTask tk{};
                tk.support = f.support;
                tk.init_edge_begin = static_cast<std::uint32_t>(prep.init_edges.size());
                tk.init_edge_count =
                    static_cast<std::uint8_t>(std::min<std::size_t>(f.edge.size(), 255));
                for (PlaneId ep : f.edge) prep.init_edges.push_back(ep);

                std::uint8_t cpc = 0;
                std::uint8_t kmask = 0;
                for (std::size_t ci = 0; ci < cps.size() && cpc < 6; ++ci) {
                    const CellPlane& cp = cps[ci];
                    if (cp.id == f.support) continue;
                    if (cps.size() == 6) {
                        const int ax = static_cast<int>(ci >> 1);
                        if ((ci & 1u) == 0u) {
                            if (paabb.lo[ax] >= cbox.lo[ax] && paabb.hi[ax] > cbox.lo[ax]) continue;
                        } else {
                            if (paabb.hi[ax] <= cbox.hi[ax] && paabb.lo[ax] < cbox.hi[ax]) continue;
                        }
                    }
                    tk.cp_id[cpc] = cp.id;
                    if (cp.keep > 0) kmask |= static_cast<std::uint8_t>(1u << cpc);
                    ++cpc;
                }
                tk.cp_count = cpc;
                tk.cp_keep_mask = kmask;

                const bool nsi_skip = single_src_cell && polys[idx].src < out.nsi.size() &&
                                      (out.nsi[polys[idx].src] != 0);
                tk.cut_begin = static_cast<std::uint32_t>(prep.cut_entries.size());
                if (!nsi_skip) {
                    octree::Aabb fbox;
                    for (int ax = 0; ax < 3; ++ax) {
                        fbox.lo[ax] = std::max(paabb.lo[ax], cbox.lo[ax]);
                        fbox.hi[ax] = std::min(paabb.hi[ax], cbox.hi[ax]);
                    }
                    const auto& lcuts = cuts_for(f.support);
                    for (const CutEntry& ce : lcuts) {
                        std::uint32_t tb_b = static_cast<std::uint32_t>(prep.cut_tri_boxes.size());
                        std::uint32_t tb_e = tb_b;
                        if (skip_mode >= 1) {
                            const octree::Aabb& gbox = cell_group_aabb[ce.grp_idx];
                            if (fbox.lo[0] > gbox.hi[0] || gbox.lo[0] > fbox.hi[0] ||
                                fbox.lo[1] > gbox.hi[1] || gbox.lo[1] > fbox.hi[1] ||
                                fbox.lo[2] > gbox.hi[2] || gbox.lo[2] > fbox.hi[2]) {
                                continue;
                            }
                            bool touches = false;
                            const auto& grp = cell_tri_groups[ce.grp_idx];
                            for (std::uint32_t k = grp.begin; k < grp.end; ++k) {
                                const auto& ref = flat_tp[k];
                                const octree::Aabb& tb = src_aabb[ref.src][ref.tri];
                                if (!(fbox.lo[0] > tb.hi[0] || tb.lo[0] > fbox.hi[0] ||
                                      fbox.lo[1] > tb.hi[1] || tb.lo[1] > fbox.hi[1] ||
                                      fbox.lo[2] > tb.hi[2] || tb.lo[2] > fbox.hi[2])) {
                                    touches = true;
                                    if (skip_mode >= 2) {
                                        prep.cut_tri_boxes.push_back(
                                            gpu::GpuTriAabb{{static_cast<std::int32_t>(tb.lo[0]),
                                                             static_cast<std::int32_t>(tb.lo[1]),
                                                             static_cast<std::int32_t>(tb.lo[2])},
                                                            {static_cast<std::int32_t>(tb.hi[0]),
                                                             static_cast<std::int32_t>(tb.hi[1]),
                                                             static_cast<std::int32_t>(tb.hi[2])}});
                                    } else {
                                        break;
                                    }
                                }
                            }
                            if (!touches) continue;
                            tb_e = static_cast<std::uint32_t>(prep.cut_tri_boxes.size());
                        }
                        prep.cut_entries.push_back(gpu::GpuCutEntry{ce.pid, tb_b, tb_e});
                    }
                }
                tk.cut_end = static_cast<std::uint32_t>(prep.cut_entries.size());
                prep.tasks.push_back(tk);
            }
        });

        // ---- 単一 GPU カーネル起動（全葉・全ポリゴンの clip + cut）----
        std::size_t tot_tasks = 0, tot_ie = 0, tot_ce = 0, tot_tb = 0;
        for (std::size_t li : active_order) {
            if (leaf_prep[li].dropped) continue;
            leaf_prep[li].task_base = tot_tasks;
            tot_tasks += leaf_prep[li].tasks.size();
            tot_ie += leaf_prep[li].init_edges.size();
            tot_ce += leaf_prep[li].cut_entries.size();
            tot_tb += leaf_prep[li].cut_tri_boxes.size();
        }
        std::vector<gpu::GpuArrangeTask> all_tasks(tot_tasks);
        std::vector<std::uint32_t> all_ie(tot_ie);
        std::vector<gpu::GpuCutEntry> all_ce(tot_ce);
        std::vector<gpu::GpuTriAabb> all_tb(tot_tb);
        std::size_t ie_off = 0, ce_off = 0, tb_off = 0;
        for (std::size_t li : active_order) {
            auto& pr = leaf_prep[li];
            if (pr.dropped || pr.tasks.empty()) continue;
            if (!pr.init_edges.empty()) {
                std::memcpy(all_ie.data() + ie_off, pr.init_edges.data(),
                            pr.init_edges.size() * sizeof(std::uint32_t));
            }
            if (!pr.cut_tri_boxes.empty()) {
                std::memcpy(all_tb.data() + tb_off, pr.cut_tri_boxes.data(),
                            pr.cut_tri_boxes.size() * sizeof(gpu::GpuTriAabb));
            }
            for (std::size_t k = 0; k < pr.cut_entries.size(); ++k) {
                auto ce = pr.cut_entries[k];
                ce.tb_begin += static_cast<std::uint32_t>(tb_off);
                ce.tb_end += static_cast<std::uint32_t>(tb_off);
                all_ce[ce_off + k] = ce;
            }
            for (std::size_t k = 0; k < pr.tasks.size(); ++k) {
                auto tk = pr.tasks[k];
                tk.init_edge_begin += static_cast<std::uint32_t>(ie_off);
                tk.cut_begin += static_cast<std::uint32_t>(ce_off);
                tk.cut_end += static_cast<std::uint32_t>(ce_off);
                all_tasks[pr.task_base + k] = tk;
            }
            ie_off += pr.init_edges.size();
            ce_off += pr.cut_entries.size();
            tb_off += pr.cut_tri_boxes.size();
        }

        const std::uint32_t max_frags =
            static_cast<std::uint32_t>(std::max<std::size_t>(tot_tasks * 4, 4096));
        const std::uint32_t max_edges = max_frags * 5;
        std::vector<gpu::GpuArrangeTaskOut> gpu_tout(tot_tasks);
        std::vector<gpu::GpuArrangeFragOut> gpu_frags(max_frags);
        std::vector<std::uint32_t> gpu_edges(max_edges);
        gpu::GpuArrangeInput ain{
            out.table.data(), out.table.size(), all_tasks.data(), tot_tasks,     all_ie.data(),
            tot_ie,           all_ce.data(),    tot_ce,           all_tb.data(), tot_tb};
        gpu::GpuArrangeOutput aout{
            gpu_tout.data(), gpu_frags.data(), max_frags, gpu_edges.data(), max_edges, 0, 0,
            &gpu_frags,      &gpu_edges};
        const bool gpu_arr_ok = gpu::arrange_clip_cut(ain, &aout);

        // ---- Pass 2: GPU 結果回収（超過分は CPU 厳密フォールバック）+ 共平面揃え + lkeys ----
        pool.run(active_order.size(), [&](std::size_t ai, unsigned tid) {
            const std::size_t li = active_order[ai];
            auto& prep = leaf_prep[li];
            if (prep.dropped) return;
            LeafOut& outl = leaf_out[li];
            BoolStats& st_l = tl_stats[tid];
            PointCache* const cache_l = opt.cache_points ? &tl_cache[tid] : nullptr;
            const std::vector<CellPlane>& cps = cell_planes_of[li];
            const octree::CellBox cbox = octree::box_of(leaves[li]);

            std::vector<Fragment> local;
            std::vector<std::uint32_t> local_src, local_tag;
            std::vector<octree::Aabb> local_box;
            std::vector<char> local_uncut;
            local.reserve(prep.here.size() * 2);

            std::deque<geom::HPointD> local_verts_buf;
            std::vector<detail::CutPiece> cp_pieces_buf, cp_next_buf;

            for (std::size_t k = 0; k < prep.here.size(); ++k) {
                const std::size_t idx = prep.here[k];
                const std::size_t gt = prep.task_base + k;
                if (gpu_arr_ok && gpu_tout[gt].overflow == 0) {
                    const auto to = gpu_tout[gt];
                    if (to.frag_count == 0) continue;
                    const bool uncut_here = (to.frag_count == 1);
                    if (uncut_here) ++st_l.frags_uncut;
                    for (std::uint16_t fi = 0; fi < to.frag_count; ++fi) {
                        const auto fd = gpu_frags[to.frag_begin + fi];
                        Fragment f;
                        f.support = polys[idx].frag.support;
                        f.flipped = polys[idx].frag.flipped;
                        f.owner = polys[idx].frag.owner;
                        f.edge.assign(gpu_edges.begin() + fd.edge_begin,
                                      gpu_edges.begin() + fd.edge_begin + fd.edge_count);
                        local_uncut.push_back(uncut_here ? 1 : 0);
                        st_l.frag_edges_total += f.edge.size();
                        ++st_l.frag_edges_count;
                        st_l.frag_edges_max = std::max(st_l.frag_edges_max, f.edge.size());
                        local.push_back(std::move(f));
                        local_src.push_back(polys[idx].src);
                        local_tag.push_back(polys[idx].tag);
                        local_box.push_back(polys[idx].aabb);
                    }
                } else {
                    Fragment frag = polys[idx].frag;
                    const octree::Aabb& paabb = polys[idx].aabb;
                    bool alive = true;
                    for (std::size_t ci = 0; ci < cps.size(); ++ci) {
                        const CellPlane& cp = cps[ci];
                        if (cp.id == frag.support) continue;
                        if (cps.size() == 6) {
                            const int ax = static_cast<int>(ci >> 1);
                            if ((ci & 1u) == 0u) {
                                if (paabb.lo[ax] >= cbox.lo[ax] && paabb.hi[ax] > cbox.lo[ax])
                                    continue;
                            } else {
                                if (paabb.hi[ax] <= cbox.hi[ax] && paabb.lo[ax] < cbox.hi[ax])
                                    continue;
                            }
                        }
                        if (!clip_fragment(out.table, frag, cp.id, cp.keep, cache_l)) {
                            alive = false;
                            break;
                        }
                    }
                    if (!alive) continue;
                    const auto& tk = all_tasks[gt];
                    local_verts_buf.clear();
                    cp_pieces_buf.clear();
                    const Fragment frag_keep = frag;
                    bool fc_ready = false, have_fc = false;
                    std::int64_t fmin_ce[3] = {0, 0, 0}, fmax_fl[3] = {0, 0, 0};
                    cp_pieces_buf.push_back(detail::init_cut_piece(out.table, std::move(frag),
                                                                   cache_l, local_verts_buf));
                    for (std::uint32_t ci = tk.cut_begin; ci < tk.cut_end; ++ci) {
                        const auto ce = all_ce[ci];
                        if (ce.tb_begin < ce.tb_end) {
                            if (!fc_ready) {
                                fc_ready = true;
                                have_fc = true;
                                const std::size_t fn = vertex_count(frag_keep);
                                for (std::size_t vi = 0; vi < fn && have_fc; ++vi) {
                                    const geom::HPointD h =
                                        fragment_vertex(out.table, frag_keep, vi, cache_l);
                                    for (int ax = 0; ax < 3; ++ax) {
                                        std::int64_t fl = 0, cl = 0;
                                        if (!geom::axis_floor_ceil(h, static_cast<geom::Axis>(ax),
                                                                   fl, cl)) {
                                            have_fc = false;
                                            break;
                                        }
                                        if (vi == 0 || cl < fmin_ce[ax]) fmin_ce[ax] = cl;
                                        if (vi == 0 || fl > fmax_fl[ax]) fmax_fl[ax] = fl;
                                    }
                                }
                            }
                            bool touches = false;
                            for (std::uint32_t ti = ce.tb_begin; ti < ce.tb_end; ++ti) {
                                const auto tb = all_tb[ti];
                                bool outside;
                                if (have_fc) {
                                    outside = (fmax_fl[0] < tb.lo[0] || fmin_ce[0] > tb.hi[0] ||
                                               fmax_fl[1] < tb.lo[1] || fmin_ce[1] > tb.hi[1] ||
                                               fmax_fl[2] < tb.lo[2] || fmin_ce[2] > tb.hi[2]);
                                } else {
                                    octree::Aabb ob{{tb.lo[0], tb.lo[1], tb.lo[2]},
                                                    {tb.hi[0], tb.hi[1], tb.hi[2]}};
                                    outside = detail::fragment_outside_box(out.table, frag_keep, ob,
                                                                           cache_l);
                                }
                                if (!outside) {
                                    touches = true;
                                    break;
                                }
                            }
                            if (!touches) continue;
                        }
                        const PlaneId q = ce.pid;
                        const geom::PlaneD& qp = out.table.at(q);
                        const double qa = geom::detail::to_double_approx(qp.a);
                        const double qb = geom::detail::to_double_approx(qp.b);
                        const double qc = geom::detail::to_double_approx(qp.c);
                        const double qd = geom::detail::to_double_approx(qp.d);
                        cp_next_buf.clear();
                        cp_next_buf.reserve(2 * cp_pieces_buf.size());
                        for (detail::CutPiece& p : cp_pieces_buf) {
                            detail::split_cut_piece_into(out.table, std::move(p), q, qp, qa, qb, qc,
                                                         qd, cache_l, local_verts_buf, cp_next_buf);
                        }
                        cp_pieces_buf.swap(cp_next_buf);
                    }
                    const bool uncut_here = (cp_pieces_buf.size() == 1);
                    if (uncut_here) ++st_l.frags_uncut;
                    for (detail::CutPiece& p : cp_pieces_buf) {
                        local_uncut.push_back(uncut_here ? 1 : 0);
                        st_l.frag_edges_total += p.frag.edge.size();
                        ++st_l.frag_edges_count;
                        st_l.frag_edges_max = std::max(st_l.frag_edges_max, p.frag.edge.size());
                        local.push_back(std::move(p.frag));
                        local_src.push_back(polys[idx].src);
                        local_tag.push_back(polys[idx].tag);
                        local_box.push_back(polys[idx].aabb);
                    }
                }
            }

            // 共平面重複の揃え（C4、CPU 経路と完全同一。flat sort で std::map 確保を排除）
            {
                std::vector<std::pair<PlaneId, std::size_t>> sup_ord;
                sup_ord.reserve(local.size());
                for (std::size_t i = 0; i < local.size(); ++i) {
                    sup_ord.emplace_back(local[i].support, i);
                }
                std::stable_sort(sup_ord.begin(), sup_ord.end(),
                                 [](const auto& x, const auto& y) { return x.first < y.first; });
                std::vector<Fragment> nl;
                std::vector<std::uint32_t> ns, nt;
                std::vector<octree::Aabb> nb;
                std::vector<char> nu;
                nl.reserve(local.size());
                ns.reserve(local.size());
                nt.reserve(local.size());
                nb.reserve(local.size());
                nu.reserve(local.size());
                for (std::size_t gb = 0; gb < sup_ord.size();) {
                    std::size_t ge = gb + 1;
                    while (ge < sup_ord.size() && sup_ord[ge].first == sup_ord[gb].first) ++ge;
                    const std::size_t first_i = sup_ord[gb].second;
                    bool multi = false;
                    for (std::size_t k = gb + 1; k < ge; ++k) {
                        const std::size_t i = sup_ord[k].second;
                        if (local_src[i] != local_src[first_i] ||
                            local_tag[i] != local_tag[first_i]) {
                            multi = true;
                            break;
                        }
                    }
                    if (ge - gb < 2 || !multi) {
                        for (std::size_t k = gb; k < ge; ++k) {
                            const std::size_t i = sup_ord[k].second;
                            nl.push_back(std::move(local[i]));
                            ns.push_back(local_src[i]);
                            nt.push_back(local_tag[i]);
                            nb.push_back(local_box[i]);
                            nu.push_back(local_uncut[i]);
                        }
                        gb = ge;
                        continue;
                    }
                    std::vector<PlaneId> es;
                    for (std::size_t k = gb; k < ge; ++k) {
                        const std::size_t i = sup_ord[k].second;
                        es.insert(es.end(), local[i].edge.begin(), local[i].edge.end());
                    }
                    std::sort(es.begin(), es.end());
                    es.erase(std::unique(es.begin(), es.end()), es.end());
                    struct PlaneDouble {
                        PlaneId pid;
                        double a, b, c, d;
                    };
                    std::vector<PlaneDouble> es_d;
                    es_d.reserve(es.size());
                    for (PlaneId q : es) {
                        const geom::PlaneD& qp = out.table.at(q);
                        es_d.push_back(PlaneDouble{q, geom::detail::to_double_approx(qp.a),
                                                   geom::detail::to_double_approx(qp.b),
                                                   geom::detail::to_double_approx(qp.c),
                                                   geom::detail::to_double_approx(qp.d)});
                    }
                    const std::size_t gsz = ge - gb;
                    // 大規模共平面群（例: DenseLeaf の単一葉 3,136 面）は GPU 2 パス multicut
                    // へ投入
                    bool c4_gpu_done = false;
                    if (gsz >= 512 && es_d.size() >= 8) {
                        std::vector<gpu::GpuArrangeTask> c4_tasks(gsz);
                        std::vector<std::uint32_t> c4_ie;
                        c4_ie.reserve(gsz * 4);
                        std::vector<gpu::GpuCutEntry> c4_ce;
                        c4_ce.reserve(gsz * 16);
                        for (std::size_t gi = 0; gi < gsz; ++gi) {
                            const std::size_t i = sup_ord[gb + gi].second;
                            const Fragment& f0 = local[i];
                            gpu::GpuArrangeTask tk{};
                            tk.support = f0.support;
                            tk.init_edge_begin = static_cast<std::uint32_t>(c4_ie.size());
                            tk.init_edge_count = static_cast<std::uint8_t>(
                                std::min<std::size_t>(f0.edge.size(), 255));
                            for (PlaneId ep : f0.edge) c4_ie.push_back(ep);
                            tk.cp_count = 0;
                            tk.cp_keep_mask = 0;
                            local_verts_buf.clear();
                            Fragment fcopy = f0;
                            detail::CutPiece cp0 = detail::init_cut_piece(
                                out.table, std::move(fcopy), cache_l, local_verts_buf);
                            tk.cut_begin = static_cast<std::uint32_t>(c4_ce.size());
                            for (const PlaneDouble& qd_entry : es_d) {
                                if (qd_entry.pid == f0.support) continue;
                                if (cp0.bb_valid && detail::plane_misses_cut_bb(
                                                        qd_entry.a, qd_entry.b, qd_entry.c,
                                                        qd_entry.d, cp0.lo, cp0.hi, cp0.ax_max)) {
                                    continue;
                                }
                                c4_ce.push_back(gpu::GpuCutEntry{qd_entry.pid, 0, 0});
                            }
                            tk.cut_end = static_cast<std::uint32_t>(c4_ce.size());
                            c4_tasks[gi] = tk;
                        }
                        std::vector<gpu::GpuArrangeTaskOut> c4_tout(gsz);
                        std::vector<gpu::GpuArrangeFragOut> c4_frags;
                        std::vector<std::uint32_t> c4_edges;
                        gpu::GpuArrangeInput c4_in{out.table.data(), out.table.size(),
                                                   c4_tasks.data(),  gsz,
                                                   c4_ie.data(),     c4_ie.size(),
                                                   c4_ce.data(),     c4_ce.size(),
                                                   nullptr,          0};
                        gpu::GpuArrangeOutput c4_out{c4_tout.data(), nullptr,  0, nullptr, 0, 0, 0,
                                                     &c4_frags,      &c4_edges};
                        static std::mutex c4_gpu_mtx;
                        bool gpu_ok = false;
                        {
                            std::lock_guard<std::mutex> lk(c4_gpu_mtx);
                            gpu_ok = gpu::arrange_clip_cut(c4_in, &c4_out);
                        }
                        if (gpu_ok) {
                            c4_gpu_done = true;
                            for (std::size_t gi = 0; gi < gsz; ++gi) {
                                const std::size_t i = sup_ord[gb + gi].second;
                                if (c4_tout[gi].overflow == 0) {
                                    const auto to = c4_tout[gi];
                                    const char u2 = (to.frag_count == 1) ? local_uncut[i] : 0;
                                    for (std::uint16_t fi = 0; fi < to.frag_count; ++fi) {
                                        const auto fd = c4_frags[to.frag_begin + fi];
                                        Fragment f;
                                        f.support = local[i].support;
                                        f.flipped = local[i].flipped;
                                        f.owner = local[i].owner;
                                        f.edge.assign(
                                            c4_edges.begin() + fd.edge_begin,
                                            c4_edges.begin() + fd.edge_begin + fd.edge_count);
                                        nl.push_back(std::move(f));
                                        ns.push_back(local_src[i]);
                                        nt.push_back(local_tag[i]);
                                        nb.push_back(local_box[i]);
                                        nu.push_back(u2);
                                    }
                                } else {
                                    local_verts_buf.clear();
                                    cp_pieces_buf.clear();
                                    cp_pieces_buf.push_back(detail::init_cut_piece(
                                        out.table, std::move(local[i]), cache_l, local_verts_buf));
                                    const bool ibb = cp_pieces_buf[0].bb_valid;
                                    double ilo[3], ihi[3], iax[3];
                                    if (ibb) {
                                        for (int ax = 0; ax < 3; ++ax) {
                                            ilo[ax] = cp_pieces_buf[0].lo[ax];
                                            ihi[ax] = cp_pieces_buf[0].hi[ax];
                                            iax[ax] = cp_pieces_buf[0].ax_max[ax];
                                        }
                                    }
                                    for (const PlaneDouble& qd_entry : es_d) {
                                        if (ibb && detail::plane_misses_cut_bb(
                                                       qd_entry.a, qd_entry.b, qd_entry.c,
                                                       qd_entry.d, ilo, ihi, iax)) {
                                            continue;
                                        }
                                        const geom::PlaneD& qp = out.table.at(qd_entry.pid);
                                        cp_next_buf.clear();
                                        cp_next_buf.reserve(2 * cp_pieces_buf.size());
                                        for (detail::CutPiece& p : cp_pieces_buf) {
                                            detail::split_cut_piece_into(
                                                out.table, std::move(p), qd_entry.pid, qp,
                                                qd_entry.a, qd_entry.b, qd_entry.c, qd_entry.d,
                                                cache_l, local_verts_buf, cp_next_buf);
                                        }
                                        cp_pieces_buf.swap(cp_next_buf);
                                    }
                                    const char u2 =
                                        (cp_pieces_buf.size() == 1) ? local_uncut[i] : 0;
                                    for (detail::CutPiece& p : cp_pieces_buf) {
                                        nl.push_back(std::move(p.frag));
                                        ns.push_back(local_src[i]);
                                        nt.push_back(local_tag[i]);
                                        nb.push_back(local_box[i]);
                                        nu.push_back(u2);
                                    }
                                }
                            }
                        }
                    }
                    if (!c4_gpu_done) {
                        for (std::size_t k = gb; k < ge; ++k) {
                            const std::size_t i = sup_ord[k].second;
                            local_verts_buf.clear();
                            cp_pieces_buf.clear();
                            cp_pieces_buf.push_back(detail::init_cut_piece(
                                out.table, std::move(local[i]), cache_l, local_verts_buf));
                            const bool ibb = cp_pieces_buf[0].bb_valid;
                            double ilo[3], ihi[3], iax[3];
                            if (ibb) {
                                for (int ax = 0; ax < 3; ++ax) {
                                    ilo[ax] = cp_pieces_buf[0].lo[ax];
                                    ihi[ax] = cp_pieces_buf[0].hi[ax];
                                    iax[ax] = cp_pieces_buf[0].ax_max[ax];
                                }
                            }
                            for (const PlaneDouble& qd_entry : es_d) {
                                if (ibb &&
                                    detail::plane_misses_cut_bb(qd_entry.a, qd_entry.b, qd_entry.c,
                                                                qd_entry.d, ilo, ihi, iax)) {
                                    continue;
                                }
                                const geom::PlaneD& qp = out.table.at(qd_entry.pid);
                                cp_next_buf.clear();
                                cp_next_buf.reserve(2 * cp_pieces_buf.size());
                                for (detail::CutPiece& p : cp_pieces_buf) {
                                    detail::split_cut_piece_into(
                                        out.table, std::move(p), qd_entry.pid, qp, qd_entry.a,
                                        qd_entry.b, qd_entry.c, qd_entry.d, cache_l,
                                        local_verts_buf, cp_next_buf);
                                }
                                cp_pieces_buf.swap(cp_next_buf);
                            }
                            const char u2 = (cp_pieces_buf.size() == 1) ? local_uncut[i] : 0;
                            for (detail::CutPiece& p : cp_pieces_buf) {
                                nl.push_back(std::move(p.frag));
                                ns.push_back(local_src[i]);
                                nt.push_back(local_tag[i]);
                                nb.push_back(local_box[i]);
                                nu.push_back(u2);
                            }
                        }
                    }
                    gb = ge;
                }
                local.swap(nl);
                local_src.swap(ns);
                local_tag.swap(nt);
                local_box.swap(nb);
                local_uncut.swap(nu);
            }

            outl.frags.reserve(local.size());
            outl.src.reserve(local.size());
            outl.tag.reserve(local.size());
            outl.box.reserve(local.size());
            outl.uncut.reserve(local.size());
            for (std::size_t i = 0; i < local.size(); ++i) {
                outl.frags.push_back(std::move(local[i]));
                outl.src.push_back(local_src[i]);
                outl.tag.push_back(local_tag[i]);
                outl.box.push_back(local_box[i]);
                outl.uncut.push_back(local_uncut[i]);
            }
            outl.forced = prep.forced;
            outl.forced_known = prep.forced_known;

            if (gpu_leaf_stitch) {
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
                outl.lkeys.reserve(outl.frags.size() * 2);
                outl.lraw_off.reserve(outl.frags.size() + 1);
                for (const Fragment& f : outl.frags) {
                    outl.lraw_off.push_back(static_cast<std::uint32_t>(outl.lraw_items.size()));
                    const std::size_t n = vertex_count(f);
                    for (std::size_t i = 0; i < n; ++i) {
                        const auto k = detail::vertex_key(f, i);
                        if ((outl.lkeys.size() + 1) * 10 >= ltab.size() * 7) {
                            std::vector<LKeySlot> nt_tab(ltab.size() * 2);
                            const std::size_t nmask = nt_tab.size() - 1;
                            for (const LKeySlot& sl : ltab) {
                                if (sl.id == 0xFFFFFFFFu) continue;
                                std::size_t pos = hash_lkey(sl.key) & nmask;
                                while (nt_tab[pos].id != 0xFFFFFFFFu) pos = (pos + 1) & nmask;
                                nt_tab[pos] = sl;
                            }
                            ltab.swap(nt_tab);
                        }
                        const std::size_t mask = ltab.size() - 1;
                        std::size_t pos = hash_lkey(k) & mask;
                        std::uint32_t pid = 0;
                        while (true) {
                            LKeySlot& sl = ltab[pos];
                            if (sl.id == 0xFFFFFFFFu) {
                                pid = static_cast<std::uint32_t>(outl.lkeys.size());
                                sl.key = k;
                                sl.id = pid;
                                outl.lkeys.push_back(k);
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
            }
            outl.active = !outl.frags.empty();
            if (outl.active) ++st_l.active_cells;
        });
    } else {
        pool.run(active_order.size(), [&](std::size_t ai, unsigned tid) {
            const std::size_t li = active_order[ai];
            const octree::Cell& cell = leaves[li];
            LeafOut& outl = leaf_out[li];
            outl.producer_tid = tid;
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
            KRISITE_ALLOC_TAG(
                3);  // arrange の設定（here / cell_tri_by_plane / 切断集合）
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
                    if (!geom::is_degenerate(pl) &&
                        !geom::plane_crosses_box(pl, cbox.lo, cbox.hi)) {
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
            struct GroupFast {
                double lo[3];
                double hi[3];
                double ax_max[3];
                double a, b, c, d;
                double aa, ab, ac, ad;
            };
            std::vector<PlaneGroupRange> cell_tri_groups;
            std::vector<octree::Aabb> cell_group_aabb;
            std::vector<GroupFast> cell_group_fast;
            for (std::uint32_t idx = 0; idx < static_cast<std::uint32_t>(flat_tri_planes.size());) {
                const PlaneId pid = flat_tri_planes[idx].pid;
                std::uint32_t jdx = idx + 1;
                octree::Aabb gb = src_aabb[flat_tri_planes[idx].src][flat_tri_planes[idx].tri];
                while (jdx < flat_tri_planes.size() && flat_tri_planes[jdx].pid == pid) {
                    const octree::Aabb& tb =
                        src_aabb[flat_tri_planes[jdx].src][flat_tri_planes[jdx].tri];
                    for (int t = 0; t < 3; ++t) {
                        if (tb.lo[t] < gb.lo[t]) gb.lo[t] = tb.lo[t];
                        if (tb.hi[t] > gb.hi[t]) gb.hi[t] = tb.hi[t];
                    }
                    ++jdx;
                }
                cell_tri_groups.push_back(PlaneGroupRange{pid, idx, jdx});
                cell_group_aabb.push_back(gb);
                const geom::PlaneD& gp = out.table.at(pid);
                GroupFast gf;
                for (int t = 0; t < 3; ++t) {
                    gf.lo[t] = static_cast<double>(gb.lo[t]);
                    gf.hi[t] = static_cast<double>(gb.hi[t]);
                    gf.ax_max[t] = std::max(std::fabs(gf.lo[t]), std::fabs(gf.hi[t]));
                }
                gf.a = geom::detail::to_double_approx(gp.a);
                gf.b = geom::detail::to_double_approx(gp.b);
                gf.c = geom::detail::to_double_approx(gp.c);
                gf.d = geom::detail::to_double_approx(gp.d);
                gf.aa = std::fabs(gf.a);
                gf.ab = std::fabs(gf.b);
                gf.ac = std::fabs(gf.c);
                gf.ad = std::fabs(gf.d);
                cell_group_fast.push_back(gf);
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
                        st.leaf_single_src_input_max =
                            std::max(st.leaf_single_src_input_max, in_leaf);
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
                                  out.table.at(all_split.empty() ? PlaneId{0} : all_split.front()),
                                  &wo, &cf, &cb, ray_support(i, &st.ray_tri_tests));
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
            struct CutEntry {
                PlaneId pid;
                std::uint32_t grp_idx;
            };
            const std::vector<CutEntry> kNoCutEntries;
            struct GrpX {
                std::int64_t lo0, hi0, max_hi0;
                std::uint32_t gi;
            };
            std::vector<GrpX> grp_x;
            std::unordered_map<PlaneId, octree::Aabb> sup_aabb;
#if !defined(KRISITE_COUNT_PREDICATES) && !defined(KRISITE_MUTATION_BSP_NEVER_CUT)
            const bool use_sup_x = (skip_mode >= 1) && (cell_tri_groups.size() >= 16);
#else
            const bool use_sup_x = false;
#endif
            if (use_sup_x) {
                grp_x.resize(cell_tri_groups.size());
                for (std::uint32_t gi = 0; gi < static_cast<std::uint32_t>(cell_tri_groups.size());
                     ++gi) {
                    const octree::Aabb& gb = cell_group_aabb[gi];
                    grp_x[gi] = GrpX{gb.lo[0], gb.hi[0], gb.hi[0], gi};
                }
                std::sort(grp_x.begin(), grp_x.end(),
                          [](const GrpX& a, const GrpX& b) { return a.lo0 < b.lo0; });
                std::int64_t run_hi = grp_x[0].hi0;
                for (auto& gx : grp_x) {
                    if (gx.hi0 > run_hi) run_hi = gx.hi0;
                    gx.max_hi0 = run_hi;
                }
                sup_aabb.reserve(here.size());
                for (std::size_t idx : here) {
                    const PlaneId spid = polys[idx].frag.support;
                    const octree::Aabb& pa = polys[idx].aabb;
                    octree::Aabb fb;
                    for (int ax = 0; ax < 3; ++ax) {
                        fb.lo[ax] = std::max(pa.lo[ax], cbox.lo[ax]);
                        fb.hi[ax] = std::min(pa.hi[ax], cbox.hi[ax]);
                    }
                    auto it = sup_aabb.find(spid);
                    if (it == sup_aabb.end()) {
                        sup_aabb.emplace(spid, fb);
                    } else {
                        for (int ax = 0; ax < 3; ++ax) {
                            if (fb.lo[ax] < it->second.lo[ax]) it->second.lo[ax] = fb.lo[ax];
                            if (fb.hi[ax] > it->second.hi[ax]) it->second.hi[ax] = fb.hi[ax];
                        }
                    }
                }
            }
            std::unordered_map<PlaneId, std::vector<CutEntry>> cuts_memo;
            auto cuts_for = [&](PlaneId sup) -> const std::vector<CutEntry>& {
                const auto it = cuts_memo.find(sup);
                if (it != cuts_memo.end()) return it->second;
                const geom::PlaneD& sp = out.table.at(sup);
#if !defined(KRISITE_COUNT_PREDICATES) && !defined(KRISITE_MUTATION_BSP_NEVER_CUT)
                const double da = geom::detail::to_double_approx(sp.a);
                const double db = geom::detail::to_double_approx(sp.b);
                const double dc = geom::detail::to_double_approx(sp.c);
                const double dd = geom::detail::to_double_approx(sp.d);
                const double ada = std::fabs(da), adb = std::fabs(db), adc = std::fabs(dc),
                             add = std::fabs(dd);
#endif
                std::vector<CutEntry> cs;
                auto eval_gi = [&](std::uint32_t gi) {
                    const auto& grp = cell_tri_groups[gi];
                    if (grp.pid == sup) return;  // 共平面は §5.4.1（全順序）の担当
                    ++st.bsp_cut_slots;
                    if (single_src_cell) ++st.bsp_cut_slots_single;
                    bool touch = false;
#if defined(KRISITE_MUTATION_BSP_NEVER_CUT)
                    // 変異 16: **局所 BSP の切断条件を常に偽にする**（1 枚も切らない）。
                    // 断片の相対内部をシートが横切るので、代表点 1 点の分類が壊れます。
#elif !defined(KRISITE_COUNT_PREDICATES)
                    const GroupFast& gf = cell_group_fast[gi];
                    const double mbox = (ada * gf.ax_max[0] + adb * gf.ax_max[1]) +
                                        (adc * gf.ax_max[2] + add);
                    bool box_disjoint = false;
                    if (std::isfinite(mbox)) {
                        const double tol = geom::detail::kFpFilterEps * mbox;
                        const double pmin0 = (da >= 0.0) ? gf.lo[0] : gf.hi[0];
                        const double pmin1 = (db >= 0.0) ? gf.lo[1] : gf.hi[1];
                        const double pmin2 = (dc >= 0.0) ? gf.lo[2] : gf.hi[2];
                        const double smin = (da * pmin0 + db * pmin1) + (dc * pmin2 + dd);
                        if (smin > tol) {
                            box_disjoint = true;
                        } else {
                            const double pmax0 = (da >= 0.0) ? gf.hi[0] : gf.lo[0];
                            const double pmax1 = (db >= 0.0) ? gf.hi[1] : gf.lo[1];
                            const double pmax2 = (dc >= 0.0) ? gf.hi[2] : gf.lo[2];
                            const double smax = (da * pmax0 + db * pmax1) + (dc * pmax2 + dd);
                            if (smax < -tol) box_disjoint = true;
                        }
                    }
                    if (!box_disjoint) {
                        for (std::uint32_t k = grp.begin; k < grp.end; ++k) {
                            const auto& ref = flat_tri_planes[k];
                            const mesh::TriMesh& m = out.sources[ref.src];
                            if (detail::tri_touches_plane_fast(sp, da, db, dc, dd, m,
                                                               m.triangles[ref.tri])) {
                                touch = true;
                                break;
                            }
                        }
                    }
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
                        cs.push_back(CutEntry{grp.pid, gi});
                        ++st.bsp_cuts_used;
                        if (single_src_cell) ++st.bsp_cuts_used_single;
                    } else {
                        ++st.bsp_cuts_skipped;
                    }
                };
                if (use_sup_x) {
                    const octree::Aabb& sa = sup_aabb.at(sup);
                    auto first = std::lower_bound(
                        grp_x.begin(), grp_x.end(), sa.lo[0],
                        [](const GrpX& gx, std::int64_t val) { return gx.max_hi0 < val; });
                    for (auto git = first; git != grp_x.end() && git->lo0 <= sa.hi[0]; ++git) {
                        if (git->hi0 < sa.lo[0]) continue;
                        const octree::Aabb& gb = cell_group_aabb[git->gi];
                        if (gb.lo[1] > sa.hi[1] || gb.hi[1] < sa.lo[1] || gb.lo[2] > sa.hi[2] ||
                            gb.hi[2] < sa.lo[2]) {
                            continue;
                        }
                        eval_gi(git->gi);
                    }
                    std::sort(cs.begin(), cs.end(), [](const CutEntry& a, const CutEntry& b) {
                        return a.grp_idx < b.grp_idx;
                    });
                } else {
                    for (std::uint32_t gi = 0;
                         gi < static_cast<std::uint32_t>(cell_tri_groups.size()); ++gi) {
                        eval_gi(gi);
                    }
                }
                return cuts_memo.emplace(sup, std::move(cs)).first->second;
            };

            st.ms_arr_prep += a_lap();

            KRISITE_ALLOC_TAG(4);  // 断片の生成（クリップ + 局所 BSP）
            // **★ G1: 切断ループの器を葉の外で持ち、`clear()`
            // で容量を使い回します**（§5.10.12.4）。
            // **従来は多角形 × 切断ごとに `next` を新しく作っていました**（確保の 17.7%）。
            // **`opt.alloc_reuse & 1` が偽なら従来どおり**（正解器）。
            const bool reuse_pieces = (opt.alloc_reuse & 1u) != 0;
            std::vector<Fragment> pieces_buf, next_buf;
            std::vector<detail::CutPiece> cp_pieces_buf, cp_next_buf;
            std::deque<geom::HPointD> local_verts_buf;
#if !defined(KRISITE_FRAGMENT_CUTBITS) && !defined(KRISITE_EXPERIMENT_REGION_HIST) && \
    !defined(KRISITE_COUNT_PREDICATES)
            const bool use_cut_piece = !opt.split_legacy;
#else
        const bool use_cut_piece = false;
#endif
            for (std::size_t idx : here) {
                FrTimer frt{opt.measure_frag, tl_fr[tid], Clock::now(), 0};
                Fragment frag = polys[idx].frag;
                const octree::Aabb& paabb = polys[idx].aabb;
                (void)paabb;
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
                const bool skip_bsp = single_src_cell && single_src_index < out.nsi.size() &&
                                      out.nsi[single_src_index];
                if (skip_bsp) ++st.bsp_cells_skipped_nsi;
                const std::vector<CutEntry>& local_cuts =
                    (!opt.local_bsp || skip_bsp) ? kNoCutEntries : cuts_for(frag.support);
                const std::size_t n_cuts = opt.local_bsp ? local_cuts.size() : split_planes.size();
                std::size_t cut_begin = 0;
#if defined(KRISITE_MUTATION_BSP_DROP_ONE_CUT)
                if (opt.local_bsp && n_cuts > 0) cut_begin = 1;
#endif
                octree::Aabb fbox = polys[idx].aabb;
                for (int t = 0; t < 3; ++t) {
                    fbox.lo[t] = std::max(fbox.lo[t], cbox.lo[t]);
                    fbox.hi[t] = std::min(fbox.hi[t], cbox.hi[t]);
                }

                // O3（skip_mode >= 2）の厳密整数包絡 [max_floor, min_ceil] を遅延計算する
                bool fc_computed = false;
                bool have_frag_fc = false;
                std::int64_t frag_max_fl[3] = {0, 0, 0};
                std::int64_t frag_min_ce[3] = {0, 0, 0};
                const Fragment frag_keep =
                    (skip_mode >= 2 && cut_begin < n_cuts) ? frag : Fragment{};

                auto compute_frag_fc = [&](const detail::SmallCutVerts* cached_vs) {
                    if (fc_computed) return;
                    fc_computed = true;
                    const std::size_t nv = frag_keep.edge.size();
                    if (nv == 0) return;
                    bool ok = true;
                    for (std::size_t vi = 0; vi < nv && ok; ++vi) {
                        const geom::HPointD& hp =
                            (cached_vs != nullptr)
                                ? *(*cached_vs)[vi].ptr
                                : fragment_vertex(out.table, frag_keep, vi, cache);
                        for (int k = 0; k < 3; ++k) {
                            std::int64_t fl = 0, ce = 0;
                            if (!geom::axis_floor_ceil(hp, static_cast<geom::Axis>(k), fl, ce)) {
                                ok = false;
                                break;
                            }
                            if (vi == 0) {
                                frag_max_fl[k] = fl;
                                frag_min_ce[k] = ce;
                            } else {
                                if (fl > frag_max_fl[k]) frag_max_fl[k] = fl;
                                if (ce < frag_min_ce[k]) frag_min_ce[k] = ce;
                            }
                        }
                    }
                    have_frag_fc = ok;
                };

                auto check_skip_disjoint = [&](PlaneId q, std::uint32_t gi,
                                               const detail::SmallCutVerts* cached_vs) -> bool {
                    bool touches = false;
                    bool need_exact = false;
                    const PlaneGroupRange* grp_ptr = nullptr;
                    if (gi < cell_tri_groups.size()) {
                        grp_ptr = &cell_tri_groups[gi];
                    } else {
                        const auto it = std::lower_bound(
                            cell_tri_groups.begin(), cell_tri_groups.end(), q,
                            [](const PlaneGroupRange& g, PlaneId pid) { return g.pid < pid; });
                        if (it != cell_tri_groups.end() && it->pid == q) grp_ptr = &(*it);
                    }
                    if (grp_ptr != nullptr) {
                        const std::size_t gidx =
                            static_cast<std::size_t>(grp_ptr - cell_tri_groups.data());
                        const octree::Aabb& gbox = cell_group_aabb[gidx];
                        if (!(fbox.lo[0] > gbox.hi[0] || gbox.lo[0] > fbox.hi[0] ||
                              fbox.lo[1] > gbox.hi[1] || gbox.lo[1] > fbox.hi[1] ||
                              fbox.lo[2] > gbox.hi[2] || gbox.lo[2] > fbox.hi[2])) {
                            for (std::uint32_t k = grp_ptr->begin; k < grp_ptr->end; ++k) {
                                const auto& ref = flat_tri_planes[k];
                                const octree::Aabb& tb = src_aabb[ref.src][ref.tri];
                                if (fbox.lo[0] > tb.hi[0] || tb.lo[0] > fbox.hi[0] ||
                                    fbox.lo[1] > tb.hi[1] || tb.lo[1] > fbox.hi[1] ||
                                    fbox.lo[2] > tb.hi[2] || tb.lo[2] > fbox.hi[2]) {
                                    continue;
                                }
                                if (skip_mode >= 2) {
                                    need_exact = true;
                                    compute_frag_fc(cached_vs);
                                    bool outside;
                                    if (have_frag_fc) {
                                        outside = (frag_max_fl[0] < tb.lo[0] ||
                                                   frag_min_ce[0] > tb.hi[0] ||
                                                   frag_max_fl[1] < tb.lo[1] ||
                                                   frag_min_ce[1] > tb.hi[1] ||
                                                   frag_max_fl[2] < tb.lo[2] ||
                                                   frag_min_ce[2] > tb.hi[2]);
                                    } else {
                                        outside = detail::fragment_outside_box(out.table, frag_keep,
                                                                               tb, cache);
                                    }
                                    if (!outside) {
                                        touches = true;
                                        break;
                                    }
                                } else {
                                    touches = true;
                                    break;
                                }
                            }
                        }
                    }
                    if (!touches) {
                        if (need_exact) {
                            ++st.bsp_skip_exact;
                        } else {
                            ++st.bsp_skip_box;
                        }
                        return true;
                    }
                    return false;
                };

                if (use_cut_piece && cut_begin < n_cuts) {
                    local_verts_buf.clear();
                    std::vector<detail::CutPiece> cp_own;
                    std::vector<detail::CutPiece>& cp_pieces =
                        reuse_pieces ? cp_pieces_buf : cp_own;
                    cp_pieces.clear();
                    bool cp_inited = false;
                    detail::SmallCutVerts init_verts_keep;
                    frt.mark(2);
                    KRISITE_ALLOC_TAG(14);
                    for (std::size_t ci = cut_begin; ci < n_cuts; ++ci) {
                        const PlaneId q = opt.local_bsp ? local_cuts[ci].pid : split_planes[ci];
                        const std::uint32_t gi =
                            opt.local_bsp ? local_cuts[ci].grp_idx : static_cast<std::uint32_t>(-1);
                        double qa, qb, qc, qd, aqa, aqb, aqc, aqd;
                        if (gi < cell_group_fast.size()) {
                            const GroupFast& gf = cell_group_fast[gi];
                            qa = gf.a;
                            qb = gf.b;
                            qc = gf.c;
                            qd = gf.d;
                            aqa = gf.aa;
                            aqb = gf.ab;
                            aqc = gf.ac;
                            aqd = gf.ad;
                        } else {
                            const geom::PlaneD& qp0 = out.table.at(q);
                            qa = geom::detail::to_double_approx(qp0.a);
                            qb = geom::detail::to_double_approx(qp0.b);
                            qc = geom::detail::to_double_approx(qp0.c);
                            qd = geom::detail::to_double_approx(qp0.d);
                            aqa = std::fabs(qa);
                            aqb = std::fabs(qb);
                            aqc = std::fabs(qc);
                            aqd = std::fabs(qd);
                        }
                        if (skip_boxside) {
                            const double pmin0 =
                                static_cast<double>((qa >= 0.0) ? fbox.lo[0] : fbox.hi[0]);
                            const double pmin1 =
                                static_cast<double>((qb >= 0.0) ? fbox.lo[1] : fbox.hi[1]);
                            const double pmin2 =
                                static_cast<double>((qc >= 0.0) ? fbox.lo[2] : fbox.hi[2]);
                            const double pmax0 =
                                static_cast<double>((qa >= 0.0) ? fbox.hi[0] : fbox.lo[0]);
                            const double pmax1 =
                                static_cast<double>((qb >= 0.0) ? fbox.hi[1] : fbox.lo[1]);
                            const double pmax2 =
                                static_cast<double>((qc >= 0.0) ? fbox.hi[2] : fbox.lo[2]);
                            const double smin = (qa * pmin0 + qb * pmin1) + (qc * pmin2 + qd);
                            const double mmin = (aqa * std::fabs(pmin0) + aqb * std::fabs(pmin1)) +
                                                (aqc * std::fabs(pmin2) + aqd);
                            const double smax = (qa * pmax0 + qb * pmax1) + (qc * pmax2 + qd);
                            const double mmax = (aqa * std::fabs(pmax0) + aqb * std::fabs(pmax1)) +
                                                (aqc * std::fabs(pmax2) + aqd);
                            bool bs_skip = false;
                            if (std::isfinite(mmin) && smin > geom::detail::kFpFilterEps * mmin) {
                                bs_skip = true;
                            } else if (std::isfinite(mmax) &&
                                       smax < -geom::detail::kFpFilterEps * mmax) {
                                bs_skip = true;
                            } else if (!(std::isfinite(mmin) && std::isfinite(mmax) &&
                                         smin < -geom::detail::kFpFilterEps * mmin &&
                                         smax > geom::detail::kFpFilterEps * mmax)) {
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
                                if (s_lo != 0 && s_lo == geom::side(qp, hi)) bs_skip = true;
                            }
                            if (bs_skip) {
                                st.bsp_skip_boxside += cp_inited ? cp_pieces.size() : 1;
                                continue;
                            }
                        }
                        if (skip_mode != 0) {
                            const detail::SmallCutVerts* vptr =
                                !init_verts_keep.empty() ? &init_verts_keep : nullptr;
                            if (check_skip_disjoint(q, gi, vptr)) continue;
                        }
                        if (!cp_inited) {
                            cp_pieces.push_back(detail::init_cut_piece(out.table, std::move(frag),
                                                                       cache, local_verts_buf));
                            if (skip_mode >= 2 && !fc_computed)
                                init_verts_keep = cp_pieces[0].verts;
                            cp_inited = true;
                        }
                        std::vector<detail::CutPiece> cp_next_own;
                        std::vector<detail::CutPiece>& cp_next =
                            reuse_pieces ? cp_next_buf : cp_next_own;
                        cp_next.clear();
                        cp_next.reserve(2 * cp_pieces.size());
                        const geom::PlaneD& qp = out.table.at(q);
                        for (detail::CutPiece& p : cp_pieces) {
                            KRISITE_ALLOC_TAG(15);
                            detail::split_cut_piece_into(out.table, std::move(p), q, qp, qa, qb, qc,
                                                         qd, cache, local_verts_buf, cp_next);
                        }
                        st.bsp_split_attempts += cp_pieces.size();
                        st.bsp_split_actual += cp_next.size() - cp_pieces.size();
                        cp_pieces.swap(cp_next);
                    }
                    frt.mark(3);
                    if (!cp_inited) {
                        ++st.frags_uncut;
                        local_uncut.push_back(1);
                        st.frag_edges_total += frag.edge.size();
                        ++st.frag_edges_count;
                        st.frag_edges_max = std::max(st.frag_edges_max, frag.edge.size());
                        local.push_back(std::move(frag));
                        local_src.push_back(polys[idx].src);
                        local_tag.push_back(polys[idx].tag);
                        local_box.push_back(polys[idx].aabb);
                    } else {
                        if (cp_pieces.size() == 1) ++st.frags_uncut;
                        const bool uncut_here = (cp_pieces.size() == 1);
                        for (detail::CutPiece& p : cp_pieces) {
                            local_uncut.push_back(uncut_here ? 1 : 0);
                            st.frag_edges_total += p.frag.edge.size();
                            ++st.frag_edges_count;
                            st.frag_edges_max = std::max(st.frag_edges_max, p.frag.edge.size());
                            local.push_back(std::move(p.frag));
                            local_src.push_back(polys[idx].src);
                            local_tag.push_back(polys[idx].tag);
                            local_box.push_back(polys[idx].aabb);
                        }
                    }
                } else {
                    std::vector<Fragment> pieces_own;
                    std::vector<Fragment>& pieces = reuse_pieces ? pieces_buf : pieces_own;
                    pieces.clear();
                    pieces.push_back(std::move(frag));
                    frt.mark(2);
                    KRISITE_ALLOC_TAG(14);
                    for (std::size_t ci = cut_begin; ci < n_cuts; ++ci) {
                        const PlaneId q = opt.local_bsp ? local_cuts[ci].pid : split_planes[ci];
                        const std::uint32_t gi =
                            opt.local_bsp ? local_cuts[ci].grp_idx : static_cast<std::uint32_t>(-1);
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
                        if (skip_mode != 0 && check_skip_disjoint(q, gi, nullptr)) continue;
                        std::vector<Fragment> next_own;
                        std::vector<Fragment>& next = reuse_pieces ? next_buf : next_own;
                        next.clear();
                        next.reserve(2 * pieces.size());
                        for (Fragment& p : pieces) {
                            KRISITE_ALLOC_TAG(15);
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
                        st.bsp_split_attempts += pieces.size();
                        st.bsp_split_actual += next.size() - pieces.size();
                        pieces.swap(next);
                    }
                    frt.mark(3);
                    if (pieces.size() == 1) ++st.frags_uncut;
                    const bool uncut_here = (pieces.size() == 1);
                    for (Fragment& p : pieces) {
                        local_uncut.push_back(uncut_here ? 1 : 0);
                        st.frag_edges_total += p.edge.size();
                        ++st.frag_edges_count;
                        st.frag_edges_max = std::max(st.frag_edges_max, p.edge.size());
                        local.push_back(std::move(p));
                        local_src.push_back(polys[idx].src);
                        local_tag.push_back(polys[idx].tag);
                        local_box.push_back(polys[idx].aabb);
                    }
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
                for (std::size_t i = 0; i < local.size(); ++i)
                    by_sup[local[i].support].push_back(i);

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

                    if (use_cut_piece) {
                        struct PlaneDouble {
                            PlaneId pid;
                            double a, b, c, d;
                        };
                        std::vector<PlaneDouble> es_d;
                        es_d.reserve(es.size());
                        for (PlaneId q : es) {
                            const geom::PlaneD& qp = out.table.at(q);
                            es_d.push_back(PlaneDouble{q, geom::detail::to_double_approx(qp.a),
                                                       geom::detail::to_double_approx(qp.b),
                                                       geom::detail::to_double_approx(qp.c),
                                                       geom::detail::to_double_approx(qp.d)});
                        }
                        for (std::size_t i : g.second) {
                            local_verts_buf.clear();
                            std::vector<detail::CutPiece> cp_own;
                            std::vector<detail::CutPiece>& cp_pieces =
                                reuse_pieces ? cp_pieces_buf : cp_own;
                            cp_pieces.clear();
                            cp_pieces.push_back(detail::init_cut_piece(
                                out.table, std::move(local[i]), cache, local_verts_buf));
                            const bool ibb = cp_pieces[0].bb_valid;
                            double ilo[3], ihi[3], iax[3];
                            if (ibb) {
                                for (int ax = 0; ax < 3; ++ax) {
                                    ilo[ax] = cp_pieces[0].lo[ax];
                                    ihi[ax] = cp_pieces[0].hi[ax];
                                    iax[ax] = cp_pieces[0].ax_max[ax];
                                }
                            }
                            for (const PlaneDouble& qd_entry : es_d) {
                                if (ibb &&
                                    detail::plane_misses_cut_bb(qd_entry.a, qd_entry.b, qd_entry.c,
                                                                qd_entry.d, ilo, ihi, iax)) {
                                    continue;
                                }
                                const geom::PlaneD& qp = out.table.at(qd_entry.pid);
                                std::vector<detail::CutPiece> cp_next_own;
                                std::vector<detail::CutPiece>& cp_next =
                                    reuse_pieces ? cp_next_buf : cp_next_own;
                                cp_next.clear();
                                cp_next.reserve(2 * cp_pieces.size());
                                for (detail::CutPiece& p : cp_pieces) {
                                    detail::split_cut_piece_into(out.table, std::move(p),
                                                                 qd_entry.pid, qp, qd_entry.a,
                                                                 qd_entry.b, qd_entry.c, qd_entry.d,
                                                                 cache, local_verts_buf, cp_next);
                                }
                                cp_pieces.swap(cp_next);
                            }
                            const char u2 = (cp_pieces.size() == 1) ? local_uncut[i] : 0;
                            for (detail::CutPiece& p : cp_pieces) {
                                nl.push_back(std::move(p.frag));
                                ns.push_back(local_src[i]);
                                nt.push_back(local_tag[i]);
                                nb.push_back(local_box[i]);
                                nu.push_back(u2);
                            }
                        }
                    } else {
                        std::vector<Fragment> pieces_buf2, next_buf2;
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
                                        const SplitResult r =
                                            split_fragment(out.table, p, q, cache);
                                        if (r.has_pos) next.push_back(r.pos);
                                        if (r.has_neg) next.push_back(r.neg);
                                    } else {
                                        split_fragment_into(out.table, std::move(p), q, cache,
                                                            next);
                                    }
                                }
                                pieces.swap(next);
                            }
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
            if (stitch_par && gpu_leaf_stitch) {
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
                outl.lkeys.reserve(outl.frags.size() * 2);
                outl.lraw_off.reserve(outl.frags.size() + 1);
                for (const Fragment& f : outl.frags) {
                    outl.lraw_off.push_back(static_cast<std::uint32_t>(outl.lraw_items.size()));
                    const std::size_t n = vertex_count(f);
                    for (std::size_t i = 0; i < n; ++i) {
                        const auto k = detail::vertex_key(f, i);
                        if ((outl.lkeys.size() + 1) * 10 >= ltab.size() * 7) {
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
                                pid = static_cast<std::uint32_t>(outl.lkeys.size());
                                sl.key = k;
                                sl.id = pid;
                                outl.lkeys.push_back(k);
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
                st.ms_arr_stitch += a_lap();
            } else if (stitch_par) {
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
                std::vector<std::uint64_t> lp_hash(lp.size());
                std::vector<char> lp_ok(lp.size());
                geom::detail::hpoint_projective_hash_batch(lp.data(), lp.size(), lp_hash.data(),
                                                           lp_ok.data());
                for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(lp.size()); ++i) {
                    const std::uint64_t h = lp_hash[i];
                    if (lp_ok[i] != 0) {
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
                    return geom::detail::approx_lex_less(lp[uniq_reps[a]], uapprox[a],
                                                         lp[uniq_reps[b]], uapprox[b]);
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
#if !defined(KRISITE_COUNT_PREDICATES)
                    const geom::detail::ApproxPt& ap = uapprox[u];
                    if (ap.finite) {
                        constexpr double kBdEps = 64.0 * 1.1102230246251565e-16;
                        for (int t = 0; t < 3 && !on_bd; ++t) {
                            const double cv = ap.c[t];
                            const double dlo = static_cast<double>(bx.lo[t]);
                            const double dhi = static_cast<double>(bx.hi[t]);
                            const bool near_lo =
                                std::fabs(cv - dlo) <= kBdEps * (std::fabs(cv) + std::fabs(dlo));
                            const bool near_hi =
                                std::fabs(cv - dhi) <= kBdEps * (std::fabs(cv) + std::fabs(dhi));
                            if (!near_lo && !near_hi) continue;
                            const auto ax = static_cast<geom::Axis>(t);
                            on_bd = (near_lo && geom::cmp_axis_int(hp, bx.lo[t], ax) == 0) ||
                                    (near_hi && geom::cmp_axis_int(hp, bx.hi[t], ax) == 0);
                        }
                    } else
#endif
                    {
                        for (int t = 0; t < 3 && !on_bd; ++t) {
                            const auto ax = static_cast<geom::Axis>(t);
                            on_bd = geom::cmp_axis_int(hp, bx.lo[t], ax) == 0 ||
                                    geom::cmp_axis_int(hp, bx.hi[t], ax) == 0;
                        }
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
    }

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
            frag_tid.push_back(static_cast<std::uint16_t>(o.producer_tid));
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

    if (gpu_leaf_stitch) {
        std::vector<std::size_t> lk_off(leaves.size() + 1, 0);
        for (std::size_t li = 0; li < leaves.size(); ++li) {
            lk_off[li + 1] = lk_off[li] + leaf_out[li].lkeys.size();
        }
        const std::size_t tot_lk = lk_off.back();
        if (tot_lk > 0) {
            std::vector<std::array<PlaneId, 3>> all_lk(tot_lk);
            for (std::size_t li = 0; li < leaves.size(); ++li) {
                const auto& v = leaf_out[li].lkeys;
                if (!v.empty()) {
                    std::memcpy(all_lk.data() + lk_off[li], v.data(),
                                v.size() * sizeof(std::array<PlaneId, 3>));
                }
            }
            std::vector<geom::HPointD> all_lp(tot_lk);
            std::vector<geom::detail::ApproxPt> all_ap(tot_lk);
            std::vector<std::uint64_t> all_hh(tot_lk);
            std::vector<char> all_ok(tot_lk);
            const bool gpu_ok = gpu::batch_construct_points(
                out.table.data(), out.table.size(), all_lk.data(), tot_lk, all_lp.data(),
                all_ap.data(), all_hh.data(), all_ok.data());
            if (!gpu_ok) {
                pool.run(tot_lk, [&](std::size_t i, unsigned) {
                    const auto& k = all_lk[i];
                    const geom::HPointD p = geom::intersect3(out.table.at(k[0]), out.table.at(k[1]),
                                                             out.table.at(k[2]));
                    all_lp[i] = p;
                    all_ap[i] = geom::detail::make_approx_pt(p);
                    std::uint64_t hh = 0;
                    all_ok[i] = geom::detail::hpoint_projective_hash(p, &hh) ? 1 : 0;
                    all_hh[i] = hh;
                });
            }
            std::vector<std::size_t> tl_merged(nthreads, 0);
            pool.run(leaves.size(), [&](std::size_t li, unsigned tid) {
                auto& outl = leaf_out[li];
                const std::size_t base_k = lk_off[li];
                const std::size_t n_lp = outl.lkeys.size();
                if (n_lp == 0) return;
                const geom::HPointD* lp = all_lp.data() + base_k;
                const geom::detail::ApproxPt* lap_arr = all_ap.data() + base_k;
                const std::uint64_t* lp_hash = all_hh.data() + base_k;
                const char* lp_ok = all_ok.data() + base_k;

                struct PSlot {
                    std::uint64_t hash = 0;
                    std::uint32_t rep = 0xFFFFFFFFu;
                };
                std::size_t pcap = 16;
                while (pcap < n_lp * 2) pcap <<= 1;
                std::vector<PSlot> ptab(pcap);
                const std::size_t pmask = pcap - 1;
                std::vector<std::uint32_t> uniq_reps;
                uniq_reps.reserve(n_lp);
                std::vector<std::uint32_t> lp_to_u(n_lp);
                std::vector<std::uint32_t> fallback_u;
                for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(n_lp); ++i) {
                    const std::uint64_t h = lp_hash[i];
                    if (lp_ok[i] != 0) {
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
                            ++tl_merged[tid];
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
                            ++tl_merged[tid];
                        }
                    }
                }
                std::vector<std::uint32_t> uord(uniq_reps.size());
                for (std::uint32_t u = 0; u < static_cast<std::uint32_t>(uniq_reps.size()); ++u) {
                    uord[u] = u;
                }
                std::sort(uord.begin(), uord.end(), [&](std::uint32_t a, std::uint32_t b) {
                    return geom::detail::approx_lex_less(lp[uniq_reps[a]], lap_arr[uniq_reps[a]],
                                                         lp[uniq_reps[b]], lap_arr[uniq_reps[b]]);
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
                    const geom::detail::ApproxPt& ap = lap_arr[uniq_reps[u]];
                    if (ap.finite) {
                        constexpr double kBdEps = 64.0 * 1.1102230246251565e-16;
                        for (int t = 0; t < 3 && !on_bd; ++t) {
                            const double cv = ap.c[t];
                            const double dlo = static_cast<double>(bx.lo[t]);
                            const double dhi = static_cast<double>(bx.hi[t]);
                            const bool near_lo =
                                std::fabs(cv - dlo) <= kBdEps * (std::fabs(cv) + std::fabs(dlo));
                            const bool near_hi =
                                std::fabs(cv - dhi) <= kBdEps * (std::fabs(cv) + std::fabs(dhi));
                            if (!near_lo && !near_hi) continue;
                            const auto ax = static_cast<geom::Axis>(t);
                            on_bd = (near_lo && geom::cmp_axis_int(hp, bx.lo[t], ax) == 0) ||
                                    (near_hi && geom::cmp_axis_int(hp, bx.hi[t], ax) == 0);
                        }
                    } else {
                        for (int t = 0; t < 3 && !on_bd; ++t) {
                            const auto ax = static_cast<geom::Axis>(t);
                            on_bd = geom::cmp_axis_int(hp, bx.lo[t], ax) == 0 ||
                                    geom::cmp_axis_int(hp, bx.hi[t], ax) == 0;
                        }
                    }
                    outl.cls_pt.push_back(hp);
                    outl.cls_bd.push_back(on_bd ? 1 : 0);
                }
                for (std::uint32_t& v : outl.lraw_items) v = u_to_cid[lp_to_u[v]];
                outl.lkeys.clear();
                outl.lkeys.shrink_to_fit();
            });
            for (std::size_t m : tl_merged) st.merged_by_value += m;
        }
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
        std::size_t merged_across = 0;
        bool hashed_ok = false;
#if !defined(KRISITE_COUNT_PREDICATES)
        if (bd.size() >= 256) {
            const std::size_t n_bd = bd.size();
            std::vector<std::uint64_t> bd_hash(n_bd);
            std::vector<char> bd_hashed(n_bd);
            const std::size_t hchunks = (nthreads > 1 && n_bd >= 1024)
                                            ? std::min<std::size_t>(nthreads * 4, n_bd / 256)
                                            : 1;
            const auto hash_chunk = [&](std::size_t c, unsigned) {
                const std::size_t lo = (n_bd * c) / hchunks;
                const std::size_t hi = (n_bd * (c + 1)) / hchunks;
                geom::detail::hpoint_projective_hash_batch_get(
                    hi - lo,
                    [&](std::size_t i) noexcept -> const geom::HPointD& { return *bd[lo + i].p; },
                    bd_hash.data() + lo, bd_hashed.data() + lo);
            };
            if (hchunks > 1) {
                pool.run(hchunks, hash_chunk, 1);
            } else {
                hash_chunk(0, 0u);
            }
            bool any_unhashed = false;
            for (std::size_t i = 0; i < n_bd; ++i) {
                if (!bd_hashed[i]) {
                    any_unhashed = true;
                    break;
                }
            }
            if (!any_unhashed) {
                hashed_ok = true;
                std::size_t n_shards = 1;
                if (nthreads > 1 && n_bd >= 2048) {
                    while (n_shards < 256 && n_shards * 2 <= static_cast<std::size_t>(nthreads) * 2)
                        n_shards <<= 1;
                }
                const std::size_t shard_mask = n_shards - 1;
                std::vector<std::vector<std::uint32_t>> shard_ids(n_shards);
                for (std::size_t s = 0; s < n_shards; ++s) {
                    shard_ids[s].reserve(n_bd / n_shards + 16);
                }
                for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(n_bd); ++i) {
                    shard_ids[static_cast<std::size_t>(bd_hash[i] >> 56) & shard_mask].push_back(i);
                }
                std::vector<std::size_t> shard_merged(n_shards, 0);
                const auto dedup_bd_shard = [&](std::size_t sidx, unsigned) {
                    const auto& ids = shard_ids[sidx];
                    if (ids.empty()) return;
                    struct Slot {
                        std::uint64_t hash = 0;
                        std::uint32_t g = 0xFFFFFFFFu;
                    };
                    struct Grp {
                        std::uint32_t rep;
                        std::uint64_t min_lab;
                    };
                    std::size_t cap = 16;
                    while (cap < ids.size() * 2) cap <<= 1;
                    std::vector<Slot> tab(cap);
                    const std::size_t mask = cap - 1;
                    std::vector<Grp> grps;
                    grps.reserve(ids.size());
                    std::vector<std::uint32_t> local_grp(ids.size());
                    for (std::size_t idx = 0; idx < ids.size(); ++idx) {
                        const std::uint32_t bi = ids[idx];
                        const std::uint64_t h = bd_hash[bi];
                        std::size_t pos = static_cast<std::size_t>(h) & mask;
                        std::uint32_t found = 0xFFFFFFFFu;
                        while (true) {
                            const Slot& sl = tab[pos];
                            if (sl.g == 0xFFFFFFFFu) break;
                            if (sl.hash == h && geom::h_equal(*bd[grps[sl.g].rep].p, *bd[bi].p)) {
                                found = sl.g;
                                break;
                            }
                            pos = (pos + 1) & mask;
                        }
                        if (found == 0xFFFFFFFFu) {
                            const auto gid = static_cast<std::uint32_t>(grps.size());
                            grps.push_back(Grp{bi, bd[bi].lab});
                            tab[pos] = Slot{h, gid};
                            local_grp[idx] = gid;
                        } else {
                            if (bd[bi].lab < grps[found].min_lab) grps[found].min_lab = bd[bi].lab;
                            local_grp[idx] = found;
                        }
                    }
                    for (std::size_t idx = 0; idx < ids.size(); ++idx) {
                        const std::uint64_t lab = bd[ids[idx]].lab;
                        cls_lab[lab >> 32][lab & 0xffffffffu] = grps[local_grp[idx]].min_lab;
                    }
                    shard_merged[sidx] = ids.size() - grps.size();
                };
                if (n_shards > 1) {
                    pool.run(n_shards, dedup_bd_shard, 1);
                } else {
                    dedup_bd_shard(0, 0u);
                }
                for (std::size_t s = 0; s < n_shards; ++s) merged_across += shard_merged[s];
            }
        }
#endif
        if (!hashed_ok) {
            std::sort(bd.begin(), bd.end(),
                      [](const BdRef& a, const BdRef& b) { return geom::lex_less(*a.p, *b.p); });
        }
        st.ms_st_sort = std::chrono::duration<double, std::milli>(Clock::now() - t_p1).count();
        const auto t_p2 = Clock::now();
        if (!hashed_ok) {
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
    KRISITE_ALLOC_TAG(8);  // 重複の仕分け
    std::map<detail::RegionKey2, std::vector<std::size_t>> regions;
    std::vector<std::size_t> region_pick;
    std::vector<std::size_t> region_cnt;
    const bool fast_regions = (!use_cuts && !opt.verify_region_key);
    if (fast_regions) {
        const std::size_t nf = frags.size();
        std::vector<std::uint32_t> frag_ulen(nf, 0);
        const auto norm_lab = [&](std::size_t fi, unsigned) {
            const std::uint32_t b = lab_off[fi];
            const std::uint32_t e = lab_off[fi + 1];
            if (e - b < 3) return;
            auto it_b = lab_items.begin() + static_cast<std::ptrdiff_t>(b);
            auto it_e = lab_items.begin() + static_cast<std::ptrdiff_t>(e);
            std::sort(it_b, it_e);
            auto it_u = std::unique(it_b, it_e);
            frag_ulen[fi] = static_cast<std::uint32_t>(it_u - it_b);
        };
        if (nthreads > 1 && nf >= 512) {
            pool.run(nf, norm_lab);
        } else {
            for (std::size_t fi = 0; fi < nf; ++fi) norm_lab(fi, 0u);
        }
        std::vector<std::uint32_t> reg_fi;
        reg_fi.reserve(nf);
        for (std::uint32_t fi = 0; fi < static_cast<std::uint32_t>(nf); ++fi) {
            if (frag_ulen[fi] > 0) reg_fi.push_back(fi);
        }
        const auto same_key = [&](std::uint32_t a, std::uint32_t b) noexcept -> bool {
            if (frags[a].support != frags[b].support) return false;
            const std::uint32_t la = frag_ulen[a];
            if (la != frag_ulen[b]) return false;
            const std::uint64_t* pa = lab_items.data() + lab_off[a];
            const std::uint64_t* pb = lab_items.data() + lab_off[b];
            for (std::uint32_t i = 0; i < la; ++i) {
                if (pa[i] != pb[i]) return false;
            }
            return true;
        };
        const auto cmp_reg = [&](std::uint32_t a, std::uint32_t b) noexcept -> bool {
            if (frags[a].support != frags[b].support) return frags[a].support < frags[b].support;
            const std::uint32_t la = frag_ulen[a];
            const std::uint32_t lb = frag_ulen[b];
            const std::uint32_t lm = (la < lb) ? la : lb;
            const std::uint64_t* pa = lab_items.data() + lab_off[a];
            const std::uint64_t* pb = lab_items.data() + lab_off[b];
            for (std::uint32_t i = 0; i < lm; ++i) {
                if (pa[i] != pb[i]) return pa[i] < pb[i];
            }
            if (la != lb) return la < lb;
            if (frag_src[a] != frag_src[b]) return frag_src[a] < frag_src[b];
            if (frag_tag[a] != frag_tag[b]) return frag_tag[a] < frag_tag[b];
            return a < b;
        };
        const std::size_t nplanes = out.table.size();
        if (nthreads > 1 && reg_fi.size() >= 2048 && nplanes > 0) {
            const std::size_t nb =
                std::min<std::size_t>(static_cast<std::size_t>(nthreads) * 4, nplanes);
            auto bkt_of = [nb, nplanes](PlaneId sup) noexcept -> std::size_t {
                const std::size_t b = static_cast<std::size_t>(
                    (static_cast<std::uint64_t>(sup) * nb) / static_cast<std::uint64_t>(nplanes));
                return (b < nb) ? b : (nb - 1);
            };
            std::vector<std::size_t> b_cnt(nb, 0);
            for (std::uint32_t fi : reg_fi) ++b_cnt[bkt_of(frags[fi].support)];
            std::vector<std::size_t> b_off(nb + 1, 0);
            for (std::size_t b = 0; b < nb; ++b) b_off[b + 1] = b_off[b] + b_cnt[b];
            std::vector<std::size_t> b_pos(b_off.begin(),
                                           b_off.begin() + static_cast<std::ptrdiff_t>(nb));
            std::vector<std::uint32_t> sorted_fi(reg_fi.size());
            for (std::uint32_t fi : reg_fi) sorted_fi[b_pos[bkt_of(frags[fi].support)]++] = fi;
            pool.run(
                nb,
                [&](std::size_t b, unsigned) {
                    std::sort(sorted_fi.begin() + static_cast<std::ptrdiff_t>(b_off[b]),
                              sorted_fi.begin() + static_cast<std::ptrdiff_t>(b_off[b + 1]),
                              cmp_reg);
                },
                1);
            reg_fi.swap(sorted_fi);
        } else {
            std::sort(reg_fi.begin(), reg_fi.end(), cmp_reg);
        }
        region_pick.reserve(reg_fi.size());
        region_cnt.reserve(reg_fi.size());
        for (std::size_t i = 0; i < reg_fi.size();) {
            std::size_t j = i + 1;
            while (j < reg_fi.size() && same_key(reg_fi[i], reg_fi[j])) ++j;
            region_pick.push_back(reg_fi[i]);
            region_cnt.push_back(j - i);
            i = j;
        }
    } else {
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
                    regions[detail::RegionKey2{0, frags[fi].support, std::move(packed), np}]
                        .push_back(fi);
                }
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
    if (!fast_regions) {
        region_pick.reserve(regions.size());
        region_cnt.reserve(regions.size());
        for (const auto& kv : regions) {
            const std::size_t p = *std::min_element(
                kv.second.begin(), kv.second.end(), [&](std::size_t a, std::size_t b) {
                    return std::make_tuple(frag_src[a], frag_tag[a], a) <
                           std::make_tuple(frag_src[b], frag_tag[b], b);
                });
            region_pick.push_back(p);
            region_cnt.push_back(kv.second.size());
        }
    }
    if (opt.reverse_regions) {
        std::reverse(region_pick.begin(), region_pick.end());
        std::reverse(region_cnt.begin(), region_cnt.end());
    }
    const auto& region_order = region_pick;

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

    // ---- Step 1: 厳密位相巻き数伝播（定理 1 自己シェル＋定理 2 AABB 非交差パッチ）----
    // `opt.early_out` が有効かつ述語計数ビルドでないとき、90%+ の領域の厳密巻き数を
    // レイキャスト前に確定し、残りの衝突近傍領域のみ CPU / CUDA 分類へ渡す（100% ビット完全一致）。
    detail::PatchPropResult patch_prop;
#if !defined(KRISITE_COUNT_PREDICATES)
    const bool use_gpu_cls_direct = opt.use_gpu && gpu::available() && region_order.size() >= 512;
    if (!use_gpu_cls_direct && region_order.size() >= 64) {
        auto eval_rep_fn = [&](std::uint32_t rep_ri, std::size_t src_i2, std::int32_t* out_wf,
                               std::int32_t* out_wb) {
            const std::size_t rep_pick = region_pick[rep_ri];
            const Fragment& rf = frags[rep_pick];
            const geom::PlaneD& rpl = out.table.at(rf.support);
            PointCache* const rcache = opt.cache_points ? &tl_cache2[0] : nullptr;
            const PointCache* ro_cache = opt.cache_points ? &tl_cache[frag_tid[rep_pick]] : nullptr;
            const geom::HPointD rep_pt =
                interior_point(out.table, rf, rcache, &tl_stats2[0].interior, ro_cache);
            Wnd rv{};
            winding_split(
                out.sources[src_i2], rep_pt, rpl, &rv.w_other, &rv.c_front, &rv.c_back,
                ray_support(src_i2, &tl_stats2[0].ray_tri_tests, &tl_stats2[0].ray_tri_hits,
                            &tl_stats2[0].ray_tri_kept, &tl_stats2[0].ray_tri_aabb,
                            &tl_stats2[0].ray_tri_fwd, &tl_stats2[0].ray_tri_fwd_only,
                            &tl_stats2[0].ray_cheap_tests, tl_stats2[0].ray_cand_level));
            ++tl_stats2[0].raycasts;
            ++tl_stats2[0].regions;
            *out_wf = rv.w_other + rv.c_front;
            *out_wb = rv.w_other + rv.c_back;
        };
        patch_prop = detail::build_patch_propagation(
            out.sources, out.nsi, out.tag_exact, src_aabb, ray_planes, out.table, frags, frag_src,
            frag_tag, frag_forced, frag_forced_known, region_pick, pool, nthreads, eval_rep_fn);
    }
#endif

    // ---- CUDA GPU 分類バッチ（opt.use_gpu && gpu::available()）--------------
    // Step 1 有効時は未解決領域（unresolved_ris）のみをコンパクトに GPU へ投入する。
    std::vector<std::int32_t> gpu_wf, gpu_wb;
    std::vector<std::uint8_t> gpu_fb;
    std::vector<std::uint32_t> ri_to_gpu;
    bool gpu_cls_ok = false;
    const std::size_t gpu_n_reg =
        patch_prop.active ? patch_prop.unresolved_ris.size() : region_order.size();
    if (opt.use_gpu && gpu::available() && gpu_n_reg >= 512) {
        const std::size_t n_reg = gpu_n_reg;
        if (patch_prop.active) {
            ri_to_gpu.assign(region_order.size(), 0xFFFFFFFFu);
            for (std::uint32_t gi = 0; gi < static_cast<std::uint32_t>(n_reg); ++gi) {
                ri_to_gpu[patch_prop.unresolved_ris[gi]] = gi;
            }
        }
        std::vector<gpu::GpuSourceDesc> g_srcs(n_src);
        std::vector<geom::IPoint> g_verts;
        std::vector<mesh::Tri> g_tris;
        std::vector<geom::PlaneD> g_tplanes;
        std::vector<std::uint32_t> g_offsets;
        std::vector<gpu::GpuRayItem> g_items;
        std::size_t tot_v = 0, tot_t = 0, tot_off = 0, tot_it = 0;
        for (std::size_t s = 0; s < n_src; ++s) {
            tot_v += out.sources[s].vertices.size();
            tot_t += out.sources[s].triangles.size();
            if (opt.ray_index) {
                for (std::size_t ax = 0; ax < 3; ++ax) {
                    const RayIndex& ix = ray_index[s][ax];
                    if (!ix.ready()) continue;
                    for (std::size_t l = 0; l < ix.levels(); ++l) {
                        tot_off += ix.offsets_at(l).size();
                        tot_it += ix.items_vec_at(l).size();
                    }
                }
            }
        }
        g_verts.reserve(tot_v);
        g_tris.reserve(tot_t);
        g_tplanes.reserve(tot_t);
        g_offsets.reserve(tot_off);
        g_items.reserve(tot_it);
        for (std::size_t s = 0; s < n_src; ++s) {
            auto& sd = g_srcs[s];
            sd.vert_base = static_cast<std::uint32_t>(g_verts.size());
            sd.tri_base = static_cast<std::uint32_t>(g_tris.size());
            sd.tri_count = static_cast<std::uint32_t>(out.sources[s].triangles.size());
            g_verts.insert(g_verts.end(), out.sources[s].vertices.begin(),
                           out.sources[s].vertices.end());
            g_tris.insert(g_tris.end(), out.sources[s].triangles.begin(),
                          out.sources[s].triangles.end());
            g_tplanes.insert(g_tplanes.end(), ray_planes[s].begin(), ray_planes[s].end());
            if (opt.ray_index) {
                for (std::size_t ax = 0; ax < 3; ++ax) {
                    const RayIndex& ix = ray_index[s][ax];
                    auto& ad = sd.axis[ax];
                    if (!ix.ready()) continue;
                    ad.u0 = ix.origin_u();
                    ad.v0 = ix.origin_v();
                    ad.du0 = ix.step_u();
                    ad.dv0 = ix.step_v();
                    ad.res0 = ix.res0();
                    ad.n_levels = static_cast<std::uint32_t>(ix.levels());
                    for (std::size_t l = 0; l < ix.levels(); ++l) {
                        ad.level_res[l] = ix.res_at(l);
                        ad.level_off_base[l] = static_cast<std::uint32_t>(g_offsets.size());
                        ad.level_item_base[l] = static_cast<std::uint32_t>(g_items.size());
                        const auto& ov = ix.offsets_at(l);
                        g_offsets.insert(g_offsets.end(), ov.begin(), ov.end());
                        const auto& iv = ix.items_vec_at(l);
                        static_assert(sizeof(RayIndex::RayItem) == sizeof(gpu::GpuRayItem) &&
                                      std::is_trivially_copyable_v<RayIndex::RayItem>);
                        if (!iv.empty()) {
                            const std::size_t old_sz = g_items.size();
                            g_items.resize(old_sz + iv.size());
                            std::memcpy(g_items.data() + old_sz, iv.data(),
                                        iv.size() * sizeof(gpu::GpuRayItem));
                        }
                    }
                }
            }
        }
        std::vector<gpu::GpuRegionDesc> g_regs(n_reg);
        std::vector<std::uint32_t> g_edges;
        g_edges.reserve(n_reg * 4);
        std::vector<std::int32_t> g_forced(n_reg * n_src, 0);
        std::vector<std::uint8_t> g_fknown(n_reg * n_src, 0);
        for (std::size_t gi = 0; gi < n_reg; ++gi) {
            const std::size_t orig_ri =
                patch_prop.active ? static_cast<std::size_t>(patch_prop.unresolved_ris[gi]) : gi;
            const std::size_t pick = region_pick[orig_ri];
            const Fragment& f = frags[pick];
            auto& rd = g_regs[gi];
            rd.support = f.support;
            rd.edge_begin = static_cast<std::uint32_t>(g_edges.size());
            for (PlaneId ep : f.edge) g_edges.push_back(ep);
            rd.edge_end = static_cast<std::uint32_t>(g_edges.size());
            for (std::size_t s = 0; s < n_src; ++s) {
                if (patch_prop.active && patch_prop.known[orig_ri * n_src + s] != 0) {
                    g_forced[gi * n_src + s] = patch_prop.wf[orig_ri * n_src + s];
                    g_fknown[gi * n_src + s] = 1;
                } else {
                    g_forced[gi * n_src + s] = frag_forced[pick][s];
                    g_fknown[gi * n_src + s] =
                        static_cast<std::uint8_t>(frag_forced_known[pick][s]);
                }
            }
        }
        gpu_wf.resize(n_reg * n_src);
        gpu_wb.resize(n_reg * n_src);
        gpu_fb.resize(n_reg);
        gpu::GpuClassifyInput cin;
        cin.table_planes = out.table.data();
        cin.n_table_planes = out.table.size();
        cin.n_src = n_src;
        cin.sources = g_srcs.data();
        cin.all_verts = g_verts.data();
        cin.n_all_verts = g_verts.size();
        cin.all_tris = g_tris.data();
        cin.n_all_tris = g_tris.size();
        cin.all_tri_planes = g_tplanes.data();
        cin.all_offsets = g_offsets.data();
        cin.n_all_offsets = g_offsets.size();
        cin.all_items = g_items.data();
        cin.n_all_items = g_items.size();
        cin.n_reg = n_reg;
        cin.regions = g_regs.data();
        cin.reg_edges = g_edges.data();
        cin.n_reg_edges = g_edges.size();
        cin.forced = g_forced.data();
        cin.forced_known = g_fknown.data();
        gpu_cls_ok = gpu::classify_regions(cin, gpu_wf.data(), gpu_wb.data(), gpu_fb.data());
    }

    pool.run(region_order.size(), [&](std::size_t ri, unsigned tid) {
        KRISITE_ALLOC_TAG(9);  // 分類の準備（代表の選択、巻き数の器）
        ClTimer clt{opt.measure_classify, tl_cl[tid], Clock::now(), 0};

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
        // 同じ領域に複数の断片が載っていても、出力するのは 1 枚です（§5.4.1）。
        // **巻き数は source のメッシュから決まる**ので、どの断片を代表に取っても同じです。
        const std::size_t pick = region_pick[ri];
        const Fragment& f = frags[pick];
        const geom::PlaneD& refpl = out.table.at(f.support);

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
        const std::size_t pp_base = ri * n_src;
        bool all_pp_known = false;
        if (patch_prop.active) {
            all_pp_known = true;
            for (std::size_t i2 = 0; i2 < n_src; ++i2) {
                if (patch_prop.known[pp_base + i2] == 0) {
                    all_pp_known = false;
                    break;
                }
            }
        }
        const std::uint32_t gpu_idx =
            (!gpu_cls_ok) ? 0xFFFFFFFFu
                          : (patch_prop.active ? ri_to_gpu[ri] : static_cast<std::uint32_t>(ri));
        if (all_pp_known) {
            clt.mark(1);
            clt.mark(2);
            for (std::size_t i2 = 0; i2 < n_src; ++i2) {
                w_front[i2] = patch_prop.wf[pp_base + i2];
                w_back[i2] = patch_prop.wb[pp_base + i2];
            }
        } else if (gpu_idx != 0xFFFFFFFFu && gpu_fb[gpu_idx] == 0) {
            clt.mark(1);
            clt.mark(2);
            const std::size_t base_r = static_cast<std::size_t>(gpu_idx) * n_src;
            for (std::size_t i2 = 0; i2 < n_src; ++i2) {
                if (patch_prop.active && patch_prop.known[pp_base + i2] != 0) {
                    w_front[i2] = patch_prop.wf[pp_base + i2];
                    w_back[i2] = patch_prop.wb[pp_base + i2];
                } else {
                    w_front[i2] = gpu_wf[base_r + i2];
                    w_back[i2] = gpu_wb[base_r + i2];
                    if (frag_forced_known[pick][i2] == 0) {
                        ++st.raycasts;
                        ++st.regions;
                    }
                }
            }
        } else {
            bool need_point = false;
            for (std::size_t i2 = 0; i2 < n_src; ++i2) {
                const bool k_known = (patch_prop.active && patch_prop.known[pp_base + i2] != 0) ||
                                     (frag_forced_known[pick][i2] != 0);
                if (!k_known) need_point = true;
            }
            geom::HPointD rep{};
            clt.mark(1);
            {
                KRISITE_ALLOC_TAG(10);  // 代表点の構成
                if (need_point) {
                    const PointCache* ro_cache =
                        opt.cache_points ? &tl_cache[frag_tid[pick]] : nullptr;
                    rep = interior_point(out.table, f, cache, &st.interior, ro_cache);
                }
            }
            clt.mark(2);
            KRISITE_ALLOC_TAG(11);  // 分類のレイキャスト

            for (std::size_t i2 = 0; i2 < n_src; ++i2) {
                if (patch_prop.active && patch_prop.known[pp_base + i2] != 0) {
                    w_front[i2] = patch_prop.wf[pp_base + i2];
                    w_back[i2] = patch_prop.wb[pp_base + i2];
                    continue;
                }
                if (frag_forced_known[pick][i2] != 0) {
                    w_front[i2] = frag_forced[pick][i2];
                    w_back[i2] = frag_forced[pick][i2];
                    continue;
                }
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
                         region_cnt[ri]);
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
