// Krisite — Phase 9A 厳密 3D Delaunay 四面体化（外部依存ゼロ・無限頂点表現・SoS 厳密）
//
// 設計の特徴:
// 1. 仮想無限頂点 `kInf` による表現: 巨大な有限スーパー四面体を一切作らないため、
//    入力座標が kCoordMin..kCoordMax（b=21 / b=26 極値）でもビット幅オーバーフローゼロ。
// 2. Edelsbrunner–Mücke (1990) 厳密記号摂動 `insphere_sos`: 立方格子・共球点群でも
//    100% 厳密かつ大域一貫に四面体化し、退化による無限ループ・反転四面体を根絶。
// 3. 3D Morton 空間ソート + 可視性ウォーク + 星形空洞縮小ガード:
//    大規模点群でも高速（O(N log N)）・完全決定的・厳密停止保証。
#ifndef KRISITE_DELAUNAY_DELAUNAY3D_HPP
#define KRISITE_DELAUNAY_DELAUNAY3D_HPP

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <tuple>
#include <utility>
#include <vector>

#include "krisite/geom/plane.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/mesh/topology.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::delaunay {

/// 正の向き（`orient3d(v[0], v[1], v[2], v[3]) > 0`）を持つ四面体。
struct Tet {
    std::uint32_t v[4];
    constexpr std::uint32_t& operator[](std::size_t i) noexcept { return v[i]; }
    constexpr std::uint32_t operator[](std::size_t i) const noexcept { return v[i]; }
};

inline constexpr std::uint32_t kNoTet = 0xFFFFFFFFu;
inline constexpr std::uint32_t kInfVert = 0xFFFFFFFFu;

/// 四面体 (v0, v1, v2, v3)（orient3d > 0）において頂点 v[f] の対向面（外向き CCW）。
/// 4 面すべてが `orient3d(v[kTetFace[f][0]], v[kTetFace[f][1]], v[kTetFace[f][2]], v[f]) > 0`。
inline constexpr std::uint8_t kTetFace[4][3] = {
    {1, 3, 2},  // opposite v0
    {0, 2, 3},  // opposite v1
    {0, 3, 1},  // opposite v2
    {0, 1, 2},  // opposite v3
};

struct Delaunay3DStats {
    std::size_t input_points = 0;
    std::size_t unique_points = 0;
    std::size_t num_tets = 0;
    std::size_t num_hull_faces = 0;
    std::size_t walk_steps = 0;
    std::size_t insphere_calls = 0;
    std::size_t cavity_repairs = 0;
    double ms_total = 0.0;
};

struct Delaunay3D {
    /// 重複除去済みの一意頂点配列（辞書順正規化）
    std::vector<geom::IPoint> points;
    /// 入力添字 -> `points` 添字
    std::vector<std::uint32_t> input_to_unique;
    /// `points[i]` に対応する元の入力添字（最小）
    std::vector<std::uint32_t> unique_to_input;
    /// 全有限四面体（すべて厳密に `orient3d(v0, v1, v2, v3) > 0`）
    std::vector<Tet> tets;
    /// `neighbors[t][f]` = 四面体 `t` の頂点 `v[f]` の対向面に接する隣接四面体（凸包境界は
    /// `kNoTet`）
    std::vector<std::array<std::uint32_t, 4>> neighbors;
    /// 凸包境界面（外向き CCW、`orient3d(a, b, c, interior) > 0`）
    std::vector<mesh::Tri> hull_faces;
    /// 退化入力（4 点未満・共線・共平面）の場合 true
    bool degenerate = false;
    Delaunay3DStats stats{};

    /// 凸包メッシュ（頂点コンパクト化済み、閉 2-多様体 MF=1）を抽出する。
    mesh::TriMesh extract_convex_hull() const {
        mesh::TriMesh m;
        if (hull_faces.empty()) return m;
        std::vector<std::uint32_t> remap(points.size(), kNoTet);
        for (const mesh::Tri& f : hull_faces) {
            mesh::Tri t{};
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t u = f[k];
                if (remap[u] == kNoTet) {
                    remap[u] = static_cast<std::uint32_t>(m.vertices.size());
                    m.vertices.push_back(points[u]);
                }
                t[k] = remap[u];
            }
            m.triangles.push_back(t);
        }
        return m;
    }

    /// 四面体 `ti` の外接球中心（倍精度近似、Alpha Complex / Voronoi 用）。
    std::array<double, 3> circumcenter(std::uint32_t ti) const noexcept {
        const Tet& t = tets[ti];
        const geom::IPoint& a = points[t[0]];
        const geom::IPoint& b = points[t[1]];
        const geom::IPoint& c = points[t[2]];
        const geom::IPoint& d = points[t[3]];
        const double ba[3] = {static_cast<double>(b.x) - a.x, static_cast<double>(b.y) - a.y,
                              static_cast<double>(b.z) - a.z};
        const double ca[3] = {static_cast<double>(c.x) - a.x, static_cast<double>(c.y) - a.y,
                              static_cast<double>(c.z) - a.z};
        const double da[3] = {static_cast<double>(d.x) - a.x, static_cast<double>(d.y) - a.y,
                              static_cast<double>(d.z) - a.z};
        const double lb = ba[0] * ba[0] + ba[1] * ba[1] + ba[2] * ba[2];
        const double lc = ca[0] * ca[0] + ca[1] * ca[1] + ca[2] * ca[2];
        const double ld = da[0] * da[0] + da[1] * da[1] + da[2] * da[2];
        auto cross = [](const double u[3], const double v[3]) -> std::array<double, 3> {
            return {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
                    u[0] * v[1] - u[1] * v[0]};
        };
        const auto cd = cross(ca, da);
        const auto db = cross(da, ba);
        const auto bc = cross(ba, ca);
        const double denom = 2.0 * (ba[0] * cd[0] + ba[1] * cd[1] + ba[2] * cd[2]);
        if (denom == 0.0) {
            return {static_cast<double>(a.x), static_cast<double>(a.y), static_cast<double>(a.z)};
        }
        const double inv = 1.0 / denom;
        return {static_cast<double>(a.x) + (lb * cd[0] + lc * db[0] + ld * bc[0]) * inv,
                static_cast<double>(a.y) + (lb * cd[1] + lc * db[1] + ld * bc[1]) * inv,
                static_cast<double>(a.z) + (lb * cd[2] + lc * db[2] + ld * bc[2]) * inv};
    }

    /// 四面体 `ti` の外接球半径の 2 乗（倍精度近似）。
    double circumradius_sq(std::uint32_t ti) const noexcept {
        const auto cc = circumcenter(ti);
        const geom::IPoint& a = points[tets[ti][0]];
        const double dx = cc[0] - static_cast<double>(a.x);
        const double dy = cc[1] - static_cast<double>(a.y);
        const double dz = cc[2] - static_cast<double>(a.z);
        return dx * dx + dy * dy + dz * dz;
    }

    /// 全体積（倍精度: 全四面体の厳密符号付き体積の和）。
    double total_volume() const noexcept {
        double v6 = 0.0;
        for (const Tet& t : tets) {
            const geom::IPoint& a = points[t[0]];
            const geom::IPoint& b = points[t[1]];
            const geom::IPoint& c = points[t[2]];
            const geom::IPoint& d = points[t[3]];
            const double adx = static_cast<double>(a.x) - d.x;
            const double ady = static_cast<double>(a.y) - d.y;
            const double adz = static_cast<double>(a.z) - d.z;
            const double bdx = static_cast<double>(b.x) - d.x;
            const double bdy = static_cast<double>(b.y) - d.y;
            const double bdz = static_cast<double>(b.z) - d.z;
            const double cdx = static_cast<double>(c.x) - d.x;
            const double cdy = static_cast<double>(c.y) - d.y;
            const double cdz = static_cast<double>(c.z) - d.z;
            v6 += adx * (bdy * cdz - bdz * cdy) - ady * (bdx * cdz - bdz * cdx) +
                  adz * (bdx * cdy - bdy * cdx);
        }
        return v6 / 6.0;
    }

    /// Delaunay 不変条件の厳密自己検証:
    /// 1. 全四面体の厳密正向き (`orient3d > 0`)
    /// 2. 隣接対称性（内部面はちょうど 2 四面体が逆向き共有）
    /// 3. 凸包境界の閉 2-多様体性 (`check_topology().ok()`)
    /// 4. `exhaustive_insphere == true` のとき全 (tet, pt) 対で厳密 `insphere <= 0`
    bool verify(bool exhaustive_insphere = false) const {
        if (degenerate) return tets.empty() && hull_faces.empty();
        if (tets.empty() || tets.size() != neighbors.size()) return false;

        for (std::size_t ti = 0; ti < tets.size(); ++ti) {
            const Tet& t = tets[ti];
            if (geom::orient3d(points[t[0]], points[t[1]], points[t[2]], points[t[3]]) <= 0) {
                return false;
            }
            for (int f = 0; f < 4; ++f) {
                const std::uint32_t nb = neighbors[ti][f];
                if (nb == kNoTet) continue;
                if (nb >= tets.size() || nb == ti) return false;
                bool back = false;
                for (int g = 0; g < 4; ++g) {
                    if (neighbors[nb][g] == ti) {
                        back = true;
                        break;
                    }
                }
                if (!back) return false;
            }
        }
        if (!mesh::check_topology(extract_convex_hull().triangles).ok()) return false;

        if (exhaustive_insphere) {
            for (const Tet& t : tets) {
                for (std::uint32_t p = 0; p < static_cast<std::uint32_t>(points.size()); ++p) {
                    if (p == t[0] || p == t[1] || p == t[2] || p == t[3]) continue;
                    if (geom::insphere(points[t[0]], points[t[1]], points[t[2]], points[t[3]],
                                       points[p]) > 0) {
                        return false;
                    }
                }
            }
        }
        return true;
    }
};

namespace detail {

inline std::uint64_t split_by_3(std::uint32_t v) noexcept {
    std::uint64_t x = v & 0x1FFFFFull;  // 21 bits -> 63 bits
    x = (x | (x << 32)) & 0x1F00000000FFFFull;
    x = (x | (x << 16)) & 0x1F0000FF0000FFull;
    x = (x | (x << 8)) & 0x100F00F00F00F00Full;
    x = (x | (x << 4)) & 0x10C30C30C30C30C3ull;
    x = (x | (x << 2)) & 0x1249249249249249ull;
    return x;
}

inline std::uint64_t morton3d(std::uint32_t x, std::uint32_t y, std::uint32_t z) noexcept {
    return split_by_3(x) | (split_by_3(y) << 1) | (split_by_3(z) << 2);
}

inline geom::Axis dom_axis_plane(const geom::PlaneD& pl) noexcept {
    const auto ax = arith::is_negative(pl.a) ? arith::neg(pl.a) : pl.a;
    const auto ay = arith::is_negative(pl.b) ? arith::neg(pl.b) : pl.b;
    const auto az = arith::is_negative(pl.c) ? arith::neg(pl.c) : pl.c;
    if (arith::cmp(ax, ay) >= 0 && arith::cmp(ax, az) >= 0) return geom::Axis::X;
    if (arith::cmp(ay, az) >= 0) return geom::Axis::Y;
    return geom::Axis::Z;
}

inline int incircle_sos_axis(const geom::IPoint& a, const geom::IPoint& b, const geom::IPoint& c,
                             const geom::IPoint& d, std::uint32_t ia, std::uint32_t ib,
                             std::uint32_t ic, std::uint32_t id, geom::Axis along) noexcept {
    switch (along) {
        case geom::Axis::X:
            return geom::incircle_sos(a.y, a.z, b.y, b.z, c.y, c.z, d.y, d.z, ia, ib, ic, id);
        case geom::Axis::Y:
            return geom::incircle_sos(a.z, a.x, b.z, b.x, c.z, c.x, d.z, d.x, ia, ib, ic, id);
        case geom::Axis::Z:
            return geom::incircle_sos(a.x, a.y, b.x, b.y, c.x, c.y, d.x, d.y, ia, ib, ic, id);
    }
    return 0;
}

}  // namespace detail

/// 厳密 3D Delaunay 四面体化（入力点列 → 有限四面体・隣接表・厳密凸包）。
inline Delaunay3D delaunay_3d(const std::vector<geom::IPoint>& input_pts) {
    using Clock = std::chrono::steady_clock;
    const auto t_start = Clock::now();

    Delaunay3D res;
    res.stats.input_points = input_pts.size();
    const std::size_t n_in = input_pts.size();
    if (n_in < 4) {
        res.degenerate = true;
        return res;
    }

    // 1. 決定論的重複除去（辞書順正規化 + input_to_unique 構築）
    std::vector<std::uint32_t> lex(n_in);
    std::iota(lex.begin(), lex.end(), std::uint32_t{0});
    std::sort(lex.begin(), lex.end(), [&](std::uint32_t i, std::uint32_t j) {
        const geom::IPoint& a = input_pts[i];
        const geom::IPoint& b = input_pts[j];
        return std::tie(a.x, a.y, a.z, i) < std::tie(b.x, b.y, b.z, j);
    });
    res.input_to_unique.resize(n_in, 0);
    res.points.reserve(n_in);
    res.unique_to_input.reserve(n_in);
    for (std::uint32_t idx : lex) {
        if (!res.points.empty() && res.points.back().x == input_pts[idx].x &&
            res.points.back().y == input_pts[idx].y && res.points.back().z == input_pts[idx].z) {
            res.input_to_unique[idx] = static_cast<std::uint32_t>(res.points.size() - 1);
            continue;
        }
        const std::uint32_t uid = static_cast<std::uint32_t>(res.points.size());
        res.points.push_back(input_pts[idx]);
        res.unique_to_input.push_back(idx);
        res.input_to_unique[idx] = uid;
    }
    const std::uint32_t n = static_cast<std::uint32_t>(res.points.size());
    res.stats.unique_points = n;
    if (n < 4) {
        res.degenerate = true;
        return res;
    }
    const auto& pts = res.points;

    // 2. 3D Morton 空間ソート順（局所性を最大化しウォークを定数ホップ化）
    std::int64_t minx = pts[0].x, maxx = pts[0].x;
    std::int64_t miny = pts[0].y, maxy = pts[0].y;
    std::int64_t minz = pts[0].z, maxz = pts[0].z;
    for (std::uint32_t i = 1; i < n; ++i) {
        if (pts[i].x < minx) minx = pts[i].x;
        if (pts[i].x > maxx) maxx = pts[i].x;
        if (pts[i].y < miny) miny = pts[i].y;
        if (pts[i].y > maxy) maxy = pts[i].y;
        if (pts[i].z < minz) minz = pts[i].z;
        if (pts[i].z > maxz) maxz = pts[i].z;
    }
    const std::uint64_t span = static_cast<std::uint64_t>(
        std::max({maxx - minx, maxy - miny, maxz - minz, std::int64_t{1}}));
    unsigned shift = 0;
    while ((span >> shift) >= (std::uint64_t{1} << 21)) ++shift;

    std::vector<std::pair<std::uint64_t, std::uint32_t>> morder(n);
    for (std::uint32_t i = 0; i < n; ++i) {
        const std::uint32_t ux =
            static_cast<std::uint32_t>((static_cast<std::int64_t>(pts[i].x) - minx) >> shift);
        const std::uint32_t uy =
            static_cast<std::uint32_t>((static_cast<std::int64_t>(pts[i].y) - miny) >> shift);
        const std::uint32_t uz =
            static_cast<std::uint32_t>((static_cast<std::int64_t>(pts[i].z) - minz) >> shift);
        morder[i] = {detail::morton3d(ux, uy, uz), i};
    }
    std::sort(morder.begin(), morder.end());

    // 3. 非退化な初期四面体 (p0, p1, p2, p3) を選択
    const std::uint32_t p0 = morder[0].second;
    const std::uint32_t p1 = morder[1].second;
    std::uint32_t p2 = kNoTet, p3 = kNoTet;
    for (std::uint32_t k = 2; k < n; ++k) {
        const std::uint32_t cand = morder[k].second;
        if (!geom::is_degenerate(geom::plane_from_triangle(pts[p0], pts[p1], pts[cand]))) {
            p2 = cand;
            break;
        }
    }
    if (p2 == kNoTet) {
        res.degenerate = true;
        return res;
    }
    for (std::uint32_t k = 2; k < n; ++k) {
        const std::uint32_t cand = morder[k].second;
        if (cand == p2) continue;
        if (geom::orient3d(pts[p0], pts[p1], pts[p2], pts[cand]) != 0) {
            p3 = cand;
            break;
        }
    }
    if (p3 == kNoTet) {
        res.degenerate = true;
        return res;
    }
    std::uint32_t ip0 = p0, ip1 = p1, ip2 = p2, ip3 = p3;
    if (geom::orient3d(pts[ip0], pts[ip1], pts[ip2], pts[ip3]) < 0) std::swap(ip2, ip3);

    // 4. 無限頂点付き四面体プール（削除スロットはフリーリスト再利用）
    //    規約: 無限四面体は常に v[3] == kInfVert とし、外向き凸包面は (v[0], v[2], v[1])。
    struct RawTet {
        std::uint32_t v[4];
        std::uint32_t nbr[4];
        bool alive = true;
        bool is_inf() const noexcept { return v[3] == kInfVert; }
    };
    std::vector<RawTet> pool;
    pool.reserve(static_cast<std::size_t>(n) * 7 + 32);
    std::vector<std::uint32_t> free_list;

    auto alloc_tet = [&](std::uint32_t a, std::uint32_t b, std::uint32_t c,
                         std::uint32_t d) -> std::uint32_t {
        RawTet rt{{a, b, c, d}, {kNoTet, kNoTet, kNoTet, kNoTet}, true};
        if (!free_list.empty()) {
            const std::uint32_t id = free_list.back();
            free_list.pop_back();
            pool[id] = rt;
            return id;
        }
        const std::uint32_t id = static_cast<std::uint32_t>(pool.size());
        pool.push_back(rt);
        return id;
    };

    // 初期有限四面体 T0 と 4 個の無限四面体を生成
    const std::uint32_t t0 = alloc_tet(ip0, ip1, ip2, ip3);
    std::uint32_t tinfs[4];
    for (int f = 0; f < 4; ++f) {
        const std::uint32_t a = pool[t0].v[kTetFace[f][0]];
        const std::uint32_t b = pool[t0].v[kTetFace[f][1]];
        const std::uint32_t c = pool[t0].v[kTetFace[f][2]];
        // T0 の外向き面 (a, b, c) に対し無限四面体は (a, c, b, kInfVert)
        tinfs[f] = alloc_tet(a, c, b, kInfVert);
        pool[t0].nbr[f] = tinfs[f];
        pool[tinfs[f]].nbr[3] = t0;
    }
    // 無限四面体同士の 6 側面を接続
    {
        struct FKey {
            std::uint32_t a, b, c;
            std::uint32_t tid;
            std::uint8_t f;
        };
        std::vector<FKey> fks;
        for (int i = 0; i < 4; ++i) {
            const std::uint32_t tid = tinfs[i];
            for (int f = 0; f < 3; ++f) {
                std::uint32_t u[3] = {pool[tid].v[kTetFace[f][0]], pool[tid].v[kTetFace[f][1]],
                                      pool[tid].v[kTetFace[f][2]]};
                std::sort(u, u + 3);
                fks.push_back(FKey{u[0], u[1], u[2], tid, static_cast<std::uint8_t>(f)});
            }
        }
        std::sort(fks.begin(), fks.end(), [](const FKey& x, const FKey& y) {
            return std::tie(x.a, x.b, x.c) < std::tie(y.a, y.b, y.c);
        });
        for (std::size_t i = 0; i + 1 < fks.size(); ++i) {
            if (fks[i].a == fks[i + 1].a && fks[i].b == fks[i + 1].b && fks[i].c == fks[i + 1].c) {
                pool[fks[i].tid].nbr[fks[i].f] = fks[i + 1].tid;
                pool[fks[i + 1].tid].nbr[fks[i + 1].f] = fks[i].tid;
            }
        }
    }

    // 厳密外接球判定（有限は insphere_sos、無限は半空間 orient3d + 共平面 2D incircle_sos）
    auto in_circumsphere = [&](std::uint32_t tid, std::uint32_t p) -> bool {
        ++res.stats.insphere_calls;
        const RawTet& t = pool[tid];
        if (!t.is_inf()) {
            return geom::insphere_sos(pts[t.v[0]], pts[t.v[1]], pts[t.v[2]], pts[t.v[3]], pts[p],
                                      t.v[0], t.v[1], t.v[2], t.v[3], p) > 0;
        }
        // 無限四面体 (v0, v1, v2, kInfVert): 外向き凸包面は (a, b, c) = (v0, v2, v1)
        const std::uint32_t a = t.v[0], b = t.v[2], c = t.v[1];
        const int o = geom::orient3d(pts[a], pts[b], pts[c], pts[p]);
        if (o < 0) return true;   // 凸包面の厳密外側 → 無限外接球の内部
        if (o > 0) return false;  // 凸包面の厳密内側 → 無限外接球の外部
        // 共平面: 面の主軸投影における 2D 外接円判定（同一 SoS 摂動）
        const geom::PlaneD pl = geom::plane_from_triangle(pts[a], pts[b], pts[c]);
        const geom::Axis dom = detail::dom_axis_plane(pl);
        const int ns = (dom == geom::Axis::X)   ? arith::sign(pl.a)
                       : (dom == geom::Axis::Y) ? arith::sign(pl.b)
                                                : arith::sign(pl.c);
        return ns * detail::incircle_sos_axis(pts[a], pts[b], pts[c], pts[p], a, b, c, p, dom) > 0;
    };

    // 5. 逐次 Bowyer–Watson 挿入ループ
    std::uint32_t last_finite = t0;
    std::vector<std::uint32_t> cav_mark;
    std::uint32_t epoch = 0;

    std::vector<std::uint32_t> cavity;
    std::vector<std::uint32_t> in_cav_list;
    struct BndFace {
        std::uint32_t v[3];    // keep_t の外向き面（空洞側へ向く）
        std::uint32_t keep_t;  // 空洞外の保持四面体
        std::uint8_t keep_f;   // keep_t の面番号
        std::uint32_t cav_t;   // 空洞側の四面体
    };
    std::vector<BndFace> bnd;
    struct GlueRec {
        std::uint32_t u, v;  // 無向辺 (u < v)
        std::uint32_t tid;
        std::uint8_t f;
    };
    std::vector<GlueRec> glues;

    for (std::uint32_t k = 0; k < n; ++k) {
        const std::uint32_t p = morder[k].second;
        if (p == ip0 || p == ip1 || p == ip2 || p == ip3) continue;

        // 5a. 可視性ウォークで点 p を含む（または外側の）シード四面体を O(1) ホップ探索
        std::uint32_t cur = last_finite;
        if (cur >= pool.size() || !pool[cur].alive) {
            cur = kNoTet;
            for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(pool.size()); ++i) {
                if (pool[i].alive && !pool[i].is_inf()) {
                    cur = i;
                    break;
                }
            }
        }
        std::uint32_t seed = kNoTet;
        const std::size_t max_walk = pool.size() + 64;
        for (std::size_t step = 0; step < max_walk && cur != kNoTet; ++step) {
            ++res.stats.walk_steps;
            const RawTet& ct = pool[cur];
            if (ct.is_inf()) {
                if (in_circumsphere(cur, p)) seed = cur;
                break;
            }
            int next_f = -1;
            for (int f = 0; f < 4; ++f) {
                const std::uint32_t a = ct.v[kTetFace[f][0]];
                const std::uint32_t b = ct.v[kTetFace[f][1]];
                const std::uint32_t c = ct.v[kTetFace[f][2]];
                if (geom::orient3d(pts[a], pts[b], pts[c], pts[p]) < 0) {
                    next_f = f;
                    break;
                }
            }
            if (next_f < 0) {
                // p は有限四面体 cur の内部または境界上 → 必ず外接球内
                seed = cur;
                break;
            }
            cur = ct.nbr[next_f];
        }
        // 安全フォールバック（万一の循環や共平面到達でも停止保証）
        if (seed == kNoTet || !in_circumsphere(seed, p)) {
            seed = kNoTet;
            for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(pool.size()); ++i) {
                if (pool[i].alive && in_circumsphere(i, p)) {
                    seed = i;
                    break;
                }
            }
        }
        if (seed == kNoTet) continue;  // 起こり得ないが安全停止

        // 5b. BFS で空洞（in_circumsphere == true な連結四面体群）を収集
        ++epoch;
        if (cav_mark.size() < pool.size()) cav_mark.resize(pool.size(), 0);
        cavity.clear();
        cavity.push_back(seed);
        cav_mark[seed] = epoch;
        for (std::size_t ci = 0; ci < cavity.size(); ++ci) {
            const std::uint32_t tid = cavity[ci];
            for (int f = 0; f < 4; ++f) {
                const std::uint32_t nb = pool[tid].nbr[f];
                if (nb == kNoTet || !pool[nb].alive || cav_mark[nb] == epoch) continue;
                if (in_circumsphere(nb, p)) {
                    cav_mark[nb] = epoch;
                    cavity.push_back(nb);
                }
            }
        }

        // 5c. 星形空洞修復（共平面・共球タイブレークによる零体積/反転四面体を 100% 根絶）
        //     すべての境界有限面 (a, b, c)（keep_t 外向き）が orient3d(a, b, c, p) < 0 となるまで
        //     (1) keep_t が無限かつ orient3d == 0 なら keep_t を空洞へ編入
        //     (2) 有限面の orient3d >= 0 なら cav_t を空洞から除外（最大 |cavity| 回で必停止）
        bool repaired = true;
        for (std::size_t guard = 0; repaired && guard < cavity.size() + 16; ++guard) {
            repaired = false;
            for (std::size_t ci = 0; ci < cavity.size(); ++ci) {
                const std::uint32_t tid = cavity[ci];
                if (cav_mark[tid] != epoch) continue;
                for (int f = 0; f < 4; ++f) {
                    const std::uint32_t nb = pool[tid].nbr[f];
                    if (nb == kNoTet || !pool[nb].alive || cav_mark[nb] == epoch) continue;
                    // nb 側（keep_t）の対応面番号を探す
                    int nf = -1;
                    for (int g = 0; g < 4; ++g) {
                        if (pool[nb].nbr[g] == tid) {
                            nf = g;
                            break;
                        }
                    }
                    if (nf < 0) continue;
                    const std::uint32_t a = pool[nb].v[kTetFace[nf][0]];
                    const std::uint32_t b = pool[nb].v[kTetFace[nf][1]];
                    const std::uint32_t c = pool[nb].v[kTetFace[nf][2]];
                    if (a == kInfVert || b == kInfVert || c == kInfVert) continue;
                    const int o = geom::orient3d(pts[a], pts[b], pts[c], pts[p]);
                    if (o == 0 && pool[nb].is_inf()) {
                        cav_mark[nb] = epoch;
                        cavity.push_back(nb);
                        ++res.stats.cavity_repairs;
                        repaired = true;
                        break;
                    } else if (o >= 0 && tid != seed) {
                        cav_mark[tid] = 0;
                        ++res.stats.cavity_repairs;
                        repaired = true;
                        break;
                    }
                }
            }
        }

        // 5d. 空洞境界面を抽出し、空洞四面体を解放
        bnd.clear();
        for (std::uint32_t tid : cavity) {
            if (cav_mark[tid] != epoch) continue;
            for (int f = 0; f < 4; ++f) {
                const std::uint32_t nb = pool[tid].nbr[f];
                if (nb == kNoTet || !pool[nb].alive || cav_mark[nb] == epoch) continue;
                std::uint8_t nf = 0;
                for (std::uint8_t g = 0; g < 4; ++g) {
                    if (pool[nb].nbr[g] == tid) {
                        nf = g;
                        break;
                    }
                }
                BndFace bf{};
                bf.v[0] = pool[nb].v[kTetFace[nf][0]];
                bf.v[1] = pool[nb].v[kTetFace[nf][1]];
                bf.v[2] = pool[nb].v[kTetFace[nf][2]];
                bf.keep_t = nb;
                bf.keep_f = nf;
                bf.cav_t = tid;
                bnd.push_back(bf);
            }
        }
        for (std::uint32_t tid : cavity) {
            if (cav_mark[tid] != epoch) continue;
            pool[tid].alive = false;
            free_list.push_back(tid);
        }

        // 5e. 各境界面と点 p を結ぶ新四面体を生成し、内部側面を O(B log B) で接続
        glues.clear();
        glues.reserve(bnd.size() * 3);
        for (const BndFace& bf : bnd) {
            const std::uint32_t a = bf.v[0], b = bf.v[1], c = bf.v[2];
            std::uint32_t nt = kNoTet;
            if (a != kInfVert && b != kInfVert && c != kInfVert) {
                // 有限境界面: orient3d(a, b, c, p) < 0 => orient3d(a, c, b, p) > 0
                nt = alloc_tet(a, c, b, p);
                pool[nt].nbr[3] = bf.keep_t;
                pool[bf.keep_t].nbr[bf.keep_f] = nt;
                last_finite = nt;
                // 残り 3 面 (f=0,1,2) はすべて p を含む
                for (std::uint8_t f = 0; f < 3; ++f) {
                    std::uint32_t e0 = pool[nt].v[kTetFace[f][0]];
                    std::uint32_t e1 = pool[nt].v[kTetFace[f][1]];
                    std::uint32_t e2 = pool[nt].v[kTetFace[f][2]];
                    // p 以外の 2 頂点を無向辺キーとする
                    std::uint32_t u = (e0 == p) ? e1 : e0;
                    std::uint32_t v = (e2 == p) ? e1 : ((e0 == p) ? e2 : e2);
                    if (e1 == p) {
                        u = e0;
                        v = e2;
                    }
                    if (u > v) std::swap(u, v);
                    glues.push_back(GlueRec{u, v, nt, f});
                }
            } else {
                // 無限境界面: kInfVert が末尾に来るよう巡回シフト -> (u, v, kInfVert)
                std::uint32_t u = 0, v = 0;
                if (a == kInfVert) {
                    u = b;
                    v = c;
                } else if (b == kInfVert) {
                    u = c;
                    v = a;
                } else {
                    u = a;
                    v = b;
                }
                // 新無限四面体 (u, v, p, kInfVert): 対向面 kTetFace[2] = (u, kInfVert, v) が keep_t
                // に一致
                nt = alloc_tet(u, v, p, kInfVert);
                pool[nt].nbr[2] = bf.keep_t;
                pool[bf.keep_t].nbr[bf.keep_f] = nt;
                // 残り 3 面 (f=0, 1, 3): すべて p を含む
                const std::uint8_t rem_f[3] = {0, 1, 3};
                for (std::uint8_t f : rem_f) {
                    std::uint32_t e0 = pool[nt].v[kTetFace[f][0]];
                    std::uint32_t e1 = pool[nt].v[kTetFace[f][1]];
                    std::uint32_t e2 = pool[nt].v[kTetFace[f][2]];
                    std::uint32_t g0 = 0, g1 = 0;
                    if (e0 == p) {
                        g0 = e1;
                        g1 = e2;
                    } else if (e1 == p) {
                        g0 = e0;
                        g1 = e2;
                    } else {
                        g0 = e0;
                        g1 = e1;
                    }
                    if (g0 > g1) std::swap(g0, g1);
                    glues.push_back(GlueRec{g0, g1, nt, f});
                }
            }
        }

        std::sort(glues.begin(), glues.end(), [](const GlueRec& x, const GlueRec& y) {
            return std::tie(x.u, x.v) < std::tie(y.u, y.v);
        });
        for (std::size_t i = 0; i + 1 < glues.size(); ++i) {
            if (glues[i].u == glues[i + 1].u && glues[i].v == glues[i + 1].v) {
                pool[glues[i].tid].nbr[glues[i].f] = glues[i + 1].tid;
                pool[glues[i + 1].tid].nbr[glues[i + 1].f] = glues[i].tid;
            }
        }
    }

    // 6. 有限四面体・隣接表・厳密凸包面をコンパクト抽出
    std::vector<std::uint32_t> old_to_new(pool.size(), kNoTet);
    std::size_t n_fin = 0;
    for (std::size_t i = 0; i < pool.size(); ++i) {
        if (pool[i].alive && !pool[i].is_inf()) {
            old_to_new[i] = static_cast<std::uint32_t>(n_fin++);
        }
    }
    res.tets.resize(n_fin);
    res.neighbors.resize(n_fin);
    for (std::size_t i = 0; i < pool.size(); ++i) {
        if (!pool[i].alive) continue;
        if (!pool[i].is_inf()) {
            const std::uint32_t ni = old_to_new[i];
            res.tets[ni] = Tet{{pool[i].v[0], pool[i].v[1], pool[i].v[2], pool[i].v[3]}};
            for (int f = 0; f < 4; ++f) {
                const std::uint32_t nb = pool[i].nbr[f];
                res.neighbors[ni][f] = (nb != kNoTet && pool[nb].alive && !pool[nb].is_inf())
                                           ? old_to_new[nb]
                                           : kNoTet;
            }
        } else {
            // 無限四面体 (v0, v1, v2, kInfVert) の外向き凸包面は (v0, v2, v1)
            res.hull_faces.push_back(mesh::Tri{pool[i].v[0], pool[i].v[2], pool[i].v[1]});
        }
    }

    res.stats.num_tets = res.tets.size();
    res.stats.num_hull_faces = res.hull_faces.size();
    res.stats.ms_total = std::chrono::duration<double, std::milli>(Clock::now() - t_start).count();
    return res;
}

}  // namespace krisite::delaunay

#endif  // KRISITE_DELAUNAY_DELAUNAY3D_HPP
