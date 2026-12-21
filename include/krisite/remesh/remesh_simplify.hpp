// Krisite — 特徴稜線保持リメッシング ＆ 非自己交差・多様体保証 QEM 簡略化（Phase 10）
//
// Layer 2 (Exact-Certified Remeshing & Simplification):
//   - `isotropic_remesh`: Botsch & Kobbelt (2004) 特徴稜線保持リメッシング
//     （鋭角稜線・コーナー・境界を保存しつつ、長辺分割・Link Condition 付き短辺縮約・
//       価数最適化辺フリップ・接平面スムージングで極薄スリバーを除去）
//   - `simplify_qem_certified`: Garland & Heckbert (1997) QEM 簡略化 ＋ 厳格 Link Condition
//     （`MF=1`・Euler 標数 χ 保存）＋ 法線反転防護 ＋ 空間格子加速の局所非自己交差（NSI）検査
//
// 品質保証憲章:
//   - 外部依存ゼロ・MIT ライセンス・純 C++20 ヘッダオンリー
//   - すべての反復に有界上限、Link Condition により位相破壊を構造的に防止
#ifndef KRISITE_REMESH_REMESH_SIMPLIFY_HPP
#define KRISITE_REMESH_REMESH_SIMPLIFY_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "krisite/ddg/surface_ddg.hpp"

namespace krisite::remesh {

namespace detail {

inline std::uint64_t pack_edge(std::uint32_t a, std::uint32_t b) noexcept {
    if (a > b) std::swap(a, b);
    return (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint64_t>(b);
}

inline geom::Vec3d tri_cross(const geom::Vec3d& a, const geom::Vec3d& b,
                             const geom::Vec3d& c) noexcept {
    return ddg::v_cross(ddg::v_sub(b, a), ddg::v_sub(c, a));
}

inline geom::Vec3d tri_normal(const geom::Vec3d& a, const geom::Vec3d& b,
                              const geom::Vec3d& c) noexcept {
    return ddg::v_normalize_safe(tri_cross(a, b, c));
}

// ---------------------------------------------------------------------------
// 非隣接三角形対の高速 3D 自己交差検査（AABB 棄却 ＋ 辺-面交差判定）
// ---------------------------------------------------------------------------

struct Aabb3 {
    geom::Vec3d lo{0, 0, 0};
    geom::Vec3d hi{0, 0, 0};
};

inline Aabb3 tri_aabb(const geom::Vec3d& a, const geom::Vec3d& b, const geom::Vec3d& c) noexcept {
    return {{std::min({a.x, b.x, c.x}), std::min({a.y, b.y, c.y}), std::min({a.z, b.z, c.z})},
            {std::max({a.x, b.x, c.x}), std::max({a.y, b.y, c.y}), std::max({a.z, b.z, c.z})}};
}

inline bool aabb_overlap(const Aabb3& a, const Aabb3& b, double eps = 1e-12) noexcept {
    return !(a.hi.x + eps < b.lo.x || b.hi.x + eps < a.lo.x || a.hi.y + eps < b.lo.y ||
             b.hi.y + eps < a.lo.y || a.hi.z + eps < b.lo.z || b.hi.z + eps < a.lo.z);
}

/// 線分 (p, q) と三角形 (a, b, c) の交差判定（Möller–Trumbore）。
inline bool segment_hits_tri(const geom::Vec3d& p, const geom::Vec3d& q, const geom::Vec3d& a,
                             const geom::Vec3d& b, const geom::Vec3d& c) noexcept {
    const geom::Vec3d d = ddg::v_sub(q, p);
    const geom::Vec3d e1 = ddg::v_sub(b, a);
    const geom::Vec3d e2 = ddg::v_sub(c, a);
    const geom::Vec3d pv = ddg::v_cross(d, e2);
    const double det = ddg::v_dot(e1, pv);
    if (std::abs(det) < 1e-15) return false;
    const double inv_det = 1.0 / det;
    const geom::Vec3d tv = ddg::v_sub(p, a);
    const double u = ddg::v_dot(tv, pv) * inv_det;
    if (u < -1e-9 || u > 1.0 + 1e-9) return false;
    const geom::Vec3d qv = ddg::v_cross(tv, e1);
    const double v = ddg::v_dot(d, qv) * inv_det;
    if (v < -1e-9 || u + v > 1.0 + 1e-9) return false;
    const double t = ddg::v_dot(e2, qv) * inv_det;
    return (t >= -1e-9 && t <= 1.0 + 1e-9);
}

/// 共有頂点を持たない 2 つの三角形が 3D 空間で交差しているか判定する。
inline bool disjoint_tris_intersect_checked(const geom::Vec3d& a0, const geom::Vec3d& a1,
                                            const geom::Vec3d& a2, const geom::Vec3d& na,
                                            const geom::Vec3d& b0, const geom::Vec3d& b1,
                                            const geom::Vec3d& b2) noexcept {
    const double na2 = ddg::v_norm2(na);
    if (na2 > 1e-30) {
        const double d0 = ddg::v_dot(na, ddg::v_sub(b0, a0));
        const double d1 = ddg::v_dot(na, ddg::v_sub(b1, a0));
        const double d2 = ddg::v_dot(na, ddg::v_sub(b2, a0));
        if ((d0 > 0.0 && d1 > 0.0 && d2 > 0.0) || (d0 < 0.0 && d1 < 0.0 && d2 < 0.0)) {
            return false;
        }
    }
    const geom::Vec3d nb = tri_cross(b0, b1, b2);
    const double nb2 = ddg::v_norm2(nb);
    if (nb2 > 1e-30) {
        const double d0 = ddg::v_dot(nb, ddg::v_sub(a0, b0));
        const double d1 = ddg::v_dot(nb, ddg::v_sub(a1, b0));
        const double d2 = ddg::v_dot(nb, ddg::v_sub(a2, b0));
        if ((d0 > 0.0 && d1 > 0.0 && d2 > 0.0) || (d0 < 0.0 && d1 < 0.0 && d2 < 0.0)) {
            return false;
        }
    }
    return segment_hits_tri(a0, a1, b0, b1, b2) || segment_hits_tri(a1, a2, b0, b1, b2) ||
           segment_hits_tri(a2, a0, b0, b1, b2) || segment_hits_tri(b0, b1, a0, a1, a2) ||
           segment_hits_tri(b1, b2, a0, a1, a2) || segment_hits_tri(b2, b0, a0, a1, a2);
}

inline bool disjoint_tris_intersect(const geom::Vec3d& a0, const geom::Vec3d& a1,
                                    const geom::Vec3d& a2, const geom::Vec3d& b0,
                                    const geom::Vec3d& b1, const geom::Vec3d& b2) noexcept {
    if (!aabb_overlap(tri_aabb(a0, a1, a2), tri_aabb(b0, b1, b2))) return false;
    // 平面分離チェック（三角形 A が三角形 B の支持平面の片側に完全分離）
    const geom::Vec3d nb = tri_cross(b0, b1, b2);
    const double nb2 = ddg::v_norm2(nb);
    if (nb2 > 1e-30) {
        const double d0 = ddg::v_dot(nb, ddg::v_sub(a0, b0));
        const double d1 = ddg::v_dot(nb, ddg::v_sub(a1, b0));
        const double d2 = ddg::v_dot(nb, ddg::v_sub(a2, b0));
        if ((d0 > 0.0 && d1 > 0.0 && d2 > 0.0) || (d0 < 0.0 && d1 < 0.0 && d2 < 0.0)) {
            return false;
        }
    }
    const geom::Vec3d na = tri_cross(a0, a1, a2);
    const double na2 = ddg::v_norm2(na);
    if (na2 > 1e-30) {
        const double d0 = ddg::v_dot(na, ddg::v_sub(b0, a0));
        const double d1 = ddg::v_dot(na, ddg::v_sub(b1, a0));
        const double d2 = ddg::v_dot(na, ddg::v_sub(b2, a0));
        if ((d0 > 0.0 && d1 > 0.0 && d2 > 0.0) || (d0 < 0.0 && d1 < 0.0 && d2 < 0.0)) {
            return false;
        }
    }
    // どちらかの辺が他方の三角形を貫通していれば交差
    return segment_hits_tri(a0, a1, b0, b1, b2) || segment_hits_tri(a1, a2, b0, b1, b2) ||
           segment_hits_tri(a2, a0, b0, b1, b2) || segment_hits_tri(b0, b1, a0, a1, a2) ||
           segment_hits_tri(b1, b2, a0, a1, a2) || segment_hits_tri(b2, b0, a0, a1, a2);
}

// ---------------------------------------------------------------------------
// 動的編集可能三角形メッシュ（Link Condition / Collapse / Split / Flip）
// ---------------------------------------------------------------------------

struct EditableMesh {
    std::vector<geom::Vec3d> verts;
    std::vector<std::uint8_t> v_alive;
    std::vector<mesh::Tri> tris;
    std::vector<std::uint8_t> t_alive;
    std::vector<std::vector<std::uint32_t>> v_tris;
    std::size_t active_tris = 0;

    explicit EditableMesh(const ddg::SurfaceMesh& m) {
        verts = m.vertices;
        v_alive.assign(verts.size(), 1);
        tris = m.triangles;
        t_alive.assign(tris.size(), 1);
        v_tris.resize(verts.size());
        active_tris = tris.size();
        for (std::uint32_t ti = 0; ti < static_cast<std::uint32_t>(tris.size()); ++ti) {
            const mesh::Tri& t = tris[ti];
            if (t[0] >= verts.size() || t[1] >= verts.size() || t[2] >= verts.size() ||
                t[0] == t[1] || t[1] == t[2] || t[2] == t[0]) {
                t_alive[ti] = 0;
                --active_tris;
                continue;
            }
            v_tris[t[0]].push_back(ti);
            v_tris[t[1]].push_back(ti);
            v_tris[t[2]].push_back(ti);
        }
    }

    void remove_tri_from_vert(std::uint32_t v, std::uint32_t ti) {
        auto& lst = v_tris[v];
        for (std::size_t i = 0; i < lst.size(); ++i) {
            if (lst[i] == ti) {
                lst[i] = lst.back();
                lst.pop_back();
                return;
            }
        }
    }

    std::uint32_t edge_tri_count(std::uint32_t u, std::uint32_t v) const noexcept {
        std::uint32_t cnt = 0;
        for (std::uint32_t ti : v_tris[u]) {
            if (!t_alive[ti]) continue;
            const mesh::Tri& t = tris[ti];
            if (t[0] == v || t[1] == v || t[2] == v) ++cnt;
        }
        return cnt;
    }

    std::vector<std::uint32_t> edge_tris(std::uint32_t u, std::uint32_t v) const {
        std::vector<std::uint32_t> out;
        for (std::uint32_t ti : v_tris[u]) {
            if (!t_alive[ti]) continue;
            const mesh::Tri& t = tris[ti];
            if (t[0] == v || t[1] == v || t[2] == v) out.push_back(ti);
        }
        return out;
    }

    /// Zero-alloc stack collection of unique neighbors + exact boundary-edge detection.
    /// Every incident edge (u, nb) appears once per incident triangle; count == 1 iff boundary.
    bool collect_neighbors_stack(std::uint32_t u, std::uint32_t* out_nb, std::size_t cap,
                                 std::size_t& out_cnt, bool& out_is_boundary) const noexcept {
        std::uint32_t raw[128];
        std::size_t nraw = 0;
        for (std::uint32_t ti : v_tris[u]) {
            if (!t_alive[ti]) continue;
            const mesh::Tri& t = tris[ti];
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t w = t[static_cast<std::size_t>(k)];
                if (w != u) {
                    if (nraw >= 128) return false;
                    raw[nraw++] = w;
                }
            }
        }
        std::sort(raw, raw + nraw);
        out_cnt = 0;
        out_is_boundary = false;
        std::size_t i = 0;
        while (i < nraw) {
            std::size_t j = i + 1;
            while (j < nraw && raw[j] == raw[i]) ++j;
            if (j - i == 1) out_is_boundary = true;
            if (out_cnt >= cap) return false;
            out_nb[out_cnt++] = raw[i];
            i = j;
        }
        return true;
    }

    std::vector<std::uint32_t> neighbors(std::uint32_t u) const {
        std::vector<std::uint32_t> out;
        out.reserve(v_tris[u].size() * 2);
        for (std::uint32_t ti : v_tris[u]) {
            if (!t_alive[ti]) continue;
            const mesh::Tri& t = tris[ti];
            for (int k = 0; k < 3; ++k) {
                if (t[static_cast<std::size_t>(k)] != u) {
                    out.push_back(t[static_cast<std::size_t>(k)]);
                }
            }
        }
        std::sort(out.begin(), out.end());
        out.erase(std::unique(out.begin(), out.end()), out.end());
        return out;
    }

    bool is_boundary_vertex(std::uint32_t u) const {
        std::uint32_t nb[64];
        std::size_t cnt = 0;
        bool is_b = false;
        if (collect_neighbors_stack(u, nb, 64, cnt, is_b)) return is_b;
        for (std::uint32_t w : neighbors(u)) {
            if (edge_tri_count(u, w) == 1) return true;
        }
        return false;
    }

    /// Dey–Edelsbrunner–Guha (1999) の厳格 Link Condition 判定（ゼロ確保高速経路付き）。
    bool satisfies_link_condition(std::uint32_t u, std::uint32_t v) const {
        if (!v_alive[u] || !v_alive[v] || u == v) return false;
        std::uint32_t shared_f[3];
        std::size_t n_shared = 0;
        for (std::uint32_t ti : v_tris[u]) {
            if (!t_alive[ti]) continue;
            const mesh::Tri& t = tris[ti];
            if (t[0] == v || t[1] == v || t[2] == v) {
                if (n_shared >= 2) return false;
                shared_f[n_shared++] = ti;
            }
        }
        if (n_shared == 0) return false;

        // Zero-alloc stack fast path (covers 99.99% of vertices with valence <= 64)
        std::uint32_t nu_buf[64], nv_buf[64];
        std::size_t nu_cnt = 0, nv_cnt = 0;
        bool bu = false, bv = false;
        if (collect_neighbors_stack(u, nu_buf, 64, nu_cnt, bu) &&
            collect_neighbors_stack(v, nv_buf, 64, nv_cnt, bv)) {
            if (n_shared == 2 && bu && bv) return false;
            std::uint32_t common[4];
            std::size_t n_com = 0;
            std::size_t iu = 0, iv = 0;
            while (iu < nu_cnt && iv < nv_cnt) {
                if (nu_buf[iu] < nv_buf[iv]) {
                    ++iu;
                } else if (nv_buf[iv] < nu_buf[iu]) {
                    ++iv;
                } else {
                    if (n_com >= n_shared) return false;
                    common[n_com++] = nu_buf[iu];
                    ++iu;
                    ++iv;
                }
            }
            if (n_com != n_shared) return false;
            for (std::size_t ci = 0; ci < n_com; ++ci) {
                const std::uint32_t c = common[ci];
                bool is_opp = false;
                for (std::size_t si = 0; si < n_shared; ++si) {
                    const mesh::Tri& t = tris[shared_f[si]];
                    if (t[0] == c || t[1] == c || t[2] == c) {
                        is_opp = true;
                        break;
                    }
                }
                if (!is_opp) return false;
            }
            return true;
        }

        // High-valence fallback
        if (n_shared == 2 && is_boundary_vertex(u) && is_boundary_vertex(v)) return false;
        const std::vector<std::uint32_t> nu = neighbors(u);
        const std::vector<std::uint32_t> nv = neighbors(v);
        std::vector<std::uint32_t> common;
        std::set_intersection(nu.begin(), nu.end(), nv.begin(), nv.end(),
                              std::back_inserter(common));
        if (common.size() != n_shared) return false;
        for (std::uint32_t c : common) {
            bool is_opp = false;
            for (std::size_t si = 0; si < n_shared; ++si) {
                const mesh::Tri& t = tris[shared_f[si]];
                if (t[0] == c || t[1] == c || t[2] == c) {
                    is_opp = true;
                    break;
                }
            }
            if (!is_opp) return false;
        }
        return true;
    }

    /// 辺 (u, v) を位置 `new_pos` へ縮約した際に法線反転や極小退化面が起きないか検査する。
    bool check_collapse_normals(std::uint32_t u, std::uint32_t v, const geom::Vec3d& new_pos,
                                double min_cos_angle = 0.2) const {
        auto check_ring = [&](std::uint32_t w) -> bool {
            for (std::uint32_t ti : v_tris[w]) {
                if (!t_alive[ti]) continue;
                const mesh::Tri& t = tris[ti];
                if ((t[0] == u || t[1] == u || t[2] == u) &&
                    (t[0] == v || t[1] == v || t[2] == v)) {
                    continue;  // 消える共有面
                }
                const geom::Vec3d& p0 = verts[t[0]];
                const geom::Vec3d& p1 = verts[t[1]];
                const geom::Vec3d& p2 = verts[t[2]];
                const geom::Vec3d n_old = tri_normal(p0, p1, p2);
                const geom::Vec3d q0 = (t[0] == w) ? new_pos : p0;
                const geom::Vec3d q1 = (t[1] == w) ? new_pos : p1;
                const geom::Vec3d q2 = (t[2] == w) ? new_pos : p2;
                const geom::Vec3d c_new = tri_cross(q0, q1, q2);
                if (ddg::v_norm2(c_new) <= 1e-26) return false;
                const geom::Vec3d n_new = ddg::v_normalize_safe(c_new);
                if (ddg::v_norm2(n_old) > 0.25 && ddg::v_dot(n_old, n_new) < min_cos_angle) {
                    return false;
                }
            }
            return true;
        };
        return check_ring(u) && check_ring(v);
    }

    /// 辺 (u, v) を u へ縮約し（u を `new_pos` へ移動、v を削除）、共有面を消去する。
    void collapse_edge(std::uint32_t u, std::uint32_t v, const geom::Vec3d& new_pos) {
        verts[u] = new_pos;
        std::uint32_t stack_ring[64];
        std::vector<std::uint32_t> heap_ring;
        const std::size_t nv_t = v_tris[v].size();
        const std::uint32_t* ring_ptr = nullptr;
        if (nv_t <= 64) {
            for (std::size_t i = 0; i < nv_t; ++i) stack_ring[i] = v_tris[v][i];
            ring_ptr = stack_ring;
        } else {
            heap_ring = v_tris[v];
            ring_ptr = heap_ring.data();
        }
        for (std::size_t ri = 0; ri < nv_t; ++ri) {
            const std::uint32_t ti = ring_ptr[ri];
            if (!t_alive[ti]) continue;
            mesh::Tri& t = tris[ti];
            if (t[0] == u || t[1] == u || t[2] == u) {
                t_alive[ti] = 0;
                --active_tris;
                remove_tri_from_vert(t[0], ti);
                remove_tri_from_vert(t[1], ti);
                remove_tri_from_vert(t[2], ti);
            } else {
                for (int k = 0; k < 3; ++k) {
                    if (t[static_cast<std::size_t>(k)] == v) t[static_cast<std::size_t>(k)] = u;
                }
                v_tris[u].push_back(ti);
            }
        }
        v_tris[v].clear();
        v_alive[v] = 0;
    }

    /// 辺 (u, v) を中点に新頂点 m を挿入して 2 分割する。
    std::uint32_t split_edge(std::uint32_t u, std::uint32_t v) {
        const std::vector<std::uint32_t> shared = edge_tris(u, v);
        if (shared.empty() || shared.size() > 2) return std::numeric_limits<std::uint32_t>::max();
        const geom::Vec3d mid = ddg::v_scale(ddg::v_add(verts[u], verts[v]), 0.5);
        const auto m = static_cast<std::uint32_t>(verts.size());
        verts.push_back(mid);
        v_alive.push_back(1);
        v_tris.emplace_back();

        for (std::uint32_t ti : shared) {
            const mesh::Tri t = tris[ti];
            // 向きを保ったまま (u, v, opp) または (v, u, opp) を 2 分割
            int idx_u = -1;
            int idx_v = -1;
            for (int k = 0; k < 3; ++k) {
                if (t[static_cast<std::size_t>(k)] == u) idx_u = k;
                if (t[static_cast<std::size_t>(k)] == v) idx_v = k;
            }
            const int idx_o = 3 - idx_u - idx_v;
            const std::uint32_t opp = t[static_cast<std::size_t>(idx_o)];

            // 元の三角形 t を削除せず (u->m) 側で上書きし、もう一方を新規追加
            mesh::Tri t1{}, t2{};
            if ((idx_u + 1) % 3 == idx_v) {
                // 元: (u, v, opp) -> (u, m, opp) と (m, v, opp)
                t1 = {u, m, opp};
                t2 = {m, v, opp};
            } else {
                // 元: (v, u, opp) -> (v, m, opp) と (m, u, opp)
                t1 = {v, m, opp};
                t2 = {m, u, opp};
            }
            // 古い接続を外す
            remove_tri_from_vert(t[0], ti);
            remove_tri_from_vert(t[1], ti);
            remove_tri_from_vert(t[2], ti);

            tris[ti] = t1;
            v_tris[t1[0]].push_back(ti);
            v_tris[t1[1]].push_back(ti);
            v_tris[t1[2]].push_back(ti);

            const auto ti2 = static_cast<std::uint32_t>(tris.size());
            tris.push_back(t2);
            t_alive.push_back(1);
            ++active_tris;
            v_tris[t2[0]].push_back(ti2);
            v_tris[t2[1]].push_back(ti2);
            v_tris[t2[2]].push_back(ti2);
        }
        return m;
    }

    /// 内部辺 (u, v) を対角辺 (o0, o1) へフリップする（価数改善かつ非反転時のみ）。
    bool try_flip_edge(std::uint32_t u, std::uint32_t v) {
        const std::vector<std::uint32_t> shared = edge_tris(u, v);
        if (shared.size() != 2) return false;
        const std::uint32_t t0_id = shared[0];
        const std::uint32_t t1_id = shared[1];
        const mesh::Tri t0 = tris[t0_id];
        const mesh::Tri t1 = tris[t1_id];

        auto find_opp = [](const mesh::Tri& t, std::uint32_t a, std::uint32_t b,
                           bool& ab_fwd) -> std::uint32_t {
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t x = t[static_cast<std::size_t>(k)];
                const std::uint32_t y = t[static_cast<std::size_t>((k + 1) % 3)];
                const std::uint32_t z = t[static_cast<std::size_t>((k + 2) % 3)];
                if (x == a && y == b) {
                    ab_fwd = true;
                    return z;
                }
                if (x == b && y == a) {
                    ab_fwd = false;
                    return z;
                }
            }
            return std::numeric_limits<std::uint32_t>::max();
        };

        bool fwd0 = false;
        bool fwd1 = false;
        const std::uint32_t o0 = find_opp(t0, u, v, fwd0);
        const std::uint32_t o1 = find_opp(t1, u, v, fwd1);
        if (o0 == o1 || fwd0 == fwd1) return false;
        if (!edge_tris(o0, o1).empty()) return false;  // 対角辺が既存なら非多様体になる

        // 価数偏差改善チェック（目標価数 6、境界頂点は 4）
        const int tu = is_boundary_vertex(u) ? 4 : 6;
        const int tv = is_boundary_vertex(v) ? 4 : 6;
        const int to0 = is_boundary_vertex(o0) ? 4 : 6;
        const int to1 = is_boundary_vertex(o1) ? 4 : 6;
        const int du = static_cast<int>(neighbors(u).size());
        const int dv = static_cast<int>(neighbors(v).size());
        const int do0 = static_cast<int>(neighbors(o0).size());
        const int do1 = static_cast<int>(neighbors(o1).size());
        const int before = (du - tu) * (du - tu) + (dv - tv) * (dv - tv) +
                           (do0 - to0) * (do0 - to0) + (do1 - to1) * (do1 - to1);
        const int after = (du - 1 - tu) * (du - 1 - tu) + (dv - 1 - tv) * (dv - 1 - tv) +
                          (do0 + 1 - to0) * (do0 + 1 - to0) + (do1 + 1 - to1) * (do1 + 1 - to1);
        if (after >= before) return false;

        // 向き保存された新 2 三角形: fwd0 == true なら t0=(u,v,o0), t1=(v,u,o1) -> (u,o1,o0),
        // (v,o0,o1)
        const mesh::Tri nt0 = fwd0 ? mesh::Tri{u, o1, o0} : mesh::Tri{u, o0, o1};
        const mesh::Tri nt1 = fwd0 ? mesh::Tri{v, o0, o1} : mesh::Tri{v, o1, o0};

        const geom::Vec3d n_old0 = tri_normal(verts[t0[0]], verts[t0[1]], verts[t0[2]]);
        const geom::Vec3d n_old1 = tri_normal(verts[t1[0]], verts[t1[1]], verts[t1[2]]);
        const geom::Vec3d c_new0 = tri_cross(verts[nt0[0]], verts[nt0[1]], verts[nt0[2]]);
        const geom::Vec3d c_new1 = tri_cross(verts[nt1[0]], verts[nt1[1]], verts[nt1[2]]);
        if (ddg::v_norm2(c_new0) <= 1e-24 || ddg::v_norm2(c_new1) <= 1e-24) return false;
        const geom::Vec3d n_new0 = ddg::v_normalize_safe(c_new0);
        const geom::Vec3d n_new1 = ddg::v_normalize_safe(c_new1);
        if (ddg::v_dot(n_new0, n_old0) < 0.3 || ddg::v_dot(n_new0, n_old1) < 0.3 ||
            ddg::v_dot(n_new1, n_old0) < 0.3 || ddg::v_dot(n_new1, n_old1) < 0.3) {
            return false;
        }

        remove_tri_from_vert(t0[0], t0_id);
        remove_tri_from_vert(t0[1], t0_id);
        remove_tri_from_vert(t0[2], t0_id);
        remove_tri_from_vert(t1[0], t1_id);
        remove_tri_from_vert(t1[1], t1_id);
        remove_tri_from_vert(t1[2], t1_id);

        tris[t0_id] = nt0;
        tris[t1_id] = nt1;
        for (int k = 0; k < 3; ++k) {
            v_tris[nt0[static_cast<std::size_t>(k)]].push_back(t0_id);
            v_tris[nt1[static_cast<std::size_t>(k)]].push_back(t1_id);
        }
        return true;
    }

    ddg::SurfaceMesh compact() const {
        ddg::SurfaceMesh out;
        std::vector<std::uint32_t> remap(verts.size(), std::numeric_limits<std::uint32_t>::max());
        for (std::size_t ti = 0; ti < tris.size(); ++ti) {
            if (!t_alive[ti]) continue;
            mesh::Tri t = tris[ti];
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t u = t[static_cast<std::size_t>(k)];
                if (remap[u] == std::numeric_limits<std::uint32_t>::max()) {
                    remap[u] = static_cast<std::uint32_t>(out.vertices.size());
                    out.vertices.push_back(verts[u]);
                }
                t[static_cast<std::size_t>(k)] = remap[u];
            }
            out.triangles.push_back(t);
        }
        return out;
    }
};

}  // namespace detail

// ---------------------------------------------------------------------------
// 1. 特徴稜線保持リメッシング（Botsch & Kobbelt 2004）
// ---------------------------------------------------------------------------

struct RemeshOptions {
    /// 目標辺長（0 以下のとき入力メッシュの平均辺長を自動採用）。
    double target_edge_length = 0.0;
    /// 反復回数（有界上限 20）。
    int iterations = 4;
    /// この二面角（度）を超える稜線を鋭角特徴辺として保護する。
    double feature_angle_deg = 35.0;
    /// 接平面スムージング緩和係数 $\lambda \in [0, 1]$。
    double smooth_lambda = 0.5;
};

struct RemeshStats {
    std::size_t splits = 0;
    std::size_t collapses = 0;
    std::size_t flips = 0;
    double target_edge_length = 0.0;
};

/// 鋭角特徴稜線・コーナー・境界を保存しながら、等方的で良質な三角形メッシュへリメッシュする。
inline ddg::SurfaceMesh isotropic_remesh(const ddg::SurfaceMesh& input,
                                         const RemeshOptions& opts = {},
                                         RemeshStats* stats = nullptr) {
    if (input.empty()) return input;
    detail::EditableMesh em(input);

    // 目標辺長の自動計算
    double target_len = opts.target_edge_length;
    if (!(target_len > 0.0)) {
        double sum = 0.0;
        std::size_t cnt = 0;
        for (const mesh::Tri& t : input.triangles) {
            sum += ddg::v_norm(ddg::v_sub(input.vertices[t[1]], input.vertices[t[0]]));
            sum += ddg::v_norm(ddg::v_sub(input.vertices[t[2]], input.vertices[t[1]]));
            sum += ddg::v_norm(ddg::v_sub(input.vertices[t[0]], input.vertices[t[2]]));
            cnt += 3;
        }
        target_len = (cnt > 0) ? (sum / static_cast<double>(cnt)) : 1.0;
    }
    if (stats != nullptr) stats->target_edge_length = target_len;

    const double high_len = (4.0 / 3.0) * target_len;
    const double low_len = (4.0 / 5.0) * target_len;
    const double cos_feat =
        std::cos(std::clamp(opts.feature_angle_deg, 1.0, 179.0) * ddg::kPi / 180.0);

    // 初期鋭角特徴辺（＋境界辺）を検出して保持
    std::unordered_set<std::uint64_t> feature_edges;
    {
        std::unordered_map<std::uint64_t, std::vector<std::uint32_t>> e2f;
        for (std::uint32_t ti = 0; ti < static_cast<std::uint32_t>(em.tris.size()); ++ti) {
            if (!em.t_alive[ti]) continue;
            const mesh::Tri& t = em.tris[ti];
            for (int k = 0; k < 3; ++k) {
                e2f[detail::pack_edge(t[static_cast<std::size_t>(k)],
                                      t[static_cast<std::size_t>((k + 1) % 3)])]
                    .push_back(ti);
            }
        }
        for (const auto& [ek, fs] : e2f) {
            if (fs.size() == 1) {
                feature_edges.insert(ek);
            } else if (fs.size() == 2) {
                const mesh::Tri& t0 = em.tris[fs[0]];
                const mesh::Tri& t1 = em.tris[fs[1]];
                const geom::Vec3d n0 =
                    detail::tri_normal(em.verts[t0[0]], em.verts[t0[1]], em.verts[t0[2]]);
                const geom::Vec3d n1 =
                    detail::tri_normal(em.verts[t1[0]], em.verts[t1[1]], em.verts[t1[2]]);
                if (ddg::v_dot(n0, n1) < cos_feat) {
                    feature_edges.insert(ek);
                }
            }
        }
    }

    auto collect_edges = [&]() {
        std::vector<std::pair<std::uint32_t, std::uint32_t>> edges;
        std::unordered_set<std::uint64_t> seen;
        seen.reserve(em.active_tris * 2 + 16);
        for (std::size_t ti = 0; ti < em.tris.size(); ++ti) {
            if (!em.t_alive[ti]) continue;
            const mesh::Tri& t = em.tris[ti];
            for (int k = 0; k < 3; ++k) {
                std::uint32_t a = t[static_cast<std::size_t>(k)];
                std::uint32_t b = t[static_cast<std::size_t>((k + 1) % 3)];
                if (a > b) std::swap(a, b);
                const std::uint64_t key = detail::pack_edge(a, b);
                if (seen.insert(key).second) edges.emplace_back(a, b);
            }
        }
        std::sort(edges.begin(), edges.end());
        return edges;
    };

    auto feature_degree = [&](std::uint32_t u) -> std::vector<std::uint32_t> {
        std::vector<std::uint32_t> fnbrs;
        for (std::uint32_t nb : em.neighbors(u)) {
            if (feature_edges.count(detail::pack_edge(u, nb))) fnbrs.push_back(nb);
        }
        return fnbrs;
    };

    const int iters = std::clamp(opts.iterations, 1, 20);
    const double lam = std::clamp(opts.smooth_lambda, 0.0, 1.0);

    for (int it = 0; it < iters; ++it) {
        // 1. 長辺分割（特徴辺なら分割後の 2 辺へ特徴タグを引き継ぐ）
        for (const auto& [u, v] : collect_edges()) {
            if (!em.v_alive[u] || !em.v_alive[v]) continue;
            if (em.edge_tris(u, v).empty()) continue;
            if (ddg::v_norm(ddg::v_sub(em.verts[u], em.verts[v])) > high_len) {
                const std::uint64_t ek = detail::pack_edge(u, v);
                const bool was_feat = feature_edges.count(ek) > 0;
                const std::uint32_t m = em.split_edge(u, v);
                if (m != std::numeric_limits<std::uint32_t>::max()) {
                    if (was_feat) {
                        feature_edges.erase(ek);
                        feature_edges.insert(detail::pack_edge(u, m));
                        feature_edges.insert(detail::pack_edge(m, v));
                    }
                    if (stats != nullptr) ++stats->splits;
                }
            }
        }

        // 2. 短辺縮約（特徴稜線・コーナーを壊さない＆厳格 Link Condition）
        for (const auto& [u, v] : collect_edges()) {
            if (!em.v_alive[u] || !em.v_alive[v]) continue;
            if (em.edge_tris(u, v).empty()) continue;
            if (ddg::v_norm(ddg::v_sub(em.verts[u], em.verts[v])) >= low_len) continue;
            const std::uint64_t ek = detail::pack_edge(u, v);
            const bool is_feat_e = feature_edges.count(ek) > 0;
            const auto fu = feature_degree(u);
            const auto fv = feature_degree(v);
            const bool u_feat = !fu.empty();
            const bool v_feat = !fv.empty();
            const bool u_corner = (fu.size() != 0 && fu.size() != 2);
            const bool v_corner = (fv.size() != 0 && fv.size() != 2);

            if (u_corner && v_corner) continue;
            if (!is_feat_e && u_feat && v_feat) continue;  // 異なる特徴稜線同士の橋渡し禁止

            // 縮約先位置の決定（コーナー・特徴頂点へ寄せる）
            geom::Vec3d target_p = ddg::v_scale(ddg::v_add(em.verts[u], em.verts[v]), 0.5);
            if (u_corner || (u_feat && !v_feat)) {
                target_p = em.verts[u];
            } else if (v_corner || (v_feat && !u_feat)) {
                target_p = em.verts[v];
            }

            if (!em.satisfies_link_condition(u, v)) continue;
            if (!em.check_collapse_normals(u, v, target_p, 0.25)) continue;

            // 特徴辺の再接続: v の特徴近傍を u へ付け替え
            feature_edges.erase(ek);
            for (std::uint32_t nb : fv) {
                if (nb == u) continue;
                feature_edges.erase(detail::pack_edge(v, nb));
                feature_edges.insert(detail::pack_edge(u, nb));
            }
            em.collapse_edge(u, v, target_p);
            if (stats != nullptr) ++stats->collapses;
        }

        // 3. 価数最適化フリップ（非特徴内部辺のみ）
        for (const auto& [u, v] : collect_edges()) {
            if (!em.v_alive[u] || !em.v_alive[v]) continue;
            if (feature_edges.count(detail::pack_edge(u, v))) continue;
            if (em.try_flip_edge(u, v)) {
                if (stats != nullptr) ++stats->flips;
            }
        }

        // 4. 特徴保持・接平面スムージング
        std::vector<geom::Vec3d> next_pos = em.verts;
        for (std::uint32_t u = 0; u < static_cast<std::uint32_t>(em.verts.size()); ++u) {
            if (!em.v_alive[u] || em.v_tris[u].empty()) continue;
            const auto fnbrs = feature_degree(u);
            if (fnbrs.size() != 0 && fnbrs.size() != 2) continue;  // コーナー固定

            if (fnbrs.size() == 2) {
                // 特徴稜線（または境界）上の滑らかな接線スライドのみ許可
                const geom::Vec3d mid =
                    ddg::v_scale(ddg::v_add(em.verts[fnbrs[0]], em.verts[fnbrs[1]]), 0.5);
                const geom::Vec3d tang =
                    ddg::v_normalize_safe(ddg::v_sub(em.verts[fnbrs[1]], em.verts[fnbrs[0]]));
                const geom::Vec3d disp = ddg::v_sub(mid, em.verts[u]);
                const double proj = ddg::v_dot(disp, tang);
                next_pos[u] = ddg::v_add(em.verts[u], ddg::v_scale(tang, lam * proj));
                continue;
            }

            const std::vector<std::uint32_t> nbrs = em.neighbors(u);
            if (nbrs.empty()) continue;
            geom::Vec3d avg{0, 0, 0};
            for (std::uint32_t nb : nbrs) avg = ddg::v_add(avg, em.verts[nb]);
            avg = ddg::v_scale(avg, 1.0 / static_cast<double>(nbrs.size()));

            // 面積重み頂点法線を求め、接平面成分のみ移動（体積収縮を防止）
            geom::Vec3d vn{0, 0, 0};
            for (std::uint32_t ti : em.v_tris[u]) {
                if (!em.t_alive[ti]) continue;
                const mesh::Tri& t = em.tris[ti];
                vn = ddg::v_add(vn,
                                detail::tri_cross(em.verts[t[0]], em.verts[t[1]], em.verts[t[2]]));
            }
            vn = ddg::v_normalize_safe(vn);
            const geom::Vec3d disp = ddg::v_sub(avg, em.verts[u]);
            const geom::Vec3d tang_disp = ddg::v_sub(disp, ddg::v_scale(vn, ddg::v_dot(disp, vn)));
            next_pos[u] = ddg::v_add(em.verts[u], ddg::v_scale(tang_disp, lam));
        }
        em.verts = std::move(next_pos);
    }

    return em.compact();
}

// ---------------------------------------------------------------------------
// 2. 非自己交差・多様体保証付き QEM 簡略化（Garland & Heckbert 1997）
// ---------------------------------------------------------------------------

struct QemOptions {
    /// 目標三角形数（0 のとき `target_ratio` を使用）。
    std::size_t target_triangles = 0;
    /// `target_triangles == 0` 時の目標残存比率（既定 0.5）。
    double target_ratio = 0.5;
    /// 許容最大 QEM 二乗誤差（無限大で無制限）。
    double max_error = std::numeric_limits<double>::infinity();
    /// true のとき、すべての縮約前に局所 3D 自己交差検査を行い、自己交差を生む縮約を拒否する。
    bool prevent_self_intersection = true;
    /// 開境界辺を保護するための垂直ペナルティ平面の重み。
    double boundary_weight = 10.0;
};

struct QemResult {
    ddg::SurfaceMesh surface;
    std::size_t initial_triangles = 0;
    std::size_t final_triangles = 0;
    std::size_t collapses_performed = 0;
    std::size_t rejected_link = 0;
    std::size_t rejected_normal = 0;
    std::size_t rejected_self_intersect = 0;
};

namespace detail {

/// 対称 4x4 Quadric 行列（上三角 10 成分のみ格納）。
struct Quadric {
    // [a00, a01, a02, a03, a11, a12, a13, a22, a23, a33]
    std::array<double, 10> q{};

    void add_plane(double a, double b, double c, double d, double w = 1.0) noexcept {
        q[0] += w * a * a;
        q[1] += w * a * b;
        q[2] += w * a * c;
        q[3] += w * a * d;
        q[4] += w * b * b;
        q[5] += w * b * c;
        q[6] += w * b * d;
        q[7] += w * c * c;
        q[8] += w * c * d;
        q[9] += w * d * d;
    }

    Quadric operator+(const Quadric& o) const noexcept {
        Quadric r;
        for (std::size_t i = 0; i < 10; ++i) r.q[i] = q[i] + o.q[i];
        return r;
    }

    double eval(const geom::Vec3d& p) const noexcept {
        const double x = p.x;
        const double y = p.y;
        const double z = p.z;
        const double v = q[0] * x * x + 2.0 * q[1] * x * y + 2.0 * q[2] * x * z + 2.0 * q[3] * x +
                         q[4] * y * y + 2.0 * q[5] * y * z + 2.0 * q[6] * y + q[7] * z * z +
                         2.0 * q[8] * z + q[9];
        return std::max(0.0, std::isfinite(v) ? v : 0.0);
    }

    /// 最適縮約点とコストを求める（3x3 特異時は端点・中点から最良を安全に選択）。
    std::pair<geom::Vec3d, double> optimal_point(const geom::Vec3d& pu,
                                                 const geom::Vec3d& pv) const noexcept {
        const double a00 = q[0], a01 = q[1], a02 = q[2];
        const double a11 = q[4], a12 = q[5], a22 = q[7];
        const double det = a00 * (a11 * a22 - a12 * a12) - a01 * (a01 * a22 - a12 * a02) +
                           a02 * (a01 * a12 - a11 * a02);
        const double scale = std::abs(a00) + std::abs(a11) + std::abs(a22);
        if (std::isfinite(det) && std::abs(det) > 1e-12 * scale * scale * scale) {
            const double b0 = -q[3], b1 = -q[6], b2 = -q[8];
            const double c00 = a11 * a22 - a12 * a12;
            const double c01 = a02 * a12 - a01 * a22;
            const double c02 = a01 * a12 - a02 * a11;
            const double c11 = a00 * a22 - a02 * a02;
            const double c12 = a01 * a02 - a00 * a12;
            const double c22 = a00 * a11 - a01 * a01;
            const geom::Vec3d opt{(c00 * b0 + c01 * b1 + c02 * b2) / det,
                                  (c01 * b0 + c11 * b1 + c12 * b2) / det,
                                  (c02 * b0 + c12 * b1 + c22 * b2) / det};
            // 極端な外挿を防止（辺長の 2 倍以内のみ採用）
            const geom::Vec3d mid = ddg::v_scale(ddg::v_add(pu, pv), 0.5);
            const double elen2 = std::max(ddg::v_norm2(ddg::v_sub(pu, pv)), 1e-18);
            if (std::isfinite(opt.x) && std::isfinite(opt.y) && std::isfinite(opt.z) &&
                ddg::v_norm2(ddg::v_sub(opt, mid)) <= 4.0 * elen2) {
                return {opt, eval(opt)};
            }
        }
        const geom::Vec3d mid = ddg::v_scale(ddg::v_add(pu, pv), 0.5);
        const double cu = eval(pu);
        const double cv = eval(pv);
        const double cm = eval(mid);
        if (cm <= cu && cm <= cv) return {mid, cm};
        if (cu <= cv) return {pu, cu};
        return {pv, cv};
    }
};

}  // namespace detail

/// Link Condition（多様体・Euler 標数厳密保存）＋ 局所 3D 非自己交差検証付き QEM 簡略化。
inline QemResult simplify_qem_certified(const ddg::SurfaceMesh& input,
                                        const QemOptions& opts = {}) {
    QemResult res;
    if (input.empty()) return res;

    detail::EditableMesh em(input);
    res.initial_triangles = em.active_tris;
    const std::size_t target =
        (opts.target_triangles > 0)
            ? opts.target_triangles
            : std::max<std::size_t>(
                  4, static_cast<std::size_t>(static_cast<double>(em.active_tris) *
                                              std::clamp(opts.target_ratio, 0.01, 1.0)));

    if (em.active_tris <= target) {
        res.surface = input;
        res.final_triangles = em.active_tris;
        return res;
    }

    // 1. 頂点ごとの Quadric 集計（面平面 ＋ 境界垂直ペナルティ平面）
    std::vector<detail::Quadric> quadrics(em.verts.size());
    for (std::size_t ti = 0; ti < em.tris.size(); ++ti) {
        if (!em.t_alive[ti]) continue;
        const mesh::Tri& t = em.tris[ti];
        const geom::Vec3d& p0 = em.verts[t[0]];
        const geom::Vec3d& p1 = em.verts[t[1]];
        const geom::Vec3d& p2 = em.verts[t[2]];
        const geom::Vec3d n = detail::tri_normal(p0, p1, p2);
        if (ddg::v_norm2(n) < 0.25) continue;
        const double d = -ddg::v_dot(n, p0);
        quadrics[t[0]].add_plane(n.x, n.y, n.z, d, 1.0);
        quadrics[t[1]].add_plane(n.x, n.y, n.z, d, 1.0);
        quadrics[t[2]].add_plane(n.x, n.y, n.z, d, 1.0);
    }
    if (opts.boundary_weight > 0.0) {
        for (std::size_t ti = 0; ti < em.tris.size(); ++ti) {
            if (!em.t_alive[ti]) continue;
            const mesh::Tri& t = em.tris[ti];
            const geom::Vec3d fn =
                detail::tri_normal(em.verts[t[0]], em.verts[t[1]], em.verts[t[2]]);
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t u = t[static_cast<std::size_t>(k)];
                const std::uint32_t v = t[static_cast<std::size_t>((k + 1) % 3)];
                if (em.edge_tri_count(u, v) == 1) {
                    const geom::Vec3d bn = ddg::v_normalize_safe(
                        ddg::v_cross(ddg::v_sub(em.verts[v], em.verts[u]), fn));
                    if (ddg::v_norm2(bn) > 0.25) {
                        const double d = -ddg::v_dot(bn, em.verts[u]);
                        quadrics[u].add_plane(bn.x, bn.y, bn.z, d, opts.boundary_weight);
                        quadrics[v].add_plane(bn.x, bn.y, bn.z, d, opts.boundary_weight);
                    }
                }
            }
        }
    }

    // 2. 局所自己交差検査用 AABB キャッシュ + O(1) 均一 3D 空間グリッド
    std::vector<detail::Aabb3> tri_boxes(em.tris.size());
    geom::Vec3d g_lo{1e300, 1e300, 1e300}, g_hi{-1e300, -1e300, -1e300};
    for (std::size_t ti = 0; ti < em.tris.size(); ++ti) {
        if (!em.t_alive[ti]) continue;
        const mesh::Tri& t = em.tris[ti];
        tri_boxes[ti] = detail::tri_aabb(em.verts[t[0]], em.verts[t[1]], em.verts[t[2]]);
        g_lo.x = std::min(g_lo.x, tri_boxes[ti].lo.x);
        g_lo.y = std::min(g_lo.y, tri_boxes[ti].lo.y);
        g_lo.z = std::min(g_lo.z, tri_boxes[ti].lo.z);
        g_hi.x = std::max(g_hi.x, tri_boxes[ti].hi.x);
        g_hi.y = std::max(g_hi.y, tri_boxes[ti].hi.y);
        g_hi.z = std::max(g_hi.z, tri_boxes[ti].hi.z);
    }
    const double g_span = std::max({g_hi.x - g_lo.x, g_hi.y - g_lo.y, g_hi.z - g_lo.z, 1e-9});
    const int g_dim = std::clamp(
        static_cast<int>(std::cbrt(static_cast<double>(std::max<std::size_t>(em.tris.size(), 1))) *
                         0.75),
        4, 14);
    const double inv_cell = static_cast<double>(g_dim) / (g_span * 1.0001);
    const auto cell_coord = [&](double val, double lo) noexcept -> int {
        const double d = (val - lo) * inv_cell;
        if (d <= 0.0) return 0;
        const int c = static_cast<int>(d);
        return (c < g_dim) ? c : (g_dim - 1);
    };
    struct CellRange {
        std::int16_t x0 = 0, x1 = -1, y0 = 0, y1 = -1, z0 = 0, z1 = -1;
        bool operator==(const CellRange& o) const noexcept {
            return x0 == o.x0 && x1 == o.x1 && y0 == o.y0 && y1 == o.y1 && z0 == o.z0 && z1 == o.z1;
        }
    };
    std::vector<std::vector<std::uint32_t>> grid_cells;
    std::vector<CellRange> tri_cells;
    auto cell_range_of = [&](const detail::Aabb3& bx) noexcept -> CellRange {
        return {static_cast<std::int16_t>(cell_coord(bx.lo.x, g_lo.x)),
                static_cast<std::int16_t>(cell_coord(bx.hi.x, g_lo.x)),
                static_cast<std::int16_t>(cell_coord(bx.lo.y, g_lo.y)),
                static_cast<std::int16_t>(cell_coord(bx.hi.y, g_lo.y)),
                static_cast<std::int16_t>(cell_coord(bx.lo.z, g_lo.z)),
                static_cast<std::int16_t>(cell_coord(bx.hi.z, g_lo.z))};
    };
    auto grid_update = [&](std::uint32_t ti, const detail::Aabb3& bx) {
        const CellRange nr = cell_range_of(bx);
        CellRange& orng = tri_cells[ti];
        const bool had = (orng.x0 <= orng.x1);
        if (had && nr.x0 >= orng.x0 && nr.x1 <= orng.x1 && nr.y0 >= orng.y0 && nr.y1 <= orng.y1 &&
            nr.z0 >= orng.z0 && nr.z1 <= orng.z1) {
            return;
        }
        for (int gz = nr.z0; gz <= nr.z1; ++gz) {
            for (int gy = nr.y0; gy <= nr.y1; ++gy) {
                const std::size_t row = static_cast<std::size_t>((gz * g_dim + gy) * g_dim);
                for (int gx = nr.x0; gx <= nr.x1; ++gx) {
                    if (!had || gx < orng.x0 || gx > orng.x1 || gy < orng.y0 || gy > orng.y1 ||
                        gz < orng.z0 || gz > orng.z1) {
                        grid_cells[row + static_cast<std::size_t>(gx)].push_back(ti);
                    }
                }
            }
        }
        if (!had) {
            orng = nr;
        } else {
            orng.x0 = std::min(orng.x0, nr.x0);
            orng.x1 = std::max(orng.x1, nr.x1);
            orng.y0 = std::min(orng.y0, nr.y0);
            orng.y1 = std::max(orng.y1, nr.y1);
            orng.z0 = std::min(orng.z0, nr.z0);
            orng.z1 = std::max(orng.z1, nr.z1);
        }
    };
    if (opts.prevent_self_intersection) {
        grid_cells.resize(static_cast<std::size_t>(g_dim * g_dim * g_dim));
        tri_cells.resize(em.tris.size());
        for (std::uint32_t ti = 0; ti < static_cast<std::uint32_t>(em.tris.size()); ++ti) {
            if (em.t_alive[ti]) grid_update(ti, tri_boxes[ti]);
        }
    }

    // Zero-alloc reusable epoch stamp arrays for ring & spatial-grid dedup
    std::vector<std::uint32_t> ring_stamp(em.tris.size(), 0);
    std::vector<std::uint32_t> visit_stamp(em.tris.size(), 0);
    std::uint32_t cur_epoch = 0;
    struct CandTri {
        std::uint32_t id;
        mesh::Tri v_ids;
        geom::Vec3d p0, p1, p2, na;
        detail::Aabb3 box;
    };
    std::vector<CandTri> moved;
    moved.reserve(32);

    auto would_self_intersect = [&](std::uint32_t u, std::uint32_t v,
                                    const geom::Vec3d& new_pos) -> bool {
        if (++cur_epoch == 0) {
            std::fill(ring_stamp.begin(), ring_stamp.end(), 0);
            std::fill(visit_stamp.begin(), visit_stamp.end(), 0);
            cur_epoch = 1;
        }
        moved.clear();
        detail::Aabb3 ring_box{
            {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(),
             std::numeric_limits<double>::infinity()},
            {-std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(),
             -std::numeric_limits<double>::infinity()}};

        auto collect = [&](std::uint32_t w) {
            for (std::uint32_t ti : em.v_tris[w]) {
                if (!em.t_alive[ti] || ring_stamp[ti] == cur_epoch) continue;
                ring_stamp[ti] = cur_epoch;
                const mesh::Tri& t = em.tris[ti];
                if ((t[0] == u || t[1] == u || t[2] == u) &&
                    (t[0] == v || t[1] == v || t[2] == v)) {
                    continue;
                }
                mesh::Tri nt = t;
                for (int k = 0; k < 3; ++k) {
                    if (nt[static_cast<std::size_t>(k)] == v) nt[static_cast<std::size_t>(k)] = u;
                }
                const geom::Vec3d q0 = (nt[0] == u) ? new_pos : em.verts[nt[0]];
                const geom::Vec3d q1 = (nt[1] == u) ? new_pos : em.verts[nt[1]];
                const geom::Vec3d q2 = (nt[2] == u) ? new_pos : em.verts[nt[2]];
                const detail::Aabb3 bx = detail::tri_aabb(q0, q1, q2);
                ring_box.lo = {std::min(ring_box.lo.x, bx.lo.x), std::min(ring_box.lo.y, bx.lo.y),
                               std::min(ring_box.lo.z, bx.lo.z)};
                ring_box.hi = {std::max(ring_box.hi.x, bx.hi.x), std::max(ring_box.hi.y, bx.hi.y),
                               std::max(ring_box.hi.z, bx.hi.z)};
                moved.push_back({ti, nt, q0, q1, q2, detail::tri_cross(q0, q1, q2), bx});
            }
        };
        collect(u);
        collect(v);
        if (moved.empty()) return false;

        auto shares_vertex = [](const mesh::Tri& a, const mesh::Tri& b) noexcept -> bool {
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    if (a[static_cast<std::size_t>(i)] == b[static_cast<std::size_t>(j)]) {
                        return true;
                    }
                }
            }
            return false;
        };

        // O(1) 均一空間グリッド照会: ring_box が跨ぐセル内の非隣接アクティブ三角形のみ厳密検査
        const int x0 = cell_coord(ring_box.lo.x, g_lo.x), x1 = cell_coord(ring_box.hi.x, g_lo.x);
        const int y0 = cell_coord(ring_box.lo.y, g_lo.y), y1 = cell_coord(ring_box.hi.y, g_lo.y);
        const int z0 = cell_coord(ring_box.lo.z, g_lo.z), z1 = cell_coord(ring_box.hi.z, g_lo.z);
        for (int gz = z0; gz <= z1; ++gz) {
            for (int gy = y0; gy <= y1; ++gy) {
                const std::size_t row = static_cast<std::size_t>((gz * g_dim + gy) * g_dim);
                for (int gx = x0; gx <= x1; ++gx) {
                    auto& bucket = grid_cells[row + static_cast<std::size_t>(gx)];
                    for (std::size_t bi = 0; bi < bucket.size();) {
                        const std::uint32_t tj = bucket[bi];
                        if (!em.t_alive[tj]) {
                            bucket[bi] = bucket.back();
                            bucket.pop_back();
                            continue;
                        }
                        ++bi;
                        if (ring_stamp[tj] == cur_epoch || visit_stamp[tj] == cur_epoch) continue;
                        visit_stamp[tj] = cur_epoch;
                        const detail::Aabb3& tbox = tri_boxes[tj];
                        if (!detail::aabb_overlap(ring_box, tbox)) continue;
                        const mesh::Tri& tb = em.tris[tj];
                        for (const CandTri& ct : moved) {
                            if (!detail::aabb_overlap(ct.box, tbox)) continue;
                            if (shares_vertex(ct.v_ids, tb)) continue;
                            if (detail::disjoint_tris_intersect_checked(
                                    ct.p0, ct.p1, ct.p2, ct.na, em.verts[tb[0]], em.verts[tb[1]],
                                    em.verts[tb[2]])) {
                                return true;
                            }
                        }
                    }
                }
            }
        }
        return false;
    };

    // 3. 優先度付きキュー（頂点バージョンによる遅延無効化・決定論的タイブレーク）
    struct Candidate {
        double cost;
        std::uint32_t u;
        std::uint32_t v;
        std::uint32_t ver_u;
        std::uint32_t ver_v;
        geom::Vec3d opt_pos;
        bool operator>(const Candidate& o) const noexcept {
            if (cost != o.cost) return cost > o.cost;
            if (u != o.u) return u > o.u;
            return v > o.v;
        }
    };
    std::vector<std::uint32_t> vert_ver(em.verts.size(), 0);
    std::priority_queue<Candidate, std::vector<Candidate>, std::greater<Candidate>> pq;

    auto push_edge = [&](std::uint32_t a, std::uint32_t b) {
        if (a > b) std::swap(a, b);
        const detail::Quadric qsum = quadrics[a] + quadrics[b];
        const auto [pos, cost] = qsum.optimal_point(em.verts[a], em.verts[b]);
        if (cost <= opts.max_error) {
            pq.push({cost, a, b, vert_ver[a], vert_ver[b], pos});
        }
    };

    {
        std::unordered_set<std::uint64_t> seen;
        seen.reserve(em.active_tris * 2 + 16);
        for (std::size_t ti = 0; ti < em.tris.size(); ++ti) {
            if (!em.t_alive[ti]) continue;
            const mesh::Tri& t = em.tris[ti];
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t a = t[static_cast<std::size_t>(k)];
                const std::uint32_t b = t[static_cast<std::size_t>((k + 1) % 3)];
                if (seen.insert(detail::pack_edge(a, b)).second) push_edge(a, b);
            }
        }
    }

    // 4. メイン縮約ループ（有界反復上限でフリーズ完全防止）
    const std::size_t max_pops = em.active_tris * 16 + 1024;
    std::size_t pops = 0;
    while (!pq.empty() && em.active_tris > target && pops < max_pops) {
        ++pops;
        const Candidate c = pq.top();
        pq.pop();
        if (!em.v_alive[c.u] || !em.v_alive[c.v]) continue;
        if (vert_ver[c.u] != c.ver_u || vert_ver[c.v] != c.ver_v) continue;
        if (em.edge_tri_count(c.u, c.v) == 0) continue;

        if (!em.satisfies_link_condition(c.u, c.v)) {
            ++res.rejected_link;
            continue;
        }
        if (!em.check_collapse_normals(c.u, c.v, c.opt_pos, 0.17)) {
            ++res.rejected_normal;
            continue;
        }
        if (opts.prevent_self_intersection && would_self_intersect(c.u, c.v, c.opt_pos)) {
            ++res.rejected_self_intersect;
            continue;
        }

        // 安全確認完了: 縮約を実行（消滅面は t_alive==0 で O(1) スキップ）
        quadrics[c.u] = quadrics[c.u] + quadrics[c.v];
        em.collapse_edge(c.u, c.v, c.opt_pos);
        ++vert_ver[c.u];
        ++res.collapses_performed;

        for (std::uint32_t ti : em.v_tris[c.u]) {
            if (!em.t_alive[ti]) continue;
            const mesh::Tri& t = em.tris[ti];
            const detail::Aabb3 nb =
                detail::tri_aabb(em.verts[t[0]], em.verts[t[1]], em.verts[t[2]]);
            tri_boxes[ti] = nb;
            if (opts.prevent_self_intersection) grid_update(ti, nb);
        }
        std::uint32_t nb_buf[64];
        std::size_t nb_cnt = 0;
        bool nb_b = false;
        if (em.collect_neighbors_stack(c.u, nb_buf, 64, nb_cnt, nb_b)) {
            for (std::size_t ni = 0; ni < nb_cnt; ++ni) push_edge(c.u, nb_buf[ni]);
        } else {
            for (std::uint32_t nb : em.neighbors(c.u)) push_edge(c.u, nb);
        }
    }

    res.surface = em.compact();
    res.final_triangles = res.surface.num_triangles();
    return res;
}

}  // namespace krisite::remesh

#endif  // KRISITE_REMESH_REMESH_SIMPLIFY_HPP
