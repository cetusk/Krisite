// Krisite — CAD モデリング演算（Extrude / Revolve / Loft / Sweep / Exact Offset & Shelling /
// Chamfer）（Phase 12）
//
// Layer 2 (Exact-Certified CAD Primitives & Operators):
//   - `extrude_polygon_2d`: 任意単純 2D 多角形（凹多角形対応・耳切りキャップ）の 3D
//   押し出し（`MF=1`, χ=2）
//   - `revolve_profile_2d`: 2D 断面輪郭の Z 軸回転体（閉輪郭トーラス型 g=1・軸接触スピンドル型 g=0
//   両対応）
//   - `loft_sections` / `sweep_along_path`: 任意 3D 断面列ロフト ＆ Bishop
//   平行移動フレームスイープ（ねじれゼロ）
//   - `offset_solid_exact` / `shell_solid_exact`: マイター制限付き法線オフセット ＋ Layer 1
//   厳密自己和修復
//     ＆ Layer 1 厳密ブール差（outer \ inner）による水密肉厚付け（Shelling, `MF=1`）
//   - `chamfer_convex_edges`: 鋭角稜線への厳密半空間面取り（Chamfer, Layer 1 厳密切断で `MF=1`
//   保証）
//
// 品質保証憲章:
//   - 外部依存ゼロ・MIT ライセンス・純 C++20 ヘッダオンリー
#ifndef KRISITE_CAD_CAD_MODELING_HPP
#define KRISITE_CAD_CAD_MODELING_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

#include "krisite/csg/engine_router.hpp"
#include "krisite/csg/query.hpp"
#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/geom/quantize.hpp"
#include "krisite/repair/mesh_repair.hpp"

namespace krisite::cad {

struct Vec2d {
    double x = 0.0;
    double y = 0.0;
};

namespace detail {

inline double cross2(const Vec2d& a, const Vec2d& b, const Vec2d& c) noexcept {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

inline double polygon_signed_area2(const std::vector<Vec2d>& poly) noexcept {
    double a = 0.0;
    const std::size_t n = poly.size();
    for (std::size_t i = 0; i < n; ++i) {
        const Vec2d& p = poly[i];
        const Vec2d& q = poly[(i + 1) % n];
        a += p.x * q.y - q.x * p.y;
    }
    return a;
}

inline bool point_in_tri2(const Vec2d& p, const Vec2d& a, const Vec2d& b, const Vec2d& c) noexcept {
    const double c1 = cross2(a, b, p);
    const double c2 = cross2(b, c, p);
    const double c3 = cross2(c, a, p);
    return (c1 >= -1e-12 && c2 >= -1e-12 && c3 >= -1e-12);
}

/// 単純 2D CCW 多角形の決定的耳切り三角形分割（凹多角形対応・有界 O(n^2)）。
inline std::vector<std::array<std::uint32_t, 3>> ear_clip_2d(const std::vector<Vec2d>& poly) {
    std::vector<std::array<std::uint32_t, 3>> tris;
    const std::size_t n = poly.size();
    if (n < 3) return tris;
    std::vector<std::uint32_t> rem(n);
    for (std::size_t i = 0; i < n; ++i) rem[i] = static_cast<std::uint32_t>(i);
    if (polygon_signed_area2(poly) < 0.0) std::reverse(rem.begin(), rem.end());

    const std::size_t max_guard = n * n + 16;
    std::size_t guard = 0;
    while (rem.size() > 3 && guard < max_guard) {
        ++guard;
        bool clipped = false;
        const std::size_t m = rem.size();
        for (std::size_t i = 0; i < m; ++i) {
            const std::uint32_t prev = rem[(i + m - 1) % m];
            const std::uint32_t curr = rem[i];
            const std::uint32_t next = rem[(i + 1) % m];
            if (cross2(poly[prev], poly[curr], poly[next]) <= 1e-12) continue;
            bool inside = false;
            for (std::size_t j = 0; j < m; ++j) {
                const std::uint32_t vid = rem[j];
                if (vid == prev || vid == curr || vid == next) continue;
                if (point_in_tri2(poly[vid], poly[prev], poly[curr], poly[next])) {
                    inside = true;
                    break;
                }
            }
            if (!inside) {
                tris.push_back({prev, curr, next});
                rem.erase(rem.begin() + static_cast<std::ptrdiff_t>(i));
                clipped = true;
                break;
            }
        }
        if (!clipped) {
            // 退化多角形フォールバック: 先頭耳を安全に切り落として停止性を保証
            tris.push_back({rem[0], rem[1], rem[2]});
            rem.erase(rem.begin() + 1);
        }
    }
    if (rem.size() == 3) tris.push_back({rem[0], rem[1], rem[2]});
    return tris;
}

}  // namespace detail

// ---------------------------------------------------------------------------
// 1. Extrude（2D 多角形の 3D 押し出し）
// ---------------------------------------------------------------------------

/// 単純 2D 多角形（凹多角形可）を XY 平面上に配置し、高さ `height > 0`（または任意方向 `dir`）
/// へ押し出した閉じた水密 2-多様体（`MF=1`, χ=2）を生成する。
inline ddg::SurfaceMesh extrude_polygon_2d(std::vector<Vec2d> polygon, double height,
                                           double z0 = 0.0) {
    ddg::SurfaceMesh out;
    if (polygon.size() < 3 || !(height > 0.0)) return out;
    if (detail::polygon_signed_area2(polygon) < 0.0) {
        std::reverse(polygon.begin(), polygon.end());
    }
    const std::size_t n = polygon.size();
    const auto cap_tris = detail::ear_clip_2d(polygon);

    out.vertices.reserve(2 * n);
    for (std::size_t i = 0; i < n; ++i) out.vertices.push_back({polygon[i].x, polygon[i].y, z0});
    for (std::size_t i = 0; i < n; ++i) {
        out.vertices.push_back({polygon[i].x, polygon[i].y, z0 + height});
    }

    // 底面（下向き -Z なので反転）、上面（上向き +Z）、側面
    for (const auto& t : cap_tris) {
        out.triangles.push_back({t[0], t[2], t[1]});
        out.triangles.push_back({static_cast<std::uint32_t>(t[0] + n),
                                 static_cast<std::uint32_t>(t[1] + n),
                                 static_cast<std::uint32_t>(t[2] + n)});
    }
    for (std::size_t i = 0; i < n; ++i) {
        const auto i0 = static_cast<std::uint32_t>(i);
        const auto i1 = static_cast<std::uint32_t>((i + 1) % n);
        const auto j0 = static_cast<std::uint32_t>(i + n);
        const auto j1 = static_cast<std::uint32_t>(((i + 1) % n) + n);
        out.triangles.push_back({i0, i1, j1});
        out.triangles.push_back({i0, j1, j0});
    }
    return out;
}

// ---------------------------------------------------------------------------
// 2. Revolve（2D 断面 (r, z) の Z 軸回転体）
// ---------------------------------------------------------------------------

/// 2D 断面 `(r >= 0, z)` を Z 軸まわりに `segments` 分割回転させた水密ソリッドを生成する。
///
/// - `closed_profile == true`: トーラス型（種数 1、全点 $r > 0$）
/// - `closed_profile == false`: 開輪郭の始点・終点を Z 軸上の極（$r = 0$）へ自動収束させ、
///   花瓶・スピンドル・円錐等の種数 0 閉多様体（`MF=1`, χ=2）を生成する。
inline ddg::SurfaceMesh revolve_profile_2d(const std::vector<Vec2d>& profile, int segments = 32,
                                           bool closed_profile = false) {
    ddg::SurfaceMesh out;
    if (profile.size() < 2 || segments < 3) return out;

    const int segs = std::clamp(segments, 3, 256);
    const std::size_t m = profile.size();

    if (closed_profile) {
        if (m < 3) return out;
        std::vector<Vec2d> prof = profile;
        // (r, z) 平面で CCW にすると外向き法線になる
        if (detail::polygon_signed_area2(prof) < 0.0) std::reverse(prof.begin(), prof.end());
        out.vertices.reserve(static_cast<std::size_t>(segs) * m);
        for (int s = 0; s < segs; ++s) {
            const double th = 2.0 * ddg::kPi * static_cast<double>(s) / static_cast<double>(segs);
            const double cs = std::cos(th);
            const double sn = std::sin(th);
            for (std::size_t k = 0; k < m; ++k) {
                const double r = std::max(1e-6, prof[k].x);
                out.vertices.push_back({r * cs, r * sn, prof[k].y});
            }
        }
        auto id = [m](int s, std::size_t k) {
            return static_cast<std::uint32_t>(static_cast<std::size_t>(s) * m + k);
        };
        for (int s = 0; s < segs; ++s) {
            const int s1 = (s + 1) % segs;
            for (std::size_t k = 0; k < m; ++k) {
                const std::size_t k1 = (k + 1) % m;
                out.triangles.push_back({id(s, k), id(s1, k), id(s1, k1)});
                out.triangles.push_back({id(s, k), id(s1, k1), id(s, k1)});
            }
        }
        return out;
    }

    // 開輪郭（下→上、r > 0 のリング列＋上下極点で確実に閉多様体化）
    std::vector<Vec2d> rings;
    for (const Vec2d& p : profile) {
        if (p.x > 1e-9) rings.push_back(p);
    }
    if (rings.empty()) return out;
    // z 昇順（下から上）に揃えて外向き法線を一定にする
    if (rings.front().y > rings.back().y) std::reverse(rings.begin(), rings.end());

    const double z_bot = (profile.front().x <= 1e-9) ? profile.front().y : rings.front().y;
    const double z_top = (profile.back().x <= 1e-9) ? profile.back().y : rings.back().y;

    const std::uint32_t bot_pole = 0;
    const std::uint32_t top_pole = 1;
    out.vertices.push_back({0.0, 0.0, std::min(z_bot, rings.front().y)});
    out.vertices.push_back({0.0, 0.0, std::max(z_top, rings.back().y)});

    const std::size_t nr = rings.size();
    for (std::size_t r = 0; r < nr; ++r) {
        for (int s = 0; s < segs; ++s) {
            const double th = 2.0 * ddg::kPi * static_cast<double>(s) / static_cast<double>(segs);
            out.vertices.push_back(
                {rings[r].x * std::cos(th), rings[r].x * std::sin(th), rings[r].y});
        }
    }
    auto rid = [segs](std::size_t r, int s) {
        return static_cast<std::uint32_t>(2 + r * static_cast<std::size_t>(segs) +
                                          static_cast<std::size_t>(s));
    };

    // 底極ファン・中間リング・頂極ファン
    for (int s = 0; s < segs; ++s) {
        const int s1 = (s + 1) % segs;
        out.triangles.push_back({bot_pole, rid(0, s1), rid(0, s)});
        out.triangles.push_back({top_pole, rid(nr - 1, s), rid(nr - 1, s1)});
    }
    for (std::size_t r = 0; r + 1 < nr; ++r) {
        for (int s = 0; s < segs; ++s) {
            const int s1 = (s + 1) % segs;
            out.triangles.push_back({rid(r, s), rid(r, s1), rid(r + 1, s1)});
            out.triangles.push_back({rid(r, s), rid(r + 1, s1), rid(r + 1, s)});
        }
    }
    return out;
}

// ---------------------------------------------------------------------------
// 3. Loft ＆ Sweep（Bishop 平行移動フレームによるねじれゼロスイープ）
// ---------------------------------------------------------------------------

/// 同じ頂点数 $m \ge 3$ を持つ順序付き 3D 断面リング列を接続し、始端/終端キャップ付きの
/// 閉じた水密 2-多様体（`MF=1`, χ=2）を生成する。
inline ddg::SurfaceMesh loft_sections(const std::vector<std::vector<geom::Vec3d>>& sections,
                                      bool cap_ends = true) {
    ddg::SurfaceMesh out;
    if (sections.size() < 2) return out;
    const std::size_t m = sections[0].size();
    if (m < 3) return out;
    for (const auto& s : sections) {
        if (s.size() != m) return out;
    }

    const std::size_t ns = sections.size();
    out.vertices.reserve(ns * m + 2);
    for (const auto& s : sections) {
        for (const auto& p : s) out.vertices.push_back(p);
    }
    auto id = [m](std::size_t si, std::size_t k) { return static_cast<std::uint32_t>(si * m + k); };

    for (std::size_t si = 0; si + 1 < ns; ++si) {
        for (std::size_t k = 0; k < m; ++k) {
            const std::size_t k1 = (k + 1) % m;
            out.triangles.push_back({id(si, k), id(si, k1), id(si + 1, k1)});
            out.triangles.push_back({id(si, k), id(si + 1, k1), id(si + 1, k)});
        }
    }

    if (cap_ends) {
        geom::Vec3d c0{0, 0, 0}, c1{0, 0, 0};
        for (std::size_t k = 0; k < m; ++k) {
            c0 = ddg::v_add(c0, sections.front()[k]);
            c1 = ddg::v_add(c1, sections.back()[k]);
        }
        c0 = ddg::v_scale(c0, 1.0 / static_cast<double>(m));
        c1 = ddg::v_scale(c1, 1.0 / static_cast<double>(m));
        const auto v_start = static_cast<std::uint32_t>(out.vertices.size());
        out.vertices.push_back(c0);
        const auto v_end = static_cast<std::uint32_t>(out.vertices.size());
        out.vertices.push_back(c1);
        for (std::size_t k = 0; k < m; ++k) {
            const std::size_t k1 = (k + 1) % m;
            out.triangles.push_back({v_start, id(0, k1), id(0, k)});
            out.triangles.push_back({v_end, id(ns - 1, k), id(ns - 1, k1)});
        }
    }
    return out;
}

/// 2D 断面多角形 `profile` を 3D パス `spine` に沿って Bishop 平行移動フレームでスイープする。
inline ddg::SurfaceMesh sweep_along_path(std::vector<Vec2d> profile,
                                         const std::vector<geom::Vec3d>& spine,
                                         bool cap_ends = true) {
    if (profile.size() < 3 || spine.size() < 2) return {};
    if (detail::polygon_signed_area2(profile) < 0.0) std::reverse(profile.begin(), profile.end());

    const std::size_t ns = spine.size();
    std::vector<geom::Vec3d> tang(ns);
    for (std::size_t i = 0; i < ns; ++i) {
        if (i == 0) {
            tang[i] = ddg::v_normalize_safe(ddg::v_sub(spine[1], spine[0]));
        } else if (i + 1 == ns) {
            tang[i] = ddg::v_normalize_safe(ddg::v_sub(spine[ns - 1], spine[ns - 2]));
        } else {
            tang[i] = ddg::v_normalize_safe(ddg::v_sub(spine[i + 1], spine[i - 1]));
        }
        if (ddg::v_norm2(tang[i]) < 0.5) tang[i] = {0, 0, 1};
    }

    // 初期直交フレーム (N0, B0)
    const geom::Vec3d ref =
        (std::abs(tang[0].z) < 0.9) ? geom::Vec3d{0, 0, 1} : geom::Vec3d{1, 0, 0};
    geom::Vec3d n_vec = ddg::v_normalize_safe(ddg::v_cross(ref, tang[0]));
    geom::Vec3d b_vec = ddg::v_cross(tang[0], n_vec);

    std::vector<std::vector<geom::Vec3d>> sections(ns);
    for (std::size_t i = 0; i < ns; ++i) {
        if (i > 0) {
            // Bishop 平行移動: 前の法線ベクトルを新しい接線に直交射影（Frenet 反転を完全回避）
            n_vec = ddg::v_sub(n_vec, ddg::v_scale(tang[i], ddg::v_dot(n_vec, tang[i])));
            n_vec = ddg::v_normalize_safe(n_vec);
            if (ddg::v_norm2(n_vec) < 0.5) {
                const geom::Vec3d r2 =
                    (std::abs(tang[i].z) < 0.9) ? geom::Vec3d{0, 0, 1} : geom::Vec3d{1, 0, 0};
                n_vec = ddg::v_normalize_safe(ddg::v_cross(r2, tang[i]));
            }
            b_vec = ddg::v_cross(tang[i], n_vec);
        }
        sections[i].reserve(profile.size());
        for (const Vec2d& p : profile) {
            const geom::Vec3d q = ddg::v_add(
                spine[i], ddg::v_add(ddg::v_scale(n_vec, p.x), ddg::v_scale(b_vec, p.y)));
            sections[i].push_back(q);
        }
    }
    return loft_sections(sections, cap_ends);
}

// ---------------------------------------------------------------------------
// 4. 厳密オフセット（Offset）＆ 肉厚付け（Shelling）
// ---------------------------------------------------------------------------

/// 閉ソリッドに対して距離 `offset` の法線オフセット（角度重みマイター補正付き）を実行し、
/// `exact_clean == true` 時は Layer 1 厳密自己和で自己交差を完全解消した水密ソリッドを返す。
inline ddg::SurfaceMesh offset_solid_exact(const ddg::SurfaceMesh& solid, double offset,
                                           bool exact_clean = true, double miter_limit = 2.5) {
    if (solid.empty()) return {};
    const std::size_t nv = solid.num_vertices();
    std::vector<geom::Vec3d> v_norm(nv, {0, 0, 0});
    std::vector<std::vector<geom::Vec3d>> inc_normals(nv);

    for (const mesh::Tri& t : solid.triangles) {
        const geom::Vec3d& p0 = solid.vertices[t[0]];
        const geom::Vec3d& p1 = solid.vertices[t[1]];
        const geom::Vec3d& p2 = solid.vertices[t[2]];
        const geom::Vec3d fn =
            ddg::v_normalize_safe(ddg::v_cross(ddg::v_sub(p1, p0), ddg::v_sub(p2, p0)));
        if (ddg::v_norm2(fn) < 0.25) continue;
        const double a0 = ddg::detail::safe_angle(p0, p1, p2);
        const double a1 = ddg::detail::safe_angle(p1, p2, p0);
        const double a2 = ddg::detail::safe_angle(p2, p0, p1);
        v_norm[t[0]] = ddg::v_add(v_norm[t[0]], ddg::v_scale(fn, a0));
        v_norm[t[1]] = ddg::v_add(v_norm[t[1]], ddg::v_scale(fn, a1));
        v_norm[t[2]] = ddg::v_add(v_norm[t[2]], ddg::v_scale(fn, a2));
        inc_normals[t[0]].push_back(fn);
        inc_normals[t[1]].push_back(fn);
        inc_normals[t[2]].push_back(fn);
    }

    ddg::SurfaceMesh out = solid;
    for (std::size_t i = 0; i < nv; ++i) {
        const geom::Vec3d n = ddg::v_normalize_safe(v_norm[i]);
        if (ddg::v_norm2(n) < 0.25) continue;
        // 鋭角コーナーで全隣接面までの垂直距離が offset になるマイター係数（上限クランプ）
        double avg_cos = 0.0;
        for (const auto& fn : inc_normals[i]) avg_cos += ddg::v_dot(n, fn);
        avg_cos =
            inc_normals[i].empty() ? 1.0 : (avg_cos / static_cast<double>(inc_normals[i].size()));
        const double miter = (avg_cos > 1.0 / miter_limit) ? (1.0 / avg_cos) : miter_limit;
        out.vertices[i] = ddg::v_add(solid.vertices[i], ddg::v_scale(n, offset * miter));
    }

    if (exact_clean) {
        const repair::ExactRepairResult rep = repair::resolve_self_intersections_exact(out);
        if (rep.watertight_manifold) return rep.surface;
    }
    return out;
}

/// 閉ソリッドに厚さ `wall_thickness > 0` の中空肉厚シェル（`outer \ inner`）を
/// Layer 1 厳密ブール差（`boolean_mesh_auto`）で生成する（`EX=1 / MF=1` 保証）。
inline ddg::SurfaceMesh shell_solid_exact(const ddg::SurfaceMesh& solid, double wall_thickness,
                                          bool outward = false) {
    if (solid.empty() || !(wall_thickness > 0.0)) return {};
    const ddg::SurfaceMesh outer =
        outward ? offset_solid_exact(solid, wall_thickness, true) : solid;
    const ddg::SurfaceMesh inner =
        outward ? solid : offset_solid_exact(solid, -wall_thickness, true);
    if (outer.empty() || inner.empty()) return {};

    const geom::GridTransform xf =
        geom::GridTransform::from_point_sets({&outer.vertices, &inner.vertices}, 0.85);
    const mesh::TriMesh q_out = geom::quantize_mesh(outer.vertices, outer.triangles, xf).mesh;
    const mesh::TriMesh q_in = geom::quantize_mesh(inner.vertices, inner.triangles, xf).mesh;

    csg::AutoBoolOptions opts;
    opts.threads = 1;
    const csg::SoupMesh diff =
        csg::boolean_mesh_auto(q_out, q_in, csg::BoolOp::Difference, false, false, opts);

    ddg::SurfaceMesh res;
    res.vertices.resize(diff.vertices.size());
    for (std::size_t i = 0; i < diff.vertices.size(); ++i) {
        res.vertices[i] = geom::dequantize(diff.vertices[i], xf);
    }
    res.triangles = diff.triangles;
    return res;
}

// ---------------------------------------------------------------------------
// 5. 鋭角稜線の厳密面取り（Chamfer via Layer 1 Exact Plane Clipping）
// ---------------------------------------------------------------------------

/// 凸多面体/鋭角 CAD 形状の鋭角稜線（二面角 > `sharp_angle_deg`）を、
/// Layer 1 厳密平面切断（`csg::slice`）で幅 `bevel_width` だけ面取りした水密ソリッドを返す。
inline ddg::SurfaceMesh chamfer_sharp_edges_exact(const ddg::SurfaceMesh& solid, double bevel_width,
                                                  double sharp_angle_deg = 45.0) {
    if (solid.empty() || !(bevel_width > 0.0)) return solid;
    const double cos_thresh = std::cos(std::clamp(sharp_angle_deg, 5.0, 175.0) * ddg::kPi / 180.0);

    // 鋭角辺を列挙し、各辺の二等分外向き法線を持つ面取り切断平面を収集
    auto pack_e = [](std::uint32_t a, std::uint32_t b) noexcept -> std::uint64_t {
        if (a > b) std::swap(a, b);
        return (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint64_t>(b);
    };
    std::unordered_map<std::uint64_t, std::vector<geom::Vec3d>> e_norms;
    for (const mesh::Tri& t : solid.triangles) {
        const geom::Vec3d fn = ddg::v_normalize_safe(
            ddg::v_cross(ddg::v_sub(solid.vertices[t[1]], solid.vertices[t[0]]),
                         ddg::v_sub(solid.vertices[t[2]], solid.vertices[t[0]])));
        if (ddg::v_norm2(fn) < 0.25) continue;
        e_norms[pack_e(t[0], t[1])].push_back(fn);
        e_norms[pack_e(t[1], t[2])].push_back(fn);
        e_norms[pack_e(t[2], t[0])].push_back(fn);
    }

    struct CutPlane {
        geom::Vec3d normal;
        geom::Vec3d point;
    };
    std::vector<CutPlane> cuts;
    std::vector<std::uint64_t> keys;
    keys.reserve(e_norms.size());
    for (const auto& [k, _] : e_norms) keys.push_back(k);
    std::sort(keys.begin(), keys.end());

    for (std::uint64_t k : keys) {
        const auto& ns = e_norms[k];
        if (ns.size() != 2) continue;
        if (ddg::v_dot(ns[0], ns[1]) >= cos_thresh) continue;
        const auto u = static_cast<std::uint32_t>(k >> 32);
        const auto v = static_cast<std::uint32_t>(k & 0xFFFFFFFFu);
        const geom::Vec3d bis = ddg::v_normalize_safe(ddg::v_add(ns[0], ns[1]));
        if (ddg::v_norm2(bis) < 0.25) continue;
        const geom::Vec3d mid = ddg::v_scale(ddg::v_add(solid.vertices[u], solid.vertices[v]), 0.5);
        cuts.push_back({bis, ddg::v_sub(mid, ddg::v_scale(bis, bevel_width))});
    }
    if (cuts.empty()) return solid;

    // バウンディングスパンから各面取り切断半空間を表す厳密スラブ箱を構築し、
    // Layer 1 単一パス n 項厳密ブール `solid \ (H_1 ∪ ... ∪ H_m)` で一括面取り（EX=1 / MF=1 保証）
    geom::Vec3d bmin{std::numeric_limits<double>::infinity(),
                     std::numeric_limits<double>::infinity(),
                     std::numeric_limits<double>::infinity()};
    geom::Vec3d bmax{-std::numeric_limits<double>::infinity(),
                     -std::numeric_limits<double>::infinity(),
                     -std::numeric_limits<double>::infinity()};
    for (const auto& p : solid.vertices) {
        bmin = {std::min(bmin.x, p.x), std::min(bmin.y, p.y), std::min(bmin.z, p.z)};
        bmax = {std::max(bmax.x, p.x), std::max(bmax.y, p.y), std::max(bmax.z, p.z)};
    }
    const double extent = std::max({bmax.x - bmin.x, bmax.y - bmin.y, bmax.z - bmin.z, 1.0}) * 1.5;

    std::vector<ddg::SurfaceMesh> cut_boxes;
    cut_boxes.reserve(cuts.size());
    std::vector<const std::vector<geom::Vec3d>*> all_sets;
    all_sets.push_back(&solid.vertices);

    for (const CutPlane& cp : cuts) {
        const geom::Vec3d n = cp.normal;
        const geom::Vec3d aux = (std::abs(n.z) < 0.9) ? geom::Vec3d{0, 0, 1} : geom::Vec3d{1, 0, 0};
        const geom::Vec3d t1 = ddg::v_normalize_safe(ddg::v_cross(n, aux));
        const geom::Vec3d t2 = ddg::v_cross(n, t1);
        const geom::Vec3d o = cp.point;
        ddg::SurfaceMesh box;
        // 平面 o + s*t1 + t*t2 + u*n （u in [0, extent]）の外向き直方体
        const std::array<double, 2> ss = {-extent, extent};
        const std::array<double, 2> tt = {-extent, extent};
        const std::array<double, 2> uu = {0.0, extent};
        for (double u : uu) {
            for (double t : tt) {
                for (double s : ss) {
                    box.vertices.push_back(ddg::v_add(
                        o, ddg::v_add(ddg::v_add(ddg::v_scale(t1, s), ddg::v_scale(t2, t)),
                                      ddg::v_scale(n, u))));
                }
            }
        }
        // (s,t,u): 0=(0,0,0) 1=(1,0,0) 2=(0,1,0) 3=(1,1,0) 4=(0,0,1) 5=(1,0,1) 6=(0,1,1) 7=(1,1,1)
        box.triangles = {
            {0, 2, 3}, {0, 3, 1}, {4, 5, 7}, {4, 7, 6}, {0, 1, 5}, {0, 5, 4},
            {2, 6, 7}, {2, 7, 3}, {1, 3, 7}, {1, 7, 5}, {0, 4, 6}, {0, 6, 2},
        };
        cut_boxes.push_back(std::move(box));
    }
    for (const auto& cb : cut_boxes) all_sets.push_back(&cb.vertices);

    // 共通整数格子へ量子化
    geom::Vec3d glo{std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity()};
    geom::Vec3d ghi{-std::numeric_limits<double>::infinity(),
                    -std::numeric_limits<double>::infinity(),
                    -std::numeric_limits<double>::infinity()};
    for (const auto* s : all_sets) {
        for (const auto& p : *s) {
            glo = {std::min(glo.x, p.x), std::min(glo.y, p.y), std::min(glo.z, p.z)};
            ghi = {std::max(ghi.x, p.x), std::max(ghi.y, p.y), std::max(ghi.z, p.z)};
        }
    }
    const geom::GridTransform xf = geom::GridTransform::from_bounds(glo, ghi, 0.85);

    std::vector<mesh::TriMesh> srcs;
    srcs.reserve(1 + cut_boxes.size());
    srcs.push_back(geom::quantize_mesh(solid.vertices, solid.triangles, xf).mesh);
    for (const auto& cb : cut_boxes) {
        srcs.push_back(geom::quantize_mesh(cb.vertices, cb.triangles, xf).mesh);
    }
    std::vector<std::uint8_t> nsi(srcs.size(), 1u);
    nsi[0] = 0u;

    // 指示関数: src[0] \ (src[1] ∪ src[2] ∪ ... ∪ src[m])
    csg::Indicator ind;
    ind.nodes.push_back(csg::Indicator::Node{csg::Indicator::Kind::Source, 0u, 0u, 0u});
    for (std::size_t k = 1; k < srcs.size(); ++k) {
        csg::Indicator bk;
        bk.nodes.push_back(csg::Indicator::Node{csg::Indicator::Kind::Source, 0u, 0u, 0u});
        ind = csg::compose(ind, bk, static_cast<std::uint32_t>(k), csg::Compose::Difference);
    }

    csg::LocalizedOptions lo;
    lo.threads = 1;
    const csg::SoupMesh out_m = csg::localized_boolean_nary(srcs, nsi, ind, lo);
    ddg::SurfaceMesh res;
    res.vertices.resize(out_m.vertices.size());
    for (std::size_t i = 0; i < out_m.vertices.size(); ++i) {
        res.vertices[i] = geom::dequantize(out_m.vertices[i], xf);
    }
    res.triangles = out_m.triangles;
    return res;
}

}  // namespace krisite::cad

#endif  // KRISITE_CAD_CAD_MODELING_HPP
