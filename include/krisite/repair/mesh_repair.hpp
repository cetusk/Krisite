// Krisite — 図形の補償・修復・穴埋め・欠損ソリッド化（Phase 10）
//
// Layer 2 (Exact-Certified Repair):
//   - `resolve_self_intersections_exact`: Layer 1 `localized_boolean_nary`（単一パス厳密自己和）
//     による自己交差解消・外皮抽出（`EX=1` / `MF=1` 検証付き）
//   - `fill_holes_biharmonic`: 順序付き境界ループ検出 ＋ Liepa (2003) 最小面積/最小二面角
//     動的計画法三角形化 ＋ 内部細分 ＋ Phase 9B `biharmonic_interpolate` ($C^1$ 曲率連続補完)
//   - `solidify_open_mesh_gwn`: Phase 8 `MeshGwn` $w(x)=0.5$ 等値面＋MT6 による欠損/開曲面の
//     水密ソリッド化（`MF=1` 保証）
//
// 品質保証憲章:
//   - 外部依存ゼロ・MIT ライセンス・純 C++20 ヘッダオンリー
//   - 退化/極大穴でも有界計算量・NaN 防護で必ず終了する
#ifndef KRISITE_REPAIR_MESH_REPAIR_HPP
#define KRISITE_REPAIR_MESH_REPAIR_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

#include "krisite/csg/localized_boolean.hpp"
#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/geom/quantize.hpp"
#include "krisite/gwn/mesh_gwn.hpp"
#include "krisite/mesh/topology.hpp"
#include "krisite/reconstruct/surface_reconstruct.hpp"

namespace krisite::repair {

// ---------------------------------------------------------------------------
// 1. 厳密自己交差解消＆外皮抽出（Layer 1 厳密ブール直結）
// ---------------------------------------------------------------------------

struct ExactRepairOptions {
    /// 並列スレッド数（0 で自動、1 で単一スレッド）。
    unsigned threads = 1;
    /// 量子化時の座標空間充填率。
    double quantize_fill = 0.85;
};

struct ExactRepairResult {
    ddg::SurfaceMesh surface;
    mesh::TopologyReport topology{};
    bool watertight_manifold = false;
};

/// 自己交差を含む閉曲面（または複数重なりシェル）を、Layer 1 の衝突局所化厳密自己和
/// (`localized_boolean_nary`) でワンパス水密外皮 (`MF=1`) へ修復する。
inline ExactRepairResult resolve_self_intersections_exact(const ddg::SurfaceMesh& input,
                                                          const ExactRepairOptions& opts = {}) {
    ExactRepairResult res;
    if (input.empty()) return res;

    const geom::GridTransform xf =
        geom::GridTransform::from_points(input.vertices, opts.quantize_fill);
    const mesh::TriMesh q = geom::quantize_mesh(input.vertices, input.triangles, xf).mesh;
    if (q.empty()) return res;

    csg::Indicator ind;
    ind.nodes.push_back(csg::Indicator::Node{csg::Indicator::Kind::Source, 0u, 0u, 0u});
    csg::LocalizedOptions lo;
    lo.threads = opts.threads;
    const csg::SoupMesh out = csg::localized_boolean_nary({q}, {0u}, ind, lo);

    res.topology = mesh::check_topology(out.triangles);
    res.watertight_manifold = res.topology.ok();
    res.surface.vertices.resize(out.vertices.size());
    for (std::size_t i = 0; i < out.vertices.size(); ++i) {
        res.surface.vertices[i] = geom::dequantize(out.vertices[i], xf);
    }
    res.surface.triangles = out.triangles;
    return res;
}

// ---------------------------------------------------------------------------
// 2. 穴埋め（Liepa 2003 最小面積/二面角 DP）＋ Biharmonic 曲率連続フェアリング
// ---------------------------------------------------------------------------

struct HoleFillOptions {
    /// この辺数以下の境界ループのみ穴として埋める（巨大な外周開境界を誤って塞ぐのを防ぐ）。
    std::size_t max_hole_edges = 256;
    /// true のとき、5 角形以上の穴パッチに重心細分を入れて内部自由度を作る。
    bool subdivide_patch = true;
    /// true のとき、Phase 9B `ddg::biharmonic_interpolate` でパッチ内部頂点を
    /// 周囲 2-ring に $C^1$ 滑らかに接続させる。
    bool fair_biharmonic = true;
    /// 二面角コストの重み（面積に対する相対重み）。
    double dihedral_weight = 0.5;
};

struct HoleFillResult {
    ddg::SurfaceMesh surface;
    std::size_t holes_detected = 0;
    std::size_t holes_filled = 0;
    std::size_t added_triangles = 0;
    std::size_t added_vertices = 0;
};

namespace detail {

inline double tri_area(const geom::Vec3d& a, const geom::Vec3d& b, const geom::Vec3d& c) noexcept {
    return 0.5 * ddg::v_norm(ddg::v_cross(ddg::v_sub(b, a), ddg::v_sub(c, a)));
}

inline geom::Vec3d tri_normal(const geom::Vec3d& a, const geom::Vec3d& b,
                              const geom::Vec3d& c) noexcept {
    return ddg::v_normalize_safe(ddg::v_cross(ddg::v_sub(b, a), ddg::v_sub(c, a)));
}

inline double dihedral_angle_rad(const geom::Vec3d& n1, const geom::Vec3d& n2) noexcept {
    if (ddg::v_norm2(n1) < 0.25 || ddg::v_norm2(n2) < 0.25) return 0.0;
    return std::acos(std::clamp(ddg::v_dot(n1, n2), -1.0, 1.0));
}

/// 順序付き穴ループ `loop`（既存メッシュの有向境界辺 `loop[i] -> loop[i+1]` 順）に対し、
/// 逆向きパッチ辺 `loop[i+1] -> loop[i]` を持つ最適三角形分割（Liepa 2003 DP）を返す。
inline std::vector<mesh::Tri> triangulate_hole_dp(const std::vector<geom::Vec3d>& verts,
                                                  const std::vector<std::uint32_t>& loop,
                                                  const std::vector<geom::Vec3d>& bnd_edge_normals,
                                                  double dihedral_weight) {
    const std::size_t k = loop.size();
    std::vector<mesh::Tri> tris;
    if (k < 3) return tris;
    if (k == 3) {
        // 既存境界辺 (0->1, 1->2, 2->0) に対し逆向き (0, 2, 1) で塞ぐ
        tris.push_back({loop[0], loop[2], loop[1]});
        return tris;
    }

    const double kInf = std::numeric_limits<double>::infinity();
    std::vector<std::vector<double>> cost(k, std::vector<double>(k, kInf));
    std::vector<std::vector<std::size_t>> split(k, std::vector<std::size_t>(k, 0));
    std::vector<std::vector<geom::Vec3d>> sub_norm(k, std::vector<geom::Vec3d>(k, {0, 0, 0}));

    // 長さ 1 の辺（既存メッシュ境界辺）の法線を初期化
    for (std::size_t i = 0; i + 1 < k; ++i) {
        cost[i][i + 1] = 0.0;
        sub_norm[i][i + 1] = bnd_edge_normals[i];
    }

    // 代表スケール（辺長二乗平均）で面積項を無次元化
    double avg_e2 = 0.0;
    for (std::size_t i = 0; i < k; ++i) {
        avg_e2 += ddg::v_norm2(ddg::v_sub(verts[loop[(i + 1) % k]], verts[loop[i]]));
    }
    const double area_scale = std::max(avg_e2 / static_cast<double>(k), 1e-18);

    for (std::size_t len = 2; len < k; ++len) {
        for (std::size_t i = 0; i + len < k; ++i) {
            const std::size_t j = i + len;
            for (std::size_t m = i + 1; m < j; ++m) {
                // パッチ三角形は既存境界 (i->m->j) と逆向き (i, j, m)
                const geom::Vec3d& pi = verts[loop[i]];
                const geom::Vec3d& pj = verts[loop[j]];
                const geom::Vec3d& pm = verts[loop[m]];
                const double a = tri_area(pi, pj, pm);
                const geom::Vec3d n = tri_normal(pi, pj, pm);

                double dih = 0.0;
                dih = std::max(dih, dihedral_angle_rad(n, sub_norm[i][m]));
                dih = std::max(dih, dihedral_angle_rad(n, sub_norm[m][j]));
                if (i == 0 && j == k - 1) {
                    dih = std::max(dih, dihedral_angle_rad(n, bnd_edge_normals[k - 1]));
                }

                const double c = cost[i][m] + cost[m][j] + (a / area_scale) + dihedral_weight * dih;
                if (c < cost[i][j]) {
                    cost[i][j] = c;
                    split[i][j] = m;
                    sub_norm[i][j] = n;
                }
            }
        }
    }

    // 非再帰スタックで最適三角形列を復元（深い穴でもスタックオーバーフローしない）
    std::vector<std::pair<std::size_t, std::size_t>> stack;
    stack.emplace_back(0, k - 1);
    while (!stack.empty()) {
        const auto [i, j] = stack.back();
        stack.pop_back();
        if (j <= i + 1) continue;
        const std::size_t m = split[i][j];
        if (m <= i || m >= j) continue;
        tris.push_back({loop[i], loop[j], loop[m]});
        stack.emplace_back(i, m);
        stack.emplace_back(m, j);
    }
    return tris;
}

}  // namespace detail

/// 開いた境界ループ（穴）を検出し、最適 DP 三角形化 ＋（任意）重心細分・Biharmonic 補完で
/// 水密に塞ぐ。
inline HoleFillResult fill_holes_biharmonic(const ddg::SurfaceMesh& input,
                                            const HoleFillOptions& opts = {}) {
    HoleFillResult res;
    res.surface = input;
    if (input.empty()) return res;

    const ddg::SurfaceTopology topo = ddg::build_topology(input);
    res.holes_detected = topo.boundary_loops.size();
    if (topo.boundary_loops.empty()) return res;

    // 既存有向辺 (u->v) の隣接三角形法線を引けるマップを構築
    auto pack_dir = [](std::uint32_t a, std::uint32_t b) noexcept -> std::uint64_t {
        return (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint64_t>(b);
    };
    std::unordered_map<std::uint64_t, geom::Vec3d> dir_norm;
    dir_norm.reserve(input.triangles.size() * 3 + 16);
    for (const mesh::Tri& t : input.triangles) {
        const geom::Vec3d n =
            detail::tri_normal(input.vertices[t[0]], input.vertices[t[1]], input.vertices[t[2]]);
        dir_norm[pack_dir(t[0], t[1])] = n;
        dir_norm[pack_dir(t[1], t[2])] = n;
        dir_norm[pack_dir(t[2], t[0])] = n;
    }

    const std::size_t orig_nv = res.surface.vertices.size();

    for (const auto& loop : topo.boundary_loops) {
        const std::size_t k = loop.size();
        if (k < 3 || k > opts.max_hole_edges) continue;

        std::vector<geom::Vec3d> bnd_norms(k, {0.0, 0.0, 0.0});
        for (std::size_t i = 0; i < k; ++i) {
            const auto it = dir_norm.find(pack_dir(loop[i], loop[(i + 1) % k]));
            if (it != dir_norm.end()) bnd_norms[i] = it->second;
        }

        std::vector<mesh::Tri> patch = detail::triangulate_hole_dp(res.surface.vertices, loop,
                                                                   bnd_norms, opts.dihedral_weight);
        if (patch.empty()) continue;

        if (opts.subdivide_patch && k >= 5) {
            // パッチ重心を追加して全境界辺と接続する星形細分＋さらに1段辺中点細分ではなく、
            // DP 三角形群の各三角形を重心 1-to-3 分割すれば元の最適境界トポロジーを保ったまま
            // 滑らかな Biharmonic 自由度（パッチ内部頂点）を得られる！
            std::vector<mesh::Tri> refined;
            refined.reserve(patch.size() * 3);
            for (const mesh::Tri& t : patch) {
                const geom::Vec3d& p0 = res.surface.vertices[t[0]];
                const geom::Vec3d& p1 = res.surface.vertices[t[1]];
                const geom::Vec3d& p2 = res.surface.vertices[t[2]];
                const geom::Vec3d c{(p0.x + p1.x + p2.x) / 3.0, (p0.y + p1.y + p2.y) / 3.0,
                                    (p0.z + p1.z + p2.z) / 3.0};
                const auto cid = static_cast<std::uint32_t>(res.surface.vertices.size());
                res.surface.vertices.push_back(c);
                ++res.added_vertices;
                refined.push_back({t[0], t[1], cid});
                refined.push_back({t[1], t[2], cid});
                refined.push_back({t[2], t[0], cid});
            }
            patch = std::move(refined);
        }

        for (const mesh::Tri& t : patch) {
            res.surface.triangles.push_back(t);
            ++res.added_triangles;
        }
        ++res.holes_filled;
    }

    // Biharmonic 曲率連続フェアリング（元の頂点はすべて固定、新規パッチ内部頂点のみ最適化）
    if (opts.fair_biharmonic && res.added_vertices > 0) {
        const std::size_t nv = res.surface.vertices.size();
        std::vector<std::uint8_t> is_fixed(nv, 0);
        std::vector<double> fx(nv, 0.0), fy(nv, 0.0), fz(nv, 0.0);
        for (std::size_t i = 0; i < orig_nv; ++i) {
            is_fixed[i] = 1;
            fx[i] = res.surface.vertices[i].x;
            fy[i] = res.surface.vertices[i].y;
            fz[i] = res.surface.vertices[i].z;
        }
        const std::vector<double> sx = ddg::biharmonic_interpolate(res.surface, is_fixed, fx);
        const std::vector<double> sy = ddg::biharmonic_interpolate(res.surface, is_fixed, fy);
        const std::vector<double> sz = ddg::biharmonic_interpolate(res.surface, is_fixed, fz);
        for (std::size_t i = orig_nv; i < nv; ++i) {
            if (std::isfinite(sx[i]) && std::isfinite(sy[i]) && std::isfinite(sz[i])) {
                res.surface.vertices[i] = {sx[i], sy[i], sz[i]};
            }
        }
    }
    return res;
}

// ---------------------------------------------------------------------------
// 3. 欠損・開曲面のソリッド化（Phase 8 MeshGwn $w(x)=0.5$ 等値面＋MT6）
// ---------------------------------------------------------------------------

/// 大きな欠損や非多様体を含む開曲面メッシュに対し、Phase 8 `gwn::MeshGwn` による
/// 一般化巻き数 $w(x)=0.5$ 等値面を MT6 で抽出して水密閉多様体（`MF=1`）へソリッド化する。
inline ddg::SurfaceMesh solidify_open_mesh_gwn(
    const ddg::SurfaceMesh& open_mesh, const reconstruct::GwnReconstructOptions& opts = {}) {
    if (open_mesh.empty()) return {};

    geom::Vec3d bmin{std::numeric_limits<double>::infinity(),
                     std::numeric_limits<double>::infinity(),
                     std::numeric_limits<double>::infinity()};
    geom::Vec3d bmax{-std::numeric_limits<double>::infinity(),
                     -std::numeric_limits<double>::infinity(),
                     -std::numeric_limits<double>::infinity()};
    for (const auto& p : open_mesh.vertices) {
        bmin.x = std::min(bmin.x, p.x);
        bmin.y = std::min(bmin.y, p.y);
        bmin.z = std::min(bmin.z, p.z);
        bmax.x = std::max(bmax.x, p.x);
        bmax.y = std::max(bmax.y, p.y);
        bmax.z = std::max(bmax.z, p.z);
    }
    const double max_ext = std::max({bmax.x - bmin.x, bmax.y - bmin.y, bmax.z - bmin.z, 1e-6});
    const double pad = max_ext * std::max(0.05, opts.pad_ratio);
    bmin = {bmin.x - pad, bmin.y - pad, bmin.z - pad};
    bmax = {bmax.x + pad, bmax.y + pad, bmax.z + pad};

    const std::int32_t res = std::clamp<std::int32_t>(opts.resolution, 6, 160);
    const double h =
        std::max({bmax.x - bmin.x, bmax.y - bmin.y, bmax.z - bmin.z}) / static_cast<double>(res);

    reconstruct::IsosurfaceGridSpec spec;
    spec.bmin = bmin;
    spec.bmax = bmax;
    spec.nx =
        std::max<std::int32_t>(4, static_cast<std::int32_t>(std::ceil((bmax.x - bmin.x) / h)));
    spec.ny =
        std::max<std::int32_t>(4, static_cast<std::int32_t>(std::ceil((bmax.y - bmin.y) / h)));
    spec.nz =
        std::max<std::int32_t>(4, static_cast<std::int32_t>(std::ceil((bmax.z - bmin.z) / h)));
    spec.iso = opts.iso;

    const std::int32_t gx = spec.nx + 1;
    const std::int32_t gy = spec.ny + 1;
    const std::int32_t gz = spec.nz + 1;
    const double dx = (spec.bmax.x - spec.bmin.x) / static_cast<double>(spec.nx);
    const double dy = (spec.bmax.y - spec.bmin.y) / static_cast<double>(spec.ny);
    const double dz = (spec.bmax.z - spec.bmin.z) / static_cast<double>(spec.nz);

    std::vector<geom::Vec3d> queries;
    queries.reserve(static_cast<std::size_t>(gx) * static_cast<std::size_t>(gy) *
                    static_cast<std::size_t>(gz));
    for (std::int32_t iz = 0; iz < gz; ++iz) {
        for (std::int32_t iy = 0; iy < gy; ++iy) {
            for (std::int32_t ix = 0; ix < gx; ++ix) {
                queries.push_back({spec.bmin.x + static_cast<double>(ix) * dx,
                                   spec.bmin.y + static_cast<double>(iy) * dy,
                                   spec.bmin.z + static_cast<double>(iz) * dz});
            }
        }
    }

    const gwn::MeshGwn mgwn(open_mesh.vertices, open_mesh.triangles);
    std::vector<double> vals = mgwn.eval_batch(queries, opts.gwn_beta, opts.threads);
    return reconstruct::extract_isosurface_mt6(spec, std::move(vals));
}

}  // namespace krisite::repair

#endif  // KRISITE_REPAIR_MESH_REPAIR_HPP
