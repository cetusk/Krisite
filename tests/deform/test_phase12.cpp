// Krisite — Phase 12 総合単体テスト（弾性/非弾性変形・スカルプト・CAD・Exact SDF・ACD）
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <utility>
#include <vector>

#include "krisite/krisite.hpp"

namespace {

using namespace krisite;

int g_checks = 0;
int g_fails = 0;

void expect(bool cond, const char* msg) {
    ++g_checks;
    if (!cond) {
        ++g_fails;
        std::fprintf(stderr, "FAIL: %s\n", msg);
    }
}

ddg::SurfaceMesh make_icosphere(double radius, int subdivisions) {
    const double phi = (1.0 + std::sqrt(5.0)) * 0.5;
    ddg::SurfaceMesh m;
    m.vertices = {
        {-1, phi, 0},  {1, phi, 0},  {-1, -phi, 0}, {1, -phi, 0}, {0, -1, phi},  {0, 1, phi},
        {0, -1, -phi}, {0, 1, -phi}, {phi, 0, -1},  {phi, 0, 1},  {-phi, 0, -1}, {-phi, 0, 1},
    };
    for (auto& v : m.vertices) v = ddg::v_scale(ddg::v_normalize_safe(v), radius);
    m.triangles = {
        {0, 11, 5},  {0, 5, 1},  {0, 1, 7},  {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4},
        {11, 10, 2}, {10, 7, 6}, {7, 1, 8},  {3, 9, 4},  {3, 4, 2},   {3, 2, 6}, {3, 6, 8},
        {3, 8, 9},   {4, 9, 5},  {2, 4, 11}, {6, 2, 10}, {8, 6, 7},   {9, 8, 1},
    };
    for (int s = 0; s < subdivisions; ++s) {
        std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint32_t> mid;
        auto get_mid = [&](std::uint32_t a, std::uint32_t b) -> std::uint32_t {
            if (a > b) std::swap(a, b);
            const auto key = std::make_pair(a, b);
            auto it = mid.find(key);
            if (it != mid.end()) return it->second;
            const auto id = static_cast<std::uint32_t>(m.vertices.size());
            m.vertices.push_back(ddg::v_scale(
                ddg::v_normalize_safe(ddg::v_add(m.vertices[a], m.vertices[b])), radius));
            mid[key] = id;
            return id;
        };
        std::vector<mesh::Tri> nxt;
        nxt.reserve(m.triangles.size() * 4);
        for (const auto& t : m.triangles) {
            const std::uint32_t a = get_mid(t[0], t[1]);
            const std::uint32_t b = get_mid(t[1], t[2]);
            const std::uint32_t c = get_mid(t[2], t[0]);
            nxt.push_back({t[0], a, c});
            nxt.push_back({t[1], b, a});
            nxt.push_back({t[2], c, b});
            nxt.push_back({a, b, c});
        }
        m.triangles = std::move(nxt);
    }
    return m;
}

ddg::SurfaceMesh make_box(geom::Vec3d lo, geom::Vec3d hi) {
    ddg::SurfaceMesh m;
    m.vertices = {
        {lo.x, lo.y, lo.z}, {hi.x, lo.y, lo.z}, {hi.x, hi.y, lo.z}, {lo.x, hi.y, lo.z},
        {lo.x, lo.y, hi.z}, {hi.x, lo.y, hi.z}, {hi.x, hi.y, hi.z}, {lo.x, hi.y, hi.z},
    };
    m.triangles = {
        {0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4},
        {2, 3, 7}, {2, 7, 6}, {1, 2, 6}, {1, 6, 5}, {3, 0, 4}, {3, 4, 7},
    };
    return m;
}

double signed_volume(const ddg::SurfaceMesh& m) {
    double v = 0.0;
    for (const auto& t : m.triangles) {
        v += ddg::v_dot(m.vertices[t[0]], ddg::v_cross(m.vertices[t[1]], m.vertices[t[2]])) / 6.0;
    }
    return v;
}

void test_arap_biharmonic_and_mvc() {
    const ddg::SurfaceMesh sph = make_icosphere(1.0, 2);
    const std::size_t nv = sph.num_vertices();

    // 1. ARAP 剛体 90 度回転再現テスト（上下極域ハンドルを 90 度回転 → 全自由頂点が厳密回転）
    std::vector<std::uint8_t> is_h(nv, 0);
    std::vector<geom::Vec3d> hpos = sph.vertices;
    for (std::size_t i = 0; i < nv; ++i) {
        if (std::abs(sph.vertices[i].z) > 0.72) {
            is_h[i] = 1;
            // Z 軸周り 90 度回転: (x, y, z) -> (-y, x, z)
            hpos[i] = {-sph.vertices[i].y, sph.vertices[i].x, sph.vertices[i].z};
        }
    }
    deform::ArapOptions aopts;
    aopts.max_iters = 25;
    aopts.rel_tol = 1e-10;
    const deform::DeformResult arap_rot = deform::deform_arap(sph, is_h, hpos, aopts);
    double max_rot_err = 0.0;
    for (std::size_t i = 0; i < nv; ++i) {
        const geom::Vec3d exact{-sph.vertices[i].y, sph.vertices[i].x, sph.vertices[i].z};
        max_rot_err =
            std::max(max_rot_err, ddg::v_norm(ddg::v_sub(arap_rot.surface.vertices[i], exact)));
    }
    expect(max_rot_err < 1e-6, "ARAP reproduces exact 90-deg rigid rotation (<1e-6)");

    // 2. Biharmonic 滑らか伸縮変形（上下極を引っ張る）
    std::vector<geom::Vec3d> pull_pos = sph.vertices;
    for (std::size_t i = 0; i < nv; ++i) {
        if (is_h[i]) pull_pos[i].z += (sph.vertices[i].z > 0.0 ? 0.35 : -0.35);
    }
    const ddg::SurfaceMesh bih = deform::deform_biharmonic(sph, is_h, pull_pos);
    const ddg::SurfaceTopology t_bih = ddg::build_topology(bih);
    expect(t_bih.is_closed && t_bih.euler_characteristic == 2, "Biharmonic preserves MF=1 chi=2");
    expect(signed_volume(bih) > signed_volume(sph), "Biharmonic stretch increases volume");

    // 3. 3D Mean Value Coordinates ケージ変形: 任意アフィン変換の厳密再現 (<1e-11)
    const ddg::SurfaceMesh cage = make_box({-2.0, -2.0, -2.0}, {2.0, 2.0, 2.0});
    auto affine = [](const geom::Vec3d& p) -> geom::Vec3d {
        return {1.3 * p.x + 0.25 * p.y + 0.4, -0.15 * p.x + 0.85 * p.y + 0.2 * p.z - 0.3,
                1.15 * p.z + 0.5};
    };
    std::vector<geom::Vec3d> def_cage(cage.num_vertices());
    for (std::size_t i = 0; i < cage.num_vertices(); ++i) def_cage[i] = affine(cage.vertices[i]);
    const ddg::SurfaceMesh mvc = deform::deform_cage_mvc(sph, cage, def_cage);
    double max_mvc_err = 0.0;
    for (std::size_t i = 0; i < nv; ++i) {
        max_mvc_err = std::max(max_mvc_err,
                               ddg::v_norm(ddg::v_sub(mvc.vertices[i], affine(sph.vertices[i]))));
    }
    expect(max_mvc_err < 1e-11, "MVC cage reproduces arbitrary 3D affine transform (<1e-11)");
}

void test_tet_fem_elastic_vs_plastic_and_sculpt_nsi() {
    // 1. Phase 9A 厳密 Delaunay 四面体メッシュ（3x2x2 バー）上の弾性 vs von Mises 弾塑性 FEM
    std::vector<geom::Vec3d> bar_pts;
    for (int x = 0; x <= 2; ++x)
        for (int y = 0; y <= 1; ++y)
            for (int z = 0; z <= 1; ++z)
                bar_pts.push_back(
                    {static_cast<double>(x), static_cast<double>(y), static_cast<double>(z)});
    const geom::GridTransform xf = geom::GridTransform::from_points(bar_pts, 0.85);
    std::vector<geom::IPoint> ipts(bar_pts.size());
    for (std::size_t i = 0; i < bar_pts.size(); ++i) ipts[i] = geom::quantize(bar_pts[i], xf);
    const delaunay::Delaunay3D del = delaunay::delaunay_3d(ipts);
    expect(!del.tets.empty(), "Delaunay bar tet mesh built");

    auto run_fem = [&](bool plastic) -> std::pair<double, std::size_t> {
        deform::TetFemMesh fm = deform::TetFemMesh::from_delaunay(del, xf);
        const std::size_t nv = fm.positions.size();
        std::vector<std::uint8_t> fixed(nv, 0);
        std::vector<geom::Vec3d> ext(nv, {0, 0, 0});
        for (std::size_t i = 0; i < nv; ++i) {
            if (fm.rest_positions[i].x < 0.1) fixed[i] = 1;
            if (fm.rest_positions[i].x > 1.9) ext[i] = {3500.0, 0.0, 0.0};
        }
        deform::TetFemMaterial mat;
        mat.young_modulus = 1e4;
        mat.poisson_ratio = 0.3;
        mat.density = 500.0;
        mat.enable_plasticity = plastic;
        mat.yield_strain = 0.05;
        mat.plastic_flow_rate = 0.9;

        std::size_t max_yielded = 0;
        // 負荷フェーズ（45 ステップ引っ張り）
        for (int s = 0; s < 45; ++s) {
            deform::step_tet_fem(fm, mat, fixed, ext, 0.0025, 0.94);
            max_yielded = std::max(max_yielded, fm.yielded_tets);
        }
        // 除荷フェーズ（外力 0 で 240 ステップ緩和：弾性体は原形へ復元、塑性体は永久伸びを保持）
        const std::vector<geom::Vec3d> zero_f(nv, {0, 0, 0});
        for (int s = 0; s < 240; ++s) {
            deform::step_tet_fem(fm, mat, fixed, zero_f, 0.0025, 0.96);
        }
        double avg_dx = 0.0;
        int cnt = 0;
        for (std::size_t i = 0; i < nv; ++i) {
            expect(std::isfinite(fm.positions[i].x) && std::isfinite(fm.positions[i].y) &&
                       std::isfinite(fm.positions[i].z),
                   "FEM positions remain finite");
            if (fm.rest_positions[i].x > 1.9) {
                avg_dx += (fm.positions[i].x - fm.rest_positions[i].x);
                ++cnt;
            }
        }
        return {cnt > 0 ? (avg_dx / cnt) : 0.0, max_yielded};
    };

    const auto [el_res_dx, el_yield] = run_fem(false);
    const auto [pl_res_dx, pl_yield] = run_fem(true);
    expect(el_yield == 0, "elastic FEM has 0 yielded tets");
    expect(pl_yield > 0, "plastic FEM triggers von Mises yielding");
    expect(pl_res_dx > el_res_dx + 0.03,
           "plastic FEM retains strictly larger permanent deformation after unloading");

    // 2. Dynamic Topology スカルプト ＋ 非自己交差自動保証モード
    const ddg::SurfaceMesh sph = make_icosphere(1.0, 2);
    deform::SculptBrushOptions sopts;
    sopts.type = deform::SculptBrushType::Grab;
    sopts.center = {0.0, 0.0, 1.0};
    sopts.direction = {0.0, 0.0, -1.0};
    sopts.radius = 0.75;
    sopts.strength = 2.6;  // 反対側の壁を突き破る極端な大変形（確実に自己交差を発生させる）
    sopts.dynamic_topology = true;
    sopts.auto_repair_self_intersection = true;
    const deform::DeformResult sc = deform::sculpt_brush_stroke(sph, sopts);
    expect(sc.had_self_intersection && sc.repaired_self_intersection,
           "extreme sculpt detected & auto-repaired self-intersection via Layer 1");
    const ddg::SurfaceTopology t_sc = ddg::build_topology(sc.surface);
    expect(t_sc.is_closed && t_sc.is_edge_manifold, "auto-repaired sculpt mesh is watertight MF=1");
    const geom::GridTransform xf_sc = geom::GridTransform::from_points(sc.surface.vertices, 0.85);
    const mesh::TriMesh q_sc =
        geom::quantize_mesh(sc.surface.vertices, sc.surface.triangles, xf_sc).mesh;
    expect(!mesh::is_self_intersecting(q_sc),
           "auto-repaired sculpt mesh strictly NSI-free by Layer 1");

    std::printf(
        "  [FEM] elastic_resid=%.4f (yield=%zu) vs plastic_resid=%.4f (yield=%zu) | "
        "[Sculpt] self_int=%d repaired=%d MF=1\n",
        el_res_dx, el_yield, pl_res_dx, pl_yield, sc.had_self_intersection ? 1 : 0,
        sc.repaired_self_intersection ? 1 : 0);
}

void test_cad_modeling_and_exact_sdf_acd() {
    // 1. 凹 L 字 2D 多角形の押し出し (面積 3.0 × 高さ 2.0 = 体積 6.0)
    const std::vector<cad::Vec2d> l_poly = {{0, 0}, {2, 0}, {2, 1}, {1, 1}, {1, 2}, {0, 2}};
    const ddg::SurfaceMesh l_solid = cad::extrude_polygon_2d(l_poly, 2.0);
    const ddg::SurfaceTopology t_l = ddg::build_topology(l_solid);
    expect(t_l.is_closed && t_l.is_edge_manifold && t_l.euler_characteristic == 2,
           "extruded L-solid MF=1 chi=2");
    expect(std::abs(signed_volume(l_solid) - 6.0) < 1e-9, "extruded L-solid exact volume == 6.0");

    // 2. Revolve（閉輪郭トーラス型 g=1 ＋ 開輪郭スピンドル型 g=0）
    const ddg::SurfaceMesh rev_tor =
        cad::revolve_profile_2d({{1.0, -0.3}, {1.6, -0.3}, {1.6, 0.3}, {1.0, 0.3}}, 24, true);
    const ddg::SurfaceTopology t_rt = ddg::build_topology(rev_tor);
    expect(t_rt.is_closed && t_rt.is_edge_manifold && t_rt.genus == 1, "revolve closed -> genus=1");

    const ddg::SurfaceMesh rev_vase = cad::revolve_profile_2d(
        {{0.0, 0.0}, {0.6, 0.2}, {0.4, 0.8}, {0.7, 1.4}, {0.0, 1.6}}, 24, false);
    const ddg::SurfaceTopology t_rv = ddg::build_topology(rev_vase);
    expect(t_rv.is_closed && t_rv.is_edge_manifold && t_rv.genus == 0,
           "revolve open -> closed MF=1 genus=0");

    // 3. Sweep（Bishop フレームで 3D 曲線パスに沿って正方形をスイープ）
    std::vector<geom::Vec3d> spine;
    for (int i = 0; i <= 10; ++i) {
        const double th = 0.5 * ddg::kPi * static_cast<double>(i) / 10.0;
        spine.push_back({2.0 * std::cos(th), 2.0 * std::sin(th), 0.3 * static_cast<double>(i)});
    }
    const ddg::SurfaceMesh sw =
        cad::sweep_along_path({{-0.2, -0.2}, {0.2, -0.2}, {0.2, 0.2}, {-0.2, 0.2}}, spine, true);
    const ddg::SurfaceTopology t_sw = ddg::build_topology(sw);
    expect(t_sw.is_closed && t_sw.is_edge_manifold && t_sw.euler_characteristic == 2,
           "sweep solid MF=1 chi=2");
    expect(signed_volume(sw) > 0.3, "sweep solid positive volume");

    // 4. 厳密 Offset ([-1,1]^3 + 0.5 -> [-1.5,1.5]^3 vol=27) & Shelling (壁厚 0.2 ->
    // vol=8-4.096=3.904)
    const ddg::SurfaceMesh cube = make_box({-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0});
    const ddg::SurfaceMesh off_c = cad::offset_solid_exact(cube, 0.5, true);
    const ddg::SurfaceTopology t_off = ddg::build_topology(off_c);
    expect(
        t_off.is_closed && t_off.is_edge_manifold && std::abs(signed_volume(off_c) - 27.0) < 1e-3,
        "exact offset cube MF=1 vol=27.0");

    const ddg::SurfaceMesh sh_c = cad::shell_solid_exact(cube, 0.2, false);
    const ddg::SurfaceTopology t_sh = ddg::build_topology(sh_c);
    expect(t_sh.is_closed && t_sh.is_edge_manifold &&
               std::abs(signed_volume(sh_c) - (8.0 - 1.6 * 1.6 * 1.6)) < 1e-2,
           "exact shelled hollow cube MF=1 exact wall volume 3.904");

    // 5. 厳密 Chamfer（立方体の全 12 鋭角稜線を面取り）
    const ddg::SurfaceMesh ch_c = cad::chamfer_sharp_edges_exact(cube, 0.25, 45.0);
    const ddg::SurfaceTopology t_ch = ddg::build_topology(ch_c);
    const double v_ch = signed_volume(ch_c);
    expect(t_ch.is_closed && t_ch.is_edge_manifold && t_ch.euler_characteristic == 2,
           "chamfered cube MF=1 chi=2");
    expect(v_ch < 7.8 && v_ch > 6.5, "chamfered cube trimmed corners cleanly");

    // 6. Exact SDF（内部負・外部正・並列決定性 t=1==t=4）＋ 2 立体貫通深度クエリ
    const sdf::ExactSdf sdf_cube(cube);
    const auto q_in = sdf_cube.query({0.0, 0.0, 0.0});
    const auto q_out = sdf_cube.query({2.5, 0.0, 0.0});
    const auto q_cor = sdf_cube.query({2.0, 2.0, 2.0});
    expect(q_in.inside && std::abs(q_in.signed_distance - (-1.0)) < 1e-12, "SDF center == -1.0");
    expect(!q_out.inside && std::abs(q_out.signed_distance - 1.5) < 1e-12, "SDF exterior == +1.5");
    expect(!q_cor.inside && std::abs(q_cor.signed_distance - std::sqrt(3.0)) < 1e-12,
           "SDF corner == +sqrt(3)");

    std::vector<geom::Vec3d> batch_q;
    for (int i = -5; i <= 5; ++i) batch_q.push_back({0.3 * i, 0.2 * i, -0.15 * i});
    const auto b1 = sdf_cube.eval_batch(batch_q, 1);
    const auto b4 = sdf_cube.eval_batch(batch_q, 4);
    expect(b1 == b4, "ExactSdf parallel batch t=1 == t=4 bit-identical");

    const ddg::SurfaceMesh cube_sep = make_box({2.0, -1.0, -1.0}, {4.0, 1.0, 1.0});
    const ddg::SurfaceMesh cube_ovl = make_box({0.5, -0.5, -0.5}, {2.5, 0.5, 0.5});
    const auto pd_sep = sdf::compute_distance_and_penetration(cube, cube_sep);
    const auto pd_ovl = sdf::compute_distance_and_penetration(cube, cube_ovl);
    expect(!pd_sep.penetrating && std::abs(pd_sep.min_signed_distance - 1.0) < 1e-12,
           "separated boxes distance == +1.0");
    expect(pd_ovl.penetrating && std::abs(pd_ovl.penetration_depth - 0.5) < 1e-12,
           "overlapping boxes penetration depth == 0.5");

    // 7. 厳密保証付き近似凸分解（ACD: 凹 L 字ソリッドの厳密凹率 = 1/7 ≈ 14.3% → 2
    // 個の厳密凸パーツで 0%）
    sdf::AcdOptions acd_opts;
    acd_opts.max_concavity_ratio = 0.02;
    acd_opts.max_depth = 4;
    const sdf::AcdResult acd = sdf::approximate_convex_decomposition(l_solid, acd_opts);
    expect(acd.initial_concavity > 0.12, "L-solid initial concavity ~ 1/7 (14.3%)");
    expect(acd.convex_hulls.size() >= 2 && acd.max_part_concavity <= 0.02,
           "ACD splits L-solid into exact convex parts (concavity <= 2%)");
    for (const auto& h : acd.convex_hulls) {
        const ddg::SurfaceTopology th = ddg::build_topology(h);
        expect(th.is_closed && th.is_edge_manifold && th.euler_characteristic == 2,
               "every ACD hull part is watertight convex MF=1 chi=2");
    }

    std::printf(
        "  [CAD] shell_vol=%.3f chamfer_vol=%.3f | [ACD] L-solid concavity %.2f -> %.4f (%zu "
        "parts)\n",
        signed_volume(sh_c), v_ch, acd.initial_concavity, acd.max_part_concavity,
        acd.convex_hulls.size());
}

}  // namespace

int main() {
    test_arap_biharmonic_and_mvc();
    test_tet_fem_elastic_vs_plastic_and_sculpt_nsi();
    test_cad_modeling_and_exact_sdf_acd();
    std::printf("test_phase12: %d checks, %d fails\n", g_checks, g_fails);
    return g_fails == 0 ? 0 : 1;
}
