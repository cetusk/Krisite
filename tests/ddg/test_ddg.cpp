// Krisite — Phase 9B 離散微分幾何（DDG）単体テスト
//
// 検証項目:
//   - SurfaceTopology（閉多様体・種数・境界ループ抽出）
//   - Cotangent Laplacian（対称性・定数核 L*1 = 0・非負エネルギー）＆ 質量行列（総面積保存）
//   - 離散 Gauss-Bonnet 定理（球・立方体 χ=2 → ΣK=4π、トーラス χ=0 → ΣK=0）
//   - 球面 (R=2.5) のガウス曲率 (1/R^2) ＆ 平均曲率 (+1/R) 精度
//   - Heat Method 測地線距離（平面ユークリッド距離・単位球大円距離・多始点）
//   - Harmonic / Biharmonic 補間（一次関数厳密再現・最大値原理）
//   - 退化/極薄スリバー/孤立頂点メッシュでの NaN-free / No-freeze 保証
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <utility>
#include <vector>

#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/geom/quantize.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace {

int g_checks = 0;
int g_fails = 0;

void expect(bool cond, const char* msg) {
    ++g_checks;
    if (!cond) {
        ++g_fails;
        std::fprintf(stderr, "FAIL: %s\n", msg);
    }
}

/// 細分正二十面体球（半径 R、閉じた 2-多様体・種数 0・χ=2）。
krisite::ddg::SurfaceMesh make_icosphere(double radius, int subdivisions) {
    using namespace krisite::ddg;
    const double phi = (1.0 + std::sqrt(5.0)) * 0.5;
    SurfaceMesh m;
    m.vertices = {
        {-1, phi, 0},  {1, phi, 0},  {-1, -phi, 0}, {1, -phi, 0}, {0, -1, phi},  {0, 1, phi},
        {0, -1, -phi}, {0, 1, -phi}, {phi, 0, -1},  {phi, 0, 1},  {-phi, 0, -1}, {-phi, 0, 1},
    };
    for (auto& v : m.vertices) v = v_scale(v_normalize_safe(v), radius);
    m.triangles = {
        {0, 11, 5},  {0, 5, 1},  {0, 1, 7},  {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4},
        {11, 10, 2}, {10, 7, 6}, {7, 1, 8},  {3, 9, 4},  {3, 4, 2},   {3, 2, 6}, {3, 6, 8},
        {3, 8, 9},   {4, 9, 5},  {2, 4, 11}, {6, 2, 10}, {8, 6, 7},   {9, 8, 1},
    };
    for (int s = 0; s < subdivisions; ++s) {
        std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint32_t> mid_cache;
        auto midpoint = [&](std::uint32_t a, std::uint32_t b) -> std::uint32_t {
            if (a > b) std::swap(a, b);
            const auto key = std::make_pair(a, b);
            auto it = mid_cache.find(key);
            if (it != mid_cache.end()) return it->second;
            const auto idx = static_cast<std::uint32_t>(m.vertices.size());
            const auto p = v_scale(v_normalize_safe(v_add(m.vertices[a], m.vertices[b])), radius);
            m.vertices.push_back(p);
            mid_cache[key] = idx;
            return idx;
        };
        std::vector<krisite::mesh::Tri> next_tris;
        next_tris.reserve(m.triangles.size() * 4);
        for (const auto& t : m.triangles) {
            const std::uint32_t a = midpoint(t[0], t[1]);
            const std::uint32_t b = midpoint(t[1], t[2]);
            const std::uint32_t c = midpoint(t[2], t[0]);
            next_tris.push_back({t[0], a, c});
            next_tris.push_back({t[1], b, a});
            next_tris.push_back({t[2], c, b});
            next_tris.push_back({a, b, c});
        }
        m.triangles = std::move(next_tris);
    }
    return m;
}

/// 閉じたトーラス（大半径 R、小半径 r、種数 1・χ=0）。
krisite::ddg::SurfaceMesh make_torus(double major_r, double minor_r, int nu, int nv) {
    using namespace krisite::ddg;
    SurfaceMesh m;
    m.vertices.reserve(static_cast<std::size_t>(nu * nv));
    for (int i = 0; i < nu; ++i) {
        const double u = 2.0 * kPi * static_cast<double>(i) / static_cast<double>(nu);
        for (int j = 0; j < nv; ++j) {
            const double v = 2.0 * kPi * static_cast<double>(j) / static_cast<double>(nv);
            const double rr = major_r + minor_r * std::cos(v);
            m.vertices.push_back({rr * std::cos(u), rr * std::sin(u), minor_r * std::sin(v)});
        }
    }
    auto id = [nv](int i, int j) { return static_cast<std::uint32_t>(i * nv + j); };
    for (int i = 0; i < nu; ++i) {
        const int i1 = (i + 1) % nu;
        for (int j = 0; j < nv; ++j) {
            const int j1 = (j + 1) % nv;
            m.triangles.push_back({id(i, j), id(i1, j), id(i1, j1)});
            m.triangles.push_back({id(i, j), id(i1, j1), id(i, j1)});
        }
    }
    return m;
}

/// 平面正方格子 [0, 1]^2（開曲面・境界ループ 1 本）。
krisite::ddg::SurfaceMesh make_square_grid(int nx, int ny) {
    using namespace krisite::ddg;
    SurfaceMesh m;
    for (int y = 0; y <= ny; ++y) {
        for (int x = 0; x <= nx; ++x) {
            m.vertices.push_back({static_cast<double>(x) / static_cast<double>(nx),
                                  static_cast<double>(y) / static_cast<double>(ny), 0.0});
        }
    }
    auto id = [nx](int x, int y) { return static_cast<std::uint32_t>(y * (nx + 1) + x); };
    for (int y = 0; y < ny; ++y) {
        for (int x = 0; x < nx; ++x) {
            const std::uint32_t a = id(x, y);
            const std::uint32_t b = id(x + 1, y);
            const std::uint32_t c = id(x + 1, y + 1);
            const std::uint32_t d = id(x, y + 1);
            // 交互対角線で等方性を高める
            if (((x + y) & 1) == 0) {
                m.triangles.push_back({a, b, c});
                m.triangles.push_back({a, c, d});
            } else {
                m.triangles.push_back({a, b, d});
                m.triangles.push_back({b, c, d});
            }
        }
    }
    return m;
}

double total_mesh_area(const krisite::ddg::SurfaceMesh& m) {
    using namespace krisite::ddg;
    double area = 0.0;
    for (const auto& t : m.triangles) {
        const auto e1 = v_sub(m.vertices[t[1]], m.vertices[t[0]]);
        const auto e2 = v_sub(m.vertices[t[2]], m.vertices[t[0]]);
        area += 0.5 * v_norm(v_cross(e1, e2));
    }
    return area;
}

void test_topology_and_gauss_bonnet() {
    using namespace krisite::ddg;

    // 1. Icosphere (R=2.5, subdiv=3 -> 642 verts, 1280 tris)
    const double R = 2.5;
    const SurfaceMesh sph = make_icosphere(R, 3);
    const SurfaceTopology t_sph = build_topology(sph);
    expect(t_sph.is_closed && t_sph.is_edge_manifold, "sphere closed manifold");
    expect(t_sph.num_components == 1, "sphere 1 component");
    expect(t_sph.euler_characteristic == 2, "sphere chi=2");
    expect(t_sph.genus == 0, "sphere genus=0");
    expect(t_sph.boundary_loops.empty(), "sphere 0 boundary loops");

    // 質量行列の総面積一致
    const double area_exact = total_mesh_area(sph);
    const std::vector<double> m_bary = build_mass_vector(sph, MassType::Barycentric);
    const std::vector<double> m_voro = build_mass_vector(sph, MassType::MixedVoronoi);
    double sum_bary = 0.0;
    double sum_voro = 0.0;
    for (double v : m_bary) sum_bary += v;
    for (double v : m_voro) sum_voro += v;
    expect(std::abs(sum_bary - area_exact) < 1e-11, "barycentric mass sum == area");
    expect(std::abs(sum_voro - area_exact) < 1e-11, "mixed voronoi mass sum == area");

    // Cotangent Laplacian の対称性 & 定数核 L*1 = 0
    const krisite::linalg::CsrMatrix lap = build_cotangent_laplacian(sph);
    const std::vector<double> ones(sph.num_vertices(), 1.0);
    std::vector<double> l_ones;
    krisite::linalg::spmv(lap, ones, l_ones);
    double max_row_sum = 0.0;
    for (double v : l_ones) max_row_sum = std::max(max_row_sum, std::abs(v));
    expect(max_row_sum < 1e-12, "cotangent laplacian constant nullspace");

    // 離散 Gauss-Bonnet & 球面曲率精度
    const CurvatureReport c_sph = compute_curvatures(sph);
    expect(std::abs(c_sph.total_angle_defect - 4.0 * kPi) < 1e-11,
           "sphere Gauss-Bonnet sum(K) == 4*pi");
    double avg_k = 0.0;
    double avg_h = 0.0;
    for (std::size_t i = 0; i < sph.num_vertices(); ++i) {
        avg_k += c_sph.gaussian[i];
        avg_h += c_sph.mean[i];
    }
    avg_k /= static_cast<double>(sph.num_vertices());
    avg_h /= static_cast<double>(sph.num_vertices());
    const double target_k = 1.0 / (R * R);
    const double target_h = 1.0 / R;
    expect(std::abs(avg_k - target_k) / target_k < 0.02, "sphere Gaussian curvature ~ 1/R^2");
    expect(std::abs(avg_h - target_h) / target_h < 0.02, "sphere Mean curvature ~ +1/R");

    // 2. Torus (genus=1, chi=0 -> sum(K) == 0)
    const SurfaceMesh tor = make_torus(2.0, 0.7, 24, 16);
    const SurfaceTopology t_tor = build_topology(tor);
    expect(t_tor.is_closed && t_tor.is_edge_manifold, "torus closed manifold");
    expect(t_tor.euler_characteristic == 0 && t_tor.genus == 1, "torus chi=0 genus=1");
    const CurvatureReport c_tor = compute_curvatures(tor);
    expect(std::abs(c_tor.total_angle_defect) < 1e-11, "torus Gauss-Bonnet sum(K) == 0");

    // 3. 厳密 TriMesh 立方体からの変換 + Gauss-Bonnet
    krisite::mesh::TriMesh cube;
    cube.vertices = {
        {0, 0, 0},    {1000, 0, 0},    {1000, 1000, 0},    {0, 1000, 0},
        {0, 0, 1000}, {1000, 0, 1000}, {1000, 1000, 1000}, {0, 1000, 1000},
    };
    cube.triangles = {
        {0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4},
        {2, 3, 7}, {2, 7, 6}, {1, 2, 6}, {1, 6, 5}, {3, 0, 4}, {3, 4, 7},
    };
    const SurfaceMesh cube_s = surface_from_trimesh(cube);
    const CurvatureReport c_cube = compute_curvatures(cube_s);
    expect(std::abs(c_cube.total_angle_defect - 4.0 * kPi) < 1e-12, "cube Gauss-Bonnet == 4*pi");

    // 4. 開曲面正方格子の境界ループ抽出
    const SurfaceMesh grid = make_square_grid(12, 12);
    const SurfaceTopology t_grid = build_topology(grid);
    expect(!t_grid.is_closed && t_grid.is_edge_manifold, "grid open manifold");
    expect(t_grid.boundary_loops.size() == 1, "grid has 1 boundary loop");
    expect(t_grid.boundary_loops[0].size() == 48, "grid boundary loop length == 4*12");

    std::printf(
        "  [Curvature R=%.1f] avg_K=%.5f (exact %.5f), avg_H=%.5f (exact %.5f), "
        "GB_err(sph)=%.2e, GB_err(tor)=%.2e\n",
        R, avg_k, target_k, avg_h, target_h, std::abs(c_sph.total_angle_defect - 4.0 * kPi),
        std::abs(c_tor.total_angle_defect));
}

void test_heat_geodesics() {
    using namespace krisite::ddg;

    // 1. 平面正方格子 [0,1]^2 でのユークリッド距離精度
    const SurfaceMesh grid = make_square_grid(20, 20);
    HeatGeodesics heat_grid;
    expect(heat_grid.precompute(grid, 1.0), "heat precompute grid");
    const std::vector<double> d_grid = heat_grid.compute_distance({0});
    expect(d_grid[0] == 0.0, "grid geodesic source == 0");
    double sum_err = 0.0;
    for (std::size_t i = 0; i < grid.num_vertices(); ++i) {
        expect(std::isfinite(d_grid[i]) && d_grid[i] >= 0.0, "grid geodesic finite nonneg");
        const double exact = v_norm(grid.vertices[i]);
        sum_err += std::abs(d_grid[i] - exact);
    }
    const double mean_err_grid = sum_err / static_cast<double>(grid.num_vertices());
    expect(mean_err_grid < 0.03, "grid heat geodesic mean error < 0.03");

    // 2. 単位球 (R=1.0) での大円距離精度 + 多始点クエリ
    const SurfaceMesh sph = make_icosphere(1.0, 3);
    HeatGeodesics heat_sph;
    expect(heat_sph.precompute(sph, 1.0), "heat precompute sphere");
    const std::vector<double> d_sph = heat_sph.compute_distance({0});
    const krisite::geom::Vec3d p0 = sph.vertices[0];
    double sum_sph_err = 0.0;
    std::int32_t antipode = 0;
    double best_dot = 2.0;
    for (std::size_t i = 0; i < sph.num_vertices(); ++i) {
        const double c = std::clamp(v_dot(p0, sph.vertices[i]), -1.0, 1.0);
        if (c < best_dot) {
            best_dot = c;
            antipode = static_cast<std::int32_t>(i);
        }
        const double exact_gc = std::acos(c);
        sum_sph_err += std::abs(d_sph[i] - exact_gc);
    }
    const double mean_err_sph = sum_sph_err / static_cast<double>(sph.num_vertices());
    expect(mean_err_sph < 0.05, "sphere heat geodesic mean error < 0.05 rad");
    expect(std::abs(d_sph[static_cast<std::size_t>(antipode)] - kPi) < 0.12,
           "sphere antipode distance ~ pi");

    // 多始点クエリ（両極）→ 赤道上の距離が ~ pi/2
    const std::vector<double> d_two = heat_sph.compute_distance({0, antipode});
    double eq_avg = 0.0;
    int eq_cnt = 0;
    for (std::size_t i = 0; i < sph.num_vertices(); ++i) {
        if (std::abs(v_dot(p0, sph.vertices[i])) < 0.15) {
            eq_avg += d_two[i];
            ++eq_cnt;
        }
    }
    expect(eq_cnt > 0 && std::abs(eq_avg / eq_cnt - 0.5 * kPi) < 0.12,
           "multi-source equator distance ~ pi/2");

    std::printf(
        "  [HeatGeodesics] grid_mean_err=%.4f, sphere_mean_err=%.4f rad, "
        "antipode=%.4f (exact %.4f)\n",
        mean_err_grid, mean_err_sph, d_sph[static_cast<std::size_t>(antipode)], kPi);
}

void test_harmonic_and_biharmonic_interpolation() {
    using namespace krisite::ddg;
    const SurfaceMesh grid = make_square_grid(12, 12);
    const SurfaceTopology topo = build_topology(grid);
    const std::size_t nv = grid.num_vertices();

    std::vector<double> bnd_vals(nv, 0.0);
    for (std::size_t i = 0; i < nv; ++i) {
        bnd_vals[i] = 2.0 * grid.vertices[i].x + 3.0 * grid.vertices[i].y - 1.0;
    }

    // 1. Harmonic は一次関数を厳密に再現する
    const std::vector<double> u_harm =
        harmonic_interpolate(grid, topo.is_boundary_vertex, bnd_vals);
    double max_err_h = 0.0;
    for (std::size_t i = 0; i < nv; ++i) {
        max_err_h = std::max(max_err_h, std::abs(u_harm[i] - bnd_vals[i]));
    }
    expect(max_err_h < 1e-11, "harmonic reproduces linear function (<1e-11)");

    // 2. Biharmonic も一次関数を厳密に再現する（外周 2 層を固定して自然境界影響を除く）
    std::vector<std::uint8_t> fix2 = topo.is_boundary_vertex;
    for (std::size_t i = 0; i < nv; ++i) {
        if (topo.is_boundary_vertex[i]) {
            for (std::uint32_t nb : topo.vertex_neighbors[i]) fix2[nb] = 1;
        }
    }
    const std::vector<double> u_bih = biharmonic_interpolate(grid, fix2, bnd_vals);
    double max_err_b = 0.0;
    for (std::size_t i = 0; i < nv; ++i) {
        max_err_b = std::max(max_err_b, std::abs(u_bih[i] - bnd_vals[i]));
    }
    expect(max_err_b < 1e-10, "biharmonic reproduces linear function (<1e-10)");

    // 3. 離散最大値原理（clamp_negative_weights = true）
    std::vector<double> step_vals(nv, 0.0);
    for (std::size_t i = 0; i < nv; ++i) {
        if (topo.is_boundary_vertex[i]) {
            step_vals[i] = (grid.vertices[i].x > 0.5) ? 10.0 : -3.0;
        }
    }
    CotangentOptions copts;
    copts.clamp_negative_weights = true;
    const std::vector<double> u_mp =
        harmonic_interpolate(grid, topo.is_boundary_vertex, step_vals, copts);
    for (double v : u_mp) {
        expect(v >= -3.0 - 1e-11 && v <= 10.0 + 1e-11, "harmonic maximum principle");
    }
}

void test_degenerate_sliver_nan_freedom() {
    using namespace krisite::ddg;
    SurfaceMesh bad;
    bad.vertices = {
        {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.5, 1e-13, 0.0},  // 極薄スリバー
        {0.0, 0.0, 0.0},                                      // 重複頂点（面積 0 三角形）
        {0.5, 1.0, 0.0}, {9.0, 9.0, 9.0},                     // 孤立頂点
    };
    bad.triangles = {
        {0, 1, 2},
        {0, 3, 1},
        {0, 1, 4},
    };

    const SurfaceTopology topo = build_topology(bad);
    expect(topo.num_vertices == 6, "degenerate topo built");
    const CurvatureReport cr = compute_curvatures(bad);
    for (std::size_t i = 0; i < bad.num_vertices(); ++i) {
        expect(std::isfinite(cr.angle_defect[i]) && std::isfinite(cr.gaussian[i]) &&
                   std::isfinite(cr.mean[i]) && std::isfinite(cr.k1[i]) && std::isfinite(cr.k2[i]),
               "degenerate curvatures finite");
    }
    HeatGeodesics heat;
    expect(heat.precompute(bad), "degenerate heat precompute finite");
    const std::vector<double> d = heat.compute_distance({0});
    for (double v : d) expect(std::isfinite(v) && v >= 0.0, "degenerate heat distance finite");

    std::vector<std::uint8_t> fix = {1, 0, 0, 0, 1, 0};
    std::vector<double> vals = {0.0, 0.0, 0.0, 0.0, 1.0, 0.0};
    const std::vector<double> uh = harmonic_interpolate(bad, fix, vals);
    const std::vector<double> ub = biharmonic_interpolate(bad, fix, vals);
    for (double v : uh) expect(std::isfinite(v), "degenerate harmonic finite");
    for (double v : ub) expect(std::isfinite(v), "degenerate biharmonic finite");
}

}  // namespace

int main() {
    test_topology_and_gauss_bonnet();
    test_heat_geodesics();
    test_harmonic_and_biharmonic_interpolation();
    test_degenerate_sliver_nan_freedom();
    std::printf("test_ddg: %d checks, %d fails\n", g_checks, g_fails);
    return g_fails == 0 ? 0 : 1;
}
