// Krisite — Step 3 検証テスト:
// 1. 3-Tier ハイブリッド厳密頂点（Tier-1 2-limb LPI == 3-plane intersect3、orient2d_lll ==
// orient2d_hhh）
// 2. 適応型 Auto ルーター（曲面/CAD → Localized、DenseLeaf 高密度共平面 → Octree）
// 3. VRAM 常駐 CUDA GPU vs CPU の 100% ビット完全一致（gpu::available() 時）
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <tuple>
#include <vector>

#include "krisite/csg/boolean.hpp"
#include "krisite/csg/engine_router.hpp"
#include "krisite/csg/localized_boolean.hpp"
#include "krisite/geom/hybrid_point.hpp"
#include "krisite/geom/plane.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/gpu/gpu_backend.hpp"
#include "krisite/mesh/topology.hpp"
#include "krisite/mesh/tri_mesh.hpp"

#include "test_util.hpp"

using namespace krisite;

namespace {

mesh::TriMesh make_box(std::int32_t x0, std::int32_t y0, std::int32_t z0, std::int32_t x1,
                       std::int32_t y1, std::int32_t z1) {
    mesh::TriMesh m;
    m.vertices = {{x0, y0, z0}, {x1, y0, z0}, {x1, y1, z0}, {x0, y1, z0},
                  {x0, y0, z1}, {x1, y0, z1}, {x1, y1, z1}, {x0, y1, z1}};
    m.triangles = {{0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4},
                   {2, 3, 7}, {2, 7, 6}, {0, 4, 7}, {0, 7, 3}, {1, 2, 6}, {1, 6, 5}};
    return m;
}

mesh::TriMesh make_torus(int nu, int nv, double R, double r, double cx, double cy, double cz,
                         bool swap_yz = false) {
    mesh::TriMesh m;
    m.vertices.reserve(static_cast<std::size_t>(nu * nv));
    constexpr double kPi = 3.14159265358979323846;
    for (int i = 0; i < nu; ++i) {
        const double th = 2.0 * kPi * i / nu;
        for (int j = 0; j < nv; ++j) {
            const double ph = 2.0 * kPi * j / nv;
            const double rr = R + r * std::cos(ph);
            double x = rr * std::cos(th);
            double y = rr * std::sin(th);
            double z = r * std::sin(ph);
            if (swap_yz) std::swap(y, z);
            m.vertices.push_back(geom::IPoint{static_cast<std::int32_t>(std::llround(x + cx)),
                                              static_cast<std::int32_t>(std::llround(y + cy)),
                                              static_cast<std::int32_t>(std::llround(z + cz))});
        }
    }
    m.triangles.reserve(static_cast<std::size_t>(2 * nu * nv));
    for (int i = 0; i < nu; ++i) {
        const int i1 = (i + 1) % nu;
        for (int j = 0; j < nv; ++j) {
            const int j1 = (j + 1) % nv;
            const std::uint32_t a = static_cast<std::uint32_t>(i * nv + j);
            const std::uint32_t b = static_cast<std::uint32_t>(i1 * nv + j);
            const std::uint32_t c = static_cast<std::uint32_t>(i1 * nv + j1);
            const std::uint32_t d = static_cast<std::uint32_t>(i * nv + j1);
            m.triangles.push_back({a, b, c});
            m.triangles.push_back({a, c, d});
        }
    }
    return m;
}

std::pair<mesh::TriMesh, mesh::TriMesh> make_dense_coplanar_pileup(int n_slabs) {
    mesh::TriMesh A;
    for (int i = 0; i < n_slabs; ++i) {
        const std::int32_t x0 = i * 100;
        const std::int32_t y0 = (i % 5) * 20;
        const mesh::TriMesh b = make_box(x0, y0, 0, x0 + 60, y0 + 2000, 500);
        const std::uint32_t vbase = static_cast<std::uint32_t>(A.vertices.size());
        A.vertices.insert(A.vertices.end(), b.vertices.begin(), b.vertices.end());
        for (const auto& t : b.triangles) {
            A.triangles.push_back({t[0] + vbase, t[1] + vbase, t[2] + vbase});
        }
    }
    mesh::TriMesh B;
    for (int i = 0; i < n_slabs; ++i) {
        const std::int32_t y0 = i * 100;
        const mesh::TriMesh b = make_box(-100, y0, 0, n_slabs * 100 + 200, y0 + 60, 500);
        const std::uint32_t vbase = static_cast<std::uint32_t>(B.vertices.size());
        B.vertices.insert(B.vertices.end(), b.vertices.begin(), b.vertices.end());
        for (const auto& t : b.triangles) {
            B.triangles.push_back({t[0] + vbase, t[1] + vbase, t[2] + vbase});
        }
    }
    return {std::move(A), std::move(B)};
}

double soup_volume_d(const csg::SoupMesh& sm) {
    double v6 = 0.0;
    for (const auto& t : sm.triangles) {
        const auto& a = sm.vertices[t[0]];
        const auto& b = sm.vertices[t[1]];
        const auto& c = sm.vertices[t[2]];
        auto to3 = [](const geom::HPointD& p) -> std::array<double, 3> {
            const double w = geom::detail::to_double_approx(p.w);
            return {geom::detail::to_double_approx(p.x) / w,
                    geom::detail::to_double_approx(p.y) / w,
                    geom::detail::to_double_approx(p.z) / w};
        };
        const auto pa = to3(a), pb = to3(b), pc = to3(c);
        v6 += pa[0] * (pb[1] * pc[2] - pb[2] * pc[1]) - pa[1] * (pb[0] * pc[2] - pb[2] * pc[0]) +
              pa[2] * (pb[0] * pc[1] - pb[1] * pc[0]);
    }
    return v6 / 6.0;
}

std::uint64_t canonical_mesh_hash(const csg::SoupMesh& sm) {
    std::vector<std::array<std::uint64_t, 3>> tris;
    tris.reserve(sm.triangles.size());
    auto hash_hpt = [](const geom::HPointD& p) -> std::uint64_t {
        std::uint64_t h = 14695981039346656037ull;
        auto mix = [&](std::uint64_t v) {
            h ^= v;
            h *= 1099511628211ull;
        };
        const bool neg = arith::is_negative(p.w);
        const auto x = neg ? arith::neg(p.x) : p.x;
        const auto y = neg ? arith::neg(p.y) : p.y;
        const auto z = neg ? arith::neg(p.z) : p.z;
        const auto w = neg ? arith::neg(p.w) : p.w;
        for (std::size_t i = 0; i < geom::limbs::kHomoXyz; ++i) {
            mix(x.limb[i]);
            mix(y.limb[i]);
            mix(z.limb[i]);
        }
        for (std::size_t i = 0; i < geom::limbs::kHomoW; ++i) mix(w.limb[i]);
        return h;
    };
    for (const auto& t : sm.triangles) {
        std::array<std::uint64_t, 3> k = {hash_hpt(sm.vertices[t[0]]), hash_hpt(sm.vertices[t[1]]),
                                          hash_hpt(sm.vertices[t[2]])};
        if (k[1] < k[0] && k[1] <= k[2])
            k = {k[1], k[2], k[0]};
        else if (k[2] < k[0] && k[2] < k[1])
            k = {k[2], k[0], k[1]};
        tris.push_back(k);
    }
    std::sort(tris.begin(), tris.end());
    std::uint64_t out = 14695981039346656037ull;
    for (const auto& k : tris) {
        for (int i = 0; i < 3; ++i) {
            out ^= k[i];
            out *= 1099511628211ull;
        }
    }
    return out;
}

csg::Indicator make_binary_ind(csg::BoolOp op) {
    csg::Indicator ia, ib;
    ia.nodes.push_back(csg::Indicator::Node{csg::Indicator::Kind::Source, 0u, 0u, 0u});
    ib.nodes.push_back(csg::Indicator::Node{csg::Indicator::Kind::Source, 0u, 0u, 0u});
    const csg::Compose how = (op == csg::BoolOp::Union)          ? csg::Compose::Union
                             : (op == csg::BoolOp::Intersection) ? csg::Compose::Intersection
                                                                 : csg::Compose::Difference;
    return csg::compose(ia, ib, 1u, how);
}

void test_tier1_lpi_exactness() {
    std::uint64_t rng = 0x9E3779B97F4A7C15ull;
    auto next_i32 = [&](std::int32_t lim) -> std::int32_t {
        rng ^= rng >> 12;
        rng ^= rng << 25;
        rng ^= rng >> 27;
        const std::uint64_t r = rng * 2685821657736338717ull;
        return static_cast<std::int32_t>(static_cast<std::int64_t>(r % (2 * lim + 1)) - lim);
    };
    const std::int32_t lim = (kCoordBits <= 21) ? 500000 : 10000000;

    std::vector<geom::LpiPoint> lpis;
    std::vector<geom::HPointD> hpts;
    int checked = 0;
    for (int iter = 0; iter < 500; ++iter) {
        const geom::IPoint a{next_i32(lim), next_i32(lim), next_i32(lim)};
        const geom::IPoint b{next_i32(lim), next_i32(lim), next_i32(lim)};
        const geom::IPoint c{next_i32(lim), next_i32(lim), next_i32(lim)};
        const geom::PlaneD pl = geom::plane_from_triangle(a, b, c);
        if (geom::is_degenerate(pl)) continue;

        const geom::IPoint u{next_i32(lim), next_i32(lim), next_i32(lim)};
        const geom::IPoint v{next_i32(lim), next_i32(lim), next_i32(lim)};
        const int su = geom::side(pl, u);
        const int sv = geom::side(pl, v);
        if (su == 0 || sv == 0 || su == sv) continue;

        const geom::LpiPoint lp = geom::lpi_from_edge_plane(u, v, pl);
        const geom::HPointD h_from_lpi = geom::to_hpoint(lp);

        const geom::IPoint w{next_i32(lim), next_i32(lim), next_i32(lim)};
        const geom::PlaneD pl_uv1 = geom::plane_from_triangle(u, v, w);
        if (geom::is_degenerate(pl_uv1)) continue;
        const geom::PlaneD ep_uv = geom::plane_from_edge(u, v, pl_uv1);
        const geom::HPointD h_ref = geom::intersect3(pl, pl_uv1, ep_uv);
        if (arith::is_zero(h_ref.w)) continue;

        KRI_CHECK(geom::side(pl, h_from_lpi) == 0);
        KRI_CHECK(geom::cmp_h(h_from_lpi, h_ref, geom::Axis::X) == 0);
        KRI_CHECK(geom::cmp_h(h_from_lpi, h_ref, geom::Axis::Y) == 0);
        KRI_CHECK(geom::cmp_h(h_from_lpi, h_ref, geom::Axis::Z) == 0);

        lpis.push_back(lp);
        hpts.push_back(h_ref);
        ++checked;
    }
    KRI_CHECK(checked >= 150);

    for (int i = 0; i + 2 < static_cast<int>(lpis.size()) && i < 150; ++i) {
        for (geom::Axis ax : {geom::Axis::X, geom::Axis::Y, geom::Axis::Z}) {
            const int s_lpi = geom::orient2d_lll(lpis[i], lpis[i + 1], lpis[i + 2], ax);
            const int s_ref =
                csg::detail::orient2d_hhh_exact(hpts[i], hpts[i + 1], hpts[i + 2], ax);
            KRI_CHECK(s_lpi == s_ref);
            const int c_lpi = geom::cmp_lpi(lpis[i], lpis[i + 1], ax);
            const int c_ref = geom::cmp_h(hpts[i], hpts[i + 1], ax);
            KRI_CHECK(c_lpi == c_ref);
        }
    }
}

void test_auto_router() {
    const auto ta = make_torus(64, 32, 40000, 15000, 0, 0, 0, false);
    const auto tb = make_torus(64, 32, 40000, 15000, 20000, 0, 0, true);
    csg::AutoBoolOptions aopt;
    aopt.engine = csg::BoolEngine::Auto;
    aopt.threads = 2;
    csg::AutoBoolStats ast{};
    const auto out_t = csg::boolean_mesh_auto(ta, tb, csg::BoolOp::Union, true, true, aopt, &ast);
    KRI_CHECK(ast.chosen_engine == csg::BoolEngine::Localized);
    KRI_CHECK(mesh::check_topology(out_t.triangles).ok());

    const auto [da, db] = make_dense_coplanar_pileup(24);
    csg::AutoBoolOptions dopt;
    dopt.engine = csg::BoolEngine::Auto;
    dopt.threads = 2;
    dopt.min_dense_tris_threshold = 200;
    dopt.max_colliders_per_tri_localized = 24;
    dopt.max_dense_ratio_localized = 0.50;
    csg::AutoBoolStats dst{};
    const auto out_d_auto =
        csg::boolean_mesh_auto(da, db, csg::BoolOp::Union, true, true, dopt, &dst);
    KRI_CHECK(dst.chosen_engine == csg::BoolEngine::Octree);
    KRI_CHECK(mesh::check_topology(out_d_auto.triangles).ok());

    dopt.engine = csg::BoolEngine::Localized;
    csg::AutoBoolStats dst_loc{};
    const auto out_d_loc =
        csg::boolean_mesh_auto(da, db, csg::BoolOp::Union, true, true, dopt, &dst_loc);
    KRI_CHECK(dst_loc.chosen_engine == csg::BoolEngine::Localized);
    KRI_CHECK(mesh::check_topology(out_d_loc.triangles).ok());
    const double va = soup_volume_d(out_d_auto);
    const double vl = soup_volume_d(out_d_loc);
    const double vrel = std::abs(va - vl) / std::max(1.0, std::abs(va));
    KRI_CHECK(vrel < 1e-12);
}

void test_gpu_bit_exactness() {
    if (!gpu::available()) {
        std::printf("  [step3_hybrid] CUDA GPU unavailable -> skipping GPU bit-exact checks\n");
        return;
    }
    std::printf("  [step3_hybrid] CUDA GPU available (%s) -> running CPU==GPU bit-exact oracle\n",
                gpu::device_name());
    gpu::warmup();

    auto check_case = [&](const char* name, const std::vector<mesh::TriMesh>& srcs,
                          const std::vector<std::uint8_t>& nsi, const csg::Indicator& ind) {
        csg::LocalizedOptions oc{};
        oc.threads = 2;
        oc.use_gpu = false;
        csg::LocalizedStats sc{};
        const auto m_cpu = csg::localized_boolean_nary(srcs, nsi, ind, oc, &sc);

        csg::LocalizedOptions og = oc;
        og.use_gpu = true;
        og.gpu_min_tris = 1;
        csg::LocalizedStats sg{};
        const auto m_gpu = csg::localized_boolean_nary(srcs, nsi, ind, og, &sg);

        KRI_CHECK_MSG(sg.used_gpu, name);
        KRI_CHECK_MSG(mesh::check_topology(m_cpu.triangles).ok(), name);
        KRI_CHECK_MSG(mesh::check_topology(m_gpu.triangles).ok(), name);
        KRI_CHECK_MSG(m_cpu.triangles.size() == m_gpu.triangles.size(), name);
        KRI_CHECK_MSG(canonical_mesh_hash(m_cpu) == canonical_mesh_hash(m_gpu), name);
        std::printf("    %-18s tris=%zu cpu=%.2fms gpu=%.2fms hash_eq=1 MF=1\n", name,
                    m_gpu.triangles.size(), sc.ms_total, sg.ms_total);
    };

    const auto b1 = make_box(0, 0, 0, 1000, 1000, 1000);
    const auto b2 = make_box(500, 500, 500, 1500, 1500, 1500);
    const auto b_cop = make_box(0, 0, 0, 1000, 1500, 1000);
    check_case("Box2_U", {b1, b2}, {1, 1}, make_binary_ind(csg::BoolOp::Union));
    check_case("Box2_I", {b1, b2}, {1, 1}, make_binary_ind(csg::BoolOp::Intersection));
    check_case("Box2_D", {b1, b2}, {1, 1}, make_binary_ind(csg::BoolOp::Difference));
    check_case("Box2_Coplanar", {b1, b_cop}, {1, 1}, make_binary_ind(csg::BoolOp::Union));

    mesh::TriMesh si_mesh = b1;
    const std::uint32_t vb = static_cast<std::uint32_t>(si_mesh.vertices.size());
    si_mesh.vertices.insert(si_mesh.vertices.end(), b2.vertices.begin(), b2.vertices.end());
    for (const auto& t : b2.triangles) {
        si_mesh.triangles.push_back({t[0] + vb, t[1] + vb, t[2] + vb});
    }
    const auto b3 = make_box(200, 200, 200, 1200, 1200, 1200);
    check_case("SelfInt_D", {si_mesh, b3}, {0, 1}, make_binary_ind(csg::BoolOp::Difference));

    const auto ta = make_torus(64, 32, 40000, 15000, 0, 0, 0, false);
    const auto tb = make_torus(64, 32, 40000, 15000, 20000, 0, 0, true);
    check_case("Torus8K_U", {ta, tb}, {1, 1}, make_binary_ind(csg::BoolOp::Union));
    check_case("Torus8K_I", {ta, tb}, {1, 1}, make_binary_ind(csg::BoolOp::Intersection));
    check_case("Torus8K_D", {ta, tb}, {1, 1}, make_binary_ind(csg::BoolOp::Difference));

    const auto tc = make_torus(32, 24, 30000, 12000, 10000, 10000, 0, false);
    csg::Indicator ic;
    ic.nodes.push_back(csg::Indicator::Node{csg::Indicator::Kind::Source, 0u, 0u, 0u});
    const csg::Indicator ind_chain =
        csg::compose(make_binary_ind(csg::BoolOp::Union), ic, 2u, csg::Compose::Difference);
    check_case("Chain3", {ta, tb, tc}, {1, 1, 1}, ind_chain);
}

}  // namespace

int main() {
    test_tier1_lpi_exactness();
    test_auto_router();
    test_gpu_bit_exactness();
    return kritest::finish("csg/step3_hybrid");
}
