// Krisite — Full-Suite Phase 0-16 Benchmark (v0.6.0)
// Self-contained reproducible benchmark covering Exact Boolean, 3D Convex Hull,
// 3D Delaunay, DDG Heat Geodesics, GWN Surface Reconstruction, Certified QEM,
// 3D Alpha Persistence (TDA), Pre-factored ARAP, Exact SDF BVH, KRS Codec & I/O.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "krisite/krisite.hpp"

using namespace krisite;

namespace {

constexpr double kPi = 3.14159265358979323846;

template <class Fn>
double median_ms(int runs, Fn&& fn) {
    std::vector<double> t(static_cast<std::size_t>(runs));
    for (int i = 0; i < runs; ++i) {
        const auto t0 = std::chrono::steady_clock::now();
        fn();
        const auto t1 = std::chrono::steady_clock::now();
        t[static_cast<std::size_t>(i)] = std::chrono::duration<double, std::milli>(t1 - t0).count();
    }
    std::sort(t.begin(), t.end());
    return t[t.size() / 2u];
}

ddg::SurfaceMesh make_box(double sx, double sy, double sz) {
    const double hx = 0.5 * sx, hy = 0.5 * sy, hz = 0.5 * sz;
    ddg::SurfaceMesh m;
    m.vertices = {{-hx, -hy, -hz}, {hx, -hy, -hz}, {hx, hy, -hz}, {-hx, hy, -hz},
                  {-hx, -hy, hz},  {hx, -hy, hz},  {hx, hy, hz},  {-hx, hy, hz}};
    m.triangles = {{0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4},
                   {3, 7, 6}, {3, 6, 2}, {0, 4, 7}, {0, 7, 3}, {1, 2, 6}, {1, 6, 5}};
    return m;
}

ddg::SurfaceMesh make_icosphere(double r, int sub, double ox = 0.0) {
    const double phi = 0.5 * (1.0 + std::sqrt(5.0));
    ddg::SurfaceMesh m;
    m.vertices = {{-1, phi, 0}, {1, phi, 0}, {-1, -phi, 0}, {1, -phi, 0},
                  {0, -1, phi}, {0, 1, phi}, {0, -1, -phi}, {0, 1, -phi},
                  {phi, 0, -1}, {phi, 0, 1}, {-phi, 0, -1}, {-phi, 0, 1}};
    for (auto& v : m.vertices) {
        const double l = std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
        v = {v.x / l, v.y / l, v.z / l};
    }
    m.triangles = {{0, 11, 5}, {0, 5, 1},  {0, 1, 7},   {0, 7, 10}, {0, 10, 11},
                   {1, 5, 9},  {5, 11, 4}, {11, 10, 2}, {10, 7, 6}, {7, 1, 8},
                   {3, 9, 4},  {3, 4, 2},  {3, 2, 6},   {3, 6, 8},  {3, 8, 9},
                   {4, 9, 5},  {2, 4, 11}, {6, 2, 10},  {8, 6, 7},  {9, 8, 1}};
    for (int s = 0; s < sub; ++s) {
        std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint32_t> mid;
        auto get_mid = [&](std::uint32_t a, std::uint32_t b) -> std::uint32_t {
            const auto key = std::make_pair(std::min(a, b), std::max(a, b));
            auto it = mid.find(key);
            if (it != mid.end()) return it->second;
            const auto& va = m.vertices[a];
            const auto& vb = m.vertices[b];
            geom::Vec3d p{va.x + vb.x, va.y + vb.y, va.z + vb.z};
            const double l = std::sqrt(p.x * p.x + p.y * p.y + p.z * p.z);
            p = {p.x / l, p.y / l, p.z / l};
            const auto id = static_cast<std::uint32_t>(m.vertices.size());
            m.vertices.push_back(p);
            mid.emplace(key, id);
            return id;
        };
        std::vector<mesh::Tri> nt;
        nt.reserve(m.triangles.size() * 4u);
        for (const auto& t : m.triangles) {
            const auto ab = get_mid(t[0], t[1]);
            const auto bc = get_mid(t[1], t[2]);
            const auto ca = get_mid(t[2], t[0]);
            nt.push_back({t[0], ab, ca});
            nt.push_back({t[1], bc, ab});
            nt.push_back({t[2], ca, bc});
            nt.push_back({ab, bc, ca});
        }
        m.triangles = std::move(nt);
    }
    for (auto& v : m.vertices) v = {v.x * r + ox, v.y * r, v.z * r};
    return m;
}

ddg::SurfaceMesh make_torus(double R, double r, int nu, int nv) {
    ddg::SurfaceMesh m;
    m.vertices.reserve(static_cast<std::size_t>(nu * nv));
    for (int i = 0; i < nu; ++i) {
        const double u = 2.0 * kPi * static_cast<double>(i) / static_cast<double>(nu);
        const double cu = std::cos(u), su = std::sin(u);
        for (int j = 0; j < nv; ++j) {
            const double v = 2.0 * kPi * static_cast<double>(j) / static_cast<double>(nv);
            const double cv = std::cos(v), sv = std::sin(v);
            m.vertices.push_back({(R + r * cv) * cu, (R + r * cv) * su, r * sv});
        }
    }
    auto idx = [&](int i, int j) -> std::uint32_t {
        return static_cast<std::uint32_t>((i % nu) * nv + (j % nv));
    };
    m.triangles.reserve(static_cast<std::size_t>(2 * nu * nv));
    for (int i = 0; i < nu; ++i) {
        for (int j = 0; j < nv; ++j) {
            const auto a = idx(i, j);
            const auto b = idx(i + 1, j);
            const auto c = idx(i + 1, j + 1);
            const auto d = idx(i, j + 1);
            m.triangles.push_back({a, b, c});
            m.triangles.push_back({a, c, d});
        }
    }
    return m;
}

}  // namespace

int main() {
    std::printf("# Krisite v0.6.5 Full-Suite Benchmark (b=%d, single-thread median of 3)\n\n",
                KRISITE_COORD_BITS);
    std::printf("| Phase / Engine | Workload | Median (ms) | Verification / Metric |\n");
    std::printf("| :--- | :--- | ---: | :--- |\n");

    const ddg::SurfaceMesh sph3 = make_icosphere(1.0, 3);
    const ddg::SurfaceMesh sph4 = make_icosphere(1.0, 4);
    const ddg::SurfaceMesh tor32 = make_torus(1.0, 0.35, 32, 18);
    const ddg::SurfaceMesh tor64 = make_torus(1.0, 0.35, 64, 32);

    // 1. Exact Boolean CSG (Localized Auto)
    {
        const ddg::SurfaceMesh box = make_box(1.6, 1.6, 1.6);
        const ddg::SurfaceMesh cut = make_icosphere(0.95, 3, 0.45);
        const auto xf = geom::GridTransform::from_point_sets({&box.vertices, &cut.vertices}, 0.85);
        const mesh::TriMesh qb = geom::quantize_mesh(box.vertices, box.triangles, xf).mesh;
        const mesh::TriMesh qc = geom::quantize_mesh(cut.vertices, cut.triangles, xf).mesh;
        csg::AutoBoolOptions aopt{};
        aopt.threads = 1;
        csg::SoupMesh out;
        const double ms = median_ms(3, [&] {
            out = csg::boolean_mesh_auto(qb, qc, csg::BoolOp::Difference, false, false, aopt);
        });
        const bool mf = mesh::check_topology(out.triangles).ok();
        std::printf(
            "| 1. Exact CSG (Localized) | Box \\\\ Sphere (1,280t) | %.2f | F=%zu, MF=%d |\n", ms,
            out.triangles.size(), mf ? 1 : 0);
    }

    // 2. Exact 3D Convex Hull (Quickhull)
    {
        std::mt19937 rng(2026);
        std::uniform_real_distribution<double> uni(-1.0, 1.0);
        std::vector<geom::Vec3d> pts;
        pts.reserve(4096);
        while (pts.size() < 4096) {
            const double x = uni(rng), y = uni(rng), z = uni(rng);
            if (x * x + y * y + z * z <= 1.0) pts.push_back({x, y, z});
        }
        const auto xf = geom::GridTransform::from_points(pts, 0.9);
        std::vector<geom::IPoint> qpts(pts.size());
        for (std::size_t i = 0; i < pts.size(); ++i) qpts[i] = geom::quantize(pts[i], xf);
        geom::ConvexHull3D hull;
        const double ms = median_ms(3, [&] { hull = geom::convex_hull_3d(qpts); });
        const bool mf = mesh::check_topology(hull.mesh.triangles).ok();
        std::printf("| 2. Exact 3D Convex Hull | 4,096 ball points | %.2f | F=%zu, MF=%d |\n", ms,
                    hull.mesh.triangles.size(), mf ? 1 : 0);
    }

    // 3. Exact 3D Delaunay Tetrahedralization
    {
        std::mt19937 rng(777);
        std::uniform_real_distribution<double> uni(-1.0, 1.0);
        std::vector<geom::Vec3d> pts(512);
        for (auto& p : pts) p = {uni(rng), uni(rng), uni(rng)};
        const auto xf = geom::GridTransform::from_points(pts, 0.9);
        std::vector<geom::IPoint> qpts(pts.size());
        for (std::size_t i = 0; i < pts.size(); ++i) qpts[i] = geom::quantize(pts[i], xf);
        delaunay::Delaunay3D dt;
        const double ms = median_ms(3, [&] { dt = delaunay::delaunay_3d(qpts); });
        std::printf("| 3. Exact 3D Delaunay | 512 random points | %.2f | Tets=%zu |\n", ms,
                    dt.tets.size());
    }

    // 4. DDG Heat Geodesics (Precompute + Query)
    {
        ddg::HeatGeodesics hg;
        const double pre_ms = median_ms(3, [&] { hg.precompute(tor64); });
        std::vector<double> dist;
        const double q_ms = median_ms(3, [&] { dist = hg.compute_distance({0}); });
        std::printf(
            "| 4. DDG Heat Geodesics | Torus 4,096t (pre / query) | %.2f / %.2f | max_d=%.3f |\n",
            pre_ms, q_ms, *std::max_element(dist.begin(), dist.end()));
    }

    // 5. GWN Surface Reconstruction
    {
        std::vector<gwn::OrientedPoint> ops;
        ops.reserve(sph3.vertices.size());
        const double area = 4.0 * kPi / static_cast<double>(sph3.vertices.size());
        for (const auto& v : sph3.vertices) {
            const double l = std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
            ops.push_back({v, {v.x / l, v.y / l, v.z / l}, area});
        }
        reconstruct::GwnReconstructOptions gopt;
        gopt.resolution = 20;
        gopt.threads = 1;
        ddg::SurfaceMesh rec;
        const double ms =
            median_ms(3, [&] { rec = reconstruct::reconstruct_point_cloud_gwn(ops, gopt); });
        const bool mf = mesh::check_topology(rec.triangles).ok();
        std::printf("| 5. GWN Reconstruction | 642 pts, Grid 20^3 | %.2f | F=%zu, MF=%d |\n", ms,
                    rec.triangles.size(), mf ? 1 : 0);
    }

    // 6. Certified QEM Simplification (NSI=ON, Spatial Hash Grid)
    {
        remesh::QemOptions qopt;
        qopt.target_triangles = 1280;
        qopt.prevent_self_intersection = true;
        remesh::QemResult qres;
        const double ms = median_ms(3, [&] { qres = remesh::simplify_qem_certified(sph4, qopt); });
        const bool mf = mesh::check_topology(qres.surface.triangles).ok();
        std::printf("| 6. Certified QEM (NSI) | 5,120t -> 1,280t | %.2f | F=%zu, MF=%d |\n", ms,
                    qres.final_triangles, mf ? 1 : 0);
    }

    // 7. TDA 3D Alpha Complex Persistence
    {
        std::vector<geom::Vec3d> tpts;
        const int nu = 16, nv = 12;
        for (int i = 0; i < nu; ++i) {
            const double u = 2.0 * kPi * static_cast<double>(i) / static_cast<double>(nu);
            for (int j = 0; j < nv; ++j) {
                const double v = 2.0 * kPi * static_cast<double>(j) / static_cast<double>(nv);
                tpts.push_back({(1.0 + 0.35 * std::cos(v)) * std::cos(u),
                                (1.0 + 0.35 * std::cos(v)) * std::sin(u), 0.35 * std::sin(v)});
            }
        }
        tda::PersistenceDiagram dgm;
        const double ms = median_ms(3, [&] { dgm = tda::alpha_complex_3d_persistence(tpts); });
        std::printf("| 7. TDA Alpha Persistence | 192 torus points | %.2f | pairs=%zu |\n", ms,
                    dgm.pairs.size());
    }

    // 8. Pre-factored ARAP Deformation
    {
        std::vector<std::uint8_t> is_h(tor32.vertices.size(), 0);
        auto targets = tor32.vertices;
        for (std::size_t i = 0; i < tor32.vertices.size(); ++i) {
            if (tor32.vertices[i].x < -0.9) is_h[i] = 1;
            if (tor32.vertices[i].x > 0.9) {
                is_h[i] = 1;
                targets[i].z += 0.35;
            }
        }
        deform::ArapSolver solver;
        const double pre_ms = median_ms(3, [&] { solver.precompute(tor32, is_h); });
        deform::ArapOptions aopt;
        aopt.max_iters = 5;
        deform::DeformResult dres;
        const double solve_ms = median_ms(3, [&] { dres = solver.solve(targets, aopt); });
        std::printf(
            "| 8. Pre-factored ARAP | Torus 1,152t (pre / drag) | %.2f / %.2f | iters=%d |\n",
            pre_ms, solve_ms, dres.iterations);
    }

    // 9. Exact SDF BVH Build + 1,000 Queries
    {
        std::mt19937 rng(99);
        std::uniform_real_distribution<double> uni(-1.6, 1.6);
        std::vector<geom::Vec3d> qs(1000);
        for (auto& q : qs) q = {uni(rng), uni(rng), uni(rng)};
        sdf::ExactSdf sdf_acc;
        const double bld_ms = median_ms(3, [&] { sdf_acc = sdf::ExactSdf(tor64); });
        std::vector<double> vals;
        const double q_ms = median_ms(3, [&] { vals = sdf_acc.eval_batch(qs, 1); });
        std::printf(
            "| 9. Exact SDF (BVH+GWN) | Torus 4,096t (build / 1K q) | %.2f / %.2f | q0=%.3f |\n",
            bld_ms, q_ms, vals[0]);
    }

    // 10. KRS (.krs) Mesh Codec Encode & Decode + I/O
    {
        codec::MeshEncodeOptions eopt;
        eopt.quant_bits = 14;
        codec::EncodeResult enc;
        codec::DecodeSurfaceResult dec;
        const double enc_ms = median_ms(3, [&] { enc = codec::encode_surface_mesh(sph4, eopt); });
        const double dec_ms = median_ms(3, [&] { dec = codec::decode_surface_mesh(enc.bytes); });
        const std::size_t glb_sz = io::write_glb(sph4).size();
        const std::size_t stl_sz = io::write_stl_binary(sph4).size();
        std::printf(
            "| 10. KRS Codec (`.krs`) | Sphere 5,120t (enc / dec) | %.2f / %.2f | %zu B (%.1fx "
            "STL, %.1fx GLB, %.2f b/tri) |\n",
            enc_ms, dec_ms, enc.bytes.size(),
            static_cast<double>(stl_sz) / static_cast<double>(enc.bytes.size()),
            static_cast<double>(glb_sz) / static_cast<double>(enc.bytes.size()),
            enc.stats.bits_per_triangle);
    }

    // 11. 3D Clipped Voronoi & Lloyd CVT
    {
        std::mt19937 rng(1417);
        std::uniform_real_distribution<double> uni(-0.92, 0.92);
        std::vector<geom::Vec3d> sites(32);
        for (auto& s : sites) s = {uni(rng), uni(rng), uni(rng)};
        voronoi::Voronoi3DResult vr;
        const double ms =
            median_ms(3, [&] { vr = voronoi::compute_voronoi_3d(sites, {-1, -1, -1}, {1, 1, 1}); });
        std::printf(
            "| 11. 3D Clipped Voronoi | 32 sites in [-1,1]^3 | %.2f | vol=%.6f (err=%.1e) |\n", ms,
            vr.total_volume, std::fabs(vr.total_volume - 8.0));
    }

    // 12. Welzl Sphere, Min-Vol OBB & GJK/EPA
    {
        std::vector<geom::Vec3d> ba = make_box(2.0, 2.0, 2.0).vertices;
        std::vector<geom::Vec3d> bb = make_box(2.0, 2.0, 2.0).vertices;
        for (auto& v : bb) v.x += 1.65;
        collision::BoundingSphere bs;
        collision::Obb3 obb;
        collision::GjkEpaResult ge;
        const double ms = median_ms(3, [&] {
            bs = collision::minimum_enclosing_sphere(sph4.vertices);
            obb = collision::compute_obb(sph3.vertices);
            ge = collision::gjk_epa_convex(ba, bb);
        });
        std::printf(
            "| 12. Welzl + OBB + GJK/EPA | 2,562v / 642v / box pen | %.2f | r=%.3f pen=%.3f |\n",
            ms, bs.radius, ge.penetration_depth);
    }

    // 13. 2D Planar-Arrangement Boolean Ops
    {
        const geom2d::Polygon2 lshape = {{0, 0}, {3, 0}, {3, 1}, {1, 1}, {1, 3}, {0, 3}};
        const geom2d::Polygon2 sq = {{0.5, 0.5}, {2.5, 0.5}, {2.5, 2.5}, {0.5, 2.5}};
        std::vector<geom2d::Polygon2> u;
        const double ms =
            median_ms(3, [&] { u = geom2d::boolean_2d(lshape, sq, geom2d::BoolOp2D::Union); });
        double area = 0.0;
        for (const auto& l : u) area += geom2d::signed_area_2d(l);
        std::printf("| 13. 2D Boolean (Non-Convex) | L-shape U Square | %.2f | area=%.2f |\n", ms,
                    area);
    }

    // 14. Laplace-Beltrami Spectrum (9 modes) + Rigid ICP
    {
        const ddg::SurfaceMesh sph2 = make_icosphere(1.0, 2);
        spectral::SpectrumResult sp;
        const double sp_ms =
            median_ms(3, [&] { sp = spectral::compute_laplace_beltrami_spectrum(sph2, 9, 25); });
        std::vector<geom::Vec3d> src, dst;
        const double c1 = std::cos(0.24), s1 = std::sin(0.24);
        for (const auto& v : sph2.vertices) {
            const geom::Vec3d p{v.x * 1.4, v.y * 0.9, v.z * 0.6};
            src.push_back(p);
            dst.push_back({c1 * p.x - s1 * p.y + 0.2, s1 * p.x + c1 * p.y - 0.1, p.z + 0.15});
        }
        spectral::IcpResult icp;
        const double icp_ms = median_ms(3, [&] { icp = spectral::align_icp_rigid(src, dst, 40); });
        std::printf(
            "| 14. LB Spectrum & ICP | 162v (9 modes / rigid ICP) | %.2f / %.2f | l1=%.3f rms=%.1e "
            "|\n",
            sp_ms, icp_ms, sp.eigenvalues[1], icp.rms_error);
    }

    // 15. NURBS Surface + Loop Subdivision
    {
        const ddg::SurfaceMesh box = make_box(1.5, 1.2, 1.0);
        ddg::SurfaceMesh sub;
        const double ms = median_ms(3, [&] { sub = cad::subdivide_loop(box, 3); });
        std::printf("| 15. Loop Subdivision | Box lv=3 (12t -> 768t) | %.2f | F=%zu, MF=%d |\n", ms,
                    sub.triangles.size(), mesh::check_topology(sub.triangles).ok() ? 1 : 0);
    }

    // 16. QEF Dual Contouring + Volumetric 3D TetMesh
    {
        const double hs = 0.8;
        auto bsdf = [&](const geom::Vec3d& q) noexcept -> double {
            const double qx = std::fabs(q.x) - hs, qy = std::fabs(q.y) - hs,
                         qz = std::fabs(q.z) - hs;
            return std::sqrt(std::max(qx, 0.0) * std::max(qx, 0.0) +
                             std::max(qy, 0.0) * std::max(qy, 0.0) +
                             std::max(qz, 0.0) * std::max(qz, 0.0)) +
                   std::min(std::max({qx, qy, qz}), 0.0);
        };
        auto bgrad = [&](const geom::Vec3d& q) noexcept -> geom::Vec3d {
            const double ax = std::fabs(q.x), ay = std::fabs(q.y), az = std::fabs(q.z);
            if (ax >= ay && ax >= az) return {(q.x >= 0.0) ? 1.0 : -1.0, 0.0, 0.0};
            if (ay >= ax && ay >= az) return {0.0, (q.y >= 0.0) ? 1.0 : -1.0, 0.0};
            return {0.0, 0.0, (q.z >= 0.0) ? 1.0 : -1.0};
        };
        remesh::DualContourOptions dcopt;
        dcopt.bmin = {-1.3, -1.3, -1.3};
        dcopt.bmax = {1.3, 1.3, 1.3};
        dcopt.nx = dcopt.ny = dcopt.nz = 16;
        ddg::SurfaceMesh dcm;
        const double dc_ms = median_ms(
            3, [&] { dcm = remesh::extract_isosurface_dual_contouring(bsdf, bgrad, dcopt); });
        const ddg::SurfaceMesh tor24 = make_torus(1.0, 0.38, 24, 14);
        remesh::TetMeshOptions topt;
        topt.interior_grid_res = 7;
        remesh::TetMeshResult tm;
        const double tet_ms =
            median_ms(3, [&] { tm = remesh::tetrahedralize_closed_mesh(tor24, topt); });
        std::printf(
            "| 16. Dual Contour & TetMesh | 16^3 QEF / Torus 3D Tet | %.2f / %.2f | DC_F=%zu "
            "Tets=%zu |\n",
            dc_ms, tet_ms, dcm.triangles.size(), tm.tets.size());
    }

    // 17. Attributed CSG (UV+Nrm+Mat+Color) & KRS v2 Compression
    {
        attr::AttributedMesh abox;
        abox.surface = make_box(2.0, 2.0, 2.0);
        abox.set_uniform_material(1);
        abox.compute_crease_normals(45.0);
        abox.corner_uvs.assign(abox.num_triangles(), {{{0, 0}, {1, 0}, {1, 1}}});
        attr::AttributedMesh asph;
        asph.surface = sph3;
        asph.set_uniform_material(2);
        asph.compute_crease_normals(60.0);
        asph.corner_uvs.assign(asph.num_triangles(), {{{0, 0}, {1, 0}, {0.5f, 1}}});
        for (auto& v : asph.surface.vertices) {
            v.x += 0.6;
            v.y += 0.6;
            v.z += 0.6;
        }
        attr::AttributedMesh adiff;
        const double acsg_ms = median_ms(
            3, [&] { adiff = attr::boolean_attributed(abox, asph, csg::BoolOp::Difference); });
        attr::AttributedEncodeResult k2;
        const double k2_ms = median_ms(3, [&] { k2 = attr::encode_attributed_krs(asph); });
        const std::size_t glb_b = attr::write_glb_attributed(asph).size();
        std::printf(
            "| 17. Attr CSG & KRS v2 | Box\\Sph / 1,280t Attr KRS | %.2f / %.2f | F=%zu "
            "KRS2=%zu B (%.1fx GLB) |\n",
            acsg_ms, k2_ms, adiff.num_triangles(), k2.bytes.size(),
            static_cast<double>(glb_b) / static_cast<double>(k2.bytes.size()));
    }

    // 18. SLIM Injective Symmetric-Dirichlet UV
    {
        ddg::SurfaceMesh hemi;
        hemi.vertices.push_back({0.0, 0.0, 1.0});
        constexpr double kPi = 3.14159265358979323846;
        const int nr = 8, nt = 24;
        for (int ir = 1; ir <= nr; ++ir) {
            const double phi = (static_cast<double>(ir) / nr) * (0.48 * kPi);
            for (int it = 0; it < nt; ++it) {
                const double th = (2.0 * kPi * it) / nt;
                hemi.vertices.push_back(
                    {std::sin(phi) * std::cos(th), std::sin(phi) * std::sin(th), std::cos(phi)});
            }
        }
        for (int it = 0; it < nt; ++it) {
            hemi.triangles.push_back({0, static_cast<std::uint32_t>(1 + it),
                                      static_cast<std::uint32_t>(1 + (it + 1) % nt)});
        }
        for (int ir = 1; ir < nr; ++ir) {
            const std::uint32_t r0 = static_cast<std::uint32_t>(1 + (ir - 1) * nt);
            const std::uint32_t r1 = static_cast<std::uint32_t>(1 + ir * nt);
            for (int it = 0; it < nt; ++it) {
                const std::uint32_t i0 = r0 + static_cast<std::uint32_t>(it);
                const std::uint32_t i1 = r0 + static_cast<std::uint32_t>((it + 1) % nt);
                const std::uint32_t j0 = r1 + static_cast<std::uint32_t>(it);
                const std::uint32_t j1 = r1 + static_cast<std::uint32_t>((it + 1) % nt);
                hemi.triangles.push_back({i0, j0, j1});
                hemi.triangles.push_back({i0, j1, i1});
            }
        }
        param::SlimResult sr;
        const double ms = median_ms(3, [&] { sr = param::parameterize_slim(hemi); });
        std::printf(
            "| 18. SLIM Injective UV | Hemisphere 360t (SD opt) | %.2f | E_SD=%.3f flips=%zu |\n",
            ms, sr.final_sd_energy, sr.distortion.flipped_triangles);
    }

    // 19. TetMesh Quality Opt + Multi-Segment Fillet
    {
        const ddg::SurfaceMesh tor16 = make_torus(1.0, 0.38, 16, 10);
        remesh::TetMeshOptions topt;
        topt.interior_grid_res = 7;
        remesh::TetOptimizeResult qr;
        const double q_ms = median_ms(3, [&] { qr = remesh::tetrahedralize_quality(tor16, topt); });
        const ddg::SurfaceMesh cube = make_box(2.0, 2.0, 2.0);
        cad::BevelOptions bopt;
        bopt.radius = 0.2;
        bopt.segments = 4;
        cad::BevelResult br;
        const double f_ms = median_ms(3, [&] { br = cad::bevel_polyhedron(cube, bopt); });
        std::printf(
            "| 19. TetQual & Fillet | Torus Opt / 4-seg Cube Fillet | %.2f / %.2f | "
            "dih=%.1fdeg sliv=%zu Fil_F=%zu |\n",
            q_ms, f_ms, qr.after.min_dihedral_deg, qr.after.sliver_count, br.mesh.triangles.size());
    }

    return 0;
}
