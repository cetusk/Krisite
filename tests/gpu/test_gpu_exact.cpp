// Krisite — CUDA GPU バックエンドの CPU とのビット完全一致テスト
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

#include "krisite/csg/soup_boolean.hpp"
#include "krisite/csg/to_mesh.hpp"
#include "krisite/gpu/gpu_backend.hpp"
#include "krisite/mesh/self_intersect.hpp"
#include "krisite/mesh/topology.hpp"
#include "krisite/par/thread_pool.hpp"

using namespace krisite;

namespace {

mesh::TriMesh make_torus(int nu, int nv, double R, double r, double ox, double oy, double oz) {
    mesh::TriMesh m;
    const double pi2 = 2.0 * 3.14159265358979323846;
    for (int i = 0; i < nu; ++i) {
        const double u = pi2 * i / nu, cu = std::cos(u), su = std::sin(u);
        for (int j = 0; j < nv; ++j) {
            const double v = pi2 * j / nv, cv = std::cos(v), sv = std::sin(v);
            m.vertices.push_back(
                geom::IPoint{static_cast<std::int32_t>(std::llround(ox + (R + r * cv) * cu)),
                             static_cast<std::int32_t>(std::llround(oy + (R + r * cv) * su)),
                             static_cast<std::int32_t>(std::llround(oz + r * sv))});
        }
    }
    for (int i = 0; i < nu; ++i) {
        const int ni = (i + 1) % nu;
        for (int j = 0; j < nv; ++j) {
            const int nj = (j + 1) % nv;
            const std::uint32_t a = static_cast<std::uint32_t>(i * nv + j);
            const std::uint32_t b = static_cast<std::uint32_t>(ni * nv + j);
            const std::uint32_t c = static_cast<std::uint32_t>(ni * nv + nj);
            const std::uint32_t d = static_cast<std::uint32_t>(i * nv + nj);
            m.triangles.push_back({a, b, c});
            m.triangles.push_back({a, c, d});
        }
    }
    return m;
}

mesh::TriMesh make_dense_box(int n, int lo, int hi, int sx, int sy, int sz) {
    mesh::TriMesh m;
    auto add_face = [&](int axis, int val, int flip) {
        const std::uint32_t base = static_cast<std::uint32_t>(m.vertices.size());
        for (int i = 0; i <= n; ++i) {
            for (int j = 0; j <= n; ++j) {
                int p[3];
                p[axis] = val;
                p[(axis + 1) % 3] = lo + (hi - lo) * i / n;
                p[(axis + 2) % 3] = lo + (hi - lo) * j / n;
                m.vertices.push_back(geom::IPoint{p[0] + sx, p[1] + sy, p[2] + sz});
            }
        }
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                const std::uint32_t a = base + static_cast<std::uint32_t>(i * (n + 1) + j);
                const std::uint32_t b = base + static_cast<std::uint32_t>((i + 1) * (n + 1) + j);
                const std::uint32_t c =
                    base + static_cast<std::uint32_t>((i + 1) * (n + 1) + j + 1);
                const std::uint32_t d = base + static_cast<std::uint32_t>(i * (n + 1) + j + 1);
                if (!flip) {
                    m.triangles.push_back({a, b, c});
                    m.triangles.push_back({a, c, d});
                } else {
                    m.triangles.push_back({a, c, b});
                    m.triangles.push_back({a, d, c});
                }
            }
        }
    };
    add_face(0, lo, 1);
    add_face(0, hi, 0);
    add_face(1, lo, 1);
    add_face(1, hi, 0);
    add_face(2, lo, 1);
    add_face(2, hi, 0);
    return m;
}

std::uint64_t mesh_hash(const csg::SoupMesh& m) {
    std::uint64_t h = 14695981039346656037ULL;
    auto mix = [&](std::uint64_t v) {
        h ^= v;
        h *= 1099511628211ULL;
    };
    mix(m.vertices.size());
    mix(m.triangles.size());
    for (const auto& t : m.triangles) {
        mix(t[0]);
        mix(t[1]);
        mix(t[2]);
    }
    for (const auto& v : m.vertices) {
        for (auto w : v.x.limb) mix(w);
        for (auto w : v.y.limb) mix(w);
        for (auto w : v.z.limb) mix(w);
        for (auto w : v.w.limb) mix(w);
    }
    return h;
}

bool check_op(const char* label, const csg::PolySoup& sAc, const csg::PolySoup& sBc,
              const csg::PolySoup& sAg, const csg::PolySoup& sBg, csg::BoolOp op,
              const csg::BoolOptions& oc, par::ThreadPool& pool) {
    csg::BoolOptions og = oc;
    og.use_gpu = true;
    const auto rc = csg::boolean(sAc, sBc, op, oc);
    const auto rg = csg::boolean(sAg, sBg, op, og);

    csg::ToMeshOptions tmc;
    tmc.threads = 2;
    tmc.pool = &pool;
    tmc.use_gpu = false;
    csg::ToMeshOptions tmg = tmc;
    tmg.use_gpu = true;

    const auto mc = csg::to_mesh(rc, tmc);
    const auto mg = csg::to_mesh(rg, tmg);
    const std::uint64_t hc = mesh_hash(mc);
    const std::uint64_t hg = mesh_hash(mg);
    const auto topo = mesh::check_topology(mg.triangles);
    const bool ok = (hc == hg) && topo.edge_manifold && topo.vertex_manifold;
    std::printf("[gpu_exact] %-24s tris=%6zu hash=%016llx exact=%d manifold=%d\n", label,
                mg.triangles.size(), static_cast<unsigned long long>(hg), hc == hg ? 1 : 0,
                (topo.edge_manifold && topo.vertex_manifold) ? 1 : 0);
    return ok;
}

}  // namespace

int main() {
    std::printf("Krisite GPU: available=%d name='%s'\n", gpu::available() ? 1 : 0,
                gpu::device_name());
    if (!gpu::available()) {
        std::printf("No CUDA GPU detected; skipping GPU exactness test cleanly.\n");
        return 0;
    }
    if (!gpu::warmup()) {
        std::fprintf(stderr, "gpu::warmup() failed\n");
        return 1;
    }

    par::ThreadPool pool(2);
    bool all_ok = true;

    // 1. Torus pair: verify_nsi (clean + self-intersecting) + Union / Intersection / Difference
    const auto A = make_torus(60, 30, 200000, 80000, 0, 0, 0);
    const auto B = make_torus(60, 30, 200000, 80000, 120000, 40000, 20000);
    const auto C = make_torus(40, 20, 150000, 60000, 60000, -40000, 0);

    mesh::TriMesh SI = A;
    const std::uint32_t voff = static_cast<std::uint32_t>(SI.vertices.size());
    SI.vertices.insert(SI.vertices.end(), B.vertices.begin(), B.vertices.end());
    for (auto t : B.triangles) SI.triangles.push_back({t[0] + voff, t[1] + voff, t[2] + voff});

    bool g_clean = true, g_si = false;
    const bool ok_clean = gpu::verify_nsi(A.vertices.data(), A.vertices.size(), A.triangles.data(),
                                          A.triangles.size(), &g_clean);
    const bool ok_si = gpu::verify_nsi(SI.vertices.data(), SI.vertices.size(), SI.triangles.data(),
                                       SI.triangles.size(), &g_si);
    if (!ok_clean || !ok_si || g_clean != false || g_si != true) {
        std::fprintf(stderr, "verify_nsi mismatch: clean=%d si=%d\n", g_clean, g_si);
        return 1;
    }

    csg::FromMeshOptions fmc;
    fmc.verify_nsi = true;
    fmc.use_gpu = false;
    csg::FromMeshOptions fmg = fmc;
    fmg.use_gpu = true;
    const auto sAc = csg::from_mesh(A, fmc), sBc = csg::from_mesh(B, fmc),
               sCc = csg::from_mesh(C, fmc);
    const auto sAg = csg::from_mesh(A, fmg), sBg = csg::from_mesh(B, fmg),
               sCg = csg::from_mesh(C, fmg);

    csg::BoolOptions oc;
    oc.adaptive = true;
    oc.depth = 10;
    oc.leaf_threshold = 24;
    oc.threads = 2;
    oc.pool = &pool;
    oc.use_gpu = false;

    all_ok &= check_op("Torus_Union", sAc, sBc, sAg, sBg, csg::BoolOp::Union, oc, pool);
    all_ok &=
        check_op("Torus_Intersection", sAc, sBc, sAg, sBg, csg::BoolOp::Intersection, oc, pool);
    all_ok &= check_op("Torus_Difference", sAc, sBc, sAg, sBg, csg::BoolOp::Difference, oc, pool);

    // 2. 3-way chained CSG: (A ∪ B) \ C
    {
        csg::BoolOptions og = oc;
        og.use_gpu = true;
        const auto sc1 = csg::boolean(sAc, sBc, csg::BoolOp::Union, oc);
        const auto sc2 = csg::boolean(sc1, sCc, csg::BoolOp::Difference, oc);
        const auto sg1 = csg::boolean(sAg, sBg, csg::BoolOp::Union, og);
        const auto sg2 = csg::boolean(sg1, sCg, csg::BoolOp::Difference, og);
        csg::ToMeshOptions tmc;
        tmc.threads = 2;
        tmc.pool = &pool;
        csg::ToMeshOptions tmg = tmc;
        tmg.use_gpu = true;
        const auto mc = csg::to_mesh(sc2, tmc);
        const auto mg = csg::to_mesh(sg2, tmg);
        const std::uint64_t hc = mesh_hash(mc), hg = mesh_hash(mg);
        const auto topo = mesh::check_topology(mg.triangles);
        std::printf("[gpu_exact] %-24s tris=%6zu hash=%016llx exact=%d manifold=%d\n",
                    "Chain3_(A+B)-C", mg.triangles.size(), static_cast<unsigned long long>(hg),
                    hc == hg ? 1 : 0, (topo.edge_manifold && topo.vertex_manifold) ? 1 : 0);
        all_ok &= (hc == hg) && topo.edge_manifold && topo.vertex_manifold;
    }

    // 3. DenseLeaf (coplanar heavy, NSI=0)
    {
        const auto D1 = make_dense_box(16, -100000, 100000, 0, 0, 0);
        const auto D2 = make_dense_box(16, -100000, 100000, 50000, 30000, 10000);
        csg::FromMeshOptions fm0;
        fm0.verify_nsi = false;
        const auto d1c = csg::from_mesh(D1, fm0), d2c = csg::from_mesh(D2, fm0);
        csg::BoolOptions o_dense = oc;
        o_dense.adaptive = false;
        o_dense.depth = 6;
        all_ok &=
            check_op("DenseLeaf_Union", d1c, d2c, d1c, d2c, csg::BoolOp::Union, o_dense, pool);
    }

    // 4. Self-intersecting input (NSI=0, winding >= 2)
    {
        csg::FromMeshOptions fm_si;
        fm_si.verify_nsi = true;
        fm_si.use_gpu = true;
        const auto sSI = csg::from_mesh(SI, fm_si);
        if (sSI.nsi[0] != 0) {
            std::fprintf(stderr, "Expected NSI=0 for self-intersecting input\n");
            return 1;
        }
        all_ok &=
            check_op("SelfIntersect_Diff", sSI, sCc, sSI, sCg, csg::BoolOp::Difference, oc, pool);
    }

    return all_ok ? 0 : 1;
}
