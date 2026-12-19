// Krisite — Phase 13 Unit & Stress Tests: Exact Mesh Codec (KRS) & Standard Mesh I/O
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <vector>

#include "krisite/cad/cad_modeling.hpp"
#include "krisite/codec/mesh_codec.hpp"
#include "krisite/csg/engine_router.hpp"
#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/geom/quantize.hpp"
#include "krisite/io/mesh_io.hpp"

using namespace krisite;

namespace {

int g_fails = 0;

#define CHECK(cond, msg)                                                         \
    do {                                                                         \
        if (!(cond)) {                                                           \
            std::fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, msg); \
            ++g_fails;                                                           \
        }                                                                        \
    } while (0)

ddg::SurfaceMesh make_box(double sx, double sy, double sz, double ox = 0.0) {
    ddg::SurfaceMesh m;
    const double hx = sx * 0.5, hy = sy * 0.5, hz = sz * 0.5;
    m.vertices = {
        {ox - hx, -hy, -hz}, {ox + hx, -hy, -hz}, {ox + hx, hy, -hz}, {ox - hx, hy, -hz},
        {ox - hx, -hy, hz},  {ox + hx, -hy, hz},  {ox + hx, hy, hz},  {ox - hx, hy, hz},
    };
    m.triangles = {
        {0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4},
        {2, 3, 7}, {2, 7, 6}, {1, 2, 6}, {1, 6, 5}, {3, 0, 4}, {3, 4, 7},
    };
    return m;
}

ddg::SurfaceMesh make_icosphere(double r, int subdiv, double ox = 0.0) {
    const double t = (1.0 + std::sqrt(5.0)) * 0.5;
    ddg::SurfaceMesh m;
    m.vertices = {
        {-1, t, 0},  {1, t, 0},  {-1, -t, 0}, {1, -t, 0}, {0, -1, t},  {0, 1, t},
        {0, -1, -t}, {0, 1, -t}, {t, 0, -1},  {t, 0, 1},  {-t, 0, -1}, {-t, 0, 1},
    };
    for (auto& v : m.vertices) {
        const double l = std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
        v = {v.x / l, v.y / l, v.z / l};
    }
    m.triangles = {
        {0, 11, 5},  {0, 5, 1},  {0, 1, 7},  {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4},
        {11, 10, 2}, {10, 7, 6}, {7, 1, 8},  {3, 9, 4},  {3, 4, 2},   {3, 2, 6}, {3, 6, 8},
        {3, 8, 9},   {4, 9, 5},  {2, 4, 11}, {6, 2, 10}, {8, 6, 7},   {9, 8, 1},
    };
    for (int s = 0; s < subdiv; ++s) {
        std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint32_t> mid;
        auto get_mid = [&](std::uint32_t a, std::uint32_t b) -> std::uint32_t {
            const auto key = (a < b) ? std::make_pair(a, b) : std::make_pair(b, a);
            const auto it = mid.find(key);
            if (it != mid.end()) return it->second;
            geom::Vec3d p{0.5 * (m.vertices[a].x + m.vertices[b].x),
                          0.5 * (m.vertices[a].y + m.vertices[b].y),
                          0.5 * (m.vertices[a].z + m.vertices[b].z)};
            const double l = std::sqrt(p.x * p.x + p.y * p.y + p.z * p.z);
            p = {p.x / l, p.y / l, p.z / l};
            const std::uint32_t id = static_cast<std::uint32_t>(m.vertices.size());
            m.vertices.push_back(p);
            mid[key] = id;
            return id;
        };
        std::vector<mesh::Tri> next_t;
        next_t.reserve(m.triangles.size() * 4u);
        for (const auto& tri : m.triangles) {
            const std::uint32_t ab = get_mid(tri[0], tri[1]);
            const std::uint32_t bc = get_mid(tri[1], tri[2]);
            const std::uint32_t ca = get_mid(tri[2], tri[0]);
            next_t.push_back({tri[0], ab, ca});
            next_t.push_back({tri[1], bc, ab});
            next_t.push_back({tri[2], ca, bc});
            next_t.push_back({ab, bc, ca});
        }
        m.triangles.swap(next_t);
    }
    for (auto& v : m.vertices) {
        v = {ox + v.x * r, v.y * r, v.z * r};
    }
    return m;
}

ddg::SurfaceMesh make_torus(double R, double r, int nu, int nv, double ox = 0.0) {
    ddg::SurfaceMesh m;
    constexpr double kPi = 3.14159265358979323846;
    m.vertices.reserve(static_cast<std::size_t>(nu * nv));
    for (int i = 0; i < nu; ++i) {
        const double u = 2.0 * kPi * static_cast<double>(i) / static_cast<double>(nu);
        for (int j = 0; j < nv; ++j) {
            const double v = 2.0 * kPi * static_cast<double>(j) / static_cast<double>(nv);
            const double rr = R + r * std::cos(v);
            m.vertices.push_back({ox + rr * std::cos(u), rr * std::sin(u), r * std::sin(v)});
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

ddg::SurfaceMesh make_genus2_block() {
    // 2-hole block via exact CSG: Box \ (Cyl1 U Cyl2)
    const ddg::SurfaceMesh box = make_box(2.4, 1.2, 0.8);
    const ddg::SurfaceMesh c1 = cad::extrude_polygon_2d(
        {{-0.75, -0.25}, {-0.35, -0.25}, {-0.35, 0.25}, {-0.75, 0.25}}, 1.4, -0.7);
    const ddg::SurfaceMesh c2 = cad::extrude_polygon_2d(
        {{0.35, -0.25}, {0.75, -0.25}, {0.75, 0.25}, {0.35, 0.25}}, 1.4, -0.7);

    const geom::GridTransform xf =
        geom::GridTransform::from_point_sets({&box.vertices, &c1.vertices, &c2.vertices}, 0.85);
    const mesh::TriMesh qb = geom::quantize_mesh(box.vertices, box.triangles, xf).mesh;
    const mesh::TriMesh qc1 = geom::quantize_mesh(c1.vertices, c1.triangles, xf).mesh;
    const mesh::TriMesh qc2 = geom::quantize_mesh(c2.vertices, c2.triangles, xf).mesh;

    csg::AutoBoolOptions bopt;
    bopt.threads = 1;
    const csg::SoupMesh s1 =
        csg::boolean_mesh_auto(qb, qc1, csg::BoolOp::Difference, false, false, bopt);
    std::vector<geom::Vec3d> v1(s1.vertices.size());
    for (std::size_t i = 0; i < s1.vertices.size(); ++i) {
        v1[i] = geom::dequantize(s1.vertices[i], xf);
    }
    const mesh::TriMesh tm1 = geom::quantize_mesh(v1, s1.triangles, xf).mesh;
    const csg::SoupMesh s2 =
        csg::boolean_mesh_auto(tm1, qc2, csg::BoolOp::Difference, false, false, bopt);

    ddg::SurfaceMesh out;
    out.vertices.resize(s2.vertices.size());
    for (std::size_t i = 0; i < s2.vertices.size(); ++i) {
        out.vertices[i] = geom::dequantize(s2.vertices[i], xf);
    }
    out.triangles = s2.triangles;
    return out;
}

double signed_volume(const ddg::SurfaceMesh& m) {
    double v6 = 0.0;
    for (const auto& t : m.triangles) {
        const auto& a = m.vertices[t[0]];
        const auto& b = m.vertices[t[1]];
        const auto& c = m.vertices[t[2]];
        v6 += a.x * (b.y * c.z - b.z * c.y) - a.y * (b.x * c.z - b.z * c.x) +
              a.z * (b.x * c.y - b.y * c.x);
    }
    return v6 / 6.0;
}

void test_rans_and_residuals() {
    // 1. Symbol rANS roundtrip (skewed, single-symbol, uniform)
    std::mt19937 rng(20261219);
    std::vector<std::uint8_t> skewed(4000);
    for (auto& s : skewed) {
        const int r = static_cast<int>(rng() % 100u);
        s = (r < 60) ? 0u : ((r < 85) ? 1u : ((r < 95) ? 2u : static_cast<std::uint8_t>(r % 6)));
    }
    codec::ByteWriter w;
    codec::rans_encode_symbols(skewed, 6, w);
    codec::ByteReader r(w.buf.data(), w.buf.size());
    std::vector<std::uint8_t> dec;
    CHECK(codec::rans_decode_symbols(r, dec), "rANS skewed decode ok");
    CHECK(dec == skewed, "rANS skewed exact match");
    CHECK(w.buf.size() * 8 < skewed.size() * 2, "rANS achieves < 2 bits/sym on skewed CLERS");

    // Single-symbol degenerate stream
    std::vector<std::uint8_t> mono(500, 3u);
    codec::ByteWriter wm;
    codec::rans_encode_symbols(mono, 6, wm);
    codec::ByteReader rm(wm.buf.data(), wm.buf.size());
    std::vector<std::uint8_t> decm;
    CHECK(codec::rans_decode_symbols(rm, decm) && decm == mono, "rANS single-symbol exact");

    // 2. Signed 64-bit residual codec (including extreme values)
    std::vector<std::int64_t> res_in = {
        0,
        1,
        -1,
        2,
        -2,
        3,
        -3,
        127,
        -128,
        33554431,
        -33554432,
        (std::int64_t(1) << 50),
        -(std::int64_t(1) << 50),
        0,
        0,
        -1,
        1,
        0,
    };
    for (int i = 0; i < 1000; ++i) {
        res_in.push_back(static_cast<std::int64_t>(rng() % 33u) - 16);
    }
    codec::ByteWriter wr;
    codec::encode_signed_residuals(res_in, wr);
    codec::ByteReader rr(wr.buf.data(), wr.buf.size());
    std::vector<std::int64_t> res_out;
    CHECK(codec::decode_signed_residuals(rr, res_out), "residual decode ok");
    CHECK(res_out == res_in, "residual exact 64-bit match");
}

void verify_surface_roundtrip(const char* name, const ddg::SurfaceMesh& m, int qbits,
                              bool expect_eb, long long expect_chi) {
    codec::MeshEncodeOptions opt;
    opt.quant_bits = qbits;
    opt.use_edgebreaker = true;

    const auto enc = codec::encode_surface_mesh(m, opt);
    CHECK(enc.stats.ok, name);
    CHECK(enc.stats.used_edgebreaker == expect_eb, name);

    const auto dec = codec::decode_surface_mesh(enc.bytes);
    CHECK(dec.ok, name);
    CHECK(dec.mesh.vertices.size() == m.vertices.size(), name);
    CHECK(dec.mesh.triangles.size() == m.triangles.size(), name);

    const ddg::SurfaceTopology t_out = ddg::build_topology(dec.mesh);
    if (expect_eb) {
        CHECK(t_out.is_edge_manifold && t_out.is_closed, name);
        CHECK(t_out.euler_characteristic == expect_chi, name);
        const double vol_in = signed_volume(m);
        const double vol_out = signed_volume(dec.mesh);
        CHECK(std::abs(vol_out - vol_in) <= std::max(1e-2, 0.01 * std::abs(vol_in)), name);
    }

    const double topo_bpt = 8.0 * static_cast<double>(enc.stats.topology_bytes) /
                            static_cast<double>(enc.stats.triangles);
    std::printf(
        "  %-24s F=%5zu V=%5zu EB=%d bytes=%6zu (%.2f b/tri topo, %.2f b/v total, %.1fx vs STL)\n",
        name, enc.stats.triangles, enc.stats.vertices, enc.stats.used_edgebreaker ? 1 : 0,
        enc.stats.encoded_bytes, topo_bpt, enc.stats.bits_per_vertex, enc.stats.raw_stl_ratio);
}

void test_mesh_codec() {
    std::printf("[Codec] SurfaceMesh Edgebreaker + Parallelogram + rANS:\n");
    const ddg::SurfaceMesh box = make_box(1.5, 1.5, 1.5);
    const ddg::SurfaceMesh sph3 = make_icosphere(1.0, 3);
    const ddg::SurfaceMesh sph4 = make_icosphere(1.0, 4);
    const ddg::SurfaceMesh tor1 = make_torus(1.0, 0.35, 32, 18);
    const ddg::SurfaceMesh tor2 = make_torus(1.0, 0.35, 64, 32);
    const ddg::SurfaceMesh g2 = make_genus2_block();

    verify_surface_roundtrip("Cube (g=0)", box, 14, true, 2);
    verify_surface_roundtrip("Icosphere sub=3 (g=0)", sph3, 14, true, 2);
    verify_surface_roundtrip("Icosphere sub=4 (g=0)", sph4, 14, true, 2);
    verify_surface_roundtrip("Torus 32x18 (g=1)", tor1, 14, true, 0);
    verify_surface_roundtrip("Torus 64x32 (g=1)", tor2, 14, true, 0);
    verify_surface_roundtrip("2-Hole CSG Block (g=2)", g2, 16, true, -2);

    // Compression ratio check on realistic mesh (Torus 64x32)
    {
        codec::MeshEncodeOptions opt;
        opt.quant_bits = 14;
        const auto enc = codec::encode_surface_mesh(tor2, opt);
        const double topo_bpt = 8.0 * static_cast<double>(enc.stats.topology_bytes) /
                                static_cast<double>(enc.stats.triangles);
        CHECK(enc.stats.raw_stl_ratio >= 10.0, "Torus 64x32 achieves >= 10x compression vs STL");
        CHECK(topo_bpt <= 3.0, "Torus 64x32 topology <= 3.0 bits/tri");
    }

    // Multi-component closed manifold mesh (Cube + Sphere + Torus -> 3 components, chi = 2+2+0 = 4)
    {
        ddg::SurfaceMesh multi;
        auto append = [&](const ddg::SurfaceMesh& s) {
            const std::uint32_t base = static_cast<std::uint32_t>(multi.vertices.size());
            multi.vertices.insert(multi.vertices.end(), s.vertices.begin(), s.vertices.end());
            for (const auto& t : s.triangles) {
                multi.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
            }
        };
        append(make_box(1.0, 1.0, 1.0, -3.0));
        append(make_icosphere(0.8, 2, 0.0));
        append(make_torus(0.9, 0.3, 24, 14, 3.0));
        verify_surface_roundtrip("Multi-Comp (3 solids)", multi, 14, true, 4);
        const auto enc = codec::encode_surface_mesh(multi);
        CHECK(enc.stats.components == 3, "Multi-component count == 3");
    }

    // Exact bit-lossless `mesh::TriMesh` (`IPoint`) CSG roundtrip!
    {
        const ddg::SurfaceMesh b = make_box(1.5, 1.5, 1.5);
        const ddg::SurfaceMesh s = make_icosphere(0.95, 2, 0.45);
        const geom::GridTransform xf =
            geom::GridTransform::from_point_sets({&b.vertices, &s.vertices}, 0.85);
        const mesh::TriMesh qb = geom::quantize_mesh(b.vertices, b.triangles, xf).mesh;
        const mesh::TriMesh qs = geom::quantize_mesh(s.vertices, s.triangles, xf).mesh;
        csg::AutoBoolOptions bopt;
        bopt.threads = 1;
        const csg::SoupMesh cs =
            csg::boolean_mesh_auto(qb, qs, csg::BoolOp::Difference, false, false, bopt);
        std::vector<geom::Vec3d> vcs(cs.vertices.size());
        for (std::size_t i = 0; i < cs.vertices.size(); ++i) {
            vcs[i] = geom::dequantize(cs.vertices[i], xf);
        }
        const mesh::TriMesh exact_in = geom::quantize_mesh(vcs, cs.triangles, xf).mesh;

        const auto enc = codec::encode_exact_trimesh(exact_in, true);
        CHECK(enc.stats.ok && enc.stats.used_edgebreaker && enc.stats.exact_ipoint,
              "Exact IPoint CSG Edgebreaker encode ok");
        const auto dec = codec::decode_exact_trimesh(enc.bytes);
        CHECK(dec.ok, "Exact IPoint CSG decode ok");
        CHECK(dec.mesh.vertices.size() == exact_in.vertices.size(), "Exact V count match");
        CHECK(dec.mesh.triangles.size() == exact_in.triangles.size(), "Exact F count match");

        // Verify bit-for-bit identical canonical CCW triangle multiset in exact IPoint coordinates!
        using I3 = std::tuple<std::int64_t, std::int64_t, std::int64_t>;
        using TriKey = std::tuple<I3, I3, I3>;
        auto canon_tris = [](const mesh::TriMesh& tm) {
            std::multiset<TriKey> out;
            for (const auto& t : tm.triangles) {
                auto pt = [&](std::uint32_t id) -> I3 {
                    return {static_cast<std::int64_t>(tm.vertices[id].x),
                            static_cast<std::int64_t>(tm.vertices[id].y),
                            static_cast<std::int64_t>(tm.vertices[id].z)};
                };
                const I3 a = pt(t[0]), b0 = pt(t[1]), c = pt(t[2]);
                // Preserve cyclic CCW orientation by rotating minimum vertex first
                if (a <= b0 && a <= c)
                    out.insert({a, b0, c});
                else if (b0 <= a && b0 <= c)
                    out.insert({b0, c, a});
                else
                    out.insert({c, a, b0});
            }
            return out;
        };
        CHECK(canon_tris(dec.mesh) == canon_tris(exact_in),
              "Exact IPoint bit-for-bit lossless CCW triangle set match!");
        std::printf("  %-24s EXACT b=%d bytes=%6zu (%.1fx vs STL) BIT-LOSSLESS OK\n",
                    "CSG Box\\Sphere IPoint", KRISITE_COORD_BITS, enc.bytes.size(),
                    enc.stats.raw_stl_ratio);
    }

    // Open-boundary mesh automatic lossless fallback (KRS indexed mode)
    {
        ddg::SurfaceMesh open_m = make_box(1.0, 1.0, 1.0);
        open_m.triangles.pop_back();
        verify_surface_roundtrip("Open Box (fallback)", open_m, 14, false, 0);
    }

    // P0 Security/DoS fuzz guards: OOM-bomb PLY, 32-bit overflow GLB, huge nv/off/NaN KRS
    {
        const std::string oom_ply =
            "ply\nformat binary_little_endian 1.0\n"
            "element vertex 999999999\nproperty float x\nproperty float y\nproperty float z\n"
            "element face 999999999\nproperty list uchar int vertex_indices\nend_header\n"
            "0123456789abcdef";
        const auto rp = io::read_ply_bytes(reinterpret_cast<const std::uint8_t*>(oom_ply.data()),
                                           oom_ply.size());
        CHECK(!rp.ok, "OOM-bomb binary PLY cleanly rejected without allocation");

        const std::string oom_asc =
            "ply\nformat ascii 1.0\nelement vertex 99999999\nproperty float x\nproperty float y\n"
            "property float z\nelement face 1\nproperty list uchar int "
            "vertex_indices\nend_header\n0 0 0\n";
        const auto ra = io::read_ply_bytes(reinterpret_cast<const std::uint8_t*>(oom_asc.data()),
                                           oom_asc.size());
        CHECK(!ra.ok, "OOM-bomb ASCII PLY cleanly rejected");

        // 32-bit chunk-length overflow GLB
        std::vector<std::uint8_t> bad_glb(32, 0);
        bad_glb[0] = 'g';
        bad_glb[1] = 'l';
        bad_glb[2] = 'T';
        bad_glb[3] = 'F';
        bad_glb[4] = 2;
        bad_glb[12] = 0xFF;
        bad_glb[13] = 0xFF;
        bad_glb[14] = 0xFF;
        bad_glb[15] = 0xFF;
        bad_glb[16] = 'J';
        bad_glb[17] = 'S';
        bad_glb[18] = 'O';
        bad_glb[19] = 'N';
        CHECK(!io::read_glb(bad_glb.data(), bad_glb.size()).ok, "Overflow GLB cleanly rejected");

        // Verify primary KRS magic bytes ("KRS\0") and legacy v0.5.1 "KRMC" backward compatibility
        {
            const auto enc = codec::encode_surface_mesh(sph3);
            CHECK(enc.stats.ok && enc.bytes.size() >= 12 && enc.bytes[0] == 'K' &&
                      enc.bytes[1] == 'R' && enc.bytes[2] == 'S' && enc.bytes[3] == 0x00u,
                  "KRS primary magic bytes are KRS\\0");
            auto legacy = enc.bytes;
            legacy[2] = 'M';
            legacy[3] = 'C';
            const auto dec_leg = codec::decode_surface_mesh(legacy);
            CHECK(dec_leg.ok && dec_leg.mesh.triangles.size() == sph3.triangles.size(),
                  "Legacy v0.5.1 KRMC magic remains backward-compatible on decode");
        }

        // Crafted valid-CRC KRS with huge nv = 100,000,000 -> rejected before reserve()
        codec::ByteWriter pl;
        pl.u8(1u);
        pl.u8(0u);
        pl.u8(14u);
        pl.varint(100000000u);
        pl.varint(200000000u);
        pl.f64(0.0);
        pl.f64(0.0);
        pl.f64(0.0);
        pl.f64(1.0);
        const std::uint32_t crc = codec::crc32_ieee(pl.buf.data(), pl.buf.size());
        codec::ByteWriter bad_krs;
        bad_krs.u32(0x0053524Bu);
        bad_krs.u8(1u);
        bad_krs.u32(crc);
        bad_krs.bytes(pl.buf.data(), pl.buf.size());
        CHECK(!codec::decode_surface_mesh(bad_krs.buf).ok, "OOM-bomb KRS cleanly rejected");
    }

    // CRC-32 corruption rejection
    {
        const auto enc = codec::encode_surface_mesh(sph3);
        auto bad = enc.bytes;
        bad[bad.size() / 2u] ^= 0x01u;
        const auto dec = codec::decode_surface_mesh(bad);
        CHECK(!dec.ok, "1-bit corruption cleanly rejected by CRC-32");
    }

    // Randomized stress test: 12 CSG carved solids + hollow shells + random vertex shuffles!
    {
        std::mt19937 rng(424242);
        const ddg::SurfaceMesh base_box = make_box(1.6, 1.6, 1.6);
        for (int trial = 0; trial < 8; ++trial) {
            const double ox = -0.5 + 0.14 * static_cast<double>(trial);
            const double oy = (trial % 2 == 0) ? 0.32 : -0.28;
            ddg::SurfaceMesh cutter = make_icosphere(0.75, 2, ox);
            for (auto& v : cutter.vertices) v.y += oy;
            const geom::GridTransform xf =
                geom::GridTransform::from_point_sets({&base_box.vertices, &cutter.vertices}, 0.85);
            const mesh::TriMesh qb =
                geom::quantize_mesh(base_box.vertices, base_box.triangles, xf).mesh;
            const mesh::TriMesh qc =
                geom::quantize_mesh(cutter.vertices, cutter.triangles, xf).mesh;
            csg::AutoBoolOptions bopt;
            bopt.threads = 1;
            const csg::BoolOp op =
                (trial % 3 == 0)
                    ? csg::BoolOp::Difference
                    : ((trial % 3 == 1) ? csg::BoolOp::Union : csg::BoolOp::Intersection);
            const csg::SoupMesh cs = csg::boolean_mesh_auto(qb, qc, op, false, false, bopt);
            ddg::SurfaceMesh sm;
            sm.vertices.resize(cs.vertices.size());
            for (std::size_t i = 0; i < cs.vertices.size(); ++i)
                sm.vertices[i] = geom::dequantize(cs.vertices[i], xf);
            sm.triangles = cs.triangles;

            // Randomly permute triangle order to stress arbitrary seed triangles & pinch merges!
            std::shuffle(sm.triangles.begin(), sm.triangles.end(), rng);

            const ddg::SurfaceTopology tin = ddg::build_topology(sm);
            const auto enc = codec::encode_surface_mesh(sm);
            const auto dec = codec::decode_surface_mesh(enc.bytes);
            CHECK(enc.stats.ok && dec.ok, "Random CSG Edgebreaker roundtrip ok");
            CHECK(dec.mesh.vertices.size() == sm.vertices.size() &&
                      dec.mesh.triangles.size() == sm.triangles.size(),
                  "Random CSG V/F match");
            const ddg::SurfaceTopology tout = ddg::build_topology(dec.mesh);
            CHECK(tout.is_edge_manifold == tin.is_edge_manifold &&
                      tout.is_closed == tin.is_closed &&
                      tout.euler_characteristic == tin.euler_characteristic,
                  "Random CSG topology invariant preserved");
        }
        // Hollow shell (2 nested components: outer + inner cavity, chi = 4)
        const ddg::SurfaceMesh sh = cad::shell_solid_exact(make_box(1.7, 1.7, 1.7), 0.25);
        verify_surface_roundtrip("CAD Hollow Shell (chi=4)", sh, 16, true, 4);
    }
}

void test_mesh_io() {
    std::printf("[I/O] OBJ / STL / PLY / glTF 2.0 GLB:\n");
    const ddg::SurfaceMesh tor = make_torus(1.0, 0.35, 24, 14);
    std::vector<std::array<float, 3>> cols(tor.vertices.size(), {0.25f, 0.75f, 0.95f});

    // 1. OBJ roundtrip + quad & negative-index parsing
    {
        const std::string obj = io::write_obj_string(tor);
        const auto r = io::read_obj_string(obj);
        CHECK(r.ok && r.mesh.vertices.size() == tor.vertices.size() &&
                  r.mesh.triangles.size() == tor.triangles.size(),
              "OBJ roundtrip");

        const std::string quad_obj =
            "v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\n"
            "f -4/1/1 -3/2/1 -2/3/1 -1/4/1\n";
        const auto rq = io::read_obj_string(quad_obj);
        CHECK(rq.ok && rq.mesh.vertices.size() == 4 && rq.mesh.triangles.size() == 2,
              "OBJ quad fan triangulation & negative indices");
    }

    // 2. Binary & ASCII STL roundtrip with automatic vertex welding -> preserves MF=1, chi=0!
    {
        const auto stl_bin = io::write_stl_binary(tor);
        CHECK(stl_bin.size() == 84u + 50u * tor.triangles.size(), "Binary STL exact byte size");
        const auto rb = io::read_stl_bytes(stl_bin.data(), stl_bin.size(), true);
        CHECK(rb.ok && rb.format == "stl_bin" && rb.mesh.triangles.size() == tor.triangles.size() &&
                  rb.mesh.vertices.size() == tor.vertices.size(),
              "Binary STL roundtrip + exact vertex welding");
        const ddg::SurfaceTopology tb = ddg::build_topology(rb.mesh);
        CHECK(tb.is_edge_manifold && tb.is_closed && tb.euler_characteristic == 0,
              "Binary STL welded torus preserves MF=1, chi=0");

        const std::string stl_asc = io::write_stl_ascii(tor);
        const auto ra = io::read_stl_bytes(reinterpret_cast<const std::uint8_t*>(stl_asc.data()),
                                           stl_asc.size(), true);
        CHECK(ra.ok && ra.format == "stl_ascii" && ra.mesh.triangles.size() == tor.triangles.size(),
              "ASCII STL roundtrip");
    }

    // 3. Binary & ASCII PLY roundtrip (with RGB vertex colors)
    {
        const auto ply_bin = io::write_ply_binary(tor, cols);
        const auto rb = io::read_ply_bytes(ply_bin.data(), ply_bin.size());
        CHECK(rb.ok && rb.format == "ply_bin" && rb.mesh.vertices.size() == tor.vertices.size() &&
                  rb.mesh.triangles.size() == tor.triangles.size() &&
                  rb.vertex_colors.size() == tor.vertices.size(),
              "Binary PLY + RGB colors roundtrip");

        const std::string ply_asc = io::write_ply_ascii(tor);
        const auto ra = io::read_ply_bytes(reinterpret_cast<const std::uint8_t*>(ply_asc.data()),
                                           ply_asc.size());
        CHECK(ra.ok && ra.format == "ply_ascii" && ra.mesh.vertices.size() == tor.vertices.size() &&
                  ra.mesh.triangles.size() == tor.triangles.size(),
              "ASCII PLY roundtrip");

        // Stanford 3D Scanning Repository style `binary_big_endian 1.0` PLY (with confidence &
        // intensity)
        std::string hdr =
            "ply\nformat binary_big_endian 1.0\n"
            "element vertex 4\nproperty float x\nproperty float y\nproperty float z\n"
            "property float confidence\nproperty float intensity\n"
            "element face 4\nproperty list uchar int vertex_indices\nend_header\n";
        std::vector<std::uint8_t> be(hdr.begin(), hdr.end());
        auto push_f32_be = [&](float v) {
            std::uint32_t b = 0;
            std::memcpy(&b, &v, 4);
            be.push_back(static_cast<std::uint8_t>((b >> 24u) & 0xFFu));
            be.push_back(static_cast<std::uint8_t>((b >> 16u) & 0xFFu));
            be.push_back(static_cast<std::uint8_t>((b >> 8u) & 0xFFu));
            be.push_back(static_cast<std::uint8_t>(b & 0xFFu));
        };
        auto push_u32_be = [&](std::uint32_t b) {
            be.push_back(static_cast<std::uint8_t>((b >> 24u) & 0xFFu));
            be.push_back(static_cast<std::uint8_t>((b >> 16u) & 0xFFu));
            be.push_back(static_cast<std::uint8_t>((b >> 8u) & 0xFFu));
            be.push_back(static_cast<std::uint8_t>(b & 0xFFu));
        };
        const float pts[4][3] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        for (int i = 0; i < 4; ++i) {
            push_f32_be(pts[i][0]);
            push_f32_be(pts[i][1]);
            push_f32_be(pts[i][2]);
            push_f32_be(1.0f);
            push_f32_be(0.5f);
        }
        const std::uint32_t faces[4][3] = {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {2, 0, 3}};
        for (int i = 0; i < 4; ++i) {
            be.push_back(3u);
            push_u32_be(faces[i][0]);
            push_u32_be(faces[i][1]);
            push_u32_be(faces[i][2]);
        }
        const auto rbe = io::read_ply_bytes(be.data(), be.size());
        CHECK(rbe.ok && rbe.format == "ply_bin_be" && rbe.mesh.vertices.size() == 4 &&
                  rbe.mesh.triangles.size() == 4,
              "Stanford binary_big_endian PLY read ok");
        const ddg::SurfaceTopology tbe = ddg::build_topology(rbe.mesh);
        CHECK(tbe.is_edge_manifold && tbe.is_closed && tbe.euler_characteristic == 2,
              "Stanford BE PLY tetrahedron MF=1 chi=2");
    }

    // 4. glTF 2.0 Binary (.glb) roundtrip
    {
        const auto glb = io::write_glb(tor, cols);
        CHECK(glb.size() > 128 && (glb.size() % 4u) == 0, "GLB 4-byte aligned");
        const auto rg = io::read_glb(glb.data(), glb.size());
        CHECK(rg.ok && rg.format == "glb" && rg.mesh.vertices.size() == tor.vertices.size() &&
                  rg.mesh.triangles.size() == tor.triangles.size(),
              "GLB roundtrip");
        const ddg::SurfaceTopology tg = ddg::build_topology(rg.mesh);
        CHECK(tg.is_edge_manifold && tg.is_closed && tg.euler_characteristic == 0,
              "GLB torus preserves MF=1, chi=0");

        // Auto-detect loader across all 4 formats
        const auto auto_g = io::read_mesh_bytes(glb.data(), glb.size());
        CHECK(auto_g.ok && auto_g.format == "glb", "Auto-detect GLB");
        std::printf("  Torus 24x14 sizes: GLB=%zu B, PLY=%zu B, STL=%zu B, OBJ=%zu B\n", glb.size(),
                    io::write_ply_binary(tor).size(), io::write_stl_binary(tor).size(),
                    io::write_obj_string(tor).size());
    }
}

}  // namespace

int main() {
    test_rans_and_residuals();
    test_mesh_codec();
    test_mesh_io();
    if (g_fails == 0) {
        std::printf("ALL PHASE 13 CODEC & I/O TESTS PASSED!\n");
        return 0;
    }
    std::fprintf(stderr, "PHASE 13 TESTS FAILED: %d failure(s)\n", g_fails);
    return 1;
}
