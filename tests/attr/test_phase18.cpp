// Krisite Phase 18 Tests — End-to-End Mesh Attributes, Attributed CSG/Clip/QEM,
// KRS v2 Attributed Compression & Attributed OBJ/GLB I/O.
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "krisite/attr/mesh_attributes.hpp"
#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/io/mesh_io.hpp"

using namespace krisite;

static int g_pass = 0;
static int g_fail = 0;

#define CHECK(cond, msg)                                          \
    do {                                                          \
        if (cond) {                                               \
            ++g_pass;                                             \
        } else {                                                  \
            ++g_fail;                                             \
            std::printf("FAIL [line %d]: %s\n", __LINE__, (msg)); \
        }                                                         \
    } while (0)

static ddg::SurfaceMesh make_box(double cx, double cy, double cz, double hx, double hy, double hz) {
    ddg::SurfaceMesh m;
    m.vertices = {
        {cx - hx, cy - hy, cz - hz}, {cx + hx, cy - hy, cz - hz}, {cx + hx, cy + hy, cz - hz},
        {cx - hx, cy + hy, cz - hz}, {cx - hx, cy - hy, cz + hz}, {cx + hx, cy - hy, cz + hz},
        {cx + hx, cy + hy, cz + hz}, {cx - hx, cy + hy, cz + hz},
    };
    m.triangles = {
        {0, 2, 1}, {0, 3, 2},  // -Z
        {4, 5, 6}, {4, 6, 7},  // +Z
        {0, 1, 5}, {0, 5, 4},  // -Y
        {2, 3, 7}, {2, 7, 6},  // +Y
        {1, 2, 6}, {1, 6, 5},  // +X
        {3, 0, 4}, {3, 4, 7},  // -X
    };
    return m;
}

static ddg::SurfaceMesh make_icosphere(double cx, double cy, double cz, double r, int subdiv) {
    const double t = (1.0 + std::sqrt(5.0)) * 0.5;
    ddg::SurfaceMesh m;
    auto add_v = [&](double x, double y, double z) {
        const double l = std::sqrt(x * x + y * y + z * z);
        m.vertices.push_back({x / l, y / l, z / l});
    };
    add_v(-1, t, 0);
    add_v(1, t, 0);
    add_v(-1, -t, 0);
    add_v(1, -t, 0);
    add_v(0, -1, t);
    add_v(0, 1, t);
    add_v(0, -1, -t);
    add_v(0, 1, -t);
    add_v(t, 0, -1);
    add_v(t, 0, 1);
    add_v(-t, 0, -1);
    add_v(-t, 0, 1);
    m.triangles = {{0, 11, 5}, {0, 5, 1},  {0, 1, 7},   {0, 7, 10}, {0, 10, 11},
                   {1, 5, 9},  {5, 11, 4}, {11, 10, 2}, {10, 7, 6}, {7, 1, 8},
                   {3, 9, 4},  {3, 4, 2},  {3, 2, 6},   {3, 6, 8},  {3, 8, 9},
                   {4, 9, 5},  {2, 4, 11}, {6, 2, 10},  {8, 6, 7},  {9, 8, 1}};
    for (int s = 0; s < subdiv; ++s) {
        std::unordered_map<std::uint64_t, std::uint32_t> mid;
        auto get_mid = [&](std::uint32_t a, std::uint32_t b) -> std::uint32_t {
            const std::uint64_t key = (static_cast<std::uint64_t>(std::min(a, b)) << 32) |
                                      static_cast<std::uint64_t>(std::max(a, b));
            auto it = mid.find(key);
            if (it != mid.end()) return it->second;
            const auto p = ddg::v_normalize_safe(ddg::v_add(m.vertices[a], m.vertices[b]));
            const auto id = static_cast<std::uint32_t>(m.vertices.size());
            m.vertices.push_back(p);
            mid.emplace(key, id);
            return id;
        };
        std::vector<mesh::Tri> nt;
        nt.reserve(m.triangles.size() * 4);
        for (const auto& tr : m.triangles) {
            const std::uint32_t a = get_mid(tr[0], tr[1]);
            const std::uint32_t b = get_mid(tr[1], tr[2]);
            const std::uint32_t c = get_mid(tr[2], tr[0]);
            nt.push_back({tr[0], a, c});
            nt.push_back({tr[1], b, a});
            nt.push_back({tr[2], c, b});
            nt.push_back({a, b, c});
        }
        m.triangles = std::move(nt);
    }
    for (auto& p : m.vertices) {
        p.x = cx + p.x * r;
        p.y = cy + p.y * r;
        p.z = cz + p.z * r;
    }
    return m;
}

static double surface_volume(const ddg::SurfaceMesh& m) {
    double s6 = 0.0;
    for (const auto& t : m.triangles) {
        s6 += ddg::v_dot(m.vertices[t[0]], ddg::v_cross(m.vertices[t[1]], m.vertices[t[2]]));
    }
    return s6 / 6.0;
}

static bool is_closed_manifold(const ddg::SurfaceMesh& m) {
    if (m.triangles.empty()) return false;
    std::unordered_map<std::uint64_t, int> dir;
    for (const auto& t : m.triangles) {
        for (int k = 0; k < 3; ++k) {
            const std::uint64_t e = (static_cast<std::uint64_t>(t[k]) << 32) | t[(k + 1) % 3];
            dir[e]++;
        }
    }
    for (const auto& [e, cnt] : dir) {
        if (cnt != 1) return false;
        const std::uint64_t rev = ((e & 0xFFFFFFFFULL) << 32) | (e >> 32);
        auto it = dir.find(rev);
        if (it == dir.end() || it->second != 1) return false;
    }
    return true;
}

static attr::AttributedMesh make_attributed_box(double cx, double cy, double cz, double h,
                                                std::uint32_t mat_id, attr::Vec4f color,
                                                float temp) {
    attr::AttributedMesh am;
    am.surface = make_box(cx, cy, cz, h, h, h);
    am.set_uniform_material(mat_id);
    am.compute_crease_normals(45.0);
    const std::size_t nf = am.num_triangles();
    am.corner_uvs.resize(nf);
    am.corner_colors.assign(nf, {color, color, color});
    attr::ScalarChannel ch;
    ch.name = "temperature";
    ch.corner_values.assign(nf, {temp, temp, temp});
    for (std::size_t f = 0; f < nf; ++f) {
        const auto& t = am.surface.triangles[f];
        const auto fn = attr::detail::face_normal_d(
            am.surface.vertices[t[0]], am.surface.vertices[t[1]], am.surface.vertices[t[2]]);
        for (int k = 0; k < 3; ++k) {
            const auto& p = am.surface.vertices[t[static_cast<std::size_t>(k)]];
            // Per-face box-mapped UVs with genuine UV seams across box edges!
            float u = 0.0f, v = 0.0f;
            if (std::abs(fn.z) > 0.5) {
                u = static_cast<float>((p.x - (cx - h)) / (2.0 * h));
                v = static_cast<float>((p.y - (cy - h)) / (2.0 * h));
            } else if (std::abs(fn.y) > 0.5) {
                u = static_cast<float>((p.x - (cx - h)) / (2.0 * h));
                v = static_cast<float>((p.z - (cz - h)) / (2.0 * h));
            } else {
                u = static_cast<float>((p.y - (cy - h)) / (2.0 * h));
                v = static_cast<float>((p.z - (cz - h)) / (2.0 * h));
            }
            am.corner_uvs[f][static_cast<std::size_t>(k)] = {u, v};
        }
    }
    am.scalar_channels.push_back(std::move(ch));
    return am;
}

static attr::AttributedMesh make_attributed_sphere(double cx, double cy, double cz, double r,
                                                   int subdiv, std::uint32_t mat_id,
                                                   attr::Vec4f color, float temp) {
    attr::AttributedMesh am;
    am.surface = make_icosphere(cx, cy, cz, r, subdiv);
    am.set_uniform_material(mat_id);
    am.compute_crease_normals(60.0);
    const std::size_t nf = am.num_triangles();
    am.corner_uvs.resize(nf);
    am.corner_colors.assign(nf, {color, color, color});
    attr::ScalarChannel ch;
    ch.name = "temperature";
    ch.corner_values.assign(nf, {temp, temp, temp});
    for (std::size_t f = 0; f < nf; ++f) {
        const auto& t = am.surface.triangles[f];
        for (int k = 0; k < 3; ++k) {
            const auto& p = am.surface.vertices[t[static_cast<std::size_t>(k)]];
            const double dx = (p.x - cx) / r, dy = (p.y - cy) / r, dz = (p.z - cz) / r;
            const float u = static_cast<float>(0.5 + std::atan2(dy, dx) / (2.0 * 3.14159265358979));
            const float v =
                static_cast<float>(0.5 + std::asin(std::clamp(dz, -1.0, 1.0)) / 3.14159265358979);
            am.corner_uvs[f][static_cast<std::size_t>(k)] = {u, v};
        }
    }
    am.scalar_channels.push_back(std::move(ch));
    return am;
}

int main() {
    // ------------------------------------------------------------------------
    // 1. Crease Normals (Sharp 90 deg cube vs smooth sphere)
    // ------------------------------------------------------------------------
    {
        auto box = make_attributed_box(0, 0, 0, 1.0, 1, {1, 0, 0, 1}, 100.0f);
        CHECK(box.has_normals(), "box has crease normals");
        bool sharp_ok = true;
        for (std::size_t f = 0; f < box.num_triangles(); ++f) {
            const auto& t = box.surface.triangles[f];
            const auto fn = attr::detail::face_normal_d(
                box.surface.vertices[t[0]], box.surface.vertices[t[1]], box.surface.vertices[t[2]]);
            for (int k = 0; k < 3; ++k) {
                const auto& cn = box.corner_normals[f][static_cast<std::size_t>(k)];
                const double d = cn[0] * fn.x + cn[1] * fn.y + cn[2] * fn.z;
                if (d < 0.999) sharp_ok = false;
            }
        }
        CHECK(sharp_ok, "cube 90-deg crease normals stay strictly orthogonal to each face");
    }

    // ------------------------------------------------------------------------
    // 2. Attributed Exact CSG Difference (Box \ Sphere) & Multi-Step Chain
    // ------------------------------------------------------------------------
    {
        auto box = make_attributed_box(0, 0, 0, 1.0, 10, {1.0f, 0.2f, 0.1f, 1.0f}, 100.0f);
        auto sph =
            make_attributed_sphere(0.6, 0.6, 0.6, 0.75, 2, 20, {0.1f, 0.4f, 1.0f, 1.0f}, 20.0f);

        auto diff = attr::boolean_attributed(box, sph, csg::BoolOp::Difference);
        CHECK(is_closed_manifold(diff.surface), "attributed CSG difference is closed 2-manifold");
        const double vol = surface_volume(diff.surface);
        CHECK(vol > 6.8 && vol < 7.1, "attributed CSG difference volume matches box minus sphere");
        CHECK(diff.has_materials() && diff.has_uvs() && diff.has_normals() && diff.has_colors(),
              "attributed CSG preserves all attribute channels");
        CHECK(diff.scalar_channels.size() == 1 && diff.scalar_channels[0].name == "temperature",
              "attributed CSG preserves custom scalar channel");

        std::size_t cnt_box = 0, cnt_sph = 0;
        double max_top_uv_err = 0.0;
        double min_nrm_dot = 1.0;
        bool temp_ok = true;
        for (std::size_t f = 0; f < diff.num_triangles(); ++f) {
            const auto& t = diff.surface.triangles[f];
            const auto fn = attr::detail::face_normal_d(diff.surface.vertices[t[0]],
                                                        diff.surface.vertices[t[1]],
                                                        diff.surface.vertices[t[2]]);
            if (diff.material_ids[f] == 10) {
                ++cnt_box;
                if (fn.z > 0.99) {
                    for (int k = 0; k < 3; ++k) {
                        const auto& p = diff.surface.vertices[t[static_cast<std::size_t>(k)]];
                        const auto& uv = diff.corner_uvs[f][static_cast<std::size_t>(k)];
                        const double eu = std::abs(uv[0] - (p.x + 1.0) * 0.5);
                        const double ev = std::abs(uv[1] - (p.y + 1.0) * 0.5);
                        max_top_uv_err = std::max({max_top_uv_err, eu, ev});
                    }
                }
                if (std::abs(diff.scalar_channels[0].corner_values[f][0] - 100.0f) > 1e-2f) {
                    temp_ok = false;
                }
            } else if (diff.material_ids[f] == 20) {
                ++cnt_sph;
                if (std::abs(diff.scalar_channels[0].corner_values[f][0] - 20.0f) > 1e-2f) {
                    temp_ok = false;
                }
            }
            const auto cvec =
                ddg::v_cross(ddg::v_sub(diff.surface.vertices[t[1]], diff.surface.vertices[t[0]]),
                             ddg::v_sub(diff.surface.vertices[t[2]], diff.surface.vertices[t[0]]));
            if (ddg::v_norm(cvec) > 1e-10) {
                for (int k = 0; k < 3; ++k) {
                    const auto& cn = diff.corner_normals[f][static_cast<std::size_t>(k)];
                    const double dot = cn[0] * fn.x + cn[1] * fn.y + cn[2] * fn.z;
                    min_nrm_dot = std::min(min_nrm_dot, dot);
                }
            }
        }
        CHECK(cnt_box > 0 && cnt_sph > 0, "both Box(mat=10) and Sphere(mat=20) faces preserved");
        CHECK(max_top_uv_err < 1e-4, "barycentric UV transfer on cut box face exact (<1e-4)");
        CHECK(min_nrm_dot > 0.75, "cavity normals flipped outward consistently with winding");
        CHECK(temp_ok, "custom scalar channel values preserved accurately per source");

        // Multi-step chain: (Box1 U Box2) \ Sphere
        auto box2 = make_attributed_box(-0.7, 0, 0, 0.7, 30, {0.2f, 0.9f, 0.2f, 1.0f}, 55.0f);
        auto u12 = attr::boolean_attributed(box, box2, csg::BoolOp::Union);
        auto chain = attr::boolean_attributed(u12, sph, csg::BoolOp::Difference);
        CHECK(is_closed_manifold(chain.surface), "3-material chained CSG is closed 2-manifold");
        bool has10 = false, has20 = false, has30 = false;
        for (std::uint32_t mid : chain.material_ids) {
            if (mid == 10) has10 = true;
            if (mid == 20) has20 = true;
            if (mid == 30) has30 = true;
        }
        CHECK(has10 && has20 && has30, "chained CSG preserves all 3 material IDs");
        std::printf("[AttrCSG] Box\\Sph F=%zu vol=%.4f uv_err=%.2e min_ndot=%.3f mats=%zu/%zu OK\n",
                    diff.num_triangles(), vol, max_top_uv_err, min_nrm_dot, cnt_box, cnt_sph);
    }

    // ------------------------------------------------------------------------
    // 3. Attributed Exact Plane Clip
    // ------------------------------------------------------------------------
    {
        auto box = make_attributed_box(0, 0, 0, 1.0, 7, {0.8f, 0.5f, 0.2f, 1.0f}, 42.0f);
        auto clipped = attr::clip_attributed(box, {1.0, 1.0, 0.0}, 0.0, true, 99);
        CHECK(is_closed_manifold(clipped.surface), "attributed plane clip is closed 2-manifold");
        const double vol = surface_volume(clipped.surface);
        CHECK(std::abs(vol - 4.0) < 1e-3, "diagonal clip of 2x2x2 cube has exact volume 4.0");
        std::size_t orig_cnt = 0, cap_cnt = 0;
        for (std::uint32_t mid : clipped.material_ids) {
            if (mid == 7) ++orig_cnt;
            if (mid == 99) ++cap_cnt;
        }
        CHECK(orig_cnt > 0 && cap_cnt > 0, "plane clip assigns cap material 99 and preserves 7");
    }

    // ------------------------------------------------------------------------
    // 4. Attribute-Preserving Certified QEM Simplification
    // ------------------------------------------------------------------------
    {
        auto sph = make_attributed_sphere(0, 0, 0, 1.0, 3, 1, {0.3f, 0.7f, 0.9f, 1.0f}, 77.0f);
        // Split sphere into 2 materials (top hemisphere = 1, bottom = 2)
        for (std::size_t f = 0; f < sph.num_triangles(); ++f) {
            const auto& t = sph.surface.triangles[f];
            const double cz = (sph.surface.vertices[t[0]].z + sph.surface.vertices[t[1]].z +
                               sph.surface.vertices[t[2]].z) /
                              3.0;
            sph.material_ids[f] = (cz >= 0.0) ? 1u : 2u;
        }
        auto qres = attr::simplify_attributed_qem(sph, 320);
        CHECK(is_closed_manifold(qres.mesh.surface), "attributed QEM output is closed 2-manifold");
        CHECK(qres.mesh.num_triangles() <= 340 && qres.mesh.num_triangles() >= 250,
              "attributed QEM reached target triangle count");
        std::size_t m1 = 0, m2 = 0;
        double min_dot = 1.0;
        for (std::size_t f = 0; f < qres.mesh.num_triangles(); ++f) {
            if (qres.mesh.material_ids[f] == 1) ++m1;
            if (qres.mesh.material_ids[f] == 2) ++m2;
            const auto& t = qres.mesh.surface.triangles[f];
            const auto fn = attr::detail::face_normal_d(qres.mesh.surface.vertices[t[0]],
                                                        qres.mesh.surface.vertices[t[1]],
                                                        qres.mesh.surface.vertices[t[2]]);
            for (int k = 0; k < 3; ++k) {
                const auto& cn = qres.mesh.corner_normals[f][static_cast<std::size_t>(k)];
                min_dot = std::min(min_dot, cn[0] * fn.x + cn[1] * fn.y + cn[2] * fn.z);
            }
        }
        CHECK(m1 > 100 && m2 > 100, "attributed QEM preserved both hemisphere materials");
        CHECK(min_dot > 0.85, "attributed QEM transferred coherent smooth normals");
        std::printf("[AttrQEM] %zu -> %zu tris (MF=1, m1=%zu m2=%zu, min_ndot=%.3f) OK\n",
                    sph.num_triangles(), qres.mesh.num_triangles(), m1, m2, min_dot);
    }

    // ------------------------------------------------------------------------
    // 5. KRS v2 Attributed Compression Codec & KRS v1 Backward Compatibility
    // ------------------------------------------------------------------------
    {
        // Geometry-only stays KRS v1
        attr::AttributedMesh plain;
        plain.surface = make_icosphere(0, 0, 0, 1.0, 2);
        auto enc_v1 = attr::encode_attributed_krs(plain);
        CHECK(enc_v1.stats.ok && !enc_v1.stats.is_v2_attributed,
              "geometry-only AttributedMesh emits standard KRS v1");
        auto dec_v1 = attr::decode_attributed_krs(enc_v1.bytes);
        CHECK(dec_v1.ok && !dec_v1.stats.is_v2_attributed &&
                  dec_v1.mesh.num_triangles() == plain.num_triangles(),
              "decode_attributed_krs seamlessly reads KRS v1");

        // Full attributed sphere (1,280 tris, Edgebreaker reorders triangles & vertices!)
        auto sph = make_attributed_sphere(0, 0, 0, 1.0, 3, 1, {0.2f, 0.8f, 0.5f, 1.0f}, 0.0f);
        for (std::size_t f = 0; f < sph.num_triangles(); ++f) {
            const auto& t = sph.surface.triangles[f];
            const double cz = (sph.surface.vertices[t[0]].z + sph.surface.vertices[t[1]].z +
                               sph.surface.vertices[t[2]].z) /
                              3.0;
            sph.material_ids[f] = (cz >= 0.0) ? 5u : 12u;
            for (int k = 0; k < 3; ++k) {
                const auto& p = sph.surface.vertices[t[static_cast<std::size_t>(k)]];
                sph.scalar_channels[0].corner_values[f][static_cast<std::size_t>(k)] =
                    static_cast<float>(p.x * 10.0 + p.z * 5.0);
                sph.corner_colors[f][static_cast<std::size_t>(k)] = {
                    static_cast<float>(0.5 + 0.5 * p.x), static_cast<float>(0.5 + 0.5 * p.y),
                    static_cast<float>(0.5 + 0.5 * p.z), 1.0f};
            }
        }

        // Set exact smooth radial normals on sphere so we measure pure octahedron codec error
        for (std::size_t f = 0; f < sph.num_triangles(); ++f) {
            const auto& t = sph.surface.triangles[f];
            for (int k = 0; k < 3; ++k) {
                const auto pn =
                    ddg::v_normalize_safe(sph.surface.vertices[t[static_cast<std::size_t>(k)]]);
                sph.corner_normals[f][static_cast<std::size_t>(k)] = {
                    static_cast<float>(pn.x), static_cast<float>(pn.y), static_cast<float>(pn.z)};
            }
        }
        auto enc_v2 = attr::encode_attributed_krs(sph);
        CHECK(enc_v2.stats.ok && enc_v2.stats.is_v2_attributed, "KRS v2 attributed encode ok");
        CHECK(enc_v2.stats.geom_stats.used_edgebreaker, "KRS v2 uses Edgebreaker geometry core");
        auto dec_v2 = attr::decode_attributed_krs(enc_v2.bytes);
        CHECK(dec_v2.ok && dec_v2.stats.is_v2_attributed, "KRS v2 attributed decode ok");
        CHECK(dec_v2.mesh.num_triangles() == sph.num_triangles(), "KRS v2 face count exact");
        CHECK(dec_v2.mesh.has_materials() && dec_v2.mesh.has_uvs() && dec_v2.mesh.has_normals() &&
                  dec_v2.mesh.has_colors() && dec_v2.mesh.scalar_channels.size() == 1,
              "KRS v2 restored all 5 attribute types");

        // Verify attribute fidelity per decoded face directly against analytical formulas!
        std::size_t mat_mismatch = 0;
        double max_nrm_deg = 0.0;
        double max_col_err = 0.0;
        double max_sc_err = 0.0;
        for (std::size_t f = 0; f < dec_v2.mesh.num_triangles(); ++f) {
            const auto& t = dec_v2.mesh.surface.triangles[f];
            const double cz =
                (dec_v2.mesh.surface.vertices[t[0]].z + dec_v2.mesh.surface.vertices[t[1]].z +
                 dec_v2.mesh.surface.vertices[t[2]].z) /
                3.0;
            const std::uint32_t exp_mat = (cz >= 0.0) ? 5u : 12u;
            if (dec_v2.mesh.material_ids[f] != exp_mat) ++mat_mismatch;

            for (int k = 0; k < 3; ++k) {
                const auto& p = dec_v2.mesh.surface.vertices[t[static_cast<std::size_t>(k)]];
                const auto& n = dec_v2.mesh.corner_normals[f][static_cast<std::size_t>(k)];
                const auto pn = ddg::v_normalize_safe(p);
                const double dot = std::clamp(n[0] * pn.x + n[1] * pn.y + n[2] * pn.z, -1.0, 1.0);
                max_nrm_deg = std::max(max_nrm_deg, std::acos(dot) * 180.0 / 3.14159265358979);

                const auto& col = dec_v2.mesh.corner_colors[f][static_cast<std::size_t>(k)];
                max_col_err = std::max(max_col_err, std::abs(col[0] - (0.5 + 0.5 * p.x)));

                const float sv =
                    dec_v2.mesh.scalar_channels[0].corner_values[f][static_cast<std::size_t>(k)];
                max_sc_err = std::max<double>(max_sc_err, std::abs(sv - (p.x * 10.0 + p.z * 5.0)));
            }
        }
        CHECK(mat_mismatch == 0, "KRS v2 material IDs 100% aligned after Edgebreaker reorder");
        CHECK(max_nrm_deg < 0.5, "KRS v2 octahedron corner normals accurate (<0.5 deg)");
        CHECK(max_col_err < 0.01, "KRS v2 RGBA8 corner colors accurate (<0.01)");
        CHECK(max_sc_err < 0.02, "KRS v2 named scalar channel accurate (<0.02)");

        // CRC-32 tamper detection
        auto corrupted = enc_v2.bytes;
        corrupted[corrupted.size() / 2] ^= 0x5Au;
        CHECK(!attr::decode_attributed_krs(corrupted).ok, "KRS v2 CRC-32 rejects corrupted stream");

        // Compare size vs attributed GLB & OBJ
        const auto glb_bytes = attr::write_glb_attributed(sph);
        const auto obj_text = attr::write_obj_attributed(sph);
        CHECK(enc_v2.bytes.size() < glb_bytes.size() / 4,
              "KRS v2 attributed stream >4x smaller than attributed GLB");
        std::printf(
            "[KRS v2] F=%zu total=%zu B (geom=%zu B, attr=%zu B) vs GLB=%zu B (%.1fx) "
            "nrm_err=%.2fdeg OK\n",
            sph.num_triangles(), enc_v2.bytes.size(), enc_v2.stats.geom_bytes,
            enc_v2.stats.attr_bytes, glb_bytes.size(),
            static_cast<double>(glb_bytes.size()) / static_cast<double>(enc_v2.bytes.size()),
            max_nrm_deg);

        // --------------------------------------------------------------------
        // 6. Attributed OBJ & GLB I/O Round-Trip
        // --------------------------------------------------------------------
        auto obj_dec = attr::read_obj_attributed(obj_text);
        CHECK(obj_dec.ok && obj_dec.mesh.num_triangles() == sph.num_triangles(),
              "attributed OBJ round-trip triangle count exact");
        CHECK(obj_dec.mesh.has_materials() && obj_dec.mesh.has_uvs() && obj_dec.mesh.has_normals(),
              "attributed OBJ round-trip restored materials, UVs, and normals");
        CHECK(obj_dec.mesh.material_ids == sph.material_ids,
              "attributed OBJ round-trip materials 100% exact");

        auto glb_geom = io::read_glb(glb_bytes.data(), glb_bytes.size());
        CHECK(glb_geom.ok && glb_geom.mesh.triangles.size() == sph.num_triangles(),
              "attributed GLB readable by standard glTF 2.0 loader");
    }

    std::printf("Phase 18 checks: %d passed, %d failed\n", g_pass, g_fail);
    return (g_fail == 0) ? 0 : 1;
}
