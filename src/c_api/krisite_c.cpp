// Krisite — C ABI 実装（Phase 0-20 / v0.6.5）
#include "krisite/krisite_c.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <memory>
#include <string>
#include <vector>

#include "krisite/csg/postprocess.hpp"
#include "krisite/krisite.hpp"

struct krisite_mesh {
    std::vector<krisite::geom::Vec3d> world_vertices;
    std::vector<krisite::mesh::Tri> triangles;
    krisite::geom::GridTransform xform;
    krisite::mesh::TriMesh grid_mesh;
    bool has_grid = false;
    std::unique_ptr<krisite::gwn::MeshGwn> gwn_acc;
    std::unique_ptr<krisite::sdf::ExactSdf> sdf_acc;
    std::unique_ptr<krisite::ddg::HeatGeodesics> heat_acc;

    void ensure_grid() {
        if (has_grid) return;
        xform = krisite::geom::GridTransform::from_points(world_vertices, 0.9);
        const auto qm = krisite::geom::quantize_mesh(world_vertices, triangles, xform);
        grid_mesh = qm.mesh;
        has_grid = true;
    }

    krisite::ddg::SurfaceMesh to_surface() const {
        krisite::ddg::SurfaceMesh s;
        s.vertices = world_vertices;
        s.triangles = triangles;
        return s;
    }

    static std::unique_ptr<krisite_mesh> from_surface(krisite::ddg::SurfaceMesh s) {
        auto out = std::make_unique<krisite_mesh>();
        out->world_vertices = std::move(s.vertices);
        out->triangles = std::move(s.triangles);
        return out;
    }
};

namespace {

thread_local std::string g_last_error;

void set_error(const char* msg) {
    g_last_error = (msg != nullptr) ? msg : "";
}

void clear_error() {
    g_last_error.clear();
}

std::string lowercase_ext(const char* path) {
    if (path == nullptr) return "";
    std::string s(path);
    const auto dot = s.find_last_of('.');
    if (dot == std::string::npos) return "";
    std::string ext = s.substr(dot + 1);
    for (char& c : ext) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return ext;
}

krisite::csg::BoolOp map_op(krisite_bool_op_t op) noexcept {
    switch (op) {
        case KRISITE_OP_UNION:
            return krisite::csg::BoolOp::Union;
        case KRISITE_OP_INTERSECTION:
            return krisite::csg::BoolOp::Intersection;
        case KRISITE_OP_DIFFERENCE:
            return krisite::csg::BoolOp::Difference;
    }
    return krisite::csg::BoolOp::Union;
}

krisite::geom::PlaneD plane_from_world_point_normal(const krisite::geom::GridTransform& xf,
                                                    double px, double py, double pz, double nx,
                                                    double ny, double nz) noexcept {
    using namespace krisite::geom;
    const double nlen = std::sqrt(nx * nx + ny * ny + nz * nz);
    if (!(nlen > 0.0) || !std::isfinite(nlen)) return {};
    const double ux = nx / nlen, uy = ny / nlen, uz = nz / nlen;

    // 軸平行平面なら直接厳密構成（誤差ゼロ）
    const double eps = 1e-12;
    if (std::abs(uy) < eps && std::abs(uz) < eps) {
        const IPoint q = quantize({px, py, pz}, xf);
        PlaneD pl = plane_axis_aligned(Axis::X, q.x);
        if (ux < 0.0) {
            pl.a = krisite::arith::neg(pl.a);
            pl.d = krisite::arith::neg(pl.d);
        }
        return pl;
    }
    if (std::abs(ux) < eps && std::abs(uz) < eps) {
        const IPoint q = quantize({px, py, pz}, xf);
        PlaneD pl = plane_axis_aligned(Axis::Y, q.y);
        if (uy < 0.0) {
            pl.b = krisite::arith::neg(pl.b);
            pl.d = krisite::arith::neg(pl.d);
        }
        return pl;
    }
    if (std::abs(ux) < eps && std::abs(uy) < eps) {
        const IPoint q = quantize({px, py, pz}, xf);
        PlaneD pl = plane_axis_aligned(Axis::Z, q.z);
        if (uz < 0.0) {
            pl.c = krisite::arith::neg(pl.c);
            pl.d = krisite::arith::neg(pl.d);
        }
        return pl;
    }

    // 一般斜交平面: 法線に直交する 2 接線ベクトルを張って 3 点を整数格子へ量子化
    double ax = 1.0, ay = 0.0, az = 0.0;
    if (std::abs(ux) > 0.9) {
        ax = 0.0;
        ay = 1.0;
    }
    double t1x = uy * az - uz * ay;
    double t1y = uz * ax - ux * az;
    double t1z = ux * ay - uy * ax;
    const double t1l = std::sqrt(t1x * t1x + t1y * t1y + t1z * t1z);
    t1x /= t1l;
    t1y /= t1l;
    t1z /= t1l;
    const double t2x = uy * t1z - uz * t1y;
    const double t2y = uz * t1x - ux * t1z;
    const double t2z = ux * t1y - uy * t1x;

    const double span = xf.scale * static_cast<double>(krisite::kCoordMax / 4);
    const IPoint p0 = quantize({px, py, pz}, xf);
    const IPoint p1 = quantize({px + span * t1x, py + span * t1y, pz + span * t1z}, xf);
    const IPoint p2 = quantize({px + span * t2x, py + span * t2y, pz + span * t2z}, xf);
    return plane_from_triangle(p0, p1, p2);
}

}  // namespace

extern "C" {

KRISITE_C_API const char* krisite_version(void) {
    return "0.6.5";
}

KRISITE_C_API int krisite_coord_bits(void) {
    return static_cast<int>(krisite::kCoordBits);
}

KRISITE_C_API int krisite_gpu_available(void) {
    return krisite::gpu::available() ? 1 : 0;
}

KRISITE_C_API const char* krisite_last_error(void) {
    return g_last_error.c_str();
}

KRISITE_C_API void krisite_free_bytes(uint8_t* data) {
    std::free(data);
}

KRISITE_C_API krisite_bool_options_t krisite_bool_options_default(void) {
    krisite_bool_options_t o{};
    o.threads = 0;
    o.use_gpu = 0;
    o.merge_coplanar = 0;
    return o;
}

KRISITE_C_API krisite_mesh_t* krisite_mesh_create_double(const double* vertices_xyz,
                                                         size_t vertex_count,
                                                         const uint32_t* triangles_ijk,
                                                         size_t triangle_count) {
    clear_error();
    try {
        if ((vertex_count > 0 && vertices_xyz == nullptr) ||
            (triangle_count > 0 && triangles_ijk == nullptr)) {
            set_error("krisite_mesh_create_double: null input pointer");
            return nullptr;
        }
        auto m = std::make_unique<krisite_mesh>();
        m->world_vertices.resize(vertex_count);
        for (size_t i = 0; i < vertex_count; ++i) {
            m->world_vertices[i] = {vertices_xyz[3 * i + 0], vertices_xyz[3 * i + 1],
                                    vertices_xyz[3 * i + 2]};
        }
        m->triangles.resize(triangle_count);
        for (size_t i = 0; i < triangle_count; ++i) {
            const uint32_t a = triangles_ijk[3 * i + 0];
            const uint32_t b = triangles_ijk[3 * i + 1];
            const uint32_t c = triangles_ijk[3 * i + 2];
            if (a >= vertex_count || b >= vertex_count || c >= vertex_count) {
                set_error("krisite_mesh_create_double: triangle vertex index out of range");
                return nullptr;
            }
            m->triangles[i] = {a, b, c};
        }
        return m.release();
    } catch (const std::exception& e) {
        set_error(e.what());
        return nullptr;
    } catch (...) {
        set_error("krisite_mesh_create_double: unknown exception");
        return nullptr;
    }
}

KRISITE_C_API void krisite_mesh_destroy(krisite_mesh_t* mesh) {
    delete mesh;
}

KRISITE_C_API size_t krisite_mesh_vertex_count(const krisite_mesh_t* mesh) {
    return (mesh != nullptr) ? mesh->world_vertices.size() : 0;
}

KRISITE_C_API size_t krisite_mesh_triangle_count(const krisite_mesh_t* mesh) {
    return (mesh != nullptr) ? mesh->triangles.size() : 0;
}

KRISITE_C_API int krisite_mesh_copy_vertices_double(const krisite_mesh_t* mesh, double* out_xyz,
                                                    size_t max_vertices) {
    clear_error();
    if (mesh == nullptr || (mesh->world_vertices.size() > 0 && out_xyz == nullptr) ||
        max_vertices < mesh->world_vertices.size()) {
        set_error("krisite_mesh_copy_vertices_double: invalid buffer");
        return 0;
    }
    for (size_t i = 0; i < mesh->world_vertices.size(); ++i) {
        out_xyz[3 * i + 0] = mesh->world_vertices[i].x;
        out_xyz[3 * i + 1] = mesh->world_vertices[i].y;
        out_xyz[3 * i + 2] = mesh->world_vertices[i].z;
    }
    return 1;
}

KRISITE_C_API int krisite_mesh_copy_triangles(const krisite_mesh_t* mesh, uint32_t* out_ijk,
                                              size_t max_triangles) {
    clear_error();
    if (mesh == nullptr || (mesh->triangles.size() > 0 && out_ijk == nullptr) ||
        max_triangles < mesh->triangles.size()) {
        set_error("krisite_mesh_copy_triangles: invalid buffer");
        return 0;
    }
    for (size_t i = 0; i < mesh->triangles.size(); ++i) {
        out_ijk[3 * i + 0] = mesh->triangles[i][0];
        out_ijk[3 * i + 1] = mesh->triangles[i][1];
        out_ijk[3 * i + 2] = mesh->triangles[i][2];
    }
    return 1;
}

KRISITE_C_API int krisite_mesh_is_manifold(const krisite_mesh_t* mesh) {
    if (mesh == nullptr || mesh->triangles.empty()) return 0;
    return krisite::mesh::check_topology(mesh->triangles).ok() ? 1 : 0;
}

KRISITE_C_API int64_t krisite_mesh_euler_characteristic(const krisite_mesh_t* mesh) {
    if (mesh == nullptr || mesh->triangles.empty()) return 0;
    const auto topo = krisite::ddg::build_topology(mesh->to_surface());
    return static_cast<int64_t>(topo.euler_characteristic);
}

KRISITE_C_API double krisite_mesh_signed_volume(const krisite_mesh_t* mesh) {
    if (mesh == nullptr || mesh->triangles.empty()) return 0.0;
    double sum6 = 0.0;
    for (const auto& t : mesh->triangles) {
        const auto& a = mesh->world_vertices[t[0]];
        const auto& b = mesh->world_vertices[t[1]];
        const auto& c = mesh->world_vertices[t[2]];
        const double cx = b.y * c.z - b.z * c.y;
        const double cy = b.z * c.x - b.x * c.z;
        const double cz = b.x * c.y - b.y * c.x;
        sum6 += a.x * cx + a.y * cy + a.z * cz;
    }
    return sum6 / 6.0;
}

KRISITE_C_API size_t krisite_mesh_shell_count(const krisite_mesh_t* mesh) {
    if (mesh == nullptr || mesh->triangles.empty()) return 0;
    return krisite::csg::connected_components(mesh->triangles).num_components;
}

KRISITE_C_API int krisite_mesh_contains_point(const krisite_mesh_t* mesh, double x, double y,
                                              double z, int include_boundary) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->triangles.empty()) return 0;
        auto* mut = const_cast<krisite_mesh_t*>(mesh);
        mut->ensure_grid();
        const auto q = krisite::geom::quantize({x, y, z}, mut->xform);
        return krisite::csg::contains(mut->grid_mesh, q, include_boundary != 0) ? 1 : 0;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_mesh_contains_point: unknown exception");
        return 0;
    }
}

KRISITE_C_API int krisite_mesh_winding_number(const krisite_mesh_t* mesh, double x, double y,
                                              double z) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->triangles.empty()) return 0;
        auto* mut = const_cast<krisite_mesh_t*>(mesh);
        mut->ensure_grid();
        const auto q = krisite::geom::quantize({x, y, z}, mut->xform);
        return krisite::csg::winding_number(mut->grid_mesh, q);
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_mesh_winding_number: unknown exception");
        return 0;
    }
}

KRISITE_C_API double krisite_mesh_gwn(const krisite_mesh_t* mesh, double x, double y, double z,
                                      double beta) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->triangles.empty()) return 0.0;
        auto* mut = const_cast<krisite_mesh_t*>(mesh);
        if (!mut->gwn_acc) {
            mut->gwn_acc =
                std::make_unique<krisite::gwn::MeshGwn>(mut->world_vertices, mut->triangles);
        }
        return mut->gwn_acc->eval({x, y, z}, beta);
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0.0;
    } catch (...) {
        set_error("krisite_mesh_gwn: unknown exception");
        return 0.0;
    }
}

KRISITE_C_API krisite_mesh_t* krisite_boolean_ex(const krisite_mesh_t* a, const krisite_mesh_t* b,
                                                 krisite_bool_op_t op,
                                                 const krisite_bool_options_t* opt,
                                                 int assume_nsi_a, int assume_nsi_b) {
    clear_error();
    try {
        if (a == nullptr || b == nullptr) {
            set_error("krisite_boolean: null mesh argument");
            return nullptr;
        }
        const krisite_bool_options_t copt =
            (opt != nullptr) ? *opt : krisite_bool_options_default();
        const bool nsi_a = (assume_nsi_a != 0);
        const bool nsi_b = (assume_nsi_b != 0);

        const auto xf = krisite::geom::GridTransform::from_point_sets(
            {&a->world_vertices, &b->world_vertices}, 0.9);
        const auto qa = krisite::geom::quantize_mesh(a->world_vertices, a->triangles, xf);
        const auto qb = krisite::geom::quantize_mesh(b->world_vertices, b->triangles, xf);

        krisite::csg::SoupMesh sm;
        if (copt.merge_coplanar == 0) {
            krisite::csg::AutoBoolOptions aopt{};
            aopt.threads = (copt.threads > 1) ? static_cast<unsigned>(copt.threads) : 1;
            aopt.use_gpu = (copt.use_gpu != 0);
            sm = krisite::csg::boolean_mesh_auto(qa.mesh, qb.mesh, map_op(op), nsi_a, nsi_b, aopt);
        } else {
            krisite::csg::FromMeshOptions fm_opt{};
            fm_opt.use_gpu = (copt.use_gpu != 0);
            fm_opt.verify_nsi = false;
            auto sa = krisite::csg::from_mesh(qa.mesh, fm_opt);
            auto sb = krisite::csg::from_mesh(qb.mesh, fm_opt);
            sa.nsi.assign(1, nsi_a ? 1u : 0u);
            sb.nsi.assign(1, nsi_b ? 1u : 0u);

            krisite::csg::BoolOptions b_opt{};
            b_opt.adaptive = true;
            b_opt.depth = 10;
            b_opt.leaf_threshold = 24;
            b_opt.threads = (copt.threads > 1) ? static_cast<unsigned>(copt.threads) : 1;
            b_opt.use_gpu = (copt.use_gpu != 0);

            const auto soup = krisite::csg::boolean(sa, sb, map_op(op), b_opt);

            krisite::csg::ToMeshOptions tm_opt{};
            tm_opt.split_contacts = true;
            tm_opt.verify_split_manifold = false;
            tm_opt.verify_split_delta = false;
            tm_opt.radial_sort = true;
            tm_opt.repair_unresolved = true;
            tm_opt.use_gpu = (copt.use_gpu != 0);

            sm = krisite::csg::to_mesh(soup, tm_opt);
            krisite::csg::MergeCoplanarOptions mopt{};
            mopt.preserve_attributes = false;
            sm = krisite::csg::merge_coplanar(sm, soup, mopt);
        }

        auto out = std::make_unique<krisite_mesh>();
        out->world_vertices = krisite::geom::dequantize_vertices(sm.vertices, xf);
        out->triangles = std::move(sm.triangles);
        return out.release();
    } catch (const std::exception& e) {
        set_error(e.what());
        return nullptr;
    } catch (...) {
        set_error("krisite_boolean: unknown exception");
        return nullptr;
    }
}

KRISITE_C_API krisite_mesh_t* krisite_boolean(const krisite_mesh_t* a, const krisite_mesh_t* b,
                                              krisite_bool_op_t op,
                                              const krisite_bool_options_t* opt) {
    return krisite_boolean_ex(a, b, op, opt, 0, 0);
}

KRISITE_C_API krisite_mesh_t* krisite_clip_plane(const krisite_mesh_t* mesh, double px, double py,
                                                 double pz, double nx, double ny, double nz,
                                                 int keep_positive, int merge_coplanar) {
    clear_error();
    try {
        if (mesh == nullptr) {
            set_error("krisite_clip_plane: null mesh argument");
            return nullptr;
        }
        const auto xf = krisite::geom::GridTransform::from_points(mesh->world_vertices, 0.9);
        const auto qm = krisite::geom::quantize_mesh(mesh->world_vertices, mesh->triangles, xf);
        const auto pl = plane_from_world_point_normal(xf, px, py, pz, nx, ny, nz);
        if (krisite::geom::is_degenerate(pl)) {
            set_error("krisite_clip_plane: degenerate cutting plane");
            return nullptr;
        }
        const auto cut_soup = krisite::csg::clip(qm.mesh, pl, keep_positive != 0);
        krisite::csg::SoupMesh sm = krisite::csg::to_mesh(cut_soup);
        if (merge_coplanar != 0) {
            krisite::csg::MergeCoplanarOptions mopt{};
            mopt.preserve_attributes = false;
            sm = krisite::csg::merge_coplanar(sm, cut_soup, mopt);
        }
        auto out = std::make_unique<krisite_mesh>();
        out->world_vertices = krisite::geom::dequantize_vertices(sm.vertices, xf);
        out->triangles = std::move(sm.triangles);
        return out.release();
    } catch (const std::exception& e) {
        set_error(e.what());
        return nullptr;
    } catch (...) {
        set_error("krisite_clip_plane: unknown exception");
        return nullptr;
    }
}

/* ---- Phase 13: Standard Mesh I/O & KRS Codec ---- */

KRISITE_C_API krisite_mesh_t* krisite_mesh_load_bytes(const uint8_t* data, size_t size,
                                                      const char* filename_hint) {
    clear_error();
    try {
        if (data == nullptr || size == 0) {
            set_error("krisite_mesh_load_bytes: empty input");
            return nullptr;
        }
        if (size >= 12 && data[0] == 'K' && data[1] == 'R' && data[2] == 'S' && data[3] == '\0') {
            auto dec = krisite::codec::decode_surface_mesh(data, size);
            if (!dec.ok) {
                set_error("krisite_mesh_load_bytes: invalid or corrupted KRS stream");
                return nullptr;
            }
            return krisite_mesh::from_surface(std::move(dec.mesh)).release();
        }
        const std::string hint = (filename_hint != nullptr) ? std::string(filename_hint) : "";
        auto res = krisite::io::read_mesh_bytes(data, size, hint);
        if (!res.ok) {
            set_error("krisite_mesh_load_bytes: unsupported or invalid mesh data");
            return nullptr;
        }
        return krisite_mesh::from_surface(std::move(res.mesh)).release();
    } catch (const std::exception& e) {
        set_error(e.what());
        return nullptr;
    } catch (...) {
        set_error("krisite_mesh_load_bytes: unknown exception");
        return nullptr;
    }
}

KRISITE_C_API krisite_mesh_t* krisite_mesh_load_file(const char* path) {
    clear_error();
    try {
        if (path == nullptr || path[0] == '\0') {
            set_error("krisite_mesh_load_file: empty path");
            return nullptr;
        }
        std::vector<std::uint8_t> buf;
        if (!krisite::io::read_bytes_file(path, buf) || buf.empty()) {
            set_error("krisite_mesh_load_file: failed to read file");
            return nullptr;
        }
        return krisite_mesh_load_bytes(buf.data(), buf.size(), path);
    } catch (const std::exception& e) {
        set_error(e.what());
        return nullptr;
    } catch (...) {
        set_error("krisite_mesh_load_file: unknown exception");
        return nullptr;
    }
}

KRISITE_C_API int krisite_mesh_save_file(const krisite_mesh_t* mesh, const char* path,
                                         int quant_bits) {
    clear_error();
    try {
        if (mesh == nullptr || path == nullptr || path[0] == '\0') {
            set_error("krisite_mesh_save_file: invalid arguments");
            return 0;
        }
        const auto surf = mesh->to_surface();
        const std::string ext = lowercase_ext(path);
        std::vector<std::uint8_t> bytes;
        if (ext == "krs") {
            krisite::codec::MeshEncodeOptions opt;
            opt.quant_bits = (quant_bits > 0) ? std::clamp(quant_bits, 8, 26) : 14;
            opt.use_edgebreaker = true;
            auto enc = krisite::codec::encode_surface_mesh(surf, opt);
            if (!enc.stats.ok) {
                set_error("krisite_mesh_save_file: KRS encode failed");
                return 0;
            }
            bytes = std::move(enc.bytes);
        } else if (ext == "glb") {
            bytes = krisite::io::write_glb(surf);
        } else if (ext == "stl") {
            bytes = krisite::io::write_stl_binary(surf);
        } else if (ext == "ply") {
            bytes = krisite::io::write_ply_binary(surf);
        } else if (ext == "obj") {
            const std::string txt = krisite::io::write_obj_string(surf);
            bytes.assign(txt.begin(), txt.end());
        } else {
            set_error(
                "krisite_mesh_save_file: unsupported extension (use .krs/.glb/.stl/.ply/.obj)");
            return 0;
        }
        if (!krisite::io::write_bytes_file(path, bytes.data(), bytes.size())) {
            set_error("krisite_mesh_save_file: failed to write file");
            return 0;
        }
        return 1;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_mesh_save_file: unknown exception");
        return 0;
    }
}

KRISITE_C_API int krisite_mesh_encode_krs(const krisite_mesh_t* mesh, int quant_bits,
                                          uint8_t** out_data, size_t* out_size) {
    clear_error();
    try {
        if (mesh == nullptr || out_data == nullptr || out_size == nullptr) {
            set_error("krisite_mesh_encode_krs: null argument");
            return 0;
        }
        *out_data = nullptr;
        *out_size = 0;
        krisite::codec::MeshEncodeOptions opt;
        opt.quant_bits = (quant_bits > 0) ? std::clamp(quant_bits, 8, 26) : 14;
        opt.use_edgebreaker = true;
        const auto enc = krisite::codec::encode_surface_mesh(mesh->to_surface(), opt);
        if (!enc.stats.ok || enc.bytes.empty()) {
            set_error("krisite_mesh_encode_krs: encode failed");
            return 0;
        }
        auto* buf = static_cast<uint8_t*>(std::malloc(enc.bytes.size()));
        if (buf == nullptr) {
            set_error("krisite_mesh_encode_krs: out of memory");
            return 0;
        }
        std::memcpy(buf, enc.bytes.data(), enc.bytes.size());
        *out_data = buf;
        *out_size = enc.bytes.size();
        return 1;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_mesh_encode_krs: unknown exception");
        return 0;
    }
}

KRISITE_C_API krisite_mesh_t* krisite_mesh_decode_krs(const uint8_t* data, size_t size) {
    clear_error();
    try {
        if (data == nullptr || size < 12) {
            set_error("krisite_mesh_decode_krs: invalid input");
            return nullptr;
        }
        auto dec = krisite::codec::decode_surface_mesh(data, size);
        if (!dec.ok) {
            set_error("krisite_mesh_decode_krs: invalid or corrupted KRS stream");
            return nullptr;
        }
        return krisite_mesh::from_surface(std::move(dec.mesh)).release();
    } catch (const std::exception& e) {
        set_error(e.what());
        return nullptr;
    } catch (...) {
        set_error("krisite_mesh_decode_krs: unknown exception");
        return nullptr;
    }
}

/* ---- Phase 9-12: Convex Hull, Repair, Certified QEM, Exact SDF & Heat Geodesics ---- */

KRISITE_C_API krisite_mesh_t* krisite_convex_hull_3d(const double* points_xyz, size_t point_count) {
    clear_error();
    try {
        if (points_xyz == nullptr || point_count < 4) {
            set_error("krisite_convex_hull_3d: need at least 4 points");
            return nullptr;
        }
        std::vector<krisite::geom::Vec3d> pts(point_count);
        for (size_t i = 0; i < point_count; ++i) {
            pts[i] = {points_xyz[3 * i + 0], points_xyz[3 * i + 1], points_xyz[3 * i + 2]};
        }
        const auto xf = krisite::geom::GridTransform::from_points(pts, 0.9);
        std::vector<krisite::geom::IPoint> qpts(point_count);
        for (size_t i = 0; i < point_count; ++i) {
            qpts[i] = krisite::geom::quantize(pts[i], xf);
        }
        const auto hull = krisite::geom::convex_hull_3d(qpts);
        if (hull.degenerate || hull.mesh.triangles.empty()) {
            set_error("krisite_convex_hull_3d: degenerate input point set");
            return nullptr;
        }
        auto out = std::make_unique<krisite_mesh>();
        out->world_vertices.resize(hull.mesh.vertices.size());
        for (size_t i = 0; i < hull.mesh.vertices.size(); ++i) {
            if (i < hull.vertex_to_input.size() && hull.vertex_to_input[i] < point_count) {
                out->world_vertices[i] = pts[hull.vertex_to_input[i]];
            } else {
                out->world_vertices[i] = krisite::geom::dequantize(hull.mesh.vertices[i], xf);
            }
        }
        out->triangles = hull.mesh.triangles;
        return out.release();
    } catch (const std::exception& e) {
        set_error(e.what());
        return nullptr;
    } catch (...) {
        set_error("krisite_convex_hull_3d: unknown exception");
        return nullptr;
    }
}

KRISITE_C_API krisite_mesh_t* krisite_mesh_fill_holes(const krisite_mesh_t* mesh,
                                                      int fair_biharmonic) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->triangles.empty()) {
            set_error("krisite_mesh_fill_holes: null or empty mesh");
            return nullptr;
        }
        krisite::repair::HoleFillOptions opt;
        opt.fair_biharmonic = (fair_biharmonic != 0);
        auto res = krisite::repair::fill_holes_biharmonic(mesh->to_surface(), opt);
        return krisite_mesh::from_surface(std::move(res.surface)).release();
    } catch (const std::exception& e) {
        set_error(e.what());
        return nullptr;
    } catch (...) {
        set_error("krisite_mesh_fill_holes: unknown exception");
        return nullptr;
    }
}

KRISITE_C_API krisite_mesh_t* krisite_mesh_simplify_qem(const krisite_mesh_t* mesh,
                                                        size_t target_triangles,
                                                        int prevent_self_intersection) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->triangles.empty()) {
            set_error("krisite_mesh_simplify_qem: null or empty mesh");
            return nullptr;
        }
        krisite::remesh::QemOptions opt;
        opt.target_triangles = target_triangles;
        opt.prevent_self_intersection = (prevent_self_intersection != 0);
        auto res = krisite::remesh::simplify_qem_certified(mesh->to_surface(), opt);
        return krisite_mesh::from_surface(std::move(res.surface)).release();
    } catch (const std::exception& e) {
        set_error(e.what());
        return nullptr;
    } catch (...) {
        set_error("krisite_mesh_simplify_qem: unknown exception");
        return nullptr;
    }
}

KRISITE_C_API int krisite_mesh_sdf_eval(const krisite_mesh_t* mesh, const double* query_xyz,
                                        size_t query_count, double* out_sdf, int threads) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->triangles.empty()) {
            set_error("krisite_mesh_sdf_eval: null or empty mesh");
            return 0;
        }
        if (query_count > 0 && (query_xyz == nullptr || out_sdf == nullptr)) {
            set_error("krisite_mesh_sdf_eval: null query/output buffer");
            return 0;
        }
        if (query_count == 0) return 1;
        auto* mut = const_cast<krisite_mesh_t*>(mesh);
        if (!mut->sdf_acc) {
            mut->sdf_acc = std::make_unique<krisite::sdf::ExactSdf>(mut->to_surface());
        }
        std::vector<krisite::geom::Vec3d> qs(query_count);
        for (size_t i = 0; i < query_count; ++i) {
            qs[i] = {query_xyz[3 * i + 0], query_xyz[3 * i + 1], query_xyz[3 * i + 2]};
        }
        const unsigned nt = (threads > 1) ? static_cast<unsigned>(threads) : 1u;
        const auto vals = mut->sdf_acc->eval_batch(qs, nt, 2.0);
        std::memcpy(out_sdf, vals.data(), query_count * sizeof(double));
        return 1;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_mesh_sdf_eval: unknown exception");
        return 0;
    }
}

KRISITE_C_API int krisite_mesh_heat_geodesics(const krisite_mesh_t* mesh, uint32_t source_vertex,
                                              double* out_dist, size_t max_vertices) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->triangles.empty()) {
            set_error("krisite_mesh_heat_geodesics: null or empty mesh");
            return 0;
        }
        if (out_dist == nullptr || max_vertices < mesh->world_vertices.size() ||
            source_vertex >= mesh->world_vertices.size()) {
            set_error("krisite_mesh_heat_geodesics: invalid source vertex or output buffer");
            return 0;
        }
        auto* mut = const_cast<krisite_mesh_t*>(mesh);
        if (!mut->heat_acc) {
            auto hg = std::make_unique<krisite::ddg::HeatGeodesics>();
            if (!hg->precompute(mut->to_surface())) {
                set_error("krisite_mesh_heat_geodesics: precompute failed");
                return 0;
            }
            mut->heat_acc = std::move(hg);
        }
        const auto dist =
            mut->heat_acc->compute_distance({static_cast<std::int32_t>(source_vertex)});
        std::memcpy(out_dist, dist.data(), mesh->world_vertices.size() * sizeof(double));
        return 1;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_mesh_heat_geodesics: unknown exception");
        return 0;
    }
}

/* ---- Phase 14-16: Bounding/GJK-EPA/Minkowski, UV, Spectral/HKS, Subdiv, MCF, ICP & TetMesh ----
 */

KRISITE_C_API int krisite_mesh_bounding_sphere(const krisite_mesh_t* mesh, double out_center_xyz[3],
                                               double* out_radius) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->world_vertices.empty() || out_center_xyz == nullptr ||
            out_radius == nullptr) {
            set_error("krisite_mesh_bounding_sphere: invalid arguments");
            return 0;
        }
        const auto s = krisite::collision::minimum_enclosing_sphere(mesh->world_vertices);
        out_center_xyz[0] = s.center.x;
        out_center_xyz[1] = s.center.y;
        out_center_xyz[2] = s.center.z;
        *out_radius = s.radius;
        return 1;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_mesh_bounding_sphere: unknown exception");
        return 0;
    }
}

KRISITE_C_API int krisite_mesh_obb(const krisite_mesh_t* mesh, double out_center_xyz[3],
                                   double out_axes_9[9], double out_half_extents_3[3]) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->world_vertices.empty() || out_center_xyz == nullptr ||
            out_axes_9 == nullptr || out_half_extents_3 == nullptr) {
            set_error("krisite_mesh_obb: invalid arguments");
            return 0;
        }
        const auto obb = krisite::collision::compute_obb(mesh->world_vertices);
        out_center_xyz[0] = obb.center.x;
        out_center_xyz[1] = obb.center.y;
        out_center_xyz[2] = obb.center.z;
        for (int i = 0; i < 3; ++i) {
            out_axes_9[3 * i + 0] = obb.axes[static_cast<std::size_t>(i)].x;
            out_axes_9[3 * i + 1] = obb.axes[static_cast<std::size_t>(i)].y;
            out_axes_9[3 * i + 2] = obb.axes[static_cast<std::size_t>(i)].z;
        }
        out_half_extents_3[0] = obb.half_extents.x;
        out_half_extents_3[1] = obb.half_extents.y;
        out_half_extents_3[2] = obb.half_extents.z;
        return 1;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_mesh_obb: unknown exception");
        return 0;
    }
}

KRISITE_C_API int krisite_gjk_epa(const krisite_mesh_t* a, const krisite_mesh_t* b,
                                  int* out_intersecting, double* out_dist_or_pen,
                                  double out_normal_xyz[3], double out_closest_a_xyz[3],
                                  double out_closest_b_xyz[3]) {
    clear_error();
    try {
        if (a == nullptr || b == nullptr || a->world_vertices.empty() ||
            b->world_vertices.empty() || out_intersecting == nullptr ||
            out_dist_or_pen == nullptr) {
            set_error("krisite_gjk_epa: invalid arguments");
            return 0;
        }
        const auto r = krisite::collision::gjk_epa_convex(a->world_vertices, b->world_vertices);
        *out_intersecting = r.intersecting ? 1 : 0;
        *out_dist_or_pen = r.intersecting ? r.penetration_depth : r.distance;
        if (out_normal_xyz != nullptr) {
            out_normal_xyz[0] = r.normal.x;
            out_normal_xyz[1] = r.normal.y;
            out_normal_xyz[2] = r.normal.z;
        }
        if (out_closest_a_xyz != nullptr) {
            out_closest_a_xyz[0] = r.closest_a.x;
            out_closest_a_xyz[1] = r.closest_a.y;
            out_closest_a_xyz[2] = r.closest_a.z;
        }
        if (out_closest_b_xyz != nullptr) {
            out_closest_b_xyz[0] = r.closest_b.x;
            out_closest_b_xyz[1] = r.closest_b.y;
            out_closest_b_xyz[2] = r.closest_b.z;
        }
        return 1;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_gjk_epa: unknown exception");
        return 0;
    }
}

KRISITE_C_API krisite_mesh_t* krisite_minkowski_sum(const krisite_mesh_t* a,
                                                    const krisite_mesh_t* b) {
    clear_error();
    try {
        if (a == nullptr || b == nullptr || a->world_vertices.empty() ||
            b->world_vertices.empty()) {
            set_error("krisite_minkowski_sum: invalid arguments");
            return nullptr;
        }
        auto s = krisite::collision::minkowski_sum_convex(a->world_vertices, b->world_vertices);
        if (s.empty()) {
            set_error("krisite_minkowski_sum: degenerate result");
            return nullptr;
        }
        return krisite_mesh::from_surface(std::move(s)).release();
    } catch (const std::exception& e) {
        set_error(e.what());
        return nullptr;
    } catch (...) {
        set_error("krisite_minkowski_sum: unknown exception");
        return nullptr;
    }
}

KRISITE_C_API int krisite_mesh_parameterize_uv(const krisite_mesh_t* mesh, int method,
                                               double* out_uv_2v, size_t max_vertices) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->triangles.empty() || out_uv_2v == nullptr ||
            max_vertices < mesh->world_vertices.size()) {
            set_error("krisite_mesh_parameterize_uv: invalid arguments");
            return 0;
        }
        const auto surf = mesh->to_surface();
        krisite::param::UvParamResult r;
        if (method == 0) {
            r = krisite::param::parameterize_tutte_disk(surf, false);
        } else if (method == 1) {
            r = krisite::param::parameterize_lscm(surf);
        } else if (method == 2) {
            r = krisite::param::parameterize_arap_uv(surf, 10);
        } else {
            const auto sr = krisite::param::parameterize_slim(surf);
            r.uvs = sr.uvs;
            r.distortion = sr.distortion;
            r.ok = sr.ok;
        }
        if (!r.ok || r.uvs.size() != mesh->world_vertices.size()) {
            set_error(
                "krisite_mesh_parameterize_uv: parameterization failed (needs open boundary)");
            return 0;
        }
        for (size_t i = 0; i < r.uvs.size(); ++i) {
            out_uv_2v[2 * i + 0] = r.uvs[i].u;
            out_uv_2v[2 * i + 1] = r.uvs[i].v;
        }
        return 1;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_mesh_parameterize_uv: unknown exception");
        return 0;
    }
}

KRISITE_C_API int krisite_mesh_laplace_eigenvalues(const krisite_mesh_t* mesh, size_t num_modes,
                                                   double* out_evals) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->triangles.empty() || num_modes == 0 || out_evals == nullptr ||
            num_modes > mesh->world_vertices.size()) {
            set_error("krisite_mesh_laplace_eigenvalues: invalid arguments");
            return 0;
        }
        const auto sp =
            krisite::spectral::compute_laplace_beltrami_spectrum(mesh->to_surface(), num_modes);
        if (!sp.ok || sp.eigenvalues.size() < num_modes) {
            set_error("krisite_mesh_laplace_eigenvalues: eigensolve failed");
            return 0;
        }
        std::memcpy(out_evals, sp.eigenvalues.data(), num_modes * sizeof(double));
        return 1;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_mesh_laplace_eigenvalues: unknown exception");
        return 0;
    }
}

KRISITE_C_API int krisite_mesh_hks(const krisite_mesh_t* mesh, size_t num_modes, double time_t,
                                   double* out_hks, size_t max_vertices) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->triangles.empty() || num_modes == 0 || out_hks == nullptr ||
            max_vertices < mesh->world_vertices.size()) {
            set_error("krisite_mesh_hks: invalid arguments");
            return 0;
        }
        const auto sp =
            krisite::spectral::compute_laplace_beltrami_spectrum(mesh->to_surface(), num_modes);
        if (!sp.ok) {
            set_error("krisite_mesh_hks: spectrum failed");
            return 0;
        }
        const auto h = krisite::spectral::compute_hks(sp, time_t);
        if (h.size() != mesh->world_vertices.size()) return 0;
        std::memcpy(out_hks, h.data(), h.size() * sizeof(double));
        return 1;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_mesh_hks: unknown exception");
        return 0;
    }
}

KRISITE_C_API krisite_mesh_t* krisite_mesh_subdivide_loop(const krisite_mesh_t* mesh, int levels) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->triangles.empty()) {
            set_error("krisite_mesh_subdivide_loop: invalid mesh");
            return nullptr;
        }
        auto s = krisite::cad::subdivide_loop(mesh->to_surface(), levels);
        return krisite_mesh::from_surface(std::move(s)).release();
    } catch (const std::exception& e) {
        set_error(e.what());
        return nullptr;
    } catch (...) {
        set_error("krisite_mesh_subdivide_loop: unknown exception");
        return nullptr;
    }
}

KRISITE_C_API krisite_mesh_t* krisite_mesh_mcf_skeleton(const krisite_mesh_t* mesh,
                                                        int iterations) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->triangles.empty()) {
            set_error("krisite_mesh_mcf_skeleton: invalid mesh");
            return nullptr;
        }
        auto r = krisite::spectral::compute_mcf_skeleton(mesh->to_surface(), iterations);
        if (!r.ok) {
            set_error("krisite_mesh_mcf_skeleton: failed");
            return nullptr;
        }
        return krisite_mesh::from_surface(std::move(r.contracted_mesh)).release();
    } catch (const std::exception& e) {
        set_error(e.what());
        return nullptr;
    } catch (...) {
        set_error("krisite_mesh_mcf_skeleton: unknown exception");
        return nullptr;
    }
}

KRISITE_C_API int krisite_icp_rigid(const double* src_xyz, size_t src_count, const double* dst_xyz,
                                    size_t dst_count, double out_rot_9[9], double out_trans_3[3],
                                    double* out_rms) {
    clear_error();
    try {
        if (src_xyz == nullptr || dst_xyz == nullptr || src_count == 0 || dst_count == 0 ||
            out_rot_9 == nullptr || out_trans_3 == nullptr || out_rms == nullptr) {
            set_error("krisite_icp_rigid: invalid arguments");
            return 0;
        }
        std::vector<krisite::geom::Vec3d> s(src_count), d(dst_count);
        for (size_t i = 0; i < src_count; ++i) {
            s[i] = {src_xyz[3 * i + 0], src_xyz[3 * i + 1], src_xyz[3 * i + 2]};
        }
        for (size_t i = 0; i < dst_count; ++i) {
            d[i] = {dst_xyz[3 * i + 0], dst_xyz[3 * i + 1], dst_xyz[3 * i + 2]};
        }
        const auto r = krisite::spectral::align_icp_rigid(s, d);
        if (!r.ok) {
            set_error("krisite_icp_rigid: failed");
            return 0;
        }
        for (int row = 0; row < 3; ++row)
            for (int col = 0; col < 3; ++col) out_rot_9[3 * row + col] = r.rotation.m[row][col];
        out_trans_3[0] = r.translation.x;
        out_trans_3[1] = r.translation.y;
        out_trans_3[2] = r.translation.z;
        *out_rms = r.rms_error;
        return 1;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_icp_rigid: unknown exception");
        return 0;
    }
}

KRISITE_C_API int krisite_mesh_tetrahedralize(const krisite_mesh_t* mesh, int grid_res,
                                              size_t* out_vert_count, size_t* out_tet_count,
                                              double* out_total_volume) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->triangles.empty() || out_vert_count == nullptr ||
            out_tet_count == nullptr || out_total_volume == nullptr) {
            set_error("krisite_mesh_tetrahedralize: invalid arguments");
            return 0;
        }
        krisite::remesh::TetMeshOptions opt;
        opt.interior_grid_res = (grid_res > 0) ? grid_res : 6;
        const auto r = krisite::remesh::tetrahedralize_closed_mesh(mesh->to_surface(), opt);
        if (!r.ok) {
            set_error("krisite_mesh_tetrahedralize: failed");
            return 0;
        }
        *out_vert_count = r.vertices.size();
        *out_tet_count = r.tets.size();
        *out_total_volume = r.total_volume;
        return 1;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_mesh_tetrahedralize: unknown exception");
        return 0;
    }
}

KRISITE_C_API int krisite_mesh_tetrahedralize_quality(
    const krisite_mesh_t* mesh, int grid_res, int opt_iterations, size_t* out_vert_count,
    size_t* out_tet_count, double* out_total_volume, double* out_min_dihedral_deg,
    double* out_mean_radius_ratio, size_t* out_sliver_count) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->triangles.empty() || out_vert_count == nullptr ||
            out_tet_count == nullptr || out_total_volume == nullptr ||
            out_min_dihedral_deg == nullptr || out_mean_radius_ratio == nullptr ||
            out_sliver_count == nullptr) {
            set_error("krisite_mesh_tetrahedralize_quality: invalid arguments");
            return 0;
        }
        krisite::remesh::TetMeshOptions topt;
        topt.interior_grid_res = (grid_res > 0) ? grid_res : 6;
        krisite::remesh::TetOptimizeOptions qopt;
        qopt.iterations = (opt_iterations > 0) ? opt_iterations : 8;
        const auto r = krisite::remesh::tetrahedralize_quality(mesh->to_surface(), topt, qopt);
        if (!r.ok) {
            set_error("krisite_mesh_tetrahedralize_quality: failed");
            return 0;
        }
        *out_vert_count = r.mesh.vertices.size();
        *out_tet_count = r.mesh.tets.size();
        *out_total_volume = r.after.total_volume;
        *out_min_dihedral_deg = r.after.min_dihedral_deg;
        *out_mean_radius_ratio = r.after.mean_radius_ratio;
        *out_sliver_count = r.after.sliver_count;
        return 1;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_mesh_tetrahedralize_quality: unknown exception");
        return 0;
    }
}

KRISITE_C_API krisite_mesh_t* krisite_mesh_bevel_ex(const krisite_mesh_t* mesh, double radius,
                                                    double radius_end, int variable_radius,
                                                    double axis_x, double axis_y, double axis_z,
                                                    int segments, double sharp_angle_deg,
                                                    int round_corners, int bevel_convex,
                                                    int bevel_concave, int mode) {
    clear_error();
    try {
        if (mesh == nullptr || mesh->triangles.empty() ||
            (radius <= 0.0 && (variable_radius == 0 || radius_end <= 0.0))) {
            set_error("krisite_mesh_bevel_ex: invalid arguments");
            return nullptr;
        }
        krisite::cad::BevelOptions opt;
        opt.radius = radius;
        opt.radius_end = radius_end;
        opt.variable_radius = (variable_radius != 0);
        opt.var_axis = {axis_x, axis_y, axis_z};
        opt.segments = (segments >= 1) ? segments : 1;
        opt.sharp_angle_deg = (sharp_angle_deg > 0.0) ? sharp_angle_deg : 30.0;
        opt.round_corners = (round_corners != 0);
        opt.bevel_convex = (bevel_convex != 0);
        opt.bevel_concave = (bevel_concave != 0);
        if (mode == 1) {
            opt.mode = krisite::cad::BevelMode::ConvexHalfSpace;
        } else if (mode == 2) {
            opt.mode = krisite::cad::BevelMode::GeneralMesh;
        } else {
            opt.mode = krisite::cad::BevelMode::Auto;
        }
        auto r = krisite::cad::bevel_mesh(mesh->to_surface(), opt);
        if (!r.ok || r.mesh.triangles.empty()) {
            set_error("krisite_mesh_bevel_ex: failed");
            return nullptr;
        }
        return krisite_mesh::from_surface(std::move(r.mesh)).release();
    } catch (const std::exception& e) {
        set_error(e.what());
        return nullptr;
    } catch (...) {
        set_error("krisite_mesh_bevel_ex: unknown exception");
        return nullptr;
    }
}

KRISITE_C_API krisite_mesh_t* krisite_mesh_bevel(const krisite_mesh_t* mesh, double radius,
                                                 int segments, double sharp_angle_deg,
                                                 int round_corners) {
    return krisite_mesh_bevel_ex(mesh, radius, radius, 0, 0.0, 0.0, 1.0, segments, sharp_angle_deg,
                                 round_corners, 1, 1, 0);
}

KRISITE_C_API int krisite_point_cloud_encode_krpc(const double* points_xyz, size_t point_count,
                                                  const uint8_t* colors_rgb_or_null,
                                                  const double* normals_xyz_or_null,
                                                  const float* intensities_or_null, int coord_bits,
                                                  int color_bits, int normal_bits,
                                                  int intensity_bits, int preserve_order,
                                                  uint8_t** out_bytes, size_t* out_size) {
    clear_error();
    try {
        if (points_xyz == nullptr || point_count == 0 || out_bytes == nullptr ||
            out_size == nullptr) {
            set_error("krisite_point_cloud_encode_krpc: invalid arguments");
            return 0;
        }
        krisite::codec::PointCloud pc;
        pc.points.resize(point_count);
        for (size_t i = 0; i < point_count; ++i) {
            pc.points[i] = {points_xyz[3 * i + 0], points_xyz[3 * i + 1], points_xyz[3 * i + 2]};
        }
        if (colors_rgb_or_null != nullptr) {
            pc.colors.resize(point_count);
            for (size_t i = 0; i < point_count; ++i) {
                pc.colors[i] = {colors_rgb_or_null[3 * i + 0], colors_rgb_or_null[3 * i + 1],
                                colors_rgb_or_null[3 * i + 2]};
            }
        }
        if (normals_xyz_or_null != nullptr) {
            pc.normals.resize(point_count);
            for (size_t i = 0; i < point_count; ++i) {
                pc.normals[i] = {normals_xyz_or_null[3 * i + 0], normals_xyz_or_null[3 * i + 1],
                                 normals_xyz_or_null[3 * i + 2]};
            }
        }
        if (intensities_or_null != nullptr) {
            pc.intensities.assign(intensities_or_null, intensities_or_null + point_count);
        }

        krisite::codec::PointCloudEncodeOptions opt;
        opt.coord_bits = (coord_bits > 0) ? coord_bits : 14;
        opt.color_bits = (color_bits > 0) ? color_bits : 8;
        opt.normal_bits = (normal_bits > 0) ? normal_bits : 10;
        opt.intensity_bits = (intensity_bits > 0) ? intensity_bits : 8;
        opt.preserve_order = (preserve_order != 0);

        const auto enc = krisite::codec::encode_point_cloud(pc, opt);
        if (!enc.ok || enc.bytes.empty()) {
            set_error("krisite_point_cloud_encode_krpc: encode failed");
            return 0;
        }
        auto* buf = static_cast<uint8_t*>(std::malloc(enc.bytes.size()));
        if (buf == nullptr) {
            set_error("krisite_point_cloud_encode_krpc: out of memory");
            return 0;
        }
        std::memcpy(buf, enc.bytes.data(), enc.bytes.size());
        *out_bytes = buf;
        *out_size = enc.bytes.size();
        return 1;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_point_cloud_encode_krpc: unknown exception");
        return 0;
    }
}

KRISITE_C_API int krisite_point_cloud_decode_krpc_info(const uint8_t* data, size_t size,
                                                       size_t* out_point_count, int* out_coord_bits,
                                                       int* out_has_colors, int* out_has_normals,
                                                       int* out_has_intensities) {
    clear_error();
    try {
        if (data == nullptr || size < 16) {
            set_error("krisite_point_cloud_decode_krpc_info: invalid buffer");
            return 0;
        }
        krisite::codec::ByteReader rd(data, size);
        for (int i = 0; i < 4; ++i) {
            if (rd.u8() != krisite::codec::pc_detail::kKrpcMagic[i]) return 0;
        }
        if (rd.u8() != krisite::codec::pc_detail::kKrpcVersion) return 0;
        const uint8_t flags = rd.u8();
        const int qbits = static_cast<int>(rd.u8());
        (void)rd.u8();
        (void)rd.u8();
        (void)rd.u8();
        (void)rd.u8();
        const auto n = static_cast<size_t>(rd.varint());
        if (!rd.ok) return 0;
        if (out_point_count) *out_point_count = n;
        if (out_coord_bits) *out_coord_bits = qbits;
        if (out_has_colors)
            *out_has_colors = (flags & krisite::codec::pc_detail::kFlagColors) ? 1 : 0;
        if (out_has_normals)
            *out_has_normals = (flags & krisite::codec::pc_detail::kFlagNormals) ? 1 : 0;
        if (out_has_intensities) {
            *out_has_intensities = (flags & krisite::codec::pc_detail::kFlagIntensities) ? 1 : 0;
        }
        return 1;
    } catch (...) {
        set_error("krisite_point_cloud_decode_krpc_info: exception");
        return 0;
    }
}

KRISITE_C_API int krisite_point_cloud_decode_krpc(
    const uint8_t* data, size_t size, double* out_points_xyz, uint8_t* out_colors_rgb_or_null,
    double* out_normals_xyz_or_null, float* out_intensities_or_null, size_t max_points) {
    clear_error();
    try {
        if (data == nullptr || size < 16 || out_points_xyz == nullptr) {
            set_error("krisite_point_cloud_decode_krpc: invalid arguments");
            return 0;
        }
        const auto dec = krisite::codec::decode_point_cloud(data, size);
        if (!dec.ok || dec.cloud.points.size() > max_points) {
            set_error("krisite_point_cloud_decode_krpc: decode failed or buffer too small");
            return 0;
        }
        const size_t n = dec.cloud.points.size();
        for (size_t i = 0; i < n; ++i) {
            out_points_xyz[3 * i + 0] = dec.cloud.points[i].x;
            out_points_xyz[3 * i + 1] = dec.cloud.points[i].y;
            out_points_xyz[3 * i + 2] = dec.cloud.points[i].z;
        }
        if (out_colors_rgb_or_null != nullptr && dec.cloud.colors.size() == n) {
            for (size_t i = 0; i < n; ++i) {
                out_colors_rgb_or_null[3 * i + 0] = dec.cloud.colors[i][0];
                out_colors_rgb_or_null[3 * i + 1] = dec.cloud.colors[i][1];
                out_colors_rgb_or_null[3 * i + 2] = dec.cloud.colors[i][2];
            }
        }
        if (out_normals_xyz_or_null != nullptr && dec.cloud.normals.size() == n) {
            for (size_t i = 0; i < n; ++i) {
                out_normals_xyz_or_null[3 * i + 0] = dec.cloud.normals[i].x;
                out_normals_xyz_or_null[3 * i + 1] = dec.cloud.normals[i].y;
                out_normals_xyz_or_null[3 * i + 2] = dec.cloud.normals[i].z;
            }
        }
        if (out_intensities_or_null != nullptr && dec.cloud.intensities.size() == n) {
            std::memcpy(out_intensities_or_null, dec.cloud.intensities.data(), n * sizeof(float));
        }
        return 1;
    } catch (const std::exception& e) {
        set_error(e.what());
        return 0;
    } catch (...) {
        set_error("krisite_point_cloud_decode_krpc: unknown exception");
        return 0;
    }
}

}  // extern "C"
