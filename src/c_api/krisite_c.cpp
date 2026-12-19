// Krisite — C ABI 実装（Phase 0-13 / v0.5.2）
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
    return "0.5.2";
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

KRISITE_C_API krisite_mesh_t* krisite_boolean(const krisite_mesh_t* a, const krisite_mesh_t* b,
                                              krisite_bool_op_t op,
                                              const krisite_bool_options_t* opt) {
    clear_error();
    try {
        if (a == nullptr || b == nullptr) {
            set_error("krisite_boolean: null mesh argument");
            return nullptr;
        }
        const krisite_bool_options_t copt =
            (opt != nullptr) ? *opt : krisite_bool_options_default();

        const auto xf = krisite::geom::GridTransform::from_point_sets(
            {&a->world_vertices, &b->world_vertices}, 0.9);
        const auto qa = krisite::geom::quantize_mesh(a->world_vertices, a->triangles, xf);
        const auto qb = krisite::geom::quantize_mesh(b->world_vertices, b->triangles, xf);

        krisite::csg::SoupMesh sm;
        if (copt.merge_coplanar == 0) {
            krisite::csg::AutoBoolOptions aopt{};
            aopt.threads = (copt.threads > 1) ? static_cast<unsigned>(copt.threads) : 1;
            aopt.use_gpu = (copt.use_gpu != 0);
            sm = krisite::csg::boolean_mesh_auto(qa.mesh, qb.mesh, map_op(op), false, false, aopt);
        } else {
            krisite::csg::FromMeshOptions fm_opt{};
            fm_opt.use_gpu = (copt.use_gpu != 0);
            krisite::csg::BoolOptions b_opt{};
            b_opt.adaptive = true;
            b_opt.depth = 10;
            b_opt.leaf_threshold = 24;
            b_opt.threads = (copt.threads > 1) ? static_cast<unsigned>(copt.threads) : 1;
            b_opt.use_gpu = (copt.use_gpu != 0);

            const auto soup =
                krisite::csg::boolean(krisite::csg::from_mesh(qa.mesh, fm_opt),
                                      krisite::csg::from_mesh(qb.mesh, fm_opt), map_op(op), b_opt);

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

}  // extern "C"
