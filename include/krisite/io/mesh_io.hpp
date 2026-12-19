// Krisite — Zero-Dependency Standard 3D Mesh I/O (OBJ / STL / PLY / glTF 2.0 GLB)
// (Phase 13 / v0.6.0)
//
// MIT License · Zero External Dependencies · C++20 · -fno-exceptions -fno-rtti safe.
#ifndef KRISITE_IO_MESH_IO_HPP
#define KRISITE_IO_MESH_IO_HPP

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::io {

struct MeshIoResult {
    ddg::SurfaceMesh mesh;
    std::vector<std::array<float, 3>> vertex_colors;  // optional per-vertex RGB [0,1]
    bool ok = false;
    std::string format;  // "obj", "stl_bin", "stl_ascii", "ply_bin", "ply_ascii", "glb"
};

namespace detail {

inline void append_u16_le(std::vector<std::uint8_t>& out, std::uint16_t v) {
    out.push_back(static_cast<std::uint8_t>(v & 0xFFu));
    out.push_back(static_cast<std::uint8_t>((v >> 8u) & 0xFFu));
}

inline void append_u32_le(std::vector<std::uint8_t>& out, std::uint32_t v) {
    out.push_back(static_cast<std::uint8_t>(v & 0xFFu));
    out.push_back(static_cast<std::uint8_t>((v >> 8u) & 0xFFu));
    out.push_back(static_cast<std::uint8_t>((v >> 16u) & 0xFFu));
    out.push_back(static_cast<std::uint8_t>((v >> 24u) & 0xFFu));
}

inline void append_f32_le(std::vector<std::uint8_t>& out, float v) {
    std::uint32_t bits = 0;
    std::memcpy(&bits, &v, sizeof(bits));
    append_u32_le(out, bits);
}

inline std::uint16_t read_u16_le(const std::uint8_t* p) noexcept {
    return static_cast<std::uint16_t>(p[0]) | (static_cast<std::uint16_t>(p[1]) << 8u);
}

inline std::uint32_t read_u32_le(const std::uint8_t* p) noexcept {
    return static_cast<std::uint32_t>(p[0]) | (static_cast<std::uint32_t>(p[1]) << 8u) |
           (static_cast<std::uint32_t>(p[2]) << 16u) | (static_cast<std::uint32_t>(p[3]) << 24u);
}

inline std::uint16_t read_u16_be(const std::uint8_t* p) noexcept {
    return (static_cast<std::uint16_t>(p[0]) << 8u) | static_cast<std::uint16_t>(p[1]);
}

inline std::uint32_t read_u32_be(const std::uint8_t* p) noexcept {
    return (static_cast<std::uint32_t>(p[0]) << 24u) | (static_cast<std::uint32_t>(p[1]) << 16u) |
           (static_cast<std::uint32_t>(p[2]) << 8u) | static_cast<std::uint32_t>(p[3]);
}

inline float read_f32_be(const std::uint8_t* p) noexcept {
    const std::uint32_t bits = read_u32_be(p);
    float v = 0.0f;
    std::memcpy(&v, &bits, sizeof(v));
    return v;
}

inline double read_f64_be(const std::uint8_t* p) noexcept {
    std::uint64_t bits = 0;
    for (int i = 0; i < 8; ++i) {
        bits = (bits << 8u) | static_cast<std::uint64_t>(p[i]);
    }
    double v = 0.0;
    std::memcpy(&v, &bits, sizeof(v));
    return v;
}

inline float read_f32_le(const std::uint8_t* p) noexcept {
    const std::uint32_t bits = read_u32_le(p);
    float v = 0.0f;
    std::memcpy(&v, &bits, sizeof(v));
    return v;
}

inline double read_f64_le(const std::uint8_t* p) noexcept {
    std::uint64_t bits = 0;
    for (int i = 0; i < 8; ++i) {
        bits |= static_cast<std::uint64_t>(p[i]) << (i * 8);
    }
    double v = 0.0;
    std::memcpy(&v, &bits, sizeof(v));
    return v;
}

inline std::uint32_t canonical_f32_bits(float v) noexcept {
    if (v == 0.0f) return 0u;  // canonicalize -0.0f -> +0.0f
    std::uint32_t bits = 0;
    std::memcpy(&bits, &v, sizeof(bits));
    return bits;
}

struct Float3Key {
    std::uint32_t x, y, z;
    bool operator==(const Float3Key& o) const noexcept { return x == o.x && y == o.y && z == o.z; }
};

struct Float3KeyHash {
    std::size_t operator()(const Float3Key& k) const noexcept {
        std::size_t h = static_cast<std::size_t>(k.x) * 2654435761u;
        h ^= static_cast<std::size_t>(k.y) * 2246822519u + 0x9e3779b9u + (h << 6u) + (h >> 2u);
        h ^= static_cast<std::size_t>(k.z) * 3266489917u + 0x9e3779b9u + (h << 6u) + (h >> 2u);
        return h;
    }
};

inline bool parse_double_token(const char*& p, const char* end, double& out) noexcept {
    while (p < end && std::isspace(static_cast<unsigned char>(*p))) ++p;
    if (p >= end) return false;
    char* next = nullptr;
    // Copy token to small stack buffer to ensure null termination cleanly
    char tmp[64];
    std::size_t n = 0;
    const char* q = p;
    while (q < end && !std::isspace(static_cast<unsigned char>(*q)) && *q != ',' && *q != ']' &&
           *q != '}' && n + 1 < sizeof(tmp)) {
        tmp[n++] = *q++;
    }
    if (n == 0) return false;
    tmp[n] = '\0';
    out = std::strtod(tmp, &next);
    if (next == tmp) return false;
    p += static_cast<std::ptrdiff_t>(next - tmp);
    return std::isfinite(out);
}

inline bool parse_int64_token(const char*& p, const char* end, std::int64_t& out) noexcept {
    while (p < end && std::isspace(static_cast<unsigned char>(*p))) ++p;
    if (p >= end) return false;
    char tmp[32];
    std::size_t n = 0;
    const char* q = p;
    if (*q == '-' || *q == '+') tmp[n++] = *q++;
    while (q < end && std::isdigit(static_cast<unsigned char>(*q)) && n + 1 < sizeof(tmp)) {
        tmp[n++] = *q++;
    }
    if (n == 0 || (n == 1 && (tmp[0] == '-' || tmp[0] == '+'))) return false;
    tmp[n] = '\0';
    char* next = nullptr;
    out = std::strtoll(tmp, &next, 10);
    if (next == tmp) return false;
    p += static_cast<std::ptrdiff_t>(next - tmp);
    return true;
}

inline std::vector<geom::Vec3d> compute_smooth_normals(const ddg::SurfaceMesh& mesh) {
    std::vector<geom::Vec3d> nrm(mesh.vertices.size(), {0.0, 0.0, 0.0});
    for (const auto& t : mesh.triangles) {
        if (t[0] >= mesh.vertices.size() || t[1] >= mesh.vertices.size() ||
            t[2] >= mesh.vertices.size()) {
            continue;
        }
        const geom::Vec3d& a = mesh.vertices[t[0]];
        const geom::Vec3d& b = mesh.vertices[t[1]];
        const geom::Vec3d& c = mesh.vertices[t[2]];
        const geom::Vec3d fn = ddg::v_cross(ddg::v_sub(b, a), ddg::v_sub(c, a));
        nrm[t[0]] = ddg::v_add(nrm[t[0]], fn);
        nrm[t[1]] = ddg::v_add(nrm[t[1]], fn);
        nrm[t[2]] = ddg::v_add(nrm[t[2]], fn);
    }
    for (auto& n : nrm) {
        const double l = std::sqrt(n.x * n.x + n.y * n.y + n.z * n.z);
        if (l > 1e-18) {
            n.x /= l;
            n.y /= l;
            n.z /= l;
        } else {
            n = {0.0, 0.0, 1.0};
        }
    }
    return nrm;
}

}  // namespace detail

// ============================================================================
// 1. Wavefront OBJ (ASCII Read / Write)
// ============================================================================

inline std::string write_obj_string(const ddg::SurfaceMesh& mesh) {
    std::string out;
    out.reserve(mesh.vertices.size() * 32u + mesh.triangles.size() * 20u + 64u);
    out += "# Krisite Exact 3D Geometry OBJ\n";
    char line[128];
    for (const auto& v : mesh.vertices) {
        std::snprintf(line, sizeof(line), "v %.9g %.9g %.9g\n", v.x, v.y, v.z);
        out += line;
    }
    for (const auto& t : mesh.triangles) {
        std::snprintf(line, sizeof(line), "f %u %u %u\n", t[0] + 1u, t[1] + 1u, t[2] + 1u);
        out += line;
    }
    return out;
}

inline MeshIoResult read_obj_string(std::string_view text) {
    MeshIoResult res;
    res.format = "obj";

    const char* p = text.data();
    const char* end = text.data() + text.size();
    std::vector<std::uint32_t> face_idx;

    while (p < end) {
        const char* line_end = p;
        while (line_end < end && *line_end != '\n') ++line_end;

        const char* s = p;
        while (s < line_end && std::isspace(static_cast<unsigned char>(*s))) ++s;
        if (s + 1 < line_end && s[0] == 'v' && std::isspace(static_cast<unsigned char>(s[1]))) {
            s += 2;
            double x = 0.0, y = 0.0, z = 0.0;
            if (detail::parse_double_token(s, line_end, x) &&
                detail::parse_double_token(s, line_end, y) &&
                detail::parse_double_token(s, line_end, z)) {
                res.mesh.vertices.push_back({x, y, z});
            }
        } else if (s + 1 < line_end && s[0] == 'f' &&
                   std::isspace(static_cast<unsigned char>(s[1]))) {
            s += 2;
            face_idx.clear();
            while (s < line_end) {
                while (s < line_end && std::isspace(static_cast<unsigned char>(*s))) ++s;
                if (s >= line_end || *s == '#') break;
                std::int64_t idx = 0;
                if (!detail::parse_int64_token(s, line_end, idx)) break;
                // Skip optional /vt/vn suffixes
                while (s < line_end && !std::isspace(static_cast<unsigned char>(*s))) ++s;

                const std::int64_t nv = static_cast<std::int64_t>(res.mesh.vertices.size());
                std::int64_t resolved = (idx > 0) ? (idx - 1) : (nv + idx);
                if (resolved >= 0 && resolved < nv) {
                    face_idx.push_back(static_cast<std::uint32_t>(resolved));
                }
            }
            // Fan-triangulate polygon faces
            for (std::size_t k = 1; k + 1 < face_idx.size(); ++k) {
                const std::uint32_t a = face_idx[0];
                const std::uint32_t b = face_idx[k];
                const std::uint32_t c = face_idx[k + 1];
                if (a != b && b != c && c != a) {
                    res.mesh.triangles.push_back({a, b, c});
                }
            }
        }

        p = (line_end < end) ? (line_end + 1) : end;
    }

    res.ok = !res.mesh.vertices.empty() && !res.mesh.triangles.empty();
    return res;
}

// ============================================================================
// 2. STL (Binary & ASCII Read / Write with Automatic Exact Vertex Welding)
// ============================================================================

inline std::vector<std::uint8_t> write_stl_binary(const ddg::SurfaceMesh& mesh) {
    std::vector<std::uint8_t> out;
    out.reserve(84u + mesh.triangles.size() * 50u);

    std::array<std::uint8_t, 80> header{};
    const char* tag = "Krisite Exact 3D Geometry Binary STL";
    std::memcpy(header.data(), tag, std::strlen(tag));
    out.insert(out.end(), header.begin(), header.end());
    detail::append_u32_le(out, static_cast<std::uint32_t>(mesh.triangles.size()));

    for (const auto& t : mesh.triangles) {
        const geom::Vec3d& a = mesh.vertices[t[0]];
        const geom::Vec3d& b = mesh.vertices[t[1]];
        const geom::Vec3d& c = mesh.vertices[t[2]];
        const geom::Vec3d n =
            ddg::v_normalize_safe(ddg::v_cross(ddg::v_sub(b, a), ddg::v_sub(c, a)));
        detail::append_f32_le(out, static_cast<float>(n.x));
        detail::append_f32_le(out, static_cast<float>(n.y));
        detail::append_f32_le(out, static_cast<float>(n.z));
        for (int k = 0; k < 3; ++k) {
            const geom::Vec3d& v = mesh.vertices[t[static_cast<std::size_t>(k)]];
            detail::append_f32_le(out, static_cast<float>(v.x));
            detail::append_f32_le(out, static_cast<float>(v.y));
            detail::append_f32_le(out, static_cast<float>(v.z));
        }
        detail::append_u16_le(out, 0u);
    }
    return out;
}

inline std::string write_stl_ascii(const ddg::SurfaceMesh& mesh) {
    std::string out;
    out.reserve(mesh.triangles.size() * 190u + 64u);
    out += "solid krisite\n";
    char buf[256];
    for (const auto& t : mesh.triangles) {
        const geom::Vec3d& a = mesh.vertices[t[0]];
        const geom::Vec3d& b = mesh.vertices[t[1]];
        const geom::Vec3d& c = mesh.vertices[t[2]];
        const geom::Vec3d n =
            ddg::v_normalize_safe(ddg::v_cross(ddg::v_sub(b, a), ddg::v_sub(c, a)));
        std::snprintf(buf, sizeof(buf),
                      "  facet normal %.7g %.7g %.7g\n"
                      "    outer loop\n"
                      "      vertex %.7g %.7g %.7g\n"
                      "      vertex %.7g %.7g %.7g\n"
                      "      vertex %.7g %.7g %.7g\n"
                      "    endloop\n"
                      "  endfacet\n",
                      n.x, n.y, n.z, a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z);
        out += buf;
    }
    out += "endsolid krisite\n";
    return out;
}

inline MeshIoResult read_stl_bytes(const std::uint8_t* data, std::size_t size,
                                   bool weld_vertices = true) {
    MeshIoResult res;
    if (!data || size < 15) return res;

    // Detect binary STL strictly by exact byte length match (handles headers starting with "solid")
    bool is_binary = false;
    std::uint32_t bin_tris = 0;
    if (size >= 84) {
        bin_tris = detail::read_u32_le(data + 80);
        if (static_cast<std::uint64_t>(84) + static_cast<std::uint64_t>(bin_tris) * 50u == size &&
            bin_tris > 0) {
            is_binary = true;
        }
    }

    std::unordered_map<detail::Float3Key, std::uint32_t, detail::Float3KeyHash> weld_map;
    auto add_vertex = [&](float x, float y, float z) -> std::uint32_t {
        if (!weld_vertices) {
            const std::uint32_t id = static_cast<std::uint32_t>(res.mesh.vertices.size());
            res.mesh.vertices.push_back(
                {static_cast<double>(x), static_cast<double>(y), static_cast<double>(z)});
            return id;
        }
        const detail::Float3Key key{detail::canonical_f32_bits(x), detail::canonical_f32_bits(y),
                                    detail::canonical_f32_bits(z)};
        const auto [it, inserted] =
            weld_map.emplace(key, static_cast<std::uint32_t>(res.mesh.vertices.size()));
        if (inserted) {
            res.mesh.vertices.push_back(
                {static_cast<double>(x), static_cast<double>(y), static_cast<double>(z)});
        }
        return it->second;
    };

    if (is_binary) {
        res.format = "stl_bin";
        res.mesh.triangles.reserve(bin_tris);
        if (weld_vertices) weld_map.reserve(bin_tris);
        const std::uint8_t* p = data + 84;
        for (std::uint32_t i = 0; i < bin_tris; ++i, p += 50) {
            const std::uint32_t v0 =
                add_vertex(detail::read_f32_le(p + 12), detail::read_f32_le(p + 16),
                           detail::read_f32_le(p + 20));
            const std::uint32_t v1 =
                add_vertex(detail::read_f32_le(p + 24), detail::read_f32_le(p + 28),
                           detail::read_f32_le(p + 32));
            const std::uint32_t v2 =
                add_vertex(detail::read_f32_le(p + 36), detail::read_f32_le(p + 40),
                           detail::read_f32_le(p + 44));
            if (v0 != v1 && v1 != v2 && v2 != v0) {
                res.mesh.triangles.push_back({v0, v1, v2});
            }
        }
        res.ok = !res.mesh.triangles.empty();
        return res;
    }

    // ASCII STL fallback
    res.format = "stl_ascii";
    const char* p = reinterpret_cast<const char*>(data);
    const char* end = p + size;
    std::array<std::uint32_t, 3> tri{};
    int v_in_tri = 0;

    while (p < end) {
        const char* line_end = p;
        while (line_end < end && *line_end != '\n') ++line_end;
        const char* s = p;
        while (s < line_end && std::isspace(static_cast<unsigned char>(*s))) ++s;
        if (line_end - s >= 7 && std::strncmp(s, "vertex", 6) == 0 &&
            std::isspace(static_cast<unsigned char>(s[6]))) {
            s += 7;
            double x = 0.0, y = 0.0, z = 0.0;
            if (detail::parse_double_token(s, line_end, x) &&
                detail::parse_double_token(s, line_end, y) &&
                detail::parse_double_token(s, line_end, z)) {
                tri[static_cast<std::size_t>(v_in_tri++)] =
                    add_vertex(static_cast<float>(x), static_cast<float>(y), static_cast<float>(z));
                if (v_in_tri == 3) {
                    if (tri[0] != tri[1] && tri[1] != tri[2] && tri[2] != tri[0]) {
                        res.mesh.triangles.push_back(tri);
                    }
                    v_in_tri = 0;
                }
            }
        }
        p = (line_end < end) ? (line_end + 1) : end;
    }

    res.ok = !res.mesh.vertices.empty() && !res.mesh.triangles.empty();
    return res;
}

// ============================================================================
// 3. PLY (ASCII & Binary Little-Endian Read / Write, optional RGB vertex colors)
// ============================================================================

inline std::vector<std::uint8_t> write_ply_binary(
    const ddg::SurfaceMesh& mesh, const std::vector<std::array<float, 3>>& colors = {}) {
    const bool has_col = (!colors.empty() && colors.size() == mesh.vertices.size());
    std::string hdr =
        "ply\n"
        "format binary_little_endian 1.0\n"
        "comment Krisite Exact 3D Geometry PLY\n"
        "element vertex " +
        std::to_string(mesh.vertices.size()) +
        "\n"
        "property float x\n"
        "property float y\n"
        "property float z\n";
    if (has_col) {
        hdr += "property uchar red\nproperty uchar green\nproperty uchar blue\n";
    }
    hdr += "element face " + std::to_string(mesh.triangles.size()) +
           "\n"
           "property list uchar int vertex_indices\n"
           "end_header\n";

    std::vector<std::uint8_t> out;
    out.reserve(hdr.size() + mesh.vertices.size() * (has_col ? 15u : 12u) +
                mesh.triangles.size() * 13u);
    out.insert(out.end(), hdr.begin(), hdr.end());

    for (std::size_t i = 0; i < mesh.vertices.size(); ++i) {
        const auto& v = mesh.vertices[i];
        detail::append_f32_le(out, static_cast<float>(v.x));
        detail::append_f32_le(out, static_cast<float>(v.y));
        detail::append_f32_le(out, static_cast<float>(v.z));
        if (has_col) {
            for (int c = 0; c < 3; ++c) {
                const float f = std::clamp(colors[i][static_cast<std::size_t>(c)], 0.0f, 1.0f);
                out.push_back(static_cast<std::uint8_t>(std::lround(f * 255.0f)));
            }
        }
    }
    for (const auto& t : mesh.triangles) {
        out.push_back(3u);
        detail::append_u32_le(out, t[0]);
        detail::append_u32_le(out, t[1]);
        detail::append_u32_le(out, t[2]);
    }
    return out;
}

inline std::string write_ply_ascii(const ddg::SurfaceMesh& mesh) {
    std::string out =
        "ply\n"
        "format ascii 1.0\n"
        "comment Krisite Exact 3D Geometry PLY\n"
        "element vertex " +
        std::to_string(mesh.vertices.size()) +
        "\n"
        "property float x\n"
        "property float y\n"
        "property float z\n"
        "element face " +
        std::to_string(mesh.triangles.size()) +
        "\n"
        "property list uchar int vertex_indices\n"
        "end_header\n";
    char line[128];
    for (const auto& v : mesh.vertices) {
        std::snprintf(line, sizeof(line), "%.9g %.9g %.9g\n", v.x, v.y, v.z);
        out += line;
    }
    for (const auto& t : mesh.triangles) {
        std::snprintf(line, sizeof(line), "3 %u %u %u\n", t[0], t[1], t[2]);
        out += line;
    }
    return out;
}

inline MeshIoResult read_ply_bytes(const std::uint8_t* data, std::size_t size) {
    MeshIoResult res;
    if (!data || size < 16 || std::memcmp(data, "ply", 3) != 0) return res;

    enum class PlyScalar { kNone, kI8, kU8, kI16, kU16, kI32, kU32, kF32, kF64 };
    auto parse_type = [](std::string_view t) -> PlyScalar {
        if (t == "char" || t == "int8") return PlyScalar::kI8;
        if (t == "uchar" || t == "uint8") return PlyScalar::kU8;
        if (t == "short" || t == "int16") return PlyScalar::kI16;
        if (t == "ushort" || t == "uint16") return PlyScalar::kU16;
        if (t == "int" || t == "int32") return PlyScalar::kI32;
        if (t == "uint" || t == "uint32") return PlyScalar::kU32;
        if (t == "float" || t == "float32") return PlyScalar::kF32;
        if (t == "double" || t == "float64") return PlyScalar::kF64;
        return PlyScalar::kNone;
    };
    auto scalar_bytes = [](PlyScalar t) -> std::size_t {
        switch (t) {
            case PlyScalar::kI8:
            case PlyScalar::kU8:
                return 1;
            case PlyScalar::kI16:
            case PlyScalar::kU16:
                return 2;
            case PlyScalar::kI32:
            case PlyScalar::kU32:
            case PlyScalar::kF32:
                return 4;
            case PlyScalar::kF64:
                return 8;
            default:
                return 0;
        }
    };
    auto read_scalar = [](const std::uint8_t* p, PlyScalar t, bool big_endian) -> double {
        if (!big_endian) {
            switch (t) {
                case PlyScalar::kI8:
                    return static_cast<double>(static_cast<std::int8_t>(p[0]));
                case PlyScalar::kU8:
                    return static_cast<double>(p[0]);
                case PlyScalar::kI16:
                    return static_cast<double>(static_cast<std::int16_t>(detail::read_u16_le(p)));
                case PlyScalar::kU16:
                    return static_cast<double>(detail::read_u16_le(p));
                case PlyScalar::kI32:
                    return static_cast<double>(static_cast<std::int32_t>(detail::read_u32_le(p)));
                case PlyScalar::kU32:
                    return static_cast<double>(detail::read_u32_le(p));
                case PlyScalar::kF32:
                    return static_cast<double>(detail::read_f32_le(p));
                case PlyScalar::kF64:
                    return detail::read_f64_le(p);
                default:
                    return 0.0;
            }
        }
        switch (t) {
            case PlyScalar::kI8:
                return static_cast<double>(static_cast<std::int8_t>(p[0]));
            case PlyScalar::kU8:
                return static_cast<double>(p[0]);
            case PlyScalar::kI16:
                return static_cast<double>(static_cast<std::int16_t>(detail::read_u16_be(p)));
            case PlyScalar::kU16:
                return static_cast<double>(detail::read_u16_be(p));
            case PlyScalar::kI32:
                return static_cast<double>(static_cast<std::int32_t>(detail::read_u32_be(p)));
            case PlyScalar::kU32:
                return static_cast<double>(detail::read_u32_be(p));
            case PlyScalar::kF32:
                return static_cast<double>(detail::read_f32_be(p));
            case PlyScalar::kF64:
                return detail::read_f64_be(p);
            default:
                return 0.0;
        }
    };

    struct VertProp {
        PlyScalar type = PlyScalar::kNone;
        std::string name;
    };

    bool is_binary = false;
    bool is_big_endian = false;
    bool is_ascii = false;
    std::size_t n_verts = 0;
    std::size_t n_faces = 0;
    std::vector<VertProp> vprops;
    PlyScalar face_count_type = PlyScalar::kU8;
    PlyScalar face_idx_type = PlyScalar::kI32;

    enum class Elem { kNone, kVert, kFace, kOther };
    Elem cur_elem = Elem::kNone;

    const char* p = reinterpret_cast<const char*>(data);
    const char* end = p + size;
    const std::uint8_t* body = nullptr;

    while (p < end) {
        const char* line_end = p;
        while (line_end < end && *line_end != '\n') ++line_end;
        std::string_view line(p, static_cast<std::size_t>(line_end - p));
        if (!line.empty() && line.back() == '\r') line.remove_suffix(1);

        // Split whitespace tokens
        std::vector<std::string_view> tok;
        std::size_t i = 0;
        while (i < line.size()) {
            while (i < line.size() && std::isspace(static_cast<unsigned char>(line[i]))) ++i;
            const std::size_t st = i;
            while (i < line.size() && !std::isspace(static_cast<unsigned char>(line[i]))) ++i;
            if (i > st) tok.push_back(line.substr(st, i - st));
        }

        if (!tok.empty()) {
            if (tok[0] == "end_header") {
                body = reinterpret_cast<const std::uint8_t*>(line_end < end ? line_end + 1 : end);
                break;
            }
            if (tok[0] == "format" && tok.size() >= 2) {
                if (tok[1] == "ascii")
                    is_ascii = true;
                else if (tok[1] == "binary_little_endian") {
                    is_binary = true;
                    is_big_endian = false;
                } else if (tok[1] == "binary_big_endian") {
                    is_binary = true;
                    is_big_endian = true;
                } else
                    return res;
            } else if (tok[0] == "element" && tok.size() >= 3) {
                if (tok[1] == "vertex") {
                    cur_elem = Elem::kVert;
                    n_verts = static_cast<std::size_t>(
                        std::strtoull(std::string(tok[2]).c_str(), nullptr, 10));
                } else if (tok[1] == "face") {
                    cur_elem = Elem::kFace;
                    n_faces = static_cast<std::size_t>(
                        std::strtoull(std::string(tok[2]).c_str(), nullptr, 10));
                } else {
                    cur_elem = Elem::kOther;
                }
            } else if (tok[0] == "property") {
                if (cur_elem == Elem::kVert && tok.size() >= 3 && tok[1] != "list") {
                    vprops.push_back({parse_type(tok[1]), std::string(tok[2])});
                } else if (cur_elem == Elem::kFace && tok.size() >= 5 && tok[1] == "list") {
                    face_count_type = parse_type(tok[2]);
                    face_idx_type = parse_type(tok[3]);
                }
            }
        }
        p = (line_end < end) ? (line_end + 1) : end;
    }

    if (!body || (!is_ascii && !is_binary) || n_verts == 0 || n_faces == 0) return res;

    int ix = -1, iy = -1, iz = -1, ir = -1, ig = -1, ib = -1;
    for (int k = 0; k < static_cast<int>(vprops.size()); ++k) {
        if (vprops[static_cast<std::size_t>(k)].name == "x")
            ix = k;
        else if (vprops[static_cast<std::size_t>(k)].name == "y")
            iy = k;
        else if (vprops[static_cast<std::size_t>(k)].name == "z")
            iz = k;
        else if (vprops[static_cast<std::size_t>(k)].name == "red")
            ir = k;
        else if (vprops[static_cast<std::size_t>(k)].name == "green")
            ig = k;
        else if (vprops[static_cast<std::size_t>(k)].name == "blue")
            ib = k;
    }
    if (ix < 0 || iy < 0 || iz < 0) return res;
    const bool has_col = (ir >= 0 && ig >= 0 && ib >= 0);

    const std::size_t body_rem = static_cast<std::size_t>((data + size) - body);
    if (is_binary) {
        std::size_t v_stride = 0;
        for (const auto& vp : vprops) {
            const std::size_t sb = scalar_bytes(vp.type);
            if (sb == 0) return res;
            v_stride += sb;
        }
        const std::size_t cnt_b_chk = scalar_bytes(face_count_type);
        const std::size_t idx_b_chk = scalar_bytes(face_idx_type);
        if (v_stride == 0 || cnt_b_chk == 0 || idx_b_chk == 0) return res;
        if (n_verts > body_rem / v_stride) return res;
        const std::size_t face_rem = body_rem - n_verts * v_stride;
        if (n_faces > face_rem / cnt_b_chk) return res;
    } else {
        // ASCII PLY requires at least 5 bytes per vertex ("0 0 0") and 5 bytes per face ("3 0 1 2")
        if (n_verts > body_rem / 5u || n_faces > body_rem / 5u) return res;
    }

    res.mesh.vertices.resize(n_verts);
    if (has_col) res.vertex_colors.resize(n_verts, {0.5f, 0.5f, 0.5f});
    res.mesh.triangles.reserve(n_faces);

    if (is_binary) {
        res.format = is_big_endian ? "ply_bin_be" : "ply_bin";
        const std::uint8_t* cur = body;
        const std::uint8_t* bend = data + size;

        for (std::size_t vi = 0; vi < n_verts; ++vi) {
            double x = 0, y = 0, z = 0;
            float cr = 0, cg = 0, cb = 0;
            for (int k = 0; k < static_cast<int>(vprops.size()); ++k) {
                const PlyScalar tp = vprops[static_cast<std::size_t>(k)].type;
                const std::size_t sb = scalar_bytes(tp);
                if (sb == 0 || static_cast<std::size_t>(bend - cur) < sb) return res;
                const double val = read_scalar(cur, tp, is_big_endian);
                cur += sb;
                if (k == ix)
                    x = val;
                else if (k == iy)
                    y = val;
                else if (k == iz)
                    z = val;
                else if (k == ir)
                    cr = (tp == PlyScalar::kU8) ? static_cast<float>(val / 255.0)
                                                : static_cast<float>(val);
                else if (k == ig)
                    cg = (tp == PlyScalar::kU8) ? static_cast<float>(val / 255.0)
                                                : static_cast<float>(val);
                else if (k == ib)
                    cb = (tp == PlyScalar::kU8) ? static_cast<float>(val / 255.0)
                                                : static_cast<float>(val);
            }
            res.mesh.vertices[vi] = {x, y, z};
            if (has_col) res.vertex_colors[vi] = {cr, cg, cb};
        }

        const std::size_t cnt_b = scalar_bytes(face_count_type);
        const std::size_t idx_b = scalar_bytes(face_idx_type);
        if (cnt_b == 0 || idx_b == 0) return res;
        std::vector<std::uint32_t> fidx;
        for (std::size_t fi = 0; fi < n_faces; ++fi) {
            if (static_cast<std::size_t>(bend - cur) < cnt_b) return res;
            const std::size_t cnt =
                static_cast<std::size_t>(read_scalar(cur, face_count_type, is_big_endian));
            cur += cnt_b;
            if (static_cast<std::size_t>(bend - cur) < cnt * idx_b) return res;
            fidx.resize(cnt);
            for (std::size_t k = 0; k < cnt; ++k) {
                fidx[k] =
                    static_cast<std::uint32_t>(read_scalar(cur, face_idx_type, is_big_endian));
                cur += idx_b;
            }
            for (std::size_t k = 1; k + 1 < cnt; ++k) {
                if (fidx[0] < n_verts && fidx[k] < n_verts && fidx[k + 1] < n_verts) {
                    res.mesh.triangles.push_back({fidx[0], fidx[k], fidx[k + 1]});
                }
            }
        }
    } else {
        res.format = "ply_ascii";
        const char* cur = reinterpret_cast<const char*>(body);
        for (std::size_t vi = 0; vi < n_verts; ++vi) {
            double x = 0, y = 0, z = 0;
            float cr = 0, cg = 0, cb = 0;
            for (int k = 0; k < static_cast<int>(vprops.size()); ++k) {
                double val = 0.0;
                if (!detail::parse_double_token(cur, end, val)) return res;
                if (k == ix)
                    x = val;
                else if (k == iy)
                    y = val;
                else if (k == iz)
                    z = val;
                else if (k == ir)
                    cr = static_cast<float>(val > 1.0 ? val / 255.0 : val);
                else if (k == ig)
                    cg = static_cast<float>(val > 1.0 ? val / 255.0 : val);
                else if (k == ib)
                    cb = static_cast<float>(val > 1.0 ? val / 255.0 : val);
            }
            res.mesh.vertices[vi] = {x, y, z};
            if (has_col) res.vertex_colors[vi] = {cr, cg, cb};
        }
        std::vector<std::uint32_t> fidx;
        for (std::size_t fi = 0; fi < n_faces; ++fi) {
            std::int64_t cnt = 0;
            if (!detail::parse_int64_token(cur, end, cnt) || cnt < 3) return res;
            fidx.resize(static_cast<std::size_t>(cnt));
            for (std::int64_t k = 0; k < cnt; ++k) {
                std::int64_t idx = 0;
                if (!detail::parse_int64_token(cur, end, idx) || idx < 0 ||
                    static_cast<std::size_t>(idx) >= n_verts) {
                    return res;
                }
                fidx[static_cast<std::size_t>(k)] = static_cast<std::uint32_t>(idx);
            }
            for (std::size_t k = 1; k + 1 < fidx.size(); ++k) {
                res.mesh.triangles.push_back({fidx[0], fidx[k], fidx[k + 1]});
            }
        }
    }

    res.ok = !res.mesh.vertices.empty() && !res.mesh.triangles.empty();
    return res;
}

// ============================================================================
// 4. glTF 2.0 Binary (.glb) — Zero-Dependency Self-Contained Read / Write
// ============================================================================

inline std::vector<std::uint8_t> write_glb(const ddg::SurfaceMesh& mesh,
                                           const std::vector<std::array<float, 3>>& colors = {}) {
    if (mesh.vertices.empty() || mesh.triangles.empty()) return {};

    const std::size_t nv = mesh.vertices.size();
    const std::size_t ni = mesh.triangles.size() * 3u;
    const bool has_col = (!colors.empty() && colors.size() == nv);
    const std::vector<geom::Vec3d> normals = detail::compute_smooth_normals(mesh);

    // Pack BIN chunk: [POSITIONS (12*nv)] [NORMALS (12*nv)] [optional COLORS (12*nv)] [INDICES
    // (4*ni)]
    std::vector<std::uint8_t> bin;
    const std::size_t pos_bytes = nv * 12u;
    const std::size_t nrm_bytes = nv * 12u;
    const std::size_t col_bytes = has_col ? (nv * 12u) : 0u;
    const std::size_t idx_bytes = ni * 4u;
    bin.reserve(pos_bytes + nrm_bytes + col_bytes + idx_bytes + 4u);

    std::array<float, 3> pmin{1e30f, 1e30f, 1e30f};
    std::array<float, 3> pmax{-1e30f, -1e30f, -1e30f};
    for (const auto& v : mesh.vertices) {
        const float fx = static_cast<float>(v.x);
        const float fy = static_cast<float>(v.y);
        const float fz = static_cast<float>(v.z);
        pmin[0] = std::min(pmin[0], fx);
        pmin[1] = std::min(pmin[1], fy);
        pmin[2] = std::min(pmin[2], fz);
        pmax[0] = std::max(pmax[0], fx);
        pmax[1] = std::max(pmax[1], fy);
        pmax[2] = std::max(pmax[2], fz);
        detail::append_f32_le(bin, fx);
        detail::append_f32_le(bin, fy);
        detail::append_f32_le(bin, fz);
    }
    for (const auto& n : normals) {
        detail::append_f32_le(bin, static_cast<float>(n.x));
        detail::append_f32_le(bin, static_cast<float>(n.y));
        detail::append_f32_le(bin, static_cast<float>(n.z));
    }
    if (has_col) {
        for (const auto& c : colors) {
            detail::append_f32_le(bin, c[0]);
            detail::append_f32_le(bin, c[1]);
            detail::append_f32_le(bin, c[2]);
        }
    }
    for (const auto& t : mesh.triangles) {
        detail::append_u32_le(bin, t[0]);
        detail::append_u32_le(bin, t[1]);
        detail::append_u32_le(bin, t[2]);
    }
    while ((bin.size() % 4u) != 0) bin.push_back(0u);

    const std::size_t nrm_off = pos_bytes;
    const std::size_t col_off = nrm_off + nrm_bytes;
    const std::size_t idx_off = col_off + col_bytes;

    char minmax_buf[256];
    std::snprintf(
        minmax_buf, sizeof(minmax_buf), "\"min\":[%.7g,%.7g,%.7g],\"max\":[%.7g,%.7g,%.7g]",
        static_cast<double>(pmin[0]), static_cast<double>(pmin[1]), static_cast<double>(pmin[2]),
        static_cast<double>(pmax[0]), static_cast<double>(pmax[1]), static_cast<double>(pmax[2]));

    std::string json;
    json.reserve(1024);
    json += "{\"asset\":{\"version\":\"2.0\",\"generator\":\"Krisite Exact 3D Geometry\"},";
    json += "\"scene\":0,\"scenes\":[{\"nodes\":[0]}],";
    json += "\"nodes\":[{\"mesh\":0,\"name\":\"KrisiteMesh\"}],";
    json +=
        "\"materials\":[{\"pbrMetallicRoughness\":{\"baseColorFactor\":[0.35,0.68,0.96,1.0],"
        "\"metallicFactor\":0.12,\"roughnessFactor\":0.42}}],";
    json += "\"meshes\":[{\"primitives\":[{\"attributes\":{\"POSITION\":0,\"NORMAL\":1";
    if (has_col) json += ",\"COLOR_0\":2";
    json += "},\"indices\":";
    json += has_col ? "3" : "2";
    json += ",\"material\":0}]}],";
    json += "\"buffers\":[{\"byteLength\":" + std::to_string(bin.size()) + "}],";
    json += "\"bufferViews\":[";
    json += "{\"buffer\":0,\"byteOffset\":0,\"byteLength\":" + std::to_string(pos_bytes) +
            ",\"target\":34962},";
    json += "{\"buffer\":0,\"byteOffset\":" + std::to_string(nrm_off) +
            ",\"byteLength\":" + std::to_string(nrm_bytes) + ",\"target\":34962},";
    if (has_col) {
        json += "{\"buffer\":0,\"byteOffset\":" + std::to_string(col_off) +
                ",\"byteLength\":" + std::to_string(col_bytes) + ",\"target\":34962},";
    }
    json += "{\"buffer\":0,\"byteOffset\":" + std::to_string(idx_off) +
            ",\"byteLength\":" + std::to_string(idx_bytes) + ",\"target\":34963}],";
    json += "\"accessors\":[";
    json += "{\"bufferView\":0,\"componentType\":5126,\"count\":" + std::to_string(nv) +
            ",\"type\":\"VEC3\"," + minmax_buf + "},";
    json += "{\"bufferView\":1,\"componentType\":5126,\"count\":" + std::to_string(nv) +
            ",\"type\":\"VEC3\"},";
    if (has_col) {
        json += "{\"bufferView\":2,\"componentType\":5126,\"count\":" + std::to_string(nv) +
                ",\"type\":\"VEC3\"},";
    }
    json += "{\"bufferView\":" + std::string(has_col ? "3" : "2") +
            ",\"componentType\":5125,\"count\":" + std::to_string(ni) + ",\"type\":\"SCALAR\"}]}";
    while ((json.size() % 4u) != 0) json.push_back(' ');

    const std::uint32_t total_len =
        static_cast<std::uint32_t>(12u + 8u + json.size() + 8u + bin.size());
    std::vector<std::uint8_t> out;
    out.reserve(total_len);
    detail::append_u32_le(out, 0x46546C67u);  // "glTF"
    detail::append_u32_le(out, 2u);           // version 2
    detail::append_u32_le(out, total_len);
    detail::append_u32_le(out, static_cast<std::uint32_t>(json.size()));
    detail::append_u32_le(out, 0x4E4F534Au);  // "JSON"
    out.insert(out.end(), json.begin(), json.end());
    detail::append_u32_le(out, static_cast<std::uint32_t>(bin.size()));
    detail::append_u32_le(out, 0x004E4942u);  // "BIN\0"
    out.insert(out.end(), bin.begin(), bin.end());
    return out;
}

inline MeshIoResult read_glb(const std::uint8_t* data, std::size_t size) {
    MeshIoResult res;
    res.format = "glb";
    if (!data || size < 28) return res;
    if (detail::read_u32_le(data) != 0x46546C67u || detail::read_u32_le(data + 4) != 2u) {
        return res;
    }

    std::size_t off = 12;
    std::string_view json;
    const std::uint8_t* bin = nullptr;
    std::size_t bin_len = 0;

    while (off + 8 <= size) {
        const std::uint32_t clen = detail::read_u32_le(data + off);
        const std::uint32_t ctype = detail::read_u32_le(data + off + 4);
        off += 8;
        if (clen > size - off) return res;
        if (ctype == 0x4E4F534Au) {
            json = std::string_view(reinterpret_cast<const char*>(data + off), clen);
        } else if (ctype == 0x004E4942u) {
            bin = data + off;
            bin_len = clen;
        }
        off += clen;
    }
    if (json.empty() || !bin) return res;

    // Minimal zero-dep JSON array-of-objects scanner for bufferViews, accessors, and first
    // primitive
    auto find_int_field = [](std::string_view obj, std::string_view key, int def_val) -> int {
        const std::string pat = "\"" + std::string(key) + "\"";
        const std::size_t pos = obj.find(pat);
        if (pos == std::string_view::npos) return def_val;
        const std::size_t colon = obj.find(':', pos + pat.size());
        if (colon == std::string_view::npos) return def_val;
        const char* s = obj.data() + colon + 1;
        const char* e = obj.data() + obj.size();
        std::int64_t v = def_val;
        if (detail::parse_int64_token(s, e, v)) return static_cast<int>(v);
        return def_val;
    };

    auto extract_array_objects = [](std::string_view doc,
                                    std::string_view key) -> std::vector<std::string_view> {
        std::vector<std::string_view> objs;
        const std::string pat = "\"" + std::string(key) + "\"";
        const std::size_t kp = doc.find(pat);
        if (kp == std::string_view::npos) return objs;
        const std::size_t lb = doc.find('[', kp + pat.size());
        if (lb == std::string_view::npos) return objs;
        int depth = 0;
        std::size_t obj_start = std::string_view::npos;
        bool in_str = false;
        for (std::size_t i = lb + 1; i < doc.size(); ++i) {
            const char c = doc[i];
            if (c == '"' && (i == 0 || doc[i - 1] != '\\')) {
                in_str = !in_str;
                continue;
            }
            if (in_str) continue;
            if (c == ']' && depth == 0) break;
            if (c == '{') {
                if (depth == 0) obj_start = i;
                ++depth;
            } else if (c == '}') {
                --depth;
                if (depth == 0 && obj_start != std::string_view::npos) {
                    objs.push_back(doc.substr(obj_start, i - obj_start + 1));
                    obj_start = std::string_view::npos;
                }
            }
        }
        return objs;
    };

    struct BvInfo {
        std::size_t byte_offset = 0;
        std::size_t byte_length = 0;
        std::size_t byte_stride = 0;
    };
    struct AccInfo {
        int bv = -1;
        std::size_t byte_offset = 0;
        int comp_type = 0;
        std::size_t count = 0;
    };

    std::vector<BvInfo> bvs;
    for (auto o : extract_array_objects(json, "bufferViews")) {
        bvs.push_back({static_cast<std::size_t>(std::max(0, find_int_field(o, "byteOffset", 0))),
                       static_cast<std::size_t>(std::max(0, find_int_field(o, "byteLength", 0))),
                       static_cast<std::size_t>(std::max(0, find_int_field(o, "byteStride", 0)))});
    }
    std::vector<AccInfo> accs;
    for (auto o : extract_array_objects(json, "accessors")) {
        accs.push_back({find_int_field(o, "bufferView", -1),
                        static_cast<std::size_t>(std::max(0, find_int_field(o, "byteOffset", 0))),
                        find_int_field(o, "componentType", 0),
                        static_cast<std::size_t>(std::max(0, find_int_field(o, "count", 0)))});
    }

    const auto prims = extract_array_objects(json, "primitives");
    if (prims.empty()) return res;
    const int pos_acc = find_int_field(prims[0], "POSITION", -1);
    const int idx_acc = find_int_field(prims[0], "indices", -1);
    if (pos_acc < 0 || static_cast<std::size_t>(pos_acc) >= accs.size()) return res;

    const AccInfo& pa = accs[static_cast<std::size_t>(pos_acc)];
    if (pa.bv < 0 || static_cast<std::size_t>(pa.bv) >= bvs.size() || pa.comp_type != 5126 ||
        pa.count == 0) {
        return res;
    }
    const BvInfo& pbv = bvs[static_cast<std::size_t>(pa.bv)];
    const std::size_t p_stride = (pbv.byte_stride >= 12) ? pbv.byte_stride : 12u;
    if (pbv.byte_offset > bin_len || pa.byte_offset > bin_len - pbv.byte_offset) return res;
    const std::size_t p_base = pbv.byte_offset + pa.byte_offset;
    const std::size_t p_rem = bin_len - p_base;
    if (p_rem < 12u || (pa.count - 1u) > (p_rem - 12u) / p_stride) return res;

    res.mesh.vertices.resize(pa.count);
    for (std::size_t i = 0; i < pa.count; ++i) {
        const std::uint8_t* vp = bin + p_base + i * p_stride;
        res.mesh.vertices[i] = {static_cast<double>(detail::read_f32_le(vp)),
                                static_cast<double>(detail::read_f32_le(vp + 4)),
                                static_cast<double>(detail::read_f32_le(vp + 8))};
    }

    if (idx_acc >= 0 && static_cast<std::size_t>(idx_acc) < accs.size()) {
        const AccInfo& ia = accs[static_cast<std::size_t>(idx_acc)];
        if (ia.bv < 0 || static_cast<std::size_t>(ia.bv) >= bvs.size() || ia.count < 3) return res;
        const BvInfo& ibv = bvs[static_cast<std::size_t>(ia.bv)];
        const std::size_t elem_b =
            (ia.comp_type == 5121)
                ? 1u
                : ((ia.comp_type == 5123) ? 2u : (ia.comp_type == 5125 ? 4u : 0u));
        if (elem_b == 0) return res;
        if (ibv.byte_offset > bin_len || ia.byte_offset > bin_len - ibv.byte_offset) return res;
        const std::size_t i_base = ibv.byte_offset + ia.byte_offset;
        if (ia.count > (bin_len - i_base) / elem_b) return res;

        auto get_i = [&](std::size_t k) -> std::uint32_t {
            const std::uint8_t* ip = bin + i_base + k * elem_b;
            if (elem_b == 1) return ip[0];
            if (elem_b == 2) return detail::read_u16_le(ip);
            return detail::read_u32_le(ip);
        };
        res.mesh.triangles.reserve(ia.count / 3u);
        for (std::size_t k = 0; k + 2 < ia.count; k += 3) {
            const std::uint32_t a = get_i(k);
            const std::uint32_t b = get_i(k + 1);
            const std::uint32_t c = get_i(k + 2);
            if (a < pa.count && b < pa.count && c < pa.count && a != b && b != c && c != a) {
                res.mesh.triangles.push_back({a, b, c});
            }
        }
    } else {
        // Non-indexed glTF triangles
        res.mesh.triangles.reserve(pa.count / 3u);
        for (std::size_t k = 0; k + 2 < pa.count; k += 3) {
            res.mesh.triangles.push_back({static_cast<std::uint32_t>(k),
                                          static_cast<std::uint32_t>(k + 1),
                                          static_cast<std::uint32_t>(k + 2)});
        }
    }

    res.ok = !res.mesh.vertices.empty() && !res.mesh.triangles.empty();
    return res;
}

// ============================================================================
// 5. Auto-Detect Format Loader & File Helpers
// ============================================================================

inline MeshIoResult read_mesh_bytes(const std::uint8_t* data, std::size_t size,
                                    std::string_view filename_hint = "") {
    if (!data || size < 4) return {};
    if (size >= 12 && detail::read_u32_le(data) == 0x46546C67u) {
        return read_glb(data, size);
    }
    if (size >= 4 && std::memcmp(data, "ply", 3) == 0 && (data[3] == '\n' || data[3] == '\r')) {
        return read_ply_bytes(data, size);
    }
    // Check extension hint for STL vs OBJ
    std::string ext;
    const std::size_t dot = filename_hint.rfind('.');
    if (dot != std::string_view::npos) {
        for (char c : filename_hint.substr(dot + 1)) {
            ext.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(c))));
        }
    }
    if (ext == "stl") return read_stl_bytes(data, size, true);
    if (ext == "obj") {
        return read_obj_string(std::string_view(reinterpret_cast<const char*>(data), size));
    }
    if (ext == "ply") return read_ply_bytes(data, size);
    if (ext == "glb") return read_glb(data, size);

    // Heuristic fallback without extension: binary STL exact size match -> ASCII STL -> OBJ
    if (size >= 84) {
        const std::uint32_t nt = detail::read_u32_le(data + 80);
        if (static_cast<std::uint64_t>(84) + static_cast<std::uint64_t>(nt) * 50u == size &&
            nt > 0) {
            return read_stl_bytes(data, size, true);
        }
    }
    if (size >= 6 && std::memcmp(data, "solid ", 6) == 0) {
        MeshIoResult stl = read_stl_bytes(data, size, true);
        if (stl.ok) return stl;
    }
    return read_obj_string(std::string_view(reinterpret_cast<const char*>(data), size));
}

inline bool write_bytes_file(const std::string& path, const std::uint8_t* data, std::size_t size) {
    std::ofstream f(path, std::ios::binary | std::ios::trunc);
    if (!f) return false;
    f.write(reinterpret_cast<const char*>(data), static_cast<std::streamsize>(size));
    return f.good();
}

inline bool read_bytes_file(const std::string& path, std::vector<std::uint8_t>& out) {
    std::ifstream f(path, std::ios::binary | std::ios::ate);
    if (!f) return false;
    const std::streamoff sz = f.tellg();
    if (sz < 0) return false;
    out.resize(static_cast<std::size_t>(sz));
    f.seekg(0, std::ios::beg);
    if (sz > 0) {
        f.read(reinterpret_cast<char*>(out.data()), sz);
    }
    return f.good();
}

}  // namespace krisite::io

#endif  // KRISITE_IO_MESH_IO_HPP
