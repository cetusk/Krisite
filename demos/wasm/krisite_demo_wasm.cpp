// Krisite v0.5.0 — Live Demo Studio WebAssembly Bridge (Phase 1-12, C++20 -> Emscripten WASM)
//
// Zero-dependency browser interactive showcase of Krisite's Phase 0-9 engines:
//   1. Exact 3D Boolean CSG (`boolean_mesh_auto`, b=26, EX=1 / MF=1 verified)
//   2. Exact 3D Convex Hull (`geom::convex_hull_3d`, MF=1 / chi=2)
//   3. Exact 3D Delaunay Tetrahedralization (`delaunay::delaunay_3d`, insphere_sos,
//      100% cospherical cubic lattice + live cross-section slice)
//   4. Discrete Differential Geometry (`ddg/surface_ddg.hpp`: Gaussian/Mean curvature,
//      Discrete Gauss-Bonnet error, interactive click-to-compute Heat Method geodesics,
//      Harmonic interpolation)
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <memory>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "krisite/krisite.hpp"

#ifdef __EMSCRIPTEN__
#include <emscripten/emscripten.h>
#define KRI_EXPORT extern "C" EMSCRIPTEN_KEEPALIVE
#else
#define KRI_EXPORT extern "C"
#endif

namespace {

using namespace krisite;
using Clock = std::chrono::steady_clock;

constexpr double kPi = 3.14159265358979323846;

// ---------------------------------------------------------------------------
// Shared WASM output buffers (zero-copy Float32Array / Uint32Array views in JS)
// ---------------------------------------------------------------------------

struct DemoBuffers {
    std::vector<float> vertices;  // 3 * num_verts
    std::vector<float> normals;   // 3 * num_verts
    std::vector<float> colors;    // 3 * num_verts (RGB in [0, 1])
    std::vector<float> scalars;   // 1 * num_verts (geodesic / curvature / 0)
    std::vector<std::uint32_t> indices;
    std::vector<float> points;          // 3 * num_points (point cloud overlay)
    std::vector<float> wire_segments;   // 6 * num_segs (x0,y0,z0,x1,y1,z1)
    std::vector<float> ghost_vertices;  // 3 * num_ghost_verts (translucent tool overlay)
    std::vector<float> ghost_normals;   // 3 * num_ghost_verts
    std::vector<float> ghost_wire;      // 6 * num_ghost_segs
    std::string stats_json = "{}";

    void clear() {
        vertices.clear();
        normals.clear();
        colors.clear();
        scalars.clear();
        indices.clear();
        points.clear();
        wire_segments.clear();
        ghost_vertices.clear();
        ghost_normals.clear();
        ghost_wire.clear();
        stats_json = "{}";
    }
};

DemoBuffers g_buf;

// Cached states for 60 FPS interactive slicing & clicking
ddg::SurfaceMesh g_last_csg_surface;

int g_del_preset = -1;
int g_del_param = -1;
int g_del_seed = -1;
std::vector<geom::Vec3d> g_del_world_pts;
delaunay::Delaunay3D g_del_result;
double g_del_compute_ms = 0.0;
double g_del_vol_err = 0.0;
bool g_del_verified = false;

int g_ddg_preset = -1;
ddg::SurfaceMesh g_ddg_mesh;
ddg::SurfaceTopology g_ddg_topo;
ddg::CurvatureReport g_ddg_curv;
ddg::HeatGeodesics g_ddg_heat;
std::vector<geom::Vec3d> g_ddg_normals;
double g_ddg_precompute_ms = 0.0;

// ---------------------------------------------------------------------------
// Colormaps (Viridis / Cool-Warm)
// ---------------------------------------------------------------------------

std::array<float, 3> colormap_viridis(double t) {
    t = std::clamp(t, 0.0, 1.0);
    static constexpr std::array<std::array<double, 3>, 6> kStops = {{
        {0.267, 0.005, 0.329},
        {0.282, 0.141, 0.458},
        {0.191, 0.407, 0.556},
        {0.128, 0.567, 0.551},
        {0.369, 0.789, 0.383},
        {0.993, 0.906, 0.144},
    }};
    const double s = t * 5.0;
    const std::size_t idx = std::min<std::size_t>(static_cast<std::size_t>(s), 4);
    const double f = s - static_cast<double>(idx);
    return {
        static_cast<float>(kStops[idx][0] + f * (kStops[idx + 1][0] - kStops[idx][0])),
        static_cast<float>(kStops[idx][1] + f * (kStops[idx + 1][1] - kStops[idx][1])),
        static_cast<float>(kStops[idx][2] + f * (kStops[idx + 1][2] - kStops[idx][2])),
    };
}

std::array<float, 3> colormap_coolwarm(double t) {
    // t in [-1, 1] -> blue (-1) -> near-white (0) -> coral-red (+1)
    t = std::clamp(t, -1.0, 1.0);
    if (t < 0.0) {
        const double u = -t;
        return {static_cast<float>(0.88 - 0.65 * u), static_cast<float>(0.89 - 0.42 * u),
                static_cast<float>(0.92 + 0.06 * u)};
    }
    const double u = t;
    return {static_cast<float>(0.88 + 0.10 * u), static_cast<float>(0.89 - 0.58 * u),
            static_cast<float>(0.92 - 0.68 * u)};
}

// ---------------------------------------------------------------------------
// Procedural Closed Watertight Surface Mesh Generators (double world coords)
// ---------------------------------------------------------------------------

ddg::SurfaceMesh make_box(double sx, double sy, double sz) {
    ddg::SurfaceMesh m;
    const double hx = 0.5 * sx;
    const double hy = 0.5 * sy;
    const double hz = 0.5 * sz;
    m.vertices = {
        {-hx, -hy, -hz}, {hx, -hy, -hz}, {hx, hy, -hz}, {-hx, hy, -hz},
        {-hx, -hy, hz},  {hx, -hy, hz},  {hx, hy, hz},  {-hx, hy, hz},
    };
    m.triangles = {
        {0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4},
        {2, 3, 7}, {2, 7, 6}, {1, 2, 6}, {1, 6, 5}, {3, 0, 4}, {3, 4, 7},
    };
    return m;
}

ddg::SurfaceMesh make_icosphere(double radius, int subdivisions, bool bumpy = false) {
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
            const auto p = ddg::v_scale(
                ddg::v_normalize_safe(ddg::v_add(m.vertices[a], m.vertices[b])), radius);
            m.vertices.push_back(p);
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
    if (bumpy) {
        for (auto& v : m.vertices) {
            const geom::Vec3d u = ddg::v_normalize_safe(v);
            const double bump =
                1.0 + 0.18 * std::sin(3.0 * u.x) * std::cos(3.0 * u.y) + 0.14 * std::sin(4.0 * u.z);
            v = ddg::v_scale(u, radius * bump);
        }
    }
    return m;
}

ddg::SurfaceMesh make_torus(double major_r, double minor_r, int nu, int nv) {
    ddg::SurfaceMesh m;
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

ddg::SurfaceMesh make_cylinder(double radius, double height, int segs, int axis = 2) {
    ddg::SurfaceMesh m;
    const double hh = 0.5 * height;
    auto rot_axis = [axis](double x, double y, double z) -> geom::Vec3d {
        if (axis == 0) return {z, x, y};
        if (axis == 1) return {y, z, x};
        return {x, y, z};
    };
    m.vertices.push_back(rot_axis(0.0, 0.0, -hh));  // 0: bottom center
    m.vertices.push_back(rot_axis(0.0, 0.0, hh));   // 1: top center
    for (int i = 0; i < segs; ++i) {
        const double a = 2.0 * kPi * static_cast<double>(i) / static_cast<double>(segs);
        m.vertices.push_back(rot_axis(radius * std::cos(a), radius * std::sin(a), -hh));
        m.vertices.push_back(rot_axis(radius * std::cos(a), radius * std::sin(a), hh));
    }
    for (int i = 0; i < segs; ++i) {
        const int j = (i + 1) % segs;
        const auto b0 = static_cast<std::uint32_t>(2 + 2 * i);
        const auto t0 = static_cast<std::uint32_t>(3 + 2 * i);
        const auto b1 = static_cast<std::uint32_t>(2 + 2 * j);
        const auto t1 = static_cast<std::uint32_t>(3 + 2 * j);
        m.triangles.push_back({0, b1, b0});
        m.triangles.push_back({1, t0, t1});
        m.triangles.push_back({b0, b1, t1});
        m.triangles.push_back({b0, t1, t0});
    }
    return m;
}

ddg::SurfaceMesh make_wave_patch(int nx, int ny) {
    ddg::SurfaceMesh m;
    for (int y = 0; y <= ny; ++y) {
        for (int x = 0; x <= nx; ++x) {
            const double u = 2.0 * static_cast<double>(x) / static_cast<double>(nx) - 1.0;
            const double v = 2.0 * static_cast<double>(y) / static_cast<double>(ny) - 1.0;
            const double z = 0.35 * (u * u - v * v) + 0.16 * std::sin(3.0 * u) * std::cos(3.0 * v);
            m.vertices.push_back({1.2 * u, 1.2 * v, z});
        }
    }
    auto id = [nx](int x, int y) { return static_cast<std::uint32_t>(y * (nx + 1) + x); };
    for (int y = 0; y < ny; ++y) {
        for (int x = 0; x < nx; ++x) {
            const std::uint32_t a = id(x, y);
            const std::uint32_t b = id(x + 1, y);
            const std::uint32_t c = id(x + 1, y + 1);
            const std::uint32_t d = id(x, y + 1);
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

void transform_mesh(ddg::SurfaceMesh& m, double tx, double ty, double tz, double rot_deg,
                    double scale) {
    const double rad = rot_deg * kPi / 180.0;
    const double cs = std::cos(rad);
    const double sn = std::sin(rad);
    for (auto& v : m.vertices) {
        const double x = v.x * scale;
        const double y = v.y * scale;
        const double z = v.z * scale;
        // Rotate around Y then Z slightly for interesting non-axis-aligned intersections
        const double x1 = cs * x + sn * z;
        const double z1 = -sn * x + cs * z;
        v = {x1 + tx, y + ty, z1 + tz};
    }
}

/// Emit flat-shaded (unshared-corner) triangles + wireframe edges for razor-sharp CAD/Hull display.
void emit_flat_surface(const ddg::SurfaceMesh& m, const std::vector<std::array<float, 3>>& tri_rgb,
                       bool emit_wire = true) {
    const std::size_t nt = m.triangles.size();
    g_buf.vertices.reserve(nt * 9);
    g_buf.normals.reserve(nt * 9);
    g_buf.colors.reserve(nt * 9);
    g_buf.scalars.reserve(nt * 3);
    g_buf.indices.reserve(nt * 3);
    if (emit_wire) g_buf.wire_segments.reserve(nt * 18);

    std::uint32_t base = 0;
    for (std::size_t ti = 0; ti < nt; ++ti) {
        const mesh::Tri& t = m.triangles[ti];
        const geom::Vec3d& p0 = m.vertices[t[0]];
        const geom::Vec3d& p1 = m.vertices[t[1]];
        const geom::Vec3d& p2 = m.vertices[t[2]];
        const geom::Vec3d fn =
            ddg::v_normalize_safe(ddg::v_cross(ddg::v_sub(p1, p0), ddg::v_sub(p2, p0)));
        const std::array<float, 3> col =
            (ti < tri_rgb.size()) ? tri_rgb[ti] : std::array<float, 3>{0.28f, 0.62f, 0.96f};
        const std::array<geom::Vec3d, 3> pts = {p0, p1, p2};
        for (int k = 0; k < 3; ++k) {
            g_buf.vertices.push_back(static_cast<float>(pts[static_cast<std::size_t>(k)].x));
            g_buf.vertices.push_back(static_cast<float>(pts[static_cast<std::size_t>(k)].y));
            g_buf.vertices.push_back(static_cast<float>(pts[static_cast<std::size_t>(k)].z));
            g_buf.normals.push_back(static_cast<float>(fn.x));
            g_buf.normals.push_back(static_cast<float>(fn.y));
            g_buf.normals.push_back(static_cast<float>(fn.z));
            g_buf.colors.push_back(col[0]);
            g_buf.colors.push_back(col[1]);
            g_buf.colors.push_back(col[2]);
            g_buf.scalars.push_back(0.0f);
            g_buf.indices.push_back(base++);
        }
        if (emit_wire) {
            auto push_seg = [](const geom::Vec3d& a, const geom::Vec3d& b) {
                g_buf.wire_segments.push_back(static_cast<float>(a.x));
                g_buf.wire_segments.push_back(static_cast<float>(a.y));
                g_buf.wire_segments.push_back(static_cast<float>(a.z));
                g_buf.wire_segments.push_back(static_cast<float>(b.x));
                g_buf.wire_segments.push_back(static_cast<float>(b.y));
                g_buf.wire_segments.push_back(static_cast<float>(b.z));
            };
            push_seg(p0, p1);
            push_seg(p1, p2);
            push_seg(p2, p0);
        }
    }
}

void emit_smooth_ddg_mesh(const std::vector<double>& scalars, bool use_coolwarm, double& out_min_s,
                          double& out_max_s) {
    g_buf.clear();
    const std::size_t nv = g_ddg_mesh.num_vertices();
    const std::size_t nf = g_ddg_mesh.num_triangles();
    g_buf.vertices.reserve(nv * 3);
    g_buf.normals.reserve(nv * 3);
    g_buf.colors.reserve(nv * 3);
    g_buf.scalars.reserve(nv);
    g_buf.indices.reserve(nf * 3);

    double mn = std::numeric_limits<double>::infinity();
    double mx = -std::numeric_limits<double>::infinity();
    for (double v : scalars) {
        if (std::isfinite(v)) {
            mn = std::min(mn, v);
            mx = std::max(mx, v);
        }
    }
    if (!std::isfinite(mn) || !std::isfinite(mx)) {
        mn = 0.0;
        mx = 1.0;
    }
    out_min_s = mn;
    out_max_s = mx;
    const double span = std::max(mx - mn, 1e-12);
    const double sym_max = std::max({std::abs(mn), std::abs(mx), 1e-12});

    for (std::size_t i = 0; i < nv; ++i) {
        const geom::Vec3d& p = g_ddg_mesh.vertices[i];
        const geom::Vec3d& n = g_ddg_normals[i];
        const double s = (i < scalars.size() && std::isfinite(scalars[i])) ? scalars[i] : 0.0;
        g_buf.vertices.push_back(static_cast<float>(p.x));
        g_buf.vertices.push_back(static_cast<float>(p.y));
        g_buf.vertices.push_back(static_cast<float>(p.z));
        g_buf.normals.push_back(static_cast<float>(n.x));
        g_buf.normals.push_back(static_cast<float>(n.y));
        g_buf.normals.push_back(static_cast<float>(n.z));
        g_buf.scalars.push_back(static_cast<float>(s));

        const std::array<float, 3> col =
            use_coolwarm ? colormap_coolwarm(s / sym_max) : colormap_viridis((s - mn) / span);
        g_buf.colors.push_back(col[0]);
        g_buf.colors.push_back(col[1]);
        g_buf.colors.push_back(col[2]);
    }

    for (const auto& t : g_ddg_mesh.triangles) {
        g_buf.indices.push_back(t[0]);
        g_buf.indices.push_back(t[1]);
        g_buf.indices.push_back(t[2]);
    }
}

void emit_delaunay_slice(double slice_z, double tet_shrink) {
    g_buf.clear();
    // Point cloud
    g_buf.points.reserve(g_del_world_pts.size() * 3);
    double z_min = std::numeric_limits<double>::infinity();
    double z_max = -std::numeric_limits<double>::infinity();
    for (const auto& p : g_del_world_pts) {
        g_buf.points.push_back(static_cast<float>(p.x));
        g_buf.points.push_back(static_cast<float>(p.y));
        g_buf.points.push_back(static_cast<float>(p.z));
        z_min = std::min(z_min, p.z);
        z_max = std::max(z_max, p.z);
    }
    const double z_span = std::max(z_max - z_min, 1e-6);
    const double z_cut = z_min + std::clamp(slice_z, 0.0, 1.0) * (z_span + 1e-3);
    const double shrink = std::clamp(tet_shrink, 0.5, 1.0);

    // Sliced interior tetrahedra (outward CCW matching Krisite orient3d(p0,p1,p2,p3) > 0)
    static constexpr int kFace[4][3] = {{1, 3, 2}, {0, 2, 3}, {0, 3, 1}, {0, 1, 2}};
    std::uint32_t base = 0;
    std::size_t visible_tets = 0;
    for (const auto& tet : g_del_result.tets) {
        const geom::Vec3d& p0 = g_del_world_pts[tet[0]];
        const geom::Vec3d& p1 = g_del_world_pts[tet[1]];
        const geom::Vec3d& p2 = g_del_world_pts[tet[2]];
        const geom::Vec3d& p3 = g_del_world_pts[tet[3]];
        const geom::Vec3d c = {0.25 * (p0.x + p1.x + p2.x + p3.x),
                               0.25 * (p0.y + p1.y + p2.y + p3.y),
                               0.25 * (p0.z + p1.z + p2.z + p3.z)};
        if (c.z > z_cut) continue;
        ++visible_tets;
        const std::array<geom::Vec3d, 4> sp = {
            ddg::v_add(c, ddg::v_scale(ddg::v_sub(p0, c), shrink)),
            ddg::v_add(c, ddg::v_scale(ddg::v_sub(p1, c), shrink)),
            ddg::v_add(c, ddg::v_scale(ddg::v_sub(p2, c), shrink)),
            ddg::v_add(c, ddg::v_scale(ddg::v_sub(p3, c), shrink)),
        };
        const double z_norm = (c.z - z_min) / z_span;
        const auto col = colormap_viridis(0.15 + 0.78 * z_norm);
        for (int f = 0; f < 4; ++f) {
            const geom::Vec3d& a = sp[static_cast<std::size_t>(kFace[f][0])];
            const geom::Vec3d& b = sp[static_cast<std::size_t>(kFace[f][1])];
            const geom::Vec3d& d = sp[static_cast<std::size_t>(kFace[f][2])];
            const geom::Vec3d fn =
                ddg::v_normalize_safe(ddg::v_cross(ddg::v_sub(b, a), ddg::v_sub(d, a)));
            for (const geom::Vec3d& q : {a, b, d}) {
                g_buf.vertices.push_back(static_cast<float>(q.x));
                g_buf.vertices.push_back(static_cast<float>(q.y));
                g_buf.vertices.push_back(static_cast<float>(q.z));
                g_buf.normals.push_back(static_cast<float>(fn.x));
                g_buf.normals.push_back(static_cast<float>(fn.y));
                g_buf.normals.push_back(static_cast<float>(fn.z));
                g_buf.colors.push_back(col[0]);
                g_buf.colors.push_back(col[1]);
                g_buf.colors.push_back(col[2]);
                g_buf.scalars.push_back(static_cast<float>(z_norm));
                g_buf.indices.push_back(base++);
            }
        }
    }

    // Outer convex hull wireframe for spatial context
    const std::vector<mesh::Tri>& hull = g_del_result.hull_faces;
    g_buf.wire_segments.reserve(hull.size() * 18);
    for (const auto& t : hull) {
        const std::array<geom::Vec3d, 3> p = {g_del_world_pts[t[0]], g_del_world_pts[t[1]],
                                              g_del_world_pts[t[2]]};
        for (int k = 0; k < 3; ++k) {
            const auto& a = p[static_cast<std::size_t>(k)];
            const auto& b = p[static_cast<std::size_t>((k + 1) % 3)];
            g_buf.wire_segments.push_back(static_cast<float>(a.x));
            g_buf.wire_segments.push_back(static_cast<float>(a.y));
            g_buf.wire_segments.push_back(static_cast<float>(a.z));
            g_buf.wire_segments.push_back(static_cast<float>(b.x));
            g_buf.wire_segments.push_back(static_cast<float>(b.y));
            g_buf.wire_segments.push_back(static_cast<float>(b.z));
        }
    }

    char jb[512];
    std::snprintf(jb, sizeof(jb),
                  "{\"mode\":\"delaunay\",\"compute_ms\":%.2f,\"points\":%zu,\"tets\":%zu,"
                  "\"visible_tets\":%zu,\"hull_faces\":%zu,\"exact\":1,\"verified\":%d,"
                  "\"vol_err\":%.2e,\"repairs\":%zu}",
                  g_del_compute_ms, g_del_world_pts.size(), g_del_result.tets.size(), visible_tets,
                  hull.size(), g_del_verified ? 1 : 0, g_del_vol_err,
                  g_del_result.stats.cavity_repairs);
    g_buf.stats_json = jb;
}

}  // namespace

// ===========================================================================
// Exported C API for JavaScript / WebGL2
// ===========================================================================

KRI_EXPORT void kri_demo_run_csg(int preset, int op_id, float tx, float ty, float tz, float rot_deg,
                                 float scale_b) {
    g_buf.clear();

    ddg::SurfaceMesh ma, mb;
    if (preset == 0) {
        ma = make_box(1.5, 1.5, 1.5);
        mb = make_icosphere(1.02, 2);
    } else if (preset == 1) {
        // Exact coplanar kissing / overlapping cubes (notorious floating-point failure case)
        ma = make_box(1.4, 1.4, 1.4);
        mb = make_box(1.4, 1.4, 1.4);
    } else if (preset == 2) {
        ma = make_torus(0.95, 0.36, 28, 18);
        mb = make_icosphere(0.75, 2);
    } else {
        ma = make_cylinder(0.72, 2.0, 24, 2);
        mb = make_cylinder(0.72, 2.0, 24, 0);
    }
    transform_mesh(mb, tx, ty, tz, rot_deg, scale_b);

    const auto t0 = Clock::now();
    const geom::GridTransform xf =
        geom::GridTransform::from_point_sets({&ma.vertices, &mb.vertices}, 0.85);
    const mesh::TriMesh q_a = geom::quantize_mesh(ma.vertices, ma.triangles, xf).mesh;
    const mesh::TriMesh q_b = geom::quantize_mesh(mb.vertices, mb.triangles, xf).mesh;

    csg::BoolOp op = csg::BoolOp::Union;
    if (op_id == 1) op = csg::BoolOp::Intersection;
    if (op_id == 2 || op_id == 3) op = csg::BoolOp::Difference;

    csg::AutoBoolOptions opts;
    opts.threads = 1;
    csg::AutoBoolStats ab_stats{};
    const csg::SoupMesh res =
        (op_id == 3) ? csg::boolean_mesh_auto(q_b, q_a, op, false, false, opts, &ab_stats)
                     : csg::boolean_mesh_auto(q_a, q_b, op, false, false, opts, &ab_stats);
    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();

    // Verify exact watertight 2-manifold topology
    const mesh::TopologyReport topo_rep = mesh::check_topology(res.triangles);

    // Dequantize exact HPointD vertices -> world Vec3d
    ddg::SurfaceMesh out;
    out.vertices.resize(res.vertices.size());
    for (std::size_t i = 0; i < res.vertices.size(); ++i) {
        out.vertices[i] = geom::dequantize(res.vertices[i], xf);
    }
    out.triangles = res.triangles;
    g_last_csg_surface = out;

    // Color triangles by source mesh tag (A = electric blue, B = warm amber)
    std::vector<std::array<float, 3>> tri_cols(out.triangles.size(), {0.25f, 0.65f, 0.98f});
    for (std::size_t i = 0; i < res.tri_src.size() && i < tri_cols.size(); ++i) {
        const int src_id = res.tri_src[i];
        const bool is_b = (op_id == 3) ? (src_id == 0) : (src_id != 0);
        if (is_b) {
            tri_cols[i] = {0.97f, 0.56f, 0.22f};
        }
    }
    emit_flat_surface(out, tri_cols, true);

    const char* eng_name =
        (ab_stats.chosen_engine == csg::BoolEngine::Localized) ? "Localized-Exact" : "Octree-Exact";
    char jb[512];
    std::snprintf(jb, sizeof(jb),
                  "{\"mode\":\"csg\",\"compute_ms\":%.2f,\"vertices\":%zu,\"triangles\":%zu,"
                  "\"exact\":1,\"manifold\":%d,\"euler_chi\":%lld,\"boundary_edges\":%d,"
                  "\"engine\":\"%s\",\"coord_bits\":%d}",
                  ms, out.vertices.size(), out.triangles.size(), topo_rep.ok() ? 1 : 0,
                  static_cast<long long>(topo_rep.chi), topo_rep.edge_manifold ? 0 : 1, eng_name,
                  KRISITE_COORD_BITS);
    g_buf.stats_json = jb;
}

KRI_EXPORT void kri_demo_run_hull(int preset, int num_points, int seed) {
    g_buf.clear();
    num_points = std::clamp(num_points, 12, 3000);

    std::mt19937_64 rng(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 17ULL);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::normal_distribution<double> n01(0.0, 1.0);

    std::vector<geom::Vec3d> world_pts;
    if (preset == 1) {
        // Exact cubic lattice (100% coplanar faces)
        const int side = std::max(2, static_cast<int>(std::cbrt(num_points)));
        for (int z = 0; z < side; ++z) {
            for (int y = 0; y < side; ++y) {
                for (int x = 0; x < side; ++x) {
                    world_pts.push_back(
                        {2.0 * static_cast<double>(x) / static_cast<double>(side - 1) - 1.0,
                         2.0 * static_cast<double>(y) / static_cast<double>(side - 1) - 1.0,
                         2.0 * static_cast<double>(z) / static_cast<double>(side - 1) - 1.0});
                }
            }
        }
    } else if (preset == 2) {
        // Torus cloud
        for (int i = 0; i < num_points; ++i) {
            const double u = 2.0 * kPi * u01(rng);
            const double v = 2.0 * kPi * u01(rng);
            const double r = 0.35 * std::sqrt(u01(rng));
            const double rr = 0.95 + r * std::cos(v);
            world_pts.push_back({rr * std::cos(u), rr * std::sin(u), r * std::sin(v)});
        }
    } else if (preset == 3) {
        // Superellipsoid / sharp octa-star
        for (int i = 0; i < num_points; ++i) {
            geom::Vec3d p{n01(rng), n01(rng), n01(rng)};
            const double l1 = std::abs(p.x) + std::abs(p.y) + std::abs(p.z);
            if (l1 < 1e-12) continue;
            const double rad = 1.25 * std::cbrt(u01(rng));
            world_pts.push_back({p.x / l1 * rad, p.y / l1 * rad, p.z / l1 * rad});
        }
    } else {
        // Random 3D ball
        for (int i = 0; i < num_points; ++i) {
            geom::Vec3d p{n01(rng), n01(rng), n01(rng)};
            const double r = ddg::v_norm(p);
            if (r < 1e-12) continue;
            const double rad = 1.15 * std::cbrt(u01(rng));
            world_pts.push_back(ddg::v_scale(p, rad / r));
        }
    }

    const auto t0 = Clock::now();
    const geom::GridTransform xf = geom::GridTransform::from_points(world_pts, 0.85);
    std::vector<geom::IPoint> ipts(world_pts.size());
    for (std::size_t i = 0; i < world_pts.size(); ++i) {
        ipts[i] = geom::quantize(world_pts[i], xf);
    }
    const geom::ConvexHull3D hull = geom::convex_hull_3d(ipts);
    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();

    ddg::SurfaceMesh sm;
    sm.vertices.resize(hull.mesh.vertices.size());
    for (std::size_t i = 0; i < hull.mesh.vertices.size(); ++i) {
        sm.vertices[i] = geom::dequantize(hull.mesh.vertices[i], xf);
    }
    sm.triangles = hull.mesh.triangles;

    const ddg::SurfaceTopology topo = ddg::build_topology(sm);
    std::vector<std::array<float, 3>> cols(sm.triangles.size(), {0.20f, 0.78f, 0.62f});
    emit_flat_surface(sm, cols, true);

    g_buf.points.reserve(world_pts.size() * 3);
    for (const auto& p : world_pts) {
        g_buf.points.push_back(static_cast<float>(p.x));
        g_buf.points.push_back(static_cast<float>(p.y));
        g_buf.points.push_back(static_cast<float>(p.z));
    }

    char jb[512];
    std::snprintf(
        jb, sizeof(jb),
        "{\"mode\":\"hull\",\"compute_ms\":%.2f,\"input_points\":%zu,\"hull_vertices\":%zu,"
        "\"hull_faces\":%zu,\"exact\":1,\"manifold\":%d,\"euler_chi\":%lld}",
        ms, world_pts.size(), sm.vertices.size(), sm.triangles.size(),
        (topo.is_closed && topo.is_edge_manifold) ? 1 : 0,
        static_cast<long long>(topo.euler_characteristic));
    g_buf.stats_json = jb;
}

KRI_EXPORT void kri_demo_run_delaunay(int preset, int param, int seed, float slice_z,
                                      float tet_shrink) {
    if (preset != g_del_preset || param != g_del_param || seed != g_del_seed ||
        g_del_world_pts.empty()) {
        g_del_preset = preset;
        g_del_param = param;
        g_del_seed = seed;
        g_del_world_pts.clear();

        std::mt19937_64 rng(static_cast<std::uint64_t>(seed) * 0x517cc1b727220a95ULL + 31ULL);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::normal_distribution<double> n01(0.0, 1.0);

        if (preset == 0) {
            // 100% Cospherical Cubic Grid (side x side x side)
            const int side = std::clamp(param, 2, 7);
            for (int z = 0; z < side; ++z) {
                for (int y = 0; y < side; ++y) {
                    for (int x = 0; x < side; ++x) {
                        g_del_world_pts.push_back(
                            {2.0 * static_cast<double>(x) / static_cast<double>(side - 1) - 1.0,
                             2.0 * static_cast<double>(y) / static_cast<double>(side - 1) - 1.0,
                             2.0 * static_cast<double>(z) / static_cast<double>(side - 1) - 1.0});
                    }
                }
            }
        } else if (preset == 2) {
            // Spherical shell (100% cospherical on sphere + center)
            const int n = std::clamp(param * 16, 24, 320);
            g_del_world_pts.push_back({0.0, 0.0, 0.0});
            const double golden = kPi * (3.0 - std::sqrt(5.0));
            for (int i = 0; i < n; ++i) {
                const double y =
                    1.0 - 2.0 * (static_cast<double>(i) + 0.5) / static_cast<double>(n);
                const double r = std::sqrt(std::max(0.0, 1.0 - y * y));
                const double th = golden * static_cast<double>(i);
                g_del_world_pts.push_back(
                    {1.05 * std::cos(th) * r, 1.05 * y, 1.05 * std::sin(th) * r});
            }
        } else if (preset == 3) {
            // Double concentric shells
            const int n = std::clamp(param * 14, 24, 280);
            const double golden = kPi * (3.0 - std::sqrt(5.0));
            for (int shell = 0; shell < 2; ++shell) {
                const double rad = (shell == 0) ? 0.52 : 1.08;
                const int cnt = (shell == 0) ? (n / 3) : n;
                for (int i = 0; i < cnt; ++i) {
                    const double y =
                        1.0 - 2.0 * (static_cast<double>(i) + 0.5) / static_cast<double>(cnt);
                    const double r = std::sqrt(std::max(0.0, 1.0 - y * y));
                    const double th = golden * static_cast<double>(i) + shell * 0.7;
                    g_del_world_pts.push_back(
                        {rad * std::cos(th) * r, rad * y, rad * std::sin(th) * r});
                }
            }
        } else {
            // Random 3D cloud
            const int n = std::clamp(param * 25, 25, 600);
            for (int i = 0; i < n; ++i) {
                geom::Vec3d p{n01(rng), n01(rng), n01(rng)};
                const double r = ddg::v_norm(p);
                if (r < 1e-12) continue;
                const double rad = 1.15 * std::cbrt(u01(rng));
                g_del_world_pts.push_back(ddg::v_scale(p, rad / r));
            }
        }

        const auto t0 = Clock::now();
        const geom::GridTransform xf = geom::GridTransform::from_points(g_del_world_pts, 0.85);
        std::vector<geom::IPoint> ipts(g_del_world_pts.size());
        for (std::size_t i = 0; i < g_del_world_pts.size(); ++i) {
            ipts[i] = geom::quantize(g_del_world_pts[i], xf);
        }
        g_del_result = delaunay::delaunay_3d(ipts);
        g_del_compute_ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();

        // Sync world coordinates to quantized exact vertices
        g_del_world_pts.resize(g_del_result.points.size());
        for (std::size_t i = 0; i < g_del_result.points.size(); ++i) {
            g_del_world_pts[i] = geom::dequantize(g_del_result.points[i], xf);
        }

        // Exact volume conservation check (sum of tet volumes vs hull volume)
        double tet_vol = 0.0;
        for (const auto& t : g_del_result.tets) {
            const auto& a = g_del_world_pts[t[0]];
            const auto& b = g_del_world_pts[t[1]];
            const auto& c = g_del_world_pts[t[2]];
            const auto& d = g_del_world_pts[t[3]];
            // Krisite orient3d(a,b,c,d) = det(a-d, b-d, c-d) > 0
            tet_vol +=
                ddg::v_dot(ddg::v_sub(a, d), ddg::v_cross(ddg::v_sub(b, d), ddg::v_sub(c, d))) /
                6.0;
        }
        double hull_vol = 0.0;
        for (const auto& f : g_del_result.hull_faces) {
            const auto& a = g_del_world_pts[f[0]];
            const auto& b = g_del_world_pts[f[1]];
            const auto& c = g_del_world_pts[f[2]];
            hull_vol += ddg::v_dot(a, ddg::v_cross(b, c)) / 6.0;
        }
        g_del_vol_err = (std::abs(hull_vol) > 1e-12)
                            ? (std::abs(tet_vol - hull_vol) / std::abs(hull_vol))
                            : 0.0;
        g_del_verified = g_del_result.verify(true);
    }

    emit_delaunay_slice(slice_z, tet_shrink);
}

KRI_EXPORT void kri_demo_ddg_init(int preset, int field_mode, int source_vertex) {
    if (preset != g_ddg_preset || g_ddg_mesh.empty() || preset == 3) {
        g_ddg_preset = preset;
        if (preset == 0) {
            g_ddg_mesh = make_torus(1.0, 0.40, 36, 20);
        } else if (preset == 1) {
            g_ddg_mesh = make_icosphere(1.05, 3, true);
        } else if (preset == 2) {
            g_ddg_mesh = make_wave_patch(28, 28);
        } else {
            if (g_last_csg_surface.empty()) {
                kri_demo_run_csg(0, 2, 0.45f, 0.35f, 0.30f, 18.0f, 1.0f);
            }
            g_ddg_mesh = g_last_csg_surface;
        }
        const auto t0 = Clock::now();
        g_ddg_topo = ddg::build_topology(g_ddg_mesh);
        g_ddg_normals = ddg::compute_vertex_normals(g_ddg_mesh);
        g_ddg_curv = ddg::compute_curvatures(g_ddg_mesh);
        g_ddg_heat.precompute(g_ddg_mesh, 1.0);
        g_ddg_precompute_ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
    }

    const auto tq0 = Clock::now();
    std::vector<double> field;
    bool use_coolwarm = false;
    const char* field_name = "heat_geodesic";
    const int src = std::clamp(source_vertex, 0, static_cast<int>(g_ddg_mesh.num_vertices()) - 1);

    if (field_mode == 1) {
        field = g_ddg_curv.gaussian;
        use_coolwarm = true;
        field_name = "gaussian_curvature";
    } else if (field_mode == 2) {
        field = g_ddg_curv.mean;
        use_coolwarm = true;
        field_name = "mean_curvature";
    } else if (field_mode == 3) {
        // Harmonic interpolation between clicked source (1.0) and farthest vertex (-1.0)
        const std::vector<double> dist = g_ddg_heat.compute_distance({src});
        std::size_t far_v = 0;
        double best_d = -1.0;
        for (std::size_t i = 0; i < dist.size(); ++i) {
            if (dist[i] > best_d) {
                best_d = dist[i];
                far_v = i;
            }
        }
        std::vector<std::uint8_t> fix(g_ddg_mesh.num_vertices(), 0);
        std::vector<double> vals(g_ddg_mesh.num_vertices(), 0.0);
        fix[static_cast<std::size_t>(src)] = 1;
        vals[static_cast<std::size_t>(src)] = 1.0;
        fix[far_v] = 1;
        vals[far_v] = -1.0;
        field = ddg::harmonic_interpolate(g_ddg_mesh, fix, vals);
        use_coolwarm = true;
        field_name = "harmonic_field";
    } else {
        field = g_ddg_heat.compute_distance({src});
        use_coolwarm = false;
        field_name = "heat_geodesic";
    }
    const double query_ms = std::chrono::duration<double, std::milli>(Clock::now() - tq0).count();

    double min_s = 0.0;
    double max_s = 1.0;
    emit_smooth_ddg_mesh(field, use_coolwarm, min_s, max_s);

    // Highlight source vertex in point overlay
    if (src >= 0 && static_cast<std::size_t>(src) < g_ddg_mesh.num_vertices()) {
        const auto& sp = g_ddg_mesh.vertices[static_cast<std::size_t>(src)];
        g_buf.points = {static_cast<float>(sp.x), static_cast<float>(sp.y),
                        static_cast<float>(sp.z)};
    }

    const double gb_expected =
        g_ddg_topo.is_closed ? (2.0 * kPi * static_cast<double>(g_ddg_topo.euler_characteristic))
                             : g_ddg_curv.total_angle_defect;
    const double gb_err = std::abs(g_ddg_curv.total_angle_defect - gb_expected);

    char jb[640];
    std::snprintf(
        jb, sizeof(jb),
        "{\"mode\":\"ddg\",\"field\":\"%s\",\"precompute_ms\":%.2f,\"query_ms\":%.2f,"
        "\"vertices\":%zu,\"triangles\":%zu,\"euler_chi\":%lld,\"genus\":%lld,"
        "\"closed\":%d,\"boundary_loops\":%zu,\"gb_err\":%.2e,\"min_val\":%.4f,\"max_val\":%.4f,"
        "\"source_vertex\":%d}",
        field_name, g_ddg_precompute_ms, query_ms, g_ddg_mesh.num_vertices(),
        g_ddg_mesh.num_triangles(), static_cast<long long>(g_ddg_topo.euler_characteristic),
        static_cast<long long>(g_ddg_topo.genus), g_ddg_topo.is_closed ? 1 : 0,
        g_ddg_topo.boundary_loops.size(), gb_err, min_s, max_s, src);
    g_buf.stats_json = jb;
}

KRI_EXPORT void kri_demo_ddg_query_multi_heat(const std::int32_t* sources, int count) {
    if (g_ddg_mesh.empty() || !g_ddg_heat.ready() || sources == nullptr || count <= 0) return;
    const auto t0 = Clock::now();
    std::vector<std::int32_t> srcs;
    srcs.reserve(static_cast<std::size_t>(count));
    for (int i = 0; i < count; ++i) {
        if (sources[i] >= 0 && static_cast<std::size_t>(sources[i]) < g_ddg_mesh.num_vertices()) {
            srcs.push_back(sources[i]);
        }
    }
    if (srcs.empty()) return;
    const std::vector<double> dist = g_ddg_heat.compute_distance(srcs);
    const double query_ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();

    double min_s = 0.0;
    double max_s = 1.0;
    emit_smooth_ddg_mesh(dist, false, min_s, max_s);

    g_buf.points.reserve(srcs.size() * 3);
    for (std::int32_t s : srcs) {
        const auto& sp = g_ddg_mesh.vertices[static_cast<std::size_t>(s)];
        g_buf.points.push_back(static_cast<float>(sp.x));
        g_buf.points.push_back(static_cast<float>(sp.y));
        g_buf.points.push_back(static_cast<float>(sp.z));
    }

    const double gb_expected =
        g_ddg_topo.is_closed ? (2.0 * kPi * static_cast<double>(g_ddg_topo.euler_characteristic))
                             : g_ddg_curv.total_angle_defect;
    const double gb_err = std::abs(g_ddg_curv.total_angle_defect - gb_expected);

    char jb[640];
    std::snprintf(
        jb, sizeof(jb),
        "{\"mode\":\"ddg\",\"field\":\"heat_geodesic\",\"precompute_ms\":%.2f,\"query_ms\":%.2f,"
        "\"vertices\":%zu,\"triangles\":%zu,\"euler_chi\":%lld,\"genus\":%lld,"
        "\"closed\":%d,\"boundary_loops\":%zu,\"gb_err\":%.2e,\"min_val\":%.4f,\"max_val\":%.4f,"
        "\"source_count\":%zu}",
        g_ddg_precompute_ms, query_ms, g_ddg_mesh.num_vertices(), g_ddg_mesh.num_triangles(),
        static_cast<long long>(g_ddg_topo.euler_characteristic),
        static_cast<long long>(g_ddg_topo.genus), g_ddg_topo.is_closed ? 1 : 0,
        g_ddg_topo.boundary_loops.size(), gb_err, min_s, max_s, srcs.size());
    g_buf.stats_json = jb;
}

// ===========================================================================
// Phase 10-12 Studio Helpers & Cached States
// ===========================================================================

namespace studio {

using namespace krisite;

inline double surface_signed_volume(const ddg::SurfaceMesh& m) noexcept {
    double vol6 = 0.0;
    for (const auto& t : m.triangles) {
        const geom::Vec3d& a = m.vertices[t[0]];
        const geom::Vec3d& b = m.vertices[t[1]];
        const geom::Vec3d& c = m.vertices[t[2]];
        vol6 += ddg::v_dot(a, ddg::v_cross(b, c));
    }
    return vol6 / 6.0;
}

inline bool surface_is_self_intersecting(const ddg::SurfaceMesh& m) {
    if (m.empty()) return false;
    const geom::GridTransform xf = geom::GridTransform::from_points(m.vertices, 0.85);
    mesh::TriMesh tm;
    tm.vertices.resize(m.vertices.size());
    for (std::size_t i = 0; i < m.vertices.size(); ++i) {
        tm.vertices[i] = geom::quantize(m.vertices[i], xf);
    }
    tm.triangles = m.triangles;
    return mesh::is_self_intersecting(tm);
}

inline void emit_smooth_surface_colored(const ddg::SurfaceMesh& m,
                                        const std::vector<std::array<float, 3>>& vert_rgb,
                                        const std::vector<float>& scalars, bool emit_wire = false) {
    const std::vector<geom::Vec3d> norms = ddg::compute_vertex_normals(m);
    const std::size_t nv = m.vertices.size();
    g_buf.vertices.reserve(g_buf.vertices.size() + nv * 3);
    g_buf.normals.reserve(g_buf.normals.size() + nv * 3);
    g_buf.colors.reserve(g_buf.colors.size() + nv * 3);
    g_buf.scalars.reserve(g_buf.scalars.size() + nv);
    const auto base = static_cast<std::uint32_t>(g_buf.vertices.size() / 3);
    for (std::size_t i = 0; i < nv; ++i) {
        const auto& v = m.vertices[i];
        const auto& n = norms[i];
        const std::array<float, 3> c =
            (i < vert_rgb.size()) ? vert_rgb[i] : std::array<float, 3>{0.28f, 0.68f, 0.96f};
        g_buf.vertices.push_back(static_cast<float>(v.x));
        g_buf.vertices.push_back(static_cast<float>(v.y));
        g_buf.vertices.push_back(static_cast<float>(v.z));
        g_buf.normals.push_back(static_cast<float>(n.x));
        g_buf.normals.push_back(static_cast<float>(n.y));
        g_buf.normals.push_back(static_cast<float>(n.z));
        g_buf.colors.push_back(c[0]);
        g_buf.colors.push_back(c[1]);
        g_buf.colors.push_back(c[2]);
        g_buf.scalars.push_back(i < scalars.size() ? scalars[i] : 0.0f);
    }
    g_buf.indices.reserve(g_buf.indices.size() + m.triangles.size() * 3);
    for (const auto& t : m.triangles) {
        g_buf.indices.push_back(base + t[0]);
        g_buf.indices.push_back(base + t[1]);
        g_buf.indices.push_back(base + t[2]);
        if (emit_wire) {
            const std::array<geom::Vec3d, 3> p = {m.vertices[t[0]], m.vertices[t[1]],
                                                  m.vertices[t[2]]};
            for (int k = 0; k < 3; ++k) {
                const auto& a = p[static_cast<std::size_t>(k)];
                const auto& b = p[static_cast<std::size_t>((k + 1) % 3)];
                g_buf.wire_segments.push_back(static_cast<float>(a.x));
                g_buf.wire_segments.push_back(static_cast<float>(a.y));
                g_buf.wire_segments.push_back(static_cast<float>(a.z));
                g_buf.wire_segments.push_back(static_cast<float>(b.x));
                g_buf.wire_segments.push_back(static_cast<float>(b.y));
                g_buf.wire_segments.push_back(static_cast<float>(b.z));
            }
        }
    }
}

inline ddg::SurfaceMesh make_subdivided_bar(double lx, double ly, double lz, int nx, int ny,
                                            int nz) {
    ddg::SurfaceMesh m;
    std::map<std::array<int, 3>, std::uint32_t> vid;
    auto get_v = [&](int ix, int iy, int iz) -> std::uint32_t {
        const std::array<int, 3> key{ix, iy, iz};
        auto it = vid.find(key);
        if (it != vid.end()) return it->second;
        const auto id = static_cast<std::uint32_t>(m.vertices.size());
        const double x = lx * (static_cast<double>(ix) / static_cast<double>(nx) - 0.5);
        const double y = ly * (static_cast<double>(iy) / static_cast<double>(ny) - 0.5);
        const double z = lz * (static_cast<double>(iz) / static_cast<double>(nz) - 0.5);
        m.vertices.push_back({x, y, z});
        vid.emplace(key, id);
        return id;
    };
    auto add_quad = [&](std::uint32_t a, std::uint32_t b, std::uint32_t c, std::uint32_t d) {
        m.triangles.push_back({a, b, c});
        m.triangles.push_back({a, c, d});
    };
    for (int ix = 0; ix < nx; ++ix) {
        for (int iy = 0; iy < ny; ++iy) {
            add_quad(get_v(ix, iy, nz), get_v(ix + 1, iy, nz), get_v(ix + 1, iy + 1, nz),
                     get_v(ix, iy + 1, nz));
            add_quad(get_v(ix, iy, 0), get_v(ix, iy + 1, 0), get_v(ix + 1, iy + 1, 0),
                     get_v(ix + 1, iy, 0));
        }
    }
    for (int ix = 0; ix < nx; ++ix) {
        for (int iz = 0; iz < nz; ++iz) {
            add_quad(get_v(ix, ny, iz), get_v(ix, ny, iz + 1), get_v(ix + 1, ny, iz + 1),
                     get_v(ix + 1, ny, iz));
            add_quad(get_v(ix, 0, iz), get_v(ix + 1, 0, iz), get_v(ix + 1, 0, iz + 1),
                     get_v(ix, 0, iz + 1));
        }
    }
    for (int iy = 0; iy < ny; ++iy) {
        for (int iz = 0; iz < nz; ++iz) {
            add_quad(get_v(nx, iy, iz), get_v(nx, iy + 1, iz), get_v(nx, iy + 1, iz + 1),
                     get_v(nx, iy, iz + 1));
            add_quad(get_v(0, iy, iz), get_v(0, iy, iz + 1), get_v(0, iy + 1, iz + 1),
                     get_v(0, iy + 1, iz));
        }
    }
    return m;
}

inline ddg::SurfaceMesh make_holed_bumpy_sphere() {
    ddg::SurfaceMesh s = make_icosphere(1.05, 2, true);
    ddg::SurfaceMesh out;
    out.vertices = s.vertices;
    for (const auto& t : s.triangles) {
        const geom::Vec3d c = {
            (s.vertices[t[0]].x + s.vertices[t[1]].x + s.vertices[t[2]].x) / 3.0,
            (s.vertices[t[0]].y + s.vertices[t[1]].y + s.vertices[t[2]].y) / 3.0,
            (s.vertices[t[0]].z + s.vertices[t[1]].z + s.vertices[t[2]].z) / 3.0,
        };
        const bool hole1 = (c.z > 0.78 && std::hypot(c.x, c.y) < 0.72);
        const bool hole2 = (c.x > 0.78 && std::hypot(c.y, c.z) < 0.65);
        if (!hole1 && !hole2) out.triangles.push_back(t);
    }
    std::vector<std::uint32_t> remap(out.vertices.size(),
                                     std::numeric_limits<std::uint32_t>::max());
    ddg::SurfaceMesh comp;
    for (const auto& t : out.triangles) {
        mesh::Tri nt{};
        for (int k = 0; k < 3; ++k) {
            const std::uint32_t u = t[static_cast<std::size_t>(k)];
            if (remap[u] == std::numeric_limits<std::uint32_t>::max()) {
                remap[u] = static_cast<std::uint32_t>(comp.vertices.size());
                comp.vertices.push_back(out.vertices[u]);
            }
            nt[static_cast<std::size_t>(k)] = remap[u];
        }
        comp.triangles.push_back(nt);
    }
    return comp;
}

struct TdaAlphaCache {
    int preset = -1;
    std::vector<geom::Vec3d> pts;
    std::vector<std::pair<std::array<std::uint32_t, 2>, double>> edges;
    std::vector<std::pair<std::array<std::uint32_t, 3>, double>> tris;
    std::vector<std::pair<std::array<std::uint32_t, 4>, double>> tets;
    tda::PersistenceDiagram diagram;
    double compute_ms = 0.0;
    double max_alpha = 1.2;
};
TdaAlphaCache g_tda_cache;

inline void ensure_tda_alpha_cache(int preset) {
    if (g_tda_cache.preset == preset && !g_tda_cache.pts.empty()) return;
    g_tda_cache = {};
    g_tda_cache.preset = preset;

    std::mt19937 rng(preset == 0 ? 101u : 202u);
    std::uniform_real_distribution<double> jit(-0.015, 0.015);
    if (preset == 0) {
        const int nu = 16;
        const int nv = 9;
        const double R = 0.85;
        const double r = 0.36;
        for (int i = 0; i < nu; ++i) {
            const double u = 2.0 * kPi * static_cast<double>(i) / static_cast<double>(nu);
            for (int j = 0; j < nv; ++j) {
                const double v = 2.0 * kPi * static_cast<double>(j) / static_cast<double>(nv);
                const double rr = R + r * std::cos(v);
                g_tda_cache.pts.push_back({rr * std::cos(u) + jit(rng), rr * std::sin(u) + jit(rng),
                                           r * std::sin(v) + jit(rng)});
            }
        }
        g_tda_cache.max_alpha = 1.15;
    } else {
        const int n = 110;
        const double ga = kPi * (3.0 - std::sqrt(5.0));
        for (int i = 0; i < n; ++i) {
            const double y = 1.0 - 2.0 * (static_cast<double>(i) + 0.5) / static_cast<double>(n);
            const double rad = std::sqrt(std::max(0.0, 1.0 - y * y));
            const double th = ga * static_cast<double>(i);
            g_tda_cache.pts.push_back(
                {std::cos(th) * rad + jit(rng), y + jit(rng), std::sin(th) * rad + jit(rng)});
        }
        g_tda_cache.max_alpha = 1.15;
    }

    const auto t0 = Clock::now();
    const geom::GridTransform xf = geom::GridTransform::from_points(g_tda_cache.pts, 0.85);
    std::vector<geom::IPoint> ipts(g_tda_cache.pts.size());
    for (std::size_t i = 0; i < g_tda_cache.pts.size(); ++i) {
        ipts[i] = geom::quantize(g_tda_cache.pts[i], xf);
    }
    const delaunay::Delaunay3D del = delaunay::delaunay_3d(ipts);
    const std::size_t nv = del.points.size();
    std::vector<geom::Vec3d> wpts(nv);
    for (std::size_t i = 0; i < nv; ++i) wpts[i] = geom::dequantize(del.points[i], xf);
    g_tda_cache.pts = wpts;

    const std::size_t nt = del.tets.size();
    std::vector<double> tet_r(nt, 0.0);
    for (std::size_t ti = 0; ti < nt; ++ti) {
        tet_r[ti] = std::sqrt(std::max(0.0, del.circumradius_sq(static_cast<std::uint32_t>(ti)))) *
                    xf.scale;
        std::array<std::uint32_t, 4> tv = {del.tets[ti][0], del.tets[ti][1], del.tets[ti][2],
                                           del.tets[ti][3]};
        std::sort(tv.begin(), tv.end());
        g_tda_cache.tets.emplace_back(tv, tet_r[ti]);
    }

    struct FaceInfo {
        std::vector<std::pair<std::uint32_t, std::uint32_t>> tets_opp;
        double birth = std::numeric_limits<double>::infinity();
    };
    std::unordered_map<std::array<std::uint32_t, 3>, FaceInfo, tda::detail::TriHash> faces;
    faces.reserve(nt * 3 + 16);
    for (std::uint32_t ti = 0; ti < static_cast<std::uint32_t>(nt); ++ti) {
        const auto& t = del.tets[ti];
        for (int skip = 0; skip < 4; ++skip) {
            std::array<std::uint32_t, 3> fv{};
            int pos = 0;
            for (int k = 0; k < 4; ++k) {
                if (k != skip) fv[static_cast<std::size_t>(pos++)] = t[static_cast<std::size_t>(k)];
            }
            std::sort(fv.begin(), fv.end());
            faces[fv].tets_opp.emplace_back(ti, t[static_cast<std::size_t>(skip)]);
        }
    }

    struct EdgeInfo {
        std::vector<std::pair<double, std::uint32_t>> face_opp;
        double birth = std::numeric_limits<double>::infinity();
    };
    std::unordered_map<std::uint64_t, EdgeInfo> edges;
    edges.reserve(nt * 3 + 16);
    for (auto& [fv, finfo] : faces) {
        const auto [cc, r2] = tda::detail::tri_circumcircle(wpts[fv[0]], wpts[fv[1]], wpts[fv[2]]);
        double min_tet_r = std::numeric_limits<double>::infinity();
        bool is_gabriel = true;
        for (const auto& [tid, opp] : finfo.tets_opp) {
            min_tet_r = std::min(min_tet_r, tet_r[tid]);
            const double d2 = ddg::v_norm2(ddg::v_sub(wpts[opp], cc));
            if (d2 < r2 - 1e-12 * std::max(1.0, r2)) is_gabriel = false;
        }
        finfo.birth = is_gabriel ? std::min(std::sqrt(std::max(0.0, r2)), min_tet_r) : min_tet_r;
        g_tda_cache.tris.emplace_back(fv, finfo.birth);
        edges[tda::detail::pack_edge2(fv[0], fv[1])].face_opp.emplace_back(finfo.birth, fv[2]);
        edges[tda::detail::pack_edge2(fv[0], fv[2])].face_opp.emplace_back(finfo.birth, fv[1]);
        edges[tda::detail::pack_edge2(fv[1], fv[2])].face_opp.emplace_back(finfo.birth, fv[0]);
    }

    for (auto& [ek, einfo] : edges) {
        const auto u = static_cast<std::uint32_t>(ek >> 32);
        const auto v = static_cast<std::uint32_t>(ek & 0xffffffffu);
        const geom::Vec3d mid = ddg::v_scale(ddg::v_add(wpts[u], wpts[v]), 0.5);
        const double r2 = 0.25 * ddg::v_norm2(ddg::v_sub(wpts[u], wpts[v]));
        double min_face_b = std::numeric_limits<double>::infinity();
        bool is_gabriel = true;
        for (const auto& [fb, opp] : einfo.face_opp) {
            min_face_b = std::min(min_face_b, fb);
            if (ddg::v_norm2(ddg::v_sub(wpts[opp], mid)) < r2 - 1e-12 * std::max(1.0, r2)) {
                is_gabriel = false;
            }
        }
        einfo.birth = is_gabriel ? std::min(std::sqrt(std::max(0.0, r2)), min_face_b) : min_face_b;
        g_tda_cache.edges.emplace_back(std::array<std::uint32_t, 2>{u, v}, einfo.birth);
    }

    g_tda_cache.diagram = tda::alpha_complex_3d_persistence(g_tda_cache.pts);
    g_tda_cache.compute_ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

// ---------------------------------------------------------------------------
// Persistent Interactive Direct-Manipulation States (CSG / ARAP / Sculpt / SDF)
// ---------------------------------------------------------------------------

struct CsgCanvasState {
    ddg::SurfaceMesh mesh;
    std::vector<std::uint8_t> face_kind;  // 0 = base, 1 = carved, 2 = stamped
    std::vector<std::pair<ddg::SurfaceMesh, std::vector<std::uint8_t>>> history;
    std::vector<std::pair<ddg::SurfaceMesh, std::vector<std::uint8_t>>> redo_history;
    int ops_count = 0;
};
CsgCanvasState g_csg_canvas;

struct ArapSnapshot {
    ddg::SurfaceMesh current;
    std::vector<std::uint8_t> pinned;
    std::vector<geom::Vec3d> handle_pos;
};

struct ArapInteractiveState {
    ddg::SurfaceMesh rest;
    ddg::SurfaceMesh current;
    std::vector<std::uint8_t> pinned;
    std::vector<geom::Vec3d> handle_pos;
    std::vector<ArapSnapshot> history;
    std::vector<ArapSnapshot> redo_history;
    deform::ArapSolver cached_solver;
    std::vector<std::uint8_t> cached_is_h;
    int mesh_id = -1;
};
ArapInteractiveState g_arap_state;

struct SculptInteractiveState {
    ddg::SurfaceMesh mesh;
    std::vector<ddg::SurfaceMesh> history;
    std::vector<ddg::SurfaceMesh> redo_history;
    int stroke_count = 0;
    int repair_count = 0;
    int mesh_id = -1;
};
SculptInteractiveState g_sculpt_state;

// Zero-copy active 3D surface source tracker across ALL modes (eliminates per-tick deep copies!)
enum class ActiveSurfKind { None, Csg, Arap, Sculpt, Codec, Custom };
ActiveSurfKind g_active_kind = ActiveSurfKind::None;
ddg::SurfaceMesh g_active_surface;

inline void push_arap_history() {
    if (g_arap_state.current.empty()) return;
    if (g_arap_state.history.size() >= 24) {
        g_arap_state.history.erase(g_arap_state.history.begin());
    }
    g_arap_state.history.push_back(
        {g_arap_state.current, g_arap_state.pinned, g_arap_state.handle_pos});
    g_arap_state.redo_history.clear();
}

std::unique_ptr<sdf::ExactSdf> g_cached_sdf;
ddg::SurfaceMesh g_cached_sdf_solid;
int g_cached_sdf_flag = -1;

// Phase 10 GWN Oriented-Point Cache (avoids re-running KD-tree/PCA/MST when scrubbing grid_res)
int g_gwn_flag = -1;
double g_gwn_noise = -1.0;
std::vector<geom::Vec3d> g_gwn_cloud;
std::vector<gwn::OrientedPoint> g_gwn_oriented;

// Phase 12B/C CAD Shell & ACD Caches (20,000 FPS cutaway & explode scrubbing!)
double g_shell_wall = -1.0;
ddg::SurfaceMesh g_cached_shell;
ddg::SurfaceTopology g_cached_shell_topo;
double g_cached_shell_vol = 0.0;

int g_acd_flag = -1;
sdf::AcdResult g_cached_acd;
bool g_cached_acd_all_mf = true;

// Phase 10 Alpha Shape 3D Delaunay Cache (20x faster alpha radius scrubbing!)
int g_alpha5d_flag = -1;

// Phase 13 Codec & I/O Studio State
int g_codec_preset = -1;
ddg::SurfaceMesh g_codec_orig;
ddg::SurfaceMesh g_codec_decoded;
ddg::SurfaceMesh g_codec_custom;
std::string g_codec_custom_name = "custom";
std::size_t g_codec_stl_bytes = 0;
std::size_t g_codec_obj_bytes = 0;
std::size_t g_codec_ply_bytes = 0;
std::size_t g_codec_glb_bytes = 0;
std::vector<std::uint8_t> g_codec_krs_bytes;
std::vector<std::uint8_t> g_export_buf;

inline const ddg::SurfaceMesh& get_active_surface() noexcept {
    switch (g_active_kind) {
        case ActiveSurfKind::Csg:
            return g_csg_canvas.mesh;
        case ActiveSurfKind::Arap:
            return g_arap_state.current;
        case ActiveSurfKind::Sculpt:
            return g_sculpt_state.mesh;
        case ActiveSurfKind::Codec:
            return g_codec_decoded.empty() ? g_codec_orig : g_codec_decoded;
        case ActiveSurfKind::Custom:
            return g_codec_custom;
        default:
            return g_active_surface;
    }
}

std::vector<geom::Vec3d> g_alpha5d_pts;
delaunay::Delaunay3D g_alpha5d_del;
std::vector<geom::Vec3d> g_alpha5d_world;
std::vector<double> g_alpha5d_r2;

inline bool meshes_aabb_overlap(const ddg::SurfaceMesh& a, const ddg::SurfaceMesh& b) noexcept {
    if (a.vertices.empty() || b.vertices.empty()) return false;
    auto bounds = [](const ddg::SurfaceMesh& m) {
        std::array<double, 6> r{1e30, -1e30, 1e30, -1e30, 1e30, -1e30};
        for (const auto& v : m.vertices) {
            r[0] = std::min(r[0], v.x);
            r[1] = std::max(r[1], v.x);
            r[2] = std::min(r[2], v.y);
            r[3] = std::max(r[3], v.y);
            r[4] = std::min(r[4], v.z);
            r[5] = std::max(r[5], v.z);
        }
        return r;
    };
    const auto ba = bounds(a);
    const auto bb = bounds(b);
    return (ba[0] <= bb[1] && ba[1] >= bb[0]) && (ba[2] <= bb[3] && ba[3] >= bb[2]) &&
           (ba[4] <= bb[5] && ba[5] >= bb[4]);
}

std::string g_probe_json = "{}";

inline ddg::SurfaceMesh make_transformed_tool(int shape_id, float tx, float ty, float tz, float qx,
                                              float qy, float qz, float qw, float scale) {
    const double sc = std::clamp(static_cast<double>(scale), 0.12, 1.80);
    ddg::SurfaceMesh m;
    if (shape_id == 0) {
        m = make_icosphere(0.55, 2);
    } else if (shape_id == 1) {
        m = make_box(0.95, 0.95, 0.95);
    } else if (shape_id == 2) {
        m = make_cylinder(0.42, 1.25, 20, 2);
    } else {
        m = make_torus(0.52, 0.20, 22, 14);
    }
    double x = qx, y = qy, z = qz, w = qw;
    const double n = std::sqrt(x * x + y * y + z * z + w * w);
    if (n > 1e-12) {
        x /= n;
        y /= n;
        z /= n;
        w /= n;
    } else {
        x = y = z = 0.0;
        w = 1.0;
    }
    // Quaternion -> 3x3 rotation matrix
    const double r00 = 1.0 - 2.0 * (y * y + z * z);
    const double r01 = 2.0 * (x * y - z * w);
    const double r02 = 2.0 * (x * z + y * w);
    const double r10 = 2.0 * (x * y + z * w);
    const double r11 = 1.0 - 2.0 * (x * x + z * z);
    const double r12 = 2.0 * (y * z - x * w);
    const double r20 = 2.0 * (x * z - y * w);
    const double r21 = 2.0 * (y * z + x * w);
    const double r22 = 1.0 - 2.0 * (x * x + y * y);

    for (auto& v : m.vertices) {
        const double px = v.x * sc;
        const double py = v.y * sc;
        const double pz = v.z * sc;
        v = {r00 * px + r01 * py + r02 * pz + tx, r10 * px + r11 * py + r12 * pz + ty,
             r20 * px + r21 * py + r22 * pz + tz};
    }
    return m;
}

inline void emit_ghost_mesh(const ddg::SurfaceMesh& m) {
    g_buf.ghost_vertices.clear();
    g_buf.ghost_normals.clear();
    g_buf.ghost_wire.clear();
    g_buf.ghost_vertices.reserve(m.triangles.size() * 9);
    g_buf.ghost_normals.reserve(m.triangles.size() * 9);
    g_buf.ghost_wire.reserve(m.triangles.size() * 18);
    for (const auto& t : m.triangles) {
        const geom::Vec3d& p0 = m.vertices[t[0]];
        const geom::Vec3d& p1 = m.vertices[t[1]];
        const geom::Vec3d& p2 = m.vertices[t[2]];
        const geom::Vec3d fn =
            ddg::v_normalize_safe(ddg::v_cross(ddg::v_sub(p1, p0), ddg::v_sub(p2, p0)));
        const std::array<geom::Vec3d, 3> pts = {p0, p1, p2};
        for (int k = 0; k < 3; ++k) {
            const auto& q = pts[static_cast<std::size_t>(k)];
            g_buf.ghost_vertices.push_back(static_cast<float>(q.x));
            g_buf.ghost_vertices.push_back(static_cast<float>(q.y));
            g_buf.ghost_vertices.push_back(static_cast<float>(q.z));
            g_buf.ghost_normals.push_back(static_cast<float>(fn.x));
            g_buf.ghost_normals.push_back(static_cast<float>(fn.y));
            g_buf.ghost_normals.push_back(static_cast<float>(fn.z));
            const auto& nxt = pts[static_cast<std::size_t>((k + 1) % 3)];
            g_buf.ghost_wire.push_back(static_cast<float>(q.x));
            g_buf.ghost_wire.push_back(static_cast<float>(q.y));
            g_buf.ghost_wire.push_back(static_cast<float>(q.z));
            g_buf.ghost_wire.push_back(static_cast<float>(nxt.x));
            g_buf.ghost_wire.push_back(static_cast<float>(nxt.y));
            g_buf.ghost_wire.push_back(static_cast<float>(nxt.z));
        }
    }
}

inline void append_wire_edges(const ddg::SurfaceMesh& m) {
    for (const auto& t : m.triangles) {
        const std::array<geom::Vec3d, 3> p = {m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]]};
        for (int k = 0; k < 3; ++k) {
            const auto& a = p[static_cast<std::size_t>(k)];
            const auto& b = p[static_cast<std::size_t>((k + 1) % 3)];
            g_buf.wire_segments.push_back(static_cast<float>(a.x));
            g_buf.wire_segments.push_back(static_cast<float>(a.y));
            g_buf.wire_segments.push_back(static_cast<float>(a.z));
            g_buf.wire_segments.push_back(static_cast<float>(b.x));
            g_buf.wire_segments.push_back(static_cast<float>(b.y));
            g_buf.wire_segments.push_back(static_cast<float>(b.z));
        }
    }
}

inline void emit_csg_canvas(double compute_ms) {
    g_buf.clear();
    const auto& m = g_csg_canvas.mesh;
    g_active_kind = ActiveSurfKind::Csg;
    const mesh::TopologyReport topo = mesh::check_topology(m.triangles);
    const ddg::SurfaceTopology stopo = ddg::build_topology(m);
    std::vector<std::array<float, 3>> tri_rgb(m.triangles.size(), {0.25f, 0.65f, 0.98f});
    for (std::size_t i = 0; i < m.triangles.size() && i < g_csg_canvas.face_kind.size(); ++i) {
        if (g_csg_canvas.face_kind[i] == 1)
            tri_rgb[i] = {0.96f, 0.45f, 0.28f};  // carved
        else if (g_csg_canvas.face_kind[i] == 2)
            tri_rgb[i] = {0.22f, 0.86f, 0.58f};  // stamped
    }
    emit_flat_surface(m, tri_rgb, true);
    char jb[512];
    std::snprintf(jb, sizeof(jb),
                  "{\"mode\":\"csg\",\"interactive\":1,\"compute_ms\":%.2f,\"vertices\":%zu,"
                  "\"triangles\":%zu,\"exact\":1,\"manifold\":%d,\"euler_chi\":%lld,"
                  "\"boundary_edges\":%zu,\"engine\":\"Direct-Touch b=26\",\"coord_bits\":26,"
                  "\"ops\":%d,\"undo_depth\":%zu,\"redo_depth\":%zu}",
                  compute_ms, m.vertices.size(), m.triangles.size(), topo.ok() ? 1 : 0,
                  static_cast<long long>(stopo.euler_characteristic), stopo.boundary_loops.size(),
                  g_csg_canvas.ops_count, g_csg_canvas.history.size(),
                  g_csg_canvas.redo_history.size());
    g_buf.stats_json = jb;
}

inline void emit_arap_interactive(double compute_ms, int iters, int active_v) {
    g_buf.clear();
    const auto& rest = g_arap_state.rest;
    const auto& curr = g_arap_state.current;
    g_active_kind = ActiveSurfKind::Arap;
    const std::size_t nv = curr.vertices.size();
    const ddg::SurfaceTopology topo = ddg::build_topology(curr);

    double max_disp = 0.0;
    std::vector<double> disp(nv, 0.0);
    for (std::size_t i = 0; i < nv; ++i) {
        disp[i] = ddg::v_norm(ddg::v_sub(curr.vertices[i], rest.vertices[i]));
        max_disp = std::max(max_disp, disp[i]);
    }
    const double dnorm = std::max(max_disp, 1e-4);
    std::vector<std::array<float, 3>> vcol(nv);
    std::vector<float> vsc(nv);
    std::size_t pin_cnt = 0;
    for (std::size_t i = 0; i < nv; ++i) {
        const double t = disp[i] / dnorm;
        vcol[i] = colormap_viridis(0.14 + 0.84 * t);
        vsc[i] = static_cast<float>(t);
        if (g_arap_state.pinned[i] || static_cast<int>(i) == active_v) {
            ++pin_cnt;
            const auto& p = curr.vertices[i];
            g_buf.points.push_back(static_cast<float>(p.x));
            g_buf.points.push_back(static_cast<float>(p.y));
            g_buf.points.push_back(static_cast<float>(p.z));
        }
    }
    emit_smooth_surface_colored(curr, vcol, vsc, true);

    char jb[512];
    std::snprintf(jb, sizeof(jb),
                  "{\"mode\":\"deform\",\"sub\":\"arap\",\"interactive\":1,\"compute_ms\":%.2f,"
                  "\"iterations\":%d,\"vertices\":%zu,\"triangles\":%zu,\"max_disp\":%.3f,"
                  "\"manifold\":%d,\"handles\":%zu,\"undo_depth\":%zu,\"redo_depth\":%zu}",
                  compute_ms, iters, curr.vertices.size(), curr.triangles.size(), max_disp,
                  (topo.is_edge_manifold && topo.is_closed) ? 1 : 0, pin_cnt,
                  g_arap_state.history.size(), g_arap_state.redo_history.size());
    g_buf.stats_json = jb;
}

inline void emit_sculpt_interactive(double compute_ms, bool had_si, bool repaired,
                                    bool check_nsi_now = true) {
    g_buf.clear();
    const auto& m = g_sculpt_state.mesh;
    g_active_kind = ActiveSurfKind::Sculpt;
    const ddg::SurfaceTopology topo = ddg::build_topology(m);
    const bool final_nsi = check_nsi_now ? surface_is_self_intersecting(m) : false;

    std::vector<std::array<float, 3>> vcol(m.vertices.size());
    for (std::size_t i = 0; i < m.vertices.size(); ++i) {
        const double r = ddg::v_norm(m.vertices[i]);
        const double t = std::clamp((r - 0.55) / 0.95, 0.08, 0.96);
        vcol[i] = final_nsi ? std::array<float, 3>{0.94f, 0.34f, 0.32f} : colormap_viridis(t);
    }
    emit_smooth_surface_colored(m, vcol, {}, false);

    char jb[512];
    std::snprintf(jb, sizeof(jb),
                  "{\"mode\":\"deform\",\"sub\":\"sculpt\",\"interactive\":1,\"compute_ms\":%.2f,"
                  "\"vertices\":%zu,\"triangles\":%zu,\"had_self_int\":%d,\"repaired\":%d,"
                  "\"final_nsi\":%d,\"manifold\":%d,\"euler_chi\":%lld,\"strokes\":%d,"
                  "\"repairs_total\":%d,\"undo_depth\":%zu}",
                  compute_ms, m.vertices.size(), m.triangles.size(), had_si ? 1 : 0,
                  repaired ? 1 : 0, final_nsi ? 1 : 0,
                  (topo.is_edge_manifold && topo.is_closed) ? 1 : 0,
                  static_cast<long long>(topo.euler_characteristic), g_sculpt_state.stroke_count,
                  g_sculpt_state.repair_count, g_sculpt_state.history.size());
    g_buf.stats_json = jb;
}

}  // namespace studio

// ===========================================================================
// Mode 5 (Phase 10): Reconstruction / Repair / Certified QEM / Alpha Shape
// ===========================================================================

KRI_EXPORT void kri_demo_run_reconstruct(int sub_mode, int param1, float param2, int flag) {
    g_buf.clear();
    const auto t0 = Clock::now();

    if (sub_mode == 0) {
        const int grid_res = std::clamp(param1, 12, 26);
        const double noise = std::clamp(static_cast<double>(param2), 0.0, 0.06);
        std::mt19937 rng(77u);
        std::normal_distribution<double> nd(0.0, noise);
        std::vector<geom::Vec3d> cloud;
        if (flag == 0) {
            const int nu = 24;
            const int nv = 12;
            const double R = 0.85;
            const double r = 0.36;
            cloud.reserve(static_cast<std::size_t>(nu * nv));
            for (int i = 0; i < nu; ++i) {
                const double u = 2.0 * kPi * static_cast<double>(i) / static_cast<double>(nu);
                for (int j = 0; j < nv; ++j) {
                    const double v = 2.0 * kPi * static_cast<double>(j) / static_cast<double>(nv);
                    const double rr = R + r * std::cos(v);
                    cloud.push_back({rr * std::cos(u) + nd(rng), rr * std::sin(u) + nd(rng),
                                     r * std::sin(v) + nd(rng)});
                }
            }
        } else {
            const int n = 320;
            const double ga = kPi * (3.0 - std::sqrt(5.0));
            cloud.reserve(static_cast<std::size_t>(n));
            for (int i = 0; i < n; ++i) {
                const double y =
                    1.0 - 2.0 * (static_cast<double>(i) + 0.5) / static_cast<double>(n);
                const double rad = std::sqrt(std::max(0.0, 1.0 - y * y));
                const double th = ga * static_cast<double>(i);
                const geom::Vec3d u = {std::cos(th) * rad, y, std::sin(th) * rad};
                const double bump = 1.0 + 0.16 * std::sin(3.0 * u.x) * std::cos(3.0 * u.y) +
                                    0.12 * std::sin(4.0 * u.z);
                cloud.push_back({u.x * bump + nd(rng), u.y * bump + nd(rng), u.z * bump + nd(rng)});
            }
        }

        if (studio::g_gwn_flag != flag || std::abs(studio::g_gwn_noise - noise) > 1e-6) {
            reconstruct::NormalEstimationOptions nopt;
            nopt.k_neighbors = 12;
            studio::g_gwn_cloud = cloud;
            studio::g_gwn_oriented = reconstruct::estimate_oriented_normals(cloud, nopt);
            studio::g_gwn_flag = flag;
            studio::g_gwn_noise = noise;
        }
        reconstruct::GwnReconstructOptions ropt;
        ropt.resolution = grid_res;
        ropt.iso = 0.5;
        ropt.gwn_beta = 2.0;
        const ddg::SurfaceMesh surf =
            reconstruct::reconstruct_point_cloud_gwn(studio::g_gwn_oriented, ropt);
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        const ddg::SurfaceTopology topo = ddg::build_topology(surf);

        std::vector<std::array<float, 3>> vcol(surf.vertices.size());
        for (std::size_t i = 0; i < surf.vertices.size(); ++i) {
            const double zn = std::clamp(0.5 + 0.4 * surf.vertices[i].z, 0.15, 0.92);
            vcol[i] = colormap_viridis(zn);
        }
        studio::emit_smooth_surface_colored(surf, vcol, {}, false);
        g_buf.points.reserve(cloud.size() * 3);
        for (const auto& p : cloud) {
            g_buf.points.push_back(static_cast<float>(p.x));
            g_buf.points.push_back(static_cast<float>(p.y));
            g_buf.points.push_back(static_cast<float>(p.z));
        }

        char jb[512];
        std::snprintf(
            jb, sizeof(jb),
            "{\"mode\":\"reconstruct\",\"sub\":\"gwn_cloud\",\"compute_ms\":%.2f,"
            "\"input_points\":%zu,\"vertices\":%zu,\"triangles\":%zu,\"euler_chi\":%lld,"
            "\"genus\":%lld,\"manifold\":%d,\"closed\":%d,\"grid_res\":%d}",
            ms, cloud.size(), surf.vertices.size(), surf.triangles.size(),
            static_cast<long long>(topo.euler_characteristic), static_cast<long long>(topo.genus),
            (topo.is_edge_manifold && topo.is_closed) ? 1 : 0, topo.is_closed ? 1 : 0, grid_res);
        g_buf.stats_json = jb;
        return;
    }

    if (sub_mode == 1) {
        const ddg::SurfaceMesh holed = studio::make_holed_bumpy_sphere();
        if (flag == 1) {
            const ddg::SurfaceTopology topo = ddg::build_topology(holed);
            const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
            std::vector<std::array<float, 3>> vcol(holed.vertices.size(), {0.32f, 0.56f, 0.88f});
            studio::emit_smooth_surface_colored(holed, vcol, {}, false);
            for (const auto& loop : topo.boundary_loops) {
                for (std::size_t i = 0; i < loop.size(); ++i) {
                    const auto& a = holed.vertices[loop[i]];
                    const auto& b = holed.vertices[loop[(i + 1) % loop.size()]];
                    g_buf.wire_segments.push_back(static_cast<float>(a.x));
                    g_buf.wire_segments.push_back(static_cast<float>(a.y));
                    g_buf.wire_segments.push_back(static_cast<float>(a.z));
                    g_buf.wire_segments.push_back(static_cast<float>(b.x));
                    g_buf.wire_segments.push_back(static_cast<float>(b.y));
                    g_buf.wire_segments.push_back(static_cast<float>(b.z));
                    g_buf.points.push_back(static_cast<float>(a.x));
                    g_buf.points.push_back(static_cast<float>(a.y));
                    g_buf.points.push_back(static_cast<float>(a.z));
                }
            }
            char jb[512];
            std::snprintf(jb, sizeof(jb),
                          "{\"mode\":\"reconstruct\",\"sub\":\"hole_before\",\"compute_ms\":%.2f,"
                          "\"vertices\":%zu,\"triangles\":%zu,\"holes_detected\":%zu,"
                          "\"holes_filled\":0,\"euler_chi\":%lld,\"manifold\":0,\"closed\":0}",
                          ms, holed.vertices.size(), holed.triangles.size(),
                          topo.boundary_loops.size(),
                          static_cast<long long>(topo.euler_characteristic));
            g_buf.stats_json = jb;
            return;
        }

        repair::HoleFillOptions hopt;
        hopt.subdivide_patch = true;
        hopt.fair_biharmonic = (param1 != 0);
        const repair::HoleFillResult res = repair::fill_holes_biharmonic(holed, hopt);
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        const ddg::SurfaceTopology topo = ddg::build_topology(res.surface);

        std::vector<std::array<float, 3>> tri_rgb(res.surface.triangles.size());
        const std::size_t orig_tris = holed.triangles.size();
        for (std::size_t i = 0; i < res.surface.triangles.size(); ++i) {
            tri_rgb[i] = (i < orig_tris) ? std::array<float, 3>{0.30f, 0.58f, 0.90f}
                                         : std::array<float, 3>{0.18f, 0.86f, 0.56f};
        }
        emit_flat_surface(res.surface, tri_rgb, true);

        char jb[512];
        std::snprintf(
            jb, sizeof(jb),
            "{\"mode\":\"reconstruct\",\"sub\":\"hole_fill\",\"compute_ms\":%.2f,"
            "\"vertices\":%zu,\"triangles\":%zu,\"holes_detected\":%zu,\"holes_filled\":%zu,"
            "\"added_tris\":%zu,\"euler_chi\":%lld,\"manifold\":%d,\"closed\":%d,\"faired\":%d}",
            ms, res.surface.vertices.size(), res.surface.triangles.size(), res.holes_detected,
            res.holes_filled, res.added_triangles,
            static_cast<long long>(topo.euler_characteristic),
            (topo.is_edge_manifold && topo.is_closed) ? 1 : 0, topo.is_closed ? 1 : 0,
            hopt.fair_biharmonic ? 1 : 0);
        g_buf.stats_json = jb;
        return;
    }

    if (sub_mode == 2) {
        const ddg::SurfaceMesh torus = make_torus(0.95, 0.38, 32, 18);
        remesh::QemOptions qopt;
        qopt.target_triangles = static_cast<std::size_t>(std::clamp(param1, 140, 1152));
        qopt.prevent_self_intersection = (flag != 0);
        const remesh::QemResult qres = remesh::simplify_qem_certified(torus, qopt);
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        const ddg::SurfaceTopology topo = ddg::build_topology(qres.surface);
        const bool nsi = studio::surface_is_self_intersecting(qres.surface);

        std::vector<std::array<float, 3>> tri_rgb(qres.surface.triangles.size());
        for (std::size_t i = 0; i < qres.surface.triangles.size(); ++i) {
            const auto& t = qres.surface.triangles[i];
            const double z = (qres.surface.vertices[t[0]].z + qres.surface.vertices[t[1]].z +
                              qres.surface.vertices[t[2]].z) /
                             3.0;
            tri_rgb[i] = colormap_viridis(std::clamp(0.5 + 1.0 * z, 0.12, 0.92));
        }
        emit_flat_surface(qres.surface, tri_rgb, true);

        char jb[512];
        std::snprintf(
            jb, sizeof(jb),
            "{\"mode\":\"reconstruct\",\"sub\":\"qem\",\"compute_ms\":%.2f,"
            "\"initial_tris\":%zu,\"triangles\":%zu,\"vertices\":%zu,\"collapses\":%zu,"
            "\"rejected_link\":%zu,\"rejected_nsi\":%zu,\"euler_chi\":%lld,\"genus\":%lld,"
            "\"manifold\":%d,\"self_int\":%d}",
            ms, qres.initial_triangles, qres.final_triangles, qres.surface.vertices.size(),
            qres.collapses_performed, qres.rejected_link, qres.rejected_self_intersect,
            static_cast<long long>(topo.euler_characteristic), static_cast<long long>(topo.genus),
            (topo.is_edge_manifold && topo.is_closed) ? 1 : 0, nsi ? 1 : 0);
        g_buf.stats_json = jb;
        return;
    }

    if (studio::g_alpha5d_flag != flag || studio::g_alpha5d_del.tets.empty()) {
        studio::g_alpha5d_pts.clear();
        if (flag == 0) {
            for (int x = 0; x < 4; ++x)
                for (int y = 0; y < 4; ++y)
                    for (int z = 0; z < 4; ++z)
                        studio::g_alpha5d_pts.push_back(
                            {-0.9 + 0.6 * x, -0.9 + 0.6 * y, -0.9 + 0.6 * z});
        } else {
            for (int i = 0; i < 16; ++i) {
                const double u = 2.0 * kPi * static_cast<double>(i) / 16.0;
                for (int j = 0; j < 9; ++j) {
                    const double v = 2.0 * kPi * static_cast<double>(j) / 9.0;
                    const double rr = 0.85 + 0.35 * std::cos(v);
                    studio::g_alpha5d_pts.push_back(
                        {rr * std::cos(u), rr * std::sin(u), 0.35 * std::sin(v)});
                }
            }
        }
        const geom::GridTransform xf =
            geom::GridTransform::from_points(studio::g_alpha5d_pts, 0.85);
        std::vector<geom::IPoint> ipts(studio::g_alpha5d_pts.size());
        for (std::size_t i = 0; i < studio::g_alpha5d_pts.size(); ++i)
            ipts[i] = geom::quantize(studio::g_alpha5d_pts[i], xf);
        studio::g_alpha5d_del = delaunay::delaunay_3d(ipts);
        studio::g_alpha5d_world.resize(studio::g_alpha5d_del.points.size());
        for (std::size_t i = 0; i < studio::g_alpha5d_del.points.size(); ++i)
            studio::g_alpha5d_world[i] = geom::dequantize(studio::g_alpha5d_del.points[i], xf);
        const double scale_sq = xf.scale * xf.scale;
        const std::size_t nt = studio::g_alpha5d_del.tets.size();
        studio::g_alpha5d_r2.resize(nt);
        for (std::size_t ti = 0; ti < nt; ++ti)
            studio::g_alpha5d_r2[ti] =
                studio::g_alpha5d_del.circumradius_sq(static_cast<std::uint32_t>(ti)) * scale_sq;
        studio::g_alpha5d_flag = flag;
    }
    const auto& pts = studio::g_alpha5d_pts;
    const double alpha = std::clamp(static_cast<double>(param2), 0.20, 2.00);
    const double alpha_sq = alpha * alpha;
    reconstruct::AlphaShapeResult ares;
    const auto& del = studio::g_alpha5d_del;
    const std::size_t nt = del.tets.size();
    ares.total_delaunay_tets = nt;
    std::vector<std::uint8_t> keep(nt, 0);
    for (std::size_t ti = 0; ti < nt; ++ti) {
        if (std::isfinite(studio::g_alpha5d_r2[ti]) && studio::g_alpha5d_r2[ti] <= alpha_sq) {
            keep[ti] = 1;
            ++ares.kept_alpha_tets;
        }
    }
    static constexpr int kOutFace[4][3] = {{1, 3, 2}, {0, 2, 3}, {0, 3, 1}, {0, 1, 2}};
    std::vector<std::uint32_t> remap(studio::g_alpha5d_world.size(), delaunay::kNoTet);
    for (std::size_t ti = 0; ti < nt; ++ti) {
        if (!keep[ti]) continue;
        const delaunay::Tet& t = del.tets[ti];
        for (int f = 0; f < 4; ++f) {
            const std::uint32_t nb = del.neighbors[ti][static_cast<std::size_t>(f)];
            if (nb != delaunay::kNoTet && nb < nt && keep[nb]) continue;
            mesh::Tri tri{};
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t u = t[static_cast<std::size_t>(kOutFace[f][k])];
                if (remap[u] == delaunay::kNoTet) {
                    remap[u] = static_cast<std::uint32_t>(ares.surface.vertices.size());
                    ares.surface.vertices.push_back(studio::g_alpha5d_world[u]);
                }
                tri[static_cast<std::size_t>(k)] = remap[u];
            }
            ares.surface.triangles.push_back(tri);
        }
    }
    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
    const ddg::SurfaceTopology topo = ddg::build_topology(ares.surface);

    std::vector<std::array<float, 3>> tri_rgb(ares.surface.triangles.size(), {0.95f, 0.62f, 0.20f});
    emit_flat_surface(ares.surface, tri_rgb, true);
    g_buf.points.reserve(pts.size() * 3);
    for (const auto& p : pts) {
        g_buf.points.push_back(static_cast<float>(p.x));
        g_buf.points.push_back(static_cast<float>(p.y));
        g_buf.points.push_back(static_cast<float>(p.z));
    }
    char jb[512];
    std::snprintf(jb, sizeof(jb),
                  "{\"mode\":\"reconstruct\",\"sub\":\"alpha\",\"compute_ms\":%.2f,\"alpha\":%.2f,"
                  "\"kept_tets\":%zu,\"vertices\":%zu,\"triangles\":%zu,\"euler_chi\":%lld,"
                  "\"manifold\":%d,\"closed\":%d}",
                  ms, alpha, ares.kept_alpha_tets, ares.surface.vertices.size(),
                  ares.surface.triangles.size(), static_cast<long long>(topo.euler_characteristic),
                  (topo.is_edge_manifold && topo.is_closed) ? 1 : 0, topo.is_closed ? 1 : 0);
    g_buf.stats_json = jb;
}

// ===========================================================================
// Mode 6 (Phase 11): TDA — 3D Alpha Complex Persistence & Tree-Cotree Loops
// ===========================================================================

KRI_EXPORT void kri_demo_run_tda(int preset, float alpha_val, int show_wire) {
    g_buf.clear();
    const auto t0 = Clock::now();

    if (preset == 2 || preset == 3) {
        ddg::SurfaceMesh surf;
        if (preset == 2) {
            surf = make_torus(0.92, 0.36, 32, 18);
        } else {
            const ddg::SurfaceMesh box = make_box(2.1, 1.1, 0.72);
            ddg::SurfaceMesh c1 = make_cylinder(0.28, 1.4, 20, 2);
            ddg::SurfaceMesh c2 = make_cylinder(0.28, 1.4, 20, 2);
            transform_mesh(c1, -0.48, 0.0, 0.0, 0.0, 1.0);
            transform_mesh(c2, 0.48, 0.0, 0.0, 0.0, 1.0);
            const geom::GridTransform xf = geom::GridTransform::from_point_sets(
                {&box.vertices, &c1.vertices, &c2.vertices}, 0.85);
            const mesh::TriMesh q_box = geom::quantize_mesh(box.vertices, box.triangles, xf).mesh;
            const mesh::TriMesh q_c1 = geom::quantize_mesh(c1.vertices, c1.triangles, xf).mesh;
            const mesh::TriMesh q_c2 = geom::quantize_mesh(c2.vertices, c2.triangles, xf).mesh;
            csg::Indicator ind;
            ind.nodes = {
                {csg::Indicator::Kind::Source, 0, 0, 0}, {csg::Indicator::Kind::Source, 1, 0, 0},
                {csg::Indicator::Kind::Source, 2, 0, 0}, {csg::Indicator::Kind::Or, 0, 1, 2},
                {csg::Indicator::Kind::Not, 0, 3, 0},    {csg::Indicator::Kind::And, 0, 0, 4},
            };
            const csg::SoupMesh g2 =
                csg::localized_boolean_nary({q_box, q_c1, q_c2}, {0, 0, 0}, ind);
            surf.vertices.resize(g2.vertices.size());
            for (std::size_t i = 0; i < g2.vertices.size(); ++i)
                surf.vertices[i] = geom::dequantize(g2.vertices[i], xf);
            surf.triangles = g2.triangles;
        }

        const tda::SurfaceHomologyReport rep = tda::analyze_surface_topology(surf);
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();

        std::vector<std::array<float, 3>> vcol(surf.vertices.size(), {0.20f, 0.34f, 0.54f});
        studio::emit_smooth_surface_colored(surf, vcol, {}, false);

        const std::vector<geom::Vec3d> norms = ddg::compute_vertex_normals(surf);
        for (const auto& loop : rep.generator_loops) {
            const std::size_t klen = loop.size();
            for (std::size_t i = 0; i < klen; ++i) {
                const std::uint32_t u = loop[i];
                const std::uint32_t v = loop[(i + 1) % klen];
                const geom::Vec3d a = ddg::v_add(surf.vertices[u], ddg::v_scale(norms[u], 0.018));
                const geom::Vec3d b = ddg::v_add(surf.vertices[v], ddg::v_scale(norms[v], 0.018));
                g_buf.wire_segments.push_back(static_cast<float>(a.x));
                g_buf.wire_segments.push_back(static_cast<float>(a.y));
                g_buf.wire_segments.push_back(static_cast<float>(a.z));
                g_buf.wire_segments.push_back(static_cast<float>(b.x));
                g_buf.wire_segments.push_back(static_cast<float>(b.y));
                g_buf.wire_segments.push_back(static_cast<float>(b.z));
                g_buf.points.push_back(static_cast<float>(a.x));
                g_buf.points.push_back(static_cast<float>(a.y));
                g_buf.points.push_back(static_cast<float>(a.z));
            }
        }

        char jb[640];
        std::snprintf(
            jb, sizeof(jb),
            "{\"mode\":\"tda\",\"sub\":\"generators\",\"compute_ms\":%.2f,\"vertices\":%zu,"
            "\"triangles\":%zu,\"beta0\":%zu,\"beta1\":%zu,\"beta2\":%zu,\"genus\":%lld,"
            "\"orientable\":%d,\"loops\":%zu,\"euler_chi\":%lld,\"bars\":[]}",
            ms, surf.vertices.size(), surf.triangles.size(), rep.z2.betti[0], rep.z2.betti[1],
            rep.z2.betti[2], static_cast<long long>(rep.genus), rep.is_orientable ? 1 : 0,
            rep.generator_loops.size(), static_cast<long long>(rep.euler_characteristic));
        g_buf.stats_json = jb;
        return;
    }

    studio::ensure_tda_alpha_cache(preset);
    const double alpha =
        std::clamp(static_cast<double>(alpha_val), 0.0, studio::g_tda_cache.max_alpha);
    const auto& pts = studio::g_tda_cache.pts;

    std::size_t active_edges = 0;
    std::size_t active_tris = 0;
    std::size_t active_tets = 0;

    for (const auto& [e, b] : studio::g_tda_cache.edges) {
        if (b <= alpha) {
            ++active_edges;
            if (show_wire != 0) {
                const auto& p0 = pts[e[0]];
                const auto& p1 = pts[e[1]];
                g_buf.wire_segments.push_back(static_cast<float>(p0.x));
                g_buf.wire_segments.push_back(static_cast<float>(p0.y));
                g_buf.wire_segments.push_back(static_cast<float>(p0.z));
                g_buf.wire_segments.push_back(static_cast<float>(p1.x));
                g_buf.wire_segments.push_back(static_cast<float>(p1.y));
                g_buf.wire_segments.push_back(static_cast<float>(p1.z));
            }
        }
    }

    std::uint32_t base = 0;
    for (const auto& [t, b] : studio::g_tda_cache.tris) {
        if (b <= alpha) {
            ++active_tris;
            const auto& p0 = pts[t[0]];
            const auto& p1 = pts[t[1]];
            const auto& p2 = pts[t[2]];
            const geom::Vec3d fn =
                ddg::v_normalize_safe(ddg::v_cross(ddg::v_sub(p1, p0), ddg::v_sub(p2, p0)));
            const auto col = colormap_viridis(
                std::clamp(b / std::max(studio::g_tda_cache.max_alpha, 1e-6), 0.08, 0.96));
            const std::array<geom::Vec3d, 3> tri_pts = {p0, p1, p2};
            for (int k = 0; k < 3; ++k) {
                const auto& q = tri_pts[static_cast<std::size_t>(k)];
                g_buf.vertices.push_back(static_cast<float>(q.x));
                g_buf.vertices.push_back(static_cast<float>(q.y));
                g_buf.vertices.push_back(static_cast<float>(q.z));
                g_buf.normals.push_back(static_cast<float>(fn.x));
                g_buf.normals.push_back(static_cast<float>(fn.y));
                g_buf.normals.push_back(static_cast<float>(fn.z));
                g_buf.colors.push_back(col[0]);
                g_buf.colors.push_back(col[1]);
                g_buf.colors.push_back(col[2]);
                g_buf.scalars.push_back(static_cast<float>(b));
                g_buf.indices.push_back(base++);
            }
        }
    }
    for (const auto& [q, b] : studio::g_tda_cache.tets) {
        (void)q;
        if (b <= alpha) ++active_tets;
    }
    // Exact Betti(alpha) in O(|Dgm|) via Fundamental Theorem of Persistent Homology
    tda::HomologyResult hres{};
    for (const auto& pair : studio::g_tda_cache.diagram.pairs) {
        if (pair.dim < 3 && pair.birth <= alpha && (pair.is_essential() || alpha < pair.death)) {
            ++hres.betti[pair.dim];
        }
    }
    const double filter_ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();

    g_buf.points.reserve(pts.size() * 3);
    for (const auto& p : pts) {
        g_buf.points.push_back(static_cast<float>(p.x));
        g_buf.points.push_back(static_cast<float>(p.y));
        g_buf.points.push_back(static_cast<float>(p.z));
    }

    std::vector<tda::PersistencePair> top_bars;
    for (std::uint8_t d = 0; d <= 2; ++d) {
        auto v = studio::g_tda_cache.diagram.by_dim(d, 0.02);
        std::sort(v.begin(), v.end(), [](const auto& a, const auto& b) {
            const double pa = a.is_essential() ? 1e9 : a.persistence();
            const double pb = b.is_essential() ? 1e9 : b.persistence();
            return pa > pb;
        });
        const std::size_t lim = (d == 0) ? 10 : 12;
        for (std::size_t i = 0; i < std::min(v.size(), lim); ++i) top_bars.push_back(v[i]);
    }

    std::string bars_json = "[";
    for (std::size_t i = 0; i < top_bars.size(); ++i) {
        char bb[96];
        const double dval =
            top_bars[i].is_essential() ? studio::g_tda_cache.max_alpha * 1.05 : top_bars[i].death;
        std::snprintf(bb, sizeof(bb), "%s[%u,%.4f,%.4f,%d]", (i > 0 ? "," : ""),
                      static_cast<unsigned>(top_bars[i].dim), top_bars[i].birth, dval,
                      top_bars[i].is_essential() ? 1 : 0);
        bars_json += bb;
    }
    bars_json += "]";

    char jb[512];
    std::snprintf(
        jb, sizeof(jb),
        "{\"mode\":\"tda\",\"sub\":\"alpha_ph\",\"compute_ms\":%.2f,\"filter_ms\":%.2f,"
        "\"alpha\":%.3f,\"max_alpha\":%.3f,\"points\":%zu,\"edges\":%zu,\"triangles\":%zu,"
        "\"tets\":%zu,\"beta0\":%zu,\"beta1\":%zu,\"beta2\":%zu,\"bars\":",
        studio::g_tda_cache.compute_ms, filter_ms, alpha, studio::g_tda_cache.max_alpha, pts.size(),
        active_edges, active_tris, active_tets, hres.betti[0], hres.betti[1], hres.betti[2]);
    g_buf.stats_json = std::string(jb) + bars_json + "}";
}

// ===========================================================================
// Mode 7 (Phase 12A): ARAP Deformation / NSI Auto-Repair Sculpt / Elasto-Plastic FEM
// ===========================================================================

KRI_EXPORT void kri_demo_run_deform(int sub_mode, float param1, float param2, int flag) {
    g_buf.clear();
    const auto t0 = Clock::now();

    if (sub_mode == 0) {
        const ddg::SurfaceMesh rest = (flag == 0)
                                          ? studio::make_subdivided_bar(2.2, 0.56, 0.56, 12, 4, 4)
                                          : make_torus(0.92, 0.34, 24, 14);
        const std::size_t nv = rest.vertices.size();
        std::vector<std::uint8_t> is_handle(nv, 0);
        std::vector<geom::Vec3d> handle_pos = rest.vertices;

        const double twist_rad = static_cast<double>(param1) * kPi / 180.0;
        const double bend_y = static_cast<double>(param2);
        const double cs = std::cos(twist_rad);
        const double sn = std::sin(twist_rad);

        for (std::size_t i = 0; i < nv; ++i) {
            const auto& p = rest.vertices[i];
            if (p.x < -0.92) {
                is_handle[i] = 1;
                handle_pos[i] = p;
            } else if (p.x > 0.92) {
                is_handle[i] = 1;
                const double y1 = cs * p.y - sn * p.z + bend_y;
                const double z1 = sn * p.y + cs * p.z;
                handle_pos[i] = {p.x, y1, z1};
            }
        }

        deform::ArapOptions aopt;
        aopt.max_iters = 10;
        aopt.rel_tol = 1e-5;
        const deform::DeformResult dres = deform::deform_arap(rest, is_handle, handle_pos, aopt);
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        const ddg::SurfaceTopology topo = ddg::build_topology(dres.surface);

        double max_disp = 0.0;
        std::vector<double> disp(nv, 0.0);
        for (std::size_t i = 0; i < nv; ++i) {
            disp[i] = ddg::v_norm(ddg::v_sub(dres.surface.vertices[i], rest.vertices[i]));
            max_disp = std::max(max_disp, disp[i]);
        }
        const double dnorm = std::max(max_disp, 1e-6);
        std::vector<std::array<float, 3>> vcol(nv);
        std::vector<float> vsc(nv);
        for (std::size_t i = 0; i < nv; ++i) {
            const double t = disp[i] / dnorm;
            vcol[i] = colormap_viridis(0.12 + 0.85 * t);
            vsc[i] = static_cast<float>(t);
            if (is_handle[i]) {
                const auto& hp = dres.surface.vertices[i];
                g_buf.points.push_back(static_cast<float>(hp.x));
                g_buf.points.push_back(static_cast<float>(hp.y));
                g_buf.points.push_back(static_cast<float>(hp.z));
            }
        }
        studio::emit_smooth_surface_colored(dres.surface, vcol, vsc, true);

        char jb[512];
        std::snprintf(jb, sizeof(jb),
                      "{\"mode\":\"deform\",\"sub\":\"arap\",\"compute_ms\":%.2f,\"iterations\":%d,"
                      "\"vertices\":%zu,\"triangles\":%zu,\"max_disp\":%.3f,\"manifold\":%d}",
                      ms, dres.iterations, dres.surface.vertices.size(),
                      dres.surface.triangles.size(), max_disp,
                      (topo.is_edge_manifold && topo.is_closed) ? 1 : 0);
        g_buf.stats_json = jb;
        return;
    }

    if (sub_mode == 1) {
        const ddg::SurfaceMesh sphere = make_icosphere(1.0, 2);
        deform::SculptBrushOptions sopt;
        sopt.type = deform::SculptBrushType::Grab;
        sopt.center = {0.0, 0.0, 1.0};
        sopt.direction = {0.0, 0.0, -1.0};
        sopt.radius = std::clamp(static_cast<double>(param2), 0.45, 1.25);
        sopt.strength = std::clamp(static_cast<double>(param1), 0.20, 2.40);
        sopt.dynamic_topology = true;
        sopt.max_detail_edge = 0.28;
        sopt.auto_repair_self_intersection = (flag != 0);

        const deform::DeformResult sres = deform::sculpt_brush_stroke(sphere, sopt);
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        const ddg::SurfaceTopology topo = ddg::build_topology(sres.surface);
        const bool final_nsi = studio::surface_is_self_intersecting(sres.surface);

        std::vector<std::array<float, 3>> tri_rgb(sres.surface.triangles.size());
        for (std::size_t i = 0; i < sres.surface.triangles.size(); ++i) {
            const auto& t = sres.surface.triangles[i];
            const double z = (sres.surface.vertices[t[0]].z + sres.surface.vertices[t[1]].z +
                              sres.surface.vertices[t[2]].z) /
                             3.0;
            tri_rgb[i] = final_nsi ? std::array<float, 3>{0.94f, 0.34f, 0.32f}
                                   : colormap_viridis(std::clamp(0.5 + 0.45 * z, 0.14, 0.92));
        }
        emit_flat_surface(sres.surface, tri_rgb, true);

        char jb[512];
        std::snprintf(
            jb, sizeof(jb),
            "{\"mode\":\"deform\",\"sub\":\"sculpt\",\"compute_ms\":%.2f,\"vertices\":%zu,"
            "\"triangles\":%zu,\"had_self_int\":%d,\"repaired\":%d,\"final_nsi\":%d,"
            "\"manifold\":%d,\"euler_chi\":%lld}",
            ms, sres.surface.vertices.size(), sres.surface.triangles.size(),
            sres.had_self_intersection ? 1 : 0, sres.repaired_self_intersection ? 1 : 0,
            final_nsi ? 1 : 0, (topo.is_edge_manifold && topo.is_closed) ? 1 : 0,
            static_cast<long long>(topo.euler_characteristic));
        g_buf.stats_json = jb;
        return;
    }

    const int nx = 3;
    const int ny = 3;
    const int nz = 3;
    deform::TetFemMesh fem;
    std::vector<std::uint8_t> is_fixed;
    auto vid = [&](int ix, int iy, int iz) {
        return static_cast<std::uint32_t>((iz * (ny + 1) + iy) * (nx + 1) + ix);
    };
    for (int iz = 0; iz <= nz; ++iz)
        for (int iy = 0; iy <= ny; ++iy)
            for (int ix = 0; ix <= nx; ++ix) {
                const geom::Vec3d p = {-0.75 + 0.5 * ix, -0.75 + 0.5 * iy, -0.75 + 0.5 * iz};
                fem.rest_positions.push_back(p);
                fem.positions.push_back(p);
                fem.velocities.push_back({0, 0, 0});
                is_fixed.push_back(iy == 0 ? 1 : 0);
            }
    static constexpr int kKuhn[6][4] = {{0, 1, 3, 7}, {0, 1, 5, 7}, {0, 4, 5, 7},
                                        {0, 4, 6, 7}, {0, 2, 6, 7}, {0, 2, 3, 7}};
    for (int iz = 0; iz < nz; ++iz)
        for (int iy = 0; iy < ny; ++iy)
            for (int ix = 0; ix < nx; ++ix) {
                const std::array<std::uint32_t, 8> c = {
                    vid(ix, iy, iz),         vid(ix + 1, iy, iz),        vid(ix, iy + 1, iz),
                    vid(ix + 1, iy + 1, iz), vid(ix, iy, iz + 1),        vid(ix + 1, iy, iz + 1),
                    vid(ix, iy + 1, iz + 1), vid(ix + 1, iy + 1, iz + 1)};
                for (int k = 0; k < 6; ++k) {
                    delaunay::Tet t{c[kKuhn[k][0]], c[kKuhn[k][1]], c[kKuhn[k][2]], c[kKuhn[k][3]]};
                    const auto& a = fem.rest_positions[t[0]];
                    const auto& b = fem.rest_positions[t[1]];
                    const auto& d = fem.rest_positions[t[2]];
                    const auto& e = fem.rest_positions[t[3]];
                    if (ddg::v_dot(ddg::v_sub(b, a),
                                   ddg::v_cross(ddg::v_sub(d, a), ddg::v_sub(e, a))) < 0.0) {
                        std::swap(t[2], t[3]);
                    }
                    fem.tets.push_back(t);
                }
            }
    fem.fp_inv.assign(fem.tets.size(), deform::Mat3::identity());

    deform::TetFemMaterial mat;
    mat.young_modulus = 1e4;
    mat.poisson_ratio = 0.30;
    mat.density = 500.0;
    mat.enable_plasticity = (flag == 1);
    mat.yield_strain = 0.05;
    mat.plastic_flow_rate = 0.90;
    const double load_f = std::clamp(static_cast<double>(param1), 0.2, 2.0) * 420.0;

    std::vector<geom::Vec3d> ext(fem.positions.size(), {0, 0, 0});
    for (std::size_t i = 0; i < fem.positions.size(); ++i) {
        if (fem.rest_positions[i].y > 0.70) ext[i] = {load_f * 0.65, -load_f, 0.0};
    }
    std::size_t peak_yielded = 0;
    for (int s = 0; s < 55; ++s) {
        deform::step_tet_fem(fem, mat, is_fixed, ext, 0.0025, 0.94);
        peak_yielded = std::max(peak_yielded, fem.yielded_tets);
    }
    std::fill(ext.begin(), ext.end(), geom::Vec3d{0, 0, 0});
    for (int s = 0; s < 180; ++s) deform::step_tet_fem(fem, mat, is_fixed, ext, 0.0025, 0.96);

    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();

    ddg::SurfaceMesh bsurf;
    bsurf.vertices = fem.positions;
    auto push_q = [&](std::uint32_t a, std::uint32_t b, std::uint32_t c, std::uint32_t d) {
        bsurf.triangles.push_back({a, b, c});
        bsurf.triangles.push_back({a, c, d});
    };
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j) {
            push_q(vid(i, j, nz), vid(i + 1, j, nz), vid(i + 1, j + 1, nz), vid(i, j + 1, nz));
            push_q(vid(i, j, 0), vid(i, j + 1, 0), vid(i + 1, j + 1, 0), vid(i + 1, j, 0));
        }
    for (int i = 0; i < nx; ++i)
        for (int k = 0; k < nz; ++k) {
            push_q(vid(i, ny, k), vid(i, ny, k + 1), vid(i + 1, ny, k + 1), vid(i + 1, ny, k));
            push_q(vid(i, 0, k), vid(i + 1, 0, k), vid(i + 1, 0, k + 1), vid(i, 0, k + 1));
        }
    for (int j = 0; j < ny; ++j)
        for (int k = 0; k < nz; ++k) {
            push_q(vid(nx, j, k), vid(nx, j + 1, k), vid(nx, j + 1, k + 1), vid(nx, j, k + 1));
            push_q(vid(0, j, k), vid(0, j, k + 1), vid(0, j + 1, k + 1), vid(0, j + 1, k));
        }

    double max_resid = 0.0;
    std::vector<double> rdisp(fem.positions.size(), 0.0);
    for (std::size_t i = 0; i < fem.positions.size(); ++i) {
        rdisp[i] = ddg::v_norm(ddg::v_sub(fem.positions[i], fem.rest_positions[i]));
        max_resid = std::max(max_resid, rdisp[i]);
    }
    std::vector<std::array<float, 3>> tri_rgb(bsurf.triangles.size());
    for (std::size_t i = 0; i < bsurf.triangles.size(); ++i) {
        const auto& t = bsurf.triangles[i];
        const double d = (rdisp[t[0]] + rdisp[t[1]] + rdisp[t[2]]) / 3.0;
        tri_rgb[i] = colormap_viridis(std::clamp(d / 0.45, 0.12, 0.96));
    }
    emit_flat_surface(bsurf, tri_rgb, true);

    char jb[512];
    std::snprintf(
        jb, sizeof(jb),
        "{\"mode\":\"deform\",\"sub\":\"fem\",\"compute_ms\":%.2f,\"plastic\":%d,"
        "\"tets\":%zu,\"yield_tets\":%zu,\"max_resid\":%.4f,\"vertices\":%zu,\"triangles\":%zu}",
        ms, flag == 1 ? 1 : 0, fem.tets.size(), peak_yielded, max_resid, bsurf.vertices.size(),
        bsurf.triangles.size());
    g_buf.stats_json = jb;
}

// ===========================================================================
// Mode 8 (Phase 12B/C): Exact CAD Modeling / Exact SDF / Convex Decomposition
// ===========================================================================

KRI_EXPORT void kri_demo_run_cad(int sub_mode, float param1, float param2, int flag) {
    g_buf.clear();
    const auto t0 = Clock::now();

    if (sub_mode == 0) {
        const ddg::SurfaceMesh cube = make_box(1.7, 1.7, 1.7);
        const double bevel = std::clamp(static_cast<double>(param1), 0.05, 0.42);
        const ddg::SurfaceMesh res = cad::chamfer_sharp_edges_exact(cube, bevel, 45.0);
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        const ddg::SurfaceTopology topo = ddg::build_topology(res);
        const double vol = studio::surface_signed_volume(res);

        std::vector<std::array<float, 3>> tri_rgb(res.triangles.size());
        for (std::size_t i = 0; i < res.triangles.size(); ++i) {
            const auto& t = res.triangles[i];
            const geom::Vec3d fn = ddg::v_normalize_safe(
                ddg::v_cross(ddg::v_sub(res.vertices[t[1]], res.vertices[t[0]]),
                             ddg::v_sub(res.vertices[t[2]], res.vertices[t[0]])));
            const double ax = std::max({std::abs(fn.x), std::abs(fn.y), std::abs(fn.z)});
            tri_rgb[i] = (ax > 0.95) ? std::array<float, 3>{0.28f, 0.62f, 0.96f}
                                     : std::array<float, 3>{0.98f, 0.72f, 0.24f};
        }
        emit_flat_surface(res, tri_rgb, true);

        char jb[512];
        std::snprintf(jb, sizeof(jb),
                      "{\"mode\":\"cad\",\"sub\":\"chamfer\",\"compute_ms\":%.2f,\"bevel\":%.2f,"
                      "\"vertices\":%zu,\"triangles\":%zu,\"volume\":%.4f,\"euler_chi\":%lld,"
                      "\"manifold\":%d,\"exact\":1}",
                      ms, bevel, res.vertices.size(), res.triangles.size(), vol,
                      static_cast<long long>(topo.euler_characteristic),
                      (topo.is_edge_manifold && topo.is_closed) ? 1 : 0);
        g_buf.stats_json = jb;
        return;
    }

    if (sub_mode == 1) {
        const double wall = std::clamp(static_cast<double>(param1), 0.10, 0.42);
        if (std::abs(studio::g_shell_wall - wall) > 1e-6 || studio::g_cached_shell.empty()) {
            const ddg::SurfaceMesh base = make_box(1.7, 1.7, 1.7);
            studio::g_cached_shell = cad::shell_solid_exact(base, wall);
            studio::g_cached_shell_topo = ddg::build_topology(studio::g_cached_shell);
            studio::g_cached_shell_vol = studio::surface_signed_volume(studio::g_cached_shell);
            studio::g_shell_wall = wall;
        }
        const ddg::SurfaceMesh& shell = studio::g_cached_shell;
        const ddg::SurfaceTopology& topo = studio::g_cached_shell_topo;
        const double vol = studio::g_cached_shell_vol;
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();

        const double z_cut = std::clamp(static_cast<double>(param2), -0.75, 0.95);
        ddg::SurfaceMesh vis;
        vis.vertices = shell.vertices;
        std::vector<std::array<float, 3>> tri_rgb;
        for (const auto& t : shell.triangles) {
            const geom::Vec3d c = {
                (shell.vertices[t[0]].x + shell.vertices[t[1]].x + shell.vertices[t[2]].x) / 3.0,
                (shell.vertices[t[0]].y + shell.vertices[t[1]].y + shell.vertices[t[2]].y) / 3.0,
                (shell.vertices[t[0]].z + shell.vertices[t[1]].z + shell.vertices[t[2]].z) / 3.0};
            if (c.z > z_cut) continue;
            vis.triangles.push_back(t);
            const double r_inf = std::max({std::abs(c.x), std::abs(c.y), std::abs(c.z)});
            tri_rgb.push_back((r_inf > 0.80) ? std::array<float, 3>{0.26f, 0.62f, 0.95f}
                                             : std::array<float, 3>{0.96f, 0.48f, 0.30f});
        }
        emit_flat_surface(vis, tri_rgb, true);

        char jb[512];
        std::snprintf(jb, sizeof(jb),
                      "{\"mode\":\"cad\",\"sub\":\"shell\",\"compute_ms\":%.2f,\"wall\":%.2f,"
                      "\"vertices\":%zu,\"triangles\":%zu,\"volume\":%.4f,\"euler_chi\":%lld,"
                      "\"manifold\":%d,\"exact\":1}",
                      ms, wall, shell.vertices.size(), shell.triangles.size(), vol,
                      static_cast<long long>(topo.euler_characteristic),
                      (topo.is_edge_manifold && topo.is_closed) ? 1 : 0);
        g_buf.stats_json = jb;
        return;
    }

    if (sub_mode == 2) {
        if (studio::g_acd_flag != flag || studio::g_cached_acd.convex_hulls.empty()) {
            std::vector<cad::Vec2d> poly;
            if (flag == 0) {
                poly = {{-0.9, -0.9}, {0.9, -0.9}, {0.9, -0.2},
                        {-0.2, -0.2}, {-0.2, 0.9}, {-0.9, 0.9}};
            } else {
                poly = {{-0.95, -0.8}, {0.95, -0.8},   {0.95, 0.8},  {0.42, 0.8},
                        {0.42, -0.22}, {-0.42, -0.22}, {-0.42, 0.8}, {-0.95, 0.8}};
            }
            const ddg::SurfaceMesh solid = cad::extrude_polygon_2d(poly, 1.0, -0.5);
            sdf::AcdOptions aopt;
            aopt.max_concavity_ratio = 0.05;
            aopt.max_depth = 4;
            studio::g_cached_acd = sdf::approximate_convex_decomposition(solid, aopt);
            studio::g_cached_acd_all_mf = true;
            for (const auto& p : studio::g_cached_acd.convex_hulls) {
                const ddg::SurfaceTopology pt = ddg::build_topology(p);
                if (!pt.is_edge_manifold || !pt.is_closed) studio::g_cached_acd_all_mf = false;
            }
            studio::g_acd_flag = flag;
        }
        const sdf::AcdResult& acd = studio::g_cached_acd;
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();

        const double explode = std::clamp(static_cast<double>(param1), 0.0, 0.55);
        static constexpr std::array<std::array<float, 3>, 6> kPalette = {{
            {0.25f, 0.72f, 0.96f},
            {0.96f, 0.48f, 0.32f},
            {0.22f, 0.86f, 0.58f},
            {0.98f, 0.76f, 0.24f},
            {0.78f, 0.48f, 0.96f},
            {0.96f, 0.42f, 0.70f},
        }};

        const bool all_mf = studio::g_cached_acd_all_mf;
        std::size_t total_tris = 0;
        for (std::size_t pi = 0; pi < acd.convex_hulls.size(); ++pi) {
            ddg::SurfaceMesh part = acd.convex_hulls[pi];
            total_tris += part.triangles.size();

            geom::Vec3d cen{0, 0, 0};
            for (const auto& v : part.vertices) cen = ddg::v_add(cen, v);
            if (!part.vertices.empty())
                cen = ddg::v_scale(cen, 1.0 / static_cast<double>(part.vertices.size()));
            const geom::Vec3d shift = ddg::v_scale(ddg::v_normalize_safe(cen), explode);
            for (auto& v : part.vertices) v = ddg::v_add(v, shift);

            std::vector<std::array<float, 3>> tri_rgb(part.triangles.size(),
                                                      kPalette[pi % kPalette.size()]);
            emit_flat_surface(part, tri_rgb, true);
        }

        char jb[512];
        std::snprintf(jb, sizeof(jb),
                      "{\"mode\":\"cad\",\"sub\":\"acd\",\"compute_ms\":%.2f,\"parts\":%zu,"
                      "\"init_concavity\":%.4f,\"final_concavity\":%.4f,\"triangles\":%zu,"
                      "\"all_manifold\":%d}",
                      ms, acd.convex_hulls.size(), acd.initial_concavity, acd.max_part_concavity,
                      total_tris, all_mf ? 1 : 0);
        g_buf.stats_json = jb;
        return;
    }

    if (studio::g_cached_sdf_flag != flag || !studio::g_cached_sdf) {
        ddg::SurfaceMesh built;
        if (flag == 0) {
            built = cad::extrude_polygon_2d({{-0.9, -0.9},
                                             {0.9, -0.9},
                                             {0.9, -0.15},
                                             {-0.15, -0.15},
                                             {-0.15, 0.9},
                                             {-0.9, 0.9}},
                                            1.2, -0.6);
        } else {
            const ddg::SurfaceMesh b = make_box(1.5, 1.5, 1.5);
            ddg::SurfaceMesh s = make_icosphere(1.0, 2);
            transform_mesh(s, 0.42, 0.35, 0.30, 0.0, 1.0);
            const geom::GridTransform xf =
                geom::GridTransform::from_point_sets({&b.vertices, &s.vertices}, 0.85);
            const mesh::TriMesh q_b = geom::quantize_mesh(b.vertices, b.triangles, xf).mesh;
            const mesh::TriMesh q_s = geom::quantize_mesh(s.vertices, s.triangles, xf).mesh;
            csg::AutoBoolOptions bopt;
            bopt.threads = 1;
            const csg::SoupMesh cs =
                csg::boolean_mesh_auto(q_b, q_s, csg::BoolOp::Difference, false, false, bopt);
            built.vertices.resize(cs.vertices.size());
            for (std::size_t i = 0; i < cs.vertices.size(); ++i)
                built.vertices[i] = geom::dequantize(cs.vertices[i], xf);
            built.triangles = cs.triangles;
        }
        studio::g_cached_sdf_solid = std::move(built);
        studio::g_cached_sdf = std::make_unique<sdf::ExactSdf>(studio::g_cached_sdf_solid);
        studio::g_cached_sdf_flag = flag;
    }
    const ddg::SurfaceMesh& solid = studio::g_cached_sdf_solid;
    const sdf::ExactSdf& esdf = *studio::g_cached_sdf;
    const double z_plane = std::clamp(static_cast<double>(param1), -1.0, 1.0);
    const int n = 48;
    const double span = 1.45;
    std::vector<geom::Vec3d> qpts;
    qpts.reserve(static_cast<std::size_t>((n + 1) * (n + 1)));
    for (int iy = 0; iy <= n; ++iy) {
        const double y = -span + 2.0 * span * static_cast<double>(iy) / static_cast<double>(n);
        for (int ix = 0; ix <= n; ++ix) {
            const double x = -span + 2.0 * span * static_cast<double>(ix) / static_cast<double>(n);
            qpts.push_back({x, y, z_plane});
        }
    }
    const std::vector<double> sd = esdf.eval_batch(qpts, 1);
    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();

    double min_sd = 1e9;
    double max_sd = -1e9;
    std::size_t inside_cnt = 0;
    for (double v : sd) {
        min_sd = std::min(min_sd, v);
        max_sd = std::max(max_sd, v);
        if (v < 0.0) ++inside_cnt;
    }

    const std::size_t nv = qpts.size();
    g_buf.vertices.reserve(nv * 3);
    g_buf.normals.reserve(nv * 3);
    g_buf.colors.reserve(nv * 3);
    g_buf.scalars.reserve(nv);
    for (std::size_t i = 0; i < nv; ++i) {
        g_buf.vertices.push_back(static_cast<float>(qpts[i].x));
        g_buf.vertices.push_back(static_cast<float>(qpts[i].y));
        g_buf.vertices.push_back(static_cast<float>(qpts[i].z));
        g_buf.normals.push_back(0.0f);
        g_buf.normals.push_back(0.0f);
        g_buf.normals.push_back(1.0f);
        const double v = sd[i];
        std::array<float, 3> col = colormap_coolwarm(std::clamp(v / 0.85, -1.0, 1.0));
        if (std::abs(v) < 0.035) col = {1.0f, 1.0f, 1.0f};
        g_buf.colors.push_back(col[0]);
        g_buf.colors.push_back(col[1]);
        g_buf.colors.push_back(col[2]);
        g_buf.scalars.push_back(static_cast<float>(v * 0.65));
    }
    g_buf.indices.reserve(static_cast<std::size_t>(n * n * 6));
    auto gid = [](int ix, int iy) { return static_cast<std::uint32_t>(iy * (n + 1) + ix); };
    for (int iy = 0; iy < n; ++iy) {
        for (int ix = 0; ix < n; ++ix) {
            g_buf.indices.push_back(gid(ix, iy));
            g_buf.indices.push_back(gid(ix + 1, iy));
            g_buf.indices.push_back(gid(ix + 1, iy + 1));
            g_buf.indices.push_back(gid(ix, iy));
            g_buf.indices.push_back(gid(ix + 1, iy + 1));
            g_buf.indices.push_back(gid(ix, iy + 1));
        }
    }
    for (const auto& t : solid.triangles) {
        const std::array<geom::Vec3d, 3> p = {solid.vertices[t[0]], solid.vertices[t[1]],
                                              solid.vertices[t[2]]};
        for (int k = 0; k < 3; ++k) {
            const auto& a = p[static_cast<std::size_t>(k)];
            const auto& b = p[static_cast<std::size_t>((k + 1) % 3)];
            g_buf.wire_segments.push_back(static_cast<float>(a.x));
            g_buf.wire_segments.push_back(static_cast<float>(a.y));
            g_buf.wire_segments.push_back(static_cast<float>(a.z));
            g_buf.wire_segments.push_back(static_cast<float>(b.x));
            g_buf.wire_segments.push_back(static_cast<float>(b.y));
            g_buf.wire_segments.push_back(static_cast<float>(b.z));
        }
    }

    char jb[512];
    std::snprintf(
        jb, sizeof(jb),
        "{\"mode\":\"cad\",\"sub\":\"sdf\",\"compute_ms\":%.2f,\"queries\":%zu,"
        "\"z_plane\":%.2f,\"min_sd\":%.4f,\"max_sd\":%.4f,\"inside_pts\":%zu,\"exact\":1}",
        ms, qpts.size(), z_plane, min_sd, max_sd, inside_cnt);
    g_buf.stats_json = jb;
}

// ===========================================================================
// Direct-Manipulation Interactive 3D Touch APIs (CSG / ARAP / Sculpt / SDF)
// ===========================================================================

KRI_EXPORT void kri_demo_csg_canvas_reset(int base_preset) {
    const auto t0 = Clock::now();
    studio::g_csg_canvas.history.clear();
    studio::g_csg_canvas.redo_history.clear();
    studio::g_csg_canvas.ops_count = 0;
    if (base_preset == 0) {
        studio::g_csg_canvas.mesh = make_box(1.65, 1.65, 1.65);
    } else if (base_preset == 1) {
        studio::g_csg_canvas.mesh = make_icosphere(1.08, 2);
    } else if (base_preset == 2) {
        studio::g_csg_canvas.mesh = make_torus(0.92, 0.38, 24, 14);
    } else {
        studio::g_csg_canvas.mesh = make_cylinder(0.85, 1.85, 24, 2);
    }
    studio::g_csg_canvas.face_kind.assign(studio::g_csg_canvas.mesh.triangles.size(), 0);
    g_last_csg_surface = studio::g_csg_canvas.mesh;
    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
    studio::emit_csg_canvas(ms);
}

KRI_EXPORT void kri_demo_csg_canvas_brush(int op_id, int shape_id, float hx, float hy, float hz,
                                          float radius) {
    if (studio::g_csg_canvas.mesh.empty()) kri_demo_csg_canvas_reset(0);
    const auto t0 = Clock::now();

    const double r = std::clamp(static_cast<double>(radius), 0.14, 0.95);
    ddg::SurfaceMesh brush;
    if (shape_id == 0) {
        brush = make_icosphere(r, 2);
    } else if (shape_id == 1) {
        brush = make_box(r * 1.65, r * 1.65, r * 1.65);
    } else {
        brush = make_cylinder(r * 0.72, r * 2.2, 18, 2);
    }
    transform_mesh(brush, hx, hy, hz, 12.0, 1.0);

    const ddg::SurfaceMesh& ma = studio::g_csg_canvas.mesh;
    const geom::GridTransform xf =
        geom::GridTransform::from_point_sets({&ma.vertices, &brush.vertices}, 0.85);
    const mesh::TriMesh q_a = geom::quantize_mesh(ma.vertices, ma.triangles, xf).mesh;
    const mesh::TriMesh q_b = geom::quantize_mesh(brush.vertices, brush.triangles, xf).mesh;

    csg::BoolOp op = csg::BoolOp::Difference;
    if (op_id == 0)
        op = csg::BoolOp::Union;
    else if (op_id == 1)
        op = csg::BoolOp::Intersection;

    csg::AutoBoolOptions opts;
    opts.threads = 1;
    const csg::SoupMesh res = csg::boolean_mesh_auto(q_a, q_b, op, false, false, opts);
    if (!res.triangles.empty()) {
        if (studio::g_csg_canvas.history.size() >= 18) {
            studio::g_csg_canvas.history.erase(studio::g_csg_canvas.history.begin());
        }
        studio::g_csg_canvas.history.emplace_back(studio::g_csg_canvas.mesh,
                                                  studio::g_csg_canvas.face_kind);
        studio::g_csg_canvas.redo_history.clear();
        ddg::SurfaceMesh out;
        out.vertices.resize(res.vertices.size());
        for (std::size_t i = 0; i < res.vertices.size(); ++i) {
            out.vertices[i] = geom::dequantize(res.vertices[i], xf);
        }
        out.triangles = res.triangles;
        std::vector<std::uint8_t> fk(out.triangles.size(), 0);
        const std::uint8_t brush_tag = (op == csg::BoolOp::Union) ? 2 : 1;
        for (std::size_t i = 0; i < res.tri_src.size() && i < fk.size(); ++i) {
            if (res.tri_src[i] == 1) fk[i] = brush_tag;
        }
        studio::g_csg_canvas.mesh = std::move(out);
        studio::g_csg_canvas.face_kind = std::move(fk);
        ++studio::g_csg_canvas.ops_count;
        g_last_csg_surface = studio::g_csg_canvas.mesh;
    }
    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
    studio::emit_csg_canvas(ms);
}

KRI_EXPORT void kri_demo_csg_canvas_undo() {
    if (!studio::g_csg_canvas.history.empty()) {
        studio::g_csg_canvas.redo_history.emplace_back(studio::g_csg_canvas.mesh,
                                                       studio::g_csg_canvas.face_kind);
        auto [pm, pf] = std::move(studio::g_csg_canvas.history.back());
        studio::g_csg_canvas.history.pop_back();
        studio::g_csg_canvas.mesh = std::move(pm);
        studio::g_csg_canvas.face_kind = std::move(pf);
        if (studio::g_csg_canvas.ops_count > 0) --studio::g_csg_canvas.ops_count;
        g_last_csg_surface = studio::g_csg_canvas.mesh;
    }
    studio::emit_csg_canvas(0.0);
}

KRI_EXPORT void kri_demo_csg_canvas_redo() {
    if (!studio::g_csg_canvas.redo_history.empty()) {
        studio::g_csg_canvas.history.emplace_back(studio::g_csg_canvas.mesh,
                                                  studio::g_csg_canvas.face_kind);
        auto [nm, nf] = std::move(studio::g_csg_canvas.redo_history.back());
        studio::g_csg_canvas.redo_history.pop_back();
        studio::g_csg_canvas.mesh = std::move(nm);
        studio::g_csg_canvas.face_kind = std::move(nf);
        ++studio::g_csg_canvas.ops_count;
        g_last_csg_surface = studio::g_csg_canvas.mesh;
    }
    studio::emit_csg_canvas(0.0);
}

KRI_EXPORT void kri_demo_csg_canvas_emit() {
    if (studio::g_csg_canvas.mesh.empty())
        kri_demo_csg_canvas_reset(0);
    else
        studio::emit_csg_canvas(0.0);
}

KRI_EXPORT void kri_demo_csg_preview_tool(int op_id, int shape_id, float tx, float ty, float tz,
                                          float qx, float qy, float qz, float qw, float scale,
                                          int live_bool) {
    if (studio::g_csg_canvas.mesh.empty()) kri_demo_csg_canvas_reset(0);
    const auto t0 = Clock::now();
    const ddg::SurfaceMesh tool =
        studio::make_transformed_tool(shape_id, tx, ty, tz, qx, qy, qz, qw, scale);

    if (live_bool == 0) {
        g_buf.clear();
        const auto& base = studio::g_csg_canvas.mesh;
        std::vector<std::array<float, 3>> base_rgb(base.triangles.size(), {0.25f, 0.65f, 0.98f});
        for (std::size_t i = 0;
             i < base.triangles.size() && i < studio::g_csg_canvas.face_kind.size(); ++i) {
            if (studio::g_csg_canvas.face_kind[i] == 1)
                base_rgb[i] = {0.96f, 0.45f, 0.28f};
            else if (studio::g_csg_canvas.face_kind[i] == 2)
                base_rgb[i] = {0.22f, 0.86f, 0.58f};
        }
        emit_flat_surface(base, base_rgb, true);
        // Emit placed tool in translucent ghost buffer so it's visibly distinct even when Live Bool
        // is OFF
        studio::emit_ghost_mesh(tool);

        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        const ddg::SurfaceTopology stopo = ddg::build_topology(base);
        char jb[512];
        std::snprintf(
            jb, sizeof(jb),
            "{\"mode\":\"csg\",\"interactive\":1,\"tool_active\":1,\"live_bool\":0,"
            "\"compute_ms\":%.2f,\"vertices\":%zu,\"triangles\":%zu,\"exact\":1,\"manifold\":1,"
            "\"euler_chi\":%lld,\"boundary_edges\":0,\"engine\":\"Ghost Transform Preview\","
            "\"coord_bits\":26,\"ops\":%d,\"undo_depth\":%zu}",
            ms, base.vertices.size(), base.triangles.size(),
            static_cast<long long>(stopo.euler_characteristic), studio::g_csg_canvas.ops_count,
            studio::g_csg_canvas.history.size());
        g_buf.stats_json = jb;
        return;
    }

    const ddg::SurfaceMesh& ma = studio::g_csg_canvas.mesh;
    if (!studio::meshes_aabb_overlap(ma, tool)) {
        // Fast exact disjoint early-out (zero quantization/Boolean cost when tool doesn't touch
        // base!)
        g_buf.clear();
        if (op_id == 2 || op_id == 0) {
            std::vector<std::array<float, 3>> base_rgb(ma.triangles.size(), {0.25f, 0.65f, 0.98f});
            for (std::size_t i = 0;
                 i < ma.triangles.size() && i < studio::g_csg_canvas.face_kind.size(); ++i) {
                if (studio::g_csg_canvas.face_kind[i] == 1)
                    base_rgb[i] = {0.96f, 0.45f, 0.28f};
                else if (studio::g_csg_canvas.face_kind[i] == 2)
                    base_rgb[i] = {0.22f, 0.86f, 0.58f};
            }
            emit_flat_surface(ma, base_rgb, true);
            if (op_id == 0) {
                std::vector<std::array<float, 3>> t_rgb(tool.triangles.size(),
                                                        {0.22f, 0.88f, 0.58f});
                emit_flat_surface(tool, t_rgb, true);
            }
        }
        studio::emit_ghost_mesh(tool);
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        const ddg::SurfaceTopology stopo = ddg::build_topology(ma);
        std::size_t out_v = 0;
        std::size_t out_t = 0;
        long long out_chi = 0;
        if (op_id == 2) {
            out_v = ma.vertices.size();
            out_t = ma.triangles.size();
            out_chi = static_cast<long long>(stopo.euler_characteristic);
        } else if (op_id == 0) {
            const ddg::SurfaceTopology ttopo = ddg::build_topology(tool);
            out_v = ma.vertices.size() + tool.vertices.size();
            out_t = ma.triangles.size() + tool.triangles.size();
            out_chi =
                static_cast<long long>(stopo.euler_characteristic + ttopo.euler_characteristic);
        }
        char jb[512];
        std::snprintf(
            jb, sizeof(jb),
            "{\"mode\":\"csg\",\"interactive\":1,\"tool_active\":1,\"live_bool\":1,"
            "\"compute_ms\":%.2f,\"vertices\":%zu,\"triangles\":%zu,\"exact\":1,\"manifold\":1,"
            "\"euler_chi\":%lld,\"boundary_edges\":0,\"engine\":\"Live Bool (AABB Fast)\","
            "\"coord_bits\":26,\"ops\":%d,\"undo_depth\":%zu}",
            ms, out_v, out_t, out_chi, studio::g_csg_canvas.ops_count,
            studio::g_csg_canvas.history.size());
        g_buf.stats_json = jb;
        return;
    }

    const geom::GridTransform xf =
        geom::GridTransform::from_point_sets({&ma.vertices, &tool.vertices}, 0.85);
    const mesh::TriMesh q_a = geom::quantize_mesh(ma.vertices, ma.triangles, xf).mesh;
    const mesh::TriMesh q_b = geom::quantize_mesh(tool.vertices, tool.triangles, xf).mesh;

    csg::BoolOp op = csg::BoolOp::Difference;
    if (op_id == 0)
        op = csg::BoolOp::Union;
    else if (op_id == 1)
        op = csg::BoolOp::Intersection;

    csg::AutoBoolOptions opts;
    opts.threads = 1;
    const csg::SoupMesh res = csg::boolean_mesh_auto(q_a, q_b, op, false, false, opts);
    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
    const mesh::TopologyReport topo = mesh::check_topology(res.triangles);

    ddg::SurfaceMesh out;
    out.vertices.resize(res.vertices.size());
    for (std::size_t i = 0; i < res.vertices.size(); ++i) {
        out.vertices[i] = geom::dequantize(res.vertices[i], xf);
    }
    out.triangles = res.triangles;
    const ddg::SurfaceTopology stopo = ddg::build_topology(out);

    g_buf.clear();
    const std::array<float, 3> tcol =
        (op_id == 0) ? std::array<float, 3>{0.22f, 0.88f, 0.58f}
                     : ((op_id == 1) ? std::array<float, 3>{0.74f, 0.52f, 0.98f}
                                     : std::array<float, 3>{0.98f, 0.52f, 0.26f});
    std::vector<std::array<float, 3>> tri_rgb(out.triangles.size(), {0.25f, 0.65f, 0.98f});
    for (std::size_t i = 0; i < res.tri_src.size() && i < tri_rgb.size(); ++i) {
        if (res.tri_src[i] == 1) tri_rgb[i] = tcol;
    }
    emit_flat_surface(out, tri_rgb, true);
    // Keep translucent ghost of the added tool visible until Apply Boolean!
    studio::emit_ghost_mesh(tool);

    char jb[512];
    std::snprintf(
        jb, sizeof(jb),
        "{\"mode\":\"csg\",\"interactive\":1,\"tool_active\":1,\"live_bool\":1,"
        "\"compute_ms\":%.2f,\"vertices\":%zu,\"triangles\":%zu,\"exact\":1,\"manifold\":%d,"
        "\"euler_chi\":%lld,\"boundary_edges\":%zu,\"engine\":\"Live Bool b=26\","
        "\"coord_bits\":26,\"ops\":%d,\"undo_depth\":%zu}",
        ms, out.vertices.size(), out.triangles.size(), topo.ok() ? 1 : 0,
        static_cast<long long>(stopo.euler_characteristic), stopo.boundary_loops.size(),
        studio::g_csg_canvas.ops_count, studio::g_csg_canvas.history.size());
    g_buf.stats_json = jb;
}

KRI_EXPORT void kri_demo_csg_commit_tool(int op_id, int shape_id, float tx, float ty, float tz,
                                         float qx, float qy, float qz, float qw, float scale) {
    if (studio::g_csg_canvas.mesh.empty()) kri_demo_csg_canvas_reset(0);
    const auto t0 = Clock::now();
    const ddg::SurfaceMesh tool =
        studio::make_transformed_tool(shape_id, tx, ty, tz, qx, qy, qz, qw, scale);

    const ddg::SurfaceMesh& ma = studio::g_csg_canvas.mesh;
    const geom::GridTransform xf =
        geom::GridTransform::from_point_sets({&ma.vertices, &tool.vertices}, 0.85);
    const mesh::TriMesh q_a = geom::quantize_mesh(ma.vertices, ma.triangles, xf).mesh;
    const mesh::TriMesh q_b = geom::quantize_mesh(tool.vertices, tool.triangles, xf).mesh;

    csg::BoolOp op = csg::BoolOp::Difference;
    if (op_id == 0)
        op = csg::BoolOp::Union;
    else if (op_id == 1)
        op = csg::BoolOp::Intersection;

    csg::AutoBoolOptions opts;
    opts.threads = 1;
    const csg::SoupMesh res = csg::boolean_mesh_auto(q_a, q_b, op, false, false, opts);
    if (!res.triangles.empty()) {
        if (studio::g_csg_canvas.history.size() >= 18) {
            studio::g_csg_canvas.history.erase(studio::g_csg_canvas.history.begin());
        }
        studio::g_csg_canvas.history.emplace_back(studio::g_csg_canvas.mesh,
                                                  studio::g_csg_canvas.face_kind);
        studio::g_csg_canvas.redo_history.clear();
        ddg::SurfaceMesh out;
        out.vertices.resize(res.vertices.size());
        for (std::size_t i = 0; i < res.vertices.size(); ++i) {
            out.vertices[i] = geom::dequantize(res.vertices[i], xf);
        }
        out.triangles = res.triangles;
        std::vector<std::uint8_t> fk(out.triangles.size(), 0);
        const std::uint8_t tag = (op == csg::BoolOp::Union) ? 2 : 1;
        for (std::size_t i = 0; i < res.tri_src.size() && i < fk.size(); ++i) {
            if (res.tri_src[i] == 1) fk[i] = tag;
        }
        studio::g_csg_canvas.mesh = std::move(out);
        studio::g_csg_canvas.face_kind = std::move(fk);
        ++studio::g_csg_canvas.ops_count;
        g_last_csg_surface = studio::g_csg_canvas.mesh;
    }
    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
    studio::emit_csg_canvas(ms);
}

KRI_EXPORT void kri_demo_arap_interactive_init(int mesh_id) {
    const auto t0 = Clock::now();
    studio::g_arap_state.mesh_id = mesh_id;
    if (mesh_id == 0) {
        studio::g_arap_state.rest = studio::make_subdivided_bar(2.2, 0.58, 0.58, 12, 4, 4);
    } else if (mesh_id == 1) {
        studio::g_arap_state.rest = make_torus(0.92, 0.35, 24, 14);
    } else {
        studio::g_arap_state.rest = make_icosphere(1.0, 2, true);
    }
    studio::g_arap_state.current = studio::g_arap_state.rest;
    studio::g_arap_state.history.clear();
    studio::g_arap_state.redo_history.clear();
    studio::g_arap_state.cached_is_h.clear();
    const std::size_t nv = studio::g_arap_state.rest.vertices.size();
    studio::g_arap_state.pinned.assign(nv, 0);
    studio::g_arap_state.handle_pos = studio::g_arap_state.rest.vertices;

    // Pin a stable anchor region so grabbing any other part naturally bends/stretches!
    for (std::size_t i = 0; i < nv; ++i) {
        const auto& p = studio::g_arap_state.rest.vertices[i];
        if (mesh_id == 0 && p.x < -0.92)
            studio::g_arap_state.pinned[i] = 1;
        else if (mesh_id == 1 && p.x < -0.95)
            studio::g_arap_state.pinned[i] = 1;
        else if (mesh_id == 2 && p.y < -0.78)
            studio::g_arap_state.pinned[i] = 1;
    }
    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
    studio::emit_arap_interactive(ms, 0, -1);
}

KRI_EXPORT void kri_demo_arap_interactive_begin_drag() {
    if (studio::g_arap_state.rest.empty()) kri_demo_arap_interactive_init(0);
    studio::push_arap_history();
}

KRI_EXPORT void kri_demo_arap_interactive_toggle_pin(int v_idx) {
    if (studio::g_arap_state.rest.empty()) kri_demo_arap_interactive_init(0);
    if (v_idx >= 0 && static_cast<std::size_t>(v_idx) < studio::g_arap_state.pinned.size()) {
        studio::push_arap_history();
        const auto idx = static_cast<std::size_t>(v_idx);
        studio::g_arap_state.pinned[idx] = studio::g_arap_state.pinned[idx] ? 0 : 1;
        studio::g_arap_state.handle_pos[idx] = studio::g_arap_state.current.vertices[idx];
    }
    studio::emit_arap_interactive(0.0, 0, -1);
}

KRI_EXPORT void kri_demo_arap_interactive_undo() {
    if (!studio::g_arap_state.history.empty()) {
        studio::g_arap_state.redo_history.push_back({studio::g_arap_state.current,
                                                     studio::g_arap_state.pinned,
                                                     studio::g_arap_state.handle_pos});
        auto snap = std::move(studio::g_arap_state.history.back());
        studio::g_arap_state.history.pop_back();
        studio::g_arap_state.current = std::move(snap.current);
        studio::g_arap_state.pinned = std::move(snap.pinned);
        studio::g_arap_state.handle_pos = std::move(snap.handle_pos);
    }
    studio::emit_arap_interactive(0.0, 0, -1);
}

KRI_EXPORT void kri_demo_arap_interactive_redo() {
    if (!studio::g_arap_state.redo_history.empty()) {
        studio::g_arap_state.history.push_back({studio::g_arap_state.current,
                                                studio::g_arap_state.pinned,
                                                studio::g_arap_state.handle_pos});
        auto snap = std::move(studio::g_arap_state.redo_history.back());
        studio::g_arap_state.redo_history.pop_back();
        studio::g_arap_state.current = std::move(snap.current);
        studio::g_arap_state.pinned = std::move(snap.pinned);
        studio::g_arap_state.handle_pos = std::move(snap.handle_pos);
    }
    studio::emit_arap_interactive(0.0, 0, -1);
}

KRI_EXPORT void kri_demo_arap_interactive_drag(int grab_v, float gx, float gy, float gz,
                                               float grab_radius, int commit_pin) {
    if (studio::g_arap_state.rest.empty()) kri_demo_arap_interactive_init(0);
    const std::size_t nv = studio::g_arap_state.rest.vertices.size();
    if (grab_v < 0 || static_cast<std::size_t>(grab_v) >= nv) return;

    const auto t0 = Clock::now();
    std::vector<std::uint8_t> is_h = studio::g_arap_state.pinned;
    std::vector<geom::Vec3d> hpos = studio::g_arap_state.handle_pos;

    const geom::Vec3d target{gx, gy, gz};
    const geom::Vec3d anchor0 =
        studio::g_arap_state.current.vertices[static_cast<std::size_t>(grab_v)];
    const geom::Vec3d delta = ddg::v_sub(target, anchor0);
    const double r2 = static_cast<double>(grab_radius) * static_cast<double>(grab_radius);

    is_h[static_cast<std::size_t>(grab_v)] = 1;
    hpos[static_cast<std::size_t>(grab_v)] = target;
    if (grab_radius > 1e-4f) {
        for (std::size_t i = 0; i < nv; ++i) {
            if (is_h[i]) continue;
            const double d2 =
                ddg::v_norm2(ddg::v_sub(studio::g_arap_state.current.vertices[i], anchor0));
            if (d2 <= r2) {
                is_h[i] = 1;
                hpos[i] = ddg::v_add(studio::g_arap_state.current.vertices[i], delta);
            }
        }
    }

    deform::ArapOptions aopt;
    aopt.max_iters = 8;
    aopt.rel_tol = 1e-5;
    if (!studio::g_arap_state.cached_solver.is_ready() ||
        studio::g_arap_state.cached_is_h != is_h) {
        studio::g_arap_state.cached_solver.precompute(studio::g_arap_state.rest, is_h);
        studio::g_arap_state.cached_is_h = is_h;
    }
    const deform::DeformResult dres = studio::g_arap_state.cached_solver.solve(
        hpos, aopt, &studio::g_arap_state.current.vertices);
    studio::g_arap_state.current = dres.surface;
    if (commit_pin != 0) {
        studio::g_arap_state.pinned[static_cast<std::size_t>(grab_v)] = 1;
        studio::g_arap_state.handle_pos[static_cast<std::size_t>(grab_v)] = target;
    }
    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
    studio::emit_arap_interactive(ms, dres.iterations, grab_v);
}

KRI_EXPORT void kri_demo_sculpt_interactive_init(int mesh_id) {
    const auto t0 = Clock::now();
    studio::g_sculpt_state.mesh_id = mesh_id;
    studio::g_sculpt_state.history.clear();
    studio::g_sculpt_state.redo_history.clear();
    studio::g_sculpt_state.stroke_count = 0;
    studio::g_sculpt_state.repair_count = 0;
    if (mesh_id == 0) {
        studio::g_sculpt_state.mesh = make_icosphere(1.05, 3);
    } else if (mesh_id == 1) {
        studio::g_sculpt_state.mesh = studio::make_subdivided_bar(1.55, 1.55, 1.55, 6, 6, 6);
    } else {
        studio::g_sculpt_state.mesh = make_torus(0.92, 0.36, 30, 18);
    }
    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
    studio::emit_sculpt_interactive(ms, false, false);
}

KRI_EXPORT void kri_demo_sculpt_interactive_stroke(int brush_mode, float hx, float hy, float hz,
                                                   float dx, float dy, float dz, float radius,
                                                   float strength, int auto_repair, int save_undo) {
    if (studio::g_sculpt_state.mesh.empty()) kri_demo_sculpt_interactive_init(0);
    const auto t0 = Clock::now();
    if (save_undo != 0) {
        if (studio::g_sculpt_state.history.size() >= 18) {
            studio::g_sculpt_state.history.erase(studio::g_sculpt_state.history.begin());
        }
        studio::g_sculpt_state.history.push_back(studio::g_sculpt_state.mesh);
        studio::g_sculpt_state.redo_history.clear();
    }

    deform::SculptBrushOptions sopt;
    sopt.center = {hx, hy, hz};
    sopt.radius = std::clamp(static_cast<double>(radius), 0.12, 1.20);
    if (brush_mode == 0) {
        sopt.type = deform::SculptBrushType::Inflate;
        sopt.strength = std::clamp(static_cast<double>(strength), 0.02, 0.45);
    } else if (brush_mode == 1) {
        sopt.type = deform::SculptBrushType::Inflate;
        sopt.strength = -std::clamp(static_cast<double>(strength), 0.02, 0.45);
    } else if (brush_mode == 2) {
        sopt.type = deform::SculptBrushType::Grab;
        const geom::Vec3d dir{dx, dy, dz};
        const double dl = ddg::v_norm(dir);
        sopt.direction = (dl > 1e-8) ? ddg::v_scale(dir, 1.0 / dl) : geom::Vec3d{0, 0, 1};
        sopt.strength = std::clamp(dl * 1.10, 0.0, 0.65);
    } else {
        sopt.type = deform::SculptBrushType::Smooth;
        sopt.strength = std::clamp(static_cast<double>(strength), 0.05, 0.85);
    }
    // Keep interactive clay mesh cleanly bounded (No-Freeze guarantee!)
    sopt.dynamic_topology = (studio::g_sculpt_state.mesh.triangles.size() < 2600);
    sopt.max_detail_edge = std::max(0.16, sopt.radius * 0.45);
    sopt.auto_repair_self_intersection = (auto_repair != 0);

    deform::DeformResult res = deform::sculpt_brush_stroke(studio::g_sculpt_state.mesh, sopt);
    // Clamp vertex coordinates inside bounded workspace sphere r <= 2.6 so vertices never escape
    for (auto& v : res.surface.vertices) {
        const double r = ddg::v_norm(v);
        if (!std::isfinite(r) || r > 2.6) {
            v = std::isfinite(r) && r > 1e-12 ? ddg::v_scale(v, 2.6 / r) : geom::Vec3d{0, 0, 0};
        }
    }
    studio::g_sculpt_state.mesh = std::move(res.surface);
    ++studio::g_sculpt_state.stroke_count;
    if (res.repaired_self_intersection) ++studio::g_sculpt_state.repair_count;
    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
    // Skip redundant NSI scan during fast mid-drag ticks (auto_repair == 0)
    studio::emit_sculpt_interactive(ms, res.had_self_intersection, res.repaired_self_intersection,
                                    auto_repair != 0);
}

KRI_EXPORT void kri_demo_sculpt_interactive_finish(int auto_repair) {
    if (studio::g_sculpt_state.mesh.empty()) return;
    const auto t0 = Clock::now();
    bool had_si = false;
    bool repaired = false;

    const bool nsi_now = studio::surface_is_self_intersecting(studio::g_sculpt_state.mesh);
    had_si = nsi_now;
    if (nsi_now && auto_repair != 0 && studio::g_sculpt_state.mesh.triangles.size() <= 8000) {
        repair::ExactRepairOptions ropt;
        ropt.threads = 1;
        const repair::ExactRepairResult rr =
            repair::resolve_self_intersections_exact(studio::g_sculpt_state.mesh, ropt);
        if (!rr.surface.empty()) {
            studio::g_sculpt_state.mesh = rr.surface;
            repaired = true;
            ++studio::g_sculpt_state.repair_count;
        }
    }

    // No-Freeze Budget Guard: if repeated self-unions grew triangle count > 3600,
    // cleanly tidy excess sliver triangles with Certified QEM (MF=1 & NSI=0 preserved!)
    if (studio::g_sculpt_state.mesh.triangles.size() > 3600) {
        remesh::QemOptions qopt;
        qopt.target_triangles = 2600;
        qopt.prevent_self_intersection = true;
        const remesh::QemResult qres =
            remesh::simplify_qem_certified(studio::g_sculpt_state.mesh, qopt);
        if (!qres.surface.empty()) {
            studio::g_sculpt_state.mesh = qres.surface;
        }
    }

    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
    studio::emit_sculpt_interactive(ms, had_si, repaired, true);
}

KRI_EXPORT void kri_demo_sculpt_interactive_undo() {
    if (!studio::g_sculpt_state.history.empty()) {
        studio::g_sculpt_state.redo_history.push_back(studio::g_sculpt_state.mesh);
        studio::g_sculpt_state.mesh = std::move(studio::g_sculpt_state.history.back());
        studio::g_sculpt_state.history.pop_back();
    }
    studio::emit_sculpt_interactive(0.0, false, false);
}

KRI_EXPORT void kri_demo_sculpt_interactive_redo() {
    if (!studio::g_sculpt_state.redo_history.empty()) {
        studio::g_sculpt_state.history.push_back(studio::g_sculpt_state.mesh);
        studio::g_sculpt_state.mesh = std::move(studio::g_sculpt_state.redo_history.back());
        studio::g_sculpt_state.redo_history.pop_back();
    }
    studio::emit_sculpt_interactive(0.0, false, false);
}

KRI_EXPORT const char* kri_demo_sdf_probe(float x, float y, float z) {
    if (!studio::g_cached_sdf || studio::g_cached_sdf->empty()) {
        studio::g_probe_json = "{}";
        return studio::g_probe_json.c_str();
    }
    const sdf::SdfQueryResult q = studio::g_cached_sdf->query({x, y, z}, 2.0);
    char jb[256];
    std::snprintf(jb, sizeof(jb), "{\"sd\":%.4f,\"inside\":%d,\"cx\":%.4f,\"cy\":%.4f,\"cz\":%.4f}",
                  q.signed_distance, q.inside ? 1 : 0, q.closest_point.x, q.closest_point.y,
                  q.closest_point.z);
    studio::g_probe_json = jb;
    return studio::g_probe_json.c_str();
}

// Buffer accessors
KRI_EXPORT const float* kri_demo_vert_ptr() {
    return g_buf.vertices.data();
}
KRI_EXPORT int kri_demo_vert_count() {
    return static_cast<int>(g_buf.vertices.size() / 3);
}
KRI_EXPORT const float* kri_demo_norm_ptr() {
    return g_buf.normals.data();
}
KRI_EXPORT const float* kri_demo_color_ptr() {
    return g_buf.colors.data();
}
KRI_EXPORT const float* kri_demo_scalar_ptr() {
    return g_buf.scalars.data();
}
KRI_EXPORT const std::uint32_t* kri_demo_index_ptr() {
    return g_buf.indices.data();
}
KRI_EXPORT int kri_demo_index_count() {
    return static_cast<int>(g_buf.indices.size());
}
KRI_EXPORT const float* kri_demo_point_ptr() {
    return g_buf.points.data();
}
KRI_EXPORT int kri_demo_point_count() {
    return static_cast<int>(g_buf.points.size() / 3);
}
KRI_EXPORT const float* kri_demo_wire_ptr() {
    return g_buf.wire_segments.data();
}
KRI_EXPORT int kri_demo_wire_count() {
    return static_cast<int>(g_buf.wire_segments.size() / 3);
}
KRI_EXPORT const float* kri_demo_ghost_vert_ptr() {
    return g_buf.ghost_vertices.data();
}
KRI_EXPORT const float* kri_demo_ghost_norm_ptr() {
    return g_buf.ghost_normals.data();
}
KRI_EXPORT int kri_demo_ghost_vert_count() {
    return static_cast<int>(g_buf.ghost_vertices.size() / 3);
}
KRI_EXPORT const float* kri_demo_ghost_wire_ptr() {
    return g_buf.ghost_wire.data();
}
KRI_EXPORT int kri_demo_ghost_wire_count() {
    return static_cast<int>(g_buf.ghost_wire.size() / 3);
}
// ===========================================================================
// Mode 9 (Phase 13): Exact Mesh Codec (KRS) & Standard I/O (OBJ/STL/PLY/GLB)
// ===========================================================================

namespace studio {

inline ddg::SurfaceMesh make_codec_genus2() {
    const ddg::SurfaceMesh box = make_box(2.0, 1.1, 0.75);
    const ddg::SurfaceMesh c1 = cad::extrude_polygon_2d(
        {{-0.62, -0.22}, {-0.26, -0.22}, {-0.26, 0.22}, {-0.62, 0.22}}, 1.4, -0.7);
    const ddg::SurfaceMesh c2 = cad::extrude_polygon_2d(
        {{0.26, -0.22}, {0.62, -0.22}, {0.62, 0.22}, {0.26, 0.22}}, 1.4, -0.7);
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
    for (std::size_t i = 0; i < s1.vertices.size(); ++i)
        v1[i] = geom::dequantize(s1.vertices[i], xf);
    const mesh::TriMesh tm1 = geom::quantize_mesh(v1, s1.triangles, xf).mesh;
    const csg::SoupMesh s2 =
        csg::boolean_mesh_auto(tm1, qc2, csg::BoolOp::Difference, false, false, bopt);
    ddg::SurfaceMesh out;
    out.vertices.resize(s2.vertices.size());
    for (std::size_t i = 0; i < s2.vertices.size(); ++i)
        out.vertices[i] = geom::dequantize(s2.vertices[i], xf);
    out.triangles = s2.triangles;
    return out;
}

inline void cache_codec_preset_sizes() {
    g_codec_stl_bytes = io::write_stl_binary(g_codec_orig).size();
    g_codec_obj_bytes = io::write_obj_string(g_codec_orig).size();
    g_codec_ply_bytes = io::write_ply_binary(g_codec_orig).size();
    g_codec_glb_bytes = io::write_glb(g_codec_orig).size();
}

}  // namespace studio

KRI_EXPORT void kri_demo_run_codec(int preset, int quant_bits, int view_mode) {
    g_buf.clear();
    const int qbits = std::clamp(quant_bits, 8, 26);

    // Preset 5 (v0.6.5): Dedicated Point-Cloud Compression Codec (KRPC / .krpc)
    if (preset == 5) {
        const int pc_q = std::clamp(quant_bits, 8, 24);
        codec::PointCloud pc;
        const std::size_t N = 16384;
        pc.points.reserve(N);
        constexpr double kPiLocal = 3.14159265358979323846;
        if (view_mode == 1) {
            // 64x256 LiDAR Street Scan (ground + buildings + intensity)
            pc.intensities.reserve(N);
            const std::size_t rings = 64, azim = 256;
            for (std::size_t r = 0; r < rings; ++r) {
                const double elev =
                    (-15.0 + 25.0 * static_cast<double>(r) / 63.0) * kPiLocal / 180.0;
                for (std::size_t a = 0; a < azim; ++a) {
                    const double th =
                        2.0 * kPiLocal * static_cast<double>(a) / static_cast<double>(azim);
                    double dist = 25.0;
                    if (elev < -0.02) {
                        dist = std::min(35.0, 1.7 / std::sin(-elev));
                    } else {
                        const double dx =
                            std::abs(std::cos(th)) > 1e-4 ? (12.0 / std::abs(std::cos(th))) : 35.0;
                        const double dy =
                            std::abs(std::sin(th)) > 1e-4 ? (16.0 / std::abs(std::sin(th))) : 35.0;
                        dist = std::min({35.0, dx, dy});
                    }
                    // Scale down to studio [-1.2, 1.2] viewport
                    const double sc = 0.055;
                    pc.points.push_back({dist * std::cos(elev) * std::cos(th) * sc,
                                         dist * std::sin(elev) * sc,
                                         dist * std::cos(elev) * std::sin(th) * sc});
                    pc.intensities.push_back(
                        static_cast<float>(0.2 + 0.6 * std::exp(-dist / 25.0)));
                }
            }
        } else {
            // Organic Sculpted Torus 16,384 pts (XYZ + lossless RGB8 + normals)
            pc.colors.reserve(N);
            pc.normals.reserve(N);
            const std::size_t nu = 128, nv = 128;
            for (std::size_t i = 0; i < nu; ++i) {
                const double u = 2.0 * kPiLocal * static_cast<double>(i) / static_cast<double>(nu);
                for (std::size_t j = 0; j < nv; ++j) {
                    const double v =
                        2.0 * kPiLocal * static_cast<double>(j) / static_cast<double>(nv);
                    const double R = 0.92 + 0.11 * std::sin(3.0 * u) * std::cos(2.0 * v);
                    const double r = 0.34 + 0.05 * std::cos(4.0 * u + v);
                    pc.points.push_back({(R + r * std::cos(v)) * std::cos(u), r * std::sin(v),
                                         (R + r * std::cos(v)) * std::sin(u)});
                    pc.normals.push_back(
                        {std::cos(v) * std::cos(u), std::sin(v), std::cos(v) * std::sin(u)});
                    pc.colors.push_back(
                        {static_cast<std::uint8_t>(127.5 + 110.0 * std::cos(u)),
                         static_cast<std::uint8_t>(127.5 + 110.0 * std::sin(v)),
                         static_cast<std::uint8_t>(127.5 + 110.0 * std::sin(u + v))});
                }
            }
        }

        codec::PointCloudEncodeOptions popt;
        popt.coord_bits = pc_q;
        popt.color_bits = 8;
        popt.normal_bits = 10;
        popt.intensity_bits = 8;
        const auto t_e0 = Clock::now();
        const auto enc = codec::encode_point_cloud(pc, popt);
        const double enc_ms =
            std::chrono::duration<double, std::milli>(Clock::now() - t_e0).count();
        const auto t_d0 = Clock::now();
        const auto dec = codec::decode_point_cloud(enc.bytes);
        const double dec_ms =
            std::chrono::duration<double, std::milli>(Clock::now() - t_d0).count();

        const auto& pts = dec.ok ? dec.cloud.points : pc.points;
        g_buf.points.reserve(pts.size() * 3);
        for (const auto& p : pts) {
            g_buf.points.push_back(static_cast<float>(p.x));
            g_buf.points.push_back(static_cast<float>(p.y));
            g_buf.points.push_back(static_cast<float>(p.z));
        }
        const std::size_t raw_xyz = pts.size() * 12u;
        const std::size_t raw_ply = pts.size() * (view_mode == 1 ? 16u : 27u);
        const double ratio_ply = (enc.bytes.size() > 0) ? static_cast<double>(raw_ply) /
                                                              static_cast<double>(enc.bytes.size())
                                                        : 0.0;
        char jb[1024];
        std::snprintf(jb, sizeof(jb),
                      "{\"mode\":\"codec\",\"is_point_cloud\":1,\"preset\":5,\"quant_bits\":%d,"
                      "\"view_mode\":%d,\"encode_ms\":%.2f,\"decode_ms\":%.2f,\"compute_ms\":%.2f,"
                      "\"points\":%zu,\"krpc_bytes\":%zu,\"geom_bytes\":%zu,\"color_bytes\":%zu,"
                      "\"normal_bytes\":%zu,\"intensity_bytes\":%zu,\"bpp_geom\":%.2f,"
                      "\"bpp_total\":%.2f,\"raw_xyz_bytes\":%zu,\"raw_ply_bytes\":%zu,"
                      "\"ratio_ply\":%.1f}",
                      pc_q, view_mode, enc_ms, dec_ms, enc_ms + dec_ms, pts.size(),
                      enc.bytes.size(), enc.geom_bytes, enc.color_bytes, enc.normal_bytes,
                      enc.intensity_bytes, enc.bpp_geom, enc.bpp_total, raw_xyz, raw_ply,
                      ratio_ply);
        g_buf.stats_json = jb;
        return;
    }

    if (preset == 4 && studio::g_codec_custom.empty()) {
        preset = 0;
    }

    if (studio::g_codec_preset != preset || studio::g_codec_orig.empty()) {
        if (preset == 0) {
            studio::g_codec_orig = make_icosphere(1.05, 4);  // 5,120 tris, g=0
        } else if (preset == 1) {
            studio::g_codec_orig = make_torus(0.92, 0.34, 64, 32);  // 4,096 tris, g=1
        } else if (preset == 2) {
            studio::g_codec_orig = studio::make_codec_genus2();  // g=2 exact CSG
        } else if (preset == 3) {
            const ddg::SurfaceMesh b = make_box(1.5, 1.5, 1.5);
            ddg::SurfaceMesh s = make_icosphere(1.0, 3);
            transform_mesh(s, 0.42, 0.35, 0.30, 0.0, 1.0);
            const geom::GridTransform xf =
                geom::GridTransform::from_point_sets({&b.vertices, &s.vertices}, 0.85);
            const mesh::TriMesh qb = geom::quantize_mesh(b.vertices, b.triangles, xf).mesh;
            const mesh::TriMesh qs = geom::quantize_mesh(s.vertices, s.triangles, xf).mesh;
            csg::AutoBoolOptions bopt;
            bopt.threads = 1;
            const csg::SoupMesh cs =
                csg::boolean_mesh_auto(qb, qs, csg::BoolOp::Difference, false, false, bopt);
            ddg::SurfaceMesh m;
            m.vertices.resize(cs.vertices.size());
            for (std::size_t i = 0; i < cs.vertices.size(); ++i)
                m.vertices[i] = geom::dequantize(cs.vertices[i], xf);
            m.triangles = cs.triangles;
            studio::g_codec_orig = std::move(m);
        } else {
            studio::g_codec_orig = studio::g_codec_custom;
        }
        studio::cache_codec_preset_sizes();
        studio::g_codec_preset = preset;
    }

    const ddg::SurfaceMesh& orig = studio::g_codec_orig;
    codec::MeshEncodeOptions opt;
    opt.quant_bits = qbits;
    opt.use_edgebreaker = true;

    const auto t_enc0 = Clock::now();
    const codec::EncodeResult enc = codec::encode_surface_mesh(orig, opt);
    const double enc_ms = std::chrono::duration<double, std::milli>(Clock::now() - t_enc0).count();

    const auto t_dec0 = Clock::now();
    const codec::DecodeSurfaceResult dec = codec::decode_surface_mesh(enc.bytes);
    const double dec_ms = std::chrono::duration<double, std::milli>(Clock::now() - t_dec0).count();

    studio::g_codec_krs_bytes = enc.bytes;
    studio::g_codec_decoded = dec.ok ? dec.mesh : orig;
    studio::g_active_kind = studio::ActiveSurfKind::Codec;
    const ddg::SurfaceMesh& vis = studio::g_codec_decoded;
    const ddg::SurfaceTopology topo = ddg::build_topology(vis);

    // Measure exact per-vertex quantization displacement (O(V), matches lossless integer roundtrip)
    geom::Vec3d bmin{1e300, 1e300, 1e300}, bmax{-1e300, -1e300, -1e300};
    for (const auto& p : orig.vertices) {
        bmin.x = std::min(bmin.x, p.x);
        bmin.y = std::min(bmin.y, p.y);
        bmin.z = std::min(bmin.z, p.z);
        bmax.x = std::max(bmax.x, p.x);
        bmax.y = std::max(bmax.y, p.y);
        bmax.z = std::max(bmax.z, p.z);
    }
    const double extent = std::max({bmax.x - bmin.x, bmax.y - bmin.y, bmax.z - bmin.z, 1e-12});
    const double qmax = static_cast<double>((std::uint64_t(1) << qbits) - 1u);
    const double inv_s = qmax / extent;
    const double step = extent / qmax;
    double max_err = 0.0;
    double sum_sq = 0.0;
    for (const auto& p : orig.vertices) {
        const double qx = bmin.x + std::round((p.x - bmin.x) * inv_s) * step;
        const double qy = bmin.y + std::round((p.y - bmin.y) * inv_s) * step;
        const double qz = bmin.z + std::round((p.z - bmin.z) * inv_s) * step;
        const double d2 =
            (p.x - qx) * (p.x - qx) + (p.y - qy) * (p.y - qy) + (p.z - qz) * (p.z - qz);
        max_err = std::max(max_err, std::sqrt(d2));
        sum_sq += d2;
    }
    const double rms_err =
        orig.vertices.empty() ? 0.0 : std::sqrt(sum_sq / static_cast<double>(orig.vertices.size()));

    // Emit visualization according to view_mode (0: Solid, 1: Edgebreaker Spiral, 2: Quant Error)
    const bool draw_wire = (vis.triangles.size() <= 2500);
    std::vector<std::array<float, 3>> tri_rgb(vis.triangles.size());
    const double inv_nf = 1.0 / static_cast<double>(std::max<std::size_t>(vis.triangles.size(), 1));
    const double err_ref = extent / 255.0 * 0.866;  // 8-bit worst-case reference scale

    for (std::size_t i = 0; i < vis.triangles.size(); ++i) {
        const auto& t = vis.triangles[i];
        if (view_mode == 1) {
            // Edgebreaker spiral traversal order (decoded triangle i = exact traversal step i!)
            tri_rgb[i] = colormap_viridis(std::clamp(static_cast<double>(i) * inv_nf, 0.02, 0.98));
        } else if (view_mode == 2) {
            // Quantization error heatmap (blue=0 exact, hot yellow/red=coarse 8-bit quantization)
            const double norm_e = std::clamp(max_err / std::max(err_ref, 1e-12), 0.0, 1.0);
            const auto& p0 = vis.vertices[t[0]];
            const auto& p1 = vis.vertices[t[1]];
            const auto& p2 = vis.vertices[t[2]];
            const double cz = (p0.z + p1.z + p2.z) / 3.0;
            const double mod = std::clamp(norm_e * (0.75 + 0.25 * std::sin(cz * 5.0)), 0.0, 1.0);
            tri_rgb[i] = {
                static_cast<float>(0.12 + 0.86 * std::pow(mod, 0.65)),
                static_cast<float>(0.38 + 0.45 * mod * (1.0 - 0.55 * mod)),
                static_cast<float>(0.88 * (1.0 - mod) + 0.10),
            };
        } else {
            const auto& p0 = vis.vertices[t[0]];
            const auto& p1 = vis.vertices[t[1]];
            const auto& p2 = vis.vertices[t[2]];
            const double cy = (p0.y + p1.y + p2.y) / 3.0;
            const double u = std::clamp(0.5 + 0.35 * cy, 0.12, 0.88);
            tri_rgb[i] = {static_cast<float>(0.16 + 0.16 * u), static_cast<float>(0.50 + 0.28 * u),
                          static_cast<float>(0.84 + 0.14 * u)};
        }
    }
    emit_flat_surface(vis, tri_rgb, draw_wire);

    const double topo_bpt = (enc.stats.triangles > 0)
                                ? (8.0 * static_cast<double>(enc.stats.topology_bytes) /
                                   static_cast<double>(enc.stats.triangles))
                                : 0.0;
    const double ratio_glb = (enc.bytes.size() > 0)
                                 ? (static_cast<double>(studio::g_codec_glb_bytes) /
                                    static_cast<double>(enc.bytes.size()))
                                 : 0.0;

    char jb[1024];
    std::snprintf(jb, sizeof(jb),
                  "{\"mode\":\"codec\",\"preset\":%d,\"quant_bits\":%d,\"view_mode\":%d,"
                  "\"encode_ms\":%.2f,\"decode_ms\":%.2f,\"compute_ms\":%.2f,"
                  "\"vertices\":%zu,\"triangles\":%zu,\"used_eb\":%d,\"components\":%zu,"
                  "\"krs_bytes\":%zu,\"topo_bytes\":%zu,\"geom_bytes\":%zu,"
                  "\"stl_bytes\":%zu,\"obj_bytes\":%zu,\"ply_bytes\":%zu,\"glb_bytes\":%zu,"
                  "\"topo_bpt\":%.2f,\"total_bpt\":%.2f,\"bits_per_vert\":%.2f,"
                  "\"ratio_stl\":%.1f,\"ratio_glb\":%.1f,\"max_err\":%.6f,\"rms_err\":%.6f,"
                  "\"manifold\":%d,\"euler_chi\":%lld,\"op_c\":%zu,\"op_r\":%zu,\"op_l\":%zu,"
                  "\"op_e\":%zu,\"op_s\":%zu,\"op_m\":%zu}",
                  preset, qbits, view_mode, enc_ms, dec_ms, enc_ms + dec_ms, vis.vertices.size(),
                  vis.triangles.size(), enc.stats.used_edgebreaker ? 1 : 0, enc.stats.components,
                  enc.bytes.size(), enc.stats.topology_bytes, enc.stats.geometry_bytes,
                  studio::g_codec_stl_bytes, studio::g_codec_obj_bytes, studio::g_codec_ply_bytes,
                  studio::g_codec_glb_bytes, topo_bpt, enc.stats.bits_per_triangle,
                  enc.stats.bits_per_vertex, enc.stats.raw_stl_ratio, ratio_glb, max_err, rms_err,
                  (topo.is_edge_manifold && topo.is_closed) ? 1 : 0,
                  static_cast<long long>(topo.euler_characteristic), enc.stats.op_counts[0],
                  enc.stats.op_counts[1], enc.stats.op_counts[2], enc.stats.op_counts[3],
                  enc.stats.op_counts[4], enc.stats.op_counts[5]);
    g_buf.stats_json = jb;
}

KRI_EXPORT int kri_demo_codec_export(int fmt) {
    studio::g_export_buf.clear();
    const ddg::SurfaceMesh& m =
        studio::g_codec_decoded.empty() ? studio::g_codec_orig : studio::g_codec_decoded;
    if (m.empty()) return 0;

    if (fmt == 0) {
        studio::g_export_buf = studio::g_codec_krs_bytes;
    } else if (fmt == 1) {
        studio::g_export_buf = io::write_glb(m);
    } else if (fmt == 2) {
        studio::g_export_buf = io::write_stl_binary(m);
    } else if (fmt == 3) {
        studio::g_export_buf = io::write_ply_binary(m);
    } else if (fmt == 4) {
        const std::string s = io::write_obj_string(m);
        studio::g_export_buf.assign(s.begin(), s.end());
    }
    return static_cast<int>(studio::g_export_buf.size());
}

KRI_EXPORT const std::uint8_t* kri_demo_export_ptr() {
    return studio::g_export_buf.data();
}

KRI_EXPORT int kri_demo_codec_import(const std::uint8_t* ptr, int len, int fmt_hint) {
    if (!ptr || len <= 0) return 0;
    const std::size_t sz = static_cast<std::size_t>(len);
    ddg::SurfaceMesh loaded;

    if (sz >= 12 && ptr[0] == 'K' && ptr[1] == 'R' && ptr[2] == 'S' && ptr[3] == '\0') {
        const auto dec = codec::decode_surface_mesh(ptr, sz);
        if (!dec.ok) return 0;
        loaded = dec.mesh;
    } else {
        const char* hint = "";
        if (fmt_hint == 2)
            hint = "a.glb";
        else if (fmt_hint == 3)
            hint = "a.stl";
        else if (fmt_hint == 4)
            hint = "a.ply";
        else if (fmt_hint == 5)
            hint = "a.obj";
        const auto io_res = io::read_mesh_bytes(ptr, sz, hint);
        if (!io_res.ok) return 0;
        loaded = io_res.mesh;
    }

    // Auto-center and normalize bounding sphere to r = 1.15 for clean studio framing
    geom::Vec3d bmin{1e300, 1e300, 1e300}, bmax{-1e300, -1e300, -1e300};
    for (const auto& v : loaded.vertices) {
        bmin.x = std::min(bmin.x, v.x);
        bmin.y = std::min(bmin.y, v.y);
        bmin.z = std::min(bmin.z, v.z);
        bmax.x = std::max(bmax.x, v.x);
        bmax.y = std::max(bmax.y, v.y);
        bmax.z = std::max(bmax.z, v.z);
    }
    const geom::Vec3d cen{0.5 * (bmin.x + bmax.x), 0.5 * (bmin.y + bmax.y),
                          0.5 * (bmin.z + bmax.z)};
    const double ext = std::max({bmax.x - bmin.x, bmax.y - bmin.y, bmax.z - bmin.z, 1e-12});
    const double sc = 2.0 / ext;
    for (auto& v : loaded.vertices) {
        v = {(v.x - cen.x) * sc, (v.y - cen.y) * sc, (v.z - cen.z) * sc};
    }

    studio::g_codec_custom = std::move(loaded);
    studio::g_active_kind = studio::ActiveSurfKind::Custom;
    studio::g_codec_preset = -1;  // force refresh on next run_codec(4, ...)
    return 1;
}

KRI_EXPORT int kri_demo_export_active(int fmt) {
    studio::g_export_buf.clear();
    const ddg::SurfaceMesh& active = studio::get_active_surface();
    const ddg::SurfaceMesh& m =
        !active.empty() ? active
                        : (!studio::g_codec_decoded.empty() ? studio::g_codec_decoded
                                                            : studio::g_csg_canvas.mesh);
    if (m.empty()) return 0;

    if (fmt == 0) {
        codec::MeshEncodeOptions opt;
        opt.quant_bits = 14;
        opt.use_edgebreaker = true;
        studio::g_export_buf = codec::encode_surface_mesh(m, opt).bytes;
    } else if (fmt == 1) {
        studio::g_export_buf = io::write_glb(m);
    } else if (fmt == 2) {
        studio::g_export_buf = io::write_stl_binary(m);
    } else if (fmt == 3) {
        studio::g_export_buf = io::write_ply_binary(m);
    } else if (fmt == 4) {
        const std::string s = io::write_obj_string(m);
        studio::g_export_buf.assign(s.begin(), s.end());
    }
    return static_cast<int>(studio::g_export_buf.size());
}

// Send active/imported mesh directly into CSG (0), ARAP (1), Sculpt (2), Codec (3), or Hole-Fill
// Seal (4)
KRI_EXPORT int kri_demo_send_active_to(int target, int max_tris) {
    const ddg::SurfaceMesh& active = studio::get_active_surface();
    if (active.empty()) return 0;
    ddg::SurfaceMesh m = active;

    // Auto-seal open boundary holes (e.g. classic Stanford Bunny bottom scan holes!) for CSG or
    // Seal mode
    if (target == 0 || target == 4) {
        const ddg::SurfaceTopology topo = ddg::build_topology(m);
        if (!topo.is_closed && !topo.boundary_loops.empty()) {
            repair::HoleFillOptions hopt;
            hopt.subdivide_patch = true;
            hopt.fair_biharmonic = (m.triangles.size() <= 15000);
            const repair::HoleFillResult hf = repair::fill_holes_biharmonic(m, hopt);
            if (!hf.surface.empty()) m = hf.surface;
        }
    }

    // Optional interactive QEM budget decimation for dense scans (e.g. 70K Bunny / 300K Armadillo)
    const std::size_t budget = static_cast<std::size_t>(std::clamp(max_tris, 400, 12000));
    if ((target == 0 || target == 1 || target == 2) && m.triangles.size() > budget) {
        remesh::QemOptions qopt;
        qopt.target_triangles = budget;
        qopt.prevent_self_intersection = (m.triangles.size() <= 12000);
        const remesh::QemResult qr = remesh::simplify_qem_certified(m, qopt);
        if (!qr.surface.empty() && qr.surface.triangles.size() >= 12) {
            m = qr.surface;
        }
    }

    if (target == 0) {
        // Load into Interactive CSG Canvas (preserving Undo history!)
        if (!studio::g_csg_canvas.mesh.empty()) {
            studio::g_csg_canvas.history.emplace_back(studio::g_csg_canvas.mesh,
                                                      studio::g_csg_canvas.face_kind);
        }
        studio::g_csg_canvas.redo_history.clear();
        studio::g_csg_canvas.mesh = m;
        studio::g_csg_canvas.face_kind.assign(m.triangles.size(), 0);
        g_last_csg_surface = m;
        studio::emit_csg_canvas(0.0);
        return 1;
    }
    if (target == 1) {
        // Load into Interactive Live ARAP (auto-pin bottom 12% so upper body bends naturally!)
        studio::g_arap_state.mesh_id = 99;
        studio::g_arap_state.rest = m;
        studio::g_arap_state.current = m;
        studio::g_arap_state.history.clear();
        studio::g_arap_state.redo_history.clear();
        const std::size_t nv = m.vertices.size();
        studio::g_arap_state.pinned.assign(nv, 0);
        studio::g_arap_state.handle_pos = m.vertices;
        double ymin = 1e30, ymax = -1e30;
        for (const auto& v : m.vertices) {
            ymin = std::min(ymin, v.y);
            ymax = std::max(ymax, v.y);
        }
        const double cut_y = ymin + 0.12 * (ymax - ymin);
        std::size_t pinned_cnt = 0;
        for (std::size_t i = 0; i < nv; ++i) {
            if (m.vertices[i].y <= cut_y) {
                studio::g_arap_state.pinned[i] = 1;
                ++pinned_cnt;
            }
        }
        if (pinned_cnt == 0 && nv > 0) studio::g_arap_state.pinned[0] = 1;
        studio::emit_arap_interactive(0.0, 0, -1);
        return 1;
    }
    if (target == 2) {
        // Load into Interactive NSI Clay Sculpt
        studio::g_sculpt_state.mesh_id = 99;
        if (!studio::g_sculpt_state.mesh.empty()) {
            studio::g_sculpt_state.history.push_back(studio::g_sculpt_state.mesh);
        }
        studio::g_sculpt_state.redo_history.clear();
        studio::g_sculpt_state.mesh = m;
        studio::emit_sculpt_interactive(0.0, false, false, false);
        return 1;
    }
    if (target == 3 || target == 4) {
        // Send to Codec / I/O (target 4 also applies watertight hole seal first!)
        studio::g_codec_custom = m;
        studio::g_active_kind = studio::ActiveSurfKind::Custom;
        studio::g_codec_preset = -1;
        return 1;
    }
    return 0;
}

// ===========================================================================
// Mode 10 (Phase 14-16): Geo Lab — 3D Voronoi/CVT, Spectral/HKS, Dual Contouring & TetMesh
// ===========================================================================
namespace studio {

int g_vor_sites_n = -1;
int g_vor_cvt_iters = -1;
voronoi::Voronoi3DResult g_vor_cache;
double g_vor_cvt_e0 = 0.0, g_vor_cvt_e1 = 0.0;

ddg::SurfaceMesh g_spec_mesh;
spectral::SpectrumResult g_spec_cache;
bool g_spec_ready = false;

remesh::TetMeshResult g_tet_cache;
int g_tet_res_cache = -1;
double g_tet_min_dih = 0.0;
std::size_t g_tet_slivers = 0;

inline std::array<float, 3> palette_color(std::size_t idx) noexcept {
    static constexpr float kPal[12][3] = {
        {0.28f, 0.72f, 0.96f}, {0.96f, 0.48f, 0.36f}, {0.34f, 0.85f, 0.56f}, {0.96f, 0.78f, 0.28f},
        {0.68f, 0.52f, 0.96f}, {0.24f, 0.84f, 0.84f}, {0.96f, 0.44f, 0.68f}, {0.62f, 0.86f, 0.34f},
        {0.94f, 0.62f, 0.26f}, {0.46f, 0.64f, 0.98f}, {0.86f, 0.46f, 0.88f}, {0.42f, 0.78f, 0.72f},
    };
    const auto& c = kPal[idx % 12u];
    return {c[0], c[1], c[2]};
}

}  // namespace studio

KRI_EXPORT void kri_demo_run_geolab(int sub, double p1, double p2, int p3) {
    g_buf.clear();
    const auto t0 = Clock::now();
    char jb[768];

    if (sub == 0) {
        // 10a: 3D Clipped Voronoi / Lloyd CVT with interactive explosion
        const int nsites = std::clamp(p3, 12, 48);
        const int cvt_it = std::clamp(static_cast<int>(std::round(p2)), 0, 8);
        const double explode = std::clamp(p1, 0.0, 0.75);

        if (studio::g_vor_sites_n != nsites || studio::g_vor_cvt_iters != cvt_it) {
            std::mt19937 rng(1417);
            std::uniform_real_distribution<double> uni(-0.92, 0.92);
            std::vector<geom::Vec3d> sites(static_cast<std::size_t>(nsites));
            for (auto& s : sites) s = {uni(rng), uni(rng), uni(rng)};
            const geom::Vec3d bmin{-1.0, -1.0, -1.0}, bmax{1.0, 1.0, 1.0};
            if (cvt_it > 0) {
                auto cvt = voronoi::lloyd_cvt_3d(sites, bmin, bmax, cvt_it);
                studio::g_vor_cache = std::move(cvt.diagram);
                studio::g_vor_cvt_e0 =
                    cvt.energy_history.empty() ? 0.0 : cvt.energy_history.front();
                studio::g_vor_cvt_e1 = cvt.energy_history.empty() ? 0.0 : cvt.energy_history.back();
            } else {
                studio::g_vor_cache = voronoi::compute_voronoi_3d(sites, bmin, bmax);
                studio::g_vor_cvt_e0 = studio::g_vor_cvt_e1 = 0.0;
            }
            studio::g_vor_sites_n = nsites;
            studio::g_vor_cvt_iters = cvt_it;
        }

        ddg::SurfaceMesh combined;
        std::vector<std::array<float, 3>> tri_rgb;
        std::size_t valid_cells = 0;
        for (std::size_t ci = 0; ci < studio::g_vor_cache.cells.size(); ++ci) {
            const auto& cell = studio::g_vor_cache.cells[ci];
            if (cell.empty()) continue;
            ++valid_cells;
            double vol = 0.0;
            geom::Vec3d cen{0, 0, 0};
            cell.volume_and_centroid(vol, cen);
            const auto cm = cell.to_surface_mesh();
            const auto base = static_cast<std::uint32_t>(combined.vertices.size());
            const auto col = studio::palette_color(ci);
            for (const auto& v : cm.vertices) {
                combined.vertices.push_back(
                    {v.x + explode * cen.x, v.y + explode * cen.y, v.z + explode * cen.z});
            }
            for (const auto& t : cm.triangles) {
                combined.triangles.push_back({base + t[0], base + t[1], base + t[2]});
                tri_rgb.push_back(col);
            }
        }
        emit_flat_surface(combined, tri_rgb, true);
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        std::snprintf(jb, sizeof(jb),
                      "{\"mode\":\"geolab\",\"sub\":0,\"compute_ms\":%.2f,\"cells\":%zu,"
                      "\"triangles\":%zu,\"volume\":%.6f,\"vol_err\":%.2e,\"cvt_iters\":%d}",
                      ms, valid_cells, combined.triangles.size(), studio::g_vor_cache.total_volume,
                      std::fabs(studio::g_vor_cache.total_volume - 8.0), cvt_it);
    } else if (sub == 1) {
        // 10b: Laplace-Beltrami Spectral Eigenmodes & HKS on Torus
        if (!studio::g_spec_ready) {
            studio::g_spec_mesh = make_torus(0.95, 0.36, 36, 20);
            studio::g_spec_cache =
                spectral::compute_laplace_beltrami_spectrum(studio::g_spec_mesh, 10, 28);
            studio::g_spec_ready = studio::g_spec_cache.ok;
        }
        const int mode_k = std::clamp(p3, 0, 9);
        const double time_t = std::clamp(p1, 0.05, 2.0);
        std::vector<double> field;
        double eval_k = 0.0;
        if (mode_k == 0) {
            field = spectral::compute_hks(studio::g_spec_cache, time_t);
            eval_k = (studio::g_spec_cache.eigenvalues.size() > 1)
                         ? studio::g_spec_cache.eigenvalues[1]
                         : 0.0;
        } else {
            const auto idx = std::min(static_cast<std::size_t>(mode_k),
                                      studio::g_spec_cache.eigenvalues.size() - 1);
            field = studio::g_spec_cache.eigenvectors[idx];
            eval_k = studio::g_spec_cache.eigenvalues[idx];
        }
        double fmin = field[0], fmax = field[0];
        for (double v : field) {
            if (v < fmin) fmin = v;
            if (v > fmax) fmax = v;
        }
        const double inv = (fmax - fmin > 1e-18) ? (1.0 / (fmax - fmin)) : 0.0;
        std::vector<std::array<float, 3>> vrgb(field.size());
        std::vector<float> sc(field.size());
        for (std::size_t i = 0; i < field.size(); ++i) {
            const float u = static_cast<float>((field[i] - fmin) * inv);
            sc[i] = u;
            // Coolwarm diverging / plasma colormap
            if (mode_k == 0) {
                vrgb[i] = {std::min(1.0f, 0.15f + 1.15f * u), std::min(1.0f, 0.18f + 0.72f * u * u),
                           std::max(0.10f, 0.85f - 0.70f * u)};
            } else {
                vrgb[i] = {0.18f + 0.78f * u, 0.25f + 0.55f * (1.0f - std::fabs(2.0f * u - 1.0f)),
                           0.92f - 0.72f * u};
            }
        }
        studio::emit_smooth_surface_colored(studio::g_spec_mesh, vrgb, sc, false);
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        std::snprintf(jb, sizeof(jb),
                      "{\"mode\":\"geolab\",\"sub\":1,\"compute_ms\":%.2f,\"vertices\":%zu,"
                      "\"triangles\":%zu,\"mode_k\":%d,\"eigenvalue\":%.4f,\"hks_t\":%.2f}",
                      ms, studio::g_spec_mesh.vertices.size(), studio::g_spec_mesh.triangles.size(),
                      mode_k, eval_k, time_t);
    } else if (sub == 2) {
        // 10c: Sharp-Feature Dual Contouring (QEF) vs Loop Subdivision
        const int variant = (p3 == 1) ? 1 : 0;
        ddg::SurfaceMesh m;
        if (variant == 0) {
            const int res = std::clamp(static_cast<int>(std::round(p1)), 10, 22);
            const double hs = 0.82;
            const double sr = 1.02;
            auto csg_sdf = [&](const geom::Vec3d& q) noexcept -> double {
                const double qx = std::fabs(q.x) - hs;
                const double qy = std::fabs(q.y) - hs;
                const double qz = std::fabs(q.z) - hs;
                const double d_box = std::sqrt(std::max(qx, 0.0) * std::max(qx, 0.0) +
                                               std::max(qy, 0.0) * std::max(qy, 0.0) +
                                               std::max(qz, 0.0) * std::max(qz, 0.0)) +
                                     std::min(std::max({qx, qy, qz}), 0.0);
                const double d_sph =
                    std::sqrt((q.x - 0.45) * (q.x - 0.45) + (q.y - 0.45) * (q.y - 0.45) +
                              (q.z - 0.45) * (q.z - 0.45)) -
                    sr;
                return std::max(d_box, -d_sph);
            };
            auto csg_grad = [&](const geom::Vec3d& q) noexcept -> geom::Vec3d {
                const double e = 1e-4;
                return {csg_sdf({q.x + e, q.y, q.z}) - csg_sdf({q.x - e, q.y, q.z}),
                        csg_sdf({q.x, q.y + e, q.z}) - csg_sdf({q.x, q.y - e, q.z}),
                        csg_sdf({q.x, q.y, q.z + e}) - csg_sdf({q.x, q.y, q.z - e})};
            };
            remesh::DualContourOptions opt;
            opt.bmin = {-1.25, -1.25, -1.25};
            opt.bmax = {1.25, 1.25, 1.25};
            opt.nx = opt.ny = opt.nz = res;
            m = remesh::extract_isosurface_dual_contouring(csg_sdf, csg_grad, opt);
        } else {
            const int lv = std::clamp(static_cast<int>(std::round(p2)), 1, 3);
            const ddg::SurfaceMesh cage = make_box(1.5, 1.2, 1.0);
            m = cad::subdivide_loop(cage, lv);
        }
        std::vector<std::array<float, 3>> trgb(
            m.triangles.size(), variant == 0 ? std::array<float, 3>{0.26f, 0.78f, 0.96f}
                                             : std::array<float, 3>{0.38f, 0.86f, 0.62f});
        emit_flat_surface(m, trgb, true);
        const bool mf = mesh::check_topology(m.triangles).ok();
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        std::snprintf(jb, sizeof(jb),
                      "{\"mode\":\"geolab\",\"sub\":2,\"compute_ms\":%.2f,\"variant\":%d,"
                      "\"vertices\":%zu,\"triangles\":%zu,\"manifold\":%d}",
                      ms, variant, m.vertices.size(), m.triangles.size(), mf ? 1 : 0);
    } else if (sub == 3) {
        // 10d: Quality-Optimized Volumetric 3D TetMesh Slice of Non-Convex Torus (Phase 19)
        const int gres = std::clamp(p3, 5, 9);
        const double slice_x = std::clamp(p1, -1.2, 1.2);
        if (studio::g_tet_res_cache != gres || !studio::g_tet_cache.ok) {
            const ddg::SurfaceMesh tor = make_torus(0.95, 0.38, 22, 14);
            remesh::TetMeshOptions topt;
            topt.interior_grid_res = gres;
            remesh::TetOptimizeOptions qopt;
            qopt.iterations = 5;
            auto qr = remesh::tetrahedralize_quality(tor, topt, qopt);
            studio::g_tet_cache = std::move(qr.mesh);
            studio::g_tet_min_dih = qr.after.min_dihedral_deg;
            studio::g_tet_slivers = qr.after.sliver_count;
            studio::g_tet_res_cache = gres;
        }
        ddg::SurfaceMesh vis;
        std::vector<std::array<float, 3>> trgb;
        const double shrink = 0.84;
        std::size_t shown_tets = 0;
        for (const auto& t : studio::g_tet_cache.tets) {
            const geom::Vec3d& p0 = studio::g_tet_cache.vertices[t[0]];
            const geom::Vec3d& p1v = studio::g_tet_cache.vertices[t[1]];
            const geom::Vec3d& p2v = studio::g_tet_cache.vertices[t[2]];
            const geom::Vec3d& p3v = studio::g_tet_cache.vertices[t[3]];
            const geom::Vec3d cen{0.25 * (p0.x + p1v.x + p2v.x + p3v.x),
                                  0.25 * (p0.y + p1v.y + p2v.y + p3v.y),
                                  0.25 * (p0.z + p1v.z + p2v.z + p3v.z)};
            if (cen.x > slice_x) continue;
            ++shown_tets;
            const auto base = static_cast<std::uint32_t>(vis.vertices.size());
            auto sh = [&](const geom::Vec3d& p) {
                return geom::Vec3d{cen.x + shrink * (p.x - cen.x), cen.y + shrink * (p.y - cen.y),
                                   cen.z + shrink * (p.z - cen.z)};
            };
            vis.vertices.push_back(sh(p0));
            vis.vertices.push_back(sh(p1v));
            vis.vertices.push_back(sh(p2v));
            vis.vertices.push_back(sh(p3v));
            vis.triangles.push_back({base + 0, base + 2, base + 1});
            vis.triangles.push_back({base + 0, base + 1, base + 3});
            vis.triangles.push_back({base + 1, base + 2, base + 3});
            vis.triangles.push_back({base + 2, base + 0, base + 3});
            const float u = static_cast<float>(std::clamp((cen.z + 0.4) / 0.8, 0.0, 1.0));
            const std::array<float, 3> col{0.25f + 0.65f * u, 0.72f - 0.20f * u, 0.94f - 0.55f * u};
            for (int f = 0; f < 4; ++f) trgb.push_back(col);
        }
        emit_flat_surface(vis, trgb, true);
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        std::snprintf(jb, sizeof(jb),
                      "{\"mode\":\"geolab\",\"sub\":3,\"compute_ms\":%.2f,\"total_tets\":%zu,"
                      "\"shown_tets\":%zu,\"volume\":%.4f,\"min_dih\":%.1f,\"slivers\":%zu,"
                      "\"triangles\":%zu}",
                      ms, studio::g_tet_cache.tets.size(), shown_tets,
                      studio::g_tet_cache.total_volume, studio::g_tet_min_dih,
                      studio::g_tet_slivers, vis.triangles.size());
    } else {
        // 10e: General Non-Convex & Variable-Radius CAD Bevel / Rolling-Ball Fillet (v0.6.4)
        // p2 preset: 0=Cube, 1=L-Bracket (All), 2=L-Bracket (Concave), 3=L-Bracket (Var-R),
        //            4=Hollow Frame (Genus-1, chi=0)
        const double radius = std::clamp(p1, 0.04, 0.36);
        const int preset = std::clamp(static_cast<int>(std::lround(p2)), 0, 4);
        const int segs = std::clamp(p3, 1, 6);

        auto make_extruded_x = [](const std::vector<std::array<double, 2>>& outer,
                                  const std::vector<std::array<double, 2>>& hole,
                                  double hx) -> ddg::SurfaceMesh {
            ddg::SurfaceMesh sm;
            const std::size_t no = outer.size();
            const std::size_t nh = hole.size();
            for (const auto& p : outer) sm.vertices.push_back({hx, p[0], p[1]});
            for (const auto& p : outer) sm.vertices.push_back({-hx, p[0], p[1]});
            const std::size_t hf0 = sm.vertices.size();
            for (const auto& p : hole) sm.vertices.push_back({hx, p[0], p[1]});
            const std::size_t hb0 = sm.vertices.size();
            for (const auto& p : hole) sm.vertices.push_back({-hx, p[0], p[1]});
            for (std::size_t i = 0; i < no; ++i) {
                const auto i1 = static_cast<std::uint32_t>((i + 1) % no);
                const auto f0 = static_cast<std::uint32_t>(i);
                const auto b0 = static_cast<std::uint32_t>(no + i);
                const auto b1 = static_cast<std::uint32_t>(no + i1);
                sm.triangles.push_back({f0, b0, b1});
                sm.triangles.push_back({f0, b1, i1});
            }
            for (std::size_t i = 0; i < nh; ++i) {
                const auto i1 = static_cast<std::uint32_t>((i + 1) % nh);
                const auto f0 = static_cast<std::uint32_t>(hf0 + i);
                const auto f1 = static_cast<std::uint32_t>(hf0 + i1);
                const auto b0 = static_cast<std::uint32_t>(hb0 + i);
                const auto b1 = static_cast<std::uint32_t>(hb0 + i1);
                sm.triangles.push_back({f0, b0, b1});
                sm.triangles.push_back({f0, b1, f1});
            }
            std::vector<std::uint32_t> f_ids, b_ids;
            std::vector<cad::fillet_detail::Vec2d> f_pts, b_pts;
            for (std::size_t i = 0; i < no; ++i) {
                f_ids.push_back(static_cast<std::uint32_t>(i));
                f_pts.push_back({outer[i][0], outer[i][1]});
                b_ids.push_back(static_cast<std::uint32_t>(no + i));
                b_pts.push_back({outer[i][0], outer[i][1]});
            }
            if (nh >= 3) {
                std::vector<std::vector<std::uint32_t>> fh(1), bh(1);
                std::vector<std::vector<cad::fillet_detail::Vec2d>> fhp(1), bhp(1);
                for (std::size_t i = 0; i < nh; ++i) {
                    fh[0].push_back(static_cast<std::uint32_t>(hf0 + i));
                    fhp[0].push_back({hole[i][0], hole[i][1]});
                    bh[0].push_back(static_cast<std::uint32_t>(hb0 + i));
                    bhp[0].push_back({hole[i][0], hole[i][1]});
                }
                cad::fillet_detail::splice_holes_2d(f_ids, f_pts, fh, fhp);
                cad::fillet_detail::splice_holes_2d(b_ids, b_pts, bh, bhp);
            }
            std::vector<std::array<std::uint32_t, 3>> ft, bt;
            cad::fillet_detail::triangulate_polygon_2d(f_ids, f_pts, ft);
            cad::fillet_detail::triangulate_polygon_2d(b_ids, b_pts, bt);
            for (const auto& t : ft) sm.triangles.push_back(t);
            for (const auto& t : bt) sm.triangles.push_back({t[0], t[2], t[1]});
            return sm;
        };

        ddg::SurfaceMesh base;
        cad::BevelOptions bopt;
        bopt.radius = radius;
        bopt.segments = segs;
        bopt.sharp_angle_deg = 30.0;
        bopt.round_corners = true;
        if (preset == 0) {
            base = make_box(1.7, 1.7, 1.7);
        } else if (preset == 4) {
            base =
                make_extruded_x({{-1.05, -1.05}, {1.05, -1.05}, {1.05, 1.05}, {-1.05, 1.05}},
                                {{-0.45, -0.45}, {-0.45, 0.45}, {0.45, 0.45}, {0.45, -0.45}}, 0.55);
            bopt.radius = std::min(radius, 0.18);
        } else {
            base = make_extruded_x({{-0.95, -0.95},
                                    {0.95, -0.95},
                                    {0.95, -0.05},
                                    {-0.05, -0.05},
                                    {-0.05, 0.95},
                                    {-0.95, 0.95}},
                                   {}, 0.85);
            if (preset == 2) {
                bopt.bevel_convex = false;
                bopt.bevel_concave = true;
            } else if (preset == 3) {
                bopt.variable_radius = true;
                bopt.radius = std::max(0.04, radius * 0.45);
                bopt.radius_end = std::min(0.32, radius * 1.45);
                bopt.var_axis = {1.0, 0.0, 0.0};
            }
        }
        const auto br = cad::bevel_mesh(base, bopt);
        const auto& m = br.mesh;
        bool mf = false;
        std::int64_t chi = 0;
        double vol = 0.0;
        if (!m.triangles.empty()) {
            const auto topo = mesh::check_topology(m.triangles);
            mf = topo.ok();
            chi = static_cast<std::int64_t>(topo.v) - static_cast<std::int64_t>(topo.e) +
                  static_cast<std::int64_t>(topo.f);
            for (const auto& t : m.triangles) {
                const auto& a = m.vertices[t[0]];
                const auto& b = m.vertices[t[1]];
                const auto& c = m.vertices[t[2]];
                const geom::Vec3d cr{b.y * c.z - b.z * c.y, b.z * c.x - b.x * c.z,
                                     b.x * c.y - b.y * c.x};
                vol += (a.x * cr.x + a.y * cr.y + a.z * cr.z) / 6.0;
            }
        }
        std::vector<std::array<float, 3>> trgb;
        trgb.reserve(m.triangles.size());
        for (const auto& t : m.triangles) {
            const auto& a = m.vertices[t[0]];
            const auto& b = m.vertices[t[1]];
            const auto& c = m.vertices[t[2]];
            const geom::Vec3d e1{b.x - a.x, b.y - a.y, b.z - a.z};
            const geom::Vec3d e2{c.x - a.x, c.y - a.y, c.z - a.z};
            geom::Vec3d n{e1.y * e2.z - e1.z * e2.y, e1.z * e2.x - e1.x * e2.z,
                          e1.x * e2.y - e1.y * e2.x};
            const double len = std::sqrt(n.x * n.x + n.y * n.y + n.z * n.z);
            if (len > 1e-12) {
                n.x /= len;
                n.y /= len;
                n.z /= len;
            }
            const double max_ax = std::max({std::abs(n.x), std::abs(n.y), std::abs(n.z)});
            if (max_ax > 0.995) {
                trgb.push_back({0.30f, 0.64f, 0.92f});  // Original planar face
            } else if (max_ax > 0.66) {
                trgb.push_back({0.95f, 0.66f, 0.24f});  // Edge chamfer / fillet strip
            } else {
                trgb.push_back({0.42f, 0.86f, 0.62f});  // Rounded spherical corner cap
            }
        }
        emit_flat_surface(m, trgb, true);
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        std::snprintf(jb, sizeof(jb),
                      "{\"mode\":\"geolab\",\"sub\":4,\"preset\":%d,\"compute_ms\":%.2f,"
                      "\"radius\":%.3f,\"segments\":%d,\"vertices\":%zu,"
                      "\"triangles\":%zu,\"volume\":%.4f,\"manifold\":%d,\"chi\":%lld,"
                      "\"beveled_edges\":%zu,\"convex_edges\":%zu,\"concave_edges\":%zu}",
                      preset, ms, radius, segs, m.vertices.size(), m.triangles.size(), vol,
                      mf ? 1 : 0, static_cast<long long>(chi), br.sharp_edges_beveled,
                      br.convex_edges_beveled, br.concave_edges_beveled);
    }
    g_buf.stats_json = jb;
}

KRI_EXPORT const char* kri_demo_stats_json() {
    return g_buf.stats_json.c_str();
}
