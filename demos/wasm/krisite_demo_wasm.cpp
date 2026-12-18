// Krisite — Milestone Live Demo 1 WebAssembly Bridge (C++20 -> Emscripten WASM)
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
    std::vector<float> points;         // 3 * num_points (point cloud overlay)
    std::vector<float> wire_segments;  // 6 * num_segs (x0,y0,z0,x1,y1,z1)
    std::string stats_json = "{}";

    void clear() {
        vertices.clear();
        normals.clear();
        colors.clear();
        scalars.clear();
        indices.clear();
        points.clear();
        wire_segments.clear();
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
KRI_EXPORT const char* kri_demo_stats_json() {
    return g_buf.stats_json.c_str();
}
