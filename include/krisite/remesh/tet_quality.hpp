// Krisite — Phase 19B: 3D Volumetric TetMesh Quality Metrics, Bistellar Flips (2-3 / 3-2)
// & ODT / Min-Dihedral Boundary-Preserving Optimization (v0.6.1)
//
// Zero-dependency MIT C++20 header-only (-fno-exceptions -fno-rtti safe).
#ifndef KRISITE_REMESH_TET_QUALITY_HPP
#define KRISITE_REMESH_TET_QUALITY_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/remesh/dual_contouring_tet.hpp"

namespace krisite::remesh {

struct TetQualityReport {
    std::size_t num_tets = 0;
    std::size_t inverted_count = 0;
    std::size_t sliver_count = 0;  // tets with min dihedral < 10 deg
    std::size_t boundary_triangles = 0;
    double min_dihedral_deg = 0.0;
    double max_dihedral_deg = 0.0;
    double mean_min_dihedral_deg = 0.0;
    double mean_radius_ratio = 0.0;  // 3 * r_in / r_circ in [0, 1] (1.0 = regular tet)
    double total_volume = 0.0;
};

struct TetOptimizeOptions {
    int iterations = 8;
    bool enable_flips = true;
    bool enable_smoothing = true;
    double sliver_threshold_deg = 10.0;
    double min_improvement_deg = 0.05;
};

struct TetOptimizeResult {
    TetMeshResult mesh;
    TetQualityReport before;
    TetQualityReport after;
    std::size_t flips_23 = 0;
    std::size_t flips_32 = 0;
    std::size_t smoothed_moves = 0;
    bool ok = false;
};

namespace tet_detail {

constexpr double kRadToDeg = 180.0 / 3.14159265358979323846;

inline double tet_signed_volume(const geom::Vec3d& a, const geom::Vec3d& b, const geom::Vec3d& c,
                                const geom::Vec3d& d) noexcept {
    return ddg::v_dot(ddg::v_sub(b, a), ddg::v_cross(ddg::v_sub(c, a), ddg::v_sub(d, a))) / 6.0;
}

struct TetMetrics {
    double volume = 0.0;
    double min_dihedral_deg = 0.0;
    double max_dihedral_deg = 180.0;
    double radius_ratio = 0.0;
};

/// Compute signed volume, min/max dihedral angles (deg), and radius ratio (3*r_in/r_circ) of a tet.
inline TetMetrics compute_tet_metrics(const geom::Vec3d& p0, const geom::Vec3d& p1,
                                      const geom::Vec3d& p2, const geom::Vec3d& p3) noexcept {
    TetMetrics tm;
    const double vol = tet_signed_volume(p0, p1, p2, p3);
    tm.volume = vol;
    if (vol <= 1e-18) return tm;

    // 4 outward-pointing face normals (consistent with positive orientation
    // det(p1-p0,p2-p0,p3-p0)>0) Face 0 (opp p0): (p1, p3, p2) -> outward normal (p3-p1) x (p2-p1)
    // Face 1 (opp p1): (p0, p2, p3)
    // Face 2 (opp p2): (p0, p3, p1)
    // Face 3 (opp p3): (p0, p1, p2) -> inward? check: (p1-p0)x(p2-p0) points toward p3 (inward), so
    // reverse!
    const geom::Vec3d c0 = ddg::v_cross(ddg::v_sub(p2, p1), ddg::v_sub(p3, p1));
    const geom::Vec3d c1 = ddg::v_cross(ddg::v_sub(p3, p0), ddg::v_sub(p2, p0));
    const geom::Vec3d c2 = ddg::v_cross(ddg::v_sub(p1, p0), ddg::v_sub(p3, p0));
    const geom::Vec3d c3 = ddg::v_cross(ddg::v_sub(p2, p0), ddg::v_sub(p1, p0));

    const double a0 = 0.5 * ddg::v_norm(c0);
    const double a1 = 0.5 * ddg::v_norm(c1);
    const double a2 = 0.5 * ddg::v_norm(c2);
    const double a3 = 0.5 * ddg::v_norm(c3);
    if (a0 <= 1e-16 || a1 <= 1e-16 || a2 <= 1e-16 || a3 <= 1e-16) return tm;

    const geom::Vec3d n[4] = {
        ddg::v_scale(c0, 0.5 / a0),
        ddg::v_scale(c1, 0.5 / a1),
        ddg::v_scale(c2, 0.5 / a2),
        ddg::v_scale(c3, 0.5 / a3),
    };

    double mind = 180.0;
    double maxd = 0.0;
    for (int i = 0; i < 4; ++i) {
        for (int j = i + 1; j < 4; ++j) {
            // Interior dihedral angle between faces with outward normals n[i], n[j] is
            // acos(-n[i].n[j])
            const double cos_ang = std::clamp(-ddg::v_dot(n[i], n[j]), -1.0, 1.0);
            const double deg = std::acos(cos_ang) * kRadToDeg;
            if (deg < mind) mind = deg;
            if (deg > maxd) maxd = deg;
        }
    }
    tm.min_dihedral_deg = mind;
    tm.max_dihedral_deg = maxd;

    // Inscribed sphere radius r_in = 3 * V / (A0 + A1 + A2 + A3)
    const double sum_a = a0 + a1 + a2 + a3;
    const double r_in = (3.0 * vol) / sum_a;

    // Circumradius formula via opposite edge products (Crelle's formula):
    // 6 * V * R_circ = sqrt(p*(p-aa')*(p-bb')*(p-cc'))
    const double e01 = ddg::v_norm(ddg::v_sub(p1, p0));
    const double e23 = ddg::v_norm(ddg::v_sub(p3, p2));
    const double e02 = ddg::v_norm(ddg::v_sub(p2, p0));
    const double e13 = ddg::v_norm(ddg::v_sub(p3, p1));
    const double e03 = ddg::v_norm(ddg::v_sub(p3, p0));
    const double e12 = ddg::v_norm(ddg::v_sub(p2, p1));
    const double aa = e01 * e23;
    const double bb = e02 * e13;
    const double cc = e03 * e12;
    const double s = 0.5 * (aa + bb + cc);
    const double heron = std::max(0.0, s * (s - aa) * (s - bb) * (s - cc));
    const double r_circ = std::sqrt(heron) / (6.0 * vol);
    tm.radius_ratio = (r_circ > 1e-18) ? std::clamp(3.0 * r_in / r_circ, 0.0, 1.0) : 0.0;
    return tm;
}

/// Circumcenter of a positive-volume tetrahedron.
inline bool tet_circumcenter(const geom::Vec3d& a, const geom::Vec3d& b, const geom::Vec3d& c,
                             const geom::Vec3d& d, geom::Vec3d& out) noexcept {
    const geom::Vec3d ba = ddg::v_sub(b, a);
    const geom::Vec3d ca = ddg::v_sub(c, a);
    const geom::Vec3d da = ddg::v_sub(d, a);
    const double det2 = 2.0 * ddg::v_dot(ba, ddg::v_cross(ca, da));
    if (std::abs(det2) <= 1e-18) return false;
    const geom::Vec3d num =
        ddg::v_add(ddg::v_scale(ddg::v_cross(ca, da), ddg::v_norm2(ba)),
                   ddg::v_add(ddg::v_scale(ddg::v_cross(da, ba), ddg::v_norm2(ca)),
                              ddg::v_scale(ddg::v_cross(ba, ca), ddg::v_norm2(da))));
    out = ddg::v_add(a, ddg::v_scale(num, 1.0 / det2));
    return true;
}

struct FaceKey {
    std::uint32_t v[3];
    bool operator==(const FaceKey& o) const noexcept {
        return v[0] == o.v[0] && v[1] == o.v[1] && v[2] == o.v[2];
    }
};

struct FaceKeyHash {
    std::size_t operator()(const FaceKey& k) const noexcept {
        std::uint64_t h = k.v[0] * 0x9e3779b97f4a7c15ULL;
        h ^= k.v[1] * 0xbf58476d1ce4e5b9ULL;
        h ^= k.v[2] * 0x94d049bb133111ebULL;
        return static_cast<std::size_t>(h ^ (h >> 30));
    }
};

inline FaceKey make_face_key(std::uint32_t a, std::uint32_t b, std::uint32_t c) noexcept {
    if (a > b) std::swap(a, b);
    if (b > c) std::swap(b, c);
    if (a > b) std::swap(a, b);
    return {{a, b, c}};
}

inline std::uint64_t make_edge_key(std::uint32_t a, std::uint32_t b) noexcept {
    if (a > b) std::swap(a, b);
    return (static_cast<std::uint64_t>(a) << 32) | b;
}

inline std::array<std::uint32_t, 4> orient_tet(const std::vector<geom::Vec3d>& pts,
                                               std::array<std::uint32_t, 4> tv) noexcept {
    if (tet_signed_volume(pts[tv[0]], pts[tv[1]], pts[tv[2]], pts[tv[3]]) < 0.0) {
        std::swap(tv[2], tv[3]);
    }
    return tv;
}

}  // namespace tet_detail

/// Evaluate full geometric & topological quality statistics of a 3D tetrahedral mesh.
inline TetQualityReport evaluate_tet_quality(const TetMeshResult& m,
                                             double sliver_threshold_deg = 10.0) {
    TetQualityReport rep;
    rep.num_tets = m.tets.size();
    if (m.tets.empty()) return rep;

    rep.min_dihedral_deg = 180.0;
    rep.max_dihedral_deg = 0.0;
    double sum_min_dih = 0.0;
    double sum_rr = 0.0;
    std::unordered_map<tet_detail::FaceKey, int, tet_detail::FaceKeyHash> face_cnt;
    face_cnt.reserve(m.tets.size() * 2);

    for (const auto& tv : m.tets) {
        const auto tm = tet_detail::compute_tet_metrics(m.vertices[tv[0]], m.vertices[tv[1]],
                                                        m.vertices[tv[2]], m.vertices[tv[3]]);
        if (tm.volume <= 1e-18) {
            ++rep.inverted_count;
        } else {
            rep.total_volume += tm.volume;
            if (tm.min_dihedral_deg < rep.min_dihedral_deg)
                rep.min_dihedral_deg = tm.min_dihedral_deg;
            if (tm.max_dihedral_deg > rep.max_dihedral_deg)
                rep.max_dihedral_deg = tm.max_dihedral_deg;
            if (tm.min_dihedral_deg < sliver_threshold_deg) ++rep.sliver_count;
            sum_min_dih += tm.min_dihedral_deg;
            sum_rr += tm.radius_ratio;
        }
        face_cnt[tet_detail::make_face_key(tv[0], tv[1], tv[2])]++;
        face_cnt[tet_detail::make_face_key(tv[0], tv[1], tv[3])]++;
        face_cnt[tet_detail::make_face_key(tv[0], tv[2], tv[3])]++;
        face_cnt[tet_detail::make_face_key(tv[1], tv[2], tv[3])]++;
    }

    const std::size_t valid = rep.num_tets - rep.inverted_count;
    if (valid > 0) {
        rep.mean_min_dihedral_deg = sum_min_dih / static_cast<double>(valid);
        rep.mean_radius_ratio = sum_rr / static_cast<double>(valid);
    } else {
        rep.min_dihedral_deg = 0.0;
    }
    for (const auto& [fk, cnt] : face_cnt) {
        if (cnt == 1) ++rep.boundary_triangles;
    }
    return rep;
}

/// Optimize a 3D tetrahedral mesh via boundary-preserving 2-3 & 3-2 bistellar flips and
/// ODT + min-dihedral interior vertex smoothing. Strictly preserves the boundary surface,
/// exact total volume, and positive orientation of every tetrahedron.
inline TetOptimizeResult optimize_tet_mesh(const TetMeshResult& input,
                                           const TetOptimizeOptions& opt = {}) {
    TetOptimizeResult res;
    res.mesh = input;
    res.before = evaluate_tet_quality(res.mesh, opt.sliver_threshold_deg);
    if (res.mesh.tets.empty()) {
        res.after = res.before;
        return res;
    }

    const std::size_t nv = res.mesh.vertices.size();
    // Identify locked boundary vertices (all vertices belonging to faces appearing in 1 tet)
    std::vector<std::uint8_t> is_bnd(nv, 0);
    {
        std::unordered_map<tet_detail::FaceKey, int, tet_detail::FaceKeyHash> fcnt;
        fcnt.reserve(res.mesh.tets.size() * 2);
        for (const auto& tv : res.mesh.tets) {
            fcnt[tet_detail::make_face_key(tv[0], tv[1], tv[2])]++;
            fcnt[tet_detail::make_face_key(tv[0], tv[1], tv[3])]++;
            fcnt[tet_detail::make_face_key(tv[0], tv[2], tv[3])]++;
            fcnt[tet_detail::make_face_key(tv[1], tv[2], tv[3])]++;
        }
        for (const auto& [fk, cnt] : fcnt) {
            if (cnt == 1) {
                is_bnd[fk.v[0]] = 1;
                is_bnd[fk.v[1]] = 1;
                is_bnd[fk.v[2]] = 1;
            }
        }
    }

    auto& pts = res.mesh.vertices;
    auto& tets = res.mesh.tets;

    for (int iter = 0; iter < std::max(1, opt.iterations); ++iter) {
        bool any_change = false;

        // --------------------------------------------------------------------
        // Pass 1: Topological 2-3 & 3-2 Bistellar Flips on interior faces/edges
        // --------------------------------------------------------------------
        if (opt.enable_flips) {
            // 1a. 2-3 flips on shared interior faces
            std::vector<std::uint8_t> alive(tets.size(), 1);
            std::unordered_map<tet_detail::FaceKey, std::vector<std::uint32_t>,
                               tet_detail::FaceKeyHash>
                face_tets;
            face_tets.reserve(tets.size() * 2);
            for (std::size_t ti = 0; ti < tets.size(); ++ti) {
                const auto& tv = tets[ti];
                face_tets[tet_detail::make_face_key(tv[0], tv[1], tv[2])].push_back(
                    static_cast<std::uint32_t>(ti));
                face_tets[tet_detail::make_face_key(tv[0], tv[1], tv[3])].push_back(
                    static_cast<std::uint32_t>(ti));
                face_tets[tet_detail::make_face_key(tv[0], tv[2], tv[3])].push_back(
                    static_cast<std::uint32_t>(ti));
                face_tets[tet_detail::make_face_key(tv[1], tv[2], tv[3])].push_back(
                    static_cast<std::uint32_t>(ti));
            }

            std::vector<std::array<std::uint32_t, 4>> added;
            for (const auto& [fk, list] : face_tets) {
                if (list.size() != 2) continue;
                const std::uint32_t t0 = list[0], t1 = list[1];
                if (!alive[t0] || !alive[t1]) continue;

                const std::uint32_t a = fk.v[0], b = fk.v[1], c = fk.v[2];
                auto find_opp = [&](const std::array<std::uint32_t, 4>& tv) -> std::uint32_t {
                    for (std::uint32_t v : tv) {
                        if (v != a && v != b && v != c) return v;
                    }
                    return UINT32_MAX;
                };
                const std::uint32_t d = find_opp(tets[t0]);
                const std::uint32_t e = find_opp(tets[t1]);
                if (d == UINT32_MAX || e == UINT32_MAX || d == e) continue;

                const double old_min =
                    std::min(tet_detail::compute_tet_metrics(pts[tets[t0][0]], pts[tets[t0][1]],
                                                             pts[tets[t0][2]], pts[tets[t0][3]])
                                 .min_dihedral_deg,
                             tet_detail::compute_tet_metrics(pts[tets[t1][0]], pts[tets[t1][1]],
                                                             pts[tets[t1][2]], pts[tets[t1][3]])
                                 .min_dihedral_deg);

                // Orient (a, b, c) so d is on positive side, e on negative side
                std::uint32_t fa = a, fb = b, fc = c;
                if (tet_detail::tet_signed_volume(pts[fa], pts[fb], pts[fc], pts[d]) < 0.0) {
                    std::swap(fb, fc);
                }
                if (tet_detail::tet_signed_volume(pts[fa], pts[fb], pts[fc], pts[e]) >= -1e-16) {
                    continue;
                }

                // Candidate 3 tets sharing edge (e, d): (e, d, fa, fb), (e, d, fb, fc), (e, d, fc,
                // fa)
                const std::array<std::uint32_t, 4> nt0 = {e, d, fa, fb};
                const std::array<std::uint32_t, 4> nt1 = {e, d, fb, fc};
                const std::array<std::uint32_t, 4> nt2 = {e, d, fc, fa};
                const double v0 = tet_detail::tet_signed_volume(pts[nt0[0]], pts[nt0[1]],
                                                                pts[nt0[2]], pts[nt0[3]]);
                const double v1 = tet_detail::tet_signed_volume(pts[nt1[0]], pts[nt1[1]],
                                                                pts[nt1[2]], pts[nt1[3]]);
                const double v2 = tet_detail::tet_signed_volume(pts[nt2[0]], pts[nt2[1]],
                                                                pts[nt2[2]], pts[nt2[3]]);
                if (v0 <= 1e-14 || v1 <= 1e-14 || v2 <= 1e-14) continue;

                // Volume conservation check (exact geometry)
                const double old_v =
                    tet_detail::tet_signed_volume(pts[tets[t0][0]], pts[tets[t0][1]],
                                                  pts[tets[t0][2]], pts[tets[t0][3]]) +
                    tet_detail::tet_signed_volume(pts[tets[t1][0]], pts[tets[t1][1]],
                                                  pts[tets[t1][2]], pts[tets[t1][3]]);
                if (std::abs((v0 + v1 + v2) - old_v) > 1e-10 * std::max(1.0, old_v)) continue;

                const double new_min =
                    std::min({tet_detail::compute_tet_metrics(pts[nt0[0]], pts[nt0[1]], pts[nt0[2]],
                                                              pts[nt0[3]])
                                  .min_dihedral_deg,
                              tet_detail::compute_tet_metrics(pts[nt1[0]], pts[nt1[1]], pts[nt1[2]],
                                                              pts[nt1[3]])
                                  .min_dihedral_deg,
                              tet_detail::compute_tet_metrics(pts[nt2[0]], pts[nt2[1]], pts[nt2[2]],
                                                              pts[nt2[3]])
                                  .min_dihedral_deg});
                if (new_min > old_min + opt.min_improvement_deg) {
                    alive[t0] = 0;
                    alive[t1] = 0;
                    added.push_back(nt0);
                    added.push_back(nt1);
                    added.push_back(nt2);
                    ++res.flips_23;
                    any_change = true;
                }
            }
            if (!added.empty()) {
                std::vector<std::array<std::uint32_t, 4>> next_tets;
                next_tets.reserve(tets.size() + added.size());
                for (std::size_t ti = 0; ti < tets.size(); ++ti) {
                    if (alive[ti]) next_tets.push_back(tets[ti]);
                }
                for (const auto& nt : added) next_tets.push_back(nt);
                tets.swap(next_tets);
            }

            // 1b. 3-2 flips on interior edges with valence == 3
            std::vector<std::uint8_t> alive3(tets.size(), 1);
            std::unordered_map<std::uint64_t, std::vector<std::uint32_t>> edge_tets;
            edge_tets.reserve(tets.size() * 3);
            for (std::size_t ti = 0; ti < tets.size(); ++ti) {
                const auto& tv = tets[ti];
                for (int i = 0; i < 4; ++i) {
                    for (int j = i + 1; j < 4; ++j) {
                        edge_tets[tet_detail::make_edge_key(tv[i], tv[j])].push_back(
                            static_cast<std::uint32_t>(ti));
                    }
                }
            }

            std::vector<std::array<std::uint32_t, 4>> added32;
            for (const auto& [ek, list] : edge_tets) {
                if (list.size() != 3) continue;
                const std::uint32_t t0 = list[0], t1 = list[1], t2 = list[2];
                if (!alive3[t0] || !alive3[t1] || !alive3[t2]) continue;
                const auto d = static_cast<std::uint32_t>(ek >> 32);
                const auto e = static_cast<std::uint32_t>(ek & 0xFFFFFFFFULL);

                // Collect the 3 ring vertices around edge (d, e)
                std::vector<std::uint32_t> ring;
                for (std::uint32_t tid : list) {
                    for (std::uint32_t v : tets[tid]) {
                        if (v != d && v != e &&
                            std::find(ring.begin(), ring.end(), v) == ring.end()) {
                            ring.push_back(v);
                        }
                    }
                }
                if (ring.size() != 3) continue;

                const std::uint32_t a = ring[0], b = ring[1], c = ring[2];
                const double old_v =
                    tet_detail::tet_signed_volume(pts[tets[t0][0]], pts[tets[t0][1]],
                                                  pts[tets[t0][2]], pts[tets[t0][3]]) +
                    tet_detail::tet_signed_volume(pts[tets[t1][0]], pts[tets[t1][1]],
                                                  pts[tets[t1][2]], pts[tets[t1][3]]) +
                    tet_detail::tet_signed_volume(pts[tets[t2][0]], pts[tets[t2][1]],
                                                  pts[tets[t2][2]], pts[tets[t2][3]]);
                const double old_min =
                    std::min({tet_detail::compute_tet_metrics(pts[tets[t0][0]], pts[tets[t0][1]],
                                                              pts[tets[t0][2]], pts[tets[t0][3]])
                                  .min_dihedral_deg,
                              tet_detail::compute_tet_metrics(pts[tets[t1][0]], pts[tets[t1][1]],
                                                              pts[tets[t1][2]], pts[tets[t1][3]])
                                  .min_dihedral_deg,
                              tet_detail::compute_tet_metrics(pts[tets[t2][0]], pts[tets[t2][1]],
                                                              pts[tets[t2][2]], pts[tets[t2][3]])
                                  .min_dihedral_deg});

                const auto nt0 = tet_detail::orient_tet(pts, {a, b, c, d});
                const auto nt1 = tet_detail::orient_tet(pts, {a, b, c, e});
                // d and e must lie on strictly opposite sides of triangle (a, b, c)
                const double sd = tet_detail::tet_signed_volume(pts[a], pts[b], pts[c], pts[d]);
                const double se = tet_detail::tet_signed_volume(pts[a], pts[b], pts[c], pts[e]);
                if (sd * se >= -1e-28) continue;
                const double new_v = std::abs(sd) + std::abs(se);
                if (std::abs(new_v - old_v) > 1e-10 * std::max(1.0, old_v)) continue;

                const double new_min =
                    std::min(tet_detail::compute_tet_metrics(pts[nt0[0]], pts[nt0[1]], pts[nt0[2]],
                                                             pts[nt0[3]])
                                 .min_dihedral_deg,
                             tet_detail::compute_tet_metrics(pts[nt1[0]], pts[nt1[1]], pts[nt1[2]],
                                                             pts[nt1[3]])
                                 .min_dihedral_deg);
                if (new_min > old_min + opt.min_improvement_deg) {
                    alive3[t0] = 0;
                    alive3[t1] = 0;
                    alive3[t2] = 0;
                    added32.push_back(nt0);
                    added32.push_back(nt1);
                    ++res.flips_32;
                    any_change = true;
                }
            }
            if (!added32.empty()) {
                std::vector<std::array<std::uint32_t, 4>> next_tets;
                next_tets.reserve(tets.size());
                for (std::size_t ti = 0; ti < tets.size(); ++ti) {
                    if (alive3[ti]) next_tets.push_back(tets[ti]);
                }
                for (const auto& nt : added32) next_tets.push_back(nt);
                tets.swap(next_tets);
            }
        }

        // --------------------------------------------------------------------
        // Pass 2: Interior Vertex ODT + Min-Dihedral Quality Smoothing
        // --------------------------------------------------------------------
        if (opt.enable_smoothing) {
            std::vector<std::vector<std::uint32_t>> v_tets(nv);
            for (std::size_t ti = 0; ti < tets.size(); ++ti) {
                for (std::uint32_t v : tets[ti]) {
                    v_tets[v].push_back(static_cast<std::uint32_t>(ti));
                }
            }

            auto eval_star = [&](std::uint32_t vid, const geom::Vec3d& cand_p,
                                 double& out_mean_rr) -> double {
                const geom::Vec3d saved = pts[vid];
                pts[vid] = cand_p;
                double worst_dih = 180.0;
                double rr_sum = 0.0;
                for (std::uint32_t ti : v_tets[vid]) {
                    const auto& tv = tets[ti];
                    const auto tm = tet_detail::compute_tet_metrics(pts[tv[0]], pts[tv[1]],
                                                                    pts[tv[2]], pts[tv[3]]);
                    if (tm.volume <= 1e-14) {
                        pts[vid] = saved;
                        out_mean_rr = 0.0;
                        return -1.0;
                    }
                    if (tm.min_dihedral_deg < worst_dih) worst_dih = tm.min_dihedral_deg;
                    rr_sum += tm.radius_ratio;
                }
                pts[vid] = saved;
                out_mean_rr = rr_sum / static_cast<double>(v_tets[vid].size());
                return worst_dih;
            };

            for (std::uint32_t v = 0; v < nv; ++v) {
                if (is_bnd[v] || v_tets[v].empty()) continue;

                // Candidate 1: Volume-weighted ODT circumcenter average
                // Candidate 2: Opposite-face barycenter average (smart Laplacian)
                geom::Vec3d odt_acc{0.0, 0.0, 0.0};
                double odt_w = 0.0;
                geom::Vec3d lap_acc{0.0, 0.0, 0.0};
                double lap_w = 0.0;

                for (std::uint32_t ti : v_tets[v]) {
                    const auto& tv = tets[ti];
                    const double vol = tet_detail::tet_signed_volume(pts[tv[0]], pts[tv[1]],
                                                                     pts[tv[2]], pts[tv[3]]);
                    if (vol <= 1e-16) continue;
                    geom::Vec3d cc{};
                    if (tet_detail::tet_circumcenter(pts[tv[0]], pts[tv[1]], pts[tv[2]], pts[tv[3]],
                                                     cc)) {
                        odt_acc = ddg::v_add(odt_acc, ddg::v_scale(cc, vol));
                        odt_w += vol;
                    }
                    geom::Vec3d opp_c{0.0, 0.0, 0.0};
                    for (std::uint32_t u : tv) {
                        if (u != v) opp_c = ddg::v_add(opp_c, pts[u]);
                    }
                    lap_acc = ddg::v_add(lap_acc, ddg::v_scale(opp_c, 1.0 / 3.0));
                    lap_w += 1.0;
                }

                double cur_rr = 0.0;
                const double cur_dih = eval_star(v, pts[v], cur_rr);
                geom::Vec3d best_p = pts[v];
                double best_dih = cur_dih;
                double best_rr = cur_rr;

                auto try_target = [&](const geom::Vec3d& tgt) {
                    for (double alpha : {1.0, 0.5, 0.25, 0.1}) {
                        const geom::Vec3d cp =
                            ddg::v_add(ddg::v_scale(pts[v], 1.0 - alpha), ddg::v_scale(tgt, alpha));
                        double rr = 0.0;
                        const double dih = eval_star(v, cp, rr);
                        if (dih > best_dih + opt.min_improvement_deg ||
                            (dih >= best_dih - 1e-3 && rr > best_rr + 1e-3)) {
                            best_dih = dih;
                            best_rr = rr;
                            best_p = cp;
                        }
                    }
                };
                if (odt_w > 1e-16) try_target(ddg::v_scale(odt_acc, 1.0 / odt_w));
                if (lap_w > 0.0) try_target(ddg::v_scale(lap_acc, 1.0 / lap_w));

                if (best_dih > cur_dih + 1e-6 || best_rr > cur_rr + 1e-3) {
                    pts[v] = best_p;
                    ++res.smoothed_moves;
                    any_change = true;
                }
            }
        }

        if (!any_change) break;
    }

    res.after = evaluate_tet_quality(res.mesh, opt.sliver_threshold_deg);
    res.mesh.total_volume = res.after.total_volume;
    res.mesh.min_tet_volume = std::numeric_limits<double>::infinity();
    for (const auto& tv : res.mesh.tets) {
        const double vol =
            tet_detail::tet_signed_volume(pts[tv[0]], pts[tv[1]], pts[tv[2]], pts[tv[3]]);
        if (vol < res.mesh.min_tet_volume) res.mesh.min_tet_volume = vol;
    }
    res.ok = (res.after.inverted_count == 0 && !res.mesh.tets.empty());
    return res;
}

/// Convenience one-shot: generate a volumetric 3D tetrahedral mesh via `tetrahedralize_solid`
/// and immediately run boundary-preserving bistellar + ODT quality optimization.
inline TetOptimizeResult tetrahedralize_quality(const ddg::SurfaceMesh& surface,
                                                const TetMeshOptions& tet_opt = {},
                                                const TetOptimizeOptions& opt_cfg = {}) {
    TetMeshResult raw = tetrahedralize_closed_mesh(surface, tet_opt);
    return optimize_tet_mesh(raw, opt_cfg);
}

}  // namespace krisite::remesh

#endif  // KRISITE_REMESH_TET_QUALITY_HPP
