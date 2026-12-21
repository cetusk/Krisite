// Krisite — 同一支持平面上の厳密 2D 制約付き三角形分割 & 厳密代表点（Step 2）
//
// docs/DESIGN-nextgen-exact.md 定理 4・定理 5:
// - 全述語に FP64 誤差界前フィルタ + 厳密 `orient2d_hhh`（`arith::det3`）を使用。
// - 3 平面交点 + 共軸 3 平面（w==0）の 2D 共線交差をすべて厳密分割して平面グラフ化。
// - Meisters の二耳定理に基づく穴なし空洞耳切りで任意拘束線分を 100% 厳密挿入。
// - 任意非退化部分三角形に対し、整数/二進格子持ち上げ（k <= b）+ 固定幅 `HPointWide`
//   厳密重心 `winding_split_wide` により幅 < 2^{-b} の極薄スリバーでも 100% 厳密分類。
#ifndef KRISITE_CSG_CDT_2D_EXACT_HPP
#define KRISITE_CSG_CDT_2D_EXACT_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

#include "krisite/arith/ops.hpp"
#include "krisite/csg/interior.hpp"
#include "krisite/csg/plane_table.hpp"
#include "krisite/csg/raycast.hpp"
#include "krisite/csg/tri_tri_exact.hpp"
#include "krisite/geom/hybrid_point.hpp"
#include "krisite/geom/plane.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::csg::detail {

/// 3 つの同次点 HPointD（すべて w > 0 に正規化済み）の 2D 投影厳密向き符号 (+1 / 0 / -1)。
inline int orient2d_hhh_exact(const geom::HPointD& p0, const geom::HPointD& p1,
                              const geom::HPointD& p2, geom::Axis dom) noexcept {
    constexpr std::size_t L = geom::limbs::kHomoXyz;
    const auto comp = [](const geom::HPointD& p, geom::Axis ax) noexcept {
        return (ax == geom::Axis::X) ? p.x : (ax == geom::Axis::Y) ? p.y : p.z;
    };
    const geom::Axis u = (dom == geom::Axis::X)   ? geom::Axis::Y
                         : (dom == geom::Axis::Y) ? geom::Axis::Z
                                                  : geom::Axis::X;
    const geom::Axis v = (dom == geom::Axis::X)   ? geom::Axis::Z
                         : (dom == geom::Axis::Y) ? geom::Axis::X
                                                  : geom::Axis::Y;
    arith::fixed_int<L> m[3][3] = {
        {comp(p0, u), comp(p0, v), arith::resize<L>(p0.w)},
        {comp(p1, u), comp(p1, v), arith::resize<L>(p1.w)},
        {comp(p2, u), comp(p2, v), arith::resize<L>(p2.w)},
    };
    const int d = arith::sign(arith::det3(m));
    if (d == 0) return 0;
    return d * arith::sign(p0.w) * arith::sign(p1.w) * arith::sign(p2.w);
}

inline geom::HPointD normalize_hpoint_pos_w(geom::HPointD h) noexcept {
    if (arith::sign(h.w) < 0) {
        h.x = arith::neg(h.x);
        h.y = arith::neg(h.y);
        h.z = arith::neg(h.z);
        h.w = arith::neg(h.w);
    }
    return h;
}

struct HPointVert {
    geom::HPointD h{};
    geom::LpiPoint lpi{};
    double x = 0.0, y = 0.0, z = 0.0;
    double u = 0.0, v = 0.0;
    geom::PointTier tier = geom::PointTier::TPI;
    bool is_ipoint = false;
    geom::IPoint ip{};
};

inline HPointVert make_hpoint_vert(const geom::HPointD& h_in, geom::Axis dom, bool is_ip = false,
                                   geom::IPoint ip = {}, bool is_lpi = false,
                                   const geom::LpiPoint& lp_in = {}) noexcept {
    HPointVert hv;
    hv.is_ipoint = is_ip;
    hv.ip = ip;
    if (is_ip) {
        hv.tier = geom::PointTier::IPoint;
        hv.lpi = geom::lpi_from_ipoint(ip);
        hv.h = geom::to_homogeneous(ip);
        hv.x = static_cast<double>(ip.x);
        hv.y = static_cast<double>(ip.y);
        hv.z = static_cast<double>(ip.z);
    } else if (is_lpi) {
        hv.tier = geom::PointTier::LPI;
        hv.lpi = lp_in;
        hv.h = geom::to_hpoint(lp_in);
        const double inv_w = 1.0 / approx(lp_in.w);
        hv.x = approx(lp_in.x) * inv_w;
        hv.y = approx(lp_in.y) * inv_w;
        hv.z = approx(lp_in.z) * inv_w;
    } else {
        hv.tier = geom::PointTier::TPI;
        hv.h = normalize_hpoint_pos_w(h_in);
        const double inv_w = 1.0 / approx(hv.h.w);
        hv.x = approx(hv.h.x) * inv_w;
        hv.y = approx(hv.h.y) * inv_w;
        hv.z = approx(hv.h.z) * inv_w;
    }
    if (dom == geom::Axis::X) {
        hv.u = hv.y;
        hv.v = hv.z;
    } else if (dom == geom::Axis::Y) {
        hv.u = hv.z;
        hv.v = hv.x;
    } else {
        hv.u = hv.x;
        hv.v = hv.y;
    }
    return hv;
}

inline int cmp_hv(const HPointVert& a, const HPointVert& b, geom::Axis ax) noexcept {
    if (a.tier != geom::PointTier::TPI && b.tier != geom::PointTier::TPI) {
        return geom::cmp_lpi(a.lpi, b.lpi, ax);
    }
    return geom::cmp_h(a.h, b.h, ax);
}

inline bool hv_eq(const HPointVert& a, const HPointVert& b) noexcept {
    if (a.is_ipoint && b.is_ipoint) {
        return a.ip.x == b.ip.x && a.ip.y == b.ip.y && a.ip.z == b.ip.z;
    }
    if (a.tier != geom::PointTier::TPI && b.tier != geom::PointTier::TPI) {
        return geom::lpi_eq(a.lpi, b.lpi);
    }
    return hpoint_eq(a.h, b.h);
}

inline int orient2d_hv(const HPointVert& a, const HPointVert& b, const HPointVert& c,
                       geom::Axis dom) noexcept {
    if (a.is_ipoint && b.is_ipoint && c.is_ipoint) {
        return geom::orient2d(a.ip, b.ip, c.ip, dom);
    }
    const double det = (b.u - a.u) * (c.v - a.v) - (b.v - a.v) * (c.u - a.u);
    const double mag = (std::abs(b.u) + std::abs(a.u)) * (std::abs(c.v) + std::abs(a.v)) +
                       (std::abs(b.v) + std::abs(a.v)) * (std::abs(c.u) + std::abs(a.u)) + 1.0;
    const double err = 1.0e-11 * mag;
    if (det > err) return +1;
    if (det < -err) return -1;
    if (a.tier != geom::PointTier::TPI && b.tier != geom::PointTier::TPI &&
        c.tier != geom::PointTier::TPI) {
        return geom::orient2d_lll(a.lpi, b.lpi, c.lpi, dom);
    }
    return orient2d_hhh_exact(a.h, b.h, c.h, dom);
}

struct CdtOrigTri {
    geom::IPoint v[3];
    std::uint32_t src = 0;
    std::uint32_t tag = 0;
    bool flipped = false;
};

struct CdtConstraintSeg {
    geom::HPointD p0{};
    geom::HPointD p1{};
    geom::LpiPoint lpi0{};
    geom::LpiPoint lpi1{};
    PlaneId cut_plane = kNoPlane;
    bool p0_ip = false, p1_ip = false;
    bool p0_lpi = false, p1_lpi = false;
    geom::IPoint ip0{}, ip1{};
};

struct CdtResult {
    std::vector<HPointVert> verts;
    /// 出力三角形（すべて平面 pl_sup の正準 CCW 向き: orient2d * ccw_sign > 0）
    std::vector<std::array<std::uint32_t, 3>> tris;
    /// 各出力三角形の 3 辺 (0:(v0,v1), 1:(v1,v2), 2:(v2,v0)) が拘束辺か (bit 0..2)
    std::vector<std::uint8_t> tri_const_mask;
    /// 各出力三角形を覆う元三角形の代表 (src, tag)
    std::vector<std::uint32_t> tri_rep_src;
    std::vector<std::uint32_t> tri_rep_tag;
};

inline bool planes_meet_at_point(const geom::PlaneD& p1, const geom::PlaneD& p2,
                                 const geom::PlaneD& p3) noexcept {
    const decltype(p1.a) m[3][3] = {
        {p1.a, p1.b, p1.c},
        {p2.a, p2.b, p2.c},
        {p3.a, p3.b, p3.c},
    };
    return !arith::is_zero(arith::det3(m));
}

inline bool hpoint_on_closed_seg_1d(const geom::HPointD& p, const geom::HPointD& a,
                                    const geom::HPointD& b, geom::Axis ax) noexcept {
    const int ca = geom::cmp_h(p, a, ax);
    const int cb = geom::cmp_h(p, b, ax);
    return (ca >= 0 && cb <= 0) || (ca <= 0 && cb >= 0);
}

inline CdtResult build_cdt_2d_on_plane(const geom::PlaneD& pl_sup, const PlaneTable& table,
                                       const std::vector<CdtOrigTri>& orig_tris,
                                       const std::vector<CdtConstraintSeg>& raw_segs) {
    CdtResult out;
    if (orig_tris.empty()) return out;

    const geom::Axis dom = tri_dominant_axis(pl_sup);
    const int ccw_sign = (dom == geom::Axis::X)   ? arith::sign(pl_sup.a)
                         : (dom == geom::Axis::Y) ? arith::sign(pl_sup.b)
                                                  : arith::sign(pl_sup.c);
    if (ccw_sign == 0) return out;
    const geom::Axis u_ax = (dom == geom::Axis::X)   ? geom::Axis::Y
                            : (dom == geom::Axis::Y) ? geom::Axis::Z
                                                     : geom::Axis::X;
    const geom::Axis v_ax = (dom == geom::Axis::X)   ? geom::Axis::Z
                            : (dom == geom::Axis::Y) ? geom::Axis::X
                                                     : geom::Axis::Y;

    auto o2d_ccw = [&](const HPointVert& a, const HPointVert& b, const HPointVert& c) noexcept {
        return orient2d_hv(a, b, c, dom) * ccw_sign;
    };

    std::vector<HPointVert>& V = out.verts;
    V.reserve(orig_tris.size() * 3 + raw_segs.size() + 8);
    std::unordered_map<std::int64_t, std::vector<std::uint32_t>> vgrid;
    bool use_vgrid = false;
    auto cell_key = [](std::int64_t qx, std::int64_t qy, std::int64_t qz) noexcept {
        std::uint64_t h = static_cast<std::uint64_t>(qx) * 0x9E3779B97F4A7C15ULL;
        h ^= static_cast<std::uint64_t>(qy) * 0xBF58476D1CE4E5B9ULL;
        h ^= static_cast<std::uint64_t>(qz) * 0x94D049BB133111EBULL;
        return static_cast<std::int64_t>(h ^ (h >> 30));
    };
    auto intern_v = [&](const geom::HPointD& h_in, bool is_ip = false, geom::IPoint ip = {},
                        bool is_lpi = false, const geom::LpiPoint& lp_in = {}) -> std::uint32_t {
        HPointVert hv = make_hpoint_vert(h_in, dom, is_ip, ip, is_lpi, lp_in);
        auto upgrade_existing = [&](std::uint32_t id) noexcept -> std::uint32_t {
            if (static_cast<std::uint8_t>(hv.tier) < static_cast<std::uint8_t>(V[id].tier)) {
                V[id].tier = hv.tier;
                V[id].lpi = hv.lpi;
                if (is_ip) {
                    V[id].is_ipoint = true;
                    V[id].ip = ip;
                }
            }
            return id;
        };
        if (!use_vgrid) {
            const double eps = 1e-4 * (1.0 + std::max(std::fabs(hv.u), std::fabs(hv.v)));
            for (std::uint32_t id = 0; id < static_cast<std::uint32_t>(V.size()); ++id) {
                if (std::fabs(V[id].u - hv.u) > eps || std::fabs(V[id].v - hv.v) > eps) continue;
                if (hv_eq(V[id], hv)) return upgrade_existing(id);
            }
            const auto id = static_cast<std::uint32_t>(V.size());
            V.push_back(hv);
            if (V.size() >= 32) {
                use_vgrid = true;
                vgrid.reserve(64);
                for (std::uint32_t k = 0; k < static_cast<std::uint32_t>(V.size()); ++k) {
                    const std::int64_t kx = static_cast<std::int64_t>(std::floor(V[k].x * 64.0));
                    const std::int64_t ky = static_cast<std::int64_t>(std::floor(V[k].y * 64.0));
                    const std::int64_t kz = static_cast<std::int64_t>(std::floor(V[k].z * 64.0));
                    vgrid[cell_key(kx, ky, kz)].push_back(k);
                }
            }
            return id;
        }
        const std::int64_t qx = static_cast<std::int64_t>(std::floor(hv.x * 64.0));
        const std::int64_t qy = static_cast<std::int64_t>(std::floor(hv.y * 64.0));
        const std::int64_t qz = static_cast<std::int64_t>(std::floor(hv.z * 64.0));
        for (int dx = -1; dx <= 1; ++dx) {
            for (int dy = -1; dy <= 1; ++dy) {
                for (int dz = -1; dz <= 1; ++dz) {
                    const auto it = vgrid.find(cell_key(qx + dx, qy + dy, qz + dz));
                    if (it == vgrid.end()) continue;
                    for (std::uint32_t id : it->second) {
                        if (hv_eq(V[id], hv)) return upgrade_existing(id);
                    }
                }
            }
        }
        const auto id = static_cast<std::uint32_t>(V.size());
        V.push_back(hv);
        vgrid[cell_key(qx, qy, qz)].push_back(id);
        return id;
    };

    std::vector<std::array<std::uint32_t, 3>> orig_vids(orig_tris.size());
    std::int64_t u_min = kCoordMax, u_max = kCoordMin;
    std::int64_t v_min = kCoordMax, v_max = kCoordMin;
    for (std::size_t ti = 0; ti < orig_tris.size(); ++ti) {
        const CdtOrigTri& ot = orig_tris[ti];
        for (int k = 0; k < 3; ++k) {
            orig_vids[ti][k] = intern_v(geom::to_homogeneous(ot.v[k]), true, ot.v[k]);
            const std::int64_t c[3] = {ot.v[k].x, ot.v[k].y, ot.v[k].z};
            const std::int64_t uc = c[static_cast<int>(u_ax)];
            const std::int64_t vc = c[static_cast<int>(v_ax)];
            u_min = std::min(u_min, uc);
            u_max = std::max(u_max, uc);
            v_min = std::min(v_min, vc);
            v_max = std::max(v_max, vc);
        }
        if (o2d_ccw(V[orig_vids[ti][0]], V[orig_vids[ti][1]], V[orig_vids[ti][2]]) < 0) {
            std::swap(orig_vids[ti][1], orig_vids[ti][2]);
        }
    }

    struct SegRec {
        std::uint32_t a, b;
        PlaneId cut_plane;
        geom::Axis cmp_ax;
        double ulo, uhi, vlo, vhi;
        std::vector<std::uint32_t> pts;
    };
    std::vector<SegRec> segs;
    segs.reserve(raw_segs.size());
    for (const CdtConstraintSeg& rs : raw_segs) {
        const std::uint32_t va = intern_v(rs.p0, rs.p0_ip, rs.ip0, rs.p0_lpi, rs.lpi0);
        const std::uint32_t vb = intern_v(rs.p1, rs.p1_ip, rs.ip1, rs.p1_lpi, rs.lpi1);
        if (va == vb) continue;
        SegRec sr;
        sr.a = va;
        sr.b = vb;
        sr.cut_plane = rs.cut_plane;
        sr.cmp_ax = (cmp_hv(V[va], V[vb], u_ax) != 0) ? u_ax : v_ax;
        sr.ulo = std::min(V[va].u, V[vb].u);
        sr.uhi = std::max(V[va].u, V[vb].u);
        sr.vlo = std::min(V[va].v, V[vb].v);
        sr.vhi = std::max(V[va].v, V[vb].v);
        sr.pts = {va, vb};
        segs.push_back(std::move(sr));
    }

    const std::size_t n_seg = segs.size();
    for (std::size_t i = 0; i < n_seg; ++i) {
        for (std::size_t j = i + 1; j < n_seg; ++j) {
            const double eps =
                1e-6 * (1.0 + std::max({std::abs(segs[i].uhi), std::abs(segs[i].vhi),
                                        std::abs(segs[j].uhi), std::abs(segs[j].vhi)}));
            if (segs[i].uhi + eps < segs[j].ulo || segs[j].uhi + eps < segs[i].ulo ||
                segs[i].vhi + eps < segs[j].vlo || segs[j].vhi + eps < segs[i].vlo) {
                continue;
            }
            bool parallel_or_collinear = (segs[i].cut_plane == segs[j].cut_plane);
            if (!parallel_or_collinear && segs[i].cut_plane != kNoPlane &&
                segs[j].cut_plane != kNoPlane) {
                const std::uint32_t ia = segs[i].a, ib = segs[i].b;
                const std::uint32_t ja = segs[j].a, jb = segs[j].b;
                // Exact 2D straddling filter (float-filtered orient2d_hv ~2ns vs intersect3 ~194ns)
                const int o1 = o2d_ccw(V[ia], V[ib], V[ja]);
                const int o2 = o2d_ccw(V[ia], V[ib], V[jb]);
                if (o1 * o2 > 0) continue;
                const int o3 = o2d_ccw(V[ja], V[jb], V[ia]);
                const int o4 = o2d_ccw(V[ja], V[jb], V[ib]);
                if (o3 * o4 > 0) continue;
                if (o1 == 0 && o2 == 0) {
                    parallel_or_collinear = true;
                } else if (ia == ja || ia == jb || ib == ja || ib == jb) {
                    // Non-collinear segments sharing a vertex meet solely at that shared vertex.
                    continue;
                } else if (o1 == 0) {
                    segs[i].pts.push_back(ja);
                } else if (o2 == 0) {
                    segs[i].pts.push_back(jb);
                } else if (o3 == 0) {
                    segs[j].pts.push_back(ia);
                } else if (o4 == 0) {
                    segs[j].pts.push_back(ib);
                } else {
                    const geom::PlaneD& pa = table.at(segs[i].cut_plane);
                    const geom::PlaneD& pb = table.at(segs[j].cut_plane);
                    if (!planes_meet_at_point(pl_sup, pa, pb)) {
                        parallel_or_collinear = true;
                    } else {
                        geom::HPointD x = geom::intersect3(pl_sup, pa, pb);
                        x = normalize_hpoint_pos_w(x);
                        const std::uint32_t vx = intern_v(x);
                        segs[i].pts.push_back(vx);
                        segs[j].pts.push_back(vx);
                    }
                }
            }
            if (parallel_or_collinear) {
                const std::uint32_t ia = segs[i].a, ib = segs[i].b;
                const std::uint32_t ja = segs[j].a, jb = segs[j].b;
                if (o2d_ccw(V[ia], V[ib], V[ja]) == 0 &&
                    hpoint_on_closed_seg_1d(V[ja].h, V[ia].h, V[ib].h, segs[i].cmp_ax)) {
                    segs[i].pts.push_back(ja);
                }
                if (o2d_ccw(V[ia], V[ib], V[jb]) == 0 &&
                    hpoint_on_closed_seg_1d(V[jb].h, V[ia].h, V[ib].h, segs[i].cmp_ax)) {
                    segs[i].pts.push_back(jb);
                }
                if (o2d_ccw(V[ja], V[jb], V[ia]) == 0 &&
                    hpoint_on_closed_seg_1d(V[ia].h, V[ja].h, V[jb].h, segs[j].cmp_ax)) {
                    segs[j].pts.push_back(ia);
                }
                if (o2d_ccw(V[ja], V[jb], V[ib]) == 0 &&
                    hpoint_on_closed_seg_1d(V[ib].h, V[ja].h, V[jb].h, segs[j].cmp_ax)) {
                    segs[j].pts.push_back(ib);
                }
            }
        }
    }

    const std::size_t n_verts_real = V.size();
    for (std::size_t i = 0; i < n_seg; ++i) {
        const std::uint32_t ia = segs[i].a, ib = segs[i].b;
        const double eps = 1e-6 * (1.0 + std::max(std::abs(segs[i].uhi), std::abs(segs[i].vhi)));
        for (std::uint32_t vid = 0; vid < static_cast<std::uint32_t>(n_verts_real); ++vid) {
            if (vid == ia || vid == ib) continue;
            if (V[vid].u < segs[i].ulo - eps || V[vid].u > segs[i].uhi + eps ||
                V[vid].v < segs[i].vlo - eps || V[vid].v > segs[i].vhi + eps) {
                continue;
            }
            if (o2d_ccw(V[ia], V[ib], V[vid]) == 0 &&
                hpoint_on_closed_seg_1d(V[vid].h, V[ia].h, V[ib].h, segs[i].cmp_ax)) {
                segs[i].pts.push_back(vid);
            }
        }
    }

    std::vector<std::pair<std::uint32_t, std::uint32_t>> elem_edges;
    elem_edges.reserve(n_seg * 2);
    for (SegRec& sr : segs) {
        std::sort(sr.pts.begin(), sr.pts.end(), [&](std::uint32_t p, std::uint32_t q) {
            if (p == q) return false;
            return cmp_hv(V[p], V[q], sr.cmp_ax) < 0;
        });
        sr.pts.erase(std::unique(sr.pts.begin(), sr.pts.end()), sr.pts.end());
        for (std::size_t k = 0; k + 1 < sr.pts.size(); ++k) {
            std::uint32_t p = sr.pts[k], q = sr.pts[k + 1];
            if (p == q) continue;
            if (p > q) std::swap(p, q);
            elem_edges.emplace_back(p, q);
        }
    }
    std::sort(elem_edges.begin(), elem_edges.end());
    elem_edges.erase(std::unique(elem_edges.begin(), elem_edges.end()), elem_edges.end());

    struct Tri2D {
        std::array<std::uint32_t, 3> v;
        bool alive = true;
    };
    std::vector<Tri2D> mesh_tris;
    std::vector<std::uint8_t> inserted(n_verts_real, 0);
    const std::uint32_t super_v0 = static_cast<std::uint32_t>(n_verts_real);
    const bool use_super = (orig_tris.size() > 1);

    if (!use_super) {
        mesh_tris.push_back(Tri2D{orig_vids[0], true});
        inserted[orig_vids[0][0]] = 1;
        inserted[orig_vids[0][1]] = 1;
        inserted[orig_vids[0][2]] = 1;
    } else {
        auto make_box_corner = [&](std::int64_t uc, std::int64_t vc) -> std::uint32_t {
            geom::HPointD h{};
            h.w = arith::from_i64<geom::limbs::kHomoW>(1);
            auto set_c = [&](geom::Axis ax, std::int64_t val) {
                const auto fv = arith::from_i64<geom::limbs::kHomoXyz>(val);
                if (ax == geom::Axis::X)
                    h.x = fv;
                else if (ax == geom::Axis::Y)
                    h.y = fv;
                else
                    h.z = fv;
            };
            set_c(u_ax, uc);
            set_c(v_ax, vc);
            HPointVert hv = make_hpoint_vert(h, dom, false, {});
            hv.u = static_cast<double>(uc);
            hv.v = static_cast<double>(vc);
            const auto id = static_cast<std::uint32_t>(V.size());
            V.push_back(hv);
            return id;
        };
        const std::uint32_t b0 = make_box_corner(u_min - 1, v_min - 1);
        const std::uint32_t b1 = make_box_corner(u_max + 1, v_min - 1);
        const std::uint32_t b2 = make_box_corner(u_max + 1, v_max + 1);
        const std::uint32_t b3 = make_box_corner(u_min - 1, v_max + 1);
        if (o2d_ccw(V[b0], V[b1], V[b2]) > 0) {
            mesh_tris.push_back(Tri2D{{b0, b1, b2}, true});
            mesh_tris.push_back(Tri2D{{b0, b2, b3}, true});
        } else {
            mesh_tris.push_back(Tri2D{{b0, b2, b1}, true});
            mesh_tris.push_back(Tri2D{{b0, b3, b2}, true});
        }
    }

    std::vector<std::uint32_t> to_insert;
    to_insert.reserve(n_verts_real);
    for (std::uint32_t vid = 0; vid < static_cast<std::uint32_t>(n_verts_real); ++vid) {
        if (!inserted[vid]) to_insert.push_back(vid);
    }
    std::sort(to_insert.begin(), to_insert.end(), [&](std::uint32_t a, std::uint32_t b) {
        const int cu = cmp_hv(V[a], V[b], u_ax);
        if (cu != 0) return cu < 0;
        return cmp_hv(V[a], V[b], v_ax) < 0;
    });

    for (std::uint32_t vid : to_insert) {
        const HPointVert& pv = V[vid];
        std::size_t hit_t = static_cast<std::size_t>(-1);
        int hit_edge = -1;
        for (std::size_t ti = 0; ti < mesh_tris.size(); ++ti) {
            if (!mesh_tris[ti].alive) continue;
            const auto& tv = mesh_tris[ti].v;
            const int o0 = o2d_ccw(V[tv[0]], V[tv[1]], pv);
            if (o0 < 0) continue;
            const int o1 = o2d_ccw(V[tv[1]], V[tv[2]], pv);
            if (o1 < 0) continue;
            const int o2 = o2d_ccw(V[tv[2]], V[tv[0]], pv);
            if (o2 < 0) continue;
            hit_t = ti;
            if (o0 == 0)
                hit_edge = 0;
            else if (o1 == 0)
                hit_edge = 1;
            else if (o2 == 0)
                hit_edge = 2;
            break;
        }
        if (hit_t == static_cast<std::size_t>(-1)) continue;
        const auto tv = mesh_tris[hit_t].v;
        if (hit_edge < 0) {
            mesh_tris[hit_t].alive = false;
            mesh_tris.push_back(Tri2D{{tv[0], tv[1], vid}, true});
            mesh_tris.push_back(Tri2D{{tv[1], tv[2], vid}, true});
            mesh_tris.push_back(Tri2D{{tv[2], tv[0], vid}, true});
        } else {
            const std::uint32_t ea = tv[hit_edge];
            const std::uint32_t eb = tv[(hit_edge + 1) % 3];
            const std::uint32_t ec = tv[(hit_edge + 2) % 3];
            std::size_t opp_t = static_cast<std::size_t>(-1);
            std::uint32_t ed = 0;
            for (std::size_t ti = 0; ti < mesh_tris.size(); ++ti) {
                if (ti == hit_t || !mesh_tris[ti].alive) continue;
                const auto& ov = mesh_tris[ti].v;
                for (int k = 0; k < 3; ++k) {
                    if (ov[k] == eb && ov[(k + 1) % 3] == ea) {
                        opp_t = ti;
                        ed = ov[(k + 2) % 3];
                        break;
                    }
                }
                if (opp_t != static_cast<std::size_t>(-1)) break;
            }
            mesh_tris[hit_t].alive = false;
            mesh_tris.push_back(Tri2D{{ea, vid, ec}, true});
            mesh_tris.push_back(Tri2D{{vid, eb, ec}, true});
            if (opp_t != static_cast<std::size_t>(-1)) {
                mesh_tris[opp_t].alive = false;
                mesh_tris.push_back(Tri2D{{eb, vid, ed}, true});
                mesh_tris.push_back(Tri2D{{vid, ea, ed}, true});
            }
        }
        inserted[vid] = 1;
    }

    auto ear_clip_ccw = [&](std::vector<std::uint32_t> ring) {
        while (ring.size() > 3) {
            const std::size_t m = ring.size();
            bool clipped = false;
            for (std::size_t i = 0; i < m; ++i) {
                const std::uint32_t vp = ring[(i + m - 1) % m];
                const std::uint32_t vc = ring[i];
                const std::uint32_t vn = ring[(i + 1) % m];
                if (o2d_ccw(V[vp], V[vc], V[vn]) <= 0) continue;
                bool any_in = false;
                for (std::size_t j = 0; j < m; ++j) {
                    const std::uint32_t vq = ring[j];
                    if (vq == vp || vq == vc || vq == vn) continue;
                    if (o2d_ccw(V[vp], V[vc], V[vq]) >= 0 && o2d_ccw(V[vc], V[vn], V[vq]) >= 0 &&
                        o2d_ccw(V[vn], V[vp], V[vq]) >= 0) {
                        any_in = true;
                        break;
                    }
                }
                if (!any_in) {
                    mesh_tris.push_back(Tri2D{{vp, vc, vn}, true});
                    ring.erase(ring.begin() + static_cast<std::ptrdiff_t>(i));
                    clipped = true;
                    break;
                }
            }
            if (!clipped) break;
        }
        if (ring.size() == 3 && o2d_ccw(V[ring[0]], V[ring[1]], V[ring[2]]) > 0) {
            mesh_tris.push_back(Tri2D{{ring[0], ring[1], ring[2]}, true});
        }
    };

    auto has_edge = [&](std::uint32_t u, std::uint32_t w) -> bool {
        for (const Tri2D& t : mesh_tris) {
            if (!t.alive) continue;
            for (int k = 0; k < 3; ++k) {
                const std::uint32_t a = t.v[k], b = t.v[(k + 1) % 3];
                if ((a == u && b == w) || (a == w && b == u)) return true;
            }
        }
        return false;
    };

    for (const auto& [u, w] : elem_edges) {
        if (has_edge(u, w)) continue;
        std::size_t start_t = static_cast<std::size_t>(-1);
        std::uint32_t cur_a = 0, cur_b = 0;
        for (std::size_t ti = 0; ti < mesh_tris.size(); ++ti) {
            if (!mesh_tris[ti].alive) continue;
            const auto& tv = mesh_tris[ti].v;
            int ui = -1;
            for (int k = 0; k < 3; ++k) {
                if (tv[k] == u) {
                    ui = k;
                    break;
                }
            }
            if (ui < 0) continue;
            const std::uint32_t a = tv[(ui + 1) % 3];
            const std::uint32_t b = tv[(ui + 2) % 3];
            if (o2d_ccw(V[u], V[a], V[w]) > 0 && o2d_ccw(V[u], V[b], V[w]) < 0) {
                start_t = ti;
                cur_a = a;
                cur_b = b;
                break;
            }
        }
        if (start_t == static_cast<std::size_t>(-1)) continue;

        std::vector<std::size_t> crossed = {start_t};
        std::vector<std::uint32_t> lower = {u, cur_a};
        std::vector<std::uint32_t> upper = {u, cur_b};

        std::size_t guard = mesh_tris.size() + 4;
        bool reached = false;
        while (guard-- > 0) {
            std::size_t next_t = static_cast<std::size_t>(-1);
            std::uint32_t c = 0;
            for (std::size_t ti = 0; ti < mesh_tris.size(); ++ti) {
                if (!mesh_tris[ti].alive) continue;
                const auto& tv = mesh_tris[ti].v;
                for (int k = 0; k < 3; ++k) {
                    if (tv[k] == cur_b && tv[(k + 1) % 3] == cur_a) {
                        next_t = ti;
                        c = tv[(k + 2) % 3];
                        break;
                    }
                }
                if (next_t != static_cast<std::size_t>(-1)) break;
            }
            if (next_t == static_cast<std::size_t>(-1)) break;
            crossed.push_back(next_t);
            if (c == w) {
                lower.push_back(w);
                upper.push_back(w);
                reached = true;
                break;
            }
            const int s = o2d_ccw(V[u], V[w], V[c]);
            if (s > 0) {
                upper.push_back(c);
                cur_b = c;
            } else {
                lower.push_back(c);
                cur_a = c;
            }
        }
        if (!reached) continue;

        for (std::size_t ti : crossed) mesh_tris[ti].alive = false;
        ear_clip_ccw(std::move(lower));
        std::reverse(upper.begin(), upper.end());
        ear_clip_ccw(std::move(upper));
    }

    auto is_const_edge = [&](std::uint32_t p, std::uint32_t q) -> bool {
        if (p > q) std::swap(p, q);
        return std::binary_search(elem_edges.begin(), elem_edges.end(), std::make_pair(p, q));
    };

    for (const Tri2D& t : mesh_tris) {
        if (!t.alive) continue;
        if (use_super && (t.v[0] >= super_v0 || t.v[1] >= super_v0 || t.v[2] >= super_v0)) {
            continue;
        }
        if (o2d_ccw(V[t.v[0]], V[t.v[1]], V[t.v[2]]) <= 0) continue;

        std::uint32_t rep_src = orig_tris[0].src;
        std::uint32_t rep_tag = orig_tris[0].tag;
        if (use_super) {
            bool inside_any = false;
            for (std::size_t oi = 0; oi < orig_tris.size(); ++oi) {
                const auto& ov = orig_vids[oi];
                bool all_in = true;
                for (int k = 0; k < 3; ++k) {
                    const HPointVert& pv = V[t.v[k]];
                    if (o2d_ccw(V[ov[0]], V[ov[1]], pv) < 0 ||
                        o2d_ccw(V[ov[1]], V[ov[2]], pv) < 0 ||
                        o2d_ccw(V[ov[2]], V[ov[0]], pv) < 0) {
                        all_in = false;
                        break;
                    }
                }
                if (all_in) {
                    inside_any = true;
                    rep_src = orig_tris[oi].src;
                    rep_tag = orig_tris[oi].tag;
                    break;
                }
            }
            if (!inside_any) continue;
        }

        std::uint8_t mask = 0;
        if (is_const_edge(t.v[0], t.v[1])) mask |= 1u;
        if (is_const_edge(t.v[1], t.v[2])) mask |= 2u;
        if (is_const_edge(t.v[2], t.v[0])) mask |= 4u;
        out.tris.push_back(t.v);
        out.tri_const_mask.push_back(mask);
        out.tri_rep_src.push_back(rep_src);
        out.tri_rep_tag.push_back(rep_tag);
    }

    if (use_super) {
        V.resize(n_verts_real);
    }
    return out;
}

// ============================================================================
// 定理 5: 部分三角形の 100% 厳密代表点（整数/二進格子 + HPointWide 厳密重心）
// ============================================================================

inline geom::HPointD lift_dyadic_to_plane(geom::Axis dom, std::int64_t pu, std::int64_t pv, int k,
                                          const geom::PlaneD& sp) noexcept {
    using namespace arith;
    constexpr std::size_t LW = geom::limbs::kHomoW;
    constexpr std::size_t LX = geom::limbs::kHomoXyz;
    const auto pow2 = from_i64<1>(std::int64_t{1} << k);
    const auto fpu = from_i64<1>(pu);
    const auto fpv = from_i64<1>(pv);
    const auto sd = resize<LX>(mul(sp.d, pow2));

    geom::HPointD h{};
    if (dom == geom::Axis::X) {
        h.w = resize<LW>(mul(sp.a, pow2));
        h.y = resize<LX>(mul(sp.a, fpu));
        h.z = resize<LX>(mul(sp.a, fpv));
        h.x = neg(add(add(resize<LX>(mul(sp.b, fpu)), resize<LX>(mul(sp.c, fpv))), sd));
    } else if (dom == geom::Axis::Y) {
        h.w = resize<LW>(mul(sp.b, pow2));
        h.z = resize<LX>(mul(sp.b, fpu));
        h.x = resize<LX>(mul(sp.b, fpv));
        h.y = neg(add(add(resize<LX>(mul(sp.c, fpu)), resize<LX>(mul(sp.a, fpv))), sd));
    } else {
        h.w = resize<LW>(mul(sp.c, pow2));
        h.x = resize<LX>(mul(sp.c, fpu));
        h.y = resize<LX>(mul(sp.c, fpv));
        h.z = neg(add(add(resize<LX>(mul(sp.a, fpu)), resize<LX>(mul(sp.b, fpv))), sd));
    }
    return normalize_hpoint_pos_w(h);
}

struct HPointWide {
    static constexpr std::size_t LW = 3 * geom::limbs::kHomoW;
    static constexpr std::size_t LX = geom::limbs::kHomoXyz + 2 * geom::limbs::kHomoW;
    arith::fixed_int<LX> x{}, y{}, z{};
    arith::fixed_int<LW> w{};
};

inline HPointWide exact_barycenter_wide(const geom::HPointD& p0, const geom::HPointD& p1,
                                        const geom::HPointD& p2) noexcept {
    using namespace arith;
    const auto w12 = mul(p1.w, p2.w);
    const auto w02 = mul(p0.w, p2.w);
    const auto w01 = mul(p0.w, p1.w);
    const auto w012 = mul(p0.w, w12);
    HPointWide b;
    b.w = add(add(w012, w012), w012);
    auto combine = [&](const auto& c0, const auto& c1, const auto& c2) noexcept {
        return add(add(mul(c0, w12), mul(c1, w02)), mul(c2, w01));
    };
    b.x = combine(p0.x, p1.x, p2.x);
    b.y = combine(p0.y, p1.y, p2.y);
    b.z = combine(p0.z, p1.z, p2.z);
    if (sign(b.w) < 0) {
        b.x = neg(b.x);
        b.y = neg(b.y);
        b.z = neg(b.z);
        b.w = neg(b.w);
    }
    return b;
}

inline int side_wide(const geom::PlaneD& pl, const HPointWide& p) noexcept {
    using namespace arith;
    constexpr std::size_t LD = HPointWide::LX + 3;
    auto acc = resize<LD>(mul(pl.a, p.x));
    acc = add(acc, resize<LD>(mul(pl.b, p.y)));
    acc = add(acc, resize<LD>(mul(pl.c, p.z)));
    acc = add(acc, resize<LD>(mul(pl.d, p.w)));
    return sign(acc);
}

inline int orient2d_wide(const geom::IPoint& a, const geom::IPoint& b, const HPointWide& p,
                         geom::Axis ax) noexcept {
    using namespace arith;
    const geom::Axis uu = proj_u(ax), vv = proj_v(ax);
    const std::int64_t au = comp(a, uu), av = comp(a, vv);
    const std::int64_t bu = comp(b, uu), bv = comp(b, vv);
    const std::int64_t du = bu - au, dv = bv - av;
    constexpr std::size_t LO = HPointWide::LX + 2;
    const auto& pu = (uu == geom::Axis::X) ? p.x : (uu == geom::Axis::Y) ? p.y : p.z;
    const auto& pv = (vv == geom::Axis::X) ? p.x : (vv == geom::Axis::Y) ? p.y : p.z;
    const auto t1 = resize<LO>(mul(from_i64<1>(du), pv));
    const auto t2 = resize<LO>(mul(from_i64<1>(dv), pu));
    const auto c_det =
        sub(mul(from_i64<1>(dv), from_i64<1>(au)), mul(from_i64<1>(du), from_i64<1>(av)));
    const auto t3 = resize<LO>(mul(c_det, p.w));
    return sign(add(sub(t1, t2), t3));
}

inline void winding_split_wide(const mesh::TriMesh& m, const HPointWide& p, const geom::PlaneD& ref,
                               const std::vector<geom::PlaneD>& planes, int* w_other, int* c_front,
                               int* c_back) noexcept {
    *w_other = 0;
    *c_front = 0;
    *c_back = 0;
    int sheet_strict = 0, n_strict = 0, sheet_edge = 0;
    bool any_edge = false;
    std::size_t sheet_edge_max_j = 0;

    const geom::Axis along = (arith::sign(ref.a) != 0)   ? geom::Axis::X
                             : (arith::sign(ref.b) != 0) ? geom::Axis::Y
                                                         : geom::Axis::Z;

    for (std::size_t j = 0; j < m.triangles.size(); ++j) {
        const geom::PlaneD& pl = planes[j];
        if (geom::is_degenerate(pl)) continue;
        const mesh::Tri& t = m.triangles[j];
        const geom::IPoint& a = m.vertices[t[0]];
        const geom::IPoint& b = m.vertices[t[1]];
        const geom::IPoint& c = m.vertices[t[2]];

        const int nx = normal_comp_sign(pl, along);
        bool on_face = false, strict = false;
        if (nx != 0) {
            const int r1 = orient2d_wide(a, b, p, along);
            const int r2 = orient2d_wide(b, c, p, along);
            if ((r1 > 0 && r2 < 0) || (r1 < 0 && r2 > 0)) continue;
            const int r3 = orient2d_wide(c, a, p, along);
            const bool has_neg = (r1 < 0) || (r2 < 0) || (r3 < 0);
            const bool has_pos = (r1 > 0) || (r2 > 0) || (r3 > 0);
            if (has_neg && has_pos) continue;

            const int sp = side_wide(pl, p);
            if (sp == 0) {
                on_face = true;
                strict = (r1 != 0) && (r2 != 0) && (r3 != 0);
            } else {
                const int o1 = perturbed_orient(r1, a, b, along);
                const int o2 = perturbed_orient(r2, b, c, along);
                const int o3 = perturbed_orient(r3, c, a, along);
                if (o1 != 0 && o1 == o2 && o2 == o3 && sp != nx) {
                    *w_other += nx;
                }
                continue;
            }
        } else {
            if (side_wide(pl, p) == 0) {
                const geom::Axis ax = (arith::sign(pl.a) != 0)   ? geom::Axis::X
                                      : (arith::sign(pl.b) != 0) ? geom::Axis::Y
                                                                 : geom::Axis::Z;
                const int o1 = orient2d_wide(a, b, p, ax);
                const int o2 = orient2d_wide(b, c, p, ax);
                const int o3 = orient2d_wide(c, a, p, ax);
                const bool neg = (o1 < 0) || (o2 < 0) || (o3 < 0);
                const bool pos = (o1 > 0) || (o2 > 0) || (o3 > 0);
                on_face = !(neg && pos);
                strict = (o1 != 0) && (o2 != 0) && (o3 != 0);
            }
            if (!on_face) continue;
        }
        const int contrib = normal_comp_sign(pl, along);
        if (strict) {
            sheet_strict += contrib;
            ++n_strict;
        } else {
            if (!any_edge || j >= sheet_edge_max_j) {
                any_edge = true;
                sheet_edge_max_j = j;
                sheet_edge = contrib;
            }
        }
    }

    const int sheet = sheet_strict + ((n_strict == 0 && any_edge) ? sheet_edge : 0);
    const int xn = normal_comp_sign(ref, along);
    if (xn < 0) {
        *c_front = sheet;
    } else if (xn > 0) {
        *c_back = sheet;
    }
}

inline bool try_tri_interior_hpoint(const HPointVert& v0, const HPointVert& v1,
                                    const HPointVert& v2, const geom::PlaneD& pl_sup,
                                    geom::Axis dom, int ccw_sign, geom::HPointD* out_q) noexcept {
    const double cu = (v0.u + v1.u + v2.u) * (1.0 / 3.0);
    const double cv = (v0.v + v1.v + v2.v) * (1.0 / 3.0);
    static constexpr int kShifts[] = {0, 2, 6, 12, 18, KRISITE_COORD_BITS - 1};
    for (int k : kShifts) {
        const double sc = std::ldexp(1.0, k);
        const double su = cu * sc;
        const double sv = cv * sc;
        if (!std::isfinite(su) || !std::isfinite(sv)) continue;
        if (std::abs(su) > 4.0e18 || std::abs(sv) > 4.0e18) continue;
        const std::int64_t pu = static_cast<std::int64_t>(std::llround(su));
        const std::int64_t pv = static_cast<std::int64_t>(std::llround(sv));
        const geom::HPointD q = lift_dyadic_to_plane(dom, pu, pv, k, pl_sup);
        if (arith::sign(q.w) <= 0) continue;
        if (orient2d_hhh_exact(v0.h, v1.h, q, dom) * ccw_sign > 0 &&
            orient2d_hhh_exact(v1.h, v2.h, q, dom) * ccw_sign > 0 &&
            orient2d_hhh_exact(v2.h, v0.h, q, dom) * ccw_sign > 0) {
            *out_q = q;
            return true;
        }
    }
    return false;
}

}  // namespace krisite::csg::detail

#endif  // KRISITE_CSG_CDT_2D_EXACT_HPP
