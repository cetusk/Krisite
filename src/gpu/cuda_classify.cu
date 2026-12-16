#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

#include "krisite/geom/plane.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/gpu/gpu_backend.hpp"

#include "cuda_common.cuh"

namespace krisite::gpu {

namespace {

constexpr int kMaxGpuEdges = 16;

__device__ inline std::int32_t d_comp(const geom::IPoint& p, geom::Axis a) noexcept {
    return (a == geom::Axis::X) ? p.x : (a == geom::Axis::Y) ? p.y : p.z;
}

__device__ inline geom::Axis d_proj_u(geom::Axis along) noexcept {
    return (along == geom::Axis::X)   ? geom::Axis::Y
           : (along == geom::Axis::Y) ? geom::Axis::Z
                                      : geom::Axis::X;
}

__device__ inline geom::Axis d_proj_v(geom::Axis along) noexcept {
    return (along == geom::Axis::X)   ? geom::Axis::Z
           : (along == geom::Axis::Y) ? geom::Axis::X
                                      : geom::Axis::Y;
}

__device__ inline int d_normal_comp_sign(const geom::PlaneD& pl, geom::Axis along) noexcept {
    return (along == geom::Axis::X)   ? arith::sign(pl.a)
           : (along == geom::Axis::Y) ? arith::sign(pl.b)
                                      : arith::sign(pl.c);
}

__device__ inline int d_perturbed_orient(int raw, const geom::IPoint& a, const geom::IPoint& b,
                                         geom::Axis along) noexcept {
    if (raw != 0) return raw;
    const geom::Axis u = d_proj_u(along), v = d_proj_v(along);
    if (d_comp(b, v) != d_comp(a, v)) return (d_comp(a, v) > d_comp(b, v)) ? 1 : -1;
    if (d_comp(b, u) != d_comp(a, u)) return (d_comp(b, u) > d_comp(a, u)) ? 1 : -1;
    return 0;
}

__device__ inline std::uint32_t d_cell0(std::int64_t x, std::int64_t origin, std::int64_t step,
                                        std::uint32_t res0) noexcept {
    if (x <= origin) return 0;
    const std::uint64_t k =
        static_cast<std::uint64_t>(x - origin) / static_cast<std::uint64_t>(step);
    return (k >= res0) ? (res0 - 1) : static_cast<std::uint32_t>(k);
}

__device__ inline int d_cmp_coord_h(const geom::HPointD& p, std::int64_t g,
                                    geom::Axis ax) noexcept {
    geom::HPointD q{};
    q.w = arith::from_i64<geom::limbs::kHomoW>(1);
    if (ax == geom::Axis::X)
        q.x = arith::from_i64<geom::limbs::kHomoXyz>(g);
    else if (ax == geom::Axis::Y)
        q.y = arith::from_i64<geom::limbs::kHomoXyz>(g);
    else
        q.z = arith::from_i64<geom::limbs::kHomoXyz>(g);
    return geom::cmp_h(p, q, ax);
}

__device__ inline std::uint32_t d_locate(const geom::HPointD& p, geom::Axis ax, std::int64_t origin,
                                         std::int64_t step, std::uint32_t res0) noexcept {
    std::uint32_t lo = 0, hi = res0 - 1;
    while (lo < hi) {
        const std::uint32_t mid = lo + (hi - lo + 1) / 2;
        if (d_cmp_coord_h(p, origin + static_cast<std::int64_t>(mid) * step, ax) >= 0)
            lo = mid;
        else
            hi = mid - 1;
    }
    return lo;
}

template <std::size_t N>
__device__ inline double d_approx_abs(const arith::fixed_int<N>& x) noexcept {
    double r = 0.0;
    for (std::size_t i = N; i-- > 0;) {
        r = r * 18446744073709551616.0 + static_cast<double>(x.limb[i]);
    }
    return r;
}

template <std::size_t N>
__device__ inline double d_approx(const arith::fixed_int<N>& x) noexcept {
    if (arith::is_negative(x)) return -d_approx_abs(arith::neg(x));
    return d_approx_abs(x);
}

__device__ inline geom::HPointD d_intersect_axis_line_plane(int axis, const std::int64_t ic[3],
                                                            const geom::PlaneD& sp) noexcept {
    using namespace arith;
    constexpr std::size_t LP = geom::limbs::kPlaneAabb;
    geom::HPointD h{};
    if (axis == 0) {
        const auto cy = from_i64<geom::limbs::kAxisOffset>(ic[1]);
        const auto cz = from_i64<geom::limbs::kAxisOffset>(ic[2]);
        auto s = widen<LP>(mul(sp.b, cy));
        s = add(s, widen<LP>(mul(sp.c, cz)));
        s = add(s, widen<LP>(sp.d));
        h.w = resize<geom::limbs::kHomoW>(sp.a);
        h.x = resize<geom::limbs::kHomoXyz>(neg(s));
        h.y = resize<geom::limbs::kHomoXyz>(mul(sp.a, cy));
        h.z = resize<geom::limbs::kHomoXyz>(mul(sp.a, cz));
    } else if (axis == 1) {
        const auto cx = from_i64<geom::limbs::kAxisOffset>(ic[0]);
        const auto cz = from_i64<geom::limbs::kAxisOffset>(ic[2]);
        auto s = widen<LP>(mul(sp.a, cx));
        s = add(s, widen<LP>(mul(sp.c, cz)));
        s = add(s, widen<LP>(sp.d));
        const auto nb = neg(sp.b);
        h.w = resize<geom::limbs::kHomoW>(nb);
        h.x = resize<geom::limbs::kHomoXyz>(mul(nb, cx));
        h.y = resize<geom::limbs::kHomoXyz>(s);
        h.z = resize<geom::limbs::kHomoXyz>(mul(nb, cz));
    } else {
        const auto cx = from_i64<geom::limbs::kAxisOffset>(ic[0]);
        const auto cy = from_i64<geom::limbs::kAxisOffset>(ic[1]);
        auto s = widen<LP>(mul(sp.a, cx));
        s = add(s, widen<LP>(mul(sp.b, cy)));
        s = add(s, widen<LP>(sp.d));
        h.w = resize<geom::limbs::kHomoW>(sp.c);
        h.x = resize<geom::limbs::kHomoXyz>(mul(sp.c, cx));
        h.y = resize<geom::limbs::kHomoXyz>(mul(sp.c, cy));
        h.z = resize<geom::limbs::kHomoXyz>(neg(s));
    }
    return h;
}

__device__ inline bool d_try_interior_point(const geom::PlaneD* __restrict__ table,
                                            std::uint32_t sup_pid,
                                            const std::uint32_t* __restrict__ edges, int n,
                                            geom::HPointD* out_rep) noexcept {
    if (n < 3 || n > kMaxGpuEdges) return false;
    const geom::PlaneD sp = table[sup_pid];

    // 1 パスで各頂点 v_i を計算し、重心ヒントと対角辺の inward 符号を同時に取得
    // （HPointD 配列をローカルメモリに確保しない）
    int inward[kMaxGpuEdges];
    for (int k = 0; k < n; ++k) inward[k] = 0;

    const geom::detail::PlaneApprox sp_ap = geom::detail::make_plane_approx(sp);
    geom::detail::PlaneApprox ep_ap[kMaxGpuEdges];
    for (int i = 0; i < n; ++i) {
        ep_ap[i] = geom::detail::make_plane_approx(table[edges[i]]);
    }
    double cx = 0.0, cy = 0.0, cz = 0.0;
    for (int i = 0; i < n; ++i) {
        const int ia = (i + n - 1) % n;
        const int ek = (i + n - 2) % n;
        const geom::detail::ApproxVertErr av =
            geom::detail::intersect3_approx(sp_ap, ep_ap[ia], ep_ap[i]);
        if (av.ok) {
            cx += av.x;
            cy += av.y;
            cz += av.z;
            if (inward[ek] == 0) {
                const geom::detail::PlaneApprox& ep = ep_ap[ek];
                const double val = (ep.a * av.x + ep.b * av.y) + (ep.c * av.z + ep.d);
                const double mag =
                    (fabs(ep.a * av.x) + fabs(ep.b * av.y)) + (fabs(ep.c * av.z) + fabs(ep.d));
                const double err =
                    64.0 * 1.1102230246251565e-16 * mag +
                    1.0001 * (fabs(ep.a) * av.ex + fabs(ep.b) * av.ey + fabs(ep.c) * av.ez);
                if (isfinite(err) && fabs(val) > err) {
                    inward[ek] = (val > 0.0) ? 1 : -1;
                } else {
                    const geom::HPointD v = geom::intersect3(sp, table[edges[ia]], table[edges[i]]);
                    if (arith::is_zero(v.w)) return false;
                    inward[ek] = geom::side(table[edges[ek]], v);
                }
            }
        } else {
            const geom::HPointD v = geom::intersect3(sp, table[edges[ia]], table[edges[i]]);
            if (arith::is_zero(v.w)) return false;
            const double w = d_approx(v.w);
            cx += d_approx(v.x) / w;
            cy += d_approx(v.y) / w;
            cz += d_approx(v.z) / w;
            if (inward[ek] == 0) {
                inward[ek] = geom::side(table[edges[ek]], v);
            }
        }
    }
    // 稀に ek に対し頂点 (ek+2)%n が載る場合、残りの頂点で埋める
    for (int k = 0; k < n; ++k) {
        if (inward[k] != 0) continue;
        const geom::PlaneD ep = table[edges[k]];
        for (int j = 0; j < n; ++j) {
            const int idx = (k + 3 + j) % n;
            const geom::HPointD v =
                geom::intersect3(sp, table[edges[(idx + n - 1) % n]], table[edges[idx]]);
            const int s = geom::side(ep, v);
            if (s != 0) {
                inward[k] = s;
                break;
            }
        }
        if (inward[k] == 0) return false;  // 退化断片 → CPU フォールバック
    }

    auto strictly_inside = [&](const geom::HPointD& x) noexcept -> bool {
        if (arith::is_zero(x.w)) return false;
        for (int k = 0; k < n; ++k) {
            if (geom::side(table[edges[k]], x) != inward[k]) return false;
        }
        return true;
    };

    const double inv = 1.0 / static_cast<double>(n);
    const double cd[3] = {cx * inv, cy * inv, cz * inv};

    // 支持平面の法線に最も近い軸（厳密比較）
    const arith::fixed_int<geom::limbs::kNormal> nc[3] = {sp.a, sp.b, sp.c};
    int axis = 0;
    for (int i = 1; i < 3; ++i) {
        const auto ai = arith::is_negative(nc[i]) ? arith::neg(nc[i]) : nc[i];
        const auto ab = arith::is_negative(nc[axis]) ? arith::neg(nc[axis]) : nc[axis];
        if (arith::cmp(ai, ab) > 0) axis = i;
    }

    std::int64_t ic[3];
    for (int i = 0; i < 3; ++i) {
        const double r = (cd[i] >= 0.0) ? (cd[i] + 0.5) : (cd[i] - 0.5);
        if (!(r > static_cast<double>(kCoordMin) - 1.0 &&
              r < static_cast<double>(kCoordMax) + 1.0)) {
            return false;
        }
        ic[i] = static_cast<std::int64_t>(r);
    }

    // 主経路: 丸め重心点を通る軸平行直線との交点
    {
        const geom::HPointD cand = d_intersect_axis_line_plane(axis, ic, sp);
        if (strictly_inside(cand)) {
            *out_rep = cand;
            return true;
        }
    }
    // 簡易近傍 4 点（float 誤差 1 ULP ズレを GPU 内で吸収）
    const int a1 = (axis + 1) % 3;
    const int a2 = (axis + 2) % 3;
    const std::int64_t b1 = static_cast<std::int64_t>(floor(cd[a1]));
    const std::int64_t b2 = static_cast<std::int64_t>(floor(cd[a2]));
    for (int d1 = 0; d1 <= 1; ++d1) {
        for (int d2 = 0; d2 <= 1; ++d2) {
            std::int64_t jc[3] = {ic[0], ic[1], ic[2]};
            jc[a1] = b1 + d1;
            jc[a2] = b2 + d2;
            if (jc[a1] < kCoordMin || jc[a1] > kCoordMax || jc[a2] < kCoordMin ||
                jc[a2] > kCoordMax) {
                continue;
            }
            const geom::HPointD cand = d_intersect_axis_line_plane(axis, jc, sp);
            if (strictly_inside(cand)) {
                *out_rep = cand;
                return true;
            }
        }
    }
    // 予備経路: 角の 2 辺平面を内側へずらす（interior.hpp と完全同値、EMBER §4.4）
    for (int i = 0; i < n; ++i) {
        const int ka = (i + n - 1) % n;
        const int kb = i;
        if (inward[ka] == 0 || inward[kb] == 0) continue;
        const std::uint32_t ea = edges[ka];
        const std::uint32_t eb = edges[kb];
        for (int step = 0; step < 2; ++step) {
            const geom::PlaneD pa = geom::plane_scaled_for_shift(table[ea], step == 1);
            const geom::PlaneD pb = geom::plane_scaled_for_shift(table[eb], step == 1);
            const geom::PlaneD sa = geom::plane_shifted(pa, -inward[ka]);
            const geom::PlaneD sb = geom::plane_shifted(pb, -inward[kb]);
            const geom::HPointD x = geom::intersect3(sp, sa, sb);
            if (strictly_inside(x)) {
                *out_rep = x;
                return true;
            }
        }
    }
    return false;  // 極小・退化断片は CPU 厳密フォールバックへ
}

__device__ inline void d_winding_split(const GpuSourceDesc& src,
                                       const geom::IPoint* __restrict__ all_verts,
                                       const mesh::Tri* __restrict__ all_tris,
                                       const geom::PlaneD* __restrict__ all_tri_planes,
                                       const std::uint32_t* __restrict__ all_offsets,
                                       const GpuRayItem* __restrict__ all_items,
                                       const geom::HPointD& p, const geom::PlaneD& ref,
                                       std::int32_t* out_wf, std::int32_t* out_wb) noexcept {
    int w_other = 0;
    int sheet_strict = 0, n_strict = 0, sheet_edge = 0;
    bool any_edge = false;
    std::uint32_t sheet_edge_max_j = 0;

    const geom::Axis along = (arith::sign(ref.a) != 0)   ? geom::Axis::X
                             : (arith::sign(ref.b) != 0) ? geom::Axis::Y
                                                         : geom::Axis::Z;
    const int ai = static_cast<int>(along);
    const geom::Axis uu = d_proj_u(along);
    const geom::Axis vv = d_proj_v(along);
    const int ui = static_cast<int>(uu);
    const int vi = static_cast<int>(vv);

    const geom::IPoint* const verts = all_verts + src.vert_base;
    const mesh::Tri* const tris = all_tris + src.tri_base;
    const geom::PlaneD* const tplanes = all_tri_planes + src.tri_base;

    std::int64_t p_fl[3] = {0, 0, 0}, p_ce[3] = {0, 0, 0};
    const bool have_fc = geom::axis_floor_ceil(p, geom::Axis::X, p_fl[0], p_ce[0]) &&
                         geom::axis_floor_ceil(p, geom::Axis::Y, p_fl[1], p_ce[1]) &&
                         geom::axis_floor_ceil(p, geom::Axis::Z, p_fl[2], p_ce[2]);
    const double pd[4] = {geom::detail::to_double_approx(p.x), geom::detail::to_double_approx(p.y),
                          geom::detail::to_double_approx(p.z), geom::detail::to_double_approx(p.w)};

    auto visit = [&](std::uint32_t j) noexcept {
        const mesh::Tri t = tris[j];
        const geom::IPoint a = verts[t[0]];
        const geom::IPoint b = verts[t[1]];
        const geom::IPoint c = verts[t[2]];

        // 2D 投影（along 軸）を先に評価し、厳密外側なら tplanes[j] のロードと side を丸ごと回避
        const int r1 = geom::orient2d_h_approx(a, b, p, pd[ui], pd[vi], pd[3], along);
        const int r2 = geom::orient2d_h_approx(b, c, p, pd[ui], pd[vi], pd[3], along);
        const bool maybe_miss12 = ((r1 > 0 && r2 < 0) || (r1 < 0 && r2 > 0));
        int r3 = 0;
        bool outside_along = maybe_miss12;
        if (!outside_along) {
            r3 = geom::orient2d_h_approx(c, a, p, pd[ui], pd[vi], pd[3], along);
            const bool has_neg = (r1 < 0) || (r2 < 0) || (r3 < 0);
            const bool has_pos = (r1 > 0) || (r2 > 0) || (r3 > 0);
            outside_along = (has_neg && has_pos);
        }
        if (outside_along)
            return;  // 非平行なら確定で無関係（平行なら投影面積 0 で r1,r2,r3 が異符号になり得るか?
                     // 平行三角形は直線に潰れるので 2D 外側なら点も載り得ない!）

        const geom::PlaneD pl = tplanes[j];
        if (geom::is_degenerate(pl)) return;
        const int nx = d_normal_comp_sign(pl, along);

        bool on_face = false, strict = false;
        if (nx != 0) {
            const int sp = geom::side_approx(pl, p, pd[0], pd[1], pd[2], pd[3]);
            if (sp == 0) {
                on_face = true;
                strict = (r1 != 0) && (r2 != 0) && (r3 != 0);
            } else {
                const int o1 = d_perturbed_orient(r1, a, b, along);
                const int o2 = d_perturbed_orient(r2, b, c, along);
                const int o3 = d_perturbed_orient(r3, c, a, along);
                if (o1 != 0 && o1 == o2 && o2 == o3 && sp != nx) {
                    w_other += nx;
                }
                return;
            }
        } else {
            if (geom::side_approx(pl, p, pd[0], pd[1], pd[2], pd[3]) == 0) {
                const geom::Axis ax = (arith::sign(pl.a) != 0)   ? geom::Axis::X
                                      : (arith::sign(pl.b) != 0) ? geom::Axis::Y
                                                                 : geom::Axis::Z;
                const int au = static_cast<int>(d_proj_u(ax));
                const int av = static_cast<int>(d_proj_v(ax));
                const int o1 = geom::orient2d_h_approx(a, b, p, pd[au], pd[av], pd[3], ax);
                const int o2 = geom::orient2d_h_approx(b, c, p, pd[au], pd[av], pd[3], ax);
                const int o3 = geom::orient2d_h_approx(c, a, p, pd[au], pd[av], pd[3], ax);
                const bool neg = (o1 < 0) || (o2 < 0) || (o3 < 0);
                const bool pos = (o1 > 0) || (o2 > 0) || (o3 > 0);
                on_face = !(neg && pos);
                strict = (o1 != 0) && (o2 != 0) && (o3 != 0);
            }
            if (!on_face) return;
        }
        const int contrib = nx;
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
    };

    const GpuRayAxisDesc& idx = src.axis[ai];
    if (idx.res0 == 0 || idx.n_levels == 0) {
        for (std::uint32_t j = 0; j < src.tri_count; ++j) visit(j);
    } else {
        const std::uint32_t ku0 = have_fc ? d_cell0(p_fl[ui], idx.u0, idx.du0, idx.res0)
                                          : d_locate(p, uu, idx.u0, idx.du0, idx.res0);
        const std::uint32_t kv0 = have_fc ? d_cell0(p_fl[vi], idx.v0, idx.dv0, idx.res0)
                                          : d_locate(p, vv, idx.v0, idx.dv0, idx.res0);
        const std::int64_t ce_a = p_ce[ai];
        const std::int64_t fl_u = p_fl[ui], ce_u = p_ce[ui];
        const std::int64_t fl_v = p_fl[vi], ce_v = p_ce[vi];

        for (std::uint32_t l = 0; l < idx.n_levels; ++l) {
            const std::uint32_t res = idx.level_res[l];
            const std::uint32_t c = (kv0 >> l) * res + (ku0 >> l);
            const std::uint32_t ob = idx.level_off_base[l];
            const std::uint32_t ib = idx.level_item_base[l];
            const std::uint32_t beg = all_offsets[ob + c];
            const std::uint32_t end = all_offsets[ob + c + 1];
            if (have_fc) {
                for (std::uint32_t p_idx = beg; p_idx < end; ++p_idx) {
                    const GpuRayItem it = all_items[ib + p_idx];
                    if (ce_a > static_cast<std::int64_t>(it.amax) ||
                        fl_u < static_cast<std::int64_t>(it.ulo) ||
                        ce_u > static_cast<std::int64_t>(it.uhi) ||
                        fl_v < static_cast<std::int64_t>(it.vlo) ||
                        ce_v > static_cast<std::int64_t>(it.vhi)) {
                        continue;
                    }
                    visit(it.tri);
                }
            } else {
                for (std::uint32_t p_idx = beg; p_idx < end; ++p_idx) {
                    visit(all_items[ib + p_idx].tri);
                }
            }
        }
    }

    const int sheet = sheet_strict + ((n_strict == 0 && any_edge) ? sheet_edge : 0);
    const int xn = d_normal_comp_sign(ref, along);
    int c_front = 0, c_back = 0;
    if (xn < 0)
        c_front = sheet;
    else if (xn > 0)
        c_back = sheet;
    *out_wf = w_other + c_front;
    *out_wb = w_other + c_back;
}

__global__ void k_classify_regions(
    const geom::PlaneD* __restrict__ table_planes, const GpuSourceDesc* __restrict__ sources,
    std::uint32_t n_src, const geom::IPoint* __restrict__ all_verts,
    const mesh::Tri* __restrict__ all_tris, const geom::PlaneD* __restrict__ all_tri_planes,
    const std::uint32_t* __restrict__ all_offsets, const GpuRayItem* __restrict__ all_items,
    const GpuRegionDesc* __restrict__ regions, const std::uint32_t* __restrict__ reg_edges,
    const std::int32_t* __restrict__ forced, const std::uint8_t* __restrict__ forced_known,
    std::uint32_t n_reg, std::int32_t* __restrict__ out_wf, std::int32_t* __restrict__ out_wb,
    std::uint8_t* __restrict__ out_fallback) {
    const std::uint32_t ri = blockIdx.x * blockDim.x + threadIdx.x;
    if (ri >= n_reg) return;

    const std::size_t base = static_cast<std::size_t>(ri) * n_src;
    bool need_point = false;
    for (std::uint32_t s = 0; s < n_src; ++s) {
        if (forced_known[base + s] == 0) {
            need_point = true;
        } else {
            const std::int32_t fv = forced[base + s];
            out_wf[base + s] = fv;
            out_wb[base + s] = fv;
        }
    }
    if (!need_point) {
        out_fallback[ri] = 0;
        return;
    }

    const GpuRegionDesc reg = regions[ri];
    const int n_edges = static_cast<int>(reg.edge_end - reg.edge_begin);
    geom::HPointD rep{};
    if (!d_try_interior_point(table_planes, reg.support, reg_edges + reg.edge_begin, n_edges,
                              &rep)) {
        out_fallback[ri] = 1;
        return;
    }

    const geom::PlaneD refpl = table_planes[reg.support];
    for (std::uint32_t s = 0; s < n_src; ++s) {
        if (forced_known[base + s] != 0) continue;
        std::int32_t wf = 0, wb = 0;
        d_winding_split(sources[s], all_verts, all_tris, all_tri_planes, all_offsets, all_items,
                        rep, refpl, &wf, &wb);
        out_wf[base + s] = wf;
        out_wb[base + s] = wb;
    }
    out_fallback[ri] = 0;
}

struct ClsPool {
    detail::DevBuf<geom::PlaneD> table_planes;
    detail::DevBuf<GpuSourceDesc> sources;
    detail::DevBuf<geom::IPoint> all_verts;
    detail::DevBuf<mesh::Tri> all_tris;
    detail::DevBuf<geom::PlaneD> all_tri_planes;
    detail::DevBuf<std::uint32_t> all_offsets;
    detail::DevBuf<GpuRayItem> all_items;
    detail::DevBuf<GpuRegionDesc> regions;
    detail::DevBuf<std::uint32_t> reg_edges;
    detail::DevBuf<std::int32_t> forced;
    detail::DevBuf<std::uint8_t> forced_known;
    detail::DevBuf<std::int32_t> out_wf;
    detail::DevBuf<std::int32_t> out_wb;
    detail::DevBuf<std::uint8_t> out_fb;
};

}  // namespace

bool classify_regions(const GpuClassifyInput& in, std::int32_t* out_wf, std::int32_t* out_wb,
                      std::uint8_t* out_fallback) noexcept {
    if (!available() || in.n_reg < 512 || in.n_src == 0 || in.n_table_planes == 0) return false;
    std::lock_guard<std::mutex> lk(detail::gpu_mutex());
    static ClsPool pool;
    const std::size_t n_pairs = in.n_reg * in.n_src;
    if (!pool.table_planes.ensure(in.n_table_planes) || !pool.sources.ensure(in.n_src) ||
        !pool.all_verts.ensure(in.n_all_verts + 1) || !pool.all_tris.ensure(in.n_all_tris + 1) ||
        !pool.all_tri_planes.ensure(in.n_all_tris + 1) ||
        !pool.all_offsets.ensure(in.n_all_offsets + 1) ||
        !pool.all_items.ensure(in.n_all_items + 1) || !pool.regions.ensure(in.n_reg) ||
        !pool.reg_edges.ensure(in.n_reg_edges + 1) || !pool.forced.ensure(n_pairs) ||
        !pool.forced_known.ensure(n_pairs) || !pool.out_wf.ensure(n_pairs) ||
        !pool.out_wb.ensure(n_pairs) || !pool.out_fb.ensure(in.n_reg)) {
        return false;
    }

    auto h2d = [](void* dst, const void* src, std::size_t bytes) noexcept -> bool {
        if (bytes == 0) return true;
        return cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice) == cudaSuccess;
    };
    const bool prof = (std::getenv("KRISITE_GPU_PROFILE") != nullptr);
    const auto t0 = std::chrono::steady_clock::now();
    if (!h2d(pool.table_planes.data(), in.table_planes, in.n_table_planes * sizeof(geom::PlaneD)) ||
        !h2d(pool.sources.data(), in.sources, in.n_src * sizeof(GpuSourceDesc)) ||
        !h2d(pool.all_verts.data(), in.all_verts, in.n_all_verts * sizeof(geom::IPoint)) ||
        !h2d(pool.all_tris.data(), in.all_tris, in.n_all_tris * sizeof(mesh::Tri)) ||
        !h2d(pool.all_tri_planes.data(), in.all_tri_planes, in.n_all_tris * sizeof(geom::PlaneD)) ||
        !h2d(pool.all_offsets.data(), in.all_offsets, in.n_all_offsets * sizeof(std::uint32_t)) ||
        !h2d(pool.all_items.data(), in.all_items, in.n_all_items * sizeof(GpuRayItem)) ||
        !h2d(pool.regions.data(), in.regions, in.n_reg * sizeof(GpuRegionDesc)) ||
        !h2d(pool.reg_edges.data(), in.reg_edges, in.n_reg_edges * sizeof(std::uint32_t)) ||
        !h2d(pool.forced.data(), in.forced, n_pairs * sizeof(std::int32_t)) ||
        !h2d(pool.forced_known.data(), in.forced_known, n_pairs * sizeof(std::uint8_t))) {
        return false;
    }

    const auto t1 = std::chrono::steady_clock::now();
    const std::uint32_t n_reg32 = static_cast<std::uint32_t>(in.n_reg);
    const std::uint32_t blk = 128;
    const std::uint32_t grd = (n_reg32 + blk - 1) / blk;
    k_classify_regions<<<grd, blk>>>(
        pool.table_planes.data(), pool.sources.data(), static_cast<std::uint32_t>(in.n_src),
        pool.all_verts.data(), pool.all_tris.data(), pool.all_tri_planes.data(),
        pool.all_offsets.data(), pool.all_items.data(), pool.regions.data(), pool.reg_edges.data(),
        pool.forced.data(), pool.forced_known.data(), n_reg32, pool.out_wf.data(),
        pool.out_wb.data(), pool.out_fb.data());

    cudaDeviceSynchronize();
    const auto t2 = std::chrono::steady_clock::now();
    if (cudaMemcpy(out_wf, pool.out_wf.data(), n_pairs * sizeof(std::int32_t),
                   cudaMemcpyDeviceToHost) != cudaSuccess ||
        cudaMemcpy(out_wb, pool.out_wb.data(), n_pairs * sizeof(std::int32_t),
                   cudaMemcpyDeviceToHost) != cudaSuccess ||
        cudaMemcpy(out_fallback, pool.out_fb.data(), in.n_reg * sizeof(std::uint8_t),
                   cudaMemcpyDeviceToHost) != cudaSuccess) {
        return false;
    }
    const auto t3 = std::chrono::steady_clock::now();
    if (prof) {
        std::size_t nfb = 0;
        for (std::size_t i = 0; i < in.n_reg; ++i)
            if (out_fallback[i]) ++nfb;
        auto dms = [](auto a, auto b) {
            return std::chrono::duration<double, std::milli>(b - a).count();
        };
        std::fprintf(stderr,
                     "  [gpu_cls] n_reg=%zu n_src=%zu items=%zu | h2d=%.1fms kern=%.1fms "
                     "d2h=%.1fms | fb=%zu (%.2f%%)\n",
                     in.n_reg, in.n_src, in.n_all_items, dms(t0, t1), dms(t1, t2), dms(t2, t3), nfb,
                     100.0 * nfb / in.n_reg);
    }
    return true;
}

}  // namespace krisite::gpu
