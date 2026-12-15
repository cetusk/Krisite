// Krisite — 浮動小数点 ↔ 整数格子の公式アダプタ（Phase 6）
//
// データモデル規律: world = origin(double3) + scale(double) * grid(int32)
// 構成点 HPointD (x/w, y/w, z/w) の高精度 double3 変換も提供する。
#ifndef KRISITE_GEOM_QUANTIZE_HPP
#define KRISITE_GEOM_QUANTIZE_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <unordered_map>
#include <vector>

#include "krisite/arith/fixed_int.hpp"
#include "krisite/config.hpp"
#include "krisite/geom/plane.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::geom {

/// 3 次元倍精度浮動小数点ベクトル（外部依存ゼロの公開境界型）。
struct Vec3d {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};

constexpr bool operator==(const Vec3d& a, const Vec3d& b) noexcept {
    return a.x == b.x && a.y == b.y && a.z == b.z;
}
constexpr bool operator!=(const Vec3d& a, const Vec3d& b) noexcept {
    return !(a == b);
}

namespace detail {

struct FrexpDouble {
    double mantissa = 0.0;  ///< 0 または |mantissa| in [0.5, 1.0)
    int exp2 = 0;
};

/// 任意リム幅の符号付き fixed_int<L> を (mantissa, exp2) へ高精度変換する。
/// 指数を分離することで、大きなリム幅でも中間 double がオーバーフローしない。
template <std::size_t L>
inline FrexpDouble fixed_to_frexp(const arith::fixed_int<L>& v) noexcept {
    const bool neg = arith::is_negative(v);
    std::array<std::uint64_t, L> mag{};
    if (neg) {
        std::uint64_t carry = 1;
        for (std::size_t i = 0; i < L; ++i) {
            const std::uint64_t inv = ~v.limb[i];
            const std::uint64_t sum = inv + carry;
            carry = (sum < inv) ? 1ULL : 0ULL;
            mag[i] = sum;
        }
    } else {
        for (std::size_t i = 0; i < L; ++i) mag[i] = v.limb[i];
    }

    std::size_t hi = L;
    while (hi > 0 && mag[hi - 1] == 0) --hi;
    if (hi == 0) return {0.0, 0};

    const std::size_t top = hi - 1;
    // 最上位リムと最大 2 つの下位リムを正規化スケールで合算（53bit 仮数以上を保持）
    double acc = static_cast<double>(mag[top]);
    if (top >= 1) {
        acc += std::ldexp(static_cast<double>(mag[top - 1]), -64);
    }
    if (top >= 2) {
        acc += std::ldexp(static_cast<double>(mag[top - 2]), -128);
    }
    int local_exp = 0;
    const double m = std::frexp(acc, &local_exp);
    const int total_exp = local_exp + static_cast<int>(top) * 64;
    return {neg ? -m : m, total_exp};
}

struct IPointKeyHash {
    std::size_t operator()(const IPoint& p) const noexcept {
        std::uint64_t h = static_cast<std::uint32_t>(p.x);
        h = (h * 0x9e3779b97f4a7c15ULL) ^ static_cast<std::uint32_t>(p.y);
        h = (h * 0x9e3779b97f4a7c15ULL) ^ static_cast<std::uint32_t>(p.z);
        h ^= h >> 33;
        h *= 0xff51afd7ed558ccdULL;
        h ^= h >> 33;
        return static_cast<std::size_t>(h);
    }
};

}  // namespace detail

/// fixed_int<L> を倍精度浮動小数点へ変換する（上位リムから 53bit 精度で変換）。
template <std::size_t L>
inline double fixed_to_double(const arith::fixed_int<L>& v) noexcept {
    const detail::FrexpDouble f = detail::fixed_to_frexp(v);
    if (f.mantissa == 0.0) return 0.0;
    return std::ldexp(f.mantissa, f.exp2);
}

/// 同次構成点 HPointD を整数格子座標系の倍精度座標 (x/w, y/w, z/w) へ変換する。
inline Vec3d to_double3(const HPointD& h) noexcept {
    const detail::FrexpDouble fw = detail::fixed_to_frexp(h.w);
    if (fw.mantissa == 0.0) return {0.0, 0.0, 0.0};
    const auto div_axis = [&](const auto& c) noexcept -> double {
        const detail::FrexpDouble fc = detail::fixed_to_frexp(c);
        if (fc.mantissa == 0.0) return 0.0;
        return std::ldexp(fc.mantissa / fw.mantissa, fc.exp2 - fw.exp2);
    };
    return {div_axis(h.x), div_axis(h.y), div_axis(h.z)};
}

/// 浮動小数点空間と Krisite 整数格子を結ぶ一様量子化変換。
///
/// 規約:
///   world = origin + scale * grid
///   grid  = clamp(round((world - origin) / scale), kCoordMin, kCoordMax)
struct GridTransform {
    Vec3d origin{0.0, 0.0, 0.0};  ///< 格子原点 (0, 0, 0) に対応する実空間座標
    double scale = 1.0;           ///< 1 格子刻みあたりの実空間長さ (> 0)

    /// 軸平行境界箱 [bmin, bmax] が整数格子の fill 倍（既定 0.9）に収まる変換を作る。
    static GridTransform from_bounds(const Vec3d& bmin, const Vec3d& bmax,
                                     double fill = 0.9) noexcept {
        GridTransform t{};
        t.origin = {0.5 * (bmin.x + bmax.x), 0.5 * (bmin.y + bmax.y), 0.5 * (bmin.z + bmax.z)};
        const double hx = 0.5 * std::max(0.0, bmax.x - bmin.x);
        const double hy = 0.5 * std::max(0.0, bmax.y - bmin.y);
        const double hz = 0.5 * std::max(0.0, bmax.z - bmin.z);
        const double half_max = std::max({hx, hy, hz});
        const double safe_fill = (fill > 0.0 && fill <= 1.0) ? fill : 0.9;
        const double target = safe_fill * static_cast<double>(kCoordMax);
        t.scale = (half_max > 0.0 && std::isfinite(half_max)) ? (half_max / target) : 1.0;
        return t;
    }

    /// 点列から共通の GridTransform を構築する。
    static GridTransform from_points(const Vec3d* pts, std::size_t count,
                                     double fill = 0.9) noexcept {
        if (pts == nullptr || count == 0) return {};
        Vec3d lo{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(),
                 std::numeric_limits<double>::infinity()};
        Vec3d hi{-std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(),
                 -std::numeric_limits<double>::infinity()};
        bool any = false;
        for (std::size_t i = 0; i < count; ++i) {
            const Vec3d& p = pts[i];
            if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z)) continue;
            lo.x = std::min(lo.x, p.x);
            lo.y = std::min(lo.y, p.y);
            lo.z = std::min(lo.z, p.z);
            hi.x = std::max(hi.x, p.x);
            hi.y = std::max(hi.y, p.y);
            hi.z = std::max(hi.z, p.z);
            any = true;
        }
        return any ? from_bounds(lo, hi, fill) : GridTransform{};
    }

    static GridTransform from_points(const std::vector<Vec3d>& pts, double fill = 0.9) noexcept {
        return from_points(pts.data(), pts.size(), fill);
    }

    /// 複数メッシュ（CSG 入力群など）を同一格子へ収める共通 GridTransform を構築する。
    static GridTransform from_point_sets(std::initializer_list<const std::vector<Vec3d>*> sets,
                                         double fill = 0.9) noexcept {
        Vec3d lo{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(),
                 std::numeric_limits<double>::infinity()};
        Vec3d hi{-std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(),
                 -std::numeric_limits<double>::infinity()};
        bool any = false;
        for (const std::vector<Vec3d>* s : sets) {
            if (s == nullptr) continue;
            for (const Vec3d& p : *s) {
                if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z)) continue;
                lo.x = std::min(lo.x, p.x);
                lo.y = std::min(lo.y, p.y);
                lo.z = std::min(lo.z, p.z);
                hi.x = std::max(hi.x, p.x);
                hi.y = std::max(hi.y, p.y);
                hi.z = std::max(hi.z, p.z);
                any = true;
            }
        }
        return any ? from_bounds(lo, hi, fill) : GridTransform{};
    }
};

/// 実座標 1 点を整数格子点へ量子化する（最近傍丸め・[kCoordMin, kCoordMax] クランプ）。
inline IPoint quantize(const Vec3d& p, const GridTransform& xform,
                       bool* clamped = nullptr) noexcept {
    const double inv_s =
        (xform.scale > 0.0 && std::isfinite(xform.scale)) ? (1.0 / xform.scale) : 1.0;
    const double lo = static_cast<double>(kCoordMin);
    const double hi = static_cast<double>(kCoordMax);
    bool did_clamp = false;
    const auto q1 = [&](double v, double o) noexcept -> std::int32_t {
        const double scaled = (v - o) * inv_s;
        if (!std::isfinite(scaled)) {
            did_clamp = true;
            return 0;
        }
        const double r = std::nearbyint(scaled);
        if (r < lo) {
            did_clamp = true;
            return static_cast<std::int32_t>(kCoordMin);
        }
        if (r > hi) {
            did_clamp = true;
            return static_cast<std::int32_t>(kCoordMax);
        }
        return static_cast<std::int32_t>(r);
    };
    const IPoint out{q1(p.x, xform.origin.x), q1(p.y, xform.origin.y), q1(p.z, xform.origin.z)};
    if (clamped != nullptr && did_clamp) *clamped = true;
    return out;
}

/// 整数格子点を実空間座標へ逆量子化する。
inline Vec3d dequantize(const IPoint& p, const GridTransform& xform) noexcept {
    return {xform.origin.x + xform.scale * static_cast<double>(p.x),
            xform.origin.y + xform.scale * static_cast<double>(p.y),
            xform.origin.z + xform.scale * static_cast<double>(p.z)};
}

/// 同次構成点 HPointD を実空間座標へ逆量子化する。
inline Vec3d dequantize(const HPointD& h, const GridTransform& xform) noexcept {
    const Vec3d g = to_double3(h);
    return {xform.origin.x + xform.scale * g.x, xform.origin.y + xform.scale * g.y,
            xform.origin.z + xform.scale * g.z};
}

/// メッシュ量子化の結果。
struct QuantizedMesh {
    mesh::TriMesh mesh;
    /// 出力三角形 i の元の入力三角形インデックス（属性引き継ぎ用）。
    std::vector<std::uint32_t> tri_map;
    std::size_t dropped_degenerate = 0;  ///< 頂点重複または共線で面積 0 となり除外した三角形数
    std::size_t merged_vertices = 0;     ///< 同一格子点へ併合された頂点数
    bool clamped = false;                ///< 座標範囲外によりクランプが発生したか
};

/// 浮動小数点メッシュを整数格子メッシュへ量子化する。
inline QuantizedMesh quantize_mesh(const std::vector<Vec3d>& vertices,
                                   const std::vector<mesh::Tri>& triangles,
                                   const GridTransform& xform, bool deduplicate_vertices = true,
                                   bool drop_collinear = true) {
    QuantizedMesh out{};
    std::vector<mesh::VertexId> vmap(vertices.size());

    if (deduplicate_vertices) {
        std::unordered_map<IPoint, mesh::VertexId, detail::IPointKeyHash> seen;
        seen.reserve(vertices.size());
        out.mesh.vertices.reserve(vertices.size());
        for (std::size_t i = 0; i < vertices.size(); ++i) {
            const IPoint q = quantize(vertices[i], xform, &out.clamped);
            auto [it, inserted] =
                seen.emplace(q, static_cast<mesh::VertexId>(out.mesh.vertices.size()));
            if (inserted) {
                out.mesh.vertices.push_back(q);
            } else {
                ++out.merged_vertices;
            }
            vmap[i] = it->second;
        }
    } else {
        out.mesh.vertices.resize(vertices.size());
        for (std::size_t i = 0; i < vertices.size(); ++i) {
            out.mesh.vertices[i] = quantize(vertices[i], xform, &out.clamped);
            vmap[i] = static_cast<mesh::VertexId>(i);
        }
    }

    out.mesh.triangles.reserve(triangles.size());
    out.tri_map.reserve(triangles.size());
    for (std::size_t ti = 0; ti < triangles.size(); ++ti) {
        const mesh::Tri& t = triangles[ti];
        const mesh::VertexId a = vmap[t[0]];
        const mesh::VertexId b = vmap[t[1]];
        const mesh::VertexId c = vmap[t[2]];
        if (a == b || b == c || c == a) {
            ++out.dropped_degenerate;
            continue;
        }
        if (drop_collinear) {
            const PlaneD pl = plane_from_triangle(out.mesh.vertices[a], out.mesh.vertices[b],
                                                  out.mesh.vertices[c]);
            if (is_degenerate(pl)) {
                ++out.dropped_degenerate;
                continue;
            }
        }
        out.mesh.triangles.push_back({a, b, c});
        out.tri_map.push_back(static_cast<std::uint32_t>(ti));
    }
    return out;
}

/// 整数格子頂点列を一括逆量子化する。
inline std::vector<Vec3d> dequantize_vertices(const std::vector<IPoint>& vertices,
                                              const GridTransform& xform) {
    std::vector<Vec3d> out;
    out.reserve(vertices.size());
    for (const IPoint& p : vertices) out.push_back(dequantize(p, xform));
    return out;
}

/// 同次構成点頂点列（SoupMesh::vertices 等）を一括逆量子化する。
inline std::vector<Vec3d> dequantize_vertices(const std::vector<HPointD>& vertices,
                                              const GridTransform& xform) {
    std::vector<Vec3d> out;
    out.reserve(vertices.size());
    for (const HPointD& h : vertices) out.push_back(dequantize(h, xform));
    return out;
}

}  // namespace krisite::geom

#endif  // KRISITE_GEOM_QUANTIZE_HPP
