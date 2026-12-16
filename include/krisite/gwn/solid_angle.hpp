// Krisite — 実数値一般化巻き数（GWN）の要素核（Phase 8 / v0.4.0）
//
// - 三角形の立体角: Van Oosterom & Strackee (1983)
// - 点群ダイポール / 2 次多重極展開（ダイポール + 四重極 + 八重極）: Barill et al. (SIGGRAPH 2018)
//
// Phase 3 の WNV（閉メッシュ向け厳密整数巻き数）とは独立した実数値モジュールであり、
// 開曲面・微小欠損メッシュ・法線付き点群に対する内外判定を提供する。
#ifndef KRISITE_GWN_SOLID_ANGLE_HPP
#define KRISITE_GWN_SOLID_ANGLE_HPP

#include <cmath>

#include "krisite/geom/quantize.hpp"

namespace krisite::gwn {

inline constexpr double kInvFourPi = 1.0 / (4.0 * 3.14159265358979323846);

/// 2 次多重極モーメント（Barill et al. 2018: 0 次ダイポール + 1 次四重極 + 2 次八重極）。
struct MultipoleMoments {
    geom::Vec3d p_tilde{};  ///< 面積重み付き重心
    geom::Vec3d n_tilde{};  ///< 合成面積法線 sum_i A_i n_i
    double q_trace = 0.0;   ///< tr(Q) = sum_i A_i (n_i . delta_i)
    double q_sym[6] = {};   ///< v^T Q v 用の 2 次形式係数 (xx, yy, zz, xy, xz, yz)
    geom::Vec3d oct_lin{};  ///< 2 次項の (c . v) / d^5 係数
    double oct_cub[10] =
        {};  ///< 2 次項の 3 次同次多項式係数 (xxx,xxy,xxz,xyy,xyz,xzz,yyy,yyz,yzz,zzz)

    /// 面積法線 an = A_i n_i と対称 2 次モーメント M_{bc} = E[(x_b - p_tilde_b)(x_c - p_tilde_c)]
    /// （重心オフセット delta = (dx, dy, dz) を含む）を 1 要素分加算する。
    void add_element(const geom::Vec3d& an, const geom::Vec3d& delta,
                     const double m_sym[6]) noexcept {
        // 1 次四重極 Q_{ab} = an_a * delta_b
        q_trace += an.x * delta.x + an.y * delta.y + an.z * delta.z;
        q_sym[0] += an.x * delta.x;                   // xx
        q_sym[1] += an.y * delta.y;                   // yy
        q_sym[2] += an.z * delta.z;                   // zz
        q_sym[3] += an.x * delta.y + an.y * delta.x;  // xy (係数込み)
        q_sym[4] += an.x * delta.z + an.z * delta.x;  // xz (係数込み)
        q_sym[5] += an.y * delta.z + an.z * delta.y;  // yz (係数込み)

        // 2 次八重極: m_sym = {mxx, myy, mzz, mxy, mxz, myz}
        const double mxx = m_sym[0], myy = m_sym[1], mzz = m_sym[2];
        const double mxy = m_sym[3], mxz = m_sym[4], myz = m_sym[5];
        const double tr_m = mxx + myy + mzz;

        oct_lin.x += -1.5 * an.x * tr_m - 3.0 * (an.x * mxx + an.y * mxy + an.z * mxz);
        oct_lin.y += -1.5 * an.y * tr_m - 3.0 * (an.x * mxy + an.y * myy + an.z * myz);
        oct_lin.z += -1.5 * an.z * tr_m - 3.0 * (an.x * mxz + an.y * myz + an.z * mzz);

        oct_cub[0] += an.x * mxx;                                    // x^3
        oct_cub[1] += an.y * mxx + 2.0 * an.x * mxy;                 // x^2 y
        oct_cub[2] += an.z * mxx + 2.0 * an.x * mxz;                 // x^2 z
        oct_cub[3] += an.x * myy + 2.0 * an.y * mxy;                 // x y^2
        oct_cub[4] += 2.0 * (an.x * myz + an.y * mxz + an.z * mxy);  // x y z
        oct_cub[5] += an.x * mzz + 2.0 * an.z * mxz;                 // x z^2
        oct_cub[6] += an.y * myy;                                    // y^3
        oct_cub[7] += an.z * myy + 2.0 * an.y * myz;                 // y^2 z
        oct_cub[8] += an.y * mzz + 2.0 * an.z * myz;                 // y z^2
        oct_cub[9] += an.z * mzz;                                    // z^3
    }
};

/// 三角形 (a, b, c) が点 q に張る符号付き立体角 Ω(q) / (4π)。
///
/// Krisite の外向き法線規約（外から見て CCW）に従い、閉じた外向きメッシュの
/// 内部点で +1.0、外部点で 0.0 に収束する。
/// q が頂点・辺・面上に厳密一致する退化ケースでは NaN を出さず 0.0 を返す。
inline double triangle_winding_number(const geom::Vec3d& a, const geom::Vec3d& b,
                                      const geom::Vec3d& c, const geom::Vec3d& q) noexcept {
    const double ux = a.x - q.x, uy = a.y - q.y, uz = a.z - q.z;
    const double vx = b.x - q.x, vy = b.y - q.y, vz = b.z - q.z;
    const double wx = c.x - q.x, wy = c.y - q.y, wz = c.z - q.z;

    const double lu = std::sqrt(ux * ux + uy * uy + uz * uz);
    const double lv = std::sqrt(vx * vx + vy * vy + vz * vz);
    const double lw = std::sqrt(wx * wx + wy * wy + wz * wz);
    if (lu == 0.0 || lv == 0.0 || lw == 0.0) return 0.0;

    // num = det(u, v, w) = (u x v) . w
    const double cx = uy * vz - uz * vy;
    const double cy = uz * vx - ux * vz;
    const double cz = ux * vy - uy * vx;
    const double num = cx * wx + cy * wy + cz * wz;
    if (num == 0.0) return 0.0;

    const double uv = ux * vx + uy * vy + uz * vz;
    const double vw = vx * wx + vy * wy + vz * wz;
    const double wu = wx * ux + wy * uy + wz * uz;
    const double denom = lu * lv * lw + uv * lw + vw * lu + wu * lv;

    return (2.0 * std::atan2(num, denom)) * kInvFourPi;
}

/// 法線付き 1 点 (position, unit normal, area) によるダイポール巻き数寄与。
///
/// w_i(q) = (area / 4π) * (n . (p - q)) / ||p - q||^3
inline double point_dipole_winding_number(const geom::Vec3d& p, const geom::Vec3d& n, double area,
                                          const geom::Vec3d& q, double min_dist2 = 1e-24) noexcept {
    if (!(area > 0.0)) return 0.0;
    const double dx = p.x - q.x;
    const double dy = p.y - q.y;
    const double dz = p.z - q.z;
    const double d2 = dx * dx + dy * dy + dz * dz;
    if (!(d2 > min_dist2)) return 0.0;
    const double d = std::sqrt(d2);
    const double ndot = n.x * dx + n.y * dy + n.z * dz;
    return (area * kInvFourPi) * ndot / (d2 * d);
}

/// Barill et al. (2018) 2 次多重極展開（ダイポール + 四重極 + 八重極）による遠方近似評価。
inline double multipole_winding_number(const MultipoleMoments& m, const geom::Vec3d& q) noexcept {
    const double vx = m.p_tilde.x - q.x;
    const double vy = m.p_tilde.y - q.y;
    const double vz = m.p_tilde.z - q.z;
    const double d2 = vx * vx + vy * vy + vz * vz;
    if (!(d2 > 0.0)) return 0.0;
    const double inv_d = 1.0 / std::sqrt(d2);
    const double inv_d3 = inv_d / d2;
    const double inv_d5 = inv_d3 / d2;
    const double inv_d7 = inv_d5 / d2;

    const double vx2 = vx * vx, vy2 = vy * vy, vz2 = vz * vz;

    // 0 次（ダイポール）
    const double dipole = (m.n_tilde.x * vx + m.n_tilde.y * vy + m.n_tilde.z * vz) * inv_d3;

    // 1 次（四重極）
    const double vqv = m.q_sym[0] * vx2 + m.q_sym[1] * vy2 + m.q_sym[2] * vz2 +
                       m.q_sym[3] * vx * vy + m.q_sym[4] * vx * vz + m.q_sym[5] * vy * vz;
    const double quad = m.q_trace * inv_d3 - 3.0 * vqv * inv_d5;

    // 2 次（八重極）
    const double oct_l = (m.oct_lin.x * vx + m.oct_lin.y * vy + m.oct_lin.z * vz) * inv_d5;
    const double oct_c = m.oct_cub[0] * vx2 * vx + m.oct_cub[1] * vx2 * vy +
                         m.oct_cub[2] * vx2 * vz + m.oct_cub[3] * vx * vy2 +
                         m.oct_cub[4] * vx * vy * vz + m.oct_cub[5] * vx * vz2 +
                         m.oct_cub[6] * vy2 * vy + m.oct_cub[7] * vy2 * vz +
                         m.oct_cub[8] * vy * vz2 + m.oct_cub[9] * vz2 * vz;
    const double oct = oct_l + 7.5 * oct_c * inv_d7;

    return (dipole + quad + oct) * kInvFourPi;
}

}  // namespace krisite::gwn

#endif  // KRISITE_GWN_SOLID_ANGLE_HPP
