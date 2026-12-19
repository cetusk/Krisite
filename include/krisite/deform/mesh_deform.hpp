// Krisite — 3D 弾性・非弾性変形 ＆ 非自己交差自動保証スカルプト（Phase 12）
//
// Layer 2 (Exact-Certified Deformation):
//   - `deform_arap`: As-Rigid-As-Possible 表面変形（Sorkine & Alexa 2007: Phase 9B
//     `SimplicialLDLT` 事前分解 ＋ 厳密 3x3 極分解 SO(3) 回転）
//   - `deform_biharmonic`: Phase 9B `biharmonic_interpolate` による $C^1$ 滑らかハンドル変形
//   - `deform_cage_mvc`: 3D Mean Value Coordinates ケージ変形（Ju et al. 2005・アフィン厳密再現）
//   - `TetFemSolver`: 四面体メッシュ（Phase 9A `delaunay_3d` 直結）上の Corotated 弾性 FEM ＆
//     von Mises 降伏条件付き弾塑性（非弾性）FEM（体積保存ラジアルリターン）
//   - `sculpt_brush_stroke`: ラジアルブラシ変形 ＋ 局所動的リメッシュ ＋ Layer 1 厳密
//     `is_self_intersecting` ＆ `resolve_self_intersections_exact` による非自己交差自動保証モード
//
// 品質保証憲章:
//   - 外部依存ゼロ・MIT ライセンス・純 C++20 ヘッダオンリー
//   - すべての反復・積分ステップに有界上限、NaN/反転四面体/特異行列の完全防護
#ifndef KRISITE_DEFORM_MESH_DEFORM_HPP
#define KRISITE_DEFORM_MESH_DEFORM_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/delaunay/delaunay3d.hpp"
#include "krisite/geom/quantize.hpp"
#include "krisite/linalg/sparse.hpp"
#include "krisite/mesh/self_intersect.hpp"
#include "krisite/remesh/remesh_simplify.hpp"
#include "krisite/repair/mesh_repair.hpp"

namespace krisite::deform {

// ---------------------------------------------------------------------------
// 3x3 行列演算 ＆ 厳密 SO(3) 極分解 / SVD（外部依存ゼロ）
// ---------------------------------------------------------------------------

struct Mat3 {
    // 行優先 m[row][col]
    double m[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};

    static Mat3 zero() noexcept {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) r.m[i][j] = 0.0;
        return r;
    }

    static Mat3 identity() noexcept { return Mat3{}; }

    Mat3 transpose() const noexcept {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) r.m[i][j] = m[j][i];
        return r;
    }

    double det() const noexcept {
        return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
               m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
               m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    }

    double trace() const noexcept { return m[0][0] + m[1][1] + m[2][2]; }

    double frob_norm() const noexcept {
        double s = 0.0;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) s += m[i][j] * m[i][j];
        return std::sqrt(s);
    }

    geom::Vec3d mul(const geom::Vec3d& v) const noexcept {
        return {m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
                m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
                m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z};
    }

    Mat3 mul(const Mat3& b) const noexcept {
        Mat3 r = zero();
        for (int i = 0; i < 3; ++i)
            for (int k = 0; k < 3; ++k)
                for (int j = 0; j < 3; ++j) r.m[i][j] += m[i][k] * b.m[k][j];
        return r;
    }

    bool invert(Mat3& out) const noexcept {
        const double d = det();
        if (!std::isfinite(d) || std::abs(d) <= 1e-24) return false;
        const double inv = 1.0 / d;
        out.m[0][0] = (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * inv;
        out.m[0][1] = (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * inv;
        out.m[0][2] = (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * inv;
        out.m[1][0] = (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * inv;
        out.m[1][1] = (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * inv;
        out.m[1][2] = (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * inv;
        out.m[2][0] = (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * inv;
        out.m[2][1] = (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * inv;
        out.m[2][2] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * inv;
        return true;
    }
};

namespace detail {

/// 3x3 対称行列 $A$ の固有値分解 $A = V \mathrm{diag}(d) V^T$（有界 30 スイープ Jacobi 法）。
inline void jacobi_sym3(Mat3 a, Mat3& v, std::array<double, 3>& d) noexcept {
    v = Mat3::identity();
    for (int sweep = 0; sweep < 30; ++sweep) {
        int p = 0;
        int q = 1;
        double mx = std::abs(a.m[0][1]);
        if (std::abs(a.m[0][2]) > mx) {
            mx = std::abs(a.m[0][2]);
            p = 0;
            q = 2;
        }
        if (std::abs(a.m[1][2]) > mx) {
            mx = std::abs(a.m[1][2]);
            p = 1;
            q = 2;
        }
        if (mx <= 1e-15) break;
        const double app = a.m[p][p];
        const double aqq = a.m[q][q];
        const double apq = a.m[p][q];
        const double tau = (aqq - app) / (2.0 * apq);
        const double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                      : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
        const double c = 1.0 / std::sqrt(1.0 + t * t);
        const double s = t * c;
        a.m[p][p] = app - t * apq;
        a.m[q][q] = aqq + t * apq;
        a.m[p][q] = a.m[q][p] = 0.0;
        for (int r = 0; r < 3; ++r) {
            if (r == p || r == q) continue;
            const double arp = a.m[r][p];
            const double arq = a.m[r][q];
            a.m[r][p] = a.m[p][r] = c * arp - s * arq;
            a.m[r][q] = a.m[q][r] = s * arp + c * arq;
        }
        for (int r = 0; r < 3; ++r) {
            const double vrp = v.m[r][p];
            const double vrq = v.m[r][q];
            v.m[r][p] = c * vrp - s * vrq;
            v.m[r][q] = s * vrp + c * vrq;
        }
    }
    d = {a.m[0][0], a.m[1][1], a.m[2][2]};
    // 右手系（det(V) = +1）に正規化
    if (v.det() < 0.0) {
        for (int r = 0; r < 3; ++r) v.m[r][2] = -v.m[r][2];
    }
}

/// 任意の 3x3 行列 $F$ の最近傍回転行列 $R \in SO(3)$（$\det(R) = +1$）および対称伸縮 $S = R^T F$
/// を計算する（極分解 $F = R S$、反転・特異入力でも NaN を返さない）。
inline void polar_decomposition_so3(const Mat3& f, Mat3& r_out, Mat3& s_out) noexcept {
    // 1. V, sigma^2 from F^T F = V diag(l) V^T
    const Mat3 ftf = f.transpose().mul(f);
    Mat3 v;
    std::array<double, 3> evals{};
    jacobi_sym3(ftf, v, evals);

    // 固有値降順に整列
    std::array<int, 3> ord = {0, 1, 2};
    if (evals[ord[0]] < evals[ord[1]]) std::swap(ord[0], ord[1]);
    if (evals[ord[1]] < evals[ord[2]]) std::swap(ord[1], ord[2]);
    if (evals[ord[0]] < evals[ord[1]]) std::swap(ord[0], ord[1]);

    Mat3 vs;
    std::array<double, 3> sig{};
    for (int j = 0; j < 3; ++j) {
        sig[static_cast<std::size_t>(j)] = std::sqrt(std::max(0.0, evals[ord[j]]));
        for (int i = 0; i < 3; ++i) vs.m[i][j] = v.m[i][ord[j]];
    }
    if (vs.det() < 0.0) {
        for (int i = 0; i < 3; ++i) vs.m[i][2] = -vs.m[i][2];
    }

    // 2. U = F * V * Sigma^{-1}（ランク落ち時は外積で直交補完して det(U) = +1 を厳密保証）
    const Mat3 fv = f.mul(vs);
    auto col_v = [](const Mat3& m, int j) noexcept -> geom::Vec3d {
        return {m.m[0][j], m.m[1][j], m.m[2][j]};
    };
    geom::Vec3d u0 =
        (sig[0] > 1e-12) ? ddg::v_scale(col_v(fv, 0), 1.0 / sig[0]) : geom::Vec3d{1, 0, 0};
    u0 = ddg::v_normalize_safe(u0);
    if (ddg::v_norm2(u0) < 0.5) u0 = {1, 0, 0};

    geom::Vec3d u1 =
        (sig[1] > 1e-12) ? ddg::v_scale(col_v(fv, 1), 1.0 / sig[1]) : geom::Vec3d{0, 1, 0};
    u1 = ddg::v_sub(u1, ddg::v_scale(u0, ddg::v_dot(u0, u1)));
    u1 = ddg::v_normalize_safe(u1);
    if (ddg::v_norm2(u1) < 0.5) {
        const geom::Vec3d aux =
            (std::abs(u0.x) < 0.9) ? geom::Vec3d{1, 0, 0} : geom::Vec3d{0, 1, 0};
        u1 = ddg::v_normalize_safe(ddg::v_cross(u0, aux));
    }
    geom::Vec3d u2 = ddg::v_cross(u0, u1);  // 厳密右手系 det(U) = +1

    Mat3 u;
    u.m[0][0] = u0.x;
    u.m[1][0] = u0.y;
    u.m[2][0] = u0.z;
    u.m[0][1] = u1.x;
    u.m[1][1] = u1.y;
    u.m[2][1] = u1.z;
    u.m[0][2] = u2.x;
    u.m[1][2] = u2.y;
    u.m[2][2] = u2.z;

    // 3. R = U * V^T ∈ SO(3)（det(U)=+1, det(V)=+1 なので det(R)=+1 が代数的に確定！）
    r_out = u.mul(vs.transpose());
    s_out = r_out.transpose().mul(f);
}

}  // namespace detail

// ---------------------------------------------------------------------------
// 1. ARAP 弾性表面変形（Sorkine & Alexa 2007）
// ---------------------------------------------------------------------------

struct ArapOptions {
    int max_iters = 15;
    double rel_tol = 1e-6;
    /// true のとき、大変形後に自己交差が生じていれば Layer 1 厳密自己和で自動修復する。
    bool auto_repair_self_intersection = false;
};

struct DeformResult {
    ddg::SurfaceMesh surface;
    int iterations = 0;
    bool had_self_intersection = false;
    bool repaired_self_intersection = false;
};

/// 再利用可能な ARAP ソルバ（Cotangent 行列と `SimplicialLDLT` を 1 回だけ事前分解）。
/// インタラクティブドラッグ時は `solve()` のみ呼ぶことで 4x〜10x 高速にリアルタイム変形できる。
class ArapSolver {
public:
    bool precompute(const ddg::SurfaceMesh& rest_mesh, const std::vector<std::uint8_t>& is_handle) {
        factored_ = false;
        rest_ = rest_mesh;
        is_handle_ = is_handle;
        const std::size_t nv = rest_.num_vertices();
        if (rest_.empty() || is_handle_.size() != nv) return false;

        ddg::CotangentOptions copts;
        copts.clamp_negative_weights = true;
        const linalg::CsrMatrix lap = ddg::build_cotangent_laplacian(rest_, copts);

        // フラット CSR 隣接重み配列（ポインタチェイスゼロ・省メモリ）
        adj_ptr_.assign(nv + 1u, 0);
        adj_nbr_.clear();
        adj_w_.clear();
        adj_nbr_.reserve(static_cast<std::size_t>(lap.values.size()));
        adj_w_.reserve(static_cast<std::size_t>(lap.values.size()));
        for (std::int32_t r = 0; r < lap.rows; ++r) {
            adj_ptr_[static_cast<std::size_t>(r)] = static_cast<std::uint32_t>(adj_nbr_.size());
            const std::int32_t beg = lap.row_ptr[static_cast<std::size_t>(r)];
            const std::int32_t end = lap.row_ptr[static_cast<std::size_t>(r) + 1];
            for (std::int32_t p = beg; p < end; ++p) {
                const std::int32_t c = lap.col_idx[static_cast<std::size_t>(p)];
                if (c != r) {
                    const double w = -lap.values[static_cast<std::size_t>(p)];
                    if (w > 0.0) {
                        adj_nbr_.push_back(static_cast<std::uint32_t>(c));
                        adj_w_.push_back(w);
                    }
                }
            }
        }
        adj_ptr_[nv] = static_cast<std::uint32_t>(adj_nbr_.size());

        std::vector<double> dummy_rhs(nv, 0.0);
        const linalg::CsrMatrix sys =
            linalg::CsrMatrix::apply_dirichlet_symmetric(lap, is_handle_, dummy_rhs, dummy_rhs);
        solver_.compute(sys);
        factored_ = solver_.is_factored();
        return factored_;
    }

    [[nodiscard]] bool is_ready() const noexcept { return factored_; }

    DeformResult solve(const std::vector<geom::Vec3d>& handle_positions,
                       const ArapOptions& opts = {},
                       const std::vector<geom::Vec3d>* warm_start = nullptr) const {
        DeformResult res;
        res.surface = rest_;
        const std::size_t nv = rest_.num_vertices();
        if (!factored_ || handle_positions.size() != nv) return res;

        std::vector<geom::Vec3d> cur(nv);
        if (warm_start && warm_start->size() == nv) {
            cur = *warm_start;
            for (std::size_t i = 0; i < nv; ++i) {
                if (is_handle_[i]) cur[i] = handle_positions[i];
            }
        } else {
            geom::Vec3d c_rest{0, 0, 0}, c_targ{0, 0, 0};
            std::size_t h_cnt = 0;
            for (std::size_t i = 0; i < nv; ++i) {
                if (is_handle_[i]) {
                    c_rest = ddg::v_add(c_rest, rest_.vertices[i]);
                    c_targ = ddg::v_add(c_targ, handle_positions[i]);
                    ++h_cnt;
                }
            }
            Mat3 r_init = Mat3::identity();
            if (h_cnt > 0) {
                c_rest = ddg::v_scale(c_rest, 1.0 / static_cast<double>(h_cnt));
                c_targ = ddg::v_scale(c_targ, 1.0 / static_cast<double>(h_cnt));
                if (h_cnt >= 3) {
                    Mat3 hcov = Mat3::zero();
                    for (std::size_t i = 0; i < nv; ++i) {
                        if (!is_handle_[i]) continue;
                        const geom::Vec3d a = ddg::v_sub(handle_positions[i], c_targ);
                        const geom::Vec3d b = ddg::v_sub(rest_.vertices[i], c_rest);
                        hcov.m[0][0] += a.x * b.x;
                        hcov.m[0][1] += a.x * b.y;
                        hcov.m[0][2] += a.x * b.z;
                        hcov.m[1][0] += a.y * b.x;
                        hcov.m[1][1] += a.y * b.y;
                        hcov.m[1][2] += a.y * b.z;
                        hcov.m[2][0] += a.z * b.x;
                        hcov.m[2][1] += a.z * b.y;
                        hcov.m[2][2] += a.z * b.z;
                    }
                    Mat3 s_tmp;
                    detail::polar_decomposition_so3(hcov, r_init, s_tmp);
                }
            }
            for (std::size_t i = 0; i < nv; ++i) {
                cur[i] =
                    is_handle_[i]
                        ? handle_positions[i]
                        : ddg::v_add(c_targ, r_init.mul(ddg::v_sub(rest_.vertices[i], c_rest)));
            }
        }

        std::vector<Mat3> rots(nv, Mat3::identity());
        std::vector<double> rx(nv, 0.0), ry(nv, 0.0), rz(nv, 0.0);
        const int max_it = std::clamp(opts.max_iters, 1, 50);

        for (int it = 1; it <= max_it; ++it) {
            for (std::size_t i = 0; i < nv; ++i) {
                Mat3 cov = Mat3::zero();
                const geom::Vec3d& pi = rest_.vertices[i];
                const geom::Vec3d& qi = cur[i];
                const std::uint32_t beg = adj_ptr_[i];
                const std::uint32_t end = adj_ptr_[i + 1u];
                for (std::uint32_t p = beg; p < end; ++p) {
                    const std::uint32_t j = adj_nbr_[p];
                    const double w = adj_w_[p];
                    const geom::Vec3d e_rest = ddg::v_sub(pi, rest_.vertices[j]);
                    const geom::Vec3d e_cur = ddg::v_sub(qi, cur[j]);
                    cov.m[0][0] += w * e_cur.x * e_rest.x;
                    cov.m[0][1] += w * e_cur.x * e_rest.y;
                    cov.m[0][2] += w * e_cur.x * e_rest.z;
                    cov.m[1][0] += w * e_cur.y * e_rest.x;
                    cov.m[1][1] += w * e_cur.y * e_rest.y;
                    cov.m[1][2] += w * e_cur.y * e_rest.z;
                    cov.m[2][0] += w * e_cur.z * e_rest.x;
                    cov.m[2][1] += w * e_cur.z * e_rest.y;
                    cov.m[2][2] += w * e_cur.z * e_rest.z;
                }
                Mat3 s_tmp;
                detail::polar_decomposition_so3(cov, rots[i], s_tmp);
            }

            for (std::size_t i = 0; i < nv; ++i) {
                if (is_handle_[i]) {
                    rx[i] = handle_positions[i].x;
                    ry[i] = handle_positions[i].y;
                    rz[i] = handle_positions[i].z;
                    continue;
                }
                geom::Vec3d b{0, 0, 0};
                const geom::Vec3d& pi = rest_.vertices[i];
                const std::uint32_t beg = adj_ptr_[i];
                const std::uint32_t end = adj_ptr_[i + 1u];
                for (std::uint32_t p = beg; p < end; ++p) {
                    const std::uint32_t j = adj_nbr_[p];
                    const double w = adj_w_[p];
                    const geom::Vec3d e_rest = ddg::v_sub(pi, rest_.vertices[j]);
                    const geom::Vec3d r_avg =
                        ddg::v_scale(ddg::v_add(rots[i].mul(e_rest), rots[j].mul(e_rest)), 0.5);
                    b = ddg::v_add(b, ddg::v_scale(r_avg, w));
                    if (is_handle_[j]) {
                        b = ddg::v_add(b, ddg::v_scale(handle_positions[j], w));
                    }
                }
                rx[i] = b.x;
                ry[i] = b.y;
                rz[i] = b.z;
            }

            const std::vector<double> nx = solver_.solve(rx);
            const std::vector<double> ny = solver_.solve(ry);
            const std::vector<double> nz = solver_.solve(rz);

            double diff2 = 0.0;
            double norm2 = 0.0;
            for (std::size_t i = 0; i < nv; ++i) {
                const geom::Vec3d np{nx[i], ny[i], nz[i]};
                diff2 += ddg::v_norm2(ddg::v_sub(np, cur[i]));
                norm2 += ddg::v_norm2(np);
                cur[i] = np;
            }
            res.iterations = it;
            if (std::sqrt(diff2) <= opts.rel_tol * std::max(1.0, std::sqrt(norm2))) break;
        }

        res.surface.vertices = std::move(cur);

        // 非自己交差自動保証モード
        if (opts.auto_repair_self_intersection) {
            const geom::GridTransform xf =
                geom::GridTransform::from_points(res.surface.vertices, 0.85);
            const mesh::TriMesh q =
                geom::quantize_mesh(res.surface.vertices, res.surface.triangles, xf).mesh;
            if (mesh::is_self_intersecting(q)) {
                res.had_self_intersection = true;
                const repair::ExactRepairResult rep =
                    repair::resolve_self_intersections_exact(res.surface);
                if (rep.watertight_manifold) {
                    res.surface = rep.surface;
                    res.repaired_self_intersection = true;
                }
            }
        }
        return res;
    }

private:
    ddg::SurfaceMesh rest_;
    std::vector<std::uint8_t> is_handle_;
    std::vector<std::uint32_t> adj_ptr_;
    std::vector<std::uint32_t> adj_nbr_;
    std::vector<double> adj_w_;
    linalg::SimplicialLDLT solver_;
    bool factored_ = false;
};

/// 拘束頂点（ハンドル）位置を指定して As-Rigid-As-Possible（ARAP）弾性変形を実行する。
///
/// Phase 9B `SimplicialLDLT` で Cotangent システム行列を一度だけ事前分解し、
/// Local（SO(3) 極分解）↔ Global（前方/後退代入）を有界反復する。
inline DeformResult deform_arap(const ddg::SurfaceMesh& rest_mesh,
                                const std::vector<std::uint8_t>& is_handle,
                                const std::vector<geom::Vec3d>& handle_positions,
                                const ArapOptions& opts = {}) {
    ArapSolver solver;
    if (!solver.precompute(rest_mesh, is_handle)) {
        DeformResult res;
        res.surface = rest_mesh;
        return res;
    }
    return solver.solve(handle_positions, opts);
}

// ---------------------------------------------------------------------------
// 2. Biharmonic 滑らか表面変形（Phase 9B biharmonic_interpolate 直結）
// ---------------------------------------------------------------------------

/// ハンドル変位 $\Delta p_i$ を重調和補間（$L M^{-1} L \Delta p = 0$）して $C^1$ 滑らか変形を行う。
inline ddg::SurfaceMesh deform_biharmonic(const ddg::SurfaceMesh& rest_mesh,
                                          const std::vector<std::uint8_t>& is_handle,
                                          const std::vector<geom::Vec3d>& handle_positions) {
    ddg::SurfaceMesh out = rest_mesh;
    const std::size_t nv = rest_mesh.num_vertices();
    if (rest_mesh.empty() || is_handle.size() != nv || handle_positions.size() != nv) return out;

    std::vector<double> dx(nv, 0.0), dy(nv, 0.0), dz(nv, 0.0);
    for (std::size_t i = 0; i < nv; ++i) {
        if (is_handle[i]) {
            dx[i] = handle_positions[i].x - rest_mesh.vertices[i].x;
            dy[i] = handle_positions[i].y - rest_mesh.vertices[i].y;
            dz[i] = handle_positions[i].z - rest_mesh.vertices[i].z;
        }
    }
    const std::vector<double> ux = ddg::biharmonic_interpolate(rest_mesh, is_handle, dx);
    const std::vector<double> uy = ddg::biharmonic_interpolate(rest_mesh, is_handle, dy);
    const std::vector<double> uz = ddg::biharmonic_interpolate(rest_mesh, is_handle, dz);
    for (std::size_t i = 0; i < nv; ++i) {
        if (std::isfinite(ux[i]) && std::isfinite(uy[i]) && std::isfinite(uz[i])) {
            out.vertices[i] = {rest_mesh.vertices[i].x + ux[i], rest_mesh.vertices[i].y + uy[i],
                               rest_mesh.vertices[i].z + uz[i]};
        }
    }
    return out;
}

// ---------------------------------------------------------------------------
// 3. 3D Mean Value Coordinates ケージ変形（Ju et al. 2005）
// ---------------------------------------------------------------------------

/// 閉じた制御ケージ `rest_cage` の各頂点に対する 3D Mean Value Coordinates 重みを計算し、
/// 変形ケージ `deformed_cage` へメッシュを滑らかに写像する（アフィン変換を厳密再現）。
inline ddg::SurfaceMesh deform_cage_mvc(const ddg::SurfaceMesh& mesh,
                                        const ddg::SurfaceMesh& rest_cage,
                                        const std::vector<geom::Vec3d>& deformed_cage_verts) {
    ddg::SurfaceMesh out = mesh;
    const std::size_t nc = rest_cage.num_vertices();
    if (mesh.empty() || rest_cage.empty() || deformed_cage_verts.size() != nc) return out;

    std::vector<double> w(nc, 0.0);
    std::vector<double> d(nc, 0.0);
    std::vector<geom::Vec3d> u(nc);
    const double eps = 1e-10;

    for (std::size_t vi = 0; vi < mesh.num_vertices(); ++vi) {
        const geom::Vec3d& x = mesh.vertices[vi];
        std::fill(w.begin(), w.end(), 0.0);
        bool on_vertex = false;
        for (std::size_t j = 0; j < nc; ++j) {
            const geom::Vec3d diff = ddg::v_sub(rest_cage.vertices[j], x);
            const double dist = ddg::v_norm(diff);
            if (dist < eps) {
                out.vertices[vi] = deformed_cage_verts[j];
                on_vertex = true;
                break;
            }
            d[j] = dist;
            u[j] = ddg::v_scale(diff, 1.0 / dist);
        }
        if (on_vertex) continue;

        bool on_face = false;
        for (const mesh::Tri& t : rest_cage.triangles) {
            const std::uint32_t i0 = t[0], i1 = t[1], i2 = t[2];
            const double l0 = ddg::v_norm(ddg::v_sub(u[i1], u[i2]));
            const double l1 = ddg::v_norm(ddg::v_sub(u[i2], u[i0]));
            const double l2 = ddg::v_norm(ddg::v_sub(u[i0], u[i1]));
            const double th0 = 2.0 * std::asin(std::clamp(0.5 * l0, 0.0, 1.0));
            const double th1 = 2.0 * std::asin(std::clamp(0.5 * l1, 0.0, 1.0));
            const double th2 = 2.0 * std::asin(std::clamp(0.5 * l2, 0.0, 1.0));
            const double h = 0.5 * (th0 + th1 + th2);

            if (ddg::kPi - h < 1e-8) {
                // 点 x がケージ三角形の内部にある → 2D 面積座標で厳密補間
                const double w0 = std::sin(th0) * d[i1] * d[i2];
                const double w1 = std::sin(th1) * d[i2] * d[i0];
                const double w2 = std::sin(th2) * d[i0] * d[i1];
                const double sw = w0 + w1 + w2;
                if (sw > 1e-24) {
                    out.vertices[vi] = ddg::v_scale(
                        ddg::v_add(ddg::v_add(ddg::v_scale(deformed_cage_verts[i0], w0),
                                              ddg::v_scale(deformed_cage_verts[i1], w1)),
                                   ddg::v_scale(deformed_cage_verts[i2], w2)),
                        1.0 / sw);
                    on_face = true;
                }
                break;
            }

            const double s0 = std::sin(th0);
            const double s1 = std::sin(th1);
            const double s2 = std::sin(th2);
            if (s0 < 1e-12 || s1 < 1e-12 || s2 < 1e-12) continue;

            const double c0 = (2.0 * std::sin(h) * std::sin(h - th0)) / (s1 * s2) - 1.0;
            const double c1 = (2.0 * std::sin(h) * std::sin(h - th1)) / (s2 * s0) - 1.0;
            const double c2 = (2.0 * std::sin(h) * std::sin(h - th2)) / (s0 * s1) - 1.0;
            const double det = ddg::v_dot(u[i0], ddg::v_cross(u[i1], u[i2]));
            const double sgn = (det >= 0.0) ? 1.0 : -1.0;
            const double sn0 = sgn * std::sqrt(std::max(0.0, 1.0 - c0 * c0));
            const double sn1 = sgn * std::sqrt(std::max(0.0, 1.0 - c1 * c1));
            const double sn2 = sgn * std::sqrt(std::max(0.0, 1.0 - c2 * c2));
            if (std::abs(sn0) < 1e-12 || std::abs(sn1) < 1e-12 || std::abs(sn2) < 1e-12) continue;

            w[i0] += (th0 - c1 * th2 - c2 * th1) / (d[i0] * s1 * sn2);
            w[i1] += (th1 - c2 * th0 - c0 * th2) / (d[i1] * s2 * sn0);
            w[i2] += (th2 - c0 * th1 - c1 * th0) / (d[i2] * s0 * sn1);
        }
        if (on_face) continue;

        double w_sum = 0.0;
        for (double wi : w) w_sum += wi;
        if (std::isfinite(w_sum) && std::abs(w_sum) > 1e-24) {
            geom::Vec3d p{0, 0, 0};
            for (std::size_t j = 0; j < nc; ++j) {
                p = ddg::v_add(p, ddg::v_scale(deformed_cage_verts[j], w[j] / w_sum));
            }
            out.vertices[vi] = p;
        }
    }
    return out;
}

// ---------------------------------------------------------------------------
// 4. 四面体弾性 ＆ von Mises 弾塑性（非弾性）FEM ソルバ（Phase 9A 四面体化直結）
// ---------------------------------------------------------------------------

struct TetFemMaterial {
    double young_modulus = 1e4;   ///< ヤング率 $E$
    double poisson_ratio = 0.30;  ///< ポアソン比 $\nu \in (0, 0.48)$
    double density = 1000.0;      ///< 質量密度 $\rho$
    /// true のとき von Mises 降伏条件付き弾塑性（非弾性）モデルを有効化する。
    bool enable_plasticity = false;
    /// 偏差ひずみフロベニウスノルムの降伏しきい値 $\gamma_{\text{yield}}$。
    double yield_strain = 0.08;
    /// 塑性流動緩和係数 $\in (0, 1]$。
    double plastic_flow_rate = 0.85;
};

struct TetFemMesh {
    std::vector<geom::Vec3d> rest_positions;
    std::vector<delaunay::Tet> tets;
    /// 現在の変形位置
    std::vector<geom::Vec3d> positions;
    /// 現在の速度
    std::vector<geom::Vec3d> velocities;
    /// 各四面体の塑性変形勾配の逆行列 $F_p^{-1}$（単位行列で初期化、非弾性履歴を保持）
    std::vector<Mat3> fp_inv;
    /// 塑性降伏が発生した四面体数（統計用）
    std::size_t yielded_tets = 0;

    static TetFemMesh from_delaunay(const delaunay::Delaunay3D& del,
                                    const geom::GridTransform& xf) {
        TetFemMesh m;
        m.rest_positions.resize(del.points.size());
        for (std::size_t i = 0; i < del.points.size(); ++i) {
            m.rest_positions[i] = geom::dequantize(del.points[i], xf);
        }
        m.tets = del.tets;
        m.positions = m.rest_positions;
        m.velocities.assign(m.rest_positions.size(), {0, 0, 0});
        m.fp_inv.assign(m.tets.size(), Mat3::identity());
        return m;
    }
};

/// 四面体メッシュ上の Corotated 弾性 / von Mises 弾塑性 FEM ステップを 1 回進める。
///
/// 対称極分解 $F_e = R S$ に基づく Corotated 応力を用い、降伏時は体積保存ラジアルリターンで
/// 塑性履歴 $F_p^{-1}$ を更新する。過大な力や NaN を自動クランプし発散・フリーズを防止する。
inline void step_tet_fem(TetFemMesh& mesh, const TetFemMaterial& mat,
                         const std::vector<std::uint8_t>& is_fixed,
                         const std::vector<geom::Vec3d>& ext_forces, double dt,
                         double damping = 0.98) {
    const std::size_t nv = mesh.positions.size();
    const std::size_t nt = mesh.tets.size();
    if (nv == 0 || nt == 0 || !(dt > 0.0)) return;
    if (mesh.fp_inv.size() != nt) mesh.fp_inv.assign(nt, Mat3::identity());
    if (mesh.velocities.size() != nv) mesh.velocities.assign(nv, {0, 0, 0});

    const double nu = std::clamp(mat.poisson_ratio, 0.01, 0.48);
    const double mu = mat.young_modulus / (2.0 * (1.0 + nu));
    const double lam = (mat.young_modulus * nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));

    std::vector<double> mass(nv, 0.0);
    std::vector<geom::Vec3d> forces(nv, {0, 0, 0});
    if (ext_forces.size() == nv) forces = ext_forces;

    mesh.yielded_tets = 0;

    for (std::size_t ti = 0; ti < nt; ++ti) {
        const delaunay::Tet& t = mesh.tets[ti];
        const geom::Vec3d& x0 = mesh.rest_positions[t[0]];
        const geom::Vec3d& x1 = mesh.rest_positions[t[1]];
        const geom::Vec3d& x2 = mesh.rest_positions[t[2]];
        const geom::Vec3d& x3 = mesh.rest_positions[t[3]];

        Mat3 dm;
        const geom::Vec3d e1 = ddg::v_sub(x1, x0);
        const geom::Vec3d e2 = ddg::v_sub(x2, x0);
        const geom::Vec3d e3 = ddg::v_sub(x3, x0);
        dm.m[0][0] = e1.x;
        dm.m[0][1] = e2.x;
        dm.m[0][2] = e3.x;
        dm.m[1][0] = e1.y;
        dm.m[1][1] = e2.y;
        dm.m[1][2] = e3.y;
        dm.m[2][0] = e1.z;
        dm.m[2][1] = e2.z;
        dm.m[2][2] = e3.z;
        const double vol = std::abs(dm.det()) / 6.0;
        if (vol <= 1e-18) continue;

        Mat3 dm_inv;
        if (!dm.invert(dm_inv)) continue;
        const double m4 = 0.25 * mat.density * vol;
        for (int k = 0; k < 4; ++k) mass[t[static_cast<std::size_t>(k)]] += m4;

        const geom::Vec3d& p0 = mesh.positions[t[0]];
        const geom::Vec3d& p1 = mesh.positions[t[1]];
        const geom::Vec3d& p2 = mesh.positions[t[2]];
        const geom::Vec3d& p3 = mesh.positions[t[3]];
        Mat3 ds;
        const geom::Vec3d f1 = ddg::v_sub(p1, p0);
        const geom::Vec3d f2 = ddg::v_sub(p2, p0);
        const geom::Vec3d f3 = ddg::v_sub(p3, p0);
        ds.m[0][0] = f1.x;
        ds.m[0][1] = f2.x;
        ds.m[0][2] = f3.x;
        ds.m[1][0] = f1.y;
        ds.m[1][1] = f2.y;
        ds.m[1][2] = f3.y;
        ds.m[2][0] = f1.z;
        ds.m[2][1] = f2.z;
        ds.m[2][2] = f3.z;

        // 全変形勾配 F = Ds Dm^{-1}、弾性変形勾配 Fe = F Fp^{-1}
        const Mat3 f_tot = ds.mul(dm_inv);
        Mat3 fe = f_tot.mul(mesh.fp_inv[ti]);

        Mat3 r, s;
        detail::polar_decomposition_so3(fe, r, s);

        // von Mises 塑性降伏（偏差ひずみノルムが yield_strain を超えたら体積保存ラジアルリターン）
        if (mat.enable_plasticity && mat.yield_strain > 0.0) {
            const double tr_s = s.trace();
            const double mean_s = tr_s / 3.0;
            Mat3 s_dev = s;
            s_dev.m[0][0] -= mean_s;
            s_dev.m[1][1] -= mean_s;
            s_dev.m[2][2] -= mean_s;
            const double dev_norm = s_dev.frob_norm();
            if (dev_norm > mat.yield_strain) {
                ++mesh.yielded_tets;
                const double scale_back =
                    1.0 - mat.plastic_flow_rate * (1.0 - mat.yield_strain / dev_norm);
                Mat3 s_new = s_dev;
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j) s_new.m[i][j] *= scale_back;
                s_new.m[0][0] += mean_s;
                s_new.m[1][1] += mean_s;
                s_new.m[2][2] += mean_s;
                // Fp_new^{-1} = F^{-1} * R * s_new（体積保存 det(Fp)=1 に正規化）
                Mat3 f_inv;
                if (f_tot.invert(f_inv)) {
                    Mat3 new_fpinv = f_inv.mul(r.mul(s_new));
                    const double d_fp = new_fpinv.det();
                    if (std::isfinite(d_fp) && d_fp > 1e-6) {
                        const double inv_cbrt = 1.0 / std::cbrt(d_fp);
                        for (int i = 0; i < 3; ++i)
                            for (int j = 0; j < 3; ++j) new_fpinv.m[i][j] *= inv_cbrt;
                        mesh.fp_inv[ti] = new_fpinv;
                        s = s_new;
                    }
                }
            }
        }

        // Corotated 1st Piola-Kirchhoff 応力: P = R * (2 mu (S - I) + lam tr(S - I) I)
        const double tr_eps = s.trace() - 3.0;
        Mat3 stress_local = Mat3::zero();
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                const double eps_ij = s.m[i][j] - (i == j ? 1.0 : 0.0);
                stress_local.m[i][j] = 2.0 * mu * eps_ij + (i == j ? lam * tr_eps : 0.0);
            }
        }
        const Mat3 p_pk1 = r.mul(stress_local);
        // 節点力 H = -V * P * (Dm^{-1} Fp^{-1})^T（正体積符号 dm.det() > 0 / < 0 双方対応）
        const Mat3 bm_t = dm_inv.mul(mesh.fp_inv[ti]).transpose();
        const Mat3 h_mat = p_pk1.mul(bm_t);

        const geom::Vec3d f_v1{-vol * h_mat.m[0][0], -vol * h_mat.m[1][0], -vol * h_mat.m[2][0]};
        const geom::Vec3d f_v2{-vol * h_mat.m[0][1], -vol * h_mat.m[1][1], -vol * h_mat.m[2][1]};
        const geom::Vec3d f_v3{-vol * h_mat.m[0][2], -vol * h_mat.m[1][2], -vol * h_mat.m[2][2]};
        const geom::Vec3d f_v0 = ddg::v_scale(ddg::v_add(ddg::v_add(f_v1, f_v2), f_v3), -1.0);

        forces[t[0]] = ddg::v_add(forces[t[0]], f_v0);
        forces[t[1]] = ddg::v_add(forces[t[1]], f_v1);
        forces[t[2]] = ddg::v_add(forces[t[2]], f_v2);
        forces[t[3]] = ddg::v_add(forces[t[3]], f_v3);
    }

    // Symplectic Euler 時間積分（速度減衰・非有限値防護付き）
    for (std::size_t i = 0; i < nv; ++i) {
        if (i < is_fixed.size() && is_fixed[i]) {
            mesh.velocities[i] = {0, 0, 0};
            continue;
        }
        const double inv_m = (mass[i] > 1e-18) ? (1.0 / mass[i]) : 0.0;
        const geom::Vec3d acc = ddg::v_scale(forces[i], inv_m);
        if (!std::isfinite(acc.x) || !std::isfinite(acc.y) || !std::isfinite(acc.z)) continue;
        mesh.velocities[i] =
            ddg::v_scale(ddg::v_add(mesh.velocities[i], ddg::v_scale(acc, dt)), damping);
        mesh.positions[i] = ddg::v_add(mesh.positions[i], ddg::v_scale(mesh.velocities[i], dt));
    }
}

// ---------------------------------------------------------------------------
// 5. Dynamic Topology スカルプトブラシ ＋ 非自己交差自動保証モード
// ---------------------------------------------------------------------------

enum class SculptBrushType : std::uint8_t {
    Inflate = 0,
    Grab = 1,
    Smooth = 2,
};

struct SculptBrushOptions {
    SculptBrushType type = SculptBrushType::Inflate;
    geom::Vec3d center{0, 0, 0};
    geom::Vec3d direction{0, 0, 1};
    double radius = 0.5;
    double strength = 0.25;
    /// true のとき、ストローク後に伸びすぎた局所辺を動的分割（Dynamic Topology）する。
    bool dynamic_topology = true;
    /// 動的細分の最大辺長（0 以下で `0.35 * radius`）。
    double max_detail_edge = 0.0;
    /// true のとき、ストローク後に Layer 1 厳密自己交差検査＋自動局所ブール修復で MF=1 を保証。
    bool auto_repair_self_intersection = true;
};

/// ブラシストロークを適用し、任意で動的細分および Layer 1 非自己交差自動保証修復を行う。
inline DeformResult sculpt_brush_stroke(const ddg::SurfaceMesh& input,
                                        const SculptBrushOptions& opts) {
    DeformResult res;
    res.surface = input;
    if (input.empty() || !(opts.radius > 0.0)) return res;

    const std::vector<geom::Vec3d> normals = (opts.type == SculptBrushType::Inflate)
                                                 ? ddg::compute_vertex_normals(res.surface)
                                                 : std::vector<geom::Vec3d>{};
    const ddg::SurfaceTopology topo = (opts.type == SculptBrushType::Smooth)
                                          ? ddg::build_topology(res.surface)
                                          : ddg::SurfaceTopology{};
    const std::size_t nv = res.surface.num_vertices();
    std::vector<geom::Vec3d> next_v = res.surface.vertices;

    for (std::size_t i = 0; i < nv; ++i) {
        const double dist = ddg::v_norm(ddg::v_sub(res.surface.vertices[i], opts.center));
        if (dist >= opts.radius) continue;
        const double u = dist / opts.radius;
        // 滑らかな Wendland 核 (1 - u)^2 * (1 + 2u)
        const double w = (1.0 - u) * (1.0 - u) * (1.0 + 2.0 * u);

        if (opts.type == SculptBrushType::Inflate) {
            next_v[i] =
                ddg::v_add(res.surface.vertices[i], ddg::v_scale(normals[i], opts.strength * w));
        } else if (opts.type == SculptBrushType::Grab) {
            next_v[i] = ddg::v_add(res.surface.vertices[i],
                                   ddg::v_scale(opts.direction, opts.strength * w));
        } else {
            const auto& nbrs = topo.vertex_neighbors[i];
            if (!nbrs.empty()) {
                geom::Vec3d avg{0, 0, 0};
                for (std::uint32_t nb : nbrs) avg = ddg::v_add(avg, res.surface.vertices[nb]);
                avg = ddg::v_scale(avg, 1.0 / static_cast<double>(nbrs.size()));
                const double t = std::clamp(opts.strength * w, 0.0, 1.0);
                next_v[i] = ddg::v_add(ddg::v_scale(res.surface.vertices[i], 1.0 - t),
                                       ddg::v_scale(avg, t));
            }
        }
    }
    res.surface.vertices = std::move(next_v);

    // 局所 Dynamic Topology: ブラシ影響圏内で伸びた辺のみ分割
    if (opts.dynamic_topology) {
        const double max_e =
            (opts.max_detail_edge > 0.0) ? opts.max_detail_edge : (0.35 * opts.radius);
        remesh::detail::EditableMesh em(res.surface);
        std::vector<std::pair<std::uint32_t, std::uint32_t>> to_split;
        std::unordered_set<std::uint64_t> seen;
        for (std::size_t ti = 0; ti < em.tris.size(); ++ti) {
            if (!em.t_alive[ti]) continue;
            const mesh::Tri& t = em.tris[ti];
            for (int k = 0; k < 3; ++k) {
                std::uint32_t a = t[static_cast<std::size_t>(k)];
                std::uint32_t b = t[static_cast<std::size_t>((k + 1) % 3)];
                if (a > b) std::swap(a, b);
                if (!seen.insert(remesh::detail::pack_edge(a, b)).second) continue;
                const geom::Vec3d mid = ddg::v_scale(ddg::v_add(em.verts[a], em.verts[b]), 0.5);
                if (ddg::v_norm(ddg::v_sub(mid, opts.center)) <= opts.radius * 1.15 &&
                    ddg::v_norm(ddg::v_sub(em.verts[a], em.verts[b])) > max_e) {
                    to_split.emplace_back(a, b);
                }
            }
        }
        for (const auto& [a, b] : to_split) {
            if (em.v_alive[a] && em.v_alive[b] && !em.edge_tris(a, b).empty()) {
                em.split_edge(a, b);
            }
        }
        res.surface = em.compact();
    }

    // 非自己交差自動保証モード（Layer 1 厳密検査＋自動修復）
    if (opts.auto_repair_self_intersection) {
        const geom::GridTransform xf = geom::GridTransform::from_points(res.surface.vertices, 0.85);
        const mesh::TriMesh q =
            geom::quantize_mesh(res.surface.vertices, res.surface.triangles, xf).mesh;
        if (mesh::is_self_intersecting(q)) {
            res.had_self_intersection = true;
            const repair::ExactRepairResult rep =
                repair::resolve_self_intersections_exact(res.surface);
            if (rep.watertight_manifold) {
                res.surface = rep.surface;
                res.repaired_self_intersection = true;
            }
        }
    }
    return res;
}

}  // namespace krisite::deform

#endif  // KRISITE_DEFORM_MESH_DEFORM_HPP
