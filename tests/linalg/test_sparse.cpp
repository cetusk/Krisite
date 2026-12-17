// Krisite — Phase 9B 疎線形代数ソルバ単体テスト（CSR / RCM / SimplicialLDLT / PCG）
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <random>
#include <vector>

#include "krisite/linalg/sparse.hpp"
#include "krisite/par/thread_pool.hpp"

namespace {

int g_checks = 0;
int g_fails = 0;

void expect(bool cond, const char* msg) {
    ++g_checks;
    if (!cond) {
        ++g_fails;
        std::fprintf(stderr, "FAIL: %s\n", msg);
    }
}

/// 独立した密行列ガウス消去（部分ピボット付き）正解器。
std::vector<double> dense_solve_oracle(const krisite::linalg::CsrMatrix& a,
                                       const std::vector<double>& b) {
    const int n = a.rows;
    std::vector<std::vector<double>> m(static_cast<std::size_t>(n),
                                       std::vector<double>(static_cast<std::size_t>(n) + 1, 0.0));
    for (int r = 0; r < n; ++r) {
        for (int p = a.row_ptr[static_cast<std::size_t>(r)];
             p < a.row_ptr[static_cast<std::size_t>(r) + 1]; ++p) {
            m[static_cast<std::size_t>(r)]
             [static_cast<std::size_t>(a.col_idx[static_cast<std::size_t>(p)])] =
                 a.values[static_cast<std::size_t>(p)];
        }
        m[static_cast<std::size_t>(r)][static_cast<std::size_t>(n)] =
            b[static_cast<std::size_t>(r)];
    }
    for (int col = 0; col < n; ++col) {
        int piv = col;
        double best = std::abs(m[static_cast<std::size_t>(col)][static_cast<std::size_t>(col)]);
        for (int r = col + 1; r < n; ++r) {
            const double v =
                std::abs(m[static_cast<std::size_t>(r)][static_cast<std::size_t>(col)]);
            if (v > best) {
                best = v;
                piv = r;
            }
        }
        if (piv != col)
            std::swap(m[static_cast<std::size_t>(col)], m[static_cast<std::size_t>(piv)]);
        const double diag = m[static_cast<std::size_t>(col)][static_cast<std::size_t>(col)];
        for (int r = col + 1; r < n; ++r) {
            const double f = m[static_cast<std::size_t>(r)][static_cast<std::size_t>(col)] / diag;
            if (f == 0.0) continue;
            for (int c = col; c <= n; ++c) {
                m[static_cast<std::size_t>(r)][static_cast<std::size_t>(c)] -=
                    f * m[static_cast<std::size_t>(col)][static_cast<std::size_t>(c)];
            }
        }
    }
    std::vector<double> x(static_cast<std::size_t>(n), 0.0);
    for (int r = n - 1; r >= 0; --r) {
        double s = m[static_cast<std::size_t>(r)][static_cast<std::size_t>(n)];
        for (int c = r + 1; c < n; ++c) {
            s -= m[static_cast<std::size_t>(r)][static_cast<std::size_t>(c)] *
                 x[static_cast<std::size_t>(c)];
        }
        x[static_cast<std::size_t>(r)] =
            s / m[static_cast<std::size_t>(r)][static_cast<std::size_t>(r)];
    }
    return x;
}

/// 2D 格子 Poisson 行列 (nx x ny) を構築する（Dirichlet 境界で正定値）。
krisite::linalg::CsrMatrix make_grid2d_spd(int nx, int ny, double weight = 1.0) {
    using namespace krisite::linalg;
    const int n = nx * ny;
    std::vector<Triplet> trips;
    trips.reserve(static_cast<std::size_t>(n) * 5);
    auto id = [nx](int x, int y) { return y * nx + x; };
    for (int y = 0; y < ny; ++y) {
        for (int x = 0; x < nx; ++x) {
            const int u = id(x, y);
            double diag = 4.0 * weight;
            if (x == 0 || x == nx - 1 || y == 0 || y == ny - 1) {
                diag += 2.0 * weight;  // Robin/Dirichlet 境界で厳密正定値
            }
            trips.push_back({u, u, diag});
            if (x + 1 < nx) trips.push_back({u, id(x + 1, y), -weight});
            if (x > 0) trips.push_back({u, id(x - 1, y), -weight});
            if (y + 1 < ny) trips.push_back({u, id(x, y + 1), -weight});
            if (y > 0) trips.push_back({u, id(x, y - 1), -weight});
        }
    }
    return CsrMatrix::from_triplets(n, n, trips);
}

int bandwidth(const krisite::linalg::CsrMatrix& a, const std::vector<std::int32_t>& inv_perm) {
    int bw = 0;
    for (int r = 0; r < a.rows; ++r) {
        const int nr = inv_perm[static_cast<std::size_t>(r)];
        for (int p = a.row_ptr[static_cast<std::size_t>(r)];
             p < a.row_ptr[static_cast<std::size_t>(r) + 1]; ++p) {
            const int nc =
                inv_perm[static_cast<std::size_t>(a.col_idx[static_cast<std::size_t>(p)])];
            bw = std::max(bw, std::abs(nr - nc));
        }
    }
    return bw;
}

void test_csr_basics_and_spmm() {
    using namespace krisite::linalg;
    std::vector<Triplet> trips = {
        {0, 0, 2.0},
        {0, 0, 1.5},  // 重複加算 → 3.5
        {0, 2, -1.0},
        {1, 1, 4.0},
        {2, 0, -1.0},
        {2, 2, 5.0},
        {-1, 0, 9.0},
        {0, 99, 9.0},                                      // 範囲外無視
        {1, 2, std::numeric_limits<double>::quiet_NaN()},  // NaN 無視
    };
    const CsrMatrix a = CsrMatrix::from_triplets(3, 3, trips);
    expect(a.rows == 3 && a.cols == 3, "csr dims");
    expect(std::abs(a.coeff(0, 0) - 3.5) < 1e-15, "csr duplicate sum");
    expect(std::abs(a.coeff(0, 2) - (-1.0)) < 1e-15, "csr offdiag");
    expect(a.coeff(1, 2) == 0.0, "csr nan ignored");

    const CsrMatrix at = a.transpose();
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            expect(std::abs(at.coeff(r, c) - a.coeff(c, r)) < 1e-15, "csr transpose");
        }
    }

    const CsrMatrix a2 = CsrMatrix::multiply(a, a);
    expect(std::abs(a2.coeff(0, 0) - (3.5 * 3.5 + 1.0)) < 1e-14, "spmm (0,0)");
    expect(std::abs(a2.coeff(0, 2) - (-3.5 - 5.0)) < 1e-14, "spmm (0,2)");
    expect(std::abs(a2.coeff(1, 1) - 16.0) < 1e-14, "spmm (1,1)");
}

void test_parallel_spmv_determinism() {
    using namespace krisite::linalg;
    const CsrMatrix a = make_grid2d_spd(40, 30);  // n = 1,200
    std::vector<double> x(static_cast<std::size_t>(a.rows));
    for (std::size_t i = 0; i < x.size(); ++i) {
        x[i] = std::sin(0.17 * static_cast<double>(i)) +
               0.25 * std::cos(0.31 * static_cast<double>(i));
    }
    std::vector<double> y1, y4;
    spmv(a, x, y1, nullptr);
    krisite::par::ThreadPool pool(4);
    spmv(a, x, y4, &pool);
    expect(y1.size() == y4.size(), "spmv size match");
    bool exact = true;
    for (std::size_t i = 0; i < y1.size(); ++i) {
        if (y1[i] != y4[i]) {
            exact = false;
            break;
        }
    }
    expect(exact, "parallel spmv bit-identical t=1 == t=4");
}

void test_rcm_and_ldlt_vs_dense_oracle() {
    using namespace krisite::linalg;

    // ランダム対称正定値行列 n=40（L * L^T 型構成）
    std::mt19937_64 rng(20261218ULL);
    std::uniform_real_distribution<double> udist(-1.0, 1.0);
    const int n = 40;
    std::vector<Triplet> b_trips;
    for (int i = 0; i < n; ++i) {
        b_trips.push_back({i, i, 3.0});
        for (int k = 0; k < 4; ++k) {
            const int j = static_cast<int>(rng() % static_cast<std::uint64_t>(n));
            if (j != i) b_trips.push_back({i, j, 0.35 * udist(rng)});
        }
    }
    const CsrMatrix b = CsrMatrix::from_triplets(n, n, b_trips);
    const CsrMatrix a = CsrMatrix::multiply(b.transpose(), b);

    std::vector<double> rhs(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) rhs[static_cast<std::size_t>(i)] = udist(rng);

    const std::vector<double> x_oracle = dense_solve_oracle(a, rhs);
    SimplicialLDLT solver;
    const FactorizationStatus st = solver.compute(a);
    expect(st == FactorizationStatus::Success, "ldlt random spd success");
    const std::vector<double> x_ldlt = solver.solve(rhs);

    double max_err = 0.0;
    for (int i = 0; i < n; ++i) {
        max_err = std::max(max_err, std::abs(x_ldlt[static_cast<std::size_t>(i)] -
                                             x_oracle[static_cast<std::size_t>(i)]));
    }
    const double rel_res = relative_residual(a, x_ldlt, rhs);
    expect(max_err < 1e-11, "ldlt matches dense oracle (<1e-11)");
    expect(rel_res < 1e-12, "ldlt relative residual (<1e-12)");

    // RCM 帯域幅削減テスト（シャッフル済み 20x20 格子）
    const CsrMatrix g = make_grid2d_spd(20, 20);
    const int gn = g.rows;
    std::vector<std::int32_t> shuf(static_cast<std::size_t>(gn));
    std::iota(shuf.begin(), shuf.end(), 0);
    std::shuffle(shuf.begin(), shuf.end(), rng);
    std::vector<Triplet> g_shuf_trips;
    for (int r = 0; r < gn; ++r) {
        for (int p = g.row_ptr[static_cast<std::size_t>(r)];
             p < g.row_ptr[static_cast<std::size_t>(r) + 1]; ++p) {
            g_shuf_trips.push_back(
                {shuf[static_cast<std::size_t>(r)],
                 shuf[static_cast<std::size_t>(g.col_idx[static_cast<std::size_t>(p)])],
                 g.values[static_cast<std::size_t>(p)]});
        }
    }
    const CsrMatrix g_shuf = CsrMatrix::from_triplets(gn, gn, g_shuf_trips);
    std::vector<std::int32_t> id_perm(static_cast<std::size_t>(gn));
    std::iota(id_perm.begin(), id_perm.end(), 0);
    const Permutation rcm = reverse_cuthill_mckee(g_shuf);
    expect(static_cast<int>(rcm.perm.size()) == gn, "rcm perm size");
    for (int i = 0; i < gn; ++i) {
        expect(rcm.perm[static_cast<std::size_t>(rcm.inv_perm[static_cast<std::size_t>(i)])] == i,
               "rcm bijection");
    }
    const int bw_orig = bandwidth(g_shuf, id_perm);
    const int bw_rcm = bandwidth(g_shuf, rcm.inv_perm);
    expect(bw_rcm < bw_orig / 3, "rcm drastically reduces shuffled 2D grid bandwidth");

    // 記号/数値分解再利用テスト（同一構造で係数だけ 3 回変更）
    SimplicialLDLT reuse;
    expect(reuse.analyze(g) == FactorizationStatus::Analyzed, "ldlt analyze once");
    std::vector<double> grhs(static_cast<std::size_t>(gn), 1.0);
    for (double w : {1.0, 2.5, 0.4}) {
        const CsrMatrix gw = make_grid2d_spd(20, 20, w);
        expect(reuse.factorize(gw) == FactorizationStatus::Success, "ldlt refactorize");
        const std::vector<double> gx = reuse.solve(grhs);
        expect(relative_residual(gw, gx, grhs) < 1e-12, "ldlt refactorized solve accurate");
    }
}

void test_dirichlet_and_singular_regularization() {
    using namespace krisite::linalg;
    // 特異なグラフ Laplacian（定数ベクトル 1 が核）
    const int n = 10;
    std::vector<Triplet> trips;
    for (int i = 0; i < n; ++i) {
        const int j = (i + 1) % n;
        trips.push_back({i, i, 1.0});
        trips.push_back({j, j, 1.0});
        trips.push_back({i, j, -1.0});
        trips.push_back({j, i, -1.0});
    }
    const CsrMatrix lap = CsrMatrix::from_triplets(n, n, trips);

    // 1. 正則化 ON: NaN/Inf を出さずに完走
    std::vector<double> b(static_cast<std::size_t>(n), 0.0);
    b[0] = 1.0;
    b[5] = -1.0;
    SimplicialLDLT reg_solver;
    LdltOptions ropts;
    ropts.regularize_if_singular = true;
    const FactorizationStatus st_reg = reg_solver.compute(lap, ropts);
    expect(st_reg == FactorizationStatus::Regularized, "singular laplacian regularized");
    expect(reg_solver.regularized_pivots() >= 1, "at least 1 pivot regularized");
    const std::vector<double> x_reg = reg_solver.solve(b);
    for (double v : x_reg) expect(std::isfinite(v), "regularized solution finite");

    // 2. 正則化 OFF: Singular を安全に返す
    SimplicialLDLT strict_solver;
    LdltOptions sopts;
    sopts.regularize_if_singular = false;
    expect(strict_solver.compute(lap, sopts) == FactorizationStatus::Singular,
           "strict mode reports singular");

    // 3. Dirichlet 対称消去: x[0] = 2.0, x[5] = 7.0 → 線形補間 2,3,4,5,6,7,6,5,4,3
    std::vector<std::uint8_t> is_fixed(static_cast<std::size_t>(n), 0);
    std::vector<double> fixed_vals(static_cast<std::size_t>(n), 0.0);
    is_fixed[0] = 1;
    fixed_vals[0] = 2.0;
    is_fixed[5] = 1;
    fixed_vals[5] = 7.0;
    std::vector<double> rhs(static_cast<std::size_t>(n), 0.0);
    const CsrMatrix sys = CsrMatrix::apply_dirichlet_symmetric(lap, is_fixed, fixed_vals, rhs);
    SimplicialLDLT dsolver;
    expect(dsolver.compute(sys) == FactorizationStatus::Success, "dirichlet system spd");
    const std::vector<double> x_d = dsolver.solve(rhs);
    for (int i = 0; i < n; ++i) {
        const int dist0 = std::min(i, n - i);
        const double expected = 2.0 + static_cast<double>(dist0);
        expect(std::abs(x_d[static_cast<std::size_t>(i)] - expected) < 1e-12,
               "dirichlet harmonic ring exact");
    }
}

void test_pcg_preconditioners_and_bounds() {
    using namespace krisite::linalg;
    const CsrMatrix a = make_grid2d_spd(30, 30);  // n = 900
    std::vector<double> b(static_cast<std::size_t>(a.rows));
    for (std::size_t i = 0; i < b.size(); ++i) {
        b[i] = std::sin(0.11 * static_cast<double>(i));
    }

    SimplicialLDLT direct;
    expect(direct.compute(a) == FactorizationStatus::Success, "direct ref for pcg");
    const std::vector<double> x_ref = direct.solve(b);

    PcgOptions o_none;
    o_none.preconditioner = Preconditioner::None;
    o_none.rel_tol = 1e-11;
    const PcgResult r_none = solve_pcg(a, b, o_none);
    expect(r_none.converged && r_none.rel_residual < 1e-10, "cg none converged");

    PcgOptions o_jac;
    o_jac.preconditioner = Preconditioner::Jacobi;
    o_jac.rel_tol = 1e-11;
    const PcgResult r_jac = solve_pcg(a, b, o_jac);
    expect(r_jac.converged && r_jac.rel_residual < 1e-10, "pcg jacobi converged");

    PcgOptions o_ic0;
    o_ic0.preconditioner = Preconditioner::IC0;
    o_ic0.rel_tol = 1e-11;
    const PcgResult r_ic0 = solve_pcg(a, b, o_ic0);
    expect(r_ic0.converged && r_ic0.rel_residual < 1e-10, "pcg ic0 converged");
    expect(r_ic0.iterations < r_none.iterations, "ic0 reduces iterations vs none");

    // 並列 PCG と逐次 PCG のビット完全一致確認
    krisite::par::ThreadPool pool(4);
    PcgOptions o_par = o_ic0;
    o_par.pool = &pool;
    const PcgResult r_par = solve_pcg(a, b, o_par);
    expect(r_par.converged && r_par.iterations == r_ic0.iterations,
           "parallel pcg deterministic iters");
    bool bit_eq = true;
    double max_diff_ref = 0.0;
    for (std::size_t i = 0; i < x_ref.size(); ++i) {
        if (r_par.x[i] != r_ic0.x[i]) bit_eq = false;
        max_diff_ref = std::max(max_diff_ref, std::abs(r_ic0.x[i] - x_ref[i]));
    }
    expect(bit_eq, "parallel pcg bit-identical to serial");
    expect(max_diff_ref < 1e-9, "pcg ic0 matches ldlt (<1e-9)");

    // 不定値行列に対する有界停止 & NaN 不在
    const CsrMatrix indef = CsrMatrix::diagonal({1.0, -2.0, 3.0, 0.0});
    PcgOptions o_bnd;
    o_bnd.preconditioner = Preconditioner::IC0;
    o_bnd.max_iters = 20;
    const PcgResult r_indef = solve_pcg(indef, {1.0, 1.0, 1.0, 1.0}, o_bnd);
    expect(r_indef.iterations <= 20, "indefinite bounded termination");
    for (double v : r_indef.x) expect(std::isfinite(v), "indefinite result finite");

    std::printf("  [PCG 30x30] None=%d iters, Jacobi=%d iters, IC(0)=%d iters, diff_vs_LDLT=%.2e\n",
                r_none.iterations, r_jac.iterations, r_ic0.iterations, max_diff_ref);
}

}  // namespace

int main() {
    test_csr_basics_and_spmm();
    test_parallel_spmv_determinism();
    test_rcm_and_ldlt_vs_dense_oracle();
    test_dirichlet_and_singular_regularization();
    test_pcg_preconditioners_and_bounds();
    std::printf("test_sparse: %d checks, %d fails\n", g_checks, g_fails);
    return g_fails == 0 ? 0 : 1;
}
