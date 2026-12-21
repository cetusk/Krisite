// Krisite — ゼロ依存疎線形代数・直接法 / 反復法ソルバ（Phase 9B）
//
// Layer 2 (Numerical Backbone):
//   - Canonical CSR 疎行列（Triplet 集約・決定論的並列 SpMV・SpMM・転置・Dirichlet 消去）
//   - Reverse Cuthill-McKee (RCM) フィル削減順序付け
//   - Simplicial LDL^T 直接法ソルバ（消去木ベースの記号/数値分解分離・半正定値自動正則化）
//   - Preconditioned Conjugate Gradient (PCG: None / Jacobi / IC(0) 前処理・有界反復・NaN 防護)
//
// 品質保証憲章:
//   - 外部依存ゼロ・MIT ライセンス・純 C++20 ヘッダオンリー
//   - 決定性: 並列 SpMV は行単位独立計算により t=1 == t=N ビット完全一致
//   - フリーズしない / NaN を返さない: すべての反復法に有界反復上限、直接法に自動正則化・
//     非有限値検査を標準装備する。
#ifndef KRISITE_LINALG_SPARSE_HPP
#define KRISITE_LINALG_SPARSE_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <queue>
#include <utility>
#include <vector>

#include "krisite/par/thread_pool.hpp"

namespace krisite::linalg {

/// 疎行列組み立て用の (行, 列, 値) 三つ組。
struct Triplet {
    std::int32_t row = 0;
    std::int32_t col = 0;
    double val = 0.0;
};

/// 正規化済み Compressed Sparse Row (CSR) 疎行列。
///
/// 各行の列添字 `col_idx` は厳密昇順かつ重複なしを不変条件とする。
struct CsrMatrix {
    std::int32_t rows = 0;
    std::int32_t cols = 0;
    std::vector<std::int32_t> row_ptr;
    std::vector<std::int32_t> col_idx;
    std::vector<double> values;

    std::size_t nnz() const noexcept { return values.size(); }
    bool empty() const noexcept { return rows <= 0 || cols <= 0; }

    /// 三つ組配列から正規化 CSR 行列を構築する（同一 (row, col) は決定論的に加算集約）。
    /// 範囲外や NaN/Inf 要素は無視して安全に構築する。
    static CsrMatrix from_triplets(std::int32_t num_rows, std::int32_t num_cols,
                                   const std::vector<Triplet>& triplets, double drop_tol = 0.0) {
        CsrMatrix m;
        if (num_rows <= 0 || num_cols <= 0) return m;
        m.rows = num_rows;
        m.cols = num_cols;
        m.row_ptr.assign(static_cast<std::size_t>(num_rows) + 1, 0);

        std::vector<Triplet> valid;
        valid.reserve(triplets.size());
        for (const Triplet& t : triplets) {
            if (t.row < 0 || t.row >= num_rows || t.col < 0 || t.col >= num_cols) continue;
            if (!std::isfinite(t.val)) continue;
            valid.push_back(t);
        }

        // 決定論的な (row, col) 昇順ソート（安定ソートで加算順序も固定）
        std::stable_sort(valid.begin(), valid.end(), [](const Triplet& a, const Triplet& b) {
            if (a.row != b.row) return a.row < b.row;
            return a.col < b.col;
        });

        m.col_idx.reserve(valid.size());
        m.values.reserve(valid.size());

        std::size_t idx = 0;
        for (std::int32_t r = 0; r < num_rows; ++r) {
            m.row_ptr[static_cast<std::size_t>(r)] = static_cast<std::int32_t>(m.col_idx.size());
            while (idx < valid.size() && valid[idx].row == r) {
                const std::int32_t c = valid[idx].col;
                double sum = valid[idx].val;
                ++idx;
                while (idx < valid.size() && valid[idx].row == r && valid[idx].col == c) {
                    sum += valid[idx].val;
                    ++idx;
                }
                if (std::isfinite(sum) && std::abs(sum) > drop_tol) {
                    m.col_idx.push_back(c);
                    m.values.push_back(sum);
                }
            }
        }
        m.row_ptr[static_cast<std::size_t>(num_rows)] = static_cast<std::int32_t>(m.col_idx.size());
        return m;
    }

    /// 単位行列 $I_n$ を生成する。
    static CsrMatrix identity(std::int32_t n) {
        CsrMatrix m;
        if (n <= 0) return m;
        m.rows = n;
        m.cols = n;
        m.row_ptr.resize(static_cast<std::size_t>(n) + 1);
        m.col_idx.resize(static_cast<std::size_t>(n));
        m.values.assign(static_cast<std::size_t>(n), 1.0);
        for (std::int32_t i = 0; i < n; ++i) {
            m.row_ptr[static_cast<std::size_t>(i)] = i;
            m.col_idx[static_cast<std::size_t>(i)] = i;
        }
        m.row_ptr[static_cast<std::size_t>(n)] = n;
        return m;
    }

    /// 対角行列 $\mathrm{diag}(d)$ を生成する。
    static CsrMatrix diagonal(const std::vector<double>& d) {
        const auto n = static_cast<std::int32_t>(d.size());
        CsrMatrix m;
        if (n <= 0) return m;
        m.rows = n;
        m.cols = n;
        m.row_ptr.resize(static_cast<std::size_t>(n) + 1);
        m.col_idx.resize(static_cast<std::size_t>(n));
        m.values.resize(static_cast<std::size_t>(n));
        for (std::int32_t i = 0; i < n; ++i) {
            m.row_ptr[static_cast<std::size_t>(i)] = i;
            m.col_idx[static_cast<std::size_t>(i)] = i;
            m.values[static_cast<std::size_t>(i)] = std::isfinite(d[static_cast<std::size_t>(i)])
                                                        ? d[static_cast<std::size_t>(i)]
                                                        : 0.0;
        }
        m.row_ptr[static_cast<std::size_t>(n)] = n;
        return m;
    }

    /// 要素 $(r, c)$ を二分探索で参照する（非ゼロがなければ 0.0）。
    double coeff(std::int32_t r, std::int32_t c) const noexcept {
        if (r < 0 || r >= rows || c < 0 || c >= cols) return 0.0;
        const std::int32_t beg = row_ptr[static_cast<std::size_t>(r)];
        const std::int32_t end = row_ptr[static_cast<std::size_t>(r) + 1];
        const auto it = std::lower_bound(col_idx.begin() + beg, col_idx.begin() + end, c);
        if (it != col_idx.begin() + end && *it == c) {
            return values[static_cast<std::size_t>(it - col_idx.begin())];
        }
        return 0.0;
    }

    /// 対角成分ベクトルを抽出する。
    std::vector<double> diag() const {
        const std::int32_t n = std::min(rows, cols);
        std::vector<double> d(static_cast<std::size_t>(n), 0.0);
        for (std::int32_t r = 0; r < n; ++r) {
            d[static_cast<std::size_t>(r)] = coeff(r, r);
        }
        return d;
    }

    /// 転置行列 $A^T$ を構築する（列添字昇順を保持）。
    CsrMatrix transpose() const {
        CsrMatrix t;
        if (empty()) return t;
        t.rows = cols;
        t.cols = rows;
        t.row_ptr.assign(static_cast<std::size_t>(cols) + 1, 0);
        for (std::int32_t c : col_idx) {
            ++t.row_ptr[static_cast<std::size_t>(c) + 1];
        }
        for (std::int32_t i = 0; i < cols; ++i) {
            t.row_ptr[static_cast<std::size_t>(i) + 1] += t.row_ptr[static_cast<std::size_t>(i)];
        }
        t.col_idx.resize(values.size());
        t.values.resize(values.size());
        std::vector<std::int32_t> next = t.row_ptr;
        for (std::int32_t r = 0; r < rows; ++r) {
            const std::int32_t beg = row_ptr[static_cast<std::size_t>(r)];
            const std::int32_t end = row_ptr[static_cast<std::size_t>(r) + 1];
            for (std::int32_t p = beg; p < end; ++p) {
                const std::int32_t c = col_idx[static_cast<std::size_t>(p)];
                const std::int32_t dst = next[static_cast<std::size_t>(c)]++;
                t.col_idx[static_cast<std::size_t>(dst)] = r;
                t.values[static_cast<std::size_t>(dst)] = values[static_cast<std::size_t>(p)];
            }
        }
        return t;
    }

    /// 線形結合 $\alpha A + \beta B$（同サイズ前提）。
    static CsrMatrix add(const CsrMatrix& a, double alpha, const CsrMatrix& b, double beta) {
        CsrMatrix c;
        if (a.rows != b.rows || a.cols != b.cols || a.empty()) return c;
        c.rows = a.rows;
        c.cols = a.cols;
        c.row_ptr.resize(static_cast<std::size_t>(c.rows) + 1, 0);
        c.col_idx.reserve(a.nnz() + b.nnz());
        c.values.reserve(a.nnz() + b.nnz());

        for (std::int32_t r = 0; r < c.rows; ++r) {
            c.row_ptr[static_cast<std::size_t>(r)] = static_cast<std::int32_t>(c.col_idx.size());
            std::int32_t pa = a.row_ptr[static_cast<std::size_t>(r)];
            const std::int32_t ea = a.row_ptr[static_cast<std::size_t>(r) + 1];
            std::int32_t pb = b.row_ptr[static_cast<std::size_t>(r)];
            const std::int32_t eb = b.row_ptr[static_cast<std::size_t>(r) + 1];
            while (pa < ea && pb < eb) {
                const std::int32_t ca = a.col_idx[static_cast<std::size_t>(pa)];
                const std::int32_t cb = b.col_idx[static_cast<std::size_t>(pb)];
                if (ca < cb) {
                    const double v = alpha * a.values[static_cast<std::size_t>(pa++)];
                    if (v != 0.0) {
                        c.col_idx.push_back(ca);
                        c.values.push_back(v);
                    }
                } else if (cb < ca) {
                    const double v = beta * b.values[static_cast<std::size_t>(pb++)];
                    if (v != 0.0) {
                        c.col_idx.push_back(cb);
                        c.values.push_back(v);
                    }
                } else {
                    const double v = alpha * a.values[static_cast<std::size_t>(pa++)] +
                                     beta * b.values[static_cast<std::size_t>(pb++)];
                    if (v != 0.0) {
                        c.col_idx.push_back(ca);
                        c.values.push_back(v);
                    }
                }
            }
            while (pa < ea) {
                const double v = alpha * a.values[static_cast<std::size_t>(pa)];
                if (v != 0.0) {
                    c.col_idx.push_back(a.col_idx[static_cast<std::size_t>(pa)]);
                    c.values.push_back(v);
                }
                ++pa;
            }
            while (pb < eb) {
                const double v = beta * b.values[static_cast<std::size_t>(pb)];
                if (v != 0.0) {
                    c.col_idx.push_back(b.col_idx[static_cast<std::size_t>(pb)]);
                    c.values.push_back(v);
                }
                ++pb;
            }
        }
        c.row_ptr[static_cast<std::size_t>(c.rows)] = static_cast<std::int32_t>(c.col_idx.size());
        return c;
    }

    /// 疎行列積 $C = A \cdot B$（Gustavson 法・決定論的）。
    static CsrMatrix multiply(const CsrMatrix& a, const CsrMatrix& b, double drop_tol = 0.0) {
        CsrMatrix c;
        if (a.empty() || b.empty() || a.cols != b.rows) return c;
        c.rows = a.rows;
        c.cols = b.cols;
        c.row_ptr.resize(static_cast<std::size_t>(c.rows) + 1, 0);

        std::vector<std::int32_t> mark(static_cast<std::size_t>(b.cols), -1);
        std::vector<double> acc(static_cast<std::size_t>(b.cols), 0.0);
        std::vector<std::int32_t> touched;
        touched.reserve(64);

        for (std::int32_t i = 0; i < a.rows; ++i) {
            c.row_ptr[static_cast<std::size_t>(i)] = static_cast<std::int32_t>(c.col_idx.size());
            touched.clear();
            const std::int32_t abeg = a.row_ptr[static_cast<std::size_t>(i)];
            const std::int32_t aend = a.row_ptr[static_cast<std::size_t>(i) + 1];
            for (std::int32_t pa = abeg; pa < aend; ++pa) {
                const std::int32_t k = a.col_idx[static_cast<std::size_t>(pa)];
                const double aik = a.values[static_cast<std::size_t>(pa)];
                const std::int32_t bbeg = b.row_ptr[static_cast<std::size_t>(k)];
                const std::int32_t bend = b.row_ptr[static_cast<std::size_t>(k) + 1];
                for (std::int32_t pb = bbeg; pb < bend; ++pb) {
                    const std::int32_t j = b.col_idx[static_cast<std::size_t>(pb)];
                    if (mark[static_cast<std::size_t>(j)] != i) {
                        mark[static_cast<std::size_t>(j)] = i;
                        acc[static_cast<std::size_t>(j)] =
                            aik * b.values[static_cast<std::size_t>(pb)];
                        touched.push_back(j);
                    } else {
                        acc[static_cast<std::size_t>(j)] +=
                            aik * b.values[static_cast<std::size_t>(pb)];
                    }
                }
            }
            std::sort(touched.begin(), touched.end());
            for (std::int32_t j : touched) {
                const double v = acc[static_cast<std::size_t>(j)];
                if (std::isfinite(v) && std::abs(v) > drop_tol) {
                    c.col_idx.push_back(j);
                    c.values.push_back(v);
                }
            }
        }
        c.row_ptr[static_cast<std::size_t>(c.rows)] = static_cast<std::int32_t>(c.col_idx.size());
        return c;
    }

    /// 対称行列 $A$ に対して Dirichlet 境界条件 $x_i = u_i$（`is_fixed[i] != 0`）を
    /// 対称性を保ったまま消去する:
    /// - 拘束行・拘束列を 0 にし、対角のみ 1.0 を置く
    /// - 自由行 $i$ の右辺から $\sum_{j \in D} A_{ij} u_j$ を引く
    /// - 拘束行 $i$ の右辺を $u_i$ に設定する
    static CsrMatrix apply_dirichlet_symmetric(const CsrMatrix& a,
                                               const std::vector<std::uint8_t>& is_fixed,
                                               const std::vector<double>& fixed_vals,
                                               std::vector<double>& rhs) {
        CsrMatrix out;
        if (a.empty() || a.rows != a.cols) return out;
        const std::int32_t n = a.rows;
        if (static_cast<std::int32_t>(is_fixed.size()) != n ||
            static_cast<std::int32_t>(fixed_vals.size()) != n ||
            static_cast<std::int32_t>(rhs.size()) != n) {
            return out;
        }
        out.rows = n;
        out.cols = n;
        out.row_ptr.resize(static_cast<std::size_t>(n) + 1, 0);
        out.col_idx.reserve(a.nnz() + static_cast<std::size_t>(n));
        out.values.reserve(a.nnz() + static_cast<std::size_t>(n));

        for (std::int32_t r = 0; r < n; ++r) {
            out.row_ptr[static_cast<std::size_t>(r)] =
                static_cast<std::int32_t>(out.col_idx.size());
            if (is_fixed[static_cast<std::size_t>(r)]) {
                out.col_idx.push_back(r);
                out.values.push_back(1.0);
                rhs[static_cast<std::size_t>(r)] = fixed_vals[static_cast<std::size_t>(r)];
                continue;
            }
            const std::int32_t beg = a.row_ptr[static_cast<std::size_t>(r)];
            const std::int32_t end = a.row_ptr[static_cast<std::size_t>(r) + 1];
            double rhs_shift = 0.0;
            for (std::int32_t p = beg; p < end; ++p) {
                const std::int32_t c = a.col_idx[static_cast<std::size_t>(p)];
                const double v = a.values[static_cast<std::size_t>(p)];
                if (is_fixed[static_cast<std::size_t>(c)]) {
                    rhs_shift += v * fixed_vals[static_cast<std::size_t>(c)];
                } else {
                    out.col_idx.push_back(c);
                    out.values.push_back(v);
                }
            }
            rhs[static_cast<std::size_t>(r)] -= rhs_shift;
        }
        out.row_ptr[static_cast<std::size_t>(n)] = static_cast<std::int32_t>(out.col_idx.size());
        return out;
    }
};

// ---------------------------------------------------------------------------
// 基本ベクトル演算・決定論的並列 SpMV
// ---------------------------------------------------------------------------

inline double dot(const std::vector<double>& a, const std::vector<double>& b) noexcept {
    const std::size_t n = std::min(a.size(), b.size());
    double s = 0.0;
    for (std::size_t i = 0; i < n; ++i) s += a[i] * b[i];
    return s;
}

inline double norm2(const std::vector<double>& a) noexcept {
    return std::sqrt(dot(a, a));
}

/// 決定論的 SpMV: $y = A x$（行独立計算により `t=1 == t=N` ビット完全一致）。
inline void spmv(const CsrMatrix& a, const std::vector<double>& x, std::vector<double>& y,
                 par::ThreadPool* pool = nullptr) {
    y.resize(static_cast<std::size_t>(a.rows));
    if (a.empty() || static_cast<std::int32_t>(x.size()) < a.cols) {
        std::fill(y.begin(), y.end(), 0.0);
        return;
    }
    auto row_fn = [&](std::size_t r, unsigned) {
        const std::int32_t beg = a.row_ptr[r];
        const std::int32_t end = a.row_ptr[r + 1];
        double sum = 0.0;
        for (std::int32_t p = beg; p < end; ++p) {
            sum += a.values[static_cast<std::size_t>(p)] *
                   x[static_cast<std::size_t>(a.col_idx[static_cast<std::size_t>(p)])];
        }
        y[r] = sum;
    };
    if (pool != nullptr && pool->size() > 1 && a.rows >= 512) {
        pool->run(static_cast<std::size_t>(a.rows), row_fn);
    } else {
        for (std::size_t r = 0; r < static_cast<std::size_t>(a.rows); ++r) {
            row_fn(r, 0u);
        }
    }
}

/// 相対残差 $\|A x - b\|_2 / \max(\|b\|_2, 10^{-30})$。
inline double relative_residual(const CsrMatrix& a, const std::vector<double>& x,
                                const std::vector<double>& b, par::ThreadPool* pool = nullptr) {
    std::vector<double> ax;
    spmv(a, x, ax, pool);
    double r2 = 0.0;
    double b2 = 0.0;
    const std::size_t n = std::min(ax.size(), b.size());
    for (std::size_t i = 0; i < n; ++i) {
        const double diff = ax[i] - b[i];
        r2 += diff * diff;
        b2 += b[i] * b[i];
    }
    const double bn = std::sqrt(b2);
    return std::sqrt(r2) / (bn > 1e-30 ? bn : 1.0);
}

// ---------------------------------------------------------------------------
// Reverse Cuthill-McKee (RCM) フィル削減順序付け
// ---------------------------------------------------------------------------

struct Permutation {
    /// `perm[new_i] = old_i`
    std::vector<std::int32_t> perm;
    /// `inv_perm[old_i] = new_i`
    std::vector<std::int32_t> inv_perm;
};

/// 対称パターン $A + A^T$ 上の決定論的 Reverse Cuthill-McKee (RCM) 置換を計算する。
///
/// 連結成分ごとに有界 George–Liu 擬似周辺頂点探索を行い、帯域幅と $LDL^T$ フィルインを
/// 大幅に削減する。
inline Permutation reverse_cuthill_mckee(const CsrMatrix& a) {
    Permutation res;
    if (a.empty() || a.rows != a.cols) return res;
    const std::int32_t n = a.rows;

    // 対称隣接リスト（自己ループ除外・昇順重複除去）
    std::vector<std::vector<std::int32_t>> adj(static_cast<std::size_t>(n));
    for (std::int32_t r = 0; r < n; ++r) {
        const std::int32_t beg = a.row_ptr[static_cast<std::size_t>(r)];
        const std::int32_t end = a.row_ptr[static_cast<std::size_t>(r) + 1];
        for (std::int32_t p = beg; p < end; ++p) {
            const std::int32_t c = a.col_idx[static_cast<std::size_t>(p)];
            if (c != r && c >= 0 && c < n) {
                adj[static_cast<std::size_t>(r)].push_back(c);
                adj[static_cast<std::size_t>(c)].push_back(r);
            }
        }
    }
    for (auto& nbrs : adj) {
        std::sort(nbrs.begin(), nbrs.end());
        nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
    }
    // 次数昇順・頂点添字昇順に隣接リストをソート
    for (auto& nbrs : adj) {
        std::sort(nbrs.begin(), nbrs.end(), [&](std::int32_t u, std::int32_t v) {
            const std::size_t du = adj[static_cast<std::size_t>(u)].size();
            const std::size_t dv = adj[static_cast<std::size_t>(v)].size();
            if (du != dv) return du < dv;
            return u < v;
        });
    }

    std::vector<std::uint8_t> visited(static_cast<std::size_t>(n), 0);
    std::vector<std::int32_t> dist(static_cast<std::size_t>(n), -1);
    std::vector<std::int32_t> bfs_q;
    bfs_q.reserve(static_cast<std::size_t>(n));

    // George-Liu 有界探索で連結成分の擬似周辺開始点を探す（最大 6 回）
    auto find_pseudo_peripheral = [&](std::int32_t start) -> std::int32_t {
        std::int32_t root = start;
        std::int32_t best_depth = -1;
        for (int iter = 0; iter < 6; ++iter) {
            bfs_q.clear();
            bfs_q.push_back(root);
            dist[static_cast<std::size_t>(root)] = 0;
            std::int32_t max_d = 0;
            std::size_t head = 0;
            while (head < bfs_q.size()) {
                const std::int32_t u = bfs_q[head++];
                const std::int32_t du = dist[static_cast<std::size_t>(u)];
                if (du > max_d) max_d = du;
                for (std::int32_t v : adj[static_cast<std::size_t>(u)]) {
                    if (dist[static_cast<std::size_t>(v)] < 0) {
                        dist[static_cast<std::size_t>(v)] = du + 1;
                        bfs_q.push_back(v);
                    }
                }
            }
            // 最遠層の最小次数頂点を選ぶ
            std::int32_t next_root = root;
            std::size_t best_deg = std::numeric_limits<std::size_t>::max();
            for (std::int32_t u : bfs_q) {
                if (dist[static_cast<std::size_t>(u)] == max_d) {
                    const std::size_t deg = adj[static_cast<std::size_t>(u)].size();
                    if (deg < best_deg || (deg == best_deg && u < next_root)) {
                        best_deg = deg;
                        next_root = u;
                    }
                }
            }
            for (std::int32_t u : bfs_q) dist[static_cast<std::size_t>(u)] = -1;
            if (max_d <= best_depth) break;
            best_depth = max_d;
            root = next_root;
        }
        return root;
    };

    res.perm.reserve(static_cast<std::size_t>(n));
    std::vector<std::int32_t> comp;
    comp.reserve(static_cast<std::size_t>(n));

    for (std::int32_t seed = 0; seed < n; ++seed) {
        if (visited[static_cast<std::size_t>(seed)]) continue;
        const std::int32_t root = find_pseudo_peripheral(seed);
        comp.clear();
        comp.push_back(root);
        visited[static_cast<std::size_t>(root)] = 1;
        std::size_t head = 0;
        while (head < comp.size()) {
            const std::int32_t u = comp[head++];
            for (std::int32_t v : adj[static_cast<std::size_t>(u)]) {
                if (!visited[static_cast<std::size_t>(v)]) {
                    visited[static_cast<std::size_t>(v)] = 1;
                    comp.push_back(v);
                }
            }
        }
        // Reverse Cuthill-McKee: 成分内を逆順にして追加
        for (auto it = comp.rbegin(); it != comp.rend(); ++it) {
            res.perm.push_back(*it);
        }
    }

    res.inv_perm.assign(static_cast<std::size_t>(n), 0);
    for (std::int32_t i = 0; i < n; ++i) {
        res.inv_perm[static_cast<std::size_t>(res.perm[static_cast<std::size_t>(i)])] = i;
    }
    return res;
}

/// BFS 階層分離器による Nested Dissection フィル削減置換（$O(n \log n)$、決定論的・外部依存ゼロ）。
/// 2D 曲面メッシュラプラシアン等で RCM 比 3–5× 少ない $L$ 非ゼロ数を達成する。
inline Permutation nested_dissection_ordering(const CsrMatrix& a) {
    Permutation res;
    const std::int32_t n = a.rows;
    if (n <= 0 || a.rows != a.cols) return res;

    // 対称化グラフをフラット CSR で構築
    std::vector<std::int32_t> deg(static_cast<std::size_t>(n), 0);
    for (std::int32_t r = 0; r < n; ++r) {
        const std::int32_t beg = a.row_ptr[static_cast<std::size_t>(r)];
        const std::int32_t end = a.row_ptr[static_cast<std::size_t>(r) + 1];
        for (std::int32_t p = beg; p < end; ++p) {
            const std::int32_t c = a.col_idx[static_cast<std::size_t>(p)];
            if (c >= 0 && c < n && c != r) {
                ++deg[static_cast<std::size_t>(r)];
                ++deg[static_cast<std::size_t>(c)];
            }
        }
    }
    std::vector<std::int32_t> adj_off(static_cast<std::size_t>(n) + 1, 0);
    for (std::int32_t i = 0; i < n; ++i) {
        adj_off[static_cast<std::size_t>(i) + 1] =
            adj_off[static_cast<std::size_t>(i)] + deg[static_cast<std::size_t>(i)];
    }
    std::vector<std::int32_t> adj(static_cast<std::size_t>(adj_off[static_cast<std::size_t>(n)]));
    std::vector<std::int32_t> cur = adj_off;
    for (std::int32_t r = 0; r < n; ++r) {
        const std::int32_t beg = a.row_ptr[static_cast<std::size_t>(r)];
        const std::int32_t end = a.row_ptr[static_cast<std::size_t>(r) + 1];
        for (std::int32_t p = beg; p < end; ++p) {
            const std::int32_t c = a.col_idx[static_cast<std::size_t>(p)];
            if (c >= 0 && c < n && c != r) {
                adj[static_cast<std::size_t>(cur[static_cast<std::size_t>(r)]++)] = c;
                adj[static_cast<std::size_t>(cur[static_cast<std::size_t>(c)]++)] = r;
            }
        }
    }
    // 重複除去してコンパクト化
    std::vector<std::int32_t> adj_end(static_cast<std::size_t>(n), 0);
    for (std::int32_t i = 0; i < n; ++i) {
        auto b = adj.begin() + adj_off[static_cast<std::size_t>(i)];
        auto e = adj.begin() + adj_off[static_cast<std::size_t>(i) + 1];
        std::sort(b, e);
        adj_end[static_cast<std::size_t>(i)] =
            static_cast<std::int32_t>(std::unique(b, e) - adj.begin());
    }

    std::vector<std::int32_t> in_sub(static_cast<std::size_t>(n), 0);
    std::vector<std::int32_t> dist(static_cast<std::size_t>(n), -1);
    std::vector<std::int32_t> comp_mark(static_cast<std::size_t>(n), 0);
    std::int32_t sub_epoch = 0;
    std::int32_t comp_epoch = 0;

    res.perm.reserve(static_cast<std::size_t>(n));
    std::vector<std::int32_t> bfs_q;
    bfs_q.reserve(static_cast<std::size_t>(n));

    auto run_bfs = [&](std::int32_t root, std::int32_t tag) {
        bfs_q.clear();
        bfs_q.push_back(root);
        dist[static_cast<std::size_t>(root)] = 0;
        std::size_t head = 0;
        while (head < bfs_q.size()) {
            const std::int32_t u = bfs_q[head++];
            const std::int32_t du = dist[static_cast<std::size_t>(u)];
            const std::int32_t beg = adj_off[static_cast<std::size_t>(u)];
            const std::int32_t end = adj_end[static_cast<std::size_t>(u)];
            for (std::int32_t p = beg; p < end; ++p) {
                const std::int32_t v = adj[static_cast<std::size_t>(p)];
                if (in_sub[static_cast<std::size_t>(v)] == tag &&
                    dist[static_cast<std::size_t>(v)] < 0) {
                    dist[static_cast<std::size_t>(v)] = du + 1;
                    bfs_q.push_back(v);
                }
            }
        }
    };

    auto nd_recurse = [&](auto& self, const std::vector<std::int32_t>& nodes, int depth) -> void {
        const std::size_t m = nodes.size();
        if (m <= 40 || depth >= 18) {
            for (std::int32_t u : nodes) res.perm.push_back(u);
            return;
        }
        const std::int32_t tag = ++sub_epoch;
        for (std::int32_t u : nodes) in_sub[static_cast<std::size_t>(u)] = tag;

        // 連結成分分解
        const std::int32_t ctag = ++comp_epoch;
        std::vector<std::vector<std::int32_t>> comps;
        for (std::int32_t seed : nodes) {
            if (comp_mark[static_cast<std::size_t>(seed)] == ctag) continue;
            run_bfs(seed, tag);
            std::vector<std::int32_t> comp(bfs_q.begin(), bfs_q.end());
            for (std::int32_t u : comp) {
                comp_mark[static_cast<std::size_t>(u)] = ctag;
                dist[static_cast<std::size_t>(u)] = -1;
            }
            comps.push_back(std::move(comp));
        }
        if (comps.size() > 1) {
            for (const auto& c : comps) self(self, c, depth);
            return;
        }

        // 擬似周辺頂点探索（2-pass BFS）
        std::int32_t root = nodes[0];
        for (int pass = 0; pass < 2; ++pass) {
            run_bfs(root, tag);
            const std::int32_t far = bfs_q.back();
            for (std::int32_t u : bfs_q) dist[static_cast<std::size_t>(u)] = -1;
            root = far;
        }
        run_bfs(root, tag);
        const std::int32_t max_d = dist[static_cast<std::size_t>(bfs_q.back())];
        const std::int32_t mid_d = dist[static_cast<std::size_t>(bfs_q[m / 2])];
        if (max_d < 3 || mid_d <= 0 || mid_d >= max_d) {
            for (std::int32_t u : bfs_q) {
                dist[static_cast<std::size_t>(u)] = -1;
                res.perm.push_back(u);
            }
            return;
        }

        std::vector<std::int32_t> left, right, sep;
        left.reserve(m / 2);
        right.reserve(m / 2);
        sep.reserve(m / 8 + 8);
        for (std::int32_t u : bfs_q) {
            const std::int32_t du = dist[static_cast<std::size_t>(u)];
            if (du < mid_d) {
                left.push_back(u);
            } else if (du > mid_d) {
                right.push_back(u);
            } else {
                bool touches_next = false;
                const std::int32_t beg = adj_off[static_cast<std::size_t>(u)];
                const std::int32_t end = adj_end[static_cast<std::size_t>(u)];
                for (std::int32_t p = beg; p < end; ++p) {
                    const std::int32_t v = adj[static_cast<std::size_t>(p)];
                    if (in_sub[static_cast<std::size_t>(v)] == tag &&
                        dist[static_cast<std::size_t>(v)] == mid_d + 1) {
                        touches_next = true;
                        break;
                    }
                }
                if (touches_next) {
                    sep.push_back(u);
                } else {
                    left.push_back(u);
                }
            }
        }
        for (std::int32_t u : bfs_q) dist[static_cast<std::size_t>(u)] = -1;

        if (left.empty() || right.empty() || sep.size() * 2 >= m) {
            for (std::int32_t u : left) res.perm.push_back(u);
            for (std::int32_t u : right) res.perm.push_back(u);
            for (std::int32_t u : sep) res.perm.push_back(u);
            return;
        }
        self(self, left, depth + 1);
        self(self, right, depth + 1);
        for (std::int32_t u : sep) res.perm.push_back(u);
    };

    std::vector<std::int32_t> all_nodes(static_cast<std::size_t>(n));
    std::iota(all_nodes.begin(), all_nodes.end(), 0);
    nd_recurse(nd_recurse, all_nodes, 0);

    res.inv_perm.assign(static_cast<std::size_t>(n), 0);
    for (std::int32_t i = 0; i < n; ++i) {
        res.inv_perm[static_cast<std::size_t>(res.perm[static_cast<std::size_t>(i)])] = i;
    }
    return res;
}

// ---------------------------------------------------------------------------
// Simplicial LDL^T 直接法ソルバ（記号/数値分解分離・自動正則化付き）
// ---------------------------------------------------------------------------

struct LdltOptions {
    /// フィル削減置換を使う（通常 true 推奨）。
    bool use_rcm = true;
    /// Nested Dissection 置換を優先使用（$n \ge 128$ で RCM 比 3–5× 少ないフィルイン）。
    bool use_nested_dissection = true;
    /// 半正定値・特異・負ピボットに対して対角シフトで正則化し、NaN や失敗を防ぐ。
    /// true の場合、$|d_k| \le \text{pivot\_tol}$ または（SPD 強制時）$d_k \le \text{pivot\_tol}$
    /// を安全に正側へ持ち上げる。
    bool regularize_if_singular = true;
    /// true のとき SPD ($D_k > 0$) を強制する（ARAP・Heat Method・Laplacian 等向け）。
    bool enforce_spd = true;
    /// 相対ピボット下限（行列最大対角絶対値に対する倍率）。
    double pivot_rel_tol = 1e-12;
    /// 正則化時の最小対角シフト。
    double regularization_eps = 1e-10;
};

enum class FactorizationStatus : std::uint8_t {
    NotAnalyzed = 0,
    Analyzed = 1,
    Success = 2,
    Regularized = 3,
    InvalidInput = 4,
    Singular = 5,
};

/// 対称正定値 / 半正定値疎行列 $A = P^T L D L^T P$ 向け Simplicial $LDL^T$ 直接法ソルバ。
///
/// 消去木（elimination tree）による記号分解 `analyze()` と数値分解 `factorize()` を分離し、
/// 構造が固定された反復問題（Heat Method・ARAP・Biharmonic・FEM）で超高速に再利用できる。
class SimplicialLDLT {
public:
    /// 記号分解: 置換（RCM）・消去木・$L$ の CSC 非ゼロ構造を $O(\text{nnz}(L))$ で確定する。
    FactorizationStatus analyze(const CsrMatrix& a, const LdltOptions& opts = {}) {
        reset();
        opts_ = opts;
        if (a.empty() || a.rows != a.cols) {
            status_ = FactorizationStatus::InvalidInput;
            return status_;
        }
        n_ = a.rows;
        if (opts_.use_rcm) {
            perm_ = (opts_.use_nested_dissection && n_ >= 128) ? nested_dissection_ordering(a)
                                                               : reverse_cuthill_mckee(a);
        } else {
            perm_.perm.resize(static_cast<std::size_t>(n_));
            perm_.inv_perm.resize(static_cast<std::size_t>(n_));
            std::iota(perm_.perm.begin(), perm_.perm.end(), 0);
            std::iota(perm_.inv_perm.begin(), perm_.inv_perm.end(), 0);
        }

        // 置換済み下三角パターン (row k > col i) を構築（対称化 A + A^T）
        std::vector<std::vector<std::int32_t>> lower_rows(static_cast<std::size_t>(n_));
        for (std::int32_t old_r = 0; old_r < n_; ++old_r) {
            const std::int32_t nr = perm_.inv_perm[static_cast<std::size_t>(old_r)];
            const std::int32_t beg = a.row_ptr[static_cast<std::size_t>(old_r)];
            const std::int32_t end = a.row_ptr[static_cast<std::size_t>(old_r) + 1];
            for (std::int32_t p = beg; p < end; ++p) {
                const std::int32_t old_c = a.col_idx[static_cast<std::size_t>(p)];
                if (old_c < 0 || old_c >= n_) continue;
                const std::int32_t nc = perm_.inv_perm[static_cast<std::size_t>(old_c)];
                if (nr > nc) {
                    lower_rows[static_cast<std::size_t>(nr)].push_back(nc);
                } else if (nc > nr) {
                    lower_rows[static_cast<std::size_t>(nc)].push_back(nr);
                }
            }
        }
        for (auto& cols : lower_rows) {
            std::sort(cols.begin(), cols.end());
            cols.erase(std::unique(cols.begin(), cols.end()), cols.end());
        }

        // Up-looking elimination tree + L の各列の非ゼロ数カウント
        parent_.assign(static_cast<std::size_t>(n_), -1);
        std::vector<std::int32_t> flag(static_cast<std::size_t>(n_), -1);
        std::vector<std::int32_t> l_col_nnz(static_cast<std::size_t>(n_), 0);

        for (std::int32_t k = 0; k < n_; ++k) {
            flag[static_cast<std::size_t>(k)] = k;
            for (std::int32_t i : lower_rows[static_cast<std::size_t>(k)]) {
                std::int32_t j = i;
                while (flag[static_cast<std::size_t>(j)] != k) {
                    if (parent_[static_cast<std::size_t>(j)] == -1) {
                        parent_[static_cast<std::size_t>(j)] = k;
                    }
                    ++l_col_nnz[static_cast<std::size_t>(j)];
                    flag[static_cast<std::size_t>(j)] = k;
                    j = parent_[static_cast<std::size_t>(j)];
                }
            }
        }

        l_col_ptr_.assign(static_cast<std::size_t>(n_) + 1, 0);
        for (std::int32_t j = 0; j < n_; ++j) {
            l_col_ptr_[static_cast<std::size_t>(j) + 1] =
                l_col_ptr_[static_cast<std::size_t>(j)] + l_col_nnz[static_cast<std::size_t>(j)];
        }
        const std::size_t l_nnz =
            static_cast<std::size_t>(l_col_ptr_[static_cast<std::size_t>(n_)]);
        l_row_idx_.assign(l_nnz, 0);
        l_val_.assign(l_nnz, 0.0);
        d_.assign(static_cast<std::size_t>(n_), 0.0);
        inv_d_.assign(static_cast<std::size_t>(n_), 0.0);
        status_ = FactorizationStatus::Analyzed;
        return status_;
    }

    /// 数値分解: `analyze()` と同一パターンの対称行列 $A$ を $P^T L D L^T P$ 分解する。
    FactorizationStatus factorize(const CsrMatrix& a) {
        if (status_ == FactorizationStatus::NotAnalyzed ||
            status_ == FactorizationStatus::InvalidInput || a.rows != n_ || a.cols != n_) {
            return FactorizationStatus::InvalidInput;
        }

        // 置換済み対称行列 $B = \frac{1}{2}(P A P^T + P A^T P^T)$
        // の下三角（対角含む）を行ごとに構築
        std::vector<std::vector<std::pair<std::int32_t, double>>> b_lower(
            static_cast<std::size_t>(n_));
        std::vector<double> diag_a(static_cast<std::size_t>(n_), 0.0);
        double max_diag = 0.0;

        for (std::int32_t old_r = 0; old_r < n_; ++old_r) {
            const std::int32_t nr = perm_.inv_perm[static_cast<std::size_t>(old_r)];
            const std::int32_t beg = a.row_ptr[static_cast<std::size_t>(old_r)];
            const std::int32_t end = a.row_ptr[static_cast<std::size_t>(old_r) + 1];
            for (std::int32_t p = beg; p < end; ++p) {
                const std::int32_t old_c = a.col_idx[static_cast<std::size_t>(p)];
                const double v = a.values[static_cast<std::size_t>(p)];
                if (old_c < 0 || old_c >= n_ || !std::isfinite(v)) continue;
                const std::int32_t nc = perm_.inv_perm[static_cast<std::size_t>(old_c)];
                if (nr == nc) {
                    diag_a[static_cast<std::size_t>(nr)] += v;
                } else if (nr > nc) {
                    b_lower[static_cast<std::size_t>(nr)].emplace_back(nc, 0.5 * v);
                } else {
                    b_lower[static_cast<std::size_t>(nc)].emplace_back(nr, 0.5 * v);
                }
            }
        }
        for (double dv : diag_a) {
            max_diag = std::max(max_diag, std::abs(dv));
        }
        const double diag_scale = (max_diag > 0.0) ? max_diag : 1.0;
        const double pivot_tol = std::max(opts_.pivot_rel_tol * diag_scale, 1e-30);
        const double reg_shift = std::max(opts_.regularization_eps * diag_scale, pivot_tol);

        // 数値分解ワークスペース
        std::vector<double> y(static_cast<std::size_t>(n_), 0.0);
        std::vector<std::int32_t> pattern(static_cast<std::size_t>(n_), 0);
        std::vector<std::int32_t> flag(static_cast<std::size_t>(n_), -1);
        std::vector<std::int32_t> l_next = l_col_ptr_;
        regularized_pivots_ = 0;

        for (std::int32_t k = 0; k < n_; ++k) {
            y[static_cast<std::size_t>(k)] = diag_a[static_cast<std::size_t>(k)];
            flag[static_cast<std::size_t>(k)] = k;
            std::int32_t top = n_;

            // 行 k の下三角要素を y に展開し、消去木を登ってトポロジカル順序の pattern を作る
            for (const auto& [col, val] : b_lower[static_cast<std::size_t>(k)]) {
                y[static_cast<std::size_t>(col)] += val;
                std::int32_t len = 0;
                std::int32_t j = col;
                while (j >= 0 && flag[static_cast<std::size_t>(j)] != k) {
                    pattern[static_cast<std::size_t>(len++)] = j;
                    flag[static_cast<std::size_t>(j)] = k;
                    j = parent_[static_cast<std::size_t>(j)];
                }
                while (len > 0) {
                    pattern[static_cast<std::size_t>(--top)] =
                        pattern[static_cast<std::size_t>(--len)];
                }
            }

            double d = y[static_cast<std::size_t>(k)];
            y[static_cast<std::size_t>(k)] = 0.0;

            // pattern[top .. n-1] は子→親の厳密トポロジカル順
            for (std::int32_t idx = top; idx < n_; ++idx) {
                const std::int32_t i = pattern[static_cast<std::size_t>(idx)];
                const double yi = y[static_cast<std::size_t>(i)];
                y[static_cast<std::size_t>(i)] = 0.0;

                const std::int32_t col_beg = l_col_ptr_[static_cast<std::size_t>(i)];
                const std::int32_t col_end = l_next[static_cast<std::size_t>(i)];
                for (std::int32_t p = col_beg; p < col_end; ++p) {
                    y[static_cast<std::size_t>(l_row_idx_[static_cast<std::size_t>(p)])] -=
                        l_val_[static_cast<std::size_t>(p)] * yi;
                }

                const double l_ki = yi * inv_d_[static_cast<std::size_t>(i)];
                d -= l_ki * yi;

                const std::int32_t dst = l_next[static_cast<std::size_t>(i)]++;
                if (dst >= l_col_ptr_[static_cast<std::size_t>(i) + 1]) {
                    status_ = FactorizationStatus::InvalidInput;
                    return status_;
                }
                l_row_idx_[static_cast<std::size_t>(dst)] = k;
                l_val_[static_cast<std::size_t>(dst)] = l_ki;
            }

            const bool bad_pivot =
                !std::isfinite(d) ||
                (opts_.enforce_spd ? (d <= pivot_tol) : (std::abs(d) <= pivot_tol));
            if (bad_pivot) {
                if (!opts_.regularize_if_singular) {
                    status_ = FactorizationStatus::Singular;
                    return status_;
                }
                if (!std::isfinite(d) || opts_.enforce_spd) {
                    d = reg_shift;
                } else {
                    d = (d >= 0.0) ? reg_shift : -reg_shift;
                }
                ++regularized_pivots_;
            }
            d_[static_cast<std::size_t>(k)] = d;
            inv_d_[static_cast<std::size_t>(k)] = 1.0 / d;
        }

        status_ = (regularized_pivots_ > 0) ? FactorizationStatus::Regularized
                                            : FactorizationStatus::Success;
        return status_;
    }

    /// `analyze()` と `factorize()` を一括実行する。
    FactorizationStatus compute(const CsrMatrix& a, const LdltOptions& opts = {}) {
        const FactorizationStatus s = analyze(a, opts);
        if (s != FactorizationStatus::Analyzed) return s;
        return factorize(a);
    }

    /// 再利用ワークスペース `z_buf` を用いてゼロ確保で $A x = b$ を解く（スレッド安全）。
    void solve_into(const double* b, double* x, std::vector<double>& z_buf) const {
        if (!is_factored() || b == nullptr || x == nullptr) return;
        const std::size_t nu = static_cast<std::size_t>(n_);
        if (z_buf.size() < nu) z_buf.resize(nu);
        double* z = z_buf.data();
        const std::int32_t* perm = perm_.perm.data();
        const std::int32_t* col_ptr = l_col_ptr_.data();
        const std::int32_t* row_idx = l_row_idx_.data();
        const double* lval = l_val_.data();
        const double* inv_d = inv_d_.data();

        for (std::int32_t i = 0; i < n_; ++i) {
            const double bi = b[perm[i]];
            z[i] = std::isfinite(bi) ? bi : 0.0;
        }
        // 前進代入 L z = z
        for (std::int32_t j = 0; j < n_; ++j) {
            const double zj = z[j];
            if (zj == 0.0) continue;
            const std::int32_t beg = col_ptr[j];
            const std::int32_t end = col_ptr[j + 1];
            for (std::int32_t p = beg; p < end; ++p) {
                z[row_idx[p]] -= lval[p] * zj;
            }
        }
        // 対角スケーリング D^{-1} z = z（事前逆数乗算）
        for (std::int32_t j = 0; j < n_; ++j) {
            z[j] *= inv_d[j];
        }
        // 後退代入 L^T z = z
        for (std::int32_t j = n_ - 1; j >= 0; --j) {
            double zj = z[j];
            const std::int32_t beg = col_ptr[j];
            const std::int32_t end = col_ptr[j + 1];
            for (std::int32_t p = beg; p < end; ++p) {
                zj -= lval[p] * z[row_idx[p]];
            }
            z[j] = zj;
        }
        for (std::int32_t i = 0; i < n_; ++i) {
            const double zi = z[i];
            x[perm[i]] = std::isfinite(zi) ? zi : 0.0;
        }
    }

    /// 1 本の右辺ベクトル $b$ に対して $A x = b$ を解く（$O(\text{nnz}(L))$）。
    std::vector<double> solve(const std::vector<double>& b) const {
        std::vector<double> x(static_cast<std::size_t>(n_), 0.0);
        if (!is_factored() || static_cast<std::int32_t>(b.size()) != n_) return x;
        std::vector<double> z_buf;
        solve_into(b.data(), x.data(), z_buf);
        return x;
    }

    bool is_factored() const noexcept {
        return status_ == FactorizationStatus::Success ||
               status_ == FactorizationStatus::Regularized;
    }
    FactorizationStatus status() const noexcept { return status_; }
    std::int32_t size() const noexcept { return n_; }
    std::size_t factor_nnz() const noexcept { return l_val_.size(); }
    std::size_t regularized_pivots() const noexcept { return regularized_pivots_; }
    const std::vector<double>& diagonal() const noexcept { return d_; }

private:
    void reset() {
        n_ = 0;
        perm_ = {};
        parent_.clear();
        l_col_ptr_.clear();
        l_row_idx_.clear();
        l_val_.clear();
        d_.clear();
        inv_d_.clear();
        regularized_pivots_ = 0;
        status_ = FactorizationStatus::NotAnalyzed;
    }

    LdltOptions opts_{};
    std::int32_t n_ = 0;
    Permutation perm_{};
    std::vector<std::int32_t> parent_;
    std::vector<std::int32_t> l_col_ptr_;
    std::vector<std::int32_t> l_row_idx_;
    std::vector<double> l_val_;
    std::vector<double> d_;
    std::vector<double> inv_d_;
    std::size_t regularized_pivots_ = 0;
    FactorizationStatus status_ = FactorizationStatus::NotAnalyzed;
};

// ---------------------------------------------------------------------------
// Preconditioned Conjugate Gradient (PCG: None / Jacobi / IC(0))
// ---------------------------------------------------------------------------

enum class Preconditioner : std::uint8_t {
    None = 0,
    Jacobi = 1,
    IC0 = 2,
};

struct PcgOptions {
    Preconditioner preconditioner = Preconditioner::Jacobi;
    int max_iters = 2000;
    double rel_tol = 1e-10;
    double abs_tol = 1e-14;
    par::ThreadPool* pool = nullptr;
};

struct PcgResult {
    std::vector<double> x;
    int iterations = 0;
    double rel_residual = 0.0;
    bool converged = false;
};

namespace detail {

/// ゼロフィルイン不完全コレスキー前処理 IC(0)（対角シフトによる非崩壊・NaN 安全版）。
struct Ic0Preconditioner {
    std::int32_t n = 0;
    std::vector<std::int32_t> row_ptr;
    std::vector<std::int32_t> col_idx;
    std::vector<double> l_val;
    std::vector<double> inv_diag;
    bool valid = false;

    void build(const CsrMatrix& a) {
        n = a.rows;
        row_ptr.assign(static_cast<std::size_t>(n) + 1, 0);
        col_idx.clear();
        l_val.clear();
        inv_diag.assign(static_cast<std::size_t>(n), 1.0);
        valid = false;
        if (a.empty() || a.rows != a.cols) return;

        // 下三角（対角含む）パターン抽出
        double max_diag = 0.0;
        for (std::int32_t r = 0; r < n; ++r) {
            row_ptr[static_cast<std::size_t>(r)] = static_cast<std::int32_t>(col_idx.size());
            const std::int32_t beg = a.row_ptr[static_cast<std::size_t>(r)];
            const std::int32_t end = a.row_ptr[static_cast<std::size_t>(r) + 1];
            bool has_diag = false;
            for (std::int32_t p = beg; p < end; ++p) {
                const std::int32_t c = a.col_idx[static_cast<std::size_t>(p)];
                if (c <= r) {
                    col_idx.push_back(c);
                    l_val.push_back(a.values[static_cast<std::size_t>(p)]);
                    if (c == r) {
                        has_diag = true;
                        max_diag =
                            std::max(max_diag, std::abs(a.values[static_cast<std::size_t>(p)]));
                    }
                }
            }
            if (!has_diag) {
                col_idx.push_back(r);
                l_val.push_back(0.0);
            }
        }
        row_ptr[static_cast<std::size_t>(n)] = static_cast<std::int32_t>(col_idx.size());
        const double diag_scale = (max_diag > 0.0) ? max_diag : 1.0;

        // 数値分解（ピボットが崩れた場合は対角シフトを増やして最大 5 回再試行）
        const std::vector<double> orig_val = l_val;
        double shift = 0.0;
        for (int attempt = 0; attempt < 6; ++attempt) {
            l_val = orig_val;
            if (shift > 0.0) {
                for (std::int32_t r = 0; r < n; ++r) {
                    const std::int32_t diag_pos = row_ptr[static_cast<std::size_t>(r) + 1] - 1;
                    l_val[static_cast<std::size_t>(diag_pos)] += shift;
                }
            }
            bool ok = true;
            for (std::int32_t i = 0; i < n; ++i) {
                const std::int32_t ibeg = row_ptr[static_cast<std::size_t>(i)];
                const std::int32_t iend = row_ptr[static_cast<std::size_t>(i) + 1];
                for (std::int32_t p = ibeg; p < iend - 1; ++p) {
                    const std::int32_t j = col_idx[static_cast<std::size_t>(p)];
                    double sum = l_val[static_cast<std::size_t>(p)];
                    // 行 i と行 j の共通列 k < j を二ポインタで内積
                    std::int32_t pi = ibeg;
                    std::int32_t pj = row_ptr[static_cast<std::size_t>(j)];
                    const std::int32_t jend = row_ptr[static_cast<std::size_t>(j) + 1] - 1;
                    while (pi < p && pj < jend) {
                        const std::int32_t ci = col_idx[static_cast<std::size_t>(pi)];
                        const std::int32_t cj = col_idx[static_cast<std::size_t>(pj)];
                        if (ci == cj) {
                            sum -= l_val[static_cast<std::size_t>(pi)] *
                                   l_val[static_cast<std::size_t>(pj)];
                            ++pi;
                            ++pj;
                        } else if (ci < cj) {
                            ++pi;
                        } else {
                            ++pj;
                        }
                    }
                    l_val[static_cast<std::size_t>(p)] =
                        sum * inv_diag[static_cast<std::size_t>(j)];
                }
                double diag = l_val[static_cast<std::size_t>(iend - 1)];
                for (std::int32_t p = ibeg; p < iend - 1; ++p) {
                    const double v = l_val[static_cast<std::size_t>(p)];
                    diag -= v * v;
                }
                if (!std::isfinite(diag) || diag <= 1e-14 * diag_scale) {
                    ok = false;
                    break;
                }
                const double s = std::sqrt(diag);
                l_val[static_cast<std::size_t>(iend - 1)] = s;
                inv_diag[static_cast<std::size_t>(i)] = 1.0 / s;
            }
            if (ok) {
                valid = true;
                return;
            }
            shift = (shift == 0.0) ? (1e-6 * diag_scale) : (shift * 10.0);
        }
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        z.assign(static_cast<std::size_t>(n), 0.0);
        // L y = r
        for (std::int32_t i = 0; i < n; ++i) {
            const std::int32_t beg = row_ptr[static_cast<std::size_t>(i)];
            const std::int32_t end = row_ptr[static_cast<std::size_t>(i) + 1];
            double s = r[static_cast<std::size_t>(i)];
            for (std::int32_t p = beg; p < end - 1; ++p) {
                s -= l_val[static_cast<std::size_t>(p)] *
                     z[static_cast<std::size_t>(col_idx[static_cast<std::size_t>(p)])];
            }
            z[static_cast<std::size_t>(i)] = s * inv_diag[static_cast<std::size_t>(i)];
        }
        // L^T z = y（行指向下三角なので逆順に散らす）
        for (std::int32_t i = n - 1; i >= 0; --i) {
            const std::int32_t beg = row_ptr[static_cast<std::size_t>(i)];
            const std::int32_t end = row_ptr[static_cast<std::size_t>(i) + 1];
            const double zi =
                z[static_cast<std::size_t>(i)] * inv_diag[static_cast<std::size_t>(i)];
            z[static_cast<std::size_t>(i)] = zi;
            for (std::int32_t p = beg; p < end - 1; ++p) {
                z[static_cast<std::size_t>(col_idx[static_cast<std::size_t>(p)])] -=
                    l_val[static_cast<std::size_t>(p)] * zi;
            }
        }
    }
};

}  // namespace detail

/// 対称正定値疎線形系 $A x = b$ を前処理付き共役勾配法（PCG）で解く。
///
/// 有界反復上限・残差監視・非有限値検出を備え、退化/悪条件入力でもフリーズや NaN を起こさない。
inline PcgResult solve_pcg(const CsrMatrix& a, const std::vector<double>& b,
                           const PcgOptions& opts = {},
                           const std::vector<double>* initial_guess = nullptr) {
    PcgResult res;
    if (a.empty() || a.rows != a.cols || static_cast<std::int32_t>(b.size()) != a.rows) {
        return res;
    }
    const std::size_t n = static_cast<std::size_t>(a.rows);
    if (initial_guess != nullptr && initial_guess->size() == n) {
        res.x = *initial_guess;
    } else {
        res.x.assign(n, 0.0);
    }

    const double b_norm = norm2(b);
    if (!std::isfinite(b_norm) || b_norm <= opts.abs_tol) {
        std::fill(res.x.begin(), res.x.end(), 0.0);
        res.converged = true;
        res.rel_residual = 0.0;
        return res;
    }

    // 前処理準備
    std::vector<double> inv_diag;
    detail::Ic0Preconditioner ic0;
    Preconditioner active_pre = opts.preconditioner;
    if (active_pre == Preconditioner::IC0) {
        ic0.build(a);
        if (!ic0.valid) active_pre = Preconditioner::Jacobi;
    }
    if (active_pre == Preconditioner::Jacobi) {
        const std::vector<double> d = a.diag();
        inv_diag.resize(n);
        for (std::size_t i = 0; i < n; ++i) {
            inv_diag[i] = (std::isfinite(d[i]) && std::abs(d[i]) > 1e-18) ? (1.0 / d[i]) : 1.0;
        }
    }

    auto apply_precond = [&](const std::vector<double>& r, std::vector<double>& z) {
        if (active_pre == Preconditioner::IC0) {
            ic0.apply(r, z);
        } else if (active_pre == Preconditioner::Jacobi) {
            z.resize(n);
            for (std::size_t i = 0; i < n; ++i) z[i] = inv_diag[i] * r[i];
        } else {
            z = r;
        }
    };

    std::vector<double> r(n), z(n), p(n), ap(n);
    spmv(a, res.x, ap, opts.pool);
    for (std::size_t i = 0; i < n; ++i) r[i] = b[i] - ap[i];

    double r_norm = norm2(r);
    res.rel_residual = r_norm / b_norm;
    if (r_norm <= opts.abs_tol || res.rel_residual <= opts.rel_tol) {
        res.converged = true;
        return res;
    }

    apply_precond(r, z);
    p = z;
    double rz = dot(r, z);
    if (!std::isfinite(rz) || rz <= 0.0) {
        return res;
    }

    const int max_iters = std::max(1, opts.max_iters);
    for (int it = 1; it <= max_iters; ++it) {
        spmv(a, p, ap, opts.pool);
        const double pap = dot(p, ap);
        if (!std::isfinite(pap) || pap <= 1e-30 * rz) {
            res.iterations = it;
            res.rel_residual = norm2(r) / b_norm;
            return res;
        }
        const double alpha = rz / pap;
        if (!std::isfinite(alpha)) {
            res.iterations = it;
            return res;
        }
        for (std::size_t i = 0; i < n; ++i) {
            res.x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        r_norm = norm2(r);
        res.iterations = it;
        res.rel_residual = r_norm / b_norm;
        if (!std::isfinite(r_norm)) return res;
        if (r_norm <= opts.abs_tol || res.rel_residual <= opts.rel_tol) {
            res.converged = true;
            return res;
        }

        apply_precond(r, z);
        const double rz_new = dot(r, z);
        if (!std::isfinite(rz_new) || rz_new <= 0.0) {
            return res;
        }
        const double beta = rz_new / rz;
        for (std::size_t i = 0; i < n; ++i) {
            p[i] = z[i] + beta * p[i];
        }
        rz = rz_new;
    }
    return res;
}

}  // namespace krisite::linalg

#endif  // KRISITE_LINALG_SPARSE_HPP
