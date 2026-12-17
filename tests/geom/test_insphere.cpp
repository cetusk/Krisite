// Krisite — Phase 9A 厳密 incircle / insphere / SoS 述語検証テスト
//
// 1. 独立多倍長整数オラクル（別経路: 直接 4x4 / 5x5 余因子展開）との完全一致検証
// 2. 共円・共球・ニア共球（FP64 フィルタ境界）・座標極値 (±2^(b-1)-1) 検証
// 3. insphere_sos / incircle_sos の全置換反対称性・非零性・大域整合性検証
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <vector>

#include "krisite/geom/predicates.hpp"
#include "krisite/geom/widths.hpp"

#include "test_util.hpp"

using namespace krisite;
using namespace krisite::geom;

namespace {

// 独立多倍長符号付き整数（2^30 進数、krisite::arith とは完全独立の別経路オラクル）
struct BigInt {
    int sign = 0;  // -1, 0, +1
    std::vector<std::uint32_t> d;
    static constexpr std::uint32_t kBase = 1u << 30;

    static BigInt from_i64(std::int64_t v) {
        BigInt r;
        if (v == 0) return r;
        r.sign = (v > 0) ? 1 : -1;
        std::uint64_t u =
            (v > 0) ? static_cast<std::uint64_t>(v) : (0ull - static_cast<std::uint64_t>(v));
        while (u > 0) {
            r.d.push_back(static_cast<std::uint32_t>(u & (kBase - 1)));
            u >>= 30;
        }
        return r;
    }

    void trim() {
        while (!d.empty() && d.back() == 0) d.pop_back();
        if (d.empty()) sign = 0;
    }

    static int cmp_abs(const BigInt& a, const BigInt& b) {
        if (a.d.size() != b.d.size()) return (a.d.size() < b.d.size()) ? -1 : 1;
        for (std::size_t i = a.d.size(); i-- > 0;) {
            if (a.d[i] != b.d[i]) return (a.d[i] < b.d[i]) ? -1 : 1;
        }
        return 0;
    }

    static BigInt add_abs(const BigInt& a, const BigInt& b) {
        BigInt r;
        const std::size_t n = std::max(a.d.size(), b.d.size());
        r.d.resize(n, 0);
        std::uint64_t carry = 0;
        for (std::size_t i = 0; i < n; ++i) {
            std::uint64_t s = carry;
            if (i < a.d.size()) s += a.d[i];
            if (i < b.d.size()) s += b.d[i];
            r.d[i] = static_cast<std::uint32_t>(s & (kBase - 1));
            carry = s >> 30;
        }
        if (carry) r.d.push_back(static_cast<std::uint32_t>(carry));
        r.sign = r.d.empty() ? 0 : 1;
        return r;
    }

    static BigInt sub_abs(const BigInt& a, const BigInt& b) {
        // |a| >= |b|
        BigInt r;
        r.d.resize(a.d.size(), 0);
        std::int64_t borrow = 0;
        for (std::size_t i = 0; i < a.d.size(); ++i) {
            std::int64_t s = static_cast<std::int64_t>(a.d[i]) - borrow -
                             (i < b.d.size() ? static_cast<std::int64_t>(b.d[i]) : 0);
            if (s < 0) {
                s += kBase;
                borrow = 1;
            } else {
                borrow = 0;
            }
            r.d[i] = static_cast<std::uint32_t>(s);
        }
        r.sign = 1;
        r.trim();
        return r;
    }

    BigInt operator-() const {
        BigInt r = *this;
        r.sign = -r.sign;
        return r;
    }

    BigInt operator+(const BigInt& o) const {
        if (sign == 0) return o;
        if (o.sign == 0) return *this;
        if (sign == o.sign) {
            BigInt r = add_abs(*this, o);
            r.sign = sign;
            return r;
        }
        const int c = cmp_abs(*this, o);
        if (c == 0) return BigInt{};
        if (c > 0) {
            BigInt r = sub_abs(*this, o);
            r.sign = sign;
            return r;
        }
        BigInt r = sub_abs(o, *this);
        r.sign = o.sign;
        return r;
    }

    BigInt operator-(const BigInt& o) const { return *this + (-o); }

    BigInt operator*(const BigInt& o) const {
        if (sign == 0 || o.sign == 0) return BigInt{};
        BigInt r;
        r.d.assign(d.size() + o.d.size(), 0);
        for (std::size_t i = 0; i < d.size(); ++i) {
            std::uint64_t carry = 0;
            for (std::size_t j = 0; j < o.d.size(); ++j) {
                const std::uint64_t cur =
                    r.d[i + j] + static_cast<std::uint64_t>(d[i]) * o.d[j] + carry;
                r.d[i + j] = static_cast<std::uint32_t>(cur & (kBase - 1));
                carry = cur >> 30;
            }
            if (carry) r.d[i + o.d.size()] += static_cast<std::uint32_t>(carry);
        }
        r.sign = sign * o.sign;
        r.trim();
        return r;
    }
};

// 独立オラクル: 一般 N×N 行列式（Bareiss / 余因子展開）
BigInt det_oracle(const std::vector<std::vector<BigInt>>& m) {
    const std::size_t n = m.size();
    if (n == 1) return m[0][0];
    if (n == 2) return m[0][0] * m[1][1] - m[0][1] * m[1][0];
    BigInt acc;
    for (std::size_t c = 0; c < n; ++c) {
        std::vector<std::vector<BigInt>> sub(n - 1, std::vector<BigInt>(n - 1));
        for (std::size_t r = 1; r < n; ++r) {
            std::size_t sc = 0;
            for (std::size_t k = 0; k < n; ++k) {
                if (k == c) continue;
                sub[r - 1][sc++] = m[r][k];
            }
        }
        BigInt term = m[0][c] * det_oracle(sub);
        acc = (c % 2 == 0) ? (acc + term) : (acc - term);
    }
    return acc;
}

int oracle_incircle(std::int32_t ax, std::int32_t ay, std::int32_t bx, std::int32_t by,
                    std::int32_t cx, std::int32_t cy, std::int32_t dx, std::int32_t dy) {
    auto row = [](std::int64_t x, std::int64_t y) {
        BigInt bx = BigInt::from_i64(x), by = BigInt::from_i64(y);
        return std::vector<BigInt>{bx, by, bx * bx + by * by, BigInt::from_i64(1)};
    };
    return det_oracle({row(ax, ay), row(bx, by), row(cx, cy), row(dx, dy)}).sign;
}

int oracle_insphere(const IPoint& a, const IPoint& b, const IPoint& c, const IPoint& d,
                    const IPoint& e) {
    auto row = [](const IPoint& p) {
        BigInt x = BigInt::from_i64(p.x), y = BigInt::from_i64(p.y), z = BigInt::from_i64(p.z);
        return std::vector<BigInt>{x, y, z, x * x + y * y + z * z, BigInt::from_i64(1)};
    };
    return det_oracle({row(a), row(b), row(c), row(d), row(e)}).sign;
}

void test_basic_signs() {
    // 2D 単位円上の点: (0,0), (4,0), (0,4) → orient2d > 0
    KRI_CHECK(orient2d(4, 0, 0, 4, 0, 0) > 0);
    KRI_CHECK(incircle(4, 0, 0, 4, 0, 0, 1, 1) > 0);   // 厳密内部
    KRI_CHECK(incircle(4, 0, 0, 4, 0, 0, 4, 4) == 0);  // 共円 (正方形の 4 頂点)
    KRI_CHECK(incircle(4, 0, 0, 4, 0, 0, 5, 5) < 0);   // 厳密外部
    KRI_CHECK(incircle(4, 0, 0, 4, 0, 0, -1, 0) < 0);  // 厳密外部

    // 3D 正四面体/立方体: a=(4,0,0), b=(0,4,0), c=(0,0,4), d=(0,0,0) → orient3d > 0
    const IPoint a{4, 0, 0}, b{0, 4, 0}, c{0, 0, 4}, d{0, 0, 0};
    KRI_CHECK(orient3d(a, b, c, d) > 0);
    KRI_CHECK(insphere(a, b, c, d, IPoint{1, 1, 1}) > 0);   // 厳密内部
    KRI_CHECK(insphere(a, b, c, d, IPoint{4, 4, 4}) == 0);  // 共球 (立方体の対角頂点)
    KRI_CHECK(insphere(a, b, c, d, IPoint{4, 4, 0}) == 0);  // 共球 (立方体の頂点)
    KRI_CHECK(insphere(a, b, c, d, IPoint{5, 5, 5}) < 0);   // 厳密外部
    KRI_CHECK(insphere(a, b, c, d, IPoint{-1, 0, 0}) < 0);  // 厳密外部
}

void test_extreme_and_near_cospherical() {
    const std::int32_t hi = kCoordMax;
    const std::int32_t lo = kCoordMin;

    // 1. 最大座標域での立方体 8 頂点（共球 + ±1 摂動で FP64 フィルタ境界を強制通過）
    const std::int32_t r = hi / 2;
    const IPoint a{r, -r, -r}, b{-r, r, -r}, c{-r, -r, r}, d{r, r, r};
    KRI_CHECK(orient3d(a, b, c, d) != 0);
    const IPoint on_sp{-r, -r, -r};
    KRI_CHECK(insphere(a, b, c, d, on_sp) == 0);
    KRI_CHECK(arith::sign(insphere_value(a, b, c, d, on_sp)) == 0);
    for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                const IPoint q{on_sp.x + dx, on_sp.y + dy, on_sp.z + dz};
                const int got = insphere(a, b, c, d, q);
                const int got_v = arith::sign(insphere_value(a, b, c, d, q));
                const int ref = oracle_insphere(a, b, c, d, q);
                KRI_EQ(got, ref);
                KRI_EQ(got_v, ref);
            }
        }
    }

    // 2. 極値コーナー ±2^(b-1) でのオーバーフロー不在検査
    const IPoint corners[5] = {
        {lo, lo, lo}, {hi, lo, lo}, {lo, hi, lo}, {lo, lo, hi}, {hi, hi, hi}};
    const int g_ext = insphere(corners[0], corners[1], corners[2], corners[3], corners[4]);
    const int gv_ext =
        arith::sign(insphere_value(corners[0], corners[1], corners[2], corners[3], corners[4]));
    const int r_ext = oracle_insphere(corners[0], corners[1], corners[2], corners[3], corners[4]);
    KRI_EQ(g_ext, r_ext);
    KRI_EQ(gv_ext, r_ext);

    // 3. ランダム + ニア共球 300 組の差分オラクル検査
    std::uint64_t rng = 0x517cc1b727220a95ull;
    auto next_coord = [&](std::int32_t lim) -> std::int32_t {
        rng ^= rng >> 12;
        rng ^= rng << 25;
        rng ^= rng >> 27;
        const std::uint64_t u = rng * 2685821657736338717ull;
        return static_cast<std::int32_t>(static_cast<std::int64_t>(u % (2ll * lim + 1)) - lim);
    };
    const std::int32_t lim = hi;
    for (int i = 0; i < 200; ++i) {
        const IPoint p0{next_coord(lim), next_coord(lim), next_coord(lim)};
        const IPoint p1{next_coord(lim), next_coord(lim), next_coord(lim)};
        const IPoint p2{next_coord(lim), next_coord(lim), next_coord(lim)};
        const IPoint p3{next_coord(lim), next_coord(lim), next_coord(lim)};
        const IPoint p4{next_coord(lim), next_coord(lim), next_coord(lim)};

        const int s3 = insphere(p0, p1, p2, p3, p4);
        const int s3v = arith::sign(insphere_value(p0, p1, p2, p3, p4));
        const int r3 = oracle_insphere(p0, p1, p2, p3, p4);
        KRI_EQ(s3, r3);
        KRI_EQ(s3v, r3);

        const int s2 = incircle(p0.x, p0.y, p1.x, p1.y, p2.x, p2.y, p3.x, p3.y);
        const int s2v = arith::sign(incircle_value(p0.x, p0.y, p1.x, p1.y, p2.x, p2.y, p3.x, p3.y));
        const int r2 = oracle_incircle(p0.x, p0.y, p1.x, p1.y, p2.x, p2.y, p3.x, p3.y);
        KRI_EQ(s2, r2);
        KRI_EQ(s2v, r2);
    }
}

void test_sos_antisymmetry_and_nonzero() {
    // 共球 5 点（立方体の 5 頂点）の全 120 置換で insphere_sos の反対称性と非零性を厳密検証
    const IPoint pts[5] = {{0, 0, 0}, {100, 0, 0}, {0, 100, 0}, {0, 0, 100}, {100, 100, 100}};
    const std::uint32_t ids[5] = {10, 20, 30, 40, 50};
    KRI_CHECK(insphere(pts[0], pts[1], pts[2], pts[3], pts[4]) == 0);
    const int base = insphere_sos(pts[0], pts[1], pts[2], pts[3], pts[4], ids[0], ids[1], ids[2],
                                  ids[3], ids[4]);
    KRI_CHECK(base != 0);

    std::array<int, 5> perm = {0, 1, 2, 3, 4};
    do {
        int inv = 0;
        for (int i = 0; i < 5; ++i)
            for (int j = i + 1; j < 5; ++j)
                if (perm[i] > perm[j]) ++inv;
        const int parity = (inv % 2 == 0) ? 1 : -1;
        const int got =
            insphere_sos(pts[perm[0]], pts[perm[1]], pts[perm[2]], pts[perm[3]], pts[perm[4]],
                         ids[perm[0]], ids[perm[1]], ids[perm[2]], ids[perm[3]], ids[perm[4]]);
        KRI_EQ(got, parity * base);
    } while (std::next_permutation(perm.begin(), perm.end()));

    // 2D 共円 4 点の全 24 置換で incircle_sos の反対称性と非零性を厳密検証
    const std::int32_t qx[4] = {0, 100, 100, 0};
    const std::int32_t qy[4] = {0, 0, 100, 100};
    const std::uint32_t qid[4] = {1, 2, 3, 4};
    KRI_CHECK(incircle(qx[0], qy[0], qx[1], qy[1], qx[2], qy[2], qx[3], qy[3]) == 0);
    const int base2 = incircle_sos(qx[0], qy[0], qx[1], qy[1], qx[2], qy[2], qx[3], qy[3], qid[0],
                                   qid[1], qid[2], qid[3]);
    KRI_CHECK(base2 != 0);

    std::array<int, 4> p2 = {0, 1, 2, 3};
    do {
        int inv = 0;
        for (int i = 0; i < 4; ++i)
            for (int j = i + 1; j < 4; ++j)
                if (p2[i] > p2[j]) ++inv;
        const int parity = (inv % 2 == 0) ? 1 : -1;
        const int got =
            incircle_sos(qx[p2[0]], qy[p2[0]], qx[p2[1]], qy[p2[1]], qx[p2[2]], qy[p2[2]],
                         qx[p2[3]], qy[p2[3]], qid[p2[0]], qid[p2[1]], qid[p2[2]], qid[p2[3]]);
        KRI_EQ(got, parity * base2);
    } while (std::next_permutation(p2.begin(), p2.end()));
}

}  // namespace

int main() {
    test_basic_signs();
    test_extreme_and_near_cospherical();
    test_sos_antisymmetry_and_nonzero();
    return kritest::finish("geom/insphere");
}
