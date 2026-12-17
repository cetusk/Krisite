// Krisite — Phase 9A 厳密 incircle / insphere GMP 差分テスト（テスト専用・LGPL 隔離）
//
// `gmp_oracle.hpp`（C `<gmp.h>`）を用い、独立経路で厳密符号・厳密値・ビット幅上界を検証する。
#include <cstdint>
#include <cstdio>
#include <cstdlib>

#include "krisite/geom/predicates.hpp"
#include "krisite/geom/widths.hpp"

#include "gmp_oracle.hpp"
#include "test_util.hpp"

using namespace krisite;
using namespace krisite::geom;
using kritest::oracle::to_mpz;
using kritest::oracle::Z;

namespace {

Z z_sub(std::int32_t a, std::int32_t b) {
    Z za(static_cast<long>(a)), zb(static_cast<long>(b)), r;
    mpz_sub(r.get(), za.get(), zb.get());
    return r;
}

Z z_mul(const Z& a, const Z& b) {
    Z r;
    mpz_mul(r.get(), a.get(), b.get());
    return r;
}

Z z_add(const Z& a, const Z& b) {
    Z r;
    mpz_add(r.get(), a.get(), b.get());
    return r;
}

Z z_subz(const Z& a, const Z& b) {
    Z r;
    mpz_sub(r.get(), a.get(), b.get());
    return r;
}

Z gmp_incircle_val(std::int32_t ax, std::int32_t ay, std::int32_t bx, std::int32_t by,
                   std::int32_t cx, std::int32_t cy, std::int32_t dx, std::int32_t dy) {
    const Z u0 = z_sub(ax, dx), v0 = z_sub(ay, dy);
    const Z u1 = z_sub(bx, dx), v1 = z_sub(by, dy);
    const Z u2 = z_sub(cx, dx), v2 = z_sub(cy, dy);
    const Z l0 = z_add(z_mul(u0, u0), z_mul(v0, v0));
    const Z l1 = z_add(z_mul(u1, u1), z_mul(v1, v1));
    const Z l2 = z_add(z_mul(u2, u2), z_mul(v2, v2));
    const Z m0 = z_subz(z_mul(u1, v2), z_mul(v1, u2));
    const Z m1 = z_subz(z_mul(u0, v2), z_mul(v0, u2));
    const Z m2 = z_subz(z_mul(u0, v1), z_mul(v0, u1));
    return z_add(z_subz(z_mul(l0, m0), z_mul(l1, m1)), z_mul(l2, m2));
}

Z gmp_insphere_val(const IPoint& a, const IPoint& b, const IPoint& c, const IPoint& d,
                   const IPoint& e) {
    const Z ax = z_sub(a.x, e.x), ay = z_sub(a.y, e.y), az = z_sub(a.z, e.z);
    const Z bx = z_sub(b.x, e.x), by = z_sub(b.y, e.y), bz = z_sub(b.z, e.z);
    const Z cx = z_sub(c.x, e.x), cy = z_sub(c.y, e.y), cz = z_sub(c.z, e.z);
    const Z dx = z_sub(d.x, e.x), dy = z_sub(d.y, e.y), dz = z_sub(d.z, e.z);
    const Z la = z_add(z_add(z_mul(ax, ax), z_mul(ay, ay)), z_mul(az, az));
    const Z lb = z_add(z_add(z_mul(bx, bx), z_mul(by, by)), z_mul(bz, bz));
    const Z lc = z_add(z_add(z_mul(cx, cx), z_mul(cy, cy)), z_mul(cz, cz));
    const Z ld = z_add(z_add(z_mul(dx, dx), z_mul(dy, dy)), z_mul(dz, dz));
    const Z ab = z_subz(z_mul(ax, by), z_mul(bx, ay));
    const Z bc = z_subz(z_mul(bx, cy), z_mul(cx, by));
    const Z cd = z_subz(z_mul(cx, dy), z_mul(dx, cy));
    const Z da = z_subz(z_mul(dx, ay), z_mul(ax, dy));
    const Z ac = z_subz(z_mul(ax, cy), z_mul(cx, ay));
    const Z bd = z_subz(z_mul(bx, dy), z_mul(dx, by));
    const Z ca = z_add(z_subz(z_mul(bz, cd), z_mul(cz, bd)), z_mul(dz, bc));
    const Z cb = z_add(z_add(z_mul(az, cd), z_mul(cz, da)), z_mul(dz, ac));
    const Z cc = z_add(z_add(z_mul(az, bd), z_mul(bz, da)), z_mul(dz, ab));
    const Z cdv = z_add(z_subz(z_mul(az, bc), z_mul(bz, ac)), z_mul(cz, ab));
    return z_add(z_subz(z_mul(lb, cb), z_mul(la, ca)), z_subz(z_mul(ld, cdv), z_mul(lc, cc)));
}

}  // namespace

int main(int argc, char** argv) {
    const std::size_t n =
        (argc >= 2) ? static_cast<std::size_t>(std::strtoull(argv[1], nullptr, 10)) : 100000;
    std::uint64_t rng = 0xDEADBEEFCAFEBABEull;
    auto next_c = [&](std::int32_t lim) -> std::int32_t {
        rng ^= rng >> 12;
        rng ^= rng << 25;
        rng ^= rng >> 27;
        const std::uint64_t u = rng * 2685821657736338717ull;
        return static_cast<std::int32_t>(static_cast<std::int64_t>(u % (2ll * lim + 1)) - lim);
    };
    const std::int32_t lim = kCoordMax;
    Z got_z;
    for (std::size_t i = 0; i < n; ++i) {
        const std::int32_t scale = (i % 5 == 0) ? lim : ((i % 5 == 1) ? 1000 : 100000);
        const IPoint a{next_c(scale), next_c(scale), next_c(scale)};
        const IPoint b{next_c(scale), next_c(scale), next_c(scale)};
        const IPoint c{next_c(scale), next_c(scale), next_c(scale)};
        const IPoint d{next_c(scale), next_c(scale), next_c(scale)};
        const IPoint e{next_c(scale), next_c(scale), next_c(scale)};

        const Z ref2 = gmp_incircle_val(a.x, a.y, b.x, b.y, c.x, c.y, d.x, d.y);
        KRI_EQ(incircle(a.x, a.y, b.x, b.y, c.x, c.y, d.x, d.y), mpz_sgn(ref2.get()));
        to_mpz(got_z.get(), incircle_value(a.x, a.y, b.x, b.y, c.x, c.y, d.x, d.y));
        KRI_CHECK(mpz_cmp(got_z.get(), ref2.get()) == 0);

        const Z ref3 = gmp_insphere_val(a, b, c, d, e);
        KRI_EQ(insphere(a, b, c, d, e), mpz_sgn(ref3.get()));
        to_mpz(got_z.get(), insphere_value(a, b, c, d, e));
        KRI_CHECK(mpz_cmp(got_z.get(), ref3.get()) == 0);
    }
    return kritest::finish("geom/insphere_gmp");
}
