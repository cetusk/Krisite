// Krisite — 平面 ID の登録
//
// SPEC-phase1.md §3.1
//
// **GCD による正準化は行いません。** 代わりに素数 $P = 2^{61}-1$ 上の射影正規化ハッシュと
// `plane_cmp == 0` の厳密照合で $O(1)$ 期待時間で ID を割り当てます。
// 任意幅の巨大法線（$|a|,|b|,|c| \ge P$）が来た場合もフォールバックで厳密に処理します。
//
// 符号正規化で平面から向きの情報が消えるので、**登録時に「表か裏か」を返します**。
// 三角形側がこのフラグを持ちます（§3.1）。
#ifndef KRISITE_CSG_PLANE_TABLE_HPP
#define KRISITE_CSG_PLANE_TABLE_HPP

#include <algorithm>
#include <cstdint>
#include <vector>

#include "krisite/geom/plane.hpp"
#include "krisite/geom/predicates.hpp"

namespace krisite::csg {

using PlaneId = std::uint32_t;
inline constexpr PlaneId kNoPlane = static_cast<PlaneId>(-1);

/// 平面の登録結果。
struct PlaneRef {
    PlaneId id = kNoPlane;
    /// 登録した平面の法線が、表に格納された代表の法線と**逆向き**か。
    bool flipped = false;
};

/// 幾何平面 → `PlaneId` の対応表。同一平面（向きを問わない）は同一 ID になります。
class PlaneTable {
public:
    /// 平面を登録して ID を得る。既に等価な平面があればその ID を返す。
    PlaneRef intern(const geom::PlaneD& pl) {
        KRISITE_CHECK(!geom::is_null(pl), "PlaneTable: 退化平面は登録できない");

        std::uint64_t h = 0;
        const bool fast_ok = try_projective_hash(pl, &h);
        if (fast_ok) {
            if (!buckets_.empty()) {
                const PlaneId hit = probe_hash(pl, h);
                if (hit != kNoPlane) {
                    return PlaneRef{hit, orientation_differs(planes_[hit], pl)};
                }
            }
            if (!overflow_.empty()) {
                for (PlaneId id : overflow_) {
                    if (geom::plane_cmp(planes_[id], pl) == 0) {
                        return PlaneRef{id, orientation_differs(planes_[id], pl)};
                    }
                }
            }
            const auto id = static_cast<PlaneId>(planes_.size());
            planes_.push_back(pl);
            insert_hash(id, h);
            return PlaneRef{id, false};
        }

        // 巨大法線（max(|a|,|b|,|c|) >= 2^61-1）の厳密フォールバック
        for (PlaneId id = 0; id < static_cast<PlaneId>(planes_.size()); ++id) {
            if (geom::plane_cmp(planes_[id], pl) == 0) {
                return PlaneRef{id, orientation_differs(planes_[id], pl)};
            }
        }
        const auto id = static_cast<PlaneId>(planes_.size());
        planes_.push_back(pl);
        overflow_.push_back(id);
        return PlaneRef{id, false};
    }

    /// 既に登録済みの平面を探す。無ければ `kNoPlane`。
    PlaneRef find(const geom::PlaneD& pl) const {
        if (planes_.empty()) return PlaneRef{};
        std::uint64_t h = 0;
        if (try_projective_hash(pl, &h)) {
            if (!buckets_.empty()) {
                const PlaneId hit = probe_hash(pl, h);
                if (hit != kNoPlane) {
                    return PlaneRef{hit, orientation_differs(planes_[hit], pl)};
                }
            }
            for (PlaneId id : overflow_) {
                if (geom::plane_cmp(planes_[id], pl) == 0) {
                    return PlaneRef{id, orientation_differs(planes_[id], pl)};
                }
            }
            return PlaneRef{};
        }
        for (PlaneId id = 0; id < static_cast<PlaneId>(planes_.size()); ++id) {
            if (geom::plane_cmp(planes_[id], pl) == 0) {
                return PlaneRef{id, orientation_differs(planes_[id], pl)};
            }
        }
        return PlaneRef{};
    }

    const geom::PlaneD& at(PlaneId id) const noexcept { return planes_[id]; }
    std::size_t size() const noexcept { return planes_.size(); }
    const geom::PlaneD* data() const noexcept { return planes_.data(); }

private:
    static constexpr std::uint64_t kModP = (std::uint64_t{1} << 61) - 1;  // Mersenne prime 2^61 - 1

    static std::uint64_t mod_add(std::uint64_t a, std::uint64_t b) noexcept {
        std::uint64_t s = a + b;
        s = (s & kModP) + (s >> 61);
        return (s >= kModP) ? (s - kModP) : s;
    }

    static std::uint64_t mod_mul(std::uint64_t a, std::uint64_t b) noexcept {
#if defined(__SIZEOF_INT128__)
        const unsigned __int128 prod = static_cast<unsigned __int128>(a) * b;
        std::uint64_t lo = static_cast<std::uint64_t>(prod) & kModP;
        std::uint64_t hi = static_cast<std::uint64_t>(prod >> 61);
        std::uint64_t s = lo + hi;
        s = (s & kModP) + (s >> 61);
        return (s >= kModP) ? (s - kModP) : s;
#else
        const std::uint64_t a_lo = a & 0xFFFFFFFFULL, a_hi = a >> 32;
        const std::uint64_t b_lo = b & 0xFFFFFFFFULL, b_hi = b >> 32;
        const std::uint64_t p0 = a_lo * b_lo;
        const std::uint64_t p1 = a_lo * b_hi + a_hi * b_lo;
        const std::uint64_t p2 = a_hi * b_hi;
        std::uint64_t r = (p0 & kModP) + (p0 >> 61);
        r = (r & kModP) + (r >> 61);
        const std::uint64_t p1_lo = (p1 & ((1ULL << 29) - 1)) << 32;
        const std::uint64_t p1_hi = p1 >> 29;
        r = mod_add(r, p1_lo);
        r = mod_add(r, (p1_hi & kModP) + (p1_hi >> 61));
        const std::uint64_t p2_shifted = ((p2 & ((1ULL << 58) - 1)) << 3) + (p2 >> 58);
        r = mod_add(r, (p2_shifted & kModP) + (p2_shifted >> 61));
        return r;
#endif
    }

    static std::uint64_t mod_inv(std::uint64_t a) noexcept {
        std::int64_t t = 0, newt = 1;
        std::int64_t r = static_cast<std::int64_t>(kModP);
        std::int64_t newr = static_cast<std::int64_t>(a);
        while (newr != 0) {
            const std::int64_t q = r / newr;
            const std::int64_t tmp_t = t - q * newt;
            t = newt;
            newt = tmp_t;
            const std::int64_t tmp_r = r - q * newr;
            r = newr;
            newr = tmp_r;
        }
        if (t < 0) t += static_cast<std::int64_t>(kModP);
        return static_cast<std::uint64_t>(t);
    }

    template <std::size_t N>
    static bool fits_lt_p(const arith::fixed_int<N>& v, std::uint64_t* out_mod) noexcept {
        const std::uint64_t sign_ext =
            static_cast<std::uint64_t>(static_cast<std::int64_t>(v.limb[0]) >> 63);
        for (std::size_t i = 1; i < N; ++i) {
            if (v.limb[i] != sign_ext) return false;
        }
        const std::int64_t sv = static_cast<std::int64_t>(v.limb[0]);
        if (sv >= 0) {
            const std::uint64_t uv = static_cast<std::uint64_t>(sv);
            if (uv >= kModP) return false;
            *out_mod = uv;
            return true;
        }
        const std::uint64_t uv = ~static_cast<std::uint64_t>(sv) + 1u;
        if (uv >= kModP) return false;
        *out_mod = kModP - uv;
        return true;
    }

    template <std::size_t N>
    static std::uint64_t reduce_mod_p(const arith::fixed_int<N>& v) noexcept {
        const bool neg = arith::is_negative(v);
        std::uint64_t mag[N];
        if (!neg) {
            for (std::size_t i = 0; i < N; ++i) mag[i] = v.limb[i];
        } else {
            std::uint64_t carry = 1;
            for (std::size_t i = 0; i < N; ++i) {
                const std::uint64_t inv = ~v.limb[i];
                mag[i] = inv + carry;
                carry = (mag[i] < inv) ? 1u : 0u;
            }
        }
        std::uint64_t acc = 0;
        for (std::size_t i = N; i-- > 0;) {
            const std::uint64_t m = mag[i];
            const std::uint64_t r = (m & kModP) + (m >> 61);
            const std::uint64_t rm = (r >= kModP) ? (r - kModP) : r;
            const std::uint64_t a8 = (acc << 3);
            const std::uint64_t a8r = (a8 & kModP) + (a8 >> 61);
            acc = mod_add((a8r >= kModP) ? (a8r - kModP) : a8r, rm);
        }
        if (acc == 0 || !neg) return acc;
        return kModP - acc;
    }

    static std::uint64_t splitmix64(std::uint64_t x) noexcept {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }

    static bool try_projective_hash(const geom::PlaneD& pl, std::uint64_t* out_hash) noexcept {
        std::uint64_t r[4];
        if (!fits_lt_p(pl.a, &r[0])) return false;
        if (!fits_lt_p(pl.b, &r[1])) return false;
        if (!fits_lt_p(pl.c, &r[2])) return false;
        int lead = -1;
        for (int i = 0; i < 3; ++i) {
            if (r[i] != 0) {
                lead = i;
                break;
            }
        }
        if (lead < 0) return false;
        r[3] = reduce_mod_p(pl.d);
        const std::uint64_t inv = mod_inv(r[lead]);
        const std::uint64_t n0 = (lead == 0) ? 1u : mod_mul(r[0], inv);
        const std::uint64_t n1 = (lead == 1) ? 1u : mod_mul(r[1], inv);
        const std::uint64_t n2 = (lead == 2) ? 1u : mod_mul(r[2], inv);
        const std::uint64_t n3 = mod_mul(r[3], inv);
        std::uint64_t h = splitmix64(n0 ^ 0x100000001b3ULL);
        h = splitmix64(h ^ n1);
        h = splitmix64(h ^ n2);
        h = splitmix64(h ^ n3);
        *out_hash = h;
        return true;
    }

    struct Slot {
        std::uint64_t hash = 0;
        PlaneId id = kNoPlane;
    };

    PlaneId probe_hash(const geom::PlaneD& pl, std::uint64_t h) const noexcept {
        const std::size_t mask = buckets_.size() - 1;
        std::size_t idx = static_cast<std::size_t>(h) & mask;
        while (true) {
            const Slot& s = buckets_[idx];
            if (s.id == kNoPlane) return kNoPlane;
            if (s.hash == h && geom::plane_cmp(planes_[s.id], pl) == 0) return s.id;
            idx = (idx + 1) & mask;
        }
    }

    void rehash(std::size_t new_cap) {
        std::vector<Slot> nb(new_cap);
        const std::size_t mask = new_cap - 1;
        for (const Slot& s : buckets_) {
            if (s.id == kNoPlane) continue;
            std::size_t idx = static_cast<std::size_t>(s.hash) & mask;
            while (nb[idx].id != kNoPlane) idx = (idx + 1) & mask;
            nb[idx] = s;
        }
        buckets_.swap(nb);
    }

    void insert_hash(PlaneId id, std::uint64_t h) {
        if (buckets_.empty()) {
            buckets_.resize(64);
        } else if ((hashed_count_ + 1) * 10 >= buckets_.size() * 7) {
            rehash(buckets_.size() * 2);
        }
        const std::size_t mask = buckets_.size() - 1;
        std::size_t idx = static_cast<std::size_t>(h) & mask;
        while (buckets_[idx].id != kNoPlane) idx = (idx + 1) & mask;
        buckets_[idx] = Slot{h, id};
        ++hashed_count_;
    }

    static bool orientation_differs(const geom::PlaneD& rep, const geom::PlaneD& pl) noexcept {
        for (int i = 0; i < 4; ++i) {
            const int sr = arith::sign(geom::detail::plane_coeff(rep, i));
            if (sr != 0) {
                const int sp = arith::sign(geom::detail::plane_coeff(pl, i));
                return sr != sp;
            }
        }
        return false;
    }

    std::vector<geom::PlaneD> planes_;
    std::vector<Slot> buckets_;
    std::size_t hashed_count_ = 0;
    std::vector<PlaneId> overflow_;
};

}  // namespace krisite::csg

#endif  // KRISITE_CSG_PLANE_TABLE_HPP
