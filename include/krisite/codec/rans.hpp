// Krisite — Zero-Dependency Byte-Aligned 32-bit rANS Entropy Coder (Phase 13 / v0.6.0)
//
// MIT License · Zero External Dependencies · C++20 · -fno-exceptions -fno-rtti safe.
#ifndef KRISITE_CODEC_RANS_HPP
#define KRISITE_CODEC_RANS_HPP

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace krisite::codec {

// ============================================================================
// Portable Little-Endian Byte Writer / Reader & ULEB128 Varint
// ============================================================================

struct ByteWriter {
    std::vector<std::uint8_t> buf;

    void u8(std::uint8_t v) { buf.push_back(v); }

    void u16(std::uint16_t v) {
        buf.push_back(static_cast<std::uint8_t>(v & 0xFFu));
        buf.push_back(static_cast<std::uint8_t>((v >> 8u) & 0xFFu));
    }

    void u32(std::uint32_t v) {
        buf.push_back(static_cast<std::uint8_t>(v & 0xFFu));
        buf.push_back(static_cast<std::uint8_t>((v >> 8u) & 0xFFu));
        buf.push_back(static_cast<std::uint8_t>((v >> 16u) & 0xFFu));
        buf.push_back(static_cast<std::uint8_t>((v >> 24u) & 0xFFu));
    }

    void u64(std::uint64_t v) {
        for (int i = 0; i < 8; ++i) {
            buf.push_back(static_cast<std::uint8_t>((v >> (i * 8)) & 0xFFu));
        }
    }

    void f64(double v) {
        std::uint64_t bits = 0;
        std::memcpy(&bits, &v, sizeof(bits));
        u64(bits);
    }

    void varint(std::uint64_t v) {
        while (v >= 0x80u) {
            buf.push_back(static_cast<std::uint8_t>((v & 0x7Fu) | 0x80u));
            v >>= 7u;
        }
        buf.push_back(static_cast<std::uint8_t>(v));
    }

    void bytes(const std::uint8_t* p, std::size_t n) {
        if (n > 0) buf.insert(buf.end(), p, p + n);
    }
};

struct ByteReader {
    const std::uint8_t* data = nullptr;
    std::size_t size = 0;
    std::size_t pos = 0;
    bool ok = true;

    ByteReader(const std::uint8_t* p, std::size_t n) noexcept : data(p), size(n) {}

    [[nodiscard]] std::size_t remaining() const noexcept {
        return (pos <= size) ? (size - pos) : 0;
    }

    std::uint8_t u8() noexcept {
        if (pos + 1 > size) {
            ok = false;
            return 0;
        }
        return data[pos++];
    }

    std::uint16_t u16() noexcept {
        if (pos + 2 > size) {
            ok = false;
            return 0;
        }
        const std::uint16_t v = static_cast<std::uint16_t>(data[pos]) |
                                (static_cast<std::uint16_t>(data[pos + 1]) << 8u);
        pos += 2;
        return v;
    }

    std::uint32_t u32() noexcept {
        if (pos + 4 > size) {
            ok = false;
            return 0;
        }
        const std::uint32_t v = static_cast<std::uint32_t>(data[pos]) |
                                (static_cast<std::uint32_t>(data[pos + 1]) << 8u) |
                                (static_cast<std::uint32_t>(data[pos + 2]) << 16u) |
                                (static_cast<std::uint32_t>(data[pos + 3]) << 24u);
        pos += 4;
        return v;
    }

    std::uint64_t u64() noexcept {
        if (pos + 8 > size) {
            ok = false;
            return 0;
        }
        std::uint64_t v = 0;
        for (int i = 0; i < 8; ++i) {
            v |= static_cast<std::uint64_t>(data[pos + static_cast<std::size_t>(i)]) << (i * 8);
        }
        pos += 8;
        return v;
    }

    double f64() noexcept {
        const std::uint64_t bits = u64();
        double v = 0.0;
        std::memcpy(&v, &bits, sizeof(v));
        return v;
    }

    std::uint64_t varint() noexcept {
        std::uint64_t result = 0;
        unsigned shift = 0;
        while (shift < 64) {
            if (pos >= size) {
                ok = false;
                return 0;
            }
            const std::uint8_t b = data[pos++];
            result |= static_cast<std::uint64_t>(b & 0x7Fu) << shift;
            if ((b & 0x80u) == 0) return result;
            shift += 7;
        }
        ok = false;
        return 0;
    }
};

// ============================================================================
// Standard IEEE 802.3 CRC-32 (Zero-Table or Compact Loop)
// ============================================================================

inline std::uint32_t crc32_ieee(const std::uint8_t* data, std::size_t len) noexcept {
    std::uint32_t crc = 0xFFFFFFFFu;
    for (std::size_t i = 0; i < len; ++i) {
        crc ^= static_cast<std::uint32_t>(data[i]);
        for (int b = 0; b < 8; ++b) {
            crc = (crc >> 1u) ^ ((crc & 1u) ? 0xEDB88320u : 0u);
        }
    }
    return ~crc;
}

// ============================================================================
// Bit-Level Buffer (for exact residual tail bits)
// ============================================================================

struct BitWriter {
    std::vector<std::uint8_t> bytes;
    std::uint64_t acc = 0;
    unsigned bits = 0;

    void write(std::uint64_t val, unsigned count) {
        if (count == 0) return;
        const std::uint64_t mask =
            (count >= 64) ? ~std::uint64_t(0) : ((std::uint64_t(1) << count) - 1u);
        std::uint64_t v = val & mask;
        unsigned rem = count;
        while (rem > 0) {
            const unsigned take = std::min(rem, 64u - bits);
            const std::uint64_t tmask =
                (take >= 64) ? ~std::uint64_t(0) : ((std::uint64_t(1) << take) - 1u);
            acc |= (v & tmask) << bits;
            bits += take;
            v >>= take;
            rem -= take;
            while (bits >= 8) {
                bytes.push_back(static_cast<std::uint8_t>(acc & 0xFFu));
                acc >>= 8u;
                bits -= 8u;
            }
        }
    }

    void flush() {
        if (bits > 0) {
            bytes.push_back(static_cast<std::uint8_t>(acc & 0xFFu));
            acc = 0;
            bits = 0;
        }
    }
};

struct BitReader {
    const std::uint8_t* data = nullptr;
    std::size_t size = 0;
    std::size_t byte_pos = 0;
    std::uint64_t acc = 0;
    unsigned bits = 0;
    bool ok = true;

    BitReader(const std::uint8_t* p, std::size_t n) noexcept : data(p), size(n) {}

    std::uint64_t read(unsigned count) noexcept {
        if (count == 0) return 0;
        std::uint64_t out = 0;
        unsigned got = 0;
        while (got < count) {
            while (bits < 8 && byte_pos < size && bits <= 56) {
                acc |= static_cast<std::uint64_t>(data[byte_pos++]) << bits;
                bits += 8u;
            }
            if (bits == 0) {
                ok = false;
                return 0;
            }
            const unsigned take = std::min(count - got, bits);
            const std::uint64_t tmask =
                (take >= 64) ? ~std::uint64_t(0) : ((std::uint64_t(1) << take) - 1u);
            out |= (acc & tmask) << got;
            acc >>= take;
            bits -= take;
            got += take;
        }
        return out;
    }
};

// ============================================================================
// 32-bit Byte-Aligned rANS (M = 4096, L = 1 << 23)
// ============================================================================

struct RansModel {
    static constexpr std::uint32_t kScaleBits = 12u;
    static constexpr std::uint32_t kScale = 1u << kScaleBits;  // 4096
    static constexpr std::uint32_t kRansL = 1u << 23u;

    std::uint16_t num_symbols = 0;
    std::vector<std::uint16_t> freq;
    std::vector<std::uint16_t> cum;
    std::array<std::uint8_t, kScale> slot_to_sym{};

    /// Build a normalized frequency table (sum == 4096, freq >= 1 for every active symbol).
    bool build_from_counts(const std::uint32_t* counts, std::uint16_t n_syms) {
        if (n_syms == 0 || n_syms > 256) return false;
        num_symbols = n_syms;
        freq.assign(n_syms, 0);
        cum.assign(static_cast<std::size_t>(n_syms) + 1u, 0);

        std::uint64_t total = 0;
        std::uint32_t active = 0;
        for (std::uint16_t s = 0; s < n_syms; ++s) {
            total += counts[s];
            if (counts[s] > 0) ++active;
        }
        if (total == 0) return false;

        std::uint32_t sum = 0;
        for (std::uint16_t s = 0; s < n_syms; ++s) {
            if (counts[s] == 0) continue;
            std::uint64_t f =
                (static_cast<std::uint64_t>(counts[s]) * kScale + (total / 2u)) / total;
            if (f == 0) f = 1;
            if (f > kScale) f = kScale;
            freq[s] = static_cast<std::uint16_t>(f);
            sum += freq[s];
        }

        // Exact adjustment so sum(freq) == kScale without zeroing any active symbol.
        while (sum > kScale) {
            std::uint16_t best = 0;
            std::uint16_t best_f = 0;
            for (std::uint16_t s = 0; s < n_syms; ++s) {
                if (freq[s] > 1 && freq[s] > best_f) {
                    best_f = freq[s];
                    best = s;
                }
            }
            if (best_f <= 1) return false;
            --freq[best];
            --sum;
        }
        while (sum < kScale) {
            std::uint16_t best = 0;
            std::uint32_t best_c = 0;
            for (std::uint16_t s = 0; s < n_syms; ++s) {
                if (counts[s] > best_c) {
                    best_c = counts[s];
                    best = s;
                }
            }
            ++freq[best];
            ++sum;
        }
        (void)active;
        return finalize_tables();
    }

    bool finalize_tables() {
        if (num_symbols == 0 || num_symbols > 256 || freq.size() != num_symbols) return false;
        cum.assign(static_cast<std::size_t>(num_symbols) + 1u, 0);
        std::uint32_t c = 0;
        for (std::uint16_t s = 0; s < num_symbols; ++s) {
            cum[s] = static_cast<std::uint16_t>(c);
            c += freq[s];
            if (c > kScale) return false;
        }
        cum[num_symbols] = static_cast<std::uint16_t>(c);
        if (c != kScale) return false;

        for (std::uint16_t s = 0; s < num_symbols; ++s) {
            for (std::uint32_t k = cum[s]; k < cum[s + 1]; ++k) {
                slot_to_sym[k] = static_cast<std::uint8_t>(s);
            }
        }
        return true;
    }

    void write_header(ByteWriter& w) const {
        std::uint16_t active = 0;
        for (std::uint16_t f : freq) {
            if (f > 0) ++active;
        }
        w.varint(num_symbols);
        w.varint(active);
        for (std::uint16_t s = 0; s < num_symbols; ++s) {
            if (freq[s] > 0) {
                w.u8(static_cast<std::uint8_t>(s));
                w.varint(freq[s]);
            }
        }
    }

    bool read_header(ByteReader& r) {
        const std::uint64_t ns = r.varint();
        const std::uint64_t active = r.varint();
        if (!r.ok || ns == 0 || ns > 256 || active == 0 || active > ns) return false;
        num_symbols = static_cast<std::uint16_t>(ns);
        freq.assign(num_symbols, 0);
        for (std::uint64_t i = 0; i < active; ++i) {
            const std::uint8_t s = r.u8();
            const std::uint64_t f = r.varint();
            if (!r.ok || s >= num_symbols || f == 0 || f > kScale) return false;
            freq[s] = static_cast<std::uint16_t>(f);
        }
        return finalize_tables();
    }
};

/// Encode a sequence of byte symbols with rANS into `out` (appends header + payload).
inline void rans_encode_symbols(const std::vector<std::uint8_t>& syms, std::uint16_t alphabet_size,
                                ByteWriter& out) {
    out.varint(syms.size());
    if (syms.empty()) return;

    std::vector<std::uint32_t> counts(alphabet_size, 0);
    for (std::uint8_t s : syms) {
        if (s < alphabet_size) ++counts[s];
    }
    RansModel model;
    if (!model.build_from_counts(counts.data(), alphabet_size)) return;
    model.write_header(out);

    // Reverse LIFO rANS encoding
    std::uint32_t state = RansModel::kRansL;
    std::vector<std::uint8_t> rev_bytes;
    rev_bytes.reserve(syms.size() / 2u + 16u);

    for (std::size_t i = syms.size(); i > 0; --i) {
        const std::uint8_t s = syms[i - 1u];
        const std::uint32_t f = model.freq[s];
        const std::uint32_t start = model.cum[s];
        const std::uint32_t max_state = ((RansModel::kRansL >> RansModel::kScaleBits) << 8u) * f;
        while (state >= max_state) {
            rev_bytes.push_back(static_cast<std::uint8_t>(state & 0xFFu));
            state >>= 8u;
        }
        state = ((state / f) << RansModel::kScaleBits) + (state % f) + start;
    }

    out.varint(rev_bytes.size() + 4u);
    out.u32(state);
    for (std::size_t i = rev_bytes.size(); i > 0; --i) {
        out.u8(rev_bytes[i - 1u]);
    }
}

/// Decode a sequence of rANS-coded byte symbols from `in`.
inline bool rans_decode_symbols(ByteReader& in, std::vector<std::uint8_t>& syms) {
    syms.clear();
    const std::uint64_t count = in.varint();
    if (!in.ok) return false;
    if (count == 0) return true;
    if (count > (std::uint64_t(1) << 28)) return false;

    RansModel model;
    if (!model.read_header(in)) return false;

    const std::uint64_t payload_bytes = in.varint();
    if (!in.ok || payload_bytes < 4 || payload_bytes > in.remaining()) return false;

    const std::size_t payload_end = in.pos + static_cast<std::size_t>(payload_bytes);
    std::uint32_t state = in.u32();
    if (!in.ok) return false;

    syms.resize(static_cast<std::size_t>(count));
    constexpr std::uint32_t kMask = RansModel::kScale - 1u;
    for (std::size_t i = 0; i < static_cast<std::size_t>(count); ++i) {
        const std::uint32_t slot = state & kMask;
        const std::uint8_t s = model.slot_to_sym[slot];
        syms[i] = s;
        state = static_cast<std::uint32_t>(model.freq[s]) * (state >> RansModel::kScaleBits) +
                (slot - static_cast<std::uint32_t>(model.cum[s]));
        while (state < RansModel::kRansL) {
            if (in.pos >= payload_end) return false;
            state = (state << 8u) | static_cast<std::uint32_t>(in.data[in.pos++]);
        }
    }
    in.pos = payload_end;
    return true;
}

// ============================================================================
// Exact 64-bit Signed Residual Codec (ZigZag + rANS Exponent Buckets + Tail Bits)
// ============================================================================

inline std::uint64_t zigzag_encode(std::int64_t v) noexcept {
    const std::uint64_t uv = static_cast<std::uint64_t>(v);
    const std::uint64_t sign_mask = (v < 0) ? ~std::uint64_t(0) : std::uint64_t(0);
    return (uv << 1u) ^ sign_mask;
}

inline std::int64_t zigzag_decode(std::uint64_t u) noexcept {
    const std::uint64_t shifted = u >> 1u;
    const std::uint64_t sign_mask = (u & 1u) ? ~std::uint64_t(0) : std::uint64_t(0);
    return static_cast<std::int64_t>(shifted ^ sign_mask);
}

inline void encode_signed_residuals(const std::vector<std::int64_t>& vals, ByteWriter& out) {
    std::vector<std::uint8_t> buckets;
    buckets.reserve(vals.size());
    BitWriter tails;

    for (std::int64_t v : vals) {
        const std::uint64_t u = zigzag_encode(v);
        if (u == 0) {
            buckets.push_back(0);
        } else if (u == 1) {
            buckets.push_back(1);
        } else {
            const unsigned bw = static_cast<unsigned>(std::bit_width(u));  // 2..64
            buckets.push_back(static_cast<std::uint8_t>(bw));
            const unsigned tail_bits = bw - 1u;
            const std::uint64_t tail = u - (std::uint64_t(1) << tail_bits);
            tails.write(tail, tail_bits);
        }
    }
    tails.flush();

    rans_encode_symbols(buckets, 65, out);
    out.varint(tails.bytes.size());
    out.bytes(tails.bytes.data(), tails.bytes.size());
}

inline bool decode_signed_residuals(ByteReader& in, std::vector<std::int64_t>& vals) {
    std::vector<std::uint8_t> buckets;
    if (!rans_decode_symbols(in, buckets)) return false;

    const std::uint64_t tail_len = in.varint();
    if (!in.ok || tail_len > in.remaining()) return false;
    const std::uint8_t* tail_ptr = in.data + in.pos;
    in.pos += static_cast<std::size_t>(tail_len);

    BitReader tails(tail_ptr, static_cast<std::size_t>(tail_len));
    vals.resize(buckets.size());
    for (std::size_t i = 0; i < buckets.size(); ++i) {
        const std::uint8_t b = buckets[i];
        std::uint64_t u = 0;
        if (b == 0) {
            u = 0;
        } else if (b == 1) {
            u = 1;
        } else if (b <= 64) {
            const unsigned tail_bits = static_cast<unsigned>(b) - 1u;
            const std::uint64_t tail = tails.read(tail_bits);
            if (!tails.ok) return false;
            u = (std::uint64_t(1) << tail_bits) | tail;
        } else {
            return false;
        }
        vals[i] = zigzag_decode(u);
    }
    return true;
}

inline void encode_unsigned_ints(const std::vector<std::uint64_t>& vals, ByteWriter& out) {
    std::vector<std::uint8_t> buckets;
    buckets.reserve(vals.size());
    BitWriter tails;

    for (std::uint64_t u : vals) {
        if (u == 0) {
            buckets.push_back(0);
        } else if (u == 1) {
            buckets.push_back(1);
        } else {
            const unsigned bw = static_cast<unsigned>(std::bit_width(u));
            buckets.push_back(static_cast<std::uint8_t>(bw));
            const unsigned tail_bits = bw - 1u;
            const std::uint64_t tail = u - (std::uint64_t(1) << tail_bits);
            tails.write(tail, tail_bits);
        }
    }
    tails.flush();

    rans_encode_symbols(buckets, 65, out);
    out.varint(tails.bytes.size());
    out.bytes(tails.bytes.data(), tails.bytes.size());
}

inline bool decode_unsigned_ints(ByteReader& in, std::vector<std::uint64_t>& vals) {
    std::vector<std::uint8_t> buckets;
    if (!rans_decode_symbols(in, buckets)) return false;

    const std::uint64_t tail_len = in.varint();
    if (!in.ok || tail_len > in.remaining()) return false;
    const std::uint8_t* tail_ptr = in.data + in.pos;
    in.pos += static_cast<std::size_t>(tail_len);

    BitReader tails(tail_ptr, static_cast<std::size_t>(tail_len));
    vals.resize(buckets.size());
    for (std::size_t i = 0; i < buckets.size(); ++i) {
        const std::uint8_t b = buckets[i];
        if (b == 0) {
            vals[i] = 0;
        } else if (b == 1) {
            vals[i] = 1;
        } else if (b <= 64) {
            const unsigned tail_bits = static_cast<unsigned>(b) - 1u;
            const std::uint64_t tail = tails.read(tail_bits);
            if (!tails.ok) return false;
            vals[i] = (std::uint64_t(1) << tail_bits) | tail;
        } else {
            return false;
        }
    }
    return true;
}

/// Order-1 context rANS encoding (one tiny RansModel per previous symbol `ctx in [0, num_ctx)`).
/// Captures strong Markov transitions (e.g. Edgebreaker C <-> R alternation) at near-zero overhead.
inline void rans_encode_order1(const std::vector<std::uint8_t>& syms, std::uint16_t alphabet_size,
                               ByteWriter& out) {
    out.varint(syms.size());
    if (syms.empty()) return;

    const std::size_t K = static_cast<std::size_t>(alphabet_size);
    std::vector<std::vector<std::uint32_t>> counts(K, std::vector<std::uint32_t>(K, 0));
    std::uint8_t prev = 0;
    for (std::uint8_t s : syms) {
        if (s < alphabet_size) ++counts[prev][s];
        prev = (s < alphabet_size) ? s : 0;
    }

    std::vector<RansModel> models(K);
    std::vector<std::uint8_t> active(K, 0);
    std::uint32_t mask = 0;
    for (std::size_t c = 0; c < K; ++c) {
        std::uint64_t tot = 0;
        for (std::uint32_t v : counts[c]) tot += v;
        if (tot > 0) {
            models[c].build_from_counts(counts[c].data(), alphabet_size);
            active[c] = 1;
            mask |= (1u << c);
        }
    }
    out.varint(alphabet_size);
    out.varint(mask);
    for (std::size_t c = 0; c < K; ++c) {
        if (active[c]) models[c].write_header(out);
    }

    std::uint32_t state = RansModel::kRansL;
    std::vector<std::uint8_t> rev_bytes;
    rev_bytes.reserve(syms.size() / 4u + 16u);

    for (std::size_t i = syms.size(); i > 0; --i) {
        const std::uint8_t s = syms[i - 1u];
        const std::uint8_t ctx = (i >= 2u) ? syms[i - 2u] : 0u;
        const RansModel& m = models[ctx];
        const std::uint32_t f = m.freq[s];
        const std::uint32_t start = m.cum[s];
        const std::uint32_t max_state = ((RansModel::kRansL >> RansModel::kScaleBits) << 8u) * f;
        while (state >= max_state) {
            rev_bytes.push_back(static_cast<std::uint8_t>(state & 0xFFu));
            state >>= 8u;
        }
        state = ((state / f) << RansModel::kScaleBits) + (state % f) + start;
    }

    out.varint(rev_bytes.size() + 4u);
    out.u32(state);
    for (std::size_t i = rev_bytes.size(); i > 0; --i) {
        out.u8(rev_bytes[i - 1u]);
    }
}

/// Decode a sequence of Order-1 context rANS symbols from `in`.
inline bool rans_decode_order1(ByteReader& in, std::vector<std::uint8_t>& syms) {
    syms.clear();
    const std::uint64_t count = in.varint();
    if (!in.ok) return false;
    if (count == 0) return true;
    if (count > (std::uint64_t(1) << 28)) return false;

    const std::uint64_t K = in.varint();
    const std::uint64_t mask = in.varint();
    if (!in.ok || K == 0 || K > 32) return false;

    std::vector<RansModel> models(static_cast<std::size_t>(K));
    std::vector<std::uint8_t> active(static_cast<std::size_t>(K), 0);
    for (std::size_t c = 0; c < static_cast<std::size_t>(K); ++c) {
        if ((mask & (std::uint64_t(1) << c)) != 0) {
            if (!models[c].read_header(in)) return false;
            active[c] = 1;
        }
    }

    const std::uint64_t payload_bytes = in.varint();
    if (!in.ok || payload_bytes < 4 || payload_bytes > in.remaining()) return false;
    const std::size_t payload_end = in.pos + static_cast<std::size_t>(payload_bytes);
    std::uint32_t state = in.u32();
    if (!in.ok) return false;

    syms.resize(static_cast<std::size_t>(count));
    constexpr std::uint32_t kMask = RansModel::kScale - 1u;
    std::uint8_t prev = 0;
    for (std::size_t i = 0; i < static_cast<std::size_t>(count); ++i) {
        if (prev >= K || !active[prev]) return false;
        const RansModel& m = models[prev];
        const std::uint32_t slot = state & kMask;
        const std::uint8_t s = m.slot_to_sym[slot];
        syms[i] = s;
        state = static_cast<std::uint32_t>(m.freq[s]) * (state >> RansModel::kScaleBits) +
                (slot - static_cast<std::uint32_t>(m.cum[s]));
        while (state < RansModel::kRansL) {
            if (in.pos >= payload_end) return false;
            state = (state << 8u) | static_cast<std::uint32_t>(in.data[in.pos++]);
        }
        prev = s;
    }
    in.pos = payload_end;
    return true;
}

/// Compact signed residual codec (v1.1): zigzag u < 32 coded directly in rANS (exact small-value
/// Shannon entropy), u >= 32 coded as (32 + bit_width - 6) + raw tail bits.
inline void encode_signed_residuals_compact(const std::vector<std::int64_t>& vals, ByteWriter& out,
                                            std::uint32_t direct_n = 32u) {
    const std::uint32_t kDirect = direct_n;
    const unsigned base_bw = static_cast<unsigned>(std::bit_width(kDirect));
    std::vector<std::uint8_t> syms;
    syms.reserve(vals.size());
    BitWriter tails;

    for (std::int64_t v : vals) {
        const std::uint64_t u = zigzag_encode(v);
        if (u < kDirect) {
            syms.push_back(static_cast<std::uint8_t>(u));
        } else {
            const unsigned bw = static_cast<unsigned>(std::bit_width(u));  // 6..64
            syms.push_back(static_cast<std::uint8_t>(kDirect + (bw - base_bw)));
            const unsigned tail_bits = bw - 1u;
            const std::uint64_t tail = u - (std::uint64_t(1) << tail_bits);
            tails.write(tail, tail_bits);
        }
    }
    tails.flush();

    rans_encode_symbols(syms, static_cast<std::uint16_t>(kDirect + (65u - base_bw)), out);
    out.varint(tails.bytes.size());
    out.bytes(tails.bytes.data(), tails.bytes.size());
}

inline bool decode_signed_residuals_compact(ByteReader& in, std::vector<std::int64_t>& vals,
                                            std::uint32_t direct_n = 32u) {
    const std::uint32_t kDirect = direct_n;
    const unsigned base_bw = static_cast<unsigned>(std::bit_width(kDirect));
    std::vector<std::uint8_t> syms;
    if (!rans_decode_symbols(in, syms)) return false;

    const std::uint64_t tail_len = in.varint();
    if (!in.ok || tail_len > in.remaining()) return false;
    const std::uint8_t* tail_ptr = in.data + in.pos;
    in.pos += static_cast<std::size_t>(tail_len);

    BitReader tails(tail_ptr, static_cast<std::size_t>(tail_len));
    vals.resize(syms.size());
    for (std::size_t i = 0; i < syms.size(); ++i) {
        const std::uint8_t s = syms[i];
        std::uint64_t u = 0;
        if (s < kDirect) {
            u = s;
        } else if (s < kDirect + (65u - base_bw)) {
            const unsigned bw = static_cast<unsigned>(s - kDirect) + base_bw;
            const unsigned tail_bits = bw - 1u;
            const std::uint64_t tail = tails.read(tail_bits);
            if (!tails.ok) return false;
            u = (std::uint64_t(1) << tail_bits) | tail;
        } else {
            return false;
        }
        vals[i] = zigzag_decode(u);
    }
    return true;
}

}  // namespace krisite::codec

#endif  // KRISITE_CODEC_RANS_HPP
