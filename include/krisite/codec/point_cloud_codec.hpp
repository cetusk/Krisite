// Krisite — Dedicated Point-Cloud Compression Codec (KRPC / .krpc, v0.6.5)
//
// Zero-dependency MIT C++20 header-only (-fno-exceptions -fno-rtti safe).
//
// Architecture (MPEG G-PCC inspired):
//   1. Geometry:
//      - Uniform bounding-cube quantization to `coord_bits` in [4, 24] bits/axis
//      - O(N) 3D Morton (Z-order) LSB radix sort (zero tree-node pointer overhead)
//      - Level-by-level adaptive octree with MPEG G-PCC Planar Mode (per-axis planar
//        pruning when opposite parent neighbors are empty) + O(1) flat open-addressing
//        6-face neighbor table + 6-bit (3 parent-neighbor + 3 decoded-sibling) context
//      - 32-bit adaptive Binary Arithmetic Coder (CABAC-style online 12-bit probabilities,
//        zero frequency-table header overhead, single forward pass)
//      - Direct-Coding Mode (IDCM) with per-axis planar-constant shortcut (`same_axis`
//        skips raw bits on axis-aligned CAD/LiDAR planes) & zero hash lookups on leaves
//      - Lossless duplicate multiplicity coding & optional `preserve_order` permutation
//   2. Attributes (all optional, decoded in matching Morton spatial order):
//      - RGB8 Color: reversible integer YCoCg-R + K=16 Morton-window closest-2 inverse-
//        distance-squared spatial predictor + direct-small-symbol rANS (lossless at 8-bit)
//      - Unit Normals: equal-area Octahedral 2D mapping (`normal_bits` in [6, 14]) +
//        K=16 closest-2 spatial predictor + rANS
//      - LiDAR Scalar Intensity: quantized (`intensity_bits` in [4, 16]) + K=16 closest-2
//        spatial predictor + rANS
#ifndef KRISITE_CODEC_POINT_CLOUD_CODEC_HPP
#define KRISITE_CODEC_POINT_CLOUD_CODEC_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

#include "krisite/codec/rans.hpp"
#include "krisite/geom/quantize.hpp"

namespace krisite::codec {

struct PointCloud {
    std::vector<geom::Vec3d> points;
    /// Optional per-point sRGB colors (empty or size == points.size()).
    std::vector<std::array<std::uint8_t, 3>> colors;
    /// Optional per-point unit normals (empty or size == points.size()).
    std::vector<geom::Vec3d> normals;
    /// Optional per-point scalar intensity / reflectance (empty or size == points.size()).
    std::vector<float> intensities;

    [[nodiscard]] bool empty() const noexcept { return points.empty(); }
    [[nodiscard]] std::size_t size() const noexcept { return points.size(); }
};

struct PointCloudEncodeOptions {
    /// Coordinate quantization bits per axis in [4, 24] (default 14).
    int coord_bits = 14;
    /// Color quantization bits per channel in [4, 8] (8 = lossless RGB8).
    int color_bits = 8;
    /// Octahedral normal quantization bits per axis in [6, 14] (10 => ~0.1 deg error).
    int normal_bits = 10;
    /// Scalar intensity quantization bits in [4, 16] (default 8).
    int intensity_bits = 8;
    /// Enable Isolated Direct-Coding Mode (IDCM) for single-point subtrees.
    bool enable_idcm = true;
    /// Minimum remaining octree depth to trigger IDCM (default 2).
    int idcm_min_depth = 2;
    /// Preserve exact input point order (costs ~log2(N) bpp for permutation; false = Morton order).
    bool preserve_order = false;
};

struct PointCloudEncodeResult {
    std::vector<std::uint8_t> bytes;
    std::size_t input_points = 0;
    std::size_t unique_points = 0;
    std::size_t geom_bytes = 0;
    std::size_t color_bytes = 0;
    std::size_t normal_bytes = 0;
    std::size_t intensity_bytes = 0;
    double bpp_total = 0.0;
    double bpp_geom = 0.0;
    bool ok = false;
};

struct PointCloudDecodeResult {
    PointCloud cloud;
    int coord_bits = 0;
    bool has_colors = false;
    bool has_normals = false;
    bool has_intensities = false;
    bool ok = false;
};

namespace pc_detail {

constexpr std::uint8_t kKrpcMagic[4] = {'K', 'R', 'P', 'C'};
constexpr std::uint8_t kKrpcVersion = 1;

constexpr std::uint8_t kFlagColors = 1u << 0;
constexpr std::uint8_t kFlagNormals = 1u << 1;
constexpr std::uint8_t kFlagIntensities = 1u << 2;
constexpr std::uint8_t kFlagDuplicates = 1u << 3;
constexpr std::uint8_t kFlagOrder = 1u << 4;
constexpr std::uint8_t kFlagIdcm = 1u << 5;

// ============================================================================
// 1. 32-bit Adaptive Binary Arithmetic Coder (CABAC-style, 12-bit probabilities)
// ============================================================================

struct BinProb {
    static constexpr std::uint32_t kProbBits = 12;
    static constexpr std::uint32_t kProbScale = 1u << kProbBits;  // 4096
    std::uint16_t p1 = 2048;

    inline void update(int bit) noexcept {
        if (bit) {
            p1 = static_cast<std::uint16_t>(p1 + ((kProbScale - 1u - p1) >> 5u));
            if (p1 >= kProbScale) p1 = kProbScale - 1u;
        } else {
            p1 = static_cast<std::uint16_t>(p1 - (p1 >> 5u));
            if (p1 == 0) p1 = 1u;
        }
    }
};

struct BinArithEncoder {
    std::uint64_t low = 0;
    std::uint32_t range = 0xFFFFFFFFu;
    std::uint8_t cache = 0;
    std::uint64_t cache_size = 1;
    std::vector<std::uint8_t> out;

    inline void shift_low() {
        const auto high = static_cast<std::uint32_t>(low >> 32u);
        if (high != 0 || static_cast<std::uint32_t>(low) < 0xFF000000u) {
            std::uint8_t temp = cache;
            do {
                out.push_back(static_cast<std::uint8_t>(temp + high));
                temp = 0xFFu;
            } while (--cache_size != 0);
            cache = static_cast<std::uint8_t>((low >> 24u) & 0xFFu);
        }
        ++cache_size;
        low = static_cast<std::uint64_t>(static_cast<std::uint32_t>(low) << 8u);
    }

    inline void encode(int bit, BinProb& prob) {
        const std::uint32_t p1 = prob.p1;
        const std::uint32_t bound = (range >> BinProb::kProbBits) * (BinProb::kProbScale - p1);
        if (bit == 0) {
            range = bound;
        } else {
            low += bound;
            range -= bound;
        }
        prob.update(bit);
        while (range < 0x01000000u) {
            range <<= 8u;
            shift_low();
        }
    }

    inline void encode_equiprob(int bit) {
        const std::uint32_t half = range >> 1u;
        if (bit == 0) {
            range = half;
        } else {
            low += half;
            range -= half;
        }
        while (range < 0x01000000u) {
            range <<= 8u;
            shift_low();
        }
    }

    inline void finish() {
        for (int i = 0; i < 5; ++i) shift_low();
    }
};

struct BinArithDecoder {
    const std::uint8_t* data = nullptr;
    std::size_t size = 0;
    std::size_t pos = 0;
    std::uint32_t range = 0xFFFFFFFFu;
    std::uint32_t code = 0;
    bool ok = true;

    inline std::uint8_t next_byte() noexcept { return (pos < size) ? data[pos++] : 0u; }

    BinArithDecoder(const std::uint8_t* p, std::size_t n) noexcept : data(p), size(n) {
        if (n < 5) {
            ok = false;
            return;
        }
        (void)next_byte();
        for (int i = 0; i < 4; ++i) {
            code = (code << 8u) | next_byte();
        }
    }

    inline int decode(BinProb& prob) noexcept {
        const std::uint32_t p1 = prob.p1;
        const std::uint32_t bound = (range >> BinProb::kProbBits) * (BinProb::kProbScale - p1);
        int bit = 0;
        if (code < bound) {
            range = bound;
            bit = 0;
        } else {
            code -= bound;
            range -= bound;
            bit = 1;
        }
        prob.update(bit);
        while (range < 0x01000000u) {
            range <<= 8u;
            code = (code << 8u) | next_byte();
        }
        return bit;
    }

    inline int decode_equiprob() noexcept {
        const std::uint32_t half = range >> 1u;
        int bit = 0;
        if (code < half) {
            range = half;
            bit = 0;
        } else {
            code -= half;
            range -= half;
            bit = 1;
        }
        while (range < 0x01000000u) {
            range <<= 8u;
            code = (code << 8u) | next_byte();
        }
        return bit;
    }
};

// ============================================================================
// 2. Fast Bit-Packed Bypass Stream (for IDCM remaining raw coordinate bits)
// ============================================================================

struct PcBitWriter {
    std::vector<std::uint8_t> buf;
    std::uint64_t acc = 0;
    int bits = 0;

    inline void write(std::uint32_t val, int nbits) {
        if (nbits <= 0) return;
        acc |= (static_cast<std::uint64_t>(val) & ((1ULL << nbits) - 1ULL)) << bits;
        bits += nbits;
        while (bits >= 8) {
            buf.push_back(static_cast<std::uint8_t>(acc & 0xFFu));
            acc >>= 8u;
            bits -= 8;
        }
    }

    inline void flush() {
        if (bits > 0) {
            buf.push_back(static_cast<std::uint8_t>(acc & 0xFFu));
            acc = 0;
            bits = 0;
        }
    }
};

struct PcBitReader {
    const std::uint8_t* data = nullptr;
    std::size_t size = 0;
    std::size_t pos = 0;
    std::uint64_t acc = 0;
    int bits = 0;

    PcBitReader(const std::uint8_t* p, std::size_t n) noexcept : data(p), size(n) {}

    inline std::uint32_t read(int nbits) noexcept {
        if (nbits <= 0) return 0u;
        while (bits < nbits && pos < size) {
            acc |= static_cast<std::uint64_t>(data[pos++]) << bits;
            bits += 8;
        }
        const std::uint32_t mask = static_cast<std::uint32_t>((1ULL << nbits) - 1ULL);
        const std::uint32_t v = static_cast<std::uint32_t>(acc) & mask;
        acc >>= nbits;
        bits = (bits >= nbits) ? (bits - nbits) : 0;
        return v;
    }
};

// ============================================================================
// 3. 3D Morton Code & O(N) Radix Sort
// ============================================================================

inline std::uint64_t part1by2_21(std::uint32_t x) noexcept {
    std::uint64_t v = x & 0x1FFFFFu;
    v = (v | (v << 32u)) & 0x001F00000000FFFFULL;
    v = (v | (v << 16u)) & 0x001F0000FF0000FFULL;
    v = (v | (v << 8u)) & 0x100F00F00F00F00FULL;
    v = (v | (v << 4u)) & 0x10C30C30C30C30C3ULL;
    v = (v | (v << 2u)) & 0x1249249249249249ULL;
    return v;
}

inline std::uint64_t morton3d_21(std::uint32_t x, std::uint32_t y, std::uint32_t z) noexcept {
    return part1by2_21(x) | (part1by2_21(y) << 1u) | (part1by2_21(z) << 2u);
}

struct QuantPt {
    std::uint32_t x = 0;
    std::uint32_t y = 0;
    std::uint32_t z = 0;
    std::uint32_t orig_idx = 0;
    std::uint64_t key = 0;
};

inline void radix_sort_morton(std::vector<QuantPt>& pts, int coord_bits) {
    const std::size_t n = pts.size();
    if (n <= 1) return;
    if (coord_bits > 21) {
        std::sort(pts.begin(), pts.end(), [](const QuantPt& a, const QuantPt& b) {
            for (int bit = 23; bit >= 0; --bit) {
                const std::uint32_t oa =
                    ((a.x >> bit) & 1u) | (((a.y >> bit) & 1u) << 1u) | (((a.z >> bit) & 1u) << 2u);
                const std::uint32_t ob =
                    ((b.x >> bit) & 1u) | (((b.y >> bit) & 1u) << 1u) | (((b.z >> bit) & 1u) << 2u);
                if (oa != ob) return oa < ob;
            }
            return a.orig_idx < b.orig_idx;
        });
        return;
    }

    const int total_bits = coord_bits * 3;
    const int passes = (total_bits + 7) / 8;
    std::vector<QuantPt> tmp(n);
    std::array<std::size_t, 256> cnt{};
    for (int p = 0; p < passes; ++p) {
        const int shift = p * 8;
        cnt.fill(0);
        for (std::size_t i = 0; i < n; ++i) ++cnt[(pts[i].key >> shift) & 0xFFu];
        std::size_t sum = 0;
        for (std::size_t b = 0; b < 256; ++b) {
            const std::size_t c = cnt[b];
            cnt[b] = sum;
            sum += c;
        }
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t bucket = (pts[i].key >> shift) & 0xFFu;
            tmp[cnt[bucket]++] = pts[i];
        }
        pts.swap(tmp);
    }
}

// ============================================================================
// 4. Compact O(1) Generation-Tagged Flat Open-Addressing Hash Set
// ============================================================================

struct FlatCoordSet {
    std::vector<std::uint64_t> keys;
    std::vector<std::uint32_t> gens;
    std::size_t mask = 0;
    std::uint32_t cur_gen = 1;

    static inline std::uint64_t pack_key(std::uint32_t x, std::uint32_t y,
                                         std::uint32_t z) noexcept {
        return (static_cast<std::uint64_t>(x & 0x1FFFFFu) << 42u) ^
               (static_cast<std::uint64_t>(y & 0x1FFFFFu) << 21u) ^
               static_cast<std::uint64_t>(z & 0x1FFFFFu) ^
               (static_cast<std::uint64_t>(x >> 21u) * 0x9E3779B97F4A7C15ULL) ^
               (static_cast<std::uint64_t>(y >> 21u) * 0xBF58476D1CE4E5B9ULL) ^
               (static_cast<std::uint64_t>(z >> 21u) * 0x94D049BB133111EBULL);
    }

    static inline std::size_t hash_key(std::uint64_t k) noexcept {
        k ^= k >> 33u;
        k *= 0xFF51AFD7ED558CCDULL;
        k ^= k >> 33u;
        return static_cast<std::size_t>(k);
    }

    void reset(std::size_t count) {
        std::size_t cap = 64;
        while (cap < count * 2) cap <<= 1u;
        if (cap > keys.size()) {
            keys.assign(cap, 0ULL);
            gens.assign(cap, 0u);
            mask = cap - 1;
            cur_gen = 1;
        } else {
            ++cur_gen;
            if (cur_gen == 0) {
                std::fill(gens.begin(), gens.end(), 0u);
                cur_gen = 1;
            }
        }
    }

    inline void insert(std::uint32_t x, std::uint32_t y, std::uint32_t z) noexcept {
        const std::uint64_t k = pack_key(x, y, z);
        std::size_t idx = hash_key(k) & mask;
        while (gens[idx] == cur_gen) {
            if (keys[idx] == k) return;
            idx = (idx + 1u) & mask;
        }
        keys[idx] = k;
        gens[idx] = cur_gen;
    }

    [[nodiscard]] inline bool contains(std::int64_t x, std::int64_t y, std::int64_t z,
                                       std::int64_t limit) const noexcept {
        if (x < 0 || y < 0 || z < 0 || x >= limit || y >= limit || z >= limit) return false;
        const std::uint64_t k =
            pack_key(static_cast<std::uint32_t>(x), static_cast<std::uint32_t>(y),
                     static_cast<std::uint32_t>(z));
        std::size_t idx = hash_key(k) & mask;
        while (gens[idx] == cur_gen) {
            if (keys[idx] == k) return true;
            idx = (idx + 1u) & mask;
        }
        return false;
    }
};

// ============================================================================
// 5. Color (YCoCg-R), Normal (Octahedral) & K=16 Closest-2 Spatial Predictor
// ============================================================================

inline void rgb_to_ycocg(std::uint8_t r, std::uint8_t g, std::uint8_t b, int& Y, int& Co,
                         int& Cg) noexcept {
    Co = static_cast<int>(r) - static_cast<int>(b);
    const int t = static_cast<int>(b) + (Co >> 1);
    Cg = static_cast<int>(g) - t;
    Y = t + (Cg >> 1);
}

inline void ycocg_to_rgb(int Y, int Co, int Cg, std::uint8_t& r, std::uint8_t& g,
                         std::uint8_t& b) noexcept {
    const int t = Y - (Cg >> 1);
    const int gi = Cg + t;
    const int bi = t - (Co >> 1);
    const int ri = bi + Co;
    r = static_cast<std::uint8_t>(std::clamp(ri, 0, 255));
    g = static_cast<std::uint8_t>(std::clamp(gi, 0, 255));
    b = static_cast<std::uint8_t>(std::clamp(bi, 0, 255));
}

inline void encode_oct_normal(const geom::Vec3d& n_in, int nbits, std::int32_t& out_u,
                              std::int32_t& out_v) noexcept {
    const double len = std::sqrt(n_in.x * n_in.x + n_in.y * n_in.y + n_in.z * n_in.z);
    double nx = (len > 1e-15) ? (n_in.x / len) : 0.0;
    double ny = (len > 1e-15) ? (n_in.y / len) : 0.0;
    double nz = (len > 1e-15) ? (n_in.z / len) : 1.0;
    const double l1 = std::abs(nx) + std::abs(ny) + std::abs(nz);
    nx /= l1;
    ny /= l1;
    double ox = nx;
    double oy = ny;
    if (nz < 0.0) {
        const double sx = (nx >= 0.0) ? 1.0 : -1.0;
        const double sy = (ny >= 0.0) ? 1.0 : -1.0;
        ox = (1.0 - std::abs(ny)) * sx;
        oy = (1.0 - std::abs(nx)) * sy;
    }
    const double max_q = static_cast<double>((1u << nbits) - 1u);
    out_u = static_cast<std::int32_t>(std::llround(std::clamp(ox * 0.5 + 0.5, 0.0, 1.0) * max_q));
    out_v = static_cast<std::int32_t>(std::llround(std::clamp(oy * 0.5 + 0.5, 0.0, 1.0) * max_q));
}

inline geom::Vec3d decode_oct_normal(std::int32_t qu, std::int32_t qv, int nbits) noexcept {
    const double inv_q = 1.0 / static_cast<double>((1u << nbits) - 1u);
    const double ox = static_cast<double>(qu) * inv_q * 2.0 - 1.0;
    const double oy = static_cast<double>(qv) * inv_q * 2.0 - 1.0;
    const double oz = 1.0 - std::abs(ox) - std::abs(oy);
    double nx = ox;
    double ny = oy;
    if (oz < 0.0) {
        const double sx = (ox >= 0.0) ? 1.0 : -1.0;
        const double sy = (oy >= 0.0) ? 1.0 : -1.0;
        nx = (1.0 - std::abs(oy)) * sx;
        ny = (1.0 - std::abs(ox)) * sy;
    }
    const double len = std::sqrt(nx * nx + ny * ny + oz * oz);
    if (len <= 1e-15) return {0.0, 0.0, 1.0};
    return {nx / len, ny / len, oz / len};
}

/// Find the 2 closest predecessors in a K=16 Morton sliding window (eliminates Z-curve jumps!)
/// and return their indices + exact integer inverse-distance-squared weights.
struct SpatialPred2 {
    std::uint32_t idx0 = 0;
    std::uint32_t idx1 = 0;
    std::uint32_t w0 = 1;
    std::uint32_t w1 = 0;
};

inline void build_spatial_pred_table(const std::vector<std::array<std::uint32_t, 3>>& coords,
                                     std::vector<SpatialPred2>& table) {
    const std::size_t n = coords.size();
    table.resize(n);
    if (n == 0) return;
    table[0] = {0u, 0u, 0u, 0u};
    for (std::size_t i = 1; i < n; ++i) {
        const std::size_t kmax = (i >= 16u) ? 16u : i;
        const auto& cur = coords[i];
        std::uint64_t best_d0 = ~0ULL;
        std::uint64_t best_d1 = ~0ULL;
        std::uint32_t bi0 = static_cast<std::uint32_t>(i - 1);
        std::uint32_t bi1 = static_cast<std::uint32_t>(i - 1);
        for (std::size_t k = 1; k <= kmax; ++k) {
            const auto& prv = coords[i - k];
            const std::int64_t dx =
                static_cast<std::int64_t>(cur[0]) - static_cast<std::int64_t>(prv[0]);
            const std::int64_t dy =
                static_cast<std::int64_t>(cur[1]) - static_cast<std::int64_t>(prv[1]);
            const std::int64_t dz =
                static_cast<std::int64_t>(cur[2]) - static_cast<std::int64_t>(prv[2]);
            const std::uint64_t d2 = static_cast<std::uint64_t>(dx * dx + dy * dy + dz * dz);
            if (d2 < best_d0) {
                best_d1 = best_d0;
                bi1 = bi0;
                best_d0 = d2;
                bi0 = static_cast<std::uint32_t>(i - k);
            } else if (d2 < best_d1) {
                best_d1 = d2;
                bi1 = static_cast<std::uint32_t>(i - k);
            }
        }
        if (kmax == 1 || best_d0 == 0 || best_d1 > best_d0 * 4ULL) {
            table[i] = {bi0, bi0, 1u, 0u};
        } else {
            // Inverse-distance-squared weights in [1, 65536]
            const auto w0 = static_cast<std::uint32_t>(
                std::max<std::uint64_t>(1ULL, 65536ULL / (1ULL + best_d0)));
            const auto w1 = static_cast<std::uint32_t>(
                std::max<std::uint64_t>(1ULL, 65536ULL / (1ULL + best_d1)));
            table[i] = {bi0, bi1, w0, w1};
        }
    }
}

inline std::int32_t eval_pred2(const SpatialPred2& p,
                               const std::vector<std::int32_t>& vals) noexcept {
    if (p.w0 == 0u) return 0;
    if (p.w1 == 0u) return vals[p.idx0];
    const std::int64_t wsum = static_cast<std::int64_t>(p.w0) + static_cast<std::int64_t>(p.w1);
    const std::int64_t vsum = static_cast<std::int64_t>(p.w0) * vals[p.idx0] +
                              static_cast<std::int64_t>(p.w1) * vals[p.idx1];
    return (vsum >= 0) ? static_cast<std::int32_t>((vsum + (wsum >> 1)) / wsum)
                       : static_cast<std::int32_t>((vsum - (wsum >> 1)) / wsum);
}

inline void encode_residuals_rans(const std::vector<std::int32_t>& res, ByteWriter& dst) {
    const std::size_t n = res.size();
    std::vector<std::int64_t> tmp(n);
    for (std::size_t i = 0; i < n; ++i) tmp[i] = static_cast<std::int64_t>(res[i]);
    encode_signed_residuals_compact(tmp, dst, 32u);
}

inline bool decode_residuals_rans(ByteReader& rd, std::size_t n, std::vector<std::int32_t>& out) {
    std::vector<std::int64_t> tmp;
    if (!decode_signed_residuals_compact(rd, tmp, 32u) || tmp.size() != n) return false;
    out.resize(n);
    for (std::size_t i = 0; i < n; ++i) out[i] = static_cast<std::int32_t>(tmp[i]);
    return true;
}

inline void encode_multiplicity(std::uint32_t count, BinArithEncoder& enc,
                                std::array<BinProb, 16>& probs) {
    const std::uint32_t extra = count - 1u;
    if (extra == 0u) {
        enc.encode(0, probs[0]);
        return;
    }
    enc.encode(1, probs[0]);
    std::uint32_t v = extra - 1u;
    int k = 0;
    while (v >= (1u << k)) {
        enc.encode(1, probs[static_cast<std::size_t>(std::min(1 + k, 15))]);
        v -= (1u << k);
        ++k;
    }
    enc.encode(0, probs[static_cast<std::size_t>(std::min(1 + k, 15))]);
    for (int b = k - 1; b >= 0; --b) enc.encode_equiprob(static_cast<int>((v >> b) & 1u));
}

inline std::uint32_t decode_multiplicity(BinArithDecoder& dec,
                                         std::array<BinProb, 16>& probs) noexcept {
    if (dec.decode(probs[0]) == 0) return 1u;
    int k = 0;
    std::uint32_t base = 0;
    while (k < 28 && dec.decode(probs[static_cast<std::size_t>(std::min(1 + k, 15))]) == 1) {
        base += (1u << k);
        ++k;
    }
    std::uint32_t rem = 0;
    for (int b = k - 1; b >= 0; --b) {
        rem = (rem << 1u) | static_cast<std::uint32_t>(dec.decode_equiprob());
    }
    return 2u + base + rem;
}

}  // namespace pc_detail

/// Encode a 3D PointCloud (with optional RGB8 colors, unit normals, and scalar intensities)
/// into the compact binary `.krpc` format.
inline PointCloudEncodeResult encode_point_cloud(const PointCloud& pc,
                                                 const PointCloudEncodeOptions& opt = {}) {
    PointCloudEncodeResult res;
    const std::size_t N = pc.points.size();
    res.input_points = N;
    if (N == 0) {
        res.ok = true;
        return res;
    }

    const int qbits = std::clamp(opt.coord_bits, 4, 24);
    const int cbits = std::clamp(opt.color_bits, 4, 8);
    const int nbits = std::clamp(opt.normal_bits, 6, 14);
    const int ibits = std::clamp(opt.intensity_bits, 4, 16);
    const bool has_colors = (pc.colors.size() == N);
    const bool has_normals = (pc.normals.size() == N);
    const bool has_intensities = (pc.intensities.size() == N);

    // 1. Uniform bounding-cube quantization (matches Draco's exact error bound)
    geom::Vec3d lo = pc.points[0];
    geom::Vec3d hi = pc.points[0];
    for (const auto& p : pc.points) {
        lo.x = std::min(lo.x, p.x);
        lo.y = std::min(lo.y, p.y);
        lo.z = std::min(lo.z, p.z);
        hi.x = std::max(hi.x, p.x);
        hi.y = std::max(hi.y, p.y);
        hi.z = std::max(hi.z, p.z);
    }
    const double span = std::max({hi.x - lo.x, hi.y - lo.y, hi.z - lo.z, 1e-12});
    const std::uint32_t qmax = (1u << qbits) - 1u;
    const double scale = static_cast<double>(qmax) / span;

    std::vector<pc_detail::QuantPt> qpts(N);
    for (std::size_t i = 0; i < N; ++i) {
        const auto& p = pc.points[i];
        const auto qx = static_cast<std::uint32_t>(
            std::clamp<std::int64_t>(std::llround((p.x - lo.x) * scale), 0, qmax));
        const auto qy = static_cast<std::uint32_t>(
            std::clamp<std::int64_t>(std::llround((p.y - lo.y) * scale), 0, qmax));
        const auto qz = static_cast<std::uint32_t>(
            std::clamp<std::int64_t>(std::llround((p.z - lo.z) * scale), 0, qmax));
        qpts[i] = {qx, qy, qz, static_cast<std::uint32_t>(i),
                   (qbits <= 21) ? pc_detail::morton3d_21(qx, qy, qz) : 0ULL};
    }

    // 2. O(N) 3D Morton radix sort + deduplicate quantized coordinates with exact multiplicity
    pc_detail::radix_sort_morton(qpts, qbits);

    struct UniquePt {
        std::uint32_t x = 0;
        std::uint32_t y = 0;
        std::uint32_t z = 0;
        std::uint32_t mult = 1;
    };
    std::vector<UniquePt> upts;
    upts.reserve(N);
    bool has_dups = false;
    for (std::size_t i = 0; i < N; ++i) {
        if (!upts.empty() && upts.back().x == qpts[i].x && upts.back().y == qpts[i].y &&
            upts.back().z == qpts[i].z) {
            ++upts.back().mult;
            has_dups = true;
        } else {
            upts.push_back({qpts[i].x, qpts[i].y, qpts[i].z, 1u});
        }
    }
    const std::size_t U = upts.size();
    res.unique_points = U;

    // 3. Level-by-level adaptive octree with MPEG G-PCC Planar Mode + IDCM planar shortcut
    struct ActiveNode {
        std::uint32_t begin = 0;
        std::uint32_t end = 0;
        std::uint32_t px = 0;
        std::uint32_t py = 0;
        std::uint32_t pz = 0;
        std::uint8_t parent_pop = 4;
        std::uint8_t parent_planar = 0;  // 3-bit mask: which axes were planar at parent
    };

    std::vector<ActiveNode> cur_nodes;
    std::vector<ActiveNode> nxt_nodes;
    cur_nodes.push_back({0u, static_cast<std::uint32_t>(U), 0u, 0u, 0u, 4u, 0u});

    pc_detail::BinArithEncoder arith;
    pc_detail::PcBitWriter direct_bits;
    pc_detail::FlatCoordSet nb_set;

    std::array<std::array<pc_detail::BinProb, 512>, 2> occ_probs{};
    // IDCM trigger context: (rem_bkt[4] x parent_pop_class[4] x parent_planar_any[2]) = 32
    std::array<pc_detail::BinProb, 32> idcm_probs{};
    // IDCM same-axis planar shortcut context: (axis[3] x parent_planar_bit[2]) = 6
    std::array<pc_detail::BinProb, 6> idcm_same_probs{};
    // Octree MPEG G-PCC planar mode: (axis[3] x parent_planar_bit[2]) = 6 for flag & 6 for pos
    std::array<pc_detail::BinProb, 6> planar_flag_probs{};
    std::array<pc_detail::BinProb, 6> planar_pos_probs{};

    const int idcm_min = std::max(2, opt.idcm_min_depth);
    std::uint32_t prev_idcm_rx = 0, prev_idcm_ry = 0, prev_idcm_rz = 0;
    bool has_prev_idcm = false;

    for (int level = 0; level < qbits; ++level) {
        const int shift = qbits - 1 - level;
        const int rem = qbits - level;
        const std::size_t n_nodes = cur_nodes.size();
        if (n_nodes == 0) break;

        const std::int64_t grid_lim = 1LL << level;
        // Build neighbor table only when there are non-trivial multi-point nodes at this level
        const bool allow_idcm = opt.enable_idcm && (rem >= idcm_min) && (rem <= 12);
        const bool use_nb = (level > 0 && n_nodes > 1);
        if (use_nb) {
            nb_set.reset(n_nodes);
            for (const auto& nd : cur_nodes) nb_set.insert(nd.px, nd.py, nd.pz);
        }

        const std::size_t band = (level < qbits / 2) ? 0u : 1u;
        const std::size_t rem_bkt = static_cast<std::size_t>(std::min(std::max(rem - 2, 0), 3));
        has_prev_idcm = false;

        nxt_nodes.clear();
        nxt_nodes.reserve(std::min<std::size_t>(U, n_nodes * 4u));

        for (const auto& nd : cur_nodes) {
            const std::uint32_t cnt = nd.end - nd.begin;

            // Fast IDCM check BEFORE any hash lookups -> ZERO hash probes on isolated leaves!
            if (allow_idcm) {
                const std::size_t pop_bkt =
                    (nd.parent_pop <= 1)
                        ? 0u
                        : (nd.parent_pop == 2 ? 1u : (nd.parent_pop <= 4 ? 2u : 3u));
                const std::size_t pl_bkt = (nd.parent_planar != 0) ? 1u : 0u;
                const std::size_t ictx = (rem_bkt << 3u) | (pop_bkt << 1u) | pl_bkt;
                const int is_direct = (cnt == 1u) ? 1 : 0;
                arith.encode(is_direct, idcm_probs[ictx]);
                if (is_direct) {
                    const auto& pt = upts[nd.begin];
                    const std::uint32_t mask_rem = (1u << rem) - 1u;
                    const std::uint32_t rx = pt.x & mask_rem;
                    const std::uint32_t ry = pt.y & mask_rem;
                    const std::uint32_t rz = pt.z & mask_rem;
                    const std::uint32_t rv[3] = {rx, ry, rz};
                    const std::uint32_t pv[3] = {prev_idcm_rx, prev_idcm_ry, prev_idcm_rz};
                    for (int a = 0; a < 3; ++a) {
                        if (has_prev_idcm) {
                            const std::size_t pbit = (nd.parent_planar >> a) & 1u;
                            const std::size_t sctx = static_cast<std::size_t>(a * 2) + pbit;
                            const int same = (rv[a] == pv[a]) ? 1 : 0;
                            arith.encode(same, idcm_same_probs[sctx]);
                            if (!same) direct_bits.write(rv[a], rem);
                        } else {
                            direct_bits.write(rv[a], rem);
                        }
                    }
                    prev_idcm_rx = rx;
                    prev_idcm_ry = ry;
                    prev_idcm_rz = rz;
                    has_prev_idcm = true;
                    continue;
                }
            }

            // Query 6 face-neighbors of parent cell ONCE (only for non-IDCM internal nodes!)
            int nb_xm = 0, nb_xp = 0, nb_ym = 0, nb_yp = 0, nb_zm = 0, nb_zp = 0;
            if (use_nb) {
                const auto px = static_cast<std::int64_t>(nd.px);
                const auto py = static_cast<std::int64_t>(nd.py);
                const auto pz = static_cast<std::int64_t>(nd.pz);
                nb_xm = nb_set.contains(px - 1, py, pz, grid_lim) ? 1 : 0;
                nb_xp = nb_set.contains(px + 1, py, pz, grid_lim) ? 1 : 0;
                nb_ym = nb_set.contains(px, py - 1, pz, grid_lim) ? 1 : 0;
                nb_yp = nb_set.contains(px, py + 1, pz, grid_lim) ? 1 : 0;
                nb_zm = nb_set.contains(px, py, pz - 1, grid_lim) ? 1 : 0;
                nb_zp = nb_set.contains(px, py, pz + 1, grid_lim) ? 1 : 0;
            }

            // Partition Morton-sorted slice [nd.begin, nd.end) into up to 8 child octants
            std::array<std::uint32_t, 9> off{};
            std::uint32_t p = nd.begin;
            for (int c = 0; c < 8; ++c) {
                off[static_cast<std::size_t>(c)] = p;
                while (p < nd.end) {
                    const auto& pt = upts[p];
                    const int oct =
                        static_cast<int>(((pt.x >> shift) & 1u) | (((pt.y >> shift) & 1u) << 1u) |
                                         (((pt.z >> shift) & 1u) << 2u));
                    if (oct != c) break;
                    ++p;
                }
            }
            off[8] = p;

            std::uint8_t true_occ = 0;
            for (int c = 0; c < 8; ++c) {
                if (off[static_cast<std::size_t>(c + 1)] > off[static_cast<std::size_t>(c)]) {
                    true_occ = static_cast<std::uint8_t>(true_occ | (1u << c));
                }
            }

            // MPEG G-PCC Planar Mode: along any axis where both opposite parent neighbors are
            // empty (thin surface along that axis), test if all occupied children share 1 plane!
            std::uint8_t allowed_mask = 0xFFu;
            std::uint8_t cur_planar = 0;
            if (use_nb) {
                constexpr std::uint8_t kLoMask[3] = {0x55u, 0x33u, 0x0Fu};  // bit_a == 0
                constexpr std::uint8_t kHiMask[3] = {0xAAu, 0xCCu, 0xF0u};  // bit_a == 1
                const bool eligible[3] = {
                    (nb_xm == 0 && nb_xp == 0) || ((nd.parent_planar & 1u) != 0),
                    (nb_ym == 0 && nb_yp == 0) || ((nd.parent_planar & 2u) != 0),
                    (nb_zm == 0 && nb_zp == 0) || ((nd.parent_planar & 4u) != 0),
                };
                for (int a = 0; a < 3; ++a) {
                    if (!eligible[a]) continue;
                    const bool has_lo = (true_occ & kLoMask[a]) != 0;
                    const bool has_hi = (true_occ & kHiMask[a]) != 0;
                    const int is_pl = (has_lo != has_hi) ? 1 : 0;
                    const std::size_t pbit = (nd.parent_planar >> a) & 1u;
                    const std::size_t pctx = static_cast<std::size_t>(a * 2) + pbit;
                    arith.encode(is_pl, planar_flag_probs[pctx]);
                    if (is_pl) {
                        const int pos_a = has_hi ? 1 : 0;
                        arith.encode(pos_a, planar_pos_probs[pctx]);
                        allowed_mask = static_cast<std::uint8_t>(allowed_mask &
                                                                 (pos_a ? kHiMask[a] : kLoMask[a]));
                        cur_planar = static_cast<std::uint8_t>(cur_planar | (1u << a));
                    }
                }
            }

            // Find the last allowed child index (if no prior allowed child is 1, last is forced 1!)
            int last_allowed = 7;
            while (last_allowed > 0 && !((allowed_mask >> last_allowed) & 1u)) --last_allowed;

            std::uint8_t occ = 0;
            std::uint8_t pop = 0;
            for (int c = 0; c < 8; ++c) {
                if (!((allowed_mask >> c) & 1u)) continue;
                const int bit = (true_occ >> c) & 1u;
                if (c < last_allowed || occ != 0) {
                    const int bx = c & 1;
                    const int by = (c >> 1) & 1;
                    const int bz = (c >> 2) & 1;
                    const int nx = bx ? nb_xp : nb_xm;
                    const int ny = by ? nb_yp : nb_ym;
                    const int nz = bz ? nb_zp : nb_zm;
                    const int sx = bx ? ((occ >> (c ^ 1)) & 1) : 0;
                    const int sy = by ? ((occ >> (c ^ 2)) & 1) : 0;
                    const int sz = bz ? ((occ >> (c ^ 4)) & 1) : 0;
                    const std::size_t ctx =
                        (static_cast<std::size_t>(c) << 6u) |
                        (static_cast<std::size_t>(nx | (ny << 1) | (nz << 2)) << 3u) |
                        static_cast<std::size_t>(sx | (sy << 1) | (sz << 2));
                    arith.encode(bit, occ_probs[band][ctx]);
                }
                if (bit) {
                    occ = static_cast<std::uint8_t>(occ | (1u << c));
                    ++pop;
                }
            }

            if (shift > 0) {
                for (int c = 0; c < 8; ++c) {
                    const std::uint32_t b0 = off[static_cast<std::size_t>(c)];
                    const std::uint32_t b1 = off[static_cast<std::size_t>(c + 1)];
                    if (b1 > b0) {
                        nxt_nodes.push_back(
                            {b0, b1, (nd.px << 1u) | static_cast<std::uint32_t>(c & 1),
                             (nd.py << 1u) | static_cast<std::uint32_t>((c >> 1) & 1),
                             (nd.pz << 1u) | static_cast<std::uint32_t>((c >> 2) & 1), pop,
                             cur_planar});
                    }
                }
            }
        }
        cur_nodes.swap(nxt_nodes);
    }

    if (has_dups) {
        std::array<pc_detail::BinProb, 16> mprobs{};
        for (const auto& u : upts) pc_detail::encode_multiplicity(u.mult, arith, mprobs);
    }

    arith.finish();
    direct_bits.flush();

    // 4. Write Header & Geometry Payload
    ByteWriter wr;
    wr.bytes(pc_detail::kKrpcMagic, 4);
    wr.u8(pc_detail::kKrpcVersion);
    std::uint8_t flags = 0;
    if (has_colors) flags |= pc_detail::kFlagColors;
    if (has_normals) flags |= pc_detail::kFlagNormals;
    if (has_intensities) flags |= pc_detail::kFlagIntensities;
    if (has_dups) flags |= pc_detail::kFlagDuplicates;
    if (opt.preserve_order) flags |= pc_detail::kFlagOrder;
    if (opt.enable_idcm) flags |= pc_detail::kFlagIdcm;
    wr.u8(flags);
    wr.u8(static_cast<std::uint8_t>(qbits));
    wr.u8(static_cast<std::uint8_t>(cbits));
    wr.u8(static_cast<std::uint8_t>(nbits));
    wr.u8(static_cast<std::uint8_t>(ibits));
    wr.u8(static_cast<std::uint8_t>(idcm_min));
    wr.varint(N);
    wr.varint(U);
    wr.f64(lo.x);
    wr.f64(lo.y);
    wr.f64(lo.z);
    wr.f64(span);

    const std::size_t pos_geom_start = wr.buf.size();
    wr.varint(arith.out.size());
    wr.bytes(arith.out.data(), arith.out.size());
    wr.varint(direct_bits.buf.size());
    wr.bytes(direct_bits.buf.data(), direct_bits.buf.size());
    res.geom_bytes = wr.buf.size() - pos_geom_start;

    // Precompute K=16 Closest-2 spatial predictor table ONCE for all attributes!
    std::vector<pc_detail::SpatialPred2> ptab;
    if (has_colors || has_normals || has_intensities) {
        std::vector<std::array<std::uint32_t, 3>> mcoords(N);
        for (std::size_t i = 0; i < N; ++i) mcoords[i] = {qpts[i].x, qpts[i].y, qpts[i].z};
        pc_detail::build_spatial_pred_table(mcoords, ptab);
    }

    // 5. Encode Colors (YCoCg-R + K=16 Closest-2 spatial predictor + rANS)
    if (has_colors) {
        const std::size_t pos0 = wr.buf.size();
        const int cshift = 8 - cbits;
        std::vector<std::int32_t> yv(N), cov(N), cgv(N);
        std::vector<std::int32_t> yr(N), cor(N), cgr(N);
        for (std::size_t i = 0; i < N; ++i) {
            const auto& rgb = pc.colors[qpts[i].orig_idx];
            const auto r = static_cast<std::uint8_t>(rgb[0] >> cshift);
            const auto g = static_cast<std::uint8_t>(rgb[1] >> cshift);
            const auto b = static_cast<std::uint8_t>(rgb[2] >> cshift);
            int Y = 0, Co = 0, Cg = 0;
            pc_detail::rgb_to_ycocg(r, g, b, Y, Co, Cg);
            yv[i] = Y;
            cov[i] = Co;
            cgv[i] = Cg;
            yr[i] = Y - pc_detail::eval_pred2(ptab[i], yv);
            cor[i] = Co - pc_detail::eval_pred2(ptab[i], cov);
            cgr[i] = Cg - pc_detail::eval_pred2(ptab[i], cgv);
        }
        pc_detail::encode_residuals_rans(yr, wr);
        pc_detail::encode_residuals_rans(cor, wr);
        pc_detail::encode_residuals_rans(cgr, wr);
        res.color_bytes = wr.buf.size() - pos0;
    }

    // 6. Encode Unit Normals (Octahedral 2D + K=16 Closest-2 spatial predictor + rANS)
    if (has_normals) {
        const std::size_t pos0 = wr.buf.size();
        std::vector<std::int32_t> uv(N), vv(N), ur(N), vr(N);
        for (std::size_t i = 0; i < N; ++i) {
            std::int32_t qu = 0, qv = 0;
            pc_detail::encode_oct_normal(pc.normals[qpts[i].orig_idx], nbits, qu, qv);
            uv[i] = qu;
            vv[i] = qv;
            ur[i] = qu - pc_detail::eval_pred2(ptab[i], uv);
            vr[i] = qv - pc_detail::eval_pred2(ptab[i], vv);
        }
        pc_detail::encode_residuals_rans(ur, wr);
        pc_detail::encode_residuals_rans(vr, wr);
        res.normal_bytes = wr.buf.size() - pos0;
    }

    // 7. Encode LiDAR Scalar Intensities
    if (has_intensities) {
        const std::size_t pos0 = wr.buf.size();
        double imin = static_cast<double>(pc.intensities[0]);
        double imax = imin;
        for (float v : pc.intensities) {
            imin = std::min(imin, static_cast<double>(v));
            imax = std::max(imax, static_cast<double>(v));
        }
        const double ispan = std::max(imax - imin, 1e-12);
        const std::uint32_t iqmax = (1u << ibits) - 1u;
        const double iscale = static_cast<double>(iqmax) / ispan;
        wr.f64(imin);
        wr.f64(ispan);

        std::vector<std::int32_t> iv(N), ir(N);
        for (std::size_t i = 0; i < N; ++i) {
            const double val = static_cast<double>(pc.intensities[qpts[i].orig_idx]);
            const auto qi = static_cast<std::int32_t>(
                std::clamp<std::int64_t>(std::llround((val - imin) * iscale), 0, iqmax));
            iv[i] = qi;
            ir[i] = qi - pc_detail::eval_pred2(ptab[i], iv);
        }
        pc_detail::encode_residuals_rans(ir, wr);
        res.intensity_bytes = wr.buf.size() - pos0;
    }

    // 8. Optional Input-Order Permutation
    if (opt.preserve_order) {
        std::vector<std::int32_t> dr(N);
        std::int32_t prev = 0;
        for (std::size_t i = 0; i < N; ++i) {
            const auto cur = static_cast<std::int32_t>(qpts[i].orig_idx);
            dr[i] = cur - prev;
            prev = cur;
        }
        pc_detail::encode_residuals_rans(dr, wr);
    }

    res.bytes = std::move(wr.buf);
    res.bpp_total = (static_cast<double>(res.bytes.size()) * 8.0) / static_cast<double>(N);
    res.bpp_geom = (static_cast<double>(res.geom_bytes) * 8.0) / static_cast<double>(N);
    res.ok = true;
    return res;
}

/// Decode a `.krpc` binary buffer back into a `PointCloud`.
inline PointCloudDecodeResult decode_point_cloud(const std::uint8_t* data, std::size_t size) {
    PointCloudDecodeResult res;
    if (data == nullptr || size < 16) return res;

    ByteReader rd(data, size);
    for (int i = 0; i < 4; ++i) {
        if (rd.u8() != pc_detail::kKrpcMagic[i]) return res;
    }
    const std::uint8_t ver = rd.u8();
    if (ver != pc_detail::kKrpcVersion) return res;
    const std::uint8_t flags = rd.u8();
    const int qbits = static_cast<int>(rd.u8());
    const int cbits = static_cast<int>(rd.u8());
    const int nbits = static_cast<int>(rd.u8());
    const int ibits = static_cast<int>(rd.u8());
    const int idcm_min = static_cast<int>(rd.u8());
    if (qbits < 4 || qbits > 24 || cbits < 4 || cbits > 8 || nbits < 6 || nbits > 14 || ibits < 4 ||
        ibits > 16) {
        return res;
    }

    const auto N = static_cast<std::size_t>(rd.varint());
    const auto U = static_cast<std::size_t>(rd.varint());
    const double lox = rd.f64();
    const double loy = rd.f64();
    const double loz = rd.f64();
    const double span = rd.f64();
    if (!rd.ok || U == 0 || N < U || U > (1u << 26u) || N > (1u << 26u)) return res;

    const auto arith_len = static_cast<std::size_t>(rd.varint());
    if (!rd.ok || arith_len > rd.remaining()) return res;
    const std::uint8_t* arith_ptr = rd.data + rd.pos;
    rd.pos += arith_len;

    const auto direct_len = static_cast<std::size_t>(rd.varint());
    if (!rd.ok || direct_len > rd.remaining()) return res;
    const std::uint8_t* direct_ptr = rd.data + rd.pos;
    rd.pos += direct_len;

    const bool has_colors = (flags & pc_detail::kFlagColors) != 0;
    const bool has_normals = (flags & pc_detail::kFlagNormals) != 0;
    const bool has_intensities = (flags & pc_detail::kFlagIntensities) != 0;
    const bool has_dups = (flags & pc_detail::kFlagDuplicates) != 0;
    const bool has_order = (flags & pc_detail::kFlagOrder) != 0;
    const bool enable_idcm = (flags & pc_detail::kFlagIdcm) != 0;

    // 1. Decode Octree Geometry + Planar Mode + IDCM leaves
    pc_detail::BinArithDecoder arith(arith_ptr, arith_len);
    if (!arith.ok) return res;
    pc_detail::PcBitReader direct_bits(direct_ptr, direct_len);
    pc_detail::FlatCoordSet nb_set;

    std::array<std::array<pc_detail::BinProb, 512>, 2> occ_probs{};
    std::array<pc_detail::BinProb, 32> idcm_probs{};
    std::array<pc_detail::BinProb, 6> idcm_same_probs{};
    std::array<pc_detail::BinProb, 6> planar_flag_probs{};
    std::array<pc_detail::BinProb, 6> planar_pos_probs{};

    struct DecNode {
        std::uint32_t px = 0;
        std::uint32_t py = 0;
        std::uint32_t pz = 0;
        std::uint8_t parent_pop = 4;
        std::uint8_t parent_planar = 0;
    };
    std::vector<DecNode> cur_nodes;
    std::vector<DecNode> nxt_nodes;
    cur_nodes.push_back({0u, 0u, 0u, 4u, 0u});

    std::vector<std::array<std::uint32_t, 3>> ucoords;
    ucoords.reserve(U);

    std::uint32_t prev_idcm_rx = 0, prev_idcm_ry = 0, prev_idcm_rz = 0;
    bool has_prev_idcm = false;

    for (int level = 0; level < qbits; ++level) {
        const int shift = qbits - 1 - level;
        const int rem = qbits - level;
        const std::size_t n_nodes = cur_nodes.size();
        if (n_nodes == 0) break;

        const std::int64_t grid_lim = 1LL << level;
        const bool allow_idcm = enable_idcm && (rem >= idcm_min) && (rem <= 12);
        const bool use_nb = (level > 0 && n_nodes > 1);
        if (use_nb) {
            nb_set.reset(n_nodes);
            for (const auto& nd : cur_nodes) nb_set.insert(nd.px, nd.py, nd.pz);
        }

        const std::size_t band = (level < qbits / 2) ? 0u : 1u;
        const std::size_t rem_bkt = static_cast<std::size_t>(std::min(std::max(rem - 2, 0), 3));
        has_prev_idcm = false;

        nxt_nodes.clear();
        nxt_nodes.reserve(std::min<std::size_t>(U, n_nodes * 4u));

        for (const auto& nd : cur_nodes) {
            if (allow_idcm) {
                const std::size_t pop_bkt =
                    (nd.parent_pop <= 1)
                        ? 0u
                        : (nd.parent_pop == 2 ? 1u : (nd.parent_pop <= 4 ? 2u : 3u));
                const std::size_t pl_bkt = (nd.parent_planar != 0) ? 1u : 0u;
                const std::size_t ictx = (rem_bkt << 3u) | (pop_bkt << 1u) | pl_bkt;
                if (arith.decode(idcm_probs[ictx]) == 1) {
                    std::uint32_t rv[3] = {prev_idcm_rx, prev_idcm_ry, prev_idcm_rz};
                    for (int a = 0; a < 3; ++a) {
                        if (has_prev_idcm) {
                            const std::size_t pbit = (nd.parent_planar >> a) & 1u;
                            const std::size_t sctx = static_cast<std::size_t>(a * 2) + pbit;
                            if (arith.decode(idcm_same_probs[sctx]) == 0) {
                                rv[a] = direct_bits.read(rem);
                            }
                        } else {
                            rv[a] = direct_bits.read(rem);
                        }
                    }
                    prev_idcm_rx = rv[0];
                    prev_idcm_ry = rv[1];
                    prev_idcm_rz = rv[2];
                    has_prev_idcm = true;
                    ucoords.push_back(
                        {(nd.px << rem) | rv[0], (nd.py << rem) | rv[1], (nd.pz << rem) | rv[2]});
                    if (ucoords.size() > U) return res;
                    continue;
                }
            }

            int nb_xm = 0, nb_xp = 0, nb_ym = 0, nb_yp = 0, nb_zm = 0, nb_zp = 0;
            if (use_nb) {
                const auto px = static_cast<std::int64_t>(nd.px);
                const auto py = static_cast<std::int64_t>(nd.py);
                const auto pz = static_cast<std::int64_t>(nd.pz);
                nb_xm = nb_set.contains(px - 1, py, pz, grid_lim) ? 1 : 0;
                nb_xp = nb_set.contains(px + 1, py, pz, grid_lim) ? 1 : 0;
                nb_ym = nb_set.contains(px, py - 1, pz, grid_lim) ? 1 : 0;
                nb_yp = nb_set.contains(px, py + 1, pz, grid_lim) ? 1 : 0;
                nb_zm = nb_set.contains(px, py, pz - 1, grid_lim) ? 1 : 0;
                nb_zp = nb_set.contains(px, py, pz + 1, grid_lim) ? 1 : 0;
            }

            std::uint8_t allowed_mask = 0xFFu;
            std::uint8_t cur_planar = 0;
            if (use_nb) {
                constexpr std::uint8_t kLoMask[3] = {0x55u, 0x33u, 0x0Fu};
                constexpr std::uint8_t kHiMask[3] = {0xAAu, 0xCCu, 0xF0u};
                const bool eligible[3] = {
                    (nb_xm == 0 && nb_xp == 0) || ((nd.parent_planar & 1u) != 0),
                    (nb_ym == 0 && nb_yp == 0) || ((nd.parent_planar & 2u) != 0),
                    (nb_zm == 0 && nb_zp == 0) || ((nd.parent_planar & 4u) != 0),
                };
                for (int a = 0; a < 3; ++a) {
                    if (!eligible[a]) continue;
                    const std::size_t pbit = (nd.parent_planar >> a) & 1u;
                    const std::size_t pctx = static_cast<std::size_t>(a * 2) + pbit;
                    if (arith.decode(planar_flag_probs[pctx]) == 1) {
                        const int pos_a = arith.decode(planar_pos_probs[pctx]);
                        allowed_mask = static_cast<std::uint8_t>(allowed_mask &
                                                                 (pos_a ? kHiMask[a] : kLoMask[a]));
                        cur_planar = static_cast<std::uint8_t>(cur_planar | (1u << a));
                    }
                }
            }

            int last_allowed = 7;
            while (last_allowed > 0 && !((allowed_mask >> last_allowed) & 1u)) --last_allowed;

            std::uint8_t occ = 0;
            std::uint8_t pop = 0;
            for (int c = 0; c < 8; ++c) {
                if (!((allowed_mask >> c) & 1u)) continue;
                int bit = 1;
                if (c < last_allowed || occ != 0) {
                    const int bx = c & 1;
                    const int by = (c >> 1) & 1;
                    const int bz = (c >> 2) & 1;
                    const int nx = bx ? nb_xp : nb_xm;
                    const int ny = by ? nb_yp : nb_ym;
                    const int nz = bz ? nb_zp : nb_zm;
                    const int sx = bx ? ((occ >> (c ^ 1)) & 1) : 0;
                    const int sy = by ? ((occ >> (c ^ 2)) & 1) : 0;
                    const int sz = bz ? ((occ >> (c ^ 4)) & 1) : 0;
                    const std::size_t ctx =
                        (static_cast<std::size_t>(c) << 6u) |
                        (static_cast<std::size_t>(nx | (ny << 1) | (nz << 2)) << 3u) |
                        static_cast<std::size_t>(sx | (sy << 1) | (sz << 2));
                    bit = arith.decode(occ_probs[band][ctx]);
                }
                if (bit) {
                    occ = static_cast<std::uint8_t>(occ | (1u << c));
                    ++pop;
                }
            }

            for (int c = 0; c < 8; ++c) {
                if (!((occ >> c) & 1u)) continue;
                const std::uint32_t cx = (nd.px << 1u) | static_cast<std::uint32_t>(c & 1);
                const std::uint32_t cy = (nd.py << 1u) | static_cast<std::uint32_t>((c >> 1) & 1);
                const std::uint32_t cz = (nd.pz << 1u) | static_cast<std::uint32_t>((c >> 2) & 1);
                if (shift == 0) {
                    ucoords.push_back({cx, cy, cz});
                    if (ucoords.size() > U) return res;
                } else {
                    nxt_nodes.push_back({cx, cy, cz, pop, cur_planar});
                }
            }
        }
        cur_nodes.swap(nxt_nodes);
    }

    if (ucoords.size() != U) return res;

    // Only restore Morton order when needed by attributes, duplicate expansion, or preserve_order!
    const bool need_morton = has_colors || has_normals || has_intensities || has_dups || has_order;
    if (enable_idcm && need_morton && U > 1) {
        std::vector<pc_detail::QuantPt> sort_tmp(U);
        for (std::size_t i = 0; i < U; ++i) {
            sort_tmp[i] = {
                ucoords[i][0], ucoords[i][1], ucoords[i][2], static_cast<std::uint32_t>(i),
                (qbits <= 21) ? pc_detail::morton3d_21(ucoords[i][0], ucoords[i][1], ucoords[i][2])
                              : 0ULL};
        }
        pc_detail::radix_sort_morton(sort_tmp, qbits);
        for (std::size_t i = 0; i < U; ++i) {
            ucoords[i] = {sort_tmp[i].x, sort_tmp[i].y, sort_tmp[i].z};
        }
    }

    // Expand multiplicities
    std::vector<std::array<std::uint32_t, 3>> mcoords;
    if (has_dups) {
        mcoords.reserve(N);
        std::array<pc_detail::BinProb, 16> mprobs{};
        for (std::size_t i = 0; i < U; ++i) {
            const std::uint32_t mult = pc_detail::decode_multiplicity(arith, mprobs);
            if (mcoords.size() + mult > N) return res;
            for (std::uint32_t m = 0; m < mult; ++m) mcoords.push_back(ucoords[i]);
        }
        if (mcoords.size() != N) return res;
    } else {
        if (U != N) return res;
        mcoords = std::move(ucoords);
    }

    const double inv_scale = span / static_cast<double>((1u << qbits) - 1u);
    std::vector<geom::Vec3d> mpts(N);
    for (std::size_t i = 0; i < N; ++i) {
        mpts[i] = {lox + static_cast<double>(mcoords[i][0]) * inv_scale,
                   loy + static_cast<double>(mcoords[i][1]) * inv_scale,
                   loz + static_cast<double>(mcoords[i][2]) * inv_scale};
    }

    std::vector<pc_detail::SpatialPred2> ptab;
    if (has_colors || has_normals || has_intensities) {
        pc_detail::build_spatial_pred_table(mcoords, ptab);
    }

    // 2. Decode Colors
    std::vector<std::array<std::uint8_t, 3>> mcols;
    if (has_colors) {
        std::vector<std::int32_t> yr, cor, cgr;
        if (!pc_detail::decode_residuals_rans(rd, N, yr) ||
            !pc_detail::decode_residuals_rans(rd, N, cor) ||
            !pc_detail::decode_residuals_rans(rd, N, cgr)) {
            return res;
        }
        const int cshift = 8 - cbits;
        const int cmask_fill = (cshift > 0) ? ((1 << cshift) - 1) : 0;
        std::vector<std::int32_t> yv(N), cov(N), cgv(N);
        mcols.resize(N);
        for (std::size_t i = 0; i < N; ++i) {
            yv[i] = yr[i] + pc_detail::eval_pred2(ptab[i], yv);
            cov[i] = cor[i] + pc_detail::eval_pred2(ptab[i], cov);
            cgv[i] = cgr[i] + pc_detail::eval_pred2(ptab[i], cgv);
            std::uint8_t r = 0, g = 0, b = 0;
            pc_detail::ycocg_to_rgb(yv[i], cov[i], cgv[i], r, g, b);
            if (cshift > 0) {
                r = static_cast<std::uint8_t>(
                    std::min(255, (static_cast<int>(r) << cshift) | (cmask_fill >> 1)));
                g = static_cast<std::uint8_t>(
                    std::min(255, (static_cast<int>(g) << cshift) | (cmask_fill >> 1)));
                b = static_cast<std::uint8_t>(
                    std::min(255, (static_cast<int>(b) << cshift) | (cmask_fill >> 1)));
            }
            mcols[i] = {r, g, b};
        }
    }

    // 3. Decode Unit Normals
    std::vector<geom::Vec3d> mnorms;
    if (has_normals) {
        std::vector<std::int32_t> ur, vr;
        if (!pc_detail::decode_residuals_rans(rd, N, ur) ||
            !pc_detail::decode_residuals_rans(rd, N, vr)) {
            return res;
        }
        std::vector<std::int32_t> uv(N), vv(N);
        mnorms.resize(N);
        for (std::size_t i = 0; i < N; ++i) {
            uv[i] = ur[i] + pc_detail::eval_pred2(ptab[i], uv);
            vv[i] = vr[i] + pc_detail::eval_pred2(ptab[i], vv);
            mnorms[i] = pc_detail::decode_oct_normal(uv[i], vv[i], nbits);
        }
    }

    // 4. Decode Scalar Intensities
    std::vector<float> mints;
    if (has_intensities) {
        const double imin = rd.f64();
        const double ispan = rd.f64();
        std::vector<std::int32_t> ir;
        if (!rd.ok || !pc_detail::decode_residuals_rans(rd, N, ir)) return res;
        const double iinv = ispan / static_cast<double>((1u << ibits) - 1u);
        std::vector<std::int32_t> iv(N);
        mints.resize(N);
        for (std::size_t i = 0; i < N; ++i) {
            iv[i] = ir[i] + pc_detail::eval_pred2(ptab[i], iv);
            mints[i] = static_cast<float>(imin + static_cast<double>(iv[i]) * iinv);
        }
    }

    // 5. Restore Original Input Order if requested
    if (has_order) {
        std::vector<std::int32_t> dr;
        if (!pc_detail::decode_residuals_rans(rd, N, dr)) return res;
        res.cloud.points.resize(N);
        if (has_colors) res.cloud.colors.resize(N);
        if (has_normals) res.cloud.normals.resize(N);
        if (has_intensities) res.cloud.intensities.resize(N);
        std::int32_t prev = 0;
        for (std::size_t i = 0; i < N; ++i) {
            prev += dr[i];
            if (prev < 0 || static_cast<std::size_t>(prev) >= N) return res;
            const auto dst = static_cast<std::size_t>(prev);
            res.cloud.points[dst] = mpts[i];
            if (has_colors) res.cloud.colors[dst] = mcols[i];
            if (has_normals) res.cloud.normals[dst] = mnorms[i];
            if (has_intensities) res.cloud.intensities[dst] = mints[i];
        }
    } else {
        res.cloud.points = std::move(mpts);
        if (has_colors) res.cloud.colors = std::move(mcols);
        if (has_normals) res.cloud.normals = std::move(mnorms);
        if (has_intensities) res.cloud.intensities = std::move(mints);
    }

    res.coord_bits = qbits;
    res.has_colors = has_colors;
    res.has_normals = has_normals;
    res.has_intensities = has_intensities;
    res.ok = true;
    return res;
}

inline PointCloudDecodeResult decode_point_cloud(const std::vector<std::uint8_t>& bytes) {
    return decode_point_cloud(bytes.data(), bytes.size());
}

}  // namespace krisite::codec

#endif  // KRISITE_CODEC_POINT_CLOUD_CODEC_HPP
