// Krisite — 共通コンパイル時設定
//
// SPEC-phase0.md §2（座標モデル）, §3.4（実装上の要求）
#ifndef KRISITE_CONFIG_HPP
#define KRISITE_CONFIG_HPP

#include <cstddef>

// 入力座標のビット幅 b。CMake オプション KRISITE_COORD_BITS から与えられる。
#ifndef KRISITE_COORD_BITS
#define KRISITE_COORD_BITS 26
#endif

// 全演算のオーバーフロー検査。CMake オプション KRISITE_CHECKED_ARITH、
// または Debug ビルドで自動的に 1 になる。
#ifndef KRISITE_CHECKED_ARITH
#define KRISITE_CHECKED_ARITH 0
#endif

// CUDA __host__ __device__ 修飾子（通常 CPU ビルドでは空展開）
#if defined(__CUDACC__)
#define KRISITE_HD __host__ __device__
#else
#define KRISITE_HD
#endif

namespace krisite {

/// 入力座標のビット幅 b（符号ビット込み）。
///
/// SPEC-phase0.md §3.1 の表は「座標差 p2-p1 が b+1 ビット」から始まる。
/// これが成り立つのは座標そのものが符号付き b ビット、すなわち
/// `-2^(b-1) <= coord <= 2^(b-1) - 1` のときである。
/// 既定は b = 26（区間 [-2^25, 2^25-1]）で、メッシュ実データでの量子化併合を
/// 大幅に抑える（Thingi10K で b=21 比 8.6 倍減）。64bit Morton 制約のある点群
/// コーデック用途などでは -DKRISITE_COORD_BITS=21 を指定して引き続き利用できる。
/// SPEC §2 の「|coord| < 2^b」は概略の記述であり、ビット幅解析の基準は §3.1 の表とする。
inline constexpr std::size_t kCoordBits = static_cast<std::size_t>(KRISITE_COORD_BITS);

static_assert(kCoordBits >= 4, "b が小さすぎます");
static_assert(kCoordBits <= 31, "IPoint は int32 座標。b <= 31 であること");

/// 座標の許容範囲（両端含む）。
inline constexpr long long kCoordMin = -(1LL << (kCoordBits - 1));
inline constexpr long long kCoordMax = (1LL << (kCoordBits - 1)) - 1;

}  // namespace krisite

#endif  // KRISITE_CONFIG_HPP
