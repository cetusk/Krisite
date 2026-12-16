#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

#include "krisite/geom/plane.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/gpu/gpu_backend.hpp"

#include "cuda_common.cuh"

namespace krisite::gpu {

namespace {

constexpr int kPtsBlk = 128;

__global__ void k_construct_points(const geom::PlaneD* __restrict__ planes,
                                   const std::array<std::uint32_t, 3>* __restrict__ keys,
                                   std::uint32_t n_keys, geom::HPointD* __restrict__ out_pts,
                                   geom::detail::ApproxPt* __restrict__ out_approx,
                                   std::uint64_t* __restrict__ out_hash,
                                   char* __restrict__ out_hashed) {
    __shared__ std::uint64_t s_rw[kPtsBlk];
    __shared__ std::uint64_t s_pref[kPtsBlk];
    __shared__ std::uint64_t s_inv[kPtsBlk];

    const int tx = threadIdx.x;
    const std::uint32_t id = blockIdx.x * kPtsBlk + tx;
    const bool valid = (id < n_keys);

    geom::HPointD p{};
    std::uint64_t rw = 0;
    if (valid) {
        const auto k = keys[id];
        p = geom::intersect3(planes[k[0]], planes[k[1]], planes[k[2]]);
        out_pts[id] = p;
        out_approx[id] = geom::detail::make_approx_pt(p);
        rw = geom::detail::proj_reduce_mod_p(p.w);
    }
    s_rw[tx] = rw;
    __syncthreads();

    // ブロック単位 Montgomery バッチ逆元（128 スレッドで proj_mod_inv を 1 回だけ実行）
    if (tx == 0) {
        std::uint64_t acc = 1;
        int last_nz = -1;
        for (int i = 0; i < kPtsBlk; ++i) {
            const std::uint64_t r = s_rw[i];
            if (r != 0) {
                acc = (last_nz < 0) ? r : geom::detail::proj_mod_mul(acc, r);
                s_pref[i] = acc;
                last_nz = i;
            } else {
                s_pref[i] = acc;
            }
        }
        std::uint64_t inv_all = (last_nz >= 0) ? geom::detail::proj_mod_inv(acc) : 0;
        for (int i = kPtsBlk - 1; i >= 0; --i) {
            const std::uint64_t r = s_rw[i];
            if (r == 0) {
                s_inv[i] = 0;
            } else {
                const std::uint64_t prev = (i > 0) ? s_pref[i - 1] : 1;
                // 最初の非零要素は prev==1 なので proj_mod_mul(inv_all, 1) == inv_all
                s_inv[i] = geom::detail::proj_mod_mul(inv_all, prev);
                inv_all = geom::detail::proj_mod_mul(inv_all, r);
            }
        }
    }
    __syncthreads();

    if (!valid) return;
    if (rw == 0) {
        out_hash[id] = 0;
        out_hashed[id] = 0;
        return;
    }
    const std::uint64_t inv = s_inv[tx];
    const std::uint64_t nx = geom::detail::proj_mod_mul(geom::detail::proj_reduce_mod_p(p.x), inv);
    const std::uint64_t ny = geom::detail::proj_mod_mul(geom::detail::proj_reduce_mod_p(p.y), inv);
    const std::uint64_t nz = geom::detail::proj_mod_mul(geom::detail::proj_reduce_mod_p(p.z), inv);
    std::uint64_t h = geom::detail::proj_splitmix64(nx ^ 0x100000001b3ULL);
    h = geom::detail::proj_splitmix64(h ^ ny);
    h = geom::detail::proj_splitmix64(h ^ nz);
    out_hash[id] = h;
    out_hashed[id] = 1;
}

struct PtsPool {
    detail::DevBuf<geom::PlaneD> planes;
    detail::DevBuf<std::array<std::uint32_t, 3>> keys;
    detail::DevBuf<geom::HPointD> pts;
    detail::DevBuf<geom::detail::ApproxPt> approx;
    detail::DevBuf<std::uint64_t> hash;
    detail::DevBuf<char> hashed;
};

}  // namespace

bool batch_construct_points(const geom::PlaneD* planes, std::size_t n_planes,
                            const std::array<std::uint32_t, 3>* keys, std::size_t n_keys,
                            geom::HPointD* out_pts, geom::detail::ApproxPt* out_approx,
                            std::uint64_t* out_hash, char* out_hashed) noexcept {
    if (!available() || n_keys < 2048 || n_planes == 0) return false;
    std::lock_guard<std::mutex> lk(detail::gpu_mutex());
    static PtsPool pool;
    if (!pool.planes.ensure(n_planes) || !pool.keys.ensure(n_keys) || !pool.pts.ensure(n_keys) ||
        !pool.approx.ensure(n_keys) || !pool.hash.ensure(n_keys) || !pool.hashed.ensure(n_keys)) {
        return false;
    }
    const bool prof = (std::getenv("KRISITE_GPU_PROFILE") != nullptr);
    const auto t0 = std::chrono::steady_clock::now();
    if (cudaMemcpy(pool.planes.data(), planes, n_planes * sizeof(geom::PlaneD),
                   cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(pool.keys.data(), keys, n_keys * sizeof(std::array<std::uint32_t, 3>),
                   cudaMemcpyHostToDevice) != cudaSuccess) {
        return false;
    }
    const auto t1 = std::chrono::steady_clock::now();
    const std::uint32_t nk32 = static_cast<std::uint32_t>(n_keys);
    const std::uint32_t grd = (nk32 + kPtsBlk - 1) / kPtsBlk;
    k_construct_points<<<grd, kPtsBlk>>>(pool.planes.data(), pool.keys.data(), nk32,
                                         pool.pts.data(), pool.approx.data(), pool.hash.data(),
                                         pool.hashed.data());
    if (prof) cudaDeviceSynchronize();
    const auto t2 = std::chrono::steady_clock::now();
    if (cudaMemcpy(out_pts, pool.pts.data(), n_keys * sizeof(geom::HPointD),
                   cudaMemcpyDeviceToHost) != cudaSuccess ||
        cudaMemcpy(out_approx, pool.approx.data(), n_keys * sizeof(geom::detail::ApproxPt),
                   cudaMemcpyDeviceToHost) != cudaSuccess ||
        cudaMemcpy(out_hash, pool.hash.data(), n_keys * sizeof(std::uint64_t),
                   cudaMemcpyDeviceToHost) != cudaSuccess ||
        cudaMemcpy(out_hashed, pool.hashed.data(), n_keys * sizeof(char), cudaMemcpyDeviceToHost) !=
            cudaSuccess) {
        return false;
    }
    const auto t3 = std::chrono::steady_clock::now();
    if (prof) {
        auto dms = [](auto a, auto b) {
            return std::chrono::duration<double, std::milli>(b - a).count();
        };
        std::fprintf(stderr,
                     "  [gpu_pts] keys=%zu planes=%zu | h2d=%.1fms kern=%.1fms d2h=%.1fms\n",
                     n_keys, n_planes, dms(t0, t1), dms(t1, t2), dms(t2, t3));
    }
    return true;
}

}  // namespace krisite::gpu
