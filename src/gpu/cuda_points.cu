#include <array>
#include <cstdint>

#include "krisite/geom/plane.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/gpu/gpu_backend.hpp"

#include "cuda_common.cuh"

namespace krisite::gpu {

namespace {

__global__ void k_construct_points(const geom::PlaneD* __restrict__ planes,
                                   const std::array<std::uint32_t, 3>* __restrict__ keys,
                                   std::uint32_t n_keys, geom::HPointD* __restrict__ out_pts,
                                   geom::detail::ApproxPt* __restrict__ out_approx,
                                   std::uint64_t* __restrict__ out_hash,
                                   char* __restrict__ out_hashed) {
    const std::uint32_t id = blockIdx.x * blockDim.x + threadIdx.x;
    if (id >= n_keys) return;
    const auto k = keys[id];
    const geom::HPointD p = geom::intersect3(planes[k[0]], planes[k[1]], planes[k[2]]);
    out_pts[id] = p;
    out_approx[id] = geom::detail::make_approx_pt(p);
    std::uint64_t h = 0;
    const bool ok = geom::detail::hpoint_projective_hash(p, &h);
    out_hash[id] = h;
    out_hashed[id] = ok ? 1 : 0;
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
    if (cudaMemcpy(pool.planes.data(), planes, n_planes * sizeof(geom::PlaneD),
                   cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(pool.keys.data(), keys, n_keys * sizeof(std::array<std::uint32_t, 3>),
                   cudaMemcpyHostToDevice) != cudaSuccess) {
        return false;
    }
    const std::uint32_t nk32 = static_cast<std::uint32_t>(n_keys);
    const std::uint32_t blk = 128;
    const std::uint32_t grd = (nk32 + blk - 1) / blk;
    k_construct_points<<<grd, blk>>>(pool.planes.data(), pool.keys.data(), nk32, pool.pts.data(),
                                     pool.approx.data(), pool.hash.data(), pool.hashed.data());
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
    return true;
}

}  // namespace krisite::gpu
