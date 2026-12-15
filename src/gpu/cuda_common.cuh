#ifndef KRISITE_SRC_GPU_CUDA_COMMON_CUH
#define KRISITE_SRC_GPU_CUDA_COMMON_CUH

#include <cstddef>
#include <cstdint>
#include <mutex>

#include <cuda_runtime.h>

namespace krisite::gpu::detail {

/// 再利用可能なデバイス配列（毎回の cudaMalloc/cudaFree を回避）。
template <class T>
class DevBuf {
public:
    DevBuf() = default;
    ~DevBuf() { reset(); }
    DevBuf(const DevBuf&) = delete;
    DevBuf& operator=(const DevBuf&) = delete;

    bool ensure(std::size_t count) noexcept {
        if (count <= cap_) return true;
        reset();
        const std::size_t alloc_n = (count < 256) ? 256 : count + count / 4;
        if (cudaMalloc(reinterpret_cast<void**>(&ptr_), alloc_n * sizeof(T)) != cudaSuccess) {
            ptr_ = nullptr;
            cap_ = 0;
            return false;
        }
        cap_ = alloc_n;
        return true;
    }

    void reset() noexcept {
        if (ptr_ != nullptr) {
            cudaFree(ptr_);
            ptr_ = nullptr;
            cap_ = 0;
        }
    }

    T* data() noexcept { return ptr_; }
    const T* data() const noexcept { return ptr_; }
    std::size_t capacity() const noexcept { return cap_; }

private:
    T* ptr_ = nullptr;
    std::size_t cap_ = 0;
};

/// 全 GPU 呼び出しで共有するミューテックス（再利用バッファのスレッド安全性）。
std::mutex& gpu_mutex() noexcept;

}  // namespace krisite::gpu::detail

#endif
