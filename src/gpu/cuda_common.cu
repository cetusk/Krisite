#include <cstdio>
#include <mutex>
#include <string>

#include "krisite/gpu/gpu_backend.hpp"

#include "cuda_common.cuh"

namespace krisite::gpu {

namespace detail {

std::mutex& gpu_mutex() noexcept {
    static std::mutex m;
    return m;
}

}  // namespace detail

namespace {

struct DeviceInfo {
    bool ok = false;
    std::string name;
};

const DeviceInfo& probe_device() noexcept {
    static const DeviceInfo info = []() {
        DeviceInfo d;
        int count = 0;
        if (cudaGetDeviceCount(&count) != cudaSuccess || count <= 0) return d;
        cudaDeviceProp prop{};
        if (cudaGetDeviceProperties(&prop, 0) != cudaSuccess) return d;
        char buf[512];
        std::snprintf(buf, sizeof(buf), "%.200s (sm_%d%d, %.1f GB)", prop.name, prop.major,
                      prop.minor,
                      static_cast<double>(prop.totalGlobalMem) / (1024.0 * 1024.0 * 1024.0));
        d.ok = true;
        d.name = buf;
        return d;
    }();
    return info;
}

}  // namespace

bool available() noexcept {
    return probe_device().ok;
}

const char* device_name() noexcept {
    return probe_device().name.c_str();
}

bool warmup() noexcept {
    if (!available()) return false;
    std::lock_guard<std::mutex> lk(detail::gpu_mutex());
    return cudaFree(nullptr) == cudaSuccess;
}

}  // namespace krisite::gpu
