// Krisite — Dedicated Point-Cloud Codec (KRPC / .krpc) Unit Tests (v0.6.5)
#include <cassert>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

#include "krisite/codec/point_cloud_codec.hpp"

using namespace krisite;

static codec::PointCloud make_surface(std::size_t n) {
    codec::PointCloud pc;
    pc.points.reserve(n);
    pc.colors.reserve(n);
    pc.normals.reserve(n);
    const double pi = 3.14159265358979323846;
    const std::size_t nu = static_cast<std::size_t>(std::sqrt(static_cast<double>(n) * 2.0));
    const std::size_t nv = (n + nu - 1) / nu;
    for (std::size_t i = 0; i < nu && pc.points.size() < n; ++i) {
        const double u = 2.0 * pi * static_cast<double>(i) / static_cast<double>(nu);
        for (std::size_t j = 0; j < nv && pc.points.size() < n; ++j) {
            const double v = 2.0 * pi * static_cast<double>(j) / static_cast<double>(nv);
            const double R = 1.0 + 0.12 * std::sin(3.0 * u) * std::cos(2.0 * v);
            const double r = 0.35 + 0.05 * std::cos(4.0 * u + v);
            pc.points.push_back({(R + r * std::cos(v)) * std::cos(u),
                                 (R + r * std::cos(v)) * std::sin(u), r * std::sin(v)});
            pc.normals.push_back(
                {std::cos(v) * std::cos(u), std::cos(v) * std::sin(u), std::sin(v)});
            pc.colors.push_back({
                static_cast<std::uint8_t>(127.5 + 110.0 * std::cos(u)),
                static_cast<std::uint8_t>(127.5 + 110.0 * std::sin(v)),
                static_cast<std::uint8_t>(127.5 + 110.0 * std::sin(u + v)),
            });
        }
    }
    return pc;
}

static codec::PointCloud make_lidar(std::size_t rings, std::size_t azim) {
    codec::PointCloud pc;
    pc.points.reserve(rings * azim);
    pc.intensities.reserve(rings * azim);
    const double pi = 3.14159265358979323846;
    for (std::size_t r = 0; r < rings; ++r) {
        const double elev =
            (-15.0 + 25.0 * static_cast<double>(r) / static_cast<double>(rings - 1)) * pi / 180.0;
        for (std::size_t a = 0; a < azim; ++a) {
            const double theta = 2.0 * pi * static_cast<double>(a) / static_cast<double>(azim);
            double dist = 25.0;
            if (elev < -0.02) {
                dist = std::min(40.0, 1.7 / std::sin(-elev));
            } else {
                const double dx =
                    std::abs(std::cos(theta)) > 1e-4 ? (12.0 / std::abs(std::cos(theta))) : 40.0;
                const double dy =
                    std::abs(std::sin(theta)) > 1e-4 ? (24.0 / std::abs(std::sin(theta))) : 40.0;
                dist = std::min({40.0, dx, dy});
            }
            pc.points.push_back({dist * std::cos(elev) * std::cos(theta),
                                 dist * std::cos(elev) * std::sin(theta), dist * std::sin(elev)});
            pc.intensities.push_back(static_cast<float>(0.2 + 0.6 * std::exp(-dist / 30.0)));
        }
    }
    return pc;
}

int main() {
    // 1. Organic surface (XYZ + lossless RGB8 + 10-bit octahedral normals) with preserve_order
    {
        auto pc = make_surface(4096);
        codec::PointCloudEncodeOptions opt;
        opt.coord_bits = 14;
        opt.color_bits = 8;
        opt.normal_bits = 10;
        opt.preserve_order = true;
        const auto enc = codec::encode_point_cloud(pc, opt);
        assert(enc.ok && enc.bytes.size() > 32);
        const auto dec = codec::decode_point_cloud(enc.bytes);
        assert(dec.ok && dec.cloud.size() == pc.size());
        assert(dec.has_colors && dec.has_normals && !dec.has_intensities);
        double max_pe = 0.0;
        double min_ndot = 1.0;
        for (std::size_t i = 0; i < pc.size(); ++i) {
            const double dx = pc.points[i].x - dec.cloud.points[i].x;
            const double dy = pc.points[i].y - dec.cloud.points[i].y;
            const double dz = pc.points[i].z - dec.cloud.points[i].z;
            max_pe = std::max(max_pe, std::sqrt(dx * dx + dy * dy + dz * dz));
            assert(pc.colors[i] == dec.cloud.colors[i]);  // 100% lossless RGB8!
            const double dot = pc.normals[i].x * dec.cloud.normals[i].x +
                               pc.normals[i].y * dec.cloud.normals[i].y +
                               pc.normals[i].z * dec.cloud.normals[i].z;
            min_ndot = std::min(min_ndot, dot);
        }
        assert(max_pe < 5e-4);
        assert(min_ndot > 0.9999);
        std::printf("[1] Surface XYZ+RGB8+Norms: %zu B (%.2f bpp, max_err=%.2e, min_dot=%.6f) OK\n",
                    enc.bytes.size(), enc.bpp_total, max_pe, min_ndot);
    }

    // 2. LiDAR street scan (planar ground + walls + intensity, Morton order)
    {
        auto pc = make_lidar(32, 256);
        codec::PointCloudEncodeOptions opt;
        opt.coord_bits = 14;
        opt.intensity_bits = 10;
        const auto enc = codec::encode_point_cloud(pc, opt);
        assert(enc.ok && enc.bpp_geom < 24.0);
        const auto dec = codec::decode_point_cloud(enc.bytes);
        assert(dec.ok && dec.cloud.size() == pc.size() && dec.has_intensities);
        std::printf("[2] LiDAR 32x256 XYZ+Int: %zu B (geom=%.2f bpp, tot=%.2f bpp) OK\n",
                    enc.bytes.size(), enc.bpp_geom, enc.bpp_total);
    }

    // 3. Axis-aligned CAD planes (Planar Mode + IDCM same_axis shortcut)
    {
        codec::PointCloud cad;
        std::mt19937 rng(7);
        std::uniform_real_distribution<double> u(-1.0, 1.0);
        for (int i = 0; i < 4096; ++i) {
            const int f = i % 6;
            const double a = u(rng), b = u(rng);
            if (f == 0)
                cad.points.push_back({-1.0, a, b});
            else if (f == 1)
                cad.points.push_back({1.0, a, b});
            else if (f == 2)
                cad.points.push_back({a, -1.0, b});
            else if (f == 3)
                cad.points.push_back({a, 1.0, b});
            else if (f == 4)
                cad.points.push_back({a, b, -1.0});
            else
                cad.points.push_back({a, b, 1.0});
        }
        const auto enc = codec::encode_point_cloud(cad);
        assert(enc.ok && enc.bpp_total < 26.5);
        const auto dec = codec::decode_point_cloud(enc.bytes);
        assert(dec.ok && dec.cloud.size() == cad.size());
        std::printf("[3] CAD Planes 4K: %zu B (%.2f bpp) OK\n", enc.bytes.size(), enc.bpp_total);
    }

    // 4. Duplicate points + multi-bitwidth sweep (8, 12, 16, 20, 22 bits) + lossy color_bits=6
    {
        auto pc = make_surface(512);
        for (int d = 0; d < 17; ++d) {
            pc.points.push_back(pc.points[static_cast<std::size_t>(d % 5)]);
            pc.colors.push_back(pc.colors[static_cast<std::size_t>(d % 5)]);
            pc.normals.push_back(pc.normals[static_cast<std::size_t>(d % 5)]);
        }
        for (int qb : {8, 12, 16, 20, 22}) {
            codec::PointCloudEncodeOptions opt;
            opt.coord_bits = qb;
            opt.color_bits = (qb == 8) ? 6 : 8;
            opt.preserve_order = true;
            const auto enc = codec::encode_point_cloud(pc, opt);
            assert(enc.ok);
            const auto dec = codec::decode_point_cloud(enc.bytes);
            assert(dec.ok && dec.cloud.size() == pc.size() && dec.coord_bits == qb);
        }
        std::printf("[4] Duplicates + 8/12/16/20/22-bit sweep OK\n");
    }

    // 5. Corrupt / truncated buffer safety (must reject cleanly without UB/crash)
    {
        const std::vector<std::uint8_t> bad1 = {'K', 'R', 'P', 'X', 1, 0, 14, 8};
        assert(!codec::decode_point_cloud(bad1).ok);
        auto pc = make_surface(64);
        auto enc = codec::encode_point_cloud(pc);
        assert(enc.ok && enc.bytes.size() > 32);
        std::vector<std::uint8_t> trunc(enc.bytes.begin(), enc.bytes.begin() + 20);
        assert(!codec::decode_point_cloud(trunc).ok);
        std::printf("[5] Corrupt/truncated rejection OK\n");
    }

    std::printf("ALL_POINT_CLOUD_CODEC_TESTS_PASSED\n");
    return 0;
}
