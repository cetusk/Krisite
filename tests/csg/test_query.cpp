// Krisite — Phase 6 実用クエリ・演算（query.hpp）の単体テスト
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

#include "krisite/csg/query.hpp"
#include "krisite/mesh/topology.hpp"

#include "test_util.hpp"

using namespace krisite;
using namespace krisite::geom;
using namespace krisite::mesh;
using namespace krisite::csg;

namespace {

TriMesh make_box(std::int32_t x0, std::int32_t y0, std::int32_t z0, std::int32_t x1,
                 std::int32_t y1, std::int32_t z1) {
    TriMesh m;
    m.vertices = {
        {x0, y0, z0}, {x1, y0, z0}, {x1, y1, z0}, {x0, y1, z0},
        {x0, y0, z1}, {x1, y0, z1}, {x1, y1, z1}, {x0, y1, z1},
    };
    m.triangles = {
        {0, 2, 1}, {0, 3, 2},  // -Z
        {4, 5, 6}, {4, 6, 7},  // +Z
        {0, 1, 5}, {0, 5, 4},  // -Y
        {3, 7, 6}, {3, 6, 2},  // +Y
        {0, 4, 7}, {0, 7, 3},  // -X
        {1, 2, 6}, {1, 6, 5},  // +X
    };
    return m;
}

}  // namespace

int main() {
    std::printf("=== query.hpp テスト (b=%zu) ===\n", kCoordBits);

    // 1. ExactMeshQuery: contains / classify / winding_number（内部・境界・外部）
    {
        const TriMesh box = make_box(0, 0, 0, 100, 100, 100);
        const ExactMeshQuery q(box);
        KRI_CHECK(q.classify(IPoint{50, 50, 50}) == PointLocation::Inside);
        KRI_CHECK(q.winding_number(IPoint{50, 50, 50}) == 1);
        KRI_CHECK(q.contains(IPoint{50, 50, 50}));

        KRI_CHECK(q.classify(IPoint{150, 50, 50}) == PointLocation::Outside);
        KRI_CHECK(q.winding_number(IPoint{150, 50, 50}) == 0);
        KRI_CHECK(!q.contains(IPoint{150, 50, 50}));

        KRI_CHECK(q.classify(IPoint{0, 50, 50}) == PointLocation::OnBoundary);
        KRI_CHECK(q.classify(IPoint{100, 100, 50}) == PointLocation::OnBoundary);
        KRI_CHECK(q.classify(IPoint{0, 0, 0}) == PointLocation::OnBoundary);
        KRI_CHECK(q.contains(IPoint{0, 50, 50}, true));
        KRI_CHECK(!q.contains(IPoint{0, 50, 50}, false));

        KRI_CHECK(contains(box, IPoint{50, 50, 50}));
        KRI_CHECK(!contains(box, IPoint{-1, 50, 50}));
        KRI_CHECK(winding_number(box, IPoint{50, 50, 50}) == 1);
    }

    // 2. 厳密平面切断 slice / clip（軸平行・斜交平面・共平面・中空立体）
    {
        const TriMesh box = make_box(0, 0, 0, 100, 100, 100);
        const double orig_vol = signed_volume(box);
        KRI_CHECK(std::abs(orig_vol - 1e6) < 1e-6);

        // 2a. 軸平行平面 z = 40
        {
            const PlaneD pl = plane_axis_aligned(Axis::Z, 40);
            const SliceResult sr = slice(box, pl);
            const SoupMesh pos = to_mesh(sr.positive);
            const SoupMesh neg = to_mesh(sr.negative);
            KRI_CHECK(check_topology(pos.triangles).ok());
            KRI_CHECK(check_topology(neg.triangles).ok());
            const double vp = signed_volume(pos);
            const double vn = signed_volume(neg);
            KRI_CHECK(std::abs(vp - 600000.0) < 1e-3);
            KRI_CHECK(std::abs(vn - 400000.0) < 1e-3);
            KRI_CHECK(std::abs((vp + vn) - orig_vol) < 1e-3);
        }

        // 2b. 斜交平面 x + y + z = 120
        {
            const PlaneD oblique = plane_from_triangle({120, 0, 0}, {0, 120, 0}, {0, 0, 120});
            const SliceResult sr = slice(box, oblique);
            const SoupMesh pos = to_mesh(sr.positive);
            const SoupMesh neg = to_mesh(sr.negative);
            KRI_CHECK(check_topology(pos.triangles).ok());
            KRI_CHECK(check_topology(neg.triangles).ok());
            const double vp = signed_volume(pos);
            const double vn = signed_volume(neg);
            KRI_CHECK(vp > 0.0 && vn > 0.0);
            KRI_CHECK(std::abs((vp + vn) - orig_vol) < 1e-3);
        }

        // 2c. 境界面に共平面な切断 z = 0
        {
            const PlaneD pl = plane_axis_aligned(Axis::Z, 0);
            const SliceResult sr = slice(box, pl);
            const SoupMesh pos = to_mesh(sr.positive);
            const SoupMesh neg = to_mesh(sr.negative);
            KRI_CHECK(check_topology(pos.triangles).ok());
            KRI_CHECK(neg.empty());
            KRI_CHECK(std::abs(signed_volume(pos) - orig_vol) < 1e-3);
        }

        // 2d. 穴あき立体（中空箱）の斜交切断 + clip()
        {
            const TriMesh outer = make_box(0, 0, 0, 100, 100, 100);
            const TriMesh inner = make_box(30, 30, 30, 70, 70, 70);
            const PolySoup hollow = boolean(from_mesh(outer), from_mesh(inner), BoolOp::Difference);
            const double hollow_vol = 1000000.0 - 64000.0;

            const PlaneD pl = plane_from_triangle({0, 50, 0}, {100, 50, 20}, {0, 50, 100});
            const SliceResult sr = slice(hollow, pl);
            const SoupMesh pos = to_mesh(sr.positive);
            const SoupMesh neg = to_mesh(sr.negative);
            KRI_CHECK(check_topology(pos.triangles).ok());
            KRI_CHECK(check_topology(neg.triangles).ok());
            KRI_CHECK(std::abs((signed_volume(pos) + signed_volume(neg)) - hollow_vol) < 1e-2);

            const SoupMesh clipped = to_mesh(clip(hollow, pl, true));
            KRI_CHECK(std::abs(signed_volume(clipped) - signed_volume(pos)) < 1e-3);
        }
    }

    // 3. split_shells
    {
        const TriMesh a = make_box(0, 0, 0, 40, 40, 40);
        const TriMesh b = make_box(100, 0, 0, 160, 60, 60);
        const SoupMesh u = to_mesh(boolean(from_mesh(a), from_mesh(b), BoolOp::Union));
        const std::vector<SoupMesh> shells = split_shells(u);
        KRI_CHECK(shells.size() == 2);
        double v0 = signed_volume(shells[0]);
        double v1 = signed_volume(shells[1]);
        if (v0 > v1) std::swap(v0, v1);
        KRI_CHECK(std::abs(v0 - 64000.0) < 1e-2);
        KRI_CHECK(std::abs(v1 - 216000.0) < 1e-2);
        KRI_CHECK(check_topology(shells[0].triangles).ok());
        KRI_CHECK(check_topology(shells[1].triangles).ok());

        TriMesh combined = a;
        const auto base = static_cast<VertexId>(combined.vertices.size());
        for (const auto& v : b.vertices) combined.vertices.push_back(v);
        for (const auto& t : b.triangles) {
            combined.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        const std::vector<TriMesh> tshells = split_shells(combined);
        KRI_CHECK(tshells.size() == 2);
    }

    // 4. bounding_box / exact_bounding_box / bounding_box_d
    {
        const TriMesh a = make_box(-20, 10, 5, 80, 90, 55);
        const ExactBBoxI bbi = bounding_box(a);
        KRI_CHECK(bbi.valid);
        KRI_CHECK(bbi.min == (IPoint{-20, 10, 5}));
        KRI_CHECK(bbi.max == (IPoint{80, 90, 55}));

        const TriMesh b = make_box(50, 10, 5, 130, 90, 55);
        const SoupMesh u = to_mesh(boolean(from_mesh(a), from_mesh(b), BoolOp::Union));
        const BBoxD bbd = bounding_box_d(u);
        KRI_CHECK(bbd.valid);
        KRI_CHECK(std::abs(bbd.min.x - (-20.0)) < 1e-9);
        KRI_CHECK(std::abs(bbd.max.x - 130.0) < 1e-9);
        KRI_CHECK(std::abs(bbd.min.y - 10.0) < 1e-9);
        KRI_CHECK(std::abs(bbd.max.z - 55.0) < 1e-9);
    }

    // 5. 由来タグによる面属性・頂点角補間引き継ぎ
    {
        const TriMesh a = make_box(0, 0, 0, 100, 100, 100);
        const TriMesh b = make_box(50, 0, 0, 150, 100, 100);
        const SoupMesh diff = to_mesh(boolean(from_mesh(a), from_mesh(b), BoolOp::Difference));

        const std::vector<std::vector<int>> mats = {
            std::vector<int>(a.triangles.size(), 10),
            std::vector<int>(b.triangles.size(), 20),
        };
        const std::vector<int> out_mats = transfer_face_attributes(diff, mats, -1);
        KRI_CHECK(out_mats.size() == diff.triangles.size());
        std::size_t n10 = 0, n20 = 0;
        for (int m : out_mats) {
            KRI_CHECK(m == 10 || m == 20);
            if (m == 10) ++n10;
            if (m == 20) ++n20;
        }
        KRI_CHECK(n10 > 0 && n20 > 0);

        const auto make_corner_field = [](const TriMesh& m) {
            std::vector<std::array<double, 3>> c(m.triangles.size());
            for (std::size_t i = 0; i < m.triangles.size(); ++i) {
                for (int k = 0; k < 3; ++k) {
                    const IPoint& p = m.vertices[m.triangles[i][k]];
                    c[i][k] = static_cast<double>(p.x) + 2.0 * p.y + 3.0 * p.z;
                }
            }
            return c;
        };
        const auto out_vals = transfer_corner_attributes<double>(
            diff, {a, b}, {make_corner_field(a), make_corner_field(b)},
            [](double f0, double f1, double f2, double u, double v, double w) {
                return u * f0 + v * f1 + w * f2;
            },
            -1e9);
        for (std::size_t i = 0; i < diff.triangles.size(); ++i) {
            for (int k = 0; k < 3; ++k) {
                const Vec3d p = to_double3(diff.vertices[diff.triangles[i][k]]);
                const double expect = p.x + 2.0 * p.y + 3.0 * p.z;
                KRI_CHECK(std::abs(out_vals[i][k] - expect) < 1e-6);
            }
        }
    }

    std::printf("query: 全通過\n");
    return 0;
}
