// Krisite — Phase 7 共平面再併合（§6.4）・Snap Rounding（§6.5）の単体テスト
#include <cmath>
#include <cstdio>
#include <vector>

#include "krisite/csg/postprocess.hpp"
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
        {0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4},
        {3, 7, 6}, {3, 6, 2}, {0, 4, 7}, {0, 7, 3}, {1, 2, 6}, {1, 6, 5},
    };
    return m;
}

}  // namespace

int main() {
    std::printf("=== postprocess.hpp テスト (b=%zu) ===\n", kCoordBits);

    // 1. 共平面再併合: 八分木細分化された立方体（depth=3 固定分割 → 多数の小三角形）を最小化
    {
        const TriMesh a = make_box(0, 0, 0, 100, 100, 100);
        const TriMesh b = make_box(50, 0, 0, 150, 100, 100);
        BoolOptions opt;
        opt.depth = 3;
        opt.adaptive = false;
        const PolySoup soup = boolean(from_mesh(a), from_mesh(b), BoolOp::Union, opt);
        const SoupMesh raw = to_mesh(soup);
        const double vol_before = signed_volume(raw);

        // 1a. 属性境界を無視して完全幾何簡約 → 結合箱 (0..150 x 0..100 x 0..100) が大幅削減
        MergeCoplanarOptions mopt;
        mopt.preserve_attributes = false;
        mopt.simplify_creases = true;
        MergeCoplanarStats st{};
        const SoupMesh merged = merge_coplanar(raw, soup, mopt, &st);
        std::printf("  box union re-merge: %zu -> %zu tris (int_v=%zu, crease_v=%zu)\n",
                    st.input_triangles, st.output_triangles, st.removed_interior_vertices,
                    st.removed_crease_vertices);
        KRI_CHECK(merged.triangles.size() < raw.triangles.size());
        KRI_CHECK(merged.triangles.size() == 12);  // 完全な直方体 12 三角形まで最小化！
        KRI_CHECK(check_topology(merged.triangles).ok());
        KRI_CHECK(std::abs(signed_volume(merged) - vol_before) < 1e-3);

        // 1b. preserve_attributes = true でも大幅に減少し、由来タグ境界は保持される
        MergeCoplanarOptions mopt_attr;
        mopt_attr.preserve_attributes = true;
        MergeCoplanarStats st_attr{};
        const SoupMesh merged_attr = merge_coplanar(raw, soup, mopt_attr, &st_attr);
        std::printf("  box union (preserve_attr): %zu -> %zu tris\n", st_attr.input_triangles,
                    st_attr.output_triangles);
        KRI_CHECK(merged_attr.triangles.size() < raw.triangles.size());
        KRI_CHECK(check_topology(merged_attr.triangles).ok());
        KRI_CHECK(std::abs(signed_volume(merged_attr) - vol_before) < 1e-3);
        KRI_CHECK(merged_attr.tri_src.size() == merged_attr.triangles.size());
    }

    // 2. 穴あき面（貫通孔付きブロック）の共平面再併合: 位相・体積完全保存
    {
        const TriMesh outer = make_box(0, 0, 0, 100, 100, 100);
        const TriMesh hole = make_box(30, 30, -20, 70, 70, 120);
        BoolOptions opt;
        opt.depth = 3;
        opt.adaptive = false;
        const PolySoup soup = boolean(from_mesh(outer), from_mesh(hole), BoolOp::Difference, opt);
        const SoupMesh raw = to_mesh(soup);
        const double vol_before = signed_volume(raw);

        MergeCoplanarOptions mopt;
        mopt.preserve_attributes = false;
        MergeCoplanarStats st{};
        const SoupMesh merged = merge_coplanar(raw, soup, mopt, &st);
        std::printf("  holed block re-merge: %zu -> %zu tris\n", st.input_triangles,
                    st.output_triangles);
        KRI_CHECK(merged.triangles.size() < raw.triangles.size());
        KRI_CHECK(check_topology(merged.triangles).ok());
        KRI_CHECK(std::abs(signed_volume(merged) - vol_before) < 1e-2);
    }

    // 3. Snap Rounding（§6.5）: 斜交切断による有理構成点メッシュを整数格子および double へ安全丸め
    {
        const TriMesh box = make_box(0, 0, 0, 1000, 1000, 1000);
        const PlaneD oblique = plane_from_triangle({1200, 0, 0}, {0, 1200, 0}, {0, 0, 1200});
        const PolySoup cut_soup = clip(box, oblique, false);
        const SoupMesh exact_mesh = to_mesh(cut_soup);

        const SnapResult sr = snap_round_integer(exact_mesh, &cut_soup);
        std::printf("  snap_round_integer: V=%zu T=%zu clean=%d flipped=%zu si=%zu collapsed=%zu\n",
                    sr.mesh.vertices.size(), sr.mesh.triangles.size(), sr.report.clean() ? 1 : 0,
                    sr.report.flipped_triangles, sr.report.self_intersections,
                    sr.report.collapsed_vertices);
        KRI_CHECK(sr.report.clean());
        KRI_CHECK(sr.report.topology.ok());
        KRI_CHECK(sr.report.self_intersections == 0);
        KRI_CHECK(sr.report.flipped_triangles == 0);
        const double v_exact = signed_volume(exact_mesh);
        const double v_snap = signed_volume(sr.mesh);
        KRI_CHECK(std::abs(v_snap - v_exact) / v_exact < 1e-3);

        // to_float_mesh 検証
        const GridTransform xf = GridTransform::from_bounds({0.0, 0.0, 0.0}, {10.0, 10.0, 10.0});
        const FloatMeshResult fm = to_float_mesh(exact_mesh, xf, &cut_soup);
        KRI_CHECK(fm.clean());
        KRI_CHECK(fm.vertices.size() == exact_mesh.vertices.size());
        KRI_CHECK(fm.triangles.size() == exact_mesh.triangles.size());
    }

    return kritest::finish("postprocess");
}
