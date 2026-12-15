// Krisite 最小利用例: 浮動小数点メッシュの量子化 → 厳密 CSG → 実用クエリ → 逆量子化
#include <cmath>
#include <cstdio>
#include <vector>

#include <krisite/krisite.hpp>

namespace {

struct FloatMesh {
    std::vector<kri::geom::Vec3d> vertices;
    std::vector<kri::mesh::Tri> triangles;
};

FloatMesh make_float_box(double x0, double y0, double z0, double x1, double y1, double z1) {
    FloatMesh m;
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
    // 1. 浮動小数点メッシュを共通の整数格子へ量子化
    const FloatMesh fa = make_float_box(0.0, 0.0, 0.0, 2.0, 2.0, 2.0);
    const FloatMesh fb = make_float_box(1.0, 0.5, 0.5, 3.0, 1.5, 1.5);
    const auto xform = kri::geom::GridTransform::from_point_sets({&fa.vertices, &fb.vertices});
    const auto qa = kri::geom::quantize_mesh(fa.vertices, fa.triangles, xform);
    const auto qb = kri::geom::quantize_mesh(fb.vertices, fb.triangles, xform);

    // 2. 厳密差集合 (A \ B) → 閉じた 2-多様体メッシュ抽出
    const kri::csg::PolySoup soup_diff = kri::csg::boolean(
        kri::csg::from_mesh(qa.mesh), kri::csg::from_mesh(qb.mesh), kri::csg::BoolOp::Difference);
    const kri::csg::SoupMesh diff_mesh = kri::csg::to_mesh(soup_diff);
    const auto topo = kri::mesh::check_topology(diff_mesh.triangles);

    // 3. 実空間へ逆量子化・体積確認（理論値: 2^3 - 1*1*1 = 7.0）
    const auto world_verts = kri::geom::dequantize_vertices(diff_mesh.vertices, xform);
    const double world_vol =
        kri::csg::signed_volume(diff_mesh) * xform.scale * xform.scale * xform.scale;

    // 4. 由来タグでマテリアル ID を自動引き継ぎ（A=1, B=2）
    const std::vector<std::vector<int>> src_mats = {
        std::vector<int>(qa.mesh.triangles.size(), 1),
        std::vector<int>(qb.mesh.triangles.size(), 2),
    };
    const auto out_mats = kri::csg::transfer_face_attributes(diff_mesh, src_mats, 0);

    // 5. 厳密平面切断（x = 0.5）とシェル分離・点内外判定
    const kri::geom::IPoint q_cut = kri::geom::quantize({0.5, 0.0, 0.0}, xform);
    const auto sliced =
        kri::csg::slice(soup_diff, kri::geom::plane_axis_aligned(kri::geom::Axis::X, q_cut.x));
    const auto slice_pos = kri::csg::to_mesh(sliced.positive);
    const auto shells = kri::csg::split_shells(diff_mesh);
    const bool pt_in_a = kri::csg::contains(qa.mesh, kri::geom::quantize({0.25, 1.0, 1.0}, xform));

    std::printf(
        "Krisite example (b=%zu): V=%zu T=%zu manifold=%d vol=%.6f shells=%zu "
        "mats=%zu slice_pos_T=%zu pt_in_a=%d\n",
        kri::kCoordBits, world_verts.size(), diff_mesh.triangles.size(), topo.ok() ? 1 : 0,
        world_vol, shells.size(), out_mats.size(), slice_pos.triangles.size(), pt_in_a ? 1 : 0);

    if (!topo.ok() || std::abs(world_vol - 7.0) > 1e-4 || shells.size() != 1 || !pt_in_a) {
        return 1;
    }
    return 0;
}
