// Krisite — 公開アンブレラヘッダ（Phase 0-20 / v0.6.5）
//
// Krisite — exact, plane-based geometry for point clouds and meshes
//
// 既定の公開経路（Phase 3–6: PolySoup / soup_boolean / to_mesh / query / quantize /
// self_intersect / ThreadPool / 任意の CUDA GPU バックエンド境界）をまとめて提供します。
// Phase 1–2 の二項正解器経路が必要な場合のみ `krisite/csg/boolean.hpp` を個別に
// インクルードしてください。
#ifndef KRISITE_KRISITE_HPP
#define KRISITE_KRISITE_HPP

#include "krisite/arith/fixed_int.hpp"
#include "krisite/arith/intrinsics.hpp"
#include "krisite/arith/ops.hpp"
#include "krisite/attr/mesh_attributes.hpp"
#include "krisite/cad/cad_modeling.hpp"
#include "krisite/cad/fillet_bevel.hpp"
#include "krisite/cad/nurbs_subdiv.hpp"
#include "krisite/codec/mesh_codec.hpp"
#include "krisite/codec/point_cloud_codec.hpp"
#include "krisite/codec/rans.hpp"
#include "krisite/collision/bounding_gjk.hpp"
#include "krisite/config.hpp"
#include "krisite/csg/engine_router.hpp"
#include "krisite/csg/localized_boolean.hpp"
#include "krisite/csg/plane_table.hpp"
#include "krisite/csg/polysoup.hpp"
#include "krisite/csg/postprocess.hpp"
#include "krisite/csg/query.hpp"
#include "krisite/csg/soup_boolean.hpp"
#include "krisite/csg/to_mesh.hpp"
#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/deform/mesh_deform.hpp"
#include "krisite/delaunay/delaunay3d.hpp"
#include "krisite/geom/convex_hull.hpp"
#include "krisite/geom/hybrid_point.hpp"
#include "krisite/geom/plane.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/geom/quantize.hpp"
#include "krisite/geom/widths.hpp"
#include "krisite/geom2d/geom2d.hpp"
#include "krisite/gpu/gpu_backend.hpp"
#include "krisite/gwn/mesh_gwn.hpp"
#include "krisite/gwn/point_cloud_gwn.hpp"
#include "krisite/gwn/solid_angle.hpp"
#include "krisite/io/mesh_io.hpp"
#include "krisite/linalg/sparse.hpp"
#include "krisite/mesh/self_intersect.hpp"
#include "krisite/mesh/topology.hpp"
#include "krisite/mesh/tri_mesh.hpp"
#include "krisite/par/thread_pool.hpp"
#include "krisite/param/uv_param.hpp"
#include "krisite/reconstruct/surface_reconstruct.hpp"
#include "krisite/remesh/dual_contouring_tet.hpp"
#include "krisite/remesh/remesh_simplify.hpp"
#include "krisite/remesh/tet_quality.hpp"
#include "krisite/repair/mesh_repair.hpp"
#include "krisite/sdf/exact_sdf_acd.hpp"
#include "krisite/spectral/spectral_geo.hpp"
#include "krisite/tda/homology.hpp"
#include "krisite/tda/persistent_homology.hpp"
#include "krisite/voronoi/voronoi3d.hpp"

namespace kri = krisite;

#endif  // KRISITE_KRISITE_HPP
