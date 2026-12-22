"""Python ctypes binding & CLI unittest for Krisite C ABI (Phase 0-13 / v0.5.2)."""
import math
import os
import tempfile
import unittest
from pathlib import Path

import krisite
from krisite.__main__ import main as cli_main


def make_box(x0, y0, z0, x1, y1, z1):
    verts = [
        (x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0),
        (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1),
    ]
    tris = [
        (0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7), (0, 1, 5), (0, 5, 4),
        (3, 7, 6), (3, 6, 2), (0, 4, 7), (0, 7, 3), (1, 2, 6), (1, 6, 5),
    ]
    return krisite.Mesh.from_lists(verts, tris)


class TestKrisitePython(unittest.TestCase):
    def test_version_and_boolean_queries(self):
        self.assertEqual(krisite.version(), "0.6.5")
        self.assertEqual(krisite.coord_bits(), 26)
        with make_box(0, 0, 0, 2, 2, 2) as a, make_box(1, 0.5, 0.5, 3, 1.5, 1.5) as b:
            # Fast localized auto path (merge_coplanar=False)
            with a.difference(b) as diff_fast:
                self.assertTrue(diff_fast.is_manifold())
                self.assertEqual(diff_fast.euler_characteristic(), 2)
                self.assertAlmostEqual(diff_fast.volume(), 7.0, places=4)

            # Coplanar merge path
            with a.difference(b, merge_coplanar=True) as diff:
                self.assertTrue(diff.is_manifold())
                self.assertAlmostEqual(diff.volume(), 7.0, places=4)
                self.assertEqual(diff.shell_count(), 1)
                self.assertTrue(diff.contains((0.5, 1.0, 1.0)))
                self.assertFalse(diff.contains((1.5, 1.0, 1.0)))
                self.assertAlmostEqual(diff.gwn((0.5, 1.0, 1.0)), 1.0, places=3)
                self.assertAlmostEqual(diff.gwn((1.5, 1.0, 1.0)), 0.0, places=3)
                sdfs = diff.sdf([(0.5, 1.0, 1.0), (1.5, 1.0, 1.0), (5.0, 1.0, 1.0)])
                self.assertLess(sdfs[0], -0.4)
                self.assertGreater(sdfs[1], 0.0)
                self.assertAlmostEqual(sdfs[2], math.sqrt(9.25), places=4)
                verts, tris = diff.to_lists()
                self.assertEqual(len(verts), diff.vertex_count)
                self.assertEqual(len(tris), diff.triangle_count)

            with a.clip_plane((0, 0, 1.0), (0, 0, 1.0), keep_positive=True, merge_coplanar=True) as top:
                self.assertTrue(top.is_manifold())
                self.assertAlmostEqual(top.volume(), 4.0, places=4)
                self.assertEqual(top.triangle_count, 12)

    def test_krs_codec_and_standard_io_roundtrip(self):
        with make_box(-1, -1, -1, 1, 1, 1) as box:
            krs = box.encode_krs(quant_bits=14)
            self.assertEqual(krs[:4], b"KRS\x00")
            with krisite.Mesh.decode_krs(krs) as dec:
                self.assertTrue(dec.is_manifold())
                self.assertEqual(dec.triangle_count, 12)
                self.assertAlmostEqual(dec.volume(), 8.0, places=2)

            with tempfile.TemporaryDirectory() as tmp:
                for ext in ("krs", "glb", "stl", "ply", "obj"):
                    path = Path(tmp) / f"box.{ext}"
                    box.save(path, quant_bits=14)
                    self.assertGreater(os.path.getsize(path), 0)
                    with krisite.Mesh.load(path) as loaded:
                        self.assertTrue(loaded.is_manifold(), f"failed manifold for .{ext}")
                        self.assertEqual(loaded.triangle_count, 12)
                        self.assertAlmostEqual(loaded.volume(), 8.0, places=2)

                # CLI smoke test (info + convert)
                krs_path = str(Path(tmp) / "box.krs")
                glb_path = str(Path(tmp) / "out.glb")
                self.assertEqual(cli_main(["info", krs_path]), 0)
                self.assertEqual(cli_main(["convert", krs_path, glb_path]), 0)
                self.assertGreater(os.path.getsize(glb_path), 0)

    def test_hull_repair_simplify_and_geodesics(self):
        pts = [
            (0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0),
            (0, 0, 2), (2, 0, 2), (2, 2, 2), (0, 2, 2),
            (1, 1, 1), (0.5, 1.2, 0.8),
        ]
        with krisite.convex_hull(pts) as hull:
            self.assertTrue(hull.is_manifold())
            self.assertEqual(hull.euler_characteristic(), 2)
            self.assertAlmostEqual(hull.volume(), 8.0, places=4)
            dists = hull.heat_geodesics(0)
            self.assertEqual(len(dists), hull.vertex_count)
            self.assertAlmostEqual(dists[0], 0.0, places=6)
            self.assertGreater(max(dists), 1.0)

        # Open box -> biharmonic hole fill -> watertight manifold
        verts = [
            (0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
            (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1),
        ]
        open_tris = [
            (0, 2, 1), (0, 3, 2), (0, 1, 5), (0, 5, 4), (3, 7, 6),
            (3, 6, 2), (0, 4, 7), (0, 7, 3), (1, 2, 6), (1, 6, 5),
        ]
        with krisite.Mesh.from_lists(verts, open_tris) as open_box:
            self.assertFalse(open_box.is_manifold())
            with open_box.fill_holes(fair_biharmonic=True) as sealed:
                self.assertTrue(sealed.is_manifold())
                self.assertEqual(sealed.euler_characteristic(), 2)

        # Certified QEM simplification on a boolean solid
        with make_box(0, 0, 0, 2, 2, 2) as a, make_box(1, 0, 0, 3, 2, 2) as b:
            with a.union(b) as u:
                with u.simplify(12, prevent_self_intersection=True) as simp:
                    self.assertTrue(simp.is_manifold())
                    self.assertLessEqual(simp.triangle_count, u.triangle_count)


    def test_phase14_16_universal_geometry(self):
        with make_box(0, 0, 0, 2, 2, 2) as a, make_box(2.5, 0, 0, 4.5, 2, 2) as b_sep:
            center, rad = a.bounding_sphere()
            self.assertAlmostEqual(rad, math.sqrt(3.0), places=4)
            obb = a.obb()
            self.assertAlmostEqual(obb["volume"], 8.0, places=3)

            gjk = krisite.gjk_epa(a, b_sep)
            self.assertFalse(gjk["intersecting"])
            self.assertAlmostEqual(gjk["distance"], 0.5, places=4)

            with krisite.minkowski_sum(a, b_sep) as ms:
                self.assertTrue(ms.is_manifold())
                self.assertAlmostEqual(ms.volume(), 64.0, places=2)

            with a.subdivide_loop(2) as sph_like:
                self.assertTrue(sph_like.is_manifold())
                self.assertEqual(sph_like.triangle_count, 192)
                evals = sph_like.laplace_eigenvalues(4)
                self.assertLess(evals[0], 1e-3)
                self.assertGreater(evals[1], 0.0)
                hks = sph_like.hks(0.5, 6)
                self.assertEqual(len(hks), sph_like.vertex_count)

                with sph_like.mcf_skeleton(4) as sk:
                    self.assertLess(sk.volume(), sph_like.volume())

                tet = sph_like.tetrahedralize(4)
                self.assertGreater(tet["tets"], 20)
                self.assertGreater(tet["total_volume"], 1.0)

                # ICP rigid pose recovery
                verts, _ = sph_like.to_lists()
                src = [(v[0] * 1.4, v[1] * 0.9, v[2] * 0.6) for v in verts]
                c1, s1 = math.cos(0.25), math.sin(0.25)
                dst = [(c1 * p[0] - s1 * p[1] + 0.5, s1 * p[0] + c1 * p[1] - 0.3, p[2] + 0.2) for p in src]
                icp = krisite.icp_rigid(src, dst)
                self.assertLess(icp["rms_error"], 1e-5)

        # Open box UV parameterization (LSCM / ARAP-UV)
        verts = [
            (0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
            (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1),
        ]
        open_tris = [
            (0, 2, 1), (0, 3, 2), (0, 1, 5), (0, 5, 4), (3, 7, 6),
            (3, 6, 2), (0, 4, 7), (0, 7, 3), (1, 2, 6), (1, 6, 5),
        ]
        with krisite.Mesh.from_lists(verts, open_tris) as open_box:
            uvs = open_box.parameterize_uv("tutte")
            self.assertEqual(len(uvs), 8)
            slim_uvs = open_box.parameterize_uv("slim")
            self.assertEqual(len(slim_uvs), 8)

        # Phase 19: Bevel/Fillet & Quality TetMesh
        with make_box(0, 0, 0, 2, 2, 2) as cube:
            with cube.bevel(radius=0.2, segments=3) as filleted:
                self.assertTrue(filleted.is_manifold())
                self.assertGreater(filleted.triangle_count, 60)
                self.assertLess(filleted.volume(), cube.volume())
            with cube.subdivide_loop(1) as sub:
                qt = sub.tetrahedralize_quality(grid_res=4, iterations=4)
                self.assertGreater(qt["tets"], 10)
                self.assertGreater(qt["mean_radius_ratio"], 0.0)

        # v0.6.4: assume_nsi fast CSG path & non-convex / variable-radius CAD fillet
        with make_box(0, 0, 0, 2, 2, 2) as ca, make_box(0.5, 0.5, 0.5, 2, 2, 2) as cb:
            with ca.difference(cb) as d0, ca.difference(cb, assume_nsi=True) as d1:
                self.assertTrue(d1.is_manifold())
                self.assertAlmostEqual(d0.volume(), d1.volume(), places=4)

        l_verts = [
            (1, -1, -1), (1, 1, -1), (1, 1, 0), (1, 0, 0), (1, 0, 1), (1, -1, 1),
            (-1, -1, -1), (-1, 1, -1), (-1, 1, 0), (-1, 0, 0), (-1, 0, 1), (-1, -1, 1),
        ]
        l_tris = [
            (0, 6, 7), (0, 7, 1), (1, 7, 8), (1, 8, 2), (2, 8, 9), (2, 9, 3),
            (3, 9, 10), (3, 10, 4), (4, 10, 11), (4, 11, 5), (5, 11, 6), (5, 6, 0),
            (0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 5),
            (6, 8, 7), (6, 9, 8), (6, 10, 9), (6, 11, 10),
        ]
        with krisite.Mesh.from_lists(l_verts, l_tris) as lbr:
            self.assertTrue(lbr.is_manifold())
            self.assertAlmostEqual(lbr.volume(), 6.0, places=4)
            with lbr.bevel(radius=0.14, segments=3) as lb_all:
                self.assertTrue(lb_all.is_manifold())
                self.assertEqual(lb_all.euler_characteristic(), 2)
            with lbr.bevel(radius=0.22, segments=4, bevel_convex=False, bevel_concave=True) as lb_ccv:
                self.assertTrue(lb_ccv.is_manifold())
                self.assertEqual(lb_ccv.euler_characteristic(), 2)
                self.assertGreater(lb_ccv.volume(), 6.0)
            with lbr.bevel(radius=0.08, radius_end=0.22, var_axis=(1, 0, 0), segments=3) as lb_var:
                self.assertTrue(lb_var.is_manifold())
                self.assertEqual(lb_var.euler_characteristic(), 2)

        # v0.6.5: Dedicated Point-Cloud Codec (KRPC / .krpc)
        pc_cols = [(i * 20 % 256, (i * 40) % 256, (255 - i * 15) % 256) for i in range(len(l_verts))]
        pc_norms = [(1.0, 0.0, 0.0) if i < 6 else (-1.0, 0.0, 0.0) for i in range(len(l_verts))]
        pc_ints = [0.1 * i for i in range(len(l_verts))]
        krpc = krisite.encode_point_cloud(
            l_verts, colors=pc_cols, normals=pc_norms, intensities=pc_ints,
            coord_bits=14, color_bits=8, normal_bits=10, preserve_order=True
        )
        self.assertTrue(krpc.startswith(b"KRPC"))
        dec_pc = krisite.decode_point_cloud(krpc)
        self.assertEqual(len(dec_pc["points"]), len(l_verts))
        self.assertEqual(dec_pc["colors"], pc_cols)
        self.assertEqual(len(dec_pc["normals"]), len(l_verts))
        self.assertEqual(len(dec_pc["intensities"]), len(l_verts))


if __name__ == "__main__":
    unittest.main(verbosity=2)
