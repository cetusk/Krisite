"""Python ctypes binding unittest for Krisite C ABI."""
import math
import unittest
import krisite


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
    def test_boolean_and_queries(self):
        self.assertEqual(krisite.coord_bits(), 26)
        with make_box(0, 0, 0, 2, 2, 2) as a, make_box(1, 0.5, 0.5, 3, 1.5, 1.5) as b:
            with a.difference(b, merge_coplanar=True) as diff:
                self.assertTrue(diff.is_manifold())
                self.assertAlmostEqual(diff.volume(), 7.0, places=4)
                self.assertEqual(diff.shell_count(), 1)
                self.assertTrue(diff.contains((0.5, 1.0, 1.0)))
                self.assertFalse(diff.contains((1.5, 1.0, 1.0)))
                self.assertAlmostEqual(diff.gwn((0.5, 1.0, 1.0)), 1.0, places=3)
                self.assertAlmostEqual(diff.gwn((1.5, 1.0, 1.0)), 0.0, places=3)
                verts, tris = diff.to_lists()
                self.assertEqual(len(verts), diff.vertex_count)
                self.assertEqual(len(tris), diff.triangle_count)

            with a.clip_plane((0, 0, 1.0), (0, 0, 1.0), keep_positive=True, merge_coplanar=True) as top:
                self.assertTrue(top.is_manifold())
                self.assertAlmostEqual(top.volume(), 4.0, places=4)
                self.assertEqual(top.triangle_count, 12)


if __name__ == "__main__":
    unittest.main(verbosity=2)
