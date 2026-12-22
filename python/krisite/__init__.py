"""Krisite — Python ctypes binding over the Krisite C ABI (libkrisite_c).

Zero external Python dependencies (uses standard library ctypes only).
Supports Exact Boolean CSG, Plane Clip, Exact Containment / GWN / SDF,
3D Exact Convex Hull, Biharmonic Hole Filling, Certified QEM Simplification,
DDG Heat Geodesics, KRS (.krs) Mesh Compression Codec, and OBJ/STL/PLY/GLB I/O.
"""

from __future__ import annotations

import ctypes
import os
import sys
from pathlib import Path
from typing import Iterable, List, Optional, Sequence, Tuple, Union

__version__ = "0.6.5"

OP_UNION = 0
OP_INTERSECTION = 1
OP_DIFFERENCE = 2


class BoolOptions(ctypes.Structure):
    _fields_ = [
        ("threads", ctypes.c_int),
        ("use_gpu", ctypes.c_int),
        ("merge_coplanar", ctypes.c_int),
    ]


def _default_lib_name() -> str:
    if sys.platform == "win32":
        return "krisite_c.dll"
    if sys.platform == "darwin":
        return "libkrisite_c.dylib"
    return "libkrisite_c.so"


def _load_library() -> ctypes.CDLL:
    candidates: List[str] = []
    env_path = os.environ.get("KRISITE_C_LIB")
    if env_path:
        candidates.append(env_path)

    lib_name = _default_lib_name()
    pkg_dir = Path(__file__).resolve().parent
    # 1. Bundled inside wheel (krisite/_lib/libkrisite_c.*)
    candidates.append(str(pkg_dir / "_lib" / lib_name))
    candidates.append(str(pkg_dir / lib_name))

    # 2. Local CMake build directories inside a source checkout
    repo_root = pkg_dir.parent.parent
    for sub in ("build", "build-rel", "build-c-api", "build/Release", "build/Debug"):
        p = repo_root / sub / lib_name
        if p.exists():
            candidates.append(str(p))

    # 3. System dynamic loader paths
    candidates.append(lib_name)

    last_err: Optional[Exception] = None
    for path in candidates:
        if os.path.isabs(path) and not os.path.exists(path):
            continue
        try:
            lib = ctypes.CDLL(path)
            _configure_signatures(lib)
            return lib
        except OSError as exc:
            last_err = exc
    raise RuntimeError(
        f"Failed to load Krisite C ABI library ({lib_name}). "
        f"Build with -DKRISITE_BUILD_C_API=ON or set KRISITE_C_LIB. Last error: {last_err}"
    )


def _configure_signatures(lib: ctypes.CDLL) -> None:
    c_void_p = ctypes.c_void_p
    c_char_p = ctypes.c_char_p
    c_int = ctypes.c_int
    c_int64 = ctypes.c_int64
    c_uint8_p = ctypes.POINTER(ctypes.c_uint8)
    c_uint32 = ctypes.c_uint32
    c_uint32_p = ctypes.POINTER(ctypes.c_uint32)
    c_double = ctypes.c_double
    c_double_p = ctypes.POINTER(ctypes.c_double)
    c_size_t = ctypes.c_size_t

    lib.krisite_version.argtypes = []
    lib.krisite_version.restype = c_char_p
    lib.krisite_coord_bits.argtypes = []
    lib.krisite_coord_bits.restype = c_int
    lib.krisite_gpu_available.argtypes = []
    lib.krisite_gpu_available.restype = c_int
    lib.krisite_last_error.argtypes = []
    lib.krisite_last_error.restype = c_char_p
    lib.krisite_free_bytes.argtypes = [c_uint8_p]
    lib.krisite_free_bytes.restype = None

    lib.krisite_mesh_create_double.argtypes = [c_double_p, c_size_t, c_uint32_p, c_size_t]
    lib.krisite_mesh_create_double.restype = c_void_p
    lib.krisite_mesh_destroy.argtypes = [c_void_p]
    lib.krisite_mesh_destroy.restype = None

    lib.krisite_mesh_vertex_count.argtypes = [c_void_p]
    lib.krisite_mesh_vertex_count.restype = c_size_t
    lib.krisite_mesh_triangle_count.argtypes = [c_void_p]
    lib.krisite_mesh_triangle_count.restype = c_size_t

    lib.krisite_mesh_copy_vertices_double.argtypes = [c_void_p, c_double_p, c_size_t]
    lib.krisite_mesh_copy_vertices_double.restype = c_int
    lib.krisite_mesh_copy_triangles.argtypes = [c_void_p, c_uint32_p, c_size_t]
    lib.krisite_mesh_copy_triangles.restype = c_int

    lib.krisite_mesh_is_manifold.argtypes = [c_void_p]
    lib.krisite_mesh_is_manifold.restype = c_int
    lib.krisite_mesh_euler_characteristic.argtypes = [c_void_p]
    lib.krisite_mesh_euler_characteristic.restype = c_int64
    lib.krisite_mesh_signed_volume.argtypes = [c_void_p]
    lib.krisite_mesh_signed_volume.restype = c_double
    lib.krisite_mesh_shell_count.argtypes = [c_void_p]
    lib.krisite_mesh_shell_count.restype = c_size_t

    lib.krisite_mesh_contains_point.argtypes = [c_void_p, c_double, c_double, c_double, c_int]
    lib.krisite_mesh_contains_point.restype = c_int
    lib.krisite_mesh_winding_number.argtypes = [c_void_p, c_double, c_double, c_double]
    lib.krisite_mesh_winding_number.restype = c_int
    lib.krisite_mesh_gwn.argtypes = [c_void_p, c_double, c_double, c_double, c_double]
    lib.krisite_mesh_gwn.restype = c_double

    lib.krisite_boolean.argtypes = [c_void_p, c_void_p, c_int, ctypes.POINTER(BoolOptions)]
    lib.krisite_boolean.restype = c_void_p
    lib.krisite_boolean_ex.argtypes = [
        c_void_p,
        c_void_p,
        c_int,
        ctypes.POINTER(BoolOptions),
        c_int,
        c_int,
    ]
    lib.krisite_boolean_ex.restype = c_void_p
    lib.krisite_clip_plane.argtypes = [
        c_void_p,
        c_double,
        c_double,
        c_double,
        c_double,
        c_double,
        c_double,
        c_int,
        c_int,
    ]
    lib.krisite_clip_plane.restype = c_void_p

    # Phase 13: I/O & KRS codec
    lib.krisite_mesh_load_file.argtypes = [c_char_p]
    lib.krisite_mesh_load_file.restype = c_void_p
    lib.krisite_mesh_load_bytes.argtypes = [c_uint8_p, c_size_t, c_char_p]
    lib.krisite_mesh_load_bytes.restype = c_void_p
    lib.krisite_mesh_save_file.argtypes = [c_void_p, c_char_p, c_int]
    lib.krisite_mesh_save_file.restype = c_int
    lib.krisite_mesh_encode_krs.argtypes = [
        c_void_p,
        c_int,
        ctypes.POINTER(c_uint8_p),
        ctypes.POINTER(c_size_t),
    ]
    lib.krisite_mesh_encode_krs.restype = c_int
    lib.krisite_mesh_decode_krs.argtypes = [c_uint8_p, c_size_t]
    lib.krisite_mesh_decode_krs.restype = c_void_p

    # Phase 9-12: Convex hull, repair, QEM, Exact SDF, Heat Geodesics
    lib.krisite_convex_hull_3d.argtypes = [c_double_p, c_size_t]
    lib.krisite_convex_hull_3d.restype = c_void_p
    lib.krisite_mesh_fill_holes.argtypes = [c_void_p, c_int]
    lib.krisite_mesh_fill_holes.restype = c_void_p
    lib.krisite_mesh_simplify_qem.argtypes = [c_void_p, c_size_t, c_int]
    lib.krisite_mesh_simplify_qem.restype = c_void_p
    lib.krisite_mesh_sdf_eval.argtypes = [c_void_p, c_double_p, c_size_t, c_double_p, c_int]
    lib.krisite_mesh_sdf_eval.restype = c_int
    lib.krisite_mesh_heat_geodesics.argtypes = [c_void_p, c_uint32, c_double_p, c_size_t]
    lib.krisite_mesh_heat_geodesics.restype = c_int

    # Phase 14-16: Bounding/GJK-EPA/Minkowski, UV, Spectral/HKS, Subdiv, MCF, ICP & TetMesh
    lib.krisite_mesh_bounding_sphere.argtypes = [c_void_p, c_double_p, c_double_p]
    lib.krisite_mesh_bounding_sphere.restype = c_int
    lib.krisite_mesh_obb.argtypes = [c_void_p, c_double_p, c_double_p, c_double_p]
    lib.krisite_mesh_obb.restype = c_int
    lib.krisite_gjk_epa.argtypes = [
        c_void_p, c_void_p, ctypes.POINTER(c_int), c_double_p, c_double_p, c_double_p, c_double_p
    ]
    lib.krisite_gjk_epa.restype = c_int
    lib.krisite_minkowski_sum.argtypes = [c_void_p, c_void_p]
    lib.krisite_minkowski_sum.restype = c_void_p
    lib.krisite_mesh_parameterize_uv.argtypes = [c_void_p, c_int, c_double_p, c_size_t]
    lib.krisite_mesh_parameterize_uv.restype = c_int
    lib.krisite_mesh_laplace_eigenvalues.argtypes = [c_void_p, c_size_t, c_double_p]
    lib.krisite_mesh_laplace_eigenvalues.restype = c_int
    lib.krisite_mesh_hks.argtypes = [c_void_p, c_size_t, c_double, c_double_p, c_size_t]
    lib.krisite_mesh_hks.restype = c_int
    lib.krisite_mesh_subdivide_loop.argtypes = [c_void_p, c_int]
    lib.krisite_mesh_subdivide_loop.restype = c_void_p
    lib.krisite_mesh_mcf_skeleton.argtypes = [c_void_p, c_int]
    lib.krisite_mesh_mcf_skeleton.restype = c_void_p
    lib.krisite_icp_rigid.argtypes = [
        c_double_p, c_size_t, c_double_p, c_size_t, c_double_p, c_double_p, c_double_p
    ]
    lib.krisite_icp_rigid.restype = c_int
    lib.krisite_mesh_tetrahedralize.argtypes = [
        c_void_p, c_int, ctypes.POINTER(c_size_t), ctypes.POINTER(c_size_t), c_double_p
    ]
    lib.krisite_mesh_tetrahedralize.restype = c_int
    lib.krisite_mesh_tetrahedralize_quality.argtypes = [
        c_void_p, c_int, c_int, ctypes.POINTER(c_size_t), ctypes.POINTER(c_size_t),
        c_double_p, c_double_p, c_double_p, ctypes.POINTER(c_size_t),
    ]
    lib.krisite_mesh_tetrahedralize_quality.restype = c_int
    lib.krisite_mesh_bevel.argtypes = [c_void_p, c_double, c_int, c_double, c_int]
    lib.krisite_mesh_bevel.restype = c_void_p
    lib.krisite_mesh_bevel_ex.argtypes = [
        c_void_p,
        c_double,
        c_double,
        c_int,
        c_double,
        c_double,
        c_double,
        c_int,
        c_double,
        c_int,
        c_int,
        c_int,
        c_int,
    ]
    lib.krisite_mesh_bevel_ex.restype = c_void_p

    # v0.6.5: Dedicated Point-Cloud Codec (KRPC / .krpc)
    c_float_p = ctypes.POINTER(ctypes.c_float)
    lib.krisite_point_cloud_encode_krpc.argtypes = [
        c_double_p,
        c_size_t,
        c_uint8_p,
        c_double_p,
        c_float_p,
        c_int,
        c_int,
        c_int,
        c_int,
        c_int,
        ctypes.POINTER(c_uint8_p),
        ctypes.POINTER(c_size_t),
    ]
    lib.krisite_point_cloud_encode_krpc.restype = c_int
    lib.krisite_point_cloud_decode_krpc_info.argtypes = [
        c_uint8_p,
        c_size_t,
        ctypes.POINTER(c_size_t),
        ctypes.POINTER(c_int),
        ctypes.POINTER(c_int),
        ctypes.POINTER(c_int),
        ctypes.POINTER(c_int),
    ]
    lib.krisite_point_cloud_decode_krpc_info.restype = c_int
    lib.krisite_point_cloud_decode_krpc.argtypes = [
        c_uint8_p,
        c_size_t,
        c_double_p,
        c_uint8_p,
        c_double_p,
        c_float_p,
        c_size_t,
    ]
    lib.krisite_point_cloud_decode_krpc.restype = c_int


_LIB: Optional[ctypes.CDLL] = None


def _lib() -> ctypes.CDLL:
    global _LIB
    if _LIB is None:
        _LIB = _load_library()
    return _LIB


def _last_error() -> str:
    return _lib().krisite_last_error().decode("utf-8", errors="replace")


def version() -> str:
    return _lib().krisite_version().decode("utf-8")


def coord_bits() -> int:
    return int(_lib().krisite_coord_bits())


def gpu_available() -> bool:
    return bool(_lib().krisite_gpu_available())


def convex_hull(points: Sequence[Sequence[float]]) -> "Mesh":
    """Compute the exact 3D convex hull (Quickhull) of a point cloud."""
    n = len(points)
    p_flat = (ctypes.c_double * (3 * n))()
    for i, p in enumerate(points):
        p_flat[3 * i + 0] = float(p[0])
        p_flat[3 * i + 1] = float(p[1])
        p_flat[3 * i + 2] = float(p[2])
    return Mesh(_lib().krisite_convex_hull_3d(p_flat, n))


def gjk_epa(mesh_a: "Mesh", mesh_b: "Mesh") -> dict:
    """Compute GJK shortest distance or EPA penetration depth between two convex meshes."""
    inter = ctypes.c_int(0)
    dist = ctypes.c_double(0.0)
    norm = (ctypes.c_double * 3)()
    ca = (ctypes.c_double * 3)()
    cb = (ctypes.c_double * 3)()
    ok = _lib().krisite_gjk_epa(
        mesh_a._handle, mesh_b._handle, ctypes.byref(inter), ctypes.byref(dist), norm, ca, cb
    )
    if not ok:
        raise RuntimeError(f"Krisite GJK/EPA failed: {_last_error()}")
    is_hit = bool(inter.value)
    return {
        "intersecting": is_hit,
        "distance": 0.0 if is_hit else float(dist.value),
        "penetration_depth": float(dist.value) if is_hit else 0.0,
        "normal": (float(norm[0]), float(norm[1]), float(norm[2])),
        "closest_a": (float(ca[0]), float(ca[1]), float(ca[2])),
        "closest_b": (float(cb[0]), float(cb[1]), float(cb[2])),
    }


def minkowski_sum(mesh_a: "Mesh", mesh_b: "Mesh") -> "Mesh":
    """Compute the exact convex Minkowski sum A (+) B (guaranteed MF=1 / chi=2)."""
    return Mesh(_lib().krisite_minkowski_sum(mesh_a._handle, mesh_b._handle))


def icp_rigid(
    source_points: Sequence[Sequence[float]], target_points: Sequence[Sequence[float]]
) -> dict:
    """PCA-initialized Kabsch rigid ICP registration (source -> target)."""
    ns = len(source_points)
    nt = len(target_points)
    s_flat = (ctypes.c_double * (3 * ns))()
    for i, p in enumerate(source_points):
        s_flat[3 * i + 0], s_flat[3 * i + 1], s_flat[3 * i + 2] = float(p[0]), float(p[1]), float(p[2])
    t_flat = (ctypes.c_double * (3 * nt))()
    for i, p in enumerate(target_points):
        t_flat[3 * i + 0], t_flat[3 * i + 1], t_flat[3 * i + 2] = float(p[0]), float(p[1]), float(p[2])
    rot = (ctypes.c_double * 9)()
    trans = (ctypes.c_double * 3)()
    rms = ctypes.c_double(0.0)
    ok = _lib().krisite_icp_rigid(s_flat, ns, t_flat, nt, rot, trans, ctypes.byref(rms))
    if not ok:
        raise RuntimeError(f"Krisite ICP failed: {_last_error()}")
    return {
        "rotation": [
            (float(rot[0]), float(rot[1]), float(rot[2])),
            (float(rot[3]), float(rot[4]), float(rot[5])),
            (float(rot[6]), float(rot[7]), float(rot[8])),
        ],
        "translation": (float(trans[0]), float(trans[1]), float(trans[2])),
        "rms_error": float(rms.value),
    }


class Mesh:
    """RAII wrapper around krisite_mesh_t*."""

    def __init__(self, handle: int) -> None:
        if not handle:
            raise RuntimeError(f"Krisite operation failed: {_last_error()}")
        self._handle: Optional[int] = handle

    @classmethod
    def from_lists(
        cls,
        vertices: Sequence[Sequence[float]],
        triangles: Sequence[Sequence[int]],
    ) -> "Mesh":
        nv = len(vertices)
        nt = len(triangles)
        v_flat = (ctypes.c_double * (3 * nv))()
        for i, v in enumerate(vertices):
            v_flat[3 * i + 0] = float(v[0])
            v_flat[3 * i + 1] = float(v[1])
            v_flat[3 * i + 2] = float(v[2])
        t_flat = (ctypes.c_uint32 * (3 * nt))()
        for i, t in enumerate(triangles):
            t_flat[3 * i + 0] = int(t[0])
            t_flat[3 * i + 1] = int(t[1])
            t_flat[3 * i + 2] = int(t[2])
        handle = _lib().krisite_mesh_create_double(v_flat, nv, t_flat, nt)
        return cls(handle)

    @classmethod
    def load(cls, path: Union[str, os.PathLike[str]]) -> "Mesh":
        """Load a mesh from .krs, .glb, .stl, .ply (incl. Stanford big-endian), or .obj."""
        p_bytes = os.fsencode(path)
        return cls(_lib().krisite_mesh_load_file(p_bytes))

    @classmethod
    def from_bytes(cls, data: Union[bytes, bytearray, memoryview], filename_hint: str = "") -> "Mesh":
        raw = bytes(data)
        buf = (ctypes.c_uint8 * len(raw)).from_buffer_copy(raw)
        return cls(_lib().krisite_mesh_load_bytes(buf, len(raw), filename_hint.encode("utf-8")))

    @classmethod
    def decode_krs(cls, data: Union[bytes, bytearray, memoryview]) -> "Mesh":
        """Decode a Krisite KRS (.krs) compressed mesh byte stream."""
        raw = bytes(data)
        buf = (ctypes.c_uint8 * len(raw)).from_buffer_copy(raw)
        return cls(_lib().krisite_mesh_decode_krs(buf, len(raw)))

    def close(self) -> None:
        if self._handle:
            _lib().krisite_mesh_destroy(self._handle)
            self._handle = None

    def __del__(self) -> None:
        self.close()

    def __enter__(self) -> "Mesh":
        return self

    def __exit__(self, *args: object) -> None:
        self.close()

    @property
    def vertex_count(self) -> int:
        return int(_lib().krisite_mesh_vertex_count(self._handle))

    @property
    def triangle_count(self) -> int:
        return int(_lib().krisite_mesh_triangle_count(self._handle))

    def to_lists(self) -> Tuple[List[Tuple[float, float, float]], List[Tuple[int, int, int]]]:
        nv = self.vertex_count
        nt = self.triangle_count
        v_buf = (ctypes.c_double * (3 * nv))()
        t_buf = (ctypes.c_uint32 * (3 * nt))()
        if nv > 0 and not _lib().krisite_mesh_copy_vertices_double(self._handle, v_buf, nv):
            raise RuntimeError(_last_error())
        if nt > 0 and not _lib().krisite_mesh_copy_triangles(self._handle, t_buf, nt):
            raise RuntimeError(_last_error())
        verts = [(v_buf[3 * i], v_buf[3 * i + 1], v_buf[3 * i + 2]) for i in range(nv)]
        tris = [(t_buf[3 * i], t_buf[3 * i + 1], t_buf[3 * i + 2]) for i in range(nt)]
        return verts, tris

    def save(self, path: Union[str, os.PathLike[str]], quant_bits: int = 14) -> None:
        """Save mesh by extension (.krs / .glb / .stl / .ply / .obj)."""
        ok = _lib().krisite_mesh_save_file(self._handle, os.fsencode(path), int(quant_bits))
        if not ok:
            raise RuntimeError(f"Krisite save failed: {_last_error()}")

    def encode_krs(self, quant_bits: int = 14) -> bytes:
        """Compress mesh into KRS (.krs) binary format (Edgebreaker + Parallelogram + rANS)."""
        out_ptr = ctypes.POINTER(ctypes.c_uint8)()
        out_size = ctypes.c_size_t(0)
        ok = _lib().krisite_mesh_encode_krs(
            self._handle, int(quant_bits), ctypes.byref(out_ptr), ctypes.byref(out_size)
        )
        if not ok:
            raise RuntimeError(f"Krisite KRS encode failed: {_last_error()}")
        try:
            return ctypes.string_at(out_ptr, out_size.value)
        finally:
            _lib().krisite_free_bytes(out_ptr)

    def is_manifold(self) -> bool:
        return bool(_lib().krisite_mesh_is_manifold(self._handle))

    def euler_characteristic(self) -> int:
        return int(_lib().krisite_mesh_euler_characteristic(self._handle))

    def volume(self) -> float:
        return float(_lib().krisite_mesh_signed_volume(self._handle))

    def shell_count(self) -> int:
        return int(_lib().krisite_mesh_shell_count(self._handle))

    def contains(self, pt: Iterable[float], include_boundary: bool = True) -> bool:
        x, y, z = (float(c) for c in pt)
        return bool(_lib().krisite_mesh_contains_point(self._handle, x, y, z, int(include_boundary)))

    def winding_number(self, pt: Iterable[float]) -> int:
        x, y, z = (float(c) for c in pt)
        return int(_lib().krisite_mesh_winding_number(self._handle, x, y, z))

    def gwn(self, pt: Iterable[float], beta: float = 2.0) -> float:
        x, y, z = (float(c) for c in pt)
        return float(_lib().krisite_mesh_gwn(self._handle, x, y, z, float(beta)))

    def sdf(self, points: Sequence[Sequence[float]], threads: int = 1) -> List[float]:
        """Evaluate Exact Signed Distance Field at query points (negative inside, positive outside)."""
        n = len(points)
        if n == 0:
            return []
        q_flat = (ctypes.c_double * (3 * n))()
        for i, p in enumerate(points):
            q_flat[3 * i + 0] = float(p[0])
            q_flat[3 * i + 1] = float(p[1])
            q_flat[3 * i + 2] = float(p[2])
        out = (ctypes.c_double * n)()
        ok = _lib().krisite_mesh_sdf_eval(self._handle, q_flat, n, out, int(threads))
        if not ok:
            raise RuntimeError(f"Krisite SDF eval failed: {_last_error()}")
        return [float(out[i]) for i in range(n)]

    def heat_geodesics_into(self, source_vertex: int, out_buf) -> None:
        """Write DDG Heat Method geodesic distances directly into a ctypes/NumPy float64 buffer."""
        nv = self.vertex_count
        ptr = (
            out_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
            if hasattr(out_buf, "ctypes")
            else out_buf
        )
        ok = _lib().krisite_mesh_heat_geodesics(self._handle, int(source_vertex), ptr, nv)
        if not ok:
            raise RuntimeError(f"Krisite Heat Geodesics failed: {_last_error()}")

    def heat_geodesics(self, source_vertex: int) -> List[float]:
        """Compute DDG Heat Method geodesic distances from source_vertex to all vertices."""
        nv = self.vertex_count
        out = (ctypes.c_double * nv)()
        ok = _lib().krisite_mesh_heat_geodesics(self._handle, int(source_vertex), out, nv)
        if not ok:
            raise RuntimeError(f"Krisite Heat Geodesics failed: {_last_error()}")
        return list(out)

    def fill_holes(self, fair_biharmonic: bool = True) -> "Mesh":
        """Fill open boundary holes with optional C1 biharmonic fairing."""
        return Mesh(_lib().krisite_mesh_fill_holes(self._handle, int(fair_biharmonic)))

    def simplify(self, target_triangles: int, prevent_self_intersection: bool = True) -> "Mesh":
        """Certified QEM simplification with optional local 3D non-self-intersection guard."""
        return Mesh(
            _lib().krisite_mesh_simplify_qem(
                self._handle, int(target_triangles), int(prevent_self_intersection)
            )
        )

    def bounding_sphere(self) -> Tuple[Tuple[float, float, float], float]:
        """Welzl exact minimum enclosing sphere: returns ((cx, cy, cz), radius)."""
        c = (ctypes.c_double * 3)()
        r = ctypes.c_double(0.0)
        if not _lib().krisite_mesh_bounding_sphere(self._handle, c, ctypes.byref(r)):
            raise RuntimeError(_last_error())
        return (float(c[0]), float(c[1]), float(c[2])), float(r.value)

    def obb(self) -> dict:
        """Minimum-volume Oriented Bounding Box via exact 3D convex hull + 2D calipers."""
        c = (ctypes.c_double * 3)()
        ax = (ctypes.c_double * 9)()
        he = (ctypes.c_double * 3)()
        if not _lib().krisite_mesh_obb(self._handle, c, ax, he):
            raise RuntimeError(_last_error())
        return {
            "center": (float(c[0]), float(c[1]), float(c[2])),
            "axes": [
                (float(ax[0]), float(ax[1]), float(ax[2])),
                (float(ax[3]), float(ax[4]), float(ax[5])),
                (float(ax[6]), float(ax[7]), float(ax[8])),
            ],
            "half_extents": (float(he[0]), float(he[1]), float(he[2])),
            "volume": float(8.0 * he[0] * he[1] * he[2]),
        }

    def parameterize_uv(self, method: str = "slim") -> List[Tuple[float, float]]:
        """UV parameterization for disk-topology mesh ('tutte', 'lscm', 'arap', or 'slim')."""
        m_map = {"tutte": 0, "lscm": 1, "arap": 2, "slim": 3}
        mid = m_map.get(method.lower(), 3)
        nv = self.vertex_count
        buf = (ctypes.c_double * (2 * nv))()
        if not _lib().krisite_mesh_parameterize_uv(self._handle, mid, buf, nv):
            raise RuntimeError(_last_error())
        return [(float(buf[2 * i]), float(buf[2 * i + 1])) for i in range(nv)]

    def laplace_eigenvalues(self, num_modes: int = 8) -> List[float]:
        """Smallest Laplace-Beltrami eigenvalues (0 <= lambda_0 <= ...)."""
        buf = (ctypes.c_double * int(num_modes))()
        if not _lib().krisite_mesh_laplace_eigenvalues(self._handle, int(num_modes), buf):
            raise RuntimeError(_last_error())
        return [float(buf[i]) for i in range(int(num_modes))]

    def hks(self, time_t: float = 0.5, num_modes: int = 9) -> List[float]:
        """Heat Kernel Signature HKS(v, time_t) across all vertices."""
        nv = self.vertex_count
        buf = (ctypes.c_double * nv)()
        if not _lib().krisite_mesh_hks(self._handle, int(num_modes), float(time_t), buf, nv):
            raise RuntimeError(_last_error())
        return [float(buf[i]) for i in range(nv)]

    def subdivide_loop(self, levels: int = 1) -> "Mesh":
        """Loop C2/C1 triangle subdivision surface."""
        return Mesh(_lib().krisite_mesh_subdivide_loop(self._handle, int(levels)))

    def mcf_skeleton(self, iterations: int = 8) -> "Mesh":
        """Conformalized Mean Curvature Flow skeleton contraction."""
        return Mesh(_lib().krisite_mesh_mcf_skeleton(self._handle, int(iterations)))

    def tetrahedralize(self, grid_res: int = 6) -> dict:
        """Volumetric 3D tetrahedralization of a closed surface mesh."""
        nv = ctypes.c_size_t(0)
        nt = ctypes.c_size_t(0)
        vol = ctypes.c_double(0.0)
        if not _lib().krisite_mesh_tetrahedralize(
            self._handle, int(grid_res), ctypes.byref(nv), ctypes.byref(nt), ctypes.byref(vol)
        ):
            raise RuntimeError(_last_error())
        return {"vertices": int(nv.value), "tets": int(nt.value), "total_volume": float(vol.value)}

    def tetrahedralize_quality(self, grid_res: int = 6, iterations: int = 8) -> dict:
        """Quality-optimized 3D tetrahedralization (2-3/3-2 flips + ODT smoothing)."""
        nv = ctypes.c_size_t(0)
        nt = ctypes.c_size_t(0)
        vol = ctypes.c_double(0.0)
        min_dih = ctypes.c_double(0.0)
        mean_rr = ctypes.c_double(0.0)
        slivers = ctypes.c_size_t(0)
        if not _lib().krisite_mesh_tetrahedralize_quality(
            self._handle,
            int(grid_res),
            int(iterations),
            ctypes.byref(nv),
            ctypes.byref(nt),
            ctypes.byref(vol),
            ctypes.byref(min_dih),
            ctypes.byref(mean_rr),
            ctypes.byref(slivers),
        ):
            raise RuntimeError(_last_error())
        return {
            "vertices": int(nv.value),
            "tets": int(nt.value),
            "total_volume": float(vol.value),
            "min_dihedral_deg": float(min_dih.value),
            "mean_radius_ratio": float(mean_rr.value),
            "sliver_count": int(slivers.value),
        }

    def bevel(
        self,
        radius: float = 0.15,
        segments: int = 3,
        sharp_angle_deg: float = 30.0,
        round_corners: bool = True,
        *,
        radius_end: Optional[float] = None,
        var_axis: Sequence[float] = (0.0, 0.0, 1.0),
        bevel_convex: bool = True,
        bevel_concave: bool = True,
        mode: str = "auto",
    ) -> "Mesh":
        """Polyhedral edge chamfer bevel (segments=1) or rolling-ball fillet (segments>=2).

        Supports convex & non-convex closed polyhedra (L-brackets, U-channels, genus>=1 frames),
        selective convex/concave edge filtering, and linear variable-radius fillets (radius_end).
        """
        mode_map = {"auto": 0, "convex": 1, "general": 2}
        if mode not in mode_map:
            raise ValueError(f"mode must be one of {tuple(mode_map)}, got {mode!r}")
        ax, ay, az = (float(c) for c in var_axis)
        var_flag = 1 if radius_end is not None else 0
        r_end = float(radius_end) if radius_end is not None else float(radius)
        return Mesh(
            _lib().krisite_mesh_bevel_ex(
                self._handle,
                float(radius),
                r_end,
                var_flag,
                ax,
                ay,
                az,
                int(segments),
                float(sharp_angle_deg),
                1 if round_corners else 0,
                1 if bevel_convex else 0,
                1 if bevel_concave else 0,
                mode_map[mode],
            )
        )

    def _bool(
        self,
        other: "Mesh",
        op: int,
        threads: int = 0,
        use_gpu: bool = False,
        merge_coplanar: bool = False,
        assume_nsi: bool = False,
        assume_nsi_a: Optional[bool] = None,
        assume_nsi_b: Optional[bool] = None,
    ) -> "Mesh":
        opt = BoolOptions(int(threads), int(use_gpu), int(merge_coplanar))
        nsi_a = bool(assume_nsi if assume_nsi_a is None else assume_nsi_a)
        nsi_b = bool(assume_nsi if assume_nsi_b is None else assume_nsi_b)
        if nsi_a or nsi_b:
            handle = _lib().krisite_boolean_ex(
                self._handle, other._handle, op, ctypes.byref(opt), int(nsi_a), int(nsi_b)
            )
        else:
            handle = _lib().krisite_boolean(self._handle, other._handle, op, ctypes.byref(opt))
        return Mesh(handle)

    def union(self, other: "Mesh", **kwargs: object) -> "Mesh":
        return self._bool(other, OP_UNION, **kwargs)  # type: ignore[arg-type]

    def intersection(self, other: "Mesh", **kwargs: object) -> "Mesh":
        return self._bool(other, OP_INTERSECTION, **kwargs)  # type: ignore[arg-type]

    def difference(self, other: "Mesh", **kwargs: object) -> "Mesh":
        return self._bool(other, OP_DIFFERENCE, **kwargs)  # type: ignore[arg-type]

    def clip_plane(
        self,
        point: Iterable[float],
        normal: Iterable[float],
        keep_positive: bool = True,
        merge_coplanar: bool = False,
    ) -> "Mesh":
        px, py, pz = (float(c) for c in point)
        nx, ny, nz = (float(c) for c in normal)
        handle = _lib().krisite_clip_plane(
            self._handle, px, py, pz, nx, ny, nz, int(keep_positive), int(merge_coplanar)
        )
        return Mesh(handle)




def _as_c_double_xyz(seq: object) -> Tuple[ctypes.POINTER(ctypes.c_double), int, object]:
    """Accept either a C-contiguous NumPy float64 (N, 3) array (zero-copy!) or a Python sequence."""
    if hasattr(seq, "__array_interface__") and getattr(seq, "ndim", 0) == 2 and seq.shape[1] == 3:
        arr = seq
        if arr.dtype != "float64" or not arr.flags["C_CONTIGUOUS"]:
            import numpy as np  # type: ignore[import-not-found]
            arr = np.ascontiguousarray(arr, dtype=np.float64)
        ptr = arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        return ptr, int(arr.shape[0]), arr
    pts = list(seq)  # type: ignore[arg-type]
    n = len(pts)
    flat = (ctypes.c_double * (3 * n))()
    for i, (x, y, z) in enumerate(pts):
        flat[3 * i] = float(x)
        flat[3 * i + 1] = float(y)
        flat[3 * i + 2] = float(z)
    return ctypes.cast(flat, ctypes.POINTER(ctypes.c_double)), n, flat


def _as_c_uint8_rgb(seq: object, expected_n: int) -> Tuple[ctypes.POINTER(ctypes.c_uint8), object]:
    if hasattr(seq, "__array_interface__") and getattr(seq, "ndim", 0) == 2 and seq.shape[1] == 3:
        arr = seq
        if arr.dtype != "uint8" or not arr.flags["C_CONTIGUOUS"]:
            import numpy as np  # type: ignore[import-not-found]
            arr = np.ascontiguousarray(arr, dtype=np.uint8)
        if int(arr.shape[0]) != expected_n:
            raise ValueError("colors length must match points length")
        return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), arr
    cols = list(seq)  # type: ignore[arg-type]
    if len(cols) != expected_n:
        raise ValueError("colors length must match points length")
    flat = (ctypes.c_uint8 * (3 * expected_n))()
    for i, (r, g, b) in enumerate(cols):
        flat[3 * i] = int(r)
        flat[3 * i + 1] = int(g)
        flat[3 * i + 2] = int(b)
    return ctypes.cast(flat, ctypes.POINTER(ctypes.c_uint8)), flat


def _as_c_float_1d(seq: object, expected_n: int) -> Tuple[ctypes.POINTER(ctypes.c_float), object]:
    if hasattr(seq, "__array_interface__") and getattr(seq, "ndim", 0) == 1:
        arr = seq
        if arr.dtype != "float32" or not arr.flags["C_CONTIGUOUS"]:
            import numpy as np  # type: ignore[import-not-found]
            arr = np.ascontiguousarray(arr, dtype=np.float32)
        if int(arr.shape[0]) != expected_n:
            raise ValueError("intensities length must match points length")
        return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_float)), arr
    vals = list(seq)  # type: ignore[arg-type]
    if len(vals) != expected_n:
        raise ValueError("intensities length must match points length")
    flat = (ctypes.c_float * expected_n)(*(float(v) for v in vals))
    return ctypes.cast(flat, ctypes.POINTER(ctypes.c_float)), flat


def encode_point_cloud(
    points: object,
    *,
    colors: Optional[object] = None,
    normals: Optional[object] = None,
    intensities: Optional[object] = None,
    coord_bits: int = 14,
    color_bits: int = 8,
    normal_bits: int = 10,
    intensity_bits: int = 8,
    preserve_order: bool = False,
) -> bytes:
    """Encode a 3D point cloud (with optional RGB8 colors, normals, and intensities) to .krpc bytes."""
    p_ptr, n, _keep_p = _as_c_double_xyz(points)
    if n == 0:
        raise ValueError("points must be non-empty")
    c_ptr = ctypes.POINTER(ctypes.c_uint8)()
    _keep_c = None
    if colors is not None:
        c_ptr, _keep_c = _as_c_uint8_rgb(colors, n)
    n_ptr = ctypes.POINTER(ctypes.c_double)()
    _keep_n = None
    if normals is not None:
        n_ptr, nn, _keep_n = _as_c_double_xyz(normals)
        if nn != n:
            raise ValueError("normals length must match points length")
    i_ptr = ctypes.POINTER(ctypes.c_float)()
    _keep_i = None
    if intensities is not None:
        i_ptr, _keep_i = _as_c_float_1d(intensities, n)

    out_ptr = ctypes.POINTER(ctypes.c_uint8)()
    out_sz = ctypes.c_size_t(0)
    ok = _lib().krisite_point_cloud_encode_krpc(
        p_ptr,
        n,
        c_ptr,
        n_ptr,
        i_ptr,
        int(coord_bits),
        int(color_bits),
        int(normal_bits),
        int(intensity_bits),
        1 if preserve_order else 0,
        ctypes.byref(out_ptr),
        ctypes.byref(out_sz),
    )
    if not ok:
        raise RuntimeError(f"krisite_point_cloud_encode_krpc failed: {_last_error()}")
    try:
        return ctypes.string_at(out_ptr, out_sz.value)
    finally:
        _lib().krisite_free_bytes(out_ptr)


def decode_point_cloud(data: bytes, *, as_numpy: bool = False) -> dict:
    """Decode a .krpc buffer into a dict with points and optional colors/normals/intensities."""
    raw = bytes(data)
    buf = (ctypes.c_uint8 * len(raw)).from_buffer_copy(raw)
    n_out = ctypes.c_size_t(0)
    qbits = ctypes.c_int(0)
    has_c = ctypes.c_int(0)
    has_n = ctypes.c_int(0)
    has_i = ctypes.c_int(0)
    if not _lib().krisite_point_cloud_decode_krpc_info(
        buf, len(raw), ctypes.byref(n_out), ctypes.byref(qbits),
        ctypes.byref(has_c), ctypes.byref(has_n), ctypes.byref(has_i)
    ):
        raise RuntimeError(f"Invalid KRPC buffer: {_last_error()}")

    n = int(n_out.value)
    if as_numpy:
        import numpy as np  # type: ignore[import-not-found]
        pts_arr = np.empty((n, 3), dtype=np.float64)
        col_arr = np.empty((n, 3), dtype=np.uint8) if has_c.value else None
        nrm_arr = np.empty((n, 3), dtype=np.float64) if has_n.value else None
        int_arr = np.empty((n,), dtype=np.float32) if has_i.value else None
        ok = _lib().krisite_point_cloud_decode_krpc(
            buf,
            len(raw),
            pts_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            col_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)) if col_arr is not None else ctypes.POINTER(ctypes.c_uint8)(),
            nrm_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)) if nrm_arr is not None else ctypes.POINTER(ctypes.c_double)(),
            int_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_float)) if int_arr is not None else ctypes.POINTER(ctypes.c_float)(),
            n,
        )
        if not ok:
            raise RuntimeError(f"krisite_point_cloud_decode_krpc failed: {_last_error()}")
        return {
            "points": pts_arr,
            "colors": col_arr,
            "normals": nrm_arr,
            "intensities": int_arr,
            "coord_bits": int(qbits.value),
        }

    p_buf = (ctypes.c_double * (3 * n))()
    c_buf = (ctypes.c_uint8 * (3 * n))() if has_c.value else None
    n_buf = (ctypes.c_double * (3 * n))() if has_n.value else None
    i_buf = (ctypes.c_float * n)() if has_i.value else None
    ok = _lib().krisite_point_cloud_decode_krpc(
        buf,
        len(raw),
        p_buf,
        c_buf if c_buf is not None else ctypes.POINTER(ctypes.c_uint8)(),
        n_buf if n_buf is not None else ctypes.POINTER(ctypes.c_double)(),
        i_buf if i_buf is not None else ctypes.POINTER(ctypes.c_float)(),
        n,
    )
    if not ok:
        raise RuntimeError(f"krisite_point_cloud_decode_krpc failed: {_last_error()}")
    return {
        "points": [(p_buf[3 * i], p_buf[3 * i + 1], p_buf[3 * i + 2]) for i in range(n)],
        "colors": [(c_buf[3 * i], c_buf[3 * i + 1], c_buf[3 * i + 2]) for i in range(n)] if c_buf is not None else None,
        "normals": [(n_buf[3 * i], n_buf[3 * i + 1], n_buf[3 * i + 2]) for i in range(n)] if n_buf is not None else None,
        "intensities": [float(i_buf[i]) for i in range(n)] if i_buf is not None else None,
        "coord_bits": int(qbits.value),
    }


__all__ = [
    "__version__",
    "OP_UNION",
    "OP_INTERSECTION",
    "OP_DIFFERENCE",
    "BoolOptions",
    "Mesh",
    "convex_hull",
    "gjk_epa",
    "minkowski_sum",
    "icp_rigid",
    "encode_point_cloud",
    "decode_point_cloud",
    "version",
    "coord_bits",
    "gpu_available",
]
