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

__version__ = "0.5.2"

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

    def heat_geodesics(self, source_vertex: int) -> List[float]:
        """Compute DDG Heat Method geodesic distances from source_vertex to all vertices."""
        nv = self.vertex_count
        out = (ctypes.c_double * nv)()
        ok = _lib().krisite_mesh_heat_geodesics(self._handle, int(source_vertex), out, nv)
        if not ok:
            raise RuntimeError(f"Krisite Heat Geodesics failed: {_last_error()}")
        return [float(out[i]) for i in range(nv)]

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

    def _bool(
        self,
        other: "Mesh",
        op: int,
        threads: int = 0,
        use_gpu: bool = False,
        merge_coplanar: bool = False,
    ) -> "Mesh":
        opt = BoolOptions(int(threads), int(use_gpu), int(merge_coplanar))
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


__all__ = [
    "__version__",
    "OP_UNION",
    "OP_INTERSECTION",
    "OP_DIFFERENCE",
    "BoolOptions",
    "Mesh",
    "convex_hull",
    "version",
    "coord_bits",
    "gpu_available",
]
