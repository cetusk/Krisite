"""Krisite — Python ctypes binding over the Krisite C ABI (libkrisite_c).

Zero external Python dependencies (uses standard library ctypes only).
Set KRISITE_C_LIB=/path/to/libkrisite_c.so (or .dll/.dylib) or place the shared
library in standard loader paths.
"""

from __future__ import annotations

import ctypes
import os
import sys
from pathlib import Path
from typing import Iterable, List, Optional, Sequence, Tuple

OP_UNION = 0
OP_INTERSECTION = 1
OP_DIFFERENCE = 2


class BoolOptions(ctypes.Structure):
    _fields_ = [
        ("threads", ctypes.c_int),
        ("use_gpu", ctypes.c_int),
        ("merge_coplanar", ctypes.c_int),
    ]


def _default_lib_names() -> List[str]:
    if sys.platform == "win32":
        return ["krisite_c.dll", "libkrisite_c.dll"]
    if sys.platform == "darwin":
        return ["libkrisite_c.dylib"]
    return ["libkrisite_c.so"]


def _load_library() -> ctypes.CDLL:
    env_path = os.environ.get("KRISITE_C_LIB")
    candidates: List[str] = []
    if env_path:
        candidates.append(env_path)
    pkg_dir = Path(__file__).resolve().parent
    for name in _default_lib_names():
        candidates.append(str(pkg_dir / name))
        candidates.append(name)

    last_err: Optional[Exception] = None
    for path in candidates:
        try:
            lib = ctypes.CDLL(path)
            _configure_signatures(lib)
            return lib
        except OSError as exc:
            last_err = exc
    raise OSError(
        f"Could not load Krisite C ABI shared library (tried {candidates}). "
        f"Build with -DKRISITE_BUILD_C_API=ON and set KRISITE_C_LIB."
    ) from last_err


def _configure_signatures(lib: ctypes.CDLL) -> None:
    c_void_p = ctypes.c_void_p
    c_double_p = ctypes.POINTER(ctypes.c_double)
    c_u32_p = ctypes.POINTER(ctypes.c_uint32)

    lib.krisite_version.argtypes = []
    lib.krisite_version.restype = ctypes.c_char_p
    lib.krisite_coord_bits.argtypes = []
    lib.krisite_coord_bits.restype = ctypes.c_int
    lib.krisite_gpu_available.argtypes = []
    lib.krisite_gpu_available.restype = ctypes.c_int
    lib.krisite_last_error.argtypes = []
    lib.krisite_last_error.restype = ctypes.c_char_p
    lib.krisite_bool_options_default.argtypes = []
    lib.krisite_bool_options_default.restype = BoolOptions

    lib.krisite_mesh_create_double.argtypes = [c_double_p, ctypes.c_size_t, c_u32_p, ctypes.c_size_t]
    lib.krisite_mesh_create_double.restype = c_void_p
    lib.krisite_mesh_destroy.argtypes = [c_void_p]
    lib.krisite_mesh_destroy.restype = None

    lib.krisite_mesh_vertex_count.argtypes = [c_void_p]
    lib.krisite_mesh_vertex_count.restype = ctypes.c_size_t
    lib.krisite_mesh_triangle_count.argtypes = [c_void_p]
    lib.krisite_mesh_triangle_count.restype = ctypes.c_size_t
    lib.krisite_mesh_copy_vertices_double.argtypes = [c_void_p, c_double_p, ctypes.c_size_t]
    lib.krisite_mesh_copy_vertices_double.restype = ctypes.c_int
    lib.krisite_mesh_copy_triangles.argtypes = [c_void_p, c_u32_p, ctypes.c_size_t]
    lib.krisite_mesh_copy_triangles.restype = ctypes.c_int

    lib.krisite_mesh_is_manifold.argtypes = [c_void_p]
    lib.krisite_mesh_is_manifold.restype = ctypes.c_int
    lib.krisite_mesh_signed_volume.argtypes = [c_void_p]
    lib.krisite_mesh_signed_volume.restype = ctypes.c_double
    lib.krisite_mesh_shell_count.argtypes = [c_void_p]
    lib.krisite_mesh_shell_count.restype = ctypes.c_size_t
    lib.krisite_mesh_contains_point.argtypes = [
        c_void_p, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int
    ]
    lib.krisite_mesh_contains_point.restype = ctypes.c_int
    lib.krisite_mesh_winding_number.argtypes = [
        c_void_p, ctypes.c_double, ctypes.c_double, ctypes.c_double
    ]
    lib.krisite_mesh_winding_number.restype = ctypes.c_int
    lib.krisite_mesh_gwn.argtypes = [
        c_void_p, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double
    ]
    lib.krisite_mesh_gwn.restype = ctypes.c_double

    lib.krisite_boolean.argtypes = [c_void_p, c_void_p, ctypes.c_int, ctypes.POINTER(BoolOptions)]
    lib.krisite_boolean.restype = c_void_p
    lib.krisite_clip_plane.argtypes = [
        c_void_p,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int,
    ]
    lib.krisite_clip_plane.restype = c_void_p


_LIB: Optional[ctypes.CDLL] = None


def _lib() -> ctypes.CDLL:
    global _LIB
    if _LIB is None:
        _LIB = _load_library()
    return _LIB


def version() -> str:
    return _lib().krisite_version().decode("utf-8")


def coord_bits() -> int:
    return int(_lib().krisite_coord_bits())


def gpu_available() -> bool:
    return bool(_lib().krisite_gpu_available())


class Mesh:
    """RAII wrapper around krisite_mesh_t*."""

    def __init__(self, handle: int) -> None:
        if not handle:
            err = _lib().krisite_last_error().decode("utf-8", errors="replace")
            raise RuntimeError(f"Krisite operation failed: {err}")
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
            raise RuntimeError(_lib().krisite_last_error().decode("utf-8", errors="replace"))
        if nt > 0 and not _lib().krisite_mesh_copy_triangles(self._handle, t_buf, nt):
            raise RuntimeError(_lib().krisite_last_error().decode("utf-8", errors="replace"))
        verts = [(v_buf[3 * i], v_buf[3 * i + 1], v_buf[3 * i + 2]) for i in range(nv)]
        tris = [(t_buf[3 * i], t_buf[3 * i + 1], t_buf[3 * i + 2]) for i in range(nt)]
        return verts, tris

    def is_manifold(self) -> bool:
        return bool(_lib().krisite_mesh_is_manifold(self._handle))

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
