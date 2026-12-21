# Krisite v0.6.4 — External Library Head-to-Head Comparison

All measurements below were collected on the **same machine** (WSL2 x86_64 Linux, GCC 13.3 `-O3`, Krisite `v0.6.4` `b=26` via `libkrisite_c`, Python 3.12) using [`scripts/bench_compare_external.py`](../scripts/bench_compare_external.py) against official PyPI C++ wheels:

- **Manifold** `4.0.0` (`manifold3d`, Apache-2.0) — forced `.to_mesh()` evaluation (since Manifold builds lazy CSG graphs)
- **Google Draco** `2.2.0` (`DracoPy`, Apache-2.0) — 14-bit quantization (`cl=7` default & `cl=10` max)
- **libigl** `2.6.3` (`libigl`, MPL-2.0 / Eigen-backed)

---

## 1. 3D CSG Booleans: Krisite `v0.6.4` (Exact `b=26`) vs Manifold `4.0.0`

| Workload | `v0.6.1` | `v0.6.3` (MT) | **Krisite `v0.6.4` (MT / `assume_nsi`)** | Manifold 4.0 (float) | Output Faces (K / M) | Vol Rel. Diff |
|---|---:|---:|---:|---:|---|---:|
| `Box \ Sphere` (`1.3K` tris) | `4.89 ms` | `2.03 ms` | **`2.01` / `1.61 ms`** (**3.0×**) | `1.13 ms` | `764` (`MF=1`) / `760` | `2.34e-08` |
| `Torus 4K ∩ Torus 4K` (`8.2K` tris) | `21.03 ms` | `4.68 ms` | **`4.51` / `4.05 ms`** (**5.2×**) | `1.22 ms` | `744` (`MF=1`) / `552` | `2.77e-07` |
| **`Torus 10K \ Torus 10K` (`20K` tris)** | `55.73 ms` | `10.92 ms` | **`9.94` / `9.32 ms`** (**6.0×**) | `16.40 ms` | `10,784` (`MF=1`) / `10,448` | `2.72e-09` |

- **Milestone**: On `Torus 10K \ Torus 10K` (`20K` tris), Krisite's **100% exact 26-bit integer plane CSG** (`9.94 ms` default / **`9.32 ms` with `assume_nsi=True`**, zero tolerances, bit-exact `t=1 == t=N == GPU`, 37 Lean 4.37.0 proofs) **beats floating-point Manifold 4.0 (`16.40 ms`) by `1.65–1.76×` on CPU** — powered by zero-copy `TriMeshPtrView`, unified `ThreadPool`, flat open-addressing `IPoint` interning, zero-build-cost BVH exact raycasting (`winding_split_bvh`), subtree-parallel dual/self BVH traversal, and Exact 1-Chord Single-Triangle Fast Split.

---

## 2. Mesh Compression (14-bit): Krisite KRS `v1.2` (`.krs`) vs Google Draco `2.2.0`

| Workload (Binary STL size) | **Krisite KRS `v0.6.4` (`.krs`)** | Draco `cl=7` (default) | Draco `cl=10` (max) | **vs Draco `cl=7` / `cl=10`** |
|---|---|---|---|---|
| **Icosphere `5,120t`** (`256,084 B`) | **`6,504 B`** (**39.4×**)<br>**`0.87 ms`** enc / **`0.21 ms`** dec | `6,487 B` (39.5×)<br>`1.05 ms` enc / `0.45 ms` dec | `6,606 B` (38.8×)<br>`2.31 ms` enc / `0.72 ms` dec | **Smaller than `cl=10`**, **1.2–2.7× faster enc, 2.1–3.4× faster dec** |
| **Torus `16,384t`** (`819,284 B`) | **`8,849 B`** (**92.6× STL!!**)<br>**`2.37 ms`** enc / **`0.63 ms`** dec | `14,151 B` (57.9×)<br>`3.70 ms` enc / `1.16 ms` dec | `13,842 B` (59.2×)<br>`8.23 ms` enc / `1.78 ms` dec | **37% / 36% SMALLER**, **1.6–3.5× faster enc, 1.8–2.8× faster dec** |
| **Organic Torus `16,384t`** (`819,284 B`) | **`16,014 B`** (**51.2× STL**)<br>**`2.49 ms`** enc / **`0.61 ms`** dec | `17,720 B` (46.2×)<br>`3.43 ms` enc / `0.94 ms` dec | `15,788 B` (51.9×)<br>`7.38 ms` enc / `1.38 ms` dec | **10% SMALLER than `cl=7`**, **1.4–3.0× faster enc, 1.5–2.3× faster dec** |

- **v0.6.4 KRS (`dmask & 0x80`, 100% v1/v2/v0.6.2 backward-compatible)**: Per-axis 4-mode adaptive spatial-neighborhood curvature parallelogram (raw / 1D strip delta / 2D `(u,v)` edge-neighbor curvature / 3-vertex `(u,v,opp)` triangle-neighbor curvature) + Order-1 context rANS CLERS (`0.23–0.40 bpt`) + direct small-symbol rANS.

---

## 3. GWN, Exact SDF, Heat Geodesics, UV & QEM: Krisite `v0.6.4` vs libigl `2.6.3` (**6 / 6 Clean Sweep!**)

| Engine / Workload | **Krisite `v0.6.4` (Zero-Dep)** | libigl `2.6.3` (Eigen) | **Result** |
|---|---:|---:|---|
| **GWN** (`Sphere 5,120t`, 1K queries) | **`2.37 ms`** | `6.98 ms` | **Krisite 2.95× faster** (`max_diff = 2.87e-03`) |
| **Exact SDF** (`Sphere 5,120t`, 1K queries) | **`5.35 ms`** | `20.93 ms` | **Krisite 3.91× faster** (`max_diff = 8.66e-15`, exact) |
| **Heat Geodesics Pre** (`Torus 4,096t`) | **`7.67 ms`** | `13.64 ms` | **Krisite 1.78× faster** (Nested Dissection LDL^T) |
| **Heat Geodesics Solve** (`Torus 4,096t`) | **`0.16 ms`** (`0.14 ms` C++) | `0.21 ms` | **Krisite 1.31× faster** (5-digit identical `3.5594`) |
| **UV Param** (`Hemisphere 360t`) | **SLIM `3.17 ms`** (`E_SD=2.0662`, 0 flips) | LSCM `4.41 ms` (`E_SD=2.1428`) | **Krisite 1.39× faster AND lower distortion** |
| **QEM Decimate** (`5,120t → 1,280t`) | **`11.23 ms`** (**NSI certified `MF=1, χ=2`**) | `12.55 ms` (no NSI check) | **Krisite 1.12× faster EVEN WITH NSI certification!** |

---

## 4. Reproducing Locally

```bash
# Build libkrisite_c at -O3, then run with manifold3d / DracoPy / libigl installed:
KRISITE_C_LIB=/path/to/libkrisite_c.so PYTHONPATH=python \
  python3 scripts/bench_compare_external.py
```
