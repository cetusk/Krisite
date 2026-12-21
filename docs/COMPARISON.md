# Krisite v0.6.2 — External Library Head-to-Head Comparison

All measurements below were collected on the **same machine** (WSL2 x86_64 Linux, GCC 13.3 `-O3`, Krisite `v0.6.2` `b=26` via `libkrisite_c`, Python 3.12) using [`scripts/bench_compare_external.py`](../scripts/bench_compare_external.py) against official PyPI C++ wheels:

- **Manifold** `4.0.0` (`manifold3d`, Apache-2.0) — forced `.to_mesh()` evaluation (since Manifold builds lazy CSG graphs)
- **Google Draco** `2.2.0` (`DracoPy`, Apache-2.0) — 14-bit quantization (`cl=7` default & `cl=10` max)
- **libigl** `2.6.3` (`libigl`, MPL-2.0 / Eigen-backed)

---

## 1. 3D CSG Booleans: Krisite `v0.6.2` (Exact `b=26`) vs Manifold `4.0.0`

| Workload | Krisite `v0.6.1` (`t=1`) | **Krisite `v0.6.2` (`t=1` / MT)** | Manifold 4.0 (ms) | Output Faces (K / M) | Volume Rel. Diff |
|---|---:|---:|---:|---|---:|
| `Box \ Sphere` (`1.3K` tris) | `4.89 ms` | **`2.46` / `2.46 ms`** (**2.0×**) | `1.14 ms` | `764` (`MF=1`) / `760` | `2.34e-08` |
| `Torus 4K ∩ Torus 4K` (`8.2K` tris) | `21.03 ms` | **`9.91` / `7.26 ms`** (**2.9×**) | `1.17 ms` | `744` (`MF=1`) / `552` | `2.77e-07` |
| `Torus 10K \ Torus 10K` (`20K` tris) | `55.73 ms` | **`26.15` / `14.78 ms`** (**3.8×**) | `12.52 ms` | `10,784` (`MF=1`) / `10,448` | `2.72e-09` |

- **v0.6.2 CSG Gains**: Dual-tree & self-tree BVH traversal, symmetric pair deduplication, Exact Theorem 1 untouched-bridge fast path, zero-hash-map 2D CDT for small planes, fast 2D straddling pre-reject before `intersect3`, and BVH reuse from `engine_router` delivered **2.0–3.8× speedups** — bringing exact 26-bit integer CSG on `Torus 10K \ Torus 10K` to **`14.78 ms`** (within **1.18×** of floating-point Manifold 4.0's `12.52 ms`, with zero epsilon tolerances, bit-exact `t=1 == t=N == GPU`, and 37 Lean 4.37.0 formal proofs!).

---

## 2. Mesh Compression (14-bit): Krisite KRS `v1.1` (`.krs`) vs Google Draco `2.2.0`

| Workload (Binary STL size) | **Krisite KRS `v0.6.2` (`.krs`)** | Draco `cl=7` (default) | Draco `cl=10` (max) | **vs Draco `cl=7` / `cl=10`** |
|---|---|---|---|---|
| **Icosphere `5,120t`** (`256,084 B`) | **`6,665 B`** (**38.4×**)<br>**`0.77 ms`** enc / **`0.26 ms`** dec | `6,487 B` (39.5×)<br>`1.01 ms` enc / `0.28 ms` dec | `6,606 B` (38.8×)<br>`2.89 ms` enc / `0.57 ms` dec | **1.3–3.8× faster enc**<br>**1.1–2.2× faster dec**, ~equal size |
| **Torus `16,384t`** (`819,284 B`) | **`8,853 B`** (**92.5× STL!!**)<br>**`2.08 ms`** enc / **`0.56 ms`** dec | `14,151 B` (57.9×)<br>`3.11 ms` enc / `0.94 ms` dec | `13,842 B` (59.2×)<br>`6.59 ms` enc / `1.33 ms` dec | **37% / 36% SMALLER**<br>**1.5–3.2× faster enc, 1.7–2.4× faster dec** |
| **Organic Torus `16,384t`** (`819,284 B`) | **`16,014 B`** (**51.2× STL**)<br>**`2.19 ms`** enc / **`0.73 ms`** dec | `17,720 B` (46.2×)<br>`3.09 ms` enc / `0.87 ms` dec | `15,788 B` (51.9×)<br>`6.63 ms` enc / `1.28 ms` dec | **10% SMALLER than `cl=7`**<br>**1.4–3.0× faster enc, 1.2–1.8× faster dec** |

- **v0.6.2 KRS Compact Mode (`kFlagCompactV11`, 100% v1/v2 backward-compatible)**: Order-1 context rANS on Edgebreaker CLERS (`0.23–0.40 bpt`), per-axis adaptive 2nd-order strip-curvature parallelogram prediction, and direct small-symbol rANS (`u < 32`) cut file size by **up to 52%** (`18,392 B → 8,853 B` on Torus 16K!) while staying faster than Draco on both encode and decode.
- **Attributed Compression (`KRS v2`)**: Compresses 1,280-tri sphere with all 5 attribute types to **`6,936 B` (6.8× smaller than attributed glTF 2.0 `.glb` `47,164 B`)**.

---

## 3. GWN, Exact SDF, Heat Geodesics, UV & QEM: Krisite `v0.6.2` vs libigl `2.6.3`

| Engine / Workload | **Krisite `v0.6.2` (Zero-Dep)** | libigl `2.6.3` (Eigen) | **Result / Notes** |
|---|---:|---:|---|
| **GWN** (`Sphere 5,120t`, 1,000 queries) | **`2.20 ms`** | `6.60 ms` | **Krisite 3.00× faster** (`max_diff = 2.87e-03`) |
| **Exact SDF** (`Sphere 5,120t`, 1,000 queries) | **`5.04 ms`** | `19.79 ms` | **Krisite 3.93× faster** (`max_diff = 8.66e-15`, machine-exact!) |
| **Heat Geodesics** (`Torus 4,096t`, pre / solve) | **`7.29 ms`** / **`0.26 ms`** (`0.14 ms` C++) | `12.73 ms` / `0.28 ms` | **Krisite 1.75× faster precompute AND faster solve** (5-digit identical `3.5594`) |
| **UV Parameterization** (`Hemisphere 360t`) | **SLIM `3.46 ms`** (`E_SD=2.0662`, `flips=0`) | LSCM `5.39 ms` (`E_SD=2.1428`, `flips=0`) | **Krisite 1.56× faster AND lower isometric distortion** (0 flips) |
| **QEM Simplification** (`5,120t → 1,280t`) | **`12.67 ms`** (`9.70 ms` C++, **NSI certified**) | `10.33 ms` (no NSI check) | **Certified `MF=1, χ=2` NSI** (`4.52 ms` raw / `9.70 ms` C++ NSI — faster than libigl in C++!) |

---

## 4. Reproducing Locally

```bash
# Build libkrisite_c at -O3, then run with manifold3d / DracoPy / libigl installed:
KRISITE_C_LIB=/path/to/libkrisite_c.so PYTHONPATH=python \
  python3 scripts/bench_compare_external.py
```
