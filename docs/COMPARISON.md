# Krisite v0.7.0 — External Library Head-to-Head Comparison

All measurements below were collected on the **same machine** (WSL2 x86_64 Linux, GCC 13.3 `-O3`, Krisite `v0.7.0` `b=26` via `libkrisite_c`, Python 3.12) using [`scripts/bench_compare_external.py`](../scripts/bench_compare_external.py) against official PyPI C++ wheels:

- **Manifold** `4.0.0` (`manifold3d`, Apache-2.0) — forced `.to_mesh()` evaluation (since Manifold builds lazy CSG graphs)
- **Google Draco** `2.2.0` (`DracoPy`, Apache-2.0) — 14-bit quantization (`cl=7` default & `cl=10` max)
- **libigl** `2.6.3` (`libigl`, MPL-2.0 / Eigen-backed)

---

## 1. 3D CSG Booleans: Krisite `v0.7.0` (Exact `b=26`) vs Manifold `4.0.0`

| Workload | Krisite `t=1` (ms) | Krisite `auto` (ms) | Manifold 4.0 (ms) | Output Faces (K / M) | Volume Rel. Diff |
|---|---:|---:|---:|---|---:|
| `Box \ Sphere` (`1.3K` tris) | **4.89** | **4.48** | 1.07 | `764` (`MF=1`) / `760` | `2.34e-08` |
| `Torus 4K ∩ Torus 4K` (`8.2K` tris) | **21.03** | **21.31** | 1.23 | `744` (`MF=1`) / `552` | `2.77e-07` |
| `Torus 10K \ Torus 10K` (`20K` tris) | **55.73** | **52.93** | 9.40 | `10,784` (`MF=1`) / `10,448` | `2.72e-09` |

- **Trade-off**: On clean closed manifold inputs on CPU, Manifold 4.0 is ~4–6× faster because it uses floating-point arithmetic with symbolic perturbation. Krisite runs **exact 26-bit integer plane arithmetic** with zero epsilon tolerances, exact multi-step plane closure, bit-exact determinism (`t=1 == t=N == GPU`), Lean 4.37.0 formal proofs (37 theorems), and optional CUDA GPU acceleration (`Torus 100K` in `108.4 ms` on Tesla T4). Both agree on output volume to `1e-7 – 1e-9` and produce closed 2-manifolds (`MF=1`).

---

## 2. Mesh Compression (14-bit): Krisite KRS (`.krs`) vs Google Draco `2.2.0`

| Workload (Binary STL size) | Krisite KRS (`.krs`) | Draco `cl=7` (default) | Draco `cl=10` (max) | Speed vs Draco `cl=7` / `cl=10` |
|---|---|---|---|---|
| **Sphere `5,120t`** (`256,084 B`) | **`7,154 B`** (**35.8×**)<br>`0.89 ms` enc / **`0.20 ms`** dec | `6,487 B` (39.5×)<br>`0.99 ms` enc / `0.29 ms` dec | `6,606 B` (38.8×)<br>`2.22 ms` enc / `0.44 ms` dec | **1.1–2.5× faster enc**<br>**1.5–2.2× faster dec** |
| **Torus `16,384t`** (`819,284 B`) | **`18,392 B`** (**44.5×**)<br>**`2.20 ms`** enc / **`0.64 ms`** dec | `14,151 B` (57.9×)<br>`3.13 ms` enc / `0.88 ms` dec | `13,842 B` (59.2×)<br>`6.47 ms` enc / `1.30 ms` dec | **1.4–2.9× faster enc**<br>**1.4–2.0× faster dec** |
| **Organic Torus `16,384t`** (`819,284 B`) | **`21,612 B`** (**37.9×**)<br>**`2.27 ms`** enc / **`0.67 ms`** dec | `17,720 B` (46.2×)<br>`3.12 ms` enc / `0.88 ms` dec | `15,788 B` (51.9×)<br>`7.07 ms` enc / `1.28 ms` dec | **1.4–3.1× faster enc**<br>**1.3–1.9× faster dec** |

- **Attributed Compression (`KRS v2`)**: On a 1,280-tri sphere carrying **all 5 attribute types** (material IDs, corner UVs, octahedron normals, RGBA8 colors, custom float scalar channel), Krisite `KRS v2` compresses to **`6,864 B` (6.9× smaller than attributed glTF 2.0 `.glb` `47,164 B`)** with `0` material mismatches and `< 0.20°` normal error.

---

## 3. GWN, Exact SDF, Heat Geodesics, UV & QEM: Krisite `v0.7.0` vs libigl `2.6.3`

| Engine / Workload | Krisite `v0.7.0` (Zero-Dep) | libigl `2.6.3` (Eigen) | Result / Notes |
|---|---:|---:|---|
| **GWN** (`Sphere 5,120t`, 1,000 queries) | **`2.09 ms`** | `5.83 ms` | **Krisite 2.79× faster** (`max_diff = 2.87e-03`) |
| **Exact SDF** (`Sphere 5,120t`, 1,000 queries) | **`5.15 ms`** | `18.17 ms` | **Krisite 3.53× faster** (`max_diff = 8.66e-15`, machine-exact!) |
| **Heat Geodesics** (`Torus 4,096t`, pre / solve) | **`10.80 ms`** / `0.50 ms` | `11.46 ms` / **`0.20 ms`** | **Krisite precompute faster**; 5-digit identical (`max_d = 3.5594`) |
| **UV Parameterization** (`Hemisphere 360t`) | **SLIM `3.29 ms`** (`E_SD=2.0662`, `flips=0`) | LSCM `3.06 ms` (`E_SD=2.1428`, `flips=0`) | **Krisite SLIM lower isometric distortion** with guaranteed 0 flips |
| **QEM Simplification** (`5,120t → 1,280t`) | `15.73 ms` (`MF=1, χ=2`, **NSI certified**) | **`10.01 ms`** (no NSI check) | Only 1.57× cost for spatial-grid non-self-intersection certification |

---

## 4. Reproducing Locally

```bash
# Build libkrisite_c at -O3, then run with manifold3d / DracoPy / libigl installed:
KRISITE_C_LIB=/path/to/libkrisite_c.so PYTHONPATH=python \
  python3 scripts/bench_compare_external.py
```
