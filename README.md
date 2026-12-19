*[English version here](README_en.md)*

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/krisite-logo-dark.svg">
    <img src="assets/krisite-logo.svg"
         alt="Krisite — exact, plane-based geometry for point clouds and meshes"
         width="711">
  </picture>
</p>

# Krisite — Exact, Plane-Based 3D Geometry Engine

**Krisite** は、外部依存ゼロ・MIT ライセンスの **C++20 ヘッダオンリー 3D 計算幾何エンジン** です。
平面の側・向き・交差判定を **固定幅の厳密整数演算** で完結させ、浮動小数点誤差や許容誤差（epsilon）による破綻を原理的に排除します。

現在は **`v0.6.0`**（**Phase 0–17 完了・全 27 モジュール・Lean 4.37.0 全 37/37 定理機械証明済・全 CI 緑**）を正式リリース済みです。

> **Live Browser Studio（ゼロインストール WASM + WebGL2・10 モード）**: https://cetusk.github.io/Krisite/demo/
> 厳密 CSG（直接クリック彫り込み／溶着）・3D 凸包/Delaunay・Heat 測地線・点群再構成/穴埋め/QEM・3D Alpha パーシステンスバーコード・ARAP/FEM/NSI 自動修復スカルプト・CAD/Exact SDF・**KRS (`.krs`) メッシュ圧縮 & OBJ/STL/PLY/GLB 入出力**・**`10. Geo Lab`（3D Voronoi/CVT・スペクトル/HKS・Dual Contouring/Loop・3D 四面体断面）**をブラウザ上でそのまま体験できます。

---

## 提供モジュール（Phase 0–17）

| 層 | 内容 |
|---|---|
| `arith/` `geom/` | 固定幅厳密整数演算（動的確保なし・例外なし）と平面ベース厳密述語（`side` / `orient3d` / `incircle` / `insphere_sos` / 3D Quickhull）。ビット幅を型で表現しオーバーフローをコンパイル時に防止 |
| `mesh/` `octree/` `csg/` `par/` `gpu/` | 厳密ブール演算（$\cup$/$\cap$/$\setminus$・$n$ 項 WNV 閉包・ローカライズド自動ルーター・共平面再併合・任意平面クリップ・厳密内外判定）。CPU 並列 `t=1 == t=N` ＆ オプション CUDA GPU でビット完全一致 |
| `gwn/` `delaunay/` `linalg/` `ddg/` | 2 次多重極展開による実数値一般化巻き数（`MeshGwn` / `PointCloudGwn`）、厳密 3D Delaunay 四面体分割、ゼロ依存疎線形ソルバ（`SimplicialLDLT` / `PCG`）、曲率＆Heat Method 測地距離 |
| `reconstruct/` `repair/` `remesh/` `tda/` | GWN / Alpha Shape 点群再構成、バイハーモニック穴埋め＆自己交差修復、空間ハッシュ高速化済み Certified QEM（非自己交差保証）、単体ホモロジー＆3D Alpha パーシステントホモロジー |
| `deform/` `cad/` `sdf/` | 事前分解 `ArapSolver` / バイハーモニック / 弾塑性 FEM / NSI 自動修復スカルプト、精密 CAD（押出・回転・ロフト・オフセット・肉厚付け）、Exact SDF BVH ＆ 近似凸分解（ACD） |
| `codec/` `io/` | ゼロ依存厳密メッシュ圧縮コーデック **KRS (`.krs`)**（任意種数 Edgebreaker + Parallelogram 予測 + rANS + CRC-32、最大 35.8× vs STL）＆ OBJ / STL / PLY（Stanford Big-Endian 対応）/ glTF 2.0 `.glb` I/O |
| `voronoi/` `collision/` `geom2d/` | 3D Clipped Voronoi・Power Diagram・Lloyd CVT、Welzl 最小包含球・最小体積 OBB・GJK/EPA・厳密凸 Minkowski 和、2D 凸包/Delaunay/Voronoi/非凸ブール/オフセット/穴付き三角形分割 |
| `param/` `spectral/` `cad/nurbs` | Tutte/LSCM/ARAP-UV 展開、Laplace–Beltrami 固有値分解/HKS・表面最短測地経路・MCF スケルトン・PCA 剛体 ICP、NURBS 曲線曲面・Loop/Catmull–Clark 細分割・QEF Dual Contouring・3D ボリューム四面体化 |
| `krisite_c.h` `python/` | 純 C11 ABI 共有ライブラリ（`libkrisite_c`）、PEP 517 Python パッケージ（`pip install .`・外部依存ゼロ）、CLI（`krisite info / convert / seal / simplify`） |

---

## クイックスタート

### C++20（ヘッダオンリー）

GCC 13+ / Clang 16+ / MSVC 2022+。`include/` をインクルードパスに通すだけで利用できます。

```cpp
#include <krisite/krisite.hpp>

using namespace krisite;

// 1. 固定幅厳密述語（ビット幅は型から自動導出）
geom::IPoint a{0, 0, 0}, b{100, 0, 0}, c{0, 100, 0}, d{7, 9, 3};
geom::PlaneD pl = geom::plane_from_triangle(a, b, c);
int s = geom::side(pl, d);              // -1 / 0 / +1、厳密
int o = geom::orient3d(a, b, c, d);     // 同上

// 2. ローカライズド厳密ブール演算（閉じた 2-多様体を保証）
csg::AutoBoolOptions opt{};
opt.threads = 8;
csg::SoupMesh diff = csg::boolean_mesh_auto(meshA, meshB, csg::BoolOp::Difference, false, false, opt);

// 3. KRS (.krs) 圧縮 & 標準 I/O
auto krs = codec::encode_surface_mesh(surface, {.quant_bits = 14});
auto dec = codec::decode_surface_mesh(krs.bytes);
```

### Python パッケージ & CLI

```bash
pip install .
```

```python
import krisite

with krisite.Mesh.load("model.ply") as m:
    with m.fill_holes().simplify(2000, prevent_self_intersection=True) as clean:
        print("manifold:", clean.is_manifold(), "chi:", clean.euler_characteristic())
        print("sdf:", clean.sdf([(0.0, 0.0, 0.0)]))
        clean.save("model.krs", quant_bits=14)   # .krs / .glb / .stl / .ply / .obj
```

```bash
python -m krisite info model.ply
python -m krisite convert model.ply model.krs --qbits 14
python -m krisite seal raw_scan.ply sealed.glb
python -m krisite simplify sealed.glb lowpoly.krs --tris 2000
```

### CMake ビルド & テスト

```bash
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```

| 主な CMake オプション | 既定 | 説明 |
|---|---|---|
| `KRISITE_COORD_BITS` | `26` | 入力座標ビット幅 `b`（`26` または `21`） |
| `KRISITE_BUILD_C_API` | `OFF` | 純 C11 ABI 共有ライブラリ `libkrisite_c` のビルド |
| `KRISITE_ENABLE_CUDA` | `OFF` | オプション CUDA GPU バックエンド（`--fmad=false`、CPU とビット完全一致） |
| `KRISITE_BUILD_BENCH` | `OFF` | `bench/full_suite_bench` 等ベンチマーク群のビルド |
| `KRISITE_BUILD_TESTS_WITH_GMP` | `OFF` | GMP 差分テスト（LGPL・テスト専用） |
| `KRISITE_BUILD_TESTS_WITH_MANIFOLD` | `OFF` | Manifold 正解器テスト（Apache-2.0・テスト専用） |

---

## 設計の 3 原則

1. **同次表現 & 型レベル幅保証**: 平面 `[a, b, c, d]` と構成点 `[x, y, z, w]` を同次 4 元ベクトルとして扱い、`side` を除算なしの単一 4 次元内積に帰着。`fixed_int<N>` の乗算幅を型で自動計算しオーバーフローをコンパイル時に防ぎます。
2. **完全決定性**: CPU 並列（`t=1 == t=N`）・オプション CUDA GPU（`GPU == CPU`）ともに **バイト列レベルでビット完全一致** を保証します。
3. **形式検証**: `formal/lean/` にて主要アルゴリズムの 37 定理すべてを **Lean 4.37.0（0 `sorry`）** で機械証明済みです。

---

## 最新ベンチマーク（`v0.6.0` 実測）

`bench/full_suite_bench.cpp`（GCC 13 `-O3`, `b=26`, 単一スレッド 3 回中央値）：

| エンジン | ワークロード | 中央値 (ms) | 検証・指標 |
|---|---|---:|---|
| 1. Exact CSG (Localized) | Box \ Sphere (`1,280t`) | **6.22** | `F=914`, `MF=1` |
| 2. Exact 3D Convex Hull | `4,096` 球内点群 | **0.98** | `F=578`, `MF=1` |
| 3. Exact 3D Delaunay | `512` ランダム点群 | **2.82** | `Tets=3,142` |
| 4. DDG Heat Geodesics | Torus `4,096t` (事前分解 / クエリ) | **9.63 / 0.37** | `max_d=3.559` |
| 5. GWN Reconstruction | `642` 点, Grid `20³` | **3.96** | `F=6,288`, `MF=1` |
| 6. Certified QEM (NSI) | `5,120t → 1,280t` | **14.45** | `F=1,280`, `MF=1` |
| 7. TDA Alpha Persistence | `192` トーラス点群 | **2.47** | `pairs=456` |
| 8. Pre-factored ARAP | Torus `1,152t` (事前分解 / ドラッグ) | **0.60 / 1.07** | `iters=5` |
| 9. Exact SDF (BVH+GWN) | Torus `4,096t` (構築 / 1,000 点) | **1.29 / 4.19** | `q0=0.450` |
| 10. KRS Codec (`.krs`) | Sphere `5,120t` (圧縮 / 展開) | **0.76 / 0.22** | `7,154 B` (**35.8× STL**, **17.3× GLB**) |
| 11. 3D Clipped Voronoi | `32` サイト (`[-1,1]³`) | **0.33** | `vol=8.000000`, `err=0.0e+00` |
| 12. Welzl + OBB + GJK/EPA | `2,562v` / `642v` / Box 貫通 | **21.05** | `r=1.000`, `pen=0.350` |
| 13. 2D Boolean (非凸) | L 字 $\cup$ 正方形 | **0.01** | `area=7.25` |
| 14. LB Spectrum & ICP | `162v` (9 モード / 剛体 ICP) | **1.71 / 0.15** | `λ1=2.000`, `rms=2.0e-16` |
| 15. Loop Subdivision | Box `lv=3` (`12t → 768t`) | **0.05** | `F=768`, `MF=1` |
| 16. Dual Contour & TetMesh | `16³` QEF / Torus 3D 四面体化 | **0.14 / 11.85** | `DC_F=972`, `Tets=1,272` |

- **大規模検証・GPU ハイライト**: Thingi10K CP1 **500/500 ペア（1,500 演算）失敗 0・ビット完全一致**、VRAM 常駐 CUDA パイプラインで `Torus100K` **`108.4 ms`** / `Torus500K` **`493.3 ms`**（Tesla T4、`EX=1 / MF=1`）。[EMBER++](https://github.com/cetusk/ember-cpp) 比較を含む全詳細データは [`docs/BENCH.md`](docs/BENCH.md) を参照してください。

---

## ロードマップ & 状況

| リリース | マイルストーン | 状態 |
|---|---|---|
| `v0.1.0` – `v0.4.1` | Phase 0–8: 厳密ブール核・並列決定性・Thingi10K 検証・`b=26`・GWN・CUDA GPU | 完了 |
| `v0.5.0` | Phase 9–12: 凸包/Delaunay・疎線形・DDG・再構成/修復/QEM・TDA・ARAP/FEM/スカルプト・CAD/SDF・Lean 4 全 37 定理・Live Studio | 完了 |
| `v0.5.1` | Phase 13: ゼロ依存メッシュ圧縮コーデック・OBJ/STL/PLY(Stanford BE)/GLB I/O・9 モード Studio・全モード Undo/Redo・全体監査 P0/P1/P2 最適化 | 完了 |
| `v0.5.2` | KRS (`.krs`) 3 文字フォーマット・Phase 9–13 拡張 C11 ABI・Python パッケージ/CLI・総合ベンチマーク | 完了 |
| **`v0.6.0`** | **Phase 14–17 汎用計算幾何完全網羅（3D Voronoi/CVT・OBB/GJK-EPA・2D 幾何・UV・スペクトル/HKS・ICP・NURBS・細分割・Dual Contouring・3D 四面体化・10 モード Studio）** | **最新リリース** |
| `v0.7.0` | PyPI wheel 配布・別プロジェクトで研究中の点群専用圧縮技術の統合・メッシュ属性通貫保持 | 予定 |

---

## ドキュメント・ライセンス

- **ロードマップ**: [`docs/ROADMAP.md`](docs/ROADMAP.md) / **変更履歴**: [`CHANGELOG.md`](CHANGELOG.md)
- **ベンチマーク詳細**: [`docs/BENCH.md`](docs/BENCH.md) / **仕様書**: [`docs/SPEC-phase0.md`](docs/SPEC-phase0.md) – [`SPEC-phase5.md`](docs/SPEC-phase5.md)
- **第三者ライセンス方針**: [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md)

**ライセンス: MIT** — ライブラリ本体（`include/krisite/`）は外部依存を一切持ちません。GMP（LGPL）と Manifold（Apache-2.0）はオプトインのテスト正解器としてのみ使用し、配布物には含まれません。GPL / LGPL コードの参照・引用・移植も一切行っていません。
