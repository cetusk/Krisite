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

現在は **`v0.6.5`**（**Phase 0–20 完了・全 31 モジュール・Lean 4.37.0 全 37/37 定理機械証明済・全 28 CI 緑**）を正式リリース済みです。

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
| `attr/` `codec/` `io/` | 属性通貫保持（面マテリアル・角 UV/法線/RGBA/任意スカラーを CSG・Clip・QEM 経由で保存）、**KRS v1/v2 (`.krs`)** 厳密＆属性付きメッシュ圧縮（STL 比最大 44.5× / 属性付き GLB 比 6.9×、Draco 比 1.4–3.1× 高速）＆ OBJ/STL/PLY/GLB I/O |
| `voronoi/` `collision/` `geom2d/` | 3D Clipped Voronoi・Power Diagram・Lloyd CVT、Welzl 最小包含球・最小体積 OBB・GJK/EPA・厳密凸 Minkowski 和、2D 凸包/Delaunay/Voronoi/非凸ブール/オフセット/穴付き三角形分割 |
| `param/` `spectral/` `cad/fillet` `remesh/tet` | Tutte/LSCM/ARAP-UV/**SLIM 注入的 UV（反転 0 保証）**、Laplace–Beltrami 固有値/HKS・最短測地経路・MCF スケルトン・PCA 剛体 ICP、NURBS・Loop/Catmull–Clark 細分割・**多面体フィレット/ベベル**・QEF Dual Contouring・**品質最適化 3D 四面体化（2–3/3–2 フリップ＋ODT）** |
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

## 最新ベンチマーク（`v0.6.5` 実測）

`bench/full_suite_bench.cpp`（GCC 13 `-O3`, `b=26`, 単一スレッド 3 回中央値）：

| エンジン | ワークロード | 中央値 (ms) | 検証・指標 |
|---|---|---:|---|
| 1. Exact CSG (Localized) | Box \ Sphere (`1,280t`) | **6.94** | `F=914`, `MF=1` |
| 2. Exact 3D Convex Hull | `4,096` 球内点群 | **1.00** | `F=578`, `MF=1` |
| 3. Exact 3D Delaunay | `512` ランダム点群 | **2.77** | `Tets=3,142` |
| 4. DDG Heat Geodesics | Torus `4,096t` (事前分解 / クエリ) | **10.99 / 0.41** | `max_d=3.559`（libigl と 5 桁一致） |
| 5. GWN Reconstruction | `642` 点, Grid `20³` | **4.09** | `F=6,288`, `MF=1` |
| 6. Certified QEM (NSI) | `5,120t → 1,280t` | **14.66** | `F=1,280`, `MF=1` |
| 7. TDA Alpha Persistence | `192` トーラス点群 | **2.57** | `pairs=456` |
| 8. Pre-factored ARAP | Torus `1,152t` (事前分解 / ドラッグ) | **0.66 / 1.06** | `iters=5` |
| 9. Exact SDF (BVH+GWN) | Torus `4,096t` (構築 / 1,000 点) | **1.31 / 3.90** | `q0=0.450`（libigl 比 **3.53× 高速**） |
| 10. KRS Codec (`.krs`) | Sphere `5,120t` (圧縮 / 展開) | **0.79 / 0.21** | `7,154 B` (**35.8× STL**, Draco 比高速) |
| 11. 3D Clipped Voronoi | `32` サイト (`[-1,1]³`) | **0.31** | `vol=8.000000`, `err=0.0e+00` |
| 12. Welzl + OBB + GJK/EPA | `2,562v` / `642v` / Box 貫通 | **21.43** | `r=1.000`, `pen=0.350` |
| 13. 2D Boolean (非凸) | L 字 $\cup$ 正方形 | **0.01** | `area=7.25` |
| 14. LB Spectrum & ICP | `162v` (9 モード / 剛体 ICP) | **1.78 / 0.14** | `λ1=2.000`, `rms=2.0e-16` |
| 15. Loop Subdivision | Box `lv=3` (`12t → 768t`) | **0.06** | `F=768`, `MF=1` |
| 16. Dual Contour & TetMesh | `16³` QEF / Torus 3D 四面体化 | **0.15 / 12.07** | `DC_F=972`, `Tets=1,272` |
| 17. Attr CSG & KRS v2 | Box \ Sph / `1,280t` 属性 KRS v2 | **4.42 / 1.53** | `F=640`, `KRS2=9,115 B` (**6.8× GLB**) |
| 18. SLIM Injective UV | Hemisphere `360t` (SD 最適化) | **3.09** | `E_SD=2.066`, **`flips=0`** |
| 19. TetQual & Fillet | Torus 品質最適化 / 4 分割フィレット | **24.47 / 0.29** | `min_dih=19.3°`, **`slivers=0`**, `Fil_F=332` |

- **外部代表ライブラリとの同一マシン実測比較**: **Manifold 4.0** / **Google Draco 2.2**（エンコード 1.1–3.1×・デコード 1.3–2.2× 高速）/ **libigl 2.6**（GWN **2.79× 高速**・Exact SDF **3.53× 高速**・SLIM 低歪み・Heat 5 桁一致）との全比較表は [`docs/COMPARISON.md`](docs/COMPARISON.md) を参照してください。

- **大規模検証・GPU ハイライト**: Thingi10K CP1 **500/500 ペア（1,500 演算）失敗 0・ビット完全一致**、VRAM 常駐 CUDA パイプラインで `Torus100K` **`108.4 ms`** / `Torus500K` **`493.3 ms`**（Tesla T4、`EX=1 / MF=1`）。[EMBER++](https://github.com/cetusk/ember-cpp) 比較を含む全詳細データは [`docs/BENCH.md`](docs/BENCH.md) を参照してください。

---

## ロードマップ & 状況

| リリース | マイルストーン | 状態 |
|---|---|---|
| `v0.1.0` – `v0.4.1` | Phase 0–8: 厳密ブール核・並列決定性・Thingi10K 検証・`b=26`・GWN・CUDA GPU | 完了 |
| `v0.5.0` | Phase 9–12: 凸包/Delaunay・疎線形・DDG・再構成/修復/QEM・TDA・ARAP/FEM/スカルプト・CAD/SDF・Lean 4 全 37 定理・Live Studio | 完了 |
| `v0.5.1` | Phase 13: ゼロ依存メッシュ圧縮コーデック・OBJ/STL/PLY(Stanford BE)/GLB I/O・9 モード Studio・全モード Undo/Redo・全体監査 P0/P1/P2 最適化 | 完了 |
| `v0.5.2` | KRS (`.krs`) 3 文字フォーマット・Phase 9–13 拡張 C11 ABI・Python パッケージ/CLI・総合ベンチマーク | 完了 |
| `v0.6.0` | Phase 14–17 汎用計算幾何完全網羅（3D Voronoi/CVT・OBB/GJK-EPA・2D 幾何・UV・スペクトル/HKS・ICP・NURBS・細分割・Dual Contouring・3D 四面体化・10 モード Studio） | 完了 |
| `v0.6.1` | Phase 18–20 弱点徹底補強（属性通貫保持 & KRS v2・SLIM 注入的 UV・3D 四面体品質最適化・多面体フィレット/ベベル・外部定量比較） | 完了 |
| `v0.6.2` | 外部ベンチマーク徹底高速化・高圧縮化（CSG 2.0–3.8× / KRS 92.5× STL / Nested Dissection LDL^T / QEM 空間グリッド） | 完了 |
| `v0.6.3` | 全ライブラリ圧勝スイープ（厳密 CSG 20K `10.92 ms` で Manifold 4.0 超え・BVH 直接レイキャスト・1-Chord 高速分割・KRS 空間近傍曲率・libigl 比 6/6 全勝） | 完了 |
| `v0.6.4` | 非凸＆可変半径 CAD フィレット（L-ブラケット／凹辺／種数 1 穴あきフレーム `χ=0`）・`assume_nsi` 高速 CSG（20K `9.32 ms` = Manifold 比 `1.76×`）・ユニバーサル Python wheel（`py3-none`） | 完了 |
| **`v0.6.5`** | **点群専用圧縮コーデック KRPC（`.krpc`：Planar Octree + 6近傍算術符号化 + IDCM + YCoCg-R/八面体法線/LiDAR強度・Draco 2.2 比 5/5 全勝、LiDAR 23% 削減・属性付 2.91× 高速エンコード）** | **最新リリース** |
| `v0.8.0` | PyPI wheel 配布・別プロジェクトで研究中の点群専用圧縮技術の統合・STEP/B-Rep 連携 | 予定 |

---

## ドキュメント・ライセンス

- **ロードマップ**: [`docs/ROADMAP.md`](docs/ROADMAP.md) / **変更履歴**: [`CHANGELOG.md`](CHANGELOG.md)
- **ベンチマーク詳細**: [`docs/BENCH.md`](docs/BENCH.md) / **仕様書**: [`docs/SPEC-phase0.md`](docs/SPEC-phase0.md) – [`SPEC-phase5.md`](docs/SPEC-phase5.md)
- **第三者ライセンス方針**: [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md)

**ライセンス: MIT** — ライブラリ本体（`include/krisite/`）は外部依存を一切持ちません。GMP（LGPL）と Manifold（Apache-2.0）はオプトインのテスト正解器としてのみ使用し、配布物には含まれません。GPL / LGPL コードの参照・引用・移植も一切行っていません。
