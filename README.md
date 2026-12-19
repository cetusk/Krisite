*[English version here](README_en.md)*

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/krisite-logo-dark.svg">
    <img src="assets/krisite-logo.svg"
         alt="Krisite — exact, plane-based geometry for point clouds and meshes"
         width="711">
  </picture>
</p>


# Krisite — exact, plane-based geometry for point clouds and meshes

`Krisite` は 3D データを扱う C++20 ヘッダオンリーライブラリです。
最終目標は点群圧縮・メッシュ化・厳密ブール演算の統合です。

**固定幅整数の厳密演算による、平面の側・向き・交差の判定です**（浮動小数点や許容誤差を使わない）。

現在は **Phase 0–13（厳密ブール核・CUDA GPU・3D 凸包/Delaunay・疎線形ソルバ・DDG・点群再構成/修復/QEM・TDA/パーシステントホモロジー・ARAP/弾塑性 FEM/スカルプト・精密 CAD・Exact SDF/ACD・厳密メッシュ圧縮コーデック KRS (`.krs`)・OBJ/STL/PLY/glTF I/O・拡張 C11 ABI / Python パッケージ＆CLI、Lean 4 全 37/37 定理証明済）** を完了しています（`v0.5.2`）。

> **Live Browser Demo（ゼロインストール WASM + WebGL2）**: https://cetusk.github.io/Krisite/demo/
> 3D ソリッドのクリック彫り込み／溶着 CSG・直接ドラッグ ARAP 変形・NSI 自動修復クレイ造形・3D Alpha Complex パーシステンスバーコード・Exact SDF プローブをブラウザ上でリアルタイム体験できます。
現在地は [`docs/ROADMAP.md`](docs/ROADMAP.md) が唯一の情報源です。

## いま提供しているもの

| 層 | 内容 | 仕様 |
|---|---|---|
| `arith/` | 固定幅の厳密整数演算（動的確保なし・例外なし・グローバル状態なし） | [`SPEC-phase0.md`](docs/SPEC-phase0.md) |
| `geom/` | 平面ベース幾何述語。**幅を型で表す**ので上界超過がコンパイル時に防がれる | [`SPEC-phase0.md`](docs/SPEC-phase0.md) |
| `mesh/` `octree/` `csg/` | 厳密ブール演算（$\cup$ / $\cap$ / $\setminus$、**$n$ 項**）、位相検査、適応分割、局所 BSP、**接触の分裂**（辺のまわりの角度順による組の決定を含む）、WNV による分類、**退化三角形を作らない三角形化**、入口の凸分割 | [`SPEC-phase1.md`](docs/SPEC-phase1.md) 〜 [`SPEC-phase3.md`](docs/SPEC-phase3.md) |
| `par/` | 永続スレッドプール。**出力はスレッド数に依らずビット単位で同一** | [`SPEC-phase4.md`](docs/SPEC-phase4.md) |
| `gwn/` | 実数値一般化巻き数（`MeshGwn` / `PointCloudGwn`）。開曲面・欠損メッシュ・法線付き点群を 2 次多重極展開で高速評価 | [`ROADMAP.md`](docs/ROADMAP.md) |
| `codec/` `io/` | ゼロ依存厳密メッシュ圧縮コーデック **KRS (`.krs`)**（Edgebreaker + Parallelogram + rANS、最大 35.8× vs STL）＆ OBJ/STL/PLY（Stanford BE 対応）/glTF `.glb` I/O | [`ROADMAP.md`](docs/ROADMAP.md) |
| `krisite_c.h` / `python/` | 外部依存 0 の純 C11 ABI（`libkrisite_c`）・Python パッケージ（`pip install .` 対応）・CLI（`python -m krisite info / convert / seal / simplify`） | [`ROADMAP.md`](docs/ROADMAP.md) |

## 使い方

```cpp
#include <krisite/krisite.hpp>

using namespace krisite::geom;

IPoint a{0, 0, 0}, b{100, 0, 0}, c{0, 100, 0}, d{7, 9, 3};

// 三角形の支持平面（法線と d のビット幅は b から自動導出される）
PlaneD pl = plane_from_triangle(a, b, c);

int s = side(pl, d);          // -1 / 0 / +1、厳密
int o = orient3d(a, b, c, d); // 同上

// 3 平面の交点は座標を持たず、同次座標の構成点として表現される
HPointD v = intersect3(pl, other1, other2);
int s2 = side(pl, v);         // 除算なしで厳密に判定
```

ブール演算も同じ厳密性の上に乗っています。

```cpp
#include <krisite/csg/soup_boolean.hpp>  // n 項の boolean（PolySoup 経路）
#include <krisite/csg/to_mesh.hpp>
#include <krisite/par/thread_pool.hpp>

using namespace krisite;

mesh::TriMesh A = /* 整数座標の閉じた向き付き三角メッシュ */, B = /* 同上 */, C = /* 同上 */;

par::ThreadPool pool(8);
csg::BoolOptions opt;
opt.depth = 6;                 // 八分木の深度。実行時パラメータで、意味論には影響しない
opt.threads = 8;
opt.pool = &pool;              // **プールは持ち回してください**（生成は高い）

// 中間結果を丸めません（型が CSG について閉じる）
csg::PolySoup s = csg::boolean(csg::from_mesh(A), csg::from_mesh(B), csg::BoolOp::Union, opt);
s = csg::boolean(s, csg::from_mesh(C), csg::BoolOp::Difference, opt);   // (A ∪ B) \ C

assert(s.source_count() == 3);                // 入力 3 枚がそのまま残っている
assert(s.sources[0].vertices == A.vertices);  // 1 ビットも変わっていない

csg::ToMeshOptions tm;
tm.threads = 8;
tm.pool = &pool;               // 出口にも渡さないと 1 スレッドで回ります
const csg::SoupMesh out = csg::to_mesh(s, tm);  // 縫合・T 解決・分裂・三角形化はここだけ
```

`PolySoup` が持つのは**第 0 世代の入力メッシュそのもの**（`sources`）と、
**指示関数の式木**（`indicator`）です。分類は各点の巻き数ベクトル
$\mathbf{w} \in \mathbb{Z}^n$ に指示関数を適用して行うので、
$(A \cup B) \setminus B = A \setminus B$ のように**同じ曲面を 2 度跨ぐ連鎖**も書けます。
**ビット幅は連鎖で伸びません** — CSG は新しい平面を作らないので、
構成点は何段重ねても「入力平面から 3 枚を選んだ交点」のままです。

## 設計の要点

### 平面も点も同次 4 元ベクトル

平面は `[a, b, c, d]` として **`N·x + d = 0`**（`d = -N·p₁`）、
構成点は `[x, y, z, w]`（実座標は `V/w`）。この流儀により `side` は

```
sign(w) · sign(a·x + b·y + c·z + d·w)
```

という**単一の 4 次元内積**になります。射影双対性が型にそのまま現れ、プリミティブが一つ減ります。

### 型でビット幅を表現する

```cpp
template <std::size_t N, std::size_t M>
fixed_int<N + M> mul(const fixed_int<N>&, const fixed_int<M>&) noexcept;
```

述語の式を書いた時点で必要なリム数がコンパイル時に確定し、オーバーフローが型で防がれます。
リム数を数値リテラルで書く場所は `include/krisite/geom/widths.hpp` の 1 箇所だけです。

### 並列化しても出力は 1 ビットも変わりません

**決定性は要求であって副産物ではありません。** 各タスクは自分の添字のスロットにだけ書き、
結合は添字順に行います。**逐次実装（`threads = 1`）がそのまま完全な正解器**になるので、
検証が「体積と位相が一致」ではなく**「バイト列が一致」**という最も強い形になります。

## ビルド

C++20。GCC 13+ / Clang 16+ / MSVC 2022+。ヘッダオンリーなので `include/` を通すだけでも使えます。

```bash
cmake -B build -G Ninja \
  -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DKRISITE_CHECKED_ARITH=ON \
  -DKRISITE_BUILD_TESTS_WITH_GMP=ON
cmake --build build
ctest --test-dir build --output-on-failure
```

### CMake オプション

| オプション | 既定 | 意味 |
|---|---|---|
| `KRISITE_COORD_BITS` | **26** | 入力座標のビット幅 `b`（既定 26。64bit Morton 用途等は `21` も指定可） |
| `KRISITE_CHECKED_ARITH` | Debug で ON | 全演算のオーバーフロー検査（`NDEBUG` とは独立に効きます） |
| `KRISITE_BUILD_TESTS` | ON | テストのビルド |
| `KRISITE_BUILD_TESTS_WITH_GMP` | **OFF** | GMP 差分テスト（LGPL、テスト専用） |
| `KRISITE_BUILD_TESTS_WITH_MANIFOLD` | **OFF** | Manifold 正解器（Apache-2.0、テスト専用） |
| `KRISITE_BUILD_MUTANTS` | OFF | 変異テスト |
| `KRISITE_DEFAULT_ADAPTIVE` | OFF | ブール演算の既定を適応分割にする |
| `KRISITE_DEFAULT_THREADS` | 1 | `BoolOptions::threads` の既定 |
| `KRISITE_BUILD_BENCH` | OFF | ベンチマークのビルド |
| `KRISITE_BUILD_EXAMPLES` | OFF | 利用例（`examples/basic_boolean.cpp`）のビルド |
| `KRISITE_BUILD_C_API` | OFF | C ABI 共有ライブラリ（`krisite_c.h` / `libkrisite_c`・Python `ctypes` 用）のビルド |
| `KRISITE_ENABLE_CUDA` | **OFF** | オプションの CUDA GPU バックエンド（`nvcc` 必須、`--fmad=false`、CPU とビット完全一致） |
| `KRISITE_INSTALL` | トップレベル時 ON | ヘッダオンリーパッケージのインストールターゲットを生成 |

### プラットフォーム検証は CI で行います

Linux(GCC/Clang) / macOS(Apple Silicon) / Windows(MSVC) × `b = 21, 26` のマトリクスは
[`.github/workflows/ci.yml`](.github/workflows/ci.yml) が正です。
可搬経路・UBSan/ASan・GMP 差分・Manifold 正解器・変異テスト・ThreadSanitizer・
並列モード・$n$ 項経路・ベンチマークを回します。運用の方針は
[`docs/ROADMAP.md`](docs/ROADMAP.md)「CI の方針」が正です。

## ドキュメント

| ファイル | 内容 |
|---|---|
| [`docs/ROADMAP.md`](docs/ROADMAP.md) | **現在地とフェーズの全体像。まずここを読む** |
| [`docs/CONTRACTS.md`](docs/CONTRACTS.md) | **確定した契約の索引。** 5 つの仕様書を辿らずに済む 1 枚 |
| [`docs/HANDOVER.md`](docs/HANDOVER.md) | **引き継ぎ用の現在地。** 記録の読み方と、判断待ちの一覧 |
| `docs/SPEC-phase<N>.md` | 各フェーズの仕様（**仕様が正**） |
| `docs/IMPL-phase<N>.md` | 各フェーズの実装ノート（判断と根拠、外した仮説の記録） |
| [`docs/IMPL-v2.md`](docs/IMPL-v2.md) | **2 人目の実装担当の記録**（2026-09-07 以降） |
| [`docs/DESIGN-phase5-hotspots.md`](docs/DESIGN-phase5-hotspots.md) | Phase 5 の性能の検討ログ（手法の比較） |
| [`docs/RESEARCH-perf.md`](docs/RESEARCH-perf.md) | 文献の性能主張と、その前提が Krisite に当てはまるかの検証 |
| [`docs/PERF.md`](docs/PERF.md) | 費用モデルと、測定の作法 |
| [`docs/DECISION-core-contract.md`](docs/DECISION-core-contract.md) | 中核の契約（$n$ 項・WNV・中核と後処理の分離）を決めた経緯 |
| [`docs/LOG-phase3-design.md`](docs/LOG-phase3-design.md) | Phase 3 の仕様を決めるまでの議論ログ |
| [`docs/LOG-phase5-checkpoints.md`](docs/LOG-phase5-checkpoints.md) | Phase 5 のチェックポイントの記録 |
| [`docs/BENCH.md`](docs/BENCH.md) | **ベンチマークと実測値**（Thingi10K・[EMBER++](https://github.com/cetusk/ember-cpp) 比較を含む。数値はここが正） |
| [`CHANGELOG.md`](CHANGELOG.md) | リリースノート（`v0.1.0`） |
| [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md) | 第三者コンポーネントの扱いと、それを機構で保証する仕組み |
| [`docs/STYLE.md`](docs/STYLE.md) | コーディング規約 |
| [`assets/BRAND.md`](assets/BRAND.md) | ロゴとテーマカラーの定義 |

## ライセンス

**MIT。** この制約は他のすべてに優先します。

ライブラリ本体（`include/krisite/`）は外部依存を一切持ちません。GMP（LGPL）と
Manifold（Apache-2.0）は**テストの正解器としてのみ**使い、既定では無効です。
配布物には含まれません。詳細は
[`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md)。

**GPL / LGPL のコード（CGAL、Indirect_Predicates、OpenMeshCraft、VCGlib 等）は
参照・引用・移植していません。**

## ロードマップ

| Phase | 内容 | 状態 |
|---|---|---|
| 0 | 固定幅厳密整数 + 平面ベース述語 | 完了（2026-08-26） |
| 1 | 出力抽出の最小検証（固定深度分割、単スレッド） | 完了（2026-08-27）**続行を決定** |
| 2 | 適応分割・構成点の保持・意味論の確定 | 完了（2026-08-28） |
| 3 | 中核の再設計（$n$ 項、WNV、局所 BSP、凸分割。単スレッド） | 完了（2026-08-29） |
| 4 | 並列化（中核 + 出口。**決定性を要求**） | 完了（2026-08-29） |
| **5** | **実データ検証（Thingi10K）・全体最適化・性能目標** | **完了（2026-12-15、`v0.1.0`）** |
| **6 (`v0.2.0`)** | 実用ライブラリ化（`b=26` 既定・`quantize.hpp`・API 刷新・`slice`/内外判定/`split_shells`・`examples/`） | **完了（2026-12-16、`v0.2.0`）** |
| **7 (`v0.3.0`)** | 出力メッシュ品質・エコシステム（共平面再併合・Snap rounding・C API / Python・`DenseLeaf` 最適化） | **完了（2026-12-16、`v0.3.0`）** |
| **8 (`v0.4.0`)** | 幾何核の応用派生（GWN：開曲面メッシュ・法線付き点群向け実数値一般化巻き数） | **完了（2026-12-16、`v0.4.0` 準備完了）** |

### Phase 5 完了結果（2026-12-15、`v0.1.0`）

- **Thingi10K 実データ検証（`b=21, d=6, t=8, verify_delta=1`）**:
  - **CP1（全 500 対・1,500 演算）**: **500/500 成功・失敗 0・停止 0・500/500 ビット完全一致**、総所要時間 **37.2 分**（最適化前 140.3 分から **3.77× 短縮**）。
  - **CP2b / CP3**: 基準 295/295 成功ログに対し、最新版で各層化 15 対（頂点細分修復ケース含む）が **15/15 成功・15/15 ビット完全一致**。
  - **CP4 本番計測（層化 50 対・検算 OFF・Union・Colab 4 物理コア / 8 vCPU）**: 中核 `boolean` **p50 = 436.9 ms**、出口 `to_mesh` **p50 = 153.3 ms**、検算 ON/OFF 比 `1.00–1.10×`。

### Krisite vs [EMBER++](https://github.com/cetusk/ember-cpp) 比較

[EMBER++](https://github.com/cetusk/ember-cpp) は Krisite の先行研究・ベンチマーク基準として開発した別リポジトリです。両者の設計・出力範囲および同一 VM 上の CPU 比較結果は以下のとおりです（全表・`t=1` 条件は [`docs/BENCH.md`](docs/BENCH.md)）。

#### 設計・出力範囲の比較

| 項目 | Krisite (`v0.1.0`) | [EMBER++](https://github.com/cetusk/ember-cpp) (`v0.1.0`) |
|---|---|---|
| 位置づけ | 主開発対象（厳密 3D 幾何核） | 先行研究・ベンチマーク基準実装（別プロジェクト） |
| 形態・依存 | C++20 ヘッダオンリー、外部依存 0（MIT） | C++20 ライブラリ + C API（MIT） |
| 演算核 | 固定幅厳密整数・平面ベース・$n$ 項 WNV 閉包 | 固定幅厳密整数・平面ベース・八分木局所配置 |
| 並列決定性 | `t=1 == t=N` ビット完全一致（TSan 0 競合） | CPU 並列対応 |
| 出力メッシュ | T 頂点解決・接触分裂・頂点細分修復済みの **厳密多様体インデックス付きメッシュ** | **扇三角形化スープ**（`double` 座標・非多様体修復なし） |
| GPU 対応 | オプションの CUDA GPU バックエンドあり（既定 OFF、`EX=1` ビット完全一致） | オプションの CUDA GPU バックエンドあり |

#### 同一 VM ベンチマーク比較（CPU `t=8`、同一整数入力、Union、3 回中央値）

※ Colab CPU High-RAM（8 vCPU / 4 物理コア、`g++ 13.3.0 -O3 -DNDEBUG -ffp-contract=off -pthread`）。**スープ比**（Krisite `bool` vs EMBER++ `compute`）が同一範囲の比較、**合計比**は Krisite（多様体抽出込み）vs EMBER++（扇三角形化スープ）の比較です。

| ケース | 入力面数 | Krisite `bool`（スープ） | Krisite 合計（多様体） | EMBER++ `compute`（スープ） | EMBER++ 合計（スープ） | スープ比 (E/K) | 合計比 (E/K) | 体積相対誤差 | Krisite 位相 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Box2_12+12` | 24 | **0.7 ms** | **1.0 ms** | 5.4 ms | 5.5 ms | **7.71×** | **5.50×** | `0.0e+00` | MANIFOLD |
| `Sphere8K_4K+4K` | 7,920 | **82.9 ms** | **135.4 ms** | 224.6 ms | 231.0 ms | **2.71×** | **1.71×** | `2.1e-15` | MANIFOLD |
| `Torus20K_10K+10K` | 20,000 | **216.8 ms** | **355.6 ms** | 799.7 ms | 816.7 ms | **3.69×** | **2.30×** | `2.0e-15` | MANIFOLD |
| `Torus50K_d6_NSI` | 51,200 | **972.5 ms** | **1,395.2 ms** | 2,114.0 ms | 2,159.0 ms | **2.17×** | **1.55×** | `2.0e-14` | MANIFOLD |
| `Torus50K_adapt` | 51,200 | **445.8 ms** | **752.4 ms** | 2,165.5 ms | 2,190.5 ms | **4.86×** | **2.91×** | `1.6e-14` | MANIFOLD |
| `Torus100K_adapt` | 100,000 | **750.6 ms** | **1,307.8 ms** | 4,781.2 ms | 4,843.8 ms | **6.37×** | **3.70×** | `4.8e-15` | MANIFOLD |
| `DenseLeaf_6.4K` (NSI=0) | 12,800 | **249.1 ms** | 461.7 ms | 383.3 ms | 392.6 ms | **1.54×** | 0.85× | `9.5e-15` | MANIFOLD |
| `Chain3_(A∪B)\C` | 23,960 | **541.0 ms** | **751.3 ms** | 2,031.1 ms | 2,090.8 ms | **3.75×** | **2.78×** | `5.5e-15` | MANIFOLD |


#### 同一 VM ベンチマーク比較（GPU Tesla T4 + 2 vCPU、同一整数入力、3 回中央値）

※ Colab Tesla T4（`sm_75`, CUDA 13.0, `--fmad=false`, 2 vCPU）。全 7 ケースで Krisite GPU == CPU ビット完全一致（`EX=1`）かつ閉じた 2-多様体（`MF=1`）。詳細（`from_mesh`・CPU 基準値含む）は [`docs/BENCH.md`](docs/BENCH.md)。

| ケース | 入力面数 | Krisite GPU `bool` | Krisite GPU 合計（多様体） | GPU/CPU 倍率 (`bool`/合計) | EMBER++ GPU `compute` | EMBER++ GPU 合計（スープ） | GPU 比 E/K (`スープ`/合計) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Box2_12+12` | 24 | **0.9 ms** | **1.3 ms** | 1.05× / 1.01× | 5.9 ms | 5.9 ms | **6.22× / 4.40×** |
| `Sphere8K_4K+4K` | 7,920 | **121.5 ms** | **219.7 ms** | **2.78× / 2.00×** | 347.9 ms | 375.6 ms | **2.86× / 1.71×** |
| `Torus20K_adapt` | 20,000 | **365.5 ms** | **597.4 ms** | **2.74× / 2.18×** | 705.1 ms | 752.3 ms | **1.93× / 1.26×** |
| `Torus50K_adapt` | 51,200 | **696.5 ms** | **1,135.5 ms** | **2.52× / 2.03×** | 2,077.3 ms | 2,138.9 ms | **2.98× / 1.88×** |
| `Torus100K_adapt` | 100,000 | **1,176.7 ms** | **1,987.5 ms** | **2.50× / 1.96×** | 4,243.2 ms | 4,346.3 ms | **3.61× / 2.19×** |
| `DenseLeaf_6.4K` | 6,144 | 459.6 ms | 500.2 ms | 1.10× / 1.10× | **94.5 ms** | **108.9 ms** | 0.21× / 0.22× |
| `Chain3_(A∪B)\C` | 23,960 | **866.2 ms** | **1,240.9 ms** | **2.85× / 2.34×** | 1,812.4 ms | 1,899.3 ms | **2.09× / 1.53×** |

> **周辺領域の分離方針**: 点群・メッシュ I/O（PLY / PCD / LASzip 等）、点群コーデック（`.kris` / G-PCC）、サーフェス再構成（Manifold DC 等）は Krisite 本体（0 依存 MIT 厳密幾何核）とは別プロジェクトとして切り出す方針です。詳細は [`docs/ROADMAP.md`](docs/ROADMAP.md)。

> `v0.1.0` 以前の Phase 5 経過記録・GMP 診断の詳細は [`docs/archive/ROADMAP-v0.1.0-history.md`](docs/archive/ROADMAP-v0.1.0-history.md)・[`docs/LOG-phase5-checkpoints.md`](docs/LOG-phase5-checkpoints.md)・[`docs/evidence/gmp_diag_r1/`](docs/evidence/gmp_diag_r1/README.md) に保全しています。

## 参考文献

| 略称 | 文献 |
|---|---|
| **EMBER** | Trettner, Nehring-Wirxel, Kobbelt. *EMBER: Exact Mesh Booleans via Efficient & Robust Local Arrangements.* ACM TOG 41(4), SIGGRAPH 2022. |
| **OEBSP** | Nehring-Wirxel, Trettner, Kobbelt. *Fast Exact Booleans for Iterated CSG using Octree-Embedded BSPs.* CAD 135, 2021. |
| **FARMA** | Cherchi, Livesu, Scateni, Attene. *Fast and Robust Mesh Arrangements using Floating-point Arithmetic.* ACM TOG 39(6), 2020. |
| **Levy24** | Bruno Lévy. *Exact predicates, exact constructions and combinatorics for mesh CSG.* arXiv:2405.12949. |
| **Shewchuk97** | Shewchuk. *Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates.* DCG 18(3), 1997. |

**参考文献は設計の出発点であり、EMBER / OEBSP の本文は Phase 3 の直前まで入手して
いません。** 精読したあとに取り入れた考え方と、自分で導いたものとの差分は
[`docs/LOG-phase3-design.md`](docs/LOG-phase3-design.md) に記録しています。
