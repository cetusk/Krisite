# Krisite ロードマップ

**現在地はここが唯一の情報源です。** 各フェーズの詳細仕様は `docs/SPEC-phase<N>.md`、次世代アーキテクチャの形式証明・理論書は [`formal/lean/KrisiteNextGenProofs.lean`](../formal/lean/KrisiteNextGenProofs.lean) / [`docs/THEORY-nextgen-exact.md`](THEORY-nextgen-exact.md)、実測値は [`docs/BENCH.md`](BENCH.md) を参照してください。
`v0.1.0`（Phase 0–5）までの全経過ログは [`docs/archive/ROADMAP-v0.1.0-history.md`](archive/ROADMAP-v0.1.0-history.md) に保全しています。

---

## 現在地（2026-12-18 · `v0.5.0` 完了）

> **`v0.1.0`〜`v0.5.0`（Phase 0–12 ＋ 総合計算幾何エンジン ＋ ブラウザ WASM Live Demo Studio）全完了・全 28/28 CI PASS！** ブラウザ体験: https://cetusk.github.io/Krisite/demo/
> - **CI**: 全 **28/28 ジョブ PASS**（Linux GCC/Clang・macOS arm64・Windows MSVC、`b=21 / b=26`、GMP 差分、Manifold 正解器、TSan 0 競合、ASan/UBSan、変異テスト、可搬経路、パッケージ配布スモーク、`clang-format 22.1.8` 0 違反）。
> - **次世代厳密ブール（Step 1–3, `140bc1a`）**:
>   - 衝突局所化厳密エンジン ＋ 3-Tier ハイブリッド厳密頂点（`IPoint` / 2-limb 128-bit `LPI` / `TPI`）＋ 適応型 `Auto` ルーター（`DenseLeaf` は `Octree+GPU` へ自動委譲）＋ VRAM 常駐 CUDA 3 カーネル。
>   - **Tesla T4 実測（`b=26`・全件 `EX=1` / `MF=1`）**: `Torus100K` **`108.4 ms`**（Octree+T4 GPU 比 **36.56×**）、**`Torus500K`（51.2 万三角形）`493.3 ms`**。
>   - **形式証明**: **Lean 4.37.0** にて全 **37/37 定理**（NextGen 16 + Phase 9 9 + Phase 10 4 + Phase 11 4 + Phase 12 4）を **0 `sorry`・0 独自公理・0 警告**で機械証明済み。
> - **次期目標**: 厳密ブール核の完成を土台に、**「途中でメッシュが壊れない・処理落ちしない・フリーズしない」総合 3D 計算幾何エンジン**として **Phase 9〜12 を統合した `v0.5.0`**、続いて **Phase 13（圧縮コーデック・エコシステム）の `v0.6.0`** を開発します。

---

## 完了済みフェーズ（`v0.1.0`〜`v0.5.0` · Phase 0–12 全完了）

| Phase | 内容 | 状態 |
|---|---|---|
| 0 | 固定幅厳密整数（`arith/`）+ 平面ベース幾何述語（`geom/`） | 完了（2026-08-26） |
| 1 | 出力抽出の最小検証（固定深度分割、単スレッド） | 完了（2026-08-27） |
| 2 | 適応分割・構成点の保持・意味論の確定 | 完了（2026-08-28） |
| 3 | 中核の再設計（$n$ 項・WNV・局所 BSP・凸分割） | 完了（2026-08-29） |
| 4 | 並列化（永続 `ThreadPool`・`t=1 == t=N` ビット完全決定性） | 完了（2026-08-29） |
| 5 | Thingi10K 実データ検証・全体最適化（Step 2〜4）・性能目標 | **完了（`v0.1.0`）** |
| 6 準備 | オプション CUDA GPU バックエンド（`KRISITE_ENABLE_CUDA`、4 ステージ厳密 GPU 化） | **完了（PR #95）** |
| 6 | 実用ライブラリ化（`b=26` 既定・`quantize.hpp`・公開 API・`query.hpp`・配布 CI） | **完了（`v0.2.0`）** |
| 7 | 出力品質とエコシステム（共平面再併合・Snap rounding・C11 ABI/Python・DenseLeaf 最適化） | **完了（`v0.3.0`）** |
| 8 | 実数値一般化巻き数（`krisite/gwn/`: 開曲面メッシュ・法線付き点群・2 次多重極展開） | **完了（`v0.4.0`）** |
| v0.4.1 | CPU + CUDA GPU 全体最適化（述語最大 10.32×・2 パス動的 GPU multicut・fb 0.00%） | **完了（`v0.4.1`, PR #100）** |
| Next-Gen Step 1–3 | 位相巻き数伝播・衝突局所化・3-Tier LPI・適応 `Auto` ルータ・VRAM 常駐 CUDA・Lean 4 全 16 定理 | **完了（PR #101–#103, `140bc1a`）** |
| 9A–9B | 厳密 `incircle`/`insphere`/`SoS`・3D 凸包・3D Delaunay・疎線形ソルバ（LDLT/PCG）・DDG（曲率/Heat 測地線） | **完了（`v0.5.0`, PR #104）** |
| 10 | 無向き点群 GWN 再構成・3D Alpha Shape・厳密修復・Biharmonic 穴埋め・特徴保存リメッシュ・NSI 保証 QEM | **完了（`v0.5.0`, PR #106）** |
| 11 | 単体ホモロジー（$\mathbb{Z}_2/\mathbb{Z}_p$）・Tree–Cotree $2g$ 基底・パーシステントホモロジー・Bottleneck/Wasserstein | **完了（`v0.5.0`, PR #106）** |
| 12 | ARAP/MVC/弾塑性 FEM・NSI 自動修復スカルプト・精密 CAD（Extrude/Revolve/Loft/Sweep/Offset/Shell/Chamfer）・Exact SDF/ACD | **完了（`v0.5.0`, PR #106）** |
| Live Demo Studio | Emscripten WASM + WebGL2 全 8 モード（Direct-Touch 3D 彫り込み/ARAP/スカルプト/TDA バーコード/SDF プローブ） | **公開中（PR #105–#107）** |

---

## 3 層モジュール設計と品質保証憲章（`v0.5.0` 以降）

Krisite は機能を総合計算幾何エンジンへ拡張しても、**MIT ライセンス・外部依存ゼロ（純 CPU 時ヘッダオンリー）** の純度と、厳密核を土台とした **3 大品質保証** を貫きます。

### 3 層アーキテクチャ
1. **Layer 1: Exact Core（厳密整数・形式証明対象）**
   - `arith/`・`geom/`（+ `incircle`/`insphere`/`convex_hull`）・`csg/`・`delaunay/`（3D 厳密 Delaunay/Voronoi/CDT3D）・`tda/`（ホモロジー・パーシステントホモロジー）
   - すべての述語・位相決定が固定幅厳密整数で閉じ、Lean 4 / GMP 差分テストで証明・検証される。
2. **Layer 2: Exact-Certified Variational / Modeling（数値最適化 ＋ Layer 1 厳密検証）**
   - `linalg/`（ゼロ依存疎線形ソルバ）・`ddg/`（離散微分幾何）・`gwn/`（既存）・`remesh/`・`repair/`・`reconstruct/`・`deform/`
   - 連続最適化・FEM・再構成は高速な浮動小数点＋並列/GPU 計算で行いつつ、**Layer 1 の厳密トポロジー検査・自己交差検出・局所厳密ブール修復により「壊れない」出力を保証**する。
3. **Layer 3: Ecosystem（`v0.6.0` / 別リポまたはオプションパッケージ）**
   - `krisite-codec`（メッシュ/点群圧縮コーデック）・`krisite-io`（OBJ/STL/PLY/glTF 等）・Python wheel / WASM。

### 3 大品質保証（厳密核があるからこそ実現できる強み）
- **① メッシュが壊れない（Zero Topology Corruption）**: 変形・簡略化・穴埋め・再構成の全経路で `check_topology`（閉 2-多様体 `MF=1`）・`verify_nsi`（非自己交差）・Link Condition を厳密検証し、自己交差発生時は局所厳密ブールで自動外皮抽出・修復する。
- **② 処理落ちしない（Predictable Complexity & GPU）**: BVH・局所更新・適応 `Auto` ルーター・永続スレッドプール・オプション CUDA GPU により、大規模データでも $O(N \log N)$ / 局所 $O(K)$ の予測可能な応答性を維持する。
- **③ フリーズしない（Guaranteed Termination & Bounded Fallback）**: CDT3D・リメッシュ・線形ソルバ・弾塑性 FEM・TDA フィルトレーションのすべてに厳密停止条件・反復上限・単調収束・決定的フォールバックを設計し、退化入力や極薄スリバーで無限ループ・NaN 発散・ハングを一切起こさない。

---

## 次期ロードマップ：`v0.5.0`（Phase 9〜12 統合）＆ `v0.6.0`（Phase 13）

### `v0.5.0`：総合 3D 計算幾何エンジン（Phase 9〜12 統合リリース）

#### Phase 9：共通土台の確立（幾何核の第 2 の柱 ＋ 数値基盤）
- **Phase 9A（Layer 1: Exact Core）**:
  - 厳密 `incircle` / `insphere` 述語（`geom/widths.hpp` でビット幅を先行導出、FP64 誤差上界フィルタ＋固定幅整数フォールバック＋GMP 差分テスト＋Lean 4 ビット幅証明）。
  - **厳密 3D 凸包（`geom/convex_hull.hpp`）** および **厳密 3D Delaunay 三角形分割・ボロノイ図・制約付き四面体メッシュ生成（`delaunay/`）**（退化・共球・共平面入力で必ず終了し非反転四面体を保証）。
- **Phase 9B（Layer 2: Numerical Backbone）**:
  - **ゼロ依存疎線形ソルバ（`linalg/`）**: CSR 疎行列、Simplicial $LDL^T$ / Cholesky（RCM フィル削減順序＋記号/数値分解分離＋半正定値自動正則化）、前処理付き共役勾配法（PCG: Jacobi / $IC(0)$）、有界反復・残差監視・NaN 防護を標準内蔵。
  - **離散微分幾何（`ddg/`）**: 表面トポロジー・1-ring/境界ループ構造、NaN 安全 Cotangent Laplacian・混合 Voronoi 質量行列、ガウス/平均/主曲率、測地線距離（Heat Method）、Harmonic / Biharmonic 補間。
- **Milestone Live Demo 1（GitHub Pages / WASM + WebGL）**:
  - Phase 9 完了の区切りとして、ブラウザで即座に体験できる **「Exact CSG + 3D Convex Hull + 3D Delaunay + Curvature / Heat Geodesics」リアルタイム WASM デモ** を GitHub Pages に公開。

#### Phase 10：図形の補償（修復・補完）・点群面再構成・リメッシング
- **点群からの面再構成（`reconstruct/`）**:
  - 既存 Phase 8 `PointCloudGwn` を直結した **GWN 等値面抽出（Manifold Dual Contouring / Marching Tetrahedra）**（鋭利エッジ保持 QEF・ノイズ/欠損耐性）。
  - **法線なし点群の向き付き法線推定**（Dipole GWN / iPSR 反復最適化）。
  - **厳密 3D Delaunay ベース再構成**（Alpha Shapes / Restricted Delaunay — Phase 9A・Phase 11 と共有）。
- **図形の補償・修復・簡略化（`repair/`, `remesh/`）**:
  - **厳密自己交差解消＆外皮抽出**: `localized_boolean`（`nsi=0`）によるワンパス水密化。
  - **穴埋め＆曲率連続補完**: 最小二面角三角形化 ＋ Biharmonic フェアリング。
  - **欠損・開曲面のソリッド化**: `MeshGwn` $w(x)=0.5$ 等値面と非欠損面の厳密統合。
  - **特徴稜線保持リメッシング**: 厳密ブール後の極薄スリバーを除去し、FEM / 変形向けに良質な三角形メッシュへ変換（鋭角特徴辺を保持）。
  - **非自己交差・多様体保証付き QEM 簡略化**: Link Condition ＋ 局所 `verify_nsi` 検証により、簡略化による自己交差・位相破壊をゼロ保証。

#### Phase 11：計算位相幾何（ホモロジー・トポロジー・パーシステントホモロジー）
- **トポロジー不変量＆単体ホモロジー（`tda/`）**:
  - ベッチ数 $(\beta_0, \beta_1, \beta_2)$・種数 $g$・向き付け可能性・ハンドル/トンネル基底ループ。
  - $\mathbb{Z}_2$（ビットセット高速縮約）および $\mathbb{Z}_p$ / $\mathbb{Z}$ 係数での単体複体ホモロジー。
- **パーシステントホモロジー（Persistent Homology）**:
  - **Vietoris–Rips 複体**（clearing / cohomology / apparent pairs 最適化によるゼロ依存高速計算）。
  - **厳密 3D Alpha Complex**（Phase 9A 厳密 Delaunay 上で構成、格子点・共球点など退化点群でも 100% 厳密）。
  - **Sublevel-set Persistence**（メッシュ上の GWN・曲率・応力場等の臨界点解析）、Persistence Diagram・Bottleneck / Wasserstein 距離。
  - **位相保証付きノイズ修復**: 低 persistence の微小トンネル・空洞を特定して自動手術・簡略化。
- **Milestone Live Demo 2（GitHub Pages / WASM + WebGL）**:
  - Phase 10〜11 完了の区切りとして、**点群面再構成（GWN Dual Contouring / Alpha Shapes）・ワンクリック水密修復・非自己交差 QEM 簡略化・リアルタイム Persistence Diagram / Barcode 探索デモ** を GitHub Pages へ追加公開。

#### Phase 12：3D モデリング & 変形（弾性・非弾性・CAD・空間距離）
- **弾性変形（`deform/`）**:
  - ARAP（As-Rigid-As-Possible）、Biharmonic / Cotangent Laplacian 変形、Cage 変形（Mean Value / Green Coordinates）、四面体弾性 FEM（Corotated Linear / Neo-Hookean、Phase 9A 四面体化＋9B 疎ソルバ直結）。
- **非弾性変形＆スカルプト**:
  - 塑性降伏（von Mises 降伏条件付き弾塑性 FEM）、Dynamic Topology 局所リメッシュ付きスカルプト。
  - **非自己交差自動保証モード**: 大変形後に厳密 `verify_nsi` ＋ 局所厳密ブールで自己貫通を自動解消し、`MF=1` を常時維持。
- **CAD モデリング＆空間クエリ**:
  - Extrude / Sweep / Loft / Revolve、**厳密オフセット / 肉厚付け（Shelling）**、面取り・フィレット（Chamfer / Fillet）。
  - **厳密符号付き距離場（Exact SDF）**（BVH ＋ 厳密巻き数符号）、最小距離・貫通深度クエリ、近似凸分解（ACD）。
- **Milestone Live Demo 3（GitHub Pages / WASM + WebGL）**:
  - Phase 12（`v0.5.0`）の区切りとして、**インタラクティブ弾性/弾塑性変形（ARAP / Biharmonic / FEM）・非自己交差自動保証スカルプト（`MF=1` ON/OFF 比較）・厳密オフセット/肉厚付け・Exact SDF 断面可視化スタジオ** を GitHub Pages で公開。
- **`v0.5.0` リリース完了条件**:
  - Phase 9〜12 全モジュールの C++20 API・C11 ABI・Python バインディング・オプション CUDA GPU 化・Lean 4 形式証明追加・GitHub Pages リアルタイムデモ更新・全プラットフォーム CI 緑・ベンチマーク記録を完了して **`v0.5.0`** を発行。

---

### `v0.6.0`：厳密メッシュ圧縮コーデック & 標準 I/O 統合（Phase 13）

#### Phase 13：メッシュ圧縮（`krisite-codec`）・標準 I/O（`krisite-io`）・Live Demo 4
- **無損失・制御量子化メッシュ圧縮（`krisite-codec` — `KRS` (`.krs`) v1 コンテナ）**:
  - トポロジー圧縮: 任意種数・複数連結成分対応の単一パス Edgebreaker（`C/R/L/E/S/M` 境界ループ手術 + 非多様体/開境界メッシュ自動フォールバック、実測 `1.09–1.72` bit/tri）。
  - 幾何座標圧縮: Krisite の `IPoint`（$b$-bit 固定幅整数格子、ビット完全無損失）および量子化 `Vec3d`（8–26 bit）に対する Parallelogram 予測 ＋ ゼロ依存 32-bit rANS（実測 Binary STL 比 `10.5×–35.8×` 圧縮、IEEE CRC-32 完全性検証付き）。
  - *注記（点群圧縮の切り出し）*: LiDAR 等の点群専用圧縮技術（八分木/Morton・G-PCC 等）は別プロジェクトにて独立研究を進め、成果が固まり次第 Krisite へ統合する方針とします。
- **ゼロ依存標準メッシュ I/O（`krisite-io`）**:
  - OBJ（多角形ファン三角形分割・負インデックス対応）/ STL（Binary & ASCII、厳密頂点ウェルド付き）/ PLY（Binary LE & ASCII、頂点 RGB カラー対応）/ glTF 2.0 Binary（`.glb`）の完全ゼロ依存読み書きアダプタ。
- **Milestone Live Demo 4（GitHub Pages / WASM + WebGL2 — Mode 9: Codec / I/O）**:
  - `krisite-codec` の **圧縮率・bit/tri・量子化誤差ヒートマップ・Edgebreaker 螺旋トラバーサル可視化・`.krs/.glb/.stl/.ply/.obj` 実ファイル出力＆ドラッグ＆ドロップ読込** を GitHub Pages に統合。
- **エコシステム配布（`v0.5.2` で基盤完了 → `v0.6.0` で PyPI 公開）**:
  - 拡張 C11 ABI（Phase 9–13 全露出）・PEP 517 Python パッケージ＆Wheel ビルド基盤（`pyproject.toml` / `setup.py` / `krisite` CLI）・Phase 0–13 総合ベンチマークスイート（`bench/full_suite_bench.cpp`）・全プラットフォーム C ABI テスト（`ctest` + `scripts/smoke_c_python.sh`）を **`v0.5.2`** で整備完了。

---

#### Phase 14–17：汎用計算幾何エンジン完全網羅計画（`v0.6.0` — 完了）
- **Phase 14（空間分割・衝突・包含・2D 厳密幾何 — 完了）**:
  - `include/krisite/voronoi/voronoi3d.hpp`: 3D Clipped Voronoi・重み付き Power Diagram (Laguerre)・Lloyd CVT（体積保存・水密凸セル）
  - `include/krisite/collision/bounding_gjk.hpp`: Welzl 最小包含球・最小体積 OBB（3D 凸包＋2D キャリパー）・GJK 最短距離/EPA 貫通深度・厳密凸 Minkowski 和/差
  - `include/krisite/geom2d/geom2d.hpp`: 2D 凸包・2D Bowyer–Watson Delaunay・2D Clipped Voronoi・2D 平面アレンジメントブール演算（非凸/穴対応）・2D ポリゴンオフセット・穴付きポリゴン三角形分割
- **Phase 15（曲面パラメータ化・スペクトル幾何・厳密測地経路・スケルトン・ICP — 完了）**:
  - Tutte / LSCM / ARAP-UV パラメータ化、Laplace–Beltrami 固有関数・HKS/WKS 形状記述子、厳密最短測地経路、Mean Curvature Flow スケルトン、剛体 ICP 位置合わせ
- **Phase 16（パラメトリック曲線曲面・細分割・シャープ特徴抽出・境界適合四面体 — 完了）**:
  - NURBS / B-Spline 曲線曲面、Loop / Catmull-Clark 細分割曲面、QEF Dual Contouring、境界適合 3D 四面体メッシュ生成
- **Phase 17（全面統合 & `v0.6.0` — 完了）**:
  - Phase 14–16 全機能の C11 ABI / Python / 10 モード Live Studio（`10. Geo Lab`）・全 16 エンジン総合ベンチマークへ統合完了。

#### Phase 18–20：3 大弱点補強（属性パイプライン・高品質メッシュ生成/CAD・外部定量比較、`v0.6.1` — 完了）
- **Phase 18（エンドツーエンド属性パイプライン & KRS v2 — 完了）**:
  - `include/krisite/attr/mesh_attributes.hpp`: 面マテリアル + コーナー（wedge）UV・折れ線法線・RGBA カラー・カスタムチャネルを厳密 CSG ブール・厳密平面クリップ・Certified QEM・**KRS v2** 圧縮（属性付き GLB 比 6.9×、v1 完全互換）・属性付き OBJ/GLB I/O で一貫保持。
- **Phase 19（高品質メッシュ生成 & CAD フィレット — 完了）**:
  - `parameterize_slim`（局所単射 Symmetric-Dirichlet SLIM UV、反転 0）・`include/krisite/remesh/tet_quality.hpp`（境界保存 2–3 / 3–2 ビステラーフリップ + ODT 最適化、スリバー 0）・`include/krisite/cad/fillet_bevel.hpp`（エッジ面取りベベル & 多分割ローリングボール・フィレット、`MF=1`）。
- **Phase 20（同一マシン外部ライブラリ実測比較 & 全面統合 — 完了）**:
  - `scripts/bench_compare_external.py` & `docs/COMPARISON.md` にて **Manifold 4.0.0 / Google Draco 2.2.0 / libigl 2.6.3** との同一マシン実測比較を完備（GWN 2.79×・Exact SDF 3.53×・KRS 符号化 1.1–3.1× / 復号 1.3–2.2× 高速）。C11 ABI / Python / 19 エンジン総合ベンチ / WASM Studio `v0.6.1` 統合完了。

---

### リアルタイムブラウザデモ公開計画（GitHub Pages / WebAssembly + WebGL）

各マイルストーンの区切りごとに、インストール不要でブラウザ上から Krisite の厳密性・速度・壊れなさを直接体験できるインタラクティブデモを GitHub Pages に公開・拡張します（Emscripten C++20 → WASM + 外部 CDN 非依存 WebGL2 ビューア）。

| マイルストーン | デモ内容 | 主な体験ポイント |
|---|---|---|
| **Demo 1（Phase 9 完了時）** | **Exact Core + Delaunay + DDG Playground** | 厳密 CSG（和・積・差・`EX=1`/`MF=1`）・3D 厳密凸包・3D 厳密 Delaunay（共球格子スライス）・曲率ヒートマップ・クリック点からのリアルタイム Heat Method 測地線 |
| **Demo 2（Phase 10–11 完了時）** | **Repair / Reconstruction / TDA Inspector** | 点群からの GWN 面再構成・欠損/自己交差メッシュのワンクリック水密修復・非自己交差 QEM 簡略化・厳密 3D Alpha Complex ろ過＆Persistence Barcode |
| **Demo 3（Phase 12 / `v0.5.0`）** | **Exact-Certified Deformation & CAD Studio** | ARAP / Biharmonic / 弾塑性 FEM 変形・非自己交差自動保証スカルプト（`MF=1` ライブ監視）・厳密オフセット/肉厚付け・Exact SDF 断面 |
| **Demo 4（Phase 13 / `v0.6.0`）** | **Mesh Codec & Standard I/O Showcase** | Edgebreaker + `IPoint` Parallelogram + rANS 圧縮（実測最大 35.8× vs STL）・EB 螺旋可視化・`.glb/.stl/.ply/.obj/.krs` 入出力 |

---

## CI の方針（2026-08-28 訂正）

**仕様は「何が検証されなければならないか」を定めます。「いつ走らせるか」は定めません。**

> **訂正**: `SPEC-phase1.md` §10.6 と `SPEC-phase2.md` §9.4 は、検査の一覧に
> 「ブロッキング」と書いています。**意図は「フェーズを閉じる前に必ず green であること」
> であって、「全 PR で毎回走ること」ではありませんでした。** 区別を書かなかったため、
> 運用が最も厳しい解釈に固定されていました。

### 段分け

| 段 | いつ | 中身 |
|---|---|---|
| **PR ゲート** | 毎 PR | format + 主要 1 構成（Linux Clang, b=21）の全テスト |
| **影響トリガ** | 該当パスが変わった PR | 変異（`tests/` / `csg/`）、プラットフォーム行列（`arith/` / CMake）、Manifold（意味論に関わる部分） |
| **main ゲート** | main への push | **全ジョブ** |
| **フェーズ完了** | 締めるとき | **全ジョブが green であることを、対象の SHA 付きで記録** |

**フェーズ完了時の要求は緩めません。** `IMPL-phase2.md` §7.13 の形
（「PR #20 の head `5a9e25a` に対する実行で全 19 ジョブが success」）が正です。

### 影響トリガの注意

**依存を過小評価すると「CI は通ったが main で壊れた」が起きます。**
`csg/` の変更が MSVC を壊すのに `arith/` を触っていない、という組合せは普通にあります。

**トリガは広めに取ってください。迷ったら含める。**
**main ゲートが最後の網**です。main が壊れても即座に検出され、原因の PR も明確なので、
この規模では許容できる取引です。

### 変異テストは頻度ではなくトリガで絞ること

67 件の変異が守っているのは、**ライブラリではなくテスト自身の検出力**です。
壊れるのは (i) コーパスが変わった、(ii) 検出器が移動した、(iii) 変異点が消えた、の
いずれかで、**どれもテストとコーパスの変更が原因**です。

**`tests/` と `csg/` が変わらない PR で変異を回しても、何も新しいことは分かりません。**
定期実行より、パスによるトリガのほうが精密です。

### 削減対象は「合計」ではなく「クリティカルパス」で選ぶこと

**並列に走るジョブでは、壁時計は最も遅いジョブで決まります。**
12 秒のジョブを削っても 1 秒も縮みません。**削減効果を足し算で見積もらないこと。**

ただし**同時実行数の上限に当たっている場合は別です。** public リポジトリの標準ランナーは
20 並列が上限なので、ジョブがキューイングしていればジョブ数そのものが効きます。
**run のタイムラインで開始時刻が揃っているか階段状かを見て判断してください。**

### 第三者 GitHub Actions は SHA で固定すること

**CI で使う第三者アクションは、リポジトリの資格情報を持つ文脈で実行されます。**
可変タグ（`@v5` など）は付け替え可能なので、上流が侵害されれば次の実行から
別のコードが走ります。

**コミット SHA で固定してください。**

```yaml
uses: owner/action@<40桁のSHA>  # v5
```

**新しい第三者アクションの追加は、外部依存の追加と同じ扱いです**（`CLAUDE.md`）。
GitHub 純正（`actions/*`）と標準パッケージで組めるなら、そちらを優先してください。

> Manifold を固定コミットで取得し `LICENSE` の実体まで検査している一方で、
> **CI アクションには同じ規律が及んでいませんでした。** 方針に明文が無かったのが原因です。

### 内容は削らないこと

**67 件という数は過剰ではありません。** どれも必要になって足されたもので、
Phase 2 で 2 度「検出器が黙って移動した」ことを捕まえています（§9.3.2、§5.5.1）。

**削るとすれば頻度であって、検査そのものではありません。**

---

## 通しての約束

各仕様書と実装ノートに散っているものの再掲です。**フェーズをまたいで守る規律です。**

- **リム数の数値リテラルは `geom/widths.hpp` 以外に書かない**
- **乱択の実測値でリム数を減らさない**（真の最大に届かないため）
- **述語を追加するときは、先にビット幅を導出して `widths.hpp` に定数を足す**
- **述語を実装する前に、その述語の差分テストを書く**
- **正解器は被検体と別経路で書く**（同じ変形を使う正解器は正解器ではない）
- **プラットフォーム検証は CI が正。**開発コンテナに GCC / MSVC を入れて代用しない。
  **ただし「CI が正」は「全 PR で回す」を意味しません**（CI の方針を参照）
- **GPL / LGPL のコードを参照・移植しない。**判断に迷ったら実装せず確認を求める
- **対称性の高い入力はバグを構造的に隠す。**軸平行だけのコーパスは、4 平面同時交差・
  クリップの分岐バグ・変異テストの検出力の 3 つを同時に隠していた（Phase 1 の実例）
- **変異テストはコーパスに依存する。**「どのコーパスで検出されるか」を必ずセットで
  指定し、**素通りする組合せも固定する**
- **フォールバック連鎖は最も一般的なものを先に用意する。**狭い十分条件から始めると、
  退化配置でその条件のほうが先に破れる
- **点を組み合わせるのではなく、平面を動かす。**平面ベース表現では、2 つの同次点の
  差・中点・線分は固定幅で計算できない（EMBER §3.2）。中点や重心へ進んだ結果、
  述語が 487 bit まで膨らんだ。**表現の外に出る操作を選んだことが原因**だった
- **API は入出力の型が閉じているかを確認する。**閉じていないと連鎖のたびに丸めが入る。
  「1 回で終わる」前提の API は、実務ではまず成り立たない
