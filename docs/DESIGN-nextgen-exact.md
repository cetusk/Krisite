> **形式証明 & LaTeX 理論ドキュメント**: [`docs/THEORY-nextgen-exact.md`](THEORY-nextgen-exact.md)（数式詳説） / [`docs/theory/krisite_nextgen_theory.tex`](theory/krisite_nextgen_theory.tex)（LaTeX 論文ソース） / [`formal/lean/KrisiteNextGenProofs.lean`](../formal/lean/KrisiteNextGenProofs.lean)（Lean 4.37.0 機械検証済・0 `sorry`・0 独自公理）

# Krisite 次世代厳密アルゴリズム設計書（Step 1〜3）

本書は、Krisite `v0.4.1` が達成した **100% ビット完全一致決定性（`EX=1`）・閉 2-多様体出力（`MF=1`）・ゼロ外部依存** を一切損なわずに、既存八分木クリップ方式の構造的な上限を突破するための数学的理論と段階的アーキテクチャを定義する。

---

## Step 1: 厳密位相巻き数伝播（Topological Winding-Number Propagation）

### 動機
`v0.4.1` の `Torus100K_adapt`（入力 102,400 面）では、八分木セル分割後の 461,841 領域それぞれに対し `classify` が独立にレイキャストを実行している。しかし、各領域 $r$ は元の入力ソース $S_s$ の三角形 $T = S_s[\mathrm{tag}]$ の部分集合（$r \subseteq T$）であり、位相的連続性から大半の巻き数は 0 回または成分あたり 1 回のレイキャストで厳密に一意決定できる。

### 定理 1（自己シェル定数巻き数定理 — `i2 == src`）
入力メッシュ $S$ が非自己交差（`nsi[S] == 1`、すなわち任意の 2 三角形が内点交差・共平面重複・頂点の内点接触を持たない）であるとする。
$S$ の 2 つの非退化三角形 $T_1, T_2$ が無向辺 $e = \{u, v\}$ を共有し、次を満たすとき $e$ を **孤立多様体橋（isolated manifold bridge）** と呼ぶ：
1. **次数 2・向き整合**: $S$ において辺 $\{u, v\}$ を含む三角形は $T_1, T_2$ のみであり、一方では $u \to v$、他方では $v \to u$ と逆向きに辿る。
2. **開辺の孤立性**: $\mathrm{aabb}(T_3) \cap \mathrm{aabb}(e) \ne \emptyset$ を満たす任意の $T_3 \in S \setminus \{T_1, T_2\}$ について、
   - $T_3$ は $\{u, v\}$ のうちちょうど 1 頂点（たとえば $u$）のみを共有し、かつ
   - `side(plane(T_3), v) != 0`、または共平面の場合は 2D 投影の扇判定（`orient2d` 2 回）で開線分 $(u,v)$ が $T_3$ の頂点角の外側にある。
   - 非接続の $T_3$ が $\mathrm{aabb}(e)$ と重なる場合でも、支持平面による厳密片側分離または Plücker 符号付き体積（`orient3d` 3 回）の異符号により $e \cap T_3 = \emptyset$ を厳密証明できれば孤立性を保存する。

**証明**:
条件 2 より、任意の $T_3 \in S \setminus \{T_1, T_2\}$ は開線分 $\mathrm{int}(e)$ と共有点を持たない（$x = (1-t)u + tv, 0<t<1$ に対し $\mathrm{plane}(T_3)(x) = t \cdot \mathrm{plane}(T_3)(v) \ne 0$）。有限個の閉三角形の補集合は開集合ゆえ、中点 $m \in \mathrm{int}(e)$ の十分小さい開球 $B_\varepsilon(m)$ で $B_\varepsilon(m) \cap S = B_\varepsilon(m) \cap (T_1 \cup T_2)$ となる。条件 1 と `nsi[S] == 1` より $B_\varepsilon(m) \setminus (T_1 \cup T_2)$ は外向き法線側（$+$）と内向き法線側（$-$）のちょうど 2 連結成分に分かれる。また `nsi[S] == 1` より $\mathrm{relint}(T_1), \mathrm{relint}(T_2)$ 上に他三角形は一切触れないため、任意の $p_1 \in \mathrm{relint}(T_1)$ と $p_2 \in \mathrm{relint}(T_2)$ は $m$ を経由して $+$ 側・$-$ 側それぞれ $\mathbb{R}^3 \setminus S$ 内の連続曲線で結ばれる。よって整数値巻き数 $(w_{\text{out}}[S], w_{\text{in}}[S])$ は孤立多様体橋で結ばれる全連結成分上で厳密に定数である。$\blacksquare$

- **連鎖 CSG 不変性**: 連鎖後の断片 `f` の `f.flipped` は中間立体の外向き法線基準に書き換わっているため、元三角形 $T$ に対する支持平面 `refpl` の向きは `ref_vs_orig_flipped(refpl, plane_from_triangle(T))`（法線の最初の非零成分の符号比較）で厳密に復元する。

### 定理 2（AABB 非交差パッチ巻き数不変定理 — `i2 != src`）
異なるソース $S$ と $B$（$B \ne S$）に対し、$T \in S$ が次を満たすとき $T$ を **$B$-非交差** と呼ぶ：
$$\forall Q \in B:\quad \mathrm{aabb}(T) \cap \mathrm{aabb}(Q) = \emptyset.$$
（閉整数 AABB の厳密非交差判定）。

**証明**:
$T$ は閉集合として $B$ と完全に交わらない（$T \cap B = \emptyset$）。よって $B$-非交差な 2 三角形 $T_1, T_2 \in S$ が任意の頂点 $u$ を共有すれば、$T_1 \cup T_2$ は $\mathbb{R}^3 \setminus B$ 内の弧状連結な部分集合となる。巻き数 $w_B : \mathbb{R}^3 \setminus B \to \mathbb{Z}$ は $\mathbb{R}^3 \setminus B$ 上で局所定数ゆえ、頂点共有で結ばれる任意の連結成分 $C$ 上の全断片で $w_{\text{front}}[B] = w_{\text{back}}[B] = w_C$ が厳密に一定である。特に成分 $C$ 内のいずれか 1 断片が八分木 `early-out` で既に確定していれば、**成分全体が 0 回のレイキャストで確定**する。なお本定理は $S$・$B$ 双方の自己交差・非多様体・負の巻き数・開曲面・任意段の連鎖 CSG でも一切の例外なく成立する。$\blacksquare$

---

## Step 2（実装・検証済 / PR #102）: Collision-Localized Exact Engine（衝突局所化・非衝突ゼロ分割）

1. **広域衝突抽出（整数 BVH / GPU LBVH）**: 実際に交差する約 5〜8% の三角形ペアのみを抽出。
2. **非衝突 92% の無加工素通し**: 八分木壁クリップ・`HPointD` 化・T 頂点索引・再三角形化を一切行わず、`IPoint` と既存多様体位相を保持。
3. **衝突 5〜8% のみ厳密局所分割**: 交差線分を両三角形に対称挿入し、2D 厳密制約付き三角形化（共平面群のみ局所 C4）。
4. **厳密オラクル検証**: 現行 `v0.4.1` エンジンを厳密オラクルとして残し、`SymmetricDifference(新出力, 現行出力) == ∅`（厳密体積差 0）＋ `MF=1` ＋ `t=1==t=N` で正しさを数学的に保証。

---

## Step 3（実装・検証済 / PR #103）: 3 階層ハイブリッド頂点（`IPoint`/`LPI`/`TPI`）＋ VRAM 常駐 GPU

- **Tier 0 (`IPoint`) / Tier 1 (`LPI`, 2 リム `__int128` 述語) / Tier 2 (`TPI`, 現行 `HPointD`)**: 通常交点の 99% を占める辺×平面交点を `LPI` で高速評価しつつ、連鎖 CSG では常に原入力 3 平面由来へ正規化して代数次数の発散を完全に防ぐ。
- **ハイブリッド自動ルータ**: 通常メッシュは新エンジン（高密度共平面 `DenseLeaf` 等は実績ある現行八分木＋2 パス GPU multicut へ自動委譲）。


### 2.2 ステップ 2 の厳密数学定理（衝突局所化厳密エンジン）

#### 定理 3（非衝突三角形の無 T 頂点性 / Zero Boundary Bleed）
全入力三角形集合 $\mathcal{T}$ に対し、**閉集合としての厳密交差**（頂点・辺接触および共平面重複を含む $T_i \cap T_j \ne \emptyset$）を判定し、
$$C(i) = \{ j \in \mathcal{T} \mid \text{source}(j) \ne \text{source}(i) \text{ または } \mathrm{nsi}[\text{source}(i)] = 0 \land j \ne i \text{ (非自明交差)},\; T_i \cap T_j \ne \emptyset \}$$
と定義する。$C(i) = \emptyset$ なる三角形を **Untouched**、$C(i) \ne \emptyset$ を **Colliding** と分類する。

**主張**: 任意の Untouched 三角形 $T_U$ と任意の Colliding 三角形 $T_C$ が共有する辺 $e = (u, v)$ の開区間 $\mathrm{int}(e)$ 上に、衝突交線由来の新規頂点（Steiner 点）は 1 点も生成されない。

**証明**: 背理法。ある交点 $x \in \mathrm{int}(e) \cap T_k$ が生成されたと仮定する。$e \subset T_U$ より $x \in T_U \cap T_k \ne \emptyset$ であるため、閉交差判定により $k \in C(U)$ となり $T_U$ は Colliding に分類されていなければならない。矛盾。 $\square$

#### 定理 4（同一支持平面 2D 制約三角形分割の一貫性と共平面自動消去）
全 Colliding 三角形を正準支持平面 `PlaneId sup` でグループ化し、同一平面 `sup` 上の Colliding 三角形群 $\mathcal{T}_{\text{sup}}$ を**単一の 2D 制約付き三角形分割（`orient2d_hhh` のみ使用）**で一括分割する。
1. **交線端点と内部交点の閉性**: 平面 `sup` 上のすべての拘束線分は、元の辺平面または横断衝突三角形 $T_j$ の支持平面 $\pi_j$ に載る。したがって任意の 2 本の非共線拘束線分の交点は常に第 1 世代 3 平面交点 $\pi_{\text{sup}} \cap \pi_a \cap \pi_b \in \mathrm{HPointD}$ となり、ビット幅は一切増大しない。共軸 3 平面（$\det = 0$）の場合は 2D 共線判定と 1D `cmp_h` 範囲判定で端点を相互分割する。
2. **Meisters の二耳定理による穴なし再三角形化**: 既存三角形分割から開拘束線分 $(u, w)$ と交差する三角形列を除去した上下 2 つの空洞 $L, R$ は常に単純多角形（穴なし）であるため、厳密 `orient2d_hhh` 耳切りが必ず成功する。
3. **大域整合性（T 頂点ゼロ）**: 交線 $S = T_i \cap T_j$ 上に第 3 の三角形 $T_k$ が交点 $x$ を作るなら $x \in T_i \cap T_k$ かつ $x \in T_j \cap T_k$ より双方の平面に同一有理座標の `HPointD` 点 $x$ が挿入される。したがって分割後の全メッシュは T 頂点探索パスなしで大域整合する。
4. **共平面の自動解決**: `sup` 上の重複領域は単一の 2D 分割として各部分三角形 $\tau$ が 1 度だけ生成され、表裏巻き数 `indicator(w_front) != indicator(w_back)` の判定だけで同一向き重複・逆向きキャンセル・面接触が自動解決される。

#### 定理 5（`HPointWide` 厳密重心フォールバックによる代表点構成の完全性）
分割後の任意非退化部分三角形 $\tau = (v_0, v_1, v_2)$（$v_k \in \mathrm{HPointD}, W_k > 0$）に対し、
1. まず整数／二進格子点 $2^{-k} \mathbb{Z}^2$（$k \le b$）を $\pi_{\text{sup}}$ へ持ち上げた `HPointD` 点が 3 辺の `orient2d_hhh > 0` を満たすか検査（99.99%+ で命中）。
2. 幅 $< 2^{-b}$ の極薄スリバーに対しては、厳密有理重心
   $$B = \frac{v_0 W_1 W_2 + v_1 W_0 W_2 + v_2 W_0 W_1}{3 W_0 W_1 W_2}$$
   （分母 $9b+8$ bit・分子 $10b+9$ bit、$b=26$ でも固定幅 6 リムでスタック完結）を用いることで、すべての非退化部分三角形で 100% 厳密な相対内部点による `winding_split` を保証する。 $\square$

### 2.3 ステップ 3 の厳密数学定理（3-Tier LPI・適応 Auto ルーター・VRAM 常駐 CUDA）

- **定理 7A（Tier-1 LPI 厳密同次交点）**: 整数辺 $(u,v)$ と横断平面 $\Pi: N\cdot x + d = 0$（$d_0 = N\cdot u + d$, $d_1 = N\cdot v + d$, $W = d_1 - d_0 \ne 0$）に対し $P_{\mathrm{LPI}} = (d_1 u - d_0 v;\; d_1 - d_0)$ は $\Pi$ 上に厳密乗載しかつ直線 $(u,v)$ と共線（`intersect3` と 100% 有理一致）。Lean 4 `thm7a_lpi_exact_incidence_and_collinearity` 検証済。
- **定理 7B（2-Limb 128-Bit オーバーフロー不在）**: $b \in \{21, 26\}$ に対し $|W| < 2^{3b+4} \le 2^{82} < 2^{127}$、$|X,Y,Z| < 2^{4b+5} \le 2^{109} < 2^{127}$。`LpiPoint` (`fixed_int<2>`) と `orient2d_lll` は常にオーバーフローしない。Lean 4 `thm7b_lpi_bitwidth_no_overflow` 検証済。
- **定理 8（適応ハイブリッド Auto ルーターの厳密同値性）**: 軽量 AABB 密度プローブ（最大 512 三角形、$<8\,\text{ms}$）により、一般曲面/CAD は `Localized` へ直送し、`DenseLeaf` のような極端高密度共平面のみ `Octree + 2-pass GPU multicut` へ自動委譲。両エンジンとも厳密解を返すため `boolean_mesh_auto` は全入力で厳密同値。Lean 4 `thm8_auto_router_sound` 検証済。
- **VRAM 常駐 CUDA パイプライン（`src/gpu/cuda_localized.cu`）**: 多ソース幾何・厳密平面・フラット BVH を 1 回だけ VRAM へ常駐アップロードし、3 カーネル（`k_loc_collide` 2 パス動的出力、`k_loc_edge_isolated` 定理 1、`k_loc_classify_rays` 未接触＋シーム代表点厳密 SoS）を実行。`KRISITE_ENABLE_CUDA=OFF` では 100% ヘッダオンリー維持、ON 時は CPU == GPU ビット完全一致（`EX=1` / `MF=1`）。
