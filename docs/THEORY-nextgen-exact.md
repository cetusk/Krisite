# Krisite 次世代厳密幾何カーネル — 数学理論と形式証明（LaTeX / Lean 4）

> **形式検証済**: 本稿のすべての主要定理（定理 1A〜1D・定理 2・定理 3・定理 4A〜4C・定理 5A〜5B・定理 6A〜6B）は、外部依存ゼロの **Lean 4（`v4.37.0`）** により [`formal/lean/KrisiteNextGenProofs.lean`](../formal/lean/KrisiteNextGenProofs.lean) で **`sorry` ゼロ・独自公理ゼロ** で機械検証されています。
> スタンドアロン LaTeX 論文ソースは [`docs/theory/krisite_nextgen_theory.tex`](theory/krisite_nextgen_theory.tex) にあります。

---

## 1. 厳密計算モデルと基本述語

入力メッシュの頂点座標は整数格子 $\mathcal{G}_b = [-2^b+1,\; 2^b-1]^3 \subset \mathbb{Z}^3$（標準 $b=26$、互換 $b=21$）上に量子化される。すべての幾何決定は丸め誤差ゼロの固定幅整数算術で行われる。

### 定義 1.1（基本向き述語と同次点）

1. **2D 向き述語**（$a, b, c \in \mathbb{Z}^2$）:
   $$\operatorname{orient2d}(a, b, c) := \det \begin{pmatrix} b_x - a_x & b_y - a_y \\ c_x - a_x & c_y - a_y \end{pmatrix} \in \mathbb{Z}.$$

2. **3D 向き述語**（$a, b, c, d \in \mathbb{Z}^3$）:
   $$\operatorname{orient3d}(a, b, c, d) := \det \begin{pmatrix} b - a \\ c - a \\ d - a \end{pmatrix} = \big((b-a)\times(c-a)\big)\cdot(d-a) \in \mathbb{Z}.$$

3. **支持平面と符号付き距離**:
   非退化三角形 $T = (a, b, c)$ の支持平面は法線 $N_T = (b-a)\times(c-a) \in \mathbb{Z}^3 \setminus \{0\}$、定数項 $d_T = -N_T \cdot a \in \mathbb{Z}$ で定まり、点 $p \in \mathbb{Z}^3$ の側面符号は
   $$\operatorname{side}(\pi_T, p) = \operatorname{sgn}(N_T \cdot p + d_T) = \operatorname{sgn}\!\big(\operatorname{orient3d}(a, b, c, p)\big) \in \{-1, 0, +1\}.$$

4. **第 1 世代同次構成点（`HPointD`）**:
   3 枚の非共軸平面 $\pi_1, \pi_2, \pi_3$ の交点はクラメルの公式により同次座標 $p = (X, Y, Z; W) \in \mathbb{Z}^4$（$W > 0$ に正規化）で表される。投影軸 $\operatorname{dom}$ に対する 3 つの同次点 $p_0, p_1, p_2$ の厳密 2D 向き述語は
   $$\operatorname{orient2d}_{\mathrm{hhh}}(p_0, p_1, p_2) := \det \begin{pmatrix} u_0 & v_0 & W_0 \\ u_1 & v_1 & W_1 \\ u_2 & v_2 & W_2 \end{pmatrix} \in \mathbb{Z}$$
   （$W_0, W_1, W_2 > 0$ のもと、$\operatorname{sgn}(\operatorname{orient2d}_{\mathrm{hhh}}) = \operatorname{sgn}(\operatorname{orient2d}(p_0/W_0, p_1/W_1, p_2/W_2))$）。

---

## 2. Step 1：厳密位相巻き数伝播（`patch_propagate.hpp`）

### 定理 1A（自己シェル孤立多様体橋による巻き数不変性）
*Lean 4*: `Krisite.Formal.thm1a_winding_constant_on_component`（依存公理なし）

ソース $S$ の 2 枚の非退化三角形 $T_1, T_2$ が有向辺 $e = (u, v)$ を逆向きに共有し（次数 2・同向き）、かつ **$S$ の他のいかなる三角形 $T_3 \notin \{T_1, T_2\}$ も閉線分 $e$ と交差しない（孤立辺）** とき、$e$ を跨ぐ表裏それぞれの近傍曲線 $\gamma_+, \gamma_-$ は $\partial S$ と交わらないため、
$$\big(w_{\mathrm{out}}(T_1),\, w_{\mathrm{in}}(T_1)\big) = \big(w_{\mathrm{out}}(T_2),\, w_{\mathrm{in}}(T_2)\big).$$
したがって、孤立多様体橋のみから構成された全域森 DSU（`PatchDsu`）の反射推移閉包 $\mathrm{Connected}(\mathrm{Bridge})$ に属する任意の 2 三角形 $T_a, T_b$ は厳密に同一の $(w_{\mathrm{out}}, w_{\mathrm{in}})$ を持つ。

### 定理 1B（連鎖 CSG における `ref_vs_orig_flipped` の厳密性）
*Lean 4*: `Krisite.Formal.thm1b_ref_vs_orig_flipped_sound`

連鎖 CSG $(A \cup B) \setminus C$ では断片の `Fragment::flipped` が中間立体の外向き法線へ上書きされるため、元三角形 $T$ の法線 $N_{\mathrm{orig}}$ と断片支持平面の法線 $N_{\mathrm{ref}}$ が $N_{\mathrm{ref}} = s \cdot k \cdot N_{\mathrm{orig}}$（$k > 0,\; s \in \{+1, -1\}$）を満たすとき、最初の非零成分の符号比較
$$\operatorname{ref\_vs\_orig\_flipped}(N_{\mathrm{ref}}, N_{\mathrm{orig}}) := \begin{cases} \operatorname{sgn}(N_{\mathrm{ref}, x}) \ne \operatorname{sgn}(N_{\mathrm{orig}, x}) & (N_{\mathrm{ref}, x} \ne 0), \\ \operatorname{sgn}(N_{\mathrm{ref}, y}) \ne \operatorname{sgn}(N_{\mathrm{orig}, y}) & (N_{\mathrm{ref}, x} = 0 \land N_{\mathrm{ref}, y} \ne 0), \\ \operatorname{sgn}(N_{\mathrm{ref}, z}) \ne \operatorname{sgn}(N_{\mathrm{orig}, z}) & (\text{otherwise}) \end{cases}$$
は $s = -1$ と厳密に同値であり、断片の表裏巻き数は次で厳密復元される：
$$(w_{\mathrm{front}}, w_{\mathrm{back}}) = \begin{cases} (w_{\mathrm{in}}, w_{\mathrm{out}}) & (\operatorname{ref\_vs\_orig\_flipped} = \mathrm{true}), \\ (w_{\mathrm{out}}, w_{\mathrm{in}}) & (\text{otherwise}). \end{cases}$$

### 定理 1C（共平面隣接三角形の 2D 扇排除補題）
*Lean 4*: `Krisite.Formal.thm1c_wedge_2d_exclusion`

辺 $e = (u, v)$ のちょうど 1 端点 $u$ を共有する共平面三角形 $T_3 = (u, p, q)$（投影 2D 面積 $o_3 := \operatorname{orient2d}(u, p, q) \ne 0$）を考える。点 $x$ が $u$ を頂点とする $T_3$ の閉凸錐
$$D(x - u) = \alpha(p - u) + \beta(q - u) \qquad (D > 0,\; \alpha \ge 0,\; \beta \ge 0)$$
に属するならば、行列式の双線形性より
$$D \cdot \operatorname{orient2d}(u, p, x) = \beta \cdot o_3, \qquad D \cdot \operatorname{orient2d}(u, q, x) = -\alpha \cdot o_3$$
ゆえに $\operatorname{orient2d}(u, p, x)\cdot o_3 \ge 0$ かつ $\operatorname{orient2d}(u, q, x)\cdot o_3 \le 0$ が必ず成り立つ。したがって対偶として、
$$\operatorname{orient2d}(u, p, v) \cdot o_3 < 0 \;\lor\; \operatorname{orient2d}(u, q, v) \cdot o_3 > 0 \implies (u, v] \cap T_3 = \emptyset.$$

### 定理 1D（非接続三角形の Plücker `orient3d` 非交差補題）
*Lean 4*: `Krisite.Formal.thm1d_plucker_orient3d_miss`

点 $x$ が直線 $(u, v)$（$M(x - u) = t(v - u),\; M > 0$）かつ閉三角形 $T_3 = \operatorname{conv}(a, b, c)$（$S x = \alpha a + \beta b + \gamma c,\; \alpha,\beta,\gamma \ge 0,\; \alpha+\beta+\gamma = S > 0$）の双方に属するとする。$\Delta := \operatorname{orient3d}(a, b, c, v) - \operatorname{orient3d}(a, b, c, u) = \det(v-u, b-a, c-a)$ とおくと、3 本の Plücker 符号付き体積は次の厳密恒等式を満たす：
$$\begin{aligned}
S \cdot \operatorname{orient3d}(u, v, a, b) &= \gamma \cdot \Delta, \\
S \cdot \operatorname{orient3d}(u, v, b, c) &= \alpha \cdot \Delta, \\
S \cdot \operatorname{orient3d}(u, v, c, a) &= \beta \cdot \Delta.
\end{aligned}$$
$\alpha, \beta, \gamma \ge 0$ かつ $S > 0$ より、3 つの Plücker 体積は $\Delta \ge 0$ ならすべて非負、$\Delta \le 0$ ならすべて非正であり、**厳密正と厳密負が同時に現れることは代数的に不可能**である。対偶として、
$$\big(\exists i,\; o_i > 0\big) \land \big(\exists j,\; o_j < 0\big) \implies \operatorname{line}(u, v) \cap T_3 = \emptyset.$$

### 定理 2（異ソース非交差パッチ巻き数不変性）
*Lean 4*: `Krisite.Formal.thm2_offsheet_patch_invariance`（依存公理なし）

ソース $S$ の部分集合 $P$ に属するすべての三角形が他ソース $S_k$ の境界 $\partial S_k$ と交差しない（AABB 非交差または閉交差判定 $\mathrm{Disjoint}$）ならば、頂点共有グラフ上で連結な任意の 2 三角形 $T_a, T_b \in P$ は $w_{S_k}(T_a) = w_{S_k}(T_b)$ を満たし、表裏巻き数も一致する（$w_{\mathrm{front}, k} = w_{\mathrm{back}, k}$）。また任意の 1 面で八分木 `early-out` 強制値が既知であれば、連結成分全体へレイキャスト 0 回で厳密伝播できる。

### 定理 6（`PolySoup::tag_exact` 不変条件と凸併合反例）
*Lean 4*: `Krisite.Formal.thm6a_tag_exact_preserved_by_split`, `Krisite.Formal.thm6b_convex_merge_breaks_tag_subset`

1. `from_mesh` で共平面凸併合が 0 回（`merges == 0`）ならばすべての初期多角形は $q \subseteq T_{\mathrm{tag}}$ を満たし、後続の任意の幾何切断 $q' \subseteq q$ でも $q' \subseteq T_{\mathrm{tag}}$ が保存される（`tag_exact = 1`）。
2. 一方 `merges > 0` では、単位正方形 $Q = T_0 \cup T_1$（$T_0 = \{x \ge 0, y \ge 0, x+y \le 1\},\; T_1 = \{x \le 1, y \le 1, x+y \ge 1\}$）が $\mathrm{tag} = \min(0, 1) = 0$ を持つとき $(1, 1) \in Q \setminus T_0$ となり $Q \subseteq T_0$ が破れる。したがって `tag_exact[s] := (merges == 0 ? 1 : 0)` の厳密ゲートが必要十分である。

---

## 3. Step 2：衝突局所化厳密エンジン（`tri_tri_exact.hpp` / `cdt_2d_exact.hpp` / `localized_boolean.hpp`）

### 定理 3（非衝突三角形の無境界汚染 / Zero T-Junctions）
*Lean 4*: `Krisite.Formal.thm3_zero_boundary_bleed`（依存公理なし）

全入力三角形集合 $\mathcal{T}$ 上の閉集合交差関係 $\operatorname{ClosedHit}(i, j) :\iff \exists x \in \mathbb{R}^3,\; x \in T_i \land x \in T_j$ を用いて、
$$\operatorname{Untouched}(u) :\iff \forall j,\; \operatorname{Relevant}(u, j) \implies \neg \operatorname{ClosedHit}(u, j)$$
と定義する（$\operatorname{Relevant}(u, j)$ は異ソース対、および $\mathrm{nsi}[s]=0$ 時の同一ソース非自明対）。任意の $\operatorname{Untouched}(u)$ とその任意の辺 $e \subseteq T_u$ に対し、
$$\forall k,\; \operatorname{Relevant}(u, k) \implies \forall x \in e,\; x \notin T_k.$$
**証明**: $x \in e \land x \in T_k$ ならば $e \subseteq T_u$ より $x \in T_u \cap T_k$ となり $\operatorname{Untouched}(u)$ に矛盾する。$\square$

**帰結**: 非衝突三角形（曲面メッシュの 94–99.6%）と衝突三角形の境界辺には Steiner 点が 1 点も生成されないため、非衝突三角形は一切分割せず IPoint 三角形のまま出力しても T 頂点が一切発生しない。

### 定理 4A（Guigue–Devillers 2003 横断交差判定の厳密代数同値性）
*Lean 4*: `Krisite.Formal.thm4a_guigue_devillers_identities`, `Krisite.Formal.thm4a_guigue_devillers_iff`

2 枚の横断三角形 $T_A = (p_0, p_1, p_2),\; T_B = (q_0, q_1, q_2)$ の法線を $N_A = (p_1-p_0)\times(p_2-p_0),\; N_B = (q_1-q_0)\times(q_2-q_0)$、交線方向を $D = N_A \times N_B \ne 0$ とする。孤立頂点 $p_0, q_0$ を正規化して
$$d_A := \operatorname{orient3d}(p_0, p_1, p_2, q_0) > 0, \qquad d_B := \operatorname{orient3d}(q_0, q_1, q_2, p_0) > 0,$$
$$s_{p1}, s_{p2} \le 0, \qquad s_{q1}, s_{q2} \le 0$$
とする。各辺と相手平面の 4 交点 $i_1 = I_1 / \alpha_1,\; i_2 = I_2 / \alpha_2,\; j_1 = J_1 / \beta_1,\; j_2 = J_2 / \beta_2$（ただし $I_k = d_B p_k - s_{pk} p_0,\; \alpha_k = d_B - s_{pk} > 0,\; J_k = d_A q_k - s_{qk} q_0,\; \beta_k = d_A - s_{qk} > 0$）は、双対基底 $(e_1, e_2, D) = (N_B \times D,\; D \times N_A,\; D)$ 上のクラメル展開により次の厳密恒等式を $\mathbb{Z}$ 上で満たす：
$$\begin{aligned}
(\beta_1 I_1 - \alpha_1 J_1) \cdot D &= -\operatorname{orient3d}(p_0, p_1, q_0, q_1) \cdot \|D\|^2, \\
(\alpha_2 J_2 - \beta_2 I_2) \cdot D &= -\operatorname{orient3d}(p_0, p_2, q_2, q_0) \cdot \|D\|^2.
\end{aligned}$$
$\alpha_k, \beta_k, \|D\|^2 > 0$ より、交線 $D$ 上の閉区間重なり $[i_2, i_1] \cap [j_1, j_2] \ne \emptyset$（すなわち $j_1 \le i_1 \land i_2 \le j_2$）は **除算ゼロの 2 回の `orient3d`** と完全に同値である：
$$T_A \cap T_B \ne \emptyset \iff \operatorname{orient3d}(p_0, p_1, q_0, q_1) \le 0 \;\land\; \operatorname{orient3d}(p_0, p_2, q_2, q_0) \le 0.$$

### 定理 4B・4C（同一支持平面 2D 制約付き三角形分割と共平面自動解決）
*Lean 4*: `Krisite.Formal.thm4b_convex_subtri_containment`, `Krisite.Formal.thm4c_coplanar_exact_cases`

1. **凸包包含判定（定理 4B）**: 同一支持平面 $\pi_{\mathrm{sup}}$ 上の全元三角形の辺を拘束辺として挿入済みの 2D 三角形分割において、非退化部分三角形 $\tau = (v_0, v_1, v_2)$ の全 3 頂点が元三角形 $T$ の各半平面条件 $\operatorname{orient2d}_{\mathrm{hhh}}(e_0, e_1, v_k) \ge 0$ を満たせば、線形性より $\tau$ 内の任意の凸結合 $q = \alpha v_0 + \beta v_1 + \gamma v_2$（$\alpha,\beta,\gamma \ge 0$）も同半平面に属する（$\operatorname{int}(\tau) \subset T$）。
2. **共平面の自動解決（定理 4C）**: 同一平面上の重複三角形群を単一の 2D 分割に統合し、各部分三角形 $\tau$ に対し正準法線 $+N_{\mathrm{sup}}$ の表裏巻き数から $\mathrm{in}_f = \mathrm{ind}(w_{\mathrm{front}}),\; \mathrm{in}_b = \mathrm{ind}(w_{\mathrm{back}})$ を評価して
   $$\operatorname{emitDir}(\mathrm{in}_f, \mathrm{in}_b) := \begin{cases} +1 & (\neg \mathrm{in}_f \land \mathrm{in}_b), \\ -1 & (\mathrm{in}_f \land \neg \mathrm{in}_b), \\ 0 & (\mathrm{in}_f = \mathrm{in}_b) \end{cases}$$
   を適用することで、同一向き共平面重複・逆向き面接触壁消去・空差集合が二重出力なしで厳密に処理される。
3. **穴なし空洞耳切り**: 既存三角形分割から開拘束辺 $(u, w)$（内部に他頂点を含まない基本線分）と交差する三角形列を除去した上下 2 空洞 $L, R$ は常に単純多角形（穴なし）であるため、Meisters（1975）の二耳定理により厳密 `orient2d_hhh` 耳切りが必ず終了する。

### 定理 5A・5B（`HPointWide` 厳密重心の無条件内部性と固定幅ビット幅保証）
*Lean 4*: `Krisite.Formal.thm5a_barycenter_strictly_inside`, `Krisite.Formal.thm5b_bitwidth_no_overflow`

1. **無条件厳密内部性（定理 5A）**: 任意の非退化同次三角形 $(p_0, p_1, p_2)$（$W_0, W_1, W_2 > 0,\; A := \operatorname{orient2d}_{\mathrm{hhh}}(p_0, p_1, p_2) > 0$）に対し、厳密有理重心
   $$B := \big(p_0 W_1 W_2 + p_1 W_0 W_2 + p_2 W_0 W_1;\; 3 W_0 W_1 W_2\big)$$
   は $W_B = 3 W_0 W_1 W_2 > 0$ かつ次の 3 本の厳密恒等式を満たす：
   $$\begin{aligned}
   \operatorname{orient2d}_{\mathrm{hhh}}(p_0, p_1, B) &= W_0 W_1 \cdot A > 0, \\
   \operatorname{orient2d}_{\mathrm{hhh}}(p_1, p_2, B) &= W_1 W_2 \cdot A > 0, \\
   \operatorname{orient2d}_{\mathrm{hhh}}(p_2, p_0, B) &= W_2 W_0 \cdot A > 0.
   \end{aligned}$$
   したがって幅 $< 2^{-b}$ の極薄スリバーであっても、$B$ は常に $\tau$ の厳密相対内部点であり、`winding_split_wide` による分類が 100% 完結する。
2. **固定幅オーバーフロー不在（定理 5B）**: 座標ビット幅 $b \in \{21, 26\}$ の双方に対し、二進格子持ち上げ（$k \le b-1$）が `HPointD`（`kHomoW`, `kHomoXyz`）内に厳密に収まること、および `HPointWide`（`LW = 3*kHomoW`, `LX = kHomoXyz + 2*kHomoW`, `side_wide: LD = LX + 3`, `orient2d_wide: LO = LX + 2`）の 64-bit リム容量が最大演算ビット幅を厳密に上回ることを Lean 4 `decide` で完全検証済みである。

| 演算項目 | 厳密最大ビット幅式 | $b=21$（必要 / 確保リム） | $b=26$（必要 / 確保リム） |
|---|---|---:|---:|
| 二進持ち上げ $Q.w$（$k \le b-1$） | $3b + 2$ | 65 / 192 bit (`kHomoW`) | 80 / 192 bit (`kHomoW`) |
| 二進持ち上げ $Q.xyz$（$k \le b-1$） | $4b + 4$ | 88 / 192 bit (`kHomoXyz`) | 108 / 256 bit (`kHomoXyz`) |
| `HPointWide::w` | $3(6b+11)+2 = 18b+35$ | 413 / 576 bit (9 リム) | 503 / 576 bit (9 リム) |
| `HPointWide::xyz` | $(7b+12)+2(6b+11)+2 = 19b+36$ | 435 / 576 bit (9 リム) | 530 / 640 bit (10 リム) |
| `side_wide` 累積和 (`LD = LX+3`) | $(2b+3) + (19b+36) + 2 = 21b+41$ | 482 / 768 bit (12 リム) | 587 / 832 bit (13 リム) |
| `orient2d_wide` (`LO = LX+2`) | $(b+1) + (19b+36) + 2 = 20b+39$ | 459 / 704 bit (11 リム) | 559 / 768 bit (12 リム) |

---

## 4. 計算量解析と実測整合性

入力総三角形数を $T$、衝突三角形数を $K \ll T$（一般曲面で $K/T \approx 0.4\%\text{–}6\%$）とすると：
- **従来八分木エンジン**: $O(F_{\mathrm{oct}} \log T)$（セル壁切断により $F_{\mathrm{oct}} \approx 5T\text{–}10T$ に膨張）。
- **Step 1（位相伝播）**: 広域 BVH $O(T \log T)$＋全域森橋検証 $O(T)$ によりレイキャスト数を $O(F_{\mathrm{oct}}) \to O(K_{\mathrm{frag}})$ へ削減（`Torus100K` で **14.07× 削減**・CPU `cls` **3.09×**）。
- **Step 2（衝突局所化）**: 広域＋狭域衝突 $O(T \log T + K)$、非衝突パッチ分類 $O(T)$（レイ数 $O(1)$）、衝突平面 2D CDT $O(\sum_p m_p^2)$（$m_p \approx 2\text{–}6$）、出力三角形数 $O(T + K)$。実測では `Torus20K` **55.10×**、`Torus50K` **34.93×**、`Torus100K` **26.22×**（出力面数 `1.04M → 100.6K`）、`Chain3` 単一パス **27.73×** を達成し、理論スケーリングと完全に一致する。


---

## Step 3: 3-Tier ハイブリッド厳密頂点・適応型 `Auto` ルーター・VRAM 常駐 CUDA カーネル

### 定理 7A・7B（Tier-1 `LPI` 2-Limb 厳密交点公式とオーバーフロー不在）
*Lean 4*: `Krisite.Formal.thm7a_lpi_exact_incidence_and_collinearity`, `Krisite.Formal.thm7b_lpi_bitwidth_no_overflow`

1. **厳密同次公式（定理 7A）**: 整数辺 $e = (u, v)$（$u, v \in \mathbb{Z}^3$）が平面 $\Pi: N \cdot x + d = 0$ を厳密横断するとき（$d_0 := N \cdot u + d \ne 0,\; d_1 := N \cdot v + d \ne 0,\; d_0 \ne d_1$）、2-limb（128-bit）同次点
   $$P_{\mathrm{LPI}} := \bigl(d_1 u - d_0 v;\; d_1 - d_0\bigr)$$
   は次を厳密に満たす：
   - **平面乗載**: $N \cdot (d_1 u - d_0 v) + d (d_1 - d_0) = d_1 d_0 - d_0 d_1 = 0$。
   - **直線共線**: $(P_{\mathrm{LPI}} - W u) \times (v - u) = -d_0 (v - u) \times (v - u) = 0$（$W = d_1 - d_0$）。
   したがって $P_{\mathrm{LPI}}$ は 3 平面交点 `intersect3`（$194\,\text{ns}$）と有理数として 100% 同一でありながら、3 乗の行列式計算を 2-limb 1 次結合（$\sim 15\,\text{ns}$）へ約 12× 高速化する。
2. **2-Limb 固定幅オーバーフロー不在（定理 7B）**: $b \in \{21, 26\}$ の両方について
   $$|W| < 2^{3b + 4} \le 2^{82} < 2^{127}, \qquad |X|, |Y|, |Z| < 2^{4b + 5} \le 2^{109} < 2^{127}$$
   が常に成り立つため、`LpiPoint` は常に `fixed_int<2>`（128-bit 符号付き整数）に収まり、`HPointD` への拡幅は損失ゼロ、`orient2d_lll`（5-limb 中間積）および `cmp_lpi` も一切オーバーフローしない。

### 定理 8（適応型ハイブリッド `Auto` ルーターの厳密同値性）
*Lean 4*: `Krisite.Formal.thm8_auto_router_sound`

任意の入力 $(A, B)$ と指示関数 $I$ に対し、局所化エンジン `Localized` と八分木＋2 パス GPU multicut エンジン `Octree` がともに厳密ブール集合 $\mathcal{B}_I(A, B)$ を計算するとき、軽量 AABB 密度プローブ `choose_engine_probe`（最大 512 三角形サンプリング、$< 8\,\text{ms}$）に基づく `boolean_mesh_auto` は常に厳密解 $\mathcal{B}_I(A, B)$ を返す。特に `DenseLeaf` のような極端高密度共平面パイルアップ（1 三角形あたり重なり $> 128$ かつ密集比 $\ge 0.65$）のみ自動的に `Octree + GPU` へ委譲し、一般曲面・CAD・連鎖 CSG は `Localized` へ直送することで全ワークロード領域の高速性と厳密性を両立する。

### VRAM 常駐型 CUDA ローカライズド・パイプライン（`src/gpu/cuda_localized.cu`）
多ソースの頂点・三角形・厳密平面・AABB・フラット BVH を永続 `DevBuf` へ **1 回だけアップロード**し、以後の 3 つの厳密カーネルを再転送ゼロで実行する：
1. `k_loc_collide_count` / `k_loc_collide_write`（2 パス動的出力、CPU と同一の `KRISITE_HD tri_tri_intersect_closed` / `tri_tri_self_intersect_ptr` によりビット完全一致・オーバーフローゼロ）。
2. `k_loc_edge_isolated`（定理 1 の Lemma 1c 2D 扇＋Lemma 1d Plücker `orient3d` を VRAM 常駐 BVH 上で 1 辺 1 スレッド並列実行）。
3. `k_loc_classify_rays`（未接触パッチ代表点およびシームパッチ代表点の厳密 SoS `winding_split` を `axis_floor_ceil` 保守 BVH 枝刈り付きで一括実行）。

`KRISITE_ENABLE_CUDA=OFF` ではすべて `false` を返すインラインスタブとなり、ヘッダオンリー・ゼロ依存を維持する。
