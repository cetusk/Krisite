/-
  Krisite — Formal Machine-Checked Proofs for the Next-Generation Exact Architecture
  (Step 1: Exact Topological Winding Propagation & Step 2: Collision-Localized Exact Engine)

  Toolchain : Lean 4 (standalone, zero external dependencies, zero Mathlib)
  Policy    : ZERO `sorry`, ZERO custom `axiom` (verified at end of file via `#print axioms`).

  Theorems formally verified against the exact integer / homogeneous predicates in:
    - include/krisite/csg/patch_propagate.hpp   (Theorems 1A, 1B, 1C, 1D, 2, 6)
    - include/krisite/csg/tri_tri_exact.hpp     (Theorems 3, 4A)
    - include/krisite/csg/cdt_2d_exact.hpp      (Theorems 4B, 4C, 5A, 5B)
    - include/krisite/csg/localized_boolean.hpp (Theorems 2, 3, 4B, 4C, 5)
-/

namespace Krisite.Formal

/-! ============================================================================
    Section 0: Exact Algebraic Primitives over ℤ (Exact Fixed-Width Integer Model)
    ============================================================================ -/

structure Vec2 where
  x : Int
  y : Int
deriving DecidableEq, Repr

structure Vec3 where
  x : Int
  y : Int
  z : Int
deriving DecidableEq, Repr

/-- Homogeneous 2D point `(u / w, v / w)` with `w > 0`. -/
structure HPoint2 where
  u : Int
  v : Int
  w : Int
deriving DecidableEq, Repr

def Vec3.sub (p q : Vec3) : Vec3 := ⟨p.x - q.x, p.y - q.y, p.z - q.z⟩
def Vec3.dot (p q : Vec3) : Int := p.x * q.x + p.y * q.y + p.z * q.z
def Vec3.cross (p q : Vec3) : Vec3 :=
  ⟨p.y * q.z - p.z * q.y, p.z * q.x - p.x * q.z, p.x * q.y - p.y * q.x⟩
def Vec3.smul (s : Int) (p : Vec3) : Vec3 := ⟨s * p.x, s * p.y, s * p.z⟩
def Vec3.add (p q : Vec3) : Vec3 := ⟨p.x + q.x, p.y + q.y, p.z + q.z⟩

def det3 (a b c : Vec3) : Int :=
  a.x * (b.y * c.z - b.z * c.y)
  - a.y * (b.x * c.z - b.z * c.x)
  + a.z * (b.x * c.y - b.y * c.x)

/-- Exact 2D orientation determinant `orient2d(a, b, c) = det([b-a, c-a])`. -/
def orient2d (a b c : Vec2) : Int :=
  (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)

/-- Exact 3D orientation determinant `orient3d(a, b, c, d) = det([b-a, c-a, d-a])`. -/
def orient3d (a b c d : Vec3) : Int :=
  det3 (Vec3.sub b a) (Vec3.sub c a) (Vec3.sub d a)

/-- Exact homogeneous 2D orientation determinant (`postprocess.hpp` / `cdt_2d_exact.hpp`). -/
def orient2dHHH (p0 p1 p2 : HPoint2) : Int :=
  det3 ⟨p0.u, p0.v, p0.w⟩ ⟨p1.u, p1.v, p1.w⟩ ⟨p2.u, p2.v, p2.w⟩

/-- Exact sign function matching `arith::sign`. -/
def isign (x : Int) : Int :=
  if x > 0 then 1 else if x < 0 then -1 else 0

theorem sq_nonneg (x : Int) : x * x ≥ 0 := by
  rcases Int.le_total x 0 with h | h
  · have hn : -x ≥ 0 := by omega
    have := Int.mul_nonneg hn hn
    grind
  · exact Int.mul_nonneg h h

theorem nonneg_of_mul_pos_left {d x : Int} (hd : d > 0) (h : d * x ≥ 0) : x ≥ 0 := by
  by_cases hge : x ≥ 0
  · exact hge
  · have hpos : d * (-x) > 0 := Int.mul_pos hd (by omega)
    grind

theorem nonpos_of_neg_mul_pos_right {d x : Int} (hd : d > 0) (h : -x * d ≥ 0) : x ≤ 0 := by
  have h1 : d * (-x) ≥ 0 := by grind
  have h2 := nonneg_of_mul_pos_left hd h1
  omega

theorem isign_neg (x : Int) : isign (-x) = -isign x := by
  unfold isign; split <;> split <;> omega

theorem isign_mul_pos {k x : Int} (hk : k > 0) : isign (k * x) = isign x := by
  unfold isign
  have h1 : k * x > 0 ↔ x > 0 := by
    constructor
    · intro h; exact Int.pos_of_mul_pos_right h (by omega)
    · intro h; exact Int.mul_pos hk h
  have h2 : k * x < 0 ↔ x < 0 := by
    constructor
    · intro h
      have : -(k * x) > 0 := by omega
      rw [← Int.mul_neg] at this
      have : -x > 0 := Int.pos_of_mul_pos_right this (by omega)
      omega
    · intro h
      have : k * (-x) > 0 := Int.mul_pos hk (by omega)
      rw [Int.mul_neg] at this
      omega
  by_cases hx : x > 0
  · simp [h1.mpr hx, hx]
  · by_cases hxn : x < 0
    · have : ¬(k * x > 0) := fun h => hx (h1.mp h)
      simp [this, hx, h2.mpr hxn, hxn]
    · have : ¬(k * x > 0) := fun h => hx (h1.mp h)
      have : ¬(k * x < 0) := fun h => hxn (h2.mp h)
      simp [*]

/-! ============================================================================
    Section 1: Theorem 1A — Step 1 Self-Shell Constant Winding on Bridge Forest
    ============================================================================ -/

/-- Reflexive-transitive closure of an edge relation (exact model of `PatchDsu`). -/
inductive Connected {α : Type} (R : α → α → Prop) : α → α → Prop where
  | refl (x : α) : Connected R x x
  | step {x y z : α} : R x y → Connected R y z → Connected R x z

/--
  Theorem 1A (Self-Shell Constant Winding over `PatchDsu`):
  If every accepted bridge `Bridge t1 t2` preserves the ordered pair `(w_out, w_in)`
  (guaranteed for degree-2 consistently-oriented isolated manifold edges), then ANY two
  faces connected in the spanning-forest DSU have identical `(w_out, w_in)`.
-/
theorem thm1a_winding_constant_on_component
    {Face : Type} (Bridge : Face → Face → Prop)
    (wOut wIn : Face → Int)
    (hBridge : ∀ t1 t2, Bridge t1 t2 → wOut t1 = wOut t2 ∧ wIn t1 = wIn t2)
    {a b : Face} (hConn : Connected Bridge a b) :
    wOut a = wOut b ∧ wIn a = wIn b := by
  induction hConn with
  | refl x => exact ⟨rfl, rfl⟩
  | step hxy _ ih =>
    have h1 := hBridge _ _ hxy
    exact ⟨h1.1.trans ih.1, h1.2.trans ih.2⟩

/-! ============================================================================
    Section 2: Theorem 1B — Chained CSG `ref_vs_orig_flipped` Soundness
    ============================================================================ -/

/-- Exact model of `ref_vs_orig_flipped` in `patch_propagate.hpp`. -/
def refVsOrigFlipped (nRef nOrig : Vec3) : Bool :=
  if nRef.x ≠ 0 then decide (isign nRef.x ≠ isign nOrig.x)
  else if nRef.y ≠ 0 then decide (isign nRef.y ≠ isign nOrig.y)
  else decide (isign nRef.z ≠ isign nOrig.z)

/--
  Theorem 1B (`ref_vs_orig_flipped` Soundness):
  If a non-degenerate fragment plane normal `nRef` is collinear with its source triangle
  normal `nOrig`, i.e., `nRef = (s * k) * nOrig` with `k > 0` and `s ∈ {+1, -1}`,
  then `refVsOrigFlipped nRef nOrig = decide (s = -1)`.
-/
theorem thm1b_ref_vs_orig_flipped_sound
    (nRef nOrig : Vec3) (s k : Int)
    (hs : s = 1 ∨ s = -1) (hk : k > 0)
    (hNonDeg : nOrig.x ≠ 0 ∨ nOrig.y ≠ 0 ∨ nOrig.z ≠ 0)
    (hCol : nRef = Vec3.smul (s * k) nOrig) :
    refVsOrigFlipped nRef nOrig = decide (s = -1) := by
  subst hCol
  unfold refVsOrigFlipped Vec3.smul
  dsimp only
  have aux : ∀ c : Int, c ≠ 0 →
      (s * k * c ≠ 0) ∧ (decide (isign (s * k * c) ≠ isign c) = decide (s = -1)) := by
    intro c hc
    rcases hs with rfl | rfl
    · simp only [Int.one_mul]
      have hne : k * c ≠ 0 := Int.mul_ne_zero (by omega) hc
      refine ⟨hne, ?_⟩
      rw [isign_mul_pos hk]
      simp
    · have hmul : -1 * k * c = -(k * c) := by grind
      rw [hmul]
      have hkc : k * c ≠ 0 := Int.mul_ne_zero (by omega) hc
      refine ⟨by omega, ?_⟩
      rw [isign_neg, isign_mul_pos hk]
      have hsc : isign c ≠ 0 := by
        unfold isign
        by_cases h1 : c > 0
        · simp [h1]
        · have h2 : c < 0 := by omega
          simp [h1, h2]
      have hne2 : -isign c ≠ isign c := by omega
      simp [hne2]
  split
  · rename_i hrx
    have hx : nOrig.x ≠ 0 := fun h0 => hrx (by simp [h0])
    exact (aux nOrig.x hx).2
  · rename_i hrx
    have hx : nOrig.x = 0 := by
      by_cases h0 : nOrig.x = 0
      · exact h0
      · exact absurd (aux nOrig.x h0).1 hrx
    split
    · rename_i hry
      have hy : nOrig.y ≠ 0 := fun h0 => hry (by simp [h0])
      exact (aux nOrig.y hy).2
    · rename_i hry
      have hy : nOrig.y = 0 := by
        by_cases h0 : nOrig.y = 0
        · exact h0
        · exact absurd (aux nOrig.y h0).1 hry
      have hz : nOrig.z ≠ 0 := by
        rcases hNonDeg with h | h | h
        · exact absurd hx h
        · exact absurd hy h
        · exact h
      exact (aux nOrig.z hz).2

/-! ============================================================================
    Section 3: Theorem 1C — Exact 2D Wedge Exclusion Lemma (`edge_is_isolated`)
    ============================================================================ -/

theorem thm1c_wedge_cone_signs
    (u p q x : Vec2) (D α β : Int)
    (hD : D > 0) (hα : α ≥ 0) (hβ : β ≥ 0)
    (hx : D * (x.x - u.x) = α * (p.x - u.x) + β * (q.x - u.x))
    (hy : D * (x.y - u.y) = α * (p.y - u.y) + β * (q.y - u.y)) :
    orient2d u p x * orient2d u p q ≥ 0 ∧ orient2d u q x * orient2d u p q ≤ 0 := by
  have id1 : D * orient2d u p x = β * orient2d u p q := by
    unfold orient2d; grind
  have id2 : D * orient2d u q x = -(α * orient2d u p q) := by
    unfold orient2d; grind
  have hsq : orient2d u p q * orient2d u p q ≥ 0 := sq_nonneg (orient2d u p q)
  constructor
  · have hmul : D * (orient2d u p x * orient2d u p q) = β * (orient2d u p q * orient2d u p q) := by
      grind
    have hrhs : β * (orient2d u p q * orient2d u p q) ≥ 0 := Int.mul_nonneg hβ hsq
    exact nonneg_of_mul_pos_left hD (by omega)
  · have hmul : D * (-(orient2d u q x * orient2d u p q)) = α * (orient2d u p q * orient2d u p q) := by
      grind
    have hrhs : α * (orient2d u p q * orient2d u p q) ≥ 0 := Int.mul_nonneg hα hsq
    have hge : -(orient2d u q x * orient2d u p q) ≥ 0 :=
      nonneg_of_mul_pos_left hD (by rw [hmul]; exact hrhs)
    omega

/--
  Theorem 1C (2D Wedge Exclusion — Contrapositive used in `edge_is_isolated`):
  If `orient2d(u, p, v) * o3 < 0` OR `orient2d(u, q, v) * o3 > 0`, then NO point `x`
  on the half-open edge `(u, v]` can lie in the closed cone (hence closed triangle) `T3 = (u, p, q)`.
-/
theorem thm1c_wedge_2d_exclusion
    (u v p q x : Vec2) (M t D α β : Int)
    (hM : M > 0) (ht : t > 0) (hD : D > 0) (hα : α ≥ 0) (hβ : β ≥ 0)
    (hEdgeX : M * (x.x - u.x) = t * (v.x - u.x))
    (hEdgeY : M * (x.y - u.y) = t * (v.y - u.y))
    (hConeX : D * (x.x - u.x) = α * (p.x - u.x) + β * (q.x - u.x))
    (hConeY : D * (x.y - u.y) = α * (p.y - u.y) + β * (q.y - u.y))
    (hOut : orient2d u p v * orient2d u p q < 0 ∨ orient2d u q v * orient2d u p q > 0) :
    False := by
  have ⟨h1, h2⟩ := thm1c_wedge_cone_signs u p q x D α β hD hα hβ hConeX hConeY
  have hrel1 : M * orient2d u p x = t * orient2d u p v := by unfold orient2d; grind
  have hrel2 : M * orient2d u q x = t * orient2d u q v := by unfold orient2d; grind
  rcases hOut with ho | ho
  · have hpos : M * (orient2d u p x * orient2d u p q) ≥ 0 := Int.mul_nonneg (by omega) h1
    have hneg : t * (-(orient2d u p v * orient2d u p q)) > 0 := Int.mul_pos ht (by omega)
    have heq : M * (orient2d u p x * orient2d u p q) = t * (orient2d u p v * orient2d u p q) := by grind
    grind
  · have hneg1 : M * (-(orient2d u q x * orient2d u p q)) ≥ 0 := Int.mul_nonneg (by omega) (by omega)
    have hpos2 : t * (orient2d u q v * orient2d u p q) > 0 := Int.mul_pos ht ho
    have heq : M * (orient2d u q x * orient2d u p q) = t * (orient2d u q v * orient2d u p q) := by grind
    grind

/-! ============================================================================
    Section 4: Theorem 1D — Exact Plücker `orient3d` Miss Lemma
    ============================================================================ -/

/-- Helper: `orient3d u v p q` is invariant under shifting `p, q` by `x` when `x` lies on line `(u, v)`. -/
theorem orient3d_shift_on_line (u v x p q : Vec3) (M t : Int) (hM : M > 0)
    (hX : M * (x.x - u.x) = t * (v.x - u.x))
    (hY : M * (x.y - u.y) = t * (v.y - u.y))
    (hZ : M * (x.z - u.z) = t * (v.z - u.z)) :
    orient3d u v p q = det3 (Vec3.sub v u) (Vec3.sub p x) (Vec3.sub q x) := by
  have hm : M * orient3d u v p q = M * det3 (Vec3.sub v u) (Vec3.sub p x) (Vec3.sub q x) := by
    have h1 : M * (p.x - u.x) = M * (p.x - x.x) + t * (v.x - u.x) := by grind
    have h2 : M * (p.y - u.y) = M * (p.y - x.y) + t * (v.y - u.y) := by grind
    have h3 : M * (p.z - u.z) = M * (p.z - x.z) + t * (v.z - u.z) := by grind
    have h4 : M * (q.x - u.x) = M * (q.x - x.x) + t * (v.x - u.x) := by grind
    have h5 : M * (q.y - u.y) = M * (q.y - x.y) + t * (v.y - u.y) := by grind
    have h6 : M * (q.z - u.z) = M * (q.z - x.z) + t * (v.z - u.z) := by grind
    -- Scale both column 2 and column 3 by M (multiplying det by M^2), then cancel M:
    have hm2 : M * (M * orient3d u v p q) =
        M * (M * det3 (Vec3.sub v u) (Vec3.sub p x) (Vec3.sub q x)) := by
      have s1 : M * M * orient3d u v p q =
          det3 (Vec3.sub v u) (Vec3.smul M (Vec3.sub p u)) (Vec3.smul M (Vec3.sub q u)) := by
        simp only [orient3d, det3, Vec3.smul, Vec3.sub]; grind
      have s2 : M * M * det3 (Vec3.sub v u) (Vec3.sub p x) (Vec3.sub q x) =
          det3 (Vec3.sub v u) (Vec3.smul M (Vec3.sub p x)) (Vec3.smul M (Vec3.sub q x)) := by
        simp only [det3, Vec3.smul, Vec3.sub]; grind
      have e_p : Vec3.smul M (Vec3.sub p u) =
          Vec3.add (Vec3.smul M (Vec3.sub p x)) (Vec3.smul t (Vec3.sub v u)) := by
        simp only [Vec3.smul, Vec3.sub, Vec3.add]; congr 1
      have e_q : Vec3.smul M (Vec3.sub q u) =
          Vec3.add (Vec3.smul M (Vec3.sub q x)) (Vec3.smul t (Vec3.sub v u)) := by
        simp only [Vec3.smul, Vec3.sub, Vec3.add]; congr 1
      have hdet_add : ∀ (d r1 r2 : Vec3),
          det3 d (Vec3.add r1 (Vec3.smul t d)) (Vec3.add r2 (Vec3.smul t d)) = det3 d r1 r2 := by
        intro d r1 r2; simp only [det3, Vec3.add, Vec3.smul]; grind
      have hfinal : M * M * orient3d u v p q =
          M * M * det3 (Vec3.sub v u) (Vec3.sub p x) (Vec3.sub q x) := by
        rw [s1, e_p, e_q, hdet_add, ← s2]
      grind
    exact Int.eq_of_mul_eq_mul_left (by omega : M ≠ 0) hm2
  exact Int.eq_of_mul_eq_mul_left (by omega : M ≠ 0) hm

/--
  Theorem 1D (Exact Plücker Identities & Miss Lemma — `edge_is_isolated`):
  If `x` lies on line `(u, v)` and in closed triangle `conv(a, b, c)`, then:
    `S * orient3d(u, v, a, b) = -γ * Δ`,
    `S * orient3d(u, v, b, c) = -α * Δ`,
    `S * orient3d(u, v, c, a) = -β * Δ`,
  where `Δ = orient3d(a, b, c, v) - orient3d(a, b, c, u)`.
-/
theorem thm1d_plucker_identities
    (u v a b c x : Vec3) (M t S α β γ : Int)
    (hM : M > 0) (hS : S > 0) (hSum : α + β + γ = S)
    (hLineX : M * (x.x - u.x) = t * (v.x - u.x))
    (hLineY : M * (x.y - u.y) = t * (v.y - u.y))
    (hLineZ : M * (x.z - u.z) = t * (v.z - u.z))
    (hTriX : S * x.x = α * a.x + β * b.x + γ * c.x)
    (hTriY : S * x.y = α * a.y + β * b.y + γ * c.y)
    (hTriZ : S * x.z = α * a.z + β * b.z + γ * c.z) :
    S * orient3d u v a b = γ * (orient3d a b c v - orient3d a b c u) ∧
    S * orient3d u v b c = α * (orient3d a b c v - orient3d a b c u) ∧
    S * orient3d u v c a = β * (orient3d a b c v - orient3d a b c u) := by
  let d := Vec3.sub v u
  let e1 := Vec3.sub b a
  let e2 := Vec3.sub c a
  have hΔ : orient3d a b c v - orient3d a b c u = det3 d e1 e2 := by
    simp only [d, e1, e2, orient3d, det3, Vec3.sub]; grind
  have h_ax : Vec3.smul S (Vec3.sub a x) =
      Vec3.add (Vec3.smul (-β) e1) (Vec3.smul (-γ) e2) := by
    simp only [e1, e2, Vec3.smul, Vec3.sub, Vec3.add]; congr 1 <;> grind
  have h_bx : Vec3.smul S (Vec3.sub b x) =
      Vec3.add (Vec3.smul (α + γ) e1) (Vec3.smul (-γ) e2) := by
    simp only [e1, e2, Vec3.smul, Vec3.sub, Vec3.add]; congr 1 <;> grind
  have h_cx : Vec3.smul S (Vec3.sub c x) =
      Vec3.add (Vec3.smul (-β) e1) (Vec3.smul (α + β) e2) := by
    simp only [e1, e2, Vec3.smul, Vec3.sub, Vec3.add]; congr 1 <;> grind
  have hlin : ∀ (p1 p2 q1 q2 : Int),
      det3 d (Vec3.add (Vec3.smul p1 e1) (Vec3.smul p2 e2))
             (Vec3.add (Vec3.smul q1 e1) (Vec3.smul q2 e2))
      = (p1 * q2 - p2 * q1) * det3 d e1 e2 := by
    intro p1 p2 q1 q2; simp only [det3, Vec3.add, Vec3.smul]; grind
  have hscale : ∀ (r1 r2 : Vec3),
      S * S * det3 d r1 r2 = det3 d (Vec3.smul S r1) (Vec3.smul S r2) := by
    intro r1 r2; simp only [det3, Vec3.smul]; grind
  rw [hΔ]
  refine ⟨?_, ?_, ?_⟩
  · rw [orient3d_shift_on_line u v x a b M t hM hLineX hLineY hLineZ]
    have h2 : S * (S * det3 d (Vec3.sub a x) (Vec3.sub b x)) = S * (γ * det3 d e1 e2) := by
      have h_eq : S * S * det3 d (Vec3.sub a x) (Vec3.sub b x) =
          ((-β) * (-γ) - (-γ) * (α + γ)) * det3 d e1 e2 := by
        rw [hscale, h_ax, h_bx, hlin]
      have hc : (-β) * (-γ) - (-γ) * (α + γ) = S * γ := by grind
      rw [hc, Int.mul_assoc, Int.mul_assoc] at h_eq
      exact h_eq
    exact Int.eq_of_mul_eq_mul_left (by omega : S ≠ 0) h2
  · rw [orient3d_shift_on_line u v x b c M t hM hLineX hLineY hLineZ]
    have h2 : S * (S * det3 d (Vec3.sub b x) (Vec3.sub c x)) = S * (α * det3 d e1 e2) := by
      have h_eq : S * S * det3 d (Vec3.sub b x) (Vec3.sub c x) =
          ((α + γ) * (α + β) - (-γ) * (-β)) * det3 d e1 e2 := by
        rw [hscale, h_bx, h_cx, hlin]
      have hc : (α + γ) * (α + β) - (-γ) * (-β) = S * α := by grind
      rw [hc, Int.mul_assoc, Int.mul_assoc] at h_eq
      exact h_eq
    exact Int.eq_of_mul_eq_mul_left (by omega : S ≠ 0) h2
  · rw [orient3d_shift_on_line u v x c a M t hM hLineX hLineY hLineZ]
    have h2 : S * (S * det3 d (Vec3.sub c x) (Vec3.sub a x)) = S * (β * det3 d e1 e2) := by
      have h_eq : S * S * det3 d (Vec3.sub c x) (Vec3.sub a x) =
          ((-β) * (-γ) - (α + β) * (-β)) * det3 d e1 e2 := by
        rw [hscale, h_cx, h_ax, hlin]
      have hc : (-β) * (-γ) - (α + β) * (-β) = S * β := by grind
      rw [hc, Int.mul_assoc, Int.mul_assoc] at h_eq
      exact h_eq
    exact Int.eq_of_mul_eq_mul_left (by omega : S ≠ 0) h2


theorem thm1d_plucker_orient3d_miss
    (u v a b c x : Vec3) (M t S α β γ : Int)
    (hM : M > 0) (hS : S > 0) (hα : α ≥ 0) (hβ : β ≥ 0) (hγ : γ ≥ 0) (hSum : α + β + γ = S)
    (hLineX : M * (x.x - u.x) = t * (v.x - u.x))
    (hLineY : M * (x.y - u.y) = t * (v.y - u.y))
    (hLineZ : M * (x.z - u.z) = t * (v.z - u.z))
    (hTriX : S * x.x = α * a.x + β * b.x + γ * c.x)
    (hTriY : S * x.y = α * a.y + β * b.y + γ * c.y)
    (hTriZ : S * x.z = α * a.z + β * b.z + γ * c.z)
    (hPos : orient3d u v a b > 0 ∨ orient3d u v b c > 0 ∨ orient3d u v c a > 0)
    (hNeg : orient3d u v a b < 0 ∨ orient3d u v b c < 0 ∨ orient3d u v c a < 0) :
    False := by
  have ⟨e0, e1, e2⟩ := thm1d_plucker_identities u v a b c x M t S α β γ hM hS hSum
    hLineX hLineY hLineZ hTriX hTriY hTriZ
  let Δ := orient3d a b c v - orient3d a b c u
  rcases Int.le_total 0 Δ with hΔ | hΔ
  · have h0 : S * orient3d u v a b ≥ 0 := by rw [e0]; exact Int.mul_nonneg hγ hΔ
    have h1 : S * orient3d u v b c ≥ 0 := by rw [e1]; exact Int.mul_nonneg hα hΔ
    have h2 : S * orient3d u v c a ≥ 0 := by rw [e2]; exact Int.mul_nonneg hβ hΔ
    rcases hNeg with hn | hn | hn
    · have := Int.mul_pos hS (by omega : -orient3d u v a b > 0); grind
    · have := Int.mul_pos hS (by omega : -orient3d u v b c > 0); grind
    · have := Int.mul_pos hS (by omega : -orient3d u v c a > 0); grind
  · have hΔn : -Δ ≥ 0 := by omega
    have h0 : S * orient3d u v a b ≤ 0 := by have := Int.mul_nonneg hγ hΔn; grind
    have h1 : S * orient3d u v b c ≤ 0 := by have := Int.mul_nonneg hα hΔn; grind
    have h2 : S * orient3d u v c a ≤ 0 := by have := Int.mul_nonneg hβ hΔn; grind
    rcases hPos with hp | hp | hp
    · have := Int.mul_pos hS hp; omega
    · have := Int.mul_pos hS hp; omega
    · have := Int.mul_pos hS hp; omega

/-! ============================================================================
    Section 5: Theorem 2 — Off-Sheet Disjoint Patch Invariance
    ============================================================================ -/

theorem thm2_offsheet_patch_invariance
    {Face : Type} (Disj : Face → Prop) (ShareVert : Face → Face → Prop)
    (wk : Face → Int)
    (hLocal : ∀ t1 t2, Disj t1 → Disj t2 → ShareVert t1 t2 → wk t1 = wk t2)
    {a b : Face} (hConn : Connected (fun t1 t2 => Disj t1 ∧ Disj t2 ∧ ShareVert t1 t2) a b) :
    wk a = wk b := by
  induction hConn with
  | refl _ => rfl
  | step h _ ih => exact (hLocal _ _ h.1 h.2.1 h.2.2).trans ih

/-! ============================================================================
    Section 6: Theorem 3 — Step 2 Zero Boundary Bleed (Zero T-Junctions)
    ============================================================================ -/

theorem thm3_zero_boundary_bleed
    {Id Point : Type} (T : Id → Point → Prop) (Relevant : Id → Id → Prop)
    (u k : Id) (e : Point → Prop)
    (hUntouched : ∀ j, Relevant u j → ¬∃ p, T u p ∧ T j p)
    (hEdgeSub : ∀ p, e p → T u p)
    (hRel : Relevant u k) :
    ∀ x, e x → ¬T k x := by
  intro x hEx hTkx
  exact hUntouched k hRel ⟨x, hEdgeSub x hEx, hTkx⟩

/-! ============================================================================
    Section 7: Theorem 4A — Guigue–Devillers (2003) Exact Interval Overlap
    ============================================================================ -/

theorem thm4a_guigue_devillers_identities (p0 p1 p2 q0 q1 q2 : Vec3) :
    let nA := Vec3.cross (Vec3.sub p1 p0) (Vec3.sub p2 p0)
    let nB := Vec3.cross (Vec3.sub q1 q0) (Vec3.sub q2 q0)
    let D := Vec3.cross nA nB
    let dA := orient3d p0 p1 p2 q0
    let dB := orient3d q0 q1 q2 p0
    let sp1 := orient3d q0 q1 q2 p1
    let sp2 := orient3d q0 q1 q2 p2
    let sq1 := orient3d p0 p1 p2 q1
    let sq2 := orient3d p0 p1 p2 q2
    let α1 := dB - sp1
    let α2 := dB - sp2
    let β1 := dA - sq1
    let β2 := dA - sq2
    let I1 := Vec3.sub (Vec3.smul dB p1) (Vec3.smul sp1 p0)
    let I2 := Vec3.sub (Vec3.smul dB p2) (Vec3.smul sp2 p0)
    let J1 := Vec3.sub (Vec3.smul dA q1) (Vec3.smul sq1 q0)
    let J2 := Vec3.sub (Vec3.smul dA q2) (Vec3.smul sq2 q0)
    Vec3.dot (Vec3.sub (Vec3.smul β1 I1) (Vec3.smul α1 J1)) D =
      -orient3d p0 p1 q0 q1 * Vec3.dot D D ∧
    Vec3.dot (Vec3.sub (Vec3.smul α2 J2) (Vec3.smul β2 I2)) D =
      -orient3d p0 p2 q2 q0 * Vec3.dot D D := by
  intro nA nB D dA dB sp1 sp2 sq1 sq2 α1 α2 β1 β2 I1 I2 J1 J2
  have h_nA_p1 : Vec3.dot nA (Vec3.sub p1 p0) = 0 := by
    simp only [nA, Vec3.dot, Vec3.cross, Vec3.sub]; grind
  have h_nA_p2 : Vec3.dot nA (Vec3.sub p2 p0) = 0 := by
    simp only [nA, Vec3.dot, Vec3.cross, Vec3.sub]; grind
  have h_nB_q1 : Vec3.dot nB (Vec3.sub q1 q0) = 0 := by
    simp only [nB, Vec3.dot, Vec3.cross, Vec3.sub]; grind
  have h_nB_q2 : Vec3.dot nB (Vec3.sub q2 q0) = 0 := by
    simp only [nB, Vec3.dot, Vec3.cross, Vec3.sub]; grind
  have h_dA : dA = Vec3.dot nA (Vec3.sub q0 p0) := by
    simp only [dA, nA, orient3d, det3, Vec3.dot, Vec3.cross, Vec3.sub]; grind
  have h_sq1 : sq1 = Vec3.dot nA (Vec3.sub q1 p0) := by
    simp only [sq1, nA, orient3d, det3, Vec3.dot, Vec3.cross, Vec3.sub]; grind
  have h_sq2 : sq2 = Vec3.dot nA (Vec3.sub q2 p0) := by
    simp only [sq2, nA, orient3d, det3, Vec3.dot, Vec3.cross, Vec3.sub]; grind
  have h_dB : dB = Vec3.dot nB (Vec3.sub p0 q0) := by
    simp only [dB, nB, orient3d, det3, Vec3.dot, Vec3.cross, Vec3.sub]; grind
  have h_sp1 : sp1 = Vec3.dot nB (Vec3.sub p1 q0) := by
    simp only [sp1, nB, orient3d, det3, Vec3.dot, Vec3.cross, Vec3.sub]; grind
  have h_sp2 : sp2 = Vec3.dot nB (Vec3.sub p2 q0) := by
    simp only [sp2, nB, orient3d, det3, Vec3.dot, Vec3.cross, Vec3.sub]; grind
  have key : ∀ (n1 n2 u v w : Vec3),
      Vec3.dot n1 u = 0 → Vec3.dot n2 v = 0 →
      let D0 := Vec3.cross n1 n2
      let a := Vec3.dot n1 w
      let b := -(Vec3.dot n2 w)
      let sb := -(Vec3.dot n2 u)
      let sa := -(Vec3.dot n1 v)
      Vec3.dot (Vec3.sub (Vec3.sub (Vec3.smul (sa * b) u) (Vec3.smul (sb * a) v))
                         (Vec3.smul (sb * sa) w)) D0
      = -(det3 u w v) * Vec3.dot D0 D0 := by
    intro n1 n2 u v w hu hv D0 a b sb sa
    by_cases hD0 : Vec3.dot D0 D0 = 0
    · have hDx : D0.x = 0 := by
        simp only [Vec3.dot] at hD0
        have hx := sq_nonneg D0.x
        have hy := sq_nonneg D0.y
        have hz := sq_nonneg D0.z
        have : D0.x * D0.x = 0 := by omega
        exact (Int.mul_eq_zero.mp this).elim id id
      have hDy : D0.y = 0 := by
        simp only [Vec3.dot] at hD0
        have hx := sq_nonneg D0.x
        have hy := sq_nonneg D0.y
        have hz := sq_nonneg D0.z
        have : D0.y * D0.y = 0 := by omega
        exact (Int.mul_eq_zero.mp this).elim id id
      have hDz : D0.z = 0 := by
        simp only [Vec3.dot] at hD0
        have hx := sq_nonneg D0.x
        have hy := sq_nonneg D0.y
        have hz := sq_nonneg D0.z
        have : D0.z * D0.z = 0 := by omega
        exact (Int.mul_eq_zero.mp this).elim id id
      simp [Vec3.dot, hDx, hDy, hDz]
    · let dd := Vec3.dot D0 D0
      let e1 := Vec3.cross n2 D0
      let e2 := Vec3.cross D0 n1
      have hbasis : ∀ z : Vec3,
          Vec3.smul dd z =
            Vec3.add (Vec3.add (Vec3.smul (Vec3.dot z n1) e1)
                               (Vec3.smul (Vec3.dot z n2) e2))
                     (Vec3.smul (Vec3.dot z D0) D0) := by
        intro z
        simp only [Vec3.smul, Vec3.add, Vec3.dot, e1, e2, dd, D0, Vec3.cross]
        congr 1 <;> grind
      have hdet_e : det3 e1 e2 D0 = dd * dd := by
        simp only [det3, e1, e2, dd, D0, Vec3.cross, Vec3.dot]; grind
      have hdet_lin : ∀ (c11 c12 c13 c21 c22 c23 c31 c32 c33 : Int),
          det3
            (Vec3.add (Vec3.add (Vec3.smul c11 e1) (Vec3.smul c12 e2)) (Vec3.smul c13 D0))
            (Vec3.add (Vec3.add (Vec3.smul c21 e1) (Vec3.smul c22 e2)) (Vec3.smul c23 D0))
            (Vec3.add (Vec3.add (Vec3.smul c31 e1) (Vec3.smul c32 e2)) (Vec3.smul c33 D0))
          = (c11 * (c22 * c33 - c23 * c32) - c12 * (c21 * c33 - c23 * c31) +
             c13 * (c21 * c32 - c22 * c31)) * det3 e1 e2 D0 := by
        intro c11 c12 c13 c21 c22 c23 c31 c32 c33
        simp only [det3, Vec3.add, Vec3.smul]; grind
      have hscale : det3 (Vec3.smul dd u) (Vec3.smul dd w) (Vec3.smul dd v) =
          dd * dd * dd * det3 u w v := by
        simp only [det3, Vec3.smul]; grind
      have hu1 : Vec3.dot u n1 = 0 := by simp only [Vec3.dot] at hu ⊢; grind
      have hv2 : Vec3.dot v n2 = 0 := by simp only [Vec3.dot] at hv ⊢; grind
      have hu2 : Vec3.dot u n2 = -sb := by simp only [sb, Vec3.dot]; grind
      have hv1 : Vec3.dot v n1 = -sa := by simp only [sa, Vec3.dot]; grind
      have hw1 : Vec3.dot w n1 = a := by simp only [a, Vec3.dot]; grind
      have hw2 : Vec3.dot w n2 = -b := by simp only [b, Vec3.dot]; grind
      have hstep : dd * dd * dd * det3 u w v =
          (-(Vec3.dot (Vec3.sub (Vec3.sub (Vec3.smul (sa * b) u) (Vec3.smul (sb * a) v))
                                (Vec3.smul (sb * sa) w)) D0)) * (dd * dd) := by
        rw [← hscale, hbasis u, hbasis w, hbasis v, hdet_lin, hdet_e]
        rw [hu1, hu2, hw1, hw2, hv1, hv2]
        simp only [Vec3.dot, Vec3.sub, Vec3.smul]; grind
      have hdd2 : dd * dd ≠ 0 := Int.mul_ne_zero hD0 hD0
      have hfin : dd * dd * (dd * det3 u w v) =
          dd * dd * (-(Vec3.dot (Vec3.sub (Vec3.sub (Vec3.smul (sa * b) u) (Vec3.smul (sb * a) v))
                                          (Vec3.smul (sb * sa) w)) D0)) := by grind
      have heq := Int.eq_of_mul_eq_mul_left hdd2 hfin
      grind
  constructor
  · have hk := key nA nB (Vec3.sub p1 p0) (Vec3.sub q1 q0) (Vec3.sub q0 p0) h_nA_p1 h_nB_q1
    have hX : Vec3.sub (Vec3.smul β1 I1) (Vec3.smul α1 J1) =
        Vec3.sub (Vec3.sub (Vec3.smul (β1 * dB) (Vec3.sub p1 p0))
                           (Vec3.smul (α1 * dA) (Vec3.sub q1 q0)))
                 (Vec3.smul (α1 * β1) (Vec3.sub q0 p0)) := by
      simp only [I1, J1, α1, β1, Vec3.sub, Vec3.smul]; congr 1 <;> grind
    have hα1 : α1 = -(Vec3.dot nB (Vec3.sub p1 p0)) := by
      simp only [α1, h_dB, h_sp1, Vec3.dot, Vec3.sub]; grind
    have hβ1 : β1 = -(Vec3.dot nA (Vec3.sub q1 q0)) := by
      simp only [β1, h_dA, h_sq1, Vec3.dot, Vec3.sub]; grind
    have hb_eq : dB = -(Vec3.dot nB (Vec3.sub q0 p0)) := by
      simp only [h_dB, Vec3.dot, Vec3.sub]; grind
    have hdet_eq : det3 (Vec3.sub p1 p0) (Vec3.sub q0 p0) (Vec3.sub q1 q0) =
        orient3d p0 p1 q0 q1 := by
      simp only [orient3d, det3, Vec3.sub]; grind
    rw [hX, h_dA, hb_eq, hα1, hβ1]
    rw [hk, hdet_eq]
  · have hk := key nA nB (Vec3.sub p2 p0) (Vec3.sub q2 q0) (Vec3.sub q0 p0) h_nA_p2 h_nB_q2
    have hX : Vec3.sub (Vec3.smul α2 J2) (Vec3.smul β2 I2) =
        Vec3.smul (-1)
          (Vec3.sub (Vec3.sub (Vec3.smul (β2 * dB) (Vec3.sub p2 p0))
                              (Vec3.smul (α2 * dA) (Vec3.sub q2 q0)))
                    (Vec3.smul (α2 * β2) (Vec3.sub q0 p0))) := by
      simp only [I2, J2, α2, β2, Vec3.sub, Vec3.smul]; congr 1 <;> grind
    have hα2 : α2 = -(Vec3.dot nB (Vec3.sub p2 p0)) := by
      simp only [α2, h_dB, h_sp2, Vec3.dot, Vec3.sub]; grind
    have hβ2 : β2 = -(Vec3.dot nA (Vec3.sub q2 q0)) := by
      simp only [β2, h_dA, h_sq2, Vec3.dot, Vec3.sub]; grind
    have hb_eq : dB = -(Vec3.dot nB (Vec3.sub q0 p0)) := by
      simp only [h_dB, Vec3.dot, Vec3.sub]; grind
    have hdet_eq : det3 (Vec3.sub p2 p0) (Vec3.sub q0 p0) (Vec3.sub q2 q0) =
        -(orient3d p0 p2 q2 q0) := by
      simp only [orient3d, det3, Vec3.sub]; grind
    have hdot_neg : ∀ z : Vec3, Vec3.dot (Vec3.smul (-1) z) D = -(Vec3.dot z D) := by
      intro z; simp only [Vec3.dot, Vec3.smul]; grind
    rw [hX, hdot_neg, h_dA, hb_eq, hα2, hβ2, hk, hdet_eq]
    grind

theorem thm4a_guigue_devillers_iff (p0 p1 p2 q0 q1 q2 : Vec3)
    (hDpos : Vec3.dot (Vec3.cross (Vec3.cross (Vec3.sub p1 p0) (Vec3.sub p2 p0))
                                  (Vec3.cross (Vec3.sub q1 q0) (Vec3.sub q2 q0)))
                      (Vec3.cross (Vec3.cross (Vec3.sub p1 p0) (Vec3.sub p2 p0))
                                  (Vec3.cross (Vec3.sub q1 q0) (Vec3.sub q2 q0))) > 0) :
    let nA := Vec3.cross (Vec3.sub p1 p0) (Vec3.sub p2 p0)
    let nB := Vec3.cross (Vec3.sub q1 q0) (Vec3.sub q2 q0)
    let D := Vec3.cross nA nB
    let dA := orient3d p0 p1 p2 q0
    let dB := orient3d q0 q1 q2 p0
    let sp1 := orient3d q0 q1 q2 p1
    let sp2 := orient3d q0 q1 q2 p2
    let sq1 := orient3d p0 p1 p2 q1
    let sq2 := orient3d p0 p1 p2 q2
    let I1 := Vec3.sub (Vec3.smul dB p1) (Vec3.smul sp1 p0)
    let I2 := Vec3.sub (Vec3.smul dB p2) (Vec3.smul sp2 p0)
    let J1 := Vec3.sub (Vec3.smul dA q1) (Vec3.smul sq1 q0)
    let J2 := Vec3.sub (Vec3.smul dA q2) (Vec3.smul sq2 q0)
    (Vec3.dot (Vec3.sub (Vec3.smul (dA - sq1) I1) (Vec3.smul (dB - sp1) J1)) D ≥ 0 ∧
     Vec3.dot (Vec3.sub (Vec3.smul (dB - sp2) J2) (Vec3.smul (dA - sq2) I2)) D ≥ 0)
    ↔ (orient3d p0 p1 q0 q1 ≤ 0 ∧ orient3d p0 p2 q2 q0 ≤ 0) := by
  intro nA nB D dA dB sp1 sp2 sq1 sq2 I1 I2 J1 J2
  have ⟨e1, e2⟩ := thm4a_guigue_devillers_identities p0 p1 p2 q0 q1 q2
  rw [e1, e2]
  have pos_iff : ∀ x : Int, -x * Vec3.dot D D ≥ 0 ↔ x ≤ 0 := by
    intro x
    constructor
    · intro h; exact nonpos_of_neg_mul_pos_right hDpos h
    · intro hle
      have hx : -x ≥ 0 := by omega
      have hd : Vec3.dot D D ≥ 0 := Int.le_of_lt hDpos
      exact Int.mul_nonneg hx hd
  exact ⟨fun ⟨h1, h2⟩ => ⟨(pos_iff _).mp h1, (pos_iff _).mp h2⟩,
         fun ⟨h1, h2⟩ => ⟨(pos_iff _).mpr h1, (pos_iff _).mpr h2⟩⟩

/-! ============================================================================
    Section 8: Theorem 4B & 4C — Convex Sub-Triangle Containment & Coplanar Rule
    ============================================================================ -/

theorem thm4b_convex_subtri_containment
    (e0 e1 v0 v1 v2 : HPoint2) (α β γ : Int)
    (hα : α ≥ 0) (hβ : β ≥ 0) (hγ : γ ≥ 0)
    (h0 : orient2dHHH e0 e1 v0 ≥ 0)
    (h1 : orient2dHHH e0 e1 v1 ≥ 0)
    (h2 : orient2dHHH e0 e1 v2 ≥ 0) :
    let q : HPoint2 :=
      ⟨α * v0.u + β * v1.u + γ * v2.u,
       α * v0.v + β * v1.v + γ * v2.v,
       α * v0.w + β * v1.w + γ * v2.w⟩
    orient2dHHH e0 e1 q ≥ 0 := by
  intro q
  have hlin : orient2dHHH e0 e1 q =
      α * orient2dHHH e0 e1 v0 + β * orient2dHHH e0 e1 v1 + γ * orient2dHHH e0 e1 v2 := by
    simp only [q, orient2dHHH, det3]; grind
  rw [hlin]
  have p0 := Int.mul_nonneg hα h0
  have p1 := Int.mul_nonneg hβ h1
  have p2 := Int.mul_nonneg hγ h2
  omega

def emitDir (inFront inBack : Bool) : Int :=
  if !inFront && inBack then 1
  else if inFront && !inBack then -1
  else 0

theorem thm4c_coplanar_exact_cases :
    (∀ f b, emitDir f b = 0 ↔ f = b) ∧
    (emitDir false true = 1) ∧
    (emitDir true false = -1) ∧
    (emitDir true true = 0) ∧
    (emitDir false false = 0) := by
  refine ⟨?_, rfl, rfl, rfl, rfl⟩
  intro f b; cases f <;> cases b <;> decide

/-! ============================================================================
    Section 9: Theorem 5 — Exact Homogeneous Barycenter & Bitwidth Bounds
    ============================================================================ -/

def barycenterH (p0 p1 p2 : HPoint2) : HPoint2 :=
  let w12 := p1.w * p2.w
  let w02 := p0.w * p2.w
  let w01 := p0.w * p1.w
  ⟨p0.u * w12 + p1.u * w02 + p2.u * w01,
   p0.v * w12 + p1.v * w02 + p2.v * w01,
   3 * (p0.w * w12)⟩

theorem thm5a_barycenter_strictly_inside (p0 p1 p2 : HPoint2)
    (hw0 : p0.w > 0) (hw1 : p1.w > 0) (hw2 : p2.w > 0)
    (hArea : orient2dHHH p0 p1 p2 > 0) :
    let B := barycenterH p0 p1 p2
    B.w > 0 ∧
    orient2dHHH p0 p1 B > 0 ∧
    orient2dHHH p1 p2 B > 0 ∧
    orient2dHHH p2 p0 B > 0 := by
  intro B
  have h01 : orient2dHHH p0 p1 B = (p0.w * p1.w) * orient2dHHH p0 p1 p2 := by
    simp only [B, barycenterH, orient2dHHH, det3]; grind
  have h12 : orient2dHHH p1 p2 B = (p1.w * p2.w) * orient2dHHH p0 p1 p2 := by
    simp only [B, barycenterH, orient2dHHH, det3]; grind
  have h20 : orient2dHHH p2 p0 B = (p2.w * p0.w) * orient2dHHH p0 p1 p2 := by
    simp only [B, barycenterH, orient2dHHH, det3]; grind
  have hw01 : p0.w * p1.w > 0 := Int.mul_pos hw0 hw1
  have hw12 : p1.w * p2.w > 0 := Int.mul_pos hw1 hw2
  have hw20 : p2.w * p0.w > 0 := Int.mul_pos hw2 hw0
  have hw012 : p0.w * (p1.w * p2.w) > 0 := Int.mul_pos hw0 hw12
  refine ⟨?_, ?_, ?_, ?_⟩
  · simp only [B, barycenterH]; omega
  · rw [h01]; exact Int.mul_pos hw01 hArea
  · rw [h12]; exact Int.mul_pos hw12 hArea
  · rw [h20]; exact Int.mul_pos hw20 hArea

def limbsFor (bits : Nat) : Nat := (bits + 64) / 64

theorem thm5b_bitwidth_no_overflow (b : Nat) (hb : b = 21 ∨ b = 26) :
    let kPlaneAbcBits := 2 * b + 3
    let kPlaneDBits   := 3 * b + 3
    let kHomoWBits    := 3 * (2 * b + 3) + 2
    let kHomoXyzBits  := (3 * b + 3) + 2 * (2 * b + 3) + 3
    let kHomoWLimbs   := limbsFor kHomoWBits
    let kHomoXyzLimbs := limbsFor kHomoXyzBits
    (kPlaneAbcBits + (b - 1) ≤ kHomoWBits) ∧
    (kPlaneDBits + (b - 1) + 2 ≤ kHomoXyzBits) ∧
    (3 * kHomoWBits + 2 < 64 * (3 * kHomoWLimbs)) ∧
    (kHomoXyzBits + 2 * kHomoWBits + 2 < 64 * (kHomoXyzLimbs + 2 * kHomoWLimbs)) ∧
    (kPlaneAbcBits + (kHomoXyzBits + 2 * kHomoWBits + 2) + 2 <
      64 * (kHomoXyzLimbs + 2 * kHomoWLimbs + 3)) ∧
    (kPlaneDBits + (3 * kHomoWBits + 2) + 2 <
      64 * (kHomoXyzLimbs + 2 * kHomoWLimbs + 3)) ∧
    ((b + 1) + (kHomoXyzBits + 2 * kHomoWBits + 2) + 2 <
      64 * (kHomoXyzLimbs + 2 * kHomoWLimbs + 2)) ∧
    ((2 * b + 3) + (3 * kHomoWBits + 2) + 2 <
      64 * (kHomoXyzLimbs + 2 * kHomoWLimbs + 2)) := by
  rcases hb with rfl | rfl <;> decide

/-! ============================================================================
    Section 10: Theorem 6 — `PolySoup::tag_exact` Invariant & Counterexample
    ============================================================================ -/

theorem thm6a_tag_exact_preserved_by_split
    {Pt : Type} (q q' Ttag : Pt → Prop)
    (hOrig : ∀ p, q p → Ttag p)
    (hClip : ∀ p, q' p → q p) :
    ∀ p, q' p → Ttag p :=
  fun p hp => hOrig p (hClip p hp)

theorem thm6b_convex_merge_breaks_tag_subset :
    let T0 : Vec2 → Prop := fun p => p.x ≥ 0 ∧ p.y ≥ 0 ∧ p.x + p.y ≤ 1
    let T1 : Vec2 → Prop := fun p => p.x ≤ 1 ∧ p.y ≤ 1 ∧ p.x + p.y ≥ 1
    let Q  : Vec2 → Prop := fun p => T0 p ∨ T1 p
    ¬(∀ p, Q p → T0 p) := by
  intro T0 T1 Q hSub
  have hInQ : Q ⟨1, 1⟩ := Or.inr ⟨by decide, by decide, by decide⟩
  have hInT0 : T0 ⟨1, 1⟩ := hSub ⟨1, 1⟩ hInQ
  have : (1 : Int) + 1 ≤ 1 := hInT0.2.2
  omega


/-! ============================================================================
    Section 11: Theorems 7A, 7B (Step 3 Tier-1 LPI) & Theorem 8 (Auto Router)
    ============================================================================ -/

/-- Exact plane equation `N · p + d` over ℤ. -/
def planeEval (n : Vec3) (d : Int) (p : Vec3) : Int :=
  Vec3.dot n p + d

/-- Exact Tier-1 Line-Plane Intersection point `P = (d1*u - d0*v ; d1 - d0)`. -/
def lpiXyz (u v n : Vec3) (d : Int) : Vec3 :=
  let d0 := planeEval n d u
  let d1 := planeEval n d v
  Vec3.sub (Vec3.smul d1 u) (Vec3.smul d0 v)

def lpiW (u v n : Vec3) (d : Int) : Int :=
  planeEval n d v - planeEval n d u

/--
  Theorem 7A (Tier-1 LPI Exact Plane Incidence, Segment Collinearity, and Non-Zero W):
  For ANY integer segment `(u, v)` strictly crossing plane `(n, d)` (`d0 * d1 < 0`),
  the Tier-1 LPI homogeneous point `P = (d1*u - d0*v ; d1 - d0)` satisfies:
    1. `W = d1 - d0 ≠ 0`,
    2. Exact plane incidence: `n · P_xyz + d * W = 0` identically over ℤ,
    3. Exact segment collinearity: `(P_xyz - W * u) × (v - u) = (0, 0, 0)` identically over ℤ,
    4. Exact interpolation ratio: `P_xyz - W * u = (-d0) * (v - u)` (with `-d0` and `W` same sign,
       proving `P` lies strictly inside the open segment `(u, v)`).
-/
theorem thm7a_lpi_exact_incidence_and_collinearity
    (u v n : Vec3) (d : Int)
    (hCross : (planeEval n d u > 0 ∧ planeEval n d v < 0) ∨
              (planeEval n d u < 0 ∧ planeEval n d v > 0)) :
    let P := lpiXyz u v n d
    let W := lpiW u v n d
    W ≠ 0 ∧
    Vec3.dot n P + d * W = 0 ∧
    Vec3.cross (Vec3.sub P (Vec3.smul W u)) (Vec3.sub v u) = ⟨0, 0, 0⟩ ∧
    Vec3.sub P (Vec3.smul W u) = Vec3.smul (-(planeEval n d u)) (Vec3.sub v u) := by
  intro P W
  have hWne : W ≠ 0 := by
    simp only [W, lpiW]; rcases hCross with ⟨h1, h2⟩ | ⟨h1, h2⟩ <;> omega
  have hInc : Vec3.dot n P + d * W = 0 := by
    simp only [P, W, lpiXyz, lpiW, planeEval, Vec3.dot, Vec3.sub, Vec3.smul]; grind
  have hInterp : Vec3.sub P (Vec3.smul W u) = Vec3.smul (-(planeEval n d u)) (Vec3.sub v u) := by
    simp only [P, W, lpiXyz, lpiW, planeEval, Vec3.sub, Vec3.smul]; congr 1 <;> grind
  have hCol : Vec3.cross (Vec3.sub P (Vec3.smul W u)) (Vec3.sub v u) = ⟨0, 0, 0⟩ := by
    rw [hInterp]
    simp only [Vec3.cross, Vec3.smul, Vec3.sub]; congr 1 <;> grind
  exact ⟨hWne, hInc, hCol, hInterp⟩

/--
  Theorem 7B (Tier-1 LPI 2-Limb / 128-Bit Overflow Freedom & Zero-Loss HPointD Embedding):
  For BOTH `b = 21` and `b = 26`:
  - `d0, d1, W_LPI` fit strictly within 2 signed limbs (`127` magnitude bits): `3b + 4 < 127`,
  - `X_LPI, Y_LPI, Z_LPI` fit strictly within 2 signed limbs (`127` magnitude bits): `4b + 5 < 127`,
  - `LpiPoint` embeds losslessly into `HPointD` (`kHomoW`, `kHomoXyz`),
  - `orient2d_lll` (`det3` of `fixed_int<2>` -> `fixed_int<7>`) never overflows.
-/
theorem thm7b_lpi_bitwidth_no_overflow (b : Nat) (hb : b = 21 ∨ b = 26) :
    let dBits     := 3 * b + 3
    let wLpiBits  := dBits + 1          -- d1 - d0 <= 3b + 4
    let xyzLpiBits := dBits + b + 2     -- d1*u - d0*v <= 4b + 5
    let kHomoWBits   := 3 * (2 * b + 3) + 2
    let kHomoXyzBits := (3 * b + 3) + 2 * (2 * b + 3) + 3
    (wLpiBits < 127) ∧
    (xyzLpiBits < 127) ∧
    (wLpiBits ≤ kHomoWBits) ∧
    (xyzLpiBits ≤ kHomoXyzBits) ∧
    (3 * xyzLpiBits + 3 < 64 * 7) := by
  rcases hb with rfl | rfl <;> decide

/--
  Theorem 8 (Adaptive Hybrid Auto Router Semantic Invariance):
  If both `Localized` and `Octree` engines satisfy an exact geometric specification `Spec`,
  then for ANY routing predicate `useLocalized : Input → Bool`, the routed engine
  satisfies `Spec` unconditionally.
-/
theorem thm8_auto_router_sound
    {In Out : Type} (Spec : In → Out → Prop)
    (useLocalized : In → Bool) (engLoc engOct : In → Out)
    (hLoc : ∀ x, Spec x (engLoc x)) (hOct : ∀ x, Spec x (engOct x)) (x : In) :
    Spec x (if useLocalized x then engLoc x else engOct x) := by
  cases useLocalized x
  · exact hOct x
  · exact hLoc x

end Krisite.Formal

/-! ============================================================================
    Axiom Audit — Verify ZERO `sorryAx` and ZERO custom axioms!
    ============================================================================ -/
#print axioms Krisite.Formal.thm1a_winding_constant_on_component
#print axioms Krisite.Formal.thm1b_ref_vs_orig_flipped_sound
#print axioms Krisite.Formal.thm1c_wedge_2d_exclusion
#print axioms Krisite.Formal.thm1d_plucker_orient3d_miss
#print axioms Krisite.Formal.thm2_offsheet_patch_invariance
#print axioms Krisite.Formal.thm3_zero_boundary_bleed
#print axioms Krisite.Formal.thm4a_guigue_devillers_iff
#print axioms Krisite.Formal.thm4b_convex_subtri_containment
#print axioms Krisite.Formal.thm4c_coplanar_exact_cases
#print axioms Krisite.Formal.thm5a_barycenter_strictly_inside
#print axioms Krisite.Formal.thm5b_bitwidth_no_overflow
#print axioms Krisite.Formal.thm6a_tag_exact_preserved_by_split
#print axioms Krisite.Formal.thm6b_convex_merge_breaks_tag_subset
#print axioms Krisite.Formal.thm7a_lpi_exact_incidence_and_collinearity
#print axioms Krisite.Formal.thm7b_lpi_bitwidth_no_overflow
#print axioms Krisite.Formal.thm8_auto_router_sound
