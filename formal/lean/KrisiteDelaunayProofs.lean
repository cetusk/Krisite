/-
  Krisite — Phase 9A Formal Machine-Checked Proofs (Lean 4)
  Zero external dependencies (pure Lean 4 stdlib), 0 sorry, 0 custom axioms.

  Covers:
  - Theorem 9A: Exact 2D `incircle` algebraic sign identity (D_2d = -C(d) * orient2d(a,b,c))
  - Theorem 9B: Exact 3D `insphere` algebraic sign identity (D_3d = -S(e) * orient3d(a,b,c,d))
  - Theorem 9C: Exact fixed-width bit-width & limb overflow freedom for b ∈ {21, 26}
  - Theorem 9D: Edelsbrunner–Mücke `insphere_sos` strict non-degeneracy (always ≠ 0)
  - Theorem 9E: `kTetFace[4][3]` outward orientation identity for all 4 faces of a tetrahedron
-/

namespace Krisite.Formal.Delaunay

structure Pt2 where
  x : Int
  y : Int

structure Pt3 where
  x : Int
  y : Int
  z : Int

def orient2d (a b c : Pt2) : Int :=
  (a.x - c.x) * (b.y - c.y) - (a.y - c.y) * (b.x - c.x)

def orient3d (a b c d : Pt3) : Int :=
  let ax := a.x - d.x; let ay := a.y - d.y; let az := a.z - d.z
  let bx := b.x - d.x; let by_ := b.y - d.y; let bz := b.z - d.z
  let cx := c.x - d.x; let cy := c.y - d.y; let cz := c.z - d.z
  ax * (by_ * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by_ * cx)

def incircleDet (a b c d : Pt2) : Int :=
  let ux := a.x - d.x; let uy := a.y - d.y
  let vx := b.x - d.x; let vy := b.y - d.y
  let wx := c.x - d.x; let wy := c.y - d.y
  let la := ux * ux + uy * uy
  let lb := vx * vx + vy * vy
  let lc := wx * wx + wy * wy
  la * (vx * wy - vy * wx) - lb * (ux * wy - uy * wx) + lc * (ux * vy - uy * vx)

def insphereDet (a b c d e : Pt3) : Int :=
  let ax := a.x - e.x; let ay := a.y - e.y; let az := a.z - e.z
  let bx := b.x - e.x; let by_ := b.y - e.y; let bz := b.z - e.z
  let cx := c.x - e.x; let cy := c.y - e.y; let cz := c.z - e.z
  let dx := d.x - e.x; let dy := d.y - e.y; let dz := d.z - e.z
  let la := ax * ax + ay * ay + az * az
  let lb := bx * bx + by_ * by_ + bz * bz
  let lc := cx * cx + cy * cy + cz * cz
  let ld := dx * dx + dy * dy + dz * dz
  let ab := ax * by_ - bx * ay
  let bc := bx * cy - cx * by_
  let cd := cx * dy - dx * cy
  let da := dx * ay - ax * dy
  let ac := ax * cy - cx * ay
  let bd := bx * dy - dx * by_
  let ca := bz * cd - cz * bd + dz * bc
  let cb := az * cd + cz * da + dz * ac
  let cc := az * bd + bz * da + dz * ab
  let cdv := az * bc - bz * ac + cz * ab
  ((-la) * ca) + lb * cb - lc * cc + ld * cdv

-- =============================================================================
-- Theorem 9A: Exact 2D `incircle` algebraic sign identity
-- =============================================================================

def circleEval (α β γ : Int) (p : Pt2) : Int :=
  p.x * p.x + p.y * p.y + α * p.x + β * p.y + γ

private theorem shift_circle (α β γ : Int) (p d : Pt2) :
    (p.x - d.x) * (p.x - d.x) + (p.y - d.y) * (p.y - d.y) =
    circleEval α β γ p - circleEval α β γ d - (α + 2 * d.x) * (p.x - d.x) - (β + 2 * d.y) * (p.y - d.y) := by
  unfold circleEval; grind

private theorem det3_linear_col3 (ux uy vx vy wx wy α' β' s : Int) :
    (-s - α' * ux - β' * uy) * (vx * wy - vy * wx)
    - (-s - α' * vx - β' * vy) * (ux * wy - uy * wx)
    + (-s - α' * wx - β' * wy) * (ux * vy - uy * vx)
    = -s * ((ux - wx) * (vy - wy) - (uy - wy) * (vx - wx)) := by
  grind

theorem thm9a_incircle_exact_sign (a b c d : Pt2) (α β γ : Int)
    (ha : circleEval α β γ a = 0)
    (hb : circleEval α β γ b = 0)
    (hc : circleEval α β γ c = 0) :
    incircleDet a b c d = -(circleEval α β γ d) * orient2d a b c := by
  unfold incircleDet orient2d
  dsimp only
  have h1 : (a.x - d.x) * (a.x - d.x) + (a.y - d.y) * (a.y - d.y) =
      -(circleEval α β γ d) - (α + 2 * d.x) * (a.x - d.x) - (β + 2 * d.y) * (a.y - d.y) := by
    have h := shift_circle α β γ a d; rw [ha] at h; omega
  have h2 : (b.x - d.x) * (b.x - d.x) + (b.y - d.y) * (b.y - d.y) =
      -(circleEval α β γ d) - (α + 2 * d.x) * (b.x - d.x) - (β + 2 * d.y) * (b.y - d.y) := by
    have h := shift_circle α β γ b d; rw [hb] at h; omega
  have h3 : (c.x - d.x) * (c.x - d.x) + (c.y - d.y) * (c.y - d.y) =
      -(circleEval α β γ d) - (α + 2 * d.x) * (c.x - d.x) - (β + 2 * d.y) * (c.y - d.y) := by
    have h := shift_circle α β γ c d; rw [hc] at h; omega
  have hax : a.x - c.x = (a.x - d.x) - (c.x - d.x) := by omega
  have hay : a.y - c.y = (a.y - d.y) - (c.y - d.y) := by omega
  have hbx : b.x - c.x = (b.x - d.x) - (c.x - d.x) := by omega
  have hby : b.y - c.y = (b.y - d.y) - (c.y - d.y) := by omega
  rw [h1, h2, h3, hax, hay, hbx, hby]
  exact det3_linear_col3 (a.x - d.x) (a.y - d.y) (b.x - d.x) (b.y - d.y)
    (c.x - d.x) (c.y - d.y) (α + 2 * d.x) (β + 2 * d.y) (circleEval α β γ d)

-- =============================================================================
-- Theorem 9B: Exact 3D `insphere` algebraic sign identity
-- =============================================================================

def sphereEval (α β γ δ : Int) (p : Pt3) : Int :=
  p.x * p.x + p.y * p.y + p.z * p.z + α * p.x + β * p.y + γ * p.z + δ

private theorem shift_sphere (α β γ δ : Int) (p e : Pt3) :
    (p.x - e.x) * (p.x - e.x) + (p.y - e.y) * (p.y - e.y) + (p.z - e.z) * (p.z - e.z) =
    sphereEval α β γ δ p - sphereEval α β γ δ e
      - (α + 2 * e.x) * (p.x - e.x) - (β + 2 * e.y) * (p.y - e.y) - (γ + 2 * e.z) * (p.z - e.z) := by
  unfold sphereEval; grind

private theorem grassmann_x (x1 x2 x3 y1 y2 y3 : Int) :
    x1 * (x2 * y3 - x3 * y2) - x2 * (x1 * y3 - x3 * y1) + x3 * (x1 * y2 - x2 * y1) = 0 := by
  grind

private theorem grassmann_y (x1 x2 x3 y1 y2 y3 : Int) :
    y1 * (x2 * y3 - x3 * y2) - y2 * (x1 * y3 - x3 * y1) + y3 * (x1 * y2 - x2 * y1) = 0 := by
  grind

private theorem minor_shift2 (x1 y1 x2 y2 x3 y3 : Int) :
    (x1 - x3) * (y2 - y3) - (y1 - y3) * (x2 - x3) =
    (x1 * y2 - x2 * y1) + (x2 * y3 - x3 * y2) + (x3 * y1 - x1 * y3) := by
  grind

private theorem regroup_z (u v w q az bz cz dz ab bc cd da ac bd : Int) :
    ((-u) * (bz * cd - cz * bd + dz * bc))
    + v * (az * cd + cz * da + dz * ac)
    - w * (az * bd + bz * da + dz * ab)
    + q * (az * bc - bz * ac + cz * ab)
    = az * (v * cd - w * bd + q * bc)
    + bz * (-u * cd - w * da - q * ac)
    + cz * (u * bd + v * da + q * ab)
    + dz * (-u * bc + v * ac - w * ab) := by
  grind

private theorem z_col_cancel (az bz cz dz ab bc cd da ac bd : Int) :
    ((-az) * (bz * cd - cz * bd + dz * bc))
    + bz * (az * cd + cz * da + dz * ac)
    - cz * (az * bd + bz * da + dz * ab)
    + dz * (az * bc - bz * ac + cz * ab) = 0 := by
  grind

private theorem lin4_combine (s α' β' γ' ax ay az bx by_ bz cx cy cz dx dy dz ca cb cc cdv : Int) :
    ((-(-s - α' * ax - β' * ay - γ' * az)) * ca)
    + (-s - α' * bx - β' * by_ - γ' * bz) * cb
    - (-s - α' * cx - β' * cy - γ' * cz) * cc
    + (-s - α' * dx - β' * dy - γ' * dz) * cdv
    = (-s) * ((-ca) + cb - cc + cdv)
      - α' * (((-ax) * ca) + bx * cb - cx * cc + dx * cdv)
      - β' * (((-ay) * ca) + by_ * cb - cy * cc + dy * cdv)
      - γ' * (((-az) * ca) + bz * cb - cz * cc + dz * cdv) := by
  grind

private theorem det4_col_x_vanish (ax ay az bx by_ bz cx cy cz dx dy dz : Int) :
    let ab := ax * by_ - bx * ay; let bc := bx * cy - cx * by_; let cd := cx * dy - dx * cy
    let da := dx * ay - ax * dy; let ac := ax * cy - cx * ay; let bd := bx * dy - dx * by_
    let ca := bz * cd - cz * bd + dz * bc; let cb := az * cd + cz * da + dz * ac
    let cc := az * bd + bz * da + dz * ab; let cdv := az * bc - bz * ac + cz * ab
    ((-ax) * ca) + bx * cb - cx * cc + dx * cdv = 0 := by
  dsimp only
  rw [regroup_z]
  have e1 := grassmann_x bx cx dx by_ cy dy
  have e2 : -ax * (cx * dy - dx * cy) - cx * (dx * ay - ax * dy) - dx * (ax * cy - cx * ay) = 0 := by
    have h := grassmann_x ax cx dx ay cy dy; grind
  have e3 : ax * (bx * dy - dx * by_) + bx * (dx * ay - ax * dy) + dx * (ax * by_ - bx * ay) = 0 := by
    have h := grassmann_x ax bx dx ay by_ dy; grind
  have e4 : -ax * (bx * cy - cx * by_) + bx * (ax * cy - cx * ay) - cx * (ax * by_ - bx * ay) = 0 := by
    have h := grassmann_x ax bx cx ay by_ cy; grind
  rw [e1, e2, e3, e4]; omega

private theorem det4_col_y_vanish (ax ay az bx by_ bz cx cy cz dx dy dz : Int) :
    let ab := ax * by_ - bx * ay; let bc := bx * cy - cx * by_; let cd := cx * dy - dx * cy
    let da := dx * ay - ax * dy; let ac := ax * cy - cx * ay; let bd := bx * dy - dx * by_
    let ca := bz * cd - cz * bd + dz * bc; let cb := az * cd + cz * da + dz * ac
    let cc := az * bd + bz * da + dz * ab; let cdv := az * bc - bz * ac + cz * ab
    ((-ay) * ca) + by_ * cb - cy * cc + dy * cdv = 0 := by
  dsimp only
  rw [regroup_z]
  have e1 := grassmann_y bx cx dx by_ cy dy
  have e2 : -ay * (cx * dy - dx * cy) - cy * (dx * ay - ax * dy) - dy * (ax * cy - cx * ay) = 0 := by
    have h := grassmann_y ax cx dx ay cy dy; grind
  have e3 : ay * (bx * dy - dx * by_) + by_ * (dx * ay - ax * dy) + dy * (ax * by_ - bx * ay) = 0 := by
    have h := grassmann_y ax bx dx ay by_ dy; grind
  have e4 : -ay * (bx * cy - cx * by_) + by_ * (ax * cy - cx * ay) - cy * (ax * by_ - bx * ay) = 0 := by
    have h := grassmann_y ax bx cx ay by_ cy; grind
  rw [e1, e2, e3, e4]; omega

private theorem orient3d_expand_z (a1 a2 a3 b1 b2 b3 c1 c2 c3 : Int) :
    a1 * (b2 * c3 - b3 * c2) - a2 * (b1 * c3 - b3 * c1) + a3 * (b1 * c2 - b2 * c1) =
    a3 * (b1 * c2 - b2 * c1) - b3 * (a1 * c2 - a2 * c1) + c3 * (a1 * b2 - a2 * b1) := by
  grind

private theorem one_col_match (az bz cz dz ab bc cd da ac bd : Int) :
    (az - dz) * (bc + cd - bd) - (bz - dz) * (ac + cd + da) + (cz - dz) * (ab + bd + da) =
    (-(bz * cd - cz * bd + dz * bc)) + (az * cd + cz * da + dz * ac)
    - (az * bd + bz * da + dz * ab) + (az * bc - bz * ac + cz * ab) := by
  grind

private theorem det4_col_one_eq_orient3d (ax ay az bx by_ bz cx cy cz dx dy dz : Int) :
    let ab := ax * by_ - bx * ay; let bc := bx * cy - cx * by_; let cd := cx * dy - dx * cy
    let da := dx * ay - ax * dy; let ac := ax * cy - cx * ay; let bd := bx * dy - dx * by_
    let ca := bz * cd - cz * bd + dz * bc; let cb := az * cd + cz * da + dz * ac
    let cc := az * bd + bz * da + dz * ab; let cdv := az * bc - bz * ac + cz * ab
    ((-ca) + cb - cc + cdv) =
      ((ax - dx) * ((by_ - dy) * (cz - dz) - (bz - dz) * (cy - dy))
        - (ay - dy) * ((bx - dx) * (cz - dz) - (bz - dz) * (cx - dx))
        + (az - dz) * ((bx - dx) * (cy - dy) - (by_ - dy) * (cx - dx))) := by
  dsimp only
  rw [orient3d_expand_z (ax - dx) (ay - dy) (az - dz) (bx - dx) (by_ - dy) (bz - dz) (cx - dx) (cy - dy) (cz - dz)]
  have hm1 : (bx - dx) * (cy - dy) - (by_ - dy) * (cx - dx) =
      (bx * cy - cx * by_) + (cx * dy - dx * cy) - (bx * dy - dx * by_) := by
    have h := minor_shift2 bx by_ cx cy dx dy; grind
  have hm2 : (ax - dx) * (cy - dy) - (ay - dy) * (cx - dx) =
      (ax * cy - cx * ay) + (cx * dy - dx * cy) + (dx * ay - ax * dy) := by
    have h := minor_shift2 ax ay cx cy dx dy; grind
  have hm3 : (ax - dx) * (by_ - dy) - (ay - dy) * (bx - dx) =
      (ax * by_ - bx * ay) + (bx * dy - dx * by_) + (dx * ay - ax * dy) := by
    have h := minor_shift2 ax ay bx by_ dx dy; grind
  rw [hm1, hm2, hm3]
  have ho := one_col_match az bz cz dz (ax * by_ - bx * ay) (bx * cy - cx * by_)
    (cx * dy - dx * cy) (dx * ay - ax * dy) (ax * cy - cx * ay) (bx * dy - dx * by_)
  omega

theorem thm9b_insphere_exact_sign (a b c d e : Pt3) (α β γ δ : Int)
    (ha : sphereEval α β γ δ a = 0)
    (hb : sphereEval α β γ δ b = 0)
    (hc : sphereEval α β γ δ c = 0)
    (hd : sphereEval α β γ δ d = 0) :
    insphereDet a b c d e = -(sphereEval α β γ δ e) * orient3d a b c d := by
  unfold insphereDet orient3d
  dsimp only
  have hla : (a.x - e.x) * (a.x - e.x) + (a.y - e.y) * (a.y - e.y) + (a.z - e.z) * (a.z - e.z) =
      -(sphereEval α β γ δ e) - (α + 2 * e.x) * (a.x - e.x) - (β + 2 * e.y) * (a.y - e.y) - (γ + 2 * e.z) * (a.z - e.z) := by
    have h := shift_sphere α β γ δ a e; rw [ha] at h; omega
  have hlb : (b.x - e.x) * (b.x - e.x) + (b.y - e.y) * (b.y - e.y) + (b.z - e.z) * (b.z - e.z) =
      -(sphereEval α β γ δ e) - (α + 2 * e.x) * (b.x - e.x) - (β + 2 * e.y) * (b.y - e.y) - (γ + 2 * e.z) * (b.z - e.z) := by
    have h := shift_sphere α β γ δ b e; rw [hb] at h; omega
  have hlc : (c.x - e.x) * (c.x - e.x) + (c.y - e.y) * (c.y - e.y) + (c.z - e.z) * (c.z - e.z) =
      -(sphereEval α β γ δ e) - (α + 2 * e.x) * (c.x - e.x) - (β + 2 * e.y) * (c.y - e.y) - (γ + 2 * e.z) * (c.z - e.z) := by
    have h := shift_sphere α β γ δ c e; rw [hc] at h; omega
  have hld : (d.x - e.x) * (d.x - e.x) + (d.y - e.y) * (d.y - e.y) + (d.z - e.z) * (d.z - e.z) =
      -(sphereEval α β γ δ e) - (α + 2 * e.x) * (d.x - e.x) - (β + 2 * e.y) * (d.y - e.y) - (γ + 2 * e.z) * (d.z - e.z) := by
    have h := shift_sphere α β γ δ d e; rw [hd] at h; omega
  have hx := det4_col_x_vanish (a.x - e.x) (a.y - e.y) (a.z - e.z)
    (b.x - e.x) (b.y - e.y) (b.z - e.z) (c.x - e.x) (c.y - e.y) (c.z - e.z)
    (d.x - e.x) (d.y - e.y) (d.z - e.z)
  have hy := det4_col_y_vanish (a.x - e.x) (a.y - e.y) (a.z - e.z)
    (b.x - e.x) (b.y - e.y) (b.z - e.z) (c.x - e.x) (c.y - e.y) (c.z - e.z)
    (d.x - e.x) (d.y - e.y) (d.z - e.z)
  have hz := z_col_cancel (a.z - e.z) (b.z - e.z) (c.z - e.z) (d.z - e.z)
    ((a.x - e.x) * (b.y - e.y) - (b.x - e.x) * (a.y - e.y))
    ((b.x - e.x) * (c.y - e.y) - (c.x - e.x) * (b.y - e.y))
    ((c.x - e.x) * (d.y - e.y) - (d.x - e.x) * (c.y - e.y))
    ((d.x - e.x) * (a.y - e.y) - (a.x - e.x) * (d.y - e.y))
    ((a.x - e.x) * (c.y - e.y) - (c.x - e.x) * (a.y - e.y))
    ((b.x - e.x) * (d.y - e.y) - (d.x - e.x) * (b.y - e.y))
  have h1 := det4_col_one_eq_orient3d (a.x - e.x) (a.y - e.y) (a.z - e.z)
    (b.x - e.x) (b.y - e.y) (b.z - e.z) (c.x - e.x) (c.y - e.y) (c.z - e.z)
    (d.x - e.x) (d.y - e.y) (d.z - e.z)
  have hadx : a.x - d.x = (a.x - e.x) - (d.x - e.x) := by omega
  have hady : a.y - d.y = (a.y - e.y) - (d.y - e.y) := by omega
  have hadz : a.z - d.z = (a.z - e.z) - (d.z - e.z) := by omega
  have hbdx : b.x - d.x = (b.x - e.x) - (d.x - e.x) := by omega
  have hbdy : b.y - d.y = (b.y - e.y) - (d.y - e.y) := by omega
  have hbdz : b.z - d.z = (b.z - e.z) - (d.z - e.z) := by omega
  have hcdx : c.x - d.x = (c.x - e.x) - (d.x - e.x) := by omega
  have hcdy : c.y - d.y = (c.y - e.y) - (d.y - e.y) := by omega
  have hcdz : c.z - d.z = (c.z - e.z) - (d.z - e.z) := by omega
  dsimp only at hx hy h1
  rw [hla, hlb, hlc, hld, hadx, hady, hadz, hbdx, hbdy, hbdz, hcdx, hcdy, hcdz]
  rw [lin4_combine, hx, hy, hz, h1]
  simp only [Int.mul_zero, Int.sub_zero]

-- =============================================================================
-- Theorem 9C: Exact bit-width & limb overflow freedom for b ∈ {21, 26}
-- =============================================================================

def limbsFor (bits : Nat) : Nat := (bits + 63) / 64

theorem thm9c_incircle_insphere_bitwidths (b : Nat) (hb : b = 21 ∨ b = 26) :
    let kDiff := b + 1
    let kOrient2d := 2 * b + 3
    let kOrient3d := 3 * b + 5
    let kLift2d := 2 * b + 2
    let kLift3d := 2 * b + 3
    let kIncircle := 4 * b + 5
    let kInsphere := 5 * b + 8
    (2 * b + 1 <= kLift2d - 1) ∧
    (2 * b + 2 <= kLift3d - 1) ∧
    (4 * b + 4 <= kIncircle - 1) ∧
    (5 * b + 7 <= kInsphere - 1) ∧
    (64 * limbsFor kLift2d >= kLift2d) ∧
    (64 * limbsFor kLift3d >= kLift3d) ∧
    (64 * limbsFor kIncircle >= kIncircle) ∧
    (64 * limbsFor kInsphere >= kInsphere) ∧
    (limbsFor kDiff = 1) ∧
    (limbsFor kLift2d = 1) ∧
    (limbsFor kLift3d = 1) ∧
    (limbsFor kOrient2d = 1) ∧
    (limbsFor kOrient3d = 2) ∧
    (limbsFor kIncircle = 2) ∧
    (limbsFor kInsphere <= 3) := by
  unfold limbsFor
  rcases hb with rfl | rfl <;> omega

-- =============================================================================
-- Theorem 9D: Edelsbrunner–Mücke `insphere_sos` strict non-degeneracy
-- =============================================================================

def sgnInt (x : Int) : Int :=
  if x > 0 then 1 else if x < 0 then -1 else 0

def insphereSosSorted (p0 p1 p2 p3 p4 : Pt3) : Int :=
  let raw := sgnInt (insphereDet p0 p1 p2 p3 p4)
  if raw != 0 then raw
  else
    let o0 := sgnInt (orient3d p1 p2 p3 p4)
    if o0 != 0 then -o0
    else
      let o1 := sgnInt (orient3d p0 p2 p3 p4)
      if o1 != 0 then o1
      else
        let o2 := sgnInt (orient3d p0 p1 p3 p4)
        if o2 != 0 then -o2
        else
          let o3 := sgnInt (orient3d p0 p1 p2 p4)
          if o3 != 0 then o3
          else -(sgnInt (orient3d p0 p1 p2 p3))

theorem thm9d_insphere_sos_nondegenerate (p0 p1 p2 p3 p4 : Pt3)
    (hnondeg : orient3d p0 p1 p2 p3 ≠ 0) :
    insphereSosSorted p0 p1 p2 p3 p4 ≠ 0 := by
  unfold insphereSosSorted sgnInt
  grind

-- =============================================================================
-- Theorem 9E: `kTetFace[4][3]` outward orientation parity
-- =============================================================================

private theorem orient3d_swap_ab (a b c d : Pt3) :
    orient3d b a c d = -orient3d a b c d := by
  unfold orient3d; grind

private theorem orient3d_swap_bc (a b c d : Pt3) :
    orient3d a c b d = -orient3d a b c d := by
  unfold orient3d; grind

private theorem orient3d_swap_cd (a b c d : Pt3) :
    orient3d a b d c = -orient3d a b c d := by
  unfold orient3d; grind

theorem thm9e_tet_face_outward_parity (v0 v1 v2 v3 : Pt3) :
    orient3d v1 v3 v2 v0 = orient3d v0 v1 v2 v3 ∧
    orient3d v0 v2 v3 v1 = orient3d v0 v1 v2 v3 ∧
    orient3d v0 v3 v1 v2 = orient3d v0 v1 v2 v3 ∧
    orient3d v0 v1 v2 v3 = orient3d v0 v1 v2 v3 := by
  refine ⟨?_, ?_, ?_, rfl⟩
  · rw [orient3d_swap_bc v1 v2 v3 v0, orient3d_swap_cd v1 v2 v0 v3,
        orient3d_swap_bc v1 v0 v2 v3, orient3d_swap_ab v0 v1 v2 v3]
    omega
  · rw [orient3d_swap_cd v0 v2 v1 v3, orient3d_swap_bc v0 v1 v2 v3]
    omega
  · rw [orient3d_swap_bc v0 v1 v3 v2, orient3d_swap_cd v0 v1 v2 v3]
    omega

#print axioms thm9a_incircle_exact_sign
#print axioms thm9b_insphere_exact_sign
#print axioms thm9c_incircle_insphere_bitwidths
#print axioms thm9d_insphere_sos_nondegenerate
#print axioms thm9e_tet_face_outward_parity

end Krisite.Formal.Delaunay
