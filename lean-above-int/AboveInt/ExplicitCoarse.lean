module

public import AboveInt.CoarseAboveInteger
public import SquarePacking.Fourier.TileFourier
import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Data.Finset.Sort
import Mathlib.Data.List.Sort
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-! # Explicit-constant coarse angular energy, Tier 1, and Roth–Vaughan bounds (zero compactness)

This module proves an explicit quadratic bound on the angular energy of every unit-square packing
in a rectangle `[0, a] × [0, b]` without using compactness (`exists_diskPackingLimit`):
```
  P.angularEnergy ≤ 231070401 * P.waste ^ 2.
```
The proof uses a vertex-free horizontal strip lemma combined with Cauchy–Schwarz over the
vertex-free sub-strips (`r ≤ 2 N + 1`), an axis-aligned L-bridge (`Q_m → Q'_m → Q_{m+1}`)
stepping to the right wall `x = a`, and `Packing.angularEnergy_le_projection_product`.

Two explicit corollaries follow immediately:
1. **Explicit Tier 1 (`minimumSide_extra_explicit_coarse`):** for all `k ≥ 1` and `1 ≤ m ≤ k`,
   `s(k^2 + m) - k ≥ (1 / 2600) * m ^ (1 / 3) * k ^ (-(2 / 3))`.
2. **Explicit Roth–Vaughan (`minimumWaste_halfInteger_explicit_sqrt`):** for all `k ≥ 1`,
   `W(k + 1/2) ≥ (1 / 28000) * k ^ (1 / 2)`.
-/

@[expose] public section
noncomputable section

open Set MeasureTheory Filter
open scoped ENNReal BigOperators

namespace AboveInt

open SquarePacking

/-! ## Section 1: Basic `UnitSquare` geometry, corners, and horizontal slices -/

/-- Exact `1 / √2 < 71 / 100` rational bound. -/
private lemma inv_sqrt_two_lt : 1 / Real.sqrt 2 < 71 / 100 := by
  have h2 : (0 : ℝ) < Real.sqrt 2 := by positivity
  rw [div_lt_div_iff₀ h2 (by norm_num)]
  nlinarith [Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2), h2]

/-- Exact `√2 < 142 / 100` rational bound. -/
private lemma sqrt_two_lt : Real.sqrt 2 < 142 / 100 := by
  have h2 : (0 : ℝ) ≤ Real.sqrt 2 := by positivity
  nlinarith [Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2), h2]

/-- `|cos θ| + |sin θ| ≤ √2`. -/
private lemma abs_cos_add_abs_sin_le_sqrt_two (θ : ℝ) :
    |Real.cos θ| + |Real.sin θ| ≤ Real.sqrt 2 := by
  have hsq : (|Real.cos θ| + |Real.sin θ|) ^ 2 ≤ 2 := by
    have h1 : (|Real.cos θ| - |Real.sin θ|) ^ 2 ≥ 0 := sq_nonneg _
    have h2 : |Real.cos θ| ^ 2 + |Real.sin θ| ^ 2 = 1 := by
      rw [sq_abs, sq_abs, Real.cos_sq_add_sin_sq]
    nlinarith
  have hnn : 0 ≤ |Real.cos θ| + |Real.sin θ| := by positivity
  nlinarith [Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2), Real.sqrt_nonneg 2]

/-- Every point in `q.closedTile` has both coordinates within `1 / √2` of `q.center`. -/
private lemma closedTile_abs_sub_le (q : UnitSquare) {p : Point} (hp : p ∈ q.closedTile) :
    |p.1 - q.center.1| ≤ 1 / Real.sqrt 2 ∧ |p.2 - q.center.2| ≤ 1 / Real.sqrt 2 := by
  have hvp := q.verticalLine_coord p
  set u := (q.coord p).1
  set v := (q.coord p).2
  have hu : |u| ≤ 1 / 2 := abs_le.mpr hp.1
  have hv : |v| ≤ 1 / 2 := abs_le.mpr hp.2
  have hpx : p.1 - q.center.1 = u * Real.cos q.angle - v * Real.sin q.angle := by
    have h1 : (q.verticalLine u v).1 = p.1 := congrArg Prod.fst hvp
    simp only [UnitSquare.verticalLine] at h1
    linarith
  have hpy : p.2 - q.center.2 = u * Real.sin q.angle + v * Real.cos q.angle := by
    have h2 : (q.verticalLine u v).2 = p.2 := congrArg Prod.snd hvp
    simp only [UnitSquare.verticalLine] at h2
    linarith
  have hcs := abs_cos_add_abs_sin_le_sqrt_two q.angle
  have hs2 : Real.sqrt 2 / 2 = 1 / Real.sqrt 2 := by
    field_simp
    rw [Real.sq_sqrt (by norm_num)]
  constructor
  · rw [hpx]
    calc |u * Real.cos q.angle - v * Real.sin q.angle|
        ≤ |u * Real.cos q.angle| + |v * Real.sin q.angle| := abs_sub _ _
      _ = |u| * |Real.cos q.angle| + |v| * |Real.sin q.angle| := by rw [abs_mul, abs_mul]
      _ ≤ (1 / 2) * |Real.cos q.angle| + (1 / 2) * |Real.sin q.angle| := by gcongr
      _ = (|Real.cos q.angle| + |Real.sin q.angle|) / 2 := by ring
      _ ≤ Real.sqrt 2 / 2 := by linarith
      _ = 1 / Real.sqrt 2 := hs2
  · rw [hpy]
    calc |u * Real.sin q.angle + v * Real.cos q.angle|
        ≤ |u * Real.sin q.angle| + |v * Real.cos q.angle| := abs_add_le _ _
      _ = |u| * |Real.sin q.angle| + |v| * |Real.cos q.angle| := by rw [abs_mul, abs_mul]
      _ ≤ (1 / 2) * |Real.sin q.angle| + (1 / 2) * |Real.cos q.angle| := by gcongr
      _ = (|Real.cos q.angle| + |Real.sin q.angle|) / 2 := by ring
      _ ≤ Real.sqrt 2 / 2 := by linarith
      _ = 1 / Real.sqrt 2 := hs2

/-- Every unit square contains the open vertical cross `{c.1} × (c.2 - 1/2, c.2 + 1/2)`
in its open interior. -/
private lemma mem_openTile_vertical_cross (q : UnitSquare) {y : ℝ}
    (hy : |y - q.center.2| < 1 / 2) : (q.center.1, y) ∈ q.openTile := by
  have h1 : |(y - q.center.2) * Real.sin q.angle| < 1 / 2 := by
    rw [abs_mul]
    calc |y - q.center.2| * |Real.sin q.angle|
        ≤ |y - q.center.2| * 1 :=
          mul_le_mul_of_nonneg_left (Real.abs_sin_le_one _) (abs_nonneg _)
      _ < 1 / 2 := by linarith
  have h2 : |(y - q.center.2) * Real.cos q.angle| < 1 / 2 := by
    rw [abs_mul]
    calc |y - q.center.2| * |Real.cos q.angle|
        ≤ |y - q.center.2| * 1 :=
          mul_le_mul_of_nonneg_left (Real.abs_cos_le_one _) (abs_nonneg _)
      _ < 1 / 2 := by linarith
  simp only [UnitSquare.openTile, UnitSquare.coord, mem_preimage, mem_prod, mem_Ioo,
    sub_self, zero_mul, zero_add, neg_zero]
  exact ⟨abs_lt.mp h1, abs_lt.mp h2⟩

/-- Every unit square contains the closed vertical cross `{c.1} × [c.2 - 1/2, c.2 + 1/2]`. -/
private lemma mem_closedTile_vertical_cross (q : UnitSquare) {y : ℝ}
    (hy : |y - q.center.2| ≤ 1 / 2) : (q.center.1, y) ∈ q.closedTile := by
  have h1 : |(y - q.center.2) * Real.sin q.angle| ≤ 1 / 2 := by
    rw [abs_mul]
    calc |y - q.center.2| * |Real.sin q.angle|
        ≤ |y - q.center.2| * 1 :=
          mul_le_mul_of_nonneg_left (Real.abs_sin_le_one _) (abs_nonneg _)
      _ ≤ 1 / 2 := by linarith
  have h2 : |(y - q.center.2) * Real.cos q.angle| ≤ 1 / 2 := by
    rw [abs_mul]
    calc |y - q.center.2| * |Real.cos q.angle|
        ≤ |y - q.center.2| * 1 :=
          mul_le_mul_of_nonneg_left (Real.abs_cos_le_one _) (abs_nonneg _)
      _ ≤ 1 / 2 := by linarith
  simp only [UnitSquare.closedTile, UnitSquare.coord, mem_preimage, mem_prod, mem_Icc,
    sub_self, zero_mul, zero_add, neg_zero]
  exact ⟨abs_le.mp h1, abs_le.mp h2⟩

/-- Every unit square contains the closed horizontal cross `[c.1 - 1/2, c.1 + 1/2] × {c.2}`. -/
private lemma mem_closedTile_horizontal_cross (q : UnitSquare) {x : ℝ}
    (hx : |x - q.center.1| ≤ 1 / 2) : (x, q.center.2) ∈ q.closedTile := by
  have h1 : |(x - q.center.1) * Real.cos q.angle| ≤ 1 / 2 := by
    rw [abs_mul]
    calc |x - q.center.1| * |Real.cos q.angle|
        ≤ |x - q.center.1| * 1 :=
          mul_le_mul_of_nonneg_left (Real.abs_cos_le_one _) (abs_nonneg _)
      _ ≤ 1 / 2 := by linarith
  have h2 : |-(x - q.center.1) * Real.sin q.angle| ≤ 1 / 2 := by
    rw [neg_mul, abs_neg, abs_mul]
    calc |x - q.center.1| * |Real.sin q.angle|
        ≤ |x - q.center.1| * 1 :=
          mul_le_mul_of_nonneg_left (Real.abs_sin_le_one _) (abs_nonneg _)
      _ ≤ 1 / 2 := by linarith
  simp only [UnitSquare.closedTile, UnitSquare.coord, mem_preimage, mem_prod, mem_Icc,
    sub_self, zero_mul, add_zero]
  exact ⟨abs_le.mp h1, abs_le.mp h2⟩

/-- Every tile in `Packing ι a b` has center in `[1/2, a - 1/2] × [1/2, b - 1/2]`. -/
private lemma tile_center_bounds {ι : Type*} {a b : ℝ} (P : Packing ι a b) (i : ι) :
    1 / 2 ≤ (P.tile i).center.1 ∧ (P.tile i).center.1 ≤ a - 1 / 2 ∧
    1 / 2 ≤ (P.tile i).center.2 ∧ (P.tile i).center.2 ≤ b - 1 / 2 := by
  have hL := P.contained i (mem_closedTile_horizontal_cross (P.tile i)
    (x := (P.tile i).center.1 - 1 / 2) (by norm_num))
  have hR := P.contained i (mem_closedTile_horizontal_cross (P.tile i)
    (x := (P.tile i).center.1 + 1 / 2) (by norm_num))
  have hB := P.contained i (mem_closedTile_vertical_cross (P.tile i)
    (y := (P.tile i).center.2 - 1 / 2) (by norm_num))
  have hT := P.contained i (mem_closedTile_vertical_cross (P.tile i)
    (y := (P.tile i).center.2 + 1 / 2) (by norm_num))
  exact ⟨by linarith [hL.1.1], by linarith [hR.1.2], by linarith [hB.2.1], by linarith [hT.2.2]⟩

/-- The four corner `y`-coordinates of a unit square `q`, indexed by `Bool × Bool`. -/
private def cornerY (q : UnitSquare) (s : Bool × Bool) : ℝ :=
  q.center.2 + (if s.1 then (1 / 2 : ℝ) else -(1 / 2)) * Real.sin q.angle
             + (if s.2 then (1 / 2 : ℝ) else -(1 / 2)) * Real.cos q.angle

/-- The finset of corner `y`-coordinates of `q` falling inside `(y₀, y₁)`. -/
private def tileVertexYs (q : UnitSquare) (y₀ y₁ : ℝ) : Finset ℝ :=
  (Finset.univ.image (cornerY q)).filter (fun y => y₀ < y ∧ y < y₁)

/-- For any open interval `(y₀, y₁)` of length `≤ 1 / 2`, a single unit square contributes at most
2 corner `y`-coordinates inside `(y₀, y₁)`. -/
private lemma card_tileVertexYs_le_two (q : UnitSquare) {y₀ y₁ : ℝ} (hlen : y₁ - y₀ ≤ 1 / 2) :
    (tileVertexYs q y₀ y₁).card ≤ 2 := by
  have hcs : 1 / 2 < |Real.cos q.angle| ∨ 1 / 2 < |Real.sin q.angle| := by
    have h1 := Real.cos_sq_add_sin_sq q.angle
    by_contra h
    push Not at h
    have hc2 : Real.cos q.angle ^ 2 ≤ 1 / 4 := by
      rw [← sq_abs]; nlinarith [h.1, abs_nonneg (Real.cos q.angle)]
    have hs2 : Real.sin q.angle ^ 2 ≤ 1 / 4 := by
      rw [← sq_abs]; nlinarith [h.2, abs_nonneg (Real.sin q.angle)]
    linarith
  have hpair : ∀ (a b : ℝ), 1 / 2 < |a - b| →
      (({a, b} : Finset ℝ).filter (fun y => y₀ < y ∧ y < y₁)).card ≤ 1 := by
    intro a b hab
    by_contra hgt
    push Not at hgt
    have hsub : ({a, b} : Finset ℝ).filter (fun y => y₀ < y ∧ y < y₁) = {a, b} := by
      apply Finset.eq_of_subset_of_card_le (Finset.filter_subset _ _)
      have hle2 : ({a, b} : Finset ℝ).card ≤ 2 := Finset.card_le_two
      omega
    have ha : a ∈ ({a, b} : Finset ℝ).filter (fun y => y₀ < y ∧ y < y₁) := by
      rw [hsub]; simp
    have hb : b ∈ ({a, b} : Finset ℝ).filter (fun y => y₀ < y ∧ y < y₁) := by
      rw [hsub]; simp
    simp only [Finset.mem_filter] at ha hb
    rcases abs_cases (a - b) with ⟨h, _⟩ | ⟨h, _⟩ <;> linarith [ha.2.1, ha.2.2, hb.2.1, hb.2.2]
  have huniv : Finset.univ.image (cornerY q) =
      {cornerY q (false, false), cornerY q (false, true),
       cornerY q (true, false), cornerY q (true, true)} := by
    ext y
    simp only [Finset.mem_image, Finset.mem_univ, true_and, Prod.exists, Bool.exists_bool,
      Finset.mem_insert, Finset.mem_singleton]
    tauto
  rcases hcs with hc | hs
  · have heq : Finset.univ.image (cornerY q) =
        ({cornerY q (false, false), cornerY q (false, true)} : Finset ℝ) ∪
        ({cornerY q (true, false), cornerY q (true, true)} : Finset ℝ) := by
      rw [huniv]; ext y; simp; tauto
    unfold tileVertexYs
    rw [heq, Finset.filter_union]
    have h1 := hpair (cornerY q (false, false)) (cornerY q (false, true)) (by
      have hd : cornerY q (false, false) - cornerY q (false, true) = -Real.cos q.angle := by
        unfold cornerY; simp; ring
      rw [hd, abs_neg]; exact hc)
    have h2 := hpair (cornerY q (true, false)) (cornerY q (true, true)) (by
      have hd : cornerY q (true, false) - cornerY q (true, true) = -Real.cos q.angle := by
        unfold cornerY; simp; ring
      rw [hd, abs_neg]; exact hc)
    exact (Finset.card_union_le _ _).trans (by omega)
  · have heq : Finset.univ.image (cornerY q) =
        ({cornerY q (false, false), cornerY q (true, false)} : Finset ℝ) ∪
        ({cornerY q (false, true), cornerY q (true, true)} : Finset ℝ) := by
      rw [huniv]; ext y; simp; tauto
    unfold tileVertexYs
    rw [heq, Finset.filter_union]
    have h1 := hpair (cornerY q (false, false)) (cornerY q (true, false)) (by
      have hd : cornerY q (false, false) - cornerY q (true, false) = -Real.sin q.angle := by
        unfold cornerY; simp; ring
      rw [hd, abs_neg]; exact hs)
    have h2 := hpair (cornerY q (false, true)) (cornerY q (true, true)) (by
      have hd : cornerY q (false, true) - cornerY q (true, true) = -Real.sin q.angle := by
        unfold cornerY; simp; ring
      rw [hd, abs_neg]; exact hs)
    exact (Finset.card_union_le _ _).trans (by omega)

/-- Slope-to-orientation identity: for any `m` satisfying `m * cos θ + sin θ = 0` or
`m * sin θ - cos θ = 0`, `orientation (arctan m) = orientation (-θ)`. -/
private lemma orientation_arctan_of_edge_slope {θ m : ℝ}
    (hm : m * Real.cos θ + Real.sin θ = 0 ∨ m * Real.sin θ - Real.cos θ = 0) :
    orientation (Real.arctan m) = orientation (-θ) := by
  have hcos_pos : 0 < Real.cos (Real.arctan m) := Real.cos_arctan_pos m
  have htan : Real.sin (Real.arctan m) = m * Real.cos (Real.arctan m) := by
    have ht := Real.tan_arctan m
    rw [Real.tan_eq_sin_div_cos, div_eq_iff hcos_pos.ne'] at ht
    exact ht
  have hadd_zmul : ∀ (a : ℝ) (n : ℤ), ((a + (n : ℝ) * (2 * Real.pi) : ℝ) : Real.Angle) = a := by
    intro a n
    rw [Real.Angle.coe_add, show (n : ℝ) * (2 * Real.pi) = n • (2 * Real.pi) by simp [zsmul_eq_mul],
      Real.Angle.coe_zsmul, Real.Angle.coe_two_pi, smul_zero, add_zero]
  rcases hm with h1 | h2
  · have hsin : Real.sin (Real.arctan m + θ) = 0 := by
      rw [Real.sin_add, htan]
      calc m * Real.cos (Real.arctan m) * Real.cos θ + Real.cos (Real.arctan m) * Real.sin θ
          = Real.cos (Real.arctan m) * (m * Real.cos θ + Real.sin θ) := by ring
        _ = 0 := by rw [h1, mul_zero]
    obtain ⟨k, hk⟩ := Real.sin_eq_zero_iff.mp hsin
    have h4 : 4 * Real.arctan m = 4 * (-θ) + ((2 * k : ℤ) : ℝ) * (2 * Real.pi) := by
      push_cast; linarith
    unfold orientation
    rw [h4, hadd_zmul]
  · have hcos : Real.cos (Real.arctan m + θ) = 0 := by
      rw [Real.cos_add, htan]
      calc Real.cos (Real.arctan m) * Real.cos θ - m * Real.cos (Real.arctan m) * Real.sin θ
          = -Real.cos (Real.arctan m) * (m * Real.sin θ - Real.cos θ) := by ring
        _ = 0 := by rw [h2, mul_zero]
    have hsin : Real.sin (Real.arctan m + θ - Real.pi / 2) = 0 := by
      rw [Real.sin_sub_pi_div_two, hcos, neg_zero]
    obtain ⟨k, hk⟩ := Real.sin_eq_zero_iff.mp hsin
    have h4 : 4 * Real.arctan m = 4 * (-θ) + ((2 * k + 1 : ℤ) : ℝ) * (2 * Real.pi) := by
      push_cast; linarith
    unfold orientation
    rw [h4, hadd_zmul]

/-- `orientationDist (-θ₁) (-θ₂) = orientationDist θ₁ θ₂`. -/
private lemma orientationDist_neg_neg (θ₁ θ₂ : ℝ) :
    orientationDist (-θ₁) (-θ₂) = orientationDist θ₁ θ₂ := by
  unfold orientationDist orientation
  simp only [mul_neg, Real.Angle.coe_neg, dist_neg_neg]

/-- `|arctan m₁ - arctan m₂| ≤ |m₁ - m₂|` on all of `ℝ`. -/
private lemma abs_arctan_sub_le' (m₁ m₂ : ℝ) : |Real.arctan m₁ - Real.arctan m₂| ≤ |m₁ - m₂| := by
  have h := (convex_univ : Convex ℝ (univ : Set ℝ)).norm_image_sub_le_of_norm_deriv_le
    (fun x _ => Real.differentiableAt_arctan x) (C := 1) (fun x _ => by
      rw [Real.deriv_arctan, Real.norm_eq_abs, abs_of_pos (by positivity),
        div_le_one (by positivity)]
      linarith [sq_nonneg x])
    (mem_univ m₂) (mem_univ m₁)
  simpa [Real.norm_eq_abs] using h

/-- For edge slopes `m₁` of `q₁` and `m₂` of `q₂`,
`orientationDist q₁.angle q₂.angle ≤ |m₁ - m₂|`. -/
private lemma orientationDist_le_abs_edge_slope_sub {θ₁ θ₂ m₁ m₂ : ℝ}
    (hm₁ : m₁ * Real.cos θ₁ + Real.sin θ₁ = 0 ∨ m₁ * Real.sin θ₁ - Real.cos θ₁ = 0)
    (hm₂ : m₂ * Real.cos θ₂ + Real.sin θ₂ = 0 ∨ m₂ * Real.sin θ₂ - Real.cos θ₂ = 0) :
    orientationDist θ₁ θ₂ ≤ |m₁ - m₂| := by
  rw [← orientationDist_neg_neg]
  have heq : orientationDist (-θ₁) (-θ₂) = orientationDist (Real.arctan m₁) (Real.arctan m₂) := by
    unfold orientationDist
    rw [orientation_arctan_of_edge_slope hm₁, orientation_arctan_of_edge_slope hm₂]
  rw [heq]
  exact (orientationDist_le_abs_sub _ _).trans (abs_arctan_sub_le' m₁ m₂)

/-- An affine function `A * y + B` that never vanishes on `Ioo y₀ y₁` has constant sign there. -/
private lemma affine_const_sign_of_ne_zero {y₀ y₁ A B : ℝ} (hy : y₀ < y₁)
    (hne : ∀ y ∈ Ioo y₀ y₁, A * y + B ≠ 0) :
    (∀ y ∈ Ioo y₀ y₁, 0 < A * y + B) ∨ (∀ y ∈ Ioo y₀ y₁, A * y + B < 0) := by
  have hmid : (y₀ + y₁) / 2 ∈ Ioo y₀ y₁ := ⟨by linarith, by linarith⟩
  have hroot : ∀ u v : ℝ, u ∈ Ioo y₀ y₁ → v ∈ Ioo y₀ y₁ →
      A * u + B < 0 → 0 < A * v + B → False := by
    intro u v hu hv hneg hpos
    have hA : A ≠ 0 := by intro h0; subst h0; linarith
    set t := -B / A
    have ht0 : A * t + B = 0 := by simp only [t]; field_simp [hA]; ring
    have htu : (t - u) * A = -(A * u + B) := by simp only [t]; field_simp [hA]; ring
    have htv : (v - t) * A = A * v + B := by simp only [t]; field_simp [hA]; ring
    have ht_mem : t ∈ Ioo y₀ y₁ := by
      rcases lt_or_gt_of_ne hA with hAn | hAp
      · have h1 : t < u := by nlinarith
        have h2 : v < t := by nlinarith
        exact ⟨hv.1.trans h2, h1.trans hu.2⟩
      · have h1 : u < t := by nlinarith
        have h2 : t < v := by nlinarith
        exact ⟨hu.1.trans h1, h2.trans hv.2⟩
    exact hne t ht_mem ht0
  rcases lt_or_gt_of_ne (hne _ hmid) with hneg | hpos
  · right
    intro y hy'
    rcases lt_or_gt_of_ne (hne y hy') with h | h
    · exact h
    · exact False.elim (hroot _ _ hmid hy' hneg h)
  · left
    intro y hy'
    rcases lt_or_gt_of_ne (hne y hy') with h | h
    · exact False.elim (hroot _ _ hy' hmid h hpos)
    · exact h

/-- Solving `-(1/2) < a * x + d < 1/2` for `x` when `a ≠ 0`. -/
private lemma linear_strip_iff {a d x : ℝ} (ha : a ≠ 0) :
    (-(1 / 2 : ℝ) < a * x + d ∧ a * x + d < 1 / 2) ↔
      -d / a - 1 / (2 * |a|) < x ∧ x < -d / a + 1 / (2 * |a|) := by
  have hpos : 0 < |a| := abs_pos.mpr ha
  have h1 : (-(1 / 2 : ℝ) < a * x + d ∧ a * x + d < 1 / 2) ↔ |a * x + d| < 1 / 2 :=
    abs_lt.symm
  have h2 : a * x + d = a * (x - (-d / a)) := by field_simp [ha]; ring
  rw [h1, h2, abs_mul, ← lt_div_iff₀' hpos,
    show (1 / 2 : ℝ) / |a| = 1 / (2 * |a|) by field_simp, abs_lt]
  constructor <;> intro ⟨hl, hr⟩ <;> exact ⟨by linarith, by linarith⟩

/-- An affine horizontal slice of a `UnitSquare` on an open `y`-interval `(y₀, y₁)` avoiding all
four corner `y`-coordinates of the tile. -/
private lemma openTile_affine_slice_of_no_corners (q : UnitSquare) {y₀ y₁ : ℝ} (hy : y₀ < y₁)
    (hno : ∀ s : Bool × Bool, cornerY q s ∉ Ioo y₀ y₁) :
    (∀ y ∈ Ioo y₀ y₁, ∀ x : ℝ, (x, y) ∉ q.openTile) ∨
    ∃ (mL bL mR bR : ℝ),
      (mL * Real.cos q.angle + Real.sin q.angle = 0 ∨
        mL * Real.sin q.angle - Real.cos q.angle = 0) ∧
      (mR * Real.cos q.angle + Real.sin q.angle = 0 ∨
        mR * Real.sin q.angle - Real.cos q.angle = 0) ∧
      (∀ y ∈ Ioo y₀ y₁, mL * y + bL < mR * y + bR) ∧
      (∀ y ∈ Ioo y₀ y₁, ∀ x : ℝ,
        (x, y) ∈ q.openTile ↔ mL * y + bL < x ∧ x < mR * y + bR) := by
  set c := Real.cos q.angle
  set s := Real.sin q.angle
  set cx := q.center.1
  set cy := q.center.2
  have hcs2 : c ^ 2 + s ^ 2 = 1 := Real.cos_sq_add_sin_sq q.angle
  -- Axis-parallel case 1: `s = 0` (`|c| = 1`).
  by_cases hs0 : s = 0
  · have hc_abs : |c| = 1 := by
      have : c ^ 2 = 1 := by nlinarith
      rw [← sq_abs] at this; nlinarith [abs_nonneg c]
    have hcy_lo : cy - 1 / 2 ∉ Ioo y₀ y₁ := by
      rcases abs_cases c with ⟨hc1, _⟩ | ⟨hc1, _⟩
      · have h := hno (false, false); unfold cornerY at h
        rwa [show cy - 1 / 2 =
            q.center.2 + -(1 / 2) * Real.sin q.angle + -(1 / 2) * Real.cos q.angle by
          dsimp only [c, s, cy] at hs0 hc1 ⊢; linarith]
      · have h := hno (false, true); unfold cornerY at h
        rwa [show cy - 1 / 2 =
            q.center.2 + -(1 / 2) * Real.sin q.angle + (1 / 2) * Real.cos q.angle by
          dsimp only [c, s, cy] at hs0 hc1 ⊢; linarith]
    have hcy_hi : cy + 1 / 2 ∉ Ioo y₀ y₁ := by
      rcases abs_cases c with ⟨hc1, _⟩ | ⟨hc1, _⟩
      · have h := hno (false, true); unfold cornerY at h
        rwa [show cy + 1 / 2 =
            q.center.2 + -(1 / 2) * Real.sin q.angle + (1 / 2) * Real.cos q.angle by
          dsimp only [c, s, cy] at hs0 hc1 ⊢; linarith]
      · have h := hno (false, false); unfold cornerY at h
        rwa [show cy + 1 / 2 =
            q.center.2 + -(1 / 2) * Real.sin q.angle + -(1 / 2) * Real.cos q.angle by
          dsimp only [c, s, cy] at hs0 hc1 ⊢; linarith]
    have hmem_iff : ∀ y x : ℝ, (x, y) ∈ q.openTile ↔
        cx - 1 / 2 < x ∧ x < cx + 1 / 2 ∧ cy - 1 / 2 < y ∧ y < cy + 1 / 2 := by
      intro y x
      simp only [UnitSquare.openTile, UnitSquare.coord, mem_preimage, mem_prod, mem_Ioo]
      change (-(1 / 2) < (x - cx) * c + (y - cy) * s ∧ (x - cx) * c + (y - cy) * s < 1 / 2) ∧
        (-(1 / 2) < -(x - cx) * s + (y - cy) * c ∧ -(x - cx) * s + (y - cy) * c < 1 / 2) ↔ _
      rw [hs0]
      rcases abs_cases c with ⟨hc1, _⟩ | ⟨hc1, _⟩
      · have hc' : c = 1 := by linarith
        rw [hc']
        exact ⟨fun ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩ => ⟨by linarith, by linarith, by linarith, by linarith⟩,
               fun ⟨h1, h2, h3, h4⟩ => ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩⟩
      · have hc' : c = -1 := by linarith
        rw [hc']
        exact ⟨fun ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩ => ⟨by linarith, by linarith, by linarith, by linarith⟩,
               fun ⟨h1, h2, h3, h4⟩ => ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩⟩
    by_cases hsub : Ioo y₀ y₁ ⊆ Ioo (cy - 1 / 2) (cy + 1 / 2)
    · right
      refine ⟨0, cx - 1 / 2, 0, cx + 1 / 2, Or.inl (by simp [s, hs0]), Or.inl (by simp [s, hs0]),
        fun _ _ => by linarith, fun y hy' x => ?_⟩
      rw [hmem_iff]
      have hyc := hsub hy'
      simp only [zero_mul, zero_add]
      exact ⟨fun h => ⟨h.1, h.2.1⟩, fun h => ⟨h.1, h.2, hyc.1, hyc.2⟩⟩
    · left
      intro y hy' x hx
      rw [hmem_iff] at hx
      apply hsub
      intro t ht
      have h1 : cy - 1 / 2 ≤ y₀ := by
        by_contra hlt; push Not at hlt
        exact hcy_lo ⟨hlt, hx.2.2.1.trans hy'.2⟩
      have h2 : y₁ ≤ cy + 1 / 2 := by
        by_contra hlt; push Not at hlt
        exact hcy_hi ⟨hy'.1.trans hx.2.2.2, hlt⟩
      exact ⟨h1.trans_lt ht.1, ht.2.trans_le h2⟩
  -- Axis-parallel case 2: `c = 0` (`|s| = 1`).
  by_cases hc0 : c = 0
  · have hs_abs : |s| = 1 := by
      have : s ^ 2 = 1 := by nlinarith
      rw [← sq_abs] at this; nlinarith [abs_nonneg s]
    have hcy_lo : cy - 1 / 2 ∉ Ioo y₀ y₁ := by
      rcases abs_cases s with ⟨hs1, _⟩ | ⟨hs1, _⟩
      · have h := hno (false, false); unfold cornerY at h
        rwa [show cy - 1 / 2 =
            q.center.2 + -(1 / 2) * Real.sin q.angle + -(1 / 2) * Real.cos q.angle by
          dsimp only [c, s, cy] at hc0 hs1 ⊢; linarith]
      · have h := hno (true, false); unfold cornerY at h
        rwa [show cy - 1 / 2 =
            q.center.2 + (1 / 2) * Real.sin q.angle + -(1 / 2) * Real.cos q.angle by
          dsimp only [c, s, cy] at hc0 hs1 ⊢; linarith]
    have hcy_hi : cy + 1 / 2 ∉ Ioo y₀ y₁ := by
      rcases abs_cases s with ⟨hs1, _⟩ | ⟨hs1, _⟩
      · have h := hno (true, false); unfold cornerY at h
        rwa [show cy + 1 / 2 =
            q.center.2 + (1 / 2) * Real.sin q.angle + -(1 / 2) * Real.cos q.angle by
          dsimp only [c, s, cy] at hc0 hs1 ⊢; linarith]
      · have h := hno (false, false); unfold cornerY at h
        rwa [show cy + 1 / 2 =
            q.center.2 + -(1 / 2) * Real.sin q.angle + -(1 / 2) * Real.cos q.angle by
          dsimp only [c, s, cy] at hc0 hs1 ⊢; linarith]
    have hmem_iff : ∀ y x : ℝ, (x, y) ∈ q.openTile ↔
        cx - 1 / 2 < x ∧ x < cx + 1 / 2 ∧ cy - 1 / 2 < y ∧ y < cy + 1 / 2 := by
      intro y x
      simp only [UnitSquare.openTile, UnitSquare.coord, mem_preimage, mem_prod, mem_Ioo]
      change (-(1 / 2) < (x - cx) * c + (y - cy) * s ∧ (x - cx) * c + (y - cy) * s < 1 / 2) ∧
        (-(1 / 2) < -(x - cx) * s + (y - cy) * c ∧ -(x - cx) * s + (y - cy) * c < 1 / 2) ↔ _
      rw [hc0]
      rcases abs_cases s with ⟨hs1, _⟩ | ⟨hs1, _⟩
      · have hs' : s = 1 := by linarith
        rw [hs']
        exact ⟨fun ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩ => ⟨by linarith, by linarith, by linarith, by linarith⟩,
               fun ⟨h1, h2, h3, h4⟩ => ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩⟩
      · have hs' : s = -1 := by linarith
        rw [hs']
        exact ⟨fun ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩ => ⟨by linarith, by linarith, by linarith, by linarith⟩,
               fun ⟨h1, h2, h3, h4⟩ => ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩⟩
    by_cases hsub : Ioo y₀ y₁ ⊆ Ioo (cy - 1 / 2) (cy + 1 / 2)
    · right
      refine ⟨0, cx - 1 / 2, 0, cx + 1 / 2, Or.inr (by simp [c, hc0]), Or.inr (by simp [c, hc0]),
        fun _ _ => by linarith, fun y hy' x => ?_⟩
      rw [hmem_iff]
      have hyc := hsub hy'
      simp only [zero_mul, zero_add]
      exact ⟨fun h => ⟨h.1, h.2.1⟩, fun h => ⟨h.1, h.2, hyc.1, hyc.2⟩⟩
    · left
      intro y hy' x hx
      rw [hmem_iff] at hx
      apply hsub
      intro t ht
      have h1 : cy - 1 / 2 ≤ y₀ := by
        by_contra hlt; push Not at hlt
        exact hcy_lo ⟨hlt, hx.2.2.1.trans hy'.2⟩
      have h2 : y₁ ≤ cy + 1 / 2 := by
        by_contra hlt; push Not at hlt
        exact hcy_hi ⟨hy'.1.trans hx.2.2.2, hlt⟩
      exact ⟨h1.trans_lt ht.1, ht.2.trans_le h2⟩
  -- General oblique case: `c ≠ 0` and `s ≠ 0`.
  set mU : ℝ := -s / c
  set mV : ℝ := c / s
  have hmU_slope : mU * c + s = 0 := by simp only [mU]; field_simp [hc0]; ring
  have hmV_slope : mV * s - c = 0 := by simp only [mV]; field_simp [hs0]; ring
  set dU : ℝ := 1 / (2 * |c|)
  set dV : ℝ := 1 / (2 * |s|)
  have hdU_pos : 0 < dU := by positivity
  have hdV_pos : 0 < dV := by positivity
  set bU_lo : ℝ := cx - mU * cy - dU
  set bU_hi : ℝ := cx - mU * cy + dU
  set bV_lo : ℝ := cx - mV * cy - dV
  set bV_hi : ℝ := cx - mV * cy + dV
  have hmem_iff : ∀ y x : ℝ, (x, y) ∈ q.openTile ↔
      (mU * y + bU_lo < x ∧ mV * y + bV_lo < x) ∧
      (x < mU * y + bU_hi ∧ x < mV * y + bV_hi) := by
    intro y x
    have hU := linear_strip_iff (a := c) (d := -cx * c + (y - cy) * s) (x := x) hc0
    have hV := linear_strip_iff (a := -s) (d := cx * s + (y - cy) * c) (x := x)
      (neg_ne_zero.mpr hs0)
    have eqU : c * x + (-cx * c + (y - cy) * s) = (x - cx) * c + (y - cy) * s := by ring
    have eqV : -s * x + (cx * s + (y - cy) * c) = -(x - cx) * s + (y - cy) * c := by ring
    have eqU_c : -(-cx * c + (y - cy) * s) / c = mU * y + (cx - mU * cy) := by
      simp only [mU]; field_simp [hc0]; ring
    have eqV_c : -(cx * s + (y - cy) * c) / (-s) = mV * y + (cx - mV * cy) := by
      simp only [mV]; field_simp [hs0]; ring
    rw [eqU, eqU_c] at hU
    rw [eqV, eqV_c, abs_neg] at hV
    simp only [UnitSquare.openTile, UnitSquare.coord, mem_preimage, mem_prod, mem_Ioo]
    change ((-(1 / 2) < (x - cx) * c + (y - cy) * s ∧ (x - cx) * c + (y - cy) * s < 1 / 2) ∧
      (-(1 / 2) < -(x - cx) * s + (y - cy) * c ∧ -(x - cx) * s + (y - cy) * c < 1 / 2)) ↔ _
    rw [hU, hV]
    simp only [bU_lo, bU_hi, bV_lo, bV_hi, dU, dV]
    constructor <;> rintro ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩ <;>
      exact ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩
  -- Every intersection of a U-line and V-line occurs at a corner `y`-value of `q`.
  have hUV_ne : ∀ (eU eV : ℝ), (eU = 1 ∨ eU = -1) → (eV = 1 ∨ eV = -1) →
      ∀ y ∈ Ioo y₀ y₁,
        (mU - mV) * y + ((cx - mU * cy + eU * dU) - (cx - mV * cy + eV * dV)) ≠ 0 := by
    intro eU eV heU heV y hy' heq
    set aU : ℝ := eU * (if 0 < c then (1 / 2 : ℝ) else -(1 / 2))
    set aV : ℝ := eV * (if 0 < s then (1 / 2 : ℝ) else -(1 / 2))
    have haU_eq : eU * dU = aU / c := by
      simp only [dU, aU]
      rcases lt_or_gt_of_ne hc0 with hcn | hcp
      · rw [abs_of_neg hcn, ite_eq_right_iff.mpr (fun h => (not_lt.mpr hcn.le h).elim)]
        field_simp [hc0]
      · rw [abs_of_pos hcp, ite_eq_left_iff.mpr (fun h => (h hcp).elim)]
        field_simp [hc0]
    have haV_eq : eV * dV = aV / s := by
      simp only [dV, aV]
      rcases lt_or_gt_of_ne hs0 with hsn | hsp
      · rw [abs_of_neg hsn, ite_eq_right_iff.mpr (fun h => (not_lt.mpr hsn.le h).elim)]
        field_simp [hs0]
      · rw [abs_of_pos hsp, ite_eq_left_iff.mpr (fun h => (h hsp).elim)]
        field_simp [hs0]
    have hy_eq : y = cy + aU * s - aV * c := by
      rw [haU_eq, haV_eq] at heq
      have h1 :
          ((mU - mV) * y + ((cx - mU * cy + aU / c) - (cx - mV * cy + aV / s))) * (c * s) = 0 := by
        rw [heq, zero_mul]
      have h2 : ((mU - mV) * y + ((cx - mU * cy + aU / c) - (cx - mV * cy + aV / s))) * (c * s) =
          -(c ^ 2 + s ^ 2) * (y - cy) + aU * s - aV * c := by
        simp only [mU, mV]; field_simp [hc0, hs0]; ring
      rw [hcs2] at h2
      linarith
    have haU_cases : aU = 1 / 2 ∨ aU = -(1 / 2) := by
      simp only [aU]; rcases heU with rfl | rfl <;> by_cases h : 0 < c <;> simp [h]
    have haV_cases : aV = 1 / 2 ∨ aV = -(1 / 2) := by
      simp only [aV]; rcases heV with rfl | rfl <;> by_cases h : 0 < s <;> simp [h]
    have hcor : ∃ p : Bool × Bool, y = cornerY q p := by
      rcases haU_cases with hU1 | hU2 <;> rcases haV_cases with hV1 | hV2
      · exact ⟨(true, false), by
          unfold cornerY; simp only [Bool.false_eq_true, ↓reduceIte]
          rw [hU1, hV1] at hy_eq; dsimp only [c, s, cy] at hy_eq; linarith⟩
      · exact ⟨(true, true), by
          unfold cornerY; simp only [↓reduceIte]
          rw [hU1, hV2] at hy_eq; dsimp only [c, s, cy] at hy_eq; linarith⟩
      · exact ⟨(false, false), by
          unfold cornerY; simp only [Bool.false_eq_true, ↓reduceIte]
          rw [hU2, hV1] at hy_eq; dsimp only [c, s, cy] at hy_eq; linarith⟩
      · exact ⟨(false, true), by
          unfold cornerY; simp only [Bool.false_eq_true, ↓reduceIte]
          rw [hU2, hV2] at hy_eq; dsimp only [c, s, cy] at hy_eq; linarith⟩
    obtain ⟨p, rfl⟩ := hcor
    exact hno p hy'
  have hL_cmp := affine_const_sign_of_ne_zero hy (A := mU - mV) (B := bU_lo - bV_lo) (by
    intro y hy'
    have h := hUV_ne (-1) (-1) (Or.inr rfl) (Or.inr rfl) y hy'
    convert h using 1; simp only [bU_lo, bV_lo]; ring)
  have hR_cmp := affine_const_sign_of_ne_zero hy (A := mU - mV) (B := bU_hi - bV_hi) (by
    intro y hy'
    have h := hUV_ne 1 1 (Or.inl rfl) (Or.inl rfl) y hy'
    convert h using 1; simp only [bU_hi, bV_hi]; ring)
  obtain ⟨mL, bL, hmL, hL_eq⟩ : ∃ mL bL,
      (mL * c + s = 0 ∨ mL * s - c = 0) ∧
      (∀ y ∈ Ioo y₀ y₁, ∀ x, mU * y + bU_lo < x ∧ mV * y + bV_lo < x ↔ mL * y + bL < x) ∧
      ((mL = mU ∧ bL = bU_lo) ∨ (mL = mV ∧ bL = bV_lo)) := by
    rcases hL_cmp with hpos | hneg
    · exact ⟨mU, bU_lo, Or.inl hmU_slope,
        fun y hy' x => ⟨fun h => h.1, fun h => ⟨h, by linarith [hpos y hy']⟩⟩, Or.inl ⟨rfl, rfl⟩⟩
    · exact ⟨mV, bV_lo, Or.inr hmV_slope,
        fun y hy' x => ⟨fun h => h.2, fun h => ⟨by linarith [hneg y hy'], h⟩⟩, Or.inr ⟨rfl, rfl⟩⟩
  obtain ⟨mR, bR, hmR, hR_eq⟩ : ∃ mR bR,
      (mR * c + s = 0 ∨ mR * s - c = 0) ∧
      (∀ y ∈ Ioo y₀ y₁, ∀ x, x < mU * y + bU_hi ∧ x < mV * y + bV_hi ↔ x < mR * y + bR) ∧
      ((mR = mU ∧ bR = bU_hi) ∨ (mR = mV ∧ bR = bV_hi)) := by
    rcases hR_cmp with hpos | hneg
    · exact ⟨mV, bV_hi, Or.inr hmV_slope,
        fun y hy' x => ⟨fun h => h.2, fun h => ⟨by linarith [hpos y hy'], h⟩⟩, Or.inr ⟨rfl, rfl⟩⟩
    · exact ⟨mU, bU_hi, Or.inl hmU_slope,
        fun y hy' x => ⟨fun h => h.1, fun h => ⟨h, by linarith [hneg y hy']⟩⟩, Or.inl ⟨rfl, rfl⟩⟩
  have hLR_ne : ∀ y ∈ Ioo y₀ y₁, (mR - mL) * y + (bR - bL) ≠ 0 := by
    intro y hy'
    rcases hL_eq.2 with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> rcases hR_eq.2 with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
    · simp only [bU_hi, bU_lo]; intro heq; linarith
    · have h := hUV_ne (-1) 1 (Or.inr rfl) (Or.inl rfl) y hy'
      intro heq; apply h; simp only [bU_lo, bV_hi] at heq ⊢; linarith
    · have h := hUV_ne 1 (-1) (Or.inl rfl) (Or.inr rfl) y hy'
      convert h using 1; simp only [bU_hi, bV_lo]; ring
    · simp only [bV_hi, bV_lo]; intro heq; linarith
  rcases affine_const_sign_of_ne_zero hy hLR_ne with hpos | hneg
  · right
    refine ⟨mL, bL, mR, bR, hmL, hmR, fun y hy' => by linarith [hpos y hy'], fun y hy' x => ?_⟩
    rw [hmem_iff, hL_eq.1 y hy' x, hR_eq.1 y hy' x]
  · left
    intro y hy' x hx
    rw [hmem_iff, hL_eq.1 y hy' x, hR_eq.1 y hy' x] at hx
    linarith [hneg y hy']

/-! ## Section 2: Vertex-free sub-strip uncovered area bound -/

/-- Area of the open trapezoid `{(x, y) | y ∈ (y₀, y₁) ∧ m₁ * y + b₁ < x ∧ x < m₂ * y + b₂}`
is at least `(y₁ - y₀) ^ 2 * |m₂ - m₁| / 2`. -/
private lemma trapezoid_volume_ge {y₀ y₁ m₁ b₁ m₂ b₂ : ℝ} (hy : y₀ < y₁)
    (hle : ∀ y ∈ Ioo y₀ y₁, m₁ * y + b₁ ≤ m₂ * y + b₂) :
    ENNReal.ofReal ((y₁ - y₀) ^ 2 * |m₂ - m₁| / 2) ≤
      volume {p : Point | p.2 ∈ Ioo y₀ y₁ ∧ m₁ * p.2 + b₁ < p.1 ∧ p.1 < m₂ * p.2 + b₂} := by
  set G : Set Point :=
    {p : Point | p.2 ∈ Ioo y₀ y₁ ∧ m₁ * p.2 + b₁ < p.1 ∧ p.1 < m₂ * p.2 + b₂}
  have hG_open : IsOpen G := by
    have h1 : IsOpen {p : Point | y₀ < p.2} := isOpen_lt continuous_const continuous_snd
    have h2 : IsOpen {p : Point | p.2 < y₁} := isOpen_lt continuous_snd continuous_const
    have h3 : IsOpen {p : Point | m₁ * p.2 + b₁ < p.1} :=
      isOpen_lt ((continuous_const.mul continuous_snd).add continuous_const) continuous_fst
    have h4 : IsOpen {p : Point | p.1 < m₂ * p.2 + b₂} :=
      isOpen_lt continuous_fst ((continuous_const.mul continuous_snd).add continuous_const)
    have hG_eq : G = {p : Point | y₀ < p.2} ∩ ({p : Point | p.2 < y₁} ∩
        ({p : Point | m₁ * p.2 + b₁ < p.1} ∩ {p : Point | p.1 < m₂ * p.2 + b₂})) := by
      ext p; simp only [G, mem_inter_iff, mem_ofPred_eq, mem_Ioo]; tauto
    rw [hG_eq]
    exact h1.inter (h2.inter (h3.inter h4))
  have hle_Icc : ∀ y ∈ Icc y₀ y₁, m₁ * y + b₁ ≤ m₂ * y + b₂ := by
    intro y hy'
    have hcont : Continuous (fun t : ℝ => (m₂ * t + b₂) - (m₁ * t + b₁)) := by fun_prop
    have hcl : y ∈ closure (Ioo y₀ y₁) := by rw [closure_Ioo hy.ne]; exact hy'
    have hge := (isClosed_le continuous_const hcont).closure_subset_iff.mpr
      (fun t ht => sub_nonneg.mpr (hle t ht)) hcl
    exact sub_nonneg.mp hge
  have hvol_eq : volume G =
      ∫⁻ y in Ioo y₀ y₁, ENNReal.ofReal ((m₂ * y + b₂) - (m₁ * y + b₁)) := by
    rw [Measure.volume_eq_prod, Measure.prod_apply_symm hG_open.measurableSet]
    rw [← lintegral_indicator measurableSet_Ioo]
    refine lintegral_congr fun y => ?_
    by_cases hy' : y ∈ Ioo y₀ y₁
    · rw [indicator_of_mem hy']
      have hpre : (fun x => (x, y)) ⁻¹' G = Ioo (m₁ * y + b₁) (m₂ * y + b₂) := by
        ext x; simp only [G, mem_preimage, mem_ofPred_eq, mem_Ioo, hy'.1, hy'.2, true_and]
      rw [hpre, Real.volume_Ioo]
    · rw [indicator_of_notMem hy']
      have hpre : (fun x => (x, y)) ⁻¹' G = ∅ := by
        ext x; simp only [G, mem_preimage, mem_ofPred_eq, mem_empty_iff_false, iff_false]
        intro h; exact hy' h.1
      rw [hpre, measure_empty]
  have hint_nn : ∀ y ∈ Ioo y₀ y₁, 0 ≤ (m₂ * y + b₂) - (m₁ * y + b₁) :=
    fun y hy' => sub_nonneg.mpr (hle y hy')
  have hint_int : IntegrableOn (fun y => (m₂ * y + b₂) - (m₁ * y + b₁)) (Ioo y₀ y₁) volume :=
    ((continuous_const.mul continuous_id |>.add continuous_const).sub
      (continuous_const.mul continuous_id |>.add continuous_const)).integrableOn_Icc.mono_set
      Ioo_subset_Icc_self
  have hvol_real : volume G =
      ENNReal.ofReal (∫ y in y₀..y₁, ((m₂ * y + b₂) - (m₁ * y + b₁))) := by
    rw [hvol_eq, ← ofReal_integral_eq_lintegral_ofReal hint_int (ae_restrict_of_forall_mem
      measurableSet_Ioo hint_nn),
      intervalIntegral.integral_of_le hy.le, integral_Ioc_eq_integral_Ioo]
  rw [hvol_real]
  apply ENNReal.ofReal_le_ofReal
  have hshift : (∫ y in y₀..y₁, ((m₂ * y + b₂) - (m₁ * y + b₁))) =
      ∫ t in (0 : ℝ)..(y₁ - y₀),
        (((m₂ * y₀ + b₂) - (m₁ * y₀ + b₁)) + (m₂ - m₁) * t) := by
    have hcomp := intervalIntegral.integral_comp_add_left
      (f := fun y => (m₂ * y + b₂) - (m₁ * y + b₁)) (a := 0) (b := y₁ - y₀) y₀
    simp only [add_zero, add_sub_cancel] at hcomp
    rw [← hcomp]
    refine intervalIntegral.integral_congr fun t _ => ?_
    ring
  rw [hshift]
  exact affine_gap_area (sub_nonneg.mpr hy.le)
    (sub_nonneg.mpr (hle_Icc y₀ (left_mem_Icc.mpr hy.le)))
    (by
      have h1 := hle_Icc y₁ (right_mem_Icc.mpr hy.le)
      linarith)

/-- Difference between `P.uncovered` and `rect a b \ ⋃ i, openTile i` has volume zero. -/
private lemma volume_openUncovered_eq {ι : Type*} [Finite ι] {a b : ℝ} (P : Packing ι a b)
    (S : Set Point) :
    volume ((rect a b \ ⋃ i, (P.tile i).openTile) ∩ S) = volume (P.uncovered ∩ S) := by
  have : Countable ι := Finite.to_countable
  apply le_antisymm
  · have hsub : (rect a b \ ⋃ i, (P.tile i).openTile) ∩ S ⊆
        (P.uncovered ∩ S) ∪ ⋃ i, ((P.tile i).closedTile \ (P.tile i).openTile) := by
      intro p ⟨⟨hrect, hno⟩, hS⟩
      by_cases hc : p ∈ ⋃ i, (P.tile i).closedTile
      · right
        obtain ⟨i, hi⟩ := mem_iUnion.mp hc
        exact mem_iUnion.mpr ⟨i, hi, fun ho => hno (mem_iUnion.mpr ⟨i, ho⟩)⟩
      · left; exact ⟨⟨hrect, hc⟩, hS⟩
    have hbd : volume (⋃ i, ((P.tile i).closedTile \ (P.tile i).openTile)) = 0 := by
      refine measure_iUnion_null fun i => ?_
      have h1 : volume (P.tile i).openTile = 1 := (P.tile i).volume_openTile
      have h2 : volume (P.tile i).closedTile = 1 := (P.tile i).volume_closedTile
      rw [measure_sdiff (P.tile i).openTile_subset_closedTile
        (P.tile i).isOpen_openTile.nullMeasurableSet (by rw [h1]; exact ENNReal.one_ne_top),
        h2, h1, tsub_self]
    calc volume ((rect a b \ ⋃ i, (P.tile i).openTile) ∩ S)
        ≤ volume ((P.uncovered ∩ S) ∪ ⋃ i, ((P.tile i).closedTile \ (P.tile i).openTile)) :=
          measure_mono hsub
      _ ≤ volume (P.uncovered ∩ S) + volume (⋃ i, ((P.tile i).closedTile \ (P.tile i).openTile)) :=
          measure_union_le _ _
      _ = volume (P.uncovered ∩ S) := by rw [hbd, add_zero]
  · refine measure_mono (inter_subset_inter_left S (sdiff_subset_sdiff_right ?_))
    exact iUnion_mono fun i => (P.tile i).openTile_subset_closedTile

/-- **Vertex-free sub-strip lemma (tile-to-tile):**
If `(y₀, y₁)` avoids all corner `y`-coordinates of tiles meeting `[xL, xR] × (y₀, y₁)`,
and tile `iL` contains `{xL} × (y₀, y₁)` while tile `iR` contains `{xR} × (y₀, y₁)`
(with `xL ≤ xR` and `[xL, xR] × (y₀, y₁) ⊆ rect a b`), then
```
  (y₁ - y₀) ^ 2 * orientationDist (P.tile iL).angle (P.tile iR).angle / 2
    ≤ volume.real (P.uncovered ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)).
``` -/
private lemma substrip_tile_to_tile_le {ι : Type*} [Finite ι] {a b : ℝ} (P : Packing ι a b)
    {xL xR y₀ y₁ : ℝ} (hx : xL ≤ xR) (hy : y₀ < y₁)
    (hrect : Icc xL xR ×ˢ Ioo y₀ y₁ ⊆ rect a b)
    {iL iR : ι}
    (hL_cov : ∀ y ∈ Ioo y₀ y₁, (xL, y) ∈ (P.tile iL).openTile)
    (hR_cov : ∀ y ∈ Ioo y₀ y₁, (xR, y) ∈ (P.tile iR).openTile)
    (hno : ∀ i : ι, ((P.tile i).openTile ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)).Nonempty →
      ∀ s : Bool × Bool, cornerY (P.tile i) s ∉ Ioo y₀ y₁) :
    ENNReal.ofReal ((y₁ - y₀) ^ 2 * orientationDist (P.tile iL).angle (P.tile iR).angle / 2) ≤
      volume (P.uncovered ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)) := by
  classical
  have : Fintype ι := Fintype.ofFinite ι
  -- Active tiles meeting `Icc xL xR ×ˢ Ioo y₀ y₁`.
  set S : Finset ι :=
    Finset.univ.filter (fun i => ((P.tile i).openTile ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)).Nonempty)
  have hmid : (y₀ + y₁) / 2 ∈ Ioo y₀ y₁ := ⟨by linarith, by linarith⟩
  have hiL : iL ∈ S := Finset.mem_filter.mpr
    ⟨Finset.mem_univ _, ⟨(xL, (y₀ + y₁) / 2), hL_cov _ hmid, ⟨left_mem_Icc.mpr hx, hmid⟩⟩⟩
  have hiR : iR ∈ S := Finset.mem_filter.mpr
    ⟨Finset.mem_univ _, ⟨(xR, (y₀ + y₁) / 2), hR_cov _ hmid, ⟨right_mem_Icc.mpr hx, hmid⟩⟩⟩
  -- For every `i ∈ S`, extract its affine left/right edges `(mL i, bL i)` and `(mR i, bR i)`
  -- as opaque non-dependent functions `ι → ℝ` so later tactics never unfold `Classical.choose`.
  obtain ⟨mL, bL, mR, bR, hdata⟩ :
      ∃ (mL bL mR bR : ι → ℝ), ∀ i ∈ S,
        (mL i * Real.cos (P.tile i).angle + Real.sin (P.tile i).angle = 0 ∨
          mL i * Real.sin (P.tile i).angle - Real.cos (P.tile i).angle = 0) ∧
        (mR i * Real.cos (P.tile i).angle + Real.sin (P.tile i).angle = 0 ∨
          mR i * Real.sin (P.tile i).angle - Real.cos (P.tile i).angle = 0) ∧
        (∀ y ∈ Ioo y₀ y₁, mL i * y + bL i < mR i * y + bR i) ∧
        (∀ y ∈ Ioo y₀ y₁, ∀ x : ℝ,
          (x, y) ∈ (P.tile i).openTile ↔ mL i * y + bL i < x ∧ x < mR i * y + bR i) := by
    have hslice : ∀ i : ι, i ∈ S →
        ∃ d : ℝ × ℝ × ℝ × ℝ,
          (d.1 * Real.cos (P.tile i).angle + Real.sin (P.tile i).angle = 0 ∨
            d.1 * Real.sin (P.tile i).angle - Real.cos (P.tile i).angle = 0) ∧
          (d.2.2.1 * Real.cos (P.tile i).angle + Real.sin (P.tile i).angle = 0 ∨
            d.2.2.1 * Real.sin (P.tile i).angle - Real.cos (P.tile i).angle = 0) ∧
          (∀ y ∈ Ioo y₀ y₁, d.1 * y + d.2.1 < d.2.2.1 * y + d.2.2.2) ∧
          (∀ y ∈ Ioo y₀ y₁, ∀ x : ℝ,
            (x, y) ∈ (P.tile i).openTile ↔ d.1 * y + d.2.1 < x ∧ x < d.2.2.1 * y + d.2.2.2) := by
      intro i hi
      have hne := (Finset.mem_filter.mp hi).2
      rcases openTile_affine_slice_of_no_corners (P.tile i) hy (hno i hne) with
        hemp | ⟨a1, a2, a3, a4, h1, h2, h3, h4⟩
      · obtain ⟨p, hp1, hp2⟩ := hne
        exact False.elim (hemp p.2 hp2.2 p.1 hp1)
      · exact ⟨(a1, a2, a3, a4), h1, h2, h3, h4⟩
    choose data hd using hslice
    exact ⟨fun i => if hi : i ∈ S then (data i hi).1 else 0,
      fun i => if hi : i ∈ S then (data i hi).2.1 else 0,
      fun i => if hi : i ∈ S then (data i hi).2.2.1 else 0,
      fun i => if hi : i ∈ S then (data i hi).2.2.2 else 0,
      fun i hi => by simp only [hi, ↓reduceDIte]; exact hd i hi⟩
  let fL (i : ι) (y : ℝ) : ℝ := mL i * y + bL i
  let fR (i : ι) (y : ℝ) : ℝ := mR i * y + bR i
  -- Key ordering property: for distinct `i, j ∈ S`, if `fL i ym ≤ fL j ym` then `fR i y ≤ fL j y`
  -- for EVERY `y ∈ Ioo y₀ y₁`.
  have hsep : ∀ (i j : ι), i ∈ S → j ∈ S → i ≠ j →
      fL i ((y₀ + y₁) / 2) ≤ fL j ((y₀ + y₁) / 2) →
      ∀ y ∈ Ioo y₀ y₁, fR i y ≤ fL j y := by
    intro i j hi hj hne hle_m
    have hL_ne : ∀ y ∈ Ioo y₀ y₁, (mL i - mL j) * y + (bL i - bL j) ≠ 0 := by
      intro y hy' heq
      have hLi : fL i y < fR i y := (hdata i hi).2.2.1 y hy'
      have hLj : fL j y < fR j y := (hdata j hj).2.2.1 y hy'
      have hLeq : fL i y = fL j y := by dsimp only [fL]; linarith only [heq]
      let x := fL i y + min (fR i y - fL i y) (fR j y - fL j y) / 2
      have hmin_pos : 0 < min (fR i y - fL i y) (fR j y - fL j y) :=
        lt_min (by linarith only [hLi]) (by linarith only [hLj])
      have hm1 := min_le_left (fR i y - fL i y) (fR j y - fL j y)
      have hm2 := min_le_right (fR i y - fL i y) (fR j y - fL j y)
      have hxi : (x, y) ∈ (P.tile i).openTile :=
        ((hdata i hi).2.2.2 y hy' x).mpr (by
          dsimp only [x, fL, fR] at hmin_pos hm1 ⊢
          exact ⟨by linarith only [hmin_pos], by linarith only [hmin_pos, hm1]⟩)
      have hxj : (x, y) ∈ (P.tile j).openTile :=
        ((hdata j hj).2.2.2 y hy' x).mpr (by
          dsimp only [x, fL, fR] at hmin_pos hm2 hLeq ⊢
          exact ⟨by linarith only [hmin_pos, hLeq], by linarith only [hmin_pos, hm2, hLeq]⟩)
      exact Set.disjoint_left.mp (P.disjoint hne) hxi hxj
    have hL_lt : ∀ y ∈ Ioo y₀ y₁, fL i y < fL j y := by
      rcases affine_const_sign_of_ne_zero hy hL_ne with hpos | hneg
      · exfalso; have := hpos _ hmid; dsimp only [fL] at hle_m; linarith only [this, hle_m]
      · intro y hy'; have := hneg y hy'; dsimp only [fL]; linarith only [this]
    intro y hy'
    by_contra hgt; push Not at hgt
    have hLi : fL i y < fR i y := (hdata i hi).2.2.1 y hy'
    have hLj : fL j y < fR j y := (hdata j hj).2.2.1 y hy'
    have hLij := hL_lt y hy'
    let x := (fL j y + min (fR i y) (fR j y)) / 2
    have hx_gt : fL j y < min (fR i y) (fR j y) := lt_min hgt hLj
    have hm1 := min_le_left (fR i y) (fR j y)
    have hm2 := min_le_right (fR i y) (fR j y)
    have hxi : (x, y) ∈ (P.tile i).openTile :=
      ((hdata i hi).2.2.2 y hy' x).mpr (by
        dsimp only [x, fL, fR] at hx_gt hm1 hLij ⊢
        exact ⟨by linarith only [hx_gt, hLij], by linarith only [hx_gt, hm1]⟩)
    have hxj : (x, y) ∈ (P.tile j).openTile :=
      ((hdata j hj).2.2.2 y hy' x).mpr (by
        dsimp only [x, fL, fR] at hx_gt hm2 ⊢
        exact ⟨by linarith only [hx_gt], by linarith only [hx_gt, hm2]⟩)
    exact Set.disjoint_left.mp (P.disjoint hne) hxi hxj
  -- If `iL = iR`, `orientationDist = 0` and we are done immediately!
  by_cases heq_LR : iL = iR
  · subst heq_LR
    simp [orientationDist]
  -- Otherwise `fL iL ym < fL iR ym`.
  have hLR_lt : fL iL ((y₀ + y₁) / 2) < fL iR ((y₀ + y₁) / 2) := by
    have h1 := ((hdata iL hiL).2.2.2 _ hmid xL).mp (hL_cov _ hmid)
    have h2 := ((hdata iR hiR).2.2.2 _ hmid xR).mp (hR_cov _ hmid)
    by_contra hge; push Not at hge
    have hsep_RL := hsep iR iL hiR hiL (Ne.symm heq_LR) hge _ hmid
    dsimp only [fL, fR] at hsep_RL
    linarith only [h1.1, h2.2, hsep_RL, hx]
  -- Filter `S` to tiles lying between `iL` and `iR` (inclusive) in `xm`.
  let xm (i : ι) : ℝ := fL i ((y₀ + y₁) / 2)
  set T : Finset ι := S.filter (fun i => xm iL ≤ xm i ∧ xm i ≤ xm iR)
  have hT_sub : T ⊆ S := Finset.filter_subset _ _
  have hiL_T : iL ∈ T := Finset.mem_filter.mpr ⟨hiL, le_rfl, hLR_lt.le⟩
  have hiR_T : iR ∈ T := Finset.mem_filter.mpr ⟨hiR, hLR_lt.le, le_rfl⟩
  -- `xm` is strictly injective on `S`.
  have hxm_inj : ∀ i ∈ S, ∀ j ∈ S, i ≠ j → xm i ≠ xm j := by
    intro i hi j hj hne heq
    have hs := hsep i j hi hj hne heq.le _ hmid
    have hlt := (hdata i hi).2.2.1 _ hmid
    dsimp only [xm, fL, fR] at heq hs
    linarith only [heq, hs, hlt]
  -- Sort `T` by `xm` using `T.attach` (hidden behind `obtain` for fast elaboration).
  obtain ⟨L_list, hL_nodup, hL_mem, hL_sorted⟩ :
      ∃ L_list : List ι, L_list.Nodup ∧ (∀ i, i ∈ L_list ↔ i ∈ T) ∧
        L_list.Pairwise (fun i j => xm i ≤ xm j) := by
    let rel (u v : {i // i ∈ T}) : Prop := xm u.1 ≤ xm v.1
    have : Std.Antisymm rel := ⟨fun u v h1 h2 =>
      Subtype.ext (by
        by_contra hne
        exact hxm_inj u.1 (hT_sub u.2) v.1 (hT_sub v.2) hne (le_antisymm h1 h2))⟩
    have : IsTrans {i // i ∈ T} rel := ⟨fun _ _ _ h1 h2 => le_trans h1 h2⟩
    have : Std.Total rel := ⟨fun u v => le_total (xm u.1) (xm v.1)⟩
    refine ⟨(T.attach.sort rel).map Subtype.val,
      (T.attach.sort_nodup rel).map Subtype.val_injective, ?_, ?_⟩
    · intro i
      simp only [List.mem_map, Finset.mem_sort, Finset.mem_attach, true_and]
      exact ⟨fun ⟨u, hu⟩ => hu ▸ u.2, fun hi => ⟨⟨i, hi⟩, rfl⟩⟩
    · rw [List.pairwise_map]
      exact T.attach.pairwise_sort rel
  have hL_ne_nil : L_list ≠ [] := by
    intro hnil
    have := (hL_mem iL).mpr hiL_T
    rw [hnil] at this; exact List.not_mem_nil this
  have hlen_pos : 0 < L_list.length := List.length_pos_of_ne_nil hL_ne_nil
  have hhead_eq : L_list[0] = iL := by
    by_contra hne
    have h0_mem : L_list[0] ∈ T := (hL_mem _).mp (List.getElem_mem hlen_pos)
    have h0_le : xm L_list[0] ≤ xm iL := by
      have hiL_mem : iL ∈ L_list := (hL_mem iL).mpr hiL_T
      obtain ⟨k, hk, hkeq⟩ := List.getElem_of_mem hiL_mem
      rcases Nat.eq_zero_or_pos k with rfl | hkpos
      · exact False.elim (hne hkeq)
      · have hle := List.pairwise_iff_getElem.mp hL_sorted 0 k hlen_pos hk hkpos
        exact hle.trans_eq (congrArg xm hkeq)
    have hiL_le : xm iL ≤ xm L_list[0] := (Finset.mem_filter.mp h0_mem).2.1
    exact hxm_inj L_list[0] (hT_sub h0_mem) iL hiL hne (le_antisymm h0_le hiL_le)
  have hlast_eq : L_list[L_list.length - 1] = iR := by
    by_contra hne
    have hl_mem : L_list[L_list.length - 1] ∈ T :=
      (hL_mem _).mp (List.getElem_mem (Nat.sub_lt hlen_pos (by omega)))
    have hle_last : xm iR ≤ xm L_list[L_list.length - 1] := by
      have hiR_mem : iR ∈ L_list := (hL_mem iR).mpr hiR_T
      obtain ⟨k, hk, hkeq⟩ := List.getElem_of_mem hiR_mem
      have hkl : k < L_list.length - 1 ∨ k = L_list.length - 1 := by omega
      rcases hkl with hlt | heqk
      · have hle := List.pairwise_iff_getElem.mp hL_sorted k (L_list.length - 1) hk
          (Nat.sub_lt hlen_pos (by omega)) hlt
        exact (congrArg xm hkeq).symm.trans_le hle
      · subst heqk; exact False.elim (hne hkeq)
    have hlast_le : xm L_list[L_list.length - 1] ≤ xm iR := (Finset.mem_filter.mp hl_mem).2.2
    exact hxm_inj L_list[L_list.length - 1] (hT_sub hl_mem) iR hiR hne
      (le_antisymm hlast_le hle_last)
  let n_gaps := L_list.length - 1
  have hidx_S : ∀ k (hk : k < L_list.length), L_list[k] ∈ S :=
    fun k hk => hT_sub ((hL_mem _).mp (List.getElem_mem hk))
  have hmono : ∀ (k1 k2 : ℕ) (hk1 : k1 < L_list.length) (hk2 : k2 < L_list.length),
      k1 < k2 → ∀ y ∈ Ioo y₀ y₁, fR L_list[k1] y ≤ fL L_list[k2] y := by
    intro k1 k2 hk1 hk2 hlt
    have hne : L_list[k1]'hk1 ≠ L_list[k2]'hk2 := by
      intro heq
      have := (List.Nodup.getElem_inj_iff hL_nodup).mp heq
      omega
    have hxm_le := List.pairwise_iff_getElem.mp hL_sorted k1 k2 hk1 hk2 hlt
    exact hsep _ _ (hidx_S k1 hk1) (hidx_S k2 hk2) hne hxm_le
  have hconsec : ∀ k : Fin n_gaps,
      ∀ y ∈ Ioo y₀ y₁, fR (L_list[k.val]'(by omega)) y ≤ fL (L_list[k.val + 1]'(by omega)) y :=
    fun k => hmono k.val (k.val + 1) (by omega) (by omega) (Nat.lt_succ_self _)
  let gap (k : Fin n_gaps) : Set Point :=
    {p : Point | p.2 ∈ Ioo y₀ y₁ ∧
      fR (L_list[k.val]'(by omega)) p.2 < p.1 ∧
      p.1 < fL (L_list[k.val + 1]'(by omega)) p.2}
  have hgap_meas : ∀ k : Fin n_gaps, MeasurableSet (gap k) := by
    intro k
    let c1 : ℝ := mR (L_list[k.val]'(by omega))
    let d1 : ℝ := bR (L_list[k.val]'(by omega))
    let c2 : ℝ := mL (L_list[k.val + 1]'(by omega))
    let d2 : ℝ := bL (L_list[k.val + 1]'(by omega))
    have h1 : IsOpen {p : Point | y₀ < p.2} := isOpen_lt continuous_const continuous_snd
    have h2 : IsOpen {p : Point | p.2 < y₁} := isOpen_lt continuous_snd continuous_const
    have h3 : IsOpen {p : Point | c1 * p.2 + d1 < p.1} :=
      isOpen_lt ((continuous_const.mul continuous_snd).add continuous_const) continuous_fst
    have h4 : IsOpen {p : Point | p.1 < c2 * p.2 + d2} :=
      isOpen_lt continuous_fst ((continuous_const.mul continuous_snd).add continuous_const)
    have heq : gap k = {p : Point | y₀ < p.2} ∩ ({p : Point | p.2 < y₁} ∩
        ({p : Point | c1 * p.2 + d1 < p.1} ∩ {p : Point | p.1 < c2 * p.2 + d2})) := by
      ext p; simp only [gap, fR, fL, c1, d1, c2, d2, mem_inter_iff, mem_ofPred_eq, mem_Ioo]; tauto
    rw [heq]
    exact (h1.inter (h2.inter (h3.inter h4))).measurableSet
  have hget_eq : ∀ {i j : ℕ} (hi : i < L_list.length) (hj : j < L_list.length),
      i = j → L_list[i]'hi = L_list[j]'hj := by
    rintro i _ hi hj rfl; rfl
  have hgap_disj : Pairwise (Function.onFun Disjoint gap) := by
    intro k1 k2 hne
    rw [Function.onFun, Set.disjoint_left]
    intro p hp1 hp2
    rcases lt_or_gt_of_ne (Fin.val_ne_of_ne hne) with hlt | hlt
    · have h1 : p.1 < fL (L_list[k1.val + 1]'(by omega)) p.2 := hp1.2.2
      have h2 : fR (L_list[k2.val]'(by omega)) p.2 < p.1 := hp2.2.1
      have h3 : fL (L_list[k1.val + 1]'(by omega)) p.2 < fR (L_list[k1.val + 1]'(by omega)) p.2 :=
        (hdata _ (hidx_S (k1.val + 1) (by omega))).2.2.1 p.2 hp1.1
      rcases eq_or_lt_of_le (Nat.succ_le_of_lt hlt) with heq | hlt2
      · rw [← hget_eq (by omega) (by omega) heq] at h2
        linarith only [h1, h2, h3]
      · have h4 := hmono (k1.val + 1) k2.val (by omega) (by omega) hlt2 p.2 hp1.1
        have h5 := (hdata _ (hidx_S k2.val (by omega))).2.2.1 p.2 hp1.1
        linarith only [h1, h2, h3, h4, h5]
    · have h1 : p.1 < fL (L_list[k2.val + 1]'(by omega)) p.2 := hp2.2.2
      have h2 : fR (L_list[k1.val]'(by omega)) p.2 < p.1 := hp1.2.1
      have h3 : fL (L_list[k2.val + 1]'(by omega)) p.2 < fR (L_list[k2.val + 1]'(by omega)) p.2 :=
        (hdata _ (hidx_S (k2.val + 1) (by omega))).2.2.1 p.2 hp2.1
      rcases eq_or_lt_of_le (Nat.succ_le_of_lt hlt) with heq | hlt2
      · rw [← hget_eq (by omega) (by omega) heq] at h2
        linarith only [h1, h2, h3]
      · have h4 := hmono (k2.val + 1) k1.val (by omega) (by omega) hlt2 p.2 hp2.1
        have h5 := (hdata _ (hidx_S k1.val (by omega))).2.2.1 p.2 hp2.1
        linarith only [h1, h2, h3, h4, h5]
  have hgap_sub : ∀ k : Fin n_gaps,
      gap k ⊆ (rect a b \ ⋃ i, (P.tile i).openTile) ∩ (Icc xL xR ×ˢ Ioo y₀ y₁) := by
    intro k p ⟨hy', hpL, hpR⟩
    have hxL_lt : xL < p.1 := by
      have hL0 : xL < fR iL p.2 := (((hdata iL hiL).2.2.2 p.2 hy' xL).mp (hL_cov p.2 hy')).2
      rcases Nat.eq_zero_or_pos k.val with hk0 | hkpos
      · rw [(hget_eq (by omega) hlen_pos hk0).trans hhead_eq] at hpL
        linarith only [hL0, hpL]
      · have h0 := hmono 0 k.val hlen_pos (by omega) hkpos p.2 hy'
        rw [hhead_eq] at h0
        have hfk := (hdata _ (hidx_S k.val (by omega))).2.2.1 p.2 hy'
        linarith only [hL0, h0, hfk, hpL]
    have hxR_gt : p.1 < xR := by
      have hR0 : fL iR p.2 < xR := (((hdata iR hiR).2.2.2 p.2 hy' xR).mp (hR_cov p.2 hy')).1
      rcases eq_or_lt_of_le (show k.val + 1 ≤ L_list.length - 1 by omega) with hkeq | hklt
      · rw [(hget_eq (by omega) (by omega) hkeq).trans hlast_eq] at hpR
        linarith only [hR0, hpR]
      · have h0 := hmono (k.val + 1) (L_list.length - 1) (by omega) (by omega) hklt p.2 hy'
        rw [hlast_eq] at h0
        have hfk := (hdata _ (hidx_S (k.val + 1) (by omega))).2.2.1 p.2 hy'
        linarith only [hR0, h0, hfk, hpR]
    have hp_box : p ∈ Icc xL xR ×ˢ Ioo y₀ y₁ := ⟨⟨hxL_lt.le, hxR_gt.le⟩, hy'⟩
    refine ⟨⟨hrect hp_box, ?_⟩, hp_box⟩
    intro hmem
    obtain ⟨i, hi_open⟩ := mem_iUnion.mp hmem
    have hiS : i ∈ S := Finset.mem_filter.mpr ⟨Finset.mem_univ _, ⟨p, hi_open, hp_box⟩⟩
    have hpi := ((hdata i hiS).2.2.2 p.2 hy' p.1).mp hi_open
    have hi_T : i ∈ T := by
      refine Finset.mem_filter.mpr ⟨hiS, ?_, ?_⟩
      · by_contra hgt; push Not at hgt
        have hne_iL : i ≠ iL := fun h => by rw [h] at hgt; exact lt_irrefl _ hgt
        have hs := hsep i iL hiS hiL hne_iL hgt.le p.2 hy'
        have hL0 := (((hdata iL hiL).2.2.2 p.2 hy' xL).mp (hL_cov p.2 hy')).1
        linarith only [hs, hL0, hxL_lt, hpi.2]
      · by_contra hgt; push Not at hgt
        have hne_iR : iR ≠ i := fun h => by rw [h] at hgt; exact lt_irrefl _ hgt
        have hs := hsep iR i hiR hiS hne_iR hgt.le p.2 hy'
        have hR0 := (((hdata iR hiR).2.2.2 p.2 hy' xR).mp (hR_cov p.2 hy')).2
        linarith only [hs, hR0, hxR_gt, hpi.1]
    obtain ⟨t, ht, hteq⟩ := List.getElem_of_mem ((hL_mem i).mpr hi_T)
    have ht_cases : t ≤ k.val ∨ k.val + 1 ≤ t := by omega
    rcases ht_cases with htle | htge
    · rcases eq_or_lt_of_le htle with hteq_k | htlt
      · rw [(hget_eq (by omega) ht hteq_k.symm).trans hteq] at hpL
        linarith only [hpL, hpi.2]
      · have hs := hmono t k.val ht (by omega) htlt p.2 hy'
        rw [hteq] at hs
        have h2 := (hdata _ (hidx_S k.val (by omega))).2.2.1 p.2 hy'
        linarith only [hs, h2, hpL, hpi.2]
    · rcases eq_or_lt_of_le htge with hteq' | htgt
      · rw [(hget_eq (by omega) ht hteq').trans hteq] at hpR
        linarith only [hpR, hpi.1]
      · have hs := hmono (k.val + 1) t (by omega) ht htgt p.2 hy'
        rw [hteq] at hs
        have h2 := (hdata _ (hidx_S (k.val + 1) (by omega))).2.2.1 p.2 hy'
        linarith only [hs, h2, hpR, hpi.1]
  -- Sum the trapezoid lower bounds over all `k : Fin n_gaps` + triangle inequality!
  have htri : orientationDist (P.tile iL).angle (P.tile iR).angle ≤
      ∑ k : Fin n_gaps,
        orientationDist (P.tile (L_list[k.val]'(by omega))).angle
          (P.tile (L_list[k.val + 1]'(by omega))).angle := by
    have haux : ∀ m (hm : m < L_list.length),
        orientationDist (P.tile (L_list[0]'hlen_pos)).angle (P.tile (L_list[m]'hm)).angle ≤
        ∑ k : Fin m,
          orientationDist (P.tile (L_list[k.val]'(by omega))).angle
            (P.tile (L_list[k.val + 1]'(by omega))).angle := by
      intro m
      induction m with
      | zero => intro _; simp [orientationDist]
      | succ m ih =>
        intro hm
        rw [Fin.sum_univ_castSucc]
        simp only [Fin.val_last, Fin.val_castSucc]
        have hprev := ih (by omega)
        have htr := orientationDist_triangle (P.tile (L_list[0]'hlen_pos)).angle
          (P.tile (L_list[m]'(by omega))).angle (P.tile (L_list[m + 1]'hm)).angle
        linarith only [hprev, htr]
    have hlast := haux n_gaps (by omega)
    rw [hhead_eq, show L_list[n_gaps]'(by omega) = iR from hlast_eq] at hlast
    exact hlast
  have hsum_step : ∑ k : Fin n_gaps,
      ENNReal.ofReal ((y₁ - y₀) ^ 2 *
        orientationDist (P.tile (L_list[k.val]'(by omega))).angle
          (P.tile (L_list[k.val + 1]'(by omega))).angle / 2) ≤
      ∑ k : Fin n_gaps, volume (gap k) := by
    refine Finset.sum_le_sum fun k _ => ?_
    have hslope := orientationDist_le_abs_edge_slope_sub
      (hdata _ (hidx_S k.val (by omega))).2.1
      (hdata _ (hidx_S (k.val + 1) (by omega))).1
    have htrap := trapezoid_volume_ge hy (hconsec k)
    refine (ENNReal.ofReal_le_ofReal ?_).trans htrap
    rw [abs_sub_comm] at hslope
    gcongr
  rw [← volume_openUncovered_eq]
  calc ENNReal.ofReal ((y₁ - y₀) ^ 2 * orientationDist (P.tile iL).angle (P.tile iR).angle / 2)
      ≤ ENNReal.ofReal (∑ k : Fin n_gaps,
          (y₁ - y₀) ^ 2 * orientationDist (P.tile (L_list[k.val]'(by omega))).angle
            (P.tile (L_list[k.val + 1]'(by omega))).angle / 2) := by
        apply ENNReal.ofReal_le_ofReal
        rw [← Finset.sum_div, ← Finset.mul_sum]
        gcongr
    _ = ∑ k : Fin n_gaps, ENNReal.ofReal ((y₁ - y₀) ^ 2 *
          orientationDist (P.tile (L_list[k.val]'(by omega))).angle
            (P.tile (L_list[k.val + 1]'(by omega))).angle / 2) :=
        ENNReal.ofReal_sum_of_nonneg fun k _ => by
          have : 0 ≤ orientationDist (P.tile (L_list[k.val]'(by omega))).angle
              (P.tile (L_list[k.val + 1]'(by omega))).angle := by
            unfold orientationDist; positivity
          positivity
    _ ≤ ∑ k : Fin n_gaps, volume (gap k) := hsum_step
    _ = volume (⋃ k : Fin n_gaps, gap k) := by rw [measure_iUnion hgap_disj hgap_meas, tsum_fintype]
    _ ≤ volume ((rect a b \ ⋃ i, (P.tile i).openTile) ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)) :=
        measure_mono (iUnion_subset hgap_sub)

/-! ## Section 3: Vertex partition + Cauchy–Schwarz explicit strip & wall lemmas -/

/-- Area-packing bound: any finset of tiles in `P` meeting `[x₀, x₁] × (y₀, y₁)` has cardinality
at most `(x₁ - x₀ + 2√2) * (y₁ - y₀ + 2√2)`. -/
private lemma card_tiles_meeting_box_le {ι : Type*} {a b : ℝ} (P : Packing ι a b)
    {x₀ x₁ y₀ y₁ : ℝ} (hx : x₀ ≤ x₁) (hy : y₀ ≤ y₁)
    (S : Finset ι)
    (hS : ∀ i ∈ S, ((P.tile i).openTile ∩ (Icc x₀ x₁ ×ˢ Ioo y₀ y₁)).Nonempty) :
    (S.card : ℝ) ≤
      (x₁ - x₀ + 2 * Real.sqrt 2) * (y₁ - y₀ + 2 * Real.sqrt 2) := by
  set B : Set Point := Icc (x₀ - Real.sqrt 2) (x₁ + Real.sqrt 2) ×ˢ
    Icc (y₀ - Real.sqrt 2) (y₁ + Real.sqrt 2)
  have hsub : ∀ i ∈ S, (P.tile i).openTile ⊆ B := by
    intro i hi p hp
    obtain ⟨q, hq_tile, hq_box⟩ := hS i hi
    have hp_c := closedTile_abs_sub_le (P.tile i) ((P.tile i).openTile_subset_closedTile hp)
    have hq_c := closedTile_abs_sub_le (P.tile i) ((P.tile i).openTile_subset_closedTile hq_tile)
    have hs2 : 1 / Real.sqrt 2 + 1 / Real.sqrt 2 = Real.sqrt 2 := by
      have hpos : (0 : ℝ) < Real.sqrt 2 := by positivity
      field_simp [hpos.ne']
      linarith [Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
    have hpx : |p.1 - q.1| ≤ Real.sqrt 2 := by
      calc |p.1 - q.1| = |(p.1 - (P.tile i).center.1) - (q.1 - (P.tile i).center.1)| := by ring_nf
        _ ≤ |p.1 - (P.tile i).center.1| + |q.1 - (P.tile i).center.1| := abs_sub _ _
        _ ≤ 1 / Real.sqrt 2 + 1 / Real.sqrt 2 := add_le_add hp_c.1 hq_c.1
        _ = Real.sqrt 2 := hs2
    have hpy : |p.2 - q.2| ≤ Real.sqrt 2 := by
      calc |p.2 - q.2| = |(p.2 - (P.tile i).center.2) - (q.2 - (P.tile i).center.2)| := by ring_nf
        _ ≤ |p.2 - (P.tile i).center.2| + |q.2 - (P.tile i).center.2| := abs_sub _ _
        _ ≤ 1 / Real.sqrt 2 + 1 / Real.sqrt 2 := add_le_add hp_c.2 hq_c.2
        _ = Real.sqrt 2 := hs2
    rcases abs_le.mp hpx with ⟨hpx1, hpx2⟩
    rcases abs_le.mp hpy with ⟨hpy1, hpy2⟩
    exact ⟨⟨by linarith [hq_box.1.1], by linarith [hq_box.1.2]⟩,
           ⟨by linarith [hq_box.2.1], by linarith [hq_box.2.2]⟩⟩
  have hdx : 0 ≤ x₁ - x₀ + 2 * Real.sqrt 2 := by linarith [Real.sqrt_nonneg 2]
  have hdy : 0 ≤ y₁ - y₀ + 2 * Real.sqrt 2 := by linarith [Real.sqrt_nonneg 2]
  have hvol_B : volume B =
      ENNReal.ofReal ((x₁ - x₀ + 2 * Real.sqrt 2) * (y₁ - y₀ + 2 * Real.sqrt 2)) := by
    rw [Measure.volume_eq_prod, Measure.prod_prod, Real.volume_Icc, Real.volume_Icc,
      ← ENNReal.ofReal_mul (by linarith)]
    congr 1; ring
  have hsum : (S.card : ℝ≥0∞) = volume (⋃ i ∈ S, (P.tile i).openTile) := by
    rw [measure_biUnion_finset (fun i _ j _ hne => P.disjoint hne)
      (fun i _ => (P.tile i).isOpen_openTile.measurableSet)]
    simp [(UnitSquare.volume_openTile _)]
  have hle_enn : ENNReal.ofReal (S.card : ℝ) ≤
      ENNReal.ofReal ((x₁ - x₀ + 2 * Real.sqrt 2) * (y₁ - y₀ + 2 * Real.sqrt 2)) := by
    rw [ENNReal.ofReal_natCast, hsum, ← hvol_B]
    exact measure_mono (iUnion₂_subset hsub)
  exact (ENNReal.ofReal_le_ofReal_iff (mul_nonneg hdx hdy)).mp hle_enn

/-- **Explicit horizontal strip lemma (tile-to-tile, zero compactness):**
If `xL ≤ xR`, `y₀ < y₁` with `y₁ - y₀ ≤ 1 / 2`, `[xL, xR] × (y₀, y₁) ⊆ rect a b`, tile `iL`
covers `{xL} × (y₀, y₁)`, tile `iR` covers `{xR} × (y₀, y₁)`, and `N : ℕ` bounds the meeting tile
count via `(xR - xL + 2√2) * (y₁ - y₀ + 2√2) < N + 1`, then
```
  orientationDist (P.tile iL).angle (P.tile iR).angle ≤
    (2 * (2 * N + 1) / (y₁ - y₀) ^ 2) * volume.real (P.uncovered ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)).
``` -/
private lemma strip_tile_to_tile_le {ι : Type*} [Finite ι] {a b : ℝ} (P : Packing ι a b)
    {xL xR y₀ y₁ : ℝ} (hx : xL ≤ xR) (hy : y₀ < y₁) (hlen : y₁ - y₀ ≤ 1 / 2)
    (hrect : Icc xL xR ×ˢ Ioo y₀ y₁ ⊆ rect a b)
    {iL iR : ι}
    (hL_cov : ∀ y ∈ Ioo y₀ y₁, (xL, y) ∈ (P.tile iL).openTile)
    (hR_cov : ∀ y ∈ Ioo y₀ y₁, (xR, y) ∈ (P.tile iR).openTile)
    {N : ℕ} (hN : (xR - xL + 2 * Real.sqrt 2) * (y₁ - y₀ + 2 * Real.sqrt 2) < (N : ℝ) + 1) :
    orientationDist (P.tile iL).angle (P.tile iR).angle ≤
      (2 * (2 * (N : ℝ) + 1) / (y₁ - y₀) ^ 2) *
        volume.real (P.uncovered ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)) := by
  classical
  have : Fintype ι := Fintype.ofFinite ι
  set S : Finset ι :=
    Finset.univ.filter (fun i => ((P.tile i).openTile ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)).Nonempty)
  have hS_card : S.card ≤ N := by
    have h1 := card_tiles_meeting_box_le P hx hy.le S (fun i hi => (Finset.mem_filter.mp hi).2)
    have h2 : (S.card : ℝ) < (N : ℝ) + 1 := h1.trans_lt hN
    exact Nat.lt_succ_iff.mp (by exact_mod_cast h2)
  -- Collect all corner `y`-coordinates of tiles in `S` falling strictly inside `(y₀, y₁)`.
  set V : Finset ℝ := S.biUnion (fun i => tileVertexYs (P.tile i) y₀ y₁)
  have hV_card : V.card ≤ 2 * N := by
    calc V.card ≤ ∑ i ∈ S, (tileVertexYs (P.tile i) y₀ y₁).card := Finset.card_biUnion_le
      _ ≤ ∑ _i ∈ S, 2 := Finset.sum_le_sum fun i _ => card_tileVertexYs_le_two (P.tile i) hlen
      _ = S.card * 2 := by simp
      _ ≤ 2 * N := by omega
  have hV_sub : ∀ v ∈ V, v ∈ Ioo y₀ y₁ := by
    intro v hv
    obtain ⟨i, _, hvi⟩ := Finset.mem_biUnion.mp hv
    exact (Finset.mem_filter.mp hvi).2
  -- Sort `insert y₀ (insert y₁ V)` into a strictly increasing list `pts` of length `V.card + 2`.
  set Pset : Finset ℝ := insert y₀ (insert y₁ V)
  have hy₀_notV : y₀ ∉ V := fun h => (lt_irrefl y₀) (hV_sub y₀ h).1
  have hy₁_notV : y₁ ∉ V := fun h => (lt_irrefl y₁) (hV_sub y₁ h).2
  have hPset_card : Pset.card = V.card + 2 := by
    rw [Finset.card_insert_of_notMem (by simp [hy.ne, hy₀_notV]),
      Finset.card_insert_of_notMem hy₁_notV]
  let pts : List ℝ := Pset.sort (· ≤ ·)
  have hpts_len : pts.length = V.card + 2 := by rw [Finset.length_sort, hPset_card]
  have hpts_nodup : pts.Nodup := Pset.sort_nodup _
  have hpts_sorted : pts.Pairwise (· ≤ ·) := Pset.pairwise_sort _
  have hpts_get_lt : ∀ (k1 k2 : ℕ) (hk1 : k1 < pts.length) (hk2 : k2 < pts.length),
      k1 < k2 → pts[k1] < pts[k2] := by
    intro k1 k2 hk1 hk2 hlt
    have hle := List.pairwise_iff_getElem.mp hpts_sorted k1 k2 hk1 hk2 hlt
    have hne : pts[k1]'hk1 ≠ pts[k2]'hk2 := by
      intro heq
      have := (List.Nodup.getElem_inj_iff hpts_nodup).mp heq
      omega
    exact lt_of_le_of_ne hle hne
  have hpts_mem : ∀ x, x ∈ pts ↔ x ∈ Pset := fun x => Pset.mem_sort _
  have hpts_bounds : ∀ x ∈ Pset, y₀ ≤ x ∧ x ≤ y₁ := by
    intro x hx
    rcases Finset.mem_insert.mp hx with rfl | hx1
    · exact ⟨le_rfl, hy.le⟩
    · rcases Finset.mem_insert.mp hx1 with rfl | hx2
      · exact ⟨hy.le, le_rfl⟩
      · exact ⟨(hV_sub x hx2).1.le, (hV_sub x hx2).2.le⟩
  have hpts_zero : pts[0]'(by omega) = y₀ := by
    apply le_antisymm
    · obtain ⟨k, hk, hkeq⟩ := List.getElem_of_mem ((hpts_mem y₀).mpr (Finset.mem_insert_self _ _))
      rcases Nat.eq_zero_or_pos k with rfl | hkpos
      · exact hkeq.le
      · exact (hpts_get_lt 0 k (by omega) hk hkpos).le.trans hkeq.le
    · exact (hpts_bounds _ ((hpts_mem _).mp (List.getElem_mem (by omega)))).1
  have hpts_last : pts[V.card + 1]'(by omega) = y₁ := by
    apply le_antisymm
    · exact (hpts_bounds _ ((hpts_mem _).mp (List.getElem_mem (by omega)))).2
    · obtain ⟨k, hk, hkeq⟩ := List.getElem_of_mem ((hpts_mem y₁).mpr
        (Finset.mem_insert_of_mem (Finset.mem_insert_self _ _)))
      have hkl : k < V.card + 1 ∨ k = V.card + 1 := by omega
      rcases hkl with hlt | heqk
      · exact hkeq.symm.le.trans (hpts_get_lt k (V.card + 1) hk (by omega) hlt).le
      · subst heqk; exact hkeq.symm.le
  -- Define the `r = V.card + 1` consecutive open sub-intervals `J k = Ioo pts[k] pts[k+1]`.
  let r : ℕ := V.card + 1
  let δ (k : Fin r) : ℝ := pts[k.val + 1]'(by omega) - pts[k.val]'(by omega)
  have hδ_pos : ∀ k : Fin r, 0 < δ k :=
    fun k => sub_pos.mpr (hpts_get_lt k.val (k.val + 1) (by omega) (by omega) (Nat.lt_succ_self _))
  -- Telescoping sum `∑ k : Fin r, δ k = y₁ - y₀`.
  have hsum_δ : ∑ k : Fin r, δ k = y₁ - y₀ := by
    have haux : ∀ m (hm : m ≤ r),
        ∑ k ∈ Finset.range m,
          (if hk : k + 1 < pts.length then pts[k + 1]'hk - pts[k]'(by omega) else 0) =
        pts[m]'(by omega) - pts[0]'(by omega) := by
      intro m
      induction m with
      | zero => intro _; simp
      | succ m ih =>
        intro hm
        have hlt : m + 1 < pts.length := by omega
        rw [Finset.sum_range_succ, ih (by omega)]
        simp only [hlt, ↓reduceDIte]
        ring
    have h := haux r le_rfl
    rw [hpts_last, hpts_zero] at h
    rw [← h, ← Fin.sum_univ_eq_sum_range]
    refine Finset.sum_congr rfl fun k _ => ?_
    have hlt : k.val + 1 < pts.length := by omega
    simp only [δ, hlt, ↓reduceDIte]
  -- Each sub-interval `Ioo pts[k] pts[k+1]` is contained in `Ioo y₀ y₁` and avoids `V`!
  have hJ_sub : ∀ k : Fin r,
      Ioo (pts[k.val]'(by omega)) (pts[k.val + 1]'(by omega)) ⊆ Ioo y₀ y₁ := by
    intro k y hy'
    have h1 : y₀ ≤ pts[k.val]'(by omega) :=
      (hpts_bounds _ ((hpts_mem _).mp (List.getElem_mem (by omega)))).1
    have h2 : pts[k.val + 1]'(by omega) ≤ y₁ :=
      (hpts_bounds _ ((hpts_mem _).mp (List.getElem_mem (by omega)))).2
    exact ⟨h1.trans_lt hy'.1, hy'.2.trans_le h2⟩
  have hJ_noV : ∀ k : Fin r, ∀ v ∈ V,
      v ∉ Ioo (pts[k.val]'(by omega)) (pts[k.val + 1]'(by omega)) := by
    intro k v hv hv_mem
    have hv_pts : v ∈ pts :=
      (hpts_mem v).mpr (Finset.mem_insert_of_mem (Finset.mem_insert_of_mem hv))
    obtain ⟨t, ht, rfl⟩ := List.getElem_of_mem hv_pts
    have hcases : t ≤ k.val ∨ k.val + 1 ≤ t := by omega
    rcases hcases with hle | hge
    · rcases eq_or_lt_of_le hle with rfl | hlt
      · exact lt_irrefl _ hv_mem.1
      · exact (hpts_get_lt t k.val ht (by omega) hlt).not_gt hv_mem.1
    · rcases eq_or_lt_of_le hge with heq | hgt
      · simp [heq] at hv_mem
      · exact (hpts_get_lt (k.val + 1) t (by omega) ht hgt).not_gt hv_mem.2
  -- Sub-strips `B k := P.uncovered ∩ (Icc xL xR ×ˢ Ioo pts[k] pts[k+1])` are pairwise disjoint!
  let B (k : Fin r) : Set Point :=
    P.uncovered ∩ (Icc xL xR ×ˢ Ioo (pts[k.val]'(by omega)) (pts[k.val + 1]'(by omega)))
  have hB_meas : ∀ k : Fin r, MeasurableSet (B k) := by
    intro k
    have hU_meas : MeasurableSet P.uncovered :=
      (measurableSet_Icc.prod measurableSet_Icc).diff
        (MeasurableSet.iUnion fun i => (P.tile i).isClosed_closedTile.measurableSet)
    exact hU_meas.inter (measurableSet_Icc.prod measurableSet_Ioo)
  have hB_disj : Pairwise (Function.onFun Disjoint B) := by
    intro k1 k2 hne
    rw [Function.onFun, Set.disjoint_left]
    intro p hp1 hp2
    rcases lt_or_gt_of_ne (Fin.val_ne_of_ne hne) with hlt | hlt
    · have h1 : p.2 < pts[k1.val + 1]'(by omega) := hp1.2.2.2
      have h2 : pts[k2.val]'(by omega) < p.2 := hp2.2.2.1
      rcases eq_or_lt_of_le (Nat.succ_le_of_lt hlt) with heq | hlt2
      · have h1' : p.2 < pts[k2.val]'(by omega) := by convert h1 using 2; exact heq.symm
        linarith
      · have h3 := hpts_get_lt (k1.val + 1) k2.val (by omega) (by omega) hlt2
        linarith
    · have h1 : p.2 < pts[k2.val + 1]'(by omega) := hp2.2.2.2
      have h2 : pts[k1.val]'(by omega) < p.2 := hp1.2.2.1
      rcases eq_or_lt_of_le (Nat.succ_le_of_lt hlt) with heq | hlt2
      · have h1' : p.2 < pts[k1.val]'(by omega) := by convert h1 using 2; exact heq.symm
        linarith
      · have h3 := hpts_get_lt (k2.val + 1) k1.val (by omega) (by omega) hlt2
        linarith
  have hB_sub : ∀ k : Fin r, B k ⊆ P.uncovered ∩ (Icc xL xR ×ˢ Ioo y₀ y₁) :=
    fun k => inter_subset_inter_right _ (prod_mono Subset.rfl (hJ_sub k))
  -- Apply `substrip_tile_to_tile_le` to every `k : Fin r`!
  have hstep : ∀ k : Fin r,
      ENNReal.ofReal (δ k ^ 2 * orientationDist (P.tile iL).angle (P.tile iR).angle / 2) ≤
        volume (B k) := by
    intro k
    refine substrip_tile_to_tile_le P hx
      (hpts_get_lt k.val (k.val + 1) (by omega) (by omega) (Nat.lt_succ_self _))
      ((prod_mono Subset.rfl (hJ_sub k)).trans hrect)
      (fun y hy' => hL_cov y (hJ_sub k hy'))
      (fun y hy' => hR_cov y (hJ_sub k hy')) ?_
    intro i hi_ne s hs_mem
    have hiS : i ∈ S := Finset.mem_filter.mpr
      ⟨Finset.mem_univ _, hi_ne.mono (inter_subset_inter_right _ (prod_mono Subset.rfl (hJ_sub k)))⟩
    have hv_in : cornerY (P.tile i) s ∈ V := by
      refine Finset.mem_biUnion.mpr ⟨i, hiS, Finset.mem_filter.mpr ?_⟩
      exact ⟨Finset.mem_image.mpr ⟨s, Finset.mem_univ _, rfl⟩, hJ_sub k hs_mem⟩
    exact hJ_noV k _ hv_in hs_mem
  -- Sum over `k : Fin r` and apply Cauchy–Schwarz!
  have hcs : (y₁ - y₀) ^ 2 ≤ (r : ℝ) * ∑ k : Fin r, δ k ^ 2 := by
    rw [← hsum_δ]
    have hnn : (0 : ℝ) ≤ ∑ i : Fin r, ∑ j : Fin r, (δ i - δ j) ^ 2 :=
      Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _
    have hexp : ∑ i : Fin r, ∑ j : Fin r, (δ i - δ j) ^ 2 =
        2 * ((r : ℝ) * ∑ i : Fin r, δ i ^ 2 - (∑ i : Fin r, δ i) ^ 2) := by
      have h1 : ∀ i : Fin r, ∑ j : Fin r, (δ i - δ j) ^ 2 =
          (r : ℝ) * δ i ^ 2 - 2 * δ i * (∑ j : Fin r, δ j) + ∑ j : Fin r, δ j ^ 2 := by
        intro i
        calc ∑ j : Fin r, (δ i - δ j) ^ 2
            = ∑ j : Fin r, (δ i ^ 2 - 2 * δ i * δ j + δ j ^ 2) :=
              Finset.sum_congr rfl fun j _ => by ring
          _ = (∑ _j : Fin r, δ i ^ 2) - (∑ j : Fin r, 2 * δ i * δ j) + ∑ j : Fin r, δ j ^ 2 := by
              rw [Finset.sum_add_distrib, Finset.sum_sub_distrib]
          _ = (r : ℝ) * δ i ^ 2 - 2 * δ i * (∑ j : Fin r, δ j) + ∑ j : Fin r, δ j ^ 2 := by
              rw [Finset.sum_const, Finset.card_fin, nsmul_eq_mul, ← Finset.mul_sum]
      simp_rw [h1]
      rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
        ← Finset.sum_mul, Finset.sum_const, Finset.card_fin, nsmul_eq_mul]
      have h2 : ∑ i : Fin r, 2 * δ i = 2 * ∑ i : Fin r, δ i := (Finset.mul_sum ..).symm
      rw [h2]; ring
    linarith
  have hvol_fin : volume (P.uncovered ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)) ≠ ⊤ := by
    have hha : 0 ≤ a := by
      have := tile_center_bounds P iL; linarith
    refine ne_top_of_le_ne_top ?_ (measure_mono (inter_subset_left.trans sdiff_subset))
    rw [Packing.volume_rect hha]; exact ENNReal.ofReal_ne_top
  have hod_nn : 0 ≤ orientationDist (P.tile iL).angle (P.tile iR).angle := by
    unfold orientationDist; positivity
  have hsum_enn :
      ENNReal.ofReal ((∑ k : Fin r, δ k ^ 2) *
        orientationDist (P.tile iL).angle (P.tile iR).angle / 2) ≤
      volume (P.uncovered ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)) := by
    calc ENNReal.ofReal ((∑ k : Fin r, δ k ^ 2) *
            orientationDist (P.tile iL).angle (P.tile iR).angle / 2)
        = ENNReal.ofReal (∑ k : Fin r,
            δ k ^ 2 * orientationDist (P.tile iL).angle (P.tile iR).angle / 2) := by
          congr 1; rw [← Finset.sum_div, ← Finset.sum_mul]
      _ = ∑ k : Fin r, ENNReal.ofReal (δ k ^ 2 *
            orientationDist (P.tile iL).angle (P.tile iR).angle / 2) :=
          ENNReal.ofReal_sum_of_nonneg fun k _ => by positivity
      _ ≤ ∑ k : Fin r, volume (B k) := Finset.sum_le_sum fun k _ => hstep k
      _ = volume (⋃ k : Fin r, B k) := by rw [measure_iUnion hB_disj hB_meas, tsum_fintype]
      _ ≤ volume (P.uncovered ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)) := measure_mono (iUnion_subset hB_sub)
  have hsum_real : (∑ k : Fin r, δ k ^ 2) *
      orientationDist (P.tile iL).angle (P.tile iR).angle / 2 ≤
      volume.real (P.uncovered ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)) := by
    rw [Measure.real, ← ENNReal.ofReal_le_ofReal_iff ENNReal.toReal_nonneg,
      ENNReal.ofReal_toReal hvol_fin]
    exact hsum_enn
  have hr_le : (r : ℝ) ≤ 2 * (N : ℝ) + 1 := by
    have : r ≤ 2 * N + 1 := by omega
    exact_mod_cast this
  have hden_pos : 0 < (y₁ - y₀) ^ 2 := by positivity
  have hr_pos : (0 : ℝ) < r := by positivity
  have h1 : (y₁ - y₀) ^ 2 / (2 * (r : ℝ)) * orientationDist (P.tile iL).angle (P.tile iR).angle ≤
      volume.real (P.uncovered ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)) := by
    have hcs' : (y₁ - y₀) ^ 2 / (r : ℝ) ≤ ∑ k : Fin r, δ k ^ 2 :=
      (div_le_iff₀ hr_pos).mpr (by linarith)
    calc (y₁ - y₀) ^ 2 / (2 * (r : ℝ)) * orientationDist (P.tile iL).angle (P.tile iR).angle
        = ((y₁ - y₀) ^ 2 / (r : ℝ)) *
            orientationDist (P.tile iL).angle (P.tile iR).angle / 2 := by ring
      _ ≤ (∑ k : Fin r, δ k ^ 2) *
            orientationDist (P.tile iL).angle (P.tile iR).angle / 2 := by gcongr
      _ ≤ volume.real (P.uncovered ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)) := hsum_real
  have h2 : orientationDist (P.tile iL).angle (P.tile iR).angle ≤
      (2 * (r : ℝ) / (y₁ - y₀) ^ 2) * volume.real (P.uncovered ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)) := by
    have hfac : 0 < (y₁ - y₀) ^ 2 / (2 * (r : ℝ)) := by positivity
    have := (le_div_iff₀' hfac).mpr h1
    calc orientationDist (P.tile iL).angle (P.tile iR).angle
        ≤ volume.real (P.uncovered ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)) /
            ((y₁ - y₀) ^ 2 / (2 * (r : ℝ))) := this
      _ = (2 * (r : ℝ) / (y₁ - y₀) ^ 2) *
            volume.real (P.uncovered ∩ (Icc xL xR ×ˢ Ioo y₀ y₁)) := by
          field_simp [hden_pos.ne', hr_pos.ne']
  exact h2.trans (mul_le_mul_of_nonneg_right
    (div_le_div_of_nonneg_right (by linarith) hden_pos.le) ENNReal.toReal_nonneg)

/-- **Explicit horizontal right-wall strip lemma (via 1-tile axis-parallel wall extension):**
For any tile `iM` in `P : Packing ι a b` with `a - (P.tile iM).center.1 ≤ Lw` and
`(Lw + 1/2 + 2√2) * (1/2 + 2√2) < Nw + 1`,
```
  (P.tile iM).inclination ≤
    8 * (2 * Nw + 1) * volume.real (P.uncovered ∩ (Icc x_M a ×ˢ Ioo (y_M - 1/4) (y_M + 1/4))).
``` -/
private lemma strip_tile_to_wall_le {ι : Type*} [Finite ι] {a b : ℝ} (P : Packing ι a b)
    (iM : ι) {Lw : ℝ} (hLw : a - (P.tile iM).center.1 ≤ Lw)
    {Nw : ℕ} (hNw : (Lw + 1 / 2 + 2 * Real.sqrt 2) * (1 / 2 + 2 * Real.sqrt 2) < (Nw : ℝ) + 1) :
    (P.tile iM).inclination ≤
      (8 * (2 * (Nw : ℝ) + 1)) *
        volume.real (P.uncovered ∩
          (Icc (P.tile iM).center.1 a ×ˢ
            Ioo ((P.tile iM).center.2 - 1 / 4) ((P.tile iM).center.2 + 1 / 4))) := by
  set xM := (P.tile iM).center.1
  set yM := (P.tile iM).center.2
  have hcb := tile_center_bounds P iM
  have ha0 : 0 ≤ a := by linarith [hcb.1, hcb.2.1]
  have hb0 : 0 ≤ b := by linarith [hcb.2.2.1, hcb.2.2.2]
  -- Add one axis-parallel wall tile centered at `(a + 1/2, yM)`.
  let qW : UnitSquare := ⟨(a + 1 / 2, yM), 0⟩
  have hqW_closed : qW.closedTile = Icc a (a + 1) ×ˢ Icc (yM - 1 / 2) (yM + 1 / 2) := by
    ext ⟨x, y⟩
    simp only [qW, UnitSquare.closedTile, UnitSquare.coord, mem_preimage, mem_prod, mem_Icc,
      Real.cos_zero, Real.sin_zero, mul_one, mul_zero, add_zero, zero_add]
    exact ⟨fun ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩ => ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩,
           fun ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩ => ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩⟩
  have hqW_open : qW.openTile = Ioo a (a + 1) ×ˢ Ioo (yM - 1 / 2) (yM + 1 / 2) := by
    ext ⟨x, y⟩
    simp only [qW, UnitSquare.openTile, UnitSquare.coord, mem_preimage, mem_prod, mem_Ioo,
      Real.cos_zero, Real.sin_zero, mul_one, mul_zero, add_zero, zero_add]
    exact ⟨fun ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩ => ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩,
           fun ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩ => ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩⟩
  let P' : Packing (Option ι) (a + 1) b :=
    { tile := Option.elim' qW P.tile
      contained := by
        intro o p hp
        cases o with
        | none =>
          change p ∈ qW.closedTile at hp
          rw [hqW_closed] at hp
          exact ⟨⟨by linarith [hp.1.1], hp.1.2⟩,
            ⟨by linarith [hp.2.1, hcb.2.2.1], by linarith [hp.2.2, hcb.2.2.2]⟩⟩
        | some i =>
          have h := P.contained i hp
          exact ⟨⟨h.1.1, by linarith [h.1.2]⟩, h.2⟩
      disjoint := by
        intro o1 o2 hne
        cases o1 with
        | none =>
          cases o2 with
          | none => exact False.elim (hne rfl)
          | some j =>
            rw [Set.disjoint_left]
            intro p hp1 hp2
            change p ∈ qW.openTile at hp1
            rw [hqW_open] at hp1
            have h2 := P.contained j ((P.tile j).openTile_subset_closedTile hp2)
            linarith [hp1.1.1, h2.1.2]
        | some i =>
          cases o2 with
          | none =>
            rw [Set.disjoint_left]
            intro p hp1 hp2
            change p ∈ qW.openTile at hp2
            rw [hqW_open] at hp2
            have h1 := P.contained i ((P.tile i).openTile_subset_closedTile hp1)
            linarith [hp2.1.1, h1.1.2]
          | some j =>
            exact P.disjoint (fun h => hne (congrArg some h)) }
  have hstep := strip_tile_to_tile_le P'
    (xL := xM) (xR := a + 1 / 2) (y₀ := yM - 1 / 4) (y₁ := yM + 1 / 4)
    (by linarith [hcb.2.1]) (by linarith) (by linarith)
    (fun p hp => ⟨⟨by linarith [hp.1.1, hcb.1], by linarith [hp.1.2]⟩,
      ⟨by linarith [hp.2.1, hcb.2.2.1], by linarith [hp.2.2, hcb.2.2.2]⟩⟩)
    (iL := some iM) (iR := none)
    (fun y hy' => mem_openTile_vertical_cross (P.tile iM)
      (abs_lt.mpr ⟨by linarith [hy'.1], by linarith [hy'.2]⟩))
    (fun y hy' => by
      change (a + 1 / 2, y) ∈ qW.openTile
      rw [hqW_open]
      exact ⟨⟨by linarith, by linarith⟩, ⟨by linarith [hy'.1], by linarith [hy'.2]⟩⟩)
    (N := Nw) (by
      have h1 : a + 1 / 2 - xM + 2 * Real.sqrt 2 ≤ Lw + 1 / 2 + 2 * Real.sqrt 2 := by
        dsimp only [xM]; linarith
      have h2 : yM + 1 / 4 - (yM - 1 / 4) + 2 * Real.sqrt 2 = 1 / 2 + 2 * Real.sqrt 2 := by ring
      rw [h2]
      exact (mul_le_mul_of_nonneg_right h1 (by positivity)).trans_lt hNw)
  -- `P'.uncovered ∩ ([xM, a + 1/2] × (yM - 1/4, yM + 1/4))`
  -- `⊆ P.uncovered ∩ ([xM, a] × (yM - 1/4, yM + 1/4))`.
  have hsub : P'.uncovered ∩ (Icc xM (a + 1 / 2) ×ˢ Ioo (yM - 1 / 4) (yM + 1 / 4)) ⊆
      P.uncovered ∩ (Icc xM a ×ˢ Ioo (yM - 1 / 4) (yM + 1 / 4)) := by
    intro p ⟨⟨hp_rect, hp_not⟩, hp_box⟩
    have hp_le_a : p.1 ≤ a := by
      by_contra hgt; push Not at hgt
      apply hp_not
      refine mem_iUnion.mpr ⟨none, ?_⟩
      change p ∈ qW.closedTile
      rw [hqW_closed]
      exact ⟨⟨hgt.le, by linarith [hp_box.1.2]⟩,
        ⟨by linarith [hp_box.2.1], by linarith [hp_box.2.2]⟩⟩
    refine ⟨⟨⟨⟨hp_rect.1.1, hp_le_a⟩, hp_rect.2⟩, ?_⟩, ⟨⟨hp_box.1.1, hp_le_a⟩, hp_box.2⟩⟩
    intro hcov
    obtain ⟨i, hi⟩ := mem_iUnion.mp hcov
    exact hp_not (mem_iUnion.mpr ⟨some i, hi⟩)
  have hvol_le :
      volume.real (P'.uncovered ∩ (Icc xM (a + 1 / 2) ×ˢ Ioo (yM - 1 / 4) (yM + 1 / 4))) ≤
      volume.real (P.uncovered ∩ (Icc xM a ×ˢ Ioo (yM - 1 / 4) (yM + 1 / 4))) := by
    have hfin : volume (P.uncovered ∩ (Icc xM a ×ˢ Ioo (yM - 1 / 4) (yM + 1 / 4))) ≠ ⊤ := by
      refine ne_top_of_le_ne_top ?_ (measure_mono (inter_subset_left.trans sdiff_subset))
      rw [Packing.volume_rect ha0]; exact ENNReal.ofReal_ne_top
    exact measureReal_mono hsub hfin
  have heq_inc :
      orientationDist (P'.tile (some iM)).angle (P'.tile none).angle = (P.tile iM).inclination := by
    exact ((P.tile iM).inclination_eq_orientationDist).symm
  rw [heq_inc] at hstep
  have hconst :
      2 * (2 * (Nw : ℝ) + 1) / (yM + 1 / 4 - (yM - 1 / 4)) ^ 2 = 8 * (2 * (Nw : ℝ) + 1) := by
    ring
  rw [hconst] at hstep
  exact hstep.trans (mul_le_mul_of_nonneg_left hvol_le (by positivity))

/-! ## Section 4: Packing transpose, L-bridge, and horizontal slab bound -/

/-- Swap `x` and `y` coordinates of a `UnitSquare` (sending `angle ↦ -angle`). -/
private def swapTile (q : UnitSquare) : UnitSquare := ⟨(q.center.2, q.center.1), -q.angle⟩

private lemma swapTile_coord (q : UnitSquare) (p : Point) :
    (swapTile q).coord p.swap = (q.coord p).swap := by
  ext <;> simp only [swapTile, UnitSquare.coord, Prod.swap, Real.cos_neg, Real.sin_neg] <;> ring

private lemma mem_swapTile_openTile (q : UnitSquare) (p : Point) :
    p.swap ∈ (swapTile q).openTile ↔ p ∈ q.openTile := by
  simp only [UnitSquare.openTile, mem_preimage, swapTile_coord, mem_prod, Prod.fst_swap,
    Prod.snd_swap, and_comm]

private lemma mem_swapTile_closedTile (q : UnitSquare) (p : Point) :
    p.swap ∈ (swapTile q).closedTile ↔ p ∈ q.closedTile := by
  simp only [UnitSquare.closedTile, mem_preimage, swapTile_coord, mem_prod, Prod.fst_swap,
    Prod.snd_swap, and_comm]

private lemma swapTile_inclination (q : UnitSquare) : (swapTile q).inclination = q.inclination := by
  rw [UnitSquare.inclination_eq_orientationDist, UnitSquare.inclination_eq_orientationDist]
  simpa [swapTile, orientationDist_neg_neg] using orientationDist_neg_neg q.angle 0

/-- Transpose a packing in `[0, a] × [0, b]` to a packing in `[0, b] × [0, a]`. -/
private def swapPacking {ι : Type*} {a b : ℝ} (P : Packing ι a b) : Packing ι b a where
  tile i := swapTile (P.tile i)
  contained i p hp := by
    have hp' : p.swap ∈ (P.tile i).closedTile := by
      rw [← mem_swapTile_closedTile]; simpa using hp
    have h := P.contained i hp'
    exact ⟨h.2, h.1⟩
  disjoint i j hne := Set.disjoint_left.mpr fun p hp1 hp2 => by
    have h1 : p.swap ∈ (P.tile i).openTile := by
      rw [← mem_swapTile_openTile]; simpa using hp1
    have h2 : p.swap ∈ (P.tile j).openTile := by
      rw [← mem_swapTile_openTile]; simpa using hp2
    exact Set.disjoint_left.mp (P.disjoint hne) h1 h2

private lemma swapPacking_uncovered_preimage {ι : Type*} {a b : ℝ} (P : Packing ι a b)
    (A B : Set ℝ) :
    Prod.swap ⁻¹' ((swapPacking P).uncovered ∩ (A ×ˢ B)) = P.uncovered ∩ (B ×ˢ A) := by
  ext p
  simp only [mem_preimage, mem_inter_iff, Packing.uncovered, rect, Set.mem_sdiff, mem_prod,
    Prod.fst_swap, Prod.snd_swap, mem_iUnion, swapPacking, mem_swapTile_closedTile]
  tauto

private lemma volume_real_swapPacking_inter {ι : Type*} {a b : ℝ} (P : Packing ι a b)
    (A B : Set ℝ) :
    volume.real ((swapPacking P).uncovered ∩ (A ×ˢ B)) =
      volume.real (P.uncovered ∩ (B ×ˢ A)) := by
  have hmp : MeasurePreserving (MeasurableEquiv.prodComm : Point ≃ᵐ Point)
      (volume : Measure Point) volume := by
    rw [Measure.volume_eq_prod]
    exact Measure.measurePreserving_swap
  have hvol : volume ((swapPacking P).uncovered ∩ (A ×ˢ B)) =
      volume (P.uncovered ∩ (B ×ˢ A)) := by
    rw [← swapPacking_uncovered_preimage P A B]
    exact (hmp.measure_preimage_emb MeasurableEquiv.prodComm.measurableEmbedding _).symm
  simp only [Measure.real, hvol]

/-- Vertical strip lemma (transposed from `strip_tile_to_tile_le` via `swapPacking`). -/
private lemma vstrip_tile_to_tile_le {ι : Type*} [Finite ι] {a b : ℝ} (P : Packing ι a b)
    {x₀ x₁ yB yT : ℝ} (hx : x₀ < x₁) (hlen : x₁ - x₀ ≤ 1 / 2) (hy : yB ≤ yT)
    (hrect : Ioo x₀ x₁ ×ˢ Icc yB yT ⊆ rect a b)
    {iB iT : ι}
    (hB_cov : ∀ x ∈ Ioo x₀ x₁, (x, yB) ∈ (P.tile iB).openTile)
    (hT_cov : ∀ x ∈ Ioo x₀ x₁, (x, yT) ∈ (P.tile iT).openTile)
    {N : ℕ} (hN : (yT - yB + 2 * Real.sqrt 2) * (x₁ - x₀ + 2 * Real.sqrt 2) < (N : ℝ) + 1) :
    orientationDist (P.tile iB).angle (P.tile iT).angle ≤
      (2 * (2 * (N : ℝ) + 1) / (x₁ - x₀) ^ 2) *
        volume.real (P.uncovered ∩ (Ioo x₀ x₁ ×ˢ Icc yB yT)) := by
  have h := strip_tile_to_tile_le (swapPacking P)
    (xL := yB) (xR := yT) (y₀ := x₀) (y₁ := x₁) hy hx hlen
    (fun p hp => by
      have hp' : p.swap ∈ rect a b := hrect ⟨hp.2, hp.1⟩
      exact ⟨hp'.2, hp'.1⟩)
    (iL := iB) (iR := iT)
    (fun x hx' => (mem_swapTile_openTile (P.tile iB) (x, yB)).mpr (hB_cov x hx'))
    (fun x hx' => (mem_swapTile_openTile (P.tile iT) (x, yT)).mpr (hT_cov x hx'))
    hN
  rw [volume_real_swapPacking_inter] at h
  simpa only [swapPacking, swapTile, orientationDist_neg_neg] using h

/-- Horizontal slab uncovered area around height `y₀` of half-width `H`. -/
private def hSlab {ι : Type*} {a b : ℝ} (P : Packing ι a b) (y₀ H : ℝ) : ℝ :=
  volume.real (P.uncovered ∩ (univ ×ˢ Icc (y₀ - H) (y₀ + H)))

/-- Vertical slab uncovered area around `x₀` of half-width `H`. -/
private def vSlab {ι : Type*} {a b : ℝ} (P : Packing ι a b) (x₀ H : ℝ) : ℝ :=
  volume.real (P.uncovered ∩ (Icc (x₀ - H) (x₀ + H) ×ˢ univ))

private lemma hSlab_swap {ι : Type*} {a b : ℝ} (P : Packing ι a b) (x₀ H : ℝ) :
    hSlab (swapPacking P) x₀ H = vSlab P x₀ H := by
  unfold hSlab vSlab
  exact volume_real_swapPacking_inter P univ (Icc (x₀ - H) (x₀ + H))

/-- Symmetric version of `strip_tile_to_tile_le` allowing `x₁` and `x₂` in either order. -/
private lemma strip_tile_pair_le {ι : Type*} [Finite ι] {a b : ℝ} (P : Packing ι a b)
    {x₁ x₂ y₀ y₁ Xl Xr : ℝ} (hy : y₀ < y₁) (hlen : y₁ - y₀ ≤ 1 / 2)
    (hx_lo : Xl ≤ min x₁ x₂) (hx_hi : max x₁ x₂ ≤ Xr)
    (hrect : Icc (min x₁ x₂) (max x₁ x₂) ×ˢ Ioo y₀ y₁ ⊆ rect a b)
    {i₁ i₂ : ι}
    (h1_cov : ∀ y ∈ Ioo y₀ y₁, (x₁, y) ∈ (P.tile i₁).openTile)
    (h2_cov : ∀ y ∈ Ioo y₀ y₁, (x₂, y) ∈ (P.tile i₂).openTile)
    {N : ℕ} (hN : (|x₂ - x₁| + 2 * Real.sqrt 2) * (y₁ - y₀ + 2 * Real.sqrt 2) < (N : ℝ) + 1) :
    orientationDist (P.tile i₁).angle (P.tile i₂).angle ≤
      (2 * (2 * (N : ℝ) + 1) / (y₁ - y₀) ^ 2) *
        volume.real (P.uncovered ∩ (Icc Xl Xr ×ˢ Ioo y₀ y₁)) := by
  have ha0 : 0 ≤ a := by have := tile_center_bounds P i₁; linarith
  have hfin : volume (P.uncovered ∩ (Icc Xl Xr ×ˢ Ioo y₀ y₁)) ≠ ⊤ := by
    refine ne_top_of_le_ne_top ?_ (measure_mono (inter_subset_left.trans sdiff_subset))
    rw [Packing.volume_rect ha0]; exact ENNReal.ofReal_ne_top
  rcases le_total x₁ x₂ with hle | hle
  · have hmin : min x₁ x₂ = x₁ := min_eq_left hle
    have hmax : max x₁ x₂ = x₂ := max_eq_right hle
    rw [hmin] at hx_lo hrect; rw [hmax] at hx_hi hrect
    have hstep := strip_tile_to_tile_le P hle hy hlen hrect h1_cov h2_cov (N := N) (by
      rwa [abs_of_nonneg (sub_nonneg.mpr hle)] at hN)
    have hmono : volume.real (P.uncovered ∩ (Icc x₁ x₂ ×ˢ Ioo y₀ y₁)) ≤
        volume.real (P.uncovered ∩ (Icc Xl Xr ×ˢ Ioo y₀ y₁)) :=
      measureReal_mono
        (inter_subset_inter_right _ (prod_mono (Icc_subset_Icc hx_lo hx_hi) Subset.rfl))
        hfin
    exact hstep.trans (mul_le_mul_of_nonneg_left hmono (by positivity))
  · have hmin : min x₁ x₂ = x₂ := min_eq_right hle
    have hmax : max x₁ x₂ = x₁ := max_eq_left hle
    rw [hmin] at hx_lo hrect; rw [hmax] at hx_hi hrect
    have hstep := strip_tile_to_tile_le P hle hy hlen hrect h2_cov h1_cov (N := N) (by
      rw [abs_of_nonpos (sub_nonpos.mpr hle)] at hN
      simpa [neg_sub] using hN)
    have hsym : orientationDist (P.tile i₁).angle (P.tile i₂).angle =
        orientationDist (P.tile i₂).angle (P.tile i₁).angle := by
      unfold orientationDist; rw [dist_comm]
    rw [hsym]
    have hmono : volume.real (P.uncovered ∩ (Icc x₂ x₁ ×ˢ Ioo y₀ y₁)) ≤
        volume.real (P.uncovered ∩ (Icc Xl Xr ×ˢ Ioo y₀ y₁)) :=
      measureReal_mono
        (inter_subset_inter_right _ (prod_mono (Icc_subset_Icc hx_lo hx_hi) Subset.rfl))
        hfin
    exact hstep.trans (mul_le_mul_of_nonneg_left hmono (by positivity))

/-- Symmetric version of `vstrip_tile_to_tile_le` allowing `y₁` and `y₂` in either order. -/
private lemma vstrip_tile_pair_le {ι : Type*} [Finite ι] {a b : ℝ} (P : Packing ι a b)
    {x₀ x₁ y₁ y₂ Yb Yt : ℝ} (hx : x₀ < x₁) (hlen : x₁ - x₀ ≤ 1 / 2)
    (hy_lo : Yb ≤ min y₁ y₂) (hy_hi : max y₁ y₂ ≤ Yt)
    (hrect : Ioo x₀ x₁ ×ˢ Icc (min y₁ y₂) (max y₁ y₂) ⊆ rect a b)
    {i₁ i₂ : ι}
    (h1_cov : ∀ x ∈ Ioo x₀ x₁, (x, y₁) ∈ (P.tile i₁).openTile)
    (h2_cov : ∀ x ∈ Ioo x₀ x₁, (x, y₂) ∈ (P.tile i₂).openTile)
    {N : ℕ} (hN : (|y₂ - y₁| + 2 * Real.sqrt 2) * (x₁ - x₀ + 2 * Real.sqrt 2) < (N : ℝ) + 1) :
    orientationDist (P.tile i₁).angle (P.tile i₂).angle ≤
      (2 * (2 * (N : ℝ) + 1) / (x₁ - x₀) ^ 2) *
        volume.real (P.uncovered ∩ (Ioo x₀ x₁ ×ˢ Icc Yb Yt)) := by
  have ha0 : 0 ≤ a := by have := tile_center_bounds P i₁; linarith
  have hfin : volume (P.uncovered ∩ (Ioo x₀ x₁ ×ˢ Icc Yb Yt)) ≠ ⊤ := by
    refine ne_top_of_le_ne_top ?_ (measure_mono (inter_subset_left.trans sdiff_subset))
    rw [Packing.volume_rect ha0]; exact ENNReal.ofReal_ne_top
  rcases le_total y₁ y₂ with hle | hle
  · have hmin : min y₁ y₂ = y₁ := min_eq_left hle
    have hmax : max y₁ y₂ = y₂ := max_eq_right hle
    rw [hmin] at hy_lo hrect; rw [hmax] at hy_hi hrect
    have hstep := vstrip_tile_to_tile_le P hx hlen hle hrect h1_cov h2_cov (N := N) (by
      rwa [abs_of_nonneg (sub_nonneg.mpr hle)] at hN)
    have hmono : volume.real (P.uncovered ∩ (Ioo x₀ x₁ ×ˢ Icc y₁ y₂)) ≤
        volume.real (P.uncovered ∩ (Ioo x₀ x₁ ×ˢ Icc Yb Yt)) :=
      measureReal_mono
        (inter_subset_inter_right _ (prod_mono Subset.rfl (Icc_subset_Icc hy_lo hy_hi)))
        hfin
    exact hstep.trans (mul_le_mul_of_nonneg_left hmono (by positivity))
  · have hmin : min y₁ y₂ = y₂ := min_eq_right hle
    have hmax : max y₁ y₂ = y₁ := max_eq_left hle
    rw [hmin] at hy_lo hrect; rw [hmax] at hy_hi hrect
    have hstep := vstrip_tile_to_tile_le P hx hlen hle hrect h2_cov h1_cov (N := N) (by
      rw [abs_of_nonpos (sub_nonpos.mpr hle)] at hN
      simpa [neg_sub] using hN)
    have hsym : orientationDist (P.tile i₁).angle (P.tile i₂).angle =
        orientationDist (P.tile i₂).angle (P.tile i₁).angle := by
      unfold orientationDist; rw [dist_comm]
    rw [hsym]
    have hmono : volume.real (P.uncovered ∩ (Ioo x₀ x₁ ×ˢ Icc y₂ y₁)) ≤
        volume.real (P.uncovered ∩ (Ioo x₀ x₁ ×ˢ Icc Yb Yt)) :=
      measureReal_mono
        (inter_subset_inter_right _ (prod_mono Subset.rfl (Icc_subset_Icc hy_lo hy_hi)))
        hfin
    exact hstep.trans (mul_le_mul_of_nonneg_left hmono (by positivity))

/-- Every unit square contains the open horizontal cross `(c.1 - 1/2, c.1 + 1/2) × {c.2}`. -/
private lemma mem_openTile_horizontal_cross (q : UnitSquare) {x : ℝ}
    (hx : |x - q.center.1| < 1 / 2) : (x, q.center.2) ∈ q.openTile := by
  have h1 : |(x - q.center.1) * Real.cos q.angle| < 1 / 2 := by
    rw [abs_mul]
    calc |x - q.center.1| * |Real.cos q.angle|
        ≤ |x - q.center.1| * 1 :=
          mul_le_mul_of_nonneg_left (Real.abs_cos_le_one _) (abs_nonneg _)
      _ < 1 / 2 := by linarith
  have h2 : |-(x - q.center.1) * Real.sin q.angle| < 1 / 2 := by
    rw [neg_mul, abs_neg, abs_mul]
    calc |x - q.center.1| * |Real.sin q.angle|
        ≤ |x - q.center.1| * 1 :=
          mul_le_mul_of_nonneg_left (Real.abs_sin_le_one _) (abs_nonneg _)
      _ < 1 / 2 := by linarith
  simp only [UnitSquare.openTile, UnitSquare.coord, mem_preimage, mem_prod, mem_Ioo,
    sub_self, zero_mul, add_zero]
  exact ⟨abs_lt.mp h1, abs_lt.mp h2⟩

/-- **Single L-bridge step (`Q₁ → Q₃ → Q₂`):**
With `β = 18/25`, `ρ = 1/100`, `h = 5/2`, if `i₁, i₂` satisfy
`|x₁ - xc| ≤ β`, `|x₂ - (xc + h)| ≤ β`, `|y₁ - y₀| ≤ β`, `|y₂ - y₀| ≤ β`,
and tile `i₃` meets the corner probe box `[x₁ - ρ, x₁ + ρ] × [y₂ - ρ, y₂ + ρ]`, then
```
  orientationDist i₁ i₂ ≤
    791 * volume.real (P.uncovered ∩
      (Icc (xc - 122/100) (xc + 122/100) ×ˢ Icc (y₀ - 36/25) (y₀ + 36/25)))
  + 1200 * volume.real (P.uncovered ∩
      (Icc (xc - 36/25) (xc + 161/50) ×ˢ Icc (y₀ - 36/25) (y₀ + 36/25))).
``` -/
private lemma lbridge_step_le {ι : Type*} [Finite ι] {a b : ℝ} (P : Packing ι a b)
    {xc y₀ : ℝ} {i₁ i₂ i₃ : ι}
    (hx1 : |(P.tile i₁).center.1 - xc| ≤ 18 / 25)
    (hx2 : |(P.tile i₂).center.1 - (xc + 5 / 2)| ≤ 18 / 25)
    (hy1 : |(P.tile i₁).center.2 - y₀| ≤ 18 / 25)
    (hy2 : |(P.tile i₂).center.2 - y₀| ≤ 18 / 25)
    (hbridge : ((P.tile i₃).closedTile ∩
      (Icc ((P.tile i₁).center.1 - 1 / 100) ((P.tile i₁).center.1 + 1 / 100) ×ˢ
       Icc ((P.tile i₂).center.2 - 1 / 100) ((P.tile i₂).center.2 + 1 / 100))).Nonempty) :
    orientationDist (P.tile i₁).angle (P.tile i₂).angle ≤
      791 * volume.real (P.uncovered ∩
        (Icc (xc - 122 / 100) (xc + 122 / 100) ×ˢ Icc (y₀ - 36 / 25) (y₀ + 36 / 25))) +
      1200 * volume.real (P.uncovered ∩
        (Icc (xc - 36 / 25) (xc + 161 / 50) ×ˢ Icc (y₀ - 36 / 25) (y₀ + 36 / 25))) := by
  set x₁ := (P.tile i₁).center.1
  set y₁ := (P.tile i₁).center.2
  set x₂ := (P.tile i₂).center.1
  set y₂ := (P.tile i₂).center.2
  set x₃ := (P.tile i₃).center.1
  set y₃ := (P.tile i₃).center.2
  have hcb1 := tile_center_bounds P i₁
  have hcb2 := tile_center_bounds P i₂
  have hcb3 := tile_center_bounds P i₃
  have ha0 : 0 ≤ a := by linarith only [hcb1.1, hcb1.2.1]
  -- Extract `|x₃ - x₁| ≤ 18/25` and `|y₃ - y₂| ≤ 18/25` from `hbridge`.
  obtain ⟨z, hz_tile, hz_box⟩ := hbridge
  have hz_sub := closedTile_abs_sub_le (P.tile i₃) hz_tile
  have h71 := inv_sqrt_two_lt
  have hx31 : |x₃ - x₁| ≤ 18 / 25 := by
    have hzx : |z.1 - x₁| ≤ 1 / 100 :=
      abs_le.mpr ⟨by linarith only [hz_box.1.1], by linarith only [hz_box.1.2]⟩
    calc |x₃ - x₁| = |(z.1 - x₁) - (z.1 - x₃)| := by ring_nf
      _ ≤ |z.1 - x₁| + |z.1 - x₃| := abs_sub _ _
      _ ≤ 1 / 100 + 1 / Real.sqrt 2 := add_le_add hzx hz_sub.1
      _ ≤ 18 / 25 := by linarith only [h71]
  have hy32 : |y₃ - y₂| ≤ 18 / 25 := by
    have hzy : |z.2 - y₂| ≤ 1 / 100 :=
      abs_le.mpr ⟨by linarith only [hz_box.2.1], by linarith only [hz_box.2.2]⟩
    calc |y₃ - y₂| = |(z.2 - y₂) - (z.2 - y₃)| := by ring_nf
      _ ≤ |z.2 - y₂| + |z.2 - y₃| := abs_sub _ _
      _ ≤ 1 / 100 + 1 / Real.sqrt 2 := add_le_add hzy hz_sub.2
      _ ≤ 18 / 25 := by linarith only [h71]
  rcases abs_le.mp hx1 with ⟨hx1a, hx1b⟩
  rcases abs_le.mp hx2 with ⟨hx2a, hx2b⟩
  rcases abs_le.mp hy1 with ⟨hy1a, hy1b⟩
  rcases abs_le.mp hy2 with ⟨hy2a, hy2b⟩
  rcases abs_le.mp hx31 with ⟨hx31a, hx31b⟩
  rcases abs_le.mp hy32 with ⟨hy32a, hy32b⟩
  -- Leg 1 (vertical, `i₁ → i₃`): overlap interval `I_x` of length `7/25`.
  set xa := max (x₁ - 1 / 2) (x₃ - 1 / 2)
  set xb := xa + 7 / 25
  have hxb_def : xb = xa + 7 / 25 := rfl
  have hIx_in1 : ∀ x ∈ Ioo xa xb, |x - x₁| < 1 / 2 := by
    intro x hx'
    have h1 : x₁ - 1 / 2 ≤ xa := le_max_left _ _
    have h2 : xb ≤ x₁ + 1 / 2 := by
      have hmax : max (x₁ - 1 / 2) (x₃ - 1 / 2) ≤ x₁ + 1 / 2 - 7 / 25 :=
        max_le (by linarith only []) (by linarith only [hx31a, hx31b])
      have hxa : xa = max (x₁ - 1 / 2) (x₃ - 1 / 2) := rfl
      linarith only [hmax, hxa, hxb_def]
    exact abs_lt.mpr ⟨by linarith only [h1, hx'.1], by linarith only [h2, hx'.2]⟩
  have hIx_in3 : ∀ x ∈ Ioo xa xb, |x - x₃| < 1 / 2 := by
    intro x hx'
    have h1 : x₃ - 1 / 2 ≤ xa := le_max_right _ _
    have h2 : xb ≤ x₃ + 1 / 2 := by
      have hmax : max (x₁ - 1 / 2) (x₃ - 1 / 2) ≤ x₃ + 1 / 2 - 7 / 25 :=
        max_le (by linarith only [hx31a, hx31b]) (by linarith only [])
      have hxa : xa = max (x₁ - 1 / 2) (x₃ - 1 / 2) := rfl
      linarith only [hmax, hxa, hxb_def]
    exact abs_lt.mpr ⟨by linarith only [h1, hx'.1], by linarith only [h2, hx'.2]⟩
  have hleg1_raw := vstrip_tile_pair_le P (x₀ := xa) (x₁ := xb) (y₁ := y₁) (y₂ := y₃)
    (Yb := y₀ - 36 / 25) (Yt := y₀ + 36 / 25)
    (by linarith only [hxb_def]) (by linarith only [hxb_def])
    (le_min (by linarith only [hy1a]) (by linarith only [hy2a, hy32a]))
    (max_le (by linarith only [hy1b]) (by linarith only [hy2b, hy32b]))
    (fun p hp => by
      have hx1p := abs_lt.mp (hIx_in1 p.1 hp.1)
      have hmin_y : 1 / 2 ≤ min y₁ y₃ := le_min hcb1.2.2.1 hcb3.2.2.1
      have hmax_y : max y₁ y₃ ≤ b - 1 / 2 := max_le hcb1.2.2.2 hcb3.2.2.2
      exact ⟨⟨by linarith only [hx1p.1, hcb1.1], by linarith only [hx1p.2, hcb1.2.1]⟩,
             ⟨by linarith only [hp.2.1, hmin_y], by linarith only [hp.2.2, hmax_y]⟩⟩)
    (i₁ := i₁) (i₂ := i₃)
    (fun x hx' => mem_openTile_horizontal_cross (P.tile i₁) (hIx_in1 x hx'))
    (fun x hx' => mem_openTile_horizontal_cross (P.tile i₃) (hIx_in3 x hx'))
    (N := 15) (by
      have hs2 := sqrt_two_lt
      have hdy : |y₃ - y₁| ≤ 54 / 25 :=
        abs_le.mpr ⟨by linarith only [hy1b, hy2a, hy32a], by linarith only [hy1a, hy2b, hy32b]⟩
      have hdx : xb - xa = 7 / 25 := by linarith only [hxb_def]
      rw [hdx]
      nlinarith only [hs2, hdy, Real.sqrt_nonneg 2])
  have hleg1_coeff : 2 * (2 * (15 : ℝ) + 1) / (xb - xa) ^ 2 ≤ 791 := by
    have hdx : xb - xa = 7 / 25 := by linarith only [hxb_def]
    rw [hdx]; norm_num
  have hleg1_sub : Ioo xa xb ⊆ Icc (xc - 122 / 100) (xc + 122 / 100) := by
    intro x hx'
    have h1 := abs_lt.mp (hIx_in1 x hx')
    exact ⟨by linarith only [h1.1, hx1a], by linarith only [h1.2, hx1b]⟩
  have hleg1 : orientationDist (P.tile i₁).angle (P.tile i₃).angle ≤
      791 * volume.real (P.uncovered ∩
        (Icc (xc - 122 / 100) (xc + 122 / 100) ×ˢ Icc (y₀ - 36 / 25) (y₀ + 36 / 25))) := by
    have hfin : volume (P.uncovered ∩
        (Icc (xc - 122 / 100) (xc + 122 / 100) ×ˢ Icc (y₀ - 36 / 25) (y₀ + 36 / 25))) ≠ ⊤ := by
      refine ne_top_of_le_ne_top ?_ (measure_mono (inter_subset_left.trans sdiff_subset))
      rw [Packing.volume_rect ha0]; exact ENNReal.ofReal_ne_top
    have hvol := measureReal_mono
      (inter_subset_inter_right _ (prod_mono hleg1_sub Subset.rfl)) hfin
    exact hleg1_raw.trans (mul_le_mul hleg1_coeff hvol ENNReal.toReal_nonneg (by norm_num))
  -- Leg 2 (horizontal, `i₃ → i₂`): overlap interval `I_y` of length `7/25`.
  set ya := max (y₃ - 1 / 2) (y₂ - 1 / 2)
  set yb := ya + 7 / 25
  have hyb_def : yb = ya + 7 / 25 := rfl
  have hIy_in3 : ∀ y ∈ Ioo ya yb, |y - y₃| < 1 / 2 := by
    intro y hy'
    have h1 : y₃ - 1 / 2 ≤ ya := le_max_left _ _
    have h2 : yb ≤ y₃ + 1 / 2 := by
      have hmax : max (y₃ - 1 / 2) (y₂ - 1 / 2) ≤ y₃ + 1 / 2 - 7 / 25 :=
        max_le (by linarith only []) (by linarith only [hy32a, hy32b])
      have hya : ya = max (y₃ - 1 / 2) (y₂ - 1 / 2) := rfl
      linarith only [hmax, hya, hyb_def]
    exact abs_lt.mpr ⟨by linarith only [h1, hy'.1], by linarith only [h2, hy'.2]⟩
  have hIy_in2 : ∀ y ∈ Ioo ya yb, |y - y₂| < 1 / 2 := by
    intro y hy'
    have h1 : y₂ - 1 / 2 ≤ ya := le_max_right _ _
    have h2 : yb ≤ y₂ + 1 / 2 := by
      have hmax : max (y₃ - 1 / 2) (y₂ - 1 / 2) ≤ y₂ + 1 / 2 - 7 / 25 :=
        max_le (by linarith only [hy32a, hy32b]) (by linarith only [])
      have hya : ya = max (y₃ - 1 / 2) (y₂ - 1 / 2) := rfl
      linarith only [hmax, hya, hyb_def]
    exact abs_lt.mpr ⟨by linarith only [h1, hy'.1], by linarith only [h2, hy'.2]⟩
  have hleg2_raw := strip_tile_pair_le P (x₁ := x₃) (x₂ := x₂) (y₀ := ya) (y₁ := yb)
    (Xl := xc - 36 / 25) (Xr := xc + 161 / 50)
    (by linarith only [hyb_def]) (by linarith only [hyb_def])
    (le_min (by linarith only [hx1a, hx31a]) (by linarith only [hx2a]))
    (max_le (by linarith only [hx1b, hx31b]) (by linarith only [hx2b]))
    (fun p hp => by
      have hy2p := abs_lt.mp (hIy_in2 p.2 hp.2)
      have hmin_x : 1 / 2 ≤ min x₃ x₂ := le_min hcb3.1 hcb2.1
      have hmax_x : max x₃ x₂ ≤ a - 1 / 2 := max_le hcb3.2.1 hcb2.2.1
      exact ⟨⟨by linarith only [hp.1.1, hmin_x], by linarith only [hp.1.2, hmax_x]⟩,
             ⟨by linarith only [hy2p.1, hcb2.2.2.1], by linarith only [hy2p.2, hcb2.2.2.2]⟩⟩)
    (i₁ := i₃) (i₂ := i₂)
    (fun y hy' => mem_openTile_vertical_cross (P.tile i₃) (hIy_in3 y hy'))
    (fun y hy' => mem_openTile_vertical_cross (P.tile i₂) (hIy_in2 y hy'))
    (N := 23) (by
      have hs2 := sqrt_two_lt
      have hdx : |x₂ - x₃| ≤ 233 / 50 :=
        abs_le.mpr ⟨by linarith only [hx1b, hx2a, hx31b], by linarith only [hx1a, hx2b, hx31a]⟩
      have hdy : yb - ya = 7 / 25 := by linarith only [hyb_def]
      rw [hdy]
      nlinarith only [hs2, hdx, Real.sqrt_nonneg 2])
  have hleg2_coeff : 2 * (2 * (23 : ℝ) + 1) / (yb - ya) ^ 2 ≤ 1200 := by
    have hdy : yb - ya = 7 / 25 := by linarith only [hyb_def]
    rw [hdy]; norm_num
  have hleg2_sub : Ioo ya yb ⊆ Icc (y₀ - 36 / 25) (y₀ + 36 / 25) := by
    intro y hy'
    have h2 := abs_lt.mp (hIy_in2 y hy')
    exact ⟨by linarith only [h2.1, hy2a], by linarith only [h2.2, hy2b]⟩
  have hleg2 : orientationDist (P.tile i₃).angle (P.tile i₂).angle ≤
      1200 * volume.real (P.uncovered ∩
        (Icc (xc - 36 / 25) (xc + 161 / 50) ×ˢ Icc (y₀ - 36 / 25) (y₀ + 36 / 25))) := by
    have hfin : volume (P.uncovered ∩
        (Icc (xc - 36 / 25) (xc + 161 / 50) ×ˢ Icc (y₀ - 36 / 25) (y₀ + 36 / 25))) ≠ ⊤ := by
      refine ne_top_of_le_ne_top ?_ (measure_mono (inter_subset_left.trans sdiff_subset))
      rw [Packing.volume_rect ha0]; exact ENNReal.ofReal_ne_top
    have hvol := measureReal_mono
      (inter_subset_inter_right _ (prod_mono Subset.rfl hleg2_sub)) hfin
    exact hleg2_raw.trans (mul_le_mul hleg2_coeff hvol ENNReal.toReal_nonneg (by norm_num))
  exact (orientationDist_triangle _ (P.tile i₃).angle _).trans (add_le_add hleg1 hleg2)

/-- Helper: sum of `volume.real (U ∩ S_k)` over a finite pairwise-disjoint family of measurable
subsets `S_k ⊆ T` is at most `volume.real (U ∩ T)`. -/
private lemma sum_measureReal_inter_le {ι κ : Type*} [Finite ι] {a b : ℝ} (P : Packing ι a b)
    (s : Finset κ) (S : κ → Set Point) (T : Set Point)
    (ha : 0 ≤ a)
    (hmeas : ∀ k ∈ s, MeasurableSet (S k))
    (hdisj : (s : Set κ).PairwiseDisjoint S)
    (hsub : ∀ k ∈ s, S k ⊆ T) :
    ∑ k ∈ s, volume.real (P.uncovered ∩ S k) ≤ volume.real (P.uncovered ∩ T) := by
  have : Fintype ι := Fintype.ofFinite ι
  have hU_meas : MeasurableSet P.uncovered :=
    (measurableSet_Icc.prod measurableSet_Icc).diff
      (MeasurableSet.iUnion fun i => (P.tile i).isClosed_closedTile.measurableSet)
  have hfin_T : volume (P.uncovered ∩ T) ≠ ⊤ := by
    refine ne_top_of_le_ne_top ?_ (measure_mono (inter_subset_left.trans sdiff_subset))
    rw [Packing.volume_rect ha]; exact ENNReal.ofReal_ne_top
  have hfin_k : ∀ k ∈ s, volume (P.uncovered ∩ S k) ≠ ⊤ :=
    fun k hk => ne_top_of_le_ne_top hfin_T (measure_mono (inter_subset_inter_right _ (hsub k hk)))
  have hsum_enn : ∑ k ∈ s, volume (P.uncovered ∩ S k) ≤ volume (P.uncovered ∩ T) := by
    rw [← measure_biUnion_finset
      (fun k1 hk1 k2 hk2 hne => (hdisj hk1 hk2 hne).mono inter_subset_right inter_subset_right)
      (fun k hk => hU_meas.inter (hmeas k hk))]
    exact measure_mono (iUnion₂_subset fun k hk => inter_subset_inter_right _ (hsub k hk))
  have hsum_nn : 0 ≤ ∑ k ∈ s, volume.real (P.uncovered ∩ S k) :=
    Finset.sum_nonneg fun _ _ => ENNReal.toReal_nonneg
  rw [← ENNReal.ofReal_le_ofReal_iff
        (show 0 ≤ volume.real (P.uncovered ∩ T) from ENNReal.toReal_nonneg),
    ENNReal.ofReal_sum_of_nonneg (fun k _ =>
      show 0 ≤ volume.real (P.uncovered ∩ S k) from ENNReal.toReal_nonneg)]
  have hT_eq : ENNReal.ofReal (volume.real (P.uncovered ∩ T)) = volume (P.uncovered ∩ T) := by
    rw [Measure.real, ENNReal.ofReal_toReal hfin_T]
  rw [hT_eq]
  refine (Finset.sum_le_sum fun k hk => ?_).trans hsum_enn
  rw [Measure.real, ENNReal.ofReal_toReal (hfin_k k hk)]

/-- **Explicit horizontal slab bound (zero compactness):**
For every tile `i₀` in `P : Packing ι a b`,
```
  (P.tile i₀).inclination ≤ 3567 * hSlab P (P.tile i₀).center.2 (36 / 25).
``` -/
private lemma inclination_le_hSlab {ι : Type*} [Finite ι] {a b : ℝ} (P : Packing ι a b)
    (i₀ : ι) :
    (P.tile i₀).inclination ≤ 3567 * hSlab P (P.tile i₀).center.2 (36 / 25) := by
  classical
  set x₀ := (P.tile i₀).center.1
  set y₀ := (P.tile i₀).center.2
  have hcb0 := tile_center_bounds P i₀
  have ha0 : 0 ≤ a := by linarith [hcb0.1, hcb0.2.1]
  have hfin_slab : volume (P.uncovered ∩ (univ ×ˢ Icc (y₀ - 36 / 25) (y₀ + 36 / 25))) ≠ ⊤ := by
    refine ne_top_of_le_ne_top ?_ (measure_mono (inter_subset_left.trans sdiff_subset))
    rw [Packing.volume_rect ha0]; exact ENNReal.ofReal_ne_top
  -- Helper: if ANY small probe box `[px - 1/100, px + 1/100] × [py - 1/100, py + 1/100]`
  -- inside `rect a b` and inside the slab misses all tiles, then `hSlab ≥ 4/10000`, done!
  have hbox_win : ∀ (px py : ℝ),
      1 / 100 ≤ px → px ≤ a - 1 / 100 → 1 / 100 ≤ py → py ≤ b - 1 / 100 →
      |py - y₀| ≤ 18 / 25 →
      (∀ i : ι, ¬ ((P.tile i).closedTile ∩
        (Icc (px - 1 / 100) (px + 1 / 100) ×ˢ Icc (py - 1 / 100) (py + 1 / 100))).Nonempty) →
      (P.tile i₀).inclination ≤ 3567 * hSlab P y₀ (36 / 25) := by
    intro px py hpx1 hpx2 hpy1 hpy2 hpy_slab hmiss
    set B := Icc (px - 1 / 100) (px + 1 / 100) ×ˢ Icc (py - 1 / 100) (py + 1 / 100)
    have hB_sub : B ⊆ P.uncovered ∩ (univ ×ˢ Icc (y₀ - 36 / 25) (y₀ + 36 / 25)) := by
      intro p hp
      rcases abs_le.mp hpy_slab with ⟨hs1, hs2⟩
      refine ⟨⟨⟨⟨by linarith [hp.1.1], by linarith [hp.1.2]⟩,
                ⟨by linarith [hp.2.1], by linarith [hp.2.2]⟩⟩, ?_⟩,
              ⟨trivial, ⟨by linarith [hp.2.1], by linarith [hp.2.2]⟩⟩⟩
      intro hcov
      obtain ⟨i, hi⟩ := mem_iUnion.mp hcov
      exact hmiss i ⟨p, hi, hp⟩
    have hB_vol : volume.real B = 4 / 10000 := by
      rw [Measure.real, Measure.volume_eq_prod, Measure.prod_prod, Real.volume_Icc, Real.volume_Icc,
        ← ENNReal.ofReal_mul (by norm_num), ENNReal.toReal_ofReal (by norm_num)]
      norm_num
    have hge : 4 / 10000 ≤ hSlab P y₀ (36 / 25) := by
      rw [← hB_vol]
      exact measureReal_mono hB_sub hfin_slab
    have hinc := (P.tile i₀).inclination_le
    linarith [Real.pi_lt_four]
  -- Number of horizontal steps of size `h = 5/2`:
  set M : ℕ := Nat.floor (max 0 (a - 1 / 2 - x₀) / (5 / 2))
  -- Check if every probe box `m ∈ {1, ..., M}` hits some tile!
  by_cases hall_probe : ∀ m : Fin M, ∃ i : ι, ((P.tile i).closedTile ∩
      (Icc (x₀ + ((m.val + 1 : ℕ) : ℝ) * (5 / 2) - 1 / 100)
           (x₀ + ((m.val + 1 : ℕ) : ℝ) * (5 / 2) + 1 / 100) ×ˢ
       Icc (y₀ - 1 / 100) (y₀ + 1 / 100))).Nonempty
  · choose probeTile hprobeTile using hall_probe
    let chain (k : Fin (M + 1)) : ι :=
      if hk : k.val = 0 then i₀ else probeTile ⟨k.val - 1, by omega⟩
    have hchain_pos : ∀ k : Fin (M + 1),
        |(P.tile (chain k)).center.1 - (x₀ + (k.val : ℝ) * (5 / 2))| ≤ 18 / 25 ∧
        |(P.tile (chain k)).center.2 - y₀| ≤ 18 / 25 := by
      intro k
      by_cases hk0 : k.val = 0
      · simp only [chain, hk0, ↓reduceDIte, Nat.cast_zero, zero_mul, add_zero]
        exact ⟨by simp [x₀]; norm_num, by simp [y₀]; norm_num⟩
      · simp only [chain, hk0, ↓reduceDIte]
        obtain ⟨z, hz_tile, hz_box⟩ := hprobeTile ⟨k.val - 1, by omega⟩
        have hz_sub := closedTile_abs_sub_le (P.tile (probeTile ⟨k.val - 1, by omega⟩)) hz_tile
        have h71 := inv_sqrt_two_lt
        have hk_cast : (((k.val - 1) + 1 : ℕ) : ℝ) = (k.val : ℝ) := by
          have : k.val - 1 + 1 = k.val := by omega
          exact_mod_cast this
        rw [hk_cast] at hz_box
        have hzx : |z.1 - (x₀ + (k.val : ℝ) * (5 / 2))| ≤ 1 / 100 :=
          abs_le.mpr ⟨by linarith [hz_box.1.1], by linarith [hz_box.1.2]⟩
        have hzy : |z.2 - y₀| ≤ 1 / 100 :=
          abs_le.mpr ⟨by linarith [hz_box.2.1], by linarith [hz_box.2.2]⟩
        constructor
        · calc |(P.tile _).center.1 - (x₀ + (k.val : ℝ) * (5 / 2))|
              = |(z.1 - (x₀ + (k.val : ℝ) * (5 / 2))) - (z.1 - (P.tile _).center.1)| := by ring_nf
            _ ≤ |z.1 - (x₀ + (k.val : ℝ) * (5 / 2))| + |z.1 - (P.tile _).center.1| := abs_sub _ _
            _ ≤ 1 / 100 + 1 / Real.sqrt 2 := add_le_add hzx hz_sub.1
            _ ≤ 18 / 25 := by linarith
        · calc |(P.tile _).center.2 - y₀|
              = |(z.2 - y₀) - (z.2 - (P.tile _).center.2)| := by ring_nf
            _ ≤ |z.2 - y₀| + |z.2 - (P.tile _).center.2| := abs_sub _ _
            _ ≤ 1 / 100 + 1 / Real.sqrt 2 := add_le_add hzy hz_sub.2
            _ ≤ 18 / 25 := by linarith
    -- Check if every bridge box `m : Fin M` hits some tile!
    by_cases hall_bridge : ∀ m : Fin M, ∃ j : ι, ((P.tile j).closedTile ∩
        (Icc ((P.tile (chain ⟨m.val, by omega⟩)).center.1 - 1 / 100)
             ((P.tile (chain ⟨m.val, by omega⟩)).center.1 + 1 / 100) ×ˢ
         Icc ((P.tile (chain ⟨m.val + 1, by omega⟩)).center.2 - 1 / 100)
             ((P.tile (chain ⟨m.val + 1, by omega⟩)).center.2 + 1 / 100))).Nonempty
    · choose bridgeTile hbridgeTile using hall_bridge
      -- Apply `lbridge_step_le` to every `m : Fin M`.
      let Rvert (m : Fin M) : Set Point :=
        Icc (x₀ + (m.val : ℝ) * (5 / 2) - 122 / 100)
            (x₀ + (m.val : ℝ) * (5 / 2) + 122 / 100) ×ˢ Icc (y₀ - 36 / 25) (y₀ + 36 / 25)
      let Rhoriz (m : Fin M) : Set Point :=
        Icc (x₀ + (m.val : ℝ) * (5 / 2) - 36 / 25)
            (x₀ + (m.val : ℝ) * (5 / 2) + 161 / 50) ×ˢ Icc (y₀ - 36 / 25) (y₀ + 36 / 25)
      have hstep : ∀ m : Fin M,
          orientationDist (P.tile (chain ⟨m.val, by omega⟩)).angle
            (P.tile (chain ⟨m.val + 1, by omega⟩)).angle ≤
            791 * volume.real (P.uncovered ∩ Rvert m) +
            1200 * volume.real (P.uncovered ∩ Rhoriz m) := by
        intro m
        have hp1 := hchain_pos ⟨m.val, by omega⟩
        have hp2 := hchain_pos ⟨m.val + 1, by omega⟩
        have hx2' : |(P.tile (chain ⟨m.val + 1, by omega⟩)).center.1 -
            ((x₀ + (m.val : ℝ) * (5 / 2)) + 5 / 2)| ≤ 18 / 25 := by
          convert hp2.1 using 2; push_cast; ring
        exact lbridge_step_le P hp1.1 hx2' hp1.2 hp2.2 (hbridgeTile m)
      -- Final wall step from `chain ⟨M, _⟩` to right wall `x = a`.
      have hM_dist : a - (P.tile (chain ⟨M, by omega⟩)).center.1 ≤ 93 / 25 := by
        have hlt_floor : max 0 (a - 1 / 2 - x₀) / (5 / 2) < (M : ℝ) + 1 := Nat.lt_floor_add_one _
        have h1 : a - 1 / 2 - x₀ ≤ max 0 (a - 1 / 2 - x₀) := le_max_right _ _
        have h2 : a - 1 / 2 - x₀ < ((M : ℝ) + 1) * (5 / 2) := by
          have := (div_lt_iff₀ (by norm_num : (0 : ℝ) < 5 / 2)).mp hlt_floor
          linarith
        have hpM := (abs_le.mp (hchain_pos ⟨M, by omega⟩).1).1
        linarith
      have hwall_raw := strip_tile_to_wall_le P (chain ⟨M, by omega⟩) (Lw := 93 / 25) hM_dist
        (Nw := 23) (by have hs2 := sqrt_two_lt; nlinarith [Real.sqrt_nonneg 2])
      have hwall : (P.tile (chain ⟨M, by omega⟩)).inclination ≤ 376 * hSlab P y₀ (36 / 25) := by
        have hpM := abs_le.mp (hchain_pos ⟨M, by omega⟩).2
        have hsub_w : Icc (P.tile (chain ⟨M, by omega⟩)).center.1 a ×ˢ
            Ioo ((P.tile (chain ⟨M, by omega⟩)).center.2 - 1 / 4)
                ((P.tile (chain ⟨M, by omega⟩)).center.2 + 1 / 4) ⊆
            univ ×ˢ Icc (y₀ - 36 / 25) (y₀ + 36 / 25) := by
          intro p hp
          exact ⟨trivial, ⟨by linarith [hp.2.1], by linarith [hp.2.2]⟩⟩
        have hvol_w := measureReal_mono (inter_subset_inter_right _ hsub_w) hfin_slab
        norm_num at hwall_raw
        exact hwall_raw.trans (mul_le_mul_of_nonneg_left hvol_w (by norm_num))
      -- Triangle inequality along `chain 0 → chain 1 → ... → chain M → wall (angle 0)`.
      have htri : (P.tile i₀).inclination ≤
          (∑ m : Fin M, orientationDist (P.tile (chain ⟨m.val, by omega⟩)).angle
            (P.tile (chain ⟨m.val + 1, by omega⟩)).angle) +
          (P.tile (chain ⟨M, by omega⟩)).inclination := by
        have haux : ∀ k (hk : k ≤ M),
            orientationDist (P.tile (chain ⟨0, by omega⟩)).angle
              (P.tile (chain ⟨k, by omega⟩)).angle ≤
            ∑ m : Fin k,
              orientationDist (P.tile (chain ⟨m.val, by omega⟩)).angle
                (P.tile (chain ⟨m.val + 1, by omega⟩)).angle := by
          intro k
          induction k with
          | zero => intro _; simp [orientationDist]
          | succ k ih =>
            intro hk
            rw [Fin.sum_univ_castSucc]
            simp only [Fin.val_last, Fin.val_castSucc]
            have hprev := ih (by omega)
            have htr := orientationDist_triangle (P.tile (chain ⟨0, by omega⟩)).angle
              (P.tile (chain ⟨k, by omega⟩)).angle (P.tile (chain ⟨k + 1, by omega⟩)).angle
            linarith only [hprev, htr]
        have h0M := haux M le_rfl
        have hchain0 : chain ⟨0, by omega⟩ = i₀ := by simp [chain]
        rw [hchain0] at h0M
        rw [UnitSquare.inclination_eq_orientationDist, UnitSquare.inclination_eq_orientationDist]
        have htr := orientationDist_triangle (P.tile i₀).angle
          (P.tile (chain ⟨M, by omega⟩)).angle 0
        linarith only [h0M, htr]
      -- Sum `Rvert` (all pairwise disjoint!) and `Rhoriz` (even & odd each pairwise disjoint!).
      have hsum_vert : ∑ m : Fin M, volume.real (P.uncovered ∩ Rvert m) ≤ hSlab P y₀ (36 / 25) := by
        apply sum_measureReal_inter_le P Finset.univ Rvert
          (univ ×ˢ Icc (y₀ - 36 / 25) (y₀ + 36 / 25)) ha0
          (fun _ _ => measurableSet_Icc.prod measurableSet_Icc) _ (fun _ _ p hp => ⟨trivial, hp.2⟩)
        intro m1 _ m2 _ hne
        rw [Function.onFun, Set.disjoint_left]
        intro p hp1 hp2
        rcases lt_or_gt_of_ne (Fin.val_ne_of_ne hne) with hlt | hlt
        · have hstep1 : (m1.val : ℝ) + 1 ≤ (m2.val : ℝ) := by exact_mod_cast Nat.succ_le_of_lt hlt
          linarith [hp1.1.2, hp2.1.1]
        · have hstep1 : (m2.val : ℝ) + 1 ≤ (m1.val : ℝ) := by exact_mod_cast Nat.succ_le_of_lt hlt
          linarith [hp2.1.2, hp1.1.1]
      have hhoriz_disj_parity : ∀ (b_par : Bool),
          ∑ m ∈ Finset.univ.filter (fun m : Fin M => (m.val % 2 == 0) = b_par),
            volume.real (P.uncovered ∩ Rhoriz m) ≤ hSlab P y₀ (36 / 25) := by
        intro b_par
        apply sum_measureReal_inter_le P _ Rhoriz
          (univ ×ˢ Icc (y₀ - 36 / 25) (y₀ + 36 / 25)) ha0
          (fun _ _ => measurableSet_Icc.prod measurableSet_Icc) _ (fun _ _ p hp => ⟨trivial, hp.2⟩)
        intro m1 hm1 m2 hm2 hne
        rw [Function.onFun, Set.disjoint_left]
        intro p hp1 hp2
        have hp1_par : (m1.val % 2 == 0) = b_par := (Finset.mem_filter.mp hm1).2
        have hp2_par : (m2.val % 2 == 0) = b_par := (Finset.mem_filter.mp hm2).2
        have hmod : m1.val % 2 = m2.val % 2 := by
          have h := hp1_par.trans hp2_par.symm
          have hiff : m1.val % 2 = 0 ↔ m2.val % 2 = 0 := by
            simpa [beq_iff_eq] using congrArg (· = true) h
          omega
        rcases lt_or_gt_of_ne (Fin.val_ne_of_ne hne) with hlt | hlt
        · have hstep2 : (m1.val : ℝ) + 2 ≤ (m2.val : ℝ) := by
            exact_mod_cast (show m1.val + 2 ≤ m2.val by omega)
          linarith [hp1.1.2, hp2.1.1]
        · have hstep2 : (m2.val : ℝ) + 2 ≤ (m1.val : ℝ) := by
            exact_mod_cast (show m2.val + 2 ≤ m1.val by omega)
          linarith [hp2.1.2, hp1.1.1]
      have hsum_horiz : ∑ m : Fin M, volume.real (P.uncovered ∩ Rhoriz m) ≤
          2 * hSlab P y₀ (36 / 25) := by
        have hsplit : ∑ m : Fin M, volume.real (P.uncovered ∩ Rhoriz m) =
            (∑ m ∈ Finset.univ.filter (fun m : Fin M => (m.val % 2 == 0) = true),
              volume.real (P.uncovered ∩ Rhoriz m)) +
            (∑ m ∈ Finset.univ.filter (fun m : Fin M => (m.val % 2 == 0) = false),
              volume.real (P.uncovered ∩ Rhoriz m)) := by
          rw [← Finset.sum_union (Finset.disjoint_filter.mpr (fun _ _ h1 h2 => by simp [h1] at h2))]
          congr 1; ext m; simp only [Finset.mem_univ, Finset.mem_union, Finset.mem_filter, true_and]
          cases m.val % 2 == 0 <;> simp
        rw [hsplit]
        linarith [hhoriz_disj_parity true, hhoriz_disj_parity false]
      have hsum_steps :
          ∑ m : Fin M, orientationDist (P.tile (chain ⟨m.val, by omega⟩)).angle
            (P.tile (chain ⟨m.val + 1, by omega⟩)).angle ≤
          (791 + 2 * 1200) * hSlab P y₀ (36 / 25) := by
        calc ∑ m : Fin M, orientationDist (P.tile (chain ⟨m.val, by omega⟩)).angle
                (P.tile (chain ⟨m.val + 1, by omega⟩)).angle
            ≤ ∑ m : Fin M, (791 * volume.real (P.uncovered ∩ Rvert m) +
                1200 * volume.real (P.uncovered ∩ Rhoriz m)) :=
              Finset.sum_le_sum fun m _ => hstep m
          _ = 791 * (∑ m : Fin M, volume.real (P.uncovered ∩ Rvert m)) +
              1200 * (∑ m : Fin M, volume.real (P.uncovered ∩ Rhoriz m)) := by
              rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
          _ ≤ 791 * hSlab P y₀ (36 / 25) + 1200 * (2 * hSlab P y₀ (36 / 25)) := by gcongr
          _ = (791 + 2 * 1200) * hSlab P y₀ (36 / 25) := by ring
      linarith
    · -- Some bridge box misses every tile!
      push Not at hall_bridge
      obtain ⟨m, hmiss⟩ := hall_bridge
      have hcb_m := tile_center_bounds P (chain ⟨m.val, by omega⟩)
      have hcb_m1 := tile_center_bounds P (chain ⟨m.val + 1, by omega⟩)
      have hp_m1 := (hchain_pos ⟨m.val + 1, by omega⟩).2
      exact hbox_win (P.tile (chain ⟨m.val, by omega⟩)).center.1
        (P.tile (chain ⟨m.val + 1, by omega⟩)).center.2
        (by linarith [hcb_m.1]) (by linarith [hcb_m.2.1])
        (by linarith [hcb_m1.2.2.1]) (by linarith [hcb_m1.2.2.2]) hp_m1
        (fun j hj => by rw [hmiss j] at hj; exact Set.not_nonempty_empty hj)
  · -- Some horizontal probe box misses every tile!
    push Not at hall_probe
    obtain ⟨m, hmiss⟩ := hall_probe
    have hM_le : (M : ℝ) ≤ max 0 (a - 1 / 2 - x₀) / (5 / 2) :=
      Nat.floor_le (div_nonneg (le_max_left _ _) (by norm_num))
    have hm_le_M : ((m.val + 1 : ℕ) : ℝ) ≤ (M : ℝ) := by exact_mod_cast Nat.succ_le_of_lt m.isLt
    have hpos_M : 0 < M := lt_of_le_of_lt (Nat.zero_le m.val) m.isLt
    have hmax_eq : max 0 (a - 1 / 2 - x₀) = a - 1 / 2 - x₀ := by
      have hpos_f : (0 : ℝ) < max 0 (a - 1 / 2 - x₀) / (5 / 2) := by
        have h1 : (1 : ℝ) ≤ (M : ℝ) := by exact_mod_cast hpos_M
        linarith
      have hpos_m : 0 < max 0 (a - 1 / 2 - x₀) := by linarith
      exact max_eq_right (by by_contra h; push Not at h; rw [max_eq_left h.le] at hpos_m; linarith)
    rw [hmax_eq] at hM_le
    have hpx_hi : x₀ + ((m.val + 1 : ℕ) : ℝ) * (5 / 2) ≤ a - 1 / 2 := by
      have h1 : (M : ℝ) * (5 / 2) ≤ a - 1 / 2 - x₀ :=
        (le_div_iff₀ (by norm_num : (0 : ℝ) < 5 / 2)).mp hM_le
      nlinarith
    have hpx_lo : 1 / 100 ≤ x₀ + ((m.val + 1 : ℕ) : ℝ) * (5 / 2) := by
      have : (0 : ℝ) ≤ ((m.val + 1 : ℕ) : ℝ) := by positivity
      linarith [hcb0.1]
    exact hbox_win (x₀ + ((m.val + 1 : ℕ) : ℝ) * (5 / 2)) y₀ hpx_lo (by linarith)
      (by linarith [hcb0.2.2.1]) (by linarith [hcb0.2.2.2]) (by simp; norm_num)
      (fun i hi => by rw [hmiss i] at hi; exact Set.not_nonempty_empty hi)

/-! ## Section 5: Explicit quadratic angular energy bound (`zero compactness`) -/

/-- Integral of `hSlab P y H` over `y ∈ ℝ` equals `2 * H * P.waste` (by Tonelli). -/
private lemma integrable_and_integral_hSlab {ι : Type*} [Fintype ι] {a b H : ℝ}
    (P : Packing ι a b) (ha : 0 ≤ a) (hb : 0 ≤ b) (hH : 0 ≤ H) :
    Integrable (fun y => hSlab P y H) volume ∧
      (∫ y : ℝ, hSlab P y H) = 2 * H * P.waste := by
  classical
  have hU_meas : MeasurableSet P.uncovered :=
    (measurableSet_Icc.prod measurableSet_Icc).diff
      (MeasurableSet.iUnion fun i => (P.tile i).isClosed_closedTile.measurableSet)
  have hU_vol : volume P.uncovered = ENNReal.ofReal P.waste := P.volume_uncovered ha
  let S : Set (ℝ × Point) :=
    {z : ℝ × Point | z.2 ∈ P.uncovered ∧ z.1 - H ≤ z.2.2 ∧ z.2.2 ≤ z.1 + H}
  have hS_meas : MeasurableSet S :=
    (hU_meas.preimage measurable_snd).inter
      ((measurableSet_le (measurable_fst.sub measurable_const)
          (measurable_snd.comp measurable_snd)).inter
       (measurableSet_le (measurable_snd.comp measurable_snd)
          (measurable_fst.add measurable_const)))
  let K : ℝ × Point → ℝ≥0∞ := S.indicator (fun _ => 1)
  have hK_meas : Measurable K := measurable_const.indicator hS_meas
  have hslice_y : ∀ y : ℝ, (∫⁻ p : Point, K (y, p)) = ENNReal.ofReal (hSlab P y H) := by
    intro y
    have hfin : volume (P.uncovered ∩ (univ ×ˢ Icc (y - H) (y + H))) ≠ ⊤ := by
      refine ne_top_of_le_ne_top ?_ (measure_mono (inter_subset_left.trans sdiff_subset))
      rw [Packing.volume_rect ha]; exact ENNReal.ofReal_ne_top
    rw [hSlab, Measure.real, ENNReal.ofReal_toReal hfin]
    have heq : (fun p : Point => K (y, p)) =
        (P.uncovered ∩ (univ ×ˢ Icc (y - H) (y + H))).indicator (fun _ => 1) := by
      ext p
      have hiff : (y, p) ∈ S ↔ p ∈ P.uncovered ∩ (univ ×ˢ Icc (y - H) (y + H)) := by
        simp only [S, mem_ofPred_eq, mem_inter_iff, mem_prod, mem_univ, true_and, mem_Icc]
      by_cases hp : p ∈ P.uncovered ∩ (univ ×ˢ Icc (y - H) (y + H))
      · simp only [K, indicator_of_mem (hiff.mpr hp), indicator_of_mem hp]
      · simp only [K, indicator_of_notMem (mt hiff.mp hp), indicator_of_notMem hp]
    rw [heq, lintegral_indicator (hU_meas.inter (MeasurableSet.univ.prod measurableSet_Icc))]
    simp
  have hlint_eq : (∫⁻ y : ℝ, ENNReal.ofReal (hSlab P y H)) = ENNReal.ofReal (2 * H * P.waste) := by
    simp_rw [← hslice_y]
    have hK_ae : AEMeasurable (Function.uncurry fun y p => K (y, p)) (volume.prod volume) := by
      rw [← Measure.volume_eq_prod]
      exact hK_meas.aemeasurable
    rw [lintegral_lintegral_swap hK_ae]
    have hslice_p : ∀ p : Point, (∫⁻ y : ℝ, K (y, p)) =
        P.uncovered.indicator (fun _ => ENNReal.ofReal (2 * H)) p := by
      intro p
      by_cases hp : p ∈ P.uncovered
      · rw [indicator_of_mem hp]
        have heq : (fun y : ℝ => K (y, p)) = (Icc (p.2 - H) (p.2 + H)).indicator (fun _ => 1) := by
          ext y
          have hiff : (y, p) ∈ S ↔ y ∈ Icc (p.2 - H) (p.2 + H) := by
            simp only [S, mem_ofPred_eq, hp, true_and, mem_Icc]
            exact ⟨fun ⟨h1, h2⟩ => ⟨by linarith, by linarith⟩,
                   fun ⟨h1, h2⟩ => ⟨by linarith, by linarith⟩⟩
          by_cases hy : y ∈ Icc (p.2 - H) (p.2 + H)
          · simp only [K, indicator_of_mem (hiff.mpr hy), indicator_of_mem hy]
          · simp only [K, indicator_of_notMem (mt hiff.mp hy), indicator_of_notMem hy]
        rw [heq, lintegral_indicator measurableSet_Icc]
        simp only [lintegral_const, one_mul, Measure.restrict_apply_univ, Real.volume_Icc]
        congr 1; ring
      · rw [indicator_of_notMem hp]
        have heq : (fun y : ℝ => K (y, p)) = fun _ => 0 := by
          ext y
          have hnot : (y, p) ∉ S := fun h => hp h.1
          simp only [K, indicator_of_notMem hnot]
        rw [heq, lintegral_zero]
    simp_rw [hslice_p]
    rw [lintegral_indicator hU_meas, lintegral_const, Measure.restrict_apply_univ, hU_vol,
      ← ENNReal.ofReal_mul (by positivity)]
  have hmeas_hSlab : Measurable (fun y => hSlab P y H) := by
    have hm1 : Measurable (fun y => ∫⁻ p : Point, K (y, p)) := hK_meas.lintegral_prod_right'
    have heq : (fun y => hSlab P y H) = fun y => (∫⁻ p : Point, K (y, p)).toReal := by
      ext y
      rw [hslice_y y, ENNReal.toReal_ofReal (show 0 ≤ hSlab P y H from ENNReal.toReal_nonneg)]
    rw [heq]
    exact hm1.ennreal_toReal
  have hint : Integrable (fun y => hSlab P y H) volume := by
    refine ⟨hmeas_hSlab.aestronglyMeasurable, ?_⟩
    change (∫⁻ y : ℝ, ‖hSlab P y H‖ₑ) < ⊤
    have hnorm : ∀ y : ℝ, ‖hSlab P y H‖ₑ = ENNReal.ofReal (hSlab P y H) := fun y =>
      Real.eNorm_eq_ofReal (show 0 ≤ hSlab P y H from ENNReal.toReal_nonneg)
    simp_rw [hnorm, hlint_eq]
    exact ENNReal.ofReal_lt_top
  refine ⟨hint, ?_⟩
  have hnn : 0 ≤ 2 * H * P.waste := mul_nonneg (by positivity) (P.waste_nonneg ha hb)
  have h1 := ofReal_integral_eq_lintegral_ofReal hint (ae_of_all _ fun _ => ENNReal.toReal_nonneg)
  rw [hlint_eq] at h1
  exact (ENNReal.ofReal_eq_ofReal_iff (integral_nonneg fun _ => ENNReal.toReal_nonneg) hnn).mp h1

/-- **Explicit quadratic angular energy bound (zero compactness):**
For every packing `P : Packing ι a b` with `0 ≤ a` and `0 ≤ b`,
```
  P.angularEnergy ≤ 235300000 * P.waste ^ 2.
``` -/
theorem angularEnergy_le_explicit_sq {ι : Type*} [Fintype ι] {a b : ℝ}
    (P : Packing ι a b) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    P.angularEnergy ≤ 235300000 * P.waste ^ 2 := by
  let row (y : ℝ) : ℝ := 3567 * hSlab P y (43 / 20)
  let col (x : ℝ) : ℝ := 3567 * vSlab P x (43 / 20)
  have hrow_int := integrable_and_integral_hSlab P ha hb (by norm_num : (0 : ℝ) ≤ 43 / 20)
  have hcol_int :=
    integrable_and_integral_hSlab (swapPacking P) hb ha (by norm_num : (0 : ℝ) ≤ 43 / 20)
  have hcol_eq : col = fun x => 3567 * hSlab (swapPacking P) x (43 / 20) := by
    ext x; simp only [col, hSlab_swap]
  have hfin_h : ∀ y : ℝ, volume (P.uncovered ∩ (univ ×ˢ Icc (y - 43 / 20) (y + 43 / 20))) ≠ ⊤ := by
    intro y
    refine ne_top_of_le_ne_top ?_ (measure_mono (inter_subset_left.trans sdiff_subset))
    rw [Packing.volume_rect ha]; exact ENNReal.ofReal_ne_top
  have hfin_v : ∀ x : ℝ, volume (P.uncovered ∩ (Icc (x - 43 / 20) (x + 43 / 20) ×ˢ univ)) ≠ ⊤ := by
    intro x
    refine ne_top_of_le_ne_top ?_ (measure_mono (inter_subset_left.trans sdiff_subset))
    rw [Packing.volume_rect ha]; exact ENNReal.ofReal_ne_top
  have hrow_dom : ∀ i (p : Point), p ∈ (P.tile i).openTile → (P.tile i).inclination ≤ row p.2 := by
    intro i p hp
    have h71 := inv_sqrt_two_lt
    have hsub_p := (closedTile_abs_sub_le (P.tile i) ((P.tile i).openTile_subset_closedTile hp)).2
    rcases abs_le.mp hsub_p with ⟨hp1, hp2⟩
    have hinc := inclination_le_hSlab P i
    have hslab_mono : hSlab P (P.tile i).center.2 (36 / 25) ≤ hSlab P p.2 (43 / 20) := by
      refine measureReal_mono (inter_subset_inter_right _ (prod_mono Subset.rfl ?_)) (hfin_h p.2)
      exact Icc_subset_Icc (by linarith) (by linarith)
    exact hinc.trans (mul_le_mul_of_nonneg_left hslab_mono (by norm_num))
  have hcol_dom : ∀ i (p : Point), p ∈ (P.tile i).openTile → (P.tile i).inclination ≤ col p.1 := by
    intro i p hp
    have h71 := inv_sqrt_two_lt
    have hsub_p := (closedTile_abs_sub_le (P.tile i) ((P.tile i).openTile_subset_closedTile hp)).1
    rcases abs_le.mp hsub_p with ⟨hp1, hp2⟩
    have hinc := inclination_le_hSlab (swapPacking P) i
    rw [show ((swapPacking P).tile i).inclination = (P.tile i).inclination from
        swapTile_inclination _,
      show ((swapPacking P).tile i).center.2 = (P.tile i).center.1 from rfl, hSlab_swap] at hinc
    have hslab_mono : vSlab P (P.tile i).center.1 (36 / 25) ≤ vSlab P p.1 (43 / 20) := by
      refine measureReal_mono (inter_subset_inter_right _ (prod_mono ?_ Subset.rfl)) (hfin_v p.1)
      exact Icc_subset_Icc (by linarith) (by linarith)
    exact hinc.trans (mul_le_mul_of_nonneg_left hslab_mono (by norm_num))
  have hprod := P.angularEnergy_le_projection_product col row
    (by rw [hcol_eq]; exact hcol_int.1.const_mul 3567)
    (hrow_int.1.const_mul 3567)
    (fun _ => mul_nonneg (by norm_num) ENNReal.toReal_nonneg)
    (fun _ => mul_nonneg (by norm_num) ENNReal.toReal_nonneg)
    hcol_dom hrow_dom
  have hint_row : (∫ y, row y) = 3567 * (2 * (43 / 20) * P.waste) := by
    simp only [row, integral_const_mul, hrow_int.2]
  have hint_col : (∫ x, col x) = 3567 * (2 * (43 / 20) * P.waste) := by
    rw [hcol_eq, integral_const_mul, hcol_int.2]
    have hw : (swapPacking P).waste = P.waste := by simp [Packing.waste, mul_comm]
    rw [hw]
  rw [hint_col, hint_row] at hprod
  have hcoeff : (3567 * (2 * (43 / 20) * P.waste)) * (3567 * (2 * (43 / 20) * P.waste)) =
      (3567 * (43 / 10)) ^ 2 * P.waste ^ 2 := by ring
  rw [hcoeff] at hprod
  have hnum : ((3567 * (43 / 10) : ℝ) ^ 2) ≤ 235300000 := by norm_num
  exact hprod.trans (mul_le_mul_of_nonneg_right hnum (sq_nonneg _))

/-! ## Section 6: Explicit Tier 1 (`(1/2600) m^(1/3) k^(-2/3)`, zero compactness) -/

/-- **Explicit Tier 1 just-above-an-integer lower bound (zero compactness):**
For all integers `k ≥ 1` and `1 ≤ m ≤ k`,
```
  (1 / 2600) * m ^ (1 / 3) * k ^ (-(2 / 3)) ≤ minimumSide (k ^ 2 + m) - k.
``` -/
theorem minimumSide_extra_explicit_coarse {k m : ℕ}
    (hk : 1 ≤ k) (hm : 1 ≤ m) (hmk : m ≤ k) :
    (1 / 2600 : ℝ) * (m : ℝ) ^ (1 / 3 : ℝ) * (k : ℝ) ^ (-(2 / 3) : ℝ) ≤
      minimumSide (k ^ 2 + m) - (k : ℝ) := by
  have hkpos : (0 : ℝ) < k := by exact_mod_cast (by omega : 0 < k)
  have hmpos : (0 : ℝ) < m := by exact_mod_cast (by omega : 0 < m)
  have hk1 : (1 : ℝ) ≤ k := by exact_mod_cast hk
  have hmkR : (m : ℝ) ≤ k := by exact_mod_cast hmk
  obtain ⟨hs_nn, ⟨P0⟩⟩ := minimumSide_attained (k ^ 2 + m)
  set s := minimumSide (k ^ 2 + m)
  set ε := s - (k : ℝ)
  have hε0 : 0 ≤ ε := by
    have hsq : (k : ℝ) ^ 2 ≤ s ^ 2 := by
      have hcard := P0.card_le_area hs_nn hs_nn
      simp only [Fintype.card_fin, Nat.cast_add, Nat.cast_pow] at hcard
      nlinarith
    have hk_le_s : (k : ℝ) ≤ s := by nlinarith [hs_nn, hkpos]
    linarith
  have hs_eq : s = (k : ℝ) + ε := by ring
  let P : Packing (Fin (k ^ 2 + m)) ((k : ℝ) + ε) ((k : ℝ) + ε) := hs_eq ▸ P0
  by_cases hεhalf : ε ≤ 1 / 2
  · have hbal := extra_add_nonSlitWaste_le_angularEnergy hε0 hεhalf P
    have hns0 : 0 ≤ nonSlitWaste P ε := ENNReal.toReal_nonneg
    have hside : 0 ≤ (k : ℝ) + ε := by linarith
    have hE0 : 0 ≤ P.waste := P.waste_nonneg hside hside
    have hE_le : P.waste ≤ 3 * (k : ℝ) * ε := by
      have hm1 : (1 : ℝ) ≤ m := by exact_mod_cast hm
      change ((k : ℝ) + ε) * ((k : ℝ) + ε) - (Fintype.card (Fin (k ^ 2 + m)) : ℝ) ≤ 3 * k * ε
      simp only [Fintype.card_fin, Nat.cast_add, Nat.cast_pow]
      nlinarith
    have hE_sq : P.waste ^ 2 ≤ (3 * k * ε) ^ 2 := by nlinarith
    have hA : P.angularEnergy ≤ 235300000 * P.waste ^ 2 :=
      angularEnergy_le_explicit_sq P hside hside
    have hm_le : (m : ℝ) ≤ (72 * 235300000 : ℝ) * (k : ℝ) ^ 2 * ε ^ 3 := by
      calc (m : ℝ)
          ≤ (m : ℝ) + nonSlitWaste P ε := by linarith
        _ ≤ 8 * ε * P.angularEnergy := hbal
        _ ≤ 8 * ε * (235300000 * P.waste ^ 2) := by gcongr
        _ ≤ 8 * ε * (235300000 * (3 * k * ε) ^ 2) := by gcongr
        _ = (72 * 235300000 : ℝ) * (k : ℝ) ^ 2 * ε ^ 3 := by ring
    have h2600 : (72 * 235300000 : ℝ) ≤ (2600 : ℝ) ^ 3 := by norm_num
    have hm_le' : (m : ℝ) ≤ ((2600 : ℝ) * (k : ℝ) ^ (2 / 3 : ℝ) * ε) ^ (3 : ℝ) := by
      have hrhs : ((2600 : ℝ) * (k : ℝ) ^ (2 / 3 : ℝ) * ε) ^ (3 : ℝ) =
          (2600 : ℝ) ^ 3 * (k : ℝ) ^ 2 * ε ^ 3 := by
        rw [Real.mul_rpow (by positivity) hε0,
          Real.mul_rpow (by norm_num) (Real.rpow_nonneg hkpos.le _),
          ← Real.rpow_mul hkpos.le,
          show (2 / 3 : ℝ) * 3 = 2 by norm_num,
          show (2600 : ℝ) ^ (3 : ℝ) = (2600 : ℝ) ^ (3 : ℕ) by norm_cast,
          show (k : ℝ) ^ (2 : ℝ) = (k : ℝ) ^ (2 : ℕ) by norm_cast,
          show ε ^ (3 : ℝ) = ε ^ (3 : ℕ) by norm_cast]
      rw [hrhs]
      exact hm_le.trans (mul_le_mul_of_nonneg_right
        (mul_le_mul_of_nonneg_right h2600 (sq_nonneg _)) (pow_nonneg hε0 3))
    have hpow := Real.rpow_le_rpow hmpos.le hm_le' (by norm_num : (0 : ℝ) ≤ 1 / 3)
    rw [← Real.rpow_mul (by positivity),
      show (3 : ℝ) * (1 / 3) = 1 by norm_num, Real.rpow_one] at hpow
    have hcancel : (k : ℝ) ^ (2 / 3 : ℝ) * (k : ℝ) ^ (-(2 / 3) : ℝ) = 1 := by
      rw [← Real.rpow_add hkpos]; norm_num
    calc (1 / 2600 : ℝ) * (m : ℝ) ^ (1 / 3 : ℝ) * (k : ℝ) ^ (-(2 / 3) : ℝ)
        ≤ (1 / 2600 : ℝ) * (2600 * (k : ℝ) ^ (2 / 3 : ℝ) * ε) * (k : ℝ) ^ (-(2 / 3) : ℝ) := by
          gcongr
      _ = ((k : ℝ) ^ (2 / 3 : ℝ) * (k : ℝ) ^ (-(2 / 3) : ℝ)) * ε := by ring
      _ = ε := by rw [hcancel, one_mul]
  · have hmk_pow : (m : ℝ) ^ (1 / 3 : ℝ) * (k : ℝ) ^ (-(2 / 3) : ℝ) ≤ 1 := by
      have h1 : (m : ℝ) ^ (1 / 3 : ℝ) ≤ (k : ℝ) ^ (1 / 3 : ℝ) :=
        Real.rpow_le_rpow hmpos.le hmkR (by norm_num)
      calc (m : ℝ) ^ (1 / 3 : ℝ) * (k : ℝ) ^ (-(2 / 3) : ℝ)
          ≤ (k : ℝ) ^ (1 / 3 : ℝ) * (k : ℝ) ^ (-(2 / 3) : ℝ) := by gcongr
        _ = (k : ℝ) ^ (-(1 / 3) : ℝ) := by rw [← Real.rpow_add hkpos]; norm_num
        _ ≤ 1 := Real.rpow_le_one_of_one_le_of_nonpos hk1 (by norm_num)
    calc (1 / 2600 : ℝ) * (m : ℝ) ^ (1 / 3 : ℝ) * (k : ℝ) ^ (-(2 / 3) : ℝ)
        = (1 / 2600 : ℝ) * ((m : ℝ) ^ (1 / 3 : ℝ) * (k : ℝ) ^ (-(2 / 3) : ℝ)) := by ring
      _ ≤ (1 / 2600 : ℝ) * 1 := mul_le_mul_of_nonneg_left hmk_pow (by norm_num)
      _ ≤ ε := by linarith

/-! ## Section 7: Bonus explicit Roth–Vaughan (`W(k + 1/2) ≥ √k / 28000`, zero compactness) -/

/-- Exact Fourier mode bound on a single tile: `‖∫_{q.openTile} e^{2π i x}‖ ≤ q.inclination ^ 2`. -/
private lemma norm_integral_planeMode_one_zero_le_sq (q : UnitSquare) :
    ‖∫ p in q.openTile, Fourier.planeMode 1 0 p‖ ≤ q.inclination ^ 2 := by
  have hcont : ContDiff ℝ 2 (fun _ : Point => (1 : ℂ)) := contDiff_const
  have hid := Fourier.tile_mode_identity q 1 0 (ψ := fun _ => 1) hcont
  have hdir0 :
      ∀ (v : Point) (p : Point), Fourier.directional v (fun _ : Point => (1 : ℂ)) p = 0 := by
    intro v p; simp [Fourier.directional]
  have hdir0' :
      ∀ (v : Point) (p : Point), Fourier.directional v (fun _ : Point => (0 : ℂ)) p = 0 := by
    intro v p; simp [Fourier.directional]
  simp only [one_mul, hdir0, mul_zero, integral_zero, sub_zero] at hid
  have hW0 : ∀ p, Fourier.directional (Fourier.secondAxis q.signedAngle)
      (Fourier.directional (Fourier.firstAxis q.signedAngle) (fun _ : Point => (1 : ℂ))) p = 0 := by
    intro p
    have heq : Fourier.directional (Fourier.firstAxis q.signedAngle) (fun _ : Point => (1 : ℂ)) =
        fun _ => 0 := funext (hdir0 _)
    rw [heq]; exact hdir0' _ p
  simp only [hW0, mul_zero, integral_zero, add_zero] at hid
  have hvol : (∫ _p in q.openTile, (1 : ℂ)) = 1 := by
    rw [setIntegral_const, Complex.real_smul, mul_one, Measure.real, q.volume_openTile]
    simp
  rw [hvol, mul_one] at hid
  rw [hid, norm_mul, Fourier.norm_planeMode, one_mul, norm_mul,
    Fourier.modeMean_eq_sinc, Fourier.modeMean_eq_sinc,
    Complex.norm_real, Complex.norm_real, Real.norm_eq_abs, Real.norm_eq_abs]
  have hfreq1 : Fourier.rotatedFrequency 1 0 q.signedAngle = Real.cos q.signedAngle := by
    simp [Fourier.rotatedFrequency]
  rw [hfreq1]
  have hfac2 : |Real.sinc (Real.pi * Fourier.rotatedFrequency 0 1 (-q.signedAngle))| ≤ 1 :=
    Real.abs_sinc_le_one _
  set α := q.inclination
  have hα0 : 0 ≤ α := q.inclination_nonneg
  have hα1 : α ≤ Real.pi / 4 := q.inclination_le
  have hcos_eq : Real.cos q.signedAngle = Real.cos α := by
    have habs : |q.signedAngle| = α := q.abs_signedAngle
    rw [← Real.cos_abs q.signedAngle, habs]
  rw [hcos_eq]
  have hcos_pos : 0 < Real.cos α :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
  have hpi_cos_ne : Real.pi * Real.cos α ≠ 0 := mul_ne_zero Real.pi_ne_zero hcos_pos.ne'
  have hfac1 : |Real.sinc (Real.pi * Real.cos α)| ≤ α ^ 2 := by
    rw [Real.sinc_of_ne_zero hpi_cos_ne, abs_div, abs_of_pos (mul_pos Real.pi_pos hcos_pos)]
    have hsin_eq : |Real.sin (Real.pi * Real.cos α)| =
        |Real.sin (Real.pi * (1 - Real.cos α))| := by
      have : Real.pi * (1 - Real.cos α) = Real.pi - Real.pi * Real.cos α := by ring
      rw [this, Real.sin_pi_sub]
    rw [hsin_eq]
    calc |Real.sin (Real.pi * (1 - Real.cos α))| / (Real.pi * Real.cos α)
        ≤ |Real.pi * (1 - Real.cos α)| / (Real.pi * Real.cos α) :=
          div_le_div_of_nonneg_right Real.abs_sin_le_abs (mul_pos Real.pi_pos hcos_pos).le
      _ = (Real.pi * (1 - Real.cos α)) / (Real.pi * Real.cos α) := by
          rw [abs_of_nonneg (mul_nonneg Real.pi_pos.le (sub_nonneg.mpr (Real.cos_le_one α)))]
      _ = 1 / Real.cos α - 1 := by field_simp [Real.pi_ne_zero, hcos_pos.ne']
      _ ≤ α ^ 2 := inv_cos_sub_one_le_sq hα0 hα1
  calc |Real.sinc (Real.pi * Real.cos α)| *
        |Real.sinc (Real.pi * Fourier.rotatedFrequency 0 1 (-q.signedAngle))|
      ≤ α ^ 2 * 1 := mul_le_mul hfac1 hfac2 (abs_nonneg _) (sq_nonneg _)
    _ = α ^ 2 := mul_one _

/-- **Explicit Roth–Vaughan lower bound at every half-integer side (zero compactness):**
For every integer `k ≥ 1`,
```
  (1 / 28000) * k ^ (1 / 2) ≤ minimumWaste (k + 1 / 2).
``` -/
theorem minimumWaste_halfInteger_explicit_sqrt (k : ℕ) (hk : 1 ≤ k) :
    (1 / 28000 : ℝ) * (k : ℝ) ^ (1 / 2 : ℝ) ≤ minimumWaste ((k : ℝ) + 1 / 2) := by
  set x : ℝ := (k : ℝ) + 1 / 2
  have hx_pos : 0 < x := by positivity
  have hx_nn : 0 ≤ x := hx_pos.le
  obtain ⟨P⟩ := packingNumber_attained x x
  have hwaste_eq : P.waste = minimumWaste x := by
    simp [Packing.waste, minimumWaste]
  rw [← hwaste_eq]
  have hE_nn : 0 ≤ P.waste := P.waste_nonneg hx_nn hx_nn
  -- Integrate `planeMode 1 0` over `rect x x`.
  have hrect_int : (∫ p in rect x x, Fourier.planeMode 1 0 p) =
      (x : ℂ) * (∫ t in (0 : ℝ)..x, Fourier.mode 1 t) := by
    have hcont : Continuous (Fourier.planeMode 1 0) := Fourier.continuous_planeMode 1 0
    have hint : IntegrableOn (Fourier.planeMode 1 0) (rect x x) :=
      hcont.continuousOn.integrableOn_compact (isCompact_Icc.prod isCompact_Icc)
    rw [rect, Measure.volume_eq_prod, setIntegral_prod _ hint]
    have hmode0 : ∀ y : ℝ, Fourier.mode (0 : ℤ) y = 1 := by
      intro y; simp [Fourier.mode, gridPhase]
    have hinner : ∀ u : ℝ, (∫ y in Icc 0 x, Fourier.planeMode 1 0 (u, y)) =
        (x : ℂ) * Fourier.mode (1 : ℝ) u := by
      intro u
      simp only [Fourier.planeMode, hmode0, one_mul, setIntegral_const, Measure.real,
        Real.volume_Icc, sub_zero, ENNReal.toReal_ofReal hx_nn, Complex.real_smul, Int.cast_one]
    simp_rw [hinner]
    rw [integral_const_mul, intervalIntegral.integral_of_le hx_nn,
      integral_Icc_eq_integral_Ioo, integral_Ioc_eq_integral_Ioo]
  have hmode_x : Fourier.mode (1 : ℝ) x = -1 := by
    have hx_half : x = halfSide k := by simp [x, halfSide]
    rw [Fourier.mode, one_mul, hx_half, gridPhase_halfSide]
  have hmode_0 : Fourier.mode (1 : ℝ) 0 = 1 := by
    simp [Fourier.mode, gridPhase]
  have hrect_norm : ‖∫ p in rect x x, Fourier.planeMode 1 0 p‖ = x / Real.pi := by
    rw [hrect_int, Fourier.integral_mode_eq (by norm_num : (1 : ℝ) ≠ 0), hmode_x, hmode_0,
      norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hx_pos, norm_div]
    have hnum : ‖(-1 : ℂ) - 1‖ = 2 := by
      rw [show (-1 : ℂ) - 1 = (-2 : ℝ) by push_cast; ring, Complex.norm_real, Real.norm_eq_abs]
      norm_num
    have hden : ‖Fourier.frequency 1‖ = 2 * Real.pi := by
      simp [Fourier.frequency, Real.norm_eq_abs, abs_of_pos Real.pi_pos]
    rw [hnum, hden]
    field_simp [Real.pi_ne_zero]
  -- Split `∫_{rect x x} = ∑_i ∫_{openTile i} + ∫_{openUncovered}`.
  have hcont : Continuous (Fourier.planeMode 1 0) := Fourier.continuous_planeMode 1 0
  have hint_rect : IntegrableOn (Fourier.planeMode 1 0) (rect x x) :=
    hcont.continuousOn.integrableOn_compact (isCompact_Icc.prod isCompact_Icc)
  set Uopen : Set Point := rect x x \ ⋃ i, (P.tile i).openTile
  have hUopen_meas : MeasurableSet Uopen :=
    (measurableSet_Icc.prod measurableSet_Icc).diff
      (MeasurableSet.iUnion fun i => (P.tile i).isOpen_openTile.measurableSet)
  have hopen_sub_rect : ∀ i, (P.tile i).openTile ⊆ rect x x :=
    fun i => (P.openTile_subset i).trans (prod_mono Ioo_subset_Icc_self Ioo_subset_Icc_self)
  have hcov_sub : (⋃ i, (P.tile i).openTile) ⊆ rect x x := iUnion_subset hopen_sub_rect
  have hpart : (∫ p in rect x x, Fourier.planeMode 1 0 p) =
      (∑ i, ∫ p in (P.tile i).openTile, Fourier.planeMode 1 0 p) +
      (∫ p in Uopen, Fourier.planeMode 1 0 p) := by
    have hunion : rect x x = (⋃ i, (P.tile i).openTile) ∪ Uopen :=
      (union_sdiff_cancel hcov_sub).symm
    have hdisj_u : Disjoint (⋃ i, (P.tile i).openTile) Uopen := disjoint_sdiff_self_right
    have h1 : (∫ p in rect x x, Fourier.planeMode 1 0 p) =
        (∫ p in ⋃ i, (P.tile i).openTile, Fourier.planeMode 1 0 p) +
        (∫ p in Uopen, Fourier.planeMode 1 0 p) := by
      conv_lhs => rw [hunion]
      exact setIntegral_union hdisj_u hUopen_meas
        (hint_rect.mono_set hcov_sub) (hint_rect.mono_set sdiff_subset)
    rw [h1]
    congr 1
    have hU_fin :
        (⋃ i, (P.tile i).openTile) = ⋃ i ∈ (Finset.univ : Finset _), (P.tile i).openTile := by
      simp
    rw [hU_fin, integral_biUnion_finset Finset.univ
      (fun i _ => (P.tile i).isOpen_openTile.measurableSet)
      (fun i _ j _ hne => P.disjoint hne)
      (fun i _ => hint_rect.mono_set (hopen_sub_rect i))]
  have hUopen_vol : volume.real Uopen = P.waste := by
    have h1 := volume_openUncovered_eq P univ
    simp only [inter_univ] at h1
    rw [Measure.real, h1, P.volume_uncovered hx_nn,
      ENNReal.toReal_ofReal (P.waste_nonneg hx_nn hx_nn)]
  have hU_bound : ‖∫ p in Uopen, Fourier.planeMode 1 0 p‖ ≤ P.waste := by
    calc ‖∫ p in Uopen, Fourier.planeMode 1 0 p‖
        ≤ ∫ p in Uopen, ‖Fourier.planeMode 1 0 p‖ := norm_integral_le_integral_norm _
      _ = ∫ _p in Uopen, (1 : ℝ) :=
          setIntegral_congr_fun hUopen_meas (fun p _ => Fourier.norm_planeMode 1 0 p)
      _ = volume.real Uopen := by rw [setIntegral_const, smul_eq_mul, mul_one]
      _ = P.waste := hUopen_vol
  have hbal : x / Real.pi ≤ P.angularEnergy + P.waste := by
    rw [← hrect_norm, hpart]
    calc ‖(∑ i, ∫ p in (P.tile i).openTile, Fourier.planeMode 1 0 p) +
            ∫ p in Uopen, Fourier.planeMode 1 0 p‖
        ≤ ‖∑ i, ∫ p in (P.tile i).openTile, Fourier.planeMode 1 0 p‖ +
            ‖∫ p in Uopen, Fourier.planeMode 1 0 p‖ := norm_add_le _ _
      _ ≤ (∑ i, ‖∫ p in (P.tile i).openTile, Fourier.planeMode 1 0 p‖) + P.waste :=
          add_le_add (norm_sum_le _ _) hU_bound
      _ ≤ (∑ i, (P.tile i).inclination ^ 2) + P.waste := by
          gcongr with i
          exact norm_integral_planeMode_one_zero_le_sq _
      _ = P.angularEnergy + P.waste := rfl
  have hquad : x / Real.pi ≤ 235300000 * P.waste ^ 2 + P.waste := by
    have hA := angularEnergy_le_explicit_sq P hx_nn hx_nn
    linarith only [hbal, hA]
  -- Close by contradiction: if `P.waste < (1/28000) * k^(1/2)`, RHS `< 0.301 * k < k/π < x/π`.
  by_contra hlt
  push Not at hlt
  have hk1 : (1 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hk
  have hk_sqrt_le : (k : ℝ) ^ (1 / 2 : ℝ) ≤ (k : ℝ) := by
    have h1 : (k : ℝ) ^ (1 / 2 : ℝ) ≤ (k : ℝ) ^ (1 : ℝ) :=
      Real.rpow_le_rpow_of_exponent_le hk1 (by norm_num)
    simpa using h1
  have hE_sq : P.waste ^ 2 ≤ ((1 / 28000 : ℝ) * (k : ℝ) ^ (1 / 2 : ℝ)) ^ 2 := by
    nlinarith [hE_nn]
  have hrpow_sq : ((k : ℝ) ^ (1 / 2 : ℝ)) ^ 2 = (k : ℝ) := by
    rw [show ((k : ℝ) ^ (1 / 2 : ℝ)) ^ 2 = ((k : ℝ) ^ (1 / 2 : ℝ)) ^ (2 : ℝ) by norm_cast,
      ← Real.rpow_mul (by positivity), show (1 / 2 : ℝ) * 2 = 1 by norm_num, Real.rpow_one]
  have hE_sq' : P.waste ^ 2 ≤ (1 / 28000 : ℝ) ^ 2 * (k : ℝ) := by
    calc P.waste ^ 2 ≤ ((1 / 28000 : ℝ) * (k : ℝ) ^ (1 / 2 : ℝ)) ^ 2 := hE_sq
      _ = (1 / 28000 : ℝ) ^ 2 * ((k : ℝ) ^ (1 / 2 : ℝ)) ^ 2 := by ring
      _ = (1 / 28000 : ℝ) ^ 2 * (k : ℝ) := by rw [hrpow_sq]
  have hrhs_lt : 235300000 * P.waste ^ 2 + P.waste < (31 / 100 : ℝ) * (k : ℝ) := by
    nlinarith [hE_sq', hlt, hk_sqrt_le, hk1]
  have hlhs_gt : (31 / 100 : ℝ) * (k : ℝ) < x / Real.pi := by
    have hpi : Real.pi < 315 / 100 := by linarith [Real.pi_lt_d2]
    rw [lt_div_iff₀ Real.pi_pos]
    dsimp only [x]
    nlinarith [hk1, Real.pi_pos]
  linarith

end AboveInt
