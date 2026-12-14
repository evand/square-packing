module

public import SquarePacking.WastedSpace.AboveInteger
public import SquarePacking.Geometry.RealExteriorGrid
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Periodic
import Mathlib.MeasureTheory.Function.Floor
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Sharp signed tile bound for the periodic extra-square test

We prove Theorem 1 from `public/notes/above-integer-lower-bounds-2026-12-13.md`:
for every unit square `q` and every `ε ∈ [0, 1)`,
```
  1 - ∫ p in q.closedTile, extraSquareTest ε p ≤
    2 * ε * (1 / cos q.inclination - 1) / (1 - ε) ^ 2.
```
In particular, for `ε ∈ [0, 1/2]`, `1 - ∫_q W_ε ≤ 8 * ε * q.inclination ^ 2`.
Combined with `exists_realPacking_angularEnergy_bound`, this immediately yields
`minimumSide (k ^ 2 + m) - k ≥ c * m ^ (1/3) * k ^ (-2/3)` without Fourier rigidity.
-/

@[expose] public section
noncomputable section

open Set MeasureTheory
open scoped ENNReal

namespace AboveInt

open SquarePacking SquarePacking.WastedSpace

/-! ## Section 1: Elementary trigonometric inequalities -/

/-- On `[0, π/4]`, `1 / cos θ - 1 ≤ θ ^ 2`. -/
theorem inv_cos_sub_one_le_sq {θ : ℝ} (hθ0 : 0 ≤ θ) (hθ1 : θ ≤ Real.pi / 4) :
    1 / Real.cos θ - 1 ≤ θ ^ 2 := by
  have hcos_pos : 0 < Real.cos θ :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
  have hcos_lb : 1 - θ ^ 2 / 2 ≤ Real.cos θ := Real.one_sub_sq_div_two_le_cos
  have hθsq : θ ^ 2 ≤ 1 := by
    have hpi : Real.pi < 4 := Real.pi_lt_four
    nlinarith
  rw [div_sub_one hcos_pos.ne', div_le_iff₀ hcos_pos]
  nlinarith [sq_nonneg θ]

/-- Key algebraic inequality for the overlap core cancellation:
for `θ ∈ (0, π/4]`, `(cos θ + sin θ - 1) / 2 ≤ (1 - cos θ) / (sin θ * cos θ)`. -/
private theorem overlap_core_trig_ineq {θ : ℝ} (hθ0 : 0 < θ) (hθ1 : θ ≤ Real.pi / 4) :
    (Real.cos θ + Real.sin θ - 1) / 2 ≤
      (1 - Real.cos θ) / (Real.sin θ * Real.cos θ) := by
  have hsin : 0 < Real.sin θ := Real.sin_pos_of_pos_of_lt_pi hθ0 (by linarith [Real.pi_pos])
  have hcos : 0 < Real.cos θ :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
  have hcos1 : Real.cos θ ≤ 1 := Real.cos_le_one θ
  have hpyth := Real.sin_sq_add_cos_sq θ
  have h1 : 0 ≤ Real.sin θ * Real.cos θ := mul_nonneg hsin.le hcos.le
  have h2 : 0 ≤ Real.sin θ * Real.cos θ * (1 - Real.cos θ) :=
    mul_nonneg h1 (sub_nonneg.mpr hcos1)
  have h3 : 0 ≤ Real.sin θ ^ 2 * (1 - Real.cos θ) :=
    mul_nonneg (sq_nonneg _) (sub_nonneg.mpr hcos1)
  rw [div_le_div_iff₀ (by norm_num : (0 : ℝ) < 2) (mul_pos hsin hcos)]
  nlinarith

private theorem sin_le_cos_of_le_pi_div_four {θ : ℝ} (hθ0 : 0 ≤ θ) (hθ1 : θ ≤ Real.pi / 4) :
    Real.sin θ ≤ Real.cos θ := by
  have h := Real.sin_le_sin_of_le_of_le_pi_div_two (by linarith [Real.pi_pos])
    (by linarith [Real.pi_pos]) (by linarith : θ ≤ Real.pi / 2 - θ)
  rwa [Real.sin_pi_div_two_sub] at h

private theorem cos_add_sin_gt_one {θ : ℝ} (hθ0 : 0 < θ) (hθ1 : θ ≤ Real.pi / 4) :
    1 < Real.cos θ + Real.sin θ := by
  have hsin : 0 < Real.sin θ := Real.sin_pos_of_pos_of_lt_pi hθ0 (by linarith [Real.pi_pos])
  have hcos : 0 < Real.cos θ :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
  have hpyth := Real.sin_sq_add_cos_sq θ
  nlinarith [mul_pos hsin hcos]

private theorem cos_add_sin_lt_two (θ : ℝ) : Real.cos θ + Real.sin θ < 2 := by
  have hpyth := Real.sin_sq_add_cos_sq θ
  nlinarith [sq_nonneg (Real.cos θ - Real.sin θ)]

/-! ## Section 2: Symmetries reducing to `0 ≤ q.angle ≤ π/4` -/

private theorem closedTile_add_zsmul_half_pi (c : Point) (α : ℝ) (m : ℤ) :
    (UnitSquare.mk c (α + m * (Real.pi / 2))).closedTile = (UnitSquare.mk c α).closedTile := by
  have hsub (β : ℝ) :
      (UnitSquare.mk c (β - Real.pi / 2)).closedTile = (UnitSquare.mk c β).closedTile := by
    have h := UnitSquare.closedTile_add_quarter_turn (UnitSquare.mk c (β - Real.pi / 2))
    have heq : (β - Real.pi / 2) + Real.pi / 2 = β := by ring
    simpa [heq] using h.symm
  induction m with
  | zero => simp
  | succ n ih =>
    have h1 : α + ((n + 1 : ℤ) : ℝ) * (Real.pi / 2) =
        (α + (n : ℝ) * (Real.pi / 2)) + Real.pi / 2 := by push_cast; ring
    rw [h1]
    exact (UnitSquare.closedTile_add_quarter_turn ⟨c, α + (n : ℝ) * (Real.pi / 2)⟩).trans ih
  | pred n ih =>
    have h1 : α + ((-n - 1 : ℤ) : ℝ) * (Real.pi / 2) =
        (α + ((-n : ℤ) : ℝ) * (Real.pi / 2)) - Real.pi / 2 := by push_cast; ring
    rw [h1]
    exact (hsub _).trans ih

private theorem exists_angle_mem_Icc_neg_pi_div_four (q : UnitSquare) :
    ∃ φ : ℝ, |φ| = q.inclination ∧
      (UnitSquare.mk q.center φ).closedTile = q.closedTile := by
  let a : Real.Angle := (4 * q.angle : ℝ)
  let φ : ℝ := a.toReal / 4
  have hcoe : ((4 * φ : ℝ) : Real.Angle) = ((4 * q.angle : ℝ) : Real.Angle) := by
    have : 4 * φ = a.toReal := by dsimp [φ]; ring
    rw [this, Real.Angle.coe_toReal]
  obtain ⟨k, hk⟩ := Real.Angle.angle_eq_iff_two_pi_dvd_sub.mp hcoe.symm
  refine ⟨φ, ?_, ?_⟩
  · simp only [φ, UnitSquare.inclination, abs_div, abs_of_pos (by norm_num : (0 : ℝ) < 4), a]
  · have hq : q.angle = φ + (k : ℝ) * (Real.pi / 2) := by
      have : 4 * q.angle - 4 * φ = k * (2 * Real.pi) := by simpa [mul_comm] using hk
      linarith
    have htile := closedTile_add_zsmul_half_pi q.center φ k
    have hq_mk : q = UnitSquare.mk q.center (φ + (k : ℝ) * (Real.pi / 2)) := by
      cases q; simp only [UnitSquare.mk.injEq, true_and]; exact hq
    rw [hq_mk]
    exact htile.symm

/-- Reflection `x ↦ 1 + ε - x` preserves `retainedWeight ε` outside a countable (null) set. -/
private theorem retainedWeight_reflect_ae {ε : ℝ} (hε : 0 ≤ ε) (hε' : ε < 1) :
    ∀ᵐ x : ℝ, retainedWeight ε (1 + ε - x) = retainedWeight ε x := by
  have hnull : volume ((⋃ n : ℤ, ({(n : ℝ)} : Set ℝ)) ∪
      (⋃ n : ℤ, ({(n : ℝ) + ε} : Set ℝ))) = 0 := by
    refine measure_union_null ?_ ?_
    · exact measure_iUnion_null fun n => measure_singleton _
    · exact measure_iUnion_null fun n => measure_singleton _
  rw [ae_iff]
  refine measure_mono_null ?_ hnull
  intro x hx
  by_contra hnot
  simp only [mem_union, mem_iUnion, mem_singleton_iff, not_or, not_exists] at hnot
  obtain ⟨hnotInt, hnotShift⟩ := hnot
  let n : ℤ := ⌊x⌋
  have hf_def : x = n + Int.fract x := (Int.floor_add_fract x).symm
  have hf_pos : 0 < Int.fract x := by
    rcases (Int.fract_nonneg x).lt_or_eq with h | h
    · exact h
    · exfalso; exact hnotInt n (by linarith)
  have hf_lt : Int.fract x < 1 := Int.fract_lt_one x
  have hf_ne : Int.fract x ≠ ε := fun heq => hnotShift n (by linarith)
  apply hx
  rcases lt_or_gt_of_ne hf_ne with hlt | hgt
  · have h1 : 1 + ε - x = (1 - n : ℤ) + (ε - Int.fract x) := by push_cast; linarith
    have hfr : Int.fract (1 + ε - x) = ε - Int.fract x := by
      rw [h1, Int.fract_intCast_add, Int.fract_eq_self.mpr ⟨by linarith, by linarith⟩]
    simp [retainedWeight, hfr, show ¬ ε ≤ ε - Int.fract x by linarith,
      show ¬ ε ≤ Int.fract x by linarith]
  · have h1 : 1 + ε - x = (-n : ℤ) + (1 + ε - Int.fract x) := by push_cast; linarith
    have hfr : Int.fract (1 + ε - x) = 1 + ε - Int.fract x := by
      rw [h1, Int.fract_intCast_add, Int.fract_eq_self.mpr ⟨by linarith, by linarith⟩]
    simp [retainedWeight, hfr, show ε ≤ 1 + ε - Int.fract x by linarith, hgt.le]

private theorem integral_extraSquareTest_reflect_x (q : UnitSquare) {ε : ℝ}
    (hε : 0 ≤ ε) (hε' : ε < 1) :
    let q' : UnitSquare := ⟨(1 + ε - q.center.1, q.center.2), -q.angle⟩
    ∫ p in q.closedTile, extraSquareTest ε p = ∫ p in q'.closedTile, extraSquareTest ε p := by
  intro q'
  let T : Point → Point := fun p => (1 + ε - p.1, p.2)
  have hT_mp : MeasurePreserving T volume volume := by
    have h1 : MeasurePreserving (fun x : ℝ => (1 + ε) + (-x)) volume volume :=
      (measurePreserving_add_left volume (1 + ε)).comp (Measure.measurePreserving_neg volume)
    have h1' : (fun x : ℝ => 1 + ε - x) = (fun x : ℝ => (1 + ε) + (-x)) := by
      ext x; ring
    rw [Measure.volume_eq_prod]
    exact (h1' ▸ h1).prod (MeasurePreserving.id volume)
  have hpre : T ⁻¹' q.closedTile = q'.closedTile := by
    ext ⟨x, y⟩
    simp only [mem_preimage, T, UnitSquare.closedTile, UnitSquare.coord, q', mem_prod, mem_Icc,
      Real.cos_neg, Real.sin_neg]
    constructor <;> rintro ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩ <;> refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩⟩ <;> linarith
  have hae : (fun p : Point => extraSquareTest ε (T p)) =ᵐ[volume] extraSquareTest ε := by
    have hx := retainedWeight_reflect_ae hε hε'
    have hprod : ∀ᵐ p : Point, retainedWeight ε (1 + ε - p.1) = retainedWeight ε p.1 := by
      rw [Measure.volume_eq_prod]
      exact Measure.quasiMeasurePreserving_fst.ae hx
    filter_upwards [hprod] with p hp
    simp only [extraSquareTest, T, hp]
  let eT : Point ≃ᵐ Point :=
    { toFun := T
      invFun := T
      left_inv := fun ⟨x, y⟩ => by simp [T]
      right_inv := fun ⟨x, y⟩ => by simp [T]
      measurable_toFun := by change Measurable T; unfold T; fun_prop
      measurable_invFun := by change Measurable T; unfold T; fun_prop }
  rw [← hT_mp.setIntegral_preimage_emb eT.measurableEmbedding (extraSquareTest ε) q.closedTile,
    hpre]
  exact setIntegral_congr_ae q'.isClosed_closedTile.measurableSet
    (hae.mono fun p hp _ => hp)

/-! ## Section 3: Periodization onto `[0, 1) × [0, 1)` -/

private def unitCell : Set Point := Ico (0 : ℝ) 1 ×ˢ Ico (0 : ℝ) 1

private def xShifts (q : UnitSquare) : Finset ℤ :=
  Finset.Icc (⌊q.center.1⌋ - 2) (⌊q.center.1⌋ + 2)

private def yShifts (q : UnitSquare) : Finset ℤ :=
  Finset.Icc (⌊q.center.2⌋ - 2) (⌊q.center.2⌋ + 2)

open Classical in
private def tileCount (q : UnitSquare) (p : Point) : ℝ :=
  ∑ i ∈ xShifts q, ∑ j ∈ yShifts q,
    if (p.1 + i, p.2 + j) ∈ q.openTile then (1 : ℝ) else 0

private theorem openTile_coord_dist_lt_one (q : UnitSquare) {p : Point} (hp : p ∈ q.openTile) :
    |p.1 - q.center.1| < 1 ∧ |p.2 - q.center.2| < 1 := by
  have h := q.verticalLine_coord p
  have h1 := congrArg Prod.fst h
  have h2 := congrArg Prod.snd h
  simp only [UnitSquare.verticalLine] at h1 h2
  have hu : |(q.coord p).1| < 1 / 2 := abs_lt.mpr hp.1
  have hv : |(q.coord p).2| < 1 / 2 := abs_lt.mpr hp.2
  have hcos : |Real.cos q.angle| ≤ 1 := Real.abs_cos_le_one _
  have hsin : |Real.sin q.angle| ≤ 1 := Real.abs_sin_le_one _
  constructor
  · have hd : p.1 - q.center.1 =
        (q.coord p).1 * Real.cos q.angle - (q.coord p).2 * Real.sin q.angle := by linarith
    rw [hd]
    calc |(q.coord p).1 * Real.cos q.angle - (q.coord p).2 * Real.sin q.angle|
        ≤ |(q.coord p).1 * Real.cos q.angle| + |(q.coord p).2 * Real.sin q.angle| := abs_sub ..
      _ = |(q.coord p).1| * |Real.cos q.angle| + |(q.coord p).2| * |Real.sin q.angle| := by
          rw [abs_mul, abs_mul]
      _ ≤ |(q.coord p).1| * 1 + |(q.coord p).2| * 1 := by gcongr
      _ < 1 := by linarith
  · have hd : p.2 - q.center.2 =
        (q.coord p).1 * Real.sin q.angle + (q.coord p).2 * Real.cos q.angle := by linarith
    rw [hd]
    calc |(q.coord p).1 * Real.sin q.angle + (q.coord p).2 * Real.cos q.angle|
        ≤ |(q.coord p).1 * Real.sin q.angle| + |(q.coord p).2 * Real.cos q.angle| := abs_add_le ..
      _ = |(q.coord p).1| * |Real.sin q.angle| + |(q.coord p).2| * |Real.cos q.angle| := by
          rw [abs_mul, abs_mul]
      _ ≤ |(q.coord p).1| * 1 + |(q.coord p).2| * 1 := by gcongr
      _ < 1 := by linarith

private theorem floor_mem_xShifts (q : UnitSquare) {p : Point} (hp : p ∈ q.openTile) :
    ⌊p.1⌋ ∈ xShifts q := by
  have hx := abs_lt.mp (openTile_coord_dist_lt_one q hp).1
  simp only [xShifts, Finset.mem_Icc]
  constructor
  · exact Int.le_floor.mpr (by push_cast; linarith [Int.floor_le q.center.1])
  · exact Int.floor_le_iff.mpr (by push_cast; linarith [Int.lt_floor_add_one q.center.1])

private theorem floor_mem_yShifts (q : UnitSquare) {p : Point} (hp : p ∈ q.openTile) :
    ⌊p.2⌋ ∈ yShifts q := by
  have hy := abs_lt.mp (openTile_coord_dist_lt_one q hp).2
  simp only [yShifts, Finset.mem_Icc]
  constructor
  · exact Int.le_floor.mpr (by push_cast; linarith [Int.floor_le q.center.2])
  · exact Int.floor_le_iff.mpr (by push_cast; linarith [Int.lt_floor_add_one q.center.2])

private theorem integral_closedTile_eq_openTile (q : UnitSquare) (f : Point → ℝ) :
    ∫ p in q.closedTile, f p = ∫ p in q.openTile, f p := by
  have hsub : q.openTile ⊆ q.closedTile := q.openTile_subset_closedTile
  have hnull : volume (q.closedTile \ q.openTile) = 0 := by
    rw [measure_sdiff hsub q.isOpen_openTile.measurableSet.nullMeasurableSet (by simp)]
    simp
  have hae : q.closedTile =ᵐ[volume] q.openTile :=
    ae_eq_set.mpr ⟨hnull, by rw [sdiff_eq_empty.mpr hsub]; simp⟩
  exact setIntegral_congr_set hae

private theorem measurable_tileCount (q : UnitSquare) : Measurable (tileCount q) := by
  classical
  unfold tileCount
  refine Finset.measurable_sum _ fun i _ => Finset.measurable_sum _ fun j _ => ?_
  have hm : MeasurableSet {p : Point | (p.1 + i, p.2 + j) ∈ q.openTile} :=
    q.isOpen_openTile.measurableSet.preimage (by fun_prop)
  have heq : (fun p : Point => if (p.1 + i, p.2 + j) ∈ q.openTile then (1 : ℝ) else 0) =
      {p : Point | (p.1 + i, p.2 + j) ∈ q.openTile}.indicator (fun _ => (1 : ℝ)) := by
    ext p; by_cases hp : (p.1 + i, p.2 + j) ∈ q.openTile <;> simp [indicator, hp]
  rw [heq]
  exact measurable_const.indicator hm

private theorem tileCount_nonneg (q : UnitSquare) (p : Point) : 0 ≤ tileCount q p := by
  classical
  exact Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => by split_ifs <;> positivity

private theorem setIntegral_openTile_eq_unitCell (q : UnitSquare) {f : Point → ℝ}
    (hf_per : ∀ (i j : ℤ) (p : Point), f (p.1 + i, p.2 + j) = f p)
    (hf_int : ∀ (i j : ℤ),
      IntegrableOn f (Ico (i : ℝ) (i + 1) ×ˢ Ico (j : ℝ) (j + 1))) :
    ∫ p in q.openTile, f p = ∫ p in unitCell, tileCount q p * f p := by
  classical
  let cell (ij : ℤ × ℤ) : Set Point := Ico (ij.1 : ℝ) (ij.1 + 1) ×ˢ Ico (ij.2 : ℝ) (ij.2 + 1)
  let S : Finset (ℤ × ℤ) := xShifts q ×ˢ yShifts q
  have hcov : q.openTile = ⋃ ij ∈ S, (q.openTile ∩ cell ij) := by
    ext p
    simp only [mem_iUnion, mem_inter_iff, S, Finset.mem_product]
    constructor
    · intro hp
      refine ⟨(⌊p.1⌋, ⌊p.2⌋), ⟨floor_mem_xShifts q hp, floor_mem_yShifts q hp⟩, hp, ?_⟩
      exact ⟨⟨Int.floor_le p.1, Int.lt_floor_add_one p.1⟩,
        ⟨Int.floor_le p.2, Int.lt_floor_add_one p.2⟩⟩
    · rintro ⟨_, _, hp, _⟩; exact hp
  have hdisj : Set.PairwiseDisjoint (↑S : Set (ℤ × ℤ)) (fun ij => q.openTile ∩ cell ij) := by
    intro a _ b _ hab
    refine Disjoint.mono inter_subset_right inter_subset_right ?_
    rw [disjoint_left]
    rintro ⟨x, y⟩ ⟨hx1, hy1⟩ ⟨hx2, hy2⟩
    apply hab
    have h1 : a.1 = b.1 := by
      have : ⌊x⌋ = a.1 := Int.floor_eq_iff.mpr hx1
      have : ⌊x⌋ = b.1 := Int.floor_eq_iff.mpr hx2
      omega
    have h2 : a.2 = b.2 := by
      have : ⌊y⌋ = a.2 := Int.floor_eq_iff.mpr hy1
      have : ⌊y⌋ = b.2 := Int.floor_eq_iff.mpr hy2
      omega
    exact Prod.ext h1 h2
  have hm (ij : ℤ × ℤ) : MeasurableSet (q.openTile ∩ cell ij) :=
    q.isOpen_openTile.measurableSet.inter (measurableSet_Ico.prod measurableSet_Ico)
  have hint (ij : ℤ × ℤ) : IntegrableOn f (q.openTile ∩ cell ij) :=
    (hf_int ij.1 ij.2).mono_set inter_subset_right
  have hshift (ij : ℤ × ℤ) :
      ∫ p in q.openTile ∩ cell ij, f p =
        ∫ p in unitCell,
          (if (p.1 + ij.1, p.2 + ij.2) ∈ q.openTile then (1 : ℝ) else 0) * f p := by
    let T : Point → Point := fun p => (p.1 + ij.1, p.2 + ij.2)
    have hmp : MeasurePreserving T volume volume := by
      rw [Measure.volume_eq_prod]
      exact (measurePreserving_add_right volume (ij.1 : ℝ)).prod
        (measurePreserving_add_right volume (ij.2 : ℝ))
    let eT : Point ≃ᵐ Point :=
      { toFun := T
        invFun := fun p => (p.1 - ij.1, p.2 - ij.2)
        left_inv := fun ⟨x, y⟩ => by simp [T]
        right_inv := fun ⟨x, y⟩ => by simp [T]
        measurable_toFun := by change Measurable T; unfold T; fun_prop
        measurable_invFun := by
          change Measurable (fun p : Point => (p.1 - ij.1, p.2 - ij.2)); fun_prop }
    have hpre : T ⁻¹' (q.openTile ∩ cell ij) =
        unitCell ∩ {p : Point | (p.1 + ij.1, p.2 + ij.2) ∈ q.openTile} := by
      ext ⟨x, y⟩
      simp only [mem_preimage, mem_inter_iff, mem_ofPred_eq, T, cell, unitCell, mem_prod, mem_Ico]
      constructor
      · rintro ⟨hq, ⟨hx1, hx2⟩, ⟨hy1, hy2⟩⟩
        exact ⟨⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩, hq⟩
      · rintro ⟨⟨⟨hx1, hx2⟩, ⟨hy1, hy2⟩⟩, hq⟩
        exact ⟨hq, ⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩
    rw [← hmp.setIntegral_preimage_emb eT.measurableEmbedding f (q.openTile ∩ cell ij), hpre]
    have hper : ∀ p, f (T p) = f p := fun p => hf_per ij.1 ij.2 p
    simp_rw [hper]
    have hmeas_tile : MeasurableSet {p : Point | (p.1 + ij.1, p.2 + ij.2) ∈ q.openTile} :=
      q.isOpen_openTile.measurableSet.preimage (by fun_prop)
    rw [← setIntegral_indicator hmeas_tile]
    refine setIntegral_congr_fun (measurableSet_Ico.prod measurableSet_Ico) fun p _ => ?_
    by_cases hp : (p.1 + ij.1, p.2 + ij.2) ∈ q.openTile <;> simp [indicator, hp]
  have hint_term (ij : ℤ × ℤ) :
      IntegrableOn (fun p : Point =>
        (if (p.1 + ij.1, p.2 + ij.2) ∈ q.openTile then (1 : ℝ) else 0) * f p) unitCell := by
    have hmeas_tile : MeasurableSet {p : Point | (p.1 + ij.1, p.2 + ij.2) ∈ q.openTile} :=
      q.isOpen_openTile.measurableSet.preimage (by fun_prop)
    have h0 : IntegrableOn f unitCell := by simpa [unitCell] using hf_int 0 0
    have heq : (fun p : Point =>
        (if (p.1 + ij.1, p.2 + ij.2) ∈ q.openTile then (1 : ℝ) else 0) * f p) =
        {p : Point | (p.1 + ij.1, p.2 + ij.2) ∈ q.openTile}.indicator f := by
      ext p; by_cases hp : (p.1 + ij.1, p.2 + ij.2) ∈ q.openTile <;> simp [indicator, hp]
    rw [heq]
    exact h0.indicator hmeas_tile
  conv_lhs => rw [hcov]
  rw [integral_biUnion_finset S (fun ij _ => hm ij) hdisj (fun ij _ => hint ij)]
  simp_rw [hshift]
  rw [← integral_finsetSum S (fun ij _ => hint_term ij)]
  refine setIntegral_congr_fun (measurableSet_Ico.prod measurableSet_Ico) fun p _ => ?_
  simp only [tileCount, S, Finset.sum_product, Finset.sum_mul]

private theorem integrableOn_tileCount (q : UnitSquare) (s : Set Point)
    (hs : volume s ≠ ⊤) : IntegrableOn (tileCount q) s := by
  classical
  unfold tileCount
  refine integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => ?_
  have hm : MeasurableSet {p : Point | (p.1 + i, p.2 + j) ∈ q.openTile} :=
    q.isOpen_openTile.measurableSet.preimage (by fun_prop)
  have heq : (fun p : Point => if (p.1 + i, p.2 + j) ∈ q.openTile then (1 : ℝ) else 0) =
      {p : Point | (p.1 + i, p.2 + j) ∈ q.openTile}.indicator (fun _ => (1 : ℝ)) := by
    ext p; by_cases hp : (p.1 + i, p.2 + j) ∈ q.openTile <;> simp [indicator, hp]
  rw [heq]
  exact (integrableOn_const hs).indicator hm

private theorem integral_unitCell_tileCount (q : UnitSquare) :
    ∫ p in unitCell, tileCount q p = 1 := by
  have h := setIntegral_openTile_eq_unitCell q (f := fun _ => (1 : ℝ))
    (fun _ _ _ => rfl) (fun _ _ => integrableOn_const (by
      rw [Measure.volume_eq_prod, Measure.prod_prod, Real.volume_Ico, Real.volume_Ico]; simp))
  simp only [mul_one, setIntegral_const, smul_eq_mul, measureReal_def,
    UnitSquare.volume_openTile, ENNReal.toReal_one] at h
  exact h.symm

private theorem extraSquareTest_periodic (ε : ℝ) (i j : ℤ) (p : Point) :
    extraSquareTest ε (p.1 + i, p.2 + j) = extraSquareTest ε p := by
  simp [extraSquareTest, retainedWeight, Int.fract_add_intCast]

private theorem integrableOn_extraSquareTest (ε : ℝ) (i j : ℤ) :
    IntegrableOn (extraSquareTest ε) (Ico (i : ℝ) (i + 1) ×ˢ Ico (j : ℝ) (j + 1)) := by
  have hm : MeasurableSet {t : ℝ | ε ≤ Int.fract t} :=
    measurableSet_le measurable_const measurable_fract
  have h1 (a : ℝ) : IntegrableOn (retainedWeight ε) (Ico a (a + 1)) := by
    have heq : retainedWeight ε = {t : ℝ | ε ≤ Int.fract t}.indicator (fun _ => (1 - ε)⁻¹) := by
      ext t; by_cases ht : ε ≤ Int.fract t <;> simp [retainedWeight, indicator, ht]
    rw [heq]
    exact (integrableOn_const measure_Ico_lt_top.ne).indicator hm
  rw [IntegrableOn, Measure.volume_eq_prod, ← Measure.prod_restrict]
  exact (h1 i).mul_prod (h1 j)

/-- Exact inclusion–exclusion identity for `(1 - ε)^2 * (1 - ∫_Q W_ε)` on the unit cell. -/
private theorem tile_discrepancy_eq_strips (q : UnitSquare) {ε : ℝ} (hε : 0 ≤ ε) (hε' : ε < 1) :
    (1 - ε) ^ 2 * (1 - ∫ p in q.closedTile, extraSquareTest ε p) =
      (∫ p in Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) 1, (tileCount q p - 1)) +
      (∫ p in Ico (0 : ℝ) 1 ×ˢ Ico (0 : ℝ) ε, (tileCount q p - 1)) -
      (∫ p in Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε, (tileCount q p - 1)) := by
  have hpos : 0 < 1 - ε := sub_pos.mpr hε'
  have h1 : ∫ p in q.closedTile, extraSquareTest ε p =
      ∫ p in unitCell, tileCount q p * extraSquareTest ε p := by
    rw [integral_closedTile_eq_openTile]
    exact setIntegral_openTile_eq_unitCell q (extraSquareTest_periodic ε)
      (integrableOn_extraSquareTest ε)
  have h_test_unit : ∫ p in unitCell, tileCount q p * extraSquareTest ε p =
      (1 - ε)⁻¹ ^ 2 * ∫ p in Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ), tileCount q p := by
    have hsub : Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ) ⊆ unitCell :=
      Set.prod_mono (Ico_subset_Ico_left hε) (Ico_subset_Ico_left hε)
    have hsplit : unitCell = (Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ)) ∪
        (unitCell \ (Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ))) := (union_sdiff_cancel hsub).symm
    have hm1 : MeasurableSet (Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ)) :=
      measurableSet_Ico.prod measurableSet_Ico
    have hm2 : MeasurableSet (unitCell \ (Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ))) :=
      (measurableSet_Ico.prod measurableSet_Ico).diff hm1
    have hfin_u : volume unitCell ≠ ⊤ := by
      rw [unitCell, Measure.volume_eq_prod, Measure.prod_prod, Real.volume_Ico]; simp
    have hbound : ∀ p ∈ unitCell, ‖tileCount q p * extraSquareTest ε p‖ ≤
        tileCount q p * (1 - ε)⁻¹ ^ 2 := by
      intro p _
      have htc : 0 ≤ tileCount q p := tileCount_nonneg q p
      have hw1 : 0 ≤ retainedWeight ε p.1 ∧ retainedWeight ε p.1 ≤ (1 - ε)⁻¹ := by
        unfold retainedWeight; split_ifs
        · exact ⟨by positivity, le_rfl⟩
        · exact ⟨le_rfl, by positivity⟩
      have hw2 : 0 ≤ retainedWeight ε p.2 ∧ retainedWeight ε p.2 ≤ (1 - ε)⁻¹ := by
        unfold retainedWeight; split_ifs
        · exact ⟨by positivity, le_rfl⟩
        · exact ⟨le_rfl, by positivity⟩
      have hnn : 0 ≤ extraSquareTest ε p := mul_nonneg hw1.1 hw2.1
      rw [Real.norm_of_nonneg (mul_nonneg htc hnn)]
      have hprod : extraSquareTest ε p ≤ (1 - ε)⁻¹ ^ 2 := by
        unfold extraSquareTest; rw [sq]; exact mul_le_mul hw1.2 hw2.2 hw2.1 (by positivity)
      exact mul_le_mul_of_nonneg_left hprod htc
    have hmeas_w : Measurable (retainedWeight ε) := by
      have hm : MeasurableSet {t : ℝ | ε ≤ Int.fract t} :=
        measurableSet_le measurable_const measurable_fract
      have heq : retainedWeight ε = {t : ℝ | ε ≤ Int.fract t}.indicator (fun _ => (1 - ε)⁻¹) := by
        ext t; by_cases ht : ε ≤ Int.fract t <;> simp [retainedWeight, indicator, ht]
      rw [heq]; exact measurable_const.indicator hm
    have hint_u : IntegrableOn (fun p => tileCount q p * extraSquareTest ε p) unitCell := by
      refine ((integrableOn_tileCount q unitCell hfin_u).mul_const ((1 - ε)⁻¹ ^ 2)).mono' ?_ ?_
      · exact ((measurable_tileCount q).mul ((hmeas_w.comp measurable_fst).mul
          (hmeas_w.comp measurable_snd))).aestronglyMeasurable
      · exact ae_restrict_of_forall_mem (measurableSet_Ico.prod measurableSet_Ico) hbound
    rw [hsplit, setIntegral_union disjoint_sdiff_self_right hm2
      (hint_u.mono_set hsub) (hint_u.mono_set sdiff_subset)]
    have hzero : ∫ p in unitCell \ (Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ)),
        tileCount q p * extraSquareTest ε p = 0 := by
      refine setIntegral_eq_zero_of_forall_eq_zero fun p hp => ?_
      rcases hp with ⟨⟨⟨hx0, hx1⟩, ⟨hy0, hy1⟩⟩, hnot⟩
      have hfx : Int.fract p.1 = p.1 := Int.fract_eq_self.mpr ⟨hx0, hx1⟩
      have hfy : Int.fract p.2 = p.2 := Int.fract_eq_self.mpr ⟨hy0, hy1⟩
      have hlt : p.1 < ε ∨ p.2 < ε := by
        by_contra h
        push Not at h
        exact hnot ⟨⟨h.1, hx1⟩, ⟨h.2, hy1⟩⟩
      rcases hlt with hlt | hlt
      · simp [extraSquareTest, retainedWeight, hfx, hlt.not_ge]
      · simp [extraSquareTest, retainedWeight, hfy, hlt.not_ge]
    rw [hzero, add_zero]
    have hon : ∫ p in Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ), tileCount q p * extraSquareTest ε p =
        ∫ p in Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ), (1 - ε)⁻¹ ^ 2 * tileCount q p := by
      refine setIntegral_congr_fun hm1 fun p ⟨⟨hx0, hx1⟩, ⟨hy0, hy1⟩⟩ => ?_
      have hfx : Int.fract p.1 = p.1 := Int.fract_eq_self.mpr ⟨hε.trans hx0, hx1⟩
      have hfy : Int.fract p.2 = p.2 := Int.fract_eq_self.mpr ⟨hε.trans hy0, hy1⟩
      simp only [extraSquareTest, retainedWeight, hfx, hfy, hx0, hy0, ↓reduceIte]
      ring
    rw [hon, integral_const_mul]
  have h1me_ne : (1 - ε) ≠ 0 := hpos.ne'
  have hlhs : (1 - ε) ^ 2 * (1 - ∫ p in q.closedTile, extraSquareTest ε p) =
      (1 - ε) ^ 2 - ∫ p in Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ), tileCount q p := by
    rw [h1, h_test_unit]
    field_simp
  rw [hlhs]
  let g (p : Point) : ℝ := tileCount q p - 1
  have hfin_rect (a b c d : ℝ) : volume (Ico a b ×ˢ Ico c d) ≠ ⊤ := by
    rw [Measure.volume_eq_prod, Measure.prod_prod, Real.volume_Ico, Real.volume_Ico]
    exact ENNReal.mul_ne_top ENNReal.ofReal_ne_top ENNReal.ofReal_ne_top
  have hg_int (a b c d : ℝ) : IntegrableOn g (Ico a b ×ˢ Ico c d) :=
    (integrableOn_tileCount q _ (hfin_rect a b c d)).sub (integrableOn_const (hfin_rect a b c d))
  have hvol_rect (a b c d : ℝ) (hab : a ≤ b) (hcd : c ≤ d) :
      ∫ _ in Ico a b ×ˢ Ico c d, (1 : ℝ) = (b - a) * (d - c) := by
    rw [setIntegral_const, smul_eq_mul, mul_one, measureReal_def, Measure.volume_eq_prod,
      Measure.prod_prod, Real.volume_Ico, Real.volume_Ico,
      ENNReal.toReal_mul, ENNReal.toReal_ofReal (sub_nonneg.mpr hab),
      ENNReal.toReal_ofReal (sub_nonneg.mpr hcd)]
  have hu1 : unitCell = (Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) 1) ∪ (Ico ε (1 : ℝ) ×ˢ Ico (0 : ℝ) 1) := by
    ext ⟨x, y⟩; simp only [unitCell, mem_union, mem_prod, mem_Ico]
    constructor
    · rintro ⟨⟨hx0, hx1⟩, hy⟩
      rcases lt_or_ge x ε with hlt | hge
      · exact Or.inl ⟨⟨hx0, hlt⟩, hy⟩
      · exact Or.inr ⟨⟨hge, hx1⟩, hy⟩
    · rintro (⟨⟨hx0, hx1⟩, hy⟩ | ⟨⟨hx0, hx1⟩, hy⟩) <;> exact ⟨⟨by linarith, by linarith⟩, hy⟩
  have hd1 : Disjoint (Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) 1) (Ico ε (1 : ℝ) ×ˢ Ico (0 : ℝ) 1) := by
    rw [disjoint_left]; rintro ⟨x, y⟩ ⟨⟨_, hx1⟩, _⟩ ⟨⟨hx2, _⟩, _⟩; linarith
  have hu2 : Ico ε (1 : ℝ) ×ˢ Ico (0 : ℝ) 1 =
      (Ico ε (1 : ℝ) ×ˢ Ico (0 : ℝ) ε) ∪ (Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ)) := by
    ext ⟨x, y⟩; simp only [mem_union, mem_prod, mem_Ico]
    constructor
    · rintro ⟨hx, ⟨hy0, hy1⟩⟩
      rcases lt_or_ge y ε with hlt | hge
      · exact Or.inl ⟨hx, ⟨hy0, hlt⟩⟩
      · exact Or.inr ⟨hx, ⟨hge, hy1⟩⟩
    · rintro (⟨hx, ⟨hy0, hy1⟩⟩ | ⟨hx, ⟨hy0, hy1⟩⟩) <;> exact ⟨hx, ⟨by linarith, by linarith⟩⟩
  have hd2 : Disjoint (Ico ε (1 : ℝ) ×ˢ Ico (0 : ℝ) ε) (Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ)) := by
    rw [disjoint_left]; rintro ⟨x, y⟩ ⟨_, ⟨_, hy1⟩⟩ ⟨_, ⟨hy2, _⟩⟩; linarith
  have hu3 : Ico (0 : ℝ) 1 ×ˢ Ico (0 : ℝ) ε =
      (Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε) ∪ (Ico ε (1 : ℝ) ×ˢ Ico (0 : ℝ) ε) := by
    ext ⟨x, y⟩; simp only [mem_union, mem_prod, mem_Ico]
    constructor
    · rintro ⟨⟨hx0, hx1⟩, hy⟩
      rcases lt_or_ge x ε with hlt | hge
      · exact Or.inl ⟨⟨hx0, hlt⟩, hy⟩
      · exact Or.inr ⟨⟨hge, hx1⟩, hy⟩
    · rintro (⟨⟨hx0, hx1⟩, hy⟩ | ⟨⟨hx0, hx1⟩, hy⟩) <;> exact ⟨⟨by linarith, by linarith⟩, hy⟩
  have hd3 : Disjoint (Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε) (Ico ε (1 : ℝ) ×ˢ Ico (0 : ℝ) ε) := by
    rw [disjoint_left]; rintro ⟨x, y⟩ ⟨⟨_, hx1⟩, _⟩ ⟨⟨hx2, _⟩, _⟩; linarith
  have hg_unit : ∫ p in unitCell, g p = 0 := by
    change ∫ p in unitCell, (tileCount q p - 1) = 0
    rw [integral_sub (integrableOn_tileCount q unitCell (hfin_rect 0 1 0 1))
      (integrableOn_const (hfin_rect 0 1 0 1)), integral_unitCell_tileCount]
    dsimp only [unitCell]
    rw [hvol_rect 0 1 0 1 zero_le_one zero_le_one]
    ring
  have hsum1 : ∫ p in unitCell, g p =
      (∫ p in Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) 1, g p) +
      (∫ p in Ico ε (1 : ℝ) ×ˢ Ico (0 : ℝ) 1, g p) := by
    rw [hu1, setIntegral_union hd1 (measurableSet_Ico.prod measurableSet_Ico)
      (hg_int 0 ε 0 1) (hg_int ε 1 0 1)]
  have hsum2 : ∫ p in Ico ε (1 : ℝ) ×ˢ Ico (0 : ℝ) 1, g p =
      (∫ p in Ico ε (1 : ℝ) ×ˢ Ico (0 : ℝ) ε, g p) +
      (∫ p in Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ), g p) := by
    rw [hu2, setIntegral_union hd2 (measurableSet_Ico.prod measurableSet_Ico)
      (hg_int ε 1 0 ε) (hg_int ε 1 ε 1)]
  have hsum3 : ∫ p in Ico (0 : ℝ) 1 ×ˢ Ico (0 : ℝ) ε, g p =
      (∫ p in Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε, g p) +
      (∫ p in Ico ε (1 : ℝ) ×ˢ Ico (0 : ℝ) ε, g p) := by
    rw [hu3, setIntegral_union hd3 (measurableSet_Ico.prod measurableSet_Ico)
      (hg_int 0 ε 0 ε) (hg_int ε 1 0 ε)]
  have hcore : ∫ p in Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ), g p =
      (∫ p in Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ), tileCount q p) - (1 - ε) ^ 2 := by
    change ∫ p in Ico ε (1 : ℝ) ×ˢ Ico ε (1 : ℝ), (tileCount q p - 1) = _
    rw [integral_sub (integrableOn_tileCount q _ (hfin_rect ε 1 ε 1))
      (integrableOn_const (hfin_rect ε 1 ε 1)), hvol_rect ε 1 ε 1 hε'.le hε'.le]
    ring
  linarith

/-! ## Section 4: Exact 1D chord marginals and tip/overlap bounds -/

/-- An open interval of length `> 1` hits every coset of `ℤ`; one of length `≤ 1` hits each at
most once. -/
private theorem interval_mod_one_hit {a b t : ℝ} (hgt : 1 < b - a) :
    ∃ k : ℤ, t + k ∈ Ioo a b := by
  refine ⟨⌊a - t⌋ + 1, ?_, ?_⟩
  · push_cast; linarith [Int.lt_floor_add_one (a - t)]
  · push_cast; linarith [Int.floor_le (a - t)]

private theorem interval_mod_one_unique {a b t : ℝ} (hle : b - a ≤ 1) {k₁ k₂ : ℤ}
    (h₁ : t + k₁ ∈ Ioo a b) (h₂ : t + k₂ ∈ Ioo a b) : k₁ = k₂ := by
  by_contra hne
  rcases lt_or_gt_of_ne hne with hlt | hgt
  · have : (k₁ : ℝ) + 1 ≤ k₂ := by exact_mod_cast Int.add_one_le_of_lt hlt
    linarith [h₁.1, h₂.2]
  · have : (k₂ : ℝ) + 1 ≤ k₁ := by exact_mod_cast Int.add_one_le_of_lt hgt
    linarith [h₂.1, h₁.2]

private def yLow (q : UnitSquare) (x : ℝ) : ℝ :=
  q.center.2 + max
    ((-1 / 2 - (x - q.center.1) * Real.cos q.angle) / Real.sin q.angle)
    ((-1 / 2 + (x - q.center.1) * Real.sin q.angle) / Real.cos q.angle)

private def yHigh (q : UnitSquare) (x : ℝ) : ℝ :=
  q.center.2 + min
    ((1 / 2 - (x - q.center.1) * Real.cos q.angle) / Real.sin q.angle)
    ((1 / 2 + (x - q.center.1) * Real.sin q.angle) / Real.cos q.angle)

private def vertLen (q : UnitSquare) (x : ℝ) : ℝ :=
  max 0 (min (1 / Real.cos q.angle)
    (((Real.cos q.angle + Real.sin q.angle) / 2 - |x - q.center.1|) /
      (Real.sin q.angle * Real.cos q.angle)))

private theorem vertSlice_eq_Ioo (q : UnitSquare)
    (hθ0 : 0 < q.angle) (hθ1 : q.angle ≤ Real.pi / 4) (x : ℝ) :
    {y : ℝ | (x, y) ∈ q.openTile} = Ioo (yLow q x) (yHigh q x) := by
  have hsin : 0 < Real.sin q.angle := Real.sin_pos_of_pos_of_lt_pi hθ0 (by linarith [Real.pi_pos])
  have hcos : 0 < Real.cos q.angle :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
  ext y
  simp only [mem_ofPred_eq, UnitSquare.openTile, mem_preimage, mem_prod, UnitSquare.coord,
    mem_Ioo, yLow, yHigh]
  constructor
  · rintro ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩
    constructor
    · rw [← lt_sub_iff_add_lt', max_lt_iff, div_lt_iff₀ hsin, div_lt_iff₀ hcos]
      exact ⟨by linarith, by linarith⟩
    · rw [← sub_lt_iff_lt_add', lt_min_iff, lt_div_iff₀ hsin, lt_div_iff₀ hcos]
      exact ⟨by linarith, by linarith⟩
  · rintro ⟨hlo, hhi⟩
    rw [← lt_sub_iff_add_lt', max_lt_iff, div_lt_iff₀ hsin, div_lt_iff₀ hcos] at hlo
    rw [← sub_lt_iff_lt_add', lt_min_iff, lt_div_iff₀ hsin, lt_div_iff₀ hcos] at hhi
    exact ⟨⟨by linarith [hlo.1], by linarith [hhi.1]⟩, ⟨by linarith [hlo.2], by linarith [hhi.2]⟩⟩

private theorem yHigh_sub_yLow (q : UnitSquare)
    (hθ0 : 0 < q.angle) (hθ1 : q.angle ≤ Real.pi / 4) (x : ℝ) :
    yHigh q x - yLow q x =
      min (1 / Real.cos q.angle)
        (((Real.cos q.angle + Real.sin q.angle) / 2 - |x - q.center.1|) /
          (Real.sin q.angle * Real.cos q.angle)) := by
  have hsin : 0 < Real.sin q.angle := Real.sin_pos_of_pos_of_lt_pi hθ0 (by linarith [Real.pi_pos])
  have hcos : 0 < Real.cos q.angle :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
  have hsle : Real.sin q.angle ≤ Real.cos q.angle :=
    sin_le_cos_of_le_pi_div_four hθ0.le hθ1
  have hinv : 1 / Real.cos q.angle ≤ 1 / Real.sin q.angle :=
    one_div_le_one_div_of_le hsin hsle
  set d := x - q.center.1
  set s := Real.sin q.angle
  set c := Real.cos q.angle
  set h1 := (1 / 2 - d * c) / s
  set h2 := (1 / 2 + d * s) / c
  set l1 := (-1 / 2 - d * c) / s
  set l2 := (-1 / 2 + d * s) / c
  have hsub : yHigh q x - yLow q x = min h1 h2 - max l1 l2 := by
    simp only [yHigh, yLow, h1, h2, l1, l2, d, s, c]; ring
  have h11 : h1 - l1 = 1 / s := by dsimp [h1, l1]; field_simp; ring
  have h22 : h2 - l2 = 1 / c := by dsimp [h2, l2]; field_simp; ring
  have h12 : h1 - l2 = ((c + s) / 2 - d) / (s * c) := by
    dsimp [h1, l2]; field_simp
    have hpyth : s ^ 2 + c ^ 2 = 1 := Real.sin_sq_add_cos_sq q.angle
    linear_combination -2 * d * hpyth
  have h21 : h2 - l1 = ((c + s) / 2 + d) / (s * c) := by
    dsimp [h2, l1]; field_simp
    have hpyth : s ^ 2 + c ^ 2 = 1 := Real.sin_sq_add_cos_sq q.angle
    linear_combination 2 * d * hpyth
  have hmin_abs : min (h1 - l2) (h2 - l1) = ((c + s) / 2 - |d|) / (s * c) := by
    rw [h12, h21]
    rcases le_or_gt 0 d with hd | hd
    · rw [abs_of_nonneg hd]
      exact min_eq_left (div_le_div_of_nonneg_right (by linarith) (mul_pos hsin hcos).le)
    · rw [abs_of_neg hd]
      have h1' : (c + s) / 2 - -d = (c + s) / 2 + d := by ring
      rw [h1']
      exact min_eq_right (div_le_div_of_nonneg_right (by linarith) (mul_pos hsin hcos).le)
  rw [hsub]
  apply le_antisymm
  · refine le_min ?_ ?_
    · calc min h1 h2 - max l1 l2 ≤ h2 - l2 := sub_le_sub (min_le_right ..) (le_max_right ..)
        _ = 1 / c := h22
    · rw [← hmin_abs]
      exact le_min (sub_le_sub (min_le_left ..) (le_max_right ..))
        (sub_le_sub (min_le_right ..) (le_max_left ..))
  · have hm : min (min (h1 - l1) (h1 - l2)) (min (h2 - l1) (h2 - l2)) ≤ min h1 h2 - max l1 l2 := by
      rcases le_total h1 h2 with hh | hh <;> rcases le_total l1 l2 with hl | hl
      · rw [min_eq_left hh, max_eq_right hl]
        exact (min_le_left ..).trans (min_le_right ..)
      · rw [min_eq_left hh, max_eq_left hl]
        exact (min_le_left ..).trans (min_le_left ..)
      · rw [min_eq_right hh, max_eq_right hl]
        exact (min_le_right ..).trans (min_le_right ..)
      · rw [min_eq_right hh, max_eq_left hl]
        exact (min_le_right ..).trans (min_le_left ..)
    refine le_trans ?_ hm
    rw [← hmin_abs, h11, h22]
    refine le_min (le_min ?_ ?_) (le_min ?_ ?_)
    · exact (min_le_left ..).trans hinv
    · exact (min_le_right ..).trans (min_le_left ..)
    · exact (min_le_right ..).trans (min_le_right ..)
    · exact min_le_left ..

private theorem volume_vertSlice (q : UnitSquare)
    (hθ0 : 0 < q.angle) (hθ1 : q.angle ≤ Real.pi / 4) (x : ℝ) :
    volume.real {y : ℝ | (x, y) ∈ q.openTile} = vertLen q x := by
  rw [vertSlice_eq_Ioo q hθ0 hθ1 x, measureReal_def, Real.volume_Ioo, yHigh_sub_yLow q hθ0 hθ1 x]
  rcases le_total 0 (min (1 / Real.cos q.angle)
      (((Real.cos q.angle + Real.sin q.angle) / 2 - |x - q.center.1|) /
        (Real.sin q.angle * Real.cos q.angle))) with h | h
  · rw [ENNReal.toReal_ofReal h, vertLen, max_eq_right h]
  · rw [ENNReal.ofReal_eq_zero.mpr h, ENNReal.toReal_zero, vertLen, max_eq_left h]

private theorem vertLen_eq_zero_of_abs_ge (q : UnitSquare)
    (hθ0 : 0 < q.angle) (hθ1 : q.angle ≤ Real.pi / 4) {x : ℝ}
    (hx : (Real.cos q.angle + Real.sin q.angle) / 2 ≤ |x - q.center.1|) :
    vertLen q x = 0 := by
  have hsin : 0 < Real.sin q.angle := Real.sin_pos_of_pos_of_lt_pi hθ0 (by linarith [Real.pi_pos])
  have hcos : 0 < Real.cos q.angle :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
  unfold vertLen
  refine max_eq_left (min_le_of_right_le ?_)
  exact div_nonpos_of_nonpos_of_nonneg (by linarith) (mul_pos hsin hcos).le

private theorem vertLen_le_inv_cos (q : UnitSquare)
    (hθ0 : 0 < q.angle) (hθ1 : q.angle ≤ Real.pi / 4) (x : ℝ) :
    vertLen q x ≤ 1 / Real.cos q.angle := by
  have hcos : 0 < Real.cos q.angle :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
  unfold vertLen
  exact max_le (by positivity) (min_le_left ..)

private theorem vertLen_eq_ramp (q : UnitSquare)
    (hθ0 : 0 < q.angle) (hθ1 : q.angle ≤ Real.pi / 4) {x : ℝ}
    (hlo : (Real.cos q.angle - Real.sin q.angle) / 2 ≤ |x - q.center.1|)
    (hhi : |x - q.center.1| ≤ (Real.cos q.angle + Real.sin q.angle) / 2) :
    vertLen q x = ((Real.cos q.angle + Real.sin q.angle) / 2 - |x - q.center.1|) /
      (Real.sin q.angle * Real.cos q.angle) := by
  have hsin : 0 < Real.sin q.angle := Real.sin_pos_of_pos_of_lt_pi hθ0 (by linarith [Real.pi_pos])
  have hcos : 0 < Real.cos q.angle :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
  have hnn : 0 ≤ ((Real.cos q.angle + Real.sin q.angle) / 2 - |x - q.center.1|) /
      (Real.sin q.angle * Real.cos q.angle) :=
    div_nonneg (by linarith) (mul_pos hsin hcos).le
  have hle : ((Real.cos q.angle + Real.sin q.angle) / 2 - |x - q.center.1|) /
      (Real.sin q.angle * Real.cos q.angle) ≤ 1 / Real.cos q.angle := by
    rw [div_le_div_iff₀ (mul_pos hsin hcos) hcos]
    nlinarith
  unfold vertLen
  rw [min_eq_right hle, max_eq_right hnn]

/-- 1D vertical marginal of `tileCount q` on `[0, 1)`. -/
private def xMarg (q : UnitSquare) (u : ℝ) : ℝ :=
  ∑ i ∈ xShifts q, vertLen q (u + i)

private theorem integral_tileCount_snd (q : UnitSquare)
    (hθ0 : 0 < q.angle) (hθ1 : q.angle ≤ Real.pi / 4) (u : ℝ) :
    ∫ v in Ico (0 : ℝ) 1, tileCount q (u, v) = xMarg q u := by
  classical
  have h_one (i : ℤ) :
      ∫ v in Ico (0 : ℝ) 1,
        (∑ j ∈ yShifts q, if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) =
        vertLen q (u + i) := by
    have hint_j (j : ℤ) : IntegrableOn
        (fun v : ℝ => if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) (Ico (0 : ℝ) 1) := by
      have hm : MeasurableSet {v : ℝ | (u + i, v + j) ∈ q.openTile} :=
        q.isOpen_openTile.measurableSet.preimage (by fun_prop)
      have heq : (fun v : ℝ => if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) =
          {v : ℝ | (u + i, v + j) ∈ q.openTile}.indicator (fun _ => (1 : ℝ)) := by
        ext v; by_cases hv : (u + i, v + j) ∈ q.openTile <;> simp [indicator, hv]
      rw [heq]; exact (integrableOn_const measure_Ico_lt_top.ne).indicator hm
    rw [integral_finsetSum _ (fun j _ => hint_j j)]
    have hvol_j (j : ℤ) :
        ∫ v in Ico (0 : ℝ) 1, (if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) =
          volume.real ({y : ℝ | (u + i, y) ∈ q.openTile} ∩ Ico (j : ℝ) (j + 1)) := by
      have hm : MeasurableSet {v : ℝ | (u + i, v + j) ∈ q.openTile} :=
        q.isOpen_openTile.measurableSet.preimage (by fun_prop)
      have heq : (fun v : ℝ => if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) =
          {v : ℝ | (u + i, v + j) ∈ q.openTile}.indicator (fun _ => (1 : ℝ)) := by
        ext v; by_cases hv : (u + i, v + j) ∈ q.openTile <;> simp [indicator, hv]
      rw [heq, setIntegral_indicator hm, setIntegral_const, smul_eq_mul, mul_one,
        measureReal_def, measureReal_def]
      congr 1
      have hmp := measurePreserving_add_right (volume : Measure ℝ) (j : ℝ)
      have hpre : (fun v : ℝ => v + j) ⁻¹'
          ({y : ℝ | (u + i, y) ∈ q.openTile} ∩ Ico (j : ℝ) (j + 1)) =
          Ico (0 : ℝ) 1 ∩ {v : ℝ | (u + i, v + j) ∈ q.openTile} := by
        ext v; simp only [mem_preimage, mem_inter_iff, mem_ofPred_eq, mem_Ico]
        constructor
        · rintro ⟨hq, h1, h2⟩; exact ⟨⟨by linarith, by linarith⟩, hq⟩
        · rintro ⟨⟨h1, h2⟩, hq⟩; exact ⟨hq, by linarith, by linarith⟩
      have hmeas : MeasurableSet
          ({y : ℝ | (u + i, y) ∈ q.openTile} ∩ Ico (j : ℝ) (j + 1)) :=
        (q.isOpen_openTile.measurableSet.preimage (by fun_prop)).inter measurableSet_Ico
      rw [← hmp.measure_preimage hmeas.nullMeasurableSet, hpre]
    simp_rw [hvol_j]
    have hcov : {y : ℝ | (u + i, y) ∈ q.openTile} =
        ⋃ j ∈ yShifts q, ({y : ℝ | (u + i, y) ∈ q.openTile} ∩ Ico (j : ℝ) (j + 1)) := by
      ext y; simp only [mem_iUnion, mem_inter_iff, mem_ofPred_eq, mem_Ico]
      constructor
      · intro hy
        exact ⟨⌊y⌋, floor_mem_yShifts q hy, hy, Int.floor_le y, Int.lt_floor_add_one y⟩
      · rintro ⟨_, _, hy, _⟩; exact hy
    have hdisj : Set.PairwiseDisjoint (↑(yShifts q) : Set ℤ)
        (fun j => {y : ℝ | (u + i, y) ∈ q.openTile} ∩ Ico (j : ℝ) (j + 1)) := by
      intro a _ b _ hab
      refine Disjoint.mono inter_subset_right inter_subset_right ?_
      rw [disjoint_left]; intro y hy1 hy2; apply hab
      have h1 : ⌊y⌋ = a := Int.floor_eq_iff.mpr hy1
      have h2 : ⌊y⌋ = b := Int.floor_eq_iff.mpr hy2
      omega
    have hm_j (j : ℤ) : MeasurableSet
        ({y : ℝ | (u + i, y) ∈ q.openTile} ∩ Ico (j : ℝ) (j + 1)) :=
      (q.isOpen_openTile.measurableSet.preimage (by fun_prop)).inter measurableSet_Ico
    have hfin_j (j : ℤ) :
        volume ({y : ℝ | (u + i, y) ∈ q.openTile} ∩ Ico (j : ℝ) (j + 1)) ≠ ⊤ :=
      ne_top_of_le_ne_top measure_Ico_lt_top.ne (measure_mono inter_subset_right)
    conv_rhs => rw [← volume_vertSlice q hθ0 hθ1 (u + i), hcov,
      measureReal_biUnion_finset hdisj (fun j _ => hm_j j) (fun j _ => hfin_j j)]
  have hint_i (i : ℤ) : IntegrableOn
      (fun v : ℝ => ∑ j ∈ yShifts q, if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0)
      (Ico (0 : ℝ) 1) := by
    refine integrable_finsetSum _ fun j _ => ?_
    have hm : MeasurableSet {v : ℝ | (u + i, v + j) ∈ q.openTile} :=
      q.isOpen_openTile.measurableSet.preimage (by fun_prop)
    have heq : (fun v : ℝ => if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) =
        {v : ℝ | (u + i, v + j) ∈ q.openTile}.indicator (fun _ => (1 : ℝ)) := by
      ext v; by_cases hv : (u + i, v + j) ∈ q.openTile <;> simp [indicator, hv]
    rw [heq]; exact (integrableOn_const measure_Ico_lt_top.ne).indicator hm
  unfold tileCount xMarg
  rw [integral_finsetSum _ (fun i _ => hint_i i)]
  exact Finset.sum_congr rfl fun i _ => h_one i

/-- For `u ∈ [0, 1)`, at most the two integer shifts `-⌊u - c_x⌋` and `-⌊u - c_x⌋ - 1`
contribute to `xMarg q u`. -/
private theorem xMarg_eq_two_terms (q : UnitSquare)
    (hθ0 : 0 < q.angle) (hθ1 : q.angle ≤ Real.pi / 4) {u : ℝ} (hu : u ∈ Ico (0 : ℝ) 1) :
    let m : ℤ := ⌊u - q.center.1⌋
    xMarg q u = vertLen q (u + (-m : ℤ)) + vertLen q (u + (-m - 1 : ℤ)) := by
  intro m
  have hR1 : (Real.cos q.angle + Real.sin q.angle) / 2 < 1 := by
    linarith [cos_add_sin_lt_two q.angle]
  have hm_mem : -m ∈ xShifts q := by
    simp only [xShifts, Finset.mem_Icc]
    have hfl := Int.floor_le (u - q.center.1)
    have hlt := Int.lt_floor_add_one (u - q.center.1)
    have hfc := Int.floor_le q.center.1
    have hlc := Int.lt_floor_add_one q.center.1
    constructor
    · exact_mod_cast (show (⌊q.center.1⌋ - 2 : ℝ) ≤ (-m : ℝ) by linarith [hu.1, hu.2])
    · exact_mod_cast (show (-m : ℝ) ≤ (⌊q.center.1⌋ + 2 : ℝ) by linarith [hu.1, hu.2])
  have hm1_mem : -m - 1 ∈ xShifts q := by
    simp only [xShifts, Finset.mem_Icc]
    have hfl := Int.floor_le (u - q.center.1)
    have hlt := Int.lt_floor_add_one (u - q.center.1)
    have hfc := Int.floor_le q.center.1
    have hlc := Int.lt_floor_add_one q.center.1
    constructor
    · exact_mod_cast (show (⌊q.center.1⌋ - 2 : ℝ) ≤ ((-m - 1 : ℤ) : ℝ) by
        push_cast; linarith [hu.1, hu.2])
    · exact_mod_cast (show ((-m - 1 : ℤ) : ℝ) ≤ (⌊q.center.1⌋ + 2 : ℝ) by
        push_cast; linarith [hu.1, hu.2])
  have hsub : ({-m, -m - 1} : Finset ℤ) ⊆ xShifts q := by
    intro i hi; simp only [Finset.mem_insert, Finset.mem_singleton] at hi
    rcases hi with rfl | rfl <;> assumption
  have hzero : ∀ i ∈ xShifts q, i ∉ ({-m, -m - 1} : Finset ℤ) → vertLen q (u + i) = 0 := by
    intro i _ hi
    simp only [Finset.mem_insert, Finset.mem_singleton, not_or] at hi
    apply vertLen_eq_zero_of_abs_ge q hθ0 hθ1
    have hfl := Int.floor_le (u - q.center.1)
    have hlt := Int.lt_floor_add_one (u - q.center.1)
    have hne : i + m ≥ 1 ∨ i + m ≤ -2 := by omega
    rcases hne with hge | hle
    · have hge' : (1 : ℝ) ≤ (i : ℝ) + (m : ℝ) := by exact_mod_cast hge
      have : (1 : ℝ) ≤ u + i - q.center.1 := by linarith
      linarith [le_abs_self (u + i - q.center.1)]
    · have hle' : (i : ℝ) + (m : ℝ) ≤ -2 := by exact_mod_cast hle
      have : u + i - q.center.1 ≤ -1 := by linarith
      linarith [neg_le_abs (u + i - q.center.1)]
  unfold xMarg
  rw [← Finset.sum_subset hsub hzero, Finset.sum_pair (by omega : -m ≠ -m - 1)]

/-- Exact constant value of `xMarg q u` on the overlap interval `|fract(u - c_x) - 1/2| ≤ a`. -/
private theorem xMarg_eq_on_overlap (q : UnitSquare)
    (hθ0 : 0 < q.angle) (hθ1 : q.angle ≤ Real.pi / 4) {u : ℝ} (hu : u ∈ Ico (0 : ℝ) 1)
    (hov : |Int.fract (u - q.center.1) - 1 / 2| ≤ (Real.cos q.angle + Real.sin q.angle - 1) / 2) :
    xMarg q u = (Real.cos q.angle + Real.sin q.angle - 1) /
      (Real.sin q.angle * Real.cos q.angle) := by
  rw [xMarg_eq_two_terms q hθ0 hθ1 hu]
  set m : ℤ := ⌊u - q.center.1⌋
  set t : ℝ := Int.fract (u - q.center.1)
  have ht_eq : u + (-m : ℤ) - q.center.1 = t := by
    push_cast; simp only [t, m, Int.fract]; ring
  have ht1_eq : u + (-m - 1 : ℤ) - q.center.1 = t - 1 := by
    push_cast; simp only [t, m, Int.fract]; ring
  have hcos1 : Real.cos q.angle ≤ 1 := Real.cos_le_one _
  have hov' := abs_le.mp hov
  have ht0 : 0 ≤ t := Int.fract_nonneg _
  have ht1 : t < 1 := Int.fract_lt_one _
  have h1 : vertLen q (u + (-m : ℤ)) =
      ((Real.cos q.angle + Real.sin q.angle) / 2 - t) /
        (Real.sin q.angle * Real.cos q.angle) := by
    have habs : |u + (-m : ℤ) - q.center.1| = t := by rw [ht_eq, abs_of_nonneg ht0]
    rw [vertLen_eq_ramp q hθ0 hθ1 (by rw [habs]; linarith) (by rw [habs]; linarith), habs]
  have h2 : vertLen q (u + (-m - 1 : ℤ)) =
      ((Real.cos q.angle + Real.sin q.angle) / 2 - (1 - t)) /
        (Real.sin q.angle * Real.cos q.angle) := by
    have habs : |u + (-m - 1 : ℤ) - q.center.1| = 1 - t := by
      rw [ht1_eq, abs_of_neg (by linarith)]; ring
    rw [vertLen_eq_ramp q hθ0 hθ1 (by rw [habs]; linarith) (by rw [habs]; linarith), habs]
  rw [h1, h2]
  ring

/-- Global upper bound `xMarg q u ≤ 1 / cos θ` for every `u ∈ [0, 1)`. -/
private theorem xMarg_le_inv_cos (q : UnitSquare)
    (hθ0 : 0 < q.angle) (hθ1 : q.angle ≤ Real.pi / 4) {u : ℝ} (hu : u ∈ Ico (0 : ℝ) 1) :
    xMarg q u ≤ 1 / Real.cos q.angle := by
  have hsin : 0 < Real.sin q.angle := Real.sin_pos_of_pos_of_lt_pi hθ0 (by linarith [Real.pi_pos])
  have hcos : 0 < Real.cos q.angle :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
  by_cases hov : |Int.fract (u - q.center.1) - 1 / 2| ≤
      (Real.cos q.angle + Real.sin q.angle - 1) / 2
  · rw [xMarg_eq_on_overlap q hθ0 hθ1 hu hov, div_le_div_iff₀ (mul_pos hsin hcos) hcos]
    nlinarith [Real.cos_le_one q.angle]
  · rw [xMarg_eq_two_terms q hθ0 hθ1 hu]
    set m : ℤ := ⌊u - q.center.1⌋
    set t : ℝ := Int.fract (u - q.center.1)
    have ht_eq : u + (-m : ℤ) - q.center.1 = t := by
      push_cast; simp only [t, m, Int.fract]; ring
    have ht1_eq : u + (-m - 1 : ℤ) - q.center.1 = t - 1 := by
      push_cast; simp only [t, m, Int.fract]; ring
    have ht0 : 0 ≤ t := Int.fract_nonneg _
    have ht1 : t < 1 := Int.fract_lt_one _
    have hgt := lt_abs.mp (lt_of_not_ge hov)
    rcases hgt with hbig | hsmall
    · have hz : vertLen q (u + (-m : ℤ)) = 0 := by
        apply vertLen_eq_zero_of_abs_ge q hθ0 hθ1
        rw [ht_eq, abs_of_nonneg ht0]; linarith
      rw [hz, zero_add]
      exact vertLen_le_inv_cos q hθ0 hθ1 _
    · have hz : vertLen q (u + (-m - 1 : ℤ)) = 0 := by
        apply vertLen_eq_zero_of_abs_ge q hθ0 hθ1
        rw [ht1_eq, abs_of_neg (by linarith)]; linarith
      rw [hz, add_zero]
      exact vertLen_le_inv_cos q hθ0 hθ1 _

/-- Vertical tip-zone bound: outside the overlap interval, whenever `tileCount q (u, v₀) = 0`
for some `v₀ ∈ [0, 1)`, we have `tileCount q (u, v) ≤ 1` for all `v ∈ [0, 1)`, hence
`xMarg q u - 1 ≤ -volume.real {v ∈ Ico 0 ε | tileCount q (u, v) = 0}`. -/
private theorem xMarg_tip_bound (q : UnitSquare)
    (hθ0 : 0 < q.angle) (hθ1 : q.angle ≤ Real.pi / 4) {ε : ℝ} (hε' : ε < 1)
    {u : ℝ} (hu : u ∈ Ico (0 : ℝ) 1)
    (htip : (Real.cos q.angle + Real.sin q.angle - 1) / 2 < |Int.fract (u - q.center.1) - 1 / 2|) :
    xMarg q u - 1 ≤ (1 / Real.cos q.angle - 1) -
      volume.real {v ∈ Ico (0 : ℝ) ε | tileCount q (u, v) = 0} := by
  classical
  have hcos : 0 < Real.cos q.angle :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
  have hcos1 : Real.cos q.angle ≤ 1 := Real.cos_le_one _
  have hsec : 0 ≤ 1 / Real.cos q.angle - 1 := by
    rw [sub_nonneg, one_le_div hcos]; exact hcos1
  by_cases hempty : {v ∈ Ico (0 : ℝ) ε | tileCount q (u, v) = 0} = ∅
  · rw [hempty, measureReal_empty, sub_zero]
    linarith [xMarg_le_inv_cos q hθ0 hθ1 hu]
  · obtain ⟨v₀, hv₀_mem, hv₀_zero⟩ := Set.nonempty_iff_ne_empty.mpr hempty
    -- Outside the overlap interval, at most ONE shift `i₀ ∈ xShifts q` can hit `q.openTile`.
    set m : ℤ := ⌊u - q.center.1⌋
    set t : ℝ := Int.fract (u - q.center.1)
    have hR1 : (Real.cos q.angle + Real.sin q.angle) / 2 < 1 := by
      linarith [cos_add_sin_lt_two q.angle]
    have huniq_i : ∃ i₀ : ℤ, ∀ i ∈ xShifts q, ∀ y : ℝ, (u + i, y) ∈ q.openTile → i = i₀ := by
      have hgt := lt_abs.mp htip
      have hfl := Int.floor_le (u - q.center.1)
      have hlt := Int.lt_floor_add_one (u - q.center.1)
      have ht_eq : u + (-m : ℤ) - q.center.1 = t := by
        push_cast; simp only [t, m, Int.fract]; ring
      have ht1_eq : u + (-m - 1 : ℤ) - q.center.1 = t - 1 := by
        push_cast; simp only [t, m, Int.fract]; ring
      have ht0 : 0 ≤ t := Int.fract_nonneg _
      have ht1 : t < 1 := Int.fract_lt_one _
      have h_no_hit : ∀ i : ℤ,
          (Real.cos q.angle + Real.sin q.angle) / 2 ≤ |u + i - q.center.1| →
          ∀ y : ℝ, (u + i, y) ∉ q.openTile := by
        intro i habs y hy
        have hmem : y ∈ Ioo (yLow q (u + i)) (yHigh q (u + i)) := by
          rw [← vertSlice_eq_Ioo q hθ0 hθ1 (u + i)]; exact hy
        have hpos : 0 < yHigh q (u + i) - yLow q (u + i) := sub_pos.mpr (hmem.1.trans hmem.2)
        have hv0 := vertLen_eq_zero_of_abs_ge q hθ0 hθ1 habs
        rw [vertLen, ← yHigh_sub_yLow q hθ0 hθ1 (u + i)] at hv0
        have := le_max_right 0 (yHigh q (u + i) - yLow q (u + i))
        linarith
      rcases hgt with hbig | hsmall
      · refine ⟨-m - 1, fun i _ y hy => ?_⟩
        by_contra hne
        apply h_no_hit i _ y hy
        by_cases hm_eq : i = -m
        · subst hm_eq; rw [ht_eq, abs_of_nonneg ht0]; linarith
        · have hcases : i + m ≥ 1 ∨ i + m ≤ -2 := by omega
          rcases hcases with hge | hle
          · have hge' : (1 : ℝ) ≤ (i : ℝ) + (m : ℝ) := by exact_mod_cast hge
            linarith [le_abs_self (u + i - q.center.1)]
          · have hle' : (i : ℝ) + (m : ℝ) ≤ -2 := by exact_mod_cast hle
            linarith [neg_le_abs (u + i - q.center.1)]
      · refine ⟨-m, fun i _ y hy => ?_⟩
        by_contra hne
        apply h_no_hit i _ y hy
        by_cases hm1_eq : i = -m - 1
        · subst hm1_eq; rw [ht1_eq, abs_of_neg (by linarith)]; linarith
        · have hcases : i + m ≥ 1 ∨ i + m ≤ -2 := by omega
          rcases hcases with hge | hle
          · have hge' : (1 : ℝ) ≤ (i : ℝ) + (m : ℝ) := by exact_mod_cast hge
            linarith [le_abs_self (u + i - q.center.1)]
          · have hle' : (i : ℝ) + (m : ℝ) ≤ -2 := by exact_mod_cast hle
            linarith [neg_le_abs (u + i - q.center.1)]
    obtain ⟨i₀, hi₀⟩ := huniq_i
    -- Show `yHigh q (u + i₀) - yLow q (u + i₀) ≤ 1`.
    have hlen_le : yHigh q (u + i₀) - yLow q (u + i₀) ≤ 1 := by
      by_contra hgt
      push Not at hgt
      obtain ⟨j, hj⟩ := interval_mod_one_hit (t := v₀) hgt
      have hopen : (u + i₀, v₀ + j) ∈ q.openTile := by
        change v₀ + j ∈ {y | (u + i₀, y) ∈ q.openTile}
        rw [vertSlice_eq_Ioo q hθ0 hθ1 (u + i₀)]
        exact hj
      have hi_mem : i₀ ∈ xShifts q := by
        have hfl := floor_mem_xShifts q hopen
        have : ⌊u + i₀⌋ = i₀ := Int.floor_eq_iff.mpr ⟨by linarith [hu.1], by linarith [hu.2]⟩
        rwa [this] at hfl
      have hj_mem : j ∈ yShifts q := by
        have hfl := floor_mem_yShifts q hopen
        have hv01 : v₀ ∈ Ico (0 : ℝ) 1 := Ico_subset_Ico_right hε'.le hv₀_mem
        have : ⌊v₀ + j⌋ = j := Int.floor_eq_iff.mpr ⟨by linarith [hv01.1], by linarith [hv01.2]⟩
        rwa [this] at hfl
      have hge1 : (1 : ℝ) ≤ tileCount q (u, v₀) := by
        unfold tileCount
        have h1 : (1 : ℝ) ≤ ∑ j' ∈ yShifts q,
            if (u + i₀, v₀ + j') ∈ q.openTile then (1 : ℝ) else 0 := by
          have := Finset.single_le_sum
            (f := fun j' : ℤ => if (u + i₀, v₀ + j') ∈ q.openTile then (1 : ℝ) else 0)
            (fun _ _ => by split_ifs <;> positivity) hj_mem
          simpa [hopen] using this
        exact h1.trans (Finset.single_le_sum
          (f := fun i' : ℤ => ∑ j' ∈ yShifts q,
            if (u + i', v₀ + j') ∈ q.openTile then (1 : ℝ) else 0)
          (fun _ _ => Finset.sum_nonneg fun _ _ => by split_ifs <;> positivity) hi_mem)
      linarith
    -- Hence `tileCount q (u, v) ≤ 1` for EVERY `v ∈ Ico 0 1`!
    have htc_le_one : ∀ v : ℝ, tileCount q (u, v) ≤ 1 := by
      intro v
      unfold tileCount
      have hsum_i : ∀ i ∈ xShifts q, i ≠ i₀ →
          (∑ j ∈ yShifts q, if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) = 0 := by
        intro i hi hne
        refine Finset.sum_eq_zero fun j _ => ?_
        have : (u + i, v + j) ∉ q.openTile := fun hp => hne (hi₀ i hi _ hp)
        simp [this]
      by_cases hi₀_mem : i₀ ∈ xShifts q
      · rw [Finset.sum_eq_single i₀ hsum_i (fun h => (h hi₀_mem).elim)]
        by_cases hex : ∃ j ∈ yShifts q, (u + i₀, v + j) ∈ q.openTile
        · obtain ⟨j₀, hj₀_mem, hj₀_hit⟩ := hex
          rw [Finset.sum_eq_single j₀]
          · simp [hj₀_hit]
          · intro j _ hne
            have : (u + i₀, v + j) ∉ q.openTile := by
              intro hp
              apply hne
              have h1 : v + j ∈ Ioo (yLow q (u + i₀)) (yHigh q (u + i₀)) := by
                rw [← vertSlice_eq_Ioo q hθ0 hθ1 (u + i₀)]; exact hp
              have h2 : v + j₀ ∈ Ioo (yLow q (u + i₀)) (yHigh q (u + i₀)) := by
                rw [← vertSlice_eq_Ioo q hθ0 hθ1 (u + i₀)]; exact hj₀_hit
              exact interval_mod_one_unique hlen_le h1 h2
            simp [this]
          · intro h; exact (h hj₀_mem).elim
        · push Not at hex
          rw [Finset.sum_eq_zero fun j hj => by simp [hex j hj]]
          norm_num
      · rw [Finset.sum_eq_zero fun i hi => hsum_i i hi (fun h => hi₀_mem (h ▸ hi))]
        norm_num
    -- Integrate `1 - tileCount q (u, v) ≥ indicator_{v ∈ [0,ε), tileCount=0} 1` on `[0, 1)`.
    let Z_u : Set ℝ := {v ∈ Ico (0 : ℝ) ε | tileCount q (u, v) = 0}
    have hZ_sub : Z_u ⊆ Ico (0 : ℝ) 1 := fun v hv => Ico_subset_Ico_right hε'.le hv.1
    have hZ_meas : MeasurableSet Z_u :=
      show MeasurableSet (Ico (0 : ℝ) ε ∩ {v : ℝ | tileCount q (u, v) = 0}) from
        measurableSet_Ico.inter ((measurableSet_singleton 0).preimage
          ((measurable_tileCount q).comp (measurable_const.prodMk measurable_id)))
    have hint_tc : IntegrableOn (fun v : ℝ => tileCount q (u, v)) (Ico (0 : ℝ) 1) := by
      unfold tileCount
      refine integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => ?_
      have hm : MeasurableSet {v : ℝ | (u + i, v + j) ∈ q.openTile} :=
        q.isOpen_openTile.measurableSet.preimage (by fun_prop)
      have heq : (fun v : ℝ => if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) =
          {v : ℝ | (u + i, v + j) ∈ q.openTile}.indicator (fun _ => (1 : ℝ)) := by
        ext v; by_cases hv : (u + i, v + j) ∈ q.openTile <;> simp [indicator, hv]
      rw [heq]; exact (integrableOn_const measure_Ico_lt_top.ne).indicator hm
    have h1_sub : 1 - xMarg q u = ∫ v in Ico (0 : ℝ) 1, (1 - tileCount q (u, v)) := by
      rw [integral_sub (integrableOn_const measure_Ico_lt_top.ne) hint_tc,
        setIntegral_const, smul_eq_mul, mul_one, measureReal_def, Real.volume_Ico,
        sub_zero, ENNReal.ofReal_one, ENNReal.toReal_one, integral_tileCount_snd q hθ0 hθ1 u]
    have hle_int : volume.real Z_u ≤ ∫ v in Ico (0 : ℝ) 1, (1 - tileCount q (u, v)) := by
      calc volume.real Z_u
          = ∫ _ in Z_u, (1 : ℝ) := by rw [setIntegral_const, smul_eq_mul, mul_one]
        _ = ∫ v in Z_u, (1 - tileCount q (u, v)) :=
            setIntegral_congr_fun hZ_meas fun v hv => by simp [hv.2]
        _ ≤ ∫ v in Ico (0 : ℝ) 1, (1 - tileCount q (u, v)) :=
            setIntegral_mono_set
              ((integrableOn_const measure_Ico_lt_top.ne).sub hint_tc)
              (ae_of_all _ fun v => sub_nonneg.mpr (htc_le_one v))
              (ae_of_all _ hZ_sub)
    linarith

/-! ### Horizontal marginal via 90-degree swap `qSwap` -/

private def qSwap (q : UnitSquare) : UnitSquare :=
  ⟨(q.center.2, -q.center.1), q.angle⟩

private theorem mem_openTile_iff_qSwap (q : UnitSquare) (x y : ℝ) :
    (x, y) ∈ q.openTile ↔ (y, -x) ∈ (qSwap q).openTile := by
  simp only [UnitSquare.openTile, mem_preimage, UnitSquare.coord, qSwap, mem_prod, mem_Ioo]
  constructor
  · rintro ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩; exact ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩
  · rintro ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩; exact ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩

private theorem volume_horizSlice (q : UnitSquare)
    (hθ0 : 0 < q.angle) (hθ1 : q.angle ≤ Real.pi / 4) (y : ℝ) :
    volume.real {x : ℝ | (x, y) ∈ q.openTile} = vertLen (qSwap q) y := by
  have heq : {x : ℝ | (x, y) ∈ q.openTile} =
      Neg.neg ⁻¹' {x' : ℝ | (y, x') ∈ (qSwap q).openTile} := by
    ext x; exact mem_openTile_iff_qSwap q x y
  have hm : MeasurableSet {x' : ℝ | (y, x') ∈ (qSwap q).openTile} :=
    (qSwap q).isOpen_openTile.measurableSet.preimage (by fun_prop)
  rw [heq, measureReal_def,
    (Measure.measurePreserving_neg (volume : Measure ℝ)).measure_preimage hm.nullMeasurableSet,
    ← measureReal_def]
  exact volume_vertSlice (qSwap q) hθ0 hθ1 y

private theorem integral_tileCount_fst (q : UnitSquare)
    (hθ0 : 0 < q.angle) (hθ1 : q.angle ≤ Real.pi / 4) (v : ℝ) :
    ∫ u in Ico (0 : ℝ) 1, tileCount q (u, v) = xMarg (qSwap q) v := by
  classical
  have hyShifts_eq : yShifts q = xShifts (qSwap q) := rfl
  have h_one (j : ℤ) :
      ∫ u in Ico (0 : ℝ) 1,
        (∑ i ∈ xShifts q, if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) =
        vertLen (qSwap q) (v + j) := by
    have hint_i (i : ℤ) : IntegrableOn
        (fun u : ℝ => if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) (Ico (0 : ℝ) 1) := by
      have hm : MeasurableSet {u : ℝ | (u + i, v + j) ∈ q.openTile} :=
        q.isOpen_openTile.measurableSet.preimage (by fun_prop)
      have heq : (fun u : ℝ => if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) =
          {u : ℝ | (u + i, v + j) ∈ q.openTile}.indicator (fun _ => (1 : ℝ)) := by
        ext u; by_cases hu : (u + i, v + j) ∈ q.openTile <;> simp [indicator, hu]
      rw [heq]; exact (integrableOn_const measure_Ico_lt_top.ne).indicator hm
    rw [integral_finsetSum _ (fun i _ => hint_i i)]
    have hvol_i (i : ℤ) :
        ∫ u in Ico (0 : ℝ) 1, (if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) =
          volume.real ({x : ℝ | (x, v + j) ∈ q.openTile} ∩ Ico (i : ℝ) (i + 1)) := by
      have hm : MeasurableSet {u : ℝ | (u + i, v + j) ∈ q.openTile} :=
        q.isOpen_openTile.measurableSet.preimage (by fun_prop)
      have heq : (fun u : ℝ => if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) =
          {u : ℝ | (u + i, v + j) ∈ q.openTile}.indicator (fun _ => (1 : ℝ)) := by
        ext u; by_cases hu : (u + i, v + j) ∈ q.openTile <;> simp [indicator, hu]
      rw [heq, setIntegral_indicator hm, setIntegral_const, smul_eq_mul, mul_one,
        measureReal_def, measureReal_def]
      congr 1
      have hmp := measurePreserving_add_right (volume : Measure ℝ) (i : ℝ)
      have hpre : (fun u : ℝ => u + i) ⁻¹'
          ({x : ℝ | (x, v + j) ∈ q.openTile} ∩ Ico (i : ℝ) (i + 1)) =
          Ico (0 : ℝ) 1 ∩ {u : ℝ | (u + i, v + j) ∈ q.openTile} := by
        ext u; simp only [mem_preimage, mem_inter_iff, mem_ofPred_eq, mem_Ico]
        constructor
        · rintro ⟨hq, h1, h2⟩; exact ⟨⟨by linarith, by linarith⟩, hq⟩
        · rintro ⟨⟨h1, h2⟩, hq⟩; exact ⟨hq, by linarith, by linarith⟩
      have hmeas : MeasurableSet
          ({x : ℝ | (x, v + j) ∈ q.openTile} ∩ Ico (i : ℝ) (i + 1)) :=
        (q.isOpen_openTile.measurableSet.preimage (by fun_prop)).inter measurableSet_Ico
      rw [← hmp.measure_preimage hmeas.nullMeasurableSet, hpre]
    simp_rw [hvol_i]
    have hcov : {x : ℝ | (x, v + j) ∈ q.openTile} =
        ⋃ i ∈ xShifts q, ({x : ℝ | (x, v + j) ∈ q.openTile} ∩ Ico (i : ℝ) (i + 1)) := by
      ext x; simp only [mem_iUnion, mem_inter_iff, mem_ofPred_eq, mem_Ico]
      constructor
      · intro hx
        exact ⟨⌊x⌋, floor_mem_xShifts q hx, hx, Int.floor_le x, Int.lt_floor_add_one x⟩
      · rintro ⟨_, _, hx, _⟩; exact hx
    have hdisj : Set.PairwiseDisjoint (↑(xShifts q) : Set ℤ)
        (fun i => {x : ℝ | (x, v + j) ∈ q.openTile} ∩ Ico (i : ℝ) (i + 1)) := by
      intro a _ b _ hab
      refine Disjoint.mono inter_subset_right inter_subset_right ?_
      rw [disjoint_left]; intro x hx1 hx2; apply hab
      have h1 : ⌊x⌋ = a := Int.floor_eq_iff.mpr hx1
      have h2 : ⌊x⌋ = b := Int.floor_eq_iff.mpr hx2
      omega
    have hm_i (i : ℤ) : MeasurableSet
        ({x : ℝ | (x, v + j) ∈ q.openTile} ∩ Ico (i : ℝ) (i + 1)) :=
      (q.isOpen_openTile.measurableSet.preimage (by fun_prop)).inter measurableSet_Ico
    have hfin_i (i : ℤ) :
        volume ({x : ℝ | (x, v + j) ∈ q.openTile} ∩ Ico (i : ℝ) (i + 1)) ≠ ⊤ :=
      ne_top_of_le_ne_top measure_Ico_lt_top.ne (measure_mono inter_subset_right)
    conv_rhs => rw [← volume_horizSlice q hθ0 hθ1 (v + j), hcov,
      measureReal_biUnion_finset hdisj (fun i _ => hm_i i) (fun i _ => hfin_i i)]
  have hswap : (fun u : ℝ => tileCount q (u, v)) =
      fun u : ℝ => ∑ j ∈ yShifts q, ∑ i ∈ xShifts q,
        if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0 := by
    ext u; unfold tileCount; exact Finset.sum_comm
  have hint_j (j : ℤ) : IntegrableOn
      (fun u : ℝ => ∑ i ∈ xShifts q, if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0)
      (Ico (0 : ℝ) 1) := by
    refine integrable_finsetSum _ fun i _ => ?_
    have hm : MeasurableSet {u : ℝ | (u + i, v + j) ∈ q.openTile} :=
      q.isOpen_openTile.measurableSet.preimage (by fun_prop)
    have heq : (fun u : ℝ => if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) =
        {u : ℝ | (u + i, v + j) ∈ q.openTile}.indicator (fun _ => (1 : ℝ)) := by
      ext u; by_cases hu : (u + i, v + j) ∈ q.openTile <;> simp [indicator, hu]
    rw [heq]; exact (integrableOn_const measure_Ico_lt_top.ne).indicator hm
  rw [hswap, integral_finsetSum _ (fun j _ => hint_j j)]
  unfold xMarg
  rw [← hyShifts_eq]
  exact Finset.sum_congr rfl fun j _ => h_one j

private theorem yMarg_tip_bound (q : UnitSquare)
    (hθ0 : 0 < q.angle) (hθ1 : q.angle ≤ Real.pi / 4) {ε : ℝ} (hε' : ε < 1)
    {v : ℝ} (hv : v ∈ Ico (0 : ℝ) 1)
    (htip : (Real.cos q.angle + Real.sin q.angle - 1) / 2 < |Int.fract (v - q.center.2) - 1 / 2|) :
    xMarg (qSwap q) v - 1 ≤ (1 / Real.cos q.angle - 1) -
      volume.real {u ∈ Ico (0 : ℝ) ε | tileCount q (u, v) = 0} := by
  classical
  have hcos : 0 < Real.cos q.angle :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
  have hsec : 0 ≤ 1 / Real.cos q.angle - 1 := by
    rw [sub_nonneg, one_le_div hcos]; exact Real.cos_le_one _
  by_cases hempty : {u ∈ Ico (0 : ℝ) ε | tileCount q (u, v) = 0} = ∅
  · rw [hempty, measureReal_empty, sub_zero]
    have hle : xMarg (qSwap q) v ≤ 1 / Real.cos q.angle := xMarg_le_inv_cos (qSwap q) hθ0 hθ1 hv
    linarith
  · obtain ⟨u₀, hu₀_mem, hu₀_zero⟩ := Set.nonempty_iff_ne_empty.mpr hempty
    set q' := qSwap q
    set m : ℤ := ⌊v - q.center.2⌋
    set t : ℝ := Int.fract (v - q.center.2)
    have hR1 : (Real.cos q.angle + Real.sin q.angle) / 2 < 1 := by
      linarith [cos_add_sin_lt_two q.angle]
    have huniq_j : ∃ j₀ : ℤ, ∀ j ∈ yShifts q, ∀ x : ℝ, (x, v + j) ∈ q.openTile → j = j₀ := by
      have hgt := lt_abs.mp htip
      have hfl := Int.floor_le (v - q.center.2)
      have hlt := Int.lt_floor_add_one (v - q.center.2)
      have ht_eq : v + (-m : ℤ) - q.center.2 = t := by
        push_cast; simp only [t, m, Int.fract]; ring
      have ht1_eq : v + (-m - 1 : ℤ) - q.center.2 = t - 1 := by
        push_cast; simp only [t, m, Int.fract]; ring
      have ht0 : 0 ≤ t := Int.fract_nonneg _
      have ht1 : t < 1 := Int.fract_lt_one _
      have h_no_hit : ∀ j : ℤ,
          (Real.cos q.angle + Real.sin q.angle) / 2 ≤ |v + j - q.center.2| →
          ∀ x : ℝ, (x, v + j) ∉ q.openTile := by
        intro j habs x hx
        have hx' : (v + j, -x) ∈ q'.openTile := (mem_openTile_iff_qSwap q x (v + j)).mp hx
        have hmem : -x ∈ Ioo (yLow q' (v + j)) (yHigh q' (v + j)) := by
          rw [← vertSlice_eq_Ioo q' hθ0 hθ1 (v + j)]; exact hx'
        have hpos : 0 < yHigh q' (v + j) - yLow q' (v + j) := sub_pos.mpr (hmem.1.trans hmem.2)
        have hv0 := vertLen_eq_zero_of_abs_ge q' hθ0 hθ1 habs
        rw [vertLen, ← yHigh_sub_yLow q' hθ0 hθ1 (v + j)] at hv0
        have := le_max_right 0 (yHigh q' (v + j) - yLow q' (v + j))
        linarith
      rcases hgt with hbig | hsmall
      · refine ⟨-m - 1, fun j _ x hx => ?_⟩
        by_contra hne
        apply h_no_hit j _ x hx
        by_cases hm_eq : j = -m
        · subst hm_eq; rw [ht_eq, abs_of_nonneg ht0]; linarith
        · have hcases : j + m ≥ 1 ∨ j + m ≤ -2 := by omega
          rcases hcases with hge | hle
          · have hge' : (1 : ℝ) ≤ (j : ℝ) + (m : ℝ) := by exact_mod_cast hge
            linarith [le_abs_self (v + j - q.center.2)]
          · have hle' : (j : ℝ) + (m : ℝ) ≤ -2 := by exact_mod_cast hle
            linarith [neg_le_abs (v + j - q.center.2)]
      · refine ⟨-m, fun j _ x hx => ?_⟩
        by_contra hne
        apply h_no_hit j _ x hx
        by_cases hm1_eq : j = -m - 1
        · subst hm1_eq; rw [ht1_eq, abs_of_neg (by linarith)]; linarith
        · have hcases : j + m ≥ 1 ∨ j + m ≤ -2 := by omega
          rcases hcases with hge | hle
          · have hge' : (1 : ℝ) ≤ (j : ℝ) + (m : ℝ) := by exact_mod_cast hge
            linarith [le_abs_self (v + j - q.center.2)]
          · have hle' : (j : ℝ) + (m : ℝ) ≤ -2 := by exact_mod_cast hle
            linarith [neg_le_abs (v + j - q.center.2)]
    obtain ⟨j₀, hj₀⟩ := huniq_j
    have hlen_le : yHigh q' (v + j₀) - yLow q' (v + j₀) ≤ 1 := by
      by_contra hgt
      push Not at hgt
      have hgt' : 1 < (-yLow q' (v + j₀)) - (-yHigh q' (v + j₀)) := by linarith
      obtain ⟨i, hi⟩ := interval_mod_one_hit (t := u₀) hgt'
      have hopen' : (v + j₀, -(u₀ + i)) ∈ q'.openTile := by
        change -(u₀ + i) ∈ {x' | (v + j₀, x') ∈ q'.openTile}
        rw [vertSlice_eq_Ioo q' hθ0 hθ1 (v + j₀)]
        exact ⟨by linarith [hi.2], by linarith [hi.1]⟩
      have hopen : (u₀ + i, v + j₀) ∈ q.openTile :=
        (mem_openTile_iff_qSwap q (u₀ + i) (v + j₀)).mpr hopen'
      have hi_mem : i ∈ xShifts q := by
        have hfl := floor_mem_xShifts q hopen
        have hu01 : u₀ ∈ Ico (0 : ℝ) 1 := Ico_subset_Ico_right hε'.le hu₀_mem
        have : ⌊u₀ + i⌋ = i := Int.floor_eq_iff.mpr ⟨by linarith [hu01.1], by linarith [hu01.2]⟩
        rwa [this] at hfl
      have hj_mem : j₀ ∈ yShifts q := by
        have hfl := floor_mem_yShifts q hopen
        have : ⌊v + j₀⌋ = j₀ := Int.floor_eq_iff.mpr ⟨by linarith [hv.1], by linarith [hv.2]⟩
        rwa [this] at hfl
      have hge1 : (1 : ℝ) ≤ tileCount q (u₀, v) := by
        unfold tileCount
        have h1 : (1 : ℝ) ≤ ∑ j' ∈ yShifts q,
            if (u₀ + i, v + j') ∈ q.openTile then (1 : ℝ) else 0 := by
          have := Finset.single_le_sum
            (f := fun j' : ℤ => if (u₀ + i, v + j') ∈ q.openTile then (1 : ℝ) else 0)
            (fun _ _ => by split_ifs <;> positivity) hj_mem
          simpa [hopen] using this
        exact h1.trans (Finset.single_le_sum
          (f := fun i' : ℤ => ∑ j' ∈ yShifts q,
            if (u₀ + i', v + j') ∈ q.openTile then (1 : ℝ) else 0)
          (fun _ _ => Finset.sum_nonneg fun _ _ => by split_ifs <;> positivity) hi_mem)
      linarith
    have htc_le_one : ∀ u : ℝ, tileCount q (u, v) ≤ 1 := by
      intro u
      unfold tileCount
      rw [Finset.sum_comm]
      have hsum_j : ∀ j ∈ yShifts q, j ≠ j₀ →
          (∑ i ∈ xShifts q, if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) = 0 := by
        intro j hj hne
        refine Finset.sum_eq_zero fun i _ => ?_
        have : (u + i, v + j) ∉ q.openTile := fun hp => hne (hj₀ j hj _ hp)
        simp [this]
      by_cases hj₀_mem : j₀ ∈ yShifts q
      · rw [Finset.sum_eq_single j₀ hsum_j (fun h => (h hj₀_mem).elim)]
        by_cases hex : ∃ i ∈ xShifts q, (u + i, v + j₀) ∈ q.openTile
        · obtain ⟨i₀, hi₀_mem, hi₀_hit⟩ := hex
          rw [Finset.sum_eq_single i₀]
          · simp [hi₀_hit]
          · intro i _ hne
            have : (u + i, v + j₀) ∉ q.openTile := by
              intro hp
              apply hne
              have h1 : -(u + i) ∈ Ioo (yLow q' (v + j₀)) (yHigh q' (v + j₀)) := by
                rw [← vertSlice_eq_Ioo q' hθ0 hθ1 (v + j₀)]
                exact (mem_openTile_iff_qSwap q ..).mp hp
              have h2 : -(u + i₀) ∈ Ioo (yLow q' (v + j₀)) (yHigh q' (v + j₀)) := by
                rw [← vertSlice_eq_Ioo q' hθ0 hθ1 (v + j₀)]
                exact (mem_openTile_iff_qSwap q ..).mp hi₀_hit
              have h1' : u + i ∈ Ioo (-yHigh q' (v + j₀)) (-yLow q' (v + j₀)) :=
                ⟨by linarith [h1.2], by linarith [h1.1]⟩
              have h2' : u + i₀ ∈ Ioo (-yHigh q' (v + j₀)) (-yLow q' (v + j₀)) :=
                ⟨by linarith [h2.2], by linarith [h2.1]⟩
              exact interval_mod_one_unique (by linarith) h1' h2'
            simp [this]
          · intro h; exact (h hi₀_mem).elim
        · push Not at hex
          rw [Finset.sum_eq_zero fun i hi => by simp [hex i hi]]
          norm_num
      · rw [Finset.sum_eq_zero fun j hj => hsum_j j hj (fun h => hj₀_mem (h ▸ hj))]
        norm_num
    let Z_v : Set ℝ := {u ∈ Ico (0 : ℝ) ε | tileCount q (u, v) = 0}
    have hZ_sub : Z_v ⊆ Ico (0 : ℝ) 1 := fun u hu => Ico_subset_Ico_right hε'.le hu.1
    have hZ_meas : MeasurableSet Z_v :=
      show MeasurableSet (Ico (0 : ℝ) ε ∩ {u : ℝ | tileCount q (u, v) = 0}) from
        measurableSet_Ico.inter ((measurableSet_singleton 0).preimage
          ((measurable_tileCount q).comp (measurable_id.prodMk measurable_const)))
    have hint_tc : IntegrableOn (fun u : ℝ => tileCount q (u, v)) (Ico (0 : ℝ) 1) := by
      unfold tileCount
      refine integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => ?_
      have hm : MeasurableSet {u : ℝ | (u + i, v + j) ∈ q.openTile} :=
        q.isOpen_openTile.measurableSet.preimage (by fun_prop)
      have heq : (fun u : ℝ => if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) =
          {u : ℝ | (u + i, v + j) ∈ q.openTile}.indicator (fun _ => (1 : ℝ)) := by
        ext u; by_cases hu : (u + i, v + j) ∈ q.openTile <;> simp [indicator, hu]
      rw [heq]; exact (integrableOn_const measure_Ico_lt_top.ne).indicator hm
    have h1_sub : 1 - xMarg q' v = ∫ u in Ico (0 : ℝ) 1, (1 - tileCount q (u, v)) := by
      rw [integral_sub (integrableOn_const measure_Ico_lt_top.ne) hint_tc,
        setIntegral_const, smul_eq_mul, mul_one, measureReal_def, Real.volume_Ico,
        sub_zero, ENNReal.ofReal_one, ENNReal.toReal_one, integral_tileCount_fst q hθ0 hθ1 v]
    have hle_int : volume.real Z_v ≤ ∫ u in Ico (0 : ℝ) 1, (1 - tileCount q (u, v)) := by
      calc volume.real Z_v
          = ∫ _ in Z_v, (1 : ℝ) := by rw [setIntegral_const, smul_eq_mul, mul_one]
        _ = ∫ u in Z_v, (1 - tileCount q (u, v)) :=
            setIntegral_congr_fun hZ_meas fun u hu => by simp [hu.2]
        _ ≤ ∫ u in Ico (0 : ℝ) 1, (1 - tileCount q (u, v)) :=
            setIntegral_mono_set
              ((integrableOn_const measure_Ico_lt_top.ne).sub hint_tc)
              (ae_of_all _ fun u => sub_nonneg.mpr (htc_le_one u))
              (ae_of_all _ hZ_sub)
    linarith

/-! ## Section 5: Overlap measure bound and proof of Theorem 1 -/

/-- The subset of `[0, 1)` where `|fract(u - c) - 1/2| ≤ a` has measure at most `2 * a`. -/
private theorem volume_overlap_le (c : ℝ) {a : ℝ} (ha0 : 0 ≤ a) :
    volume.real {u ∈ Ico (0 : ℝ) 1 | |Int.fract (u - c) - 1 / 2| ≤ a} ≤ 2 * a := by
  let c₀ : ℝ := Int.fract c
  have hc0 : 0 ≤ c₀ := Int.fract_nonneg c
  have hc1 : c₀ < 1 := Int.fract_lt_one c
  have hfr_eq (u : ℝ) : Int.fract (u - c) = Int.fract (u - c₀) := by
    have : u - c = (u - c₀) + (-⌊c⌋ : ℤ) := by
      push_cast; simp only [c₀, Int.fract]; ring
    rw [this, Int.fract_add_intCast]
  let A₁ : Set ℝ := Ico c₀ 1 ∩ Icc (c₀ + 1 / 2 - a) (c₀ + 1 / 2 + a)
  let A₂ : Set ℝ := Ico 0 c₀ ∩ Icc (c₀ - 1 / 2 - a) (c₀ - 1 / 2 + a)
  let A₂' : Set ℝ := Ico 1 (1 + c₀) ∩ Icc (c₀ + 1 / 2 - a) (c₀ + 1 / 2 + a)
  have hsub : {u ∈ Ico (0 : ℝ) 1 | |Int.fract (u - c) - 1 / 2| ≤ a} ⊆ A₁ ∪ A₂ := by
    intro u ⟨⟨hu0, hu1⟩, habs⟩
    rw [hfr_eq] at habs
    rcases le_or_gt c₀ u with hge | hlt
    · left
      have hfr : Int.fract (u - c₀) = u - c₀ := Int.fract_eq_self.mpr ⟨by linarith, by linarith⟩
      rw [hfr, abs_le] at habs
      exact ⟨⟨hge, hu1⟩, ⟨by linarith, by linarith⟩⟩
    · right
      have hfr : Int.fract (u - c₀) = u - c₀ + 1 := by
        have h1 : u - c₀ = (-1 : ℤ) + (u - c₀ + 1) := by push_cast; ring
        conv_lhs => rw [h1]
        rw [Int.fract_intCast_add, Int.fract_eq_self.mpr ⟨by linarith, by linarith⟩]
      rw [hfr, abs_le] at habs
      exact ⟨⟨hu0, hlt⟩, ⟨by linarith, by linarith⟩⟩
  have hshift : volume A₂ = volume A₂' := by
    have hmp := measurePreserving_add_right (volume : Measure ℝ) (1 : ℝ)
    have hpre : (fun u : ℝ => u + 1) ⁻¹' A₂' = A₂ := by
      ext u; simp only [mem_preimage, mem_inter_iff, mem_Ico, mem_Icc, A₂, A₂']
      constructor
      · rintro ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩; exact ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩
      · rintro ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩; exact ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩
    have hm : MeasurableSet A₂' := measurableSet_Ico.inter measurableSet_Icc
    rw [← hpre, hmp.measure_preimage hm.nullMeasurableSet]
  have hdisj : Disjoint A₁ A₂' := by
    rw [disjoint_left]; intro u h1 h2; linarith [h1.1.2, h2.1.1]
  have hunion_sub : A₁ ∪ A₂' ⊆ Icc (c₀ + 1 / 2 - a) (c₀ + 1 / 2 + a) :=
    union_subset inter_subset_right inter_subset_right
  have hvol_le : volume {u ∈ Ico (0 : ℝ) 1 | |Int.fract (u - c) - 1 / 2| ≤ a} ≤
      ENNReal.ofReal (2 * a) := by
    calc volume {u ∈ Ico (0 : ℝ) 1 | |Int.fract (u - c) - 1 / 2| ≤ a}
        ≤ volume (A₁ ∪ A₂) := measure_mono hsub
      _ ≤ volume A₁ + volume A₂ := measure_union_le ..
      _ = volume A₁ + volume A₂' := by rw [hshift]
      _ = volume (A₁ ∪ A₂') :=
          (measure_union hdisj (measurableSet_Ico.inter measurableSet_Icc)).symm
      _ ≤ volume (Icc (c₀ + 1 / 2 - a) (c₀ + 1 / 2 + a)) := measure_mono hunion_sub
      _ = ENNReal.ofReal (2 * a) := by
          rw [Real.volume_Icc]; congr 1; ring
  rw [measureReal_def]
  exact (ENNReal.toReal_mono ENNReal.ofReal_ne_top hvol_le).trans_eq
    (ENNReal.toReal_ofReal (by linarith))

/-- Core proof of Theorem 1 in the reduced regime `0 < ε < 1`, `0 < q.angle ≤ π/4`. -/
private theorem one_sub_integral_extraSquareTest_le_pos (q : UnitSquare) {ε : ℝ}
    (hε : 0 < ε) (hε' : ε < 1) (hθ0 : 0 < q.angle) (hθ1 : q.angle ≤ Real.pi / 4) :
    1 - ∫ p in q.closedTile, extraSquareTest ε p ≤
      2 * ε * (1 / Real.cos q.angle - 1) / (1 - ε) ^ 2 := by
  classical
  have h1me : 0 < 1 - ε := sub_pos.mpr hε'
  rw [le_div_iff₀ (sq_pos_of_pos h1me), mul_comm (1 - ∫ p in q.closedTile, extraSquareTest ε p)]
  rw [tile_discrepancy_eq_strips q hε.le hε']
  set θ := q.angle
  set a := (Real.cos θ + Real.sin θ - 1) / 2
  set L := (Real.cos θ + Real.sin θ - 1) / (Real.sin θ * Real.cos θ)
  have hsin : 0 < Real.sin θ := Real.sin_pos_of_pos_of_lt_pi hθ0 (by linarith [Real.pi_pos])
  have hcos : 0 < Real.cos θ :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
  have ha0 : 0 ≤ a := by dsimp only [a]; linarith [cos_add_sin_gt_one hθ0 hθ1]
  have ha1 : a ≤ 1 / 2 := by dsimp only [a]; linarith [cos_add_sin_lt_two θ]
  let Ex : Set ℝ := {u ∈ Ico (0 : ℝ) ε | |Int.fract (u - q.center.1) - 1 / 2| ≤ a}
  let Ey : Set ℝ := {v ∈ Ico (0 : ℝ) ε | |Int.fract (v - q.center.2) - 1 / 2| ≤ a}
  let Z : Set Point := {p ∈ Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε | tileCount q p = 0}
  let Tx : Set Point := {p ∈ Z | p.1 ∉ Ex}
  let Ty : Set Point := {p ∈ Z | p.2 ∉ Ey}
  have hEx_meas : MeasurableSet Ex :=
    show MeasurableSet (Ico (0 : ℝ) ε ∩ {u : ℝ | |Int.fract (u - q.center.1) - 1 / 2| ≤ a}) from
      measurableSet_Ico.inter (measurableSet_le
        (continuous_abs.measurable.comp
          ((measurable_fract.comp (measurable_id.sub measurable_const)).sub measurable_const))
        measurable_const)
  have hEy_meas : MeasurableSet Ey :=
    show MeasurableSet (Ico (0 : ℝ) ε ∩ {v : ℝ | |Int.fract (v - q.center.2) - 1 / 2| ≤ a}) from
      measurableSet_Ico.inter (measurableSet_le
        (continuous_abs.measurable.comp
          ((measurable_fract.comp (measurable_id.sub measurable_const)).sub measurable_const))
        measurable_const)
  have hZ_meas : MeasurableSet Z :=
    show MeasurableSet ((Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε) ∩ {p : Point | tileCount q p = 0}) from
      (measurableSet_Ico.prod measurableSet_Ico).inter
        ((measurableSet_singleton 0).preimage (measurable_tileCount q))
  have hTx_meas : MeasurableSet Tx :=
    show MeasurableSet (Z ∩ (Prod.fst ⁻¹' Exᶜ)) from
      hZ_meas.inter (hEx_meas.compl.preimage measurable_fst)
  have hTy_meas : MeasurableSet Ty :=
    show MeasurableSet (Z ∩ (Prod.snd ⁻¹' Eyᶜ)) from
      hZ_meas.inter (hEy_meas.compl.preimage measurable_snd)
  have hfin_rect (a₁ b₁ c₁ d₁ : ℝ) : volume (Ico a₁ b₁ ×ˢ Ico c₁ d₁) ≠ ⊤ := by
    rw [Measure.volume_eq_prod, Measure.prod_prod, Real.volume_Ico, Real.volume_Ico]
    exact ENNReal.mul_ne_top ENNReal.ofReal_ne_top ENNReal.ofReal_ne_top
  -- 1. Corner bound: `-(∫_{[0,ε)^2} (tileCount - 1)) ≤ volume.real Tx + volume.real Ty + wx * wy`.
  have hcorner : -(∫ p in Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε, (tileCount q p - 1)) ≤
      volume.real Tx + volume.real Ty + volume.real Ex * volume.real Ey := by
    have h1 : -(∫ p in Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε, (tileCount q p - 1)) =
        ∫ p in Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε, (1 - tileCount q p) := by
      rw [← integral_neg]; congr 1; ext p; ring
    have hle_ind : ∀ p ∈ Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε,
        1 - tileCount q p ≤ Z.indicator (fun _ => (1 : ℝ)) p := by
      intro p hp
      by_cases h0 : tileCount q p = 0
      · have hpZ : p ∈ Z := ⟨hp, h0⟩
        simp [indicator, hpZ, h0]
      · have hge1 : (1 : ℝ) ≤ tileCount q p := by
          unfold tileCount at h0 ⊢
          by_contra hlt
          push Not at hlt
          apply h0
          refine Finset.sum_eq_zero fun i hi => Finset.sum_eq_zero fun j hj => ?_
          by_contra hne
          have hmem : (p.1 + i, p.2 + j) ∈ q.openTile := by
            by_contra hm; exact hne (by simp [hm])
          have h1 : (1 : ℝ) ≤ ∑ j' ∈ yShifts q,
              if (p.1 + i, p.2 + j') ∈ q.openTile then (1 : ℝ) else 0 := by
            have := Finset.single_le_sum
              (f := fun j' : ℤ => if (p.1 + i, p.2 + j') ∈ q.openTile then (1 : ℝ) else 0)
              (fun _ _ => by split_ifs <;> positivity) hj
            simpa [hmem] using this
          have := h1.trans (Finset.single_le_sum
            (f := fun i' : ℤ => ∑ j' ∈ yShifts q,
              if (p.1 + i', p.2 + j') ∈ q.openTile then (1 : ℝ) else 0)
            (fun _ _ => Finset.sum_nonneg fun _ _ => by split_ifs <;> positivity) hi)
          linarith
        have hpZ : p ∉ Z := fun h => h0 h.2
        simp [indicator, hpZ]; linarith
    have hint1 : IntegrableOn (fun p => 1 - tileCount q p) (Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε) :=
      (integrableOn_const (hfin_rect 0 ε 0 ε)).sub (integrableOn_tileCount q _ (hfin_rect 0 ε 0 ε))
    have hintZ : IntegrableOn (Z.indicator fun _ => (1 : ℝ)) (Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε) :=
      (integrableOn_const (hfin_rect 0 ε 0 ε)).indicator hZ_meas
    have hZ_sub_eps : Z ⊆ Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε := fun _ h => h.1
    have hvol_Z : ∫ p in Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε, Z.indicator (fun _ => (1 : ℝ)) p =
        volume.real Z := by
      rw [setIntegral_indicator hZ_meas, inter_eq_right.mpr hZ_sub_eps,
        setIntegral_const, smul_eq_mul, mul_one]
    have hZ_cov : Z ⊆ Tx ∪ Ty ∪ (Ex ×ˢ Ey) := by
      intro p hp
      by_cases hx : p.1 ∈ Ex
      · by_cases hy : p.2 ∈ Ey
        · exact Or.inr ⟨hx, hy⟩
        · exact Or.inl (Or.inr ⟨hp, hy⟩)
      · exact Or.inl (Or.inl ⟨hp, hx⟩)
    have hvol_prod : volume.real (Ex ×ˢ Ey) = volume.real Ex * volume.real Ey := by
      rw [measureReal_def, measureReal_def, measureReal_def, Measure.volume_eq_prod,
        Measure.prod_prod, ENNReal.toReal_mul]
    have hfin_Tx : volume Tx ≠ ⊤ :=
      ne_top_of_le_ne_top (hfin_rect 0 ε 0 ε) (measure_mono fun _ h => h.1.1)
    have hfin_Ty : volume Ty ≠ ⊤ :=
      ne_top_of_le_ne_top (hfin_rect 0 ε 0 ε) (measure_mono fun _ h => h.1.1)
    have hfin_ExEy : volume (Ex ×ˢ Ey) ≠ ⊤ :=
      ne_top_of_le_ne_top (hfin_rect 0 ε 0 ε)
        (measure_mono (Set.prod_mono (fun _ h => h.1) (fun _ h => h.1)))
    have hZ_vol_le : volume.real Z ≤
        volume.real Tx + volume.real Ty + volume.real Ex * volume.real Ey := by
      rw [← hvol_prod]
      have h1' : volume Z ≤ volume Tx + volume Ty + volume (Ex ×ˢ Ey) := by
        calc volume Z ≤ volume (Tx ∪ Ty ∪ (Ex ×ˢ Ey)) := measure_mono hZ_cov
          _ ≤ volume (Tx ∪ Ty) + volume (Ex ×ˢ Ey) := measure_union_le ..
          _ ≤ volume Tx + volume Ty + volume (Ex ×ˢ Ey) := by
              gcongr; exact measure_union_le ..
      rw [measureReal_def, measureReal_def, measureReal_def, measureReal_def]
      calc (volume Z).toReal
          ≤ (volume Tx + volume Ty + volume (Ex ×ˢ Ey)).toReal :=
            ENNReal.toReal_mono (ENNReal.add_ne_top.mpr
              ⟨ENNReal.add_ne_top.mpr ⟨hfin_Tx, hfin_Ty⟩, hfin_ExEy⟩) h1'
        _ = (volume Tx).toReal + (volume Ty).toReal + (volume (Ex ×ˢ Ey)).toReal := by
            rw [ENNReal.toReal_add (ENNReal.add_ne_top.mpr ⟨hfin_Tx, hfin_Ty⟩) hfin_ExEy,
              ENNReal.toReal_add hfin_Tx hfin_Ty]
    rw [h1]
    exact (setIntegral_mono_on hint1 hintZ (measurableSet_Ico.prod measurableSet_Ico)
      hle_ind).trans (hvol_Z.le.trans hZ_vol_le)
  -- 2. Vertical strip bound using Fubini + overlap equality + tip bound.
  have hx_strip : ∫ p in Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) 1, (tileCount q p - 1) ≤
      ε * (1 / Real.cos θ - 1) - (1 / Real.cos θ - L) * volume.real Ex - volume.real Tx := by
    have hint_s : IntegrableOn (fun p : Point => tileCount q p - 1)
        (Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) 1) :=
      (integrableOn_tileCount q _ (hfin_rect 0 ε 0 1)).sub (integrableOn_const (hfin_rect 0 ε 0 1))
    rw [Measure.volume_eq_prod, setIntegral_prod _ (by rwa [Measure.volume_eq_prod] at hint_s)]
    have hinner (u : ℝ) :
        ∫ v in Ico (0 : ℝ) 1, (tileCount q (u, v) - 1) = xMarg q u - 1 := by
      have hint_v : IntegrableOn (fun v : ℝ => tileCount q (u, v)) (Ico (0 : ℝ) 1) := by
        unfold tileCount
        refine integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => ?_
        have hm : MeasurableSet {v : ℝ | (u + i, v + j) ∈ q.openTile} :=
          q.isOpen_openTile.measurableSet.preimage (by fun_prop)
        have heq : (fun v : ℝ => if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) =
            {v : ℝ | (u + i, v + j) ∈ q.openTile}.indicator (fun _ => (1 : ℝ)) := by
          ext v; by_cases hv : (u + i, v + j) ∈ q.openTile <;> simp [indicator, hv]
        rw [heq]; exact (integrableOn_const measure_Ico_lt_top.ne).indicator hm
      rw [integral_sub hint_v (integrableOn_const measure_Ico_lt_top.ne),
        integral_tileCount_snd q hθ0 hθ1 u, setIntegral_const, smul_eq_mul, mul_one,
        measureReal_def, Real.volume_Ico, sub_zero, ENNReal.ofReal_one, ENNReal.toReal_one]
    simp_rw [hinner]
    let fx (u : ℝ) : ℝ :=
      (1 / Real.cos θ - 1) -
      Ex.indicator (fun _ => 1 / Real.cos θ - L) u -
      ∫ v in Ico (0 : ℝ) ε, Tx.indicator (fun _ => (1 : ℝ)) (u, v)
    have hpt : ∀ u ∈ Ico (0 : ℝ) ε, xMarg q u - 1 ≤ fx u := by
      intro u hu
      have hu1 : u ∈ Ico (0 : ℝ) 1 := Ico_subset_Ico_right hε'.le hu
      by_cases huE : u ∈ Ex
      · have hTx_zero : ∫ v in Ico (0 : ℝ) ε, Tx.indicator (fun _ => (1 : ℝ)) (u, v) = 0 := by
          refine setIntegral_eq_zero_of_forall_eq_zero fun v _ => ?_
          have : (u, v) ∉ Tx := fun h => h.2 huE
          simp [indicator, this]
        have hov := xMarg_eq_on_overlap q hθ0 hθ1 hu1 huE.2
        dsimp only [fx]
        rw [indicator_of_mem huE, hTx_zero, hov]
        linarith
      · have htip : a < |Int.fract (u - q.center.1) - 1 / 2| := by
          by_contra hle; push Not at hle; exact huE ⟨hu, hle⟩
        have hTx_eq : ∫ v in Ico (0 : ℝ) ε, Tx.indicator (fun _ => (1 : ℝ)) (u, v) =
            volume.real {v ∈ Ico (0 : ℝ) ε | tileCount q (u, v) = 0} := by
          have hm_v : MeasurableSet {v : ℝ | tileCount q (u, v) = 0} :=
            (measurableSet_singleton 0).preimage
              ((measurable_tileCount q).comp (measurable_const.prodMk measurable_id))
          have hcongr : ∀ v ∈ Ico (0 : ℝ) ε,
              Tx.indicator (fun _ => (1 : ℝ)) (u, v) =
                {v : ℝ | tileCount q (u, v) = 0}.indicator (fun _ => (1 : ℝ)) v := by
            intro v hv
            by_cases h0 : tileCount q (u, v) = 0
            · have hp : (u, v) ∈ Tx := ⟨⟨⟨hu, hv⟩, h0⟩, huE⟩
              simp [indicator, hp, h0]
            · have hp : (u, v) ∉ Tx := fun h => h0 h.1.2
              simp [indicator, hp, h0]
          rw [setIntegral_congr_fun measurableSet_Ico hcongr, setIntegral_indicator hm_v,
            setIntegral_const, smul_eq_mul, mul_one]
          rfl
        dsimp only [fx]
        rw [indicator_of_notMem huE, hTx_eq]
        simpa only [sub_zero] using xMarg_tip_bound q hθ0 hθ1 hε' hu1 htip
    have hint_lhs : IntegrableOn (fun u : ℝ => xMarg q u - 1) (Ico (0 : ℝ) ε) := by
      have hint_s_prod : Integrable (fun p : Point => tileCount q p - 1)
          ((volume.restrict (Ico (0 : ℝ) ε)).prod (volume.restrict (Ico (0 : ℝ) 1))) := by
        rwa [IntegrableOn, Measure.volume_eq_prod, ← Measure.prod_restrict] at hint_s
      have h' := hint_s_prod.integral_prod_left
      unfold IntegrableOn
      simpa only [hinner] using h'
    have hint_Tx_ind : IntegrableOn (Tx.indicator fun _ => (1 : ℝ))
        (Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε) :=
      (integrableOn_const (hfin_rect 0 ε 0 ε)).indicator hTx_meas
    have hint_Tx_slice : IntegrableOn
        (fun u : ℝ => ∫ v in Ico (0 : ℝ) ε, Tx.indicator (fun _ => (1 : ℝ)) (u, v))
        (Ico (0 : ℝ) ε) := by
      rw [IntegrableOn, Measure.volume_eq_prod, ← Measure.prod_restrict] at hint_Tx_ind
      exact hint_Tx_ind.integral_prod_left
    have hint_sub1 : IntegrableOn
        (fun u : ℝ => (1 / Real.cos θ - 1) - Ex.indicator (fun _ => 1 / Real.cos θ - L) u)
        (Ico (0 : ℝ) ε) :=
      (integrableOn_const measure_Ico_lt_top.ne).sub
        ((integrableOn_const measure_Ico_lt_top.ne).indicator hEx_meas)
    have hint_fx : IntegrableOn fx (Ico (0 : ℝ) ε) := hint_sub1.sub hint_Tx_slice
    have hvol_Tx : ∫ u in Ico (0 : ℝ) ε,
        ∫ v in Ico (0 : ℝ) ε, Tx.indicator (fun _ => (1 : ℝ)) (u, v) = volume.real Tx := by
      have hTx_sub : Tx ⊆ Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε := fun _ h => h.1.1
      rw [← setIntegral_prod _ (by rwa [Measure.volume_eq_prod] at hint_Tx_ind),
        ← Measure.volume_eq_prod, setIntegral_indicator hTx_meas,
        inter_eq_right.mpr hTx_sub, setIntegral_const, smul_eq_mul, mul_one]
    have hint_Ex : ∫ u in Ico (0 : ℝ) ε, Ex.indicator (fun _ => 1 / Real.cos θ - L) u =
        (1 / Real.cos θ - L) * volume.real Ex := by
      have hEx_sub : Ex ⊆ Ico (0 : ℝ) ε := fun _ h => h.1
      rw [setIntegral_indicator hEx_meas, inter_eq_right.mpr hEx_sub,
        setIntegral_const, smul_eq_mul, mul_comm]
    have hfx_int : ∫ u in Ico (0 : ℝ) ε, fx u =
        ε * (1 / Real.cos θ - 1) - (1 / Real.cos θ - L) * volume.real Ex - volume.real Tx := by
      dsimp only [fx]
      rw [integral_sub hint_sub1 hint_Tx_slice,
        integral_sub (integrableOn_const measure_Ico_lt_top.ne)
          ((integrableOn_const measure_Ico_lt_top.ne).indicator hEx_meas),
        setIntegral_const, smul_eq_mul, measureReal_def, Real.volume_Ico, sub_zero,
        ENNReal.toReal_ofReal hε.le, hint_Ex, hvol_Tx]
    exact (setIntegral_mono_on hint_lhs hint_fx measurableSet_Ico hpt).trans_eq hfx_int
  -- 3. Horizontal strip bound using Fubini + overlap equality + tip bound.
  have hy_strip : ∫ p in Ico (0 : ℝ) 1 ×ˢ Ico (0 : ℝ) ε, (tileCount q p - 1) ≤
      ε * (1 / Real.cos θ - 1) - (1 / Real.cos θ - L) * volume.real Ey - volume.real Ty := by
    have hint_s : IntegrableOn (fun p : Point => tileCount q p - 1)
        (Ico (0 : ℝ) 1 ×ˢ Ico (0 : ℝ) ε) :=
      (integrableOn_tileCount q _ (hfin_rect 0 1 0 ε)).sub (integrableOn_const (hfin_rect 0 1 0 ε))
    have hint_s_prod : Integrable (fun p : Point => tileCount q p - 1)
        ((volume.restrict (Ico (0 : ℝ) 1)).prod (volume.restrict (Ico (0 : ℝ) ε))) := by
      rwa [IntegrableOn, Measure.volume_eq_prod, ← Measure.prod_restrict] at hint_s
    rw [Measure.volume_eq_prod, ← Measure.prod_restrict, integral_prod_symm _ hint_s_prod]
    have hinner (v : ℝ) :
        ∫ u in Ico (0 : ℝ) 1, (tileCount q (u, v) - 1) = xMarg (qSwap q) v - 1 := by
      have hint_u : IntegrableOn (fun u : ℝ => tileCount q (u, v)) (Ico (0 : ℝ) 1) := by
        unfold tileCount
        refine integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => ?_
        have hm : MeasurableSet {u : ℝ | (u + i, v + j) ∈ q.openTile} :=
          q.isOpen_openTile.measurableSet.preimage (by fun_prop)
        have heq : (fun u : ℝ => if (u + i, v + j) ∈ q.openTile then (1 : ℝ) else 0) =
            {u : ℝ | (u + i, v + j) ∈ q.openTile}.indicator (fun _ => (1 : ℝ)) := by
          ext u; by_cases hu : (u + i, v + j) ∈ q.openTile <;> simp [indicator, hu]
        rw [heq]; exact (integrableOn_const measure_Ico_lt_top.ne).indicator hm
      rw [integral_sub hint_u (integrableOn_const measure_Ico_lt_top.ne),
        integral_tileCount_fst q hθ0 hθ1 v, setIntegral_const, smul_eq_mul, mul_one,
        measureReal_def, Real.volume_Ico, sub_zero, ENNReal.ofReal_one, ENNReal.toReal_one]
    simp_rw [hinner]
    let fy (v : ℝ) : ℝ :=
      (1 / Real.cos θ - 1) -
      Ey.indicator (fun _ => 1 / Real.cos θ - L) v -
      ∫ u in Ico (0 : ℝ) ε, Ty.indicator (fun _ => (1 : ℝ)) (u, v)
    have hpt : ∀ v ∈ Ico (0 : ℝ) ε, xMarg (qSwap q) v - 1 ≤ fy v := by
      intro v hv
      have hv1 : v ∈ Ico (0 : ℝ) 1 := Ico_subset_Ico_right hε'.le hv
      by_cases hvE : v ∈ Ey
      · have hTy_zero : ∫ u in Ico (0 : ℝ) ε, Ty.indicator (fun _ => (1 : ℝ)) (u, v) = 0 := by
          refine setIntegral_eq_zero_of_forall_eq_zero fun u _ => ?_
          have : (u, v) ∉ Ty := fun h => h.2 hvE
          simp [indicator, this]
        have hov : xMarg (qSwap q) v = L := xMarg_eq_on_overlap (qSwap q) hθ0 hθ1 hv1 hvE.2
        dsimp only [fy]
        rw [indicator_of_mem hvE, hTy_zero, hov]
        linarith
      · have htip : a < |Int.fract (v - q.center.2) - 1 / 2| := by
          by_contra hle; push Not at hle; exact hvE ⟨hv, hle⟩
        have hTy_eq : ∫ u in Ico (0 : ℝ) ε, Ty.indicator (fun _ => (1 : ℝ)) (u, v) =
            volume.real {u ∈ Ico (0 : ℝ) ε | tileCount q (u, v) = 0} := by
          have hm_u : MeasurableSet {u : ℝ | tileCount q (u, v) = 0} :=
            (measurableSet_singleton 0).preimage
              ((measurable_tileCount q).comp (measurable_id.prodMk measurable_const))
          have hcongr : ∀ u ∈ Ico (0 : ℝ) ε,
              Ty.indicator (fun _ => (1 : ℝ)) (u, v) =
                {u : ℝ | tileCount q (u, v) = 0}.indicator (fun _ => (1 : ℝ)) u := by
            intro u hu
            by_cases h0 : tileCount q (u, v) = 0
            · have hp : (u, v) ∈ Ty := ⟨⟨⟨hu, hv⟩, h0⟩, hvE⟩
              simp [indicator, hp, h0]
            · have hp : (u, v) ∉ Ty := fun h => h0 h.1.2
              simp [indicator, hp, h0]
          rw [setIntegral_congr_fun measurableSet_Ico hcongr, setIntegral_indicator hm_u,
            setIntegral_const, smul_eq_mul, mul_one]
          rfl
        dsimp only [fy]
        rw [indicator_of_notMem hvE, hTy_eq]
        simpa only [sub_zero] using yMarg_tip_bound q hθ0 hθ1 hε' hv1 htip
    have hint_lhs : IntegrableOn (fun v : ℝ => xMarg (qSwap q) v - 1) (Ico (0 : ℝ) ε) := by
      have h' := hint_s_prod.integral_prod_right
      unfold IntegrableOn
      simpa only [hinner] using h'
    have hint_Ty_ind : IntegrableOn (Ty.indicator fun _ => (1 : ℝ))
        (Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε) :=
      (integrableOn_const (hfin_rect 0 ε 0 ε)).indicator hTy_meas
    have hint_Ty_prod : Integrable (Ty.indicator fun _ => (1 : ℝ))
        ((volume.restrict (Ico (0 : ℝ) ε)).prod (volume.restrict (Ico (0 : ℝ) ε))) := by
      rwa [IntegrableOn, Measure.volume_eq_prod, ← Measure.prod_restrict] at hint_Ty_ind
    have hint_Ty_slice : IntegrableOn
        (fun v : ℝ => ∫ u in Ico (0 : ℝ) ε, Ty.indicator (fun _ => (1 : ℝ)) (u, v))
        (Ico (0 : ℝ) ε) := hint_Ty_prod.integral_prod_right
    have hint_sub1 : IntegrableOn
        (fun v : ℝ => (1 / Real.cos θ - 1) - Ey.indicator (fun _ => 1 / Real.cos θ - L) v)
        (Ico (0 : ℝ) ε) :=
      (integrableOn_const measure_Ico_lt_top.ne).sub
        ((integrableOn_const measure_Ico_lt_top.ne).indicator hEy_meas)
    have hint_fy : IntegrableOn fy (Ico (0 : ℝ) ε) := hint_sub1.sub hint_Ty_slice
    have hvol_Ty : ∫ v in Ico (0 : ℝ) ε,
        ∫ u in Ico (0 : ℝ) ε, Ty.indicator (fun _ => (1 : ℝ)) (u, v) = volume.real Ty := by
      have hTy_sub : Ty ⊆ Ico (0 : ℝ) ε ×ˢ Ico (0 : ℝ) ε := fun _ h => h.1.1
      rw [← integral_prod_symm _ hint_Ty_prod, Measure.prod_restrict, ← Measure.volume_eq_prod,
        setIntegral_indicator hTy_meas, inter_eq_right.mpr hTy_sub,
        setIntegral_const, smul_eq_mul, mul_one]
    have hint_Ey : ∫ v in Ico (0 : ℝ) ε, Ey.indicator (fun _ => 1 / Real.cos θ - L) v =
        (1 / Real.cos θ - L) * volume.real Ey := by
      have hEy_sub : Ey ⊆ Ico (0 : ℝ) ε := fun _ h => h.1
      rw [setIntegral_indicator hEy_meas, inter_eq_right.mpr hEy_sub,
        setIntegral_const, smul_eq_mul, mul_comm]
    have hfy_int : ∫ v in Ico (0 : ℝ) ε, fy v =
        ε * (1 / Real.cos θ - 1) - (1 / Real.cos θ - L) * volume.real Ey - volume.real Ty := by
      dsimp only [fy]
      rw [integral_sub hint_sub1 hint_Ty_slice,
        integral_sub (integrableOn_const measure_Ico_lt_top.ne)
          ((integrableOn_const measure_Ico_lt_top.ne).indicator hEy_meas),
        setIntegral_const, smul_eq_mul, measureReal_def, Real.volume_Ico, sub_zero,
        ENNReal.toReal_ofReal hε.le, hint_Ey, hvol_Ty]
    exact (setIntegral_mono_on hint_lhs hint_fy measurableSet_Ico hpt).trans_eq hfy_int
  -- 4. Combine the three estimates using `wx, wy ≤ 2a` and `a ≤ 1 / cos θ - L`.
  have hwx_le : volume.real Ex ≤ 2 * a := by
    have hsub : Ex ⊆ {u ∈ Ico (0 : ℝ) 1 | |Int.fract (u - q.center.1) - 1 / 2| ≤ a} :=
      fun u hu => ⟨Ico_subset_Ico_right hε'.le hu.1, hu.2⟩
    have hfin : volume {u ∈ Ico (0 : ℝ) 1 | |Int.fract (u - q.center.1) - 1 / 2| ≤ a} ≠ ⊤ :=
      ne_top_of_le_ne_top measure_Ico_lt_top.ne (measure_mono fun _ h => h.1)
    exact (measureReal_mono hsub hfin).trans (volume_overlap_le q.center.1 ha0)
  have hwy_le : volume.real Ey ≤ 2 * a := by
    have hsub : Ey ⊆ {v ∈ Ico (0 : ℝ) 1 | |Int.fract (v - q.center.2) - 1 / 2| ≤ a} :=
      fun v hv => ⟨Ico_subset_Ico_right hε'.le hv.1, hv.2⟩
    have hfin : volume {v ∈ Ico (0 : ℝ) 1 | |Int.fract (v - q.center.2) - 1 / 2| ≤ a} ≠ ⊤ :=
      ne_top_of_le_ne_top measure_Ico_lt_top.ne (measure_mono fun _ h => h.1)
    exact (measureReal_mono hsub hfin).trans (volume_overlap_le q.center.2 ha0)
  have hwx0 : 0 ≤ volume.real Ex := measureReal_nonneg
  have hwy0 : 0 ≤ volume.real Ey := measureReal_nonneg
  have hamgm : volume.real Ex * volume.real Ey ≤ a * (volume.real Ex + volume.real Ey) := by
    nlinarith
  have hsaving : 1 / Real.cos θ - L = (1 - Real.cos θ) / (Real.sin θ * Real.cos θ) := by
    dsimp only [L]; field_simp; ring
  have ha_le : a ≤ 1 / Real.cos θ - L := by
    rw [hsaving]; exact overlap_core_trig_ineq hθ0 hθ1
  nlinarith

/-- Axis-aligned tile (`q.angle = 0`) has exact integral `1` for `extraSquareTest ε`. -/
private theorem integral_extraSquareTest_angle_zero (c : Point) {ε : ℝ}
    (hε : 0 ≤ ε) (hε' : ε < 1) :
    ∫ p in (UnitSquare.mk c 0).closedTile, extraSquareTest ε p = 1 := by
  have htile : (UnitSquare.mk c 0).closedTile =
      Icc (c.1 - 1 / 2) (c.1 + 1 / 2) ×ˢ Icc (c.2 - 1 / 2) (c.2 + 1 / 2) := by
    ext ⟨x, y⟩
    simp only [UnitSquare.closedTile, mem_preimage, UnitSquare.coord, Real.cos_zero, Real.sin_zero,
      mem_prod, mem_Icc]
    constructor <;> rintro ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩ <;> exact ⟨⟨by linarith, by linarith⟩,
      ⟨by linarith, by linarith⟩⟩
  have hper : Function.Periodic (retainedWeight ε) 1 :=
    fun t => by simp [retainedWeight, Int.fract_add_one]
  have hint (a b : ℝ) : IntervalIntegrable (retainedWeight ε) volume a b := by
    rw [intervalIntegrable_iff]
    have hm : MeasurableSet {t : ℝ | ε ≤ Int.fract t} :=
      measurableSet_le measurable_const measurable_fract
    have heq : retainedWeight ε = {t : ℝ | ε ≤ Int.fract t}.indicator (fun _ => (1 - ε)⁻¹) := by
      ext t; by_cases ht : ε ≤ Int.fract t <;> simp [retainedWeight, indicator, ht]
    rw [heq]; exact (integrableOn_const measure_Ioc_lt_top.ne).indicator hm
  have hone (x : ℝ) : ∫ t in Icc (x - 1 / 2) (x + 1 / 2), retainedWeight ε t = 1 := by
    rw [integral_Icc_eq_integral_Ioc, ← intervalIntegral.integral_of_le (by linarith),
      show x + 1 / 2 = (x - 1 / 2) + 1 by ring, hper.intervalIntegral_add_eq (x - 1 / 2) 0,
      zero_add]
    have h01 : ∫ t in (0 : ℝ)..1, retainedWeight ε t = 1 := by
      have h1 := integral_retainedWeight 1 hε hε'
      have hsub : ∫ t in (1 : ℝ)..(1 + ε), retainedWeight ε t = 0 := by
        rw [intervalIntegral.integral_of_le (by linarith), ← integral_Ico_eq_integral_Ioc]
        refine setIntegral_eq_zero_of_forall_eq_zero fun t ⟨ht0, ht1⟩ => ?_
        have hfr : Int.fract t = t - 1 := by
          have h1 : t = (1 : ℤ) + (t - 1) := by push_cast; ring
          conv_lhs => rw [h1]
          rw [Int.fract_intCast_add, Int.fract_eq_self.mpr ⟨by linarith, by linarith⟩]
        simp [retainedWeight, hfr, show ¬ ε ≤ t - 1 by linarith]
      have hadj := intervalIntegral.integral_add_adjacent_intervals (hint 0 1) (hint 1 (1 + ε))
      push_cast at h1
      linarith
    exact h01
  rw [htile]
  unfold extraSquareTest
  rw [Measure.volume_eq_prod, setIntegral_prod_mul, hone, hone, mul_one]

/-- **Theorem 1 (Sharp signed tile bound).**
For every unit square `q` and every `ε ∈ [0, 1)`,
```
  1 - ∫ p in q.closedTile, extraSquareTest ε p ≤
    2 * ε * (1 / Real.cos q.inclination - 1) / (1 - ε) ^ 2.
``` -/
theorem one_sub_integral_extraSquareTest_le (q : UnitSquare) {ε : ℝ}
    (hε : 0 ≤ ε) (hε' : ε < 1) :
    1 - ∫ p in q.closedTile, extraSquareTest ε p ≤
      2 * ε * (1 / Real.cos q.inclination - 1) / (1 - ε) ^ 2 := by
  have hcos : 0 < Real.cos q.inclination :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [q.inclination_nonneg, Real.pi_pos],
      by linarith [q.inclination_le, Real.pi_pos]⟩
  have hsec : 0 ≤ 1 / Real.cos q.inclination - 1 := by
    rw [sub_nonneg, one_le_div hcos]; exact Real.cos_le_one _
  rcases hε.eq_or_lt with rfl | hε_pos
  · have h1 : ∀ p : Point, extraSquareTest 0 p = 1 := fun p => by
      simp [extraSquareTest, retainedWeight, Int.fract_nonneg]
    simp_rw [h1]
    rw [setIntegral_const, smul_eq_mul, mul_one, measureReal_def, UnitSquare.volume_closedTile,
      ENNReal.toReal_one]
    norm_num
  · obtain ⟨φ, hφ_abs, hφ_tile⟩ := exists_angle_mem_Icc_neg_pi_div_four q
    rw [← hφ_tile]
    rcases le_or_gt 0 φ with hφ0 | hφ_neg
    · have hφ_eq : φ = q.inclination := by rwa [abs_of_nonneg hφ0] at hφ_abs
      rw [← hφ_eq]
      rcases hφ0.eq_or_lt with rfl | hφ_pos
      · rw [integral_extraSquareTest_angle_zero q.center hε_pos.le hε']; simp
      · exact one_sub_integral_extraSquareTest_le_pos ⟨q.center, φ⟩ hε_pos hε' hφ_pos
          (hφ_eq ▸ q.inclination_le)
    · have hφ_eq : -φ = q.inclination := by rwa [abs_of_neg hφ_neg] at hφ_abs
      rw [integral_extraSquareTest_reflect_x ⟨q.center, φ⟩ hε_pos.le hε', ← hφ_eq]
      exact one_sub_integral_extraSquareTest_le_pos
        ⟨(1 + ε - q.center.1, q.center.2), -φ⟩ hε_pos hε' (neg_pos.mpr hφ_neg)
        (hφ_eq ▸ q.inclination_le)

/-- Quadratic form of Theorem 1: for `ε ∈ [0, 1/2]` and all unit squares `q`,
`1 - ∫ p in q.closedTile, extraSquareTest ε p ≤ 8 * ε * q.inclination ^ 2`. -/
theorem one_sub_integral_extraSquareTest_le_sq (q : UnitSquare) {ε : ℝ}
    (hε : 0 ≤ ε) (hε' : ε ≤ 1 / 2) :
    1 - ∫ p in q.closedTile, extraSquareTest ε p ≤ 8 * ε * q.inclination ^ 2 := by
  have h1 := one_sub_integral_extraSquareTest_le q hε (by linarith)
  have hcos_sq : 1 / Real.cos q.inclination - 1 ≤ q.inclination ^ 2 :=
    inv_cos_sub_one_le_sq q.inclination_nonneg q.inclination_le
  have hden : (1 / 4 : ℝ) ≤ (1 - ε) ^ 2 := by nlinarith
  have hnum : 2 * ε * (1 / Real.cos q.inclination - 1) ≤ 2 * ε * q.inclination ^ 2 := by
    gcongr
  calc 1 - ∫ p in q.closedTile, extraSquareTest ε p
      ≤ 2 * ε * (1 / Real.cos q.inclination - 1) / (1 - ε) ^ 2 := h1
    _ ≤ (2 * ε * q.inclination ^ 2) / (1 / 4 : ℝ) :=
        div_le_div₀ (by positivity) hnum (by norm_num) hden
    _ = 8 * ε * q.inclination ^ 2 := by ring

end AboveInt
