module

public import AboveInt.CoarseAboveInteger
public import SquarePacking.Geometry.OrientationStability
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.MeasureTheory.Function.Floor
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Slit-immune local orientation stability (Lemma 3.1)

We prove Lemma 3.1 from `public/notes/above-integer-lower-bounds-2026-12-13.md`:
with `C₀ = 5000` and `slitInclination ε q := max 0 (q.inclination - C₀ * ε)`, there exist
absolute constants `ε₀ > 0` and `C₁ > 0` such that for all `0 ≤ ε ≤ ε₀`, any plane packing,
any center `p`, and any two tiles `a, b` meeting `disk p 4`,
```
  |slitInclination ε (tile a) - slitInclination ε (tile b)| ≤
    C₁ * (localWaste ((⋃ i, (tile i).closedTile)ᶜ \ slitSet ε) 10 p).toReal.
```
The proof reuses `exists_diskPackingLimit`, `contact_chain_of_disk_cover`, and
`SharesSegment.eventually_facingGap` from `SquarePacking.Geometry`, adding:
1. A 1D affine-slice vs. periodic-slit measure bound and its 2D `FacingGap` consequence
   (covering both Case 1 large slope jump and Case 2 large inclination).
2. A 1-step detour lemma in an axis-parallel zero-waste disk tiling upgrading any short
   contact to contacts of length `≥ 1/2`, with explicit `ℓ = 1/3` gap persistence.
-/

@[expose] public section
noncomputable section

open Set Filter MeasureTheory
open scoped ENNReal Topology Interval

namespace AboveInt

open SquarePacking

/-- Excess inclination threshold constant `C₀ = 5000` in Lemma 3.1. -/
def slitThresholdConst : ℝ := 5000

/-- Excess inclination above `C₀ * ε`: vanishes on near-axis-parallel tiles. -/
def slitInclination (ε : ℝ) (q : UnitSquare) : ℝ :=
  max 0 (q.inclination - slitThresholdConst * ε)

theorem slitInclination_nonneg (ε : ℝ) (q : UnitSquare) : 0 ≤ slitInclination ε q :=
  le_max_left ..

theorem slitInclination_le_inclination {ε : ℝ} (hε : 0 ≤ ε) (q : UnitSquare) :
    slitInclination ε q ≤ q.inclination := by
  unfold slitInclination slitThresholdConst
  exact max_le q.inclination_nonneg (by linarith)

theorem slitInclination_le_pi_div_four {ε : ℝ} (hε : 0 ≤ ε) (q : UnitSquare) :
    slitInclination ε q ≤ Real.pi / 4 :=
  (slitInclination_le_inclination hε q).trans q.inclination_le

theorem abs_slitInclination_sub_le (ε : ℝ) (q q' : UnitSquare) :
    |slitInclination ε q - slitInclination ε q'| ≤ orientationDist q.angle q'.angle := by
  unfold slitInclination
  have h1 : |max 0 (q.inclination - slitThresholdConst * ε) -
      max 0 (q'.inclination - slitThresholdConst * ε)| ≤
      |(q.inclination - slitThresholdConst * ε) - (q'.inclination - slitThresholdConst * ε)| := by
    rw [max_comm 0, max_comm 0]
    exact abs_max_sub_max_le_abs _ _ (0 : ℝ)
  have h2 : (q.inclination - slitThresholdConst * ε) - (q'.inclination - slitThresholdConst * ε) =
      q.inclination - q'.inclination := by ring
  rw [h2] at h1
  exact h1.trans (abs_inclination_sub_le q q')

/-- Shifted periodic `ε`-slit set, obtained when translating a packing by `-shift`. -/
private def shiftedSlitSet (ε : ℝ) (shift : Point) : Set Point :=
  {p : Point | Int.fract (p.1 + shift.1) < ε ∨ Int.fract (p.2 + shift.2) < ε}

private theorem measurableSet_shiftedSlitSet (ε : ℝ) (shift : Point) :
    MeasurableSet (shiftedSlitSet ε shift) :=
  (measurableSet_lt (measurable_fract.comp (measurable_fst.add measurable_const))
    measurable_const).union
  (measurableSet_lt (measurable_fract.comp (measurable_snd.add measurable_const))
    measurable_const)

private theorem localWaste_sdiff_slit_translate {ι : Type*} (tile : ι → UnitSquare)
    (ε r : ℝ) (p : Point) :
    localWaste ((⋃ i, ((tile i).translate (-p)).closedTile)ᶜ \ shiftedSlitSet ε p) r 0 =
      localWaste ((⋃ i, (tile i).closedTile)ᶜ \ slitSet ε) r p := by
  unfold localWaste
  rw [Measure.volume_eq_prod, ← measure_preimage_add_right
    ((volume : Measure ℝ).prod volume) (-p)
    (disk 0 r ∩ ((⋃ i, ((tile i).translate (-p)).closedTile)ᶜ \ shiftedSlitSet ε p))]
  congr 1
  ext x
  simp only [mem_preimage, mem_inter_iff, Set.mem_sdiff, mem_compl_iff, mem_iUnion,
    UnitSquare.mem_closedTile_translate, shiftedSlitSet, slitSet, mem_ofPred_eq]
  have hd : x + -p ∈ disk 0 r ↔ x ∈ disk p r := by
    simpa only [add_neg_cancel] using mem_disk_add p (-p) x r
  have hx1 : x + -p - -p = x := by abel
  have hx2 : (x + -p).1 + p.1 = x.1 := by simp [add_assoc]
  have hx3 : (x + -p).2 + p.2 = x.2 := by simp [add_assoc]
  rw [hd, hx1, hx2, hx3]

/-! ## Section 1: 1D affine-slice vs. periodic slit and 2D wedge bounds -/

/-- Any interval `[lo, hi]` of length `L` has at most `(L + 2) * ε` of its measure in
`{t | Int.fract t < ε}`. -/
private theorem volume_Icc_inter_fract_lt_le {lo hi ε : ℝ} (hlo : lo ≤ hi) (hε : 0 ≤ ε) :
    volume.real {t ∈ Icc lo hi | Int.fract t < ε} ≤ (hi - lo + 2) * ε := by
  let S : Finset ℤ := Finset.Icc ⌊lo⌋ ⌊hi⌋
  have hsub : {t ∈ Icc lo hi | Int.fract t < ε} ⊆
      ⋃ n ∈ S, Ico (n : ℝ) ((n : ℝ) + ε) := by
    intro t ⟨⟨ht1, ht2⟩, hfr⟩
    refine mem_iUnion₂.mpr ⟨⌊t⌋, Finset.mem_Icc.mpr ⟨Int.floor_mono ht1, Int.floor_mono ht2⟩, ?_⟩
    exact ⟨Int.floor_le t, by linarith [Int.floor_add_fract t]⟩
  have hcard : (S.card : ℝ) ≤ hi - lo + 2 := by
    have hfl : ⌊lo⌋ ≤ ⌊hi⌋ := Int.floor_mono hlo
    have hc : (S.card : ℤ) = ⌊hi⌋ + 1 - ⌊lo⌋ := by
      simp [S, Int.card_Icc, Int.toNat_of_nonneg (by omega : 0 ≤ ⌊hi⌋ + 1 - ⌊lo⌋)]
    have hcR : (S.card : ℝ) = (⌊hi⌋ : ℝ) + 1 - (⌊lo⌋ : ℝ) := by exact_mod_cast hc
    linarith [Int.floor_le hi, Int.lt_floor_add_one lo]
  have hv (n : ℤ) : volume (Ico (n : ℝ) ((n : ℝ) + ε)) = ENNReal.ofReal ε := by
    rw [Real.volume_Ico]; simp
  have hle : volume {t ∈ Icc lo hi | Int.fract t < ε} ≤ ENNReal.ofReal ((S.card : ℝ) * ε) := by
    calc volume {t ∈ Icc lo hi | Int.fract t < ε}
        ≤ volume (⋃ n ∈ S, Ico (n : ℝ) ((n : ℝ) + ε)) := measure_mono hsub
      _ ≤ ∑ n ∈ S, volume (Ico (n : ℝ) ((n : ℝ) + ε)) := measure_biUnion_finset_le S _
      _ = (S.card : ℝ≥0∞) * ENNReal.ofReal ε := by
          simp_rw [hv]; rw [Finset.sum_const, nsmul_eq_mul]
      _ = ENNReal.ofReal ((S.card : ℝ) * ε) := by
          rw [ENNReal.ofReal_mul (Nat.cast_nonneg _), ENNReal.ofReal_natCast]
  rw [measureReal_def]
  calc (volume {t ∈ Icc lo hi | Int.fract t < ε}).toReal
      ≤ (ENNReal.ofReal ((S.card : ℝ) * ε)).toReal := ENNReal.toReal_mono ENNReal.ofReal_ne_top hle
    _ = (S.card : ℝ) * ε := ENNReal.toReal_ofReal (by positivity)
    _ ≤ (hi - lo + 2) * ε := by gcongr

/-- Measure of `{x ∈ [lo, hi] | Int.fract (x₀ + a * x) < ε}` for nonzero slope `a`. -/
private theorem volume_linear_fract_lt_le {x₀ a lo hi ε : ℝ} (hlo : lo ≤ hi) (ha : a ≠ 0)
    (hε : 0 ≤ ε) :
    volume.real {x ∈ Icc lo hi | Int.fract (x₀ + a * x) < ε} ≤
      (hi - lo) * ε + 2 * ε / |a| := by
  let f : ℝ → ℝ := fun x => x₀ + a * x
  have hT : ∀ s : Set ℝ, volume (f ⁻¹' s) = ENNReal.ofReal |a|⁻¹ * volume s := by
    intro s
    have hf : f = (fun y => x₀ + y) ∘ (fun x => a * x) := rfl
    rw [hf, preimage_comp, Real.volume_preimage_mul_left ha, abs_inv,
      measure_preimage_add volume x₀ s]
  let lo' := min (f lo) (f hi)
  let hi' := max (f lo) (f hi)
  have hlen : hi' - lo' = |a| * (hi - lo) := by
    dsimp only [lo', hi', f]
    rcases lt_or_gt_of_ne ha with hneg | hpos
    · rw [abs_of_neg hneg, min_eq_right (by nlinarith), max_eq_left (by nlinarith)]; ring
    · rw [abs_of_pos hpos, min_eq_left (by nlinarith), max_eq_right (by nlinarith)]; ring
  have hsub : {x ∈ Icc lo hi | Int.fract (f x) < ε} ⊆
      f ⁻¹' {t ∈ Icc lo' hi' | Int.fract t < ε} := by
    intro x ⟨⟨hx1, hx2⟩, hfr⟩
    refine ⟨⟨?_, ?_⟩, hfr⟩
    · dsimp only [lo', f]
      rcases lt_or_gt_of_ne ha with hneg | hpos
      · exact (min_le_right ..).trans (by nlinarith)
      · exact (min_le_left ..).trans (by nlinarith)
    · dsimp only [hi', f]
      rcases lt_or_gt_of_ne ha with hneg | hpos
      · exact (by nlinarith : x₀ + a * x ≤ x₀ + a * lo).trans (le_max_left ..)
      · exact (by nlinarith : x₀ + a * x ≤ x₀ + a * hi).trans (le_max_right ..)
  have hfin : volume {t ∈ Icc lo' hi' | Int.fract t < ε} ≠ ⊤ :=
    ne_top_of_le_ne_top measure_Icc_lt_top.ne (measure_mono fun _ h => h.1)
  have hvol := volume_Icc_inter_fract_lt_le (show lo' ≤ hi' from min_le_max) hε
  have hpos : 0 < |a| := abs_pos.mpr ha
  calc volume.real {x ∈ Icc lo hi | Int.fract (f x) < ε}
      ≤ volume.real (f ⁻¹' {t ∈ Icc lo' hi' | Int.fract t < ε}) := by
        rw [measureReal_def, measureReal_def]
        exact ENNReal.toReal_mono (by rw [hT]; exact ENNReal.mul_ne_top ENNReal.ofReal_ne_top hfin)
          (measure_mono hsub)
    _ = |a|⁻¹ * volume.real {t ∈ Icc lo' hi' | Int.fract t < ε} := by
        rw [measureReal_def, hT, ENNReal.toReal_mul, ENNReal.toReal_ofReal (by positivity),
          measureReal_def]
    _ ≤ |a|⁻¹ * ((hi' - lo' + 2) * ε) := by gcongr
    _ = (hi - lo) * ε + 2 * ε / |a| := by rw [hlen]; field_simp

/-- Area of `shiftedSlitSet ε shift` inside any axis-aligned box `[x0, x1] × [y0, y1]`. -/
private theorem volume_box_inter_shiftedSlitSet_le (x0 x1 y0 y1 ε : ℝ) (shift : Point)
    (hx : x0 ≤ x1) (hy : y0 ≤ y1) (hε : 0 ≤ ε) :
    volume.real ((Icc x0 x1 ×ˢ Icc y0 y1) ∩ shiftedSlitSet ε shift) ≤
      ((x1 - x0 + 2) * (y1 - y0) + (x1 - x0) * (y1 - y0 + 2)) * ε := by
  let Sx : Set ℝ := {x ∈ Icc x0 x1 | Int.fract (x + shift.1) < ε}
  let Sy : Set ℝ := {y ∈ Icc y0 y1 | Int.fract (y + shift.2) < ε}
  have hsub : (Icc x0 x1 ×ˢ Icc y0 y1) ∩ shiftedSlitSet ε shift ⊆
      (Sx ×ˢ Icc y0 y1) ∪ (Icc x0 x1 ×ˢ Sy) := by
    rintro ⟨x, y⟩ ⟨⟨hxI, hyI⟩, hs | hs⟩
    · exact Or.inl ⟨⟨hxI, hs⟩, hyI⟩
    · exact Or.inr ⟨hxI, ⟨hyI, hs⟩⟩
  have hSx_le : volume.real Sx ≤ (x1 - x0 + 2) * ε := by
    have h := volume_linear_fract_lt_le (x₀ := shift.1) (a := 1) hx one_ne_zero hε
    simp only [one_mul, abs_one, div_one] at h
    have heq : Sx = {x ∈ Icc x0 x1 | Int.fract (shift.1 + x) < ε} := by
      ext x; simp [Sx, add_comm]
    rw [heq]; linarith
  have hSy_le : volume.real Sy ≤ (y1 - y0 + 2) * ε := by
    have h := volume_linear_fract_lt_le (x₀ := shift.2) (a := 1) hy one_ne_zero hε
    simp only [one_mul, abs_one, div_one] at h
    have heq : Sy = {y ∈ Icc y0 y1 | Int.fract (shift.2 + y) < ε} := by
      ext y; simp [Sy, add_comm]
    rw [heq]; linarith
  have hfin1 : volume (Sx ×ˢ Icc y0 y1) ≠ ⊤ := by
    rw [Measure.volume_eq_prod, Measure.prod_prod]
    exact ENNReal.mul_ne_top
      (ne_top_of_le_ne_top measure_Icc_lt_top.ne (measure_mono fun _ h => h.1))
      measure_Icc_lt_top.ne
  have hfin2 : volume (Icc x0 x1 ×ˢ Sy) ≠ ⊤ := by
    rw [Measure.volume_eq_prod, Measure.prod_prod]
    exact ENNReal.mul_ne_top measure_Icc_lt_top.ne
      (ne_top_of_le_ne_top measure_Icc_lt_top.ne (measure_mono fun _ h => h.1))
  have hvol1 : volume.real (Sx ×ˢ Icc y0 y1) = volume.real Sx * (y1 - y0) := by
    rw [measureReal_def, measureReal_def, Measure.volume_eq_prod, Measure.prod_prod,
      ENNReal.toReal_mul, Real.volume_Icc, ENNReal.toReal_ofReal (sub_nonneg.mpr hy)]
  have hvol2 : volume.real (Icc x0 x1 ×ˢ Sy) = (x1 - x0) * volume.real Sy := by
    rw [measureReal_def, measureReal_def, Measure.volume_eq_prod, Measure.prod_prod,
      ENNReal.toReal_mul, Real.volume_Icc, ENNReal.toReal_ofReal (sub_nonneg.mpr hx)]
  have hle : volume.real ((Icc x0 x1 ×ˢ Icc y0 y1) ∩ shiftedSlitSet ε shift) ≤
      volume.real (Sx ×ˢ Icc y0 y1) + volume.real (Icc x0 x1 ×ˢ Sy) := by
    rw [measureReal_def, measureReal_def, measureReal_def, ← ENNReal.toReal_add hfin1 hfin2]
    exact ENNReal.toReal_mono (ENNReal.add_ne_top.mpr ⟨hfin1, hfin2⟩)
      ((measure_mono hsub).trans (measure_union_le ..))
  have hx0 : 0 ≤ x1 - x0 := sub_nonneg.mpr hx
  have hy0 : 0 ≤ y1 - y0 := sub_nonneg.mpr hy
  nlinarith

/-- For any angle `φ`, both `|cos φ|` and `|sin φ|` are at least `(1 / 2) * inclination`. -/
private theorem half_inclination_le_abs_cos_sin (φ : ℝ) :
    let α := (UnitSquare.mk 0 φ).inclination
    α / 2 ≤ |Real.cos φ| ∧ α / 2 ≤ |Real.sin φ| := by
  intro α
  let a : Real.Angle := (4 * φ : ℝ)
  let ψ : ℝ := a.toReal / 4
  have hcoe : ((4 * ψ : ℝ) : Real.Angle) = ((4 * φ : ℝ) : Real.Angle) := by
    have : 4 * ψ = a.toReal := by dsimp [ψ]; ring
    rw [this, Real.Angle.coe_toReal]
  obtain ⟨k, hk⟩ := Real.Angle.angle_eq_iff_two_pi_dvd_sub.mp hcoe.symm
  have hφ : φ = ψ + (k : ℝ) * (Real.pi / 2) := by
    have : 4 * φ - 4 * ψ = k * (2 * Real.pi) := by simpa [mul_comm] using hk
    linarith
  have hα : α = |ψ| := by
    simp only [α, ψ, a, UnitSquare.inclination, abs_div, abs_of_pos (by norm_num : (0 : ℝ) < 4)]
  have hα_le : α ≤ Real.pi / 4 := (UnitSquare.mk 0 φ).inclination_le
  have hα0 : 0 ≤ α := (UnitSquare.mk 0 φ).inclination_nonneg
  -- On `[0, π/4]`, `α / 2 ≤ sin α ≤ cos α`.
  have hsin_lb : α / 2 ≤ Real.sin α := by
    have h := Real.mul_le_sin hα0 (by linarith [Real.pi_pos])
    have hpi : Real.pi < 4 := Real.pi_lt_four
    have h2 : (1 / 2 : ℝ) ≤ 2 / Real.pi := by
      rw [div_le_div_iff₀ (by norm_num) Real.pi_pos]; linarith
    nlinarith
  have hcos_lb : α / 2 ≤ Real.cos α := by
    have h := Real.sin_le_sin_of_le_of_le_pi_div_two (by linarith [Real.pi_pos])
      (by linarith [Real.pi_pos]) (by linarith : α ≤ Real.pi / 2 - α)
    rw [Real.sin_pi_div_two_sub] at h
    linarith
  -- Quarter-turns permute `(|cos|, |sin|)`.
  have hperm : ∀ m : ℤ,
      (|Real.cos (ψ + m * (Real.pi / 2))| = |Real.cos ψ| ∧
       |Real.sin (ψ + m * (Real.pi / 2))| = |Real.sin ψ|) ∨
      (|Real.cos (ψ + m * (Real.pi / 2))| = |Real.sin ψ| ∧
       |Real.sin (ψ + m * (Real.pi / 2))| = |Real.cos ψ|) := by
    intro m
    induction m with
    | zero => left; simp
    | succ n ih =>
      have h1 : ψ + ((n + 1 : ℤ) : ℝ) * (Real.pi / 2) =
          (ψ + (n : ℝ) * (Real.pi / 2)) + Real.pi / 2 := by push_cast; ring
      rw [h1, Real.cos_add_pi_div_two, Real.sin_add_pi_div_two, abs_neg]
      rcases ih with ⟨hc, hs⟩ | ⟨hc, hs⟩
      · right; exact ⟨hs, hc⟩
      · left; exact ⟨hs, hc⟩
    | pred n ih =>
      have h1 : ψ + ((-n - 1 : ℤ) : ℝ) * (Real.pi / 2) =
          (ψ + ((-n : ℤ) : ℝ) * (Real.pi / 2)) - Real.pi / 2 := by push_cast; ring
      rw [h1, Real.cos_sub_pi_div_two, Real.sin_sub_pi_div_two, abs_neg]
      rcases ih with ⟨hc, hs⟩ | ⟨hc, hs⟩
      · right; exact ⟨hs, hc⟩
      · left; exact ⟨hs, hc⟩
  have hcs_ψ : |Real.cos ψ| = Real.cos α ∧ |Real.sin ψ| = Real.sin α := by
    rcases le_or_gt 0 ψ with hψ | hψ
    · have hψ_eq : ψ = α := by rw [hα, abs_of_nonneg hψ]
      rw [hψ_eq, abs_of_nonneg (Real.cos_nonneg_of_mem_Icc
        ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩),
        abs_of_nonneg (Real.sin_nonneg_of_nonneg_of_le_pi hα0 (by linarith [Real.pi_pos]))]
      exact ⟨rfl, rfl⟩
    · have hψ_eq : ψ = -α := by rw [hα, abs_of_neg hψ]; ring
      rw [hψ_eq, Real.cos_neg, Real.sin_neg, abs_neg,
        abs_of_nonneg (Real.cos_nonneg_of_mem_Icc
          ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩),
        abs_of_nonneg (Real.sin_nonneg_of_nonneg_of_le_pi hα0 (by linarith [Real.pi_pos]))]
      exact ⟨rfl, rfl⟩
  rw [hφ]
  rcases hperm k with ⟨hc, hs⟩ | ⟨hc, hs⟩
  · rw [hc, hs, hcs_ψ.1, hcs_ψ.2]; exact ⟨hcos_lb, hsin_lb⟩
  · rw [hc, hs, hcs_ψ.1, hcs_ψ.2]; exact ⟨hsin_lb, hcos_lb⟩

/-- Master geometric wedge-vs-slit lemma for a `FacingGap G` between `q` and `q'` with
`|G.lower.slope| ≤ 1/4`, `|G.upper.slope| ≤ 1/4`, `0 < G.length ≤ 1`, and `0 ≤ ε ≤ 1/16`:
if EITHER (Case 1) `δ ≥ 320 * ε / G.length ^ 2` OR (Case 2) `q.inclination ≥ 200 * ε / G.length`,
then the non-slit uncovered area satisfies `G.length ^ 2 * δ / 8 ≤ volume.real (W \ S)`,
where `δ = |G.upper.slope - G.lower.slope|`. -/
private theorem facingGap_nonSlit_area_ge {q q' : UnitSquare} {W : Set Point}
    (G : FacingGap q q' W) {ε : ℝ} (shift : Point)
    (hε0 : 0 ≤ ε) (hε1 : ε ≤ 1 / 16) (hW : volume W ≠ ⊤)
    (hL1 : G.length ≤ 1) (hsL : |G.lower.slope| ≤ 1 / 4) (hsU : |G.upper.slope| ≤ 1 / 4)
    (hcase : 400 * ε / G.length ^ 2 ≤ |G.upper.slope - G.lower.slope| ∨
             200 * ε / G.length ≤ q.inclination) :
    G.length ^ 2 * |G.upper.slope - G.lower.slope| / 8 ≤
      volume.real (W \ shiftedSlitSet ε shift) := by
  set ℓ := G.length
  set δ := |G.upper.slope - G.lower.slope|
  have hℓ : 0 < ℓ := G.length_pos
  rcases eq_or_lt_of_le (abs_nonneg (G.upper.slope - G.lower.slope)) with hδ0 | hδ_pos
  · have hz : |G.upper.slope - G.lower.slope| = 0 := hδ0.symm
    dsimp only [δ]; rw [hz]; simp [measureReal_nonneg]
  -- Define the shear `Φ (x, u) = (x, G.lower.height x + u)` and sub-wedge `Ω_sub`.
  let Φ : Point → Point := fun z => (z.1, G.lower.height z.1 + z.2)
  have hΦ_mp : MeasurePreserving Φ volume volume := by
    have h : Measurable Φ := by unfold Φ AffineEdge.height; fun_prop
    have hinv : Measurable (fun z : Point => (z.1, z.2 - G.lower.height z.1)) := by
      unfold AffineEdge.height; fun_prop
    refine ⟨h, ?_⟩
    rw [Measure.volume_eq_prod]
    ext s hs
    rw [Measure.map_apply h hs, Measure.prod_apply (h hs), Measure.prod_apply hs]
    refine lintegral_congr fun x => ?_
    have hslice : Prod.mk x ⁻¹' (Φ ⁻¹' s) =
        (fun u : ℝ => u + G.lower.height x) ⁻¹' (Prod.mk x ⁻¹' s) := by
      ext u; simp [Φ, add_comm]
    rw [hslice, measure_preimage_add_right]
  let eΦ : Point ≃ᵐ Point :=
    { toFun := Φ
      invFun := fun z => (z.1, z.2 - G.lower.height z.1)
      left_inv := fun ⟨x, u⟩ => by simp [Φ]
      right_inv := fun ⟨x, y⟩ => by simp [Φ]
      measurable_toFun := by change Measurable Φ; unfold Φ AffineEdge.height; fun_prop
      measurable_invFun := by
        change Measurable (fun z : Point => (z.1, z.2 - G.lower.height z.1))
        unfold AffineEdge.height; fun_prop }
  -- Construct the open triangle sub-wedge `K` of height `ℓ * δ / 2` and horizontal slices `I_u`.
  let loX (u : ℝ) : ℝ := if G.lower.slope ≤ G.upper.slope then u / δ else 0
  let hiX (u : ℝ) : ℝ := if G.lower.slope ≤ G.upper.slope then ℓ else ℓ - u / δ
  let K : Set Point := {z : Point | z.2 ∈ Ioo 0 (ℓ * δ / 2) ∧ z.1 ∈ Ioo (loX z.2) (hiX z.2)}
  have hK_meas : MeasurableSet K := by
    have hlo_m : Measurable loX := by unfold loX; split_ifs <;> fun_prop
    have hhi_m : Measurable hiX := by unfold hiX; split_ifs <;> fun_prop
    change MeasurableSet ((Prod.snd ⁻¹' Ioo 0 (ℓ * δ / 2)) ∩
      ({z : Point | loX z.2 < z.1} ∩ {z : Point | z.1 < hiX z.2}))
    exact (measurableSet_Ioo.preimage measurable_snd).inter
      ((measurableSet_lt (hlo_m.comp measurable_snd) measurable_fst).inter
        (measurableSet_lt measurable_fst (hhi_m.comp measurable_snd)))
  have hK_in_R : Φ '' K ⊆ regionBetween G.lower.height G.upper.height (Icc 0 ℓ) := by
    rintro _ ⟨⟨x, u⟩, ⟨⟨hu0, hu1⟩, hx1, hx2⟩, rfl⟩
    refine ⟨?_, ?_, ?_⟩
    · dsimp only [Φ, loX, hiX] at hx1 hx2 ⊢
      split_ifs at hx1 hx2
      · exact ⟨(div_nonneg hu0.le hδ_pos.le).trans hx1.le, hx2.le⟩
      · exact ⟨hx1.le, hx2.le.trans (by linarith [div_nonneg hu0.le hδ_pos.le])⟩
    · dsimp only [Φ]; linarith
    · dsimp only [Φ]
      have hdiff : G.upper.height x - G.lower.height x =
          (G.upper.height 0 - G.lower.height 0) + (G.upper.slope - G.lower.slope) * x := by
        simp only [AffineEdge.height]; ring
      have hdiffR : G.upper.height x - G.lower.height x =
          (G.upper.height ℓ - G.lower.height ℓ) + (G.lower.slope - G.upper.slope) * (ℓ - x) := by
        simp only [AffineEdge.height]; ring
      dsimp only [loX, hiX] at hx1 hx2
      split_ifs at hx1 hx2 with hsle
      · have hδ_eq : δ = G.upper.slope - G.lower.slope := by
          dsimp only [δ]; exact abs_of_nonneg (sub_nonneg.mpr hsle)
        have hux : u < x * δ := (div_lt_iff₀ hδ_pos).mp hx1
        rw [← hδ_eq] at hdiff
        linarith [G.left_le]
      · push Not at hsle
        have hδ_eq : δ = G.lower.slope - G.upper.slope := by
          dsimp only [δ]; rw [← abs_neg, neg_sub]; exact abs_of_pos (sub_pos.mpr hsle)
        have hux : u < (ℓ - x) * δ := (div_lt_iff₀ hδ_pos).mp (by linarith)
        rw [← hδ_eq] at hdiffR
        linarith [G.right_le]
  -- Map `z ↦ G.frame.verticalLine (Φ z).1 (Φ z).2` is measure-preserving and sends `K` into `W`.
  let Ψ : Point → Point := fun z => G.frame.verticalLine (Φ z).1 (Φ z).2
  have hcoord_mp :
      MeasurePreserving (fun z : Point => G.frame.verticalLine z.1 z.2) volume volume := by
    exact MeasurePreserving.symm
      { toFun := G.frame.coord
        invFun := fun z => G.frame.verticalLine z.1 z.2
        left_inv := G.frame.verticalLine_coord
        right_inv := fun z => G.frame.coord_verticalLine z.1 z.2
        measurable_toFun := G.frame.continuous_coord.measurable
        measurable_invFun := by
          change Measurable (fun z : Point => G.frame.verticalLine z.1 z.2)
          unfold UnitSquare.verticalLine; fun_prop }
      G.frame.measurePreserving_coord
  have hΨ_mp : MeasurePreserving Ψ volume volume := hcoord_mp.comp hΦ_mp
  let eΨ : Point ≃ᵐ Point :=
    eΦ.trans
      { toFun := fun z => G.frame.verticalLine z.1 z.2
        invFun := G.frame.coord
        left_inv := fun z => G.frame.coord_verticalLine z.1 z.2
        right_inv := G.frame.verticalLine_coord
        measurable_toFun := by
          change Measurable (fun z : Point => G.frame.verticalLine z.1 z.2)
          unfold UnitSquare.verticalLine; fun_prop
        measurable_invFun := G.frame.continuous_coord.measurable }
  have hΨ_sub : Ψ '' K ⊆ W := by
    rintro _ ⟨z, hz, rfl⟩
    apply G.uncovered
    rw [mem_preimage]
    dsimp only [Ψ]
    rw [G.frame.coord_verticalLine]
    exact hK_in_R ⟨z, hz, rfl⟩
  have hΨ_inv : Ψ ⁻¹' (Ψ '' K \ shiftedSlitSet ε shift) = K \ Ψ ⁻¹' shiftedSlitSet ε shift := by
    ext z
    simp only [mem_preimage, Set.mem_sdiff, mem_image]
    constructor
    · rintro ⟨⟨z', hz', heq⟩, hns⟩
      exact ⟨(eΨ.injective heq) ▸ hz', hns⟩
    · rintro ⟨hz, hns⟩
      exact ⟨⟨z, hz, rfl⟩, hns⟩
  have hvol_K_sdiff : volume.real (K \ Ψ ⁻¹' shiftedSlitSet ε shift) ≤
      volume.real (W \ shiftedSlitSet ε shift) := by
    have hsub' : Ψ '' K \ shiftedSlitSet ε shift ⊆ W \ shiftedSlitSet ε shift :=
      sdiff_subset_sdiff_left hΨ_sub
    have hm1 : MeasurableSet (Ψ '' K \ shiftedSlitSet ε shift) :=
      (eΨ.measurableEmbedding.measurableSet_image.mpr hK_meas).diff
        (measurableSet_shiftedSlitSet ε shift)
    have hvol_eq : volume (K \ Ψ ⁻¹' shiftedSlitSet ε shift) =
        volume (Ψ '' K \ shiftedSlitSet ε shift) := by
      rw [← hΨ_inv, hΨ_mp.measure_preimage hm1.nullMeasurableSet]
    rw [measureReal_def, measureReal_def, hvol_eq]
    exact ENNReal.toReal_mono (ne_top_of_le_ne_top hW (measure_mono sdiff_subset))
      (measure_mono hsub')
  -- Compute `volume.real K = 3 * ℓ^2 * δ / 8` (and in particular `≥ ℓ^2 * δ / 4`).
  have hslice_len (u : ℝ) (hu : u ∈ Ioo 0 (ℓ * δ / 2)) :
      hiX u - loX u = ℓ - u / δ ∧ ℓ / 2 ≤ hiX u - loX u := by
    have h1 : hiX u - loX u = ℓ - u / δ := by
      dsimp only [loX, hiX]; split_ifs <;> ring
    have h2 : u / δ ≤ ℓ / 2 := (div_le_iff₀ hδ_pos).mpr (by linarith [hu.2])
    exact ⟨h1, by linarith⟩
  have hK_vol : ℓ ^ 2 * δ / 4 ≤ volume.real K := by
    have hK_prod : volume K =
        ∫⁻ u in Ioo 0 (ℓ * δ / 2), ENNReal.ofReal (hiX u - loX u) := by
      rw [Measure.volume_eq_prod, Measure.prod_apply_symm hK_meas]
      have hcongr : ∀ u : ℝ, volume ((fun x : ℝ => (x, u)) ⁻¹' K) =
          (Ioo 0 (ℓ * δ / 2)).indicator (fun u => ENNReal.ofReal (hiX u - loX u)) u := by
        intro u
        by_cases hu : u ∈ Ioo 0 (ℓ * δ / 2)
        · rw [indicator_of_mem hu]
          have hset : (fun x : ℝ => (x, u)) ⁻¹' K = Ioo (loX u) (hiX u) := by
            ext x; simp only [mem_preimage, K, mem_ofPred_eq, hu, true_and]
          rw [hset, Real.volume_Ioo]
        · rw [indicator_of_notMem hu]
          have hset : (fun x : ℝ => (x, u)) ⁻¹' K = ∅ := by
            ext x; simp only [mem_preimage, K, mem_ofPred_eq, hu, false_and, mem_empty_iff_false]
          rw [hset, measure_empty]
      simp_rw [hcongr]
      exact lintegral_indicator measurableSet_Ioo _
    have hlb : ENNReal.ofReal (ℓ ^ 2 * δ / 4) ≤ volume K := by
      rw [hK_prod]
      calc ENNReal.ofReal (ℓ ^ 2 * δ / 4)
          = ∫⁻ _ in Ioo 0 (ℓ * δ / 2), ENNReal.ofReal (ℓ / 2) := by
            rw [setLIntegral_const, Real.volume_Ioo, sub_zero,
              ← ENNReal.ofReal_mul (by positivity)]
            congr 1; ring
        _ ≤ ∫⁻ u in Ioo 0 (ℓ * δ / 2), ENNReal.ofReal (hiX u - loX u) :=
            setLIntegral_mono' measurableSet_Ioo fun u hu =>
              ENNReal.ofReal_le_ofReal (hslice_len u hu).2
    have hK_fin : volume K ≠ ⊤ := by
      have hsub : K ⊆ Icc 0 ℓ ×ˢ Icc 0 (ℓ * δ / 2) := by
        rintro ⟨x, u⟩ ⟨⟨hu0, hu1⟩, hx1, hx2⟩
        dsimp only [loX, hiX] at hx1 hx2
        refine ⟨?_, ⟨hu0.le, hu1.le⟩⟩
        split_ifs at hx1 hx2
        · exact ⟨(div_nonneg hu0.le hδ_pos.le).trans hx1.le, hx2.le⟩
        · exact ⟨hx1.le, hx2.le.trans (by linarith [div_nonneg hu0.le hδ_pos.le])⟩
      refine ne_top_of_le_ne_top ?_ (measure_mono hsub)
      rw [Measure.volume_eq_prod, Measure.prod_prod]
      exact ENNReal.mul_ne_top measure_Icc_lt_top.ne measure_Icc_lt_top.ne
    rw [measureReal_def]
    exact (ENNReal.toReal_ofReal (by positivity)).symm.trans_le (ENNReal.toReal_mono hK_fin hlb)
  -- Split into Case 1 (large slope jump `δ ≥ 320 * ε / ℓ^2`) and Case 2 (large inclination).
  rcases hcase with hcase1 | hcase2
  · -- Case 1: `Ψ '' K` fits inside a `4 × 4` box, so `S` covers at most `48 * ε`? Actually
    -- check exact box size: for `(x, u) ∈ K`, `0 ≤ x ≤ ℓ ≤ 1`,
    -- `|G.lower.height x - G.lower.intercept| = |G.lower.slope * x| ≤ 1/4`,
    -- `0 ≤ u ≤ ℓ * δ / 2 ≤ 1/4`, so `‖Ψ(x,u) - p₀‖ ≤ ℓ + 1/2 ≤ 3/2 < 2`!
    let p₀ : Point := G.frame.verticalLine 0 G.lower.intercept
    have hbox : Ψ '' K ⊆ Icc (p₀.1 - 2) (p₀.1 + 2) ×ˢ Icc (p₀.2 - 2) (p₀.2 + 2) := by
      rintro _ ⟨⟨x, u⟩, ⟨⟨hu0, hu1⟩, hx1, hx2⟩, rfl⟩
      have hx_b : 0 ≤ x ∧ x ≤ 1 := by
        dsimp only [loX, hiX] at hx1 hx2
        split_ifs at hx1 hx2
        · exact ⟨(div_nonneg hu0.le hδ_pos.le).trans hx1.le, hx2.le.trans hL1⟩
        · exact ⟨hx1.le, (hx2.le.trans (by linarith [div_nonneg hu0.le hδ_pos.le])).trans hL1⟩
      have hδ_le : δ ≤ 1 / 2 := by
        dsimp only [δ]
        have := abs_sub G.upper.slope G.lower.slope
        linarith [hsL, hsU]
      have hu_b : 0 ≤ u ∧ u ≤ 1 / 4 := ⟨hu0.le, by nlinarith⟩
      have hdy : |G.lower.height x + u - G.lower.intercept| ≤ 1 / 2 := by
        have heq : G.lower.height x + u - G.lower.intercept = G.lower.slope * x + u := by
          simp only [AffineEdge.height]; ring
        rw [heq]
        calc |G.lower.slope * x + u|
            ≤ |G.lower.slope * x| + |u| := abs_add_le ..
          _ = |G.lower.slope| * |x| + u := by rw [abs_mul, abs_of_nonneg hu_b.1]
          _ ≤ (1 / 4) * 1 + 1 / 4 := by
              rw [abs_of_nonneg hx_b.1]; nlinarith
          _ = 1 / 2 := by norm_num
      have hdx1 : |(Ψ (x, u)).1 - p₀.1| ≤ 2 := by
        have heq : (Ψ (x, u)).1 - p₀.1 =
            x * Real.cos G.frame.angle - (G.lower.height x + u - G.lower.intercept) *
              Real.sin G.frame.angle := by
          simp only [Ψ, Φ, p₀, UnitSquare.verticalLine]; ring
        rw [heq]
        calc |x * Real.cos G.frame.angle -
              (G.lower.height x + u - G.lower.intercept) * Real.sin G.frame.angle|
            ≤ |x * Real.cos G.frame.angle| +
              |(G.lower.height x + u - G.lower.intercept) * Real.sin G.frame.angle| := abs_sub ..
          _ = |x| * |Real.cos G.frame.angle| +
              |G.lower.height x + u - G.lower.intercept| * |Real.sin G.frame.angle| := by
              rw [abs_mul, abs_mul]
          _ ≤ 1 * 1 + (1 / 2) * 1 := by
              rw [abs_of_nonneg hx_b.1]
              gcongr
              · exact hx_b.2
              · exact Real.abs_cos_le_one _
              · exact Real.abs_sin_le_one _
          _ ≤ 2 := by norm_num
      have hdx2 : |(Ψ (x, u)).2 - p₀.2| ≤ 2 := by
        have heq : (Ψ (x, u)).2 - p₀.2 =
            x * Real.sin G.frame.angle + (G.lower.height x + u - G.lower.intercept) *
              Real.cos G.frame.angle := by
          simp only [Ψ, Φ, p₀, UnitSquare.verticalLine]; ring
        rw [heq]
        calc |x * Real.sin G.frame.angle +
              (G.lower.height x + u - G.lower.intercept) * Real.cos G.frame.angle|
            ≤ |x * Real.sin G.frame.angle| +
              |(G.lower.height x + u - G.lower.intercept) * Real.cos G.frame.angle| :=
              abs_add_le ..
          _ = |x| * |Real.sin G.frame.angle| +
              |G.lower.height x + u - G.lower.intercept| * |Real.cos G.frame.angle| := by
              rw [abs_mul, abs_mul]
          _ ≤ 1 * 1 + (1 / 2) * 1 := by
              rw [abs_of_nonneg hx_b.1]
              gcongr
              · exact hx_b.2
              · exact Real.abs_sin_le_one _
              · exact Real.abs_cos_le_one _
          _ ≤ 2 := by norm_num
      exact ⟨⟨by linarith [(abs_le.mp hdx1).1], by linarith [(abs_le.mp hdx1).2]⟩,
        ⟨by linarith [(abs_le.mp hdx2).1], by linarith [(abs_le.mp hdx2).2]⟩⟩
    have hslit_le : volume.real (Ψ '' K ∩ shiftedSlitSet ε shift) ≤ 48 * ε := by
      have hbox_slit := volume_box_inter_shiftedSlitSet_le (p₀.1 - 2) (p₀.1 + 2)
        (p₀.2 - 2) (p₀.2 + 2) ε shift (by linarith) (by linarith) hε0
      have hfin_box : volume ((Icc (p₀.1 - 2) (p₀.1 + 2) ×ˢ Icc (p₀.2 - 2) (p₀.2 + 2)) ∩
          shiftedSlitSet ε shift) ≠ ⊤ := by
        refine ne_top_of_le_ne_top ?_ (measure_mono inter_subset_left)
        rw [Measure.volume_eq_prod, Measure.prod_prod]
        exact ENNReal.mul_ne_top measure_Icc_lt_top.ne measure_Icc_lt_top.ne
      calc volume.real (Ψ '' K ∩ shiftedSlitSet ε shift)
          ≤ volume.real ((Icc (p₀.1 - 2) (p₀.1 + 2) ×ˢ Icc (p₀.2 - 2) (p₀.2 + 2)) ∩
              shiftedSlitSet ε shift) :=
            measureReal_mono (inter_subset_inter_left _ hbox) hfin_box
        _ ≤ ((p₀.1 + 2 - (p₀.1 - 2) + 2) * (p₀.2 + 2 - (p₀.2 - 2)) +
              (p₀.1 + 2 - (p₀.1 - 2)) * (p₀.2 + 2 - (p₀.2 - 2) + 2)) * ε := hbox_slit
        _ = 48 * ε := by ring
    have hvol_ΨK : volume.real (Ψ '' K) = volume.real K := by
      have hmK : MeasurableSet (Ψ '' K) := eΨ.measurableEmbedding.measurableSet_image.mpr hK_meas
      have hpre : Ψ ⁻¹' (Ψ '' K) = K :=
        preimage_image_eq K (show Function.Injective Ψ from eΨ.injective)
      rw [measureReal_def, measureReal_def, ← hΨ_mp.measure_preimage hmK.nullMeasurableSet, hpre]
    have hfin_ΨK : volume (Ψ '' K) ≠ ⊤ := ne_top_of_le_ne_top hW (measure_mono hΨ_sub)
    have hdiff_vol : volume.real (Ψ '' K) - volume.real (Ψ '' K ∩ shiftedSlitSet ε shift) ≤
        volume.real (Ψ '' K \ shiftedSlitSet ε shift) := by
      have hsplit : Ψ '' K =
          (Ψ '' K \ shiftedSlitSet ε shift) ∪ (Ψ '' K ∩ shiftedSlitSet ε shift) :=
        (sdiff_union_inter _ _).symm
      have hm_inter : MeasurableSet (Ψ '' K ∩ shiftedSlitSet ε shift) :=
        (eΨ.measurableEmbedding.measurableSet_image.mpr hK_meas).inter
          (measurableSet_shiftedSlitSet ε shift)
      have hadd : volume (Ψ '' K) = volume (Ψ '' K \ shiftedSlitSet ε shift) +
          volume (Ψ '' K ∩ shiftedSlitSet ε shift) := by
        conv_lhs => rw [hsplit]
        exact measure_union disjoint_sdiff_inter hm_inter
      rw [measureReal_def, measureReal_def, measureReal_def, hadd,
        ENNReal.toReal_add (ne_top_of_le_ne_top hfin_ΨK (measure_mono sdiff_subset))
          (ne_top_of_le_ne_top hfin_ΨK (measure_mono inter_subset_left))]
      linarith
    have hvol_W : volume.real (Ψ '' K \ shiftedSlitSet ε shift) ≤
        volume.real (W \ shiftedSlitSet ε shift) :=
      measureReal_mono (sdiff_subset_sdiff_left hΨ_sub)
        (ne_top_of_le_ne_top hW (measure_mono sdiff_subset))
    have hε_small : 48 * ε ≤ ℓ ^ 2 * δ / 8 := by
      have h1 : 400 * ε ≤ δ * ℓ ^ 2 := (div_le_iff₀ (sq_pos_of_pos hℓ)).mp hcase1
      linarith
    linarith
  · -- Case 2: `200 * ε / ℓ ≤ q.inclination`. Slice `K \ Ψ ⁻¹' S` horizontally at each `u`!
    -- Velocity vector of `x ↦ Ψ (x, u)` is `(a_x, a_y)` with direction
    -- `φ = G.frame.angle + arctan G.lower.slope`.
    let ax : ℝ := Real.cos G.frame.angle - G.lower.slope * Real.sin G.frame.angle
    let ay : ℝ := Real.sin G.frame.angle + G.lower.slope * Real.cos G.frame.angle
    let φ : ℝ := G.frame.angle + Real.arctan G.lower.slope
    have hnorm : Real.sqrt (1 + G.lower.slope ^ 2) ≥ 1 := by
      rw [ge_iff_le, Real.le_sqrt (by norm_num) (by positivity)]
      nlinarith [sq_nonneg G.lower.slope]
    have hcos_φ : Real.cos φ = ax / Real.sqrt (1 + G.lower.slope ^ 2) := by
      dsimp only [φ, ax]
      rw [Real.cos_add, Real.cos_arctan, Real.sin_arctan]
      ring
    have hsin_φ : Real.sin φ = ay / Real.sqrt (1 + G.lower.slope ^ 2) := by
      dsimp only [φ, ay]
      rw [Real.sin_add, Real.cos_arctan, Real.sin_arctan]
      ring
    have hφ_inc : (UnitSquare.mk 0 φ).inclination = q.inclination := by
      rw [UnitSquare.inclination_eq_orientationDist, UnitSquare.inclination_eq_orientationDist]
      unfold orientationDist
      exact congrArg (fun z => dist z (orientation 0) / 4) G.lower_dir.symm
    have hcs_lb := half_inclination_le_abs_cos_sin φ
    rw [hφ_inc] at hcs_lb
    have hax_lb : q.inclination / 2 ≤ |ax| := by
      have h1 : |Real.cos φ| = |ax| / Real.sqrt (1 + G.lower.slope ^ 2) := by
        rw [hcos_φ, abs_div, abs_of_pos (Real.sqrt_pos.mpr (by positivity))]
      have h2 : |Real.cos φ| ≤ |ax| := by
        rw [h1, div_le_iff₀ (Real.sqrt_pos.mpr (by positivity))]
        nlinarith [abs_nonneg ax]
      linarith [hcs_lb.1]
    have hay_lb : q.inclination / 2 ≤ |ay| := by
      have h1 : |Real.sin φ| = |ay| / Real.sqrt (1 + G.lower.slope ^ 2) := by
        rw [hsin_φ, abs_div, abs_of_pos (Real.sqrt_pos.mpr (by positivity))]
      have h2 : |Real.sin φ| ≤ |ay| := by
        rw [h1, div_le_iff₀ (Real.sqrt_pos.mpr (by positivity))]
        nlinarith [abs_nonneg ay]
      linarith [hcs_lb.2]
    -- On every slice `u ∈ Ioo 0 (ℓ * δ / 2)`, the non-slit slice length is `≥ ℓ / 4`.
    have hslice_lb (u : ℝ) (hu : u ∈ Ioo 0 (ℓ * δ / 2)) :
        ENNReal.ofReal (ℓ / 4) ≤ volume {x : ℝ | (x, u) ∈ K \ Ψ ⁻¹' shiftedSlitSet ε shift} := by
      have hlo_lt : loX u < hiX u := by linarith [(hslice_len u hu).2]
      have hlen := (hslice_len u hu).1
      have hlen_ge := (hslice_len u hu).2
      have hlen_le : hiX u - loX u ≤ ℓ := by linarith [div_nonneg hu.1.le hδ_pos.le]
      let A : Set ℝ := Ioo (loX u) (hiX u)
      let B : Set ℝ := {x ∈ Icc (loX u) (hiX u) | Ψ (x, u) ∈ shiftedSlitSet ε shift}
      have hsub_s : A \ B ⊆ {x : ℝ | (x, u) ∈ K \ Ψ ⁻¹' shiftedSlitSet ε shift} := by
        intro x ⟨hxA, hxnB⟩
        refine ⟨⟨hu, hxA⟩, fun hs => hxnB ⟨Ioo_subset_Icc_self hxA, hs⟩⟩
      have hB_le : volume.real B ≤ ℓ / 4 := by
        rcases hε0.eq_or_lt with rfl | hε_pos
        · have hB_emp : B = ∅ := by
            ext x; simp only [B, mem_ofPred_eq, shiftedSlitSet, mem_empty_iff_false, iff_false,
              not_and, not_or, not_lt]
            exact fun _ => ⟨Int.fract_nonneg _, Int.fract_nonneg _⟩
          rw [hB_emp, measureReal_empty]; linarith
        · have hinc_pos : 0 < q.inclination :=
            lt_of_lt_of_le (by positivity : 0 < 200 * ε / ℓ) hcase2
          have hax_ne : ax ≠ 0 := abs_pos.mp (by linarith)
          have hay_ne : ay ≠ 0 := abs_pos.mp (by linarith)
          let x0 : ℝ :=
            G.frame.center.1 - (G.lower.intercept + u) * Real.sin G.frame.angle + shift.1
          let y0 : ℝ :=
            G.frame.center.2 + (G.lower.intercept + u) * Real.cos G.frame.angle + shift.2
          have hΨ1 (x : ℝ) : (Ψ (x, u)).1 + shift.1 = x0 + ax * x := by
            simp only [Ψ, Φ, UnitSquare.verticalLine, AffineEdge.height, x0, ax]; ring
          have hΨ2 (x : ℝ) : (Ψ (x, u)).2 + shift.2 = y0 + ay * x := by
            simp only [Ψ, Φ, UnitSquare.verticalLine, AffineEdge.height, y0, ay]; ring
          let Bx : Set ℝ := {x ∈ Icc (loX u) (hiX u) | Int.fract (x0 + ax * x) < ε}
          let By : Set ℝ := {x ∈ Icc (loX u) (hiX u) | Int.fract (y0 + ay * x) < ε}
          have hB_sub : B ⊆ Bx ∪ By := by
            rintro x ⟨hxI, hs | hs⟩
            · exact Or.inl ⟨hxI, hΨ1 x ▸ hs⟩
            · exact Or.inr ⟨hxI, hΨ2 x ▸ hs⟩
          have hBx := volume_linear_fract_lt_le (x₀ := x0) hlo_lt.le hax_ne hε_pos.le
          have hBy := volume_linear_fract_lt_le (x₀ := y0) hlo_lt.le hay_ne hε_pos.le
          have hfinX : volume Bx ≠ ⊤ :=
            ne_top_of_le_ne_top measure_Icc_lt_top.ne (measure_mono fun _ h => h.1)
          have hfinY : volume By ≠ ⊤ :=
            ne_top_of_le_ne_top measure_Icc_lt_top.ne (measure_mono fun _ h => h.1)
          have hB_union : volume.real B ≤ volume.real Bx + volume.real By := by
            rw [measureReal_def, measureReal_def, measureReal_def, ← ENNReal.toReal_add hfinX hfinY]
            exact ENNReal.toReal_mono (ENNReal.add_ne_top.mpr ⟨hfinX, hfinY⟩)
              ((measure_mono hB_sub).trans (measure_union_le ..))
          have hdiv1 : 2 * ε / |ax| ≤ ℓ / 50 := by
            rw [div_le_iff₀ (abs_pos.mpr hax_ne)]
            have h1 : 200 * ε ≤ q.inclination * ℓ := (div_le_iff₀ hℓ).mp hcase2
            nlinarith
          have hdiv2 : 2 * ε / |ay| ≤ ℓ / 50 := by
            rw [div_le_iff₀ (abs_pos.mpr hay_ne)]
            have h1 : 200 * ε ≤ q.inclination * ℓ := (div_le_iff₀ hℓ).mp hcase2
            nlinarith
          have hterm_eps : (hiX u - loX u) * ε ≤ ℓ / 16 := by nlinarith
          linarith
      have hA_vol : volume A = ENNReal.ofReal (hiX u - loX u) := Real.volume_Ioo
      have hfin_B : volume B ≠ ⊤ :=
        ne_top_of_le_ne_top measure_Icc_lt_top.ne (measure_mono fun _ h => h.1)
      have hA_le : volume A ≤ volume (A \ B) + volume B := by
        calc volume A ≤ volume ((A \ B) ∪ B) := measure_mono (fun x hx => by
              by_cases hb : x ∈ B
              · exact Or.inr hb
              · exact Or.inl ⟨hx, hb⟩)
          _ ≤ volume (A \ B) + volume B := measure_union_le ..
      have hfin_AB : volume (A \ B) ≠ ⊤ :=
        ne_top_of_le_ne_top measure_Ioo_lt_top.ne (measure_mono sdiff_subset)
      have hAB_real : ℓ / 4 ≤ volume.real (A \ B) := by
        have h1 : volume.real A ≤ volume.real (A \ B) + volume.real B := by
          rw [measureReal_def, measureReal_def, measureReal_def,
            ← ENNReal.toReal_add hfin_AB hfin_B]
          exact ENNReal.toReal_mono (ENNReal.add_ne_top.mpr ⟨hfin_AB, hfin_B⟩) hA_le
        have h2 : volume.real A = hiX u - loX u := by
          rw [measureReal_def, hA_vol, ENNReal.toReal_ofReal (sub_nonneg.mpr hlo_lt.le)]
        linarith
      calc ENNReal.ofReal (ℓ / 4)
          ≤ ENNReal.ofReal (volume.real (A \ B)) := ENNReal.ofReal_le_ofReal hAB_real
        _ = volume (A \ B) := by rw [measureReal_def, ENNReal.ofReal_toReal hfin_AB]
        _ ≤ volume {x : ℝ | (x, u) ∈ K \ Ψ ⁻¹' shiftedSlitSet ε shift} := measure_mono hsub_s
    -- Integrate the slice lower bound over `u ∈ Ioo 0 (ℓ * δ / 2)`.
    have hm_sdiff : MeasurableSet (K \ Ψ ⁻¹' shiftedSlitSet ε shift) :=
      hK_meas.diff ((measurableSet_shiftedSlitSet ε shift).preimage eΨ.measurable)
    have hlb : ENNReal.ofReal (ℓ ^ 2 * δ / 8) ≤ volume (K \ Ψ ⁻¹' shiftedSlitSet ε shift) := by
      rw [Measure.volume_eq_prod, Measure.prod_apply_symm hm_sdiff]
      calc ENNReal.ofReal (ℓ ^ 2 * δ / 8)
          = ∫⁻ _ in Ioo 0 (ℓ * δ / 2), ENNReal.ofReal (ℓ / 4) := by
            rw [setLIntegral_const, Real.volume_Ioo, sub_zero,
              ← ENNReal.ofReal_mul (by positivity)]
            congr 1; ring
        _ ≤ ∫⁻ u in Ioo 0 (ℓ * δ / 2), volume {x : ℝ | (x, u) ∈ K \ Ψ ⁻¹' shiftedSlitSet ε shift} :=
            setLIntegral_mono' measurableSet_Ioo hslice_lb
        _ ≤ ∫⁻ u, volume {x : ℝ | (x, u) ∈ K \ Ψ ⁻¹' shiftedSlitSet ε shift} :=
            setLIntegral_le_lintegral _ _
    have hfin_sd : volume (K \ Ψ ⁻¹' shiftedSlitSet ε shift) ≠ ⊤ := by
      have hm1 : MeasurableSet (Ψ '' K \ shiftedSlitSet ε shift) :=
        (eΨ.measurableEmbedding.measurableSet_image.mpr hK_meas).diff
          (measurableSet_shiftedSlitSet ε shift)
      rw [← hΨ_inv, hΨ_mp.measure_preimage hm1.nullMeasurableSet]
      exact ne_top_of_le_ne_top hW (measure_mono (sdiff_subset.trans hΨ_sub))
    calc ℓ ^ 2 * δ / 8
        = (ENNReal.ofReal (ℓ ^ 2 * δ / 8)).toReal := (ENNReal.toReal_ofReal (by positivity)).symm
      _ ≤ volume.real (K \ Ψ ⁻¹' shiftedSlitSet ε shift) := by
          rw [measureReal_def]; exact ENNReal.toReal_mono hfin_sd hlb
      _ ≤ volume.real (W \ shiftedSlitSet ε shift) := hvol_K_sdiff

/-! ## Section 2: Explicit-length `FacingGap` persistence and axis-parallel detours -/

/-- A closed sub-segment of length `L` along a shared edge between `a.turn s` (top face) and
`b.turn t` (bottom face), strictly inside the interior of both edges and inside `D`. -/
private structure LongAlignedContact (L : ℝ) (D : Set Point) (a b : UnitSquare) where
  len_pos : 0 < L
  len_le : L ≤ 1
  s : ℤ
  t : ℤ
  base : Point
  parallel : (a.turn s).angle = (b.turn t).angle
  seg_in : ∀ x ∈ Icc (0 : ℝ) L, (UnitSquare.mk base (a.turn s).angle).verticalLine x 0 ∈ D
  lower_tan : ∀ x ∈ Icc (0 : ℝ) L,
    ((a.turn s).coord ((UnitSquare.mk base (a.turn s).angle).verticalLine x 0)).1 ∈
      Ioo (-(1 / 2 : ℝ)) (1 / 2)
  lower_nrm : ((a.turn s).coord base).2 = 1 / 2
  upper_tan : ∀ x ∈ Icc (0 : ℝ) L,
    ((b.turn t).coord ((UnitSquare.mk base (a.turn s).angle).verticalLine x 0)).1 ∈
      Ioo (-(1 / 2 : ℝ)) (1 / 2)
  upper_nrm : ((b.turn t).coord base).2 = -(1 / 2)

/-- Every `SharesSegment` yields a `LongAlignedContact` of some positive length `L ∈ (0, 1]`. -/
private theorem SharesSegment.exists_longAlignedContact {D : Set Point} (hD : IsOpen D)
    {a b : UnitSquare} (h : SharesSegment D a b) (hd : Disjoint a.openTile b.openTile) :
    ∃ L : ℝ, Nonempty (LongAlignedContact L D a b) := by
  obtain ⟨m, hm, s, t, H⟩ := h.exists_alignedContact hd
  let F := UnitSquare.mk m (a.turn s).angle
  have hcont : Continuous (fun x : ℝ => F.verticalLine x 0) := by
    unfold UnitSquare.verticalLine; fun_prop
  have h0 : F.verticalLine 0 0 = m := by simp [F, UnitSquare.verticalLine]
  have hD_nhds : {x : ℝ | F.verticalLine x 0 ∈ D} ∈ 𝓝 (0 : ℝ) :=
    hcont.continuousAt.preimage_mem_nhds (h0.symm ▸ hD.mem_nhds hm)
  have h1_mem : ((a.turn s).coord (F.verticalLine 0 0)).1 ∈ Ioo (-(1 / 2 : ℝ)) (1 / 2) := by
    rw [h0]; exact H.lower_tangent
  have h2_mem : ((b.turn t).coord (F.verticalLine 0 0)).1 ∈ Ioo (-(1 / 2 : ℝ)) (1 / 2) := by
    rw [h0]; exact H.upper_tangent
  have h1_nhds : {x : ℝ | ((a.turn s).coord (F.verticalLine x 0)).1 ∈ Ioo (-(1 / 2 : ℝ)) (1 / 2)} ∈
      𝓝 (0 : ℝ) :=
    ((continuous_fst.comp ((a.turn s).continuous_coord.comp hcont)).continuousAt).preimage_mem_nhds
      (isOpen_Ioo.mem_nhds h1_mem)
  have h2_nhds : {x : ℝ | ((b.turn t).coord (F.verticalLine x 0)).1 ∈ Ioo (-(1 / 2 : ℝ)) (1 / 2)} ∈
      𝓝 (0 : ℝ) :=
    ((continuous_fst.comp ((b.turn t).continuous_coord.comp hcont)).continuousAt).preimage_mem_nhds
      (isOpen_Ioo.mem_nhds h2_mem)
  obtain ⟨δ, hδ, hball⟩ :=
    Metric.mem_nhds_iff.mp (Filter.inter_mem hD_nhds (Filter.inter_mem h1_nhds h2_nhds))
  let L := min (δ / 2) 1
  have hL_pos : 0 < L := lt_min (half_pos hδ) zero_lt_one
  have hL_le : L ≤ 1 := min_le_right ..
  have hsub : ∀ x ∈ Icc (0 : ℝ) L, x ∈ Metric.ball (0 : ℝ) δ := by
    intro x ⟨hx0, hx1⟩
    rw [Metric.mem_ball, Real.dist_eq, sub_zero, abs_of_nonneg hx0]
    exact hx1.trans_lt ((min_le_left ..).trans_lt (half_lt_self hδ))
  exact ⟨L, ⟨⟨hL_pos, hL_le, s, t, m, H.parallel,
    fun x hx => (hball (hsub x hx)).1,
    fun x hx => (hball (hsub x hx)).2.1, H.lower_normal,
    fun x hx => (hball (hsub x hx)).2.2, H.upper_normal⟩⟩⟩

private def localFaceGraph (q F : UnitSquare) (h : ℝ) : AffineEdge where
  intercept := (h - (q.coord F.center).2) / Real.cos (q.angle - F.angle)
  slope := Real.tan (q.angle - F.angle)

private theorem localFaceGraph_comparisons (q F : UnitSquare) (h x y : ℝ)
    (hc : 0 < Real.cos (q.angle - F.angle)) :
    ((q.coord (F.verticalLine x y)).2 < h ↔ y < (localFaceGraph q F h).height x) ∧
    (h < (q.coord (F.verticalLine x y)).2 ↔ (localFaceGraph q F h).height x < y) := by
  have he : (q.coord (F.verticalLine x y)).2 - h =
      Real.cos (q.angle - F.angle) * (y - (localFaceGraph q F h).height x) := by
    rw [q.coord_in_frame]
    simp only [AffineEdge.height, localFaceGraph, Real.tan_eq_sin_div_cos]
    field_simp [hc.ne']
    ring
  constructor
  · simpa only [mul_zero, ← he, sub_neg] using
      (mul_lt_mul_iff_of_pos_left (b := y - (localFaceGraph q F h).height x) (c := 0) hc)
  · simpa only [mul_zero, ← he, sub_pos] using
      (mul_lt_mul_iff_of_pos_left (b := 0) (c := y - (localFaceGraph q F h).height x) hc)

private theorem localFaceGraph_orientation (q F : UnitSquare) (h : ℝ)
    (hc : Real.cos (q.angle - F.angle) ≠ 0) :
    orientation q.angle = orientation (F.angle + Real.arctan (localFaceGraph q F h).slope) := by
  let α := q.angle - F.angle
  let β := Real.arctan (Real.tan α)
  have htan : Real.sin α / Real.cos α = Real.sin β / Real.cos β := by
    rw [← Real.tan_eq_sin_div_cos, ← Real.tan_eq_sin_div_cos, Real.tan_arctan]
  have he := (div_eq_div_iff hc (Real.cos_arctan_pos _).ne').mp htan
  have hs : Real.sin (α - β) = 0 := by rw [Real.sin_sub]; linarith
  obtain ⟨k, hk⟩ := Real.sin_eq_zero_iff.mp hs
  refine Real.Angle.angle_eq_iff_two_pi_dvd_sub.mpr ⟨2 * k, ?_⟩
  change 4 * q.angle - 4 * (F.angle + β) = 2 * Real.pi * ((2 * k : ℤ) : ℝ)
  change (k : ℝ) * Real.pi = q.angle - F.angle - β at hk
  push_cast
  linarith

private theorem tendsto_cos_sin_sub {q : ℕ → UnitSquare} {Q F : UnitSquare}
    (hq : Tendsto (fun j => (q j).parameters) atTop (𝓝 Q.parameters))
    (hang : Q.angle = F.angle) :
    Tendsto (fun j => Real.cos ((q j).angle - F.angle)) atTop (𝓝 1) ∧
    Tendsto (fun j => Real.sin ((q j).angle - F.angle)) atTop (𝓝 0) := by
  have ha : Tendsto (fun j => (((q j).angle - F.angle : ℝ) : Real.Angle)) atTop (𝓝 0) := by
    simpa only [UnitSquare.parameters, Real.Angle.coe_sub, hang, sub_self] using
      (hq.snd_nhds.sub_const (F.angle : Real.Angle))
  exact ⟨by simpa only [Function.comp_def, Real.Angle.cos_coe, Real.Angle.cos_zero] using
      Real.Angle.continuous_cos.continuousAt.tendsto.comp ha,
    by simpa only [Function.comp_def, Real.Angle.sin_coe, Real.Angle.sin_zero] using
      Real.Angle.continuous_sin.continuousAt.tendsto.comp ha⟩

/-- Explicit-length `FacingGap` persistence with vanishing slopes along a convergent sequence. -/
private theorem LongAlignedContact.eventually_facingGap {ι : Type*} [Finite ι]
    {tile : ℕ → ι → UnitSquare} {Q : ι → UnitSquare} {D : Set Point} (hD : IsOpen D)
    {i k : ι} (hik : i ≠ k) {L : ℝ} (H : LongAlignedContact L D (Q i) (Q k))
    (ht : ∀ a, Tendsto (fun j => (tile j a).parameters) atTop (𝓝 (Q a).parameters))
    (hd : ∀ j, Pairwise fun a b => Disjoint (tile j a).openTile (tile j b).openTile) :
    ∀ᶠ j in atTop, ∃ G : FacingGap (tile j i) (tile j k) (D \ ⋃ a, (tile j a).closedTile),
      G.length = L ∧ |G.lower.slope| ≤ 1 / 4 ∧ |G.upper.slope| ≤ 1 / 4 := by
  have hlim := disjoint_openTile_of_tendsto ht hd
  let A := (Q i).turn H.s
  let B := (Q k).turn H.t
  let a (j : ℕ) := (tile j i).turn H.s
  let b (j : ℕ) := (tile j k).turn H.t
  let F := UnitSquare.mk H.base A.angle
  let X (z : Point) : Point := F.verticalLine z.1 z.2
  have hX_cont : Continuous X := by unfold X UnitSquare.verticalLine; fun_prop
  have ha : Tendsto (fun j => (a j).parameters) atTop (𝓝 A.parameters) :=
    UnitSquare.tendsto_turn (ht i) H.s
  have hb : Tendsto (fun j => (b j).parameters) atTop (𝓝 B.parameters) :=
    UnitSquare.tendsto_turn (ht k) H.t
  -- Pointwise contact neighborhood holds around `(x₀, 0)` for every `x₀ ∈ [0, L]`.
  let Good (j : ℕ) (p : Point) : Prop :=
    p ∈ D ∧
    (∀ c, c ≠ i → c ≠ k → p ∉ (tile j c).closedTile) ∧
    ((a j).coord p).1 ∈ Ioo (-(1 / 2 : ℝ)) (1 / 2) ∧
    -(1 / 2 : ℝ) < ((a j).coord p).2 ∧
    ((b j).coord p).1 ∈ Ioo (-(1 / 2 : ℝ)) (1 / 2) ∧
    ((b j).coord p).2 < 1 / 2
  have hpoint (x₀ : ℝ) (hx₀ : x₀ ∈ Icc (0 : ℝ) L) :
      ∃ δ > (0 : ℝ), ∀ᶠ j in atTop,
        ∀ z : Point, z.1 ∈ Ioo (x₀ - δ) (x₀ + δ) → z.2 ∈ Ioo (-δ) δ → Good j (X z) := by
    let m := F.verticalLine x₀ 0
    have hA_nrm : (A.coord m).2 = 1 / 2 := by
      dsimp only [m]; rw [A.coord_in_frame]
      simp [A, F, H.lower_nrm]
    have hB_nrm : (B.coord m).2 = -(1 / 2) := by
      dsimp only [m]; rw [B.coord_in_frame]
      simp [A, B, F, H.parallel, H.upper_nrm]
    have hAC : AlignedContact A B m :=
      ⟨H.parallel, H.lower_tan x₀ hx₀, hA_nrm, H.upper_tan x₀ hx₀, hB_nrm⟩
    have hm_D : m ∈ D := H.seg_in x₀ hx₀
    have hothers : ∀ᶠ w : ℕ × Point in atTop ×ˢ 𝓝 m,
        ∀ c, c ≠ i → c ≠ k → w.2 ∉ (tile w.1 c).closedTile := by
      refine eventually_all.mpr fun c => ?_
      by_cases hci : c = i
      · exact Eventually.of_forall fun _ hn => (hn hci).elim
      by_cases hck : c = k
      · exact Eventually.of_forall fun _ _ hn => (hn hck).elim
      have hmiss := hAC.notMem_third (c := Q c) (by simpa [A] using hlim hci)
        (by simpa [B] using hlim hck)
      exact (UnitSquare.eventually_outside_closedTile ((ht c).comp tendsto_fst) tendsto_snd
        hmiss).mono fun _ hw _ _ => hw
    have ha_c :=
      UnitSquare.tendsto_coord (ha.comp tendsto_fst) (tendsto_snd (f := atTop) (g := 𝓝 m))
    have hb_c :=
      UnitSquare.tendsto_coord (hb.comp tendsto_fst) (tendsto_snd (f := atTop) (g := 𝓝 m))
    have hgood_m : ∀ᶠ w : ℕ × Point in atTop ×ˢ 𝓝 m, Good w.1 w.2 := by
      filter_upwards [tendsto_snd.eventually (hD.mem_nhds hm_D), hothers,
        ha_c.fst_nhds.eventually (isOpen_Ioo.mem_nhds hAC.lower_tangent),
        ha_c.snd_nhds.eventually (lt_mem_nhds
          (by rw [hA_nrm]; norm_num : -(1/2 : ℝ) < (A.coord m).2)),
        hb_c.fst_nhds.eventually (isOpen_Ioo.mem_nhds hAC.upper_tangent),
        hb_c.snd_nhds.eventually (gt_mem_nhds (by rw [hB_nrm]; norm_num : (B.coord m).2 < 1/2))]
        with w h1 h2 h3 h4 h5 h6
      exact ⟨h1, h2, h3, h4, h5, h6⟩
    have hX_t : Tendsto X (𝓝 (x₀, 0)) (𝓝 m) := hX_cont.tendsto (x₀, 0)
    have hprod : ∀ᶠ w : ℕ × Point in atTop ×ˢ 𝓝 (x₀, 0), Good w.1 (X w.2) :=
      (tendsto_fst.prodMk (hX_t.comp tendsto_snd)).eventually hgood_m
    obtain ⟨S, hS, V, hV, hSV⟩ := eventually_prod_iff.mp hprod
    obtain ⟨δ, hδ, hball⟩ := Metric.mem_nhds_iff.mp (show {z | V z} ∈ 𝓝 ((x₀, 0) : Point) from hV)
    refine ⟨δ, hδ, hS.mono fun j hj z hz1 hz2 => hSV hj (hball ?_)⟩
    simpa [Metric.mem_ball, Prod.dist_eq, Real.dist_eq, abs_lt] using
      And.intro (show -δ < z.1 - x₀ ∧ z.1 - x₀ < δ from ⟨by linarith [hz1.1], by linarith [hz1.2]⟩)
        hz2
  -- Compactness of `[0, L]` yields a uniform strip height `η > 0` and uniform `j`.
  choose r hr_pos hr_good using fun x : Icc (0 : ℝ) L => hpoint x.1 x.2
  have hcov : Icc (0 : ℝ) L ⊆ ⋃ x : Icc (0 : ℝ) L, Ioo (x.1 - r x) (x.1 + r x) := by
    intro x hx
    exact mem_iUnion.mpr ⟨⟨x, hx⟩, by linarith [hr_pos ⟨x, hx⟩], by linarith [hr_pos ⟨x, hx⟩]⟩
  obtain ⟨T, hT_cov⟩ := isCompact_Icc.elim_finite_subcover
    (fun x : Icc (0 : ℝ) L => Ioo (x.1 - r x) (x.1 + r x)) (fun _ => isOpen_Ioo) hcov
  have hT_ne : T.Nonempty := by
    by_contra h
    rw [Finset.not_nonempty_iff_eq_empty] at h
    have h0 : (0 : ℝ) ∈ Icc (0 : ℝ) L := left_mem_Icc.mpr H.len_pos.le
    have := hT_cov h0
    simp [h] at this
  let η : ℝ := T.inf' hT_ne r
  have hη_pos : 0 < η := (Finset.lt_inf'_iff hT_ne).mpr fun x _ => hr_pos x
  have hstrip : ∀ᶠ j in atTop, ∀ x ∈ Icc (0 : ℝ) L, ∀ y ∈ Ioo (-η) η, Good j (X (x, y)) := by
    have hall : ∀ᶠ j in atTop, ∀ c ∈ T,
        ∀ z : Point, z.1 ∈ Ioo (c.1 - r c) (c.1 + r c) → z.2 ∈ Ioo (-r c) (r c) → Good j (X z) :=
      eventually_all_finset T |>.mpr fun c _ => hr_good c
    filter_upwards [hall] with j hj x hx y hy
    obtain ⟨c, hcT, hxc⟩ := mem_iUnion₂.mp (hT_cov hx)
    have hη_le : η ≤ r c := Finset.inf'_le r hcT
    exact hj c hcT (x, y) hxc ⟨by linarith [hy.1], by linarith [hy.2]⟩
  -- Both affine face graphs converge uniformly on `[0, L]` to `0` with slopes converging to `0`.
  let f (j : ℕ) := localFaceGraph (a j) F (1 / 2)
  let g (j : ℕ) := localFaceGraph (b j) F (-(1 / 2))
  obtain ⟨hca, hsa⟩ := tendsto_cos_sin_sub (F := F) ha rfl
  obtain ⟨hcb, hsb⟩ := tendsto_cos_sin_sub (F := F) hb H.parallel.symm
  have hfa_int : Tendsto (fun j => (f j).intercept) atTop (𝓝 0) := by
    have hv := (UnitSquare.tendsto_coord ha (tendsto_const_nhds (x := F.center))).snd_nhds
    have hbase : (A.coord F.center).2 = 1 / 2 := H.lower_nrm
    rw [hbase] at hv
    have h1 := ((tendsto_const_nhds (x := (1 / 2 : ℝ))).sub hv).div hca one_ne_zero
    rw [sub_self, zero_div] at h1
    exact h1
  have hgb_int : Tendsto (fun j => (g j).intercept) atTop (𝓝 0) := by
    have hv := (UnitSquare.tendsto_coord hb (tendsto_const_nhds (x := F.center))).snd_nhds
    have hbase : (B.coord F.center).2 = -(1 / 2) := H.upper_nrm
    rw [hbase] at hv
    have h1 := ((tendsto_const_nhds (x := -(1 / 2 : ℝ))).sub hv).div hcb one_ne_zero
    rw [sub_self, zero_div] at h1
    exact h1
  have hfa_sl : Tendsto (fun j => (f j).slope) atTop (𝓝 0) := by
    have h1 := hsa.div hca one_ne_zero
    rw [zero_div] at h1
    exact h1.congr fun j => by simp [f, localFaceGraph, Real.tan_eq_sin_div_cos, Pi.div_apply]
  have hgb_sl : Tendsto (fun j => (g j).slope) atTop (𝓝 0) := by
    have h1 := hsb.div hcb one_ne_zero
    rw [zero_div] at h1
    exact h1.congr fun j => by simp [g, localFaceGraph, Real.tan_eq_sin_div_cos, Pi.div_apply]
  let δ_s : ℝ := min (1 / 4) (η / 2)
  have hδs : 0 < δ_s := lt_min (by norm_num) (half_pos hη_pos)
  filter_upwards [hstrip,
    hca.eventually (lt_mem_nhds zero_lt_one),
    hcb.eventually (lt_mem_nhds zero_lt_one),
    hfa_int.eventually (Metric.ball_mem_nhds 0 (half_pos hη_pos)),
    hgb_int.eventually (Metric.ball_mem_nhds 0 (half_pos hη_pos)),
    hfa_sl.eventually (Metric.ball_mem_nhds 0 hδs),
    hgb_sl.eventually (Metric.ball_mem_nhds 0 hδs)] with j hs ca cb hfi hgi hfs hgs
  simp only [Real.dist_eq, sub_zero] at hfi hgi hfs hgs
  have hfs_le : |(f j).slope| ≤ 1 / 4 := hfs.le.trans (min_le_left ..)
  have hgs_le : |(g j).slope| ≤ 1 / 4 := hgs.le.trans (min_le_left ..)
  have hf_in (x : ℝ) (hx : x ∈ Icc (0 : ℝ) L) : |(f j).height x| < η := by
    have h1 : |(f j).height x| ≤ |(f j).intercept| + |(f j).slope| * x := by
      unfold AffineEdge.height
      calc |(f j).intercept + (f j).slope * x|
          ≤ |(f j).intercept| + |(f j).slope * x| := abs_add_le ..
        _ = |(f j).intercept| + |(f j).slope| * x := by rw [abs_mul, abs_of_nonneg hx.1]
    have h2 : |(f j).slope| * x < η / 2 := by
      have : |(f j).slope| < η / 2 := hfs.trans_le (min_le_right ..)
      nlinarith [hx.1, hx.2, H.len_le, abs_nonneg (f j).slope]
    linarith
  have hg_in (x : ℝ) (hx : x ∈ Icc (0 : ℝ) L) : |(g j).height x| < η := by
    have h1 : |(g j).height x| ≤ |(g j).intercept| + |(g j).slope| * x := by
      unfold AffineEdge.height
      calc |(g j).intercept + (g j).slope * x|
          ≤ |(g j).intercept| + |(g j).slope * x| := abs_add_le ..
        _ = |(g j).intercept| + |(g j).slope| * x := by rw [abs_mul, abs_of_nonneg hx.1]
    have h2 : |(g j).slope| * x < η / 2 := by
      have : |(g j).slope| < η / 2 := hgs.trans_le (min_le_right ..)
      nlinarith [hx.1, hx.2, H.len_le, abs_nonneg (g j).slope]
    linarith
  have horder (x : ℝ) (hx : x ∈ Icc (0 : ℝ) L) : (f j).height x ≤ (g j).height x := by
    by_contra! hover
    let y := ((f j).height x + (g j).height x) / 2
    have hy_in : y ∈ Ioo (-η) η := by
      have hf' := abs_lt.mp (hf_in x hx)
      have hg' := abs_lt.mp (hg_in x hx)
      exact ⟨by dsimp [y]; linarith, by dsimp [y]; linarith⟩
    have hN := hs x hx y hy_in
    have hl : X (x, y) ∈ (a j).openTile := ⟨hN.2.2.1, hN.2.2.2.1,
      (localFaceGraph_comparisons (a j) F _ x y ca).1.mpr (by dsimp [y]; linarith)⟩
    have hu : X (x, y) ∈ (b j).openTile := ⟨hN.2.2.2.2.1,
      (localFaceGraph_comparisons (b j) F _ x y cb).2.mpr (by dsimp [y]; linarith), hN.2.2.2.2.2⟩
    exact disjoint_left.mp (hd j hik) (by simpa [a] using hl) (by simpa [b] using hu)
  refine ⟨⟨F, f j, g j, L, H.len_pos, horder 0 (left_mem_Icc.mpr H.len_pos.le),
    horder L (right_mem_Icc.mpr H.len_pos.le), ?_, ?_, ?_⟩, rfl, hfs_le, hgs_le⟩
  · exact ((tile j i).orientation_turn H.s).symm.trans (localFaceGraph_orientation (a j) F _ ca.ne')
  · exact ((tile j k).orientation_turn H.t).symm.trans (localFaceGraph_orientation (b j) F _ cb.ne')
  · intro p ⟨hx, hyf, hyg⟩
    let x := (F.coord p).1
    let y := (F.coord p).2
    have hy_in : y ∈ Ioo (-η) η := by
      have hf' := abs_lt.mp (hf_in x hx)
      have hg' := abs_lt.mp (hg_in x hx)
      exact ⟨by linarith, by linarith⟩
    have hN := hs x hx y hy_in
    have hp' : X (x, y) = p := F.verticalLine_coord p
    rw [hp'] at hN
    refine ⟨hN.1, fun hc => ?_⟩
    obtain ⟨z, hz⟩ := mem_iUnion.mp hc
    rcases eq_or_ne z i with rfl | hzi
    · have ha' : p ∈ (a j).closedTile := by simpa [a] using hz
      have ho := (localFaceGraph_comparisons (a j) F _ x y ca).2.mpr hyf
      rw [F.verticalLine_coord p] at ho
      exact ho.not_ge ha'.2.2
    rcases eq_or_ne z k with rfl | hzk
    · have hb' : p ∈ (b j).closedTile := by simpa [b] using hz
      have ho := (localFaceGraph_comparisons (b j) F _ x y cb).1.mpr hyg
      rw [F.verticalLine_coord p] at ho
      exact ho.not_ge hb'.2.1
    exact hN.2.1 z hzi hzk hz

/-! ### Axis-parallel zero-waste tiling detour to `L = 1/3` contacts -/

private theorem exists_turn_angle_zero {q : UnitSquare} (h : orientation q.angle = 0) :
    ∃ s : ℤ, (q.turn s).angle = 0 := by
  obtain ⟨k, hk⟩ := Real.Angle.angle_eq_iff_two_pi_dvd_sub.mp h
  refine ⟨-k, ?_⟩
  change 4 * q.angle - 0 = 2 * Real.pi * k at hk
  simp only [UnitSquare.turn, Int.cast_neg]
  linarith

private theorem axisParallel_tiles_eq {q : UnitSquare} (h : orientation q.angle = 0) :
    q.closedTile =
      Icc (q.center.1 - 1 / 2) (q.center.1 + 1 / 2) ×ˢ
        Icc (q.center.2 - 1 / 2) (q.center.2 + 1 / 2) ∧
    q.openTile =
      Ioo (q.center.1 - 1 / 2) (q.center.1 + 1 / 2) ×ˢ
        Ioo (q.center.2 - 1 / 2) (q.center.2 + 1 / 2) := by
  obtain ⟨s, hs⟩ := exists_turn_angle_zero h
  have hcl : q.closedTile = (q.turn s).closedTile := (q.closedTile_turn s).symm
  have hop : q.openTile = (q.turn s).openTile := (q.openTile_turn s).symm
  have hc : (q.turn s).center = q.center := rfl
  constructor
  · rw [hcl]; ext ⟨x, y⟩
    simp only [UnitSquare.closedTile, mem_preimage, UnitSquare.coord, hs, hc, Real.cos_zero,
      Real.sin_zero, mul_one, mul_zero, mem_prod, mem_Icc]
    constructor <;> rintro ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩ <;> exact ⟨⟨by linarith, by linarith⟩,
      ⟨by linarith, by linarith⟩⟩
  · rw [hop]; ext ⟨x, y⟩
    simp only [UnitSquare.openTile, mem_preimage, UnitSquare.coord, hs, hc, Real.cos_zero,
      Real.sin_zero, mul_one, mul_zero, mem_prod, mem_Ioo]
    constructor <;> rintro ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩ <;> exact ⟨⟨by linarith, by linarith⟩,
      ⟨by linarith, by linarith⟩⟩

/-- Horizontal long aligned contact for two axis-parallel tiles with `y_b = y_a + 1` and
`|x_b - x_a| ≤ 1/2`. -/
private def axisParallel_longAligned_horiz {a b : UnitSquare}
    (ha0 : orientation a.angle = 0) (hb0 : orientation b.angle = 0)
    (hy : b.center.2 = a.center.2 + 1) (hx : |b.center.1 - a.center.1| ≤ 1 / 2)
    (hD : a.closedTile ⊆ disk 0 10 ∨ b.closedTile ⊆ disk 0 10) :
    LongAlignedContact (1 / 3) (disk 0 10) a b := by
  have hs_ex := exists_turn_angle_zero ha0
  have ht_ex := exists_turn_angle_zero hb0
  let s := hs_ex.choose
  let t := ht_ex.choose
  have hs : (a.turn s).angle = 0 := hs_ex.choose_spec
  have ht : (b.turn t).angle = 0 := ht_ex.choose_spec
  have hca : (a.turn s).center = a.center := rfl
  have hcb : (b.turn t).center = b.center := rfl
  let ulo := max (a.center.1 - 1 / 2) (b.center.1 - 1 / 2)
  let uhi := min (a.center.1 + 1 / 2) (b.center.1 + 1 / 2)
  let xbase := (ulo + uhi) / 2 - 1 / 6
  have hx' := abs_le.mp hx
  have hgap : uhi - ulo ≥ 1 / 2 := by
    dsimp only [ulo, uhi]
    rcases le_total a.center.1 b.center.1 with h | h
    · rw [max_eq_right (by linarith), min_eq_left (by linarith)]; linarith
    · rw [max_eq_left (by linarith), min_eq_right (by linarith)]; linarith
  have hlo_a : a.center.1 - 1 / 2 ≤ ulo := le_max_left ..
  have hhi_a : uhi ≤ a.center.1 + 1 / 2 := min_le_left ..
  have hlo_b : b.center.1 - 1 / 2 ≤ ulo := le_max_right ..
  have hhi_b : uhi ≤ b.center.1 + 1 / 2 := min_le_right ..
  refine ⟨by norm_num, by norm_num, s, t, (xbase, a.center.2 + 1 / 2), by rw [hs, ht],
    ?_, ?_, ?_, ?_, ?_⟩
  · intro x ⟨hx0, hx1⟩
    rcases hD with haD | hbD
    · apply haD
      rw [(axisParallel_tiles_eq ha0).1]
      simp only [UnitSquare.verticalLine, hs, Real.cos_zero, Real.sin_zero, mul_one, mul_zero,
        sub_zero, add_zero, mem_prod, mem_Icc]
      exact ⟨⟨by dsimp [xbase]; linarith, by dsimp [xbase]; linarith⟩, ⟨by linarith, le_rfl⟩⟩
    · apply hbD
      rw [(axisParallel_tiles_eq hb0).1]
      simp only [UnitSquare.verticalLine, hs, Real.cos_zero, Real.sin_zero, mul_one, mul_zero,
        sub_zero, add_zero, mem_prod, mem_Icc]
      exact ⟨⟨by dsimp [xbase]; linarith, by dsimp [xbase]; linarith⟩,
        ⟨by linarith, by linarith⟩⟩
  · intro x ⟨hx0, hx1⟩
    simp only [UnitSquare.coord, UnitSquare.verticalLine, hs, hca, Real.cos_zero, Real.sin_zero,
      mul_one, mul_zero, sub_zero, add_zero, mem_Ioo]
    exact ⟨by dsimp [xbase]; linarith, by dsimp [xbase]; linarith⟩
  · simp only [UnitSquare.coord, hs, hca, Real.cos_zero, Real.sin_zero]; linarith
  · intro x ⟨hx0, hx1⟩
    simp only [UnitSquare.coord, UnitSquare.verticalLine, hs, ht, hcb, Real.cos_zero, Real.sin_zero,
      mul_one, mul_zero, sub_zero, add_zero, mem_Ioo]
    exact ⟨by dsimp [xbase]; linarith, by dsimp [xbase]; linarith⟩
  · simp only [UnitSquare.coord, ht, hcb, Real.cos_zero, Real.sin_zero]; linarith

/-- Vertical long aligned contact for two axis-parallel tiles with `x_b = x_a + 1` and
`|y_b - y_a| ≤ 1/2`. -/
private def axisParallel_longAligned_vert {a b : UnitSquare}
    (ha0 : orientation a.angle = 0) (hb0 : orientation b.angle = 0)
    (hx : b.center.1 = a.center.1 + 1) (hy : |b.center.2 - a.center.2| ≤ 1 / 2)
    (hD : a.closedTile ⊆ disk 0 10 ∨ b.closedTile ⊆ disk 0 10) :
    LongAlignedContact (1 / 3) (disk 0 10) a b := by
  have hs_ex := exists_turn_angle_zero ha0
  have ht_ex := exists_turn_angle_zero hb0
  let s0 := hs_ex.choose
  let t0 := ht_ex.choose
  have hs0 : (a.turn s0).angle = 0 := hs_ex.choose_spec
  have ht0 : (b.turn t0).angle = 0 := ht_ex.choose_spec
  let s := s0 - 1
  let t := t0 - 1
  have hs : (a.turn s).angle = -(Real.pi / 2) := by
    have : (a.turn s0).angle = 0 := hs0
    simp only [UnitSquare.turn, s, Int.cast_sub, Int.cast_one] at this ⊢; linarith
  have ht : (b.turn t).angle = -(Real.pi / 2) := by
    have : (b.turn t0).angle = 0 := ht0
    simp only [UnitSquare.turn, t, Int.cast_sub, Int.cast_one] at this ⊢; linarith
  have hca : (a.turn s).center = a.center := rfl
  have hcb : (b.turn t).center = b.center := rfl
  let vlo := max (a.center.2 - 1 / 2) (b.center.2 - 1 / 2)
  let vhi := min (a.center.2 + 1 / 2) (b.center.2 + 1 / 2)
  let ybase := (vlo + vhi) / 2 + 1 / 6
  have hy' := abs_le.mp hy
  have hgap : vhi - vlo ≥ 1 / 2 := by
    dsimp only [vlo, vhi]
    rcases le_total a.center.2 b.center.2 with h | h
    · rw [max_eq_right (by linarith), min_eq_left (by linarith)]; linarith
    · rw [max_eq_left (by linarith), min_eq_right (by linarith)]; linarith
  have hlo_a : a.center.2 - 1 / 2 ≤ vlo := le_max_left ..
  have hhi_a : vhi ≤ a.center.2 + 1 / 2 := min_le_left ..
  have hlo_b : b.center.2 - 1 / 2 ≤ vlo := le_max_right ..
  have hhi_b : vhi ≤ b.center.2 + 1 / 2 := min_le_right ..
  refine ⟨by norm_num, by norm_num, s, t, (a.center.1 + 1 / 2, ybase), by rw [hs, ht],
    ?_, ?_, ?_, ?_, ?_⟩
  · intro x ⟨hx0, hx1⟩
    rcases hD with haD | hbD
    · apply haD
      rw [(axisParallel_tiles_eq ha0).1]
      simp only [UnitSquare.verticalLine, hs, Real.cos_neg, Real.sin_neg, Real.cos_pi_div_two,
        Real.sin_pi_div_two, mul_zero, mul_neg, mul_one, add_zero, mem_prod, mem_Icc]
      exact ⟨⟨by linarith, by linarith⟩,
        ⟨by dsimp [ybase]; linarith, by dsimp [ybase]; linarith⟩⟩
    · apply hbD
      rw [(axisParallel_tiles_eq hb0).1]
      simp only [UnitSquare.verticalLine, hs, Real.cos_neg, Real.sin_neg, Real.cos_pi_div_two,
        Real.sin_pi_div_two, mul_zero, mul_neg, mul_one, add_zero, mem_prod, mem_Icc]
      exact ⟨⟨by linarith, by linarith⟩,
        ⟨by dsimp [ybase]; linarith, by dsimp [ybase]; linarith⟩⟩
  · intro x ⟨hx0, hx1⟩
    simp only [UnitSquare.coord, UnitSquare.verticalLine, hs, hca, Real.cos_neg, Real.sin_neg,
      Real.cos_pi_div_two, Real.sin_pi_div_two, mul_zero, mul_neg, mul_one, add_zero, mem_Ioo]
    exact ⟨by dsimp [ybase]; linarith, by dsimp [ybase]; linarith⟩
  · simp only [UnitSquare.coord, hs, hca, Real.cos_neg, Real.sin_neg, Real.cos_pi_div_two,
      Real.sin_pi_div_two]; linarith
  · intro x ⟨hx0, hx1⟩
    simp only [UnitSquare.coord, UnitSquare.verticalLine, hs, ht, hcb, Real.cos_neg, Real.sin_neg,
      Real.cos_pi_div_two, Real.sin_pi_div_two, mul_zero, mul_neg, mul_one, add_zero, mem_Ioo]
    exact ⟨by dsimp [ybase]; linarith, by dsimp [ybase]; linarith⟩
  · simp only [UnitSquare.coord, ht, hcb, Real.cos_neg, Real.sin_neg, Real.cos_pi_div_two,
      Real.sin_pi_div_two]; linarith

private def LongAlignedContact.symm {L : ℝ} {D : Set Point} {a b : UnitSquare}
    (H : LongAlignedContact L D a b) : LongAlignedContact L D b a := by
  let s' := H.t + 2
  let t' := H.s + 2
  have hs' : (b.turn s').angle = (a.turn H.s).angle + Real.pi := by
    have : (b.turn H.t).angle = (a.turn H.s).angle := H.parallel.symm
    simp only [UnitSquare.turn, s', Int.cast_add, Int.cast_ofNat] at this ⊢; linarith
  have ht' : (a.turn t').angle = (a.turn H.s).angle + Real.pi := by
    simp only [UnitSquare.turn, t', Int.cast_add, Int.cast_ofNat]; linarith
  let base' := (UnitSquare.mk H.base (a.turn H.s).angle).verticalLine L 0
  have hv_eq (x : ℝ) :
      (UnitSquare.mk base' (b.turn s').angle).verticalLine x 0 =
        (UnitSquare.mk H.base (a.turn H.s).angle).verticalLine (L - x) 0 := by
    ext <;>
      simp only [UnitSquare.verticalLine, base', hs', Real.cos_add_pi, Real.sin_add_pi] <;> ring
  have hc_flip (q : UnitSquare) (k : ℤ) (p : Point) :
      (q.turn (k + 2)).coord p = -((q.turn k).coord p) := by
    have he : (q.turn (k + 2)).angle = (q.turn k).angle + Real.pi := by
      simp only [UnitSquare.turn, Int.cast_add, Int.cast_ofNat]; ring
    ext <;> simp only [UnitSquare.coord, he, Real.cos_add_pi, Real.sin_add_pi, Prod.fst_neg,
      Prod.snd_neg, show (q.turn (k + 2)).center = (q.turn k).center from rfl] <;> ring
  refine ⟨H.len_pos, H.len_le, s', t', base', by rw [hs', ht'], ?_, ?_, ?_, ?_, ?_⟩
  · intro x hx; rw [hv_eq]; exact H.seg_in (L - x) ⟨by linarith [hx.2], by linarith [hx.1]⟩
  · intro x hx
    rw [hv_eq, hc_flip, Prod.fst_neg]
    have h1 := H.upper_tan (L - x) ⟨by linarith [hx.2], by linarith [hx.1]⟩
    exact ⟨by linarith [h1.2], by linarith [h1.1]⟩
  · rw [hc_flip, Prod.snd_neg]
    dsimp only [base']
    rw [(b.turn H.t).coord_in_frame]
    simp [H.parallel, H.upper_nrm]
  · intro x hx
    rw [hv_eq, hc_flip, Prod.fst_neg]
    have h1 := H.lower_tan (L - x) ⟨by linarith [hx.2], by linarith [hx.1]⟩
    exact ⟨by linarith [h1.2], by linarith [h1.1]⟩
  · rw [hc_flip, Prod.snd_neg]
    dsimp only [base']
    rw [(a.turn H.s).coord_in_frame]
    simp [H.lower_nrm]

/-- Any nonempty open box inside `disk 0 10` meets the open interior of some tile in a
finite zero-waste cover of `disk 0 10`. -/
private theorem exists_openTile_in_openBox {N : ℕ} {Q : Fin N → UnitSquare}
    (hcov : disk 0 10 ⊆ ⋃ i, (Q i).closedTile) {x0 x1 y0 y1 : ℝ}
    (hx : x0 < x1) (hy : y0 < y1) (hbox : Ioo x0 x1 ×ˢ Ioo y0 y1 ⊆ disk 0 10) :
    ∃ c : Fin N, ((Ioo x0 x1 ×ˢ Ioo y0 y1) ∩ (Q c).openTile).Nonempty := by
  let B := Ioo x0 x1 ×ˢ Ioo y0 y1
  have hB_pos : 0 < volume B := by
    dsimp only [B]
    rw [Measure.volume_eq_prod, Measure.prod_prod, Real.volume_Ioo, Real.volume_Ioo]
    exact ENNReal.mul_pos (ENNReal.ofReal_pos.mpr (sub_pos.mpr hx)).ne'
      (ENNReal.ofReal_pos.mpr (sub_pos.mpr hy)).ne'
  by_contra h
  push Not at h
  have hsub : B ⊆ ⋃ i, ((Q i).closedTile \ (Q i).openTile) := by
    intro p hp
    obtain ⟨i, hi⟩ := mem_iUnion.mp (hcov (hbox hp))
    refine mem_iUnion.mpr ⟨i, hi, fun ho => ?_⟩
    exact Set.eq_empty_iff_forall_notMem.mp (h i) p ⟨hp, ho⟩
  have hnull : volume (⋃ i, ((Q i).closedTile \ (Q i).openTile)) = 0 :=
    measure_iUnion_null fun i => by
      rw [measure_sdiff (Q i).openTile_subset_closedTile
        (Q i).isOpen_openTile.measurableSet.nullMeasurableSet (by simp)]
      simp
  exact hB_pos.ne' (measure_mono_null hsub hnull)

/-- Small positive number below `1/8`, `bound`, and all positive values of a finite list. -/
private theorem exists_pos_lt_finite {N : ℕ} (f g : Fin N → ℝ) {b : ℝ} (hb : 0 < b) :
    ∃ δ : ℝ, 0 < δ ∧ δ < 1 / 8 ∧ δ < b ∧
      (∀ c : Fin N, 0 < f c → δ < f c) ∧ (∀ c : Fin N, 0 < g c → δ < g c) := by
  classical
  let posVals : Finset ℝ :=
    ({1 / 8, b} : Finset ℝ) ∪
    (Finset.univ.image f |>.filter (0 < ·)) ∪
    (Finset.univ.image g |>.filter (0 < ·))
  have hne : posVals.Nonempty := ⟨1 / 8, by simp [posVals]⟩
  have hpos : ∀ x ∈ posVals, 0 < x := by
    intro x hx
    simp only [posVals, Finset.mem_union, Finset.mem_insert, Finset.mem_singleton,
      Finset.mem_filter] at hx
    rcases hx with ((rfl | rfl) | ⟨_, hx⟩) | ⟨_, hx⟩
    · norm_num
    · exact hb
    · exact hx
    · exact hx
  let m := posVals.inf' hne id
  have hm_pos : 0 < m := (Finset.lt_inf'_iff hne).mpr hpos
  refine ⟨m / 2, half_pos hm_pos, ?_, ?_, ?_, ?_⟩
  · have : m ≤ 1 / 8 := Finset.inf'_le id (by simp [posVals])
    linarith
  · have : m ≤ b := Finset.inf'_le id (by simp [posVals])
    linarith
  · intro c hc
    have : m ≤ f c := Finset.inf'_le id (by
      simp only [posVals, Finset.mem_union, Finset.mem_filter, Finset.mem_image, Finset.mem_univ,
        true_and]
      exact Or.inl (Or.inr ⟨⟨c, rfl⟩, hc⟩))
    linarith
  · intro c hc
    have : m ≤ g c := Finset.inf'_le id (by
      simp only [posVals, Finset.mem_union, Finset.mem_filter, Finset.mem_image, Finset.mem_univ,
        true_and]
      exact Or.inr ⟨⟨c, rfl⟩, hc⟩)
    linarith

/-- Pointwise disk-radius helper: a tile meeting `disk 0 7` lies in `disk 0 9`. -/
private theorem closedTile_subset_disk10_of_meet_disk7 {q : UnitSquare}
    (h : (disk 0 7 ∩ q.closedTile).Nonempty) :
    q.closedTile ⊆ disk 0 9 := by
  obtain ⟨x, hx7, hxq⟩ := h
  intro y hyq
  have hd1 := q.closedTile_subset_disk hxq
  have hd2 : dist (Complex.measurableEquivRealProd.symm y)
      (Complex.measurableEquivRealProd.symm q.center) < 1 := q.closedTile_subset_disk hyq
  change dist (Complex.measurableEquivRealProd.symm y)
    (Complex.measurableEquivRealProd.symm 0) < 9
  have htri : dist (Complex.measurableEquivRealProd.symm y)
        (Complex.measurableEquivRealProd.symm 0) ≤
      dist (Complex.measurableEquivRealProd.symm y)
        (Complex.measurableEquivRealProd.symm q.center) +
      (dist (Complex.measurableEquivRealProd.symm q.center)
        (Complex.measurableEquivRealProd.symm x) +
       dist (Complex.measurableEquivRealProd.symm x)
        (Complex.measurableEquivRealProd.symm 0)) :=
    (dist_triangle _ _ _).trans (add_le_add_right (dist_triangle _ _ _) _)
  have hd1' : dist (Complex.measurableEquivRealProd.symm q.center)
      (Complex.measurableEquivRealProd.symm x) < 1 := by rwa [dist_comm]
  linarith [hd1', hd2, show dist (Complex.measurableEquivRealProd.symm x)
      (Complex.measurableEquivRealProd.symm 0) < 7 from hx7]

private theorem mem_disk10_of_near_disk9 {p q : Point} (hp : p ∈ disk 0 9)
    (hx : |q.1 - p.1| < 1 / 2) (hy : |q.2 - p.2| < 1 / 2) : q ∈ disk 0 10 := by
  change dist (Complex.measurableEquivRealProd.symm q) (Complex.measurableEquivRealProd.symm 0) < 10
  have hd : dist (Complex.measurableEquivRealProd.symm q)
      (Complex.measurableEquivRealProd.symm p) < 1 := by
    rw [dist_eq_norm, ← sq_lt_sq₀ (norm_nonneg _) zero_le_one, Complex.sq_norm]
    change (q.1 - p.1) * (q.1 - p.1) + (q.2 - p.2) * (q.2 - p.2) < 1 ^ 2
    have hx' := abs_lt.mp hx
    have hy' := abs_lt.mp hy
    nlinarith
  have htri := dist_triangle (Complex.measurableEquivRealProd.symm q)
    (Complex.measurableEquivRealProd.symm p) (Complex.measurableEquivRealProd.symm 0)
  linarith [show dist (Complex.measurableEquivRealProd.symm p)
    (Complex.measurableEquivRealProd.symm 0) < 9 from hp]

/-- Two disjoint axis-parallel unit squares have centers separated by at least `1` in
`x` or in `y`. -/
private theorem axisParallel_disjoint_coords {a b : UnitSquare}
    (ha0 : orientation a.angle = 0) (hb0 : orientation b.angle = 0)
    (hd : Disjoint a.openTile b.openTile) :
    1 ≤ |b.center.1 - a.center.1| ∨ 1 ≤ |b.center.2 - a.center.2| := by
  by_contra h
  push Not at h
  have hx' := abs_lt.mp h.1
  have hy' := abs_lt.mp h.2
  have hma : ((a.center.1 + b.center.1) / 2, (a.center.2 + b.center.2) / 2) ∈ a.openTile := by
    rw [(axisParallel_tiles_eq ha0).2]
    exact ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩
  have hmb : ((a.center.1 + b.center.1) / 2, (a.center.2 + b.center.2) / 2) ∈ b.openTile := by
    rw [(axisParallel_tiles_eq hb0).2]
    exact ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩
  exact disjoint_left.mp hd hma hmb

/-- **1-step detour lemma:** In an axis-parallel zero-waste cover of `disk 0 10`, any two tiles
sharing a segment in `disk 0 7` are joined in 1 or 2 steps by `L = 1/3` aligned contacts. -/
private theorem axisParallel_detour_longAligned {N : ℕ} {Q : Fin N → UnitSquare}
    (hd : Pairwise fun a b => Disjoint (Q a).openTile (Q b).openTile)
    (hcov : disk 0 10 ⊆ ⋃ i, (Q i).closedTile)
    (hax : ∀ i : Fin N, (disk 0 10 ∩ (Q i).openTile).Nonempty → orientation (Q i).angle = 0)
    {i k : Fin N} (hik : i ≠ k) (hseg : SharesSegment (disk 0 7) (Q i) (Q k)) :
    Relation.ReflTransGen
      (fun u v => u ≠ v ∧ Nonempty (LongAlignedContact (1 / 3) (disk 0 10) (Q u) (Q v)))
      i k := by
  let Step := fun u v : Fin N =>
    u ≠ v ∧ Nonempty (LongAlignedContact (1 / 3) (disk 0 10) (Q u) (Q v))
  have hstep_symm {u v : Fin N} (h : Step u v) : Step v u :=
    ⟨h.1.symm, ⟨h.2.some.symm⟩⟩
  have hchain_symm {u v : Fin N} (h : Relation.ReflTransGen Step u v) :
      Relation.ReflTransGen Step v u := by
    induction h with
    | refl => exact .refl
    | tail _ hstep ih => exact Relation.ReflTransGen.head (hstep_symm hstep) ih
  obtain ⟨p₁, p₂, hpne, hpseg⟩ := hseg
  have hp1 := hpseg (left_mem_segment ℝ p₁ p₂)
  have hp2 := hpseg (right_mem_segment ℝ p₁ p₂)
  have hi9 : (Q i).closedTile ⊆ disk 0 9 :=
    closedTile_subset_disk10_of_meet_disk7 ⟨p₁, hp1.1, hp1.2.1⟩
  have hk9 : (Q k).closedTile ⊆ disk 0 9 :=
    closedTile_subset_disk10_of_meet_disk7 ⟨p₁, hp1.1, hp1.2.2⟩
  have hi10 : (Q i).closedTile ⊆ disk 0 10 := hi9.trans (disk_mono 0 (by norm_num))
  have hk10 : (Q k).closedTile ⊆ disk 0 10 := hk9.trans (disk_mono 0 (by norm_num))
  have hi0 : orientation (Q i).angle = 0 :=
    hax i ⟨(Q i).center, hi10 ((Q i).openTile_subset_closedTile (Q i).center_mem_openTile),
      (Q i).center_mem_openTile⟩
  have hk0 : orientation (Q k).angle = 0 :=
    hax k ⟨(Q k).center, hk10 ((Q k).openTile_subset_closedTile (Q k).center_mem_openTile),
      (Q k).center_mem_openTile⟩
  have hrel :
      ((Q k).center.2 = (Q i).center.2 + 1 ∧ |(Q k).center.1 - (Q i).center.1| < 1) ∨
      ((Q i).center.2 = (Q k).center.2 + 1 ∧ |(Q i).center.1 - (Q k).center.1| < 1) ∨
      ((Q k).center.1 = (Q i).center.1 + 1 ∧ |(Q k).center.2 - (Q i).center.2| < 1) ∨
      ((Q i).center.1 = (Q k).center.1 + 1 ∧ |(Q i).center.2 - (Q k).center.2| < 1) := by
    have hcl_i := (axisParallel_tiles_eq hi0).1
    have hcl_k := (axisParallel_tiles_eq hk0).1
    have h1i := hp1.2.1; rw [hcl_i] at h1i
    have h1k := hp1.2.2; rw [hcl_k] at h1k
    have h2i := hp2.2.1; rw [hcl_i] at h2i
    have h2k := hp2.2.2; rw [hcl_k] at h2k
    have hdisj := axisParallel_disjoint_coords hi0 hk0 (hd hik)
    have hle_x : |(Q k).center.1 - (Q i).center.1| ≤ 1 :=
      abs_le.mpr ⟨by linarith [h1i.1.1, h1k.1.2], by linarith [h1i.1.2, h1k.1.1]⟩
    have hle_y : |(Q k).center.2 - (Q i).center.2| ≤ 1 :=
      abs_le.mpr ⟨by linarith [h1i.2.1, h1k.2.2], by linarith [h1i.2.2, h1k.2.1]⟩
    have hnot_both : ¬ (|(Q k).center.1 - (Q i).center.1| = 1 ∧
        |(Q k).center.2 - (Q i).center.2| = 1) := by
      rintro ⟨hx1, hy1⟩
      apply hpne
      have hx_eq : p₁.1 = p₂.1 := by
        rcases eq_or_eq_neg_of_abs_eq hx1 with h | h <;>
          linarith [h1i.1.1, h1i.1.2, h1k.1.1, h1k.1.2, h2i.1.1, h2i.1.2, h2k.1.1, h2k.1.2]
      have hy_eq : p₁.2 = p₂.2 := by
        rcases eq_or_eq_neg_of_abs_eq hy1 with h | h <;>
          linarith [h1i.2.1, h1i.2.2, h1k.2.1, h1k.2.2, h2i.2.1, h2i.2.2, h2k.2.1, h2k.2.2]
      exact Prod.ext hx_eq hy_eq
    rcases hdisj with hdx | hdy
    · have hx1 : |(Q k).center.1 - (Q i).center.1| = 1 := le_antisymm hle_x hdx
      have hylt : |(Q k).center.2 - (Q i).center.2| < 1 :=
        lt_of_le_of_ne hle_y fun hy1 => hnot_both ⟨hx1, hy1⟩
      rcases eq_or_eq_neg_of_abs_eq hx1 with h | h
      · exact Or.inr (Or.inr (Or.inl ⟨by linarith, hylt⟩))
      · exact Or.inr (Or.inr (Or.inr ⟨by linarith, by rwa [abs_sub_comm]⟩))
    · have hy1 : |(Q k).center.2 - (Q i).center.2| = 1 := le_antisymm hle_y hdy
      have hxlt : |(Q k).center.1 - (Q i).center.1| < 1 :=
        lt_of_le_of_ne hle_x fun hx1 => hnot_both ⟨hx1, hy1⟩
      rcases eq_or_eq_neg_of_abs_eq hy1 with h | h
      · exact Or.inl ⟨by linarith, hxlt⟩
      · exact Or.inr (Or.inl ⟨by linarith, by rwa [abs_sub_comm]⟩)
  -- Helper for `y_b = y_a + 1, |x_b - x_a| < 1`.
  have hhoriz : ∀ (a b : Fin N), a ≠ b →
      orientation (Q a).angle = 0 → orientation (Q b).angle = 0 →
      (Q a).closedTile ⊆ disk 0 9 → (Q b).closedTile ⊆ disk 0 9 →
      (Q b).center.2 = (Q a).center.2 + 1 → |(Q b).center.1 - (Q a).center.1| < 1 →
      Relation.ReflTransGen Step a b := by
    intro a b hab ha0 hb0 ha9 hb9 hy hx
    have ha10 : (Q a).closedTile ⊆ disk 0 10 := ha9.trans (disk_mono 0 (by norm_num))
    have hb10 : (Q b).closedTile ⊆ disk 0 10 := hb9.trans (disk_mono 0 (by norm_num))
    by_cases hle : |(Q b).center.1 - (Q a).center.1| ≤ 1 / 2
    · exact Relation.ReflTransGen.single
        ⟨hab, ⟨axisParallel_longAligned_horiz ha0 hb0 hy hle (Or.inl ha10)⟩⟩
    · push Not at hle
      rcases lt_abs.mp hle with hpos | hneg
      · -- `1/2 < x_b - x_a < 1`: detour tile `c` sits directly left of `b` and above `a`.
        obtain ⟨δ, hδ0, hδ8, hδb, hfg1, hfg2⟩ := exists_pos_lt_finite
          (fun c : Fin N => ((Q c).center.2 - 1 / 2) - ((Q a).center.2 + 1 / 2))
          (fun c : Fin N => ((Q b).center.1 - 1 / 2) - ((Q c).center.1 + 1 / 2))
          (show 0 < (Q b).center.1 - (Q a).center.1 by linarith)
        have hcorner_a : ((Q b).center.1 - 1 / 2, (Q a).center.2 + 1 / 2) ∈ disk 0 9 := by
          apply ha9; rw [(axisParallel_tiles_eq ha0).1]
          exact ⟨⟨by linarith [(abs_lt.mp hx).1], by linarith [(abs_lt.mp hx).2]⟩,
            ⟨by linarith, le_rfl⟩⟩
        have hbox : Ioo ((Q b).center.1 - 1 / 2 - δ) ((Q b).center.1 - 1 / 2) ×ˢ
            Ioo ((Q a).center.2 + 1 / 2) ((Q a).center.2 + 1 / 2 + δ) ⊆ disk 0 10 := by
          intro p ⟨⟨hx1, hx2⟩, ⟨hy1, hy2⟩⟩
          exact mem_disk10_of_near_disk9 hcorner_a
            (abs_lt.mpr ⟨by linarith, by linarith⟩) (abs_lt.mpr ⟨by linarith, by linarith⟩)
        obtain ⟨c, ⟨p, ⟨⟨hpx1, hpx2⟩, ⟨hpy1, hpy2⟩⟩, hpc⟩⟩ :=
          exists_openTile_in_openBox hcov (by linarith) (by linarith) hbox
        have hc0 : orientation (Q c).angle = 0 :=
          hax c ⟨p, hbox ⟨⟨hpx1, hpx2⟩, ⟨hpy1, hpy2⟩⟩, hpc⟩
        rw [(axisParallel_tiles_eq hc0).2] at hpc
        have hca : c ≠ a := by intro h; subst h; linarith [hpc.2.2, hpy1]
        have hcb : c ≠ b := by intro h; subst h; linarith [hpc.1.1, hpx2]
        have hx_ac_lt : |(Q c).center.1 - (Q a).center.1| < 1 :=
          abs_lt.mpr ⟨by linarith [hpc.1.2, hpx1, (abs_lt.mp hx).1],
            by linarith [hpc.1.1, hpx2, (abs_lt.mp hx).2]⟩
        have hyc_ge : (Q a).center.2 + 1 ≤ (Q c).center.2 := by
          have hd1 := (axisParallel_disjoint_coords ha0 hc0 (hd hca.symm)).resolve_left
            (not_le.mpr hx_ac_lt)
          rcases le_abs.mp hd1 with h1 | h2
          · linarith
          · linarith [hpc.2.2, hpy1]
        have hyc_eq : (Q c).center.2 = (Q a).center.2 + 1 := by
          by_contra hne
          have hpos' : 0 < ((Q c).center.2 - 1 / 2) - ((Q a).center.2 + 1 / 2) :=
            by linarith [lt_of_le_of_ne hyc_ge (Ne.symm hne)]
          linarith [hfg1 c hpos', hpc.2.1, hpy2]
        have hxc_le : (Q c).center.1 + 1 ≤ (Q b).center.1 := by
          have hd1 := (axisParallel_disjoint_coords hc0 hb0 (hd hcb)).resolve_right
            (by rw [hy, hyc_eq, sub_self, abs_zero]; norm_num)
          rcases le_abs.mp hd1 with h1 | h2
          · linarith
          · linarith [hpc.1.1, hpx2]
        have hxc_eq : (Q b).center.1 = (Q c).center.1 + 1 := by
          by_contra hne
          have hpos' : 0 < ((Q b).center.1 - 1 / 2) - ((Q c).center.1 + 1 / 2) :=
            by linarith [lt_of_le_of_ne hxc_le (Ne.symm hne)]
          linarith [hfg2 c hpos', hpc.1.2, hpx1]
        have hstep1 : Step a c :=
          ⟨hca.symm, ⟨axisParallel_longAligned_horiz ha0 hc0 hyc_eq
            (abs_le.mpr ⟨by linarith, by linarith [(abs_lt.mp hx).2]⟩) (Or.inl ha10)⟩⟩
        have hstep2 : Step c b :=
          ⟨hcb, ⟨axisParallel_longAligned_vert hc0 hb0 hxc_eq
            (by rw [hy, hyc_eq, sub_self, abs_zero]; norm_num) (Or.inr hb10)⟩⟩
        exact (Relation.ReflTransGen.single hstep1).tail hstep2
      · -- `-1 < x_b - x_a < -1/2`: detour tile `c` sits directly right of `b` and above `a`.
        obtain ⟨δ, hδ0, hδ8, hδb, hfg1, hfg2⟩ := exists_pos_lt_finite
          (fun c : Fin N => ((Q c).center.2 - 1 / 2) - ((Q a).center.2 + 1 / 2))
          (fun c : Fin N => ((Q c).center.1 - 1 / 2) - ((Q b).center.1 + 1 / 2))
          (show 0 < (Q a).center.1 - (Q b).center.1 by linarith)
        have hcorner_a : ((Q b).center.1 + 1 / 2, (Q a).center.2 + 1 / 2) ∈ disk 0 9 := by
          apply ha9; rw [(axisParallel_tiles_eq ha0).1]
          exact ⟨⟨by linarith [(abs_lt.mp hx).1], by linarith [(abs_lt.mp hx).2]⟩,
            ⟨by linarith, le_rfl⟩⟩
        have hbox : Ioo ((Q b).center.1 + 1 / 2) ((Q b).center.1 + 1 / 2 + δ) ×ˢ
            Ioo ((Q a).center.2 + 1 / 2) ((Q a).center.2 + 1 / 2 + δ) ⊆ disk 0 10 := by
          intro p ⟨⟨hx1, hx2⟩, ⟨hy1, hy2⟩⟩
          exact mem_disk10_of_near_disk9 hcorner_a
            (abs_lt.mpr ⟨by linarith, by linarith⟩) (abs_lt.mpr ⟨by linarith, by linarith⟩)
        obtain ⟨c, ⟨p, ⟨⟨hpx1, hpx2⟩, ⟨hpy1, hpy2⟩⟩, hpc⟩⟩ :=
          exists_openTile_in_openBox hcov (by linarith) (by linarith) hbox
        have hc0 : orientation (Q c).angle = 0 :=
          hax c ⟨p, hbox ⟨⟨hpx1, hpx2⟩, ⟨hpy1, hpy2⟩⟩, hpc⟩
        rw [(axisParallel_tiles_eq hc0).2] at hpc
        have hca : c ≠ a := by intro h; subst h; linarith [hpc.2.2, hpy1]
        have hcb : c ≠ b := by intro h; subst h; linarith [hpc.1.2, hpx1]
        have hx_ac_lt : |(Q c).center.1 - (Q a).center.1| < 1 :=
          abs_lt.mpr ⟨by linarith [hpc.1.2, hpx1, (abs_lt.mp hx).1],
            by linarith [hpc.1.1, hpx2, (abs_lt.mp hx).2]⟩
        have hyc_ge : (Q a).center.2 + 1 ≤ (Q c).center.2 := by
          have hd1 := (axisParallel_disjoint_coords ha0 hc0 (hd hca.symm)).resolve_left
            (not_le.mpr hx_ac_lt)
          rcases le_abs.mp hd1 with h1 | h2
          · linarith
          · linarith [hpc.2.2, hpy1]
        have hyc_eq : (Q c).center.2 = (Q a).center.2 + 1 := by
          by_contra hne
          have hpos' : 0 < ((Q c).center.2 - 1 / 2) - ((Q a).center.2 + 1 / 2) :=
            by linarith [lt_of_le_of_ne hyc_ge (Ne.symm hne)]
          linarith [hfg1 c hpos', hpc.2.1, hpy2]
        have hxc_ge : (Q b).center.1 + 1 ≤ (Q c).center.1 := by
          have hd1 := (axisParallel_disjoint_coords hb0 hc0 (hd hcb.symm)).resolve_right
            (by rw [hy, hyc_eq, sub_self, abs_zero]; norm_num)
          rcases le_abs.mp hd1 with h1 | h2
          · linarith
          · linarith [hpc.1.2, hpx1]
        have hxc_eq : (Q c).center.1 = (Q b).center.1 + 1 := by
          by_contra hne
          have hpos' : 0 < ((Q c).center.1 - 1 / 2) - ((Q b).center.1 + 1 / 2) :=
            by linarith [lt_of_le_of_ne hxc_ge (Ne.symm hne)]
          linarith [hfg2 c hpos', hpc.1.1, hpx2]
        have hstep1 : Step a c :=
          ⟨hca.symm, ⟨axisParallel_longAligned_horiz ha0 hc0 hyc_eq
            (abs_le.mpr ⟨by linarith [(abs_lt.mp hx).1], by linarith⟩) (Or.inl ha10)⟩⟩
        have hstep2 : Step c b :=
          hstep_symm ⟨hcb.symm, ⟨axisParallel_longAligned_vert hb0 hc0 hxc_eq
            (by rw [hy, hyc_eq, sub_self, abs_zero]; norm_num) (Or.inl hb10)⟩⟩
        exact (Relation.ReflTransGen.single hstep1).tail hstep2
  -- Helper for `x_b = x_a + 1, |y_b - y_a| < 1`.
  have hvert : ∀ (a b : Fin N), a ≠ b →
      orientation (Q a).angle = 0 → orientation (Q b).angle = 0 →
      (Q a).closedTile ⊆ disk 0 9 → (Q b).closedTile ⊆ disk 0 9 →
      (Q b).center.1 = (Q a).center.1 + 1 → |(Q b).center.2 - (Q a).center.2| < 1 →
      Relation.ReflTransGen Step a b := by
    intro a b hab ha0 hb0 ha9 hb9 hx hy
    have ha10 : (Q a).closedTile ⊆ disk 0 10 := ha9.trans (disk_mono 0 (by norm_num))
    have hb10 : (Q b).closedTile ⊆ disk 0 10 := hb9.trans (disk_mono 0 (by norm_num))
    by_cases hle : |(Q b).center.2 - (Q a).center.2| ≤ 1 / 2
    · exact Relation.ReflTransGen.single
        ⟨hab, ⟨axisParallel_longAligned_vert ha0 hb0 hx hle (Or.inl ha10)⟩⟩
    · push Not at hle
      rcases lt_abs.mp hle with hpos | hneg
      · -- `1/2 < y_b - y_a < 1`: detour tile `c` sits directly below `b` and right of `a`.
        obtain ⟨δ, hδ0, hδ8, hδb, hfg1, hfg2⟩ := exists_pos_lt_finite
          (fun c : Fin N => ((Q c).center.1 - 1 / 2) - ((Q a).center.1 + 1 / 2))
          (fun c : Fin N => ((Q b).center.2 - 1 / 2) - ((Q c).center.2 + 1 / 2))
          (show 0 < (Q b).center.2 - (Q a).center.2 by linarith)
        have hcorner_a : ((Q a).center.1 + 1 / 2, (Q b).center.2 - 1 / 2) ∈ disk 0 9 := by
          apply ha9; rw [(axisParallel_tiles_eq ha0).1]
          exact ⟨⟨by linarith, le_rfl⟩,
            ⟨by linarith [(abs_lt.mp hy).1], by linarith [(abs_lt.mp hy).2]⟩⟩
        have hbox : Ioo ((Q a).center.1 + 1 / 2) ((Q a).center.1 + 1 / 2 + δ) ×ˢ
            Ioo ((Q b).center.2 - 1 / 2 - δ) ((Q b).center.2 - 1 / 2) ⊆ disk 0 10 := by
          intro p ⟨⟨hx1, hx2⟩, ⟨hy1, hy2⟩⟩
          exact mem_disk10_of_near_disk9 hcorner_a
            (abs_lt.mpr ⟨by linarith, by linarith⟩) (abs_lt.mpr ⟨by linarith, by linarith⟩)
        obtain ⟨c, ⟨p, ⟨⟨hpx1, hpx2⟩, ⟨hpy1, hpy2⟩⟩, hpc⟩⟩ :=
          exists_openTile_in_openBox hcov (by linarith) (by linarith) hbox
        have hc0 : orientation (Q c).angle = 0 :=
          hax c ⟨p, hbox ⟨⟨hpx1, hpx2⟩, ⟨hpy1, hpy2⟩⟩, hpc⟩
        rw [(axisParallel_tiles_eq hc0).2] at hpc
        have hca : c ≠ a := by intro h; subst h; linarith [hpc.1.2, hpx1]
        have hcb : c ≠ b := by intro h; subst h; linarith [hpc.2.1, hpy2]
        have hy_ac_lt : |(Q c).center.2 - (Q a).center.2| < 1 :=
          abs_lt.mpr ⟨by linarith [hpc.2.2, hpy1, (abs_lt.mp hy).1],
            by linarith [hpc.2.1, hpy2, (abs_lt.mp hy).2]⟩
        have hxc_ge : (Q a).center.1 + 1 ≤ (Q c).center.1 := by
          have hd1 := (axisParallel_disjoint_coords ha0 hc0 (hd hca.symm)).resolve_right
            (not_le.mpr hy_ac_lt)
          rcases le_abs.mp hd1 with h1 | h2
          · linarith
          · linarith [hpc.1.2, hpx1]
        have hxc_eq : (Q c).center.1 = (Q a).center.1 + 1 := by
          by_contra hne
          have hpos' : 0 < ((Q c).center.1 - 1 / 2) - ((Q a).center.1 + 1 / 2) :=
            by linarith [lt_of_le_of_ne hxc_ge (Ne.symm hne)]
          linarith [hfg1 c hpos', hpc.1.1, hpx2]
        have hyc_le : (Q c).center.2 + 1 ≤ (Q b).center.2 := by
          have hd1 := (axisParallel_disjoint_coords hc0 hb0 (hd hcb)).resolve_left
            (by rw [hx, hxc_eq, sub_self, abs_zero]; norm_num)
          rcases le_abs.mp hd1 with h1 | h2
          · linarith
          · linarith [hpc.2.1, hpy2]
        have hyc_eq : (Q b).center.2 = (Q c).center.2 + 1 := by
          by_contra hne
          have hpos' : 0 < ((Q b).center.2 - 1 / 2) - ((Q c).center.2 + 1 / 2) :=
            by linarith [lt_of_le_of_ne hyc_le (Ne.symm hne)]
          linarith [hfg2 c hpos', hpc.2.2, hpy1]
        have hstep1 : Step a c :=
          ⟨hca.symm, ⟨axisParallel_longAligned_vert ha0 hc0 hxc_eq
            (abs_le.mpr ⟨by linarith, by linarith [(abs_lt.mp hy).2]⟩) (Or.inl ha10)⟩⟩
        have hstep2 : Step c b :=
          ⟨hcb, ⟨axisParallel_longAligned_horiz hc0 hb0 hyc_eq
            (by rw [hx, hxc_eq, sub_self, abs_zero]; norm_num) (Or.inr hb10)⟩⟩
        exact (Relation.ReflTransGen.single hstep1).tail hstep2
      · -- `-1 < y_b - y_a < -1/2`: detour tile `c` sits directly above `b` and right of `a`.
        obtain ⟨δ, hδ0, hδ8, hδb, hfg1, hfg2⟩ := exists_pos_lt_finite
          (fun c : Fin N => ((Q c).center.1 - 1 / 2) - ((Q a).center.1 + 1 / 2))
          (fun c : Fin N => ((Q c).center.2 - 1 / 2) - ((Q b).center.2 + 1 / 2))
          (show 0 < (Q a).center.2 - (Q b).center.2 by linarith)
        have hcorner_a : ((Q a).center.1 + 1 / 2, (Q b).center.2 + 1 / 2) ∈ disk 0 9 := by
          apply ha9; rw [(axisParallel_tiles_eq ha0).1]
          exact ⟨⟨by linarith, le_rfl⟩,
            ⟨by linarith [(abs_lt.mp hy).1], by linarith [(abs_lt.mp hy).2]⟩⟩
        have hbox : Ioo ((Q a).center.1 + 1 / 2) ((Q a).center.1 + 1 / 2 + δ) ×ˢ
            Ioo ((Q b).center.2 + 1 / 2) ((Q b).center.2 + 1 / 2 + δ) ⊆ disk 0 10 := by
          intro p ⟨⟨hx1, hx2⟩, ⟨hy1, hy2⟩⟩
          exact mem_disk10_of_near_disk9 hcorner_a
            (abs_lt.mpr ⟨by linarith, by linarith⟩) (abs_lt.mpr ⟨by linarith, by linarith⟩)
        obtain ⟨c, ⟨p, ⟨⟨hpx1, hpx2⟩, ⟨hpy1, hpy2⟩⟩, hpc⟩⟩ :=
          exists_openTile_in_openBox hcov (by linarith) (by linarith) hbox
        have hc0 : orientation (Q c).angle = 0 :=
          hax c ⟨p, hbox ⟨⟨hpx1, hpx2⟩, ⟨hpy1, hpy2⟩⟩, hpc⟩
        rw [(axisParallel_tiles_eq hc0).2] at hpc
        have hca : c ≠ a := by intro h; subst h; linarith [hpc.1.2, hpx1]
        have hcb : c ≠ b := by intro h; subst h; linarith [hpc.2.2, hpy1]
        have hy_ac_lt : |(Q c).center.2 - (Q a).center.2| < 1 :=
          abs_lt.mpr ⟨by linarith [hpc.2.2, hpy1, (abs_lt.mp hy).1],
            by linarith [hpc.2.1, hpy2, (abs_lt.mp hy).2]⟩
        have hxc_ge : (Q a).center.1 + 1 ≤ (Q c).center.1 := by
          have hd1 := (axisParallel_disjoint_coords ha0 hc0 (hd hca.symm)).resolve_right
            (not_le.mpr hy_ac_lt)
          rcases le_abs.mp hd1 with h1 | h2
          · linarith
          · linarith [hpc.1.2, hpx1]
        have hxc_eq : (Q c).center.1 = (Q a).center.1 + 1 := by
          by_contra hne
          have hpos' : 0 < ((Q c).center.1 - 1 / 2) - ((Q a).center.1 + 1 / 2) :=
            by linarith [lt_of_le_of_ne hxc_ge (Ne.symm hne)]
          linarith [hfg1 c hpos', hpc.1.1, hpx2]
        have hyc_ge : (Q b).center.2 + 1 ≤ (Q c).center.2 := by
          have hd1 := (axisParallel_disjoint_coords hb0 hc0 (hd hcb.symm)).resolve_left
            (by rw [hx, hxc_eq, sub_self, abs_zero]; norm_num)
          rcases le_abs.mp hd1 with h1 | h2
          · linarith
          · linarith [hpc.2.2, hpy1]
        have hyc_eq : (Q c).center.2 = (Q b).center.2 + 1 := by
          by_contra hne
          have hpos' : 0 < ((Q c).center.2 - 1 / 2) - ((Q b).center.2 + 1 / 2) :=
            by linarith [lt_of_le_of_ne hyc_ge (Ne.symm hne)]
          linarith [hfg2 c hpos', hpc.2.1, hpy2]
        have hstep1 : Step a c :=
          ⟨hca.symm, ⟨axisParallel_longAligned_vert ha0 hc0 hxc_eq
            (abs_le.mpr ⟨by linarith [(abs_lt.mp hy).1], by linarith⟩) (Or.inl ha10)⟩⟩
        have hstep2 : Step c b :=
          hstep_symm ⟨hcb.symm, ⟨axisParallel_longAligned_horiz hb0 hc0 hyc_eq
            (by rw [hx, hxc_eq, sub_self, abs_zero]; norm_num) (Or.inl hb10)⟩⟩
        exact (Relation.ReflTransGen.single hstep1).tail hstep2
  rcases hrel with ⟨hy, hx⟩ | ⟨hy, hx⟩ | ⟨hx, hy⟩ | ⟨hx, hy⟩
  · exact hhoriz i k hik hi0 hk0 hi9 hk9 hy hx
  · exact hchain_symm (hhoriz k i hik.symm hk0 hi0 hk9 hi9 hy hx)
  · exact hvert i k hik hi0 hk0 hi9 hk9 hx hy
  · exact hchain_symm (hvert k i hik.symm hk0 hi0 hk9 hi9 hx hy)

/-! ## Section 3: Lemma 3.1 (Slit-immune local orientation stability) -/

private theorem center_in_five_slit {q : UnitSquare} {p : Point}
    (h : (disk p 4 ∩ q.closedTile).Nonempty) : q.center ∈ disk p 5 := by
  obtain ⟨x, hx, hxq⟩ := h
  simpa only [show (4 : ℝ) + 1 = 5 by norm_num] using
    mem_disk_comm.mp (q.disk_subset_center_disk hxq 4 (mem_disk_comm.mp hx))

private theorem eventually_centers_inside_seven {ι : ℕ → Type*}
    {tile : ∀ j, ι j → UnitSquare} (L : DiskPackingLimit tile 0 10) (a : Fin L.count) :
    ∀ᶠ j in atTop, (tile (L.subseq j) (L.label j a)).center ∈ disk 0 5 →
      (L.limitTile a).center ∈ disk 0 7 := by
  by_cases hi : (L.limitTile a).center ∈ disk 0 7
  · exact Eventually.of_forall fun _ _ => hi
  let c := Complex.equivRealProdCLM.symm
  have hdist : Tendsto (fun j => dist (c (tile (L.subseq j) (L.label j a)).center) (c 0)) atTop
      (𝓝 (dist (c (L.limitTile a).center) (c 0))) :=
    (c.continuous.continuousAt.tendsto.comp (L.converges a).fst_nhds).dist tendsto_const_nhds
  have hgt : 5 < dist (c (L.limitTile a).center) (c 0) :=
    lt_of_lt_of_le (by norm_num : (5 : ℝ) < 7) (not_lt.mp hi)
  filter_upwards [hdist.eventually (lt_mem_nhds hgt)] with j hj hx
  exact (hj.not_gt hx).elim

/-- One convergent sequence with `ε_j → 0` has a finite linear constant for `slitInclination`
against the non-slit local waste. -/
private theorem DiskPackingLimit.eventually_linear_slit {ι : ℕ → Type*}
    {tile : ∀ j, ι j → UnitSquare} (L : DiskPackingLimit tile 0 10)
    (hd : ∀ j, Pairwise fun i k => Disjoint (tile j i).openTile (tile j k).openTile)
    {eps : ℕ → ℝ} (heps0 : ∀ j, 0 ≤ eps j) (heps_zero : Tendsto eps atTop (𝓝 0))
    (shift : ℕ → Point) :
    ∃ K : ℝ, ∀ᶠ j in atTop, ∀ a b : Fin L.count,
      (tile (L.subseq j) (L.label j a)).center ∈ disk 0 5 →
      (tile (L.subseq j) (L.label j b)).center ∈ disk 0 5 →
      |slitInclination (eps (L.subseq j)) (tile (L.subseq j) (L.label j a)) -
       slitInclination (eps (L.subseq j)) (tile (L.subseq j) (L.label j b))| ≤
        K * (localWaste ((⋃ i, (tile (L.subseq j) i).closedTile)ᶜ \
              shiftedSlitSet (eps (L.subseq j)) (shift (L.subseq j))) 10 0).toReal := by
  classical
  let q (j : ℕ) (a : Fin L.count) := tile (L.subseq j) (L.label j a)
  let εs (j : ℕ) := eps (L.subseq j)
  let sh (j : ℕ) := shift (L.subseq j)
  let W (j : ℕ) : Set Point := disk 0 10 \ ⋃ a, (q j a).closedTile
  let wout (j : ℕ) : ℝ :=
    (localWaste ((⋃ i, (tile (L.subseq j) i).closedTile)ᶜ \
      shiftedSlitSet (εs j) (sh j)) 10 0).toReal
  have hW_eq (j : ℕ) : W j = disk 0 10 ∩ (⋃ i, (tile (L.subseq j) i).closedTile)ᶜ :=
    L.uncovered_eq j
  have hW_sdiff (j : ℕ) : volume.real (W j \ shiftedSlitSet (εs j) (sh j)) = wout j := by
    rw [measureReal_def, hW_eq j]
    unfold wout localWaste
    congr 2
    ext x; simp [Set.mem_sdiff, and_assoc]
  have hW_fin (j : ℕ) : volume (W j) ≠ ⊤ := by
    rw [hW_eq j]; exact localWaste_ne_top _ _ _
  have heps_sub : Tendsto εs atTop (𝓝 0) := heps_zero.comp L.increasing.tendsto_atTop
  have hdisj_lim : Pairwise fun a b : Fin L.count =>
      Disjoint (L.limitTile a).openTile (L.limitTile b).openTile :=
    disjoint_openTile_of_tendsto L.converges
      (fun j _ _ hne => hd (L.subseq j) ((L.label j).injective.ne hne))
  -- All limiting tiles whose open interiors meet `disk 0 10` share the same orientation.
  have hsame_orient_aux : ∀ {x y : Fin L.count},
      Relation.ReflTransGen
        (fun u v => SharesSegment (disk 0 10) (L.limitTile u) (L.limitTile v)) x y →
      orientation (L.limitTile x).angle = orientation (L.limitTile y).angle := by
    intro x y hch
    induction hch with
    | refl => rfl
    | @tail u v _ hseg ih =>
      rcases eq_or_ne u v with rfl | huv
      · exact ih
      · exact ih.trans (hseg.orientation_eq (hdisj_lim huv))
  have hsame_orient : ∀ a b : Fin L.count,
      (disk 0 10 ∩ (L.limitTile a).openTile).Nonempty →
      (disk 0 10 ∩ (L.limitTile b).openTile).Nonempty →
      orientation (L.limitTile a).angle = orientation (L.limitTile b).angle :=
    fun a b ha hb =>
      hsame_orient_aux (contact_chain_of_disk_cover L.limitTile 0 (by norm_num) L.covers ha hb)
  -- Single-step bound for any `LongAlignedContact` of length `L0 ∈ (0, 1]` when either:
  -- (A) limiting inclination is positive, OR (B) `L0 = 1/3`.
  have hstep_pos {u v : Fin L.count} (huv : u ≠ v) {L0 : ℝ}
      (H : LongAlignedContact L0 (disk 0 10) (L.limitTile u) (L.limitTile v))
      (hinc_pos : 0 < (L.limitTile u).inclination) :
      ∀ᶠ j in atTop,
        |slitInclination (εs j) (q j u) - slitInclination (εs j) (q j v)| ≤
          (8 / L0 ^ 2) * wout j := by
    have hgap := H.eventually_facingGap (isOpen_disk 0 10) huv L.converges
      (fun j _ _ hne => hd (L.subseq j) ((L.label j).injective.ne hne))
    have hinc_t : Tendsto (fun j => (q j u).inclination) atTop (𝓝 (L.limitTile u).inclination) := by
      have ha : Tendsto (fun j => orientation (q j u).angle) atTop
          (𝓝 (orientation (L.limitTile u).angle)) := by
        have hcont4 : Continuous (fun x : Real.Angle => (4 : ℕ) • x) := by fun_prop
        have h1 := (hcont4.tendsto (L.limitTile u).parameters.2).comp (L.converges u).snd_nhds
        simpa only [orientation_eq_four_nsmul, Function.comp_def, UnitSquare.parameters, q] using h1
      have hdist : Tendsto (fun j => orientationDist (q j u).angle 0) atTop
          (𝓝 (orientationDist (L.limitTile u).angle 0)) := by
        unfold orientationDist
        exact (ha.dist tendsto_const_nhds).div_const 4
      simpa only [UnitSquare.inclination_eq_orientationDist] using hdist
    let η_eps := min (1 / 16) (L0 * (L.limitTile u).inclination / 400)
    have hη_eps : 0 < η_eps := lt_min (by norm_num) (by have := H.len_pos; positivity)
    filter_upwards [hgap,
      hinc_t.eventually (lt_mem_nhds (half_lt_self hinc_pos)),
      heps_sub.eventually (Iio_mem_nhds hη_eps)] with j ⟨G, hGlen, hsL, hsU⟩ hinc_lb hε_lt
    have hε16 : εs j ≤ 1 / 16 := hε_lt.le.trans (min_le_left ..)
    have hcase2 : 200 * εs j / G.length ≤ (q j u).inclination := by
      rw [hGlen, div_le_iff₀ H.len_pos]
      have h1 : εs j ≤ L0 * (L.limitTile u).inclination / 400 := hε_lt.le.trans (min_le_right ..)
      nlinarith [H.len_pos]
    have harea := facingGap_nonSlit_area_ge G (sh j) (heps0 (L.subseq j)) hε16 (hW_fin j)
      (hGlen ▸ H.len_le) hsL hsU (Or.inr hcase2)
    rw [hGlen, hW_sdiff j] at harea
    have hangle : |slitInclination (εs j) (q j u) - slitInclination (εs j) (q j v)| ≤
        |G.upper.slope - G.lower.slope| := by
      refine (abs_slitInclination_sub_le _ _ _).trans ?_
      unfold orientationDist
      rw [G.lower_dir, G.upper_dir, orientation_add, orientation_add, dist_add_left]
      have h1 : dist (orientation (Real.arctan G.lower.slope))
          (orientation (Real.arctan G.upper.slope)) / 4 ≤
          |Real.arctan G.lower.slope - Real.arctan G.upper.slope| :=
        orientationDist_le_abs_sub _ _
      have h2 : |Real.arctan G.lower.slope - Real.arctan G.upper.slope| ≤
          |G.upper.slope - G.lower.slope| := by
        rw [abs_sub_comm]
        have hlip := (convex_univ : Convex ℝ (univ : Set ℝ)).norm_image_sub_le_of_norm_deriv_le
          (fun x _ => Real.differentiableAt_arctan x) (C := 1) (fun x _ => by
            rw [Real.deriv_arctan, Real.norm_eq_abs, abs_of_pos (by positivity),
              div_le_one (by positivity)]; linarith [sq_nonneg x])
          (mem_univ G.lower.slope) (mem_univ G.upper.slope)
        simpa [Real.norm_eq_abs] using hlip
      exact h1.trans h2
    have hdiv : |G.upper.slope - G.lower.slope| ≤ (8 / L0 ^ 2) * wout j := by
      rw [div_mul_eq_mul_div, le_div_iff₀ (sq_pos_of_pos H.len_pos)]
      linarith
    exact hangle.trans hdiv
  have hstep_third {u v : Fin L.count} (huv : u ≠ v)
      (H : LongAlignedContact (1 / 3) (disk 0 10) (L.limitTile u) (L.limitTile v)) :
      ∀ᶠ j in atTop,
        |slitInclination (εs j) (q j u) - slitInclination (εs j) (q j v)| ≤
          72 * wout j := by
    have hgap := H.eventually_facingGap (isOpen_disk 0 10) huv L.converges
      (fun j _ _ hne => hd (L.subseq j) ((L.label j).injective.ne hne))
    filter_upwards [hgap, heps_sub.eventually (Iio_mem_nhds (by norm_num : (0 : ℝ) < 1 / 16))]
      with j ⟨G, hGlen, hsL, hsU⟩ hε_lt
    by_cases hzero : |slitInclination (εs j) (q j u) - slitInclination (εs j) (q j v)| = 0
    · rw [hzero]; positivity
    · have hangle : |slitInclination (εs j) (q j u) - slitInclination (εs j) (q j v)| ≤
          |G.upper.slope - G.lower.slope| := by
        refine (abs_slitInclination_sub_le _ _ _).trans ?_
        unfold orientationDist
        rw [G.lower_dir, G.upper_dir, orientation_add, orientation_add, dist_add_left]
        have h1 : dist (orientation (Real.arctan G.lower.slope))
            (orientation (Real.arctan G.upper.slope)) / 4 ≤
            |Real.arctan G.lower.slope - Real.arctan G.upper.slope| :=
          orientationDist_le_abs_sub _ _
        have h2 : |Real.arctan G.lower.slope - Real.arctan G.upper.slope| ≤
            |G.upper.slope - G.lower.slope| := by
          rw [abs_sub_comm]
          have hlip := (convex_univ : Convex ℝ (univ : Set ℝ)).norm_image_sub_le_of_norm_deriv_le
            (fun x _ => Real.differentiableAt_arctan x) (C := 1) (fun x _ => by
              rw [Real.deriv_arctan, Real.norm_eq_abs, abs_of_pos (by positivity),
                div_le_one (by positivity)]; linarith [sq_nonneg x])
            (mem_univ G.lower.slope) (mem_univ G.upper.slope)
          simpa [Real.norm_eq_abs] using hlip
        exact h1.trans h2
      have hinc_diff :
          |(q j u).inclination - (q j v).inclination| ≤ |G.upper.slope - G.lower.slope| := by
        refine (abs_inclination_sub_le _ _).trans ?_
        unfold orientationDist
        rw [G.lower_dir, G.upper_dir, orientation_add, orientation_add, dist_add_left]
        have h1 : dist (orientation (Real.arctan G.lower.slope))
            (orientation (Real.arctan G.upper.slope)) / 4 ≤
            |Real.arctan G.lower.slope - Real.arctan G.upper.slope| :=
          orientationDist_le_abs_sub _ _
        have h2 : |Real.arctan G.lower.slope - Real.arctan G.upper.slope| ≤
            |G.upper.slope - G.lower.slope| := by
          rw [abs_sub_comm]
          have hlip := (convex_univ : Convex ℝ (univ : Set ℝ)).norm_image_sub_le_of_norm_deriv_le
            (fun x _ => Real.differentiableAt_arctan x) (C := 1) (fun x _ => by
              rw [Real.deriv_arctan, Real.norm_eq_abs, abs_of_pos (by positivity),
                div_le_one (by positivity)]; linarith [sq_nonneg x])
            (mem_univ G.lower.slope) (mem_univ G.upper.slope)
          simpa [Real.norm_eq_abs] using hlip
        exact h1.trans h2
      -- Since `|g_0^+(u) - g_0^+(v)| > 0`, at least one of `u, v` has inclination `> 5000 * ε`.
      have hmax_big : 5000 * εs j < max (q j u).inclination (q j v).inclination := by
        by_contra hle; push Not at hle
        have hu0 : slitInclination (εs j) (q j u) = 0 :=
          max_eq_left (by
            unfold slitThresholdConst
            linarith [le_max_left (q j u).inclination (q j v).inclination])
        have hv0 : slitInclination (εs j) (q j v) = 0 :=
          max_eq_left (by
            unfold slitThresholdConst
            linarith [le_max_right (q j u).inclination (q j v).inclination])
        exact hzero (by rw [hu0, hv0, sub_self, abs_zero])
      have hcase : 400 * εs j / G.length ^ 2 ≤ |G.upper.slope - G.lower.slope| ∨
          200 * εs j / G.length ≤ (q j u).inclination := by
        by_cases h1 : 400 * εs j / G.length ^ 2 ≤ |G.upper.slope - G.lower.slope|
        · exact Or.inl h1
        · right
          push Not at h1
          rw [hGlen] at h1 ⊢
          have h1' : |G.upper.slope - G.lower.slope| < 3600 * εs j := by
            norm_num at h1; linarith
          have hd' := abs_le.mp (hinc_diff.trans h1'.le)
          have hbig : 5000 * εs j < (q j u).inclination ∨ 5000 * εs j < (q j v).inclination :=
            lt_max_iff.mp hmax_big
          rcases hbig with hu | hv <;> linarith
      have harea := facingGap_nonSlit_area_ge G (sh j) (heps0 (L.subseq j)) hε_lt.le (hW_fin j)
        (by rw [hGlen]; norm_num) hsL hsU hcase
      rw [hGlen, hW_sdiff j] at harea
      linarith
  -- Now prove a finite constant for every pair `(a, b)` of retained tiles!
  have hpair (a b : Fin L.count) : ∃ C : ℝ, ∀ᶠ j in atTop,
      (q j a).center ∈ disk 0 5 → (q j b).center ∈ disk 0 5 →
      |slitInclination (εs j) (q j a) - slitInclination (εs j) (q j b)| ≤ C * wout j := by
    by_cases h7 : (L.limitTile a).center ∈ disk 0 7 ∧ (L.limitTile b).center ∈ disk 0 7
    · have ha7 : (disk 0 7 ∩ (L.limitTile a).openTile).Nonempty :=
        ⟨_, h7.1, (L.limitTile a).center_mem_openTile⟩
      have hb7 : (disk 0 7 ∩ (L.limitTile b).openTile).Nonempty :=
        ⟨_, h7.2, (L.limitTile b).center_mem_openTile⟩
      have hcov7 : disk 0 7 ⊆ ⋃ i, (L.limitTile i).closedTile :=
        (disk_mono 0 (by norm_num)).trans L.covers
      have hchain7 := contact_chain_of_disk_cover L.limitTile 0 (by norm_num) hcov7 ha7 hb7
      by_cases hpos : 0 < (L.limitTile a).inclination
      · -- Possibility A: limiting inclination is strictly positive everywhere in `disk 0 10`!
        have hch_bound : ∀ {x y : Fin L.count},
            Relation.ReflTransGen
              (fun u v => SharesSegment (disk 0 7) (L.limitTile u) (L.limitTile v)) x y →
            (L.limitTile x).inclination = (L.limitTile a).inclination →
            ∃ C : ℝ, ∀ᶠ j in atTop,
              |slitInclination (εs j) (q j x) - slitInclination (εs j) (q j y)| ≤ C * wout j := by
          intro x y hch
          induction hch with
          | refl =>
            intro _; exact ⟨0, Eventually.of_forall fun _ => by simp⟩
          | @tail u v _ hseg ih =>
            intro hxa
            obtain ⟨C, hC⟩ := ih hxa
            rcases eq_or_ne u v with rfl | huv
            · exact ⟨C, hC⟩
            · have hu_or : orientation (L.limitTile u).angle = orientation (L.limitTile a).angle :=
                hsame_orient u a
                  (by
                    obtain ⟨p1, _, _, hp⟩ := hseg
                    have hp1 := hp (left_mem_segment ℝ p1 _)
                    have huc : (L.limitTile u).center ∈ disk 0 9 :=
                      closedTile_subset_disk10_of_meet_disk7 ⟨p1, hp1.1, hp1.2.1⟩
                        ((L.limitTile u).openTile_subset_closedTile
                          (L.limitTile u).center_mem_openTile)
                    exact ⟨_, disk_mono 0 (by norm_num) huc, (L.limitTile u).center_mem_openTile⟩)
                  ⟨_, disk_mono 0 (by norm_num) h7.1, (L.limitTile a).center_mem_openTile⟩
              have hu_pos : 0 < (L.limitTile u).inclination := by
                have heq : (L.limitTile u).inclination = (L.limitTile a).inclination := by
                  rw [UnitSquare.inclination_eq_orientationDist,
                    UnitSquare.inclination_eq_orientationDist]
                  unfold orientationDist; rw [hu_or]
                rwa [heq]
              have hseg10 : SharesSegment (disk 0 10) (L.limitTile u) (L.limitTile v) := by
                obtain ⟨p1, p2, hne, hs⟩ := hseg
                exact ⟨p1, p2, hne,
                  hs.trans (inter_subset_inter_left _ (disk_mono 0 (by norm_num)))⟩
              obtain ⟨L0, ⟨HL0⟩⟩ :=
                SharesSegment.exists_longAlignedContact (isOpen_disk 0 10) hseg10 (hdisj_lim huv)
              refine ⟨C + 8 / L0 ^ 2, ?_⟩
              filter_upwards [hC, hstep_pos huv HL0 hu_pos] with j hj hst
              have htri := abs_sub_le (slitInclination (εs j) (q j x))
                (slitInclination (εs j) (q j u)) (slitInclination (εs j) (q j v))
              linarith
        obtain ⟨C, hC⟩ := hch_bound hchain7 rfl
        exact ⟨C, hC.mono fun _ hj _ _ => hj⟩
      · -- Possibility B: limiting inclination is `0`, so the tiling is axis-parallel.
        have ha_or : orientation (L.limitTile a).angle = 0 := by
          have h0 : (L.limitTile a).inclination = 0 :=
            le_antisymm (not_lt.mp hpos) (L.limitTile a).inclination_nonneg
          rw [UnitSquare.inclination_eq_orientationDist] at h0
          unfold orientationDist at h0
          have hd0 : dist (orientation (L.limitTile a).angle) (orientation 0) = 0 := by linarith
          simpa [orientation] using dist_eq_zero.mp hd0
        have hax : ∀ i : Fin L.count, (disk 0 10 ∩ (L.limitTile i).openTile).Nonempty →
            orientation (L.limitTile i).angle = 0 := fun i hi =>
          (hsame_orient i a hi ⟨_, disk_mono 0 (by norm_num) h7.1,
            (L.limitTile a).center_mem_openTile⟩).trans ha_or
        let Step3 := fun u v : Fin L.count =>
          u ≠ v ∧ Nonempty (LongAlignedContact (1 / 3) (disk 0 10) (L.limitTile u) (L.limitTile v))
        have hlift : ∀ {x y : Fin L.count},
            Relation.ReflTransGen
              (fun u v => SharesSegment (disk 0 7) (L.limitTile u) (L.limitTile v)) x y →
            Relation.ReflTransGen Step3 x y := by
          intro x y hch
          induction hch with
          | refl => exact .refl
          | @tail u v _ hseg ih =>
            rcases eq_or_ne u v with rfl | huv
            · exact ih
            · exact ih.trans (axisParallel_detour_longAligned hdisj_lim L.covers hax huv hseg)
        have hch_bound : ∀ {x y : Fin L.count},
            Relation.ReflTransGen Step3 x y →
            ∃ C : ℝ, ∀ᶠ j in atTop,
              |slitInclination (εs j) (q j x) - slitInclination (εs j) (q j y)| ≤ C * wout j := by
          intro x y hch
          induction hch with
          | refl => exact ⟨0, Eventually.of_forall fun _ => by simp⟩
          | @tail u v _ hst ih =>
            obtain ⟨C, hC⟩ := ih
            refine ⟨C + 72, ?_⟩
            filter_upwards [hC, hstep_third hst.1 hst.2.some] with j hj hstep
            have htri := abs_sub_le (slitInclination (εs j) (q j x))
              (slitInclination (εs j) (q j u)) (slitInclination (εs j) (q j v))
            linarith
        obtain ⟨C, hC⟩ := hch_bound (hlift hchain7)
        exact ⟨C, hC.mono fun _ hj _ _ => hj⟩
    · refine ⟨0, ?_⟩
      filter_upwards [eventually_centers_inside_seven L a,
        eventually_centers_inside_seven L b] with j ha hb hqa hqb
      exact (h7 ⟨ha hqa, hb hqb⟩).elim
  choose C hC using hpair
  obtain ⟨K, hK⟩ := (finite_range (fun z : Fin L.count × Fin L.count => C z.1 z.2)).bddAbove
  refine ⟨K, eventually_all.mpr fun a => eventually_all.mpr fun b => ?_⟩
  filter_upwards [hC a b] with j hj ha hb
  exact (hj ha hb).trans (mul_le_mul_of_nonneg_right (hK ⟨(a, b), rfl⟩) ENNReal.toReal_nonneg)

universe u

/-- **Lemma 3.1 (Slit-immune local orientation stability):**
There exist absolute constants `ε₀ > 0` and `C₁ > 0` such that for all `0 ≤ ε ≤ ε₀`, any plane
packing, any center `p`, and any two tiles `a, b` meeting `disk p 4`,
```
  |slitInclination ε (tile a) - slitInclination ε (tile b)| ≤
    C₁ * (localWaste ((⋃ i, (tile i).closedTile)ᶜ \ slitSet ε) 10 p).toReal.
``` -/
theorem exists_slit_orientation_stability :
    ∃ ε₀ C₁ : ℝ, 0 < ε₀ ∧ 0 < C₁ ∧
      ∀ (ι : Type u) (tile : ι → UnitSquare),
        (Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile) →
        ∀ {ε : ℝ}, 0 ≤ ε → ε ≤ ε₀ →
        ∀ (p : Point) (a b : ι),
          (disk p 4 ∩ (tile a).closedTile).Nonempty →
          (disk p 4 ∩ (tile b).closedTile).Nonempty →
          |slitInclination ε (tile a) - slitInclination ε (tile b)| ≤
            C₁ * (localWaste ((⋃ i, (tile i).closedTile)ᶜ \ slitSet ε) 10 p).toReal := by
  classical
  by_contra! hn
  choose ι tile hd eps heps0 heps_le p a b ha hb hfar using
    fun j : ℕ => hn (1 / ((j : ℝ) + 1)) ((j : ℝ) + 1) (by positivity) (by positivity)
  let patch (j : ℕ) (i : ι j) := (tile j i).translate (-(p j))
  have hdisj (j : ℕ) : Pairwise fun i k => Disjoint (patch j i).openTile (patch j k).openTile := by
    intro i k hne
    exact disjoint_left.mpr fun _ hi hk => disjoint_left.mp (hd j hne)
      ((UnitSquare.mem_openTile_translate ..).mp hi) ((UnitSquare.mem_openTile_translate ..).mp hk)
  let wout (j : ℕ) :=
    localWaste ((⋃ i, (patch j i).closedTile)ᶜ \ shiftedSlitSet (eps j) (p j)) 10 0
  have hwout (j : ℕ) :
      wout j = localWaste ((⋃ i, (tile j i).closedTile)ᶜ \ slitSet (eps j)) 10 (p j) :=
    localWaste_sdiff_slit_translate (tile j) (eps j) 10 (p j)
  have heps_zero : Tendsto eps atTop (𝓝 0) :=
    squeeze_zero heps0 heps_le (tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ))
  -- Total local waste in `disk 0 10` tends to `0` since `wout j → 0` and
  -- `Area(disk 0 10 ∩ S_ε) ≤ 880 ε → 0`.
  let w (j : ℕ) := localWaste (⋃ i, (patch j i).closedTile)ᶜ 10 0
  have hdisk_slit (j : ℕ) :
      volume (disk 0 10 ∩ shiftedSlitSet (eps j) (p j)) ≤ ENNReal.ofReal (880 * eps j) := by
    have hsub : disk 0 10 ⊆ Icc (-10 : ℝ) 10 ×ˢ Icc (-10 : ℝ) 10 := by
      intro x hx
      change dist (Complex.measurableEquivRealProd.symm x)
        (Complex.measurableEquivRealProd.symm 0) < 10 at hx
      have h0 : Complex.measurableEquivRealProd.symm 0 = 0 := by
        simp [Complex.measurableEquivRealProd]
      rw [dist_eq_norm, h0, sub_zero] at hx
      have h1 : |x.1| < 10 :=
        (Complex.abs_re_le_norm (Complex.measurableEquivRealProd.symm x)).trans_lt hx
      have h2 : |x.2| < 10 :=
        (Complex.abs_im_le_norm (Complex.measurableEquivRealProd.symm x)).trans_lt hx
      exact ⟨⟨by linarith [(abs_lt.mp h1).1], by linarith [(abs_lt.mp h1).2]⟩,
        ⟨by linarith [(abs_lt.mp h2).1], by linarith [(abs_lt.mp h2).2]⟩⟩
    have hbox := volume_box_inter_shiftedSlitSet_le (-10) 10 (-10) 10 (eps j) (p j)
      (by norm_num) (by norm_num) (heps0 j)
    have hfin : volume ((Icc (-10 : ℝ) 10 ×ˢ Icc (-10 : ℝ) 10) ∩
        shiftedSlitSet (eps j) (p j)) ≠ ⊤ := by
      refine ne_top_of_le_ne_top ?_ (measure_mono inter_subset_left)
      rw [Measure.volume_eq_prod, Measure.prod_prod]
      exact ENNReal.mul_ne_top measure_Icc_lt_top.ne measure_Icc_lt_top.ne
    have hbox' : volume ((Icc (-10 : ℝ) 10 ×ˢ Icc (-10 : ℝ) 10) ∩ shiftedSlitSet (eps j) (p j)) ≤
        ENNReal.ofReal (880 * eps j) := by
      rw [← ENNReal.ofReal_toReal hfin]
      apply ENNReal.ofReal_le_ofReal
      rw [← measureReal_def]
      linarith
    exact (measure_mono (inter_subset_inter_left _ hsub)).trans hbox'
  have hzero : Tendsto w atTop (𝓝 0) := by
    apply tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds
      (h := fun j : ℕ => ENNReal.ofReal ((Real.pi / 4) * (1 / ((j : ℝ) + 1)) + 880 * eps j)) ?_
      (fun _ => zero_le) ?_
    · have h1 := ((tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ)).const_mul (Real.pi / 4)).add
        (heps_zero.const_mul 880)
      simpa using ENNReal.tendsto_ofReal h1
    · intro j
      have hsub_u : disk 0 10 ∩ (⋃ i, (patch j i).closedTile)ᶜ ⊆
          (disk 0 10 ∩ ((⋃ i, (patch j i).closedTile)ᶜ \ shiftedSlitSet (eps j) (p j))) ∪
          (disk 0 10 ∩ shiftedSlitSet (eps j) (p j)) := by
        intro x ⟨hxD, hxU⟩
        by_cases hs : x ∈ shiftedSlitSet (eps j) (p j)
        · exact Or.inr ⟨hxD, hs⟩
        · exact Or.inl ⟨hxD, hxU, hs⟩
      have hwout_le : wout j ≤ ENNReal.ofReal ((Real.pi / 4) * (1 / ((j : ℝ) + 1))) := by
        rw [← ENNReal.ofReal_toReal (show wout j ≠ ⊤ from localWaste_ne_top _ _ _)]
        apply ENNReal.ofReal_le_ofReal
        rw [hwout, ← div_eq_mul_one_div, le_div_iff₀ (by positivity)]
        have hdiff_le : |slitInclination (eps j) (tile j (a j)) -
            slitInclination (eps j) (tile j (b j))| ≤ Real.pi / 4 :=
          (abs_slitInclination_sub_le ..).trans (orientationDist_le_pi_div_four ..)
        linarith [hfar j]
      calc w j ≤ wout j + volume (disk 0 10 ∩ shiftedSlitSet (eps j) (p j)) :=
            (measure_mono hsub_u).trans (measure_union_le ..)
        _ ≤ ENNReal.ofReal ((Real.pi / 4) * (1 / ((j : ℝ) + 1))) + ENNReal.ofReal (880 * eps j) :=
            add_le_add hwout_le (hdisk_slit j)
        _ = ENNReal.ofReal ((Real.pi / 4) * (1 / ((j : ℝ) + 1)) + 880 * eps j) :=
            (ENNReal.ofReal_add (by positivity) (by have := heps0 j; positivity)).symm
  obtain ⟨L⟩ := exists_diskPackingLimit patch hdisj 0 10 hzero
  obtain ⟨K, hK⟩ := DiskPackingLimit.eventually_linear_slit L hdisj heps0 heps_zero p
  obtain ⟨N, hN⟩ := exists_nat_gt K
  obtain ⟨j, hj, hlarge⟩ := (hK.and (L.increasing.tendsto_atTop.eventually
    (eventually_ge_atTop N))).exists
  let n := L.subseq j
  have hcenter (i : ι n) (hi : (disk (p n) 4 ∩ (tile n i).closedTile).Nonempty) :
      (patch n i).center ∈ disk 0 5 := by
    simpa only [patch, UnitSquare.translate, add_neg_cancel] using
      (mem_disk_add (p n) (-(p n)) (tile n i).center 5).mpr (center_in_five_slit hi)
  have ha' := hcenter (a n) (ha n)
  have hb' := hcenter (b n) (hb n)
  obtain ⟨i, hi⟩ := (L.label_range j (a n)).mpr (disk_mono _ (by norm_num) ha')
  obtain ⟨k, hk⟩ := (L.label_range j (b n)).mpr (disk_mono _ (by norm_num) hb')
  have hclose := hj i k (hi ▸ ha') (hk ▸ hb')
  have htr_inc (q : UnitSquare) (v : Point) : (q.translate v).inclination = q.inclination := rfl
  have htr_slit (e : ℝ) (q : UnitSquare) (v : Point) :
      slitInclination e (q.translate v) = slitInclination e q := rfl
  rw [hi, hk] at hclose
  change |slitInclination (eps n) ((tile n (a n)).translate (-(p n))) -
      slitInclination (eps n) ((tile n (b n)).translate (-(p n)))| ≤
      K * (wout n).toReal at hclose
  rw [htr_slit, htr_slit, hwout] at hclose
  have hNn : (N : ℝ) ≤ n := by exact_mod_cast hlarge
  have hcoef : K ≤ (n : ℝ) + 1 := by linarith
  exact (hfar n).not_ge (hclose.trans (mul_le_mul_of_nonneg_right hcoef ENNReal.toReal_nonneg))

/-- The periodic `ε`-slit set intersects any radius-`10` disk in area at most `880 ε`. -/
theorem volume_disk_inter_slitSet_le (p : Point) {ε : ℝ} (hε : 0 ≤ ε) :
    volume (disk p 10 ∩ slitSet ε) ≤ ENNReal.ofReal (880 * ε) := by
  have hsub : disk p 10 ⊆ Icc (p.1 - 10) (p.1 + 10) ×ˢ Icc (p.2 - 10) (p.2 + 10) := by
    intro x hx
    change dist (Complex.measurableEquivRealProd.symm x)
      (Complex.measurableEquivRealProd.symm p) < 10 at hx
    rw [dist_eq_norm] at hx
    have hre : (Complex.measurableEquivRealProd.symm x -
        Complex.measurableEquivRealProd.symm p).re = x.1 - p.1 := by
      simp [Complex.measurableEquivRealProd]
    have him : (Complex.measurableEquivRealProd.symm x -
        Complex.measurableEquivRealProd.symm p).im = x.2 - p.2 := by
      simp [Complex.measurableEquivRealProd]
    have h1 : |x.1 - p.1| < 10 :=
      hre ▸ (Complex.abs_re_le_norm _).trans_lt hx
    have h2 : |x.2 - p.2| < 10 :=
      him ▸ (Complex.abs_im_le_norm _).trans_lt hx
    exact ⟨⟨by linarith [(abs_lt.mp h1).1], by linarith [(abs_lt.mp h1).2]⟩,
      ⟨by linarith [(abs_lt.mp h2).1], by linarith [(abs_lt.mp h2).2]⟩⟩
  have hshift : shiftedSlitSet ε 0 = slitSet ε := by
    ext x; simp [shiftedSlitSet, slitSet]
  have hbox := volume_box_inter_shiftedSlitSet_le (p.1 - 10) (p.1 + 10) (p.2 - 10) (p.2 + 10) ε 0
    (by linarith) (by linarith) hε
  rw [hshift] at hbox
  have hfin : volume ((Icc (p.1 - 10) (p.1 + 10) ×ˢ
      Icc (p.2 - 10) (p.2 + 10)) ∩ slitSet ε) ≠ ⊤ := by
    refine ne_top_of_le_ne_top ?_ (measure_mono inter_subset_left)
    rw [Measure.volume_eq_prod, Measure.prod_prod]
    exact ENNReal.mul_ne_top measure_Icc_lt_top.ne measure_Icc_lt_top.ne
  have hbox' : volume ((Icc (p.1 - 10) (p.1 + 10) ×ˢ Icc (p.2 - 10) (p.2 + 10)) ∩ slitSet ε) ≤
      ENNReal.ofReal (880 * ε) := by
    rw [← ENNReal.ofReal_toReal hfin]
    apply ENNReal.ofReal_le_ofReal
    rw [← measureReal_def]
    linarith
  exact (measure_mono (inter_subset_inter_left _ hsub)).trans hbox'

end AboveInt
