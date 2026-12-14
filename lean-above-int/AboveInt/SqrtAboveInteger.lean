module

public import AboveInt.CoarseAboveInteger
public import AboveInt.RigidityAboveInteger
public import AboveInt.SlitEnergy
public import SquarePacking.Fourier.DetectorConcentration
public import SquarePacking.Fourier.TileFourier
public import SquarePacking.Transport.RealSectionDefect
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # The `k^(-1/2)` just-above-an-integer lower bound (Theorem 3)

Combining:
1. Global balance (`extra_add_nonSlitWaste_le_angularEnergy`): `m + Y ≤ 8 ε (X + Z_+)`.
2. Slit-immune Sobolev bound (`exists_largeSlitEnergy_le_sq`): `Z_+ ≤ C₂ Y^2`.
3. Fixed-`τ` phase-defect width bound (`exists_real_phaseDefect_section_bound`), integrated
   over `[0, k + ε]` in both transport directions.
4. Unweighted diagonal `(1, 1)` Fourier moment on `rect (k + ε) (k + ε)` (`tile_mode_identity`,
   `diagonal_sinc_energy`, `centerPhase_error_of_completion`), yielding
   `X ≤ C₄ (ε^2 + E + (k + ε) ε^2 (E + X + Z_+) + Z_+)`.
5. Coarse angular energy bound (`exists_realPacking_angularEnergy_bound`): `X ≤ C₅ E^2`.

yields Theorem 3:
```
  minimumSide (k ^ 2 + 1) - k ≥ c * k ^ (-(1 / 2))
```
and, combined with Theorem 2 (`exists_minimumSide_extra_rigidity`),
```
  minimumSide (k ^ 2 + m) - k ≥ c * max (k ^ (-(1 / 2))) (m ^ (3 / 8) * k ^ (-(5 / 8)))
```
for all `1 ≤ m ≤ k`.
-/

@[expose] public section
noncomputable section

open Set MeasureTheory
open scoped ENNReal

namespace AboveInt

open SquarePacking SquarePacking.WastedSpace SquarePacking.Fourier

/-- Angular energy carried by tiles with inclination strictly below `2 * slitThresholdConst * ε`. -/
def smallSlitEnergy {ι : Type*} [Fintype ι] {a b : ℝ} (P : Packing ι a b) (ε : ℝ) : ℝ :=
  ∑ i, if (P.tile i).inclination < 2 * slitThresholdConst * ε then
    (P.tile i).inclination ^ 2 else 0

theorem smallSlitEnergy_nonneg {ι : Type*} [Fintype ι] {a b : ℝ} (P : Packing ι a b) (ε : ℝ) :
    0 ≤ smallSlitEnergy P ε :=
  Finset.sum_nonneg fun _ _ => by split_ifs <;> positivity

theorem angularEnergy_eq_small_add_large {ι : Type*} [Fintype ι] {a b : ℝ} (P : Packing ι a b)
    (ε : ℝ) :
    P.angularEnergy = smallSlitEnergy P ε + largeSlitEnergy P ε := by
  unfold Packing.angularEnergy smallSlitEnergy largeSlitEnergy
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  by_cases h : (P.tile i).inclination < 2 * slitThresholdConst * ε
  · rw [ite_eq_left h, ite_eq_right (not_le.mpr h), add_zero]
  · rw [ite_eq_right h, ite_eq_left (not_lt.mp h), zero_add]

/-! ## Section 1: Elementary complex-phase and Fourier helpers -/

/-- Purely algebraic phase-alignment lemma: if two unit complex numbers lie within `3/5` of `1`,
their product has real part at least `1/4`. -/
private theorem unit_mul_re_ge_quarter {z w : ℂ} (hz : ‖z‖ = 1) (hw : ‖w‖ = 1)
    (hz1 : ‖z - 1‖ ≤ 3 / 5) (hw1 : ‖w - 1‖ ≤ 3 / 5) :
    (1 / 4 : ℝ) ≤ (z * w).re := by
  have hsq (u : ℂ) (hu : ‖u‖ = 1) (hu1 : ‖u - 1‖ ≤ 3 / 5) :
      (41 / 50 : ℝ) ≤ u.re ∧ |u.im| ≤ 3 / 5 := by
    have hns : u.re ^ 2 + u.im ^ 2 = 1 := by
      have h := Complex.sq_norm u
      rw [hu, one_pow, Complex.normSq_apply] at h
      nlinarith
    have hds : (u.re - 1) ^ 2 + u.im ^ 2 ≤ (3 / 5 : ℝ) ^ 2 := by
      have h := Complex.sq_norm (u - 1)
      rw [Complex.normSq_apply] at h
      simp only [Complex.sub_re, Complex.one_re, Complex.sub_im, Complex.one_im, sub_zero] at h
      have hle : ‖u - 1‖ ^ 2 ≤ (3 / 5 : ℝ) ^ 2 :=
        pow_le_pow_left₀ (norm_nonneg _) hu1 2
      nlinarith
    have hre : (41 / 50 : ℝ) ≤ u.re := by nlinarith
    have him : |u.im| ≤ 3 / 5 := by
      have h1 : |(u - 1).im| ≤ ‖u - 1‖ := Complex.abs_im_le_norm (u - 1)
      simpa only [Complex.sub_im, Complex.one_im, sub_zero] using h1.trans hu1
    exact ⟨hre, him⟩
  obtain ⟨hzre, hzim⟩ := hsq z hz hz1
  obtain ⟨hwre, hwim⟩ := hsq w hw hw1
  rw [Complex.mul_re]
  have him_prod : |z.im * w.im| ≤ (3 / 5) * (3 / 5) := by
    rw [abs_mul]
    exact mul_le_mul hzim hwim (abs_nonneg _) (by norm_num)
  have hre_prod : (41 / 50 : ℝ) * (41 / 50) ≤ z.re * w.re :=
    mul_le_mul hzre hwre (by norm_num) (by linarith)
  linarith [(abs_le.mp him_prod).2]

/-- The diagonal mode integral over `[0, k + ε]^2` has modulus at most `ε ^ 2`. -/
private theorem norm_integral_planeMode_rect_le (k : ℕ) {ε : ℝ} (hε : 0 ≤ ε) :
    ‖∫ p in rect ((k : ℝ) + ε) ((k : ℝ) + ε), planeMode 1 1 p‖ ≤ ε ^ 2 := by
  let s : ℝ := (k : ℝ) + ε
  have hs : 0 ≤ s := by positivity
  have h1d : ‖∫ x in Icc (0 : ℝ) s, mode 1 x‖ ≤ ε := by
    rw [integral_Icc_eq_integral_Ioc, ← intervalIntegral.integral_of_le hs]
    have hsplit : (∫ x in (0 : ℝ)..s, mode 1 x) =
        (∫ x in (0 : ℝ)..(k : ℝ), mode 1 x) + ∫ x in (k : ℝ)..s, mode 1 x :=
      (intervalIntegral.integral_add_adjacent_intervals
        ((continuous_mode 1).intervalIntegrable 0 (k : ℝ))
        ((continuous_mode 1).intervalIntegrable (k : ℝ) s)).symm
    have hzero : (∫ x in (0 : ℝ)..(k : ℝ), mode 1 x) = 0 := by
      rw [integral_mode_eq one_ne_zero]
      simp only [mode, one_mul, gridPhase_zero]
      have hk : gridPhase (k : ℝ) = 1 := by
        simpa using gridPhase_intCast (k : ℤ)
      rw [hk, sub_self, zero_div]
    rw [hsplit, hzero, zero_add]
    have hbd := intervalIntegral.norm_integral_le_of_norm_le_const (a := (k : ℝ)) (b := s)
      (f := mode 1) (C := 1) (fun x _ => by rw [norm_mode])
    simpa [s, abs_of_nonneg hε] using hbd
  have hprod : (∫ p in rect s s, planeMode 1 1 p) =
      (∫ x in Icc (0 : ℝ) s, mode 1 x) * (∫ y in Icc (0 : ℝ) s, mode 1 y) := by
    have hcomm : (∫ p in rect s s, planeMode 1 1 p) =
        ∫ p in rect s s, mode 1 p.1 * mode 1 p.2 :=
      setIntegral_congr_fun (measurableSet_Icc.prod measurableSet_Icc)
        fun p _ => by simp [planeMode, mul_comm]
    rw [hcomm, rect, Measure.volume_eq_prod, setIntegral_prod_mul (f := mode 1) (g := mode 1)]
  rw [hprod, norm_mul, sq]
  exact mul_le_mul h1d h1d (norm_nonneg _) hε

/-- Exact diagonal mode integral of a single unit square via `tile_mode_identity` with `ψ ≡ 1`. -/
private def diagSinc (q : UnitSquare) : ℝ :=
  -(Real.sinc (Real.pi * (Real.cos q.signedAngle + Real.sin q.signedAngle)) *
    Real.sinc (Real.pi * (Real.cos q.signedAngle - Real.sin q.signedAngle)))

private theorem neg_re_integral_openTile_planeMode (q : UnitSquare) :
    -(∫ p in q.openTile, planeMode 1 1 p).re = (planeMode 1 1 q.center).re * diagSinc q := by
  have hid := tile_mode_identity q 1 1 (ψ := fun _ => (1 : ℂ)) contDiff_const
  have hdir0 (v p : Point) : directional v (fun _ : Point => (1 : ℂ)) p = 0 := by
    simp [directional]
  have hdir00 (v w p : Point) :
      directional w (directional v (fun _ : Point => (1 : ℂ))) p = 0 := by
    have hfun : directional v (fun _ : Point => (1 : ℂ)) = fun _ => 0 := funext (hdir0 v)
    rw [hfun]
    simp [directional]
  have hvol : ∫ _p in q.openTile, (1 : ℂ) = 1 := by
    rw [setIntegral_const, measureReal_def, q.volume_openTile, ENNReal.toReal_one, one_smul]
  dsimp only at hid
  simp only [one_mul, hdir0, hdir00, mul_zero, integral_zero, sub_zero, add_zero, hvol,
    mul_one] at hid
  have hrot1 : rotatedFrequency 1 1 q.signedAngle =
      Real.cos q.signedAngle + Real.sin q.signedAngle := by
    simp [rotatedFrequency]
  have hrot2 : rotatedFrequency 1 1 (-q.signedAngle) =
      Real.cos q.signedAngle - Real.sin q.signedAngle := by
    simp [rotatedFrequency, Real.cos_neg, Real.sin_neg, sub_eq_add_neg]
  rw [hid, hrot1, hrot2, modeMean_eq_sinc, modeMean_eq_sinc, ← Complex.ofReal_mul]
  rw [Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, mul_zero, sub_zero]
  unfold diagSinc
  ring

private theorem abs_diagSinc_le (q : UnitSquare) :
    |diagSinc q| ≤ 260 ^ 2 * q.inclination ^ 2 := by
  by_cases hsm : q.inclination ≤ 1 / 260
  · have hθ : |q.signedAngle| ≤ 1 / 260 := by rwa [UnitSquare.abs_signedAngle]
    have hdiag := diagonal_sinc_energy hθ
    have hsq : q.signedAngle ^ 2 = q.inclination ^ 2 := by
      rw [← sq_abs, UnitSquare.abs_signedAngle]
    change q.signedAngle ^ 2 / 2 ≤ diagSinc q ∧ diagSinc q ≤ 3 * q.signedAngle ^ 2 / 2 at hdiag
    rw [hsq] at hdiag
    rw [abs_of_nonneg (by nlinarith [sq_nonneg q.inclination])]
    nlinarith [sq_nonneg q.inclination]
  · push Not at hsm
    have h1 : |diagSinc q| ≤ 1 := by
      unfold diagSinc
      rw [abs_neg, abs_mul]
      exact (mul_le_of_le_one_right (abs_nonneg _) (Real.abs_sinc_le_one _)).trans
        (Real.abs_sinc_le_one _)
    have h2 : (1 : ℝ) ≤ 260 ^ 2 * q.inclination ^ 2 := by nlinarith
    exact h1.trans h2

private theorem diagSinc_bounds_small {q : UnitSquare} (hq : q.inclination ≤ 1 / 260) :
    q.inclination ^ 2 / 2 ≤ diagSinc q ∧ diagSinc q ≤ 3 * q.inclination ^ 2 / 2 := by
  have hθ : |q.signedAngle| ≤ 1 / 260 := by rwa [UnitSquare.abs_signedAngle]
  have hdiag := diagonal_sinc_energy hθ
  have hsq : q.signedAngle ^ 2 = q.inclination ^ 2 := by
    rw [← sq_abs, UnitSquare.abs_signedAngle]
  change q.signedAngle ^ 2 / 2 ≤ diagSinc q ∧ diagSinc q ≤ 3 * q.signedAngle ^ 2 / 2 at hdiag
  rwa [hsq] at hdiag

/-- Global diagonal Fourier balance on `rect (k + ε) (k + ε)`:
`∑ i, (planeMode 1 1 (P.tile i).center).re * diagSinc (P.tile i) ≤ ε ^ 2 + P.waste`. -/
private theorem sum_diagSinc_le {n : ℕ} {k : ℕ} {ε : ℝ} (hε : 0 ≤ ε)
    (P : Packing (Fin n) ((k : ℝ) + ε) ((k : ℝ) + ε)) :
    (∑ i, (planeMode 1 1 (P.tile i).center).re * diagSinc (P.tile i)) ≤ ε ^ 2 + P.waste := by
  let s : ℝ := (k : ℝ) + ε
  have hs : 0 ≤ s := by positivity
  have hint_rect : IntegrableOn (planeMode 1 1) (rect s s) :=
    (continuous_planeMode 1 1).continuousOn.integrableOn_compact
      (isCompact_Icc.prod isCompact_Icc)
  let O := ⋃ i : Fin n, (P.tile i).openTile
  have hO_meas : MeasurableSet O :=
    MeasurableSet.iUnion fun i => (P.tile i).isOpen_openTile.measurableSet
  have hO_sub : O ⊆ rect s s :=
    iUnion_subset fun i => (P.tile i).openTile_subset_closedTile.trans (P.contained i)
  have hsplit : (∫ p in rect s s, planeMode 1 1 p) =
      (∫ p in O, planeMode 1 1 p) + ∫ p in rect s s \ O, planeMode 1 1 p := by
    have hdisj : Disjoint O (rect s s \ O) := disjoint_sdiff_self_right
    have hunion : O ∪ (rect s s \ O) = rect s s := union_sdiff_cancel hO_sub
    conv_lhs => rw [← hunion]
    exact setIntegral_union hdisj ((measurableSet_Icc.prod measurableSet_Icc).diff hO_meas)
      (hint_rect.mono_set hO_sub) (hint_rect.mono_set sdiff_subset)
  have hO_sum : (∫ p in O, planeMode 1 1 p) =
      ∑ i : Fin n, ∫ p in (P.tile i).openTile, planeMode 1 1 p := by
    have hO_eq : O = ⋃ i ∈ (Finset.univ : Finset (Fin n)), (P.tile i).openTile := by simp [O]
    rw [hO_eq, integral_biUnion_finset Finset.univ
      (fun i _ => (P.tile i).isOpen_openTile.measurableSet)
      (fun i _ j _ hij => P.disjoint hij)
      (fun i _ => hint_rect.mono_set ((P.tile i).openTile_subset_closedTile.trans (P.contained i)))]
  have hdiff_ae : (rect s s \ O : Set Point) =ᵐ[volume] P.uncovered := by
    have hnull : volume (⋃ i : Fin n, ((P.tile i).closedTile \ (P.tile i).openTile)) = 0 :=
      measure_iUnion_null fun i => by
        rw [measure_sdiff (P.tile i).openTile_subset_closedTile
          (P.tile i).isOpen_openTile.measurableSet.nullMeasurableSet (by simp)]
        simp
    rw [MeasureTheory.ae_eq_set]
    constructor
    · refine measure_mono_null (fun p hp => ?_) hnull
      obtain ⟨⟨hpr, hpO⟩, hpU⟩ := hp
      have hcl : p ∈ ⋃ i, (P.tile i).closedTile := by
        by_contra hnc; exact hpU ⟨hpr, hnc⟩
      obtain ⟨i, hi⟩ := mem_iUnion.mp hcl
      exact mem_iUnion.mpr ⟨i, hi, fun ho => hpO (mem_iUnion.mpr ⟨i, ho⟩)⟩
    · refine measure_mono_null (fun p hp => ?_) (measure_empty (μ := volume))
      obtain ⟨⟨hpr, hpC⟩, hpRO⟩ := hp
      exfalso
      apply hpRO
      refine ⟨hpr, fun ho => ?_⟩
      obtain ⟨i, hi⟩ := mem_iUnion.mp ho
      exact hpC (mem_iUnion.mpr ⟨i, (P.tile i).openTile_subset_closedTile hi⟩)
  have hunc_int : (∫ p in rect s s \ O, planeMode 1 1 p) =
      ∫ p in P.uncovered, planeMode 1 1 p := setIntegral_congr_set hdiff_ae
  have hunc_norm : ‖∫ p in P.uncovered, planeMode 1 1 p‖ ≤ P.waste := by
    have hvol := P.volume_uncovered hs
    have h := norm_setIntegral_le_of_norm_le_const (μ := volume) (s := P.uncovered)
      (f := planeMode 1 1) (C := 1)
      (by rw [hvol]; exact ENNReal.ofReal_lt_top)
      (fun p _ => by rw [norm_planeMode])
    simpa only [one_mul, Measure.real_def, hvol,
      ENNReal.toReal_ofReal (P.waste_nonneg hs hs)] using h
  have hrect_norm := norm_integral_planeMode_rect_le k hε
  have hsum_eq : (∑ i : Fin n, (planeMode 1 1 (P.tile i).center).re * diagSinc (P.tile i)) =
      (∫ p in P.uncovered, planeMode 1 1 p).re - (∫ p in rect s s, planeMode 1 1 p).re := by
    have h1 : (∑ i : Fin n, (planeMode 1 1 (P.tile i).center).re * diagSinc (P.tile i)) =
        -(∑ i : Fin n, ∫ p in (P.tile i).openTile, planeMode 1 1 p).re := by
      rw [Complex.re_sum, ← Finset.sum_neg_distrib]
      exact Finset.sum_congr rfl fun i _ => (neg_re_integral_openTile_planeMode (P.tile i)).symm
    rw [h1]
    have h2 : (∫ p in rect s s, planeMode 1 1 p).re =
        (∑ i : Fin n, ∫ p in (P.tile i).openTile, planeMode 1 1 p).re +
          (∫ p in P.uncovered, planeMode 1 1 p).re := by
      rw [hsplit, hO_sum, hunc_int, Complex.add_re]
    linarith
  rw [hsum_eq]
  have hre1 : (∫ p in P.uncovered, planeMode 1 1 p).re ≤ P.waste :=
    (Complex.re_le_norm _).trans hunc_norm
  have hre2 : -(∫ p in rect s s, planeMode 1 1 p).re ≤ ε ^ 2 := by
    have := Complex.abs_re_le_norm (∫ p in rect s s, planeMode 1 1 p)
    linarith [(abs_le.mp (this.trans hrect_norm)).1]
  linarith

/-! ## Section 2: 2D phase-defect set and unweighted Fourier energy bound -/

/-- Points inside `rect s s` where the `d`-transported phase deviates by at least `1/2` from `1`. -/
private def badPhaseSet {n : ℕ} {s : ℝ} (d : TransportDirection)
    (P : Packing (Fin n) s s) : Set Point :=
  {p : Point | p ∈ rect s s ∧ 1 / 2 ≤ ‖d.phase P.pinwheelCompletion (d.physical.symm p) - 1‖}

private theorem measurableSet_badPhaseSet {n : ℕ} {s : ℝ} (hs : 0 ≤ s) (d : TransportDirection)
    (P : Packing (Fin n) s s) : MeasurableSet (badPhaseSet d P) := by
  unfold badPhaseSet
  have hm_phase :=
    (d.measurable_phase P.pinwheelCompletion (P.pinwheelCompletion_disjoint hs hs)).comp
      d.physical.symm.continuous.measurable
  exact (measurableSet_Icc.prod measurableSet_Icc).inter
    (measurableSet_le measurable_const (hm_phase.sub measurable_const).norm)

/-- Integrating `exists_real_phaseDefect_section_bound` at fixed `τ = δ` bounds the 2D area of
`badPhaseSet d P` by `C_sec * s * (P.waste + P.angularEnergy)`. -/
private theorem exists_badPhaseSet_volume_bound :
    ∃ C_sec : ℝ, 0 < C_sec ∧ ∀ {n : ℕ} {s : ℝ} (P : Packing (Fin n) s s), 0 ≤ s →
      ∀ d : TransportDirection,
        volume.real (badPhaseSet d P) ≤ C_sec * s * (P.waste + P.angularEnergy) := by
  obtain ⟨C, K, δ, hC, hK, hδ, hsec⟩ := exists_real_phaseDefect_section_bound
  let C_sec := C * max (1 / δ) 1
  have hC_sec : 0 < C_sec := mul_pos hC (lt_of_lt_of_le zero_lt_one (le_max_right ..))
  refine ⟨C_sec, hC_sec, ?_⟩
  intro n s P hs d
  have hE : 0 ≤ P.waste := P.waste_nonneg hs hs
  have hA : 0 ≤ P.angularEnergy := Finset.sum_nonneg fun _ _ => sq_nonneg _
  have hsm_le : P.smallAngleEnergy (K * δ) ≤ P.angularEnergy :=
    Finset.sum_le_sum fun _ _ => by split_ifs <;> [exact le_rfl; exact sq_nonneg _]
  have h1d (y : ℝ) (hy : 0 ≤ y) :
      volume (Icc 0 s ∩ d.defectiveSection P.pinwheelCompletion y (1 / 2)) ≤
        ENNReal.ofReal (C_sec * (P.waste + P.angularEnergy)) := by
    have h0 := hsec P hs hs d hδ le_rfl hy
    have hw : d.width s s = s := by cases d <;> rfl
    rw [hw] at h0
    refine h0.trans (ENNReal.ofReal_le_ofReal ?_)
    have hmax1 : 1 / δ ≤ max (1 / δ) 1 := le_max_left ..
    have hmax2 : 1 ≤ max (1 / δ) 1 := le_max_right ..
    have hdiv : P.waste / δ ≤ max (1 / δ) 1 * P.waste := by
      rw [div_eq_mul_inv, mul_comm, ← one_div]
      exact mul_le_mul_of_nonneg_right hmax1 hE
    have hmulA : P.smallAngleEnergy (K * δ) ≤ max (1 / δ) 1 * P.angularEnergy :=
      hsm_le.trans (le_mul_of_one_le_left hA hmax2)
    have hsum : P.waste / δ + P.smallAngleEnergy (K * δ) ≤
        max (1 / δ) 1 * (P.waste + P.angularEnergy) := by linarith
    calc C * (P.waste / δ + P.smallAngleEnergy (K * δ))
        ≤ C * (max (1 / δ) 1 * (P.waste + P.angularEnergy)) :=
          mul_le_mul_of_nonneg_left hsum hC.le
      _ = C_sec * (P.waste + P.angularEnergy) := by dsimp only [C_sec]; ring
  have hmeas := measurableSet_badPhaseSet hs d P
  have hvol_le : volume (badPhaseSet d P) ≤
      ENNReal.ofReal (C_sec * s * (P.waste + P.angularEnergy)) := by
    cases d with
    | vertical =>
      rw [Measure.volume_eq_prod, Measure.prod_apply_symm hmeas]
      calc ∫⁻ y, volume ((fun x => (x, y)) ⁻¹' badPhaseSet .vertical P)
          ≤ ∫⁻ y, (Icc (0 : ℝ) s).indicator
              (fun _ => ENNReal.ofReal (C_sec * (P.waste + P.angularEnergy))) y := by
            refine lintegral_mono fun y => ?_
            by_cases hy : y ∈ Icc (0 : ℝ) s
            · rw [indicator_of_mem hy]
              have hfib : ((fun x => (x, y)) ⁻¹' badPhaseSet .vertical P) =
                  Icc (0 : ℝ) s ∩ TransportDirection.vertical.defectiveSection
                    P.pinwheelCompletion y (1 / 2) := by
                ext x
                simp only [mem_preimage, badPhaseSet, mem_ofPred_eq, rect, mem_prod, mem_inter_iff,
                  TransportDirection.defectiveSection, hy, and_true]
                rfl
              rw [hfib]
              exact h1d y hy.1
            · rw [indicator_of_notMem hy]
              have hfib : ((fun x => (x, y)) ⁻¹' badPhaseSet .vertical P) = ∅ := by
                ext x
                simp only [mem_preimage, badPhaseSet, mem_ofPred_eq, rect, mem_prod,
                  mem_empty_iff_false, iff_false, not_and]
                intro h; exact (hy h.2).elim
              rw [hfib, measure_empty]
        _ = ENNReal.ofReal (C_sec * (P.waste + P.angularEnergy)) * volume (Icc (0 : ℝ) s) := by
            rw [lintegral_indicator measurableSet_Icc, setLIntegral_const]
        _ = ENNReal.ofReal (C_sec * s * (P.waste + P.angularEnergy)) := by
            rw [Real.volume_Icc, sub_zero, ← ENNReal.ofReal_mul (by positivity)]
            congr 1; ring
    | horizontal =>
      rw [Measure.volume_eq_prod, Measure.prod_apply hmeas]
      calc ∫⁻ x, volume (Prod.mk x ⁻¹' badPhaseSet .horizontal P)
          ≤ ∫⁻ x, (Icc (0 : ℝ) s).indicator
              (fun _ => ENNReal.ofReal (C_sec * (P.waste + P.angularEnergy))) x := by
            refine lintegral_mono fun x => ?_
            by_cases hx : x ∈ Icc (0 : ℝ) s
            · rw [indicator_of_mem hx]
              have hfib : (Prod.mk x ⁻¹' badPhaseSet .horizontal P) =
                  Icc (0 : ℝ) s ∩ TransportDirection.horizontal.defectiveSection
                    P.pinwheelCompletion x (1 / 2) := by
                ext y
                simp only [mem_preimage, badPhaseSet, mem_ofPred_eq, rect, mem_prod, mem_inter_iff,
                  TransportDirection.defectiveSection, hx, true_and]
                rfl
              rw [hfib]
              exact h1d x hx.1
            · rw [indicator_of_notMem hx]
              have hfib : (Prod.mk x ⁻¹' badPhaseSet .horizontal P) = ∅ := by
                ext y
                simp only [mem_preimage, badPhaseSet, mem_ofPred_eq, rect, mem_prod,
                  mem_empty_iff_false, iff_false, not_and]
                intro h; exact (hx h.1).elim
              rw [hfib, measure_empty]
        _ = ENNReal.ofReal (C_sec * (P.waste + P.angularEnergy)) * volume (Icc (0 : ℝ) s) := by
            rw [lintegral_indicator measurableSet_Icc, setLIntegral_const]
        _ = ENNReal.ofReal (C_sec * s * (P.waste + P.angularEnergy)) := by
            rw [Real.volume_Icc, sub_zero, ← ENNReal.ofReal_mul (by positivity)]
            congr 1; ring
  rw [measureReal_def]
  exact (ENNReal.toReal_mono ENNReal.ofReal_ne_top hvol_le).trans_eq
    (ENNReal.toReal_ofReal (by positivity))

/-- Equation (7) of the proof: unweighted diagonal Fourier bound for `smallSlitEnergy P ε`. -/
private theorem exists_smallSlitEnergy_fourier_bound :
    ∃ C₄ : ℝ, 0 < C₄ ∧
      ∀ {n k : ℕ} {ε : ℝ} (P : Packing (Fin n) ((k : ℝ) + ε) ((k : ℝ) + ε)),
        0 ≤ ε → 2 * slitThresholdConst * ε ≤ 1 / 260 →
        smallSlitEnergy P ε ≤
          C₄ * (ε ^ 2 + P.waste + ((k : ℝ) + ε) * ε ^ 2 * (P.waste + P.angularEnergy) +
            largeSlitEnergy P ε) := by
  classical
  obtain ⟨C_sec, hC_sec, hbad_vol⟩ := exists_badPhaseSet_volume_bound
  let K_bad : ℝ := 8 * (3 / 2 + 1 / 8) * (2 * slitThresholdConst) ^ 2 * (2 * C_sec)
  let C₄ : ℝ := max 8 (max K_bad (8 * 260 ^ 2))
  have hC₄ : 0 < C₄ := lt_of_lt_of_le (by norm_num) (le_max_left ..)
  refine ⟨C₄, hC₄, ?_⟩
  intro n k ε P hε hε_cut
  let s : ℝ := (k : ℝ) + ε
  have hs : 0 ≤ s := by positivity
  let Bx := badPhaseSet .horizontal P
  let By := badPhaseSet .vertical P
  let S_small : Finset (Fin n) :=
    Finset.univ.filter fun i => (P.tile i).inclination < 2 * slitThresholdConst * ε
  let S_bad : Finset (Fin n) :=
    S_small.filter fun i => (P.tile i).openTile ⊆ Bx ∨ (P.tile i).openTile ⊆ By
  let S_good : Finset (Fin n) :=
    S_small.filter fun i => ¬((P.tile i).openTile ⊆ Bx ∨ (P.tile i).openTile ⊆ By)
  let S_large : Finset (Fin n) :=
    Finset.univ.filter fun i => 2 * slitThresholdConst * ε ≤ (P.tile i).inclination
  -- Bound the count `#S_bad` by `volume.real Bx + volume.real By`.
  have hcard_bad : (S_bad.card : ℝ) ≤ 2 * C_sec * s * (P.waste + P.angularEnergy) := by
    have hsub : (⋃ i ∈ S_bad, (P.tile i).openTile) ⊆ Bx ∪ By := by
      intro p hp
      obtain ⟨i, hi, hpi⟩ := mem_iUnion₂.mp hp
      rcases (Finset.mem_filter.mp hi).2 with hx | hy
      · exact Or.inl (hx hpi)
      · exact Or.inr (hy hpi)
    have hvol_eq : volume (⋃ i ∈ S_bad, (P.tile i).openTile) = (S_bad.card : ℝ≥0∞) := by
      rw [measure_biUnion_finset (fun i _ j _ hij => P.disjoint hij)
        (fun i _ => (P.tile i).isOpen_openTile.measurableSet)]
      simp [UnitSquare.volume_openTile]
    have hBx_fin : volume Bx ≠ ⊤ := by
      refine ne_top_of_le_ne_top ?_ (measure_mono (fun _ h => h.1))
      rw [Packing.volume_rect hs]; exact ENNReal.ofReal_ne_top
    have hBy_fin : volume By ≠ ⊤ := by
      refine ne_top_of_le_ne_top ?_ (measure_mono (fun _ h => h.1))
      rw [Packing.volume_rect hs]; exact ENNReal.ofReal_ne_top
    have hle_enn : (S_bad.card : ℝ≥0∞) ≤ volume Bx + volume By := by
      rw [← hvol_eq]
      exact (measure_mono hsub).trans (measure_union_le ..)
    have hle_real : (S_bad.card : ℝ) ≤ volume.real Bx + volume.real By := by
      have h := ENNReal.toReal_mono (ENNReal.add_ne_top.mpr ⟨hBx_fin, hBy_fin⟩) hle_enn
      simpa only [ENNReal.toReal_natCast, ENNReal.toReal_add hBx_fin hBy_fin,
        measureReal_def] using h
    linarith [hbad_vol P hs .horizontal, hbad_vol P hs .vertical]
  -- On every `i ∈ S_good`, `(planeMode 1 1 c_i).re ≥ 1/4`, so `α_i^2 / 8 ≤ Re(...) * diagSinc`.
  have hgood_lb (i : Fin n) (hi : i ∈ S_good) :
      (P.tile i).inclination ^ 2 / 8 ≤
        (planeMode 1 1 (P.tile i).center).re * diagSinc (P.tile i) := by
    have hsm_i : (P.tile i).inclination < 2 * slitThresholdConst * ε :=
      (Finset.mem_filter.mp (Finset.mem_filter.mp hi).1).2
    have hle260 : (P.tile i).inclination ≤ 1 / 260 := hsm_i.le.trans hε_cut
    have hcut : (P.tile i).inclination ≤ slopeCutoffAngle := by
      unfold slopeCutoffAngle
      linarith [Real.pi_gt_three]
    have hnot : ¬((P.tile i).openTile ⊆ Bx ∨ (P.tile i).openTile ⊆ By) :=
      (Finset.mem_filter.mp hi).2
    rw [not_or] at hnot
    obtain ⟨px, hpx_open, hpx_not⟩ := Set.not_subset.mp hnot.1
    obtain ⟨py, hpy_open, hpy_not⟩ := Set.not_subset.mp hnot.2
    have hpx_rect : px ∈ rect s s := P.contained i ((P.tile i).openTile_subset_closedTile hpx_open)
    have hpy_rect : py ∈ rect s s := P.contained i ((P.tile i).openTile_subset_closedTile hpy_open)
    have hpx_ph : ‖TransportDirection.horizontal.phase P.pinwheelCompletion
        (TransportDirection.horizontal.physical.symm px) - 1‖ < 1 / 2 := by
      by_contra hge; push Not at hge
      exact hpx_not ⟨hpx_rect, hge⟩
    have hpy_ph : ‖TransportDirection.vertical.phase P.pinwheelCompletion
        (TransportDirection.vertical.physical.symm py) - 1‖ < 1 / 2 := by
      by_contra hge; push Not at hge
      exact hpy_not ⟨hpy_rect, hge⟩
    have hQx := TransportDirection.centerPhase_error_of_completion .horizontal P
      (P.realCompletion hs hs) hpx_open hcut
    have hQy := TransportDirection.centerPhase_error_of_completion .vertical P
      (P.realCompletion hs hs) hpy_open hcut
    have hcx : TransportDirection.horizontal.component (P.centerPhase px) =
        gridPhase ((P.tile i).center.1 - 1 / 2) := by
      rw [P.centerPhase_of_mem hpx_open]; rfl
    have hcy : TransportDirection.vertical.component (P.centerPhase py) =
        gridPhase ((P.tile i).center.2 - 1 / 2) := by
      rw [P.centerPhase_of_mem hpy_open]; rfl
    rw [hcx] at hQx
    rw [hcy] at hQy
    have hpi_err : 2 * Real.pi * (P.tile i).inclination ≤ 1 / 10 := by
      have h1 : 2 * Real.pi * (P.tile i).inclination ≤ 2 * 4 * (1 / 260) :=
        mul_le_mul (by linarith [Real.pi_lt_four]) hle260
          (P.tile i).inclination_nonneg (by norm_num)
      linarith
    have hzx : ‖gridPhase ((P.tile i).center.1 - 1 / 2) - 1‖ ≤ 3 / 5 := by
      have htri := norm_sub_le_norm_sub_add_norm_sub
        (gridPhase ((P.tile i).center.1 - 1 / 2))
        (TransportDirection.horizontal.phase P.pinwheelCompletion
          (TransportDirection.horizontal.physical.symm px)) 1
      have hQx' : ‖gridPhase ((P.tile i).center.1 - 1 / 2) -
          TransportDirection.horizontal.phase P.pinwheelCompletion
            (TransportDirection.horizontal.physical.symm px)‖ ≤
          2 * Real.pi * (P.tile i).inclination := hQx
      linarith
    have hzy : ‖gridPhase ((P.tile i).center.2 - 1 / 2) - 1‖ ≤ 3 / 5 := by
      have htri := norm_sub_le_norm_sub_add_norm_sub
        (gridPhase ((P.tile i).center.2 - 1 / 2))
        (TransportDirection.vertical.phase P.pinwheelCompletion
          (TransportDirection.vertical.physical.symm py)) 1
      have hQy' : ‖gridPhase ((P.tile i).center.2 - 1 / 2) -
          TransportDirection.vertical.phase P.pinwheelCompletion
            (TransportDirection.vertical.physical.symm py)‖ ≤
          2 * Real.pi * (P.tile i).inclination := hQy
      linarith
    have hpm_eq : planeMode 1 1 (P.tile i).center =
        gridPhase ((P.tile i).center.1 - 1 / 2) * gridPhase ((P.tile i).center.2 - 1 / 2) := by
      have hcm := centerMode_eq (P.tile i) 1 1
      have h11 : ((-1 : ℂ) ^ ((1 : ℤ) + 1)) = 1 := by norm_num
      rw [h11, mul_one] at hcm
      rw [← hcm, centerMode, planeMode, mode_int_eq_zpow, mode_int_eq_zpow, zpow_one, zpow_one,
        mul_comm]
    have hre_ge : (1 / 4 : ℝ) ≤ (planeMode 1 1 (P.tile i).center).re := by
      rw [hpm_eq]
      exact unit_mul_re_ge_quarter (norm_gridPhase _) (norm_gridPhase _) hzx hzy
    have hdiag_lb := (diagSinc_bounds_small hle260).1
    have hnn : 0 ≤ (P.tile i).inclination ^ 2 / 2 := by positivity
    calc (P.tile i).inclination ^ 2 / 8
        = (1 / 4) * ((P.tile i).inclination ^ 2 / 2) := by ring
      _ ≤ (planeMode 1 1 (P.tile i).center).re * diagSinc (P.tile i) :=
          mul_le_mul hre_ge hdiag_lb hnn (by linarith)
  -- Partition `Finset.univ` into `S_good`, `S_bad`, and `S_large`.
  let term (i : Fin n) : ℝ := (planeMode 1 1 (P.tile i).center).re * diagSinc (P.tile i)
  have hterm_abs (i : Fin n) : |term i| ≤ |diagSinc (P.tile i)| := by
    dsimp only [term]
    rw [abs_mul]
    have hre : |(planeMode 1 1 (P.tile i).center).re| ≤ 1 := by
      simpa only [norm_planeMode] using Complex.abs_re_le_norm (planeMode 1 1 (P.tile i).center)
    exact mul_le_of_le_one_left (abs_nonneg _) hre
  have hsum_small_split :
      smallSlitEnergy P ε =
        (∑ i ∈ S_good, (P.tile i).inclination ^ 2) + ∑ i ∈ S_bad, (P.tile i).inclination ^ 2 := by
    unfold smallSlitEnergy
    rw [← Finset.sum_filter]
    have h := Finset.sum_filter_add_sum_filter_not S_small
      (fun i => (P.tile i).openTile ⊆ Bx ∨ (P.tile i).openTile ⊆ By)
      (fun i => (P.tile i).inclination ^ 2)
    linarith
  have hsum_univ_split :
      (∑ i : Fin n, term i) =
        (∑ i ∈ S_good, term i) + (∑ i ∈ S_bad, term i) + (∑ i ∈ S_large, term i) := by
    have h1 := (Finset.sum_filter_add_sum_filter_not Finset.univ
      (fun i : Fin n => (P.tile i).inclination < 2 * slitThresholdConst * ε) term).symm
    have h2 : (Finset.univ.filter fun i : Fin n =>
        ¬((P.tile i).inclination < 2 * slitThresholdConst * ε)) = S_large := by
      ext i; simp [S_large, not_lt]
    have h3 := (Finset.sum_filter_add_sum_filter_not S_small
      (fun i => (P.tile i).openTile ⊆ Bx ∨ (P.tile i).openTile ⊆ By) term).symm
    rw [h2] at h1
    change (∑ i : Fin n, term i) = (∑ i ∈ S_small, term i) + ∑ i ∈ S_large, term i at h1
    rw [h1, h3]
    ring
  have hbad_inc : (∑ i ∈ S_bad, (P.tile i).inclination ^ 2) ≤
      (S_bad.card : ℝ) * (2 * slitThresholdConst * ε) ^ 2 := by
    calc (∑ i ∈ S_bad, (P.tile i).inclination ^ 2)
        ≤ ∑ _i ∈ S_bad, (2 * slitThresholdConst * ε) ^ 2 := Finset.sum_le_sum fun i hi => by
          have hlt := (Finset.mem_filter.mp (Finset.mem_filter.mp hi).1).2
          exact pow_le_pow_left₀ (P.tile i).inclination_nonneg hlt.le 2
      _ = (S_bad.card : ℝ) * (2 * slitThresholdConst * ε) ^ 2 := by simp
  have hbad_term : -(∑ i ∈ S_bad, term i) ≤
      (S_bad.card : ℝ) * ((3 / 2) * (2 * slitThresholdConst * ε) ^ 2) := by
    rw [← Finset.sum_neg_distrib]
    calc (∑ i ∈ S_bad, -term i)
        ≤ ∑ _i ∈ S_bad, (3 / 2) * (2 * slitThresholdConst * ε) ^ 2 :=
          Finset.sum_le_sum fun i hi => by
            have hlt := (Finset.mem_filter.mp (Finset.mem_filter.mp hi).1).2
            have hd_bd := diagSinc_bounds_small (hlt.le.trans hε_cut)
            have h1 : -term i ≤ |term i| := neg_le_abs _
            have h2 : |diagSinc (P.tile i)| ≤ 3 * (P.tile i).inclination ^ 2 / 2 := by
              rw [abs_of_nonneg (by nlinarith [sq_nonneg (P.tile i).inclination, hd_bd.1])]
              exact hd_bd.2
            have h3 : (P.tile i).inclination ^ 2 ≤ (2 * slitThresholdConst * ε) ^ 2 :=
              pow_le_pow_left₀ (P.tile i).inclination_nonneg hlt.le 2
            linarith [hterm_abs i]
      _ = (S_bad.card : ℝ) * ((3 / 2) * (2 * slitThresholdConst * ε) ^ 2) := by simp
  have hlarge_term : -(∑ i ∈ S_large, term i) ≤ 260 ^ 2 * largeSlitEnergy P ε := by
    have hsum_l : largeSlitEnergy P ε = ∑ i ∈ S_large, (P.tile i).inclination ^ 2 := by
      unfold largeSlitEnergy; rw [Finset.sum_filter]
    rw [← Finset.sum_neg_distrib, hsum_l, Finset.mul_sum]
    refine Finset.sum_le_sum fun i _ => ?_
    calc -term i ≤ |term i| := neg_le_abs _
      _ ≤ |diagSinc (P.tile i)| := hterm_abs i
      _ ≤ 260 ^ 2 * (P.tile i).inclination ^ 2 := abs_diagSinc_le (P.tile i)
  have hgood_sum : (∑ i ∈ S_good, (P.tile i).inclination ^ 2) / 8 ≤ ∑ i ∈ S_good, term i := by
    rw [Finset.sum_div]
    exact Finset.sum_le_sum hgood_lb
  have hglobal : ∑ i : Fin n, term i ≤ ε ^ 2 + P.waste := sum_diagSinc_le hε P
  have hcomb : smallSlitEnergy P ε ≤
      8 * (ε ^ 2 + P.waste) +
        8 * (3 / 2 + 1 / 8) * (2 * slitThresholdConst * ε) ^ 2 * (S_bad.card : ℝ) +
        8 * 260 ^ 2 * largeSlitEnergy P ε := by
    linarith
  have hbad_final :
      8 * (3 / 2 + 1 / 8) * (2 * slitThresholdConst * ε) ^ 2 * (S_bad.card : ℝ) ≤
        K_bad * (s * ε ^ 2 * (P.waste + P.angularEnergy)) := by
    have h1 := mul_le_mul_of_nonneg_left hcard_bad
      (show 0 ≤ 8 * (3 / 2 + 1 / 8) * (2 * slitThresholdConst * ε) ^ 2 by positivity)
    refine h1.trans_eq ?_
    dsimp only [K_bad]; ring
  have hE : 0 ≤ P.waste := P.waste_nonneg hs hs
  have hA : 0 ≤ P.angularEnergy := Finset.sum_nonneg fun _ _ => sq_nonneg _
  have hZ : 0 ≤ largeSlitEnergy P ε := largeSlitEnergy_nonneg P ε
  have hC1 : 8 ≤ C₄ := le_max_left ..
  have hC2 : K_bad ≤ C₄ := (le_max_left ..).trans (le_max_right ..)
  have hC3 : 8 * 260 ^ 2 ≤ C₄ := (le_max_right ..).trans (le_max_right ..)
  calc smallSlitEnergy P ε
      ≤ 8 * (ε ^ 2 + P.waste) + K_bad * (s * ε ^ 2 * (P.waste + P.angularEnergy)) +
          8 * 260 ^ 2 * largeSlitEnergy P ε := by linarith
    _ ≤ C₄ * (ε ^ 2 + P.waste) + C₄ * (s * ε ^ 2 * (P.waste + P.angularEnergy)) +
          C₄ * largeSlitEnergy P ε := by gcongr
    _ = C₄ * (ε ^ 2 + P.waste + s * ε ^ 2 * (P.waste + P.angularEnergy) +
          largeSlitEnergy P ε) := by ring

/-! ## Section 3: Theorem 3 (`k^(-1/2)`) and combined bound -/

/-- **Theorem 3 (Just-above-an-integer `k^(-1/2)` lower bound):**
There exists a universal constant `c > 0` such that for all `k ≥ 1` and `m ≥ 1`,
```
  c * k ^ (-(1 / 2)) ≤ minimumSide (k ^ 2 + m) - k.
``` -/
theorem exists_minimumSide_extra_sqrt_of_ge_one :
    ∃ c : ℝ, 0 < c ∧ ∀ k m : ℕ, 1 ≤ k → 1 ≤ m →
      c * (k : ℝ) ^ (-(1 / 2 : ℝ)) ≤ minimumSide (k ^ 2 + m) - (k : ℝ) := by
  obtain ⟨ε₁, C₂, hε₁, hC₂, hsob⟩ := exists_largeSlitEnergy_le_sq.{0}
  obtain ⟨C₄, hC₄, hfour⟩ := exists_smallSlitEnergy_fourier_bound
  obtain ⟨C₅, hC₅, hcoarse⟩ := exists_realPacking_angularEnergy_bound.{0}
  -- Choose an opaque `c > 0` small enough for all 4 closing inequalities simultaneously.
  obtain ⟨c, hc, hc_ε₁, hc_cut, hc_half, hc2_sq, hc3a, hc3b, hc4_sq⟩ :
      ∃ c : ℝ, 0 < c ∧ c ≤ ε₁ ∧ c ≤ 1 / (2 * slitThresholdConst * 260) ∧ c ≤ 1 / 2 ∧
        c ^ 2 ≤ 1 / (48 * C₂) ∧ c ^ 2 ≤ 1 / (8 * C₄) ∧
        c ^ 4 ≤ 1 / (4 * C₄ * 4608 * C₂ * C₅) ∧ c ^ 2 ≤ 1 / (224 * C₄) := by
    let c1 := min ε₁ (min (1 / (2 * slitThresholdConst * 260)) (1 / 2))
    let c2 := Real.sqrt (1 / (48 * C₂))
    let c3 := min (Real.sqrt (1 / (8 * C₄)))
      (Real.sqrt (Real.sqrt (1 / (4 * C₄ * 4608 * C₂ * C₅))))
    let c4 := Real.sqrt (1 / (224 * C₄))
    let c0 := min (min c1 c2) (min c3 c4)
    have hc1 : 0 < c1 := lt_min hε₁ (lt_min (by unfold slitThresholdConst; norm_num) (by norm_num))
    have hc2 : 0 < c2 := Real.sqrt_pos.mpr (by positivity)
    have hc3 : 0 < c3 := lt_min (Real.sqrt_pos.mpr (by positivity))
      (Real.sqrt_pos.mpr (Real.sqrt_pos.mpr (by positivity)))
    have hc4 : 0 < c4 := Real.sqrt_pos.mpr (by positivity)
    have hc0 : 0 < c0 := lt_min (lt_min hc1 hc2) (lt_min hc3 hc4)
    have hle1 : c0 ≤ c1 := (min_le_left ..).trans (min_le_left ..)
    have hle2 : c0 ≤ c2 := (min_le_left ..).trans (min_le_right ..)
    have hle3 : c0 ≤ c3 := (min_le_right ..).trans (min_le_left ..)
    have hle4 : c0 ≤ c4 := (min_le_right ..).trans (min_le_right ..)
    refine ⟨c0, hc0,
      hle1.trans (min_le_left ..),
      hle1.trans ((min_le_right ..).trans (min_le_left ..)),
      hle1.trans ((min_le_right ..).trans (min_le_right ..)),
      (pow_le_pow_left₀ hc0.le hle2 2).trans_eq (Real.sq_sqrt (by positivity)),
      (pow_le_pow_left₀ hc0.le (hle3.trans (min_le_left ..)) 2).trans_eq
        (Real.sq_sqrt (by positivity)),
      ?_,
      (pow_le_pow_left₀ hc0.le hle4 2).trans_eq (Real.sq_sqrt (by positivity))⟩
    have hsq1 : c0 ^ 2 ≤ Real.sqrt (1 / (4 * C₄ * 4608 * C₂ * C₅)) :=
      (pow_le_pow_left₀ hc0.le (hle3.trans (min_le_right ..)) 2).trans_eq
        (Real.sq_sqrt (by positivity))
    have hsq2 : (c0 ^ 2) ^ 2 ≤ (Real.sqrt (1 / (4 * C₄ * 4608 * C₂ * C₅))) ^ 2 :=
      pow_le_pow_left₀ (sq_nonneg c0) hsq1 2
    rw [Real.sq_sqrt (by positivity)] at hsq2
    linarith
  refine ⟨c, hc, ?_⟩
  intro k m hk hm
  have hk_pos : (0 : ℝ) < k := by exact_mod_cast (lt_of_lt_of_le Nat.zero_lt_one hk)
  have hk1 : (1 : ℝ) ≤ k := by exact_mod_cast hk
  have hm1 : (1 : ℝ) ≤ m := by exact_mod_cast hm
  let s := minimumSide (k ^ 2 + m)
  let ε : ℝ := s - k
  have hks : (k : ℝ) ≤ s :=
    (minimumSide_sq k) ▸ minimumSide_mono (Nat.le_add_right (k ^ 2) m)
  have hε_nn : 0 ≤ ε := sub_nonneg.mpr hks
  have hs_eq : (k : ℝ) + ε = s := by dsimp only [ε]; ring
  by_contra! hlt
  have hε_lt : ε < c * (k : ℝ) ^ (-(1 / 2 : ℝ)) := hlt
  obtain ⟨_, ⟨P⟩⟩ := minimumSide_attained (k ^ 2 + m)
  have hk_rpow_le : (k : ℝ) ^ (-(1 / 2 : ℝ)) ≤ 1 := by
    rw [Real.rpow_neg hk_pos.le]
    exact inv_le_one_of_one_le₀ (Real.one_le_rpow hk1 (by norm_num))
  have hε_le_c : ε ≤ c := hε_lt.le.trans (mul_le_of_le_one_right hc.le hk_rpow_le)
  have hε_le_ε₁ : ε ≤ ε₁ := hε_le_c.trans hc_ε₁
  have hε_cut : 2 * slitThresholdConst * ε ≤ 1 / 260 := by
    have h1 : ε ≤ 1 / (2 * slitThresholdConst * 260) := hε_le_c.trans hc_cut
    unfold slitThresholdConst at h1 ⊢
    linarith
  have hε_half : ε ≤ 1 / 2 := hε_le_c.trans hc_half
  have hke2 : (k : ℝ) * ε ^ 2 ≤ c ^ 2 := by
    have hsq : ε ^ 2 ≤ (c * (k : ℝ) ^ (-(1 / 2 : ℝ))) ^ 2 :=
      pow_le_pow_left₀ hε_nn hε_lt.le 2
    have hr2 : ((k : ℝ) ^ (-(1 / 2 : ℝ))) ^ 2 = (k : ℝ)⁻¹ := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul hk_pos.le]
      norm_num [Real.rpow_neg_one]
    calc (k : ℝ) * ε ^ 2
        ≤ (k : ℝ) * (c ^ 2 * ((k : ℝ) ^ (-(1 / 2 : ℝ))) ^ 2) := by
          rw [← mul_pow]; exact mul_le_mul_of_nonneg_left hsq hk_pos.le
      _ = (k : ℝ) * (k : ℝ)⁻¹ * c ^ 2 := by rw [hr2]; ring
      _ = c ^ 2 := by rw [mul_inv_cancel₀ hk_pos.ne', one_mul]
  -- Transport packing `P` along `hs_eq : (k : ℝ) + ε = s`.
  let P' : Packing (Fin (k ^ 2 + m)) ((k : ℝ) + ε) ((k : ℝ) + ε) := hs_eq.symm ▸ P
  have hs' : 0 ≤ (k : ℝ) + ε := by positivity
  let X := smallSlitEnergy P' ε
  let Z := largeSlitEnergy P' ε
  let Y := nonSlitWaste P' ε
  let E := P'.waste
  have hX : 0 ≤ X := smallSlitEnergy_nonneg P' ε
  have hZ : 0 ≤ Z := largeSlitEnergy_nonneg P' ε
  have hY : 0 ≤ Y := ENNReal.toReal_nonneg
  have hE : 0 ≤ E := P'.waste_nonneg hs' hs'
  have hA_eq : P'.angularEnergy = X + Z := angularEnergy_eq_small_add_large P' ε
  have hE_le : E ≤ 3 * (k : ℝ) * ε := by
    dsimp only [E, Packing.waste]
    simp only [Fintype.card_fin]
    push_cast
    nlinarith
  have hY_le_E : Y ≤ E := by
    dsimp only [Y, nonSlitWaste]
    rw [measureReal_def, ← ENNReal.toReal_ofReal hE, ← P'.volume_uncovered hs']
    exact ENNReal.toReal_mono (by rw [P'.volume_uncovered hs']; exact ENNReal.ofReal_ne_top)
      (measure_mono sdiff_subset)
  -- Step 1: Global balance `m + Y ≤ 8 ε (X + Z)` and Sobolev `Z ≤ C₂ Y^2` give `Y ≤ 16 ε X`.
  have hbal : (m : ℝ) + Y ≤ 8 * ε * (X + Z) := by
    rw [← hA_eq]
    exact extra_add_nonSlitWaste_le_angularEnergy hε_nn hε_half P'
  have hsob_Z : Z ≤ C₂ * Y ^ 2 := hsob _ P' hs' hs' hε_nn hε_le_ε₁
  have h8εZ : 8 * ε * Z ≤ Y / 2 := by
    have h1 : 8 * ε * Z ≤ 8 * C₂ * ε * E * Y := by
      calc 8 * ε * Z ≤ 8 * ε * (C₂ * Y ^ 2) := mul_le_mul_of_nonneg_left hsob_Z (by positivity)
        _ = 8 * C₂ * ε * Y * Y := by ring
        _ ≤ 8 * C₂ * ε * E * Y := by gcongr
    have h2 : 8 * C₂ * ε * E ≤ 24 * C₂ * ((k : ℝ) * ε ^ 2) := by
      have := mul_le_mul_of_nonneg_left hE_le (show 0 ≤ 8 * C₂ * ε by positivity)
      linarith
    have h3 : 24 * C₂ * ((k : ℝ) * ε ^ 2) ≤ 1 / 2 := by
      have h3a : 24 * C₂ * ((k : ℝ) * ε ^ 2) ≤ 24 * C₂ * (1 / (48 * C₂)) :=
        mul_le_mul_of_nonneg_left (hke2.trans hc2_sq) (by positivity)
      have h3b : 24 * C₂ * (1 / (48 * C₂)) = 1 / 2 := by field_simp [hC₂.ne']; ring
      linarith
    calc 8 * ε * Z ≤ 8 * C₂ * ε * E * Y := h1
      _ ≤ (1 / 2) * Y := mul_le_mul_of_nonneg_right (h2.trans h3) hY
      _ = Y / 2 := by ring
  have hY_le_X : Y ≤ 16 * ε * X := by linarith
  have hm_le_X : (m : ℝ) ≤ 8 * ε * X := by linarith
  -- Step 2: Coarse energy `X ≤ C₅ E^2` + `Y ≤ 16 ε X` gives `Z ≤ 2304 C₂ C₅ c^4 X`.
  have hX_coarse : X ≤ 9 * C₅ * (k : ℝ) ^ 2 * ε ^ 2 := by
    have h1 : X ≤ P'.angularEnergy := by linarith
    have h2 : P'.angularEnergy ≤ C₅ * E ^ 2 := hcoarse _ P' hs' hs'
    have h3 : E ^ 2 ≤ (3 * (k : ℝ) * ε) ^ 2 := pow_le_pow_left₀ hE hE_le 2
    calc X ≤ C₅ * E ^ 2 := h1.trans h2
      _ ≤ C₅ * (3 * (k : ℝ) * ε) ^ 2 := mul_le_mul_of_nonneg_left h3 hC₅.le
      _ = 9 * C₅ * (k : ℝ) ^ 2 * ε ^ 2 := by ring
  have hZ_le_X : Z ≤ (2304 * C₂ * C₅ * c ^ 4) * X := by
    have hY2 : Y ^ 2 ≤ (16 * ε * X) ^ 2 := pow_le_pow_left₀ hY hY_le_X 2
    calc Z ≤ C₂ * Y ^ 2 := hsob_Z
      _ ≤ C₂ * (16 * ε * X) ^ 2 := mul_le_mul_of_nonneg_left hY2 hC₂.le
      _ = 256 * C₂ * ε ^ 2 * X * X := by ring
      _ ≤ 256 * C₂ * ε ^ 2 * (9 * C₅ * (k : ℝ) ^ 2 * ε ^ 2) * X := by gcongr
      _ = 2304 * C₂ * C₅ * ((k : ℝ) * ε ^ 2) ^ 2 * X := by ring
      _ ≤ 2304 * C₂ * C₅ * (c ^ 2) ^ 2 * X := by gcongr
      _ = (2304 * C₂ * C₅ * c ^ 4) * X := by ring
  -- Step 3: Absorb `s ε^2 X` and `Z` into the LHS of Equation (7).
  have hfour_X : X ≤ C₄ * (ε ^ 2 + E + ((k : ℝ) + ε) * ε ^ 2 * (E + (X + Z)) + Z) := by
    rw [← hA_eq]
    exact hfour P' hε_nn hε_cut
  have hs_ε2 : ((k : ℝ) + ε) * ε ^ 2 ≤ 2 * c ^ 2 := by
    have : ((k : ℝ) + ε) * ε ^ 2 ≤ 2 * ((k : ℝ) * ε ^ 2) := by nlinarith
    linarith
  have h2c2_le1 : 2 * c ^ 2 ≤ 1 := by nlinarith only [hc, hc_half]
  have hcoeff_X : C₄ * (2 * c ^ 2) ≤ 1 / 4 := by
    have h1 : C₄ * (2 * c ^ 2) ≤ C₄ * (2 * (1 / (8 * C₄))) :=
      mul_le_mul_of_nonneg_left (by linarith) hC₄.le
    have h2 : C₄ * (2 * (1 / (8 * C₄))) = 1 / 4 := by field_simp [hC₄.ne']; ring
    linarith
  have hcoeff_Z : C₄ * (2 * (2304 * C₂ * C₅ * c ^ 4)) ≤ 1 / 4 := by
    have h1 : C₄ * (2 * (2304 * C₂ * C₅ * c ^ 4)) ≤
        C₄ * (2 * (2304 * C₂ * C₅ * (1 / (4 * C₄ * 4608 * C₂ * C₅)))) :=
      mul_le_mul_of_nonneg_left
        (mul_le_mul_of_nonneg_left
          (mul_le_mul_of_nonneg_left hc3b (by positivity)) (by norm_num)) hC₄.le
    have h2 : C₄ * (2 * (2304 * C₂ * C₅ * (1 / (4 * C₄ * 4608 * C₂ * C₅)))) = 1 / 4 := by
      field_simp [hC₄.ne', hC₂.ne', hC₅.ne']
      ring
    linarith
  have hterm_E : ((k : ℝ) + ε) * ε ^ 2 * E ≤ E := by
    have h1 : ((k : ℝ) + ε) * ε ^ 2 ≤ 1 := hs_ε2.trans h2c2_le1
    exact mul_le_of_le_one_left hE h1
  have hterm_X : C₄ * (((k : ℝ) + ε) * ε ^ 2 * X) ≤ X / 4 := by
    calc C₄ * (((k : ℝ) + ε) * ε ^ 2 * X)
        ≤ C₄ * (2 * c ^ 2 * X) := by gcongr
      _ = C₄ * (2 * c ^ 2) * X := by ring
      _ ≤ (1 / 4) * X := mul_le_mul_of_nonneg_right hcoeff_X hX
      _ = X / 4 := by ring
  have hterm_Z : C₄ * (((k : ℝ) + ε) * ε ^ 2 * Z + Z) ≤ X / 4 := by
    have h1 : ((k : ℝ) + ε) * ε ^ 2 * Z + Z ≤ 2 * Z := by
      have : ((k : ℝ) + ε) * ε ^ 2 * Z ≤ 1 * Z :=
        mul_le_mul_of_nonneg_right (hs_ε2.trans h2c2_le1) hZ
      linarith
    calc C₄ * (((k : ℝ) + ε) * ε ^ 2 * Z + Z)
        ≤ C₄ * (2 * Z) := mul_le_mul_of_nonneg_left h1 hC₄.le
      _ ≤ C₄ * (2 * ((2304 * C₂ * C₅ * c ^ 4) * X)) := by gcongr
      _ = (C₄ * (2 * (2304 * C₂ * C₅ * c ^ 4))) * X := by ring
      _ ≤ (1 / 4) * X := mul_le_mul_of_nonneg_right hcoeff_Z hX
      _ = X / 4 := by ring
  have hX_lin : X ≤ 14 * C₄ * (k : ℝ) * ε := by
    have hε2_le : ε ^ 2 ≤ (k : ℝ) * ε := by nlinarith only [hε_nn, hε_half, hk1]
    have hexpand : X ≤ C₄ * (ε ^ 2 + 2 * E) + X / 4 + X / 4 := by
      have h := hfour_X
      have h1 : C₄ * (ε ^ 2 + E + ((k : ℝ) + ε) * ε ^ 2 * (E + (X + Z)) + Z) =
          C₄ * (ε ^ 2 + E + ((k : ℝ) + ε) * ε ^ 2 * E) +
          C₄ * (((k : ℝ) + ε) * ε ^ 2 * X) +
          C₄ * (((k : ℝ) + ε) * ε ^ 2 * Z + Z) := by ring
      rw [h1] at h
      have h2 : C₄ * (ε ^ 2 + E + ((k : ℝ) + ε) * ε ^ 2 * E) ≤ C₄ * (ε ^ 2 + 2 * E) :=
        mul_le_mul_of_nonneg_left (by linarith only [hterm_E]) hC₄.le
      linarith only [h, h2, hterm_X, hterm_Z]
    have h3 : C₄ * (ε ^ 2 + 2 * E) ≤ C₄ * (7 * (k : ℝ) * ε) :=
      mul_le_mul_of_nonneg_left (by linarith only [hε2_le, hE_le]) hC₄.le
    linarith only [hexpand, h3]
  -- Step 4: Contradiction with `1 ≤ m ≤ 8 ε X ≤ 112 C₄ k ε^2 ≤ 112 C₄ c^2 ≤ 1/2`.
  have hcontra : (1 : ℝ) ≤ 1 / 2 := by
    calc (1 : ℝ) ≤ (m : ℝ) := hm1
      _ ≤ 8 * ε * X := hm_le_X
      _ ≤ 8 * ε * (14 * C₄ * (k : ℝ) * ε) := mul_le_mul_of_nonneg_left hX_lin (by positivity)
      _ = 112 * C₄ * ((k : ℝ) * ε ^ 2) := by ring
      _ ≤ 112 * C₄ * (1 / (224 * C₄)) :=
          mul_le_mul_of_nonneg_left (hke2.trans hc4_sq) (by positivity)
      _ = 1 / 2 := by field_simp [hC₄.ne']; ring
  linarith

/-- **Theorem 3 (`k^2 + 1` statement):**
There exists a universal constant `c > 0` such that for all `k ≥ 1`,
```
  c * k ^ (-(1 / 2)) ≤ minimumSide (k ^ 2 + 1) - k.
``` -/
theorem exists_minimumSide_extra_sqrt :
    ∃ c : ℝ, 0 < c ∧ ∀ k : ℕ, 1 ≤ k →
      c * (k : ℝ) ^ (-(1 / 2 : ℝ)) ≤ minimumSide (k ^ 2 + 1) - (k : ℝ) := by
  obtain ⟨c, hc, h⟩ := exists_minimumSide_extra_sqrt_of_ge_one
  exact ⟨c, hc, fun k hk => h k 1 hk le_rfl⟩

/-- **Combined just-above-an-integer lower bound (Theorems 2 & 3):**
There exists a universal constant `c > 0` such that for all `1 ≤ m ≤ k`,
```
  c * max (k ^ (-(1 / 2))) (m ^ (3 / 8) * k ^ (-(5 / 8))) ≤ minimumSide (k ^ 2 + m) - k.
``` -/
theorem exists_minimumSide_extra_combined :
    ∃ c : ℝ, 0 < c ∧ ∀ k m : ℕ, 1 ≤ k → 1 ≤ m → m ≤ k →
      c * max ((k : ℝ) ^ (-(1 / 2 : ℝ))) ((m : ℝ) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (-(5 / 8 : ℝ))) ≤
        minimumSide (k ^ 2 + m) - (k : ℝ) := by
  obtain ⟨c1, hc1, h1⟩ := exists_minimumSide_extra_sqrt_of_ge_one
  obtain ⟨c2, hc2, h2⟩ := exists_minimumSide_extra_rigidity
  refine ⟨min c1 c2, lt_min hc1 hc2, fun k m hk hm hmk => ?_⟩
  have hmax : min c1 c2 * max ((k : ℝ) ^ (-(1 / 2 : ℝ)))
        ((m : ℝ) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (-(5 / 8 : ℝ))) =
      max (min c1 c2 * (k : ℝ) ^ (-(1 / 2 : ℝ)))
        (min c1 c2 * ((m : ℝ) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (-(5 / 8 : ℝ)))) :=
    mul_max_of_nonneg _ _ (le_of_lt (lt_min hc1 hc2))
  rw [hmax]
  refine max_le ?_ ?_
  · exact (mul_le_mul_of_nonneg_right (min_le_left ..)
      (Real.rpow_nonneg (Nat.cast_nonneg k) _)).trans (h1 k m hk hm)
  · have h2' : c2 * ((m : ℝ) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (-(5 / 8 : ℝ))) ≤
        minimumSide (k ^ 2 + m) - (k : ℝ) := by
      rw [← mul_assoc]; exact h2 hk hm hmk
    exact (mul_le_mul_of_nonneg_right (min_le_right ..)
      (mul_nonneg (Real.rpow_nonneg (Nat.cast_nonneg m) _)
        (Real.rpow_nonneg (Nat.cast_nonneg k) _))).trans h2'

/-- **Exact-value corollary (grid optimality just above every integer):**
There exists a universal constant `c > 0` such that for every integer `k ≥ 1` and every side length
`x` with `k ≤ x < k + c * k ^ (-(1 / 2))`,
- no packing of `k ^ 2 + 1` unit squares fits in `[0, x]²`,
- `packingNumber x x = k ^ 2` (the `k × k` axis-parallel grid is optimal), and
- `minimumWaste x = x ^ 2 - k ^ 2`. -/
theorem exists_packingNumber_eq_sq_just_above_int :
    ∃ c : ℝ, 0 < c ∧ ∀ k : ℕ, 1 ≤ k → ∀ x : ℝ,
      (k : ℝ) ≤ x → x < (k : ℝ) + c * (k : ℝ) ^ (-(1 / 2 : ℝ)) →
      ¬ Nonempty (Packing (Fin (k ^ 2 + 1)) x x) ∧
      packingNumber x x = k ^ 2 ∧
      minimumWaste x = x ^ 2 - (k : ℝ) ^ 2 := by
  obtain ⟨c, hc, h⟩ := exists_minimumSide_extra_sqrt
  refine ⟨c, hc, fun k hk x hkx hx => ?_⟩
  have hx0 : 0 ≤ x := (Nat.cast_nonneg k).trans hkx
  have hnot : ¬ Nonempty (Packing (Fin (k ^ 2 + 1)) x x) := by
    intro hpack
    have hle : minimumSide (k ^ 2 + 1) ≤ x := minimumSide_le_iff.mpr ⟨hx0, hpack⟩
    linarith [h k hk]
  have hle_sq : packingNumber x x ≤ k ^ 2 := by
    by_contra hgt
    push Not at hgt
    exact hnot ((nonempty_packing_iff hx0 hx0).mpr hgt)
  have hge_sq : k ^ 2 ≤ packingNumber x x := by
    have h1 := packingNumber_mono hx0 hx0 hkx hkx
    simpa [packingNumber_integer_rect, sq] using h1
  have hnum : packingNumber x x = k ^ 2 := le_antisymm hle_sq hge_sq
  refine ⟨hnot, hnum, ?_⟩
  simp [minimumWaste, hnum, sq]

end AboveInt
