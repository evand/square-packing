module

public import AboveInt.SlitStability
public import SquarePacking.Geometry.RealExteriorGrid
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.FDeriv.Mul
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.MeasureTheory.Group.Integral
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Covered-only smoothing and slit-immune Sobolev energy bound

Using Lemma 3.1 (`exists_slit_orientation_stability`), we smooth the thresholded inclination
`slitInclination ε` by dividing its convolution by the covered-mass convolution
`covMass tile p = (φ * 1_C)(p)` (regularized smoothly below `1/4`). Where `covMass ≥ 1/2`,
subtracting a nearby tile value `r` cancels the uncovered set `U` identically — including the
entire periodic `ε`-slit set `slitSet ε` — so the gradient is bounded pointwise by a universal
constant times the non-slit local waste `localWaste (U \ slitSet ε) 10 p`. Where `covMass < 1/2`,
the non-slit local waste is bounded below by an absolute positive constant for small `ε`.

Applying the 2D FTC Sobolev inequality `integral_sq_le_sq_integral_gradient` yields the
slit-immune quadratic energy bound
```
  largeSlitEnergy P ε ≤ C₂ * (nonSlitWaste P ε) ^ 2
```
for all `0 ≤ ε ≤ ε₁`.
-/

@[expose] public section
noncomputable section

open Set Filter MeasureTheory
open scoped ContDiff ENNReal Topology

namespace AboveInt

open SquarePacking

/-- Angular energy carried by tiles whose inclination exceeds `2 * slitThresholdConst * ε`. -/
def largeSlitEnergy {ι : Type*} [Fintype ι] {a b : ℝ} (P : Packing ι a b) (ε : ℝ) : ℝ :=
  ∑ i, if 2 * slitThresholdConst * ε ≤ (P.tile i).inclination then
    (P.tile i).inclination ^ 2 else 0

theorem largeSlitEnergy_nonneg {ι : Type*} [Fintype ι] {a b : ℝ} (P : Packing ι a b) (ε : ℝ) :
    0 ≤ largeSlitEnergy P ε :=
  Finset.sum_nonneg fun _ _ => by split_ifs <;> positivity

theorem largeSlitEnergy_le_angularEnergy {ι : Type*} [Fintype ι] {a b : ℝ} (P : Packing ι a b)
    (ε : ℝ) :
    largeSlitEnergy P ε ≤ P.angularEnergy :=
  Finset.sum_le_sum fun _ _ => by split_ifs <;> [exact le_rfl; exact sq_nonneg _]

/-! ## Section 1: Smooth cutoff reciprocal -/

/-- Smooth bump centered at `1`, identically `1` on `[3/8, 13/8]` and `0` outside `(1/4, 7/4)`. -/
private def massCutoff : ContDiffBump (1 : ℝ) := ⟨5 / 8, 3 / 4, by norm_num, by norm_num⟩

/-- Smooth regularized reciprocal equal to `t⁻¹` on `[1/2, 1]` and `0` on `(-∞, 1/4)`. -/
private def invSmooth (t : ℝ) : ℝ :=
  if t ≤ 1 / 8 then 0 else massCutoff t / t

private theorem invSmooth_nonneg (t : ℝ) : 0 ≤ invSmooth t := by
  unfold invSmooth
  split_ifs with h
  · exact le_rfl
  · exact div_nonneg massCutoff.nonneg (by linarith)

private theorem invSmooth_eq_inv_near {t : ℝ} (hlo : 3 / 8 < t) (hhi : t < 13 / 8) :
    invSmooth t = t⁻¹ := by
  unfold invSmooth
  rw [ite_eq_right (by linarith)]
  have hmem : t ∈ Metric.closedBall (1 : ℝ) massCutoff.rIn := by
    rw [Metric.mem_closedBall, Real.dist_eq, abs_le]
    change -(5 / 8 : ℝ) ≤ t - 1 ∧ t - 1 ≤ 5 / 8
    exact ⟨by linarith, by linarith⟩
  rw [massCutoff.one_of_mem_closedBall hmem, one_div]

private theorem invSmooth_eq_zero {t : ℝ} (ht : t < 1 / 4) : invSmooth t = 0 := by
  unfold invSmooth
  split_ifs with h
  · rfl
  · have hout : massCutoff.rOut ≤ dist t 1 := by
      rw [Real.dist_eq]
      change (3 / 4 : ℝ) ≤ |t - 1|
      rw [abs_of_neg (by linarith)]
      linarith
    rw [massCutoff.zero_of_le_dist hout, zero_div]

private theorem contDiff_invSmooth : ContDiff ℝ ∞ invSmooth := by
  rw [contDiff_iff_contDiffAt]
  intro t
  by_cases h : t < 1 / 4
  · refine (contDiffAt_const (c := (0 : ℝ))).congr_of_eventuallyEq ?_
    filter_upwards [Iio_mem_nhds h] with s hs
    exact invSmooth_eq_zero hs
  · have hpos : (1 / 8 : ℝ) < t := by linarith
    refine (massCutoff.contDiff.contDiffAt.div contDiffAt_id
      (show (id : ℝ → ℝ) t ≠ 0 by simp; linarith)).congr_of_eventuallyEq ?_
    filter_upwards [Ioi_mem_nhds hpos] with s hs
    unfold invSmooth
    rw [ite_eq_right (not_le.mpr hs)]
    rfl

private theorem hasCompactSupport_invSmooth : HasCompactSupport invSmooth := by
  refine massCutoff.hasCompactSupport.mono ?_
  intro t ht
  simp only [Function.mem_support] at ht ⊢
  intro h0
  apply ht
  unfold invSmooth
  split_ifs <;> simp [h0]

private theorem hasDerivAt_invSmooth_of_mem {t : ℝ} (hlo : 1 / 2 ≤ t) (hhi : t ≤ 1) :
    HasDerivAt invSmooth (-(t ^ 2)⁻¹) t := by
  have heq : invSmooth =ᶠ[𝓝 t] fun s : ℝ => s⁻¹ := by
    filter_upwards [Ioo_mem_nhds (by linarith : (3 / 8 : ℝ) < t) (by linarith : t < 13 / 8)]
      with s hs
    exact invSmooth_eq_inv_near hs.1 hs.2
  exact (hasDerivAt_inv (by linarith : t ≠ 0)).congr_of_eventuallyEq heq

private theorem exists_invSmooth_bounds :
    ∃ M : ℝ, 0 ≤ M ∧ ∀ t : ℝ, |invSmooth t| ≤ M ∧ |deriv invSmooth t| ≤ M := by
  obtain ⟨M1, hM1⟩ := hasCompactSupport_invSmooth.exists_bound_of_continuous
    contDiff_invSmooth.continuous
  obtain ⟨M2, hM2⟩ := hasCompactSupport_invSmooth.deriv.exists_bound_of_continuous
    (contDiff_invSmooth.continuous_deriv (by simp))
  refine ⟨max 0 (max M1 M2), le_max_left .., fun t => ⟨?_, ?_⟩⟩
  · have := hM1 t; rw [Real.norm_eq_abs] at this
    exact this.trans ((le_max_left ..).trans (le_max_right ..))
  · have := hM2 t; rw [Real.norm_eq_abs] at this
    exact this.trans ((le_max_right ..).trans (le_max_right ..))

/-! ## Section 2: Covered-only smoothed inclination field and its gradient -/

/-- Convolution of the indicator of the covered region with `orientationKernel`. -/
private def covMass {ι : Type*} (tile : ι → UnitSquare) : Point → ℝ :=
  averagedTileField tile (fun _ => (1 : ℝ))

/-- Convolution of `slitInclination ε` (zero off tiles) with `orientationKernel`. -/
private def numField {ι : Type*} (tile : ι → UnitSquare) (ε : ℝ) : Point → ℝ :=
  averagedTileField tile (fun i => slitInclination ε (tile i))

/-- Covered-only regularized thresholded inclination field. -/
private def slitSmoothed {ι : Type*} (tile : ι → UnitSquare) (ε : ℝ) (p : Point) : ℝ :=
  numField tile ε p * invSmooth (covMass tile p)

private theorem covMass_bounds {ι : Type*} (tile : ι → UnitSquare)
    (hd : Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile) (p : Point) :
    0 ≤ covMass tile p ∧ covMass tile p ≤ 1 := by
  have hraw (x : Point) : 0 ≤ tileField tile (fun _ => (1 : ℝ)) x ∧
      tileField tile (fun _ => (1 : ℝ)) x ≤ 1 := by
    by_cases h : ∃ i, x ∈ (tile i).openTile
    · obtain ⟨i, hi⟩ := h
      rw [tileField_of_mem tile hd _ hi]; exact ⟨zero_le_one, le_rfl⟩
    · rw [tileField_of_outside tile _ (not_exists.mp h)]; exact ⟨le_rfl, zero_le_one⟩
  have hint := integrable_kernel_mul_tileField tile hd (fun _ => (1 : ℝ)) zero_le_one
    (fun _ => by norm_num) p
  rw [covMass, averagedTileField_eq]
  constructor
  · exact integral_nonneg fun x => mul_nonneg (orientationKernel_nonneg _) (hraw x).1
  · calc ∫ x, orientationKernel (p - x) * tileField tile (fun _ => (1 : ℝ)) x
        ≤ ∫ x, orientationKernel (p - x) := integral_mono hint (integrable_orientationKernel_sub p)
            fun x => mul_le_of_le_one_right (orientationKernel_nonneg _) (hraw x).2
      _ = 1 := integral_orientationKernel_sub p

private theorem numField_bounds {ι : Type*} (tile : ι → UnitSquare)
    (hd : Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile)
    {ε : ℝ} (hε : 0 ≤ ε) (p : Point) :
    0 ≤ numField tile ε p ∧ numField tile ε p ≤ Real.pi / 4 := by
  have hraw (x : Point) : 0 ≤ tileField tile (fun i => slitInclination ε (tile i)) x ∧
      tileField tile (fun i => slitInclination ε (tile i)) x ≤ Real.pi / 4 := by
    by_cases h : ∃ i, x ∈ (tile i).openTile
    · obtain ⟨i, hi⟩ := h
      rw [tileField_of_mem tile hd _ hi]
      exact ⟨slitInclination_nonneg ε _, slitInclination_le_pi_div_four hε _⟩
    · rw [tileField_of_outside tile _ (not_exists.mp h)]
      exact ⟨le_rfl, by positivity⟩
  have hint := integrable_kernel_mul_tileField tile hd (fun i => slitInclination ε (tile i))
    (B := Real.pi / 4) (by positivity) (fun i => by
      rw [abs_of_nonneg (slitInclination_nonneg ε _)]
      exact slitInclination_le_pi_div_four hε _) p
  rw [numField, averagedTileField_eq]
  constructor
  · exact integral_nonneg fun x => mul_nonneg (orientationKernel_nonneg _) (hraw x).1
  · calc ∫ x, orientationKernel (p - x) * tileField tile (fun i => slitInclination ε (tile i)) x
        ≤ ∫ x, orientationKernel (p - x) * (Real.pi / 4) :=
          integral_mono hint ((integrable_orientationKernel_sub p).mul_const _) fun x =>
            mul_le_mul_of_nonneg_left (hraw x).2 (orientationKernel_nonneg _)
      _ = Real.pi / 4 := by rw [integral_mul_const, integral_orientationKernel_sub, one_mul]

private theorem slitSmoothed_nonneg {ι : Type*} (tile : ι → UnitSquare)
    (hd : Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile)
    {ε : ℝ} (hε : 0 ≤ ε) (p : Point) :
    0 ≤ slitSmoothed tile ε p :=
  mul_nonneg (numField_bounds tile hd hε p).1 (invSmooth_nonneg _)

private theorem contDiff_covMass {ι : Type*} (tile : ι → UnitSquare)
    (hd : Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile) :
    ContDiff ℝ ∞ (covMass tile) :=
  contDiff_averagedTileField tile hd _ zero_le_one (fun _ => by norm_num)

private theorem contDiff_numField {ι : Type*} (tile : ι → UnitSquare)
    (hd : Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile)
    {ε : ℝ} (hε : 0 ≤ ε) :
    ContDiff ℝ ∞ (numField tile ε) :=
  contDiff_averagedTileField tile hd _ (B := Real.pi / 4) (by positivity) fun i => by
    rw [abs_of_nonneg (slitInclination_nonneg ε _)]
    exact slitInclination_le_pi_div_four hε _

private theorem contDiff_slitSmoothed {ι : Type*} (tile : ι → UnitSquare)
    (hd : Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile)
    {ε : ℝ} (hε : 0 ≤ ε) :
    ContDiff ℝ ∞ (slitSmoothed tile ε) :=
  (contDiff_numField tile hd hε).mul (contDiff_invSmooth.comp (contDiff_covMass tile hd))

private theorem hasCompactSupport_slitSmoothed {ι : Type*} (tile : ι → UnitSquare)
    (hd : Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile)
    {ε : ℝ} (hε : 0 ≤ ε) {K : Set Point} (hK : IsCompact K)
    (htilt : ∀ i, (tile i).inclination ≠ 0 → (tile i).openTile ⊆ K) :
    HasCompactSupport (slitSmoothed tile ε) := by
  have hnum : HasCompactSupport (numField tile ε) := by
    apply HasCompactSupport.convolution _ _ hasCompactSupport_orientationKernel
    apply exists_compact_iff_hasCompactSupport.mp ⟨K, hK, ?_⟩
    intro x hx
    by_cases h : ∃ i, x ∈ (tile i).openTile
    · obtain ⟨i, hi⟩ := h
      rw [tileField_of_mem tile hd _ hi]
      have h0 : (tile i).inclination = 0 := by by_contra hn; exact hx (htilt i hn hi)
      exact le_antisymm
        ((slitInclination_le_inclination hε _).trans_eq h0)
        (slitInclination_nonneg ε _)
    · exact tileField_of_outside tile _ (not_exists.mp h)
  exact hnum.mul_right

private theorem fderiv_averagedTileField_apply {ι : Type*} (tile : ι → UnitSquare)
    (hd : Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile)
    (weight : ι → ℝ) {B : ℝ} (hB : 0 ≤ B) (hb : ∀ i, |weight i| ≤ B) (p v : Point) :
    fderiv ℝ (averagedTileField tile weight) p v =
      ∫ x, fderiv ℝ orientationKernel (p - x) v * tileField tile weight x := by
  let : (volume : Measure Point).IsAddLeftInvariant := by
    rw [Measure.volume_eq_prod]
    infer_instance
  have hcont_d : Continuous (fderiv ℝ orientationKernel) :=
    contDiff_orientationKernel.continuous_fderiv (by simp)
  have hu := locallyIntegrable_tileField tile hd weight hB hb
  have hd_conv := HasCompactSupport.hasFDerivAt_convolution_right (ContinuousLinearMap.mul ℝ ℝ)
    hasCompactSupport_orientationKernel hu (contDiff_orientationKernel.of_le (by simp)) p
  rw [averagedTileField, hd_conv.fderiv,
    convolution_precompR_apply _ hu (hasCompactSupport_orientationKernel.fderiv ℝ) hcont_d p v]
  exact integral_congr_ae (Eventually.of_forall fun _ => mul_comm _ _)

private theorem support_fderiv_kernel_sub (p v : Point) :
    Function.support (fun x => fderiv ℝ orientationKernel (p - x) v) ⊆ disk p 3 := by
  intro x hx
  apply support_orientationKernel_sub p
  intro hz
  change orientationKernel (p - x) = 0 at hz
  have hmin : IsLocalMin orientationKernel (p - x) :=
    Eventually.of_forall fun y => hz.le.trans (orientationKernel_nonneg y)
  exact hx (congrArg (fun L : Point →L[ℝ] ℝ => L v) hmin.fderiv_eq_zero)

private theorem integrable_fderiv_kernel_sub (p : Point) :
    Integrable (fun x => ‖fderiv ℝ orientationKernel (p - x)‖) := by
  rw [Measure.volume_eq_prod]
  exact (((contDiff_orientationKernel.continuous_fderiv (by simp)).integrable_of_hasCompactSupport
    (hasCompactSupport_orientationKernel.fderiv ℝ)
    (μ := (volume : Measure ℝ).prod volume)).norm.comp_sub_left p)

private theorem norm_fderiv_averagedTileField_le_const {ι : Type*} (tile : ι → UnitSquare)
    (hd : Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile)
    (weight : ι → ℝ) {B : ℝ} (hB : 0 ≤ B) (hb : ∀ i, |weight i| ≤ B) (p v : Point)
    (hv : ‖v‖ = 1) :
    |fderiv ℝ (averagedTileField tile weight) p v| ≤
      (∫ x, ‖fderiv ℝ orientationKernel x‖) * B := by
  rw [fderiv_averagedTileField_apply tile hd weight hB hb p v]
  have hshift := integrable_fderiv_kernel_sub p
  have hmaj (x : Point) : |fderiv ℝ orientationKernel (p - x) v| ≤
      ‖fderiv ℝ orientationKernel (p - x)‖ := by
    simpa only [hv, mul_one, Real.norm_eq_abs] using
      (fderiv ℝ orientationKernel (p - x)).le_opNorm v
  have hκ : Integrable (fun x => fderiv ℝ orientationKernel (p - x) v) :=
    hshift.mono' (((contDiff_orientationKernel.continuous_fderiv (by simp)).comp
      (continuous_const.sub continuous_id)).clm_apply continuous_const).aestronglyMeasurable
      (Eventually.of_forall hmaj)
  have hint := hκ.mul_bdd (measurable_tileField tile hd weight).aestronglyMeasurable
    (Eventually.of_forall (abs_tileField_le tile hd weight hB hb))
  calc |∫ x, fderiv ℝ orientationKernel (p - x) v * tileField tile weight x|
      ≤ ∫ x, |fderiv ℝ orientationKernel (p - x) v * tileField tile weight x| :=
        abs_integral_le_integral_abs
    _ ≤ ∫ x, ‖fderiv ℝ orientationKernel (p - x)‖ * B :=
        integral_mono hint.abs (hshift.mul_const B) fun x => by
          rw [abs_mul]
          exact mul_le_mul (hmaj x) (abs_tileField_le tile hd weight hB hb x)
            (abs_nonneg _) (norm_nonneg _)
    _ = (∫ x, ‖fderiv ℝ orientationKernel x‖) * B := by
        rw [integral_mul_const, Measure.volume_eq_prod,
          integral_sub_left_eq_self (fun x => ‖fderiv ℝ orientationKernel x‖) _ p]

/-- **Covered-only difference bound:** For any test `κ` supported in `disk p 3`, subtracting
`r * 1_C` from `tileField tile weight` eliminates the uncovered set identically, so only
tile-to-tile oscillation inside `disk p 4` contributes. -/
private theorem covered_diff_integral_le {ι : Type*} (tile : ι → UnitSquare)
    (hd : Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile)
    (weight : ι → ℝ) {B : ℝ} (hB : 0 ≤ B) (hb : ∀ i, |weight i| ≤ B)
    (p : Point) {κ : Point → ℝ} (hκ : Integrable κ) (hsupp : Function.support κ ⊆ disk p 3)
    {r e : ℝ} (he : 0 ≤ e)
    (hnear : ∀ i, (disk p 4 ∩ (tile i).closedTile).Nonempty → |weight i - r| ≤ e) :
    |∫ x, κ x * (tileField tile weight x - r * tileField tile (fun _ => (1 : ℝ)) x)| ≤
      (∫ x, |κ x|) * e := by
  have hint : Integrable (fun x =>
      κ x * (tileField tile weight x - r * tileField tile (fun _ => (1 : ℝ)) x)) :=
    hκ.mul_bdd (c := B + |r|)
      ((measurable_tileField tile hd weight).sub
        (measurable_const.mul (measurable_tileField tile hd _))).aestronglyMeasurable
      (Eventually.of_forall fun x => (abs_sub _ _).trans (add_le_add
        (abs_tileField_le tile hd weight hB hb x)
        (by
          rw [abs_mul]
          exact mul_le_of_le_one_right (abs_nonneg _)
            (abs_tileField_le tile hd _ zero_le_one (fun _ => by norm_num) x))))
  calc |∫ x, κ x * (tileField tile weight x - r * tileField tile (fun _ => (1 : ℝ)) x)|
      ≤ ∫ x, |κ x * (tileField tile weight x - r * tileField tile (fun _ => (1 : ℝ)) x)| :=
        abs_integral_le_integral_abs
    _ ≤ ∫ x, |κ x| * e := integral_mono hint.abs (hκ.abs.mul_const e) fun x => by
        by_cases hk : κ x = 0
        · simp [hk]
        · have hx3 : x ∈ disk p 3 := hsupp (show x ∈ Function.support κ from hk)
          rw [abs_mul]
          by_cases hcov : ∃ i, x ∈ (tile i).openTile
          · obtain ⟨i, hi⟩ := hcov
            rw [tileField_of_mem tile hd weight hi, tileField_of_mem tile hd _ hi, mul_one]
            exact mul_le_mul_of_nonneg_left
              (hnear i ⟨x, disk_mono p (by norm_num) hx3, (tile i).openTile_subset_closedTile hi⟩)
              (abs_nonneg _)
          · push Not at hcov
            rw [tileField_of_outside tile weight hcov, tileField_of_outside tile _ hcov]
            simp only [mul_zero, sub_self, abs_zero, mul_zero]
            exact mul_nonneg (abs_nonneg _) he
    _ = (∫ x, |κ x|) * e := integral_mul_const e _

/-- `1 - covMass tile p` is controlled by `orientationKernelHeight * localWaste U 10 p`. -/
private theorem one_sub_covMass_le {ι : Type*} (tile : ι → UnitSquare)
    (hd : Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile) (p : Point) :
    1 - covMass tile p ≤
      orientationKernelHeight * (localWaste (⋃ i, (tile i).closedTile)ᶜ 10 p).toReal := by
  let : Countable ι := countable_tiles tile hd
  let S := disk p 10 ∩ (⋃ i, (tile i).closedTile)ᶜ
  have hS : MeasurableSet S := (measurableSet_disk p 10).inter
    (MeasurableSet.iUnion fun i => (tile i).isClosed_closedTile.measurableSet).compl
  have hpen : Integrable (S.indicator (fun _ => orientationKernelHeight)) volume :=
    (integrable_indicator_iff hS).mpr
      (integrableOn_const (show volume S ≠ ⊤ from localWaste_ne_top _ _ _))
  have hkern_le (z : Point) : orientationKernel z ≤ orientationKernelHeight :=
    div_le_div_of_nonneg_right orientationBump.le_one orientationBump.integral_pos.le
  have h1 := integrable_orientationKernel_sub p
  have h2 := integrable_kernel_mul_tileField tile hd (fun _ => (1 : ℝ)) zero_le_one
    (fun _ => by norm_num) p
  have hsub : 1 - covMass tile p = ∫ x, (orientationKernel (p - x) -
      orientationKernel (p - x) * tileField tile (fun _ => (1 : ℝ)) x) := by
    rw [integral_sub h1 h2, integral_orientationKernel_sub, covMass, averagedTileField_eq]
  rw [hsub]
  have hmaj : ∀ᵐ x ∂volume,
      orientationKernel (p - x) - orientationKernel (p - x) * tileField tile (fun _ => 1) x ≤
        S.indicator (fun _ => orientationKernelHeight) x := by
    filter_upwards [ae_openTile_or_uncovered tile] with x hx
    rcases hx with ⟨i, hi⟩ | hu
    · rw [tileField_of_mem tile hd _ hi, mul_one, sub_self]
      exact indicator_nonneg (fun _ _ => orientationKernelHeight_pos.le) x
    · have hnone (i : ι) : x ∉ (tile i).openTile := fun hi =>
        hu (mem_iUnion.mpr ⟨i, (tile i).openTile_subset_closedTile hi⟩)
      rw [tileField_of_outside tile _ hnone, mul_zero, sub_zero]
      by_cases hk : orientationKernel (p - x) = 0
      · rw [hk]; exact indicator_nonneg (fun _ _ => orientationKernelHeight_pos.le) x
      · have hxS : x ∈ S := ⟨disk_mono p (by norm_num) (support_orientationKernel_sub p hk), hu⟩
        rw [indicator_of_mem hxS]
        exact hkern_le (p - x)
  calc ∫ x, (orientationKernel (p - x) -
          orientationKernel (p - x) * tileField tile (fun _ => 1) x)
      ≤ ∫ x, S.indicator (fun _ => orientationKernelHeight) x :=
        integral_mono_ae (h1.sub h2) hpen hmaj
    _ = orientationKernelHeight * (localWaste (⋃ i, (tile i).closedTile)ᶜ 10 p).toReal := by
        rw [integral_indicator_const _ hS]
        simp only [measureReal_def, smul_eq_mul, S, localWaste, mul_comm]

/-- When `covMass tile p < 1/2` and `ε` is sufficiently small, the non-slit local waste is bounded
below by `1 / (4 * orientationKernelHeight)`. -/
private theorem low_covMass_nonSlit_lower {ι : Type*} (tile : ι → UnitSquare)
    (hd : Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile)
    {ε : ℝ} (hε : 0 ≤ ε) (hε_sm : ε ≤ 1 / (4 * 880 * orientationKernelHeight))
    {p : Point} (hlow : covMass tile p < 1 / 2) :
    1 / (4 * orientationKernelHeight) ≤
      (localWaste ((⋃ i, (tile i).closedTile)ᶜ \ slitSet ε) 10 p).toReal := by
  let U := (⋃ i, (tile i).closedTile)ᶜ
  have hsub : disk p 10 ∩ U ⊆ (disk p 10 ∩ (U \ slitSet ε)) ∪ (disk p 10 ∩ slitSet ε) := by
    intro x ⟨hxD, hxU⟩
    by_cases hs : x ∈ slitSet ε
    · exact Or.inr ⟨hxD, hs⟩
    · exact Or.inl ⟨hxD, hxU, hs⟩
  have hle_enn : localWaste U 10 p ≤
      localWaste (U \ slitSet ε) 10 p + ENNReal.ofReal (880 * ε) :=
    ((measure_mono hsub).trans (measure_union_le ..)).trans
      (add_le_add le_rfl (volume_disk_inter_slitSet_le p hε))
  have hfin : localWaste (U \ slitSet ε) 10 p + ENNReal.ofReal (880 * ε) ≠ ⊤ :=
    ENNReal.add_ne_top.mpr ⟨localWaste_ne_top _ _ _, ENNReal.ofReal_ne_top⟩
  have hle : (localWaste U 10 p).toReal ≤
      (localWaste (U \ slitSet ε) 10 p).toReal + 880 * ε := by
    have h1 := ENNReal.toReal_mono hfin hle_enn
    rwa [ENNReal.toReal_add (localWaste_ne_top _ _ _) ENNReal.ofReal_ne_top,
      ENNReal.toReal_ofReal (by positivity)] at h1
  have hcov := one_sub_covMass_le tile hd p
  have hmul : orientationKernelHeight * (880 * ε) ≤ 1 / 4 := by
    have hpos := orientationKernelHeight_pos
    have h1 : ε * (4 * 880 * orientationKernelHeight) ≤ 1 :=
      (le_div_iff₀ (by positivity)).mp hε_sm
    linarith
  have hkey : 1 / 4 ≤ orientationKernelHeight * (localWaste (U \ slitSet ε) 10 p).toReal := by
    have h1 : orientationKernelHeight * (localWaste U 10 p).toReal ≤
        orientationKernelHeight * ((localWaste (U \ slitSet ε) 10 p).toReal + 880 * ε) :=
      mul_le_mul_of_nonneg_left hle orientationKernelHeight_pos.le
    linarith
  rw [div_le_iff₀ (by have := orientationKernelHeight_pos; positivity)]
  linarith

universe u

/-- Pointwise gradient bound for `slitSmoothed tile ε` in terms of non-slit local waste alone. -/
private theorem exists_slitSmoothed_gradient_bound :
    ∃ ε₁ Cg : ℝ, 0 < ε₁ ∧ 0 < Cg ∧
      ∀ (ι : Type u) (tile : ι → UnitSquare),
        (Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile) →
        ∀ {ε : ℝ}, 0 ≤ ε → ε ≤ ε₁ →
        ∀ p : Point,
          ‖physicalGradient (slitSmoothed tile ε) p‖ ≤
            Cg * (localWaste ((⋃ i, (tile i).closedTile)ᶜ \ slitSet ε) 10 p).toReal := by
  obtain ⟨ε₀, C₁, hε₀, hC₁, hstab⟩ := exists_slit_orientation_stability.{u}
  obtain ⟨M_inv, hMinv, hinv_bd⟩ := exists_invSmooth_bounds
  let A_ker := ∫ x, ‖fderiv ℝ orientationKernel x‖
  have hA_ker : 0 ≤ A_ker := integral_nonneg fun _ => norm_nonneg _
  let ε₁ := min ε₀ (1 / (4 * 880 * orientationKernelHeight))
  have hε₁ : 0 < ε₁ := lt_min hε₀ (by have := orientationKernelHeight_pos; positivity)
  let K_hi := 8 * A_ker * C₁
  let M_tot := A_ker * (Real.pi / 4) * M_inv + (Real.pi / 4) * M_inv * A_ker
  let K_lo := 4 * orientationKernelHeight * M_tot
  let Cg := 2 * (max K_hi K_lo + 1)
  have hKlo : 0 ≤ K_lo := by
    dsimp only [K_lo, M_tot]
    have := orientationKernelHeight_pos.le
    positivity
  have hCg : 0 < Cg := by
    have : 0 ≤ max K_hi K_lo := le_trans hKlo (le_max_right ..)
    dsimp only [Cg]; linarith
  refine ⟨ε₁, Cg, hε₁, hCg, ?_⟩
  intro ι tile hd ε hε hε_le p
  let wout := (localWaste ((⋃ i, (tile i).closedTile)ᶜ \ slitSet ε) 10 p).toReal
  have hwout : 0 ≤ wout := ENNReal.toReal_nonneg
  have hε₀_le : ε ≤ ε₀ := hε_le.trans (min_le_left ..)
  have hε_sm : ε ≤ 1 / (4 * 880 * orientationKernelHeight) := hε_le.trans (min_le_right ..)
  have hphys : ‖physicalGradient (slitSmoothed tile ε) p‖ ≤
      2 * ‖fderiv ℝ (slitSmoothed tile ε) p‖ := by
    have hv (v : Point) (hv : ‖v‖ = 1) :
        |fderiv ℝ (slitSmoothed tile ε) p v| ≤ ‖fderiv ℝ (slitSmoothed tile ε) p‖ := by
      simpa only [hv, mul_one, Real.norm_eq_abs] using
        (fderiv ℝ (slitSmoothed tile ε) p).le_opNorm v
    apply (Complex.norm_le_abs_re_add_abs_im _).trans
    change |fderiv ℝ (slitSmoothed tile ε) p (1, 0)| +
      |fderiv ℝ (slitSmoothed tile ε) p (0, 1)| ≤ 2 * ‖fderiv ℝ (slitSmoothed tile ε) p‖
    linarith [hv (1, 0) (by simp [Prod.norm_def]), hv (0, 1) (by simp [Prod.norm_def])]
  have hfd_le : ‖fderiv ℝ (slitSmoothed tile ε) p‖ ≤ (max K_hi K_lo + 1) * wout := by
    apply ContinuousLinearMap.opNorm_le_of_unit_norm (by
      have : 0 ≤ max K_hi K_lo := le_trans hKlo (le_max_right ..)
      positivity)
    intro v hv
    rw [Real.norm_eq_abs]
    have hdN := ((contDiff_numField tile hd hε).of_le (by simp)).differentiable_one p |>.hasFDerivAt
    have hdD := ((contDiff_covMass tile hd).of_le (by simp)).differentiable_one p |>.hasFDerivAt
    have hD_bd := covMass_bounds tile hd p
    have hN_bd := numField_bounds tile hd hε p
    by_cases hhi : 1 / 2 ≤ covMass tile p
    · -- High covered mass: `invSmooth = t⁻¹` near `covMass tile p`, so `U` cancels identically!
      have hex_tile : ∃ k : ι, (disk p 4 ∩ (tile k).closedTile).Nonempty := by
        by_contra hnone
        push Not at hnone
        have hD0 : covMass tile p = 0 := by
          rw [covMass, averagedTileField_eq]
          apply integral_eq_zero_of_ae (Eventually.of_forall fun x => ?_)
          by_cases hk : orientationKernel (p - x) = 0
          · simp [hk]
          · have hx3 : x ∈ disk p 3 := support_orientationKernel_sub p hk
            have hnot (i : ι) : x ∉ (tile i).openTile := fun hi =>
              Set.eq_empty_iff_forall_notMem.mp (hnone i) x
                ⟨disk_mono p (by norm_num) hx3, (tile i).openTile_subset_closedTile hi⟩
            simp [tileField_of_outside tile _ hnot]
        linarith
      obtain ⟨k, hk⟩ := hex_tile
      let r := slitInclination ε (tile k)
      let D := covMass tile p
      let N := numField tile ε p
      have hinv_eq : invSmooth D = D⁻¹ :=
        invSmooth_eq_inv_near (by linarith) (by linarith [hD_bd.2])
      have hinv_deriv : HasDerivAt invSmooth (-(D ^ 2)⁻¹) D :=
        hasDerivAt_invSmooth_of_mem hhi hD_bd.2
      have hprod := hdN.mul (hinv_deriv.comp_hasFDerivAt p hdD)
      have hfd_eq : fderiv ℝ (slitSmoothed tile ε) p v =
          (D * (fderiv ℝ (numField tile ε) p v - r * fderiv ℝ (covMass tile) p v) -
            (N - r * D) * fderiv ℝ (covMass tile) p v) / D ^ 2 := by
        have h1 : fderiv ℝ (slitSmoothed tile ε) p v =
            N * (-(D ^ 2)⁻¹ * fderiv ℝ (covMass tile) p v) +
              invSmooth D * fderiv ℝ (numField tile ε) p v := by
          have hfun : (numField tile ε * (invSmooth ∘ covMass tile)) = slitSmoothed tile ε := by
            funext x; rfl
          have := congrArg (fun L : Point →L[ℝ] ℝ => L v) hprod.fderiv
          rw [hfun] at this
          simpa [D, N, smul_eq_mul] using this
        rw [h1, hinv_eq]
        have hD0 : D ≠ 0 := by linarith
        field_simp [hD0]
        ring
      have hnear (i : ι) (hi : (disk p 4 ∩ (tile i).closedTile).Nonempty) :
          |slitInclination ε (tile i) - r| ≤ C₁ * wout :=
        hstab ι tile hd hε hε₀_le p i k hi hk
      have hNrD : |N - r * D| ≤ C₁ * wout := by
        have hsub_int : N - r * D =
            ∫ x, orientationKernel (p - x) *
              (tileField tile (fun i => slitInclination ε (tile i)) x -
                r * tileField tile (fun _ => (1 : ℝ)) x) := by
          dsimp only [N, D, numField, covMass]
          rw [averagedTileField_eq, averagedTileField_eq, ← integral_const_mul,
            ← integral_sub
              (integrable_kernel_mul_tileField tile hd _ (B := Real.pi / 4) (by positivity)
                (fun i => by
                  rw [abs_of_nonneg (slitInclination_nonneg ε _)]
                  exact slitInclination_le_pi_div_four hε _) p)
              ((integrable_kernel_mul_tileField tile hd _ zero_le_one
                (fun _ => by norm_num) p).const_mul r)]
          exact integral_congr_ae (Eventually.of_forall fun _ => by ring)
        rw [hsub_int]
        have hbd := covered_diff_integral_le tile hd (fun i => slitInclination ε (tile i))
          (B := Real.pi / 4) (by positivity)
          (fun i => by
            rw [abs_of_nonneg (slitInclination_nonneg ε _)]
            exact slitInclination_le_pi_div_four hε _)
          p (integrable_orientationKernel_sub p) (support_orientationKernel_sub p)
          (mul_nonneg hC₁.le hwout) hnear
        have h1 : (∫ x, |orientationKernel (p - x)|) = 1 := by
          simpa only [abs_of_nonneg (orientationKernel_nonneg _)] using
            integral_orientationKernel_sub p
        rwa [h1, one_mul] at hbd
      have hd_sub : |fderiv ℝ (numField tile ε) p v - r * fderiv ℝ (covMass tile) p v| ≤
          A_ker * (C₁ * wout) := by
        let κ (x : Point) := fderiv ℝ orientationKernel (p - x) v
        have hshift := integrable_fderiv_kernel_sub p
        have hmaj (x : Point) : |κ x| ≤ ‖fderiv ℝ orientationKernel (p - x)‖ := by
          simpa only [κ, hv, mul_one, Real.norm_eq_abs] using
            (fderiv ℝ orientationKernel (p - x)).le_opNorm v
        have hκ : Integrable κ := hshift.mono'
          (((contDiff_orientationKernel.continuous_fderiv (by simp)).comp
            (continuous_const.sub continuous_id)).clm_apply continuous_const).aestronglyMeasurable
          (Eventually.of_forall hmaj)
        have hL1 : (∫ x, |κ x|) ≤ A_ker := by
          refine (integral_mono hκ.abs hshift hmaj).trans_eq ?_
          rw [Measure.volume_eq_prod]
          exact integral_sub_left_eq_self (fun x => ‖fderiv ℝ orientationKernel x‖) _ p
        have hsub_int : fderiv ℝ (numField tile ε) p v - r * fderiv ℝ (covMass tile) p v =
            ∫ x, κ x * (tileField tile (fun i => slitInclination ε (tile i)) x -
              r * tileField tile (fun _ => (1 : ℝ)) x) := by
          rw [numField, covMass,
            fderiv_averagedTileField_apply tile hd _ (B := Real.pi / 4) (by positivity)
              (fun i => by
                rw [abs_of_nonneg (slitInclination_nonneg ε _)]
                exact slitInclination_le_pi_div_four hε _) p v,
            fderiv_averagedTileField_apply tile hd _ zero_le_one (fun _ => by norm_num) p v,
            ← integral_const_mul,
            ← integral_sub
              (hκ.mul_bdd (measurable_tileField tile hd _).aestronglyMeasurable
                (Eventually.of_forall (abs_tileField_le tile hd _ (B := Real.pi / 4) (by positivity)
                  (fun i => by
                    rw [abs_of_nonneg (slitInclination_nonneg ε _)]
                    exact slitInclination_le_pi_div_four hε _))))
              ((hκ.mul_bdd (measurable_tileField tile hd _).aestronglyMeasurable
                (Eventually.of_forall (abs_tileField_le tile hd _ zero_le_one
                  (fun _ => by norm_num)))).const_mul r)]
          exact integral_congr_ae (Eventually.of_forall fun _ => by dsimp [κ]; ring)
        rw [hsub_int]
        exact (covered_diff_integral_le tile hd (fun i => slitInclination ε (tile i))
          (B := Real.pi / 4) (by positivity)
          (fun i => by
            rw [abs_of_nonneg (slitInclination_nonneg ε _)]
            exact slitInclination_le_pi_div_four hε _)
          p hκ (support_fderiv_kernel_sub p v) (mul_nonneg hC₁.le hwout) hnear).trans
          (mul_le_mul_of_nonneg_right hL1 (mul_nonneg hC₁.le hwout))
      have hdD_le : |fderiv ℝ (covMass tile) p v| ≤ A_ker := by
        simpa only [covMass, mul_one] using norm_fderiv_averagedTileField_le_const tile hd
          (fun _ => (1 : ℝ)) zero_le_one (fun _ => by norm_num) p v hv
      rw [hfd_eq, abs_div, abs_of_pos (sq_pos_of_pos (by linarith : 0 < D))]
      have hnum_le : |D * (fderiv ℝ (numField tile ε) p v - r * fderiv ℝ (covMass tile) p v) -
          (N - r * D) * fderiv ℝ (covMass tile) p v| ≤ 2 * A_ker * C₁ * wout := by
        refine (abs_sub ..).trans ?_
        rw [abs_mul, abs_mul, abs_of_nonneg hD_bd.1]
        have h1 : D * |fderiv ℝ (numField tile ε) p v - r * fderiv ℝ (covMass tile) p v| ≤
            1 * (A_ker * (C₁ * wout)) :=
          mul_le_mul hD_bd.2 hd_sub (abs_nonneg _) zero_le_one
        have h2 : |N - r * D| * |fderiv ℝ (covMass tile) p v| ≤ (C₁ * wout) * A_ker :=
          mul_le_mul hNrD hdD_le (abs_nonneg _) (mul_nonneg hC₁.le hwout)
        linarith
      have hD2 : (1 / 4 : ℝ) ≤ D ^ 2 := by nlinarith
      have hdiv : |D * (fderiv ℝ (numField tile ε) p v - r * fderiv ℝ (covMass tile) p v) -
          (N - r * D) * fderiv ℝ (covMass tile) p v| / D ^ 2 ≤ K_hi * wout := by
        rw [div_le_iff₀ (by linarith : 0 < D ^ 2)]
        have : (1 / 4 : ℝ) * (K_hi * wout) ≤ D ^ 2 * (K_hi * wout) :=
          mul_le_mul_of_nonneg_right hD2 (by dsimp [K_hi]; positivity)
        dsimp only [K_hi] at this ⊢
        linarith
      exact hdiv.trans (mul_le_mul_of_nonneg_right
        ((le_max_left ..).trans (le_add_of_nonneg_right zero_le_one)) hwout)
    · -- Low covered mass: `wout ≥ 1 / (4 * orientationKernelHeight)`, while `|fderiv|` is bounded!
      push Not at hhi
      have hw_lb : 1 / (4 * orientationKernelHeight) ≤ wout :=
        low_covMass_nonSlit_lower tile hd hε hε_sm hhi
      have hinv_d : HasDerivAt invSmooth (deriv invSmooth (covMass tile p)) (covMass tile p) :=
        ((contDiff_invSmooth.of_le (by simp)).differentiable_one _).hasDerivAt
      have hprod := hdN.mul (hinv_d.comp_hasFDerivAt p hdD)
      have hfd_eq : fderiv ℝ (slitSmoothed tile ε) p v =
          numField tile ε p * (deriv invSmooth (covMass tile p) * fderiv ℝ (covMass tile) p v) +
            invSmooth (covMass tile p) * fderiv ℝ (numField tile ε) p v := by
        have hfun : (numField tile ε * (invSmooth ∘ covMass tile)) = slitSmoothed tile ε := by
          funext x; rfl
        have := congrArg (fun L : Point →L[ℝ] ℝ => L v) hprod.fderiv
        rw [hfun] at this
        simpa [smul_eq_mul] using this
      have hdD_le : |fderiv ℝ (covMass tile) p v| ≤ A_ker := by
        simpa only [covMass, mul_one] using norm_fderiv_averagedTileField_le_const tile hd
          (fun _ => (1 : ℝ)) zero_le_one (fun _ => by norm_num) p v hv
      have hdN_le : |fderiv ℝ (numField tile ε) p v| ≤ A_ker * (Real.pi / 4) :=
        norm_fderiv_averagedTileField_le_const tile hd (fun i => slitInclination ε (tile i))
          (B := Real.pi / 4) (by positivity) (fun i => by
            rw [abs_of_nonneg (slitInclination_nonneg ε _)]
            exact slitInclination_le_pi_div_four hε _) p v hv
      have hM : |fderiv ℝ (slitSmoothed tile ε) p v| ≤ M_tot := by
        rw [hfd_eq]
        refine (abs_add_le ..).trans ?_
        rw [abs_mul, abs_mul, abs_mul, abs_of_nonneg hN_bd.1]
        have h1 : numField tile ε p *
            (|deriv invSmooth (covMass tile p)| * |fderiv ℝ (covMass tile) p v|) ≤
            (Real.pi / 4) * (M_inv * A_ker) :=
          mul_le_mul hN_bd.2
            (mul_le_mul (hinv_bd _).2 hdD_le (abs_nonneg _) hMinv)
            (mul_nonneg (abs_nonneg _) (abs_nonneg _)) (by positivity)
        have h2 : |invSmooth (covMass tile p)| * |fderiv ℝ (numField tile ε) p v| ≤
            M_inv * (A_ker * (Real.pi / 4)) :=
          mul_le_mul (hinv_bd _).1 hdN_le (abs_nonneg _) hMinv
        dsimp only [M_tot]
        linarith
      have hlo_le : M_tot ≤ K_lo * wout := by
        have h1 : 1 ≤ wout * (4 * orientationKernelHeight) :=
          (div_le_iff₀ (by have := orientationKernelHeight_pos; positivity)).mp hw_lb
        have hMtot : 0 ≤ M_tot := by dsimp only [M_tot]; positivity
        calc M_tot = M_tot * 1 := (mul_one _).symm
          _ ≤ M_tot * (wout * (4 * orientationKernelHeight)) :=
              mul_le_mul_of_nonneg_left h1 hMtot
          _ = K_lo * wout := by dsimp only [K_lo]; ring
      exact (hM.trans hlo_le).trans (mul_le_mul_of_nonneg_right
        ((le_max_right ..).trans (le_add_of_nonneg_right zero_le_one)) hwout)
  calc ‖physicalGradient (slitSmoothed tile ε) p‖
      ≤ 2 * ‖fderiv ℝ (slitSmoothed tile ε) p‖ := hphys
    _ ≤ 2 * ((max K_hi K_lo + 1) * wout) := by gcongr
    _ = Cg * wout := by dsimp only [Cg]; ring

/-! ## Section 3: Sobolev inequality and `Z_+ ≤ C₂ Y^2` -/

/-- Every point outside `rect a b` belongs to some closed exterior quadrant cell. -/
private theorem pinwheelCompletion_covers_compl {ι : Type*} {a b : ℝ} (P : Packing ι a b)
    (ha : 0 ≤ a) (hb : 0 ≤ b) {p : Point} (hp : p ∉ rect a b) :
    p ∈ ⋃ i, (P.pinwheelCompletion i).closedTile := by
  by_cases h1 : p.1 < 0
  · by_cases h2 : p.2 ≤ 0
    · obtain ⟨z, hz⟩ := ExteriorQuadrant.exists_bottom_cell a b (by linarith) h2
      exact mem_iUnion.mpr ⟨Sum.inr (.bottom, z), hz⟩
    · obtain ⟨z, hz⟩ := ExteriorQuadrant.exists_left_cell a b (by linarith) (by linarith)
      exact mem_iUnion.mpr ⟨Sum.inr (.left, z), hz⟩
  · push Not at h1
    by_cases h2 : p.2 ≤ 0
    · by_cases h1a : p.1 ≤ a
      · obtain ⟨z, hz⟩ := ExteriorQuadrant.exists_bottom_cell a b h1a h2
        exact mem_iUnion.mpr ⟨Sum.inr (.bottom, z), hz⟩
      · refine mem_iUnion.mpr ⟨Sum.inr (.right, (⌊p.1 - a⌋₊, ⌊-(p.2 - b)⌋₊)), ?_⟩
        change p ∈ (ExteriorQuadrant.right.cell a b (⌊p.1 - a⌋₊, ⌊-(p.2 - b)⌋₊)).closedTile
        rw [ExteriorQuadrant.cell, UnitSquare.mem_closedTile_translate, gridSquare_closed]
        simp only [ExteriorQuadrant.gridIndex, ExteriorQuadrant.positiveAxes,
          ExteriorQuadrant.rayIndex, ExteriorQuadrant.anchor, mem_prod, mem_Icc,
          Prod.fst_sub, Prod.snd_sub, Int.cast_natCast, Int.cast_negSucc, Nat.cast_add,
          Nat.cast_one]
        exact ⟨⟨Nat.floor_le (by linarith), (Nat.lt_floor_add_one _).le⟩,
          ⟨by linarith [Nat.lt_floor_add_one (-(p.2 - b))],
           by linarith [Nat.floor_le (show 0 ≤ -(p.2 - b) by linarith)]⟩⟩
    · push Not at h2
      by_cases h1a : p.1 ≤ a
      · have h2b : b < p.2 := by
          by_contra hle; push Not at hle
          exact hp ⟨⟨h1, h1a⟩, ⟨h2.le, hle⟩⟩
        refine mem_iUnion.mpr ⟨Sum.inr (.top, (⌊p.1⌋₊, ⌊p.2 - b⌋₊)), ?_⟩
        change p ∈ (ExteriorQuadrant.top.cell a b (⌊p.1⌋₊, ⌊p.2 - b⌋₊)).closedTile
        rw [ExteriorQuadrant.cell, UnitSquare.mem_closedTile_translate, gridSquare_closed]
        simp only [ExteriorQuadrant.gridIndex, ExteriorQuadrant.positiveAxes,
          ExteriorQuadrant.rayIndex, ExteriorQuadrant.anchor, mem_prod, mem_Icc,
          Prod.fst_sub, Prod.snd_sub, Int.cast_natCast, sub_zero]
        exact ⟨⟨Nat.floor_le h1, (Nat.lt_floor_add_one _).le⟩,
          ⟨Nat.floor_le (by linarith), (Nat.lt_floor_add_one _).le⟩⟩
      · push Not at h1a
        by_cases h2b : p.2 ≤ b
        · refine mem_iUnion.mpr ⟨Sum.inr (.right, (⌊p.1 - a⌋₊, ⌊-(p.2 - b)⌋₊)), ?_⟩
          change p ∈ (ExteriorQuadrant.right.cell a b (⌊p.1 - a⌋₊, ⌊-(p.2 - b)⌋₊)).closedTile
          rw [ExteriorQuadrant.cell, UnitSquare.mem_closedTile_translate, gridSquare_closed]
          simp only [ExteriorQuadrant.gridIndex, ExteriorQuadrant.positiveAxes,
            ExteriorQuadrant.rayIndex, ExteriorQuadrant.anchor, mem_prod, mem_Icc,
            Prod.fst_sub, Prod.snd_sub, Int.cast_natCast, Int.cast_negSucc, Nat.cast_add,
            Nat.cast_one]
          exact ⟨⟨Nat.floor_le (by linarith), (Nat.lt_floor_add_one _).le⟩,
            ⟨by linarith [Nat.lt_floor_add_one (-(p.2 - b))],
             by linarith [Nat.floor_le (show 0 ≤ -(p.2 - b) by linarith)]⟩⟩
        · push Not at h2b
          refine mem_iUnion.mpr ⟨Sum.inr (.top, (⌊p.1⌋₊, ⌊p.2 - b⌋₊)), ?_⟩
          change p ∈ (ExteriorQuadrant.top.cell a b (⌊p.1⌋₊, ⌊p.2 - b⌋₊)).closedTile
          rw [ExteriorQuadrant.cell, UnitSquare.mem_closedTile_translate, gridSquare_closed]
          simp only [ExteriorQuadrant.gridIndex, ExteriorQuadrant.positiveAxes,
            ExteriorQuadrant.rayIndex, ExteriorQuadrant.anchor, mem_prod, mem_Icc,
            Prod.fst_sub, Prod.snd_sub, Int.cast_natCast, sub_zero]
          exact ⟨⟨Nat.floor_le h1, (Nat.lt_floor_add_one _).le⟩,
            ⟨Nat.floor_le (by linarith), (Nat.lt_floor_add_one _).le⟩⟩

/-- **Theorem (Slit-immune quadratic energy bound):**
There exist absolute constants `ε₁ > 0` and `C₂ > 0` such that for every finite packing `P` of a
real rectangle `[0, a] × [0, b]` and every `0 ≤ ε ≤ ε₁`,
```
  largeSlitEnergy P ε ≤ C₂ * (nonSlitWaste P ε) ^ 2.
``` -/
theorem exists_largeSlitEnergy_le_sq :
    ∃ ε₁ C₂ : ℝ, 0 < ε₁ ∧ 0 < C₂ ∧
      ∀ (ι : Type u) [Fintype ι] {a b : ℝ} (P : Packing ι a b), 0 ≤ a → 0 ≤ b →
        ∀ {ε : ℝ}, 0 ≤ ε → ε ≤ ε₁ →
          largeSlitEnergy P ε ≤ C₂ * (nonSlitWaste P ε) ^ 2 := by
  obtain ⟨ε₀, C₁, hε₀, hC₁, hstab⟩ := exists_slit_orientation_stability.{max u 0}
  obtain ⟨ε_g, Cg, hεg, hCg, hgrad⟩ := exists_slitSmoothed_gradient_bound.{max u 0}
  let ε₁ := min (min ε₀ ε_g) (1 / (4 * 880 * orientationKernelHeight))
  have hε₁ : 0 < ε₁ :=
    lt_min (lt_min hε₀ hεg) (by have := orientationKernelHeight_pos; positivity)
  let Kw := max (4 * C₁) (Real.pi * orientationKernelHeight)
  have hKw : 0 ≤ Kw := le_trans (by positivity) (le_max_left ..)
  let D10 := (diskArea 10).toReal
  have hD10 : 0 ≤ D10 := ENNReal.toReal_nonneg
  let C₂ := 8 * (Cg * D10) ^ 2 + 2 * Kw ^ 2 * D10 + 1
  have hC₂ : 0 < C₂ := by dsimp only [C₂]; positivity
  refine ⟨ε₁, C₂, hε₁, hC₂, ?_⟩
  intro ι _ a b P ha hb ε hε hε_le
  have hε₀_le : ε ≤ ε₀ := hε_le.trans ((min_le_left ..).trans (min_le_left ..))
  have hεg_le : ε ≤ ε_g := hε_le.trans ((min_le_left ..).trans (min_le_right ..))
  have hε_sm : ε ≤ 1 / (4 * 880 * orientationKernelHeight) := hε_le.trans (min_le_right ..)
  let tile := P.pinwheelCompletion
  have hd := P.pinwheelCompletion_disjoint ha hb
  let U := (⋃ i, (tile i).closedTile)ᶜ
  let Uout := U \ slitSet ε
  let wout (p : Point) := (localWaste Uout 10 p).toReal
  let h := slitSmoothed tile ε
  let Y := nonSlitWaste P ε
  -- `Uout ⊆ P.uncovered \ slitSet ε`, so `(volume Uout).toReal ≤ Y`.
  have hUout_sub : Uout ⊆ P.uncovered \ slitSet ε := by
    intro p ⟨hpU, hpS⟩
    refine ⟨⟨?_, ?_⟩, hpS⟩
    · by_contra hnot
      exact hpU (pinwheelCompletion_covers_compl P ha hb hnot)
    · intro hi
      obtain ⟨i, hpi⟩ := mem_iUnion.mp hi
      exact hpU (mem_iUnion.mpr ⟨Sum.inl i, hpi⟩)
  have hfin_ns : volume (P.uncovered \ slitSet ε) ≠ ⊤ := by
    refine ne_top_of_le_ne_top ?_ (measure_mono (sdiff_subset.trans sdiff_subset))
    rw [Packing.volume_rect ha]; exact ENNReal.ofReal_ne_top
  have hfin_Uout : volume Uout ≠ ⊤ := ne_top_of_le_ne_top hfin_ns (measure_mono hUout_sub)
  have hUout_le_Y : (volume Uout).toReal ≤ Y := by
    dsimp only [Y, nonSlitWaste]
    rw [measureReal_def]
    exact ENNReal.toReal_mono hfin_ns (measure_mono hUout_sub)
  have hY_nn : 0 ≤ Y := ENNReal.toReal_nonneg
  -- `wout` is integrable with `∫ wout = D10 * (volume Uout).toReal ≤ D10 * Y` and `wout p ≤ Y`.
  have hm_wout := (measurable_localWaste Uout 10).aemeasurable (μ := volume)
  have hint_wout : Integrable wout := integrable_toReal_of_lintegral_ne_top hm_wout (by
    rw [lintegral_localWaste]; exact ENNReal.mul_ne_top (diskArea_ne_top _) hfin_Uout)
  have hint_wout_eq : ∫ p, wout p = D10 * (volume Uout).toReal := by
    rw [show ∫ p, wout p = (∫⁻ p, localWaste Uout 10 p).toReal from
      integral_toReal hm_wout (Eventually.of_forall fun p => (localWaste_ne_top Uout 10 p).lt_top),
      lintegral_localWaste, ENNReal.toReal_mul]
  have hwout_le_Y (p : Point) : wout p ≤ Y := by
    have h1 : localWaste Uout 10 p ≤ volume Uout := measure_mono inter_subset_right
    exact (ENNReal.toReal_mono hfin_Uout h1).trans hUout_le_Y
  have hint_wout_sq : Integrable (fun p => wout p ^ 2) :=
    (hint_wout.const_mul Y).mono'
      ((measurable_localWaste Uout 10).ennreal_toReal.pow_const 2).aestronglyMeasurable
      (Eventually.of_forall fun p => by
        rw [Real.norm_of_nonneg (sq_nonneg _), sq]
        exact mul_le_mul_of_nonneg_right (hwout_le_Y p) ENNReal.toReal_nonneg)
  have hsq_wout_le : ∫ p, wout p ^ 2 ≤ D10 * Y ^ 2 := by
    calc ∫ p, wout p ^ 2
        ≤ ∫ p, Y * wout p := integral_mono hint_wout_sq (hint_wout.const_mul Y) fun p => by
            rw [sq]; exact mul_le_mul_of_nonneg_right (hwout_le_Y p) ENNReal.toReal_nonneg
      _ = Y * (D10 * (volume Uout).toReal) := by rw [integral_const_mul, hint_wout_eq]
      _ ≤ Y * (D10 * Y) := by gcongr
      _ = D10 * Y ^ 2 := by ring
  -- Sobolev bound `∫ h ^ 2 ≤ (Cg * D10) ^ 2 * Y ^ 2`.
  have hh_cd : ContDiff ℝ 1 h := (contDiff_slitSmoothed tile hd hε).of_le (by simp)
  have hh_cs : HasCompactSupport h := hasCompactSupport_slitSmoothed tile hd hε
    (isCompact_Icc.prod isCompact_Icc) P.pinwheelCompletion_tilted
  have hint_grad : Integrable (fun p => ‖physicalGradient h p‖) :=
    (hint_wout.const_mul Cg).mono' (continuous_physicalGradient hh_cd).norm.aestronglyMeasurable
      (Eventually.of_forall fun p => by
        rw [Real.norm_of_nonneg (norm_nonneg _)]
        exact hgrad _ tile hd hε hεg_le p)
  have hgrad_int_le : ∫ p, ‖physicalGradient h p‖ ≤ Cg * D10 * Y := by
    calc ∫ p, ‖physicalGradient h p‖
        ≤ ∫ p, Cg * wout p :=
          integral_mono hint_grad (hint_wout.const_mul Cg) (fun p => hgrad _ tile hd hε hεg_le p)
      _ = Cg * (D10 * (volume Uout).toReal) := by rw [integral_const_mul, hint_wout_eq]
      _ ≤ Cg * (D10 * Y) := by gcongr
      _ = Cg * D10 * Y := by ring
  have hh_sq_le : ∫ p, h p ^ 2 ≤ (Cg * D10) ^ 2 * Y ^ 2 := by
    calc ∫ p, h p ^ 2
        ≤ (∫ p, ‖physicalGradient h p‖) ^ 2 := integral_sq_le_sq_integral_gradient hh_cd hh_cs
      _ ≤ (Cg * D10 * Y) ^ 2 :=
          pow_le_pow_left₀ (integral_nonneg fun _ => norm_nonneg _) hgrad_int_le 2
      _ = (Cg * D10) ^ 2 * Y ^ 2 := by ring
  have hint_h_sq : Integrable (fun p => h p ^ 2) :=
    ((continuous_pow 2).comp hh_cd.continuous).integrable_of_hasCompactSupport
      (hh_cs.comp_left (g := fun x : ℝ => x ^ 2) (by norm_num))
  -- Pointwise lower bound on each large-slit tile `i`.
  have htile_pt (i : ι) (hlarge : 2 * slitThresholdConst * ε ≤ (P.tile i).inclination)
      (p : Point) (hp : p ∈ (P.tile i).openTile) :
      (P.tile i).inclination ^ 2 ≤ 8 * h p ^ 2 + 2 * Kw ^ 2 * wout p ^ 2 := by
    have hlin : (P.tile i).inclination ≤ 2 * h p + Kw * wout p := by
      by_cases hhi : 1 / 2 ≤ covMass tile p
      · have hD_bd := covMass_bounds tile hd p
        have hinv : invSmooth (covMass tile p) = (covMass tile p)⁻¹ :=
          invSmooth_eq_inv_near (by linarith) (by linarith [hD_bd.2])
        have hpi : (disk p 4 ∩ (tile (Sum.inl i)).closedTile).Nonempty :=
          ⟨p, Metric.mem_ball_self (by norm_num), (P.tile i).openTile_subset_closedTile hp⟩
        have hnear (k : ι ⊕ (ExteriorQuadrant × (ℕ × ℕ)))
            (hk : (disk p 4 ∩ (tile k).closedTile).Nonempty) :
            |slitInclination ε (tile k) - slitInclination ε (tile (Sum.inl i))| ≤ C₁ * wout p :=
          hstab _ tile hd hε hε₀_le p k (Sum.inl i) hk hpi
        let r := slitInclination ε (P.tile i)
        have hNrD : |numField tile ε p - r * covMass tile p| ≤ C₁ * wout p := by
          have hsub_int : numField tile ε p - r * covMass tile p =
              ∫ x, orientationKernel (p - x) *
                (tileField tile (fun k => slitInclination ε (tile k)) x -
                  r * tileField tile (fun _ => (1 : ℝ)) x) := by
            rw [numField, covMass, averagedTileField_eq, averagedTileField_eq,
              ← integral_const_mul,
              ← integral_sub
                (integrable_kernel_mul_tileField tile hd _ (B := Real.pi / 4) (by positivity)
                  (fun k => by
                    rw [abs_of_nonneg (slitInclination_nonneg ε _)]
                    exact slitInclination_le_pi_div_four hε _) p)
                ((integrable_kernel_mul_tileField tile hd _ zero_le_one
                  (fun _ => by norm_num) p).const_mul r)]
            exact integral_congr_ae (Eventually.of_forall fun _ => by ring)
          rw [hsub_int]
          have hbd := covered_diff_integral_le tile hd (fun k => slitInclination ε (tile k))
            (B := Real.pi / 4) (by positivity)
            (fun k => by
              rw [abs_of_nonneg (slitInclination_nonneg ε _)]
              exact slitInclination_le_pi_div_four hε _)
            p (integrable_orientationKernel_sub p) (support_orientationKernel_sub p)
            (mul_nonneg hC₁.le ENNReal.toReal_nonneg) hnear
          have h1 : (∫ x, |orientationKernel (p - x)|) = 1 := by
            simpa only [abs_of_nonneg (orientationKernel_nonneg _)] using
              integral_orientationKernel_sub p
          rwa [h1, one_mul] at hbd
        have hDpos : 0 < covMass tile p := by linarith
        have hr_le : r ≤ h p + 2 * C₁ * wout p := by
          have h1 : r * covMass tile p - numField tile ε p ≤ C₁ * wout p := by
            linarith [(abs_le.mp hNrD).1]
          have h2 : r - h p ≤ C₁ * wout p / covMass tile p := by
            change r - numField tile ε p * invSmooth (covMass tile p) ≤ _
            rw [hinv, ← div_eq_mul_inv, sub_div' (hc := hDpos.ne'),
              div_le_div_iff_of_pos_right hDpos]
            exact h1
          have h3 : C₁ * wout p / covMass tile p ≤ 2 * C₁ * wout p := by
            rw [div_le_iff₀ hDpos]
            have : 0 ≤ C₁ * wout p := mul_nonneg hC₁.le ENNReal.toReal_nonneg
            nlinarith
          linarith
        have hhalf : (P.tile i).inclination / 2 ≤ r := by
          dsimp only [r, slitInclination]
          have : (P.tile i).inclination / 2 ≤ (P.tile i).inclination - slitThresholdConst * ε := by
            linarith
          exact this.trans (le_max_right ..)
        have hKw_ge : 4 * C₁ ≤ Kw := le_max_left ..
        have hw_nn : 0 ≤ wout p := ENNReal.toReal_nonneg
        nlinarith
      · push Not at hhi
        have hw_lb := low_covMass_nonSlit_lower tile hd hε hε_sm hhi
        have h1 : 1 ≤ wout p * (4 * orientationKernelHeight) :=
          (div_le_iff₀ (by have := orientationKernelHeight_pos; positivity)).mp hw_lb
        have hinc_le : (P.tile i).inclination ≤ Real.pi / 4 := (P.tile i).inclination_le
        have hKw_ge : Real.pi * orientationKernelHeight ≤ Kw := le_max_right ..
        have hh_nn : 0 ≤ h p := slitSmoothed_nonneg tile hd hε p
        have hw_nn : 0 ≤ wout p := ENNReal.toReal_nonneg
        have h2 : (Real.pi / 4) * 1 ≤ (Real.pi / 4) * (wout p * (4 * orientationKernelHeight)) :=
          mul_le_mul_of_nonneg_left h1 (by positivity)
        have h3 : Real.pi * orientationKernelHeight * wout p ≤ Kw * wout p :=
          mul_le_mul_of_nonneg_right hKw_ge hw_nn
        linarith
    have hnn := (P.tile i).inclination_nonneg
    have hsq := pow_le_pow_left₀ hnn hlin 2
    nlinarith [sq_nonneg (2 * h p - Kw * wout p)]
  -- Integrate over each large-slit tile and sum over disjoint `openTile`s!
  let rhs (p : Point) := 8 * h p ^ 2 + 2 * Kw ^ 2 * wout p ^ 2
  have hint_rhs : Integrable rhs :=
    (hint_h_sq.const_mul 8).add (hint_wout_sq.const_mul (2 * Kw ^ 2))
  have hrhs_nn (p : Point) : 0 ≤ rhs p := by dsimp only [rhs]; positivity
  let S_large : Finset ι :=
    Finset.univ.filter fun i => 2 * slitThresholdConst * ε ≤ (P.tile i).inclination
  have hsum_eq : largeSlitEnergy P ε = ∑ i ∈ S_large, (P.tile i).inclination ^ 2 := by
    unfold largeSlitEnergy
    rw [Finset.sum_filter]
  have htile_int (i : ι) (hi : i ∈ S_large) :
      (P.tile i).inclination ^ 2 ≤ ∫ p in (P.tile i).openTile, rhs p := by
    have hlarge : 2 * slitThresholdConst * ε ≤ (P.tile i).inclination :=
      (Finset.mem_filter.mp hi).2
    have hvol : volume.real (P.tile i).openTile = 1 := by
      rw [measureReal_def, (P.tile i).volume_openTile, ENNReal.toReal_one]
    calc (P.tile i).inclination ^ 2
        = ∫ _p in (P.tile i).openTile, (P.tile i).inclination ^ 2 := by
          rw [setIntegral_const, hvol, one_smul]
      _ ≤ ∫ p in (P.tile i).openTile, rhs p :=
          setIntegral_mono_on (integrableOn_const (by simp)) hint_rhs.integrableOn
            (P.tile i).isOpen_openTile.measurableSet (fun p hp => htile_pt i hlarge p hp)
  have hsum_le : ∑ i ∈ S_large, ∫ p in (P.tile i).openTile, rhs p ≤ ∫ p, rhs p := by
    rw [← integral_biUnion_finset S_large (fun i _ => (P.tile i).isOpen_openTile.measurableSet)
      (fun i _ j _ hij => P.disjoint hij) (fun i _ => hint_rhs.integrableOn)]
    exact setIntegral_le_integral hint_rhs (Eventually.of_forall hrhs_nn)
  calc largeSlitEnergy P ε
      = ∑ i ∈ S_large, (P.tile i).inclination ^ 2 := hsum_eq
    _ ≤ ∑ i ∈ S_large, ∫ p in (P.tile i).openTile, rhs p := Finset.sum_le_sum htile_int
    _ ≤ ∫ p, rhs p := hsum_le
    _ = 8 * (∫ p, h p ^ 2) + 2 * Kw ^ 2 * (∫ p, wout p ^ 2) := by
        dsimp only [rhs]
        rw [integral_add (hint_h_sq.const_mul 8) (hint_wout_sq.const_mul (2 * Kw ^ 2)),
          integral_const_mul, integral_const_mul]
    _ ≤ 8 * ((Cg * D10) ^ 2 * Y ^ 2) + 2 * Kw ^ 2 * (D10 * Y ^ 2) := by gcongr
    _ ≤ C₂ * Y ^ 2 := by
        dsimp only [C₂]
        nlinarith [sq_nonneg Y]

end AboveInt
