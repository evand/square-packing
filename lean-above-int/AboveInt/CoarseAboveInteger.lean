module

public import AboveInt.SignedTileBound
import Mathlib.MeasureTheory.Function.Floor
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Global balance and non-Fourier `m^(1/3) k^(-2/3)` lower bound

Combining the exact global integral of `extraSquareTest ε` on `rect (k + ε) (k + ε)` with
Theorem 1 (`one_sub_integral_extraSquareTest_le_sq`) yields the global balance
```
  m + nonSlitWaste P ε ≤ 8 * ε * P.angularEnergy
```
and, via the coarse angular energy bound `exists_realPacking_angularEnergy_bound`,
the non-Fourier lower bound
```
  minimumSide (k ^ 2 + m) - k ≥ c * m ^ (1 / 3) * k ^ (-(2 / 3)).
```
-/

@[expose] public section
noncomputable section

open Set MeasureTheory
open scoped ENNReal

namespace AboveInt

open SquarePacking SquarePacking.WastedSpace

/-- The periodic `ε`-slit set where `extraSquareTest ε` vanishes. -/
def slitSet (ε : ℝ) : Set Point :=
  {p : Point | Int.fract p.1 < ε ∨ Int.fract p.2 < ε}

/-- Area of the uncovered set outside the periodic `ε`-slit set. -/
def nonSlitWaste {ι : Type*} {a b : ℝ} (P : Packing ι a b) (ε : ℝ) : ℝ :=
  volume.real (P.uncovered \ slitSet ε)

theorem extraSquareTest_nonneg {ε : ℝ} (hε' : ε < 1) (p : Point) :
    0 ≤ extraSquareTest ε p := by
  have hpos : 0 < 1 - ε := sub_pos.mpr hε'
  unfold extraSquareTest retainedWeight
  split_ifs <;> positivity

theorem one_le_extraSquareTest_of_notMem_slitSet {ε : ℝ} (hε : 0 ≤ ε) (hε' : ε < 1)
    {p : Point} (hp : p ∉ slitSet ε) :
    1 ≤ extraSquareTest ε p := by
  simp only [slitSet, mem_ofPred_eq, not_or, not_lt] at hp
  have hpos : 0 < 1 - ε := sub_pos.mpr hε'
  have hinv : 1 ≤ (1 - ε)⁻¹ := (one_le_inv₀ hpos).mpr (by linarith)
  unfold extraSquareTest retainedWeight
  simp only [hp.1, hp.2, ↓reduceIte]
  nlinarith

theorem integrableOn_extraSquareTest_rect {a b ε : ℝ} (ha : 0 ≤ a) (hε' : ε < 1) :
    IntegrableOn (extraSquareTest ε) (rect a b) := by
  have hpos : 0 < 1 - ε := sub_pos.mpr hε'
  have hmeas_w : Measurable (retainedWeight ε) := by
    have hm : MeasurableSet {t : ℝ | ε ≤ Int.fract t} :=
      measurableSet_le measurable_const measurable_fract
    have heq : retainedWeight ε = {t : ℝ | ε ≤ Int.fract t}.indicator (fun _ => (1 - ε)⁻¹) := by
      ext t; by_cases ht : ε ≤ Int.fract t <;> simp [retainedWeight, indicator, ht]
    rw [heq]; exact measurable_const.indicator hm
  have hmeas : Measurable (extraSquareTest ε) :=
    (hmeas_w.comp measurable_fst).mul (hmeas_w.comp measurable_snd)
  have hfin : volume (rect a b) ≠ ⊤ := by
    rw [Packing.volume_rect ha]; exact ENNReal.ofReal_ne_top
  refine (integrableOn_const (C := (1 - ε)⁻¹ ^ 2) hfin).mono' hmeas.aestronglyMeasurable ?_
  refine ae_of_all _ fun p => ?_
  rw [Real.norm_of_nonneg (extraSquareTest_nonneg hε' p)]
  have hw (t : ℝ) : 0 ≤ retainedWeight ε t ∧ retainedWeight ε t ≤ (1 - ε)⁻¹ := by
    unfold retainedWeight; split_ifs
    · exact ⟨by positivity, le_rfl⟩
    · exact ⟨le_rfl, by positivity⟩
  unfold extraSquareTest
  rw [sq]
  exact mul_le_mul (hw p.1).2 (hw p.2).2 (hw p.2).1 (by positivity)

theorem nonSlitWaste_le_integral_uncovered {ι : Type*} [Countable ι] {a b ε : ℝ}
    (ha : 0 ≤ a) (hε : 0 ≤ ε) (hε' : ε < 1)
    (P : Packing ι a b) :
    nonSlitWaste P ε ≤ ∫ p in P.uncovered, extraSquareTest ε p := by
  have hint_rect : IntegrableOn (extraSquareTest ε) (rect a b) :=
    integrableOn_extraSquareTest_rect ha hε'
  have hsub_u : P.uncovered ⊆ rect a b := sdiff_subset
  have hint_u : IntegrableOn (extraSquareTest ε) P.uncovered := hint_rect.mono_set hsub_u
  have hmeas_slit : MeasurableSet (slitSet ε) := by
    unfold slitSet
    exact (measurableSet_lt (measurable_fract.comp measurable_fst) measurable_const).union
      (measurableSet_lt (measurable_fract.comp measurable_snd) measurable_const)
  have hmeas_u : MeasurableSet P.uncovered :=
    (measurableSet_Icc.prod measurableSet_Icc).diff
      (MeasurableSet.iUnion fun i => (P.tile i).isClosed_closedTile.measurableSet)
  have hmeas_ns : MeasurableSet (P.uncovered \ slitSet ε) := hmeas_u.diff hmeas_slit
  have hfin_ns : volume (P.uncovered \ slitSet ε) ≠ ⊤ := by
    refine ne_top_of_le_ne_top ?_ (measure_mono (sdiff_subset.trans hsub_u))
    rw [Packing.volume_rect ha]; exact ENNReal.ofReal_ne_top
  calc nonSlitWaste P ε
      = ∫ _ in P.uncovered \ slitSet ε, (1 : ℝ) := by
        rw [nonSlitWaste, setIntegral_const, smul_eq_mul, mul_one]
    _ ≤ ∫ p in P.uncovered \ slitSet ε, extraSquareTest ε p :=
        setIntegral_mono_on (integrableOn_const hfin_ns) (hint_u.mono_set sdiff_subset) hmeas_ns
          fun p hp => one_le_extraSquareTest_of_notMem_slitSet hε hε' hp.2
    _ ≤ ∫ p in P.uncovered, extraSquareTest ε p :=
        setIntegral_mono_set hint_u (ae_of_all _ (extraSquareTest_nonneg hε'))
          (ae_of_all _ sdiff_subset)

/-- Exact global balance for `extraSquareTest ε` on a packing of `k^2 + m` squares
in `[0, k + ε]^2`. -/
theorem extraSquareTest_global_balance {k m : ℕ} {ε : ℝ}
    (hε : 0 ≤ ε) (hε' : ε < 1)
    (P : Packing (Fin (k ^ 2 + m)) (k + ε) (k + ε)) :
    (m : ℝ) + ∫ p in P.uncovered, extraSquareTest ε p =
      ∑ i : Fin (k ^ 2 + m), (1 - ∫ p in (P.tile i).closedTile, extraSquareTest ε p) := by
  have hside : 0 ≤ (k : ℝ) + ε := by positivity
  have hint_rect : IntegrableOn (extraSquareTest ε) (rect (k + ε) (k + ε)) :=
    integrableOn_extraSquareTest_rect hside hε'
  let cov : Set Point := ⋃ i : Fin (k ^ 2 + m), (P.tile i).closedTile
  let covOpen : Set Point := ⋃ i : Fin (k ^ 2 + m), (P.tile i).openTile
  have hcov_sub : cov ⊆ rect (k + ε) (k + ε) := iUnion_subset P.contained
  have hcov_meas : MeasurableSet cov :=
    MeasurableSet.iUnion fun i => (P.tile i).isClosed_closedTile.measurableSet
  have hunc_meas : MeasurableSet P.uncovered :=
    (measurableSet_Icc.prod measurableSet_Icc).diff hcov_meas
  have hsplit : rect (k + ε) (k + ε) = cov ∪ P.uncovered := (union_sdiff_cancel hcov_sub).symm
  have hdisj_cu : Disjoint cov P.uncovered := disjoint_sdiff_self_right
  have hint_full : ∫ p in rect (k + ε) (k + ε), extraSquareTest ε p =
      (∫ p in cov, extraSquareTest ε p) + ∫ p in P.uncovered, extraSquareTest ε p := by
    conv_lhs => rw [hsplit]
    exact setIntegral_union hdisj_cu hunc_meas
      (hint_rect.mono_set hcov_sub) (hint_rect.mono_set sdiff_subset)
  -- `cov` and `covOpen` differ by a null set, and `covOpen` is a pairwise disjoint union.
  have hopen_sub : covOpen ⊆ cov := iUnion_mono fun i => (P.tile i).openTile_subset_closedTile
  have hvol_open : volume covOpen = (k ^ 2 + m : ℕ) := by
    rw [measure_iUnion P.disjoint (fun i => (P.tile i).isOpen_openTile.measurableSet)]
    simp [tsum_fintype]
  have hvol_cov : volume cov = (k ^ 2 + m : ℕ) := by
    simpa [cov] using P.volume_covered
  have hnull_cov : volume (cov \ covOpen) = 0 := by
    rw [measure_sdiff hopen_sub
      (MeasurableSet.iUnion fun i => (P.tile i).isOpen_openTile.measurableSet).nullMeasurableSet
      (by simp [hvol_open]), hvol_cov, hvol_open, tsub_self]
  have hae_cov : cov =ᵐ[volume] covOpen :=
    ae_eq_set.mpr ⟨hnull_cov, by rw [sdiff_eq_empty.mpr hopen_sub]; simp⟩
  have hcov_eq_sum : ∫ p in cov, extraSquareTest ε p =
      ∑ i : Fin (k ^ 2 + m), ∫ p in (P.tile i).closedTile, extraSquareTest ε p := by
    rw [setIntegral_congr_set hae_cov]
    have hbi : covOpen = ⋃ i ∈ (Finset.univ : Finset (Fin (k ^ 2 + m))), (P.tile i).openTile := by
      simp [covOpen]
    rw [hbi, integral_biUnion_finset Finset.univ
      (fun i _ => (P.tile i).isOpen_openTile.measurableSet)
      (fun i _ j _ hne => P.disjoint hne)
      (fun i _ => hint_rect.mono_set ((P.tile i).openTile_subset_closedTile.trans (P.contained i)))]
    refine Finset.sum_congr rfl fun i _ => ?_
    have hsub := (P.tile i).openTile_subset_closedTile
    have hnull_i : volume ((P.tile i).closedTile \ (P.tile i).openTile) = 0 := by
      rw [measure_sdiff hsub (P.tile i).isOpen_openTile.measurableSet.nullMeasurableSet (by simp)]
      simp
    exact (setIntegral_congr_set
      (ae_eq_set.mpr ⟨hnull_i, by rw [sdiff_eq_empty.mpr hsub]; simp⟩)).symm
  have htot := integral_extraSquareTest k hε hε'
  rw [htot, hcov_eq_sum] at hint_full
  rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_fin, nsmul_eq_mul, mul_one]
  push_cast
  linarith

/-- Global balance combined with Theorem 1:
`m + nonSlitWaste P ε ≤ 8 * ε * P.angularEnergy`. -/
theorem extra_add_nonSlitWaste_le_angularEnergy {k m : ℕ} {ε : ℝ}
    (hε : 0 ≤ ε) (hε' : ε ≤ 1 / 2)
    (P : Packing (Fin (k ^ 2 + m)) (k + ε) (k + ε)) :
    (m : ℝ) + nonSlitWaste P ε ≤ 8 * ε * P.angularEnergy := by
  have hside : 0 ≤ (k : ℝ) + ε := by positivity
  have hε1 : ε < 1 := by linarith
  have hbal := extraSquareTest_global_balance hε hε1 P
  have hns := nonSlitWaste_le_integral_uncovered hside hε hε1 P
  have hsum : ∑ i : Fin (k ^ 2 + m), (1 - ∫ p in (P.tile i).closedTile, extraSquareTest ε p) ≤
      ∑ i : Fin (k ^ 2 + m), 8 * ε * (P.tile i).inclination ^ 2 :=
    Finset.sum_le_sum fun i _ => one_sub_integral_extraSquareTest_le_sq (P.tile i) hε hε'
  rw [← Finset.mul_sum] at hsum
  change (∑ i : Fin (k ^ 2 + m), (1 - ∫ p in (P.tile i).closedTile, extraSquareTest ε p)) ≤
    8 * ε * P.angularEnergy at hsum
  linarith

/-- **Non-Fourier corollary of Theorem 1:**
`minimumSide (k ^ 2 + m) - k ≥ c * m ^ (1 / 3) * k ^ (-(2 / 3))` for all `1 ≤ m ≤ k`. -/
theorem exists_minimumSide_extra_coarse :
    ∃ c : ℝ, 0 < c ∧ ∀ {k m : ℕ}, 1 ≤ k → 1 ≤ m → m ≤ k →
      c * (m : ℝ) ^ (1 / 3 : ℝ) * (k : ℝ) ^ (-(2 / 3) : ℝ) ≤
        minimumSide (k ^ 2 + m) - k := by
  obtain ⟨C, hC, hAng⟩ := exists_realPacking_angularEnergy_bound.{0}
  refine ⟨min (1 / 2) ((72 * C) ^ (-(1 / 3) : ℝ)), lt_min (by norm_num) (by positivity), ?_⟩
  intro k m hk hm hmk
  let s := minimumSide (k ^ 2 + m)
  let ε := s - k
  have hk1 : (1 : ℝ) ≤ k := by exact_mod_cast hk
  have hm1 : (1 : ℝ) ≤ m := by exact_mod_cast hm
  have hmkR : (m : ℝ) ≤ k := by exact_mod_cast hmk
  have hkpos : (0 : ℝ) < k := by linarith
  have hmpos : (0 : ℝ) < m := by linarith
  have hs_ge : (k : ℝ) ≤ s :=
    (minimumSide_sq k) ▸ minimumSide_mono (Nat.le_add_right (k ^ 2) m)
  have hε0 : 0 ≤ ε := sub_nonneg.mpr hs_ge
  rcases le_or_gt ε (1 / 2) with hε_le | hε_gt
  · obtain ⟨hs0, ⟨P0⟩⟩ := minimumSide_attained (k ^ 2 + m)
    have hs_eq : s = (k : ℝ) + ε := by dsimp [ε]; ring
    let P : Packing (Fin (k ^ 2 + m)) (k + ε) (k + ε) := hs_eq ▸ P0
    have hside : 0 ≤ (k : ℝ) + ε := by positivity
    have hbal := extra_add_nonSlitWaste_le_angularEnergy hε0 hε_le P
    have hns0 : 0 ≤ nonSlitWaste P ε := measureReal_nonneg
    have hE0 : 0 ≤ P.waste := P.waste_nonneg hside hside
    have hE_le : P.waste ≤ 3 * k * ε := by
      have hw : P.waste = ((k : ℝ) + ε) * ((k : ℝ) + ε) - (k ^ 2 + m : ℕ) := by
        simp [Packing.waste]
      rw [hw]
      push_cast
      nlinarith
    have hE_sq : P.waste ^ 2 ≤ (3 * k * ε) ^ 2 := by nlinarith
    have hA : P.angularEnergy ≤ C * P.waste ^ 2 := hAng _ P hside hside
    have hm_le : (m : ℝ) ≤ (72 * C) * (k : ℝ) ^ 2 * ε ^ 3 := by
      calc (m : ℝ)
          ≤ (m : ℝ) + nonSlitWaste P ε := by linarith
        _ ≤ 8 * ε * P.angularEnergy := hbal
        _ ≤ 8 * ε * (C * P.waste ^ 2) := by gcongr
        _ ≤ 8 * ε * (C * (3 * k * ε) ^ 2) := by gcongr
        _ = (72 * C) * (k : ℝ) ^ 2 * ε ^ 3 := by ring
    have h72C : 0 < 72 * C := by positivity
    have hpow := Real.rpow_le_rpow hmpos.le hm_le (by norm_num : (0 : ℝ) ≤ 1 / 3)
    have hrhs : ((72 * C) * (k : ℝ) ^ 2 * ε ^ 3) ^ (1 / 3 : ℝ) =
        (72 * C) ^ (1 / 3 : ℝ) * (k : ℝ) ^ (2 / 3 : ℝ) * ε := by
      rw [Real.mul_rpow (by positivity) (by positivity),
        Real.mul_rpow (by positivity) (by positivity),
        show ((k : ℝ) ^ 2) = (k : ℝ) ^ (2 : ℝ) by norm_cast,
        ← Real.rpow_mul hkpos.le,
        show (2 : ℝ) * (1 / 3 : ℝ) = 2 / 3 by norm_num,
        show ε ^ 3 = ε ^ (3 : ℝ) by norm_cast,
        ← Real.rpow_mul hε0,
        show (3 : ℝ) * (1 / 3 : ℝ) = 1 by norm_num, Real.rpow_one]
    rw [hrhs] at hpow
    have hc_le : min (1 / 2) ((72 * C) ^ (-(1 / 3) : ℝ)) ≤ (72 * C) ^ (-(1 / 3) : ℝ) :=
      min_le_right ..
    have hcancel1 : (72 * C) ^ (-(1 / 3) : ℝ) * (72 * C) ^ (1 / 3 : ℝ) = 1 := by
      rw [← Real.rpow_add h72C]; norm_num
    have hcancel2 : (k : ℝ) ^ (-(2 / 3) : ℝ) * (k : ℝ) ^ (2 / 3 : ℝ) = 1 := by
      rw [← Real.rpow_add hkpos]; norm_num
    calc min (1 / 2) ((72 * C) ^ (-(1 / 3) : ℝ)) * (m : ℝ) ^ (1 / 3 : ℝ) *
          (k : ℝ) ^ (-(2 / 3) : ℝ)
        ≤ (72 * C) ^ (-(1 / 3) : ℝ) * (m : ℝ) ^ (1 / 3 : ℝ) * (k : ℝ) ^ (-(2 / 3) : ℝ) := by
          gcongr
      _ ≤ (72 * C) ^ (-(1 / 3) : ℝ) *
            ((72 * C) ^ (1 / 3 : ℝ) * (k : ℝ) ^ (2 / 3 : ℝ) * ε) *
            (k : ℝ) ^ (-(2 / 3) : ℝ) := by gcongr
      _ = ((72 * C) ^ (-(1 / 3) : ℝ) * (72 * C) ^ (1 / 3 : ℝ)) *
            ((k : ℝ) ^ (-(2 / 3) : ℝ) * (k : ℝ) ^ (2 / 3 : ℝ)) * ε := by ring
      _ = ε := by rw [hcancel1, hcancel2]; ring
  · have hmk_pow : (m : ℝ) ^ (1 / 3 : ℝ) * (k : ℝ) ^ (-(2 / 3) : ℝ) ≤ 1 := by
      have h1 : (m : ℝ) ^ (1 / 3 : ℝ) ≤ (k : ℝ) ^ (1 / 3 : ℝ) :=
        Real.rpow_le_rpow hmpos.le hmkR (by norm_num)
      calc (m : ℝ) ^ (1 / 3 : ℝ) * (k : ℝ) ^ (-(2 / 3) : ℝ)
          ≤ (k : ℝ) ^ (1 / 3 : ℝ) * (k : ℝ) ^ (-(2 / 3) : ℝ) := by gcongr
        _ = (k : ℝ) ^ (-(1 / 3) : ℝ) := by
            rw [← Real.rpow_add hkpos]; norm_num
        _ ≤ 1 := Real.rpow_le_one_of_one_le_of_nonpos hk1 (by norm_num)
    have hmin_le : min (1 / 2) ((72 * C) ^ (-(1 / 3) : ℝ)) ≤ 1 / 2 := min_le_left ..
    have hmin_pos : 0 ≤ min (1 / 2) ((72 * C) ^ (-(1 / 3) : ℝ)) :=
      le_min (by norm_num) (by positivity)
    calc min (1 / 2) ((72 * C) ^ (-(1 / 3) : ℝ)) * (m : ℝ) ^ (1 / 3 : ℝ) *
          (k : ℝ) ^ (-(2 / 3) : ℝ)
        = min (1 / 2) ((72 * C) ^ (-(1 / 3) : ℝ)) *
            ((m : ℝ) ^ (1 / 3 : ℝ) * (k : ℝ) ^ (-(2 / 3) : ℝ)) := by ring
      _ ≤ (1 / 2) * 1 := mul_le_mul hmin_le hmk_pow (by positivity) (by norm_num)
      _ ≤ ε := by linarith

end AboveInt
