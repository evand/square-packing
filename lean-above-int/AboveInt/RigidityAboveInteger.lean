module

public import AboveInt.CoarseAboveInteger
public import SquarePacking.Fourier.RealRigidity
import Mathlib.MeasureTheory.Function.Floor
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Periodic
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Large-tilt cutoff and the `m^(3/8) k^(-5/8)` lower bound (Theorem 2)

We formalize Theorem 2 from `public/notes/above-integer-lower-bounds-2026-12-13.md`:
for every packing of `k^2 + m` unit squares in `[0, k + ε]^2` (`0 ≤ ε ≤ 1/2`) with waste
`E ≥ 1`, a Type A/B/C unit-cell split + coarea averaging over `s ∈ [t/2, t]` (`t = E^(-2/3)`)
gives
```
  m + nonSlitWaste P ε ≤ K * ε * E ^ (5 / 3),
```
and consequently
```
  minimumSide (k ^ 2 + m) - k ≥ c * m ^ (3 / 8) * k ^ (-(5 / 8))
```
for all `1 ≤ m ≤ k`.
-/

@[expose] public section
noncomputable section

open Set MeasureTheory
open scoped ENNReal

namespace AboveInt

open SquarePacking SquarePacking.WastedSpace

/-! ## Section 1: Exterior right/top boundary cells and unit-cell integrals -/

/-- A point `(a, y)` on the right boundary (`y ≤ b`) lies in a `right` pinwheel cell. -/
private theorem exists_right_cell (a b : ℝ) {y : ℝ} (hy : y ≤ b) :
    ∃ z : ℕ × ℕ, (a, y) ∈ (ExteriorQuadrant.right.cell a b z).closedTile := by
  have hnonneg : 0 ≤ b - y := sub_nonneg.mpr hy
  refine ⟨(0, ⌊b - y⌋₊), ?_⟩
  rw [ExteriorQuadrant.cell, UnitSquare.mem_closedTile_translate, gridSquare_closed]
  simp only [ExteriorQuadrant.gridIndex, ExteriorQuadrant.positiveAxes,
    ExteriorQuadrant.rayIndex, ExteriorQuadrant.anchor, Prod.fst_sub, Prod.snd_sub,
    sub_self, Nat.cast_zero, Int.cast_zero, Int.cast_negSucc, mem_prod, mem_Icc]
  refine ⟨⟨le_rfl, by norm_num⟩, ?_⟩
  constructor
  · have := Nat.lt_floor_add_one (b - y)
    push_cast
    linarith
  · have := Nat.floor_le hnonneg
    push_cast
    linarith

/-- A point `(x, b)` on the top boundary (`0 ≤ x`) lies in a `top` pinwheel cell. -/
private theorem exists_top_cell (a b : ℝ) {x : ℝ} (hx : 0 ≤ x) :
    ∃ z : ℕ × ℕ, (x, b) ∈ (ExteriorQuadrant.top.cell a b z).closedTile := by
  refine ⟨(⌊x⌋₊, 0), ?_⟩
  rw [ExteriorQuadrant.cell, UnitSquare.mem_closedTile_translate, gridSquare_closed]
  simp only [ExteriorQuadrant.gridIndex, ExteriorQuadrant.positiveAxes,
    ExteriorQuadrant.rayIndex, ExteriorQuadrant.anchor, Prod.fst_sub, Prod.snd_sub,
    sub_zero, sub_self, Nat.cast_zero, Int.cast_zero, Int.cast_natCast, mem_prod, mem_Icc]
  exact ⟨⟨Nat.floor_le hx, (Nat.lt_floor_add_one x).le⟩, ⟨le_rfl, by norm_num⟩⟩

private theorem exterior_cell_angle (q : ExteriorQuadrant) (a b : ℝ) (z : ℕ × ℕ) :
    (q.cell a b z).angle = 0 := rfl

/-- The half-open integer unit cell `[i, i + 1) × [j, j + 1)`. -/
private def gridCell (i j : ℕ) : Set Point :=
  Ico (i : ℝ) ((i : ℝ) + 1) ×ˢ Ico (j : ℝ) ((j : ℝ) + 1)

private theorem measurableSet_gridCell (i j : ℕ) : MeasurableSet (gridCell i j) :=
  measurableSet_Ico.prod measurableSet_Ico

private theorem volume_gridCell (i j : ℕ) : volume (gridCell i j) = 1 := by
  rw [gridCell, Measure.volume_eq_prod, Measure.prod_prod, Real.volume_Ico, Real.volume_Ico]
  simp

private theorem integral_extraSquareTest_gridCell (i j : ℕ) {ε : ℝ}
    (hε : 0 ≤ ε) (hε' : ε < 1) :
    ∫ p in gridCell i j, extraSquareTest ε p = 1 := by
  have hper : Function.Periodic (retainedWeight ε) 1 :=
    fun t => by simp [retainedWeight, Int.fract_add_one]
  have hint (a b : ℝ) : IntervalIntegrable (retainedWeight ε) volume a b := by
    rw [intervalIntegrable_iff]
    have hm : MeasurableSet {t : ℝ | ε ≤ Int.fract t} :=
      measurableSet_le measurable_const measurable_fract
    have heq : retainedWeight ε = {t : ℝ | ε ≤ Int.fract t}.indicator (fun _ => (1 - ε)⁻¹) := by
      ext t; by_cases ht : ε ≤ Int.fract t <;> simp [retainedWeight, indicator, ht]
    rw [heq]; exact (integrableOn_const measure_Ioc_lt_top.ne).indicator hm
  have h01 : ∫ t in (0 : ℝ)..1, retainedWeight ε t = 1 := by
    have h1 := integral_retainedWeight 1 hε hε'
    have hsub : ∫ t in (1 : ℝ)..(1 + ε), retainedWeight ε t = 0 := by
      rw [intervalIntegral.integral_of_le (by linarith), ← integral_Ico_eq_integral_Ioc]
      refine setIntegral_eq_zero_of_forall_eq_zero fun t ⟨ht0, ht1⟩ => ?_
      have hfr : Int.fract t = t - 1 := by
        have h1' : t = (1 : ℤ) + (t - 1) := by push_cast; ring
        conv_lhs => rw [h1']
        rw [Int.fract_intCast_add, Int.fract_eq_self.mpr ⟨by linarith, by linarith⟩]
      simp [retainedWeight, hfr, show ¬ ε ≤ t - 1 by linarith]
    have hadj := intervalIntegral.integral_add_adjacent_intervals (hint 0 1) (hint 1 (1 + ε))
    push_cast at h1
    linarith
  have hone (n : ℕ) : ∫ t in Ico (n : ℝ) ((n : ℝ) + 1), retainedWeight ε t = 1 := by
    rw [integral_Ico_eq_integral_Ioc, ← intervalIntegral.integral_of_le (by linarith),
      hper.intervalIntegral_add_eq (n : ℝ) 0, zero_add, h01]
  rw [gridCell]
  unfold extraSquareTest
  rw [Measure.volume_eq_prod, setIntegral_prod_mul, hone, hone, mul_one]

/-- The periodic `ε`-slit set covers at most `2 * ε` of any unit grid cell. -/
private theorem volume_gridCell_inter_slitSet_le (i j : ℕ) {ε : ℝ}
    (hε : 0 ≤ ε) :
    volume.real (gridCell i j ∩ slitSet ε) ≤ 2 * ε := by
  have hsub : gridCell i j ∩ slitSet ε ⊆
      (Ico (i : ℝ) ((i : ℝ) + ε) ×ˢ Ico (j : ℝ) ((j : ℝ) + 1)) ∪
      (Ico (i : ℝ) ((i : ℝ) + 1) ×ˢ Ico (j : ℝ) ((j : ℝ) + ε)) := by
    rintro ⟨x, y⟩ ⟨⟨⟨hx0, hx1⟩, ⟨hy0, hy1⟩⟩, hslit⟩
    have hfx : Int.fract x = x - i := by
      have h1 : x = (i : ℤ) + (x - i) := by push_cast; ring
      conv_lhs => rw [h1]
      rw [Int.fract_intCast_add, Int.fract_eq_self.mpr ⟨by linarith, by linarith⟩]
    have hfy : Int.fract y = y - j := by
      have h1 : y = (j : ℤ) + (y - j) := by push_cast; ring
      conv_lhs => rw [h1]
      rw [Int.fract_intCast_add, Int.fract_eq_self.mpr ⟨by linarith, by linarith⟩]
    rcases hslit with hx | hy
    · left; exact ⟨⟨hx0, by linarith⟩, ⟨hy0, hy1⟩⟩
    · right; exact ⟨⟨hx0, hx1⟩, ⟨hy0, by linarith⟩⟩
  have hvol1 : volume (Ico (i : ℝ) ((i : ℝ) + ε) ×ˢ Ico (j : ℝ) ((j : ℝ) + 1)) =
      ENNReal.ofReal ε := by
    rw [Measure.volume_eq_prod, Measure.prod_prod, Real.volume_Ico, Real.volume_Ico]
    simp
  have hvol2 : volume (Ico (i : ℝ) ((i : ℝ) + 1) ×ˢ Ico (j : ℝ) ((j : ℝ) + ε)) =
      ENNReal.ofReal ε := by
    rw [Measure.volume_eq_prod, Measure.prod_prod, Real.volume_Ico, Real.volume_Ico]
    simp
  have hle : volume (gridCell i j ∩ slitSet ε) ≤ ENNReal.ofReal (2 * ε) := by
    calc volume (gridCell i j ∩ slitSet ε)
        ≤ volume ((Ico (i : ℝ) ((i : ℝ) + ε) ×ˢ Ico (j : ℝ) ((j : ℝ) + 1)) ∪
            (Ico (i : ℝ) ((i : ℝ) + 1) ×ˢ Ico (j : ℝ) ((j : ℝ) + ε))) := measure_mono hsub
      _ ≤ volume (Ico (i : ℝ) ((i : ℝ) + ε) ×ˢ Ico (j : ℝ) ((j : ℝ) + 1)) +
            volume (Ico (i : ℝ) ((i : ℝ) + 1) ×ˢ Ico (j : ℝ) ((j : ℝ) + ε)) :=
          measure_union_le ..
      _ = ENNReal.ofReal ε + ENNReal.ofReal ε := by rw [hvol1, hvol2]
      _ = ENNReal.ofReal (2 * ε) := by
          rw [← ENNReal.ofReal_add hε hε, two_mul]
  rw [measureReal_def]
  exact (ENNReal.toReal_mono ENNReal.ofReal_ne_top hle).trans_eq
    (ENNReal.toReal_ofReal (by linarith))

/-! ## Section 2: Border and mixed-cell estimates via local orientation stability -/

/-- Outer `ε`-border `B_ε = rect (k + ε) (k + ε) \ [0, k)^2`. -/
private def outerBorder (k : ℕ) (ε : ℝ) : Set Point :=
  rect (k + ε) (k + ε) \ (Ico (0 : ℝ) k ×ˢ Ico (0 : ℝ) k)

private theorem measurableSet_outerBorder (k : ℕ) (ε : ℝ) :
    MeasurableSet (outerBorder k ε) :=
  (measurableSet_Icc.prod measurableSet_Icc).diff (measurableSet_Ico.prod measurableSet_Ico)

/-- `extraSquareTest ε` vanishes a.e. on `outerBorder k ε` (everywhere except the top/right
boundary lines `x = k + ε` and `y = k + ε`). -/
private theorem outerBorder_ae_subset_slitSet (k : ℕ) {ε : ℝ} (hε' : ε < 1) :
    volume (outerBorder k ε \ slitSet ε) = 0 := by
  have hsub : outerBorder k ε \ slitSet ε ⊆
      ({(k : ℝ) + ε} ×ˢ univ) ∪ (univ ×ˢ {(k : ℝ) + ε}) := by
    rintro ⟨x, y⟩ ⟨⟨⟨⟨hx0, hx1⟩, ⟨hy0, hy1⟩⟩, hnot⟩, hns⟩
    by_contra h
    simp only [mem_union, mem_prod, mem_singleton_iff, mem_univ, and_true, true_and, not_or] at h
    have hxlt : x < (k : ℝ) + ε := lt_of_le_of_ne hx1 h.1
    have hylt : y < (k : ℝ) + ε := lt_of_le_of_ne hy1 h.2
    have hge : (k : ℝ) ≤ x ∨ (k : ℝ) ≤ y := by
      by_contra hlt; push Not at hlt
      exact hnot ⟨⟨hx0, hlt.1⟩, ⟨hy0, hlt.2⟩⟩
    apply hns
    rcases hge with hxk | hyk
    · left
      have hfr : Int.fract x = x - k := by
        have h1 : x = (k : ℤ) + (x - k) := by push_cast; ring
        conv_lhs => rw [h1]
        rw [Int.fract_intCast_add, Int.fract_eq_self.mpr ⟨by linarith, by linarith⟩]
      linarith
    · right
      have hfr : Int.fract y = y - k := by
        have h1 : y = (k : ℤ) + (y - k) := by push_cast; ring
        conv_lhs => rw [h1]
        rw [Int.fract_intCast_add, Int.fract_eq_self.mpr ⟨by linarith, by linarith⟩]
      linarith
  have hnull1 : volume ({(k : ℝ) + ε} ×ˢ (univ : Set ℝ)) = 0 := by
    rw [Measure.volume_eq_prod, Measure.prod_prod, measure_singleton, zero_mul]
  have hnull2 : volume ((univ : Set ℝ) ×ˢ {(k : ℝ) + ε}) = 0 := by
    rw [Measure.volume_eq_prod, Measure.prod_prod, measure_singleton, mul_zero]
  exact measure_mono_null hsub (measure_union_null hnull1 hnull2)

/-- Each unit square meets `outerBorder k ε` in area at most `4 * ε`. -/
private theorem volume_outerBorder_inter_tile_le (k : ℕ) {ε : ℝ} (hε : 0 ≤ ε) (q : UnitSquare) :
    volume.real (outerBorder k ε ∩ q.openTile) ≤ 4 * ε := by
  have hsub : outerBorder k ε ∩ q.openTile ⊆
      (Icc (k : ℝ) ((k : ℝ) + ε) ×ˢ Icc (q.center.2 - 1) (q.center.2 + 1)) ∪
      (Icc (q.center.1 - 1) (q.center.1 + 1) ×ˢ Icc (k : ℝ) ((k : ℝ) + ε)) := by
    rintro p ⟨⟨⟨⟨hx0, hx1⟩, ⟨hy0, hy1⟩⟩, hnot⟩, hq⟩
    have hd := q.closedTile_subset_disk (q.openTile_subset_closedTile hq)
    change dist (Complex.measurableEquivRealProd.symm p)
      (Complex.measurableEquivRealProd.symm q.center) < 1 at hd
    rw [dist_eq_norm] at hd
    let z := Complex.measurableEquivRealProd.symm p - Complex.measurableEquivRealProd.symm q.center
    have hpx : |p.1 - q.center.1| < 1 := (Complex.abs_re_le_norm z).trans_lt hd
    have hpy : |p.2 - q.center.2| < 1 := (Complex.abs_im_le_norm z).trans_lt hd
    have hpx' := abs_lt.mp hpx
    have hpy' := abs_lt.mp hpy
    have hge : (k : ℝ) ≤ p.1 ∨ (k : ℝ) ≤ p.2 := by
      by_contra hlt; push Not at hlt
      exact hnot ⟨⟨hx0, hlt.1⟩, ⟨hy0, hlt.2⟩⟩
    rcases hge with hxk | hyk
    · left; exact ⟨⟨hxk, hx1⟩, ⟨by linarith, by linarith⟩⟩
    · right; exact ⟨⟨by linarith, by linarith⟩, ⟨hyk, hy1⟩⟩
  have hv1 : volume (Icc (k : ℝ) ((k : ℝ) + ε) ×ˢ Icc (q.center.2 - 1) (q.center.2 + 1)) =
      ENNReal.ofReal (2 * ε) := by
    rw [Measure.volume_eq_prod, Measure.prod_prod, Real.volume_Icc, Real.volume_Icc,
      show (k : ℝ) + ε - k = ε by ring, show q.center.2 + 1 - (q.center.2 - 1) = 2 by ring,
      ← ENNReal.ofReal_mul hε, mul_comm]
  have hv2 : volume (Icc (q.center.1 - 1) (q.center.1 + 1) ×ˢ Icc (k : ℝ) ((k : ℝ) + ε)) =
      ENNReal.ofReal (2 * ε) := by
    rw [Measure.volume_eq_prod, Measure.prod_prod, Real.volume_Icc, Real.volume_Icc,
      show (k : ℝ) + ε - k = ε by ring, show q.center.1 + 1 - (q.center.1 - 1) = 2 by ring,
      ← ENNReal.ofReal_mul (by norm_num : (0 : ℝ) ≤ 2)]
  have hle : volume (outerBorder k ε ∩ q.openTile) ≤ ENNReal.ofReal (4 * ε) := by
    calc volume (outerBorder k ε ∩ q.openTile)
        ≤ volume ((Icc (k : ℝ) ((k : ℝ) + ε) ×ˢ Icc (q.center.2 - 1) (q.center.2 + 1)) ∪
            (Icc (q.center.1 - 1) (q.center.1 + 1) ×ˢ Icc (k : ℝ) ((k : ℝ) + ε))) :=
          measure_mono hsub
      _ ≤ ENNReal.ofReal (2 * ε) + ENNReal.ofReal (2 * ε) :=
          (measure_union_le ..).trans_eq (by rw [hv1, hv2])
      _ = ENNReal.ofReal (4 * ε) := by
          rw [← ENNReal.ofReal_add (by linarith) (by linarith)]; congr 1; ring
  rw [measureReal_def]
  exact (ENNReal.toReal_mono ENNReal.ofReal_ne_top hle).trans_eq
    (ENNReal.toReal_ofReal (by linarith))

/-- Sum of `localWaste U r` over the centers of a finite disjoint family of unit squares. -/
private theorem sum_localWaste_centers_le {ι : Type*} [Fintype ι] (tile : ι → UnitSquare)
    (hd : Pairwise fun i j => Disjoint (tile i).openTile (tile j).openTile)
    (U : Set Point) (r : ℝ) (hfin : volume U ≠ ⊤) :
    ∑ i : ι, (localWaste U r (tile i).center).toReal ≤
      (diskArea (r + 1 + 1)).toReal * (volume U).toReal := by
  have htsum := tsum_tile_sup_localWaste_le tile hd U r
  have hsum_le : ∑ i : ι, localWaste U r (tile i).center ≤
      diskArea (r + 1 + 1) * volume U := by
    calc ∑ i : ι, localWaste U r (tile i).center
        ≤ ∑ i : ι, ⨆ p ∈ (tile i).closedTile, localWaste U r p :=
          Finset.sum_le_sum fun i _ =>
            le_iSup₂_of_le (tile i).center ((tile i).openTile_subset_closedTile
              (tile i).center_mem_openTile) le_rfl
      _ = ∑' i : ι, ⨆ p ∈ (tile i).closedTile, localWaste U r p := (tsum_fintype _).symm
      _ ≤ diskArea (r + 1 + 1) * volume U := htsum
  have hne : diskArea (r + 1 + 1) * volume U ≠ ⊤ :=
    ENNReal.mul_ne_top (diskArea_ne_top _) hfin
  rw [← ENNReal.toReal_sum (fun i _ => localWaste_ne_top U r (tile i).center),
    ← ENNReal.toReal_mul]
  exact ENNReal.toReal_mono hne hsum_le

/-- Border large-tilt area bound:
`volume.real (outerBorder k ε ∩ Ω_{> s}) ≤ C_B * ε * P.waste / s`. -/
private theorem border_large_area_le {C_stab : ℝ} (hC_pos : 0 < C_stab)
    (hStab : ∀ (ι : Type) (tile : ι → UnitSquare),
      (Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile) →
      ∀ (p : Point) (a b : ι), (disk p 4 ∩ (tile a).closedTile).Nonempty →
        (disk p 4 ∩ (tile b).closedTile).Nonempty →
        orientationDist (tile a).angle (tile b).angle ≤
          C_stab * (localWaste (⋃ i, (tile i).closedTile)ᶜ 10 p).toReal)
    {k m : ℕ} {ε s : ℝ} (hε : 0 ≤ ε) (hε' : ε ≤ 1 / 2) (hs : 0 < s)
    (P : Packing (Fin (k ^ 2 + m)) (k + ε) (k + ε)) :
    let Ωlarge : Set Point :=
      ⋃ i ∈ (Finset.univ.filter fun i : Fin (k ^ 2 + m) => s < (P.tile i).inclination),
        (P.tile i).openTile
    volume.real (outerBorder k ε ∩ Ωlarge) ≤
      (4 * C_stab * (diskArea (11 + 1 + 1)).toReal) * ε * P.waste / s := by
  classical
  intro Ωlarge
  have hside : 0 ≤ (k : ℝ) + ε := by positivity
  let L : Finset (Fin (k ^ 2 + m)) :=
    Finset.univ.filter fun i => s < (P.tile i).inclination
  let LB : Finset (Fin (k ^ 2 + m)) :=
    L.filter fun i => (outerBorder k ε ∩ (P.tile i).openTile).Nonempty
  have hsub : outerBorder k ε ∩ Ωlarge ⊆ ⋃ i ∈ LB, (outerBorder k ε ∩ (P.tile i).openTile) := by
    intro p ⟨hpB, hpΩ⟩
    simp only [Ωlarge, mem_iUnion] at hpΩ
    obtain ⟨i, hiL, hpi⟩ := hpΩ
    exact mem_iUnion₂.mpr ⟨i, Finset.mem_filter.mpr ⟨hiL, ⟨p, hpB, hpi⟩⟩, hpB, hpi⟩
  have hvol_le : volume.real (outerBorder k ε ∩ Ωlarge) ≤ 4 * ε * (LB.card : ℝ) := by
    have h1 : volume (outerBorder k ε ∩ Ωlarge) ≤
        ∑ i ∈ LB, volume (outerBorder k ε ∩ (P.tile i).openTile) :=
      (measure_mono hsub).trans (measure_biUnion_finset_le LB _)
    have hfin (i : Fin (k ^ 2 + m)) : volume (outerBorder k ε ∩ (P.tile i).openTile) ≠ ⊤ :=
      ne_top_of_le_ne_top (by simp) (measure_mono inter_subset_right)
    calc volume.real (outerBorder k ε ∩ Ωlarge)
        ≤ (∑ i ∈ LB, volume (outerBorder k ε ∩ (P.tile i).openTile)).toReal :=
          ENNReal.toReal_mono (ENNReal.sum_ne_top.mpr fun i _ => hfin i) h1
      _ = ∑ i ∈ LB, volume.real (outerBorder k ε ∩ (P.tile i).openTile) := by
          rw [ENNReal.toReal_sum fun i _ => hfin i]; rfl
      _ ≤ ∑ _ ∈ LB, (4 * ε) :=
          Finset.sum_le_sum fun i _ => volume_outerBorder_inter_tile_le k hε (P.tile i)
      _ = 4 * ε * (LB.card : ℝ) := by rw [Finset.sum_const, nsmul_eq_mul, mul_comm]
  -- Every tile `i ∈ LB` is within distance `ε ≤ 1/2 < 4` of an exterior axis-parallel cell.
  let Uext : Set Point := (⋃ z, (P.pinwheelCompletion z).closedTile)ᶜ
  have hUext_vol : volume Uext = ENNReal.ofReal P.waste :=
    P.volume_pinwheelCompletion_uncovered hside
  have hcard_le : (LB.card : ℝ) * s ≤
      C_stab * (diskArea (11 + 1 + 1)).toReal * P.waste := by
    have htile_lb : ∀ i ∈ LB, s ≤ C_stab * (localWaste Uext 11 (P.tile i).center).toReal := by
      intro i hi
      obtain ⟨hiL, ⟨x, hxB, hxq⟩⟩ := Finset.mem_filter.mp hi
      have hinc : s < (P.tile i).inclination := (Finset.mem_filter.mp hiL).2
      have hx_closed : x ∈ (P.tile i).closedTile := (P.tile i).openTile_subset_closedTile hxq
      have hx_in_disk : x ∈ disk x 4 := by
        change dist (Complex.measurableEquivRealProd.symm x)
          (Complex.measurableEquivRealProd.symm x) < 4
        simp
      -- Find an exterior cell meeting `disk x 4`.
      have hex_ext : ∃ w : ExteriorQuadrant × (ℕ × ℕ),
          (disk x 4 ∩ (P.pinwheelCompletion (Sum.inr w)).closedTile).Nonempty := by
        rcases hxB with ⟨⟨⟨hx0, hx1⟩, ⟨hy0, hy1⟩⟩, hnot⟩
        have hge : (k : ℝ) ≤ x.1 ∨ (k : ℝ) ≤ x.2 := by
          by_contra hlt; push Not at hlt
          exact hnot ⟨⟨hx0, hlt.1⟩, ⟨hy0, hlt.2⟩⟩
        rcases hge with hxk | hyk
        · obtain ⟨z, hz⟩ := exists_right_cell ((k : ℝ) + ε) ((k : ℝ) + ε) hy1
          refine ⟨(ExteriorQuadrant.right, z), ((k : ℝ) + ε, x.2), ?_, hz⟩
          change dist (Complex.measurableEquivRealProd.symm ((k : ℝ) + ε, x.2))
            (Complex.measurableEquivRealProd.symm x) < 4
          rw [dist_eq_norm, ← sq_lt_sq₀ (norm_nonneg _) (by norm_num), Complex.sq_norm]
          change ((k : ℝ) + ε - x.1) * ((k : ℝ) + ε - x.1) + (x.2 - x.2) * (x.2 - x.2) < 4 ^ 2
          nlinarith
        · obtain ⟨z, hz⟩ := exists_top_cell ((k : ℝ) + ε) ((k : ℝ) + ε) hx0
          refine ⟨(ExteriorQuadrant.top, z), (x.1, (k : ℝ) + ε), ?_, hz⟩
          change dist (Complex.measurableEquivRealProd.symm (x.1, (k : ℝ) + ε))
            (Complex.measurableEquivRealProd.symm x) < 4
          rw [dist_eq_norm, ← sq_lt_sq₀ (norm_nonneg _) (by norm_num), Complex.sq_norm]
          change (x.1 - x.1) * (x.1 - x.1) + ((k : ℝ) + ε - x.2) * ((k : ℝ) + ε - x.2) < 4 ^ 2
          nlinarith
      obtain ⟨w, hw⟩ := hex_ext
      have hdist := hStab _ P.pinwheelCompletion (P.pinwheelCompletion_disjoint hside hside)
        x (Sum.inl i) (Sum.inr w) ⟨x, hx_in_disk, hx_closed⟩ hw
      have hinc_eq : (P.tile i).inclination =
          orientationDist (P.pinwheelCompletion (Sum.inl i)).angle
            (P.pinwheelCompletion (Sum.inr w)).angle := by
        simpa [Packing.pinwheelCompletion, exterior_cell_angle] using
          (P.tile i).inclination_eq_orientationDist
      have hmono : (localWaste Uext 10 x).toReal ≤ (localWaste Uext 11 (P.tile i).center).toReal :=
        ENNReal.toReal_mono (localWaste_ne_top _ _ _)
          (by simpa [show (10 : ℝ) + 1 = 11 by norm_num] using
            (P.tile i).localWaste_le_center hx_closed Uext 10)
      calc s ≤ (P.tile i).inclination := hinc.le
        _ ≤ C_stab * (localWaste Uext 10 x).toReal := hinc_eq ▸ hdist
        _ ≤ C_stab * (localWaste Uext 11 (P.tile i).center).toReal := by gcongr
    calc (LB.card : ℝ) * s
        = ∑ _ ∈ LB, s := by rw [Finset.sum_const, nsmul_eq_mul]
      _ ≤ ∑ i ∈ LB, C_stab * (localWaste Uext 11 (P.tile i).center).toReal :=
          Finset.sum_le_sum htile_lb
      _ ≤ ∑ i : Fin (k ^ 2 + m), C_stab * (localWaste Uext 11 (P.tile i).center).toReal :=
          Finset.sum_le_univ_sum_of_nonneg fun _ => by positivity
      _ = C_stab * ∑ i : Fin (k ^ 2 + m), (localWaste Uext 11 (P.tile i).center).toReal := by
          rw [← Finset.mul_sum]
      _ ≤ C_stab * ((diskArea (11 + 1 + 1)).toReal * (volume Uext).toReal) := by
          gcongr
          exact sum_localWaste_centers_le P.tile P.disjoint Uext 11
            (hUext_vol ▸ ENNReal.ofReal_ne_top)
      _ = C_stab * (diskArea (11 + 1 + 1)).toReal * P.waste := by
          rw [hUext_vol, ENNReal.toReal_ofReal (P.waste_nonneg hside hside)]; ring
  have hcard_div : (LB.card : ℝ) ≤
      C_stab * (diskArea (11 + 1 + 1)).toReal * P.waste / s :=
    (le_div_iff₀ hs).mpr hcard_le
  calc volume.real (outerBorder k ε ∩ Ωlarge)
      ≤ 4 * ε * (LB.card : ℝ) := hvol_le
    _ ≤ 4 * ε * (C_stab * (diskArea (11 + 1 + 1)).toReal * P.waste / s) := by gcongr
    _ = (4 * C_stab * (diskArea (11 + 1 + 1)).toReal) * ε * P.waste / s := by ring

/-- Mixed unit cells at angle cutoff `s`: cells `gridCell a.1 a.2` meeting both a tile of
inclination `≤ s` and a tile of inclination `> s`. -/
private def mixedCells {k m : ℕ} {ε : ℝ}
    (P : Packing (Fin (k ^ 2 + m)) (k + ε) (k + ε)) (s : ℝ) : Finset (Fin k × Fin k) := by
  classical
  exact Finset.univ.filter fun c =>
    (∃ i : Fin (k ^ 2 + m), (P.tile i).inclination ≤ s ∧
      (gridCell c.1.1 c.2.1 ∩ (P.tile i).openTile).Nonempty) ∧
    (∃ j : Fin (k ^ 2 + m), s < (P.tile j).inclination ∧
      (gridCell c.1.1 c.2.1 ∩ (P.tile j).openTile).Nonempty)

/-! ## Section 3: Unit-cell Type A/B/C split at a fixed threshold `s` -/

private theorem fixed_cutoff_bound {C_stab : ℝ} (hC_pos : 0 < C_stab)
    (hStab : ∀ (ι : Type) (tile : ι → UnitSquare),
      (Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile) →
      ∀ (p : Point) (a b : ι), (disk p 4 ∩ (tile a).closedTile).Nonempty →
        (disk p 4 ∩ (tile b).closedTile).Nonempty →
        orientationDist (tile a).angle (tile b).angle ≤
          C_stab * (localWaste (⋃ i, (tile i).closedTile)ᶜ 10 p).toReal)
    {k m : ℕ} {ε s : ℝ} (hε : 0 ≤ ε) (hε' : ε ≤ 1 / 2) (hs : 0 < s)
    (P : Packing (Fin (k ^ 2 + m)) (k + ε) (k + ε)) :
    (m : ℝ) + nonSlitWaste P ε ≤
      8 * ε * P.smallAngleEnergy s +
      (4 * C_stab * (diskArea (11 + 1 + 1)).toReal) * ε * P.waste / s +
      2 * ε * ((mixedCells P s).card : ℝ) := by
  classical
  have hε1 : ε < 1 := by linarith
  have hside : 0 ≤ (k : ℝ) + ε := by positivity
  let Ssmall : Finset (Fin (k ^ 2 + m)) := Finset.univ.filter fun i => (P.tile i).inclination ≤ s
  let Slarge : Finset (Fin (k ^ 2 + m)) := Finset.univ.filter fun i => s < (P.tile i).inclination
  let Ωsmall : Set Point := ⋃ i ∈ Ssmall, (P.tile i).openTile
  let Ωlarge : Set Point := ⋃ i ∈ Slarge, (P.tile i).openTile
  have hSdisj : Disjoint Ssmall Slarge := by
    rw [Finset.disjoint_left]; intro i h1 h2
    have := (Finset.mem_filter.mp h1).2
    have := (Finset.mem_filter.mp h2).2
    linarith
  have hSunion : Ssmall ∪ Slarge = Finset.univ := by
    ext i; simp only [Ssmall, Slarge, Finset.mem_union, Finset.mem_filter, Finset.mem_univ,
      true_and, iff_true]
    exact le_or_gt _ _
  have hint_rect : IntegrableOn (extraSquareTest ε) (rect (k + ε) (k + ε)) :=
    integrableOn_extraSquareTest_rect hside hε1
  have hfin_rect : volume (rect (k + ε) (k + ε)) ≠ ⊤ := by
    rw [Packing.volume_rect hside]; exact ENNReal.ofReal_ne_top
  have hΩlarge_sub : Ωlarge ⊆ rect (k + ε) (k + ε) :=
    iUnion₂_subset fun i _ => (P.tile i).openTile_subset_closedTile.trans (P.contained i)
  have hΩsmall_sub : Ωsmall ⊆ rect (k + ε) (k + ε) :=
    iUnion₂_subset fun i _ => (P.tile i).openTile_subset_closedTile.trans (P.contained i)
  have hΩlarge_meas : MeasurableSet Ωlarge :=
    MeasurableSet.biUnion Slarge.countable_toSet fun i _ => (P.tile i).isOpen_openTile.measurableSet
  have hΩsmall_meas : MeasurableSet Ωsmall :=
    MeasurableSet.biUnion Ssmall.countable_toSet fun i _ => (P.tile i).isOpen_openTile.measurableSet
  have hunc_meas : MeasurableSet P.uncovered :=
    (measurableSet_Icc.prod measurableSet_Icc).diff
      (MeasurableSet.iUnion fun i => (P.tile i).isClosed_closedTile.measurableSet)
  have hmeas_slit : MeasurableSet (slitSet ε) :=
    (measurableSet_lt (measurable_fract.comp measurable_fst) measurable_const).union
      (measurableSet_lt (measurable_fract.comp measurable_snd) measurable_const)
  -- Rewrite global balance splitting tiles at `s`.
  have hbal := extraSquareTest_global_balance hε hε1 P
  have hsum_split :
      ∑ i : Fin (k ^ 2 + m), (1 - ∫ p in (P.tile i).closedTile, extraSquareTest ε p) =
      (∑ i ∈ Ssmall, (1 - ∫ p in (P.tile i).closedTile, extraSquareTest ε p)) +
      (∑ i ∈ Slarge, (1 - ∫ p in (P.tile i).closedTile, extraSquareTest ε p)) := by
    rw [← Finset.sum_union hSdisj, hSunion]
  have hsmall_le :
      ∑ i ∈ Ssmall, (1 - ∫ p in (P.tile i).closedTile, extraSquareTest ε p) ≤
        8 * ε * P.smallAngleEnergy s := by
    calc ∑ i ∈ Ssmall, (1 - ∫ p in (P.tile i).closedTile, extraSquareTest ε p)
        ≤ ∑ i ∈ Ssmall, 8 * ε * (P.tile i).inclination ^ 2 :=
          Finset.sum_le_sum fun i _ => one_sub_integral_extraSquareTest_le_sq (P.tile i) hε hε'
      _ = 8 * ε * ∑ i ∈ Ssmall, (P.tile i).inclination ^ 2 := by rw [← Finset.mul_sum]
      _ = 8 * ε * P.smallAngleEnergy s := by
          congr 1
          unfold Packing.smallAngleEnergy
          rw [Finset.sum_filter]
  have hlarge_eq :
      ∑ i ∈ Slarge, (1 - ∫ p in (P.tile i).closedTile, extraSquareTest ε p) =
        ∫ p in Ωlarge, (1 - extraSquareTest ε p) := by
    have hdisj_i : Set.PairwiseDisjoint (↑Slarge : Set (Fin (k ^ 2 + m)))
        (fun i => (P.tile i).openTile) := fun i _ j _ hne => P.disjoint hne
    have hint_1m (i : Fin (k ^ 2 + m)) :
        IntegrableOn (fun p => 1 - extraSquareTest ε p) (P.tile i).openTile :=
      (integrableOn_const (by simp)).sub
        (hint_rect.mono_set ((P.tile i).openTile_subset_closedTile.trans (P.contained i)))
    rw [integral_biUnion_finset Slarge (fun i _ => (P.tile i).isOpen_openTile.measurableSet)
      hdisj_i (fun i _ => hint_1m i)]
    refine Finset.sum_congr rfl fun i _ => ?_
    have hsub := (P.tile i).openTile_subset_closedTile
    have hnull : volume ((P.tile i).closedTile \ (P.tile i).openTile) = 0 := by
      rw [measure_sdiff hsub (P.tile i).isOpen_openTile.measurableSet.nullMeasurableSet (by simp)]
      simp
    have hae : (P.tile i).closedTile =ᵐ[volume] (P.tile i).openTile :=
      ae_eq_set.mpr ⟨hnull, by rw [sdiff_eq_empty.mpr hsub]; simp⟩
    rw [setIntegral_congr_set hae,
      integral_sub (integrableOn_const (by simp))
        (hint_rect.mono_set (hsub.trans (P.contained i))),
      setIntegral_const, smul_eq_mul, mul_one, measureReal_def, UnitSquare.volume_openTile,
      ENNReal.toReal_one]
  -- Partition `rect (k + ε) (k + ε)` into `outerBorder k ε` and the `k^2` half-open cells.
  let cells : Finset (Fin k × Fin k) := Finset.univ
  have hcell_sub (c : Fin k × Fin k) : gridCell c.1.1 c.2.1 ⊆ rect (k + ε) (k + ε) := by
    rintro ⟨x, y⟩ ⟨⟨hx0, hx1⟩, ⟨hy0, hy1⟩⟩
    have hc1 : (c.1.1 : ℝ) + 1 ≤ k := by exact_mod_cast c.1.2
    have hc2 : (c.2.1 : ℝ) + 1 ≤ k := by exact_mod_cast c.2.2
    exact ⟨⟨by linarith [Nat.cast_nonneg (α := ℝ) c.1.1], by linarith⟩,
      ⟨by linarith [Nat.cast_nonneg (α := ℝ) c.2.1], by linarith⟩⟩
  have hcells_disj : Set.PairwiseDisjoint (↑cells : Set (Fin k × Fin k))
      (fun c => gridCell c.1.1 c.2.1) := by
    intro a _ b _ hab
    change Disjoint (gridCell a.1.1 a.2.1) (gridCell b.1.1 b.2.1)
    rw [disjoint_left]
    rintro ⟨x, y⟩ ⟨⟨hx1, hx2⟩, ⟨hy1, hy2⟩⟩ ⟨⟨hx3, hx4⟩, ⟨hy3, hy4⟩⟩
    apply hab
    have h1 : a.1.1 = b.1.1 := by
      have : ⌊x⌋₊ = a.1.1 := Nat.floor_eq_iff (by linarith [Nat.cast_nonneg (α := ℝ) a.1.1]) |>.mpr
        ⟨hx1, hx2⟩
      have : ⌊x⌋₊ = b.1.1 := Nat.floor_eq_iff (by linarith [Nat.cast_nonneg (α := ℝ) b.1.1]) |>.mpr
        ⟨hx3, hx4⟩
      omega
    have h2 : a.2.1 = b.2.1 := by
      have : ⌊y⌋₊ = a.2.1 := Nat.floor_eq_iff (by linarith [Nat.cast_nonneg (α := ℝ) a.2.1]) |>.mpr
        ⟨hy1, hy2⟩
      have : ⌊y⌋₊ = b.2.1 := Nat.floor_eq_iff (by linarith [Nat.cast_nonneg (α := ℝ) b.2.1]) |>.mpr
        ⟨hy3, hy4⟩
      omega
    exact Prod.ext (Fin.ext h1) (Fin.ext h2)
  have hgrid_union : (⋃ c ∈ cells, gridCell c.1.1 c.2.1) = Ico (0 : ℝ) k ×ˢ Ico (0 : ℝ) k := by
    ext ⟨x, y⟩
    simp only [mem_iUnion, cells, Finset.mem_univ, exists_prop, true_and, gridCell, mem_prod,
      mem_Ico]
    constructor
    · rintro ⟨⟨a, b⟩, ⟨hx0, hx1⟩, ⟨hy0, hy1⟩⟩
      have ha : (a.1 : ℝ) + 1 ≤ k := by exact_mod_cast a.2
      have hb : (b.1 : ℝ) + 1 ≤ k := by exact_mod_cast b.2
      exact ⟨⟨by linarith [Nat.cast_nonneg (α := ℝ) a.1], by linarith⟩,
        ⟨by linarith [Nat.cast_nonneg (α := ℝ) b.1], by linarith⟩⟩
    · rintro ⟨⟨hx0, hx1⟩, ⟨hy0, hy1⟩⟩
      have ha : ⌊x⌋₊ < k := (Nat.floor_lt hx0).mpr hx1
      have hb : ⌊y⌋₊ < k := (Nat.floor_lt hy0).mpr hy1
      exact ⟨(⟨⌊x⌋₊, ha⟩, ⟨⌊y⌋₊, hb⟩), ⟨Nat.floor_le hx0, Nat.lt_floor_add_one x⟩,
        ⟨Nat.floor_le hy0, Nat.lt_floor_add_one y⟩⟩
  have hrect_part : rect (k + ε) (k + ε) =
      outerBorder k ε ∪ ⋃ c ∈ cells, gridCell c.1.1 c.2.1 := by
    rw [hgrid_union, outerBorder, union_comm]
    refine (union_sdiff_cancel ?_).symm
    exact Set.prod_mono (Ico_subset_Icc_self.trans (Icc_subset_Icc_right (by linarith)))
      (Ico_subset_Icc_self.trans (Icc_subset_Icc_right (by linarith)))
  have hborder_disj : Disjoint (outerBorder k ε) (⋃ c ∈ cells, gridCell c.1.1 c.2.1) := by
    rw [hgrid_union, outerBorder]; exact disjoint_sdiff_self_left
  -- Split `∫_{Ωlarge} (1 - W_ε)`, `∫_{P.uncovered} W_ε`, and `nonSlitWaste P ε`.
  have hsplit_int (A : Set Point) (hA_sub : A ⊆ rect (k + ε) (k + ε))
      (hA_meas : MeasurableSet A) (f : Point → ℝ) (hf : IntegrableOn f (rect (k + ε) (k + ε))) :
      ∫ p in A, f p =
        (∫ p in outerBorder k ε ∩ A, f p) +
        ∑ c ∈ cells, ∫ p in gridCell c.1.1 c.2.1 ∩ A, f p := by
    have hA_eq : A = (outerBorder k ε ∩ A) ∪ ⋃ c ∈ cells, (gridCell c.1.1 c.2.1 ∩ A) := by
      ext p; simp only [mem_union, mem_inter_iff, mem_iUnion]
      constructor
      · intro hpA
        have hpR : p ∈ rect (k + ε) (k + ε) := hA_sub hpA
        rw [hrect_part] at hpR
        rcases hpR with hpB | hpG
        · exact Or.inl ⟨hpB, hpA⟩
        · simp only [mem_iUnion] at hpG
          obtain ⟨c, hc, hpc⟩ := hpG
          exact Or.inr ⟨c, hc, hpc, hpA⟩
      · rintro (⟨_, hpA⟩ | ⟨_, _, _, hpA⟩) <;> exact hpA
    conv_lhs => rw [hA_eq]
    rw [setIntegral_union
      (hborder_disj.mono inter_subset_left (iUnion₂_mono fun _ _ => inter_subset_left))
      (MeasurableSet.biUnion cells.countable_toSet fun c _ =>
        (measurableSet_gridCell c.1.1 c.2.1).inter hA_meas)
      (hf.mono_set (inter_subset_right.trans hA_sub))
      (hf.mono_set (iUnion₂_subset fun _ _ => inter_subset_right.trans hA_sub))]
    congr 1
    exact integral_biUnion_finset cells
      (fun c _ => (measurableSet_gridCell c.1.1 c.2.1).inter hA_meas)
      (fun a ha b hb hab => (hcells_disj ha hb hab).mono inter_subset_left inter_subset_left)
      (fun c _ => hf.mono_set (inter_subset_right.trans hA_sub))
  have hint_1m_rect : IntegrableOn (fun p => 1 - extraSquareTest ε p) (rect (k + ε) (k + ε)) :=
    (integrableOn_const hfin_rect).sub hint_rect
  have hlarge_split := hsplit_int Ωlarge hΩlarge_sub hΩlarge_meas
    (fun p => 1 - extraSquareTest ε p) hint_1m_rect
  have hunc_split := hsplit_int P.uncovered sdiff_subset hunc_meas (extraSquareTest ε) hint_rect
  have hns_split : nonSlitWaste P ε =
      ∑ c ∈ cells, volume.real ((gridCell c.1.1 c.2.1 ∩ P.uncovered) \ slitSet ε) := by
    have hns_eq : P.uncovered \ slitSet ε =
        ((outerBorder k ε ∩ P.uncovered) \ slitSet ε) ∪
        ⋃ c ∈ cells, ((gridCell c.1.1 c.2.1 ∩ P.uncovered) \ slitSet ε) := by
      have h1 : P.uncovered = rect (k + ε) (k + ε) ∩ P.uncovered :=
        (inter_eq_right.mpr sdiff_subset).symm
      ext p; simp only [mem_sdiff, mem_union, mem_iUnion, mem_inter_iff]
      constructor
      · rintro ⟨hpU, hns⟩
        have hpR : p ∈ rect (k + ε) (k + ε) := sdiff_subset hpU
        rw [hrect_part] at hpR
        rcases hpR with hpB | hpG
        · exact Or.inl ⟨⟨hpB, hpU⟩, hns⟩
        · simp only [mem_iUnion] at hpG
          obtain ⟨c, hc, hpc⟩ := hpG
          exact Or.inr ⟨c, hc, ⟨hpc, hpU⟩, hns⟩
      · rintro (⟨⟨_, hpU⟩, hns⟩ | ⟨c, _, ⟨_, hpU⟩, hns⟩) <;> exact ⟨hpU, hns⟩
    have hborder_null : volume ((outerBorder k ε ∩ P.uncovered) \ slitSet ε) = 0 :=
      measure_mono_null (sdiff_subset_sdiff_left inter_subset_left)
        (outerBorder_ae_subset_slitSet k hε1)
    have hdisj_ns : Set.PairwiseDisjoint (↑cells : Set (Fin k × Fin k))
        (fun c => (gridCell c.1.1 c.2.1 ∩ P.uncovered) \ slitSet ε) :=
      fun a ha b hb hab => (hcells_disj ha hb hab).mono
        (sdiff_subset.trans inter_subset_left) (sdiff_subset.trans inter_subset_left)
    have hm_ns (c : Fin k × Fin k) :
        MeasurableSet ((gridCell c.1.1 c.2.1 ∩ P.uncovered) \ slitSet ε) :=
      ((measurableSet_gridCell c.1.1 c.2.1).inter hunc_meas).diff hmeas_slit
    have hfin_ns (c : Fin k × Fin k) :
        volume ((gridCell c.1.1 c.2.1 ∩ P.uncovered) \ slitSet ε) ≠ ⊤ :=
      ne_top_of_le_ne_top (by rw [volume_gridCell]; simp)
        (measure_mono (sdiff_subset.trans inter_subset_left))
    have hdrop_null :
        volume (((outerBorder k ε ∩ P.uncovered) \ slitSet ε) ∪
          ⋃ c ∈ cells, ((gridCell c.1.1 c.2.1 ∩ P.uncovered) \ slitSet ε)) =
        volume (⋃ c ∈ cells, ((gridCell c.1.1 c.2.1 ∩ P.uncovered) \ slitSet ε)) :=
      le_antisymm ((measure_union_le ..).trans (by rw [hborder_null, zero_add]))
        (measure_mono subset_union_right)
    rw [nonSlitWaste, measureReal_def, hns_eq, hdrop_null,
      measure_biUnion_finset hdisj_ns (fun c _ => hm_ns c),
      ENNReal.toReal_sum (fun c _ => hfin_ns c)]
    rfl
  -- Border contribution: `∫_{B_ε ∩ Ωlarge} (1 - W_ε) - ∫_{B_ε ∩ U} W_ε ≤ C_B * ε * E / s`.
  have hborder_le :
      (∫ p in outerBorder k ε ∩ Ωlarge, (1 - extraSquareTest ε p)) -
      (∫ p in outerBorder k ε ∩ P.uncovered, extraSquareTest ε p) ≤
        (4 * C_stab * (diskArea (11 + 1 + 1)).toReal) * ε * P.waste / s := by
    have h1 : ∫ p in outerBorder k ε ∩ Ωlarge, (1 - extraSquareTest ε p) ≤
        volume.real (outerBorder k ε ∩ Ωlarge) := by
      have hfin_b : volume (outerBorder k ε ∩ Ωlarge) ≠ ⊤ :=
        ne_top_of_le_ne_top hfin_rect (measure_mono (inter_subset_right.trans hΩlarge_sub))
      calc ∫ p in outerBorder k ε ∩ Ωlarge, (1 - extraSquareTest ε p)
          ≤ ∫ _ in outerBorder k ε ∩ Ωlarge, (1 : ℝ) :=
            setIntegral_mono_on (hint_1m_rect.mono_set (inter_subset_right.trans hΩlarge_sub))
              (integrableOn_const hfin_b)
              ((measurableSet_outerBorder k ε).inter hΩlarge_meas)
              fun p _ => by linarith [extraSquareTest_nonneg hε1 p]
        _ = volume.real (outerBorder k ε ∩ Ωlarge) := by
            rw [setIntegral_const, smul_eq_mul, mul_one]
    have h2 : 0 ≤ ∫ p in outerBorder k ε ∩ P.uncovered, extraSquareTest ε p :=
      setIntegral_nonneg ((measurableSet_outerBorder k ε).inter hunc_meas)
        fun p _ => extraSquareTest_nonneg hε1 p
    have h3 := border_large_area_le hC_pos hStab hε hε' hs P
    linarith
  -- Per-cell Type A / B / C bound!
  have hcell_le (c : Fin k × Fin k) :
      (∫ p in gridCell c.1.1 c.2.1 ∩ Ωlarge, (1 - extraSquareTest ε p)) -
      (∫ p in gridCell c.1.1 c.2.1 ∩ P.uncovered, extraSquareTest ε p) +
      volume.real ((gridCell c.1.1 c.2.1 ∩ P.uncovered) \ slitSet ε) ≤
        if c ∈ mixedCells P s then 2 * ε else 0 := by
    let C := gridCell c.1.1 c.2.1
    have hC_meas : MeasurableSet C := measurableSet_gridCell c.1.1 c.2.1
    have hC_sub : C ⊆ rect (k + ε) (k + ε) := hcell_sub c
    have hC_fin : volume C ≠ ⊤ := by rw [volume_gridCell]; simp
    have hY_le : volume.real ((C ∩ P.uncovered) \ slitSet ε) ≤
        ∫ p in C ∩ P.uncovered, extraSquareTest ε p := by
      have hm_ns : MeasurableSet ((C ∩ P.uncovered) \ slitSet ε) :=
        (hC_meas.inter hunc_meas).diff hmeas_slit
      have hfin_ns : volume ((C ∩ P.uncovered) \ slitSet ε) ≠ ⊤ :=
        ne_top_of_le_ne_top hC_fin (measure_mono (sdiff_subset.trans inter_subset_left))
      calc volume.real ((C ∩ P.uncovered) \ slitSet ε)
          = ∫ _ in (C ∩ P.uncovered) \ slitSet ε, (1 : ℝ) := by
            rw [setIntegral_const, smul_eq_mul, mul_one]
        _ ≤ ∫ p in (C ∩ P.uncovered) \ slitSet ε, extraSquareTest ε p :=
            setIntegral_mono_on (integrableOn_const hfin_ns)
              (hint_rect.mono_set (sdiff_subset.trans (inter_subset_left.trans hC_sub)))
              hm_ns fun p hp => one_le_extraSquareTest_of_notMem_slitSet hε hε1 hp.2
        _ ≤ ∫ p in C ∩ P.uncovered, extraSquareTest ε p :=
            setIntegral_mono_set (hint_rect.mono_set (inter_subset_left.trans hC_sub))
              (ae_of_all _ (extraSquareTest_nonneg hε1)) (ae_of_all _ sdiff_subset)
    by_cases hA : C ∩ Ωlarge = ∅
    · -- Type A cell: no large tile meets `C`.
      have hnotmix : c ∉ mixedCells P s := by
        intro hm
        obtain ⟨_, ⟨j, hj, ⟨p, hpC, hpj⟩⟩⟩ := (Finset.mem_filter.mp hm).2
        have hpΩ : p ∈ Ωlarge :=
          mem_iUnion₂.mpr ⟨j, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hj⟩, hpj⟩
        exact Set.eq_empty_iff_forall_notMem.mp hA p ⟨hpC, hpΩ⟩
      rw [ite_eq_right hnotmix, hA, setIntegral_empty]
      linarith
    · by_cases hB : C ∩ Ωsmall = ∅
      · -- Type B cell: no small tile meets `C`, so `C =ᵐ (C ∩ Ωlarge) ⊔ (C ∩ P.uncovered)`.
        have hnotmix : c ∉ mixedCells P s := by
          intro hm
          obtain ⟨⟨i, hi, ⟨p, hpC, hpi⟩⟩, _⟩ := (Finset.mem_filter.mp hm).2
          have hpΩ : p ∈ Ωsmall :=
            mem_iUnion₂.mpr ⟨i, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hi⟩, hpi⟩
          exact Set.eq_empty_iff_forall_notMem.mp hB p ⟨hpC, hpΩ⟩
        rw [ite_eq_right hnotmix]
        -- Show `C` and `(C ∩ Ωlarge) ∪ (C ∩ P.uncovered)` differ by a null set!
        have hdisj_LU : Disjoint (C ∩ Ωlarge) (C ∩ P.uncovered) := by
          rw [disjoint_left]; rintro p ⟨_, hpL⟩ ⟨_, hpU⟩
          simp only [Ωlarge, mem_iUnion] at hpL
          obtain ⟨j, _, hpj⟩ := hpL
          exact hpU.2 (mem_iUnion.mpr ⟨j, (P.tile j).openTile_subset_closedTile hpj⟩)
        have hsub_C : (C ∩ Ωlarge) ∪ (C ∩ P.uncovered) ⊆ C :=
          union_subset inter_subset_left inter_subset_left
        have hdiff_null : volume (C \ ((C ∩ Ωlarge) ∪ (C ∩ P.uncovered))) = 0 := by
          have hsub_bdry : C \ ((C ∩ Ωlarge) ∪ (C ∩ P.uncovered)) ⊆
              ⋃ i : Fin (k ^ 2 + m), ((P.tile i).closedTile \ (P.tile i).openTile) := by
            intro p ⟨hpC, hnot⟩
            simp only [mem_union, mem_inter_iff, not_or, not_and] at hnot
            have hp_cov : p ∈ ⋃ i : Fin (k ^ 2 + m), (P.tile i).closedTile := by
              by_contra hnc
              exact hnot.2 hpC ⟨hC_sub hpC, hnc⟩
            obtain ⟨i, hpi⟩ := mem_iUnion.mp hp_cov
            refine mem_iUnion.mpr ⟨i, hpi, fun hopen => ?_⟩
            rcases le_or_gt (P.tile i).inclination s with hle | hgt
            · have hpS : p ∈ Ωsmall :=
                mem_iUnion₂.mpr ⟨i, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hle⟩, hopen⟩
              exact Set.eq_empty_iff_forall_notMem.mp hB p ⟨hpC, hpS⟩
            · have hpL : p ∈ Ωlarge :=
                mem_iUnion₂.mpr ⟨i, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hgt⟩, hopen⟩
              exact hnot.1 hpC hpL
          refine measure_mono_null hsub_bdry (measure_iUnion_null fun i => ?_)
          rw [measure_sdiff (P.tile i).openTile_subset_closedTile
            (P.tile i).isOpen_openTile.measurableSet.nullMeasurableSet (by simp)]
          simp
        have hae_C : C =ᵐ[volume] (C ∩ Ωlarge) ∪ (C ∩ P.uncovered) :=
          ae_eq_set.mpr ⟨hdiff_null, by rw [sdiff_eq_empty.mpr hsub_C]; simp⟩
        have hW_C : ∫ p in C, extraSquareTest ε p =
            (∫ p in C ∩ Ωlarge, extraSquareTest ε p) +
            (∫ p in C ∩ P.uncovered, extraSquareTest ε p) := by
          rw [setIntegral_congr_set hae_C,
            setIntegral_union hdisj_LU (hC_meas.inter hunc_meas)
              (hint_rect.mono_set (inter_subset_left.trans hC_sub))
              (hint_rect.mono_set (inter_subset_left.trans hC_sub))]
        have hW_one : ∫ p in C, extraSquareTest ε p = 1 :=
          integral_extraSquareTest_gridCell c.1.1 c.2.1 hε hε1
        have hvol_C : volume.real C =
            volume.real (C ∩ Ωlarge) + volume.real (C ∩ P.uncovered) := by
          rw [measureReal_def, measureReal_def, measureReal_def, measure_congr hae_C,
            measure_union hdisj_LU (hC_meas.inter hunc_meas),
            ENNReal.toReal_add (ne_top_of_le_ne_top hC_fin (measure_mono inter_subset_left))
              (ne_top_of_le_ne_top hC_fin (measure_mono inter_subset_left))]
        have hvol_one : volume.real C = 1 := by
          rw [measureReal_def, volume_gridCell, ENNReal.toReal_one]
        have hL_eq : ∫ p in C ∩ Ωlarge, (1 - extraSquareTest ε p) =
            volume.real (C ∩ Ωlarge) - ∫ p in C ∩ Ωlarge, extraSquareTest ε p := by
          rw [integral_sub
            (integrableOn_const (ne_top_of_le_ne_top hC_fin (measure_mono inter_subset_left)))
            (hint_rect.mono_set (inter_subset_left.trans hC_sub)),
            setIntegral_const, smul_eq_mul, mul_one]
        have hns_le_U : volume.real ((C ∩ P.uncovered) \ slitSet ε) ≤
            volume.real (C ∩ P.uncovered) :=
          measureReal_mono sdiff_subset
            (ne_top_of_le_ne_top hC_fin (measure_mono inter_subset_left))
        linarith
      · -- Type C (mixed) cell!
        have hmix : c ∈ mixedCells P s := by
          obtain ⟨p1, hp1C, hp1S⟩ := Set.nonempty_iff_ne_empty.mpr hB
          obtain ⟨p2, hp2C, hp2L⟩ := Set.nonempty_iff_ne_empty.mpr hA
          simp only [Ωsmall, mem_iUnion] at hp1S
          simp only [Ωlarge, mem_iUnion] at hp2L
          obtain ⟨i, hiS, hp1i⟩ := hp1S
          obtain ⟨j, hjL, hp2j⟩ := hp2L
          exact Finset.mem_filter.mpr ⟨Finset.mem_univ _,
            ⟨i, (Finset.mem_filter.mp hiS).2, ⟨p1, hp1C, hp1i⟩⟩,
            ⟨j, (Finset.mem_filter.mp hjL).2, ⟨p2, hp2C, hp2j⟩⟩⟩
        rw [ite_eq_left hmix]
        have hpos_part : ∫ p in C ∩ Ωlarge, (1 - extraSquareTest ε p) ≤ 2 * ε := by
          have hfin_CL : volume (C ∩ Ωlarge) ≠ ⊤ :=
            ne_top_of_le_ne_top hC_fin (measure_mono inter_subset_left)
          have hle_ind : ∀ p ∈ C ∩ Ωlarge,
              1 - extraSquareTest ε p ≤ (slitSet ε).indicator (fun _ => (1 : ℝ)) p := by
            intro p _
            by_cases hs : p ∈ slitSet ε
            · rw [indicator_of_mem hs]; linarith [extraSquareTest_nonneg hε1 p]
            · rw [indicator_of_notMem hs]
              linarith [one_le_extraSquareTest_of_notMem_slitSet hε hε1 hs]
          calc ∫ p in C ∩ Ωlarge, (1 - extraSquareTest ε p)
              ≤ ∫ p in C ∩ Ωlarge, (slitSet ε).indicator (fun _ => (1 : ℝ)) p :=
                setIntegral_mono_on (hint_1m_rect.mono_set (inter_subset_left.trans hC_sub))
                  ((integrableOn_const hfin_CL).indicator hmeas_slit)
                  (hC_meas.inter hΩlarge_meas) hle_ind
            _ = volume.real ((C ∩ Ωlarge) ∩ slitSet ε) := by
                rw [setIntegral_indicator hmeas_slit, setIntegral_const, smul_eq_mul, mul_one]
            _ ≤ volume.real (C ∩ slitSet ε) :=
                measureReal_mono (inter_subset_inter_left _ inter_subset_left)
                  (ne_top_of_le_ne_top hC_fin (measure_mono inter_subset_left))
            _ ≤ 2 * ε := volume_gridCell_inter_slitSet_le c.1.1 c.2.1 hε
        linarith
  -- Sum per-cell bounds over all `k^2` cells and combine with border + small-angle terms.
  have hcells_sum :
      (∑ c ∈ cells, ∫ p in gridCell c.1.1 c.2.1 ∩ Ωlarge, (1 - extraSquareTest ε p)) -
      (∑ c ∈ cells, ∫ p in gridCell c.1.1 c.2.1 ∩ P.uncovered, extraSquareTest ε p) +
      (∑ c ∈ cells, volume.real ((gridCell c.1.1 c.2.1 ∩ P.uncovered) \ slitSet ε)) ≤
        2 * ε * ((mixedCells P s).card : ℝ) := by
    have h1 : ∑ c ∈ cells,
        ((∫ p in gridCell c.1.1 c.2.1 ∩ Ωlarge, (1 - extraSquareTest ε p)) -
         (∫ p in gridCell c.1.1 c.2.1 ∩ P.uncovered, extraSquareTest ε p) +
         volume.real ((gridCell c.1.1 c.2.1 ∩ P.uncovered) \ slitSet ε)) ≤
        ∑ c ∈ cells, (if c ∈ mixedCells P s then 2 * ε else 0) :=
      Finset.sum_le_sum fun c _ => hcell_le c
    rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_ite, Finset.sum_const_zero,
      add_zero, Finset.sum_const, nsmul_eq_mul, mul_comm] at h1
    have hfilt : (cells.filter fun c => c ∈ mixedCells P s) = mixedCells P s := by
      ext c; simp [cells]
    rwa [hfilt] at h1
  linarith

/-! ## Section 4: Coarea averaging and Theorem 2 -/

/-- Coarea averaging over `s ∈ [t/2, t]`: there exists `s ∈ [t/2, t]` with
`#(mixedCells P s) ≤ C_M * P.waste / t`. -/
private theorem exists_cutoff_mixedCells_le {C_stab : ℝ} (hC_pos : 0 < C_stab)
    (hStab : ∀ (ι : Type) (tile : ι → UnitSquare),
      (Pairwise fun i k => Disjoint (tile i).openTile (tile k).openTile) →
      ∀ (p : Point) (a b : ι), (disk p 4 ∩ (tile a).closedTile).Nonempty →
        (disk p 4 ∩ (tile b).closedTile).Nonempty →
        orientationDist (tile a).angle (tile b).angle ≤
          C_stab * (localWaste (⋃ i, (tile i).closedTile)ᶜ 10 p).toReal)
    {k m : ℕ} {ε t : ℝ} (hε : 0 ≤ ε) (ht : 0 < t)
    (P : Packing (Fin (k ^ 2 + m)) (k + ε) (k + ε)) (hE : 0 < P.waste) :
    ∃ s ∈ Icc (t / 2) t,
      ((mixedCells P s).card : ℝ) ≤
        (5 * C_stab * (diskArea (10 + 1 + 1)).toReal) * P.waste / t := by
  classical
  have hside : 0 ≤ (k : ℝ) + ε := by positivity
  let Uext : Set Point := (⋃ z, (P.pinwheelCompletion z).closedTile)ᶜ
  have hUext_vol : volume Uext = ENNReal.ofReal P.waste :=
    P.volume_pinwheelCompletion_uncovered hside
  -- Each cell `c = (a, b)` is `gridSquare (a, b)` with center `(a + 1/2, b + 1/2)`.
  let gSquare (c : Fin k × Fin k) : UnitSquare := gridSquare ((c.1.1 : ℤ), (c.2.1 : ℤ))
  have hg_disj : Pairwise fun a b : Fin k × Fin k =>
      Disjoint (gSquare a).openTile (gSquare b).openTile := by
    intro a b hab
    apply gridSquare_disjoint
    intro h
    apply hab
    have h1 : (a.1.1 : ℤ) = (b.1.1 : ℤ) := congrArg Prod.fst h
    have h2 : (a.2.1 : ℤ) = (b.2.1 : ℤ) := congrArg Prod.snd h
    exact Prod.ext (Fin.ext (by exact_mod_cast h1)) (Fin.ext (by exact_mod_cast h2))
  have hcell_in_disk (c : Fin k × Fin k) : gridCell c.1.1 c.2.1 ⊆ disk (gSquare c).center 4 := by
    intro p hp
    have hcl : p ∈ (gSquare c).closedTile := by
      rw [gridSquare_closed]
      exact ⟨⟨hp.1.1, hp.1.2.le⟩, ⟨hp.2.1, hp.2.2.le⟩⟩
    exact disk_mono _ (by norm_num : (1 : ℝ) ≤ 4) ((gSquare c).closedTile_subset_disk hcl)
  -- For each cell `c`, pick one reference inclination `α₀ c` (from any tile meeting `c`) and
  -- spread `r c := C_stab * (localWaste Uext 10 (gSquare c).center).toReal`.
  let spread (c : Fin k × Fin k) : ℝ :=
    C_stab * (localWaste Uext 10 (gSquare c).center).toReal
  have hspread_nonneg (c : Fin k × Fin k) : 0 ≤ spread c := by positivity
  let α₀ (c : Fin k × Fin k) : ℝ :=
    if h : ∃ i : Fin (k ^ 2 + m), (gridCell c.1.1 c.2.1 ∩ (P.tile i).openTile).Nonempty
    then (P.tile h.choose).inclination else 0
  let J (c : Fin k × Fin k) : Set ℝ := Icc (α₀ c - spread c) (α₀ c + spread c)
  have hmix_mem_J : ∀ (s : ℝ) (c : Fin k × Fin k), c ∈ mixedCells P s → s ∈ J c := by
    intro s c hc
    obtain ⟨⟨i, hi_le, ⟨p1, hp1C, hp1i⟩⟩, ⟨j, hj_gt, ⟨p2, hp2C, hp2j⟩⟩⟩ :=
      (Finset.mem_filter.mp hc).2
    have hex : ∃ idx : Fin (k ^ 2 + m), (gridCell c.1.1 c.2.1 ∩ (P.tile idx).openTile).Nonempty :=
      ⟨i, p1, hp1C, hp1i⟩
    have hα₀ : α₀ c = (P.tile hex.choose).inclination := dite_eq_left hex
    obtain ⟨p0, hp0C, hp0⟩ := hex.choose_spec
    have h0_disk : (disk (gSquare c).center 4 ∩
        (P.pinwheelCompletion (Sum.inl hex.choose)).closedTile).Nonempty :=
      ⟨p0, hcell_in_disk c hp0C, (P.tile hex.choose).openTile_subset_closedTile hp0⟩
    have h1_disk : (disk (gSquare c).center 4 ∩
        (P.pinwheelCompletion (Sum.inl i)).closedTile).Nonempty :=
      ⟨p1, hcell_in_disk c hp1C, (P.tile i).openTile_subset_closedTile hp1i⟩
    have h2_disk : (disk (gSquare c).center 4 ∩
        (P.pinwheelCompletion (Sum.inl j)).closedTile).Nonempty :=
      ⟨p2, hcell_in_disk c hp2C, (P.tile j).openTile_subset_closedTile hp2j⟩
    have hd1 := abs_le.mp ((abs_inclination_sub_le (P.tile i) (P.tile hex.choose)).trans
      (hStab _ P.pinwheelCompletion (P.pinwheelCompletion_disjoint hside hside)
        (gSquare c).center (Sum.inl i) (Sum.inl hex.choose) h1_disk h0_disk))
    have hd2 := abs_le.mp ((abs_inclination_sub_le (P.tile j) (P.tile hex.choose)).trans
      (hStab _ P.pinwheelCompletion (P.pinwheelCompletion_disjoint hside hside)
        (gSquare c).center (Sum.inl j) (Sum.inl hex.choose) h2_disk h0_disk))
    rw [mem_Icc, hα₀]
    exact ⟨by linarith [hd1.1], by linarith [hd2.2]⟩
  -- Bound `∑ c, volume.real (J c) ≤ 2 * C_stab * diskArea 12 * P.waste`.
  have hsum_J : ∑ c : Fin k × Fin k,
      ∫ s in Icc (t / 2) t, (J c).indicator (fun _ => (1 : ℝ)) s ≤
        2 * C_stab * (diskArea (10 + 1 + 1)).toReal * P.waste := by
    have h_one (c : Fin k × Fin k) :
        ∫ s in Icc (t / 2) t, (J c).indicator (fun _ => (1 : ℝ)) s ≤ 2 * spread c := by
      have hfin_J : volume (J c) ≠ ⊤ := by
        dsimp only [J]; rw [Real.volume_Icc]; exact ENNReal.ofReal_ne_top
      rw [setIntegral_indicator measurableSet_Icc, setIntegral_const, smul_eq_mul, mul_one]
      calc volume.real (Icc (t / 2) t ∩ J c)
          ≤ volume.real (J c) := measureReal_mono inter_subset_right hfin_J
        _ = 2 * spread c := by
            rw [measureReal_def, Real.volume_Icc,
              show α₀ c + spread c - (α₀ c - spread c) = 2 * spread c by ring,
              ENNReal.toReal_ofReal (by linarith [hspread_nonneg c])]
    calc ∑ c : Fin k × Fin k, ∫ s in Icc (t / 2) t, (J c).indicator (fun _ => (1 : ℝ)) s
        ≤ ∑ c : Fin k × Fin k, 2 * spread c := Finset.sum_le_sum fun c _ => h_one c
      _ = 2 * C_stab * ∑ c : Fin k × Fin k, (localWaste Uext 10 (gSquare c).center).toReal := by
          simp only [spread, ← Finset.mul_sum]; ring
      _ ≤ 2 * C_stab * ((diskArea (10 + 1 + 1)).toReal * (volume Uext).toReal) := by
          gcongr
          exact sum_localWaste_centers_le gSquare hg_disj Uext 10
            (hUext_vol ▸ ENNReal.ofReal_ne_top)
      _ = 2 * C_stab * (diskArea (10 + 1 + 1)).toReal * P.waste := by
          rw [hUext_vol, ENNReal.toReal_ofReal (P.waste_nonneg hside hside)]; ring
  -- Now argue by contradiction: if every `s ∈ [t/2, t]` exceeded the bound, integrating over
  -- `[t/2, t]` contradicts `hsum_J`!
  let B : ℝ := (5 * C_stab * (diskArea (10 + 1 + 1)).toReal) * P.waste / t
  by_contra h
  push Not at h
  have hint_J (c : Fin k × Fin k) :
      IntegrableOn ((J c).indicator fun _ => (1 : ℝ)) (Icc (t / 2) t) :=
    (integrableOn_const measure_Icc_lt_top.ne).indicator measurableSet_Icc
  have hpt : ∀ s ∈ Icc (t / 2) t,
      B ≤ ∑ c : Fin k × Fin k, (J c).indicator (fun _ => (1 : ℝ)) s := by
    intro s hs
    have hcard_le : ((mixedCells P s).card : ℝ) ≤
        ∑ c : Fin k × Fin k, (J c).indicator (fun _ => (1 : ℝ)) s := by
      calc ((mixedCells P s).card : ℝ)
          = ∑ _ ∈ mixedCells P s, (1 : ℝ) := by rw [Finset.sum_const, nsmul_eq_mul, mul_one]
        _ = ∑ c ∈ mixedCells P s, (J c).indicator (fun _ => (1 : ℝ)) s :=
            Finset.sum_congr rfl fun c hc =>
              (indicator_of_mem (hmix_mem_J s c hc) (fun _ => (1 : ℝ))).symm
        _ ≤ ∑ c : Fin k × Fin k, (J c).indicator (fun _ => (1 : ℝ)) s :=
            Finset.sum_le_univ_sum_of_nonneg fun c => indicator_nonneg (fun _ _ => zero_le_one) s
    dsimp only [B]
    linarith [h s hs]
  have hint_B : B * (t / 2) ≤
      ∑ c : Fin k × Fin k, ∫ s in Icc (t / 2) t, (J c).indicator (fun _ => (1 : ℝ)) s := by
    have h1 := setIntegral_mono_on (integrableOn_const measure_Icc_lt_top.ne)
      (integrable_finsetSum _ fun c _ => hint_J c) measurableSet_Icc hpt
    rw [setIntegral_const, smul_eq_mul, measureReal_def, Real.volume_Icc,
      show t - t / 2 = t / 2 by ring, ENNReal.toReal_ofReal (by linarith), mul_comm,
      integral_finsetSum _ fun c _ => hint_J c] at h1
    exact h1
  have hdisk_pos : 0 < (diskArea (10 + 1 + 1)).toReal := by
    unfold diskArea
    rw [ENNReal.toReal_mul, ENNReal.toReal_pow, ENNReal.toReal_ofReal (by norm_num)]
    have hpi : 0 < (NNReal.pi : ℝ≥0∞).toReal := by
      rw [ENNReal.coe_toReal]; exact Real.pi_pos
    positivity
  let W : ℝ := C_stab * (diskArea (10 + 1 + 1)).toReal * P.waste
  have hW_pos : 0 < W := by dsimp only [W]; positivity
  have hBt : B * (t / 2) = (5 / 2) * W := by
    dsimp only [B, W]; field_simp
  have hsum_J' : ∑ c : Fin k × Fin k,
      ∫ s in Icc (t / 2) t, (J c).indicator (fun _ => (1 : ℝ)) s ≤ 2 * W := by
    dsimp only [W]; linarith
  linarith

/-- **Theorem 2 (Waste-energy bound at cutoff):**
There exists an absolute constant `K > 0` such that for all `k, m : ℕ`, `ε ∈ [0, 1/2]`, and
every packing `P` of `k^2 + m` squares in `[0, k + ε]^2` with waste `P.waste ≥ 1`,
```
  m + nonSlitWaste P ε ≤ K * ε * P.waste ^ (5 / 3).
``` -/
theorem exists_extra_add_nonSlitWaste_le_rpow :
    ∃ K : ℝ, 0 < K ∧ ∀ {k m : ℕ} {ε : ℝ}, 0 ≤ ε → ε ≤ 1 / 2 →
      ∀ P : Packing (Fin (k ^ 2 + m)) (k + ε) (k + ε), 1 ≤ P.waste →
        (m : ℝ) + nonSlitWaste P ε ≤ K * ε * P.waste ^ (5 / 3 : ℝ) := by
  obtain ⟨A, hA, hRig⟩ := exists_realRectangleRigidity
  obtain ⟨C_stab, hC_pos, hStab⟩ := exists_orientationDist_le_localWaste.{0}
  let K : ℝ := 8 * A + 8 * C_stab * (diskArea (11 + 1 + 1)).toReal +
    10 * C_stab * (diskArea (10 + 1 + 1)).toReal
  have hK_pos : 0 < K := by
    have h1 : 0 ≤ 8 * C_stab * (diskArea (11 + 1 + 1)).toReal := by positivity
    have h2 : 0 ≤ 10 * C_stab * (diskArea (10 + 1 + 1)).toReal := by positivity
    dsimp only [K]; linarith
  refine ⟨K, hK_pos, ?_⟩
  intro k m ε hε hε' P hE1
  have hEpos : 0 < P.waste := by linarith
  have hside_pos : 0 < (k : ℝ) + ε := by
    have harea : 1 ≤ ((k : ℝ) + ε) * ((k : ℝ) + ε) := by
      have hw : P.waste = ((k : ℝ) + ε) * ((k : ℝ) + ε) - (k ^ 2 + m : ℕ) := by
        simp [Packing.waste]
      linarith [Nat.cast_nonneg (α := ℝ) (k ^ 2 + m)]
    nlinarith [show 0 ≤ (k : ℝ) + ε by positivity]
  let t : ℝ := P.waste ^ (-(2 / 3) : ℝ)
  have ht_pos : 0 < t := Real.rpow_pos_of_pos hEpos _
  obtain ⟨s, ⟨hs_lo, hs_hi⟩, hmix⟩ :=
    exists_cutoff_mixedCells_le hC_pos hStab hε ht_pos P hEpos
  have hs_pos : 0 < s := by linarith
  have hcut := fixed_cutoff_bound hC_pos hStab hε hε' hs_pos P
  have hsmall : P.smallAngleEnergy s ≤ A * P.waste ^ (5 / 3 : ℝ) :=
    (P.monotone_smallAngleEnergy hs_hi).trans (hRig hside_pos hside_pos P hE1)
  have hEt : P.waste / t = P.waste ^ (5 / 3 : ℝ) := by
    dsimp only [t]
    rw [div_eq_mul_inv, ← Real.rpow_neg hEpos.le, neg_neg,
      show P.waste * P.waste ^ (2 / 3 : ℝ) =
        P.waste ^ (1 : ℝ) * P.waste ^ (2 / 3 : ℝ) by rw [Real.rpow_one],
      ← Real.rpow_add hEpos]
    norm_num
  have hEs : P.waste / s ≤ 2 * P.waste ^ (5 / 3 : ℝ) := by
    calc P.waste / s ≤ P.waste / (t / 2) := div_le_div_of_nonneg_left hEpos.le (by linarith) hs_lo
      _ = 2 * (P.waste / t) := by ring
      _ = 2 * P.waste ^ (5 / 3 : ℝ) := by rw [hEt]
  rw [mul_div_assoc, hEt] at hmix
  have hterm1 : 8 * ε * P.smallAngleEnergy s ≤ 8 * A * ε * P.waste ^ (5 / 3 : ℝ) := by
    calc 8 * ε * P.smallAngleEnergy s
        ≤ 8 * ε * (A * P.waste ^ (5 / 3 : ℝ)) := by gcongr
      _ = 8 * A * ε * P.waste ^ (5 / 3 : ℝ) := by ring
  have hterm2 : (4 * C_stab * (diskArea (11 + 1 + 1)).toReal) * ε * P.waste / s ≤
      (8 * C_stab * (diskArea (11 + 1 + 1)).toReal) * ε * P.waste ^ (5 / 3 : ℝ) := by
    have hrew : (4 * C_stab * (diskArea (11 + 1 + 1)).toReal) * ε * P.waste / s =
        (4 * C_stab * (diskArea (11 + 1 + 1)).toReal) * ε * (P.waste / s) := by ring
    rw [hrew]
    calc (4 * C_stab * (diskArea (11 + 1 + 1)).toReal) * ε * (P.waste / s)
        ≤ (4 * C_stab * (diskArea (11 + 1 + 1)).toReal) * ε * (2 * P.waste ^ (5 / 3 : ℝ)) := by
          gcongr
      _ = (8 * C_stab * (diskArea (11 + 1 + 1)).toReal) * ε * P.waste ^ (5 / 3 : ℝ) := by ring
  have hterm3 : 2 * ε * ((mixedCells P s).card : ℝ) ≤
      (10 * C_stab * (diskArea (10 + 1 + 1)).toReal) * ε * P.waste ^ (5 / 3 : ℝ) := by
    calc 2 * ε * ((mixedCells P s).card : ℝ)
        ≤ 2 * ε * ((5 * C_stab * (diskArea (10 + 1 + 1)).toReal) * P.waste ^ (5 / 3 : ℝ)) := by
          gcongr
      _ = (10 * C_stab * (diskArea (10 + 1 + 1)).toReal) * ε * P.waste ^ (5 / 3 : ℝ) := by ring
  dsimp only [K]
  linarith

/-- **Theorem 2 (`m^(3/8) k^(-5/8)` lower bound):**
There exists an absolute constant `c > 0` such that for all `1 ≤ m ≤ k`,
```
  c * m ^ (3 / 8) * k ^ (-(5 / 8)) ≤ minimumSide (k ^ 2 + m) - k.
``` -/
theorem exists_minimumSide_extra_rigidity :
    ∃ c : ℝ, 0 < c ∧ ∀ {k m : ℕ}, 1 ≤ k → 1 ≤ m → m ≤ k →
      c * (m : ℝ) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (-(5 / 8) : ℝ) ≤
        minimumSide (k ^ 2 + m) - k := by
  obtain ⟨K, hK, hT2⟩ := exists_extra_add_nonSlitWaste_le_rpow
  obtain ⟨C, hC, hAng⟩ := exists_realPacking_angularEnergy_bound.{0}
  let c₁ : ℝ := (K * (3 : ℝ) ^ (5 / 3 : ℝ)) ^ (-(3 / 8) : ℝ)
  let c₂ : ℝ := (8 * C)⁻¹
  let c : ℝ := min (1 / 2) (min c₁ c₂)
  have hc_pos : 0 < c := lt_min (by norm_num) (lt_min (by positivity) (by positivity))
  refine ⟨c, hc_pos, ?_⟩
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
  have hmk_le_one : (m : ℝ) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (-(5 / 8) : ℝ) ≤ 1 := by
    have h1 : (m : ℝ) ^ (3 / 8 : ℝ) ≤ (k : ℝ) ^ (3 / 8 : ℝ) :=
      Real.rpow_le_rpow hmpos.le hmkR (by norm_num)
    calc (m : ℝ) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (-(5 / 8) : ℝ)
        ≤ (k : ℝ) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (-(5 / 8) : ℝ) := by gcongr
      _ = (k : ℝ) ^ (-(2 / 8) : ℝ) := by rw [← Real.rpow_add hkpos]; norm_num
      _ ≤ 1 := Real.rpow_le_one_of_one_le_of_nonpos hk1 (by norm_num)
  rcases le_or_gt ε (1 / 2) with hε_le | hε_gt
  · obtain ⟨_, ⟨P0⟩⟩ := minimumSide_attained (k ^ 2 + m)
    have hs_eq : s = (k : ℝ) + ε := by dsimp [ε]; ring
    let P : Packing (Fin (k ^ 2 + m)) (k + ε) (k + ε) := hs_eq ▸ P0
    have hside : 0 ≤ (k : ℝ) + ε := by positivity
    have hE0 : 0 ≤ P.waste := P.waste_nonneg hside hside
    have hns0 : 0 ≤ nonSlitWaste P ε := measureReal_nonneg
    rcases le_or_gt 1 P.waste with hE1 | hE_lt
    · -- Main case `P.waste ≥ 1`: apply Theorem 2!
      have hE_le : P.waste ≤ 3 * k * ε := by
        have hw : P.waste = ((k : ℝ) + ε) * ((k : ℝ) + ε) - (k ^ 2 + m : ℕ) := by
          simp [Packing.waste]
        rw [hw]; push_cast; nlinarith
      have hm_le : (m : ℝ) ≤ (K * (3 : ℝ) ^ (5 / 3 : ℝ)) *
          (k : ℝ) ^ (5 / 3 : ℝ) * ε ^ (8 / 3 : ℝ) := by
        have hpow_E : P.waste ^ (5 / 3 : ℝ) ≤ (3 * k * ε) ^ (5 / 3 : ℝ) :=
          Real.rpow_le_rpow hE0 hE_le (by norm_num)
        have hrhs : (3 * (k : ℝ) * ε) ^ (5 / 3 : ℝ) =
            (3 : ℝ) ^ (5 / 3 : ℝ) * (k : ℝ) ^ (5 / 3 : ℝ) * ε ^ (5 / 3 : ℝ) := by
          rw [Real.mul_rpow (by positivity) hε0, Real.mul_rpow (by norm_num) hkpos.le]
        have hε_pow : ε * ε ^ (5 / 3 : ℝ) = ε ^ (8 / 3 : ℝ) := by
          rcases hε0.eq_or_lt with h0 | hpos
          · rw [← h0]; norm_num
          · conv_lhs => arg 1; rw [← Real.rpow_one ε]
            rw [← Real.rpow_add hpos]; norm_num
        calc (m : ℝ)
            ≤ (m : ℝ) + nonSlitWaste P ε := by linarith
          _ ≤ K * ε * P.waste ^ (5 / 3 : ℝ) := hT2 hε0 hε_le P hE1
          _ ≤ K * ε * (3 * k * ε) ^ (5 / 3 : ℝ) := by gcongr
          _ = (K * (3 : ℝ) ^ (5 / 3 : ℝ)) * (k : ℝ) ^ (5 / 3 : ℝ) * (ε * ε ^ (5 / 3 : ℝ)) := by
              rw [hrhs]; ring
          _ = (K * (3 : ℝ) ^ (5 / 3 : ℝ)) * (k : ℝ) ^ (5 / 3 : ℝ) * ε ^ (8 / 3 : ℝ) := by
              rw [hε_pow]
      have hK3 : 0 < K * (3 : ℝ) ^ (5 / 3 : ℝ) := by positivity
      have hpow := Real.rpow_le_rpow hmpos.le hm_le (by norm_num : (0 : ℝ) ≤ 3 / 8)
      have hrhs : ((K * (3 : ℝ) ^ (5 / 3 : ℝ)) * (k : ℝ) ^ (5 / 3 : ℝ) * ε ^ (8 / 3 : ℝ)) ^
          (3 / 8 : ℝ) =
          (K * (3 : ℝ) ^ (5 / 3 : ℝ)) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (5 / 8 : ℝ) * ε := by
        rw [Real.mul_rpow (by positivity) (by positivity),
          Real.mul_rpow hK3.le (by positivity),
          ← Real.rpow_mul hkpos.le, show (5 / 3 : ℝ) * (3 / 8) = 5 / 8 by norm_num,
          ← Real.rpow_mul hε0, show (8 / 3 : ℝ) * (3 / 8) = 1 by norm_num, Real.rpow_one]
      rw [hrhs] at hpow
      have hcancel1 : c₁ * (K * (3 : ℝ) ^ (5 / 3 : ℝ)) ^ (3 / 8 : ℝ) = 1 := by
        dsimp only [c₁]; rw [← Real.rpow_add hK3]; norm_num
      have hcancel2 : (k : ℝ) ^ (-(5 / 8) : ℝ) * (k : ℝ) ^ (5 / 8 : ℝ) = 1 := by
        rw [← Real.rpow_add hkpos]; norm_num
      have hc_le : c ≤ c₁ := (min_le_right ..).trans (min_le_left ..)
      calc c * (m : ℝ) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (-(5 / 8) : ℝ)
          ≤ c₁ * (m : ℝ) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (-(5 / 8) : ℝ) := by gcongr
        _ ≤ c₁ * ((K * (3 : ℝ) ^ (5 / 3 : ℝ)) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (5 / 8 : ℝ) * ε) *
              (k : ℝ) ^ (-(5 / 8) : ℝ) := by gcongr
        _ = (c₁ * (K * (3 : ℝ) ^ (5 / 3 : ℝ)) ^ (3 / 8 : ℝ)) *
              ((k : ℝ) ^ (-(5 / 8) : ℝ) * (k : ℝ) ^ (5 / 8 : ℝ)) * ε := by ring
        _ = ε := by rw [hcancel1, hcancel2]; ring
    · -- Small-waste case `P.waste < 1`: Tier 1 gives `1 ≤ m ≤ 8 * C * ε`!
      have hbal := extra_add_nonSlitWaste_le_angularEnergy hε0 hε_le P
      have hA := hAng _ P hside hside
      have hE_sq : P.waste ^ 2 ≤ 1 := by nlinarith
      have hm_le : (1 : ℝ) ≤ 8 * C * ε := by
        calc (1 : ℝ) ≤ m := hm1
          _ ≤ (m : ℝ) + nonSlitWaste P ε := by linarith
          _ ≤ 8 * ε * P.angularEnergy := hbal
          _ ≤ 8 * ε * (C * P.waste ^ 2) := by gcongr
          _ ≤ 8 * ε * (C * 1) := by gcongr
          _ = 8 * C * ε := by ring
      have hc_le : c ≤ c₂ := (min_le_right ..).trans (min_le_right ..)
      have hc2_le : c₂ ≤ ε := by
        dsimp only [c₂]
        rw [inv_le_iff_one_le_mul₀ (by positivity)]
        linarith
      calc c * (m : ℝ) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (-(5 / 8) : ℝ)
          = c * ((m : ℝ) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (-(5 / 8) : ℝ)) := by ring
        _ ≤ c₂ * 1 := mul_le_mul hc_le hmk_le_one (by positivity) (by positivity)
        _ ≤ ε := by linarith
  · have hc_le : c ≤ 1 / 2 := min_le_left ..
    calc c * (m : ℝ) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (-(5 / 8) : ℝ)
        = c * ((m : ℝ) ^ (3 / 8 : ℝ) * (k : ℝ) ^ (-(5 / 8) : ℝ)) := by ring
      _ ≤ (1 / 2) * 1 := mul_le_mul hc_le hmk_le_one (by positivity) (by norm_num)
      _ ≤ ε := by linarith

end AboveInt
