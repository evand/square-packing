# Review: `lean-above-int/` and the just-above-integer note (2026-12-13)

Review of commit `8b9593af` (local, not pushed): `lean-above-int/` and
`notes/above-integer-lower-bounds-2026-12-13.md`.  Reviewer: Fable, for Evan; action items are for Neon.

## Verdict

The Lean results hold up on everything checked.  Nothing below blocks a public claim of the three tiers except
item 1 (clean-clone build) and item 2 (credit wording).

## What was checked

- `lake build AboveInt` succeeds on the existing build directory (cached: nothing was recompiled).  The build
  traces under `.lake/build/lib/lean/AboveInt/*.trace` contain no warnings.
- `#print axioms` on `exists_minimumSide_extra_sqrt`, `exists_minimumSide_extra_combined`,
  `exists_minimumSide_extra_coarse`, `exists_minimumSide_extra_rigidity` and
  `one_sub_integral_extraSquareTest_le`: each depends only on `propext`, `Classical.choice`, `Quot.sound`.
- No `sorry`, `axiom`, `native_decide`, `set_option`, `unsafe` or `implemented_by` in the 7,278 lines.
- The statements match the README.  `SquarePacking.minimumSide n` is upstream's `sInf (feasibleSides n)`, with
  `feasibleSides n = {x | 0 ≤ x ∧ Nonempty (Packing (Fin n) x x)}` and `Packing` = rotated unit squares, closed
  tiles inside the rectangle, open tiles pairwise disjoint (`SquarePacking/Deficiency/Basic.lean`,
  `SquarePacking/Geometry/Basic.lean`); this is the definition audited for T-386 (jlevy#1144).
- `exists_minimumSide_extra_sqrt_of_ge_one` holds for every `m ≥ 1` with no `m ≤ k` hypothesis; the README lists
  only the `m = 1` form.
- Upstream: the pin `c2dc5122` was still `main` of `Hakkush-07/square-packing` at review time.

## Not checked

- The Lean proofs and the note's paper proofs were not read line by line; correctness rests on the kernel and
  on the statement check above.
- No build from a clean clone.
- §5 of the note (`H_ε`, the `k^(-1/2)` to `k^(-2/5)` discussion) is [measured] / heuristic and was not
  reproduced.
- The explicit-constant strip lemma Neon mentions (`1/120 · m^(1/3) k^(-2/3)`, `1/700 √k`) is in neither the
  note nor the Lean tree, so it is unreviewed.

## Action items

1. **Clean-clone build.**  Fresh clone, `lake exe cache get`, `lake build AboveInt`; record the result (and the
   wall time) in `lean-above-int/README.md`.  The "zero warnings" claim currently rests on one build directory.
2. **Credit wording, README and note.**  Tiers 1–2 complete a programme Karakuş stated publicly: his
   `docs/wasted-space.md` ("Adding squares to a grid") proposes `s(k²+m) − k ≳ m^(3/8) k^(-5/8)`, proves it by
   area for `k^(3/5) ≤ m ≤ k` (`minimumSide_extra_of_many_additions`), and says the signed tile estimate of
   order `εθ²` and the large-inclination cutoff "remain to be formalized".  Say this in the README's first
   paragraph, and say what is ours: the sharp tile bound `2ε(sec θ − 1)/(1−ε)²` with no large-tilt exception,
   the non-Fourier `m^(1/3) k^(-2/3)` corollary, and Tier 3 (`k^(-1/2)`), which is new.  The note's §0 nearly
   does this; the README does not.
3. **Note, section tags.**  §2, §3, §4 headers say **[proved]**; §0 and §6 say [lean-verified].  Make the
   headers [lean-verified].
4. **Note §4, constants and chain.**  Prose has `C₀ = 10^4`; `SlitStability.lean` uses 5000 (split at
   `2C₀ = 10^4` in `SlitEnergy.lean`).  Prose proves Lemma 3.1 by a general walk through a parallel tiling;
   the Lean uses the one-step axis-parallel detour chain.  Make the prose follow the Lean (or state plainly
   that the Lean proof differs and how), since readers will compare them.  Same for the Case 1 / Case 2
   thresholds (1000ε, 9000ε) if they changed with `C₀`.
5. **Note §5, infinite-strip remark (line 229).**  The formula `(k+1)cos θ = k + ε − sin θ > k` is correct when
   the height constraint is tight, but terse.  Write it as: height `(k+1)cos θ + sin θ ≤ k + ε`, horizontal
   density `(k+1)cos θ > k`; so the strip beats the grid once `ε > sin θ*` with `(k+1)cos θ* = k`, i.e.
   `ε > √(2k+1)/(k+1) ≈ √(2/k)`.
6. **Index.**  Add a row to the root `README.md` results table and a line in `TODO.md` "Lean" (a pointer line
   is there now; replace it when the items above are done).
7. **Licence.**  `lean-above-int/` has no licence line; it builds on an Apache-2.0 library and the repo is MIT.
   One line in its README.
8. **README theorem list.**  Add `exists_minimumSide_extra_sqrt_of_ge_one` (all `m ≥ 1`), which the note's
   table has and the README omits.

## Suggested additions (optional, cheap)

- **Exact-value corollary.**  Restate Tier 3 as: for `k ≤ x ≤ k + c·k^(-1/2)` at most `k²` unit squares fit in
  a square of side `x`, so the grid is optimal and `W(x) = x² − k²` on that interval.  It follows from
  `exists_minimumSide_extra_sqrt` and monotonicity, and is the more quotable form.  Upstream has
  `packingNumber` / `minimumWaste` only for hypercubes (`HypercubePacking/Deficiency.lean`), so either state it
  with `¬ Nonempty (Packing (Fin (k²+1)) x x)` or bridge to the `d = 2` hypercube definitions.
- **Explicit constants.**  If the Cauchy–Schwarz strip lemma gives `s(k²+1) − k ≥ 1/(700√k)`, it removes the
  compactness-derived constant from Tier 3 and deserves its own module.  Two cautions: it needs a Lean proof or
  a full written proof before it is claimed, and it beats the area bound `1/(2k)` only for `k > 122,500`, so it
  changes no entry of the finite lower-bound table.  Do it after the core is public, not before.

## Not low-hanging

- `k^(-1/2)` to `k^(-2/5)` (§5): needs a bound on `M` in terms of `Y`, or slit-immune Fourier rigidity.
- An `m`-dependent version of Tier 3: the closing algebra needs `kε²` small, which fails at `ε ~ √(m/k)`; and
  `√(m/k)` exceeds the `O(k^(-2/5))` upper bound once `m > k^(1/5)`, so the natural guess is false in general.
- Data: best-known `s(k²+1) − k` for `k ≤ 31` is 0.49–0.68 (0.5355 for `k` = 8..18), far from any asymptotic
  regime; it neither supports nor contradicts either exponent.
