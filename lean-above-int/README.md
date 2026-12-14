# `lean-above-int`: Just-Above-an-Integer Lower Bounds in Lean 4

Lean 4.36.0 formalization of asymptotic lower bounds for unit-square packing just above an integer side length, $s(k^2 + m) - k$, building on Hakan Karakuş's Apache-2.0 library [`Hakkush-07/square-packing`](https://github.com/Hakkush-07/square-packing) (pinned at `c2dc51229059d76aeb5e8c160b482a58194250c3`).

See [`../notes/above-integer-lower-bounds-2026-12-13.md`](../notes/above-integer-lower-bounds-2026-12-13.md) for the mathematical writeup.

## Modules & Main Theorems

- `AboveInt/SignedTileBound.lean` — Sharp signed tile bound for the periodic product test $W_\varepsilon$:
  - `AboveInt.one_sub_integral_extraSquareTest_le`: $1 - \iint_Q W_\varepsilon \le \frac{2\varepsilon(\sec\theta - 1)}{(1-\varepsilon)^2}$ for all $\theta \in [0, \pi/4]$, $\varepsilon \in (0, 1)$.
  - `AboveInt.one_sub_integral_extraSquareTest_le_sq`: $1 - \iint_Q W_\varepsilon \le 8\varepsilon\theta^2$ for $\varepsilon \le \frac12$.
- `AboveInt/CoarseAboveInteger.lean` — Global balance and non-Fourier bound:
  - `AboveInt.extra_add_nonSlitWaste_le_angularEnergy`: $m + Y \le 8\varepsilon\mathcal{A}$.
  - `AboveInt.exists_minimumSide_extra_coarse`: $s(k^2 + m) - k \ge c\,m^{1/3}k^{-2/3}$ ($1 \le m \le k$).
- `AboveInt/RigidityAboveInteger.lean` — Unit-cell coarea cutoff + Fourier rigidity:
  - `AboveInt.exists_extra_add_nonSlitWaste_le_rpow`: $m + Y \le K\varepsilon E^{5/3}$.
  - `AboveInt.exists_minimumSide_extra_rigidity`: $s(k^2 + m) - k \ge c\,m^{3/8}k^{-5/8}$ ($1 \le m \le k$).
- `AboveInt/SlitStability.lean` — Slit-immune local orientation stability:
  - `AboveInt.exists_slit_orientation_stability`: $|g_0^+(a) - g_0^+(b)| \le C_1 w_{\mathrm{out}}(p)$ for $g_0^+ = \max(0, \alpha - 5000\varepsilon)$.
- `AboveInt/SlitEnergy.lean` — Covered-only smoothing + 2D FTC Sobolev:
  - `AboveInt.exists_largeSlitEnergy_le_sq`: $Z_+ \le C_2 Y^2$.
- `AboveInt/SqrtAboveInteger.lean` — Fixed-$\tau$ phase defect + unweighted diagonal mode:
  - `AboveInt.exists_minimumSide_extra_sqrt`: $s(k^2 + 1) - k \ge c\,k^{-1/2}$ ($k \ge 1$).
  - `AboveInt.exists_minimumSide_extra_combined`: $s(k^2 + m) - k \ge c\max(k^{-1/2}, m^{3/8}k^{-5/8})$ ($1 \le m \le k$).

## Build & Verification

```bash
lake build AboveInt
```

All exported theorems depend only on the standard Lean axioms `[propext, Classical.choice, Quot.sound]` with zero `sorry`s and zero warnings.
