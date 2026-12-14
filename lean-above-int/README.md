# `lean-above-int`: Just-Above-an-Integer Lower Bounds in Lean 4

Lean 4.36.0 formalization of asymptotic lower bounds for unit-square packing just above an integer side length, $s(k^2 + m) - k$, building on Hakan Karakuş's Apache-2.0 library [`Hakkush-07/square-packing`](https://github.com/Hakkush-07/square-packing) (pinned at `c2dc51229059d76aeb5e8c160b482a58194250c3`).

**Scope and credit.** Tiers 1–2 complete a programme Karakuş stated publicly in his `docs/wasted-space.md` (*"Adding squares to a grid"*), which introduces the periodic product test $W_\varepsilon$ (`SquarePacking/WastedSpace/AboveInteger.lean`), proposes $s(k^2 + m) - k \gtrsim m^{3/8}k^{-5/8}$, proves it by area for $k^{3/5} \le m \le k$ (`minimumSide_extra_of_many_additions`), and leaves the signed tile estimate of order $\varepsilon\theta^2$ and the large-inclination cutoff to be formalized. New here are:
- the sharp signed tile bound $1 - \iint_Q W_\varepsilon \le \frac{2\varepsilon(\sec\theta - 1)}{(1 - \varepsilon)^2}$ holding for all $\theta \in [0, \pi/4]$ with **no large-tilt exception**,
- its non-Fourier corollary $s(k^2 + m) - k \gtrsim m^{1/3}k^{-2/3}$, and
- **Tier 3** ($s(k^2 + 1) - k \ge c\,k^{-1/2}$, all-$m$ form, and the exact-value grid-optimality corollary on $[k, k + c\,k^{-1/2})$).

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
  - `AboveInt.exists_minimumSide_extra_sqrt_of_ge_one`: $s(k^2 + m) - k \ge c\,k^{-1/2}$ ($k \ge 1$, all $m \ge 1$).
  - `AboveInt.exists_minimumSide_extra_sqrt`: $s(k^2 + 1) - k \ge c\,k^{-1/2}$ ($k \ge 1$).
  - `AboveInt.exists_minimumSide_extra_combined`: $s(k^2 + m) - k \ge c\max(k^{-1/2}, m^{3/8}k^{-5/8})$ ($1 \le m \le k$).
  - `AboveInt.exists_packingNumber_eq_sq_just_above_int`: for $k \ge 1$ and $k \le x < k + c\,k^{-1/2}$, no packing of $k^2 + 1$ unit squares fits in $[0, x]^2$, `packingNumber x x = k ^ 2`, and `minimumWaste x = x ^ 2 - k ^ 2`.
- `AboveInt/ExplicitCoarse.lean` — **Explicit constants, zero compactness** (vertex-free strip + Cauchy–Schwarz + L-bridge + 1-tile wall extension):
  - `AboveInt.angularEnergy_le_explicit_sq`: $\mathcal{A}(P) \le 235{,}300{,}000 \cdot E(P)^2$ for every packing $P$ in $[0, a] \times [0, b]$ ($a, b \ge 0$).
  - `AboveInt.minimumSide_extra_explicit_coarse`: $s(k^2 + m) - k \ge \frac{1}{2600}\,m^{1/3}k^{-2/3}$ for all $k \ge 1$ and $1 \le m \le k$.
  - `AboveInt.minimumWaste_halfInteger_explicit_sqrt`: explicit Roth–Vaughan lower bound $W(k + \frac12) \ge \frac{1}{28000}\sqrt{k}$ for every $k \ge 1$.

## Build & Verification

```bash
lake exe cache get
lake build AboveInt
```

**Verification (2026-12-13 / 2026-12-14):** Clean-clone checked on the original 6 modules (56 s fetch + cache, 78 s build, 2m 14s total, 6,119 jobs), then extended with `AboveInt/ExplicitCoarse.lean` (`lake build AboveInt`, 6,121 jobs, zero warnings in `.lake/build/lib/lean/AboveInt*.trace`, zero `sorry`s, and `#print axioms` confirms all 15 exported theorems above depend only on `[propext, Classical.choice, Quot.sound]`).

## Licence

MIT-licensed (see [`../LICENSE`](../LICENSE)), building on Hakan Karakuş's Apache-2.0 library `Hakkush-07/square-packing`.
