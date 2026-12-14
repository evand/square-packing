# Lower bounds just above an integer: $s(k^2 + m) - k$ (2026-12-13)

Working note on the "just above an integer" regime of unit-square packing:
$$\delta_k(m) := s(k^2 + m) - k \qquad (1 \le m \le k),$$
in particular $\delta_k := s(k^2 + 1) - k$.

Labels follow repo convention: **[lean-verified]** (machine-checked in `lean-above-int/`, Lean 4.36.0, zero `sorry`s, standard axioms only), **[proved]** (paper proof complete in this note), **[measured]** (exact polygon-clipping check; analytic proof not yet written), **[external-lean]** (verified in Hakan Karakuş's Lean 4.36.0 library `Hakkush-07/square-packing`, Apache-2.0, checked at commits `258736fc` and `c2dc5122`).

---

## 0. Context and summary

Following Karakuş's November–December 2026 Lean 4 formalizations (`jlevy/squares#1117`, `#1144`) combined with the upper constructions of Bui (2025), McClenagan (2026), and Ryu (2026), two of the three asymptotic regimes of $W(x) = x^2 - N(x)$ are pinned down in exponent:
* **Away from integers:** $W(k + \tfrac12) = \Theta(k^{3/5})$ (and $W(x) \gtrsim \min(p, p^{3/5})$ with $p = x\|x\|$).
* **Just below an integer:** $c^*(k) = \lim_{x \uparrow k} W(x) - 1 = \Theta(k^{3/8})$.
* **Just above an integer ($s(k^2 + 1) - k$):**
  * Upper bound: $\delta_k = O(k^{-2/5})$ (immediate from $W(x) = O(x^{3/5})$).
  * Prior verified lower bound: $\delta_k > \frac{1}{2k}$ (area bound; Karakuş's strip-measure bound `T-083` gives $k + \frac{1}{2k-1} - O(k^{-3})$).
  * Karakuş's `HEAD` working draft (`c2dc5122`, `SquarePacking/WastedSpace/AboveInteger.lean`, described in his `docs/wasted-space.md` under *"Adding squares to a grid"*) introduced the periodic product test $W_\varepsilon$ (exact integral $k^2$ on $[0, k+\varepsilon]^2$), proposed $s(k^2+m) - k \gtrsim m^{3/8} k^{-5/8}$, proved it by area for $k^{3/5} \le m \le k$ (`minimumSide_extra_of_many_additions`), and stated that two pieces remained to be formalized: a signed tile estimate of order $\varepsilon\theta^2$ and a large-inclination cutoff. (His alternative lattice draft predicts $k^{-4/5}$ without Fourier rigidity.)

### Main results in this note

Tiers 1–2 below complete Karakuş's stated programme; our new contributions are the sharp signed tile bound $\frac{2\varepsilon(\sec\theta-1)}{(1-\varepsilon)^2}$ with no large-tilt exception, its non-Fourier $m^{1/3}k^{-2/3}$ corollary, and Tier 3 ($s(k^2+1) - k \gtrsim k^{-1/2}$ and its exact-value grid-optimality corollary).

1. **Sharp signed tile bound (Theorem 1, [lean-verified]):** For every unit square $Q \subset \mathbb{R}^2$ of inclination $\theta \in [0, \pi/4]$ and every $\varepsilon \in (0, 1)$,
   $$1 - \iint_Q W_\varepsilon \;\le\; \frac{2\varepsilon(\sec\theta - 1)}{(1-\varepsilon)^2}.$$
   In particular, for $\varepsilon \le \frac12$, $1 - \iint_Q W_\varepsilon \le 8\varepsilon\theta^2$ with **no large-tilt exception**. Combined with the coarse energy bound $\mathcal{A} \lesssim E^2$, this immediately gives
   $$s(k^2 + m) - k \;\gtrsim\; m^{1/3} k^{-2/3} \qquad (1 \le m \le k)$$
   without Fourier rigidity (improving the non-Fourier exponent from $-4/5$ to $-2/3$).
2. **Closing $m^{3/8} k^{-5/8}$ (Theorem 2, [lean-verified]):** A unit-cell cancellation + coarea cutoff on $W_\varepsilon$ preserves the non-slit waste $Y = \mathrm{Area}(U \setminus S_\varepsilon)$ on every cell and yields
   $$m + Y \;\lesssim\; \varepsilon E^{5/3}, \qquad s(k^2 + m) - k \;\gtrsim\; m^{3/8} k^{-5/8} \qquad (1 \le m \le k).$$
3. **Beating $k^{-5/8}$ to $k^{-1/2}$ (Theorem 3, [lean-verified]):**
   $$s(k^2 + 1) - k \;\gtrsim\; k^{-1/2}$$
   (and hence $s(k^2 + m) - k \gtrsim k^{-1/2}$ for all $m \ge 1$, and $s(k^2 + m) - k \gtrsim \max(k^{-1/2},\, m^{3/8} k^{-5/8})$ for $1 \le m \le k$). Equivalently (**exact-value corollary**, [lean-verified]): for every $k \ge 1$ and $k \le x < k + c_* k^{-1/2}$, at most $k^2$ unit squares fit in $[0, x]^2$, so the $k\times k$ grid is optimal and $W(x) = x^2 - k^2$ on $[k, k + c_* k^{-1/2})$. Notably, Theorem 3 **does not use Fejér-kernel small-angle rigidity** (`DiagonalRigidity`). It uses:
   * the exact $W_\varepsilon$ balance keeping $Y = \mathrm{Area}(U \setminus S_\varepsilon)$,
   * a **slit-immune local orientation stability lemma** + covered-only normalized smoothing giving $Z_+ = \sum_{\theta_Q \ge 2C_0\varepsilon} \theta_Q^2 \lesssim Y^2$,
   * Karakuş's stopped-flow phase defect at a **fixed constant** $\tau = \tau_0$, and
   * a **single unweighted diagonal Fourier mode** $\iint_D e^{2\pi i(x+y)} = O(\varepsilon^2)$.
4. **Explicit constants, zero compactness (Theorem 4, [lean-verified]):** Replacing compactness (`exists_diskPackingLimit`) by a direct vertex-free strip decomposition + Cauchy–Schwarz + L-bridge chain + 1-tile axis-parallel wall extension gives an explicit quadratic angular-energy bound for every packing $P$ in $[0, a] \times [0, b]$ ($a, b \ge 0$),
   $$\mathcal{A}(P) \;\le\; 235{,}300{,}000 \cdot E(P)^2,$$
   yielding fully explicit all-$k$ lower bounds in both the just-above-integer and Roth–Vaughan half-integer regimes:
   $$s(k^2 + m) - k \;\ge\; \frac{1}{2600}\, m^{1/3} k^{-2/3} \quad (k \ge 1,\; 1 \le m \le k), \qquad W\!\left(k + \tfrac12\right) \;\ge\; \frac{1}{28000}\,\sqrt{k} \quad (k \ge 1).$$
5. **Unified slit-vanishing test $H_\varepsilon$ & the $k^{-1/2} \to k^{-2/5}$ barrier (§5, [measured] / diagnostic):** Combining $W_\varepsilon$ with a slit-zeroed diagonal mode $\Phi(x,y) = \phi(x)\phi(y)$ eliminates all grid-aligned tilts outright and reduces the entire range $\varepsilon \ll k^{-5/11}$ to bounding $M = \#\{Q \subset B_x \cup B_y : \theta_Q < 2C_0\varepsilon\}$. We also identify the exact $k^{3/4} \times k$ tilted-block obstruction at $\theta = \varepsilon = k^{-1/2}$ and its connection to empirical single-band low-$f$ packings.

---

## 1. Setup and notation

Fix integers $k \ge 1$, $m \ge 1$, and a packing $\mathcal{P}$ of $N = k^2 + m$ closed unit squares with pairwise disjoint open interiors in $D = [0, k + \varepsilon]^2$, where $0 < \varepsilon \le \frac12$. Write:
* $U := D \setminus \bigcup_{Q \in \mathcal{P}} Q$ for the uncovered set, with total waste
  $$E := \mathrm{Area}(U) = (k + \varepsilon)^2 - (k^2 + m) = 2k\varepsilon + \varepsilon^2 - m \ge 0.$$
  (Note $E \le 3k\varepsilon$ whenever $\varepsilon \le \frac12$ and $k \ge 1$.)
* $\theta_Q \in [-\pi/4, \pi/4)$ for the orientation of $Q$ modulo $\pi/2$, and $\alpha_Q := |\theta_Q| \in [0, \pi/4]$ for its inclination.
* $\mathcal{A} := \sum_{Q \in \mathcal{P}} \alpha_Q^2$, $\mathcal{A}_{\le u} := \sum_{\alpha_Q \le u} \alpha_Q^2$.
* The periodic $\varepsilon$-slit set and non-slit waste:
  $$S_\varepsilon := \bigl\{(x,y) \in \mathbb{R}^2 : \mathrm{fract}(x) < \varepsilon \text{ or } \mathrm{fract}(y) < \varepsilon\bigr\}, \qquad Y := \mathrm{Area}(U \setminus S_\varepsilon) \le E.$$
* Karakuş's 1D and 2D periodic product weights (`AboveInteger.lean`):
  $$w_\varepsilon(t) := \frac{1}{1-\varepsilon}\,\mathbf{1}_{\{\mathrm{fract}(t) \ge \varepsilon\}}, \qquad W_\varepsilon(x,y) := w_\varepsilon(x)\,w_\varepsilon(y).$$
  On $D$, $\iint_D W_\varepsilon = k^2$ (`integral_extraSquareTest`), $W_\varepsilon \equiv 0$ on $S_\varepsilon$ (in particular on the outer border $B_\varepsilon := D \setminus [0, k]^2$), and $W_\varepsilon = (1-\varepsilon)^{-2} \ge 1$ on $D \setminus S_\varepsilon$. Hence $\iint_U W_\varepsilon = (1-\varepsilon)^{-2} Y \ge Y$, giving the exact global balance
  $$m + Y \;\le\; m + \iint_U W_\varepsilon \;=\; \sum_{Q \in \mathcal{P}} \left(1 - \iint_Q W_\varepsilon\right). \tag{1}$$

---

## 2. Theorem 1: Sharp signed tile bound for $W_\varepsilon$ **[lean-verified]**

> **Theorem 1.** *For every unit square $Q \subset \mathbb{R}^2$ of inclination $\theta \in [0, \pi/4]$ and every $\varepsilon \in (0, 1)$,*
> $$1 - \iint_Q W_\varepsilon(x,y)\,dx\,dy \;\le\; \frac{2\varepsilon(\sec\theta - 1)}{(1-\varepsilon)^2}.$$
> *In particular, for $0 < \varepsilon \le \frac12$ and all $\theta \in [0, \pi/4]$, $1 - \iint_Q W_\varepsilon \le 8\varepsilon\theta^2$.*

*(Numerical sanity check: exact polygon clipping over $(x_Q, y_Q) \in \mathbb{T}^2$ across $\varepsilon \in \{0.005, 0.02, 0.1\}$ and $\theta \in [0.002, \pi/4]$ matches the upper bound to ratio $1.00000$, attained whenever $[0,\varepsilon]^2 \pmod 1$ lies inside the tile's central core, and never exceeds $1$.)*

### Proof

By reflection $x \mapsto 1 + \varepsilon - x$ (which preserves $w_\varepsilon$ and sends $\theta \mapsto -\theta$), we may assume $0 < \theta \le \pi/4$; the case $\theta = 0$ is exact ($1 - \iint_Q W_\varepsilon = 0$).

Let $\pi : \mathbb{R}^2 \to \mathbb{T}^2 = [0,1)^2$ be reduction mod $1$, and let $c_Q(u,v) := \#(Q^\circ \cap \pi^{-1}(u,v))$ for $(u,v) \in \mathbb{T}^2$. Since $\mathrm{diam}(Q^\circ) = \sqrt{2}$, $Q^\circ$ cannot contain three integer lattice points (any three lattice points contain a pair at distance $\ge \sqrt{2}$), so $c_Q \in \{0, 1, 2\}$ everywhere and $\iint_{\mathbb{T}^2} c_Q = \mathrm{Area}(Q) = 1$. Writing $\bar S_\varepsilon := \mathbb{T}^2 \setminus [\varepsilon, 1)^2 = ([0,\varepsilon)\times[0,1)) \cup ([0,1)\times[0,\varepsilon))$, we have
$$(1-\varepsilon)^2\left(1 - \iint_Q W_\varepsilon\right) = \iint_{\bar S_\varepsilon} \bigl(c_Q(u,v) - 1\bigr)\,du\,dv.$$
By inclusion–exclusion on $\bar S_\varepsilon$,
$$\iint_{\bar S_\varepsilon} (c_Q - 1) = \int_0^\varepsilon \Phi_x(u)\,du + \int_0^\varepsilon \Phi_y(v)\,dv - \int_0^\varepsilon\!\int_0^\varepsilon (c_Q(u,v) - 1)\,du\,dv, \tag{2}$$
where $\Phi_x(u) := \int_0^1 (c_Q(u,v) - 1)\,dv$ and $\Phi_y(v) := \int_0^1 (c_Q(u,v) - 1)\,du$.

**Step 1 (Exact 1D marginals).** Write $(x_0, y_0) := (x_Q + \frac12, y_Q + \frac12) \bmod 1$, $R := \frac{\cos\theta + \sin\theta}{2}$, $r := \frac{\cos\theta - \sin\theta}{2}$, and $a := R - \frac12 = \frac{\cos\theta + \sin\theta - 1}{2} > 0$. For each $u \in \mathbb{T}$,
$$\int_0^1 c_Q(u,v)\,dv = \sum_{i \in \mathbb{Z}} \ell_Q^{\mathrm{vert}}(u + i),$$
where $\ell_Q^{\mathrm{vert}}(x)$ is the vertical chord length of $Q$ at $x$: it vanishes outside $[x_Q - R, x_Q + R]$, equals $\sec\theta$ on the middle band $[x_Q - r, x_Q + r]$, and decays linearly with slope $\pm (\sin\theta\cos\theta)^{-1}$ on the two end intervals of width $\sin\theta$.

Since $2R = \cos\theta + \sin\theta \le \sqrt{2} < 2$, at most two shifts $i \in \mathbb{Z}$ contribute at any $u$. Moreover, $R - 1 = (\cos\theta - 1) - r \le -r$: if *two* shifts $x_1 < x_2 = x_1 + 1$ both lie in $[x_Q - R, x_Q + R]$, then $x_1 \le x_Q + R - 1 \le x_Q - r$ and $x_2 \ge x_Q + r$, so they lie in opposite end intervals. Their sum is constant across the overlap interval $|u - x_0|_{\mathbb{T}} \le a$:
$$L(\theta) := \frac{(x_1 - (x_Q - R)) + ((x_Q + R) - x_2)}{\sin\theta\cos\theta} = \frac{2a}{\sin\theta\cos\theta} = 1 - \frac{(1-\cos\theta)(1-\sin\theta)}{\sin\theta\cos\theta} \le 1.$$
When only one shift hits $[x_Q - R, x_Q + R]$, the vertical slice of $Q$ is a single interval of length $\ell \le \sec\theta$; in particular $\Phi_x(u) \le \sec\theta - 1$ for *every* $u \in \mathbb{T}$, and whenever $|u - x_0|_{\mathbb{T}} > a$ and $\ell < 1$, we have $c_Q(u, \cdot) \in \{0, 1\}$ on the entire vertical line $\{u\} \times \mathbb{T}$.

**Step 2 (Exact hole $M_Q$ and corner cancellation).** Let $M_Q := \{(u,v) \in \mathbb{T}^2 : c_Q(u,v) = 0\}$. Since $c_Q \ge 0$, the last term of (2) satisfies
$$-\int_0^\varepsilon\!\int_0^\varepsilon (c_Q - 1)\,du\,dv \;\le\; \mathrm{Area}\bigl(M_Q \cap [0,\varepsilon]^2\bigr).$$
Translating so $(x_0, y_0) = (0,0)$ and rotating into tile coordinates $(s, t) = (u\cos\theta + v\sin\theta,\, -u\sin\theta + v\cos\theta)$, the four copies of $Q$ around $(0,0)$ miss $(u,v)$ simultaneously precisely on the rotated square $|s| \le a,\, |t| \le a$ (verified directly from the four half-plane inequalities $s \ge -a \lor t \ge b$, $s \le a \lor t \le -b$, $t \le a \lor s \ge b$, $t \ge -a \lor s \le -b$, where $b = \frac{1-\cos\theta+\sin\theta}{2} \ge a$).

Split $M_Q \cap [0,\varepsilon]^2$ into three pieces covering it:
1. **Vertical tip zone** $T_x := \{(u,v) \in M_Q \cap [0,\varepsilon]^2 : |u - x_0|_{\mathbb{T}} > a\}$. For every $u$ occurring in $T_x$, only one shift hits $Q$ on vertical line $u$, and since $(u,v) \in M_Q$ we have $\ell < 1$ and $c_Q(u,\cdot) \in \{0,1\}$. Hence $-\Phi_x(u) = |\{v \in \mathbb{T} : (u,v) \in M_Q\}| \ge h_{T_x}(u) := |\{v \in [0,\varepsilon] : (u,v) \in T_x\}|$. Integrating over $u$ shows that replacing $\Phi_x(u)$ by $\sec\theta - 1$ on $u \in \pi_x(T_x)$ saves at least $\mathrm{Area}(T_x)$ (plus $(\sec\theta - 1)|\pi_x(T_x)| \ge 0$).
2. **Horizontal tip zone** $T_y := \{(u,v) \in M_Q \cap [0,\varepsilon]^2 : |v - y_0|_{\mathbb{T}} > a\}$. By $x \leftrightarrow y$ symmetry, the horizontal strip integral saves at least $\mathrm{Area}(T_y)$.
3. **Overlap core** $M_Q^{\mathrm{core}} := M_Q \cap \{|u - x_0|_{\mathbb{T}} \le a,\ |v - y_0|_{\mathbb{T}} \le a\} \cap [0,\varepsilon]^2$. Let $E_x := \{u \in [0,\varepsilon] : |u - x_0|_{\mathbb{T}} \le a\}$ and $E_y := \{v \in [0,\varepsilon] : |v - y_0|_{\mathbb{T}} \le a\}$, with measures $w_x, w_y \le 2a$. Since $M_Q^{\mathrm{core}} \subseteq E_x \times E_y$, AM–GM gives
   $$\mathrm{Area}(M_Q^{\mathrm{core}}) \;\le\; w_x w_y \;=\; \frac{w_x w_y}{w_x + w_y}(w_x + w_y) \;\le\; a(w_x + w_y)$$
   (since $w_x, w_y \le 2a \implies w_x w_y \le \frac{w_x + w_y}{2} \cdot 2a = a(w_x + w_y)$). Meanwhile, on every $u \in E_x$ (and $v \in E_y$), $\Phi_x(u) = L(\theta) - 1$, saving $\sec\theta - L(\theta)$ relative to $\sec\theta - 1$! Compute:
   $$\sec\theta - L(\theta) = \frac{\sin\theta - (\cos\theta + \sin\theta - 1)}{\sin\theta\cos\theta} = \frac{1 - \cos\theta}{\sin\theta\cos\theta}.$$
   Finally, we check $a \le \frac{1 - \cos\theta}{\sin\theta\cos\theta}$ for all $\theta \in (0, \pi/4]$: multiplying by $2\sin\theta\cos\theta$,
   $$\sin\theta\cos\theta(\cos\theta + \sin\theta - 1) = \sin\theta\bigl(\sin\theta\cos\theta - \cos\theta(1-\cos\theta)\bigr) \le \sin^2\theta \le \frac{2\sin^2\theta}{1+\cos\theta} = 2(1-\cos\theta).$$
   Thus the savings on $E_x$ and $E_y$ completely cancel $\mathrm{Area}(M_Q^{\mathrm{core}})$, and (2) gives
   $$(1-\varepsilon)^2\left(1 - \iint_Q W_\varepsilon\right) \;\le\; \int_0^\varepsilon (\sec\theta - 1)\,du + \int_0^\varepsilon (\sec\theta - 1)\,dv = 2\varepsilon(\sec\theta - 1).$$

For $0 < \varepsilon \le \frac12$, $(1-\varepsilon)^{-2} \le 4$, and on $[0, \pi/4]$ we have $\sec\theta - 1 \le \theta^2$ (since $\cos\theta \ge 1 - \frac12\theta^2 \ge \frac{1}{1+\theta^2}$ on $[0, \pi/4]$: $(1 - \frac12\theta^2)(1+\theta^2) = 1 + \frac12\theta^2(1 - \theta^2) \ge 1$ as $\theta^2 \le \pi^2/16 < 1$). Thus $1 - \iint_Q W_\varepsilon \le 8\varepsilon\theta^2$. $\blacksquare$

### Immediate corollary (non-Fourier $k^{-2/3}$ bound)
Summing Theorem 1 in (1) and using Karakuş's coarse angular energy bound $\mathcal{A} \lesssim E^2$ (`AngularEnergy.lean`):
$$m + Y \;\le\; 8\varepsilon\mathcal{A} \;\lesssim\; \varepsilon E^2 \;\le\; 9 k^2 \varepsilon^3 \implies s(k^2 + m) - k \;\gtrsim\; m^{1/3} k^{-2/3}.$$

---

## 3. Theorem 2: Large-tilt cutoff and $s(k^2 + m) - k \gtrsim m^{3/8} k^{-5/8}$ **[lean-verified]**

> **Theorem 2.** *For all integers $k \ge 1$ and $1 \le m \le k$, every packing of $k^2 + m$ unit squares in $[0, k+\varepsilon]^2$ ($0 < \varepsilon \le \frac12$) satisfies*
> $$m + Y \;\lesssim\; \varepsilon E^{5/3} \qquad (E \ge 1),$$
> *and consequently $s(k^2 + m) - k \gtrsim m^{3/8} k^{-5/8}$.*

### Proof

If $E < 1$, the corollary of Theorem 1 already gives $m \lesssim \varepsilon E^2 < \varepsilon$, so $\varepsilon \gtrsim m \ge m^{3/8} k^{-5/8}$. Assume $E \ge 1$, and set $t := E^{-2/3}$. For any threshold $s \in [t/2, t]$, partition $\mathcal{P} = \mathcal{P}_{\le s} \sqcup \mathcal{P}_{> s}$ by $\alpha_Q \le s$ vs. $\alpha_Q > s$, and let $\Omega_s := \bigcup_{Q \in \mathcal{P}_{> s}} Q$. From (1),
$$m = \sum_{Q \in \mathcal{P}_{\le s}} \left(1 - \iint_Q W_\varepsilon\right) + \iint_{\Omega_s} (1 - W_\varepsilon) - \iint_U W_\varepsilon. \tag{3}$$

Partition $D = B_\varepsilon \sqcup \bigsqcup_{0 \le i, j < k} C_{i,j}$, where $C_{i,j} = [i,i+1]\times[j,j+1]$ and $B_\varepsilon = D \setminus [0,k]^2 \subset S_\varepsilon$. Write $Y_{i,j} := \mathrm{Area}((C_{i,j} \cap U) \setminus S_\varepsilon)$, so $\sum_{i,j} Y_{i,j} = Y$. Evaluate $\iint_{R \cap \Omega_s}(1 - W_\varepsilon) - \iint_{R \cap U} W_\varepsilon$ on each piece $R$:
1. **Border $B_\varepsilon$:** $W_\varepsilon \equiv 0$ on $B_\varepsilon$. Every tile $Q \in \mathcal{P}_{> s}$ meeting $B_\varepsilon$ lies within distance $\frac12$ of the exterior axis-parallel grid (orientation $0$), so by Karakuş's local orientation stability (`exists_orientationDist_le_localWaste`), its $10$-ball has local waste $\gtrsim s$. By bounded overlap of $10$-balls around disjoint unit squares, $\#\{Q \in \mathcal{P}_{>s} : Q \cap B_\varepsilon \ne \varnothing\} \lesssim E / s$. Each such tile meets $B_\varepsilon$ in area $\le 2\sqrt{2}\varepsilon$, so $\mathrm{Area}(B_\varepsilon \cap \Omega_s) \lesssim \varepsilon E / s$.
2. **Type A cells ($C_{i,j} \cap \Omega_s = \varnothing$):** Contribution is $-\iint_{C_{i,j} \cap U} W_\varepsilon \le -Y_{i,j}$.
3. **Type B cells ($C_{i,j} \cap \bigcup_{\mathcal{P}_{\le s}} Q = \varnothing$, so $C_{i,j} = (C_{i,j}\cap\Omega_s)\sqcup(C_{i,j}\cap U)$):** Since $\iint_{C_{i,j}} W_\varepsilon = 1$,
   $$\iint_{C_{i,j}\cap\Omega_s}(1 - W_\varepsilon) - \iint_{C_{i,j}\cap U} W_\varepsilon = \mathrm{Area}(C_{i,j}\cap\Omega_s) - \iint_{C_{i,j}} W_\varepsilon = -\mathrm{Area}(C_{i,j}\cap U) \le -Y_{i,j}.$$
4. **Type C (mixed) cells ($C_{i,j}$ meets both $\mathcal{P}_{>s}$ and $\mathcal{P}_{\le s}$):** Since $(1 - W_\varepsilon)_+ = \mathbf{1}_{S_\varepsilon}$ has integral $2\varepsilon - \varepsilon^2 \le 2\varepsilon$ on $C_{i,j}$,
   $$\iint_{C_{i,j}\cap\Omega_s}(1 - W_\varepsilon) - \iint_{C_{i,j}\cap U} W_\varepsilon \le 2\varepsilon - Y_{i,j}.$$

Notice $-Y_{i,j}$ is preserved on **every** cell type! Summing over all pieces in (3) and applying Theorem 1 on $\mathcal{P}_{\le s}$ gives
$$m + Y \;\le\; 8\varepsilon\,\mathcal{A}_{\le s} + C\varepsilon\,\frac{E}{s} + 2\varepsilon\,\#\{\text{Type C cells at } s\}.$$
For each cell $C_{i,j}$, let $\Delta\alpha(C_{i,j}) := \max_{Q \cap C_{i,j} \ne \varnothing} \alpha_Q - \min_{Q \cap C_{i,j} \ne \varnothing} \alpha_Q$. By local orientation stability, $\Delta\alpha(C_{i,j}) \lesssim w_{\mathrm{loc}}(C_{i,j})$, and $\sum_{i,j} w_{\mathrm{loc}}(C_{i,j}) \lesssim E$. Since $C_{i,j}$ is Type C at $s$ only when $s \in [\alpha_{\min}(C_{i,j}), \alpha_{\max}(C_{i,j}))$, integrating over $s \in [t/2, t]$ yields
$$\int_{t/2}^t \#\{\text{Type C cells at } s\}\,ds \;\le\; \sum_{i,j} \Delta\alpha(C_{i,j}) \;\lesssim\; E,$$
so some $s \in [t/2, t]$ has $\#\{\text{Type C cells at } s\} \lesssim E/t$. Finally, by Karakuş's `prop:realrigidity` (`DiagonalRigidity.lean`), $\mathcal{A}_{\le s} \le \mathcal{A}_{\le E^{-2/3}} \lesssim E^{5/3}$, and $E/t = E^{5/3}$. Thus
$$m + Y \;\lesssim\; \varepsilon E^{5/3} \;\lesssim\; k^{5/3}\varepsilon^{8/3} \implies \varepsilon \;\gtrsim\; m^{3/8} k^{-5/8}. \qquad \blacksquare$$

*(Remark: If we only retain $Y_{i,j}$ and use the slit-immune stability lemma of §4 below whenever $s \ge 5C_0\varepsilon$, the same coarea argument improves the cutoff error from $\varepsilon E/s$ to $\varepsilon Y/s$.)*

---

## 4. Theorem 3: Beating $k^{-5/8}$ to $s(k^2 + 1) - k \gtrsim k^{-1/2}$ **[lean-verified]**

> **Theorem 3.** *There is an absolute constant $c_* > 0$ such that for every integer $k \ge 1$,*
> $$s(k^2 + 1) - k \;\ge\; c_*\, k^{-1/2}.$$
> *More generally, $s(k^2 + m) - k \ge c_* k^{-1/2}$ for all $m \ge 1$; combined with Theorem 2, $s(k^2 + m) - k \gtrsim \max(k^{-1/2},\, m^{3/8} k^{-5/8})$ for all $1 \le m \le k$. Equivalently, for every $k \ge 1$ and $k \le x < k + c_* k^{-1/2}$, no packing of $k^2 + 1$ unit squares fits in $[0, x]^2$, so the $k \times k$ grid is optimal ($N(x) = k^2$) and $W(x) = x^2 - k^2$.*

### Proof

Since $s(k^2 + 1) \ge \sqrt{k^2 + 1} > k$ for every $k \ge 1$, it suffices to prove the bound for all sufficiently large $k$ (equivalently, to rule out $0 < \varepsilon \le c_* k^{-1/2}$ with $c_* > 0$ a sufficiently small absolute constant, and $\varepsilon \le \varepsilon_0$ small). Complete the packing $\mathcal{P}$ outside $D = [0, k+\varepsilon]^2$ using Karakuş's four corner-anchored exterior axis-parallel grids (`RealExteriorGrid.lean`), which cover $\mathbb{R}^2 \setminus D$ with zero uncovered area and zero inclination.

Fix $C_0 := 5000$ (`slitThresholdConst` in `SlitStability.lean`), and split the angular energy at $2C_0\varepsilon = 10000\varepsilon$:
$$X := \sum_{\alpha_Q < 2C_0\varepsilon} \alpha_Q^2, \qquad Z_+ := \sum_{\alpha_Q \ge 2C_0\varepsilon} \alpha_Q^2.$$
By (1) and Theorem 1,
$$m + Y \;\le\; 8\varepsilon(X + Z_+). \tag{4}$$

#### Step 1: Slit-immune local orientation stability and $Z_+ \lesssim Y^2$

Define $g_0^+(Q) := (\alpha_Q - C_0\varepsilon)_+$ on each tile $Q$ of the completed packing (so $g_0^+ = 0$ on exterior tiles), and $w_{\mathrm{out}}(p) := \mathrm{Area}((U \setminus S_\varepsilon) \cap B(p, 10))$.

> **Lemma 3.1 (Slit-immune local orientation stability).** *There exist absolute constants $\varepsilon_0 > 0$ and $C_1 > 0$ such that for all $\varepsilon \in (0, \varepsilon_0]$, every $p \in \mathbb{R}^2$, and any two tiles $Q, Q'$ in the completed packing meeting $B(p, 4)$,*
> $$\bigl|g_0^+(Q) - g_0^+(Q')\bigr| \;\le\; C_1\, w_{\mathrm{out}}(p).$$

*Proof of Lemma 3.1 (following `SlitStability.lean`).* Suppose not. Then for each $n \ge 1$ there exist $\varepsilon_n \in (0, 1/n]$, a translated completed packing $\mathcal{P}_n$ (shifted so $p = 0$, with $S_{\varepsilon_n}$ translated accordingly), and tiles $Q_n, Q'_n$ meeting $B(0, 4)$ such that $\Delta_n := |g_0^+(Q_n) - g_0^+(Q'_n)| > n W^{\mathrm{out}}_n$, where $W^{\mathrm{out}}_n := \mathrm{Area}((U_n \setminus S_{\varepsilon_n}) \cap B(0, 10))$. Since $\Delta_n \le \pi/4$, we have $W^{\mathrm{out}}_n \to 0$, and because $\mathrm{Area}(S_{\varepsilon_n} \cap B(0, 10)) \le 400\varepsilon_n \to 0$, the full local waste $W_n := \mathrm{Area}(U_n \cap B(0, 10)) \to 0$ as well.

By compactness (exact same extraction as Karakuş's `exists_diskPackingLimit`), a subsequence converges to a zero-waste tiling of $B(0, 10)$ by closed unit squares with pairwise disjoint interiors, in which all limiting tiles are parallel and any two tiles in $B(0, 7)$ are joined by a finite shared-segment contact chain (`contact_chain_of_disk_cover`).
* If the common limiting inclination is **strictly positive**, then for large $n$ every tile along the contact chain already has inclination bounded away from $0$, so every shared-segment contact (of whatever fixed positive length $\ell_i > 0$) directly satisfies Case 2 below once $\varepsilon_n$ is small enough.
* If the common limiting inclination is **$0$** (the limit tiling is axis-parallel), we apply a **1-step axis-parallel detour lemma** (`axisParallel_detour_longAligned`): whenever two axis-parallel tiles in a zero-waste disk tiling share a short edge segment of length $< \frac12$, a third tile directly adjacent to both creates a 2-step detour whose contacts each have shared-edge length $\ge \frac12$. Thus the limiting tiles $P_0, P_m$ (limits of $Q_n, Q'_n$) are joined inside $B(0, 9)$ by a finite chain of contacts of length $\ge \frac12$, inside each of which we fix a closed sub-interval $I_i$ of explicit length $\ell = \frac13$ strictly separated from vertices.

For large $n$, let $P_{i,n} \to P_i$, and consider any step $i$ with $|g_0^+(P_{i,n}) - g_0^+(P_{i+1,n})| > 0$. Then $\max(\alpha_{P_{i,n}}, \alpha_{P_{i+1,n}}) > C_0\varepsilon_n = 5000\varepsilon_n$, and the slope difference $\sigma_{i,n}$ of the facing edges over $I_i$ satisfies $\sigma_{i,n} \ge |\alpha_{P_{i,n}} - \alpha_{P_{i+1,n}}| \ge |g_0^+(P_{i,n}) - g_0^+(P_{i+1,n})|$. As in Karakuş's `lem:geo`, in coordinates where the limiting edge is horizontal, the facing edges of $P_{i,n}$ and $P_{i+1,n}$ over $I_i$ bound a wedge $T_{i,n} \subset U_n \cap B(0, 10)$ of base length $\ell$ (with $\ell = \frac13$ in the axis-parallel case) and area $\ge \frac12 \ell^2 \sigma_{i,n}$.

* **Case 1 ($\sigma_{i,n} \ge 400\varepsilon_n / \ell^2$, i.e. $\sigma_{i,n} \ge 3600\varepsilon_n$ for $\ell = \frac13$):** The wedge has area $\ge \frac12\ell^2\sigma_{i,n}$ while $S_{\varepsilon_n}$ meets its bounding box in area $O(\varepsilon_n)$, which is strictly smaller than $\frac14\ell^2\sigma_{i,n}$ by the threshold $400\varepsilon_n/\ell^2$. Thus $\mathrm{Area}(T_{i,n} \setminus S_{\varepsilon_n}) \gtrsim \ell^2\sigma_{i,n}$.
* **Case 2 ($\sigma_{i,n} < 400\varepsilon_n / \ell^2$, i.e. $\sigma_{i,n} < 3600\varepsilon_n$ for $\ell = \frac13$):** Then *both* tiles have inclination $> (5000 - 3600)\varepsilon_n = 1400\varepsilon_n \ge 600\varepsilon_n = 200\varepsilon_n/\ell$ (and in the strictly-positive-limit branch, inclination is $\Omega(1) \ge 200\varepsilon_n/\ell_i$ for all large $n$). Slicing the wedge parallel to its base edge (which makes angle $\phi \in [200\varepsilon_n/\ell,\, \frac{\pi}{2} - 200\varepsilon_n/\ell]$ with the coordinate axes), each slice of length $L \ge \ell/2$ crosses $S_{\varepsilon_n}$ in total length at most
  $$2L\varepsilon_n + \frac{\varepsilon_n}{\sin\phi} + \frac{\varepsilon_n}{\cos\phi} \;\le\; \frac12 L$$
  for $\varepsilon_n$ small. Integrating across the wedge gives $\mathrm{Area}(T_{i,n} \setminus S_{\varepsilon_n}) \gtrsim \ell^2 \sigma_{i,n}$.

In both cases $|g_0^+(P_{i,n}) - g_0^+(P_{i+1,n})| \le C_i W^{\mathrm{out}}_n$ for each step along the finite chain; summing over the finitely many pairs of retained tiles yields a contradiction with $\Delta_n > n W^{\mathrm{out}}_n$. $\blacksquare$

**Covered-only smoothing and Sobolev bound.** Let $\mathcal{C} := \bigcup_{Q} Q$ be the covered union of the completed packing, and let $\varphi \ge 0$ be a smooth unit-integral kernel supported in $B(0, 3)$ and strictly positive on $B(0, 2)$. Define $D_\varphi(p) := \int_{\mathcal{C}} \varphi(p - q)\,dq$, and pick a smooth cutoff $\psi : [0,1] \to [0,1]$ with $\psi = 0$ on $[0, \frac14]$ and $\psi = 1$ on $[\frac12, 1]$. Set
$$g^+(p) := \psi\bigl(D_\varphi(p)\bigr)\,\frac{\int_{\mathcal{C}} \varphi(p-q)\,g_0^+(q)\,dq}{D_\varphi(p)}$$
(interpreted as $0$ where $D_\varphi(p) \le \frac14$).
* Where $D_\varphi(p) \ge \frac12$: $\psi(D_\varphi) = 1$ and $\nabla\psi(D_\varphi) = 0$. Picking any reference tile $Q_{\mathrm{ref}}$ meeting $B(p, 3)$ and setting $v := g_0^+(Q_{\mathrm{ref}})$, subtracting $v$ from the quotient yields
  $$\nabla g^+(p) = \frac{D_\varphi(p)\int_{\mathcal{C}} \nabla\varphi(p-q)(g_0^+(q)-v)\,dq - \bigl(\int_{\mathcal{C}}\varphi(p-q)(g_0^+(q)-v)\,dq\bigr)\int_{\mathcal{C}}\nabla\varphi(p-q)\,dq}{D_\varphi(p)^2}.$$
  Every integral runs **only over $\mathcal{C} \cap B(p, 3)$** (zero contribution from $U \cap S_\varepsilon$!), where $|g_0^+(q) - v| \le C_1 w_{\mathrm{out}}(p)$ by Lemma 3.1. Hence $|\nabla g^+(p)| \lesssim w_{\mathrm{out}}(p)$.
* Where $D_\varphi(p) < \frac12$: we have $\mathrm{Area}(U \cap B(p, 3)) \ge c > 0$, so for $\varepsilon$ small, $w_{\mathrm{out}}(p) \ge c/2$, whence $|\nabla g^+(p)| \lesssim 1 \lesssim w_{\mathrm{out}}(p)$ automatically.

Thus $\iint_{\mathbb{R}^2} |\nabla g^+| \lesssim \iint_{\mathbb{R}^2} w_{\mathrm{out}} \lesssim Y$. Since $g^+$ is compactly supported and satisfies $g^+ \gtrsim \alpha_Q$ on every tile $Q$ with $\alpha_Q \ge 2C_0\varepsilon$ (whenever $D_\varphi \ge \frac12$ on $Q$; tiles with $D_\varphi < \frac12$ somewhere have $w_{\mathrm{out}} \ge c/2$ and count at most $O(Y) \lesssim Y^2$ if $Y \ge c$, while if $Y < c/2$ no such tile exists!), the 2D FTC Sobolev inequality $\|g^+\|_2 \le \frac12\|\nabla g^+\|_1$ gives
$$Z_+ \;=\; \sum_{\alpha_Q \ge 2C_0\varepsilon} \alpha_Q^2 \;\lesssim\; Y^2 \qquad \text{(for } Y \ge 0\text{, once } \varepsilon \le \varepsilon_0 \text{ is small)}. \tag{5}$$
*(Check $Y < c/2$ explicitly: if $Y < c/2$ and $\varepsilon$ is small, $D_\varphi(p) = 1 - \int_U \varphi(p-q)\,dq \ge 1 - \|\varphi\|_\infty(Y + 40\varepsilon) \ge \frac12$ **everywhere**, so $g^+ \gtrsim \alpha_Q$ holds on every tile with $\alpha_Q \ge 2C_0\varepsilon$, and $Z_+ \lesssim Y^2$ holds even when $Y \to 0$!)*

#### Step 2: Phase-defect sets at a *fixed* threshold $\tau = \tau_0$

Let $B_x := \{p \in D : |z_x(p) - 1| \ge \frac14\}$ and $B_y := \{p \in D : |z_y(p) - 1| \ge \frac14\}$. Apply Karakuş's `lem:occupation` (`RealSectionDefect.lean`) to the real-rectangle completion of $D = [0, k+\varepsilon]^2$ at a **fixed constant** $\tau = \tau_0 > 0$:
* incoming labels outside $(0, k+\varepsilon)$ occupy strips of width $O(E)$,
* exceptional stopped/lateral-edge labels occupy length $O(E / \tau_0) = O(E)$,
* on surviving trajectories, $\int |z_y - 1| \lesssim E + \mathcal{A}_{\le C_*\tau_0} \le E + X + Z_+$.

By Markov's inequality on each slice, $|B_y(y)|, |B_x(x)| \lesssim E + X + Z_+$, so integrating over $[0, k+\varepsilon]$ gives
$$\mathrm{Area}(B_x) + \mathrm{Area}(B_y) \;\lesssim\; k(E + X + Z_+). \tag{6}$$

#### Step 3: Unweighted single diagonal Fourier mode ($\psi \equiv 1$)

Integrate $e^{2\pi i(x+y)}$ directly over $D = [0, k+\varepsilon]^2$:
$$\left|\iint_D e^{2\pi i(x+y)}\,dx\,dy\right| = \left|\frac{e^{2\pi i\varepsilon} - 1}{2\pi i}\right|^2 \le \varepsilon^2.$$
Using Karakuş's exact tile moment (`DiagonalMoment.lean`),
$$\iint_Q e^{2\pi i(x+y)}\,dx\,dy = -e^{2\pi i(x_Q+y_Q)}\,\nu(\alpha_Q), \qquad \nu(\alpha) := -S(\cos\alpha+\sin\alpha)S(\cos\alpha-\sin\alpha),$$
which satisfies $0 < c_1\alpha^2 \le \nu(\alpha) \le C_1\alpha^2$ for all $\alpha \in (0, \pi/4]$, taking real parts with $|\iint_U e^{2\pi i(x+y)}| \le E$ yields
$$\sum_{Q \in \mathcal{P}} \cos\!\bigl(2\pi(x_Q + y_Q)\bigr)\,\nu(\alpha_Q) \;\le\; \varepsilon^2 + E.$$
For any tile $Q$ with $\alpha_Q < 2C_0\varepsilon \le \frac{1}{100}$ that is **not** wholly contained in $B_x$ and **not** wholly contained in $B_y$, pick $p_1 \in Q \setminus B_x$ and $p_2 \in Q \setminus B_y$. Since $|h_x(p_1) - (x_Q - \frac12)| \le \alpha_Q < \frac{1}{100}$ and $|e^{2\pi i h_x(p_1)} - 1| < \frac14$, we get $\mathrm{dist}(x_Q - \frac12, \mathbb{Z}) < \frac{1}{18}$ and likewise $\mathrm{dist}(y_Q - \frac12, \mathbb{Z}) < \frac{1}{18}$, hence $\mathrm{dist}(x_Q + y_Q, \mathbb{Z}) < \frac19$ and $\cos(2\pi(x_Q + y_Q)) > \frac12$.

Moving tiles with $Q \subset B_x \cup B_y$ (count $\le \mathrm{Area}(B_x) + \mathrm{Area}(B_y)$) and $\alpha_Q \ge 2C_0\varepsilon$ to the right-hand side and using (6) yields
$$X \;\le\; C_4\Bigl(\varepsilon^2 + E + k\varepsilon^2(E + X + Z_+) + Z_+\Bigr). \tag{7}$$

#### Step 4: Closing algebra

Assume $\varepsilon \le c_* k^{-1/2}$ (so $k\varepsilon^2 \le c_*^2$, $E \le 3k\varepsilon$, $\varepsilon E \le 3c_*^2$).
1. By (5) and $Y \le E$: $8\varepsilon Z_+ \le 8 C_2 \varepsilon Y^2 \le (24 C_2 c_*^2) Y \le \frac12 Y$ for $c_*$ small. Thus (4) becomes $m + \frac12 Y \le 8\varepsilon X$, so $Y \le 16\varepsilon X$.
2. By Karakuş's coarse energy bound (`AngularEnergy.lean`), $X \le \mathcal{A} \le C_5 E^2 \le 9 C_5 k^2\varepsilon^2$. Combining with (5) and $Y \le 16\varepsilon X$:
   $$Z_+ \;\le\; 256 C_2 \varepsilon^2 X^2 \;\le\; (2304 C_2 C_5 k^2 \varepsilon^4)\, X \;\le\; (2304 C_2 C_5 c_*^4)\, X.$$
3. Choosing $c_*$ small enough so $C_4(k\varepsilon^2 + (1 + k\varepsilon^2)\cdot 2304 C_2 C_5 c_*^4) \le \frac12$, both $k\varepsilon^2 X$ and $Z_+$ absorb into the LHS of (7), leaving $X \le 4 C_4 (\varepsilon^2 + E)$.
4. Substituting into $m \le 8\varepsilon X$ gives
   $$m \;\le\; 32 C_4 \varepsilon(\varepsilon^2 + 3k\varepsilon) \;\le\; 128 C_4 k\varepsilon^2 \;\le\; 128 C_4 c_*^2 \;<\; 1$$
   for $c_*$ small enough, contradicting $m \ge 1$. $\blacksquare$

---

## 5. Single-band tilts, $H_\varepsilon$, and the $k^{-1/2} \to k^{-2/5}$ gap

### Why $k^{-1/2}$ is the exact single-band / Sobolev crossover
In $[0, k+\varepsilon]^2$, empirical low-$f$ packings are dominated by a **single nearly-orthogonal tilted band** of width $w$, height $k$, and tilt $\theta$, with an axis-parallel grid filling the rest:
* Keeping the orthogonal direction axis-parallel parks its $k\varepsilon$ waste inside $S_\varepsilon$ ($Y = 0$), paying non-slit waste $Y$ only along the single band.
* Compressing $w+1$ squares into width $w + \varepsilon$ needs $\frac12 w\theta^2 \approx 1$, so $\theta \approx \sqrt{2/w} \ge \sqrt{2/k}$, and the band's angular energy is $Z_+ = kw\theta^2 \approx 2k$ (independent of $w, \theta$).
* Under slit-immune Sobolev rigidity ($Z_+ \lesssim Y^2$), $2k \lesssim Y^2 \implies Y \gtrsim \sqrt{k}$, matching $2k\varepsilon \gtrsim \sqrt{k} \iff \varepsilon \gtrsim k^{-1/2}$.
* In an **infinite strip** $[0, L] \times [0, k+\varepsilon]$ ($L \to \infty$), periodic tilted $(k+1)$-columns at angle $\theta$ have height $(k+1)\cos\theta + \sin\theta \le k + \varepsilon$ and horizontal density $(k+1)\cos\theta > k$; hence the strip beats the $L \times k$ grid once $\varepsilon > \sin\theta_*$ where $(k+1)\cos\theta_* = k$, i.e. $\varepsilon > \frac{\sqrt{2k+1}}{k+1} \approx \sqrt{2/k}$. Thus $k^{-1/2}$ is **sharp** for any argument that does not capture the band's endcap cost ($w^{3/4}$). In a square, balancing sawtooth waste ($k\theta$) against endcap waste ($w^{3/4}$) forces $w \sim k^{4/5}$, $\theta \sim k^{-2/5}$, and $Y \gtrsim k^{3/5}$ (corresponding to slit-immune Fourier rigidity $Z_{+,\le Y^{-2/3}} \lesssim Y^{5/3}$), yielding $\varepsilon \gtrsim k^{-2/5}$.

### The unified slit-vanishing test $H_\varepsilon$ **[measured]**
To eliminate the unweighted uncovered error $E$ in Step 3 of Theorem 3, zero out $S_\varepsilon$ inside the diagonal mode itself:
$$\phi(t) := w_\varepsilon(t)\bigl(e^{2\pi i t} - \mu_\varepsilon\bigr), \qquad \mu_\varepsilon := \int_0^1 w_\varepsilon(t) e^{2\pi i t}\,dt, \qquad H_\varepsilon(x,y) := W_\varepsilon(x,y) - 4\varepsilon\,\mathrm{Re}\bigl(\phi(x)\phi(y)\bigr).$$
Then $H_\varepsilon \equiv 0$ on $S_\varepsilon$, $\iint_D H_\varepsilon = k^2$ exactly, $\iint_{C_{i,j}} H_\varepsilon = 1$, and $\iint_U H_\varepsilon \ge \frac12 Y$ for small $\varepsilon$. Exact polygon-clipping tests ($\varepsilon = 0.02$, $\pm\theta \in [-0.1, 0.1]$) confirm:
* $1 - \iint_Q H_\varepsilon \le 0$ for every tile near the integer grid ($|\phi_x|, |\phi_y| \le 0.1$, $|\theta_Q| \le 0.1$), and
* $1 - \iint_Q H_\varepsilon \le 6\varepsilon\theta_Q^2$ globally over $\mathbb{T}^2 \times [-\pi/4, \pi/4]$.

Applying the Type A/B/C cell decomposition at $t = E^{-2/3}$ to $H_\varepsilon$ absorbs the mixed cells ($\varepsilon Y E^{2/3} \ll Y$ for $\varepsilon \ll k^{-2/5}$) and the slit-immune tilts ($\varepsilon Z_+ \lesssim \varepsilon Y^2 \ll Y$ for $\varepsilon \ll k^{-5/11}$ since $Y \lesssim \varepsilon E^{5/3}$), collapsing the entire range $\varepsilon \ll k^{-5/11}$ to
$$m + \frac18 Y \;\lesssim\; \varepsilon^3 M, \qquad M := \#\bigl\{Q \subset B_x \cup B_y : \alpha_Q < 2C_0\varepsilon\bigr\}.$$
The obstruction right at $\varepsilon = k^{-1/2}$ is a tilted block of width $w = k^{3/4}$ and height $k$ at angle $\theta = \varepsilon = k^{-1/2}$: its sawtooth hides in $S_\varepsilon$, its vertical drift $w\theta = k^{1/4} \gg 1$ puts $M \asymp k^{7/4}$ tiles into $B_y$, and only its endcap waste $Y \sim k^{1/2}$ rules it out. Pushing past $k^{-1/2}$ toward $k^{-2/5}$ therefore reduces to bounding $M$ in terms of $Y$ (avoiding $E$-inflation from shifted-row vertical $\varepsilon$-slits) and/or upgrading Lemma 3.1 + Sobolev to slit-immune Fourier rigidity on $Y$.

---

## 6. Lean 4 formalization (`lean-above-int/`)

All three tiers are formalized and verified in `lean-above-int/` (Lean `v4.36.0`, Mathlib `v4.36.0`, building on `Hakkush-07/square-packing` pinned at `c2dc51229059d76aeb5e8c160b482a58194250c3`; `lean/` on Lean 4.33.1 is untouched). `lake build AboveInt` builds cleanly with zero warnings, zero `sorry`s, and `#print axioms` confirms only `[propext, Classical.choice, Quot.sound]`.

| Tier | Module | Main verified theorems | Lines |
|---|---|---|---|
| **Tier 1** | `AboveInt/SignedTileBound.lean` | `one_sub_integral_extraSquareTest_le`, `one_sub_integral_extraSquareTest_le_sq` | 1,884 |
| **Tier 1** | `AboveInt/CoarseAboveInteger.lean` | `extra_add_nonSlitWaste_le_angularEnergy`, `exists_minimumSide_extra_coarse` | 277 |
| **Tier 2** | `AboveInt/RigidityAboveInteger.lean` | `exists_extra_add_nonSlitWaste_le_rpow`, `exists_minimumSide_extra_rigidity` | 1,116 |
| **Tier 3** | `AboveInt/SlitStability.lean` | `exists_slit_orientation_stability` (Lemma 3.1, with threshold $C_0 = 5000$ and $\ell = \frac13$ axis-parallel detour chain) | 2,169 |
| **Tier 3** | `AboveInt/SlitEnergy.lean` | `exists_largeSlitEnergy_le_sq` ($Z_+ \le C_2 Y^2$ via covered-only smoothing + 2D FTC Sobolev) | 954 |
| **Tier 3** | `AboveInt/SqrtAboveInteger.lean` | `exists_minimumSide_extra_sqrt_of_ge_one`, `exists_minimumSide_extra_sqrt`, `exists_minimumSide_extra_combined`, `exists_packingNumber_eq_sq_just_above_int` | 900 |
| **Explicit** | `AboveInt/ExplicitCoarse.lean` | `angularEnergy_le_explicit_sq` ($\mathcal{A} \le 2.353 \times 10^8 E^2$), `minimumSide_extra_explicit_coarse` ($\frac{1}{2600} m^{1/3} k^{-2/3}$), `minimumWaste_halfInteger_explicit_sqrt` ($W(k+\frac12) \ge \frac{1}{28000}\sqrt{k}$); **zero compactness** | 2,646 |

*(Note: Theorem 1 and `ExplicitCoarse.lean` have fully explicit constants and do not invoke compactness; Theorems 2 and 3 inherit non-constructive existential constants from compactness via `exists_diskPackingLimit`. In `ExplicitCoarse.lean`, stepping horizontally at pitch $h = \frac52$ with probe radius $\rho = \frac{1}{100}$ uses an L-bridge $Q_m \to Q'_m \to Q_{m+1}$ via the corner box $[x_m - \rho, x_m + \rho] \times [y_{m+1} - \rho, y_{m+1} + \rho]$ to guarantee overlap width $\ge \frac{7}{25}$ on both legs, plus a 1-tile axis-parallel right-wall extension, avoiding any exterior-grid construction or compactness.)*
