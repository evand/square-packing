# Two orientations just above an integer (2026-12-16)

Working note. Theorem 5 had one referee pass by a separate AI agent (2026-12-16; its repairs are included); no human review, nothing in Lean. Continues the conjecture in §2 of [`clean-band-2026-12-16.md`](clean-band-2026-12-16.md).

> **Conjecture.** If $k^2+1$ unit squares, each at angle $0$ or at one common angle $\theta\in(0,\pi/4]$, fit in $[0,k+\varepsilon]^2$, then $\varepsilon\ge c\,k^{-1/3}$.

**Status.** Proved here for packings whose tilted squares form straight rows (or columns) with a free end (Theorem 5), given the cited parts of Karakuş, *One more square above a grid*
(`Hakkush-07/square-packing@8be3389`, cited as [K]; his notation). The general case is open and reduces to Lemma L.

Notation: $E$ uncovered area, $Y$ uncovered area outside the $\varepsilon$-slits, $T$ the set of tilted squares, $z_h,z_v$ the phases of a square against the two families of
grid lines, $M$ the number of squares in $T$ with both centre phases more than $.10$ from 0. For $m\ge1$ extra squares $E\le 2k\varepsilon+\varepsilon^2$.
All statements are for $\varepsilon$ below an absolute constant; larger $\varepsilon$ are trivial.

## 1. The tilt is at most a constant times $\varepsilon$

[K, (3)] with cutoff $\lambda=K\varepsilon$ gives $m+Y\lesssim\varepsilon\sum_Q b_Q\alpha_Q^2$, where $b_Q=0$ once $\alpha_Q\ge2K\varepsilon$. With one nonzero angle and $m\ge1$ the right side must be
positive, so
$$\theta\le 2K\varepsilon .$$
Squares with a phase within $.10$ of 0 do not contribute [K, Lemma 3], so also
$$m+Y\;\le\;C\,\varepsilon\,\theta^2 M\;\le\;C'\varepsilon^3 M. \tag{1}$$

## 2. The lemma that is enough

> **Lemma L (open).** There is $\eta(c_0)\to0$ as $c_0\to0$ such that every two-orientation packing with $E\le c_0\varepsilon^{-2}$ has $M\le\eta(c_0)\,\varepsilon^{-3}(1+Y)$.

**Proposition.** Lemma L implies the conjecture.

*Proof.* If $E\le c_0\varepsilon^{-2}$ with $C'\eta(c_0)\le\frac12$, (1) gives $m+Y\le\frac12(1+Y)$, so $m\le\frac12$: no extra square. Hence $E>c_0\varepsilon^{-2}$, and
$E\le3k\varepsilon$ gives $\varepsilon^3\ge c/k$. $\blacksquare$

For arbitrary angles the corresponding threshold in [K] is $E\gtrsim\varepsilon^{-3/2}$. The clean band shows L has the right scale: there $M\asymp\theta^{-2}k$, $Y\asymp\theta^{-2}$,
$\theta\asymp\varepsilon$, so $M\asymp kY$, which reaches $\varepsilon^{-3}Y$ exactly when $k\asymp\varepsilon^{-3}$.

## 3. A horizontal line meets few tilted squares, unless columns slide

Fix a height $y$. Let the tilted part of the line be $n$ intervals, and let $J$ be the sum of the jumps of $z_v$ (distance mod 1) between consecutive squares inside them.

**Lemma S.** For almost every $y$, the length of $T$ on the line is at most $C E+\dfrac C\theta(n+J)$.

*Proof.* Since $\theta\lesssim\varepsilon$, no cutoff is needed in [K, Lemma 4], and it gives $\int|z_v-Z_v|\,dx\le CE$ on the line, with $Z_v=e(B)$ the phase transported from below. The field
$q=\sec g-1$ has $|\nabla q|\le C\theta|\nabla g|$ because $0\le g\le C\theta$, so as in [K, (7)] $\int|B_x|\,dx\le C\theta E$ on every horizontal line. Inside a tilted square $z_v=e(y-s)$ turns at rate
$\sin\theta$ along the line. So on an interval $I$, $z_v\overline{Z_v}=e(\phi)$ with $d\phi=\sin\theta\,dx-B_x\,dx+$ jumps. Integrating by parts,
$$\Bigl|\int_I e(\phi)\,dx\Bigr|\le\frac C\theta\Bigl(1+J_I+\int_I|B_x|\,dx\Bigr).$$
Also $\int_I|1-e(\phi)|\,dx=\int_I|z_v-Z_v|\,dx$. Hence $|I|\le\int_I|z_v-Z_v|+\frac C\theta(1+J_I+\int_I|B_x|)$. Sum over the intervals. $\blacksquare$

The factor $\theta$ in the bound for $B_x$ is what two orientations buy. By symmetry the same holds on vertical lines with $z_h$.

*Meaning.* Where tilted squares form straight rows ($J=0$), $z_v$ sweeps through all phases along a row. The squares above and below cannot all match it, and the mismatch is paid for in waste.
So such a region is at most about $E$ wide. Where they form straight columns that slide against each other, the same holds for its height.

## 4. Theorem for straight rows with a free end

**Class $\mathcal R$.** Every tilted square sits flush in a *row*: an $L\times1$ rectangle at angle $\theta$, holding only tilted squares placed end to end, possibly with gaps between them; a row begins and ends with a square. Rows are disjoint from each
other and from the upright squares. Each row has a *free end*: for at least half of the points of its left side (by length), the horizontal segment from that point to the left wall meets no other tilted square; or the
same on the right. Some or all of the rows may instead be *columns* ($1\times L$ rectangles in the same rotated frame) with a free top or bottom. The upright squares are arbitrary.

This includes a straight band; bands that lean or taper, as long as each row sticks out at most $\frac13\cot\theta$ beyond the next one; a band with one jog per row (each row is cut into two, shifted against each other, and each half uses its outer end); and two such bands side by side.
(Why a condition on the lean: a row above that sticks out by $d$ on the left dips $d\sin\theta$ in front of this row's left end.) It excludes a row with other tilted squares level with both its ends.

> **Theorem 5.** If a packing in $\mathcal R$ has $k^2+1$ squares in side $k+\varepsilon$, then, for $\varepsilon$ below an absolute constant, $E\ge c\,\theta^{-2}\ge c'\varepsilon^{-2}$. So always $\varepsilon\ge c''k^{-1/3}$.

*Proof.* By §1, $\theta\le2K\varepsilon$. Suppose $E\le c_0\theta^{-2}$, with $c_0$ a small absolute constant.

**(a) Rows are short: $L\le C(E+1/\theta)$.** Apply the argument of Lemma S along the row instead of along a horizontal line. On the segment at fixed $s\in[0,1]$, $z_v=e(y-s)$ turns at rate $\tan\theta$ in $x$ and has no
jumps. The bound $\int|z_v-Z_v|\,dx\le CE$ holds on such a segment too: extend it to a graph $y=h(x)$, $|h'|\le\tan\theta$, and in the proof of [K, Lemma 4] integrate $\partial_yG-\partial_x(fG)$ over the region
below the graph instead of below a horizontal line. The flux through the graph is $\int G\,(1+fh')\,dx\ge\frac12\int G\,dx$, and the interior and jump terms are as before. (No cutoff is needed: $g\le C\theta\ll\sqrt\varepsilon$, so
[K]'s $C_\tau$ is 1 and the $Y/\tau$ term is absent.) The same change in [K, (7)] gives $\int|B_x|\,dx\le C\theta E$ along the graph. There $dB=(B_x(1+fh')-qh')\,dx$, and the term $qh'=O(\theta^3)$
adds an error of at most $C\theta^{-1}\theta^3L=C\theta^2L$ after the integration by parts, which is absorbed on the left. Gaps: continue $\phi=y-s-B$ through them, so that the integration by parts runs over the whole row at once. A gap
has the same length for every $s$, so the gaps have total length at most $E$, and leaving them out of $\int e(\phi)$ costs at most $E$. Columns are the same with $z_h$. Hence $\theta^2L\le C(c_0+\theta)$, as small as we like.

**(b) An exact identity along a path.** Let $Q$ be counted by $M$, in a row with free left end. For $s\in[0,1]$ follow the segment at fixed $s$ left to the end of the row, then go horizontally to the wall. In the row the path
meets only tilted squares, from side to side, and gaps. Beyond it there are only upright squares, also crossed from side to side, and uncovered area. Let $\Phi$ be $x$ minus the number of squares crossed, starting from 0 at the
wall. A gap raises $\Phi$ by its $x$-length, an upright square leaves it unchanged, and a tilted square lowers it by $1-\cos\theta$. So $\Phi$ decreases by at most $(1-\cos\theta)(L+1)\le.01$ in total. At $Q$ it agrees with the
$x$-phase of the centre mod 1, up to $\theta$. That phase is more than $.10$ from 0 and $\Phi\ge-.01$, so $\Phi\ge.09$ at $Q$.

**(c) The gaps are not hidden in slits.** At a gap $x\equiv\Phi$ mod 1, so the gap lies in a vertical slit only while $\Phi$ mod 1 is in $[0,\varepsilon)$. Raising $\Phi$ from $\varepsilon$ to $.09$ therefore takes gap length at
least $.09-\varepsilon$ outside the vertical slits. For horizontal slits: beyond the row the path has constant height, and the heights in slits are a set of $s$ of measure at most $3\varepsilon$. Inside the row a gap is a full
$1\times d$ rectangle, and slits cover at most a fraction $3\varepsilon$ of each of its cross-sections. If the gaps on the path total $D$, this hides at most $3\varepsilon D$ there, while the part outside the vertical slits is at
least $\max(.08,\ (1-2\varepsilon)D-.05)$. Let the *tube* of $Q$ be the union of the paths over the $s$ whose path is free, at least half of all $s$. It contains waste outside all slits of area at least
$\frac12(.08)-O(\varepsilon)\ge.03$.

**(d) Each point of waste is charged at most $5(L_{\max}+1)$ times.** A point in a gap of a row or column lies in the tubes of that row's own squares, at most $L_{\max}+1$ of them. Any other tube through the point contains it on its
horizontal or vertical leg. For each of the four directions, only one row or column can have a free leg through the point. Suppose two rows had left-going legs through it, at the same height. The leg of the farther row would cross the
left side of the nearer one, and so enter its first square, which is not allowed. (Legs may pass through gaps of other rows, so a point in a gap can also be charged from outside its own row.) The total is at most $5(L_{\max}+1)$.
For columns, (b) and (c) use vertical paths and the $y$-phase; squares counted by $M$ are far in both phases, so either direction works.

Hence $.03\,M\le5(L_{\max}+1)Y$. By (1) and (a),
$$m+Y\;\le\;C\varepsilon\,\theta^2M\;\le\;C\varepsilon\,\theta^2(L_{\max}+1)\,Y\;\le\;C\varepsilon\,Y\;\le\;\tfrac12Y,$$
so $m\le0$, a contradiction. Thus $E>c_0\theta^{-2}\ge c\,\varepsilon^{-2}$, and $E\le3k\varepsilon$ gives $\varepsilon\ge c''k^{-1/3}$. $\blacksquare$

**The order is sharp:** the clean band is in $\mathcal R$ and has $\varepsilon\asymp k^{-1/3}$.

**Corollary.** For all large $k$, no packing in $\mathcal R$ attains $s(k^2+1)$, since the true order is $k^{-2/5}$, or already $O(k^{-4/11})$ by Erdős–Graham.

*Remarks.* The final inequality has a factor $\varepsilon$ to spare, so the constants do not matter. The step that most needs a second look is the graph version of [K, Lemma 4] and (7) in (a): the referee confirmed it term by term, but did
not rewrite the jump terms in full.
*Numerical checks.* Random tubes with gaps placed to hide in slits, keeping only the worst half of the heights: least waste .0388 for $\varepsilon$ up to .02 and .0486 for $\varepsilon\le.003$, against $.03$ (`two-orientations-2026-12-16/tube.py -3 -1.7` and `-5 -2.5`; 27,777 tubes). Clean bands at $k=43$ to $5587$: $M/(LY)$ is 12.7 to 21.3, against a bound of
about 167 (`bands.py`). These test (b)–(d) on the packings tried, not (a).

## 5. What is left of the conjecture

Rows blocked at both ends by other tilted squares (and columns likewise), and tilted squares that do not form straight rows or columns. Steps (a)–(d) still bound the squares in free rows; what is missing is a bound for the rest.

1. Two crossing bands: the blocked rows lie level with the column band, whose height is at most $C(E+1/\theta)$ by (a). Is that few enough squares, or can the crossing pay for itself?
2. Rows broken into many short pieces.
