# Two orientations just above an integer (2026-12-16)

Working note. Theorem 5 had one referee pass by a separate AI agent (2026-12-16; its repairs are included); §§5–6 had a second such pass, also included, and §7 a third, which found no error. No human review, nothing in Lean. Continues the conjecture in §2 of [`clean-band-2026-12-16.md`](clean-band-2026-12-16.md).

> **Conjecture.** If $k^2+1$ unit squares, each at angle $0$ or at one common angle $\theta\in(0,\pi/4]$, fit in $[0,k+\varepsilon]^2$, then $\varepsilon\ge c\,k^{-1/3}$.

**Status.** Proved here for packings whose tilted squares form straight rows (or columns) with a free end (Theorem 5), for two crossing straight bands with edges parallel to the walls (Corollary 8), and for two crossing bands that taper, under conditions stated in §6 (Theorem 10). The two bands may have opposite tilts. Bands that lean as a whole are covered only singly. With no assumption on the arrangement, the conjecture is proved for $\theta\le Bk^{-1/2}$ (Theorem 11, §7). All of this relies on the cited parts of Karakuş, *One more square above a grid*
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

## 5. Crossing bands

Rows and columns are as in §4, but now some may be *blocked* (no free end). Where a band of rows crosses a band of columns, the block they share can be filled with rows whose ends lie flush against the
columns. This costs no waste, and the squares in it can have both phases far from 0 with no waste nearby. So the argument of §4 does fail there. What saves the bound is that the bands must end somewhere.

Call a column *exposed* if from at least half of the points of its left side the horizontal segment to the left wall meets no tilted square, or the same on the right. An exposed row is defined the same way with its long
sides and the top or bottom wall. The end column of a band of columns is exposed.

**Lemma 6.** Let $\theta\le2K\varepsilon$ and $\varepsilon$ be small. An exposed row or column of length $\ell$ with $\ell\sin\theta\ge2$ forces $Y\ge.03\,\ell$.

*Proof.* Take a column exposed on the left. At height $y$ let $x(y)$ be the position of its left side. If the segment to the wall is free, it crosses only upright squares and gaps, so the gaps have total length $D\ge0$ with
$D\equiv x(y)$ mod 1. As in (c), at most $\varepsilon(D+1)$ of this lies in vertical slits. So if $x(y)$ mod 1 is in $[.1,1)$, at least $.09$ lies outside them. Now $x(y)$ moves at constant rate $\tan\theta$ and sweeps at least
two full periods, so its phase is in $[0,.1)$ for at most $.15\,\ell$ of the heights. Horizontal slits take at most $3\varepsilon\ell$ more. This leaves at least $(.5-.15-.01)\,\ell$ heights with waste $.09$ each. $\blacksquare$

> **Theorem 7.** For every $A$ there is $c(A)>0$ with the following property. Suppose the tilted squares of a packing of $k^2+1$ squares in side $k+\varepsilon$ form rows and columns, and there is an exposed row or column of length $\ell$
> such that at most $A\,\ell\,L_{\max}$ squares lie in blocked rows and columns. Then $\varepsilon\ge c(A)\,k^{-1/3}$.

*Proof.* Suppose $E\le c_0\varepsilon^{-2}$. Then $E\le4K^2c_0\theta^{-2}$, so (a)–(d) apply: (a) to all rows and columns, (b)–(d) to the free ones. With (1),
$$m+Y\;\le\;C\varepsilon Y+X_B,\qquad X_B=C\varepsilon\theta^2A\,\ell\,L_{\max},\qquad L_{\max}\le C(c_0\varepsilon^{-2}+\theta^{-1}).$$
- *Long end, $\ell\sin\theta\ge2$.* By Lemma 6 $\ell\le34\,Y$, and $\theta^2L_{\max}\le C$, so $X_B\le CA\,\varepsilon\,Y\le\frac14Y$ for small $\varepsilon$.
- *Short end, $\ell\le3/\theta$.* Then $X_B\le CA\,\varepsilon\theta\,(c_0\varepsilon^{-2}+\theta^{-1})\le CA\,(c_0+\varepsilon)\le\frac14$, using $\theta\le2K\varepsilon$ and $c_0$ small depending on $A$.

Either way $m\le\frac14$, so $m=0$. Hence $E>c_0\varepsilon^{-2}$, and $E\le3k\varepsilon$ gives the claim. $\blacksquare$

A *straight band* of rows is a stack of rows of one length and one tilt, each slid along the next so that the edges of the band are parallel to the side walls, up to $O(1)$. A straight band of columns is the same with the directions
exchanged. Two such bands *cross* if they share a block, filled with rows or with columns. (Stacking rows squarely instead gives a band that leans by $\theta$ per unit length. That is not covered here.)

**Corollary 8.** Two crossing straight bands need $\varepsilon\ge c\,k^{-1/3}$. Their tilts may be equal or opposite.

*Proof.* Let the columns have length $\ell$ and the rows length $b$. A blocked row has both ends level with the column band, and a blocked column has both ends facing the row band. So all their squares lie in the shared block, up to $O(1)$
at its edges, and number at most $C\ell b\le C\ell L_{\max}$. If the column band sticks out of the row band on some side, its end column there is exposed, and Theorem 7 applies. If it does not, the row band sticks out above or below, its end
row is exposed, and Theorem 7 applies with the roles exchanged. (If neither sticks out, all tilted squares lie in one block of rows or columns, whose ends are free: Theorem 5.) $\blacksquare$

**Remark (several parallel bands).** [Sketch, not a proof.] Rows of a middle band are blocked by the bands beside it. It should be possible to handle them as in §4: follow the path on through the rows it meets, entering and leaving each by its ends. If a path crosses
at most $n$ rows, the tilt changes $\Phi$ by at most $n(1-\cos\theta)(L_{\max}+1)$, small if $c_0,\varepsilon\ll1/n$. A path is determined by any of its points and its direction, so each point is charged at most $Cn(L_{\max}+1)$ times. With Theorem 7 this
should give the bound for $p$ vertical and $q$ horizontal straight bands, with a constant depending on $p$ and $q$. Still to show: that enough paths land on the ends of the rows they meet.

**Does a crossing help the constant?** [Heuristic.] Count waste to leading order: $\theta/2$ per unit of band border, $g/2$ per band end (here $g\approx2/\theta^2$ is the length of a row), nothing in the shared block. One band and two crossing bands then need the same $\varepsilon$ to
leading order, $3/(2k)^{1/3}$. The crossing saves border of cost about $g\theta$, but one band alone saves $g\varepsilon$ of slit area, and $\varepsilon\approx1.5\,\theta$. So in this model the crossing needs a larger $\varepsilon$, by about $\theta^2/4\approx.63\,k^{-2/3}$.

*Check.* `two-orientations-2026-12-16/ends.py` minimises the waste in Lemma 6 over starting phases, with the worst half of the heights blocked: at least $.080$ per unit length, against $.03$.

## 6. Opposite tilts and tapered bands

**Opposite tilts.** Theorems 5 and 7 and Lemma 6 hold with the same proofs if each row or column has tilt $+\theta$ or $-\theta$. In (1), [K, Lemma 3] depends only on $|\theta|$. In (a), $g$ averages $|\alpha|$ and $|f|\le C\theta$, so the
bounds for $q$ and $B_x$ do not change, and $z_v$ turns at rate $\pm\tan\theta$, constant along each row. In (b)–(d) a tilted square lowers $\Phi$ by $1-\cos\theta$ for either sign. So a junction of two arms at opposite
tilts cannot improve the exponent either, within these classes. In Corollary 8 and below each band must have a single sign. If the tilt changes sign part way along a band, so that the band bends, it can cover both ends of many columns
outside the shared block, and the count of blocked squares fails.

**Tapered crossing.** One band of rows and one band of columns cross, each with a single tilt, $+\theta$ or $-\theta$. Blocked rows and columns lie in the shared block. On one side of the block number the columns $1,2,\dots$ going outwards, and assume:
- neighbouring columns have only uncovered area between them, and the range of heights of each contains that of the next;
- for at least $\frac34$ of the points of each column's top, and of its bottom, the vertical segment to the wall meets no other tilted square (this needs steps of the taper of at most
  $\frac14\cot\theta$, and a row band that does not lie above or below these columns);
- at the heights the taper has left, the horizontal segment to the side wall meets no other tilted square.

If the edges of the row band are parallel to the walls, this can be had on one side. Say the columns lean left going up, and the block ends flush against column 1. Then column 1 and those to its left have their tops and bottoms to the left of the
row band. On the other side the columns lean under the band, and the condition fails. If the row band leans as a whole, its two arms can cover one end of the columns on each side, and Theorem 10 does not apply.

Assume the same for the rows on one side of the block. Let $\ell$ and $b$ be the lengths of the first column and the first row, and let at most $A\,\ell\,b$ squares lie in blocked rows and columns. The band may be cut off at any point, or
run down to nothing.

**Lemma 9.** Let $E\le c_0\varepsilon^{-2}$. Then $\ell\le100/\theta$, or $\ell^2\le3000\,E/\theta$, or $Y\ge.01\,\ell$. The same holds for $b$.

*Proof.* Suppose the first two fail. Let $N$ be the number of columns before the first one shorter than $\ell/2$.
1. *$N$ is small.* For at least half of the $s$ in a column, the vertical path through it is clear at both ends. The path crosses a whole number of squares, so its gaps add up to $\varepsilon+j(1-\cos\theta)$ plus an integer, where $j$ is the
   number of tilted squares. By (a) $j(1-\cos\theta)<\frac12$, so the integer is not negative. So each of the $N$ columns has waste at least about $\frac12\cdot\frac{\ell}{2}\cdot\frac{\theta^2}2$ on its paths. A point lies on paths of at most three
   columns: its own, if it is in a gap of one, and one for each direction, by the argument in (d). Hence $N\theta^2\le30E/\ell\le\ell\theta/100$. (This bounds $N$ by $E$, not $Y$: these gaps may be hidden in slits.)
2. *Gaps between columns.* Let $\Sigma$ be the total gap between neighbours among the first $N$. They face each other over a length of about $\ell/2$, along which the gap drifts sideways through many periods. So the slits hide only a small part, and
   $Y\ge.4\,\ell\,\Sigma$. If $\Sigma\ge\frac12$ we are done.
3. *The end.* Let $S$ be the heights covered by column 1 but not by column $N+1$; $|S|\ge.49\,\ell$. From the side wall, a horizontal line at height $y\in S$ meets only upright squares and gaps, then the side of one of the first $N$
   columns. (It meets a top or bottom edge instead for a set of heights of size at most $2N\theta\le.02\,\ell$.) The phase of that point is $\mp y\tan\theta+r(y)$. Here $r$ changes only when the column changes, by $\sec\theta-1$ plus the
   gap per column, and is monotone on the upper and on the lower part of $S$. Its total variation is at most $v=N\theta^2+2\Sigma\le.02\,\ell\theta$. The phase is in $[0,.1)$ for at most $.1|S|+C/\theta+2v/\theta$ of the heights, less than
   $.15\,\ell$ if the constant $100$ is taken large enough. At the others, at least $.3\,\ell$, the waste outside the slits is at least $.09$, as in Lemma 6. $\blacksquare$

> **Theorem 10.** A tapered crossing with $k^2+1$ squares in side $k+\varepsilon$ has $\varepsilon\ge c(A)\,k^{-1/3}$.

*Proof.* Suppose $E\le c_0\varepsilon^{-2}$. As in Theorem 7, $m+Y\le C\varepsilon Y+X_B$ with $X_B=CA\,\varepsilon\theta^2\ell b$.
- If $Y\ge.01\,\ell$: $\theta^2b\le C$ by (a), so $X_B\le CA\,\varepsilon\,Y\le\frac14Y$. The same if $Y\ge.01\,b$.
- Otherwise $\ell$ and $b$ are both at most $C(\theta^{-1}+\sqrt{E/\theta})$, so $X_B\le CA\,\varepsilon\,(1+\theta E)\le CA\,(\varepsilon+2Kc_0)\le\frac14$.

Either way $m=0$, so $E>c_0\varepsilon^{-2}$, which gives the claim. $\blacksquare$

*Meaning.* A taper can avoid the cost of an end only by keeping its edge in step with the grid. The edge of each column drifts sideways by $\theta$ per unit of height, and passing to the next column gives back only $\theta^2/2$ (or more if there are gaps between columns, which step 2 charges for). So the taper
must be about $2/\theta$ times as long as the band is thick. Every column in it loses about $\ell\theta^2/2$ of waste, and that is too expensive.

*Check.* `taper.py` finds the cheapest end by dynamic programming. If the taper gives back a fraction $q$ of the drift, the cost per unit height is about $\frac12(1-q)$: .50 at $q=0$, .48 at $q=.04$, .25 at $q=.5$, 0 at $q=1$.

## 7. Shallow tilts, any arrangement

Here the tilted squares may lie anywhere. They may also have different tilts. The tilt of a square is its signed angle $\theta_Q\in[-\pi/4,\pi/4)$ from upright, and "at most $\theta$" means $|\theta_Q|\le\theta$: both signs may occur in one packing.

> **Theorem 11.** For every $K_1$ there are $c,\varepsilon_0>0$ such that the following holds for $0<\varepsilon<\varepsilon_0$. If a packing of more than $k^2$ unit squares in side $k+\varepsilon$ has all tilts at most $\theta$, where $0<\theta\le K_1\varepsilon$, then
> $$E\;\ge\;\frac{c}{\theta\sqrt\varepsilon},\qquad\text{and so}\qquad \varepsilon\;\ge\;c'\,(k\theta)^{-2/3}.$$

**Corollary 12.** Let $k^2+1$ squares, each at angle $0$, $\theta$ or $-\theta$, fit in side $k+\varepsilon$. If $\varepsilon<\varepsilon_0$ then $\varepsilon\ge c\,(k\theta)^{-2/3}$. If $\theta\le Bk^{-1/2}$ then $\varepsilon\ge c(B)\,k^{-1/3}$ always.

*Proof of the corollary.* By §1, which uses only $|\theta_Q|$, $\theta\le2K\varepsilon$. So Theorem 11 applies. (The first bound is for $\varepsilon<\varepsilon_0$. For $\varepsilon\ge\varepsilon_0$ the second one is trivial.) $\blacksquare$

At $\theta\asymp\varepsilon$ the theorem gives back $E\gtrsim\varepsilon^{-3/2}$ of [K]. The gain for smaller $\theta$ comes from using $\theta$ in place of [K]'s cutoffs $\lambda=K\varepsilon$ and $\tau=\sqrt\varepsilon$.

*Proof.* Write $A=\sum_Q\alpha_Q^2$. Let $M$ count the tilted squares with both phases more than $.10$ from 0. Choose [K]'s $K$ larger than $K_1$, and $\varepsilon_0$ small depending on $K_1$, so that
$\theta\le K_1\varepsilon$ is below $\sqrt\varepsilon$ and below the absolute thresholds in [K] ($\eta$ in Lemma 3, $\sigma$ in Lemma 6, $1/100$ in the slice bound). Then $b_Q=1$ for every square. Also $g\le\theta$, since $g$ is at most an average of
the $\alpha_Q$, so $C_\tau=C_\sigma=1$. So no cutoff is needed anywhere, and
the terms with $Y/\lambda$ and $Y/\tau$ are absent. The constants $C$ are absolute; only $c_0$ and $\varepsilon_0$ depend on $K_1$.

**Step 1: $A\le C\,(1+E+\theta E^2)$.** This is [K, §§3–6] with the following sizes.
- $q=\sec g-1\le Cg^2$ and $|\nabla q|\le C\theta|\nabla g|$, so $\|q\|_1\le C\int g^2\le CE^2$ by [K, (5)], and $\|\nabla q\|_1\le C\theta E$. Thus [K]'s $D$ becomes $\theta E$. [K, Lemma 4] reads $\le CE$, and [K, (7)] reads $\sup_x\!\int|A_y|\,dy+\sup_y\!\int|B_x|\,dx\le C\theta E$,
  $\int|A_yB_x|\le C\theta^2E^2$, $\int(|A_x|+|B_y|)\le CE^2$. (Here $A_x,A_y$ are derivatives of the transported phase, not of the sum $A$.)
- Smooth at scale $\ell=1/\theta$ instead of $1/\varepsilon$. The terms of (8) are $E^2/\ell=\theta E^2$, then $\theta^2E^2$ from $|A_yB_x|$, and at most $C\theta^2E^2$ from $|A_xB_y|\le(q+|f||A_y|)(q+|f||B_x|)$. So $\|\psi_{xy}\|_1\le C\theta E^2$.
- Let $\omega=\alpha_Q$ on tiles. Then $\int\omega|\nabla F(\cdot-b)|\le C\theta E^2$: for $A_x,B_y$ use $\omega\le\theta$, for $A_y,B_x$ use $\int\sup g\le CE$ with the line bounds. So in (9) $\int\omega(|\nabla\psi|+|\nabla^2\psi|)\le C\theta E^2$, and
  $\int\omega^2|\psi-F|\le C\,\theta\,\ell\cdot\theta E^2=C\theta E^2$.
- In the response of a tile, $|z_hz_v-\zeta_Q|\le C\theta$, which costs $\theta\int\omega^2\le C\theta\int g^2\le C\theta E^2$, as $\alpha_Q\le Cg$ on each tile. The phase errors cost $\int\omega^2|z_h-Z_h|\le C\theta\int\sup_yg\,dx\cdot CE\le C\theta E^2$, and the same for $z_v$.
- Summing over all tiles, $A\le C\bigl|\int_{\Omega\setminus U}\psi\,e(x+y)\bigr|+C\theta E^2$. The integral over $\Omega$ is $O(1+\|\psi_{xy}\|_1)$, and the part on $U$ is at most $E$. The first bound is made cell by cell, and the thin border
  adds only $\varepsilon\|\psi_{xy}\|_1+\varepsilon^2$, so it does not matter that $\ell$ may be larger than $k$.

**Step 2: $M\le C(E+A)^2$.** This is [K, Lemma 6]. It needs no bound on $E$.

**Step 3: $A\le C\,(E+\theta^2M)$.** As in [K, §8]: $\int_\Omega(h-2\bar p)\le0$, and the uncovered set contributes $O(E)$. Upright squares contribute 0. A tilted square contributes at least $\alpha_Q^2/20$ if one of its phases is within $.10$ of 0, and at least
$-C\alpha_Q^2\ge-C\theta^2$ otherwise.

**Conclusion.** Suppose $E\le c_0\,\theta^{-1}\varepsilon^{-1/2}$. Then
$$\theta^2E\le c_0\,\theta\,\varepsilon^{-1/2}\le c_0K_1\sqrt\varepsilon,\qquad \theta^3E^2\le c_0^2\,\theta/\varepsilon\le c_0^2K_1 .$$
By Step 1, $\theta^2A\le C(\theta^2+\theta^2E+\theta^3E^2)$, which is as small as we like for small $c_0$ and $\varepsilon$. Steps 2 and 3 give
$$A\le C\bigl(E+\theta^2E\cdot E+\theta^2A\cdot A\bigr),$$
and the last term is absorbed on the left. So $A\le CE$ and $M\le CE^2$. As in (1),
$$m+Y\;\le\;C\,\varepsilon\,\theta^2M\;\le\;C\,\varepsilon\,\theta^2E^2\;\le\;C\,c_0^2\;<\;1 ,$$
so $m=0$, a contradiction. Finally $E\le3k\varepsilon$ gives $k\,\theta\,\varepsilon^{3/2}\ge c$. $\blacksquare$

**What this says about a counterexample to the conjecture.** If $k^2+1$ squares with one tilt fit with $\varepsilon=\delta k^{-1/3}$ and $\delta$ small, then
$$c\,\delta^{-3/2}\,k^{-1/2}\;\le\;\theta\;\le\;C\,\delta\,k^{-1/3}.$$
The window is empty unless $\delta\ge c\,k^{-1/15}$, which is the bound of [K] again. The clean band has $\theta\asymp k^{-1/3}$, the top of the window for $\delta\asymp1$.

*Check.* On the clean bands with $k=43$ to $5587$, $A/(1+E+\theta E^2)$ is .098 to .064 and $M/(E+A)^2$ is .034 to .007, so both bounds hold there with moderate constants. This is a sanity check, not a test of the proof.

## 8. What is left of the conjecture

For one tilt, the window above. Within it, these arrangements are not covered:
1. Bands that are not nested tapers, or that lean as a whole and cross: above all slanted bands that climb about $\theta/2$ per unit length. Both their ends and their edges can stay in step with the grid.
2. Many bands: the constants get worse with the number of bands.
3. Tilted squares that do not form straight rows or columns, or rows broken into many short pieces.
