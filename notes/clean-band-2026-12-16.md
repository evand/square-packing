# Clean tilted bands and $s(k^2+1)-k$ (2026-12-16)

Write $\delta_k = s(k^2+1)-k$. Companion to
[`above-integer-lower-bounds-2026-12-13.md`](above-integer-lower-bounds-2026-12-13.md), which has the lower bounds.

Labels: **[proved]** = proof in this note; **[computer-assisted]** = proof plus the scripts in
[`clean-band-2026-12-16/`](clean-band-2026-12-16/); **[conditional]**; **[heuristic]**. Nothing here is in Lean or has been
reviewed by a second person.

> **Status update, same day.** Hakan Karakuş has closed the exponent gap: $s(k^2+1)-k\asymp k^{-2/5}$, and
> $s(k^2+m)-k\asymp k^{-2/5}+m/k$ uniformly for $1\le m\le k$ (*One more square above a grid*, `Hakkush-07/square-packing@8be3389`, 2026-12-14; comment on
> jlevy/squares#1245). The lower bound is in Lean and builds on our `lean-above-int/`; the upper bound uses Bui and McClenagan. Not yet reviewed by jlevy and not replayed here.
> So §4 is no longer a route to anything open: it stays as an explanation of why $k^{-1/2}$ was not sharp. The results that stand on their own are §1 and §2.
> His `results/related-problems.md` also proposes waste $O(x^{2/3})$ with the grid and one tilt, has a zero-inclination triangle bound close to step 3 of §2, and
> lists the best exponent for two orientations as undetermined. That is the generic-side version of the conjecture in §2.

## 0. Results

1. **Explicit upper bound [computer-assisted].** For every $k\ge1$,
   $$\delta_k \;<\; \frac{3}{(2k)^{1/3}}-\frac{1}{k^{2/3}} .$$
   Kearney–Shiu (2002, Theorem 2) have $\frac{3}{(2k)^{1/3}}+\frac{3}{(2k)^{2/3}}$ for every $k$. The leading term is the same; the
   second-order term changes from about $+1.89\,k^{-2/3}$ to $-k^{-2/3}$.
2. **The constant $3/2^{1/3}$ is sharp for clean bands [proved].** A grid plus one straight band with upright ends (§2) has
   $\delta\ge(3/2^{1/3}-o(1))\,k^{-1/3}$.
3. **Clean bands are eventually not optimal [proved for the class of §2, using Erdős–Graham 1975].** Their $W(\alpha)=O(\alpha^{7/11})$ gives
   $\delta_k=O(k^{-4/11})=o(k^{-1/3})$ (the first step is in Kearney–Shiu). The 2025–26 preprints of Bui and McClenagan give $O(k^{-2/5})$, which Karakuş shows is the true order. No explicit $k$ follows.
4. **End cost and exponent correspond exactly [conditional; superseded as a route to the lower bound]** (§4). Ends costing $g^\beta$ on a band of width
   $g$ give $\delta_k\lesssim k^{-1/(2\beta+1)}$. An energy bound with exponent $p=1+\frac1{2\beta}$ gives the matching lower bound.
5. **For $s(k^2+m)$ with $m\gg k^{3/5}$, $m\le k$, the leading constant is $\frac12$:** $s(k^2+m)-k=(1+o(1))\frac{m}{2k}$ (§5). Elementary, given the waste bound.

Not improved: any exponent, and every constant in the lower bounds.

## 1. The explicit bound

**Monotonicity** (noted by Kearney–Shiu). Adding an L of $2k+1$ unit squares turns a packing of $k^2+1$ in side $k+f$ into one of $(k+1)^2+1$ in side
$k+1+f$. So $\delta_k$ is non-increasing, and a packing at one $k_0$ bounds every $k\ge k_0$.

**Construction.** Take integers $\tau\ge2$ and $g=2\tau^2-\tau+i$, and let $\theta=\arctan(1/\tau)$, $c=\cos\theta$, $\sigma=\sin\theta$. Put
$$f=(g+1)c+\sigma-g,\qquad h=(g+1)\sigma+c,\qquad S=k+f.$$
* Fill $[0,k-g]\times[0,k]$ with the grid. The strip to its right has width $g+f$ and height $S$.
* Put $R$ rows in the strip, each a $(g+1)\times1$ rectangle tilted by $\theta$, stacked at vertical spacing $\sec\theta$. A row spans the
  strip exactly. The lowest vertex of the first row is at height $y_0$, and $y_0+y_1=Y:=S-h-(R-1)\sec\theta$.
* Below the first row, put upright unit columns on $[j+f,j+f+1]$, $0\le j<g$. With $u=y+(f-\sigma)/\tau$, column $j$ holds
  $\lfloor u_0+j/\tau\rfloor$ squares, since the row's lower side rises with slope $1/\tau$. Fill above the last row by a half-turn, with $u_1$.

The supporting lines of the first and last rows separate the columns from the band, so the interiors are disjoint.

**Count.** The total is $k(k-g)+R(g+1)+\sum_j\lfloor u_0+j/\tau\rfloor+\sum_j\lfloor u_1+j/\tau\rfloor$. Over $\tau$ consecutive $j$,
$$\sum\{u+j/\tau\}=\tfrac{\tau-1}2+\{\tau u\},$$
and $g$ is $2\tau-1$ full periods plus $i$ terms. Choose $y_0<1/\tau$ with $\tau u_0\in\mathbb Z$. Raising $k$ and $R$ together by 1 lowers
$\tau Y$ by $\tau(\sec\theta-1)\le\frac1{2\tau}$. So within $\lceil 1/(\tau(\sec\theta-1))\rceil$ consecutive $k$, some $k$ has
$\{\tau u_1\}<\frac1{2\tau}$. Starting with $Y$ in $[2/\tau+\sec\theta-1,\;2/\tau+2\sec\theta-1)$ keeps $Y\ge y_0$ throughout. The fractional parts
then total at most $(2\tau-1)(\tau-1)+1+2i$. Since $(g+1)c-g=f-\sigma$, the count is at least $k^2+1$ as soon as
$$k(f-\sigma)\;\ge\;1-(g+1)-(g+1)c(f-h)+(f-\sigma)Y-\tfrac{2g(f-\sigma)}\tau-\tfrac{g(g-1)}\tau+(2\tau-1)(\tau-1)+1+2i. \tag{1}$$
Let $K_i(\tau)$ be the threshold from (1), with $Y$ at its maximum, plus the length of the window of $k$. Then $\delta_k\le f_i(\tau)$ for all
$k\ge K_i(\tau)$. As $\tau\to\infty$,
$$f_i=\frac3{2\tau}+\frac{1-2i}{4\tau^2}+O(\tau^{-3}),\qquad K_i=4\tau^3+(4i-10)\tau^2+O(\tau).$$

**Covering all $k$.** Use $i=0,1,2$, then pass to $\tau+1$; note $K_0(\tau+1)=4\tau^3+2\tau^2+O(\tau)$, the value $i=3$ would give. It is enough that
$f_i(\tau)<\beta(K_{i+1}(\tau))$, where $\beta(k)=3(2k)^{-1/3}-k^{-2/3}$ is decreasing in this range. To second order the two sides differ by
$(2^{1/3}-1)(4\tau^3)^{-2/3}>0$, so any constant below $2^{1/3}\approx1.26$ would do in place of 1 for large $k$.
* **$\tau\ge14$** (all $k\ge K_0(14)$, about 9183): `prove.py`, in interval arithmetic with $x=1/\tau$. The scaled difference $\Phi_i(x)$ vanishes at
  $x=0$. The script shows $\Phi_i'>0$ on $[0,\frac1{30}]$ and $\Phi_i>0$ on $[\frac1{30},\frac1{14}]$.
* **$5\le k\le9200$**: `small.py` evaluates the count of this family in 40-digit arithmetic, aborting if a floor is ambiguous, and starts from
  $s(26)\le\frac72+\frac{3\sqrt2}2$ (Friedman's survey). No $k$ fails.
* **$k\le4$**: $\delta_1=1$ and $\delta_k\le\frac1{\sqrt2}$ for $k\ge2$ (from $s(5)$). $\qquad\blacksquare$

`geo.py` builds six members with $k\le63$ as explicit squares and confirms count, containment and disjointness in floating point.

| $k$ | Kearney–Shiu Theorem 2 | this bound |
|---|---|---|
| 100 | .6007 | .4666 |
| 1000 | .2570 | .2281 |
| $10^4$ | .1146 | .1084 |
| $10^6$ | .02400 | .02371 |

For $k$ up to a few hundred, individual packings carried upward by monotonicity do better still. This family itself gives
$\delta_{43}\le.4952$, $\delta_{63}\le.4438$, $\delta_{98}\le.4065$ and $\delta_{173}\le.3468$.

## 2. The constant is sharp for clean bands

**Class $\mathcal C$.** A $(k-g)\times k$ grid, and beside it a strip of width $g+f$ and height $k+f$. The strip holds parallel rows of $L$ unit squares at one
angle $\theta\in(0,\pi/4]$, stacked flush, with upright unit-wide columns of unit squares in the two end wedges.

**Theorem 2.** A packing of $k^2+1$ squares in $\mathcal C$ has $f\ge(3/2^{1/3}-o(1))\,k^{-1/3}$.

*Proof.* We may assume $f\to0$, otherwise there is nothing to prove. If $L\le g$ the strip holds no more than its upright filling, so $L\ge g+1$.
Compare areas. With $A_{\rm end}$ the waste in the two wedges, and at least $\tan\theta$ wasted beside each row,
$$1+R\tan\theta+A_{\rm end}\;\le\;f(k+g)+f^2. \tag{2}$$
1. *Width.* $(g+1)\cos\theta+\sin\theta\le g+f$ gives $(g+1)\frac{\theta^2}2\ge1-f+\sin\theta-o(1)$ when $\theta\to0$, so $\theta\ge(1-o(1))\sqrt{2/g}$.
2. *Border.* Per unit height the strip wastes at least $\sin\theta$ where there are rows and at least $f$ where there are only upright columns. If $f\le\sin\theta$, the
   strip wastes at least $f(k+f)$ plus the wedge waste, which is at least $c_0g-O(1)$ for an absolute $c_0>0$
   (at least $\frac12\tan\theta$ per column, and step 3 when $\theta$ is small). With (2) this gives $1+(c_0g-O(1))^+\le fg$, impossible once $f$ is small. So $f>\sin\theta$. Hence $\theta\to0$,
   $g\to\infty$ by step 1, and the strip wastes at least $k\sin\theta-O(g\theta^2+\theta)$ besides the wedge waste.
3. *Ends.* A wedge is bounded by a line of slope $T=\tan\theta$. A column whose left edge is at $x$ wastes at least the fractional part of the line's height there.
   If no column is left out, the positions are $j+\epsilon_j$ with $0\le\epsilon_j\le f$ non-decreasing. Leaving out $q$ columns in one period changes that period's sum by $O(q)$
   and wastes $q$ times the height there, so it can help only where the height is $O(1)$, which is $O(1/T)$ columns in all. The line climbs by 1 every $1/T$ columns, and over one such period the fractional parts sum to $\frac1{2T}+O(1)$. There
   are $gT+O(1)$ periods, so each wedge wastes at least $\frac g2-O(gT+1/T)$. In total $A_{\rm end}\ge g(1-o(1))$.

If $g\ne o(k)$, (2) and step 3 bound $f$ below by a constant, a contradiction. So $g=o(k)$, and (2) gives
$$f\;\ge\;(1-o(1))\Bigl(\sqrt{2/g}+\frac gk\Bigr)\;\ge\;(1-o(1))\,\frac3{(2k)^{1/3}},$$
with the minimum at $g=(k/\sqrt2)^{2/3}$. $\blacksquare$

**Corollary 3.** For all large $k$, no packing in $\mathcal C$ attains $s(k^2+1)$.

*Proof.* Erdős–Graham give at least $\alpha^2-C\alpha^{7/11}$ squares in side $\alpha$. At $\alpha=k+C'k^{-4/11}$ this exceeds $k^2+1$. So
$\delta_k=O(k^{-4/11})=o(k^{-1/3})$, and Theorem 2 applies. $\blacksquare$

The corollary covers $\mathcal C$ only. Bands that lean, taper or jog are outside it. The natural stronger statement is open here:

> **Conjecture.** A packing of $k^2+1$ squares that uses only two orientations, $0$ and $\theta$, has $f\ge c\,k^{-1/3}$.

Progress: [`two-orientations-2026-12-16.md`](two-orientations-2026-12-16.md) proves this when the tilted squares form straight rows with a free end, which includes moderately leaning and tapered bands, and for two crossing bands, straight (edges parallel to the walls) or tapered. It also proves it for any arrangement if $\theta\le Bk^{-1/2}$.

## 3. Why the crossover is far out [heuristic]

Extra tilts help only inside the end wedges. Let the edge rise by 1 every $\tau$ columns, with $k\approx4\tau^3$ at the clean optimum. Upright columns waste $\tau/2$ per rise.
Replacing them by stacks of $m+1$ squares tilted just enough to fit wastes about $\frac{2\sqrt2}3\tau m^{-1/2}$. Turning the stacks gradually from angle $\sqrt{2/m}$ to about 0
costs a further $m^{3/2}/\sqrt2$. At the best $m\approx\frac23\sqrt\tau$ the total is about $1.54\,\tau^{3/4}$, which beats $\tau/2$ only for $\tau\gtrsim90$: $k$ in the millions.
This is one simple scheme and not a lower bound on the crossover. Carried to large $\tau$ it gives end cost $g^{7/8}$ and $\delta_k\approx3.7\,k^{-4/11}$, the
Erdős–Graham exponent. Writing it out with floors would give an explicit version of Corollary 3.

## 4. End cost and an energy bound [conditional; superseded by Karakuş]

**Upper side.** If both ends of a width-$g$ band can be filled with waste $O(g^\beta)$, then $f\approx\sqrt{2/g}+O(g^\beta/k)$, so $\delta_k\lesssim k^{-1/(2\beta+1)}$.

**Lower side.** Let $\mathcal A=\sum_Q\alpha_Q^2$ be the angular energy and $Y$ the waste outside the $\varepsilon$-slits, as in the companion note. For $1<p\le2$ consider
$$(H_p)\qquad \mathcal A\le C(1+Y)^p .$$

**Proposition 4.** If $(H_p)$ holds for a class of packings of $k^2+1$ squares in side $k+\varepsilon$, then $\varepsilon\ge c\,k^{-(p-1)/p}$ in that class.

*Proof.* Take $\varepsilon\le\frac12$. The balance (1) and Theorem 1 of the companion note give $1+Y\le8\varepsilon\mathcal A\le8C\varepsilon(1+Y)^p$, so
$(1+Y)^{p-1}\ge1/(8C\varepsilon)$. Also $Y\le3k\varepsilon$, and $k\varepsilon\ge\frac25$ because $2k\varepsilon+\varepsilon^2\ge1$. So $1+Y\le6k\varepsilon$, and
$\varepsilon^p\ge c\,k^{-(p-1)}$. $\blacksquare$

The two exponents agree when $p=1+\frac1{2\beta}$:

| ends | $\beta$ | $p$ | $\delta_k$ | status |
|---|---|---|---|---|
| upright | 1 | 3/2 | $k^{-1/3}$ | construction; sharp in $\mathcal C$ |
| Erdős–Graham | 7/8 | 11/7 | $k^{-4/11}$ | construction, published |
| Bui, McClenagan | 3/4 | 5/3 | $k^{-2/5}$ | construction, preprints; optimal (Karakuş) |
| impossible (Karakuş) | 1/2 | 2 | $k^{-1/2}$ | our 12-13 lower bound, not sharp |

* So our $k^{-1/2}$ is the bound one would get if ends could be as cheap as $\sqrt g$.
* Karakuş gets the sharp exponent another way: a packing that beats the grid at side $k+\varepsilon$ wastes at least $c\,\varepsilon^{-3/2}$, which is the conclusion $(H_{5/3})$ would give. Whether $(H_{5/3})$ itself holds is not needed.
* $(H_{3/2})$ for two-orientation packings would prove the conjecture in §2.

## 5. $k^2+m$

* **$k^{3/5}\ll m\le k$ [proved, given the preprint bound $W(x)=O(x^{3/5})$].** With $\varepsilon=s(k^2+m)-k$, area gives $2k\varepsilon+\varepsilon^2\ge m$, and the waste bound gives
  $2k\varepsilon+\varepsilon^2\le m+O(k^{3/5})$. Hence $\varepsilon=\frac m{2k}+O(k^{-2/5})+O(m^2/k^3)$, and $\varepsilon\sim\frac m{2k}$. Our lower bound
  $m^{3/8}k^{-5/8}$ is weaker than area there and meets it at $m=k^{3/5}$.
* **For $m\lesssim k^{3/5}$** the order is $k^{-2/5}$ (Karakuş). What is open just above an integer is constants, not exponents.

## 6. Next steps

1. The two-orientation conjecture (§2). Coordinate with Karakuş first.
2. An explicit all-$k$ bound with a better exponent than $1/3$. wand125's uniform bound just below an integer (jlevy/squares#1249) has explicit end fillings of the same wedge shape that may carry over.
3. Lean for §1: feasible, low priority. It improves only a second-order term.
4. Before calling §1 new outside this repo, check with people who follow this literature: two web searches and the archived papers showed no later explicit bound, which is weak evidence.

## Sources

* P. Erdős, R. L. Graham, *On packing squares with equal squares*, JCTA 19 (1975).
* M. J. Kearney, P. Shiu, *Efficient packing of unit squares in a square*, EJC 9 (2002) #R14. The §1 construction is theirs in outline; what differs is the choice of $g$ between their special sizes.
* Hong Duc Bui, arXiv:2508.04603; Rory McClenagan, arXiv:2602.01484 (both $W(x)=O(x^{3/5})$).
* H. Karakuş, *One more square above a grid* and `results/related-problems.md`, `Hakkush-07/square-packing` (read 2026-12-16).
* Survey of constructions: [`../literature/waste-constructions-2026-10-17.md`](../literature/waste-constructions-2026-10-17.md).

Reproduce (in `search/packer`'s environment, or any Python with mpmath): `prove.py 30 1` (seconds), `small.py 14 9200` (1 min), `geo.py` (seconds).
