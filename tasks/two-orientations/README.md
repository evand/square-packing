# Squares at 0 and ±θ just above an integer: where things stand (2026-12-16)

Start here to continue.  Full statements and proofs: `notes/two-orientations-2026-12-16.md` ("the note").  Background on single bands:
`notes/clean-band-2026-12-16.md`.

**Question.** Fit k² + 1 unit squares, each at angle 0 or ±θ, in side k + ε.  Must ε ≥ c·k^(-1/3)?  With arbitrary angles the true order is k^(-2/5)
(Karakuş, `Hakkush-07/square-packing@8be3389`, [K]), so a yes would show that the better constructions need several different tilts.

## Proved (working proofs)

| packings | note | review |
|---|---|---|
| tilted squares in straight rows or columns, each with a free end | Theorem 5 | one AI pass; small repairs |
| two crossing straight bands, edges parallel to the walls | Corollary 8 | one AI pass; its proof was then rewritten, and the new text has not been re-read |
| two crossing bands that taper, under the conditions in §6 | Theorem 10 | one AI pass; constants and conditions repaired |
| any arrangement, θ ≤ B·k^(-1/2) | Theorem 11, Corollary 12 | one AI pass; no error found |

All rely on [K]'s paper.  No human review, nothing in Lean.  Anything that beats the rate by a factor δ has θ between about δ^(-3/2) k^(-1/2) and δ k^(-1/3).

## Avenues, most promising first

1. **Human read of the note.**  Put the theorems first; it grew section by section.  Look hardest at: §4 step (a) ([K, Lemma 4] carried over to sloped lines),
   Corollary 8 (rewritten), §7 Step 1 (four sections of [K] rerun with θ as the cutoff).
2. **Slanted bands** (note §8, item 1).  The best place for a counterexample, not started.  A band that climbs about θ/2 per unit length can keep its ends and edges in
   step with the grid, so Lemmas 6 and 9 give nothing.  To decide: can the block where two of them cross gain a whole square, for θ in the window above?
3. **A sharper count of far squares.**  Karakuş's Lemma 6 gives M ≤ C(E + A)², and a tilted block shows that the order is right in general.  But the conjecture only needs M
   small against ε^(-3)(1 + Y) (Lemma L).  A bound using Y, the waste outside the slits, would settle every arrangement at once.
4. **Rows with breaks.**  Away from waste, squares at one tilt line up in rows or columns, so pieces can end or switch only at waste.  Try a version of Theorem 5 that allows a
   number of breaks and gets weaker as it grows.  Lemma S (§3) already carries a break term.
5. **Several parallel bands.**  Sketch in §5.  Missing: that enough paths land on the ends of the rows they meet.
6. **Several small tilts in straight rows.**  Expected to work like Theorem 5 when all tilts are at most Kε.  Not checked.
7. **Lean for Theorem 11.**  Karakuş has [K] in Lean (`SquarePacking/WastedSpace/GridThreshold.lean`).  First read how its cutoffs enter, to see how much can be reused.
   Running his code needs Evan's OK.
8. **Explicit constants.**  All constants above are ineffective.  For an explicit bound on the construction side see the clean-band note, §6, item 2.

## Traps met on the way
- Check the live issue threads first: the exponent gap had been closed two days earlier, in a reply on our own issue.
- Waste can hide in the slits: many small gaps inside a column may count towards E but not Y.
- Both ends of a column must be clear for the count in Lemma 9.  A band that bends (changes the sign of its tilt) or leans as a whole can cover them.
- "Two orientations" here means 0 and ±θ with θ near 0.  It says nothing about packings with large f, where tilts are above 20°.

## Checks
`notes/two-orientations-2026-12-16/`: `bands.py`, `tube.py`, `ends.py`, `taper.py` (each under 2 minutes; `tube.py` takes two arguments, see the note).
They test single lemmas on examples, not the theorems.
