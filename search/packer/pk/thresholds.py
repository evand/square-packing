"""Named comparison thresholds (11-14): what counts as "new best", "a win worth crediting" and "the same basin".

The code compares sides at many literal tolerances (about 59 sites at 1e-12, 82 at 1e-9, 22 at 1e-10 on 11-14).  New
code and every credit / reporting rule should name one of these instead; old sites move over when they are touched.

Two different questions, kept apart on purpose:
  - Does the store take the row / does a chain keep it?  Any strict improvement (FLOAT_SIDE, STORE_STEP).  Unchanged.
  - Does a new best count as a win (the step label; what existing bandit credit and allocation use)?  A step of more
    than WIN_SIDE below the previous best.  Smaller steps are float-floor or same-basin polish (11-14 review: 46 of one campaign's 92 credited
    bests were below 1e-6 side; 31 % of all own store steps 11-06..13 were below 1e-8 score and held ~0 % of the gain).
Sides are in side units; score = side / sqrt(n).

WIN_SIDE is a step-size label (pk.offer.Offer.kind), not the verdict on worth (12-19).  Whether work was worth its CPU is
its batch rate: summed own score gain (steps above STORE_STEP, n <= SCORED_NMAX, imports excluded) over the summed
CPU-h of all its trials, against the maintained baseline rate; pk/baseline.py reads the baseline and words the line
(`yield_line`, `own_gain`, `compare`).
"""
from __future__ import annotations

FLOAT_SIDE = 1e-12        # float floor: "strictly below" for keep-best and chain bests
STORE_STEP = 1e-9         # a store best step (store, converge, credit.events, step logs)
WIN_SIDE = 1e-6           # the 'win' step label (and existing credit rules): below the previous best by more than this
SAME_BASIN_SIDE = 1e-6    # two rows of one n within this side are treated as one basin (distinctness)
SCORED_NMAX = 1000        # the board's scored range: yield tables that sum score default to n <= SCORED_NMAX


def is_win(s: float, prev: float, eps: float = WIN_SIDE) -> bool:
    """s is a counted new best against prev (side units)"""
    return s < prev - eps


def scored(n: int, nmax: int | None = SCORED_NMAX) -> bool:
    """n is inside the scored range (nmax None = every n)"""
    return nmax is None or n <= nmax
