"""Is this work worth its CPU?  The batch rate against a maintained baseline (12-19).

Two questions, kept apart:
  - How big was a step?  A label: pk.offer.Offer.kind ('win' above thresholds.WIN_SIDE, 'polish', 'near', 'none').
  - Was the work worth its CPU?  Its yield: summed own score gain (n <= SCORED_NMAX, every step above the float floor
    thresholds.STORE_STEP, gain that arrived by import excluded) over the summed CPU-h of ALL its trials, losers
    included, against the baseline rate M: the score per CPU-h that ordinary work earns now.  The unit is the move or
    batch, never the one trial that landed: a per-trial rate is a label only.

The baseline lives in runs/status/baseline.json (env PK_BASELINE overrides the path), written by a plugin's daily job;
this module only reads it.  Its fields: M, lo, hi (score / CPU-h, with an interval), M_import_free, window_days, t0, t1,
cpu_h, gain, computed_at, method.  No file means "no baseline": nothing here holds a number of its own.  A file older
than STALE_DAYS is returned flagged stale, not dropped.

    from pk.baseline import own_gain, yield_line
    g = own_gain((n, ref_side, side) for ...)    # per n: max(0, ref - min side) / sqrt n above the floor -> Gain
    print(yield_line(g.score, cpu_h, n_trials=k, wins=g.wins, n_moved=g.n))
"""
from __future__ import annotations
import json, math, os, time
from dataclasses import dataclass
from .thresholds import STORE_STEP, WIN_SIDE, SCORED_NMAX

def _g(x):
    return f'{x:g}'.replace('e-0', 'e-')


HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))       # search/packer
PATH = os.environ.get('PK_BASELINE') or os.path.join(HERE, 'runs', 'status', 'baseline.json')
STALE_DAYS = 7.0


def current(path=None, stale_days=STALE_DAYS) -> dict | None:
    """the baseline dict (plus 'stale': bool, 'age_days'), or None when there is no readable baseline file"""
    p = path or PATH
    try:
        with open(p) as f:
            B = json.load(f)
        float(B['M'])
    except (OSError, ValueError, KeyError, TypeError):
        return None
    t = B.get('computed_at_epoch') or os.path.getmtime(p)
    B['age_days'] = (time.time() - float(t)) / 86400
    B['stale'] = B['age_days'] > stale_days
    return B


def _e4(x):
    return f'{x * 1e4:.3f}e-4'


def _date(B):
    return str(B.get('computed_at') or B.get('t1') or '?')[:10]


def compare(gain_score: float, cpu_h: float, base: dict | None | bool = True) -> dict:
    """gain (score) over cpu_h against the baseline -> dict(rate (score / CPU-h or None), ratio (rate / M or None),
    verdict, base).  base: True = current(), None / False = no baseline, or a baseline dict."""
    B = current() if base is True else (base or None)
    rate = gain_score / cpu_h if cpu_h and cpu_h > 0 else None
    out = dict(rate=rate, ratio=None, verdict='', base=B)
    if rate is None:
        out['verdict'] = 'no CPU logged: no rate'
        return out
    if not B:
        out['verdict'] = 'no baseline (runs/status/baseline.json absent)'
        return out
    M, lo, hi = float(B['M']), B.get('lo'), B.get('hi')
    out['ratio'] = rate / M if M > 0 else None
    if gain_score <= 0:
        v = 'no gain: below the baseline'
    elif hi is not None and rate > hi:
        v = 'above the baseline interval: worth its CPU'
    elif lo is not None and rate < lo:
        v = 'below the baseline interval: not worth its CPU at this rate'
    else:
        v = 'inside the baseline interval: ordinary'
    out['verdict'] = v + (f' (baseline STALE: {_date(B)})' if B.get('stale') else '')
    return out


def base_str(B) -> str:
    """'M 0.059e-4 [0.050, 0.070] score / CPU-h (12-16)' or 'no baseline'"""
    if not B:
        return 'no baseline'
    iv = f" [{B['lo'] * 1e4:.3f}, {B['hi'] * 1e4:.3f}]" if B.get('lo') is not None and B.get('hi') is not None else ''
    return f"M {_e4(float(B['M']))}{iv} score / CPU-h ({_date(B)}{', STALE' if B.get('stale') else ''})"


@dataclass
class Gain:
    score: float = 0.0      # summed own gain, score units (side / sqrt n), n <= nmax, steps above the floor
    n: int = 0              # n moved
    wins: int = 0           # n whose step exceeds WIN_SIDE (the step label, secondary)
    side: float = 0.0       # the same gain in side units


def own_gain(rows, floor: float = STORE_STEP, nmax: int | None = SCORED_NMAX, win: float = WIN_SIDE) -> Gain:
    """rows: iterable of (n, ref_side, side) (side None: no feasible output; ref None: skipped).  Per n the gain is
    ref - min side when that exceeds `floor` (the reference is the best before the batch, so trials at one n never add
    up past it), summed over n <= nmax in score units.  Imports are the caller's to leave out (it knows the sources)."""
    lo, ref = {}, {}
    for n, r, s in rows:
        if s is None or r is None or (nmax is not None and n > nmax):
            continue
        n = int(n)
        ref[n] = r if n not in ref else max(ref[n], r)      # one reference per n (the earliest best is the largest)
        lo[n] = s if n not in lo else min(lo[n], s)
    G = Gain()
    for n, s in lo.items():
        d = ref[n] - s
        if d > floor:
            G.score += d / math.sqrt(n); G.side += d; G.n += 1; G.wins += d > win
    return G


def yield_line(gain_score: float, cpu_h: float, n_trials: int | None = None, wins: int | None = None,
               n_moved: int | None = None, base: dict | None | bool = True, label: str = 'yield',
               scope: str = f'n <= {SCORED_NMAX}, steps > {_g(STORE_STEP)} side, imports excluded') -> str:
    """the report's leading line (and, with wins, a secondary step-label line): own gain, CPU-h of all trials, gain per
    CPU-h and its ratio to the baseline.  The same wording in every report."""
    C = compare(gain_score, cpu_h, base)
    at = f' at {n_moved} n' if n_moved is not None else ''
    tr = f' over {n_trials} trials' if n_trials is not None else ''
    rate = f"{C['rate'] * 1e4:.3f}e-4 score / CPU-h" if C['rate'] is not None else 'no rate'
    ratio = f", {C['ratio']:.2f}x {base_str(C['base'])}" if C['ratio'] is not None else ''
    s = (f'{label}: own gain {_e4(gain_score)} score{at} ({scope}) in {cpu_h:.2f} CPU-h{tr} = {rate}{ratio}: '
         f"{C['verdict']}")
    if wins is not None:
        s += f'\n  step labels (size, not worth): {wins} n with a step > {_g(WIN_SIDE)} side'
    return s


def trial_label(gap_side: float, n: int, cpu_s: float, base: dict | None | bool = True) -> str:
    """one trial's own rate, worded as a label (pk.offer prints it): gap_side < 0 = below the previous best"""
    if not cpu_s or cpu_s <= 0 or gap_side >= 0:
        return ''
    r = (-gap_side / math.sqrt(n)) / (cpu_s / 3600)
    B = current() if base is True else (base or None)
    rel = f", {r / float(B['M']):.1f}x baseline" + (' (STALE)' if B.get('stale') else '') if B and float(B['M']) > 0 else ''
    return (f'this trial alone: {r * 1e4:.3g}e-4 score/CPU-h{rel} (a label: a move\'s yield is summed gain / summed '
            f'CPU over all its trials)')
