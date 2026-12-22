#!/usr/bin/env python3
"""layout.forced_chain / full_lines / Packing.grid_lines: a chain of near-axis squares flags a packing only when it
really forces the side (tilt-aware chord lemma in layout.py).  Synthetic packings only, no fq.
  python3 pk/tests/test_layout_lines.py   (or python -m pytest pk/tests/test_layout_lines.py)"""
import math, os, random, sys, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import numpy as np  # noqa: E402
import layout  # noqa: E402
from pk.packing import Packing  # noqa: E402

K = 10


def pen(sq, s):
    return float(Packing(s, np.asarray(sq, float)).max_pen())


def flagged(sq, s, k):
    """full_lines on a written file (the path the callers use) and Packing.grid_lines agree; return the count."""
    f = os.path.join(tempfile.mkdtemp(prefix='lines_'), 'p.txt')
    with open(f, 'w') as fh:
        fh.write(f'{len(sq)} {s!r}\n' + ''.join(f'{x!r} {y!r} {a % 90!r}\n' for x, y, a in sq))
    a, b = layout.full_lines(f, k), Packing(s, np.asarray(sq, float)).grid_lines(k)
    assert a == b, (a, b)
    return a


def old_chain(sq, c):
    """the pre-fix link rule (advance > 0.5, cross offset < 1 - 1e-9, any tilt < 1 deg): longest chain."""
    ax = sorted([q for q in sq if min(q[2] % 90, 90 - q[2] % 90) < 1.0], key=lambda q: q[c])
    best = [1] * len(ax)
    for j in range(len(ax)):
        for i in range(j):
            if ax[j][c] - ax[i][c] > 0.5 and abs(ax[j][1 - c] - ax[i][1 - c]) < 1 - 1e-9:
                best[j] = max(best[j], best[i] + 1)
    return max(best, default=0)


def staircase(k, deg, lam, x0=0.0, y0=0.0):
    """k parallel squares tilted deg, each in face contact with the last, slid lam along the shared face; lower-left
    of the bounding box at (x0, y0).  Returns (squares, x extent, y extent)."""
    t = math.radians(deg); c, s = math.cos(t), math.sin(t)
    step = (c - s * lam, s + c * lam)
    e = (c + s) / 2
    sq = [(x0 + e + i * step[0], y0 + e + i * step[1], deg % 90) for i in range(k)]
    return sq, (k - 1) * step[0] + 2 * e, (k - 1) * step[1] + 2 * e


def test_exact_row_flagged():
    sq = [(i + 0.5, 0.5, 0.0) for i in range(K)]
    assert pen(sq, K) <= 1e-12
    assert layout.forced_chain(sq, 0) == (K, list(range(K)))
    assert flagged(sq, K, K) == 1


def test_jammed_row_at_tolerance_flagged():
    p = 1e-9                                          # every contact and the wall penetrated by the feasibility tolerance
    sq = [(0.5 - p + i * (1 - p), 0.5, 0.0) for i in range(K)]
    s = K - K * p
    assert pen(sq, s) <= 1.01e-9 and s < K
    assert flagged(sq, s, K) == 1


def test_staggered_chain_flagged():
    sq = [(i + 0.5, 0.5 + 0.4 * i, 0.0) for i in range(K)]     # consecutive cross offset 0.4, total drift 3.6: no line
    s = 0.4 * (K - 1) + 1
    assert pen(sq, K) <= 1e-12
    assert not any(all(abs(q[1] - y) < 0.5 for q in sq) for y in np.linspace(0, s, 2001))
    assert abs(layout.forced_chain(sq, 0)[0] - K) < 1e-12
    assert flagged(sq, K, K) == 1


def test_slightly_turned_chain_flagged():
    """a full row with one square turned 1.05 deg: forces more than k, missed at the old 1 deg limit"""
    t = 1.05
    c, s_ = math.cos(math.radians(t)), math.sin(math.radians(t)); e = (c + s_) / 2
    sq = [(i + 0.5, e, 0.0) for i in range(K - 1)] + [(K - 1 + e, e, t)]
    s = K - 1 + 2 * e
    assert s > K and pen(sq, s) <= 1e-12
    assert flagged(sq, s, K) == 1
    assert layout.grid_locked(sq, K, tilt_max=layout.SCREEN_TILT) == 0
    assert layout.forced_side(sq) <= s + 1e-12


def test_tilted_staircase_not_flagged():
    sq, wx, wy = staircase(K, 0.5, 0.9)               # advance c - 0.9 s = 0.99216 per square, rise 0.9086
    s = max(wx, wy)
    assert s < K - 0.05 and pen(sq, s) <= 1e-12
    assert old_chain(sq, 0) == K                      # the old rule flagged this
    F = layout.forced_chain(sq, 0)[0]
    assert F <= wx + 1e-12 and abs(F - wx) < 1e-9, (F, wx)        # parallel squares: the bound is exact
    assert flagged(sq, s, K) == 0


def test_adjacent_rows_tiny_tilt_not_flagged():
    th = -1e-6                                        # deg; every square, so the row's contacts stay face to face
    o = 0.5 + 1e-8                                    # half extent of a 1e-6 deg square: 0.5 + 8.7e-9
    row = [(i + o, o, th % 90) for i in range(K - 1)]
    top = (row[-1][0] + 0.57, o + 1 - 3e-9, th % 90)   # the next row: advance 0.57, cross offset 1 - 3e-9
    sq = row + [top]
    s = top[0] + o
    assert s < K and pen(sq, s) <= 1e-9
    assert old_chain(sq, 0) == K                      # the old false positive
    F = layout.forced_chain(sq, 0)[0]
    assert abs(F - (K - 1)) < 1e-6, F
    assert flagged(sq, s, K) == 0


def test_transpose():
    sq = [(0.5 + 0.4 * i, i + 0.5, 0.0) for i in range(K)]
    assert abs(layout.forced_chain(sq, 1)[0] - K) < 1e-12 and flagged(sq, K, K) == 1
    sq, wx, wy = staircase(K, 0.5, 0.9)
    T = [(y, x, (90 - a) % 90) for x, y, a in sq]     # mirror in x = y
    assert abs(layout.forced_chain(T, 1)[0] - layout.forced_chain(sq, 0)[0]) < 1e-12


# ---------- property: random valid packings are never forced beyond their side ----------

def rand_columns(rng, m):
    """m columns of m axis squares, side by side, each column shifted up by its own random amount (staggered chains
    along x with cross offsets in (0, 1)): disjoint by construction (column interiors are disjoint in x)."""
    sh = [rng.choice([0.0, rng.uniform(0, 1), rng.uniform(0, 1e-6), 1 - rng.uniform(0, 1e-6)]) for _ in range(m)]
    return [(i + 0.5, j + 0.5 + sh[i], 0.0) for i in range(m) for j in range(m)]


def rand_cells(rng, m):
    """m x m cells of width w; each square tilted <= 1.1 deg (fits its cell) at a random position inside: disjoint."""
    w = 1 + rng.choice([1e-9, 1e-4, 0.02])
    out = []
    for i in range(m):
        for j in range(m):
            deg = rng.uniform(-1.1, 1.1) if rng.random() < 0.8 else 0.0
            t = math.radians(abs(deg)); e = (math.cos(t) + math.sin(t)) / 2
            if 2 * e > w:
                deg, e = 0.0, 0.5
            out.append((i * w + rng.uniform(e, w - e), j * w + rng.uniform(e, w - e), deg % 90))
    return out


def rand_stairs(rng, m):
    """rows of parallel face-contact staircases (random tilt <= 1 deg, slide), stacked with y ranges disjoint."""
    out, y0 = [], 0.0
    for _ in range(m):
        deg = rng.uniform(-1, 1); lam = rng.uniform(-0.95, 0.95) * (rng.random() < 0.7)
        sq, _, _ = staircase(m, deg, lam, 0.0, 0.0)
        e = (math.cos(math.radians(deg)) + math.sin(math.radians(abs(deg)))) / 2
        lo, hi = min(q[1] for q in sq) - e, max(q[1] for q in sq) + e
        out += [(x, y - lo + y0, a) for x, y, a in sq]
        y0 += hi - lo + rng.choice([0.0, 1e-9, 1e-3])
    return out


def test_property_forced_le_side():
    rng = random.Random(1120)
    seen = 0
    for it in range(150):
        m = rng.randint(3, 9)
        sq = (rand_columns, rand_cells, rand_stairs)[it % 3](rng, m)
        if rng.random() < 0.5:
            sq = [(y, x, (90 - a) % 90) for x, y, a in sq]
        P = np.asarray(sq, float)
        t = np.radians(P[:, 2]); e = (np.abs(np.cos(t)) + np.abs(np.sin(t))) / 2
        P[:, 0] -= (P[:, 0] - e).min(); P[:, 1] -= (P[:, 1] - e).min()        # bounding box from (0, 0)
        s = float(max((P[:, 0] + e).max(), (P[:, 1] + e).max()))               # the smallest square box
        sq = [tuple(q) for q in P]
        p = pen(sq, s)
        assert p <= 1e-9, (it, p)                     # the constructions are valid
        for c in (0, 1):
            F, ch = layout.forced_chain(sq, c)
            assert F <= s + 1e-9 * (2 + len(ch) * 1.02), (it, c, F, s)
            seen += F > s - 1e-6                      # tight cases occur
    assert seen >= 20, seen


if __name__ == '__main__':
    for name, fn in list(globals().items()):
        if name.startswith('test_'):
            fn()
    print('ok')
