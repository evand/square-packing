"""pk/grade.py: the overlap measure agrees with Packing.max_pen and pk.fill.packing_pen on random overlapping packings;
trim drops the overlapping square first, then the least loaded; grade never refuses a count mismatch (surplus,
deficit, exact; the side after the cheap relax is feasible and comes with natural_count, added / dropped, place_pen,
ov_at_ref); grade_table puts the side first and the input count last; keep / kept round-trip a build.  One fq relax per
grade call on small n (a few CPU-s in all); no store, no pool.

  python3 pk/tests/test_grade.py
"""
import io, json, math, os, random, sys, tempfile
import numpy as np
D = tempfile.mkdtemp(prefix='pkgrade_')
os.environ['PK_STORE'] = os.path.join(D, 'store.sqlite')
os.environ['PK_EVENTS'] = os.path.join(D, 'events.sqlite')
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from pk import grade as G
from pk.fill import packing_pen
from pk.packing import Packing


def grid(k, s=None):
    s = float(k) if s is None else s
    return s, np.array([(i + 0.5, j + 0.5, 0.0) for i in range(k) for j in range(k)])


def test_overlap():
    rng = np.random.default_rng(1)
    for t in range(20):
        n = int(rng.integers(2, 30)); S = math.sqrt(n) * 1.1
        X = np.c_[rng.uniform(0.3, S - 0.3, (n, 2)), rng.uniform(0, 90, n)]
        o = G.overlap(S, X)
        assert abs(o['max'] - Packing(S, X).max_pen()) < 1e-9, (t, o['max'], Packing(S, X).max_pen())
        assert abs(o['sum'] - packing_pen(S, X)) < 1e-6 * max(1, o['sum']), (t, o['sum'], packing_pen(S, X))
        assert abs(o['per'].sum() - (o['sum'] + (o['sum'] - G.wall_excess(S, X).sum()))) < 1e-6 * max(1, o['sum'])
    S, X = grid(3)
    assert G.overlap(S, X)['max'] == 0.0


def test_trim():
    S, X = grid(3)
    Y = np.r_[X, [[1.0, 1.0, 0.0]]]                     # an overlapping extra square
    Z, dr = G.trim(S, Y, 1, random.Random(0))
    assert dr == [9] and len(Z) == 9, dr
    Z, dr = G.trim(S, X, 1, random.Random(0))           # nothing overlaps: a corner square (3 contacts) goes
    i = dr[0]; assert tuple(X[i, :2]) in {(0.5, 0.5), (0.5, 2.5), (2.5, 0.5), (2.5, 2.5)}, X[i]


def test_grade():
    S, X = grid(3)
    g = G.grade(S, X, 9, S_ref=3.0)                    # exact count, already optimal
    assert g['feasible'] and abs(g['side'] - 3.0) < 1e-6 and g['added'] == g['dropped'] == 0, g
    assert g['natural_count'] == 9 and abs(g['gap_ref']) < 1e-6 and g['ov_at_ref']['max'] < 1e-6
    g = G.grade(S, X[:7], 9, S_ref=3.0, seed=2)        # deficit: placed with overlap, then relaxed
    assert g['added'] == 2 and g['natural_count'] == 7 and g['feasible'] and g['packing'].n == 9, g
    assert g['side'] >= 3.0 - 1e-6 and g['placed'].n == 9 and g['place_pen'] == g['max_overlap']
    Y = np.r_[X, [[1.0, 1.0, 0.0], [2.0, 2.0, 30.0]]]
    g2 = G.grade(None, Y, 9, S_ref=3.0)                # surplus: overlapping squares dropped first
    assert g2['dropped'] == 2 and g2['natural_count'] == 11 and g2['feasible'] and abs(g2['side'] - 3.0) < 1e-6, g2
    g3 = G.grade(S, Packing(4.0, X[:5]), 6, input_count=99)
    assert g3['natural_count'] == 99 and g3['n'] == 6 and g3['packing'].n == 6
    for k in ('side', 'feasible', 'place_pen', 'max_overlap', 'place_ov', 'ov_at_ref', 'natural_count', 'added',
              'dropped', 'cpu', 'packing', 'gap_ref', 'why'):
        assert k in g, k
    buf = io.StringIO()
    txt = G.grade_table([dict(g, label='deficit'), dict(g2, label='surplus'), dict(n=9, side=None, why='x', label='bad')],
                        ref_side=3.0, board={9: 3.0}, out=buf)
    head, first = txt.splitlines()[:2]
    assert head.split()[0] == 'label' and head.rstrip().endswith('input count'), head
    assert head.index('side') < head.index('side-ref') < head.index('side-board') < head.index('max ov') < head.index('input count')
    sides = [float(l.split()[1]) for l in txt.splitlines()[1:3]]
    assert sides == sorted(sides) and txt.splitlines()[-1].startswith('bad'), txt   # sorted by side, ungraded last
    assert '11 (n 9)' in txt
    p = os.path.join(D, 'k', 'builds.jsonl')
    G.keep(dict(g, label='deficit'), p); G.keep(g2, p)
    R = G.kept(p)
    assert len(R) == 2 and R[0]['label'] == 'deficit' and R[0]['natural_count'] == 7 and len(R[0]['squares']) == 7
    assert R[0]['relaxed']['s'] == g['side'] and len(R[0]['relaxed']['squares']) == 9 and 'place_pen' in R[1]


REAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'runs', 'store.sqlite')


def test_store_bests():
    """a feasible input at its own count never grades above its own side (read-only store; skipped without one);
    the same packing with an extra overlapping square at n + 1 still gets a feasible graded side"""
    if not os.path.exists(REAL):
        print('  (no store: skipped)'); return
    from pk.offer import load, RO
    h = RO(REAL)
    try:
        P = {n: load(f'best:{n}', st=h) for n in (52, 120, 303)}
    finally:
        h.close()
    for n, p in P.items():
        g = G.grade(float(p.s), p.sq, n)
        assert g['feasible'] and g['side'] <= float(p.s) + 1e-9, (n, g['side'], p.s, g['path'])
        print(f'  best:{n} {float(p.s):.9f} -> {g["side"]:.9f} ({g["path"]}, cpu {g["cpu"]:.1f}s)')
    p = P[52]
    g = G.grade(float(p.s), np.r_[p.sq, [[p.sq[0, 0] + 0.3, p.sq[0, 1], 20.0]]], 53)
    assert g['feasible'] and g['side'] is not None and g['place_pen'] > 1e-3 and g['path'] == 'relax', g


def test_offcount_logging():
    """12-06: off_facts (cheap facts of a non-feasible output), log_off grading it into the move-log row after the row is
    written (temp store), the switch, and the try report's appended columns"""
    from pk.store import Store
    from pk import lab
    S, X = grid(3)
    assert G.off_facts(Packing(S, X), 9) is None and G.off_facts(None, 9) is None
    f = G.off_facts(Packing(S, X[:8]), 9); assert f['why'] == 'count' and f['count'] == 8, f
    Y = X.copy(); Y[0, 0] += 0.3
    f = G.off_facts(Packing(S, Y), 9); assert f['why'] == 'infeasible' and abs(f['pen'] - 0.3) < 1e-6, f
    st = Store()
    try:
        pid, _ = st.add(Packing(S, X), 'run:test')
        off = Packing(S, X[:8])
        P = dict(seed=1, arm='a1', rep=0, _off=G.off_facts(off, 9))
        st.record(pid, 'x | relax.settle', P, None, 1.0, run='try:tg', s=None)
        st.record(pid, 'relax.settle', dict(seed=1, arm='ctl', rep=0), None, 1.0, run='try:tg', s=3.0)
        os.environ['PK_GRADE_OFFCOUNT'] = '0'
        G.log_off(st.db, pid, 'try:tg', P, off, 9, 1)        # switched off: '_off' stays, no '_graded'
        assert '_graded' not in json.loads(st.db.execute("SELECT params FROM expansion WHERE run='try:tg' AND params LIKE '%_off%'").fetchone()[0])
        del os.environ['PK_GRADE_OFFCOUNT']
        assert G.log_off(st.db, pid, 'try:tg', P, off, 9, 1) >= 0.0
        R = json.loads(st.db.execute("SELECT params FROM expansion WHERE run='try:tg' AND params LIKE '%_off%'").fetchone()[0])
        assert R['_graded']['side'] is not None and abs(R['_graded']['side'] - 3.0) < 1e-6 and R['_graded']['n'] == 9, R
        assert G.log_off(st.db, pid, 'try:tg', dict(seed=2), off, 9) == 0.0   # no '_off': nothing to do
        assert G.annotate_row(st.db, pid, 'try:none', P, {'x': 1}) is False
    finally:
        st.close()
    rep = lab.report('tg')
    head = [l for l in rep.splitlines() if l.startswith('| arm |')][0]
    assert head.rstrip().endswith('| off-count / infeasible | graded at n: min / median gap (score) |'), head
    row = [l for l in rep.splitlines() if l.startswith('| a1 | 9 |')][0]
    assert row.rstrip().endswith('| 1 | +0.000e+00 / +0.000e+00 |'), row
    k, gs = G.off_summary([R, dict(seed=3)], ref=3.0, n=9)
    assert k == 1 and gs == [0.0]


def test_placer_registry():
    calls = []

    @G.placer('test_corner')
    def _pc(S, X, m, rng):
        calls.append(m)
        return np.r_[X, [[0.5, 0.5, 0.0]] * m]
    S, X = grid(2)
    g = G.grade(S, X[:3], 4, place='test_corner')
    assert calls == [1] and g['added'] == 1 and g['feasible'], g


if __name__ == '__main__':
    for f in (test_overlap, test_trim, test_grade, test_offcount_logging, test_store_bests, test_placer_registry):
        f(); print('ok', f.__name__)
    print('all ok')
