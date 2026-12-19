"""pk/offer.py on temp stores (no fq, no pool): feasibility and count gates write nothing under every admit mode,
the admit rules at and around the win tolerance, provenance and tags read back, repeats backfill a missing parent,
the move-log row, load by id / best:N / file / .npy, ro() following PK_STORE, and file mode (Sink) + replay matching
direct offers row for row; 'same as parent' writes nothing, log_loss rows, the grid side as the reference at an empty
n, and the best-row rule (pen <= FEAS: a NULL or > FEAS pen row is never best); the per-trial rate label (cpu=) and
pk/baseline.py (no file / a file / a stale file, own_gain's floor and per-n max, yield_line's wording).

  python3 pk/tests/test_offer.py
"""
import json, math, os, sqlite3, subprocess, sys, tempfile
import numpy as np
D = tempfile.mkdtemp(prefix='pkoffer_')
os.environ['PK_STORE'] = os.path.join(D, 'store.sqlite')                  # before pk.store is imported
os.environ['PK_EVENTS'] = os.path.join(D, 'events.sqlite')               # pk.events is imported by pk.offer
os.environ['PK_BASELINE'] = os.path.join(D, 'baseline.json')             # no live baseline in tests
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')
sys.path.insert(0, ROOT)
from pk import offer as O
from pk.packing import Packing
from pk.store import Store

N = 4


def grid(s, dx=0.0):
    """2 x 2 upright unit squares in the corners of side s (feasible for s >= 2); dx moves one square (a distinct
    packing at the same side)"""
    c = (0.5, s - 0.5)
    sq = np.array([(x, y, 0.0) for x in c for y in c]); sq[0, 0] += dx
    return Packing(s, sq)


def rows(path):
    db = sqlite3.connect(path)
    try:
        return db.execute('SELECT count(*) FROM packing').fetchone()[0] + db.execute('SELECT count(*) FROM sighting').fetchone()[0]
    finally:
        db.close()


def fresh(name):
    p = os.path.join(D, name + '.sqlite'); st = Store(p); st.close(); return p


def test_gates():
    path = fresh('gates'); st = Store(path)
    par, _ = st.add(grid(2.5), 'seed'); st.close()
    base = rows(path)
    for admit, kw in (('best', {}), ('parent', {}), ('window', dict(window=1.0)), ('any', {})):
        st = Store(path)
        o = O.offer(grid(1.5), source='run:t', parent=par, admit=admit, store=st, **kw)       # overlapping
        assert not o.written and o.why == 'infeasible' and o.pen > O.FEAS and o.id is None, o
        o = O.offer(grid(2.1), source='run:t', parent=par, admit=admit, n=N + 1, store=st, **kw)   # wrong count
        assert not o.written and o.why == 'count', o
        st.close()
        assert rows(path) == base, admit
    assert O.feasible(grid(2.0)) and not O.feasible(grid(1.99))
    print('gates ok')


def test_best_any_and_provenance():
    path = fresh('best'); st = Store(path)
    par, _ = st.add(grid(2.5), 'seed')
    o = O.offer(grid(2.2), source='run:t1', parent=par, ref='r1', tags=('a', 'b'), move='m.x', params=dict(k=1), cpu=1.5,
                store=st)
    assert o.written and o.created and o.why is None and abs(o.gap_best + 0.3) < 1e-12 and abs(o.gap_parent + 0.3) < 1e-12, o
    r = st.db.execute('SELECT parent, tags, status FROM packing WHERE id=?', (o.id,)).fetchone()
    assert r['parent'] == par and json.loads(r['tags']) == ['a', 'b'] and r['status'] == o.status == 'raw'
    g = st.db.execute('SELECT source, ref FROM sighting WHERE packing=?', (o.id,)).fetchall()
    assert [tuple(x) for x in g] == [('run:t1', 'r1')]
    e = st.db.execute('SELECT packing, mechanism, params, child, cpu_s, run, best_s FROM expansion').fetchall()
    assert len(e) == 1 and tuple(e[0])[:2] == (par, 'm.x') and json.loads(e[0]['params']) == dict(k=1)
    assert e[0]['child'] == o.id and e[0]['cpu_s'] == 1.5 and e[0]['run'] == 't1' and e[0]['best_s'] == 2.2
    n0 = rows(path)
    for q in (grid(2.2, dx=1e-4), grid(2.3)):                       # equal (a distinct packing at the same side), worse
        o = O.offer(q, source='run:t1', store=st)
        assert not o.written and o.why == 'not better' and o.gap_best >= 0, o
    assert rows(path) == n0
    o = O.offer(grid(2.3), source='run:t1', admit='any', store=st)
    assert o.written and o.created and abs(o.gap_best - 0.1) < 1e-12
    st.close()
    o = O.offer(grid(2.0), source='run:t1', admit='any', store=None)   # store=None is PK_STORE's store, not this one
    assert o.written and o.created and O.load(o.id).n == N
    print('best / any / provenance ok')


def test_tolerance():
    s0 = 20.0                                                     # at s = 20, WIN_RTOL * s = 2e-9 > the hash's 1e-9 side step
    path = fresh('tol'); st = Store(path)
    par, _ = st.add(grid(s0), 'seed')
    for adm in ('best', 'parent'):
        for f, ok in ((0.5, False), (1.0, False), (2.0, True)):
            s = s0 * (1 - f * O.WIN_RTOL)
            o = O.offer(grid(s), source='run:t', parent=par, admit=adm, store=st)
            assert o.written == ok and (ok or o.why == 'not better'), (adm, f, o)
            if ok:                                                # undo, so the store best stays s0 for the next case
                st.db.execute('DELETE FROM sighting WHERE packing=?', (o.id,)); st.db.execute('DELETE FROM packing WHERE id=?', (o.id,))
                st.db.execute('DELETE FROM expansion'); st.db.commit()
    o = O.offer(grid(25.0), source='run:t', parent=par, admit='parent', store=st)
    assert not o.written and abs(o.gap_parent - 5.0) < 1e-12
    w = 1e-3; lim = s0 + w * math.sqrt(N)                         # window: s < best + window * sqrt(n), the event loop's unit
    for s, ok in ((lim + 1e-6, False), (lim - 1e-6, True), (s0 + 1e-6, True)):
        o = O.offer(grid(s), source='run:t', admit='window', window=w, store=st)
        assert o.written == ok, (s, o)
    for bad in (dict(admit='parent'), dict(admit='window'), dict(admit='nope')):
        try:
            O.offer(grid(19.0), source='run:t', store=st, **bad); raise AssertionError(bad)
        except ValueError:
            pass
    st.close()
    print('tolerance ok')


def test_repeat_backfill():
    path = fresh('rep'); st = Store(path)
    par, _ = st.add(grid(2.5), 'seed')
    pid, _ = st.add(grid(2.2), 'other')                             # stored before, without a parent
    o = O.offer(grid(2.2), source='run:t', parent=par, admit='any', tags=('x',), store=st)
    assert o.written and o.created is False and o.id == pid
    r = st.db.execute('SELECT parent, tags FROM packing WHERE id=?', (pid,)).fetchone()
    assert r['parent'] == par and json.loads(r['tags']) == ['x']
    par2, _ = st.add(grid(2.4), 'seed')                             # an existing link is never overwritten
    O.offer(grid(2.2), source='run:t', parent=par2, admit='any', store=st)
    assert st.db.execute('SELECT parent FROM packing WHERE id=?', (pid,)).fetchone()[0] == par
    try:
        O.offer(grid(2.1), source='run:t', parent=10 ** 9, store=st); raise AssertionError('unknown parent')
    except ValueError:
        pass
    from pk.ident import SCHEMA                                     # a parent removed by dedupe: its representative
    old, _ = st.add(grid(2.45), 'seed'); h = st.db.execute('SELECT hash FROM packing WHERE id=?', (old,)).fetchone()[0]
    st.db.executescript(SCHEMA)
    st.db.execute("INSERT INTO dedup VALUES (?,?,?,?,?,'t',NULL,'')", (old, h, N, 2.45, par))
    st.db.execute('DELETE FROM packing WHERE id=?', (old,)); st.db.commit()
    o = O.offer(grid(2.1), source='run:t', parent=old, move='m.d', store=st)
    assert o.written and st.db.execute('SELECT parent FROM packing WHERE id=?', (o.id,)).fetchone()[0] == par
    assert st.db.execute('SELECT packing FROM expansion WHERE child=?', (o.id,)).fetchone()[0] == par
    st.close()
    print('repeat / backfill ok')


def test_load_and_ro():
    st = Store()                                                   # PK_STORE's store
    a, _ = st.add(grid(2.05), 'seed'); b, _ = st.add(grid(1.8), 'bad')   # b infeasible: never best
    st.close()
    db = sqlite3.connect(os.environ['PK_STORE'])
    want = db.execute("SELECT id FROM packing WHERE n=4 AND status!='infeasible' AND pen<=1e-9 ORDER BY s LIMIT 1").fetchone()[0]
    db.close()
    best = O.load('best:4')
    assert best.meta['id'] == want and best.s <= 2.05 and best.meta['id'] != b
    assert O.load(a).meta['id'] == a and O.load(str(a)).meta['id'] == a and O.load(f'id:{a}').meta['id'] == a
    p = O.load(a); f = os.path.join(D, 'p.txt'); p.write(f)
    q = O.load(f); assert q.n == N and abs(q.s - p.s) < 1e-12 and np.allclose(q.sq, p.sq)
    np.save(os.path.join(D, 'p.npy'), p.sq)
    q = O.load(os.path.join(D, 'p.npy')); assert abs(q.s - p.s) < 1e-12 and np.allclose(q.sq, p.sq)
    try:
        O.load('best:7'); raise AssertionError('best:7')
    except KeyError:
        pass
    h = O.ro()
    assert os.path.samefile(h.db.execute('PRAGMA database_list').fetchone()[2], os.environ['PK_STORE'])
    try:
        h.db.execute("UPDATE packing SET tags='[]'"); raise AssertionError('ro wrote')
    except sqlite3.OperationalError:
        pass
    h.close()
    other = fresh('other')                                         # a new process with another PK_STORE follows it
    code = 'import sys; sys.path.insert(0, sys.argv[1]); from pk.offer import ro; print(ro().db.execute("PRAGMA database_list").fetchone()[2])'
    out = subprocess.run([sys.executable, '-c', code, ROOT], env=dict(os.environ, PK_STORE=other), capture_output=True,
                         text=True, check=True).stdout.strip()
    assert os.path.samefile(out, other), out
    print('load / ro ok')


def dump(path):
    db = sqlite3.connect(path)
    try:
        P = db.execute('SELECT hash, n, s, parent, tags, status FROM packing ORDER BY hash').fetchall()
        G = db.execute('SELECT p.hash, g.source, g.ref FROM sighting g JOIN packing p ON p.id = g.packing ORDER BY 1, 2, 3').fetchall()
        E = db.execute('SELECT mechanism, params, cpu_s, run, best_s, child IS NOT NULL FROM expansion ORDER BY id').fetchall()
        return P, G, E
    finally:
        db.close()


def test_sink_replay():
    seq = [(grid(2.3), {}), (grid(2.2), dict(move='m.y', cpu=0.5)), (grid(2.25), {}), (grid(1.5), {}),
           (grid(2.21), dict(admit='window', window=0.01)), (grid(2.1, dx=0.01), dict(admit='parent')),
           (grid(2.4), dict(admit='any', tags=('t',)))]
    A, B = fresh('direct'), fresh('sinked')
    for path in (A, B):
        st = Store(path); st.add(grid(2.5), 'seed'); st.close()
    par = 1
    st = Store(A)
    direct = [O.offer(q, source='run:s', parent=par, ref='rf', store=st, **kw) for q, kw in seq]
    st.close()
    before = dump(B)
    k = O.Sink(os.path.join(D, 'sinkdir'), path=B)
    sunk = [O.offer(q, source='run:s', parent=par, ref='rf', store=k, **kw) for q, kw in seq]
    k.close()
    assert dump(B) == before                                         # nothing written to the store
    assert [o.written for o in sunk] == [o.written for o in direct] and all(o.id is None for o in sunk)
    st = Store(B)
    rep = O.replay(os.path.join(D, 'sinkdir'), store=st)
    assert O.replay(os.path.join(D, 'sinkdir'), store=st) == []     # a second replay: nothing left
    st.close()
    assert len(rep) == sum(o.written for o in direct) and all(o.written for o in rep)
    assert dump(A) == dump(B), (dump(A), dump(B))
    print('sink / replay ok')


def exp_rows(st):
    return [tuple(r) for r in st.db.execute('SELECT packing, mechanism, child, best_s, run FROM expansion ORDER BY id')]


def test_same_as_parent_and_losses():
    path = fresh('same'); st = Store(path)
    par, _ = st.add(grid(2.5), 'seed'); base = rows(path)
    q = grid(2.5 - 4e-10)                                         # below the parent by > WIN_RTOL, same canonical hash
    assert O.below(q.s, 2.5) and q.canon_hash() == st.get(par).canon_hash()
    o = O.offer(q, source='run:t', parent=par, move='m.z', store=st)
    assert not o.written and o.why == 'same as parent' and o.id is None, o
    assert rows(path) == base and exp_rows(st) == []
    o = O.offer(q, source='run:t', parent=par, admit='any', store=st)          # 'any' too: the parent's own row
    assert o.why == 'same as parent' and rows(path) == base
    o = O.offer(q, source='run:t', admit='any', store=st)                      # no parent: an ordinary repeat
    assert o.written and o.created is False and o.id == par
    base = rows(path)
    for p, kw in ((grid(2.6), {}), (grid(1.5), {}), (grid(2.2), dict(n=N + 1))):  # not better, infeasible, count:
        o = O.offer(p, source='run:t', parent=par, move='m.z', store=st, **kw)    # default: no row
        assert not o.written
    assert exp_rows(st) == [] and rows(path) == base
    want = []
    for p, kw, why, bs in ((grid(2.6), {}, 'not better', 2.6), (q, {}, 'same as parent', q.s),
                           (grid(1.5), {}, 'infeasible', None), (grid(2.2), dict(n=N + 1), 'count', None)):
        o = O.offer(p, source='run:t', parent=par, move='m.z', log_loss=True, params=dict(k=2), cpu=0.25, store=st, **kw)
        assert not o.written and o.why == why and o.id is None, o
        want.append((par, 'm.z', None, bs, 't'))
    assert exp_rows(st) == want and rows(path) == base            # one move-log row each, no child, no packing row
    O.offer(grid(2.6), source='run:t', parent=par, log_loss=True, store=st)   # no move: nothing to log
    assert len(exp_rows(st)) == len(want)
    o = O.offer(grid(2.2), source='run:t', parent=par, move='m.z', log_loss=True, store=st)   # a win: the usual row
    assert o.written and exp_rows(st)[-1][2] == o.id
    st.close()
    A, B = fresh('lossA'), fresh('lossB')                          # file mode keeps the losses for replay
    for path in (A, B):
        st = Store(path); st.add(grid(2.5), 'seed'); st.close()
    seq = [(grid(2.6), {}), (grid(1.5), {}), (grid(2.2), dict(n=N + 1)), (q, {}), (grid(2.2), {})]
    st = Store(A)
    for p, kw in seq:
        O.offer(p, source='run:t', parent=1, move='m.z', log_loss=True, store=st, **kw)
    st.close()
    k = O.Sink(os.path.join(D, 'losssink'), path=B)
    sunk = [O.offer(p, source='run:t', parent=1, move='m.z', log_loss=True, store=k, **kw) for p, kw in seq]
    k.close()
    assert [o.written for o in sunk] == [False] * 4 + [True]
    st = Store(B); O.replay(os.path.join(D, 'losssink'), store=st); st.close()
    assert dump(A) == dump(B), (dump(A), dump(B))
    print('same as parent / log_loss ok')


def test_grid_reference_and_best_rule():
    path = fresh('grid'); st = Store(path)                         # nothing at n = 4: the reference is kgrid(4) = 2
    o = O.offer(grid(2.0), source='run:t', store=st)
    assert not o.written and o.why == 'not better' and o.gap_best == 0.0, o
    o = O.offer(grid(2.3), source='run:t', admit='window', window=0.1, store=st)   # 2.3 > 2 + 0.1 * 2
    assert not o.written and o.why == 'not better'
    o = O.offer(grid(2.1), source='run:t', admit='window', window=0.1, store=st)
    assert o.written and abs(o.gap_best - 0.1) < 1e-12
    o = O.offer(grid(2.05), source='run:t', store=st)            # now a row at n: it is the reference
    assert o.written and abs(o.gap_best + 0.05) < 1e-12
    bad, _ = st.add(grid(2.01), 'x', pre=dict(pen=2e-9), tol=1e-8)   # pen > FEAS but status raw
    nul, _ = st.add(grid(2.02), 'x', check=False)                 # pen NULL (unchecked)
    assert [st.db.execute('SELECT status FROM packing WHERE id=?', (i,)).fetchone()[0] for i in (bad, nul)] == ['raw'] * 2
    assert st.best(4).meta['id'] == bad                           # Store.best (status only) would take it
    assert O.load('best:4', st=st).meta['id'] == o.id             # load and offer: the feasible 2.05
    o2 = O.offer(grid(2.03), source='run:t', store=st)
    assert o2.written and abs(o2.gap_best + 0.02) < 1e-12, o2
    st.close()
    print('grid reference / best rule ok')


def test_rate_and_baseline():
    from pk import baseline as BL
    path = fresh('rate'); st = Store(path)
    st.add(grid(2.5), 'seed')
    o = O.offer(grid(2.4), source='run:t', store=st)                           # no cpu: no rate, nothing appended
    assert o.written and o.rate is None and 'trial' not in str(o), o
    o = O.offer(grid(2.3), source='run:t', store=st, cpu=36.0)                 # 0.1 side / sqrt 4 in 0.01 CPU-h = 5 score / CPU-h
    assert abs(o.rate - 5.0) < 1e-9 and o.kind == 'win', o
    assert 'this trial alone: 5e+04e-4 score/CPU-h' in str(o) and 'baseline' not in str(o).split('alone:')[1].split('(')[0], str(o)
    assert 'a label' in str(o)
    o = O.offer(grid(2.31), source='run:t', admit='window', window=0.1, store=st, cpu=36.0)   # above the best: no rate
    assert o.written and o.kind == 'near' and o.rate is None
    assert BL.current() is None                                                 # no file: no baseline, no number
    C = BL.compare(1e-4, 2.0)
    assert C['ratio'] is None and C['verdict'].startswith('no baseline') and abs(C['rate'] - 5e-5) < 1e-15
    json.dump(dict(M=5e-6, lo=4e-6, hi=6e-6, computed_at='2026-12-19T05:20:00'), open(os.environ['PK_BASELINE'], 'w'))
    B = BL.current()
    assert B and not B['stale']
    assert BL.compare(1e-4, 2.0)['verdict'].startswith('above') and abs(BL.compare(1e-4, 2.0)['ratio'] - 10) < 1e-9
    assert BL.compare(1e-5, 2.0)['verdict'].startswith('inside') and BL.compare(1e-6, 2.0)['verdict'].startswith('below')
    assert BL.compare(0.0, 2.0)['verdict'].startswith('no gain') and BL.compare(1e-4, 0)['rate'] is None
    o = O.offer(grid(2.2), source='run:t', store=st, cpu=36.0)
    assert '1000000.0x baseline' in str(o), str(o)
    old = os.path.getmtime(os.environ['PK_BASELINE']) - 8 * 86400
    os.utime(os.environ['PK_BASELINE'], (old, old))
    assert BL.current()['stale'] and 'STALE' in BL.compare(1e-4, 2.0)['verdict']
    G = BL.own_gain([(4, 2.0, 1.9), (4, 2.0, 1.8), (4, 2.0, None), (9, 3.0, 3.0 - 5e-10), (9, 3.0, 3.1),
                     (16, 4.0, 4.0 - 5e-7), (1001, 40.0, 30.0)])
    assert G.n == 2 and G.wins == 1 and abs(G.score - (0.2 / 2 + 5e-7 / 4)) < 1e-12, G   # per n the max; floor; n <= 1000
    L = BL.yield_line(G.score, 2.0, n_trials=7, wins=G.wins, n_moved=G.n)
    assert L.startswith('yield: own gain 1000.001e-4 score at 2 n') and 'over 7 trials' in L and 'step labels' in L.split('\n')[1], L
    os.remove(os.environ['PK_BASELINE'])
    st.close()
    print('rate / baseline ok')


if __name__ == '__main__':
    test_gates()
    test_best_any_and_provenance()
    test_tolerance()
    test_repeat_backfill()
    test_load_and_ro()
    test_sink_replay()
    test_same_as_parent_and_losses()
    test_grid_reference_and_best_rule()
    test_rate_and_baseline()
    print('all ok')
