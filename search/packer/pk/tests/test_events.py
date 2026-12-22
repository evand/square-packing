"""pk/events.py without search: the grid-only target rule, options (relax first, once-moves, window, eligibility),
claim balance across conditions, record (tries / wins, new parents, condition bests, gain), lease expiry.

  python3 pk/tests/test_events.py
"""
import math, os, random, sqlite3, sys, tempfile, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from pk import events as E

GRID = lambda n: float(E.kgrid(n))


def test_eligible():
    # row 17: sub-17 known down to c = 16 (n = 273); row 16 has c = 15 (n = 241); row 18 down to c = 16 (308)
    side = {n: GRID(n) - 0.01 for n in range(226, 274)}          # rows 16 / 17: every n with c >= 16 (row 17) sub-grid
    side.update({n: GRID(n) - 0.01 for n in range(290, 309)})    # row 18: c >= 16
    side[241] = 15.99                                            # row 16, c = 15
    assert E.eligible(273, side)                                 # sub-grid
    assert E.eligible(274, side)                                 # first grid-only of row 17, row 16 has c = 15
    assert not E.eligible(275, side)                             # deeper
    assert not E.eligible(309, side)                             # first grid-only of row 18, but row 17 lacks c = 15
    side[274] = 16.999
    assert E.eligible(309, side) and E.eligible(275, side)       # 274 fell: next in row 17 and the one below open
    del side[242]
    assert not E.eligible(275, side)                             # row 16 lacks c = 14 (n = 256 - 14 = 242)
    print('eligible ok')


def campaign_file(d):
    p = os.path.join(d, 'tcamp.yaml')
    open(p, 'w').write("""goal: tcamp
budget_cpu_h: 1
predictions: [test]
events:
  ns: [100, 101]
  moves:
    relax: {chain: 'relax.round.05c.p5', once: true, relax: true}
    walk: {chain: 'perturb.kick | relax.round.05c.p5'}
    add: {chain: 'grow.add | relax.round.05c.p5', dn: 1}
  policies: [rule, uniform]
  window: 1.0e-3
  unit_cpu: 10
""")
    return p


def seed_db(db, path):
    cfg = E.load(path)
    t = time.time()
    db.execute("INSERT INTO campaign VALUES ('tcamp', ?, 1, 10, 'active', ?, ?)", (path, t, t))
    for cond in cfg['policies']:
        for pid, n, s, rel in [(1, 100, 9.95, 1), (2, 100, 9.95 + 0.5e-3 * 10, 0), (3, 100, 9.95 + 2e-3 * 10, 1), (4, 101, 10.6, 1)]:
            db.execute('INSERT INTO parent VALUES (?,?,?,?,?,?,?,?,?,NULL)', ('tcamp', cond, pid, n, s, 'V', t - 3600, 0, rel))
        for n, s in [(100, 9.95), (101, 10.6)]:
            db.execute('INSERT INTO nbest VALUES (?,?,?,?,?,?)', ('tcamp', cond, n, s, s, t - 7200))
    for n in E.row_ns([100, 101]):
        db.execute('INSERT INTO known VALUES (?,?,?)', ('tcamp', n, GRID(n) - 0.05 if n <= 101 else GRID(n)))
    return cfg


def test_options_claim_record():
    d = tempfile.mkdtemp()
    db = E.connect(os.path.join(d, 'ev.sqlite'))
    cfg = seed_db(db, campaign_file(d))
    O = E.options(db, cfg, 'rule', time.time())
    have = {(o['pid'], o['move']) for o in O}
    assert (2, 'relax') in have and (2, 'walk') not in have      # unrelaxed: relax only
    assert (1, 'walk') in have and (1, 'relax') not in have      # relaxed: everything but relax
    assert (1, 'add') in have                                     # 100 -> 101 (target in ns, sub-grid)
    assert not any(o['pid'] == 3 for o in O)                      # outside the window
    assert all(abs(o['n_age_h'] - 2.0) < 0.01 for o in O)          # the best at n arrived 2 h ago
    assert (4, 'add') not in have                                 # 102 is not a target
    rng = random.Random(1)
    u1 = E.claim(db, 1, rng); u2 = E.claim(db, 1, rng)
    assert {u1['cond'], u2['cond']} == {'rule', 'uniform'}       # equal CPU: the second claim goes to the other one
    # record a unit with one win and a child at n 100 below the condition's best
    u = u1
    E.record(db, u, dict(status='done', apps=[dict(s=9.949, cpu=1.0, win=1), dict(s=None, cpu=1.0, win=0)],
                         children=[(99, u['n'], 9.949, 'V')]), 2.0, 2.0)
    t, w = db.execute('SELECT tries, wins FROM ptry WHERE campaign=? AND cond=? AND pid=? AND move=?',
                      ('tcamp', u['cond'], u['pid'], u['move'])).fetchone()
    assert (t, w) == (2, 1), (t, w)
    assert db.execute('SELECT fresh FROM parent WHERE campaign=? AND cond=? AND pid=99', ('tcamp', u['cond'])).fetchone()[0] == 1
    g = db.execute('SELECT gain FROM unit WHERE id=?', (u['id'],)).fetchone()[0]
    if u['n'] == 100:
        assert abs(g - 0.001 / 10) < 1e-12, g
    # the other condition never sees the child
    other = 'uniform' if u['cond'] == 'rule' else 'rule'
    assert not db.execute('SELECT 1 FROM parent WHERE campaign=? AND cond=? AND pid=99', ('tcamp', other)).fetchone()
    # once-move: after a relax claim + record, the parent is relaxed and offers no relax
    db.execute("UPDATE parent SET relaxed=1 WHERE pid=2")
    assert not any(o['pid'] == 2 and o['move'] == 'relax' for o in E.options(db, cfg, 'rule', time.time()))
    # lease expiry
    E.expire(db, time.time() + 1e6)
    assert db.execute("SELECT status FROM unit WHERE id=?", (u2['id'],)).fetchone()[0] == 'lost'
    print('options / claim / record ok')


def test_dn_and_sources():
    from pk import stages as S
    if 'gen.testsrc' not in S.STAGES:
        @S.stage('gen.testsrc', 'gen')
        def _g(st, rng, ctx):
            raise RuntimeError('not run here')
        _g.version = lambda ctx=None: 'v1'
        _g.variants = 2
    d = tempfile.mkdtemp(); p = os.path.join(d, 'tsrc.yaml')
    open(p, 'w').write("""goal: tsrc
budget_cpu_h: 1
predictions: [test]
events:
  ns: [119]
  moves:
    lstep: {chain: 'relax.round.05c.p5', dn: '2*k-1'}
    src: {chain: 'gen.testsrc | relax.round.05c.p5', source: true}
  policies: [rule]
""")
    cfg = E.load(p)
    assert E.target(cfg, 'lstep', 100) == 119 and E.target(cfg, 'lstep', 101) == 122   # k = 10, 11
    assert E.parent_ns(cfg) == [100]
    try:
        E._dn_fn('__import__("os")'); assert False
    except ValueError:
        pass
    db = E.connect(os.path.join(d, 'ev.sqlite'))
    t = time.time()
    db.execute("INSERT INTO campaign VALUES ('tsrc', ?, 1, 10, 'active', ?, ?)", (p, t, t))
    for n in E.row_ns([119]):
        db.execute('INSERT INTO known VALUES (?,?,?)', ('tsrc', n, GRID(n) - 0.01))
    rng = random.Random(0)
    a, b = E.claim(db, 1, rng), E.claim(db, 1, rng)
    assert a['cond'] == b['cond'] == E.SOURCE and {a['variant'], b['variant']} == {0, 1}
    c = E.claim(db, 1, rng)
    assert c is None or c['cond'] != E.SOURCE                     # both variants built at this version
    print('dn / sources ok')


def test_source_win():
    """11-14: a shared source build below the campaign best at n is a win (run_unit's rule) and its unit row records the
    step as gain; a build above the best is no win; no condition's own score changes (the cond is SOURCE)"""
    from pk import stages as S, store as ST, families as F
    from pk.packing import Packing
    d = tempfile.mkdtemp(); p = os.path.join(d, 'tsw.yaml')
    open(p, 'w').write("""goal: tsw
budget_cpu_h: 1
predictions: [test]
events:
  ns: [8]
  moves:
    src: {chain: 'gen.testsrc | relax.round.05c.p5', source: true}
  policies: [rule, uniform]
  window: 1.0
""")
    if 'gen.testsrc' not in S.STAGES:
        @S.stage('gen.testsrc', 'gen')
        def _g(st, rng, ctx):
            raise RuntimeError('not run here')
        _g.version = lambda ctx=None: 'v1'
        _g.variants = 2
    cfg = E.load(p)
    old = E.DB, S.run_chain, ST.Store, F.fill, E.kgrid
    E.kgrid = lambda n: 4                                         # room below the grid side for a toy packing
    E.DB = os.path.join(d, 'ev.sqlite')
    db = E.connect()
    t = time.time()
    for c, s in (('rule', 3.02), ('uniform', 3.01)):              # campaign best at 8 = 3.01 (min over conditions)
        db.execute('INSERT INTO nbest VALUES (?,?,?,?,?,?)', ('tsw', c, 8, s, s, t))
    # a feasible 8-square packing at side 3 (2 rows of 3 + 2), drawn at the side the test needs
    sq = np.array([[0.5 + i, 0.5 + j, 0.0] for j in range(3) for i in range(3)][:8], float)

    class FakeStore:
        k = 100
        def add(self, P, src, status='raw', parent=None):
            FakeStore.k += 1; return FakeStore.k, True
        def close(self):
            pass
    try:
        ST.Store = FakeStore
        F.fill = lambda rows, n, path=None: {r[0]: 'V' for r in rows}
        for side, want_win in ((3.0, 1), (3.05, 0)):
            S.run_chain = lambda chain, ctx, seed, _s=side: (S.State(Packing(_s, sq.copy())), [dict(stage='gen.testsrc', info={'_arm': 'a', '_p': 0.5, 'big': [1, 2]})])
            u = dict(id=1, campaign='tsw', cond=E.SOURCE, pid=None, n=8, n0=8, move='src', seed=1, kind='build', cfg=cfg,
                     version='v', variant=0)
            db.execute("INSERT OR REPLACE INTO unit(id, campaign, cond, n, move, status) VALUES (1, 'tsw', ?, 8, 'src', 'running')", (E.SOURCE,))
            res = E.run_source(u)
            assert res['apps'][0]['win'] == want_win, (side, res['apps'])
            assert ('step' in res['info']) == bool(want_win)
            assert res['info']['_arm'] == 'a' and res['info']['_p'] == 0.5 and 'big' not in res['info']   # '_' draws kept
            g = E.record(db, u, res, 1.0, 1.0)
            w, ug = db.execute('SELECT wins, gain FROM unit WHERE id=1').fetchone()
            assert w == want_win, w
            if want_win:
                assert abs(ug - 0.01 / math.sqrt(8)) < 1e-12 and abs(res['info']['step'] - 0.01) < 1e-12, (ug, res['info'])
                assert db.execute("SELECT s FROM nbest WHERE campaign='tsw' AND cond='rule' AND n=8").fetchone()[0] == 3.0
            else:
                assert ug == 0.0
        # the per-condition gain column is unchanged: no unit of a condition gained
        assert db.execute("SELECT COUNT(*) FROM unit WHERE cond IN ('rule', 'uniform')").fetchone()[0] == 0
        # 12-20: a failed build keeps its reason (an exception, or a stage's 'failed')
        u = dict(id=2, campaign='tsw', cond=E.SOURCE, pid=None, n=8, n0=8, move='src', seed=1, kind='build', cfg=cfg,
                 version='v', variant=0)
        def boom(chain, ctx, seed):
            raise KeyError('donor gone')
        S.run_chain = boom
        res = E.run_source(u)
        assert res['apps'][0]['s'] is None and "KeyError('donor gone')" in res['info']['failed'], res
        S.run_chain = lambda chain, ctx, seed: (S.State(Packing(3.0, sq.copy())), [dict(stage='gen.testsrc', info={'failed': 'pen'})])
        res = E.run_source(u)
        assert res['apps'][0]['s'] is None and res['info']['failed'] == 'gen.testsrc: pen', res
    finally:
        E.DB, S.run_chain, ST.Store, F.fill, E.kgrid = old
    print('source win ok')


def test_open_space_and_chosen_params():
    sp = E.open_space("relax.round(r0=('log', 0.02, 0.3), steps=6)")
    assert sp == {'relax.round': {'r0': ('log', 0.02, 0.3)}}, sp          # fixed values and scalar defaults are not open
    assert E.open_space('grow.add | relax.round') == {'grow.add': {'f': ('uni', 1.0, 1.04), 'K': ('choice', [4, 16, 64])}}
    d = tempfile.mkdtemp()
    db = E.connect(os.path.join(d, 'ev.sqlite'))
    cfg = seed_db(db, campaign_file(d))
    db.execute("UPDATE parent SET relaxed=1")
    E.SCORERS['picker'] = lambda opts, ctx, rng: ([1.0] * len(opts), [{'grow.add': {'K': 64}}] * len(opts))
    cfg['policies'][:] = ['picker']                               # the cached config: one condition using it
    db.execute("INSERT INTO nbest SELECT campaign, 'picker', n, s0, s, t FROM nbest WHERE cond='rule'")
    db.execute("INSERT INTO parent SELECT campaign, 'picker', pid, n, s, fam, t_in, fresh, relaxed, unit FROM parent WHERE cond='rule'")
    u = E.claim(db, 1, random.Random(0))
    assert u['params'] == {'grow.add': {'K': 64}}, u['params']
    cfg['policies'][:] = ['rule', 'uniform']
    print('open space / chosen params ok')


def test_batch_queue():
    """batch claims: one fill queues several distinct parents; pops need no rescoring; a once-move tried meanwhile is
    skipped; a new condition best at n drops that n's queued entries"""
    d = tempfile.mkdtemp()
    db = E.connect(os.path.join(d, 'ev.sqlite'))
    cfg = seed_db(db, campaign_file(d))
    db.execute("UPDATE parent SET relaxed=1")
    for pid, n, s in [(5, 100, 9.951), (6, 100, 9.952), (7, 100, 9.953)] + [(p, 101, 10.6 + 1e-4 * p) for p in range(20, 40)]:
        for cond in cfg['policies']:
            db.execute('INSERT INTO parent VALUES (?,?,?,?,?,?,?,?,?,NULL)', ('tcamp', cond, pid, n, s, 'V', time.time(), 0, 1))
    calls = []
    def counting(opts, ctx, rng):
        calls.append(ctx['draws'])
        return np.array([[1.0 + 0.01 * o['pid'] + 0.001 * k for k in range(ctx['draws'])] for o in opts])
    E.SCORERS['counting'] = counting
    cfg['policies'][:] = ['counting']; cfg['batch'] = 16; cfg['draws'] = 3; cfg['batch_per_n'] = 16; cfg['window'] = 1.0
    db.execute("INSERT INTO nbest SELECT campaign, 'counting', n, s0, s, t FROM nbest WHERE cond='rule'")
    db.execute("INSERT INTO parent SELECT campaign, 'counting', pid, n, s, fam, t_in, fresh, relaxed, unit FROM parent WHERE cond='rule'")
    rng = random.Random(0)
    u1 = E.claim(db, 1, rng)
    assert calls == [3], calls                                    # one scorer call, all draws at once
    q = db.execute("SELECT pid FROM queue WHERE campaign='tcamp' AND cond='counting'").fetchall()
    pids = [u1['pid']] + [r[0] for r in q]
    assert len(pids) == len(set(pids)) == 16, pids                # one entry per parent
    u2 = E.claim(db, 1, rng)
    assert u2['pid'] != u1['pid'] and len(calls) == 1             # popped, not rescored
    E.record(db, u2, dict(status='done', apps=[dict(s=9.9, cpu=1.0, win=1)], children=[(98, 100, 9.9, 'V')]), 1.0, 1.0)
    assert not db.execute("SELECT 1 FROM queue WHERE cond='counting' AND (n0=100 OR n=100)").fetchone()   # dropped
    cfg['batch_gap'] = 1e6
    E.claim(db, 1, rng); assert len(calls) == 1                   # new best, but within batch_gap of the last fill
    cfg['batch_gap'] = 0.0
    E.claim(db, 1, rng); assert len(calls) == 2, calls            # new best since the last fill -> refilled
    E.claim(db, 1, rng); assert len(calls) == 2, calls            # flag cleared: no second refill
    u = E.claim(db, 1, rng)
    E.record(db, u, dict(status='done', apps=[dict(s=9.8, cpu=1.0, win=1)], children=[(97, 100, 9.8, 'V')]), 1.0, 1.0)
    E.record(db, u, dict(status='done', apps=[dict(s=9.7, cpu=1.0, win=1)], children=[(96, 100, 9.7, 'V')]), 1.0, 1.0)
    E.claim(db, 1, rng); E.claim(db, 1, rng)
    assert len(calls) == 3, calls                                 # two bests in a row: one refill (coalesced)
    cfg['policies'][:] = ['rule', 'uniform']; cfg['batch'] = 64; cfg['draws'] = 8; cfg['batch_gap'] = 10.0
    cfg['batch_per_n'] = 8; cfg['window'] = 1.0e-3
    print('batch queue ok')


def test_tilted():
    """tilted: every queued entry carries its propensity; _fill's selection rules reproduced (queue order = _k); the
    first entry's denominator is the whole sum; inherited same-kind claims lower w"""
    import json
    d = tempfile.mkdtemp()
    db = E.connect(os.path.join(d, 'ev.sqlite'))
    cfg = seed_db(db, campaign_file(d))
    db.execute("UPDATE parent SET relaxed=1")
    for pid, n, s in [(p, 100, 9.95 + 1e-5 * p) for p in range(10, 30)]:
        db.execute('INSERT INTO parent VALUES (?,?,?,?,?,?,?,?,?,NULL)', ('tcamp', 'tilted', pid, n, s, 'V', time.time(), 0, 1))
    db.execute("INSERT INTO nbest SELECT campaign, 'tilted', n, s0, s, t FROM nbest WHERE cond='rule'")
    # parent 11 was made by a unit on parent 10, which had 3 'walk' claims: A_same(11, walk) = 0.5 * 3
    for k in range(3):
        db.execute("INSERT INTO unit(campaign, cond, pid, n0, n, move, status) VALUES ('old', 'x', 10, 100, 100, 'walk', 'done')")
    db.execute("UPDATE parent SET unit=1 WHERE pid=11")
    cfg['policies'][:] = ['tilted']; cfg['draws'] = 1; cfg['batch'] = 6; cfg['batch_per_n'] = 8; cfg['window'] = 1.0
    A = E._same_kind(db, cfg, [10, 11, 12])
    assert A[10] == {'walk': 3.0} and A[11] == {'walk': 1.5} and A[12] == {}, A
    u0 = E.claim(db, 1, random.Random(3))
    q = [json.loads(r[0]) for r in db.execute("SELECT params FROM queue WHERE cond='tilted' ORDER BY id")]
    P = [u0['params']] + q
    assert [x['_k'] for x in P] == list(range(len(P))) and len(P) == 6, [x['_k'] for x in P]
    assert P[0]['_den'] == P[0]['_W'] and all(a['_den'] > b['_den'] for a, b in zip(P, P[1:]))
    assert sum(1 for x in P if x['_rank'] >= 0) == 6 and len({x['_refill'] for x in P}) == 1
    for x in P:                                                   # w = (1 + A_same)^-0.5 (flat gap, w(n) = 1)
        assert abs(x['_w'] - (1 + x['_A']) ** -0.5) < 1e-3, x
    cfg['policies'][:] = ['rule', 'uniform']; cfg['draws'] = 8; cfg['batch'] = 64; cfg['batch_per_n'] = 8; cfg['window'] = 1.0e-3
    print('tilted ok')


def tilt_fixture(tau=None):
    """a tilted campaign with crafted options (one per parent, so every option is queued and logs _w): down (gap_tau
    when tau is given) on pids 1-4, walk on 5-8, floor (share) on 9-10; w(101) = 2; an empty store for _same_kind"""
    d = tempfile.mkdtemp(); p = os.path.join(d, 'ttilt.yaml')
    gt = f', gap_tau: {tau}' if tau is not None else ''
    open(p, 'w').write(f"""goal: ttilt
budget_cpu_h: 1
predictions: [test]
events:
  ns: [100, 101]
  weight: {{default: 1.0, 101: 2.0}}
  moves:
    relax: {{chain: 'relax.round.05c.p5', once: true, relax: true}}
    down: {{chain: 'perturb.kick | relax.round.05c.p5', dn: -1, tags: {{kind: down, w: 0.5{gt}}}}}
    walk: {{chain: 'perturb.kick | relax.round.05c.p5', tags: {{kind: walk, w: 0.8}}}}
    floor: {{chain: 'relax.round.05c.p5', tags: {{kind: floor, share: 0.1}}}}
  policies: [tilted]
  draws: 1
  batch: 64
  batch_per_n: 64
""")
    cfg = E.load(p)
    db = E.connect(os.path.join(d, 'ev.sqlite'))
    st = os.path.join(d, 'store.sqlite')
    sqlite3.connect(st).execute('CREATE TABLE packing(id INTEGER PRIMARY KEY, parent INT)')
    gaps = [0.0, 1e-5, 3e-5, 7e-5, 0.0, 2e-5, 5e-5, 1e-4, 1e-5, 4e-5]
    opts = []
    for pid, gap in zip(range(1, 11), gaps):
        mv = 'down' if pid <= 4 else 'walk' if pid <= 8 else 'floor'
        n = 100 + pid % 2; n0 = n + 1 if mv == 'down' else n
        opts.append(dict(pid=pid, n0=n0, n=n, move=mv, tags=cfg['moves'][mv]['tags'], gap=gap))
    ctx = dict(cfg=cfg, cond='tilted', now=time.time(), cpu={}, draws=1, db=db)
    return opts, ctx, (lambda: sqlite3.connect(f'file:{st}?mode=ro', uri=True))


# 11-16: _tilted on tilt_fixture() with random.Random(7), recorded from the code before the gap term existed:
# returned utilities (rounded to 12 digits) and pid -> (_w, _den, _k)
TILT_U0 = [9.958693608334, 0.332171743235, 0.640949176282, 0.436116660278, 2.004017883369, 0.495176797205,
           1.154866767794, 1.131514599205, 0.166610154918, 1.26246016136]
TILT_P0 = {1: (1.0, 8.666666666666668, 0), 2: (0.5, 0.5000000000000021, 9), 3: (1.0, 4.466666666666669, 3),
           4: (0.5, 1.57777777777778, 7), 5: (1.6, 7.666666666666668, 1), 6: (0.8, 2.37777777777778, 6),
           7: (1.6, 6.066666666666668, 2), 8: (0.8, 3.17777777777778, 5), 9: (0.5777777777777778, 1.07777777777778, 8),
           10: (0.2888888888888889, 3.4666666666666686, 4)}


def _run_tilted(tau):
    opts, ctx, sro = tilt_fixture(tau)
    old = E.store_ro
    try:
        E.store_ro = sro
        u, out = E._tilted(opts, ctx, random.Random(7))
    finally:
        E.store_ro = old
    return opts, u, {o['pid']: x for o, x in zip(opts, out) if x}


def test_tilted_gap_flat():
    """no gap_tau: the same utilities and propensities as before the gap term, and no _g logged"""
    opts, u, P = _run_tilted(None)
    assert np.allclose(np.round(u, 12), TILT_U0, rtol=0, atol=1e-12), list(u)
    assert set(P) == set(TILT_P0)
    for pid, (w, den, k) in TILT_P0.items():
        assert P[pid]['_w'] == w and P[pid]['_den'] == den and P[pid]['_k'] == k, (pid, P[pid])
        assert '_g' not in P[pid]
    print('tilted gap flat ok')


def test_tilted_gap_tau():
    """gap_tau on one move: _w ratios between its parents = exp(-(gap1 - gap2) / tau) (w(n) and tags.w divided out);
    the other moves' weights are unchanged; _g logged on the tagged move only"""
    tau = 2e-5
    opts, _, P = _run_tilted('2.0e-5')                            # YAML 1.1: '2e-5' (no dot) would be a string
    _, _, P0 = _run_tilted(None)
    o = {x['pid']: x for x in opts}
    wn = lambda pid: 2.0 if o[pid]['n'] == 101 else 1.0
    down = [pid for pid in P if o[pid]['move'] == 'down']
    assert len(down) == 4
    for a in down:
        assert abs(P[a]['_g'] - round(math.exp(-o[a]['gap'] / tau), 6)) < 1e-12, P[a]
        for b in down:
            r = (P[a]['_w'] / wn(a)) / (P[b]['_w'] / wn(b))
            assert abs(r - math.exp(-(o[a]['gap'] - o[b]['gap']) / tau)) < 1e-12 * max(1.0, r), (a, b, r)
            assert abs(P[a]['_w'] / P0[a]['_w'] - math.exp(-o[a]['gap'] / tau)) < 1e-12
    for pid in P:
        if o[pid]['move'] == 'walk':                              # untagged move: weight unchanged
            assert P[pid]['_w'] == P0[pid]['_w'] and '_g' not in P[pid], (pid, P[pid], P0[pid])
    # the share move keeps its share of the (now smaller) total
    sh = sum(P[p]['_w'] for p in P if o[p]['move'] == 'floor'); W = P[down[0]]['_W']
    assert abs(sh / W - 0.1) < 1e-12, sh / W
    print('tilted gap tau ok')


def test_gap_tau_validation():
    for bad in ('0', '-1.0e-5', "'x'", 'true'):
        try:
            tilt_fixture(bad); assert False, bad
        except ValueError as ex:
            assert 'gap_tau' in str(ex) and 'down' in str(ex) and 'ttilt.yaml' in str(ex), ex
    tilt_fixture('null'); tilt_fixture('3.0e-5'); tilt_fixture('1')
    print('gap_tau validation ok')


def _pool_campaign(d, pool_cross, name='tpool'):
    """targets [100]; walk at 100 and add from 99: one target and one cross parent n.  A temp store with 12 packings
    per n (ids n * 100 + j) and families.near replaced by a slice of them (the call's limit is the pool size)"""
    p = os.path.join(d, name + '.yaml')
    open(p, 'w').write(f"""goal: {name}
budget_cpu_h: 1
predictions: [test]
events:
  ns: [100]
  moves:
    walk: {{chain: 'perturb.kick | relax.round.05c.p5'}}
    add: {{chain: 'grow.add | relax.round.05c.p5', dn: 1}}
  policies: [rule, uniform]
  pool: 2
  pool_cross: {'null' if pool_cross is None else pool_cross}
""")
    t = time.time() + len(os.listdir(d))                          # a new mtime: load() caches per (path, mtime)
    os.utime(p, (t, t))
    return p


def _with_store(d, fn):
    import sqlite3
    from pk import families as F
    sp = os.path.join(d, 'store.sqlite')
    if not os.path.exists(sp):
        st = sqlite3.connect(sp)
        st.executescript('CREATE TABLE packing(id INTEGER PRIMARY KEY, n INT, s REAL, added TEXT, status TEXT, pen REAL, '
                         'family TEXT, parent INT); CREATE TABLE frontier(n INT, s REAL); '
                         'CREATE TABLE expansion(packing INT, mechanism TEXT, child INT);')
        for n in E.row_ns([100]):
            for j in range(12):
                st.execute("INSERT INTO packing VALUES (?,?,?,'2026-11-01T00:00:00','ok',NULL,'V',NULL)",
                           (n * 100 + j, n, GRID(n) - 0.05 + 1e-4 * j))
        st.commit(); st.close()
    calls = []

    def near(st, n, s_max, exclude=(), limit=400, **kw):
        calls.append((n, limit))
        return [(i, s, None, f) for i, s, f in st.execute('SELECT id, s, family FROM packing WHERE n=? ORDER BY s LIMIT ?',
                                                          (n, limit))]
    old = E.store_ro, F.near
    try:
        E.store_ro = lambda: sqlite3.connect(f'file:{sp}?mode=ro', uri=True)
        F.near = near
        return fn(), calls
    finally:
        E.store_ro, F.near = old


def _pool_sizes(db, name='tpool'):
    return {(c, n): k for c, n, k in db.execute('SELECT cond, n, COUNT(*) FROM parent WHERE campaign=? GROUP BY cond, n',
                                                (name,))}


def test_pool_cross():
    """pool_cross: the larger pool only at the non-target parent n; unset = pool everywhere"""
    d = tempfile.mkdtemp()
    db = E.connect(os.path.join(d, 'ev.sqlite'))
    cfg = E.load(_pool_campaign(d, 5))
    assert cfg['pool_cross'] == 5 and E.parent_ns(cfg) == [99, 100]
    (_, k), calls = _with_store(d, lambda: E.add(db, cfg['path']))
    assert sorted(calls) == [(99, 5), (100, 2)], calls
    assert _pool_sizes(db) == {('rule', 99): 5, ('rule', 100): 2, ('uniform', 99): 5, ('uniform', 100): 2}, _pool_sizes(db)
    d2 = tempfile.mkdtemp(); db2 = E.connect(os.path.join(d2, 'ev.sqlite'))
    _, calls = _with_store(d2, lambda: E.add(db2, _pool_campaign(d2, None)))
    assert sorted(calls) == [(99, 2), (100, 2)], calls
    for bad in ('0', '2.5', 'true'):
        try:
            E.load(_pool_campaign(tempfile.mkdtemp(), bad)); assert False, bad
        except ValueError as ex:
            assert 'pool_cross' in str(ex)
    print('pool_cross ok')


def test_top_up():
    """add --top-up: missing pool rows at existing parent n are added; existing parent rows and bests untouched; a
    plain re-add adds nothing at existing n"""
    d = tempfile.mkdtemp()
    db = E.connect(os.path.join(d, 'ev.sqlite'))
    _with_store(d, lambda: E.add(db, _pool_campaign(d, None)))
    assert _pool_sizes(db) == {('rule', 99): 2, ('rule', 100): 2, ('uniform', 99): 2, ('uniform', 100): 2}
    db.execute("UPDATE parent SET fresh=1, relaxed=1, unit=77, t_in=5.0 WHERE pid=9900")   # as if the loop had used it
    db.execute("UPDATE nbest SET s=s-0.01, t=6.0 WHERE n=99")                                # a condition best moved
    before = (db.execute('SELECT * FROM parent ORDER BY cond, pid').fetchall(),
              db.execute('SELECT * FROM nbest ORDER BY cond, n').fetchall(), db.execute('SELECT * FROM known ORDER BY n').fetchall())
    p = _pool_campaign(d, 5)
    _with_store(d, lambda: E.add(db, p))                                                     # plain re-add: no change
    assert _pool_sizes(db)[('rule', 99)] == 2
    (r, calls) = _with_store(d, lambda: E.add(db, p, top_up=True))
    cfg, k, new = r
    assert new == {'rule': 3, 'uniform': 3}, new
    assert sorted(calls) == [(99, 5), (100, 2)], calls
    assert _pool_sizes(db) == {('rule', 99): 5, ('rule', 100): 2, ('uniform', 99): 5, ('uniform', 100): 2}
    after = (db.execute('SELECT * FROM parent WHERE pid IN (SELECT pid FROM parent WHERE pid IN (9900, 9901, 10000, 10001)) '
                        'ORDER BY cond, pid').fetchall(),
             db.execute('SELECT * FROM nbest ORDER BY cond, n').fetchall(), db.execute('SELECT * FROM known ORDER BY n').fetchall())
    assert after == before, (after, before)
    added = db.execute("SELECT fresh, relaxed, unit FROM parent WHERE pid=9904").fetchall()
    assert added == [(0, 0, None)] * 2, added
    print('top-up ok')


def _rx_campaign(d, rc, name='trx'):
    """targets [100, 101]; add (dn 1) for every condition, drop (dn -1) for uniform only: cross parent n 99 (add -> 100)
    and 102 (drop -> 101, uniform only).  Parents per condition: 1 relaxed at 100; 2 unrelaxed at 99, 3 relaxed at 99;
    4 unrelaxed at 102; 5 unrelaxed at 98 (no move maps 98 to a target).  rc: the relax_cross line (None: not set)"""
    p = os.path.join(d, name + '.yaml')
    open(p, 'w').write(f"""goal: {name}
budget_cpu_h: 1
predictions: [test]
events:
  ns: [100, 101]
  moves:
    relax: {{chain: 'relax.round.05c.p5', once: true, relax: true}}
    walk: {{chain: 'perturb.kick | relax.round.05c.p5'}}
    add: {{chain: 'grow.add | relax.round.05c.p5', dn: 1}}
    drop: {{chain: 'shrink.drop | relax.round.05c.p5', dn: -1, conds: [uniform]}}
  policies: [rule, uniform]
  window: 1.0e-3
  unit_cpu: 10
""" + ('' if rc is None else f'  relax_cross: {rc}\n'))
    t = time.time() + len(os.listdir(d))                          # a new mtime: load() caches per (path, mtime)
    os.utime(p, (t, t))
    cfg = E.load(p)
    db = E.connect(os.path.join(d, name + '.sqlite'))
    t = time.time()
    db.execute("INSERT INTO campaign VALUES (?, ?, 1, 10, 'active', ?, ?)", (name, p, t, t))
    for cond in cfg['policies']:
        for pid, n, rel in [(1, 100, 1), (2, 99, 0), (3, 99, 1), (4, 102, 0), (5, 98, 0)]:
            db.execute('INSERT INTO parent VALUES (?,?,?,?,?,?,?,?,?,NULL)', (name, cond, pid, n, GRID(n) - 0.05, 'V', t - 3600, 0, rel))
        for n in (98, 99, 100, 101, 102):
            db.execute('INSERT INTO nbest VALUES (?,?,?,?,?,?)', (name, cond, n, GRID(n) - 0.05, GRID(n) - 0.05, t - 7200))
    for n in E.row_ns([100, 101]):
        db.execute('INSERT INTO known VALUES (?,?,?)', (name, n, GRID(n) - 0.05 if n <= 102 else GRID(n)))
    return cfg, db


def _opt_keys(O):
    return sorted((o['pid'], o['n0'], o['n'], o['move']) for o in O)


def test_relax_cross_off():
    """relax_cross unset (default) = false: no relax option at a non-target n; options and queue as with it off"""
    d = tempfile.mkdtemp()
    cfg0, db0 = _rx_campaign(d, None, 'trx0')
    cfg1, db1 = _rx_campaign(d, 'false', 'trx1')
    assert cfg0['relax_cross'] is False and cfg1['relax_cross'] is False
    now = time.time()
    for cond in ('rule', 'uniform'):
        O0, O1 = E.options(db0, cfg0, cond, now), E.options(db1, cfg1, cond, now)
        assert _opt_keys(O0) == _opt_keys(O1)
        assert not any(o['n0'] not in cfg0['ns'] and o['move'] == 'relax' for o in O0)
        assert _opt_keys(O0) == [(1, 100, 100, 'walk'), (1, 100, 101, 'add'), (3, 99, 100, 'add')], (cond, _opt_keys(O0))
    for db in (db0, db1):
        E.claim(db, 1, random.Random(5))
    q = lambda db: db.execute('SELECT cond, pid, n0, n, move, util, params, scorer, nopt FROM queue ORDER BY id').fetchall()
    assert q(db0) == q(db1) and q(db0), (q(db0), q(db1))
    print('relax_cross off ok')


def test_relax_cross_on():
    """relax_cross: unrelaxed parents at a non-target n get the relax option only where a move the condition may use maps
    that n to an eligible target; relaxed parents and target-n options are unchanged"""
    d = tempfile.mkdtemp()
    cfg, db = _rx_campaign(d, 'true')
    cfg0, db0 = _rx_campaign(d, None, 'trx0')
    now = time.time()
    for cond in ('rule', 'uniform'):
        O = _opt_keys(E.options(db, cfg, cond, now))
        extra = [(2, 99, 99, 'relax')] + ([(4, 102, 102, 'relax')] if cond == 'uniform' else [])   # drop: uniform only
        assert O == sorted(_opt_keys(E.options(db0, cfg0, cond, now)) + extra), (cond, O)
        assert not any(k[0] == 5 for k in O)                               # 98: no move maps it to a target
    db.execute("UPDATE known SET s=? WHERE n=101", (GRID(101),))           # 101 grid-only and not eligible: 102 loses it
    db.execute("UPDATE nbest SET s=?, s0=? WHERE n=101", (GRID(101), GRID(101)))
    assert not E.eligible(101, E.sides(db, 'trx', 'uniform'))
    assert (4, 102, 102, 'relax') not in _opt_keys(E.options(db, cfg, 'uniform', now))
    try:
        _rx_campaign(tempfile.mkdtemp(), '1'); assert False
    except ValueError as ex:
        assert 'relax_cross' in str(ex)
    print('relax_cross on ok')


def test_relax_cross_record():
    """a relax unit at a non-target parent n: the parent becomes relaxed and offers its cross-n moves, the child joins the
    pool there relaxed and moves the condition best at that n, but the unit scores no gain and no wins"""
    d = tempfile.mkdtemp()
    cfg, db = _rx_campaign(d, 'true')
    rng = random.Random(2)
    us = [E.claim(db, 1, rng) for _ in range(4)]                         # relax options go first
    u = next(x for x in us if x['cond'] == 'rule' and x['pid'] == 2)
    assert u['move'] == 'relax' and u['n0'] == u['n'] == 99
    b0 = db.execute("SELECT s FROM nbest WHERE campaign='trx' AND cond='rule' AND n=99").fetchone()[0]
    s1 = b0 - 1e-3
    g = E.record(db, u, dict(status='done', apps=[dict(s=s1, cpu=1.0, win=1)], children=[(990, 99, s1, 'V')]), 1.0, 1.0)
    assert g == 0.0
    assert db.execute('SELECT wins, gain FROM unit WHERE id=?', (u['id'],)).fetchone() == (0, 0.0)
    assert db.execute("SELECT wins FROM ptry WHERE campaign='trx' AND cond='rule' AND pid=2 AND move='relax'").fetchone() == (0,)
    assert db.execute("SELECT s FROM nbest WHERE campaign='trx' AND cond='rule' AND n=99").fetchone()[0] == s1
    assert db.execute("SELECT relaxed FROM parent WHERE campaign='trx' AND pid=2").fetchall() == [(1,), (1,)]
    assert db.execute("SELECT relaxed, fresh FROM parent WHERE campaign='trx' AND cond='rule' AND pid=990").fetchone() == (1, 1)
    O = _opt_keys(E.options(db, cfg, 'rule', time.time()))
    assert (990, 99, 100, 'add') in O and (2, 99, 100, 'add') in O       # both relaxed: their cross-n move
    assert not any(k[3] == 'relax' and k[0] in (2, 990) for k in O)
    rep = E.report(db, 'trx')
    assert '99: ' in rep and '(parent n)' in rep
    row = next(x for x in rep.split('\n') if x.startswith('| rule | ')).split(' | ')
    assert row[4:6] == ['0', '0.000e+00'], row                            # rule: n moved 0, score gain 0
    print('relax_cross record ok')


def test_mixed_policy():
    rng = random.Random(0)
    assert {E.policy('rule+uniform', rng) for _ in range(50)} == {'rule', 'uniform'}
    assert E.policy('rule-frozen') == 'rule'
    print('mixed policy ok')


def test_stop_rule():
    d = tempfile.mkdtemp()
    db = E.connect(os.path.join(d, 'ev.sqlite'))
    cfg = dict(name='ts', stop=dict(conds=['a', 'b'], p=0.95, min_cpu_h=1.0))
    def units(cond, n, gains, cpu):
        for i in range(n):
            db.execute("INSERT INTO unit(campaign, cond, status, cpu, gain) VALUES ('ts', ?, 'done', ?, ?)", (cond, cpu, 1e-6 if i < gains else 0.0))
    units('a', 100, 30, 36.0); units('b', 50, 2, 36.0)          # a: 1 CPU-h, 30 hits; b: 0.5 CPU-h -> not yet
    assert E.stop_state(db, cfg) is None
    units('b', 50, 1, 36.0)                                      # b: 1 CPU-h, 3 hits
    z = E.stop_state(db, cfg)
    assert z['decided'] and z['p'] > 0.99, z
    print('stop rule ok')


if __name__ == '__main__':
    test_open_space_and_chosen_params()
    test_batch_queue()
    test_mixed_policy()
    test_tilted()
    test_tilted_gap_flat()
    test_tilted_gap_tau()
    test_gap_tau_validation()
    test_pool_cross()
    test_top_up()
    test_relax_cross_off()
    test_relax_cross_on()
    test_relax_cross_record()
    test_stop_rule()
    test_eligible()
    test_options_claim_record()
    test_dn_and_sources()
    test_source_win()
