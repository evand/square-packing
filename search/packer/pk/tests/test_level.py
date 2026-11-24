#!/usr/bin/env python3
"""pk/level.py: steps keep only lower feasible line-free outputs; marking is idempotent; the old requenched tag counts as
done; plan propensities are logged and sum to 1; the decay rule.  Fake stages, scratch store and unit log, no fq.
  python3 pk/tests/test_level.py"""
import collections, json, math, os, random, sys, tempfile
D = tempfile.mkdtemp(prefix='pklevel_')
os.environ['PK_UNITLOG'] = os.path.join(D, 'ul')
os.environ['PK_NO_CREDIT'] = '1'
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import numpy as np  # noqa: E402
from pk import stages as S, level as L, unitlog as UL  # noqa: E402
from pk.packing import Packing  # noqa: E402
from pk.store import Store  # noqa: E402

N = 5
H = 1 / math.sqrt(2)


def five(s):
    """4 corner unit squares + one at 45 degrees in the middle: feasible for s >= 2 + 1/sqrt 2"""
    c = (0.5, s - 0.5)
    return Packing(s, np.array([(x, y, 0.0) for x in c for y in c] + [(s / 2, s / 2, 45.0)]))


S.stage('relax.lv_better', 'relax')(lambda st, rng, ctx: (st.but(p=five(max(2 + H + 1e-6, st.p.s - 0.01))), {}))
S.stage('relax.lv_worse', 'relax')(lambda st, rng, ctx: (st.but(p=five(st.p.s + 0.05)), {}))
S.stage('relax.lv_overlap', 'relax')(lambda st, rng, ctx: (st.but(p=five(2.6)), {}))        # lower but overlapping
S.stage('relax.lv_fail', 'relax')(lambda st, rng, ctx: (st, dict(failed='diverged')))
S.stage('relax.lv_lines', 'relax')(lambda st, rng, ctx: (st.but(p=five(st.p.s - 0.02)), {}))   # lower, "has lines"

CFG = f"""
version: T1
status: level1
select: {{tol: 0.003, cap: 50, ns: [2, 1000], skip_codes: [], done_tags: [requenched]}}
keep: {{step: 1.0e-12, store: 1.0e-9}}
order: shuffle
components:
  better:  {{stage: relax.lv_better, p: 1.0, fixed: true}}
  worse:   {{stage: relax.lv_worse, p: 0.5}}
  overlap: {{stage: relax.lv_overlap, p: 0.3}}
  fail:    {{stage: relax.lv_fail, p: 0.7, pin: last}}
decay: {{value: best, thr: 1.0e-6, yard: 1.0, a0: 1.0, pilot: 0.5, eps: 0.05, every_h: 1.0}}
state: {D}/state.json
sources: [[level, level], [converge, converge], ['run:', run], ['', import]]
"""
open(os.path.join(D, 'level.yaml'), 'w').write(CFG)
cfg = L.config(os.path.join(D, 'level.yaml'))
_lf = L.line_free
L.line_free = lambda p, n: abs(p.s - 2.88) > 1e-9 and _lf(p, n)    # the lv_lines output from 2.9 "has lines"


def test_steps_keep_only_lower_feasible():
    plan = dict(order=['worse', 'overlap', 'fail', 'better'], p=L.probs(cfg))
    p1, steps = L.apply(five(2.9), N, plan, cfg)
    assert abs(p1.s - 2.89) < 1e-12, p1.s
    assert [x['kept'] for x in steps] == [False, False, False, True]
    assert [x['st'] for x in steps] == ['ok', 'infeasible', 'diverged', 'ok']
    assert steps[3]['s_par'] == 2.9 and steps[3]['before'] == ['worse', 'overlap', 'fail']
    cfg2 = dict(cfg, components=dict(cfg['components'], lines={'stage': 'relax.lv_lines', 'params': {}, 'p': 1.0}))
    p1, steps = L.apply(five(2.9), N, dict(order=['lines'], p={'lines': 1.0}), cfg2)
    assert p1.s == 2.9 and steps[0]['st'] == 'rejected' and not steps[0]['kept']


def _store():
    st = Store(os.path.join(tempfile.mkdtemp(dir=D), 's.sqlite'))
    a, _ = st.add(five(2.9), 'run:test', 'ours')
    b, _ = st.add(five(2.901), 'converge', 'ours', tags=('requenched',))
    return st, a, b


def test_raise_idempotent_and_old_tag():
    st, a, b = _store()
    assert [i for i, _, _ in L.select(st, cfg, ids=[a, b])] == [a]          # the requenched row counts as done
    r = L.raise_rows(st, [a, b], cfg, seed=3, log=lambda *x: None)
    assert r['rows'] == 1 and r['skipped'] == 1 and r['improved'] == 1 and r['new'] == 1, r
    ra = st.db.execute('SELECT status FROM packing WHERE id=?', (a,)).fetchone()[0]
    c = st.db.execute("SELECT id, status, parent, s FROM packing WHERE parent=?", (a,)).fetchone()
    assert ra == 'level1' and c['status'] == 'level1' and abs(c['s'] - 2.89) < 1e-9
    assert st.db.execute("SELECT source FROM sighting WHERE packing=?", (c['id'],)).fetchone()[0] == 'level'
    ex = st.db.execute("SELECT mechanism, params, child FROM expansion WHERE packing=?", (a,)).fetchall()
    assert len(ex) == 1 and ex[0]['mechanism'] == 'level:T1' and ex[0]['child'] == c['id']
    prm = json.loads(ex[0]['params'])
    assert prm['ver'] == 'T1' and 'better' in prm['order'] and abs(sum(1 for _ in prm['steps']) - len(prm['order'])) == 0
    # idempotent: nothing selected or raised again (start, output, old-tag row)
    assert L.select(st, cfg, ids=[a, b, c['id']]) == []
    r2 = L.raise_rows(st, [a, b, c['id']], cfg, seed=4, log=lambda *x: None)
    assert r2['rows'] == 0 and r2['skipped'] == 3
    assert len(st.db.execute("SELECT 1 FROM expansion").fetchall()) == 1
    # a re-import of the raised row at a lower status does not lower its level
    st.add(five(2.9), 'run:again', 'ours', status='screened')
    assert st.db.execute('SELECT status FROM packing WHERE id=?', (a,)).fetchone()[0] == 'level1'
    # force (experiments) runs anyway; a not-lower result stores nothing
    r3 = L.raise_rows(st, [c['id']], cfg, force=True, seed=5, log=lambda *x: None, write=True)
    assert r3['rows'] == 1


def test_extra_info_on_every_row():
    """11-23: raise_rows(extra=f) puts f(pid)'s fields into the info of the unit's decision row and every step row"""
    st, a, b = _store()
    t0, calls = __import__('time').time(), []
    r = L.raise_rows(st, [a], cfg, seed=7, log=lambda *x: None, extra=lambda pid: calls.append(pid) or dict(tagx=dict(pid=pid)))
    assert r['rows'] == 1 and calls == [a]
    R = [x for x in UL.read() if x.get('src') == 'level' and (x.get('t1') or 0) >= t0 and (x.get('par') or [None])[0] == a]
    assert R and {x['lvl'] for x in R} == {'decision', 'unit'}, R
    assert all(x['info'].get('tagx') == {'pid': a} for x in R)


def test_infeasible_row_never_raised():
    st, a, b = _store()
    st.db.execute("UPDATE packing SET status='infeasible' WHERE id=?", (a,)); st.db.commit()
    assert not st.raise_status(a, 'level1') and L.select(st, cfg, ids=[a]) == []


def test_propensities():
    P = L.probs(cfg)
    space = L.plan_space(cfg, P)
    assert abs(sum(x for _, x in space) - 1) < 1e-12
    prob = dict(space)
    assert all(o[-1] == 'fail' for o in prob if 'fail' in o)               # pinned last
    rng = random.Random(0)
    cnt, K = collections.Counter(), 20000
    for _ in range(K):
        pl = L.draw_plan(cfg, P, rng)
        assert abs(pl['prop'] - prob[tuple(pl['order'])]) < 1e-12
        assert abs(pl['prop'] - pl['prop_incl'] * pl['prop_order']) < 1e-15
        cnt[tuple(pl['order'])] += 1
    for o, p in prob.items():                                                # empirical frequencies match
        assert abs(cnt[o] / K - p) < 4 * math.sqrt(p * (1 - p) / K) + 1e-3, (o, cnt[o] / K, p)


def test_logged_rows():
    st, a, b = _store()
    old = {r['uid'] for r in UL.read()}
    L.raise_rows(st, [a], cfg, seed=11, log=lambda *x: None)
    rows = [r for r in UL.read() if r.get('src') == 'level' and r['uid'] not in old]
    dec = [r for r in rows if r['lvl'] == 'decision']
    units = [r for r in rows if r['lvl'] == 'unit']
    assert len(dec) == 1 and len(units) == len(dec[0]['prm']['order'])
    d = dec[0]
    P = L.probs(cfg)
    assert abs(d['prop'] - dict(L.plan_space(cfg, P))[tuple(d['prm']['order'])]) < 1e-12
    for u in units:
        assert u['did'] == d['uid'] and u['prop'] == P[u['info']['comp']] and u['info']['ver'] == 'T1'
        assert u['info']['bucket'] == 'run' and u['s_best'] <= 2.9 and u['n'] == N and 'cpu' in u
    assert [u['info']['pos'] for u in units] == list(range(len(units)))
    assert abs(units[-1]['s'] - d['s']) < 1e-15


def test_decay():
    dd = cfg['decay']
    assert L.decide(0, 0.1, dd, 0.5)[2] == 'pilot' and L.decide(0, 0.1, dd, 0.5)[0] == 0.5
    T = L.t_star(dd)
    assert 0 < T < 10
    p, q, s = L.decide(0, dd['pilot'] + T + 0.01, dd, 0.5)
    assert s == 'off' and p == 0
    p, q, s = L.decide(100, 5.0, dd, 0.5)                                    # 20 counted per CPU-h vs yard 1
    assert s == 'on' and p == 1
    p, q, s = L.decide(1, 1.0, dd, 0.5)
    assert s == 'live' and p == q and 0.05 <= q <= 0.95
    # update() from the log: fixed component stays at its config p; state per version
    S_ = L.update(cfg, log=lambda *x: None)
    V = S_['versions']['T1']
    assert V['better']['state'] == 'fixed' and V['better']['p'] == 1.0 and V['better']['N'] >= 1
    assert L.probs(cfg)['worse'] == V['worse']['p']


def test_rule_queues_only_rows_below_level():
    from pk import tasks
    st, a, b = _store()
    c, _ = st.add(five(2.9005), 'register:x', 'someone')
    st.raise_status(c, 'level1')
    Q, orig = [], tasks.add
    tasks.add = lambda name, cmds, prio='normal', cwd=None: Q.append((name, cmds)) or len(cmds)
    try:
        assert L.queue(st, [a, b, c], cfg) == 1
    finally:
        tasks.add = orig
    assert Q[0][0] == 'level' and Q[0][1][0][-2:] == ['--ids', str(a)]


SLOTS = f"""
version: T2
status: level1
select: {{tol: 0.003, cap: 50, ns: [2, 1000], skip_codes: [], done_tags: [requenched]}}
keep: {{step: 1.0e-12, store: 1.0e-9}}
slots:
  - name: first
    alts:
      a_better: {{stage: relax.lv_better, p: 0.6}}
      a_worse:  {{stage: relax.lv_worse, p: 0.3}}
  - name: gate
    stage: relax.lv_fail
    p: {{gained: 0.25, flat: 0.75, 'exit:diverged': 0.5}}
  - name: hop
    stage: relax.lv_worse | relax.lv_better
    tries: 2
    after: first
    p: {{gained: 0.5, flat: 0.4, start: 0.3}}
decay: {{value: best, thr: 1.0e-6, yard: 1.0, a0: 1.0, pilot: 0.5, eps: 0.05, every_h: 1.0}}
state: {D}/state2.json
sources: [['', import]]
"""
open(os.path.join(D, 'slots.yaml'), 'w').write(SLOTS)
cfg2 = L.config(os.path.join(D, 'slots.yaml'))


def test_slots_space_and_draws():
    P = L.probs(cfg2)
    gained = lambda c: dict(s_par=2.9, s=2.89 if c != 'a_worse' else 2.9, exit='stall')
    for oracle in (gained, lambda c: dict(s_par=2.9, s=2.9, exit='diverged')):
        sp = L.slot_space(cfg2, P, oracle)
        assert abs(sum(x for _, x in sp) - 1) < 1e-12
    # real draws: the logged propensity is the product of the logged slot probabilities, and frequencies match
    space = dict(L.slot_space(cfg2, P, lambda c: dict(s_par=1, s=0.99 if c in ('a_better', 'hop') else 1,
                                                      exit='diverged' if c == 'gate' else 'stall')))
    cnt, K = collections.Counter(), 400
    for k in range(K):
        plan = dict(_P=P)
        p1, steps = L.apply(five(2.9), N, plan, cfg2, seed=k)
        path = tuple(d['chose'] for d in plan['draws'])
        assert abs(plan['prop'] - math.prod(d['pr'] for d in plan['draws'])) < 1e-15
        cnt[path] += 1
        for s_ in steps:
            if s_['comp'] == 'gate':                       # conditional: after a_better (gained) 0.25, after a_worse 0.75
                assert s_['cond'] == ('gained' if 'a_better' in s_['before'] else 'flat')
                assert s_['prop'] == (0.25 if s_['cond'] == 'gained' else 0.75)
            if s_['comp'] == 'hop':                         # a chain, scored on its final state, best of 2 tries;
                assert s_['tries'] == 2 and len(s_['try_s']) == 2 and len(s_['params']) == 2   # gated on slot 'first'
                want = 'gained' if 'a_better' in s_['before'] else 'flat' if 'a_worse' in s_['before'] else 'start'
                assert s_['cond'] == want and s_['prop'] == dict(gained=0.5, flat=0.4, start=0.3)[want], (s_['cond'], want, s_['prop'], s_['before'])
    # slot 'first' frequencies
    f = collections.Counter(p[0] for p in cnt.elements())
    assert abs(f['a_better'] / K - 0.6) < 0.08 and abs(f['a_worse'] / K - 0.3) < 0.08 and abs(f[None] / K - 0.1) < 0.05


def test_slots_alternative_switched_off_gives_mass_to_the_other():
    P = L.probs(cfg2); P['a_worse'] = 0.0
    eff, _ = L.slot_probs(cfg2, P, cfg2['slots'][0], None)
    assert abs(eff['a_better'] - 0.9) < 1e-12 and eff['a_worse'] == 0.0


def test_all_failed_unit_leaves_row_unmarked():
    """11-15: a unit whose every step failed (broken fq, unknown stage) does not mark the row done"""
    st, a, _ = _store()
    cf = dict(cfg, components={'fail': dict(cfg['components']['fail'], p=1.0, fixed=True)})
    r = L.raise_rows(st, [a], cf, seed=1, log=lambda *x: None)
    assert r['rows'] == 1 and r['improved'] == 0
    assert st.db.execute('SELECT status FROM packing WHERE id=?', (a,)).fetchone()[0] == 'raw'
    assert [i for i, _, _ in L.select(st, cf, ids=[a])] == [a]              # a later pass retries it


def test_chain_scored_on_final_state():
    """11-15: an earlier stage's failure in a chain 'a | b' does not void the chain's valid final output"""
    d = dict(stage='relax.lv_fail | relax.lv_better', tries=1)
    out, facts = L.run_component(five(2.9), N, d, cfg, 1, dict(n=N))
    assert out is not None and abs(out.s - 2.89) < 1e-12 and facts['st'] == 'ok'
    assert facts.get('mid_failed') == ['diverged']
    out, facts = L.run_component(five(2.9), N, dict(stage='relax.lv_better | relax.lv_fail'), cfg, 1, dict(n=N))
    assert out is None and facts['st'] == 'diverged'


def test_exact_verdict_not_replaced():
    """11-15: 'unresolved' (rank 2) is an exact verdict: level1 (2.5) never replaces it, by raise_status or add"""
    st, a, _ = _store()
    st.set(a, status='unresolved')
    assert L.done(cfg, 'unresolved', '[]') and not st.raise_status(a, 'level1')
    st.add(five(2.9), 'level', 'ours', status='level1')                    # the same hash, re-added as level1
    assert st.db.execute('SELECT status FROM packing WHERE id=?', (a,)).fetchone()[0] == 'unresolved'
    st.set(a, status='polished')
    assert st.raise_status(a, 'level1') and not st.raise_status(a, 'polished')


def test_level_rule_starts_at_the_converge_cursor():
    """11-15: on the first pass after the swap, rule 'level' starts where 'converge' stood (no rows missed)"""
    from pk import react as R
    st, a, b = _store()
    seen, saved = [], (R.Store, R.CURSOR, dict(R.RULES), R.HOLD)
    try:
        R.Store = lambda: st; R.CURSOR = os.path.join(D, 'react.json'); R.HOLD = os.path.join(D, 'no-hold')
        R.RULES.clear(); R.RULES['level'] = lambda st_, ids: seen.extend(ids) or len(ids)
        json.dump({'converge': a - 1}, open(R.CURSOR, 'w'))
        R.run_pass()
        assert seen == [a, b], seen
        assert json.load(open(R.CURSOR))['level'] == b
    finally:
        R.Store, R.CURSOR, R.HOLD = saved[0], saved[1], saved[3]; R.RULES.clear(); R.RULES.update(saved[2])


if __name__ == '__main__':
    for k, f in list(globals().items()):
        if k.startswith('test_'):
            f(); print('ok', k)
