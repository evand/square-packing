"""Contract of pk/stages.py (10-22): every registered stage logs all its parameters, is deterministic for a seed,
leaves frozen squares where they were and (11-29) does what its declared facts say (contract()).  A new stage is covered by registering it (no test to write; a plugin stage that
needs a particular start names its chain in the plugin's TEST_STARTS, or (chain, start n, ctx n)).  Plugins load as usual (PK_PLUGINS= skips them).

  python3 pk/tests/test_stages.py            (needs target/release/fq and anneal; PK_FQ overrides fq)
"""
import os, random, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from pk import stages as S
from pk.packing import Packing

N = 40                                                     # 32 frozen + 8 to place: small and fast
TEST_STARTS = {k: v for m in S.PLUGINS for k, v in getattr(m, 'TEST_STARTS', {}).items()}
SLOW = {'recreate.exact', 'recreate.greedy', 'perturb.cross'}  # fillfast scans; cross needs mates


def start(seed=1):
    """6 x 6 upright lattice in a 6.9 box, the middle 2 x 2 cells removed (their unit boxes = the region), rest frozen"""
    K, F = 6, 0.9
    cells = [(i, j) for i in range(K) for j in range(K) if not (2 <= i < 4 and 2 <= j < 4)]
    sq = np.array([(i + 0.5 + F * i / K, j + 0.5 + F * j / K, 0.0) for i, j in cells])
    rects = [(i + F * i / K, j + F * j / K, i + 1 + F * i / K, j + 1 + F * j / K) for i in (2, 3) for j in (2, 3)]
    st = S.State(Packing(K + F, sq), region=rects)
    return S.run_stage('constrain.freeze', {}, st, random.Random(seed), dict(n=N))[0]


def filled(seed=1):
    st, _ = S.run_chain('recreate.bestofK(K=4) | relax.round.15c | constrain.release', dict(n=N), seed, st=start(seed))
    return st


def check(name):
    f = S.STAGES[name]
    ctx_n = N
    if name in SLOW:
        return 'skip'
    if f.kind == 'gen':
        st0 = None
        if any(v is None for v in f.space.values()):
            return 'skip'                                  # required inputs (gen.file's path)
    elif f.kind in ('perturb',):
        st0 = filled()
    elif f.kind in ('shrink', 'grow') and name not in TEST_STARTS:  # n-changing: a released, filled start; ctx n moves
        st0 = S.run_stage('constrain.release', {}, filled(), random.Random(1), dict(n=N))[0]
        ctx_n = N - 3 if f.kind == 'shrink' else N + 1
    elif name in TEST_STARTS:                               # plugin stages that need their own start (meta); a tuple
        v = TEST_STARTS[name]                               # (chain, start n, ctx n) for a start of another size
        chain, n0, ctx_n = v if isinstance(v, tuple) else (v, N, N)
        st0 = S.run_chain(chain, dict(n=n0), 1)[0]
    else:
        st0 = start()
    fixed = {}
    runs = []
    for _ in range(2):
        st, row = S.run_stage(name, fixed, st0, random.Random(5), dict(n=ctx_n))
        runs.append((st, row))
    (a, ra), (b, rb) = runs
    assert set(f.space) <= set(ra['params']), (name, 'parameters not logged', sorted(set(f.space) - set(ra['params'])))
    assert ra['params'] == rb['params'], (name, 'params differ for one seed')
    assert np.array_equal(a.p.sq, b.p.sq) and a.p.s == b.p.s, (name, 'not deterministic for one seed')
    if st0 is not None and st0.frozen.any() and f.kind in ('recreate', 'relax', 'constrain') and name != 'constrain.release':
        k = int(st0.frozen.sum())
        assert np.allclose(a.p.sq[:k], st0.p.sq[:k], atol=1e-9) or row_failed(ra), (name, 'moved frozen squares')
    return contract(name, st0, a, ra, ctx_n)


def contract(name, st0, out, row, ctx_n):
    """11-29: the stage's declared facts (pk/stages.py "declared facts") against what it did on its test start:
    every declared count / hole / F fact must hold in the output (unless the stage reported failure).  -> 'ok',
    'ok (undeclared)' or 'ok (start lacks NEED)' (the test start cannot exercise the declaration); a mismatch asserts"""
    if not S.declared(name):
        return 'ok (undeclared)'
    f = S.STAGES[name]
    if f.kind == 'relax' and st0 is not None and st0.frozen.all():
        # the shared start freezes every square (fq then returns a meaningless side): a relax's facts are read on the
        # released, filled start instead
        st0 = S.run_stage('constrain.release', {}, filled(), random.Random(1), dict(n=N))[0]
        out, row = S.run_stage(name, {}, st0, random.Random(5), dict(n=ctx_n))
    before = S.facts_of(st0, ctx_n, feas=True)
    unmet = [nd for nd in (S._decl(f, 'needs', S._params(name, row['params'])) or ()) if S.need_met(nd, before) is False]
    if unmet:
        return f'ok (start lacks {unmet[0]})'
    if row_failed(row):
        return 'ok (failed on its start)'
    exp = S.apply_facts(name, row['params'], before)
    got = S.facts_of(out, ctx_n, feas=True)
    bad = []
    if exp['count'] is not None and exp['count'] != got['count']:
        bad.append(f"count {exp['count']} declared, {got['count']} found ({out.p.n} squares, ctx n {ctx_n})")
    for h in exp['hole'] or ():
        if h not in got['hole']:
            bad.append(f'{h} declared, absent' + (" (meta['ruined'] missing or stale)" if h == 'removed' else ''))
    if exp['feas'] == 'F' and got['feas'] != 'F':
        bad.append(f'F declared (or kept from a feasible start), max pen {out.p.max_pen():.2e}')
    assert not bad, (name, 'facts: ' + '; '.join(bad))
    extra = sorted(set(got['hole']) - set(exp['hole'] or ()))
    return 'ok' + (f" (also {'+'.join(extra)})" if extra else '')


def row_failed(r):
    return bool(r['info'].get('failed'))


def check_chains():
    """check_chain on a few public chains: what must pass passes, what must be rejected is (11-29)"""
    bad = []
    ok = ['recreate.bestofK(K=4) | relax.round.15c | constrain.release', 'gen.random | relax.round.15c | perturb.kick']
    for c in ok:
        r = S.check_chain(c, dict(n=N), start() if c.startswith('recreate') else None)
        if r.errors:
            bad.append(f'check_chain rejected {c!r}: {r.errors}')
    r = S.check_chain('grow.add | relax.round.15c', dict(n=N), S.PARENT)
    if not r.errors:
        bad.append('check_chain accepted grow.add with no deficit')
    # the opt-out: a stage that needs a located hole is rejected on a box deficit, and runs with check=False
    S.STAGES.pop('test.needs_hole', None)

    @S.stage('test.needs_hole', 'constrain', provides=(), needs=('removed|region',))
    def needs_hole(st, rng, ctx):
        return st, {}
    try:
        f = filled(); box = S.State(Packing(f.p.s, f.p.sq[3:]))
        if S.check_chain('test.needs_hole', dict(n=N), box).ok:
            bad.append('check_chain accepted a needs-region stage on a box deficit')
        if not S.check_chain('test.needs_hole', dict(n=N), start()).ok:
            bad.append('check_chain rejected a needs-region stage on a region')
        S.run_chain('test.needs_hole', dict(n=N), 1, st=box, check=False)
        try:
            S.run_chain('test.needs_hole', dict(n=N), 1, st=box)
            bad.append('run_chain ran a rejected chain')
        except S.ChainTypeError:
            pass
    finally:
        S.STAGES.pop('test.needs_hole', None)
    return bad


def main():
    res = {}
    for name in sorted(S.STAGES):
        try:
            res[name] = check(name)
        except AssertionError as e:
            res[name] = f'FAIL {e}'
        except Exception as e:                             # e.g. perturb on frozen squares must raise, others must not
            res[name] = f'ERROR {e!r}'[:200]
    for k, v in res.items():
        print(f'{k:24s} {v}')
    bad = [k for k, v in res.items() if v.startswith(('FAIL', 'ERROR'))]
    bad += check_chains()
    # the frozen guard: perturb stages refuse frozen squares
    try:
        S.run_stage('perturb.kick', {}, start(), random.Random(1), dict(n=N)); bad.append('perturb.kick accepted frozen squares')
    except ValueError:
        pass
    print('FAILED: ' + ', '.join(bad) if bad else f'all {len(res)} stages ok')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
