#!/usr/bin/env python3
"""pk/unitlog.py: rows, flags, exceptions, concurrent writers (16 processes), failures counted and never raised."""
import json, os, subprocess, sys, tempfile

D = tempfile.mkdtemp(prefix='pkunitlog_')
os.environ['PK_UNITLOG'] = D
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from pk import unitlog as UL  # noqa: E402

WRITER = """
import os, sys
sys.path.insert(0, sys.argv[1])
from pk import unitlog as UL
for i in range(int(sys.argv[2])):
    with UL.unit('relax.test', src='test', did='d0', n0=10, n=10, par=[1, 'u:x#0'], s_par=3.8, s_best=3.7, seed=i) as u:
        u.draw(k=i, pad='x' * 3000)            # long rows: interleaving would break the JSON
        u.out(s=3.75 if i % 2 else None)
assert UL.FAILS == 0
"""


def test_row_fields():
    with UL.unit('a | b', src='test', n0=10, n=10, par=[5], s_par=3.80, s_best=3.79, seed=7, campaign='c1') as u:
        u.draw(r0=0.1)
        u.out(s=3.7899, cid=9, feas=True)
    r = [x for x in UL.read() if x['uid'] == u.uid][0]
    assert r['st'] == 'ok' and r['prm'] == {'r0': 0.1} and r['cid'] == 9 and r['lvl'] == 'unit' and r['v'] == 1
    assert set(r['fl']) == {'below', 'near4', 'near3', 'best6'}, r['fl']
    assert r['cpu'] >= 0 and r['wall'] >= 0 and 'pub' in r['code']


def test_flags():
    assert UL.flags(3.0, 3.1, 3.0 + 5e-7) == ['below']                      # not distinct from the best: no near hit
    assert 'best6' in UL.flags(2.99, 3.1, 3.0)
    assert UL.flags(3.0, 2.9, 2.99995, same_n=False) == ['near4', 'near3']   # cross n: no "below parent"
    assert UL.flags(None, 1, 1) == []


def test_exception_status_and_reraise():
    try:
        with UL.unit('boom', src='test') as u:
            raise ValueError('x')
    except ValueError:
        pass
    else:
        raise AssertionError('not re-raised')
    r = [x for x in UL.read() if x['uid'] == u.uid][0]
    assert r['st'] == 'exception' and 'ValueError' in r['err']


def test_decision_and_log():
    d = UL.decision('gen.x', src='test', prop=0.25, bud=dict(cpu_h=1))
    uid = UL.log(arm='gen.x', src='test', did=d.uid, st='none', cpu=1.5)
    d.close(cpu=1.5)
    R = {x['uid']: x for x in UL.read()}
    assert R[d.uid]['lvl'] == 'decision' and R[d.uid]['prop'] == 0.25 and R[uid]['did'] == d.uid


def test_concurrent_writers():
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')
    d = tempfile.mkdtemp(prefix='pkunitlog_c_')
    env = dict(os.environ, PK_UNITLOG=d)
    P = [subprocess.Popen([sys.executable, '-c', WRITER, here, '200'], env=env) for _ in range(16)]
    assert all(p.wait(timeout=300) == 0 for p in P)
    lines = [l for f in os.listdir(d) if f.endswith('.jsonl') for l in open(os.path.join(d, f))]
    assert len(lines) == 3200, len(lines)
    rows = [json.loads(l) for l in lines]                                       # every line parses: no interleaving
    assert len({r['uid'] for r in rows}) == 3200
    assert sum(r['st'] == 'none' for r in rows) == 1600


def test_failure_counted_not_raised():
    old = UL.DIR
    f = tempfile.NamedTemporaryFile(delete=False); f.close()
    UL.DIR = os.path.join(f.name, 'sub')                                        # a path under a file: cannot be created
    try:
        n0 = UL.FAILS
        with UL.unit('x', src='test') as u:
            u.out(s=1.0)
        assert UL.log(arm='y') is None
        assert UL.FAILS == n0 + 2
    finally:
        UL.DIR = old


def test_off():
    r = subprocess.run([sys.executable, '-c', 'import sys; sys.path.insert(0, sys.argv[1]); from pk import unitlog as UL; '
                        'UL.log(arm="z"); print(UL.WRITTEN, UL.FAILS)',
                        os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')],
                       env=dict(os.environ, PK_UNITLOG='off'), capture_output=True, text=True)
    assert r.stdout.split() == ['0', '0'], r.stdout + r.stderr


if __name__ == '__main__':
    for k, f in list(globals().items()):
        if k.startswith('test_'):
            f(); print('ok', k)
