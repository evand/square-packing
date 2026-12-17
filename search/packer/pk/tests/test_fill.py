#!/usr/bin/env python3
"""Pool level `fill` (12-17): it sorts after `low`; a row first stored by a fill unit is tagged pool:fill and reaches the
react rules only while it is the store best; other rows are unaffected.  Scratch store and pool.
  python3 pk/tests/test_fill.py"""
import json, os, subprocess, sys, tempfile
D = tempfile.mkdtemp(prefix='fill_')
os.environ.update(PK_STORE=os.path.join(D, 's.sqlite'), PK_TASKS=os.path.join(D, 'tasks'), PK_PLUGINS='')
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')
sys.path.insert(0, ROOT)
from pk import tasks, react  # noqa: E402
from pk.store import Store  # noqa: E402

ADD = """
import sys, numpy as np
from pk.store import Store
from pk.packing import Packing
s = float(sys.argv[1])
print(Store().add(Packing(s, np.array([(0.5, 0.5, 0.0), (s - 0.5, s - 0.5, 0.0)])), source='t')[0])
"""


def store(s, camp=None):
    env = dict(os.environ)
    env.pop('PK_POOL_UNIT', None)
    if camp:
        env['PK_POOL_UNIT'] = tasks.pool_ref(camp, 1, 0.0)
    return int(subprocess.run([sys.executable, '-c', ADD, str(s)], cwd=ROOT, env=env, capture_output=True, text=True, check=True).stdout)


def main():
    os.makedirs(os.environ['PK_TASKS'], exist_ok=True)
    Store()
    db = tasks.connect()
    for c, p in (('f:x', 'fill'), ('lo', 'low')):                     # a name with a colon, as some campaigns have
        db.execute("INSERT INTO campaign(name, prio, cwd, status, t0) VALUES (?,?,?,'active',0)", (c, tasks.PRIO[p], D))
        db.execute("INSERT INTO unit(campaign, cmd, cwd, state, tq) VALUES (?,'[]',?,'pending',0)", (c, D))
    assert tasks._pick(db, 1.0)[0] == 'lo'                            # fill waits for low
    db.execute("DELETE FROM unit WHERE campaign='lo'")
    assert tasks._pick(db, 1.0)[0] == 'f:x'
    plain, low, near, best = store(3.0), store(2.9, 'lo'), store(2.95, 'f:x'), store(2.8, 'f:x')
    q = Store().db
    T = {i: t for i, t in q.execute('SELECT id, tags FROM packing')}
    assert [('pool:fill' in json.loads(T[i])) for i in (plain, low, near, best)] == [False, False, True, True], T
    assert [react.wanted(q, i, T[i]) for i in (plain, low, near, best)] == [True, True, False, True]
    assert not react.wanted(q, plain, '["react:hold"]')
    print('fill: ok')


if __name__ == '__main__':
    main()
