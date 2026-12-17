#!/usr/bin/env python3
"""Follow-up work for new store rows (11-01): one pass reads the rows added since the last pass and hands them to each
rule, which queues pool units (pk/tasks.py).  Rules are small and independent; a plugin adds its own with @rule.

  python3 pk/tasks.py repeat _react --every 60 --prio high -- python3 -m pk.react      keep it running (once)
  python3 -m pk.react hold | release          a hold keeps experiments isolated: rows that arrive during it get no
                                              follow-ups, ever (release does not catch up).  For one experiment
                                              instead: rows tagged react:hold are skipped (`pk.py try --hold`)

Cursor per rule: runs/tasks/react.json (a new rule starts at the current end of the store, without a backlog).
"""
from __future__ import annotations
import fcntl, json, os, sys
from .store import Store
from . import tasks, unitlog

CURSOR = os.path.join(tasks.DIR, 'react.json')
HOLD = os.path.join(tasks.DIR, 'react.hold')
SUCCEEDS = {'level': 'converge'}   # 11-15: a rule that replaces another starts at its cursor (no rows missed at the swap)
HOLD_TAG = '"react:hold"'  # a row tagged react:hold never gets follow-ups (one experiment held, the rest live; 11-02)
FILL_TAG = '"pool:fill"'   # a row stored by a `fill` unit gets follow-ups only as a store best (12-17; near rows did not pay)
PK_DIR = os.path.dirname(tasks.HERE)
MAX_ROWS = 5000          # rows per rule per pass; the rest wait for the next pass
RULES = {}


def rule(name):
    def deco(f):
        RULES[name] = f
        return f
    return deco


@rule('level')
def _level(st, ids):
    """rows near the best whose level (store status) is below the policy's target -> pool units that raise them
    (pk/level.py; 11-14, replaces the 'converge' rule: one rule for every source of rows, no per-source code)"""
    from . import level
    cfg = level.config()
    k = level.queue(st, ids, cfg)
    level.maybe_update(cfg)                    # inclusion probabilities from the unit log, at most every decay.every_h
    return k


@rule('nearmiss')
def _nearmiss(st, ids):
    from . import nearmiss as NM
    pub = {n: r['s'] for n, r in st.frontier().items()}
    return NM.enqueue(st, NM.scan(st.db, pub.get, ids=ids), note='react')


def wanted(db, pid, tags):
    """does this new row get follow-ups: not held, and a row of run-to-dry work (tag pool:fill) only while it is the best"""
    if HOLD_TAG in tags:
        return False
    if FILL_TAG not in tags:
        return True
    n, s = db.execute('SELECT n, s FROM packing WHERE id=?', (pid,)).fetchone()
    b = db.execute("SELECT min(s) FROM packing WHERE n=? AND status!='infeasible' AND pen<=1e-9", (n,)).fetchone()[0]
    return b is not None and s <= b + 1e-9


def run_pass():
    """-> rows handed to rules"""
    from . import stages  # noqa: F401  (loads plugins: their rules)
    st = Store()
    end = st.db.execute('SELECT MAX(id) FROM packing').fetchone()[0]
    cur = json.load(open(CURSOR)) if os.path.exists(CURSOR) else {}
    held, rows = os.path.exists(HOLD), 0
    for name, f in RULES.items():
        c = cur.get(name, cur.get(SUCCEEDS.get(name), end))   # a new rule starts at the end, or where the rule it replaces stood
        R = st.db.execute('SELECT id, tags FROM packing WHERE id>? ORDER BY id LIMIT ?', (c, MAX_ROWS)).fetchall()
        ids = [i for i, t in R if wanted(st.db, i, t)]        # held experiments and near rows of `fill` work skipped
        if ids and not held:
            with unitlog.decision(f'react.{name}', src='react', trig=f'rule:{name}:{ids[0]}-{ids[-1]}', par=ids[:200],
                                  info=dict(rows=len(ids))) as d:          # 11-14: one decision row per rule firing
                k = f(st, ids)
                d.out(st='ok' if k else 'none', info=dict(rows=len(ids), queued=k if isinstance(k, (int, float)) else str(k)[:200]))
            print(f'{name}: {len(ids)} rows -> {k}', flush=True)
            rows += len(ids)
        cur[name] = R[-1][0] if R else c
        with open(CURSOR + '.tmp', 'w') as o:          # per rule: a failing rule does not repeat the others
            json.dump(cur, o)
        os.replace(CURSOR + '.tmp', CURSOR)
    return rows


def main():
    a = sys.argv[1:]
    if a == ['hold']:
        open(HOLD, 'w').close()
    elif a == ['release']:
        if os.path.exists(HOLD):
            os.remove(HOLD)
    else:
        with open(CURSOR + '.lock', 'w') as lk:
            fcntl.flock(lk, fcntl.LOCK_EX)
            sys.exit(0 if run_pass() else tasks.EX_IDLE)


if __name__ == '__main__':                     # the imported module, so plugin rules register into the same RULES
    from pk import react as _self
    _self.main()
