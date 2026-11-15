"""Adapters from the existing logs to the unit log schema (pk/unitlog.py), read-only (11-14).

The event loop, `pk.py try` and every `Store.record` caller already write one move-log row per application
(store `expansion`), and event-loop units are rows of events.sqlite `unit`.  These are mapped, not duplicated: the live
writers stay as they are, and readers (backfill, reports) see them as unit-log rows through this module.

  expansion row        -> lvl 'unit', uid 'x<expansion id>', did 'e:<campaign>:<unit id>' for event-loop rows
                          (the claim), arm = the move / chain, n0 = expansion.n (the parent's n), n = the landing n
                          (the event unit's n; else the child's n; for `pk try` n0 + params.dn; else unknown:
                          n_unknown), par = [parent id], prm = params,
                          prop = _w / _den when the scorer logged them, st from best_s / params.error
  event unit, with pid -> lvl 'decision' (the claim of (parent, move, target n)), uid 'e:<campaign>:<id>'
  event unit, pid NULL -> lvl 'unit' (a source build or refresh): par = info.parent + info.donors (store ids), n0 None
                          (from scratch) unless a parent is given; cid = the parent-table row it added

Why event units can look as if their parents do not resolve ("58 % of event units' parent ids
missing"): those units are source builds and refreshes (cond '_source'), whose pid is NULL by design; their inputs
are in info (`parent`, `donors`).  Every non-NULL unit pid resolves to a store row (measured 11-14: 159,128 of
159,128), and so does every expansion parent and child.

  python3 -m pk.unitlog_adapt OUT.jsonl.gz [--since ISO] [--store PATH] [--events PATH]
"""
from __future__ import annotations
import bisect, collections, datetime, gzip, json, math, os, re, sys
import sqlite3

from . import unitlog as UL

FEAS = "status!='infeasible' AND (pen IS NULL OR pen<=1e-9)"
RUN_EV = re.compile(r'^runs/events/([^/]+)/u(\d+)$')


def ro(path):
    return sqlite3.connect(f'file:{os.path.abspath(path)}?mode=ro', uri=True, timeout=120)


def epoch(iso):
    try:
        return datetime.datetime.fromisoformat(iso).timestamp()
    except Exception:
        return None


class Best:
    """running best feasible side per n from the store's packing.added: best(n, t) = min side added before t"""

    def __init__(self, st, ns=None):
        self.h = {}
        q = f'SELECT n, s, added FROM packing WHERE {FEAS}' + (f" AND n IN ({','.join(map(str, ns))})" if ns else '')
        by = collections.defaultdict(list)
        for n, s, a in st.execute(q):
            by[n].append((a, s))
        for n, v in by.items():
            v.sort()
            m, mins = math.inf, []
            for _, s in v:
                m = min(m, s); mins.append(m)
            self.h[n] = ([a for a, _ in v], mins)

    def at(self, n, iso):
        """best side at n among rows added strictly before iso (None if none)"""
        t, m = self.h.get(n, ([], []))
        j = bisect.bisect_left(t, iso)
        return m[j - 1] if j else None


def src_of(run):
    run = run or ''
    if run.startswith('runs/events/'):
        return 'events'
    if run.startswith('try:'):
        return 'try'
    return 'record:' + (run.split('/')[1] if run.startswith('runs/') and '/' in run else run.split(':')[0])[:24]


def expansion_rows(st, ev=None, since=None, best=None, info=None):
    """store expansion rows (the move log) -> unit-log rows.  ev: events db for landing n / campaign; best: Best"""
    units = {}
    if ev is not None:
        for i, c, n in ev.execute('SELECT id, campaign, n FROM unit WHERE pid IS NOT NULL'):
            units[i] = (c, n)
    q = ('SELECT e.id, e.packing, e.n, e.mechanism, e.params, e.run, e.cpu_s, e.best_s, e.added, e.child, p.s, c.n '
         'FROM expansion e LEFT JOIN packing p ON p.id = e.packing LEFT JOIN packing c ON c.id = e.child')
    a = []
    if since:
        q += ' WHERE e.added >= ?'; a.append(since)
    for eid, pid, n0, mech, params, run, cpu, bs, added, child, s_par, n_child in st.execute(q, a):
        try:
            prm = json.loads(params) if params else {}
        except Exception:
            prm = {'_unparsed': params[:200]}
        if not isinstance(prm, dict):
            prm = {'_value': prm}
        m = RUN_EV.match(run or '')
        did = camp = None; n = n_child
        if m:
            camp, uid = m.group(1), int(m.group(2))
            did = f'e:{camp}:{uid}'
            if uid in units:
                n = units[uid][1]
        elif run and run.startswith('try:'):
            camp = 'try-' + run[4:]
        if n is None and run and run.startswith('try:'):
            n = n0 + int(prm.get('dn') or 0)                  # pk try logs dn (non-zero) with every application
        elif n is None and not m:
            n = None                                          # another Store.record caller, no child: landing n unknown
        n = n if n is not None or not m else n0
        if 'error' in prm:
            stt = 'exception'
        elif bs is None:
            stt = 'diverged'
        else:
            stt = 'ok'
        w, den = prm.get('_w'), prm.get('_den')
        prop = w / den if isinstance(w, (int, float)) and isinstance(den, (int, float)) and den else None
        sb = best.at(n, added) if best is not None and n is not None else None
        r = dict(v=UL.V, uid=f'x{eid}', lvl='unit', did=did, src=src_of(run), campaign=camp, run=run,
                 trig=f'campaign:{camp}' if camp else None, arm=mech, t1=epoch(added), cpu=cpu, n0=n0, n=n,
                 par=[pid], pn=[n0], s_par=s_par, s_best=sb, prm=prm, n_unknown=True if n is None else None, seed=prm.get('seed'), prop=prop,
                 st=stt, s=bs, cid=child, rep=None)
        r['fl'] = UL.flags(bs, s_par, sb, same_n=n == n0)
        yield {k: v for k, v in r.items() if v is not None}


def event_unit_rows(ev, since_t=None, best=None, st=None):
    """events.sqlite units -> claim decisions (pid set) and source build units (pid NULL)"""
    kids = collections.defaultdict(list)
    for c, pid, unit, n, s in ev.execute('SELECT campaign, pid, unit, n, s FROM parent WHERE unit IS NOT NULL'):
        kids[(c, unit)].append(pid)
    q = ('SELECT id, campaign, cond, pid, n0, n, move, seed, status, started, ended, cpu, wall, apps, wins, gain, best_s, '
         'util, options, info FROM unit WHERE status NOT IN (\'running\', \'claimed\')')
    a = []
    if since_t:
        q += ' AND started >= ?'; a.append(since_t)
    for (i, c, cond, pid, n0, n, mv, seed, stt, t0, t1, cpu, wall, apps, wins, gain, bs, util, opts, info) in ev.execute(q, a):
        try:
            inf = json.loads(info) if info else {}
        except Exception:
            inf = {}
        uid = f'e:{c}:{i}'
        iso = datetime.datetime.fromtimestamp(t0).isoformat(timespec='seconds') if t0 else None
        sb = best.at(n, iso) if best is not None and n is not None and iso else None
        status = {'done': 'ok' if bs is not None else 'none', 'error': 'exception', 'lost': 'timeout'}.get(stt, stt)
        if pid is not None:
            r = dict(uid=uid, lvl='decision', src='events', campaign=c, trig=f'campaign:{c}', arm=mv, n0=n0, n=n, par=[pid],
                     pn=[n0], seed=seed, cpu=cpu, wall=wall, t0=t0, t1=t1, st=status, s=bs, s_best=sb,
                     bud=dict(apps=apps), info=dict(cond=cond, wins=wins, gain=gain, util=util, options=opts,
                                                    scorer=(inf.get('scorer') if isinstance(inf, dict) else None)))
        else:
            par = ([inf['parent']] if isinstance(inf.get('parent'), int) else []) + \
                  [d for d in (inf.get('donors') if isinstance(inf.get('donors'), list) else []) if isinstance(d, int)]
            kind = 'refresh' if 'refresh' in inf else 'build'
            ch = kids.get((c, i), [])
            r = dict(uid=uid, lvl='unit', src='events', campaign=c, trig=f'campaign:{c}', arm=f'{mv}:{kind}', n=n,
                     par=par or None, seed=seed, cpu=cpu, wall=wall, t0=t0, t1=t1, st=status if kind == 'build' else 'ok',
                     s=bs, s_best=sb, cid=ch[0] if ch else None,
                     prm=dict(inf.get('prm') or {}, version=inf.get('version'), variant=inf.get('variant')) if kind == 'build' else None,
                     info=dict(cond=cond, refresh=inf.get('refresh')) if kind == 'refresh' else dict(cond=cond))
            if bs is not None:
                r['fl'] = UL.flags(bs, None, sb, same_n=False)
        r['v'] = UL.V
        yield {k: v for k, v in r.items() if v is not None}


def main(argv=None):
    import argparse
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ap = argparse.ArgumentParser(description='write the move log and event units as unit-log rows (read-only on the dbs)')
    ap.add_argument('out')
    ap.add_argument('--since', default='2026-10-27')
    ap.add_argument('--store', default=os.path.join(here, 'runs', 'store.sqlite'))
    ap.add_argument('--events', default=os.path.join(here, 'runs', 'events.sqlite'))
    a = ap.parse_args(argv)
    st, ev = ro(a.store), ro(a.events) if os.path.exists(a.events) else None
    best = Best(st)
    k = collections.Counter()
    with gzip.open(a.out, 'wt') as fo:
        for r in expansion_rows(st, ev, a.since, best):
            fo.write(json.dumps(r, separators=(',', ':')) + '\n'); k['expansion'] += 1
        if ev is not None:
            for r in event_unit_rows(ev, epoch(a.since), best):
                fo.write(json.dumps(r, separators=(',', ':')) + '\n'); k['event_' + r['lvl']] += 1
    print(dict(k))


if __name__ == '__main__':
    main()
