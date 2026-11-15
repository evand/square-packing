"""Paired criteria report over the unit log (11-14): the paired testing default for perturbation and polish moves.

For arms that share parents within a campaign (one campaign, one parent pool), per arm on the shared parents only:
units, CPU-h, below-parent rate, mean share of the parent's gap closed (a failed or worse output counts 0), distinct
near-best hits (1e-4 side of the n's best at the unit's start, distinct from parent and best, counted once per
(n, side to 1e-7)), and new bests by more than 1e-6 side (counted once per (n, side to 1e-6)), with bootstrap
intervals over parents.  Restricted to n <= 1000 by default.  Same-n units only for below / gap closed; cross-n
units enter near hits and wins (at their landing n).

  python3 -m pk.unitlog_report [FILES ...] [--since ISO] [--nmax 1000] [--min-units 50] [--top 20] [--boot 400]
  (no FILES: the live unit log, runs/unitlog/*.jsonl)
"""
from __future__ import annotations
import collections, datetime, hashlib, math, random

from . import unitlog as UL


def arm_label(r):
    a = str(r.get('arm'))
    p = r.get('prm') or {}
    if isinstance(p, dict) and p.get('arm') and r.get('src') == 'try':
        a = f"{p['arm']}:{a}"
    return a if len(a) <= 48 else a[:36] + '..' + hashlib.sha1(a.encode()).hexdigest()[:6]


def campaign_key(r):
    c = r.get('campaign') or r.get('run') or r.get('did') or '?'
    return c


def load(rows, nmax=1000, since=None):
    """unit rows with a store parent and its side -> {campaign: {parent: [unit tuples]}}"""
    t0 = datetime.datetime.fromisoformat(since).timestamp() if since else None
    C = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in rows:
        if r.get('lvl') != 'unit':
            continue
        n, n0, par = r.get('n'), r.get('n0'), r.get('par') or []
        if n is None or n > nmax or not par or not isinstance(par[0], int) or r.get('s_par') is None:
            continue
        if t0 and (r.get('t1') or 0) < t0:
            continue
        C[campaign_key(r)][par[0]].append((arm_label(r), r.get('cpu') or 0.0, n, n0, r.get('s_par'), r.get('s'),
                                           r.get('s_best')))
    return C


def contrib(P):
    """per (parent, arm) additive sums: units, cpu, same-n units, below, gap-closed sum and count, and the distinct near
    hits / wins first seen on that parent (so a sum over parents, and over resampled parents, counts each once)"""
    seen_near, seen_win, out = set(), set(), {}
    for p in sorted(P):
        for arm, cpu, n, n0, sp, s, sb in P[p]:
            c = out.setdefault((p, arm), [0, 0.0, 0, 0, 0.0, 0, 0, 0])
            c[0] += 1; c[1] += cpu
            if n == n0:
                c[2] += 1
                if s is not None and s < sp - UL.BELOW:
                    c[3] += 1
                if sb is not None and sp > sb + 1e-9:
                    c[5] += 1
                    if s is not None and s < sp:
                        c[4] += min(1.0, (sp - s) / (sp - sb))
            if s is not None and sb is not None:
                k = (arm, n, round(s, 7))
                if abs(s - sb) > UL.DISTINCT and (n != n0 or abs(s - sp) > UL.DISTINCT) and s <= sb + UL.NEAR[0] and k not in seen_near:
                    seen_near.add(k); c[6] += 1
                k = (arm, n, round(s, 6))
                if s < sb - UL.WIN and k not in seen_win:
                    seen_win.add(k); c[7] += 1
    return out


def summarize(C, parents, arms):
    """C: contrib(); parents: a list (with repeats for a bootstrap draw) -> per arm metrics"""
    T = {a: [0, 0.0, 0, 0, 0.0, 0, 0, 0] for a in arms}
    for p in parents:
        for a in arms:
            c = C.get((p, a))
            if c:
                t = T[a]
                for i in range(8):
                    t[i] += c[i]
    out = {}
    for a, (u, cpu, same, below, gc, gcn, near, wins) in T.items():
        h = cpu / 3600
        out[a] = dict(units=u, cpuh=h, below=below / same if same else None, gc=gc / gcn if gcn else None, near=near,
                      wins=wins, near_h=near / h if h else None, wins_h=wins / h if h else None)
    return out


def metrics(units):
    """units: [(arm, cpu, n, n0, s_par, s, s_best)] (one pseudo-parent) -> per arm dict"""
    C = contrib({0: units})
    return summarize(C, [0], {a for a, *_ in units})


def paired(byp, min_arms=2):
    """keep parents tried by >= min_arms arms; arms present on >= 5 such parents"""
    P = {p: u for p, u in byp.items() if len({x[0] for x in u}) >= min_arms}
    cnt = collections.Counter(a for u in P.values() for a in {x[0] for x in u})
    keep = {a for a, k in cnt.items() if k >= 5}
    P = {p: [x for x in u if x[0] in keep] for p, u in P.items()}
    return {p: u for p, u in P.items() if len({x[0] for x in u}) >= min_arms}, keep


def boot(P, arms, B=400, seed=1114, keys=('below', 'gc', 'near_h', 'wins_h'), C=None):
    C = C or contrib(P)
    rng = random.Random(seed); ps = list(P); res = collections.defaultdict(lambda: collections.defaultdict(list))
    for _ in range(B):
        m = summarize(C, [rng.choice(ps) for _ in ps], arms)
        for a in arms:
            for k in keys:
                v = m[a].get(k)
                if v is not None:
                    res[a][k].append(v)
    ci = {}
    for a in arms:
        ci[a] = {}
        for k in keys:
            v = sorted(res[a][k])
            ci[a][k] = (v[int(0.05 * len(v))], v[min(len(v) - 1, int(0.95 * len(v)))]) if len(v) >= 20 else None
    return ci


def fmt(x, ci=None, f='{:.3f}'):
    if x is None:
        return '-'
    s = f.format(x)
    return s + (f" [{f.format(ci[0])}, {f.format(ci[1])}]" if ci else '')


def report(rows, nmax=1000, since=None, min_units=50, top=20, B=400):
    C = load(rows, nmax, since)
    out = [f'# Paired criteria report (unit log; n <= {nmax}' + (f', since {since}' if since else '') + ')', '',
           'Per campaign: arms on shared parents only.  below = P(child < parent - 1e-7), gc = mean share of the parent\'s gap',
           'to the n\'s best closed (failures 0), near / wins = distinct near-best hits (1e-4) and new bests (> 1e-6 side), also',
           'per CPU-h; [90 % bootstrap over parents].', '']
    cands = []
    for c, byp in C.items():
        P, arms = paired(byp)
        nu = sum(len(u) for u in P.values())
        if len(arms) >= 2 and nu >= min_units:
            cands.append((nu, c, P, arms))
    cands.sort(reverse=True)
    for nu, c, P, arms in cands[:top]:
        Cc = contrib(P); m = summarize(Cc, list(P), arms); ci = boot(P, arms, B, C=Cc)
        out += [f'## {c}: {len(P)} shared parents, {nu} units', '',
                '| arm | units | CPU-h | below | gap closed | near (/CPU-h) | wins > 1e-6 (/CPU-h) |', '|---|---|---|---|---|---|---|']
        for a in sorted(arms, key=lambda a: -m[a]['units']):
            x = m[a]
            out.append(f"| {a} | {x['units']} | {x['cpuh']:.2f} | {fmt(x['below'], ci[a]['below'])} | {fmt(x['gc'], ci[a]['gc'])} | "
                       f"{x['near']} ({fmt(x['near_h'], ci[a]['near_h'], '{:.1f}')}) | {x['wins']} ({fmt(x['wins_h'], ci[a]['wins_h'], '{:.2f}')}) |")
        out.append('')
    out.append(f'{len(cands)} campaigns with >= 2 arms on shared parents and >= {min_units} units; shown: {min(top, len(cands))}.')
    return '\n'.join(out)


def main(argv=None):
    import argparse, itertools
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('files', nargs='*')
    ap.add_argument('--since'); ap.add_argument('--nmax', type=int, default=1000)
    ap.add_argument('--min-units', type=int, default=50); ap.add_argument('--top', type=int, default=20)
    ap.add_argument('--boot', type=int, default=400)
    a = ap.parse_args(argv)
    rows = itertools.chain.from_iterable(UL.read(path=f) for f in a.files) if a.files else UL.read()
    print(report(rows, a.nmax, a.since, a.min_units, a.top, a.boot))


if __name__ == '__main__':
    main()
