#!/usr/bin/env python3
"""Tour v3 (12-19): a detour through the second structure below 11 (single-sign "turned-V" minima), added to the
tour v2 cycle (runs/landscape110/tour2/, unchanged and still exported as is).

  python3 landscape/tour3.py prep                 stops: v2 reps + turned-V stops from census v3 (map/minima.json)
  python3 landscape/tour3.py barrier [--frame 1]  pool units (pk.tasks.Executor): turned-turned pairs + bridges
  python3 landscape/tour3.py cycle                detour = closed tour over {bridge stop X} + turned stops; leg frames

Turned-V stops: the best minimum of every turned-V island (fp cut 0.02) with >= MIN_ISL minima, plus the motifs in
MOTIFS (by side prefix).  They keep census v3's display orientation (tree propagation inside the turned-V set) and get
one extra box symmetry, the one whose square matching to the record is cheapest, so the bridge legs start aligned.
Bridges: every turned stop to the BRIDGE v2 stops nearest the turned set by fingerprint distance.
barrier / leg: build.py's _barrier (bisection on the box side, 2e-4) and _leg (frames at the barrier side).
Output runs/landscape110/tour3/: reps.json (v2 reps + new), barriers.json, detour.json."""
import argparse, glob, json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); PK = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, PK)
import numpy as np
from scipy.sparse.csgraph import connected_components

RUN = os.path.join(PK, 'runs/landscape110')
V2, V3, OUT = f'{RUN}/tour2', f'{RUN}/v3/map', f'{RUN}/tour3'
MIN_ISL, BRIDGE = 5, 6
MOTIFS = ('10.99797351446',      # best turned-V minimum (48 tilted)
          '10.99919336187',      # stepped (dislocated) left arm
          '10.99921703144',      # 51 tilted: the most tilted squares below 11
          '10.99917623518')      # two minima, one side (both kept: prefix matches two census rows)


def turned(m):
    return m['fam'][1] == 0


def write_txt(path, s, sq_deg):
    with open(path, 'w') as o:
        o.write(f'110 {float(s)!r}\n')
        for x, y, t in sq_deg:
            o.write(f'{float(x)!r} {float(y)!r} {float(t)!r}\n')


def cmd_prep(a):
    import morph
    from mapdata import sym, SYMS
    M = json.load(open(f'{V3}/minima.json')); D = np.load(f'{V3}/fpD.npy')
    S = np.array([float(m['S']) for m in M])
    k, lab = connected_components(D < .02, directed=False)
    rank = {c: r for r, c in enumerate(sorted(set(lab), key=lambda c: S[lab == c].min()))}
    T = [i for i, m in enumerate(M) if turned(m)]
    pick = set()
    for c in set(lab[T]):
        mem = [i for i in T if lab[i] == c]
        if len(mem) >= MIN_ISL:
            pick.add(min(mem, key=lambda i: S[i]))
    for p in MOTIFS:
        pick |= {i for i in T if M[i]['S'].startswith(p)}
    pick = sorted(pick, key=lambda i: S[i])
    R2 = json.load(open(f'{V2}/reps.json'))
    rec = morph.load(os.path.join(PK, R2[0]['path']))
    dec = lambda m: np.array(m['sq'], float).reshape(-1, 3) / [1e4, 1e4, 100]
    best = pick[0]; sb = float(M[best]['S'])
    def cost(g):
        q = sym(dec(M[best]), sb, *g)
        return morph.match(rec, (sb, [(x, y, math.radians(t)) for x, y, t in q]))[1]
    g = min(SYMS, key=cost)
    print('turned-V stops', len(pick), '; extra symmetry', g, f'(match cost {cost(g):.1f} vs {cost((0, 0, 0)):.1f} as is)')
    os.makedirs(f'{OUT}/reps', exist_ok=True)
    reps = [dict(r) for r in R2]
    for i in pick:
        m = M[i]; s = float(m['S']); q = sym(dec(m), s, *g)
        # census coordinates are rounded to 1e-4 for the page; the stop file needs the exact packing
        p = f'runs/landscape110/tour3/reps/t{m["S"][:13]}_{i}.txt'
        reps.append(dict(S=m['S'], v3_index=i, path=p, src='v3-turned', island=rank[lab[i]], tilted=110 - m['fam'][2],
                         pid=m['pid'], cls=m['cls'], g=list(g)))
    json.dump(dict(reps=reps, g=list(g), pick=pick), open(f'{OUT}/prep.json', 'w'), indent=0)
    return reps


def exact_coords(a):
    """stop files from the full-precision packings (store row or extra.json), in census v3 display orientation + g."""
    from mapdata import sym, load, load_extra
    P = json.load(open(f'{OUT}/prep.json')); g = tuple(P['g'])
    M = json.load(open(f'{V3}/minima.json'))
    full = {m['S'][:16]: m for m in load() + load_extra(f'{RUN}/v3/extra.json')}
    for r in P['reps']:
        if r.get('src') != 'v3-turned':
            continue
        m = M[r['v3_index']]; f = full[m['S'][:16]]
        q = sym(sym(f['sq'], f['s'], *m['g']), f['s'], *g)
        write_txt(os.path.join(PK, r['path']), f['s'], q)
    json.dump(P['reps'], open(f'{OUT}/reps.json', 'w'), indent=0)
    print('wrote', sum(r.get('src') == 'v3-turned' for r in P['reps']), 'stop files;', len(P['reps']), 'reps')


def pairs():
    R = json.load(open(f'{OUT}/reps.json'))
    new = [k for k, r in enumerate(R) if r.get('src') == 'v3-turned']
    M = json.load(open(f'{V3}/minima.json')); D = np.load(f'{V3}/fpD.npy')
    idx3 = {m['S'][:13]: i for i, m in enumerate(M)}
    cyc = json.load(open(f'{V2}/cycle.json'))
    old = [k for k in cyc['tour']]
    dmin = {k: min(D[idx3[R[k]['S'][:13]], R[j]['v3_index']] for j in new) for k in old if R[k]['S'][:13] in idx3}
    br = sorted(dmin, key=dmin.get)[:BRIDGE]
    P = [(i, j) for a_, i in enumerate(new) for j in new[a_ + 1:]] + [(b, j) for b in br for j in new]
    return R, P, br


def _barrier_cap(job):
    """build._barrier with the expansion search capped at hmax instead of 0.32 (bridges between the two structures)."""
    import build, morph
    i, j, pa, pb, frame, hmax = job
    A, B = morph.load(pa), morph.load(pb)
    if frame:
        A, B = build.tframe(A), build.tframe(B)
    perm = morph.match2(A, B); base = max(A[0], B[0])
    lo, hi, h = base, None, 0.01
    while h <= hmax * 1.0001:
        if morph.walk_carrot(base + h, A, B, perm)[0]:
            hi = base + h; break
        lo = base + h; h *= 2
    if hi is None:
        return dict(i=i, j=j, s=None, frame=frame, hmax=hmax)
    while hi - lo > max(2e-4, (hi - base) * 2e-3):
        mid = (lo + hi) / 2
        if morph.walk_carrot(mid, A, B, perm)[0]:
            hi = mid
        else:
            lo = mid
    return dict(i=i, j=j, s=hi, lo=lo, base=base, frame=frame, hmax=hmax)


def cmd_barrier(a):
    import build
    from pk.tasks import Executor
    R, P, br = pairs()
    fn = f'{OUT}/{a.outfile}'
    have = json.load(open(fn)) if os.path.exists(fn) else []
    old = [b for f in sorted(glob.glob(f'{OUT}/barriers*.json')) if f != fn for b in json.load(open(f))]
    done = {(b['i'], b['j'], b.get('frame', 0), b.get('hmax', .32)) for b in have + old}
    if a.pairs:
        P = [tuple(p) for p in json.load(open(a.pairs))]
    jobs = [(i, j, os.path.join(PK, R[i]['path']), os.path.join(PK, R[j]['path']), a.frame) + ((a.hmax,) if a.hmax else ())
            for i, j in P if (i, j, a.frame, a.hmax or .32) not in done]
    print(f'{len(P)} pairs (bridge stops {br}), {len(jobs)} to run, frame {a.frame}', flush=True)
    with Executor('landscape110-tour3', prio=a.prio, timeout=3600) as ex:
        futs = [ex.submit(_barrier_cap if a.hmax else build._barrier, j) for j in jobs]
        for f, j in zip(futs, jobs):
            try:
                r = f.result()
            except Exception as e:                       # timeout or crash: recorded as not connected
                r = dict(i=j[0], j=j[1], s=None, frame=a.frame, err=repr(e)[:120])
            have.append(dict(r, S_i=R[r['i']]['S'], S_j=R[r['j']]['S']))
            json.dump(have, open(fn, 'w'), indent=0)
    ok = [b for b in have if b['s'] is not None]
    print(f'{len(have)} records, {len(ok)} connect')


def cmd_cycle(a):
    import build
    from pk.tasks import Executor
    R, P, br = pairs()
    new = [k for k, r in enumerate(R) if r.get('src') == 'v3-turned']
    best = {}
    for b in [b for f in sorted(glob.glob(f'{OUT}/barriers*.json')) for b in json.load(open(f))]:
        if b['s'] is None:
            continue
        key = tuple(sorted((b['i'], b['j'])))
        if key not in best or b['s'] < best[key]['s']:
            best[key] = b
    Sx = lambda k: float(R[k]['S'])
    W = lambda i, j: best[tuple(sorted((i, j)))]['s'] - max(Sx(i), Sx(j)) if tuple(sorted((i, j))) in best else 10.0
    X = min(br, key=lambda b: min(W(b, j) for j in new))
    if min(W(X, j) for j in new) >= 10:
        X = None                                       # no bridge connects: the turned-V loop stands alone
    nodes = ([X] if X is not None else []) + new
    Wm = np.array([[0 if i == j else W(i, j) for j in nodes] for i in nodes])
    keep = [k for k in range(len(nodes)) if (Wm[k] < 10).sum() >= 3 or (k == 0 and X is not None)]    # self + >= 2 connections
    if a.order:                                        # explicit closed walk (stops may repeat), e.g. through a cut vertex
        t = json.loads(a.order); X = None
    else:
        t = build.tour(Wm[np.ix_(keep, keep)])
        t = [nodes[keep[k]] for k in t]
    if not a.order:
        z = t.index(X if X is not None else min(t, key=Sx)); t = t[z:] + t[:z]     # start at the bridge stop / the best stop
    legs = [(t[k], t[(k + 1) % len(t)]) for k in range(len(t))]
    print('bridge stop', X, X is not None and R[X]['S'], '; detour', t, '; excess', [round(W(i, j), 4) for i, j in legs])
    dropped = [R[k]['S'] for k in new if k not in t]
    if dropped:
        print('left out (fewer than 2 connections):', dropped)
    jobs = []
    for i, j in legs:
        b = best[tuple(sorted((i, j)))]
        flip = (b['i'], b['j']) != (i, j)
        if b.get('rev'):
            flip = not flip
        jobs.append((os.path.join(PK, R[i]['path']), os.path.join(PK, R[j]['path']), float(b['s']), flip, b.get('frame', 0)))
    with Executor('landscape110-tour3', prio=a.prio, timeout=3600) as ex:
        res = list(ex.map(build._leg, jobs))
    out = [dict(i=i, j=j, s_barrier=float(best[tuple(sorted((i, j)))]['s']), **(r or dict(ok=False))) for (i, j), r in zip(legs, res)]
    for l in out:
        print(l['i'], l['j'], 'ok' if l.get('ok') else 'FAILED', len(l.get('frames', [])))
    json.dump(dict(bridge=X, tour=t, legs=out, dropped=dropped), open(f'{OUT}/detour.json', 'w'))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['prep', 'barrier', 'cycle'])
    ap.add_argument('--frame', type=int, default=0); ap.add_argument('--pairs'); ap.add_argument('--prio', default='normal')
    ap.add_argument('--order', help='cycle: JSON list, the closed walk over rep indices (stops may repeat)')
    ap.add_argument('--outfile', default='barriers.json', help='barrier: results file in the tour3 dir (cycle reads barriers*.json)')
    ap.add_argument('--hmax', type=float, help='barrier: cap on the expansion search (default 0.32, build._barrier)')
    a = ap.parse_args()
    if a.cmd == 'prep':
        cmd_prep(a); exact_coords(a)
    else:
        {'barrier': cmd_barrier, 'cycle': cmd_cycle}[a.cmd](a)
