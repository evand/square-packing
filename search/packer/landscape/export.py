#!/usr/bin/env python3
"""Pack the explainer data into one JSON (v2, 10-11).

  python3 landscape/export.py [--out ../../site/www/data/landscape110.json]      (run from packer/, after mapdata.py,
                                                                                  layout.py and the tour2 build)
Inputs (runs/landscape110/):
  map/minima.json, map/fpD.npy   certified minima below 11 (store snapshot), display orientation, tilt counts (mapdata.py)
  map/layout.json                map coordinates (layout.py)
  tour2/reps.json, cycle.json    tour v2 (tour2_prep.py, build.py barrier / cycle), display orientation
  settle/*.json                  settling runs (settle.py)
Census rows: S (16 digits), tilted (= 110 - axis), counts [larger band, smaller band, axis, junction, other], island (fp
cluster at 0.02, ranked by best side), flat (exact flat motions), xy (map), sq.  Forces: tour stops with a v1 exactsolve
report (forces.py on the v1 file, mapped to the display orientation by the stop's v1 symmetry).
Coordinates are integers: x, y in 1e-4 units, theta in 1e-2 degrees.  Sides as strings.

v3 (12-19):  python3 landscape/export.py --map runs/landscape110/v3/map --tour3
  --map: census from that dir (mapdata.py --extra: certified + numerically verified minima; rows get cert 1 / 0);
  --index-map: census rebuilt after the tour (v3 deduplicated, 12-20): where each tour3 stop's minimum sits now.
  --tour3: tour v2 plus the detour of tour3.py (runs/landscape110/tour3/{reps,detour}.json) inserted where the v2 tour
  reaches the detour's bridge stop; stops are tour3's reps (v2 reps first, same indices);
  --forces-of SIDE_PREFIX EXACT_BASE: a contact-force figure for a census minimum that is no tour stop (EXACT_BASE: the
  exactsolve output without its extension, solved from the stored packing), drawn in the census display orientation.
  examples: the packings of EXAMPLES (census minima by side prefix, or store ids above 11), drawn in the box symmetry
  closest to the best mirrored V by fingerprint."""
import argparse, glob, json, math, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__)); PK = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, PK)
import numpy as np
from scipy.sparse.csgraph import connected_components

RUN = os.path.join(PK, 'runs/landscape110')
SITE = os.path.join(PK, '..', '..', 'site', 'www', 'data', 'landscape110.json')


def enc_rad(sq):
    out = []
    for x, y, t in sq:
        out += [round(x * 1e4), round(y * 1e4), round(math.degrees(t) * 100)]
    return out


def nflat(st):
    m = re.search(r'modulo (\d+)', st or '') or re.search(r'PSD with (\d+) zero', st or '')
    return int(m.group(1)) if m else 0


def tsym_pt(x, y, g, s):
    """box symmetry (transpose, flip y, flip x) on a point, as mapdata.sym."""
    t, fy, fx = g
    if t: x, y = y, x
    if fy: y = s - y
    if fx: x = s - x
    return x, y


def tsym_ang(th, g):
    t, fy, fx = g
    if t: th = math.pi / 2 - th
    if fy: th = -th
    if fx: th = -th
    return th


# name -> census side prefix (a minimum on the page) or store id (packings above 11, not in the census)
EXAMPLES = dict(
    record='10.99456612750', mirrored='10.99678339663',            # the best of each structure (turned V, mirrored V)
    twin_a='10.99797351446', twin_b=(4040628, 'twin_a'),                        # one side, two packings (a loose pocket)
    eq_a='10.99917623518', eq_b=(4086660, 'eq_a'),                  # one side, two pocket fillings (one minimum since 12-20)
    step='10.9991933618', spur='10.99921703144',                   # stepped arm; 51 tilted
    alt_split=71579, alt_bridge=153700, alt_single=58278)           # above 11: other layouts


def examples(M, census):
    from pk.store import Store
    from pk import fingerprint as fp
    from mapdata import sym, SYMS
    st = Store(); out = {}
    rec = census[next(i for i, m in enumerate(M) if m['S'].startswith(EXAMPLES['mirrored']))]   # orientation of the page
    dq = lambda r: np.array(r['sq'], float).reshape(-1, 3) / [1e4, 1e4, 100]
    R0 = fp.image(float(rec['S']), dq(rec))
    for name, v in EXAMPLES.items():
        if isinstance(v, str):
            pre, _, k = v.partition('#')
            hits = [i for i, m in enumerate(M) if m['S'].startswith(pre)]
            i = hits[int(k or 0)]; r = census[i]
            out[name] = dict(S=r['S'], census_index=i, sq=r['sq'], store_id=M[i].get('pid'), cert=r['cert'], counts=r['counts'])
        else:
            v, ref = v if isinstance(v, tuple) else (v, None)
            Rf = fp.image(float(out[ref]['S']), dq(out[ref])) if ref else R0
            s, c = st.db.execute("SELECT s, coords FROM packing WHERE id=? AND n=110 AND status!='infeasible' AND (pen IS NULL OR pen<=1e-9)", (v,)).fetchone()
            X = np.frombuffer(c, '<f8').reshape(-1, 3)
            g = min(SYMS, key=lambda e: np.abs(fp.image(s, sym(X, s, *e)) - Rf).sum())
            q = sym(X, s, *g)
            from mapdata import family
            out[name] = dict(S=f'{s:.15f}', census_index=None, store_id=v, cert=0, counts=[int(x) for x in family(q)],
                             sq=[v_ for x, y, th in q for v_ in (round(x * 1e4), round(y * 1e4), round(th * 100))])
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--out', default=SITE); ap.add_argument('--no-forces', action='store_true')
    ap.add_argument('--map', default=f'{RUN}/map'); ap.add_argument('--tour3', action='store_true')
    ap.add_argument('--loop-at', type=int, default=3, help='--tour3 without a bridge: mirrored-V legs (from the record) before the loop')
    ap.add_argument('--forces-of', nargs=2, action='append', default=[], metavar=('SIDE_PREFIX', 'EXACT_BASE'))
    ap.add_argument('--index-map', help='JSON {v3 census index: index in --map}: tour3 stops (v3_index) in a rebuilt census')
    a = ap.parse_args()
    MAP = a.map if os.path.isabs(a.map) else os.path.join(PK, a.map)
    M = json.load(open(f'{MAP}/minima.json')); D = np.load(f'{MAP}/fpD.npy'); L = json.load(open(f'{MAP}/layout.json'))
    S = np.array([float(m['S']) for m in M]); assert len(L['xy']) == len(M)
    k, lab = connected_components(D < .02, directed=False)
    rank = {c: r for r, c in enumerate(sorted(set(lab), key=lambda c: S[lab == c].min()))}
    from pk.store import Store
    st = Store(); status = {r[0]: r[1] for r in st.db.execute("SELECT key, status FROM minimum WHERE n = 110")}
    census = [dict(S=m['S'], tilted=110 - int(m['fam'][2]), counts=[int(v) for v in m['fam']], island=rank[lab[i]],
                   flat=nflat(status.get(m['key'])) if m['key'] else (nflat(m['status']) if m.get('status') else None),
                   cert=int(m.get('cls', 'certified') == 'certified'),
                   xy=[round(v, 4) for v in L['xy'][i]], sq=m['sq']) for i, m in enumerate(M)]
    # ---- tour v2 (+ v3 detour)
    R = json.load(open(f'{RUN}/tour3/reps.json' if a.tour3 else f'{RUN}/tour2/reps.json')); cyc = json.load(open(f'{RUN}/tour2/cycle.json'))
    if a.map != f'{RUN}/map':                          # census indices of the stops in this census (by side)
        by = {}
        for i, m in enumerate(M):
            by.setdefault(m['S'][:13], []).append(i)
        for r in R:
            if 'v3_index' in r:
                r['census_index'] = json.load(open(a.index_map))[str(r['v3_index'])] if a.index_map else r['v3_index']
            else:
                h = by[r['S'][:13]]; assert len(h) == 1, r['S']; r['census_index'] = h[0]
    stops = [dict(S=r['S'], census_index=r['census_index'], tilted=r['tilted'], island=rank[lab[r['census_index']]]) for r in R]
    # one copy per minimum: tour stops are drawn everywhere (census, map, tour) from the tour's own file; copies of a
    # minimum can differ by flat motions / slack (up to ~0.5 at 110), which would show as a jump between sections
    seen = set()
    for r in R:
        if r['census_index'] in seen:                  # two stops on one minimum (a rebuilt census merged them): first wins
            continue
        seen.add(r['census_index'])
        Lr = [l.split() for l in open(os.path.join(PK, r['path']))]
        n = int(Lr[0][0]); census[r['census_index']]['sq'] = [round(float(v) * f) for l in Lr[1:n + 1] for v, f in zip(l[:3], (1e4, 1e4, 100))]
    legs = [dict(i=l['i'], j=l['j'], ok=l.get('ok'), s=l.get('s'), frames=[[round(s_, 6), enc_rad(q)] for s_, q in l.get('frames', [])])
            for l in cyc['legs']]
    detour = None
    if a.tour3:
        dt = json.load(open(f'{RUN}/tour3/detour.json'))
        dl = [dict(i=l['i'], j=l['j'], ok=l.get('ok'), s=l.get('s'), detour=1, frames=[[round(s_, 6), enc_rad(q)] for s_, q in l.get('frames', [])])
              for l in dt['legs']]
        if dt['bridge'] is not None:
            at = next(k for k, l in enumerate(legs) if l['i'] == dt['bridge'])
        else:                                          # standalone loop (no bridge connects): the cycle starts at the
            r0 = int(np.argmin([float(r['S']) for r in R]))            # record, the loop comes after LOOP_AT legs,
            k0 = next(k for k, l in enumerate(legs) if l['i'] == r0)   # with a cut (no path) on either side
            legs = legs[k0:] + legs[:k0]; at = a.loop_at
        legs = legs[:at] + dl + legs[at:]
        detour = dict(bridge=dt['bridge'], first=at, n=len(dl))
    # ---- forces (tour stops with a v1 exactsolve report)
    forces_out = []
    if not a.no_forces:
        import forces
        v1 = {r['S'][:13]: r['path'] for r in json.load(open(f'{RUN}/reps.json'))}
        for idx in cyc['tour']:
            r = R[idx]; p = v1.get(r['S'][:13]); g = r.get('v1_sym')
            if not p or g is None:
                continue
            f = forces.forces(os.path.join(PK, p) if not os.path.isabs(p) else p); s = f['S']
            sq = [(*tsym_pt(x, y, g, s), tsym_ang(t, g)) for x, y, t in f['sq']]
            cts = [[c[0], c[1], c[2], *[round(v * 1e4) for v in tsym_pt(c[3], c[4], g, s)], round(c[5], 5)] for c in f['contacts']]
            forces_out.append(dict(S=r['S'], stop=idx, sq=enc_rad(sq), free=f['free'], flat=f['flat'], contacts=cts))
        for pre, base in a.forces_of:
            i = next(i for i, m in enumerate(M) if m['S'].startswith(pre)); g = M[i]['g']
            f = forces.forces((base if os.path.isabs(base) else os.path.join(PK, base)) + '.txt'); s = f['S']
            sq = [(*tsym_pt(x, y, g, s), tsym_ang(t, g)) for x, y, t in f['sq']]
            cts = [[c[0], c[1], c[2], *[round(v * 1e4) for v in tsym_pt(c[3], c[4], g, s)], round(c[5], 5)] for c in f['contacts']]
            forces_out.append(dict(S=M[i]['S'], stop=None, sq=enc_rad(sq), free=f['free'], flat=f['flat'], contacts=cts))
        forces_out.sort(key=lambda d: float(d['S']))
    # ---- settle (unchanged runs)
    settle = []
    for fn in sorted(glob.glob(f'{RUN}/settle/*.json')):
        d = json.load(open(fn)); tr = d['traj']
        if len(tr) > 160:
            idx = sorted(set(np.linspace(0, len(tr) - 1, 160).round().astype(int).tolist())); tr = [tr[i] for i in idx]
        settle.append(dict(kind=d['kind'], seed=d['seed'], sigma=d.get('sigma'), s_final=d['s_final'], jammed=d['jammed'],
                           frames=[[s_, enc_rad(q)] for s_, q in tr]))
    out = dict(n=110, snapshot=dict(minima=len(census), **(dict(date=__import__('time').strftime('%Y-%m-%d')) if a.map != f'{RUN}/map' else dict(store_sha=__import__('hashlib').sha256(open(os.path.join(PK, 'runs', 'store.sqlite'), 'rb').read()).hexdigest()[:12])), layout=dict((k_, L[k_]) for k_ in ('p', 'k', 'min_dist', 'spread', 'seed'))),
               census=census, stops=stops, tour=cyc['tour'], legs=legs, detour=detour, forces=forces_out, settle=settle,
               examples=examples(M, census) if a.map != f'{RUN}/map' else {})
    out['snapshot'].update(certified=sum(r['cert'] for r in census), islands=len(set(r['island'] for r in census)),
                           families=len(set(tuple(r['counts']) for r in census)))
    json.dump(out, open(a.out, 'w'), separators=(',', ':'))
    print(a.out, os.path.getsize(a.out) // 1024, 'KB;', len(census), 'census,', len(stops), 'stops,', len(legs), 'legs,',
          len(forces_out), 'force figures,', len(settle), 'settle')


if __name__ == '__main__':
    main()
