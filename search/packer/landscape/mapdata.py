#!/usr/bin/env python3
"""Connectivity-map data for the s(110) explainer (10-11): certified minima below 11 from the store (`minimum` table;
weak / unresolved left out until re-certified), junction-aware role counts, all-pairs fingerprint distance.

  python3 landscape/mapdata.py [--out runs/landscape110/map]      (run from packer/; ~15 s)
  python3 landscape/mapdata.py --out runs/landscape110/v3/map --extra runs/landscape110/v3/extra.json   (census v3, 12-19)
  python3 landscape/mapdata.py --out runs/landscape110/v4/map --extra runs/landscape110/v4/extra.json --root 10.99678339663   (v4, 12-23)

--extra: further minima that are not exactsolve-certified (numerically verified: a deterministic polish returns them
unchanged), JSON list of {S, sq (x, y, theta deg), s_coords, store_id[, cls]}; written with the entry's cls
('certified' when exactsolve has certified it since, see README "v3, deduplicated"), default 'numerical'.
--root: side prefix of the minimum whose stored orientation the display orientations start from (default: the smallest
side).  The tours are drawn in the orientation of the minimum they start at, so a rebuilt census keeps that root.

Writes minima.json (key, S, family, display orientation g = (transpose, flip y, flip x) applied to the stored
packing, packing in 1e-4 / 1e-2 deg ints) and fpD.npy (n x n, pk.fingerprint distance)."""
import argparse, collections, json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import numpy as np
from pk.store import Store, RANK
from pk import fingerprint as fp
from explore import roles_j


SYMS = [(t, fy, fx) for t in (0, 1) for fy in (0, 1) for fx in (0, 1)]


def sym(sq, s, t, fy, fx):
    """Apply a box symmetry to (x, y, theta deg): transpose, then flip y, then flip x."""
    sq = np.asarray(sq, float); x, y, th = sq[:, 0].copy(), sq[:, 1].copy(), sq[:, 2].copy()
    if t: x, y, th = y, x, 90 - th
    if fy: y, th = s - y, -th
    if fx: x, th = s - x, -th
    return np.c_[x, y, th % 90]


def orient_tree(M, D, root):
    """Display orientation: root as stored; then along the minimum spanning tree of D (Prim from root), each minimum gets
    the box symmetry whose fingerprint image is closest to its already-oriented tree parent.  Neighbours agree; tilt
    counts play no part (so squares flipping grid <-> band cannot flip the orientation).  Returns list of syms."""
    n = len(M); g = [None] * n; g[root] = (0, 0, 0)
    ims = [[fp.image(m['s'], sym(m['sq'], m['s'], *e)) for e in SYMS] for m in M]
    done = np.zeros(n, bool); done[root] = True
    best = D[root].copy(); par = np.full(n, root)
    for _ in range(n - 1):
        j = int(np.argmin(np.where(done, np.inf, best)))
        P = ims[par[j]][SYMS.index(g[par[j]])]
        g[j] = SYMS[int(np.argmin([np.abs(im - P).sum() for im in ims[j]]))]
        done[j] = True
        upd = (~done) & (D[j] < best); best[upd] = D[j][upd]; par[upd] = j
    return g


def family(sq):
    L, B, A, J, O = roles_j(sq)
    return (max(L, B), min(L, B), A, J, O)          # bands swap under the diagonal reflection


def load(n=110, k=11, cls=('certified',)):
    st = Store()
    best = {}
    for pid, s, status, pen in st.db.execute('SELECT id, s, status, pen FROM packing WHERE n=? AND s<?', (n, k)):
        key = f'{s:.9f}'; c = (-RANK.get(status, 0), pen or 0.0, pid)
        if key not in best or c < best[key]:
            best[key] = c
    cp = collections.defaultdict(list)
    for sk, mk in st.db.execute('SELECT side_key, min_key FROM copy WHERE n=?', (n,)):
        cp[mk].append(sk)
    out = []
    q = f"SELECT key, S, cls, pid FROM minimum WHERE n=? AND cls IN ({','.join('?' * len(cls))})"
    for r in st.db.execute(q, (n, *cls)):
        if float(r['S']) >= k:
            continue
        pid = r['pid'] or min((best[sk] for sk in cp[r['key']] if sk in best), default=(0, 0, None))[2]
        if pid is None:
            print('no packing for', r['key'], file=sys.stderr); continue
        s, coords = st.db.execute('SELECT s, coords FROM packing WHERE id=?', (pid,)).fetchone()
        sq = np.frombuffer(coords, dtype=np.float64).reshape(-1, 3)
        out.append(dict(key=r['key'], S=r['S'], cls=r['cls'], pid=pid, s=s, sq=sq))
    out.sort(key=lambda m: float(m['S']))
    return out


def load_extra(path):
    from pk.packing import Packing
    out = []
    for e in json.load(open(path)):
        sq = np.asarray(e['sq'], float)
        pen = Packing(float(e['s_coords']), sq).max_pen()
        assert pen <= 1e-9, (e['S'], pen)
        out.append(dict(key=None, S=e['S'], cls=e.get('cls', 'numerical'), pid=e.get('store_id'), s=float(e['s_coords']), sq=sq,
                        status=e.get('status')))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default=os.path.join(os.path.dirname(HERE), 'runs/landscape110/map'))
    ap.add_argument('--extra', help='JSON list of further (numerically verified) minima, see the docstring')
    ap.add_argument('--root', help='side prefix of the display-orientation root (default: the smallest side)')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    M = load()
    if a.extra:
        M = sorted(M + load_extra(a.extra), key=lambda m: float(m['S']))
    n = len(M); t = time.time()
    I = np.stack([fp.image(m['s'], m['sq']) for m in M]).reshape(n, -1)
    SY = np.stack([fp.syms(fp.image(m['s'], m['sq'])).reshape(8, -1) for m in M])
    D = np.empty((n, n))
    for i in range(n):
        D[i] = np.abs(SY[None, i] - I[:, None]).sum(-1).min(-1) / 110
    D = np.minimum(D, D.T); np.fill_diagonal(D, 0)
    np.save(f'{a.out}/fpD.npy', D)
    roots = [i for i, m in enumerate(M) if m['S'].startswith(a.root)] if a.root else [int(np.argmin([float(m['S']) for m in M]))]
    assert len(roots) == 1, (a.root, len(roots))
    G = orient_tree(M, D, roots[0])
    for m, e in zip(M, G):
        m['sq'] = sym(m['sq'], m['s'], *e); m['g'] = e
    json.dump([dict(key=m['key'], S=m['S'][:16], pid=m['pid'], cls=m['cls'], fam=family(m['sq']), g=m['g'],
                    **(dict(status=m['status']) if m.get('status') else {}),
                    sq=[v for x, y, th in m['sq'] for v in (round(x * 1e4), round(y * 1e4), round(th * 100))])
               for m in M], open(f'{a.out}/minima.json', 'w'), separators=(',', ':'))
    print(f'{n} minima ({sum(m["cls"] == "certified" for m in M)} certified), distances in {time.time() - t:.0f} s -> {a.out}')


if __name__ == '__main__':
    main()
