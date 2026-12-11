"""Exact, exactly symmetric form of a regularized display view: the view's coordinates as elements of the record's
number field K, with the view's container symmetry as identities in K.  Output in minpoly.py's format (checked by
verify_exact.py); the symmetry is checked separately by verify_sym.py.

Inputs: the regularizer's poster JSON (search/regularize/reg.py; key `packing`: S and [x, y, theta_deg] strings with
~50 digits, `symmetry`: the quarter turns k = 1..3 it imposed) and a minpoly.py output of the same packing (gives K =
Q[t]/f, t* and S in K).

Method (minpoly.py's, with the view's incidences and symmetry rows instead of exactsolve's contacts).
* Angle classes: every square of the view must be axis-parallel or at +-theta* mod 90 deg (theta* = 2 atan t*) to
  1e-40; u = 0 or +-t.  No free squares: rattlers get their view angle, which the regularizer put in a class.
* Equations: every incidence tight at the view point (corner on a side line, within the side's closed extent, or
  corner on a wall; |g| < 1e-40), plus the symmetry rows x_sigma(i) = S - y_i, y_sigma(i) = x_i (quarter turn about
  the box centre; sigma = the nearest image, to 1e-40); with the angles fixed every row is affine in the centres and S
  over Q(t).  Sparse elimination over Q(t) (minpoly.eliminate); the rows left without a pivot must be 0 mod f.
* Flat directions (variables without a pivot) are pinned at small-denominator rationals near the view (the symmetry
  rows carry the pin to the whole orbit, so the symmetry stays exact); each pin is reported.
* Back-substitution in K; every row (incidences and symmetry rows) is checked to be 0 in K, and S must equal the
  input form's S in K.

  python3 symview.py VIEW.json BASE.minpoly.json OUT.minpoly.json
"""
import sys, json, time
from fractions import Fraction
from mpmath import mp, mpf
import flint
import minpoly as M

Q = flint.fmpq_poly


def simple_rational(x, tol, maxden=10 ** 6):
    """The rational of smallest denominator within tol of x (mpf)."""
    for q in range(1, maxden):
        p = int(mp.nint(x * q))
        if abs(x - mpf(p) / q) <= tol:
            return Fraction(p, q)
    return M.frac_near(x, 30)


def run(view_path, base_path, out_path, tight=mpf(10) ** -40):
    t0 = time.time()
    log = lambda *a: print(*a, file=sys.stderr)
    mp.dps = 60
    V = json.load(open(view_path))
    B = json.load(open(base_path))
    P = V['packing']
    S0 = mpf(P['S'])
    X = [mpf(r[0]) for r in P['sq']]
    Y = [mpf(r[1]) for r in P['sq']]
    TH = [mpf(r[2]) for r in P['sq']]
    n = len(X)
    assert n == B['n'], 'view and exact form have different n'
    quarter = V.get('symmetry') or []
    assert set(quarter) >= {1}, 'the view has no quarter-turn symmetry'

    # field and t*
    f = Q([int(c) for c in B['field']['f']])
    ta, tb = (Fraction(x) for x in B['field']['t_interval'])
    fv = lambda x: sum(Fraction(int(c)) * x ** i for i, c in enumerate(B['field']['f']))
    assert fv(ta) * fv(tb) < 0
    tstar = mp.findroot(lambda x: M.ev_poly(f, x), mpf(B['field']['t_approx']))
    assert mpf(ta.numerator) / ta.denominator <= tstar <= mpf(tb.numerator) / tb.denominator
    th_star = 2 * mp.atan(tstar) * 180 / mp.pi                     # degrees, in (-45, 45]
    S_base = Q([flint.fmpq(Fraction(x).numerator, Fraction(x).denominator) for x in B['S']['in_K']])
    assert abs(M.ev_poly(S_base, tstar) - S0) < tight, "the view's S is not the exact form's S*"

    # angle classes: u = 0 (axis) or u = sg * t
    M.R = M.Ring(1)
    tv = [tstar]
    ut = M.RF(M.R.gens[0])
    memb = []
    for i in range(n):
        r = TH[i] - 90 * mp.floor(TH[i] / 90)
        if r > 45:
            r -= 90
        if abs(r) < tight:
            k, sg = 0, 1
        elif abs(r - th_star) < tight:
            k, sg = 1, 1
        elif abs(r + th_star) < tight:
            k, sg = 1, -1
        else:
            raise RuntimeError(f'square {i}: angle {mp.nstr(TH[i], 20)} in no class of K')
        memb.append((k, sg, int(mp.nint((TH[i] - r) / 90)) % 4))
    one = M.RF(M.R.one)
    d = one + ut * ut
    cls_cs = {0: (M.RF.c(1), M.RF.c(0)), 1: ((one - ut * ut) / d, (M.RF.c(2) * ut) / d)}
    Cs, Ss = {}, {}
    for i, (k, sg, m) in enumerate(memb):
        c, s = cls_cs[k]
        Cs[i], Ss[i] = M.rot90(c, s if sg > 0 else -s, m)
    Cm = [mp.cos(th * mp.pi / 180) for th in TH]
    Sm = [mp.sin(th * mp.pi / 180) for th in TH]

    # tight incidences at the view point
    eqs = [c for _, c in M.near_incidences(list(range(n)), X, Y, Cm, Sm, S0, tight, set())]
    nW = sum(1 for c in eqs if c[0] == 'W')
    log(f'n = {n}: {sum(1 for q in memb if q[0] == 0)} axis, {sum(1 for q in memb if q[0] == 1)} tilted; '
        f'{len(eqs)} tight incidences ({nW} on walls)')

    # quarter turn (x, y) -> (S - y, x): sigma by nearest image
    sigma = []
    for i in range(n):
        ix, iy = S0 - Y[i], X[i]
        e, j = min((abs(ix - X[j]) + abs(iy - Y[j]), j) for j in range(n))
        if e > tight:
            raise RuntimeError(f'square {i}: no image under the quarter turn (nearest {j} at {mp.nstr(e, 3)})')
        if memb[j][:2] != memb[i][:2] and not (memb[i][0] == memb[j][0] == 0):
            raise RuntimeError(f'square {i} -> {j}: angle class not preserved')
        sigma.append(j)
    assert sorted(sigma) == list(range(n)), 'quarter turn is not a permutation'
    orbits, seen = [], set()
    for i in range(n):
        if i not in seen:
            o, j = [], i
            while j not in seen:
                seen.add(j)
                o.append(j)
                j = sigma[j]
            orbits.append(o)
    log(f'  quarter turn: {len(orbits)} orbits, sizes {sorted({len(o) for o in orbits})} '
        f'({sum(1 for o in orbits if len(o) == 4)} of 4, {sum(1 for o in orbits if len(o) == 1)} fixed)')

    half = M.RF.c(Fraction(1, 2))
    Sv = M.Lin.var('S')

    def build(pins):
        Xs = {i: M.Lin(k=M.RF.c(pins[f'x{i}'])) if f'x{i}' in pins else M.Lin.var(f'x{i}') for i in range(n)}
        Ys = {i: M.Lin(k=M.RF.c(pins[f'y{i}'])) if f'y{i}' in pins else M.Lin.var(f'y{i}') for i in range(n)}
        rows = [M.contact_expr(c, Xs, Ys, Cs, Ss, Sv, half) for c in eqs]
        srows = []
        for i in range(n):
            j = sigma[i]
            srows.append((('sym', 'x', i, j), Xs[j] - (Sv - Ys[i])))
            srows.append((('sym', 'y', i, j), Ys[j] - Xs[i]))
        return rows + [r for _, r in srows], list(eqs) + [c for c, _ in srows]

    allv = {f'{a}{i}' for i in range(n) for a in 'xy'} | {'S'}
    pins = {}
    while True:
        rows, labels = build(pins)
        piv_rows, leftover = M.eliminate(rows, tv)
        freev = sorted((allv - set(pins)) - {v for v, _ in piv_rows}, key=lambda v: (v[0], int(v[1:]) if v != 'S' else -1))
        if not freev:
            break
        if 'S' in freev:
            raise RuntimeError('S not fixed by the view incidences')
        # pin one free variable (the first), at the simplest rational near the view, and eliminate again
        v = freev[0]
        x = (X if v[0] == 'x' else Y)[int(v[1:])]
        pins[v] = simple_rational(x, mpf(10) ** -12)
        log(f'  flat direction: {len(freev)} free variables ({freev[:6]}...); pinned {v} = {pins[v]} '
            f'(view {mp.nstr(x, 20)})')
    log(f'  elimination: {len(piv_rows)} pivots, {len(leftover)} rows without a pivot; {len(pins)} pins')

    # rows left over must vanish mod f
    for r in leftover:
        for a in list(r.c.values()) + [r.k]:
            if not a.zero() and not (a.n % f).is_zero():
                raise RuntimeError('a leftover row does not vanish in K: the view incidences are not consistent in K')
    Kf = M.K(f, [M.T])
    val = {}
    for v, pr in reversed(piv_rows):
        acc = Kf.rf(pr.k)
        for w, a in pr.c.items():
            if w != v:
                acc = Kf.red(acc + Kf.rf(a) * val[w])
        val[v] = Kf.red(-acc * Kf.inv(Kf.rf(pr.c[v])))
    for v, q in pins.items():
        val[v] = Q([flint.fmpq(q.numerator, q.denominator)])
    for c, r in zip(labels, rows):
        acc = Kf.rf(r.k)
        for w, a in r.c.items():
            acc = Kf.red(acc + Kf.rf(a) * val[w])
        if not acc.is_zero():
            raise RuntimeError(f'row {c} not satisfied in K')
    if not (val['S'] - S_base).is_zero():
        raise RuntimeError('S from the view incidences differs from the exact form S in K')
    # agreement with the view's digits
    dev = max(abs(M.ev_poly(val[f'{a}{i}'], tstar) - (X if a == 'x' else Y)[i]) for i in range(n) for a in 'xy')
    log(f'  max |coordinate in K at t* - view| = {mp.nstr(dev, 3)}')
    if dev > tight:
        raise RuntimeError('exact configuration does not match the view')

    def kstr(p):
        return [str(Fraction(int(x.p), int(x.q))) for x in p.coeffs()] or ['0']
    out = {
        'n': n, 'name': out_path.split('/')[-1].replace('.minpoly.json', ''),
        'field': B['field'], 'S': B['S'],
        'classes': [{'theta_deg': '0.0', 'u': ['0']}, {'theta_deg': mp.nstr(th_star, 40), 'u': ['0', '1']}],
        'stationary': False,
        'squares': [],
        'pins': {v: str(q) for v, q in pins.items()},
        'equations': [list(c) for c in eqs],
        'symmetry': {'map': '(x, y) -> (S - y, x)', 'sigma': sigma,
                     'orbits': [len(o) for o in orbits]},
        'source': {'view': view_path, 'exact_form': base_path},
        'stats': {'n_sys': n, 'n_free': 0, 'n_classes_tilted': 1, 'field_degree': f.degree(), 'n_classes_free': 1,
                  'S_degree': len(B['S']['poly']) - 1, 'n_incidences': len(eqs), 'n_pins': len(pins),
                  'seconds': None},
    }
    for i, (k, sg, m) in enumerate(memb):
        out['squares'].append({'x': kstr(val[f'x{i}']), 'y': kstr(val[f'y{i}']), 'm': m,
                               'u': ['0'] if k == 0 else (['0', '1'] if sg > 0 else ['0', '-1'])})
    out['stats']['seconds'] = round(time.time() - t0, 2)
    log(f'  done in {out["stats"]["seconds"]} s -> {out_path}')
    with open(out_path, 'w') as fh:
        json.dump(out, fh)
    return out


if __name__ == '__main__':
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    run(*sys.argv[1:])
