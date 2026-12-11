"""Independent exact check that an exact form (NAME.minpoly.json, minpoly.py's format) is invariant under the quarter
turn about the box centre, rho(x, y) = (S - y, x): standard library only (fractions, arithmetic in Q[t] mod f).

Claim checked: there is a permutation sigma of the squares with, for every square i, as identities in K = Q[t]/f
  x_sigma(i) = S - y_i,   y_sigma(i) = x_i,   (c, s)_sigma(i) = R^k R (c, s)_i for some k (R = rotation by 90 deg),
so rho maps square i onto square sigma(i) (a unit square is its own image under a quarter turn about its centre) and
the configuration onto itself; then also under rho^2 and rho^3.  The identities hold at every root of f, so at t*.
sigma is found here from the coordinates (exact lookup of the image centre); nothing else in the file is used
(the file's own `symmetry` entry is ignored).  S is the file's S.in_K, the value verify_exact.py checks.

  python3 verify_sym.py NAME.minpoly.json [...]
"""
import sys, json, gzip
from fractions import Fraction as F


def trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def padd(a, b, sb=1):
    r = [F(0)] * max(len(a), len(b))
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += sb * x
    return trim(r)


def pmul(a, b):
    if not a or not b:
        return []
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return trim(r)


def pmod(a, f):
    a = trim(a)
    d, lc = len(f) - 1, f[-1]
    while len(a) - 1 >= d:
        q, s = a[-1] / lc, len(a) - 1 - d
        for i, c in enumerate(f):
            a[s + i] -= q * c
        a = trim(a)
    return a


def check(path):
    D = json.load(gzip.open(path, 'rt') if path.endswith('.gz') else open(path))
    f = [F(x) for x in D['field']['f']]
    assert len(trim(f)) >= 2, 'field polynomial of degree < 1'
    red = lambda p: tuple(pmod([F(x) for x in p], f))
    n = D['n']
    S = red(D['S']['in_K'])
    X = [red(q['x']) for q in D['squares']]
    Y = [red(q['y']) for q in D['squares']]
    assert len(X) == n
    # direction (c, s) of each square as (num_c, num_s, den) in K: c = (1-u^2)/(1+u^2), s = 2u/(1+u^2), then R^m
    CS = []
    for q in D['squares']:
        u = [F(x) for x in q['u']]
        u2 = pmul(u, u)
        c, s, d = padd([F(1)], u2, -1), pmul([F(2)], u), padd([F(1)], u2)
        for _ in range(q['m'] % 4):
            c, s = [-x for x in s], c
        CS.append((c, s, d))
    where = {}
    for i in range(n):
        key = (X[i], Y[i])
        assert key not in where, f'squares {where[key]} and {i} have the same centre'
        where[key] = i
    sigma = []
    for i in range(n):
        img = (tuple(pmod(padd(list(S), list(Y[i]), -1), f)), X[i])
        if img not in where:
            raise AssertionError(f'square {i}: its image centre (S - y, x) is not a centre of the configuration')
        j = where[img]
        # direction: (c_j, s_j) = R^k (c_i, s_i) for some k, i.e. c_j d_i = C_k d_j and s_j d_i = S_k d_j in K
        ci, si, di = CS[i]
        cj, sj, dj = CS[j]
        ok = False
        c, s = ci, si
        for _ in range(4):
            if not pmod(padd(pmul(cj, di), pmul(c, dj), -1), f) and not pmod(padd(pmul(sj, di), pmul(s, dj), -1), f):
                ok = True
                break
            c, s = [-x for x in s], c
        if not ok:
            raise AssertionError(f'square {i} -> {j}: directions differ by a non-multiple of 90 deg')
        sigma.append(j)
    assert sorted(sigma) == list(range(n)), 'not a permutation'
    sizes, seen = {}, set()
    for i in range(n):
        if i in seen:
            continue
        k, j = 0, i
        while j not in seen:
            seen.add(j)
            j = sigma[j]
            k += 1
        sizes[k] = sizes.get(k, 0) + 1
    orb = ', '.join(f'{c} of size {k}' for k, c in sorted(sizes.items(), reverse=True))
    print(f'{path}: SYMMETRIC.  n = {n}: invariant under the quarter turn (x, y) -> (S - y, x) about the box centre, '
          f'exactly in K (field degree {len(f) - 1}); orbits: {orb}')
    return sigma


if __name__ == '__main__':
    bad = 0
    for pth in sys.argv[1:]:
        try:
            check(pth)
        except AssertionError as ex:
            bad += 1
            print(f'{pth}: NOT VERIFIED: {ex}')
    sys.exit(1 if bad else 0)
