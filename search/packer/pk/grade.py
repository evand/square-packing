"""Grade a build at a fixed count (12-06): the one call that turns any set of squares into the number a result is
judged by, the side after one cheap relax with exactly n squares.

`grade` is for constructors, edits and screens whose output has the wrong count or overlaps: it never refuses a
count mismatch, it fixes the count at n (a surplus is trimmed, a deficit placed with overlap allowed) and measures the
side.  A count shortfall at a fixed side is not a result: it is the input's property (`natural_count`), reported last.

    from pk.grade import grade, grade_many, grade_table, keep
    g = grade(S, squares, n, S_ref=None, seed=0)        # one build, a few to ~20 CPU-s (fq relaxes)
    g['side'], g['feasible'], g['gap_ref'], g['place_pen'], g['natural_count']
    rows = grade_many([dict(S=S, squares=X, n=n, label='a'), ...], name='mygrade', prio='normal')   # over the pool
    grade_table(rows, ref_side=best_side, board=None)   # label | side | gap ref | gap board | overlap at ref | input count
    keep(g, 'runs/x/builds.jsonl')                      # an off-design or overlapping build, kept with its grade

Steps of `grade(S, squares, n)`:
  1. count: input count m.  m > n: drop m - n squares one at a time, the most overlapping first (total SAT depth
     against the others and the walls of the box S), then the least loaded (fewest touching neighbours; ties by seed).
     m < n: place n - m squares in the box S with overlap allowed (placer `place`, default pk.fill's best-of-K over the
     whole box, K = 64).  `added` / `dropped` count them.
  2. measure before the relax: `place_pen` (= `max_overlap`, max SAT depth over pairs and walls) and `place_ov`
     (total depth).
  3. one cheap relax at fixed count n (`relax`, a chain; default CHEAP, gentle: the harder HARD moves held records by
     up to tens of 1e-4) -> `side` (None when no feasible packing came back; `why` says what happened) and
     `feasible`.  When the placement is already feasible, relax.settle runs too and the feasible input itself is a
     candidate: the grade is the least side of the three, `path` = 'relax' | 'settle' | 'input' says which, so a
     feasible input at count n never grades above its own side.  Cost: a few CPU-s on a feasible input; on heavily
     overlapping inputs CHEAP is slower than HARD (12-06: ~19 s vs ~3 s at n = 303).
  4. with S_ref: `gap_ref` = side - S_ref, and `ov_at_ref` = dict(S, max, sum): the overlap when the n squares (the
     relaxed packing, else the placed one) are scaled into a box of side S_ref.  A description of the build at the
     target side, not its grade.
Also returned: `n`, `S` (input box), `natural_count`, `cpu` (CPU-s incl. fq), `packing` (relaxed Packing, else the
placed one), `placed` (Packing before the relax), `input` (the input as a Packing), `relax`, `seed`, `place`.

Placers (extension point): PLACERS maps a name to fn(S, X, m, rng) -> X with m squares appended (overlap allowed, box
S unchanged).  A plugin registers a better one with @pk.grade.placer('name') and passes place='name'; the default
stays 'bestofK'.  Test: pk/tests/test_grade.py.
"""
from __future__ import annotations
import fcntl, json, math, os, random, sys, time
import numpy as np

from .packing import Packing

CHEAP = 'relax.round(r0=0.02) | relax.settle'   # default: gentle round + SLP descent
HARD = 'relax.round.15c.p5'            # pk.py try's control chain; moves held records by up to tens of 1e-4 (12-06:
                                       # best:340 graded +37.8e-4 above its own side), so not the default
SETTLE = 'relax.settle'                # the gentle path, always run on a feasible placement (grade never worse)
FEAS = 1e-9                            # = pk.stages.FEAS_PEN (the store's bar)
TOUCH = 1e-3                           # a neighbour within this gap counts as a contact (trim's load)

PLACERS: dict = {}


def placer(name):
    """register fn(S, X, m, rng) -> X (m squares appended, overlap allowed) as grade placer `name`"""
    def deco(f):
        PLACERS[name] = f
        return f
    return deco


@placer('bestofK')
def _place_bestofk(S, X, m, rng, K=64):
    from . import fill as FL
    Y, _ = FL.fill(S, X, rng, placer='bestofK', m=m, K=K)
    return np.asarray(Y, float).reshape(-1, 3)


@placer('uniform')
def _place_uniform(S, X, m, rng):
    from . import fill as FL
    Y, _ = FL.fill(S, X, rng, placer='uniform', m=m)
    return np.asarray(Y, float).reshape(-1, 3)


# ================================================================== overlap (SAT depth, pairs and walls)

def _half(a):
    r = np.radians(np.asarray(a, float) % 90.0)
    return 0.5 * (np.abs(np.cos(r)) + np.abs(np.sin(r)))


def pair_depths(X):
    """(I, J, depth) for every pair of unit squares whose centres are within sqrt 2: depth = SAT penetration (> 0
    overlap, < 0 the gap along the best separating axis)"""
    from scipy.spatial import cKDTree
    X = np.asarray(X, float).reshape(-1, 3)
    if len(X) < 2:
        z = np.zeros(0, int)
        return z, z, np.zeros(0)
    P = np.array(sorted(cKDTree(X[:, :2]).query_pairs(math.sqrt(2) + 1e-9)), int).reshape(-1, 2)
    I, J = P[:, 0], P[:, 1]
    if not len(I):
        return I, J, np.zeros(0)
    d = X[J, :2] - X[I, :2]; ai, aj = np.radians(X[I, 2]), np.radians(X[J, 2])
    best = np.full(len(I), np.inf)
    for phi in (ai, ai + np.pi / 2, aj, aj + np.pi / 2):
        h1 = 0.5 * (np.abs(np.cos(ai - phi)) + np.abs(np.sin(ai - phi)))
        h2 = 0.5 * (np.abs(np.cos(aj - phi)) + np.abs(np.sin(aj - phi)))
        best = np.minimum(best, h1 + h2 - np.abs(d[:, 0] * np.cos(phi) + d[:, 1] * np.sin(phi)))
    return I, J, best


def wall_excess(S, X):
    """(n, 4) excess of each square past the walls x = 0, y = 0, x = S, y = S (0 = inside)"""
    X = np.asarray(X, float).reshape(-1, 3); h = _half(X[:, 2])
    return np.clip(np.c_[h - X[:, 0], h - X[:, 1], X[:, 0] + h - S, X[:, 1] + h - S], 0.0, None)


def overlap(S, X):
    """dict(max, sum, per): max SAT depth over pairs and walls (Packing.max_pen's number), total depth (pk.fill's
    packing_pen number), and each square's total depth (pairs + walls)"""
    X = np.asarray(X, float).reshape(-1, 3)
    I, J, d = pair_depths(X); W = wall_excess(S, X); dp = np.clip(d, 0.0, None)
    per = W.sum(1); np.add.at(per, I, dp); np.add.at(per, J, dp)
    mx = max(float(dp.max()) if len(dp) else 0.0, float(W.max()) if W.size else 0.0)
    return dict(max=mx, sum=float(dp.sum() + W.sum()), per=per)


# ================================================================== count fix

def trim(S, X, k, rng):
    """drop k squares, one at a time: the most overlapping (total depth, pairs + walls) first; once nothing overlaps,
    the least loaded (fewest neighbours within TOUCH); ties at random -> (kept X, dropped indices)"""
    X = np.asarray(X, float).reshape(-1, 3)
    I, J, d = pair_depths(X); dp = np.clip(d, 0.0, None); touch = (d > -TOUCH).astype(float)
    pen = wall_excess(S, X).sum(1); np.add.at(pen, I, dp); np.add.at(pen, J, dp)
    load = np.zeros(len(X)); np.add.at(load, I, touch); np.add.at(load, J, touch)
    alive = np.ones(len(X), bool); tie = np.array([rng.random() for _ in range(len(X))]); out = []
    nb = [[] for _ in range(len(X))]
    for e, (i, j) in enumerate(zip(I, J)):
        nb[i].append((j, e)); nb[j].append((i, e))
    for _ in range(k):
        idx = np.flatnonzero(alive)
        if pen[idx].max() > FEAS:
            i = idx[np.lexsort((tie[idx], -pen[idx]))[0]]
        else:
            i = idx[np.lexsort((tie[idx], load[idx]))[0]]
        alive[i] = False; out.append(int(i))
        for j, e in nb[i]:
            if alive[j]:
                pen[j] -= dp[e]; load[j] -= touch[e]
    return X[alive], out


def _cpu():
    import resource
    ch = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time() + ch.ru_utime + ch.ru_stime


def grade(S, squares, n, S_ref=None, seed=0, relax=CHEAP, place='bestofK', fq_timeout=300.0, input_count=None):
    """fix the count at n (trim a surplus, place a deficit with overlap allowed) and measure the side after one cheap
    relax: the number a build is judged by.  Never None for a count mismatch; a count shortfall is not a result (it
    comes back as natural_count, the input's property).  S: the input's box (None: the squares' bounding box);
    squares: (m, 3) rows x, y, deg, or a Packing; S_ref: a reference side (gap_ref, ov_at_ref); input_count: report
    this as natural_count instead of len(squares) (a caller that already fixed the count).  Module doc: the keys."""
    from .stages import State, run_chain, failed
    c0 = _cpu()
    if isinstance(squares, Packing):
        S = float(squares.s) if S is None else S
        squares = squares.sq
    X = np.asarray(squares, float).reshape(-1, 3).copy()
    n = int(n)
    if S is None:
        h = _half(X[:, 2]); S = float(max((X[:, 0] + h).max(), (X[:, 1] + h).max()))
    S = float(S); m0 = len(X); rng = random.Random(seed)
    g = dict(n=n, S=S, natural_count=int(m0 if input_count is None else input_count), added=0, dropped=0, seed=seed,
             relax=relax, place=place, S_ref=None if S_ref is None else float(S_ref), side=None, feasible=False,
             gap_ref=None, ov_at_ref=None, why=None, path=None, input=Packing(S, X))
    if m0 > n:
        X, dr = trim(S, X, m0 - n, rng); g['dropped'] = len(dr)
    elif m0 < n:
        Y = PLACERS[place](S, X, n - m0, rng)
        if len(Y) < n:                                     # a placer that ran out: the rest anywhere
            Y = PLACERS['uniform'](S, Y, n - len(Y), rng)
        X = Y[:n]; g['added'] = len(X) - m0
    ov = overlap(S, X)
    g.update(place_pen=ov['max'], max_overlap=ov['max'], place_ov=ov['sum'])
    P0 = Packing(S, X); g['placed'] = P0; g['packing'] = P0
    def run(chain):
        """-> (feasible Packing at n or None, why)"""
        try:
            st, log = run_chain(chain, dict(n=n, fq_timeout=float(fq_timeout)), seed, st=State(P0))
        except Exception as e:
            return None, 'relax ' + repr(e)[:160]
        p = st.p
        if failed(log):
            return None, 'relax ' + str(next((r['info'].get('failed') for r in log if r['info'].get('failed')), 'failed'))
        if p.n != n:
            return None, f'relax count {p.n}'
        if not p.max_pen() <= FEAS:
            return None, 'relax infeasible'
        return p, None
    cands = []                                            # (side, path, Packing): the best feasible one is the grade
    p, g['why'] = run(relax)
    if p is not None:
        cands.append((float(p.s), 'relax', p))
    if ov['max'] <= FEAS:                                 # a feasible placement: never worse than the gentle path
        q, why2 = run(SETTLE)
        if q is not None:
            cands.append((float(q.s), 'settle', q))
        if P0.max_pen() <= FEAS:
            cands.append((float(P0.s), 'input', P0))     # the floor: the feasible input itself
    if cands:
        s_, path, p = min(cands, key=lambda c: c[0])
        g.update(side=s_, feasible=True, packing=p, path=path, why=None)
    if S_ref is not None:
        q = g['packing']; k = float(S_ref) / float(q.s); Y = np.asarray(q.sq, float).copy(); Y[:, :2] *= k
        o = overlap(float(S_ref), Y)
        g['ov_at_ref'] = dict(S=float(S_ref), max=o['max'], sum=o['sum'])
        if g['side'] is not None:
            g['gap_ref'] = g['side'] - float(S_ref)
    g['cpu'] = round(_cpu() - c0, 2)
    return g


def _job(job):
    """one grade_many call: job dict -> grade dict (+ label and any extra keys of the job, minus the squares)"""
    kw = {k: job[k] for k in ('S', 'squares', 'n', 'S_ref', 'seed', 'relax', 'place', 'fq_timeout', 'input_count')
          if k in job}
    g = grade(**kw)
    for k, v in job.items():
        if k not in kw and k not in g:
            g[k] = v
    return g


def grade_many(jobs, name=None, prio=None, chunksize=2, timeout=None):
    """grade every job over the pool (pk.tasks.Executor: one cheap relax per job, chunksize jobs per unit) -> grade
    dicts in job order.  A job is a dict of grade's arguments (S, squares, n; optional S_ref, seed, relax, place,
    fq_timeout, input_count) plus any keys to carry through (label, design parameters).  A job that raised comes back
    as dict(job without squares, side=None, feasible=False, why=...).  Call it under `if __name__ == '__main__':`."""
    from .tasks import Executor
    jobs = [dict(j) for j in jobs]
    for j in jobs:                                         # pickle small: plain lists, not Packing objects
        if isinstance(j.get('squares'), Packing):
            p = j['squares']; j.setdefault('S', float(p.s)); j['squares'] = np.asarray(p.sq, float)
    out = []
    with Executor(name or 'grade', prio=prio) as ex:
        fs = [ex.submit(_many, jobs[i:i + chunksize]) for i in range(0, len(jobs), max(1, int(chunksize)))]
        for f, i in zip(fs, range(0, len(jobs), max(1, int(chunksize)))):
            try:
                out += f.result(timeout)
            except Exception as e:
                out += [dict({k: v for k, v in j.items() if k != 'squares'}, side=None, feasible=False,
                             why=repr(e)[:160]) for j in jobs[i:i + chunksize]]
    return out


def _many(jobs):
    out = []
    for j in jobs:
        try:
            out.append(_job(j))
        except Exception as e:
            out.append(dict({k: v for k, v in j.items() if k != 'squares'}, side=None, feasible=False, why=repr(e)[:160]))
    return out


def _at(v, n):
    if v is None:
        return None
    if isinstance(v, dict):
        return v.get(n)
    return float(v)


def grade_table(rows, ref_side=None, board=None, sort=True, out=sys.stdout):
    """print a fixed table of grade dicts (and return it as a string), columns in this order: label, side after the
    cheap relax at count n, side - ref (units of 1e-4), side - board (1e-4), max overlap with the n squares scaled into
    the ref box, input count (the natural count of the build: its property, not a result).  ref_side / board: a side,
    or a dict n -> side (None: the row's own S_ref; no board column values).  sort: by side, ungraded rows last."""
    rows = list(rows)
    if sort:
        rows.sort(key=lambda r: (r.get('side') is None, r.get('side') or 0.0))
    L = ['label', 'side (cheap relax, n)', 'side-ref e-4', 'side-board e-4', 'max ov @ref', 'input count']
    lines = [f'{L[0]:24s} {L[1]:>22s} {L[2]:>12s} {L[3]:>14s} {L[4]:>11s}  {L[5]}']
    for r in rows:
        n = r.get('n'); s = r.get('side')
        ref = _at(ref_side, n) if ref_side is not None else r.get('S_ref')
        b = _at(board, n)
        gap = lambda x: '' if s is None or x is None else f'{(s - x) * 1e4:+.2f}'
        ov = r.get('ov_at_ref')
        if ref is not None and (ov is None or abs(ov.get('S', ref) - ref) > 1e-12) and r.get('packing') is not None:
            q = r['packing']; Y = np.asarray(q.sq, float).copy(); Y[:, :2] *= ref / float(q.s)
            ov = dict(S=ref, max=overlap(ref, Y)['max'])
        side = f'{s:.6f}' if s is not None else f"none ({r.get('why') or 'not graded'})"[:22]
        nat = r.get('natural_count'); cnt = '' if nat is None else f"{nat} (n {n})" if nat != n else f'{nat}'
        lab = str(r.get('label', r.get('tag', '')))[:24]
        lines.append(f"{lab:24s} {side:>22s} {gap(ref):>12s} {gap(b):>14s} "
                     f"{'' if ov is None else format(ov['max'], '.4f'):>11s}  {cnt}")
    txt = '\n'.join(lines)
    if out is not None:
        print(txt, file=out, flush=True)
    return txt


def record(g):
    """a grade dict -> a JSON-ready row: the input build (S, squares), n, the overlap before the relax and the grade
    (side, feasible, gaps, relaxed packing when feasible); extra keys of g (label, design parameters) carried along"""
    skip = {'input', 'placed', 'packing'}
    row = {k: v for k, v in g.items() if k not in skip}
    inp = g.get('input')
    if inp is not None:
        row['S'] = float(inp.s); row['squares'] = np.asarray(inp.sq, float).round(10).tolist()
    if g.get('feasible') and g.get('packing') is not None:
        row['relaxed'] = dict(s=float(g['packing'].s), squares=np.asarray(g['packing'].sq, float).tolist())
    return json.loads(json.dumps(row, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o)))


def keep(row, path):
    """append one build to the jsonl file `path` (locked append; directories created): `row` is a grade dict (or a
    record() of one) with the build's squares, n, S, overlap and grade, so off-design and overlapping builds are kept
    with their graded numbers instead of vanishing.  No store write.  -> path"""
    if 'input' in row or 'packing' in row:
        row = record(row)
    row = dict(row, t=time.time())
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    line = json.dumps(row) + '\n'
    with open(path, 'a') as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        f.write(line); f.flush()
        fcntl.flock(f, fcntl.LOCK_UN)
    return path


def kept(path):
    """the rows keep() wrote to `path`, oldest first"""
    with open(path) as f:
        return [json.loads(l) for l in f if l.strip()]


# ================================================================== off-count chain outputs in the move log (12-06)
# When a chain applied by `pk.py try` or the event loop ends with the wrong count or an infeasible packing (a failure in
# the move log: best_s NULL), its row also gets params '_off' = dict(why 'count' | 'infeasible', count, pen: max SAT depth
# of the output as it is; cheap, always) and, after the row is written, '_graded' = dict(side, path, pen, cpu, why): the
# output graded at the target count (grade above, fq stages capped at OFFCOUNT_FQ s).  Logging only: a graded packing
# is never offered to the store from this path.  Switches (environment): PK_GRADE_OFFCOUNT=0 turns the graded relax
# off ('_off' stays), PK_GRADE_OFFCOUNT_FRAC=f grades a random fraction f, PK_GRADE_OFFCOUNT_FQ=s the fq cap per stage.
# Measured 12-06: 0.19 % of the last 7 days' applications (122 of 64,844, mean n 741) failed this way.

def _env(k, d):
    try:
        return type(d)(os.environ.get(k, d))
    except ValueError:
        return d


def off_facts(p, n):
    """dict(why, count, pen) for a chain output that is not a feasible packing at count n; None when it is one (or there
    is no output).  Cheap (one neighbour query): written into the move-log row itself"""
    if p is None:
        return None
    try:
        X = np.asarray(p.sq, float).reshape(-1, 3); pen = overlap(float(p.s), X)['max']
        if len(X) != int(n):
            return dict(why='count', count=int(len(X)), pen=round(float(pen), 6))
        if not pen <= FEAS:
            return dict(why='infeasible', count=int(len(X)), pen=round(float(pen), 6))
    except Exception as e:
        return dict(why='error', err=repr(e)[:80])
    return None


def graded_off(p, n, seed=0):
    """the off-count output p graded at count n -> small JSON dict(side, path, pen, cpu, why), or None when switched
    off / not sampled.  Never raises"""
    if _env('PK_GRADE_OFFCOUNT', '1') == '0' or random.Random(seed).random() >= _env('PK_GRADE_OFFCOUNT_FRAC', 1.0):
        return None
    try:
        g = grade(float(p.s), np.asarray(p.sq, float), int(n), seed=seed, fq_timeout=_env('PK_GRADE_OFFCOUNT_FQ', 60.0))
        return dict(n=int(n), side=g['side'], path=g['path'], pen=round(float(g['place_pen']), 6), cpu=g['cpu'], why=g['why'],
                    added=g['added'], dropped=g['dropped'])
    except Exception as e:
        return dict(side=None, why=repr(e)[:120])


def annotate_row(db, pid, run, params, extra):
    """merge `extra` into the params of the newest move-log row of parent `pid` in `run` whose params are `params` (the
    row just written).  Never raises -> True when a row was updated"""
    try:
        old = json.dumps(params)
        r = db.execute('SELECT id FROM expansion WHERE packing=? AND run=? AND params=? ORDER BY id DESC LIMIT 1',
                       (pid, run, old)).fetchone()
        if r is None:
            return False
        db.execute('UPDATE expansion SET params=? WHERE id=?', (json.dumps(dict(params, **extra)), r[0]))
        db.commit()
        return True
    except Exception:
        return False


def log_off(db, pid, run, params, p, n, seed=0):
    """after a move-log row with params['_off'] is written: grade p at n and add '_graded' to that row (logging only).
    -> CPU-s spent (0 when there was nothing to do).  Never raises"""
    if not params or '_off' not in params or p is None or params['_off'].get('why') not in ('count', 'infeasible'):
        return 0.0
    c0 = _cpu()
    try:
        gr = graded_off(p, n, seed)
        if gr is not None:
            annotate_row(db, pid, run, params, {'_graded': gr})
    except Exception:
        pass
    return _cpu() - c0


def off_summary(rows_params, ref=None, n=None):
    """(k off-count / infeasible outputs, graded gaps in score units ((side - ref) / sqrt n), sorted) from move-log
    params dicts; ref None: raw graded sides"""
    k, G = 0, []
    for P in rows_params:
        if not isinstance(P, dict) or '_off' not in P:
            continue
        k += 1
        s = (P.get('_graded') or {}).get('side')
        if s is not None:
            G.append(s if ref is None else (s - ref) / math.sqrt(n))
    return k, sorted(G)
