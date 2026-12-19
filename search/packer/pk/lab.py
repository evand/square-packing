"""Interactive experiments as logged moves (11-02): `pk.py try` and `pk.py stages`.

  pk.py try ARM [ARM ...] (--ns 791,853 [--best K] [--window W] | --ids 1,2 | --where SQL) --tries T
            [--control ARM | --no-control] [--prio high] [--name NAME] [--seeds S | --seeds-from NAME] [--hold] [--admit better|window]
            [--requires F,F] [--asof ISO] [--replay] [--dry-run]
  pk.py try --report NAME
  pk.py stages [KIND] [--status lab] [--md]

A try applies every arm (each CHAIN, plus the control: the standard post-construction relax) to the same parents with
the same seeds: T paired applications per (parent, arm), all of them, in shuffled order.  Every application is one pool
unit (pk/tasks.py Executor, campaign try-NAME) and one move-log row (expansion: mechanism = the chain, run = try:NAME,
params = the stage params as drawn + seed, arm, rep, admit); an output below its parent (--admit window: within the
window of the store best at its n) goes to the store with the parent link
(tags try:NAME, and react:hold with --hold), losses are rows with child NULL.  The report reads only those rows, so it
works while the run goes on, after it, and after the driver died.  Same application step as the event loop
(events.apply_chain, Store.record).

Arms (11-02): an ARM is a chain, 'dn=D: CHAIN' (an n-changing arm: parent at n0, ctx n = n0 + D), or '@NAME' (a named
move: a MOVES dict {name: arm} in a loaded plugin / lab module).  Every row is scored against a reference: the store
best at its target n when the plan is made (or among rows added before --asof, to replay a past win).  Wins = outputs
below that reference (events.below: relative tolerance WIN_RTOL); 'below parent' is shown for dn = 0 arms.  The paired
diff is on each application's actual output (the chain's final or best feasible packing at its target n, not capped at
the parent), in score units: u = (output side - reference at n0 + dn) / sqrt(n0 + dn), so arms of different dn share
one scale; d = u(ctl) - u(arm) > 0: the arm did better; pairs where either side failed (no feasible output) are left
out of the paired columns and counted in 'failed'.  The control is the default relax at the parent's n unless --control names another
arm (for an underfill arm, the same chain with dn=0 isolates the n change).  Outputs of dn != 0 arms are stored
within --window of the store best at their n (as the event loop does across n).  A control that is deterministic
(stages.deterministic) runs once per parent and pairs with every rep.  --requires keeps parents whose cached features
(pk/features.py) meet every requirement.
Seeds (12-02): every unit's seed is Random(f'{base}:{parent}:{rep}').randrange(2^30), shared by all arms of the
try (the pairing).  The base is fresh by default (pk/seeds.py, OS entropy), so two invocations draw independently;
--seeds B names it, --seeds-from NAME takes the base of an earlier try (pairing an arm with an earlier control).  The
base is printed on the first output line and kept in runs/try/NAME.json (`seeds`; a plan from before 12-02 without one
means 0, the old default).  Each unit is a function call with its seed as an argument, so nothing redraws it.
Replay guard (12-02): a planned unit whose (parent, chain, seed, dn) the move log already has would repeat a logged
draw exactly (the store dedupes its output), so the try is refused before any unit runs and names the earlier run;
--replay runs such units on purpose (a deterministic control run once per parent is exempt).  --dry-run checks and
prints the plan without submitting.
"""
from __future__ import annotations
import json, math, os, random, re, sqlite3, sys, time

CONTROL = 'relax.round.15c.p5'          # DESIGN.md "Stages": the default relax after constructions (CLAIMS C50)
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FEAS = "status!='infeasible' AND (pen IS NULL OR pen<=1e-9)"


def store_path():
    from .store import DEFAULT
    return DEFAULT


def ro(path=None):
    return sqlite3.connect(f'file:{path or store_path()}?mode=ro', uri=True, timeout=60)


# ------------------------------------------------------------------ parents

def parents(ns=None, best=4, window=2e-3, exclude=('G', 'D', 'S'), ids=None, where=None, shape=0):
    """store ids: explicit ids, a WHERE clause on packing (feasible rows only), or per n the `best` best distinct
    packings (side to 6 decimals; shape > 0: distinct arrangements, families.near) within window * sqrt(n) of the first,
    regular families excluded (as an event-loop pool)"""
    from . import families as F
    db = ro()
    try:
        if ids:
            q = ','.join('?' * len(ids))
            got = [i for (i,) in db.execute(f'SELECT id FROM packing WHERE id IN ({q}) AND {FEAS}', list(ids))]
            if len(got) < len(ids):
                raise SystemExit(f'not feasible store packings: {sorted(set(ids) - set(got))}')
            return list(ids)
        if where:
            return [i for (i,) in db.execute(f'SELECT id FROM packing WHERE ({where}) AND {FEAS} ORDER BY n, s')]
        out = []
        for n in ns:
            out += [i for i, *_ in F.near(db, n, F.kgrid(n) - 1e-9, exclude, best, dedupe=6, window=window * math.sqrt(n),
                                          path=store_path(), shape=shape)]
        return out
    finally:
        db.close()


# ------------------------------------------------------------------ one application (a pool unit)

_ARM = re.compile(r'^\s*dn\s*=\s*([-+]?\d+)\s*:(.*)$', re.S)


def moves():
    """named arms: MOVES dicts of loaded plugins and lab modules"""
    from . import stages as S
    out = {}
    for m in list(S.PLUGINS) + [v for k, v in sorted(sys.modules.items()) if k.startswith('lab_')]:
        out.update(getattr(m, 'MOVES', None) or {})
    return out


def arm_spec(a):
    """'dn=-1: CHAIN' | '@NAME' | CHAIN -> (dn, chain)"""
    a = a.strip()
    if a.startswith('@'):
        M = moves()
        if a[1:] not in M:
            raise SystemExit(f'unknown move {a} (named moves: {sorted(M)})')
        a = M[a[1:]]
    m = _ARM.match(a)
    return (int(m.group(1)), m.group(2).strip()) if m else (0, a)


def best_at(db, n, asof=None):
    q = f'SELECT MIN(s) FROM packing WHERE n=? AND {FEAS}' + (' AND added<?' if asof else '')
    r = db.execute(q, (n, asof) if asof else (n,)).fetchone()[0]
    return float(r) if r is not None else None


def apply(name, arm, chain, pid, rep, seed, fq_timeout=300.0, tags=(), lim=None, dn=0):
    """apply chain to store packing pid once at target n = parent n + dn -> dict(arm, pid, rep, s0, s, cpu, child);
    logs the move-log row itself.  lim None (admit better, dn 0): the output is stored only below the parent; else
    below lim (admit window / cross n)"""
    import numpy as np
    from .events import apply_chain, WIN_RTOL
    from .store import Store
    st = Store()
    try:
        n, s0, c = st.db.execute('SELECT n, s, coords FROM packing WHERE id=?', (pid,)).fetchone()
        p, s1, params, cpu = apply_chain(chain, n + dn, s0, np.frombuffer(c, '<f8').reshape(-1, 3), seed, fq_timeout)
        from .families import kgrid
        keep = s1 is not None and s1 < min(s0 * (1 - WIN_RTOL) if lim is None else lim, kgrid(n + dn) - 1e-9)
        rp = dict(params, seed=seed, arm=arm, rep=rep, admit='better' if lim is None else 'window', **({'dn': dn} if dn else {}))
        cid = st.record(pid, chain, rp, p if keep else None, cpu, run=f'try:{name}', n=n, s=s1, tags=tags)
        if '_off' in params:                              # 12-06: row written; the off-count output graded at n into it
            from .grade import log_off                    # (logging only: never offered to the store)
            log_off(st.db, pid, f'try:{name}', rp, p, n + dn, seed)
        return dict(arm=arm, pid=pid, rep=rep, s0=s0, s=s1, cpu=cpu, child=cid)
    finally:
        st.close()


# ------------------------------------------------------------------ replay guard (12-02)

def replays(units, ctl_once=False, path=None):
    """planned units [(arm, dn, chain, pid, rep, seed)] whose (parent, chain, seed, dn) the move log already has ->
    [(unit, earlier run)].  The same parent, chain and seed give the same draw (and the store dedupes the output), so
    such a unit adds CPU and no information.  A deterministic control run once per parent (ctl_once) is exempt: its
    seed is not used.  One indexed read per (parent, chain) (expansion_move)."""
    db = ro(path)
    try:
        seen = {}
        for arm, dn, c, pid, j, sd in units:
            if arm == 'ctl' and ctl_once or (pid, c) in seen:
                continue
            m = {}
            for params, run in db.execute('SELECT params, run FROM expansion WHERE packing=? AND mechanism=?', (pid, c)):
                try:
                    P = json.loads(params or '{}')
                except ValueError:
                    continue
                if P.get('seed') is not None:
                    m.setdefault((int(P['seed']), int(P.get('dn', 0))), run)
            seen[(pid, c)] = m
        return [(u, seen[(u[3], u[2])][(u[5], u[1])]) for u in units
                if not (u[0] == 'ctl' and ctl_once) and (u[5], u[1]) in seen.get((u[3], u[2]), {})]
    finally:
        db.close()


def replay_message(name, R, total):
    eg = '; '.join(f'parent {u[3]} arm {u[0]} rep {u[4]} seed {u[5]} (as in {run})' for u, run in R[:5])
    return (f'try {name}: {len(R)} of {total} planned units replay draws already in the move log (same parent, chain, '
            f'seed): {eg}{f" (+{len(R) - 5} more)" if len(R) > 5 else ""}.  Use another seed base, or --replay to run them again on purpose.')


# ------------------------------------------------------------------ the driver

def run(chains, pids, tries, control=CONTROL, name=None, prio='high', seeds=None, hold=False, fq_timeout=300.0,
        every=30.0, out=sys.stdout, admit='better', window=2e-3, asof=None, requires=(), replay=False, dry=False, seeds_from=None):
    """submit every (parent, rep, arm) application as a pool unit and wait, printing the report every `every` s.
    admit 'window': outputs within window * sqrt(n) of the store best at n are stored too (score-neutral steps).
    Arms: see the module doc (dn, @NAME); asof: reference bests from rows added before this ISO time.
    replay: allow units whose (parent, chain, seed, dn) the move log already has (else refused, see replays());
    dry: check and print the plan, submit nothing.  seeds: the seed base, None = fresh (pk/seeds.py); seeds_from: the
    name of an earlier try whose base to reuse"""
    from . import stages as S, tasks
    name = name or time.strftime('t%m%d-%H%M%S')
    arms = ([('ctl', control)] if control else []) + [(f'a{i + 1}', c) for i, c in enumerate(chains)]
    arms = [(a, *arm_spec(c)) for a, c in arms]                  # (arm, dn, chain)
    for _, _, c in arms:
        S.parse(c)                                               # unknown stages / parameters fail here, not in units
    if requires:
        from . import features as FT
        k = len(pids); pids = FT.filter_ids(pids, requires)
        print(f'requires {list(requires)}: {len(pids)} of {k} parents', file=out)
        if not pids:
            raise SystemExit('no parents meet --requires')
    db = ro()
    try:
        if db.execute('SELECT 1 FROM expansion WHERE run=? LIMIT 1', (f'try:{name}',)).fetchone():
            raise SystemExit(f'try {name}: rows exist already (pick another --name; read it with --report {name})')
        n0 = dict(db.execute(f"SELECT id, n FROM packing WHERE id IN ({','.join('?' * len(pids))})", pids).fetchall())
        T = sorted({n0[p] + dn for p in pids for _, dn, _ in arms} | set(n0.values()))
        ref = {n: best_at(db, n, asof) for n in T}               # the scoring reference per target n
        now = {n: best_at(db, n) for n in T}                     # admission: the store as it is
        lim = {}
        for a, dn, _ in arms:
            for p in pids:
                n = n0[p] + dn
                if (dn or admit == 'window') and now[n] is not None:
                    lim[f'{a}:{p}'] = now[n] + window * math.sqrt(n)
    finally:
        db.close()
    ctl_once = bool(control) and S.deterministic(arms[0][2])
    if seeds_from is not None:
        if seeds is not None:
            raise SystemExit('try: --seeds and --seeds-from exclude each other')
        P0 = plan_of(seeds_from)
        if not P0:
            raise SystemExit(f'try: --seeds-from {seeds_from}: no plan runs/try/{seeds_from}.json')
        seeds, how = int(P0.get('seeds', 0) or 0), f'from {seeds_from}'
    else:
        from . import seeds as SD
        seeds, drawn = SD.resolve(seeds); how = 'fresh' if drawn else 'given'
    rng = random.Random(f'{name}:{seeds}')
    plan = [(pid, j, random.Random(f'{seeds}:{pid}:{j}').randrange(1 << 30)) for pid in pids for j in range(tries)]
    rng.shuffle(plan)                                            # (parent, rep) blocks in random order, arms shuffled
    units = []                                                   # within a block: pairs complete as the run goes
    for pid, j, sd in plan:
        blk = [(arm, dn, c, pid, j, sd) for arm, dn, c in arms if not (arm == 'ctl' and ctl_once and j > 0)]
        rng.shuffle(blk); units += blk                           # (a deterministic control: once per parent)
    if not replay:                                               # 12-02: no silent copies of logged draws
        R = replays(units, ctl_once)
        if R:
            raise SystemExit(replay_message(name, R, len(units)))
    if dry:
        print(f'try {name}: dry run, {len(units)} units, seed base {seeds} ({how}); first seeds '
              + ', '.join(str(sd) for _, _, sd in plan[:3]), file=out, flush=True)
        return name
    os.makedirs(os.path.join(HERE, 'runs', 'try'), exist_ok=True)
    json.dump(dict(name=name, arms={a: c for a, _, c in arms}, dn={a: dn for a, dn, _ in arms}, parents=pids,
                   tries=tries, seeds=seeds, seeds_how=how, hold=hold, prio=prio, admit=admit, lim=lim, asof=asof,
                   ref={str(n): v for n, v in ref.items()}, ctl_once=ctl_once, requires=list(requires),
                   store=store_path(), argv=sys.argv, t=time.time()),
              open(os.path.join(HERE, 'runs', 'try', f'{name}.json'), 'w'), indent=1)
    tags = (f'try:{name}',) + (('react:hold',) if hold else ())
    print(f'try {name}: {len(arms)} arms x {len(pids)} parents x {tries} tries = {len(units)} units '
          f'(pool campaign try-{name}, prio {prio}, store {store_path()}); seed base {seeds} ({how})', file=out, flush=True)
    t0, last, done, errs = time.time(), time.time(), 0, []
    with tasks.Executor(f'try-{name}', prio=prio, timeout=fq_timeout + 300) as ex:
        fs = [ex.submit(apply, name, arm, c, pid, j, sd, fq_timeout, tags, lim.get(f'{arm}:{pid}'), dn)
              for arm, dn, c, pid, j, sd in units]
        while done < len(fs):
            time.sleep(1.0)
            done = sum(f.done() for f in fs)
            if time.time() - last > every:
                last = time.time()
                print(f'\n[{done}/{len(fs)} units, {(last - t0) / 60:.1f} min]\n' + report(name), file=out, flush=True)
        errs = [repr(f.exception())[:200] for f in fs if f.exception() is not None]
    print(f'\n[done: {len(fs)} units, {(time.time() - t0) / 60:.1f} min, {len(errs)} unit errors]\n' + report(name),
          file=out, flush=True)
    for e in errs[:5]:
        print('  error:', e, file=out)
    return name


# ------------------------------------------------------------------ report

def rows(name, path=None):
    """move-log rows of a try -> [dict(pid, n, nt, dn, chain, arm, rep, cpu, s0, s, child, out, params)] (n: the parent's,
    nt: target; s: the side returned (keep.best may return an earlier stage's packing); out: the chain's own final side
    when keep.best logged it (11-04), else s; params: the logged params)"""
    db = ro(path)
    try:
        R = db.execute('SELECT e.packing, e.n, e.mechanism, e.params, e.cpu_s, e.best_s, e.child, p.s FROM expansion e '
                       'JOIN packing p ON p.id=e.packing WHERE e.run=?', (f'try:{name}',)).fetchall()
    finally:
        db.close()
    out = []
    for pid, n, mech, params, cpu, s, child, s0 in R:
        P = json.loads(params or '{}'); dn = int(P.get('dn', 0))
        out.append(dict(pid=pid, n=n, nt=n + dn, dn=dn, chain=mech, arm=P.get('arm', '?'), rep=P.get('rep'), cpu=cpu, s0=s0,
                        s=s, child=child, out=P.get('_final_s', s) if s is not None else None, params=P))
    return out


def plan_of(name):
    f = os.path.join(HERE, 'runs', 'try', f'{name}.json')
    return json.load(open(f)) if os.path.exists(f) else {}


def report(name, path=None):
    """per arm x target n: tries, failures, outputs below the parent (dn 0), wins (below the reference best at the
    target n), best output - reference, gain / CPU-h (sum of gains below the reference); paired vs the control (same
    parent, seed): sign counts and median of d = u(ctl) - u(arm), u = the output's gap to the reference in score units
    (module doc; d > 0: the arm did better; failed sides left out);
    median output gap: (output side - reference at its n) / sqrt n over feasible outputs (informative when the parent is
    the reference itself, where every u is 0).  Paired diffs and output gaps use the chain's own final side (rows: out),
    so a side-keeping stage early in a chain (its output equals the parent's side) does not mask what follows; wins,
    below parent and best - ref use the side returned (what is stored)"""
    from .events import below, WIN_RTOL
    R = rows(name, path)
    if not R:
        return f'try {name}: no rows yet'
    P = plan_of(name)
    ref = {int(k): v for k, v in (P.get('ref') or {}).items()}
    miss = sorted(({r['nt'] for r in R} | {r['n'] for r in R}) - {k for k, v in ref.items() if v is not None})
    if miss:                                                     # an old plan: the store best now (none: the grid side)
        from .families import kgrid
        db = ro(path)
        try:
            ref.update({n: best_at(db, n) or float(kgrid(n)) for n in miss})
        finally:
            db.close()
    med = lambda xs: sorted(xs)[len(xs) // 2] if xs else float('nan')
    gap = lambda s, n: (s - ref[n]) / math.sqrt(n)

    def u(r):                                                  # the output itself (11-02: not capped at the parent;
        return gap(r['out'], r['nt']) if r['out'] is not None else None   # 11-04: nor at a side-keeping stage's output)
    chain = {r['arm']: (r['dn'], r['chain']) for r in R}
    ctl = {(r['pid'], r['rep']): u(r) for r in R if r['arm'] == 'ctl'}
    ctl1 = {r['pid']: u(r) for r in R if r['arm'] == 'ctl'} if P.get('ctl_once') else {}
    tie = 2 * WIN_RTOL
    out = [f'# try {name}: {len(R)} applications, {sum(r["cpu"] for r in R) / 3600:.2f} CPU-h'
           + (f'; seed base {P.get("seeds") or 0}' if P else '')        # a plan from before 12-02: base 0
           + (f'; references as of {P["asof"]}' if P.get('asof') else '') + (' (control once per parent)' if ctl1 else ''),
           '']
    from .baseline import own_gain, yield_line                 # 12-19: each arm's batch rate leads; table columns below
    for arm in sorted({r['arm'] for r in R}, key=lambda a: (a != 'ctl', a)):
        G = [r for r in R if r['arm'] == arm]
        g = own_gain((r['nt'], ref[r['nt']], r['s']) for r in G)
        out += yield_line(g.score, sum(r['cpu'] for r in G) / 3600, n_trials=len(G), wins=g.wins, n_moved=g.n,
                          label=f'arm {arm}', scope='n <= 1000, below the reference by > 1e-9 side').split('\n')
    out += ['', '| arm | n | ref | tries | failed | below parent | wins | best - ref | summed trial side gains / CPU-h | pairs | '
           '+ / - / = vs ctl | median paired diff (score) | median output gap (score) | off-count / infeasible | '
           'graded at n: min / median gap (score) |',
           '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|']
    keys = sorted({(r['arm'], r['nt']) for r in R}, key=lambda k: (k[0] != 'ctl', k))
    for arm, n in keys + [(a, None) for a in sorted({a for a, _ in keys}, key=lambda a: (a != 'ctl', a))]:
        G = [r for r in R if r['arm'] == arm and (n is None or r['nt'] == n)]
        ok = [r for r in G if r['s'] is not None]
        g = [max(0.0, ref[r['nt']] - r['s']) for r in ok if below(r['s'], ref[r['nt']])]
        h = sum(r['cpu'] for r in G) / 3600
        D = [] if arm == 'ctl' else [(ctl.get((r['pid'], r['rep'])) if (r['pid'], r['rep']) in ctl else ctl1.get(r['pid']),
                                      u(r)) for r in G]
        D = [c - a for c, a in D if c is not None and a is not None]
        pm = f'{sum(d > tie for d in D)} / {sum(d < -tie for d in D)} / {sum(abs(d) <= tie for d in D)}' if D else ''
        bp = sum(below(r['s'], r['s0']) for r in ok if r['dn'] == 0) if any(r['dn'] == 0 for r in G) else ''
        bs = min((r['s'] - ref[r['nt']] for r in ok), default=None) if n is not None else None
        og = [gap(r['out'], r['nt']) for r in ok]
        # 12-06: outputs off the target count or infeasible ('_off'), and their sides graded at the target n
        # ('_graded', pk/grade.py) as score gaps to the reference
        fo = [r for r in G if '_off' in r['params']]; ko = len(fo)
        GO = sorted(gap(r['params']['_graded']['side'], r['nt']) for r in fo
                    if (r['params'].get('_graded') or {}).get('side') is not None)
        out.append(f"| {arm} | {n if n is not None else 'all'} | {f'{ref[n]:.6f}' if n is not None else ''} | {len(G)} | "
                   f"{len(G) - len(ok)} | {bp} | {len(g)} | {f'{bs:+.3e}' if bs is not None else ''} | "
                   f"{sum(g) / max(h, 1e-9):.3e} | {len(D) or ''} | {pm} | {f'{med(D):+.3e}' if D else ''} | "
                   f"{f'{med(og):+.3e}' if og else ''} | {ko or ''} | "
                   f"{f'{GO[0]:+.3e} / {med(GO):+.3e}' if GO else ''} |")
    out += [''] + [f'  {a}: ' + (f'dn={d}: ' if d else '') + c for a, (d, c) in sorted(chain.items(), key=lambda x: (x[0] != 'ctl', x[0]))]
    return '\n'.join(out)


# ------------------------------------------------------------------ stage registry x move log

def stage_rows(status=None, kind=None, path=None):
    """every registered stage (name, kind, status, params, evidence, doc) with its move-log use: applications, children,
    CPU-h and last use over expansion rows whose chain (mechanism) or logged params name the stage"""
    from . import stages as S
    use = {}
    try:
        db = ro(path)
        try:
            R = db.execute("SELECT mechanism, (SELECT group_concat(key, '|') FROM json_each(CASE WHEN json_valid(params) "
                           "THEN params ELSE '{}' END) WHERE type='object'), COUNT(*), SUM(child IS NOT NULL), SUM(cpu_s), "
                           "MAX(added) FROM expansion GROUP BY 1, 2").fetchall()
        finally:
            db.close()
    except sqlite3.Error:
        R = []
    for mech, keys, k, w, c, t in R:
        for nm in S.names(mech) | S.names(keys):
            a = use.setdefault(nm, [0, 0, 0.0, ''])
            a[0] += k; a[1] += w or 0; a[2] += c or 0.0; a[3] = max(a[3], t or '')
    out = []
    for nm, f in sorted(S.STAGES.items()):
        st_ = getattr(f, 'status', 'default')
        if (status and st_ != status) or (kind and f.kind != kind):
            continue
        a = use.get(nm, [0, 0, 0.0, ''])
        out.append(dict(name=nm, kind=f.kind, status=st_, evidence=getattr(f, 'evidence', ''),
                        facts=decl_str(nm),
                        params=', '.join(f'{k}={v}' for k, v in f.space.items()),
                        doc=((f.__doc__ or '').strip().splitlines() or [''])[0], apps=a[0], children=a[1],
                        cpu_h=a[2] / 3600, last=a[3][:10]))
    return out


def stage_table(rows_, md=False):
    if md:
        cell = lambda x: str(x).replace('|', '\\|')
        out = ['| stage | kind | status | facts | params | evidence | what | apps | children | CPU-h | last used |',
               '|---|---|---|---|---|---|---|---|---|---|---|']
        out += [f"| `{r['name']}` | {r['kind']} | {r['status']} | {cell(r['facts'])} | {cell(r['params'])} | {cell(r['evidence'])} | "
                f"{cell(r['doc'])} | {r['apps']} | {r['children']} | {r['cpu_h']:.1f} | {r['last']} |" for r in rows_]
        return '\n'.join(out)
    out = []
    for r in rows_:
        out.append(f"{r['kind']:9s} {r['name']:22s} {r['status']:7s} {r['apps']:7d} apps {r['children']:6d} ch "
                   f"{r['cpu_h']:7.1f} CPU-h {r['last']:10s} {r['doc'][:70]}")
        out.append(f"{'':40s}facts: {r['facts']}")
        if r['params'] or r['evidence']:
            out.append(f"{'':40s}{r['params']}" + (f"  [{r['evidence']}]" if r['evidence'] else ''))
    return '\n'.join(out)


# ------------------------------------------------------------------ declared facts: where can a stage go (11-29)

def decl_str(name):
    """a stage's declaration as 'needs A, B -> provides X Y' ('undeclared'; 'f(params)' for a parameter function)"""
    from . import stages as S
    f = S.STAGES[name]
    if not S.declared(name):
        return 'undeclared'
    pv = f.provides if not callable(f.provides) else S._decl(f, 'provides', S._params(name))
    nd = f.needs if not callable(f.needs) else S._decl(f, 'needs', S._params(name))
    return ((('needs ' + ', '.join(nd) + ' -> ') if nd else '') + ('provides ' + ' '.join(pv) if pv else 'passes through')
            + (' (at defaults)' if callable(f.provides) or callable(f.needs) else ''))


def starts():
    """the start facts a chain runs from: a store parent at ctx n = its n (dn 0), above it (dn > 0), below (dn < 0)"""
    from . import stages as S
    return {'dn=0': S.PARENT, 'dn>0': dict(S.PARENT, count='deficit'), 'dn<0': dict(S.PARENT, count='surplus')}


def _start_for(name):
    """the first start (dn 0, > 0, < 0) under which name's hard needs are not unmet -> (label, facts)"""
    from . import stages as S
    f = S.STAGES[name]
    for lab_, st in starts().items():
        if f.kind == 'gen' or all(S.need_met(nd, st) is not False
                                  for nd in (S._decl(f, 'needs', S._params(name)) or ()) if not nd.startswith('~')):
            return lab_, st
    return 'dn=0', S.PARENT


def _verdict(name, facts):
    """can stage name run on facts?  'yes' / 'no-op' (a soft need unmet) / 'no' (a hard need unmet) / '?' (unknown)"""
    from . import stages as S
    f = S.STAGES[name]
    v = 'yes'
    for nd in (S._decl(f, 'needs', S._params(name)) or ()):
        r = S.need_met(nd, facts)
        if r is False:
            return 'no' if not nd.startswith('~') else 'no-op'
        if r is None:
            v = '?'
    return v


def neighbours(x, direction='follow', status=None):
    """stages that can follow (or precede) stage x, by verdict -> {verdict: [stage]}.  follow: x runs from the first
    start its needs allow (starts()), each other stage on x's output.  precede: each other stage from its own start,
    x on its output.  gen stages are left out of 'follow' (they ignore the state)."""
    from . import stages as S
    out = {}
    lab_, st = _start_for(x)
    after_x = S.apply_facts(x, {}, st)
    for y, f in sorted(S.STAGES.items()):
        if y == x or (status and getattr(f, 'status', 'default') != status):
            continue
        if direction == 'follow':
            if f.kind == 'gen':
                continue
            v = _verdict(y, after_x)
        else:
            v = _verdict(x, S.apply_facts(y, {}, _start_for(y)[1]))
        out.setdefault(v, []).append(y)
    return out, lab_, after_x


def neighbour_table(x, direction='follow', status=None, path=None):
    from . import stages as S
    if x not in S.STAGES:
        raise KeyError(f'unknown stage {x!r}')
    res, lab_, after = neighbours(x, direction, status)
    use = {r['name']: r for r in stage_rows(path=path)}
    out = [f'# {x}: {decl_str(x)}', f'# start {lab_}: after {x}: {S.show(after)}' if direction == 'follow'
           else f'# stages that can precede {x} (each from its own start)', '']
    for v in ('yes', '?', 'no-op', 'no'):
        if v not in res:
            continue
        out.append(f'{v} ({len(res[v])}):')
        by = {}
        for y in res[v]:
            by.setdefault(S.STAGES[y].kind, []).append(y)
        for k, ys in sorted(by.items()):
            ys = sorted(ys, key=lambda y: -use.get(y, {}).get('apps', 0))
            out.append(f'  {k:9s} ' + ', '.join(f"{y} ({use[y]['apps']})" if use.get(y, {}).get('apps') else y for y in ys))
    return '\n'.join(out)


def _skeleton(spec):
    """stage names of a chain in order, a repeated block (keep-if-better cycles) shown once with its count"""
    parts = [m.group(1) for m in (re.match(r'\s*([A-Za-z_][\w.]*)', q) for q in _split(spec)) if m]
    for L in range(1, len(parts) // 2 + 1):
        blk = parts[:L]
        for sep in ([], ['constrain.best']):
            unit = blk + sep
            k = 0
            while parts[k * len(unit):(k + 1) * len(unit)] == unit:
                k += 1
            rest = parts[k * len(unit):]
            if k >= 2 and (rest == blk or not rest):
                return ' | '.join(blk) + f'  (x{k + (1 if rest else 0)}' + (', constrain.best between)' if sep else ')')
    return ' | '.join(parts)


def _split(spec):
    """a chain string split at top-level '|' (stage parameters are Python literals: no '|' inside brackets)"""
    out, depth, cur = [], 0, ''
    for ch in spec:
        depth += ch in '([{' and 1 or ch in ')]}' and -1 or 0
        if ch == '|' and depth == 0:
            out.append(cur); cur = ''
        else:
            cur += ch
    return out + [cur]


def registered_chains(path=None, kind='recreate'):
    """chains that name a stage of `kind`: every move-log mechanism (with applications, CPU-h, last use and the dn its
    children show, else its logged dn) plus every chain family's arms (pk.product.FAMILIES) -> [dict]"""
    from . import stages as S
    out = []
    try:
        db = ro(path)
        try:
            R = db.execute("SELECT e.mechanism, COUNT(*), SUM(e.cpu_s), MAX(e.added), MAX(c.n - p.n), MIN(c.n - p.n), "
                           "MAX(CAST(json_extract(CASE WHEN json_valid(e.params) THEN e.params ELSE '{}' END, '$.dn') AS INTEGER)) "
                           "FROM expansion e JOIN packing p ON p.id = e.packing LEFT JOIN packing c ON c.id = e.child "
                           "WHERE e.mechanism LIKE ? GROUP BY 1", (f'%{kind}.%',)).fetchall()
        finally:
            db.close()
    except sqlite3.Error:
        R = []
    for mech, k, cpu, last, dmax, dmin, dlog in R:
        try:
            steps = S.parse(mech)
        except Exception:
            continue                                    # a chain naming a stage that no longer exists
        dn = dmax if dmax is not None and dmax == dmin else dlog if dlog is not None else None
        out.append(dict(src='move log', chain=mech, steps=steps, apps=k, cpu_h=(cpu or 0) / 3600, last=(last or '')[:10], dn=dn))
    try:
        from . import product
        for fam in product.FAMILIES.values():
            for arm, ch in fam.arms(check=False).items():
                out.append(dict(src=f'family {fam.name}', chain=ch, steps=S.parse(ch), apps=0, cpu_h=0.0, last='',
                                dn=fam.dn, arm=arm))
    except ImportError:
        pass
    return [r for r in out if any(S.STAGES[nm].kind == kind for nm, _ in r['steps'])]


def slot_fit(x, path=None, top=40):
    """which registered chains could take stage x in their `kind` slot (x's kind): each chain with every stage of that
    kind replaced by x (its defaults), checked from the start its dn gives -> table grouped by chain skeleton"""
    from . import stages as S
    kind = S.STAGES[x].kind
    st = starts()
    groups = {}
    for r in registered_chains(path, kind):
        steps = [(x, {}) if S.STAGES[nm].kind == kind else (nm, kw) for nm, kw in r['steps']]
        start = st['dn=0'] if r['dn'] == 0 else st['dn>0'] if (r['dn'] or 0) > 0 else st['dn<0'] if r['dn'] is not None else \
            dict(S.PARENT, count=None)
        c = S.check_chain(steps, None, start)
        v = 'no' if c.errors else 'no-op' if c.warnings else '?' if c.unknown else 'yes'
        why = (c.errors or c.warnings or c.unknown or [''])[0]
        own = {nm for nm, _ in r['steps'] if S.STAGES[nm].kind == kind}
        key = (_skeleton(r['chain']), r['dn'], v)
        g = groups.setdefault(key, dict(apps=0, cpu_h=0.0, last='', chains=0, src=set(), why=why, own=set()))
        g['apps'] += r['apps']; g['cpu_h'] += r['cpu_h']; g['last'] = max(g['last'], r['last']); g['chains'] += 1
        g['src'].add(r['src'].split()[0]); g['own'] |= own
    rows_ = sorted(groups.items(), key=lambda kv: (-kv[1]['apps'], kv[0]))
    out = [f'# chains that name a {kind} stage, with it replaced by {x} ({decl_str(x)})', '',
           '| fits | chain skeleton | dn | now uses | chains | apps | CPU-h | last | why not |', '|---|---|---|---|---|---|---|---|---|']
    for (sk, dn, v), g in rows_[:top]:
        out.append(f"| {v} | `{sk}` | {'' if dn is None else dn} | {', '.join(sorted(g['own']))} | {g['chains']} | "
                   f"{g['apps']} | {g['cpu_h']:.1f} | {g['last']} | {g['why'] if v != 'yes' else ''} |")
    tot = {}
    for (sk, dn, v), g in groups.items():
        t = tot.setdefault(v, [0, 0, 0.0]); t[0] += 1; t[1] += g['apps']; t[2] += g['cpu_h']
    out += ['', 'totals: ' + '; '.join(f'{v}: {a} skeletons, {b} apps, {c:.1f} CPU-h' for v, (a, b, c) in sorted(tot.items()))]
    if len(rows_) > top:
        out.append(f'({len(rows_) - top} more skeletons: --top)')
    return '\n'.join(out)
