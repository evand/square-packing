"""Raise store packings to a convergence level (11-14): one operator, one react rule, one row per component step.

Replaces the hard-coded `converge` step (pk/converge.py: relax.screen1.0 / screen1.02, kept if lower).  A convergence
chain is an ordered list of *components*, each an existing stage P(n) -> P(n) wrapped as a shrink-only step: its output
replaces the current packing only if the stage did not fail, the output is feasible (max pen <= 1e-9, n squares),
line-free (no full line / axis chain forcing side >= k, the check converge used) and lower than the current side.  The
components, their stages and their inclusion probabilities are config (pk/level.yaml; a plugin's LEVEL_CONFIG or
$PK_LEVEL_CONFIG replaces it), not code.

Level = store status.  After a unit, the raised packing (and its output, when lower by > keep.store) get status
`status` (store.RANK orders it above 'polished').  The status means "one draw of policy `version` was applied", NOT
"local minimum" and not "every component was applied": which components ran is in the move-log row (mechanism
`level:<version>`, params = plan and steps) and the unit log.  Rows with a status of that rank or higher, or carrying a
`done_tags` tag (the old `requenched` marker), are not selected again.

Randomised (every choice logged with its propensity in the unit log):
  (a) inclusion of every component with p < 1 (independent coins);
  (b) order: `order: shuffle` draws a uniform order of the included, unpinned components (propensity 1 / m!).
  A unit's plan propensity = prod over components of (p or 1 - p) x 1 / m!.  plan_space() enumerates every plan.

Decay (Evan 11-14: "bad ideas should have O(1) total future compute in expectation").  Per (version, component), from
the unit log: W = steps that count (value `best`: the step lowered min(row side, best(n) at unit start) by > thr;
`row`: lowered the row by > thr), C = CPU-h of its steps.  Rate posterior Gamma(a0 + W, a0 / yard + C) (prior mean =
yard); q = P(rate > yard).  Before `pilot` CPU-h: p = config p.  After: p = 0 if q < eps, p = 1 if q > 1 - eps, else
p = q.  A component with no counted steps is switched off after at most C* = (Q_{1-eps}(a0) - a0) / yard CPU-h past
the pilot (Q = Gamma(a0, 1) quantile), whatever the horizon; once off it gets no more CPU, so q stays below eps (off
until the version is bumped).  A component that keeps paying goes to p = 1 (always on) and keeps being measured; it
drops back if its rate falls.  Components with `fixed: true` keep their config p.  The per-step value credits a
component with what it gained in its position; the report also gives the gain conditional on what ran before and the
inclusion effect on the unit's result (inverse-propensity weighted), which is the identifiable marginal value.

Unit log (pk/unitlog.py; src 'level'): per raised packing one `decision` row (arm 'level': plan, its propensity, the
start and final side, store ids) and one `unit` row per step (arm 'level.<component>', did = the decision): n, par
[start id], s_par = side before the step, s = side after it (the kept side), cpu, st (ok / diverged / infeasible /
timeout / rejected for lines), prop = the component's inclusion probability, info: pos, before (components run before
it), ver, bucket (source class of the raised row, '/old' when it carries a done_tag), kept, s_out (the stage's own output side), s_best.

  python3 -m pk.level raise --ids ID ...   [--force] [--seed S] [--dry]    one pool unit (react rule `level`)
  python3 -m pk.level select [--ns 2-1000] [--ids ...]                      what the rule would queue
  python3 -m pk.level plan                                                  the policy, current p, plan count
  python3 -m pk.level update                                                refresh inclusion probabilities from the log
  python3 -m pk.level report [--dir D ...] [--since YYYY-MM-DD] [--version V]
"""
from __future__ import annotations
import itertools, json, math, os, random, sys, tempfile, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PKDIR = os.path.dirname(HERE)
DEFAULT = os.path.join(HERE, 'level.yaml')
SOURCE = 'level'                       # store source of outputs; pk/credit.PASS and pk/lineage.SHRINK list it
MECH = 'level'                         # move-log mechanism prefix: 'level:<version>'
FEAS = "status NOT IN ('infeasible') AND (pen IS NULL OR pen<=1e-9) AND (grid IS NULL OR grid=0)"
BANDS = (200, 400, 700, 1000)          # report n bands: <= 200, 201-400, 401-700, 701-1000, > 1000


# ------------------------------------------------------------------ config

def config_path():
    env = os.environ.get('PK_LEVEL_CONFIG')
    if env:
        return env
    path = DEFAULT
    try:
        from . import stages
        for m in stages.PLUGINS:                     # a plugin's own policy replaces the public default
            path = getattr(m, 'LEVEL_CONFIG', None) or path
    except Exception:
        pass
    return path


def config(path=None):
    import yaml
    path = path or config_path()
    cfg = yaml.safe_load(open(path))
    cfg['_path'] = os.path.abspath(path)
    from .store import RANK
    if cfg['status'] not in RANK:
        raise ValueError(f"level status {cfg['status']!r} has no rank in pk/store.RANK")
    if 'slots' in cfg:
        cfg['components'] = {}
        for sl in cfg['slots']:
            alts = sl.get('alts') or {sl['name']: {k: v for k, v in sl.items() if k not in ('name', 'alts')}}
            sl['_alts'] = list(alts)
            for c, d in alts.items():
                if c in cfg['components']:
                    raise ValueError(f'component name {c!r} used twice')
                d['slot'] = sl['name']
                cfg['components'][c] = d
    for c, d in cfg['components'].items():
        d.setdefault('params', {}); d.setdefault('p', 1.0)
        for v in (d['p'].values() if isinstance(d['p'], dict) else [d['p']]):
            if not 0 <= float(v) <= 1:
                raise ValueError(f'component {c}: p {v} outside [0, 1]')
    for sl in cfg.get('slots') or []:
        for key in {k for c in sl['_alts'] if isinstance(cfg['components'][c]['p'], dict) for k in cfg['components'][c]['p']}:
            tot = sum(_pc(cfg['components'][c]['p'], key) for c in sl['_alts'])
            if tot > 1 + 1e-12:
                raise ValueError(f"slot {sl['name']}: alternatives' p sum to {tot} > 1 under {key!r}")
    return cfg


def _pc(p, key):
    """p (a number, or {condition: p}) under condition key ('*' default; a missing key falls back to '*', else 0)"""
    if not isinstance(p, dict):
        return float(p)
    return float(p.get(key, p.get('*', 0.0)))


def state_path(cfg):
    p = cfg.get('state') or 'runs/level/state.json'
    return p if os.path.isabs(p) else os.path.join(PKDIR, p)


def load_state(cfg):
    try:
        return json.load(open(state_path(cfg)))
    except Exception:
        return {}


def probs(cfg, state=None):
    """{component: inclusion probability in use}: the decay state for this version, else config.  A conditional p
    ({condition: p}) stays a dict, each cell decayed on its own (state key 'component|condition')"""
    st = (state if state is not None else load_state(cfg)).get('versions', {}).get(cfg['version'], {})
    out = {}
    for c, d in cfg['components'].items():
        if isinstance(d['p'], dict):
            out[c] = {k: (float(st[f'{c}|{k}']['p']) if not d.get('fixed') and st.get(f'{c}|{k}', {}).get('p') is not None
                          else float(v)) for k, v in d['p'].items()}
            continue
        p = float(d['p'])
        if not d.get('fixed') and c in st and st[c].get('p') is not None:
            p = float(st[c]['p'])
        out[c] = p
    return out


def cond_of(prev, keys):
    """the condition key a conditional p uses, from the previous step in the unit (None = first step): 'exit:<reason>'
    if listed, else 'gained' / 'flat' (previous step lowered the packing by > 1e-9 or not), else 'start' for the first
    step, else '*'"""
    if prev is None:
        return 'start' if 'start' in keys else '*'
    e = f"exit:{prev.get('exit')}"
    if e in keys:
        return e
    g = 'gained' if prev['s_par'] - prev['s'] > 1e-9 else 'flat'
    return g if g in keys else '*'


def slot_probs(cfg, P, sl, prev):
    """{alternative: probability} for slot sl after step prev, and the condition used.  Decay mass of an alternative
    switched off (p 0 where config p > 0) goes to the live alternatives in proportion; the sum is capped at 1"""
    comps = cfg['components']
    keys = set()
    for c in sl['_alts']:
        if isinstance(comps[c]['p'], dict):
            keys |= set(comps[c]['p'])
    cond = cond_of(prev, keys) if keys else None
    base = {c: _pc(comps[c]['p'], cond or '*') for c in sl['_alts']}
    eff = {c: _pc(P[c], cond or '*') for c in sl['_alts']}
    if len(eff) > 1:
        off = sum(base[c] for c in eff if eff[c] <= 0 < base[c])
        live = sum(v for v in eff.values() if v > 0)
        if off and live:
            eff = {c: (v + off * v / live if v > 0 else 0.0) for c, v in eff.items()}
    tot = sum(eff.values())
    if tot > 1:
        eff = {c: v / tot for c, v in eff.items()}
    return eff, cond


# ------------------------------------------------------------------ plans

def draw_plan(cfg, P, rng):
    """-> dict(order [components], incl {c: bool}, p {c: p}, prop, prop_incl, prop_order)"""
    incl, pi = {}, 1.0
    for c in cfg['components']:
        p = P[c]
        x = True if p >= 1 else False if p <= 0 else rng.random() < p
        incl[c] = x
        pi *= p if x else (1 - p)
    on = [c for c in cfg['components'] if incl[c]]
    first = [c for c in on if cfg['components'][c].get('pin') == 'first']
    last = [c for c in on if cfg['components'][c].get('pin') == 'last']
    mid = [c for c in on if c not in first and c not in last]
    po = 1.0
    if cfg.get('order', 'shuffle') == 'shuffle' and len(mid) > 1:
        rng.shuffle(mid)
        po = 1.0 / math.factorial(len(mid))
    return dict(order=first + mid + last, incl=incl, p={c: P[c] for c in cfg['components']}, prop=pi * po,
                prop_incl=pi, prop_order=po)


def plan_space(cfg, P):
    """every possible plan: [(order tuple, propensity)]; the propensities sum to 1"""
    comps = list(cfg['components'])
    out = []
    choices = [([True] if P[c] >= 1 else [False] if P[c] <= 0 else [True, False]) for c in comps]
    for xs in itertools.product(*choices):
        pi = 1.0
        for c, x in zip(comps, xs):
            pi *= 1.0 if P[c] >= 1 or P[c] <= 0 else (P[c] if x else 1 - P[c])
        on = [c for c, x in zip(comps, xs) if x]
        first = [c for c in on if cfg['components'][c].get('pin') == 'first']
        last = [c for c in on if cfg['components'][c].get('pin') == 'last']
        mid = [c for c in on if c not in first and c not in last]
        perms = list(itertools.permutations(mid)) if cfg.get('order', 'shuffle') == 'shuffle' else [tuple(mid)]
        for m in perms:
            out.append((tuple(first) + m + tuple(last), pi / len(perms)))
    return out


def draw_slot(eff, rng):
    """categorical draw over a slot's alternatives (none = 1 - sum) -> (choice or None, its probability)"""
    u, acc = rng.random(), 0.0
    for c, p in eff.items():
        if p >= 1:
            return c, 1.0
        acc += p
        if u < acc:
            return c, p
    return None, max(0.0, 1.0 - sum(eff.values()))


def slot_space(cfg, P, outcome):
    """every path through the slots for a fixed step outcome (outcome(component) -> step dict with s_par, s, exit):
    [(choices tuple, propensity)]; the propensities sum to 1"""
    out = []

    by = {}

    def go(i, prev, path, pr):
        if i == len(cfg['slots']):
            out.append((tuple(path), pr)); return
        sl = cfg['slots'][i]
        eff, _ = slot_probs(cfg, P, sl, prev if not sl.get('after') else by.get(sl['after']))
        none = max(0.0, 1.0 - sum(eff.values()))
        for c, p in eff.items():
            if p > 0:
                o, old = outcome(c), by.get(sl['name'])
                by[sl['name']] = o
                go(i + 1, o, path + [c], pr * p)
                by[sl['name']] = old
        if none > 1e-15:
            old = by.pop(sl['name'], None)
            go(i + 1, prev, path + [None], pr * none)
            if old is not None:
                by[sl['name']] = old
    go(0, None, [], 1.0)
    return out


# ------------------------------------------------------------------ checks

def feasible(p, n):
    return p is not None and p.n == n and float(p.max_pen()) <= 1e-9


def line_free(p, n):
    """the check converge used: no full line / axis chain of >= k squares (layout.full_lines on the written file), s < k"""
    if PKDIR not in sys.path:
        sys.path.insert(0, PKDIR)
    import mcmin
    from layout import full_lines
    k = math.ceil(math.sqrt(n) - 1e-12)
    if float(p.s) >= k - 1e-9:
        return False
    with tempfile.TemporaryDirectory(prefix='lv_') as td:
        f = os.path.join(td, 'e.txt'); mcmin.write_deg(f, float(p.s), [tuple(map(float, q)) for q in p.sq])
        return not full_lines(f, k)


def bucket(cfg, src):
    for pre, name in cfg.get('sources') or []:
        if (src or '').startswith(pre):
            return name
    return 'other'


def band(n):
    for i, b in enumerate(BANDS):
        if n <= b:
            return f'{(BANDS[i - 1] + 1) if i else 2}-{b}'
    return f'>{BANDS[-1]}'


def done(cfg, status, tags):
    from .store import RANK
    from .store import VERDICTS
    if status == 'infeasible' or status in VERDICTS or RANK.get(status, 0) >= RANK[cfg['status']]:
        return True                            # 11-15: exact verdicts (unresolved ranks below level1) are left alone
    t = json.loads(tags) if isinstance(tags, str) else (tags or [])
    return any(x in t for x in cfg['select'].get('done_tags') or [])


# ------------------------------------------------------------------ the operator

_EXIT_KEYS = ('slp_exit', 'slp_amb', 'slp_amb_kept', 'slp_flip_lps', 'slp_it', 'flips', 'fp', 'ncontacts')


def run_component(cur, n, d, cfg, seed, ctx):
    """one component on packing cur -> (output Packing or None, step facts).  d['stage'] is a stage or a chain
    'a | b' (a hop then its settle: scored on the final state only); d['tries'] repeats it from cur with seeds
    seed, seed + 1, ... and keeps the lowest valid output"""
    from . import stages as S
    best, facts = None, None
    for k in range(int(d.get('tries') or 1)):
        rows, cpu, info, out, prm = [], 0.0, {}, None, []
        try:
            stt, rows = S.run_chain(d['stage'] if '|' in d['stage'] or '(' in d['stage'] else [(d['stage'], dict(d.get('params') or {}))],
                                   ctx, seed + k, st=S.State(cur), keep_best=False)
            cpu = sum(r['cpu'] for r in rows)
            prm = [dict(stage=r['stage'], **r['params']) for r in rows]
            # 11-15: a chain is scored on its final state: an earlier stage's failure (a hop that returned its input
            # as infeasible / diverged) does not void a valid final output; it is kept in info['mid_failed']
            fail = rows[-1]['info'].get('failed') if rows else 'no stages'
            mid = [r['info']['failed'] for r in rows[:-1] if r['info'].get('failed')]
            info = dict(rows[-1]['info']) if rows else {}
            if mid:
                info['mid_failed'] = mid
            if fail:
                info['failed'] = fail
            else:
                out = stt.p
        except Exception as e:                                     # one broken step does not lose the unit
            info = dict(failed=f'exception {e!r}'[:200])
        why, s_out = None, None
        if info.get('failed'):
            f = str(info['failed'])
            why = 'timeout' if f == 'timeout' else 'infeasible' if f == 'infeasible' else 'exception' if f.startswith('exception') else 'diverged'
        else:
            s_out = float(out.s)
            if not feasible(out, n):
                why = 'infeasible'
            elif cfg['keep'].get('lines', True) and not line_free(out, n):
                why = 'rejected'
        ex = {k2: info.get(k2) for k2 in _EXIT_KEYS if info.get(k2) is not None}
        ex['exits'] = [r['info'].get('slp_exit') for r in rows if r['info'].get('slp_exit')]
        if info.get('mid_failed'):
            ex['mid_failed'] = info['mid_failed']
        f1 = dict(st=why or 'ok', s_out=s_out, cpu=float(cpu), params=prm, err=str(info.get('failed'))[:200] if why else None,
                  exit=info.get('slp_exit') if not why else why, **ex)
        if facts is None:
            facts = dict(f1, try_cpu=[float(cpu)], try_s=[s_out])
        else:
            facts['cpu'] += float(cpu); facts['try_cpu'].append(float(cpu)); facts['try_s'].append(s_out)
        if why is None and (best is None or s_out < float(best.s)):
            best = out
            facts.update({k2: v for k2, v in f1.items() if k2 != 'cpu'})
    facts['tries'] = int(d.get('tries') or 1)
    return best, facts


def _step(cur, n, c, d, cfg, seed, ctx, pos, before, prop, fp_cur):
    t0 = time.time()
    out, f = run_component(cur, n, d, cfg, seed, ctx)
    s_before = float(cur.s)
    kept = out is not None and float(out.s) < s_before - float(cfg['keep']['step'])
    step = dict(comp=c, stage=d['stage'], pos=pos, before=list(before), s_par=s_before,
                s=float(out.s) if kept else s_before, wall=round(time.time() - t0, 3), kept=bool(kept), prop=prop,
                fp_before=fp_cur, **f)
    step['same_fp'] = (f.get('fp') == fp_cur) if (f.get('fp') and fp_cur) else None
    return (out if kept else cur), step


def apply(p0, n, plan, cfg, seed=0, log_step=None):
    """run plan['order'] from packing p0 -> (packing, steps).  Each step: run the component (run_component) on the
    current packing; keep its output only if not failed, feasible, line-free and lower by > keep.step.  With
    cfg['slots'] the plan is drawn step by step (draw_slots; plan is then filled in place).  log_step(row) per step"""
    cur, steps, fp = p0, [], None
    ctx = dict(n=n, fq_timeout=cfg.get('fq_timeout') or 600)
    if 'slots' in cfg:
        P, rng = plan['_P'], random.Random(seed)
        plan.update(order=[], draws=[], prop=1.0, p={})
        by_slot = {}
        for sl in cfg['slots']:
            prev = by_slot.get(sl['after']) if sl.get('after') else (steps[-1] if steps else None)
            eff, cond = slot_probs(cfg, P, sl, prev)
            c, pr = draw_slot(eff, rng)
            plan['draws'].append(dict(slot=sl['name'], cond=cond, p=eff, chose=c, pr=pr))
            plan['prop'] *= pr
            if c is None:
                continue
            plan['order'].append(c); plan['p'][c] = eff[c]
            cur, step = _step(cur, n, c, cfg['components'][c], cfg, seed * 1000 + len(steps), ctx, len(steps),
                              plan['order'][:-1], eff[c], fp)
            step['slot'], step['cond'] = sl['name'], cond
            step['prev_exit'], step['prev_gained'] = (prev or {}).get('exit'), (prev['s_par'] - prev['s'] > 1e-9) if prev else None
            step['pkey'] = f'{c}|{cond}' if isinstance(cfg['components'][c]['p'], dict) else c
            fp = _fp_next(fp, step)
            steps.append(step); by_slot[sl['name']] = step
            if log_step:
                log_step(step)
        return cur, steps
    for pos, c in enumerate(plan['order']):
        cur, step = _step(cur, n, c, cfg['components'][c], cfg, seed * 1000 + pos, ctx, pos, plan['order'][:pos],
                          plan['p'][c], fp)
        step['pkey'] = c
        fp = _fp_next(fp, step)
        steps.append(step)
        if log_step:
            log_step(step)
    return cur, steps


def _fp_next(fp, step):
    """contact fingerprint of the current packing after a step: the step's output fp when it was kept, or when its
    output has the current side (within 1e-9: the same minimum, now settled) and none is known yet"""
    if step.get('fp') and (step['kept'] or (fp is None and step.get('s_out') is not None and abs(step['s_out'] - step['s_par']) <= 1e-9)):
        return step['fp']
    return fp


def raise_rows(st, ids, cfg=None, force=False, seed=None, write=True, log=print, trig='manual', on_result=None, extra=None):
    """raise each store packing in ids to cfg's level (one plan per packing) -> summary dict.  write=False: run and
    log, touch nothing in the store.  force: also rows already at the level (experiments).  on_result(pid, n, p0, p1,
    steps, plan): called per raised row (an experiment keeps its outputs).  extra(pid) -> dict or None (11-23): called
    as the row's unit starts; its fields go into the `info` of that unit's decision row and of every step row (a
    caller that chose the row logs how and why, e.g. a serving order or a randomised arm)"""
    from . import unitlog
    from .packing import Packing
    cfg = cfg or config()
    P = probs(cfg)
    ver, target = cfg['version'], cfg['status']
    seed = int(seed if seed is not None else (time.time_ns() ^ os.getpid()) % (1 << 31))
    rng = random.Random(seed)
    out = dict(rows=0, skipped=0, improved=0, new=0, cpu_s=0.0)
    for pid in ids:
        r = st.db.execute('SELECT id, n, s, coords, status, tags FROM packing WHERE id=?', (int(pid),)).fetchone()
        if r is None or (not force and done(cfg, r['status'], r['tags'])):
            out['skipped'] += 1
            continue
        n, s0 = int(r['n']), float(r['s'])
        p0 = Packing(s0, np.frombuffer(r['coords'], '<f8').reshape(-1, 3).copy())
        b = st.db.execute(f'SELECT min(s) FROM packing WHERE n=? AND {FEAS}', (n,)).fetchone()[0]
        b = min(float(b), s0) if b is not None else s0
        src = st.db.execute('SELECT source FROM sighting WHERE packing=? ORDER BY rowid LIMIT 1', (pid,)).fetchone()
        src = src[0] if src else None
        bk = bucket(cfg, src)
        if any(x in (r['tags'] or '') for x in cfg['select'].get('done_tags') or []):
            bk += '/old'                                           # already marked by the old converge step (force runs)
        useed = rng.randrange(1 << 30)
        plan = dict(_P=P) if 'slots' in cfg else draw_plan(cfg, P, random.Random(useed))
        common = dict(src='level', n0=n, n=n, pn=[n], s_best=b, trig=trig)
        xi = dict(extra(int(pid)) or {}) if extra else {}
        with unitlog.decision('level', par=[int(pid)], s_par=s0, seed=useed, **common) as d:
            def log_step(sp):
                unitlog.log(lvl='unit', arm=f"level.{sp['comp']}", did=d.uid, par=[int(pid)], s_par=sp['s_par'],
                            s=sp['s'], cpu=sp['cpu'], wall=sp['wall'], st=sp['st'], err=sp['err'], prop=sp['prop'],
                            prm=dict(stage=sp['stage'], chain=sp.get('params') or []), feas=sp['st'] in ('ok', 'rejected'),
                            t0=time.time() - sp['wall'], fp=sp.get('fp'),
                            info=dict(comp=sp['comp'], pos=sp['pos'], before=sp['before'], ver=ver, bucket=bk,
                                      kept=sp['kept'], s_out=sp['s_out'], start=int(pid), slot=sp.get('slot'),
                                      cond=sp.get('cond'), pkey=sp.get('pkey'), exit=sp.get('exit'),
                                      exits=sp.get('exits'), amb=sp.get('slp_amb'), amb_kept=sp.get('slp_amb_kept'),
                                      flip_lps=sp.get('slp_flip_lps'), slp_it=sp.get('slp_it'), flips=sp.get('flips'),
                                      fp_before=sp.get('fp_before'), same_fp=sp.get('same_fp'), tries=sp.get('tries'),
                                      prev_exit=sp.get('prev_exit'), prev_gained=sp.get('prev_gained'),
                                      try_s=sp.get('try_s') if (sp.get('tries') or 1) > 1 else None,
                                      mid_failed=sp.get('mid_failed'), **xi), **common)
            p1, steps = apply(p0, n, plan, cfg, seed=useed, log_step=log_step)
            plan.pop('_P', None)
            d.set(prop=plan['prop'], prm={k: plan[k] for k in ('order', 'incl', 'p', 'draws') if k in plan})
            cpu = sum(x['cpu'] for x in steps)
            better = float(p1.s) < s0 - float(cfg['keep']['store'])
            cid = was_new = None
            if write:
                params = dict(ver=ver, cfg=os.path.basename(cfg['_path']), order=plan['order'], incl=plan.get('incl'),
                              p=plan['p'], prop=plan['prop'], seed=useed,
                              steps=[[x['comp'], x['st'], x['kept'], x['s']] for x in steps])
                before = st.db.execute('SELECT MAX(id) FROM packing').fetchone()[0]
                cid = st.record(int(pid), f'{MECH}:{ver}', params, p1 if better else None, cpu, n=n,
                                s=float(p1.s), source=SOURCE, finder='ours', status=target, commit=False)
                was_new = cid is not None and cid > (before or 0)
                # 11-15: mark the row only when some step reached an fq outcome; a unit whose every step failed
                # (missing / broken fq, unknown stage, exceptions) leaves the row unmarked so a later pass retries it
                if not steps or any(x['st'] in ('ok', 'rejected', 'infeasible') for x in steps):
                    st.raise_status(int(pid), target, commit=False)
                st.db.commit()
            d.out(s=float(p1.s), cid=cid, cpu=cpu, info=dict(ver=ver, bucket=bk, src=(src or '')[:80],
                                                           status0=r['status'], kept=[x['comp'] for x in steps if x['kept']],
                                                           better=better, new=was_new, write=write, **xi))
        if on_result:
            on_result(int(pid), n, p0, p1, steps, plan)
        out['rows'] += 1; out['cpu_s'] += cpu
        out['improved'] += bool(better); out['new'] += bool(was_new)
        log(f"level {pid} n={n} {bk}: {' > '.join(plan['order']) or '(none)'}  {s0:.12f} -> {float(p1.s):.12f}"
            f"  ({s0 - float(p1.s):.2e}, {cpu:.1f} CPU-s){'  stored ' + str(cid) if better and write else ''}")
    out['cpu_s'] = round(out['cpu_s'], 1)
    return out


# ------------------------------------------------------------------ selection (react rule)

def select(st, cfg=None, ids=None, lo=None, hi=None):
    """[(id, n, s)]: feasible line-free sub-grid rows within select.tol of best(n), below the level, not a skipped
    familymap code, distinct at 1e-5 side, at most select.cap per n"""
    if PKDIR not in sys.path:
        sys.path.insert(0, PKDIR)
    from familymap import classify
    cfg = cfg or config()
    sel = cfg['select']
    lo = max(2, lo if lo is not None else sel['ns'][0]); hi = hi if hi is not None else sel['ns'][1]
    db, out = st.db, []
    if ids is not None:
        ids = [int(i) for i in ids]
        if not ids:
            return out
        q = ','.join('?' * len(ids))
        ns = sorted({n for (n,) in db.execute(f'SELECT DISTINCT n FROM packing WHERE id IN ({q})', ids)})
    else:
        ns = range(lo, hi + 1)
    for n in ns:
        if not lo <= n <= hi:
            continue
        k = math.ceil(math.sqrt(n) - 1e-12)
        b = db.execute(f'SELECT min(s) FROM packing WHERE n=? AND {FEAS} AND s<?', (n, k - 1e-9)).fetchone()[0]
        if b is None:
            continue
        q = f'SELECT id, s, coords, tags, status FROM packing WHERE n=? AND {FEAS} AND s<?'
        a = [n, min(b + float(sel['tol']), k - 1e-9)]
        if ids is not None:
            q += f" AND id IN ({','.join('?' * len(ids))})"; a += ids
        R, seen = [], set()
        for i, s, c, tags, status in db.execute(q + ' ORDER BY s', a):
            if round(s, 5) in seen:
                continue
            seen.add(round(s, 5))
            if done(cfg, status, tags):
                continue
            if classify(n, s, np.frombuffer(c, '<f8').reshape(-1, 3))['code'] in (sel.get('skip_codes') or ()):
                continue
            R.append((i, n, s))
        out += R[:int(sel['cap'])]
    return out


def queue(st, ids, cfg=None, prio='normal'):
    """react rule body: select among ids, queue pool units of cfg batch rows -> rows queued"""
    from . import tasks
    cfg = cfg or config()
    J = [i for i, _, _ in select(st, cfg, ids=ids)]
    B = int(cfg.get('batch') or 4)
    cmds = [[sys.executable, '-m', 'pk.level', 'raise', '--ids', *map(str, J[k:k + B])] for k in range(0, len(J), B)]
    if cmds:
        tasks.add('level', cmds, prio=prio, cwd=PKDIR)
    return len(J)


# ------------------------------------------------------------------ decay

def step_value(r, value='best'):
    """side gain of one step row that counts for the decay rule"""
    sp, s = r.get('s_par'), r.get('s')
    if sp is None or s is None:
        return 0.0
    if value == 'best' and r.get('s_best') is not None:
        return max(0.0, min(sp, r['s_best']) - s)
    return max(0.0, sp - s)


def decide(W, C, cfg_d, p0):
    """inclusion probability from W counted steps in C CPU-h -> (p, q, state)"""
    from scipy.stats import gamma
    y, a0 = float(cfg_d['yard']), float(cfg_d.get('a0', 1.0))
    q = float(gamma.sf(y, a0 + W, scale=1.0 / (a0 / y + C)))
    if C < float(cfg_d['pilot']):
        return p0, q, 'pilot'
    eps = float(cfg_d['eps'])
    if q < eps:
        return 0.0, q, 'off'
    if q > 1 - eps:
        return 1.0, q, 'on'
    return q, q, 'live'


def t_star(cfg_d):
    """CPU-h past the pilot after which a component with no counted step is off"""
    from scipy.stats import gamma
    a0, y = float(cfg_d.get('a0', 1.0)), float(cfg_d['yard'])
    return max(0.0, (gamma.ppf(1 - float(cfg_d['eps']), a0) - a0) / y)


def update(cfg=None, dirs=None, log=print):
    """re-read the unit log (incrementally: rows after the state's `upto`) and rewrite the state -> state"""
    from . import unitlog
    cfg = cfg or config()
    S = load_state(cfg)
    acc = S.setdefault('acc', {})
    upto = float(S.get('upto') or 0)
    since = time.strftime('%Y-%m-%d', time.gmtime(upto)) if upto else None
    dd = cfg['decay']; top = upto
    for d in (dirs or [None]):
        for r in unitlog.read(since=since, d=d):
            if r.get('src') != 'level' or r.get('lvl') != 'unit' or (r.get('t1') or 0) <= upto:
                continue
            info = r.get('info') or {}
            a = acc.setdefault(info.get('ver', '?'), {}).setdefault(info.get('pkey') or info.get('comp', '?'), dict(N=0, C=0.0, W=0, G=0.0))
            g = step_value(r, dd.get('value', 'best'))
            a['N'] += 1; a['C'] += (r.get('cpu') or 0) / 3600; a['W'] += g > float(dd['thr']); a['G'] += g
            top = max(top, r.get('t1') or 0)
    S['upto'] = top
    V = S.setdefault('versions', {}).setdefault(cfg['version'], {})
    for c, d in cfg['components'].items():
        cells = [(f'{c}|{k}', v) for k, v in d['p'].items()] if isinstance(d['p'], dict) else [(c, d['p'])]
        for key, p0 in cells:
            a = acc.get(cfg['version'], {}).get(key, dict(N=0, C=0.0, W=0, G=0.0))
            if d.get('fixed'):
                V[key] = dict(p=float(p0), state='fixed', **a)
                continue
            p, q, why = decide(a['W'], a['C'], dd, float(p0))
            V[key] = dict(p=p, q=q, state=why, **a)
    S['t'] = time.time(); S['cfg'] = cfg['_path']
    path = state_path(cfg)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + '.tmp', 'w') as o:
        json.dump(S, o, indent=1)
    os.replace(path + '.tmp', path)
    for c, v in V.items():
        log(f"  {c:12s} p {v['p']:.3f}  {v['state']:6s} N {v['N']:6d}  W {v['W']:5d}  {v['C']:.2f} CPU-h")
    return S


def maybe_update(cfg=None):
    cfg = cfg or config()
    p = state_path(cfg)
    if os.path.exists(p) and time.time() - os.path.getmtime(p) < 3600 * float(cfg['decay'].get('every_h', 1.0)):
        return None
    try:
        return update(cfg, log=lambda *a: None)
    except Exception as e:
        print(f'level: state update failed: {e!r}'[:300], file=sys.stderr)
        return None


# ------------------------------------------------------------------ report

def _rows(dirs, since=None, version=None):
    from . import unitlog
    U, D = [], {}
    for d in dirs or [None]:
        for r in unitlog.read(since=since, d=d):
            if r.get('src') != 'level':
                continue
            if version and (r.get('info') or {}).get('ver') != version:
                continue
            if r.get('lvl') == 'unit':
                U.append(r)
            elif r.get('lvl') == 'decision':
                D[r['uid']] = r
    return U, D


def _stats(rows, thr):
    g = [max(0.0, (r['s_par'] - r['s'])) for r in rows if r.get('s') is not None and r.get('s_par') is not None]
    gb = [step_value(r, 'best') for r in rows]
    cpu = sum(r.get('cpu') or 0 for r in rows) / 3600
    pos = sorted(x for x in g if x > 1e-9)
    tiny = [x for x in g if 1e-9 < x <= thr]
    N = len(rows)
    return dict(N=N, f7=sum(x > 1e-7 for x in g) / N if N else 0, f6=sum(x > thr for x in g) / N if N else 0,
                med=pos[len(pos) // 2] if pos else 0.0, tot=sum(x for x in g if x > thr), tiny_n=len(tiny), tiny=sum(tiny),
                wb=sum(x > thr for x in gb), gb=sum(gb), cpu=cpu, fail=sum(r.get('st') not in ('ok',) for r in rows),
                score=sum(x / math.sqrt(r['n']) for x, r in zip(g, rows) if x > thr))


HDR = (f"{'':34s} {'apps':>6s} {'>1e-7':>6s} {'>1e-6':>6s} {'med e-6':>8s} {'sum>1e-6 e-6':>12s} {'tiny n/sum e-6':>15s}"
       f" {'below best':>10s} {'CPU-h':>7s} {'e-6/CPU-h':>9s} {'fail':>5s}")


def _line(name, x):
    rate = x['tot'] * 1e6 / x['cpu'] if x['cpu'] > 0 else float('nan')
    return (f"{name[:34]:34s} {x['N']:6d} {x['f7']:6.1%} {x['f6']:6.1%} {x['med'] * 1e6:8.3f} {x['tot'] * 1e6:12.3f}"
            f" {x['tiny_n']:6d}/{x['tiny'] * 1e6:8.4f} {x['wb']:10d} {x['cpu']:7.3f} {rate:9.2f} {x['fail']:5d}")


def report(dirs=None, since=None, version=None, thr=1e-6, out=print):
    import collections
    U, D = _rows(dirs, since, version)
    out(f'level report: {len(U)} steps in {len(D)} units' + (f', version {version}' if version else '') +
        f'; gains in side units, counted > {thr:g}; "below best" = steps lowering min(row, best(n) at start) by > {thr:g}')
    groups = [('component', lambda r: r['info']['comp']),
              ('component x source', lambda r: f"{r['info']['comp']} | {r['info'].get('bucket')}"),
              ('component x n band', lambda r: f"{r['info']['comp']} | {band(r['n'])}"),
              ('component | given before', lambda r: f"{r['info']['comp']} | {'+'.join(sorted(r['info'].get('before') or [])) or '-'}")]
    for title, key in groups:
        G = collections.defaultdict(list)
        for r in U:
            G[key(r)].append(r)
        out(f'\n## {title}\n' + HDR)
        for k in sorted(G):
            out(_line(k, _stats(G[k], thr)))
    # whole units: by source, and the plan's ordered components
    for title, key in (('units by source', lambda d: (d.get('info') or {}).get('bucket')),
                       ('units by n band', lambda d: band(d['n'])),
                       ('units by plan', lambda d: ' > '.join((d.get('prm') or {}).get('order') or []) or '(none)')):
        G = collections.defaultdict(list)
        for d in D.values():
            if d.get('s') is not None:
                G[key(d)].append(d)
        out(f'\n## {title}\n' + HDR)
        for k in sorted(G, key=str):
            out(_line(str(k), _stats(G[k], thr)))
    if any((r.get('info') or {}).get('slot') for r in U):
        _report_slots(U, D, thr, out)
    # inclusion effect (inverse-propensity weighted, Hajek): unit outcome with c minus without c, 90 % bootstrap over units
    out(f'\n## inclusion effect on the unit result (IPW over units with 0 < p < 1; 90 % bootstrap over units, 400 draws)')
    out(f"{'component':12s} {'in/out':>9s} {'mean gain e-6 (in - out)':>34s} {'share > thr (in - out)':>30s} {'below best > thr (in - out)':>30s}")
    comps = sorted({c for d in D.values() for c in ((d.get('prm') or {}).get('incl') or {})})
    units = [d for d in D.values() if d.get('s') is not None and (d.get('prm') or {}).get('incl')]
    rng = np.random.default_rng(0)

    def eff(c, idx):
        acc = np.zeros((2, 4))
        for i in idx:
            d = units[i]; prm = d.get('prm') or {}
            p = (prm.get('p') or {}).get(c)
            if p is None or p <= 0 or p >= 1:
                continue
            g = max(0.0, d['s_par'] - d['s']); gb = max(0.0, min(d['s_par'], d.get('s_best', d['s_par'])) - d['s'])
            j, w = (0, 1 / p) if prm['incl'].get(c) else (1, 1 / (1 - p))
            acc[j] += w * np.array([1.0, g, g > thr, gb > thr])
        if acc[0, 0] == 0 or acc[1, 0] == 0:
            return None
        return acc[0, 1:] / acc[0, 0] - acc[1, 1:] / acc[1, 0]

    for c in comps:
        na = sum(1 for d in units if (d.get('prm') or {}).get('incl', {}).get(c) and 0 < (d['prm'].get('p') or {}).get(c, 1) < 1)
        nb = sum(1 for d in units if not (d.get('prm') or {}).get('incl', {}).get(c) and 0 < (d.get('prm') or {}).get('p', {}).get(c, 1) < 1)
        e0 = eff(c, range(len(units)))
        if e0 is None:
            out(f'{c:12s} {na:4d}/{nb:<4d}   (always or never included: no contrast)')
            continue
        B = [eff(c, rng.integers(0, len(units), len(units))) for _ in range(400)]
        B = np.array([b for b in B if b is not None])
        lo, hi = np.quantile(B, 0.05, axis=0), np.quantile(B, 0.95, axis=0)
        sc = (1e6, 1, 1)
        cells = [f'{e0[k] * sc[k]:+9.3g} [{lo[k] * sc[k]:+.3g}, {hi[k] * sc[k]:+.3g}]' for k in range(3)]
        out(f'{c:12s} {na:4d}/{nb:<4d} {cells[0]:>34s} {cells[1]:>30s} {cells[2]:>30s}')
    return U, D


def wilson(k, n, z=1.645):
    """90 % Wilson interval of k / n"""
    if not n:
        return (float('nan'), float('nan'))
    p = k / n; d = 1 + z * z / n; c = p + z * z / (2 * n); h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((c - h) / d, (c + h) / d)


def _report_slots(U, D, thr, out):
    """slot-mode sections: gating table, wins per CPU-h, hop / perturb fingerprints, exit reasons, slot IPW"""
    import collections
    def g(r): return max(0.0, r['s_par'] - r['s'])
    def gb(r): return max(0.0, min(r['s_par'], r.get('s_best', r['s_par'])) - r['s'])
    def cell(L):
        n = len(L); k7 = sum(g(r) > 1e-7 for r in L); k6 = sum(g(r) > thr for r in L); kb = sum(gb(r) > thr for r in L)
        lo, hi = wilson(k6, n); cpu = sum(r.get('cpu') or 0 for r in L) / 3600
        return (f"{n:5d} {k7 / n:6.1%} {k6 / n:6.1%} [{lo:5.1%}, {hi:5.1%}] {kb:4d} ({kb / n:5.1%}) {cpu:7.3f}"
                f" {kb / cpu if cpu else float('nan'):8.1f} {sum(r.get('cpu') or 0 for r in L) / n:7.1f}")
    H = f"{'N':>5s} {'>1e-7':>6s} {'>1e-6':>6s} {'90 % CI':>16s} {'below best':>11s} {'CPU-h':>7s} {'wins/CPU-h':>10s} {'CPU-s/app':>9s}"
    G = collections.defaultdict(list)
    for r in U:
        i = r['info']
        G[(i['comp'], str(i.get('prev_exit')), {True: 'gained', False: 'flat', None: '-'}[i.get('prev_gained')])].append(r)
    out(f'\n## gating: step gain given the previous step (exit reason, gained > 1e-9 or not)\n{"component | prev exit | prev":44s} ' + H)
    for k in sorted(G):
        out(f'{" | ".join(k)[:44]:44s} ' + cell(G[k]))
    G = collections.defaultdict(list)
    for r in U:
        G[(r['info']['comp'], str(r['info'].get('exit')))].append(r)
    out(f'\n## own exit reason (last settle of the step)\n{"component | exit":44s} ' + H)
    for k in sorted(G):
        out(f'{" | ".join(k)[:44]:44s} ' + cell(G[k]))
    out(f"\n## minimum identity (contact fingerprint fp of the step's settled output vs the current packing's)")
    out(f"{'component':16s} {'outputs':>7s} {'fp known':>8s} {'same fp':>8s} {'gain>1e-9: same / diff fp':>26s} {'gain>1e-6 diff fp':>17s}")
    G = collections.defaultdict(list)
    for r in U:
        if r['info'].get('s_out') is not None:
            G[r['info']['comp']].append(r)
    for c in sorted(G):
        L = G[c]; K = [r for r in L if r['info'].get('same_fp') is not None]
        sm = sum(r['info']['same_fp'] for r in K)
        gs = sum(1 for r in K if g(r) > 1e-9 and r['info']['same_fp']); gd = sum(1 for r in K if g(r) > 1e-9 and not r['info']['same_fp'])
        out(f"{c:16s} {len(L):7d} {len(K):8d} {sm:8d} {gs:12d} / {gd:<11d} {sum(1 for r in K if g(r) > thr and not r['info']['same_fp']):17d}")
    # IPW per component at its slot: units whose slot draw gave the component 0 < p < 1
    out(f'\n## inclusion effect at the slot (IPW, Hajek; unit outcome; 90 % bootstrap over units)')
    out(f"{'component':16s} {'in/out':>9s} {'mean gain e-6':>28s} {'share > thr':>26s} {'below best':>26s}")
    units = [d for d in D.values() if d.get('s') is not None and (d.get('prm') or {}).get('draws')]
    comps = sorted({c for d in units for x in d['prm']['draws'] for c in x['p']})
    rng = np.random.default_rng(0)

    def eff(c, idx):
        acc = np.zeros((2, 4))
        for i in idx:
            d = units[i]
            for x in d['prm']['draws']:
                p = x['p'].get(c)
                if p is None or p <= 0 or p >= 1:
                    continue
                y = max(0.0, d['s_par'] - d['s']); yb = max(0.0, min(d['s_par'], d.get('s_best', d['s_par'])) - d['s'])
                j, w = (0, 1 / p) if x['chose'] == c else (1, 1 / (1 - p))
                acc[j] += w * np.array([1.0, y, y > thr, yb > thr])
        if acc[0, 0] == 0 or acc[1, 0] == 0:
            return None
        return acc[0, 1:] / acc[0, 0] - acc[1, 1:] / acc[1, 0]
    for c in comps:
        na = sum(1 for d in units for x in d['prm']['draws'] if x['chose'] == c and 0 < x['p'].get(c, 0) < 1)
        nb = sum(1 for d in units for x in d['prm']['draws'] if c in x['p'] and x['chose'] != c and 0 < x['p'][c] < 1)
        e0 = eff(c, range(len(units)))
        if e0 is None:
            out(f'{c:16s} {na:4d}/{nb:<4d}  (no contrast)'); continue
        B = np.array([b for b in (eff(c, rng.integers(0, len(units), len(units))) for _ in range(300)) if b is not None])
        lo, hi = np.quantile(B, 0.05, axis=0), np.quantile(B, 0.95, axis=0); sc = (1e6, 1, 1)
        out(f'{c:16s} {na:4d}/{nb:<4d} ' + ' '.join(f'{e0[k] * sc[k]:+9.3g} [{lo[k] * sc[k]:+.3g}, {hi[k] * sc[k]:+.3g}]'.rjust(26) for k in range(3)))


# ------------------------------------------------------------------ CLI

def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sp = ap.add_subparsers(dest='cmd', required=True)
    p = sp.add_parser('raise'); p.add_argument('--ids', nargs='+', type=int, required=True)
    p.add_argument('--force', action='store_true'); p.add_argument('--seed', type=int); p.add_argument('--dry', action='store_true')
    p.add_argument('--config'); p.add_argument('--store')
    p = sp.add_parser('select'); p.add_argument('--ns', default=None); p.add_argument('--ids', nargs='*', type=int)
    p.add_argument('--config'); p.add_argument('--store')
    p = sp.add_parser('plan'); p.add_argument('--config')
    p = sp.add_parser('update'); p.add_argument('--config'); p.add_argument('--dir', nargs='*')
    p = sp.add_parser('report'); p.add_argument('--dir', nargs='*'); p.add_argument('--since'); p.add_argument('--version')
    a = ap.parse_args(argv)
    cfg = config(getattr(a, 'config', None))
    if a.cmd in ('raise', 'select'):
        from .store import Store
        st = Store(a.store) if a.store else Store()
        if a.cmd == 'raise':
            print(json.dumps(raise_rows(st, a.ids, cfg, force=a.force, seed=a.seed, write=not a.dry)))
        else:
            lo, hi = (map(int, a.ns.split('-')) if a.ns else (None, None))
            J = select(st, cfg, ids=a.ids, lo=lo, hi=hi)
            print(f'{len(J)} rows over {len({n for _, n, _ in J})} n')
    elif a.cmd == 'plan' and 'slots' in cfg:
        P = probs(cfg)
        print(f"{cfg['_path']}: version {cfg['version']}, status {cfg['status']}, slots in order")
        for sl in cfg['slots']:
            print(f"  slot {sl['name']}")
            for c in sl['_alts']:
                d = cfg['components'][c]
                print(f"    {c:14s} {d['stage'][:60]:60s} p {P[c]}{' x' + str(d['tries']) if d.get('tries') else ''}")
        sp_ = slot_space(cfg, P, lambda c: dict(s_par=1.0, s=1.0, exit='stall'))
        print(f'{len(sp_)} paths when every step is flat (exit stall), propensities sum {sum(x for _, x in sp_):.12f}; '
              f"zero-yield cutoff {t_star(cfg['decay']):.2f} CPU-h past a {cfg['decay']['pilot']} CPU-h pilot")
    elif a.cmd == 'plan':
        P = probs(cfg)
        sp_ = plan_space(cfg, P)
        print(f"{cfg['_path']}: version {cfg['version']}, status {cfg['status']}, order {cfg.get('order', 'shuffle')}")
        for c, d in cfg['components'].items():
            print(f"  {c:12s} {d['stage']:24s} p {P[c]:.3f} (config {float(d['p']):.3f}{', fixed' if d.get('fixed') else ''})")
        print(f'{len(sp_)} plans, propensities sum {sum(x for _, x in sp_):.12f}; '
              f"zero-yield cutoff {t_star(cfg['decay']):.2f} CPU-h past a {cfg['decay']['pilot']} CPU-h pilot")
    elif a.cmd == 'update':
        update(cfg, dirs=a.dir)
    elif a.cmd == 'report':
        report(a.dir, a.since, a.version)


if __name__ == '__main__':
    main()
