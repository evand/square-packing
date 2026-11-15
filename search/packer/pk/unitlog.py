"""Per-unit decision / outcome log (11-14): one row per unit of work, from every generator, coordinator and rule.

A *unit* is one application of an arm (a stage chain, a generator draw, a rule's step) to its inputs, ending in at most
one candidate output.  A *decision* is the allocation choice that caused a group of units (a coordinator round, a
rule firing, a claim): a row of the same type with lvl='decision', whose uid the units carry as `did`.  Rows are
append-only JSON lines in `runs/unitlog/<YYYY-MM-DD>.jsonl` (UTC day; `$PK_UNITLOG` = another directory, 'off' = no
rows).  They never touch the store or the event db, so logging adds no write load to either (the store's write lock is
already contended by the nightly backup).  Writers append one line per row under an flock on the day file (safe for
any number of concurrent processes).  A failure to log never fails the unit: it is counted (`FAILS`, and a line in
`runs/unitlog/failures.log`).

Row fields (schema v1; absent = unknown):
  v, uid, lvl ('unit' | 'decision' | 'pool': one per pool unit, written by pk/tasks.py with its command, CPU and exit
  status | 'aggregate': a backfilled row standing for many units), pool (the pool unit '<campaign>:<id>' the writing
  process runs in), did (the decision this row belongs to), src (the writer: coordinator / driver),
  campaign (pool campaign, for joining pool CPU), trig (what caused it: 'campaign:<name>', 'rule:<name>:<row id>',
  'unit:<uid>', 'manual'), arm (the stage chain or generator arm), av (the arm's declared version: an integer bumped by
  hand when the arm's behaviour changes, from the writer's arm registry; absent = 0, which is also every row written
  before versions were declared; analyses pool tries by (arm, av), not by code hash), code (versions of the public repo and every plugin
  repo: '<hash>[+<dirty hash>]'), host, pid, t0, t1 (epoch s), cpu, wall (s; process CPU incl. waited children),
  n0 (input n), n (landing n), par (inputs: store ids as ints; other inputs as strings, see REFS), pn (their n),
  s_par (main parent's side), s_best (the landing n's best side at the start, when known), prm (parameters actually
  drawn, JSON), seed, prop (propensity of the choice, when there is one), bud (budget), st (status, STATUS),
  s (output side), cid (output store id when stored), fp (fingerprint / basin id), feas (output feasible), rep
  (output was repaired: fill / relax after the structural step), raw (path of the kept pre-repair state), fl (flags,
  FLAGS), err, info (anything else).

REFS (an input that is not a store row still gets a resolvable reference):
  int            store packing id; one removed by dedupe resolves through dedup(old -> rep) (pk/ident.resolve_old)
  'u:<uid>[#k]'  the k-th output of an earlier unit in this log (an in-memory chain state: its row has s, n, fp, raw)
  'f:<path>'     a file (relative to search/packer); 't:<name>@<version>' a table / library (composer tables)
  'h:<hash>'     a packing identified by its canonical hash only

  with unitlog.unit('relax.round.15c.p5', src='mydriver', did=d, n0=n, par=[pid], s_par=s0, seed=seed) as u:
      u.draw(r0=0.1)                       # every value drawn, as drawn
      ...
      u.out(s=s1, cid=cid, feas=True)      # status 'ok' unless given; an exception -> status 'exception', re-raised

  python3 -m pk.unitlog stats [--since YYYY-MM-DD]       rows per day / src / lvl / st, CPU-h, write failures
  python3 -m pk.unitlog tail [N]                         the last N rows
"""
from __future__ import annotations
import datetime, fcntl, gzip, hashlib, itertools, json, math, os, socket, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
PKDIR = os.path.dirname(HERE)                                      # search/packer
_ENV = os.environ.get('PK_UNITLOG', '')
OFF = _ENV == 'off'
DIR = os.path.abspath(_ENV) if _ENV and not OFF else os.path.join(PKDIR, 'runs', 'unitlog')
KEEP_RAW = os.environ.get('PK_UNITLOG_RAW', '') == '1'             # keep pre-repair states (off by default; ~8 B x 3 x n)
V = 1
STATUS = ('ok', 'none', 'diverged', 'exception', 'rejected', 'infeasible', 'timeout')
#   ok: an output (stored or not); none: the arm produced nothing (empty region, no design); diverged: the solver failed
#   or left overlap; rejected: an output refused by verify / dedupe / admission; infeasible: output with pen > tol
BELOW = 1e-7          # side: "below its parent"
DISTINCT = 1e-6       # side: an output this close to its parent or to the best is not a distinct hit
NEAR = (1e-4, 1e-3)   # side: near hits of the n's best at the start
WIN = 1e-6            # side: a new best that counts
FLAGS = ('below', 'near4', 'near3', 'best6')
FAILS = 0             # rows this process failed to write
WRITTEN = 0
_ids = itertools.count()
_code = None
_warned = False


# ------------------------------------------------------------------ ids, versions

def new_id(prefix='u'):
    """unique without coordination: ms clock, pid, a per-process counter"""
    return f'{prefix}{int(time.time() * 1000):x}.{os.getpid():x}.{next(_ids):x}'


def _git(d, *a):
    return subprocess.run(['git', '-C', d, *a], capture_output=True, text=True, timeout=20).stdout


def repo_version(d):
    """'<short HEAD>' plus '+<hash of the uncommitted code diff>' when tracked .py / .rs / .yaml files differ from HEAD
    or untracked .py files exist; None outside a repo"""
    try:
        h = _git(d, 'rev-parse', '--short=10', 'HEAD').strip()
        if not h:
            return None
        diff = _git(d, 'diff', 'HEAD', '--', '*.py', '*.rs', '*.yaml')
        new = _git(d, 'ls-files', '--others', '--exclude-standard', '--', '*.py')
        if diff or new:
            h += '+' + hashlib.sha1((diff + new).encode()).hexdigest()[:8]
        return h
    except Exception:
        return None


def plugin_dirs():
    env = os.environ.get('PK_PLUGINS')
    ds = env.split(os.pathsep) if env else [os.path.join(PKDIR, '..', '..', '..', 'plugins', 'packer')]
    return [os.path.abspath(d) for d in ds if d and os.path.isdir(d)]


def code_version():
    """{'pub': version, '<plugin dir name>': version, ...}: computed once per process (~10-30 ms of git)"""
    global _code
    if _code is None:
        c = {'pub': repo_version(PKDIR)}
        for d in plugin_dirs():
            c[os.path.basename(os.path.dirname(d)) or d] = repo_version(d)
        _code = c
    return _code


# ------------------------------------------------------------------ writing

def _day(t=None):
    return datetime.datetime.fromtimestamp(time.time() if t is None else t, datetime.timezone.utc).strftime('%Y-%m-%d')


def _jd(o):
    if hasattr(o, 'tolist'):
        return o.tolist()
    if isinstance(o, (set, frozenset, tuple)):
        return list(o)
    return str(o)


def _clean(x):
    """floats: inf / nan -> None (strict JSON); numpy scalars -> python"""
    if isinstance(x, float):
        return x if math.isfinite(x) else None
    if isinstance(x, dict):
        return {str(k): _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if hasattr(x, 'item') and not hasattr(x, '__len__'):
        return _clean(x.item())
    return x


def write(row):
    """append one row (dict) -> True if written.  Never raises."""
    global FAILS, WRITTEN, _warned
    if OFF:
        return False
    try:
        line = (json.dumps(_clean(row), separators=(',', ':'), default=_jd) + '\n').encode()
        os.makedirs(DIR, exist_ok=True)
        fd = os.open(os.path.join(DIR, _day(row.get('t1') or row.get('t0')) + '.jsonl'), os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o644)
        try:
            fcntl.flock(fd, fcntl.LOCK_EX)
            os.write(fd, line)
        finally:
            os.close(fd)                                           # closing releases the lock
        WRITTEN += 1
        return True
    except Exception as e:
        FAILS += 1
        try:
            if not _warned:
                print(f'unitlog: write failed ({e!r:.200}); counted in {os.path.join(DIR, "failures.log")}', file=sys.stderr, flush=True)
                _warned = True
            os.makedirs(DIR, exist_ok=True)
            with open(os.path.join(DIR, 'failures.log'), 'a') as f:
                f.write(json.dumps(dict(t=time.time(), pid=os.getpid(), err=repr(e)[:300], uid=row.get('uid'),
                                        src=row.get('src'), arm=str(row.get('arm'))[:80])) + '\n')
        except Exception:
            pass
        return False


def flags(s, s_par=None, s_best=None, same_n=True):
    """below parent (same n only), near hits of the n's best at 1e-4 / 1e-3 (distinct from parent and best), new best
    by more than WIN"""
    out = []
    if s is None:
        return out
    if same_n and s_par is not None and s < s_par - BELOW:
        out.append('below')
    if s_best is not None:
        distinct = (s_par is None or abs(s - s_par) > DISTINCT) and abs(s - s_best) > DISTINCT
        if distinct and s <= s_best + NEAR[0]:
            out.append('near4')
        if distinct and s <= s_best + NEAR[1]:
            out.append('near3')
        if s < s_best - WIN:
            out.append('best6')
    return out


def _cpu():
    import resource
    a, b = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    return a.ru_utime + a.ru_stime + b.ru_utime + b.ru_stime


def finish(row):
    """fill v / uid / host / pid / code / flags in a row dict (in place) -> row"""
    row.setdefault('v', V)
    row.setdefault('uid', new_id('d' if row.get('lvl') == 'decision' else 'u'))
    row.setdefault('lvl', 'unit')
    row.setdefault('host', socket.gethostname())
    row.setdefault('pid', os.getpid())
    if row.get('lvl') != 'pool':
        row.setdefault('pool', os.environ.get('PK_POOL_UNIT'))   # the pool unit this process runs in (pk/tasks.py)
    if 'code' not in row:
        row['code'] = code_version()
    if 'fl' not in row and row.get('s') is not None:
        n0, n = row.get('n0'), row.get('n')
        row['fl'] = flags(row['s'], row.get('s_par'), row.get('s_best'), same_n=n0 is None or n is None or n0 == n)
    return {k: v for k, v in row.items() if v is not None}


def log(**row):
    """one complete row in one call (adapters, coordinators that hold the numbers) -> uid (None if not written)"""
    try:
        row.setdefault('t1', time.time())
        r = finish(row)
    except Exception:
        r = row
    return r.get('uid') if write(r) else None


class Unit:
    """an open unit: draw() as values are drawn, out() with the outcome, close() (or the with block) writes the row.
    CPU is this process's (threads and waited children included) between open and close unless cpu= is given."""

    def __init__(self, arm, lvl='unit', **kw):
        self.row = dict(v=V, uid=kw.pop('uid', None) or new_id('d' if lvl == 'decision' else 'u'), lvl=lvl, arm=arm,
                        t0=time.time(), **kw)
        self.row['prm'] = dict(kw.get('prm') or {})
        self.uid = self.row['uid']
        try:
            self._c0 = _cpu()
        except Exception:
            self._c0 = None
        self.closed = False

    def draw(self, **kw):
        """record drawn values (merged into prm)"""
        try:
            self.row['prm'].update(kw)
        except Exception:
            pass
        return self

    def set(self, **kw):
        """any other field (n, s_best, par, info, ...)"""
        self.row.update(kw)
        return self

    def out(self, st=None, **kw):
        """the outcome: st (STATUS; default 'ok' with an output side s, else 'none'), s, n, cid, fp, feas, rep, raw,
        err, info"""
        self.row.update(kw, st=st or ('ok' if kw.get('s') is not None else 'none'))
        return self

    def keep_raw(self, sq, side=None):
        """save a pre-repair state when PK_UNITLOG_RAW=1 -> path or None"""
        if not KEEP_RAW:
            return None
        try:
            import numpy as np
            d = os.path.join(DIR, 'raw', _day()); os.makedirs(d, exist_ok=True)
            p = os.path.join(d, self.uid + '.npz')
            np.savez_compressed(p, sq=np.asarray(sq, float), s=np.nan if side is None else float(side))
            self.row['raw'] = os.path.relpath(p, PKDIR)
            return p
        except Exception:
            return None

    def close(self, **kw):
        if self.closed:
            return self.uid
        self.closed = True
        try:
            self.row.update(kw)
            self.row['t1'] = time.time()
            self.row.setdefault('wall', round(self.row['t1'] - self.row['t0'], 3))
            if 'cpu' not in self.row and self._c0 is not None:
                self.row['cpu'] = round(_cpu() - self._c0, 3)
            self.row.setdefault('st', 'none' if self.row.get('s') is None else 'ok')
            r = finish(self.row)
        except Exception:
            r = self.row
        return self.uid if write(r) else None

    def __enter__(self):
        return self

    def __exit__(self, et, ev, tb):
        if et is not None:
            self.row['st'] = 'timeout' if et is TimeoutError else 'exception'
            self.row['err'] = repr(ev)[:300]
        self.close()
        return False


def unit(arm, **kw):
    return Unit(arm, **kw)


def decision(arm, **kw):
    return Unit(arm, lvl='decision', **kw)


# ------------------------------------------------------------------ reading

def files(since=None, until=None, d=None):
    d = d or DIR
    if not os.path.isdir(d):
        return []
    out = []
    for f in sorted(os.listdir(d)):
        day = f.split('.')[0]
        if not (f.endswith('.jsonl') or f.endswith('.jsonl.gz')) or len(day) != 10:
            continue
        if (since and day < since[:10]) or (until and day > until[:10]):
            continue
        out.append(os.path.join(d, f))
    return out


def read(since=None, until=None, d=None, path=None):
    """rows, oldest file first (a torn last line is skipped)"""
    for f in ([path] if path else files(since, until, d)):
        op = gzip.open if f.endswith('.gz') else open
        with op(f, 'rt') as fo:
            for l in fo:
                try:
                    yield json.loads(l)
                except Exception:
                    continue


def stats(rows):
    import collections
    c = collections.defaultdict(lambda: [0, 0.0])
    for r in rows:
        k = (_day(r.get('t1') or r.get('t0') or 0), r.get('src'), r.get('lvl'), r.get('st'))
        c[k][0] += 1; c[k][1] += (r.get('cpu') or 0) / 3600 if r.get('lvl') == 'unit' else 0
    return c


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('cmd', choices=['stats', 'tail'])
    ap.add_argument('arg', nargs='?')
    ap.add_argument('--since'); ap.add_argument('--dir')
    a = ap.parse_args(argv)
    if a.cmd == 'stats':
        for k, (k_, h) in sorted(stats(read(a.since, d=a.dir)).items(), key=lambda x: tuple(map(str, x[0]))):
            print(f'{k[0]}  {str(k[1]):24s} {str(k[2]):9s} {str(k[3]):10s} {k_:8d} rows {h:8.2f} CPU-h')
        fl = os.path.join(a.dir or DIR, 'failures.log')
        print('write failures:', sum(1 for _ in open(fl)) if os.path.exists(fl) else 0)
    else:
        import collections
        for r in collections.deque(read(a.since, d=a.dir), maxlen=int(a.arg or 10)):
            print(json.dumps(r)[:400])


if __name__ == '__main__':
    main()
