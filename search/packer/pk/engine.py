"""Engine: persistent fq worker + explicit quench options + the proposal pipeline (screen -> classify -> polish).

  fq = FQ()                                   # one per process; restarts itself if fq dies
  r = fq.quench(packing, QOpt(loosen=1.02, pit=8, flip_top=0))   -> QResult(packing, stats)

Knobs (all in QOpt; None = fq default):
  loosen   dilation before the ALM screen (pressure release: 1.0 none, 1.02 / 1.05 looser)
  mu0, mu_max, tol, skin, outer      ALM penalty schedule (mu0 = initial stiffness: low = soft, exploring)
  pit, flip_top, stag_tol, stag_w, rmax, r0, rmin, cc_tol   SLP polish (pit = iterations; flip_top = corner-corner
           branch search width, 0 = none; stag_tol = stop when the side stalls)
  no_alm   polish only (input already feasible);  no_polish   ALM only
  kick, seed   gaussian kick inside fq (x, y: sigma; angle: 20 sigma degrees)

One fq call path (10-14): every production fq quench goes through `fq_quench(inp, opt, mode=...)` with a QOpt, and
`QOpt.args()` is the one place fq flags are built (`QOpt.from_args` parses flag lists, fq's last-wins semantics).
mode='subprocess' (`fq quench --in A --out B FLAGS`; production: spawn cost ~0.1 %) or 'serve' (the persistent
worker above; the battery).  Same flags -> byte-identical packing output in both modes (checked 10-14,
tasks/packer-arch-2026-10-14/refactor-check.md).
"""
from __future__ import annotations
import atexit, hashlib, random, threading, json, math, os, subprocess, time, zlib
from dataclasses import dataclass, field, fields, asdict, replace
import numpy as np
from .packing import Packing

HERE = os.path.dirname(os.path.abspath(__file__))
FQ_BIN = os.environ.get('PK_FQ', os.path.join(HERE, '..', 'target', 'release', 'fq'))


@dataclass(frozen=True)
class QOpt:
    loosen: float | None = None
    mu0: float | None = None
    mu_max: float | None = None
    tol: float | None = None
    skin: float | None = None
    outer: int | None = None
    pit: int | None = None
    flip_top: int | None = None
    stag_tol: float | None = None
    stag_w: int | None = None
    rmax: float | None = None
    r0: float | None = None
    rmin: float | None = None
    cc_tol: float | None = None
    kick: float | None = None
    seed: int | None = None
    no_alm: bool = False
    no_polish: bool = False
    shrink: bool = False
    rect_dx: float | None = None     # container [0, s + dx] x [0, s + dy] (10-12)
    rect_dy: float | None = None
    round_r0: float | None = None    # soft-to-rigid pre-stage (fq --round-*)
    round_compress: bool = False
    round_steps: int | None = None
    soft_a0: float | None = None     # soft squares (log aspect) pre-stage (fq --soft-*; 10-12)
    soft_compress: bool = False
    soft_steps: int | None = None
    soft_kick: float | None = None
    hold_f: float | None = None
    # the rest of fq's quench flags (10-14: QOpt covers every flag `fq quench` reads)
    round_kick: float | None = None
    round_p: float | None = None
    round_loosen: float | None = None
    round_maxit: int | None = None   # 10-24 (RS1): inner L-BFGS budget per hardening step (fq default 4000 / 1e-13)
    round_gtol: float | None = None
    round_press: bool = False        # side free (ALM quench) at every hardening step instead of a held box
    round_press_outer: int | None = None   # outer ALM iterations per press step (fq default: the stage's 60)
    round_kick_peak: float | None = None   # kick sigma round_kick * exp(-((r - peak) / w)^2)
    round_kick_w: float | None = None
    soft_p: float | None = None
    d0: float | None = None          # --shrink schedule
    dmin: float | None = None
    hops: int | None = None          # --shrink hopping (10-15): kicks per failed shrink step
    hop_sigma: float | None = None
    hop_k: int | None = None
    vtol: float | None = None
    tr_grow: float | None = None
    tr_shrink: float | None = None
    sqp: bool = False
    finish: bool = False
    ident: bool = False
    deadline: float | None = None    # 10-25: wall s; fq stops every phase there and returns the repaired state
    traj: bool = False               # 10-25: record (outer, s, viol, mu, sec) of the rounded compress quench
    v: bool = False                  # verbose (stderr)
    dump_lp: str | None = None       # subprocess mode only (fq main)
    freeze: str | None = None        # frozen square indices, e.g. "0-99,105" (10-22)
    anchor_x: str | None = None      # frozen squares whose x follows the right wall (same syntax; 11-08)
    anchor_y: str | None = None      # frozen squares whose y follows the top wall (11-08)
    groups: str | None = None        # reduced-DOF groups: "rigid:0-99;trans:100-150" or "@path"
    groups_round_only: bool = False  # release --groups after --round-r0 pre-stage (full-DOF final quench + SLP)
    # 11-09 ALM convergence knobs (fq alm_opt; None / False = the plain quench, bit for bit)
    alm_exit_mu: float | None = None     # early exit needs mu >= this (fq 1e3, above the default mu_max 1e2)
    alm_gtol_c: float | None = None      # inner tolerance max(gtol_min, c / sqrt(mu)) (fq 1e-2, 1e-11)
    alm_gtol_min: float | None = None
    alm_gtol_viol: float | None = None   # inner tolerance also <= this x the previous max violation
    alm_kkt: float | None = None         # stop at max violation < tol and inner |grad L| < this
    alm_safeguard: bool = False          # multiplier update only after a sufficient violation decrease
    alm_stall: float | None = None       # stop after 3 outers with |ds| < this and violation < alm_stall_viol (fq 1e-4)
    alm_stall_viol: float | None = None
    alm_final_only: bool = False         # the knobs and mu_max apply to the final quench only (not the pre-stages)

    def args(self):
        out = []
        for k, v in asdict(self).items():
            flag = '--' + k.replace('_', '-')
            if isinstance(v, bool):
                if v: out.append(flag)
            elif v is not None:
                out += [flag, repr(v) if isinstance(v, float) else str(v)]
        return out

    def but(self, **kw):
        return replace(self, **kw)

    @classmethod
    def from_args(cls, tokens, base=None):
        """fq flag list (e.g. ['--loosen', '1.0', '--no-alm'] or a --polish-extra string's split) -> QOpt, on top of
        `base`.  Last occurrence wins (fq's `arg` uses rposition).  Unknown flags raise."""
        kw, toks, i = {}, list(tokens), 0
        types = {f.name: str(f.type) for f in fields(cls)}
        while i < len(toks):
            t = toks[i]
            name = t[2:].replace('-', '_') if t.startswith('--') else None
            if name not in types:
                raise ValueError(f'unknown fq flag {t!r} in {toks}')
            ty = types[name]
            if ty == 'bool':
                kw[name] = True; i += 1; continue
            if i + 1 >= len(toks):
                raise ValueError(f'fq flag {t} needs a value')
            v = toks[i + 1]
            kw[name] = int(v) if ty.startswith('int') else float(v) if ty.startswith('float') else str(v)
            i += 2
        return replace(base if base is not None else cls(), **kw)

    def with_args(self, tokens):
        """self with fq flags `tokens` applied on top (they win, as when appended to fq's argv)."""
        return QOpt.from_args(tokens, base=self)


# the explorer's two stages (explore.py 10-08 recipe)
SCREEN = QOpt(pit=8, flip_top=0)            # + loosen drawn per proposal
POLISH = QOpt(no_alm=True, loosen=1.0)
# deep polish of a feasible layout (compose2 / rectlib seam polish; fresh re-polish with pit=2000)
POLISH_DEEP = POLISH.but(flip_top=64, pit=600)


@dataclass
class QResult:
    p: Packing | None
    stats: dict
    sec: float

    @property
    def ok(self):
        mg, mw = self.stats.get('min_gap'), self.stats.get('min_wall')
        return self.p is not None and (mg is not None and mg >= 0) and (mw is not None and mw >= 0)

    @property
    def s(self):
        return self.p.s if self.p is not None else math.inf

    @property
    def fp(self):
        return self.stats.get('fp')


def _proc_cpu(pid):
    """CPU seconds (user + system, all threads) of a live process, from /proc; None if unreadable"""
    try:
        with open(f'/proc/{pid}/stat') as f:
            v = f.read().rsplit(')', 1)[1].split()
        return (int(v[11]) + int(v[12])) / os.sysconf('SC_CLK_TCK')
    except (OSError, ValueError, IndexError):
        return None


class _Watchdog(threading.Thread):
    """Kill `proc` once it has used `cpu_limit` CPU seconds since start() (or after `wall` s, the hang guard).
    Same interface as threading.Timer for FQ.request (cancel(), is_alive()); records why in `why`."""

    def __init__(self, proc, cpu_limit, wall, why, poll=0.25):
        super().__init__()
        self.proc, self.cpu_limit, self.wall, self.why, self.poll = proc, cpu_limit, wall, why, poll
        self._stop_ev = threading.Event()

    def cancel(self):
        self._stop_ev.set()

    def run(self):
        c0, t0 = _proc_cpu(self.proc.pid), time.time()
        while not self._stop_ev.wait(self.poll):
            c = _proc_cpu(self.proc.pid)
            if c is not None and c0 is not None and c - c0 > self.cpu_limit:
                self.why.append(f'cpu limit ({self.cpu_limit:g} s CPU)'); self.proc.kill(); return
            if self.wall and time.time() - t0 > self.wall:
                self.why.append(f'timeout ({self.wall:g} s wall)'); self.proc.kill(); return


class FQ:
    """Persistent `fq serve` child.  Not thread-safe; use one per process."""

    def __init__(self, binary=FQ_BIN):
        self.binary = binary
        self.proc = None
        self.calls = 0
        atexit.register(self.close)

    def _start(self):
        self.proc = subprocess.Popen([self.binary, 'serve'], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                     stderr=subprocess.DEVNULL, text=True, bufsize=1 << 16)

    def close(self):
        if self.proc is not None:
            try:
                self.proc.stdin.close(); self.proc.wait(timeout=5)
            except Exception:
                self.proc.kill()
            self.proc = None

    def quench(self, p: Packing, opt: QOpt = QOpt(), timeout: float | None = 3600.0,
               cpu_limit: float | None = None) -> QResult:
        """One quench.  `timeout` (wall s, None = none) kills a hung fq child (it is restarted on the next call); the
        result is then an error QResult with error='timeout ...'.  The 1 h default is a hang guard, not a budget.
        `cpu_limit` (s of the child's CPU during this request; 10-20): a budget that doesn't depend on machine load
        (a wall limit cuts quenches short when the machine is busy: EV2's 60 s wall limit, PACKER "Load noise")."""
        t0 = time.time()
        stats, head, rows, _ = self.request(opt, p.s, p.sq, timeout, cpu_limit)
        if head is None:
            return QResult(None, stats, time.time() - t0)
        n, s = head.split()
        q = Packing(float(s), np.array([r.split() for r in rows], float), meta=dict(parent=p.meta.get('id')))
        return QResult(q, stats, time.time() - t0)

    def request(self, opt: QOpt, s, sq, timeout: float | None = 3600.0, cpu_limit: float | None = None):
        """Raw request: -> (stats, 'n s' header line, n row lines, the JSON line) as fq printed them ({:.17} / {:.15},
        the same text as `fq quench --out` / its stdout); (stats with 'error', None, None, None) on failure."""
        if self.proc is None or self.proc.poll() is not None:
            self._start()
        proc = self.proc
        why = []
        if cpu_limit is None:
            timer = threading.Timer(timeout, proc.kill) if timeout else None
        else:                                         # watchdog: the child's CPU during this request, plus the wall guard
            timer = _Watchdog(proc, cpu_limit, timeout, why)
        if timer:
            timer.daemon = True; timer.start()
        req = ['quench ' + ' '.join(opt.args()), f'{len(sq)} {float(s)!r}']
        req += [f'{float(x)!r} {float(y)!r} {float(a)!r}' for x, y, a in sq]
        try:
            self.proc.stdin.write('\n'.join(req) + '\n'); self.proc.stdin.flush()
            head = self.proc.stdout.readline()
            if not head:
                raise EOFError('fq died')
            stats = json.loads(head)
            if 'error' in stats:
                self.proc.stdout.readline()
                return stats, None, None, None
            nl = self.proc.stdout.readline()
            n, _ = nl.split()
            rows = [self.proc.stdout.readline() for _ in range(int(n))]
            end = self.proc.stdout.readline().strip()
            assert end == 'END', end
        except (EOFError, BrokenPipeError, json.JSONDecodeError, AssertionError, ValueError) as e:
            timed_out = timer is not None and not timer.is_alive() and proc.poll() is not None
            self.close()
            err = (why[0] if why else f'timeout ({timeout:g} s)') if timed_out else repr(e)[:200]
            return dict(error=err), None, None, None
        finally:
            if timer:
                timer.cancel()
        self.calls += 1
        return stats, nl, rows, head


_FQ = None


def fq() -> FQ:
    """Process-wide worker (lazily started; safe in ProcessPoolExecutor workers)."""
    global _FQ
    if _FQ is None:
        _FQ = FQ()
    return _FQ


# ---------------------------------------------------------------- the one fq call path (10-14)

def write_cfg(path, s, sq, mod90=False):
    """fq input file: `n s` then `x y deg` rows, every number repr(float) (exact).  mod90: angles written mod 90 (as
    mcmin.write_deg / hop.quench always did; fq reads either)."""
    with open(path, 'w') as f:
        f.write(f'{len(sq)} {float(s)!r}\n' + ''.join(
            f'{float(x)!r} {float(y)!r} {float(a % 90 if mod90 else a)!r}\n' for x, y, a in sq))


def read_cfg(path):
    """fq output file -> (s, [(x, y, deg)]) as Python floats (n/d fractions accepted, as mcmin.load_deg)."""
    from fractions import Fraction
    L = [l.split() for l in open(path) if l.strip() and not l.startswith('#')]
    f = lambda v: float(Fraction(v)) if '/' in v else float(v)
    n, s = int(L[0][0]), f(L[0][1])
    return s, [(f(a), f(b), f(c)) for a, b, c, *_ in L[1:n + 1]]


@dataclass
class FQRun:
    """One `fq quench` (either mode).  stdout = fq's stdout (the JSON line; serve mode: the same line + newline),
    out = the output file (fq's --out text, byte-identical in both modes) or None if fq wrote none.
    cached: the result came from the result cache (PK_FQ_CACHE), not from running fq."""
    argv: list
    returncode: int
    stdout: str
    stderr: str
    out: str | None
    cached: bool = False

    def stats(self, whole=False):
        """fq's JSON (last stdout line; whole=True: json.loads(stdout), as hop.quench always parsed it)."""
        return json.loads(self.stdout) if whole else json.loads(self.stdout.strip().splitlines()[-1])

    def read(self):
        return read_cfg(self.out)


def fq_cmd(inp, out, opt: QOpt, binary=None):
    """`fq quench` argv: [fq, quench, --in, INP, --out, OUT, *opt.args()] (fqreplay's recorder relies on this order)."""
    return [binary or FQ_BIN, 'quench', '--in', inp] + (['--out', out] if out else []) + opt.args()


# ---------------------------------------------------------------- result cache (11-14; off by default)
# PK_FQ_CACHE=DIR turns it on: a quench whose (fq binary content, mode, flags, FQ_* environment, input file bytes) was
# seen before returns the stored stdout and output file instead of running fq.  fq is deterministic given those (a kick
# carries its seed in the flags), so a hit is bit-identical to a re-run, by construction.  A run is stored only if it
# exited 0, wrote an output file and did not stop at --deadline (a wall-clock cut is not a function of the input); runs
# with --dump-lp (a side effect) or --v are never cached.  Entries: DIR/ab/<sha256>.z (zlib of a JSON {stdout, out}),
# written to a temp file and renamed (atomic: concurrent workers at most write the same entry twice).  Bounded:
# PK_FQ_CACHE_MB (default 2000); about one write in 200 checks the total and deletes the least recently used entries
# (mtime, refreshed on every hit) down to 80 %.  A corrupt or vanished entry is a miss.
_BIN_HASH = {}


def _bin_hash(path):
    """sha256 of the fq binary's bytes, cached per (path, size, mtime)"""
    st = os.stat(path)
    k = (os.path.realpath(path), st.st_size, st.st_mtime_ns)
    if k not in _BIN_HASH:
        h = hashlib.sha256()
        with open(path, 'rb') as f:
            for b in iter(lambda: f.read(1 << 20), b''):
                h.update(b)
        _BIN_HASH[k] = h.hexdigest()
    return _BIN_HASH[k]


def fq_sha(binary=None):
    """short sha256 (12 hex chars) of the fq binary, cached per (path, size, mtime)"""
    return _bin_hash(binary or FQ_BIN)[:12]


def _cache_dir():
    return os.environ.get('PK_FQ_CACHE') or None


def _cache_key(binary, mode, opt: QOpt, inp_bytes):
    if opt.dump_lp or opt.v:
        return None
    env = sorted((k, v) for k, v in os.environ.items() if k.startswith('FQ_'))
    h = hashlib.sha256()
    h.update(json.dumps([_bin_hash(binary), mode, opt.args(), env]).encode())
    h.update(b'\0'); h.update(inp_bytes)
    return h.hexdigest()


def _cache_get(key):
    p = os.path.join(_cache_dir(), key[:2], key + '.z')
    try:
        with open(p, 'rb') as f:
            d = json.loads(zlib.decompress(f.read()))
        os.utime(p)                                   # LRU: the newest use
        return d
    except (OSError, ValueError, zlib.error):
        return None


def _cache_put(key, stdout, out_text):
    d = os.path.join(_cache_dir(), key[:2])
    try:
        os.makedirs(d, exist_ok=True)
        tmp = os.path.join(d, f'.{key}.{os.getpid()}.{threading.get_ident()}.tmp')   # unique per process and thread
        with open(tmp, 'wb') as f:
            f.write(zlib.compress(json.dumps(dict(stdout=stdout, out=out_text)).encode(), 1))
        os.replace(tmp, os.path.join(d, key + '.z'))
        if random.random() < 1 / 200:
            _cache_prune()
    except OSError:
        pass


def _cache_prune():
    cap = float(os.environ.get('PK_FQ_CACHE_MB', 2000)) * 1e6
    ents = []
    for root, _, files in os.walk(_cache_dir()):
        for fn in files:
            if fn.endswith('.z'):
                try:
                    st = os.stat(os.path.join(root, fn)); ents.append((st.st_mtime, st.st_size, os.path.join(root, fn)))
                except OSError:
                    pass
    tot = sum(e[1] for e in ents)
    if tot <= cap:
        return
    for _, sz, p in sorted(ents):
        try:
            os.remove(p); tot -= sz
        except OSError:
            pass
        if tot <= 0.8 * cap:
            break


def _cacheable(stdout):
    try:
        st = json.loads(stdout.strip().splitlines()[-1])
    except (ValueError, IndexError):
        return False
    return 'error' not in st and not st.get('deadline')


def fq_quench(inp, opt: QOpt = QOpt(), *, out=None, tmp=None, mode='subprocess', binary=None, timeout=None,
              mod90=False) -> FQRun:
    """The one fq quench call.  inp = input file path, a Packing, or (s, sq) (written to tmp/a.txt; mod90 = angles
    mod 90 in that file).  out = output file (default tmp/b.txt).  mode 'subprocess' (production) runs
    `fq quench --in --out FLAGS` (a timeout raises subprocess.TimeoutExpired, as subprocess.run does); 'serve' sends
    the same packing + flags to this process's `fq serve` worker and writes fq's output text to `out` (on error /
    timeout: returncode 1, stderr = the error, out None).  Same flags + same input -> byte-identical output file."""
    if isinstance(inp, Packing):
        inp = (inp.s, inp.sq)
    if out is None:
        out = os.path.join(tmp, 'b.txt')
    if mode == 'subprocess':
        if not isinstance(inp, str):
            path = os.path.join(tmp, 'a.txt')
            write_cfg(path, inp[0], inp[1], mod90=mod90)
            inp = path
        argv = fq_cmd(inp, out, opt, binary)
        key = None
        if _cache_dir():
            with open(inp, 'rb') as f:
                key = _cache_key(binary or FQ_BIN, mode, opt, f.read())
            hit = key and _cache_get(key)
            if hit:
                with open(out, 'w') as f:
                    f.write(hit['out'])
                return FQRun(argv, 0, hit['stdout'], '', out, cached=True)
        r = subprocess.run(argv, capture_output=True, text=True, timeout=timeout)
        res = FQRun(argv, r.returncode, r.stdout, r.stderr, out if os.path.exists(out) else None)
        if key and res.returncode == 0 and res.out and _cacheable(res.stdout):
            with open(res.out) as f:
                _cache_put(key, res.stdout, f.read())
        return res
    if mode != 'serve':
        raise ValueError(mode)
    if opt.dump_lp:
        raise ValueError('dump_lp needs mode=subprocess')
    if isinstance(inp, str):
        s, sq = read_cfg(inp)
    else:
        s, sq = inp
        if mod90:
            sq = [(x, y, a % 90) for x, y, a in sq]
    w = fq() if binary is None or binary == FQ_BIN else _worker(binary)
    stats, head, rows, js = w.request(opt, s, sq, timeout if timeout is not None else 3600.0)
    argv = ['serve:quench'] + opt.args()
    if head is None:
        return FQRun(argv, 1, '', stats.get('error', ''), None)
    with open(out, 'w') as f:
        f.write(head + ''.join(rows))
    return FQRun(argv, 0, js, '', out)


_WORKERS = {}


def _worker(binary):
    if binary not in _WORKERS:
        _WORKERS[binary] = FQ(binary)
    return _WORKERS[binary]
