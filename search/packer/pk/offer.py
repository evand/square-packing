"""One store-facing call for scripts (11-17): read packings with `load`, keep results with `offer`.

Types: P(n) = a feasible packing of n squares (max SAT penetration <= FEAS), P~(n) = maybe feasible (a stage's or a
build's raw output).  `offer` takes a P~(n) and writes it only if it is a P(n) that passes an admission rule; turning a
P~(n) into a P(n) (a relax) is the caller's job: offer never relaxes.

    from pk.offer import load, offer, ro, Sink, replay
    p = load('best:204')                       # or a store id, 'id:123', a packing file, an .npy of (x, y, deg) rows
    o = offer(q, source='run:myrun', parent=p.meta['id'], move='my chain')   # q: Packing
    o.written, o.why, o.id, o.gap_best         # why: 'infeasible' | 'count' | 'not better' (None when written)

Admission (`admit`), "below" = events.below (relative tolerance events.WIN_RTOL, the event loop's rule):
  'best'    below the store's best feasible side at n (none stored at n: admitted)
  'parent'  below the parent's side (parent required)
  'window'  s < best + window * sqrt(n): `window` is a score gap (side / sqrt n), the unit of the event loop's
            `window` / `admit_window` (none stored at n: admitted)
  'any'     every feasible packing
An infeasible packing, or one with the wrong count when n is given, writes nothing (no 'infeasible' row: Store.add's
rejection memory is not used here).  A written packing gets the sighting (source, ref), its tags, the parent link (also
backfilled on an existing row without one, as sources.import_paths does) and, with `move` and `parent`, one move-log
row (child = its id).  A packing that is not written writes nothing at all, so calling offer on every output is cheap:
a count check, one max_pen, one indexed read.

File mode (no store writes): `offer(..., store=Sink(DIR))` appends admitted offers to DIR/offers.jsonl (verdict
against a read-only view of the store plus the sink's own earlier offers); `replay(DIR)` later sends them through
`offer` into the store, in file order, from where the last replay stopped.

Store handles: `ro()` is a read-only Store (sqlite mode=ro) on the store that `PK_STORE` names, the same file as
`Store()`; its write methods raise sqlite3.OperationalError.  Test: pk/tests/test_offer.py.
"""
from __future__ import annotations
import fcntl, json, math, os, sqlite3, time
from dataclasses import dataclass
import numpy as np
from . import store as _S
from .events import WIN_RTOL, below          # noqa: F401  (WIN_RTOL re-exported: the one win tolerance)
from .packing import Packing, read
from .stages import FEAS_PEN as FEAS         # the one feasibility bar (max SAT penetration), = the store's pen <= 1e-9

ADMIT = ('best', 'parent', 'window', 'any')


def feasible(p: Packing) -> bool:
    """p is a P(p.n): max SAT penetration (walls and pairs) <= FEAS"""
    return bool(p.max_pen() <= FEAS)


def store_path() -> str:
    """the store file Store() opens (PK_STORE, read when pk.store was imported)"""
    return _S.DEFAULT


class RO(_S.Store):
    """read-only Store: the read methods (get, best, query, frontier, ...) on a mode=ro connection; no schema run"""
    def __init__(self, path=None):
        self.db = sqlite3.connect(f'file:{path or store_path()}?mode=ro', uri=True, timeout=60)
        self.db.row_factory = sqlite3.Row

    def close(self):
        self.db.close()


def ro(path=None) -> RO:
    """read-only Store handle on PK_STORE's store (or `path`); close() it, or use it in a `with closing(...)`"""
    return RO(path)


def _npy(path) -> Packing:
    """an .npy of (x, y, deg) rows: side = the bounding box of the squares from the origin"""
    X = np.asarray(np.load(path), float).reshape(-1, 3)
    th = np.radians(X[:, 2]); e = 0.5 * (np.abs(np.cos(th)) + np.abs(np.sin(th)))
    return Packing(float(max((X[:, 0] + e).max(), (X[:, 1] + e).max())), X, meta=dict(path=str(path)))


def load(ref, st=None) -> Packing:
    """ref: a store id (int or digits, or 'id:N'), 'best:N' (Store.best(N): the rule of `pk.py get best:N`), or a file
    path (pk.packing.read formats, or .npy rows of x, y, deg).  Store packings carry meta id, n, status, parent, tags.
    st: an open Store / RO (else one is opened read-only for this call)."""
    if isinstance(ref, Packing):
        return ref
    r = str(ref)
    is_id = isinstance(ref, (int, np.integer)) or r.isdigit() or r.startswith('id:')
    if is_id or r.startswith('best:'):
        h = st or ro()
        try:
            if r.startswith('best:'):
                p = h.best(int(r[5:]))
                if p is None:
                    raise KeyError(f'no feasible packing stored at n={r[5:]}')
                return p
            return h.get(int(r[3:] if r.startswith('id:') else r))
        finally:
            if st is None:
                h.close()
    if r.endswith('.npy'):
        return _npy(r)
    p = read(r)
    if p is None:
        raise ValueError(f'{r}: not a packing file')
    return p


@dataclass
class Offer:
    written: bool
    why: str | None = None         # 'infeasible' | 'count' | 'not better' when not written
    id: int | None = None          # store id when written to the store (None in file mode)
    created: bool | None = None    # a new store row (False: the packing was already stored)
    s: float | None = None
    pen: float | None = None
    gap_best: float | None = None  # s - the store's best side at n before this offer (None: nothing at n)
    gap_parent: float | None = None
    status: str | None = None      # the store row's status after the write
    sink: str | None = None        # file mode: the offers file it was appended to


class Sink:
    """file mode: offers go to DIR/offers.jsonl; the verdict reads the store read-only (plus this sink's own offers)"""
    def __init__(self, dir, path=None):
        self.dir, self.path = dir, path
        self.file = os.path.join(dir, 'offers.jsonl')
        self.best = {}                                   # n -> lowest side this sink has taken (as a store write would)
        self._ro = None
        os.makedirs(dir, exist_ok=True)

    def view(self):
        if self._ro is None:
            self._ro = ro(self.path)
        return self._ro

    def append(self, row):
        line = json.dumps(row) + '\n'
        with open(self.file, 'a') as f:
            fcntl.flock(f, fcntl.LOCK_EX)
            f.write(line); f.flush()
            fcntl.flock(f, fcntl.LOCK_UN)

    def close(self):
        if self._ro is not None:
            self._ro.close(); self._ro = None


def _best_s(db, n):
    """the store's best side at n by Store.best's rule (status != 'infeasible', lowest s)"""
    r = db.execute("SELECT MIN(s) FROM packing WHERE n=? AND status!='infeasible'", (n,)).fetchone()
    return None if r is None or r[0] is None else float(r[0])


def offer(p: Packing, *, source, parent=None, ref=None, move=None, tags=(), admit='best', window=None, n=None,
          store=None, params=None, cpu=None) -> Offer:
    """write p to the store if it is feasible (and has n squares, when n is given) and passes `admit` (module doc).
    store: None (PK_STORE's store, opened for the write only), an open Store (the caller's; not closed), or a Sink.
    move (with parent): also one move-log row (params, cpu: the drawn parameters and measured CPU-s)."""
    if admit not in ADMIT:
        raise ValueError(f'admit is one of {ADMIT}, not {admit!r}')
    if admit == 'parent' and parent is None:
        raise ValueError("admit='parent' needs a parent store id")
    if admit == 'window' and window is None:
        raise ValueError("admit='window' needs window (a score gap: side / sqrt n)")
    s = float(p.s)
    if n is not None and p.n != n:
        return Offer(False, 'count', s=s)
    pen = float(p.max_pen())
    if not pen <= FEAS:                                  # NaN too
        return Offer(False, 'infeasible', s=s, pen=pen)
    sink = store if isinstance(store, Sink) else None
    view = (sink.view() if sink else store if store is not None
            else ro() if os.path.exists(store_path()) else _S.Store(store_path()))   # no store file yet: create it
    try:
        bs = _best_s(view.db, p.n)
        if sink and p.n in sink.best:
            bs = sink.best[p.n] if bs is None else min(bs, sink.best[p.n])
        ps = None
        if parent is not None:
            r = view.db.execute('SELECT s FROM packing WHERE id=?', (int(parent),)).fetchone()
            if r is None:
                raise ValueError(f'parent {parent} is not in the store')
            ps = float(r[0])
    finally:
        if sink is None and store is None:
            view.close()
    gb = None if bs is None else s - bs
    gp = None if ps is None else s - ps
    ok = (admit == 'any' or (admit == 'best' and (bs is None or below(s, bs)))
          or (admit == 'parent' and below(s, ps))
          or (admit == 'window' and (bs is None or s < bs + window * math.sqrt(p.n))))
    if not ok:
        return Offer(False, 'not better', s=s, pen=pen, gap_best=gb, gap_parent=gp)
    if sink:
        sink.append(dict(n=p.n, s=s, s_str=p.s_str, sq=p.sq.tolist(), source=source, parent=parent, ref=ref, move=move,
                         tags=sorted(set(tags)), admit=admit, window=window, params=params, cpu=cpu, t=time.time()))
        sink.best[p.n] = s if p.n not in sink.best else min(s, sink.best[p.n])
        return Offer(True, s=s, pen=pen, gap_best=gb, gap_parent=gp, sink=sink.file)
    st = store if store is not None else _S.Store(store_path())
    try:
        pid, created = st.add(p, source, ref=ref, parent=parent, tags=tuple(tags), pre=dict(pen=pen), commit=False)
        if not created and parent is not None:           # sources.import_paths: backfill a missing parent link
            st.db.execute('UPDATE packing SET parent=? WHERE id=? AND parent IS NULL AND id != ?', (parent, pid, parent))
        if move is not None and parent is not None:
            st.record(parent, move, params, pid, cpu or 0.0, run=source.removeprefix('run:'), s=s, commit=False)
        status = st.db.execute('SELECT status FROM packing WHERE id=?', (pid,)).fetchone()[0]
        st.db.commit()
    finally:
        if store is None:
            st.close()
    return Offer(True, id=pid, created=created, s=s, pen=pen, gap_best=gb, gap_parent=gp, status=status)


def replay(dir, store=None) -> list:
    """send DIR/offers.jsonl (a Sink's file) through offer into the store, in file order, from the line the last
    replay stopped at (DIR/offers.replayed holds that count) -> [Offer]"""
    f, mark = os.path.join(dir, 'offers.jsonl'), os.path.join(dir, 'offers.replayed')
    done = int(open(mark).read().strip() or 0) if os.path.exists(mark) else 0
    lines = open(f).read().splitlines() if os.path.exists(f) else []
    out = []
    for line in lines[done:]:
        r = json.loads(line)
        q = Packing(r['s'], np.array(r['sq'], float), r.get('s_str'))
        out.append(offer(q, source=r['source'], parent=r.get('parent'), ref=r.get('ref'), move=r.get('move'),
                         tags=r.get('tags') or (), admit=r.get('admit', 'best'), window=r.get('window'), n=r['n'],
                         store=store, params=r.get('params'), cpu=r.get('cpu')))
        done += 1
        with open(mark, 'w') as m:
            m.write(str(done))
    return out
