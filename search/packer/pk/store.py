"""Packing store: every packing we touch (register, pending issues, other people's repos, our runs and candidates) in one
sqlite file, deduplicated up to box symmetry, with provenance (sightings), status and tags.

Tables
  packing(id, hash UNIQUE, n, s, s_str, coords BLOB f64 (n,3), status, s_exact, fp, ntilted, grid, pen, parent, tags, added)
  sighting(packing, source, finder, ref, kind, added)   -- where a packing was seen (many per packing)
  frontier(n, s, s_str, finder, source, ref, pending, updated[, claimed])  -- the CLAIMS table, one row per (n, source)
  claim_log(n, source, s, s_str, finder, ref, claimed, seen, at)  -- 12-06: claim HISTORY, append-only beside the
                                           claims table (every new or changed claim, plus backdated rows a source loads
                                           with log_claims); claims_at(t) = the board at time t.  Times are UTC text
                                           'YYYY-MM-DDTHH:MM:SSZ' (utc_text); created only by `pk.py claimlog --migrate --apply`
  source(name, prefix, public, kind, label, url, finder, note, added, updated)  -- 12-05: which sighting sources are
                                           public (registry below; created only by `pk.py sources --migrate --apply`)
  basin(n, key, cls, S, status, added)  -- exactsolve verdict per screened f64 side key (f'{s:.9f}'): a lookup cache,
                                           not a minimum (pk/identity.py)
  minimum(n, key, S, cls, status, src, pid, added, updated)  -- one row per exact minimum (10-11): key = identity.min_key(S)
                                           (1e-17), cls certified | weak; census / "new minimum" counts read this table
  copy(n, side_key, min_key, via, added)  -- a screened side that descends / solves to a minimum (copies of one minimum)
  expansion(packing, n, mechanism, params, run, cpu_s, nprop, best_s, frontier_s, added, child)  -- ledger (10-14): CPU
                                           spent expanding a store packing (one row per lineage root x run) and the best side
                                           its descendants reached; every driver writes it, parent pickers read it.  10-27:
                                           also the move log, one row per application of a move (mechanism = the move,
                                           e.g. a relax spec), written whether or not it gained (child = the stored output,
                                           NULL when nothing better came out); tried() asks whether a packing has had a move
  nearmiss(packing, n, s, frontier, gap, origin, status, added, updated, best_s, best_pid, cpu_s, note)  -- near-miss
                                           queue (10-14, pk/nearmiss.py): our packings within ~1e-3 of frontier_now(n);
                                           status queued / running / done / candidate / failed; drained by `pk.py finish`
  packing.cluster  -- region label for parent sampling (10-14; definition from analysis/similarity110.md), NULL = unset

status: raw (imported, f64-feasible within tol) < screened < polished < level1 (a convergence policy applied, pk/level.py)
< certified; or not-min / infeasible / unresolved.
"""
from __future__ import annotations
import collections, datetime, json, math, os, sqlite3
import numpy as np
from .packing import Packing

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT = os.environ.get('PK_STORE', os.path.join(HERE, '..', 'runs', 'store.sqlite'))
RANK = dict(infeasible=-1, raw=0, screened=1, polished=2, unresolved=2, **{'not-min': 3}, weak=4, certified=5,
            level1=2.5)
# level1 (11-14, pk/level.py): one draw of a convergence policy was applied (which components: the move log, mechanism
# 'level:<version>').  Not a local-minimum claim.  Above 'polished' because rows marked polished by older pipelines are
# measurably not converged (they get raised); below the exact verdicts.  A later policy that should redo level1 rows
# gets a new name here with a higher rank (below 3).
VERDICTS = ('unresolved', 'not-min', 'weak', 'certified')   # exact verdicts: never replaced by a policy mark (level1)


def upgrades(new, old):
    """status new replaces old: a higher rank, never on an infeasible row, never an exact verdict by a non-verdict
    (11-15: 'unresolved' ranks 2 < level1 2.5)"""
    if old == 'infeasible' or (old in VERDICTS and new not in VERDICTS):
        return False
    return RANK.get(new, 0) > RANK.get(old, 0)

SCHEMA = """
CREATE TABLE IF NOT EXISTS packing (
  id INTEGER PRIMARY KEY, hash TEXT UNIQUE NOT NULL, n INTEGER NOT NULL, s REAL NOT NULL, s_str TEXT,
  coords BLOB NOT NULL, status TEXT NOT NULL DEFAULT 'raw', s_exact TEXT, fp TEXT, ntilted INTEGER, grid INTEGER,
  pen REAL, parent INTEGER, tags TEXT NOT NULL DEFAULT '[]', added TEXT NOT NULL);
CREATE INDEX IF NOT EXISTS packing_ns ON packing(n, s);
CREATE INDEX IF NOT EXISTS packing_added ON packing(added);       -- 10-26: "what is new since T" (incremental refreshes)
CREATE TABLE IF NOT EXISTS sighting (
  packing INTEGER NOT NULL REFERENCES packing(id), source TEXT NOT NULL, finder TEXT, ref TEXT, kind TEXT, added TEXT,
  UNIQUE(packing, source, ref));
CREATE INDEX IF NOT EXISTS sighting_src ON sighting(source);
CREATE TABLE IF NOT EXISTS basin (
  n INTEGER NOT NULL, key TEXT NOT NULL, cls TEXT NOT NULL, S TEXT, status TEXT, added TEXT, UNIQUE(n, key));
CREATE TABLE IF NOT EXISTS minimum (
  n INTEGER NOT NULL, key TEXT NOT NULL, S TEXT NOT NULL, cls TEXT NOT NULL, status TEXT, src TEXT, pid INTEGER,
  added TEXT, updated TEXT, UNIQUE(n, key));
CREATE TABLE IF NOT EXISTS copy (
  n INTEGER NOT NULL, side_key TEXT NOT NULL, min_key TEXT NOT NULL, via TEXT, added TEXT, UNIQUE(n, side_key, min_key));
CREATE TABLE IF NOT EXISTS piece (
  id INTEGER PRIMARY KEY, hash TEXT UNIQUE NOT NULL, m INTEGER NOT NULL, d REAL NOT NULL, h REAL NOT NULL,
  coords BLOB NOT NULL, status TEXT NOT NULL DEFAULT 'raw', pen REAL, source TEXT NOT NULL, ref TEXT,
  tags TEXT NOT NULL DEFAULT '[]', added TEXT NOT NULL);
CREATE INDEX IF NOT EXISTS piece_mdh ON piece(m, d, h);
CREATE TABLE IF NOT EXISTS expansion (
  id INTEGER PRIMARY KEY, packing INTEGER NOT NULL REFERENCES packing(id), n INTEGER NOT NULL, mechanism TEXT NOT NULL,
  params TEXT, run TEXT, cpu_s REAL NOT NULL, nprop INTEGER, best_s REAL, frontier_s REAL, added TEXT NOT NULL);
CREATE INDEX IF NOT EXISTS expansion_pk ON expansion(packing);
CREATE INDEX IF NOT EXISTS expansion_n ON expansion(n);
CREATE TABLE IF NOT EXISTS nearmiss (
  packing INTEGER PRIMARY KEY REFERENCES packing(id), n INTEGER NOT NULL, s REAL NOT NULL, frontier REAL, gap REAL,
  origin TEXT, status TEXT NOT NULL DEFAULT 'queued', added TEXT NOT NULL, updated TEXT, best_s REAL, best_pid INTEGER,
  cpu_s REAL, note TEXT);
CREATE INDEX IF NOT EXISTS nearmiss_st ON nearmiss(status, gap);
CREATE TABLE IF NOT EXISTS sync (
  key TEXT PRIMARY KEY, value TEXT, at TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS frontier (
  n INTEGER NOT NULL, s REAL NOT NULL, s_str TEXT, finder TEXT, source TEXT NOT NULL, ref TEXT, pending INTEGER NOT NULL,
  packing INTEGER, updated TEXT, UNIQUE(n, source));
"""


# Sighting sources that mean "someone published this packing" (10-17: the one definition; fresh, nearmiss, ingest,
# eventbench and distinct used to carry their own copies, eventbench's without watch:, and every one let pool:ours, our
# own seed pool, count as public).
# 12-05: the definition lives in the store's `source` table (the registry below) once `pk.py sources --migrate --apply`
# has created it; PUBLIC / PRIVATE are the fallback while the table is absent (and the generic seed rows).
PUBLIC = ('register', 'pending:', 'kingbird', 'pool:', 'watch:')
PRIVATE = ('pool:ours',)

# ---------- source registry (12-05) ----------
# One row per source prefix (prefix=1: every source starting with `name`) or exact source (prefix=0).  The most specific
# row that matches a sighting's source decides (an exact row, then the longest prefix); a source no row matches is
# private.  public 0/1; kind (register, issue, catalogue, repo, seed pool, notebook, claim list, ...), label, url (on a
# prefix row it may be a template; exact rows carry a resolved url or NULL), finder: descriptive, for credit lines and
# listings.  Only `public` changes what the code computes.
SOURCE_SCHEMA = """
CREATE TABLE IF NOT EXISTS source (
  name TEXT NOT NULL, prefix INTEGER NOT NULL, public INTEGER NOT NULL, kind TEXT, label TEXT, url TEXT, finder TEXT,
  note TEXT, added TEXT, updated TEXT, UNIQUE(name, prefix));
"""
# generic seed rows: exactly today's PUBLIC / PRIVATE (the migration writes these; plugins add their own)
SEED = [dict(name='register', prefix=1, public=1, kind='register', label='the register'),
        dict(name='pending:', prefix=1, public=1, kind='issue', label='an open register issue (pending review)'),
        dict(name='kingbird', prefix=1, public=1, kind='catalogue', label="Ellsworth's catalogue"),
        dict(name='pool:', prefix=1, public=1, kind='seed pool', label='a seed pool of public packings'),
        dict(name='watch:', prefix=1, public=1, kind='repo', label='a watched public repository'),
        dict(name='pool:ours', prefix=0, public=0, kind='seed pool', label='our own seed pool')]
_LEGACY = [dict(r, kind=None, label=None) for r in SEED]
REGISTRY_TTL = 60.0              # s: a cached registry is re-validated (one tiny query) at most this often


def _q(s):
    return "'" + s.replace("'", "''") + "'"


def _match_sql(col, r):
    """SQL: column `col` matches registry row r (case-sensitive; a prefix as an index-friendly range)"""
    if not r['prefix']:
        return f'{col} = {_q(r["name"])}'
    if not r['name']:
        return f'{col} IS NOT NULL'
    hi = r['name'][:-1] + chr(ord(r['name'][-1]) + 1)
    return f'({col} >= {_q(r["name"])} AND {col} < {_q(hi)})'


class Sources:
    """The registry as loaded from one store (or the fallback constants: `legacy` True)."""

    def __init__(self, rows, legacy=False):
        self.rows = [dict(r) for r in rows]
        self.legacy = legacy
        self.exact = {r['name']: r for r in self.rows if not r['prefix']}
        self.prefixes = sorted((r for r in self.rows if r['prefix']), key=lambda r: -len(r['name']))
        self._sql = {}

    def lookup(self, source):
        """the registry row that decides `source` (exact, else the longest prefix), or None"""
        if source is None:
            return None
        r = self.exact.get(source)
        if r is not None:
            return r
        for r in self.prefixes:
            if source.startswith(r['name']):
                return r
        return None

    def is_public(self, source):
        r = self.lookup(source)
        return bool(r and r['public'])

    def _parent(self, r):
        """the nearest less specific row that matches every source r matches (None at the top)"""
        for q in self.prefixes:
            if q is not r and r['name'].startswith(q['name']) and (len(q['name']) < len(r['name']) or not r['prefix']):
                return q
        return None

    def sql(self, alias='g'):
        """one SQL condition: sighting `alias` has a public source"""
        if alias in self._sql:
            return self._sql[alias]
        if self.legacy:                  # the table is absent: today's string, byte for byte
            s = ('((' + ' OR '.join(f"{alias}.source LIKE '{p}%'" for p in PUBLIC) + ')'
                 + ''.join(f" AND {alias}.source != '{x}'" for x in PRIVATE) + ')')
        else:
            col = f'{alias}.source'
            terms = []
            for r in self.rows:
                if not r['public']:
                    continue
                par = self._parent(r)
                if par is not None and par['public']:
                    continue             # covered by its parent's term
                t = _match_sql(col, r)
                if r['prefix']:          # minus the private rows below it
                    ex = [q for q in self.rows if not q['public'] and q['name'].startswith(r['name'])
                          and (len(q['name']) > len(r['name']) or not q['prefix'])]
                    t += ''.join(f' AND NOT {_match_sql(col, q)}' for q in ex)
                terms.append(f'({t})')
            s = '(' + (' OR '.join(terms) if terms else '0') + ')'
        self._sql[alias] = s
        return s

    def like_patterns(self, sources=()):
        """the public set as a tuple of LIKE patterns ('x%' = a prefix, 'x' = exact) with no negations, for callers
        that bind patterns as parameters.  A public prefix with private rows below it is expanded to the exact public
        names among `sources` (every distinct sighting source under it), so the tuple is exact for those sources."""
        out = []
        for r in self.rows:
            if not r['public']:
                continue
            par = self._parent(r)
            if par is not None and par['public']:
                continue
            ex = [q for q in self.rows if not q['public'] and r['prefix'] and q['name'].startswith(r['name'])
                  and (len(q['name']) > len(r['name']) or not q['prefix'])]
            if not r['prefix']:
                out.append(r['name'])
            elif not ex:
                out.append(r['name'] + '%')
            else:
                out += sorted(s for s in sources if s.startswith(r['name']) and self.is_public(s))
        return tuple(out)


_REG = {}                         # id(connection) -> (connection, Sources, stamp, checked at)


def _stamp(db):
    try:
        return tuple(db.execute('SELECT count(*), max(updated) FROM source').fetchone())
    except sqlite3.OperationalError:  # no table
        return None


def registry(db=None):
    """the Sources of store connection `db` (None: the default store, read-only); the fallback constants when the
    table is absent or empty.  Cached per connection, re-validated at most every REGISTRY_TTL seconds."""
    import time
    if db is None:
        db = _default_ro()
        if db is None:
            return Sources(_LEGACY, legacy=True)
    t = time.time()
    c = _REG.get(id(db))
    if c is not None and c[0] is db and t - c[3] < REGISTRY_TTL:
        return c[1]
    stamp = _stamp(db)
    if c is not None and c[0] is db and c[2] == stamp:
        _REG[id(db)] = (db, c[1], stamp, t)
        return c[1]
    if stamp is None or not stamp[0]:
        S = Sources(_LEGACY, legacy=True)
    else:
        cur = db.execute('SELECT * FROM source')
        cols = [d[0] for d in cur.description]
        S = Sources([dict(zip(cols, r)) for r in cur])
    _REG[id(db)] = (db, S, stamp, t)
    return S


_DEFAULT_RO = []


def _default_ro():
    if not _DEFAULT_RO:
        if not os.path.exists(DEFAULT):
            return None
        _DEFAULT_RO.append(sqlite3.connect(f'file:{DEFAULT}?mode=ro', uri=True, timeout=60, check_same_thread=False))
    return _DEFAULT_RO[0]


def is_public(source, db=None):
    """sighting source `source` is public (the registry of store connection `db`, default: the default store)"""
    return registry(db).is_public(source)


def public_sql(alias='g', db=None):
    """SQL condition: sighting `alias` is a public source (the registry of `db`, default: the default store)"""
    return registry(db).sql(alias)


CLAIM_LIST = 'claim list'         # registry kind: a list of claimed sides with no packings behind it


def target_claims_sql(col='source', db=None):
    """SQL condition on a claims-table source column: the claim is not from a sides-only claim list (registry kind
    CLAIM_LIST).  For code that reads the claims table as a search target or a "known side" (campaign setup, success
    bars): those keep to the register and issue claims, so registering a claim list changes record checks and reports
    (Store.frontier / unverified) but not what the search aims at.  '1' when there is no such list (or no registry)."""
    names = [r['name'] for r in registry(db).rows if r.get('kind') == CLAIM_LIST and not r['prefix']]
    pref = [r for r in registry(db).rows if r.get('kind') == CLAIM_LIST and r['prefix']]
    t = ([f"{col} NOT IN ({', '.join(_q(x) for x in names)})"] if names else []) + [f'NOT {_match_sql(col, r)}' for r in pref]
    return '(' + ' AND '.join(t) + ')' if t else '1'


def has_source_table(db):
    return db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='source'").fetchone() is not None


def register_source(db, name, public, prefix=False, kind=None, label=None, url=None, finder=None, note=None,
                    commit=True):
    """insert or update one registry row (the table must exist: `pk.py sources --migrate --apply` creates it).
    Returns 'new', 'changed' or 'same'."""
    if not has_source_table(db):
        raise RuntimeError('no source table in this store: run `pk.py sources --migrate --apply` first')
    new = dict(public=int(bool(public)), kind=kind, label=label, url=url, finder=finder, note=note)
    r = db.execute('SELECT public, kind, label, url, finder, note FROM source WHERE name=? AND prefix=?',
                   (name, int(bool(prefix)))).fetchone()
    t = now()
    if r is None:
        db.execute('INSERT INTO source(name,prefix,public,kind,label,url,finder,note,added,updated) VALUES (?,?,?,?,?,?,?,?,?,?)',
                   (name, int(bool(prefix)), new['public'], kind, label, url, finder, note, t, t))
        out = 'new'
    elif tuple(r) != tuple(new.values()):
        db.execute('UPDATE source SET public=?, kind=?, label=?, url=?, finder=?, note=?, updated=? WHERE name=? AND prefix=?',
                   (*new.values(), t, name, int(bool(prefix))))
        out = 'changed'
    else:
        out = 'same'
    if commit:
        db.commit()
    _REG.pop(id(db), None)
    return out


def migrate_sources(db, apply=False, log=print):
    """create the source table and write the generic seed rows (idempotent; existing rows are left as they are, so a
    flag changed by hand survives a rerun).  Dry run unless apply.  -> {'table': created?, 'seeded': [names]}"""
    had = has_source_table(db)
    have = set()
    if had:
        have = {(r[0], r[1]) for r in db.execute('SELECT name, prefix FROM source')}
    todo = [r for r in SEED if (r['name'], r['prefix']) not in have]
    log(f"source table: {'present' if had else 'would be created' if not apply else 'created'}; seed rows to add: "
        + (', '.join(f"{r['name']}{'*' if r['prefix'] else ''} ({'public' if r['public'] else 'private'})" for r in todo)
           or 'none'))
    cols = {r[1] for r in db.execute('PRAGMA table_info(frontier)')}
    if 'claimed' not in cols:
        log('frontier (claims) table: ' + ('adding' if apply else 'would add') + " column 'claimed' (the claim's own date)")
    if apply:
        db.executescript(SOURCE_SCHEMA)
        if 'claimed' not in cols:
            db.execute('ALTER TABLE frontier ADD COLUMN claimed TEXT')
        t = now()
        for r in todo:
            db.execute('INSERT OR IGNORE INTO source(name,prefix,public,kind,label,url,finder,note,added,updated) '
                       'VALUES (?,?,?,?,?,?,?,?,?,?)', (r['name'], r['prefix'], r['public'], r.get('kind'), r.get('label'),
                                                     r.get('url'), r.get('finder'), r.get('note'), t, t))
        db.commit()
        _REG.pop(id(db), None)
    return dict(table=not had, seeded=[r['name'] for r in todo])


def now():
    return datetime.datetime.now().isoformat(timespec='seconds')


# ---------- claim history (12-06) ----------
# claim_log: one row per claim value a source has made at n (append-only; the `frontier` table keeps only the current
# claim per (n, source)).  claimed = the claim's own date when the source states one, seen = when we recorded it (or,
# for backdated rows, the earliest time the loader has evidence for), at = coalesce(claimed, seen): the time the claim
# counts from.  All three are UTC text 'YYYY-MM-DDTHH:MM:SSZ' (utc_text), so they sort as strings.  Unique on
# (n, source, value, at): re-logging the same claim is a no-op; a value that returns later is a new row.
# Nothing that reads the claims table today reads this one: it is additive (claims_at, claim_history).
CLAIM_LOG_SCHEMA = """
CREATE TABLE IF NOT EXISTS claim_log (
  n INTEGER NOT NULL, source TEXT NOT NULL, s REAL NOT NULL, s_str TEXT, finder TEXT, ref TEXT, claimed TEXT,
  seen TEXT NOT NULL, at TEXT NOT NULL);
CREATE UNIQUE INDEX IF NOT EXISTS claim_log_key ON claim_log(n, source, coalesce(s_str, s), at);
CREATE INDEX IF NOT EXISTS claim_log_at ON claim_log(n, at);
CREATE INDEX IF NOT EXISTS claim_log_src ON claim_log(source);
"""
UTC_FMT = '%Y-%m-%dT%H:%M:%SZ'


def utc_text(x, naive='utc'):
    """a time -> 'YYYY-MM-DDTHH:MM:SSZ' (UTC, whole seconds), or None for None / '' / '-'.  Accepts a datetime or a
    string: ISO 8601 with 'T' or ' ', an offset or 'Z', a trailing ' UTC', or a bare date (midnight).  A time without a
    zone is UTC (naive='utc') or this machine's local time (naive='local': the store's own `added` / `updated` columns)."""
    if x is None:
        return None
    if isinstance(x, datetime.datetime):
        d = x
    else:
        s = str(x).strip()
        if s in ('', '-'):
            return None
        if s.endswith(' UTC'):
            s = s[:-4] + '+00:00'
        elif s.endswith('Z'):
            s = s[:-1] + '+00:00'
        d = datetime.datetime.fromisoformat(s)
    if d.tzinfo is None:
        d = d.replace(tzinfo=datetime.timezone.utc) if naive == 'utc' else d.astimezone()
    return d.astimezone(datetime.timezone.utc).strftime(UTC_FMT)


def utc_now():
    return datetime.datetime.now(datetime.timezone.utc).strftime(UTC_FMT)


def _utc_or_none(x):
    try:
        return utc_text(x)
    except (ValueError, TypeError):
        return None


def has_claim_log(db):
    return db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='claim_log'").fetchone() is not None


def _log_key(r):
    return (int(r['n']), r['s_str'] if r.get('s_str') is not None else float(r['s']), r['at'])


def _log_row(source, r, seen=None):
    """a claim dict -> a claim_log row dict (times normalised; seen defaults to `seen`, else now)"""
    c = utc_text(r.get('claimed'))
    sn = utc_text(r.get('seen')) or seen or utc_now()
    return dict(n=int(r['n']), source=source, s=float(r['s']), s_str=r.get('s_str'), finder=r.get('finder'),
                ref=r.get('ref'), claimed=c, seen=sn, at=c or sn)


_LOG_COLS = ('n', 'source', 's', 's_str', 'finder', 'ref', 'claimed', 'seen', 'at')
_LOG_INSERT = f'INSERT OR IGNORE INTO claim_log({",".join(_LOG_COLS)}) VALUES ({",".join("?" * len(_LOG_COLS))})'


def _log_where(sources, n, w, a):
    if sources is not None:
        sources = [sources] if isinstance(sources, str) else list(sources)
        w.append(f'source IN ({",".join("?" * len(sources))})'); a += sources
    if n is not None:
        w.append('n = ?'); a.append(int(n))


def _dicts(cur):
    cols = [d[0] for d in cur.description]
    return (dict(zip(cols, r)) for r in cur)


def claims_at(db, t, sources=None, n=None):
    """{n: claim_log row (dict)}: per n the lowest claim that counts by time t (at = coalesce(claimed, seen) <= t, t in
    any form utc_text reads; naive = UTC), over `sources` (exact names; None = every source); ties: the earliest.  The
    board as it stood at t as far as the log knows it (a claim later withdrawn still counts: the log keeps the minimum
    ever claimed).  db: any connection to a store (read-only is fine)."""
    w, a = ['at <= ?'], [utc_text(t)]
    _log_where(sources, n, w, a)
    out = {}
    for r in _dicts(db.execute('SELECT * FROM claim_log WHERE ' + ' AND '.join(w) + ' ORDER BY n, s, at', a)):
        out.setdefault(r['n'], r)
    return out


def claim_history(db, n=None, sources=None):
    """claim_log rows (dicts) ordered by n, at, s"""
    w, a = [], []
    _log_where(sources, n, w, a)
    q = 'SELECT * FROM claim_log' + (' WHERE ' + ' AND '.join(w) if w else '') + ' ORDER BY n, at, s'
    return list(_dicts(db.execute(q, a)))


def migrate_claim_log(db, apply=False, log=print):
    """create the claim_log table (empty table + indexes: no existing table is touched) and seed it with every current
    claims-table row (claimed as stated, seen = the row's `updated`, local -> UTC), so each source's history starts
    from what we hold now.  Idempotent; dry run unless apply.  -> {'table': created?, 'seed': rows}"""
    had = has_claim_log(db)
    cols = {r[1] for r in db.execute('PRAGMA table_info(frontier)')}
    q = 'SELECT n, source, s, s_str, finder, ref, updated' + (', claimed' if 'claimed' in cols else ', NULL') + ' FROM frontier'
    rows = []
    for n, src, s, s_str, fnd, ref, upd, cl in db.execute(q):
        try:
            seen = utc_text(upd, naive='local') if upd else None
        except ValueError:
            seen = None
        rows.append(_log_row(src, dict(n=n, s=s, s_str=s_str, finder=fnd, ref=ref, claimed=_utc_or_none(cl), seen=seen)))
    log(f"claim_log table: {'present' if had else 'created' if apply else 'would be created'}; "
        f"seed rows from the claims table: {len(rows)} (already logged ones are skipped)")
    if apply:
        db.executescript(CLAIM_LOG_SCHEMA)
        db.executemany(_LOG_INSERT, [tuple(r[k] for k in _LOG_COLS) for r in rows])
        db.commit()
    return dict(table=not had, seed=len(rows))


class Store:
    def __init__(self, path=DEFAULT):
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        self.db = sqlite3.connect(path, timeout=60)
        self.db.row_factory = sqlite3.Row
        self.db.execute('PRAGMA journal_mode=WAL')
        self.db.executescript(SCHEMA)
        if 'cluster' not in {r[1] for r in self.db.execute('PRAGMA table_info(packing)')}:   # 10-14 migration
            self.db.execute('ALTER TABLE packing ADD COLUMN cluster TEXT')
            self.db.commit()
        if 'child' not in {r[1] for r in self.db.execute('PRAGMA table_info(expansion)')}:   # 10-27 migration: move log
            self.db.execute('ALTER TABLE expansion ADD COLUMN child INTEGER')
            self.db.execute('CREATE INDEX IF NOT EXISTS expansion_move ON expansion(packing, mechanism)')
            self.db.commit()

    def close(self):
        self.db.commit(); self.db.close()

    # ---------- write ----------
    def add(self, p: Packing, source: str, finder=None, ref=None, kind=None, status='raw', parent=None, tags=(),
            check=True, tol=1e-9, fp=None, commit=True, pre=None, s_exact=None):
        """Insert (or find) a packing; record the sighting.  Returns (id, created).  Infeasible (pen > tol) packings are
        stored with status 'infeasible' so the rejection is remembered."""
        pre = pre or {}                                  # precomputed hash / grid / ntilted / pen (parallel importers)
        h = pre.get('hash') or p.canon_hash()
        row = self.db.execute('SELECT id, status, tags FROM packing WHERE hash=?', (h,)).fetchone()
        if row is None and self._has_dedup():            # a copy removed by pk/ident's dedupe: its representative
            d = self.db.execute('SELECT rep FROM dedup WHERE hash=?', (h,)).fetchone()
            if d is not None:
                from .ident import resolve_old
                rid = resolve_old(self.db, d[0])
                row = self.db.execute('SELECT id, status, tags FROM packing WHERE id=?', (rid,)).fetchone() if rid else None
        created = row is None
        if created:
            from .tasks import unit_prio
            if unit_prio() == 'fill':                    # 12-17: react follows these up only as store bests (pk/react.py)
                tags = (*tags, 'pool:fill')
            pen = pre['pen'] if 'pen' in pre else (p.max_pen() if check else None)
            st = 'infeasible' if (pen is not None and pen > tol) else status
            grid = pre['grid'] if 'grid' in pre else p.grid_lines()
            if grid and st != 'infeasible' and pen is not None and float(p.s) < p.k - 1e-9:
                grid = 0      # 10-27: a real forcing line would mean overlap; near-axis (< 1 deg) chains false-positive
            try:
                cur = self.db.execute(
                    'INSERT INTO packing(hash,n,s,s_str,coords,status,s_exact,fp,ntilted,grid,pen,parent,tags,added) '
                    'VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)',
                    (h, p.n, float(p.s), p.s_str, p.sq.astype('<f8').tobytes(), st, s_exact, fp,
                     pre.get('ntilted', p.ntilted()) if 'ntilted' in pre else p.ntilted(),
                     grid, pen, parent, json.dumps(sorted(set(tags))), now()))
            except sqlite3.IntegrityError:               # another process stored the same packing since the SELECT
                row = self.db.execute('SELECT id, status, tags FROM packing WHERE hash=?', (h,)).fetchone()
                if row is None:
                    raise
                created = False
        if created:
            pid = cur.lastrowid
            if os.environ.get('PK_NO_CREDIT') is None:            # 10-24: online lineage credit (pk/credit.py)
                from . import credit
                credit.on_add(self.db, pid, p.n, float(p.s), source,
                              st != 'infeasible' and not grid and (pen is None or pen <= 1e-9))
        else:
            pid = row['id']
            if upgrades(status, row['status']):
                self.db.execute('UPDATE packing SET status=? WHERE id=?', (status, pid))
            if s_exact:
                self.db.execute('UPDATE packing SET s_exact=? WHERE id=? AND s_exact IS NULL', (s_exact, pid))
            if tags:
                t = sorted(set(json.loads(row['tags'])) | set(tags))
                self.db.execute('UPDATE packing SET tags=? WHERE id=?', (json.dumps(t), pid))
        self.db.execute('INSERT OR IGNORE INTO sighting VALUES (?,?,?,?,?,?)', (pid, source, finder, ref, kind, now()))
        if commit:
            self.db.commit()
        return pid, created

    def set(self, pid, **kw):
        if 'tags' in kw:
            kw['tags'] = json.dumps(sorted(set(kw['tags'])))
        cols = ', '.join(f'{k}=?' for k in kw)
        self.db.execute(f'UPDATE packing SET {cols} WHERE id=?', (*kw.values(), pid)); self.db.commit()

    def raise_status(self, pid, status, commit=True):
        """set status if it upgrades the current one (`upgrades`: never an infeasible row or an exact verdict) -> True
        if changed"""
        r = self.db.execute('SELECT status FROM packing WHERE id=?', (pid,)).fetchone()
        if r is None or not upgrades(status, r[0]):
            return False
        self.db.execute('UPDATE packing SET status=? WHERE id=?', (status, pid))
        if commit:
            self.db.commit()
        return True

    def tag(self, pid, *tags, remove=()):
        t = set(json.loads(self.db.execute('SELECT tags FROM packing WHERE id=?', (pid,)).fetchone()[0]))
        self.set(pid, tags=(t | set(tags)) - set(remove))

    def set_frontier(self, n, s, s_str, finder, source, ref, pending, packing=None, claimed=None):
        """one claims row (n, source).  claimed: the claim's own date as its source states it (column added by
        `pk.py sources --migrate`; only written when given).  A new or changed claim is also appended to the claim
        history (claim_log, when the store has it)"""
        if self._has_claim_log():
            o = self.db.execute('SELECT * FROM frontier WHERE n=? AND source=?', (n, source)).fetchone()
            if o is None or (o['s'], o['s_str'], o['finder'], o['ref'], o['claimed'] if 'claimed' in o.keys() else None) \
                    != (float(s), s_str, finder, ref, claimed):
                r = _log_row(source, dict(n=n, s=s, s_str=s_str, finder=finder, ref=ref, claimed=_utc_or_none(claimed)))
                self.db.execute(_LOG_INSERT, tuple(r[k] for k in _LOG_COLS))
        if claimed is None:
            self.db.execute('INSERT OR REPLACE INTO frontier(n,s,s_str,finder,source,ref,pending,packing,updated) '
                            'VALUES (?,?,?,?,?,?,?,?,?)', (n, float(s), s_str, finder, source, ref, int(pending), packing, now()))
        else:
            self.db.execute('INSERT OR REPLACE INTO frontier(n,s,s_str,finder,source,ref,pending,packing,updated,claimed) '
                            'VALUES (?,?,?,?,?,?,?,?,?,?)', (n, float(s), s_str, finder, source, ref, int(pending), packing,
                                                             now(), claimed))

    def replace_claims(self, source, rows, finder_default=None, commit=True):
        """make the claims of `source` exactly `rows` ([dict(n, s, s_str=None, finder=None, ref=None, claimed=None)]): rows
        whose n dropped out are deleted, changed ones rewritten, unchanged ones left (their `updated` keeps the time the
        claim last changed).  pending=1 (not the register's own rows).  -> dict(new, changed, same, removed)"""
        old = {r['n']: r for r in self.db.execute('SELECT * FROM frontier WHERE source=?', (source,))}
        new = {int(r['n']): r for r in rows}
        out = dict(new=0, changed=0, same=0, removed=0)
        gone = [n for n in old if n not in new]
        if gone:
            self.db.execute(f'DELETE FROM frontier WHERE source=? AND n IN ({",".join("?" * len(gone))})', (source, *gone))
            out['removed'] = len(gone)
        for n, r in sorted(new.items()):
            o = old.get(n)
            fnd = r.get('finder') or finder_default
            key = (float(r['s']), r.get('s_str'), fnd, r.get('ref'), r.get('claimed'))
            if o is not None and (o['s'], o['s_str'], o['finder'], o['ref'],
                                  o['claimed'] if 'claimed' in o.keys() else None) == key:
                out['same'] += 1
                continue
            self.set_frontier(n, r['s'], r.get('s_str'), fnd, source, r.get('ref'), True, r.get('packing'),
                              claimed=r.get('claimed'))
            out['changed' if o is not None else 'new'] += 1
        if commit:
            self.db.commit()
        return out

    def _has_claim_log(self):
        if not getattr(self, '_claim_log', False):      # cache only a yes (the table can appear mid-session)
            self._claim_log = has_claim_log(self.db)
        return self._claim_log

    def log_claims(self, source, rows, replace=False, seen=None, commit=True):
        """bulk-load claim history rows for `source` ([dict(n, s, s_str=None, finder=None, ref=None, claimed=None,
        seen=None)]; times in any form utc_text reads; a row without seen gets `seen`, else now).  Idempotent: a row
        already logged (same n, value, at) is skipped.  replace=True: the source's log becomes exactly `rows` (for
        history derived from files, rebuilt on each run).  One short transaction.  -> dict(new, same, removed)"""
        if not self._has_claim_log():
            raise RuntimeError('no claim_log table in this store: run `pk.py claimlog --migrate --apply` first')
        seen = utc_text(seen) if seen else utc_now()
        new = {}
        for r in rows:
            x = _log_row(source, r, seen)
            new.setdefault(_log_key(x), x)
        old = {_log_key(dict(r)) for r in self.db.execute('SELECT n, s, s_str, at FROM claim_log WHERE source=?', (source,))}
        out = dict(new=sum(k not in old for k in new), same=sum(k in old for k in new), removed=0)
        if replace:
            out['removed'] = len(old - set(new))
            self.db.execute('DELETE FROM claim_log WHERE source=?', (source,))
            todo = list(new.values())
        else:
            todo = [x for k, x in new.items() if k not in old]
        self.db.executemany(_LOG_INSERT, [tuple(x[k] for k in _LOG_COLS) for x in todo])
        if commit:
            self.db.commit()
        return out

    def claims_at(self, t, sources=None, n=None):
        """module claims_at on this store"""
        return claims_at(self.db, t, sources, n)

    def claim_history(self, n=None, sources=None):
        """module claim_history on this store"""
        return claim_history(self.db, n, sources)

    def set_basin(self, n, key, cls, S=None, status=None):
        """Certification of a basin, keyed by the polished side to 1e-9 (f'{s:.9f}')."""
        self.db.execute('INSERT OR REPLACE INTO basin VALUES (?,?,?,?,?,?)', (n, key, cls, S, status, now()))
        self.db.commit()

    def basin(self, n, key):
        return self.db.execute('SELECT * FROM basin WHERE n=? AND key=?', (n, key)).fetchone()

    # ---------- rectangle pieces: m squares in (h + d) x h (Packing with dx = d), for composition ----------
    def add_piece(self, p: Packing, source: str, ref=None, tags=(), tol=1e-9, commit=True):
        """Insert (or find) a piece; infeasible ones are stored as such.  Every distinct local minimum is worth keeping
        (seams differ; Evan 10-12).  Returns (id, created)."""
        h = p.canon_hash()
        row = self.db.execute('SELECT id, tags FROM piece WHERE hash=?', (h,)).fetchone()
        if row:
            if tags:
                t = sorted(set(json.loads(row['tags'])) | set(tags))
                self.db.execute('UPDATE piece SET tags=? WHERE id=?', (json.dumps(t), row['id']))
            if commit:
                self.db.commit()
            return row['id'], False
        pen = p.max_pen()
        cur = self.db.execute('INSERT INTO piece(hash,m,d,h,coords,status,pen,source,ref,tags,added) '
                              'VALUES (?,?,?,?,?,?,?,?,?,?,?)',
                              (h, p.n, float(p.dx), float(p.s), p.sq.astype('<f8').tobytes(),
                               'infeasible' if pen > tol else 'raw', pen, source, ref, json.dumps(sorted(set(tags))), now()))
        if commit:
            self.db.commit()
        return cur.lastrowid, True

    def pieces(self, m=None, d=None, mmin=None, source=None, feasible=True):
        """Pieces as Packings (s = h, dx = d; meta: id, source, tags), ordered by (m, d, h)."""
        w, a = [], []
        for col, op, v in (('m', '=', m), ('d', '=', d), ('m', '>=', mmin)):
            if v is not None:
                w.append(f'{col}{op}?'); a.append(v)
        if source:
            w.append('source LIKE ?'); a.append(source)
        if feasible:
            w.append("status!='infeasible'")
        q = 'SELECT * FROM piece' + (' WHERE ' + ' AND '.join(w) if w else '') + ' ORDER BY m, d, h'
        out = []
        for r in self.db.execute(q, a):
            out.append(Packing(r['h'], np.frombuffer(r['coords'], '<f8').reshape(-1, 3), dx=r['d'],
                               meta=dict(id=r['id'], source=r['source'], ref=r['ref'], tags=json.loads(r['tags']),
                                         added=r['added'])))
        return out

    # ---------- minima (pk/identity.py) ----------
    def find_minimum(self, n, S):
        """The minimum row whose key is S's key or a neighbour (1e-17), or None."""
        from .identity import same_min_keys
        ks = same_min_keys(S)
        return self.db.execute(f'SELECT * FROM minimum WHERE n=? AND key IN (?,?,?)', (n, *ks)).fetchone()

    def add_minimum(self, n, S, cls, status=None, src=None, pid=None, commit=True):
        """Record an exact minimum (cls certified | weak).  Merges with an existing row within 1e-17: keeps the longer S
        string, upgrades weak -> certified (never down).  Returns (key, is_new)."""
        from .identity import min_key, RANK as IR, CERTIFIED, WEAK
        assert cls in (CERTIFIED, WEAK), cls
        r = self.find_minimum(n, S)
        t = now()
        if r is None:
            k = min_key(S)
            self.db.execute('INSERT INTO minimum VALUES (?,?,?,?,?,?,?,?,?)', (n, k, str(S), cls, status, src, pid, t, t))
            out = (k, True)
        else:
            S2 = str(S) if len(str(S)) > len(r['S']) else r['S']
            up = IR[cls] > IR[r['cls']]
            self.db.execute('UPDATE minimum SET S=?, cls=?, status=?, src=?, updated=? WHERE n=? AND key=?',
                            (S2, cls if up else r['cls'], status if up else r['status'], src if up else r['src'], t, n, r['key']))
            out = (r['key'], False)
        if commit:
            self.db.commit()
        return out

    def record_verdict(self, n, side_key, r, via, pid=None):
        """One exactsolve verdict r (census_exact.classify dict) for a screened side: basin cache row (side key) and,
        for certified / weak, the minimum row + the copy link side_key -> minimum.  Returns the minimum key or None."""
        from .identity import CERTIFIED, WEAK
        cls = r.get('cls', 'unresolved')
        self.db.execute('INSERT OR REPLACE INTO basin VALUES (?,?,?,?,?,?)', (n, side_key, cls, r.get('S'), r.get('status'), now()))
        mk = None
        if cls in (CERTIFIED, WEAK) and r.get('S'):
            mk, _ = self.add_minimum(n, r['S'], cls, r.get('status'), src=via, pid=pid, commit=False)
            self.add_copy(n, side_key, mk, via, commit=False)
        self.db.commit()
        return mk

    def add_copy(self, n, side_key, mkey, via=None, commit=True):
        self.db.execute('INSERT OR IGNORE INTO copy VALUES (?,?,?,?,?)', (n, side_key, mkey, via, now()))
        if commit:
            self.db.commit()

    def side_minima(self, n):
        """{side_key: (min_key, cls, S float)} via the copy table (a side key linked to two minima, a 1e-9 collision, maps
        to the lower one).  Reports count distinct minima through this instead of side keys (10-11)."""
        M = {r['key']: (r['cls'], float(r['S'][:20])) for r in self.db.execute('SELECT key, cls, S FROM minimum WHERE n=?', (n,))}
        out = {}
        for sk, mk in self.db.execute('SELECT side_key, min_key FROM copy WHERE n=?', (n,)):
            if mk in M and (sk not in out or M[mk][1] < out[sk][2]):
                out[sk] = (mk, M[mk][0], M[mk][1])
        return out

    def minima(self, n, cls=None):
        q, a = 'SELECT * FROM minimum WHERE n=?', [n]
        if cls:
            cl = [cls] if isinstance(cls, str) else list(cls)
            q += f' AND cls IN ({",".join("?" * len(cl))})'; a += cl
        return self.db.execute(q + ' ORDER BY key', a).fetchall()

    # ---------- read ----------
    def get(self, pid) -> Packing:
        r = self.db.execute('SELECT * FROM packing WHERE id=?', (pid,)).fetchone()
        if r is None and self._has_dedup():             # removed by pk/ident's dedupe: the representative
            from .ident import resolve_old
            rid = resolve_old(self.db, pid)
            if rid is not None:
                p = self._pk(self.db.execute('SELECT * FROM packing WHERE id=?', (rid,)).fetchone())
                p.meta['dedup_of'] = pid
                return p
        if r is None:
            raise KeyError(pid)
        return self._pk(r)

    def _has_dedup(self):
        if not getattr(self, '_dedup', False):          # cache only a yes (the table can appear mid-session)
            self._dedup = self.db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='dedup'").fetchone() is not None
        return self._dedup

    def _pk(self, r) -> Packing:
        sq = np.frombuffer(r['coords'], '<f8').reshape(-1, 3)
        return Packing(r['s'], sq, r['s_str'], meta=dict(id=r['id'], status=r['status'], n=r['n'], fp=r['fp'],
                                                         tags=json.loads(r['tags']), parent=r['parent']))

    def query(self, n=None, below=None, above=None, status=None, source=None, tag=None, nongrid=False, limit=None,
              order='s', feasible=True):
        """Rows (sqlite Row, no coords) matching the filters, ordered by side."""
        w, a = [], []
        if n is not None:
            w.append('p.n=?'); a.append(n)
        if below is not None:
            w.append('p.s<?'); a.append(below)
        if above is not None:
            w.append('p.s>?'); a.append(above)
        if status:
            st = [status] if isinstance(status, str) else list(status)
            w.append(f'p.status IN ({",".join("?" * len(st))})'); a += st
        elif feasible:
            w.append("p.status!='infeasible'")
        if nongrid:
            w.append('p.grid=0')
        if tag:
            w.append('p.tags LIKE ?'); a.append(f'%"{tag}"%')
        if source:
            w.append('p.id IN (SELECT packing FROM sighting WHERE source LIKE ?)'); a.append(source)
        q = ('SELECT p.id,p.n,p.s,p.s_str,p.status,p.s_exact,p.ntilted,p.grid,p.pen,p.parent,p.tags,p.fp,'
             '(SELECT group_concat(DISTINCT source) FROM sighting WHERE packing=p.id) AS sources,'
             '(SELECT group_concat(DISTINCT finder) FROM sighting WHERE packing=p.id) AS finders FROM packing p')
        if w:
            q += ' WHERE ' + ' AND '.join(w)
        q += f' ORDER BY {order}'
        if limit:
            q += f' LIMIT {int(limit)}'
        return self.db.execute(q, a).fetchall()

    def best(self, n, **kw) -> Packing | None:
        r = self.query(n=n, limit=1, **kw)
        return self.get(r[0]['id']) if r else None

    def claims(self, n=None, pending=True):
        """{n: lowest claim row}: the `frontier` table is the CLAIMS table (10-17): one row per (n, source), from the
        register (pending=0) and issues (pending=1), with the packing that backs it when one matched."""
        w = ([] if pending else ['pending=0']) + ([] if n is None else ['n=?'])
        q = 'SELECT * FROM frontier' + (' WHERE ' + ' AND '.join(w) if w else '')
        out = {}
        for r in self.db.execute(q, (n,) if n is not None else ()):
            if r['n'] not in out or r['s'] < out[r['n']]['s']:
                out[r['n']] = r
        return out

    # credit: the sighting that claims it, then the register / a watched repo / the catalogue, a seed pool, and a
    # file that merely sat in some issue's linked dir ('context') last; earliest first
    CREDIT_RANK = {'claim': 0, 'record': 0, 'watch': 1, 'catalogue-current': 1, 'seed-pool': 2, 'context': 3}

    def public_best(self, n=None):
        """{n: (s, packing id, source, finder)}: the best feasible packing someone has published (sighting from a
        public source: the source registry), per n; credited sighting by (CREDIT_RANK of its kind, added, rowid)"""
        S = registry(self.db)
        if S.legacy:
            return self._public_best_legacy(n)
        pub = S.sql('g')
        feas = "p.status != 'infeasible' AND (p.pen IS NULL OR p.pen <= 1e-9)"
        rank = 'CASE g.kind ' + ' '.join(f"WHEN {_q(k)} THEN {v}" for k, v in self.CREDIT_RANK.items()) + ' ELSE 2 END'
        # 12-05: per-n minimum over the distinct public packings first, then only the sightings of the packings at it
        # (the registry's range terms use the source index; ~600k public sightings made the row-by-row loop slow)
        if n is None:
            m = (f"SELECT p.n, min(p.s) AS s FROM packing p WHERE p.id IN (SELECT g.packing FROM sighting g WHERE {pub}) "
                 f"AND {feas} GROUP BY p.n")
        else:                        # one n: walk its packings by side, stop at the first public one
            m = (f"SELECT p.n, p.s FROM packing p WHERE p.n = ? AND {feas} AND EXISTS (SELECT 1 FROM sighting g WHERE "
                 f"g.packing = p.id AND {pub}) ORDER BY p.s LIMIT 1")
        q = (f"WITH m AS ({m}), "
             f"c AS (SELECT p.n, p.s, p.id, g.source, g.finder, ROW_NUMBER() OVER (PARTITION BY p.n ORDER BY {rank}, "
             f"coalesce(g.added, ''), g.rowid) AS rn FROM m JOIN packing p ON p.n = m.n AND p.s = m.s "
             f"JOIN sighting g ON g.packing = p.id WHERE {pub} AND {feas}) "
             f"SELECT n, s, id, source, finder FROM c WHERE rn = 1")
        return {r[0]: (r[1], r[2], r[3], r[4]) for r in self.db.execute(q, (n,) if n is not None else ())}

    def _public_best_legacy(self, n=None):
        """public_best as before the registry (12-05: kept verbatim for a store without the source table)"""
        q = ("SELECT p.n, p.s, p.id, g.source, g.finder, g.kind, g.added FROM sighting g JOIN packing p ON p.id = g.packing "
             f"WHERE {public_sql('g', self.db)} AND p.status != 'infeasible' AND (p.pen IS NULL OR p.pen <= 1e-9)"
             + (' AND p.n = ?' if n is not None else ''))
        rank = self.CREDIT_RANK
        out, key = {}, {}
        for r in self.db.execute(q, (n,) if n is not None else ()):
            k = (r['s'], rank.get(r['kind'], 2), r['added'] or '')
            if r['n'] not in out or k < key[r['n']]:
                out[r['n']], key[r['n']] = (r['s'], r['id'], r['source'], r['finder']), k
        return out

    def frontier(self, n=None, pending=True):
        """{n: row} : the best known side at n (10-17: a derived view).  A packing is its own proof, so the frontier is
        the best feasible PUBLISHED packing, or a claim no published packing backs (row 'verified' False: an assertion
        we can't check; it still counts, so a record check stays conservative).  Rows are dicts with n, s, s_str,
        finder, source, ref, pending, packing, verified.  pending=False: the register's own rows only (claims table)."""
        if not pending:
            return {k: dict(r, verified=r['packing'] is not None) for k, r in self.claims(n, pending=False).items()}
        best = self.public_best(n)
        C = collections.defaultdict(list)
        for r in self.db.execute('SELECT * FROM frontier' + (' WHERE n=?' if n is not None else ''),
                                 (n,) if n is not None else ()):
            C[r['n']].append(r)
        out = {}
        for k in set(best) | set(C):
            cands = []
            if k in best:
                s, pid, src, fnd = best[k]
                m = [r for r in C.get(k, ()) if r['packing'] == pid] or [r for r in C.get(k, ()) if abs(r['s'] - s) < 1e-6]
                c = min(m, key=lambda r: (r['pending'], r['s'])) if m else None
                cands.append(dict(n=k, s=s, s_str=None, finder=(c['finder'] if c else fnd), source=(c['source'] if c else src),
                                  ref=(c['ref'] if c else None), pending=(c['pending'] if c else int(src != 'register')),
                                  packing=pid, verified=True))
            for r in C.get(k, ()):
                if k not in best or best[k][0] > r['s'] + 1e-9:          # a claim nothing published backs
                    cands.append(dict(r, verified=False))
            out[k] = min(cands, key=lambda d: d['s'])
        return out

    def unverified(self, n=None):
        """claim rows no published packing backs (side above every public packing at n is not 'unverified': it is
        just superseded)"""
        best = self.public_best(n)
        q = 'SELECT * FROM frontier' + (' WHERE n=?' if n is not None else '')
        return [r for r in self.db.execute(q, (n,) if n is not None else ())
                if r['n'] not in best or best[r['n']][0] > r['s'] + 1e-9]

    def find_hash(self, p: Packing):
        """store id of a packing equal to p up to box symmetry (canonical hash), else None"""
        r = self.db.execute('SELECT id FROM packing WHERE hash=?', (p.canon_hash(),)).fetchone()
        return r['id'] if r else None

    def record_expansion(self, pid, n, mechanism, cpu_s, params=None, run=None, nprop=None, best_s=None, frontier_s=None,
                         commit=True, child=None):
        """ledger row: `cpu_s` measured CPU spent expanding store packing `pid` (its lineage in one run) by `mechanism`;
        as a move-log row (10-27): one application of move `mechanism` to `pid`, best_s = the side it reached, child = the
        stored output (None when nothing better came out)"""
        self.db.execute('INSERT INTO expansion(packing,n,mechanism,params,run,cpu_s,nprop,best_s,frontier_s,added,child) '
                        'VALUES (?,?,?,?,?,?,?,?,?,?,?)', (pid, n, mechanism, json.dumps(params) if params is not None else None,
                                                           run, float(cpu_s), nprop, best_s, frontier_s, now(), child))
        if commit:
            self.db.commit()

    def record(self, parent, move, params, child, cpu_s, run=None, n=None, s=None, source=None, finder=None, tags=(),
               status='raw', commit=True):
        """the one logging call for a move applied outside the event loop (11-02): one move-log row for `move` (a chain
        string or a script's move name) applied to store packing `parent` with `params` as drawn, `cpu_s` measured.
        child: the output Packing (stored with the parent link, source `source` or 'run:<run>'), a store id already
        stored, or None (a loss: logged with best_s = s, nothing stored).  n: the parent's unless given -> child id or None"""
        if parent is None:
            raise ValueError('Store.record: the move log needs a parent store id')
        cid = None
        if isinstance(child, Packing):
            s = float(child.s) if s is None else s
            cid, _ = self.add(child, source or f'run:{run}', finder=finder, status=status, parent=parent, tags=tags,
                              commit=False)
        elif child is not None:
            cid = int(child)
        if n is None:
            n = self.db.execute('SELECT n FROM packing WHERE id=?', (parent,)).fetchone()[0]
        self.record_expansion(parent, n, move, cpu_s, params=params, run=run, nprop=1, best_s=s, child=cid, commit=commit)
        return cid

    def tried(self, pid, mechanism):
        """move-log rows for `mechanism` applied to packing `pid`: [(best_s, child, run, added)], oldest first"""
        return [tuple(r) for r in self.db.execute('SELECT best_s, child, run, added FROM expansion WHERE packing=? AND '
                                                  'mechanism=? ORDER BY id', (pid, mechanism))]

    def expansions(self, n=None, pid=None):
        """{packing id: (total cpu_s, rows, best_s)} from the ledger"""
        q, a = 'SELECT packing, sum(cpu_s) c, count(*) k, min(best_s) b FROM expansion', []
        w = []
        if n is not None:
            w.append('n=?'); a.append(n)
        if pid is not None:
            w.append('packing=?'); a.append(pid)
        q += (' WHERE ' + ' AND '.join(w) if w else '') + ' GROUP BY packing'
        return {r['packing']: (r['c'], r['k'], r['b']) for r in self.db.execute(q, a)}

    # 10-17: what each outside source was last synced to (register main sha, issue update cursor, watched repo HEADs):
    # record checks read the store plus a cheap probe of these (watch.probe), not the sources themselves
    def set_sync(self, key, value, commit=True):
        self.db.execute('INSERT INTO sync(key,value,at) VALUES (?,?,?) ON CONFLICT(key) DO UPDATE SET value=excluded.value, '
                        'at=excluded.at', (key, None if value is None else str(value), now()))
        if commit:
            self.db.commit()

    def get_sync(self, key=None):
        """{key: (value, at)} for keys starting with `key` (all if None)"""
        rows = self.db.execute('SELECT * FROM sync' + (' WHERE key LIKE ?' if key else ''), ((key + '%',) if key else ()))
        return {r['key']: (r['value'], r['at']) for r in rows}

    def sightings(self, pid):
        return self.db.execute('SELECT * FROM sighting WHERE packing=? ORDER BY added', (pid,)).fetchall()


def sources_cli(path, a):
    """`pk.py sources`: list / check / migrate / set (read-only unless --apply or --set)"""
    import sqlite3 as _s
    write = bool(a.set) or (a.migrate and a.apply)
    db = _s.connect(path, timeout=60) if write else _s.connect(f'file:{path}?mode=ro', uri=True, timeout=60)
    if a.migrate:
        migrate_sources(db, apply=a.apply)
        if not a.apply:
            print('dry run: nothing written (--apply to write)')
        return
    if a.set:
        if a.public is None:
            raise SystemExit('--set needs --public 0|1')
        print(a.set, register_source(db, a.set, a.public, prefix=a.prefix, kind=a.kind, label=a.label, url=a.url,
                                     finder=a.finder, note=a.note))
        return
    S = registry(db)
    if a.check:
        for s in a.check:
            r = S.lookup(s)
            print(f"{s}: {'public' if r and r['public'] else 'private'} "
                  + (f"(row {r['name']}{'*' if r['prefix'] else ''}{', ' + r['kind'] if r.get('kind') else ''})" if r else '(no row)'))
        return
    print('source registry: ' + ('ABSENT (fallback constants; `pk.py sources --migrate` creates it)' if S.legacy
                                 else f'{len(S.rows)} rows') + '.  * = prefix row; the most specific matching row decides')
    cnt = {}
    if a.counts:
        for src, k in db.execute('SELECT source, count(*) FROM sighting GROUP BY source'):
            r = S.lookup(src)
            key = (r['name'], r['prefix']) if r else None
            c = cnt.setdefault(key, [0, 0]); c[0] += k; c[1] += 1
    rows = sorted(S.rows, key=lambda r: (r['name'], -r['prefix']))
    folded = collections.Counter()           # exact rows that only repeat their parent's flag: one line per parent
    for r in rows:
        par = S._parent(r)
        if not getattr(a, 'all', False) and not r['prefix'] and par is not None and par['public'] == r['public']:
            folded[par['name']] += 1
            c = cnt.pop((r['name'], 0), None)
            if c:
                pc = cnt.setdefault((par['name'], 1), [0, 0]); pc[0] += c[0]; pc[1] += c[1]
    for r in rows:
        par = S._parent(r)
        if not getattr(a, 'all', False) and not r['prefix'] and par is not None and par['public'] == r['public']:
            continue
        c = cnt.get((r['name'], r['prefix']))
        print(f"  {'public ' if r['public'] else 'PRIVATE'} {r['name'] + ('*' if r['prefix'] else ''):40s} "
              f"{(r.get('kind') or ''):12s} {(r.get('finder') or '')[:16]:16s} {(r.get('url') or '')[:48]:48s}"
              + (f" {c[0]:8d} sightings {c[1]:6d} sources" if c else '')
              + (f"  (+ {folded[r['name']]} exact rows, same flag: --all)" if r['prefix'] and folded[r['name']] else ''))
    if a.counts and None in cnt:
        print(f'  (no row: private)  {cnt[None][0]} sightings, {cnt[None][1]} sources')


def claimlog_cli(path, a):
    """`pk.py claimlog`: --migrate [--apply] creates the claim history table; else read only: the log of --n, or the
    lowest claim per n at --at (one line per n), over --source"""
    import sqlite3 as _s
    write = a.migrate and a.apply
    db = _s.connect(path, timeout=60) if write else _s.connect(f'file:{path}?mode=ro', uri=True, timeout=60)
    if a.migrate:
        migrate_claim_log(db, apply=a.apply)
        if not a.apply:
            print('dry run: nothing written (--apply to write)')
        return
    if not has_claim_log(db):
        raise SystemExit('no claim_log table (pk.py claimlog --migrate --apply creates it)')
    src = a.source.split(',') if a.source else None
    if a.at:
        C = claims_at(db, a.at, src, a.n)
        for k in sorted(C):
            r = C[k]
            print(f"{k:5d} {r['s']:.12f} {r['at']} {r['source']} {r['finder'] or ''}")
        print(f'{len(C)} n with a claim by {utc_text(a.at)}')
        return
    R = claim_history(db, a.n, src)
    for r in R[-a.limit:] if a.limit else R:
        print(f"{r['n']:5d} {r['s']:.12f} at {r['at']} (claimed {r['claimed'] or '-'}, seen {r['seen']}) "
              f"{r['source']} {r['finder'] or ''}")
    st = collections.Counter(r['source'] for r in R)
    print(f'{len(R)} rows: ' + ', '.join(f'{k} {v}' for k, v in st.most_common(8)))
