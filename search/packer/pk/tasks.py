#!/usr/bin/env python3
"""The compute pool (11-01): many short single-threaded units, highest priority first, no core counts.

A unit is one command: usually one application (pick a packing, apply moves, maybe store a child), or a short loop;
aim for 10-60 s, a few minutes at most.  A campaign is a stream of units with a priority: a list (`add`), or a command
repeated until its CPU budget is spent (`repeat`; the command picks its own work when it starts).  Nothing is preempted:
a new high-priority campaign takes each slot as a unit ends.

  python3 pk/tasks.py add CAMPAIGN [--prio now|high|normal|low|fill] [--cwd DIR] -- CMD ARGS...    one unit
  python3 pk/tasks.py add CAMPAIGN [--prio ...] --file LINES                              one unit per line ('-': stdin)
  python3 pk/tasks.py repeat CAMPAIGN --budget CPU_H [--prio low] -- CMD ARGS...
  python3 pk/tasks.py repeat CAMPAIGN --every SECONDS [--prio ...] -- CMD   one at a time, no budget, keeps the pool up
  python3 pk/tasks.py ls                                   campaigns, slots, load
  python3 pk/tasks.py run CAMPAIGN --file LINES [--then 'READOUT CMD'] [--once] [--prio ...]   queue, wait, read out
  python3 pk/tasks.py wait CAMPAIGN [CAMPAIGN ...] [--any] [--timeout S]   until it ends (exit 1 if paused by failures)
  python3 pk/tasks.py wait CAMPAIGN ... --status           one line each, at once: the hand-back line
  python3 pk/tasks.py cancel CAMPAIGN [--kill] [--drop]    hold what is pending; --kill also ends running units;
                                                           --drop discards the pending (and held) units
  python3 pk/tasks.py resume CAMPAIGN                      after a failure pause or a cancel (held units queue again)
  python3 pk/tasks.py limit [N]                            slots (default 16); `limit 0` drains for timing runs
  python3 pk/tasks.py cap CAMPAIGN [--run N] [--pending M]  per-campaign caps ('none' removes one; shown in ls)
  python3 pk/tasks.py fair [--rule recent|finished]        fairness view of active campaigns; --rule sets the tie-break
  python3 pk/tasks.py restart [--timeout S]                the dispatcher runs the current pk/tasks.py; no unit lost
  python3 pk/tasks.py drain on|off|status [--wait] [--timeout S]   on: no new top-level work (see "Restart, drain")
  add / repeat ... --group NAME                            campaigns of one group share as one ('none' removes it)
  add / run / repeat ... --then 'CMD' --owner WHO         readout, owner (see "Run"); add / run --once: skip known lines

Rules.  A unit starts while running units + outside load < limit.  Outside load = runnable threads (/proc/loadavg)
minus running units and NOISE, smoothed: renders, long `jobs.py start` runs and everything else make the pool start fewer units.
Priority `now` (11-15) is for interactive requests only (a person is waiting for the result): its units start at once,
over the limit and the outside load, up to `limit` running `now` units of their own.  Nothing is preempted: the pool
runs over the limit until other units end, and every other unit still waits for running units (`now` ones included) +
outside load < limit.  A `now` repeat campaign without pending units takes at most one such extra slot (more only
within the limit).  `limit 0` holds `now` units too (a drained pool stays drained for timing runs).
Priorities are named for why the work exists (12-17; reworded 12-22): `now` someone is waiting; `high` a short step in a
live conversation (its answer is due within a few minutes); `normal` planned or bulk work, including a run a
conversation asked for, once it is long enough to walk away from; `low` a reaction to something new; `fill` run-to-dry
work, only when nothing else wants the slot.  These are guidelines: the aim is that several sessions share the pool
well and nobody waits longer than needed, so use judgment and say so when a case is unusual.  Several scripts default
to `high` (`pk.py try` among them): pass `--prio normal` for a sweep.
Changing priority is rarely urgent.  The usual answer to "that should run lower" is to let it finish and launch the
next one lower.  To move what is still queued, add to the campaign again at the new level (`add NAME --prio normal --
true`; a repeat campaign: its `repeat` line with the new --prio); running units carry on, and a live tasks.Executor sets
its own level again at its next submit.  No need to cancel unless someone asks for the slots back.
Within a level the order is automatic.  Rows first stored by a `fill` unit carry the tag pool:fill, and get
react follow-ups only when they are a store best (pk/react.py).
Campaign caps (11-17): `--run N` = at most N running units of that campaign (default unlimited; the slots it leaves go
to the next campaign); `--pending M` = at most M pending units: an `add` beyond it drops the oldest pending units (a
line in runs/tasks/<campaign>/log says how many), so a producer that queues faster than its cap lets run keeps only
its newest work.  Both are stored on the campaign row and survive later `add` / `repeat` calls.
Next unit (11-28): highest priority, then the group with the fewest running units, then the group whose last unit start
is oldest (a group that never started counts from its creation time, so it joins the round where it arrived instead of
jumping ahead of all), then the campaign's own last start, then the oldest campaign: round robin, with no memory of
lifetime totals, so a long campaign is not starved by a stream of fresh ones.  A group (`--group NAME` on add
/ repeat; stored on the campaign, kept by later calls without --group) makes its campaigns count as one for the running
count and the last start, so splitting work into many campaigns does not take a larger share; a campaign without one
is its own group.  The rule before 11-28 (per campaign: fewest running, then fewest finished = units + fails, groups
ignored) stays selectable: `tasks.py fair --rule finished` (back: `--rule recent`, the default); it is a setting in the
pool database, read at every pick, so it takes effect at once (on a dispatcher of this version: the dispatcher is one
long-lived process, `tasks.py _dispatch`, and runs the code it started with).  `tasks.py fair` shows, per
active campaign, its group, the group's running units, the time since its last unit start and its oldest queued unit.
A command exits 75 for "nothing to do now": its campaign backs off, and a repeat campaign ends after IDLE_END s of
that.  FAIL_STOP failures in a row pause a campaign.  Budgets are checked as units finish, so they can overrun slightly.
A script that runs calls in parallel uses tasks.Executor (no private pools, 11-02): it stays an ordinary sleeping
process and every call is a unit (the function must be importable, as with spawn; see the class).
Run (11-30).  `run` = `add` + `wait` + the readout, meant to be started as a background command by whoever needs the
result.  It is restartable: kill it and run the same line again (`--once`: lines the campaign already has pending,
running, held or finished ok are not queued again; identical lines count with their multiplicity; failed or killed
ones are).  `--then CMD` registers the campaign's readout: it runs once per drain (the campaign done: no pending or
running units), with cwd the packer directory, output in runs/tasks/<campaign>/readout.txt.  Whoever sees the drain
first runs it: the blocking `run` / `wait` (in the foreground), `wait --status` (detached), or the dispatcher
(detached; a dispatcher from before 11-30 does not).  Queuing new units starts a new drain.  Units keep running when
the caller exits or hands back: the hand-back is the `wait NAME --status` line.  Owner: --owner, else $PK_OWNER,
else $CLAUDE_CODE_SESSION_ID (never inside a pool unit).  A campaign with an owner or a readout, work or a due
readout left, and no live `run` / `wait` on it is flagged ORPHAN in `ls` (tasks.orphans() for other tools); a live
script using tasks.Executor is not seen, so its campaign shows ORPHAN too: only a label, nothing is stopped.
`cancel` keeps pending units as held (not run, not lost; `resume` or a new `add` queues them again); `--drop` deletes.
Logs: runs/tasks/<campaign>/log (every unit, appended when it ends), u<id>.log (a failed unit's own output).
Restart, drain (12-19).  `restart` sends the dispatcher SIGHUP: it ends its loop pass and exec's the current code in the
same process (same pid, the lock held throughout), so running units stay its children and are recorded as before;
it refuses code that does not compile.  A dispatcher that starts and finds running units of a dead or killed one adopts
those still alive (they count as running; their rows close when they end, exit status and CPU unknown, not failures)
and closes the rows of the dead ones.  `drain on`: no new top-level unit starts (repeat campaigns and `now` units
included); units queued from inside a running unit (an Executor or `add` in a unit: $PK_POOL_UNIT) still start, so
nested work finishes; `drain on --wait` returns 0 once nothing runs; `drain off` lets the held work start.
"""
from __future__ import annotations
import argparse, fcntl, importlib.util, json, os, pickle, resource, shlex, shutil, signal, sqlite3, subprocess, sys, threading, time, traceback
from concurrent.futures import Future

try:
    from .jobs import THREAD_VARS
except ImportError:
    from jobs import THREAD_VARS

HERE = os.path.dirname(os.path.abspath(__file__))
DIR = os.path.abspath(os.environ.get('PK_TASKS', os.path.join(HERE, '..', 'runs', 'tasks')))
LIMIT = 16               # slots (~/math/CLAUDE.md: about 16 busy processes)
PRIO = {'now': -1, 'high': 0, 'normal': 1, 'low': 2, 'fill': 3}     # now: started over the limit (docstring)
EX_IDLE = 75             # EX_TEMPFAIL: "nothing to do right now"
BACKOFF = 15.0           # s a campaign waits after an idle exit
IDLE_END = 600.0         # s of only idle exits that end a repeat campaign
FAIL_STOP = 5
NOISE = 0.5              # runnable threads above the units with no outside work (desktop); 0.5 (was 2, 11-30): total load settles
                         # near the 16-core target when in-session work runs beside the pool (measured 11-30: 16 units = 15.67
                         # runnable threads, outside work added about 2.9).  round(ema - 0.5) ignores under one outside thread
LINGER = 60.0            # s the dispatcher stays after the last unit
SCHEMA = """
CREATE TABLE IF NOT EXISTS campaign(name TEXT PRIMARY KEY, prio INT, repeat TEXT, cwd TEXT, budget_h REAL, status TEXT,
  note TEXT, t0 REAL, next_t REAL DEFAULT 0, last_work REAL, units INT DEFAULT 0, fails INT DEFAULT 0,
  consec INT DEFAULT 0, cpu REAL DEFAULT 0, wall REAL DEFAULT 0, max_wall REAL DEFAULT 0, every REAL);
CREATE TABLE IF NOT EXISTS unit(id INTEGER PRIMARY KEY, campaign TEXT, cmd TEXT, cwd TEXT, state TEXT, pid INT, t0 REAL);
CREATE INDEX IF NOT EXISTS unit_state ON unit(state, campaign);
CREATE TABLE IF NOT EXISTS ctl(key TEXT PRIMARY KEY, value REAL);
"""
ADDED = (('campaign', 'every', 'REAL'), ('campaign', 'max_run', 'INT'), ('campaign', 'max_pending', 'INT'),
         ('campaign', 'grp', 'TEXT'),          # 11-28: fairness group (NULL: the campaign alone)
         ('campaign', 'last_start', 'REAL'),   # 11-28: time of its latest unit start (NULL: none yet)
         ('unit', 'tq', 'REAL'),               # 11-28: time queued (NULL: queued by an older tasks.py)
         ('campaign', 'ro_cmd', 'TEXT'),       # 11-30: readout command (docstring "Run")
         ('campaign', 'owner', 'TEXT'),        # 11-30: who queued it (session id or --owner)
         ('campaign', 'track', 'INT'),         # 11-30: 1: record ended units in `ended` (for --once)
         ('campaign', 'ro_t', 'REAL'),         # 11-30: readout claimed at (NULL: not run in this drain)
         ('campaign', 'ro_who', 'TEXT'),       # 11-30: process running it ('pid:start ticks')
         ('campaign', 'ro_rc', 'INT'),         # 11-30: its exit status (NULL: running, or its runner died)
         ('campaign', 'ro_end', 'REAL'),       # 11-30: when it ended
         ('unit', 'nested', 'INT'))            # 12-19: 1: queued from inside a pool unit (runs while draining)
# 11-30: tables and triggers created after the columns above.  The triggers record which units of a tracked campaign
# ended and which of them ended ok, from the dispatcher's own statements (_finish deletes the running unit, then adds
# rc==0 to units, in one transaction), so they work under a dispatcher that predates them.
SCHEMA2 = """
CREATE TABLE IF NOT EXISTS ended(id INTEGER PRIMARY KEY, campaign TEXT, cmd TEXT, ok INT, t REAL);
CREATE INDEX IF NOT EXISTS ended_c ON ended(campaign, id);
CREATE TABLE IF NOT EXISTS waiter(who TEXT, campaign TEXT, t REAL);
CREATE TRIGGER IF NOT EXISTS unit_ended AFTER DELETE ON unit WHEN old.state='running'
  AND EXISTS (SELECT 1 FROM campaign WHERE name=old.campaign AND track=1)
  BEGIN INSERT INTO ended(campaign, cmd, t) VALUES (old.campaign, old.cmd, CAST(strftime('%s', 'now') AS REAL)); END;
CREATE TRIGGER IF NOT EXISTS unit_ok AFTER UPDATE OF units ON campaign WHEN new.units > old.units AND new.track=1
  BEGIN UPDATE ended SET ok=1 WHERE id=(SELECT MAX(id) FROM ended WHERE campaign=new.name); END;
"""
RULES = ('recent', 'finished')                # tie-break after the running count: ctl 'fair' = index (docstring)


def connect():
    os.makedirs(DIR, exist_ok=True)
    db = sqlite3.connect(os.path.join(DIR, 'tasks.sqlite'), timeout=30, isolation_level=None)
    db.execute('PRAGMA journal_mode=WAL'); db.execute('PRAGMA synchronous=NORMAL')
    db.executescript(SCHEMA)
    cols = {t: {r[1] for r in db.execute(f'PRAGMA table_info({t})')} for t in ('campaign', 'unit')}
    for t, c, typ in ADDED:                          # new columns: ADD COLUMN only (no rebuild; safe under a live pool)
        if c not in cols[t]:
            try:
                db.execute(f'ALTER TABLE {t} ADD COLUMN {c} {typ}')
            except sqlite3.OperationalError as e:      # another process added it first
                if 'duplicate column' not in str(e):
                    raise
            if c == 'last_start':                    # units running now count as starts
                db.execute("UPDATE campaign SET last_start=(SELECT MAX(t0) FROM unit WHERE campaign=campaign.name "
                           "AND state='running') WHERE status='active'")
    db.execute('CREATE INDEX IF NOT EXISTS campaign_grp ON campaign(grp)')
    if not db.execute("SELECT 1 FROM sqlite_master WHERE name='unit_ok'").fetchone():
        db.executescript(SCHEMA2)                    # IF NOT EXISTS throughout: concurrent first runs are fine
    return db


def fair_rule(db):
    r = db.execute("SELECT value FROM ctl WHERE key='fair'").fetchone()
    return RULES[int(r[0])] if r and 0 <= int(r[0]) < len(RULES) else RULES[0]


def limit(db):
    r = db.execute("SELECT value FROM ctl WHERE key='limit'").fetchone()
    return int(r[0]) if r else LIMIT


def draining(db):
    r = db.execute("SELECT value FROM ctl WHERE key='drain'").fetchone()
    return bool(r and r[0])


def runnable():
    """runnable threads on the machine, this reader excluded"""
    return int(open('/proc/loadavg').read().split()[3].split('/')[0]) - 1


# ------------------------------------------------------------------ the dispatcher

def _pick(db, now, urgent=False, drain=False):
    """-> (campaign, unit id or None, repeat cmd, cwd) of the next unit, or None.  urgent: only `now` campaigns, and a
    repeat one only while it has no running unit (the over-limit start, see dispatch).  drain (12-19): only units
    queued from inside a pool unit (no repeat starts)"""
    own_run = "(SELECT COUNT(*) FROM unit WHERE campaign=c.name AND state='running')"
    if fair_rule(db) == 'finished':                  # before 11-28: per campaign, then lifetime units + fails
        order = f"{own_run}, units + fails, t0"
    else:                                            # per group: running units, then least recently started
        order = (f"CASE WHEN c.grp IS NULL THEN {own_run} ELSE (SELECT COUNT(*) FROM unit r JOIN campaign g ON "
                 "g.name=r.campaign WHERE r.state='running' AND g.grp=c.grp) END, "
                 "CASE WHEN c.grp IS NULL THEN COALESCE(c.last_start, c.t0) ELSE (SELECT COALESCE(MAX(g.last_start), "
                 "MIN(g.t0)) FROM campaign g WHERE g.grp=c.grp) END, COALESCE(c.last_start, c.t0), t0")
    return db.execute(
        "SELECT name, (SELECT MIN(id) FROM unit WHERE campaign=name AND state='pending'" + (" AND nested IS NOT NULL" if drain else "") +
        ") u, repeat, cwd FROM campaign c "
        f"WHERE status='active' AND next_t<=? AND (u IS NOT NULL OR {'0' if drain else 'repeat IS NOT NULL'}) "
        "AND NOT (every IS NOT NULL AND EXISTS (SELECT 1 FROM unit WHERE campaign=name AND state='running')) "   # --every: one at a time, even when a unit hangs past the interval
        "AND (max_run IS NULL OR (SELECT COUNT(*) FROM unit WHERE campaign=name AND state='running') < max_run) "   # cap --run
        + (f"AND prio<={PRIO['now']} AND (u IS NOT NULL OR NOT EXISTS (SELECT 1 FROM unit WHERE campaign=name AND state='running')) "
           if urgent else "") +
        f"ORDER BY prio, {order} LIMIT 1", (now,)).fetchone()


def _claim(db, name, uid, pid, t):
    """the bookkeeping of a unit start"""
    db.execute("UPDATE unit SET state='running', pid=?, t0=? WHERE id=?", (pid, t, uid))
    db.execute('UPDATE campaign SET last_start=? WHERE name=?', (t, name))
    db.execute('UPDATE campaign SET next_t=?+every WHERE name=? AND every IS NOT NULL', (time.time(), name))


def _launch(db, pick, urgent=False):
    name, uid, rep, cwd = pick
    if uid is None:
        uid = db.execute("INSERT INTO unit(campaign, cmd, cwd, state, tq) VALUES (?,?,?,'pending',?)",
                         (name, rep, cwd, time.time())).lastrowid
    cmd, cwd = db.execute('SELECT cmd, cwd FROM unit WHERE id=?', (uid,)).fetchone()
    d = os.path.join(DIR, name); os.makedirs(d, exist_ok=True)
    t_l = time.time()                                # unit ids are reused after DELETE: the launch time makes the unit-log
    env = dict(os.environ, PYTHONUNBUFFERED='1', PK_JOB_NAME=name, PK_POOL_UNIT=pool_ref(name, uid, t_l))   # reference unique
    for k in [k for k in env if k.startswith('CLAUDE') or k == 'PK_OWNER']:     # units are not owned by whoever
        del env[k]                                                                  # started the dispatcher
    for v in THREAD_VARS:
        env.setdefault(v, '1')
    with open(os.path.join(d, f'u{uid}.log'), 'w') as out:
        try:
            p = subprocess.Popen(json.loads(cmd), cwd=cwd, stdout=out, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                 start_new_session=True, env=env)
        except OSError as e:                         # a command that cannot start is a failed unit
            out.write(f'cannot start: {e}\n'); _finish(db, uid, name, 127, 0.0, 0.0); return None
    _claim(db, name, uid, p.pid, t_l)
    return p, uid, name, time.time(), urgent


def _finish(db, uid, name, rc, cpu, wall):
    """rc None (12-19): an adopted unit, exit status unknown: not a failure, the failure count is left as it is"""
    now = time.time()
    f = os.path.join(DIR, name, f'u{uid}.log')
    fail = rc not in (0, EX_IDLE, None)
    if not fail and os.path.exists(f):               # kept only on failure; one log per campaign otherwise
        if os.path.getsize(f):
            with open(f, 'rb') as a, open(os.path.join(DIR, name, 'log'), 'ab') as b:
                b.write(a.read())
        os.remove(f)
    row = db.execute('SELECT cmd, t0 FROM unit WHERE id=?', (uid,)).fetchone()
    db.execute('BEGIN IMMEDIATE')
    db.execute('DELETE FROM unit WHERE id=?', (uid,))
    db.execute('UPDATE campaign SET cpu=cpu+?, wall=wall+?, max_wall=MAX(max_wall, ?), units=units+?, fails=fails+?, '
               'consec=CASE WHEN ? THEN consec+1 WHEN ? THEN consec ELSE 0 END, '
               'last_work=CASE WHEN ?=0 THEN ? ELSE last_work END, next_t=CASE WHEN ? THEN ? ELSE next_t END WHERE name=?',
               (cpu, wall * (rc != EX_IDLE), wall, rc == 0, fail, fail, rc in (EX_IDLE, None), rc, now, rc == EX_IDLE, now + BACKOFF, name))
    db.execute('UPDATE campaign SET next_t=?+every WHERE name=? AND every IS NOT NULL', (now, name))
    st, rep, budget, used, consec, last, every = db.execute('SELECT status, repeat, budget_h, cpu, consec, last_work, every '
                                                            'FROM campaign WHERE name=?', (name,)).fetchone()
    left = db.execute("SELECT COUNT(*) FROM unit WHERE campaign=? AND state='pending'", (name,)).fetchone()[0]
    run = db.execute("SELECT COUNT(*) FROM unit WHERE campaign=? AND state='running'", (name,)).fetchone()[0]
    new, note = None, None
    if st == 'active':
        if consec >= FAIL_STOP:
            new, note = 'paused', f'{consec} failures in a row; see {f}'
        elif budget is not None and used >= budget * 3600:
            new, note = 'done', 'budget spent'
        elif rep and not every and now - last > IDLE_END:
            new, note = 'done', 'nothing to do'
        elif not rep and not left and not run:
            new, note = 'done', None
    if new:
        db.execute('UPDATE campaign SET status=?, note=? WHERE name=?', (new, note, name))
        if new == 'done':
            db.execute("DELETE FROM unit WHERE campaign=? AND state='pending'", (name,))
    db.execute('COMMIT')
    _unitlog(uid, name, rc, cpu, wall, row)


def unit_prio():
    """the priority name of the pool campaign this process is a unit of, or None (not a unit, or unknown); looked up once"""
    if not hasattr(unit_prio, 'v'):
        unit_prio.v = None
        ref = os.environ.get('PK_POOL_UNIT')
        if ref:
            try:
                db = sqlite3.connect(f'file:{os.path.join(DIR, "tasks.sqlite")}?mode=ro', uri=True, timeout=10)
                r = db.execute('SELECT prio FROM campaign WHERE name=?', (ref.rsplit(':', 2)[0],)).fetchone(); db.close()
                unit_prio.v = {v: k for k, v in PRIO.items()}.get(r[0]) if r else None
            except sqlite3.Error:
                pass
    return unit_prio.v


def pool_ref(name, uid, t0):
    return f'{name}:{uid}:{int(t0 * 1000):x}'


def _unitlog(uid, name, rc, cpu, wall, row):
    """one unit-log row per pool unit (11-14; lvl 'pool': the command, its CPU / wall and exit status; the finer rows
    a unit writes itself carry pool = '<campaign>:<id>').  Never raises."""
    try:
        try:
            from . import unitlog as UL
        except ImportError:
            import unitlog as UL
        cmd = json.loads(row[0]) if row and row[0] else None
        UL.log(uid='p:' + (pool_ref(name, uid, row[1]) if row and row[1] else f'{name}:{uid}'), lvl='pool', src='pool', campaign=name, arm=(cmd[2] if cmd and len(cmd) > 2 and cmd[1] == '-m'
                                                                               else os.path.basename(cmd[1]) if cmd and len(cmd) > 1 else None),
               t0=row[1] if row else None, cpu=round(cpu, 3), wall=round(wall, 3), code=None,
               st='ok' if rc == 0 else 'none' if rc == EX_IDLE else 'unknown' if rc is None else 'timeout' if rc in (-9, 137) else 'exception',
               info=dict(rc=rc, cmd=[str(c)[:200] for c in cmd[:40]] if cmd else None))
    except Exception:
        pass


class _Kept:
    """12-19: a running unit carried over an in-place restart: still our child, reaped by wait4 as before"""
    def __init__(self, pid):
        self.pid, self.returncode = pid, None


def _started(pid):
    """start time (epoch) of process pid, or None"""
    try:
        btime = next(float(l.split()[1]) for l in open('/proc/stat') if l.startswith('btime'))
        return btime + int(open(f'/proc/{pid}/stat').read().rsplit(')', 1)[1].split()[19]) / os.sysconf('SC_CLK_TCK')
    except (OSError, IndexError, ValueError, StopIteration):
        return None


def _carry(db, live, adopted):
    """12-19: the running rows at dispatcher start (this replaces deleting them).  Our own children (after an in-place
    restart) go back into `live`; a live unit of an earlier dispatcher (killed, crashed) is adopted: it counts as running
    and its row is closed when its process is gone; a row whose process is gone is closed now.  -> rows closed"""
    gone = 0
    for uid, name, pid, t0, prio in db.execute("SELECT u.id, u.campaign, u.pid, u.t0, c.prio FROM unit u LEFT JOIN campaign c "
                                               "ON c.name=u.campaign WHERE u.state='running'").fetchall():
        try:
            urgent = prio is not None and prio <= PRIO['now']
            try:
                os.waitid(os.P_PID, pid, os.WEXITED | os.WNOHANG | os.WNOWAIT); child = True     # (a zombie counts)
            except ChildProcessError:
                child = False
            if child:
                live[pid] = (_Kept(pid), uid, name, t0, urgent); continue
            st, who = _started(pid), _proc(pid)
            try:
                sid = os.getsid(pid)
            except OSError:
                sid = None
            if who and st is not None and t0 - 2 <= st <= t0 + 60 and sid == pid:   # the unit's process, not a reused pid
                adopted[pid] = (who, uid, name, t0, urgent); continue
            _finish(db, uid, name, None, 0.0, 0.0); gone += 1
        except Exception as e:                       # never die on a strange row: close it
            print(f'carry: unit {uid} of {name} (pid {pid}): {e!r}; row closed', flush=True)
            try:
                if db.in_transaction:
                    db.execute('ROLLBACK')
                _finish(db, uid, name, None, 0.0, 0.0); gone += 1
            except Exception as e2:
                print(f'carry: closing unit {uid} failed too: {e2!r}', flush=True)
    return gone


HUP = []             # 12-19: SIGHUP seen (`restart`): exec at the end of the loop pass


def _reexec(db, lock, ema):
    """12-19: exec the current pk/tasks.py in this process (`restart`).  The pid stays, so running units stay our children
    (reaped by wait4 with exit status and rusage).  The flock belongs to the open lock file, so the fd is kept across the
    exec (inheritable, its number in $PK_TASKS_EXEC) and the lock never lapses: no `add` can start a second dispatcher
    in between.  -> a new db connection if the exec did not happen"""
    f = os.path.abspath(__file__)
    try:
        compile(open(f).read(), f, 'exec')
    except Exception as e:
        print(f'restart refused: {f} does not compile ({e!r}); still on the old code', flush=True); return db
    print(f"{time.strftime('%Y-%m-%dT%H:%M:%S')} restart: exec of the current code in pid {os.getpid()}", flush=True)
    signal.pthread_sigmask(signal.SIG_BLOCK, {signal.SIGHUP})   # until the new code catches it (the default kills)
    os.set_inheritable(lock.fileno(), True); db.close()
    sys.stdout.flush(); sys.stderr.flush()
    try:
        os.execve(sys.executable, [sys.executable, f, '_dispatch'], dict(os.environ, PK_TASKS_EXEC=f'{lock.fileno()}:{ema:.4f}'))
    except OSError as e:
        print(f'restart: exec failed ({e!r}); still on the old code', flush=True)
        os.set_inheritable(lock.fileno(), False); signal.pthread_sigmask(signal.SIG_UNBLOCK, {signal.SIGHUP})
        return connect()


def dispatch():
    path, ema, lock = os.path.join(DIR, 'dispatcher.lock'), 0.0, None
    ex = os.environ.pop('PK_TASKS_EXEC', None)       # 12-19: an in-place restart: the lock came with this fd (_reexec)
    if ex:
        try:
            fd, e = ex.split(':'); fd = int(fd)
            if os.fstat(fd).st_ino == os.stat(path).st_ino:
                lock = os.fdopen(fd, 'w'); os.set_inheritable(fd, False); ema = float(e)
        except (OSError, ValueError) as e:
            print(f'restart: lock fd not usable ({e!r}); taking the lock anew', flush=True)
    if lock is None:
        lock = open(path, 'w')
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            return                                   # one is already running
    signal.signal(signal.SIGHUP, lambda *a: HUP.append(1))
    db = connect()
    live, adopted = {}, {}                           # adopted: pid -> ('pid:ticks', uid, name, t0, urgent) (_carry)
    gone = _carry(db, live, adopted)
    db.executemany('INSERT OR REPLACE INTO ctl VALUES (?,?)', [('disp_pid', os.getpid()), ('disp_t', time.time()),
                                                              ('disp_kept', len(live)), ('disp_adopted', len(adopted))])
    if ex or live or adopted or gone:
        print(f"{time.strftime('%Y-%m-%dT%H:%M:%S')} dispatcher pid {os.getpid()} {'restarted in place' if ex else 'up'}: "
              f'{len(live)} running units kept, {len(adopted)} adopted, {gone} rows of ended units closed', flush=True)
    signal.pthread_sigmask(signal.SIG_UNBLOCK, {signal.SIGHUP})
    last_sample, last_busy, last_ro = 0.0, time.time(), 0.0
    signal.signal(signal.SIGTERM, lambda *a: sys.exit(0))    # units keep running, as after a crash (the next one adopts them)
    while True:
        now = time.time()
        while live:                                  # reap
            try:
                pid, status, ru = os.wait4(-1, os.WNOHANG)
            except ChildProcessError:
                break
            if not pid:
                break
            r = live.pop(pid, None)
            if r is None:                            # a child that is not a unit (a detached readout): reaped, nothing
                continue                             # to record (12-04: this was a KeyError that killed the dispatcher)
            p, uid, name, t0, _ = r
            p.returncode = os.waitstatus_to_exitcode(status)
            _finish(db, uid, name, p.returncode, ru.ru_utime + ru.ru_stime, now - t0)
        if now - last_sample >= 1.0:
            for pid, (who, uid, name, t0, _) in list(adopted.items()):     # 12-19: adopted units end when their process is gone
                try:
                    if _proc(pid) != who:
                        del adopted[pid]; _finish(db, uid, name, None, 0.0, now - t0)
                except Exception as e:
                    adopted.pop(pid, None); print(f'adopted unit {uid} of {name}: {e!r}; dropped', flush=True)
            ema, last_sample = 0.8 * ema + 0.2 * max(0, runnable() - 1 - len(live) - len(adopted)), now     # - 1: the dispatcher itself
        cap, drain = limit(db), draining(db)
        outside = 0 if os.environ.get('PK_TASKS_NO_OUTSIDE') else max(0, round(ema - NOISE))     # (tests on a busy machine)
        urgent = sum(r[4] for r in live.values()) + sum(r[4] for r in adopted.values())  # running `now` units: up to cap of them, over the limit
        while urgent < cap:
            p = _pick(db, now, urgent=True, drain=drain)
            if not p:
                break
            r = _launch(db, p, True)
            if r:
                live[r[0].pid] = r; urgent += 1
        while len(live) + len(adopted) + outside < cap:
            p = _pick(db, now, drain=drain)
            if not p:
                break
            r = _launch(db, p)
            if r:
                live[r[0].pid] = r       # keep the Popen: a dropped one is reaped by the next Popen call, behind wait4
        if now - last_ro >= 5.0:                     # readouts of drained campaigns (detached; docstring "Run")
            last_ro = now
            for n, in db.execute(f"SELECT name FROM campaign c WHERE {_DUE}").fetchall():
                if _ro_stale(db, n):
                    _readout_detached(n)
        if live or adopted:
            last_busy = now
        elif now - last_busy > LINGER and not _work_left(db):
            fcntl.flock(lock, fcntl.LOCK_UN)         # then look once more: an `add` that saw the lock held has
            if not _work_left(db):                   # committed by now, and one that comes later starts a new dispatcher
                return
            fcntl.flock(lock, fcntl.LOCK_EX)
        if HUP:                                      # 12-19: `restart`, at the end of a pass (nothing half done)
            HUP.clear(); db = _reexec(db, lock, ema)
        time.sleep(0.1)


def _work_left(db):
    return db.execute("SELECT 1 FROM campaign c WHERE status='active' AND (repeat IS NOT NULL OR EXISTS "
                      "(SELECT 1 FROM unit u WHERE u.campaign=c.name AND state IN ('pending', 'running')))").fetchone() is not None


def ensure_dispatcher():
    lock = open(os.path.join(DIR, 'dispatcher.lock'), 'w')
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        return
    lock.close()
    out = open(os.path.join(DIR, 'dispatcher.log'), 'a')
    subprocess.Popen([sys.executable, os.path.abspath(__file__), '_dispatch'], cwd=HERE, stdout=out, stderr=out,
                     stdin=subprocess.DEVNULL, start_new_session=True)


# ------------------------------------------------------------------ commands

def _campaign(db, name, prio, cwd, rep=None, budget=None, every=None, group=None):
    """group: None keeps the campaign's group, 'none' removes it"""
    db.execute("INSERT INTO campaign(name, prio, repeat, cwd, budget_h, every, status, t0, grp) VALUES (?,?,?,?,?,?,'active',?,?) "
               "ON CONFLICT(name) DO UPDATE SET prio=excluded.prio, repeat=excluded.repeat, cwd=excluded.cwd, "
               "budget_h=excluded.budget_h, every=excluded.every, next_t=0, "
               "grp=CASE WHEN ? IS NULL THEN grp ELSE excluded.grp END, "
               "status=CASE status WHEN 'paused' THEN 'paused' ELSE 'active' END, note=CASE status WHEN 'paused' THEN note END",
               (name, PRIO[prio], rep, cwd, budget, every, time.time(), None if group in (None, 'none') else group, group))
    db.execute("UPDATE campaign SET last_work=? WHERE name=?", (time.time(), name))


def _owner(owner=None):
    """--owner, else $PK_OWNER, else the Claude Code session; '' inside a pool unit (rules, levels: not owned)"""
    if owner is not None:
        return owner
    if os.environ.get('PK_POOL_UNIT'):
        return ''
    return os.environ.get('PK_OWNER') or os.environ.get('CLAUDE_CODE_SESSION_ID') or ''


def _meta(db, name, then=None, owner=None, track=False):
    """readout, owner (an explicit one replaces; the default only fills an empty one), tracking (only ever set)"""
    if then is not None:
        db.execute('UPDATE campaign SET ro_cmd=? WHERE name=?', (then or None, name))
    if owner is not None:
        db.execute('UPDATE campaign SET owner=? WHERE name=?', (owner or None, name))
    elif _owner():
        db.execute("UPDATE campaign SET owner=? WHERE name=? AND (owner IS NULL OR owner='')", (_owner(), name))
    if track:
        db.execute('UPDATE campaign SET track=1 WHERE name=?', (name,))


def add(name, cmds, prio='normal', cwd=None, group=None, once=False, then=None, owner=None, stats=None, track=False):
    """queue units (each a list of arguments) in a campaign -> how many.  once: skip commands the campaign already
    has pending, running, held or finished ok (by multiplicity).  Held units of the campaign are queued again.
    then / owner: see the docstring "Run".  stats: a dict, filled with queued / restored / skipped.  track: record
    ended units (for a later --once) even without once / then."""
    db = connect(); cwd = os.path.abspath(cwd or os.getcwd())
    db.execute('BEGIN IMMEDIATE')
    exists = db.execute('SELECT 1 FROM campaign WHERE name=?', (name,)).fetchone()
    held = db.execute("SELECT COUNT(*) FROM unit WHERE campaign=? AND state='held'", (name,)).fetchone()[0]
    js = [json.dumps(c) for c in cmds]
    skipped = 0
    if once and exists:
        known = {}
        for c, in db.execute("SELECT cmd FROM unit WHERE campaign=? UNION ALL SELECT cmd FROM ended WHERE campaign=? AND ok=1",
                             (name, name)):
            known[c] = known.get(c, 0) + 1
        keep = []
        for c in js:
            if known.get(c, 0) > 0:
                known[c] -= 1; skipped += 1
            else:
                keep.append(c)
        js = keep
    if not js and not held and exists:               # nothing new: leave the campaign's state alone (an empty
        _meta(db, name, then, owner, once or then is not None or track)     # upsert would make a drained one active)
        db.execute('COMMIT')
        if stats is not None:
            stats.update(queued=0, restored=0, skipped=skipped)
        return 0
    _campaign(db, name, prio, cwd, group=group)
    _meta(db, name, then, owner, once or then is not None or track)
    db.execute("UPDATE unit SET state='pending' WHERE campaign=? AND state='held'", (name,))
    db.execute('UPDATE campaign SET ro_t=NULL, ro_who=NULL, ro_rc=NULL, ro_end=NULL WHERE name=?', (name,))  # a new drain
    tq, nested = time.time(), 1 if os.environ.get('PK_POOL_UNIT') else None     # nested: queued by a pool unit (drain)
    db.executemany("INSERT INTO unit(campaign, cmd, cwd, state, tq, nested) VALUES (?,?,?,'pending',?,?)",
                   [(name, c, cwd, tq, nested) for c in js])
    mp = db.execute('SELECT max_pending FROM campaign WHERE name=?', (name,)).fetchone()[0]
    drop = 0
    if mp is not None:                               # cap --pending: keep the newest mp pending units
        drop = db.execute("DELETE FROM unit WHERE id IN (SELECT id FROM unit WHERE campaign=? AND state='pending' "
                          "ORDER BY id DESC LIMIT -1 OFFSET ?)", (name, int(mp))).rowcount
    db.execute('COMMIT')
    if drop:
        os.makedirs(os.path.join(DIR, name), exist_ok=True)
        with open(os.path.join(DIR, name, 'log'), 'a') as o:
            o.write(f"tasks {time.strftime('%Y-%m-%dT%H:%M:%S')}: cap --pending {mp}: dropped the {drop} oldest pending units\n")
    if db.execute("SELECT 1 FROM campaign WHERE name=? AND status='paused'", (name,)).fetchone():
        print(f'tasks: campaign {name} is paused by failures; units wait until `tasks.py resume {name}`', file=sys.stderr, flush=True)
    ensure_dispatcher()
    if stats is not None:
        stats.update(queued=len(js), restored=held, skipped=skipped)
    return len(js)


def repeat(name, cmd, budget=None, prio='low', cwd=None, every=None, group=None, then=None, owner=None):
    db = connect()
    db.execute('BEGIN IMMEDIATE')
    _campaign(db, name, prio, os.path.abspath(cwd or os.getcwd()), json.dumps(cmd), budget, every, group)
    _meta(db, name, then, owner)
    db.execute('UPDATE campaign SET ro_t=NULL, ro_who=NULL, ro_rc=NULL, ro_end=NULL WHERE name=?', (name,))
    db.execute('COMMIT')
    ensure_dispatcher()


# ------------------------------------------------------------------ readout, waiters, status (11-30)

def _proc(pid):
    """'pid:start ticks' of a live process, or None"""
    try:
        return f"{pid}:{open(f'/proc/{pid}/stat').read().rsplit(')', 1)[1].split()[19]}"
    except (OSError, IndexError):
        return None


def _alive(who):
    return bool(who) and _proc(int(who.split(':')[0])) == who


ME = None


def _me():
    global ME
    ME = ME or _proc(os.getpid())
    return ME


# done, a readout registered, no units left, not claimed (or claimed by a process that died before it ended)
_DUE = ("c.status='done' AND c.ro_cmd IS NOT NULL AND NOT EXISTS (SELECT 1 FROM unit u WHERE u.campaign=c.name) "
        "AND (c.ro_t IS NULL OR c.ro_rc IS NULL)")


def _ro_stale(db, name):
    """is the readout of `name` due now (unclaimed, or its runner is gone)?"""
    r = db.execute(f'SELECT ro_t, ro_who FROM campaign c WHERE name=? AND {_DUE}', (name,)).fetchone()
    return bool(r) and (r[0] is None or not _alive(r[1]))


def readout_path(name):
    return os.path.join(DIR, name, 'readout.txt')


def readout(name, echo=True):
    """run the campaign's readout if it is due (claimed atomically: once per drain) -> its exit status, or None if
    it was not due.  Output to runs/tasks/<campaign>/readout.txt (and to stdout with echo)."""
    db = connect()
    db.execute('BEGIN IMMEDIATE')
    if not _ro_stale(db, name):
        db.execute('COMMIT'); return None
    cmd = db.execute('SELECT ro_cmd FROM campaign WHERE name=?', (name,)).fetchone()[0]
    db.execute('UPDATE campaign SET ro_t=?, ro_who=?, ro_rc=NULL, ro_end=NULL WHERE name=?', (time.time(), _me(), name))
    db.execute('COMMIT')
    os.makedirs(os.path.join(DIR, name), exist_ok=True)
    with open(readout_path(name), 'wb') as out:
        out.write(f"# readout of {name}, {time.strftime('%Y-%m-%d %H:%M:%S')}: {cmd}\n".encode()); out.flush()
        p = subprocess.Popen(['bash', '-c', cmd], cwd=os.path.dirname(HERE), stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
        for line in p.stdout:
            out.write(line); out.flush()
            if echo:
                sys.stdout.buffer.write(line); sys.stdout.flush()
        rc = p.wait()
    db.execute('UPDATE campaign SET ro_rc=?, ro_end=? WHERE name=?', (rc, time.time(), name))
    return rc


def _readout_detached(name):
    out = open(os.devnull, 'w')
    subprocess.Popen([sys.executable, os.path.abspath(__file__), '_readout', name], cwd=HERE, stdout=out, stderr=out,
                     stdin=subprocess.DEVNULL, start_new_session=True)


def _waiting(db):
    """campaigns with a live `run` / `wait` on them (stale rows are removed)"""
    live, dead = set(), set()
    for who, c in db.execute('SELECT who, campaign FROM waiter').fetchall():
        (live if _alive(who) else dead).add((who, c))
    for who, c in dead - live:
        db.execute('DELETE FROM waiter WHERE who=? AND campaign=?', (who, c))
    return {c for _, c in live}


def info(db, name, waiting=None):
    """one campaign's state as a dict (None if unknown): status, counts, CPU-h, owner, readout, orphan"""
    r = db.execute("SELECT status, units, fails, cpu, owner, ro_cmd, ro_t, ro_rc, ro_who, repeat IS NOT NULL, note, "
                   "(SELECT COUNT(*) FROM unit u WHERE u.campaign=c.name AND state='running'), "
                   "(SELECT COUNT(*) FROM unit u WHERE u.campaign=c.name AND state='pending'), "
                   "(SELECT COUNT(*) FROM unit u WHERE u.campaign=c.name AND state='held') FROM campaign c WHERE name=?",
                   (name,)).fetchone()
    if r is None:
        return None
    st, ok, fail, cpu, owner, then, ro_t, ro_rc, ro_who, rep, note, run, pend, held = r
    if not then:
        ro = None
    elif ro_t is not None and ro_rc is not None:
        ro = f'ran, rc {ro_rc}'
    elif ro_t is not None and _alive(ro_who):
        ro = 'running'
    elif st == 'done' and not run and not pend and not held:
        ro = 'due'
    else:
        ro = 'after drain'
    waiting = _waiting(db) if waiting is None else waiting
    work = st in ('active', 'paused') and (run or pend or rep)       # (a cancelled one's last units just finish)
    orphan = bool((owner or then) and name not in waiting and (work or ro == 'due'))
    return dict(name=name, status=st, ok=ok, failed=fail, running=run, pending=pend, held=held, cpu_h=cpu / 3600,
                owner=owner or '', then=then, readout=ro, readout_path=readout_path(name) if then else None,
                repeat=bool(rep), note=note, waiter=name in waiting, orphan=orphan)


def orphans(db=None):
    """[info dict] of the orphaned campaigns (a generic hook for status tools; db may be read-only and older)"""
    db = db or connect()
    cols = {r[1] for r in db.execute('PRAGMA table_info(campaign)')}
    if 'ro_cmd' not in cols:
        return []
    try:
        waiting = _waiting(db)
    except sqlite3.OperationalError:               # read-only connection: stale waiter rows stay
        waiting = {c for who, c in db.execute('SELECT who, campaign FROM waiter') if _alive(who)}
    names = [n for n, in db.execute("SELECT name FROM campaign c WHERE (owner IS NOT NULL AND owner!='' OR ro_cmd IS NOT NULL) "
                                    f"AND (status IN ('active', 'paused') OR ({_DUE}))")]
    return [d for d in (info(db, n, waiting) for n in names) if d['orphan']]


def status_line(d):
    """the one-line state of a campaign (info dict): the hand-back line"""
    if d is None:
        return '?'
    s = f"{d['name']}: " + ('running' if d['status'] == 'active' and d['running'] else d['status'])
    s += f" | {d['ok']} ok, {d['failed']} failed, {d['running']} running, " + \
         ('repeat' if d['repeat'] and d['status'] == 'active' else f"{d['pending']} pending") + \
         (f", {d['held']} held (tasks.py resume {d['name']})" if d['held'] else '') + f" | {d['cpu_h']:.2f} CPU-h"
    s += f" | owner {d['owner'][:8] or '-'}"
    if d['then']:
        s += f" | readout {d['readout_path']} ({d['readout']})"
    if d['note']:
        s += f" | {d['note']}"
    if d['orphan']:
        s += ' | ORPHAN (no live waiter)'
    return s


def _ended(db, name):
    """has the campaign stopped (not active, nothing running)?  -> status or None"""
    r = db.execute('SELECT status FROM campaign WHERE name=?', (name,)).fetchone()
    if r is None:
        sys.exit(f'no campaign {name}')
    running = db.execute("SELECT COUNT(*) FROM unit WHERE campaign=? AND state='running'", (name,)).fetchone()[0]
    return r[0] if r[0] != 'active' and not running else None


def wait(name, poll=1.0):
    """block until the campaign ends -> its status ('done', 'paused', 'cancelled')"""
    db = connect()
    while True:
        st = _ended(db, name)
        if st:
            return st
        time.sleep(poll)


def wait_many(names, any_=False, timeout=None, echo=True, poll=1.0):
    """block until every (any_: the first) campaign ends, running each due readout in the foreground and printing each
    one's status line as it ends -> {name: status} of those that ended (fewer on a timeout)"""
    db = connect()
    for n in names:
        _ended(db, n)                                # unknown names fail before anything is registered
    me = _me()
    db.executemany('INSERT INTO waiter VALUES (?,?,?)', [(me, n, time.time()) for n in names])
    left, out, t_end = list(names), {}, None if timeout is None else time.time() + timeout
    try:
        while left:
            for n in list(left):
                st = _ended(db, n)
                if not st:
                    continue
                if st == 'done':
                    readout(n, echo)
                    while (info(db, n) or {}).get('readout') == 'running':      # another process runs it
                        time.sleep(poll)
                out[n] = st; left.remove(n)
                db.execute('DELETE FROM waiter WHERE who=? AND campaign=?', (me, n))
                print(status_line(info(db, n)), flush=True)
                if any_:
                    return out
            if left and t_end is not None and time.time() >= t_end:
                break
            if left:
                time.sleep(poll)
    finally:
        db.execute('DELETE FROM waiter WHERE who=?', (me,))
    return out


def cancel(name, kill=False, drop=False):
    """stop dispatching a campaign -> pending units held (drop: deleted).  kill: also end its running units"""
    db = connect()
    db.execute('BEGIN IMMEDIATE')
    db.execute("UPDATE campaign SET status='cancelled', consec=0 WHERE name=? AND status IN ('active', 'paused')", (name,))
    if drop:
        n = db.execute("DELETE FROM unit WHERE campaign=? AND state IN ('pending', 'held')", (name,)).rowcount
    else:
        n = db.execute("UPDATE unit SET state='held' WHERE campaign=? AND state='pending'", (name,)).rowcount
    db.execute('COMMIT')
    if kill:
        for pid, in db.execute("SELECT pid FROM unit WHERE campaign=? AND state='running'", (name,)).fetchall():
            try:
                os.killpg(pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
    return n


def resume(name):
    """active again; held units queue again -> how many were held (None: nothing to resume)"""
    db = connect()
    db.execute('BEGIN IMMEDIATE')
    r = db.execute("SELECT repeat IS NOT NULL, (SELECT COUNT(*) FROM unit WHERE campaign=name) FROM campaign WHERE name=?",
                   (name,)).fetchone()
    if r is None or not (r[0] or r[1]):              # a list campaign with no units would stay active forever
        db.execute('COMMIT'); return None
    n = db.execute("UPDATE unit SET state='pending' WHERE campaign=? AND state='held'", (name,)).rowcount
    db.execute("UPDATE campaign SET status='active', consec=0, next_t=0, note=NULL WHERE name=?", (name,))
    db.execute('COMMIT')
    ensure_dispatcher()
    return n


def cap(name, run=False, pending=False):
    """set a campaign's caps (False: leave as is, None: remove, int: set) -> (max_run, max_pending)"""
    db = connect()
    if not db.execute('SELECT 1 FROM campaign WHERE name=?', (name,)).fetchone():
        sys.exit(f'no campaign {name}')
    for col, v in (('max_run', run), ('max_pending', pending)):
        if v is not False:
            assert v is None or v >= 0, v
            db.execute(f'UPDATE campaign SET {col}=? WHERE name=?', (v, name))
    return db.execute('SELECT max_run, max_pending FROM campaign WHERE name=?', (name,)).fetchone()


def _dispatchers():
    """12-19: [(pid, handles SIGHUP)] of the dispatcher processes of this pool (DIR)"""
    out = []
    for d in os.listdir('/proc'):
        try:
            a = open(f'/proc/{d}/cmdline', 'rb').read().decode(errors='replace').split('\0')
            if '_dispatch' not in a or not any(x.endswith('tasks.py') for x in a):
                continue
            env = dict(x.split('=', 1) for x in open(f'/proc/{d}/environ', 'rb').read().decode(errors='replace').split('\0') if '=' in x)
            tool = next(x for x in a if x.endswith('tasks.py'))
            cwd = os.readlink(f'/proc/{d}/cwd')
            dflt = os.path.join(os.path.dirname(os.path.join(cwd, tool)), '..', 'runs', 'tasks')
            if os.path.realpath(env.get('PK_TASKS') or dflt) != os.path.realpath(DIR):
                continue
            st = dict(l.split(':', 1) for l in open(f'/proc/{d}/status') if ':' in l)
            out.append((int(d), bool((int(st['SigCgt'], 16) | int(st['SigBlk'], 16)) >> (signal.SIGHUP - 1) & 1)))
        except (OSError, ValueError, KeyError, StopIteration):
            continue
    return out


def restart(timeout=60.0):
    """12-19: make the running dispatcher exec the current code (docstring "Restart, drain") -> exit status"""
    f = os.path.abspath(__file__)
    try:
        compile(open(f).read(), f, 'exec')
    except Exception as e:
        print(f'restart: {f} does not compile, nothing done: {e!r}'); return 1
    db, ds = connect(), _dispatchers()
    if not ds:
        print('restart: no dispatcher running, nothing to restart (the next add, or `tasks.py up`, starts one with the '
              'current code)'); return 0
    old = [p for p, hup in ds if not hup]
    if old:
        print(f"restart: dispatcher pid {', '.join(map(str, old))} predates `restart` (no SIGHUP handler; a HUP would kill it); "
              f'switch over once by hand: kill {old[0]}; python3 pk/tasks.py up  (the new dispatcher adopts the running units)')
        return 1
    pid, t = ds[0][0], time.time()
    os.kill(pid, signal.SIGHUP)
    while time.time() < t + timeout:
        r = dict(db.execute("SELECT key, value FROM ctl WHERE key LIKE 'disp_%'"))
        if r.get('disp_t', 0) >= t and int(r.get('disp_pid', 0)) == pid:
            print(f"restart: dispatcher pid {pid} runs the current code (pk/tasks.py of "
                  f"{time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(os.path.getmtime(f)))}); "
                  f"{int(r.get('disp_kept', 0))} running units kept, {int(r.get('disp_adopted', 0))} adopted")
            return 0
        time.sleep(0.2)
    print(f'restart: sent SIGHUP to pid {pid}, but it did not start again within {timeout:g} s; see {DIR}/dispatcher.log')
    return 1


def drain(mode='status', wait=False, timeout=None, poll=1.0):
    """12-19: the drain switch (docstring "Restart, drain"); prints the state -> exit status (wait: 0 quiet, 2 timeout)"""
    db = connect()
    if mode in ('on', 'off'):
        db.execute("INSERT OR REPLACE INTO ctl VALUES ('drain', ?)", (int(mode == 'on'),))
        if mode == 'off':
            ensure_dispatcher()
    t_end = None if timeout is None else time.time() + timeout
    while True:
        run, nest, held = db.execute("SELECT (SELECT COUNT(*) FROM unit WHERE state='running'), (SELECT COUNT(*) FROM unit u "
                                     "JOIN campaign c ON c.name=u.campaign WHERE u.state='pending' AND nested IS NOT NULL "
                                     "AND c.status='active'), (SELECT COUNT(*) FROM unit u JOIN campaign c ON c.name=u.campaign "
                                     "WHERE u.state='pending' AND nested IS NULL AND c.status='active')").fetchone()
        quiet = not run and not nest
        if not wait or quiet or (t_end is not None and time.time() >= t_end):
            break
        time.sleep(poll)
    print(f"drain {'on' if draining(db) else 'off'}; running units {run}; nested units pending {nest}; "
          f"top-level units pending {held}" + ('; quiet' if quiet else ''), flush=True)
    return 0 if not wait or quiet else 2


def ls(show_done=5, prefix=None):
    db = connect()
    rows = db.execute("SELECT name, prio, status, note, units, fails, cpu, wall, max_wall, repeat IS NOT NULL, budget_h, max_run, max_pending, "
                      "(SELECT COUNT(*) FROM unit u WHERE u.campaign=c.name AND state='running'), "
                      "(SELECT ?-MIN(t0) FROM unit u WHERE u.campaign=c.name AND state='running'), "
                      "(SELECT COUNT(*) FROM unit u WHERE u.campaign=c.name AND state='pending'), "
                      "(SELECT COUNT(*) FROM unit u WHERE u.campaign=c.name AND state='held'), owner, ro_cmd IS NOT NULL FROM campaign c "
                      "ORDER BY status='done', status!='active', CASE WHEN status='active' THEN prio ELSE 0 END, t0 DESC",
                      (time.time(),)).fetchall()
    if prefix:
        rows = [r for r in rows if r[0].startswith(prefix)]
        show_done = len(rows)
    names = {v: k for k, v in PRIO.items()}         # (a prio outside PRIO, from a newer tasks.py: shown as its number)
    orph = {d['name']: d for d in orphans(db)}
    print(f'{"campaign":24s} {"prio":6s} {"status":9s} {"run":>4s} {"wait":>6s} {"units":>7s} {"fail":>5s} {"CPU-h":>8s} '
          f'{"mean s":>7s} {"max s":>6s}')
    ended = 0
    tot_n = tot_u = tot_f = 0; tot_cpu = 0.0
    for r in rows:
        ended += r[2] == 'done'
        if r[2] == 'done' and ended > show_done:
            continue
        tot_n += 1; tot_u += r[4]; tot_f += r[5]; tot_cpu += r[6]
        held, owner, ro = r[-3:]; r = r[:-3]
        mr, mp = r[11], r[12]; r = r[:11] + r[13:]          # caps; then the columns as before
        n = r[4] + r[5]
        budget = f' of {r[10]:g}' if r[10] else ''
        if mr is not None or mp is not None:
            budget += '  cap' + (f' run {mr}' if mr is not None else '') + (f' pending {mp}' if mp is not None else '')
        flag = f'  LONG UNIT {r[12]:.0f} s' if (r[12] or 0) > 600 else ''        # a unit running now (max s: all time)
        flag += f'  held {held}' if held else ''
        flag += f'  owner {owner[:8]}' if owner else ''
        if ro:
            d = orph.get(r[0]) or info(db, r[0], set())
            flag += f"  readout {d['readout']}"
        flag += '  ORPHAN' if r[0] in orph else ''
        print(f'{r[0]:24s} {names.get(r[1], str(r[1])):6s} {r[2]:9s} {r[11]:4d} {"repeat" if r[9] else r[13]:>6} {r[4]:7d} {r[5]:5d} '
              f'{r[6] / 3600:8.2f} {r[7] / max(n, 1):7.1f} {r[8]:6.0f}{budget}{flag}{"  " + r[3] if r[3] else ""}')
    if prefix:
        print(f'total ({prefix}*): {tot_n} campaigns, {tot_u} ok, {tot_f} fail, {tot_cpu / 3600:.3f} CPU-h')
    run = db.execute("SELECT COUNT(*) FROM unit WHERE state='running'").fetchone()[0]
    cap, outside = limit(db), max(0, runnable() - run)
    print(f'limit {cap}; running units {run}; outside load ~{outside}; idle ~{max(0, cap - run - outside)}' +
          ('; DRAINING: no new top-level units (tasks.py drain off)' if draining(db) else ''))


def _age(s):
    return '-' if s is None else f'{s:.0f}s' if s < 120 else f'{s / 60:.0f}m' if s < 7200 else f'{s / 3600:.1f}h'


def fair():
    """per active campaign: group, running units (own / group), time since its last unit start, oldest queued unit"""
    db = connect(); now = time.time()
    rows = db.execute("SELECT name, prio, grp, repeat IS NOT NULL, units + fails, COALESCE(last_start, "
                      "(SELECT MAX(t0) FROM unit WHERE campaign=c.name AND state='running')), "
                      "(SELECT COUNT(*) FROM unit WHERE campaign=c.name AND state='running'), "
                      "CASE WHEN grp IS NULL THEN NULL ELSE (SELECT COUNT(*) FROM unit r JOIN campaign g ON g.name=r.campaign "
                      "WHERE r.state='running' AND g.grp=c.grp) END, "
                      "(SELECT COUNT(*) FROM unit WHERE campaign=c.name AND state='pending'), "
                      "(SELECT MIN(tq) FROM unit WHERE campaign=c.name AND state='pending'), "
                      "(SELECT COUNT(*) FROM unit WHERE campaign=c.name AND state='pending' AND tq IS NULL) "
                      "FROM campaign c WHERE status='active' ORDER BY prio, COALESCE(grp, name), name").fetchall()
    names = {v: k for k, v in PRIO.items()}
    print(f'rule {fair_rule(db)}')
    print(f'{"campaign":24s} {"prio":6s} {"group":16s} {"run":>4s} {"g.run":>5s} {"units":>7s} {"last start":>10s} '
          f'{"queued":>7s} {"oldest wait":>11s}')
    for name, prio, grp, rep, n, ls_, run, grun, q, tq, old in rows:
        wait = 'repeat' if rep and not q else _age(now - tq) + ('+' if old else '') if tq is not None else '?' if q else '-'
        print(f'{name:24s} {names.get(prio, str(prio)):6s} {grp or "-":16s} {run:4d} {"-" if grun is None else grun:>5} '
              f'{n:7d} {_age(None if ls_ is None else now - ls_):>10s} {q:7d} {wait:>11s}')
    print("last start: time since the campaign's latest unit start ('-': none recorded); oldest wait: age of its oldest "
          "queued unit ('?': queued by an older tasks.py, '+': some are)")


# ------------------------------------------------------------------ calls from a running script

def default_campaign():
    """the running script's name (runs of one script may share a campaign: each drops only its own calls)"""
    main = getattr(sys.modules['__main__'], '__file__', None)
    return os.path.splitext(os.path.basename(main))[0] if main else 'calls'


class Executor:
    """submit / map like ProcessPoolExecutor, each call (or chunk of map calls) a unit of `campaign` (default: the
    script's name).  Every unit is a fresh process with the caller's environment: `initializer(*initargs)` runs in it
    before its calls, and `timeout` (s, per unit) kills an overdue unit even inside C code (its calls raise TimeoutError;
    not a campaign failure).  prio defaults to $PK_PRIO, else 'normal' (`PK_PRIO=low python3 script.py` backgrounds a
    whole script; `PK_PRIO=now` only for a run a person is waiting for, see the module docstring).  Leaving the block
    waits for the calls, as ProcessPoolExecutor does; leaving it by an exception (or shutdown(cancel_futures=True))
    drops this executor's calls that have not started."""
    def __init__(self, campaign=None, prio=None, initializer=None, initargs=(), timeout=None):
        prio = prio or os.environ.get('PK_PRIO', 'normal')       # PK_PRIO: a whole script's calls at one priority
        self.campaign, self.prio, self.calls = campaign or default_campaign(), prio, {}
        self.job = dict(init=(initializer, tuple(initargs)) if initializer else None, timeout=timeout)
        self.dir = os.path.join(DIR, self.campaign, f'calls{os.getpid()}'); os.makedirs(self.dir, exist_ok=True)
        self.lock, self.seq, self.stop = threading.Lock(), 0, False
        db = connect()                               # a new run is new code: a pause left by an earlier one does not bind it
        if db.execute("UPDATE campaign SET status='active', consec=0, note=NULL WHERE name=? AND status='paused'",
                      (self.campaign,)).rowcount:
            print(f'tasks: campaign {self.campaign} was paused by an earlier run; resumed', file=sys.stderr, flush=True)
        self.poller = threading.Thread(target=self._poll, daemon=True); self.poller.start()

    def _put(self, fn, units, one):
        """queue units, each a list of (args, kwargs) -> their Futures (one: a unit's result is its single call's)"""
        main = getattr(sys.modules['__main__'], '__file__', None)
        main = main if main and os.path.isfile(main) else None      # a script on stdin ('<stdin>') has no file to load
        paths = []
        for calls in units:
            with self.lock:
                self.seq += 1; p = os.path.join(self.dir, str(self.seq))
            with open(p + '.tmp', 'wb') as o:
                pickle.dump((os.path.abspath(main) if main else None, dict(os.environ),
                             [os.path.abspath(x or os.getcwd()) for x in sys.path]), o)
                pickle.dump(dict(self.job, fn=fn, calls=calls, one=one), o)
            os.replace(p + '.tmp', p + '.call'); paths.append(p)
        add(self.campaign, [[sys.executable, os.path.abspath(__file__), '_call', p] for p in paths], self.prio)
        fs = [Future() for _ in paths]
        with self.lock:                              # after the units exist: a call without one reads as lost
            self.calls.update(zip(paths, fs))
        return fs

    def submit(self, fn, /, *args, **kwargs):
        return self._put(fn, [[(args, kwargs)]], True)[0]

    def map(self, fn, *its, timeout=None, chunksize=1):
        """ordered results; chunksize calls per unit (batch calls much shorter than a unit's 10-60 s)"""
        calls = [(a, {}) for a in zip(*its)]
        fs = self._put(fn, [calls[i:i + chunksize] for i in range(0, len(calls), chunksize)], False)
        return (r for f in fs for r in f.result(timeout))

    def _poll(self):
        global UNIT_CPU
        db, miss = connect(), {}                     # miss: call -> when its unit was first seen gone without a result
        while not self.stop:
            with self.lock:
                calls = list(self.calls.items())
            if calls:                                # units of this executor still queued or running
                live = {json.loads(c)[-1] for c, in db.execute("SELECT cmd FROM unit WHERE campaign=? AND state!='held' AND cmd LIKE ?",
                                                               (self.campaign, f'%{self.dir}/%'))}
                paused = db.execute("SELECT note FROM campaign WHERE name=? AND status='paused'", (self.campaign,)).fetchone()
            for p, f in calls:
                if os.path.exists(p + '.done'):
                    ok, v, cpu = pickle.load(open(p + '.done', 'rb'))
                    UNIT_CPU += cpu
                elif paused:                         # nothing more will run: fail now, so the script stops and says why
                    ok, v = False, RuntimeError(f'campaign {self.campaign} paused: {paused[0]}')
                elif p not in live and time.time() - miss.setdefault(p, time.time()) > 5:   # its unit ended without a result
                    ok, v = False, RuntimeError(f'unit of {p} ended without a result')        # (killed, cancelled); 12-19: after a
                else:                                                                         # 5 s grace (a .done written as the row closed)
                    if p in live:
                        miss.pop(p, None)
                    continue
                miss.pop(p, None)
                if not f.cancelled():
                    f.set_result(v) if ok else f.set_exception(v)
                with self.lock:
                    del self.calls[p]
            time.sleep(0.2)

    def __enter__(self):
        return self

    def __exit__(self, exc_type, *exc):
        self.shutdown(cancel_futures=exc_type is not None)

    def shutdown(self, wait=True, cancel_futures=False):
        if self.stop:
            return
        if wait and not cancel_futures:
            while self.calls:
                time.sleep(0.2)
        db = connect()
        db.execute('BEGIN IMMEDIATE')
        db.execute("DELETE FROM unit WHERE campaign=? AND state IN ('pending', 'held') AND cmd LIKE ?", (self.campaign, f'%{self.dir}/%'))
        db.execute("UPDATE campaign SET status='done' WHERE name=? AND status='active' AND repeat IS NULL "
                   "AND NOT EXISTS (SELECT 1 FROM unit WHERE campaign=name)", (self.campaign,))
        db.execute('COMMIT')
        self.stop = True; self.poller.join()
        shutil.rmtree(self.dir, ignore_errors=True)


def _calls(job):
    try:
        if job.get('init'):
            job['init'][0](*job['init'][1])
        v = [job['fn'](*a, **k) for a, k in job['calls']]
        return True, v[0] if job['one'] else v
    except Exception as e:
        traceback.print_exc(); return False, e


UNIT_CPU = 0.0       # CPU s of this process's finished Executor units (pk/cpubudget and pk/manifest add it)
LEGACY = False       # a call written by an Executor from before 11-02: its result is (ok, value), no CPU


def _done(p, r):
    u, c = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    r = r if LEGACY else (*r, u.ru_utime + u.ru_stime + c.ru_utime + c.ru_stime)
    try:
        b = pickle.dumps(r)
    except Exception as e:                           # an unpicklable result or exception
        b = pickle.dumps((False, RuntimeError(f'{r[1]!r} (unpicklable: {e})'), *r[2:]))
    with open(p + '.tmp', 'wb') as o:
        o.write(b)
    os.replace(p + '.tmp', p + '.done')
    return 0 if r[0] else 1


def _call(p):
    """run one Executor unit -> exit status"""
    with open(p + '.call', 'rb') as f:
        head = pickle.load(f)                        # (path, env, sys.path); (path, env) before 12-06; a path before 11-02
        main, env, path = (*head, None, None)[:3] if isinstance(head, tuple) else (head, None, None)
        for k, v in (env or {}).items():             # the caller's environment, as a ProcessPoolExecutor worker has it
            if k not in THREAD_VARS and k not in ('PK_JOB_NAME', 'PK_POOL_UNIT'):
                os.environ[k] = v
        if path:                                     # the caller's import path, in its order (as multiprocessing's spawn does):
            sys.path[:] = path + [x for x in sys.path if x not in path]    # its script and the unit's pickle import what it could
        if main:                                     # functions of the calling script (as multiprocessing's spawn does)
            sys.path.insert(0, os.path.dirname(os.path.realpath(main)))
            spec = importlib.util.spec_from_file_location('__mp_main__', main)
            m = importlib.util.module_from_spec(spec); sys.modules['__mp_main__'] = sys.modules['__main__'] = m
            spec.loader.exec_module(m)
        try:
            job = pickle.load(f)
        except Exception as e:
            traceback.print_exc(); return _done(p, (False, e))
    if isinstance(job, tuple):                       # (fn, args): written by an Executor from before 11-02
        global LEGACY
        job, LEGACY = dict(fn=job[0], calls=[(job[1], {})], one=True), True
    t = job.get('timeout')
    if not t:
        return _done(p, _calls(job))
    pid = os.fork()                                  # the calls run in a child, so that a hang in C code can be killed
    if pid == 0:
        c = 1
        try:
            os.setpgid(0, 0); c = _done(p, _calls(job)); sys.stdout.flush(); sys.stderr.flush()
        finally:
            os._exit(c)
    try:
        os.setpgid(pid, pid)                         # (also here: the kill below may come before the child's own call)
    except OSError:
        pass
    end = time.time() + t
    while time.time() < end:
        q, st = os.waitpid(pid, os.WNOHANG)
        if q:
            return os.waitstatus_to_exitcode(st) if os.path.exists(p + '.done') else \
                _done(p, (False, RuntimeError(f'call died (exit {os.waitstatus_to_exitcode(st)})')))
        time.sleep(0.05)
    os.killpg(pid, signal.SIGKILL); os.waitpid(pid, 0)
    print(f'tasks: unit killed after {t:g} s', flush=True)
    _done(p, (False, TimeoutError(f'unit killed after {t:g} s')))
    return 0


def main():
    raw = sys.argv[1:]
    cut = raw.index('--') if '--' in raw else len(raw)
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest='cmd', required=True)
    for c in ('add', 'run'):
        p = sp.add_parser(c); p.add_argument('name'); p.add_argument('--prio', default='normal', choices=PRIO)
        p.add_argument('--cwd'); p.add_argument('--file'); p.add_argument('--group')
        p.add_argument('--once', action='store_true', help='skip lines the campaign already has (pending, running, held, ok)')
        p.add_argument('--then', help='readout command, run once per drain (cwd: the packer directory)')
        p.add_argument('--owner', help='default $PK_OWNER, else $CLAUDE_CODE_SESSION_ID')
    p = sp.add_parser('repeat'); p.add_argument('name'); p.add_argument('--budget', type=float); p.add_argument('--every', type=float)
    p.add_argument('--prio', default='low', choices=PRIO); p.add_argument('--cwd'); p.add_argument('--group')
    p.add_argument('--then'); p.add_argument('--owner')
    p = sp.add_parser('ls'); p.add_argument('--prefix'); p.add_argument('--all', action='store_true')
    p = sp.add_parser('fair'); p.add_argument('--rule', choices=RULES)
    p = sp.add_parser('wait'); p.add_argument('name', nargs='+'); p.add_argument('--any', action='store_true')
    p.add_argument('--timeout', type=float); p.add_argument('--status', action='store_true')
    p = sp.add_parser('cancel'); p.add_argument('name'); p.add_argument('--kill', action='store_true')
    p.add_argument('--drop', action='store_true', help='discard pending and held units (default: hold them)')
    sp.add_parser('_readout').add_argument('name')
    p = sp.add_parser('resume'); p.add_argument('name')
    p = sp.add_parser('limit'); p.add_argument('n', nargs='?', type=int)
    capv = lambda x: None if x == 'none' else int(x)
    p = sp.add_parser('cap'); p.add_argument('name'); p.add_argument('--run', type=capv, default=False)
    p.add_argument('--pending', type=capv, default=False)
    sp.add_parser('_dispatch'); sp.add_parser('up')
    sp.add_parser('restart', help='the running dispatcher execs the current code; running units are kept').add_argument(
        '--timeout', type=float, default=60.0)
    p = sp.add_parser('drain', help='on: no new top-level units start (repeat and `now` campaigns included); units queued '
                      'from inside a running unit still start')
    p.add_argument('mode', nargs='?', default='status', choices=('on', 'off', 'status'))
    p.add_argument('--wait', action='store_true', help='return 0 once nothing runs (2 on --timeout)'); p.add_argument('--timeout', type=float)
    p = sp.add_parser('_call'); p.add_argument('path')
    a = ap.parse_args(raw[:cut])
    argv = raw[cut + 1:]
    hint = lambda n: print(f'wait: python3 pk/tasks.py wait {n}   (start it as a background command: it returns when the '
                           f'campaign drains)\nunits keep running if you exit or hand back; hand-back line: '
                           f'python3 pk/tasks.py wait {n} --status', flush=True)
    if a.cmd in ('add', 'run'):
        if a.file:
            lines = (sys.stdin if a.file == '-' else open(a.file)).read().splitlines()
            cmds = [shlex.split(l) for l in lines if l.strip()]
        else:
            cmds = [argv] if argv else sys.exit(f'usage: tasks.py {a.cmd} CAMPAIGN -- CMD ARGS...')
        st = {}
        add(a.name, cmds, a.prio, a.cwd, a.group, a.once, a.then, a.owner, st, track=a.cmd == 'run')
        print(f"{a.name}: {st['queued']} units queued" + (f", {st['skipped']} already known (--once)" if a.once else '') +
              (f", {st['restored']} held units queued again" if st['restored'] else ''), flush=True)
        if a.cmd == 'add':
            hint(a.name)
        else:
            if not connect().execute('SELECT 1 FROM campaign WHERE name=?', (a.name,)).fetchone():
                sys.exit(f'no campaign {a.name}')
            st = wait_many([a.name], echo=True)[a.name]
            sys.exit(st != 'done')
    elif a.cmd == 'repeat':
        if not argv or not (a.budget or a.every):
            sys.exit('usage: tasks.py repeat CAMPAIGN --budget CPU_H | --every SECONDS -- CMD ARGS...')
        repeat(a.name, argv, a.budget, a.prio, a.cwd, a.every, a.group, a.then, a.owner)
        print(f'{a.name}: repeat queued' + (f' (budget {a.budget:g} CPU-h)' if a.budget else f' (every {a.every:g} s)'))
        if a.budget:
            hint(a.name)
    elif a.cmd == 'ls':
        ls(show_done=10**9 if a.all else 5, prefix=a.prefix)
    elif a.cmd == 'fair':
        if a.rule:
            connect().execute("INSERT OR REPLACE INTO ctl VALUES ('fair', ?)", (RULES.index(a.rule),))
        fair()
    elif a.cmd == 'wait':
        if a.status:
            db = connect(); w = _waiting(db)
            for n in a.name:
                due = _ro_stale(db, n)
                if due:
                    _readout_detached(n)
                d = info(db, n, w)
                if d and due:
                    d.update(readout='starting now', orphan=False)
                print(status_line(d) if d else f'{n}: no such campaign')
            sys.exit(0)
        out = wait_many(a.name, a.any, a.timeout, echo=False)
        if len(out) < (1 if a.any else len(a.name)):
            db = connect()
            for n in a.name:
                if n not in out:
                    print(status_line(info(db, n)))
            print(f'timeout after {a.timeout:g} s', flush=True); sys.exit(2)
        sys.exit('paused' in out.values())
    elif a.cmd == 'cancel':
        n = cancel(a.name, a.kill, a.drop)
        print(f'{a.name}: cancelled; {n} pending units ' + ('dropped' if a.drop else f'held (restore: tasks.py resume {a.name})') +
              ('; running units killed' if a.kill else '; running units finish'))
    elif a.cmd == 'resume':
        n = resume(a.name)
        print(f'{a.name}: nothing to resume (no units, not a repeat)' if n is None else
              f'{a.name}: active' + (f'; {n} held units queued again' if n else ''))
    elif a.cmd == '_readout':
        readout(a.name, echo=False)
    elif a.cmd == '_call':
        sys.exit(_call(a.path))
    elif a.cmd == 'up':                          # after a reboot: resume what is active
        connect(); ensure_dispatcher()
    elif a.cmd == 'restart':
        sys.exit(restart(a.timeout))
    elif a.cmd == 'drain':
        sys.exit(drain(a.mode, a.wait, a.timeout))
    elif a.cmd == 'cap':
        mr, mp = cap(a.name, a.run, a.pending)
        print(f"{a.name}: run {'unlimited' if mr is None else mr}, pending {'unlimited' if mp is None else mp}")
    elif a.cmd == 'limit':
        db = connect()
        if a.n is not None:
            db.execute("INSERT OR REPLACE INTO ctl VALUES ('limit', ?)", (a.n,))
        print(limit(db))
    else:
        dispatch()


if __name__ == '__main__':
    main()
