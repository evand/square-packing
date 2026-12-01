#!/usr/bin/env python3
"""pk/tasks.py with real processes in a temporary pool: priority order, sharing, idle exits, failure pause, budgets;
run / wait / readout / held (11-30)."""
import json, os, sqlite3, subprocess, sys, tempfile, time

TOOL = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tasks.py')
ENV = dict(os.environ, PK_TASKS=tempfile.mkdtemp(prefix='pktasks_'), PK_TASKS_NO_OUTSIDE='1')


def t(*args, check=True):
    return subprocess.run([sys.executable, TOOL, *args], env=ENV, capture_output=True, text=True, check=check, timeout=120).stdout


def stamp(name):
    """a unit that records its start"""
    return ['bash', '-c', f'echo {name} $(date +%s.%N) >> {ENV["PK_TASKS"]}/order; sleep 0.3']


def order():
    return [l.split() for l in open(ENV['PK_TASKS'] + '/order')]


def square(x):
    return x * x


def boom(_):
    raise ValueError('boom')


def die(_):
    os._exit(9)


G = 0


def setg(v):
    global G
    G = v


def plusg(x):
    return x + G


def power(b, e=1):
    return b ** e


def hang(_):
    return sum(range(10 ** 12))                 # one C call: no Python signal handler runs before it returns


def slow(x):
    time.sleep(1.5); return x


OLD_SCHEMA = """
CREATE TABLE campaign(name TEXT PRIMARY KEY, prio INT, repeat TEXT, cwd TEXT, budget_h REAL, status TEXT,
  note TEXT, t0 REAL, next_t REAL DEFAULT 0, last_work REAL, units INT DEFAULT 0, fails INT DEFAULT 0,
  consec INT DEFAULT 0, cpu REAL DEFAULT 0, wall REAL DEFAULT 0, max_wall REAL DEFAULT 0, every REAL, max_run INT, max_pending INT);
CREATE TABLE unit(id INTEGER PRIMARY KEY, campaign TEXT, cmd TEXT, cwd TEXT, state TEXT, pid INT, t0 REAL);
CREATE INDEX unit_state ON unit(state, campaign);
CREATE TABLE ctl(key TEXT PRIMARY KEY, value REAL);
"""
OLD_PICK = ("SELECT name FROM campaign WHERE status='active' AND next_t<=? ORDER BY prio, "     # the dispatcher's query before 11-28
            "(SELECT COUNT(*) FROM unit WHERE campaign=name AND state='running'), units + fails, t0 LIMIT 1")


def fairness():
    """11-28 scheduler tie-breaks, simulated on a temporary database (no processes): the pick and claim code itself,
    a unit ends one tick after the next start (slots free one at a time)"""
    from importlib import import_module
    sys.path.insert(0, os.path.join(os.path.dirname(TOOL), '..'))
    os.environ.update(PK_TASKS=ENV['PK_TASKS'], PK_TASKS_NO_OUTSIDE='1')     # before the import: DIR is read once
    tasks = import_module('pk.tasks')
    keep = tasks.DIR
    assert keep == os.path.abspath(ENV['PK_TASKS']), keep                   # never the live pool

    def fresh(rule):
        tasks.DIR = tempfile.mkdtemp(prefix='pkfair_')
        db = tasks.connect()
        if rule:
            db.execute("INSERT OR REPLACE INTO ctl VALUES ('fair', ?)", (tasks.RULES.index(rule),))
        return db

    def camp(db, name, n, prio='normal', group=None, done=0, rep=False, t=None):
        tasks._campaign(db, name, prio, '/', json.dumps(['true']) if rep else None, group=group)
        db.execute('UPDATE campaign SET units=?, t0=COALESCE(?, t0) WHERE name=?', (done, t, name))
        db.executemany("INSERT INTO unit(campaign, cmd, cwd, state) VALUES (?,'[]','/','pending')", [(name,)] * n)

    def run(db, slots, ticks, arrive=None):
        """-> starts per campaign"""
        got, clock, live = {}, 1000.0, []
        for k in range(ticks):
            clock += 1
            if arrive:
                arrive(db, k, clock)
            while len(live) >= slots:                    # the oldest running unit ends
                uid, name = live.pop(0)
                db.execute('DELETE FROM unit WHERE id=?', (uid,))
                db.execute('UPDATE campaign SET units=units+1 WHERE name=?', (name,))
                if not db.execute("SELECT 1 FROM unit WHERE campaign=? UNION SELECT 1 FROM campaign WHERE name=? AND "
                                  "repeat IS NOT NULL", (name, name)).fetchone():
                    db.execute("UPDATE campaign SET status='done' WHERE name=?", (name,))
            while len(live) < slots:
                p = tasks._pick(db, clock)
                if not p:
                    break
                name, uid, rep, cwd = p
                if uid is None:
                    uid = db.execute("INSERT INTO unit(campaign, cmd, cwd, state) VALUES (?,?,?,'pending')", (name, rep, cwd)).lastrowid
                tasks._claim(db, name, uid, 0, clock); live.append((uid, name)); got[name] = got.get(name, 0) + 1
                clock += 0.01
        return got

    try:
        # (a) a long repeat campaign with many finished units against a stream of fresh two-unit campaigns (a producer
        # keeps three of them queued), 4 slots: the old rule ('finished') starves it, the new one ('recent') gives it
        # about its share, 1/4 of the starts
        def stream(db, k, clock):
            while db.execute("SELECT COUNT(*) FROM campaign WHERE status='active' AND name LIKE 'fresh%' AND "
                             "EXISTS (SELECT 1 FROM unit WHERE campaign=name AND state='pending')").fetchone()[0] < 3:
                camp(db, f'fresh{k}_{clock}', 2, t=clock); clock += 0.001
        long_ = {}
        for rule in ('finished', 'recent'):
            db = fresh(rule); camp(db, 'long', 0, done=500, rep=True, t=0)
            long_[rule] = run(db, 4, 300, stream).get('long', 0)
        assert long_['finished'] <= 2 and long_['recent'] >= 60, long_     # of 300 + 3
        db = fresh(None); assert tasks.fair_rule(db) == 'recent'             # the default

        # (b) group A = one campaign, group B = the same work split into 4 campaigns: equal shares (control: no groups, B 4/5)
        for grouped in (True, False):
            db = fresh(None); camp(db, 'a', 400, group='A' if grouped else None, t=1)
            for i in range(4):
                camp(db, f'b{i}', 100, group='B' if grouped else None, t=2 + i)
            got = run(db, 3, 300)
            a, b = got.get('a', 0), sum(v for k, v in got.items() if k.startswith('b'))
            if grouped:
                assert abs(a - b) <= 3, got
                assert max(got[f'b{i}'] for i in range(4)) - min(got[f'b{i}'] for i in range(4)) <= 1, got   # round robin inside B
            else:
                assert b > 3 * a, got
        db = fresh(None); camp(db, 'g', 1, group='G'); camp(db, 'g', 1)                     # an add without --group keeps it
        assert db.execute("SELECT grp FROM campaign WHERE name='g'").fetchone()[0] == 'G'
        camp(db, 'g', 1, group='none'); assert db.execute("SELECT grp FROM campaign WHERE name='g'").fetchone()[0] is None

        # (c) priority still dominates: a high campaign that started a moment ago, with many running units, goes first
        for rule in ('recent', 'finished'):
            db = fresh(rule); camp(db, 'hi', 50, prio='high', done=10 ** 6); camp(db, 'lo', 50, prio='normal')
            got = run(db, 4, 40)
            assert got == {'hi': 40 + 3}, got

        # (d) a database of the old schema, with a running unit: connect() adds the columns in place (rows kept, the
        # running unit's start becomes last_start), twice is harmless, and the old dispatcher's query still runs on it
        tasks.DIR = tempfile.mkdtemp(prefix='pkfair_')
        old = sqlite3.connect(os.path.join(tasks.DIR, 'tasks.sqlite')); old.executescript(OLD_SCHEMA)
        old.execute("INSERT INTO campaign(name, prio, status, t0, units) VALUES ('x', 1, 'active', 5, 7)")
        old.execute("INSERT INTO unit(campaign, cmd, cwd, state, t0) VALUES ('x', '[]', '/', 'running', 123.0)")
        old.execute("INSERT INTO unit(campaign, cmd, cwd, state) VALUES ('x', '[]', '/', 'pending')"); old.commit(); old.close()
        db = tasks.connect(); tasks.connect()
        cols = {r[1] for r in db.execute('PRAGMA table_info(campaign)')}
        assert {'grp', 'last_start'} <= cols and 'tq' in {r[1] for r in db.execute('PRAGMA table_info(unit)')}, cols
        assert db.execute("SELECT units, last_start, grp FROM campaign WHERE name='x'").fetchone() == (7, 123.0, None)
        assert tasks._pick(db, 10 ** 10)[:2] == ('x', 2)
        assert db.execute(OLD_PICK, (10 ** 10,)).fetchone() == ('x',)
        db.execute("INSERT INTO unit(campaign, cmd, cwd, state) VALUES ('x', '[]', '/', 'pending')")    # an old add: no tq
        assert db.execute("SELECT COUNT(*) FROM unit WHERE tq IS NULL").fetchone()[0] == 3
    finally:
        tasks.DIR = keep
    print('tasks fairness: ok', long_)


def main():
    fairness()
    t('limit', '0')                            # nothing starts until all three wait
    for c, prio in (('lo', 'low'), ('no', 'normal'), ('hi', 'high')):
        t('add', c, '--prio', prio, '--', *stamp(c))
    t('limit', '1')
    for c in ('lo', 'no', 'hi'):
        assert t('wait', c).split(' |')[0].endswith('done'), c
    got = [o[0] for o in order()]
    assert got == ['hi', 'no', 'lo'], got

    # equal priority: two campaigns alternate instead of one running first
    open(ENV['PK_TASKS'] + '/order', 'w').close()
    t('limit', '0')
    for c in ('a', 'b'):
        for _ in range(4):
            t('add', c, '--', *stamp(c))
    t('limit', '2')
    t('wait', 'a'); t('wait', 'b')
    got = [o[0] for o in order()]
    assert sorted(got[:4]) == ['a', 'a', 'b', 'b'], got

    # failures in a row pause a campaign and keep the output
    t('limit', '1')
    for _ in range(8):
        t('add', 'bad', '--', 'bash', '-c', 'echo oops; exit 3')
    r = subprocess.run([sys.executable, TOOL, 'wait', 'bad'], env=ENV, capture_output=True, text=True, timeout=120)
    assert r.returncode == 1, r.stdout
    assert 'oops' in open(os.path.join(ENV['PK_TASKS'], 'bad', sorted(f for f in os.listdir(os.path.join(ENV['PK_TASKS'], 'bad'))
                                                                     if f.startswith('u'))[0])).read()
    assert 'paused' in t('ls')
    t('add', 'bad', '--', 'true'); assert 'paused' in [l for l in t('ls').splitlines() if l.startswith('bad')][0]    # stays paused
    t('cancel', 'bad')

    # a command that cannot start is a failed unit, not a dead dispatcher
    t('add', 'nosuch', '--', '/no/such/binary')
    t('add', 'after', '--', 'true')
    assert t('wait', 'after').split(' |')[0].endswith('done')

    # repeat runs until its budget (near zero: the first finished unit ends it)
    t('repeat', 'rep', '--budget', '0.0000001', '--', 'bash', '-c', 'for i in $(seq 200000); do :; done')
    assert t('wait', 'rep').split(' |')[0].endswith('done')
    assert 'budget spent' in t('ls')

    # an idle exit backs off (one unit in about 15 s, not a spin) and costs no failure
    t('repeat', 'idle', '--budget', '1', '--', 'bash', '-c', 'exit 75')
    time.sleep(3)
    db = sqlite3.connect(ENV['PK_TASKS'] + '/tasks.sqlite')
    fails, units, next_t = db.execute("SELECT fails, units, next_t FROM campaign WHERE name='idle'").fetchone()
    assert (fails, units) == (0, 0) and next_t > time.time(), (fails, units, next_t)
    t('cancel', 'idle')

    # --every runs one unit at a time: a unit that outlives the interval does not get a sibling (11 hung ticks held 11 slots, 11-02)
    t('limit', '4')
    t('repeat', 'tick', '--every', '1', '--prio', 'high', '--', 'bash', '-c', 'sleep 4')
    time.sleep(3.5)
    assert db.execute("SELECT COUNT(*) FROM unit WHERE campaign='tick' AND state='running'").fetchone()[0] == 1
    t('cancel', 'tick')

    # many units ending at once: every slot comes back (a Popen dropped too early reaped children behind wait4)
    t('limit', '16')
    subprocess.run([sys.executable, TOOL, 'add', 'burst', '--file', '-'], env=ENV, input='true\n' * 400, text=True, check=True, capture_output=True)
    assert t('wait', 'burst').split(' |')[0].endswith('done')
    assert db.execute("SELECT units FROM campaign WHERE name='burst'").fetchone()[0] == 400

    # Executor: a function of the calling script, a raised exception, a unit that dies
    from importlib import import_module
    sys.path.insert(0, os.path.join(os.path.dirname(TOOL), '..'))
    os.environ.update(PK_TASKS=ENV['PK_TASKS'], PK_TASKS_NO_OUTSIDE='1')
    tasks = import_module('pk.tasks')
    with tasks.Executor('calls') as ex:
        assert list(ex.map(square, [2, 3, 4])) == [4, 9, 16]
        try:
            ex.submit(boom, 1).result(60); raise SystemExit('no exception')
        except ValueError as e:
            assert 'boom' in str(e)
        try:
            ex.submit(die, 1).result(60); raise SystemExit('no exception')
        except RuntimeError as e:
            assert 'without a result' in str(e)

    # 11-02 (private pools removed): kwargs, chunked map, initializer per unit, a timeout that kills a hang in C code,
    # two executors sharing a campaign, leaving the block waits, a call pickle from an older Executor
    with tasks.Executor('calls2', initializer=setg, initargs=(7,), timeout=3) as ex:
        assert ex.submit(power, 2, e=3).result(60) == 8
        os.environ['PK_T_ENV'] = 'yes'; assert ex.submit(os.getenv, 'PK_T_ENV').result(60) == 'yes'
        assert list(ex.map(plusg, range(10), chunksize=4)) == [x + 7 for x in range(10)]
        time.sleep(1); assert db.execute("SELECT units FROM campaign WHERE name='calls2'").fetchone()[0] == 5   # 2 + 3 chunks
        t1 = time.time()
        try:
            ex.submit(hang, 1).result(60); raise SystemExit('no exception')
        except TimeoutError as e:
            assert 'killed' in str(e) and time.time() - t1 < 15, (e, time.time() - t1)
        time.sleep(0.5)
        assert db.execute("SELECT fails FROM campaign WHERE name='calls2'").fetchone()[0] == 0    # a timeout is no failure
        late = ex.submit(slow, 5)
        other = tasks.Executor('calls2'); other.dir += 'b'; os.makedirs(other.dir)
        f2 = other.submit(slow, 6); other.shutdown(cancel_futures=True)
    assert late.done() and late.result() == 5
    assert tasks.UNIT_CPU > 2, tasks.UNIT_CPU                # the hang's CPU and the others'
    import pickle
    p = os.path.join(ENV['PK_TASKS'], 'legacy'); os.makedirs(p, exist_ok=True); p += '/1'
    with open(p + '.call', 'wb') as o:
        pickle.dump(os.path.abspath(__file__), o); pickle.dump((square, (9,)), o)
    subprocess.run([sys.executable, TOOL, '_call', p], env=ENV, check=True)
    assert pickle.load(open(p + '.done', 'rb')) == (True, 81)

    # a unit that keeps dying pauses the campaign: waiting calls fail instead of hanging; a new run clears it; cancel clears it too
    ex = tasks.Executor('crash')
    fs = [ex.submit(die, 1) for _ in range(12)]
    msgs = []
    for f in fs:
        try:
            f.result(60); raise SystemExit('no exception')
        except RuntimeError as e:
            msgs.append(str(e))
    assert any('paused' in m for m in msgs), msgs
    ex.stop = True; ex.poller.join()
    assert db.execute("SELECT status FROM campaign WHERE name='crash'").fetchone()[0] == 'paused'
    with tasks.Executor('crash') as ex:
        assert ex.submit(square, 5).result(60) == 25
    t('add', 'crash2', '--', 'false')
    for _ in range(6): t('add', 'crash2', '--', 'false')
    assert t('wait', 'crash2', check=False).split(' |')[0].endswith('paused')
    t('cancel', 'crash2'); assert db.execute("SELECT status, consec FROM campaign WHERE name='crash2'").fetchone() == ('cancelled', 0)

    # drain: limit 0 starts nothing
    t('limit', '0'); t('add', 'held', '--', 'true'); time.sleep(1.5)
    assert ' 1 ' in [l for l in t('ls').splitlines() if l.startswith('held')][0]
    t('limit', '2'); assert t('wait', 'held').split(' |')[0].endswith('done')

    # 11-15 prio now: starts with the pool at its limit (over it); ordinary units wait until the load is back under;
    # limit 0 holds it; rows at prio 0-2 keep their order and names
    def running(c):
        return db.execute("SELECT COUNT(*) FROM unit WHERE campaign=? AND state='running'", (c,)).fetchone()[0]
    t('limit', '2')
    for _ in range(2):
        t('add', 'full', '--', 'sleep', '8')
    time.sleep(1); assert running('full') == 2
    t('add', 'queued', '--prio', 'high', '--', 'true')
    t('add', 'urgent', '--prio', 'now', '--', 'sleep', '2')
    time.sleep(1)
    assert running('urgent') == 1 and running('full') == 2, (running('urgent'), running('full'))   # 3 running, limit 2
    assert db.execute("SELECT COUNT(*) FROM unit WHERE campaign='queued' AND state='pending'").fetchone()[0] == 1
    assert [l for l in t('ls').splitlines() if l.startswith('urgent')][0].split()[1] == 'now'
    assert t('wait', 'urgent').split(' |')[0].endswith('done')
    time.sleep(0.5)                            # urgent ended, full still runs: 2 = limit, so queued still waits
    assert db.execute("SELECT COUNT(*) FROM unit WHERE campaign='queued' AND state='pending'").fetchone()[0] == 1
    assert t('wait', 'queued').split(' |')[0].endswith('done') and t('wait', 'full').split(' |')[0].endswith('done')
    # at most `limit` now units over the limit; the rest wait for those (or for room under the limit)
    for _ in range(5):
        t('add', 'urgent2', '--prio', 'now', '--', 'sleep', '2')
    time.sleep(1); assert running('urgent2') == 2, running('urgent2')
    assert t('wait', 'urgent2').split(' |')[0].endswith('done')
    # a now repeat campaign takes one extra slot, more only within the limit
    t('limit', '1'); t('add', 'full', '--', 'sleep', '4'); time.sleep(0.5)
    t('repeat', 'urgrep', '--budget', '1', '--prio', 'now', '--', 'sleep', '3'); time.sleep(1.5)
    assert running('urgrep') == 1, running('urgrep')
    t('cancel', 'urgrep', '--kill'); t('wait', 'full')
    t('limit', '0'); t('add', 'urgent3', '--prio', 'now', '--', 'true'); time.sleep(1.5)
    assert running('urgent3') == 0 and ' 1 ' in [l for l in t('ls').splitlines() if l.startswith('urgent3')][0]
    t('limit', '2'); assert t('wait', 'urgent3').split(' |')[0].endswith('done')
    # PK_PRIO=now reaches an Executor's units
    os.environ['PK_PRIO'] = 'now'
    with tasks.Executor('calls_now') as ex:
        assert ex.submit(square, 3).result(60) == 9
    del os.environ['PK_PRIO']
    assert db.execute("SELECT prio FROM campaign WHERE name='calls_now'").fetchone()[0] == -1
    # old rows: prio 0-2 unchanged (the first test's campaigns), names in ls
    assert dict(db.execute("SELECT name, prio FROM campaign WHERE name IN ('hi', 'no', 'lo')")) == dict(hi=0, no=1, lo=2)
    ls_ = {l.split()[0]: l.split()[1] for l in t('ls').splitlines()[1:-1]}
    assert (ls_['idle'], ls_['bad'], ls_['tick'], ls_['urgent']) == ('low', 'normal', 'high', 'now'), ls_
    # 11-17 campaign caps: --run N holds that campaign at N running units and gives the other slots to the next campaign;
    # --pending M keeps the newest M pending units at add; both survive a later add, show in ls, and 'none' removes them
    t('limit', '0')
    for i in range(6):
        t('add', 'capped', '--', 'bash', '-c', f'echo {i} >> {ENV["PK_TASKS"]}/capped.out; sleep 2')
    t('add', 'other', '--prio', 'low', '--', 'sleep', '2')
    assert t('cap', 'capped', '--run', '2', '--pending', '4').strip() == 'capped: run 2, pending 4'
    t('add', 'capped', '--', 'bash', '-c', f'echo 6 >> {ENV["PK_TASKS"]}/capped.out; sleep 2')   # 7 pending -> the newest 4
    assert db.execute("SELECT COUNT(*) FROM unit WHERE campaign='capped' AND state='pending'").fetchone()[0] == 4
    assert 'dropped the 3 oldest pending units' in open(os.path.join(ENV['PK_TASKS'], 'capped', 'log')).read()
    assert 'cap run 2 pending 4' in [l for l in t('ls').splitlines() if l.startswith('capped')][0]
    t('limit', '4'); time.sleep(1)
    assert running('capped') == 2 and running('other') == 1, (running('capped'), running('other'))   # capped higher prio
    assert t('wait', 'capped').split(' |')[0].endswith('done')
    assert sorted(int(x) for x in open(ENV["PK_TASKS"] + "/capped.out").read().split()) == [3, 4, 5, 6]
    assert db.execute("SELECT max_run, max_pending FROM campaign WHERE name='capped'").fetchone() == (2, 4)
    assert t('cap', 'capped', '--run', 'none').strip() == 'capped: run unlimited, pending 4'
    t('wait', 'other')
    handback()
    print('tasks: ok')


def handback():
    """11-30: run --once requeues only what is not known, the readout runs once per drain (also when the waiter died),
    wait --any / --timeout / --status, cancel holds and resume restores, --drop discards, the orphan flag"""
    db = sqlite3.connect(ENV['PK_TASKS'] + '/tasks.sqlite')
    P = ENV['PK_TASKS']
    t('limit', '4')
    lines = os.path.join(P, 'lines.txt')
    with open(lines, 'w') as f:                  # 'a' twice (multiplicity), one failure
        f.write(f"bash -c 'echo a >> {P}/r.out'\nbash -c 'echo b >> {P}/r.out'\nbash -c 'echo a >> {P}/r.out'\nfalse\n")
    ro = f"bash -c 'echo X >> {P}/ro.count; echo readout-ran'"
    out = t('run', 'r', '--file', lines, '--then', ro, '--once', '--owner', 'me', check=False)
    assert 'readout-ran' in out and out.strip().splitlines()[-1].startswith('r: done | 3 ok, 1 failed'), out
    assert open(os.path.join(P, 'r', 'readout.txt')).read().splitlines()[1:] == ['readout-ran']
    out = t('run', 'r', '--file', lines, '--then', ro, '--once', check=False)          # requeue = the same line
    assert '1 units queued, 3 already known' in out, out
    assert sorted(open(P + '/r.out').read().split()) == ['a', 'a', 'b'] and len(open(P + '/ro.count').read().split()) == 2
    t('wait', 'r'); t('wait', 'r', '--status')   # drained, readout ran: nothing runs again
    assert len(open(P + '/ro.count').read().split()) == 2
    assert db.execute("SELECT owner FROM campaign WHERE name='r'").fetchone()[0] == 'me'

    # the blocking process dies: the next wait runs the readout; --status starts it detached
    p = subprocess.Popen([sys.executable, TOOL, 'run', 'k', '--then', ro, '--', 'sleep', '2'], env=ENV,
                         stdout=subprocess.DEVNULL)
    time.sleep(0.7); p.kill(); p.wait()
    assert 'ORPHAN' in [l for l in t('ls').splitlines() if l.startswith('k ')][0]
    assert 'readout' in t('wait', 'k').split(' | ')[-1] and len(open(P + '/ro.count').read().split()) == 3
    t('add', 's', '--then', ro, '--', 'true')
    while db.execute("SELECT status FROM campaign WHERE name='s'").fetchone()[0] != 'done':
        time.sleep(0.2)
    assert '(starting now)' in t('wait', 's', '--status')
    for _ in range(50):
        if '(ran, rc 0)' in t('wait', 's', '--status'):
            break
        time.sleep(0.2)
    else:
        raise AssertionError(t('wait', 's', '--status'))
    assert len(open(P + '/ro.count').read().split()) == 4

    # wait --any: returns with the first; --timeout: exit 2
    t('add', 'slow', '--', 'sleep', '4'); t('add', 'fast', '--', 'sleep', '1')
    t0 = time.time(); out = t('wait', 'slow', 'fast', '--any')
    assert out.startswith('fast: done') and time.time() - t0 < 3.5, out
    r = subprocess.run([sys.executable, TOOL, 'wait', 'slow', '--timeout', '0.5'], env=ENV, capture_output=True, text=True)
    assert r.returncode == 2 and 'timeout' in r.stdout, r.stdout
    t('wait', 'slow')

    # cancel holds (not dispatched, not lost), resume restores; --drop discards; a held Executor-free campaign
    t('limit', '0')
    for _ in range(3):
        t('add', 'h', '--', 'true')
    assert 'held' in t('cancel', 'h')
    assert db.execute("SELECT COUNT(*) FROM unit WHERE campaign='h' AND state='held'").fetchone()[0] == 3
    t('limit', '4'); time.sleep(1.5)
    assert db.execute("SELECT COUNT(*) FROM unit WHERE campaign='h'").fetchone()[0] == 3     # nothing ran
    assert t('wait', 'h').startswith('h: cancelled | 0 ok, 0 failed, 0 running, 0 pending, 3 held')
    assert '3 held units queued again' in t('resume', 'h')
    assert t('wait', 'h').startswith('h: done | 3 ok')
    t('limit', '0'); t('add', 'h', '--', 'true'); t('cancel', 'h')
    assert '1 held units queued again' in t('add', 'h', '--', 'true')                    # add restores held units
    assert db.execute("SELECT COUNT(*) FROM unit WHERE campaign='h' AND state='pending'").fetchone()[0] == 2
    assert 'dropped' in t('cancel', 'h', '--drop')
    assert db.execute("SELECT COUNT(*) FROM unit WHERE campaign='h'").fetchone()[0] == 0
    t('limit', '4')
    print('tasks handback: ok')


if __name__ == '__main__':
    main()
