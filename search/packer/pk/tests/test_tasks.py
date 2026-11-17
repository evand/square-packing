#!/usr/bin/env python3
"""pk/tasks.py with real processes in a temporary pool: priority order, sharing, idle exits, failure pause, budgets."""
import os, sqlite3, subprocess, sys, tempfile, time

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


def main():
    t('limit', '0')                            # nothing starts until all three wait
    for c, prio in (('lo', 'low'), ('no', 'normal'), ('hi', 'high')):
        t('add', c, '--prio', prio, '--', *stamp(c))
    t('limit', '1')
    for c in ('lo', 'no', 'hi'):
        assert t('wait', c).strip().endswith('done'), c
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
    assert t('wait', 'after').strip().endswith('done')

    # repeat runs until its budget (near zero: the first finished unit ends it)
    t('repeat', 'rep', '--budget', '0.0000001', '--', 'bash', '-c', 'for i in $(seq 200000); do :; done')
    assert t('wait', 'rep').strip().endswith('done')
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
    assert t('wait', 'burst').strip().endswith('done')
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
    assert t('wait', 'crash2', check=False).strip().endswith('paused')
    t('cancel', 'crash2'); assert db.execute("SELECT status, consec FROM campaign WHERE name='crash2'").fetchone() == ('cancelled', 0)

    # drain: limit 0 starts nothing
    t('limit', '0'); t('add', 'held', '--', 'true'); time.sleep(1.5)
    assert ' 1 ' in [l for l in t('ls').splitlines() if l.startswith('held')][0]
    t('limit', '2'); assert t('wait', 'held').strip().endswith('done')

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
    assert t('wait', 'urgent').strip().endswith('done')
    time.sleep(0.5)                            # urgent ended, full still runs: 2 = limit, so queued still waits
    assert db.execute("SELECT COUNT(*) FROM unit WHERE campaign='queued' AND state='pending'").fetchone()[0] == 1
    assert t('wait', 'queued').strip().endswith('done') and t('wait', 'full').strip().endswith('done')
    # at most `limit` now units over the limit; the rest wait for those (or for room under the limit)
    for _ in range(5):
        t('add', 'urgent2', '--prio', 'now', '--', 'sleep', '2')
    time.sleep(1); assert running('urgent2') == 2, running('urgent2')
    assert t('wait', 'urgent2').strip().endswith('done')
    # a now repeat campaign takes one extra slot, more only within the limit
    t('limit', '1'); t('add', 'full', '--', 'sleep', '4'); time.sleep(0.5)
    t('repeat', 'urgrep', '--budget', '1', '--prio', 'now', '--', 'sleep', '3'); time.sleep(1.5)
    assert running('urgrep') == 1, running('urgrep')
    t('cancel', 'urgrep', '--kill'); t('wait', 'full')
    t('limit', '0'); t('add', 'urgent3', '--prio', 'now', '--', 'true'); time.sleep(1.5)
    assert running('urgent3') == 0 and ' 1 ' in [l for l in t('ls').splitlines() if l.startswith('urgent3')][0]
    t('limit', '2'); assert t('wait', 'urgent3').strip().endswith('done')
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
    assert t('wait', 'capped').strip().endswith('done')
    assert sorted(int(x) for x in open(ENV["PK_TASKS"] + "/capped.out").read().split()) == [3, 4, 5, 6]
    assert db.execute("SELECT max_run, max_pending FROM campaign WHERE name='capped'").fetchone() == (2, 4)
    assert t('cap', 'capped', '--run', 'none').strip() == 'capped: run unlimited, pending 4'
    t('wait', 'other')
    print('tasks: ok')


if __name__ == '__main__':
    main()
