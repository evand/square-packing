#!/usr/bin/env python3
"""pk/tasks.py restart in place, adoption after a killed dispatcher, the drain switch (12-19).  Hermetic: a temporary
pool (PK_TASKS) and unit log (PK_UNITLOG); every dispatcher it starts is stopped at the end."""
import os, shutil, signal, sqlite3, subprocess, sys, tempfile, textwrap, time

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.abspath(os.path.join(HERE, '..', 'tasks.py'))
TMP = tempfile.mkdtemp(prefix='pktasks_restart_')
ENV = dict(os.environ, PK_TASKS=os.path.join(TMP, 'pool'), PK_TASKS_NO_OUTSIDE='1', PK_UNITLOG=os.path.join(TMP, 'unitlog'))
for k in [k for k in ENV if k.startswith('CLAUDE') or k in ('PK_OWNER', 'PK_POOL_UNIT', 'PK_PRIO')]:
    del ENV[k]
os.environ.clear(); os.environ.update(ENV)          # before the import: DIR is read once
sys.path.insert(0, os.path.join(HERE, '..', '..'))
from pk import tasks                                 # noqa: E402

PY = sys.executable


def t(*args, check=True, timeout=120):
    r = subprocess.run([PY, TOOL, *args], env=ENV, capture_output=True, text=True, timeout=timeout)
    if check and r.returncode:
        raise AssertionError(f'{args}: rc {r.returncode}\n{r.stdout}\n{r.stderr}')
    return r


def db():
    return sqlite3.connect(os.path.join(ENV['PK_TASKS'], 'tasks.sqlite'), timeout=30)


def until(cond, timeout=30, what=''):
    end = time.time() + timeout
    while time.time() < end:
        if cond():
            return
        time.sleep(0.1)
    raise AssertionError(f'timeout: {what}')


def camp(name):
    return db().execute('SELECT status, units, fails, cpu, wall FROM campaign WHERE name=?', (name,)).fetchone()


def running(name=None):
    q = "SELECT COUNT(*) FROM unit WHERE state='running'" + (' AND campaign=?' if name else '')
    return db().execute(q, (name,) if name else ()).fetchone()[0]


def disp():
    ds = tasks._dispatchers()
    assert len(ds) <= 1, ds
    return ds[0][0] if ds else None


def unit(mark, busy=1.0, sleep=5.0):
    """a unit that burns `busy` s of CPU, sleeps, then writes a marker file"""
    return [PY, '-c', f'import time\nt = time.time()\nwhile time.time() - t < {busy}: pass\ntime.sleep({sleep})\n'
            f'open({os.path.join(TMP, mark)!r}, "w").close()']


SCRIPT = textwrap.dedent('''
    import sys, time
    sys.path.insert(0, {pk!r})
    from pk import tasks

    def slow(x):
        time.sleep({sec})
        return x * x

    if __name__ == '__main__':
        with tasks.Executor(sys.argv[1]) as ex:
            print('results', list(ex.map(slow, range(3))), flush=True)
    ''')


def executor_script(sec):
    p = os.path.join(TMP, f'exscript{sec}.py')
    with open(p, 'w') as o:
        o.write(SCRIPT.format(pk=os.path.abspath(os.path.join(HERE, '..', '..')), sec=sec))
    return p


def stop_dispatchers():
    for pid, _ in tasks._dispatchers():
        os.kill(pid, signal.SIGTERM)
    until(lambda: not tasks._dispatchers(), 10, 'dispatchers stopped')


def main():
    # 1. restart keeps units: same pid, rc 0 recorded, CPU and wall recorded
    for i in range(3):
        t('add', 'k1', '--', *unit(f'k1_{i}', busy=1.5, sleep=4.5))
    until(lambda: running('k1') == 3, 15, 'k1 running')
    pid = disp(); assert pid
    time.sleep(1.0)
    r = t('restart'); print(r.stdout.strip())
    assert f'dispatcher pid {pid} runs the current code' in r.stdout and '3 running units kept' in r.stdout, r.stdout
    assert disp() == pid
    until(lambda: camp('k1')[0] == 'done', 30, 'k1 done')
    st, ok, fails, cpu, wall = camp('k1')
    assert (ok, fails) == (3, 0), camp('k1')
    assert cpu >= 3 * 1.2 and wall >= 3 * 5.5, (cpu, wall)
    assert all(os.path.exists(os.path.join(TMP, f'k1_{i}')) for i in range(3))
    assert disp() == pid
    assert os.listdir(ENV['PK_UNITLOG']), 'pool rows go to the temporary unit log'
    print('ok 1: restart keeps units (pid unchanged, 3 ok, 0 failed, CPU %.1f s, wall %.1f s)' % (cpu, wall))

    # 2. an Executor across a restart: every future returns its value
    p = subprocess.Popen([PY, executor_script(6), 'ex2'], env=ENV, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    until(lambda: running('ex2') == 3, 15, 'ex2 running')
    time.sleep(1.0)
    r = t('restart'); assert 'running units kept' in r.stdout, r.stdout
    out, _ = p.communicate(timeout=60)
    assert p.returncode == 0 and 'results [0, 1, 4]' in out, out
    assert camp('ex2')[2] == 0, camp('ex2')
    print('ok 2: Executor across a restart:', out.strip().splitlines()[-1])

    # 3. adoption: SIGKILL the dispatcher, start a new one; live rows kept, a dead pid's row closed at once
    for i in range(2):
        t('add', 'k3', '--', *unit(f'k3_{i}', busy=0.5, sleep=5.0))
    p = subprocess.Popen([PY, executor_script(5), 'ex3'], env=ENV, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    until(lambda: running('k3') == 2 and running('ex3') == 3, 15, 'k3, ex3 running')
    dead = subprocess.Popen(['true']); dead.wait()
    c = db()
    c.execute("INSERT INTO campaign(name, prio, cwd, status, t0) VALUES ('k3dead', 1, ?, 'active', ?)", (TMP, time.time()))
    c.execute("INSERT INTO unit(campaign, cmd, cwd, state, pid, t0) VALUES ('k3dead', '[\"true\"]', ?, 'running', ?, ?)",
              (TMP, dead.pid, time.time())); c.commit()
    old = disp(); os.kill(old, signal.SIGKILL)
    until(lambda: disp() is None, 10, 'dispatcher killed')
    t('up')
    until(lambda: disp() not in (None, old), 10, 'new dispatcher')
    until(lambda: running('k3dead') == 0, 5, 'dead row closed')
    assert running('k3') == 2 and running('ex3') == 3, (running('k3'), running('ex3'))
    out, _ = p.communicate(timeout=60)
    assert p.returncode == 0 and 'results [0, 1, 4]' in out, out
    until(lambda: camp('k3')[0] == 'done', 20, 'k3 done')
    assert camp('k3')[2] == 0 and camp('ex3')[2] == 0 and camp('k3dead')[2] == 0, (camp('k3'), camp('ex3'), camp('k3dead'))
    assert camp('k3dead')[0] == 'done', camp('k3dead')
    assert all(os.path.exists(os.path.join(TMP, f'k3_{i}')) for i in range(2))
    log = open(os.path.join(ENV['PK_TASKS'], 'dispatcher.log')).read()
    assert '0 running units kept, 5 adopted, 1 rows of ended units closed' in log, log
    print('ok 3: adoption after SIGKILL: 5 units adopted, 1 dead row closed, Executor results', out.strip().splitlines()[-1],
          ', 0 failures')

    # 4. drain: top-level (also `now` and repeat) held, nested units of a running unit run, --wait, off releases
    child = [PY, TOOL, 'add', 'k4child', '--', 'touch', os.path.join(TMP, 'k4child')]
    parent = ['bash', '-c', f'sleep 1; {" ".join(child)} >/dev/null; for i in $(seq 100); do '
                            f'[ -e {TMP}/k4child ] && exit 0; sleep 0.2; done; exit 1']
    t('add', 'k4parent', '--', *parent)
    until(lambda: running('k4parent') == 1, 15, 'parent running')
    r = t('drain', 'on'); assert 'drain on' in r.stdout, r.stdout
    t('add', 'k4top', '--', 'touch', os.path.join(TMP, 'k4top'))
    t('add', 'k4now', '--prio', 'now', '--', 'touch', os.path.join(TMP, 'k4now'))
    t('repeat', 'k4rep', '--every', '1', '--', 'touch', os.path.join(TMP, 'k4rep'))
    assert 'DRAINING' in t('ls').stdout
    r = t('drain', 'on', '--wait', '--timeout', '30'); print(r.stdout.strip())
    assert r.returncode == 0 and 'quiet' in r.stdout, r.stdout
    assert camp('k4parent')[:3] == ('done', 1, 0) and camp('k4child')[:3] == ('done', 1, 0), (camp('k4parent'), camp('k4child'))
    assert db().execute("SELECT nested FROM unit WHERE campaign='k4top'").fetchone() == (None,)
    time.sleep(1.5)
    assert not any(os.path.exists(os.path.join(TMP, m)) for m in ('k4top', 'k4now', 'k4rep'))
    assert camp('k4top')[1] == 0 and camp('k4now')[1] == 0 and camp('k4rep')[1] == 0
    r = t('drain', 'status'); assert 'drain on' in r.stdout and 'top-level units pending 2' in r.stdout, r.stdout
    t('drain', 'off')
    until(lambda: all(os.path.exists(os.path.join(TMP, m)) for m in ('k4top', 'k4now', 'k4rep')), 15, 'released after drain off')
    t('cancel', 'k4rep')
    until(lambda: running('k4rep') == 0, 10, 'repeat stopped')
    print('ok 4: drain holds top-level / now / repeat units, runs the nested one, --wait returned quiet, off releases')

    # 5. restart with nothing running, and with no dispatcher
    r = t('restart'); print(r.stdout.strip())
    assert '0 running units kept, 0 adopted' in r.stdout, r.stdout
    stop_dispatchers()
    r = t('restart'); print(r.stdout.strip())
    assert r.returncode == 0 and 'no dispatcher running' in r.stdout, r.stdout
    assert disp() is None
    print('ok 5: restart idle and without a dispatcher')
    print('ok')


if __name__ == '__main__':
    try:
        main()
    finally:
        try:
            stop_dispatchers()
        finally:
            shutil.rmtree(TMP, ignore_errors=True)
