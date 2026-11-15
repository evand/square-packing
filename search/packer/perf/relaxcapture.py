"""Passive capture of live fq calls (read-only: polls /proc, copies each call's input files).

python3 perf/relaxcapture.py SECONDS OUTDIR
Writes OUTDIR/<pid>.txt (the --in file, copied while the call runs), any other file arguments as <pid>.<flag>,
and OUTDIR/index.json: cmd, n, parent chain cmdlines (to classify the caller), CPU seen at the last poll.
Never touches the live workers: it only reads /proc and the temp files they already wrote.
"""
import json, os, shutil, sys, time

dur = float(sys.argv[1]); out = sys.argv[2]
os.makedirs(out, exist_ok=True)
tk = os.sysconf('SC_CLK_TCK')
seen = {}
t0 = time.time()


def cmdline(p):
    return [c.decode(errors='replace') for c in open(f'/proc/{p}/cmdline', 'rb').read().split(b'\0') if c]


def ppid(p):
    st = open(f'/proc/{p}/stat').read()
    return int(st[st.rfind(')') + 2:].split()[1])


def chain(p, depth=6):
    res = []
    try:
        q = ppid(p)
        for _ in range(depth):
            if q <= 1:
                break
            res.append(' '.join(cmdline(q))[:600])
            q = ppid(q)
    except Exception:
        pass
    return res


FILE_FLAGS = ('--in', '--frozen', '--fix', '--mask', '--anchors', '--init')
last_dump = time.time()
while time.time() - t0 < dur:
    live = set()
    for p in os.listdir('/proc'):
        if not p.isdigit():
            continue
        try:
            raw = open(f'/proc/{p}/cmdline', 'rb').read()
            if b'release/fq\0' not in raw:
                continue
            st = open(f'/proc/{p}/stat').read()
            f = st[st.rfind(')') + 2:].split()
            cpu = (int(f[11]) + int(f[12])) / tk
            start = int(f[19])
        except Exception:
            continue
        key = f'{p}_{start}'
        live.add(key)
        if key not in seen:
            cmd = [c.decode() for c in raw.split(b'\0') if c]
            d = dict(cmd=cmd, first=time.time(), cpu=cpu, parents=chain(p), files={})
            try:
                for i, c in enumerate(cmd):
                    if c in FILE_FLAGS and i + 1 < len(cmd):
                        dst = f'{out}/{key}.{c.strip("-")}'
                        shutil.copy(cmd[i + 1], dst)
                        d['files'][c] = os.path.basename(dst)
                i = cmd.index('--in')
                d['n'] = int(open(cmd[i + 1]).readline().split()[0])
                d['copied'] = True
            except Exception as e:
                d['copied'] = False; d['err'] = repr(e)[:120]
            seen[key] = d
        seen[key]['cpu'] = cpu
        seen[key]['last'] = time.time()
    for k in seen:
        if k not in live:
            seen[k]['done'] = True
    if time.time() - last_dump > 60:
        json.dump(seen, open(f'{out}/index.json.tmp', 'w')); os.replace(f'{out}/index.json.tmp', f'{out}/index.json')
        last_dump = time.time()
    time.sleep(0.5)
json.dump(seen, open(f'{out}/index.json', 'w'))
