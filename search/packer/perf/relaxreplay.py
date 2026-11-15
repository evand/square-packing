#!/usr/bin/env python3
"""Relax-call replay corpus (perf pass 11-14): the correctness oracle for fq kernel changes.

  relaxreplay.py build  CAPDIR CORPUS            calls.jsonl + in/ from a perf/relaxcapture.py capture (production fq calls)
  relaxreplay.py sample CORPUS K [--seed S]      a stratified subset (n bucket x caller), written to CORPUS/sample-K.txt
  relaxreplay.py run    CORPUS OUT --arm NAME=BIN[:ENV=VAL,...] ... [--ids FILE] [--jobs 4] [--repeat R]
                        every call under every arm, arms in a random order back to back on the same worker (paired
                        A/B under the same load); per call and arm: CPU (child rusage), stats, sha256 of the output file;
                        outputs kept in OUT/<arm>/<id>.txt
  relaxreplay.py check  OUT --base A --arm B [--tol 1e-12] [--basin 1e-9]
                        bit-identical count, max |ds| and max |dcoord|, status changes, side-difference distribution,
                        paired CPU ratio (median and geometric mean of per-call ratios, with a bootstrap interval)
Timing-only JSON fields (sec, t_alm) are ignored in the comparison.  Absolute CPU under load is noisy: read the paired
ratio.  Status = (feasible min_gap >= 0 and min_wall >= 0, diverged, deadline).
"""
from __future__ import annotations
import argparse, collections, hashlib, json, math, os, random, resource, shutil, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor

TIMING = ('sec', 't_alm')                # + trace column 1 (polish elapsed s): see norm()


def caller(parents):
    s = ' '.join(parents)
    if 'pk.events work' in s:
        camp = s.split('--campaign', 1)[1].split()[0] if '--campaign' in s else '?'
        fam = ''.join(ch for ch in camp.split('-')[0] if not ch.isdigit())[:6] or camp
        return 'events:' + fam
    if 'runs/tasks/' in s:                                    # a tasks.Executor unit: kind from the task name
        name = s.split('runs/tasks/', 1)[1].split('/')[0].split()[0]
        parts = [q for q in name.split('-') if not q.isdigit() and not (q[:1] == 'r' and q[1:].isdigit())]
        if len(parts) > 1 and any(ch.isdigit() for ch in parts[0]):   # a tag like ab1: the kind is next
            parts = parts[1:]
        return 'exec:' + (parts[0] if parts else name)[:10]
    for p in parents:                                         # else the first parent script (+ its subcommand)
        t = p.split()
        sc = next((q for q in t if q.endswith('.py')), None)
        if sc:
            nxt = t[t.index(sc) + 1] if t.index(sc) + 1 < len(t) else ''
            return os.path.basename(sc)[:-3] + (':' + nxt if nxt and not nxt.startswith('-') else '')
    return 'other'


def build_cmd(a):
    idx = json.load(open(os.path.join(a.cap, 'index.json')))
    os.makedirs(os.path.join(a.corpus, 'in'), exist_ok=True)
    n_ok = 0
    with open(os.path.join(a.corpus, 'calls.jsonl'), 'w') as f:
        for key, v in sorted(idx.items(), key=lambda kv: kv[1]['first']):
            cmd = v['cmd']
            if not v.get('copied') or 'quench' not in cmd or '--round-r0' not in cmd:
                continue
            if any(fl in v.get('files', {}) for fl in ('--frozen', '--fix', '--mask', '--anchors', '--init')):
                continue                                      # (none seen: fq takes --freeze as an index spec)
            i = cmd.index('--out')
            args = cmd[i + 2:]
            src = os.path.join(a.cap, v['files']['--in'])
            shutil.copy(src, os.path.join(a.corpus, 'in', f'{key}.txt'))
            f.write(json.dumps(dict(id=key, n=v['n'], args=args, caller=caller(v.get('parents', [])),
                                    live_cpu=v.get('cpu'), done=bool(v.get('done')))) + '\n')
            n_ok += 1
    print(n_ok, 'relax calls in', a.corpus)


def calls(corpus):
    return [json.loads(l) for l in open(os.path.join(corpus, 'calls.jsonl'))]


def sample_cmd(a):
    C = calls(a.corpus)
    rng = random.Random(a.seed)
    strata = collections.defaultdict(list)
    for c in C:
        strata[(min(c['n'] // 200, 5), c['caller'].split(':')[0])].append(c['id'])
    # proportional allocation, at least one per stratum
    out = []
    tot = len(C)
    for k, ids in sorted(strata.items()):
        rng.shuffle(ids)
        out += ids[:max(1, round(a.k * len(ids) / tot))]
    rng.shuffle(out)
    path = os.path.join(a.corpus, f'sample-{a.k}.txt')
    open(path, 'w').write('\n'.join(out) + '\n')
    print(len(out), 'ids ->', path, {f'{k}': len(v) for k, v in sorted(strata.items())})


def parse_arm(s):
    name, rest = s.split('=', 1)
    parts = rest.split(':')
    env = dict(kv.split('=', 1) for kv in parts[1].split(',')) if len(parts) > 1 and parts[1] else {}
    return name, parts[0], env


def one(corpus, out, c, arm, rep):
    name, binary, env = arm
    tmp = tempfile.mkdtemp(prefix='rr_')
    try:
        dst = os.path.join(tmp, 'b.txt')
        argv = [binary, 'quench', '--in', os.path.join(corpus, 'in', f"{c['id']}.txt"), '--out', dst] + c['args']
        e = dict(os.environ, **env)
        t0 = time.time()
        fo, fe = open(os.path.join(tmp, 'so'), 'w+'), open(os.path.join(tmp, 'se'), 'w+')
        p = subprocess.Popen(argv, stdout=fo, stderr=fe, env=e)
        _, wst, ru = os.wait4(p.pid, 0)                   # reap it ourselves: exact CPU of this child
        p.returncode = os.waitstatus_to_exitcode(wst)
        wall = time.time() - t0
        fo.seek(0); fe.seek(0); so, se = fo.read(), fe.read(); fo.close(); fe.close()
        rec = dict(id=c['id'], arm=name, rep=rep, rc=p.returncode, wall=round(wall, 3), cpu=round(ru.ru_utime + ru.ru_stime, 3))
        try:
            st = json.loads(so.strip().splitlines()[-1])
        except Exception:
            st = dict(error=(so + se)[-300:])
        rec['stats'] = st
        if os.path.exists(dst):
            b = open(dst, 'rb').read()
            rec['sha'] = hashlib.sha256(b).hexdigest()
            if rep == 0:
                os.makedirs(os.path.join(out, name), exist_ok=True)
                open(os.path.join(out, name, f"{c['id']}.txt"), 'wb').write(b)
        if se.strip():
            rec['stderr'] = se[-4000:]
        return rec
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def run_cmd(a):
    C = {c['id']: c for c in calls(a.corpus)}
    ids = [l.strip() for l in open(a.ids)] if a.ids else list(C)
    ids = [i for i in ids if i in C]
    arms = [parse_arm(s) for s in a.arm]
    os.makedirs(a.out, exist_ok=True)
    done = set()
    for nm, _, _ in arms:
        p = os.path.join(a.out, f'{nm}.jsonl')
        if os.path.exists(p):
            done |= {(json.loads(l)['id'], nm, json.loads(l).get('rep', 0)) for l in open(p)}
    jobs = []
    rng = random.Random(a.seed)
    for rep in range(a.repeat):
        for i in ids:
            order = arms[:]
            rng.shuffle(order)
            if all((i, nm, rep) in done for nm, _, _ in order):
                continue
            jobs.append((C[i], order, rep))
    files = {nm: open(os.path.join(a.out, f'{nm}.jsonl'), 'a') for nm, _, _ in arms}
    t0 = time.time()

    def work(job):
        c, order, rep = job
        res = []
        for arm in order:
            if (c['id'], arm[0], rep) not in done:
                res.append(one(a.corpus, a.out, c, arm, rep))
        return res

    k = 0
    with ThreadPoolExecutor(a.jobs) as ex:
        for res in ex.map(work, jobs):
            for rec in res:
                files[rec['arm']].write(json.dumps(rec) + '\n'); files[rec['arm']].flush()
            k += 1
            if k % 20 == 0:
                print(f'{k}/{len(jobs)} calls, {time.time() - t0:.0f} s', flush=True)
    print('done', len(jobs), 'calls', flush=True)


def load(out, arm):
    d = {}
    for l in open(os.path.join(out, f'{arm}.jsonl')):
        r = json.loads(l)
        d.setdefault(r['id'], []).append(r)
    return d


def coords(path):
    L = open(path).read().split('\n')
    n = int(L[0].split()[0])
    return float(L[0].split()[1]), [tuple(map(float, l.split()[:3])) for l in L[1:n + 1]]


def status(st):
    feas = st.get('min_gap', -1) is not None and st.get('min_gap', -1) >= 0 and (st.get('min_wall') or -1) >= 0
    return (bool(feas), bool(st.get('diverged')), bool(st.get('deadline')), 'error' in st)


def norm(st):
    """stats without the timing fields: sec, t_alm, and the elapsed-time column of every polish trace row"""
    d = {k: v for k, v in st.items() if k not in TIMING}
    if isinstance(d.get('trace'), list):
        d['trace'] = [r[:1] + r[2:] for r in d['trace']]
    if isinstance(d.get('traj'), list):
        d['traj'] = [r[:4] for r in d['traj']]
    return d


def check_cmd(a):
    B, A = load(a.out, a.base), load(a.out, a.arm)
    ids = sorted(set(B) & set(A))
    same = 0; same_out = 0; stat_ch = []; ds = []; dmax_c = 0.0; basin = []; ratios = []
    iters_ch = 0; ndiv = 0
    for i in ids:
        b, x = B[i][0], A[i][0]
        sb, sx = norm(b['stats']), norm(x['stats'])
        out_same = b.get('sha') == x.get('sha') and b.get('sha') is not None
        same_out += out_same
        if out_same and sb == sx:
            same += 1
        if (sb.get('evals'), sb.get('outer'), sb.get('slp_it')) != (sx.get('evals'), sx.get('outer'), sx.get('slp_it')):
            iters_ch += 1
        if status(sb) != status(sx):
            stat_ch.append((i, status(sb), status(sx)))
        if sb.get('diverged') or sx.get('diverged'):          # a diverged relax returns a blown-up repaired state:
            ndiv += 1                                         # its side is not a result; counted, not in ds
        elif 's' in sb and 's' in sx and sb['s'] is not None and sx['s'] is not None:
            d = sx['s'] - sb['s']
            ds.append(d)
            if abs(d) > a.basin:
                basin.append((i, sb['s'], sx['s']))
        pb, px = os.path.join(a.out, a.base, f'{i}.txt'), os.path.join(a.out, a.arm, f'{i}.txt')
        if not out_same and not (sb.get('diverged') or sx.get('diverged')) and os.path.exists(pb) and os.path.exists(px):
            (s1, c1), (s2, c2) = coords(pb), coords(px)
            if len(c1) == len(c2):
                dmax_c = max(dmax_c, max(max(abs(u[0] - v[0]), abs(u[1] - v[1]), min(abs(u[2] - v[2]), 90 - abs(u[2] - v[2]))) for u, v in zip(c1, c2)))   # angles mod 90
        cb = [r['cpu'] for r in B[i]]; cx = [r['cpu'] for r in A[i]]
        if min(cb) > 0.2 and min(cx) > 0.2:
            ratios.append(statistics_median(cb) / statistics_median(cx))
    n = len(ids)
    print(f'{a.arm} vs {a.base}: {n} calls')
    print(f'  bit-identical (output file + stats except {TIMING}): {same} / {n}; output file identical {same_out} / {n}')
    print(f'  iteration counts (evals, outer, slp_it) changed: {iters_ch}')
    print(f'  status changes: {len(stat_ch)} {stat_ch[:10]}')
    print(f'  calls diverged in either arm (left out of the side statistics): {ndiv}')
    if ds:
        ad = [abs(d) for d in ds]
        big = [d for d in ds if abs(d) > a.tol]
        print(f'  max |ds| {max(ad):.3e}; |ds| > {a.tol:g}: {len(big)} / {len(ds)} ({100 * len(big) / len(ds):.1f} %); '
              f'max |dcoord| {dmax_c:.3e}')
        if big:
            print(f'  ds over the non-diverged calls: mean {sum(ds) / len(ds):+.3e}, sd {math.sqrt(sum(d * d for d in ds) / len(ds)):.3e}; '
                  f'positive {sum(d > 0 for d in big)}, negative {sum(d < 0 for d in big)} (beyond tol)')
            qs = sorted(ad)
            print('  |ds| quantiles 50/90/99/max: ' + ' '.join(f'{qs[min(len(qs) - 1, int(q * len(qs)))]:.2e}' for q in (.5, .9, .99)) + f' {qs[-1]:.2e}')
            print(f'  sign test (beyond tol): p = {sign_p(sum(d > 0 for d in big), sum(d < 0 for d in big)):.3f}')
        print(f'  different basin (|ds| > {a.basin:g}): {len(basin)}: {basin[:10]}')
        if basin:
            w = sum(1 for _, s0, s1 in basin if s1 < s0)
            print(f'    arm better in {w}, worse in {len(basin) - w}; mean ds over basin changes {sum(s1 - s0 for _, s0, s1 in basin) / len(basin):+.3e}')
    if ratios:
        lr = [math.log(r) for r in ratios]
        gm = math.exp(sum(lr) / len(lr))
        rng = random.Random(1)
        bs = sorted(math.exp(sum(rng.choice(lr) for _ in lr) / len(lr)) for _ in range(2000))
        tb = sum(statistics_median([r['cpu'] for r in B[i]]) for i in ids)
        tx = sum(statistics_median([r['cpu'] for r in A[i]]) for i in ids)
        print(f'  CPU ratio base / arm: geometric mean {gm:.3f} (95 % bootstrap {bs[50]:.3f}-{bs[1950]:.3f}), '
              f'median {statistics_median(ratios):.3f}, total {tb:.0f} / {tx:.0f} s = {tb / tx:.3f}  (under load: noisy)')


def statistics_median(v):
    v = sorted(v)
    m = len(v) // 2
    return v[m] if len(v) % 2 else 0.5 * (v[m - 1] + v[m])


def sign_p(k, m):
    n = k + m
    if n == 0:
        return 1.0
    lo = min(k, m)
    p = sum(math.comb(n, i) for i in range(lo + 1)) / 2 ** n
    return min(1.0, 2 * p)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest='cmd', required=True)
    b = sp.add_parser('build'); b.add_argument('cap'); b.add_argument('corpus')
    s = sp.add_parser('sample'); s.add_argument('corpus'); s.add_argument('k', type=int); s.add_argument('--seed', type=int, default=1)
    r = sp.add_parser('run'); r.add_argument('corpus'); r.add_argument('out'); r.add_argument('--arm', action='append', required=True)
    r.add_argument('--ids'); r.add_argument('--jobs', type=int, default=4); r.add_argument('--repeat', type=int, default=1)
    r.add_argument('--seed', type=int, default=1)
    c = sp.add_parser('check'); c.add_argument('out'); c.add_argument('--base', required=True); c.add_argument('--arm', required=True)
    c.add_argument('--tol', type=float, default=1e-12); c.add_argument('--basin', type=float, default=1e-9)
    a = ap.parse_args()
    dict(build=build_cmd, sample=sample_cmd, run=run_cmd, check=check_cmd)[a.cmd](a)


if __name__ == '__main__':
    main()
