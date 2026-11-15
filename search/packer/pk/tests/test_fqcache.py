"""fq result cache (pk/engine.py, PK_FQ_CACHE; 11-14): a hit returns fq's own stdout and output file byte for byte;
deadline-cut and failed runs are not stored; concurrent writers of one key are safe; pruning bounds the directory."""
import os, sys, tempfile
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from pk import engine as E  # noqa: E402
from pk.packing import Packing  # noqa: E402


def grid(n=12, gap=0.05, seed=0):
    k = int(np.ceil(np.sqrt(n)))
    rng = np.random.default_rng(seed)
    sq = [((i % k) * (1 + gap) + 0.5 + gap, (i // k) * (1 + gap) + 0.5 + gap, float(rng.uniform(0, 3))) for i in range(n)]
    return Packing(k * (1 + gap) + gap + 0.1, np.array(sq))


OPT = E.QOpt(loosen=1.0, pit=8, flip_top=0, round_r0=0.15, round_compress=True, round_press=True, round_steps=3)


def run(p, opt, d):
    os.environ['PK_FQ_CACHE'] = d
    with tempfile.TemporaryDirectory() as td:
        r = E.fq_quench(p, opt, tmp=td, mod90=True)
        return r.cached, r.stdout, open(r.out).read()


def test_hit_identical():
    d = tempfile.mkdtemp()
    p = grid()
    c1, so1, out1 = run(p, OPT, d)
    c2, so2, out2 = run(p, OPT, d)
    assert not c1 and c2 and so1 == so2 and out1 == out2
    os.environ.pop('PK_FQ_CACHE')
    with tempfile.TemporaryDirectory() as td:            # cache off: fq itself gives the same output file
        r = E.fq_quench(p, OPT, tmp=td, mod90=True)
        assert not r.cached and open(r.out).read() == out1
    c3, _, _ = run(grid(seed=1), OPT, d)                 # another input: a miss
    c4, _, _ = run(p, OPT.but(pit=9), d)                 # other flags: a miss
    assert not c3 and not c4
    os.environ.pop('PK_FQ_CACHE')


def test_deadline_not_stored():
    d = tempfile.mkdtemp()
    p = grid(n=30)
    opt = OPT.but(deadline=1e-6)                         # fires at once: a wall-clock cut is never stored
    c1, _, _ = run(p, opt, d)
    c2, _, _ = run(p, opt, d)
    assert not c1 and not c2
    os.environ.pop('PK_FQ_CACHE')


def _one(args):
    d, seed = args
    return run(grid(), OPT, d)[1:]


def test_concurrent():
    d = tempfile.mkdtemp()
    with ProcessPoolExecutor(8) as ex:
        res = list(ex.map(_one, [(d, k) for k in range(16)]))
    assert len({out for _, out in res}) == 1             # every worker got the same output file (stdout differs only in
    #                                                      its timing fields where workers missed and ran fq themselves)
    files = [f for _, _, fs in os.walk(d) for f in fs]
    assert len(files) == 1 and files[0].endswith('.z'), files   # one entry, no temp files left
    os.environ.pop('PK_FQ_CACHE', None)


def test_prune():
    d = tempfile.mkdtemp()
    os.environ['PK_FQ_CACHE'] = d
    for k in range(20):
        E._cache_put(f'{k:064x}', 'x' * 10, 'y' * 20000)
    os.environ['PK_FQ_CACHE_MB'] = str(20 * 30 / 1e6 * 0.5)  # half of what is there (incompressible-ish sizes vary)
    E._cache_prune()
    tot = sum(os.path.getsize(os.path.join(r, f)) for r, _, fs in os.walk(d) for f in fs)
    assert tot <= float(os.environ['PK_FQ_CACHE_MB']) * 1e6
    os.environ.pop('PK_FQ_CACHE'); os.environ.pop('PK_FQ_CACHE_MB')
