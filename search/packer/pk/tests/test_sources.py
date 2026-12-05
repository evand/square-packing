"""Source registry tests (12-05; no network): python3 pk/tests/test_sources.py"""
import os, sqlite3, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from pk import store as S
from pk.packing import parse

LEGACY_SQL = ("((g.source LIKE 'register%' OR g.source LIKE 'pending:%' OR g.source LIKE 'kingbird%' OR "
              "g.source LIKE 'pool:%' OR g.source LIKE 'watch:%') AND g.source != 'pool:ours')")
NAMES = ['register', 'registerx', 'pending:#12', 'kingbird', 'pool:ours', 'pool:alice', 'watch:bob/r@1234567',
         'run:runs/x', 'zeta:1', 'zeta:secret', 'zeta:secret:shared', 'zeta:secretive', "it's:1", 'ours', 'level']


def sq(n, s):
    """an n-square grid-ish packing at side s (rows of ceil(sqrt n))"""
    import math
    k = math.isqrt(n - 1) + 1
    rows = '\n'.join(f'{i % k + 0.5} {i // k + 0.5} 0' for i in range(n))
    return parse(f'{n} {s}\n{rows}\n', strict=True)


def fresh_store(d):
    st = S.Store(f'{d}/s.sqlite')
    S._REG.clear()
    return st


def sql_set(db, names):
    """the names the registry's SQL fragment selects (one sighting row each in a scratch table)"""
    db.execute('CREATE TEMP TABLE IF NOT EXISTS names(source TEXT)'); db.execute('DELETE FROM names')
    db.executemany('INSERT INTO names VALUES (?)', [(x,) for x in names])
    return {r[0] for r in db.execute(f'SELECT g.source FROM names g WHERE {S.public_sql("g", db)}')}


def test_absent_table_fallback():
    with tempfile.TemporaryDirectory() as d:
        st = fresh_store(d)
        R = S.registry(st.db)
        assert R.legacy and S.public_sql('g', st.db) == LEGACY_SQL
        assert not S.has_source_table(st.db)          # opening a Store never creates the registry
        old = lambda x: x.startswith(S.PUBLIC) and x not in S.PRIVATE
        assert all(S.is_public(x, st.db) == old(x) for x in NAMES)
        assert sql_set(st.db, NAMES) == {x for x in NAMES if old(x)}
        try:
            S.register_source(st.db, 'zeta:', 1, prefix=True)
            assert False, 'register_source must refuse a store without the table'
        except RuntimeError:
            pass


def test_migrate_seed_reproduces_fallback():
    with tempfile.TemporaryDirectory() as d:
        st = fresh_store(d)
        a, b = sq(2, 2.0), sq(3, 2.0)
        st.add(a, 'register', 'reg', 'r', 'record'); st.add(b, 'pool:ours', 'ours', 'r', 'seed-pool')
        st.set_frontier(3, 1.99, '1.99', 'carol', 'pending:#7', 'r', True)
        before = (st.public_best(), st.frontier(), [dict(r) for r in st.unverified()])
        log = []
        S.migrate_sources(st.db, apply=False, log=log.append)
        assert not S.has_source_table(st.db) and 'claimed' not in {r[1] for r in st.db.execute('PRAGMA table_info(frontier)')}
        S.migrate_sources(st.db, apply=True, log=log.append)
        assert S.has_source_table(st.db) and 'claimed' in {r[1] for r in st.db.execute('PRAGMA table_info(frontier)')}
        assert S.migrate_sources(st.db, apply=True, log=log.append)['seeded'] == []          # idempotent
        R = S.registry(st.db)
        assert not R.legacy and len(R.rows) == len(S.SEED)
        old = lambda x: x.startswith(S.PUBLIC) and x not in S.PRIVATE
        assert all(R.is_public(x) == old(x) for x in NAMES)
        assert sql_set(st.db, NAMES) == {x for x in NAMES if old(x)}
        after = (st.public_best(), st.frontier(), [dict(r) for r in st.unverified()])
        assert before[0] == after[0] and before[2] == [{k: v for k, v in r.items() if k != 'claimed'} for r in after[2]]
        assert {n: (r['s'], r['verified'], r['source']) for n, r in before[1].items()} == \
               {n: (r['s'], r['verified'], r['source']) for n, r in after[1].items()}


def test_empty_table_is_fallback():
    with tempfile.TemporaryDirectory() as d:
        st = fresh_store(d)
        st.db.executescript(S.SOURCE_SCHEMA)
        assert S.registry(st.db).legacy and S.public_sql('g', st.db) == LEGACY_SQL


def test_prefix_precedence_and_private_override():
    with tempfile.TemporaryDirectory() as d:
        st = fresh_store(d)
        S.migrate_sources(st.db, apply=True, log=lambda *a: None)
        S.register_source(st.db, 'zeta:', 1, prefix=True, kind='catalogue')
        S.register_source(st.db, 'zeta:secret', 0, prefix=True)               # a private branch under a public prefix
        S.register_source(st.db, 'zeta:secret:shared', 1)                     # one exact public leaf inside it
        S.register_source(st.db, "it's:", 1, prefix=True)                     # quoting
        R = S.registry(st.db)
        want = {'zeta:1': True, 'zeta:secret': False, 'zeta:secretive': False, 'zeta:secret:shared': True,
                "it's:1": True, 'pool:ours': False, 'pool:alice': True, 'run:runs/x': False}
        assert {x: R.is_public(x) for x in want} == want
        assert R.lookup('zeta:secretive')['name'] == 'zeta:secret'             # longest prefix decides
        assert sql_set(st.db, NAMES) == {x for x in NAMES if R.is_public(x)}   # SQL and Python agree
        pats = R.like_patterns(NAMES)
        assert 'zeta:%' not in pats and 'zeta:1' in pats and 'zeta:secret:shared' in pats and 'register%' in pats
        assert 'pool:alice' in pats and 'pool:ours' not in pats               # pool: spelled out (pool:ours below it)
        # flipping one exact source private moves public_best
        a, b = sq(2, 2.1), sq(2, 2.2)
        st.add(a, 'pool:alice', 'alice', 'r', 'seed-pool'); st.add(b, 'register', 'reg', 'r', 'record')
        assert st.public_best()[2][0] == 2.1
        assert S.register_source(st.db, 'pool:alice', 0, kind='seed pool') == 'new'
        assert st.public_best()[2][0] == 2.2 and not S.is_public('pool:alice', st.db)
        assert S.register_source(st.db, 'pool:alice', 0, kind='seed pool') == 'same'


def test_public_best_credit_order():
    """the registry query credits as the legacy loop: lowest side, then kind rank, then earliest added, then rowid"""
    with tempfile.TemporaryDirectory() as d:
        st = fresh_store(d)
        p, q = sq(2, 2.1), sq(3, 2.2)
        st.add(p, 'pool:alice', 'alice', 'r1', 'seed-pool'); st.add(p, 'watch:bob/r@1234567', 'bob', 'r2', 'watch')
        st.add(p, 'zeta:1', 'zed', 'r3', 'claim')                               # not public until registered
        st.add(q, 'pending:#3', 'carol', 'r', 'context'); st.add(q, 'pending:#4', 'dave', 'r', 'context')
        legacy = st.public_best()
        S.migrate_sources(st.db, apply=True, log=lambda *a: None)
        assert st.public_best() == legacy and legacy[2][2] == 'watch:bob/r@1234567' and legacy[3][2] == 'pending:#3'
        assert st.public_best(2) == {2: legacy[2]}
        S.register_source(st.db, 'zeta:', 1, prefix=True)
        assert st.public_best()[2][2] == 'zeta:1'                               # its 'claim' sighting ranks first


def test_claims_replace():
    with tempfile.TemporaryDirectory() as d:
        st = fresh_store(d)
        S.migrate_sources(st.db, apply=True, log=lambda *a: None)
        st.add(sq(2, 2.15), 'register', 'reg', 'r', 'record')
        L = 'list:sides'
        rows = [dict(n=2, s=2.1, s_str='2.10', finder='team a', claimed='2026-01-02'),
                dict(n=3, s=1.98, finder='team b', claimed='2026-01-03'), dict(n=5, s=2.7)]
        assert st.replace_claims(L, rows) == dict(new=3, changed=0, same=0, removed=0)
        assert st.replace_claims(L, rows) == dict(new=0, changed=0, same=3, removed=0)
        r2 = st.db.execute('SELECT * FROM frontier WHERE source=? AND n=2', (L,)).fetchone()
        assert r2['claimed'] == '2026-01-02' and r2['pending'] == 1 and r2['finder'] == 'team a'
        U = {r['n'] for r in st.unverified()}
        assert U == {2, 3, 5} and not st.frontier()[2]['verified'] and st.frontier()[2]['s'] == 2.1
        rows2 = [dict(rows[0], s=2.16, s_str='2.16'), rows[1]]                  # n=2 now above the public packing, 5 gone
        assert st.replace_claims(L, rows2) == dict(new=0, changed=1, same=1, removed=1)
        assert {r['n'] for r in st.db.execute('SELECT n FROM frontier WHERE source=?', (L,))} == {2, 3}
        F = st.frontier()
        assert F[2]['verified'] and F[2]['s'] == 2.15 and 5 not in F
        assert st.replace_claims(L, []) == dict(new=0, changed=0, same=0, removed=2)


if __name__ == '__main__':
    for k, f in list(globals().items()):
        if k.startswith('test_'):
            f(); print('ok', k)
