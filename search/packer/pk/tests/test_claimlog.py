"""Claim history tests (12-06; synthetic temp stores, no network): python3 pk/tests/test_claimlog.py"""
import os, sqlite3, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from pk import store as S

quiet = lambda *a, **k: None


def fresh(d):
    return S.Store(f'{d}/s.sqlite')


def test_utc_text():
    assert S.utc_text('2026-10-27 15:56:49 UTC') == '2026-10-27T15:56:49Z'
    assert S.utc_text('2026-10-27T15:56:49Z') == '2026-10-27T15:56:49Z'
    assert S.utc_text('2026-10-27T17:56:49+02:00') == '2026-10-27T15:56:49Z'
    assert S.utc_text('2026-10-27T15:56:49.123456') == '2026-10-27T15:56:49Z'       # naive = UTC
    assert S.utc_text('2026-10-27') == '2026-10-27T00:00:00Z'
    assert S.utc_text('-') is None and S.utc_text(None) is None and S.utc_text('') is None
    import datetime
    loc = datetime.datetime(2026, 10, 27, 12, 0, 0).astimezone()
    assert S.utc_text('2026-10-27T12:00:00', naive='local') == S.utc_text(loc)


def test_absent_until_migrated():
    with tempfile.TemporaryDirectory() as d:
        st = fresh(d)
        assert not S.has_claim_log(st.db)                     # opening a Store never creates it
        st.set_frontier(5, 2.8, '2.8', 'a', 'list', None, True)   # no table: the claims table works as before
        st.db.commit()
        try:
            st.log_claims('list', [dict(n=5, s=2.8)])
            raise AssertionError('log_claims without the table')
        except RuntimeError:
            pass
        r = S.migrate_claim_log(st.db, apply=False, log=quiet)
        assert r == dict(table=True, seed=1) and not S.has_claim_log(st.db)   # dry run
        S.migrate_claim_log(st.db, apply=True, log=quiet)
        S.migrate_claim_log(st.db, apply=True, log=quiet)      # idempotent
        H = st.claim_history()
        assert len(H) == 1 and H[0]['claimed'] is None and H[0]['at'] == H[0]['seen'] and H[0]['at'].endswith('Z')


def test_append_on_change():
    with tempfile.TemporaryDirectory() as d:
        st = fresh(d)
        S.migrate_claim_log(st.db, apply=True, log=quiet)
        S.migrate_sources(st.db, apply=True, log=quiet)        # the claimed column
        rows = [dict(n=5, s=2.80, s_str='2.80', finder='a', claimed='2026-10-01 00:00:00 UTC'),
                dict(n=7, s=3.00001, s_str='3.00001', finder='b')]
        st.replace_claims('list', rows)
        st.replace_claims('list', rows)                       # unchanged: nothing appended
        assert len(st.claim_history(sources='list')) == 2
        rows[0] = dict(n=5, s=2.75, s_str='2.75', finder='c', claimed='2026-10-03 12:00:00 UTC')
        st.replace_claims('list', rows)
        H = st.claim_history(5)
        assert [h['s'] for h in H] == [2.80, 2.75] and H[1]['at'] == '2026-10-03T12:00:00Z'
        st.set_frontier(9, 3.5, '3.5', 'r', 'reg', None, False); st.db.commit()
        st.set_frontier(9, 3.5, '3.5', 'r', 'reg', None, False); st.db.commit()
        assert len(st.claim_history(9)) == 1
        # board at a time: lowest claim whose at <= t
        assert st.claims_at('2026-10-02', 'list')[5]['s'] == 2.80
        assert st.claims_at('2026-10-03T12:00:00Z', 'list')[5]['s'] == 2.75
        assert 5 not in st.claims_at('2026-09-30', 'list')
        assert 9 in st.claims_at(S.utc_now()) and 9 not in st.claims_at(S.utc_now(), sources=['list'])
        # the claims table itself is unchanged in shape and content
        assert {r['n']: r['s'] for r in st.db.execute("SELECT n, s FROM frontier WHERE source='list'")} == {5: 2.75, 7: 3.00001}


def test_log_claims_backdated():
    with tempfile.TemporaryDirectory() as d:
        st = fresh(d)
        S.migrate_claim_log(st.db, apply=True, log=quiet)
        rows = [dict(n=10, s=3.75, s_str='3.75', claimed='2026-09-01 00:00:00 UTC'),
                dict(n=10, s=3.72, s_str='3.72', claimed='2026-09-05 06:00:00 UTC'),
                dict(n=10, s=3.72, s_str='3.72', claimed='2026-09-05T06:00:00Z'),     # same claim, other spelling
                dict(n=12, s=3.95, s_str='3.95', seen='2026-09-02T00:00:00Z')]       # undated: counts from seen
        r = st.log_claims('hist', rows)
        assert r == dict(new=3, same=0, removed=0), r
        assert st.log_claims('hist', rows) == dict(new=0, same=3, removed=0)      # idempotent
        assert st.claims_at('2026-09-03', 'hist') == {10: st.claims_at('2026-09-03', 'hist', n=10)[10],
                                                     12: st.claims_at('2026-09-03', 'hist', n=12)[12]}
        assert st.claims_at('2026-09-03', 'hist')[10]['s'] == 3.75
        assert st.claims_at('2026-09-06', 'hist')[10]['s'] == 3.72
        assert 12 not in st.claims_at('2026-09-01T23:59:59', 'hist')
        st.log_claims('other', [dict(n=10, s=3.70, claimed='2026-09-04')])
        assert st.claims_at('2026-09-06')[10]['source'] == 'other'                # every source by default
        assert st.claims_at('2026-09-06', ['hist'])[10]['s'] == 3.72
        r = st.log_claims('hist', rows[:1], replace=True)                          # rebuild: exactly these rows
        assert r == dict(new=0, same=1, removed=2), r
        assert len(st.claim_history(sources='hist')) == 1 and len(st.claim_history(sources='other')) == 1
        # read-only connection: the module functions
        ro = sqlite3.connect(f'file:{d}/s.sqlite?mode=ro', uri=True)
        assert S.claims_at(ro, '2026-09-06')[10]['s'] == 3.70 and len(S.claim_history(ro, 10)) == 2


if __name__ == '__main__':
    for f in (test_utc_text, test_absent_until_migrated, test_append_on_change, test_log_claims_backdated):
        f(); print('ok', f.__name__)
