#!/usr/bin/env python3
"""pk: packing store CLI.  Every packing goes through the store; refer to packings by id or "best of n", never by
copying coordinates.  Store: runs/store.sqlite (env PK_STORE overrides).

  pk.py sync-register                      fetch jlevy register (sparse clone in runs/jlevy), import witnesses + frontier
  pk.py sync-kingbird [--date D] [--all]   crawl Ellsworth's catalogue (all pages, incl. revisions), dated snapshot in
                                           runs/kingbird/<date>/, parse, import with provenance (pk/kingbird.py)
  pk.py sync-kingbird --snapshot DIR       parse + import an existing snapshot dir (no network)
  pk.py repo-import REPO [--commit SHA] [--max-n N] [--batch-mb 120] [--apply]   every packing file of a repo at
                                           a commit (default HEAD), batched under the fetch caps (pk/watch.full_import)
  pk.py watch [--apply]                    jlevy/squares issues updated since the last watch, synced from their
                                           current text (+ pk/overrides.yaml); new commits in watched repos -> every
                                           packing file imported (pk/watch.py; dry run without --apply)
  pk.py sync-issues [N ...] [--all] [--dry]  re-sync the given issues (--all: every issue the store has seen +
                                           overrides.yaml) from their current text
  pk.py import PATH... --source S [--finder F] [--ref R] [--status raw|polished|certified]
  pk.py import-run RUNDIR... [--below K]   explorer archives (parent links kept)
  pk.py frontier [N...] [--lo A --hi B] [--changed]   best known (register / pending / ours) per n
  pk.py ls N [--below S] [--source PAT] [--tag T] [--nongrid] [--limit 20]
  pk.py get ID|best:N [--fmt ours|couzo|ellsworth|json] [-o FILE]    print / write a packing
  pk.py info ID                            row + sightings + parent chain
  pk.py lineage ID|best:N [--json] [--no-donors]   parents through all three link kinds (packing.parent, move log,
                                           file names), cross-n steps, missing run dirs, credit start (pk/lineage.py)
  pk.py lineage --backfill [--apply]       copy move-log / file-name links into packing.parent where unset
  pk.py tag ID TAG... [--rm]
  pk.py export N... --dir D [--source PAT]   best packing per n -> n-<n>.txt (inputs for legacy tools)
  pk.py nearmiss list [--thr 1e-3] [--per-n 2]   near misses a scan would queue + the queue (read-only; pk/nearmiss.py)
  pk.py nearmiss tag [--from DIR ...]      scan the store (+ compose2 / harden / fresh output dirs) -> near-miss queue
  pk.py nearmiss requeue ID...             queue items back to queued
  pk.py finish [--limit N] [--stages polish,harden1,harden] [--candidate] [--dry-run]
                                           drain the queue: fq long polish, harden rounds; below frontier -> candidate.py
                                           (printed only without --candidate)
  pk.py prune --dry-run [--policy F]       what pk/policy.py would keep (tiers, threshold sweep, record lineage)
  pk.py archive-dedupe [ROOT...] [--apply]  drop explorer archive files the store regenerates byte for byte
  pk.py archive-restore RUN...             write them back (reads do this per file automatically)
  pk.py dedupe N... [--apply --i-discussed-this]   conservative same-minimum dedupe (pk/ident.py); plan in runs/dedup/
  pk.py try ARM... (--ns N,N [--best K] | --ids I,I | --where SQL) --tries T [--control C | --no-control] [--name X]
                                           [--requires F,F] [--asof ISO]; ARM = CHAIN | 'dn=D: CHAIN' | @MOVE
                                           paired test on store parents, every application a pool unit + move-log row;
                                           pk.py try --report X (pk/lab.py)
  pk.py grade FILE|ID|best:N... [--n N] [--ref S] [--board S] [--keep JSONL]   side after one cheap relax at count n
                                           (surplus trimmed, deficit placed with overlap; pk/grade.py): the number a
                                           build is judged by; its input count is printed last
  pk.py stages [KIND] [--status lab] [--md]   stage registry with status, evidence, declared facts and move-log use
  pk.py stages --follow X | --precede X | --slot X | --check CHAIN [--dn D]   where a stage can go (declared facts)
  pk.py sources [--counts] [--check SOURCE...]   the source registry: which sighting sources are public (pk/store.py);
                                           without the table, the fallback constants
  pk.py sources --migrate [--apply]        create the registry + claimed-date column, seed the generic rows (dry run)
  pk.py sources --set NAME --public 0|1 [--prefix] [--kind K --label L --url U --finder F --note T]   one row
  pk.py claimlog [--n N] [--source S,S] [--at TIME] [--limit K]   claim history (pk/store.py claim_log): the log of
                                           n, or the lowest claim per n at TIME (read only)
  pk.py claimlog --migrate [--apply]       create the claim history table, seeded from the claims table (dry run)
  pk.py ingest [--apply] [--since ISO] [--no-fresh | --fresh-later];  pk.py ingest --fresh-pending   sync-register + watch --apply + fresh.py since
                                           the last ingest -> near-miss queue (pk/ingest.py; dry run without --apply)
"""
import argparse, glob, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pk.store import Store
from pk import sources

HERE = os.path.dirname(os.path.abspath(__file__))


def resolve(st, ref, **kw):
    if str(ref).startswith('best:'):
        p = st.best(int(ref[5:]), **kw)
        if p is None:
            sys.exit(f'nothing stored for n={ref[5:]}')
        return p
    return st.get(int(ref))


def fmt_row(r, ref=None):
    gap = '' if ref is None else f' {r["s"] - ref:+.2e}'
    return (f'{r["id"]:7d} n={r["n"]:3d} s={r["s"]:.12f}{gap} {r["status"]:10s} tilt={r["ntilted"] or 0:3d} '
            f'grid={r["grid"]} {r["sources"] or ""} [{r["finders"] or ""}] {",".join(json.loads(r["tags"]))}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--store', default=None)
    sp = ap.add_subparsers(dest='cmd', required=True)
    sp.add_parser('sync-register')
    p = sp.add_parser('sync-kingbird'); p.add_argument('--date'); p.add_argument('--all', action='store_true')
    p.add_argument('--snapshot')
    p = sp.add_parser('sync-issues'); p.add_argument('issues', type=int, nargs='*'); p.add_argument('--all', action='store_true')
    p.add_argument('--dry', action='store_true')
    p = sp.add_parser('repo-import'); p.add_argument('repo'); p.add_argument('--commit'); p.add_argument('--max-n', type=int)
    p.add_argument('--batch-mb', type=int, default=120); p.add_argument('--apply', action='store_true')
    p = sp.add_parser('watch'); p.add_argument('--apply', action='store_true')
    p.add_argument('--max-commits', type=int, default=20)
    p = sp.add_parser('import'); p.add_argument('paths', nargs='+'); p.add_argument('--source', required=True)
    p.add_argument('--finder'); p.add_argument('--ref'); p.add_argument('--status', default='raw')
    p.add_argument('--kind'); p.add_argument('--tol', type=float, default=1e-9)
    p.add_argument('--parent', type=int, help='store id of the packing these were made from (lineage)')
    p = sp.add_parser('relink', help='backfill parent links from <dir>/parents.json (pk/sources.relink)'); p.add_argument('dirs', nargs='+'); p.add_argument('--source')
    p = sp.add_parser('import-run'); p.add_argument('runs', nargs='+'); p.add_argument('--below', type=float)
    p.add_argument('--below-k', action='store_true', help='only entries below ceil(sqrt n)')
    p = sp.add_parser('import-finals', help='finals of the old battery / corpus runs (runs/battery, runs/corpus; modules archived) with a certified / weak verdict -> packing table'); p.add_argument('--n', type=int, default=110)
    p = sp.add_parser('frontier'); p.add_argument('ns', nargs='*', type=int); p.add_argument('--lo', type=int, default=1)
    p.add_argument('--hi', type=int, default=10000); p.add_argument('--pending-only', action='store_true')
    p = sp.add_parser('ls'); p.add_argument('n', type=int); p.add_argument('--below', type=float)
    p.add_argument('--source'); p.add_argument('--tag'); p.add_argument('--status'); p.add_argument('--nongrid', action='store_true')
    p.add_argument('--limit', type=int, default=20)
    p = sp.add_parser('get'); p.add_argument('ref'); p.add_argument('--fmt', default='ours'); p.add_argument('-o')
    p.add_argument('--source')
    p = sp.add_parser('info'); p.add_argument('ref')
    p = sp.add_parser('lineage', help='lineage for credit: every parent link kind, cross-n steps, credit start (pk/lineage.py)')
    p.add_argument('ref', nargs='?'); p.add_argument('--json', action='store_true'); p.add_argument('--depth', type=int, default=200)
    p.add_argument('--no-donors', action='store_true'); p.add_argument('--backfill', action='store_true'); p.add_argument('--apply', action='store_true')
    p = sp.add_parser('tag'); p.add_argument('id', type=int); p.add_argument('tags', nargs='+'); p.add_argument('--rm', action='store_true')
    p = sp.add_parser('export'); p.add_argument('ns', nargs='+', type=int); p.add_argument('--dir', required=True)
    p.add_argument('--source'); p.add_argument('--fmt', default='ours')
    p = sp.add_parser('nearmiss'); p.add_argument('action', choices=['list', 'tag', 'requeue'])
    p.add_argument('ids', nargs='*', type=int); p.add_argument('--thr', type=float, default=1e-3)
    p.add_argument('--nmax', type=int, default=324); p.add_argument('--ns', type=int, nargs='*')
    p.add_argument('--per-n', type=int, default=2); p.add_argument('--include-public', action='store_true')
    p.add_argument('--min-gap', type=float, default=2e-5, help='scan floor (closer = the frontier minimum re-found)')
    p.add_argument('--from', dest='dirs', nargs='*', default=[], help='compose2 / fresh / harden output dirs')
    p.add_argument('--no-scan', action='store_true', help='tag: only the --from dirs')
    p.add_argument('--limit', type=int, default=40)
    p = sp.add_parser('finish'); p.add_argument('--limit', type=int, default=None, help='items (default: all queued)'); p.add_argument('--ids', type=int, nargs='*')
    p.add_argument('--stages', default='polish,harden1,harden')
    p.add_argument('--nm-gate', type=float, default=5e-4, help='NM harden only while the gap is below this')
    p.add_argument('--candidate', action='store_true', help='run candidate.py on items below the frontier (default: print)')
    p.add_argument('--dry-run', action='store_true', help='print the items and their bars (read-only)')
    p.add_argument('--out')
    p = sp.add_parser('sink', help='import result files of tools that do not write to the store (pk/sink.py); run it after them')
    p.add_argument('--runs', nargs='*'); p.add_argument('--dry-run', action='store_true')
    p.add_argument('--report', action='store_true', help='run dirs no adapter reads, by manifest name')
    p = sp.add_parser('credit', help='lineage credit audit: store-best gains paid up the ancestry (pk/credit.py)')
    p.add_argument('--since', default='2026-10-10'); p.add_argument('--lam', type=float, nargs='+', default=[0.5, 0.8, 1.0])
    p.add_argument('--top', type=int, default=25)
    p.add_argument('--rebuild', action='store_true', help='backfill the online credit tables from scratch')
    p.add_argument('--online', action='store_true', help='show the online credit table')
    p = sp.add_parser('yield', help='lineage yield: which generators / sources feed records and near-records (pk/yieldrep.py)')
    p.add_argument('--cap', type=int, default=50); p.add_argument('--json'); p.add_argument('--top', type=int, default=25)
    p = sp.add_parser('converge', help='cheap re-quench of near-record, non-45-degree packings not yet converged (pk/converge.py)')
    p.add_argument('--ns', default='2-1000'); p.add_argument('--tol', type=float, help='default converge.TOL')
    p.add_argument('--cap', type=int, default=50)
    p.add_argument('--serial', action='store_true', help='in this process (a pool unit), not as pool units')
    p.add_argument('--dry-run', action='store_true')
    p.add_argument('--since', help='only packings added at or after this ISO time')
    p.add_argument('--ids', nargs='*', type=int, help='only these packings')
    p.add_argument('--mark', nargs='*', type=int, help='only tag these packing ids as already converged (backfill), run nothing')
    p = sp.add_parser('prune', help='store thinning per pk/policy.py (report only for now)')
    p.add_argument('--dry-run', action='store_true', required=True); p.add_argument('--policy')
    p = sp.add_parser('archive-dedupe', help='remove explorer archive files the store regenerates byte for byte (pk/archive.py)')
    p.add_argument('roots', nargs='*'); p.add_argument('--apply', action='store_true')
    p.add_argument('--min-age-h', type=float, default=12.0)
    p = sp.add_parser('archive-restore', help='write back the archive files dedupe removed'); p.add_argument('runs', nargs='+')
    p = sp.add_parser('dedupe', help='conservative identity dedupe per n (pk/ident.py; dry run unless --apply)')
    p.add_argument('ns', nargs='+', type=int)
    p.add_argument('--apply', action='store_true'); p.add_argument('--i-discussed-this', action='store_true',
                   help='Evan 10-20: no apply without discussing the rule again in that session')
    p = sp.add_parser('stages', help='every stage: kind, status, parameter space, evidence, what it does, move-log use (pk/lab.py)')
    p.add_argument('kind', nargs='?'); p.add_argument('--status', choices=['lab', 'default', 'retired'])
    p.add_argument('--md', action='store_true', help='markdown table (the move registry)')
    p.add_argument('--follow', metavar='STAGE', help='which stages can follow STAGE (declared facts, 11-29)')
    p.add_argument('--precede', metavar='STAGE', help='which stages can precede STAGE')
    p.add_argument('--slot', metavar='STAGE', help="which registered chains (move log, chain families) could take STAGE in their slot of its kind")
    p.add_argument('--top', type=int, default=40)
    p.add_argument('--check', metavar='CHAIN', help='check_chain one chain (from a store parent; --dn D for ctx n = parent n + D)')
    p.add_argument('--dn', type=int, default=0)
    p = sp.add_parser('try', help='paired test of chains vs a control on store parents, logged move by move (pk/lab.py)')
    p.add_argument('chains', nargs='*'); p.add_argument('--report', metavar='NAME')
    p.add_argument('--ns', help='parent n, comma separated'); p.add_argument('--best', type=int, default=4, help='parents per n')
    p.add_argument('--window', type=float, default=2e-3, help='score gap (side / sqrt n) above the best at n')
    p.add_argument('--shape', type=int, default=0, help='--ns pools: dedupe by arrangement, at most K per side (families.near)')
    p.add_argument('--ids', help='parent store ids, comma separated'); p.add_argument('--where', help='SQL on packing')
    p.add_argument('--tries', type=int, default=4, help='paired applications per parent and arm')
    p.add_argument('--control', help='control chain (default: relax.round.15c.p5)'); p.add_argument('--no-control', action='store_true')
    p.add_argument('--prio', default='high', choices=['high', 'normal', 'low']); p.add_argument('--name')
    p.add_argument('--seeds', type=int, help='seed base (same base = same seeds; default: fresh, printed and kept in the plan)')
    p.add_argument('--seeds-from', metavar='NAME', help="reuse an earlier try's seed base (pair with its control)")
    p.add_argument('--replay', action='store_true',
                   help='run units whose (parent, chain, seed) the move log already has (refused otherwise)')
    p.add_argument('--dry-run', action='store_true', help='check and print the plan (seed base, first seeds); submit nothing')
    p.add_argument('--hold', action='store_true', help='tag the outputs react:hold: no follow-ups for this experiment')
    p.add_argument('--fq-timeout', type=float, default=300.0)
    p.add_argument('--admit', default='better', choices=['better', 'window'],
                   help='store outputs below the parent (better) or within --window of the best at n (window)')
    p.add_argument('--requires', help='parent filter: cached features, comma separated (pk/features.py)')
    p.add_argument('--asof', help='reference bests from store rows added before this ISO time (replay a past win)')
    p = sp.add_parser('sources', help='source registry: which sighting sources are public (pk/store.py)')
    p.add_argument('--counts', action='store_true', help='sightings and distinct sources per row (a scan, a few s)')
    p.add_argument('--check', nargs='+', help='the row that decides each given source name')
    p.add_argument('--all', action='store_true', help='also exact rows that repeat their parent row')
    p.add_argument('--migrate', action='store_true'); p.add_argument('--apply', action='store_true')
    p.add_argument('--set', metavar='NAME'); p.add_argument('--public', type=int, choices=(0, 1))
    p.add_argument('--prefix', action='store_true')
    for k in ('kind', 'label', 'url', 'finder', 'note'):
        p.add_argument(f'--{k}')
    p = sp.add_parser('claimlog', help='claim history: claims as they stood at a time (pk/store.py claim_log)')
    p.add_argument('--n', type=int); p.add_argument('--source', help='exact source names, comma separated')
    p.add_argument('--at', help='a time (UTC unless it says otherwise): lowest claim per n by then')
    p.add_argument('--limit', type=int); p.add_argument('--migrate', action='store_true'); p.add_argument('--apply', action='store_true')
    p = sp.add_parser('ingest'); p.add_argument('--apply', action='store_true'); p.add_argument('--since')
    p.add_argument('--no-fresh', action='store_true')
    p.add_argument('--fresh-later', action='store_true', help='syncs now, fresh pass deferred (pk/ingest.py)')
    p.add_argument('--fresh-pending', action='store_true', help='run the deferred fresh pass')
    p.add_argument('--nmax', type=int, default=324)
    p = sp.add_parser('grade', help='side after one cheap relax at count n, whatever the input count (pk/grade.py)')
    p.add_argument('refs', nargs='+', help='packing files, .npy rows (x, y, deg), store ids or best:N')
    p.add_argument('--n', type=int, help='count to grade at (default: the input count)')
    p.add_argument('--ref', type=float, help='reference side (default: the store best at n)')
    p.add_argument('--board', type=float, help='a board side at n (gap column)')
    p.add_argument('--box', type=float, help="input box side (default: the file's side)")
    p.add_argument('--seed', type=int, default=0); p.add_argument('--relax', help='relax chain (default: pk.grade.CHEAP)')
    p.add_argument('--keep', metavar='JSONL', help='append each graded build to this file (pk.grade.keep)')
    a = ap.parse_args()
    spath = a.store or os.environ.get('PK_STORE') or os.path.join(HERE, 'runs', 'store.sqlite')
    if a.cmd in ('archive-dedupe', 'archive-restore'):          # store read-only here
        from pk import archive
        if a.cmd == 'archive-dedupe':
            archive.dedupe(a.roots or [os.path.join(HERE, 'runs')], apply=a.apply, min_age_h=a.min_age_h)
        else:
            for r in a.runs:
                print(r, archive.restore(r), 'files restored')
        return
    if a.cmd == 'sources':                                      # read-only unless --apply / --set
        from pk.store import sources_cli
        return sources_cli(spath, a)
    if a.cmd == 'claimlog':                                     # read-only unless --migrate --apply
        from pk.store import claimlog_cli
        return claimlog_cli(spath, a)
    if a.cmd == 'nearmiss' and a.action == 'list':            # read-only: safe while a run writes the store
        from pk import nearmiss
        nearmiss.print_list(nearmiss.ro_db(spath), nearmiss.frontier_fn(spath), a)
        return
    if a.cmd == 'grade':                                        # the store read-only (load, reference side)
        from pk import grade as G
        from pk.offer import load, ro, BEST, FEAS
        rows = []
        for ref in a.refs:
            p = load(ref)
            n = a.n or p.n; S_ref = a.ref
            if S_ref is None and os.path.exists(spath):
                h = ro(spath)
                try:
                    r = h.db.execute(f'SELECT MIN(s) FROM packing WHERE {BEST}', (n, FEAS)).fetchone()
                    S_ref = None if r is None or r[0] is None else float(r[0])
                finally:
                    h.close()
            g = G.grade(a.box if a.box is not None else float(p.s), p.sq, n, S_ref=S_ref, seed=a.seed,
                        relax=a.relax or G.CHEAP)
            g['label'] = os.path.basename(str(ref))
            if a.keep:
                G.keep(g, a.keep)
            print(f"{g['label']}: n {n}  side {g['side'] if g['side'] is None else format(g['side'], '.9f')}  "
                  f"feasible {g['feasible']}  overlap before relax max {g['place_pen']:.4f} sum {g['place_ov']:.4f}  "
                  f"input count {g['natural_count']} (added {g['added']}, dropped {g['dropped']})  cpu {g['cpu']:.1f}s"
                  + (f"  why {g['why']}" if g['why'] else ''))
            rows.append(g)
        G.grade_table(rows, board=a.board)
        return
    if a.cmd == 'stages':                                       # the store read-only (move-log use)
        from pk import lab
        if a.follow or a.precede:
            print(lab.neighbour_table(a.follow or a.precede, 'follow' if a.follow else 'precede', a.status, spath))
        elif a.slot:
            print(lab.slot_fit(a.slot, spath, a.top))
        elif a.check:
            from pk import stages as S
            st = lab.starts()['dn=0' if a.dn == 0 else 'dn>0' if a.dn > 0 else 'dn<0']
            c = S.check_chain(a.check, None, st)
            for r in c.rows:
                print(f"{r['stage']:24s} {S.show(r['before']):32s} -> {S.show(r['after']):32s}"
                      + ('' if r['declared'] else '  (undeclared)') + ''.join(f'  [{nd}: {v}]' for nd, v in r['needs']))
            print('errors: ' + ('; '.join(c.errors) or 'none') + ('\nwarnings: ' + '; '.join(c.warnings) if c.warnings else '')
                  + ('\nunknown: ' + '; '.join(c.unknown) if c.unknown else ''))
        else:
            print(lab.stage_table(lab.stage_rows(a.status, a.kind, spath), a.md))
        return
    if a.cmd == 'try':
        from pk import lab
        if a.report:
            print(lab.report(a.report, spath)); return
        if not a.chains or sum(x is not None for x in (a.ns, a.ids, a.where)) != 1:
            sys.exit('pk.py try CHAIN [CHAIN ...] with one of --ns / --ids / --where (or --report NAME)')
        ints = lambda x: [int(v) for v in x.split(',') if v.strip()]
        pids = lab.parents(ns=ints(a.ns) if a.ns else None, best=a.best, window=a.window,
                           ids=ints(a.ids) if a.ids else None, where=a.where, shape=a.shape)
        if not pids:
            sys.exit('no parents')
        lab.run(a.chains, pids, a.tries, control=None if a.no_control else (a.control or lab.CONTROL), name=a.name,
                prio=a.prio, seeds=a.seeds, seeds_from=a.seeds_from, hold=a.hold, fq_timeout=a.fq_timeout, admit=a.admit, window=a.window,
                asof=a.asof, requires=[x for x in (a.requires or '').split(',') if x.strip()], replay=a.replay,
                dry=a.dry_run)
        return
    if a.cmd == 'ingest':
        from pk import ingest
        if a.fresh_pending:
            sys.exit(0 if not ingest.run_pending(store=a.store, nmax=a.nmax) else 1)
        ingest.run(store=a.store, apply=a.apply, since=a.since, fresh=not a.no_fresh, nmax=a.nmax,
                   later=a.fresh_later)
        return
    if a.cmd == 'finish' and a.dry_run:
        from pk import nearmiss
        nearmiss.finish(nearmiss.ReadOnly(spath), None, a.limit, a.stages.split(','), dry=True,
                        fnow=nearmiss.frontier_fn(spath), ids=a.ids, nm_gate=a.nm_gate)
        return
    st = Store(a.store) if a.store else Store()

    if a.cmd == 'dedupe':
        from pk import ident
        if a.apply and not a.i_discussed_this:
            sys.exit('dedupe --apply: discuss the rule with Evan first (pk/ident.py RULE), then add --i-discussed-this')
        os.makedirs(os.path.join(HERE, 'runs', 'dedup'), exist_ok=True)
        for n in a.ns:
            P = ident.plan(st, n)
            json.dump(dict(stats=P['stats'], groups={str(k): v for k, v in P['groups'].items()}, refused=P['refused']),
                      open(os.path.join(HERE, 'runs', 'dedup', f'plan_{n}.json'), 'w'))
            if a.apply:
                ident.apply(st, P)
        return
    if a.cmd == 'sink':
        from pk import sink
        if a.report:
            for c, name, ex in sink.report():
                print(f'{c:6d}  {name}  e.g. {ex}')
            return
        print(sink.run(st, runs=a.runs, dry=a.dry_run))
        return
    if a.cmd == 'credit':
        from pk import credit
        if a.rebuild:
            credit.rebuild(st)
        if a.online or a.rebuild:
            print(credit.table(st.db, a.top) if credit.ready(st.db) else 'online credit not built (pk.py credit --rebuild)')
        else:
            print(credit.fmt(credit.audit(st, a.since, tuple(a.lam)), a.top))
        return
    if a.cmd == 'yield':
        from pk import yieldrep
        R = yieldrep.report(st, a.cap)
        print(yieldrep.fmt(R, a.top))
        if a.json:
            json.dump(R, open(a.json, 'w'), indent=1)
        return
    if a.cmd == 'converge':
        from pk import converge
        if a.mark is not None:
            for i in a.mark:
                st.tag(i, converge.TAG)
            print(f'tagged {len(a.mark)} packings {converge.TAG}')
            return
        lo, hi = (int(x) for x in a.ns.split('-'))
        converge.run(st, lo, hi, converge.TOL if a.tol is None else a.tol, a.cap, not a.serial, a.dry_run, since=a.since, ids=a.ids)
        return
    if a.cmd == 'prune':
        from pk import policy, prune
        prune.report(st, policy.load(a.policy))
        return
    if a.cmd == 'sync-register':
        d = os.path.join(HERE, 'runs', 'jlevy')
        sha = sources.fetch_register(d)
        c = sources.import_register(st, f'{d}/packing', sha[:7])
        st.set_sync('register.sha', sha)
        print(f'register {sha[:7]}: {c["rows"]} frontier rows, {c["witnesses"]} witnesses ({c["new"]} new packings); '
              f'failed {c["failed"][:5]}')
    elif a.cmd == 'sync-kingbird':
        from pk import kingbird
        if a.snapshot:
            recs = kingbird.parse_snapshot(a.snapshot)
            kingbird.import_snapshot(st, a.snapshot, recs)
        else:
            kingbird.sync(st, a.date, a.all)
    elif a.cmd == 'sync-issues':
        from pk import watch
        if not a.issues and not a.all:
            raise SystemExit('sync-issues: give issue numbers or --all')
        watch.run(st, apply=not a.dry, only=a.issues, everything=a.all, repos=False)
    elif a.cmd == 'repo-import':
        from pk import watch as W
        W.full_import(st, a.repo, a.commit, a.max_n, a.batch_mb << 20, a.apply)
    elif a.cmd == 'watch':
        from pk import watch
        watch.run(st, apply=a.apply, max_commits=a.max_commits)
    elif a.cmd == 'import':
        print(sources.import_paths(st, a.paths, a.source, a.finder, a.ref, a.kind, a.status, tol=a.tol, parent=a.parent))
    elif a.cmd == 'relink':
        for d in a.dirs:
            print(d, sources.relink(st, d, a.source))
    elif a.cmd == 'import-run':
        runs = sorted({os.path.dirname(os.path.abspath(f)) for r in a.runs for f in
                       ([f'{r}/archive.jsonl'] if os.path.exists(f'{r}/archive.jsonl') else
                        glob.glob(f'{r}/**/archive.jsonl', recursive=True))})
        print(f'{len(runs)} archives')
        print(sources.import_runs(st, runs, below=a.below, below_k=a.below_k))
    elif a.cmd == 'import-finals':
        print(sources.import_finals(st, a.n))
    elif a.cmd == 'frontier':
        F = st.frontier(); R = st.frontier(pending=False)
        ns = a.ns or sorted(n for n in F if a.lo <= n <= a.hi)
        print(f'{"n":>4} {"best known":>16} {"by":24} {"register":>16} {"ours (store)":>16} {"gap":>9}  sub-k nongrid')
        for n in ns:
            f, r = F.get(n), R.get(n)
            if f is None:
                continue
            if a.pending_only and f['pending'] == 0:
                continue
            ours = st.query(n=n, source='run:%', limit=1)
            k = math.ceil(math.sqrt(n) - 1e-12)
            nsub = st.db.execute("SELECT count(*) FROM packing WHERE n=? AND s<? AND grid=0 AND status!='infeasible'",
                                 (n, k)).fetchone()[0]
            o = ours[0]['s'] if ours else None
            print(f'{n:4d} {f["s"]:16.12f} {(f["finder"] or "")[:16] + ("*" if f["pending"] else ""):24s} '
                  f'{r["s"] if r else float("nan"):16.12f} {o if o else float("nan"):16.12f} '
                  f'{(o - f["s"]) if o else float("nan"):+9.2e}  {nsub}')
        print('* = pending (open issue)')
    elif a.cmd == 'ls':
        F = st.frontier().get(a.n)
        for r in st.query(n=a.n, below=a.below, source=a.source, tag=a.tag, status=a.status, nongrid=a.nongrid,
                          limit=a.limit):
            print(fmt_row(r, F['s'] if F else None))
    elif a.cmd == 'get':
        p = resolve(st, a.ref, source=a.source)
        if a.o:
            p.write(a.o, a.fmt); print(f'wrote {a.o}: n={p.n} s={p.s!r} (id {p.meta["id"]})', file=sys.stderr)
        else:
            sys.stdout.write(p.text(a.fmt))
    elif a.cmd == 'info':
        p = resolve(st, a.ref)
        pid = p.meta['id']
        print(fmt_row(st.query(n=p.n, order='id')[0] if False else
                      next(r for r in st.query(n=p.n, limit=None, feasible=False) if r['id'] == pid)))
        for s in st.sightings(pid):
            print(f'   seen: {s["source"]} [{s["finder"]}] ref={s["ref"]} kind={s["kind"]} {s["added"]}')
        chain, q = [], p.meta['parent']
        while q is not None and len(chain) < 50:
            r = st.db.execute('SELECT id, s, parent FROM packing WHERE id=?', (q,)).fetchone()
            chain.append(f'{r["id"]}({r["s"]:.9f})'); q = r['parent']
        if chain:
            print('   parents:', ' <- '.join(chain))
    elif a.cmd == 'lineage':
        from pk import lineage as LG
        if a.backfill:
            LG.backfill(st, apply=a.apply)
        else:
            steps = LG.walk(st.db, resolve(st, a.ref).meta['id'], depth=a.depth)
            if a.json:
                near, pubs = LG.credit(steps)
                print(json.dumps(dict(steps=steps, credit_start=near and near['id'], public=[s['id'] for s in pubs]), indent=1))
            else:
                print(LG.fmt(st.db, steps, with_donors=not a.no_donors))
    elif a.cmd == 'tag':
        st.tag(a.id, *([] if a.rm else a.tags), remove=a.tags if a.rm else ())
    elif a.cmd == 'export':
        os.makedirs(a.dir, exist_ok=True)
        for n in a.ns:
            p = st.best(n, source=a.source)
            if p is not None:
                p.write(f'{a.dir}/n-{n}.txt', a.fmt); print(f'{n} {p.s:.12f} id {p.meta["id"]}')
    elif a.cmd == 'nearmiss':
        from pk import nearmiss
        if a.action == 'requeue':
            for i in a.ids:
                nearmiss.set_status(st, i, 'queued')
        else:
            fnow = nearmiss.frontier_fn(spath)
            k1 = nearmiss.enqueue(st, nearmiss.from_outputs(st, a.dirs, fnow, a.thr, a.nmax, a.per_n),
                                  note='tag --from') if a.dirs else 0
            k2 = 0 if a.no_scan else nearmiss.enqueue(
                st, nearmiss.scan(st.db, fnow, a.thr, nmax=a.nmax, ns=a.ns, per_n=a.per_n,
                                  include_public=a.include_public, min_gap=a.min_gap), note='tag scan')
            print(f'queued {k1} from output dirs, {k2} from the store scan')
    elif a.cmd == 'finish':
        from pk import nearmiss
        import datetime, scratch
        scratch.scope('finish')
        out = a.out or os.path.join(HERE, 'runs', 'finish', datetime.datetime.now().strftime('%Y%m%dT%H%M%S'))
        R = nearmiss.finish(st, out, a.limit, a.stages.split(','), a.candidate,
                            fnow=nearmiss.frontier_fn(spath), ids=a.ids, nm_gate=a.nm_gate)
        print(f"{len(R)} items: {sum(1 for r in R if r.get('candidate'))} below the frontier, "
              f"{sum(1 for r in R if r.get('err'))} failed; log {out}/finish.jsonl")
    st.close()


if __name__ == '__main__':
    main()
