#!/usr/bin/env python3
"""Merge jlevy/squares' register lower bounds into data/lower_bounds.json (n = 1..324).

For every n the register's case file (packing/frontier/n-NNN.md in the store's sparse clone search/packer/runs/jlevy)
has a `verified_lower_bound` (replayed there) and a `reported_lower_bound` (its author's claim).  When either is a value
the table lacks (1e-9), a history entry is added, with the provenance the register gives:
  who       the lane's `proved_by`; else the people the register names (`proved_by` of a reported lane, any n) for
            the source key of the lane's evidence, or KEY_PEOPLE below; else the reported lane's `proved_by` when the
            two values agree
  source    our `sources` key for those people (PEOPLE below; new keys are added to `sources`)
  date      the register source's `source_date` (source-coverage.yaml), else the result's `attribution.published`
  url       the jlevy/squares issue the register's source names, else the register case page
  note      the bound's kind, the register's title for the source, its T-numbers and evidence ids
  status    'preprint' (2026, unrefereed, as for the other 2026 entries) with `register: 'verified'` for the verified
            lane, `reported: true` for a reported lane that no one else has replayed (never `best`)
A verified value counts as present when an entry with that value already counts as a floor (not reported, claimed,
gap or awaiting); one that matches an `awaiting` entry of the same source (our s(k^2-4) = k, T-081) is only reported.  A reported lane at or below the verified one adds nothing and is
skipped.  A bound above the register's best upper bound (+1e-9) is not entered.  An unknown name is not entered
either: add it to PEOPLE (and to data/people.yaml) and re-run.

`best` is then recomputed with tools/lower_bounds_324.best_of, the rule used for the whole table, and replaced only
where the new value is larger: a hand-chosen `best` among ties stays.  Nothing is deleted or lowered.  The register
already carries bounds down from smaller n where its sources do (s(n) is nondecreasing); this tool does not add any.

Idempotent.  Run from site/, after tools/lower_bounds_324.py (which rewrites n = 101..324 and drops these entries):
  python3 tools/lower_bounds_register.py [--dry-run]
"""
import argparse, datetime, json, math, os, re, sys
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lower_bounds_324 import best_of, register, REG, P  # noqa: E402

CASE = 'https://jlevy.github.io/squares/cases/{n}.html'
ISSUE = 'https://github.com/jlevy/squares/issues/{i}'

# register name (as in `proved_by`) -> our source key.  The register writes "Hiroaki Hosono (wand125)" and
# "Marc Leonard Overbeck (Kleddamag)", so those names go to the existing keys.
PEOPLE = {
    'Hosono': 'wand125_2026', 'wand125': 'wand125_2026',
    'Overbeck': 'Kleddamag2026',
    'Evan Daniel': 'EvanDaniel2026',
    'de Winter': 'deWinter2026',
    'Khalili, Gharabaghi': 'KhaliliGharabaghi2026',
    'Greff': 'Greff2026',
    'wlo2': 'wlo2_2026',
    'Michael Lingzhi Li': 'Li2026',
    'Mira Cult': 'MiraCult2026',
    'Jatloe, Gurevitch, Lewis, Ahmed': 'Jatloe2026',
    'unnir': 'unnir2026',
    'Jiahao He': 'He2026',
}
# New `sources` entries (full names as the register's titles give them).
NEW_SOURCES = {
    'deWinter2026': 'Joost de Winter',
    'KhaliliGharabaghi2026': 'Mohsen Khalili, Sara Gharabaghi',
    'Greff2026': 'Benjamin Greff (bengreff)',
    'wlo2_2026': 'wlo2 (GitHub user)',
    'Li2026': 'Michael Lingzhi Li',
    'MiraCult2026': 'Mira Cult',
    'Jatloe2026': 'Jatloe, Gurevitch, Lewis, Ahmed',
    'unnir2026': 'unnir (Numaro)',
    'He2026': 'Jiahao He (Grotex)',
}
# register source keys whose bound no `proved_by` field names; who, from the register's title for the source
KEY_PEOPLE = {
    '[unnir s12 2026-11-08]': ['unnir'],                          # "unnir's 4,996-point weighted cover ..."
    '[He derived lower bounds 2026-11-28]': ['Jiahao He'],        # "Jiahao He's eight derived rational lower bounds"
    '[wand125 linear n145 2026-10-13]': ['wand125'],              # wand125/square-packing certificate for n = 145
    '[Li n26 response 2026-12-11]': ['Michael Lingzhi Li'],       # Li's board 1113/200, replayed as T-391
    '[de Winter n31 wall extension 1177 2026-12-09]': ['de Winter'],  # "Joost de Winter's ... s(31) > 11956481/2000000"
    '[wlo2 n31 lower bound 2026-11-26]': ['wlo2'],
    '[wand125 fine-net n28 n30 2026-10-10]': ['Hosono'],          # "Hosono reported n28 fine-net lower bound"
}
TOL = 1e-9


def load_register():
    F = lambda f: yaml.safe_load(open(os.path.join(REG, f)))
    E = {e['id']: e for e in F('evidence.yaml')['evidence']}
    SC = {}
    for s in F('source-coverage.yaml')['sources']:
        SC.setdefault(s.get('source_key'), s)
    T = {}
    for t in F('results.yaml')['results']:
        for e in t.get('evidence') or []:
            T.setdefault(e, []).append(t)
    return E, SC, T


def fval(x):
    return None if x is None else float(x)


def upper(R):
    u = [fval((R.get(k) or {}).get('value')) for k in ('verified_upper_bound', 'reported_upper_bound')]
    u = [x for x in u if x is not None]
    return min(u) if u else math.inf


def counts(h):
    return h['status'] in ('proved', 'preprint') and not h.get('reported') and not h.get('awaiting')


def issue_of(srcs, ev):
    for s in srcs:
        m = re.search(r'\bissue ?#?(\d+)', s.get('title') or '') or re.search(r'jlevy/squares#(\d+)|\bissue #(\d+)', s.get('notes') or '')
        if m:
            return int(m.group(1) or m.group(2))
    for e in ev:
        m = re.search(r'jlevy/squares#(\d+)', e.get('limitations') or '')
        if m:
            return int(m.group(1))
    return None


def build_entry(n, lane, b, R, E, SC, T, key_people, log):
    v = fval(b['value'])
    ev = [E[i] for i in b.get('evidence') or [] if i in E]
    skeys = list(dict.fromkeys(e.get('source_key') for e in ev if e.get('source_key')))
    srcs = [SC[k] for k in skeys if k in SC]
    rep = R.get('reported_lower_bound') or {}
    who = b.get('proved_by')
    if not who:   # the people behind the lane's own evidence (at n = 96 the verified 10 is Greff's s(95), not T-081)
        cands = [key_people[k] for k in skeys if k in key_people]
        if len(cands) > 1:   # several sources replayed together: the one whose title states this bound
            ef = b.get('exact_form') or ''
            pick = [key_people[k] for k in skeys if k in key_people and ef and ef in (SC.get(k, {}).get('title') or '')]
            cands = pick or cands
        who = cands[0] if cands else None
    if not who and rep.get('value') is not None and abs(fval(rep['value']) - v) < TOL:
        who = rep.get('proved_by')
    if not who:
        log['unattributed'].append((n, lane, v, skeys))
        return None
    srcs = [SC[k] for k in skeys if k in SC and key_people.get(k) == who] or srcs   # the chosen people's sources
    name = ', '.join(who)
    src = PEOPLE.get(name)
    if not src:
        log['unknown'].append((n, lane, v, name, skeys))
        return None
    date = next((str(s['source_date']) for s in srcs if s.get('source_date')), None)
    tids = sorted({t['id'] for e in ev for t in T.get(e['id'], [])}, key=lambda t: int(t[2:]))
    if not date:
        date = next((str(t['attribution']['published']) for e in ev for t in T.get(e['id'], [])
                     if (t.get('attribution') or {}).get('published')), None)
    year = int(date[:4]) if date else b.get('proved_year') or rep.get('proved_year')
    iss = issue_of(srcs, ev)
    kind = b.get('kind') or (rep.get('kind') if rep.get('value') is not None and abs(fval(rep['value']) - v) < TOL else None)
    parts = [f'{kind} lower bound' if kind else 'lower bound']
    parts += [s['title'].strip() for s in srcs[:1] if s.get('title')]
    reg = ('jlevy/squares register: verified' if lane == 'verified' else
           'jlevy/squares register: reported by its author, not replayed there')
    if tids:
        reg += ' (' + ', '.join(tids) + ')'
    parts.append(reg + '; evidence ' + ', '.join(b.get('evidence') or []))
    h = {'value': v, 'exact_form': b.get('exact_form'), 'source': src, 'year': year,
         'status': 'preprint' if (year or 2026) >= 2026 else 'proved',
         'url': ISSUE.format(i=iss) if iss else CASE.format(n=n), 'date': date, 'note': '; '.join(parts)}
    if lane == 'verified':
        h['register'] = 'verified'
    else:
        h['reported'] = True
    h['added_by'] = 'lower_bounds_register.py'
    h['_owner'] = srcs[0].get('url') if srcs else None
    return h


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--dry-run', action='store_true', help='report, write nothing')
    a = ap.parse_args()
    raw = open(P).read()
    L = json.loads(raw)
    E, SC, T = load_register()
    Rs = {n: register(n) for n in range(1, 325)}
    key_people = dict(KEY_PEOPLE)
    for R in Rs.values():   # the register's own attribution of a source key, wherever a reported lane gives it
        r = R.get('reported_lower_bound') or {}
        for i in r.get('evidence') or []:
            k = (E.get(i) or {}).get('source_key')
            if k and r.get('proved_by'):
                key_people.setdefault(k, r['proved_by'])
    log = {'unattributed': [], 'unknown': [], 'above_upper': [], 'added': [], 'best': [], 'awaiting': []}
    owners = {}
    for n in range(1, 325):
        e, R = L[str(n)], Rs[n]
        H = e['history']
        ub = upper(R)
        ver = R.get('verified_lower_bound') or {}
        vv = fval(ver.get('value'))
        for lane in ('verified', 'reported'):
            b = R.get(lane + '_lower_bound') or {}
            v = fval(b.get('value'))
            if v is None:
                continue
            same = [h for h in H + [e['best']] if abs(h['value'] - v) < TOL]
            if lane == 'reported':
                if same or (vv is not None and v <= vv + TOL):
                    continue
            else:
                if any(counts(h) for h in same):
                    continue
                aw = [h for h in same if h.get('awaiting')]
            h = build_entry(n, lane, b, R, E, SC, T, key_people, log)
            if h is None:
                continue
            if lane == 'verified' and any(x['source'] == h['source'] for x in aw):
                # the register verifies our awaiting entry itself: report it, leave the awaiting logic alone
                log['awaiting'].append((n, v, h['note']))
                continue
            if v > ub + TOL:
                log['above_upper'].append((n, lane, v, ub, h['source']))
                continue
            owners.setdefault(h['source'], set()).add(h.pop('_owner'))
            H.append(h)
            log['added'].append((n, lane, v, h['source']))
        nb = best_of(H)
        if nb['value'] > e['best']['value'] + 1e-12:
            log['best'].append((n, e['best']['value'], nb['value'], nb['source']))
            e['best'] = nb
    for h in (x for k in L if k.isdigit() for x in L[k]['history'] + [L[k]['best']]):
        h.pop('_owner', None)
    S = L['sources']
    for k, au in NEW_SOURCES.items():
        if k in S or k not in owners:
            continue
        own = {re.sub(r'^(https://github\.com/[^/]+)/.*$', r'\1', u) for u in owners[k] if u}
        own.discard('https://github.com/jlevy')   # a source the register keeps in its own repository
        S[k] = {'authors': au, 'title': 'lower-bound certificates and proofs reported on jlevy/squares',
                'venue': 'GitHub repository, replayed on the jlevy/squares register where marked (computer-assisted, unrefereed)',
                'year': 2026, 'url': own.pop() if len(own) == 1 else None}
    m = L['meta']
    if log['added'] or log['best']:
        m['updated'] = datetime.date.today().isoformat()
    m['register_merge'] = ('Register bounds merged by tools/lower_bounds_register.py from jlevy/squares\' case files '
                           '(verified and reported lower bounds, with their sources; store clone).  See '
                           'notes/lower-bounds-notes.md, 2026-12-13.')
    for k in ('added', 'best'):
        print(f'{k}: {len(log[k])}')
    for k in ('unattributed', 'unknown', 'above_upper', 'awaiting'):
        print(f'{k}: {len(log[k])}')
        for x in log[k]:
            print('  ', x)
    print('best raised at n =', ' '.join(str(x[0]) for x in log['best']))
    if not a.dry_run and (log['added'] or log['best']):
        L['meta'] = m
        open(P, 'w').write(json.dumps(L, indent=1, ensure_ascii=False) + ('\n' if raw.endswith('\n') else ''))
        print('wrote', P)
    return 0


if __name__ == '__main__':
    sys.exit(main())
