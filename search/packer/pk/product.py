"""Chain families as products (11-29): state a family of chains once, as slots with named alternatives, and get its
arms from it instead of writing (and copying) each chain string by hand.

A family is an ordered list of slots; each slot has named alternatives, a chain fragment ('' or None: the slot is left
out) with an optional weight, in the shape of pk/level.yaml's slots (`{alt: fragment}` or `{alt: {stage: fragment,
p: weight}}`).  Its arms are the product of one alternative per slot, filtered by the declared facts
(stages.check_chain from the family's start: a hard need unmet, a no-op stage (soft need unmet) or an end state other
than `end` drops the arm), each named by its alternatives joined with '.' (stable: the names do not depend on which
other alternatives exist).  Weights (default 1) multiply across slots and are renormalised over the arms that pass,
so draw(rng) returns one arm with its propensity, the quantity a randomised design logs (pk/level.py draw_slot is the
per-slot precedent; here the draw is over whole arms because the type filter couples the slots).

  F = Family('drop', [('edit', {'drop': 'shrink.drop', 'none': ''}),
                      ('tail', {'r15': 'relax.round.15c.p5', 'polish': 'relax.polish'})], dn=-1)
  F.chain(edit='drop', tail='r15')                  -> 'shrink.drop | relax.round.15c.p5'
  F.arms()                                          -> {'drop.r15': ..., 'drop.polish': ...}  ('none.*' dropped: the
                                                       count stays above ctx n, so the end check fails)
  F.fragment('tail', 'polish')                      -> 'relax.polish'
  F.draw(random.Random(1))                          -> dict(arm, chain, prop, choice)

Plugins register their families in FAMILIES (register()); `pk.py stages --slot X` reads them with the move log.
"""
from __future__ import annotations
import itertools

FAMILIES: dict = {}


def register(fam):
    FAMILIES[fam.name] = fam
    return fam


class Family:
    def __init__(self, name, slots, dn=0, start=None, end=('count', 'F'), sep=' | '):
        """slots: [(slot name, {alternative: fragment | dict(stage=fragment, p=weight)})]; dn: the chain's ctx n minus
        the parent's (sets the start facts); start: facts dict (default: a store parent at that dn); end: facts the
        last stage must leave (None: no end check)"""
        self.name, self.dn, self.end, self.sep = name, dn, end, sep
        self.slots = []
        for sname, alts in slots:
            A = {}
            for a, v in alts.items():
                assert '.' not in a, (name, sname, a, 'alternative names may not contain "."')
                frag, w = (v.get('stage'), float(v.get('p', 1.0))) if isinstance(v, dict) else (v, 1.0)
                A[a] = (frag or '', w)
            self.slots.append((sname, A))
        self._start = start

    # ------------------------------------------------------------------ strings
    def fragment(self, slot, alt):
        return dict(self.slots)[slot][alt][0]

    def chain(self, **choice):
        """the chain for one alternative per named slot; a slot not named is left out (a prefix such as an edit without
        its relax); unknown slot names raise"""
        unknown = set(choice) - {s for s, _ in self.slots}
        if unknown:
            raise KeyError(f'{self.name}: no slot {sorted(unknown)}')
        parts = [A[choice[s]][0] for s, A in self.slots if s in choice]
        return self.sep.join(p for p in parts if p)

    # ------------------------------------------------------------------ arms
    def start(self):
        from . import stages as S
        if self._start is not None:
            return self._start
        return dict(S.PARENT, count='count' if self.dn == 0 else 'deficit' if self.dn > 0 else 'surplus')

    def verdict(self, chain):
        """-> (ok, reason): the type filter on one chain"""
        from . import stages as S
        if not chain:
            return False, 'empty chain'
        c = S.check_chain(chain, None, self.start())
        if c.errors:
            return False, c.errors[0]
        if c.warnings:
            return False, 'no-op: ' + c.warnings[0]
        for f in self.end or ():
            if S.holds(f, c.facts) is False:
                return False, f'ends {S.show(c.facts)}, not {f}'
        return True, ''

    def product(self):
        """every combination -> [(arm name, chain, weight, ok, reason)]"""
        out = []
        names = [s for s, _ in self.slots]
        for combo in itertools.product(*[list(A.items()) for _, A in self.slots]):
            arm = '.'.join(a for a, _ in combo)
            ch = self.chain(**{s: a for s, (a, _) in zip(names, combo)})
            w = 1.0
            for _, (_, wi) in combo:
                w *= wi
            ok, why = self.verdict(ch)
            out.append((arm, ch, w, ok, why))
        return out

    def arms(self, check=True):
        """{arm name: chain} over the combinations that pass the type filter (check=False: all)"""
        return {a: ch for a, ch, w, ok, _ in self.product() if ok or not check}

    def space(self):
        """[(arm, chain, propensity)] over the passing arms with weight > 0 (propensities sum to 1)"""
        P = [(a, ch, w) for a, ch, w, ok, _ in self.product() if ok and w > 0]
        Z = sum(w for _, _, w in P)
        return [(a, ch, w / Z) for a, ch, w in P]

    def draw(self, rng):
        """one arm with its propensity -> dict(arm, chain, prop, choice {slot: alternative})"""
        sp = self.space()
        u, acc = rng.random(), 0.0
        for a, ch, p in sp:
            acc += p
            if u < acc:
                break
        return dict(arm=a, chain=ch, prop=p, choice=dict(zip([s for s, _ in self.slots], a.split('.'))))

    def table(self):
        """the product as text: every combination, kept or why dropped"""
        out = [f'# family {self.name} (dn {self.dn}): ' + ' x '.join(f'{s}{{{",".join(A)}}}' for s, A in self.slots)]
        for a, ch, w, ok, why in self.product():
            out.append(f"{'+' if ok else '-'} {a:32s} {ch if ok else why}")
        return '\n'.join(out)
