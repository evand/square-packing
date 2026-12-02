"""Seeds (12-02): one source of fresh seeds, so that nothing reuses a seed by accident.

Rule: an entry point that draws at random takes a seed argument whose default is None = fresh (`resolve`), draws it
once at the top, records the seed it used with its outputs (plan file, command line, move-log params, unit log), and
passes the concrete integer down.  Whatever needs repeatability (unit tests, a paired comparison against an earlier
run, a replay) names its seed.  `pk.py try` refuses units that would replay a logged draw (pk/lab.py `replays`).

  from pk import seeds
  base, drawn = seeds.resolve(args.seed)      # None -> a fresh seed from OS entropy
  sub = seeds.derive(base, 'round', 3)        # a stable sub-seed (same base and parts, same value)

Fresh seeds come from the OS (secrets / os.urandom), not from time or pid: units started in the same millisecond
must not collide.  The range 1 .. 2^31 - 1 fits every command line and the fq binary's --seed.
"""
from __future__ import annotations
import hashlib, secrets

MAX = 2 ** 31 - 1


def fresh() -> int:
    """a fresh seed in 1 .. MAX from OS entropy"""
    return secrets.randbelow(MAX) + 1


def resolve(seed) -> tuple[int, bool]:
    """seed or None -> (the seed to use, drawn now?)"""
    return (fresh(), True) if seed is None else (int(seed), False)


def derive(base, *parts) -> int:
    """a stable sub-seed in 1 .. MAX of base and parts (sha256 of their repr; independent of PYTHONHASHSEED)"""
    h = hashlib.sha256(repr((int(base),) + tuple(parts)).encode()).digest()
    return int.from_bytes(h[:8], 'big') % MAX + 1
