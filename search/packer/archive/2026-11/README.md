# Code archive, 2026-11

**A path that no longer exists: look under `archive/2026-11/<same path>`** (relative to `search/packer/`, so
`core/bend174.py` is now `archive/2026-11/core/bend174.py`).  Notes written before the move still cite the old paths;
they are not rewritten.

Moved with `git mv` (history follows with `git log --follow`).  Tag before the first move: `pre-archive-2026-11-17`
(local).  Criterion: no live entry point, test or tool imports, runs or names the file; checked file by file before each
move, and the packer's test suite and a plugin-load check passed after each batch.

Nothing here is imported by the packer and nothing here is on `sys.path`.  To re-run an archived script, run it from its
archive path and expect to fix its imports.

| batch | date | what moved |
|---|---|---|
| B1 | 2026-11-17 | `deprecated/` (`benchkit.py`, README), `img2packing.py`, `import_ext.py`, `ipenv.sh`, `mkcert.py`, `relax.py`, `site2txt.py`, `txt2site.py`, `core/{altshape,bend174,stripslack}.py`, `landscape/{export.py,mapenv.sh,mock_template.html}`, `analysis/same_minimum.py` |
| B4 | 2026-11-17 | `census_exact.py`, `fqreplay.py`, `nlpdesc.py`, `trial.py`, `landscape/{forces,mapdata,maps,render}.py`, `pk/{battery,bridging,corpus,effort,parents,rediscovery,screen,umbrella}.py`, `shove/{fill_resolve,island}.py`.  Kept: `core/coremap.py` (`pk/ident.py` imports `D4` from it) and `triangle1000.py` (the documented poster command) |
| back | 2026-12-19 | `landscape/*` moved back to `search/packer/landscape/` (live again: s(110) page census v3) |
