# landscape: data for the s(110) landscape page (`site/www/landscape110.html`)

Moved back from `archive/2026-11/landscape/` on 2026-12-19 for the page's census v3 refresh, with the tour tools
restored from tag `pre-arch-2026-10` (`build.py`, `morph.py`, `layout.py`, `sweep_sep.py`, `tour2_prep.py`,
`settle.py`; the study tools of October stay in that tag).  Run everything from `search/packer/` after
`source activate.sh`; outputs go to `runs/landscape110/` (gitignored).

| file | what |
|---|---|
| `mapdata.py` | census minima (store `minimum` table, certified, below 11; `--extra FILE`: further numerically verified minima), junction-aware role counts, all-pairs fingerprint distance, display orientation -> `MAP/minima.json`, `MAP/fpD.npy` |
| `layout.py` | UMAP map layout (`./landscape/mapenv.sh python3 landscape/layout.py MAP`; nix python with umap-learn) -> `MAP/layout.json` |
| `morph.py`, `build.py` | square matching, the feasible LP walk between two minima, barrier bisection, tour (v1 / v2; `build.py` uses `jobpool`) |
| `tour3.py` | v3 detour through the turned-V minima (pool units via `pk.tasks.Executor`) |
| `forces.py`, `settle.py` | contact-force figure; settling runs |
| `export.py` | one JSON for the page: `site/www/data/landscape110.json` |
| `maps.py`, `render.py`, `mock_template.html`, `tour2_prep.py`, `sweep_sep.py` | October map studies / tour v2 preparation (kept for the v2 build) |

## v2 (2026-10-15, 1,076 certified minima)

    python3 landscape/mapdata.py && ./landscape/mapenv.sh python3 landscape/layout.py && python3 landscape/export.py

Tour v2 is `runs/landscape110/tour2/{reps,cycle}.json` (`tour2_prep.py`, `build.py barrier | cycle`).

## v3 (2026-12-19, 1,294 minima: 1,086 certified + 208 numerically verified)

    python3 landscape/mapdata.py --out runs/landscape110/v3/map --extra runs/landscape110/v3/extra.json
    ./landscape/mapenv.sh python3 landscape/layout.py runs/landscape110/v3/map         # seed 1 of 0-4 (fill rule)
    python3 landscape/tour3.py prep && python3 landscape/tour3.py barrier && python3 landscape/tour3.py cycle
    python3 landscape/export.py --map runs/landscape110/v3/map --tour3

`runs/landscape110/v3/extra.json` lists the minima found from late November on that have not been through the exact
solver: side, full-precision coordinates (the deterministic polish's fixed point), store id where the store has a row.
It is written from the census reference of the search tooling (not in this repo); the census rule is on the page
("Distinct").  The v2 tour (50 legs) is kept unchanged; v3 inserts the detour where the v2 tour reaches the detour's
bridge stop.  Examples for the page's Section 2: `export.py` `EXAMPLES`.

## v3, deduplicated (2026-12-20, 1,228 minima: 1,225 certified + 3 numerically verified)

    python3 landscape/mapdata.py --out runs/landscape110/v3d/map --extra runs/landscape110/v3d/extra.json
    ./landscape/mapenv.sh python3 landscape/layout.py runs/landscape110/v3d/map        # seed 4 of 0-4 (fill rule)
    python3 landscape/export.py --map runs/landscape110/v3d/map --tour3 --index-map runs/landscape110/v3d/index_map.json

The 208 numerically verified minima of v3 went through `search/exact/exactsolve.py`, and those that are not local
minima through `search/exact/pipeline.py` (descent, solve again); a minimum is its exact side (`pk/identity.py`).
`v3d/extra.json` entries carry `cls` (certified / weak) and the solver's `status` (flat-motion count); the census rule
and counts are on the page ("Census", "Distinct").  The tour (v2 + v3 detour) is unchanged: `index_map.json` maps each
v3 census index to the minimum it is now (two detour stops are one minimum; one stop is a non-minimum point that
descends to a nearby one); `export.py` keeps the first stop's coordinates for a shared minimum.

## v4 (2026-12-23, 1,421 minima: 1,411 certified + 10 numerically verified)

    python3 landscape/mapdata.py --out runs/landscape110/v4/map --extra runs/landscape110/v4/extra.json --root 10.99678339663
    ./landscape/mapenv.sh python3 landscape/layout.py runs/landscape110/v4/map         # seeds 0-4 (fill rule)
    python3 landscape/export.py --map runs/landscape110/v4/map --tour3 --index-map runs/landscape110/v4/index_map.json \
        --forces-of 10.99456612750 runs/landscape110/v4/exact/x000

Adds Joost de Winter's record packing (jlevy/squares #1372, 10.9945661275) and every other packing below 11 in the store
that the census had not settled, through the same steps and the same identity rule as 2026-12-20; `v4/extra.json` is
v3d's list plus the new minima.  `--root` keeps the display orientation (and so the unchanged tours) tied to the best
mirrored V, no longer the smallest side; `--forces-of` adds the record's contact-force figure (it is no tour stop).
The tours are those of v2 / v3 and do not visit the record.
