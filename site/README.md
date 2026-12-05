# Square Packing Atlas

A static site about the problem *how small a square can hold n unit squares?* (`s(n)`): the record
packings, what can be said about them (angles, contacts, free squares, gaps, symmetry), how the
records changed over time, the proven lower bounds, and how the few exact results are proved.

The record packings for n ≤ 324 are drawn from our certified, display-regularized copies
(`../search/regularize/lists/`, REGULARIZE.md): one per n, the best known packing at its side.  That copy replaces the
drawing it was made from everywhere the packing appears, also in the history once it is beaten (`import_lists.py`:
the timeline entry points at `best-N`, the source is marked `dup_of`; Explore links it from the source line).  Everything else
(older records, alternatives, n > 324) is parsed from David Ellsworth's SVG catalogue, at the precision each file gives
(exact constants for most; decimals for the ~60 numerically optimised packings, flagged as numeric contacts)
(https://kingbird.myphotos.cc/packing/squares_in_squares.html, continuing Erich Friedman's survey); attributions and
dates for those are quoted from his wording.  Records newer than the catalogue are credited to their first public
posting (`data/records2026.json`, `tools/provenance.py`).  See `www/sources.html` §1.

## Layout

| path | what |
|---|---|
| `www/` | the site: `index.html` (overview grid), `explore.html` (one packing, analysed), `compare.html` (history + morph), `bounds.html`, `proofs.html`, `problems.html` (open problems and conjectures; its working list is `s12/search/WISHLIST.md`), `sources.html`; static JSON under `www/data/` |
| `www/frontier.html`, `www/js/frontier.js` | the frontier map n = 2..1024: best publicly available packing per n against the best claimed side (canvas, pan / zoom).  Data `www/data/frontier.json` + `frontier.bin`, generated from the packing store and the claimed-side list by a builder outside this repo (committed; rebuilt by hand) |
| `tools/parse_svg.py` | independent parser for Ellsworth's SVG dialect → exact squares (mpmath, 50 digits) |
| `tools/analysis.py` | contacts (exact-checked), first-order rigidity LP + nonlinear verification, sampled free regions, symmetry, angle groups |
| `tools/parse_all.py`, `tools/export.py`, `tools/timeline.py`, `tools/scrape_pages.py` | the pipeline, see `build.sh` |
| `tools/import_lists.py` | the record drawings from `search/regularize/lists` (+ alternates, 2026 history steps): `www/data/p/{best,alt,step}-*.json`, adds them to `index.json` / `timeline.json` |
| `tools/provenance.py` | who posted each record newer than the catalogue, and when (packing store + register clone) → `data/records2026.json` |
| `data/` | `lower_bounds.json` (curated, cited), `records2026.json` (generated, committed: needs the local packing store).  The fetched pages/SVGs and intermediate JSON are not committed; `build.sh` regenerates them |
| `notes/` | research notes: prior work, lower-bound sourcing |

## Build

```sh
./build.sh all        # fetch (polite, ~5 min), scrape, parse (~20 min), export (analysis), timeline, bounds, lists
./build.sh provenance # after `pk.py sync-register` / `watch --apply` and a new lists/best.json; then ./build.sh lists
python3 -m http.server -d www 8765
```

`build.sh export` is incremental (skips packings already exported); `tools/export.py --force` redoes all.

A fresh clone has only the exported `www/data/`, which is enough to serve the site; rebuilding it
needs `./build.sh fetch` first.  GitHub Pages deploys from `.github/workflows/pages.yml` at the
repository root: `site/www/` becomes the site root and `docs/` becomes `/s12/`, `/s13/`, … (see `.github/workflows/pages.yml`).

## Conventions

* Frames are y-up with the container at `[0, s]²`; angles are `θ mod 90` in degrees.
* Contacts closer than 1e-8 are contacts; those with a 50-digit gap above 1e-20 are flagged as
  numeric (the packing was not analytically optimised).
* Gaps (`analysis.near_misses`) are reported up to `NEAR_MAX = 0.25` — a quarter of a square's side.
  Explore lists the 12 smallest.
* "Free" = the square can move on its own; "moves with neighbours" = a verified finite collective
  motion; "wedged" = the linearised contacts allow a motion but the nonlinear projection found none;
  everything else is jammed (rigorous: the LP with corner–corner contacts dropped is a relaxation).
* A free square's `region` records *how* it is free, as `kind`:
  - `region` — a genuine 2-D patch of translations, drawn from the sampled mask;
  - `slide` — the feasible translations are a **segment**: the square is wedged between parallel
    faces and slides along a channel of exactly zero width. Such a set almost never meets a node of
    the sampling grid, so it is found by line searches along every edge direction of the square and
    its neighbours (`_slide_dirs` / `_slide_scan`), not by the grid. `region.slide` gives the unit
    direction and the length; the site draws the far end as a ghost outline.
  - `turn` — it cannot translate at all but can rotate on the spot.
  `dx` / `dy` are exact line-search reaches, not grid-quantised bounds.

## Checks

* Ellsworth's rigid page lists 18 packings he calls rigid and 12 he calls not rigid or only
  semi-rigid; our independent first-order analysis agrees on all 30 (`index.json` → `checks`, shown
  on Sources and per packing on Explore).
* Parsed square counts match the filename for all 530 SVGs; two files that are not valid packings
  (an optimiser start configuration and a file named `__invalid`) are flagged and skipped.
* Contacts: `exact` is decided at 50 digits from the SVG's own constants; packings drawn with
  truncated constants (e.g. `square-41_r4`, ~8 digits) show as "numeric contacts".
