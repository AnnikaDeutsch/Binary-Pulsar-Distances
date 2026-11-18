# PSRmatch (Binary-Pulsar-Distances)

## NEVER MAKE COMMITS

**Do not run `git commit` (or `git push`) in this repo under any
circumstances, even if asked to "commit" as part of a larger task or if it
seems like the natural next step after finishing work.** Annika (the user)
always makes commits herself. Stage or leave changes as working-tree edits
and let her review and commit them.

## Open to-do for Annika (check at the start of each session)

- **Literature radio proper motions for `independent_pm.csv`**: Annika is
  compiling these herself (item 2 of the to-do list in "Why Jennings' DR2
  candidates are missing from DR3" below). Remind her it's open and ask
  whether it's done; once filled, re-run `confirm_proper_motion()` on the
  saved results to update `pm_match_independent`.
- **Back up and rewrite `full_crossmatch_results.csv` with the orbital-motion
  term on** (requested 2026-11-13, deferred to the next session). Copy it to
  a backup first (e.g. `full_crossmatch_results.pre_orbital_pm.csv`), then:
  merge in `pmra_ref`/`pmdec_ref` from `read_atnf_long_with_errors()`,
  merge `fetch_atnf_binary_params()` (run in the main env, which has
  `psrqpy`), `add_orbital_pm_term()`, `confirm_proper_motion()`, then
  re-run `galactic_projections.ipynb` (which regenerates
  `dr3_gaia_ymw16.png`). Expect B1259-63 and J2032+4127 to join
  `pm_match=True` (see "Item 3: orbital-motion term in the PM test").
  Also ask Annika whether `include_orbital_pm` should default to True.

## Origin and goal

This project started as Annika Deutsch's undergraduate research project. The
core scientific idea: cross-match the **ATNF pulsar catalogue**
(https://www.atnf.csiro.au/research/pulsar/psrcat/) against **Gaia DR3**
(https://gea.esac.esa.int/archive/) to find optical companions to binary
pulsars. Matching is done first by **sky position** (propagated to the Gaia
epoch using each pulsar's proper motion) and should then be confirmed by
**proper-motion agreement** between the pulsar and the candidate Gaia source.
A confirmed match gives an optical counterpart with a Gaia parallax/distance,
which is generally better constrained than pulsar-timing or DM-based distance
estimates — the payoff is improved distance estimates for the pulsars in
question.

The project was left unfinished at the position-matching stage. It is now
being resumed with two goals, in order:

1. **Finish the original pipeline** (done — see below): add the
   proper-motion-agreement confirmation step, then use confirmed matches to
   actually produce improved distance estimates. Producing and writing up
   results across a full pulsar sample is underway: a first full run has
   been done and `galactic_projections.ipynb` now plots its real output,
   styled after Jennings et al. (2018) Figure 2 (see below) — concrete next
   steps, roughly in order of effort: (a) resolve the `mwprop` NE2001/NE2025
   blocker (see below) so the distance-comparison plot has all three DM
   models, not just YMW16; (b) a full Jennings-style Figure 1 against *all*
   independent distance methods (timing parallax, VLBI, OPD,
   photometry/association) — requires hand-compiling literature values per
   pulsar; (c) compare the confirmed-companion sample from Gaia DR2 vs. DR3
   and understand why they differ; (d) a broader/repeat run and deeper
   interpretation of individual results (e.g. J1417-4402, where parallax
   (~5.1 kpc) and gspphot (~2.5 kpc) disagree by 2x despite a "reliable"
   parallax).
2. **Generalize the framework**: rather than being hardcoded to ATNF + Gaia,
   support cross-matching *any* pulsar catalogue (adding the **MeerKAT
   Thousand Pulsar Array**) against *any* optical survey (adding
   **PanSTARRS** and **OGLE** alongside Gaia).

Also see "Why Jennings' DR2 candidates are missing from DR3" below: only
2 candidates (J0437-4715, J1023+0038) currently have an *independent*
proper-motion confirmation plus a reliable parallax, and there's an agreed
6-item to-do list there.

Two newer threads, recorded 2026-11-13 (see "Planned: Gaia DR4 re-run" and
"Idea: Hipparcos-Gaia astrometric accelerations" below): get ready to re-run
the cross-match on **Gaia DR4 as soon as it's released (2026-12-02)**, and
explore **measuring pulsar masses from the companion's Hipparcos-to-Gaia
proper-motion change**.

## Current state of the code (updated after Phase 1, 2026-09-16)

- The pipeline was rearchitected around a pandas DataFrame with named,
  unit-normalized columns instead of raw `;`/whitespace-delimited rows
  addressed by positional index. This was necessary, not just a cleanup:
  proper-motion agreement needs ATNF's PM uncertainties to survive from the
  raw catalogue export all the way to the Gaia-comparison step, and the old
  row format truncated them away partway through. It also resolved the
  Phase-0-deferred `check_binary` indexing bug by construction (no more
  competing index conventions once columns are named).
- `Binary_Pulsar_Distances/atnf.py` (new): `read_atnf_long_with_errors()`
  parses ATNF psrcat's "long with errors" export format into that DataFrame,
  including a real unit conversion for RAJ_ERR (ATNF gives it in seconds of
  time; converted to arcsec via `* 15 * cos(dec)` before comparing against
  DECJ_ERR, which ATNF already gives in arcsec) and Galactic `gl_deg`/`gb_deg`
  (derived via `astropy.coordinates.SkyCoord`, needed for DM-distance).
- `Binary_Pulsar_Distances/eliminating.py` is now: `filter_position_uncertainty`
  (real arcsec cutoff, replacing the old exponent-sign heuristic) →
  `filter_binary` → `filter_has_proper_motion` (see below) →
  `filter_in_globular` → `get_matches` (Gaia DR3 cone search per pulsar,
  carrying every ATNF column through onto each matched Gaia row) →
  `confirm_proper_motion` (flags `pm_match` via a 3-sigma
  combined-uncertainty comparison of ATNF vs. Gaia proper motion) →
  `add_gaia_distance` (inverse-parallax first; Gaia DR3's `distance_gspphot`
  only as a backup when parallax is missing/non-positive -- see "Parallax,
  not GSP-Phot" below; flags `low_parallax_significance` -- see below)
  → `add_dm_distance` (DM → distance via the `pygedm` YMW16 model).
  `matching_pipeline()` orchestrates all of the above. The old
  `check_binary`/`check_pos_uncertainty`/`check_in_globular`/raw
  `get_matches` functions were replaced outright, not kept as shims.
- `filter_has_proper_motion()`: **found via a real full-catalogue run**
  crashing on PSR J0045-7319, which has no measured ATNF proper motion at
  all. Propagating a NaN PM produces a NaN sky position, which Gaia's
  archive deterministically rejects with an HTTP 500 every time -- not
  transient, so retries just wasted time before still crashing. Turned out
  **116 of the 255 pulsars surviving the other filters** (nearly half) lack
  a measured PM, so this filter now runs before `get_matches()`
  (255 → 139 candidates actually queried). A pulsar without PM can't be
  propagated *or* PM-confirmed anyway, so this isn't a big loss of
  information -- it's information the pipeline literally can't use yet.
- `add_gaia_distance()`'s `low_parallax_significance` flag: **found in the
  first real full run's output** -- PSR J1543-5149's match had
  `parallax_over_error ≈ -0.06` (consistent with noise, not a real
  parallax), which the naive inverse-parallax fallback turned into a
  physically meaningless **-56089 pc**. Per Annika's call, these rows are
  **flagged, not dropped** (`low_parallax_significance` boolean column,
  threshold `min_parallax_significance=3.0` on
  `parallax_over_error`/computed `parallax/parallax_error`) -- kept on
  record to revisit against future Gaia data releases or other optical
  surveys, since a low-significance match now isn't necessarily wrong,
  just unconfirmable with current data.
- Removed a hardcoded special case in the old `psr_to_gaia` that forced a
  fixed 5 arcsec search radius for one specific pulsar (`J0437-4715`) with no
  documented justification — inconsistent with the "generalizable" goal, and
  callers can already pass their own `radius_arcsec`.
- `pygedm` **is verified working**, in a dedicated conda env named `pygedm`
  (`/opt/anaconda3/envs/pygedm`, currently Python 3.10). Run anything needing
  `pygedm` with `/opt/anaconda3/envs/pygedm/bin/python -m pytest
  eliminating_test.py` (that env also has the rest of `requirements.txt`).
  **This took real effort to get working and is fragile — read this before
  touching that env again:**
  - The root problem is that **this machine's Xcode Command Line Tools
    currently point at a broken/malformed SDK** (`MacOSX27.0.sdk`, referenced
    under `/Library/Developer/CommandLineTools/SDKs/`), which breaks *any*
    fresh compile of `pygedm`'s C/C++ extensions (YMW16, NE2001), regardless
    of Python version — confirmed by watching a from-source build fail
    identically on both Python 3.14 and a freshly recreated Python 3.10 env.
    This is **not** a pygedm-version or Python-version issue; earlier
    guessing that "just use Python 3.10" would fix it was wrong. The only
    reason anything works at all is that pip has a **locally cached
    prebuilt wheel** from an earlier successful compile (in
    `~/Library/Caches/pip/wheels/...pygedm-3.3.0-cp310-cp310-macosx_11_0_arm64.whl`
    — this cache is keyed to Python 3.10 specifically and is **user-level,
    not tied to any one conda env**, so it survives `conda env remove`).
    Until the system SDK is fixed, **don't run `pip install --no-binary
    pygedm` or otherwise force a rebuild** — it will fail. Stick to Python
    3.10 in this env so pip keeps reusing that cached wheel.
  - Fresh `setuptools` (>=81) drops `pkg_resources`, which `pygedm/__init__.py`
    still imports → `pip install "setuptools<81"` in that env.
  - Fresh `scipy` (>=1.14) renamed `integrate.simps` to `integrate.simpson`,
    and `pygedm`'s YMW16 wrapper still calls the old name → `pip install
    "scipy<1.14"` in that env.
  - The cached wheel's NE2001 extension (`ne21c`) links against
    `libf2c.dylib`, which isn't available anywhere on this machine (not in
    conda-forge or Homebrew) — **patched around it** by editing the
    installed `.../site-packages/pygedm/pygedm.py` to wrap `from . import
    ne2001_wrapper` in a `try/except ImportError` (falls back to `None`).
    We only ever use `method='ymw16'`, so this is fine; calling
    `dm_to_dist(..., method='ne2001')` in that env will now fail instead
    (not something we do). **This is a hand-patch to installed
    site-packages, not tracked by git or pip — it will be silently lost if
    `pygedm` is ever reinstalled/upgraded in that env**, and would need to
    be reapplied (same edit) if that happens.
  - Confirmed `pygedm.dm_to_dist(gl, gb, dm, method='ymw16')` matches my
    assumed API exactly, and `add_dm_distance()` reproduces the published
    VLBI distance to PSR J2222-0137 (267.3 pc, Guo et al. 2021) to within
    0.1 pc using its real ATNF DM — verified twice, independently, across
    the original and recreated envs.
  - The real, permanent fix would be repairing this machine's Xcode Command
    Line Tools/SDK (out of scope to do unilaterally — it's a system-wide
    change, not project-scoped); until then, treat the `pygedm` env as a
    fragile, hand-assembled artifact rather than something safely
    reproducible by just re-running `pip install -r requirements.txt`.
- Earlier prototypes/duplicates of the position-match idea (`match_gaia_to_psr.py`
  + notebook, `oldquery.ipynb`, `query.ipynb`, and the old `matching_test.py`
  suite that tested them) live in `legacy/` — see `legacy/README.md`. The
  `psrqpy`-based live-ATNF-query idea in `match_gaia_to_psr.py` may be worth
  reviving when generalizing to other catalogues; `psrqpy` was also used
  ad hoc (not as a runtime dependency) to fetch real parameters for
  `text_files_test/small_atnf_known_binary.csv` (see tests, below).
- `Binary_Pulsar_Distances/gc_names.py` + `gc_pulsars.csv` +
  `gc_pulsar_names.csv` build the globular-cluster exclusion list used by
  `filter_in_globular`.
- `galactic_projections.ipynb` was rewritten to plot the new pipeline's real
  output (`full_crossmatch_results.csv`, see the full-run section below)
  instead of the old `temp.csv`/`tempdr3.csv` DR2-vs-DR3 comparison (now
  dead; those files are untouched in the repo but no longer referenced by
  anything). Sections: galactic X-Y positions of `pm_match=True` candidates
  (excluding any with a non-positive Gaia distance, since that can't be
  placed in space -- e.g. PSR J1543-5149; local view only, no forced
  equal-aspect against the Galactic Center 8.1 kpc away -- that squashed
  the local cluster flat, so the plot just notes the GC's direction/distance
  in the title instead of plotting it), a Gaia-vs-DM distance comparison
  **styled after Figure 2 of Jennings et al. (2018)** (the direct
  predecessor to this work -- Gaia DR2 binary companions; see full-run
  section below for the arXiv link and what its figures actually show), and
  a full summary table (keeps every confirmed candidate, including the
  unplottable ones). Reference points (Solar System Barycenter) use muted
  gray with a distinct marker shape, not a data color.
  - The Gaia-vs-DM plot uses `adjustText` (new dependency, pure Python, in
    `requirements.txt`) for non-overlapping per-point pulsar-name labels
    with leader lines, matching Jennings' style; filled/open markers
    distinguish reliable vs. low-significance parallax (`low_parallax_significance`)
    within a color per DM model (`DM_METHOD_COLORS` in the notebook, echoing
    Jennings Figure 2's own green=YMW16/orange=NE2001 choice); y-error bars
    are an illustrative 25% (DM models have no real formal uncertainty),
    matching Jennings' own explicit convention, not something we invented.
  - **Only a YMW16 panel is plotted -- NE2001 and NE2025 are blocked.** See
    "NE2001/NE2025 blocked: mwprop's model switch doesn't work" below.
  - **The Gaia-vs-DM plot already shows a real, useful pattern**:
    reliable-parallax points cluster near the 1:1 line, flagged ones scatter
    well off it -- independent evidence the significance flag is catching
    real problems, not just noise.
  - **Environment note**: in this sandbox, `%matplotlib inline`'s automatic
    figure-capture hook silently produced zero output for both plotting
    cells when executed via `jupyter nbconvert --execute` (reproduced with a
    minimal 2-cell notebook, so it's not specific to this notebook's code --
    likely some interaction with `debugpy`/`ipykernel` in this environment).
    Explicit `plt.show()` at the end of each plotting cell fixed it. If
    plots ever silently vanish again when re-executing this notebook, that's
    the first thing to check.
  - To (re)run this notebook end to end from the command line:
    `python3 -m nbconvert --to notebook --execute --inplace galactic_projections.ipynb`.
  - Two explicitly-deferred future steps are noted in a "Future work" cell
    at the end of the notebook (and see the roadmap items below): (1) a full
    Jennings-style Figure 1 against *all* independent distance methods
    (timing parallax, VLBI, OPD, photometry/association), which requires
    hand-compiling literature values per pulsar -- not derivable from any
    catalog we already query; (2) comparing the confirmed-companion sample
    from Gaia DR2 vs. DR3 and understanding why they differ.

## NE2001/NE2025 blocked: `mwprop`'s model switch doesn't work

Investigated adding NE2001 and NE2025 (a just-published, much-improved
update to NE2001 -- see [NE2025: An Updated Electron Density Model for the
Galactic Interstellar Medium](https://ui.adsabs.harvard.edu/abs/2026arXiv260211838O/abstract))
distance comparisons alongside YMW16, per Jennings et al. (2018) Figure 2's
two-panel design. Found [`mwprop`](https://github.com/stella-ocker/mwprop)
(PyPI: `mwprop`, v2.0.5), which provides pure-Python `NE2001p`/`NE2025p`
implementations -- genuinely useful, since it **installs cleanly with no
compilation at all**, sidestepping this machine's broken-SDK `pygedm`
situation entirely (see below). Its API:
```python
from mwprop.nemod.NE2025 import ne2025
result = ne2025(ldeg, bdeg, dmd, ndir=1, classic=False)  # DM (pc/cc) -> distance
distance_kpc = result[1]['DIST']
```

**But its documented model-selection mechanism doesn't actually work**, at
least not the way it's documented. Both `ne2001()` and `ne2025()` are meant
to switch models via a global config file
(`mwprop/nemod/params/which_model.inp`, containing the literal string
`"NE2001"` or `"NE2025"`) that `ne_input.read_nemod_parameters()` reads.
Verified that:
- Writing the file and calling `read_nemod_parameters()` directly **does**
  correctly load genuinely different parameter dictionaries (e.g. disk
  scale height `h1` goes from `0.97` to `1.589` between the two files) --
  so the config file and its reader are not the bug.
- But calling `ne2025()` (or `ne2001()`) after toggling the file -- tried
  both an in-process reload and **completely fresh subprocesses** per call,
  to rule out any module-level caching -- returns the **identical** distance
  either way, even for a Galactic-plane sightline (`l=30, b=1, DM=200`)
  where the two models' differing disk/spiral-arm parameters should clearly
  matter. So somewhere between `read_nemod_parameters()` and the final
  `DIST` output, the model choice stops being respected -- not something to
  guess-fix further without more time or contact with the package's authors
  (`stella-ocker/mwprop` on GitHub; published Jan 2026, very new).

**Don't just wire this up assuming it works** -- re-verify with the same
two-sightline test (a nearby high-latitude one and a Galactic-plane one)
before trusting any NE2001/NE2025 distance from `mwprop` for anything.
Options going forward, not yet decided: (a) dig further into `mwprop`'s
`dmdsm.py` to find where the model choice actually gets dropped and consider
a PR upstream; (b) go back to fixing `pygedm`'s NE2001 support for real
(would need an actual working `libf2c`, still unresolved -- see below); (c)
ask Annika if she has any contact with the `mwprop`/NE2025 authors, given
this is squarely their domain.
- `eliminating_test.py` was rewritten against the new DataFrame-based API:
  unit tests for `read_atnf_long_with_errors`, `filter_position_uncertainty`,
  `filter_binary`, `filter_in_globular`, `confirm_proper_motion`, and
  `add_gaia_distance` all pass without network access. `TestMatchingPipeline`
  now runs the *full* pipeline end-to-end (live Gaia query) against a tiny,
  real fixture (one real pulsar, J2222-0137, a well-known confirmed binary —
  see `text_files_test/small_atnf_known_binary.csv`) instead of being
  permanently skipped; it's a plumbing/smoke test, not a check that this
  specific companion is Gaia-detectable (many white-dwarf companions are too
  faint for Gaia, so `pm_match` may legitimately be `False` for every
  candidate — confirmed this is in fact the case for the 5 Gaia sources
  found near J2222-0137 within 60 arcsec). `TestAddDmDistance` checks
  `add_dm_distance()` against the published VLBI distance for the same
  pulsar; it `pytest.importorskip("pygedm")`s, so it's skipped wherever
  `pygedm` isn't installed and runs for real in the `pygedm` conda env.
  `TestPsrToGaiaRetry` and `TestGetMatchesCheckpointing` cover the new
  retry/checkpoint behavior via `monkeypatch` (no real network flakiness or
  interrupted runs needed to test it).
- `docs/` builds cleanly with Sphinx (`cd docs && make html`); added
  `docs/atnf.rst` alongside `docs/eliminating.rst`, both wired into
  `docs/index.rst`'s toctree.
- `Binary_Pulsar_Distances/__init__.py` exports the current public API
  (`read_atnf_long_with_errors`, `filter_position_uncertainty`,
  `filter_binary`, `filter_in_globular`, `get_matches`,
  `confirm_proper_motion`, `add_gaia_distance`, `add_dm_distance`,
  `matching_pipeline`, `pretty_print`, `pretty_print_matches`, `psr_to_gaia`).
- **Runtime cost of a full run, measured empirically (not estimated):** a
  live Gaia `cone_search_async` query averages **~21.5s** per pulsar (timed
  over 6 real queries; one of the 8 attempted hit a live `HTTP 500` from the
  Gaia archive). Running the real filter chain against `all_atnf.csv`
  (3320 valid rows) leaves **255 pulsars** to actually query (1844 pass
  position, 292 of those are binaries, 255 of those aren't in a globular
  cluster) — so a full run is roughly 255 × ~21.5s ≈ **~90 minutes**, serial,
  scaling with the *filtered ATNF pulsar count*, not with Gaia DR3's size
  (each query is a cheap indexed positional lookup against Gaia's archive,
  regardless of its ~1.8 billion sources).
- `psr_to_gaia()`/`get_matches()` now have **retry-with-exponential-backoff**
  (`max_retries`, `backoff_base_seconds`, catching
  `requests.exceptions.RequestException`) and `get_matches()` supports a
  `checkpoint_file` that incrementally saves progress and a `.done` sibling
  log of completed JNames, so an interrupted run (e.g. a persistent Gaia
  outage after retries are exhausted) can be resumed by calling it again
  with the same `checkpoint_file` path rather than restarting from scratch.
  A pulsar that still fails after exhausting retries is skipped (not fatal
  to the whole batch) and recorded in `<checkpoint_file>.failed` for review.
  `matching_pipeline()` passes all of this through.
- **`psr_to_gaia()` also has a `query_timeout_seconds` (default 120s) hard
  wall-clock timeout per attempt, found necessary by a real run hanging.**
  `astroquery`'s Gaia TAP+ client has no configurable request timeout at
  all -- a real run sat with an `ESTABLISHED` TCP connection to
  `gea.esac.esa.int` and 0% CPU for **over an hour** with zero progress,
  because the underlying HTTP call simply never returned or errored (so the
  existing retry-on-exception logic never even triggered). Each attempt is
  now run in a worker thread (`concurrent.futures.ThreadPoolExecutor`,
  module-level `_QUERY_EXECUTOR`) bounded by `future.result(timeout=...)`;
  a timeout is treated as just another retryable failure. Note this can't
  actually kill a truly stuck request -- the abandoned thread lingers until
  its own connection eventually resolves -- but it stops the *caller* from
  blocking forever. (In that same real run, the stuck query happened to
  resolve on its own after roughly an hour, and the run finished
  successfully before this fix was even deployed -- but don't count on that;
  the timeout is the actual fix.)
- **Investigated whether a single batched query (upload the whole pulsar
  list to Gaia's TAP+ service, one ADQL join against `gaiadr3.gaia_source`)
  would be faster than one query per pulsar — empirically, it was not.**
  Tested with the same 8 pulsars used for the per-query timing above: the
  batch upload-crossmatch job took **862.9 seconds** (~14 minutes) for all
  8, versus ~172s doing them one at a time. The fixed per-query overhead
  clearly isn't what dominates; the join itself seems to be the expensive
  part on Gaia's end (possibly costed as a full join with no index pushed
  down onto the uploaded table, or a lower-priority job queue for
  user-table-upload jobs — not confirmed which). **Don't switch to a batch
  upload-based approach without re-testing** — this could change if
  Gaia's archive/query planner behaves differently at a larger n, but there's
  no evidence for that yet, so per-pulsar querying (now with retry/checkpoint)
  remains the recommended approach. The CDS X-Match service
  (`astroquery.xmatch`) was considered but not tested as an alternative.

## First full real run (2026-09-16/17)

Ran `matching_pipeline()` against the full `all_atnf.csv` fixture (via the
`pygedm` env, `checkpoint_file='full_crossmatch_checkpoint.csv'`). Output:
`full_crossmatch_results.csv` (final, with `pm_match`/distances/significance
flag) and `full_crossmatch_checkpoint.csv` (raw pre-distance matches, so
distance/significance logic can be recomputed later without re-querying
Gaia -- this is how the `low_parallax_significance` flag was retroactively
added to this run's output).

- **139/139 pulsars processed, 0 permanent failures.** Took much longer than
  the small-sample estimate (see the ~90-minute estimate above) — closer to
  a few hours, mostly due to the hour-long hang described above plus a
  slower-than-sampled average query time; the ~21.5s/query figure was from a
  small sample and shouldn't be taken as a tight bound.
- **24 pulsars** have at least one Gaia candidate within 1 arcsec; **13 pass
  proper-motion confirmation** (`pm_match=True`).
- **Of those 13, 7 have `low_parallax_significance=True`** (J0337+1715,
  J1048+2339, J1543-5149, J1653-0158, J1959+2048, J2039-5617, J2339-0533) —
  so only **6** (J0437-4715, J1012+5307, J1023+0038, J1227-4853, J1417-4402,
  J1723-2837) currently have both PM agreement *and* a trustworthy distance.
  This is the real headline number for "how many pulsars got a usable
  improved distance from this run," not the 13.
- **Sanity checks against known sources both passed:** PSR J0437-4715 (a
  famous nearby MSP; the pulsar itself is the historical Gaia detection,
  not a companion) came back at 140.8 pc via inverse-parallax vs. its own
  YMW16 DM-distance of 156.1 pc — good agreement, and also confirms
  removing the old hardcoded 5-arcsec special case for this exact pulsar
  (see above) didn't break anything. PSR J1023+0038 (a well-known
  transitional MSP) came back at 1457 pc via inverse-parallax (1418 pc via
  `gspphot`) vs. 1112.4 pc via DM — same ballpark, independent methods.
- `galactic_projections.ipynb` has since been updated to plot this exact
  output (see above) -- confirms the same 6-reliable/7-flagged split and
  shows the Gaia-vs-DM distance agreement pattern visually.
- `full_crossmatch_results.csv` and its checkpoint/log siblings are
  gitignored (`full_crossmatch_*` in `.gitignore`) -- they're local run
  artifacts, not committed source. This means **a fresh clone won't have
  this file**, so `galactic_projections.ipynb` won't run until
  `matching_pipeline()` is run again locally (see the note at the top of
  the notebook).

## Jennings-style plots, transverse velocity, and a first DR2-vs-DR3 comparison (2026-09-30)

Annika uploaded the actual Jennings et al. (2018) paper PDF to the repo root
(`DR2-jennings.pdf`) -- it's the direct predecessor to this work (Gaia DR2
binary pulsar companions; this project is the DR3 follow-up). Read its actual
Figure 1/2 and Table 1/2 (rendered page images via the PDF `pages` read, not
guessed from the abstract) to model new work on them precisely.

- **Fixed the Gaia-vs-DM plot's label overlap** (it was genuinely bad before
  -- labels sat on top of points and each other). Root cause:
  `adjust_text(texts, ax=ax, ...)` was never told where the actual *data
  points* were (only the label positions), so it could only jostle labels
  away from each other, not away from markers -- adding `x=`/`y=` (the point
  coordinates) fixed that. Also needed `max_move` raised from its default
  `(10, 10)` to `(200, 200)`: in the densest cluster (3-4 points within a
  small log-space region), the default cap on how far a label can travel
  was the actual bottleneck, not the repulsion force. Labels are now
  fontsize 11 (was 9) with visible leader lines, matching Jennings' own
  figure style (confirmed by literally looking at their rendered Figure 1/2).
- **Added a third visual encoding**: marker *shape* (★ vs ●) now shows
  whether a pulsar was also identified as a Gaia DR2 companion in Jennings
  et al. (2018)'s Table 1 (hand-transcribed list, `JENNINGS_DR2_PSRS` in the
  notebook) vs. new to this DR3 work -- alongside the existing fill
  (reliable vs. low-significance parallax) and color (DM model, currently
  just YMW16). **9 of our 13 confirmed candidates were also in Jennings'
  DR2 sample; 4 are new** (J1543-5149, J1653-0158, J1959+2048, J2039-5617).
- **Fixed the galactic-positions plot's axis scaling**: dropped the forced
  `set_aspect('equal')` that squashed the local cluster flat against the
  Galactic Center (8.1 kpc away, off-scale) -- now a local-only view with
  the GC's distance/direction just noted in the title instead of plotted.
- **New pipeline function: `add_transverse_velocity()`** in `eliminating.py`
  (exported from `__init__.py`, tested) -- computes plane-of-sky velocity
  from Gaia proper motion + `gaia_distance_pc`
  (`v = 4.74047 * mu[mas/yr] * d[kpc]`, the standard AU/yr-in-km/s
  conversion). Needed because Jennings' Table 2 includes a velocity column
  and we didn't have one. **Verified against their own published value**:
  feeding PSR J1012+5307's real Table 2 inputs through this function
  reproduces their published `v_perp,pi` = 82 km/s to within 0.3%. Simpler
  than their three-flavor `v_pi`/`v_LK`/`v_DGR` (no Lutz-Kelker or
  differential-Galactic-rotation correction) -- a starting point, not a
  full reproduction; said explicitly in the function's docstring.
- **Started the actual DR2-vs-DR3 comparison** (previously just a "future
  work" bullet): `galactic_projections.ipynb` now builds `jennings_table1`/
  `jennings_table2` (hand-transcribed, all 22 rows each, from the actual PDF
  page images -- **not verified row-by-row, flagged prominently in the
  notebook**) and `dr3_table1`/`dr3_table2` in the same column shapes,
  straight from pipeline output (no transcription). Plus a quick merged
  side-by-side view for the 9 overlapping pulsars, and a `to_latex_table()`
  helper rendering any of the four to a booktabs-style LaTeX `table`
  environment (caption/label, value±error math-mode formatting) for
  dropping into an actual paper draft.
- Remaining `galactic_projections.ipynb` "Future work" items, updated:
  (1) hand-compiling real literature "Other" distances (timing/VLBI/OPD/etc.)
  into `dr3_table1`, the way Jennings did for DR2 -- unchanged, still needs
  doing; (2) now reframed as *understanding why* the DR2/DR3 samples differ,
  since the raw comparison tables exist -- still needs the `mwprop`
  NE2001/NE2025 fix and a real `System Type` classification for the DR3
  table (currently blank) to be fully apples-to-apples with Jennings' Table 1.

## Parallax, not GSP-Phot, is the primary Gaia distance (2026-10-15)

`add_gaia_distance()` originally *preferred* Gaia DR3's `distance_gspphot`
over inverse parallax. Annika spotted PSR J0337+1715 plotted at ~10.9 kpc
in `dr3_gaia_ymw16.png`. That came from `distance_gspphot` (10929 pc,
+/- ~70 pc). Its parallax (0.542 +/- 0.195 mas) gives ~1.85 kpc. GSP-Phot
fits BP/RP spectra with *single normal-star* models (it fit Teff ~9700 K,
logg 4.6), and those models don't include white dwarfs. A faint, hot WD
companion fit as an A-type dwarf gets pushed to a huge distance, with a
deceptively tight error bar. Per Annika, inverse parallax is now primary,
and gspphot is only a backup when parallax is missing or non-positive
(`distance_gspphot` stays in the output for comparison).
- With the 2026-09 run's data, all 24 matched rows now use
  `parallax_inverse`. Biggest changes among `pm_match` rows: J0337+1715
  10.9 -> 1.85 kpc; J1417-4402 2.54 -> 5.07 kpc (parallax/error 4.2);
  J2039-5617 2.92 -> 2.05 kpc; J1723-2837 0.81 -> 0.94 kpc.
- `full_crossmatch_results.csv` was recomputed in place from its own
  columns (re-ran `add_gaia_distance()` on it; no Gaia re-query). The
  pre-change version is backed up as
  `full_crossmatch_results.pre_parallax_primary.csv` (gitignored by
  `full_crossmatch_*`).
- Re-running the notebook surfaced a latent label-placement bug in the
  Gaia-vs-DM plot. `adjust_text` ran before the log scale and axis limits
  were set, so labels could end up outside the axes once the limits
  changed (J1959+2048's label did, as soon as J0337 stopped stretching the
  range). Labels are now placed after the axes are final.
- That plotting cell now writes `dr3_gaia_ymw16.png` itself
  (`fig.savefig(..., dpi=200, bbox_inches='tight')`), so re-running the
  notebook keeps the exported figure in sync. Before, it was exported by
  hand and went stale.

## Why Jennings' DR2 candidates are missing from DR3, and circular PM confirmations (2026-11-13)

Of Jennings et al. (2018)'s 22 Gaia DR2 companions, 9 came out of our DR3
run as `pm_match=True` and 13 did not. Every one of the 13 was traced
through the pipeline stage by stage (offline, from `all_atnf.csv` and the
full-run outputs). Then each DR2 source was recovered with a Gaia DR2 cone
search (3", pulsar position propagated to J2015.5) and looked up in Gaia's
own `gaiadr3.dr2_neighbourhood` table.

**Result: all 22 DR2 companions exist in DR3 under the same `source_id`**
(DR2-to-DR3 shifts of only a few mas). So **none** of the 13 misses are due
to DR3 losing or changing the source. They all come from our pipeline's
cuts or from ATNF data problems. Full per-pulsar table, with DR2/DR3
source IDs and DR3 astrometry, is in `jennings_dr2_in_dr3.csv` (repo root,
`dr3_status` column).

| Why missed | Pulsars |
|---|---|
| PM check failed: bright Be-star companion, tiny Gaia errors, long orbit | B1259-63 (Dec 5.7σ), J2032+4127 (Dec 3.5σ) |
| PM check failed: **ATNF PMDEC sign typo** of Jennings' own DR2 value (`jkc+18`; ATNF +14.51, Gaia DR2/DR3 -14.51) | J1431-4715 |
| PM check failed: old timing PM (`slr+14`) disagrees with Gaia | J1816+4510 (RA 6.6σ) |
| PM check failed: faint (G=20.6), noisy Gaia PM | J0348+0432 (Dec 3.5σ) |
| Not found within 1": **ATNF position is 1.30" from Gaia** (Dec off by 1.28" vs. stated 0.08" error; ref `bkb+16`) | J2129-0429 |
| Filtered: no ATNF proper motion | J0045-7319, J1311-3430, J1810+1744, J1957+2516, J2215+5135 |
| Filtered: ATNF lists as isolated (`binary_type='*'`; wide orbit known from optical, not timing) | J1024-0719 |
| Filtered: ATNF gives no position uncertainty (position from optical, `lht14`) | J1628-3205 |

**Bigger finding: many PM "confirmations" are circular.** Audited every
ATNF PM reference code among the 139 queried pulsars (titles via
`psrqpy.utils.get_references()`). Three codes are *optical measurements of
the companion*, not radio measurements of the pulsar: `jkc+18` (Jennings
et al. 2018, Gaia DR2), `gaia18` (Gaia DR2), and `qyb+15` (APOP optical
photographic-plate proper motions). For those, "Gaia agrees with ATNF" just
compares the star with itself. Of the 13 `pm_match=True` candidates:
- 7 have an optical ATNF PM: J0337+1715, J1048+2339, J1227-4853,
  J1417-4402, J1653-0158, J1723-2837, J2339-0533.
- 1 has no ATNF PM reference at all: J1012+5307.
- 5 have a genuine radio PM: J0437-4715, J1023+0038, J1543-5149,
  J1959+2048, J2039-5617.
- **Only 2 have both an independent radio PM match and a reliable
  parallax: J0437-4715 and J1023+0038.** The earlier "6 reliable" headline
  overstates what's actually confirmed.

**Code changes made for this:**
- `read_atnf_long_with_errors()` now keeps `pmra_ref`/`pmdec_ref`.
- `OPTICAL_PM_REFERENCES` (in `eliminating.py`) lists the optical codes.
  `confirm_proper_motion()` adds `pm_provenance` (`pulsar` / `optical` /
  `unknown`) and `pm_match_independent` (`pm_match` and a `pulsar`
  provenance). `pm_match` itself is unchanged.
- `apply_pm_overrides()` replaces ATNF PMs with hand-compiled radio
  timing/VLBI PMs from `Binary_Pulsar_Distances/independent_pm.csv`;
  `matching_pipeline()` applies it by default (`apply_independent_pm=True`).
  **That CSV is currently only a to-do list** (one row per pulsar needing a
  literature radio PM, values blank, so nothing is overridden yet). Fill
  values only from a real paper, with its ATNF-style ref code in `ref`.
- `full_crossmatch_results.csv` predates the ref columns. To get
  provenance for it without re-querying, merge `pmra_ref`/`pmdec_ref` in
  from `read_atnf_long_with_errors()` by `jname` and re-run
  `confirm_proper_motion()`.

**Gaia archive note:** anonymous users are limited to **50 queued jobs**.
Timed-out async cone searches seem to stay in that queue, so after a bout of
retries new queries fail with HTTP 429 ("maximum number of jobs allowed per
user in the queue (50)") for several minutes. Synchronous `launch_job`
queries were fast (~1 s) once the queue drained. Worth handling 429
explicitly in `psr_to_gaia()` (longer back-off) before the DR4 run, or
logging in to the archive.

**Agreed to-do list (Annika: "let's make sure we do them all"):**
1. **DR2-to-DR3 source matching.** Done for Jennings' 22 (above). Still to
   do: build it into a reusable function or notebook cell (see item 6).
2. **Use independent PMs only.** Infrastructure done (above). Still to do:
   compile literature radio PMs into `independent_pm.csv` for the 10 `jkc+18`/
   `gaia18`/`qyb+15` pulsars plus J1012+5307, then re-run confirmation.
   **Annika is compiling these values herself (decided 2026-11-13).** At the
   start of the next session, remind her this is open and ask whether
   `independent_pm.csv` is filled in yet. Don't fill it from memory.
3. **Loosen the PM test sensibly.** Mostly done (2026-11-13, see "Item 3:
   orbital-motion term in the PM test" below). Still to decide: whether to
   turn `include_orbital_pm` on by default, and whether to rewrite
   `full_crossmatch_results.csv`/re-plot with it.
4. **Position-only match mode** for pulsars without an ATNF PM or with an
   optical position (the 5 no-PM pulsars plus J1628-3205), flagged as
   position-only, not PM-confirmed. This is effectively what Jennings did.
   Also handle positions like J2129-0429's that are off by more than the
   search radius (check the `bkb+16` position against the paper).
5. **Hand-maintained list of known binaries** that ATNF marks isolated
   (J1024-0719).
6. **Reusable stage-by-stage diagnostic** (why did pulsar X drop out?), so it
   can be re-run straight away on DR4.
7. **Fix the incomplete globular-cluster list** (found 2026-11-13).
   `gc_pulsar_names.csv` is missing at least J0024-7204E/J/U/X (47 Tuc),
   J2129+1210C (M15) and J1910-5959A (NGC 6752; its cluster membership is
   debated), so they get past `filter_in_globular()`. J0024-7204U was
   actually queried and matched a Gaia source, though it failed the PM
   check. A more robust approach would be ATNF's own cluster association
   field or a position match against a globular-cluster catalogue, rather
   than a static name list.
8. **Carry Gaia binarity indicators through for DR4.** The pipeline already
   keeps sources with high RUWE or a Gaia non-single-star solution (nothing
   filters on them), which is right: a real companion *should* often show
   orbital motion. But it doesn't flag them. Checked 2026-11-13 for every
   DR3 match plus Jennings' 22: all RUWE <= 1.14, none has a DR3
   non-single-star/orbital solution (`non_single_star = 0`, no
   `nss_two_body_orbit` entry). J2032+4127 does have
   `astrometric_excess_noise_sig` = 28 (B1259-63: 4.9), which fits orbital
   motion. DR4's bigger NSS catalogue makes this more likely to matter:
   add `non_single_star`/`astrometric_excess_noise_sig` (not in the default
   cone-search columns) and a high-RUWE flag, and for NSS sources prefer
   the NSS astrometry over the single-star `gaia_source` values.

## Item 3: orbital-motion term in the PM test (2026-11-13)

The pulsar's timing/VLBI PM is the binary's systemic motion, but Gaia
measures the *companion*, fitting a straight line over its observing window
(DR3: 2014-07-25 to 2017-05-28, `GAIA_DR3_BASELINE_YR = 2.84`). The fitted
PM = systemic PM + a positive-weighted average of the companion's orbital
velocity over the window. `add_orbital_pm_term()` bounds that bias by the
smallest of: peak orbital angular speed; `3 alpha_c / T`; and
`18 alpha_c P / T**2` (tight for `P << T`; derived by integrating the
least-squares weights by parts, assuming evenly spaced epochs).
`alpha_c` = companion orbit (`A1 / sin i * M_p / M_c`) times near-side
parallax (`parallax + 2 sigma`). Every choice over-estimates the bias, since
it only ever loosens the test. Orbit parameters come from the **live** ATNF
catalogue via `fetch_atnf_binary_params()` (psrqpy, ATNF v2.8.1 when
checked), since our ATNF export has no orbital columns.

`confirm_proper_motion()` adds `pm_orbital_masyr` (if present) and an
optional `gaia_pm_systematic_masyr` floor in quadrature, keeping the
unloosened significances as `pm_sigma_ra_formal`/`pm_sigma_dec_formal`.
`matching_pipeline()` has `include_orbital_pm=False` (off by default for
now: it needs psrqpy, which **isn't installed in the fragile `pygedm` env**;
don't install it there without checking it won't upgrade numpy/scipy/astropy)
and `gaia_pm_systematic_masyr=0.0`.

**Effect on the 2026-09 run's saved results** (computed offline, results
file *not* rewritten):
- Exactly two pulsars flip to `pm_match=True`: **B1259-63** (Dec 5.7σ ->
  0.39σ; orbital term 0.49 mas/yr) and **J2032+4127** (Dec 3.5σ -> 0.12σ;
  1.70 mas/yr). Nothing else changes. MSP terms are ~0.001-0.02 mas/yr.
- A systematic floor of 0.02-0.2 mas/yr on top changes nothing further, so
  it's left at 0.
- B1259-63's PM is VLBI (`mds+18`), so it's an *independent* confirmation
  with a 33σ parallax (Gaia 2.26 kpc vs. YMW16 2.21 kpc; Jennings lists VLBI
  2.59 kpc). **Independent + reliable goes from 2 to 3: J0437-4715,
  J1023+0038, B1259-63.** J2032+4127's PM is `jkc+18` (optical), so it
  isn't independent.
- J1955+2908 (P = 117 d) gets 0.28 mas/yr but stays far off (7-12σ).

## Planned: Gaia DR4 re-run (release 2026-12-02)

Gaia DR4 is due out on **2026-12-02**. Annika wants to re-run the ATNF
cross-match on it as soon as it's public, so the prep work needs to be done
*before* release day.

**Still to research (not done yet):** what DR4 actually contains and how it
differs from DR3. Check against ESA's official DR4 documentation (Gaia
archive / cosmos.esa.int Gaia pages) as it gets published, not from memory.
Specifically, pin down:
- The archive table name (presumably `gaiadr4.gaia_source`, unconfirmed) and
  whether `astroquery.gaia` needs an update to reach it.
- The **astrometric reference epoch**. DR3's is J2016.0, and the pipeline
  propagates each pulsar's position to that epoch. A wrong epoch silently
  shifts every search position by (PM x epoch offset).
- Column renames or removals versus DR3, especially the ones the pipeline
  reads: `parallax`, `parallax_error`, `parallax_over_error`, `pmra`/`pmdec`
  (+ `_error`), `phot_g_mean_mag`, the `*_gspphot` astrophysical parameters,
  and `ruwe`.
- Whether DR4 ships its own recommended parallax zero-point correction
  (DR3's is Lindegren et al. 2021, which we don't currently apply).
- New products relevant to pulsar companions. DR4 is expected to include
  per-source **epoch astrometry and photometry** and an expanded
  non-single-star/orbit catalogue, both worth checking for our candidates.
  Epoch astrometry could also feed the Hipparcos-Gaia idea below.

**Code that's hardcoded to DR3 today** (`Binary_Pulsar_Distances/eliminating.py`):
- `psr_to_gaia()`: `gaia_epoch = Time("2016.0", ...)` (line ~162) and
  `Gaia.MAIN_GAIA_TABLE = "gaiadr3.gaia_source"` (line ~173).
- DR3 is named in the docstrings of `psr_to_gaia()`, `get_matches()`,
  `add_gaia_distance()` and `matching_pipeline()`.

**Prep plan (to do before 2026-12-02):** make the Gaia release a parameter
(table name + reference epoch together, e.g. a small per-release config),
thread it through `get_matches()`/`matching_pipeline()` with DR3 as the
default, and name checkpoint/result files per release so a DR4 run can't
overwrite `full_crossmatch_results.csv` from DR3. Then a DR3-vs-DR4
comparison is just loading two result files, mirroring the existing
Jennings DR2-vs-DR3 comparison. Budget run time from the DR3 run: a few
hours serial for ~139 pulsars, and the archive is likely to be slow and
overloaded right after release.

## Idea: Hipparcos-Gaia astrometric accelerations to measure pulsar masses

Came from a talk by Kyle Franson, who uses this to measure exoplanet masses
around their host stars. Catalogs combining Hipparcos with Gaia DR2/DR3:
- https://scixplorer.org/abs/2021ApJS..254...42B/abstract
- https://scixplorer.org/abs/2026AJ....172...53T/abstract

**The idea:** the ~25-year baseline between Hipparcos (epoch ~1991.25) and
Gaia, compared with each mission's short-baseline proper motion, measures
whether a star's proper motion is *changing*, i.e. an astrometric
acceleration caused by an unseen companion. For a pulsar's optical
companion, that unseen companion is the pulsar itself. Pulsar timing already
gives the orbital period, the pulsar's projected semimajor axis and the mass
function. Combining those with the companion's astrometric acceleration
could constrain the inclination and so the **pulsar mass**, independently of
Shapiro delay or other post-Keplerian timing. It would also apply to all
known optical companions of pulsars, not just ones from this pipeline.
Annika still needs to dig into the details of Kyle's method.

**Feasibility caveats to check first:**
- **Brightness.** Hipparcos is only complete to roughly V ~ 7-9, with a
  limit around V ~ 12. The brightest of our 13 PM-confirmed DR3 companions is
  G = 15.5 (J1723-2837), and most are G = 18-20, so **none of the current
  candidates will be in Hipparcos.** Realistic targets are pulsars with
  bright, massive-star companions (e.g. Be-star binaries like PSR B1259-63
  and PSR J2032+4127, both in Jennings et al.'s DR2 list but not in our DR3
  candidates -- worth understanding why).
- **Orbital period.** The acceleration method is most sensitive to orbits of
  roughly years to centuries. Short orbits (most MSP binaries, P ~ hours to
  days) average out over each mission's observing window and show no
  proper-motion change. The long-period, bright-companion systems above are
  the natural fit.
- **Fainter or shorter-period systems** might still be reachable with Gaia
  DR4 epoch astrometry (see the DR4 section above), which could fit the
  companion's orbit directly instead of relying on Hipparcos.

## Known open issues

- `pygedm` still doesn't compile in the main working environment on this
  machine (see above) — only the dedicated `pygedm` conda env has it. Not an
  issue on Annika's side; just remember to use that env for anything
  DM-distance-related until/unless the main env's toolchain is fixed.
- A `pd.concat` `FutureWarning` shows up in `get_matches()`'s checkpoint
  writes (empty/all-NA frame concatenation) -- cosmetic, not yet cleaned up.
- The galactic-positions plot's equal-aspect scaling (correct for spatial
  data) makes the local cluster of points hard to see in detail once the
  Galactic Center (8.1 kpc away) is on the same axes -- fine for now, but a
  zoomed inset or a separate close-up view would read better if this plot
  is used in an actual writeup.

## Known rough edges to keep in mind

- Several near-duplicate implementations of the same position-matching logic
  used to exist across files; the superseded ones now live in `legacy/`, but
  keep new work in `eliminating.py`/`atnf.py` (or their Phase 2 successor
  modules) rather than adding another parallel variant.
- No pluggable module/interface layout yet for the "generalize to any
  catalogue/survey" goal — `atnf.py`/`eliminating.py` are still ATNF+Gaia-
  specific, though the DataFrame-based design from Phase 1 should make that
  refactor more mechanical (a catalogue reader just needs to populate the
  same column schema; a survey backend just needs to consume it and return
  Gaia-shaped candidate columns).

## Working agreement: keep documentation current

**Whenever code changes in this repo (new/renamed functions, new modules,
changed usage/CLI, new catalogue or survey backends), update in the same
pass:**

- `docs/*.rst` — add or update autodoc stubs so every public module/function
  is documented, and fix `docs/index.rst`'s toctree accordingly.
- `README.md` — keep the "About," installation, and usage sections accurate
  to the current package layout and capabilities.

Don't defer this to a follow-up — treat doc/README updates as part of
finishing any code change here, not an optional extra.
