# PSRmatch (Binary-Pulsar-Distances)

## NEVER COMMIT, NEVER MERGE, ALWAYS WORK ON A BRANCH

- **Never run `git commit`, `git push` or `git merge`** (or anything else that
  commits or merges, such as `git pull`, `git rebase`, `git cherry-pick`, or
  merging a pull request) in this repo under any circumstances, even if asked
  to as part of a larger task or if it seems like the natural next step.
  Annika (the user) always commits and merges herself. Leave changes as
  working-tree edits for her to review.
- **Never work on `main`.** Before editing anything, check
  `git branch --show-current`. If it's `main`, tell Annika and switch to a
  separate branch first (`git switch -c <topic>`, or an existing branch for
  that topic). Annika merges branches into `main` periodically.
- **Remind Annika to commit and merge periodically.** Suggest a commit when a
  piece of work is finished and its tests pass, before anything risky, and at
  the end of a session with uncommitted changes. Suggest merging into `main`
  when a branch's work is complete and tested, or when it's been unmerged for
  a while. Keep it to a line or two, with a suggested commit message.

## Plot style: use it for every plot

Every plot in this repo follows the style of the J0337+1715 proper-motion
figure (`notebooks/j0337_pm_comparison.ipynb`), saved as
`src/psrmatch/psrmatch.mplstyle`. Load it from anywhere with
`plt.style.use("psrmatch.psrmatch")` (needs psrmatch installed; matplotlib
>= 3.7). Notebooks save figures to `../figures/`. It sets serif type, a full box with
inward ticks on all four sides, minor ticks, and 300 dpi. Also:
- Titles are large, centered and short. Name what is actually
  plotted: Gaia data on a companion is titled e.g. "J2129-0429's companion",
  not just the pulsar's name. No Gaia source ID in the title (too busy).
- Light curves get light gray grid lines (`#e5e5e5`, 0.6 pt) behind the data.
  Data markers get a thin white edge.
- Colors: blue `#257de0`, orange `#f47230`, aqua `#00b894`, gold `#c98a00`, in
  that order. Gaia bands: G `#191919`, BP `#257de0`, RP `#ec4647`.
  Stacked band panels go in wavelength order, top to bottom: BP, G, RP.
- Explain lines and symbols in a legend, not in an axis label. Make the legend
  large enough to read easily, with an outline. Put key numbers such as
  P_orb there too.

## Repository layout (reorganised 2026-12-09)

The package was renamed from `Binary_Pulsar_Distances` to `psrmatch`
(`import psrmatch`; no compatibility shim) and moved to a src layout.
Older sections below still use the old paths; they map as follows:

| Old | New |
|---|---|
| `Binary_Pulsar_Distances/*.py` | `src/psrmatch/*.py` |
| `Binary_Pulsar_Distances/{independent_pm,known_optical_companions,gc_pulsar_names}.csv` | `src/psrmatch/data/` |
| `Binary_Pulsar_Distances/gc_names.py`, `gc_pulsars.csv` | `scripts/` |
| `eliminating_test.py` | `tests/test_psrmatch.py` |
| `Binary_Pulsar_Distances/text_files_test/` | the 4 fixtures in use: `tests/data/`; the rest: `legacy/text_files_test/` |
| `*.ipynb` (root and `VLBA_J0337/`) | `notebooks/` |
| `*.png` | `figures/` |
| `atnf_snapshot_*.csv`, `atnf_web_export.txt` | `data/atnf/` |
| `jennings_dr2_in_dr3.csv`, `cosmos-datatable-export.csv` | `data/reference/` |
| `gaia_epoch_photometry/` | `data/gaia_epoch_photometry/` |
| `full_crossmatch_*` (gitignored run outputs) | `data/results/` |
| `PSRmatch_diagrams/` | `docs/diagrams/` |
| `setup.py`, `requirements.txt` | `pyproject.toml` (extras: `dm`, `atnf`, `notebooks`, `dev`) |
| `temp.csv`, `tempdr3.csv` | `legacy/` |

- Tests: run `pytest` from the repo root. `pyproject.toml` puts `src/` on the
  path, so the fragile `pygedm` env needs no install:
  `/opt/anaconda3/envs/pygedm/bin/python -m pytest`.
- The main Anaconda env (`/opt/anaconda3`, which runs the notebooks) has
  psrmatch installed editable with `pip install -e . --no-deps`.
- Pipeline outputs go in `data/results/`: pass
  `release_output_paths(release, prefix="data/results/full_crossmatch")`.
- `DR2-jennings.pdf` and `VLBA_J0337/VLBA-13B-277.pdf` are local only
  (gitignored, not ours to redistribute).

## DR3 vs. DR4 comparison

### Results (2026-12-02)

DR4 is out and the cross-match has been run on it. DR3 was rerun with the same
344 pulsars and the same code; no search failed in either. All 77 DR3 matches
are still in DR4 (J1913+0618 under a new ID). DR4 has 95 matches (68 pulsars;
DR3: 59). DR4 searched two tables (`gaia_source` and `all_source_astrometry`);
DR3 only has the first kind. Checked against `gaiadr4.dr3_neighbourhood` and a
2" search of DR3 around each new star.

**19 DR4 matches aren't in the DR3 results, 17 of them really new:**
- 8: pulsar had no DR3 match (table below). None is confirmed.
- 7: an extra star next to one DR3 already matched (J0045-7319, J1302-6350,
  J1536-4948, J1628-3205, J1803-6707, J1913+0618, J2215+5135), all
  all_source only. May be duplicates or bad detections; not checked one by one.
- 2: near J1740-3052 but 16" and 21" away, so probably unrelated.
- 2 not new: J1855-1436 (just outside our DR3 search circle) and J1913+0618
  (DR3 ID 4306019007094844800, DR4 ID 4306019007103986176).

| Pulsar | G | Offset | View |
|---|---|---|---|
| J1738+0333 | 21.3 | 0.02" | best lead (all_source only) |
| J1727-2946 | 20.7 | 0.30" | worth checking |
| J1946+3417 | 21.0 | 0.67" | PM agrees but probably chance; negative parallax |
| J1801-3210 | 20.3 | 0.79" | weak |
| J0614-3329 | 21.5 | 0.22" | probably false (Gaia `spurious_class` set, all_source only) |
| J1947+2011_P | 22.0 | 0.29" | probably false (same) |
| J1915+1606 | 21.5 | 0.37" | probably false (same) |
| J0641+0448 | 21.5 | 0.85" | probably false (same) |

Only J1946+3417 of the 8 has a measured PM and parallax. The meanings of the
`quality_flag`/`spurious_class` codes have not been looked up in ESA's docs.

**Stars in both (76 with the same ID):** median parallax error down 34%, PM
errors down about 66%.

| Pulsars with | DR3 | DR4 |
|---|---|---|
| `pm_match` | 33 | 30 |
| `pm_match_independent` | 23 | 21 |
| that + reliable parallax | 6 | 8 |

- The 8: J0337+1715, J0437-4715, J1012+5307, J1024-0719, J1036-8317,
  J1302-6350 (B1259-63), J2039-5617, J2129-0429. Gained: J0337+1715 (PM not
  truly independent: Voisin 2025 used Gaia DR2 priors), J1036-8317,
  J2039-5617. Lost: J1023+0038.
- `pm_match` lost: J1023+0038 (RA 3.48 sigma), J1803-6707 (3.33), J1435-6100
  (3.30), J2108+4516 (3.07). Smaller errors make the test stricter, so these
  are not rejections. Gained: J1946+3417.
- J1302-6350's parallax changed 0.443 -> 0.386 mas (3.5 sigma), distance 2.26
  -> 2.59 kpc, the same as the VLBI distance Jennings lists. Check it.
- Files (gitignored): `full_crossmatch_dr4_results.csv`/`.xlsx`,
  `full_crossmatch_dr3_results.csv`, `full_crossmatch_dr3_vs_dr4.xlsx` (sheets:
  new in DR4, in both, changed status).

### DR4 light curve of J2129-0429's companion (2026-12-02)

`dr4_lightcurves.ipynb` (time and phase plots, DR4 epoch photometry of
2672030065446134656; download code in the notebook untested, it used the saved
file). Panels BP, G, RP. One RP point (15.24 at MJD 57852.595, 9.2 sigma from
the median) is off scale and drawn as a triangle: probably a bad measurement,
since G and BP are normal at the same time. Gaia's flags for it not decoded.
Gaia passband ranges quoted to Annika were from memory (BP 330-680, G 330-1050,
RP 640-1050 nm); check ESA's docs before using them in a paper.

### Next steps

1. Look into J1738+0333 (best new lead) and J1023+0038's PM mismatch.
2. Check J1302-6350's parallax change and the 7 extra nearby stars.
3. Fix ID rounding in the results CSV: `winning_source_id_astro`,
   `winning_source_id_phot`, `expected_gaia_dr3_source_id` are saved as floats.
4. Make DR4 the default release, then update `galactic_projections.ipynb`.
5. Optional: draft a psrqpy bug report. It mixed J0437-4715's rbs+24 position
   with its sbf+24 epoch; our reader is fixed, and ATNF itself was right.
6. The DR4 release-day checklist below is done (`gaiadr4.gaia_source`,
   `ref_epoch` 2017.5 confirmed; both tables searched; archive login through
   `~/.gaia_credentials`, which Claude must not open).
7. DR4 results problems found 2026-12-03: `low_parallax_significance` is
   False for the 15 rows with no parallax; a J0045-7319 candidate (RUWE 44.5)
   gets 18 pc; negative parallaxes give negative distances;
   `significant_excess_noise` is blank for every DR4 row.
8. **Commit reminder:** the branch `dr4-crossmatch` is not merged into `main` yet.

## Open to-do for Annika (check at the start of each session)

- **DR4 release-day checklist (2026-12-02, archive back 12:00 CET).** All
  the code prep is done (see "DR4 prep finished (2026-12-01)" below). On
  the day:
  1. One tiny live query to confirm the table name (`gaiadr4.gaia_source`
     is still a guess), that `ref_epoch` = 2017.5 per row, and that the
     columns the pipeline reads exist (`parallax`, `pmra`/`pmdec` + errors,
     `ruwe`, `astrometric_excess_noise_sig`, `non_single_star`,
     `distance_gspphot`, `dist`). Fix `GAIA_RELEASES["dr4"]` if needed.
  2. Re-fetch ATNF (`fetch_atnf_catalogue`, main env) in case of a new version.
  3. Decide `gaia_source` vs. `all_source_astrometry` (still open, see DR4
     section). The pipeline as written cone-searches `gaia_source` only.
  4. Run in the `pygedm` env with `release_output_paths("dr4")` and
     `gaia_release="dr4"`. ~342 queries (131 position-only);
     `require_proper_motion=True` cuts it to ~211.
  5. None of the newer query code (429 handling, expanding radius) has run
     against a live archive yet, so watch the first few pulsars.

- **J0337+1715's independent PM: open question, not verified** (see
  "Literature PMs filled in" below). The Archibald et al. (2018) timing PM
  disagrees with Gaia DR3 by 6.6 mas/yr in Dec, far more than the triple's
  orbits can produce. **The VLBI PI replied (by 2026-12-01):** the original
  VLBI observations had several problems, so their PM is no more precise
  than Gaia's. The only fix is new VLBI to build a ~10-yr baseline with the
  old epochs. Annika plans a **VLBA proposal in January 2027**. She is
  making a figure of the conflicting PMs (timing vs. Gaia DR2/DR3, and DR4
  once out) for it, and is checking the timing literature herself for more
  PM/parallax values. Until new VLBI exists, don't treat J0337+1715 as
  either confirmed or rejected.
  **Published timing PMs, checked against the papers 2026-12-01** (mas/yr):
  - Archibald et al. 2018 (arXiv:1807.02059, Table E.2): 4.51(6), 2.2(2),
    1σ MCMC. The authors explicitly **recommend against using these
    timing-derived astrometric values** (systematics not analysed). They
    fit PM as offsets with the starting PM set to zero.
  - Voisin et al. 2020 (A&A 638, A24; arXiv:2005.01388, Table 2): μ_α =
    5.01 +0.17/−0.18, μ_δ = −0.85 +0.69/−0.66, 68% CI. Position epoch MJD
    57205. **Not independent of Gaia:** used Gaussian priors from Gaia DR2
    (Table 1: 4.8 ± 1, −4.4 ± 0.8, i.e. 2× DR2's errors).
  - Voisin et al. 2025 (A&A 693, A143; arXiv:2411.10066v2, Table 4, 68%):
    two red-noise models. PL3GR: μ_α = 6.137 +0.070/−0.068, μ_δ = −5.34
    +0.25/−0.26. PlanetGR (circum-ternary planet): 5.982 +0.070/−0.080,
    −4.83 +0.29/−0.25. Same Gaia DR2 PM priors as Voisin 2020, so also
    not independent. They say the 2020 μ_δ tension with the Gaia prior
    "has disappeared". No timing parallax; the fitted distance is printed
    as 1160 "kpc", presumably pc.
  - **`independent_pm.csv` now uses Voisin 2025 PlanetGR** for J0337+1715
    (Annika's call, 2026-12-01: least tension with Gaia; errors symmetrized
    to the larger side). It's labelled `timing`, so `pm_provenance=pulsar`,
    even though the fit had Gaia DR2 priors. Against DR3: RA ~2.5σ, Dec
    ~1.2σ, so it'll pass `pm_match`. `full_crossmatch_results.csv` has
    **not** been recomputed with it (it still holds Archibald).
  - Figure: `VLBA_J0337/j0337_pm_comparison.ipynb` -> `.png` beside it
    (PMs 3a/3b/Gaia DR2/DR3/DR4; `PLOT_IDS` toggles Archibald/Voisin 2020).
    DR4 and all three Gaia PM correlations
    were added 2026-12-03 from the live archive (DR2 0.648, DR3 0.563, DR4
    0.536). DR4: 5.838(57), -4.070(42); vs. PlanetGR 1.5σ/2.6σ, vs. PL3GR
    3.4σ/5.0σ (RA/Dec, ignoring correlations).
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
  `pygedm` with `/opt/anaconda3/envs/pygedm/bin/python -m pytest`
  (that env also has the package's other dependencies).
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
2. **Use independent PMs only.** Done (2026-11-19, see "Literature PMs
   filled in" below). Annika's literature search found an independent PM
   for only 2 of the 11 pulsars (J1012+5307 VLBI, J0337+1715 timing). The
   other rows stay blank or optical. Revisit when new timing/VLBI papers
   appear (e.g. the unpublished J0337+1715 VLBI).
3. **Loosen the PM test sensibly.** Mostly done (2026-11-13, see "Item 3:
   orbital-motion term in the PM test" below). Still to decide: whether to
   turn `include_orbital_pm` on by default, and whether to rewrite
   `full_crossmatch_results.csv`/re-plot with it.
4. **Position-only match mode** (**done 2026-12-01**, except the
   notebook update below) for pulsars without an ATNF PM or with an
   optical position (the 5 no-PM pulsars plus J1628-3205), flagged as
   position-only, not PM-confirmed. This is effectively what Jennings did.
   Also handle positions like J2129-0429's that are off by more than the
   search radius (check the `bkb+16` position against the paper).
   **Reframed 2026-11-19, see "Completeness over purity" below:** PM
   information is never thrown away. It becomes a candidate-quality metric
   (`pm_match`, `pm_sigma_*`, `pm_provenance`), not a cut. A pulsar with no
   PM is still queried, at its ATNF position epoch with a radius allowing
   for the unknown motion.
   **Includes updating `galactic_projections.ipynb`** (Annika, 2026-11-19):
   its plots and tables must stop filtering on `pm_match`. Show every
   positional candidate, with `pm_match`/`pm_sigma_*`/`pm_provenance` as
   quality columns or marker styles.
5. **Hand-maintained list of known binaries** that ATNF marks isolated
   (J1024-0719).
6. **Reusable stage-by-stage diagnostic** (why did pulsar X drop out?), so it
   can be re-run straight away on DR4.
7. **Fix the incomplete globular-cluster list** (found 2026-11-13).
   **Done 2026-12-01 via ATNF `assoc`.**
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

### Completeness over purity (Annika's decision, 2026-11-19)

**The cross-match should favour completeness over purity:** more false
positives are acceptable if it means more true positives. Prompted by
J0337+1715, whose optical counterpart is confirmed many times over but
which dropped to `pm_match=False` because of a discrepant timing PM.
Consequences:
- **`pm_match` is a flag, not a cut.** It says "look into this more
  deeply", not "reject". The pipeline already keeps every candidate in its
  output; what has to change is how results are *presented and counted*
  (`galactic_projections.ipynb`'s plots/tables, the headline "N confirmed"
  numbers in this file). Show all positional candidates, with PM agreement,
  PM provenance and parallax significance as quality columns. Don't filter
  on `pm_match`.
- **Pre-query cuts should drop as little as possible.** See items 4 (no-PM
  pulsars still queried), 12 (no position cut) and 14 (must-query list).
  Every remaining cut needs a reason it can't be a flag instead.
- Final candidate status then comes from the literature vetting in item 12.

Items 9-12 were added 2026-11-18, after tracing why PSR J2108+4516 (a
CHIME pulsar with a G = 11 OB-star companion in a 269-day orbit) never
reached the Gaia query.

9. **Refresh the ATNF export before the DR4 run.** **Done 2026-11-19 via
   psrqpy (Annika chose psrqpy over web exports, see "ATNF via psrqpy"
   below).** Original notes: `all_atnf.csv` predates
   J2108+4516's timing solution (Andersen et al. 2022, `afm+22`). Our export
   still has only its CHIME discovery entry (`gac+20`): position to the
   nearest arcmin, no PM, `binary_type='*'`. So it fails the position,
   binary *and* PM filters. The live ATNF catalogue (v2.8.1, checked via
   psrqpy) has a DD binary solution, P_b = 269.4 d, e = 0.087, `BINCOMP=MS`,
   and a precise position/PM. Gaia DR3 has a source 0.10" away: G = 10.98,
   parallax 0.306 +/- 0.014 mas (22σ, ~3.3 kpc), Teff_gspphot ~36000 K,
   RUWE 0.98, `astrometric_excess_noise_sig` = 16. The DM changed too
   (82.4 -> 83.54). Other recently timed binaries are probably missing the
   same way. Either re-export from the ATNF web page in the same "long with
   errors" format, or read from psrqpy directly. The second fits the
   "generalize" goal better, and `fetch_atnf_binary_params()` already uses
   psrqpy.
10. **Add Gaia-release ref codes to `OPTICAL_PM_REFERENCES`.** Done
    (2026-11-19). Audited all 145 PM ref codes in live ATNF v2.8.1 (titles
    via `psrqpy.utils.get_references()`), then checked each ambiguous one
    against Gaia DR3 directly. Added: `gbv+21` (Gaia EDR3; J2108+4516),
    `vb21` (Vasiliev & Baumgardt 2021, Gaia EDR3 globular-cluster mean PMs,
    **416 PM entries**: any Gaia star in a cluster would "confirm" against
    them), `dbc+24` (J1910-5320, matches its Gaia DR3 source to rounding),
    `vbj+24` (J0210+5845, matches a Gaia DR3 star's PM to the last digit).
    Checked and left out: `kzk+24` (J1641+8049) and `cvc+24` (J1227-6208)
    have no Gaia source within 3", so they must be timing values. The HST
    papers (`cbmt96`, `wel+10`) are isolated neutron stars. None of the new
    codes appear in our old export, so the saved DR3 results are unchanged.
    Re-audit after each ATNF update.
    **J0210+5845 is another J2108+4516-type miss:** its B6 V companion
    (G = 13.4, Gaia DR3 506872734406973312, van der Wateren et al. 2024)
    is **15.8" from ATNF's position** (LOFAR, `tbc+20`, stated errors
    ~1"). So even with item 12's position cut removed, a 1" search can't
    find it. Belongs on the must-query list (item 14).
11. **ATNF zero position errors are ambiguous.** 56 pulsars with positions
    given only to the nearest minute or degree have their error written as
    `0.0e+00`. `filter_position_uncertainty()` reads that as 0" and keeps
    them. None reached the Gaia query in 2026-09 (the binary/PM filters
    removed them), so results aren't affected. But a bare `0` can also mean
    "too small to print": J1738+0333 (Freire et al. 2012, `fwe+12`) has RA
    `17:38:53.9658386` with error `0`, which the parser turns into NaN. So
    it's the one pulsar the position cut alone removed from the 2026-09 run.
    The parser should tell these cases apart, e.g. by the number of digits
    given in the position string. Also, J1812-20's Dec is written as decimal
    arcmin (`-20:58.1`), so its stated 0.5 error is probably arcmin, not
    arcsec.
12. **Drop the position-uncertainty cut; vet candidates from the literature
    instead (Annika's decision, 2026-11-18, not implemented yet).** ATNF
    is often missing precise positions/PMs that exist in the literature
    (J2108+4516 above; J1628-3205 in the table above). So
    `filter_position_uncertainty()` should no longer remove pulsars.
    Instead, every candidate the pipeline produces gets confirmed by hand
    (or semi-automatically) against the literature, which also adds
    information Gaia and ATNF don't have. Things to settle when
    implementing:
    - **Search radius.** With a fixed 1" radius, a pulsar whose ATNF
      position is arcmin-scale won't find its companion even if it's
      queried. Options: scale the radius with the stated error (capped, and
      treat ambiguous zeros as unknown, see item 11), or keep 1" and rely
      on item 9's fresh export for precise positions.
    - **Bigger radius means more chance alignments,** especially in the
      Galactic plane, so this pairs naturally with a false-match
      probability per candidate.
    - **Interaction with item 4.** Most poor-position pulsars also lack a
      PM, so dropping this cut changes little unless the PM filter is also
      relaxed into item 4's position-only mode. On the 2026-09 data alone,
      dropping it adds just one pulsar (J1738+0333, see item 11).
    - **A literature-vetting record** (per-candidate notes, refs, any
      better position/PM/distance found) should live somewhere structured,
      e.g. a CSV next to `independent_pm.csv`, so it carries over to DR4.
13. **A "known companions" recovery test (Annika's idea, 2026-11-19).** A
    test with a hand-kept list of pulsars whose optical companions are
    established and Gaia-detectable. It fails if the pipeline doesn't
    recover each one as a match to the right Gaia source. Notes for
    building it:
    - **Seed list:** Jennings et al.'s 22 DR2 companions, already traced
      to DR3 `source_id`s in `jennings_dr2_in_dr3.csv`, plus J2108+4516
      (item 9). Store the expected `source_id` per release, and check the
      match by ID, not just "something within 1 arcsec".
    - **"Within Gaia's sensitivity"** is easiest to define per release by
      only listing companions that have a known `source_id` in that
      release, rather than a G-magnitude cut.
    - **Today's known misses** (the 13 traced in the table above) would make
      it fail on day one. Mark each with `pytest.mark.xfail(strict=True,
      reason=...)` naming the cause (no ATNF PM, PMDEC sign typo, etc.). An
      unexpected miss then fails, and a fixed one shows as XPASS, which
      flags that the xfail should be removed.
    - **Two modes:** a fast offline version against a saved results file
      (a regression check after any filter or confirmation change), and a
      slow live-query version (mark it so it can be skipped by default),
      to run right after the DR4 release.
    - **Pairs with item 6:** on a failure, report which stage dropped the
      pulsar, not just that it's missing.
14. **Must-query list of pulsars with known optical companions.** File
    received 2026-11-19: `pulsars_w_known_optical_comps.txt` (repo root,
    one name per line, J or B names). These pulsars have known MS or WD
    optical companions and must always reach the Gaia query stage,
    bypassing every pre-query cut (poor ATNF position, missing PM, ATNF
    calling them isolated, ...). **Done 2026-12-01** (see "DR4 prep
    finished"); now `Binary_Pulsar_Distances/known_optical_companions.csv`. Traced through the cuts
    against ATNF v2.9.0:

    | Pulsar | Status |
    |---|---|
    | J1903+0327, B1259-63 (J1302-6350), J2108+4516 | pass all cuts already |
    | J0045-7319 (SMC), J1740-3052 | cut: no PM |
    | J1638-4725 | cut: no PM, position error 1.1"/3" |
    | J0210+5845 | cut: Dec error exactly 1.0" (cut is `< 1`), no timing `BINARY` model (47-yr orbit is optical); companion 15.8" from ATNF position |
    | J0435+3233 | **not in ATNF v2.9.0**; values from its discovery paper (below) |
    | ~~J2010+5845~~ | a typo for J0210+5845 (Annika, 2026-12-01) |

    Design (agreed in outline 2026-11-19):
    - Apply it as an override *after* the filters: union the must-query
      pulsars back in, flagged (e.g. `forced_query=True`), rather than
      special-casing each filter.
    - **Expanding search radius** (Annika, 2026-11-19): for must-query
      pulsars (and other special cases), if the first 1" query finds
      nothing, search again at a larger radius. **Save the position offset
      of the nearest likely source as a flag/column** (e.g.
      `nearest_offset_arcsec`), so far-off matches like J0210+5845's 15.8"
      are visible rather than silent. Radius steps and cap still to choose.
      A larger radius means more chance alignments, especially in the
      plane; DR4's `optical_pair` table may help there.
    - Pulsars with no PM (J0045-7319, J1740-3052, J1638-4725) can't be
      propagated to the Gaia epoch, so their search radius has to allow for
      the unknown motion (ties to item 4).
    - It overlaps items 5 (known binaries ATNF calls isolated) and 13 (the
      recovery test's seed list); probably one file serves all three. It
      may need optional per-pulsar columns (position, epoch, radius) for
      pulsars not in ATNF or with bad ATNF positions.
15. **False-alarm probability for every candidate (Annika, 2026-12-01;
    to develop later, not started).** Every pulsar that reaches the
    candidates list gets checked by hand anyway (item 12), so a wrong
    nearest source isn't fatal: the expanding search stops at the first
    radius with any source, so a chance source closer in can be taken for
    the companion, but the pulsar stays on the list rather than being cut.
    A per-pulsar false-alarm probability tells the manual check how much to
    trust each match. Notes for building it:
    - Basis: the local Gaia source density around each pulsar (e.g. a
      larger annulus query, or Gaia's own density maps), giving the chance
      of at least one unrelated source within the radius actually used
      (`search_radius_arcsec`) or within `offset_arcsec`. It matters most
      for expanded radii and in the Galactic plane.
    - Could also use magnitude (bright sources are rarer), DR4's
      `optical_pair` table, and PM/parallax agreement to turn it into a
      likelihood ratio rather than a pure positional probability.
    - Output: a column per candidate (and per pulsar), shown in the
      notebook tables and the literature-vetting record.

## DR4 prep finished (2026-12-01)

Done the day before release, offline only (the archive was down), in
the `pygedm` env. 58 offline tests pass. The live pipeline test hasn't
been run since. A dry run of the whole pipeline on
`atnf_snapshot_v2.9.0.csv`, with `psr_to_gaia` faked, worked end to end.

- **DR4 reference epoch J2017.5**, from ESA's DR4 page
  (https://www.cosmos.esa.int/web/gaia/dr4), now in `GAIA_RELEASES["dr4"]`.
- **Item 7 (GC filter): done.** `filter_in_globular()` also drops pulsars
  whose ATNF `assoc` says `GC` (`use_assoc=True`). On v2.9.0 that removes
  the 19 cluster pulsars the name list missed (228 -> 209).
- **Item 3 (orbital term): on by default.** `include_orbital_pm=True`.
  New `add_binary_params()` takes orbits from the snapshot's own
  `pb_d`/`a1_lts`/`ecc` columns (median companion mass from the mass
  function, which reproduces ATNF's MEDMASS exactly). No psrqpy needed, so
  it works in the `pygedm` env. It falls back to `fetch_atnf_binary_params()`
  for text exports, and skips with a warning if psrqpy is missing. On the
  saved DR3 results it flips exactly B1259-63 and J2032+4127, as before.
  `full_crossmatch_results.csv` has **not** been rewritten.
- **Item 8 (binarity flags): done, flags only.** `add_binarity_flags()`
  adds `high_ruwe` (> 1.4), `significant_excess_noise` (sig > 2),
  `gaia_non_single_star` and `binarity_hint`. Never a cut. The cone search
  already keeps every Gaia column, so DR4's `astrometry_origin` comes
  through. Still to do: prefer NSS astrometry over `gaia_source` values for
  NSS sources.
- **Item 4 (position-only mode): done.** `matching_pipeline()` no longer
  drops pulsars without a PM (`require_proper_motion=False`). They're
  searched at their catalogue position with radius `1" + 30 mas/yr x
  |Gaia epoch - posepoch|` (`no_pm_assumed_masyr`), and flagged
  `position_only=True` with `pm_provenance="none"`. This adds 131 pulsars
  on v2.9.0.
- **Item 14 (must-query list): done.**
  `Binary_Pulsar_Distances/known_optical_companions.csv` replaces
  `pulsars_w_known_optical_comps.txt` (the `.txt` is now unused; delete it
  when convenient). The new file has a required `name` (J or B name) plus
  optional columns that override or supply values: sexagesimal
  `raj`/`decj`, `raj_err_s`, `decj_err_arcsec`, PMs (with `pm_method`),
  `posepoch_mjd`, `dm`, orbit, `ref`, `gaia_dr3_source_id` (the expected
  companion, for item 13) and `notes`. `add_known_companions()` sets
  `forced_query`, appends non-ATNF pulsars (`in_input_catalogue=False`),
  and `matching_pipeline()` unions them back in after the cuts
  (`force_known_companions=True`). On v2.9.0 that adds J0210+5845 and
  J1638-4725.
- **Expanding search radius: done.** In `get_matches()`, a forced pulsar
  whose search is empty is re-searched at 3", 10", then 30"
  (`expand_radii_arcsec`). It stops at the first radius with any source,
  so a chance source close in could hide the real one further out. Every
  match row has `search_radius_arcsec`, `offset_arcsec` (from Gaia's
  `dist`) and `nearest_offset_arcsec`.
- Total to query on v2.9.0: **342** (209 with PM, 131 position-only, plus
  J0210+5845 and J0435+3233).

### PSR J0435+3233 (added 2026-12-01)

Yang et al. 2026, "The PSR J0435+3233 Triple System",
https://arxiv.org/abs/2608.01227 (values given by Annika, checked against
the paper's Table 1). An extreme gamma-ray MSP in a hierarchical triple:
an inner 8.0-d orbit with a He white dwarf, and an outer 73.5-yr orbit with
a G-type subgiant tertiary (0.98(12) Msun, 2.1(4) kpc). Not in ATNF v2.9.0,
so its whole entry lives in `known_optical_companions.csv`.
- FAST timing (Table 1): RA 04h35m33.760877(3)s, Dec +32d33'07.93339(18)",
  PMRA 1.31(4), PMDec -3.2(2) mas/yr, data span MJD 59101-60877, single
  reference epoch MJD 59997.5 (used as `posepoch_mjd`), DM 37.32427(7),
  Pb1 7.9981682063(4) d, x1 7.97814982(10) lt-s, e1 0.000162850(15).
- Tertiary in Gaia DR3: source 171833395176138240, G = 16.65, parallax
  0.466(78) mas, PM 0.694(84), -3.530(63) mas/yr, about 10 mas from the
  pulsar at MJD 59997.5.
- **Expect `pm_match=False` for the true companion.** The tertiary's PMRA
  differs from the pulsar's by about 6.6 sigma, because both move on the
  73-yr outer orbit. `add_orbital_pm_term` only knows the inner orbit
  (0.0006 mas/yr), so it can't absorb this. Like J0337+1715, it's a
  "pm_match is a flag, not a cut" case. DR4's `nss_multiple_orbits` or
  epoch astrometry could fit the outer orbit.

## Literature PMs filled in (2026-11-19)

Annika compiled literature PMs for the 11 pulsars in `independent_pm.csv`
(via a Claude Sheets copy: https://claude.ai/artifact/K9zWmuB4sLFR95jrbkLrUJ;
its J1431-4715 row still holds values for the wrong source, ignore them;
the CSV is the source of truth). The CSV has a new required **`method`**
column (`timing` / `VLBI` / `optical`). `apply_pm_overrides()` writes it to
a `pm_method` column, and `confirm_proper_motion()` takes provenance from
it for overridden rows (`PM_OVERRIDE_METHODS`), so an optical literature PM
(PPMXL, UCAC4, ...) is never counted as independent. Refs are author-year
strings, not ATNF codes, which is fine (only the method matters now).

| Pulsar | Method, ref | vs. Gaia DR3 |
|---|---|---|
| J1012+5307 | VLBI, Ding et al. (2020b) | agrees (0.2σ, 2.0σ): **new independent confirmation** |
| J0337+1715 | timing, Archibald et al. (2018) | RA 4.9σ, **Dec 25.7σ**: now `pm_match=False` |
| J1048+2339 | optical (PPMXL), Roeser et al. (2010) | agrees, not independent |
| J1417-4402 | optical (UCAC4), Strader et al. (2015) | agrees, not independent |
| J1653-0158 | optical?, Romani et al. (2014) | agrees, not independent |

The others (J1227-4853, J1431-4715, J1723-2837, J2032+4127, J2129-0429,
J2339-0533) have no independent PM in the literature. J1431-4715 briefly
had a value that turned out to be for the wrong source.

`full_crossmatch_results.csv` was updated in place: ATNF ref columns merged
in, overrides applied, `confirm_proper_motion()` re-run. The pre-change copy
is `full_crossmatch_results.pre_independent_pm.csv`. The orbital-motion term
is still **not** applied to it. `pm_match=True` goes from 13 to 12 (J0337+1715
drops). **Independent + reliable parallax: J0437-4715, J1012+5307,
J1023+0038** (3; B1259-63 would make 4 once the orbital-term rewrite is
done). `galactic_projections.ipynb` hasn't been re-run since.

**J0337+1715 (the triple system) is unexplained.** Annika's view: the
discrepancy is probably real physics/systematics of the triple. But the
outer orbit (P_b2 = 327.26 d, A1_2 = 74.67 lt-s, i ~ 39°) puts the inner
binary on a ~0.24 AU orbit, ≤0.22 mas at the near-side parallax. The
orbital bias on Gaia's PM is then ≤0.2-0.4 mas/yr, with an absolute
ceiling (peak orbital angular speed) of 1.5 mas/yr (3.3 even at sin i =
0.3). The inner 1.6-d orbit is negligible. The Dec offset is 6.6 mas/yr, so
the triple's orbits can't explain it on their own. Still open. VLBI has
reportedly been taken but not published; that would settle it. The live
ATNF PM (4.8 ± 0.5, -4.4 ± 0.5, `jkc+18`) is just Gaia DR2. Hipparcos is
out (G = 18.05), but DR4 epoch astrometry spans ~6 cycles of the 327-d
orbit and could fit the outer orbit directly.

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

## ATNF via psrqpy (2026-11-19)

Item 9's resolution. `atnf.py` now has:
- `fetch_atnf_catalogue(snapshot_dir=".")`: psrqpy downloads ATNF's own
  full-database tarball (same data as the web page), checking for a newer
  version (`checkupdate=True`). It converts to the pipeline's column schema
  and **saves a snapshot CSV** named by version (`atnf_snapshot_v2.9.0.csv`).
  The first 17 columns match `read_atnf_long_with_errors()`. Extra
  columns: `bname`, `pos_ref`, `pb_d`, `a1_lts`, `ecc` (+ errors),
  `bincomp`, `assoc`, `psr_type`, `atnf_version`. `version="2.8.1"` pins
  an old one.
- `read_atnf_snapshot()` needs no psrqpy (works in the `pygedm` env), and
  `read_atnf()` accepts either a snapshot or a text export (it checks for a
  `jname,` header). `matching_pipeline()` now reads its input with
  `read_atnf()`, so **pass it a snapshot for the DR4 run**.
- psrqpy reads errors in last-digit units, so **item 11 is fixed for
  snapshots**: J1812-20's Dec error comes out as 300", and J1738+0333's RA
  error as a real 6e-6 s rather than 0. Exactly-0 errors (4 RAJ) are
  treated as unknown, and a missing POSEPOCH falls back to PEPOCH.
- psrqpy is optional (imported only inside the fetch functions) and isn't
  in the `pygedm` env. Workflow: fetch the snapshot in the main env, run
  the pipeline on it in the `pygedm` env.

**First fetch found ATNF v2.9.0** (4503 pulsars; we'd been using v2.8.1,
4393). Snapshot `atnf_snapshot_v2.9.0.csv` is in the repo root (not
gitignored; ~1 MB, Annika to decide whether to commit). Filter chain,
old export vs v2.9.0: all 3320 -> 4503, position 1844 -> 2212, binary
292 -> 437, PM 151 -> 291, not-GC 139 -> **227 to query** (89 new,
including J2108+4516; J0636+5129 renamed J0636+5128). So a DR4 run is
~60% longer than the DR3 one. Also:
- **19 globular-cluster pulsars get past `gc_pulsar_names.csv`** (47 Tuc
  E/J/U/X, Terzan 5 ao/ap/aq/au/ax, M15 C, NGC 6752 A, J1518+0204B,
  J1623-2631, J1641+3627B, J1740-5340A, J1750-3703A, J1804-0735,
  J1807-2459B, J1911+0101A). ATNF's `ASSOC` column flags every one as
  `GC`. **Item 7's fix: filter on `assoc` containing `GC`** instead of the
  name list. Not done yet.
- 25 of the 227 have a Gaia-derived ATNF PM (`OPTICAL_PM_REFERENCES`), so
  they get `pm_provenance=optical` (many of them are the GC pulsars,
  through `vb21`).
- `pb_d`/`bincomp` would also let `filter_binary()` keep binaries with no
  timing `BINARY` model (J0210+5845; item 5). Not done yet.
- `fetch_atnf_binary_params()` still queries psrqpy separately; it could
  read the snapshot's orbital columns instead.

## Planned: Gaia DR4 re-run (release 2026-12-02)

Gaia DR4 is due out on **2026-12-02**. Annika wants to re-run the ATNF
cross-match on it as soon as it's public, so the prep work needs to be done
*before* release day.

**Once DR4 is live and its values are confirmed, make it the default
release** (Annika, 2026-11-19): set `DEFAULT_GAIA_RELEASE = "dr4"` in
`eliminating.py` and update the docstrings/README that say DR3 is the default.

**ESA's DR4 table list** (`cosmos-datatable-export.csv`, repo root, exported
by Annika 2026-11-19 from ESA's DR4 data-model pages). What it settles and
raises:
- **Time span 2014-07-25 to 2020-01-20** (66 months, from `science_alerts`):
  `GAIA_RELEASES["dr4"].baseline_yr = 5.49` is filled in from this. The
  table names have no schema prefix, so `gaiadr4.` is still a guess.
- **Reference epoch J2017.5**, from ESA's DR4 content page
  (https://www.cosmos.esa.int/web/gaia/dr4, checked 2026-12-01), now set in
  `GAIA_RELEASES["dr4"]`, so DR4 is no longer locked. Still confirm the
  schema name and the per-row `ref_epoch` against the live archive on
  release day.
- **`gaia_source` is a subset in DR4.** It has 2.0 billion rows, "sources
  considered to have both high-quality astrometry and high-quality
  photometry". `all_source_astrometry` (+ `all_source_photometry`,
  `all_source_flags`) has 2.79 billion: "nearly all sources". Under
  completeness over purity, a faint companion might be only in
  `all_source_*`. **Decide which to cone-search** (or search both). This is
  probably the most important DR4 design question.
- **Source IDs aren't stable**: `dr3_neighbourhood` says not to look up a
  DR3 source in DR4 by the same `source_id`. The DR3-vs-DR4 comparison and
  the item 13 recovery test must go through this table.
- **Relevant new or expanded tables:** `nss_two_body_orbit`,
  `nss_acceleration_astro`, **`nss_multiple_orbits`** (>2 bodies, e.g.
  J0337+1715), **`nss_masses`**, `epoch_astrometry` / `epoch_photometry`
  (DataLink, per source), `vari_eclipsing_binary`,
  **`vari_compact_companion`** (6,224 compact-companion candidates; worth
  cross-matching against pulsars directly), **`optical_pair`** (chance
  alignments; useful against false positives from bigger search radii),
  `spurious_signal`, and `rvs_two_body_orbit`.

**DR4 tables ranked by importance to this project** (from
`cosmos-datatable-export.csv`, 2026-11-19; names without the unconfirmed
`gaiadr4.` prefix):

*Essential: the cross-match itself.*
1. **`gaia_source` and/or `all_source_astrometry`** (+ `all_source_photometry`,
   `all_source_flags`): what we cone-search. `gaia_source` is only the
   high-quality subset (2.0 B of 2.79 B sources). Completeness over purity
   argues for `all_source_*`, at least as a second pass for pulsars with no
   `gaia_source` match. Decide before the run.
2. **`dr3_neighbourhood`**: DR4 <-> DR3 source mapping (IDs aren't stable).
   Needed for the DR3-vs-DR4 comparison and the item 13 recovery test.

*High value: confirming candidates and new science.*
3. **`nss_two_body_orbit`**, **`nss_acceleration_astro`** and
   **`nss_multiple_orbits`**: an orbit or acceleration solution for a
   candidate is strong evidence of a real companion. Gaia's orbital period
   can be compared with the timing `pb_d`, and for NSS sources the NSS
   astrometry beats the single-star values (item 8). `nss_multiple_orbits`
   covers triples like J0337+1715.
4. **`nss_masses`**: masses from Gaia orbit solutions. Directly relevant to
   the pulsar-mass idea (Hipparcos-Gaia section).
5. **`epoch_astrometry`** (DataLink, per source): lets us fit the
   companion's orbit ourselves (J0337+1715's 327-d outer orbit, J2108+4516,
   B1259-63) and is the DR4 route to masses for systems too faint for
   Hipparcos.
6. **`epoch_photometry`** (DataLink): light curves of spider companions
   folded on the timing period (the undergrad-project idea), plus
   irradiation/ellipsoidal checks that a candidate really is the companion.

*Useful: false positives, vetting and finding new candidates.*
7. **`optical_pair`**: known chance alignments. Matters more once the search
   radius expands (item 14).
8. **`vari_compact_companion`** (6,224 compact-companion candidates) and
   **`vari_eclipsing_binary`**: cross-match these against ATNF directly,
   both as independent support and to find companions the positional
   search misses.
9. **`spurious_signal`** and **`all_source_flags`**: quality checks for
   individual candidates.
10. **`ap_xp`** (GSP-Phot, FLAME), **`ap_hot`**, **`ap_class`**: companion
    classification (WD / MS / Be). Remember GSP-Phot distances failed for a
    WD in DR3 (J0337+1715), so use them for typing, not distances.
11. **`rvs_two_body_orbit`** / **`all_source_rvs`**: radial-velocity orbits for
    bright companions (Be/OB systems like B1259-63, J2108+4516).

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

**Code prep: done (2026-11-19).** Annika is researching DR4's schema
herself. In `eliminating.py`:
- **Release config.** `GaiaRelease` (name, table, `epoch_jyear`,
  `baseline_yr`) and `GAIA_RELEASES = {"dr3": ..., "dr4": ...}`.
  `get_gaia_release()` **refuses a release whose epoch or baseline is still
  `None`**, so DR4 can't be run until its values are filled in from ESA's
  docs. Guessing the epoch would silently shift every search position. The
  `"dr4"` table name `gaiadr4.gaia_source` is also a guess, so confirm it.
  `psr_to_gaia()`, `get_matches()` and `matching_pipeline()` take
  `gaia_release=` (default `"dr3"`). The table is now passed to
  `cone_search_async(table_name=...)` instead of setting the global
  `Gaia.MAIN_GAIA_TABLE`. `matching_pipeline()`'s `gaia_baseline_yr`
  defaults to the release's own. `GAIA_DR3_BASELINE_YR` is kept as an alias.
- **Per-release files.** `release_output_paths("dr4")` gives
  `full_crossmatch_dr4_results.csv` / `full_crossmatch_dr4_checkpoint.csv`.
  Every match row gets a `gaia_release` column. Two guards:
  - a checkpoint records its release in a `<checkpoint>.release` sidecar,
    and resuming it with another release is refused (so is one with
    progress but no sidecar);
  - `matching_pipeline()` refuses to overwrite an `output_file` whose
    `gaia_release` differs or is missing.

  The existing DR3 artifacts were tagged by hand (`gaia_release=dr3` column
  added to `full_crossmatch_results.csv`, `full_crossmatch_checkpoint.csv.release`
  written), but **kept their old unsuffixed names**, since
  `galactic_projections.ipynb` reads `full_crossmatch_results.csv`. Rename
  both and update the notebook when it's next re-run.
- **HTTP 429.** astroquery raises a bare `requests.HTTPError("Error 429:
  ...")` with no status code, so `_is_rate_limited()` matches the message.
  A 429 waits `rate_limit_wait_seconds` (300) **without using up
  `max_retries`**, up to `max_rate_limit_waits` (12, i.e. an hour). After
  that it raises `GaiaRateLimitError`, which `get_matches()` lets stop the
  run rather than marking every remaining pulsar as failed. Resume it from
  the checkpoint.
- Not done, possibly worth it: the 429s come from timed-out *async* jobs
  piling up in the queue. Synchronous queries (`Gaia.launch_job`) were fast
  (~1 s) and may avoid the queue entirely. Test before the archive goes
  down if there's time.

Budget run time from the DR3 run: a few hours serial for ~139 pulsars, and
the archive is likely to be slow and overloaded right after release.

**Archive downtime: the Gaia ESA Archive is down from 2026-11-25 12:00 CET
until the DR4 release on 2026-12-02 12:00 CET** (seen in a banner the
archive returned to queries on 2026-11-18). Any live DR3 queries needed to
test the DR4 prep (refactor, 429 handling, binarity columns, a refreshed
ATNF export per to-do item 9) must happen **before Nov 25**.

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
  **PSR J2108+4516** (found 2026-11-18, see to-do item 9) is another good
  candidate: G = 10.98 OB-star companion, P_b = 269 d, 22σ parallax, and
  `astrometric_excess_noise_sig` = 16 (consistent with orbital motion).
  G ~ 11 is near Hipparcos's faint limit, so check whether it's in the
  Hipparcos-Gaia acceleration catalogues above.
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
