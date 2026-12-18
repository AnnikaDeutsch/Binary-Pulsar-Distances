# PSRmatch (Binary-Pulsar-Distances)

Conventions for anyone (and any AI assistant) working in this repo. See
`README.md` for what the project does and how to install and run it.

## Git workflow for AI assistants: don't commit, don't merge, use a branch

- **Don't run `git commit`, `git push` or `git merge`** (or anything else that
  commits or merges, such as `git pull`, `git rebase`, `git cherry-pick`, or
  merging a pull request), even if it seems like the natural next step. The
  person you're working with commits and merges. Leave changes as
  working-tree edits for them to review.
- **Never work on `main`.** Before editing anything, check
  `git branch --show-current`. If it's `main`, say so and switch to a
  separate branch first (`git switch -c <topic>`, or an existing branch for
  that topic). Changes reach `main` through reviewed pull requests.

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
Older notes and commits use the old paths; they map as follows:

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
  path, so the tests need no install (useful in an environment where a pip
  install could disturb a fragile `pygedm` build).
- Pipeline outputs go in `data/results/`: pass
  `release_output_paths(release, prefix="data/results/full_crossmatch")`.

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

1. **Finish the original pipeline** (done): add the
   proper-motion-agreement confirmation step, then use confirmed matches to
   actually produce improved distance estimates. Producing and writing up
   results across a full pulsar sample is underway: a first full run has
   been done and `notebooks/galactic_projections.ipynb` plots its real output,
   styled after Jennings et al. (2018) Figure 2 — concrete next
   steps, roughly in order of effort: (a) resolve the `mwprop` NE2001/NE2025
   blocker (its model switch doesn't change the output) so the distance-comparison plot has all three DM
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

## Known open issues

- `pygedm` compiles a C extension and can fail to build (see the README's
  note on `pygedm`). It's only needed for `add_dm_distance()`; on some
  machines it lives in a dedicated environment.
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
