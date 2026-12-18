# PSRmatch
<img alt="GitHub release (latest by date including pre-releases)" src="https://img.shields.io/github/v/release/AnnikaDeutsch/Binary-Pulsar-Distances?display_name=tag&include_prereleases"> <img alt="GitHub" src="https://img.shields.io/github/license/AnnikaDeutsch/Binary-Pulsar-Distances"> <img alt="codeastro" src="https://img.shields.io/badge/June%202022-codeastro-blueviolet">

<!-- ABOUT THE PROJECT -->
## About PSRmatch
This package, PSRmatch, cross matches pulsars with Gaia to identify pulsar binary companions that are typically
detectable in the Gaia (optical) wavelengths. It does this by taking in a list of pulsars, running them through
a number of criteria to look at only those potentially useful in pulsar timing (position uncertainty, binary
status, not in a globular cluster, using ATNF's own `ASSOC` field), searching in a small radius around the positions of each of the remaining
pulsars (propagated to the Gaia epoch using each pulsar's proper motion, or searched position-only with a
wider radius when no proper motion is known), and gives back a list of any Gaia
sources found in that search. Pulsars with established optical companions
(`src/psrmatch/data/known_optical_companions.csv`, which can also supply literature positions and proper
motions, or whole entries for pulsars ATNF doesn't have yet) are always queried, whatever the cuts say, with a
search radius that expands until something is found; each match records its offset from the pulsar. These sources are potentially binary companions to some of the original input
pulsars.

![The PSRmatch pipeline: ATNF catalogue preparation, literature corrections, pre-query cuts, the Gaia cross-match, candidate quality flags, and distances](docs/diagrams/pipeline_diagram_slide.png)

A version with the function behind each step is in
[`docs/diagrams/pipeline_diagram_detailed.pdf`](docs/diagrams/pipeline_diagram_detailed.pdf).

The end goal is to use confirmed companions to improve distance estimates for the pulsars, since Gaia parallaxes
are often better constrained than pulsar-timing or dispersion-measure-based distances. **Project status:**
the full pipeline is implemented: position-based cross-matching against Gaia DR3, confirming candidates by
proper-motion agreement (`confirm_proper_motion`, which also flags whether the pulsar's catalogued proper
motion is an independent radio measurement or was taken from optical data of the companion;
`apply_pm_overrides` substitutes hand-compiled literature proper motions from `src/psrmatch/data/independent_pm.csv`, each
labelled by method (timing, VLBI or optical) so only measurements of the pulsar itself count as independent, and `add_orbital_pm_term`
allows for the companion's orbital motion biasing its Gaia proper motion in wide binaries, on by default,
using the snapshot's own orbital parameters), flagging astrometric hints of binarity (`add_binarity_flags`: RUWE,
excess noise, Gaia non-single-star solutions), and comparing Gaia-based distances
(`add_gaia_distance`) against DM-based distances (`add_dm_distance`, via the `pygedm` YMW16 model) and
transverse velocities (`add_transverse_velocity`). The Gaia data release is a parameter (`gaia_release=`, default DR3; see `GAIA_RELEASES`), and `release_output_paths()` gives each release its own results and checkpoint files, so a Gaia DR4 run can't overwrite DR3 results. Queries retry on transient archive errors and wait out the archive's HTTP 429 queue limit. A first full run against the ATNF catalogue has been
completed and plotted (`notebooks/galactic_projections.ipynb`), styled after and directly compared against
[Jennings et al. (2018)](https://ui.adsabs.harvard.edu/abs/2018ApJ...864...26J/abstract)'s Gaia DR2 companion
search; broadening that comparison and digging further into the
results is ongoing. The longer-term goal is to generalize the pipeline to cross-match other pulsar catalogues
(e.g. the MeerKAT Thousand Pulsar Array) against other optical surveys (e.g. PanSTARRS, OGLE), not just ATNF
against Gaia. See `CLAUDE.md` for the full current status and roadmap.

<p align="right">(<a href="#readme-top">back to top</a>)</p>

### Installation

1. Clone the repo
   ```sh
   git clone https://github.com/AnnikaDeutsch/Binary-Pulsar-Distances.git
   cd Binary-Pulsar-Distances
   ```
2. Install the package (editable, so local changes are picked up immediately)
   ```sh
   pip install -e .
   ```
   Optional extras: `dm` (`pygedm`, for DM distances), `atnf` (`psrqpy`, for fetching
   the live ATNF catalogue), `notebooks` (matplotlib, adjustText, Jupyter) and `dev`
   (pytest, Sphinx). For example, `pip install -e ".[atnf,notebooks,dev]"`.
3. Run the tests (offline, a few seconds; one test makes a live Gaia query)
   ```sh
   pytest
   ```

**Note on `pygedm`:** it compiles a C extension (the YMW16 Galactic
electron-density model) and can be finicky. If `pip install pygedm` fails to
build, or imports but raises `ModuleNotFoundError: No module named
'pkg_resources'` or `AttributeError: module 'scipy.integrate' has no
attribute 'simps'`, try installing it in a dedicated environment with
`pip install "setuptools<81" "scipy<1.14" pygedm` (newer `setuptools`/`scipy`
removed APIs `pygedm` still relies on). Then install this package there with
`pip install -e . --no-deps`, so pip doesn't upgrade those pins. The tests don't need it
installed at all: `pytest` finds the package in `src/` by itself. `add_dm_distance()` is the only
function in this package that needs `pygedm`; everything else works without it.

### Usage

Fetch the current ATNF catalogue (needs the optional `psrqpy` package), which also
saves a versioned snapshot such as `data/atnf/atnf_snapshot_v2.9.0.csv` so the run is
reproducible and can be repeated where `psrqpy` isn't installed:
```python
from psrmatch import fetch_atnf_catalogue, matching_pipeline, release_output_paths

fetch_atnf_catalogue(snapshot_dir="data/atnf")
paths = release_output_paths("dr3", prefix="data/results/full_crossmatch")
matching_pipeline("data/atnf/atnf_snapshot_v2.9.0.csv", paths["results"], checkpoint_file=paths["checkpoint"])
```
`matching_pipeline` also accepts an ATNF "long with errors" text export. A full run makes
one Gaia query per pulsar (a few hours for ~200 pulsars; ATNF v2.9.0 gives ~370 including
position-only pulsars, or ~210 with `require_proper_motion=True`); with a `checkpoint_file` it can
be interrupted and resumed. For Gaia DR4, pass `release_output_paths("dr4")` and `gaia_release="dr4"`. DR4 is searched in two passes, `gaia_source` and then the larger
`all_source_astrometry`; candidates found only in the second have `all_source_only=True`. Log in first with
`gaia_login()`, since the archive's anonymous queue fills up: put your user name and password on two lines of
`~/.gaia_credentials` and run `chmod 600 ~/.gaia_credentials`.

Pulsars whose ATNF position has no stated error are searched too, and their matches get `position_error_unknown=True`;
pass `keep_unknown_position_error=False` to leave them out. Their positions may be poor, so finding no match doesn't
rule out a companion.

<p align="right">(<a href="#readme-top">back to top</a>)</p>

## Repository layout

| Folder | Contents |
|---|---|
| `src/psrmatch/` | The package. `data/` holds the hand-curated CSVs it reads (known optical companions, literature proper motions, globular-cluster pulsars); `psrmatch.mplstyle` is the plot style, loaded with `plt.style.use("psrmatch.psrmatch")`. |
| `tests/` | The test suite (`pytest`) and its small input files in `tests/data/`. |
| `notebooks/` | Analysis notebooks: result plots, DR4 light curves, the J0337+1715 proper-motion comparison. They read from `data/` and save to `figures/`. |
| `data/` | ATNF snapshots (`atnf/`), reference tables (`reference/`), Gaia epoch photometry, and pipeline outputs (`results/`, not tracked by git). |
| `figures/` | Figures made by the notebooks. |
| `docs/` | Sphinx documentation and pipeline diagrams (`docs/diagrams/`). |
| `scripts/` | One-off scripts, e.g. the one that built the globular-cluster pulsar list. |
| `legacy/` | Superseded early code and its test files, kept for reference. |

## Documentation

Documentation is built with Sphinx and is not currently hosted anywhere public. To build and view it locally:
```sh
pip install -e ".[dev]"
cd docs
make html
open _build/html/index.html
```

<!-- CITATION -->
## Citing PSRmatch

If you use PSRmatch in your work, please cite it. [`CITATION.cff`](CITATION.cff) has the details, and GitHub's
"Cite this repository" button turns it into BibTeX. The DOI
[10.5281/zenodo.6711990](https://doi.org/10.5281/zenodo.6711990) covers all versions; to cite the exact version you
used, take that version's own DOI from the Zenodo page. Versions before 2.0.0 were released under the name Binary
Pulsar Distances; v1.1.0 ([10.5281/zenodo.6979155](https://doi.org/10.5281/zenodo.6979155)) is by Annika Deutsch and
Michelle Liu.

Please also cite the data PSRmatch uses. For the ATNF Pulsar Catalogue, its authors
[ask](https://www.atnf.csiro.au/research/pulsar/psrcat/psrcat_help.html) you to:
- cite [Manchester, Hobbs, Teoh & Hobbs (2005), AJ, 129, 1993](https://doi.org/10.1086/428488);
- give the web address, https://www.atnf.csiro.au/research/pulsar/psrcat;
- cite the original papers for individual measurements where practicable. The `pos_ref`, `pmra_ref` and `pmdec_ref`
  columns in PSRmatch's output hold ATNF's reference codes for the positions and proper motions.

State the catalogue version too, since its values change between releases (it's in the snapshot's file name and the
`atnf_version` column).

<p align="right">(<a href="#readme-top">back to top</a>)</p>

<!-- LICENSE -->
## License

Distributed under the MIT License. See `LICENSE.txt` for more information.

<p align="right">(<a href="#readme-top">back to top</a>)</p>

