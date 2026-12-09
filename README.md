# A scalable Bayesian framework for modern sea-level inference

Code accompanying:

> D. A. Heathcote, T. Holland, A. M. Mag, M. E. Tamisiea, S. Coulson, S. Dangendorf,
> A. J. Lloyd, A. Mashayek, J. X. Mitrovica & D. Al-Attar,
> *A scalable Bayesian framework for modern sea-level inference*,
> Geophysical Journal International (2026).

This repository contains the scripts that produce **every result and figure of the revised
paper**, together with a statement of the formulation that they implement
([`FORMULATION.md`](FORMULATION.md)). No observational data are inverted in the paper: every
experiment is synthetic. The prior and noise models are, however, built from published data
products, which the scripts download and reduce (see [Data](#data)).

The scripts of the paper as first submitted, which used a different model and simpler prior
and noise distributions, are in the history of this repository (commit `5e7a145`).

## What the code does

The paper sets out an infinite-dimensional Bayesian framework for inferring modern-day
sea-level change and surface mass redistribution from satellite gravity and ocean altimetry,
built on gravitationally self-consistent sea-level physics and adjoint sea-level theory. The
unknowns are four fields, each a change between two consecutive annual means: the thickness
of the ice sheets, the water stored on the remaining land, the steric sea-level change and
the direct manometric sea-level change. Coastlines and ice margins enter through the forward
operator. All of the numerics are matrix-free.

The experiments, in the order of the paper:

- **The prior** (Section 3). `prior_fit.py` fits the scale and exponent of each prior to the
  spectrum of its source, through the geographic support of the field.
- **The errors of standard estimators** (Section 4). `grace_bias.py` computes the whole
  error, under the prior, of a representative estimate of regional mass change by the method
  of Wahr, Molenaar & Bryan (1998) ("WMB"), and `altimetry_bias.py` that of the spatial
  average of altimetry data as an estimate of global mean sea-level rise (GMSLR).
- **Synthetic inversions with the truth drawn from the prior** (Sections 6.1 and 6.2).
  `grace_inversion.py` inverts synthetic satellite gravity data, with regional averages of
  the load, the degree-one coefficients, covariance functions and the sensitivity of each
  result to the prior. `joint_inversion.py` inverts gravity data alone, altimetry data alone
  and the two together for the same truth, and decomposes global and regional sea-level
  change into steric and manometric parts. `altimetry_inversion.py` is the altimetry case on
  its own; `joint_inversion.py` covers it, and it supplies no result of the paper.
- **Inversions of truths not drawn from the prior** (Section 6.3). `grace_coverage.py` tests
  the gravity inversion and the WMB estimate on thirteen one-year changes of the ESA Earth
  System Model, version 3.0, and `joint_inversion.py` (with `--mismatch-years`) tests the
  joint inversion on the same years, with the steric change from the EN4 analyses.
- **Numerical checks** (Section 5.2). `truncation_check.py` tests the truncation of the
  calculations, `preconditioner_study.py` measures the altimetry solution as the data grow
  denser, and `joint_inversion.py` (with `--low-rank-posterior`) builds the low-rank
  posteriors.

## Repository layout

```
FORMULATION.md              the formulation that the scripts implement
pyproject.toml, poetry.lock the environment
scripts/
  run_all.sh                driver: one consistent set of arguments for the six experiments
  server_runs.sh            driver: the runs of the paper, stage by stage
  study_options.sh          the same configuration, for preconditioner_study.py
  timed.py                  wall time and peak memory of a command
  common.py                 the model, operators, priors, noise and solvers shared by all
  figures.py                the figures shared by the experiments
  prior_fit.py              Section 3.4: the fit of the priors to their sources
  grace_bias.py             Section 4.2: the errors of the WMB estimate
  altimetry_bias.py         Section 4.3: the error of the spatial average of altimetry
  grace_inversion.py        Section 6.1: inversion of satellite gravity
  altimetry_inversion.py    inversion of altimetry alone (no result of the paper)
  joint_inversion.py        Sections 6.2 and 6.3.2, and the low-rank posteriors of 5.2.5
  grace_coverage.py         Section 6.3.1: gravity, truths not drawn from the prior
  truncation_check.py       Sections 3.5 and 5.2.1: the truncation
  preconditioner_study.py   Section 5.2.3: preconditioners, and the altimetry solution
                            against the spacing of the data
  vecchia.py                the sparse nearest-neighbour inverse used for the altimetry block
  esm_loads.py              data: loads of the ESA Earth System Model
  en4_steric.py             data: steric sea-level change from the EN4 analyses
  grace_covariance.py       data: the error covariance of ITSG-Grace2018
  gia_statistics.py         data: the error of the GIA correction (Caron et al. 2018)
  ddk_filter.py             data: the DDK filters
  output_plots_*/           generated figures and metrics (created on first run, not tracked)
```

`common.py` holds the shared machinery and is the place to start when reading the code,
alongside `FORMULATION.md`. Six further scripts are kept as they stood when the experiments
were developed and supply no result of the paper: `esm_figures.py`, `grace_noise_figures.py`,
`grace_heldout.py`, `grace_mascon.py`, `gia_ensemble.py` and `recycling.py`.

## Installation

Requires **Python 3.12 or later** and [Poetry](https://python-poetry.org/) (>= 2.0).

```bash
git clone https://github.com/danielheathcote/heathcote2026-bayesian-sl.git
cd heathcote2026-bayesian-sl
poetry install
```

Poetry is configured (`poetry.toml`) to create the virtualenv in-project at `.venv/`. The
dependencies are [`pyslfp`](https://github.com/da380/pyslfp), which brings
[`pygeoinf`](https://github.com/da380/pygeoinf), `pyshtools`, `numpy`, `scipy`, `matplotlib`
and `cartopy` with it, and `gsw` and `pandas`, which only the data stage uses. `poetry.lock`
pins `pyslfp` 4.3.1 and `pygeoinf` 2.5.1, the versions with which the results of the paper
were obtained (with `planetmodel` 3.0.0, `pyshtools` 4.14.1, `ducc0` 0.41.0, `numpy` 2.5.3,
`scipy` 1.18.1 and Python 3.12.13).

`poetry install` does not build this project itself: `pyproject.toml` sets
`package-mode = false`, since the repository is a collection of scripts and not a library.
The scripts import one another as plain siblings, and the drivers change to `scripts/`
themselves.

Without Poetry, any Python 3.12 environment with `pyslfp>=4.3.1`, `gsw` and `pandas`
installed will do; point the drivers at it with `PYTHON=/path/to/python`.

## Data

The prior and noise models, and the truths of Section 6.3, are built from published data
products. One command fetches and reduces them all:

```bash
cd scripts
poetry run ./server_runs.sh data
```

| Product | Used for | Script |
| --- | --- | --- |
| ESA Earth System Model, 1995–2006 (Dobslaw et al. 2015) and version 3.0, 2007–2020 (Shihora et al. 2026) | the priors of the ice, the land water and the direct manometric sea-level change; the truths of Section 6.3 | `esm_loads.py` |
| EN4 analyses of temperature and salinity, EN.4.2.2 (Good et al. 2013) | the steric prior; the steric truths of Section 6.3.2 | `en4_steric.py` |
| ITSG-Grace2018 normal equations to degree 96 (Mayer-Gürr et al. 2018; Kvas et al. 2019) | the error covariance of the gravity data | `grace_covariance.py` |
| Statistics of the GIA correction (Caron et al. 2018) | the error of that correction in both data sets | `gia_statistics.py` |
| DDK filters (Kusche 2007; Kusche et al. 2009) | the WMB estimate | `ddk_filter.py` |

The downloads are large: the archives of the Earth System Model are about 0.5 GB for each
component and year, the normal equations 24 files of 0.44 GB, and the GIA statistics 1.3 GB
of text. Each is reduced as it arrives, and what is kept comes to about 1 GB. The data go
to `~/.pyslfp_data`, beside the Love numbers, ice models and region outlines that `pyslfp`
downloads on demand, or to the folder named by `PYSLFP_DATA`. On a machine whose home
directory is a network share, keep both the environment and the data on a local disk.

The first run also needs network access for `pyslfp`'s own data and for the coastlines that
`cartopy` fetches for the maps. Both are cached.

## Running

### A quick check

`FAST=1` runs everything at low resolution (degree 64, gravity data to degree 32, altimetry
at 8° spacing), in minutes:

```bash
cd scripts
FAST=1 poetry run ./run_all.sh all
```

It needs the data above. The results are qualitatively right but are **not** those of the
paper, and the run says so on its first lines.

### The six experiments

`run_all.sh` runs the experiment scripts with one consistent set of arguments, those of the
paper, and handles the interaction between threading and the scripts' own process-level
parallelism.

```bash
poetry run ./run_all.sh                 # grace_bias, altimetry_bias, grace_inversion, joint_inversion
poetry run ./run_all.sh all             # adds grace_coverage and altimetry_inversion
poetry run ./run_all.sh list            # show the script sets and exit
poetry run ./run_all.sh grace_bias joint_inversion   # exactly these, in order
```

The settings are environment variables. The main ones:

| Variable | Default | Meaning |
| --- | --- | --- |
| `PYTHON` | `python` | Interpreter to use. |
| `CPU_BUDGET` | physical cores less one | Cores the run may use. Set it on a shared machine. |
| `N_THREADS`, `MAX_JOBS` | `1`, `CPU_BUDGET / N_THREADS` | Threads for each worker process, and the number of workers. |
| `PARALLEL` | `1` | `0` runs the scripts serially. |
| `SEED` | unset | Every random draw of every script from this seed, so that a run can be repeated. |
| `FAST` (or `TEST`) | `0` | `1` selects the low-resolution settings. |
| `LMAX`, `OBS_DEGREE_VAL`, `SPACING` | `383`, `96`, `1.0` | Truncation degree, degree of the gravity data, spacing of the altimetry data in degrees. |
| `OCEAN_CASE` | `partly` | The ocean in the gravity-only experiments: `partly` is the ocean-removed case of the paper (a residual of 2 mm), `full` the ocean present in full. |
| `ICE_MODULATION` | `margin` | `none` gives the uniform ice prior. |
| `TRUTH_MEAN`, `PRIOR_TRUTHS`, `LESS_DEGREE_ONE` | `kept`, `0`, `0` | The cases of `grace_coverage.py`: the mean ice change removed from the truths (`ice-removed`), truths drawn from the prior, degree one not scored. |
| `MISMATCH_YEARS` | unset | `"2007 2020"` adds the test of Section 6.3.2 to `joint_inversion.py`; `MISMATCH_PRIOR_TRUTHS` and `MISMATCH_TRUTH_MEAN` select its reference and diagnostic cases. |
| `LOW_RANK` | unset | `"3000 12000"` adds the low-rank posteriors to `joint_inversion.py`. |
| `INV_EXTRA` | unset | Replaces the extra options of the inversion scripts. |

The header of `run_all.sh` lists the rest, and the arrays near its top hold the parameters of
the priors and the noise, each with a comment on where it comes from. Each script is also a
standalone `argparse` program: `python grace_inversion.py --help` lists every option.

### The runs of the paper

`server_runs.sh` makes the runs of the paper stage by stage, and copies the outputs of each
run, with its log, to a folder of `RESULTS` (default `scripts/results/`):

```bash
export SEED=2026 CPU_BUDGET=32
./server_runs.sh data          # once
./server_runs.sh prior-fit     # before production
./server_runs.sh production
./server_runs.sh cases
./server_runs.sh low-rank
./server_runs.sh spacing
./server_runs.sh truncation
```

| Stage | Folder of `RESULTS` | What it is | In the paper |
| --- | --- | --- | --- |
| `prior-fit` | (`output_plots_prior_fit/`) | the fit of the priors to their sources | Section 3.4, Fig. 2, Table B2 |
| `production` | `main/` | the six experiments, with the test of the joint inversion on the thirteen truths | Sections 4 and 6; Figs 1, 3, 5–13; Tables 1, 4–9 |
| `cases` | `coverage-prior-truths/` | gravity test, truths drawn from the prior | Table 8, first row |
| | `coverage-ice-mean-removed/` | gravity test, mean ice change removed | Table 8, third row |
| | `coverage-ice-uniform/` | gravity test, uniform ice prior | Table 8, fourth row |
| | `coverage-ocean-full/`, `coverage-ocean-full-less-degree-one/`, `inversion-ocean-full/` | gravity with the ocean present in full | Table 8, last two rows; Section 6.3.1 |
| | `joint-prior-truths/` | joint test, truths drawn from the prior | Section 6.3.2, the reference |
| | `joint-ice-mean-removed/`, `joint-manometric-mean-removed/` | joint test, a mean removed from the truths | Section 6.3.2 |
| | `coverage-ocean-removed/` | gravity test with a residual of 0.2 mm | not used |
| `low-rank` | `low-rank/` | the low-rank posteriors | Section 5.2.5, Table 3, Fig. 4 |
| `spacing` | `altimetry-spacing/` | the altimetry solution against the spacing of the data | Section 5.2.3, Table 2 |
| `truncation` | (`output_plots_truncation_check/`) | the truncation at degree 383 against degree 511 | Sections 3.5 and 5.2.1 |

The results of the paper were obtained with `SEED=2026` and `CPU_BUDGET=32` on a single
server with two 32-core processors (AMD EPYC 9334); `spacing` uses 16 cores.

## Which script makes which figure and table

File names are those in `output_plots_<script>/`. Numbers quoted in the text are in the
metrics files named here, or in the log of the run.

| In the paper | Script | Output |
| --- | --- | --- |
| Fig. 1: the prior of the ice sheets | `grace_bias.py` | `grace_bias_ice_prior.png` |
| Fig. 2: the priors against their sources | `prior_fit.py` | `prior_fit_paper.png`; `prior_fit.txt` |
| Fig. 3: a sample from the prior | `altimetry_bias.py` | `prior_sample_fields.png` |
| Table 1 and Section 4.2.2: errors of the WMB estimate | `grace_bias.py` | the log; `grace_bias_wmb_study.txt` |
| Section 4.3.2: error of the spatial average | `altimetry_bias.py` | the log |
| Table 2: altimetry solution against spacing | `preconditioner_study.py` | `altimetry-spacing/spacing.txt` |
| Table 3 and Fig. 4: the low-rank posteriors | `joint_inversion.py` | `joint_metrics.txt` (the section on the low-rank posteriors), `low_rank_eigenvalues.png` |
| Fig. 5: true load and estimates | `grace_inversion.py` | `grace_posterior_maps.png` |
| Fig. 6: covariance functions of the total load | `grace_inversion.py` | `grace_covariance_maps.png` |
| Fig. 7: densities of the regional averages | `grace_inversion.py` | `grace_regional_pdfs.png` |
| Tables 4 and 5: regional averages, degree one, prior sensitivity | `grace_inversion.py` | `grace_metrics.txt` |
| Fig. 8: true model and joint posterior | `joint_inversion.py` | `posterior_maps_joint.png` |
| Figs 9 and 10: covariance functions | `joint_inversion.py` | `covariance_comparison_Steric_North_Atlantic.png`, `covariance_comparison_Ice_WAIS.png` |
| Fig. 11: barystatic and steric parts of GMSLR | `joint_inversion.py` | `gmslr_split_ellipses.png` |
| Fig. 12: regional variances | `joint_inversion.py` | `regional_variance_dots.png` |
| Tables 6 and 7: GMSLR and its parts, prior sensitivity | `joint_inversion.py` | `joint_metrics.txt` |
| Table 8: gravity, truths not drawn from the prior | `grace_coverage.py` | `coverage_metrics.txt`, in `main/` and in the folders of `cases` |
| Fig. 13: one load with its estimates | `grace_coverage.py` | `coverage_maps_2020-01.png` |
| Table 9: joint inversion, truths not drawn from the prior | `joint_inversion.py` | `joint_mismatch.txt` |
| Sections 3.5 and 5.2.1: the truncation | `truncation_check.py` | `truncation_metrics.txt` |
| Tables B1 and B2: parameters of the noise and the priors | — | the arrays of `run_all.sh`; `prior_fit.txt` |

Every script also writes `settings.txt`, with the options of the run and the versions of the
libraries. The scripts write further figures that the paper does not use.

## Reproducibility

With `SEED` set, every random draw is taken from that seed: the synthetic truths, the noise,
the samples behind the maps of standard deviation, and the sketches of the low-rank
posteriors. Repeating the main experiments of the paper on the same machine, with the same
seed, number of cores and library versions, gave metrics files identical to the first. On
other hardware or with other versions, agreement to the last digit should not be expected.
Timings and memory vary with the load of the machine. Without `SEED` each run takes a fresh
draw.

Because the problems are linear and Gaussian, the posterior covariance does not depend on
the data. Posterior variances, covariance functions, prior shares and the errors of the
standard estimators under the prior are therefore the same for every draw of the truth; the
draw changes the particular truth, its data, and the posterior expectation conditioned on
them.

## Outputs

Each script writes to `output_plots_<script>/` beside the scripts, created on first run and
overwritten by the next. Nothing generated is tracked in git. `server_runs.sh` copies each
run's outputs, with its log, into a folder of `RESULTS`, so that the cases do not overwrite
one another.

## Computational cost

On 32 cores of the server named above, at degree 383:

| Run | Time |
| --- | --- |
| `grace_bias.py` | about 25 min |
| `altimetry_bias.py` | 1 to 2 min |
| `grace_inversion.py` | 30 to 55 min, of which 10 to 13 are the assembly of the gravity block |
| `grace_coverage.py` | about 40 min |
| `joint_inversion.py`, with the test on thirteen truths | about 1 hour |
| the low-rank posteriors (ranks 3000 and 12,000) | about 2.5 hours |

A solution of the central linear system takes about two seconds for the gravity data and
about fifteen for the joint problem, once the preconditioner is built. The unit of cost is a
solution of the sea-level equation, about a second on one core, and the tasks of every script
are independent of one another, so that the times fall roughly in proportion to the number of
cores. Memory grows with `LMAX` and with the number of workers: if a run is killed, lower
`MAX_JOBS` before lowering `LMAX`. The altimetry solution at 0.25° spacing, the largest
calculation, takes some 55 GB.

## Related software

The methods are implemented in two open-source libraries, both archived on Zenodo:

- [`pyslfp`](https://github.com/da380/pyslfp): the sea-level equation and its adjoint,
  loading Love numbers, and the forward operators.
- [`pygeoinf`](https://github.com/da380/pygeoinf): Hilbert spaces, Gaussian measures,
  matrix-free linear operators and Bayesian inversion.

What is general lives in those libraries. The scripts here assemble the model, the priors,
the noise and the preconditioners of the paper from them, run the experiments, and plot.
