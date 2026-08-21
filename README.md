# A scalable Bayesian framework for modern sea-level inference

Code accompanying:

> D. A. Heathcote, T. Holland, A. M. Mag, M. E. Tamisiea, S. Coulson, S. Dangendorf,
> A. J. Lloyd, A. Mashayek, J. X. Mitrovica & D. Al-Attar,
> *A scalable Bayesian framework for modern sea-level inference*,
> Geophysical Journal International (2026).

This repository contains the scripts that generate **all the results and figures in the
paper**. There is no observational data associated with the paper: every experiment is
synthetic, so the scripts are self-contained and reproduce the published experiments from
a fresh checkout. They do so up to the random draw described under
[Reproducibility](#reproducibility) below — results are equivalent to the published ones,
not identical with them.

## What the code does

The paper sets out an infinite-dimensional Bayesian framework for inferring modern-day
sea-level change and surface mass redistribution, built on gravitationally
self-consistent sea-level physics and adjoint sea-level theory. The numerics are
matrix-free — iterative solvers plus randomised low-rank decompositions — so the
inversions run at full observational resolution on a laptop.

The scripts fall into two groups, matching the structure of the paper.

**Error quantification for standard estimators** (Section 3). These compute analytical
Gaussian error distributions for two widely used estimators, showing that both carry
systematic biases and understated uncertainties:

- `grace_bias.py` — the Wahr, Molenaar & Bryan (1998) ("WMB") method for regional
  surface-mass averages from satellite gravity, which neglects the induced water load
  from the sea-level equation.
- `altimetry_bias.py` — the standard area-averaging estimator of global-mean sea-level
  rise (GMSLR) from ocean altimetry, evaluated against a three-component physical model
  (ice thickness, sterodynamic sea level, vertically averaged ocean density).

**Bayesian inversions** (Section 5). These invert synthetic observations for the
underlying model state and push the posterior forward onto quantities of interest:

- `grace_inversion.py` — inversion of synthetic GRACE/FO potential coefficients for the
  total surface mass load, head-to-head against WMB. Includes regional load averages,
  degree-one recovery, prior/posterior covariance maps and estimator-kernel diagnostics.
- `altimetry_inversion.py` — inversion of synthetic altimetry for the three-component
  ocean/ice state under exact ocean mass conservation.
- `joint_inversion.py` — the headline experiment: altimetry-only, GRACE-only and joint
  inversions run on the *same* synthetic scenario, so the information gain from each
  sensor can be read off directly. Quantities of interest are decomposed into the
  barystatic / steric / dynamic-manometric split of Gregory et al. (2019).

`altimetry_inversion.py` is the single-sensor altimetry case in isolation. It is not
needed to reproduce the paper — `joint_inversion.py` covers the altimetry-only case
alongside the others — and it is therefore excluded from the default `run_all.sh` set.

## Reproducibility

The synthetic true model and the observational noise are drawn afresh on every run: the
random seed is deliberately **not** fixed. Re-running these scripts therefore reproduces
the paper's results in the sense that matters — the same distributions, the same
information content, the same conclusions — but the numbers will not match digit for
digit, and the maps will not match pixel for pixel.

What this does and does not affect follows from the problem being linear and Gaussian. The
posterior covariance depends only on the forward operators, the prior and the noise
covariance — *not* on the data. The quantities that carry the argument of the paper
therefore do not depend on the draw at all: posterior variances and variance reductions,
covariance functions and maps, estimator kernels, and the analytical error distributions of
the two bias scripts. What the draw changes is the particular realisation — the synthetic
truth, the synthetic data, and hence the posterior expectations conditioned on them.

That is not a limitation, because the posterior expectation of one arbitrary draw is not
the object of interest. These are synthetic experiments about *uncertainty* — how much a
given observing system tells you about a given quantity — and that answer is the same on
every run. 

There is a second and much smaller source of variation, numerical rather than statistical:
the covariance work uses randomised low-rank decompositions, and the pointwise standard
deviation maps are Monte Carlo estimates controlled by `--std-samples`. Those quantities
are thus reproducible to the accuracy of the randomised algorithm rather than exactly, so
a reported variance reduction may move slightly between runs.

Should you need a run to be repeatable, `np.random.seed(...)` at the top of the script
concerned is sufficient: both the sampling and the randomised linear algebra draw through
NumPy's legacy global generator.

## Repository layout

```
scripts/
  run_all.sh                  driver: runs the scripts with one consistent argument set
  grace_bias.py               Section 3.1  — WMB method bias
  altimetry_bias.py           Section 3.2  — altimetry averaging bias
  grace_inversion.py          Section 5.1  — Bayesian GRACE inversion
  altimetry_inversion.py      Bayesian altimetry inversion alone (no paper figures)
  joint_inversion.py          Section 5.2  — joint GRACE + altimetry inversion
  grace_utils.py              physics setup, priors/noise and plotting for the GRACE scripts
  altimetry_utils.py          ditto for the altimetry scripts (3-component model, QoI operators)
  joint_utils.py              ditto for the joint inversion (reuses the two above)
  output_plots_*/             generated figures and metrics (created on first run, gitignored)
pyproject.toml, poetry.lock   the pinned environment
```

The `*_utils.py` modules hold the shared machinery: construction of the `EarthState` and
Sobolev model spaces, the fingerprint and observation operators, the prior and noise
measures, and the push-forward operators for the quantities of interest. Their module
docstrings document the model space and the sea-level terminology used throughout, and
are the right place to start when reading the code.

## Installation

Requires **Python 3.12** and [Poetry](https://python-poetry.org/) (>= 2.0).

```bash
git clone https://github.com/danielheathcote/heathcote2026-bayesian-sl.git
cd heathcote2026-bayesian-sl
poetry install
```

Poetry is configured (`poetry.toml`) to create the virtualenv in-project at `.venv/`.
The only direct dependency is [`pyslfp`](https://github.com/da380/pyslfp), which pulls in
[`pygeoinf`](https://github.com/da380/pygeoinf) along with `pyshtools`, `numpy`,
`scipy`, `matplotlib` and `cartopy`. `poetry.lock` pins `pyslfp` 2.0.3 and `pygeoinf`
1.8.9 — the versions used for the published results.

Note that `poetry install` does not build this project itself: `pyproject.toml` sets
`package-mode = false`, since the repository is a collection of scripts rather than a
library. The scripts import their `*_utils` modules as plain siblings, so they must be
run from within `scripts/`.

The first run needs network access: `pyslfp` downloads the PREM Love-number dataset and
the ice/basin shapefiles on demand, and `cartopy` fetches coastline data for the map
plots. Both cache locally, so subsequent runs are offline.

## Running

### Everything at once

`run_all.sh` is the intended entry point. It runs the scripts with a single consistent
set of arguments — the settings used for the paper — and handles the interaction between
BLAS/OpenMP threading and the scripts' own process-level parallelism.

```bash
cd scripts
poetry run ./run_all.sh                 # the default set (reproduces the paper)
poetry run ./run_all.sh all             # adds altimetry_inversion.py
poetry run ./run_all.sh list            # show the script sets and exit
poetry run ./run_all.sh grace_bias joint_inversion   # run exactly these, in order
```

`poetry run` puts the project virtualenv on `PATH`, which is how the script's default
`PYTHON=python` finds the right interpreter; alternatively set `PYTHON` explicitly. On
Windows, where there is no execute permission bit, run the script through WSL or Git Bash
as `bash run_all.sh`.

Parallelism is controlled by environment variables:

| Variable | Default | Meaning |
| --- | --- | --- |
| `PARALLEL` | `1` | Pass `--parallel --max-jobs` to each script. `0` runs everything serially. |
| `MAX_JOBS` | `cores / N_THREADS` | Cap on worker processes. |
| `N_THREADS` | `1` | Threads per process for the BLAS/OpenMP backends. |
| `PYTHON` | `python` | Interpreter to use. |
| `FAST` (or `TEST`) | `0` | `1` selects the reduced-resolution test settings (see below). |
| `LMAX` | `256`, or `64` under `FAST` | Maximum spherical harmonic degree. |
| `OBS_DEGREE_VAL` | `100`, or `32` under `FAST` | GRACE observation truncation degree. |
| `SPACING` | `1.0`, or `8.0` under `FAST` | Altimetry observation spacing, in degrees. |
| `STD_SAMPLES` | `100`, or `10` under `FAST` | Samples behind the joint inversion's posterior-std maps. |

```bash
MAX_JOBS=8 N_THREADS=2 poetry run ./run_all.sh    # 8 workers x 2 threads each
PARALLEL=0 poetry run ./run_all.sh                # serial
```

The threading variables must be exported before Python starts, because each backend reads
them at library load time — this is why the script sets them rather than the Python code.
The default of one thread per process is deliberate: these workloads scale better across
processes than across BLAS threads.

Resolution aside, the shared parameters live in clearly marked arrays near the top of
`run_all.sh` — prior orders and length scales, noise calibration, and the per-script plot
selections. Editing those arrays is the intended way to vary a run, since it keeps the
settings consistent across the scripts that share a parameterisation.

### Individual scripts

Each script is a standalone `argparse` program; `--help` lists every option with its
default.

```bash
cd scripts
poetry run python grace_inversion.py --help
poetry run python grace_inversion.py --lmax 128 --plot-pdfs
```

Defaults are chosen so a bare invocation does the physics but produces little output.
Plot selection is opt-in:

| Script | Plot flags | `--all` |
| --- | --- | --- |
| `grace_bias.py` | `--plot-maps` (the error-PDF figure is always produced) | — |
| `altimetry_bias.py` | `--plot-maps` (the error-PDF figure is always produced) | — |
| `grace_inversion.py` | `--plot-maps`, `--plot-pdfs`, `--plot-target-degree`, `--prior-sensitivity` | all four |
| `altimetry_inversion.py` | `--plot-maps`, `--plot-pdfs`, `--plot-regions`, `--plot-gmsl-split` | all four |
| `joint_inversion.py` | `--plot-maps`, `--plot-pdfs`, `--plot-regions`, `--plot-gmsl-split`, `--map-all-cases` | the first four, *not* `--map-all-cases` |

Two options control the expensive parts and default to "off":

- `--samples N` (bias scripts) draws `N` Monte Carlo samples to validate the analytical
  error distributions against. Default `0`, i.e. analytical results only.
- `--std-samples N` (inversion scripts) sets the number of samples behind the pointwise
  posterior standard deviation maps, computed by randomise-then-optimise. Default `0`,
  i.e. no standard deviation maps. `run_all.sh` uses `100` for the joint inversion,
  or `10` under `FAST=1`.

For the inversions, `--map-all-cases` renders the spatial maps for all three inversions
rather than the joint one only, and multiplies the mapping cost accordingly. The
quantity-of-interest outputs always cover all three cases regardless.

### Quick check: `FAST=1`

`FAST=1` (equivalently `TEST=1`) runs everything at reduced resolution, so a full pass
finishes in minutes rather than hours:

```bash
FAST=1 poetry run ./run_all.sh
```

It lowers four settings and announces itself on stdout, so a fast run cannot be mistaken
for a paper run at a glance:

| Setting | Paper | `FAST=1` |
| --- | --- | --- |
| `--lmax` | 256 | 64 |
| `--obs-degree` | 100 | 32 |
| `--spacing` | 1.0° | 8.0° |
| `--std-samples` | 100 | 10 |

This is for confirming that an installation works, or that a change has not broken
anything, before committing to a full run. The results are qualitatively right but are
**not** the published ones. For reference, the default set under `FAST=1` on a 16-core
machine takes about 14 minutes end to end: 38 s for `grace_bias`, 16 s for
`altimetry_bias`, 6 min 44 s for `grace_inversion` and 6 min 10 s for `joint_inversion`.
Note that most of `grace_inversion`'s time goes on the estimator-kernel diagnostics behind
`--prior-sensitivity`, which are not resolution-bound and so shrink less than the rest;
drop `--all` for that script if you want a faster check still.

Each of the four is individually overridable in either mode, so the resolution can be
dialled to taste rather than simply toggled:

```bash
LMAX=128 poetry run ./run_all.sh              # degree 128 at otherwise-paper settings
FAST=1 SPACING=2.0 poetry run ./run_all.sh    # fast, but with denser altimetry sampling
FAST=1 STD_SAMPLES=0 poetry run ./run_all.sh  # fast, skipping the std maps entirely
```

The preconditioner truncation (`--surrogate-degree 32`) is the one cost `FAST=1` leaves
alone; it affects iteration counts rather than the converged answer, and is cheap relative
to the rest.

Running a single script quickly is a matter of passing the same values directly, since
there is no per-script fast flag:

```bash
poetry run python grace_inversion.py --lmax 64 --obs-degree 32 --all
```

## Outputs

Each script writes to its own directory alongside the scripts, created on first run.
Nothing generated is tracked in git — these directories are ignored, so a clean checkout
starts empty and every result comes from running the code.

- `output_plots_grace_bias/`
- `output_plots_altimetry_bias/`
- `output_plots_grace_inversion/`
- `output_plots_altimetry_inversion/`
- `output_plots_joint_inversion/`

Figures are PNG (600 dpi for the bias scripts, 300 dpi for the inversions). The three
inversion scripts additionally write a `*_metrics.txt` file containing the numerical
results quoted in the text: KL divergences against the prior, prior and posterior
variances, percentage variance reductions, estimator-kernel error norms, and the
mass-balance and ocean-constraint consistency checks. Progress, the prior/noise
calibration report and the solved noise exponents are printed to stdout as each script
runs.

## Which script makes which figure

Run with `run_all.sh` defaults (`--all` for the inversions, `--plot-maps` for the bias
scripts, `--std-samples 100` for the joint inversion).

| Paper figure | Script | Output file |
| --- | --- | --- |
| 1 — direct load and induced water load | `grace_bias.py` | `grace_bias_direct_load`, `grace_bias_induced_load` |
| 2 — WMB regional-average error PDFs | `grace_bias.py` | `grace_bias_pdfs` |
| 3 — synthetic altimetry observations | `altimetry_bias.py` | `bias_ice_thickness`, `bias_sterodynamic`, `bias_density`, `bias_geocentric_sl_map`, `bias_altimetry_data` |
| 4 — GMSL averaging error PDFs | `altimetry_bias.py` | `bias_pdf` |
| 5 — true load vs. estimates | `grace_inversion.py` | `grace_posterior_maps` |
| 6 — prior/posterior covariance functions | `grace_inversion.py` | `grace_covariance_maps` |
| 7 — regional load average PDFs | `grace_inversion.py` | `grace_regional_pdfs` |
| 8 — degree-one recovery | `grace_inversion.py` | `grace_degree_1_corner` |
| 9 — regional estimator kernels | `grace_inversion.py` | `estimator_kernels_regions_all` |
| 10 — degree-one estimator kernels | `grace_inversion.py` | `estimator_kernels_deg1_all` |
| 11 — relative estimator-kernel error | `grace_inversion.py` | `estimator_kernel_ratios` |
| 12 — true state vs. joint posterior | `joint_inversion.py` | `posterior_maps_joint` |
| 13 — sterodynamic covariances, North Atlantic | `joint_inversion.py` | `covariance_comparison_Sterodynamic_North_Atlantic` |
| 14 — ice thickness covariances, WAIS | `joint_inversion.py` | `covariance_comparison_Ice_WAIS` |
| 15 — GMSLR PDFs, all estimators | `joint_inversion.py` | `gmslr_pdf` |
| 16 — barystatic/steric contours | `joint_inversion.py` | `gmslr_split_ellipses` |
| 17 — Tasman Sea corner plot | `joint_inversion.py` | `regional_corner_joint` |
| 18 — SSLC/DMSLC/BMSLC marginal variances | `joint_inversion.py` | `regional_variance_dots` |

Figures 9–11 come from the estimator-kernel diagnostics behind `--prior-sensitivity`,
which bound the sensitivity of the posterior to the choice of prior (Section 4.3). The
joint inversion also emits the per-case variants not shown in the paper
(`posterior_maps_altimetry`, `regional_corner_grace`, the individual
`gmslr_split_corner_*` plots, and so on).

The four target regions in the GRACE experiments are the southern Greenland basin, the
West Antarctic Ice Sheet, the Gulf of Mexico and the Ganges-Brahmaputra-Meghna basin; the
joint inversion analyses the Tasman Sea.

## Computational cost

All published results were produced on a single laptop. As set out in the paper, the
basic operations — a posterior expectation, one action of the posterior covariance, one
posterior sample — each take on the order of a few minutes at degree 256. The expensive
outputs are those built from many such operations: the pointwise standard deviation maps
(`--std-samples`) and the covariance maps. These take several hours in serial but consist
of independent tasks, so they parallelise trivially, with run time falling roughly in
proportion to the number of cores.

Practical notes:

- `--lmax` dominates cost. `FAST=1` (above) packages a sensible reduced-resolution set and
  is the quickest way to check that a change has not broken anything.
- Set `MAX_JOBS` and `N_THREADS` so that their product does not exceed your core count;
  `run_all.sh` does this by default. Oversubscribing the BLAS threads within parallel
  workers is the usual cause of a slow run.
- Memory scales with `--lmax` and with the number of concurrent workers. If a run is
  killed, lower `MAX_JOBS` before lowering `--lmax`.
- `--surrogate-degree` (altimetry and joint) sets the truncation of the preconditioner,
  not of the model or the data. It trades preconditioner setup cost against the number of
  iterations, and does not affect the converged answer.

## Related software

The methods are implemented in two open-source libraries, both of which are also archived
on Zenodo:

- [`pyslfp`](https://github.com/da380/pyslfp) — elastic sea-level fingerprints:
  the sea-level equation, loading Love numbers, and the forward operators
  ([10.5281/zenodo.21998239](https://doi.org/10.5281/zenodo.21998239)).
- [`pygeoinf`](https://github.com/da380/pygeoinf) — geophysical inference: Hilbert
  spaces, Gaussian measures, matrix-free linear operators and Bayesian inversion
  ([10.5281/zenodo.22010631](https://doi.org/10.5281/zenodo.22010631)).

The scripts here are thin: they assemble operators and measures from those two libraries,
run the inversion, and plot. Anything that looks like general machinery almost certainly
lives upstream.
