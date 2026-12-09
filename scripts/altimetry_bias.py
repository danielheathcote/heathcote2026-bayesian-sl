"""
The error of the standard altimetry estimate of global mean sea level change
(Heathcote et al., 2026).

The model is the ice thickness change, the sterodynamic sea level change eta
and the vertically averaged ocean density change of the set-up
`pyslfp.models.ice_ocean_and_density`, under the prior of
`common.ocean_prior`: global fields conditioned exactly on the conservation
of the ocean's mass. The data are the geocentric sea level change at the
altimetry track points, with the local and large-scale correlated noise of
`common.altimetry_noise`.

The standard estimator of the global mean sea level (GMSL) change is the
cos-latitude-weighted mean of the data. The true GMSL change is the ocean
average of the relative sea level change, the sea level equation's response
to the loads plus eta. The error is the estimate less the true GMSL change,
(C A - B) m + C e, with A the forward operator, B the GMSL change, C the
weighted mean and e the noise. It is linear in the model and the noise, so it
is Gaussian, and its mean and standard deviation follow exactly by
push-forward of the joint measure of model and noise. The script compares
that error with the nominal one, C e alone, which is what the estimator would
make were the geocentric sea level change equal to the GMSL change
everywhere.

Outputs, in output_plots_altimetry_bias/ at 600 dpi:

- bias_pdf.png: the densities of the actual and the nominal error, with a
  secondary axis in units of the true GMSL change's standard deviation, and
  a histogram of Monte Carlo errors with --samples.
- With --plot-maps, from one prior sample: each field on its support
  (bias_ice_thickness.png, and bias_steric_height.png and
  bias_manometric.png, or bias_sterodynamic.png and bias_density.png where
  the density is the ocean's second field); and, with --ocean-prior steric,
  bias_sample_maps.png, four panels: the steric height (a), the manometric
  sea level (b), the geocentric sea level change over the ocean (c) and the
  synthetic data at the track points (d), panels (a), (c) and (d) on one
  colour scale.

The defaults are the paper's resolution; `FAST=1 ./run_all.sh altimetry_bias`
runs at lmax 64 with the points 8 degrees apart.
"""

import argparse

import numpy as np

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

import pygeoinf as inf
from pyslfp.observations import altimetry_averaging_operator

import common
from common import ETA, ICE, RHO, STERIC
from figures import error_density, field_label, field_map, map_panels, peak

OUTPUT_DIR = "output_plots_altimetry_bias"


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="The error of the altimetry GMSL estimator under the "
        "ice, eta and density model."
    )
    parser.add_argument(
        "--samples",
        type=int,
        default=0,
        help="Monte Carlo samples drawn to check the analytical error distribution.",
    )
    parser.add_argument(
        "--plot-maps",
        action="store_true",
        help="Plot a prior sample's fields, its geocentric sea level change and "
        "the data.",
    )
    common.add_ocean_arguments(parser)
    common.add_altimetry_noise_arguments(parser)
    common.add_gia_arguments(parser)
    common.add_parallel_arguments(parser)
    return parser.parse_args()


def sample_maps(physics, model, data_mm):
    """A draw from the prior as altimetry sees it, in four panels: (a) the
    steric height, (b) the manometric sea level, (c) the geocentric sea
    level change over the ocean and (d) the data at the track points.
    Panels (a), (c) and (d) share one colour scale, so that the data can be
    read against the steric height that makes most of them; the manometric
    sea level, several times smaller, has its own."""
    mm = physics.scale_mm
    ocean = physics.state.ocean_projection(value=0.0)
    shown = physics.display(model)
    geocentric_mm = mm * physics.geocentric_sea_level(model) * ocean
    limit = max(peak(shown[STERIC]), peak(geocentric_mm), np.max(np.abs(data_mm)))
    shared = {"vmin": -limit, "vmax": limit, "cmap": "seismic"}
    small = peak(shown[common.MANOMETRIC])
    return map_panels(
        [
            (shown[STERIC], None, field_label(STERIC), shared),
            (
                shown[common.MANOMETRIC],
                None,
                field_label(common.MANOMETRIC),
                {"vmin": -small, "vmax": small, "cmap": "seismic"},
            ),
            (geocentric_mm, None, "Geocentric sea level change (mm)", shared),
            ((physics.points, data_mm), None, "Synthetic altimetry data (mm)", shared),
        ],
        ncols=2,
        fraction=1.0,
        letters=True,
    )


def prior_sample_fields(physics, model):
    """A draw from the prior, its four fields each on its support and its
    own colour scale: (a) the ice thickness change and (b) the land water,
    as loads in mm of equivalent water thickness, and (c) the steric and (d)
    the direct manometric sea-level change, in mm. The regions of the
    experiments are outlined on every panel and named once beneath."""
    shown = physics.display(model)
    names = [
        name
        for name in (ICE, common.LAND, STERIC, common.MANOMETRIC)
        if name in shown
    ]
    regions = dict(common.GRACE_REGIONS) | {common.OCEAN_REGION: common.OCEAN_REGION}

    def limit(field):
        # The value that all but a two-hundredth of the support lies within:
        # the largest values, at the ice margins, would otherwise set the scale.
        values = np.abs(field.data[field.data != 0.0])
        return float(np.percentile(values, 99.5)) if values.size else 1.0

    return map_panels(
        [
            (
                shown[name],
                None,
                field_label(name),
                {
                    "vmin": -limit(shown[name]),
                    "vmax": limit(shown[name]),
                    "cmap": "seismic",
                },
            )
            for name in names
        ],
        ncols=2,
        fraction=1.0,
        letters=True,
        state=physics.state,
        regions=regions,
        legend_columns=5,
    )


def main():
    args = parse_arguments()
    rng = common.configure(args)
    common.start_run(OUTPUT_DIR, args)
    figures = {}

    print("Building the physics, prior and noise...")
    physics = common.ocean_physics(args)
    setup = physics.setup
    mm = physics.scale_mm
    prior, calib = common.ocean_prior(physics, args, rng)
    noise, _ = common.altimetry_noise(
        physics,
        args.prior_order,
        calib=calib,
        **common.altimetry_noise_options(args),
    )
    gia_error = common.ocean_gia_error(physics, args)
    if gia_error is not None:
        noise = noise + gia_error
    common.print_calibration_report(calib, physics)

    # The error acts on the pair (model, noise): the estimator applied to the
    # noise-free data, less the true GMSL change, plus the estimator applied
    # to the noise.
    true_gmsl = setup.gmsl(physics.fingerprint)
    averaging = altimetry_averaging_operator(physics.points)
    error = inf.RowLinearOperator(
        [averaging @ physics.altimetry - true_gmsl, averaging]
    )
    joint = inf.GaussianMeasure.from_product([prior, noise])

    print("Computing the exact moments of the error...")
    true_std = common.standard_deviations(common.dense(prior, mm * true_gmsl))[0]
    error_measure = common.dense(joint, mm * error)
    err_std = common.standard_deviations(error_measure)[0]
    err_mean = error_measure.expectation[0]
    nominal_std = common.standard_deviations(common.dense(noise, mm * averaging))[0]
    print(
        f"  GMSL error (estimate less true): mean = {err_mean:.4f} mm, std = "
        f"{err_std:.4f} mm; nominal (noise only) std = {nominal_std:.4f} mm; "
        f"true GMSL std = {true_std:.4f} mm"
    )

    # The part of the error that is not noise, by cause: the points do not
    # cover the ocean (the average over the points of the relative sea level
    # change less its mean over the ocean), and the altimeter measures the
    # geocentric and not the relative sea level change (the average over
    # the points of their difference, the motion of the solid surface).
    relative = setup.relative_sea_level_change(physics.fingerprint)
    at_points = physics.fingerprint.field_space.point_evaluation_operator(
        physics.points
    )
    causes = common.covariance_matrix(
        common.dense(
            prior,
            mm
            * inf.ColumnLinearOperator(
                [
                    averaging @ at_points @ relative - true_gmsl,
                    averaging @ (physics.altimetry - at_points @ relative),
                ]
            ),
        )
    )
    cause_stds = np.sqrt(np.diag(causes))
    print(
        f"  the part that is not noise, std = {np.sqrt(causes.sum()):.4f} mm: "
        f"incomplete coverage {cause_stds[0]:.4f} mm, geocentric against "
        f"relative sea level {cause_stds[1]:.4f} mm, correlation "
        f"{causes[0, 1] / (cause_stds[0] * cause_stds[1]):+.3f}"
    )

    if args.plot_maps:
        print("Drawing a sample to show the fields...")
        model = prior.sample(rng=rng)
        shown = physics.display(model)
        # The ocean's two fields as they are shown: the steric height and
        # the manometric sea level, or the sterodynamic sea level and the
        # density where the density is the second field.
        ocean = (
            [
                ("bias_steric_height.png", STERIC, "(a)"),
                ("bias_manometric.png", common.MANOMETRIC, "(b)"),
            ]
            if physics.shows_manometric
            else [
                ("bias_sterodynamic.png", ETA, "(a)"),
                ("bias_density.png", RHO, "(b)"),
            ]
        )
        for file, name, panel in [("bias_ice_thickness.png", ICE, "(c)"), *ocean]:
            figures[file] = field_map(shown[name], field_label(name), panel)
        data_mm = mm * (physics.altimetry(model) + noise.sample(rng=rng))
        if physics.shows_manometric:
            figures["bias_sample_maps.png"] = sample_maps(physics, model, data_mm)
            figures["prior_sample_fields.png"] = prior_sample_fields(physics, model)

    err_samples = None
    if args.samples > 0:
        print(f"Drawing {args.samples} Monte Carlo samples of the error...")
        samples = joint.samples(args.samples, rng=rng, n_jobs=common.jobs(args))
        err_samples = np.array([mm * error(sample)[0] for sample in samples])

    print("Plotting the error densities...")
    fig, ax = plt.subplots(figsize=(10, 6), layout="constrained")
    error_density(
        ax,
        err_mean,
        err_std,
        nominal_std,
        true_std,
        samples=err_samples,
        linewidth=2.5,
        top_fontsize=12,
    )
    ax.set_xlabel("Error in GMSLR estimate (mm)", fontsize=14)
    ax.set_ylabel("Probability Density", fontsize=14)
    ax.legend(loc="upper right", fontsize=11)
    figures["bias_pdf.png"] = fig

    print(f"\nSaving {len(figures)} plots to '{OUTPUT_DIR}/'...")
    common.save_figures(figures, OUTPUT_DIR, dpi=600)


if __name__ == "__main__":
    main()
