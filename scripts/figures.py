"""
Figures shared by the experiments of Heathcote et al. (2026): the style and
helpers of the maps, single maps with a panel letter, the densities of an
estimator's error, the grids of model fields and of covariances of the ocean
inversions, region boundaries, corner plots, and the GMSL split ellipses and
component variance dots of the joint inversion.
"""

import textwrap

import numpy as np
import matplotlib as mpl
import matplotlib.ticker  # noqa: F401  (mpl.ticker, for the colour bars)
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse

import pygeoinf as inf
import pyslfp as sl

from common import BARYSTATIC, ETA, ICE, LAND, MANOMETRIC, RHO, STERIC

# The fonts of the inversion scripts' figures; see `set_inversion_style`.
INVERSION_STYLE = {
    "font.size": 14,
    "axes.titlesize": 16,
    "axes.labelsize": 14,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "figure.titlesize": 18,
}

GRIDLINES = {"xlabel_style": {"size": 12}, "ylabel_style": {"size": 12}}
COLORBAR = {"orientation": "horizontal", "shrink": 0.8, "pad": 0.05}

# The size of the text of a figure in the paper. The paper is set in one
# column, 156 mm wide, and gives each figure a fraction of that width; the
# text of a figure is sized so that it prints at PRINT_POINTS there, the
# size of a caption. A figure of several maps is drawn at twice its printed
# width, so that its text is 16 points on the canvas.
TEXT_WIDTH = 156.0 / 25.4
PRINT_POINTS = 8.0
# Global maps carry their graticule without labels: at the size of a panel
# the labels of the meridians and parallels cannot be printed at the size
# of a caption, and a global map does not need them.
UNLABELLED = {"draw_labels": False}


def print_font(figure_width: float, fraction: float = 1.0) -> float:
    """The font size at which text on a figure `figure_width` inches wide
    prints at PRINT_POINTS when the paper gives the figure the fraction
    `fraction` of its text width."""
    return PRINT_POINTS * figure_width / (fraction * TEXT_WIDTH)


def canvas_width(fraction: float = 1.0) -> float:
    """The width of the canvas of a figure of maps printed at `fraction`
    of the text width: twice its printed width."""
    return 2.0 * fraction * TEXT_WIDTH


def few_ticks(colorbar, size: float, count: int = 5, short: bool = False) -> None:
    """At most `count` intervals on a colour bar, labelled at `size`. With
    `short` the labels carry no trailing zeros (0 and not 0.000), which
    keeps those of small fractions apart."""
    colorbar.locator = mpl.ticker.MaxNLocator(nbins=count)
    if short:
        colorbar.formatter = mpl.ticker.FuncFormatter(
            lambda value, _: f"{value:g}".replace("-", "\u2212")
        )
    colorbar.update_ticks()
    colorbar.ax.tick_params(labelsize=size)

# The fields of the ocean experiments, in the rows of their map grids: the
# row title and the display unit (see `common.OceanPhysics.display`). A map
# grid has a row for each of these that the model holds.
FIELDS = (ICE, LAND, ETA, RHO, STERIC, MANOMETRIC, BARYSTATIC)
# The rows as they are ordered when the ocean is shown as its steric and
# manometric parts: the two parts side by side, then the barystatic part of
# the second.
ROW_TITLES = {
    ICE: "Ice thickness change",
    LAND: "Land water change",
    ETA: "Sterodynamic sea-level change",
    RHO: "Averaged density change",
    STERIC: "Steric sea-level change",
    MANOMETRIC: "Direct manometric sea-level change",
    BARYSTATIC: "BMSLC",
}
# The ice and the water on the land are shown as loads, in mm of equivalent
# water thickness (`common.OceanPhysics.display_scales`); the ocean's fields
# are heights of the sea surface.
UNIT_LABELS = {
    ICE: "mm EWT",
    LAND: "mm EWT",
    ETA: "mm",
    RHO: r"g m$^{-3}$",
    STERIC: "mm",
    MANOMETRIC: "mm",
    BARYSTATIC: "mm",
}


def rows(fields: dict) -> list:
    """The fields a map grid shows, in order: those of `FIELDS` that
    `fields` holds."""
    return [name for name in FIELDS if name in fields]


def set_inversion_style() -> None:
    """Sets the larger fonts of the inversion scripts' figures."""
    plt.rcParams.update(INVERSION_STYLE)


def field_label(name: str) -> str:
    """The colour bar label of an ocean field, with its unit."""
    return f"{ROW_TITLES[name]} ({UNIT_LABELS[name]})"


def covariance_label(row: str, perturbed: str) -> str:
    """The colour bar label of the covariance of field `row` with field
    `perturbed`, in the product of their units."""
    return f"Covariance ({covariance_unit(row, perturbed)})"


# The colour bar label of a covariance divided by the prior standard
# deviations at a point of its two fields.
NORMALISED_COVARIANCE = "Fraction of prior"


def covariance_unit(row: str, perturbed: str) -> str:
    """The unit of the covariance of field `row` with field `perturbed`:
    the product of their display units."""
    first, second = UNIT_LABELS[row], UNIT_LABELS[perturbed]
    if first == second:
        return f"({first})$^2$" if " " in first else f"{first}$^2$"
    return rf"{first} $\times$ {second}"


def peak(field) -> float:
    """The largest absolute value of a field on its grid."""
    return float(np.max(np.abs(field.data)))


# ================================================================ #
#                       Labels and boundaries                      #
# ================================================================ #


def panel_label(ax, text: str, fontsize: float = 16) -> None:
    """A panel letter in the top left corner of an axis."""
    ax.text(
        0.02,
        0.98,
        text,
        transform=ax.transAxes,
        fontsize=fontsize,
        fontweight="bold",
        va="top",
        ha="left",
        bbox=dict(facecolor="white", alpha=0.8, edgecolor="none", pad=3.0),
        zorder=10,
    )


def style_map(ax, mappable, label: str) -> None:
    """The colour bar label and the tick and gridline label sizes of a
    single map."""
    mappable.colorbar.set_label(label, fontsize=16)
    mappable.colorbar.ax.tick_params(labelsize=14)
    ax.gridliner.xlabel_style = {"size": 12, "color": "black"}
    ax.gridliner.ylabel_style = {"size": 12, "color": "black"}


def label_rows(axes, titles, fontsize: float = 16, width: int = 18) -> None:
    """Row titles, written vertically to the left of a grid of axes, broken
    into lines of at most `width` characters."""
    for i, title in enumerate(titles):
        axes[i, 0].annotate(
            textwrap.fill(title, width),
            xy=(-0.04, 0.5),
            xycoords="axes fraction",
            fontsize=fontsize,
            va="center",
            ha="right",
            rotation=90,
            multialignment="center",
        )


def label_columns(axes, titles, fontsize: float = 16) -> None:
    """Column titles above a grid of axes."""
    for j, title in enumerate(titles):
        axes[0, j].set_title(title, fontsize=fontsize, pad=0.6 * fontsize)


def draw_boundaries(state, axes, names) -> None:
    """The boundaries of the regions `names` on every axis; none if `names`
    is empty."""
    if not names:
        return
    for ax in np.ravel(axes):
        state.plot_boundaries(ax, names)


REGION_COLOURS = ("black", "darkorange", "limegreen", "magenta", "cyan", "gold")


def draw_region_boundaries(state, ax, regions_dict, /, *, legend=True, **kwargs):
    """The boundaries of every region of a regions dictionary, whose values
    are a region name or a list of names that make up one region: each
    region in a colour of its own, named in a legend on the axes unless
    `legend` is false. Returns the legend's handles, for a legend that
    several maps share (`map_panels`)."""
    kwargs.setdefault("linewidth", 2.0)
    handles = []
    for (name, value), colour in zip(regions_dict.items(), REGION_COLOURS * 4):
        parts = [value] if isinstance(value, str) else list(value)
        state.plot_boundaries(ax, parts, **({"edgecolor": colour} | kwargs))
        handles.append(Line2D([], [], color=colour, linewidth=2.5, label=name))
    if legend:
        ax.legend(
            handles=handles,
            loc="lower left",
            fontsize=8,
            framealpha=0.9,
            title="Regions",
            title_fontsize=8,
        )
    return handles


def map_panels(
    panels,
    /,
    *,
    ncols: int = 2,
    fraction: float = 1.0,
    letters: bool = False,
    state=None,
    regions=None,
    legend_columns: int = 4,
):
    """
    Global maps side by side, each with its own colour bar beneath it, for a
    figure the paper prints at `fraction` of its text width, the text sized
    to print at the size of a caption (`print_font`).

    `panels` is a list of (field, title, label, style): the field, or a pair
    (points, values) to be drawn as dots, or None for an empty panel; the
    title above the map (None for none); the label of the colour bar; and
    the keywords of the colour scale (vmin, vmax, cmap). With `letters` the
    panels are lettered (a), (b), ... . With `regions` (a regions
    dictionary) their boundaries are drawn on every map, and named once, in
    a legend beneath the maps, of `legend_columns` columns.
    """
    width = canvas_width(fraction)
    size = print_font(width, fraction)
    nrows = int(np.ceil(len(panels) / ncols))
    # A panel is its map, half as high as wide, with the colour bar, its
    # ticks and its label beneath and the title, if any, above; the legend
    # of the regions has its own lines at the foot.
    titled = any(title is not None for _, title, _, _ in panels)
    panel_height = 0.5 * width / ncols + (8.5 if titled else 6.0) * size / 72.0
    legend_height = 0.0
    if regions is not None:
        legend_height = 1.8 * size / 72.0 * int(np.ceil(len(regions) / legend_columns))
    fig, axes = sl.subplots(
        nrows, ncols, figsize=(width, nrows * panel_height + legend_height)
    )
    fig.get_layout_engine().set(h_pad=0.4 * size / 72.0)
    axes = np.atleast_1d(axes).ravel()
    handles = []
    for index, (ax, (field, title, label, style)) in enumerate(zip(axes, panels)):
        if field is None:
            ax.set_axis_off()
            continue
        if isinstance(field, tuple):
            points, values = field
            ax.set_global()
            _, image = sl.plot_points(
                points,
                data=values,
                ax=ax,
                s=0.35 * size,
                edgecolors="none",
                colorbar=True,
                colorbar_kwargs=COLORBAR,
                gridlines=False,
                zorder=5,
                **style,
            )
            ax.gridlines(draw_labels=False, linewidth=0.3, alpha=0.5)
        else:
            _, image = sl.plot(
                field,
                ax=ax,
                colorbar=True,
                colorbar_kwargs=COLORBAR,
                gridlines_kwargs=UNLABELLED,
                **style,
            )
        if title is not None:
            ax.set_title(title, fontsize=size)
        image.colorbar.set_label(label, fontsize=size)
        few_ticks(image.colorbar, size, 6)
        if letters:
            panel_label(ax, f"({chr(ord('a') + index)})", size)
        if regions is not None:
            handles = draw_region_boundaries(state, ax, regions, legend=False)
    for ax in axes[len(panels) :]:
        ax.set_axis_off()
    if handles:
        fig.legend(
            handles=handles,
            loc="outside lower center",
            ncols=legend_columns,
            fontsize=size,
            frameon=False,
        )
    return fig


# ================================================================ #
#                     Single maps and densities                    #
# ================================================================ #


def field_map(
    field, label: str, panel: str, /, *, state=None, regions=None, fraction=0.48
):
    """One field on a map, on a colour scale symmetric about zero, with a
    panel letter and, given `regions` (a regions dictionary), their
    boundaries, named in a legend beneath the map. The text is sized for a
    map printed at `fraction` of the text width."""
    limit = peak(field)
    fig = map_panels(
        [(field, None, label, {"vmin": -limit, "vmax": limit, "cmap": "seismic"})],
        ncols=1,
        fraction=fraction,
        state=state,
        regions=regions,
        legend_columns=2,
    )
    panel_label(fig.axes[0], panel, print_font(canvas_width(fraction), fraction))
    return fig


def ice_sheet_maps(columns, /, *, fraction: float = 0.7):
    """Fields over the two ice sheets, in polar projections: a column for
    each (field, title, label, style) of `columns`, Greenland above and
    Antarctica below, each map with its own colour bar. `style` holds the
    keywords of the colour scale (vmin, vmax, cmap). The text is sized for
    a figure printed at `fraction` of the text width."""
    import cartopy.crs as ccrs

    sheets = [
        (ccrs.NorthPolarStereo(central_longitude=-42.0), [-74.0, -10.0, 58.5, 84.5]),
        (ccrs.SouthPolarStereo(), [-180.0, 180.0, -90.0, -62.0]),
    ]
    width = canvas_width(fraction)
    size = print_font(width, fraction)
    fig = plt.figure(
        figsize=(width, 0.96 * width * 2.0 / len(columns)), layout="constrained"
    )
    for row, (projection, extent) in enumerate(sheets):
        for column, (field, title, label, style) in enumerate(columns):
            ax = fig.add_subplot(
                2, len(columns), row * len(columns) + column + 1, projection=projection
            )
            _, image = sl.plot(
                field,
                ax=ax,
                map_extent=extent,
                gridlines=False,
                colorbar=True,
                colorbar_kwargs=COLORBAR,
                **style,
            )
            ax.gridlines(linewidth=0.3, color="grey", alpha=0.5)
            if row == 0:
                ax.set_title(title, fontsize=size)
            image.colorbar.set_label(label, fontsize=size)
            few_ticks(image.colorbar, size, 6)
    return fig


def normal_pdf(x, mean, std):
    return np.exp(-0.5 * ((x - mean) / std) ** 2) / (std * np.sqrt(2.0 * np.pi))


def error_density(
    ax,
    mean: float,
    std: float,
    nominal_std: float,
    true_std: float,
    /,
    *,
    samples=None,
    linewidth: float = 2.0,
    top_fontsize: float = 10,
) -> None:
    """
    The density of an estimator's actual error N(mean, std) against the
    nominal error N(0, nominal std), over four standard deviations of the
    actual error, with a histogram of Monte Carlo errors if `samples` is
    given. The top axis divides the error by the true quantity's standard
    deviation `true_std`. The caller sets the labels of the bottom axis and
    the legend.
    """
    if samples is not None:
        ax.hist(
            samples, bins=50, alpha=0.3, color="red", density=True, label="MC Samples"
        )
    x = np.linspace(mean - 4 * std, mean + 4 * std, 300)
    ax.plot(
        x, normal_pdf(x, mean, std), "r-", linewidth=linewidth, label="Actual error"
    )
    ax.plot(
        x,
        normal_pdf(x, 0.0, nominal_std),
        "b-",
        linewidth=2,
        label="Nominal error (noise only)",
    )
    ax.axvline(0, color="black", linestyle="--", linewidth=1.5)
    ax.grid(True, linestyle=":", alpha=0.6)
    top = ax.secondary_xaxis(
        "top", functions=(lambda v: v / true_std, lambda v: v * true_std)
    )
    top.set_xlabel(
        r"Error Standardised by True Signal $\sigma$",
        fontsize=top_fontsize,
        color="darkgreen",
    )
    top.tick_params(axis="x", colors="darkgreen")


def corner_figure(measure, /, **kwargs):
    """A corner plot of a low-dimensional Gaussian measure, without a title;
    `kwargs` go to `pygeoinf.plot_corner`. Returns the figure."""
    axes = inf.plot_corner(measure, title="", **kwargs)
    return np.asarray(axes).flat[0].figure


# ================================================================ #
#                   Map grids of the ocean inversions              #
# ================================================================ #


# The ratio of the width of a global map in the Robinson projection to its
# height.
ROBINSON_ASPECT = 1.9716


def map_grid(nrows: int, ncols: int, fraction: float = None):
    """
    A grid of global maps, each with a colour bar beneath it, laid out by
    hand so that the maps are as large as the page allows: the columns fill
    the width but for a margin at the left for the titles of the rows, and
    the space beneath each map is that of its colour bar, the labels of its
    ticks and one line of label. Returns the figure, the arrays of the map
    axes and of the colour bar axes, and the size of the text, which prints
    at the size of a caption when the paper gives the figure the fraction
    `fraction` of its text width. Without `fraction` a grid of three columns
    or more takes the whole width, and one of fewer columns a width in
    proportion.
    """
    import cartopy.crs as ccrs

    if fraction is None:
        fraction = min(1.0, ncols / 3.0)
    width = canvas_width(fraction)
    size = print_font(width, fraction)
    line = size / 72.0  # a line of text, in inches
    left, right, top, bottom = 3.4 * line, 0.3 * line, 2.0 * line, 0.2 * line
    gap = 1.0 * line  # between columns
    bar = 0.45 * line  # the thickness of a colour bar
    bar_pad = 0.35 * line  # from a map to its colour bar
    labels = 3.3 * line  # the labels of the ticks and the label of the bar
    row_gap = 0.5 * line  # from that label to the next row
    map_width = (width - left - right - (ncols - 1) * gap) / ncols
    map_height = map_width / ROBINSON_ASPECT
    pitch = map_height + bar_pad + bar + labels + row_gap
    height = top + nrows * pitch - row_gap + bottom
    fig = plt.figure(figsize=(width, height))
    axes = np.empty((nrows, ncols), dtype=object)
    bars = np.empty((nrows, ncols), dtype=object)
    for row in range(nrows):
        y = height - top - row * pitch - map_height
        for col in range(ncols):
            x = left + col * (map_width + gap)
            axes[row, col] = fig.add_axes(
                [x / width, y / height, map_width / width, map_height / height],
                projection=ccrs.Robinson(),
            )
            bars[row, col] = fig.add_axes(
                [
                    (x + 0.1 * map_width) / width,
                    (y - bar_pad - bar) / height,
                    0.8 * map_width / width,
                    bar / height,
                ]
            )
    return fig, axes, bars, size


def bar_options(cax) -> dict:
    """The options of a horizontal colour bar drawn in the axes `cax`."""
    return {"cax": cax, "orientation": "horizontal"}


def state_maps(
    true,
    mean,
    std=None,
    /,
    *,
    limits: dict,
    std_limits: dict = None,
    mean_title: str = "Posterior expectation",
    fraction: float = None,
    state=None,
    boundaries=None,
):
    """
    The true model and a posterior expectation, field by field, and the
    posterior's pointwise standard deviation if `std` is given: a row per
    field and two or three columns. Each argument maps the field names to
    fields on their supports in display units
    (`common.OceanPhysics.display`). `limits` holds each row's symmetric
    colour limit and `std_limits` that of the standard deviations,
    autoscaled if omitted. The rows are titled at the left with the field's
    name, and each colour bar carries the unit. With `boundaries` (region
    names) their boundaries are drawn on every map. The maps are laid out by
    `map_grid`, and the text is sized for a figure printed at `fraction` of
    the text width.
    """
    ncols = 2 if std is None else 3
    names = rows(true)
    fig, axes, bars, size = map_grid(len(names), ncols, fraction)
    for row, name in enumerate(names):
        for col, field in enumerate((true[name], mean[name])):
            _, image = sl.plot(
                field,
                ax=axes[row, col],
                colorbar=True,
                vmin=-limits[name],
                vmax=limits[name],
                cmap="seismic",
                colorbar_kwargs=bar_options(bars[row, col]),
                gridlines_kwargs=UNLABELLED,
            )
            image.colorbar.set_label(UNIT_LABELS[name], fontsize=size)
            few_ticks(image.colorbar, size, 4)
        if std is not None:
            bounds = {} if std_limits is None else {"vmin": 0, "vmax": std_limits[name]}
            _, image = sl.plot(
                std[name],
                ax=axes[row, 2],
                colorbar=True,
                cmap="Blues",
                **bounds,
                colorbar_kwargs=bar_options(bars[row, 2]),
                gridlines_kwargs=UNLABELLED,
            )
            image.colorbar.set_label(UNIT_LABELS[name], fontsize=size)
            few_ticks(image.colorbar, size)
    draw_boundaries(state, axes, boundaries)
    label_columns(
        axes, ["True model", mean_title, "Posterior standard deviation"][:ncols], size
    )
    label_rows(axes, [ROW_TITLES[name] for name in names], size)
    return fig


def shared_limits(peaks, ratio: float = 4.0) -> list:
    """The colour limit of each map of a row, given the maps' peaks: the
    largest peak for every map within the factor `ratio` of it, and for the
    rest the largest of theirs, and so on. Maps of like size share a scale
    and can be compared by eye, and a map far smaller than the largest is
    not blanked by it; its colour bar says what its scale is."""
    peaks = [float(p) for p in peaks]
    limits = [None] * len(peaks)
    left = sorted(range(len(peaks)), key=lambda i: -peaks[i])
    while left:
        top = peaks[left[0]]
        group = [i for i in left if top <= 0.0 or peaks[i] * ratio >= top]
        for i in group:
            limits[i] = top if top > 0.0 else 1.0
        left = [i for i in left if i not in group]
    return limits


def covariance_maps(
    columns,
    perturbed: str,
    point,
    /,
    *,
    fraction: float = None,
    state=None,
    boundaries=None,
    scales=None,
):
    """
    Maps of the covariance of every field with the field `perturbed` at
    `point`, one column per measure and one row per field. `columns` is a
    list of (title, fields), the fields by name on their supports in display
    units (`common.OceanPhysics.point_covariance`). The maps of a row are on
    one symmetric colour scale where they are of like size, and a map more
    than fourfold smaller than the row's largest takes a scale of its own
    (`shared_limits`); every colour bar carries its unit. The point is
    ringed on every map. With `boundaries` (region names) their boundaries
    are drawn on every map. With `scales`, a standard deviation for each
    field by name, each map is divided by the product of those of its two
    fields, and the colour bars, then without unit, are labelled as
    fractions of the prior. The maps are laid out by `map_grid`, and the
    text is sized for a figure printed at `fraction` of the text width.
    """
    import cartopy.crs as ccrs

    ncols = len(columns)
    names = rows(columns[0][1])
    if scales is not None and not all(name in scales for name in [*names, perturbed]):
        scales = None
    fig, axes, bars, size = map_grid(len(names), ncols, fraction)
    for row, name in enumerate(names):
        fields = [fields[name] for _, fields in columns]
        if scales is not None:
            divisor = scales[name] * scales[perturbed]
            fields = [field / divisor for field in fields]
        limits = shared_limits([peak(field) for field in fields])
        for col, (field, limit) in enumerate(zip(fields, limits)):
            ax = axes[row, col]
            _, image = sl.plot(
                field,
                ax=ax,
                cmap="seismic",
                colorbar=True,
                vmin=-limit,
                vmax=limit,
                colorbar_kwargs=bar_options(bars[row, col]),
                gridlines_kwargs=UNLABELLED,
            )
            image.colorbar.set_label(
                covariance_unit(name, perturbed)
                if scales is None
                else NORMALISED_COVARIANCE,
                fontsize=size,
            )
            few_ticks(image.colorbar, size, 4, short=scales is not None)
            ax.plot(
                point[1],
                point[0],
                marker="o",
                markersize=0.6 * size,
                markerfacecolor="none",
                markeredgecolor="black",
                markeredgewidth=1.2,
                transform=ccrs.PlateCarree(),
                zorder=10,
            )
    label_columns(axes, [title for title, _ in columns], size)
    label_rows(axes, [ROW_TITLES[name] for name in names], size)
    draw_boundaries(state, axes, boundaries)
    return fig


# ================================================================ #
#                       Comparison summaries                       #
# ================================================================ #

# Styled through rc_context, so that the scripts' own rcParams do not leak
# in, and sized for a single column.
_SUMMARY_RC = {
    "font.size": 9,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8,
    "axes.linewidth": 0.7,
    "font.family": "sans-serif",
}
_C_PRIOR = "#888888"
_C_ALT = "#D55E00"
_C_GRACE = "#0072B2"
_C_JOINT = "#009E73"


def plot_gmsl_split_ellipses(
    prior_split,
    alt_split,
    grace_split,
    joint_split,
    /,
    *,
    true_values=None,
    n_sigma=1.0,
):
    """Single-panel covariance-ellipse overlay for the (barystatic, steric) GMSLR split."""
    cases = [
        ("Prior", prior_split, dict(edgecolor=_C_PRIOR, lw=1.4, ls="-")),
        ("Gravity only", grace_split, dict(edgecolor=_C_GRACE, lw=1.8, ls="-")),
        ("Altimetry only", alt_split, dict(edgecolor=_C_ALT, lw=1.8, ls="--")),
        ("Joint", joint_split, dict(edgecolor=_C_JOINT, lw=1.8, ls="-")),
    ]
    with mpl.rc_context(_SUMMARY_RC):
        # Wide enough for the legend beside the axes: the contours fill the
        # axes, and a legend within them falls across one or another.
        fig, ax = plt.subplots(figsize=(5.6, 4.4), layout="constrained")
        xlo = ylo = np.inf
        xhi = yhi = -np.inf
        handles = []
        for name, measure, style in cases:
            mean = np.asarray(measure.expectation, dtype=float).ravel()
            cov = np.asarray(measure.covariance.matrix(form="components"), dtype=float)
            vals, vecs = np.linalg.eigh(cov)
            order = np.argsort(vals)[::-1]
            vals, vecs = vals[order], vecs[:, order]
            angle = np.degrees(np.arctan2(vecs[1, 0], vecs[0, 0]))
            ax.add_patch(
                Ellipse(
                    mean,
                    2 * n_sigma * np.sqrt(vals[0]),
                    2 * n_sigma * np.sqrt(vals[1]),
                    angle=angle,
                    fill=False,
                    **style,
                )
            )
            ax.plot(*mean, ".", color=style["edgecolor"], ms=4)
            sx = n_sigma * np.sqrt(cov[0, 0])
            sy = n_sigma * np.sqrt(cov[1, 1])
            xlo, xhi = min(xlo, mean[0] - sx), max(xhi, mean[0] + sx)
            ylo, yhi = min(ylo, mean[1] - sy), max(yhi, mean[1] + sy)
            handles.append(
                Line2D(
                    [],
                    [],
                    color=style["edgecolor"],
                    lw=style["lw"],
                    ls=style["ls"],
                    label=name,
                )
            )

        if true_values is not None:
            tb, ts = np.asarray(true_values, dtype=float).ravel()[:2]
            ax.plot(tb, ts, "x", color="black", ms=7, mew=1.6, zorder=5)
            handles.append(
                Line2D(
                    [],
                    [],
                    ls="none",
                    marker="x",
                    color="black",
                    ms=7,
                    mew=1.6,
                    label="True value",
                )
            )
            xlo, xhi = min(xlo, tb), max(xhi, tb)
            ylo, yhi = min(ylo, ts), max(yhi, ts)
            sum_anchor = tb + ts
        else:
            sum_anchor = float(np.sum(np.asarray(joint_split.expectation, dtype=float)))

        pad = 0.10 * max(xhi - xlo, yhi - ylo)
        ax.set_xlim(xlo - pad, xhi + pad)
        ax.set_ylim(ylo - pad, yhi + pad)

        gx = np.array(ax.get_xlim())
        span = max(xhi - xlo, yhi - ylo) + 2 * pad
        for k in (-1, 0, 1):
            ax.plot(
                gx,
                (sum_anchor + 0.55 * k * span) - gx,
                color="0.82",
                lw=0.7,
                ls="--",
                zorder=0,
            )
        handles.append(
            Line2D([], [], color="0.82", lw=0.9, ls="--", label="constant $b+s$")
        )

        ax.set_aspect("equal")
        ax.set_xlabel("Barystatic part of GMSLR, $b$ (mm)")
        ax.set_ylabel("Steric part of GMSLR, $s$ (mm)")
        # The level of the contours is the legend's title: a label of its
        # own on the axes can fall under a legend entry.
        ax.legend(
            handles=handles,
            loc="center left",
            bbox_to_anchor=(1.02, 0.5),
            frameon=False,
            title=f"Contours of {n_sigma:g}\nstandard deviation"
            + ("" if n_sigma == 1.0 else "s"),
            title_fontsize=8,
        )
    return fig


def plot_component_variance_dots(
    component_names,
    prior_vars,
    alt_vars,
    grace_vars,
    joint_vars,
    /,
    *,
    xlabel="Variance (mm$^2$)",
):
    """Log-scale dot chart of marginal variances per component."""
    series = [
        ("Prior", prior_vars, dict(marker="o", color=_C_PRIOR, mfc="white"), 0.24),
        (
            "Gravity only",
            grace_vars,
            dict(marker="s", color=_C_GRACE, mfc=_C_GRACE),
            0.08,
        ),
        ("Altimetry only", alt_vars, dict(marker="^", color=_C_ALT, mfc=_C_ALT), -0.08),
        ("Joint", joint_vars, dict(marker="D", color=_C_JOINT, mfc=_C_JOINT), -0.24),
    ]
    n = len(component_names)
    with mpl.rc_context(_SUMMARY_RC):
        fig, ax = plt.subplots(figsize=(5.2, 1.1 + 0.42 * n), layout="constrained")
        ys = np.arange(n)[::-1]
        for y in ys:
            ax.axhline(y, color="0.92", lw=4, zorder=0)
        handles = []
        for name, vals, style, dodge in series:
            ax.plot(
                np.asarray(vals, dtype=float),
                ys + dodge,
                ls="none",
                ms=4.5,
                mew=1.1,
                marker=style["marker"],
                mec=style["color"],
                mfc=style["mfc"],
            )
            handles.append(
                Line2D(
                    [],
                    [],
                    ls="none",
                    ms=5,
                    mew=1.1,
                    marker=style["marker"],
                    mec=style["color"],
                    mfc=style["mfc"],
                    label=name,
                )
            )
        ax.set_yticks(ys)
        ax.set_yticklabels(list(component_names))
        ax.set_ylim(-0.55, n - 0.45)
        ax.set_xscale("log")
        ax.set_xlabel(xlabel)
        ax.grid(axis="x", color="0.9", lw=0.6)
        ax.tick_params(axis="y", length=0)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.legend(
            handles=handles,
            ncols=4,
            loc="lower left",
            bbox_to_anchor=(0.0, 1.02),
            frameon=False,
            columnspacing=1.0,
            handletextpad=0.4,
        )
    return fig
