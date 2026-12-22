import json
import math
import os

import matplotlib.collections as mcollections
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import mesa_h5 as mr
import numpy as np

import utils
import plotstyle

plotstyle.apply()

# Colour range of the Eddington-ratio heatmap, centred on 1.
GAMMA_EFF_COLOUR_RANGE = (0.0, 2.0)

# Colour range of the opacity-reduction heatmap, in per cent, on a
# logarithmic scale.  Fixed, so the same colour is the same reduction in
# every run.
REDUCTION_COLOUR_RANGE = (0.01, 100.0)
# Inside the star where POR is off: a very pale cool tint.  It is lighter
# than every colour of the reduction scale and of the opposite hue (the scale
# is warm), so a weak reduction cannot blend into it, and it still tells the
# star apart from the white outside it.
NO_REDUCTION_COLOUR = "#EEF2F6"
# The reduction scale leaves out the palest part of the colour map for the
# same reason: its weakest colour is a clear orange, not a near-white yellow.
REDUCTION_CMAP = "magma_r"
REDUCTION_CMAP_START = 0.18
# Maps that draw the zones POR leaves alone in that grey.
GREY_WHERE_OFF = ("opacity_reduction", "extra_opacity_factor")
THRESHOLD_COLOUR = "#1A7F37"

# Where a profile reaches one density in several layers the map keeps the
# strongest value (see _on_grid): the highest, except for these axes.
LOWEST_IS_STRONGEST = ("extra_opacity_factor",)

# Threshold outlines shorter than this on the page are not drawn.
MIN_OUTLINE_PT = 4.0
# A POR region narrower or shorter than this on the page (points) cannot be
# seen; it is drawn again this thick, in its own colours (see
# _thicken_small_regions).
# The two are equal on purpose: a thickened region is then never drawn larger
# than a region that is left as it is.  0.7 pt is three pixels at 300 dpi.
MIN_VISIBLE_PT = 0.7
THICKENED_PT = MIN_VISIBLE_PT

# Words for the heatmap file names, which read
# <quantity>_vs_<depth>_and_<time>.png, e.g. gamma_eff_vs_density_and_age.png.
FILE_NAME_WORDS = {
    "L_div_Ledd_effective": "gamma_eff",
    "extra_opacity_factor": "opacity_factor",
    "opacity_reduction": "opacity_reduction",
    "logRho": "density",
    "logT": "temperature",
}


class HeatMapCollector:
    """Streams through profiles once, collecting logRho + one-or-more value columns.

    Only numpy arrays are held in memory — MesaData objects are discarded
    by the caller (stream.stream_profiles) after each consume() call.
    """

    def __init__(self, value_axes: list[str], y_axis: str = "logRho"):
        self.y_axis = y_axis
        self.value_axes = list(value_axes)
        self.model_numbers: list = []
        self.star_ages: list = []
        self.Y_all: list = []
        self.VAL_all: dict[str, list] = {va: [] for va in value_axes}

    def consume(self, prof) -> None:
        if not hasattr(prof, self.y_axis):
            return
        self.model_numbers.append(getattr(prof, "model_number"))
        self.star_ages.append(getattr(prof, "star_age"))
        self.Y_all.append(np.array(getattr(prof, self.y_axis), dtype=float))
        for va in self.value_axes:
            column = utils.profile_column(prof, va)
            if column is not None:
                self.VAL_all[va].append(np.array(column, dtype=float))
            else:
                self.VAL_all[va].append(None)

    def render_all(
        self,
        mass: int,
        name: str,
        normalize_map: "dict[str, bool] | None" = None,
        y_units: str = "g/cm^3",
        phase: str = "",
    ) -> None:
        if not self.model_numbers:
            raise FileNotFoundError(f"No profiles collected for {mass}m-{name}")
        if normalize_map is None:
            normalize_map = {}
        model_numbers = np.array(self.model_numbers)
        star_ages = np.array(self.star_ages)
        for va in self.value_axes:
            _render_heatmap(
                model_numbers=model_numbers,
                star_ages=star_ages,
                Y_all=self.Y_all,
                VAL_list=self.VAL_all[va],
                mass=mass,
                name=name,
                value_axis=va,
                y_axis=self.y_axis,
                y_units=y_units,
                normalize=normalize_map.get(va, True),
                phase=phase,
            )


def _render_heatmap(
    model_numbers,
    star_ages,
    Y_all,
    VAL_list,
    mass,
    name,
    value_axis,
    y_axis,
    y_units,
    normalize,
    phase,
):
    """Pure rendering — no file I/O. All data already extracted from profiles."""
    phase_suffix = f"_{phase}" if phase else ""

    # For the logT heatmap, swap the axes: logT becomes Y, logRho the colour.
    if value_axis == "logT":
        Y_all, VAL_list = VAL_list, Y_all
        y_axis = "logT"
        value_axis = "logRho"
        y_units = ""

    # Filter profiles where this value_axis was missing
    valid_idx = [j for j, v in enumerate(VAL_list) if v is not None]
    if not valid_idx:
        print(f"    HEATMAP: no data for {value_axis} in {mass}m-{name}, skipping")
        return

    sa = star_ages[valid_idx]
    Y = [Y_all[j] for j in valid_idx]
    VAL = [VAL_list[j] for j in valid_idx]
    n_v = len(valid_idx)

    # Build common y-grid
    min_y = min(np.min(arr) for arr in Y)
    max_y = max(np.max(arr) for arr in Y)
    n_points = max(len(arr) for arr in Y)
    common_y = np.linspace(min_y, max_y, n_points)

    # Build heatmap matrix via interpolation
    DATA = np.full((n_points, n_v), np.nan)
    strongest = np.fmin if value_axis in LOWEST_IS_STRONGEST else np.fmax
    for j in range(n_v):
        DATA[:, j] = _on_grid(common_y, Y[j], VAL[j], strongest)

    # Debugging aid: HEATMAP_DEBUG_JSON=1 dumps the raw matrix to ./tmp.json
    # (off by default: it is slow for long runs, and every heatmap overwrites
    # the same file).
    if os.environ.get("HEATMAP_DEBUG_JSON"):
        with open("tmp.json", "w") as f:
            json.dump(np.where(np.isnan(DATA), None, DATA).tolist(), f)

    for x_axis in ("age", "star_age"):
        _draw_heatmap(
            sa=sa,
            Y=Y,
            DATA=DATA,
            common_y=common_y,
            mass=mass,
            name=name,
            value_axis=value_axis,
            y_axis=y_axis,
            y_units=y_units,
            normalize=normalize,
            phase_suffix=phase_suffix,
            x_axis=x_axis,
        )


def _on_grid(grid, y, values, strongest):
    """One profile's ``values`` on the common ``grid`` of its y coordinate.

    Where y changes one way through the profile this is plain interpolation.
    In a density inversion the star reaches the same density in several
    layers, and the map has room for one value per density.  Sorting the
    zones by density and interpolating (what this used to do) interleaves
    those layers and draws them as stripes.  Instead every layer is
    interpolated on its own and the strongest value is kept (``np.fmax`` or
    ``np.fmin``), so the map shows the most extreme value found at that
    density.
    """
    y = np.asarray(y, dtype=float)
    values = np.asarray(values, dtype=float)
    step = np.diff(y)
    if y.size < 2 or np.all(step >= 0) or np.all(step <= 0):
        order = np.argsort(y)
        return np.interp(grid, y[order], values[order],
                         left=np.nan, right=np.nan)

    # Every pair of neighbouring zones is a short stretch of the profile;
    # list the grid points each one covers.
    y0, y1, v0, v1 = y[:-1], y[1:], values[:-1], values[1:]
    first = np.searchsorted(grid, np.minimum(y0, y1), side="left")
    last = np.searchsorted(grid, np.maximum(y0, y1), side="right")
    count = last - first
    pair = np.repeat(np.arange(count.size), count)
    start = np.cumsum(count) - count
    point = np.arange(count.sum()) - np.repeat(start, count) + first[pair]
    span = y1[pair] - y0[pair]
    flat = span == 0
    weight = np.where(flat, 0.5, (grid[point] - y0[pair]) / np.where(flat, 1.0, span))
    at_point = v0[pair] + weight * (v1[pair] - v0[pair])

    out = np.full(grid.size, np.nan)
    strongest.at(out, point, at_point)
    return out


def _reduction_cmap(strongest_first=False):
    """The colour scale of the POR maps, light (weak) to dark (strong);
    ``strongest_first`` turns it round for a map whose low values are the
    strong ones."""
    steps = np.linspace(REDUCTION_CMAP_START, 1.0, 256)
    if strongest_first:
        steps = steps[::-1]
    return mcolors.LinearSegmentedColormap.from_list(
        "por_reduction", plt.get_cmap(REDUCTION_CMAP)(steps)
    )


def _cell_edges(centres):
    """Borders of the cells around ``centres``: half way between neighbours,
    and as far again beyond the first and the last."""
    centres = np.asarray(centres, dtype=float)
    if centres.size == 1:
        return np.array([centres[0] - 0.5, centres[0] + 0.5])
    middle = 0.5 * (centres[:-1] + centres[1:])
    return np.concatenate((
        [2 * centres[0] - middle[0]], middle, [2 * centres[-1] - middle[-1]],
    ))


def _connected_regions(mask):
    """Group the True cells of ``mask`` (rows, columns) into regions of
    touching cells.  Returns one (row0, row1, col0, col1, cells) per region:
    its bounding box (end indices exclusive) and its cells as a list of
    (column, first row, end row) runs."""
    parent = []

    def find(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    runs = []            # (column, first row, end row)
    previous = []        # indices into runs, for the column before
    for col in range(mask.shape[1]):
        step = np.diff(np.concatenate(([0], mask[:, col].astype(np.int8), [0])))
        current = []
        for first, end in zip(np.flatnonzero(step == 1),
                              np.flatnonzero(step == -1)):
            parent.append(len(runs))
            current.append(len(runs))
            runs.append((col, int(first), int(end)))
            for other in previous:
                if runs[other][1] < end and first < runs[other][2]:
                    parent[find(other)] = find(current[-1])
        previous = current
    regions = {}
    for k, run in enumerate(runs):
        regions.setdefault(find(k), []).append(run)
    out = []
    for cells in regions.values():
        cols = [c for c, _, _ in cells]
        out.append((min(r for _, r, _ in cells), max(e for _, _, e in cells),
                    min(cols), max(cols) + 1, cells))
    return out


def _thicken_small_regions(ax, x_edges, y_edges, values, cmap, norm):
    """Draw the POR regions that are too small to see just thick enough.

    A region of reduced zones narrower or shorter than MIN_VISIBLE_PT on the
    page (a few zones in one profile, or many profiles inside a time span
    that the axis squeezes into less than a pixel) prints as nothing.  Each
    such region is drawn again at its own place with its own cell colours,
    stretched to THICKENED_PT in the direction in which it is too thin.
    Nothing else changes.  Call it once the axis limits and the layout are
    final.
    """
    mask = np.isfinite(values)
    if not mask.any():
        return
    to_points = 72.0 / ax.figure.dpi
    to_page = ax.transData.transform
    to_data = ax.transData.inverted().transform
    frame = ax.bbox
    size = THICKENED_PT / to_points
    for row0, row1, col0, col1, cells in _connected_regions(mask):
        corners = to_page([(x_edges[col0], y_edges[row0]),
                           (x_edges[col1], y_edges[row1])])
        if not np.isfinite(corners).all():
            continue
        (xa, ya), (xb, yb) = corners
        if max(xa, xb) < frame.x0 or min(xa, xb) > frame.x1:
            continue        # beyond the axis (the profile at zero time left)
        width, height = abs(xb - xa) * to_points, abs(yb - ya) * to_points
        if width >= MIN_VISIBLE_PT and height >= MIN_VISIBLE_PT:
            continue
        if width < MIN_VISIBLE_PT:
            centre = min(max(0.5 * (xa + xb), frame.x0 + size / 2),
                         frame.x1 - size / 2)
            half = np.sign(xb - xa or 1.0) * size / 2
            xa, xb = centre - half, centre + half
        if height < MIN_VISIBLE_PT:
            centre = min(max(0.5 * (ya + yb), frame.y0 + size / 2),
                         frame.y1 - size / 2)
            half = np.sign(yb - ya or 1.0) * size / 2
            ya, yb = centre - half, centre + half
        # Only this region's cells: its box may hold parts of others.
        own = np.full((row1 - row0, col1 - col0), np.nan)
        for col, first, end in cells:
            own[first - row0:end - row0, col - col0] = values[first:end, col]
        page_x = np.linspace(xa, xb, col1 - col0 + 1)
        page_y = np.linspace(ya, yb, row1 - row0 + 1)
        new_x = to_data(np.column_stack([page_x, np.full_like(page_x, ya)]))[:, 0]
        new_y = to_data(np.column_stack([np.full_like(page_y, xa), page_y]))[:, 1]
        ax.pcolormesh(new_x, new_y, own, cmap=cmap, norm=norm,
                      shading="flat", rasterized=True, zorder=2.5)


def _threshold_outline(ax, x, y, data, mass, name):
    """For a POR run, outline where the Eddington ratio crosses the run's own
    threshold.  Returns the legend entries of the lines drawn (none for a
    run without POR).

    Call it once the axis limits are final: an outline shorter than
    MIN_OUTLINE_PT on the page (a crossing in one or two cells, which prints
    as a speck) is left out, and a level with nothing left gets no legend
    entry.
    """
    handles = []
    threshold = utils.por_threshold(mass, name)
    if threshold is None:
        return handles
    levels = [(threshold, THRESHOLD_COLOUR, f"POR threshold ({threshold:g})")]
    # A log axis has no place for the profile at zero time left.
    on_axis = x > 0 if ax.get_xscale() == "log" else np.ones(len(x), bool)
    x, data = x[on_axis], data[:, on_axis]
    finite = data[np.isfinite(data)]
    if len(x) < 2 or finite.size == 0:
        return handles
    to_points = 72.0 / ax.figure.dpi
    for level, colour, label in levels:
        if not (finite.min() < level < finite.max()):
            continue
        traced = ax.contour(x, y, data, levels=[level])
        outlines = [np.asarray(seg) for seg in traced.allsegs[0]]
        traced.remove()
        kept = []
        for outline in outlines:
            on_page = ax.transData.transform(outline)
            length = np.hypot(*np.diff(on_page, axis=0).T).sum() * to_points
            if np.isfinite(length) and length >= MIN_OUTLINE_PT:
                kept.append(outline)
        if not kept:
            continue
        ax.add_collection(mcollections.LineCollection(
            kept, colors=[colour], linewidths=0.6, zorder=3,
        ))
        handles.append(plt.Line2D([], [], color=colour, linewidth=0.8,
                                  label=label))
    return handles


def _draw_heatmap(
    sa,
    Y,
    DATA,
    common_y,
    mass,
    name,
    value_axis,
    y_axis,
    y_units,
    normalize,
    phase_suffix,
    x_axis,
):
    """Render one heatmap image against time.

    ``x_axis`` is "age" (the star's age on a linear axis, which shows the
    long phases in proportion) or "star_age" (time left to the end of the
    run on a logarithmic axis, which opens up the short late phases that
    the linear axis squeezes into its last pixels).
    """
    n_v = DATA.shape[1]

    # Columns in order of age, for both axes.
    order = np.argsort(sa, kind="stable")
    x = sa[order].astype(float)
    if x_axis == "star_age":
        x = np.maximum(x[-1] - x, 0.0)
        time_word = "time_left"
    else:
        time_word = "age"

    DATA = DATA[:, order]
    Y_sorted = [Y[k] for k in order]

    if x_axis == "star_age":
        # The time axis is logarithmic, so the border between two profiles'
        # columns belongs half way between them on that axis (their
        # geometric mean).  Half way in years would hand nearly the whole
        # gap to the later profile.  The last profile, at zero time left,
        # has no place on a log axis; it is parked beyond the axis end.
        positive = x[x > 0]
        floor = float(positive.min()) / 10.0 if positive.size else 1.0
        log_x = np.log10(np.where(x > 0, x, floor))
        x_edges = 10.0 ** _cell_edges(log_x)
    else:
        x_edges = _cell_edges(x.astype(float))
    y_edges = _cell_edges(common_y)

    def draw_map(values, **kwargs):
        # rasterized: in vector output (PDF) the map is stored as one image
        # at the save dpi.  As vector cells it is millions of shapes, which
        # takes minutes to write and shows seams between cells; axes, lines
        # and text stay vector.
        return ax.pcolormesh(x_edges, y_edges, values, shading="flat",
                             rasterized=True, **kwargs)

    # Plot
    fig = plt.figure(figsize=(plotstyle.COLUMN_WIDTH, 2.75))
    ax = plt.gca()

    extend = "neither"
    cbar_ticks = None
    extra_handles = []
    if value_axis == "extra_opacity_factor":
        # Zones where POR does nothing (factor 1) are left out of the colour
        # scale and drawn in a flat grey, so "off" cannot be mistaken for
        # "weak": every coloured cell is a zone where the opacity is lowered.
        acting = DATA < utils.REDUCTION_LIMIT
        data_for_plot = np.where(acting, DATA * 100, np.nan)
        cbar_label = utils.pretty_axis_name(value_axis) + " (per cent)"
    elif value_axis == "opacity_reduction":
        # Zones without a reduction are left out of the colour scale (a
        # logarithmic scale has no zero) and drawn in a flat grey instead.
        reduced = DATA > (1.0 - utils.REDUCTION_LIMIT)
        data_for_plot = np.where(reduced, DATA * 100, np.nan)
        cbar_label = utils.pretty_axis_name(value_axis) + " (per cent)"
    elif value_axis == "logRho":
        data_for_plot = DATA
        cbar_label = utils.format_axis_label(value_axis, "g/cm^3")
    else:
        data_for_plot = DATA
        cbar_label = utils.pretty_axis_name(value_axis)

    cmap = plt.get_cmap("viridis").copy()

    if value_axis == "opacity_reduction":
        lo, hi = REDUCTION_COLOUR_RANGE
        cmap = _reduction_cmap()
        norm = mcolors.LogNorm(vmin=lo, vmax=hi)
        if np.any(data_for_plot < lo):
            extend = "min"
    elif value_axis == "extra_opacity_factor":
        # A plain linear scale that ends at 100, starting from a round value
        # below the lowest factor of the run (90 for a run that never goes
        # under 90 per cent, so runs of one scheme share a scale).
        lowest = np.nanmin(data_for_plot) if acting.any() else 100.0
        scale_start = min(10.0 * math.floor((lowest + 1e-6) / 10.0), 90.0)
        norm = mcolors.Normalize(vmin=scale_start, vmax=100.0)
        # Same colours as the reduction map, turned round: a lower factor is
        # a stronger reduction, so it is darker in both maps.
        cmap = _reduction_cmap(strongest_first=True)
        normalize = False
    elif normalize:
        # A run with no reduction at all is 100 everywhere.  The scale then
        # needs some width, or the whole map is drawn in the bottom colour
        # and reads as a strong reduction.
        min_val = min(math.floor(np.nanmin(data_for_plot)), 99)
        norm = mcolors.PowerNorm(gamma=4.0, vmin=min_val, vmax=100)
    elif value_axis == "L_div_Ledd_effective":
        # The Eddington ratio has a natural middle, 1.  A fixed two-sided
        # scale puts the same colour on the same value in every run (so two
        # runs can be compared panel to panel) and keeps the few extreme
        # zones from flattening the rest; values outside go to the end
        # colours, shown by the arrows on the colour bar.
        lo, hi = GAMMA_EFF_COLOUR_RANGE
        cmap = plt.get_cmap("RdYlBu_r").copy()
        norm = mcolors.Normalize(vmin=lo, vmax=hi)
        below = bool(np.nanmin(data_for_plot) < lo)
        above = bool(np.nanmax(data_for_plot) > hi)
        extend = {(True, True): "both", (True, False): "min",
                  (False, True): "max", (False, False): "neither"}[(below, above)]
        cbar_ticks = np.linspace(lo, hi, 5)
    else:
        norm = None
    if value_axis in GREY_WHERE_OFF:
        inside = np.where(np.isfinite(DATA), 1.0, np.nan)
        draw_map(inside, cmap=mcolors.ListedColormap([NO_REDUCTION_COLOUR]))
        extra_handles.append(plt.Rectangle(
            (0, 0), 1, 1, facecolor=NO_REDUCTION_COLOUR, edgecolor="#B8C0C8",
            linewidth=0.4,
            label="No reduction",
        ))
        cmap.set_bad(alpha=0.0)   # the tinted layer shows through
    else:
        cmap.set_bad(color=ax.get_facecolor())

    if x_axis == "star_age":
        ax.invert_xaxis()
        ax.set_xscale("log")

    mesh = draw_map(data_for_plot, cmap=cmap, norm=norm)

    # The two edges of the star on this axis: its surface and its centre.
    edge_lo = np.array([np.min(Y_sorted[k]) for k in range(n_v)])
    edge_hi = np.array([np.max(Y_sorted[k]) for k in range(n_v)])
    # Density and temperature both rise inward, so the low edge is the
    # surface and the high edge the centre.
    plt.plot(x, edge_lo, color="black", linewidth=0.9,
             linestyle=(0, (4, 1.5)), label="Surface")
    plt.plot(x, edge_hi, color="black", linewidth=0.9,
             linestyle=(0, (1, 1.2)), label="Centre")

    handles, _labels = ax.get_legend_handles_labels()

    cbar = plt.colorbar(mesh, ax=ax, label=cbar_label, extend=extend, pad=0.03)
    cbar.ax.minorticks_off()
    if normalize:
        norm_vals = np.linspace(0, 1, 6)
        tick_vals = min_val + (100 - min_val) * (norm_vals ** (1 / 4.0))
        tick_vals = np.unique(np.round(tick_vals).astype(int))
        cbar.set_ticks(tick_vals)
        cbar.set_ticklabels([str(t) for t in tick_vals])
    elif cbar_ticks is not None:
        cbar.set_ticks(cbar_ticks)

    if x_axis == "star_age":
        # Time left on a log axis: a label every few decades, in the unit
        # that reads best for each (1 Myr, 10 kyr, 100 yr, ...).
        positive = x[x > 0]
        if positive.size:
            ax.set_xlim(float(positive.max()), float(positive.min()))
        ax.xaxis.set_major_locator(mticker.LogLocator(base=10.0, numticks=5))
        ax.xaxis.set_minor_locator(
            mticker.LogLocator(base=10.0, subs=(1.0,), numticks=30)
        )
        ax.xaxis.set_minor_formatter(mticker.NullFormatter())
        ax.xaxis.set_major_formatter(mticker.FuncFormatter(
            lambda v, pos=None: utils.format_star_age(v)
        ))
        plt.xlabel(utils.TIME_LEFT_LABEL)
    else:
        ax.set_xlim(float(x.min()), float(x.max()))
        ax.xaxis.set_major_locator(mticker.MaxNLocator(5))
        utils.set_age_axis(ax, float(x.max()), label="Age")

    plt.ylabel(utils.format_axis_label(y_axis, y_units))
    if y_axis == "logRho":
        # Density falls outward: turn the axis so the surface is at the top
        # of the map and the centre at the bottom, the way a star is drawn.
        ax.set_ylim(float(y_edges[-1]), float(y_edges[0]))
    else:
        ax.set_ylim(float(y_edges[0]), float(y_edges[-1]))
    plt.tight_layout()

    # After the layout, because the outlines are measured on the page.
    if value_axis == "L_div_Ledd_effective":
        extra_handles += _threshold_outline(
            ax, x, common_y, DATA, mass, name
        )
    if value_axis in GREY_WHERE_OFF:
        _thicken_small_regions(ax, x_edges, y_edges, data_for_plot, cmap, norm)
    handles += extra_handles
    if len(handles) > 2:
        # Two rows: packed from the left, so long labels don't collide.
        plotstyle.legend(ax, handles=handles, ncol=2, loc="lower left",
                         bbox_to_anchor=(0.0, 1.02), borderaxespad=0.0,
                         handlelength=2.2, columnspacing=1.2)
    else:
        plotstyle.legend_above(ax, handles=handles, ncol=2)
    plt.tight_layout()
    plot_phase = phase_suffix[1:] if phase_suffix else ""
    # One folder per model, as for the composition plots.
    out_dir = os.path.join(
        utils.plots_base_dir(mass, plot_phase),
        "heatmap", utils._canonical(name),
    )
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(
        out_dir,
        f"{FILE_NAME_WORDS.get(value_axis, value_axis)}_vs_"
        f"{FILE_NAME_WORDS.get(y_axis, y_axis)}_and_{time_word}.png",
    )
    plotstyle.save_figure(plt.gcf(), out_path)
    print(f"    Saved: {out_path}")


def plot_batch(
    mass: int,
    name: str,
    value_axes: list[str],
    normalize_map: "dict[str, bool] | None" = None,
    y_axis: str = "logRho",
    y_units: str = "g/cm^3",
    phase: str = "",
):
    """Stream profiles once, render one heatmap per value_axis.

    This is the preferred entry point when calling from main.py.
    """
    from stream import stream_profiles

    logs_path = f"{utils.run_dir(mass, name)}/LOGS"
    print(f"    HEATMAP: streaming {logs_path} for {value_axes}...")
    collector = HeatMapCollector(value_axes=value_axes, y_axis=y_axis)
    count = stream_profiles(logs_path, [collector])
    if count == 0:
        raise FileNotFoundError(f"No profiles found for {mass}m-{name}")
    collector.render_all(mass, name, normalize_map=normalize_map, y_units=y_units, phase=phase)


def plot(
    mass: int,
    name: str,
    model_var: str,
    y_axis: str,
    y_units: str,
    value_axis: str,
    normalize: bool = True,
    phase: str = "",
):
    """Backward-compatible wrapper — delegates to plot_batch."""
    plot_batch(
        mass,
        name,
        value_axes=[value_axis],
        normalize_map={value_axis: normalize},
        y_axis=y_axis,
        y_units=y_units,
        phase=phase,
    )


def plot_heat_map(
    mass: int,
    name: str,
    value_axis: str = "extra_opacity_factor",
    normalize: bool = True,
    phase: str = "",
):
    """Standalone convenience wrapper (single value_axis)."""
    plot_batch(
        mass,
        name,
        value_axes=[value_axis],
        normalize_map={value_axis: normalize},
        phase=phase,
    )


if __name__ == "__main__":
    for mass in [80]:
        plot(
            mass=mass,
            name="ours-post",
            model_var="model_number",
            y_axis="logRho",
            y_units="g/cm^3",
            value_axis="extra_opacity_factor",
            normalize=False,
        )
