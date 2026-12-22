import glob
import os

import matplotlib.pyplot as plt
import mesa_h5 as mr
import numpy as np

import utils
import plotstyle

plotstyle.apply()


def _convective_mask(prof):
    """True for zones where convection is active (conv_vel > 0)."""
    if not hasattr(prof, "conv_vel"):
        return None
    return np.array(prof.conv_vel, dtype=float) > 0.0


def _plot_convective_segments(x, y, mask, color):
    """Mark contiguous convective blocks with a soft band behind the curve.

    The band sits under the line, so curves that overlap stay readable even
    when most of the star is convective."""
    if mask is None:
        return False
    diff = np.diff(np.concatenate(([False], mask, [False])).astype(int))
    starts = np.where(diff == 1)[0]
    ends = np.where(diff == -1)[0]
    for s, e in zip(starts, ends):
        s0 = max(0, s - 1)
        e0 = min(len(x), e + 1)
        plt.plot(x[s0:e0], y[s0:e0], color=color, zorder=2,
                 solid_capstyle="butt", **plotstyle.CONVECTIVE_BAND)
    return len(starts) > 0


# The Eddington ratio is drawn on a fixed range.  A few zones (burning-shell
# edges, the outermost layers) reach values far outside it and would
# otherwise squash the range the plot is about; those stretches run off the
# frame and the full span of the data is printed in the log.  Each entry is
# (lowest value shown, highest value shown, value of the Eddington limit).
EDDINGTON_RANGES = {
    "L_div_Ledd_effective": (0.0, 2.0, 1.0),
    "log_L_div_Ledd": (-3.0, 2.0, 0.0),
}


def _limit_eddington_axis(ax, y_axis, y_arrays):
    """Clip an Eddington-ratio axis to its fixed range and mark the limit."""
    values = np.concatenate([np.asarray(a, dtype=float) for a in y_arrays])
    values = values[np.isfinite(values)]
    if values.size == 0:
        return
    lo, hi, limit = EDDINGTON_RANGES[y_axis]
    span = hi - lo
    top = min(hi, float(values.max()) + 0.05 * span)
    bottom = max(lo, float(values.min()) - 0.05 * span)
    ax.set_ylim(min(bottom, limit - 0.075 * span),
                max(top, limit + 0.075 * span))
    ax.axhline(limit, color="#555555", linewidth=0.6,
               linestyle=(0, (1.5, 1.8)), zorder=1)
    if values.max() > hi or values.min() < lo:
        print(f"    {y_axis} axis clipped to {lo:g} to {hi:g}; data spans "
              f"{values.min():.3g} to {values.max():.3g}")


y_axises = [
    "L_div_Ledd_effective",
    "log_L_div_Ledd",
    "log_opacity",
    "extra_opacity_factor",
    "entropy",
    "logR",
]


def load_last_profiles(mass: int, names: list[str]) -> "dict[str, mr.MesaData | None]":
    """Load each name's last profile exactly once.

    Returns a dict mapping name -> MesaData (or None if loading failed).
    Pass the result as `_preloaded` to plot() / plot_generic_last_log_plot()
    so that repeated calls for the same names share the already-loaded objects.
    """
    loaded: dict[str, mr.MesaData | None] = {}
    for name in names:
        path = f"{utils.run_dir(mass, name)}/LOGS"
        try:
            loaded[name] = mr.MesaData(utils.get_last_profile_path(path))
        except Exception as e:
            print(f"    generic_last_log_plot: could not load last profile for {name}: {e}")
            loaded[name] = None
    return loaded


def plot(
    mass: int,
    names: list[str],
    x_axis: str,
    x_units: str,
    y_axis: str,
    y_units: str,
    phase: str = "",
    inverse_x: bool = False,
    _preloaded: "dict | None" = None,
):
    """Plot y_axis vs x_axis from the last profile of each name.

    If _preloaded is given (a dict name -> MesaData), profiles are taken from
    there instead of being read from disk.  Pass the output of
    load_last_profiles() to share one disk read across many plot() calls.
    """
    if y_axis == x_axis:
        return  # a quantity against itself shows nothing
    plt.figure(figsize=(plotstyle.COLUMN_WIDTH, 2.9))
    base_colors: dict[str, str] = {}
    conv_plotted = False
    y_arrays = []
    end_markers = []

    # Load profiles if not pre-supplied
    profiles = _preloaded if _preloaded is not None else load_last_profiles(mass, names)

    all_winds = all("_reduction" in n for n in names)
    all_post = all(n.endswith("_post") for n in names)
    all_suite = all(n.endswith("_suite") for n in names)

    n_plotted = sum(1 for n in names
                    if profiles.get(n) is not None
                    and utils.profile_column(profiles[n], y_axis) is not None
                    and hasattr(profiles[n], x_axis))
    force_solid = n_plotted <= 1

    for name in names:
        prof = profiles.get(name)
        if prof is None:
            continue

        y_data = utils.profile_column(prof, y_axis)
        if y_data is None:
            print(f"{y_axis} is not in prof for {name}")
            continue
        if not hasattr(prof, x_axis):
            print(f"{x_axis} is not in prof for {name}")
            continue

        x_data = getattr(prof, x_axis)

        kwargs, is_winds, base_name = utils.get_line_kwargs(
            name, base_colors, drop_winds=all_winds, drop_post=all_post,
            drop_suite=all_suite, force_solid=force_solid,
        )
        (line,) = plt.plot(x_data, y_data, **kwargs)
        y_arrays.append(y_data)
        color = line.get_color()
        if not is_winds:
            base_colors[base_name] = color
        # Profiles run from the surface (first zone) to the centre (last).
        end_markers += plt.plot(
            x_data[-1], y_data[-1], "s", markersize=3.6, color=color,
            markeredgecolor="white", markeredgewidth=0.5, zorder=4,
            clip_on=False,
        )
        end_markers += plt.plot(
            x_data[0], y_data[0], "o", markersize=3.6, color=color,
            mfc="none", markeredgewidth=0.8, zorder=4,
        )

        if _plot_convective_segments(x_data, y_data, _convective_mask(prof), color):
            conv_plotted = True

    if not y_arrays:
        plt.close()
        return

    ax = plt.gca()
    plt.xlabel(utils.format_axis_label(x_axis, x_units))
    plt.ylabel(utils.format_axis_label(y_axis, y_units))

    if y_axis in EDDINGTON_RANGES:
        _limit_eddington_axis(ax, y_axis, y_arrays)
        # An end marker whose value is outside the clipped range is not
        # drawn (its curve runs off the frame).  Left unclipped it would sit
        # far outside the axes and stretch the saved image.
        lo, hi = sorted(ax.get_ylim())
        for marker in end_markers:
            if not (lo <= float(marker.get_ydata()[0]) <= hi):
                marker.set_visible(False)

    if inverse_x:
        ax.invert_xaxis()

    plotstyle.grid()
    handles, _labels = ax.get_legend_handles_labels()
    if conv_plotted:
        handles.append(plotstyle.convective_handle())
    handles += plotstyle.end_marker_handles("Surface", "Centre")
    plotstyle.legend_above(ax, handles=handles)
    plt.tight_layout()

    out_dir = os.path.join(
        utils.plots_base_dir(mass, phase),
        "general",
    )
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"{y_axis}_vs_{x_axis}.png")
    plotstyle.save_figure(plt.gcf(), out_path)


def plot_generic_last_log_plot(
    mass: int,
    names: list[str],
    x_axis: str = "logRho",
    x_units: str = r"g/cm$^3$",
    phase: str = "",
    y_units: str = "",
    inverse_x: bool = False,
    _preloaded: "dict | None" = None,
):
    """Plot all y_axises vs x_axis, sharing one last-profile read per name.

    Loads last profiles once (if _preloaded is not given), then reuses them
    for every y_axis — so N names × M y-axes = N profile reads, not N×M.
    """
    if _preloaded is None:
        _preloaded = load_last_profiles(mass, names)
    for y_axis in y_axises:
        print(y_axis, names)
        plot(
            mass,
            names,
            x_axis=x_axis,
            x_units=x_units,
            y_axis=y_axis,
            y_units=y_units,
            phase=phase,
            inverse_x=inverse_x,
            _preloaded=_preloaded,
        )