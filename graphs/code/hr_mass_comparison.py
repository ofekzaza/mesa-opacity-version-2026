"""HR diagrams comparing the POR models across mass.

Two figures are produced: one for the PMS (``ours``) runs and one for
the ZAMS (``ours_post``) runs.  Every mass is drawn as its own
colour-coded evolutionary track (``log_Teff`` versus ``log_L``) with a matching
legend entry, so the mass of each line is unambiguous.

The empirical Humphreys-Davidson (HD) upper-luminosity limit is drawn on both
figures for the metallicity of these models (solar, ``Z = 0.02``).  The
classical Galactic limit is temperature-independent at
``log(L/L_sun) = 5.8`` for ``log(Teff/K) <= 4.0`` and slopes up to
``log(L/L_sun) ~ 6.8`` at ``log(Teff/K) = 4.6`` for the hot side
(Humphreys & Davidson 1979, ApJ 232, 409; see also Woosley 2014 and
Sabhahit et al. 2021, MNRAS 506, 1).

Usage
-----
    uv run hr_mass_comparison.py
    uv run hr_mass_comparison.py --masses 30 50 100
    uv run hr_mass_comparison.py --phase PMS
"""

import argparse
import os

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import mesa_h5 as mr
import numpy as np

import utils
import plotstyle

plotstyle.apply()

# The masses and model variants to compare.
DEFAULT_MASSES = [40, 50, 60, 70, 80, 90, 100]

# phase label -> run-name suffix
PHASES = {
    "PMS": "POR",
    "ZAMS": "POR_post",
}

# The masses are an ordered quantity, so they get an ordered colour scale:
# dark for the lowest mass, light for the highest.  The order survives
# greyscale printing and colour-blind viewing, which a set of unrelated
# colours does not.  The light end of the map is left out (too pale on white).
MASS_CMAP = "plasma"
MASS_CMAP_RANGE = (0.0, 0.86)

FIGSIZE = (plotstyle.FULL_WIDTH, 4.1)
# Fraction of the figure width used by the axes; the rest holds the legends.
AXES_RIGHT = 0.83


def mass_colour(mass, masses):
    """Colour of one mass on the ordered scale spanned by ``masses``."""
    ordered = sorted(masses)
    lo, hi = MASS_CMAP_RANGE
    if len(ordered) < 2:
        return plt.get_cmap(MASS_CMAP)(0.5 * (lo + hi))
    frac = ordered.index(mass) / (len(ordered) - 1)
    return plt.get_cmap(MASS_CMAP)(lo + (hi - lo) * frac)


# Phases whose start is marked on the tracks (MESA phase_of_evolution codes):
# pre-MS, ZAMS, TAMS, start and end of core helium burning.  The later
# burning stages all begin at nearly the same place on these diagrams, where
# their markers only pile up on each other; the end of the run is marked
# there instead.
MARKED_PHASES = (2, 3, 5, 7, 8)
END_MARKER = ("End of run", "*", 6.5)


def draw_phase_markers(ax, x, y, changes, new_phases, colour, used_phases):
    """Mark where the phases in MARKED_PHASES begin on one track, and where
    the track ends.

    The marker shape is the phase and its fill is the colour of the track
    (the mass), so the two readings never compete."""
    ax.plot(x[-1], y[-1], END_MARKER[1], markersize=END_MARKER[2],
            markerfacecolor=colour, markeredgecolor="black",
            markeredgewidth=0.5, zorder=5.5)
    if changes is None:
        return
    for i, code in zip(changes, new_phases):
        code = int(code)
        if code not in MARKED_PHASES:
            continue
        _label, _colour, marker, _alpha, size = utils.PHASE_INFO.get(
            code, (f"phase {code}", "#333333", "o", 1.0, 4.6)
        )
        ax.plot(x[i], y[i], marker, markersize=size, markerfacecolor=colour,
                markeredgecolor="black", markeredgewidth=0.5, zorder=5)
        used_phases.add(code)


def side_legends(fig, ax, mass_handles, mass_labels, used_phases):
    """Mass legend (top) and phase legend (bottom) right of the axes."""
    mass_leg = ax.legend(
        handles=mass_handles, labels=mass_labels, loc="upper left",
        bbox_to_anchor=(1.02, 1.0), borderaxespad=0.0,
        title="Initial mass", title_fontsize=8, fontsize=8,
        handlelength=2.2,
    )
    mass_leg.set_in_layout(False)
    if used_phases:
        ax.add_artist(mass_leg)
        phase_handles = [
            plt.Line2D(
                [], [], linestyle="none", marker=style[2],
                markerfacecolor="#BBBBBB", markeredgecolor="black",
                markeredgewidth=0.5, markersize=style[4], label=style[0],
            )
            for code, style in sorted(utils.PHASE_INFO.items())
            if code in used_phases
        ]
        phase_handles.append(plt.Line2D(
            [], [], linestyle="none", marker=END_MARKER[1],
            markerfacecolor="#BBBBBB", markeredgecolor="black",
            markeredgewidth=0.5, markersize=END_MARKER[2],
            label=END_MARKER[0],
        ))
        phase_leg = ax.legend(
            handles=phase_handles, loc="lower left",
            bbox_to_anchor=(1.02, 0.0), borderaxespad=0.0,
            title="Phase reached", title_fontsize=8, fontsize=7.5,
        )
        phase_leg.set_in_layout(False)
    fig.tight_layout(rect=[0, 0, AXES_RIGHT, 1])


# ---------------------------------------------------------------------------
# Humphreys-Davidson limit for solar metallicity (Z = Z_sun = 0.02).
#
# The empirical boundary has a temperature-independent (horizontal) part at
# log(L/L_sun) = 5.8 for cool stars, and a sloping hot part that rises towards
# the O-star luminosity limit.  We join the two at log(Teff/K) = 4.0 (the cool
# edge quoted for the temperature-independent section, e.g. Sabhahit et al.
# 2021) and reach log(L/L_sun) = 6.8 at log(Teff/K) = 4.6 (~40,000 K, the
# maximum luminosity of O stars; Woosley 2014).
#
# These constants are kept here so the limit can easily be adjusted for a
# different metallicity (e.g. log(L/L_sun) = 5.5 for the downward-revised
# Magellanic/Galactic value of Davies et al. 2018 / Davies & Beasor 2020).
# ---------------------------------------------------------------------------
HD_LIMIT = {
    "log_l": 5.8,          # horizontal (temperature-independent) part
    "log_teff_knee": 4.0,  # where the horizontal part ends
    "log_teff_hot": 4.6,   # hottest point of the sloping part
    "log_l_hot": 6.8,      # upper luminosity reached at log_teff_hot
}
# Drawn like the boundary lines of the logT-logRho diagram: a grey dashed line
# behind the tracks.
HD_LIMIT_STYLE = {"color": "#7f8c8d", "linestyle": "--", "linewidth": 1.0,
                  "alpha": 0.85, "zorder": 1}


def hd_limit_curve(log_teff, hd=HD_LIMIT):
    """Return ``log(L/L_sun)`` of the two-part HD limit at ``log_teff``.

    ``log_teff`` may be a scalar or an array.  Cool stars sit on the
    temperature-independent part; hotter stars follow the sloping segment and
    the limit is capped at ``log_l_hot`` beyond ``log_teff_hot``.
    """
    log_teff = np.asarray(log_teff, dtype=float)
    log_l = hd["log_l"]
    knee = hd["log_teff_knee"]
    hot = hd["log_teff_hot"]
    log_l_hot = hd["log_l_hot"]

    slope = (log_l_hot - log_l) / (hot - knee)
    sloping = log_l + slope * (log_teff - knee)
    return np.where(
        log_teff <= knee,
        log_l,
        np.minimum(sloping, log_l_hot),
    )


def draw_hd_limit(ax):
    """Draw the HD limit behind the tracks of an HR diagram.

    Call after the tracks are drawn: they set the frame, and the limit never
    changes it.  Returns the line for the legend, or None when the limit lies
    outside the frame (low masses) and nothing is drawn.
    """
    x_lim, y_lim = ax.get_xlim(), ax.get_ylim()
    log_teff = np.linspace(min(x_lim), max(x_lim), 512)
    log_l = hd_limit_curve(log_teff)
    if not np.any((log_l >= min(y_lim)) & (log_l <= max(y_lim))):
        return None
    (line,) = ax.plot(log_teff, log_l, label="HD limit", **HD_LIMIT_STYLE)
    ax.set_xlim(x_lim)
    ax.set_ylim(y_lim)
    return line


def load_track(mass: int, suffix: str):
    """Return (log_Teff, log_L, phase-change indices) for one run.

    The phase-change indices mark where ``phase_of_evolution`` changes value
    (i.e. where a new evolutionary phase begins); None if the column is
    absent.  Returns None if the run cannot be read.
    """
    path = f"{utils.run_dir(mass, suffix)}/LOGS/history.data"
    try:
        hist = mr.MesaData(path)
    except Exception as exc:
        print(f"    HR comparison: could not read {path}: {exc}")
        return None

    teff = np.asarray(hist.log_Teff, dtype=float)
    lum = np.asarray(hist.log_L, dtype=float)
    model = np.asarray(hist.model_number, dtype=float)
    good = np.isfinite(teff) & np.isfinite(lum) & (model > 0)
    teff, lum = teff[good], lum[good]
    if teff.size < 2:
        print(f"    HR comparison: no usable history rows in {path}")
        return None

    changes = None
    new_phases = None
    if hasattr(hist, "phase_of_evolution"):
        phase = np.asarray(hist.phase_of_evolution, dtype=float)[good]
        change_idx = np.where(np.diff(phase) != 0)[0] + 1
        changes = change_idx
        new_phases = phase[change_idx].astype(int)
    return teff, lum, changes, new_phases


def plot_phase(phase: str, masses, out_dir: str = "") -> str | None:
    """Render one HR comparison figure for a phase; return its path."""
    if phase not in PHASES:
        raise ValueError(f"unknown phase {phase!r}; choose from {sorted(PHASES)}")
    suffix = PHASES[phase]

    fig, ax = plt.subplots(figsize=FIGSIZE)
    used_phases: set[int] = set()
    mass_handles = []
    plotted_masses = []
    for mass in masses:
        track = load_track(mass, suffix)
        if track is None:
            continue
        teff, lum, changes, new_phases = track
        colour = mass_colour(mass, masses)
        (track_line,) = ax.plot(teff, lum, color=colour, linewidth=1.1)
        mass_handles.append(track_line)
        plotted_masses.append(mass)
        draw_phase_markers(ax, teff, lum, changes, new_phases, colour,
                           used_phases)

    if not plotted_masses:
        plt.close(fig)
        print(f"    HR comparison: nothing to plot for phase={phase}")
        return None

    hd_line = draw_hd_limit(ax)

    ax.set_xlabel(r"$\log(T_{\mathrm{eff}}/\mathrm{K})$")
    ax.set_ylabel(r"$\log(L/L_\odot)$")
    # HR diagrams conventionally have the effective temperature decreasing
    # to the right.
    ax.invert_xaxis()
    plotstyle.grid(ax)
    side_legends(
        fig, ax, mass_handles + ([hd_line] if hd_line else []),
        [rf"{m} $M_\odot$" for m in plotted_masses]
        + (["HD limit"] if hd_line else []),
        used_phases,
    )

    out_dir = out_dir or os.path.join(utils.PLOTS_ROOT, utils.RESEARCH, "hr_mass_comparison")
    os.makedirs(out_dir, exist_ok=True)
    out_path = (
        f"{out_dir}/HR_POR_masses_{min(masses)}-{max(masses)}m_{phase}.png"
    )
    plotstyle.save_figure(fig, out_path, bbox_inches=None)
    print(f"    Saved: {out_path}")
    return out_path


def plot_all(masses=None, phases=None, out_dir: str = "") -> list[str]:
    masses = sorted(masses or DEFAULT_MASSES)
    phases = phases or list(PHASES)
    paths = []
    for phase in phases:
        path = plot_phase(phase, masses, out_dir=out_dir)
        if path is not None:
            paths.append(path)
    return paths


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="HR diagrams comparing the our-model runs across mass."
    )
    parser.add_argument(
        "--masses", type=int, nargs="+", default=DEFAULT_MASSES,
        help=f"masses to plot (default: {DEFAULT_MASSES})",
    )
    parser.add_argument(
        "--phase", choices=sorted(PHASES), nargs="+", default=None,
        help="only render these phases (default: both)",
    )
    parser.add_argument(
        "--out-dir", default="",
        help=f"output directory (default: {utils.PLOTS_ROOT}/POR/hr_mass_comparison)",
    )
    args = parser.parse_args(argv)

    paths = plot_all(args.masses, args.phase, out_dir=args.out_dir)
    return 0 if paths else 1


if __name__ == "__main__":
    raise SystemExit(main())
