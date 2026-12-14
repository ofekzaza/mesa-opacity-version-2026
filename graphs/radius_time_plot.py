"""Radius-versus-time diagrams comparing the "ours" models across mass.

For each phase (pre-MS and post-MS) two versions are produced: one with a
logarithmic time axis and one with a linear time axis.  Both use
``log(R / R_sun)`` on the radius axis.  Each mass is drawn as its own
colour-coded track against ``star_age``, using the same colour per mass as the
HR comparison plots.

Usage
-----
    uv run radius_time_plot.py
    uv run radius_time_plot.py --masses 30 50 100
    uv run radius_time_plot.py --phase pre_ms --scale log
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
from hr_mass_comparison import DEFAULT_MASSES, MASS_COLOURS, PHASES


def _mass_colour(mass, masses):
    if mass in MASS_COLOURS:
        return MASS_COLOURS[mass]
    sample = np.linspace(0.05, 0.95, len(masses))
    idx = list(masses).index(mass)
    return plt.cm.viridis(float(sample[idx]))


def load_track(mass: int, suffix: str):
    """Return (star_age, log_R, phase-change indices) for one run.

    The phase-change indices mark where ``phase_of_evolution`` changes value
    (i.e. where a new evolutionary phase begins); None if the column is
    absent.  Returns None if the run cannot be read.
    """
    path = f"{utils.run_dir(mass, suffix)}/LOGS/history.data"
    try:
        hist = mr.MesaData(path)
    except Exception as exc:
        print(f"    Radius-time: could not read {path}: {exc}")
        return None

    age = np.asarray(hist.star_age, dtype=float)
    log_r = np.asarray(hist.log_R, dtype=float)
    model = np.asarray(hist.model_number, dtype=float)
    good = (
        np.isfinite(age) & np.isfinite(log_r) & (model > 0) & (age > 0.0)
    )
    age, log_r = age[good], log_r[good]
    if age.size < 2:
        print(f"    Radius-time: no usable history rows in {path}")
        return None

    changes = None
    new_phases = None
    if hasattr(hist, "phase_of_evolution"):
        phase = np.asarray(hist.phase_of_evolution, dtype=float)[good]
        change_idx = np.where(np.diff(phase) != 0)[0] + 1
        changes = change_idx
        new_phases = phase[change_idx].astype(int)
    return age, log_r, changes, new_phases


def plot_phase(
    phase: str, masses, out_dir: str = "", log_scale: bool = True
) -> str | None:
    """Render one radius-time comparison figure for a phase."""
    if phase not in PHASES:
        raise ValueError(f"unknown phase {phase!r}; choose from {sorted(PHASES)}")
    suffix = PHASES[phase]
    phase_label = phase.replace("_", "-").replace("ms", "MS")
    scale_label = "log time" if log_scale else "linear time"
    scale_suffix = "log" if log_scale else "linear"

    fig, ax = plt.subplots(figsize=(8.4, 5.2))
    plotted = 0
    used_phases: set[int] = set()
    mass_handles = []
    plotted_masses = []
    for mass in masses:
        track = load_track(mass, suffix)
        if track is None:
            continue
        age, y, changes, new_phases = track
        # Both versions use log(R/R_sun) on the radius axis; they differ only
        # in whether the time axis is logarithmic.
        colour = _mass_colour(mass, masses)
        (track_line,) = ax.plot(
            age, y, color=colour, linewidth=1.8, alpha=0.95,
        )
        mass_handles.append(track_line)
        plotted_masses.append(mass)
        # Mark where each evolutionary phase begins (column
        # phase_of_evolution changes value) with a distinct marker per phase.
        if changes is not None and len(changes):
            for i, code in zip(changes, new_phases):
                code = int(code)
                _label, colour, marker, alpha, size = utils.PHASE_INFO.get(
                    code, (f"phase {code}", "#333333", "o", 1.0, 5.3)
                )
                # Solid marker, no halo ring (a white rim would erase the
                # line/background around the marker).
                ax.plot(age[i], y[i], marker, color=colour,
                        markersize=size, markerfacecolor=colour,
                        markeredgecolor=colour, markeredgewidth=0.8,
                        alpha=alpha, zorder=5)
                used_phases.add(code)
        plotted += 1

    if plotted == 0:
        plt.close(fig)
        print(f"    Radius-time: nothing to plot for phase={phase}")
        return None

    if log_scale:
        ax.set_xscale("log")
    ax.set_xlabel("Star age (yr)")
    ax.set_ylabel(r"$\log\,(R/R_\odot)$")
    ax.grid(True, which="both", alpha=0.2, linewidth=0.6)
    # Both legends sit just outside the axes' right edge (adjacent) and are
    # stacked directly on top of each other with no gap.
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    ax_bb = ax.get_window_extent(ren)
    phase_y = 1.0
    if used_phases:
        phase_handles = [
            plt.Line2D(
                [], [], marker=style[2], color=style[1],
                markerfacecolor=style[1], markeredgecolor=style[1],
                markeredgewidth=0.8, markersize=style[4], alpha=style[3],
                label=style[0],
            )
            for code, style in sorted(utils.PHASE_INFO.items())
            if code in used_phases
        ]
        phase_leg = fig.legend(
            handles=phase_handles, loc="upper left",
            bbox_to_anchor=(1.01, phase_y), bbox_transform=ax.transAxes,
            title="Phase", fontsize=7.5, title_fontsize=8,
            framealpha=1.0,
        )
        phase_y -= (phase_leg.get_window_extent(ren).height + 8) / ax_bb.height

    if mass_handles:
        fig.legend(
            handles=mass_handles, loc="upper left",
            bbox_to_anchor=(1.01, phase_y), bbox_transform=ax.transAxes,
            labels=[rf"{m} $M_\odot$" for m in plotted_masses],
            title=r"Mass", fontsize=9, title_fontsize=9,
            framealpha=1.0,
        )
    fig.tight_layout(rect=[0, 0, 0.84, 1])

    out_dir = out_dir or f"{utils.PLOTS_ROOT}/radius_time"
    os.makedirs(out_dir, exist_ok=True)
    out_path = (
        f"{out_dir}/RADIUS_ours_masses_{min(masses)}-{max(masses)}m_{phase}"
        f"_{scale_suffix}.png"
    )
    plotstyle.save_figure(fig, out_path, bbox_inches=None)
    print(f"    Saved: {out_path}")
    return out_path


def plot_all(masses=None, phases=None, out_dir: str = "",
             scales=("log", "linear")) -> list[str]:
    masses = sorted(masses or DEFAULT_MASSES)
    phases = phases or list(PHASES)
    paths = []
    for phase in phases:
        for scale in scales:
            path = plot_phase(
                phase, masses, out_dir=out_dir, log_scale=(scale == "log")
            )
            if path is not None:
                paths.append(path)
    return paths


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Radius-versus-time diagrams for the our-model runs."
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
        "--scale", choices=("log", "linear"), nargs="+",
        default=("log", "linear"),
        help="axis scale(s) to render (default: both)",
    )
    parser.add_argument(
        "--out-dir", default="",
        help=f"output directory (default: {utils.PLOTS_ROOT}/radius_time)",
    )
    args = parser.parse_args(argv)

    paths = plot_all(
        args.masses, args.phase, out_dir=args.out_dir, scales=args.scale
    )
    return 0 if paths else 1


if __name__ == "__main__":
    raise SystemExit(main())
