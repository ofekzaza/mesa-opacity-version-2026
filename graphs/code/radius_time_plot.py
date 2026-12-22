"""Radius-versus-time diagrams comparing the POR models across mass.

For each phase (PMS and ZAMS) two versions are produced: one with a
logarithmic time axis and one with a linear time axis.  Both use
``log(R / R_sun)`` on the radius axis.  Each mass is drawn as its own
colour-coded track against ``star_age``, using the same colour per mass as the
HR comparison plots.

Usage
-----
    uv run radius_time_plot.py
    uv run radius_time_plot.py --masses 30 50 100
    uv run radius_time_plot.py --phase PMS --scale log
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
from hr_mass_comparison import (
    DEFAULT_MASSES, FIGSIZE, PHASES, draw_phase_markers, mass_colour,
    side_legends,
)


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
    scale_suffix = "log" if log_scale else "linear"

    fig, ax = plt.subplots(figsize=FIGSIZE)
    used_phases: set[int] = set()
    mass_handles = []
    plotted_masses = []
    max_age = 0.0
    second_ages: list[float] = []
    for mass in masses:
        track = load_track(mass, suffix)
        if track is None:
            continue
        age, y, changes, new_phases = track
        # Both versions use log(R/R_sun) on the radius axis; they differ only
        # in whether the time axis is logarithmic.
        colour = mass_colour(mass, masses)
        (track_line,) = ax.plot(age, y, color=colour, linewidth=1.1)
        mass_handles.append(track_line)
        plotted_masses.append(mass)
        max_age = max(max_age, float(age.max()))
        second_ages.append(float(age[1]))
        draw_phase_markers(ax, age, y, changes, new_phases, colour,
                           used_phases)

    if not plotted_masses:
        plt.close(fig)
        print(f"    Radius-time: nothing to plot for phase={phase}")
        return None

    if log_scale:
        ax.set_xscale("log")
        ax.set_xlabel("Age (yr)")
        # The first history row sits at a tiny age and nothing changes until
        # the second one; starting the axis just before the second row keeps
        # several empty decades off the plot.
        if second_ages:
            ax.set_xlim(left=0.5 * min(second_ages))
    else:
        utils.set_age_axis(ax, max_age)
    ax.set_ylabel(r"$\log(R/R_\odot)$")
    plotstyle.grid(ax)
    side_legends(
        fig, ax, mass_handles,
        [rf"{m} $M_\odot$" for m in plotted_masses], used_phases,
    )

    out_dir = out_dir or os.path.join(utils.PLOTS_ROOT, utils.RESEARCH, "radius_time")
    os.makedirs(out_dir, exist_ok=True)
    out_path = (
        f"{out_dir}/RADIUS_POR_masses_{min(masses)}-{max(masses)}m_{phase}"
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
        help=f"output directory (default: {utils.PLOTS_ROOT}/POR/radius_time)",
    )
    args = parser.parse_args(argv)

    paths = plot_all(
        args.masses, args.phase, out_dir=args.out_dir, scales=args.scale
    )
    return 0 if paths else 1


if __name__ == "__main__":
    raise SystemExit(main())
