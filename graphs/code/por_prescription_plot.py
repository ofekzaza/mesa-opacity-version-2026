"""Figure 1 -- the POR opacity-reduction prescription.

The figure shows the target opacity factor

    f_t(Gamma) = 1 / (1 + Gamma - Gamma_0)

and the actual multiplier applied by Porosity-motivated Opacity Reduction
(POR),

    f_kappa(Gamma) = 1,                              Gamma <= Gamma_0,
    f_kappa(Gamma) = (1 - alpha) + alpha * f_t(Gamma), Gamma >  Gamma_0,

for the fixed parameters Gamma_0 = 0.8 and alpha = 0.1.  The target factor is
drawn with f_t = 1 below the threshold, where the prescription is inactive.

Usage
-----
    uv run por_prescription_plot.py
    uv run graphs/por_prescription_plot.py --out-dir plotted_results/por_prescription

The PNG (300 dpi) and vector PDF are written to
``plotted_results/por_prescription/`` by default and are also produced by the
main figure pipeline (``uv run main.py``).

Figure caption
--------------
"Figure 1. The target opacity factor :math:`f_t` (Equation 4) and the actual
POR opacity multiplier :math:`f_\\kappa` (Equation 5) as functions of the
local Eddington ratio :math:`\\Gamma`. The vertical dashed line marks the
threshold :math:`\\Gamma_0=0.8`. POR applies only a fraction
:math:`\\alpha=0.1` of the reduction toward the target factor, keeping the
actual opacity reduction small and bounded."
"""

import argparse
import os

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FormatStrFormatter, MultipleLocator

import plotstyle
import utils

# Fixed parameters of the POR prescription (Equations 4 and 5 of the paper).
GAMMA_THRESHOLD = 0.8
ALPHA = 0.1

# Restrained, print-safe palette: the actual multiplier is the darker solid
# curve; the target factor is a dashed rust curve.  The two also differ in
# line style, so they remain distinguishable in grayscale.
ACTUAL_COLOR = "#1F4E79"
TARGET_COLOR = "#B4552D"
REFERENCE_COLOR = "#5F5F5F"
FAINT_COLOR = "#9A9A9A"


def target_factor(gamma):
    """Target opacity factor f_t(Gamma), with f_t = 1 below threshold."""
    gamma = np.asarray(gamma, dtype=float)
    above = 1.0 / (1.0 + (gamma - GAMMA_THRESHOLD))
    return np.where(gamma <= GAMMA_THRESHOLD, 1.0, above)


def actual_multiplier(gamma):
    """Actual POR opacity multiplier f_kappa(Gamma)."""
    gamma = np.asarray(gamma, dtype=float)
    reduced = (1.0 - ALPHA) + ALPHA * target_factor(gamma)
    return np.where(gamma <= GAMMA_THRESHOLD, 1.0, reduced)


def validate():
    """Check the implementation against the prescription and reference table."""
    # Reference values reproduced directly from the equations.  The target
    # factor is set to unity below the threshold for plotting purposes.
    reference = {
        0.0: (1.0000, 1.0000),
        0.5: (1.0000, 1.0000),
        0.8: (1.0000, 1.0000),
        1.0: (0.8333, 0.9833),
        1.5: (0.5882, 0.9588),
        2.0: (0.4545, 0.9455),
        3.0: (0.3125, 0.9313),
        4.0: (0.2381, 0.9238),
        5.0: (0.1923, 0.9192),
        6.0: (0.1613, 0.9161),
    }
    for gamma, (ft_ref, fk_ref) in reference.items():
        ft = float(target_factor(gamma))
        fk = float(actual_multiplier(gamma))
        assert abs(ft - ft_ref) < 6e-5, (gamma, ft, ft_ref)
        assert abs(fk - fk_ref) < 6e-5, (gamma, fk, fk_ref)

    # Inactive exactly at and below the threshold.
    below = np.linspace(0.0, GAMMA_THRESHOLD, 401)
    assert np.all(actual_multiplier(below) == 1.0)
    assert np.all(target_factor(below) == 1.0)

    # Continuity at the threshold and the reference values at Gamma = 1.
    assert np.isclose(actual_multiplier(GAMMA_THRESHOLD), 1.0)
    fk_one = float(actual_multiplier(1.0))
    assert np.isclose(fk_one, 0.9 + 0.1 / 1.2)
    assert np.isclose(1.0 - fk_one, 1.0 / 60.0)

    # Bounded, monotonically decreasing above threshold, asymptotic to 0.9.
    gamma = np.linspace(0.0, 50.0, 20001)
    fk = actual_multiplier(gamma)
    assert np.all(fk <= 1.0) and np.all(fk >= 1.0 - ALPHA)
    assert np.all(np.diff(fk) <= 0.0)
    assert abs(float(actual_multiplier(1.0e5)) - (1.0 - ALPHA)) < 1.0e-6

    print("POR prescription checks passed:")
    print(f"  f_kappa(1.0) = {fk_one:.6f}")
    print(f"  1 - f_kappa(1.0) = {1.0 - fk_one:.6f} "
          f"({100.0 * (1.0 - fk_one):.3f}%)")
    print(f"  f_kappa(inf) = {1.0 - ALPHA:.1f}")


def make_figure(out_dir=""):
    """Render Figure 1 and return the list of saved paths."""
    validate()
    plotstyle.apply()
    # Embed TrueType rather than Type 3 fonts in the vector PDF, as required
    # by most astronomy journals.
    plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42})

    gamma = np.linspace(0.0, 6.0, 3001)
    ft = target_factor(gamma)
    fk = actual_multiplier(gamma)
    fk_one = float(actual_multiplier(1.0))

    fig, ax = plt.subplots(figsize=(3.45, 2.6))
    fig.subplots_adjust(left=0.155, right=0.985, bottom=0.165, top=0.975)
    ax.set_axisbelow(True)

    # Reference lines (drawn behind the curves).  The vertical lines are
    # initially full-height; they are trimmed below the legend after layout
    # so the legend sits on a clean background.
    thr_line, = ax.plot(
        [GAMMA_THRESHOLD, GAMMA_THRESHOLD], [0.1, 1.05],
        color=REFERENCE_COLOR, linewidth=0.8,
        linestyle=(0, (4.0, 2.5)), zorder=1,
    )
    edd_line, = ax.plot(
        [1.0, 1.0], [0.1, 1.05],
        color=FAINT_COLOR, linewidth=0.6,
        linestyle=(0, (1.5, 1.8)), zorder=1,
    )
    ax.axhline(
        1.0 - ALPHA, color=FAINT_COLOR, linewidth=0.6,
        linestyle=(0, (1.5, 1.8)), zorder=1,
    )

    # The target factor is drawn above the actual multiplier so that the
    # dashed curve remains visible where the two coincide at f = 1.
    actual_line, = ax.plot(
        gamma, fk, color=ACTUAL_COLOR, linewidth=2.0,
        solid_capstyle="round", zorder=4,
        label="Actual POR multiplier",
    )
    target_line, = ax.plot(
        gamma, ft, color=TARGET_COLOR, linewidth=1.25,
        linestyle=(0, (5.5, 2.2)), dash_capstyle="butt", zorder=5,
        label="Target factor",
    )

    # Threshold annotation, placed in the empty region to the left of the
    # line so it does not touch either curve.
    ax.text(
        0.60, 0.55, r"Threshold: $\Gamma_0 = 0.8$",
        rotation=90, ha="center", va="center",
        fontsize=7, color="#404040",
    )

    # Classical Eddington limit: subtle line, labelled just above the curves.
    ax.text(
        1.04, 1.038, r"$\Gamma = 1$",
        ha="left", va="top", fontsize=7, color=REFERENCE_COLOR,
    )

    # Lower asymptotic limit of the actual multiplier.
    ax.text(
        5.95, 0.884, r"$f_\kappa \to 1-\alpha = 0.9$",
        ha="right", va="top", fontsize=7, color="#404040",
    )

    # Actual reduction at the Eddington limit.
    ax.plot(
        [1.0], [fk_one], marker="o", linestyle="none",
        markersize=3.6, markerfacecolor=ACTUAL_COLOR,
        markeredgecolor="white", markeredgewidth=0.6, zorder=6,
    )
    ax.annotate(
        "1.67% reduction",
        xy=(1.0, fk_one), xytext=(1.92, 1.004),
        textcoords="data", ha="left", va="center",
        fontsize=7, color="#333333",
        arrowprops=dict(
            arrowstyle="-", color="#555555", linewidth=0.6,
            shrinkA=1.5, shrinkB=2.0,
        ),
        zorder=6,
    )

    # Axes and ticks.  The 0.1 vertical spacing keeps the small differences
    # between the two curves readable without any axis distortion.
    ax.set_xlim(0.0, 6.0)
    ax.set_ylim(0.1, 1.05)
    ax.set_xlabel(r"$\Gamma = L_{\mathrm{rad}}/L_{\mathrm{Edd}}$")
    ax.set_ylabel("Opacity multiplier")
    ax.xaxis.set_major_locator(MultipleLocator(1.0))
    ax.xaxis.set_minor_locator(MultipleLocator(0.5))
    ax.yaxis.set_major_locator(MultipleLocator(0.1))
    ax.yaxis.set_minor_locator(MultipleLocator(0.05))
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))

    plotstyle.grid(ax, alpha=0.18, linewidth=0.45)
    plotstyle.legend(
        ax, handles=[actual_line, target_line], loc="lower left",
        borderaxespad=0.35, labelspacing=0.3, handlelength=2.3,
    )

    # Trim the vertical reference lines so they do not run underneath the
    # legend: keep only the part above the legend's top edge (+ small gap).
    fig.canvas.draw()
    leg = ax.get_legend()
    if leg is not None:
        bb = leg.get_window_extent(fig.canvas.get_renderer())
        inv = ax.transData.inverted()
        y_legend_top = max(
            inv.transform((bb.x0, bb.y1))[1],
            inv.transform((bb.x1, bb.y1))[1],
        )
        y_lo = ax.get_ylim()[0]
        y_hi = ax.get_ylim()[1]
        y_cut = min(max(y_legend_top + 0.02, y_lo), y_hi)
        thr_line.set_data([GAMMA_THRESHOLD, GAMMA_THRESHOLD],
                          [y_cut, y_hi])
        edd_line.set_data([1.0, 1.0], [y_cut, y_hi])

    out_dir = out_dir or f"{utils.PLOTS_ROOT}/por_prescription"
    os.makedirs(out_dir, exist_ok=True)
    # No extension here: save_figure appends ".png" and ".pdf" to the base
    # name, producing exactly figure1_por_opacity_prescription.png/.pdf.
    out_base = os.path.join(out_dir, "figure1_por_opacity_prescription")
    plotstyle.save_figure(fig, out_base, formats=("png", "pdf"),
                          bbox_inches="tight")
    out_paths = [f"{out_base}.{fmt}" for fmt in ("png", "pdf")]
    for p in out_paths:
        print(f"Saved: {p}")
    return out_paths


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Render Figure 1: the POR opacity-reduction prescription."
    )
    parser.add_argument(
        "--out-dir", default="",
        help=f"output directory (default: {utils.PLOTS_ROOT}/por_prescription)",
    )
    args = parser.parse_args(argv)
    return 0 if make_figure(args.out_dir) else 1


if __name__ == "__main__":
    raise SystemExit(main())
