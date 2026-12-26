import os

import matplotlib.pyplot as plt
import mesa_h5 as mr

import utils
import plotstyle
from hr_mass_comparison import draw_hd_limit

plotstyle.apply()

# List of history file names (without extensions)
NAMES = [
    # "normal",
    # "ours_interval_2",
    # "ours_interval_3",
    # "ours_thermal_time",
    # "ours_interval_5",
    # "ours_interval_10",
    # "normal",
    "POR",
    # "mlt++",
    "SAR_2",
    # "SAR_2_post",
    # "help",
    # "ours_interval_40",
    # "supereduction_a=5",
]
#'supereduction_a=5' empty it doesnt run
# Initialize the plot
plt.figure()

MASS = 60

import utils


def plot_hr_diagram(mass: int, names: list[str], phase: str = ""):
    base_colors = {}
    fig, ax = plt.subplots(figsize=(plotstyle.COLUMN_WIDTH, 3.4))

    # If every plotted run shares a trait, drop the redundant suffix word.
    all_winds = all("" in n for n in names)
    all_post = all(n.endswith("_post") for n in names)
    all_suite = all(n.endswith("_suite") for n in names)

    for name in names:
        path = f"{utils.run_dir(mass, name)}/LOGS/history.data"

        try:
            # Load the history data
            history = mr.MesaData(path)
            if len(history.log_Teff) < 2:
                # A run that stopped at its first model has no track to draw.
                print(f"    hr_diagram: {name} has no track, skipping")
                continue

            kwargs, is_winds, base_name = utils.get_line_kwargs(
                name, base_colors,
                drop_winds=all_winds, drop_post=all_post, drop_suite=all_suite,
            )

            # Plot log_L vs. log_Teff
            (line,) = ax.plot(history.log_Teff, history.log_L, **kwargs)
            color = line.get_color()

            if not is_winds:
                base_colors[base_name] = color

            ax.plot(history.log_Teff[-1], history.log_L[-1], "s",
                    color=color, markersize=3.6, markeredgecolor="white",
                    markeredgewidth=0.5, zorder=4)
            ax.plot(history.log_Teff[0], history.log_L[0], "o",
                    color=color, markersize=3.6, mfc="none",
                    markeredgewidth=0.8, zorder=4)
        except FileNotFoundError:
            print(f"Warning: {path} not found. Skipping.")

    # Customize the plot
    ax.set_xlabel(r"$\log(T_{\mathrm{eff}}/\mathrm{K})$")
    ax.set_ylabel(r"$\log(L/L_\odot)$")
    # HR diagrams have Teff decreasing to the right
    ax.invert_xaxis()
    plotstyle.grid(ax)
    handles, _labels = ax.get_legend_handles_labels()
    if not handles:
        plt.close(fig)
        return
    hd_line = draw_hd_limit(ax)
    handles += plotstyle.end_marker_handles("Start", "End")
    if hd_line is not None:
        handles.append(hd_line)
    plotstyle.legend_above(ax, handles=handles)
    fig.tight_layout()

    # Save the plot
    out_dir = os.path.join(
        utils.plots_base_dir(mass, phase),
        "general",
    )
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "hr_diagram_comparison.png")
    plotstyle.save_figure(fig, out_path)


if __name__ == "__main__":
    plot_hr_diagram(MASS, NAMES)
