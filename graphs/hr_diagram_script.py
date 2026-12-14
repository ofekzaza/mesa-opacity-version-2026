import os

import matplotlib.pyplot as plt
import mesa_h5 as mr

import utils
import plotstyle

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
    "ours",
    "ours_reduction",
    # "mlt++",
    "supereduction_a=2",
    # "supereduction_a=2_post",
    "supereduction_a=2_reduction",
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
    phase_suffix = f"_{phase}" if phase else ""
    fig, ax = plt.subplots(figsize=(7.0, 5.0))

    # If every plotted run shares a trait, drop the redundant suffix word.
    all_winds = all("_reduction" in n for n in names)
    all_post = all(n.endswith("_post") for n in names)
    all_suite = all(n.endswith("_suite") for n in names)

    for name in names:
        path = f"{utils.run_dir(mass, name)}/LOGS/history.data"

        try:
            # Load the history data
            history = mr.MesaData(path)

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
                    color=color, markersize=4.5, markeredgecolor="white",
                    markeredgewidth=0.6, zorder=4)
            ax.plot(history.log_Teff[0], history.log_L[0], "o",
                    color=color, markersize=4.5, mfc="none",
                    markeredgewidth=0.8, zorder=4)
        except FileNotFoundError:
            print(f"Warning: {path} not found. Skipping.")

    # Customize the plot
    ax.set_xlabel(r"$\log\,(T_{\mathrm{eff}}/\mathrm{K})$")
    ax.set_ylabel(r"$\log\,(L/L_\odot)$")
    # HR diagrams have Teff decreasing to the right
    ax.invert_xaxis()
    plotstyle.grid(ax)
    plotstyle.legend(ax, fontsize=8)

    # Save the plot
    os.makedirs(os.path.join(utils.plots_base_dir(mass, phase), f"plot{mass}m{phase_suffix}"), exist_ok=True)
    out_path = (
        f"{utils.plots_base_dir(mass, phase)}/plot{mass}m{phase_suffix}/"
        f"mass_{mass}_hr_diagram_comparison.png"
    )
    plotstyle.save_figure(fig, out_path)


if __name__ == "__main__":
    plot_hr_diagram(MASS, NAMES)
