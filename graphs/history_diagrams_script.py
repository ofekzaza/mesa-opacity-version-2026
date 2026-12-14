import mesa_h5 as mr
import matplotlib.pyplot as plt

import os

# List of history file names (without extensions)
names = [
    # "normal",
    # "ours_interval_2",
    # "ours_interval_3",
    # "ours_thermal_time",
    # "ours_interval_5",
    # "ours_interval_10",
    # "mlt++",
    # "supereduction_a=2",
    # "ours_interval_40",
    # "supereduction_a=5",
    "ours",
    "ours_reduction",
]
#'supereduction_a=5' empty it doesnt run
# Initialize the plot
plt.figure()

mass = 80

import utils
import plotstyle

plotstyle.apply()

# Iterate over each history file
def plot_history_diagrams(names: list[str], mass: int, x_axis: str, y_axis: str, y_scale: str):
    plt.figure(figsize=(7.0, 4.4))
    for name in names:
        path = f"{utils.run_dir(mass, name)}/LOGS/history.data"
        plot_name = utils.parse_name_for_plots(name)
        try:
            # Load the history data
            history = mr.MesaData(path)
            # Plot log_L vs. log_Teff
            x = getattr(history, x_axis)
            if y_axis == "1":
                y = getattr(history, "time_step") / getattr(history, "kh_timescale")
            else:
                y = getattr(history, y_axis)
            (line,) = plt.plot(x, y, label=plot_name, linewidth=1.0)
            color = line.get_color()
            plt.plot(x[-1], y[-1], "s", color=color, markersize=4.5,
                     markeredgecolor="white", markeredgewidth=0.6, zorder=4)
            plt.plot(x[0], y[0], "o", color=color, markersize=4.5,
                     mfc="none", markeredgewidth=0.8, zorder=4)
        except FileNotFoundError:
            print(f"Warning: {path} not found. Skipping.")

    # Customize the plot
    plt.xlabel(utils.parse_name_for_plots(x_axis))
    plt.ylabel(utils.parse_name_for_plots(y_axis))
    if y_scale == "log":
        plt.yscale("log")
    plotstyle.grid()
    plotstyle.legend()
    plt.tight_layout()

    # Save the plot
    os.makedirs(utils.plots_base_dir(mass), exist_ok=True)
    out_path = os.path.join(utils.plots_base_dir(mass), f"Mass_{mass}_{y_axis}_vs_{x_axis}.png")
    plotstyle.save_figure(plt.gcf(), out_path)


todo = [
    ("model_number", "1", "notlog"),
    ("model_number", "time_step_sec", "log"),
    ("model_number", "kh_timescale", "log"),
]
for x_axis, y_axis, scale in todo:
    print(x_axis, y_axis)
    plot_history_diagrams(names, mass, x_axis, y_axis, scale)
