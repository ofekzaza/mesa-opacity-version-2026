import glob
import os

import matplotlib.pyplot as plt
import mesa_h5 as mr
import numpy as np

import utils
import plotstyle

plotstyle.apply()

def plot(mass: int, names: list[str], y_axis: str, phase: str = ""):

    plt.figure(figsize=(plotstyle.COLUMN_WIDTH, 2.9))

    base_colors: dict[str, str] = {}
    any_plotted = False
    max_age = None

    # If every plotted run shares a trait, drop the redundant suffix word.
    all_winds = all("_reduction" in n for n in names)
    all_post = all(n.endswith("_post") for n in names)
    all_suite = all(n.endswith("_suite") for n in names)

    for name in names:
        path = f"{utils.run_dir(mass, name)}/LOGS"

        history = None
        try:
            history = mr.MesaData(f"{path}/history.data")
        except Exception:
            pass

        if history is not None and hasattr(history, y_axis) and hasattr(history, "star_age"):
            x = getattr(history, "star_age")
            y = getattr(history, y_axis)

            kwargs, is_winds, base_name = utils.get_line_kwargs(
                name, base_colors,
                drop_winds=all_winds, drop_post=all_post, drop_suite=all_suite,
            )
            (line,) = plt.plot(x, y, **kwargs)
            color = line.get_color()
            if not is_winds:
                base_colors[base_name] = color
            plt.plot(x[-1], y[-1], "s", markersize=3.6, color=color,
                     markeredgecolor="white", markeredgewidth=0.5, zorder=4)
            plt.plot(x[0], y[0], "o", markersize=3.6, color=color,
                     mfc="none", markeredgewidth=0.8, zorder=4)
            if max_age is None or float(np.max(x)) > max_age:
                max_age = float(np.max(x))
            any_plotted = True
        else:
            prof_files = utils.list_profiles(path)
            if not prof_files:
                print(f"    evolution_graph({name}): no profiles found")
                continue
            raw = []
            missing = False
            for f_path in prof_files:
                # The mass curve needs one number and the age per profile, so
                # read just those; other files and quantities load in full.
                quick = (
                    mr.first_row_and_header(f_path, y_axis, "star_age")
                    if y_axis == "mass" else None
                )
                if quick is not None:
                    raw.append((quick[1], quick[0]))
                    continue
                try:
                    prof = mr.MesaData(f_path)
                except Exception:
                    continue
                if not hasattr(prof, y_axis):
                    if not missing:
                        print(f"    evolution_graph({name}): '{y_axis}' not in profiles")
                        missing = True
                    continue
                age = getattr(prof, "star_age")
                col = getattr(prof, y_axis)
                if y_axis == "mass":
                    val = col[0]
                else:
                    val = sum(col)
                raw.append((age, val))

            if not raw:
                print(f"    evolution_graph({name}): no data for '{y_axis}'")
                continue

            raw.sort(key=lambda x: x[0])
            ages, vals = zip(*raw)

            if max_age is None or float(ages[-1]) > max_age:
                max_age = float(ages[-1])

            kwargs, is_winds, base_name = utils.get_line_kwargs(
                name, base_colors,
                drop_winds=all_winds, drop_post=all_post, drop_suite=all_suite,
            )
            (line,) = plt.plot(ages, vals, **kwargs)
            color = line.get_color()
            if not is_winds:
                base_colors[base_name] = color
            plt.plot(ages[-1], vals[-1], "s", markersize=3.6, color=color,
                     markeredgecolor="white", markeredgewidth=0.5, zorder=4)
            plt.plot(ages[0], vals[0], "o", markersize=3.6, color=color,
                     mfc="none", markeredgewidth=0.8, zorder=4)
            any_plotted = True

    if not any_plotted:
        plt.close()
        print(f"    evolution_graph: nothing to plot for '{y_axis}'")
        return

    ax = plt.gca()
    if max_age is not None:
        utils.set_age_axis(ax, max_age)
    else:
        plt.xlabel(utils.pretty_axis_name("star_age"))
    plt.ylabel(utils.pretty_axis_name(y_axis))
    plotstyle.grid()
    handles, _labels = ax.get_legend_handles_labels()
    handles += plotstyle.end_marker_handles("Start", "End")
    plotstyle.legend_above(ax, handles=handles)
    plt.tight_layout()

    out_dir = os.path.join(
        utils.plots_base_dir(mass, phase),
        "general",
    )
    os.makedirs(out_dir, exist_ok=True)
    plotstyle.save_figure(
        plt.gcf(), f"{out_dir}/{y_axis}_vs_time.png"
    )
    print(f"    Saved: {out_dir}/{y_axis}_vs_time.png")


def plot_percentages(mass: int, names: list[str], phase: str = ""):
    """Plot core hydrogen and stellar mass percentages vs star age.

    Only the ``ours`` run is used. Core hydrogen (center_h1) is shown as
    a percentage of the mass fraction; mass is shown as a percentage of
    its initial value. The initial mass is written on the plot.
    """
    plt.figure(figsize=(plotstyle.COLUMN_WIDTH, 2.6))
    any_plotted = False
    mass_initial = None

    for name in names:
        if "POR" not in name:
            continue
        try:
            history = mr.MesaData(f"{utils.run_dir(mass, name)}/LOGS/history.data")
        except Exception as e:
            print(f"    percentages({name}): could not read history: {e}")
            continue
        if not (
            hasattr(history, "star_age")
            and hasattr(history, "star_mass")
            and hasattr(history, "center_h1")
        ):
            print(f"    percentages({name}): missing history columns")
            continue

        age = np.array(history.star_age, dtype=float)
        mass_star = np.array(history.star_mass, dtype=float)
        h_core = np.array(history.center_h1, dtype=float)

        order = np.argsort(age)
        age = age[order]
        mass_star = mass_star[order]
        h_core = h_core[order]

        mass_initial = mass_star[0]
        if not np.isfinite(mass_initial) or mass_initial == 0:
            print(f"    percentages({name}): invalid initial mass")
            continue
        max_age = float(np.max(age))

        plt.plot(
            age, 100.0 * mass_star / mass_initial, color="C0", linestyle="-",
            linewidth=1.4, label="Mass (per cent of $M_{\\rm init}$)",
        )
        plt.plot(
            age, 100.0 * h_core, color="C1", linestyle="--",
            linewidth=1.4, label="Central H mass fraction (per cent)",
        )
        any_plotted = True
        break

    if not any_plotted:
        plt.close()
        print("    percentages: nothing to plot")
        return

    utils.set_age_axis(plt.gca(), max_age)
    plt.ylabel("Per cent")
    plt.ylim(0, 105)
    plotstyle.grid()
    # The initial mass heads the legend, which sits above the axes so that
    # neither covers a curve.
    plotstyle.legend_above(
        ncol=1, title=f"$M_{{\\rm init}}={mass_initial:.4g}\\,M_\\odot$",
        title_fontsize=8,
    )
    plt.tight_layout()

    out_dir = os.path.join(
        utils.plots_base_dir(mass, phase),
        "general",
    )
    os.makedirs(out_dir, exist_ok=True)
    out_path = f"{out_dir}/H_and_mass_percent_vs_time.png"
    plotstyle.save_figure(plt.gcf(), out_path)
    print(f"    Saved: {out_path}")


def _draw_tau_figure(
    *,
    x,
    series,
    xlabel,
    out_path,
    invert_x,
    mass_initial,
    secondary_age=None,
):
    """Render one tau plot, optionally annotating model ticks with star age."""
    plt.figure(figsize=(plotstyle.COLUMN_WIDTH, 2.9))
    for tau, color, linestyle, label in series:
        plt.plot(
            x, tau, color=color, linestyle=linestyle,
            linewidth=1.2, label=label,
        )

    ax = plt.gca()
    if secondary_age is None:
        utils.set_age_axis(ax, float(np.max(x)), label=utils.TIME_LEFT_LABEL)
    else:
        plt.xlabel(xlabel)
    plt.ylabel(r"Relative rate of change (yr$^{-1}$)")
    if invert_x:
        ax.invert_xaxis()
    # Linear between -1e-12 and 1e-12 per year (rates that small are zero for
    # this plot), logarithmic outside.
    ax.set_yscale("symlog", linthresh=1e-12, linscale=0.6)
    decades = np.arange(-9, 1, 3)
    ax.set_yticks(
        [-(10.0 ** d) for d in decades[::-1]] + [0.0]
        + [10.0 ** d for d in decades]
    )
    ax.yaxis.set_minor_locator(plt.NullLocator())
    lo, hi = ax.get_ylim()
    ax.set_ylim(max(lo, -1.0), min(hi, 1.0))
    plotstyle.grid()

    title = None
    if mass_initial is not None and np.isfinite(mass_initial):
        title = f"$M_{{\\rm init}}={mass_initial:.4g}\\,M_\\odot$"
    plotstyle.legend_above(ax, ncol=1, title=title, title_fontsize=8)

    if secondary_age is not None:
        lo, hi = float(np.min(x)), float(np.max(x))
        # Avoid the default line-plot margin, which would show model numbers
        # below zero at the left edge.
        ax.set_xlim(lo, hi)
        ax.xaxis.set_major_locator(plt.MaxNLocator(4, integer=True))
        xticks = [t for t in ax.get_xticks() if lo <= t <= hi]
        ax.set_xticks(xticks)
        ax.set_xticklabels(
            [
                f"{int(round(t))}\n"
                f"{utils.format_star_age(np.interp(t, x, secondary_age))}"
                for t in xticks
            ]
        )

    plt.tight_layout()
    plotstyle.save_figure(plt.gcf(), out_path)
    print(f"    Saved: {out_path}")


def plot_taus(mass: int, names: list[str], phase: str = ""):
    """Plot tauM, tauH, tauHt for the 'ours' model only.

    tauM = (dM/dt)/M, M = star_mass
    tauH = (dH/dt)/H, H = center_h1 (hydrogen in core)
    tauHt = (dHt/dt)/Ht, Ht = total hydrogen % in star = 100*total_mass_h1/star_mass

    Two versions are written: the original star-time-to-live axis, and a model
    number axis with the corresponding star age printed under each tick.
    """
    data = None
    mass_initial = None

    for name in names:
        if "POR" not in name:
            continue
        try:
            history = mr.MesaData(f"{utils.run_dir(mass, name)}/LOGS/history.data")
        except Exception as e:
            print(f"    taus({name}): could not read history: {e}")
            continue
        if not (
            hasattr(history, "star_age")
            and hasattr(history, "star_mass")
            and hasattr(history, "center_h1")
            and hasattr(history, "total_mass_h1")
        ):
            print(f"    taus({name}): missing history columns")
            continue

        age = np.array(history.star_age, dtype=float)
        M = np.array(history.star_mass, dtype=float)
        Hc = np.array(history.center_h1, dtype=float)
        Ht_total = np.array(history.total_mass_h1, dtype=float)
        mn = (
            np.array(history.model_number, dtype=float)
            if hasattr(history, "model_number")
            else None
        )

        order = np.argsort(age)
        age = age[order]
        M = M[order]
        Hc = Hc[order]
        Ht_total = Ht_total[order]
        if mn is not None:
            mn = mn[order]

        Ht_pct = 100.0 * Ht_total / M
        mass_initial = M[0]

        def _fr(x, t):
            x = np.asarray(x, dtype=float)
            t = np.asarray(t, dtype=float)
            o = np.argsort(t)
            x = x[o]
            t = t[o]
            dxdt = np.gradient(x, t)
            res = np.full_like(dxdt, np.nan, dtype=float)
            np.divide(dxdt, x, out=res, where=x != 0)
            return t[o], res

        _t_m, tau_m = _fr(M, age)
        _t_h, tau_h = _fr(Hc, age)
        _t_ht, tau_ht = _fr(Ht_pct, age)
        data = {
            "age": age,
            "model_number": mn,
            "series": [
                (tau_m, "C0", "-", r"Stellar mass, $\dot M/M$"),
                (
                    tau_h,
                    "C1",
                    "--",
                    r"Central hydrogen, $\dot X_{\rm c}/X_{\rm c}$",
                ),
                (
                    tau_ht,
                    "C2",
                    "-.",
                    r"Total hydrogen, $\dot X_{\rm tot}/X_{\rm tot}$",
                ),
            ],
        }
        break

    if data is None:
        print("    taus: nothing to plot")
        return

    out_dir = os.path.join(
        utils.plots_base_dir(mass, phase),
        "general",
    )
    os.makedirs(out_dir, exist_ok=True)

    # Original version: star time to live.
    t_end = np.max(data["age"])
    x_time = np.maximum(t_end - data["age"], 0.0)
    _draw_tau_figure(
        x=x_time,
        series=data["series"],
        xlabel=utils.TIME_LEFT_LABEL,
        out_path=f"{out_dir}/tau_M_H_HT_vs_time.png",
        invert_x=True,
        mass_initial=mass_initial,
    )

    # Model-number version, with the corresponding star age under each tick.
    mn = data["model_number"]
    if mn is not None and len(mn) == len(data["age"]):
        model_order = np.argsort(mn)
        x_model = mn[model_order]
        age_model = data["age"][model_order]
        series_model = [
            (tau[model_order], color, linestyle, label)
            for tau, color, linestyle, label in data["series"]
        ]
        _draw_tau_figure(
            x=x_model,
            series=series_model,
            xlabel="Model number (age below)",
            out_path=f"{out_dir}/tau_M_H_HT_vs_model_number.png",
            invert_x=False,
            mass_initial=mass_initial,
            secondary_age=age_model,
        )
    else:
        print(f"    taus: no model_number column for {mass}m")
