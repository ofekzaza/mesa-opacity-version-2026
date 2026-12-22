import os

import matplotlib as mpl
import matplotlib.pyplot as plt
import mesa_h5 as mr
import numpy as np

import utils
import plotstyle

plotstyle.apply()

KEY_ISOS = ["h1", "he4", "c12", "n14", "o16", "ne20", "mg24", "si28", "s32", "ar36", "ca40", "fe52", "fe54", "fe56"]
ISO_LABELS = {
    "h1": r"H",
    "he3": r"$^3$He",
    "he4": r"$^4$He",
    "c12": r"$^{12}$C",
    "n14": r"$^{14}$N",
    "o16": r"$^{16}$O",
    "ne20": r"$^{20}$Ne",
    "mg24": r"$^{24}$Mg",
    "si28": r"$^{28}$Si",
    "s32": r"$^{32}$S",
    "ar36": r"$^{36}$Ar",
    "ca40": r"$^{40}$Ca",
    "fe52": r"$^{52}$Fe",
    "fe54": r"$^{54}$Fe",
    "fe56": r"$^{56}$Fe",
}
# Colours are all dark enough to read on white; with up to 14 curves the dash
# pattern (ISO_LINESTYLES) carries half of the distinction.
ISO_COLORS = {
    "h1": "#1f77b4",
    "he3": "#5b8db8",
    "he4": "#ff7f0e",
    "c12": "#2ca02c",
    "n14": "#d62728",
    "o16": "#9467bd",
    "ne20": "#8c564b",
    "mg24": "#e377c2",
    "si28": "#7f7f7f",
    "s32": "#9a9b1c",
    "ar36": "#17a2b8",
    "ca40": "#000000",
    "fe52": "#b8860b",
    "fe54": "#1b2a6b",
    "fe56": "#8b0000",
}
_DASH = (0, (4, 1.4))
_DOT = (0, (1, 1.1))
_DASHDOT = (0, (4, 1.2, 1, 1.2))
ISO_LINESTYLES = {
    "h1": "-", "he3": _DOT, "he4": "-",
    "c12": _DASH, "n14": _DOT, "o16": _DASHDOT,
    "ne20": _DASH, "mg24": _DOT, "si28": _DASHDOT,
    "s32": _DASH, "ar36": _DOT, "ca40": _DASHDOT,
    "fe52": _DASH, "fe54": _DOT, "fe56": "-",
}

# Lowest mass fraction shown.  An isotope that never rises above it is left
# out of the plot and of the legend.
MASS_FRACTION_FLOOR = 1e-4

FIGSIZE = (plotstyle.COLUMN_WIDTH, 2.9)


def _get_valid_isos(prof) -> list[str]:
    valid = []
    for iso in KEY_ISOS:
        try:
            getattr(prof, iso)
            valid.append(iso)
        except Exception:
            pass
    return valid


def _visible(values) -> bool:
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    return values.size > 0 and float(values.max()) > MASS_FRACTION_FLOOR


def _draw_isotopes(ax, x, curves: dict) -> bool:
    """Draw one curve per isotope that is visible above the floor."""
    drawn = False
    for iso, values in curves.items():
        if not _visible(values):
            continue
        ax.plot(
            x, values,
            label=ISO_LABELS.get(iso, iso),
            color=ISO_COLORS.get(iso, "#333333"),
            linestyle=ISO_LINESTYLES.get(iso, "-"),
            linewidth=1.1,
        )
        drawn = True
    return drawn


def _setup_ax(ax, ylabel="Mass fraction"):
    """Logarithmic mass-fraction axis, legend in a strip above the plot."""
    ax.set_ylabel(ylabel)
    ax.set_yscale("log")
    ax.set_ylim(MASS_FRACTION_FLOOR, 1.5)
    plotstyle.grid(ax)
    plotstyle.legend_above(ax, ncol=5, handlelength=2.2)


def _out_dir(mass: int, name: str, phase: str) -> str:
    out_dir = os.path.join(
        utils.plots_base_dir(mass, phase),
        "material_composition",
        utils._canonical(name),
    )
    os.makedirs(out_dir, exist_ok=True)
    return out_dir


# ---------------------------------------------------------------------------
# Streaming collector
# ---------------------------------------------------------------------------

class CompositionEvolutionCollector:
    """Accumulates mass-weighted isotope averages (scalars) during a streaming pass.

    Only scalars are held in memory after each profile — the full arrays are
    reduced immediately inside consume() before the MesaData object is discarded.
    """

    def __init__(self):
        self.model_numbers: list[float] = []
        self.star_ages: list[float] = []
        self.valid_isos: list[str] = []
        self.iso_avgs: dict[str, list[float]] = {}
        self._initialized = False

    def consume(self, prof) -> None:
        # Determine which isotopes are present from the first profile
        if not self._initialized:
            self.valid_isos = [iso for iso in KEY_ISOS if hasattr(prof, iso)]
            self.iso_avgs = {iso: [] for iso in self.valid_isos}
            self._initialized = True

        try:
            mn = float(getattr(prof, "model_number"))
            sa = float(getattr(prof, "star_age"))
            dm = np.array(getattr(prof, "dm"), dtype=float)
            total_mass = float(np.sum(dm))
        except Exception:
            return

        self.model_numbers.append(mn)
        self.star_ages.append(sa)
        for iso in self.valid_isos:
            try:
                iso_data = np.array(getattr(prof, iso), dtype=float)
                self.iso_avgs[iso].append(float(np.sum(iso_data * dm) / total_mass))
            except Exception:
                self.iso_avgs[iso].append(float("nan"))

    def render(self, mass: int, name: str, phase: str = "") -> None:
        if not self.model_numbers:
            return
        _plot_abundance_evolution_from_data(
            self.model_numbers,
            self.star_ages,
            self.iso_avgs,
            self.valid_isos,
            mass,
            name,
            phase,
            _out_dir(mass, name, phase),
        )


# ---------------------------------------------------------------------------
# Snapshot plots (operate on a single pre-loaded last profile)
# ---------------------------------------------------------------------------

def _plot_abundance_profile(prof, x_axis: str, x_units: str, out_dir: str) -> None:
    """Mass fractions through the star in the last saved profile."""
    valid_isos = _get_valid_isos(prof)
    x_data = getattr(prof, x_axis, None)
    if not valid_isos or x_data is None:
        return
    fig, ax = plt.subplots(figsize=FIGSIZE)
    if not _draw_isotopes(ax, x_data, {iso: getattr(prof, iso) for iso in valid_isos}):
        plt.close(fig)
        return
    ax.set_xlabel(utils.format_axis_label(x_axis, x_units))
    _setup_ax(ax)
    fig.tight_layout()
    out_path = f"{out_dir}/abundance_vs_{x_axis}.png"
    plotstyle.save_figure(fig, out_path)
    print(f"Saved: {out_path}")


def _plot_abundance_evolution_from_data(
    model_numbers, star_ages, iso_avgs, valid_isos, mass, name, phase, out_dir
) -> None:
    """Whole-star (mass-weighted) mean mass fractions against model number."""
    model_numbers = np.array(model_numbers)
    star_ages = np.array(star_ages)

    sort_idx = np.argsort(model_numbers)
    model_numbers = model_numbers[sort_idx]
    star_ages = star_ages[sort_idx]
    curves = {iso: np.array(iso_avgs[iso])[sort_idx] for iso in valid_isos}

    fig, ax = plt.subplots(figsize=FIGSIZE)
    if not _draw_isotopes(ax, model_numbers, curves):
        plt.close(fig)
        return
    _setup_ax(ax, ylabel="Mean mass fraction in the star")

    if len(model_numbers) > 1:
        # The age of each marked model is written under its model number.
        ax.set_xlim(float(model_numbers[0]), float(model_numbers[-1]))
        ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(4, integer=True))
        ticks = [t for t in ax.get_xticks()
                 if model_numbers[0] <= t <= model_numbers[-1]]
        ax.set_xticks(ticks)
        ax.set_xticklabels([
            f"{int(t)}\n"
            f"{utils.format_star_age(float(np.interp(t, model_numbers, star_ages)))}"
            for t in ticks
        ])
        ax.set_xlabel("Model number (age below)")
    else:
        ax.set_xlabel("Model number")

    fig.tight_layout()
    out_path = f"{out_dir}/abundance_evolution.png"
    plotstyle.save_figure(fig, out_path)
    print(f"Saved: {out_path}")


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def load_last_profile(mass: int, name: str) -> "mr.MesaData | None":
    """Load the last profile for a run exactly once."""
    path = f"{utils.run_dir(mass, name)}/LOGS"
    try:
        return mr.MesaData(utils.get_last_profile_path(path))
    except Exception as e:
        print(f"    material_composition: could not load last profile for {name}: {e}")
        return None


def plot_snapshots(prof, mass: int, name: str, phase: str = "") -> None:
    """Render abundance-vs-logR and abundance-vs-logRho from a pre-loaded profile."""
    out_dir = _out_dir(mass, name, phase)
    _plot_abundance_profile(prof, "logR", "", out_dir)
    _plot_abundance_profile(prof, "logRho", "g/cm^3", out_dir)


def plot(mass: int, name: str, phase: str = "") -> None:
    """Standalone entry point — loads last profile once, streams all profiles once."""
    from stream import stream_profiles

    last_prof = load_last_profile(mass, name)
    if last_prof is not None:
        plot_snapshots(last_prof, mass, name, phase=phase)

    evo_collector = CompositionEvolutionCollector()
    path = f"{utils.run_dir(mass, name)}/LOGS"
    stream_profiles(path, [evo_collector])
    evo_collector.render(mass, name, phase=phase)


def plot_all(mass: int, names: list[str]) -> None:
    for name in names:
        try:
            plot(mass, name)
        except Exception as e:
            print(f"Error plotting {name}: {e}")


if __name__ == "__main__":
    for mass in [80]:
        names = ["POR"]
        plot_all(mass, names)
