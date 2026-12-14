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
ISO_COLORS = {
    "h1": "#1f77b4",
    "he3": "#aec7e8",
    "he4": "#ff7f0e",
    "c12": "#2ca02c",
    "n14": "#d62728",
    "o16": "#9467bd",
    "ne20": "#8c564b",
    "mg24": "#e377c2",
    "si28": "#7f7f7f",
    "s32": "#bcbd22",
    "ar36": "#17becf",
    "ca40": "#9edae5",
    "fe52": "#dbdb8d",
    "fe54": "#c5b0d5",
    "fe56": "#f15854",
}


def _get_valid_isos(prof) -> list[str]:
    valid = []
    for iso in KEY_ISOS:
        try:
            getattr(prof, iso)
            valid.append(iso)
        except Exception:
            pass
    return valid


def _mass_fraction_pct(value, pos=None):
    """Tick formatter: mass fraction (0-1) as a short percentage."""
    if value == 0:
        return "0"
    pct = value * 100.0
    if pct >= 10:
        return f"{pct:.0f}"
    if pct >= 1:
        return f"{pct:.1f}".rstrip("0").rstrip(".")
    return f"{pct:.2f}".rstrip("0").rstrip(".")


def _setup_ax(ax):
    ax.set_ylabel("Mass fraction (%)")
    ax.set_yscale("symlog", linthresh=0.01)
    ax.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(_mass_fraction_pct))
    plotstyle.grid(ax)
    # Legend sits just outside the right edge of the plot.
    plotstyle.legend(ax, loc="center left", bbox_to_anchor=(1.02, 0.5))


def _finalize_ax(ax):
    ax.set_ylim(bottom=0, top=1)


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
        out_dir = os.path.join(
            utils.plots_base_dir(mass, phase),
            f"plot{mass}m{'_' + phase if phase else ''}",
            "material_composition",
            utils._canonical(name),
        )
        os.makedirs(out_dir, exist_ok=True)
        _plot_abundance_evolution_from_data(
            self.model_numbers,
            self.star_ages,
            self.iso_avgs,
            self.valid_isos,
            mass,
            name,
            phase,
            out_dir,
        )


# ---------------------------------------------------------------------------
# Snapshot plots (operate on a single pre-loaded last profile)
# ---------------------------------------------------------------------------

def _plot_abundance_vs_logr(prof, mass: int, name: str, phase: str, out_dir: str) -> None:
    valid_isos = _get_valid_isos(prof)
    if not valid_isos:
        return
    fig, ax = plt.subplots(figsize=(5.0, 3.75))
    x_data = getattr(prof, "logR", None)
    if x_data is not None:
        for iso in valid_isos:
            ax.plot(
                x_data,
                getattr(prof, iso),
                label=ISO_LABELS.get(iso, iso),
                color=ISO_COLORS.get(iso, "#333333"),
                linewidth=1.2,
            )
        ax.set_xlabel(r"$\log(R/R_\odot)$")
        _setup_ax(ax)
        _finalize_ax(ax)
    plt.tight_layout()
    out_path = f"{out_dir}/abundance_vs_logR.png"
    plotstyle.save_figure(fig, out_path)
    print(f"Saved: {out_path}")


def _plot_abundance_vs_logrho(prof, mass: int, name: str, phase: str, out_dir: str) -> None:
    valid_isos = _get_valid_isos(prof)
    if not valid_isos:
        return
    fig, ax = plt.subplots(figsize=(5.0, 3.75))
    x_data = getattr(prof, "logRho", None)
    if x_data is not None:
        for iso in valid_isos:
            ax.plot(
                x_data,
                getattr(prof, iso),
                label=ISO_LABELS.get(iso, iso),
                color=ISO_COLORS.get(iso, "#333333"),
                linewidth=1.2,
            )
        ax.set_xlabel(r"$\log(\rho\,[\mathrm{g\,cm^{-3}}])$")
        _setup_ax(ax)
        _finalize_ax(ax)
    plt.tight_layout()
    out_path = f"{out_dir}/abundance_vs_logRho.png"
    plotstyle.save_figure(fig, out_path)
    print(f"Saved: {out_path}")


def _plot_abundance_evolution_from_data(
    model_numbers, star_ages, iso_avgs, valid_isos, mass, name, phase, out_dir
) -> None:
    model_numbers = np.array(model_numbers)
    star_ages = np.array(star_ages)

    for iso in valid_isos:
        iso_avgs[iso] = np.array(iso_avgs[iso])

    used_isos = [iso for iso in valid_isos if not all(np.isnan(iso_avgs[iso]))]

    sort_idx = np.argsort(model_numbers)
    model_numbers = model_numbers[sort_idx]
    star_ages = star_ages[sort_idx]
    for iso in valid_isos:
        iso_avgs[iso] = iso_avgs[iso][sort_idx]

    fig, ax = plt.subplots(figsize=(5.0, 3.75))
    for iso in used_isos:
        ax.plot(
            model_numbers,
            iso_avgs[iso],
            label=ISO_LABELS.get(iso, iso),
            color=ISO_COLORS.get(iso, "#333333"),
            linewidth=1.2,
        )
    ax.set_xlabel("Model Number")
    _setup_ax(ax)
    _finalize_ax(ax)

    if len(model_numbers) > 1:
        # One age label per model-number mark: mirror the bottom-axis ticks
        # exactly, so every mark gets its own star age and labels can't
        # drift onto the wrong mark or intersect each other.
        ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(6, integer=True))
        sec_ax = ax.secondary_xaxis("top")
        sec_ax.set_xticks(ax.get_xticks())
        sec_ax.set_xticklabels(
            [
                utils.format_star_age(
                    float(np.interp(t, model_numbers, star_ages))
                )
                for t in ax.get_xticks()
            ],
            fontsize=6.5,
        )
        sec_ax.set_xlabel("Star Age", fontsize=8)

    plt.tight_layout()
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
    out_dir = os.path.join(
        utils.plots_base_dir(mass, phase),
        f"plot{mass}m{'_' + phase if phase else ''}",
        "material_composition",
        utils._canonical(name),
    )
    os.makedirs(out_dir, exist_ok=True)
    _plot_abundance_vs_logr(prof, mass, name, phase, out_dir)
    _plot_abundance_vs_logrho(prof, mass, name, phase, out_dir)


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
