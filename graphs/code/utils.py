import contextlib
import os

import matplotlib as mpl
import plotstyle

# The repo root is three levels up from this file (graphs/code/utils.py).
# All data paths are anchored here so the scripts work no matter which
# working directory they are launched from.
PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# graphs/ — parent of this code/ package.
_GRAPHS_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

RESEARCH = "POR"  # default research area (top level under runs/)
RUNS_PARENT = os.path.join(PROJECT_ROOT, "runs")
RUNS_ROOT = os.path.join(RUNS_PARENT, RESEARCH)
PLOTS_ROOT = os.path.join(_GRAPHS_ROOT, "plots")

# Runs live at runs/<research>/<mass>m/<model>/<PMS|ZAMS>/<scheme>.  The model
# is the variant (base, cold, default, memtest, suite, ...); "base" holds the
# runs without a variant.
BASE_MODEL = "base"

# Where run_dir() and plots_base_dir() look when not told explicitly.  main.py
# sets this for each group of runs with run_group(), so the plot modules only
# ever deal with (mass, name) and never with the folder layout.  Standalone
# scripts get POR / base / no phase.
_group = {"research": RESEARCH, "model": BASE_MODEL, "phase": None}


@contextlib.contextmanager
def run_group(research: str, model: str, phase: str | None = None):
    """Inside the block, run_dir() and plots_base_dir() default to this
    research area and model, and run_dir() to this phase."""
    saved = dict(_group)
    _group.update(research=research, model=model, phase=phase)
    try:
        yield
    finally:
        _group.update(saved)

# MESA phase_of_evolution codes -> (short label, colour, marker, alpha, size).
# Codes 1-13 per star_data/public/star_data_def.inc (MESA 26.4.1):
#   1 starting, 2 Pre-MS, 3 ZAMS, 4 IAMS, 5 TAMS, 6 He burn,
#   7 ZACHeB, 8 TACHeB, 9 TP-AGB, 10 C, 11 Ne, 12 O, 13 Si, 14 WDCS.
# Colours ramp from bright pink (MS) down to dark red (Si); opacity grows
# with evolutionary stage (early phases translucent, late phases solid).
PHASE_INFO = {
    1: ("Start", "#7F7F7F", "o", 0.55, 5.3),
    2: ("Pre-MS", "#E8A0A0", "8", 0.60, 5.3),
    3: ("MS", "#F0729C", "s", 0.65, 5.3),
    4: ("IAMS", "#E96D94", "^", 0.68, 5.3),
    5: ("TAMS", "#E65A82", "v", 0.70, 5.3),
    6: ("He", "#DA4E72", "D", 0.72, 5.3),
    7: ("He (Z)", "#D24362", "P", 0.76, 5.3),
    8: ("He (T)", "#C73454", "X", 0.80, 5.3),
    9: ("TP-AGB", "#B72B4A", "h", 0.85, 5.3),
    10: ("C", "#A8213E", "P", 0.88, 5.3),
    11: ("Ne", "#981A37", "X", 0.92, 5.3),
    12: ("O", "#881432", "*", 0.96, 5.3),
    13: ("Si", "#7F0000", "o", 1.0, 4.0),
    14: ("WDCS", "#9E9E9E", "s", 1.0, 5.3),
}

# Legend acronyms used across the figures:
#   POR = porosity reduction (the "ours" model)
#   SAR = superadiabatic reduction (parameter a written lowercase: a = 2, 5)
OURS_NAME = "POR"

def _phase_dir(phase: str) -> str:
    """Map a phase string from the plotting pipeline ("PMS", "ZAMS",
    "suite", ...) onto the physical PMS/ZAMS folder level."""
    # PMS_* and suite runs start on the pre-main-sequence.
    return "ZAMS" if phase.startswith("ZAMS") else "PMS"


def plots_base_dir(mass=None, phase=None, model=None, research=None):
    """Output directory for a run's graphs, mirroring the runs layout:

        graphs/plots/POR/30m/cold/ZAMS   (mass + phase given)
        graphs/plots/POR/30m/cold        (mass given, no phase)
        graphs/plots                     (global figures, mass=None)

    model and research default to the current run_group() (base / POR
    outside one).
    """
    if mass is None:
        return PLOTS_ROOT
    parts = [PLOTS_ROOT, research or _group["research"], f"{mass}m",
             model or _group["model"]]
    if phase:
        parts.append(_phase_dir(phase))
    return os.path.join(*parts)


# Model-variant aliases (old folder tokens -> current names).
_ALIASES = (
    ("supereduction_a=2", "SAR_2"),
    ("supereduction_a=5", "SAR_5"),
    ("ours", "POR"),
)


def _canonical(name: str) -> str:
    name = name.replace("_post", "").replace("_reduction", "")
    for old, new in _ALIASES:
        name = name.replace(old, new)
    return name


def run_dir(mass: int | str, name: str, phase: str | None = None,
            model: str | None = None, research: str | None = None) -> str:
    """Path to a run folder under the nested layout, e.g.

        runs/POR/30m/cold/PMS/POR

    phase, model and research default to the current run_group() (no
    phase / base / POR outside one).  Without a phase, the PMS/ZAMS level is
    chosen by where the folder actually lives (PMS first, ZAMS first for
    ``_post`` names); the same name exists under both, so main.py always
    sets the phase.

    Legacy names are accepted and canonicalized: ``_post`` (the old ZAMS
    marker, now encoded in the folder location), ``_reduction`` (redundant,
    since every run folder carries it) and the scheme aliases
    (``ours`` -> ``POR``, ``supereduction_a=2`` -> ``SAR_2``, ...).
    """
    base = os.path.join(RUNS_PARENT, research or _group["research"],
                        f"{mass}m", model or _group["model"])
    canon = _canonical(name)
    phase = phase or _group["phase"]
    if phase:
        phases = (_phase_dir(phase),)
    else:
        # Names that meant post-MS prefer the ZAMS level; everything else PMS.
        phases = ("ZAMS", "PMS") if "_post" in name else ("PMS", "ZAMS")
    for candidate in (canon, name):
        for ph in phases:
            p = os.path.join(base, ph, candidate)
            if os.path.isdir(p):
                return p
    # Not found: return the expected path so the caller's error names it.
    return os.path.join(base, phases[0], name)
SUPEREDUCTION_NAME = "SAR"


REPLACE_DICT = {
    "supereduction": SUPEREDUCTION_NAME,
    "_reduction": "_winds",
    "_": " ",
    "-": " ",
    "mlt++": "MLT++",
    "Ledd": r"$L_{edd}$",
    "normal": "default",
}


def parse_name_for_plots(name: str) -> str:
    # plot_name = name.lower()
    plot_name = name.replace("ours", OURS_NAME) if "ours" in name else name

    for old, new in REPLACE_DICT.items():
        plot_name = plot_name.replace(old, new)

    plot_name = plot_name.title()
    # Restore acronyms that title-casing would mangle (POR, SAR, MLT++).
    for acronym in (OURS_NAME, SUPEREDUCTION_NAME, "MLT++"):
        plot_name = plot_name.replace(acronym.title(), acronym)
    # Keep the model parameter a lowercase (a = 2, 5) after title-casing.
    plot_name = plot_name.replace("A=", "a=")
    return plot_name


pretty_axises = {
    "L_div_Ledd_effective": r"$L/L_{edd}$ effective",
    "log_L_div_Ledd": r"$\log(L/L_{edd})$",
    "log_opacity": r"$\log(\kappa)$",
    "extra_opacity_factor": "extra opacity factor",
    "logT": r"$\log(T/\mathrm{K})$",
    "temperature": r"$T/\mathrm{K}$",
    "entropy": r"$S$",
    "mass": r"$M/M_{\odot}$",
    "logR": r"$\log(R/R_{\odot})$",
    "logRho": r"$\log(\rho)$",
    "logP": r"$\log(P)$",
    "star_age": "Star Age (yr)",
    "star_mass": r"$M/M_{\odot}$",
    "logL": r"$\log(L/L_{\odot})$",
    "R": r"$R/R_{\odot}$",
}


def pretty_axis_name(axis: str) -> str:
    return pretty_axises.get(axis, axis)


def opacity_factor(prof):
    """The opacity factor the run applied, per zone, or None if it logs none.

    The first POR scheme multiplies the opacity through MESA's
    ``other_opacity_factor`` hook, which MESA logs as ``extra_opacity_factor``.
    POR_instant and POR_relax act inside the convection call instead and log
    their factor as ``por_f`` (at the zone's outer face); in those runs
    ``extra_opacity_factor`` is 1 everywhere, so ``por_f`` is used when the
    profile has it."""
    for column in ("por_f", "extra_opacity_factor"):
        if hasattr(prof, column):
            return getattr(prof, column)
    return None


def profile_column(prof, axis: str):
    """Column ``axis`` of a profile, or None if the profile lacks it.
    ``extra_opacity_factor`` means the factor the run applied, whichever
    column holds it (see opacity_factor)."""
    if axis == "extra_opacity_factor":
        return opacity_factor(prof)
    return getattr(prof, axis) if hasattr(prof, axis) else None


UNIT_REMAP = {
    "g/cm³": r"\mathrm{g\,cm^{-3}}",
    "g/cm^3": r"\mathrm{g\,cm^{-3}}",
    r"g/cm$^3$": r"\mathrm{g\,cm^{-3}}",
    "K": r"\mathrm{K}",
    "yr": r"\mathrm{yr}",
    "1/yr": r"\mathrm{yr}^{-1}",
}


def format_axis_label(axis: str, units: str = "") -> str:
    """Axis label with standard typography.

    Units go inside the argument as a bracketed quantity for logarithmic
    quantities (e.g. log(ρ [g cm⁻³])), or in parentheses after the name
    otherwise; unit symbols are always upright roman.
    """
    name = pretty_axis_name(axis)
    if not units or "\\mathrm" in name:
        return name
    u = UNIT_REMAP.get(units, units)
    if name.startswith("$\\log(") and name.endswith(")$"):
        return "$\\log(" + name[6:-2] + "\\,[" + u + "])$"
    return f"{name} ({u})"


def _numbered_profiles(logs_path: str) -> dict[int, str]:
    """{profile number: path} for profile<N>.h5 / profile<N>.data in a LOGS
    directory (the HDF5 file wins when both exist)."""
    import os as _os
    import re as _re
    found: dict[int, str] = {}
    try:
        entries = _os.listdir(logs_path)
    except OSError:
        return found
    for entry in entries:
        m = _re.fullmatch(r"profile(\d+)\.(h5|data)", entry)
        if m is None:
            continue
        num = int(m.group(1))
        if m.group(2) == "h5" or num not in found:
            found[num] = _os.path.join(logs_path, entry)
    return found


def _final_profile(logs_path: str):
    """The termination-time profile (``write_profile_when_terminate``), if any.

    MESA writes it relative to the run folder (``profile_final.data``, or
    ``profile_final.h5`` with the HDF5 logs); LOGS itself is checked too.
    """
    import os as _os
    for folder in (logs_path, _os.path.dirname(_os.path.normpath(logs_path))):
        for name in ("profile_final.h5", "profile_final.data"):
            path = _os.path.join(folder, name)
            if _os.path.isfile(path):
                return path
    return None


def get_last_profile_num(logs_path: str) -> int:
    """Return the last profile number in a LOGS directory."""
    import mesa_h5 as _mr
    try:
        return _mr.MesaLogDir(logs_path).profile_numbers[-1]
    except Exception:
        numbers = sorted(_numbered_profiles(logs_path))
        if not numbers:
            raise FileNotFoundError(f"No profiles found in {logs_path}")
        return numbers[-1]


def get_last_profile_path(logs_path: str) -> str:
    """Path of the best 'last' profile.

    Prefers the termination-time profile (``profile_final``, written when
    ``write_profile_when_terminate`` is on); otherwise falls back to the
    highest-numbered regular profile in the LOGS directory.
    """
    final = _final_profile(logs_path)
    if final is not None:
        return final
    num = get_last_profile_num(logs_path)
    return _numbered_profiles(logs_path).get(num, f"{logs_path}/profile{num}.h5")


def list_profiles(logs_path: str) -> list[str]:
    """All saved profile paths (.h5, or .data for ASCII runs), ascending by
    profile number.

    The termination-time profile (``profile_final``) is appended last when
    present, so full-profile streams also see the terminal state.
    """
    profiles = _numbered_profiles(logs_path)
    prof_files = [profiles[n] for n in sorted(profiles)]
    final = _final_profile(logs_path)
    if final is not None:
        prof_files.append(final)
    return prof_files


_SUFFIXES = (
    "_reduction_post_default", "_reduction_post", "_reduction_suite",
    "_reduction_default", "_reduction", "_post", "_suite", "_default",
)


def age_unit(age_years):
    """Pick a readable unit for an age given in years -> (scale, unit).

    Boundaries sit slightly below the nominal 10^3/10^6/10^9 so a value like
    999 999 yr renders as 1 Myr instead of an awkward 1000 kyr.
    """
    a = abs(age_years)
    if a >= 0.9995e9:
        return 1e9, "Gyr"
    if a >= 0.9995e6:
        return 1e6, "Myr"
    if a >= 0.9995e3:
        return 1e3, "kyr"
    return 1.0, "yr"


def _fmt_no_e(value):
    """Render a number without ever using e-notation, max 2 decimals."""
    text = f"{value:.2f}".rstrip("0").rstrip(".")
    return text or "0"


def format_star_age(age_years, scale=None, unit=None):
    """Format an age (years) as a short number + unit, e.g. '2.34 Myr'.

    The unit adapts to the magnitude of each value (yr/kyr/Myr/Gyr), so a
    tick of 0.0001 Myr renders as '100 yr' rather than '0.0001 Myr'.
    """
    if scale is None:
        scale, unit = age_unit(abs(age_years))
    return f"{_fmt_no_e(age_years / scale)} {unit}"


def star_age_formatter(_max_age=None):
    """Matplotlib formatter: years with a per-tick adaptive unit, never e-notation."""
    return mpl.ticker.FuncFormatter(
        lambda v, pos=None: "0" if v == 0 else format_star_age(v)
    )


def _model_key(name: str) -> str:
    """Folder-name prefix identifying the model variant (e.g. "ours")."""
    key = name
    for suffix in _SUFFIXES:
        key = key.replace(suffix, "")
    return key


def get_line_kwargs(name: str, base_colors: dict, drop_winds: bool = False,
                    drop_post: bool = False, drop_suite: bool = False,
                    force_solid: bool = False) -> tuple[dict, bool, str]:
    plot_name = parse_name_for_plots(name)
    is_winds = "_reduction" in name
    base_name = _model_key(name)

    if drop_winds:
        plot_name = plot_name.replace(" Winds", "").replace(" winds", "")
    if drop_post:
        plot_name = plot_name.replace(" Post", "").replace(" post", "")
    if drop_suite:
        plot_name = plot_name.replace(" Suite", "").replace(" suite", "")

    kwargs = {"label": plot_name, "linewidth": 1.0}
    color = plotstyle.MODEL_COLORS.get(base_name)
    if color is None:
        color = base_colors.get(base_name)
    if color is not None:
        kwargs["color"] = color
    if force_solid:
        kwargs["linestyle"] = "-"
    elif is_winds:
        kwargs["linestyle"] = "--"
    else:
        kwargs["linestyle"] = "-"

    return kwargs, is_winds, base_name
