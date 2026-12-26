import argparse
import json
import os
import time
from typing import NamedTuple

_T_START = time.perf_counter()  # for the run-time table printed at the end

import matplotlib

# Use a headless backend before any plotting module imports pyplot.  On macOS
# the default ``macosx`` backend starts AppKit/XPC listeners, which emit
# "NSXPCSharedListener ... Connection interrupted" warnings.  This must happen
# before the imports below, since they import ``matplotlib.pyplot``.
matplotlib.use("Agg")

import evolution_graph
import utils
import generic_last_log_plot
import HEAT_MAP
import hr_diagram_script
import hr_mass_comparison
import kippenhahn_plot
import logT_logRho_plot
import material_composition_plot
import por_prescription_plot
import radius_time_plot
from stream import stream_profiles


# ----------------------------------------------------------------------
# CLI: the same filter interface as run.sh.
# ----------------------------------------------------------------------
def _parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "MESA plot pipeline.  Discovers run folders under "
            "runs/<research>/<mass>m/<model>/<PMS|ZAMS>/ (like run.sh) and "
            "renders graphs for the selected ones."
        ),
    )
    parser.add_argument(
        "research", nargs="*",
        help="research areas under runs/ to include (exact match on the "
             "top-level folder, e.g. POR).  Default: all research areas.",
    )
    parser.add_argument(
        "-m", "--mass", default=None,
        help="mass filter: comma-separated values or ranges, e.g. "
             "'60', '10-100', '10-100,1.1'",
    )
    parser.add_argument(
        "-M", "--model", action="append", default=None,
        help="models to include (the level between mass and PMS/ZAMS), "
             "e.g. 'base', 'cold,memtest'; repeatable or comma-separated",
    )
    parser.add_argument(
        "-t", "--type", default=None,
        help="comma-separated run-folder names (the scheme), e.g. "
             "'POR,SAR_2'",
    )
    parser.add_argument(
        "-l", "--like", action="append", default=None,
        help="keep folders whose path contains STR; repeatable or "
             "comma-separated, OR semantics",
    )
    parser.add_argument(
        "-n", "--dry-run", action="store_true",
        help="only list the folders that would be plotted, then exit",
    )
    parser.add_argument(
        "--paths", nargs="*", default=None,
        help="only plot these exact run folders (absolute paths).  This "
             "filter is AND-ed with the others; typically used by "
             "run_pipeline.sh to plot the succeeded runs.",
    )
    return parser.parse_args()


_ARGS = _parse_args()

_RESEARCH_NAMES = list(_ARGS.research)

_MODEL_NAMES: list[str] = []
if _ARGS.model:
    for _m in _ARGS.model:
        _MODEL_NAMES += [x.strip() for x in _m.split(",") if x.strip()]

_TYPE_NAMES: list[str] = []
if _ARGS.type:
    _TYPE_NAMES += [t.strip() for t in _ARGS.type.split(",") if t.strip()]

_LIKE_PATTERNS: list[str] = []
if _ARGS.like:
    for _p in _ARGS.like:
        _LIKE_PATTERNS += [x.strip() for x in _p.split(",") if x.strip()]

_PATH_SET: set[str] | None = None
if _ARGS.paths:
    _PATH_SET = {os.path.abspath(p) for p in _ARGS.paths if p}


def _num(value: str) -> float | int:
    """Parse a mass string ('10', '1.1') into a number."""
    try:
        return int(value)
    except ValueError:
        return float(value)


def _mass_in_spec(mass: str, spec: str | None) -> bool:
    """True if ``mass`` matches the comma-separated value/range spec."""
    if not spec:
        return True
    m = _num(mass)
    for tok in spec.split(","):
        tok = tok.strip()
        if not tok:
            continue
        if "-" in tok:
            lo, hi = tok.split("-", 1)
            if m >= _num(lo) and m <= _num(hi):
                return True
        elif m == _num(tok):
            return True
    return False


class Run(NamedTuple):
    research: str
    mass: float | int
    model: str
    phase: str
    name: str
    path: str


def _subdirs(path: str) -> list[str]:
    return sorted(d for d in os.listdir(path)
                  if os.path.isdir(os.path.join(path, d)))


def discover_runs() -> list[Run]:
    """Every run folder on disk, mirroring run.sh's discovery of
    runs/<research>/<mass>m/<model>/<PMS|ZAMS>/<folder>.  Research areas are
    filtered by the positional arguments."""
    found: list[Run] = []
    runs_parent = utils.RUNS_PARENT
    if not os.path.isdir(runs_parent):
        return found
    for research in _subdirs(runs_parent):
        if _RESEARCH_NAMES and research not in _RESEARCH_NAMES:
            continue
        research_path = os.path.join(runs_parent, research)
        for mass_dir in _subdirs(research_path):
            mass_path = os.path.join(research_path, mass_dir)
            mass = mass_dir[:-1] if mass_dir.endswith("m") else mass_dir
            for model in _subdirs(mass_path):
                for phase in ("PMS", "ZAMS"):
                    phase_path = os.path.join(mass_path, model, phase)
                    if not os.path.isdir(phase_path):
                        continue
                    for name in _subdirs(phase_path):
                        found.append(Run(research, _num(mass), model, phase,
                                         name, os.path.join(phase_path, name)))
    return found


# Select runs with the same filter semantics as run.sh: mass spec, models
# (--model), exact folder names (--type), and path substrings (--like).
# Filters combine with AND; values within a filter combine with OR.
SELECTED: list[Run] = []
for _run in discover_runs():
    if not _mass_in_spec(str(_run.mass), _ARGS.mass):
        continue
    if _MODEL_NAMES and _run.model not in _MODEL_NAMES:
        continue
    if _TYPE_NAMES and _run.name not in _TYPE_NAMES:
        continue
    if _LIKE_PATTERNS and not any(p in _run.path for p in _LIKE_PATTERNS):
        continue
    if _PATH_SET is not None and os.path.abspath(_run.path) not in _PATH_SET:
        continue
    SELECTED.append(_run)

if not SELECTED:
    print("main.py: no run folders matched the given filters.")
    raise SystemExit(1)

if _ARGS.dry_run:
    for _run in SELECTED:
        print(f"{_run.path}  ({_run.model}, {_run.phase})")
    print(f"\n{len(SELECTED)} folders would be plotted.")
    raise SystemExit(0)

# Skip cross-mass global figures when name-level filters narrow the selection;
# they are meaningful across an intact grid / a mass subset only.  They show
# the base-model POR runs, so a model or research filter that leaves those
# out skips them too.
_NAME_FILTERED = bool(
    _TYPE_NAMES or _LIKE_PATTERNS
    or (_MODEL_NAMES and utils.BASE_MODEL not in _MODEL_NAMES)
    or (_RESEARCH_NAMES and utils.RESEARCH not in _RESEARCH_NAMES)
)
_MASSES_ARG = sorted({r.mass for r in SELECTED}) if _ARGS.mass else None

# Group the selection by (research, mass, model, phase): each group's runs
# are compared with each other.
_grouped: dict[tuple[str, float | int, str, str], list[Run]] = {}
for _run in SELECTED:
    _grouped.setdefault(
        (_run.research, _run.mass, _run.model, _run.phase), []
    ).append(_run)

# ----------------------------------------------------------------------
# Figure 1: the POR opacity-reduction prescription (data-independent; the
# same figure is reproduced in every run of the pipeline).
# ----------------------------------------------------------------------
_t_cross = time.perf_counter()
print("Figure 1: POR opacity-reduction prescription")
try:
    por_prescription_plot.make_figure()
except Exception as e:
    print(f"    por_prescription_plot failed: {e}")

# ----------------------------------------------------------------------
# Cross-mass HR comparison for the "POR" models (30-100 M☉): one figure
# for the PMS runs and one for the ZAMS runs.
# ----------------------------------------------------------------------
print("Cross-mass HR comparison for the our models (30-100 M\u2609)")
if _NAME_FILTERED:
    print("    (skipping cross-mass comparisons when name filters are used)")
else:
    try:
        hr_mass_comparison.plot_all(masses=_MASSES_ARG)
    except Exception as e:
        print(f"    hr_mass_comparison failed: {e}")

# ----------------------------------------------------------------------
# Cross-mass radius-versus-time comparison for the "POR" models
# (30-100 M☉): one figure for the PMS runs and one for the ZAMS runs.
# ----------------------------------------------------------------------
print("Cross-mass radius-time comparison for the our models (30-100 M\u2609)")
if not _NAME_FILTERED:
    try:
        radius_time_plot.plot_all(masses=_MASSES_ARG)
    except Exception as e:
        print(f"    radius_time_plot failed: {e}")
_CROSS_SECONDS = time.perf_counter() - _t_cross


def _group_order(key):
    research, mass, model, phase = key
    # base first within a mass, then the other models alphabetically.
    return (research, mass, model != utils.BASE_MODEL, model, phase)


def plot_group(mass, phase, rows: list[Run], timing: dict) -> None:
    """Comparison plots for one (research, mass, model, phase) group, then
    the individual plots of each of its runs.  Runs inside utils.run_group,
    so the plot modules' run lookups land in this group's folders.

    ``timing`` is filled as the work goes (seconds per stage and the number
    of profiles read), so the table at the end also covers a group that
    stopped half way."""
    names = [r.name for r in rows]
    t_stage = time.perf_counter()
    print(json.dumps(names, ensure_ascii=False))

    # ------------------------------------------------------------------
    # Comparison plots — one last-profile read per name, shared across
    # all generic_last_log_plot / hr_diagram / evolution_graph calls
    # ------------------------------------------------------------------
    phase_names = names
    print(f"  comparison plots for phase={phase}: {phase_names}")

    # Load last profiles once; reuse across all 13 plot() calls below
    preloaded = generic_last_log_plot.load_last_profiles(mass, phase_names)

    try:
        generic_last_log_plot.plot(
            mass, phase_names,
            x_axis="R", x_units="", phase=phase,
            y_axis="logRho", y_units="g/cm³",
            _preloaded=preloaded,
        )
        generic_last_log_plot.plot_generic_last_log_plot(
            mass, phase_names, phase=phase, _preloaded=preloaded
        )
        logT_logRho_plot.plot(
            mass, phase_names, phase=phase, _preloaded=preloaded
        )
    except Exception as e:
        print(f"    generic_last_log_plot failed: {e}")

    try:
        generic_last_log_plot.plot_generic_last_log_plot(
            mass, phase_names,
            x_axis="logR", x_units="", phase=phase,
            _preloaded=preloaded,
        )
    except Exception as e:
        print(f"    generic_last_log_plot(logR) failed: {e}")

    try:
        hr_diagram_script.plot_hr_diagram(mass, phase_names, phase=phase)
    except Exception as e:
        print(f"    hr_diagram_script failed: {e}")

    try:
        evolution_graph.plot(mass, phase_names, y_axis="mass", phase=phase)
    except Exception as e:
        print(f"    evolution_graph failed: {e}")

    try:
        evolution_graph.plot_percentages(mass, phase_names, phase=phase)
    except Exception as e:
        print(f"    evolution_graph percentages failed: {e}")

    try:
        evolution_graph.plot_taus(mass, phase_names, phase=phase)
    except Exception as e:
        print(f"    evolution_graph taus failed: {e}")
    timing["compare"] = time.perf_counter() - t_stage

    # ------------------------------------------------------------------
    # Individual per-folder plots
    # One streaming pass per name feeds the HeatMap, CompositionEvolution and
    # Kippenhahn collectors — profiles are read exactly once.
    # ------------------------------------------------------------------
    for run in rows:
        name, run_path = run.name, run.path
        print(f"  individual plots for {name} (phase={phase})...")

        logs_path = f"{run_path}/LOGS"
        phase_suffix = f"_{phase}" if phase else ""

        # Determine which heatmap value_axes are needed
        if utils.uses_porosity(name):
            hm_value_axes = [
                "extra_opacity_factor",
                "opacity_reduction",
                "logT",
                "L_div_Ledd_effective",
            ]
            hm_normalize_map = {
                "extra_opacity_factor": True,
                "opacity_reduction": False,
                "logT": False,
                "L_div_Ledd_effective": False,
            }
        else:
            hm_value_axes = ["L_div_Ledd_effective"]
            hm_normalize_map = {"L_div_Ledd_effective": False}

        # Set up streaming collectors
        hm_collector = HEAT_MAP.HeatMapCollector(value_axes=hm_value_axes)
        evo_collector = material_composition_plot.CompositionEvolutionCollector()
        kipp_collector = kippenhahn_plot.KippenhahnCollector()

        # Single pass through all profiles — all collectors consume each profile
        print(f"    streaming {logs_path}...")
        t_stage = time.perf_counter()
        timing["profiles"] += stream_profiles(
            logs_path, [hm_collector, evo_collector, kipp_collector]
        )
        t_read = time.perf_counter()
        timing["read"] += t_read - t_stage

        # Load last profile once for snapshot plots
        last_prof = material_composition_plot.load_last_profile(mass, name)
        if last_prof is not None:
            material_composition_plot.plot_snapshots(last_prof, mass, name, phase=phase)

        # Render composition evolution from collected scalars
        try:
            evo_collector.render(mass, name, phase=phase)
        except Exception as e:
            print(f"    composition evolution({name}) failed: {e}")

        # Render heatmaps from collected arrays
        try:
            hm_collector.render_all(
                mass, name,
                normalize_map=hm_normalize_map,
                phase=phase,
            )
        except Exception as e:
            print(f"    HEAT_MAP({name}) failed: {e}")

        # Render Kippenhahn diagrams from the same streaming pass
        try:
            kipp_collector.render(mass, name, phase=phase)
        except Exception as e:
            print(f"    KIPPENHAHN({name}) failed: {e}")
        timing["draw"] += time.perf_counter() - t_read


def _fmt_seconds(seconds: float) -> str:
    if seconds < 59.95:
        return f"{seconds:.1f} s"
    minutes, sec = divmod(int(round(seconds)), 60)
    if minutes < 60:
        return f"{minutes}m {sec:02d}s"
    hours, minutes = divmod(minutes, 60)
    return f"{hours}h {minutes:02d}m"


def _print_run_times(timings: list[dict]) -> None:
    """Small table of where the time went: one line per group, then the
    cross-mass figures and the whole run.

    compare = the group's comparison plots, read = streaming the profiles of
    its runs, draw = the per-run plots made from them."""
    stages = ("compare", "read", "draw")
    width = max([len(t["label"]) for t in timings] + [len("cross-mass figures")])
    header = (f"{'group':<{width}}  {'runs':>4}  {'profiles':>8}"
              + "".join(f"  {c:>9}" for c in stages + ("total",)))
    rule = "-" * len(header)
    print("Run times")
    print(rule)
    print(header)
    print(rule)
    for t in timings:
        cells = "".join(f"  {_fmt_seconds(t[c]):>9}" for c in stages + ("total",))
        print(f"{t['label']:<{width}}  {t['runs']:>4}  {t['profiles']:>8}{cells}")
    blank = "".join(f"  {'':>9}" for _ in stages)
    print(f"{'cross-mass figures':<{width}}  {'':>4}  {'':>8}{blank}"
          f"  {_fmt_seconds(_CROSS_SECONDS):>9}")
    print(rule)
    sums = "".join(
        f"  {_fmt_seconds(sum(t[c] for t in timings)):>9}" for c in stages
    )
    # The total is the whole process, so it also holds start-up and imports.
    print(f"{'total':<{width}}  {sum(t['runs'] for t in timings):>4}"
          f"  {sum(t['profiles'] for t in timings):>8}{sums}"
          f"  {_fmt_seconds(time.perf_counter() - _T_START):>9}")


_TIMINGS: list[dict] = []
try:
    for (_research, _mass, _model, _phase), _rows in sorted(
        _grouped.items(), key=lambda kv: _group_order(kv[0])
    ):
        print("\n")
        print(f"start graphs for {_research} {_mass}M\u2609 {_model} ({_phase}) folders")
        _timing = {
            "label": f"{_research} {_mass}m {_model} {_phase}",
            "runs": len(_rows), "profiles": 0,
            "compare": 0.0, "read": 0.0, "draw": 0.0, "total": 0.0,
        }
        _TIMINGS.append(_timing)
        _t_group = time.perf_counter()
        try:
            with utils.run_group(_research, _model, _phase):
                plot_group(_mass, _phase, _rows, _timing)
        finally:
            _timing["total"] = time.perf_counter() - _t_group
        print("\n")
finally:
    # Printed even when a group stopped with an error, so a long run that
    # failed near the end still shows where its time went.
    _print_run_times(_TIMINGS)
