"""Kippenhahn diagrams for the MESA runs in this repository.

The plot is built from the saved profiles (``LOGS/profile*.data``).  It shows
the enclosed mass on the vertical axis and the star time to live on the
horizontal axis.

Encoded regions
---------------
* Nuclear burning, split by the dominant fuel/reaction group
  (H, He, C, Ne, O, Si) using the per-zone energy-generation columns
  (``pp``, ``cno``, ``tri_alpha``, ...).
* Mixing regions from ``mix_type`` (convection, overshoot, semiconvection,
  thermohaline, rotation, ...).
* Temperature inversions (``gradT < 0``).
* Density inversions (density inversion) in the outer envelope, where
  ``logRho`` increases outwards before decreasing again.
* Porosity reduction regions (opacity factor below 1, ``utils.opacity_factor``), when the run
  logs one.
* Zones where density inversion and porosity reduction coincide keep both fills; their
  shared border is drawn as a dark solid line with an amber dashed overlay so
  both colours stay visible in thin overlap layers.

The heavy use of hatched, unfilled overlays means the burning colours stay
readable even where several regions overlap.
"""

import os

import matplotlib
import matplotlib as mpl

matplotlib.use("Agg")  # headless backend: avoids macOS AppKit/XPC listeners

import matplotlib.pyplot as plt
import numpy as np
import matplotlib.patheffects as pe
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
from matplotlib.path import Path

try:
    from numba import njit
except ImportError:  # the diagrams still come out the same, only slower
    print("kippenhahn_plot: numba not installed, region searches will be slow")

    def njit(*_args, **_kwargs):
        return lambda fn: fn

import utils
import plotstyle

plotstyle.apply()

# Keep the hatched overlays light so they do not hide the burning colours.
plt.rcParams["hatch.linewidth"] = 0.7

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

# MESA mixing_type values (see const_def.f90).
MIX_INFO = {
    -1: ("Crystallised", "#9E9E9E", ".."),
    1: ("Convective", "#D62728", "///"),
    2: ("Overshoot", "#FF7F0E", "\\\\\\"),
    3: ("Semiconvection", "#17BECF", "xx"),
    4: ("Thermohaline", "#E377C2", "oo"),
    5: ("Rotation", "#1F77B4", "++"),
    6: ("Rayleigh-Taylor", "#7F7F7F", "**"),
    7: ("Minimum", "#BCBD22", ".."),
    8: ("Anonymous", "#000000", "--"),
    9: ("Leftover convective", "#9467BD", "//"),
    10: ("Phase separation", "#8C564B", "OO"),
}

# Reaction columns are grouped into the standard burning stages.  Columns not
# present in a given profile are simply skipped.
BURN_GROUPS = [
    ("H", ["pp", "cno"], "#4C72B0"),
    ("He", ["tri_alpha", "n_alpha", "c_alpha"], "#DD8452"),
    ("C", ["c12_c12", "c12_o16"], "#55A868"),
    ("Ne", ["ne_alpha", "o_alpha", "na_alpha", "photo", "pnhe4"], "#8172B3"),
    ("O", ["o16_o16"], "#C44E52"),
    (
        "Si",
        [
            "mg_alpha",
            "si_alpha",
            "s_alpha",
            "ar_alpha",
            "ca_alpha",
            "ti_alpha",
            "cr_alpha",
            "fe_co_ni",
            "ni56_co56",
            "co56_fe56",
            "other",
        ],
        "#937860",
    ),
]

# Minimum nuclear energy generation (erg g^-1 s^-1) for a zone to be shown as
# a burning region.  This is deliberately absolute so weak C/O shells still
# appear; raise it if a run looks noisy.
BURN_THRESHOLD = 1e-4

# A zone is part of a porosity-reduction region when the opacity factor is
# below this value (shared with the heatmaps).
REDUCTION_LIMIT = utils.REDUCTION_LIMIT

# Porosity-reduction zones are shaded by how much of the opacity is removed
# (1 - f_kappa): one grey per band, darker for a stronger reduction.  Each
# entry is (upper edge of the band, fill colour, legend label).  Without the
# bands a 0.1 per cent reduction looks the same as a 50 per cent one.
REDUCTION_BANDS = [
    (0.01, (0.35, 0.35, 0.35, 0.10), "below 1 per cent"),
    (0.10, (0.35, 0.35, 0.35, 0.30), "1 to 10 per cent"),
    (1.00, (0.35, 0.35, 0.35, 0.55), "above 10 per cent"),
]

# Per-channel reaction inventory (Julia's 24-channel set): name, display
# label, and color.  Used for the translucent channel overlay on top of the
# dominant-group base.
CHANNELS = [
    ("pp", "pp", "#267AD1"),
    ("cno", "CNO", "#0DADE0"),
    ("tri_alpha", "3α", "#F58C1F"),
    ("c_alpha", "C+α", "#2EAD52"),
    ("n_alpha", "N+α", "#00998C"),
    ("o_alpha", "O+α", "#E03D38"),
    ("ne_alpha", "Ne+α", "#8C52C7"),
    ("na_alpha", "Na+α", "#D1479E"),
    ("mg_alpha", "Mg+α", "#9EA124"),
    ("si_alpha", "Si+α", "#9E632E"),
    ("s_alpha", "S+α", "#1F9EBF"),
    ("ar_alpha", "Ar+α", "#5759CC"),
    ("ca_alpha", "Ca+α", "#E67A9E"),
    ("ti_alpha", "Ti+α", "#D1A614"),
    ("cr_alpha", "Cr+α", "#6BB833"),
    ("fe_co_ni", "Fe/Co/Ni+α", "#BD2E54"),
    ("c12_c12", "C+C", "#1F8040"),
    ("c12_o16", "C+O", "#CC6B1A"),
    ("o16_o16", "O+O", "#AD2929"),
    ("pnhe4", "pn→4He", "#666666"),
    ("photo", "photo", "#8F338C"),
    ("ni56_co56", "Ni56→Co56", "#3366AD"),
    ("co56_fe56", "Co56→Fe56", "#7A47B8"),
    ("other", "other", "#333333"),
]
CHANNEL_COLS = [c[0] for c in CHANNELS]
CHANNEL_CMAP = ListedColormap([c[2] for c in CHANNELS])
# A channel is drawn where it carries at least this fraction of the cell's
# net nuclear heating (Julia-style local share threshold).
CHANNEL_MIN_SHARE = 0.10

# Evolution phases for the top-axis markers, mapped from the dominant channel
# in the stellar core.  Colors follow the burn-group palette.
PHASE_OF_CHANNEL = {
    "pp": "H", "cno": "H",
    "tri_alpha": "He", "c_alpha": "He", "n_alpha": "He",
    "c12_c12": "C", "c12_o16": "C",
    "ne_alpha": "Ne", "o_alpha": "Ne", "na_alpha": "Ne",
    "pnhe4": "Ne", "photo": "Ne",
    "o16_o16": "O",
    "mg_alpha": "Si", "si_alpha": "Si", "s_alpha": "Si",
    "ar_alpha": "Si", "ca_alpha": "Si", "ti_alpha": "Si",
    "cr_alpha": "Si", "fe_co_ni": "Si",
    "ni56_co56": "Si", "co56_fe56": "Si",
}
PHASE_ORDER = ["H", "He", "C", "Ne", "O", "Si"]
PHASE_COLORS = {g[0]: g[2] for g in BURN_GROUPS}


def _phase_starts(chan_grid, x, y, core_mass=2.0):
    """Return [(phase, start_x, color)] for each phase, marking the onset of
    each stage as the dominant core phase.

    Detection is sequential: scanning earliest→latest, each column's core
    phase is the most frequent phase among the central cells; a phase start is
    recorded only when the dominant phase advances to a later stage (brief
    shell appearances that never take over the core are ignored).
    """
    phase_cols = {}
    for ci, (name, _label, _color) in enumerate(CHANNELS, start=1):
        ph = PHASE_OF_CHANNEL.get(name)
        if ph is not None:
            phase_cols.setdefault(ph, []).append(ci)
    phase_index = {p: i for i, p in enumerate(PHASE_ORDER)}
    central = y <= core_mass

    starts = {}
    last_index = -1
    for j in range(len(x) - 1, -1, -1):  # earliest -> latest
        counts = {}
        for v in chan_grid[central, j]:
            if int(v) <= 0:
                continue
            ph = PHASE_OF_CHANNEL[CHANNELS[int(v) - 1][0]]
            if ph in phase_index:
                counts[ph] = counts.get(ph, 0) + 1
        if not counts:
            continue
        core_phase = max(counts, key=lambda p: (counts[p], phase_index[p]))
        idx = phase_index[core_phase]
        if idx <= last_index:
            continue
        last_index = idx
        if core_phase not in starts:
            starts[core_phase] = float(x[j])

    return [(p, starts[p], PHASE_COLORS[p]) for p in PHASE_ORDER
            if p in starts]

# Channels whose regions are too small/cramped for an internal label.
LABEL_SUPPRESS = {"si_alpha", "o16_o16", "fe_co_ni", "ne_alpha"}

# Density-inversion ("density_inversion") detection.  A zone is marked when logRho
# increases outwards over a contiguous run by at least this many dex and the
# run lies in the outer part of the star.  The small numeric threshold rejects
# profile-to-profile noise while keeping genuine envelope inversions.
DENSITY_INVERSION_MIN_DELTA = 0.05
DENSITY_INVERSION_OUTER_Q = 0.5

# The red star-boundary line is lifted slightly above the true surface and
# drawn in the background (lowest zorder).  Density inversion and porosity-reduction
# outlines also run along the outer envelope, so this keeps the thick red
# dashes from hiding them.  The lift is a fraction of the plotted mass range.
SURFACE_OFFSET_FRAC = 0.0025

# Number of mass points in the interpolated Kippenhahn grid.
DEFAULT_N_Y = 600


# ---------------------------------------------------------------------------
# Data collection
# ---------------------------------------------------------------------------


def _arr(prof, name):
    """Return a float array with NaN/inf replaced by 0, or None if missing."""
    if not hasattr(prof, name):
        return None
    a = np.asarray(getattr(prof, name), dtype=float)
    return np.nan_to_num(a, nan=0.0, posinf=0.0, neginf=0.0)


def _texture_marker(xs, ys):
    """Open path used as a legend marker (same shape as the plot texture)."""
    return Path(np.column_stack([xs, ys]))


# Legend markers that repeat the textures drawn inside the zones, so the
# legend explains the spirals and the wavy lines as well as the borders.
_t = np.linspace(0.0, 3.0 * np.pi, 56)
_r = np.linspace(0.15, 1.0, 56)
SPIRAL_MARKER = _texture_marker(_r * np.cos(_t), _r * np.sin(_t))
_t = np.linspace(-0.5, 0.5, 25)
SNAKE_MARKER = _texture_marker(0.28 * np.sin(6.0 * np.pi * _t), 2.0 * _t)
del _t, _r


def _texture_handle(label, color, linestyle, marker, *, linewidth=0.8,
                    markersize=6.0, marker_color=None):
    """Legend entry: the zone's border line with its texture symbol on it."""
    return plt.Line2D(
        [], [], color=color, linewidth=linewidth, linestyle=linestyle,
        marker=marker, markersize=markersize, markerfacecolor="none",
        markeredgecolor=marker_color or color, markeredgewidth=0.7,
        label=label,
    )


class KippenhahnCollector:
    """Collect the quantities needed for a Kippenhahn diagram.

    It is designed to be passed to ``stream.stream_profiles`` together with
    the other collectors, so the profiles are only read once per run.
    """

    def __init__(self, burn_threshold: float = BURN_THRESHOLD):
        self.burn_threshold = burn_threshold
        self.model_numbers: list[float] = []
        self.star_ages: list[float] = []
        self.mass_all: list[np.ndarray] = []
        self.mix_all: list[np.ndarray] = []
        self.burn_all: list[np.ndarray] = []
        self.inv_all: list[np.ndarray] = []
        # Strongest eligible reaction channel per zone (1-based index into
        # CHANNELS, 0 = none).  Reduced here, per profile, so the 24 channel
        # columns themselves need not stay in memory.
        self.chan_all: list[np.ndarray] = []
        # ``None`` means this run logs no opacity factor (utils.opacity_factor).
        # Otherwise each entry is the reduction fraction ``1 - f_kappa`` per
        # zone, with 0 where there is no reduction.
        self.red_all: list[np.ndarray | None] = []
        # ``None`` means this run has no logRho column.  Otherwise each entry
        # is a boolean mask of zones inside a significant density inversion.
        self.dens_inv_all: list[np.ndarray | None] = []

    # ------------------------------------------------------------------
    def consume(self, prof) -> None:
        if not hasattr(prof, "mass"):
            return

        mass = np.asarray(getattr(prof, "mass"), dtype=float)
        if mass.size < 2 or not np.all(np.isfinite(mass)):
            return
        if not np.all(np.diff(mass) >= 0):
            order = np.argsort(mass)
            mass = mass[order]
        else:
            order = None

        nz = mass.size

        # --- mixing ---------------------------------------------------
        if hasattr(prof, "mix_type"):
            mix = np.asarray(getattr(prof, "mix_type"), dtype=int)
            if order is not None:
                mix = mix[order]
        else:
            mix = np.zeros(nz, dtype=int)

        # --- nuclear burning -----------------------------------------
        eps = _arr(prof, "eps_nuc")
        if eps is None:
            eps = np.zeros(nz)
        elif order is not None:
            eps = eps[order]

        rates = []
        for _label, cols, _colour in BURN_GROUPS:
            rate = np.zeros(nz)
            for col in cols:
                a = _arr(prof, col)
                if a is not None:
                    if order is not None:
                        a = a[order]
                    rate += np.clip(a, 0.0, None)
            rates.append(rate)
        rates = np.stack(rates)
        dominant = np.argmax(rates, axis=0)
        burn = np.where(
            (eps > self.burn_threshold) & (np.max(rates, axis=0) > 0.0),
            dominant + 1,  # 1-based; 0 means "no burning"
            0,
        ).astype(np.int8)

        # --- per-channel rates (Julia's 24-channel inventory) --------
        chans = np.zeros((nz, len(CHANNEL_COLS)))
        for ci, col in enumerate(CHANNEL_COLS):
            a = _arr(prof, col)
            if a is not None:
                if order is not None:
                    a = a[order]
                chans[:, ci] = np.clip(a, 0.0, None)
        # Strongest eligible channel per zone (Julia-style local share
        # threshold), 0 = none.
        elig = chans >= CHANNEL_MIN_SHARE * np.maximum(eps, 1e-300)[:, None]
        elig &= chans > 0.0
        chan_mask = elig.any(axis=1) & (eps > self.burn_threshold)
        chan_idx = np.argmax(np.where(elig, chans, 0.0), axis=1) + 1
        chan_idx[~chan_mask] = 0

        # --- inversion ------------------------------------------------
        grad_t = _arr(prof, "gradT")
        if grad_t is None:
            inversion = np.zeros(nz, dtype=bool)
        else:
            if order is not None:
                grad_t = grad_t[order]
            inversion = grad_t < 0.0

        # --- density inversion ("density_inversion") --------------------------
        logrho = getattr(prof, "logRho", None)
        if logrho is None:
            density_inversion = None
        else:
            logrho = np.asarray(logrho, dtype=float)
            if order is not None:
                logrho = logrho[order]
            density_inversion = _density_inversion_mask(mass, logrho)

        # --- porosity reduction --------------------------------------
        factor = utils.opacity_factor(prof)
        if factor is None:
            reduction = None
        else:
            factor = np.nan_to_num(
                np.asarray(factor, dtype=float), nan=0.0, posinf=0.0, neginf=0.0
            )
            if order is not None:
                factor = factor[order]
            # Missing values were turned into 0; a real opacity factor is
            # always positive, so this avoids flagging NaNs as reduction.
            reduction = np.where(
                (factor > 0.0) & (factor < REDUCTION_LIMIT),
                1.0 - factor,
                0.0,
            ).astype(float)

        self.model_numbers.append(float(getattr(prof, "model_number")))
        self.star_ages.append(float(getattr(prof, "star_age")))
        self.mass_all.append(mass)
        self.mix_all.append(mix)
        self.burn_all.append(burn)
        self.inv_all.append(inversion)
        self.chan_all.append(chan_idx.astype(np.int8))
        self.red_all.append(reduction)
        self.dens_inv_all.append(density_inversion)

    # ------------------------------------------------------------------
    def render(self, mass: int, name: str, phase: str = "", n_y: int = DEFAULT_N_Y) -> None:
        if not self.model_numbers:
            print(f"    KIPPENHAHN: no profiles collected for {mass}m-{name}")
            return

        # One folder per model, as for the composition plots.
        out_dir = os.path.join(
            utils.plots_base_dir(mass, phase),
            "kippenhahn", utils._canonical(name),
        )
        os.makedirs(out_dir, exist_ok=True)

        # Sort by model number (the natural time ordering in the profiles).
        order = np.argsort(self.model_numbers)
        mn = np.asarray(self.model_numbers, dtype=float)[order]
        age = np.asarray(self.star_ages, dtype=float)[order]
        mass_all = [self.mass_all[i] for i in order]
        mix_all = [self.mix_all[i] for i in order]
        burn_all = [self.burn_all[i] for i in order]
        inv_all = [self.inv_all[i] for i in order]
        red_all = [self.red_all[i] for i in order]
        dens_inv_all = [self.dens_inv_all[i] for i in order]

        # Common enclosed-mass grid.  Regions above a profile's surface are
        # masked out, which naturally shows the shrinking surface if the run
        # loses mass.
        ymax = max(float(np.max(m)) for m in mass_all)
        if not np.isfinite(ymax) or ymax <= 0:
            print(f"    KIPPENHAHN: invalid maximum mass for {mass}m-{name}")
            return
        y = np.linspace(0.0, ymax, n_y)

        surface = np.empty(len(mn))

        def build_grids(y_grid):
            burn = np.full((len(y_grid), len(mn)), np.nan)
            mix = np.full((len(y_grid), len(mn)), np.nan)
            inv = np.zeros((len(y_grid), len(mn)), dtype=bool)
            dens_inv = np.zeros((len(y_grid), len(mn)), dtype=bool)
            red = np.zeros((len(y_grid), len(mn)), dtype=float)
            # Thin regions (e.g. the near-surface layers of the 40 m and 100 m
            # runs) can be many orders of magnitude thinner than one grid cell.
            # Give them a minimum on-screen thickness so they remain visible
            # instead of falling between two grid points.
            dy = float(y_grid[1] - y_grid[0]) if len(y_grid) > 1 else 0.0
            min_thickness = 1.5 * dy
            for j, m in enumerate(mass_all):
                burn[:, j] = _map_to_grid(m, burn_all[j], y_grid)
                mix[:, j] = _map_to_grid(m, mix_all[j], y_grid)
                inv[:, j] = _map_to_grid(m, inv_all[j].astype(float), y_grid) > 0.5
                if dens_inv_all[j] is not None:
                    dens_inv[:, j] = _region_to_grid(
                        m, dens_inv_all[j], y_grid,
                        min_thickness=min_thickness,
                        surface=m[-1],
                    )
                if red_all[j] is not None:
                    red[:, j] = _reduction_to_grid(
                        m, red_all[j], y_grid,
                        min_thickness=min_thickness,
                        surface=m[-1],
                    )
                surface[j] = m[-1]
            return burn, mix, inv, dens_inv, red

        burn_grid, mix_grid, inv_grid, dens_inv_grid, red_grid = build_grids(y)

        # Per-channel overlay grid: strongest eligible channel per cell
        # (found per zone in consume()), 0 = none.
        chan_grid = np.zeros((len(y), len(mn)), dtype=int)
        for j, m in enumerate(mass_all):
            idx = self.chan_all[order[j]]
            chan_grid[:, j] = np.nan_to_num(
                _map_to_grid(m, idx.astype(float), y), nan=0.0
            ).astype(int)

        core_lines = _load_core_lines(mass, name, mn, ymax)

        self._render_plot(
            mass=mass,
            name=name,
            out_dir=out_dir,
            mn=mn,
            age=age,
            y=y,
            burn_grid=burn_grid,
            mix_grid=mix_grid,
            inv_grid=inv_grid,
            dens_inv_grid=dens_inv_grid,
            red_grid=red_grid,
            chan_grid=chan_grid,
            surface=surface,
            core_lines=core_lines,
            y_lim=(0.0, ymax),
        )

    # ------------------------------------------------------------------
    def _render_plot(
        self,
        *,
        mass,
        name,
        out_dir,
        mn,
        age,
        y,
        burn_grid,
        mix_grid,
        inv_grid,
        dens_inv_grid,
        red_grid,
        chan_grid,
        surface,
        core_lines,
        y_lim,
    ) -> None:
        # ---- time-to-live variant -----------------------------------
        age_order = np.argsort(age)
        age_sorted = age[age_order]
        mn_sorted = mn[age_order]
        t_end = float(age_sorted[-1])
        if len(mn) < 2 or t_end <= 0.0:
            return
        x_ttl = t_end - age_sorted
        # Log scale cannot show exactly zero; keep the final column visible.
        floor = max(t_end * 1e-6, 1e-30)
        x_ttl = np.maximum(x_ttl, floor)
        # Adaptive per-tick units for the time-to-live axis (yr / kyr /
        # Myr / Gyr), consistent with the rest of the suite.
        ttl_scale, ttl_unit = utils.age_unit(t_end)
        # Reverse to ascending order for contouring, then invert the axis so
        # time still runs left -> right.
        x_asc = x_ttl[::-1]
        reorder = age_order[::-1]
        core_ttl = (
            {k: (v[0], v[1], v[2][reorder]) for k, v in core_lines.items()}
            if core_lines
            else {}
        )

        self._render_one(
            x=x_asc,
            y=y,
            burn_grid=burn_grid[:, reorder],
            mix_grid=mix_grid[:, reorder],
            inv_grid=inv_grid[:, reorder],
            dens_inv_grid=dens_inv_grid[:, reorder],
            red_grid=red_grid[:, reorder],
            chan_grid=chan_grid[:, reorder],
            surface=surface[reorder],
            core_lines=core_ttl,
            x_label=utils.TIME_LEFT_LABEL,
            x_scale=ttl_scale,
            x_unit=ttl_unit,
            log_x=True,
            invert_x=True,
            y_lim=y_lim,
            out_path=f"{out_dir}/kippenhahn_vs_mass_xstar_age.png",
        )

    # ------------------------------------------------------------------
    def _render_one(
        self,
        *,
        x,
        y,
        burn_grid,
        mix_grid,
        inv_grid,
        dens_inv_grid,
        red_grid,
        chan_grid,
        surface,
        core_lines,
        x_label,
        x_scale=1.0,
        x_unit="yr",
        log_x,
        invert_x,
        y_lim,
        out_path,
    ) -> None:
        n_burn = len(BURN_GROUPS)
        burn_cmap = ListedColormap([g[2] for g in BURN_GROUPS])
        burn_cmap.set_bad((0.0, 0.0, 0.0, 0.0))
        burn_norm = BoundaryNorm(np.arange(0.5, n_burn + 1.5), n_burn)
        burn_plot = np.where(burn_grid >= 1.0, burn_grid, np.nan)

        fig, ax = plt.subplots(figsize=(9.5, 4.8))
        # contourf/contour need at least two time columns.
        can_contour = len(x) >= 2

        # Boolean zone masks used to decide where a border runs inside another
        # bordered zone (POR, convection, density inversion, temperature
        # inversion, semiconvection) and should be stippled.
        conv_bool = (np.nan_to_num(mix_grid, nan=0.0) == 1.0)
        semi_bool = (np.nan_to_num(mix_grid, nan=0.0) == 3.0)
        inv_bool = inv_grid > 0.0
        dens_bool = dens_inv_grid > 0.0
        red_bool = red_grid > 0.0
        other_bordered = red_bool | dens_bool | inv_bool | semi_bool

        # 1. Burning regions: filled colours.
        # TEMPORARILY DISABLED (see channel overlay below) for clarity.
        # ax.pcolormesh(
        #     x, y, burn_plot, cmap=burn_cmap, norm=burn_norm,
        #     shading="nearest", zorder=1,
        # )

        # 1b. Per-channel overlay: translucent channel colours on top of the
        # dominant-group base (Julia-style channel visibility).
        chan_plot = np.where(chan_grid >= 1, chan_grid, np.nan)
        if np.any(np.isfinite(chan_plot)):
            ax.pcolormesh(
                x, y, chan_plot, cmap=CHANNEL_CMAP,
                vmin=0.5, vmax=len(CHANNELS) + 0.5,
                shading="nearest", alpha=0.30, zorder=1.7,
                # One image in vector output (PDF) instead of a shape per
                # cell: faster to write and free of seams between cells.
                rasterized=True,
            )
        present_channels = sorted(
            int(v) for v in np.unique(chan_grid[np.isfinite(chan_plot)])
            if int(v) != 0
        )

        # 2. Mixing regions: Julia-style swirl texture for convection
        # (code 1); the remaining mixing types keep their hatched overlays.
        mix_handles = []
        conv_mask = None
        semi_mask = None
        present_mix = sorted(
            int(v) for v in np.unique(mix_grid[np.isfinite(mix_grid)]) if int(v) != 0
        )
        for code in present_mix if can_contour else []:
            label, colour, hatch = MIX_INFO.get(
                code, (f"Mix type {code}", "#333333", "..")
            )
            mask = (mix_grid == code).astype(float)
            if code == 1 and mask.any():
                conv_mask = mask > 0.0
                _draw_split_border(
                    ax, x, y, mask, other_bordered & ~conv_bool,
                    "#666666", linewidth=0.6, solid_alpha=0.60,
                    dash_alpha=0.40, zorder=2,
                    dash=(0, (1, 1)),
                )
                mix_handles.append(_texture_handle(
                    "Convection", "#666666", (0, (1, 1)), SPIRAL_MARKER,
                ))
                continue
            if code == 3 and mask.any():
                semi_mask = mask > 0.0
                # Semiconvection is always drawn dashed: it is a weak,
                # partial-mixing regime, not a sharp convective boundary.
                ax.contour(
                    x, y, mask, levels=[0.5],
                    colors=["#17BECF"], linewidths=0.6,
                    alpha=0.50, linestyles=[(0, (1, 1))],
                    zorder=2,
                )
                mix_handles.append(_texture_handle(
                    "Semiconvection", "#17BECF", (0, (1, 1)), SPIRAL_MARKER,
                ))
                continue
            if code == -1:
                hatch = ""
                face = (0.6, 0.6, 0.6, 0.15)
            elif code == 2:
                # Overshoot: hatched pink area (transparent face so the
                # burning colours stay visible underneath) + dashed pink
                # border.  A translucent fill would blend with e.g. blue pp
                # into purple, so hatch instead.
                cs = ax.contourf(
                    x, y, mask, levels=[0.5, 1.5], hatches=["\\\\\\"],
                    colors=[(1.0, 1.0, 1.0, 0.0)], zorder=2,
                )
                cs.set_edgecolor("#E377C2")
                cs.set_linewidth(0.5)
                ax.contour(
                    x, y, mask, levels=[0.5],
                    colors=["#E377C2"], linewidths=0.6, alpha=0.7,
                    linestyles=[(0, (1, 1))], zorder=2.2,
                )
                mix_handles.append(
                    Patch(facecolor=(1.0, 1.0, 1.0, 0.0),
                          edgecolor="#E377C2",
                          hatch="\\\\\\", label=label)
                )
                continue
            else:
                face = (1.0, 1.0, 1.0, 0.0)
            cs = ax.contourf(
                x, y, mask, levels=[0.5, 1.5], hatches=[hatch],
                colors=[face], zorder=2,
            )
            cs.set_edgecolor(colour)
            cs.set_linewidth(0.0)
            mix_handles.append(
                Patch(facecolor=face, edgecolor=colour, hatch=hatch, label=label)
            )

        # 3. Temperature inversion: blue outline + down-arrow texture
        # (inverted thermal stratification).
        inv_handles = []
        inv_mask = inv_grid > 0.0
        if can_contour and inv_mask.any():
            _draw_split_border(
                ax, x, y, inv_grid.astype(float),
                conv_bool | red_bool | dens_bool | semi_bool,
                "#1F77B4", linewidth=0.7, solid_alpha=0.90,
                dash_alpha=0.50, zorder=4,
                dash=(0, (1, 1)),
            )
            inv_handles.append(_texture_handle(
                "Temperature inversion", "#1F77B4", (0, (1, 1)),
                r"$\downarrow$",
            ))

        # Density inversion and porosity reduction can cover the same outer-envelope
        # zones.  Draw both fills (porosity underneath, translucent amber
        # density_inversion on top) so the overlap keeps a warm grey tint.  Their
        # outlines use the same small linewidth; in the overlap the dark
        # porosity line is overlaid with an amber dashed line instead of a
        # wider amber halo, so both colours are visible without making either
        # region look larger than it really is.
        overlap = dens_inv_grid & (red_grid > 0.0)

        # 4. Density inversion: amber outline + up-arrow texture (material
        # floating on denser layers).
        dens_inv_handles = []
        dens_inv_colour = "#E69F00"
        if can_contour and dens_inv_grid.any():
            _draw_split_border(
                ax, x, y, dens_inv_grid.astype(float),
                conv_bool | red_bool | inv_bool | semi_bool,
                dens_inv_colour, linewidth=0.7, solid_alpha=0.95,
                dash_alpha=0.50, zorder=4.5,
                dash=(0, (1.5, 1)),
            )
            dens_inv_handles.append(_texture_handle(
                "Density inversion", dens_inv_colour, (0, (1.5, 1)),
                r"$\uparrow$",
            ))

        # 5. Porosity reduction: light grey fill with a dashed Julia-style
        # outline, plus the "snake" texture inside the reduced region.
        red_handles = []
        red_mask = (red_grid > 0.0).astype(float)
        if can_contour and red_mask.any():
            red_plot = np.where(red_grid > 0.0, red_grid, np.nan)
            # Translucent grey fill, darker where the reduction is stronger
            # (REDUCTION_BANDS).  Drawn cell by cell rather than as contours,
            # so a band is exactly the cells whose reduction falls in it.
            edges = [0.0] + [band[0] for band in REDUCTION_BANDS]
            edges[-1] = max(edges[-1], 1.0 + 1e-9)
            band_cmap = ListedColormap([band[1] for band in REDUCTION_BANDS])
            band_cmap.set_bad((0.0, 0.0, 0.0, 0.0))
            ax.pcolormesh(
                x, y, red_plot, cmap=band_cmap,
                norm=BoundaryNorm(edges, band_cmap.N),
                shading="nearest", zorder=3.4, rasterized=True,
            )
            used_bands = [
                k for k in range(len(REDUCTION_BANDS))
                if np.any((red_grid > edges[k]) & (red_grid <= edges[k + 1]))
            ]
            # Border: solid except on the parts that overlap another bordered
            # zone, where it is stippled.
            _draw_split_border(
                ax, x, y, red_mask,
                conv_bool | inv_bool | dens_bool | semi_bool,
                "#1F1F1F", linewidth=0.85, solid_alpha=0.85,
                dash_alpha=0.50, zorder=5,
                dash=(0, (2, 1.5)),
            )
            red_handles.append(_texture_handle(
                "POR zone, opacity lowered:", "#1F1F1F", (0, (2, 1.5)),
                SNAKE_MARKER, markersize=8.0,
            ))
            red_handles += [
                Patch(facecolor=REDUCTION_BANDS[k][1], edgecolor="#1F1F1F",
                      linewidth=0.4, label="  " + REDUCTION_BANDS[k][2])
                for k in used_bands
            ]

        # 6. Overlap outline.  Draw the dark porosity border along the shared
        # boundary and an amber dashed line on top of it.  The equal on/off
        # dash pattern alternates the two colours along the border, so both
        # remain visible even for a layer that is only one grid row thick.
        # Both lines have the same width, so the overlap does not exaggerate
        # either region.
        if can_contour and overlap.any():
            both = overlap.astype(float)
            ax.contour(
                x, y, both, levels=[0.2],
                colors="#1F1F1F", linestyles=[(0, (1, 1))],
                linewidths=1.0, alpha=0.70, zorder=5.2,
            )
            ax.contour(
                x, y, both, levels=[0.2],
                colors=dens_inv_colour, linestyles=[(0, (1, 1))],
                linewidths=1.0, alpha=0.70, zorder=5.2,
            )

        # 7. Surface and core boundaries.  Lift the surface line a little
        # above the true surface and draw it in the first (background) layer so
        # it cannot hide the density_inversion and porosity-reduction outlines.
        surface_offset = SURFACE_OFFSET_FRAC * (
            float(y_lim[1]) - float(y_lim[0])
        )
        ax.plot(
            x, surface + surface_offset, color="red", linewidth=0.8,
            linestyle="--", zorder=0, label="Stellar surface",
        )
        core_handles = []
        for label, colour, values in core_lines.values():
            ax.plot(x, values, color=colour, linewidth=0.6, linestyle="--",
                    zorder=6)
            core_handles.append(
                plt.Line2D([], [], color=colour, linewidth=0.6,
                           linestyle="--", label=label)
            )

        # 8. Axes, legends, output.
        ax.set_xlim(float(np.min(x)), float(np.max(x)))
        # Leave headroom on top for the lifted star-boundary line.
        ax.set_ylim(float(y_lim[0]), float(y_lim[1]) + surface_offset)
        if float(y_lim[1]) - float(y_lim[0]) < 0.01:
            ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.5f}"))
        if log_x:
            ax.set_xscale("log")
        if invert_x:
            ax.invert_xaxis()
        ax.set_xlabel(x_label)
        ax.xaxis.set_major_formatter(
            mpl.ticker.FuncFormatter(
                lambda v, pos=None: utils.format_star_age(v)
            )
        )
        ax.set_ylabel(r"Enclosed mass $M_r$ ($M_\odot$)")
        # No grid: its lines would cross the filled zones and read as
        # boundaries.
        ax.grid(False)

        # Dominant-group legend handles temporarily disabled with the base
        # burning layer.
        burn_handles = []
        chan_handles = [
            Patch(facecolor=CHANNELS[i - 1][2], alpha=0.45,
                  label=CHANNELS[i - 1][1])
            for i in present_channels
        ]
        all_handles = (
            burn_handles + chan_handles + inv_handles + dens_inv_handles
            + red_handles + core_handles
            + [
                plt.Line2D(
                    [], [], color="red", linewidth=0.9, linestyle="--",
                    label="Stellar surface",
                )
            ]
            + mix_handles
        )
        leg = ax.legend(
            handles=all_handles, loc="center left",
            bbox_to_anchor=(1.02, 0.5), fontsize=7.5,
            framealpha=0.9, handlelength=2.6, handletextpad=0.5,
            labelspacing=0.3, borderaxespad=0.4,
        )
        leg.get_frame().set_facecolor("white")
        leg.get_frame().set_edgecolor("#cccccc")
        leg.set_zorder(10)

        # Reserve the right margin for the outside legend, and headroom on
        # top for the phase-start labels.
        fig.tight_layout(rect=[0, 0, 0.78, 0.90])
        # Draw the Julia-style textures after the layout is fixed (pixel
        # sizes then match the final geometry).
        if conv_mask is not None:
            _draw_swirls(ax, conv_mask, x, y)
        if semi_mask is not None:
            # Fewer, more spaced-out symbols: semiconvection mixes weakly.
            _draw_swirls(ax, semi_mask, x, y, color="#17BECF",
                         radius_px=3.4, gap_px=1.5, target=40,
                         alpha=0.45)
        if can_contour and red_mask.any():
            _draw_snakes(ax, red_mask > 0.0, x, y)
        if can_contour and inv_mask.any():
            _draw_markers(ax, inv_mask, x, y, marker=r"$\downarrow$",
                          color="#1F77B4", size_px=2.8, gap_px=1.5,
                          target=800, seed=91, alpha=0.72)
        if can_contour and dens_inv_grid.any():
            _draw_markers(ax, dens_inv_grid, x, y, marker=r"$\uparrow$",
                          color=dens_inv_colour, size_px=2.5,
                          gap_px=1.5, target=800, seed=101, alpha=0.76)

        # Channel labels: placement already guarantees the full text box is
        # inside the zone and inside the plot, so just draw centered.
        label_positions = _label_positions(ax, chan_grid, x, y, present_channels)
        for ci, (xm, ym) in label_positions.items():
            ax.text(
                xm, ym, CHANNELS[ci - 1][1],
                fontsize=7, ha="center", va="center",
                color="black", zorder=8,
            )

        # Phase-start markers on the upper x axis (twin axis, same log +
        # reversed scale).  Alignment is verified against the bottom axis
        # transform so the ticks always match the phase times.
        phase_starts = _phase_starts(chan_grid, x, y)
        if phase_starts:
            st_x = [s[1] for s in phase_starts]
            st_n = [s[0] for s in phase_starts]

            def make_twin(extra_invert):
                t = ax.twiny()
                t.set_autoscale_on(False)
                t.set_xscale(ax.get_xscale())
                t.set_xlim(*ax.get_xlim())
                if extra_invert:
                    t.invert_xaxis()
                ok = all(
                    abs(t.transData.transform((s, 0))[0]
                        - ax.transData.transform((s, 0))[0]) < 1e-6
                    for s in st_x
                )
                return t, ok

            ax_top = None
            for extra in (False, True):
                t, ok = make_twin(extra)
                if ok:
                    ax_top = t
                    break
            if ax_top is None:
                ax_top, _ = make_twin(False)

            ax_top.xaxis.set_major_locator(mpl.ticker.FixedLocator(st_x))
            ax_top.xaxis.set_major_formatter(mpl.ticker.FixedFormatter(st_n))
            ax_top.xaxis.set_minor_locator(mpl.ticker.NullLocator())
            for t, s in zip(ax_top.get_xticklabels(), phase_starts):
                t.set_color(s[2])
            ax_top.tick_params(axis="x", labelsize=8, length=4,
                               labeltop=True, top=True)
            ax_top.set_xlabel("Onset of core burning", fontsize=9)

        plotstyle.save_figure(fig, out_path)
        print(f"    Saved: {out_path}")


# ---------------------------------------------------------------------------
# Textures (Julia-style): swirls for convection, snakes for porosity.
# ---------------------------------------------------------------------------

def _grid_pixels(ax, mask, x, y):
    """Pixel coordinates of every masked grid cell.

    The mask is (ny mass rows, nx time columns); ``x`` is the time axis
    and ``y`` the enclosed-mass axis.
    """
    pos = np.argwhere(mask)
    if len(pos) == 0:
        return pos, np.empty((0, 2))
    idxxy = np.stack([x[pos[:, 1]], y[pos[:, 0]]], axis=1)
    return pos, ax.transData.transform(idxxy)


def _rings_inside_grid(mask, x, y, vx, vy):
    """Which probe rings lie completely inside the mask.

    ``vx`` and ``vy`` hold the data coordinates of the ring points, one row
    per ring.  A ring with any point outside the plotted time/mass domain is
    rejected outright on both ends (not just clipped to an edge cell), so
    symbols never spill outside the axis or the relevant zone.
    """
    outside = (
        (vx < float(np.min(x))).any(axis=1) | (vx > float(np.max(x))).any(axis=1)
        | (vy < float(np.min(y))).any(axis=1) | (vy > float(np.max(y))).any(axis=1)
    )
    ix = np.clip(np.searchsorted(x, vx), 0, len(x) - 1)
    iy = np.clip(np.searchsorted(y, vy), 0, len(y) - 1)
    return mask[iy, ix].all(axis=1) & ~outside


def _place_texture(ax, mask, x, y, *, probe_px, gap_px, target, seed, max_attempts):
    """Uniformly scatter fixed-size probes inside the mask (pixel-space).

    Returns the accepted anchor pixels as an (N, 2) array.

    Candidates are drawn uniformly from the mask's pixel-space bounding box and
    accepted only when their whole probe disk lies inside the mask and keeps a
    minimum centre distance (``2*probe_px + gap_px``) from every accepted
    neighbour.  Sampling in pixel space keeps the symbols visually uniform
    even though the time axis is logarithmic, so they do not line up in
    columns that happen to belong to specific saved-profile times.
    """
    pos, pix = _grid_pixels(ax, mask, x, y)
    n = len(pos)
    if n == 0:
        return np.empty((0, 2))
    rng = np.random.default_rng(seed)
    inv = ax.transData.inverted()
    # Fine ring sampling so concave boundaries are respected tightly.
    ring = np.arange(48) * 2.0 * np.pi / 48.0
    probe = probe_px
    min2 = (2.0 * probe + gap_px) ** 2
    xmin, xmax = float(pix[:, 0].min()), float(pix[:, 0].max())
    ymin, ymax = float(pix[:, 1].min()), float(pix[:, 1].max())

    accepted = []
    attempts = 0
    # Check containment with a margin: glyphs (notably the mathtext arrows)
    # render up to ~1.4x their probe radius, so require the ring to fit
    # comfortably inside the mask rather than exactly at its edge.
    check_radius = probe * 1.6
    ring_dx = check_radius * np.cos(ring)
    ring_dy = check_radius * np.sin(ring)
    while len(accepted) < target and attempts < max_attempts:
        batch_x = rng.uniform(xmin, xmax, size=2048)
        batch_y = rng.uniform(ymin, ymax, size=2048)
        # The ring test does not depend on earlier candidates, so it is done
        # for the whole batch in one transform (one row per candidate).  Only
        # the spacing test below has to run candidate by candidate.
        sx = batch_x[:, None] + ring_dx[None, :]
        sy = batch_y[:, None] + ring_dy[None, :]
        dd = inv.transform(np.column_stack([sx.ravel(), sy.ravel()]))
        ring_ok = _rings_inside_grid(
            mask, x, y, dd[:, 0].reshape(sx.shape), dd[:, 1].reshape(sx.shape)
        )
        for k in range(len(batch_x)):
            attempts += 1
            if attempts > max_attempts or len(accepted) >= target:
                break
            if not ring_ok[k]:
                continue
            px0, py0 = batch_x[k], batch_y[k]
            if accepted:
                a = np.asarray(accepted)
                if np.min((a[:, 0] - px0) ** 2 + (a[:, 1] - py0) ** 2) < min2:
                    continue
            accepted.append((px0, py0))
    return np.asarray(accepted)


@njit(cache=True)
def _flood_fill(mask):
    """Depth-first search for the 8-neighbour connected regions of ``mask``.

    Returns ``(rows, cols, starts)``: the cells of every region one after the
    other, and the offset at which each region begins (with the total as a
    last entry).  Compiled with numba, because this walks the grid cell by
    cell and the grid has one column per saved profile.

    The order is part of the result: regions come in row-major order of
    their first cell, and the cells of a region in the order the search
    visits them.  Symbol and label placement average over the cells and break
    ties by this order, so changing it can move a symbol.
    """
    h, w = mask.shape
    n = 0
    for i in range(h):
        for j in range(w):
            if mask[i, j]:
                n += 1
    rows = np.empty(n, dtype=np.int64)
    cols = np.empty(n, dtype=np.int64)
    starts = np.empty(n + 1, dtype=np.int64)
    seen = np.zeros((h, w), dtype=np.bool_)
    stack = np.empty(1024, dtype=np.int64)  # flattened cell indices
    filled = 0
    n_regions = 0
    for si in range(h):
        for sj in range(w):
            if not mask[si, sj] or seen[si, sj]:
                continue
            starts[n_regions] = filled
            n_regions += 1
            stack[0] = si * w + sj
            top = 1
            while top > 0:
                top -= 1
                cell = stack[top]
                i = cell // w
                j = cell - i * w
                if seen[i, j]:
                    continue
                seen[i, j] = True
                rows[filled] = i
                cols[filled] = j
                filled += 1
                for di in (-1, 0, 1):
                    ni = i + di
                    if ni < 0 or ni >= h:
                        continue
                    for dj in (-1, 0, 1):
                        nj = j + dj
                        if nj < 0 or nj >= w:
                            continue
                        if mask[ni, nj] and not seen[ni, nj]:
                            if top == stack.size:
                                bigger = np.empty(2 * stack.size, dtype=np.int64)
                                bigger[:top] = stack[:top]
                                stack = bigger
                            stack[top] = ni * w + nj
                            top += 1
    starts[n_regions] = filled
    return rows, cols, starts[:n_regions + 1]


def _components(mask):
    """Connected components (8-neighbour) of a boolean grid, each as a
    ``(rows, cols)`` pair of index arrays (see ``_flood_fill`` for the order)."""
    rows, cols, starts = _flood_fill(np.ascontiguousarray(mask, dtype=np.bool_))
    return [
        (rows[a:b], cols[a:b]) for a, b in zip(starts[:-1], starts[1:])
    ]


def _nearest_cells(rows, cols, xs, ys, cx, cy, count):
    """Positions (into ``rows``/``cols``) of the ``count`` cells closest to
    ``(cx, cy)``, nearest first; equally distant cells keep their order."""
    def distance2(k):
        return (xs[cols[k]] - cx) ** 2 + (ys[rows[k]] - cy) ** 2

    candidates = range(len(rows))
    if len(rows) > count:
        # Shortlist with one array expression, then rank the shortlist with
        # the exact per-cell distance.  The shortlist reaches a hair past the
        # count-th distance, so rounding differences between the two ways of
        # computing it cannot drop a cell.
        d2 = (xs[cols] - cx) ** 2 + (ys[rows] - cy) ** 2
        cut = np.partition(d2, count - 1)[count - 1]
        candidates = np.flatnonzero(d2 <= cut * (1.0 + 1e-9) + 1e-300)
    return sorted(candidates, key=distance2)[:count]


def _force_per_component(ax, mask, x, y, radius_px, gap_px, seed=5):
    """At least one symbol per component where the symbol can fit.

    Returns the accepted anchor pixels as an (N, 2) array."""
    inv = ax.transData.inverted()
    ring = np.arange(48) * 2.0 * np.pi / 48.0
    probe = radius_px
    accepted = []
    xs = np.asarray(x)
    ys = np.asarray(y)
    for rows, cols in _components(mask):
        if len(rows) < 4:
            continue
        cx = float(np.mean(xs[cols]))
        cy = float(np.mean(ys[rows]))
        # candidates near the component centroid
        placed = False
        for k in _nearest_cells(rows, cols, xs, ys, cx, cy, 60):
            i, j = rows[k], cols[k]
            sx, sy = ax.transData.transform((xs[j], ys[i]))
            dd = inv.transform(np.column_stack(
                [sx + probe * np.cos(ring), sy + probe * np.sin(ring)]
            ))
            ok = True
            for dx, dy in dd:
                if not (xs[0] <= dx <= xs[-1] and ys[0] <= dy <= ys[-1]):
                    ok = False
                    break
                ii = int(np.clip(np.searchsorted(ys, dy), 0, len(ys) - 1))
                jj = int(np.clip(np.searchsorted(xs, dx), 0, len(xs) - 1))
                if not mask[ii, jj]:
                    ok = False
                    break
            if ok:
                accepted.append((sx, sy))
                placed = True
                break
    return np.asarray(accepted) if accepted else np.empty((0, 2))


def _draw_swirls(ax, mask, x, y, *, radius_px=3.4, gap_px=1.5,
                 target=660, seed=73, color="#404040", alpha=0.33,
                 linewidth=0.7, zorder=4):
    """Small spirals scattered inside the convective mask (Julia style).

    Radius and population are set by the caller; every component large enough
    to contain a symbol is guaranteed at least one."""
    forced = _force_per_component(ax, mask, x, y, radius_px, gap_px, seed)
    anchors = _place_texture(ax, mask, x, y, probe_px=radius_px,
                             gap_px=gap_px, target=target, seed=seed,
                             max_attempts=150_000)
    if len(anchors) == 0 and len(forced) == 0:
        return
    min2 = (2.0 * radius_px + gap_px) ** 2
    all_anchors = [tuple(a) for a in forced]
    for a in anchors:
        if all((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 >= min2
               for b in all_anchors):
            all_anchors.append(tuple(a))
    rng = np.random.default_rng(seed)
    inv = ax.transData.inverted()
    theta = np.linspace(0.0, 3.0 * np.pi, 56)
    rr = np.linspace(0.15, 1.0, 56)
    for px0, py0 in all_anchors:
        phi = rng.uniform(0.0, 2.0 * np.pi)
        xs = px0 + radius_px * rr * np.cos(theta + phi)
        ys = py0 + radius_px * rr * np.sin(theta + phi)
        dd = inv.transform(np.column_stack([xs, ys]))
        ax.plot(dd[:, 0], dd[:, 1], color=color, linewidth=linewidth,
                alpha=alpha, zorder=zorder, solid_capstyle="round")


def _draw_snakes(ax, mask, x, y, *, height_px=7.3, amplitude_px=1.0,
                 gap_px=2.0, target=1100, seed=73, color="#1F1F1F",
                 alpha=0.60, linewidth=0.45, zorder=4):
    """Short sinusoidal wavy lines scattered inside the porosity mask."""
    anchors = _place_texture(ax, mask, x, y, probe_px=height_px / 2.0,
                             gap_px=gap_px, target=target, seed=seed,
                             max_attempts=150_000)
    if len(anchors) == 0:
        return
    rng = np.random.default_rng(seed)
    inv = ax.transData.inverted()
    theta = np.linspace(-0.5, 0.5, 25)
    for px0, py0 in anchors:
        phi = rng.uniform(0.0, 2.0 * np.pi)
        xs = px0 + amplitude_px * np.sin(6.0 * np.pi * theta + phi)
        ys = py0 + height_px * theta
        dd = inv.transform(np.column_stack([xs, ys]))
        ax.plot(dd[:, 0], dd[:, 1], color=color, linewidth=linewidth,
                alpha=alpha, zorder=zorder)


def _draw_split_border(ax, x, y, mask, overlap, color, *,
                       linewidth=1.0, solid_alpha=0.85, dash_alpha=0.45,
                       dash=(0, (2, 2)), zorder=4):
    """Border line: continuous solid where it does not touch another bordered
    zone, stippled (dashed) only on the stretches that overlap one.  Each
    contour polyline is split into solid/dashed runs by vertex classification
    with a small median filter to avoid single-point flicker."""
    m = np.asarray(mask, dtype=float)
    ov = np.asarray(overlap, dtype=bool)
    cs = ax.contour(x, y, m, levels=[0.5], colors=["none"], zorder=zorder)
    segs = cs.allsegs[0]
    cs.remove()
    xs = np.asarray(x)
    ys = np.asarray(y)
    for seg in segs:
        seg = np.asarray(seg)
        if len(seg) < 2:
            continue
        ix = np.clip(np.searchsorted(xs, seg[:, 0]), 0, len(xs) - 1)
        iy = np.clip(np.searchsorted(ys, seg[:, 1]), 0, len(ys) - 1)
        flag = ov[iy, ix].astype(int)
        if len(flag) >= 3:
            flag = np.array([
                np.median(flag[max(0, i - 1):i + 2]) for i in range(len(flag))
            ]) > 0.5
        switches = np.flatnonzero(np.diff(flag.astype(int)))
        bounds = np.concatenate(([0], switches + 1, [len(seg)]))
        for k in range(len(bounds) - 1):
            a, b = int(bounds[k]), int(bounds[k + 1])
            if b - a < 1:
                continue
            if flag[a]:
                ax.plot(seg[a:b, 0], seg[a:b, 1], color=color,
                        linewidth=linewidth, alpha=dash_alpha,
                        linestyle=dash, zorder=zorder)
            else:
                ax.plot(seg[a:b, 0], seg[a:b, 1], color=color,
                        linewidth=linewidth, alpha=solid_alpha,
                        linestyle="-", zorder=zorder)


def _label_positions(ax, chan_grid, x, y, present_channels, min_cells=150):
    """Return {channel_index: (x, y)} label positions.

    Algorithm:
      1. Compute the desired x with today's method (linear mean over the
         channel's largest zone).
      2. At that x (column), take the middle (mean y) of the zone's cells in
         that column; place the title there.
      3. If the zone has no cells at that x, do it the other way: desired y
         from the zone mean, then the middle (mean x) of the zone's cells in
         that row.
      4. If neither yields a point inside the zone, skip the title
         (legend-only).
    """
    xs = np.asarray(x)
    ys = np.asarray(y)
    labels: dict[int, tuple[float, float]] = {}
    for ci in present_channels:
        col_name = CHANNELS[ci - 1][0]
        if col_name in LABEL_SUPPRESS:
            continue
        mask = chan_grid == ci

        # Largest connected component(s): among components large enough for a
        # label, prefer the one that extends farthest back in time (largest
        # max ttl) so final-snapshot strips don't steal the title from the
        # real zone.
        comps = [c for c in _components(mask) if len(c[0]) >= min_cells]
        if not comps:
            continue
        # Among large-enough components, prefer the one with the largest
        # graph-area: spread in log10(ttl) times spread in enclosed mass (the
        # visually dominant zone on the log-time diagram).
        def score(c):
            rows_c, cols_c = c
            logttl = np.log10(xs[cols_c])
            return (logttl.max() - logttl.min()) * (ys[rows_c].max() - ys[rows_c].min())

        rows, cols = max(comps, key=score)

        # 1. desired x by today's method (linear mean over the zone)
        x_des = float(np.mean(xs[cols]))
        j = int(np.clip(np.searchsorted(xs, x_des), 0, len(xs) - 1))
        col_rows = np.where(mask[:, j])[0]
        if len(col_rows) > 0:
            # middle of the zone at this x, snapped to an actual zone cell
            target = float(np.mean(col_rows))
            i = int(col_rows[np.argmin(np.abs(col_rows - target))])
        else:
            # 3. fallback: desired y first, then middle at that row
            y_des = float(np.mean(ys[rows]))
            i = int(np.clip(np.searchsorted(ys, y_des), 0, len(ys) - 1))
            row_cols = np.where(mask[i, :])[0]
            if len(row_cols) == 0:
                continue  # 4. no inside-zone point -> legend only
            target = float(np.mean(row_cols))
            j = int(row_cols[np.argmin(np.abs(row_cols - target))])

        # 4. guard: title must be inside the zone
        if not mask[i, j]:
            continue
        # 5. make the whole text box stay inside this zone: if it overlaps
        # other zones, search small recursive offsets (in pixel space) for a
        # direction where all sampled text points are inside the zone.
        text = CHANNELS[ci - 1][1]
        margin_px = 2.0
        half_w_px = 0.31 * 6.5 * len(text) + margin_px
        half_h_px = 0.55 * 6.5 + margin_px
        sx0, sy0 = ax.transData.transform((float(xs[j]), float(ys[i])))

        def box_fits(px, py):
            pts_px = [
                (px, py),
                (px - half_w_px, py - half_h_px),
                (px + half_w_px, py - half_h_px),
                (px - half_w_px, py + half_h_px),
                (px + half_w_px, py + half_h_px),
                (px, py - half_h_px),
                (px, py + half_h_px),
                (px - half_w_px, py),
                (px + half_w_px, py),
            ]
            for px2, py2 in pts_px:
                dx, dy = ax.transData.inverted().transform((px2, py2))
                if not (xs[0] <= dx <= xs[-1] and ys[0] <= dy <= ys[-1]):
                    return False
                ii = int(np.clip(np.searchsorted(ys, dy), 0, len(ys) - 1))
                jj = int(np.clip(np.searchsorted(xs, dx), 0, len(xs) - 1))
                if not mask[ii, jj]:
                    return False
            return True

        if not box_fits(sx0, sy0):
            best = None
            best_d = np.inf
            for radius in range(4, 48, 4):
                n_ang = 16
                for k in range(n_ang):
                    ang = 2.0 * np.pi * k / n_ang
                    px = sx0 + radius * np.cos(ang)
                    py = sy0 + radius * np.sin(ang)
                    if box_fits(px, py):
                        d = radius
                        if d < best_d:
                            best_d = d
                            best = (px, py)
                if best is not None:
                    break
            if best is not None:
                dx, dy = ax.transData.inverted().transform(best)
                labels[ci] = (float(dx), float(dy))
            else:
                labels[ci] = (float(xs[j]), float(ys[i]))
        else:
            labels[ci] = (float(xs[j]), float(ys[i]))
    return labels


def _draw_markers(ax, mask, x, y, *, marker="o", size_px=3.5,
                  gap_px=3.0, target=280, seed=83, color="#333333",
                  alpha=0.85, zorder=4):
    """Small identical symbols scattered inside a mask (density/temperature
    inversion textures)."""
    anchors = _place_texture(ax, mask, x, y, probe_px=size_px,
                             gap_px=gap_px, target=target, seed=seed,
                             max_attempts=120_000)
    if len(anchors) == 0:
        return
    inv = ax.transData.inverted()
    dd = inv.transform(anchors)
    ax.plot(dd[:, 0], dd[:, 1], linestyle="None", marker=marker,
            color=color, markersize=size_px * 1.4, alpha=alpha,
            zorder=zorder)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _map_to_grid(m, values, y):
    """Nearest-zone map of a profile quantity onto the common mass grid.

    ``m`` must be ascending.  Grid points above the stellar surface become
    NaN so they are transparent in the plot.
    """
    m = np.asarray(m, dtype=float)
    values = np.asarray(values)
    idx = np.searchsorted(m, y, side="left")
    idx = np.clip(idx, 0, len(m) - 1)
    left = np.clip(idx - 1, 0, len(m) - 1)
    choose = np.where(np.abs(m[idx] - y) <= np.abs(m[left] - y), idx, left)
    out = values[choose].astype(float, copy=True)
    out[y > m[-1]] = np.nan
    return out


def _density_inversion_mask(m, logrho, min_delta=DENSITY_INVERSION_MIN_DELTA,
                            outer_q=DENSITY_INVERSION_OUTER_Q):
    """Return zones that belong to a significant outer density inversion.

    A density inversion is a contiguous run where ``logRho`` increases
    outwards (``d logRho / dm > 0``) instead of the usual decrease.  Only runs
    in the outer envelope (``m / m_surface >= outer_q``) with a total rise of
    at least ``min_delta`` dex are kept, so profile noise does not fill the
    diagram.  The surrounding zones must decrease again on both sides, which
    selects the down-up-down pattern of a density-inverted layer.
    """
    m = np.asarray(m, dtype=float)
    logrho = np.asarray(logrho, dtype=float)
    out = np.zeros(m.size, dtype=bool)
    if m.size < 3 or logrho.size != m.size:
        return out

    valid = np.isfinite(logrho)
    q = m / m[-1] if m[-1] > 0.0 else np.zeros_like(m)
    rising = (np.diff(logrho) > 0.0) & valid[:-1] & valid[1:]
    rising &= q[:-1] >= outer_q
    idx = np.flatnonzero(rising)
    if idx.size == 0:
        return out

    runs = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)
    n = logrho.size
    for run in runs:
        i0 = int(run[0])
        i1 = int(run[-1]) + 1
        if (logrho[i1] - logrho[i0]) < min_delta:
            continue
        # Require a decrease immediately inside and outside the rising run.
        if i0 > 0 and valid[i0 - 1] and logrho[i0] >= logrho[i0 - 1]:
            continue
        if i1 + 1 < n and valid[i1 + 1] and logrho[i1] <= logrho[i1 + 1]:
            continue
        out[i0:i1 + 1] = True
    return out


def _region_to_grid(m, mask, y, min_thickness=0.0, surface=None):
    """Map a boolean zone mask onto the mass grid without losing thin layers.

    Each contiguous run of True values is projected onto ``y``.  Runs thinner
    than ``min_thickness`` are widened symmetrically around their centre (and
    clipped to the stellar surface) so they still cover at least one grid row.
    """
    out = np.zeros(len(y), dtype=bool)
    mask = np.asarray(mask, dtype=bool)
    if not mask.any():
        return out

    idx = np.flatnonzero(mask)
    runs = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)
    top = float(m[-1]) if surface is None else float(surface)
    for run in runs:
        if run.size == 0:
            continue
        lo = float(m[run[0]])
        hi = float(m[run[-1]])
        if hi < lo:
            lo, hi = hi, lo
        lo = max(0.0, min(lo, top))
        hi = max(0.0, min(hi, top))
        if min_thickness > 0.0 and (hi - lo) < min_thickness:
            centre = 0.5 * (lo + hi)
            lo = centre - 0.5 * min_thickness
            hi = centre + 0.5 * min_thickness
            # Keep the full visual thickness inside the star.  A layer sitting
            # on the surface is pushed downwards rather than clipped in half.
            if hi > top:
                hi = top
                lo = max(0.0, hi - min_thickness)
            if lo < 0.0:
                lo = 0.0
                hi = min(top, min_thickness)

        first = int(np.searchsorted(y, lo, side="left"))
        last = int(np.searchsorted(y, hi, side="right"))
        if last <= first:
            # The whole layer is thinner than one grid cell: light up the
            # cell closest to its centre.
            first = int(np.argmin(np.abs(y - 0.5 * (lo + hi))))
            last = first + 1
        out[first:last] = True

    # Never draw a region above the stellar surface.
    out[y > top + 1e-12] = False
    return out


def _reduction_to_grid(m, reduction, y, min_thickness=0.0, surface=None):
    """Map per-zone porosity reduction onto the mass grid.

    ``reduction`` is ``1 - extra_opacity_factor`` indexed like the ascending
    ``m`` array, with 0 where there is no reduction.  Thin layers are widened
    to ``min_thickness`` and assigned the strongest reduction in the layer, so
    they remain visible instead of falling between two grid points.
    """
    reduction = np.asarray(reduction, dtype=float)
    mapped = _map_to_grid(m, reduction, y)
    out = np.where(np.isnan(mapped), 0.0, np.clip(mapped, 0.0, None))
    mask = reduction > 0.0
    if not mask.any():
        return out

    idx = np.flatnonzero(mask)
    runs = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)
    top = float(m[-1]) if surface is None else float(surface)
    for run in runs:
        if run.size == 0:
            continue
        lo = float(m[run[0]])
        hi = float(m[run[-1]])
        if hi < lo:
            lo, hi = hi, lo
        lo = max(0.0, min(lo, top))
        hi = max(0.0, min(hi, top))
        peak = float(np.max(reduction[run]))
        if min_thickness > 0.0 and (hi - lo) < min_thickness:
            centre = 0.5 * (lo + hi)
            lo = centre - 0.5 * min_thickness
            hi = centre + 0.5 * min_thickness
            # Keep the full visual thickness inside the star.  A layer sitting
            # on the surface is pushed downwards rather than clipped in half.
            if hi > top:
                hi = top
                lo = max(0.0, hi - min_thickness)
            if lo < 0.0:
                lo = 0.0
                hi = min(top, min_thickness)

            first = int(np.searchsorted(y, lo, side="left"))
            last = int(np.searchsorted(y, hi, side="right"))
            if last <= first:
                # The whole layer is thinner than one grid cell: light up the
                # cell closest to its centre.
                first = int(np.argmin(np.abs(y - 0.5 * (lo + hi))))
                last = first + 1
            out[first:last] = np.maximum(out[first:last], peak)

    # Never draw reduction above the stellar surface.
    out[y > top + 1e-12] = 0.0
    return out


def _even_ticks(values, n):
    values = np.asarray(values, dtype=float)
    if values.size <= n:
        return values
    return values[np.linspace(0, values.size - 1, n, dtype=int)]


def _load_core_lines(mass: int, name: str, record_mn, ymax: float):
    """Return core-boundary lines, interpolated onto the profile times."""
    path = f"{utils.run_dir(mass, name)}/LOGS/history.data"
    try:
        import mesa_h5 as mr

        hist = mr.MesaData(path)
    except Exception as e:
        print(f"    KIPPENHAHN: could not read history for {mass}m-{name}: {e}")
        return {}

    hist_mn = np.asarray(hist.model_number, dtype=float)
    order = np.argsort(hist_mn)
    hist_mn = hist_mn[order]

    definitions = [
        ("He core", "#222222", "he_core_mass"),
        ("CO core", "#006400", "co_core_mass"),
        ("Fe core", "#8B0000", "fe_core_mass"),
        ("O/Ne core", "#8B4513", "one_core_mass"),
        ("Neutron-rich core", "#4B0082", "neutron_rich_core_mass"),
    ]
    lines = {}
    for label, colour, col in definitions:
        if not hasattr(hist, col):
            continue
        vals = np.asarray(getattr(hist, col), dtype=float)[order]
        vals = np.nan_to_num(vals, nan=0.0)
        if np.nanmax(vals) <= 0.0:
            continue
        # Skip a boundary that is effectively at the surface (e.g. a pure WD).
        if np.nanmax(vals) >= 0.97 * ymax or np.nanmax(vals) <= 0.02 * ymax:
            continue
        lines[col] = (label, colour, np.interp(record_mn, hist_mn, vals))
    return lines


# ---------------------------------------------------------------------------
# Public entry points
# ---------------------------------------------------------------------------


def plot(mass: int, name: str, phase: str = "") -> None:
    """Standalone entry point: stream one run and render both Kippenhahn variants."""
    from stream import stream_profiles

    logs_path = f"{utils.run_dir(mass, name)}/LOGS"
    collector = KippenhahnCollector()
    count = stream_profiles(logs_path, [collector])
    if count == 0:
        print(f"    KIPPENHAHN: no profiles found in {logs_path}")
        return
    collector.render(mass, name, phase=phase)


def plot_all(mass: int, names: list[str]) -> None:
    for name in names:
        try:
            plot(mass, name)
        except Exception as e:
            print(f"    KIPPENHAHN({name}) failed: {e}")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Make Kippenhahn diagrams.")
    parser.add_argument("mass", type=int, help="stellar mass, e.g. 10")
    parser.add_argument("name", help="run folder suffix, e.g. ours")
    parser.add_argument("--phase", default="", help="phase suffix used in the output folder")
    args = parser.parse_args()
    plot(args.mass, args.name, phase=args.phase)
