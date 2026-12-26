"""Shared publication styling for the MESA plotting suite.

Central place for the journal-ready look used across every figure: serif
typography, inward ticks with minor ticks, light grids drawn behind the data,
consistent legend defaults, fixed figure sizes, and high-resolution,
tightly-trimmed saving (PNG + vector PDF).

Figures are drawn at the size they are printed at, so the font sizes below
are the real sizes on the page: ``COLUMN_WIDTH`` for one column of a
two-column journal page and ``FULL_WIDTH`` for a figure across both columns.
Include them in the paper at their natural size (no ``width=`` scaling).

Usage
-----
Call ``apply()`` once at import time (or from ``main.py``) so the shared
``rcParams`` are active for every module — then use the helpers instead of
bare ``plt.grid(True)`` / ``plt.legend()`` / ``plt.savefig(...)``::

    import plotstyle

    plotstyle.apply()
    ...
    plotstyle.grid(ax)
    plotstyle.legend(ax, loc="upper right")
    plotstyle.save_figure(fig, "path/to/figure.png")

The canonical model colours (``MODEL_COLORS``) are used by
``utils.get_line_kwargs`` so the same model variant always has the same
colour in every figure.
"""

import os

import matplotlib.pyplot as plt

# Print widths in inches (AASTeX two-column layout).
COLUMN_WIDTH = 3.4
FULL_WIDTH = 7.1

# Canonical colours per model-variant base name.  Keys are the folder-name
# prefixes after stripping _reduction/_post/_suite/_default suffixes.
MODEL_COLORS = {
    "POR": "#1F77B4",               # blue
    "POR_instant": "#17BECF",       # cyan
    "POR_relax": "#9467BD",         # purple
    "POR_oneshot": "#8C564B",       # brown
    "SEW": "#E377C2",               # pink
    "mlt++": "#2CA02C",             # green
    "SAR_2": "#FF7F0E",             # orange
    "SAR_5": "#D62728",             # red
    "normal": "#7F7F7F",            # gray
}

# One dash pattern per model variant, so the curves can be told apart without
# relying on colour alone (print, colour-blind readers, overlapping tracks).
MODEL_LINESTYLES = {
    "POR": "-",
    "POR_instant": (0, (5, 1.5)),
    "POR_relax": (0, (5, 1.5, 1.2, 1.5)),
    "POR_oneshot": (0, (9, 1.5, 3, 1.5)),
    "SEW": (0, (6, 1.2, 1.2, 1.2, 1.2, 1.2)),
    "mlt++": (0, (2.2, 1.2)),
    "SAR_2": (0, (7, 2)),
    "SAR_5": (0, (7, 2, 1.2, 2, 1.2, 2)),
    "normal": "-",
}

# The stretch of a profile curve that is convective is drawn with this soft
# band behind the line (the line itself stays thin and readable).
CONVECTIVE_BAND = {"linewidth": 3.0, "alpha": 0.28}


def apply() -> None:
    """Apply the shared publication style (idempotent)."""
    plt.rcParams.update({
        # Typography
        "font.family": "serif",
        # STIX ships with matplotlib and matches the Times-like text of the
        # journal classes; DejaVu Serif is only the fallback.
        "font.serif": ["STIXGeneral", "STIX Two Text", "Nimbus Roman",
                       "Times New Roman", "DejaVu Serif"],
        "font.size": 8.5,
        "axes.titlesize": 9,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 7.5,
        "legend.frameon": False,
        "mathtext.fontset": "stix",
        "axes.unicode_minus": True,
        # Lines
        "lines.linewidth": 1.2,
        "lines.markeredgewidth": 0.5,
        "lines.markersize": 4,
        # Axes / ticks
        "axes.linewidth": 0.6,
        "axes.grid": False,
        "grid.color": "#BBBBBB",
        "grid.linewidth": 0.5,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.width": 0.4,
        "ytick.minor.width": 0.4,
        # Figure / saving
        "figure.figsize": (COLUMN_WIDTH, 2.6),   # single-column default
        "figure.dpi": 100,
        "savefig.dpi": 300,
        "savefig.facecolor": "white",
        "savefig.format": "png",
        # TrueType (not Type 3) fonts in vector output, as journals ask for.
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def grid(ax=None, *, which="major", alpha=0.25, linewidth=0.6, **kwargs):
    """Light grid behind the data, journal-style (never over the lines)."""
    ax = ax or plt.gca()
    kwargs.setdefault("zorder", 0)
    ax.grid(True, which=which, alpha=alpha, linewidth=linewidth, **kwargs)
    return ax


def legend(ax=None, *args, **kwargs):
    """Consistent legend styling (no frame, compact spacing)."""
    ax = ax or plt.gca()
    kwargs.setdefault("frameon", False)
    kwargs.setdefault("handlelength", 2.2)
    kwargs.setdefault("handletextpad", 0.5)
    kwargs.setdefault("labelspacing", 0.35)
    kwargs.setdefault("borderaxespad", 0.4)
    return ax.legend(*args, **kwargs)


def legend_above(ax=None, *args, ncol=3, **kwargs):
    """Legend in a strip above the axes, as wide as the axes.

    Used where many curves share a small panel: the legend can never cover
    data, whatever the curves do."""
    ax = ax or plt.gca()
    kwargs.setdefault("loc", "lower left")
    kwargs.setdefault("bbox_to_anchor", (0.0, 1.02, 1.0, 0.1))
    kwargs.setdefault("mode", "expand")
    kwargs.setdefault("borderaxespad", 0.0)
    kwargs.setdefault("handlelength", 2.6)
    kwargs.setdefault("columnspacing", 1.0)
    return legend(ax, *args, ncol=ncol, **kwargs)


def end_marker_handles(first: str, last: str):
    """Legend entries for the open circle / filled square drawn at the two
    ends of each curve (e.g. surface and centre, or start and end)."""
    return [
        plt.Line2D([], [], linestyle="none", marker="o", markersize=4,
                   mfc="none", color="#444444", markeredgewidth=0.8,
                   label=first),
        plt.Line2D([], [], linestyle="none", marker="s", markersize=4,
                   color="#444444", markeredgecolor="white",
                   markeredgewidth=0.5, label=last),
    ]


def convective_handle(label="Convective"):
    """Legend entry for the band drawn behind convective stretches."""
    return plt.Line2D([], [], color="#444444", solid_capstyle="butt",
                      label=label, **CONVECTIVE_BAND)


IMAGE_EXTENSIONS = ("png", "pdf", "svg", "eps", "ps", "jpg", "jpeg", "tif", "tiff")


def save_figure(fig, out_path, formats=None, close=True, raster_pdf=False,
                **kwargs):
    """Save at high resolution plus vector copies, tightly trimmed.

    One file is written per format (default: ``png`` and ``pdf``), all with
    the same base name: ``out_path`` may carry an image extension
    (typically ``.png``), which is replaced by each format's own, so
    ``plot.png`` gives ``plot.png`` and ``plot.pdf``.  Override the formats
    with the ``PLOT_FORMATS`` environment variable, e.g. ``PLOT_FORMATS=png``
    to skip the vector copies.

    ``raster_pdf=True`` makes the PDF copy embed the 300-dpi PNG instead of
    re-rendering the figure — use it for figures that anchor text in
    figure-pixel coordinates (e.g. the logT-logRho physics labels), where a
    vector re-layout can push letters outside the frame.
    """
    if formats is None:
        formats = tuple(
            f for f in os.environ.get("PLOT_FORMATS", "png,pdf").split(",")
            if f.strip()
        ) or ("png",)
    kwargs.setdefault("dpi", 300)
    kwargs.setdefault("bbox_inches", "tight")
    kwargs.setdefault("pad_inches", 0.05)
    kwargs.setdefault("facecolor", "white")
    saved_png = None
    # Only a real image extension is stripped; a dot elsewhere in the name
    # (as in "a=2.5") stays.
    base, ext = os.path.splitext(str(out_path))
    if ext.lower().lstrip(".") not in IMAGE_EXTENSIONS:
        base = str(out_path)
    for fmt in formats:
        fmt = fmt.strip().lower()
        path = f"{base}.{fmt}"
        if fmt == "pdf" and raster_pdf:
            if saved_png is None or not os.path.exists(saved_png):
                continue
            from PIL import Image
            with Image.open(saved_png) as im:
                # Flatten to RGB: Pillow's PDF writer renders RGBA alpha as a
                # dark background.
                im.convert("RGB").save(
                    path, "PDF", resolution=kwargs.get("dpi", 300)
                )
            continue
        fig.savefig(path, format=fmt, **kwargs)
        if fmt == "png":
            saved_png = path
    if close:
        plt.close(fig)
