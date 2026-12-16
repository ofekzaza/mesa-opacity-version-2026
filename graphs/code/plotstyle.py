"""Shared publication styling for the MESA plotting suite.

Central place for the journal-ready look used across every figure: serif
typography, inward ticks with minor ticks, light grids drawn behind the data,
consistent legend defaults, fixed figure sizes, and high-resolution,
tightly-trimmed saving (PNG + vector PDF).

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

# Canonical colours per model-variant base name.  Keys are the folder-name
# prefixes after stripping _reduction/_post/_suite/_default suffixes.
MODEL_COLORS = {
    "POR": "#1F77B4",               # blue
    "POR_instant": "#17BECF",       # cyan
    "POR_relax": "#9467BD",         # purple
    "mlt++": "#2CA02C",             # green
    "SAR_2": "#FF7F0E",             # orange
    "SAR_5": "#D62728",             # red
    "normal": "#7F7F7F",            # gray
}


def apply() -> None:
    """Apply the shared publication style (idempotent)."""
    plt.rcParams.update({
        # Typography
        "font.family": "serif",
        "font.serif": ["DejaVu Serif", "Nimbus Roman", "Times New Roman",
                       "STIX Two Text"],
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.5,
        "legend.frameon": False,
        "mathtext.fontset": "dejavuserif",
        "axes.unicode_minus": False,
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
        "figure.figsize": (3.4, 2.6),   # single-column default
        "figure.dpi": 100,
        "savefig.dpi": 300,
        "savefig.facecolor": "white",
        "savefig.format": "png",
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


def save_figure(fig, out_path, formats=None, close=True, raster_pdf=False,
                **kwargs):
    """Save at high resolution plus vector copies, tightly trimmed.

    ``out_path`` is used as-is for its own extension (typically ``.png``);
    extra formats (default: ``pdf``) are written next to it.  Override with
    the ``PLOT_FORMATS`` environment variable, e.g. ``PLOT_FORMATS=png``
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
    for fmt in formats:
        path = str(out_path)
        if not path.lower().endswith("." + fmt):
            path = f"{path}.{fmt}"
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
