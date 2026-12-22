"""Publication-grade Matplotlib styling, palettes and export helpers.

All plotting helpers in :mod:`immune` are Matplotlib objects, so a standard
``with immune.pl.style("nature"):`` block applies a consistent, journal-like
look (compact sans-serif type, thin spines, no top/right frame, colour-blind
safe palettes, vector-first export at 300 dpi).
"""

from __future__ import annotations

import contextlib
from pathlib import Path
from typing import Any

MM_PER_INCH = 25.4

PALETTES: dict[str, list[str]] = {
    "okabe_ito": [
        "#0072B2",
        "#E69F00",
        "#009E73",
        "#D55E00",
        "#CC79A7",
        "#56B4E9",
        "#F0E442",
        "#000000",
    ],
    "npg": [
        "#E64B35",
        "#4DBBD5",
        "#00A087",
        "#3C5488",
        "#F39B7F",
        "#8491B4",
        "#91D1C2",
        "#DC0000",
        "#7E6148",
        "#B09C85",
    ],
    "lancet": [
        "#00468B",
        "#ED0000",
        "#42B6ED",
        "#0099B4",
        "#925E9F",
        "#FDAF91",
        "#AD002A",
        "#ADB6B6",
        "#1B1919",
    ],
    "jco": [
        "#0073C2",
        "#EFC000",
        "#868686",
        "#CD534C",
        "#7AA6DC",
        "#003C67",
        "#8F7700",
        "#3B3B3B",
        "#A73030",
        "#4A6990",
    ],
    "nejm": [
        "#BC3C29",
        "#0072B5",
        "#E18727",
        "#20854E",
        "#7876B1",
        "#6F99AD",
        "#FFDC91",
        "#EE4C97",
    ],
    "cell": [
        "#3B4992",
        "#EE0000",
        "#008B45",
        "#631879",
        "#008280",
        "#BB0021",
        "#5F559B",
        "#A20056",
        "#808180",
        "#1B1919",
    ],
    "grey": ["#BDBDBD", "#969696", "#737373", "#525252", "#252525"],
}

PALETTE_ALIASES = {
    "nature": "npg",
    "science": "okabe_ito",
    "colorblind": "okabe_ito",
    "cell_press": "cell",
    "default": "npg",
}

#: Canonical colours used consistently across single-cell and bulk figures.
SEMANTIC_COLORS = {
    "expanded": "#D55E00",
    "large": "#B2182B",
    "small": "#4DBBD5",
    "singleton": "#BDBDBD",
    "not_expanded": "#BDBDBD",
    "other": "#D9D9D9",
    "not_detected": "#D9D9D9",
    "up": "#D55E00",
    "down": "#0072B2",
    "ns": "#BDBDBD",
}

#: Canonical BCR isotype colours (heavy-chain constant region classes).
ISOTYPE_COLORS = {
    "IgM": "#4DBBD5",
    "IgD": "#91D1C2",
    "IgG1": "#E64B35",
    "IgG2": "#F39B7F",
    "IgG3": "#8491B4",
    "IgG4": "#B09C85",
    "IgA1": "#00A087",
    "IgA2": "#3C5488",
    "IgE": "#7E6148",
    "IgK": "#9E9E9E",
    "IgL": "#616161",
}

_ISOTYPE_ORDER = [
    "IgM",
    "IgD",
    "IgG3",
    "IgG1",
    "IgG2",
    "IgG4",
    "IgA1",
    "IgA2",
    "IgE",
    "IgK",
    "IgL",
]


def _plt():
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:  # pragma: no cover - optional dependency
        raise ImportError("Install immune[plot] to use plotting functions") from exc
    return plt


def palette(name: str | list[str] | tuple[str, ...] = "npg", n: int | None = None) -> list[str]:
    """Return a named publication palette (cycling if more colours are requested)."""

    if isinstance(name, (list, tuple)):
        base = [str(colour) for colour in name]
    else:
        key = PALETTE_ALIASES.get(str(name).lower(), str(name).lower())
        if key not in PALETTES:
            raise KeyError(f"Unknown palette {name!r}; choose from {sorted(PALETTES)}")
        base = PALETTES[key]
    if n is None:
        return list(base)
    if n < 0:
        raise ValueError("n must be non-negative")
    return [base[index % len(base)] for index in range(n)]


def group_colors(
    groups,
    palette_name: str | list[str] = "npg",
    *,
    fixed: dict[str, str] | None = None,
) -> dict[str, str]:
    """Map group labels to stable colours, keeping preset colours when supplied."""

    colors = dict(fixed or {})
    ordered = list(dict.fromkeys(str(group) for group in groups))
    free = palette(palette_name, n=len(ordered))
    index = 0
    for group in ordered:
        if group not in colors:
            colors[group] = free[index % len(free)]
        index += 1
    return colors


def _rc_params(context: str, *, base_size: float, font: str | None, overrides: dict) -> dict:
    size = float(base_size)
    fonts = [font] if font else ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]
    params: dict[str, Any] = {
        "font.family": "sans-serif",
        "font.sans-serif": fonts,
        "font.size": size,
        "axes.titlesize": size + 1,
        "axes.titleweight": "bold",
        "axes.labelsize": size,
        "axes.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#222222",
        "axes.labelcolor": "#222222",
        "axes.unicode_minus": False,
        "xtick.labelsize": size - 0.5,
        "ytick.labelsize": size - 0.5,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "legend.frameon": False,
        "legend.fontsize": size - 0.5,
        "legend.title_fontsize": size,
        "legend.handlelength": 1.2,
        "legend.borderaxespad": 0.3,
        "lines.linewidth": 1.0,
        "lines.markersize": 3.5,
        "patch.linewidth": 0.5,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.dpi": 120,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "image.cmap": "magma",
    }
    params.update(overrides)
    return params


def _resolved_size(context: str, base_size: float | None) -> float:
    if base_size is not None:
        return float(base_size)
    return {"nature": 7.0, "cell": 7.0, "science": 6.5}.get(str(context).lower(), 7.0)


@contextlib.contextmanager
def style(context: str = "nature", *, base_size: float | None = None, font: str | None = None, **overrides):
    """Context manager applying a compact, journal-ready Matplotlib style.

    ``with iu.pl.style("nature"): ...`` restores the previous rcParams on exit.
    """

    plt = _plt()
    saved = {key: plt.rcParams[key] for key in plt.rcParams if not key.startswith("_")}
    try:
        plt.rcParams.update(
            _rc_params(context, base_size=_resolved_size(context, base_size), font=font, overrides=overrides)
        )
        yield plt
    finally:
        plt.rcParams.update(saved)


def set_style(context: str = "nature", *, base_size: float | None = None, font: str | None = None, **overrides):
    """Apply the publication style globally for the current session."""

    plt = _plt()
    plt.rcParams.update(
        _rc_params(context, base_size=_resolved_size(context, base_size), font=font, overrides=overrides)
    )
    return plt.rcParams


def clean_axes(ax, *, grid: bool = False, grid_axis: str = "y"):
    """Apply thin spines and optional light gridlines to an existing axes."""

    for side in ("top", "right"):
        if side in ax.spines:
            ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        if side in ax.spines:
            ax.spines[side].set_linewidth(0.6)
    ax.tick_params(width=0.6, length=2.5)
    if grid:
        ax.grid(True, axis=grid_axis, color="#E5E5E5", linewidth=0.5, zorder=0)
        ax.set_axisbelow(True)
    return ax


def figure(
    width: str | float = "single",
    height_mm: float = 60,
    *,
    nrows: int = 1,
    ncols: int = 1,
    **kwargs,
):
    """Create a figure sized in millimetres (single=90 mm, double=180 mm)."""

    plt = _plt()
    widths = {"single": 90.0, "double": 180.0, "1.5": 120.0, "triple": 240.0}
    width_mm = widths.get(width, width) if isinstance(width, str) else float(width)
    if isinstance(width_mm, str):
        raise ValueError("width must be 'single', 'double', '1.5', 'triple' or a millimetre value")
    fig, axes = plt.subplots(
        nrows=nrows,
        ncols=ncols,
        figsize=(float(width_mm) / MM_PER_INCH, float(height_mm) / MM_PER_INCH),
        **kwargs,
    )
    return fig, axes


def panel(ax, label: str = "A", *, x: float | None = None, y: float | None = None, fontsize: float = 8, **kwargs):
    """Add a bold panel letter (A, B, C...) to an Axes or Figure."""

    if hasattr(ax, "transAxes"):
        ax.text(
            0 if x is None else x,
            1.04 if y is None else y,
            label,
            transform=ax.transAxes,
            fontsize=fontsize,
            fontweight="bold",
            ha="left",
            va="bottom",
            **kwargs,
        )
        return ax
    ax.text(
        0.01 if x is None else x,
        0.99 if y is None else y,
        label,
        transform=ax.transFigure,
        fontsize=fontsize,
        fontweight="bold",
        ha="left",
        va="top",
        **kwargs,
    )
    return ax


def save(
    fig,
    path: str | Path,
    *,
    width_mm: float | None = None,
    dpi: int | None = None,
    formats: tuple[str, ...] | list[str] | None = None,
    bbox_inches: str = "tight",
    pad_inches: float = 0.02,
    transparent: bool = False,
):
    """Save a figure by width in mm; vector formats get editable text (Type 42)."""

    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    if width_mm is not None:
        width_in = float(width_mm) / MM_PER_INCH
        height_in = fig.get_figheight() * width_in / max(fig.get_figwidth(), 1e-9)
        fig.set_size_inches(width_in, height_in)
    suffix = target.suffix.lstrip(".").lower()
    requested = list(formats) if formats is not None else [suffix or "pdf"]
    saved: list[Path] = []
    for fmt in requested:
        fmt = fmt.lower().lstrip(".")
        if len(requested) == 1 and suffix == fmt:
            out = target
        else:
            out = target.with_suffix(f".{fmt}")
        raster = fmt in {"png", "jpg", "jpeg", "tif", "tiff"}
        fig.savefig(
            out,
            dpi=(dpi or 300) if raster else dpi,
            bbox_inches=bbox_inches,
            pad_inches=pad_inches,
            transparent=transparent,
        )
        saved.append(out)
    return saved[0] if len(saved) == 1 else saved


def dot_legend(
    ax,
    *,
    sizes: tuple[float, ...] | list[float] = (10, 50, 200),
    size_label: str = "",
    color_range: tuple[float, float] | None = None,
    cmap: str = "viridis",
    color_label: str = "",
    loc: str = "upper left",
    anchor_x: float = 1.04,
    anchor_y: float = 1.0,
    fontsize: float | None = None,
    frameon: bool = False,
    framealpha: float = 0.85,
):
    """Draw a size legend and an optional continuous colourbar next to ``ax``."""

    import numpy as np
    from matplotlib.lines import Line2D

    handles = [
        Line2D(
            [],
            [],
            marker="o",
            linestyle="none",
            markersize=max(2.0, float(np.sqrt(value)) * 0.75),
            markerfacecolor="#7A7A7A",
            markeredgecolor="none",
            label=f"{value:g}",
        )
        for value in sizes
    ]
    legend = ax.legend(
        handles=handles,
        title=size_label or None,
        loc=loc,
        bbox_to_anchor=(anchor_x, anchor_y),
        borderaxespad=0,
        handletextpad=0.5,
        labelspacing=0.85,
        frameon=frameon,
        facecolor="white",
        edgecolor="none",
        framealpha=framealpha,
        fontsize=fontsize,
    )
    if fontsize is not None and legend.get_title() is not None:
        legend.get_title().set_fontsize(fontsize)
    ax.add_artist(legend)
    if color_range is not None:
        from matplotlib.cm import ScalarMappable
        from matplotlib.colors import Normalize

        norm = Normalize(vmin=float(color_range[0]), vmax=float(color_range[1]))
        mapper = ScalarMappable(norm=norm, cmap=cmap)
        mapper.set_array([])
        cax = ax.inset_axes([anchor_x, 0.02, 0.03, 0.30])
        bar = ax.figure.colorbar(mapper, cax=cax)
        if color_label:
            bar.set_label(color_label, fontsize=fontsize)
        bar.ax.tick_params(labelsize=(fontsize or 6.5) - 0.5, width=0.5, length=2)
        bar.outline.set_linewidth(0.5)
    return ax


def signif_bracket(
    ax,
    x1: float,
    x2: float,
    y: float,
    *,
    h: float | None = None,
    text: str = "*",
    lw: float = 0.6,
    color: str = "#222222",
    fontsize: float = 6,
    text_offset: float | None = None,
):
    """Draw a compact significance bracket between two x positions."""

    low, high = ax.get_ylim()
    h = float(h) if h is not None else (high - low) * 0.03
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=lw, color=color, clip_on=False)
    offset = text_offset if text_offset is not None else 0.0
    ax.text(
        (x1 + x2) / 2,
        y + h + offset,
        text,
        ha="center",
        va="bottom",
        fontsize=fontsize,
        color=color,
    )
    return ax


def _require_plot():
    """Import pyplot and raise a consistent optional-dependency message."""

    return _plt()