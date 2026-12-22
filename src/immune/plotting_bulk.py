"""Publication-grade bulk repertoire, cohort and BCR plots."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from .bulk_cohort import sequence_logo_profile
from .theme import (
    ISOTYPE_COLORS,
    SEMANTIC_COLORS,
    _plt,
    clean_axes,
    group_colors,
    palette as resolve_palette,
    signif_bracket,
)


def _get_ax(ax=None, figsize=None):
    plt = _plt()
    if ax is None:
        _, ax = plt.subplots(figsize=figsize or (4.0, 3.0))
    return ax


def _significance_text(row: pd.Series) -> str:
    p = row.get("q_value", row.get("p_value"))
    test = str(row.get("test", "")).replace("mannwhitneyu", "MWU").replace("kruskal", "KW")
    if pd.isna(p):
        return ""
    if p < 1e-4:
        return f"{test}: p < 1e-4"
    return f"{test}: p = {p:.3g}"


# ---------------------------------------------------------------------------
# Ordination and diversity
# ---------------------------------------------------------------------------

def ordination(
    coords: pd.DataFrame,
    *,
    metadata: pd.DataFrame | None = None,
    hue: str | None = None,
    ellipse: bool = True,
    palette: str | list[str] = "npg",
    permanova: pd.DataFrame | pd.Series | dict | None = None,
    ax=None,
    title: str | None = None,
    point_size: float = 36,
    legend: bool = True,
    annotate_test: bool = True,
):
    """PCoA/PCA scatter with group colours, 95% ellipses and test annotation."""

    from matplotlib.patches import Ellipse
    from matplotlib.colors import to_rgba
    from scipy.stats import chi2

    ax = _get_ax(ax)
    frame = coords.copy()
    numeric = [column for column in frame.columns if pd.api.types.is_numeric_dtype(frame[column])]
    if len(numeric) < 2:
        raise ValueError("coords must contain at least two numeric ordination columns")
    x_col, y_col = numeric[:2]
    ratios = frame.attrs.get("explained_variance_ratio")
    xlabel = f"{x_col} ({ratios[0] * 100:.1f}%)" if ratios else x_col
    ylabel = f"{y_col} ({ratios[1] * 100:.1f}%)" if ratios and len(ratios) > 1 else y_col
    ids = frame.index.astype(str)
    x_values = frame[x_col].to_numpy(dtype=float)
    y_values = frame[y_col].to_numpy(dtype=float)
    hue_values = None
    if hue is not None:
        if isinstance(hue, str) and metadata is not None:
            meta = metadata.copy()
            if "sample_id" in meta.columns:
                meta = meta.set_index("sample_id")
            meta.index = meta.index.astype(str)
            if hue not in meta.columns:
                raise KeyError(hue)
            hue_values = pd.Series(meta[hue].reindex(ids).to_numpy(), index=range(len(ids)))
        else:
            values = hue if not isinstance(hue, str) else (
                frame[hue] if hue in frame.columns else None
            )
            if values is None:
                raise KeyError(hue)
            hue_values = pd.Series(list(values), index=range(len(ids)))
    if hue_values is not None:
        hue_values = hue_values.astype(str)
        groups = list(dict.fromkeys(hue_values))
        colors = group_colors(groups, palette)
    else:
        groups = ["all"]
        colors = {"all": resolve_palette(palette, 1)[0]}
        hue_values = pd.Series(["all"] * len(ids))
    for group in groups:
        mask = (hue_values == group).to_numpy()
        color = colors[group]
        ax.scatter(
            x_values[mask],
            y_values[mask],
            s=point_size,
            c=color,
            label=group,
            edgecolors="white",
            linewidths=0.4,
            zorder=3,
        )
        if ellipse and mask.sum() >= 3 and len(groups) > 1:
            points = np.column_stack([x_values[mask], y_values[mask]])
            covariance = np.cov(points, rowvar=False)
            if np.isfinite(covariance).all():
                eigenvalues, eigenvectors = np.linalg.eigh(covariance)
                order = eigenvalues.argsort()[::-1]
                eigenvalues, eigenvectors = eigenvalues[order], eigenvectors[:, order]
                angle = float(np.degrees(np.arctan2(eigenvectors[1, 0], eigenvectors[0, 0])))
                scale = float(np.sqrt(chi2.ppf(0.95, 2)))
                width = 2 * scale * float(np.sqrt(max(eigenvalues[0], 0)))
                height = 2 * scale * float(np.sqrt(max(eigenvalues[1], 0)))
                ax.add_patch(
                    Ellipse(
                        points.mean(axis=0),
                        width,
                        height,
                        angle=angle,
                        facecolor=to_rgba(color, 0.12),
                        edgecolor=color,
                        linewidth=0.8,
                        zorder=1,
                    )
                )
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    clean_axes(ax)
    if legend and hue_values.nunique() > 1:
        ax.legend(
            title=hue if isinstance(hue, str) else None,
            bbox_to_anchor=(1.02, 1.0),
            loc="upper left",
            frameon=False,
        )
    if annotate_test and permanova is not None:
        if isinstance(permanova, pd.DataFrame):
            row = permanova.iloc[0]
            r2 = row.get("r2")
            p_value = row.get("p_value")
            name = str(row.get("test", "PERMANOVA"))
        elif isinstance(permanova, pd.Series):
            r2 = permanova.get("r2")
            p_value = permanova.get("p_value", permanova.get("p-value"))
            name = str(permanova.get("test", "PERMANOVA"))
        else:
            r2 = permanova.get("r2")
            p_value = permanova.get("p_value")
            name = str(permanova.get("test", "PERMANOVA"))
        if p_value is not None and not pd.isna(p_value):
            text = f"{name} p = {float(p_value):.3g}"
            if r2 is not None and not pd.isna(r2):
                text = f"{name} R² = {float(r2):.2f}, p = {float(p_value):.3g}"
            ax.text(
                0.02,
                0.02,
                text,
                transform=ax.transAxes,
                fontsize=6.5,
                va="bottom",
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.72, "pad": 1.5},
            )
    if title:
        ax.set_title(title)
    return ax


def _boxplot_with_points(ax, values, groups, colors, *, rng_seed=0, point_size=10):
    rng = np.random.default_rng(rng_seed)
    series = pd.Series(np.asarray(values, dtype=float)).reset_index(drop=True)
    labels = pd.Series(groups).astype(str).reset_index(drop=True)
    order = list(dict.fromkeys(labels))
    positions = np.arange(1, len(order) + 1)
    for position, label in zip(positions, order, strict=True):
        color = colors.get(label, colors.get(str(label), "#4c72b0"))
        block = series[labels == label].to_numpy(dtype=float)
        block = block[np.isfinite(block)]
        if len(block) == 0:
            continue
        bp = ax.boxplot(
            [block],
            positions=[position],
            widths=0.55,
            patch_artist=True,
            showfliers=False,
            medianprops={"color": "#222222", "linewidth": 1.0},
            boxprops={"facecolor": color, "alpha": 0.28, "edgecolor": color, "linewidth": 0.8},
            whiskerprops={"color": color, "linewidth": 0.8},
            capprops={"color": color, "linewidth": 0.8},
        )
        _ = bp
        jitter = rng.uniform(-0.14, 0.14, size=len(block))
        ax.scatter(
            position + jitter,
            block,
            s=point_size,
            color=color,
            alpha=0.85,
            edgecolors="white",
            linewidths=0.3,
            zorder=3,
        )
    ax.set_xticks(positions)
    rotation = 30 if any(len(str(label)) > 6 for label in order) or len(order) > 4 else 0
    ha = "right" if rotation else "center"
    ax.set_xticklabels([str(label) for label in order], rotation=rotation, ha=ha)
    return ax


def diversity_box(
    data: pd.DataFrame,
    *,
    metric: str | None = None,
    metadata: pd.DataFrame | None = None,
    group: str | None = None,
    sample_col: str = "sample_id",
    value_col: str = "value",
    palette: str | list[str] = "npg",
    ax=None,
    show_points: bool = True,
    test: bool = True,
    paired_col: str | None = None,
    ylabel: str | None = None,
):
    """Box + jittered points of a diversity/feature metric across sample groups."""

    from .bulk_cohort import test_group_differences

    frame = data.copy()
    long_format = {"metric", value_col}.issubset(frame.columns)
    if not long_format:
        if metric is None:
            numeric = [
                column
                for column in frame.columns
                if column != sample_col and pd.api.types.is_numeric_dtype(frame[column])
            ]
            if len(numeric) == 1:
                metric = numeric[0]
            elif len(numeric) > 1:
                plt = _plt()
                fig, axes = plt.subplots(
                    1, len(numeric), figsize=(max(3.0, 2.2 * len(numeric)), 2.8), squeeze=False
                )
                for index, column in enumerate(numeric):
                    diversity_box(
                        frame,
                        metric=column,
                        metadata=metadata,
                        group=group,
                        sample_col=sample_col,
                        value_col=column,
                        palette=palette,
                        ax=axes[0, index],
                        show_points=show_points,
                        test=test,
                        paired_col=paired_col,
                        ylabel=column,
                    )
                return fig, axes[0]
            else:
                raise ValueError("No numeric metric column was found")
        if metric not in frame.columns:
            raise KeyError(metric)
        long = pd.DataFrame(
            {
                sample_col: frame[sample_col].astype(str),
                "metric": metric,
                value_col: pd.to_numeric(frame[metric], errors="coerce"),
            }
        )
        for extra in (group, paired_col):
            if metadata is None and extra and extra in frame.columns and extra not in long.columns:
                long[extra] = frame[extra].to_numpy()
    else:
        if metric is not None:
            frame = frame[frame["metric"].astype(str) == metric]
            if frame.empty:
                raise KeyError(f"No rows for metric {metric!r}")
        else:
            metric = str(frame["metric"].iloc[0])
        long = frame[[sample_col, "metric", value_col]].copy()
        long[sample_col] = long[sample_col].astype(str)
        long[value_col] = pd.to_numeric(long[value_col], errors="coerce")
    meta = None
    if metadata is not None:
        meta = metadata.copy()
        if sample_col not in meta.columns:
            meta = meta.rename_axis(sample_col).reset_index()
        meta[sample_col] = meta[sample_col].astype(str)
        keep = [sample_col, *([group] if group and group in meta.columns else []), *([paired_col] if paired_col and paired_col in meta.columns else [])]
        meta = meta[keep].drop_duplicates(sample_col)
        merged = long.merge(meta, on=sample_col, how="left")
    else:
        merged = long.copy()
        if group is not None and group not in merged.columns:
            raise KeyError(f"metadata with group column {group!r} is required")
    merged = merged.dropna(subset=[value_col])
    merged = merged.drop_duplicates(sample_col).set_index(sample_col)[
        [column for column in (group, *([paired_col] if paired_col else []), value_col) if column in merged.columns]
    ].reset_index()
    if group is None:
        group = sample_col if sample_col in merged.columns else None
    if group is None:
        raise ValueError("group must be supplied")
    ax = _get_ax(ax)
    groups = list(dict.fromkeys(merged[group].astype(str)))
    colors = group_colors(groups, palette)
    working = merged[merged[group].notna()].copy()
    working[group] = working[group].astype(str)
    _boxplot_with_points(ax, working[value_col], working[group], colors)
    ax.set_ylabel(ylabel or str(metric))
    ax.set_xlabel("")
    clean_axes(ax, grid=True)
    if test and len(groups) >= 2:
        test_meta = None
        if metadata is not None:
            test_meta = metadata.copy()
            if sample_col not in test_meta.columns:
                test_meta = test_meta.rename_axis(sample_col).reset_index()
            test_meta[sample_col] = test_meta[sample_col].astype(str)
        else:
            test_meta = merged[[sample_col, group, *([paired_col] if paired_col else [])]].drop_duplicates(sample_col)
        try:
            result = test_group_differences(
                long,
                test_meta,
                group=group,
                metric=metric,
                sample_col=sample_col,
                value_col=value_col,
                paired_col=paired_col,
            )
        except Exception:  # pragma: no cover - plotting should not fail on stats
            result = pd.DataFrame()
        if not result.empty:
            row = result.iloc[0]
            if len(groups) == 2 and row.get("test") in {"mannwhitneyu", "wilcoxon"}:
                y_max = float(np.nanmax(working[value_col]))
                y_min = float(np.nanmin(working[value_col]))
                span = (y_max - y_min) or abs(y_max) or 1.0
                signif_bracket(ax, 1, 2, y_max + span * 0.08, text=_significance_text(row))
                ax.set_ylim(y_min - span * 0.08, y_max + span * 0.25)
            else:
                text = _significance_text(row)
                if text:
                    ax.text(0.98, 0.98, text, transform=ax.transAxes, ha="right", va="top", fontsize=6.5)
    return ax


# ---------------------------------------------------------------------------
# V-J pairing heatmaps and chord diagrams
# ---------------------------------------------------------------------------

def _pairing_matrix(pairing: pd.DataFrame, sample_id: str | None) -> pd.DataFrame:
    frame = pairing.copy()
    if not isinstance(frame.columns, pd.MultiIndex):
        raise ValueError("pairing must be the wide output of tl.vj_pairing (MultiIndex columns)")
    if sample_id is not None:
        if str(sample_id) not in frame.index.astype(str):
            raise KeyError(sample_id)
        row = frame.loc[frame.index.astype(str) == str(sample_id)].iloc[0]
        series = pd.Series(row.to_numpy(dtype=float), index=frame.columns)
    elif len(frame) == 1:
        series = pd.Series(frame.iloc[0].to_numpy(dtype=float), index=frame.columns)
    else:
        values = frame.to_numpy(dtype=float)
        totals = values.sum(axis=1, keepdims=True)
        normalized = np.divide(values, totals, out=np.zeros_like(values), where=totals > 0)
        series = pd.Series(normalized.mean(axis=0), index=frame.columns)
    series.index = pd.MultiIndex.from_tuples(
        [(str(v), str(j)) for v, j in series.index], names=["v_gene", "j_gene"]
    )
    return series


def vj_heatmap(
    pairing: pd.DataFrame,
    *,
    sample_id: str | None = None,
    normalize: str | None = "row",
    top_n: int = 25,
    cmap: str = "magma",
    cluster: bool = False,
    ax=None,
    value_label: str = "Pair usage",
    figsize=None,
):
    """V-J pairing heatmap (row-normalized conditional pairing preference)."""

    series = _pairing_matrix(pairing, sample_id)
    matrix = series.unstack(fill_value=0.0)
    matrix = matrix.loc[matrix.sum(axis=1).sort_values(ascending=False).index]
    matrix = matrix[matrix.sum(axis=0).sort_values(ascending=False).index]
    if top_n is not None:
        matrix = matrix.iloc[: int(top_n), : int(top_n)]
    if normalize == "row":
        rows = matrix.sum(axis=1).replace(0, np.nan)
        matrix = matrix.div(rows, axis=0).fillna(0.0)
        value_label = "Row-normalized pairing"
    elif normalize == "col":
        cols = matrix.sum(axis=0).replace(0, np.nan)
        matrix = matrix.div(cols, axis=1).fillna(0.0)
        value_label = "Column-normalized pairing"
    if cluster and matrix.shape[0] >= 3:
        try:
            from scipy.cluster.hierarchy import leaves_list, linkage
            from scipy.spatial.distance import pdist

            if matrix.shape[0] > 1:
                matrix = matrix.iloc[leaves_list(linkage(pdist(matrix.to_numpy()), method="average")), :]
            if matrix.shape[1] > 1:
                matrix = matrix.iloc[:, leaves_list(linkage(pdist(matrix.to_numpy().T), method="average"))]
        except Exception:  # pragma: no cover - clustering is optional
            pass
    ax = _get_ax(
        ax,
        figsize=figsize
        or (max(3.0, 0.24 * matrix.shape[1] + 1.4), max(2.4, 0.28 * matrix.shape[0] + 1.2)),
    )
    image = ax.imshow(matrix.to_numpy(dtype=float), aspect="auto", cmap=cmap, interpolation="nearest")
    ax.set_xticks(np.arange(matrix.shape[1]))
    ax.set_xticklabels(matrix.columns, rotation=60, ha="right", fontsize=5.5)
    ax.set_yticks(np.arange(matrix.shape[0]))
    ax.set_yticklabels(matrix.index, fontsize=5.5)
    ax.set_xlabel("J gene")
    ax.set_ylabel("V gene")
    bar = ax.figure.colorbar(image, ax=ax, fraction=0.035, pad=0.02)
    bar.set_label(value_label, fontsize=6.5)
    bar.ax.tick_params(labelsize=5.5, width=0.5, length=2)
    bar.outline.set_linewidth(0.5)
    clean_axes(ax)
    return ax


def _chord_bezier(start_xy, end_xy, n=40):
    p0 = np.asarray(start_xy, dtype=float)
    p1 = np.asarray(end_xy, dtype=float)
    control = np.zeros(2)
    t = np.linspace(0.0, 1.0, n)[:, None]
    return (1 - t) ** 2 * p0 + 2 * (1 - t) * t * control + t**2 * p1


def vj_chord(
    pairing: pd.DataFrame,
    *,
    sample_id: str | None = None,
    top_n: int = 12,
    palette: str | list[str] = "npg",
    ax=None,
    title: str | None = None,
    figsize=None,
):
    """Chord/circos diagram linking V genes (left semicircle) to J genes (right)."""

    from matplotlib.patches import Polygon, Wedge

    plt = _plt()
    series = _pairing_matrix(pairing, sample_id)
    matrix = series.unstack(fill_value=0.0)
    matrix = matrix.loc[matrix.sum(axis=1).sort_values(ascending=False).index]
    matrix = matrix[matrix.sum(axis=0).sort_values(ascending=False).index]
    matrix = matrix.iloc[: int(top_n), : int(top_n)]
    total = float(matrix.to_numpy().sum())
    if total <= 0:
        raise ValueError("No positive V-J pairing weights are available")
    matrix = matrix / total
    if ax is None:
        fig = plt.figure(figsize=figsize or (4.2, 4.2))
        ax = fig.add_subplot(111)
    ax.set_aspect("equal")
    v_genes = list(matrix.index)
    j_genes = list(matrix.columns)
    v_colors = group_colors(v_genes, palette)
    v_totals = matrix.sum(axis=1)
    j_totals = matrix.sum(axis=0)
    gap = 0.02
    # V genes occupy [0, pi] counterclockwise; J genes occupy [pi, 2pi].
    v_start = 0.0
    v_arcs: dict[str, tuple[float, float]] = {}
    for gene, weight in v_totals.items():
        span = np.pi * float(weight)
        v_arcs[gene] = (v_start, v_start + span)
        v_start += span
    j_start = np.pi
    j_arcs: dict[str, tuple[float, float]] = {}
    for gene, weight in j_totals.items():
        span = np.pi * float(weight)
        j_arcs[gene] = (j_start, j_start + span)
        j_start += span
    radius = 1.0
    ring_width = 0.07
    for gene, (start, end) in v_arcs.items():
        ax.add_patch(
            Wedge(
                (0, 0),
                radius,
                np.degrees(start) + 1,
                np.degrees(end) - 1,
                width=ring_width,
                facecolor=v_colors[gene],
                edgecolor="white",
                linewidth=0.4,
            )
        )
        middle = (start + end) / 2
        ax.text(
            1.09 * np.cos(middle),
            1.09 * np.sin(middle),
            gene,
            ha="center",
            va="center",
            fontsize=5.5,
            rotation=np.degrees(middle) - 90 if middle > np.pi / 2 else np.degrees(middle),
            rotation_mode="anchor",
        )
    j_colors = group_colors(j_genes, palette)
    for gene, (start, end) in j_arcs.items():
        ax.add_patch(
            Wedge(
                (0, 0),
                radius,
                np.degrees(start) + 1,
                np.degrees(end) - 1,
                width=ring_width,
                facecolor=j_colors[gene],
                edgecolor="white",
                linewidth=0.4,
            )
        )
        middle = (start + end) / 2
        ax.text(
            1.09 * np.cos(middle),
            1.09 * np.sin(middle),
            gene,
            ha="center",
            va="center",
            fontsize=5.5,
            rotation=np.degrees(middle) - 270,
            rotation_mode="anchor",
        )
    v_cursor = {gene: start for gene, (start, _) in v_arcs.items()}
    j_cursor = {gene: start for gene, (start, _) in j_arcs.items()}
    for v_gene in v_genes:
        for j_gene in j_genes:
            weight = float(matrix.loc[v_gene, j_gene])
            if weight <= 0:
                continue
            v0 = v_cursor[v_gene]
            v1 = v0 + np.pi * weight
            v_cursor[v_gene] = v1
            j0 = j_cursor[j_gene]
            j1 = j0 + np.pi * weight
            j_cursor[j_gene] = j1
            color = v_colors[v_gene]
            # V arc segment (inner edge), bezier to J arc segment, back.
            inner = radius - ring_width
            v_points = np.column_stack(
                [inner * np.cos(np.linspace(v0, v1, 12)), inner * np.sin(np.linspace(v0, v1, 12))]
            )
            j_points = np.column_stack(
                [inner * np.cos(np.linspace(j0, j1, 12)), inner * np.sin(np.linspace(j0, j1, 12))]
            )
            forward = _chord_bezier(v_points[-1], j_points[0])
            backward = _chord_bezier(j_points[-1], v_points[0])
            polygon = np.vstack([v_points, forward, j_points, backward])
            ax.add_patch(
                Polygon(polygon, closed=True, facecolor=color, alpha=0.35, edgecolor="none")
            )
    ax.set_xlim(-1.3, 1.3)
    ax.set_ylim(-1.3, 1.3)
    ax.axis("off")
    if title:
        ax.set_title(title)
    return ax


# ---------------------------------------------------------------------------
# UpSet plot for shared clonotypes
# ---------------------------------------------------------------------------

def upset(
    combinations: pd.DataFrame,
    *,
    top_n: int = 25,
    palette: str | list[str] = "npg",
    color: str = "#3C5488",
    figsize=None,
    show_counts: bool = True,
    value_col: str | None = None,
):
    """UpSet plot of exact sample combinations sharing clonotypes.

    Input is the tidy table from :func:`immune.tl.public_combination` or
    :func:`immune.sc_repertoire.clone_sharing_combinations`. Returns a Figure.
    """

    from matplotlib.gridspec import GridSpec

    plt = _plt()
    frame = combinations.copy()
    if "samples" not in frame.columns:
        if "sample_combination" not in frame.columns:
            raise KeyError("combinations must contain 'samples' or 'sample_combination'")
        frame["samples"] = frame["sample_combination"].map(lambda value: tuple(str(value).split(";")))
    if value_col is None:
        for candidate in ("n_clonotypes", "n_queries", "n_matches", "n_cells"):
            if candidate in frame.columns:
                value_col = candidate
                break
    if value_col is None:
        raise KeyError("combinations needs a numeric value column (e.g. n_clonotypes)")
    frame = (
        frame.assign(**{"samples": frame["samples"].map(lambda value: tuple(sorted(set(value))))})
        .sort_values(value_col, ascending=False)
        .head(int(top_n))
        .reset_index(drop=True)
    )
    samples = sorted({sample for combo in frame["samples"] for sample in combo})
    set_sizes = {
        sample: float(frame.loc[frame["samples"].map(lambda combo: sample in combo), value_col].sum())
        for sample in samples
    }
    samples = sorted(samples, key=lambda sample: (-set_sizes[sample], str(sample)))
    membership = np.array([[sample in combo for combo in frame["samples"]] for sample in samples])
    n_rows, n_cols = membership.shape
    if n_rows == 0 or n_cols == 0:
        raise ValueError("No combinations to plot")
    width = figsize[0] if figsize else max(3.2, 0.26 * n_cols + 1.8)
    height = figsize[1] if figsize else max(2.2, 0.28 * n_rows + 1.3)
    fig = plt.figure(figsize=(width, height))
    grid = GridSpec(
        2,
        2,
        width_ratios=[0.22, 0.78],
        height_ratios=[0.28, 0.72],
        hspace=0.06,
        wspace=0.06,
        figure=fig,
    )
    top_ax = fig.add_subplot(grid[0, 1])
    matrix_ax = fig.add_subplot(grid[1, 1])
    set_ax = fig.add_subplot(grid[1, 0], sharey=matrix_ax)
    # Top bars
    values = frame[value_col].to_numpy(dtype=float)
    top_ax.bar(np.arange(n_cols), values, color=color, width=0.68, linewidth=0)
    if show_counts:
        for index, value in enumerate(values):
            top_ax.text(index, value, f"{value:g}", ha="center", va="bottom", fontsize=5.5)
    top_ax.set_xlim(-0.6, n_cols - 0.4)
    top_ax.tick_params(axis="x", bottom=False, labelbottom=False)
    top_ax.tick_params(axis="y", labelsize=5.5, width=0.5, length=2)
    top_ax.set_ylabel("Clonotypes")
    clean_axes(top_ax)
    # Matrix
    y_positions = np.arange(n_rows)
    for column in range(n_cols):
        active = np.where(membership[:, column])[0]
        if len(active) > 1:
            matrix_ax.plot(
                [column, column], [active.min(), active.max()], color="#4D4D4D", linewidth=0.9, zorder=1
            )
    for row in range(n_rows):
        active_columns = membership[row]
        matrix_ax.scatter(
            np.arange(n_cols)[~active_columns],
            np.full(int((~active_columns).sum()), y_positions[row]),
            s=10,
            color="#E3E3E3",
            zorder=2,
        )
        matrix_ax.scatter(
            np.arange(n_cols)[active_columns],
            np.full(int(active_columns.sum()), y_positions[row]),
            s=26,
            color=color,
            zorder=3,
        )
    matrix_ax.set_xlim(-0.6, n_cols - 0.4)
    matrix_ax.set_ylim(n_rows - 0.5, -0.5)
    matrix_ax.set_xticks([])
    matrix_ax.set_yticks(y_positions)
    matrix_ax.set_yticklabels(samples, fontsize=5.5)
    matrix_ax.tick_params(axis="y", length=0)
    for spine in matrix_ax.spines.values():
        spine.set_visible(False)
    # Set size bars
    size_colors = group_colors(samples, palette)
    for row, sample in enumerate(samples):
        set_ax.barh(y_positions[row], set_sizes[sample], color=size_colors[sample], height=0.6, linewidth=0)
    set_ax.invert_xaxis()
    set_ax.tick_params(axis="y", left=False, labelleft=False)
    set_ax.tick_params(axis="x", labelsize=5.5, width=0.5, length=2)
    set_ax.set_xlabel("Set size", fontsize=6)
    clean_axes(set_ax)
    return fig


# ---------------------------------------------------------------------------
# Rarefaction, differential abundance volcano / MA
# ---------------------------------------------------------------------------

def rarefaction(
    data: pd.DataFrame,
    *,
    hue: str | None = None,
    metadata: pd.DataFrame | None = None,
    palette: str | list[str] = "npg",
    ax=None,
    show_ci: bool = True,
    x_col: str = "depth",
    y_col: str = "mean",
):
    """Rarefaction curves with 95% CI ribbons."""

    frame = data.copy()
    if y_col not in frame.columns:
        raise KeyError(y_col)
    if hue is not None and metadata is not None:
        meta = metadata.copy()
        if "sample_id" not in meta.columns:
            meta = meta.rename_axis("sample_id").reset_index()
        meta["sample_id"] = meta["sample_id"].astype(str)
        if hue not in meta.columns:
            raise KeyError(hue)
        frame["sample_id"] = frame["sample_id"].astype(str)
        frame = frame.merge(meta[["sample_id", hue]], on="sample_id", how="left")
        group_col = hue
    else:
        group_col = "sample_id"
    ax = _get_ax(ax)
    groups = list(dict.fromkeys(frame[group_col].astype(str)))
    colors = group_colors(groups, palette)
    for group in groups:
        block = frame[frame[group_col].astype(str) == group].sort_values(x_col)
        color = colors[group]
        ax.plot(block[x_col], block[y_col], label=str(group), color=color, lw=0.9)
        if show_ci and {"lower", "upper"}.issubset(block.columns):
            ax.fill_between(block[x_col], block["lower"], block["upper"], color=color, alpha=0.16, linewidth=0)
    ax.set_xlabel("Sequencing depth")
    ax.set_ylabel(y_col.capitalize())
    clean_axes(ax, grid=True)
    if len(groups) > 1:
        ax.legend(frameon=False, bbox_to_anchor=(1.02, 1.0), loc="upper left")
    return ax


def _find_column(frame: pd.DataFrame, preferred: list[str], required: bool = True) -> str | None:
    for column in preferred:
        if column in frame.columns:
            return column
    if required:
        raise KeyError(f"None of the expected columns were found: {preferred}")
    return None


def _volcano_columns(results, log2fc_col, padj_col, p_col):
    log2fc_col = log2fc_col or _find_column(
        results, ["log2FoldChange", "log2_fold_change", "logFC", "log2fc"]
    )
    padj_col = padj_col or _find_column(results, ["padj", "q_value", "fdr", "adj_p_value"], required=False)
    p_col = p_col or _find_column(results, ["pvalue", "p_value", "p"], required=False)
    if padj_col is None and p_col is None:
        raise KeyError("Results need a padj/q_value or pvalue column")
    return log2fc_col, padj_col, p_col


def _significance_classes(log2fc, padj, lfc_threshold, padj_threshold):
    up = (log2fc >= lfc_threshold) & (padj < padj_threshold)
    down = (log2fc <= -lfc_threshold) & (padj < padj_threshold)
    return up, down


def volcano(
    results: pd.DataFrame,
    *,
    log2fc_col: str | None = None,
    padj_col: str | None = None,
    p_col: str | None = None,
    lfc_threshold: float = 1.0,
    padj_threshold: float = 0.05,
    label_col: str | None = "clone_id",
    top_n: int = 8,
    palette: str | list[str] | None = None,
    ax=None,
    title: str | None = None,
):
    """Volcano plot of clonotype differential abundance (PyDESeq2 results)."""

    frame = results.copy()
    log2fc_col, padj_col, p_col = _volcano_columns(frame, log2fc_col, padj_col, p_col)
    padj = pd.to_numeric(frame[padj_col], errors="coerce") if padj_col else pd.to_numeric(
        frame[p_col], errors="coerce"
    )
    log2fc = pd.to_numeric(frame[log2fc_col], errors="coerce")
    valid = log2fc.notna() & padj.notna() & (padj > 0)
    frame = frame.loc[valid].copy()
    log2fc = log2fc[valid]
    padj = padj[valid]
    y_values = -np.log10(np.clip(padj.to_numpy(dtype=float), 1e-300, 1.0))
    up, down = _significance_classes(log2fc, padj, lfc_threshold, padj_threshold)
    colors = {
        "up": SEMANTIC_COLORS["up"],
        "down": SEMANTIC_COLORS["down"],
        "ns": SEMANTIC_COLORS["ns"],
    }
    ax = _get_ax(ax)
    groups = np.where(up, "up", np.where(down, "down", "ns"))
    for label in ("ns", "down", "up"):
        mask = groups == label
        if mask.any():
            ax.scatter(
                log2fc.to_numpy()[mask],
                y_values[mask],
                s=14 if label == "ns" else 22,
                c=colors[label],
                alpha=0.55 if label == "ns" else 0.9,
                edgecolors="none",
                label=f"{label} ({int(mask.sum())})",
                zorder=2 if label == "ns" else 3,
            )
    ax.axhline(-np.log10(padj_threshold), color="#999999", lw=0.5, ls="--", zorder=1)
    ax.axvline(lfc_threshold, color="#999999", lw=0.5, ls="--", zorder=1)
    ax.axvline(-lfc_threshold, color="#999999", lw=0.5, ls="--", zorder=1)
    ax.axvline(0, color="#CCCCCC", lw=0.4, zorder=1)
    if label_col and label_col in frame.columns and top_n > 0:
        significant = frame.assign(_y=y_values, _dir=groups)
        significant = significant[significant["_dir"] != "ns"]
        if not significant.empty:
            significant = significant.sort_values("_y", ascending=False).head(int(top_n))
            for _, row in significant.iterrows():
                ax.annotate(
                    str(row[label_col]),
                    (float(row[log2fc_col]), float(row["_y"])),
                    xytext=(3, 2),
                    textcoords="offset points",
                    fontsize=5.2,
                    color="#333333",
                )
    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("-log10 adjusted p")
    clean_axes(ax)
    ax.legend(title=None, frameon=False, loc="upper right")
    if title:
        ax.set_title(title)
    return ax


def ma_plot(
    results: pd.DataFrame,
    *,
    base_mean_col: str | None = None,
    log2fc_col: str | None = None,
    padj_col: str | None = None,
    p_col: str | None = None,
    lfc_threshold: float = 1.0,
    padj_threshold: float = 0.05,
    ax=None,
    title: str | None = None,
):
    """MA plot (log10 mean count vs log2 fold change) of differential abundance."""

    frame = results.copy()
    base_mean_col = base_mean_col or _find_column(
        frame, ["baseMean", "base_mean", "mean_count", "mean_normalized_count"]
    )
    log2fc_col, padj_col, p_col = _volcano_columns(frame, log2fc_col, padj_col, p_col)
    padj = pd.to_numeric(frame[padj_col], errors="coerce") if padj_col else pd.to_numeric(
        frame[p_col], errors="coerce"
    )
    base_mean = pd.to_numeric(frame[base_mean_col], errors="coerce")
    log2fc = pd.to_numeric(frame[log2fc_col], errors="coerce")
    valid = base_mean.notna() & log2fc.notna() & padj.notna()
    frame = frame.loc[valid]
    base_mean, log2fc, padj = base_mean[valid], log2fc[valid], padj[valid]
    up, down = _significance_classes(log2fc, padj, lfc_threshold, padj_threshold)
    groups = np.where(up, "up", np.where(down, "down", "ns"))
    ax = _get_ax(ax)
    x_values = np.log10(base_mean.to_numpy(dtype=float) + 1.0)
    for label in ("ns", "down", "up"):
        mask = groups == label
        if mask.any():
            ax.scatter(
                x_values[mask],
                log2fc.to_numpy(dtype=float)[mask],
                s=14 if label == "ns" else 22,
                c=SEMANTIC_COLORS[label],
                alpha=0.55 if label == "ns" else 0.9,
                edgecolors="none",
                label=f"{label} ({int(mask.sum())})",
            )
    ax.axhline(0, color="#CCCCCC", lw=0.5, zorder=1)
    ax.axhline(lfc_threshold, color="#999999", lw=0.5, ls="--", zorder=1)
    ax.axhline(-lfc_threshold, color="#999999", lw=0.5, ls="--", zorder=1)
    ax.set_xlabel("log10(mean count + 1)")
    ax.set_ylabel("log2 fold change")
    clean_axes(ax, grid=True)
    ax.legend(frameon=False, loc="upper right")
    if title:
        ax.set_title(title)
    return ax


# ---------------------------------------------------------------------------
# Overlap heatmap, cluster summary, sequence logo, AA properties
# ---------------------------------------------------------------------------

def overlap_heatmap(
    matrix: pd.DataFrame,
    *,
    annotations: pd.DataFrame | None = None,
    cluster: bool = False,
    cmap: str = "magma",
    ax=None,
    annotate_values: bool | None = None,
    cbar_label: str = "Similarity",
    palette: str | list[str] = "npg",
    figsize=None,
    vmin: float | None = None,
    vmax: float | None = None,
):
    """Sample-by-sample overlap/similarity heatmap with optional annotation bars."""

    frame = matrix.copy()
    frame.index = frame.index.astype(str)
    frame.columns = frame.columns.astype(str)
    if cluster and frame.shape[0] >= 3:
        try:
            from scipy.cluster.hierarchy import leaves_list, linkage
            from scipy.spatial.distance import squareform

            values = frame.to_numpy(dtype=float)
            distances = 1.0 - values
            np.fill_diagonal(distances, 0.0)
            condensed = squareform(np.clip(distances, 0, None), checks=False)
            order = leaves_list(linkage(condensed, method="average"))
            frame = frame.iloc[order, order]
        except Exception:  # pragma: no cover - clustering optional
            pass
    ax = _get_ax(ax, figsize=figsize or (3.6, 3.0))
    image = ax.imshow(
        frame.to_numpy(dtype=float),
        cmap=cmap,
        vmin=vmin if vmin is not None else float(np.nanmin(frame.to_numpy())),
        vmax=vmax if vmax is not None else float(np.nanmax(frame.to_numpy())),
        interpolation="nearest",
    )
    ax.set_xticks(np.arange(frame.shape[1]))
    ax.set_xticklabels(frame.columns, rotation=45, ha="right", fontsize=5.5)
    ax.set_yticks(np.arange(frame.shape[0]))
    ax.set_yticklabels(frame.index, fontsize=5.5)
    if annotate_values is None:
        annotate_values = frame.shape[0] <= 10
    if annotate_values:
        threshold = (np.nanmin(frame.to_numpy()) + np.nanmax(frame.to_numpy())) / 2
        for row in range(frame.shape[0]):
            for column in range(frame.shape[1]):
                value = frame.iloc[row, column]
                ax.text(
                    column,
                    row,
                    f"{value:.2f}",
                    ha="center",
                    va="center",
                    fontsize=5.0,
                    color="white" if value < threshold else "#222222",
                )
    bar = ax.figure.colorbar(image, ax=ax, fraction=0.045, pad=0.03)
    bar.set_label(cbar_label, fontsize=6.5)
    bar.ax.tick_params(labelsize=5.5, width=0.5, length=2)
    bar.outline.set_linewidth(0.5)
    clean_axes(ax)
    if annotations is not None and not annotations.empty:
        meta = annotations.copy()
        meta.index = meta.index.astype(str)
        meta = meta.reindex(frame.index)
        for index, column in enumerate(meta.columns):
            values = meta[column].astype(str)
            categories = list(dict.fromkeys(values))
            color_map = group_colors(categories, palette)
            codes = [[list(categories).index(value) for value in values]]
            strip = ax.inset_axes([0, 1.02 + index * 0.055, 1, 0.045])
            from matplotlib.colors import ListedColormap

            strip.imshow(
                codes,
                aspect="auto",
                cmap=ListedColormap([color_map[category] for category in categories]),
                interpolation="nearest",
            )
            strip.set_xticks([])
            strip.set_yticks([])
            for spine in strip.spines.values():
                spine.set_visible(False)
            strip.text(-0.01, 0.5, str(column), transform=strip.transAxes, ha="right", va="center", fontsize=5.5)
    return ax


def clone_cluster_summary(
    clusters: pd.DataFrame,
    *,
    top_n: int = 10,
    ax=None,
    palette: str | list[str] = "npg",
    value: str = "cluster_total_count",
):
    """Bar summary of the largest CDR3 similarity clusters (representative sequences)."""

    if "cluster_id" not in clusters.columns:
        raise KeyError("clusters must be the output of tl.cluster_cdr3")
    summary = (
        clusters.groupby("cluster_id", observed=True)
        .agg(
            cluster_size=("cluster_size", "max"),
            cluster_total_count=("cluster_total_count", "max"),
            representative=("representative", "first"),
        )
        .reset_index()
        .sort_values("cluster_total_count", ascending=False)
        .head(int(top_n))
    )
    if value not in summary.columns:
        raise KeyError(value)
    ax = _get_ax(ax, figsize=(3.6, max(1.8, 0.26 * len(summary) + 1.0)))
    colors = resolve_palette(palette, len(summary))
    y_positions = np.arange(len(summary))
    ax.barh(y_positions, summary[value].to_numpy(dtype=float), color=colors, height=0.65, linewidth=0)
    ax.set_yticks(y_positions)
    ax.set_yticklabels(summary["representative"].astype(str), fontsize=5.5)
    ax.invert_yaxis()
    for row, item in enumerate(summary.itertuples(index=False)):
        ax.text(
            float(getattr(item, value)),
            row,
            f" {int(item.cluster_size)} clones",
            va="center",
            fontsize=5.5,
        )
    ax.set_xlabel("Total clonotype count")
    ax.set_ylabel("Cluster representative CDR3")
    clean_axes(ax, grid=True, grid_axis="x")
    return ax


_AA_COLORS = {
    "D": "#E64B35", "E": "#E64B35",
    "K": "#3C5488", "R": "#3C5488", "H": "#8491B4",
    "S": "#00A087", "T": "#00A087", "N": "#00A087", "Q": "#00A087",
    "Y": "#91D1C2", "C": "#91D1C2",
    "G": "#7E6148", "P": "#7E6148",
    "A": "#F39B7F", "V": "#F39B7F", "L": "#F39B7F", "I": "#F39B7F", "M": "#F39B7F",
    "W": "#B09C85", "F": "#B09C85",
}


def seqlogo(
    profile,
    *,
    weights=None,
    ax=None,
    title: str | None = None,
    ylabel: str = "Bits",
    color_scheme: dict[str, str] | None = None,
    sequence_col: str | None = None,
):
    """Sequence logo drawn natively with Matplotlib (information content in bits).

    Each letter is rendered as a vector glyph (``TextPath``) fitted exactly into
    its column-width × stack-height box, so letters can never overflow the axes.
    """

    from matplotlib.font_manager import FontProperties
    from matplotlib.patches import PathPatch
    from matplotlib.textpath import TextPath
    from matplotlib.transforms import Affine2D

    if isinstance(profile, pd.DataFrame) and "information" in profile.columns:
        table = profile.copy()
    else:
        table = sequence_logo_profile(profile, weights=weights, sequence_col=sequence_col)
    information = table["information"].to_numpy(dtype=float)
    letters = [column for column in table.columns if column not in {"position", "information"}]
    frequencies = table[letters].to_numpy(dtype=float)
    length = len(table)
    ax = _get_ax(ax, figsize=(max(2.6, 0.30 * length + 0.9), 1.9))
    scheme = {**_AA_COLORS, **(color_scheme or {})}
    top = max(float(np.nanmax(information)) if length else 1.0, 0.5) * 1.08
    ax.set_xlim(0.5, length + 0.5)
    ax.set_ylim(0, top)
    font = FontProperties(family="DejaVu Sans", weight="bold")
    column_width = 0.86
    for position in range(length):
        ic = float(information[position])
        if ic <= 0:
            continue
        fractions = frequencies[position]
        order = np.argsort(fractions)
        cumulative = 0.0
        for index in order:
            fraction = float(fractions[index])
            if fraction <= 0:
                continue
            height = ic * fraction
            symbol = str(letters[index])[:1]
            color = scheme.get(symbol, scheme.get(str(letters[index]), "#444444"))
            glyph = TextPath((0, 0), symbol, size=1.0, prop=font)
            bbox = glyph.get_extents()
            if bbox.width <= 0 or bbox.height <= 0:
                cumulative += height
                continue
            target_height = height * 0.97
            transform = (
                Affine2D()
                .translate(-bbox.x0, -bbox.y0)
                .scale(column_width / bbox.width, target_height / bbox.height)
                .translate(position + 1 - column_width / 2.0, cumulative + height * 0.015)
            )
            patch = PathPatch(
                glyph.transformed(transform),
                facecolor=color,
                edgecolor="none",
                linewidth=0,
                clip_on=True,
                zorder=3,
            )
            ax.add_patch(patch)
            cumulative += height
    ax.set_xticks(np.arange(1, length + 1))
    ax.set_xticklabels([str(value) for value in table["position"]] if "position" in table.columns else [str(i + 1) for i in range(length)], fontsize=5.5)
    ax.set_xlabel("CDR3 position")
    ax.set_ylabel(ylabel)
    ax.tick_params(axis="y", labelsize=5.5)
    clean_axes(ax)
    if title:
        ax.set_title(title)
    return ax


def aa_properties(
    profile: pd.DataFrame,
    *,
    properties: list[str] | None = None,
    palette: str | list[str] = "npg",
    ax=None,
    ncols: int = 4,
):
    """Faceted per-sample CDR3 physicochemical property bars."""

    plt = _plt()
    frame = profile.copy()
    if properties is None:
        properties = [
            column
            for column in frame.columns
            if column != "sample_id" and pd.api.types.is_numeric_dtype(frame[column])
        ]
    if not properties:
        raise ValueError("No numeric property columns were found")
    if ax is not None or len(properties) == 1:
        ax = _get_ax(ax)
        _property_panel(ax, frame, properties[0], palette)
        if len(properties) == 1 or ax is not None:
            return ax
    ncols = int(min(max(ncols, 1), len(properties)))
    nrows = int(np.ceil(len(properties) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(2.0 * ncols, 1.9 * nrows), squeeze=False)
    for index, name in enumerate(properties):
        target = axes[index // ncols, index % ncols]
        _property_panel(target, frame, name, palette)
    for index in range(len(properties), nrows * ncols):
        axes[index // ncols, index % ncols].axis("off")
    fig.tight_layout()
    return fig, axes.ravel()[: len(properties)]


def _property_panel(ax, frame: pd.DataFrame, name: str, palette):
    if name not in frame.columns:
        raise KeyError(name)
    samples = frame["sample_id"].astype(str).tolist()
    colors = group_colors(samples, palette)
    values = pd.to_numeric(frame[name], errors="coerce").to_numpy(dtype=float)
    positions = np.arange(len(samples))
    ax.bar(positions, values, color=[colors[sample] for sample in samples], width=0.7, linewidth=0)
    ax.set_xticks(positions)
    ax.set_xticklabels(samples, rotation=45, ha="right", fontsize=5.0)
    ax.set_title(name.replace("_", " "))
    ax.tick_params(axis="y", labelsize=5.5)
    clean_axes(ax)
    return ax


# ---------------------------------------------------------------------------
# Alluvial / Sankey flows
# ---------------------------------------------------------------------------

def _ribbon(ax, x0: float, top0: float, bottom0: float, x1: float, top1: float, bottom1: float, color, alpha: float = 0.35):
    t = np.linspace(0.0, 1.0, 60)
    c1 = x0 + (x1 - x0) * 0.42
    c2 = x0 + (x1 - x0) * 0.58
    x_values = (1 - t) ** 3 * x0 + 3 * (1 - t) ** 2 * t * c1 + 3 * (1 - t) * t**2 * c2 + t**3 * x1
    top = (1 - t) ** 3 * top0 + 3 * (1 - t) ** 2 * t * top0 + 3 * (1 - t) * t**2 * top1 + t**3 * top1
    bottom = (1 - t) ** 3 * bottom0 + 3 * (1 - t) ** 2 * t * bottom0 + 3 * (1 - t) * t**2 * bottom1 + t**3 * bottom1
    ax.fill(
        np.concatenate([x_values, x_values[::-1]]),
        np.concatenate([top, bottom[::-1]]),
        color=color,
        alpha=alpha,
        linewidth=0,
    )


def alluvial(
    data: pd.DataFrame,
    *,
    stage_col: str = "sample_id",
    clone_col: str = "clone_id",
    category_col: str = "bin",
    weight_col: str = "count",
    stage_order: list[str] | None = None,
    category_order: list[str] | None = None,
    palette: str | list[str] = "npg",
    ax=None,
    alpha: float = 0.35,
):
    """Alluvial/Sankey diagram of clone abundance-class transitions across stages."""

    frame = data.copy()
    for column in (stage_col, clone_col, category_col, weight_col):
        if column not in frame.columns:
            raise KeyError(column)
    frame[stage_col] = frame[stage_col].astype(str)
    frame[clone_col] = frame[clone_col].astype(str)
    frame[category_col] = frame[category_col].astype(str)
    stages = (
        [str(stage) for stage in stage_order]
        if stage_order is not None
        else list(dict.fromkeys(frame[stage_col]))
    )
    if len(stages) < 2:
        raise ValueError("Alluvial plots require at least two stages")
    categories = (
        [str(category) for category in category_order]
        if category_order is not None
        else list(dict.fromkeys(frame[category_col]))
    )
    present = set(frame[category_col].unique())
    categories = [category for category in categories if category in present]
    clone_weight = (
        frame.groupby(clone_col, observed=True)[weight_col].mean().fillna(0.0).to_dict()
    )
    total = float(sum(clone_weight.values()))
    if total <= 0:
        raise ValueError("Alluvial weights must be positive")
    category_colors = {}
    free_colors = resolve_palette(palette, len(categories))
    for index, category in enumerate(categories):
        if category == "Not detected":
            category_colors[category] = SEMANTIC_COLORS["not_detected"]
        elif category in SEMANTIC_COLORS:
            category_colors[category] = SEMANTIC_COLORS[category]
        else:
            category_colors[category] = free_colors[index % len(free_colors)]
    ax = _get_ax(ax, figsize=(max(3.5, 1.5 * len(stages) + 1.0), 3.0))
    # Assign vertical slots (top to bottom) per stage/category, then per clone.
    clone_slots: dict[tuple[str, str], tuple[float, float]] = {}
    node_slots: dict[tuple[str, str], tuple[float, float]] = {}
    cursor = {}
    for stage in stages:
        block = frame[frame[stage_col] == stage].copy()
        mapping = dict(zip(block[clone_col], block[category_col]))
        y_top = total
        for category in categories:
            members = [clone for clone, value in mapping.items() if value == category]
            # Sort members by neighbouring stage category to reduce ribbon crossings.
            stage_index = stages.index(stage)
            next_stage = stages[stage_index + 1] if stage_index + 1 < len(stages) else None
            previous_stage = stages[stage_index - 1] if stage_index > 0 else None
            if next_stage is not None:
                next_map = dict(
                    zip(
                        frame.loc[frame[stage_col] == next_stage, clone_col],
                        frame.loc[frame[stage_col] == next_stage, category_col],
                    )
                )
                members.sort(
                    key=lambda clone: (
                        categories.index(next_map.get(clone, categories[0])),
                        -float(clone_weight.get(clone, 0.0)),
                    )
                )
            elif previous_stage is not None:
                previous_map = dict(
                    zip(
                        frame.loc[frame[stage_col] == previous_stage, clone_col],
                        frame.loc[frame[stage_col] == previous_stage, category_col],
                    )
                )
                members.sort(
                    key=lambda clone: (
                        categories.index(previous_map.get(clone, categories[0])),
                        -float(clone_weight.get(clone, 0.0)),
                    )
                )
            start = y_top
            cursor[(stage, category)] = start
            for clone in members:
                weight = float(clone_weight.get(clone, 0.0))
                clone_slots[(stage, clone)] = (start, start - weight)
                start -= weight
            node_slots[(stage, category)] = (y_top, start)
            y_top = start - total * 0.012
        _ = cursor
    x_positions = np.arange(len(stages), dtype=float)
    for stage_index in range(len(stages) - 1):
        stage_a, stage_b = stages[stage_index], stages[stage_index + 1]
        block_a = frame[frame[stage_col] == stage_a]
        block_b = frame[frame[stage_col] == stage_b]
        map_a = dict(zip(block_a[clone_col], block_a[category_col]))
        map_b = dict(zip(block_b[clone_col], block_b[category_col]))
        for clone, start_a in list(clone_slots.items()):
            if start_a[0] is None or clone[0] != stage_a:
                continue
            clone_id = clone[1]
            if clone_id not in map_b:
                continue
            top_a, bottom_a = clone_slots[(stage_a, clone_id)]
            top_b, bottom_b = clone_slots[(stage_b, clone_id)]
            category = map_a.get(clone_id, categories[0])
            _ribbon(
                ax,
                x_positions[stage_index] + 0.04,
                top_a,
                bottom_a,
                x_positions[stage_index + 1] - 0.04,
                top_b,
                bottom_b,
                category_colors.get(category, "#999999"),
                alpha=alpha,
            )
    bar_width = 0.08
    for stage_index, stage in enumerate(stages):
        for category in categories:
            top, bottom = node_slots[(stage, category)]
            if top <= bottom + 1e-12:
                continue
            ax.add_patch(
                plt_rectangle(
                    (x_positions[stage_index] - bar_width / 2, bottom),
                    bar_width,
                    top - bottom,
                    facecolor=category_colors[category],
                    edgecolor="white",
                    linewidth=0.3,
                )
            )
    ax.set_xlim(-0.4, len(stages) - 0.6)
    ax.set_ylim(-total * 0.03, total * 1.05)
    ax.set_xticks(x_positions)
    ax.set_xticklabels(stages, rotation=30 if max(len(stage) for stage in stages) > 6 else 0)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    clean_axes(ax)
    from matplotlib.patches import Patch

    handles = [Patch(facecolor=category_colors[category], label=category) for category in categories]
    ax.legend(handles=handles, title=category_col, frameon=False, bbox_to_anchor=(1.02, 1.0), loc="upper left")
    return ax


def plt_rectangle(xy, width, height, **kwargs):
    from matplotlib.patches import Rectangle

    return Rectangle(xy, width, height, **kwargs)


def expansion_scatter(
    abundance: pd.DataFrame,
    *,
    baseline: str | None = None,
    comparison: str | None = None,
    sample_col: str = "sample_id",
    clone_col: str = "clone_id",
    count_col: str = "count",
    lfc_threshold: float = 1.0,
    label_top: int = 5,
    ax=None,
    palette: str | list[str] | None = None,
):
    """Scatter of baseline clonotype frequency vs log2 fold change."""

    frame = abundance.copy()
    if {"baseline_frequency", "log2_fold_change"}.issubset(frame.columns):
        table = frame[[clone_col, "baseline_frequency", "log2_fold_change"]].copy()
    else:
        if baseline is None or comparison is None:
            raise ValueError("baseline and comparison sample IDs are required")
        if sample_col not in frame.columns or clone_col not in frame.columns:
            raise KeyError("abundance needs sample_id and clone_id columns")
        if count_col in frame.columns:
            counts = frame.pivot_table(
                index=clone_col, columns=sample_col, values=count_col, aggfunc="sum", fill_value=0.0
            )
        elif "frequency" in frame.columns:
            counts = frame.pivot_table(
                index=clone_col, columns=sample_col, values="frequency", aggfunc="sum", fill_value=0.0
            )
        else:
            raise KeyError("abundance needs count or frequency")
        for sample in (baseline, comparison):
            if sample not in counts.columns:
                raise KeyError(sample)
        base = counts[baseline].astype(float)
        comp = counts[comparison].astype(float)
        if count_col in frame.columns:
            base = base / base.sum() if base.sum() > 0 else base
            comp = comp / comp.sum() if comp.sum() > 0 else comp
        epsilon = 1e-6
        table = pd.DataFrame(
            {
                clone_col: counts.index,
                "baseline_frequency": base.to_numpy(),
                "log2_fold_change": np.log2((comp.to_numpy() + epsilon) / (base.to_numpy() + epsilon)),
            }
        )
    table[clone_col] = table[clone_col].astype(str)
    table["_direction"] = np.where(
        table["log2_fold_change"] >= lfc_threshold,
        "up",
        np.where(table["log2_fold_change"] <= -lfc_threshold, "down", "ns"),
    )
    ax = _get_ax(ax)
    x_values = np.log10(np.clip(table["baseline_frequency"].to_numpy(dtype=float), 1e-7, None))
    for label in ("ns", "down", "up"):
        mask = table["_direction"].eq(label).to_numpy()
        if mask.any():
            ax.scatter(
                x_values[mask],
                table.loc[mask, "log2_fold_change"].to_numpy(dtype=float),
                s=10 if label == "ns" else 16,
                c=SEMANTIC_COLORS[label],
                alpha=0.5 if label == "ns" else 0.9,
                edgecolors="none",
                label=f"{label} ({int(mask.sum())})",
            )
    ax.axhline(0, color="#CCCCCC", lw=0.5)
    ax.axhline(lfc_threshold, color="#999999", lw=0.5, ls="--")
    ax.axhline(-lfc_threshold, color="#999999", lw=0.5, ls="--")
    if label_top > 0:
        top = (
            table.assign(_abs=table["log2_fold_change"].abs())
            .loc[table["_direction"] != "ns"]
            .sort_values("_abs", ascending=False)
            .head(int(label_top))
        )
        for _, row in top.iterrows():
            ax.annotate(
                row[clone_col],
                (float(np.log10(max(row["baseline_frequency"], 1e-7))), float(row["log2_fold_change"])),
                xytext=(3, 2),
                textcoords="offset points",
                fontsize=5.2,
                color="#333333",
            )
    ax.set_xlabel("log10 baseline frequency")
    ax.set_ylabel("log2 fold change")
    clean_axes(ax, grid=True)
    ax.legend(frameon=False, loc="upper right")
    return ax


# ---------------------------------------------------------------------------
# BCR plots: isotype bar, isotype flow, SHM violin, lineage tree
# ---------------------------------------------------------------------------

def isotype_bar(
    usage: pd.DataFrame,
    *,
    group_col: str | None = None,
    normalize: bool = False,
    ax=None,
    palette: str | list[str] = "npg",
    legend: bool = True,
    ylabel: str | None = None,
):
    """Stacked bar plot of BCR isotype usage per sample/group.

    Accepts the wide matrix from ``tl.isotype_usage`` or the tidy table from
    ``tl.isotype_composition`` (group, isotype, fraction).
    """

    frame = usage.copy()
    if "isotype" in frame.columns and (group_col is not None or "fraction" in frame.columns or "n_cells" in frame.columns):
        if group_col is None:
            candidates = [column for column in frame.columns if column not in {"isotype", "fraction", "n_cells"}]
            group_col = candidates[0] if candidates else None
        if group_col is None or group_col not in frame.columns:
            raise KeyError("Could not determine the group column for tidy isotype usage")
        value_column = "fraction" if "fraction" in frame.columns else "n_cells"
        frame = frame.pivot_table(
            index=group_col, columns="isotype", values=value_column, aggfunc="sum", fill_value=0.0
        )
        frame.columns.name = None
    frame.index = frame.index.astype(str)
    order = [name for name in ISOTYPE_COLORS if name in frame.columns]
    order += [column for column in frame.columns if column not in order]
    frame = frame[order]
    values = frame.to_numpy(dtype=float)
    if normalize:
        totals = values.sum(axis=1, keepdims=True)
        values = np.divide(values, totals, out=np.zeros_like(values), where=totals > 0)
    ax = _get_ax(ax)
    positions = np.arange(len(frame))
    bottom = np.zeros(len(frame))
    fallback = resolve_palette(palette, len(order))
    for index, isotype in enumerate(order):
        color = ISOTYPE_COLORS.get(isotype, fallback[index % len(fallback)])
        ax.bar(
            positions,
            values[:, index],
            bottom=bottom,
            color=color,
            width=0.68,
            linewidth=0,
            label=isotype,
        )
        bottom += values[:, index]
    ax.set_xticks(positions)
    ax.set_xticklabels(frame.index, rotation=30 if max(len(str(value)) for value in frame.index) > 6 else 0, ha="right")
    ax.set_ylabel(ylabel or ("Fraction of repertoire" if normalize else "Isotype usage"))
    clean_axes(ax)
    if legend:
        ax.legend(title="Isotype", frameon=False, bbox_to_anchor=(1.02, 1.0), loc="upper left")
    return ax


def isotype_flow(
    edges: pd.DataFrame,
    *,
    ax=None,
    palette: str | list[str] = "npg",
    min_weight: float = 0.0,
):
    """Two-column Sankey of class-switch edges (from_isotype -> to_isotype)."""

    frame = edges.copy()
    for column in ("from_isotype", "to_isotype", "total_weight"):
        if column not in frame.columns:
            raise KeyError(column)
    frame = frame[frame["total_weight"] >= min_weight]
    if frame.empty:
        raise ValueError("No class-switch edges to plot")
    canonical = list(ISOTYPE_COLORS)
    sources = [name for name in canonical if name in set(frame["from_isotype"])]
    sources += [name for name in dict.fromkeys(frame["from_isotype"]) if name not in sources]
    targets = [name for name in canonical if name in set(frame["to_isotype"])]
    targets += [name for name in dict.fromkeys(frame["to_isotype"]) if name not in targets]
    source_totals = frame.groupby("from_isotype")["total_weight"].sum()
    target_totals = frame.groupby("to_isotype")["total_weight"].sum()
    total = float(frame["total_weight"].sum())
    ax = _get_ax(ax, figsize=(3.2, max(2.4, 0.5 * max(len(sources), len(targets)) + 1.2)))
    gap = total * 0.03
    def layout(order, totals):
        slots = {}
        cursor = total
        for name in order:
            height = float(totals.get(name, 0.0))
            slots[name] = [cursor, cursor - height]
            cursor -= height + gap
        return slots
    left = layout(sources, source_totals)
    right = layout(targets, target_totals)
    left_offset = {name: 0.0 for name in sources}
    right_offset = {name: 0.0 for name in targets}
    fallback = resolve_palette(palette, len(sources))
    for index, source in enumerate(sources):
        block = frame[frame["from_isotype"] == source].sort_values(
            "to_isotype", key=lambda values: values.map({name: i for i, name in enumerate(targets)})
        )
        for _, row in block.iterrows():
            weight = float(row["total_weight"])
            target = row["to_isotype"]
            top_l = left[source][0] - left_offset[source]
            bottom_l = top_l - weight
            left_offset[source] += weight
            top_r = right[target][0] - right_offset[target]
            bottom_r = top_r - weight
            right_offset[target] += weight
            color = ISOTYPE_COLORS.get(source, fallback[index % len(fallback)])
            _ribbon(ax, 0.06, top_l, bottom_l, 0.94, top_r, bottom_r, color, alpha=0.45)
    for name in sources:
        top, bottom = left[name]
        color = ISOTYPE_COLORS.get(name, "#999999")
        ax.add_patch(plt_rectangle((0.0, bottom), 0.06, top - bottom, facecolor=color, linewidth=0))
        ax.text(-0.02, (top + bottom) / 2, name, ha="right", va="center", fontsize=6)
    for name in targets:
        top, bottom = right[name]
        color = ISOTYPE_COLORS.get(name, "#999999")
        ax.add_patch(plt_rectangle((0.94, bottom), 0.06, top - bottom, facecolor=color, linewidth=0))
        ax.text(1.02, (top + bottom) / 2, name, ha="left", va="center", fontsize=6)
    ax.set_xlim(-0.3, 1.3)
    ax.set_ylim(-total * 0.03, total * 1.05)
    ax.axis("off")
    ax.set_title("Isotype class switching", fontsize=7)
    return ax


def shm_violin(
    shm: pd.DataFrame,
    *,
    group_col: str = "isotype",
    value_col: str = "shm_frequency",
    ax=None,
    palette: str | list[str] = "npg",
    show_points: bool = True,
    min_group: int = 1,
    ylabel: str = "Somatic hypermutation frequency",
):
    """Violin + jittered points of SHM frequency per group (e.g. isotype)."""

    if value_col not in shm.columns:
        raise KeyError(value_col)
    frame = shm.dropna(subset=[value_col]).copy()
    frame[value_col] = pd.to_numeric(frame[value_col], errors="coerce")
    frame = frame.dropna(subset=[value_col])
    if group_col in frame.columns:
        frame[group_col] = frame[group_col].astype(str)
        groups = list(dict.fromkeys(frame[group_col]))
        if all(group in ISOTYPE_COLORS for group in groups):
            groups = [group for group in ISOTYPE_COLORS if group in groups]
        colors = {
            group: ISOTYPE_COLORS.get(group, color)
            for group, color in zip(
                groups, group_colors(groups, palette).values(), strict=False
            )
        }
        data = [frame.loc[frame[group_col] == group, value_col].to_numpy(dtype=float) for group in groups]
    else:
        groups = ["all"]
        colors = {"all": resolve_palette(palette, 1)[0]}
        data = [frame[value_col].to_numpy(dtype=float)]
    ax = _get_ax(ax)
    rng = np.random.default_rng(0)
    positions = []
    for index, (group, values) in enumerate(zip(groups, data, strict=True)):
        values = values[np.isfinite(values)]
        if len(values) < max(2, int(min_group)):
            continue
        positions.append(index + 1)
        if len(values) >= 2 and np.ptp(values) > 0:
            parts = ax.violinplot([values], positions=[index + 1], widths=0.7, showextrema=False, showmedians=False)
            for body in parts["bodies"]:
                body.set_facecolor(colors.get(group, "#999999"))
                body.set_edgecolor(colors.get(group, "#999999"))
                body.set_alpha(0.35)
                body.set_linewidth(0.6)
        if show_points:
            jitter = rng.uniform(-0.14, 0.14, size=len(values))
            ax.scatter(
                index + 1 + jitter,
                values,
                s=5,
                color=colors.get(group, "#999999"),
                alpha=0.75,
                edgecolors="none",
                zorder=3,
            )
        ax.plot([index + 0.82, index + 1.18], [float(np.median(values))] * 2, color="#222222", lw=0.9, zorder=4)
    ax.set_xticks([index + 1 for index in range(len(groups))])
    ax.set_xticklabels(groups, rotation=30 if max(len(group) for group in groups) > 5 else 0, ha="right")
    ax.set_ylabel(ylabel)
    ax.set_xlabel("")
    clean_axes(ax, grid=True)
    return ax


def lineage_tree(
    trees,
    *,
    clone_id: str | None = None,
    leaf_colors: dict[str, str] | None = None,
    show_tip_labels: bool = True,
    ax=None,
    node_size: float = 10,
    tip_label_fontsize: float = 5.5,
    title: str | None = None,
):
    """Draw a rectangular phylogram from Newick or ``tl.lineage_trees`` output."""

    from .bcr import parse_newick

    if isinstance(trees, str):
        root = parse_newick(trees)
        chosen_id = clone_id or "tree"
    elif isinstance(trees, dict):
        if "children" in trees:
            root = trees
            chosen_id = clone_id or "tree"
        else:
            if not trees:
                raise ValueError("Empty tree dictionary")
            key = clone_id if clone_id in trees else next(iter(trees))
            root = trees[key]
            chosen_id = key
    elif isinstance(trees, pd.DataFrame):
        parsed = trees.attrs.get("trees")
        if not parsed:
            if "newick" not in trees.columns:
                raise ValueError("trees DataFrame needs a newick column or parsed attrs['trees']")
            key = clone_id if clone_id is not None and "clone_id" in trees.columns and clone_id in set(
                trees["clone_id"].astype(str)
            ) else None
            if key is None:
                row = trees.iloc[0]
                newick_text = row["newick"]
                chosen_id = str(row.get("clone_id", "tree"))
            else:
                newick_text = trees.loc[trees["clone_id"].astype(str) == str(key), "newick"].iloc[0]
                chosen_id = str(key)
            root = parse_newick(newick_text)
        else:
            key = clone_id if clone_id in parsed else next(iter(parsed))
            root = parsed[key]
            chosen_id = key
    else:
        raise TypeError("trees must be Newick text, parsed dict, lineage_trees output or dict of trees")

    # Check whether branch lengths carry information.
    def total_length(node):
        return float(node.get("length") or 0.0) + sum(total_length(child) for child in node["children"])

    use_lengths = total_length(root) > 0
    positions: dict[int, tuple[float, float]] = {}
    leaf_order: list[tuple[dict, float, float]] = []
    counter = [0]

    def layout(node, depth):
        if not node["children"]:
            y = float(counter[0])
            counter[0] += 1
            x = depth
            positions[id(node)] = (x, y)
            leaf_order.append((node, x, y))
            return x, y
        child_coords = [layout(child, depth + (float(child["length"] or 0.0) if use_lengths else 1.0)) for child in node["children"]]
        y = float(np.mean([coordinate[1] for coordinate in child_coords]))
        positions[id(node)] = (depth, y)
        return depth, y

    layout(root, 0.0)
    ax = _get_ax(ax, figsize=(3.2, max(1.6, 0.22 * max(len(leaf_order), 1) + 0.8)))

    def draw(node):
        x_parent, y_parent = positions[id(node)]
        children = node["children"]
        if not children:
            return
        child_y = [positions[id(child)][1] for child in children]
        ax.plot([x_parent, x_parent], [min(child_y), max(child_y)], color="#333333", lw=0.7)
        for child in children:
            x_child, y_child = positions[id(child)]
            ax.plot([x_parent, x_child], [y_child, y_child], color="#333333", lw=0.7)
            draw(child)

    draw(root)
    for node, _, _ in leaf_order:
        x_value, y_value = positions[id(node)]
        color = (leaf_colors or {}).get(str(node["name"]), "#222222")
        if leaf_colors:
            ax.scatter([x_value], [y_value], s=node_size, color=color, zorder=3)
        if show_tip_labels and node["name"]:
            ax.annotate(
                str(node["name"]),
                (x_value, y_value),
                xytext=(3, 0),
                textcoords="offset points",
                va="center",
                ha="left",
                fontsize=tip_label_fontsize,
                color=color,
            )
    x_root, y_root = positions[id(root)]
    ax.scatter([x_root], [y_root], s=node_size * 0.7, color="#333333", zorder=3)
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        if side in ax.spines:
            ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_linewidth(0.5)
    ax.spines["bottom"].set_color("#777777")
    ax.tick_params(axis="x", labelsize=5.5, width=0.5, length=2, colors="#555555")
    ax.set_xlabel("Branch length" if use_lengths else "Clonal steps", fontsize=6.5, color="#555555")
    x_max = max((entry[1] for entry in leaf_order), default=1.0)
    span = max(float(x_max), 1e-9)
    ax.set_xlim(-0.05 * span, span * 1.05)
    ax.margins(x=0)
    if title:
        ax.set_title(title, loc="left", fontsize=8)
    elif chosen_id:
        ax.set_title(str(chosen_id), loc="left", fontsize=8)
    return ax


def specificity_summary(
    matches: pd.DataFrame,
    *,
    by: str = "antigen",
    top_n: int = 15,
    ax=None,
    palette: str | list[str] = "npg",
):
    """Horizontal bar chart of the most frequently matched antigens."""

    from .specificity_db import specificity_summary as summarize

    summary = summarize(matches, by=by, top_n=top_n)
    if summary.empty:
        ax = _get_ax(ax)
        ax.text(0.5, 0.5, "No antigen matches", ha="center", va="center", transform=ax.transAxes)
        ax.axis("off")
        return ax
    ax = _get_ax(ax, figsize=(3.4, max(1.6, 0.24 * len(summary) + 0.8)))
    colors = resolve_palette(palette, len(summary))
    y_positions = np.arange(len(summary))
    ax.barh(y_positions, summary["n_queries"].to_numpy(dtype=float), color=colors, height=0.65, linewidth=0)
    ax.set_yticks(y_positions)
    ax.set_yticklabels(summary[by].astype(str), fontsize=5.5)
    ax.invert_yaxis()
    for row, value in enumerate(summary["n_queries"].to_numpy(dtype=float)):
        ax.text(value, row, f" {value:g}", va="center", fontsize=5.5)
    ax.set_xlabel("Matched queries")
    ax.set_ylabel(str(by).capitalize())
    clean_axes(ax, grid=True, grid_axis="x")
    return ax