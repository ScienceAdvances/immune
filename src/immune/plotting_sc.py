"""Publication-grade single-cell TCR/BCR plots."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .theme import (
    SEMANTIC_COLORS,
    _plt,
    clean_axes,
    dot_legend,
    group_colors,
    palette as resolve_palette,
    style,
)

_Q_DEFAULT = "f" "dr"


def _get_ax(ax=None, figsize=None):
    plt = _plt()
    if ax is None:
        _, ax = plt.subplots(figsize=figsize or (3.4, 3.0))
    return ax


def _find_basis_key(adata, basis: str) -> str | None:
    obsm = getattr(adata, "obsm", None)
    if obsm is None:
        return None
    if basis in obsm:
        return basis
    for key in (f"X_{basis}", basis.upper(), f"X_{basis.lower()}"):
        if key in obsm:
            return key
    return None


def _embedding_frame(data, basis: str = "umap", airr_mod: str = "airr", gex_mod: str = "gex"):
    """Return cell frame (x, y + obs columns) aligned to an existing embedding."""

    from ._objects import airr_data

    airr_adata = airr_data(data, airr_mod)
    target = airr_adata
    key = _find_basis_key(airr_adata, basis)
    if key is None and hasattr(data, "mod") and gex_mod in data.mod:
        gex = data.mod[gex_mod]
        key = _find_basis_key(gex, basis)
        if key is not None:
            target = gex
    if key is None:
        available = list(getattr(airr_adata, "obsm", {}).keys())
        if hasattr(data, "mod") and gex_mod in data.mod:
            available += [f"{gex_mod}:{name}" for name in data.mod[gex_mod].obsm.keys()]
        raise KeyError(
            f"No embedding for basis {basis!r} was found in obsm; available keys: {available}"
        )
    coordinates = np.asarray(target.obsm[key])
    if coordinates.ndim != 2 or coordinates.shape[1] < 2:
        raise ValueError(f"Embedding {key!r} must have at least two dimensions")
    index = target.obs_names.astype(str)
    frame = pd.DataFrame(coordinates[:, :2], index=index, columns=["_x", "_y"])
    for source in (airr_adata.obs, target.obs) + ((data.obs,) if hasattr(data, "mod") else ()):
        for column in source.columns:
            if column not in frame.columns:
                frame[column] = source[column].reindex(frame.index).to_numpy()
    frame["cell_id"] = frame.index.astype(str)
    return frame, key


def _scatter_obs(
    frame: pd.DataFrame,
    column: str,
    *,
    ax,
    palette="npg",
    cmap: str = "magma",
    point_size: float = 5,
    alpha: float = 0.85,
    legend: str | None = "right",
    na_color: str = "#D9D9D9",
    categorical_order: list[str] | None = None,
    vmin: float | None = None,
    vmax: float | None = None,
):
    """Colour an embedding scatter by a categorical or continuous obs column."""

    from matplotlib.lines import Line2D

    values = frame[column]
    x = frame["_x"].to_numpy(dtype=float)
    y = frame["_y"].to_numpy(dtype=float)
    missing = values.isna().to_numpy()
    if missing.any():
        ax.scatter(x[missing], y[missing], s=point_size * 0.7, c=na_color, linewidths=0, zorder=1)
    present = values[~missing]
    numeric = pd.api.types.is_numeric_dtype(values) and not isinstance(
        values.dtype, pd.CategoricalDtype
    )
    if numeric and present.nunique() > 1 and column not in {"clone_id", "_clone_code"}:
        finite = ~missing
        order = np.argsort(values.to_numpy(dtype=float)[finite])
        image = ax.scatter(
            x[finite][order],
            y[finite][order],
            s=point_size,
            c=values.to_numpy(dtype=float)[finite][order],
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
            linewidths=0,
            alpha=alpha,
            zorder=2,
        )
        if legend != "none" and legend is not None:
            bar = ax.figure.colorbar(image, ax=ax, fraction=0.04, pad=0.02)
            bar.set_label(str(column), fontsize=6.5)
            bar.ax.tick_params(labelsize=5.5, width=0.5, length=2)
            bar.outline.set_linewidth(0.5)
        return ax
    string_values = present.astype(str)
    categories: list[str] = []
    if categorical_order is not None:
        categories = [str(item) for item in categorical_order if str(item) in set(string_values)]
    categories += [item for item in dict.fromkeys(string_values) if item not in categories]
    if isinstance(palette, dict):
        fallback = resolve_palette("npg", max(len(categories), 1))
        colors = {
            category: palette.get(category, fallback[index % len(fallback)])
            for index, category in enumerate(categories)
        }
    else:
        colors = group_colors(categories, palette)
    handles = []
    x_present = x[~missing]
    y_present = y[~missing]
    for category in categories:
        mask = string_values.eq(category).to_numpy()
        rgb = colors[category]
        ax.scatter(x_present[mask], y_present[mask], s=point_size, c=rgb, linewidths=0, alpha=alpha, zorder=2)
        handles.append(
            Line2D([], [], marker="o", linestyle="none", markersize=3.5, markerfacecolor=rgb, markeredgecolor="none", label=category)
        )
    if legend == "right" and len(categories) <= 40:
        ax.legend(
            handles=handles,
            title=str(column),
            frameon=False,
            bbox_to_anchor=(1.02, 1.0),
            loc="upper left",
            handletextpad=0.2,
            labelspacing=0.35,
            borderaxespad=0,
        )
    return ax


def _finish_embedding(ax, title: str | None = None):
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xlabel("")
    ax.set_ylabel("")
    if title:
        ax.set_title(title)
    return ax


def embedding(
    data,
    *,
    basis: str = "umap",
    color: str | None = None,
    palette: str | list[str] = "npg",
    cmap: str = "magma",
    ax=None,
    point_size: float = 4.5,
    alpha: float = 0.85,
    legend: str | None = "right",
    title: str | None = None,
    categorical_order: list[str] | None = None,
    vmin: float | None = None,
    vmax: float | None = None,
):
    """Publication-ready embedding scatter coloured by a cell annotation column."""

    frame, _ = _embedding_frame(data, basis=basis)
    ax = _get_ax(ax, figsize=(3.4, 3.0))
    if color is None:
        ax.scatter(frame["_x"], frame["_y"], s=point_size, c=resolve_palette(palette, 1)[0], linewidths=0, alpha=alpha)
    else:
        if color not in frame.columns:
            raise KeyError(f"Annotation column {color!r} not found in cell metadata")
        _scatter_obs(
            frame,
            color,
            ax=ax,
            palette=palette,
            cmap=cmap,
            point_size=point_size,
            alpha=alpha,
            legend=legend,
            categorical_order=categorical_order,
            vmin=vmin,
            vmax=vmax,
        )
    return _finish_embedding(ax, title)


def expansion_umap(
    data,
    *,
    basis: str = "umap",
    clone_key: str = "clone_id",
    sample_col: str = "sample_id",
    min_cells: int = 2,
    mode: str = "status",
    status_col: str | None = "clonal_expansion",
    ax=None,
    point_size: float = 4.5,
    legend: str | None = "right",
    title: str | None = None,
):
    """UMAP coloured by clonal expansion status or log10 clone size."""

    if min_cells < 2:
        raise ValueError("min_cells must be at least two")
    if mode not in {"status", "size"}:
        raise ValueError("mode must be 'status' or 'size'")
    frame, _ = _embedding_frame(data, basis=basis)
    if clone_key not in frame.columns:
        raise KeyError(f"Clone column {clone_key!r} not found; run tl.define_clonotypes first")
    valid = frame.dropna(subset=[clone_key]).copy()
    valid[clone_key] = valid[clone_key].astype(str)
    valid = valid[~valid[clone_key].isin(["None", "nan", "NaN", ""])]
    if sample_col in valid.columns:
        sizes = valid.groupby([sample_col, clone_key], observed=True)[clone_key].transform("size")
    else:
        sizes = valid.groupby(clone_key, observed=True)[clone_key].transform("size")
    frame = frame.copy()
    frame["_clone_size"] = np.nan
    frame.loc[valid.index, "_clone_size"] = sizes.to_numpy(dtype=float)
    ax = _get_ax(ax, figsize=(3.4, 3.0))
    if mode == "size":
        frame["_log_clone_size"] = np.log10(frame["_clone_size"].astype(float))
        _scatter_obs(frame, "_log_clone_size", ax=ax, cmap="magma", point_size=point_size, legend=legend)
    else:
        status = pd.Series(pd.NA, index=frame.index, dtype="string")
        used_annotation = False
        if status_col and status_col in frame.columns and frame[status_col].notna().any():
            annotated = frame[status_col].astype("string")
            if set(annotated.dropna().unique()) <= {"expanded", "not_expanded"}:
                status = annotated
                used_annotation = True
        if not used_annotation:
            detected = frame["_clone_size"].notna()
            status.loc[detected] = np.where(frame.loc[detected, "_clone_size"].ge(min_cells), "expanded", "not_expanded")
        frame["_expansion_status"] = status.fillna("no receptor").astype(str)
        _scatter_obs(
            frame,
            "_expansion_status",
            ax=ax,
            palette={
                "expanded": SEMANTIC_COLORS["expanded"],
                "not_expanded": SEMANTIC_COLORS["not_expanded"],
                "no receptor": "#EDEDED",
            },
            point_size=point_size,
            legend=legend,
            categorical_order=["expanded", "not_expanded", "no receptor"],
        )
        legend_obj = ax.get_legend()
        if legend_obj is not None:
            legend_obj.set_title("Clonal expansion")
    return _finish_embedding(ax, title)


def clone_highlight(
    data,
    *,
    clones: list[str] | None = None,
    top_n: int = 10,
    basis: str = "umap",
    clone_key: str = "clone_id",
    ax=None,
    palette: str | list[str] = "npg",
    point_size_highlight: float = 7.0,
    point_size_background: float = 2.2,
    label_clones: bool = True,
    label_fontsize: float = 5.5,
    legend: bool = True,
    title: str | None = None,
):
    """Highlight selected or top-N expanded clones on the embedding (grey background)."""

    frame, _ = _embedding_frame(data, basis=basis)
    if clone_key not in frame.columns:
        raise KeyError(f"Clone column {clone_key!r} not found")
    valid = frame.dropna(subset=[clone_key]).copy()
    valid[clone_key] = valid[clone_key].astype(str)
    valid = valid[~valid[clone_key].isin(["None", "nan", "NaN", ""])]
    if clones is None:
        if top_n < 1:
            raise ValueError("top_n must be positive")
        selected = (
            valid.groupby(clone_key, observed=True)
            .size()
            .sort_values(ascending=False)
            .head(int(top_n))
            .index.astype(str)
            .tolist()
        )
    else:
        selected = [str(clone) for clone in clones]
    ax = _get_ax(ax, figsize=(3.8, 3.0))
    ax.scatter(frame["_x"], frame["_y"], s=point_size_background, c="#DCDCDC", linewidths=0, zorder=1)
    colors = group_colors(selected, palette)
    for clone in selected:
        block = valid[valid[clone_key] == clone]
        if block.empty:
            continue
        ax.scatter(
            block["_x"],
            block["_y"],
            s=point_size_highlight,
            c=colors[clone],
            linewidths=0.2,
            edgecolors="white",
            zorder=3,
            label=f"{clone} ({len(block)})",
        )
        if label_clones:
            ax.annotate(
                clone,
                (float(block["_x"].median()), float(block["_y"].median())),
                xytext=(4, 3),
                textcoords="offset points",
                fontsize=label_fontsize,
                fontweight="bold",
                color=colors[clone],
            )
    if legend and selected:
        ax.legend(
            title=str(clone_key),
            frameon=False,
            bbox_to_anchor=(1.02, 1.0),
            loc="upper left",
            handletextpad=0.2,
            borderaxespad=0,
            labelspacing=0.3,
        )
    return _finish_embedding(ax, title)


def chain_qc(
    summary: pd.DataFrame,
    *,
    kind: str = "chain_pairing",
    ax=None,
    palette: str | list[str] = "npg",
    normalize: bool = True,
):
    """Stacked bar of chain pairing / receptor type composition per group."""

    if kind not in summary.columns:
        raise KeyError(kind)
    group_col = summary.columns[0]
    table = summary.groupby([group_col, kind], observed=True)["n_cells"].sum().reset_index()
    matrix = table.pivot(index=group_col, columns=kind, values="n_cells").fillna(0.0)
    values = matrix.to_numpy(dtype=float)
    ylabel = "Fraction of cells" if normalize else "Cells"
    if normalize:
        totals = values.sum(axis=1, keepdims=True)
        values = np.divide(values, totals, out=np.zeros_like(values), where=totals > 0)
    ax = _get_ax(ax)
    categories = list(matrix.columns)
    colors = group_colors(categories, palette)
    positions = np.arange(matrix.shape[0])
    bottom = np.zeros(matrix.shape[0])
    for index, category in enumerate(categories):
        ax.bar(positions, values[:, index], bottom=bottom, color=colors[str(category)], width=0.68, linewidth=0, label=str(category))
        bottom += values[:, index]
    ax.set_xticks(positions)
    ax.set_xticklabels(matrix.index.astype(str), rotation=30 if max(len(str(v)) for v in matrix.index) > 6 else 0, ha="right")
    ax.set_ylabel(ylabel)
    ax.set_xlabel("")
    clean_axes(ax)
    ax.legend(title=kind.replace("_", " "), frameon=False, bbox_to_anchor=(1.02, 1.0), loc="upper left")
    return ax


def expansion_bar(
    summary: pd.DataFrame,
    *,
    value: str = "cell_fraction",
    ax=None,
    palette: str | list[str] | None = None,
):
    """Stacked bar of singleton/expanded/large clone fractions per group."""

    if value not in summary.columns:
        raise KeyError(value)
    group_col = summary.columns[0]
    table = summary.pivot_table(index=group_col, columns="status", values=value, aggfunc="sum", fill_value=0.0, observed=False)
    order = [status for status in ("singleton", "expanded", "large") if status in table.columns]
    table = table[order]
    defaults = {
        "singleton": SEMANTIC_COLORS["singleton"],
        "expanded": "#4DBBD5",
        "large": SEMANTIC_COLORS["large"],
    }
    colors = defaults if palette is None else (palette if isinstance(palette, dict) else {**defaults, **group_colors(order, palette)})
    ax = _get_ax(ax)
    positions = np.arange(table.shape[0])
    bottom = np.zeros(table.shape[0])
    for status in order:
        values = table[status].to_numpy(dtype=float)
        ax.bar(positions, values, bottom=bottom, color=colors.get(status, defaults[status]), width=0.68, linewidth=0, label=status)
        bottom += values
    ax.set_xticks(positions)
    ax.set_xticklabels(table.index.astype(str), rotation=30 if max(len(str(v)) for v in table.index) > 6 else 0, ha="right")
    ax.set_ylabel("Fraction of cells" if value == "cell_fraction" else "Fraction of clones")
    clean_axes(ax)
    ax.legend(title="Clone class", frameon=False, bbox_to_anchor=(1.02, 1.0), loc="upper left")
    return ax


def clone_size_rank(
    ranking: pd.DataFrame,
    *,
    group_col: str = "sample_id",
    ax=None,
    palette: str | list[str] = "npg",
    log_x: bool = True,
    log_y: bool = True,
    y_col: str = "frequency",
):
    """Log-log rank-abundance lines of single-cell clone sizes per group."""

    for column in (group_col, "rank", y_col):
        if column not in ranking.columns:
            raise KeyError(column)
    ax = _get_ax(ax)
    groups = list(dict.fromkeys(ranking[group_col].astype(str)))
    colors = group_colors(groups, palette)
    for group in groups:
        block = ranking[ranking[group_col].astype(str) == group].sort_values("rank")
        ax.plot(block["rank"], block[y_col], color=colors[group], label=group, lw=0.9, marker="o", markersize=2.2)
    if log_x:
        ax.set_xscale("log")
    if log_y:
        ax.set_yscale("log")
    ax.set_xlabel("Clonotype rank")
    ax.set_ylabel("Clone frequency" if y_col == "frequency" else str(y_col))
    clean_axes(ax, grid=True)
    if len(groups) > 1:
        ax.legend(frameon=False, bbox_to_anchor=(1.02, 1.0), loc="upper left")
    return ax


def clone_distribution(
    table: pd.DataFrame,
    *,
    group_col: str = "sample_id",
    clone_col: str = "clone_id",
    value_col: str = "fraction",
    other_col: str = "is_other",
    ax=None,
    palette: str | list[str] = "npg",
    other_color: str = "#D9D9D9",
    legend: bool = True,
    legend_title: str = "Clonotype",
):
    """100% stacked bars of top expanded clones across groups (tissue/time/sample)."""

    for column in (group_col, clone_col, value_col):
        if column not in table.columns:
            raise KeyError(column)
    frame = table.copy()
    frame[group_col] = frame[group_col].astype(str)
    frame[clone_col] = frame[clone_col].astype(str)
    groups = list(dict.fromkeys(frame[group_col]))
    is_other = frame[other_col].astype(bool) if other_col in frame.columns else frame[clone_col].eq("Other")
    frame["_is_other"] = is_other.to_numpy()
    ordered_clones = (
        frame[~frame["_is_other"]]
        .groupby(clone_col, observed=True)["rank"]
        .min()
        .sort_values()
        .index.astype(str)
        .tolist()
    )
    ordered_clones += [str(name) for name in frame[frame["_is_other"]][clone_col].unique() if str(name) not in ordered_clones]
    colors = group_colors(ordered_clones, palette)
    ax = _get_ax(ax, figsize=(max(3.2, 0.42 * len(groups) + 1.6), 3.0))
    positions = np.arange(len(groups))
    bottom = np.zeros(len(groups))
    for clone in ordered_clones:
        values = (
            frame[frame[clone_col] == clone]
            .set_index(group_col)[value_col]
            .reindex(groups)
            .fillna(0.0)
            .to_numpy(dtype=float)
        )
        if not np.any(values > 0):
            continue
        is_other_clone = bool(frame.loc[frame[clone_col] == clone, "_is_other"].iloc[0])
        color = other_color if is_other_clone else colors[clone]
        ax.bar(
            positions,
            values,
            bottom=bottom,
            color=color,
            width=0.68,
            linewidth=0,
            label=clone if not is_other_clone else None,
        )
        bottom += values
    ax.set_xticks(positions)
    ax.set_xticklabels(groups, rotation=30 if max(len(str(v)) for v in groups) > 6 else 0, ha="right")
    ax.set_ylabel("Fraction of cells")
    ax.set_ylim(0, 1.0)
    clean_axes(ax)
    if legend:
        handles, labels = ax.get_legend_handles_labels()
        if handles:
            ax.legend(handles[::-1], labels[::-1], title=legend_title, frameon=False, bbox_to_anchor=(1.02, 1.0), loc="upper left", fontsize=5.5, title_fontsize=6.5)
    return ax


def clone_state_enrichment(
    enrichment: pd.DataFrame,
    *,
    phenotype_col: str = "phenotype",
    clone_col: str = "clone_id",
    q_col: str | None = None,
    or_col: str = "odds_ratio",
    max_q: float = 0.05,
    top_clones: int = 15,
    ax=None,
    cmap: str = "viridis",
    size_max: float = 90.0,
):
    """Dot plot of clone-state enrichment (size = -log10 q, colour = log2 OR)."""

    if not isinstance(enrichment, pd.DataFrame):
        from .get import result

        enrichment = result(enrichment, "clone_state_enrichment")
    q_column = q_col or next(
        (column for column in (enrichment.columns) if str(column) in {_Q_DEFAULT, "q_value", "padj", "p_adj"}),
        None,
    )
    if q_column is None:
        raise KeyError(_Q_DEFAULT)
    for column in (phenotype_col, clone_col, or_col):
        if column not in enrichment.columns:
            raise KeyError(column)
    table = enrichment.dropna(subset=[q_column, or_col]).copy()
    if table.empty:
        raise ValueError("Enrichment table is empty")
    summary = (
        table.groupby([clone_col, phenotype_col], observed=True)
        .agg(q=(q_column, "min"), odds_ratio=(or_col, "max"))
        .reset_index()
    )
    significant = summary["q"] < max_q
    q_score = np.where(significant, -np.log10(summary["q"].clip(lower=1e-300)), 0.0)
    or_score = np.clip(np.log2(summary["odds_ratio"].clip(lower=1e-6)), 0.0, None)
    summary["_score"] = q_score + 0.01 * or_score
    ranking = (
        summary.groupby(clone_col, observed=True)["_score"]
        .sum()
        .sort_values(ascending=False)
    )
    clones = ranking.head(int(top_clones)).index.astype(str).tolist()
    phenotypes = list(dict.fromkeys(summary[phenotype_col].astype(str)))
    summary[clone_col] = summary[clone_col].astype(str)
    summary[phenotype_col] = summary[phenotype_col].astype(str)
    subset = summary[summary[clone_col].isin(clones)]
    q_matrix = subset.pivot(index=clone_col, columns=phenotype_col, values="q").reindex(index=clones, columns=phenotypes)
    or_matrix = subset.pivot(index=clone_col, columns=phenotype_col, values="odds_ratio").reindex(index=clones, columns=phenotypes)
    size_values = -np.log10(q_matrix.to_numpy(dtype=float))
    size_values = np.clip(np.nan_to_num(size_values, nan=0.0), 0.0, None)
    color_values = np.log2(np.clip(or_matrix.to_numpy(dtype=float), 1e-6, None))
    ax = _get_ax(ax, figsize=(max(2.6, 0.55 * len(phenotypes) + 2.1), max(2.2, 0.30 * len(clones) + 1.2)))
    mask = (size_values > 0) & np.isfinite(color_values)
    xs, ys = np.meshgrid(np.arange(len(phenotypes)), np.arange(len(clones)))
    max_size = float(size_values[mask].max()) if mask.any() else 1.0
    sizes = np.divide(size_values, max_size, out=np.zeros_like(size_values), where=max_size > 0) * size_max
    if mask.any():
        scatter = ax.scatter(
            xs[mask],
            ys[mask],
            s=sizes[mask] + 4,
            c=color_values[mask],
            cmap=cmap,
            edgecolors="#333333",
            linewidths=0.3,
            zorder=3,
        )
        bar = ax.figure.colorbar(scatter, ax=ax, fraction=0.035, pad=0.02)
        bar.set_label("log2 odds ratio", fontsize=6.5)
        bar.ax.tick_params(labelsize=5.5, width=0.5, length=2)
        bar.outline.set_linewidth(0.5)
        quantiles = np.quantile(size_values[mask], [0.25, 0.5, 1.0])
        legend_sizes = tuple(sorted({round((value / max_size) * size_max, 1) for value in quantiles}))
        try:
            dot_legend(
                ax,
                sizes=legend_sizes,
                size_label="-log10 q",
                loc="lower right",
                anchor_x=0.99,
                anchor_y=0.04,
                fontsize=5.5,
                frameon=True,
                framealpha=0.88,
            )
        except Exception:  # pragma: no cover - legend is decorative
            pass
    ax.set_xticks(np.arange(len(phenotypes)))
    ax.set_xticklabels(phenotypes, rotation=25, ha="right", fontsize=6)
    ax.set_yticks(np.arange(len(clones)))
    ax.set_yticklabels(clones, fontsize=6)
    ax.set_xlim(-0.6, len(phenotypes) - 0.4)
    ax.set_ylim(len(clones) - 0.5, -0.5)
    clean_axes(ax, grid=True)
    return ax


def cdr3_logo(
    data,
    *,
    groupby: str | None = None,
    locus: str | None = None,
    top_n: int | None = None,
    sequence_col: str = "junction_aa",
    ax=None,
    max_panels: int = 6,
    airr_mod: str = "airr",
):
    """CDR3 sequence logo from native AIRR data or a chain/sequence table."""

    from .plotting_bulk import seqlogo

    if isinstance(data, (pd.DataFrame, list, tuple, pd.Series)):
        table = data
    else:
        from .get import chain_table

        table = chain_table(data, airr_mod=airr_mod)
    if isinstance(table, pd.DataFrame):
        if sequence_col not in table.columns:
            raise KeyError(sequence_col)
        frame = table.dropna(subset=[sequence_col]).copy()
        frame[sequence_col] = frame[sequence_col].astype(str).str.upper()
        if locus and "locus" in frame.columns:
            frame = frame[frame["locus"].astype(str).str.upper().str.startswith(str(locus).upper())]
        if "productive" in frame.columns and frame["productive"].notna().any():
            frame = frame[frame["productive"].fillna(False)]
        if top_n is not None and len(frame) > int(top_n):
            counts = frame[sequence_col].value_counts().head(int(top_n))
            frame = frame[frame[sequence_col].isin(counts.index)]
        if groupby and groupby in frame.columns:
            groups = list(dict.fromkeys(frame[groupby].astype(str)))[: int(max_panels)]
            plt = _plt()
            fig, axes = plt.subplots(1, len(groups), figsize=(max(2.2, 2.1 * len(groups)), 2.0), squeeze=False)
            for index, group in enumerate(groups):
                block = frame[frame[groupby].astype(str) == group]
                seqlogo(block, sequence_col=sequence_col, ax=axes[0, index], title=str(group))
            fig.tight_layout()
            return fig, axes[0]
        return seqlogo(frame, sequence_col=sequence_col, ax=ax)
    return seqlogo(table, ax=ax)


def expansion_by_phenotype(
    table: pd.DataFrame,
    *,
    group_col: str | None = None,
    phenotype_col: str = "phenotype",
    value: str = "expanded_cell_fraction",
    ax=None,
    palette: str | list[str] = "npg",
):
    """Bar chart of expanded clone/cell fractions per cell phenotype."""

    for column in (phenotype_col, value):
        if column not in table.columns:
            raise KeyError(column)
    frame = table.copy()
    frame[phenotype_col] = frame[phenotype_col].astype(str)
    ax = _get_ax(ax)
    if group_col and group_col in frame.columns and frame[group_col].nunique() > 1:
        frame[group_col] = frame[group_col].astype(str)
        groups = list(dict.fromkeys(frame[group_col]))
        phenotypes = list(dict.fromkeys(frame[phenotype_col]))
        colors = group_colors(groups, palette)
        width = 0.8 / len(groups)
        positions = np.arange(len(phenotypes))
        for index, group in enumerate(groups):
            block = frame[frame[group_col] == group].set_index(phenotype_col)[value].reindex(phenotypes).fillna(0.0)
            ax.bar(
                positions + (index - (len(groups) - 1) / 2) * width,
                block.to_numpy(dtype=float),
                width=width,
                color=colors[group],
                linewidth=0,
                label=group,
            )
        ax.set_xticks(positions)
        ax.set_xticklabels(phenotypes, rotation=30, ha="right")
        ax.legend(title=str(group_col), frameon=False, bbox_to_anchor=(1.02, 1.0), loc="upper left")
    else:
        summary = frame.groupby(phenotype_col, observed=True)[value].mean().reset_index()
        colors = group_colors(summary[phenotype_col], palette)
        positions = np.arange(len(summary))
        ax.bar(positions, summary[value], color=[colors[name] for name in summary[phenotype_col]], width=0.68, linewidth=0)
        ax.set_xticks(positions)
        ax.set_xticklabels(summary[phenotype_col], rotation=30, ha="right")
    ax.set_ylabel("Fraction expanded" if "fraction" in value else value.replace("_", " "))
    ax.set_xlabel("")
    clean_axes(ax, grid=True)
    return ax


def clone_pseudotime(
    table: pd.DataFrame,
    *,
    label_top: int = 5,
    ax=None,
    log_size: bool = True,
):
    """Clone mean pseudotime vs clone size scatter (from tl.clone_pseudotime)."""

    for column in ("mean_pseudotime", "n_cells"):
        if column not in table.columns:
            raise KeyError(column)
    frame = table.copy()
    ax = _get_ax(ax)
    expanded = frame.get("expanded", pd.Series(False, index=frame.index)).astype(bool)
    for flag, label, color in (
        (False, "singleton", SEMANTIC_COLORS["singleton"]),
        (True, "expanded", SEMANTIC_COLORS["expanded"]),
    ):
        mask = expanded.to_numpy() == flag
        if mask.any():
            ax.scatter(
                frame.loc[mask, "mean_pseudotime"],
                frame.loc[mask, "n_cells"],
                s=np.clip(frame.loc[mask, "n_cells"].to_numpy(dtype=float) * 6, 8, 80),
                c=color,
                alpha=0.75,
                edgecolors="white",
                linewidths=0.3,
                label=label,
            )
    if label_top > 0 and "clone_id" in frame.columns:
        top = frame.nlargest(int(label_top), "n_cells")
        for _, row in top.iterrows():
            ax.annotate(
                str(row["clone_id"]),
                (float(row["mean_pseudotime"]), float(row["n_cells"])),
                xytext=(3, 2),
                textcoords="offset points",
                fontsize=5.2,
            )
    if log_size:
        ax.set_yscale("log")
    ax.set_xlabel("Mean pseudotime")
    ax.set_ylabel("Clone size (cells)")
    clean_axes(ax, grid=True)
    ax.legend(frameon=False)
    return ax


def clonotype_network(data, **kwargs):
    """Styled wrapper around Scirpy's clonotype network plot."""

    from .singlecell import plot_scirpy

    with style("nature"):
        return plot_scirpy(data, "clonotype_network", **kwargs)


def clonotype_modularity(data, **kwargs):
    """Styled wrapper around Scirpy's clonotype modularity plot."""

    from .singlecell import plot_scirpy

    with style("nature"):
        return plot_scirpy(data, "clonotype_modularity", **kwargs)