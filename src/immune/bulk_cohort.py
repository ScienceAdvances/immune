"""Cohort-level bulk repertoire statistics and sequence-level summaries.

All functions are NumPy/Pandas/SciPy native; permutation tests delegate to
scikit-bio when available. Results are tidy tables so they can be exported and
plotted separately by :mod:`immune.plotting_bulk`.
"""

from __future__ import annotations

import itertools
import re
from collections.abc import Sequence
from typing import Any

import numpy as np
import pandas as pd

from .bulk import _gene_level
from .repertoire import (
    DEFAULT_PROPORTION_BINS,
    annotate_clonality_proportion,
    coverage_diversity,
    public_overlap,
)
from .stats import adjust_pvalues


# ---------------------------------------------------------------------------
# Distance-matrix helpers and cohort ordination / permutation tests
# ---------------------------------------------------------------------------

def _square_frame(distances: pd.DataFrame | np.ndarray) -> pd.DataFrame:
    if not isinstance(distances, pd.DataFrame):
        matrix = np.asarray(distances, dtype=float)
        if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
            raise ValueError("distances must be a square distance matrix")
        frame = pd.DataFrame(matrix, index=range(matrix.shape[0]), columns=range(matrix.shape[0]))
    else:
        frame = distances.copy()
    values = frame.to_numpy(dtype=float)
    if values.shape[0] != values.shape[1]:
        raise ValueError("distances must be a square distance matrix")
    if not np.allclose(values, values.T, atol=1e-8):
        raise ValueError("distances must be symmetric")
    if np.any(np.isnan(values)):
        raise ValueError("distances must not contain missing values")
    # Enforce exact symmetry and hollowness (scikit-bio checks exact equality).
    values = (values + values.T) / 2.0
    np.fill_diagonal(values, 0.0)
    frame = pd.DataFrame(values, index=frame.index, columns=frame.index)
    frame.index = frame.index.astype(str)
    frame.columns = frame.index
    return frame


def _distance_metadata(distances, metadata, group, sample_col="sample_id"):
    frame = _square_frame(distances)
    ids = list(frame.index)
    meta = metadata.copy()
    if sample_col not in meta.columns:
        if meta.index.name == sample_col or set(map(str, meta.index)) >= set(ids):
            meta = meta.rename_axis(sample_col).reset_index()
        else:
            raise KeyError(f"metadata must contain {sample_col!r} or use it as the index")
    meta[sample_col] = meta[sample_col].astype(str)
    if group not in meta.columns:
        raise KeyError(f"metadata is missing group column {group!r}")
    aligned = meta.set_index(sample_col)[group].reindex(ids)
    if aligned.isna().any():
        missing = aligned[aligned.isna()].index.tolist()
        raise ValueError(f"metadata is missing samples: {missing}")
    return frame, ids, aligned.astype(str), meta


def pcoa(distances: pd.DataFrame | np.ndarray, *, n_components: int = 2) -> pd.DataFrame:
    """Classical multidimensional scaling (PCoA) of a sample distance matrix."""

    frame = _square_frame(distances)
    values = frame.to_numpy(dtype=float)
    n = values.shape[0]
    if n < 2:
        raise ValueError("PCoA requires at least two samples")
    k = min(int(n_components), n - 1)
    if k < 1:
        raise ValueError("n_components must be at least 1")
    squared = values**2
    row_mean = squared.mean(axis=1, keepdims=True)
    col_mean = squared.mean(axis=0, keepdims=True)
    centered = -0.5 * (squared - row_mean - col_mean + squared.mean())
    eigenvalues, eigenvectors = np.linalg.eigh(centered)
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues = eigenvalues[order]
    eigenvectors = eigenvectors[:, order]
    positive = np.clip(eigenvalues, 0.0, None)
    total = float(positive.sum())
    if total <= 0:
        total = 1.0
    coordinates = eigenvectors[:, :k] * np.sqrt(positive[:k])
    result = pd.DataFrame(
        coordinates,
        index=frame.index,
        columns=[f"PCoA{index + 1}" for index in range(k)],
    )
    result.index.name = "sample_id"
    result.attrs["explained_variance_ratio"] = (positive[:k] / total).tolist()
    result.attrs["eigenvalues"] = eigenvalues.tolist()
    return result


def _permanova_r2(values: np.ndarray, labels: np.ndarray) -> float:
    n = len(labels)
    squared = values**2
    upper = np.triu_indices(n, k=1)
    total = float(squared[upper].sum()) / n
    within = 0.0
    for group in pd.unique(labels):
        index = np.where(labels == group)[0]
        size = len(index)
        if size < 1:
            continue
        block = squared[np.ix_(index, index)]
        within += float(block[np.triu_indices(size, k=1)].sum()) / size
    return float((total - within) / total) if total > 0 else np.nan


def permanova(
    distances: pd.DataFrame | np.ndarray,
    metadata: pd.DataFrame,
    *,
    group: str,
    permutations: int = 999,
    seed: int = 0,
    sample_col: str = "sample_id",
) -> pd.DataFrame:
    """PERMANOVA (Anderson 2001) on a sample distance matrix via scikit-bio."""

    from ._optional import require_dependency

    distance_module = require_dependency("skbio.stats.distance", extra="bulk", feature="PERMANOVA")
    frame, ids, labels, _ = _distance_metadata(distances, metadata, group, sample_col)
    dm = require_dependency("skbio", extra="bulk", feature="PERMANOVA").DistanceMatrix(
        frame.to_numpy(dtype=float), ids=ids
    )
    series = distance_module.permanova(
        dm, labels.to_numpy(dtype=str), permutations=int(permutations), seed=seed
    )
    values = frame.to_numpy(dtype=float)
    return pd.DataFrame(
        [
            {
                "test": "PERMANOVA",
                "group": group,
                "statistic": float(series["test statistic"]),
                "statistic_name": str(series["test statistic name"]),
                "r2": _permanova_r2(values, labels.to_numpy(dtype=str)),
                "p_value": float(series["p-value"]),
                "permutations": int(permutations),
                "n_samples": len(ids),
                "n_groups": int(labels.nunique()),
            }
        ]
    )


def anosim(
    distances: pd.DataFrame | np.ndarray,
    metadata: pd.DataFrame,
    *,
    group: str,
    permutations: int = 999,
    seed: int = 0,
    sample_col: str = "sample_id",
) -> pd.DataFrame:
    """ANOSIM via scikit-bio; returns the R statistic and permutation p-value."""

    from ._optional import require_dependency

    distance_module = require_dependency("skbio.stats.distance", extra="bulk", feature="ANOSIM")
    frame, ids, labels, _ = _distance_metadata(distances, metadata, group, sample_col)
    dm = require_dependency("skbio", extra="bulk", feature="ANOSIM").DistanceMatrix(
        frame.to_numpy(dtype=float), ids=ids
    )
    series = distance_module.anosim(
        dm, labels.to_numpy(dtype=str), permutations=int(permutations), seed=seed
    )
    return pd.DataFrame(
        [
            {
                "test": "ANOSIM",
                "group": group,
                "statistic": float(series["test statistic"]),
                "statistic_name": str(series["test statistic name"]),
                "p_value": float(series["p-value"]),
                "permutations": int(permutations),
                "n_samples": len(ids),
                "n_groups": int(labels.nunique()),
            }
        ]
    )


def permdisp(
    distances: pd.DataFrame | np.ndarray,
    metadata: pd.DataFrame,
    *,
    group: str,
    permutations: int = 999,
    seed: int = 0,
    sample_col: str = "sample_id",
) -> pd.DataFrame:
    """Permutation test for homogeneous within-group dispersion (PERMDISP)."""

    frame, ids, labels, _ = _distance_metadata(distances, metadata, group, sample_col)
    values = frame.to_numpy(dtype=float)
    squared = values**2
    n = len(ids)
    labels_array = labels.to_numpy(dtype=str)
    unique = pd.unique(labels_array)

    def statistic(groups: np.ndarray) -> float:
        distances_to_centroid = np.zeros(n, dtype=float)
        for label in pd.unique(groups):
            index = np.where(groups == label)[0]
            size = len(index)
            block = squared[np.ix_(index, index)]
            term = block.sum() / (2.0 * size * size)
            distances_to_centroid[index] = np.sqrt(np.clip(block.mean(axis=1) - term, 0, None))
        grand = distances_to_centroid.mean()
        ss_between = 0.0
        ss_within = 0.0
        for label in pd.unique(groups):
            member = distances_to_centroid[groups == label]
            ss_between += len(member) * (member.mean() - grand) ** 2
            ss_within += float(((member - member.mean()) ** 2).sum())
        df_between = len(pd.unique(groups)) - 1
        df_within = n - len(pd.unique(groups))
        if df_between <= 0 or df_within <= 0 or ss_within <= 0:
            return np.nan
        return float((ss_between / df_between) / (ss_within / df_within))

    observed = statistic(labels_array)
    rng = np.random.default_rng(seed)
    exceed = 0
    for _ in range(int(permutations)):
        permuted = rng.permutation(labels_array)
        value = statistic(permuted)
        if np.isfinite(value) and np.isfinite(observed) and value >= observed - 1e-12:
            exceed += 1
    p_value = (exceed + 1) / (int(permutations) + 1) if np.isfinite(observed) else np.nan
    return pd.DataFrame(
        [
            {
                "test": "PERMDISP",
                "group": group,
                "statistic": observed,
                "statistic_name": "F",
                "p_value": p_value,
                "permutations": int(permutations),
                "n_samples": n,
                "n_groups": len(unique),
            }
        ]
    )


# ---------------------------------------------------------------------------
# Metadata-aware feature table and group comparisons
# ---------------------------------------------------------------------------

def sample_feature_table(
    abundance: pd.DataFrame,
    *,
    metadata: pd.DataFrame | None = None,
    sample_col: str = "sample_id",
    clone_col: str = "clone_id",
    count_col: str = "count",
    metrics: Sequence[str] = ("observed_features", "shannon", "simpson", "inv_simpson", "pielou_e"),
) -> pd.DataFrame:
    """Build one row per sample with diversity, clonality and metadata columns."""

    from .bulk import skbio_alpha_diversity

    required = {sample_col, clone_col, count_col}
    missing = required.difference(abundance.columns)
    if missing:
        raise KeyError(f"Abundance table is missing columns: {sorted(missing)}")
    table = abundance[[sample_col, clone_col, count_col]].dropna().copy()
    table[sample_col] = table[sample_col].astype(str)
    counts = table.groupby([sample_col, clone_col], observed=True)[count_col].sum().reset_index()
    totals = counts.groupby(sample_col, observed=True)[count_col].transform("sum")
    counts["frequency"] = np.divide(
        counts[count_col],
        totals,
        out=np.zeros(len(counts), dtype=float),
        where=totals.to_numpy() > 0,
    )
    features = (
        counts.groupby(sample_col, observed=True)
        .agg(
            total_count=(count_col, "sum"),
            n_clonotypes=(clone_col, "nunique"),
            max_frequency=("frequency", "max"),
        )
        .reset_index()
    )
    ordered = counts.sort_values([sample_col, "frequency"], ascending=[True, False])
    top10 = ordered.groupby(sample_col, observed=True).head(10)
    features["top10_clone_share"] = top10.groupby(sample_col, observed=True)["frequency"].sum().reindex(
        features[sample_col]
    ).to_numpy()
    diversity = skbio_alpha_diversity(
        abundance, metrics=tuple(metrics), value_col=count_col, round_counts=True
    )
    if not diversity.empty:
        wide = diversity.pivot(index="sample_id", columns="metric", values="value")
        wide.index = wide.index.astype(str)
        wide.columns.name = None
        rename = {
            column: column for column in wide.columns if column in features.columns
        }
        if rename:
            wide = wide.rename(columns={column: f"alpha_{column}" for column in rename})
        features = features.merge(wide.reset_index(), on=sample_col, how="left")
    d50 = coverage_diversity(abundance, percentages=(50,))[["sample_id", "dxx"]].rename(
        columns={"dxx": "d50"}
    )
    d50["sample_id"] = d50["sample_id"].astype(str)
    features = features.merge(d50, on=sample_col, how="left")
    if metadata is not None:
        meta = metadata.copy()
        if sample_col not in meta.columns:
            meta = meta.rename_axis(sample_col).reset_index()
        meta[sample_col] = meta[sample_col].astype(str)
        extra = [column for column in meta.columns if column != sample_col and column not in features]
        features = features.merge(meta[[sample_col, *extra]], on=sample_col, how="left")
    return features


def _two_group_test(values_a, values_b, *, paired=False):
    from scipy import stats as scipy_stats

    a = np.asarray(values_a, dtype=float)
    b = np.asarray(values_b, dtype=float)
    if len(a) < 2 or len(b) < 2:
        return "insufficient", np.nan, np.nan
    if paired:
        difference = a - b
        if np.allclose(difference, 0):
            return "wilcoxon", 0.0, 1.0
        try:
            result = scipy_stats.wilcoxon(difference, zero_method="wilcox", alternative="two-sided")
            return "wilcoxon", float(result.statistic), float(result.pvalue)
        except ValueError:
            return "wilcoxon", np.nan, np.nan
    try:
        result = scipy_stats.mannwhitneyu(a, b, alternative="two-sided")
        return "mannwhitneyu", float(result.statistic), float(result.pvalue)
    except ValueError:
        return "mannwhitneyu", np.nan, np.nan


def test_group_differences(
    data: pd.DataFrame,
    metadata: pd.DataFrame | None = None,
    *,
    group: str,
    metric: str | None = None,
    sample_col: str = "sample_id",
    value_col: str = "value",
    paired_col: str | None = None,
) -> pd.DataFrame:
    """Compare diversity/feature metrics between or among sample groups.

    Long input (``sample_id, metric, value``) is tested metric by metric; wide
    input uses ``metric`` as the value column. Two groups use Mann-Whitney U
    (or Wilcoxon signed-rank when ``paired_col`` is supplied); more groups use
    Kruskal-Wallis (or Friedman when paired). FDR (BH) spans tested metrics.
    """

    from scipy import stats as scipy_stats

    frame = data.copy()
    is_long = {"metric", value_col}.issubset(frame.columns)
    meta = None
    if metadata is not None:
        meta = metadata.copy()
        if sample_col not in meta.columns:
            meta = meta.rename_axis(sample_col).reset_index()
        meta[sample_col] = meta[sample_col].astype(str)
        if group not in meta.columns:
            raise KeyError(f"metadata is missing group column {group!r}")
        keep = [sample_col, group, *([paired_col] if paired_col else [])]
        meta = meta[list(dict.fromkeys(keep))]
    else:
        if group not in frame.columns:
            raise KeyError(f"metadata with {group!r} is required when data lacks the group column")
        keep = [sample_col, group, *([paired_col] if paired_col else [])]
        meta = frame[keep].drop_duplicates().copy()
        meta[sample_col] = meta[sample_col].astype(str)

    if meta[sample_col].duplicated().any():
        raise ValueError("Require one group and pairing record per sample")
    if is_long:
        long = frame[[sample_col, "metric", value_col]].copy()
        long[sample_col] = long[sample_col].astype(str)
        long[value_col] = pd.to_numeric(long[value_col], errors="coerce")
        if metric is not None:
            long = long[long["metric"].eq(metric)]
        if long.empty:
            raise KeyError(f"No rows for metric {metric!r}")
        metrics = list(dict.fromkeys(long["metric"].astype(str)))
        long = long.merge(meta, on=sample_col, how="inner")
    else:
        if metric is not None and metric not in frame.columns:
            raise KeyError(metric)
        chosen = metric or value_col
        if chosen not in frame.columns:
            raise KeyError(f"Column {chosen!r} not found; pass metric=<column>")
        metrics = [chosen]
        long = frame[[sample_col, chosen]].rename(columns={chosen: value_col}).copy()
        long[sample_col] = long[sample_col].astype(str)
        long["metric"] = chosen
        long[value_col] = pd.to_numeric(long[value_col], errors="coerce")
        long = long.merge(meta, on=sample_col, how="inner")

    rows: list[dict[str, object]] = []
    for metric_name in metrics:
        subset = long[long["metric"].astype(str) == metric_name].dropna(
            subset=[value_col, group]
        )
        # Collapse replicate rows at the same sample (e.g. multiple rows) by mean.
        subset = subset.copy()
        subset[group] = subset[group].astype(str)
        keys = [sample_col, group]
        if paired_col:
            keys.append(paired_col)
        subset = subset.groupby(keys, as_index=False, observed=True, dropna=False)[value_col].mean()
        levels = list(dict.fromkeys(subset[group]))
        n_used = len(subset)
        if paired_col:
            # Never silently downgrade to an independent test or average different samples.
            paired = subset.dropna(subset=[paired_col])
            if paired.duplicated([paired_col, group]).any():
                raise ValueError("Multiple samples per pair and condition")
            wide = paired.pivot(index=paired_col, columns=group, values=value_col)
            wide = wide.reindex(columns=levels).dropna()
            n_used = len(wide) * len(levels)
        if len(levels) < 2:
            rows.append(
                {
                    "metric": metric_name,
                    "test": "none",
                    "statistic": np.nan,
                    "p_value": np.nan,
                    "n_samples": n_used,
                    "n_groups": len(levels),
                    "groups": ";".join(levels),
                }
            )
            continue
        if len(levels) == 2:
            if paired_col:
                test_name, statistic, p_value = _two_group_test(
                    wide[levels[0]], wide[levels[1]], paired=True
                )
            else:
                test_name, statistic, p_value = _two_group_test(
                    subset.loc[subset[group].astype(str).eq(levels[0]), value_col],
                    subset.loc[subset[group].astype(str).eq(levels[1]), value_col],
                )
        else:
            if paired_col:
                if wide.shape[0] >= 2 and wide.shape[1] >= 3:
                    try:
                        result = scipy_stats.friedmanchisquare(
                            *[wide[level].to_numpy(dtype=float) for level in levels if level in wide]
                        )
                        test_name, statistic, p_value = "friedman", float(result.statistic), float(
                            result.pvalue
                        )
                    except ValueError:
                        test_name, statistic, p_value = "friedman", np.nan, np.nan
                else:
                    test_name, statistic, p_value = "friedman", np.nan, np.nan
            else:
                samples = [subset.loc[subset[group].astype(str).eq(level), value_col] for level in levels]
                try:
                    result = scipy_stats.kruskal(*samples)
                    test_name, statistic, p_value = "kruskal", float(result.statistic), float(result.pvalue)
                except ValueError:
                    test_name, statistic, p_value = "kruskal", np.nan, np.nan
        rows.append(
            {
                "metric": metric_name,
                "test": test_name,
                "statistic": statistic,
                "p_value": p_value,
                "n_samples": n_used,
                "n_groups": len(levels),
                "groups": ";".join(levels),
            }
        )
    result = pd.DataFrame(rows)
    if not result.empty:
        valid = result["p_value"].notna()
        result["q_value"] = np.nan
        if valid.any():
            result.loc[valid, "q_value"] = adjust_pvalues(result.loc[valid, "p_value"].tolist())
    return result


# ---------------------------------------------------------------------------
# Public combinations, V-J pairing and extended overlap metrics
# ---------------------------------------------------------------------------

def public_combination(
    abundance: pd.DataFrame,
    *,
    sample_col: str = "sample_id",
    clone_col: str = "clone_id",
    count_col: str = "count",
    min_count: float = 0,
    min_frequency: float = 0,
) -> pd.DataFrame:
    """Count clonotypes shared by each exact combination of samples (UpSet input)."""

    columns = ["sample_combination", "samples", "n_samples", "n_clonotypes", "total_count", "mean_frequency"]
    required = {sample_col, clone_col, count_col}
    missing = required.difference(abundance.columns)
    if missing:
        raise KeyError(f"Abundance table is missing columns: {sorted(missing)}")
    table = abundance[[sample_col, clone_col, count_col]].dropna().copy()
    table[sample_col] = table[sample_col].astype(str)
    totals = table.groupby(sample_col, observed=True)[count_col].transform("sum")
    table["frequency"] = np.divide(
        table[count_col],
        totals,
        out=np.zeros(len(table), dtype=float),
        where=totals.to_numpy() > 0,
    )
    table = table[(table[count_col] >= min_count) & (table["frequency"] >= min_frequency)]
    if table.empty:
        return pd.DataFrame(columns=columns)
    per_clone = (
        table.groupby(clone_col, observed=True)
        .agg(
            samples=(sample_col, lambda values: tuple(sorted(set(map(str, values))))),
            total_count=(count_col, "sum"),
            mean_frequency=("frequency", "mean"),
        )
        .reset_index()
    )
    per_clone["sample_combination"] = per_clone["samples"].map(";".join)
    per_clone["n_samples"] = per_clone["samples"].map(len)
    result = (
        per_clone.groupby(["sample_combination", "n_samples"], observed=True)
        .agg(
            n_clonotypes=(clone_col, "nunique"),
            total_count=("total_count", "sum"),
            mean_frequency=("mean_frequency", "mean"),
        )
        .reset_index()
    )
    result["samples"] = result["sample_combination"].map(lambda value: tuple(str(value).split(";")))
    result = result[columns].sort_values(
        ["n_samples", "n_clonotypes"], ascending=[False, False]
    ).reset_index(drop=True)
    return result


def vj_pairing(
    abundance: pd.DataFrame,
    *,
    v_gene: str = "v_call",
    j_gene: str = "j_call",
    level: str = "segment",
    ambiguous: str = "first",
    weighted: bool = True,
    normalize: bool = True,
    format: str = "wide",
    sample_col: str = "sample_id",
    count_col: str = "count",
) -> pd.DataFrame:
    """Compute V-J gene-pair usage per sample (wide matrix or tidy long table)."""

    required = {sample_col, v_gene, j_gene, count_col}
    missing = required.difference(abundance.columns)
    if missing:
        raise KeyError(f"Abundance table is missing columns: {sorted(missing)}")
    if format not in {"wide", "long"}:
        raise ValueError("format must be 'wide' or 'long'")
    table = abundance.dropna(subset=[v_gene, j_gene]).copy()
    table["_v"] = table[v_gene].map(lambda value: _gene_level(value, level, ambiguous))
    table["_j"] = table[j_gene].map(lambda value: _gene_level(value, level, ambiguous))
    table = table.dropna(subset=["_v", "_j"])
    if table.empty:
        return pd.DataFrame()
    table["_weight"] = table[count_col].astype(float) if weighted else 1.0
    grouped = (
        table.groupby([sample_col, "_v", "_j"], observed=True)["_weight"]
        .sum()
        .rename("usage")
        .reset_index()
    )
    if normalize:
        totals = grouped.groupby(sample_col, observed=True)["usage"].transform("sum")
        grouped["usage"] = np.divide(
            grouped["usage"],
            totals,
            out=np.zeros(len(grouped), dtype=float),
            where=totals.to_numpy() > 0,
        )
    grouped = grouped.rename(columns={"_v": "v_gene", "_j": "j_gene"})
    if format == "long":
        return grouped.sort_values([sample_col, "usage"], ascending=[True, False]).reset_index(drop=True)
    wide = grouped.pivot_table(
        index=sample_col, columns=["v_gene", "j_gene"], values="usage", aggfunc="sum", fill_value=0.0
    )
    wide.columns.names = ["v_gene", "j_gene"]
    return wide


def overlap_metrics(
    abundance: pd.DataFrame,
    *,
    metric: str = "jaccard",
    sample_col: str = "sample_id",
    clone_col: str = "clone_id",
    count_col: str = "count",
    min_count: float = 0,
    min_frequency: float = 0,
    alpha: float = 0.5,
    beta: float = 0.5,
) -> pd.DataFrame:
    """Sample-by-sample repertoire similarity for several overlap metrics.

    Presence metrics: ``intersection``, ``jaccard``, ``overlap``,
    ``cosine`` and ``tversky`` (weights ``alpha``/``beta``).
    Abundance metrics: ``morisita`` (Horn-Morisita index) and ``horn`` (alias).
    """

    allowed = {"intersection", "jaccard", "overlap", "cosine", "tversky", "morisita", "horn"}
    if metric not in allowed:
        raise ValueError(f"metric must be one of {sorted(allowed)}")
    if metric in {"intersection", "jaccard", "overlap"}:
        return public_overlap(
            abundance, metric=metric, min_count=min_count, min_frequency=min_frequency
        )
    table = abundance[[sample_col, clone_col, count_col]].dropna().copy()
    table[sample_col] = table[sample_col].astype(str)
    totals = table.groupby(sample_col, observed=True)[count_col].transform("sum")
    table["frequency"] = np.divide(
        table[count_col], totals, out=np.zeros(len(table), dtype=float), where=totals.to_numpy() > 0
    )
    table = table[(table[count_col] >= min_count) & (table["frequency"] >= min_frequency)]
    matrix = table.pivot_table(
        index=sample_col, columns=clone_col, values=count_col, aggfunc="sum", fill_value=0.0
    ).astype(float)
    values = matrix.to_numpy()
    ids = matrix.index
    if metric == "cosine":
        presence = (values > 0).astype(float)
        numerator = presence @ presence.T
        norms = np.linalg.norm(presence, axis=1)
        denominator = np.outer(norms, norms)
        result_values = np.divide(
            numerator, denominator, out=np.zeros_like(numerator), where=denominator > 0
        )
    elif metric == "tversky":
        presence = (values > 0).astype(float)
        shared = presence @ presence.T
        sizes = presence.sum(axis=1)
        only_a = sizes[:, None] - shared
        only_b = sizes[None, :] - shared
        denominator = shared + alpha * only_a + beta * only_b
        result_values = np.divide(
            shared, denominator, out=np.zeros_like(shared), where=denominator > 0
        )
    else:  # Horn-Morita abundance similarity
        totals_vector = values.sum(axis=1)
        cross = values @ values.T
        sq = (values**2).sum(axis=1)
        # 2 * sum(x_i y_i) / ( (sum x^2 / N^2 + sum y^2 / M^2) * N * M )
        nx = totals_vector[:, None]
        ny = totals_vector[None, :]
        term = (sq[:, None] / np.maximum(nx**2, 1e-300)) + (sq[None, :] / np.maximum(ny**2, 1e-300))
        denominator = term * nx * ny
        result_values = np.divide(
            2.0 * cross, denominator, out=np.zeros_like(cross), where=denominator > 0
        )
        np.fill_diagonal(result_values, 1.0)
        result_values = (result_values + result_values.T) / 2.0
    result = pd.DataFrame(result_values, index=ids, columns=ids)
    result.index = result.index.astype(str)
    result.columns = result.index
    return result


# ---------------------------------------------------------------------------
# CDR3 sequence similarity clustering, k-mers, logos and AA properties
# ---------------------------------------------------------------------------

def _levenshtein(a: str, b: str, cutoff: int | None = None) -> int:
    if a == b:
        return 0
    la, lb = len(a), len(b)
    if cutoff is not None and abs(la - lb) > cutoff:
        return cutoff + 1
    if la == 0:
        return lb
    if lb == 0:
        return la
    previous = list(range(lb + 1))
    for i, char_a in enumerate(a, start=1):
        current = [i]
        for j, char_b in enumerate(b, start=1):
            cost = 0 if char_a == char_b else 1
            current.append(min(previous[j] + 1, current[j - 1] + 1, previous[j - 1] + cost))
        if cutoff is not None and min(current) > cutoff:
            return cutoff + 1
        previous = current
    return previous[-1]


def _hamming(a: str, b: str) -> int:
    if len(a) != len(b):
        return 10**9
    return sum(1 for x, y in zip(a, b) if x != y)


def _kmer_distance(a: str, b: str, k: int = 3) -> float:
    if len(a) < k or len(b) < k:
        return 0.0 if a == b else 1.0
    kmers_a = {a[index : index + k] for index in range(len(a) - k + 1)}
    kmers_b = {b[index : index + k] for index in range(len(b) - k + 1)}
    union = kmers_a | kmers_b
    return 1.0 - len(kmers_a & kmers_b) / len(union) if union else 1.0


def cluster_cdr3(
    abundance: pd.DataFrame,
    *,
    sequence_col: str = "junction_aa",
    clone_col: str = "clone_id",
    count_col: str = "count",
    metric: str = "levenshtein",
    threshold: float | None = None,
    max_clones: int | None = None,
) -> pd.DataFrame:
    """Cluster clones into CDR3 similarity families with union-find.

    ``metric`` may be ``hamming``, ``levenshtein``, ``normalized_levenshtein``
    or ``kmer`` (Jaccard distance of 3-mers). Default thresholds are 1 edit for
    Levenshtein/Hamming and 0.3 for normalized/k-mer distances.
    """

    if metric not in {"hamming", "levenshtein", "normalized_levenshtein", "kmer"}:
        raise ValueError(
            "metric must be hamming, levenshtein, normalized_levenshtein or kmer; "
            "use cluster_clonotypes for the optional tcrdist adapter"
        )
    required = {sequence_col, clone_col}
    missing = required.difference(abundance.columns)
    if missing:
        raise KeyError(f"Abundance table is missing columns: {sorted(missing)}")
    if count_col not in abundance.columns:
        table = abundance.copy()
        table["_count"] = 1.0
        count_col = "_count"
    else:
        table = abundance.copy()
    table = table.dropna(subset=[sequence_col, clone_col])
    table[sequence_col] = table[sequence_col].astype(str).str.upper()
    table[clone_col] = table[clone_col].astype(str)
    per_clone = (
        table.groupby(clone_col, observed=True)
        .agg(**{"sequence": (sequence_col, "first"), "total_count": (count_col, "sum")})
        .reset_index()
    )
    if max_clones is not None:
        if max_clones < 1:
            raise ValueError("max_clones must be positive")
        per_clone = per_clone.nlargest(int(max_clones), "total_count").reset_index(drop=True)
    per_clone = per_clone.reset_index(drop=True)
    sequences = per_clone["sequence"].tolist()
    n = len(sequences)
    if threshold is None:
        threshold = {
            "hamming": 1,
            "levenshtein": 1,
            "normalized_levenshtein": 0.2,
            "kmer": 0.3,
        }[metric]
    if metric == "normalized_levenshtein":
        max_edits = None
    elif metric == "kmer":
        max_edits = None
    else:
        max_edits = int(threshold)

    def within_cutoff(a: str, b: str) -> bool:
        if metric == "hamming":
            return _hamming(a, b) <= max_edits
        if metric == "levenshtein":
            return _levenshtein(a, b, cutoff=max_edits) <= max_edits
        if metric == "normalized_levenshtein":
            edit = _levenshtein(a, b)
            return edit / max(len(a), len(b), 1) <= float(threshold)
        return _kmer_distance(a, b) <= float(threshold)

    parent = list(range(n))

    def find(index: int) -> int:
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    for i, j in itertools.combinations(range(n), 2):
        a, b = sequences[i], sequences[j]
        if metric in {"levenshtein", "hamming"} and abs(len(a) - len(b)) > max_edits:
            continue
        if within_cutoff(a, b):
            root_a, root_b = find(i), find(j)
            if root_a != root_b:
                parent[root_b] = root_a
    groups: dict[int, list[int]] = {}
    for index in range(n):
        groups.setdefault(find(index), []).append(index)
    ordered = sorted(
        groups.values(), key=lambda members: -float(per_clone.iloc[members]["total_count"].sum())
    )
    cluster_ids = {}
    rows = []
    for order, members in enumerate(ordered, start=1):
        cluster_id = f"CDR3_{order:04d}"
        block = per_clone.iloc[members]
        representative_index = int(block["total_count"].idxmax())
        representative = per_clone.at[representative_index, "sequence"]
        representative_clone = per_clone.at[representative_index, clone_col]
        cluster_total = float(block["total_count"].sum())
        for index in members:
            cluster_ids[index] = cluster_id
            rows.append(
                {
                    clone_col: per_clone.at[index, clone_col],
                    "sequence": per_clone.at[index, "sequence"],
                    "total_count": float(per_clone.at[index, "total_count"]),
                    "cluster_id": cluster_id,
                    "cluster_size": len(members),
                    "cluster_total_count": cluster_total,
                    "representative": representative,
                    "representative_clone_id": representative_clone,
                    "is_representative": bool(index == representative_index),
                }
            )
    result = pd.DataFrame(rows)
    result = result.sort_values(
        ["cluster_total_count", "total_count"], ascending=[False, False]
    ).reset_index(drop=True)
    return result


def cluster_clonotypes(
    abundance: pd.DataFrame,
    *,
    metric: str = "tcrdist",
    **kwargs: Any,
) -> pd.DataFrame:
    """Adapter for TCRdist-style clustering; tcrdist3 is optional and not required."""

    if metric != "tcrdist":
        return cluster_cdr3(abundance, metric=metric, **kwargs)
    try:  # pragma: no cover - depends on optional external package
        import tcrdist  # noqa: F401
    except ImportError as exc:
        raise ImportError(
            "metric='tcrdist' requires the optional tcrdist3 package "
            "(pip install tcrdist3); use cluster_cdr3(metric='levenshtein') without it"
        ) from exc
    raise NotImplementedError(
        "tcrdist3 is installed but direct TCRrep clustering is not wired in this release; "
        "use cluster_cdr3 or provide precomputed TCRdist distances"
    )


def _kmer_counter(sequence: str, k: int) -> dict[str, int]:
    counts: dict[str, int] = {}
    for index in range(len(sequence) - k + 1):
        kmer = sequence[index : index + k]
        counts[kmer] = counts.get(kmer, 0) + 1
    return counts


def kmer_enrichment(
    abundance: pd.DataFrame,
    *,
    k: int = 5,
    sequence_col: str = "junction_aa",
    sample_col: str = "sample_id",
    count_col: str = "count",
    sample_metadata: pd.DataFrame | None = None,
    group_col: str | None = None,
) -> pd.DataFrame:
    """Per-sample CDR3 k-mer frequencies (count-weighted), optionally with groups."""

    if k < 1:
        raise ValueError("k must be a positive integer")
    required = {sequence_col, sample_col, count_col}
    missing = required.difference(abundance.columns)
    if missing:
        raise KeyError(f"Abundance table is missing columns: {sorted(missing)}")
    table = abundance.dropna(subset=[sequence_col, count_col]).copy()
    table[sequence_col] = table[sequence_col].astype(str).str.upper()
    rows: list[dict[str, object]] = []
    for sample, block in table.groupby(sample_col, observed=True, sort=False):
        total = float(block[count_col].sum())
        counts: dict[str, float] = {}
        for sequence, weight in zip(block[sequence_col], block[count_col], strict=True):
            for kmer, occurrence in _kmer_counter(sequence, int(k)).items():
                counts[kmer] = counts.get(kmer, 0.0) + float(weight) * occurrence
        for kmer, value in counts.items():
            rows.append(
                {
                    "sample_id": str(sample),
                    "kmer": kmer,
                    "count": value,
                    "frequency": value / total if total > 0 else 0.0,
                }
            )
    result = pd.DataFrame(rows, columns=["sample_id", "kmer", "count", "frequency"])
    if sample_metadata is not None and group_col is not None:
        meta = sample_metadata.copy()
        if "sample_id" not in meta.columns:
            meta = meta.rename_axis("sample_id").reset_index()
        meta["sample_id"] = meta["sample_id"].astype(str)
        if group_col not in meta.columns:
            raise KeyError(group_col)
        result = result.merge(meta[["sample_id", group_col]], on="sample_id", how="left")
    return result


def sequence_logo_profile(
    sequences,
    weights=None,
    *,
    alphabet: str | Sequence[str] | None = None,
    sequence_col: str | None = None,
) -> pd.DataFrame:
    """Position frequency matrix and per-position information content (bits)."""

    if isinstance(sequences, pd.DataFrame):
        column = sequence_col or ("junction_aa" if "junction_aa" in sequences else "sequence")
        if column not in sequences:
            raise KeyError(f"sequence column {column!r} not found")
        frame = sequences.dropna(subset=[column])
        seqs = [str(value).upper() for value in frame[column] if str(value)]
        if weights is None and "count" in frame:
            weight_values = frame.loc[
                frame[column].astype(str).str.len() > 0, "count"
            ].to_numpy(dtype=float)
        elif weights is not None:
            weight_values = np.asarray(weights, dtype=float)[
                frame[column].astype(str).str.len().to_numpy() > 0
            ]
        else:
            weight_values = np.ones(len(seqs), dtype=float)
    else:
        seqs = [str(value).upper() for value in sequences if isinstance(value, str) and value]
        weight_values = (
            np.ones(len(seqs), dtype=float) if weights is None else np.asarray(weights, dtype=float)
        )
    seqs = [sequence for sequence in seqs if sequence]
    if not seqs:
        raise ValueError("No non-empty sequences were supplied")
    if len(weight_values) != len(seqs):
        weight_values = np.resize(np.asarray(weight_values, dtype=float), len(seqs))
    observed = sorted(set("".join(seqs)))
    if alphabet is None:
        alphabet_list = list("ACDEFGHIKLMNPQRSTVWY") if set(observed) <= set("ACDEFGHIKLMNPQRSTVWY") else observed
    else:
        alphabet_list = list(alphabet)
    index = {symbol: position for position, symbol in enumerate(alphabet_list)}
    length = max(len(sequence) for sequence in seqs)
    counts = np.zeros((length, len(alphabet_list)), dtype=float)
    for sequence, weight in zip(seqs, weight_values, strict=True):
        for position, symbol in enumerate(sequence):
            if symbol in index:
                counts[position, index[symbol]] += float(weight)
    totals = counts.sum(axis=1, keepdims=True)
    frequencies = np.divide(
        counts, totals, out=np.zeros_like(counts), where=totals > 0
    )
    with np.errstate(divide="ignore", invalid="ignore"):
        entropy = -np.nansum(np.where(frequencies > 0, frequencies * np.log2(frequencies), 0.0), axis=1)
    information = np.clip(np.log2(len(alphabet_list)) - entropy, 0.0, None)
    information[totals.ravel() == 0] = 0.0
    result = pd.DataFrame(frequencies, columns=alphabet_list)
    result.insert(0, "position", np.arange(1, length + 1))
    result["information"] = information
    result.attrs["n_sequences"] = len(seqs)
    return result


_KD_HYDROPHOBICITY = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
_POSITIVE = set("KRH")
_NEGATIVE = set("DE")
_AROMATIC = set("FWY")
_POLAR = set("STNQYC")


def _sequence_properties(sequence: str) -> dict[str, float] | None:
    valid = [symbol for symbol in sequence if symbol in _KD_HYDROPHOBICITY]
    if not valid:
        return None
    length = len(valid)
    return {
        "length": float(len(sequence)),
        "hydrophobicity": float(np.mean([_KD_HYDROPHOBICITY[symbol] for symbol in valid])),
        "net_charge": float(sum(1 for s in valid if s in _POSITIVE) - sum(1 for s in valid if s in _NEGATIVE)),
        "positive_fraction": sum(1 for s in valid if s in _POSITIVE) / length,
        "negative_fraction": sum(1 for s in valid if s in _NEGATIVE) / length,
        "aromatic_fraction": sum(1 for s in valid if s in _AROMATIC) / length,
        "polar_fraction": sum(1 for s in valid if s in _POLAR) / length,
        "charged_fraction": sum(1 for s in valid if s in _POSITIVE or s in _NEGATIVE) / length,
    }


def aa_property_profile(
    abundance: pd.DataFrame,
    *,
    sequence_col: str = "junction_aa",
    sample_col: str = "sample_id",
    count_col: str = "count",
    weighted: bool = True,
) -> pd.DataFrame:
    """Count-weighted CDR3 amino-acid physicochemical property profile per sample."""

    required = {sequence_col, sample_col, count_col}
    missing = required.difference(abundance.columns)
    if missing:
        raise KeyError(f"Abundance table is missing columns: {sorted(missing)}")
    property_names = [
        "length",
        "hydrophobicity",
        "net_charge",
        "positive_fraction",
        "negative_fraction",
        "aromatic_fraction",
        "polar_fraction",
        "charged_fraction",
    ]
    table = abundance.dropna(subset=[sequence_col]).copy()
    table[sequence_col] = table[sequence_col].astype(str).str.upper()
    rows: list[dict[str, float | str]] = []
    for _, row in table.iterrows():
        properties = _sequence_properties(row[sequence_col])
        if properties is None:
            continue
        weight = float(row[count_col]) if weighted else 1.0
        rows.append({"sample_id": str(row[sample_col]), **properties, "_weight": weight})
    columns = ["sample_id", *property_names]
    if not rows:
        return pd.DataFrame(columns=columns)
    frame = pd.DataFrame(rows)
    aggregated = {}
    for sample, block in frame.groupby("sample_id", sort=False):
        weights = block["_weight"].to_numpy(dtype=float)
        row: dict[str, object] = {"sample_id": sample}
        for name in property_names:
            values = block[name].to_numpy(dtype=float)
            row[name] = float(np.average(values, weights=weights)) if weights.sum() > 0 else float(values.mean())
        aggregated[sample] = row
    return pd.DataFrame(list(aggregated.values()))[columns]


# ---------------------------------------------------------------------------
# Clone dynamics (alluvial input)
# ---------------------------------------------------------------------------

def clone_dynamics(
    abundance: pd.DataFrame,
    *,
    sample_order: Sequence[str] | None = None,
    sample_col: str = "sample_id",
    clone_col: str = "clone_id",
    count_col: str = "count",
    bins: dict[str, float] | None = None,
) -> pd.DataFrame:
    """Complete clone-by-sample dynamics table with clonal abundance classes."""

    required = {sample_col, clone_col, count_col}
    missing = required.difference(abundance.columns)
    if missing:
        raise KeyError(f"Abundance table is missing columns: {sorted(missing)}")
    table = abundance[[sample_col, clone_col, count_col]].dropna().copy()
    table[sample_col] = table[sample_col].astype(str)
    table[clone_col] = table[clone_col].astype(str)
    counts = table.groupby([sample_col, clone_col], observed=True)[count_col].sum().reset_index()
    samples = (
        [str(sample) for sample in sample_order]
        if sample_order is not None
        else list(dict.fromkeys(table[sample_col].tolist()))
    )
    missing_samples = set(samples) - set(counts[sample_col])
    if missing_samples:
        raise ValueError(f"sample_order contains unknown samples: {sorted(missing_samples)}")
    clones = sorted(counts[clone_col].unique())
    grid = pd.MultiIndex.from_product([samples, clones], names=[sample_col, clone_col]).to_frame(
        index=False
    )
    merged = grid.merge(counts, on=[sample_col, clone_col], how="left")
    merged[count_col] = merged[count_col].fillna(0.0).astype(float)
    totals = merged.groupby(sample_col, observed=True)[count_col].transform("sum")
    merged["frequency"] = np.divide(
        merged[count_col], totals, out=np.zeros(len(merged), dtype=float), where=totals.to_numpy() > 0
    )
    threshold_bins = bins or DEFAULT_PROPORTION_BINS
    present = merged[merged[count_col] > 0].copy()
    labels: list[str] = []
    merged["bin"] = pd.Series("Not detected", index=merged.index, dtype=object)
    if not present.empty:
        annotated = annotate_clonality_proportion(present, bins=threshold_bins)
        merged.loc[annotated.index, "bin"] = annotated["clonal_prop_bin"].astype(str).to_numpy()
        labels = list(dict.fromkeys(annotated["clonal_prop_bin"].astype(str)))
    categories = list(dict.fromkeys(labels + list(threshold_bins))) + ["Not detected"]
    merged["bin"] = pd.Categorical(merged["bin"], categories=categories, ordered=True)
    return merged.sort_values([sample_col, "frequency"], ascending=[True, False]).reset_index(drop=True)