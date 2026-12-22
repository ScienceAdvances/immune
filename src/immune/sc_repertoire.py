"""Single-cell TCR/BCR repertoire summaries built on native AIRR AnnData/MuData."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd

from ._objects import record
from ._optional import require_dependency
from .bulk_cohort import public_combination
from .bcr import classify_isotype
from .repertoire import DEFAULT_PROPORTION_BINS


def _obs_frame(data, *, airr_mod="airr", gex_mod="gex") -> pd.DataFrame:
    """Cell-level observations from an AIRR AnnData/MuData or an existing table."""

    if isinstance(data, pd.DataFrame):
        frame = data.copy()
        frame.index = frame.index.astype(str)
        if "cell_id" not in frame.columns:
            frame["cell_id"] = frame.index
        return frame
    from ._objects import airr_data

    adata = airr_data(data, airr_mod)
    frame = adata.obs.copy()
    if hasattr(data, "mod") and gex_mod in data.mod:
        gex = data.mod[gex_mod]
        for column in gex.obs:
            values = gex.obs[column].reindex(frame.index)
            if column not in frame:
                frame[column] = values
            else:
                frame[column] = frame[column].combine_first(values)
    frame["cell_id"] = frame.index.astype(str)
    return frame


def _require_columns(frame: pd.DataFrame, columns: Sequence[str]) -> None:
    missing = [column for column in columns if column not in frame.columns]
    if missing:
        raise KeyError(f"Cell annotations are missing columns: {missing}")


def _clean_clone(frame: pd.DataFrame, clone_key: str) -> pd.DataFrame:
    valid = frame.dropna(subset=[clone_key]).copy()
    valid[clone_key] = valid[clone_key].astype(str)
    valid = valid[~valid[clone_key].isin(["None", "nan", "NaN", ""])]
    return valid


# ---------------------------------------------------------------------------
# Chain QC and diversity / expansion summaries
# ---------------------------------------------------------------------------

def chain_qc_summary(
    data,
    *,
    groupby: str = "sample_id",
    receptor_type_col: str = "receptor_type",
    chain_pairing_col: str = "chain_pairing",
    airr_mod: str = "airr",
    gex_mod: str = "gex",
    key_added: str = "chain_qc_summary",
) -> pd.DataFrame:
    """Per-group chain pairing / receptor type composition of AIRR cells."""

    native = not isinstance(data, pd.DataFrame)
    if native:
        from ._objects import airr_data, sync_obs

        adata = airr_data(data, airr_mod)
        if chain_pairing_col not in adata.obs or receptor_type_col not in adata.obs:
            ir = require_dependency("scirpy", extra="singlecell", feature="Chain QC summary")
            ir.pp.index_chains(adata)
            ir.tl.chain_qc(adata)
            sync_obs(data, airr_mod)
    frame = _obs_frame(data, airr_mod=airr_mod, gex_mod=gex_mod)
    _require_columns(frame, [groupby, receptor_type_col, chain_pairing_col])
    valid = frame.dropna(subset=[groupby, receptor_type_col, chain_pairing_col]).copy()
    for column in (receptor_type_col, chain_pairing_col):
        valid[column] = valid[column].astype(str)
    table = (
        valid.groupby([groupby, receptor_type_col, chain_pairing_col], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
    )
    totals = table.groupby(groupby, observed=True)["n_cells"].transform("sum")
    table["fraction"] = np.divide(
        table["n_cells"], totals, out=np.zeros(len(table)), where=totals.to_numpy() > 0
    )
    table = table.rename(
        columns={receptor_type_col: "receptor_type", chain_pairing_col: "chain_pairing"}
    )
    table = table[[groupby, "receptor_type", "chain_pairing", "n_cells", "fraction"]]
    if native:
        record(
            data,
            key_added,
            table,
            params={
                "groupby": groupby,
                "receptor_type_col": receptor_type_col,
                "chain_pairing_col": chain_pairing_col,
            },
        )
    return table


def _diversity_from_sizes(sizes: np.ndarray, metrics: Sequence[str]) -> dict[str, float]:
    sizes = np.asarray(sizes, dtype=float)
    sizes = sizes[sizes > 0]
    total = float(sizes.sum())
    richness = int(len(sizes))
    result: dict[str, float] = {}
    if total <= 0 or richness == 0:
        return {metric: np.nan for metric in metrics}
    probabilities = sizes / total
    shannon = float(-np.sum(probabilities * np.log(probabilities)))
    dominance = float(np.sum(probabilities**2))
    values = {
        "richness": float(richness),
        "shannon": shannon,
        "inv_simpson": float(1.0 / dominance) if dominance > 0 else np.nan,
        "simpson": float(1.0 - dominance),
        "pielou_e": float(shannon / np.log(richness)) if richness > 1 else 0.0,
        "clonality": float(1.0 - shannon / np.log(richness)) if richness > 1 else 0.0,
    }
    ordered = np.sort(probabilities)[::-1]
    cumulative = np.cumsum(ordered)
    position = int(np.searchsorted(cumulative + 1e-12, 0.5, side="left")) + 1
    values["d50"] = float(min(position, richness))
    for name in metrics:
        result[name] = values.get(name, np.nan)
    return result


def repertoire_diversity(
    data,
    *,
    groupby: str = "sample_id",
    clone_key: str = "clone_id",
    metrics: Sequence[str] = ("richness", "shannon", "inv_simpson", "pielou_e", "d50", "clonality"),
    count_col: str | None = None,
    airr_mod: str = "airr",
    gex_mod: str = "gex",
    key_added: str = "repertoire_diversity",
) -> pd.DataFrame:
    """Single-cell clonal diversity per group (cells are the count unit).

    ``data`` may be a native object, a cell-level table, or a tidy count table
    with ``groupby``, ``clone_key`` and ``count`` columns (e.g. from
    :func:`rarefy_sc`).
    """

    native = not isinstance(data, pd.DataFrame)
    using_counts = False
    if isinstance(data, pd.DataFrame):
        candidate_count = count_col or "count"
        if (
            candidate_count in data.columns
            and groupby in data.columns
            and clone_key in data.columns
            and not data.duplicated([groupby, clone_key]).any()
            and "cell_id" not in data.columns
        ):
            counts = data[[groupby, clone_key, candidate_count]].dropna().rename(
                columns={candidate_count: "_count"}
            )
            counts["_count"] = pd.to_numeric(counts["_count"], errors="coerce").fillna(0.0)
            using_counts = True
            frame = None
    if not using_counts:
        if native:
            from ._objects import cell_obs

            frame = cell_obs(data, airr_mod=airr_mod, gex_mod=gex_mod, clone_key=clone_key)
        else:
            frame = _obs_frame(data, airr_mod=airr_mod, gex_mod=gex_mod)
        _require_columns(frame, [groupby, clone_key])
        frame = _clean_clone(frame.dropna(subset=[groupby]), clone_key)
        counts = (
            frame.groupby([groupby, clone_key], observed=True)
            .size()
            .rename("_count")
            .reset_index()
        )
    rows: list[dict[str, object]] = []
    for group, block in counts.groupby(groupby, observed=True, sort=False):
        sizes = block["_count"].to_numpy(dtype=float)
        values = _diversity_from_sizes(sizes, metrics)
        for metric_name, value in values.items():
            rows.append(
                {
                    groupby: group,
                    "metric": metric_name,
                    "value": float(value),
                    "n_cells": int(sizes.sum()),
                    "n_clones": int((sizes > 0).sum()),
                }
            )
    result = pd.DataFrame(rows, columns=[groupby, "metric", "value", "n_cells", "n_clones"])
    if native:
        record(
            data,
            key_added,
            result,
            params={
                "groupby": groupby,
                "clone_key": clone_key,
                "metrics": list(metrics),
                "count_unit": "cell",
            },
        )
    return result


def clonal_expansion_summary(
    data,
    *,
    groupby: str = "sample_id",
    clone_key: str = "clone_id",
    min_cells: int = 2,
    large_cells: int = 5,
    airr_mod: str = "airr",
    gex_mod: str = "gex",
    key_added: str = "clonal_expansion_summary",
) -> pd.DataFrame:
    """Per-group clonal expansion classes: singleton, expanded and large clones."""

    if min_cells < 2:
        raise ValueError("min_cells must be at least two")
    if large_cells <= min_cells:
        raise ValueError("large_cells must be greater than min_cells")
    native = not isinstance(data, pd.DataFrame)
    if native:
        from ._objects import cell_obs

        frame = cell_obs(data, airr_mod=airr_mod, gex_mod=gex_mod, clone_key=clone_key)
    else:
        frame = _obs_frame(data, airr_mod=airr_mod, gex_mod=gex_mod)
    _require_columns(frame, [groupby, clone_key])
    frame = _clean_clone(frame.dropna(subset=[groupby]), clone_key)
    sizes = (
        frame.groupby([groupby, clone_key], observed=True)
        .size()
        .rename("clone_size")
        .reset_index()
    )

    def status(size: int) -> str:
        if size >= large_cells:
            return "large"
        if size >= min_cells:
            return "expanded"
        return "singleton"

    sizes["status"] = pd.Categorical(
        sizes["clone_size"].map(status), categories=["singleton", "expanded", "large"], ordered=True
    )
    summary = (
        sizes.groupby([groupby, "status"], observed=False)
        .agg(n_clones=(clone_key, "nunique"), n_cells=("clone_size", "sum"))
        .reset_index()
    )
    totals = summary.groupby(groupby, observed=True)[["n_clones", "n_cells"]].transform("sum")
    summary["clone_fraction"] = summary["n_clones"] / totals["n_clones"]
    summary["cell_fraction"] = summary["n_cells"] / totals["n_cells"]
    summary = summary[[groupby, "status", "n_clones", "n_cells", "cell_fraction", "clone_fraction"]]
    if native:
        record(
            data,
            key_added,
            summary,
            params={
                "groupby": groupby,
                "clone_key": clone_key,
                "min_cells": min_cells,
                "large_cells": large_cells,
                "count_unit": "cell",
            },
        )
    return summary


def clone_size_rank(
    data,
    *,
    groupby: str = "sample_id",
    clone_key: str = "clone_id",
    airr_mod: str = "airr",
    gex_mod: str = "gex",
    key_added: str = "clone_size_rank",
) -> pd.DataFrame:
    """Per-group clone sizes ranked from largest to smallest (log-log rank plot)."""

    native = not isinstance(data, pd.DataFrame)
    if native:
        from ._objects import cell_obs

        frame = cell_obs(data, airr_mod=airr_mod, gex_mod=gex_mod, clone_key=clone_key)
    else:
        frame = _obs_frame(data, airr_mod=airr_mod, gex_mod=gex_mod)
    _require_columns(frame, [groupby, clone_key])
    frame = _clean_clone(frame.dropna(subset=[groupby]), clone_key)
    table = (
        frame.groupby([groupby, clone_key], observed=True)
        .size()
        .rename("count")
        .reset_index()
    )
    totals = table.groupby(groupby, observed=True)["count"].transform("sum")
    table["frequency"] = table["count"] / totals
    table = table.sort_values([groupby, "count", clone_key], ascending=[True, False, True])
    table["rank"] = table.groupby(groupby, observed=True).cumcount() + 1
    table = table.rename(columns={clone_key: "clone_id"})[
        [groupby, "clone_id", "count", "frequency", "rank"]
    ].reset_index(drop=True)
    if native:
        record(data, key_added, table, params={"groupby": groupby, "count_unit": "cell"})
    return table


# ---------------------------------------------------------------------------
# Clone sharing and spatial distribution
# ---------------------------------------------------------------------------

def _clone_by_group_counts(frame: pd.DataFrame, groupby: str, clone_key: str) -> pd.DataFrame:
    counts = (
        frame.groupby([groupby, clone_key], observed=True)
        .size()
        .rename("count")
        .reset_index()
    )
    matrix = counts.pivot(index=groupby, columns=clone_key, values="count").fillna(0.0)
    matrix.index = matrix.index.astype(str)
    return matrix


def clone_sharing(
    data,
    *,
    groupby: str = "sample_id",
    clone_key: str = "clone_id",
    metric: str = "jaccard",
    airr_mod: str = "airr",
    gex_mod: str = "gex",
    key_added: str = "clone_sharing",
) -> pd.DataFrame:
    """Pairwise clone sharing between groups (tissues, samples, cell types).

    Metrics: ``jaccard``, ``overlap`` (overlap coefficient), ``count``
    (shared clone count) or ``morisita`` (Horn-Morita abundance similarity).
    """

    allowed = {"jaccard", "overlap", "count", "morisita"}
    if metric not in allowed:
        raise ValueError(f"metric must be one of {sorted(allowed)}")
    native = not isinstance(data, pd.DataFrame)
    if native:
        from ._objects import cell_obs

        frame = cell_obs(data, airr_mod=airr_mod, gex_mod=gex_mod, clone_key=clone_key)
    else:
        frame = _obs_frame(data, airr_mod=airr_mod, gex_mod=gex_mod)
    _require_columns(frame, [groupby, clone_key])
    frame = _clean_clone(frame.dropna(subset=[groupby]), clone_key)
    matrix = _clone_by_group_counts(frame, groupby, clone_key)
    values = matrix.to_numpy(dtype=float)
    presence = (values > 0).astype(float)
    shared = presence @ presence.T
    sizes = presence.sum(axis=1)
    if metric == "count":
        result_values = shared
    elif metric == "jaccard":
        denominator = sizes[:, None] + sizes[None, :] - shared
        result_values = np.divide(shared, denominator, out=np.zeros_like(shared), where=denominator > 0)
    elif metric == "overlap":
        denominator = np.minimum(sizes[:, None], sizes[None, :])
        result_values = np.divide(shared, denominator, out=np.zeros_like(shared), where=denominator > 0)
    else:
        totals = values.sum(axis=1)
        cross = values @ values.T
        squared = (values**2).sum(axis=1)
        nx = totals[:, None]
        ny = totals[None, :]
        term = squared[:, None] / np.maximum(nx**2, 1e-300) + squared[None, :] / np.maximum(ny**2, 1e-300)
        denominator = term * nx * ny
        result_values = np.divide(
            2.0 * cross, denominator, out=np.zeros_like(cross), where=denominator > 0
        )
        np.fill_diagonal(result_values, 1.0)
    result = pd.DataFrame(result_values, index=matrix.index, columns=matrix.index)
    result.index.name = groupby
    result.columns.name = groupby
    if native:
        record(
            data,
            key_added,
            result.reset_index(),
            params={"groupby": groupby, "metric": metric, "count_unit": "cell"},
        )
    return result


def clone_sharing_combinations(
    data,
    *,
    groupby: str = "sample_id",
    clone_key: str = "clone_id",
    airr_mod: str = "airr",
    gex_mod: str = "gex",
    key_added: str = "clone_sharing_combinations",
) -> pd.DataFrame:
    """Exact clone-sharing combinations across groups (UpSet plot input)."""

    native = not isinstance(data, pd.DataFrame)
    if native:
        from ._objects import cell_obs

        frame = cell_obs(data, airr_mod=airr_mod, gex_mod=gex_mod, clone_key=clone_key)
    else:
        frame = _obs_frame(data, airr_mod=airr_mod, gex_mod=gex_mod)
    _require_columns(frame, [groupby, clone_key])
    frame = _clean_clone(frame.dropna(subset=[groupby]), clone_key)
    abundance = (
        frame.groupby([groupby, clone_key], observed=True)
        .size()
        .rename("count")
        .reset_index()
        .rename(columns={groupby: "sample_id", clone_key: "clone_id"})
    )
    result = public_combination(abundance)
    if native:
        record(data, key_added, result, params={"groupby": groupby, "count_unit": "cell"})
    return result


def clone_distribution(
    data,
    *,
    groupby: str = "sample_id",
    clone_key: str = "clone_id",
    top_n: int = 20,
    clones: Sequence[str] | None = None,
    other_label: str = "Other",
    airr_mod: str = "airr",
    gex_mod: str = "gex",
    key_added: str = "clone_distribution",
) -> pd.DataFrame:
    """Distribution of top expanded clones across groups (100% stacked-bar input)."""

    native = not isinstance(data, pd.DataFrame)
    if native:
        from ._objects import cell_obs

        frame = cell_obs(data, airr_mod=airr_mod, gex_mod=gex_mod, clone_key=clone_key)
    else:
        frame = _obs_frame(data, airr_mod=airr_mod, gex_mod=gex_mod)
    _require_columns(frame, [groupby, clone_key])
    frame = _clean_clone(frame.dropna(subset=[groupby]), clone_key)
    counts = (
        frame.groupby([groupby, clone_key], observed=True)
        .size()
        .rename("count")
        .reset_index()
    )
    groups = list(dict.fromkeys(counts[groupby].astype(str)))
    totals = counts.groupby(groupby, observed=True)["count"].sum()
    if clones is not None:
        selected = [str(clone) for clone in clones]
    else:
        if top_n < 1:
            raise ValueError("top_n must be positive")
        ranking = (
            counts.groupby(clone_key, observed=True)["count"].sum().sort_values(ascending=False)
        )
        selected = [str(clone) for clone in ranking.head(int(top_n)).index]
    selected_set = set(selected)
    tables: list[pd.DataFrame] = []
    for group in groups:
        block = counts[counts[groupby].astype(str) == group].copy()
        block[clone_key] = block[clone_key].astype(str)
        total = float(totals.get(group, 0))
        top_block = block[block[clone_key].isin(selected_set)].copy()
        top_block["rank"] = top_block[clone_key].map({name: i + 1 for i, name in enumerate(selected)})
        top_block["is_other"] = False
        other_count = total - float(top_block["count"].sum())
        other = pd.DataFrame(
            [
                {
                    groupby: group,
                    clone_key: other_label,
                    "count": other_count,
                    "rank": np.nan,
                    "is_other": True,
                }
            ]
        )
        combined = pd.concat([top_block[[groupby, clone_key, "count", "rank", "is_other"]], other], ignore_index=True)
        combined["fraction"] = combined["count"].astype(float) / total if total > 0 else 0.0
        combined = combined.sort_values(["rank", "count"], ascending=[True, False], na_position="last")
        tables.append(combined)
    result = (
        pd.concat(tables, ignore_index=True)
        if tables
        else pd.DataFrame(columns=[groupby, clone_key, "count", "rank", "is_other", "fraction"])
    )
    result = result[[groupby, clone_key, "count", "rank", "is_other", "fraction"]]
    if native:
        record(
            data,
            key_added,
            result,
            params={"groupby": groupby, "top_n": top_n, "clones": selected, "count_unit": "cell"},
        )
    return result


def expansion_by_phenotype(
    data,
    *,
    phenotype_col: str = "cell_state",
    groupby: str = "sample_id",
    clone_key: str = "clone_id",
    min_cells: int = 2,
    airr_mod: str = "airr",
    gex_mod: str = "gex",
    key_added: str = "expansion_by_phenotype",
) -> pd.DataFrame:
    """Fraction of expanded clones and cells within each cell phenotype/state."""

    if min_cells < 2:
        raise ValueError("min_cells must be at least two")
    native = not isinstance(data, pd.DataFrame)
    if native:
        from ._objects import cell_obs

        frame = cell_obs(data, airr_mod=airr_mod, gex_mod=gex_mod, clone_key=clone_key)
    else:
        frame = _obs_frame(data, airr_mod=airr_mod, gex_mod=gex_mod)
    _require_columns(frame, [groupby, clone_key, phenotype_col])
    frame = _clean_clone(frame.dropna(subset=[groupby, phenotype_col]), clone_key)
    frame["_clone_size"] = frame.groupby([groupby, clone_key], observed=True)[clone_key].transform("size")
    frame["_expanded"] = frame["_clone_size"].ge(min_cells)
    grouped = frame.groupby([groupby, phenotype_col], observed=True).agg(
        n_cells=("cell_id", "size"),
        n_clones=(clone_key, "nunique"),
        n_expanded_cells=("_expanded", "sum"),
        n_expanded_clones=(clone_key, lambda values: values[frame.loc[values.index, "_expanded"]].nunique()),
    ).reset_index()
    grouped["n_expanded_cells"] = grouped["n_expanded_cells"].astype(int)
    grouped["expanded_cell_fraction"] = grouped["n_expanded_cells"] / grouped["n_cells"]
    grouped["expanded_clone_fraction"] = grouped["n_expanded_clones"] / grouped["n_clones"]
    result = grouped.rename(columns={phenotype_col: "phenotype"})[
        [
            groupby,
            "phenotype",
            "n_cells",
            "n_clones",
            "n_expanded_cells",
            "n_expanded_clones",
            "expanded_cell_fraction",
            "expanded_clone_fraction",
        ]
    ]
    if native:
        record(
            data,
            key_added,
            result,
            params={"groupby": groupby, "phenotype_col": phenotype_col, "min_cells": min_cells},
        )
    return result


def rarefy_sc(
    data,
    *,
    groupby: str = "sample_id",
    clone_key: str = "clone_id",
    depth: str | int = "min",
    n_iter: int = 1,
    seed: int = 0,
    airr_mod: str = "airr",
    gex_mod: str = "gex",
    key_added: str = "rarefied_clones",
) -> pd.DataFrame:
    """Downsample cells per group to a common depth and return clone counts."""

    if n_iter < 1:
        raise ValueError("n_iter must be at least 1")
    native = not isinstance(data, pd.DataFrame)
    if native:
        from ._objects import cell_obs

        frame = cell_obs(data, airr_mod=airr_mod, gex_mod=gex_mod, clone_key=clone_key)
    else:
        frame = _obs_frame(data, airr_mod=airr_mod, gex_mod=gex_mod)
    _require_columns(frame, [groupby, clone_key])
    frame = _clean_clone(frame.dropna(subset=[groupby]), clone_key)
    group_sizes = frame.groupby(groupby, observed=True).size()
    if depth == "min":
        target = int(group_sizes.min())
    elif depth == "median":
        target = int(group_sizes.median())
    else:
        target = int(depth)
    if target < 1:
        raise ValueError("depth must be at least 1")
    too_small = group_sizes[group_sizes < target]
    if not too_small.empty:
        raise ValueError(
            f"depth={target} exceeds the smallest group size ({int(group_sizes.min())}); "
            f"groups below depth: {too_small.index.astype(str).tolist()}"
        )
    rng = np.random.default_rng(seed)
    tables: list[pd.DataFrame] = []
    for iteration in range(int(n_iter)):
        for group, block in frame.groupby(groupby, observed=True, sort=False):
            values = block[clone_key].to_numpy()
            if int(group_sizes.loc[group]) > target:
                chosen = rng.choice(len(values), size=target, replace=False)
                values = values[chosen]
            counts = pd.Series(values).value_counts()
            tables.append(
                pd.DataFrame(
                    {
                        groupby: group,
                        clone_key: counts.index.astype(str),
                        "count": counts.to_numpy(dtype=float),
                        "iteration": iteration,
                    }
                )
            )
    result = pd.concat(tables, ignore_index=True)
    if n_iter == 1:
        result = result.drop(columns="iteration")
    if native:
        record(
            data,
            key_added,
            result,
            params={"groupby": groupby, "depth": target, "n_iter": n_iter, "seed": seed},
        )
    return result


# ---------------------------------------------------------------------------
# BCR single-cell summaries: isotype composition, SHM, lineage trees, pseudotime
# ---------------------------------------------------------------------------

def isotype_composition(
    data,
    *,
    groupby: str = "sample_id",
    isotype_col: str = "c_call",
    airr_mod: str = "airr",
    key_added: str = "isotype_composition",
) -> pd.DataFrame:
    """Cell-level BCR isotype composition per group (one count per cell)."""

    native = not isinstance(data, pd.DataFrame)
    if native:
        from .get import chain_table

        chains = chain_table(data, airr_mod=airr_mod)
    else:
        chains = data.copy()
    if isotype_col not in chains.columns:
        raise KeyError(f"Column {isotype_col!r} is required for isotype composition")
    if groupby not in chains.columns:
        raise KeyError(groupby)
    if "cell_id" not in chains.columns:
        chains["cell_id"] = [f"cell_{index}" for index in range(len(chains))]
    table = chains.dropna(subset=[isotype_col, groupby]).copy()
    table["isotype"] = table[isotype_col].map(classify_isotype)
    table = table.dropna(subset=["isotype"])
    if table.empty:
        raise ValueError("No isotype calls could be classified")
    cells = table.drop_duplicates(["cell_id", "isotype"])
    summary = (
        cells.groupby([groupby, "isotype"], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
    )
    totals = summary.groupby(groupby, observed=True)["n_cells"].transform("sum")
    summary["fraction"] = summary["n_cells"] / totals
    if native:
        record(data, key_added, summary, params={"groupby": groupby, "count_unit": "cell"})
    return summary


def clone_pseudotime(
    data,
    *,
    pseudotime_key: str = "pseudotime",
    clone_key: str = "clone_id",
    min_cells: int = 1,
    airr_mod: str = "airr",
    gex_mod: str = "gex",
    key_added: str = "clone_pseudotime",
) -> pd.DataFrame:
    """Per-clone pseudotime summary from an existing trajectory annotation."""

    frame = _obs_frame(data, airr_mod=airr_mod, gex_mod=gex_mod)
    _require_columns(frame, [clone_key, pseudotime_key])
    valid = _clean_clone(frame.dropna(subset=[pseudotime_key]), clone_key)
    valid[pseudotime_key] = pd.to_numeric(valid[pseudotime_key], errors="coerce")
    valid = valid.dropna(subset=[pseudotime_key])
    if valid.empty:
        raise ValueError("No cells have both a clonotype and a numeric pseudotime")
    grouped = valid.groupby(clone_key, observed=True)[pseudotime_key].agg(
        n_cells="size", mean_pseudotime="mean", sd_pseudotime="std", min_pseudotime="min", max_pseudotime="max"
    ).reset_index()
    grouped = grouped[grouped["n_cells"] >= int(min_cells)].copy()
    grouped["expanded"] = grouped["n_cells"].ge(2)
    grouped = grouped.rename(columns={clone_key: "clone_id"})
    grouped = grouped[
        [
            "clone_id",
            "n_cells",
            "mean_pseudotime",
            "sd_pseudotime",
            "min_pseudotime",
            "max_pseudotime",
            "expanded",
        ]
    ].sort_values("mean_pseudotime").reset_index(drop=True)
    if not isinstance(data, pd.DataFrame):
        record(
            data,
            key_added,
            grouped,
            params={"pseudotime_key": pseudotime_key, "min_cells": min_cells},
        )
    return grouped