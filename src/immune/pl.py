"""Plotting: Python-native bulk plots and Scirpy plotting adapters."""

from __future__ import annotations

from typing import Any

import pandas as pd

from .joint_plotting import clone_embedding, phenotype_composition, phenotype_flow
from .plotting import (
    plot_bulk_diversity,
    plot_clonality,
    plot_clone_trajectories,
    plot_coverage_diversity,
    plot_hill_diversity,
    plot_public_repertoire,
    plot_rank_abundance,
    plot_repertoire_overlap,
    plot_segment_usage,
    plot_spectratype,
)
from .singlecell import plot_scirpy
from . import theme
from .theme import (
    PALETTES,
    clean_axes,
    dot_legend,
    figure,
    group_colors,
    palette,
    panel,
    save,
    set_style,
    signif_bracket,
    style,
)
from .plotting_bulk import (
    aa_properties,
    alluvial,
    clone_cluster_summary,
    diversity_box,
    expansion_scatter,
    isotype_bar,
    isotype_flow,
    lineage_tree,
    ma_plot,
    ordination,
    overlap_heatmap,
    rarefaction,
    seqlogo,
    shm_violin,
    specificity_summary,
    upset,
    vj_chord,
    vj_heatmap,
    volcano,
)
from .plotting_sc import (
    cdr3_logo,
    chain_qc,
    clone_distribution,
    clone_highlight,
    clone_pseudotime,
    clone_size_rank,
    clone_state_enrichment,
    expansion_bar,
    expansion_by_phenotype,
    expansion_umap,
)
from .plotting_sc import embedding as embedding

# Cross-module aliases for convenience.
sharing_heatmap = overlap_heatmap
clone_upset = upset

# Scanpy-style plotting names omit the ``plot_`` prefix inside ``iu.pl``.
bulk_diversity = plot_bulk_diversity
clone_trajectories = plot_clone_trajectories
segment_usage = plot_segment_usage
scirpy = plot_scirpy
bulk_repertoire_overlap = plot_repertoire_overlap
bulk_spectratype = plot_spectratype
clonality = plot_clonality
coverage_diversity = plot_coverage_diversity
hill_diversity = plot_hill_diversity
public_overlap = plot_repertoire_overlap
public_repertoire = plot_public_repertoire
rank_abundance = plot_rank_abundance


def alpha_diversity(data, **kwargs: Any):
    return plot_scirpy(data, "alpha_diversity", **kwargs)


def clonal_expansion(data, **kwargs: Any):
    return plot_scirpy(data, "clonal_expansion", **kwargs)


def clonotype_imbalance(data, **kwargs: Any):
    return plot_scirpy(data, "clonotype_imbalance", **kwargs)


def clonotype_modularity(data, **kwargs: Any):
    with theme.style("nature"):
        return plot_scirpy(data, "clonotype_modularity", **kwargs)


def clonotype_network(data, **kwargs: Any):
    with theme.style("nature"):
        return plot_scirpy(data, "clonotype_network", **kwargs)


def group_abundance(data, **kwargs: Any):
    return plot_scirpy(data, "group_abundance", **kwargs)


def repertoire_overlap(data, **kwargs: Any):
    """Plot a bulk distance matrix or Scirpy repertoire overlap."""

    if isinstance(data, pd.DataFrame):
        return plot_repertoire_overlap(data, **kwargs)
    return plot_scirpy(data, "repertoire_overlap", **kwargs)


def spectratype(data, **kwargs: Any):
    """Plot a bulk length table or a Scirpy spectratype."""

    if isinstance(data, pd.DataFrame):
        return plot_spectratype(data, **kwargs)
    return plot_scirpy(data, "spectratype", **kwargs)


repertoire_overlap_sc = repertoire_overlap
spectratype_sc = spectratype


def vdj_usage(data, **kwargs: Any):
    return plot_scirpy(data, "vdj_usage", **kwargs)


__all__ = [
    "PALETTES",
    "aa_properties",
    "alpha_diversity",
    "alluvial",
    "bulk_diversity",
    "bulk_repertoire_overlap",
    "bulk_spectratype",
    "cdr3_logo",
    "chain_qc",
    "clean_axes",
    "clonal_expansion",
    "clonality",
    "clone_cluster_summary",
    "clone_distribution",
    "clone_embedding",
    "clone_highlight",
    "clone_pseudotime",
    "clone_size_rank",
    "clone_state_enrichment",
    "clone_trajectories",
    "clone_upset",
    "clonotype_imbalance",
    "clonotype_modularity",
    "clonotype_network",
    "coverage_diversity",
    "diversity_box",
    "dot_legend",
    "embedding",
    "expansion_bar",
    "expansion_by_phenotype",
    "expansion_scatter",
    "expansion_umap",
    "figure",
    "group_abundance",
    "group_colors",
    "hill_diversity",
    "isotype_bar",
    "isotype_flow",
    "lineage_tree",
    "ma_plot",
    "ordination",
    "overlap_heatmap",
    "palette",
    "panel",
    "phenotype_composition",
    "phenotype_flow",
    "plot_bulk_diversity",
    "plot_clonality",
    "plot_clone_trajectories",
    "plot_coverage_diversity",
    "plot_hill_diversity",
    "plot_public_repertoire",
    "plot_rank_abundance",
    "plot_repertoire_overlap",
    "plot_scirpy",
    "plot_segment_usage",
    "plot_spectratype",
    "public_overlap",
    "public_repertoire",
    "rarefaction",
    "rank_abundance",
    "repertoire_overlap",
    "repertoire_overlap_sc",
    "save",
    "scirpy",
    "segment_usage",
    "seqlogo",
    "set_style",
    "sharing_heatmap",
    "shm_violin",
    "signif_bracket",
    "specificity_summary",
    "spectratype",
    "spectratype_sc",
    "style",
    "theme",
    "upset",
    "vdj_usage",
    "vj_chord",
    "vj_heatmap",
    "volcano",
]
