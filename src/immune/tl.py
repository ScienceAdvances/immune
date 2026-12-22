"""Tools: repertoire statistics, phenotype analysis and mature backend models."""

from .bulk import (
    bulk_summary,
    differential_clonotype_abundance,
    gene_usage,
    rarefaction_curve,
    segment_usage,
    skbio_alpha_diversity,
    skbio_beta_diversity,
    spectratype,
)
from .joint import (
    annotate_bulk_matches,
    clonal_expansion,
    clone_state_enrichment,
    clone_summary,
    match_bulk,
    phenotype_diversity,
)
from .phenotype import phenotype_composition, phenotype_flow, phenotypic_flux
from .repertoire import (
    annotate_clonality_proportion,
    annotate_clonality_rank,
    clonality_proportion,
    clonality_rank,
    coverage_diversity,
    hill_diversity,
    public_overlap,
    public_repertoire,
    rank_abundance,
)
from .singlecell import (
    run_scirpy_repertoire,
    scirpy_define_clonotypes,
    scirpy_summary,
)
from .stats import repertoire_metrics, test_longitudinal_expansion, timecourse
from .tracking import longitudinal_expansion, track_clones

# Concise Scanpy-style names. Explicit backend names remain available when
# analysis scripts need to make provenance visible.
alpha_diversity = skbio_alpha_diversity
beta_diversity = skbio_beta_diversity
differential_abundance = differential_clonotype_abundance
dxx = coverage_diversity
rarefaction = rarefaction_curve
define_clonotypes = scirpy_define_clonotypes
repertoire_summary = scirpy_summary
scirpy_repertoire = run_scirpy_repertoire

from .clonetrack import (
    CloneTrackResult,
    clonetrack_boost,
    clonetrack_expansion,
    clonetrack_pairwise,
    clonetrack_map_cells,
    clonetrack_priming,
    clonetrack_timecourse,
)
from .specificity import (
    bcr_clonotypes,
    clonotype_modularity,
    clonotype_network,
    mutational_load,
    receptor_query,
)
from .bcr import (
    class_switch,
    classify_isotype,
    isotype_usage,
    lineage_trees,
    shm_summary,
)
from .bulk_cohort import (
    aa_property_profile,
    anosim,
    clone_dynamics,
    cluster_cdr3,
    cluster_clonotypes,
    kmer_enrichment,
    overlap_metrics,
    pcoa,
    permdisp,
    permanova,
    public_combination,
    sample_feature_table,
    sequence_logo_profile,
    test_group_differences,
    vj_pairing,
)
from .sc_repertoire import (
    chain_qc_summary,
    clone_distribution,
    clone_pseudotime,
    clone_sharing,
    clone_sharing_combinations,
    clone_size_rank,
    clonal_expansion_summary,
    expansion_by_phenotype,
    isotype_composition,
    rarefy_sc,
    repertoire_diversity,
)
from .specificity_db import (
    annotate_specificity,
    read_mcpas,
    read_specificity_db,
    read_vdjdb,
    specificity_summary,
)

__all__ = [
    "CloneTrackResult",
    "aa_property_profile",
    "alpha_diversity",
    "annotate_bulk_matches",
    "annotate_clonality_proportion",
    "annotate_clonality_rank",
    "annotate_specificity",
    "anosim",
    "bcr_clonotypes",
    "beta_diversity",
    "bulk_summary",
    "chain_qc_summary",
    "class_switch",
    "classify_isotype",
    "clonal_expansion",
    "clonal_expansion_summary",
    "clonality_proportion",
    "clonality_rank",
    "clone_distribution",
    "clone_dynamics",
    "clone_pseudotime",
    "clone_sharing",
    "clone_sharing_combinations",
    "clone_size_rank",
    "clone_state_enrichment",
    "clone_summary",
    "cluster_cdr3",
    "cluster_clonotypes",
    "clonetrack_boost",
    "clonetrack_expansion",
    "clonetrack_pairwise",
    "clonetrack_map_cells",
    "clonetrack_priming",
    "clonetrack_timecourse",
    "clonotype_modularity",
    "clonotype_network",
    "coverage_diversity",
    "define_clonotypes",
    "differential_abundance",
    "differential_clonotype_abundance",
    "dxx",
    "expansion_by_phenotype",
    "gene_usage",
    "hill_diversity",
    "isotype_composition",
    "isotype_usage",
    "kmer_enrichment",
    "lineage_trees",
    "longitudinal_expansion",
    "match_bulk",
    "mutational_load",
    "overlap_metrics",
    "pcoa",
    "permdisp",
    "permanova",
    "phenotype_composition",
    "phenotype_diversity",
    "phenotype_flow",
    "phenotypic_flux",
    "public_combination",
    "public_overlap",
    "public_repertoire",
    "rank_abundance",
    "rarefaction",
    "rarefaction_curve",
    "rarefy_sc",
    "read_mcpas",
    "read_specificity_db",
    "read_vdjdb",
    "receptor_query",
    "repertoire_diversity",
    "repertoire_metrics",
    "repertoire_summary",
    "run_scirpy_repertoire",
    "sample_feature_table",
    "scirpy_define_clonotypes",
    "scirpy_repertoire",
    "scirpy_summary",
    "segment_usage",
    "sequence_logo_profile",
    "shm_summary",
    "skbio_alpha_diversity",
    "skbio_beta_diversity",
    "specificity_summary",
    "spectratype",
    "test_group_differences",
    "test_longitudinal_expansion",
    "timecourse",
    "track_clones",
    "vj_pairing",
]
