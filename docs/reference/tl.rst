``iu.tl``: Tools
================

The tools namespace combines Python-native repertoire tables with thin adapters
to mature statistics and single-cell libraries.

.. currentmodule:: immune.tl

Bulk summaries and diversity
----------------------------

.. autosummary::
   :toctree: generated

   bulk_summary
   alpha_diversity
   beta_diversity
   coverage_diversity
   dxx
   hill_diversity
   repertoire_metrics
   rarefaction
   rarefaction_curve

Clonality, genes and public repertoires
----------------------------------------

.. autosummary::
   :toctree: generated

   annotate_clonality_proportion
   annotate_clonality_rank
   clonality_proportion
   clonality_rank
   rank_abundance
   gene_usage
   segment_usage
   spectratype
   public_repertoire
   public_overlap

Longitudinal and differential analysis
--------------------------------------

.. autosummary::
   :toctree: generated

   longitudinal_expansion
   CloneTrackResult
   clonetrack_map_cells
   clonetrack_pairwise
   clonetrack_expansion
   clonetrack_priming
   clonetrack_boost
   clonetrack_timecourse
   test_longitudinal_expansion
   timecourse
   track_clones
   differential_abundance
   differential_clonotype_abundance

Phenotype analysis
------------------

.. autosummary::
   :toctree: generated

   phenotype_composition
   phenotype_flow
   phenotypic_flux
   phenotype_diversity
   clone_state_enrichment

Native RNA/VDJ joint analysis
-----------------------------

.. autosummary::
   :toctree: generated

   define_clonotypes
   clone_summary
   clonal_expansion
   match_bulk
   annotate_bulk_matches

Single-cell receptor backends
-----------------------------

.. autosummary::
   :toctree: generated

   scirpy_define_clonotypes
   scirpy_summary
   scirpy_repertoire

Best-practice receptor analysis
-------------------------------

.. autosummary::
   :toctree: generated

   receptor_query
   bcr_clonotypes
   mutational_load
   clonotype_network
   clonotype_modularity

Cohort statistics and sequence summaries
----------------------------------------

.. autosummary::
   :toctree: generated

   pcoa
   permanova
   anosim
   permdisp
   sample_feature_table
   test_group_differences
   public_combination
   vj_pairing
   overlap_metrics
   cluster_cdr3
   cluster_clonotypes
   kmer_enrichment
   sequence_logo_profile
   aa_property_profile
   clone_dynamics

BCR-specific summaries
----------------------

.. autosummary::
   :toctree: generated

   classify_isotype
   isotype_usage
   class_switch
   shm_summary
   lineage_trees

Antigen-specificity databases
-----------------------------

.. autosummary::
   :toctree: generated

   read_vdjdb
   read_mcpas
   read_specificity_db
   annotate_specificity
   specificity_summary

Single-cell repertoire summaries
--------------------------------

.. autosummary::
   :toctree: generated

   chain_qc_summary
   repertoire_diversity
   clonal_expansion_summary
   clone_size_rank
   clone_sharing
   clone_sharing_combinations
   clone_distribution
   expansion_by_phenotype
   rarefy_sc
   isotype_composition
   clone_pseudotime
