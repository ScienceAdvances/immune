``iu.pl``: Plotting
===================

Bulk functions accept result DataFrames. Single-cell functions forward to the
installed Scirpy plotting API.

.. currentmodule:: immune.pl

Bulk plots
----------

.. autosummary::
   :toctree: generated

   bulk_diversity
   clonality
   clone_trajectories
   coverage_diversity
   hill_diversity
   public_overlap
   public_repertoire
   rank_abundance
   segment_usage
   spectratype
   repertoire_overlap

Single-cell plots
-----------------

.. autosummary::
   :toctree: generated

   alpha_diversity
   clonal_expansion
   clonotype_imbalance
   clonotype_modularity
   clonotype_network
   embedding
   group_abundance
   vdj_usage
   clone_embedding
   phenotype_composition
   phenotype_flow

Publication styling and export
------------------------------

.. autosummary::
   :toctree: generated

   style
   set_style
   palette
   group_colors
   figure
   panel
   save
   clean_axes
   dot_legend
   signif_bracket

Cohort, BCR and sequence plots
------------------------------

.. autosummary::
   :toctree: generated

   ordination
   diversity_box
   rarefaction
   vj_heatmap
   vj_chord
   upset
   clone_upset
   overlap_heatmap
   sharing_heatmap
   volcano
   ma_plot
   clone_cluster_summary
   seqlogo
   aa_properties
   alluvial
   expansion_scatter
   isotype_bar
   isotype_flow
   shm_violin
   lineage_tree
   specificity_summary

Single-cell repertoire plots
----------------------------

.. autosummary::
   :toctree: generated

   chain_qc
   expansion_bar
   clone_size_rank
   clone_distribution
   clone_state_enrichment
   expansion_by_phenotype
   clone_pseudotime
   cdr3_logo
   expansion_umap
   clone_highlight
