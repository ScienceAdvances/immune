# Roadmap

The next additions should extend scientific coverage without rebuilding mature
algorithms locally.

## Implemented in 0.6.x

- publication styling/export helpers (`iu.pl.style`, `figure`, `panel`, `save`,
  `dot_legend`, `signif_bracket`, journal palettes);
- metadata-aware sample feature tables, PCoA, PERMANOVA/ANOSIM/PERMDISP and
  paired/unpaired group tests (`iu.tl.pcoa`, `permanova`, `anosim`, `permdisp`,
  `sample_feature_table`, `test_group_differences`);
- V/J pairing matrices and chord plots, UpSet plots of public clonotype
  combinations, additional overlap metrics (`vj_pairing`, `vj_chord`, `upset`,
  `overlap_metrics`);
- CDR3 similarity clustering, k-mer enrichment, sequence logos and amino-acid
  property profiles (`cluster_cdr3`, `kmer_enrichment`, `sequence_logo_profile`,
  `aa_property_profile`, `clone_dynamics`);
- BCR isotype usage, class switching, SHM summaries and Newick lineage tree
  parsing (`isotype_usage`, `class_switch`, `shm_summary`, `lineage_trees`);
- VDJdb/McPAS readers and CDR3 specificity annotation (`read_vdjdb`,
  `read_mcpas`, `annotate_specificity`);
- single-cell repertoire summaries: chain QC, diversity, clonal expansion,
  clone sharing, clone distribution across groups, lineage-based expansion by
  phenotype, rarefaction, isotype composition and clone pseudotime.

See `docs/user-guide/advanced-analyses.md` and `docs/user-guide/plotting.md`
for worked examples.

## Still open

- tcrdist3 adapter for bulk sequence distances (`cluster_clonotypes` raises a
  descriptive `ImportError` when `tcrdist` is not installed);
- GLIPH2-compatible workflow integration;
- optional Dandelion/Immcantation wrappers for germline and SHM assignment
  (the current SHM/lineage functions consume their exported tables directly);
- study-level provenance manifests and reproducible HTML reports;
- richer example datasets and end-to-end tutorials.
