# Cohort, BCR and single-cell repertoire workflows

This guide covers the higher-level analyses added alongside the publication
plotting layer. Every analysis returns a tidy Pandas table (or a documented
native record) so that statistics and figures stay independent.

## Bulk cohort statistics

```python
cohort = iu.datasets.toy_bulk_cohort()
abundance = cohort[["sample_id", "clone_id", "junction_aa", "v_call", "j_call", "count"]]
metadata = cohort[["sample_id", "donor_id", "condition", "batch"]].drop_duplicates("sample_id")

# Sample-level similarity and distance
similarity = iu.tl.overlap_metrics(abundance, metric="jaccard")
distance = 1.0 - similarity            # diagonal is reset to zero internally

# Ordination and permutation tests
coords = iu.tl.pcoa(distance)
permanova = iu.tl.permanova(distance, metadata, group="condition", permutations=999)
anosim = iu.tl.anosim(distance, metadata, group="condition", permutations=999)
dispersion = iu.tl.permdisp(distance, metadata, group="condition", permutations=999)

# One-row-per-sample feature table + statistical comparison
features = iu.tl.sample_feature_table(abundance, metadata=metadata)
tests = iu.tl.test_group_differences(
    iu.bulk.skbio_alpha_diversity(abundance),
    metadata,
    group="condition",
    paired_col="donor_id",
)
```

`pcoa` stores the explained variance ratio in `coords.attrs["explained_variance_ratio"]`,
which `iu.pl.ordination` uses for axis labels automatically.

## V/J pairing, public clonotypes and CDR3 similarity

```python
combinations = iu.tl.public_combination(abundance)
pairing = iu.tl.vj_pairing(abundance)                       # sample x (V, J) matrix
pairing_long = iu.tl.vj_pairing(abundance, format="long")   # tidy usage table

clusters = iu.tl.cluster_cdr3(abundance, metric="hamming", threshold=1)
kmers = iu.tl.kmer_enrichment(abundance, k=5, sample_metadata=metadata, group_col="condition")
logo = iu.tl.sequence_logo_profile(abundance["junction_aa"].tolist())
properties = iu.tl.aa_property_profile(abundance)
dynamics = iu.tl.clone_dynamics(abundance, sample_order=["healthy_d0", "tumour_d0"])
```

## BCR: isotypes, class switching, SHM and lineage trees

```python
bcr = iu.datasets.toy_bulk_bcr()
usage = iu.tl.isotype_usage(bcr)
edges = iu.tl.class_switch(bcr)
shm = iu.tl.shm_summary(bcr)          # needs sequence_alignment + germline_alignment_d_mask
trees = iu.tl.lineage_trees({"BCR0": "((t1:0.01,t2:0.02):0.03,(t3:0.015,t4:0.01):0.02);"})
```

`class_switch` keeps per-clone details in `edges.attrs["clones"]` and returns
`from_isotype -> to_isotype` edges weighted by switched clone counts/reads.
`shm_summary` reports mismatches over aligned non-gap positions and raises a
descriptive error for junction-only 10x inputs that lack germline alignments.

## Antigen specificity annotation

```python
reference = iu.io.read_vdjdb("vdjdb.tsv")          # or iu.io.read_mcpas("mcpas.csv")
matches = iu.tl.annotate_specificity(
    abundance,
    reference,
    match_v=False,
    max_mismatch=0,
)
summary = iu.tl.specificity_summary(matches, by="antigen", top_n=20)
```

`read_specificity_db` auto-detects VDJdb and McPAS exports, while
`annotate_specificity` accepts a DataFrame or native object and records the
reference/matching parameters on native objects (`uns["immune"]`).

## Single-cell TCR/BCR summaries

```python
mdata = iu.datasets.toy_multimodal()
iu.tl.run_scirpy_repertoire(mdata, groupby="sample_id")

qc = iu.tl.chain_qc_summary(mdata)
diversity = iu.tl.repertoire_diversity(mdata, metrics=("richness", "shannon", "d50", "clonality"))
expansion = iu.tl.clonal_expansion_summary(mdata)
ranking = iu.tl.clone_size_rank(mdata)
sharing = iu.tl.clone_sharing(mdata, metric="jaccard")
combos = iu.tl.clone_sharing_combinations(mdata)
top_clones = iu.tl.clone_distribution(mdata, top_n=10)
by_state = iu.tl.expansion_by_phenotype(mdata, phenotype_col="cell_state")
rarefied = iu.tl.rarefy_sc(mdata, depth="min", n_iter=10)
```

`clone_sharing` returns a symmetric sample-by-sample matrix (index name equals
the grouping column), and `isotype_composition` accepts per-cell BCR tables or
native objects with `c_call` annotations.