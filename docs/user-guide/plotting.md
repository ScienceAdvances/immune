# Plotting

The `iu.pl` namespace has two behaviors:

- bulk plotting functions accept Pandas result tables produced by `iu.tl`;
- single-cell plotting functions delegate to Scirpy and accept its AnnData or
  MuData objects.

## Bulk diversity and overlap

```python
alpha = iu.tl.alpha_diversity(bulk)
distance = iu.tl.beta_diversity(bulk, metric="braycurtis")

ax = iu.pl.bulk_diversity(alpha, metric="shannon")
ax = iu.pl.repertoire_overlap(distance, cmap="mako")
```

## Clonality and rank-abundance

```python
clonality = iu.tl.clonality_proportion(bulk)
ranked = iu.tl.rank_abundance(bulk)

iu.pl.clonality(clonality)
iu.pl.rank_abundance(ranked, log_x=True, log_y=True)
```

## DXX, Hill profiles and public clonotypes

```python
dxx = iu.tl.coverage_diversity(bulk, percentages=(20, 50, 80, 90))
hill = iu.tl.hill_diversity(bulk, orders=range(6))
public = iu.tl.public_repertoire(bulk, min_samples=2)

iu.pl.coverage_diversity(dxx)
iu.pl.hill_diversity(hill)
iu.pl.public_repertoire(public, top_n=30)
```

## Gene usage and spectratypes

```python
usage = iu.tl.gene_usage(bulk, gene="v_call", level="family")
spectra = iu.tl.spectratype(bulk)

iu.pl.segment_usage(usage)
iu.pl.spectratype(spectra)
```

## Clone trajectories

```python
iu.pl.clone_trajectories(
    bulk,
    clones=("clone_a", "clone_b"),
    sample_order=("pre", "week_6", "year_1"),
)
```

## Single-cell plots

```python
iu.pl.clonal_expansion(mdata, groupby="sample_id")
iu.pl.clonotype_network(mdata, color="cell_type")
iu.pl.vdj_usage(mdata, full_combination=False)
```

These calls return the native plotting result from the installed Scirpy
version. Consult that backend's documentation for its complete keyword set.

## Publication workflow

All Python-native bulk functions return Matplotlib axes, so figures can be
customized and saved normally:

```python
ax = iu.pl.hill_diversity(hill)
ax.set_title("TCRB diversity profile")
ax.figure.tight_layout()
ax.figure.savefig("hill-diversity.svg", bbox_inches="tight")
```

Keep plotting transformations separate from statistical result tables so the
underlying numbers remain exportable and reproducible.

## Publication-grade styling

Import-time defaults stay compatible with plain Matplotlib, while the new
helpers provide journal-ready typography, thin spines, colour-blind-safe
palettes and vector-first export:

```python
with iu.pl.style("nature"):                    # or "cell", "science"
    fig, axes = iu.pl.figure(width="double", height_mm=70, ncols=3)
    ax = iu.pl.ordination(
        coords,
        metadata=metadata,
        hue="condition",
        permanova=permanova,
        ax=axes[0],
    )
    iu.pl.panel(axes[0], "a")
    iu.pl.signif_bracket(axes[1], 0, 1, y=0.9, text="*")
    iu.pl.dot_legend(axes[2], sizes=(20, 60, 120), size_label="Cells")
    iu.pl.save(fig, "figure1.pdf", width_mm=180, formats=("pdf", "png"))
```

Named palettes: `npg`, `okabe_ito`, `lancet`, `jco`, `nejm`, `cell`, `grey`.
`iu.pl.set_style("cell")` applies a style globally for the session; `figure`,
`panel`, `save`, `clean_axes`, `dot_legend` and `signif_bracket` are also
available directly from `iu.pl`.

## Cohort, BCR and sequence plots

```python
iu.pl.ordination(coords, metadata=metadata, hue="condition", permanova=permanova)
iu.pl.diversity_box(diversity, metadata=metadata, group="condition", metric="shannon")
iu.pl.vj_heatmap(pairing, normalize="row", cluster=True)
iu.pl.vj_chord(pairing, top_n=12)
iu.pl.upset(combinations)
iu.pl.overlap_heatmap(similarity, annotate_values=True, cluster=True)
iu.pl.volcano(differential, log2fc_col="log2_fold_change", padj_col="q_value")
iu.pl.ma_plot(differential, base_mean_col="base_mean")
iu.pl.seqlogo(logo)
iu.pl.aa_properties(properties)
iu.pl.alluvial(dynamics, stage_col="sample_id", clone_col="clone_id",
               category_col="bin", weight_col="count")
iu.pl.clone_cluster_summary(clusters)
iu.pl.expansion_scatter(abundance, baseline="healthy_d0", comparison="tumour_d0")
```

BCR-specific plots:

```python
iu.pl.isotype_bar(usage)
iu.pl.isotype_flow(edges)
iu.pl.shm_violin(shm)
iu.pl.lineage_tree(trees, clone_id="BCR0")
iu.pl.specificity_summary(matches)
```

## Single-cell repertoire plots

```python
iu.pl.embedding(mdata, basis="umap", color="cell_state")
iu.pl.expansion_umap(mdata, mode="status")          # or mode="size"
iu.pl.clone_highlight(mdata, top_n=8)
iu.pl.chain_qc(qc, kind="chain_pairing")
iu.pl.expansion_bar(expansion)
iu.pl.clone_size_rank(ranking)
iu.pl.clone_distribution(distribution)
iu.pl.clone_state_enrichment(enrichment)            # or pass native mdata
iu.pl.expansion_by_phenotype(by_state, group_col="sample_id")
iu.pl.clone_pseudotime(clone_pseudotime)
iu.pl.sharing_heatmap(sharing)                      # alias of overlap_heatmap
iu.pl.clone_upset(combos)                           # alias of upset
iu.pl.cdr3_logo(mdata, groupby="sample_id")
iu.pl.phenotype_flow(mdata, from_sample="s0", to_sample="s1", kind="alluvial")
```

`iu.pl.embedding` reads the embedding from `obsm` on the RNA modality (or the
AIRR modality) of a MuData/AnnData object and colours by any obs column,
numeric or categorical. `clone_state_enrichment` accepts the tidy table from
`iu.tl.clone_state_enrichment` or a native object that stores it.
