[![Version](https://img.shields.io/badge/dynamic/toml?url=https%3A%2F%2Fraw.githubusercontent.com%2FScienceAdvances%2Fimmune%2Fmain%2Fpyproject.toml&query=%24.project.version&label=version&color=blue)](https://github.com/ScienceAdvances/immune/blob/main/pyproject.toml) [![PyPI](https://img.shields.io/pypi/v/immune)](https://pypi.org/project/immune/) [![Downloads](https://img.shields.io/pepy/dt/immune?logo=pypi&label=downloads)](https://pepy.tech/projects/immune) [![License](https://img.shields.io/badge/dynamic/toml?url=https%3A%2F%2Fraw.githubusercontent.com%2FScienceAdvances%2Fimmune%2Fmain%2Fpyproject.toml&query=%24.project.license&label=license&color=%23bd0000)](https://github.com/ScienceAdvances/immune/blob/main/LICENSE) [![Stars](https://img.shields.io/github/stars/ScienceAdvances/immune?style=flat&logo=GitHub&color=yellow)](https://github.com/ScienceAdvances/immune) [![Docs](https://img.shields.io/badge/docs-GitHub-007ec6?logo=readthedocs)](https://github.com/ScienceAdvances/immune/tree/main/docs)

# ![immune — Immune repertoires in Python](docs/images/readme/banner.png)

`immune` is a Python package for integrated analysis of bulk immune
receptor sequencing and paired single-cell RNA/TCR data. It starts from the
core ideas in CloneTrack and PhenoTrack, but uses current MiXCR, Cell Ranger
and AIRR-style inputs and keeps clone-definition rules explicit.

The single-cell workflow uses AnnData and MuData. The API follows Scanpy
conventions. Use `iu.io` to read data, `iu.pp` to preprocess it, `iu.tl` to run
analyses and `iu.pl` to plot results after `import immune as iu`.

The full Sphinx website lives in [`docs/`](docs/index.md) and includes
installation, data-model, bulk, single-cell, integration and API documentation.

The RNA/VDJ architecture, package boundaries, data contract, interfaces and
statistical assumptions are documented in [DESIGN.md](DESIGN.md).

Chinese version: [DESIGN.zh-CN.md](DESIGN.zh-CN.md).
Use cellscope for RNA analysis and immune for VDJ/clones; see
[the joint workflow](docs/user-guide/rna-vdj.md) and
[the executable example](examples/rna_vdj_workflow.py).

`iu.get` extracts tables and AIRR records; `iu.datasets` supplies deterministic
paired-donor RNA/VDJ/bulk data. New native tools cover clone/state composition,
phenotype diversity/flux/flow, donor-aware tracking and expansion, and explicit
bulk associations with paired-clone ambiguity preserved.

## What works now

- MiXCR `exportClones` tables with common default or explicitly exported
  CDR3, V/J, read, UMI and cell-count fields.
- MiXCR AIRR exports.
- Current Cell Ranger V(D)J `filtered_contig_annotations.csv`,
  `all_contig_annotations.csv`, `clonotypes.csv` and
  `airr_rearrangement.tsv`.
- Canonical AIRR-like chain table with original source IDs retained.
- Configurable clonotype definitions using nucleotide or amino-acid CDR3,
  locus, V/J genes and optional alleles.
- Sample-by-clonotype abundance tables with explicit count units.
- Exact bulk-to-single-cell clonotype links, including unmatched and ambiguous
  mappings.
- Paper-faithful CloneTrack 2023 functions: NT+V/J read abundance, pair-union
  and timepoint Bonferroni, <0.001 priming selection, complete pre-vaccine
  history and >=3 reads in >=2 samples QC. Explicit `method="holm"` is an
  optional alternative with separate provenance. See
  [the CloneTrack guide](docs/user-guide/clonetrack.md).
- The legacy BH longitudinal interface remains available as an exploratory
  method; it is not the paper's selection rule.
- Pure-Python bulk summaries, scikit-bio alpha/beta diversity（包括 Pielou、
  Gini、inverse Simpson）, V/D/J usage, CDR3 spectratype, rarefaction,
  overlap matrices and seaborn plotting.
- Immunarch-style DXX and Hill diversity profiles, rank/proportion clonality
  bins, public repertoire analysis, family/segment/allele gene usage,
  filtering and reproducible downsampling.
- Replicate-aware clonotype differential abundance through PyDESeq2, including
  paired/blocked designs expressed as formulas.
- Scirpy AIRR conversion, chain QC, clonotyping, expansion, alpha diversity,
  repertoire overlap, spectratype and its complete repertoire plotting layer.
- The original lightweight richness, Shannon, Simpson and clonality functions
  remain available for compatibility and dependency-light checks.
- Clone-aware phenotype composition, phenotypic flux and PhenoTrack-style
  probabilistic inflow/outflow.
- A small AnnData adapter that writes clonotype IDs into `adata.obs` without
  requiring Scanpy as a base dependency.

## Installation for development

```bash
cd /path/to/immune
python -m pip install -e .
```

Install only the analysis families required by a project:

```bash
python -m pip install -e '.[bulk]'
python -m pip install -e '.[differential]'
python -m pip install -e '.[singlecell,plot]'
# or everything
python -m pip install -e '.[all]'
```

The normal repertoire analysis path is Python-only. `immune.backend_status()`
reports which optional Python backends are visible. New
[Single-cell Best Practices interfaces](docs/user-guide/best-practices.md)
cover receptor specificity, BCR maturation and clone graph analysis.
RNA QC, models, expression inference and composition analysis are provided by
cellscope. immune reads existing annotations and graphs without exposing RNA
analysis wrappers or depending on cellscope.

The PyPI distribution and import namespace are both named `immune`:

```python
import immune as iu
```

## MiXCR export

`immune` recognizes many MiXCR default columns. A small, predictable export
is preferable:

```bash
mixcr exportClones \
  --drop-default-fields \
  -cloneId -count -fraction \
  -vHit -jHit \
  -nFeature CDR3 -aaFeature CDR3 \
  sample.clns sample.clones.tsv
```

For UMI data, also export `-uniqueTagCount Molecule`. AIRR export is supported
directly and is the preferred interchange format when it contains the fields
needed for the intended clone definition.

## Quick start

```python
import immune as iu
import pandas as pd

pre = iu.io.read_mixcr("pre.clones.tsv", sample_id="pre")
post = iu.io.read_mixcr("post.clones.tsv", sample_id="post")
single_cell = iu.io.read_10x("cellranger/outs", sample_id="post_sc")
bulk_chains = pd.concat([pre, post], ignore_index=True)

# Cross-platform default: beta-chain nucleotide CDR3, ignoring V/J calls.
clone_def = iu.pp.CloneDefinition(sequence="junction", loci=("TRB",))

bulk = iu.pp.clone_abundance(bulk_chains, clone_def)
links = iu.pp.link_bulk_to_single_cell(bulk_chains, single_cell, clone_def)
expanded = iu.tl.longitudinal_expansion(
    bulk,
    baseline_sample="pre",
    comparison_samples=["post"],
    fold_change=2,
)

# Mature bulk statistics.
alpha = iu.tl.alpha_diversity(bulk)
bray_curtis = iu.tl.beta_diversity(bulk, metric="braycurtis")
iu.pl.bulk_diversity(alpha, metric="shannon")
```

`ImmuneProject` remains available as a convenience container, but new analysis
code should prefer the namespaced `io → pp → tl → pl` data flow.

## Python-native bulk analysis

These functions expose familiar immunarch-style results while using
Python objects throughout:

```python
summary = iu.tl.bulk_summary(bulk)
diversity = iu.tl.alpha_diversity(bulk)
distances = iu.tl.beta_diversity(bulk, metric="braycurtis")
v_usage = iu.tl.segment_usage(bulk, segment="v_call")
spectra = iu.tl.spectratype(bulk, sequence_col="junction_aa")
rarefaction = iu.tl.rarefaction(bulk, n_iter=50)

iu.pl.bulk_diversity(diversity, metric="shannon")
iu.pl.segment_usage(v_usage)
iu.pl.spectratype(spectra)
iu.pl.repertoire_overlap(distances)
```

The core immunarch-style analyses use tidy Pandas outputs:

```python
dxx = iu.tl.coverage_diversity(bulk, percentages=(20, 50, 80, 90))
hill = iu.tl.hill_diversity(bulk, orders=range(6))
prop_bins = iu.tl.clonality_proportion(bulk)
rank_bins = iu.tl.clonality_rank(bulk)
ranked = iu.tl.rank_abundance(bulk, limit=100)

v_family = iu.tl.gene_usage(bulk, gene="v_call", level="family")
public = iu.tl.public_repertoire(bulk, min_samples=2)
jaccard = iu.tl.public_overlap(bulk, metric="jaccard")

filtered = iu.pp.filter_repertoire(bulk, min_count=2, min_frequency=1e-5)
sampled = iu.pp.downsample_repertoire(filtered, depth="min", random_state=0)

iu.pl.coverage_diversity(dxx)
iu.pl.hill_diversity(hill)
iu.pl.clonality(prop_bins)
iu.pl.rank_abundance(ranked)
iu.pl.public_repertoire(public)
iu.pl.public_overlap(jaccard)
```

With biological replicates, use PyDESeq2 instead of per-clone Fisher tests:

```python
da, dds, statistics = iu.tl.differential_abundance(
    bulk,
    sample_metadata,  # one row per sample_id
    design="~patient + condition",
    contrast=["condition", "treated", "baseline"],
    min_total_count=10,
    min_samples=2,
)

# Native PyDESeq2 diagnostics remain available.
statistics.plot_MA()
```

Use stricter within-platform definitions when appropriate:

```python
strict = iu.pp.CloneDefinition(
    sequence="junction",
    loci=("TRB",),
    use_v=True,
    use_j=True,
    use_alleles=False,
)
```

## Cell phenotype analysis

`adata.obs` can be passed directly as the cell metadata table:

```python
composition = iu.tl.phenotype_composition(
    single_cell,
    adata.obs,
    phenotype_col="cell_state",
    definition=clone_def,
    sample_col="sample_id",
)

flow = iu.tl.phenotype_flow(
    composition,
    from_sample="week_6",
    to_sample="year_1",
)
```

The flow is a clone-level independent approximation between sampled state
distributions. It must not be interpreted as observation of the same physical
cell changing state.

For a full Scirpy workflow:

```python
airr = iu.pp.to_scirpy(single_cell)
mdata = iu.pp.merge_with_transcriptome(adata, airr)

iu.tl.scirpy_repertoire(mdata, groupby="sample_id")
iu.pl.clonal_expansion(mdata, groupby="sample_id")
iu.pl.repertoire_overlap(mdata)
iu.pl.vdj_usage(mdata, full_combination=False)
```

The workflow is also decomposed into `scirpy_qc`,
`scirpy_define_clonotypes` and `scirpy_summary`, so a study can change any
scientific parameter instead of being locked into a hidden pipeline.
When a barcode appears in more than one sample, `to_scirpy()` automatically
uses `sample_id:barcode`; otherwise the original barcode is preserved so it
can align directly with the transcriptome object.

## RNA interoperability

Use cellscope directly for RNA analysis, then pass the existing annotations,
embeddings and neighbor graphs to immune for receptor-focused analysis.
`pp.merge_with_transcriptome` and clone/phenotype summaries remain available.
The [RNA and VDJ guide](docs/user-guide/rna-vdj.md) demonstrates shared objects
without adding expression algorithms to immune.

## Important assumptions

- Count units are not interchangeable. Bulk MiXCR data commonly uses reads or
  molecules; Cell Ranger clonotypes use cells. `immune` records the chosen
  unit in abundance tables.
- MiXCR can report fractional corrected clone counts. The legacy exploratory
  longitudinal test rounds them for Fisher's test; the strict CloneTrack
  interfaces reject noninteger counts instead of silently approximating them.
- scikit-bio alpha diversity rounds fractional corrected counts by default for
  count-based richness estimators such as Chao1.
- The default bulk-to-single-cell match ignores V/J because pipelines may call
  the same rearrangement differently. Set `use_v` and `use_j` when a stricter
  definition is scientifically justified.
- A cell with multiple qualifying TRB chains is retained in the raw chain
  table. Cell annotation currently selects the chain with the most UMI/read
  support and does not silently count the cell twice.
- Strict CloneTrack defaults to `method="original"`; `method="holm"` is an
  explicitly recorded alternative. Its read-count model does not replace
  biological replication or antigen-specific functional validation.

## Tests

The test suite uses the Python standard library test runner. NumPy, Pandas and
SciPy are installed as package dependencies:

```bash
PYTHONPATH=src python -m unittest discover -s tests -v
```

## Documentation website

```bash
python -m pip install -e '.[docs]'
python -m sphinx -W --keep-going -b html docs docs/_build/html
```

The website uses Sphinx 9.1 and PyData Sphinx Theme 0.20, with the actual build
versions displayed in the footer.

## Planned next steps

完整的 immunarch 功能逐项对照见
[`docs/immunarch_coverage.md`](docs/immunarch_coverage.md)。

1. Repertoire-level ordination、metadata-aware PERMANOVA 和 sample feature table。
2. tcrdist3/GLIPH2 and antigen-database adapters.
3. Sample-aware statistical tests for phenotype flow and clone kinetics.
4. Reproducible HTML study reports with provenance and backend versions.

## Exchange with single-cell RNA

After clone assignment, `iu.get.receptor_labels(mdata)` returns a table in RNA
cell order with `has_airr` and `airr:clone_id`. Check `table.attrs["coverage"]`
before export. Missing receptor measurements remain missing. Pass a shared
label-to-color mapping as `palette=` to `iu.pl.phenotype_composition`.

## About the banner

The ribbons connect six V segments to four J segments. Their widths show
V–J pair counts pooled across the eight samples in the synthetic
`iu.datasets.toy_bulk_cohort(seed=0)` dataset.
[Recreate the banner](examples/readme_banner.py) with
`python examples/readme_banner.py` after installing `immune[plot]`.
