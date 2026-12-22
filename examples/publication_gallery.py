"""Generate a gallery of publication-style bulk, BCR and single-cell figures.

Run with::

    python examples/publication_gallery.py [output_directory]
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import immune as iu  # noqa: E402

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "immune_gallery")
OUT.mkdir(parents=True, exist_ok=True)


def _save(fig, name: str):
    iu.pl.save(fig, OUT / f"{name}.png", formats=("png",))
    plt.close(fig)


def bulk_gallery():
    cohort = iu.datasets.toy_bulk_cohort()
    abundance = cohort[["sample_id", "clone_id", "junction_aa", "junction", "v_call", "j_call", "count"]]
    metadata = cohort[["sample_id", "donor_id", "condition", "batch"]].drop_duplicates("sample_id")

    similarity = iu.tl.overlap_metrics(abundance, metric="jaccard")
    distance = (1.0 - similarity).clip(lower=0).to_numpy(copy=True)
    np.fill_diagonal(distance, 0.0)
    distance = pd.DataFrame(distance, index=similarity.index, columns=similarity.columns)
    coords = iu.tl.pcoa(distance)
    permanova = iu.tl.permanova(distance, metadata, group="condition", permutations=999)
    features = iu.tl.sample_feature_table(abundance, metadata=metadata)
    diversity = iu.bulk.skbio_alpha_diversity(abundance)
    pairings = iu.tl.vj_pairing(abundance)
    combinations = iu.tl.public_combination(abundance)
    clusters = iu.tl.cluster_cdr3(abundance, metric="hamming", threshold=1)
    logo = iu.tl.sequence_logo_profile(abundance["junction_aa"].tolist())
    properties = iu.tl.aa_property_profile(abundance)
    dynamics = iu.tl.clone_dynamics(abundance)

    with iu.pl.style("nature"):
        fig, axes = iu.pl.figure(width="double", height_mm=115, nrows=2, ncols=2)
        iu.pl.ordination(coords, metadata=metadata, hue="condition", permanova=permanova, ax=axes[0, 0])
        iu.pl.diversity_box(diversity, metadata=metadata, group="condition", metric="shannon", ax=axes[0, 1])
        iu.pl.diversity_box(features, metric="shannon", group="condition", ax=axes[1, 0])
        iu.pl.rarefaction(iu.bulk.rarefaction_curve(abundance), hue="condition", ax=axes[1, 1])
        for axis, label in zip(axes.ravel(), "ABCD"):
            iu.pl.panel(axis, label)
        fig.tight_layout()
        _save(fig, "01_cohort_ordination_diversity_rarefaction")

        _save(iu.pl.vj_chord(pairings, top_n=10).figure, "02_vj_chord")
        _save(iu.pl.vj_heatmap(pairings, normalize="row").figure, "03_vj_heatmap")
        _save(iu.pl.upset(combinations), "04_public_clonotype_upset")
        _save(iu.pl.overlap_heatmap(similarity, annotate_values=True).figure, "05_overlap_heatmap")
        _save(iu.pl.clone_cluster_summary(clusters).figure, "06_cdr3_cluster_summary")
        _save(iu.pl.seqlogo(logo).figure, "07_cdr3_seqlogo")
        _save(iu.pl.aa_properties(properties)[0], "08_aa_property_profile")
        _save(
            iu.pl.alluvial(
                dynamics, stage_col="sample_id", clone_col="clone_id", category_col="bin", weight_col="count"
            ).figure,
            "09_clone_dynamics_alluvial",
        )

        differential = pd.DataFrame(
            {
                "clone_id": clusters["clone_id"].head(10).to_numpy(),
                "log2_fold_change": np.linspace(-2.2, 2.2, 10),
                "p_value": np.linspace(0.0005, 0.4, 10),
                "q_value": np.linspace(0.004, 0.8, 10),
                "base_mean": np.linspace(15, 250, 10),
            }
        )
        fig, axes = iu.pl.figure(width="double", height_mm=65, ncols=2)
        iu.pl.volcano(differential, ax=axes[0])
        iu.pl.ma_plot(differential, ax=axes[1])
        fig.tight_layout()
        _save(fig, "10_volcano_ma")


def bcr_gallery():
    bcr = iu.datasets.toy_bulk_bcr()
    usage = iu.tl.isotype_usage(bcr)
    edges = iu.tl.class_switch(bcr)
    shm = iu.tl.shm_summary(bcr)
    trees = iu.tl.lineage_trees({"BCR0": "((t1:0.01,t2:0.02):0.03,(t3:0.015,t4:0.01):0.02);"})
    with iu.pl.style("nature"):
        fig, axes = iu.pl.figure(width="double", height_mm=55, ncols=2)
        iu.pl.isotype_bar(usage, ax=axes[0])
        iu.pl.shm_violin(shm, ax=axes[1])
        fig.tight_layout()
        _save(fig, "11_bcr_isotype_shm")
        _save(iu.pl.isotype_flow(edges).figure, "12_bcr_class_switch_flow")
        _save(iu.pl.lineage_tree(trees, clone_id="BCR0").figure, "13_bcr_lineage_tree")


def single_cell_gallery():
    try:
        import scirpy  # noqa: F401
    except ImportError:
        print("Skipping single-cell gallery: scirpy is not installed")
        return
    mdata = iu.datasets.toy_multimodal()
    iu.tl.run_scirpy_repertoire(mdata, groupby="sample_id")
    gex = mdata.mod["gex"]
    rng = np.random.default_rng(1)
    gex.obsm["X_umap"] = rng.normal(size=(gex.n_obs, 2))
    gex.obs["pseudotime"] = rng.random(gex.n_obs)

    qc = iu.tl.chain_qc_summary(mdata)
    expansion = iu.tl.clonal_expansion_summary(mdata)
    ranking = iu.tl.clone_size_rank(mdata)
    distribution = iu.tl.clone_distribution(mdata, top_n=3)
    sharing = iu.tl.clone_sharing(mdata)
    combos = iu.tl.clone_sharing_combinations(mdata)
    diversity = iu.tl.repertoire_diversity(mdata)

    with iu.pl.style("nature"):
        fig, axes = iu.pl.figure(width="double", height_mm=60, ncols=3)
        iu.pl.embedding(mdata, color="cell_state", ax=axes[0])
        iu.pl.expansion_umap(mdata, ax=axes[1])
        iu.pl.clone_highlight(mdata, top_n=3, ax=axes[2])
        for axis, label in zip(axes, "ABC"):
            iu.pl.panel(axis, label)
        fig.tight_layout()
        _save(fig, "14_sc_embedding_expansion_highlight")

        fig, axes = iu.pl.figure(width="double", height_mm=60, ncols=3)
        iu.pl.chain_qc(qc, ax=axes[0])
        iu.pl.expansion_bar(expansion, ax=axes[1])
        iu.pl.clone_size_rank(ranking, ax=axes[2])
        fig.tight_layout()
        _save(fig, "15_sc_chain_qc_expansion_rank")

        _save(iu.pl.clone_distribution(distribution).figure, "16_sc_clone_distribution")
        _save(iu.pl.sharing_heatmap(sharing, annotate_values=True).figure, "17_sc_clone_sharing")
        _save(iu.pl.clone_upset(combos), "18_sc_clone_upset")
        _save(iu.pl.cdr3_logo(mdata, groupby="sample_id")[0], "19_sc_cdr3_logo")

        enrichment = pd.DataFrame(
            {
                "sample_id": ["s0"] * 12 + ["s1"] * 12,
                "clone_id": (["c0"] * 3 + ["c1"] * 3 + ["c2"] * 3 + ["c3"] * 3) * 2,
                "phenotype": ["naive", "effector", "memory"] * 8,
                "odds_ratio": np.linspace(0.5, 8, 24),
                "p_value": np.linspace(0.001, 0.4, 24),
                "fdr": np.linspace(0.002, 0.5, 24),
            }
        )
        _save(iu.pl.clone_state_enrichment(enrichment).figure, "20_sc_clone_state_enrichment")

        composition = iu.tl.phenotype_composition(mdata)
        flow = iu.tl.phenotype_flow(mdata, from_sample="s0", to_sample="s1")
        fig, axes = iu.pl.figure(width="double", height_mm=55, ncols=2)
        iu.pl.phenotype_composition(composition, ax=axes[0])
        ax_flow = iu.pl.phenotype_flow(flow, kind="alluvial", ax=axes[1])
        ax_flow.set_xlabel("")
        fig.tight_layout()
        _save(fig, "21_sc_phenotype_flow")


if __name__ == "__main__":
    bulk_gallery()
    bcr_gallery()
    single_cell_gallery()
    print(f"Gallery written to {OUT}")