"""Tests for publication-grade plotting, bulk/BCR cohort analyses and single-cell summaries."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import immune as iu


def _bulk_tables():
    cohort = iu.datasets.toy_bulk_cohort()
    abundance = cohort[
        ["sample_id", "clone_id", "junction_aa", "junction", "v_call", "j_call", "count"]
    ].copy()
    metadata = (
        cohort[["sample_id", "donor_id", "condition", "batch"]]
        .drop_duplicates("sample_id")
        .reset_index(drop=True)
    )
    return cohort, abundance, metadata


def _jaccard_distance(abundance: pd.DataFrame) -> pd.DataFrame:
    similarity = iu.tl.overlap_metrics(abundance, metric="jaccard")
    values = (1.0 - similarity).clip(lower=0).to_numpy(copy=True)
    np.fill_diagonal(values, 0.0)
    return pd.DataFrame(values, index=similarity.index, columns=similarity.columns)


@pytest.fixture(scope="module")
def cohort_state():
    _, abundance, metadata = _bulk_tables()
    distance = _jaccard_distance(abundance)
    state = {
        "abundance": abundance,
        "metadata": metadata,
        "distance": distance,
        "pcoa": iu.tl.pcoa(distance),
        "permanova": iu.tl.permanova(distance, metadata, group="condition", permutations=49, seed=1),
        "anosim": iu.tl.anosim(distance, metadata, group="condition", permutations=49, seed=1),
        "permdisp": iu.tl.permdisp(distance, metadata, group="condition", permutations=49, seed=1),
        "features": iu.tl.sample_feature_table(abundance, metadata=metadata),
        "combinations": iu.tl.public_combination(abundance),
        "pairing": iu.tl.vj_pairing(abundance),
        "clusters": iu.tl.cluster_cdr3(abundance, metric="hamming", threshold=1),
        "kmer": iu.tl.kmer_enrichment(
            abundance, k=3, sample_metadata=metadata, group_col="condition"
        ),
        "logo": iu.tl.sequence_logo_profile(abundance["junction_aa"].tolist()),
        "properties": iu.tl.aa_property_profile(abundance),
        "dynamics": iu.tl.clone_dynamics(abundance),
    }
    return state


@pytest.fixture(scope="module")
def bcr_state():
    bcr = iu.datasets.toy_bulk_bcr()
    return {
        "table": bcr,
        "usage": iu.tl.isotype_usage(bcr),
        "edges": iu.tl.class_switch(bcr),
        "shm": iu.tl.shm_summary(bcr),
        "trees": iu.tl.lineage_trees(
            {"BCR0": "((t1:0.01,t2:0.02):0.03,(t3:0.015,t4:0.01):0.02);"}
        ),
    }


@pytest.fixture(scope="module")
def single_cell():
    pytest.importorskip("scirpy")
    mdata = iu.datasets.toy_multimodal()
    iu.tl.run_scirpy_repertoire(mdata, groupby="sample_id")
    gex = mdata.mod["gex"]
    rng = np.random.default_rng(0)
    gex.obsm["X_umap"] = rng.normal(size=(gex.n_obs, 2))
    gex.obs["pseudotime"] = rng.random(gex.n_obs)
    state = {"mdata": mdata}
    state["chain_qc"] = iu.tl.chain_qc_summary(mdata)
    state["diversity"] = iu.tl.repertoire_diversity(mdata)
    state["expansion"] = iu.tl.clonal_expansion_summary(mdata)
    state["ranking"] = iu.tl.clone_size_rank(mdata)
    state["sharing"] = iu.tl.clone_sharing(mdata)
    state["combinations"] = iu.tl.clone_sharing_combinations(mdata)
    state["distribution"] = iu.tl.clone_distribution(mdata, top_n=2)
    state["phenotype"] = iu.tl.expansion_by_phenotype(mdata)
    state["rarefied"] = iu.tl.rarefy_sc(mdata, depth=10, n_iter=2, seed=0)
    state["pseudotime"] = iu.tl.clone_pseudotime(mdata)
    return state


def test_theme_helpers(tmp_path):
    assert iu.pl.palette("npg", 3)[0] == "#E64B35"
    assert iu.pl.palette("nature") == iu.pl.palette("npg")
    colors = iu.pl.group_colors(["a", "b", "a"], "okabe_ito")
    assert colors["a"] == "#0072B2" and colors["b"] == "#E69F00"
    with iu.pl.style("nature"):
        fig, axes = iu.pl.figure(width="double", height_mm=50, ncols=2)
        iu.pl.panel(axes[0], "a")
        iu.pl.signif_bracket(axes[0], 0, 1, 0.9, text="*")
        iu.pl.dot_legend(axes[0], sizes=(5, 20), size_label="Cells")
        saved = iu.pl.save(fig, tmp_path / "panel", formats=("png", "pdf"))
        plt.close(fig)
    assert len(saved) == 2
    assert (tmp_path / "panel.png").stat().st_size > 1000
    assert (tmp_path / "panel.pdf").read_bytes().startswith(b"%PDF")


def test_bulk_cohort_permutation_tests(cohort_state):
    pcoa = cohort_state["pcoa"]
    assert pcoa.shape == (8, 2)
    assert len(pcoa.attrs["explained_variance_ratio"]) == 2
    ratios = pcoa.attrs["explained_variance_ratio"]
    assert all(0.0 <= ratio <= 1.0 for ratio in ratios)
    assert 0.0 < sum(ratios) <= 1.0 + 1e-6
    permanova = cohort_state["permanova"].iloc[0]
    assert 0.0 <= permanova["r2"] <= 1.0
    assert 0.0 < permanova["p_value"] <= 1.0
    assert cohort_state["anosim"].iloc[0]["test"] == "ANOSIM"
    dispersion = iu.tl.permdisp(
        cohort_state["distance"], cohort_state["metadata"], group="batch", permutations=49, seed=1
    ).iloc[0]
    assert dispersion["test"] == "PERMDISP"
    assert np.isfinite(dispersion["statistic"])
    assert 0.0 < dispersion["p_value"] <= 1.0
    morisita = iu.tl.overlap_metrics(cohort_state["abundance"], metric="morisita")
    morisita_distance = pd.DataFrame(
        1.0 - morisita.to_numpy(), index=morisita.index, columns=morisita.index
    )
    assert np.isfinite(
        iu.tl.permanova(morisita_distance, cohort_state["metadata"], group="condition", permutations=49).iloc[0][
            "statistic"
        ]
    )
    with pytest.raises(KeyError):
        iu.tl.permanova(cohort_state["distance"], cohort_state["metadata"], group="missing")


def test_bulk_cohort_feature_table_and_tests(cohort_state):
    features = cohort_state["features"]
    assert {"sample_id", "n_clonotypes", "shannon", "d50", "condition"}.issubset(features.columns)
    assert features["condition"].notna().all()
    diversity = iu.bulk.skbio_alpha_diversity(cohort_state["abundance"])
    tests = iu.tl.test_group_differences(
        diversity, cohort_state["metadata"], group="condition", paired_col="donor_id"
    )
    assert {"metric", "test", "statistic", "p_value", "q_value"}.issubset(tests.columns)
    assert tests["q_value"].between(0.0, 1.0).all()
    wide = iu.tl.test_group_differences(features, group="condition", metric="shannon")
    assert wide.iloc[0]["metric"] == "shannon"


def test_bulk_cohort_sequence_summaries(cohort_state, bcr_state):
    abundance = cohort_state["abundance"]
    combinations = cohort_state["combinations"]
    assert {"sample_combination", "samples", "n_clonotypes"}.issubset(combinations.columns)
    assert (combinations["n_samples"] >= 1).all()
    pairing = cohort_state["pairing"]
    assert isinstance(pairing.columns, pd.MultiIndex)
    assert np.allclose(pairing.sum(axis=1), 1.0)
    long_pairing = iu.tl.vj_pairing(abundance, format="long")
    assert {"sample_id", "v_gene", "j_gene", "usage"}.issubset(long_pairing.columns)
    for metric in ("jaccard", "overlap", "cosine", "tversky", "morisita"):
        matrix = iu.tl.overlap_metrics(abundance, metric=metric)
        assert np.allclose(np.diag(matrix), 1.0)
        assert np.allclose(matrix.to_numpy(), matrix.to_numpy().T)
    clusters = cohort_state["clusters"]
    assert {"clone_id", "cluster_id", "representative", "cluster_size"}.issubset(clusters.columns)
    assert clusters["cluster_id"].str.startswith("CDR3_").all()
    kmer = cohort_state["kmer"]
    assert {"sample_id", "kmer", "frequency", "condition"}.issubset(kmer.columns)
    assert kmer["frequency"].between(0.0, 1.0).all()
    assert kmer.groupby("sample_id")["kmer"].nunique().gt(0).all()
    logo = cohort_state["logo"]
    assert {"position", "information"}.issubset(logo.columns)
    assert (logo["information"] >= 0).all()
    properties = cohort_state["properties"]
    assert {"sample_id", "length", "net_charge", "aromatic_fraction"}.issubset(properties.columns)
    dynamics = cohort_state["dynamics"]
    assert {"sample_id", "clone_id", "frequency", "bin"}.issubset(dynamics.columns)
    assert "Not detected" in set(dynamics["bin"].astype(str))
    assert np.allclose(dynamics.groupby("sample_id")["frequency"].sum(), 1.0)


def test_bcr_summaries(bcr_state):
    assert iu.tl.classify_isotype("IGHG1*01") == "IgG1"
    assert iu.tl.classify_isotype("IGHA2") == "IgA2"
    usage = bcr_state["usage"]
    assert np.allclose(usage.sum(axis=1), 1.0)
    edges = bcr_state["edges"]
    assert {"from_isotype", "to_isotype", "n_clones", "total_weight"}.issubset(edges.columns)
    assert "clones" in edges.attrs
    assert edges.attrs["clones"]["switched"].any()
    shm = bcr_state["shm"]
    assert {"isotype", "shm_count", "shm_frequency"}.issubset(shm.columns)
    assert shm["shm_frequency"].between(0, 1).all()
    trees = bcr_state["trees"]
    assert {"clone_id", "n_leaves", "total_branch_length"}.issubset(trees.columns)
    assert int(trees.iloc[0]["n_leaves"]) == 4
    assert "trees" in trees.attrs


def test_specificity_database(tmp_path):
    vdjdb = pd.DataFrame(
        {
            "cdr3": ["CASSLGQAYEQYF", "CASSIRSSYEQYF"],
            "v.segm": ["TRBV5-1", "TRBV6-5"],
            "j.segm": ["TRBJ2-7", "TRBJ2-7"],
            "antigen.epitope": ["NLVPMVATV", "GLCTLVAML"],
            "antigen.gene": ["pp65", "BMLF1"],
            "mhc.a": ["HLA-A*02", "HLA-A*02"],
            "mhc.b": ["B2M", "B2M"],
            "species": ["HomoSapiens", "HomoSapiens"],
        }
    )
    path = tmp_path / "vdjdb.csv"
    vdjdb.to_csv(path, index=False)
    reference = iu.io.read_vdjdb(path)
    assert list(reference.columns) == [
        "junction_aa",
        "v_call",
        "j_call",
        "antigen",
        "antigen_gene",
        "mhc",
        "species",
        "source",
    ]
    mcpas = iu.tl.read_mcpas(
        pd.DataFrame(
            {
                "CDR3.beta": ["CASSLGQAYEQYF"],
                "Epitope.peptide": ["NLVPMVATV"],
                "Antigen": ["pp65"],
                "MHC": ["HLA-A*02"],
                "Species": ["Human"],
            }
        )
    )
    assert mcpas["source"].eq("mcpas").all()
    query = pd.DataFrame(
        {
            "sequence_id": ["q1", "q2", "q3"],
            "junction_aa": ["CASSLGQAYEQYF", "CASSIRSSYEQYF", "UNKNOWN"],
            "v_call": ["TRBV5-1*01", "TRBV1", "TRBV1"],
            "j_call": ["TRBJ2-7", "TRBJ2-7", "TRBJ1-1"],
        }
    )
    matches = iu.tl.annotate_specificity(query, reference)
    assert len(matches) == 2
    assert set(matches["query_id"]) == {"q1", "q2"}
    strict = iu.tl.annotate_specificity(query, reference, match_v=True)
    assert strict["query_id"].tolist() == ["q1"]
    summary = iu.tl.specificity_summary(matches)
    assert summary.set_index("antigen").loc["GLCTLVAML", "n_queries"] == 1
    assert summary.set_index("antigen").loc["NLVPMVATV", "n_queries"] == 1
    near = iu.tl.annotate_specificity(
        pd.DataFrame(
            {
                "sequence_id": ["q1"],
                "junction_aa": ["CASSLGQAYEQYG"],
                "v_call": ["TRBV5-1"],
                "j_call": ["TRBJ2-7"],
            }
        ),
        reference,
        max_mismatch=1,
    )
    assert len(near) == 1


def test_single_cell_summaries(single_cell):
    assert {"sample_id", "receptor_type", "chain_pairing", "n_cells", "fraction"}.issubset(
        single_cell["chain_qc"].columns
    )
    diversity = single_cell["diversity"]
    assert {"sample_id", "metric", "value", "n_cells", "n_clones"}.issubset(diversity.columns)
    assert {"richness", "shannon", "d50", "clonality"}.issubset(set(diversity["metric"]))
    expansion = single_cell["expansion"]
    assert {"status", "cell_fraction", "clone_fraction"}.issubset(expansion.columns)
    assert np.allclose(expansion.groupby("sample_id")["cell_fraction"].sum(), 1.0)
    ranking = single_cell["ranking"]
    assert (ranking["rank"] >= 1).all()
    sharing = single_cell["sharing"]
    assert sharing.shape[0] == sharing.shape[1] == 4
    assert np.allclose(np.diag(sharing), 1.0)
    assert {"sample_id", "clone_id", "count", "fraction", "is_other"}.issubset(
        single_cell["distribution"].columns
    )
    assert single_cell["distribution"]["is_other"].any()
    assert "expanded_clone_fraction" in single_cell["phenotype"].columns
    rarefied = single_cell["rarefied"]
    assert {"sample_id", "clone_id", "count", "iteration"}.issubset(rarefied.columns)
    assert rarefied.groupby(["sample_id", "iteration"])["count"].sum().eq(10).all()
    pseudotime = single_cell["pseudotime"]
    assert {"clone_id", "n_cells", "mean_pseudotime", "expanded"}.issubset(pseudotime.columns)
    composition = iu.tl.isotype_composition(iu.datasets.toy_bulk_bcr())
    assert np.allclose(composition.groupby("sample_id")["fraction"].sum(), 1.0)


def _assert_figure(fig_or_ax, tmp_path, name):
    fig = fig_or_ax[0] if isinstance(fig_or_ax, tuple) else fig_or_ax
    if not hasattr(fig, "savefig"):
        fig = fig.figure
    target = tmp_path / f"{name}.png"
    fig.savefig(target, dpi=90, bbox_inches="tight")
    plt.close(fig)
    assert target.stat().st_size > 2000


def test_bulk_plots(cohort_state, bcr_state, tmp_path):
    with iu.pl.style("nature"):
        result = pd.DataFrame(
            {
                "clone_id": cohort_state["clusters"]["clone_id"].head(8).to_numpy(),
                "log2_fold_change": np.linspace(-2, 2, 8),
                "p_value": np.linspace(0.001, 0.4, 8),
                "q_value": np.linspace(0.01, 0.8, 8),
                "base_mean": np.linspace(10, 300, 8),
            }
        )
        figures = {
            "ordination": iu.pl.ordination(
                cohort_state["pcoa"],
                metadata=cohort_state["metadata"],
                hue="condition",
                permanova=cohort_state["permanova"],
            ),
            "diversity_box": iu.pl.diversity_box(
                cohort_state["features"], metric="shannon", group="condition"
            ),
            "diversity_box_long": iu.pl.diversity_box(
                iu.bulk.skbio_alpha_diversity(cohort_state["abundance"]),
                metric="shannon",
                metadata=cohort_state["metadata"],
                group="condition",
            ),
            "rarefaction": iu.pl.rarefaction(
                iu.bulk.rarefaction_curve(cohort_state["abundance"]), hue="sample_id"
            ),
            "vj_heatmap": iu.pl.vj_heatmap(cohort_state["pairing"]),
            "vj_chord": iu.pl.vj_chord(cohort_state["pairing"]),
            "upset": iu.pl.upset(cohort_state["combinations"]),
            "volcano": iu.pl.volcano(result),
            "ma": iu.pl.ma_plot(result),
            "overlap_heatmap": iu.pl.overlap_heatmap(
                iu.tl.overlap_metrics(cohort_state["abundance"], metric="morisita")
            ),
            "cluster_summary": iu.pl.clone_cluster_summary(cohort_state["clusters"]),
            "seqlogo": iu.pl.seqlogo(cohort_state["logo"]),
            "aa_properties": iu.pl.aa_properties(cohort_state["properties"]),
            "alluvial": iu.pl.alluvial(
                cohort_state["dynamics"],
                stage_col="sample_id",
                clone_col="clone_id",
                category_col="bin",
                weight_col="count",
            ),
            "expansion_scatter": iu.pl.expansion_scatter(
                cohort_state["abundance"], baseline="healthy_d0", comparison="tumour_d0"
            ),
            "isotype_bar": iu.pl.isotype_bar(bcr_state["usage"]),
            "isotype_flow": iu.pl.isotype_flow(bcr_state["edges"]),
            "shm_violin": iu.pl.shm_violin(bcr_state["shm"]),
            "lineage_tree": iu.pl.lineage_tree(bcr_state["trees"], clone_id="BCR0"),
        }
        for name, produced in figures.items():
            _assert_figure(produced, tmp_path, name)
        plt.close("all")


def test_single_cell_plots(single_cell, tmp_path):
    mdata = single_cell["mdata"]
    enrichment = pd.DataFrame(
        {
            "sample_id": np.repeat(["s0", "s1"], 12),
            "clone_id": (["c0"] * 3 + ["c1"] * 3 + ["c2"] * 3 + ["c3"] * 3) * 2,
            "phenotype": ["naive", "effector", "memory"] * 8,
            "odds_ratio": np.linspace(0.5, 8, 24),
            "p_value": np.linspace(0.001, 0.4, 24),
            "fdr": np.linspace(0.002, 0.5, 24),
        }
    )
    composition = iu.tl.phenotype_composition(mdata)
    flow = iu.tl.phenotype_flow(mdata, from_sample="s0", to_sample="s1")
    with iu.pl.style("nature"):
        figures = {
            "embedding_cat": iu.pl.embedding(mdata, color="cell_state"),
            "embedding_num": iu.pl.embedding(mdata, color="pseudotime"),
            "expansion_status": iu.pl.expansion_umap(mdata),
            "expansion_size": iu.pl.expansion_umap(mdata, mode="size"),
            "clone_highlight": iu.pl.clone_highlight(mdata, top_n=3),
            "chain_qc": iu.pl.chain_qc(single_cell["chain_qc"]),
            "expansion_bar": iu.pl.expansion_bar(single_cell["expansion"]),
            "clone_size_rank": iu.pl.clone_size_rank(single_cell["ranking"]),
            "clone_distribution": iu.pl.clone_distribution(single_cell["distribution"]),
            "expansion_by_phenotype": iu.pl.expansion_by_phenotype(
                single_cell["phenotype"], group_col="sample_id"
            ),
            "clone_pseudotime": iu.pl.clone_pseudotime(single_cell["pseudotime"]),
            "sharing_heatmap": iu.pl.sharing_heatmap(single_cell["sharing"]),
            "clone_upset": iu.pl.clone_upset(single_cell["combinations"]),
            "enrichment_dot": iu.pl.clone_state_enrichment(enrichment),
            "cdr3_logo": iu.pl.cdr3_logo(mdata, groupby="sample_id"),
            "phenotype_flow_alluvial": iu.pl.phenotype_flow(flow, kind="alluvial"),
            "phenotype_flow_heatmap": iu.pl.phenotype_flow(flow),
            "phenotype_composition": iu.pl.phenotype_composition(composition),
        }
        for name, produced in figures.items():
            _assert_figure(produced, tmp_path, name)
        plt.close("all")


def test_namespace_exports_include_new_features():
    for name in (
        "pcoa",
        "permanova",
        "sample_feature_table",
        "vj_pairing",
        "cluster_cdr3",
        "kmer_enrichment",
        "clone_dynamics",
        "isotype_usage",
        "class_switch",
        "shm_summary",
        "lineage_trees",
        "chain_qc_summary",
        "repertoire_diversity",
        "clone_sharing",
        "read_vdjdb",
        "annotate_specificity",
    ):
        assert callable(getattr(iu.tl, name))
    for name in (
        "style",
        "save",
        "ordination",
        "diversity_box",
        "vj_heatmap",
        "vj_chord",
        "upset",
        "volcano",
        "ma_plot",
        "seqlogo",
        "alluvial",
        "isotype_bar",
        "shm_violin",
        "lineage_tree",
        "cdr3_logo",
        "clone_state_enrichment",
        "chain_qc",
        "expansion_umap",
        "clone_highlight",
    ):
        assert callable(getattr(iu.pl, name))
    assert callable(iu.io.read_vdjdb) and callable(iu.read_mcpas)