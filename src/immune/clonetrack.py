"""Original CloneTrack (Rojas/Sethna, Nature 2023) and explicit alternatives.

Independent implementation; no author source is bundled. See the user guide
for reference-source hashes and numerical regression checks. The old BH-based
``longitudinal_expansion`` interface is a separate exploratory method.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Sequence
from dataclasses import dataclass
from functools import cache
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from .clonotypes import CloneDefinition, clone_abundance
from .schema import clean_gene_call, validate_rearrangements

CLONETRACK_DEFINITION = CloneDefinition(
    sequence="junction", loci=("TRB",), use_v=True, use_j=True, use_alleles=False
)
REFERENCE = "Rojas, Sethna et al. Nature 2023; doi:10.1038/s41586-023-06063-y"
METHODS = ("original", "holm")
AUTHOR_SOURCE_SHA256 = {
    "CloneTrack.py": "a8df1d0d20e2574c54921456ad3827caa593ac3fbbf5b63028999158cb9b7310",
    "TcellRepertoire.py": "11374d850c2eae6ad6163db11b86aa0247ab178a559dfb4955586a00f9a62c8c",
    "tcr_errors.py": "d8373206592bcd0a4de6e064653323be340a8adc26118443b9e27aa76a0569a4",
    "tcr_seq_and_clone_definitions.py": "32cb844488439083fcf0e104014023cf7f4e152f8daee6f2794c825856e2cb4f",
    "tcr_utils.py": "2d3c052e4f0a7a2b1714aaeae7f763f1cbf98896a095f5d81132d55f0916eb88",
}


@dataclass
class CloneTrackResult:
    """All follow-up clones, pairwise tests and serializable method provenance.

    QC/history failures remain in ``summary``. ``candidates`` selects only
    ``expanded=True``. Bonferroni/Holm adjusted P values are not BH q values.
    Neither method establishes peptide specificity or creates biological replication.
    """

    summary: pd.DataFrame
    comparisons: pd.DataFrame
    parameters: dict

    @property
    def candidates(self) -> pd.DataFrame:
        return self.summary.loc[self.summary["expanded"]].copy()

    def write(self, directory: str | Path) -> None:
        """Save all tests, candidates and parameters.json to a new/empty directory."""
        directory = Path(directory)
        if directory.exists() and any(directory.iterdir()):
            raise FileExistsError(f"Output directory is not empty: {directory}")
        # Validate JSON before writing any files.
        metadata = json.dumps(self.parameters, indent=2, ensure_ascii=False, allow_nan=False)
        directory.mkdir(parents=True, exist_ok=True)
        self.summary.to_csv(directory / "summary.csv", index=False)
        self.comparisons.to_csv(directory / "comparisons.csv", index=False)
        self.candidates.to_csv(directory / "candidates.csv", index=False)
        (directory / "parameters.json").write_text(metadata + "\n", encoding="utf-8")


def _provenance(**parameters) -> dict:
    return {
        "reference": REFERENCE,
        "reference_source_sha256": dict(AUTHOR_SOURCE_SHA256),
        "implementation": "immune.clonetrack",
        "implementation_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "count_rounding": "none",
        "normalization": "int(N/fold_change)",
        **parameters,
    }


def _names(values: Sequence[str], name: str) -> list[str]:
    if isinstance(values, str):
        raise TypeError(f"{name} must be a sequence of IDs, not a string")
    result = list(values)
    if not result or any(not isinstance(x, str) or not x.strip() for x in result):
        raise ValueError(f"{name} must contain nonempty string IDs")
    if len(result) != len(set(result)):
        raise ValueError(f"{name} contains duplicate IDs")
    return result


def _counts(abundance: pd.DataFrame) -> pd.DataFrame:
    required = {"sample_id", "clone_id", "count"}
    if not required.issubset(abundance):
        raise ValueError(f"Missing abundance columns: {sorted(required - set(abundance))}")
    if abundance.empty:
        raise ValueError("CloneTrack requires a nonempty, unfiltered repertoire")
    for column in ("sample_id", "clone_id"):
        if not abundance[column].map(lambda x: isinstance(x, str) and bool(x.strip())).all():
            raise ValueError(f"{column} must contain nonempty string IDs")
    if abundance.duplicated(["sample_id", "clone_id"]).any():
        raise ValueError("Use one row per sample_id and clone_id; aggregate source records first")
    values = pd.to_numeric(abundance["count"], errors="raise").to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("CloneTrack counts must be finite and nonnegative")
    if (values != np.floor(values)).any():
        raise ValueError(
            "Strict CloneTrack requires integer counts; fractional counts are not rounded"
        )
    if (values >= 2**53).any() or values.sum() >= 2**53:
        raise ValueError("Counts exceed the exact integer range supported by this interface")
    if "count_unit" in abundance and not abundance["count_unit"].eq("read").all():
        raise ValueError("The 2023 bulk workflow requires read counts, not UMI/cell counts")
    table = abundance[["sample_id", "clone_id"]].copy()
    table["count"] = values.astype(np.int64)
    return (
        table.pivot(index="clone_id", columns="sample_id", values="count")
        .fillna(0)
        .astype(np.int64)
    )


def _select(matrix: pd.DataFrame, samples: Sequence[str]) -> pd.DataFrame:
    unknown = set(samples) - set(matrix.columns)
    if unknown:
        raise ValueError(f"Missing sample repertoires: {sorted(unknown)}")
    selected = matrix.loc[:, list(samples)]
    empty = selected.columns[selected.sum(axis=0).le(0)].tolist()
    if empty:
        raise ValueError(f"Zero-depth repertoires cannot establish absence: {empty}")
    return selected


def _one_context(
    abundance: pd.DataFrame, samples: Sequence[str], *, allow_cross_compartment: bool = False,
) -> None:
    selected = abundance.loc[abundance["sample_id"].isin(samples)]
    for column in ("donor_id", "patient", "compartment"):
        if column == "compartment" and allow_cross_compartment:
            continue
        if column in selected and selected[column].nunique(dropna=False) != 1:
            raise ValueError(f"Analyze one {column} at a time; do not pool donors or compartments")


def _strict_definition(abundance: pd.DataFrame) -> None:
    required = {"clone_id", "locus", "junction", "v_call", "j_call"}
    if not required.issubset(abundance):
        raise ValueError("Priming requires TRB NT+V+J abundance from pp.clonetrack_abundance")
    if not abundance["locus"].eq("TRB").all():
        raise ValueError("Priming requires only TRB clones")
    nt = abundance["junction"].astype("string")
    v = abundance["v_call"].map(lambda x: clean_gene_call(x, keep_allele=False)).astype("string")
    j = abundance["j_call"].map(lambda x: clean_gene_call(x, keep_allele=False)).astype("string")
    expected = "TRB|NT|" + nt + "|V|" + v + "|J|" + j
    if not abundance["clone_id"].eq(expected).fillna(False).all():
        raise ValueError("Clone IDs do not encode TRB CDR3 NT + deterministic V/J genes")


def clonetrack_sequence_qc(chains: pd.DataFrame) -> pd.DataFrame:
    """Diagnose sequence validity separately from optional canonical C/F ends.

    Returns every source row, without filtering or editing sequences/counts.
    ``original_valid`` checks explicit sequence/frame/length requirements.
    ``canonical_ends`` is a separate annotation: upstream does not enforce it.
    ``strict_valid`` additionally requires C/F amino-acid ends and their codons.
    Rows outside productive TRB are retained for audit, not used in abundance.
    """
    validate_rearrangements(chains)
    columns = [
        "sample_id",
        "source_clonotype_id",
        "locus",
        "productive",
        "junction",
        "junction_aa",
        "read_count",
    ]
    qc = chains[columns].copy().reset_index(drop=True)
    qc.insert(0, "input_row", np.arange(len(qc)))
    nt, aa = qc["junction"].astype("string"), qc["junction_aa"].astype("string")
    qc["productive_trb"] = qc["locus"].eq("TRB") & qc["productive"].eq(True).fillna(False)
    qc["nt_unambiguous"] = nt.str.fullmatch("[ACGT]+").fillna(False)
    qc["in_frame"] = nt.str.len().mod(3).eq(0).fillna(False)
    qc["aa_valid"] = aa.str.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+").fillna(False)
    qc["length_consistent"] = nt.str.len().eq(3 * aa.str.len()).fillna(False)
    qc["canonical_ends"] = (
        aa.str.startswith("C").fillna(False)
        & aa.str.endswith("F").fillna(False)
        & nt.str[:3].isin(["TGT", "TGC"])
        & nt.str[-3:].isin(["TTT", "TTC"])
    )
    qc["original_valid"] = qc[["nt_unambiguous", "in_frame", "aa_valid", "length_consistent"]].all(
        axis=1
    )
    qc["strict_valid"] = qc["original_valid"] & qc["canonical_ends"]
    return qc


def clonetrack_abundance(
    chains: pd.DataFrame, *, sequence_validation: str = "original"
) -> pd.DataFrame:
    """Paper productive TRB NT+V+J abundance, explicitly counted in reads.

    Canonical input comes from ``io.read_mixcr/read_airr``. Invalid productive
    TRB records raise rather than silently reducing full-library denominators.
    Reader best/first V/J calls are deterministic; alleles are ignored.
    Default sequence_validation='original' does NOT impose canonical C/F ends:
    the author reader does not enforce that extra sequence-pattern filter.
    Explicit 'strict' adds the C/F check and raises on failures, never drops
    rows silently. Inspect pp.clonetrack_sequence_qc for per-record reasons.
    Basic nucleotide/frame/amino-acid length validity remains required.
    Fractional counts are not rounded.
    """
    validate_rearrangements(chains)
    if sequence_validation not in ("original", "strict"):
        raise ValueError("sequence_validation must be 'original' or 'strict'")
    selected = chains.loc[chains["locus"].eq("TRB")].copy()
    if selected["productive"].isna().any():
        raise ValueError("Productivity must be known for every TRB record")
    selected = selected.loc[selected["productive"].eq(True)].copy()
    if selected.empty:
        raise ValueError("No productive TRB records")
    count = pd.to_numeric(selected["read_count"], errors="raise")
    if not np.isfinite(count.to_numpy(dtype=float)).all() or count.lt(0).any():
        raise ValueError("Productive TRB read counts must be finite and nonnegative")
    if count.mod(1).ne(0).any():
        raise ValueError("Strict CloneTrack requires integer read counts; no implicit rounding")
    selected = selected.loc[count.gt(0)].copy()
    if selected.empty:
        raise ValueError("No positive productive TRB read counts")
    if selected["cell_id"].notna().any():
        raise ValueError("Use bulk chain records, not cell-tagged records")
    ids = ["sample_id", "source", "source_clonotype_id"]
    if selected[ids].isna().any().any() or selected["source_clonotype_id"].astype(str).eq("").any():
        raise ValueError("Bulk records require sample, source and source_clonotype_id")
    if selected.duplicated(ids).any():
        raise ValueError("Duplicated source clonotype records; resolve duplicate inputs first")
    sequence_qc = clonetrack_sequence_qc(selected)
    valid = sequence_qc[f"{sequence_validation}_valid"]
    if not valid.all():
        examples = (
            sequence_qc.loc[~valid, ["sample_id", "source_clonotype_id"]].head(3).to_dict("records")
        )
        raise ValueError(
            f"{int((~valid).sum())} productive TRB records fail sequence_validation="
            f"{sequence_validation!r}; examples: {examples}. "
            "Inspect iu.pp.clonetrack_sequence_qc(chains). 'original' does not require C/F ends."
        )
    for column, prefix in (("v_call", "TRBV"), ("j_call", "TRBJ")):
        genes = selected[column].map(lambda x: clean_gene_call(x, keep_allele=False))
        if not genes.astype("string").str.match(prefix + r"\d").fillna(False).all():
            raise ValueError(f"Deterministic {column} is missing/unresolved; do not drop its reads")
    result = clone_abundance(selected, CLONETRACK_DEFINITION, count_col="read_count")
    result["clone_definition"] = CLONETRACK_DEFINITION.label
    result["sequence_validation"] = sequence_validation
    # Preserve sample-level context so downstream pooling guards still work.
    for column in ("donor_id", "patient", "compartment"):
        if column in selected:
            context = selected.groupby("sample_id", observed=True)[column]
            if context.nunique(dropna=False).gt(1).any():
                raise ValueError(f"Conflicting {column} values within one sample")
            result[column] = result["sample_id"].map(context.first())
    _counts(result)
    result.attrs["clonetrack"] = _provenance(
        clone_definition=CLONETRACK_DEFINITION.label,
        count_unit="read",
        input_records=len(chains),
        productive_trb_records=len(selected),
        sequence_validation=sequence_validation,
        noncanonical_end_records=int((~sequence_qc["canonical_ends"]).sum()),
        noncanonical_end_reads=float(
            sequence_qc.loc[~sequence_qc["canonical_ends"], "read_count"].sum()
        ),
    )
    return result


def _settings(fold_change: float, alpha: float, method: str) -> None:
    if not np.isfinite(fold_change) or fold_change < 1:
        raise ValueError("fold_change must be finite and >=1")
    if not np.isfinite(alpha) or not 0 < alpha < 1:
        raise ValueError("alpha must lie strictly between 0 and 1")
    if method not in METHODS:
        raise ValueError(f"method must be one of {METHODS}; original is the paper default")


def _holm(pvalues: np.ndarray) -> np.ndarray:
    """Holm step-down adjusted P values; one joint, explicitly defined family."""
    order = np.argsort(pvalues, kind="stable")
    ordered = np.maximum.accumulate(pvalues[order] * np.arange(len(order), 0, -1))
    result = np.empty(len(order), dtype=float)
    result[order] = np.clip(ordered, 0, 1)
    return result


def _pairwise(matrix, baseline, comparison, *, fold_change, alpha, clones=None):
    pair = _select(matrix, [baseline, comparison])
    n_total, m_total = (int(x) for x in pair.sum(axis=0))
    effective_n = int(n_total / fold_change)
    if effective_n < 1:
        raise ValueError("Baseline depth is too small after int(N/fold_change) scaling")
    union = pair.index[pair.gt(0).any(axis=1)]
    n_tests = len(union)
    pair = pair.reindex(union if clones is None else list(clones), fill_value=0)

    @cache
    def test(n, m):
        # Match upstream: direction is checked AFTER integer rescaling.
        if n / effective_n > m / m_total:
            return 1.0
        return float(
            fisher_exact([[n, effective_n - n], [m, m_total - m]], alternative="two-sided").pvalue
        )

    n, m = pair[baseline].to_numpy(), pair[comparison].to_numpy()
    p = np.array([test(int(x), int(y)) for x, y in zip(n, m)])
    frequency_n, frequency_m = n / n_total, m / m_total
    pseudo_n = np.where(n == 0, 1 / 3, n) / n_total
    pseudo_m = np.where(m == 0, 1 / 3, m) / m_total
    fold = np.divide(frequency_m, frequency_n, out=np.full(len(n), np.inf), where=n > 0)
    fold[(n == 0) & (m == 0)] = np.nan
    adjusted = np.clip(p * n_tests, 0, 1)
    return pd.DataFrame(
        {
            "clone_id": pair.index,
            "baseline_sample": baseline,
            "comparison_sample": comparison,
            "baseline_count": n,
            "comparison_count": m,
            "baseline_total": n_total,
            "comparison_total": m_total,
            "effective_baseline_total": effective_n,
            "baseline_frequency": frequency_n,
            "comparison_frequency": frequency_m,
            "baseline_pseudo_frequency": pseudo_n,
            "comparison_pseudo_frequency": pseudo_m,
            "fold_change": fold,
            "pseudo_fold_change": pseudo_m / pseudo_n,
            "passes_fold_change": n / effective_n <= m / m_total,
            "p_value": p,
            "n_tested_clones": n_tests,
            "adjusted_p_value": adjusted,
            "expanded": adjusted < alpha,
        }
    ).reset_index(drop=True)


def clonetrack_pairwise(
    abundance: pd.DataFrame,
    *,
    baseline_sample: str,
    comparison_sample: str,
    fold_change: float = 2,
    alpha: float = 0.001,
    method: str = "original",
    allow_cross_compartment: bool = False,
) -> pd.DataFrame:
    """Original scaled two-sided Fisher + pair-union Bonferroni by default.

    This low-level numerical interface assumes correctly defined clone keys
    and FULL productive-library counts. Use pp.clonetrack_abundance first.
    It does not impose priming QC or historical absence. ``method='holm'`` is
    an explicit alternative: Holm over this pair's union. It is NOT the paper.
    allow_cross_compartment=True explicitly permits exploratory cross-material
    enrichment comparisons. Donor consistency is still required. Such comparisons
    retain the statistical kernel but are not the paper's vaccination design.
    Metadata is stored in attrs['clonetrack']; method/alpha are also CSV columns.
    """
    _settings(fold_change, alpha, method)
    samples = _names([baseline_sample, comparison_sample], "samples")
    if not isinstance(allow_cross_compartment, bool):
        raise TypeError("allow_cross_compartment must be a bool")
    _one_context(abundance, samples, allow_cross_compartment=allow_cross_compartment)
    selected = abundance.loc[abundance["sample_id"].isin(samples)]
    cross_compartment = "compartment" in selected and selected["compartment"].nunique(dropna=False) > 1
    result = _pairwise(
        _counts(abundance), baseline_sample, comparison_sample, fold_change=fold_change, alpha=alpha
    )
    if method == "holm":
        result["adjusted_p_value"] = _holm(result["p_value"].to_numpy())
        result["expanded"] = result["adjusted_p_value"].lt(alpha)
    result["method"], result["alpha"] = method, alpha
    result["comparison_type"] = (
        "cross_compartment_enrichment" if cross_compartment else "within_compartment"
    )
    result.attrs["clonetrack"] = _provenance(
        method=method,
        alpha=alpha,
        fold_change=fold_change,
        baseline_sample=baseline_sample,
        comparison_sample=comparison_sample,
        correction="pair-union Bonferroni" if method == "original" else "pair-union Holm",
        profile="pairwise-count-kernel",
        paper_compatible=method == "original" and not cross_compartment,
        allow_cross_compartment=allow_cross_compartment,
        comparison_type="cross_compartment_enrichment" if cross_compartment else "within_compartment",
    )
    return result


def clonetrack_expansion(
    abundance: pd.DataFrame,
    *,
    sample_order: Sequence[str],
    baseline_sample: str,
    last_sample: str | None = None,
    fold_change: float = 2,
    alpha: float = 0.001,
    use_qc: bool = False,
    qc_samples: Sequence[str] | None = None,
    min_count: int = 3,
    min_samples: int = 2,
    de_novo_count_thresh: float | None = None,
    de_novo_freq_thresh: float | None = None,
    method: str = "original",
) -> CloneTrackResult:
    """Author expansion algorithm, with transparent QC and historical checks.

    All ordered samples after baseline through last_sample are compared.
    History includes every sample through baseline. QC uses the full ordered
    series by default, exactly as upstream; qc_samples explicitly scopes it.
    Original: each pair's full union determines Bonferroni BEFORE filtering;
    select minimum pair-adjusted P and multiply by the number of comparisons.
    Holm alternative: one joint family of ALL pair-union clone/time tests,
    before filtering, with no additional timepoint multiplication. Both retain
    ineligible follow-up clones for audit. Only ``candidates`` selects hits.
    Supply one donor's complete, chronological blood series, not pooled tissue.
    """
    _settings(fold_change, alpha, method)
    order = _names(sample_order, "sample_order")
    if baseline_sample not in order or (last_sample is not None and last_sample not in order):
        raise ValueError("baseline_sample and last_sample must be in sample_order")
    start = order.index(baseline_sample)
    end = len(order) - 1 if last_sample is None else order.index(last_sample)
    if end <= start:
        raise ValueError("At least one comparison after baseline is required")
    for name, value in (("min_count", min_count), ("min_samples", min_samples)):
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValueError(f"{name} must be a positive integer")
    for name, threshold in (
        ("de_novo_count_thresh", de_novo_count_thresh),
        ("de_novo_freq_thresh", de_novo_freq_thresh),
    ):
        if threshold is not None and (not np.isfinite(threshold) or threshold < 0):
            raise ValueError(f"{name} must be finite and nonnegative")
    qc_order = order if qc_samples is None else _names(qc_samples, "qc_samples")
    if set(qc_order) - set(order):
        raise ValueError("qc_samples must be contained in sample_order")
    _one_context(abundance, order)
    matrix = _select(_counts(abundance), order)
    followups, history = order[start + 1 : end + 1], order[: start + 1]
    comparisons = pd.concat(
        [
            _pairwise(matrix, baseline_sample, sample, fold_change=fold_change, alpha=alpha)
            for sample in followups
        ],
        ignore_index=True,
    )
    comparisons["pair_bonferroni_p_value"] = comparisons["adjusted_p_value"]
    if method == "holm":
        comparisons["adjusted_p_value"] = _holm(comparisons["p_value"].to_numpy())
        comparisons["expanded"] = comparisons["adjusted_p_value"].lt(alpha)
    comparisons["method"], comparisons["alpha"] = method, alpha
    ids = matrix.index[matrix[followups].gt(0).any(axis=1)]
    relevant = comparisons.loc[comparisons["clone_id"].isin(ids)]
    best = relevant.groupby("clone_id", sort=False)["adjusted_p_value"].idxmin()
    summary = (
        comparisons.loc[best]
        .copy()
        .rename(
            columns={
                "comparison_sample": "best_sample",
                "adjusted_p_value": "selected_comparison_p_value",
            }
        )
    )
    summary = summary.drop(columns="expanded").set_index("clone_id").reindex(ids)
    summary["n_comparisons"] = len(followups)
    summary["adjusted_p_value"] = np.clip(
        summary["selected_comparison_p_value"] * (len(followups) if method == "original" else 1),
        0,
        1,
    )
    summary["n_qc_samples"] = matrix.loc[ids, qc_order].ge(min_count).sum(axis=1)
    summary["passes_qc"] = summary["n_qc_samples"].ge(min_samples) if use_qc else True
    summary["max_pre_count"] = matrix.loc[ids, history].max(axis=1)
    summary["max_pre_frequency"] = (
        matrix[history].div(matrix[history].sum(axis=0)).loc[ids].max(axis=1)
    )
    summary["passes_de_novo"] = True
    if de_novo_count_thresh is not None:
        summary["passes_de_novo"] &= summary["max_pre_count"].le(de_novo_count_thresh)
    if de_novo_freq_thresh is not None:
        summary["passes_de_novo"] &= summary["max_pre_frequency"].le(de_novo_freq_thresh)
    summary["eligible"] = summary["passes_qc"] & summary["passes_de_novo"]
    summary["statistically_expanded"] = summary["adjusted_p_value"].lt(alpha)
    summary["expanded"] = summary["eligible"] & summary["statistically_expanded"]
    summary = (
        summary.reset_index()
        .sort_values(["adjusted_p_value", "clone_id"], kind="stable")
        .reset_index(drop=True)
    )
    parameters = _provenance(
        method=method,
        paper_compatible=method == "original",
        profile="longitudinal-count-kernel",
        sample_order=order,
        baseline_sample=baseline_sample,
        last_sample=order[end],
        comparison_samples=followups,
        prior_samples=history,
        qc_samples=qc_order,
        use_qc=use_qc,
        min_count=min_count,
        min_samples=min_samples,
        de_novo_count_thresh=de_novo_count_thresh,
        de_novo_freq_thresh=de_novo_freq_thresh,
        fold_change=fold_change,
        alpha=alpha,
        n_joint_tests=len(comparisons),
        correction=(
            "pair-union Bonferroni then timepoint Bonferroni"
            if method == "original"
            else "joint clone-by-time Holm; no extra timepoint correction"
        ),
    )
    summary.attrs["clonetrack"] = parameters
    comparisons.attrs["clonetrack"] = parameters
    return CloneTrackResult(summary, comparisons, parameters)


def clonetrack_priming(
    abundance: pd.DataFrame,
    *,
    sample_order: Sequence[str],
    baseline_sample: str,
    last_sample: str,
    qc_samples: Sequence[str] | None = None,
    method: str = "original",
) -> CloneTrackResult:
    """2023 priming profile: NT+V/J, all pre-counts=0, >=3 reads in >=2 samples,
    2-fold modified Fisher, original pair/time Bonferroni and adjusted P <0.001.

    baseline is immediately pre-prime; last_sample is the final pre-chemo sample.
    Caller supplies true treatment-aligned labels and complete blood history.
    QC defaults to the entire sample_order, matching author code. A single
    positive follow-up cannot pass two-sample QC and is never rescued by lowering
    the threshold. ``method='holm'`` explicitly changes only the correction
    procedure, retains all biological/QC rules, and is recorded as non-paper.
    """
    _strict_definition(abundance)
    order = _names(sample_order, "sample_order")
    if set(abundance["sample_id"]) != set(order):
        raise ValueError(
            "Priming sample_order must cover every input sample; explicitly select the complete "
            "blood series first, without omitting earlier samples"
        )
    result = clonetrack_expansion(
        abundance,
        sample_order=order,
        baseline_sample=baseline_sample,
        last_sample=last_sample,
        fold_change=2,
        alpha=0.001,
        use_qc=True,
        qc_samples=qc_samples,
        min_count=3,
        min_samples=2,
        de_novo_count_thresh=0,
        method=method,
    )
    result.parameters["profile"] = "Rojas2023-vaccine-priming"
    result.parameters["clone_definition"] = CLONETRACK_DEFINITION.label
    return result


def clonetrack_boost(
    abundance: pd.DataFrame,
    *,
    baseline_sample: str,
    comparison_sample: str,
    clones: Sequence[str],
) -> pd.DataFrame:
    """2023 known-clone booster re-expansion: ordinary Fisher, factor 1,
    no multiple-test correction, P <0.01. Not the 2025 de-novo boost screen.

    clones is the PREVIOUSLY identified priming-clone list. Full sample totals
    are retained before selecting these clones. The author expansion direction
    guard is retained. Unknown/undetected nominated clones receive P=1.
    """
    ids = _names(clones, "clones")
    samples = _names([baseline_sample, comparison_sample], "samples")
    _one_context(abundance, samples)
    result = _pairwise(
        _counts(abundance),
        baseline_sample,
        comparison_sample,
        fold_change=1,
        alpha=0.01,
        clones=ids,
    )
    result["adjusted_p_value"] = result["p_value"]
    result["expanded"] = result["p_value"].lt(0.01)
    result["method"], result["alpha"] = "original", 0.01
    result.attrs["clonetrack"] = _provenance(
        profile="Rojas2023-known-clone-boost",
        method="original",
        paper_compatible=True,
        baseline_sample=baseline_sample,
        comparison_sample=comparison_sample,
        fold_change=1,
        alpha=0.01,
        correction=None,
        previously_identified_clones=ids,
    )
    return result


def clonetrack_timecourse(
    abundance: pd.DataFrame,
    *,
    sample_order: Sequence[str],
    clones: Sequence[str] | None = None,
    trajectory_type: str = "frequency",
    aggregate: bool = False,
) -> pd.DataFrame:
    """Author trajectories: 1/3 replaces ONLY zero counts, without changing N.

    pseudo_frequency divides zero-replaced counts by each full library N.
    frequency_for_plot replaces zero frequencies by 1/(3*max(N)). Aggregate
    counts are summed BEFORE zero substitution. Nonzero values are unchanged.
    """
    order = _names(sample_order, "sample_order")
    matrix = _select(_counts(abundance), order)
    totals = matrix.sum(axis=0)
    if clones is not None:
        matrix = matrix.reindex(_names(clones, "clones"), fill_value=0)
    if aggregate:
        matrix = pd.DataFrame([matrix.sum(axis=0)], index=pd.Index(["aggregate"], name="clone_id"))
    matrix = matrix.astype(float)
    if trajectory_type == "count":
        result = matrix
    elif trajectory_type == "pseudo_count":
        result = matrix.mask(matrix.eq(0), 1 / 3)
    elif trajectory_type == "frequency":
        result = matrix.div(totals)
    elif trajectory_type == "pseudo_frequency":
        result = matrix.mask(matrix.eq(0), 1 / 3).div(totals)
    elif trajectory_type == "frequency_for_plot":
        frequency = matrix.div(totals)
        result = frequency.mask(frequency.eq(0), 1 / (3 * totals.max()))
    else:
        raise ValueError(
            "Unknown trajectory_type; use count, pseudo_count, frequency, "
            "pseudo_frequency, or frequency_for_plot"
        )
    result.attrs["clonetrack"] = _provenance(
        profile="author-timecourse",
        method="original",
        sample_order=order,
        trajectory_type=trajectory_type,
        aggregate=aggregate,
    )
    return result


def clonetrack_map_cells(
    chains: pd.DataFrame, candidates: pd.DataFrame, *, match: str = "nt"
) -> pd.DataFrame:
    """Map bulk candidates to productive single-cell TRB by exact nucleotide match.

    Rojas2023 describes exact nucleotide matching for single-cell identification.
    ``nt`` is therefore default, independently of bulk NT+V/J statistics.
    Optional ``nt_vj`` additionally requires equal V/J; it is logged separately.
    All matching beta chains are retained. A cell matching multiple candidate
    identities is explicitly ambiguous, not assigned an arbitrary best chain.
    Call once per patient; both tables require a nonmissing donor_id column.
    """
    validate_rearrangements(chains)
    if match not in {"nt", "nt_vj"}:
        raise ValueError("match must be nt or nt_vj")
    required = {"clone_id", "junction", "donor_id"}
    if not required.issubset(candidates):
        raise ValueError("Candidates require clone_id, junction and donor_id")
    if "donor_id" not in chains:
        raise ValueError("Single-cell chains require donor_id")
    for table in (chains, candidates):
        if table["donor_id"].isna().any():
            raise ValueError("Donor identifiers must not be missing")
    donors = chains["donor_id"].unique()
    if len(donors) != 1 or (len(candidates) and set(candidates["donor_id"]) != set(donors)):
        raise ValueError("Map one matching donor at a time")
    if candidates["clone_id"].isna().any() or candidates["clone_id"].duplicated().any():
        raise ValueError("Candidate clone IDs must be nonmissing and unique")
    selected = chains.loc[
        chains["locus"].eq("TRB") & chains["productive"].fillna(False) & chains["cell_id"].notna()
    ].copy()
    selected["_match_nt"] = selected["junction"].astype("string").str.upper()
    candidate_keys = candidates[["clone_id", "junction", "donor_id"]].copy()
    candidate_keys["_match_nt"] = candidate_keys["junction"].astype("string").str.upper()
    if candidate_keys["_match_nt"].isna().any() or candidate_keys["_match_nt"].eq("").any():
        raise ValueError("Candidate nucleotide sequences must be nonmissing")
    keys = ["donor_id", "_match_nt"]
    if match == "nt_vj":
        if not {"v_call", "j_call"}.issubset(candidates):
            raise ValueError("nt_vj requires candidate v_call and j_call")
        for col in ("v_call", "j_call"):
            key = "_match_" + col
            selected[key] = selected[col].map(lambda x: clean_gene_call(x, keep_allele=False))
            candidate_keys[key] = candidates[col].map(
                lambda x: clean_gene_call(x, keep_allele=False)
            )
            if candidate_keys[key].isna().any():
                raise ValueError("nt_vj candidates require resolved V/J calls")
            keys.append(key)
        selected = selected.dropna(subset=keys)
    # Keep only informative cell/sample fields before joining; bulk clone IDs
    # remain the stable candidate IDs, not the single-cell paired clone labels.
    left = selected[["sample_id", "cell_id", *keys]].drop_duplicates()
    right = candidate_keys[["clone_id", *keys]]
    hits = left.merge(right, on=keys, how="inner")
    result = (
        hits[["sample_id", "cell_id", "donor_id", "clone_id"]]
        .drop_duplicates()
        .reset_index(drop=True)
    )
    result["n_candidates_per_cell"] = (
        result.groupby(["sample_id", "cell_id"], observed=True)["clone_id"]
        .transform("nunique")
        .astype(int)
    )
    result["ambiguous"] = result["n_candidates_per_cell"].gt(1)
    result["match_type"] = "exact_nt" if match == "nt" else "exact_nt_vj"
    result.attrs["clonetrack"] = _provenance(
        profile="single-cell-exact-nt-mapping",
        match=match,
        paper_compatible=match == "nt",
        all_matching_beta_chains_retained=True,
        count_unit="cell",
        donor_id=str(donors[0]),
    )
    return result
