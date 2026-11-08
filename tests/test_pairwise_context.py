import pandas as pd
import pytest
from immune.clonetrack import clonetrack_pairwise


def repertoire():
    return pd.DataFrame({
        "sample_id": ["T0", "T0", "ACTP", "ACTP"],
        "clone_id": ["A", "B", "A", "B"],
        "count": [1, 1000, 1000, 1000],
        "patient": ["P1"] * 4,
        "compartment": ["tumor", "tumor", "product", "product"],
    })


def test_cross_compartment_is_explicit_and_recorded():
    table = repertoire()
    with pytest.raises(ValueError, match="compartment"):
        clonetrack_pairwise(table, baseline_sample="T0", comparison_sample="ACTP")
    result = clonetrack_pairwise(
        table, baseline_sample="T0", comparison_sample="ACTP", allow_cross_compartment=True,
    )
    assert result.comparison_type.eq("cross_compartment_enrichment").all()
    assert result.attrs["clonetrack"]["paper_compatible"] is False
    assert result.n_tested_clones.eq(2).all()


def test_cross_compartment_never_allows_pooled_patients():
    table = repertoire()
    table.loc[table.sample_id.eq("ACTP"), "patient"] = "P8"
    with pytest.raises(ValueError, match="patient"):
        clonetrack_pairwise(
            table, baseline_sample="T0", comparison_sample="ACTP", allow_cross_compartment=True,
        )
