"""Regression: immune tables stored in uns must survive h5ad/h5mu serialisation."""

import anndata
import numpy as np
import pandas as pd

from immune._objects import record


def test_record_normalizes_nullable_string_columns(tmp_path):
    data = anndata.AnnData(np.ones((2, 2), dtype="float32"))
    table = pd.DataFrame(
        {
            "match_key": pd.Series(["a", pd.NA], dtype="string"),
            "value": [1, 2],
        }
    )
    record(data, "demo", table)
    stored = data.uns["immune"]["demo"]["table"]
    assert not isinstance(stored["match_key"].dtype, pd.StringDtype)
    assert pd.isna(stored["match_key"].iloc[1])
    out = tmp_path / "immune_uns.h5ad"
    data.write_h5ad(out)
    reloaded = anndata.read_h5ad(out)
    assert reloaded.uns["immune"]["demo"]["table"]["match_key"].tolist()[:1] == ["a"]
