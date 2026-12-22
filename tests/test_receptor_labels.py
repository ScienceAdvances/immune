import pytest

import immune as iu


def test_left_join_uses_ids_and_checks_metadata():
    pytest.importorskip("scirpy")
    data = iu.datasets.toy_multimodal()
    gex, airr = data.mod["gex"], data.mod["airr"]
    airr.obs["clone_id"] = airr.obs_names
    data = iu.pp.merge_with_transcriptome(gex, airr[::-1].copy())
    labels = iu.get.receptor_labels(data)
    assert labels.index.equals(gex.obs_names)
    assert (
        labels.loc[labels.has_airr, "airr:clone_id"].tolist()
        == labels.index[labels.has_airr].tolist()
    )
    assert labels["airr:clone_id"].isna().sum() == 4
    data.mod["airr"].obs["donor_id"] = "conflict"
    with pytest.raises(ValueError, match="donor_id"):
        iu.get.receptor_labels(data)


def test_paired_metrics_keep_donor_key_and_exclude_incomplete_pairs():
    import pandas as pd

    frame = pd.DataFrame(
        {
            "sample_id": list("abcdefg"),
            "donor_id": list("1122334"),
            "group": [0, 1, 0, 1, 0, 1, 0],
            "score": [1, 3, 4, 8, 3, 7, 12],
        }
    )
    tests = iu.tl.test_group_differences(
        frame, group="group", metric="score", paired_col="donor_id"
    )
    assert tests.loc[0, "test"] == "wilcoxon"
    assert tests.loc[0, "n_samples"] == 6
    assert tests.loc[0, "p_value"] == pytest.approx(0.25)
    frame.loc[6, "donor_id"] = "1"
    with pytest.raises(ValueError, match="Multiple samples"):
        iu.tl.test_group_differences(frame, group="group", metric="score", paired_col="donor_id")
