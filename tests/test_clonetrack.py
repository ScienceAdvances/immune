import hashlib
import json
import os
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd
from _clonetrack_reference import author_trajectory, reference_classes

import immune as iu
from immune.clonetrack import _holm

FIXTURE = json.loads((Path(__file__).parent / "fixtures/clonetrack_author_golden.json").read_text())


def abundance(samples):
    return pd.DataFrame(
        [
            {"sample_id": s, "clone_id": c, "count": n}
            for s, counts in samples.items()
            for c, n in counts.items()
            if n > 0
        ]
    )


def chains():
    rows = [
        {
            "sample_id": "pre",
            "source_clonotype_id": str(i),
            "read_count": n,
            "v_call": v,
            "junction": "TGTGCTTTT",
            "junction_aa": "CAF",
            "locus": "TRB",
            "productive": True,
            "source": "mixcr",
            "j_call": "TRBJ1-1*01",
        }
        for i, (n, v) in enumerate([(100, "TRBV1*01"), (30, "TRBV2*01"), (20, "TRBV1*02")])
    ]
    return iu.pp.canonicalize(pd.DataFrame(rows))


class AuthorParityTests(unittest.TestCase):
    def test_pairwise_matches_27_author_cases(self):
        for case in FIXTURE["pair_cases"]:
            with self.subTest(case=case["pre"]):
                r = iu.tl.clonetrack_pairwise(
                    abundance({"pre": case["pre"], "post": case["post"]}),
                    baseline_sample="pre",
                    comparison_sample="post",
                ).set_index("clone_id")
                for clone, p in case["raw_p"].items():
                    np.testing.assert_allclose(r.loc[clone, "p_value"], p, rtol=1e-13, atol=0)
                    np.testing.assert_allclose(
                        r.loc[clone, "adjusted_p_value"],
                        case["adjusted_p"][clone],
                        rtol=1e-13,
                        atol=0,
                    )

    def test_four_longitudinal_profiles_match_author_values_and_hits(self):
        for profile in FIXTURE["profiles"]:
            with self.subTest(profile=profile):
                r = iu.tl.clonetrack_expansion(
                    abundance(FIXTURE["samples"]),
                    sample_order=list(FIXTURE["samples"]),
                    baseline_sample="pre",
                    last_sample="p2",
                    use_qc=profile["use_qc"],
                    de_novo_count_thresh=profile["count_threshold"],
                    de_novo_freq_thresh=profile["frequency_threshold"],
                    qc_samples=profile["qc_samples"],
                )
                eligible = r.summary.loc[r.summary.eligible].set_index("clone_id")
                self.assertEqual(set(eligible.index), set(profile["eligible_p"]))
                for clone, p in profile["eligible_p"].items():
                    np.testing.assert_allclose(
                        eligible.loc[clone, "adjusted_p_value"], p, rtol=1e-13, atol=0
                    )
                self.assertEqual(sorted(r.candidates.clone_id), profile["candidates"])

    def test_five_timecourse_modes_match_author(self):
        for kind, values in FIXTURE["trajectories"].items():
            r = iu.tl.clonetrack_timecourse(
                abundance(FIXTURE["samples"]),
                sample_order=list(FIXTURE["samples"]),
                clones=FIXTURE["trajectory_clones"],
                trajectory_type=kind,
            )
            np.testing.assert_allclose(r.to_numpy(), values, rtol=1e-14, atol=0)

    @unittest.skipUnless(
        os.environ.get("CLONETRACK_REFERENCE_DIR"), "external author source not supplied"
    )
    def test_live_unmodified_source(self):
        directory = Path(os.environ["CLONETRACK_REFERENCE_DIR"])
        for name, digest in FIXTURE["source_sha256"].items():
            self.assertEqual(hashlib.sha256((directory / name).read_bytes()).hexdigest(), digest)
        with reference_classes(directory) as reference:
            track = author_trajectory(reference, FIXTURE["samples"], list(FIXTURE["samples"]))
            track.add_expansion_p_value(
                "test", "pre", last_sample="p2", use_qc=True, de_novo_count_thresh=0
            )
            original = track.pvalues["test"].clones_and_data
            r = iu.tl.clonetrack_expansion(
                abundance(FIXTURE["samples"]),
                sample_order=list(FIXTURE["samples"]),
                baseline_sample="pre",
                last_sample="p2",
                use_qc=True,
                de_novo_count_thresh=0,
            )
            eligible = r.summary.loc[r.summary.eligible].set_index("clone_id")
            self.assertEqual(set(eligible.index), set(original))
            for clone, p in original.items():
                np.testing.assert_allclose(
                    eligible.loc[clone, "adjusted_p_value"], p, rtol=1e-13, atol=0
                )
            boost = iu.tl.clonetrack_boost(
                abundance(FIXTURE["samples"]),
                baseline_sample="pre",
                comparison_sample="p1",
                clones=["new", "old", "missing"],
            ).set_index("clone_id")
            author_boost = reference.Tests().compute_fisher_pvalues(
                reference.Counts(FIXTURE["samples"]["p1"]),
                reference.Counts(FIXTURE["samples"]["pre"]),
                foldchange_thresh=1,
                multiple_hypothesis_correction=None,
            )
            for clone in boost.index:
                np.testing.assert_allclose(
                    boost.loc[clone, "p_value"], author_boost[clone], rtol=1e-13, atol=0
                )


class SelectionTests(unittest.TestCase):
    def test_earlier_detection_is_checked_even_if_baseline_zero(self):
        r = iu.tl.clonetrack_expansion(
            abundance(FIXTURE["samples"]),
            sample_order=list(FIXTURE["samples"]),
            baseline_sample="pre",
            last_sample="p2",
            use_qc=True,
            de_novo_count_thresh=0,
        )
        rows = r.summary.set_index("clone_id")
        self.assertEqual(rows.loc["old", "baseline_count"], 0)
        self.assertEqual(rows.loc["old", "max_pre_count"], 5)
        self.assertTrue(rows.loc["old", "statistically_expanded"])
        self.assertFalse(rows.loc["old", "expanded"])
        self.assertTrue(rows.loc["new", "expanded"])

    def test_qc_scope_is_explicit(self):
        kwargs = {
            "sample_order": list(FIXTURE["samples"]),
            "baseline_sample": "pre",
            "last_sample": "p2",
            "use_qc": True,
            "de_novo_count_thresh": 0,
        }
        data = abundance(FIXTURE["samples"])
        full = iu.tl.clonetrack_expansion(data, **kwargs).summary.set_index("clone_id")
        scoped = iu.tl.clonetrack_expansion(
            data, **kwargs, qc_samples=["early", "pre", "p1", "p2"]
        ).summary.set_index("clone_id")
        self.assertTrue(full.loc["single", "passes_qc"])
        self.assertFalse(scoped.loc["single", "passes_qc"])

    def test_single_positive_followup_not_rescued(self):
        data = abundance({"pre": {"bg": 1000}, "post": {"new": 200, "bg": 800}})
        r = iu.tl.clonetrack_expansion(
            data,
            sample_order=["pre", "post"],
            baseline_sample="pre",
            use_qc=True,
            de_novo_count_thresh=0,
        )
        row = r.summary.set_index("clone_id").loc["new"]
        self.assertTrue(row.statistically_expanded)
        self.assertEqual(row.n_qc_samples, 1)
        self.assertFalse(row.expanded)

    def test_three_reads_inclusive_and_two_samples_required(self):
        data = abundance(
            {
                "pre": {"bg": 1000},
                "p1": {"a": 3, "b": 2, "bg": 995},
                "p2": {"a": 3, "b": 3, "bg": 994},
            }
        )
        rows = iu.tl.clonetrack_expansion(
            data, sample_order=["pre", "p1", "p2"], baseline_sample="pre", use_qc=True
        ).summary.set_index("clone_id")
        self.assertTrue(rows.loc["a", "passes_qc"])
        self.assertFalse(rows.loc["b", "passes_qc"])

    def test_best_timepoint_uses_adjusted_not_raw_p(self):
        data = abundance(
            {
                "pre": {"target": 1, "bg": 999},
                "p1": {"target": 15, "bg": 985},
                "p2": {"target": 17, "bg": 883, **{f"r{i}": 1 for i in range(100)}},
            }
        )
        r = iu.tl.clonetrack_expansion(
            data, sample_order=["pre", "p1", "p2"], baseline_sample="pre"
        )
        pair = r.comparisons.loc[r.comparisons.clone_id.eq("target")].set_index("comparison_sample")
        self.assertLess(pair.loc["p2", "p_value"], pair.loc["p1", "p_value"])
        self.assertGreater(pair.loc["p2", "adjusted_p_value"], pair.loc["p1", "adjusted_p_value"])
        self.assertEqual(r.summary.set_index("clone_id").loc["target", "best_sample"], "p1")

    def test_filtering_does_not_shrink_bonferroni_family(self):
        r = iu.tl.clonetrack_expansion(
            abundance(FIXTURE["samples"]),
            sample_order=list(FIXTURE["samples"]),
            baseline_sample="pre",
            last_sample="p2",
            use_qc=True,
            de_novo_count_thresh=0,
        )
        for _, pair in r.comparisons.groupby("comparison_sample"):
            np.testing.assert_allclose(
                pair.adjusted_p_value, np.minimum(1, pair.p_value * pair.n_tested_clones)
            )
        self.assertNotIn("pre_only", r.summary.clone_id.tolist())

    def test_int_not_round_and_exact_alpha_boundary(self):
        data = abundance({"pre": {"a": 1, "bg": 102}, "post": {"a": 10, "bg": 90}})
        r = iu.tl.clonetrack_pairwise(data, baseline_sample="pre", comparison_sample="post")
        self.assertEqual(r.effective_baseline_total.unique().tolist(), [51])
        self.assertAlmostEqual(r.set_index("clone_id").loc["a", "p_value"], 0.09952077543395507)
        data = abundance({"pre": {"bg": 1000}, "post": {"a": 100, "bg": 900}})
        with patch("immune.clonetrack.fisher_exact", return_value=SimpleNamespace(pvalue=0.0005)):
            row = (
                iu.tl.clonetrack_pairwise(data, baseline_sample="pre", comparison_sample="post")
                .set_index("clone_id")
                .loc["a"]
            )
        self.assertEqual(row.adjusted_p_value, 0.001)
        self.assertFalse(row.expanded)

    def test_pseudo_frequency_and_aggregate_use_full_denominators(self):
        data = abundance({"pre": {"bg": 100}, "post": {"a": 5, "bg": 95}})
        r = iu.tl.clonetrack_timecourse(
            data,
            sample_order=["pre", "post"],
            clones=["a", "bg"],
            trajectory_type="pseudo_frequency",
        )
        self.assertAlmostEqual(r.loc["a", "pre"], 1 / 300)
        self.assertEqual(r.loc["a", "post"], 0.05)
        agg = iu.tl.clonetrack_timecourse(
            data,
            sample_order=["pre", "post"],
            clones=["a", "missing"],
            aggregate=True,
            trajectory_type="pseudo_count",
        )
        self.assertEqual(agg.loc["aggregate", "pre"], 1 / 3)
        self.assertEqual(agg.loc["aggregate", "post"], 5)

    def test_2023_boost_is_known_clone_fisher_without_correction(self):
        data = abundance({"pre": {"known": 10, "bg": 990}, "post": {"known": 100, "bg": 900}})
        r = iu.tl.clonetrack_boost(
            data, baseline_sample="pre", comparison_sample="post", clones=["known", "absent"]
        )
        row = r.set_index("clone_id").loc["known"]
        self.assertEqual(row.baseline_total, 1000)
        self.assertEqual(row.effective_baseline_total, 1000)
        self.assertEqual(row.adjusted_p_value, row.p_value)
        self.assertTrue(row.expanded)
        self.assertFalse(r.set_index("clone_id").loc["absent", "expanded"])
        self.assertEqual(r.attrs["clonetrack"]["alpha"], 0.01)


class ValidationTests(unittest.TestCase):
    def test_context_survives_preprocessing_and_guards_against_pooling(self):
        c = chains().assign(patient="P1", compartment="blood")
        d = chains().assign(sample_id="post", patient="P2", compartment="blood")
        b = iu.pp.clonetrack_abundance(pd.concat([c, d], ignore_index=True))
        self.assertEqual(set(b.patient), {"P1", "P2"})
        with self.assertRaisesRegex(ValueError, "one patient"):
            iu.tl.clonetrack_pairwise(b, baseline_sample="pre", comparison_sample="post")

    def test_priming_rejects_omitted_input_history(self):
        c = chains()
        earlier = c.assign(sample_id="early")
        post = c.assign(sample_id="post")
        b = iu.pp.clonetrack_abundance(pd.concat([earlier, c, post], ignore_index=True))
        with self.assertRaisesRegex(ValueError, "every input sample"):
            iu.tl.clonetrack_priming(
                b, sample_order=["pre", "post"], baseline_sample="pre", last_sample="post"
            )

    def test_nt_vj_definition_preserves_genes_merges_alleles_and_counts(self):
        b = iu.pp.clonetrack_abundance(chains())
        self.assertEqual(len(b), 2)
        self.assertEqual(sorted(b["count"]), [30, 120])
        self.assertEqual(b["count"].sum(), 150)
        self.assertIs(iu.pp.clonetrack_abundance, iu.clonetrack_abundance)

    def test_strict_priming_profile(self):
        pre = chains().iloc[[0]].assign(read_count=1000)
        p1 = pre.assign(sample_id="p1", read_count=800)
        p2 = pre.assign(sample_id="p2", read_count=750)
        n1 = p1.assign(
            source_clonotype_id="new", junction="TGTGGTTTT", junction_aa="CGF", read_count=200
        )
        n2 = p2.assign(
            source_clonotype_id="new", junction="TGTGGTTTT", junction_aa="CGF", read_count=250
        )
        b = iu.pp.clonetrack_abundance(pd.concat([pre, p1, p2, n1, n2], ignore_index=True))
        r = iu.tl.clonetrack_priming(
            b, sample_order=["pre", "p1", "p2"], baseline_sample="pre", last_sample="p2"
        )
        self.assertEqual(len(r.candidates), 1)
        self.assertEqual(r.parameters["alpha"], 0.001)
        self.assertEqual(r.parameters["de_novo_count_thresh"], 0)
        self.assertEqual(r.parameters["method"], "original")

    def test_nt_only_table_rejected_by_priming(self):
        b = iu.pp.clone_abundance(chains(), count_col="read_count")
        with self.assertRaisesRegex(ValueError, "NT.*V/J"):
            iu.tl.clonetrack_priming(
                b, sample_order=["pre", "post"], baseline_sample="pre", last_sample="post"
            )

    def test_missing_genes_invalid_sequences_unknown_productivity_rejected(self):
        for column, value in [
            ("v_call", pd.NA),
            ("j_call", "unresolved"),
            ("junction", "NNNNNNNNN"),
            ("junction_aa", "CA*"),
            ("productive", pd.NA),
        ]:
            c = chains()
            c.loc[0, column] = value
            with self.subTest(column=column), self.assertRaises(ValueError):
                iu.pp.clonetrack_abundance(c)

    def test_duplicate_sources_rejected_nonproductive_excluded(self):
        c = chains()
        with self.assertRaisesRegex(ValueError, "Duplicated source"):
            iu.pp.clonetrack_abundance(pd.concat([c, c.iloc[[0]]], ignore_index=True))
        c.loc[1, "productive"] = False
        self.assertEqual(iu.pp.clonetrack_abundance(c)["count"].sum(), 120)

    def test_invalid_counts_units_duplicates_and_orders(self):
        data = abundance({"pre": {"a": 1, "bg": 999}, "post": {"a": 100, "bg": 900}})
        for bad in [np.nan, np.inf, -0.1, 0.5]:
            b = data.copy()
            b["count"] = b["count"].astype(float)
            b.loc[0, "count"] = bad
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                iu.tl.clonetrack_pairwise(b, baseline_sample="pre", comparison_sample="post")
        with self.assertRaisesRegex(ValueError, "one row"):
            iu.tl.clonetrack_pairwise(
                pd.concat([data, data.iloc[[0]]]), baseline_sample="pre", comparison_sample="post"
            )
        with self.assertRaisesRegex(ValueError, "UMI/cell"):
            iu.tl.clonetrack_pairwise(
                data.assign(count_unit="umi"), baseline_sample="pre", comparison_sample="post"
            )
        for order in [["pre", "pre", "post"], ["pre", "unknown"], ["post", "pre"]]:
            with self.subTest(order=order), self.assertRaises(ValueError):
                iu.tl.clonetrack_expansion(data, sample_order=order, baseline_sample="pre")
        c = chains()
        c["read_count"] = c["read_count"].astype(float)
        c.loc[0, "read_count"] = 1.5
        with self.assertRaisesRegex(ValueError, "integer"):
            iu.pp.clonetrack_abundance(c)

    def test_zero_depth_and_mixed_patient_rejected(self):
        b = abundance({"pre": {"bg": 100}, "post": {"bg": 100}})
        zero = b.copy()
        zero.loc[zero.sample_id.eq("pre"), "count"] = 0
        with self.assertRaisesRegex(ValueError, "Zero-depth"):
            iu.tl.clonetrack_pairwise(zero, baseline_sample="pre", comparison_sample="post")
        with self.assertRaisesRegex(ValueError, "one patient"):
            iu.tl.clonetrack_pairwise(
                b.assign(patient=["P1", "P2"]), baseline_sample="pre", comparison_sample="post"
            )


class AlternativeAndProvenanceTests(unittest.TestCase):
    def test_original_is_default_and_invalid_method_cannot_fall_back(self):
        b = abundance({"pre": {"bg": 100}, "post": {"a": 20, "bg": 80}})
        r = iu.tl.clonetrack_pairwise(b, baseline_sample="pre", comparison_sample="post")
        self.assertTrue(r.method.eq("original").all())
        with self.assertRaisesRegex(ValueError, "method"):
            iu.tl.clonetrack_pairwise(
                b, baseline_sample="pre", comparison_sample="post", method="bh"
            )

    def test_holm_known_vector_and_matches_statsmodels(self):
        p = np.array([0.02, 0.001, 0.005, 1, 0, 0.02])
        try:
            from statsmodels.stats.multitest import multipletests
        except ImportError:
            self.skipTest("statsmodels optional test oracle unavailable")
        np.testing.assert_allclose(_holm(p), multipletests(p, method="holm")[1])

    def test_holm_uses_joint_family_before_filtering_without_double_time_correction(self):
        r = iu.tl.clonetrack_expansion(
            abundance(FIXTURE["samples"]),
            sample_order=list(FIXTURE["samples"]),
            baseline_sample="pre",
            last_sample="p2",
            use_qc=True,
            de_novo_count_thresh=0,
            method="holm",
        )
        np.testing.assert_allclose(
            r.comparisons.adjusted_p_value, _holm(r.comparisons.p_value.to_numpy())
        )
        expected = r.comparisons.groupby("clone_id").adjusted_p_value.min()
        for row in r.summary.itertuples():
            self.assertEqual(row.adjusted_p_value, expected[row.clone_id])
        self.assertFalse(r.parameters["paper_compatible"])
        self.assertEqual(r.parameters["n_joint_tests"], len(r.comparisons))
        self.assertTrue(r.summary.method.eq("holm").all())

    def test_methods_keep_same_raw_tests_and_biological_rules(self):
        kwargs = {
            "sample_order": list(FIXTURE["samples"]),
            "baseline_sample": "pre",
            "last_sample": "p2",
            "use_qc": True,
            "de_novo_count_thresh": 0,
        }
        data = abundance(FIXTURE["samples"])
        a, b = (iu.tl.clonetrack_expansion(data, **kwargs, method=m) for m in ("original", "holm"))
        np.testing.assert_array_equal(a.comparisons.p_value, b.comparisons.p_value)
        for col in ("passes_qc", "passes_de_novo"):
            self.assertEqual(
                a.summary.set_index("clone_id")[col].to_dict(),
                b.summary.set_index("clone_id")[col].to_dict(),
            )

    def test_write_records_method_thresholds_history_and_rejects_overwrite(self):
        r = iu.tl.clonetrack_expansion(
            abundance(FIXTURE["samples"]),
            sample_order=list(FIXTURE["samples"]),
            baseline_sample="pre",
            last_sample="p2",
            use_qc=True,
            de_novo_count_thresh=0,
        )
        with tempfile.TemporaryDirectory() as folder:
            r.write(folder)
            p = json.loads((Path(folder) / "parameters.json").read_text())
            self.assertEqual(p["method"], "original")
            self.assertEqual(p["prior_samples"], ["early", "pre"])
            self.assertEqual(p["alpha"], 0.001)
            self.assertEqual(len(p["implementation_sha256"]), 64)
            self.assertEqual(len(pd.read_csv(Path(folder) / "candidates.csv")), len(r.candidates))
            with self.assertRaises(FileExistsError):
                r.write(folder)


class SequenceValidationTests(unittest.TestCase):
    def test_original_retains_noncanonical_ends_and_all_read_counts(self):
        c = chains()
        c.loc[0, ["junction", "junction_aa"]] = ["TGTGCTTAT", "CAY"]
        c.loc[1, ["junction", "junction_aa"]] = ["TCTGCTTTT", "SAF"]
        bulk = iu.pp.clonetrack_abundance(c)
        self.assertEqual(bulk["count"].sum(), 150)
        self.assertEqual(len(bulk), 3)
        self.assertTrue(bulk.sequence_validation.eq("original").all())
        p = bulk.attrs["clonetrack"]
        self.assertEqual(p["noncanonical_end_records"], 2)
        self.assertEqual(p["noncanonical_end_reads"], 130)

    def test_strict_is_explicit_and_reports_failing_records(self):
        c = chains()
        c.loc[0, ["junction", "junction_aa"]] = ["TGTGCTTAT", "CAY"]
        with self.assertRaisesRegex(
            ValueError, "1 productive TRB records fail sequence_validation='strict'"
        ):
            iu.pp.clonetrack_abundance(c, sequence_validation="strict")
        qc = iu.pp.clonetrack_sequence_qc(c)
        self.assertTrue(qc.original_valid.all())
        self.assertEqual(qc.strict_valid.tolist(), [False, True, True])
        self.assertEqual(qc.loc[0, "source_clonotype_id"], "0")
        self.assertEqual(qc["read_count"].sum(), 150)

    def test_canonical_sequences_still_pass_both_modes(self):
        for mode in ("original", "strict"):
            result = iu.pp.clonetrack_abundance(chains(), sequence_validation=mode)
            self.assertEqual(result["count"].sum(), 150)
            self.assertEqual(result.attrs["clonetrack"]["sequence_validation"], mode)

    def test_basic_invalidity_is_not_bypassed_by_original_mode(self):
        for nt, aa in [
            ("TGTNCTTTT", "CAF"),
            ("TGTGCTTT", "CAF"),
            ("TGTGCTTTT", "CA*"),
            ("TGTGCTTTT", "CAFF"),
        ]:
            c = chains()
            c.loc[0, ["junction", "junction_aa"]] = [nt, aa]
            qc = iu.pp.clonetrack_sequence_qc(c)
            self.assertFalse(qc.loc[0, "original_valid"])
            with self.assertRaisesRegex(ValueError, "clonetrack_sequence_qc"):
                iu.pp.clonetrack_abundance(c)

    def test_invalid_mode_and_namespace(self):
        with self.assertRaisesRegex(ValueError, "sequence_validation"):
            iu.pp.clonetrack_abundance(chains(), sequence_validation="none")
        self.assertIs(iu.pp.clonetrack_sequence_qc, iu.clonetrack_sequence_qc)


if __name__ == "__main__":
    unittest.main()
