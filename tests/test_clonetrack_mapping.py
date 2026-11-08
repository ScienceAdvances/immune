import unittest

import pandas as pd

import immune as iu


def chains():
    return iu.pp.canonicalize(
        pd.DataFrame(
            [
                {
                    "sample_id": "pre",
                    "cell_id": "pre:c1",
                    "donor_id": "P1",
                    "source": "10x",
                    "source_clonotype_id": str(i),
                    "locus": "TRB",
                    "productive": True,
                    "junction": nt,
                    "junction_aa": "CAF",
                    "v_call": "TRBV1*01",
                    "j_call": "TRBJ1-1*01",
                    "read_count": 10,
                }
                for i, nt in enumerate(["TGTGCTTTT", "TGTGGTTTT"])
            ]
        )
    )


class CloneTrackMappingTests(unittest.TestCase):
    def candidates(self):
        return pd.DataFrame(
            {
                "clone_id": ["a", "b"],
                "junction": ["TGTGCTTTT", "TGTGGTTTT"],
                "donor_id": ["P1", "P1"],
                "v_call": ["TRBV2", "TRBV1"],
                "j_call": ["TRBJ1-1", "TRBJ1-1"],
            }
        )

    def test_exact_nt_keeps_all_beta_chains_and_ambiguity(self):
        c = chains()
        c = pd.concat([c, c.iloc[:1]], ignore_index=True)
        result = iu.tl.clonetrack_map_cells(c, self.candidates())
        self.assertEqual(len(result), 2)
        self.assertTrue(result.ambiguous.all())
        self.assertTrue(result.n_candidates_per_cell.eq(2).all())

    def test_vj_is_explicit_alternative(self):
        r = iu.tl.clonetrack_map_cells(chains(), self.candidates(), match="nt_vj")
        self.assertEqual(r.clone_id.tolist(), ["b"])
        self.assertFalse(r.attrs["clonetrack"]["paper_compatible"])

    def test_empty_candidates_keep_schema(self):
        r = iu.tl.clonetrack_map_cells(chains(), self.candidates().iloc[:0])
        self.assertTrue(r.empty)
        self.assertIn("ambiguous", r)

    def test_cross_donor_rejected(self):
        c = self.candidates()
        c["donor_id"] = "P8"
        with self.assertRaises(ValueError):
            iu.tl.clonetrack_map_cells(chains(), c)

    def test_nonproductive_chains_not_matched(self):
        c = chains()
        c["productive"] = False
        self.assertTrue(iu.tl.clonetrack_map_cells(c, self.candidates()).empty)
