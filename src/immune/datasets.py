"""Deterministic RNA/VDJ/bulk fixtures with paired donors and ambiguous TRBs."""

from __future__ import annotations

import numpy as np
import pandas as pd

from ._optional import require_dependency
from .schema import canonicalize
from .singlecell import merge_with_transcriptome


def toy_multimodal(*, seed=0, cells_per_sample=24):
    """Return four paired RNA/VDJ samples; RNA also includes VDJ-negative cells."""
    ad = require_dependency("anndata", extra="singlecell", feature="Example RNA data")
    ir = require_dependency("scirpy", extra="singlecell", feature="Example VDJ data")
    from scipy.sparse import csr_matrix

    if cells_per_sample < 8:
        raise ValueError("Use at least eight cells per sample")
    rng = np.random.default_rng(seed)
    rna_obs, airr_cells = [], []
    for sample in range(4):
        for i in range(cells_per_sample):
            cell_id = f"lib{sample}:cell{i}"
            metadata = {
                "sample_id": f"s{sample}",
                "donor_id": f"d{sample // 2}",
                "library_id": f"lib{sample}",
                "barcode": f"cell{i}",
                "timepoint": sample % 2,
                "condition": "pre" if sample % 2 == 0 else "post",
                "cell_type": "T",
                "cell_state": "naive" if (i + sample) % 3 == 0 else "effector",
            }
            rna_obs.append({"cell_id": cell_id, **metadata})
            if i == cells_per_sample - 1:
                continue
            cell = ir.io.AirrCell(cell_id)
            for key in ("sample_id", "donor_id", "library_id", "barcode", "timepoint", "condition"):
                cell[key] = metadata[key]
            clone = i % 3 if sample % 2 == 0 else (0 if i < cells_per_sample // 2 else i % 3)
            sequences = [
                ("TRA", "TGTGCTTTT" if clone == 0 else "TGTGGTTTT", "CAF" if clone == 0 else "CGF"),
                ("TRB", "TGTGCTTTT" if clone < 2 else "TGTACTTTT", "CAF" if clone < 2 else "CTF"),
            ]
            for locus, nt, aa in sequences:
                chain = ir.io.AirrCell.empty_chain_dict()
                chain.update(
                    {
                        "sequence_id": f"{cell_id}_{locus}",
                        "locus": locus,
                        "productive": True,
                        "junction": nt,
                        "junction_aa": aa,
                        "v_call": "TRAV1-1" if locus == "TRA" else "TRBV1",
                        "j_call": "TRAJ1" if locus == "TRA" else "TRBJ1-1",
                        "consensus_count": 20,
                        "duplicate_count": 3,
                    }
                )
                cell.add_chain(chain)
            airr_cells.append(cell)
    obs = pd.DataFrame(rna_obs).set_index("cell_id")
    matrix = rng.poisson(3, size=(len(obs), 40))
    matrix[obs["cell_state"].eq("effector").to_numpy(), 1:5] += 5
    rna = ad.AnnData(
        csr_matrix(matrix),
        obs=obs,
        var=pd.DataFrame(index=["MT-CO1", *[f"G{i}" for i in range(1, 40)]]),
    )
    rna.layers["counts"] = rna.X.copy()
    airr = ir.io.from_airr_cells(airr_cells)
    return merge_with_transcriptome(rna, airr)


def toy_bulk():
    rows = []
    for sample in range(4):
        for junction, aa, count in (
            ("TGTGCTTTT", "CAF", 80 if sample % 2 else 20),
            ("TGTACTTTT", "CTF", 20 if sample % 2 else 80),
        ):
            rows.append(
                {
                    "sample_id": f"s{sample}",
                    "donor_id": f"d{sample // 2}",
                    "locus": "TRB",
                    "junction": junction,
                    "junction_aa": aa,
                    "productive": True,
                    "v_call": "TRBV1",
                    "j_call": "TRBJ1-1",
                    "read_count": count,
                    "source": "example_bulk",
                }
            )
    return canonicalize(pd.DataFrame(rows))


_CODON_TABLE = {
    "A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT", "G": "GGT", "H": "CAT",
    "I": "ATT", "K": "AAA", "L": "CTG", "M": "ATG", "N": "AAT", "P": "CCT", "Q": "CAA",
    "R": "CGT", "S": "TCT", "T": "ACT", "V": "GTT", "W": "TGG", "Y": "TAT",
}


def _junction_nt(peptide: str) -> str:
    return "".join(_CODON_TABLE.get(letter, "GCT") for letter in peptide)


def toy_bulk_cohort(*, seed: int = 0, clones_per_sample: int = 10):
    """Return a multi-donor, paired healthy/tumour bulk TCR cohort (bulk abundance table).

    Four donors are profiled under two conditions (``healthy``/``tumour``),
    sharing a set of public clonotypes and donor-private clones with a spread
    of CDR3 lengths, V/J pairings and clone frequencies for testing cohort
    statistics (ordination, PERMANOVA, diversity tests, VJ usage, k-mers).
    """

    rng = np.random.default_rng(seed)
    v_genes = ["TRBV5-1", "TRBV6-5", "TRBV7-9", "TRBV12-4", "TRBV19", "TRBV20-1"]
    j_genes = ["TRBJ2-7", "TRBJ1-2", "TRBJ2-1", "TRBJ1-1"]
    public = [
        "CASSLGQAYEQYF",
        "CASSIRSSYEQYF",
        "CASSLAPGATNEKLFF",
        "CATSRDAGGGYEQYF",
    ]
    private_pool = [
        "CASSFQGTGELFF",
        "CASSDSGGYEQYF",
        "CASSPGTGGTNEKLFF",
        "CASSLGGYNEQFF",
        "CASSQDRGGEQYF",
        "CASSEGGYTNEKLFF",
        "CASSLGDTQYF",
        "CASSSPGTSGELFF",
    ]
    rows = []
    for donor in range(4):
        for condition in ("healthy", "tumour"):
            sample_id = f"{condition}_d{donor}"
            chosen = list(public)
            # Conditions sample overlapping but non-identical donor-private clones,
            # so presence/absence overlap differs between and within groups.
            offset = 0 if condition == "healthy" else 2
            available = max(clones_per_sample - len(public), 0)
            pool = [(offset + index) % len(private_pool) for index in range(len(private_pool) - 1)]
            chosen_size = min(available, len(pool))
            private_indices = sorted(rng.choice(pool, size=chosen_size, replace=False).tolist())
            chosen += [f"D{donor}_{index}" for index in private_indices]
            for clone_index, clone_id in enumerate(chosen):
                if clone_id.startswith("D"):
                    peptide = private_pool[int(clone_id.rsplit("_", 1)[-1]) % len(private_pool)]
                else:
                    peptide = clone_id
                is_public = clone_id in public
                if is_public:
                    base = 40.0 if condition == "tumour" else 15.0
                else:
                    base = 30.0 if condition == "tumour" else 20.0
                count = int(rng.poisson(base)) + 1
                rows.append(
                    {
                        "sample_id": sample_id,
                        "donor_id": f"d{donor}",
                        "condition": condition,
                        "batch": f"b{donor % 2}",
                        "timepoint": 0 if condition == "healthy" else 1,
                        "clone_id": clone_id,
                        "locus": "TRB",
                        "productive": True,
                        "junction_aa": peptide,
                        "junction": _junction_nt(peptide),
                        "v_call": v_genes[clone_index % len(v_genes)],
                        "j_call": j_genes[(donor + clone_index) % len(j_genes)],
                        "read_count": count,
                    }
                )
    table = pd.DataFrame(rows)
    table["count"] = table["read_count"].astype(float)
    table["count_unit"] = "read"
    table["frequency"] = table["count"] / table.groupby("sample_id")["count"].transform("sum")
    return canonicalize(table)


def toy_bulk_bcr(*, seed: int = 0):
    """Return a bulk BCR cohort with isotype labels, SHM alignments and class switching.

    Four samples share expanded clones whose chains carry constant-region calls
    (``IGHM``/``IGHD``/``IGHG1``/``IGHA1``), paired sequence/germline alignments
    for SHM quantification, and per-sample read counts suitable for isotype
    usage, class-switch edges and SHM violin plots.
    """

    rng = np.random.default_rng(seed)
    germline = ("GCTAGCAGCTAC" + "GAATTCAGCTGG" + "CAGTACGGATCA" + "AGCTACGATCTG") * 3
    bases = np.array(list("ACGT"))
    mutation_rates = {"IGHM": 2, "IGHD": 3, "IGHG1": 18, "IGHA1": 24}
    clone_ids = ["BCR0", "BCR1", "BCR2", "BCR3", "BCR4"]
    clone_peptides = [
        "CARDRGGYCSGGSCYSF",
        "CARDYGDYVWGSYRDF",
        "CARYSSGWYQHFDY",
        "CARDRSGYQGWGWFDP",
        "CARGGYYDFWSGYTQ",
    ]
    rows = []
    for sample in range(4):
        sample_id = f"s{sample}"
        for clone_position, clone_id in enumerate(clone_ids):
            shared = clone_position < 3
            if sample >= 2 and not shared:
                continue
            clone_key = clone_id if shared else f"{clone_id}_{sample}"
            chosen_isotypes = {
                0: ["IGHM", "IGHG1"],
                1: ["IGHM", "IGHA1"],
                2: ["IGHM"],
                3: ["IGHG1", "IGHA1"],
                4: ["IGHM", "IGHG1", "IGHA1"],
            }[clone_position]
            for isotype_position, isotype in enumerate(chosen_isotypes):
                n_mutations = max(1, int(rng.poisson(mutation_rates[isotype] / 3)))
                sequence = list(germline)
                positions = rng.choice(len(germline), size=min(n_mutations, len(germline)), replace=False)
                for position in positions:
                    options = bases[bases != sequence[position]]
                    sequence[position] = str(rng.choice(options))
                count = int(rng.poisson(30 if isotype_position == 0 else 12)) + 1
                rows.append(
                    {
                        "sample_id": sample_id,
                        "donor_id": f"d{sample // 2}",
                        "clone_id": clone_key,
                        "sequence_id": f"{sample_id}_{clone_key}_{isotype}",
                        "cell_id": f"{sample_id}_{clone_key}_{isotype}",
                        "locus": "IGH",
                        "productive": True,
                        "junction_aa": clone_peptides[clone_position],
                        "junction": _junction_nt(clone_peptides[clone_position]),
                        "v_call": f"IGHV{clone_position + 1}-2",
                        "d_call": "IGHD3-10",
                        "j_call": f"IGHJ{clone_position + 1}",
                        "c_call": isotype,
                        "read_count": count,
                        "sequence_alignment": "".join(sequence),
                        "germline_alignment_d_mask": germline,
                    }
                )
    table = pd.DataFrame(rows)
    table["count"] = table["read_count"].astype(float)
    table["count_unit"] = "read"
    table["frequency"] = table["count"] / table.groupby("sample_id")["count"].transform("sum")
    return canonicalize(table)
