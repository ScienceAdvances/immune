"""Explicitly regenerate numerical goldens from a reviewed external author snapshot.

python tests/generate_clonetrack_fixture.py /path/to/CloneTrack/clonetrack
Not run by the tests themselves. No upstream source is copied into the package.
"""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from _clonetrack_reference import author_trajectory, reference_classes


def generate(directory):
    directory = Path(directory)
    rng = np.random.default_rng(1701)
    samples = {
        "early": {"old": 5, "background": 995},
        "pre": {"background": 1001, "pre_only": 10},
        "p1": {"new": 100, "single": 50, "old": 80, "background": 770},
        "p2": {
            "new": 150,
            "old": 100,
            "background": 750,
            "tiny": 1,
            **{f"rare{i}": 1 for i in range(8)},
        },
        "later": {"single": 30, "background": 970},
    }
    cases = []
    for _ in range(24):
        n_total, m_total = (int(x) for x in rng.integers(70, 500, size=2))
        n, m = int(rng.integers(0, n_total // 5 + 1)), int(rng.integers(1, m_total // 2 + 1))
        cases.append(
            {
                "pre": {"target": n, "background": n_total - n},
                "post": {"target": m, "background": m_total - m},
            }
        )
    cases.extend(
        [
            {"pre": {"target": 1, "background": 102}, "post": {"target": 10, "background": 90}},
            {"pre": {"target": 0, "background": 103}, "post": {"target": 20, "background": 80}},
            {"pre": {"target": 1, "background": 102}, "post": {"target": 201, "background": 10099}},
        ]
    )
    with reference_classes(directory) as reference:
        for case in cases:
            pre = reference.Counts({k: v for k, v in case["pre"].items() if v > 0})
            post = reference.Counts(case["post"])
            kernel = reference.Tests()
            raw = kernel.compute_fisher_pvalues(
                post, pre, foldchange_thresh=2, multiple_hypothesis_correction=None
            )
            adj = kernel.compute_fisher_pvalues(post, pre, foldchange_thresh=2)
            case["raw_p"] = {k: float(raw[k]) for k in sorted(set(pre.keys()) | set(post.keys()))}
            case["adjusted_p"] = {k: float(adj[k]) for k in case["raw_p"]}
        profiles = []
        for use_qc, count, frequency, scope in [
            (False, None, None, None),
            (True, 0, None, None),
            (True, 0, None, ["early", "pre", "p1", "p2"]),
            (True, None, 0.001, None),
        ]:
            track = author_trajectory(reference, samples, list(samples))
            kwargs = {"use_qc": use_qc}
            if count is not None:
                kwargs["de_novo_count_thresh"] = count
            if frequency is not None:
                kwargs["de_novo_freq_thresh"] = frequency
            if scope is not None:
                kwargs["sample_order"] = scope
            track.add_expansion_p_value("gold", "pre", last_sample="p2", **kwargs)
            p = track.pvalues["gold"].clones_and_data
            profiles.append(
                {
                    "use_qc": use_qc,
                    "count_threshold": count,
                    "frequency_threshold": frequency,
                    "qc_samples": scope,
                    "eligible_p": {k: float(v) for k, v in sorted(p.items())},
                    "candidates": sorted(k for k, v in p.items() if v < 0.001),
                }
            )
        track = author_trajectory(reference, samples, list(samples))
        trajectories = {
            kind: track.get_timecourse(["new", "old", "missing"], trajectory_type=kind).tolist()
            for kind in (
                "count",
                "pseudo_count",
                "frequency",
                "pseudo_frequency",
                "frequency_for_plot",
            )
        }
    names = [
        "CloneTrack.py",
        "tcr_utils.py",
        "TcellRepertoire.py",
        "tcr_seq_and_clone_definitions.py",
        "tcr_errors.py",
    ]
    return {
        "reference": "https://github.com/zsethna/CloneTrack/tree/main/clonetrack",
        "snapshot_date": "2026-10-27",
        "author_source_modified": "2023-07-05",
        "source_sha256": {
            n: hashlib.sha256((directory / n).read_bytes()).hexdigest() for n in names
        },
        "pair_cases": cases,
        "samples": samples,
        "profiles": profiles,
        "trajectory_clones": ["new", "old", "missing"],
        "trajectories": trajectories,
    }


if __name__ == "__main__":
    output = Path(__file__).parent / "fixtures/clonetrack_author_golden.json"
    output.parent.mkdir(exist_ok=True)
    output.write_text(json.dumps(generate(sys.argv[1]), indent=2) + "\n")
    print(output)
