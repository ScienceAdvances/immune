"""Test-only loading of external, unmodified author source; no source vendored."""

import importlib
import sys
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace

import scipy.stats


@contextmanager
def reference_classes(directory):
    names = [
        "tcr_utils",
        "tcr_errors",
        "tcr_seq_and_clone_definitions",
        "TcellRepertoire",
        "CloneTrack",
    ]
    saved = {name: sys.modules.pop(name, None) for name in names}
    path = list(sys.path)
    had_binom = hasattr(scipy.stats, "binom_test")
    # The old binomial name is imported but is not used by these Fisher tests.
    if not had_binom:
        scipy.stats.binom_test = lambda x, n=None, p=0.5, alternative="two-sided": (
            scipy.stats.binomtest(x, n=n, p=p, alternative=alternative).pvalue
        )
    sys.path.insert(0, str(Path(directory)))
    try:
        utils = importlib.import_module("tcr_utils")
        track = importlib.import_module("CloneTrack")
        yield SimpleNamespace(
            Counts=utils.ClonesAndCounts, Tests=utils.TCRClonePvalue, Track=track.CloneTrack
        )
    finally:
        sys.path[:] = path
        for name in names:
            sys.modules.pop(name, None)
            if saved[name] is not None:
                sys.modules[name] = saved[name]
        if not had_binom:
            del scipy.stats.binom_test


def author_trajectory(reference, samples, order):
    class Sample:
        def __init__(self, counts):
            # The author's Adaptive file reader parses counts as float. This
            # also prevents NumPy truncating the plotting-only 1/3 substitute.
            self.counts = reference.Counts({k: float(v) for k, v in counts.items()})
            self.norm = self.counts.norm

        def get_clones_and_counts(self, **kwargs):
            return self.counts

        def __getitem__(self, clone):
            return self.counts[clone]

    track = reference.Track()
    track.samples = {name: Sample(counts) for name, counts in samples.items()}
    track.sample_order = list(order)
    return track
