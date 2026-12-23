"""Native window-based differential binding with explicit statistical scope."""

from ._bam import BamError
from ._counting import (
    PairSizes,
    ReadCounts,
    get_pe_sizes,
    region_counts,
    window_counts,
)
from ._intervals import WindowClusters, count_windows, merge_windows, sliding_windows
from ._reads import ReadParam
from ._statistics import (
    BindingResult,
    analyze,
    combine_tests,
    estimate_dispersion,
    filter_windows,
    test_windows,
    tmm_factors,
)

__version__ = "0.1.0rc2"
__all__ = [
    "BamError",
    "BindingResult",
    "PairSizes",
    "ReadCounts",
    "ReadParam",
    "WindowClusters",
    "analyze",
    "combine_tests",
    "count_windows",
    "estimate_dispersion",
    "filter_windows",
    "get_pe_sizes",
    "merge_windows",
    "region_counts",
    "sliding_windows",
    "test_windows",
    "tmm_factors",
    "window_counts",
]
