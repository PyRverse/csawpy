"""Native window-based differential binding with explicit statistical scope."""

from ._bam import BamError
from ._counting import (
    PairSizes,
    ReadCounts,
    get_pe_sizes,
    region_counts,
    window_counts,
)
from ._intervals import WindowClusters, count_windows, sliding_windows
from ._normalize import filter_windows_global, norm_offsets
from ._plots import plot_ma, plot_region
from ._reads import ReadParam
from ._regions import (
    BindingResult,
    analyze,
    best_tests,
    combine_tests,
    merge_results,
    merge_windows,
)
from ._statistics import (
    estimate_dispersion,
    estimate_dispersion_trend,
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
    "best_tests",
    "combine_tests",
    "count_windows",
    "estimate_dispersion",
    "estimate_dispersion_trend",
    "filter_windows",
    "filter_windows_global",
    "get_pe_sizes",
    "merge_results",
    "merge_windows",
    "norm_offsets",
    "plot_ma",
    "plot_region",
    "region_counts",
    "sliding_windows",
    "test_windows",
    "tmm_factors",
    "window_counts",
]
