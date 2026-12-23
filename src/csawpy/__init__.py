"""Native window-based differential binding with explicit statistical scope."""

from ._intervals import WindowClusters, count_windows, sliding_windows
from ._normalize import filter_windows_global, norm_offsets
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
    "BindingResult",
    "WindowClusters",
    "analyze",
    "best_tests",
    "combine_tests",
    "count_windows",
    "estimate_dispersion",
    "estimate_dispersion_trend",
    "filter_windows",
    "filter_windows_global",
    "merge_results",
    "merge_windows",
    "norm_offsets",
    "sliding_windows",
    "test_windows",
    "tmm_factors",
]
