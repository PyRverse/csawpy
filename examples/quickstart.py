"""Small executable example; replace synthetic counts with experimental data."""

import numpy as np
import pandas as pd

import csawpy as cs

counts = np.array(
    [
        [50, 60, 55, 120, 130, 125],
        [40, 45, 42, 90, 95, 92],
        [100, 90, 95, 95, 100, 92],
        [70, 75, 72, 68, 72, 74],
        [30, 35, 33, 32, 34, 31],
        [80, 85, 82, 78, 83, 81],
    ]
)
windows = pd.DataFrame(
    {
        "chrom": ["chr1"] * 6,
        "start": [0, 50, 500, 550, 1000, 1050],
        "end": [150, 200, 650, 700, 1150, 1200],
    }
)
design = np.column_stack([np.ones(6), [0, 0, 0, 1, 1, 1]])
result = cs.analyze(
    counts, windows, design, [0, 1], library_sizes=[1_000_000] * 6, dispersion=0.1
)
print(result.regions.to_string(index=False))
