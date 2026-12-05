import numpy as np

import pyranges as pr


def test_coverage_of_zero_length_interval():
    query = pr.PyRanges(chromosomes="chr1", starts=[1, 5, 20], ends=[1, 15, 30])
    target = pr.PyRanges(chromosomes="chr1", starts=[1, 5], ends=[2, 10])

    with np.errstate(divide="raise", invalid="raise"):
        result = query.coverage(target)

    np.testing.assert_array_equal(result.FractionOverlaps, [0.0, 0.5, 0.0])
