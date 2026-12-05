import numpy as np
import pytest

import pyranges as pr


@pytest.mark.parametrize("strand", [None, "+"])
def test_coverage_of_zero_length_interval(strand):
    query = pr.PyRanges(
        chromosomes="chr1", starts=[1, 5, 20, 35], ends=[1, 15, 30, 40], strands=strand
    )
    target = pr.PyRanges(
        chromosomes="chr1", starts=[1, 5, 35], ends=[2, 10, 40], strands=strand
    )

    with np.errstate(divide="raise", invalid="raise"):
        result = query.coverage(target)
        empty = query.coverage(pr.PyRanges())

    np.testing.assert_array_equal(result.FractionOverlaps, [0.0, 0.5, 0.0, 1.0])
    np.testing.assert_array_equal(empty.FractionOverlaps, [0.0, 0.0, 0.0, 0.0])
