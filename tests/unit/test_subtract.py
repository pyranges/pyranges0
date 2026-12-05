import pyranges as pr


def test_subtract_strandedness():
    left = pr.from_string("Chromosome Start End Strand\nchr1 0 10 +")
    right = pr.from_string("Chromosome Start End Strand\nchr1 0 2 +\nchr1 8 10 -")

    def bounds(result):
        return list(zip(result.Start, result.End))

    assert bounds(left.subtract(right)) == [(2, 10)]
    assert bounds(left.subtract(right, strandedness="same")) == [(2, 10)]
    assert bounds(left.subtract(right, strandedness="opposite")) == [(0, 8)]
    assert bounds(left.subtract(right, strandedness=False)) == [(2, 8)]
    assert bounds(left.subtract(right.unstrand())) == [(2, 8)]
    assert bounds(left.unstrand().subtract(right)) == [(2, 8)]
