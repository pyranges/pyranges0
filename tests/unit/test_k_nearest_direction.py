import pytest

import pyranges as pr


def intervals(starts, ends, strand=None):
    columns = dict(Chromosome=["chr1"] * len(starts), Start=starts, End=ends)
    if strand:
        columns["Strand"] = [strand] * len(starts)
    return pr.from_dict(columns)


def rows(result):
    return sorted(zip(result.Start_b.tolist(), result.Distance.tolist()))


@pytest.mark.parametrize("how,expected", [("upstream", [(90, -31)]), ("downstream", [(10, 31)])])
def test_minus_strand_query_with_unstranded_other(how, expected):
    query = intervals([50], [60], "-")
    other = intervals([10, 90], [20, 95])

    assert rows(query.k_nearest(other, how=how)) == expected


@pytest.mark.parametrize("strand,sign", [("+", 1), ("-", -1), (None, 1)])
def test_sign_of_adjacent_intervals(strand, sign):
    query = intervals([20], [30], strand)
    other = intervals([10, 30], [20, 40])

    result = query.k_nearest(other, k=2)

    assert rows(result) == [(10, -sign), (30, sign)]
