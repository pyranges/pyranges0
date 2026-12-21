import pytest

import pyranges as pr


def intervals(starts, strands=None):
    columns = dict(Chromosome=["chr1"] * len(starts), Start=starts, End=[s + 1 for s in starts])
    if strands:
        columns["Strand"] = strands
    return pr.from_dict(columns)


def rows(result):
    return sorted(zip(result.Start.tolist(), result.Start_b.tolist(), result.Distance.tolist()))


@pytest.mark.parametrize("ties", [None, "first", "last", "different"])
@pytest.mark.parametrize("strandedness", [None, False])
def test_issue_189_returns_one_row(ties, strandedness):
    query = pr.from_dict(dict(Chromosome=["chr1"], Start=[7], End=[9]))
    other = pr.from_dict(dict(Chromosome=["chr1"] * 2, Start=[3, 4], End=[6, 9], Strand=["+", "-"]))

    result = query.k_nearest(other, k=1, ties=ties, strandedness=strandedness, apply_strand_suffix=False)

    assert rows(result) == [(7, 4, 0)]


@pytest.mark.parametrize("ties", [None, "first", "last", "different"])
def test_unstranded_self_ignores_strand_of_other(ties):
    query = intervals([10, 100])
    other = intervals([20, 30, 40, 50], ["+", "+", "-", "-"])
    expected = [(10, 20, 10), (10, 30, 20), (100, 40, -60), (100, 50, -50)]

    result = query.k_nearest(other, k=2, ties=ties, apply_strand_suffix=False)

    assert rows(result) == expected
    assert rows(query.k_nearest(other.unstrand(), k=2, ties=ties)) == expected


@pytest.mark.parametrize("apply_strand_suffix", [True, False])
def test_strand_column_name(apply_strand_suffix):
    other = intervals([20, 40], ["+", "-"])

    result = intervals([10]).k_nearest(other, k=2, apply_strand_suffix=apply_strand_suffix)

    name = "Strand_b" if apply_strand_suffix else "Strand"
    assert list(result.columns) == ["Chromosome", "Start", "End", "Start_b", "End_b", name, "Distance"]
    assert result.df[name].tolist() == ["+", "-"]


@pytest.mark.parametrize("apply_strand_suffix", [None, False, True])
def test_dot_strand_self_with_stranded_other(apply_strand_suffix):
    query = intervals([100], ["."])
    other = intervals([50, 160], ["+", "-"])

    result = query.k_nearest(other, k=2, apply_strand_suffix=apply_strand_suffix)

    assert rows(result) == [(100, 50, -50), (100, 160, 60)]
    assert result.df.Strand.tolist() == [".", "."]
    assert sorted(result.df.Strand_b.tolist()) == ["+", "-"]


@pytest.mark.parametrize("apply_strand_suffix", [None, False, True])
def test_dot_strand_columns_with_overlap(apply_strand_suffix):
    query = intervals([10], ["."])
    other = intervals([10, 50], ["+", "-"])

    result = query.k_nearest(other, k=2, apply_strand_suffix=apply_strand_suffix)

    assert list(result.columns) == ["Chromosome", "Start", "End", "Strand", "Start_b", "End_b", "Strand_b", "Distance"]
    assert result.df.Strand_b.tolist() == ["+", "-"]


@pytest.mark.parametrize("strand", [None, "."])
def test_empty_other(strand):
    query = intervals([10], [strand] if strand else None)
    other = intervals([20], ["+"])

    assert len(query.k_nearest(other[other.Start > 1000])) == 0


@pytest.mark.parametrize("strand,strandedness", [(None, None), ("+", None), ("+", "same"), ("+", "opposite")])
def test_empty_self(strand, strandedness):
    query = intervals([10], [strand] if strand else None)
    other = intervals([20], ["+"])

    assert len(query[query.Start > 1000].k_nearest(other, strandedness=strandedness)) == 0


@pytest.mark.parametrize("apply_strand_suffix", [None, False, True])
@pytest.mark.parametrize("owner", ["self", "other"])
def test_existing_strand_suffix_column_is_kept(owner, apply_strand_suffix):
    query = intervals([10])
    other = intervals([20], ["+"])
    if owner == "self":
        query.Strand_b = ["mine"]
    else:
        other.Strand_b = ["mine"]

    result = query.k_nearest(other, apply_strand_suffix=apply_strand_suffix)

    columns = list(result.columns)
    assert len(columns) == len(set(columns))
    values = [result.df[c].iloc[0] for c in columns if c.startswith("Strand")]
    assert sorted(values) == ["+", "mine"]
