import numpy as np
import pandas as pd
import pytest

import pyranges as pr


def _expected_counts(left, right, strandedness):
    counts = []
    for row in left.itertuples(index=False):
        count = 0
        for other in right.itertuples(index=False):
            if row.Chromosome != other.Chromosome:
                continue
            if strandedness == "same" and hasattr(row, "Strand") and hasattr(other, "Strand"):
                if row.Strand != other.Strand:
                    continue
            elif strandedness == "opposite" and row.Strand == other.Strand:
                continue
            count += other.Start < row.End and other.End > row.Start
        counts.append(count)
    return counts


@pytest.mark.parametrize("strandedness", [None, False, "same", "opposite"])
@pytest.mark.parametrize("keep_nonoverlapping", [False, True])
def test_count_overlaps_endpoint_oracle(strandedness, keep_nonoverlapping):
    """Counts preserve interval multiplicity, partitioning and input row order."""
    rng = np.random.default_rng(361)
    left = pd.DataFrame(
        {
            "Chromosome": rng.choice(["A", "B", "missing"], 30),
            "Start": rng.integers(0, 20, 30),
            "Strand": rng.choice(["+", "-"], 30),
            "Row": np.arange(30),
        }
    )
    left["End"] = left.Start + rng.integers(0, 6, 30)
    right = pd.DataFrame(
        {
            "Chromosome": rng.choice(["A", "B"], 25),
            "Start": rng.integers(0, 20, 25),
            "Strand": rng.choice(["+", "-"], 25),
        }
    )
    right["End"] = right.Start + rng.integers(0, 6, 25)
    right = pd.concat([right, right.iloc[[1, 1, 3]]], ignore_index=True)
    expected = pd.Series(_expected_counts(left, right, strandedness), index=left.Row)
    query, target = pr.PyRanges(left), pr.PyRanges(right)
    before = query.df.copy(deep=True)
    target_before = target.df.copy(deep=True)
    result = query.count_overlaps(
        target, strandedness=strandedness, keep_nonoverlapping=keep_nonoverlapping, overlap_col="Count"
    ).df
    actual = result.set_index("Row").Count
    if not keep_nonoverlapping:
        expected = expected[expected != 0]
    pd.testing.assert_series_equal(actual.sort_index(), expected.sort_index(), check_names=False)
    assert result.Row.tolist() == [row for row in before.Row if row in expected.index]
    pd.testing.assert_frame_equal(query.df, before)
    pd.testing.assert_frame_equal(target.df, target_before)


def test_count_overlaps_zero_length_boundaries():
    query = pr.from_dict({"Chromosome": ["A"] * 5, "Start": [0, 5, 10, 0, 5], "End": [0, 5, 10, 5, 10]})
    target = pr.from_dict({"Chromosome": ["A"] * 7, "Start": [0, 5, 10, 0, 5, 0, 4], "End": [0, 5, 10, 5, 10, 10, 6]})
    assert query.count_overlaps(target).NumberOverlaps.tolist() == [0, 2, 0, 3, 3]


def test_count_overlaps_dense_without_pair_materialization(monkeypatch):
    """A small count result must not allocate its 2.5 billion matching pairs."""
    import pyranges.methods.coverage as coverage

    def reject_pair_materialization(*args, **kwargs):
        pytest.fail("count_overlaps must not enumerate the overlapping pairs")

    monkeypatch.setattr(coverage, "NCLS", reject_pair_materialization)
    size = 50_000
    query = pr.from_dict(
        {"Chromosome": ["A"] * size, "Start": np.zeros(size, dtype=np.int64), "End": np.ones(size, dtype=np.int64)}
    )
    result = query.count_overlaps(query)
    np.testing.assert_array_equal(result.NumberOverlaps, np.full(size, size, dtype=np.int64))


@pytest.mark.parametrize("empty_query", [False, True])
@pytest.mark.parametrize("keep_nonoverlapping", [False, True])
def test_count_overlaps_empty_inputs(empty_query, keep_nonoverlapping):
    nonempty = pr.from_dict({"Chromosome": ["A"], "Start": [1], "End": [3]})
    query, target = (pr.PyRanges(), nonempty) if empty_query else (nonempty, pr.PyRanges())
    result = query.count_overlaps(target, keep_nonoverlapping=keep_nonoverlapping)
    if empty_query or not keep_nonoverlapping:
        assert result.empty
    else:
        assert result.NumberOverlaps.tolist() == [0]


def test_count_overlaps_int64_endpoints_and_unstranded_inputs():
    maximum = np.iinfo(np.int64).max
    left = pd.DataFrame(
        {
            "Chromosome": ["A"] * 4,
            "Start": [0, maximum - 2, maximum - 1, maximum],
            "End": [0, maximum, maximum, maximum],
            "Row": range(4),
        }
    )
    right = pd.DataFrame({"Chromosome": ["A"] * 3, "Start": [0, maximum - 2, maximum], "End": [1, maximum, maximum]})
    expected = _expected_counts(left, right, False)
    result = pr.PyRanges(left).count_overlaps(pr.PyRanges(right)).df
    assert result.NumberOverlaps.tolist() == expected
    assert result.NumberOverlaps.dtype == np.dtype("int64")


@pytest.mark.parametrize("left_stranded,right_stranded", [(False, True), (True, False), (False, False)])
def test_count_overlaps_mixed_strandedness(left_stranded, right_stranded):
    left = pd.DataFrame(
        {
            "Chromosome": ["B", "A", "A", "missing"],
            "Start": [0, 0, 0, 0],
            "End": [10, 10, 10, 10],
            "Strand": ["+", "+", "-", "+"],
            "Row": range(4),
        }
    )
    right = pd.DataFrame({"Chromosome": ["A", "A"], "Start": [1, 1], "End": [5, 5], "Strand": ["+", "-"]})
    if not left_stranded:
        left = left.drop(columns="Strand")
    if not right_stranded:
        right = right.drop(columns="Strand")
    query = pr.PyRanges(left)
    result = query.count_overlaps(pr.PyRanges(right)).df.set_index("Row")
    assert result.NumberOverlaps.sort_index().tolist() == [0, 2, 2, 0]


def test_count_overlaps_preserves_unusual_coordinate_behavior():
    query = pr.from_dict({"Chromosome": ["A", "A"], "Start": [-1, 6], "End": [0, 4]})
    target = pr.from_dict({"Chromosome": ["A"] * 3, "Start": [0, 4, 0], "End": [5, 6, 10]})
    assert query.count_overlaps(target).NumberOverlaps.tolist() == [2, 1]


def test_coverage_keeps_count_and_fraction_semantics():
    query = pr.from_dict({"Chromosome": ["A"] * 3, "Start": [0, 5, 20], "End": [10, 5, 30]})
    target = pr.from_dict({"Chromosome": ["A"] * 3, "Start": [2, 2, 5], "End": [4, 4, 5]})
    with np.errstate(invalid="ignore"):
        result = query.coverage(target).df
    assert result.NumberOverlaps.tolist() == [3, 0, 0]
    np.testing.assert_allclose(result.FractionOverlaps, [0.2, 0.0, 0.0])
