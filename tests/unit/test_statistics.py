import numpy as np
import pandas as pd
import pytest

import pyranges as pr


def test_fisher_exact_matches_known_contingency_tables():
    pytest.importorskip("fisher")
    tables = pd.DataFrame({"TP": [12, 0], "FP": [5, 12], "TN": [29, 10], "FN": [2, 2]})

    result = pr.stats.fisher_exact(tables.TP, tables.FP, tables.TN, tables.FN)

    np.testing.assert_allclose(result.OR, [12 * 2 / (5 * 29), 0])
    np.testing.assert_allclose(result.P, [0.080269, 0.000067], atol=5e-7)
    np.testing.assert_allclose(result.PLeft, [0.044555, 0.000034], atol=5e-7)
    np.testing.assert_allclose(result.PRight, [0.994525, 1.0], atol=5e-7)


@pytest.mark.parametrize("count", [-1, 2**32])
def test_fisher_exact_rejects_counts_outside_uint32_range(count):
    pytest.importorskip("fisher", minversion="0.2.0")
    with pytest.raises(ValueError, match="requires counts between"):
        pr.stats.fisher_exact(pd.Series([count]), [5], [29], [2])


def test_jaccard_uses_strandedness_for_the_intersection():
    plus = pr.from_dict({"Chromosome": ["chr1"], "Start": [0], "End": [10], "Strand": ["+"]})
    minus = pr.from_dict({"Chromosome": ["chr1"], "Start": [0], "End": [10], "Strand": ["-"]})

    assert plus.stats.jaccard(minus, strandedness="same") == 0
    assert plus.stats.jaccard(minus, strandedness="opposite") == 1
    assert plus.stats.jaccard(minus, strandedness=False) == 1
    assert plus.stats.jaccard(plus, strandedness="same") == 1


def test_forbes_counts_positions_per_strand():
    a = pr.from_dict({"Chromosome": ["chr1"] * 2, "Start": [0, 0], "End": [20, 40], "Strand": ["+", "-"]})
    b = pr.from_dict({"Chromosome": ["chr1"], "Start": [10], "End": [30], "Strand": ["+"]})

    # 60 of the 200 stranded positions are in a and 20 in b, so 60 * 20 / 200 = 6 common ones are expected
    assert a.stats.forbes(b, {"chr1": 100}, strandedness="same") == pytest.approx(10 / 6)
    assert a.stats.forbes(b, {"chr1": 100}, strandedness="opposite") == pytest.approx(20 / 6)
    # without strand, 40 and 20 of 100 positions
    assert a.stats.forbes(b, {"chr1": 100}) == pytest.approx(20 / 8)


@pytest.mark.parametrize(
    "genome", [None, {"chr1": 100}, pd.DataFrame({"Chromosome": ["chr1"], "Start": [0], "End": [100]})]
)
def test_mcc_with_strand_counts_the_genome_once_per_strand(genome):
    a = pr.from_dict({"Chromosome": ["chr1"] * 2, "Start": [0, 20], "End": [10, 40], "Strand": ["+", "-"]})
    b = pr.from_dict({"Chromosome": ["chr1"] * 2, "Start": [5, 90], "End": [15, 100], "Strand": ["+", "-"]})

    result = pr.stats.mcc([a, b], genome=genome, strand=True, verbose=True)

    counts = result[(result["T"] == 0) & (result.F == 1)].set_index("Strand")[["TP", "FP", "TN", "FN"]]
    assert counts.loc["+"].tolist() == [5, 5, 85, 5]
    assert counts.loc["-"].tolist() == [0, 10, 70, 20]


def test_mcc_does_not_overflow_for_large_genomes():
    chromosomes = ["chr1", "chr2", "chr3"]
    a = pr.from_dict({"Chromosome": chromosomes, "Start": [0] * 3, "End": [100_000_000] * 3})
    b = pr.from_dict(
        {
            "Chromosome": chromosomes * 2,
            "Start": [50_000_000] * 3 + [239_999_999] * 3,
            "End": [150_000_000] * 3 + [240_000_000] * 3,
        }
    )

    result = pr.stats.mcc([a, b])

    # TP = FP = FN = 150 million and TN = 270 million positions, up to 3 positions
    assert result.MCC.tolist() == pytest.approx([1, 1 / 7, 1 / 7, 1])


@pytest.mark.parametrize("genome", [None, {"chr1": 100}])
def test_mcc_is_undefined_for_a_strand_without_intervals(genome):
    a = pr.from_dict({"Chromosome": ["chr1"] * 2, "Start": [0, 20], "End": [10, 40], "Strand": ["+", "-"]})

    result = pr.stats.mcc([a, a["+"]], genome=genome, strand=True)

    assert result[(result["T"] == 0) & (result.F == 1)].set_index("Strand").MCC.isna().to_dict() == {
        "+": False,
        "-": True,
    }
