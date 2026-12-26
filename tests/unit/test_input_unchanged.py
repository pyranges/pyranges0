import pandas as pd
import pytest

import pyranges as pr

OTHER = pr.from_dict({"Chromosome": ["chr1"], "Start": [5], "End": [8], "Strand": ["+"]})


@pytest.mark.parametrize(
    "method",
    [
        lambda gr: gr.cluster(strand=False),
        lambda gr: gr.cluster(strand=False, by="Gene"),
        lambda gr: gr.intersect(OTHER, invert=True),
    ],
    ids=["cluster", "cluster by", "intersect invert"],
)
def test_method_leaves_self_unchanged(method):
    gr = pr.from_dict(
        {
            "Chromosome": ["chr1"] * 3,
            "Start": [0, 5, 20],
            "End": [10, 15, 30],
            "Strand": list("+-+"),
            "Gene": list("aab"),
        }
    )
    before = gr.df.copy()

    first = method(gr).df
    pd.testing.assert_frame_equal(gr.df, before)
    pd.testing.assert_frame_equal(method(gr).df, first)


def test_boundaries_leaves_agg_unchanged():
    gr = pr.from_dict(
        {
            "Chromosome": ["chr1"] * 2,
            "Start": [0, 20],
            "End": [10, 30],
            "Strand": list("++"),
            "Gene": list("aa"),
            "Score": [1, 2],
        }
    )
    agg = {"Score": "sum"}

    result = gr.boundaries("Gene", agg=agg)

    assert agg == {"Score": "sum"}
    assert result.Score.tolist() == [3]
