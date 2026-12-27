import pytest

import pyranges as pr


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("start, end", [(4, -4), (4, 2), (-2, 3), (3, 3), (2, -8)])
def test_subsequence_drops_empty_subregions(strand, start, end):
    gr = pr.from_dict({"Chromosome": ["chr1"] * 2, "Start": [10, 100], "End": [16, 130], "Strand": [strand] * 2})

    result = gr.subsequence(start, end)
    expected = gr.spliced_subsequence(start, end)

    assert result.df.equals(expected.df)


def test_subsequence_by_drops_groups_that_are_too_short():
    gr = pr.from_dict(
        {
            "Chromosome": ["chr1"] * 3,
            "Start": [10, 14, 100],
            "End": [12, 16, 130],
            "Strand": ["+"] * 3,
            "ID": ["short", "short", "long"],
        }
    )

    result = gr.subsequence(4, -4, by="ID")

    assert result.df[["Start", "End", "ID"]].values.tolist() == [[104, 126, "long"]]
