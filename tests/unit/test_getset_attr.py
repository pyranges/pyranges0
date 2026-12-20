import pytest


def test_getsetattr(chip_10):
    chip_10.whatevz = list(range(len(chip_10)))

    assert (chip_10.whatevz == list(range(len(chip_10)))).all()


def test_getsetattr_fails(chip_10):
    with pytest.raises(Exception):
        chip_10.whatevz = range(len(chip_10) + 1)


def test_getsetattr_with_str(chip_10):
    chip_10.whatevz = "whatevz"

    assert (chip_10.whatevz == list(["whatevz"] * len(chip_10))).all()


@pytest.mark.parametrize("loc", [0, 1, 2])
def test_insert_dataframe_at_loc(chip_10, loc):
    import pandas as pd

    n = len(chip_10)
    df = pd.DataFrame({"A1": range(n), "A2": range(n, 2 * n)})
    expected = list(chip_10.columns)
    expected[loc:loc] = ["A1", "A2"]

    result = chip_10.insert(df, loc)

    assert list(result.columns) == expected
    assert (result.A1 == list(range(n))).all()
    assert (result.A2 == list(range(n, 2 * n))).all()
