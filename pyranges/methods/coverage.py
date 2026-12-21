import numpy as np
import pandas as pd
from ncls import NCLS  # type: ignore


def _number_overlapping(scdf, ocdf, **kwargs):
    """Count overlaps without enumerating pairs for nonnegative intervals."""
    keep_nonoverlapping = kwargs.get("keep_nonoverlapping", True)
    column_name = kwargs.get("overlap_col", True)

    if scdf.empty:
        return None
    if ocdf.empty:
        if keep_nonoverlapping:
            df = scdf.copy()
            df.insert(df.shape[1], column_name, 0)
            return df
        else:
            return None

    starts, ends = scdf.Start.values, scdf.End.values
    other_starts, other_ends = ocdf.Start.values, ocdf.End.values
    if (
        np.all(starts >= 0)
        and np.all(other_starts >= 0)
        and np.all(ends >= starts)
        and np.all(other_ends >= other_starts)
    ):
        # Count targets starting before the query ends, then subtract
        # those that have already ended when the query starts.
        counts = np.searchsorted(np.sort(other_starts), ends, side="left")
        counts -= np.searchsorted(np.sort(other_ends), starts, side="right")

        empty = starts == ends
        if empty.any():
            # A target point at the query point must not contribute a negative count.
            points = np.sort(other_starts[other_starts == other_ends])
            positions = starts[empty]
            counts[empty] += np.searchsorted(points, positions, side="right") - np.searchsorted(
                points, positions, side="left"
            )

        df = scdf.copy()
        df.insert(df.shape[1], column_name, counts.astype(np.int64, copy=False))
        return df if keep_nonoverlapping else df[df[column_name] != 0]

    # Keep NCLS's existing interpretation of negative or reversed coordinates.
    oncls = NCLS(other_starts, other_ends, ocdf.index.values)
    indexes = scdf.index.values

    _self_indexes, _other_indexes = oncls.all_overlaps_both(starts, ends, indexes)

    s = pd.Series(_self_indexes)
    counts_per_read = s.value_counts()[s.unique()].reset_index()
    counts_per_read.columns = ["Index", "Count"]

    df = scdf.copy()

    _missing_indexes = np.setdiff1d(scdf.index, _self_indexes)
    missing = pd.DataFrame(data={"Index": _missing_indexes, "Count": 0}, index=_missing_indexes)
    counts_per_read = pd.concat([counts_per_read, missing])

    counts_per_read = counts_per_read.set_index("Index").sort_index()

    df.insert(df.shape[1], column_name, counts_per_read)

    if keep_nonoverlapping:
        return df
    else:
        return df[df[column_name] != 0]


def _coverage(scdf, ocdf, **kwargs):
    fraction_col = kwargs["fraction_col"]

    if scdf.empty:
        return None
    if ocdf.empty:
        df = scdf.copy()
        df.insert(df.shape[1], fraction_col, 0.0)
        return df

    oncls = NCLS(ocdf.Start.values, ocdf.End.values, ocdf.index.values)

    starts = scdf.Start.values
    ends = scdf.End.values
    indexes = scdf.index.values

    _lengths = oncls.coverage(starts, ends, indexes)
    _lengths = _lengths / (ends - starts)
    _fractions = _lengths
    _fractions = _fractions.astype("float64")
    _fractions = np.nan_to_num(_fractions)

    scdf = scdf.copy()

    scdf.insert(scdf.shape[1], fraction_col, _fractions)

    return scdf
