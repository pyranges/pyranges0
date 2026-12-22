import numpy as np
import pandas as pd
import pytest

import pyranges as pr


def test_write_bed(chip_10, tmp_path):
    outfile = tmp_path / "deleteme.bed"
    chip_10.to_bed(outfile)


def test_write_bed_no_path(chip_10):
    result = chip_10.to_bed()
    assert isinstance(result, str)


def test_write_gtf(chip_10, tmp_path):
    outfile = tmp_path / "deleteme.gtf"
    chip_10.to_gtf(outfile)


def test_write_gff3(chip_10, tmp_path):
    outfile = tmp_path / "deleteme.gff3"
    chip_10.to_gff3(outfile)


def test_write_gtf_no_path(chip_10):
    result = chip_10.to_gtf()
    assert isinstance(result, str)


def test_write_bigwig(chip_10, tmp_path, chromsizes):
    try:
        outfile = tmp_path / "deleteme.bigwig"
        outpath = str(outfile)
        chip_10.to_bigwig(outpath, chromosome_sizes=chromsizes)
    except SystemExit:
        pass


@pytest.mark.parametrize(
    "method, expected",
    [
        ("to_gtf", ['gene_name "nanog"; note "maintenance";', 'gene_name "sox2";']),
        ("to_gff3", ["gene_name=nanog;note=maintenance", "gene_name=sox2"]),
    ],
)
def test_write_attributes(method, expected):
    """Missing values are left out, but 'nan' is kept if it is a part of a value."""
    gr = pr.PyRanges(
        pd.DataFrame(
            {
                "Chromosome": ["chr1", "chr1"],
                "Start": [1, 5],
                "End": [9, 8],
                "gene_name": ["nanog", "sox2"],
                "note": ["maintenance", None],
                "score_2": [np.nan, np.nan],
            }
        )
    )
    lines = getattr(gr, method)().splitlines()
    assert [line.split("\t")[8] for line in lines] == expected
