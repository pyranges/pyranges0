import pandas as pd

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


def test_write_gff3_escaped_categorical_attributes(tmp_path):
    ranges = pr.from_dict(
        {
            "Chromosome": ["chr1", "chr1"],
            "Start": [1, 4],
            "End": [3, 6],
            "Name;tag": pd.Categorical(["a,b", None]),
            "Parent": ["p1,p2", "p3"],
            "Note": [["one,two", "next"], "alpha,beta"],
        }
    )
    path = tmp_path / "escaped.gff3"
    ranges.to_gff3(path, escape_attributes=True)
    attributes = [line.split("\t")[-1] for line in path.read_text().splitlines()]
    assert attributes == [
        "Name%3Btag=a%2Cb;Parent=p1,p2;Note=one%2Ctwo,next",
        "Parent=p3;Note=alpha,beta",
    ]
