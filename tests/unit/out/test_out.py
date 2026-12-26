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


def test_to_csv_string_equals_the_file(tmp_path):
    gr = pr.from_dict(
        {"Chromosome": ["chr10", "chr2", "chr2"], "Start": [1, 2, 3], "End": [4, 5, 6], "Strand": list("++-")}
    )
    path = tmp_path / "test.csv"
    gr.to_csv(str(path))

    result = gr.to_csv()

    assert result.replace("\r\n", "\n") == path.read_text()
    assert result.split() == ["Chromosome,Start,End,Strand", "chr2,2,5,+", "chr2,3,6,-", "chr10,1,4,+"]
    assert gr.to_csv(header=False).split() == ["chr2,2,5,+", "chr2,3,6,-", "chr10,1,4,+"]


@pytest.mark.parametrize("values", [["a", "b", None], [1, 2, 3]])
def test_mapped_attribute_column_is_written_for_every_row(values):
    gr = pr.from_dict({"Chromosome": ["chr1"] * 3, "Start": [1, 2, 3], "End": [4, 5, 6], "Name": values})

    gff3 = gr.to_gff3(map_cols={"attribute": "Name"}).splitlines()
    gtf = gr.to_gtf(map_cols={"attribute": "Name"}).splitlines()

    assert [line.split("\t")[8] for line in gff3] == ["" if v is None else f"Name={v}" for v in values]
    assert [line.split("\t")[8] for line in gtf] == ["" if v is None else f'Name "{v}";' for v in values]
