import gzip

import numpy as np
import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

import pyranges as pr

ensembl_gtf = "tests/unit/test_data/ensembl.gtf"


def test_read_gtf():
    gr = pr.read_gtf(ensembl_gtf, full=True)

    assert len(gr.columns) == 26

    df = gr.df
    transcript = df.iloc[1]
    assert transcript["tag"] == "basic"

    exon = df[df["exon_id"] == "ENSE00003812156"].iloc[0]
    assert exon["tag"] == "basic"

    gr = pr.read_gtf(ensembl_gtf, full=True, duplicate_attr=True)
    print(gr.columns)
    assert len(gr.columns) == 26

    df = gr.df
    transcript = df.iloc[1]
    assert transcript["tag"] == "basic"

    exon = df[df["exon_id"] == "ENSE00003812156"].iloc[0]
    assert exon["tag"] == "CCDS,basic"
    # assert list(gr.df.columns[:4]) == "Chromosome Start End Strand".split()


def test_read_gtf_multiple_chunks():
    skiprows = pr.readers.skiprows(ensembl_gtf)
    gr = pr.readers.read_gtf_full(ensembl_gtf, chunksize=2, skiprows=skiprows)
    gr2 = pr.readers.read_gtf_full(ensembl_gtf, skiprows=skiprows)

    df = gr.df
    df2 = gr2.df
    # reading in chunks might mix types because reading a chunk of . 0 will make each value a str
    # however, when reading a chunk of 0 0 the type will be int
    df.loc[:, "Frame"] = df["Frame"].astype(str)

    df.Feature = np.array(df["Feature"].astype(str))
    df2.Feature = np.array(df2["Feature"].astype(str))

    assert_frame_equal(df, df2, check_dtype=False)


def test_read_gff3():
    gr = pr.read_gff3("tests/unit/test_data/gencode.gff3")

    assert len(gr.columns) == 26
    # assert list(gr.df.columns[:4]) == "Chromosome Start End Strand".split()


def test_read_bed():
    pr.read_bed("pyranges/example_data/chipseq.bed")


@pytest.mark.parametrize("ncols", [13, 14])
def test_read_bed_with_more_than_12_columns(tmp_path, ncols):
    path = tmp_path / "wide.bed"
    row = "\t".join(["chr1", "10", "20"] + ["x"] * (ncols - 3)) + "\n"
    path.write_text(row * 2)

    with pytest.raises(ValueError, match=f"has {ncols} columns, but a bed file has at most 12"):
        pr.read_bed(str(path))


@pytest.mark.parametrize("as_df", [True, False])
@pytest.mark.parametrize("nrows", [1, 2])
def test_read_restricted_gtf_forwards_output_type_and_row_limit(as_df, nrows):
    ranges = pr.read_gtf(ensembl_gtf, full=False, as_df=as_df, nrows=nrows)

    assert isinstance(ranges, pd.DataFrame if as_df else pr.PyRanges)
    frame = ranges if as_df else ranges.df
    assert len(frame) == nrows
    assert list(frame.Start) == [11868] * nrows
    assert list(frame.End) == [14409] * nrows
    assert list(frame.Feature) == ["gene", "transcript"][:nrows]


def test_read_restricted_gtf_with_zero_rows():
    frame = pr.read_gtf(ensembl_gtf, full=False, as_df=True, nrows=0)
    assert isinstance(frame, pd.DataFrame)
    assert frame.empty
    assert {"Chromosome", "Start", "End", "Feature"}.issubset(frame.columns)

    ranges = pr.read_gtf(ensembl_gtf, full=False, nrows=0)
    assert isinstance(ranges, pr.PyRanges)
    assert ranges.empty


GTF_EXONS = [
    'chr1\tsrc\texon\t1\t10\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n',
    'chr1\tsrc\texon\t20\t30\t.\t+\t.\tgene_id "g2"; transcript_id "t2";\n',
]


@pytest.mark.parametrize("duplicate_attr", [False, True])
def test_read_gtf_skips_comment_lines_after_header(tmp_path, duplicate_attr):
    path = tmp_path / "comments.gtf"
    path.write_text("#!genome-build test\n" + GTF_EXONS[0] + "# a comment\n" + GTF_EXONS[1] + "###\n")

    df = pr.read_gtf(str(path), as_df=True, duplicate_attr=duplicate_attr)

    assert list(df.gene_id) == ["g1", "g2"]
    assert list(df.Start) == [0, 19]
    assert list(df.End) == [10, 30]
    assert list(df.Chromosome.astype(str)) == ["chr1", "chr1"]
    assert len(pr.read_gtf(str(path), duplicate_attr=duplicate_attr)) == 2


@pytest.mark.parametrize("duplicate_attr", [False, True])
def test_read_gtf_ignore_bad_skips_only_the_bad_lines(tmp_path, duplicate_attr):
    path = tmp_path / "bad.gtf"
    bad = 'chr1\tsrc\texon\t40\t50\t.\t+\t.\tgene_id "g3"; oddtoken;\n'
    path.write_text(GTF_EXONS[0] + bad + GTF_EXONS[1])

    with pytest.raises(ValueError):
        pr.read_gtf(str(path), duplicate_attr=duplicate_attr)

    df = pr.read_gtf(str(path), as_df=True, duplicate_attr=duplicate_attr, ignore_bad=True)

    assert list(df.gene_id) == ["g1", "g2"]
    assert list(df.Start) == [0, 19]
    assert list(df.End) == [10, 30]


@pytest.mark.parametrize("duplicate_attr", [False, True])
def test_read_gtf_chunk_with_only_comment_lines(tmp_path, duplicate_attr):
    path = tmp_path / "chunks.gtf"
    path.write_text(GTF_EXONS[0] + "# a\n# b\n" + GTF_EXONS[1] + "###\n")

    # chunks of 2 lines: the last one has only the "###"
    df = pr.readers.read_gtf_full(str(path), as_df=True, chunksize=2, duplicate_attr=duplicate_attr)

    assert list(df.gene_id) == ["g1", "g2"]
    assert list(df.Start) == [0, 19]


GFF3_LINES = [
    "##gff-version 3",
    "chr1\tsrc\texon\t1\t10\t5\t+\t.\tID=a#1;Note=x=y",
    "###",
    "",
    "chr1\tsrc\texon\t20\t30\t6\t+\t.\t.",
    "chr2\tsrc\texon\t40\t50\t7\t-\t.\tID=b",
    "# end",
]


@pytest.mark.parametrize("nrows", [None, 1, 2])
@pytest.mark.parametrize("compress", [False, True])
def test_read_gff3_skips_comment_lines_and_keeps_attributes_with_a_hash(tmp_path, compress, nrows):
    text = "\n".join(GFF3_LINES) + "\n"
    path = tmp_path / ("test.gff3.gz" if compress else "test.gff3")
    path.write_bytes(gzip.compress(text.encode()) if compress else text.encode())

    df = pr.read_gff3(str(path), as_df=True, nrows=nrows)

    assert df.Start.tolist() == [0, 19, 39][:nrows]
    assert df.Score.tolist() == [5, 6, 7][:nrows]
    assert df.Score.dtype == "int64"
    assert df.ID.fillna("").tolist() == ["a#1", "", "b"][:nrows]
    assert df.Note.fillna("").tolist() == ["x=y", "", ""][:nrows]


def test_read_restricted_gtf_keeps_ids_after_a_hash(tmp_path):
    path = tmp_path / "hash.gtf"
    path.write_text(
        "#!genome\n" + GTF_EXONS[0].replace("gene_id", 'note "#1"; gene_id') + "# a comment\n" + GTF_EXONS[1]
    )

    df = pr.read_gtf(str(path), full=False, as_df=True)

    assert df.Start.tolist() == [0, 19]
    assert df.gene_id.tolist() == ["g1", "g2"]
    assert df.transcript_id.tolist() == ["t1", "t2"]


def test_gff3_without_attributes_can_be_read_again(tmp_path):
    path = str(tmp_path / "test.gff3")
    gr = pr.from_dict({"Chromosome": ["chr1", "chr2"], "Start": [1, 2], "End": [3, 4], "Strand": ["+", "-"]})
    gr.to_gff3(path)

    df = pr.read_gff3(path, as_df=True)

    assert_frame_equal(df[["Start", "End"]], pd.DataFrame({"Start": [1, 2], "End": [3, 4]}))
