import io
from pathlib import Path

import polars as pl
import pytest

from gff_data_mosher.extract_gff import get_gff_as_lazyframe
from gff_data_mosher.gff_writer import write_gff, write_gff_from_polars


def test_write_gff_from_polars_lowercase_columns() -> None:
    """Test writing GFF3 rows from a DataFrame with lowercase GFF column names.

    Testing: `gff_writer.write_gff_from_polars`.
    Input: A Polars DataFrame with lowercase columns (`seqid`, `source`, `type`, `start`,
        `end`, `score`, `strand`, `phase`, `attributes`).
    Expected Output: A tab-delimited 9-column GFF3 line written to the output stream.
    """
    data = {
        "seqid": ["chr1"],
        "source": ["maker"],
        "type": ["gene"],
        "start": [100],
        "end": [200],
        "score": ["."],
        "strand": ["+"],
        "phase": ["."],
        "attributes": ["ID=gene1;Name=test"],
    }
    df = pl.DataFrame(data)

    output = io.StringIO()
    write_gff_from_polars(df, output)

    expected = "chr1\tmaker\tgene\t100\t200\t.\t+\t.\tID=gene1;Name=test\n"
    assert output.getvalue() == expected


def test_write_gff_from_polars_extract_schema_and_nulls() -> None:
    """Test writing GFF3 rows from `extract_gff` PascalCase columns with nulls and header.

    Testing: `gff_writer.write_gff_from_polars` with `include_header=True`.
    Input: A Polars DataFrame using PascalCase columns (`SequenceID`, `FeatureType`, etc.)
        where `Start` and `End` contain `None`.
    Expected Output: Output starts with `##gff-version 3` and renders `None` fields as `.`.
    """
    df = pl.DataFrame(
        {
            "SequenceID": ["chr1"],
            "Source": ["."],
            "FeatureType": ["gene"],
            "Start": [None],
            "End": [None],
            "Score": [None],
            "Strand": ["+"],
            "Phase": ["."],
            "Attributes": [None],
        }
    )

    output = io.StringIO()
    write_gff_from_polars(df, output, include_header=True)

    expected = "##gff-version 3\nchr1\t.\tgene\t.\t.\t.\t+\t.\t.\n"
    assert output.getvalue() == expected


def test_write_gff_missing_columns_raises() -> None:
    """Test error handling when DataFrame lacks required GFF columns.

    Testing: `gff_writer.write_gff_from_polars` validation.
    Input: A DataFrame missing required GFF columns.
    Expected Output: Raises `ValueError`.
    """
    bad_df = pl.DataFrame({"SequenceID": ["chr1"]})
    with pytest.raises(ValueError, match="Missing required GFF columns"):
        write_gff_from_polars(bad_df, io.StringIO())


def test_write_gff_lazyframe_to_path_and_stream(tmp_path: Path) -> None:
    """Test `write_gff` writing a LazyFrame to a file path and a DataFrame to a stream.

    Testing: `gff_writer.write_gff` for both `Path` and `TextIO` outputs.
    Input: LazyFrame read from `tests/data/simple.gff`, a temporary output `Path`, and a
        `StringIO` buffer.
    Expected Output: Both outputs begin with `##gff-version 3` and contain all 4 GFF3 rows.
    """
    lf = get_gff_as_lazyframe(Path("tests/data/simple.gff"))
    out_path = tmp_path / "written.gff"

    write_gff(lf, out_path, include_header=True)

    lines = out_path.read_text().splitlines()
    assert lines[0] == "##gff-version 3"
    assert len(lines) == 5
    assert lines[1].startswith("chr1\tmaker\tgene\t100\t200\t.\t+\t.\tID=gene1;Name=gene1")

    stream = io.StringIO()
    write_gff(lf.collect(), stream, include_header=True)
    assert stream.getvalue() == out_path.read_text()
