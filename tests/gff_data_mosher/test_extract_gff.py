from pathlib import Path

import polars as pl
import pytest
from pydantic import ValidationError

from gff_data_mosher.extract_gff import (
    ensure_mosh_tables,
    generate_attributes_struct,
    get_gff_as_lazyframe,
    get_mosh_parquet_path,
    get_unparsable_rows,
    load_mosh_tables,
)


def test_get_gff_as_lazyframe_simple() -> None:
    """Test parsing a valid GFF3 file into a LazyFrame.

    Testing: `extract_gff.get_gff_as_lazyframe`.
    Input: `tests/data/simple.gff` containing 5 valid GFF3 feature rows and comment lines.
    Expected Output: A collected DataFrame of 5 rows with 9 standard GFF columns plus
        `att_keys` and `att_vals` lists of equal length on every row.
    """
    gff_path = Path("tests/data/simple.gff")
    df = get_gff_as_lazyframe(gff_path).collect()

    assert df.height == 5
    assert df["SequenceID"].to_list() == ["chr1", "chr1", "chr1", "chr1", "chr1"]
    assert df["FeatureType"].to_list() == ["gene", "mRNA", "CDS", "CDS", "exon"]
    assert df["Start"].to_list() == [100, 100, 120, 120, 100]
    assert df["End"].to_list() == [200, 200, 170, 180, 200]
    assert df["att_keys"][0].to_list() == ["ID", "Name"]
    assert df["att_vals"][0].to_list() == ["gene1", "gene1"]


def test_get_gff_as_lazyframe_malformed_and_edge_attributes(tmp_path: Path) -> None:
    """Test parsing malformed coordinates, dot attributes, trailing semicolons, and embedded '='.

    Testing: `extract_gff.get_gff_as_lazyframe`.
    Input: A GFF file containing `.` for Start/End/Attributes, trailing `;`, and `Note=a=b`.
    Expected Output: Start/End `.` cast to null integers; `.` attributes yield empty `att_keys`
        and `att_vals` lists; trailing `;` produces no empty keys; `Note=a=b` splits on first `=`.
    """
    gff_file = tmp_path / "edge.gff"
    gff_file.write_text(
        "chr1\t.\t.\t.\t.\t.\t.\t.\t.\nchr1\tsrc\tgene\t10\t20\t.\t+\t.\tID=g1;Note=a=b;\n"
    )

    df = get_gff_as_lazyframe(gff_file).collect()
    assert df.height == 2
    assert df["Start"].to_list() == [None, 10]
    assert df["End"].to_list() == [None, 20]
    assert df["att_keys"][0].to_list() == []
    assert df["att_vals"][0].to_list() == []
    assert df["att_keys"][1].to_list() == ["ID", "Note"]
    assert df["att_vals"][1].to_list() == ["g1", "a=b"]


def test_get_gff_as_lazyframe_missing_file(tmp_path: Path) -> None:
    """Test runtime input validation when the GFF file path does not exist.

    Testing: `extract_gff.get_gff_as_lazyframe` Pydantic validation.
    Input: A nonexistent `Path`.
    Expected Output: Raises `pydantic.ValidationError`.
    """
    missing = tmp_path / "does_not_exist.gff"
    with pytest.raises(ValidationError):
        get_gff_as_lazyframe(missing)


def test_get_unparsable_rows(tmp_path: Path) -> None:
    """Test separating unparsable binary or non-GFF trailing lines into an unparsable table.

    Testing: `extract_gff.get_unparsable_rows`, `extract_gff.get_gff_as_lazyframe`,
        and `extract_gff.ensure_mosh_tables` warning path on unparsable rows.
    Input: A GFF file with 1 valid GFF3 row followed by non-tab text and invalid UTF-8 bytes,
        plus a nonexistent path for validation testing.
    Expected Output: `get_gff_as_lazyframe` yields the 1 valid GFF row,
        `get_unparsable_rows` yields the 2 unparsable rows, `ensure_mosh_tables` writes
        parquet tables despite trailing garbage, and nonexistent paths raise `ValidationError`.
    """
    corrupt_gff = tmp_path / "corrupt.gff"
    corrupt_gff.write_bytes(
        b"chr1\tmaker\tgene\t100\t200\t.\t+\t.\tID=gene1\n"
        b"THIS_IS_NOT_A_TAB_DELIMITED_GFF_ROW\n"
        b"\xff\xfb\x90\x64MP3_BINARY_PAYLOAD\n"
    )

    valid_df = get_gff_as_lazyframe(corrupt_gff).collect()
    unparsable_df = get_unparsable_rows(corrupt_gff).collect()

    assert valid_df.height == 1
    assert valid_df["FeatureType"][0] == "gene"
    assert unparsable_df.height == 2

    paths = ensure_mosh_tables(corrupt_gff)
    assert all(p.exists() for p in paths.values())

    with pytest.raises(ValidationError):
        get_unparsable_rows(tmp_path / "nonexistent.gff")


def test_generate_attributes_struct() -> None:
    """Test generating the `att_struct` column while retaining all original GFF columns.

    Testing: `extract_gff.generate_attributes_struct`.
    Input: LazyFrame produced by `get_gff_as_lazyframe` on `tests/data/simple.gff`.
    Expected Output: DataFrame containing all 9 GFF columns plus `att_struct` with key/value
        structs per attribute pair.
    """
    lf = get_gff_as_lazyframe(Path("tests/data/simple.gff"))
    df = generate_attributes_struct(lf).collect()

    assert "SequenceID" in df.columns
    assert "FeatureType" in df.columns
    assert "att_struct" in df.columns
    first_structs = df["att_struct"][0].to_list()
    assert first_structs == [
        {"att_keys": "ID", "att_vals": "gene1"},
        {"att_keys": "Name", "att_vals": "gene1"},
    ]


def test_ensure_and_load_mosh_tables_caching_and_regen(tmp_path: Path) -> None:
    """Test parquet caching behavior and explicit `force_regen=True` regeneration.

    Testing: `extract_gff.ensure_mosh_tables`, `extract_gff.load_mosh_tables`,
        and `extract_gff.get_mosh_parquet_path`.
    Input: A temporary GFF file modified after initial parquet generation.
    Expected Output: First call creates `.mosh.<table_name>.parquet` files; subsequent call
        without `force_regen` reuses existing parquet files; calling with `force_regen=True`
        updates the parquet files to reflect the modified GFF file.
    """
    gff_file = tmp_path / "sample.gff"
    gff_file.write_text("chr1\tmaker\tgene\t100\t200\t.\t+\t.\tID=gene1;Name=first\n")

    paths = ensure_mosh_tables(gff_file)
    expected_features_path = get_mosh_parquet_path(gff_file, "features")
    assert paths["features"] == expected_features_path
    assert expected_features_path.name == "sample.gff.mosh.features.parquet"
    for path in paths.values():
        assert path.exists()

    # Modify underlying GFF file without regenerating
    gff_file.write_text(
        "chr1\tmaker\tgene\t100\t200\t.\t+\t.\tID=gene1;Name=first\n"
        "chr1\tmaker\tgene\t300\t400\t.\t+\t.\tID=gene2;Name=second\n"
    )
    cached_tables = load_mosh_tables(gff_file, force_regen=False)
    assert cached_tables["features"].collect().height == 1

    # Force regeneration
    regenerated_tables = load_mosh_tables(gff_file, force_regen=True)
    features_df = regenerated_tables["features"].collect()
    assert features_df.height == 2
    assert set(features_df["ID"].to_list()) == {"gene1", "gene2"}
