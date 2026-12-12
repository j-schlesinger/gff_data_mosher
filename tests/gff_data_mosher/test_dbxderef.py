from pathlib import Path

import pytest
from pydantic import ValidationError

from gff_data_mosher.dbxderef import dereference_from_gff3_file


def test_dereference_moves_existing_name_to_deref_name(tmp_path: Path) -> None:
    """Test dereferencing a Dbxref value to `Name` while moving an existing `Name` to `deref_name`.

    Testing: `dbxderef.dereference_from_gff3_file`.
    Input: A GFF3 file where row 1 has `Name=old_name;Dbxref=Other:9,Phytometrics:PM42` and
        row 2 has `Name=keep_me` with no matching `Dbxref`.
    Expected Output: Row 1 `Attributes` contains `deref_name=old_name` and `Name=PM42`;
        row 2 `Attributes` remains unchanged (`ID=g2;Name=keep_me`).
    """
    gff_file = tmp_path / "deref.gff"
    gff_file.write_text(
        "chr1\tmaker\tgene\t100\t200\t.\t+\t.\tID=g1;Name=old_name;Dbxref=Other:9,Phytometrics:PM42;OtherTag=keep_me\n"
        "chr1\tmaker\tgene\t300\t400\t.\t+\t.\tID=g2;Name=keep_me\n"
    )

    df = dereference_from_gff3_file(gff_file, "Phytometrics").collect()
    row0_attrs = df["Attributes"][0]
    row1_attrs = df["Attributes"][1]

    assert "deref_name=old_name" in row0_attrs.split(";")
    assert "Name=PM42" in row0_attrs.split(";")
    assert "Name=old_name" not in row0_attrs.split(";")
    assert "OtherTag=keep_me" in row0_attrs.split(";")
    assert row1_attrs == "ID=g2;Name=keep_me"


def test_dereference_sets_name_when_missing_on_simple_gff() -> None:
    """Test dereferencing `Dbxref=FaveDB:123` on a row without an existing `Name` tag.

    Testing: `dbxderef.dereference_from_gff3_file`.
    Input: `tests/data/simple.gff` with `database="FaveDB"`.
    Expected Output: The `CDS` row receives `Name=123` (or 1234) without adding `deref_name`,
        while rows lacking `FaveDB` in `Dbxref` retain their original `Attributes`.
    """
    df = dereference_from_gff3_file(Path("tests/data/simple.gff"), "FaveDB").collect()

    assert df["Attributes"][0] == "ID=gene1;Name=gene1"
    cds_attrs = df["Attributes"][2].split(";")
    name_attr = [attr for attr in cds_attrs if attr.startswith("Name=")][0]
    assert name_attr in ["Name=123", "Name=1234"]
    assert not any(part.startswith("deref_name=") for part in cds_attrs)


def test_dereference_invalid_input(tmp_path: Path) -> None:
    """Test Pydantic input validation on `dereference_from_gff3_file`.

    Testing: `dbxderef.dereference_from_gff3_file` runtime validation.
    Input: Empty `database` string or missing file path.
    Expected Output: Raises `pydantic.ValidationError`.
    """
    gff_file = Path("tests/data/simple.gff")
    with pytest.raises(ValidationError):
        dereference_from_gff3_file(gff_file, "")

    with pytest.raises(ValidationError):
        dereference_from_gff3_file(tmp_path / "missing.gff", "FaveDB")
