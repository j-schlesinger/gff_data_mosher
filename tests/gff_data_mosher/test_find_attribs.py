from pathlib import Path

import polars as pl

from gff_data_mosher.extract_gff import get_full_attribute_list, get_gff_as_lazyframe


def test_get_full_attribute_list_simple_and_multivalue(tmp_path: Path) -> None:
    """Test Table 4 full attribute extraction including comma-separated multi-value attributes.

    Testing: `extract_gff.get_full_attribute_list`.
    Input: A GFF file with `ID`, `Name`, and comma-separated `Dbxref=FaveDB:123,OtherDB:456`.
    Expected Output: DataFrame with columns `Value`, `Tag`, and `IDs`, where both
        `FaveDB:123` and `OtherDB:456` appear as searchable rows under `Tag == "Dbxref"`
        mapped to the feature's ID.
    """
    gff_file = tmp_path / "attribs.gff"
    gff_file.write_text(
        "chr1\tmaker\tgene\t100\t200\t.\t+\t.\tID=gene1;Name=shared_name\n"
        "chr1\tmaker\tmRNA\t100\t200\t.\t+\t.\tID=mRNA1;Parent=gene1;Name=shared_name\n"
        "chr1\tmaker\tCDS\t120\t180\t.\t+\t0\tID=cds1;Parent=mRNA1;Dbxref=FaveDB:123,OtherDB:456\n"
    )

    lf = get_gff_as_lazyframe(gff_file)
    attribs = get_full_attribute_list(lf).collect()

    assert set(attribs.columns) == {"Value", "Tag", "IDs"}

    shared_row = attribs.filter(
        (pl.col("Tag") == "Name") & (pl.col("Value") == "shared_name")
    )
    assert shared_row.height == 1
    assert set(shared_row["IDs"][0].to_list()) == {"gene1", "mRNA1"}

    favedb_row = attribs.filter(
        (pl.col("Tag") == "Dbxref") & (pl.col("Value") == "FaveDB:123")
    )
    assert favedb_row.height == 1
    assert favedb_row["IDs"][0].to_list() == ["cds1"]

    otherdb_row = attribs.filter(
        (pl.col("Tag") == "Dbxref") & (pl.col("Value") == "OtherDB:456")
    )
    assert otherdb_row.height == 1
    assert otherdb_row["IDs"][0].to_list() == ["cds1"]
