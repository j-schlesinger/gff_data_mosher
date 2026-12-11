from pathlib import Path

import polars as pl

from gff_data_mosher.extract_gff import get_full_hierarchy, get_gff_as_lazyframe


def test_get_full_hierarchy_structure(tmp_path: Path) -> None:
    """Test that `get_full_hierarchy` returns expected sibling and child lists.

    Testing: `extract_gff.get_full_hierarchy`.
    Input: A minimal GFF file with `gene1` and two child mRNAs (`mRNA1`, `mRNA2`).
    Expected Output: Collected DataFrame containing `ID`, `Parent`, `Children`, `Parents`, and
        `Siblings`, where `gene1` has 2 children and `mRNA1` lists only `mRNA2` in `Siblings`.
    """
    gff_content = (
        "chr1\tmaker\tgene\t100\t200\t.\t+\t.\tID=gene1\n"
        "chr1\tmaker\tmRNA\t100\t200\t.\t+\t.\tID=mRNA1;Parent=gene1\n"
        "chr1\tmaker\tmRNA\t300\t400\t.\t+\t.\tID=mRNA2;Parent=gene1\n"
    )
    gff_path = tmp_path / "test_hierarchy.gff"
    gff_path.write_text(gff_content)

    frame = get_gff_as_lazyframe(gff_path)
    hierarchy = get_full_hierarchy(frame).collect()

    expected_cols = {"ID", "Parent", "Children", "Parents", "Siblings"}
    assert expected_cols.issubset(set(hierarchy.columns))

    gene1_row = hierarchy.filter(pl.col("ID") == "gene1")
    assert len(gene1_row) == 1
    assert set(gene1_row["Children"][0].to_list()) == {"mRNA1", "mRNA2"}

    mrna1_row = hierarchy.filter(pl.col("ID") == "mRNA1")
    assert mrna1_row["Siblings"][0].to_list() == ["mRNA2"]
