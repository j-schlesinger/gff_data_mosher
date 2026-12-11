from pathlib import Path

import polars as pl

from gff_data_mosher.extract_gff import get_all_tags_from_frame, get_gff_as_lazyframe


def test_get_all_tags_from_frame_simple() -> None:
    """Test extracting Table 2 (Tag Summary) from a simple GFF3 file.

    Testing: `extract_gff.get_all_tags_from_frame`.
    Input: `tests/data/simple.gff` containing `ID`, `Name`, `Parent`, and `Dbxref` attributes.
    Expected Output: DataFrame with columns `Tag`, `FeatureType`, `Count`, and `ExampleValues`
        reflecting accurate tag counts and example attribute values per feature type.
    """
    lf = get_gff_as_lazyframe(Path("tests/data/simple.gff"))
    tags_df = get_all_tags_from_frame(lf).collect()

    assert set(tags_df.columns) == {"Tag", "FeatureType", "Count", "ExampleValues"}

    cds_dbxref = tags_df.filter(
        (pl.col("FeatureType") == "CDS") & (pl.col("Tag") == "Dbxref")
    )
    assert cds_dbxref.height == 1
    assert cds_dbxref["Count"][0] == 1
    assert cds_dbxref["ExampleValues"][0].to_list() == ["FaveDB:123"]


def test_get_all_tags_caps_example_values_at_ten(tmp_path: Path) -> None:
    """Test that `ExampleValues` in Table 2 caps unique examples at 10 items.

    Testing: `extract_gff.get_all_tags_from_frame` example cap.
    Input: A GFF file with 15 `gene` rows each having a distinct `ID`.
    Expected Output: `Count == 15` for `(gene, ID)` while `ExampleValues` has length 10.
    """
    gff_file = tmp_path / "many_genes.gff"
    lines = [
        f"chr1\tmaker\tgene\t{i * 10}\t{i * 10 + 5}\t.\t+\t.\tID=gene_{i}\n"
        for i in range(1, 16)
    ]
    gff_file.write_text("".join(lines))

    lf = get_gff_as_lazyframe(gff_file)
    tags_df = get_all_tags_from_frame(lf).collect()

    gene_id_row = tags_df.filter(
        (pl.col("FeatureType") == "gene") & (pl.col("Tag") == "ID")
    )
    assert gene_id_row["Count"][0] == 15
    assert len(gene_id_row["ExampleValues"][0]) == 10
