from pathlib import Path

import polars as pl

from gff_data_mosher.extract_gff import (
    get_full_hierarchy,
    get_gff_as_lazyframe,
    get_parent_child_relationships,
)


def test_get_parent_child_relationships_simple_and_multi_parent(tmp_path: Path) -> None:
    """Test direct parent-child mapping including anonymous children and multi-parent features.

    Testing: `extract_gff.get_parent_child_relationships`.
    Input: A GFF file with `gene1` -> (`mRNA1`, `mRNA2`) and a shared exon referencing
        `Parent=mRNA1,mRNA2`.
    Expected Output: DataFrame containing `ID`, `Parent`, and `Children` where `gene1` lists
        both mRNAs as children, and both mRNAs list the shared exon's ID as a child.
    """
    gff_file = tmp_path / "shared_exon.gff"
    gff_file.write_text(
        "chr1\tmaker\tgene\t100\t500\t.\t+\t.\tID=gene1\n"
        "chr1\tmaker\tmRNA\t100\t300\t.\t+\t.\tID=mRNA1;Parent=gene1\n"
        "chr1\tmaker\tmRNA\t200\t500\t.\t+\t.\tID=mRNA2;Parent=gene1\n"
        "chr1\tmaker\texon\t200\t250\t.\t+\t.\tID=exon_shared;Parent=mRNA1,mRNA2\n"
    )

    lf = get_gff_as_lazyframe(gff_file)
    pc = get_parent_child_relationships(lf).collect()

    gene_children = pc.filter(pl.col("ID") == "gene1")["Children"][0].to_list()
    assert set(gene_children) == {"mRNA1", "mRNA2"}

    mrna1_children = pc.filter(pl.col("ID") == "mRNA1")["Children"][0].to_list()
    mrna2_children = pc.filter(pl.col("ID") == "mRNA2")["Children"][0].to_list()
    assert mrna1_children == ["exon_shared"]
    assert mrna2_children == ["exon_shared"]


def test_get_full_hierarchy_ancestors_siblings_and_missing_parent() -> None:
    """Test Table 3 full hierarchy construction (ancestors, siblings, and missing parents).

    Testing: `extract_gff.get_full_hierarchy`.
    Input: `tests/data/simple.gff` and `tests/data/malformed.gff`.
    Expected Output: For `simple.gff`, `CDS` and `exon` rows have ordered `Parents` equal to
        `["gene1", "mRNA1"]` and each other in `Siblings` (excluding self), while `gene1` has
        empty `Parents` and `Siblings`. For `malformed.gff`, `nonexistent` exists as a root
        node with `Children == ["orphan"]`.
    """
    simple_lf = get_gff_as_lazyframe(Path("tests/data/simple.gff"))
    simple_h = get_full_hierarchy(simple_lf).collect()

    assert set(simple_h.columns) >= {"ID", "Parent", "Children", "Parents", "Siblings"}

    cds_row = simple_h.filter(pl.col("FeatureType") == "CDS")
    exon_row = simple_h.filter(pl.col("FeatureType") == "exon")
    assert cds_row["Parents"][0].to_list() == ["gene1", "mRNA1"]
    assert exon_row["Parents"][0].to_list() == ["gene1", "mRNA1"]
    assert cds_row["Siblings"][0].to_list() == [exon_row["ID"][0], cds_row["ID"][1]]
    assert exon_row["Siblings"][0].to_list() == [cds_row["ID"][0], cds_row["ID"][1]]

    gene_row = simple_h.filter(pl.col("ID") == "gene1")
    assert gene_row["Parents"][0].to_list() == []
    assert gene_row["Siblings"][0].to_list() == []

    malformed_lf = get_gff_as_lazyframe(Path("tests/data/malformed.gff"))
    malformed_h = get_full_hierarchy(malformed_lf).collect()
    nonexistent = malformed_h.filter(pl.col("ID") == "nonexistent")
    assert nonexistent.height == 1
    assert nonexistent["Children"][0].to_list() == ["orphan"]
