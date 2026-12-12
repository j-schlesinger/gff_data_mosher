from pathlib import Path

import polars as pl

from gff_data_mosher.extract_gff import get_all_features_from_frame, get_gff_as_lazyframe


def test_get_all_features_simple() -> None:
    """Test feature table extraction on a standard GFF3 hierarchy.

    Testing: `extract_gff.get_all_features_from_frame` (Table 1: Features).
    Input: `tests/data/simple.gff` containing explicit IDs (`gene1`, `mRNA1`) and anonymous
        `CDS` and `exon` rows.
    Expected Output: DataFrame with 5 features, explicit IDs preserved, synthetic row IDs
        generated for rows without `ID`, and `Regions` typed as `List(Array(UInt32, 2))`.
    """
    lf = get_gff_as_lazyframe(Path("tests/data/simple.gff"))
    features = get_all_features_from_frame(lf).collect()

    assert features.height == 5
    assert set(features.columns) >= {
        "ID",
        "SequenceID",
        "FeatureType",
        "FirstStart",
        "LastEnd",
        "Regions",
        "Strand",
        "Phase",
        "_file_rows",
    }
    assert features.schema["Regions"] == pl.List(pl.Array(pl.UInt32, shape=(2,)))

    gene_row = features.filter(pl.col("ID") == "gene1")
    assert gene_row["FirstStart"][0] == 100
    assert gene_row["LastEnd"][0] == 200
    assert gene_row["Regions"][0].to_list() == [[100, 200]]


def test_get_all_features_discontinuous(tmp_path: Path) -> None:
    """Test aggregating discontinuous GFF rows sharing a single feature ID.

    Testing: `extract_gff.get_all_features_from_frame` discontinuous feature aggregation.
    Input: GFF file containing 3 `CDS` segments all sharing `ID=cds1`.
    Expected Output: A single aggregated `cds1` feature row with `FirstStart=100`,
        `LastEnd=550`, 3 `[start, end]` pairs in `Regions`, and 3 indices in `_file_rows`.
    """
    gff_file = tmp_path / "discontinuous.gff"
    gff_file.write_text(
        "chr1\tmaker\tCDS\t300\t380\t.\t+\t2\tID=cds1;Parent=mRNA1\n"
        "chr1\tmaker\tCDS\t100\t180\t.\t+\t0\tID=cds1;Parent=mRNA1\n"
        "chr1\tmaker\tCDS\t500\t550\t.\t+\t1\tID=cds1;Parent=mRNA1\n"
    )

    lf = get_gff_as_lazyframe(gff_file)
    features = get_all_features_from_frame(lf).filter(pl.col("ID") == "cds1").collect()

    assert features.height == 1
    assert features["FirstStart"][0] == 100
    assert features["LastEnd"][0] == 550
    assert len(features["Regions"][0]) == 3
    assert len(features["_file_rows"][0]) == 3


def test_get_all_features_missing_parent() -> None:
    """Test implicit creation of null-valued rows for referenced but missing parent IDs.

    Testing: `extract_gff.get_all_features_from_frame` missing-parent resilience.
    Input: `tests/data/malformed.gff` where `ID=orphan` references `Parent=nonexistent`.
    Expected Output: DataFrame contains a placeholder row with `ID == "nonexistent"` and null
        `SequenceID`, `FeatureType`, `FirstStart`, and `LastEnd`.
    """
    lf = get_gff_as_lazyframe(Path("tests/data/malformed.gff"))
    features = get_all_features_from_frame(lf).collect()

    missing_parent = features.filter(pl.col("ID") == "nonexistent")
    assert missing_parent.height == 1
    assert missing_parent["FeatureType"][0] is None
    assert missing_parent["SequenceID"][0] is None
    assert missing_parent["FirstStart"][0] is None
    assert missing_parent["LastEnd"][0] is None
