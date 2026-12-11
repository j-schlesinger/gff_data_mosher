"""Functions dealing with extracting and caching GFF3 tables."""

from pathlib import Path

import polars as pl
from loguru import logger

from gff_data_mosher.models import GffFileInput

MOSH_TABLES: tuple[str, ...] = ("features", "tags", "hierarchy", "attributes")
MAX_HIERARCHY_DEPTH: int = 10

GFF_RAW_SCHEMA: dict[str, pl.DataType] = {
    "SequenceID": pl.String(),
    "Source": pl.String(),
    "FeatureType": pl.String(),
    "Start": pl.String(),
    "End": pl.String(),
    "Score": pl.String(),
    "Strand": pl.String(),
    "Phase": pl.String(),
    "Attributes": pl.String(),
}


def get_mosh_parquet_path(gff3_file: Path, table_name: str) -> Path:
    """Compute the cached Parquet path for a generated DataMosher table.

    Args:
        gff3_file: Path to the source GFF3 file.
        table_name: Name of the table (`features`, `tags`, `hierarchy`, or `attributes`).

    Returns:
        Path to `<gff3_file>.mosh.<table_name>.parquet`.
    """
    return gff3_file.parent / f"{gff3_file.name}.mosh.{table_name}.parquet"


def extract_attribute_values(tag: str, *, split_commas: bool = False) -> pl.Expr:
    """Build a Polars expression extracting values for `tag` from `att_struct`.

    Args:
        tag: Attribute tag name (e.g., `ID`, `Parent`, `Name`, `Dbxref`).
        split_commas: Whether to split comma-delimited multi-values per GFF3 conventions.

    Returns:
        A Polars expression yielding a `list[str]` of matching values per row.
    """
    expr = (
        pl.col("att_struct")
        .list.eval(
            pl.when(pl.element().struct.field("att_keys") == tag).then(
                pl.element().struct.field("att_vals")
            )
        )
        .list.drop_nulls()
    )
    if split_commas:
        expr = expr.list.eval(pl.element().str.split(",").explode())
    return expr


def _scan_raw_gff(gff3_file: Path) -> pl.LazyFrame:
    """Scan a GFF3 file tolerantly with lossy UTF-8 decoding and missing-column padding.

    Args:
        gff3_file: Validated path to the GFF3 file.

    Returns:
        Raw LazyFrame with string-typed GFF3 columns.
    """
    return pl.scan_csv(
        gff3_file,
        separator="\t",
        comment_prefix="#",
        has_header=False,
        quote_char=None,
        encoding="utf8-lossy",
        schema=GFF_RAW_SCHEMA,
        extra_columns="ignore",
        missing_columns="insert",
    )


def get_unparsable_rows(gff3_file: Path) -> pl.LazyFrame:
    """Extract unparsable rows that lack valid GFF3 tab-delimited columns.

    Args:
        gff3_file: Path pointing to the GFF3 file to inspect.

    Returns:
        LazyFrame containing rows where required GFF3 columns could not be parsed.

    Raises:
        pydantic.ValidationError: If `gff3_file` does not exist or is not a file.
    """
    logger.info(f"Scanning for unparsable rows in GFF3 file: {gff3_file}")
    try:
        validated = GffFileInput(gff_file=gff3_file)
        return (
            _scan_raw_gff(validated.gff_file)
            .with_row_index("_line_index")
            .filter(pl.col("Phase").is_null())
        )
    except Exception as err:
        logger.error(f"Failed scanning unparsable rows from {gff3_file}: {err}")
        raise


def get_gff_as_lazyframe(gff3_file: Path) -> pl.LazyFrame:
    """Open a GFF3 file as a LazyFrame with parsed attribute key and value lists.

    Creates a LazyFrame from the GFF3 structure with the `Attributes` column broken out
    into `att_keys` and `att_vals` lists of matching length, tolerating malformed coordinates
    and non-UTF-8 trailing data.

    Args:
        gff3_file: A Path object pointing to the GFF3 file to be processed.

    Returns:
        A LazyFrame of parsable GFF3 rows with `Start`/`End` cast to `Int64` and
        `att_keys`/`att_vals` extracted from `Attributes`.

    Raises:
        pydantic.ValidationError: If `gff3_file` does not exist or is invalid.
    """
    logger.info(f"Opening GFF3 file: {gff3_file}")
    try:
        validated = GffFileInput(gff_file=gff3_file)
        logger.debug(f"Parsing GFF3 columns and attribute pairs from {validated.gff_file}")
        return (
            _scan_raw_gff(validated.gff_file)
            .filter(pl.col("Phase").is_not_null())
            .with_columns(
                Start=pl.col("Start").cast(pl.Int64, strict=False),
                End=pl.col("End").cast(pl.Int64, strict=False),
                _att_pairs=pl.col("Attributes")
                .fill_null("")
                .str.extract_all(r"[^;=\s]+=[^;]*"),
            )
            .with_columns(
                att_keys=pl.col("_att_pairs").list.eval(
                    pl.element().str.extract(r"^([^=]+)=", 1)
                ),
                att_vals=pl.col("_att_pairs").list.eval(
                    pl.element().str.extract(r"^[^=]+=(.*)$", 1)
                ),
            )
            .drop("_att_pairs")
        )
    except Exception as err:
        logger.error(f"Failed to scan GFF3 file {gff3_file}: {err}")
        raise


def generate_attributes_struct(gff_frame: pl.LazyFrame) -> pl.LazyFrame:
    """Generate a list-of-structs `att_struct` column for attributes on each GFF row.

    Preserves all existing columns on `gff_frame` and appends `att_struct` containing
    `{att_keys, att_vals}` structs for every tag-value pair on the row.

    Args:
        gff_frame: The LazyFrame of GFF data as provided by `get_gff_as_lazyframe()`.

    Returns:
        LazyFrame with the `att_struct` column added.
    """
    logger.debug("Generating attributes struct column")
    return gff_frame.with_columns(
        att_struct=pl.col("Attributes")
        .fill_null("")
        .str.extract_all(r"[^;=\s]+=[^;]*")
        .list.eval(
            pl.struct(
                att_keys=pl.element().str.extract(r"^([^=]+)=", 1),
                att_vals=pl.element().str.extract(r"^[^=]+=(.*)$", 1),
            )
        )
    )


def get_all_tags_from_frame(gff_frame: pl.LazyFrame) -> pl.LazyFrame:
    """Extract Table 2 (Tag Summary) from a GFF LazyFrame.

    Produces a summary table with columns:
        - `Tag`: Attribute tag name.
        - `FeatureType`: GFF feature type on which the tag appears.
        - `Count`: Number of feature rows of `FeatureType` carrying `Tag`.
        - `ExampleValues`: Up to 10 distinct example values seen for `(FeatureType, Tag)`.

    Args:
        gff_frame: The LazyFrame of GFF data as provided by `get_gff_as_lazyframe()`.

    Returns:
        LazyFrame representing Table 2 (Tag Summary).
    """
    logger.debug("Extracting Table 2 (Tag Summary) from GFF LazyFrame")
    return (
        gff_frame.with_row_index("_row")
        .explode("att_keys", "att_vals", empty_as_null=False)
        .filter(pl.col("att_keys").is_not_null() & (pl.col("att_keys") != ""))
        .group_by("FeatureType", "att_keys", maintain_order=True)
        .agg(
            Count=pl.col("_row").n_unique(),
            ExampleValues=pl.col("att_vals")
            .drop_nulls()
            .unique(maintain_order=True)
            .head(10),
        )
        .select(
            pl.col("att_keys").alias("Tag"),
            pl.col("FeatureType"),
            pl.col("Count"),
            pl.col("ExampleValues"),
        )
    )


def get_all_features_from_frame(gff_frame: pl.LazyFrame) -> pl.LazyFrame:
    """Extract Table 1 (Features) from a GFF LazyFrame.

    Aggregates discontinuous rows sharing an `ID`, assigns synthetic `_row_<index>` IDs to
    rows lacking an explicit `ID`, and creates null-metadata placeholder rows for any
    referenced `Parent` IDs not explicitly defined in the GFF file.

    Columns produced:
        - `ID`: Feature ID (or internal `_row_<index>` ID).
        - `SequenceID`: Sequence name.
        - `FeatureType`: Feature type.
        - `FirstStart`: Minimum start coordinate across feature rows.
        - `LastEnd`: Maximum end coordinate across feature rows.
        - `Regions`: List of `[uint32, 2]` `[start, end]` arrays.
        - `Strand`: Feature strand.
        - `Phase`: Feature phase.
        - `_file_rows`: List of 0-based source row indices.

    Args:
        gff_frame: The LazyFrame of GFF data as provided by `get_gff_as_lazyframe()`.

    Returns:
        LazyFrame representing Table 1 (Features).
    """
    logger.debug("Extracting Table 1 (Features) from GFF LazyFrame")
    with_structs = generate_attributes_struct(gff_frame).with_row_index("_row")
    annotated = with_structs.with_columns(
        _synth_id=pl.coalesce(
            extract_attribute_values("ID").list.first(),
            pl.format("_row_{}", pl.col("_row")),
        ),
        _parents=extract_attribute_values("Parent", split_commas=True),
        _region=pl.concat_arr(
            pl.col("Start").cast(pl.UInt32, strict=False),
            pl.col("End").cast(pl.UInt32, strict=False),
        ),
    )

    explicit_features = (
        annotated.group_by("_synth_id", maintain_order=True)
        .agg(
            pl.col("SequenceID").first(),
            pl.col("FeatureType").first(),
            pl.col("Start").min().alias("FirstStart"),
            pl.col("End").max().alias("LastEnd"),
            pl.col("_region").alias("Regions"),
            pl.col("Strand").first(),
            pl.col("Phase").first(),
            pl.col("_row").alias("_file_rows"),
        )
        .rename({"_synth_id": "ID"})
    )

    missing_parents = (
        annotated.select("_parents")
        .explode("_parents", empty_as_null=False)
        .filter(pl.col("_parents").is_not_null() & (pl.col("_parents") != ""))
        .select(pl.col("_parents").alias("ID"))
        .unique(maintain_order=True)
        .join(explicit_features.select("ID"), on="ID", how="anti")
        .with_columns(
            SequenceID=pl.lit(None, dtype=pl.String),
            FeatureType=pl.lit(None, dtype=pl.String),
            FirstStart=pl.lit(None, dtype=pl.Int64),
            LastEnd=pl.lit(None, dtype=pl.Int64),
            Regions=pl.lit([], dtype=pl.List(pl.Array(pl.UInt32, shape=(2,)))),
            Strand=pl.lit(None, dtype=pl.String),
            Phase=pl.lit(None, dtype=pl.String),
            _file_rows=pl.lit([], dtype=pl.List(pl.UInt32)),
        )
        .select(
            "ID",
            "SequenceID",
            "FeatureType",
            "FirstStart",
            "LastEnd",
            "Regions",
            "Strand",
            "Phase",
            "_file_rows",
        )
    )

    return pl.concat([explicit_features, missing_parents])


def get_parent_child_relationships(gff_frame: pl.LazyFrame) -> pl.LazyFrame:
    """Generate direct parent-child relationships for all features in a GFF LazyFrame.

    Assigns synthetic `_row_<index>` IDs where explicit `ID` tags are missing, supports
    comma-separated multi-parent attributes, and synthesizes placeholder parent nodes when
    a `Parent` references an undefined `ID`.

    Args:
        gff_frame: The LazyFrame of GFF data as provided by `get_gff_as_lazyframe()`.

    Returns:
        LazyFrame with columns `SequenceID`, `FeatureType`, `ID`, `Parent`, and `Children`.
    """
    logger.debug("Computing direct parent-child relationships")
    nodes = (
        generate_attributes_struct(gff_frame)
        .with_row_index("_row")
        .with_columns(
            ID=pl.coalesce(
                extract_attribute_values("ID").list.first(),
                pl.format("_row_{}", pl.col("_row")),
            ),
            _parents=extract_attribute_values("Parent", split_commas=True),
        )
        .explode("_parents", empty_as_null=True)
        .rename({"_parents": "Parent"})
        .select("SequenceID", "FeatureType", "ID", "Parent")
        .unique(maintain_order=True)
    )

    missing_parents = (
        nodes.filter(pl.col("Parent").is_not_null() & (pl.col("Parent") != ""))
        .select(pl.col("Parent").alias("ID"))
        .unique(maintain_order=True)
        .join(nodes.select("ID"), on="ID", how="anti")
        .with_columns(
            SequenceID=pl.lit(None, dtype=pl.String),
            FeatureType=pl.lit(None, dtype=pl.String),
            Parent=pl.lit(None, dtype=pl.String),
        )
        .select("SequenceID", "FeatureType", "ID", "Parent")
    )

    all_nodes = pl.concat([nodes, missing_parents])

    children = (
        all_nodes.filter(pl.col("Parent").is_not_null())
        .group_by("Parent", maintain_order=True)
        .agg(pl.col("ID").unique(maintain_order=True).alias("Children"))
    )

    return all_nodes.join(children, left_on="ID", right_on="Parent", how="left").with_columns(
        Children=pl.col("Children").fill_null([])
    )


def get_full_hierarchy(gff_frame: pl.LazyFrame) -> pl.LazyFrame:
    """Generate Table 3 (Full Parent-Child Hierarchy) for a GFF LazyFrame.

    Columns produced:
        - `SequenceID`: Sequence identifier (null for implicit missing parents).
        - `FeatureType`: Feature type (null for implicit missing parents).
        - `ID`: Feature ID (or internal `_row_<index>` ID).
        - `Parent`: Immediate parent ID, if any.
        - `Children`: List of direct child IDs.
        - `Parents`: Ordered list of ancestor IDs from root ancestor to immediate parent.
        - `Siblings`: List of sibling IDs sharing the same non-null `Parent` (excluding self).

    Args:
        gff_frame: The LazyFrame of GFF data as provided by `get_gff_as_lazyframe()`.

    Returns:
        LazyFrame representing Table 3 (Hierarchy).
    """
    logger.info("Generating full GFF hierarchy table")
    pc = get_parent_child_relationships(gff_frame)

    parent_lookup = pc.select(
        pl.col("ID").alias("_curr"),
        pl.col("Parent").alias("_next"),
    ).unique(subset=["_curr"], maintain_order=True)

    hierarchy = pc.with_columns(
        _curr=pl.col("Parent"),
        Parents=pl.when(pl.col("Parent").is_not_null())
        .then(pl.concat_list(pl.col("Parent")))
        .otherwise(pl.lit([], dtype=pl.List(pl.String))),
    )

    for _ in range(MAX_HIERARCHY_DEPTH):
        hierarchy = (
            hierarchy.join(parent_lookup, on="_curr", how="left")
            .with_columns(
                _valid_next=pl.when(
                    pl.col("_next").is_not_null()
                    & ~pl.col("Parents").list.contains(pl.col("_next"))
                    & (pl.col("_next") != pl.col("ID"))
                )
                .then(pl.col("_next"))
                .otherwise(pl.lit(None, dtype=pl.String))
            )
            .with_columns(
                Parents=pl.when(pl.col("_valid_next").is_not_null())
                .then(pl.concat_list(pl.concat_list(pl.col("_valid_next")), pl.col("Parents")))
                .otherwise(pl.col("Parents")),
                _curr=pl.col("_valid_next"),
            )
            .drop("_next", "_valid_next")
        )

    hierarchy = hierarchy.drop("_curr")

    siblings_lookup = (
        pc.filter(pl.col("Parent").is_not_null())
        .group_by("Parent", maintain_order=True)
        .agg(pl.col("ID").unique(maintain_order=True).alias("_all_siblings"))
    )

    return (
        hierarchy.join(siblings_lookup, on="Parent", how="left")
        .with_columns(
            Siblings=pl.when(pl.col("Parent").is_not_null())
            .then(
                pl.col("_all_siblings")
                .fill_null([])
                .list.set_difference(pl.concat_list(pl.col("ID")))
            )
            .otherwise(pl.lit([], dtype=pl.List(pl.String)))
        )
        .drop("_all_siblings")
    )


def get_full_attribute_list(gff_frame: pl.LazyFrame) -> pl.LazyFrame:
    """Generate Table 4 (Full Attribute List) mapping attribute values and tags to feature IDs.

    Columns produced:
        - `Value`: Individual attribute value (comma-separated values are split).
        - `Tag`: Attribute tag name.
        - `IDs`: List of feature IDs carrying `(Tag, Value)`.

    Args:
        gff_frame: The LazyFrame of GFF data as provided by `get_gff_as_lazyframe()`.

    Returns:
        LazyFrame representing Table 4 (Full Attribute List).
    """
    logger.debug("Generating Table 4 (Full Attribute List)")
    return (
        generate_attributes_struct(gff_frame)
        .with_row_index("_row")
        .with_columns(
            ID=pl.coalesce(
                extract_attribute_values("ID").list.first(),
                pl.format("_row_{}", pl.col("_row")),
            )
        )
        .explode("att_keys", "att_vals", empty_as_null=False)
        .filter(pl.col("att_keys").is_not_null() & (pl.col("att_keys") != ""))
        .with_columns(att_vals=pl.col("att_vals").str.split(","))
        .explode("att_vals", empty_as_null=False)
        .group_by("att_vals", "att_keys", maintain_order=True)
        .agg(pl.col("ID").unique(maintain_order=True).alias("IDs"))
        .select(
            pl.col("att_vals").alias("Value"),
            pl.col("att_keys").alias("Tag"),
            pl.col("IDs"),
        )
    )


def ensure_mosh_tables(gff3_file: Path, *, force_regen: bool = False) -> dict[str, Path]:
    """Ensure all four DataMosher Parquet tables exist on disk for `gff3_file`.

    Writes `<gff3_file>.mosh.<table>.parquet` files on first run or when `force_regen=True`.

    Args:
        gff3_file: Path to the input GFF3 file.
        force_regen: If `True`, regenerate Parquet files even if they already exist.

    Returns:
        Dictionary mapping each table name in `MOSH_TABLES` to its Parquet `Path`.

    Raises:
        pydantic.ValidationError: If `gff3_file` does not exist.
    """
    validated = GffFileInput(gff_file=gff3_file)
    paths = {table: get_mosh_parquet_path(validated.gff_file, table) for table in MOSH_TABLES}

    if not force_regen and all(path.exists() for path in paths.values()):
        logger.info(f"Reusing existing cached mosh Parquet tables for {validated.gff_file}")
        return paths

    logger.info(f"Generating mosh Parquet tables for {validated.gff_file} (regen={force_regen})")
    unparsable_count = get_unparsable_rows(validated.gff_file).select(pl.len()).collect().item()
    if unparsable_count > 0:
        logger.warning(
            f"Encountered {unparsable_count} unparsable row(s) in {validated.gff_file}"
        )

    gff_lf = get_gff_as_lazyframe(validated.gff_file)
    builders: dict[str, pl.LazyFrame] = {
        "features": get_all_features_from_frame(gff_lf),
        "tags": get_all_tags_from_frame(gff_lf),
        "hierarchy": get_full_hierarchy(gff_lf),
        "attributes": get_full_attribute_list(gff_lf),
    }

    for table_name, table_lf in builders.items():
        out_path = paths[table_name]
        logger.info(f"Writing mosh table '{table_name}' to {out_path}")
        table_lf.collect().write_parquet(out_path)

    return paths


def load_mosh_tables(
    gff3_file: Path, *, force_regen: bool = False
) -> dict[str, pl.LazyFrame]:
    """Ensure cached Parquet tables exist and open each lazily via `pl.scan_parquet`.

    Args:
        gff3_file: Path to the input GFF3 file.
        force_regen: If `True`, force regeneration of cached Parquet files before scanning.

    Returns:
        Dictionary mapping table names (`features`, `tags`, `hierarchy`, `attributes`) to
        Polars `LazyFrame`s backed by Parquet files.
    """
    paths = ensure_mosh_tables(gff3_file, force_regen=force_regen)
    return {name: pl.scan_parquet(path) for name, path in paths.items()}
