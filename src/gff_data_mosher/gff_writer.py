"""Write GFF3 output from Polars DataFrames or LazyFrames."""

import typing
from pathlib import Path

import polars as pl
from loguru import logger

PASCAL_COLUMNS: tuple[str, ...] = (
    "SequenceID",
    "Source",
    "FeatureType",
    "Start",
    "End",
    "Score",
    "Strand",
    "Phase",
    "Attributes",
)

LOWER_COLUMNS: tuple[str, ...] = (
    "seqid",
    "source",
    "type",
    "start",
    "end",
    "score",
    "strand",
    "phase",
    "attributes",
)


def _resolve_column_mapping(columns: list[str]) -> tuple[str, ...]:
    """Resolve whether a DataFrame uses PascalCase or lowercase GFF3 column names.

    Args:
        columns: Column names present on the DataFrame.

    Returns:
        Ordered 9-tuple of column names corresponding to the 9 GFF3 fields.

    Raises:
        ValueError: If neither supported GFF3 column schema is present.
    """
    col_set = set(columns)
    if set(PASCAL_COLUMNS).issubset(col_set):
        return PASCAL_COLUMNS
    if set(LOWER_COLUMNS).issubset(col_set):
        return LOWER_COLUMNS
    missing = sorted(set(PASCAL_COLUMNS) - col_set)
    msg = f"Missing required GFF columns: {missing}"
    raise ValueError(msg)


def _format_gff_field(value: object) -> str:
    """Format a single GFF3 cell value, replacing `None` or empty strings with `.`.

    Args:
        value: Cell value from a Polars row.

    Returns:
        GFF3-compliant string representation of the field.
    """
    if value is None or value == "":
        return "."
    return str(value)


def write_gff_from_polars(
    df: pl.DataFrame,
    output: typing.TextIO,
    *,
    include_header: bool = False,
) -> None:
    """Write a Polars DataFrame to a GFF3-formatted output stream.

    Supports both `extract_gff` PascalCase column names (`SequenceID`, `Source`,
    `FeatureType`, `Start`, `End`, `Score`, `Strand`, `Phase`, `Attributes`) and lowercase
    column names (`seqid`, `source`, `type`, `start`, `end`, `score`, `strand`, `phase`,
    `attributes`).

    Args:
        df: Polars DataFrame containing the 9 GFF3 columns.
        output: Text stream to receive the GFF3 output.
        include_header: Whether to emit the `##gff-version 3` pragma line first.

    Raises:
        ValueError: If `df` does not contain the required GFF3 columns.
    """
    logger.info(f"Writing {df.height} GFF3 row(s) to output stream")
    try:
        ordered_cols = _resolve_column_mapping(df.columns)
        logger.debug(f"Formatting GFF3 output using columns {ordered_cols}")
        if include_header:
            output.write("##gff-version 3\n")
        projected = df.select(ordered_cols)
        for row in projected.iter_rows():
            fields = "\t".join(_format_gff_field(val) for val in row)
            output.write(f"{fields}\n")
        logger.debug("Successfully wrote GFF3 lines")
    except Exception as err:
        logger.error(f"Failed to write GFF data: {err}")
        raise


def write_gff(
    frame: pl.DataFrame | pl.LazyFrame,
    output: typing.TextIO | Path,
    *,
    include_header: bool = True,
) -> None:
    """Write a Polars DataFrame or LazyFrame to a GFF3 file path or text stream.

    Args:
        frame: Polars `DataFrame` or `LazyFrame` containing the 9 GFF3 columns.
        output: Destination `Path` or writable `TextIO` stream.
        include_header: Whether to prepend the `##gff-version 3` header line.

    Raises:
        ValueError: If `frame` lacks required GFF3 columns.
    """
    df = frame.collect() if isinstance(frame, pl.LazyFrame) else frame
    if isinstance(output, Path):
        logger.info(f"Writing GFF3 file to path: {output}")
        with output.open("w", encoding="utf-8") as handle:
            write_gff_from_polars(df, handle, include_header=include_header)
    else:
        write_gff_from_polars(df, output, include_header=include_header)
