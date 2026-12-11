"""Dereference Dbxref attribute identifiers into the GFF3 Name attribute."""

from pathlib import Path

import polars as pl
from loguru import logger

from gff_data_mosher.extract_gff import (
    extract_attribute_values,
    generate_attributes_struct,
    get_gff_as_lazyframe,
)
from gff_data_mosher.models import DbxDerefConfig


def dereference_from_gff3_file(gff3_filename: Path, database: str) -> pl.LazyFrame:
    """Dereference `Dbxref` identifiers matching `database` into the `Name` attribute.

    For every row containing a `Dbxref` value starting with `<database>:`:
        - Extracts the database identifier following `<database>:` as the new `Name` tag.
        - Moves any pre-existing `Name` tag on that row to `deref_name`.
    Rows without a matching `Dbxref` value retain their original `Attributes`.

    Args:
        gff3_filename: Path to the input GFF3 file.
        database: Database abbreviation prefix (e.g., `Phytometrics`, `FaveDB`).

    Returns:
        Polars `LazyFrame` of GFF3 rows with updated `Attributes`.

    Raises:
        pydantic.ValidationError: If `gff3_filename` does not exist or `database` is empty.
    """
    logger.info(f"Dereferencing Dbxref '{database}' from {gff3_filename}")
    try:
        config = DbxDerefConfig(gff_file=gff3_filename, db=database)
        db_prefix = f"{config.db.rstrip(':')}:"
        logger.debug(f"Applying Dbxref prefix '{db_prefix}' transformation")

        frame = generate_attributes_struct(get_gff_as_lazyframe(config.gff_file))
        return (
            frame.with_columns(
                _att_pairs=pl.col("Attributes")
                .fill_null("")
                .str.extract_all(r"[^;=\s]+=[^;]*"),
                _dbxref_id=extract_attribute_values("Dbxref", split_commas=True)
                .list.eval(
                    pl.when(pl.element().str.starts_with(db_prefix)).then(
                        pl.element().str.strip_prefix(db_prefix)
                    )
                )
                .list.drop_nulls()
                .list.first(),
            )
            .with_columns(
                _renamed_pairs=pl.col("_att_pairs").list.eval(
                    pl.when(pl.element().str.starts_with("Name="))
                    .then(pl.element().str.replace(r"^Name=", "deref_name="))
                    .otherwise(pl.element())
                )
            )
            .with_columns(
                Attributes=pl.when(pl.col("_dbxref_id").is_not_null())
                .then(
                    pl.concat_list(
                        pl.col("_renamed_pairs"),
                        pl.concat_list(pl.format("Name={}", pl.col("_dbxref_id"))),
                    ).list.join(";")
                )
                .otherwise(pl.col("Attributes"))
            )
            .drop("_att_pairs", "_dbxref_id", "_renamed_pairs")
        )
    except Exception as err:
        logger.error(f"Failed to dereference Dbxref '{database}' in {gff3_filename}: {err}")
        raise
