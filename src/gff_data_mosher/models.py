"""Pydantic runtime validation models for GFF Data Mosher inputs."""

import re

from pydantic import BaseModel, Field, FilePath, field_validator


class GffFileInput(BaseModel):
    """Validated path input for reading a GFF3 file.

    Attributes:
        gff_file: Existing filesystem path to a GFF/GFF3 file.
    """

    gff_file: FilePath


class SummaryConfig(BaseModel):
    """Validated configuration for summarizing a GFF3 file.

    Attributes:
        gff_file: Existing filesystem path to the GFF3 file to summarize.
        verbose: Verbosity level (`0` for standard, `>=1` for verbose details).
    """

    gff_file: FilePath
    verbose: int = Field(default=0, ge=0)


class SearchReConfig(BaseModel):
    """Validated configuration for regex searching across GFF attributes and hierarchy.

    Attributes:
        gff_file: Existing filesystem path to the GFF3 file to search.
        match: Regular expression pattern to match against attribute values.
        feature: Target feature type (e.g., `gene`, `mRNA`, `CDS`) to extract.
        with_attributes: Whether to include one column per attribute tag in the CSV output.
    """

    gff_file: FilePath
    match: str = Field(min_length=1)
    feature: str = Field(min_length=1)
    with_attributes: bool = False

    @field_validator("match")
    @classmethod
    def validate_regex(cls, value: str) -> str:
        """Validate that `match` is a syntactically valid regular expression.

        Args:
            value: Candidate regular expression pattern string.

        Returns:
            The validated regular expression string.

        Raises:
            ValueError: If `value` cannot be compiled as a regular expression.
        """
        try:
            re.compile(value)
        except re.error as err:
            msg = f"Invalid regular expression {value!r}: {err}"
            raise ValueError(msg) from err
        return value


class DbxDerefConfig(BaseModel):
    """Validated configuration for dereferencing a `Dbxref` identifier into `Name`.

    Attributes:
        gff_file: Existing filesystem path to the input GFF3 file.
        db: Database abbreviation prefix (e.g., `Phytometrics`, `FaveDB`).
    """

    gff_file: FilePath
    db: str = Field(min_length=1)
