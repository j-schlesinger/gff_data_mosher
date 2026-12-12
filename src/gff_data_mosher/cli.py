"""CLI Handler for GFF Data Mosher."""

import io
from pathlib import Path
from typing import Any

import click
import polars as pl
from loguru import logger
from polars.selectors import empty

from gff_data_mosher.dbxderef import dereference_from_gff3_file
from gff_data_mosher.extract_gff import ensure_mosh_tables, load_mosh_tables
from gff_data_mosher.gff_writer import write_gff_from_polars
from gff_data_mosher.models import DbxDerefConfig, SearchReConfig, SummaryConfig

TrieDict = dict[str, Any]


def _render_trie_node(name: str, children: TrieDict) -> list[str]:
    """Render a feature-type hierarchy trie node into `A->B->C,D` strings.

    Args:
        name: Feature type name at the current node.
        children: Mapping of child feature type names to nested child tries.

    Returns:
        List of formatted hierarchy strings rooted at `name`.
    """
    if not children:
        return [name]

    leaf_children = sorted(k for k, v in children.items() if not v)
    branch_children = sorted(k for k, v in children.items() if v)

    rendered: list[str] = []
    if leaf_children:
        rendered.append(f"{name}->{','.join(leaf_children)}")
    for child_name in branch_children:
        for sub in _render_trie_node(child_name, children[child_name]):
            rendered.append(f"{name}->{sub}")
    return rendered


def format_hierarchies(hierarchy_df: pl.DataFrame) -> list[str]:
    """Build human-readable feature-type hierarchy descriptions from Table 3.

    Args:
        hierarchy_df: Collected Table 3 (`hierarchy`) DataFrame.

    Returns:
        Sorted list of hierarchy descriptions (e.g., `["gene->mRNA->CDS,exon"]`).
    """
    if hierarchy_df.is_empty():
        return []

    id_to_type: dict[str, str] = {}
    for row in hierarchy_df.select("ID", "FeatureType").iter_rows():
        fid, ftype = row
        id_to_type[str(fid)] = str(ftype) if ftype is not None else "<missing>"

    trie: TrieDict = {}
    for row in hierarchy_df.select("ID", "Parents").iter_rows():
        fid, parents = row
        ancestor_ids: list[str] = list(parents) if parents is not None else []
        path = [id_to_type.get(pid, "<missing>") for pid in ancestor_ids] + [
            id_to_type.get(str(fid), "<missing>")
        ]
        cursor = trie
        for step in path:
            cursor = cursor.setdefault(step, {})

    results: list[str] = []
    for root_name in sorted(trie.keys()):
        results.extend(_render_trie_node(root_name, trie[root_name]))
    return results


def build_summary_text(gff_file: Path, *, verbose: int = 0) -> str:
    """Build the text summary for a GFF3 file using its cached DataMosher tables.

    Args:
        gff_file: Path to the GFF3 file to summarize.
        verbose: Verbosity level (`0` for standard, `>=1` for verbose details).

    Returns:
        Multi-line summary report string.
    """
    tables = load_mosh_tables(gff_file)
    features_df = tables["features"].collect()
    tags_df = tables["tags"].collect()
    hierarchy_df = tables["hierarchy"].collect()

    real_features = features_df.filter(pl.col("FeatureType").is_not_null())
    missing_parents_count = features_df.height - real_features.height

    if real_features.is_empty():
        row_count = 0
        seq_list: list[str] = []
        explicit_id_count = 0
    else:
        row_count = real_features.select(pl.col("_file_rows").explode().n_unique()).item() or 0
        seq_list = (
            real_features.select(pl.col("SequenceID").drop_nulls().unique(maintain_order=True))
            .to_series()
            .to_list()
        )
        explicit_id_count = real_features.filter(~pl.col("ID").str.starts_with("_row_")).height

    feature_counts_df = real_features.group_by("FeatureType", maintain_order=True).agg(
        Count=pl.len()
    )
    feature_pairs = [f"{ftype}: {cnt}" for ftype, cnt in feature_counts_df.iter_rows()]

    hierarchies = format_hierarchies(hierarchy_df)

    max_examples = 10 if verbose >= 1 else 3
    tag_rollup = tags_df.group_by("Tag", maintain_order=True).agg(
        TotalCount=pl.col("Count").sum(),
        Examples=pl.col("ExampleValues").explode().drop_nulls().unique(maintain_order=True),
    )

    lines: list[str] = [
        f"File Summary ({gff_file.name}):",
        f"  Rows: {row_count}",
        f"  Sequence IDs: {len(seq_list)}",
        f"  IDs: {explicit_id_count}",
    ]
    if verbose >= 1 and seq_list:
        lines.append(f"  Sequences: {', '.join(seq_list)}")
    if missing_parents_count > 0:
        logger.warning(f"Detected {missing_parents_count} implicit missing parent ID(s)")
        if verbose >= 1:
            lines.append(f"  Implicit Missing Parents: {missing_parents_count}")

    lines.extend(
        [
            "",
            f"Features (Total Features: {real_features.height}):",
            f"  {', '.join(feature_pairs) if feature_pairs else 'None'}",
            "",
            "Hierarchies:",
            f"  {'; '.join(hierarchies) if hierarchies else 'None'}",
            "",
            "Attributes:",
        ]
    )

    if tag_rollup.is_empty():
        logger.warning("Tag rollup is empty for GFF")
        lines.append("  None")
    else:
        for tag, total_cnt, examples in tag_rollup.iter_rows():
            sample_str = ", ".join(list(examples)[:max_examples])
            if verbose >= 1:
                lines.append(f"  {tag} (count={total_cnt}): '{sample_str}'")
            else:
                lines.append(f"  {tag}: '{sample_str}'")

    if verbose >= 2 and not tags_df.is_empty():
        lines.append("")
        lines.append("Attribute Breakdown by Feature Type:")
        for tag, ftype, cnt, examples in tags_df.iter_rows():
            sample_str = ", ".join(list(examples)[:max_examples])
            lines.append(f"  {ftype}.{tag} ({cnt}): '{sample_str}'")

    return "\n".join(lines)


def execute_search_re(config: SearchReConfig) -> str:
    """Execute a hierarchy-aware regex attribute search and return CSV text.

    Args:
        config: Validated `SearchReConfig` specifying GFF path, regex, feature type, and flags.

    Returns:
        CSV-formatted string of matching target features.
    """
    tables = load_mosh_tables(config.gff_file)
    features_df = tables["features"]  # .collect()
    hierarchy_df = tables["hierarchy"]  # .collect()
    attributes_df = tables["attributes"]  # .collect()

    matched_tags = (
        attributes_df.filter(pl.col("Value").str.contains(config.match))
        .rename({"Tag": "Matched_Tag", "Value": "Matched_Value"})
        .explode("IDs")
        .rename({"IDs": "Tagged_ID"})
    )

    candidate_ids = (
        hierarchy_df.select("ID", "Parents")
        .with_columns(Parents=pl.col("Parents").list.concat(pl.col("ID")))
        .explode("Parents", empty_as_null=True)
        .rename({"Parents": "Parent"})
        .join(matched_tags, left_on="Parent", right_on="Tagged_ID", how="left")
        .group_by("ID")
        .agg(
            pl.col("Parent"),
            pl.col("Matched_Tag"),
            pl.col("Matched_Value"),
        )
        .filter(pl.col("Matched_Value").list.filter(pl.element().is_not_null()).list.len() > 0)
        .with_columns(
            Matched_Tag=pl.col("Matched_Tag").list.filter(pl.element().is_not_null()).list.first(),
            Matched_Value=pl.col("Matched_Value")
            .list.filter(pl.element().is_not_null())
            .list.first(),
        )
        .explode("Parent")
        .select("Parent", "Matched_Tag", "Matched_Value")
        .rename({"Parent": "ID"})
        .unique()
    )

    base_cols = [
        "SequenceID",
        "ID",
        "FeatureType",
        "FirstStart",
        "LastEnd",
        "Strand",
        "Phase",
        "Matched_Tag",
        "Matched_Value",
    ]
    target_df = (
        features_df.filter(pl.col("FeatureType") == config.feature)
        .join(candidate_ids, on="ID")
        .select(base_cols)
    )

    if (
        config.with_attributes
        and not target_df.first().collect().is_empty()
        and not attributes_df.first().collect().is_empty()
    ):
        logger.debug("Extracting attributes for reporting")
        long_attrs = (
            attributes_df.explode("IDs", empty_as_null=False)
            .rename({"IDs": "ID"})
            .filter(pl.col("Tag") != "ID")
            .join(target_df, on="ID", how="right")
            .group_by(base_cols + ["Tag"], maintain_order=True)
            .agg(pl.col("Value").str.join(",").alias("Value"))
        )
        tag_cols = (
            long_attrs.filter(pl.col("FeatureType") == config.feature)
            .select(pl.col("Tag").unique())
            .collect()["Tag"]
            .to_list()
        )
        if long_attrs.first().collect().is_empty():
            logger.error("Attributes table is empty")
            raise Exception("Unable to complete search with attributes: attributes table is empty")
        wide_attrs = long_attrs.pivot(
            on="Tag",
            index=base_cols,
            values="Value",
            aggregate_function="first",
            on_columns=tag_cols,
        )
        target_df = wide_attrs
    buffer = io.StringIO()

    target_df.sink_csv(buffer)
    return buffer.getvalue()


@click.group()
def main() -> None:
    """GFF Data Mosher CLI entry point (`gffmosh`)."""
    logger.info("Starting GFF Data Mosher CLI")


@click.command("summary")
@click.argument("gff_filename", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option(
    "-v",
    "--verbose",
    count=True,
    help="Increase summary verbosity (use -v or -vv for detailed breakdowns).",
)
def summary(gff_filename: Path, verbose: int) -> None:
    """Summarize the contents, feature counts, hierarchy, and attributes of a GFF file.

    The summary contains:
    - file length (rows, sequence IDs, and IDs)
    - list of distinct features including a number of total features
      - Example gene: 2000, mRNA: 1200, CDS: 8000
      - Discontinuous features are only counted once per ID
    - description of hierarchy/hierarchies seen (e.g. gene->mRNA->CDS,exon)
    - summary of attributes seen, with values examples for each different attribute
      - For example ID: 'XP_105221.3, At1G201552, mRNA1'

    Args:
        gff_filename: Path to the GFF file to summarize.
        verbose: Verbosity count (`0`, `1`, `2+`).

    Raises:
        click.ClickException: If summarization fails.
    """
    logger.info(f"Summarizing GFF file: {gff_filename}, verbose={verbose}")
    try:
        config = SummaryConfig(gff_file=gff_filename, verbose=verbose)
        report = build_summary_text(config.gff_file, verbose=config.verbose)
        click.echo(report)
    except Exception as err:
        logger.error(f"Failed to summarize GFF file: {err}")
        raise click.ClickException(str(err)) from err


@click.command("search_re")
@click.option(
    "-m",
    "--match",
    "match_pattern",
    required=True,
    help="Regular expression pattern to match against GFF attribute values.",
)
@click.option(
    "-f",
    "--feature",
    required=True,
    help="Target feature type to extract (e.g. gene, mRNA, CDS).",
)
@click.option(
    "-w",
    "--with_attributes",
    "--with-attributes",
    "with_attributes",
    is_flag=True,
    help="Include a column for each attribute tag in the CSV output.",
)
@click.argument("gff_filename", type=click.Path(exists=True, dir_okay=False, path_type=Path))
def search_re(
    match_pattern: str,
    feature: str,
    with_attributes: bool,
    gff_filename: Path,
) -> None:
    """Search GFF attribute values by regex and output matching features as CSV.

    Traverses the parsed GFF hierarchy so matching an attribute on a descendant (such as a
    `CDS` `Dbxref`) can extract its ancestor feature (such as the `gene`), or vice versa.

    Args:
        match_pattern: Regular expression pattern to match.
        feature: Feature type to extract into CSV rows.
        with_attributes: Whether to include columns for each attribute tag.
        gff_filename: Path to the GFF file to search.

    Raises:
        click.ClickException: If regex validation or searching fails.
    """
    logger.info(f"Searching {gff_filename} for pattern {match_pattern!r} in feature '{feature}'")
    try:
        config = SearchReConfig(
            gff_file=gff_filename,
            match=match_pattern,
            feature=feature,
            with_attributes=with_attributes,
        )
        csv_output = execute_search_re(config)
        click.echo(csv_output, nl=False)
    except Exception as err:
        logger.error(f"Failed to search GFF file: {err}")
        raise click.ClickException(str(err)) from err


@click.command("dbxderef")
@click.option(
    "-d",
    "--db",
    required=True,
    help="Database abbreviation prefix in Dbxref (e.g. Phytometrics, FaveDB).",
)
@click.argument("gff_filename", type=click.Path(exists=True, dir_okay=False, path_type=Path))
def dbxderef(db: str, gff_filename: Path) -> None:
    """Dereference external `Dbxref` identifiers into `Name` and output GFF3.

    Extracts `<db>:<id>` values from `Dbxref` into `Name=<id>`. Any pre-existing `Name`
    tag on a dereferenced row is preserved under `deref_name`.

    Args:
        db: Database abbreviation as described by Gene Ontology.
        gff_filename: Path to the input GFF3 file.

    Raises:
        click.ClickException: If dereferencing or GFF3 serialization fails.
    """
    logger.info(f"Dereferencing {gff_filename} using database '{db}'")
    try:
        config = DbxDerefConfig(gff_file=gff_filename, db=db)
        df = dereference_from_gff3_file(config.gff_file, config.db)
        buffer = io.StringIO()
        write_gff_from_polars(df, buffer, include_header=True)
        click.echo(buffer.getvalue(), nl=False)
    except Exception as err:
        logger.error(f"Failed to dereference GFF file: {err}")
        raise click.ClickException(str(err)) from err


@click.command("regen")
@click.argument("gff_filename", type=click.Path(exists=True, dir_okay=False, path_type=Path))
def regen(gff_filename: Path) -> None:
    """Regenerate cached `.mosh.<table>.parquet` files for a modified GFF3 file.

    Args:
        gff_filename: Path to the GFF3 file whose cached tables should be rebuilt.

    Raises:
        click.ClickException: If table regeneration fails.
    """
    logger.info(f"Regenerating cached mosh tables for {gff_filename}")
    try:
        paths = ensure_mosh_tables(gff_filename, force_regen=True)
        click.echo(f"Regenerated {len(paths)} mosh tables for {gff_filename}")
    except Exception as err:
        logger.error(f"Failed to regenerate mosh tables: {err}")
        raise click.ClickException(str(err)) from err


main.add_command(summary)
main.add_command(search_re)
main.add_command(dbxderef)
main.add_command(regen)
