# Usage Guide: GFF Data Mosher

GFF Data Mosher provides the `gffmosh` command-line interface (also runnable via `python -m gff_data_mosher`) to inspect, query, and transform messy GFF/GFF3 files.

## Installation

Install the project and its dependencies using `uv`:

```bash
uv sync --all-groups
uv run gffmosh --help
```

## CLI Commands

### 1. Summarize a GFF File (`summary`)

Generate a text overview of a GFF3 file, including:

- File length (total rows, distinct sequence IDs, and explicit feature IDs)
- Total and per-type feature counts (discontinuous features sharing an `ID` are counted once)
- Observed feature-type hierarchies (e.g., `gene->mRNA->CDS,exon`)
- Attribute tags with example values

```bash
# Standard summary
gffmosh summary example.gff

# Verbose / very verbose summary (-v or -vv)
gffmosh summary -vv example.gff
```

### 2. Hierarchy-Aware Regex Search (`search_re`)

Search attribute values using a regular expression and extract target features of a specified feature type as CSV. Because `gffmosh` traverses the full GFF hierarchy, matching an attribute on a lower-level feature (such as a `Dbxref` on a `CDS`) can extract the corresponding ancestor `gene` (or vice versa).

```bash
# Extract matching genes as CSV, including one column per attribute tag
gffmosh search_re --match "Yg\dD.*" --feature gene --with_attributes example.gff > matching_genes.csv

# Without extra attribute columns
gffmosh search_re --match "FaveDB:\d+" --feature gene example.gff > matching_genes.csv
```

Both `--with_attributes` and `--with-attributes` are accepted.

### 3. Dereference External Database Identifiers (`dbxderef`)

Extract identifiers for a given database prefix from `Dbxref` (`<DB>:<ID>`) into the GFF3 `Name` tag and write valid GFF3 to standard output. If a dereferenced row already has a `Name` attribute, the previous value is preserved under `deref_name`.

```bash
gffmosh dbxderef --db Phytometrics example.gff > example_deref.gff
```

### 4. Regenerate Cached Parquet Tables (`regen`)

On the first query against `example.gff`, DataMosher caches four Parquet files alongside the input file:

- `example.gff.mosh.features.parquet`
- `example.gff.mosh.tags.parquet`
- `example.gff.mosh.hierarchy.parquet`
- `example.gff.mosh.attributes.parquet`

Cached tables are reused automatically on subsequent runs. If the underlying GFF3 file is modified, rebuild the Parquet cache with:

```bash
gffmosh regen example.gff
```

## Building the Documentation

The documentation site uses **MkDocs** with **Material for MkDocs** and **mkdocstrings** configured for Google-style Python docstrings:

```bash
# Build static HTML documentation into ./site (strict mode fails on warnings)
uv run --group docs mkdocs build --strict

# Serve live-reloading documentation locally
uv run --group docs mkdocs serve
```

## Troubleshooting

- **File Not Found / Validation Errors**: Inputs are validated at runtime with Pydantic (`FilePath`, non-empty arguments, and valid regular expressions). Verify paths and regex syntax if a command exits with an error.
- **Malformed or Partial GFF Data**: Rows with `.` coordinates or missing parent definitions are handled resiliently; missing parents are represented with null metadata, and completely unparsable trailing lines can be inspected via `gff_data_mosher.extract_gff.get_unparsable_rows`.
- **Logging**: Operational logs are emitted via `loguru` to `stderr`, keeping `stdout` clean for CSV and GFF3 redirection (`>`).
