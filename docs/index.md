# GFF Data Mosher

**GFF Data Mosher** (`gffmosh`) is a resilient extraction and querying tool for GFF/GFF3 files whose hierarchies, naming schemes, or formatting may be inconsistent across data sources.

Rather than rejecting non-standard or partially malformed GFF files, DataMosher parses features, tags, parent-child hierarchies, and attribute key-value pairs into four cached Parquet tables so you can summarize, search across hierarchy levels, and dereference external database identifiers efficiently.

## Key Capabilities

- **Summarize GFF3 Files**: Inspect row counts, distinct sequences and IDs, discontinuous-aware feature counts, observed feature hierarchies (e.g., `gene->mRNA->CDS,exon`), and attribute value examples.
- **Hierarchy-Aware Regex Search**: Match attribute values anywhere in a feature hierarchy (for example, matching a `Dbxref` on a `CDS` to extract the parent `gene` coordinates) and export results as CSV.
- **External Database Dereferencing**: Promote matching `Dbxref` entries (`<DB>:<ID>`) to the GFF3 `Name` attribute while preserving any pre-existing `Name` as `deref_name`.
- **Lazy Parquet Caching**: Automatically caches extracted tables as `<filename>.mosh.<table>.parquet` for fast repeated queries, with explicit cache regeneration via `gffmosh regen`.

## Next Steps

- Read the [Usage Guide](USAGE.md) for CLI and library examples.
- Browse the [API Reference](api.md) generated directly from Google-style docstrings.
