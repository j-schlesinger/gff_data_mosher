# GFF Data Mosher

**WARNING: AI-GENERATED CODE.**

If you have used [GenomeTools](https://genometools.org/tools/gt_gff3.html),
[BCBio-GFF](https://pypi.org/project/bcbio-gff/), and
[GFFUtils](https://pypi.org/project/gffutils/) and you still need something
*more*, this is your last resort to brute force your GFF data.
The GFF format is incredibly useful for describing features in a sequence,
but the data structure is fairly loose and not enforced in the file structure.
This is great for quickly getting data out and having something that is
"easy" to parse in the normal path, but when things get hairy they spiral out
of control really fast.

## FAQ

### Why does this exist?

The names of features are not uniform, and features can have different names
given their context.
Not just context in a sequence, but academic context or cultural context.
This is generally not an issue, but when processing many GFF files
automatically, it can become difficult to determine what the "right" name is.
This tool was birthed in the environment to serve that need.

### What is "moshing"?

Moshing is a form of dance where people shove into each other in a "mosh pit."
It is chaotic and often violent.
Data moshing originally referred to a process of editing video files in a way
that completely disrespects the format standards to produce intentionally
glitchy effects.
I'm extending this disrespect of the format standards to this tool as well.

GFF Data Mosher looks at the GFF data and tries to parse the hierarchy,
metadata, and attributes into a single data structure.
This structure allows you to search through the GFF file with less determined
parameters, such as finding a gene by the name of a CDS, or finding all rows
with specific attributes set.

### When would this be useful?

It can be especially useful in finding the specific hierarchy and attributes
exposed in a single GFF file.
For example, if I know I have a gene labeled Yg7D3ce081167-2 but I don't know
how that is represented in the GFF file I *could* grep the file for that exact
string, but if I could see *how* that is represented in the GFF file data it
would do me a lot of good.

Say I find it in the `Dbxref=FaveDB:` attribute of the CDS, but I want the gene
location and strand information for parsing (rather than just the CDS). I can
extract the *gene* information based on the attributes of a lower hierarchy
element without issue.

## Detailed Description

GFF DataMosher can be used to

- query GFF files based on criteria
- summarize GFF hierarchy and attributes
- generate mappings between GFF3 ID values and other identifiers

### GFF/GTF/GFF3

Gene Feature Format data types (heretofore just called GFF) specify regions of
a sequence (usually genomic) in a way that allows for a simple hierarchy.
For example, a **gene** may have one **mRNA** which may have **CDS** and
**exon** records as well.

There are other criteria, but here are the 3 main points:

- Any record with a child must have an **ID** attribute, and children must have
a **parent** attribute that references it.
- An ID must be unique to a **feature** (but not a row)
- A row must refer to a contiguous region of the sequence

#### Attributes

Each GFF row has an **attributes** column which is a *tag-value* pair list.
Almost all tags can have multiple values.

### Other Tools

Before you go moshing, it is highly recommended you use established tools first
as they are well-established and designed with biological needs in mind.
The first, and possibly most powerful is
[GenomeTools](https://genometools.org/tools/gt_gff3.html) which has a wide
selection of GFF utilities to validate, convert, and select data from GFFs.

Secondly, if you are trying to ingest GFF data into your application, use a
library with a biological focus first.
There is no room in data moshing for validating CDS phase or strand info.

### Data Validation

Each column of a GFF file has a data type and valid/invalid values.
DataMosher cares not for these things.
It *assumes* the GFF file is valid and has the capacity to note when something
is not valid.

For example: every **parent** needs to be represented elsewhere with a valid
**ID** value, but DataMosher just assumes the row exists with null values
everywhere else.

If the GFF3 file is *completely* unparsable beyond a certain point (e.g. it is
an MP3 file after a certain row) then DataMosher will just put that in an
"unparsable rows" table you can manage separately.

### Data Extraction

The goal of DataMosher is to be used as an extraction tool, first and foremost.
To that end, the first thing that DataMosher does is creates a more
mosh-fiendly version of the same data.

#### Table 1: features

This has the following columns:

- ID (uses internal, hidden ID if not present in GFF)
- sequence
- feature type
- first start
- last stop
- regions (list of `[uint32,2]` arrays)
- strand (optional)
- phase (optional)
- file rows (hidden)

#### Table 2: Tag Summary

This has the following columns:

- Tag
- feature type
- count
- example values (up to 10)

#### Table 3: Parent-Child Relationships

This table describes the hierarchy but also has a full list of the hierarchy

- ID (internal ID if necessary)
- Parent ID
- list of direct descendants
- ordered list of parents
- list of siblings

#### Table 4: Full Attribute list

This table simply extracts all attribute tags and values to make them searchable:

- Value
- Tag
- List of IDs

## Example Uses

### Example 1: Summarize GFF files

Get a very verbose summary of the GFF file.

```bash
gffmosh summary -vv example.gff
```

This will return a text summary of the GFF3 file, describing:

- file length
- number of total features
- list of distinct features
- description of hierarchy/hierarchies seen (e.g. gene->mRNA->CDS,exon)
- summary of attributes seen, with values examples for each different attribute

### Example 2: Find Values matching a Regex

If you know what a value looks like, but don't know where it is, then this can
give you a better idea of where that value has been mapped in the file:

```bash
gffmosh search_re --match "Yg\dD.*" --feature gene --with_attributes example.gff > matching_genes.csv
```

The output is a CSV with the sequence, gene ID, a column for each attribute
(because of `--with-attributes`) and feature location information.

### Example 3: Dereference a DB external Name

The following will extract the given Dbxref value for each row as the **Name**
tag.
If there is already a name, it is moved to the **deref_name** tag.

```bash
gffmosh dbxderef --db Phytometrics example.gff > example_deref.gff
```

## Storage Considerations

Data moshing can take up a significant amount of storage, so the generated
tables are stored as `$filename.gff.mosh.$table.parquet` and are pulled into
memory only when needed.

These files can, collectively, be about 4x the size that of the original gff3
file.

### WARNING: No Regeneration

There is no metadata about generation of the tables, and they are only
generated on the first run with a specific GFF3 file.

If the file is modified, you will need to run `gffmosh regen example.gff` for
your gff file.
