# GFF/GTF Parsing

| Field | Value |
|-------|-------|
| Algorithm Group | FileIO |
| Test Unit ID | PARSE-GFF-001 |
| Related Projects | N/A |
| Implementation Status | Implemented |
| Last Reviewed | 2026-12-23 |

## 1. Overview

GFF parsing reads tab-delimited genome annotation records in GFF3, GTF, and legacy GFF2-style layouts.[1][2][3][4] In this repository, `GffParser` parses annotation rows from strings, files, and readers; filters records by type, sequence, and region; builds simplified gene models; writes records back out; extracts reference subsequences; and merges overlapping features. `Auto` mode takes the dialect from `##gff-version` and, without one, from the column-9 syntax (section 5.2). Whole documents (directives, `##FASTA`) are read by `ParseDocument`.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

GFF and GTF are nine-column annotation formats used to describe genes, transcripts, exons, CDS features, and related genome annotations.[1][2][4] Coordinates are 1-based and fully closed, so a feature spans both `start` and `end`.[1][2] Column 9 stores attributes, but the encoding differs between GFF3 (`key=value`) and GTF (`key "value"`).[1][4]

### 2.2 Core Model

The shared nine-column row layout is:[1][2][4]

```text
seqid  source  type  start  end  score  strand  phase  attributes
```

Column definitions preserved from the current document are:

| Column | Name | Type | Description |
|--------|------|------|-------------|
| 1 | `seqid` | string | Chromosome or scaffold identifier |
| 2 | `source` | string | Generating program or database |
| 3 | `type` | string | Feature type such as `gene`, `mRNA`, `exon`, or `CDS` |
| 4 | `start` | int | 1-based start position |
| 5 | `end` | int | 1-based end position, inclusive |
| 6 | `score` | float? | Confidence score, or `.` when undefined |
| 7 | `strand` | char | `+`, `-`, `.`, or `?` |
| 8 | `phase` | int? | `0`, `1`, `2`, or `.` |
| 9 | `attributes` | dict | Key-value attributes |

Attribute encodings preserved from the current document are:

| Format | Syntax | Example |
|--------|--------|---------|
| GFF3 | `key=value;key=value` | `ID=gene00001;Name=EDEN;Parent=transcript001` |
| GTF | `key "value"; key "value";` | `gene_id "ENSG00001"; gene_name "TestGene";` |

Reserved-character encodings from the current document are:[1]

| Character | Encoding |
|-----------|----------|
| Tab | `%09` |
| Newline | `%0A` |
| Carriage Return | `%0D` |
| `%` | `%25` |
| `;` | `%3B` |
| `=` | `%3D` |
| `&` | `%26` |
| `,` | `%2C` |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | GFF/GTF coordinates are 1-based and fully closed | Format specifications define inclusive coordinates.[1][2][4] |
| INV-02 | `start <= end` for valid features | The formats represent closed intervals.[1][2] |
| INV-03 | `phase` is meaningful for CDS and is one of `0`, `1`, `2`, or `.` | Phase semantics are part of the column-8 definition.[1][4] |
| INV-04 | Reserved characters in GFF3 attributes are percent-encoded | GFF3 attribute escaping follows the specification's URL-escape model.[1] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `filePath` | `string` | required | Path passed to `ParseFile(...)` | A missing file throws `FileNotFoundException` / `DirectoryNotFoundException`; an empty path throws `ArgumentException` |
| `content` | `string` | required | GFF or GTF text passed to `Parse(...)` | Null or empty input yields no records |
| `reader` | `TextReader` | required | Reader passed to `Parse(...)` | Parsed line by line |
| `format` | `GffParser.GffFormat` | `Auto` | Selected annotation dialect | An explicit value is never overridden by the file; `Auto` see 5.2 |
| `records` | `IEnumerable<GffRecord>` | required | Parsed records used by filter, model, and merge helpers | Enumeration may be materialized internally |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Seqid` | `string` | Sequence or chromosome identifier |
| `Source` | `string` | Source column |
| `Type` | `string` | Feature type |
| `Start` / `End` | `int` | 1-based inclusive coordinates |
| `Score` | `double?` | Optional numeric score |
| `Strand` | `char` | Strand symbol |
| `Phase` | `int?` | Optional CDS phase |
| `Attributes` | `IReadOnlyDictionary<string, string>` | Parsed attributes |
| `GeneModel` | `GeneModel` | Aggregated gene, transcript, exon, CDS, and UTR collections |

### 3.3 Preconditions and Validation

The parser skips blank lines, `##` directives, and `#` comment lines. **GFF3 (default / `##gff-version 3`, B11 F70):** a data line is accepted only when it satisfies the spec's column rules (the rule set of `gt gff3validator`): exactly nine tab-separated columns; `start`/`end` positive integers with `start <= end`; score `.` or a float (culture-invariant); strand one of `+ - . ?`; phase `.` or one of `0 1 2`; column 9 `.`/empty or `;`-separated `tag=value` pairs with non-empty tag and value and no repeated tag. A rejected line is skipped (parser-wide convention: one bad line never aborts the parse). `##FASTA` or a line starting with `>` ends the feature section. A `.` score/phase becomes `null`. See `GffParser.TryParseGff3Line` and section 5.4.

**GTF 2.2 / GFF2 (B20 F32/F33):** columns 1-3 are literal (no percent decoding); `start`/`end` positive integers with `start <= end`; score `.` or a float; strand `+ - .`; frame `.` or `0 1 2`; at least 8 columns (column 9 optional). Column 9 is `;`-separated `tag value [value...]`; double-quoted text may contain `;` and `#`; `#` outside quotes starts a comment; a repeated tag appends values; a `tag=value` token is read as a percent-decoded pair. Tags are matched case-insensitively.

## 4. Algorithm

### 4.1 High-Level Steps

1. Read the input line by line.
2. Skip blank lines and comments.
3. In `Auto` mode, take the dialect from `##gff-version`, else from the first column 9 that shows one.
4. Split each data row on tabs and parse columns 1 through 8.
5. Parse attributes according to the resolved format.
6. Yield `GffRecord` values and expose filtering, gene-model, writing, extraction, and merge helpers.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

The repository uses these attribute-parsing rules:

| Format | Parsing rule |
|--------|--------------|
| GFF3 | Split on `;`, then split each part on the first `=`; the value is split on the unescaped `,` into a list and every tag and value is percent-decoded (values are NOT trimmed, tags are); a token without `=`, an empty tag/value or a repeated tag rejects the line |
| GTF / GFF2 | Quote-aware tokeniser: `;` ends an attribute, whitespace separates tag and values, `"..."` is one value, `#` outside quotes ends the line (as BioPerl `Bio::Tools::GFF`) |

**Gene models.** GFF3: the `ID`/`Parent` graph with case-sensitive IDs. Gene-level types are `gene`, `ncRNA_gene`, `protein_coding_gene`, `pseudogene`, `transposable_element_gene`; a direct child is a transcript when its type is an SO transcript type or it has children; exons, CDS and UTRs come from all descendants (an exon with two transcript parents is listed once per transcript). Each `ID` is expanded once and no walk recurses, so arbitrarily deep or shared `Parent` graphs (also in the GTF writer's identifier derivation) cost linear time plus the size of the output; a feature below a shared ancestor is listed once per direct parent, not once per path (F99). GTF (`gene_id`, no `ID`/`Parent`): grouped by sequence and `gene_id`/`transcript_id`, missing gene and transcript lines inferred with the extent of their features (as gffutils does).

**Merge.** `bedtools merge` clustering (shared with `BedParser`), per sequence ID (ordinal), optional `maxDistance` (`-d`) and `strandSpecific` (`-s`). A merged feature keeps only what all members share (source else `.`, type else `region`, strand else `.`, identical attributes).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `Parse` / `ParseFile` | `O(n)` | `O(n)` | Linear scan over annotation rows |
| `FilterByType` / `FilterByRegion` | `O(n)` | `O(m)` | `m` = number of matches |
| `BuildGeneModels` | `O(n)` | `O(n)` | Internal indexing by `ID` and `Parent` |
| `MergeOverlapping` | `O(n log n)` | `O(n)` | Dominated by sorting |

## 5. Implementation Notes

### 5.0 Compressed input

A file that starts with the gzip magic is decompressed (as zlib `gzopen` and htslib). A truncated or corrupt one is
an `InvalidDataException`, never a shorter result; a BGZF file must end with its end-of-file marker block
(see [VCF_Parsing.md](VCF_Parsing.md) 5.4). A pipe, FIFO or `/dev/stdin` is read like a file (same section).

### 5.1 Location and Entry Points

**Implementation location:** [GffParser.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/GffParser.cs)

- `GffParser.ParseFile(string, GffFormat)`, `Parse(string, GffFormat)`, and `Parse(TextReader, GffFormat)`: Parse GFF, GTF, or GFF2-like records.
- `GffParser.FilterByType(...)`, `FilterBySeqid(...)`, `FilterByRegion(...)`, `GetGenes(...)`, `GetExons(...)`, `GetCDS(...)`: Filtering helpers.
- `GffParser.BuildGeneModels(...)`, `GetAttribute(...)`, `GetGeneName(...)`: Hierarchy and attribute helpers.
- `GffParser.TryParseGff3Line(string, out GffRecord)`, `ParseGff3(IEnumerable<string>)`, `DecodeGff3Field(...)`: the public spec-complete GFF3 line parser (B11 F70). `GffRecord.AttributeValues` carries the per-tag value lists.
- `GffParser.FormatGff3Line(GffRecord)` / `FormatGff3Line(seqid, source, type, start, end, score, strand, phase, attributes)`, `EncodeGff3Field(...)`, `EncodeGff3Seqid(...)`: the public GFF3 encoder (throws `ArgumentException` for a field with no GFF3 representation). `GenomeAnnotator.ParseGff3` / `ToGff3` are thin adapters over these.
- `GffParser.CalculateStatistics(...)`, `WriteToStream(...)`, `WriteToFile(...)`: Statistics and output helpers.
- `GffParser.ExtractSequence(...)`, `MergeOverlapping(...)`: Sequence extraction and interval merge helpers.

Indexed region queries on BGZF-compressed GFF files with a tabix or CSI index return the raw lines through
`TabixReader` (see [VCF_Parsing.md](VCF_Parsing.md) 5.4).

### 5.2 Current Behavior

`Auto`: `##gff-version 3*` selects GFF3, `##gff-version 2*` GFF2. Without the directive, the first feature line with a non-empty, non-`.` column 9 decides: a leading `tag=` is GFF3; otherwise `gene_id`/`transcript_id` means GTF, anything else GFF2. Until then lines are read as GFF3. GFF3 requires nine columns (`TryParseGff3Line`). `FilterBySeqid`/`FilterByRegion` compare sequence IDs exactly; an inverted region throws. `ExtractSequence` clips to the reference, reverse-complements `-` features with the IUPAC complement keeping case (`bedtools getfasta -s`), and has a `circular` overload.

**Writing.** GFF3/`Auto`: `##gff-version 3`, spec encoding. GTF: `gene_id` and `transcript_id` first, quoted values, repeated tag per value; identifiers per section 5.2.2. GFF2: `##gff-version 2`, `tag "v1" "v2";`. GTF/GFF2 have no escaping, so a value containing a quote, tab or newline throws; strand `?` is written `.`.

**Documents.** `ParseDocument` returns version, `##sequence-region`s, other directives, records and the `##FASTA` sequences (read by `FastaParser`, IUPAC nucleotide by default, `Protein` selectable); `WriteDocument` writes them back. `SequenceIO.ParseGff`/`ToGff` delegate to `GffParser`.

### 5.2.1 Behaviour changes in B11 F70 (owner-authorised B20 work package)

| Before | Now (GFF3 mode) | Source |
|--------|-----------------|--------|
| 8- and 10-column lines accepted (`ID=c<TAB>ID=evil` gave `ID=c`) | rejected | spec: nine columns; gt |
| start/end any integer, start > end accepted | start >= 1 and start <= end | spec |
| invalid score became `null` | line rejected | spec / gt |
| strand = first char of anything, phase any int | strand in `+ - . ?`, phase in `0 1 2 .` | spec |
| phase parsed with the current culture | invariant | - |
| attribute values trimmed, repeated tag last-wins, bad token dropped | values verbatim, repeated tag / bad token / empty value rejects the line | spec "unescaped spaces are allowed", gt, gffutils |
| `Parent=a,b` one string | `AttributeValues["Parent"] = [a, b]`; `Attributes["Parent"]` still `a,b`; `BuildGeneModels` uses the list (so `Parent=a%2Cb` is one parent) | spec column 9 |
| no `##FASTA` stop | `##FASTA` / `>` ends the feature section | spec |
| writer: every column escaped `; = & ,`, control characters and the seqid set not encoded, empty attribute column left empty, UTF-8 BOM in `WriteToFile` | spec encoding (columns 1-8: tab, newline, CR, `%`, control chars; column 9 also `; = & ,`; seqid allowed set), `.` for no attributes, no BOM; an unrepresentable record (strand, start/end, phase, empty seqid/type) throws `ArgumentException` | spec; B20 F10 note |

gt is more lenient than the spec in one place: it accepts a negative start (37 of 1,500 oracle lines); the parser follows the spec ("positive").

### 5.2.2 GTF identifiers, Target / Gap, comments (B20 F91-F93)

**GTF identifiers** (`WriteToStream(..., GffFormat.GTF)`). For records linked by `ID`/`Parent` they are derived as `gffread -T` (0.12.7) does: `transcript_id` = the transcript's `ID`; `gene_id` = the transcript's `geneID`/`gene_id`, else the gene-level ancestor's `ID`, else the `Parent` value, else the own `ID`; exons/CDS/UTRs/codons take both from their transcript; direct parts of a gene use the gene's `ID` (and, for a gene without transcripts, its explicit `gene_id`); several parents give one line per parent; `gene_name` comes from `gene_name`/`geneName`/`gene_sym`/`gene`, inherited. A gene line has no empty `transcript_id` (`gffread` rejects `transcript_id ""` on a gene line; Ensembl/GENCODE gene lines have none). A replaced source value is kept as `geneID`/`transcriptID`. Deliberate differences from `gffread`: no line is dropped or invented (gene lines kept, no synthesized exon/transcript lines), other attributes are kept, and a nested transcript (`miRNA` under `primary_transcript`) gets the gene's `ID`, not the direct parent, as GTF2.2 `gene_id` identifies the locus. Records outside any hierarchy keep their own attributes. Checked: 1,500 generated annotations, 0 differences on exon/CDS identifiers and transcript→gene pairs; `gffread` reads the written GTF back identically (1,500/1,500).

**Target / Gap** (GFF3 v1.26). `TryParseTarget`/`GetTarget`: `target_id start end [+|-]`, 1 <= start <= end (the ID may contain spaces, `%20`). `TryParseGap`/`GetGap`: space-separated `M I D F R` with positive length. `GetGapSpan(ops, width)` gives reference bases and target residues (width 3 for a protein target); `GetGapResidueWidth(record)` returns the width (1 or 3) consistent with both the feature and Target lengths, else null.

**Comments.** `ParseDocument` keeps `#` lines and `###` with their positions (`GffDocument.Comments`); `WriteDocument` writes them back.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Nine-column GFF/GTF row parsing with 1-based inclusive coordinates.[1][2][4]
- GFF3 attribute escaping and GTF quoted-attribute parsing.[1][4]
- Feature-level sequence extraction using the parsed interval and strand.

**Directive positions and other formats** (audit A2-11). `GffDocument.DirectivePositions` keeps where each `##` line stood; `WriteDocument` writes it back there. `WriteDocument(writer, document, GffFormat)` also writes GTF (comments and `##` lines stay comments, no version line; a document with sequences is rejected) and GFF2 (`##gff-version 2`, sequences as `##DNA` / `##RNA` / `##Protein` blocks, which `ParseDocument` reads back).

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty or null input | Returns no records | Explicit early-return guards |
| Directive or comment lines | Skipped | Parser ignores non-data lines |
| GFF3 row that is not exactly 9 columns, has start < 1, start > end, a strand outside `+ - . ?`, a phase outside `0 1 2 .`, a non-float score, or a bad/repeated attribute | Skipped | GFF3 v1.26 column rules (= `gt gff3validator`) |
| GTF/GFF2 row with fewer than 8 columns, start < 1, start > end, bad score / strand / frame | Skipped | GTF2.2 field definitions; gffread |
| `##FASTA` or `>` line | Feature parsing stops | GFF3 v1.26 (implied `##FASTA`) |
| `.` score or phase | Stored as `null` | Repository normalization behavior |
| Multiple `Parent` IDs | Child record is attached to each parent | Hierarchy builder splits comma-separated parents |

### 6.2 Limitations

`Attributes` keeps the `Target`/`Gap` text; parsed forms come from the accessors (5.2.2). `GetGapBlocks` / `MapGap` place the `Gap` operations on reference and target coordinates (GFF3 v1.26 worked examples; on opposite strands the string is read left to right and the target runs backwards). `F` / `R` can step past either end although the totals match; if a block then lies outside 1..2147483647, `GetGapBlocks` is null (`MapGap` throws `OverflowException`).

## 7. Examples and Related Material

### 7.3 Related Tests, Evidence, or Documents

- Tests: [GffParserTests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/GffParserTests.cs), [GffParser_GtfGff2_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/GffParser_GtfGff2_Tests.cs)
- Related tests: [GffParseTests.cs](../../../tests/Seqeron/Seqeron.Mcp.Parsers.Tests/GffParseTests.cs), [GenomeAnnotator_GFF3_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/GenomeAnnotator_GFF3_Tests.cs)
- Test specification: [PARSE-GFF-001.md](../../../tests/TestSpecs/PARSE-GFF-001.md)

## 8. References

1. Sequence Ontology Project. GFF3 Specification v1.26. https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md
2. UCSC Genome Browser. GFF format FAQ. https://genome.ucsc.edu/FAQ/FAQformat.html
3. Wikipedia contributors. General Feature Format. Wikipedia. https://en.wikipedia.org/wiki/General_feature_format
4. Washington University. GTF2.2 Specification. http://mblab.wustl.edu/GTF22.html
