# GenBank Parsing

| Field | Value |
|-------|-------|
| Algorithm Group | FileIO |
| Test Unit ID | PARSE-GENBANK-001 |
| Related Projects | N/A |
| Implementation Status | Complete |
| Last Reviewed | 2026-12-23 |

## 1. Overview

GenBank parsing reads NCBI GenBank flat-file records that combine nucleotide sequence, metadata, references, and annotated feature tables.[1][2][3] In this repository, `GenBankParser` parses record headers, references, features, and `ORIGIN` sequence data from strings and files; exposes location parsing and feature access helpers; extracts subsequences for annotated features; and translates CDS features to amino-acid strings. The implementation follows the GenBank release notes (3.4) and the INSDC Feature Table Definition and writes records back with `ToGenBankString`.[1][2][3]

## 2. Scientific / Formal Basis

### 2.1 Domain Context

GenBank flat files are organized as keyworded sections that start in column 1 and terminate with `//`.[1][2] Standard records include `LOCUS`, `DEFINITION`, `ACCESSION`, `VERSION`, `KEYWORDS`, `SOURCE`/`ORGANISM`, `REFERENCE`, `FEATURES`, and `ORIGIN` sections.[1] Feature locations use INSDC syntax with ranges, complements, joins, and partial markers.[3]

### 2.2 Core Model

The canonical record layout preserved from the current document is:[1]

```text
LOCUS       name         length bp    type    topology division date
DEFINITION  description
ACCESSION   accession_number
VERSION     accession.version
KEYWORDS    keywords or "."
SOURCE      organism_name
  ORGANISM  scientific_name
            taxonomy; lineage; here.
REFERENCE   n  (bases x to y)
  AUTHORS   author_list
  TITLE     title
  JOURNAL   journal
  PUBMED    pmid
FEATURES             Location/Qualifiers
     feature_key     location
                     /qualifier="value"
ORIGIN
        1 sequence_data_in_60_char_lines
//
```

The `LOCUS` line is parsed token by token (release notes 3.4.4.1: column positions are not guaranteed). Typical columns, used by the writer, are:[1][2]

| Field | Position | Description |
|-------|----------|-------------|
| `LOCUS` | 1-5 | Keyword |
| Name | 13-28 | Locus name |
| Length | 30-40 | Sequence length plus `bp` or `aa` |
| Type | 45-47 | DNA, RNA, mRNA, and related molecule types |
| Topology | 56-63 | `linear` or `circular` when present |
| Division | 65-67 | Three-letter GenBank division code |
| Date | 69-79 | `DD-MMM-YYYY` |

GenBank division codes preserved from the current document are:[2]

| Code | Description |
|------|-------------|
| PRI | Primate |
| ROD | Rodent |
| MAM | Other mammalian |
| VRT | Other vertebrate |
| INV | Invertebrate |
| PLN | Plant, fungal, algal |
| BCT | Bacterial |
| VRL | Viral |
| PHG | Bacteriophage |
| SYN | Synthetic |
| UNA | Unannotated |
| EST | Expressed Sequence Tag |
| PAT | Patent |
| STS | Sequence Tagged Site |
| GSS | Genome Survey Sequence |
| HTG | High-Throughput Genomic |
| HTC | High-Throughput cDNA |
| ENV | Environmental |

Feature-location forms are:[3]

| Syntax | Example | Description |
|--------|---------|-------------|
| `n..m` | `100..200` | Closed range |
| `n` | `42` | Single position |
| `<n..m` | `<1..206` | Partial at the 5' end |
| `n..>m` | `500..>600` | Partial at the 3' end |
| `complement(loc)` | `complement(100..200)` | Reverse strand |
| `join(...)` | `join(1..50,60..100)` | Discontinuous region |
| `order(...)` | `order(1..50,60..100)` | Ordered but not explicitly joined |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | GenBank records terminate with `//` | Flat-file records are delimiter-terminated.[1] |
| INV-02 | GenBank feature locations are 1-based and inclusive | INSDC feature-table coordinates use inclusive endpoints.[3] |
| INV-03 | `complement(...)`, `join(...)`, and `order(...)` are first-class location operators | They are part of the INSDC location syntax.[3] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `filePath` | `string` | required | Path passed to `ParseFile(...)` | A missing file throws `FileNotFoundException` / `DirectoryNotFoundException`; an empty path throws `ArgumentException` |
| `content` | `string` | required | GenBank text passed to `Parse(...)` | Null or empty input yields no records |
| `locationStr` | `string` | required | Raw GenBank location string | Empty input yields a zeroed location |
| `record` | `GenBankRecord` | required | Parsed record used by helper methods | Must already contain sequence and features |
| `feature` | `Feature` | required | Parsed feature used by qualifier and extraction helpers | Location is interpreted with GenBank semantics |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Locus` | `string` | Record locus name |
| `SequenceLength` | `int` | Declared sequence length from `LOCUS` |
| `MoleculeType` | `string` | Molecule type from `LOCUS` |
| `Topology` | `string` | Record topology |
| `Division` | `string` | GenBank division code |
| `Date` | `DateTime?` | Parsed `LOCUS` date when recognized |
| `Definition` | `string` | Record definition |
| `Accession` | `string` | Primary accession |
| `Version` | `string` | Version string |
| `Keywords` | `IReadOnlyList<string>` | Parsed keyword list |
| `Organism` | `string` | Organism name |
| `Taxonomy` | `string` | Taxonomic lineage string |
| `References` | `IReadOnlyList<Reference>` | Parsed reference entries |
| `Features` | `IReadOnlyList<Feature>` | Parsed feature-table entries |
| `Sequence` | `string` | Sequence letters extracted from `ORIGIN` |
| `AdditionalFields` | `IReadOnlyDictionary<string, string>` | Remaining non-core sections |

### 3.3 Preconditions and Validation

`Parse(...)` returns no records for null or empty content; `ParseFile(...)` throws for a missing file. A record starts at a line beginning `LOCUS` (any preceding text is ignored) and ends at a line beginning `//` or at end of input. A location that is not valid INSDC syntax has no parts and `Start = End = 0`.

## 4. Algorithm

### 4.1 High-Level Steps

1. Read records line by line (`LOCUS` ... `//`); a keyword in column 1 opens a section.
2. `DEFINITION` is joined with spaces and its closing period removed (syntax, not data); `KEYWORDS` split on `;` only; `ACCESSION` keeps secondary accessions; `VERSION` separates the legacy GI; an organism name wrapped before the lineage is rejoined; `COMMENT`, `DBLINK`, `DBSOURCE`, `REFERENCE` sub-fields are kept.
3. A feature location may wrap over several lines; a quoted qualifier value runs to its closing quote; every occurrence of a repeated qualifier is kept in `Feature.QualifierValues`.
4. The sequence is taken from the lines after `ORIGIN` (the `ORIGIN` line itself is free text).

### 4.2 Decision Rules

Locations are parsed once, by `FeatureLocationHelper.TryParseLocation` (shared with EMBL extraction):

| Form | Segments / extraction |
|------|-----------------------|
| `complement(join(a,b))` | complement(b), complement(a) |
| `join(complement(a),b)` | per-segment strand |
| `n^n+1`, `n^1` | site between bases; extracts nothing |
| `acc.v:n..m` | remote segment; extracted only by `ResolveLocationSequence` with a resolver |
| `(a.b)`, `one-of(..)` | outer bound |
| `n.m` (deprecated) | the range n..m |
| `2644..159` | circular record: split at the origin; linear record: invalid |

`TranslateCDS` returns `/translation` when present. Otherwise it translates with `/transl_table` (default 1) from `/codon_start`; a start codon at a 5' end not marked incomplete reads as M and a final stop codon is dropped (as Biopython `SeqFeature.translate`); `/transl_except` is applied only with `applyTranslationExceptions: true`.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `Parse` / `ParseFile` | `O(n)` | `O(n)` | Linear in record text length |
| `ParseLocation` | `O(k)` | `O(k)` | `k` = location string length |
| `ExtractSequence` | `O(m)` | `O(m)` | `m` = extracted sequence length |
| `TranslateCDS` | `O(m)` | `O(m)` | Translation over extracted CDS length |

## 5. Implementation Notes

### 5.0 Compressed input

A file that starts with the gzip magic is decompressed (as zlib `gzopen` and htslib). A truncated or corrupt one is
an `InvalidDataException`, never a shorter result; a BGZF file must end with its end-of-file marker block
(see [VCF_Parsing.md](VCF_Parsing.md) 5.4). A pipe, FIFO or `/dev/stdin` is read like a file (same section).

### 5.1 Location and Entry Points

**Implementation locations:** [GenBankParser.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/GenBankParser.cs), [FeatureLocationHelper.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/FeatureLocationHelper.cs)

- `GenBankParser.ParseFile(string)` and `GenBankParser.Parse(string)`: Parse GenBank records from files or text.
- `GenBankParser.ParseLocation(string)`: Parses GenBank/INSDC feature locations.
- `GenBankParser.GetFeatures(...)`, `GetCDS(...)`, `GetGenes(...)`: Feature-selection helpers.
- `GenBankParser.ExtractSequence(...)`: Extracts subsequences for parsed feature locations.
- `GenBankParser.GetQualifier(...)`: Reads one qualifier from a parsed feature.
- `GenBankParser.TranslateCDS(...)`: Returns a `/translation` qualifier when present or translates extracted DNA with the built-in codon table.
- `GenBankParser.ReadRecords(TextReader)`: streaming parse.
- `GenBankParser.ToGenBankString(record)` ([GenBankWriter.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/GenBankWriter.cs)): writer.
- `GenBankParser.ResolveLocationSequence(...)`, `FeatureLocationHelper.TryParseLocation(...)`: remote-aware assembly and the location parser.
- `SequenceIO.ParseGenBank/ToGenBank` delegate to `GenBankParser`.

### 5.2 Current Behavior

`Feature.Qualifiers` keeps the last value of a repeated qualifier; `QualifierValues` keeps all. `Is5PrimePartial` / `Is3PrimePartial` report the `<` / `>` markers (coordinate ends). The `CONTIG` join of a CON record is in `GenBankRecord.Contig` (and `AdditionalFields["CONTIG"]`); its sequence is empty until `GenBankParser.AssembleContig(record, resolver, unknownGapLength)` (or `FeatureLocationHelper.AssembleContig`) builds it: `join()` of `accession[.version]:span` elements, `complement()`, `gap(n)` / `gap(unkn)` as runs of `N` (release notes 3.4.15), `gap()` only with a caller-supplied length. Entries come from a caller-supplied `RemoteSequenceResolver`; an unresolvable entry or a span past its end throws, so no partial assembly is returned. `TryParseContig` exposes the elements.

`GenBankRecord.Diagnostics` reports a `LOCUS` length that differs from the number of sequence letters (checked only when a sequence is present, as Biopython, which warns); the record is still returned.

### 5.3 Conformance

Checked against Biopython 1.89 on its GenBank test files (header fields, references, feature parts, qualifiers, extraction and CDS translation) and on 20,000 generated location strings; the writer's output re-parses to the same Biopython record. Deliberate differences: unbalanced or doubly complemented locations are rejected (Biopython tolerates some); `n.m` is accepted.

Feature extraction reverse-complements with the letter case kept (soft-masked bases of a caller-supplied sequence stay lower-case on both strands), as Biopython `location.extract` does.

Cross-check (assembly and length): 5,000 generated `join()` expressions agree with Biopython 1.89 `Location.extract` per span; the NCBI CON record `NT_019265` (44 elements, 15 gaps) assembles to exactly its `LOCUS` length 1,250,660; 1,500 generated records agree with Biopython on the length warning.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty or null input | Returns no records | Explicit early-return guards |
| Missing file | `FileNotFoundException` | Same as the other IO parsers and Biopython |
| Multiple records in one file | Each `LOCUS` ... `//` block | GenBank record delimiter handling |
| `KEYWORDS   .` | Produces an empty keyword list | Repository normalization behavior |
| Sequence lines with counts and spacing | Letters are extracted and uppercased | `ORIGIN` normalization |

### 6.2 Limitations

The writer re-wraps lines (exact input formatting is not preserved). Sequence case is normalized to uppercase.

## 7. Examples and Related Material

### 7.3 Related Tests, Evidence, or Documents

- Tests: [GenBankParserTests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/GenBankParserTests.cs)
- Related tests: [GenBankParseTests.cs](../../../tests/Seqeron/Seqeron.Mcp.Parsers.Tests/GenBankParseTests.cs)
- Test specification: [PARSE-GENBANK-001.md](../../../tests/TestSpecs/PARSE-GENBANK-001.md)
- Related algorithms: [EMBL_Parsing.md](EMBL_Parsing.md)

## 8. References

1. NCBI. GenBank Sample Record. https://www.ncbi.nlm.nih.gov/Sitemap/samplerecord.html
2. NCBI. GenBank Overview. https://www.ncbi.nlm.nih.gov/genbank/
3. INSDC. Feature Table Definition. https://www.insdc.org/files/feature_table.html
