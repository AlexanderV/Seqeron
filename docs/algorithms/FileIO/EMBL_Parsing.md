# EMBL Parsing

| Field | Value |
|-------|-------|
| Algorithm Group | FileIO |
| Test Unit ID | PARSE-EMBL-001 |
| Related Projects | N/A |
| Implementation Status | Implemented (reader; writing goes through `ToGenBank`) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

EMBL parsing reads EMBL flat-file records used by the European Nucleotide Archive and related INSDC data distributions.[1][2] In this repository, `EmblParser` parses accession and version metadata, record descriptions, taxonomy, references, features, and sequence content from EMBL text and files. It also exposes location parsing, feature extraction, subsequence extraction, and conversion to the repository's GenBank record shape. The implementation is a core EMBL/INSDC parser rather than a full-fidelity round-trip serializer, so it preserves the main parsed fields but not every original line-level detail.[1][2]

## 2. Scientific / Formal Basis

### 2.1 Domain Context

EMBL flat files are line-oriented records whose lines begin with a two-character code followed by content, and whose records terminate with `//`.[1] Common line types include `ID`, `AC`, `SV`, `DE`, `KW`, `OS`, `OC`, `RN`, `RA`, `RT`, `RL`, `FT`, and `SQ`.[1] Feature locations follow INSDC syntax, including ranges, `complement(...)`, `join(...)`, `order(...)`, and partial markers using `<` and `>`.[2]

### 2.2 Core Model

Representative EMBL line types are:[1]

| Code | Description | Occurrence |
|------|-------------|------------|
| `ID` | Identification | 1 per entry |
| `AC` | Accession number(s) | One or more |
| `SV` | Sequence version | Optional |
| `DE` | Description | One or more |
| `KW` | Keywords | One or more |
| `OS` | Organism species | One or more |
| `OC` | Organism classification | One or more |
| `RN` | Reference number | One or more |
| `RA` | Reference authors | Optional |
| `RT` | Reference title | One or more |
| `RL` | Reference location | One or more |
| `FT` | Feature table | One or more |
| `SQ` | Sequence header | 1 per entry |
| `//` | Record terminator | 1 per entry |

The `ID` line uses the EMBL flat-file model documented in the original file:[1]

```text
ID   <accession>; SV <version>; <topology>; <molecule>; <class>; <division>; <length> BP.
```

The layouts used before 2006 and by patent protein files are read as Biopython's `EmblScanner` does:
`name class; [circular] molecule; division; n BP.`, `name; molecule; level; n SQ` (no length) and
`name class; data class; n AA.`. ID fields are positional and kept as written (no vocabulary filtering).

Feature table entries follow the INSDC feature-table pattern:[1][2]

```text
FT   <key>           <location>
FT                   /qualifier="value"
```

Location forms preserved from the current document are:[2]

| Pattern | Description | Example |
|---------|-------------|---------|
| `n..m` | Closed range | `100..200` |
| `n` | Single position | `467` |
| `<n..m` | Partial 5' start | `<1..200` |
| `n..>m` | Partial 3' end | `100..>500` |
| `complement(loc)` | Reverse-complement strand | `complement(100..200)` |
| `join(loc1,loc2,...)` | Joined multi-part location | `join(1..50,60..100)` |
| `acc[.ver]:loc` | Remote-entry reference (3.4.2.1(e)) | `J00194.1:100..202` |
| `op(...,acc[.ver]:loc,...)` | Remote reference nested in `complement`/`join`/`order` | `join(1..100,J00194.1:100..202)` |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | EMBL records are terminated by `//` | EMBL flat-file entries are record-delimited by the terminator line.[1] |
| INV-02 | `complement(...)` denotes reverse-strand orientation | This is part of the INSDC location syntax shared by EMBL feature tables.[2] |
| INV-03 | `join(...)` denotes a multi-part location whose parts define an overall span from minimum start to maximum end | Joined INSDC locations are composed from ordered parts.[2] |
| INV-04 | A remote reference `acc[.ver]:loc` nested inside `complement`/`join`/`order` is captured per-segment (accession, version, span) in `Location.RemoteParts`, and its accession-version digits never leak into the numeric `Parts` | INSDC FT 3.4.2.1(e) permits a remote-entry descriptor as an element of an operator, e.g. `join(1..100,J00194.1:100..202)`.[2] |
| INV-05 | `ResolveLocationSequence(...)` assembles segments in listed order; `complement(...)` of a span (or a whole `join`) reverse-complements the assembled string, so `complement(join(a,b))` equals `join(complement(b),complement(a))`; remote spans are sliced 1-based inclusive from the caller-supplied resolver's output | INSDC FT §3.5: complement reads the complement 5'→3'; join places elements end-to-end; the spec states `complement(join(2691..4571,4918..5163))` and `join(complement(4918..5163),complement(2691..4571))` are equivalent.[2] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `filePath` | `string` | required | File path passed to `ParseFile(...)` | A missing file throws `FileNotFoundException` / `DirectoryNotFoundException`; an empty path throws `ArgumentException` |
| `content` | `string` | required | EMBL text passed to `Parse(...)` | Null or empty input yields no records |
| `locationStr` | `string` | required | Raw location string passed to `ParseLocation(...)` | Empty input yields a zeroed location |
| `record` | `EmblRecord` | required | Parsed record passed to extraction and feature helpers | Must already contain parsed sequence and features |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Accession` | `string` | Primary accession |
| `SequenceVersion` | `string` | Sequence version from `ID` or fallback `SV` |
| `DataClass` | `string` | EMBL data class |
| `MoleculeType` | `string` | EMBL molecule type |
| `Topology` | `string` | `linear` or `circular` when present |
| `TaxonomicDivision` | `string` | EMBL taxonomic division |
| `SequenceLength` | `int` | Length from the `ID` line |
| `Description` | `string` | Joined `DE` content |
| `Keywords` | `IReadOnlyList<string>` | Parsed keyword list |
| `Organism` | `string` | Parsed organism name |
| `OrganismClassification` | `IReadOnlyList<string>` | Parsed taxonomy hierarchy |
| `References` | `IReadOnlyList<Reference>` | Parsed reference entries |
| `Features` | `IReadOnlyList<Feature>` | Parsed feature table entries |
| `Sequence` | `string` | Sequence letters extracted from the `SQ` section |
| `AdditionalFields` | `IReadOnlyDictionary<string, string>` | Non-consumed or non-standard line groups |

Additional members: `EntryName`, `Accessions` (primary + secondary), `LengthUnit` (`bp`/`aa`), `Dates`,
`Project`, `Organelle`, `DatabaseReferences`, `Comment`, `Construct` (joined `CO` lines); on references
`PubMed`, `Doi`, `Agricola`; on features `QualifierValues` (every occurrence); on locations `Segments`.

### 3.3 Preconditions and Validation

Null, empty or missing input gives no records. A record starts at an `ID` line (text before it, including a
byte-order mark, is ignored) and ends at `//`; an unterminated last record is still returned. A malformed
location has no parts and `Start = End = 0`; `ParseLocation("")` likewise. Sequence data lines are reduced
to letters and uppercased.

## 4. Algorithm

### 4.1 High-Level Steps

1. `ReadRecords(TextReader)` collects one record at a time (`ID` ... `//`).
2. Lines are split into header lines (by two-letter code, data from column 6), `FT` lines and sequence lines.
3. The `ID`, `AC`, `SV`, `KW`, `OC`, reference and `DR` lines are decoded.
4. The feature table is parsed by the GenBank feature-table parser (the two formats differ only in the `FT`
   code in columns 1-2; INSDC FT 4.3), so wrapped locations, quoted multi-line values and repeated
   qualifiers behave identically.
5. Locations are parsed by `FeatureLocationHelper.TryParseLocation`.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- Primary accession: the first `ID` field in the current seven-field layout; before 2006 (where that token is
  the entry name) the first `AC` accession.
- `KW` / `OC`: items separated by `;` or a line end; one final full stop closes the list. `OS` is kept as written.
- Continuation lines of a qualifier value join with one space (none for `/translation`); `""` becomes `"`.
- `IsComplement` is true only when every segment is complemented; per-segment strands are in `Segments`.
- `ToGenBank` maps divisions (`HUM`→`PRI`, `MUS`→`ROD`, `PRO`→`BCT`, `FUN`→`PLN`, other EMBL-only codes→`UNK`)
  and molecule types (`genomic DNA`→`DNA`, ...) as Biopython's GenBank writer does; the date is the latest `DT`.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `Parse` / `ParseFile` | `O(n)` | `O(n)` | Linear in record text length |
| `ParseLocation` | `O(k)` | `O(k)` | `k` = location string length |
| `ExtractSequence` | `O(m)` | `O(m)` | `m` = extracted sequence length |
| `ToGenBank` | `O(f + r)` | `O(f + r)` | `f` = feature count, `r` = reference count |

## 5. Implementation Notes

### 5.0 Compressed input

A file that starts with the gzip magic is decompressed (as zlib `gzopen` and htslib). A truncated or corrupt one is
an `InvalidDataException`, never a shorter result; a BGZF file must end with its end-of-file marker block
(see [VCF_Parsing.md](VCF_Parsing.md) 5.4). A pipe, FIFO or `/dev/stdin` is read like a file (same section).

### 5.1 Location and Entry Points

**Implementation locations:** [EmblParser.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/EmblParser.cs), [FeatureLocationHelper.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/FeatureLocationHelper.cs)

- `EmblParser.ParseFile(string)` and `EmblParser.Parse(string)`: Parse EMBL records from files or text.
- `EmblParser.ParseLocation(string)`: Parses EMBL/INSDC location syntax.
- `EmblParser.GetFeatures(...)`, `GetCDS(...)`, `GetGenes(...)`: Feature selection helpers.
- `EmblParser.ExtractSequence(...)`: Extracts subsequences for parsed feature locations (local parts only).
- `EmblParser.ResolveLocationSequence(record, location, resolver)` / `FeatureLocationHelper.ResolveLocationSequence(rawLocation, localSequence, resolver)`: Opt-in remote-aware assembly — splices local spans with remote spans fetched through a caller-supplied `RemoteSequenceResolver` delegate (the library does no network I/O itself), honouring `join`/`order` order, `complement` reverse-complement, 1-based inclusive slicing, and `<`/`>` partials.
- `EmblParser.ToGenBank(...)`: Converts an `EmblRecord` into the repository's GenBank record shape.
- `FeatureLocationHelper.TryParseLocation(...)`: Canonical INSDC location parser shared with GenBank.
- `SequenceIO.ParseEmbl` / `ParseEmblString`: format-neutral view over `EmblParser` (no second parser).
- `FeatureLocationHelper.ExtractSequence(...)`: Shared joined/complement feature extraction helper.

### 5.2 Current Behavior

Line codes without a dedicated member (for example `PR`, `DT`, `DR`, `CC`, `OG`, `AH`, `AS`, `CO`) are also kept in
`AdditionalFields`, joined by spaces. `ExtractSequence` reads a span written across the origin ("9..2") on
circular records.

`EmblRecord.Diagnostics` (the record is always returned) reports:

- ID line length or SQ line length different from the sequence (Biopython warns; it takes the SQ value when an SQ line exists, both are reported here);
- SQ composition (`A`, `C`, `G`, `T`, `other`) different from the sequence (User Manual 3.4.17);
- line types occurring more or less often than User Manual 3.3 (ID 1, AC >=1, PR 0..1, DT 2, DE/KW/OS/OC >=1, OG 0..1, RN/RP/RT/RL >=1, AH 0..1, FH 2, FT >=2, SQ 1, sequence data >=1, `//` 1), and reference blocks without RA/RG, RT or RL (3.4.10). CON entries (CO lines) need no SQ or sequence data. Patent and pre-2006 layouts legitimately lack several of these lines and are reported as such.

A CON record's sequence is built from `Construct` by `EmblParser.AssembleContig(record, resolver)` (CO `join()`, `gap(n)`, `gap(unk100)`, User Manual 3.4.14), with the same rules as the GenBank `CONTIG`.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Line-prefix-based EMBL flat-file parsing with `ID`, `AC`, `SV`, `DE`, `KW`, `OS`, `OC`, `RN`, `RA`, `RT`, `RL`, `FT`, and `SQ` sections.[1]
- INSDC location parsing for ranges, `complement(...)`, `join(...)`, `order(...)`, and partial markers.[2]
- Remote-entry references `accession[.version]:descriptor` (3.4.2.1(e)), both at the top level (captured in `RemoteAccession`/`RemoteVersion`) and **nested inside `complement`/`join`/`order` operators** (captured per-segment in `RemoteParts`, e.g. `join(1..100,J00194.1:100..202)`), with the accession-version digits stripped before the numeric span parse so they never leak into `Parts`.[2]
- Feature-level subsequence extraction using parsed location parts.
- Remote-aware FULL location assembly via a **caller-supplied resolver** (`ResolveLocationSequence`): segment order under `join`/`order`, reverse-complement of the assembled span under `complement(...)` (so `complement(join(a,b))` = `join(complement(b),complement(a))`), 1-based inclusive slicing of remote spans, and `<`/`>` partials.[2]

**Intentionally simplified:**

- Lines before an `ID` line are skipped rather than validated; **consequence:** the reader is lenient where Biopython raises.
- `Qualifiers` holds the last value of each name; all values are in `QualifierValues`. Original line layout is not round-tripped.

**Not implemented:**

- Network I/O to fetch a remote entry's sequence: the library is offline-first and performs **no** network access itself. The remote location (accession, version, span) is parsed and exposed, and `ResolveLocationSequence(...)` performs the FULL assembly given a **caller-supplied** `RemoteSequenceResolver` that returns the remote entry's sequence. **Users should rely on:** supplying that resolver (which does any network/database access) — the library then splices local and remote spans per INSDC §3.5. When no resolver is supplied for a local-only location, `ExtractSequence(...)` extracts the local parts directly.[2]

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty or null input | Returns no records | Explicit early-return guards |
| Minimal record with only `ID` and `SQ` | Parsed successfully | Tests cover minimal EMBL parsing |
| Pre-2006 record with an `SV   accession.n` line | `SequenceVersion` = `n` | Biopython 1.89 |
| Empty location string | Returns a zeroed `Location` | Explicit helper behavior |
| Sequence lines containing spaces and counts | Letters are extracted and uppercased | EMBL sequence parsing strips non-letters |
| Remote reference nested in an operator (`join(1..100,J00194.1:100..202)`) | Per-segment remote entry captured in `RemoteParts`; accession-version digit not leaked into `Parts` | INSDC FT 3.4.2.1(e) / 3.4.3 |
| `ResolveLocationSequence` with a local-only location | Resolver never invoked; result equals local `ExtractSequence` | No remote element present |
| `ResolveLocationSequence` with `complement(join(local,remote))` | Inner join assembled then reverse-complemented as one unit (= `join(complement(remote),complement(local))`) | INSDC FT §3.5 complement/join equivalence |
| `ResolveLocationSequence` with a remote element but `null` resolver or resolver returning `null` | Remote element contributes empty string; local segments assembled in place (no throw) | Offline-first parity with clamping local extraction |

### 6.2 Limitations

The parser focuses on the main EMBL flat-file fields and does not preserve the full original line structure. It is appropriate for record ingestion and feature extraction, but not for exact source-to-source round-tripping.

## 7. Examples and Related Material

### 7.3 Related Tests, Evidence, or Documents

- Tests: [EmblParserTests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/EmblParserTests.cs)
- Tests (remote assembly): [FeatureLocationHelper_ResolveLocationSequence_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/FeatureLocationHelper_ResolveLocationSequence_Tests.cs) — covers `INV-05`
- Related tests: [EmblParseTests.cs](../../../tests/Seqeron/Seqeron.Mcp.Parsers.Tests/EmblParseTests.cs)
- Test specification: [PARSE-EMBL-001.md](../../../tests/TestSpecs/PARSE-EMBL-001.md)
- Related algorithms: [GenBank_Parsing.md](GenBank_Parsing.md)

## 8. References

1. EMBL-EBI. EMBL User Manual. https://ftp.ebi.ac.uk/pub/databases/embl/doc/usrman.txt
2. INSDC. The DDBJ/ENA/GenBank Feature Table Definition (v11.x), §3.4 Location / §3.5 Operators. https://www.insdc.org/submitting-standards/feature-table/ (DDBJ mirror: https://www.ddbj.nig.ac.jp/ddbj/feature-table-e.html; accessed 2026-06-26)
3. European Nucleotide Archive. https://www.ebi.ac.uk/ena/
