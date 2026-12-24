# Indexed FASTA / FASTQ Random Access (.fai)

Research-grade, alpha, not for clinical or diagnostic use.

| Field | Value |
|-------|-------|
| Algorithm Group | FileIO |
| Test Unit ID | IO-FAIDX-001 |
| Related Projects | Seqeron.Genomics.IO, Seqeron.Mcp.Parsers |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

A `.fai` index records, for every sequence of a FASTA or FASTQ file (plain or BGZF-compressed), where its first base is and how its lines are laid out, so that any region can be read by one seek instead of a scan of the file. The unit builds, writes and reads that index and fetches regions as `samtools faidx` does.[1][2] It is exact and specification-driven: the format is defined by htslib `faidx.5`, the region grammar and refusal behaviour by the htslib and samtools sources.[1][3][4][5] BGZF input is read through the `.gzi` block index of htslib.[6]

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Reference genomes are distributed as FASTA text with wrapped sequence lines. Tools that need short windows of a reference (variant calling, primer design, base-quality recalibration) use the `.fai` index of samtools for them.[2]

### 2.2 Core Model

One TAB-delimited line per sequence: `NAME LENGTH OFFSET LINEBASES LINEWIDTH`, plus `QUALOFFSET` for FASTQ.[1] NAME is the header text up to the first whitespace; OFFSET is the zero-based byte offset of the first base; LINEBASES counts bases per line and LINEWIDTH bytes per line including the terminator. All lines of a sequence have the same length except the last, which may be shorter.[1]

The byte of 0-based base `p` is[3]

```text
OFFSET + (p / LINEBASES) * LINEWIDTH + p % LINEBASES
```

Region strings are 1-based and inclusive: `name`, `name:a-b`, `name:a` and `name:a-` (to the end), `name:-b`, thousands commas, `{name}` quoting for names that contain a colon.[4] The reverse complement uses the IUPAC table of samtools, keeps case and maps `U` to `A`.[5]

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `Fetch(name, 1, Length)` equals the record's sequence without line terminators | seek formula and graphic-byte filter[3] |
| INV-02 | `Fetch(name, a, b)` is the substring `a..b` (1-based) of that sequence for `1 <= a <= b <= Length` | coordinate convention[4] |
| INV-03 | The reverse-complement fetch equals the reverse complement of the forward fetch | samtools output rule[5] |
| INV-04 | The result has `max(0, min(b, Length) - a + 1)` bases | clamping of `fai_get_val`[3] |
| INV-05 | `ReadFai(WriteFai(x))` equals `x` for FASTA and FASTQ indexes | `fai_save` / `fai_read` use the same columns[3] |

### 2.5 BGZF and the .gzi Index

A BGZF file is a series of gzip members of at most 64 KiB, so a block can be decompressed on its own. The `.fai` of a BGZF file holds offsets in the uncompressed text; the `.gzi` maps those to blocks. It is the number of entries followed by the pair (compressed offset, uncompressed offset) of each, all unsigned 64-bit little-endian; the first block (0, 0) is implied and empty blocks are not listed.[6] A position `u` is read from the last listed block whose uncompressed offset is at most `u`, after `u - that offset` bytes.[6]

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `fasta` / `fastaText` | `Stream` / `string` | required | file bytes or content | FASTA or FASTQ; the stream may be BGZF |
| `gzi` | `GziIndex?` | `null` | block index of a BGZF stream | built from the stream when omitted; `null` for plain text |
| `index` | `IEnumerable<FaiEntry>` | required | index of the stream | first entry of a name wins |
| `name`, `start`, `end` | `string`, `long`, `long` | required | region | 1-based inclusive, `1 <= start <= end` |
| `region` | `string` | required | samtools region string | grammar of 2.2 |
| `reverseComplement` | `bool` | `false` | reverse-complement the result | |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `BuildIndex` | `IReadOnlyList<FaiEntry>` | entries in file order; offsets are bytes |
| `WriteFai` | `string` or writer | TAB separated, LF terminated |
| `ReadFai` | `IReadOnlyList<FaiEntry>` | parsed entries |
| `Fetch` | `string` | letters as stored, no line terminators |

### 3.3 Preconditions and Validation

- `null` arguments: `ArgumentNullException`; a stream that cannot read and seek: `ArgumentException`.
- Plain gzip: `FormatException` from `BuildIndex`, `ArgumentException` from the constructor ("please use bgzip").[3] A `.gzi` given for plain text: `ArgumentException`. Corrupt or truncated BGZF or `.gzi`: `InvalidDataException`.
- Input that samtools refuses to index (uneven line lengths, blank line inside a sequence, text outside a record, mixed `>` / `@` records, quality length mismatch, no indexable last record, a name that is not UTF-8): `FormatException`.
- Unknown name: `KeyNotFoundException`. `start < 1`: `ArgumentOutOfRangeException`. `start > end`: `ArgumentException`. Malformed or ambiguous region: `FormatException`.
- An end past the sequence is truncated; a start past the end gives an empty string.[3]
- An index that does not fit the file (for example a truncated file): `InvalidDataException`.
- A start beyond htslib's coordinate limit `HTS_POS_MAX` = 9223372034707292159 is refused (`ArgumentException`), as samtools does.[4]
- Instances move the stream position and are not thread-safe; the caller owns the stream.

## 4. Algorithm

### 4.1 High-Level Steps

1. Build: scan the bytes once with the `fai_build_core` state machine, recording offset, line bases and line width of the first line of each record and checking every later line.[3]
2. Write / read: format or parse the five or six columns.[1][3]
3. Fetch: parse the region, clamp it to the sequence length, seek with the formula of 2.2, keep graphic bytes until the requested count, optionally reverse-complement.[3][4][5]

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Build index | O(n) | O(s) | n file bytes, s sequences |
| Read / write index | O(s) | O(s) | |
| Fetch | O(r) | O(r) | r bases in the region; one seek (BGZF: plus at most one block) |
| Build `.gzi` | O(n) | O(b) | b blocks; decompresses the file once |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [IndexedFasta.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/IndexedFasta.cs)

- `IndexedFasta.BuildIndex(Stream)` / `BuildIndex(string)`: build the index.
- `IndexedFasta.WriteFai(...)` / `ReadFai(...)`: `.fai` text.
- `IndexedFasta.Fetch(name, start, end, reverseComplement)` / `Fetch(region, reverseComplement)`: region fetch.
- `FaiEntry`: one index line.
- [GziIndex.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/GziIndex.cs): `Build`, `Read`, `Write` of the `.gzi`; blocks are read with the existing [BgzfReader](../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/BgzfReader.cs).

**MCP tools** (Parsers server, over workspace file handles of [Workspace_Helper.md](../Mcp/Workspace_Helper.md)): [`fasta_build_index`](../../mcp/tools/parsers/fasta_build_index.md) and [`fasta_fetch_region`](../../mcp/tools/parsers/fasta_fetch_region.md) ([IndexedFastaTools.cs](../../../src/Seqeron/Mcp/Seqeron.Mcp.Parsers/Tools/IndexedFastaTools.cs)).

### 5.2 Current Behavior

- `BuildIndex(string)` counts offsets in the UTF-8 bytes of the text without a byte-order mark; for a file on disk use the stream overload.
- `ReadFai` decides FASTA or FASTQ from the first line (htslib is told by its caller) and refuses negative numbers and trailing characters in a numeric column, which `sscanf` would accept.
- The reverse complement is delegated to `SequenceExtensions.ReverseComplementKeepingCase`.
- `FastaParser` is not used: it has no byte offsets and does not keep the line structure. The suffix tree is not used either: access is by coordinate, not by pattern.
- A NUL byte ends a name, as in htslib (names are C strings).
- `fasta_fetch_region` uses `<fasta>.fai` (and `<fasta>.gzi` for BGZF) if it exists and otherwise indexes in memory without writing; it returns at most `maxBases` bases (default 65,536, at most 1,048,576) and flags truncation. `fasta_build_index` also writes the `.gzi` of a BGZF file and does not replace an existing file unless asked.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- The five / six column format, the seek formula, clamping, the region grammar with braces and number forms, and the reverse-complement table.[1][3][4][5]
- BGZF input and the `.gzi` format, written byte for byte as samtools / `bgzip -r` do.[6]
- The refusals of `fai_build_core`, including omission of an empty record before another one and first-wins for duplicate names.[3]

**Intentionally simplified:**

- None.

**Not implemented:**

- samtools output formatting (FASTA wrapping of results, `/rc` name suffix, FASTQ quality output, region files); **users should rely on:** `samtools faidx` / `fqidx`.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | A start below 1 is refused | Deviation | samtools 1.19 returns an empty sequence for `name:0-N` and `name:-`, and the whole sequence for `name:0` | accepted | Evidence, assumption A2 |
| 2 | An empty last record is refused, an empty middle record omitted | Assumption | such records cannot be fetched | accepted | mirrors htslib 1.19; assumption A3 |
| 3 | A name that is not valid UTF-8 is refused | Deviation | samtools indexes such names as bytes; a .NET string cannot hold them unchanged | accepted | Evidence, assumption A8 |
| 4 | A number too large for 64 bits saturates | Deviation | htslib overflows a signed integer (undefined behaviour) | accepted | such a start is refused |
| 5 | A sparse `.gzi` is read forward from the listed block | Deviation | htslib refuses an offset past the block | accepted | same bytes |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| CRLF line ends | LINEWIDTH = LINEBASES + 2; no `\r` in results | graphic bytes only[3] |
| Shorter last line, or no final newline | accepted | [1][3] |
| Region past the end / starting past the end | truncated / empty | `fai_get_val`[3] |
| `name` and `name:1-2` both in the index | the unbraced form is refused as ambiguous | [4] |
| Duplicate names | the first record is used | [2] |
| BGZF without the end-of-file block, or with empty blocks | read | htslib warns and reads[6] |
| Plain gzip | refused | [3] |

### 6.2 Limitations

The index is trusted: a `.fai` that is stale but still within the file size returns wrong bases without an error, as in samtools; rebuild it after changing the file. One fetched sequence must fit in a .NET string. The MCP tools hash the input files for their provenance record, so a call takes time proportional to the file size. Research-grade, alpha, not for clinical or diagnostic use.

## 7. Examples and Related Material

### 7.1 Worked Example

The published `faidx.5` example (LF line ends) has sequences `one` (66 bases, lines of 30) and `two` (28 bases, lines of 14), indexed as `one 66 5 30 31` and `two 28 98 14 15`.[1] Base 31 of `one` (p = 30) is at byte `5 + 1 * 31 + 0 = 36`.

```csharp
using var stream = File.OpenRead("ref.fa");
IReadOnlyList<FaiEntry> index = IndexedFasta.BuildIndex(stream);
File.WriteAllText("ref.fa.fai", IndexedFasta.WriteFai(index));
string window = new IndexedFasta(stream, index).Fetch("one:31-40");
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [IndexedFasta_BuildIndex_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/IndexedFasta_BuildIndex_Tests.cs), [IndexedFasta_Fai_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/IndexedFasta_Fai_Tests.cs), [IndexedFasta_Fetch_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/IndexedFasta_Fetch_Tests.cs), [IndexedFasta_Bgzf_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/IndexedFasta_Bgzf_Tests.cs), [IndexedFastaToolTests.cs](../../../tests/Seqeron/Seqeron.Mcp.Parsers.Tests/IndexedFastaToolTests.cs)
- Evidence: [IO-FAIDX-001-Evidence.md](../../../docs/Evidence/IO-FAIDX-001-Evidence.md)
- Related algorithms: [FASTA_Parsing](FASTA_Parsing.md), [FASTQ_Parsing](FASTQ_Parsing.md)

## 8. References

1. samtools/htslib. 2023. faidx(5): an index enabling random access to FASTA and FASTQ files (htslib 1.19). https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.5
2. samtools. 2023. samtools-faidx(1) (samtools 1.19). https://raw.githubusercontent.com/samtools/samtools/1.19/doc/samtools-faidx.1
3. samtools/htslib. 2023. faidx.c (htslib 1.19). https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.c
4. samtools/htslib. 2023. hts.c, `hts_parse_region` (htslib 1.19). https://raw.githubusercontent.com/samtools/htslib/1.19/hts.c
5. samtools. 2023. faidx.c, reverse-complement table (samtools 1.19). https://raw.githubusercontent.com/samtools/samtools/1.19/faidx.c
6. samtools/htslib. 2023. bgzf.c (htslib 1.19). https://raw.githubusercontent.com/samtools/htslib/1.19/bgzf.c
