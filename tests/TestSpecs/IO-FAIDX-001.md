# Test Specification: IO-FAIDX-001

**Test Unit ID:** IO-FAIDX-001
**Area:** IO
**Algorithm:** Indexed FASTA / FASTQ (`.fai` build, write, read; 1-based region fetch; reverse complement) - research-grade, alpha, not for clinical or diagnostic use
**Status:** ☑ Complete (U5 green; independent Stage A/B review pending)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | htslib faidx.5 (fai format spec + worked example) | 2 | https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.5 | 2026-12-23 |
| 2 | samtools-faidx(1) | 2 | https://raw.githubusercontent.com/samtools/samtools/1.19/doc/samtools-faidx.1 | 2026-12-23 |
| 3 | htslib faidx.h | 3 | https://raw.githubusercontent.com/samtools/htslib/1.19/htslib/faidx.h | 2026-12-23 |
| 4 | htslib faidx.c (`fai_build_core`, `fai_retrieve`, `fai_get_val`) | 3 | https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.c | 2026-12-23 |
| 5 | htslib hts.c / hts.h (`hts_parse_region`) | 3 | https://raw.githubusercontent.com/samtools/htslib/1.19/hts.c | 2026-12-23 |
| 6 | samtools faidx.c (`comp_base`, output) | 3 | https://raw.githubusercontent.com/samtools/samtools/1.19/faidx.c | 2026-12-23 |
| 7 | samtools 1.19.2 / htslib 1.19 and pysam 0.24.1 run as oracle | 3 | tools/review/oracles/B27/iofaidx_oracle.py -> TestData/Samtools/samtools_faidx_oracle.jsonl.gz | 2026-12-23 |
| 8 | SAMv1.tex (coordinate convention only; has no `.fai` definition) | 1 | https://raw.githubusercontent.com/samtools/hts-specs/master/SAMv1.tex | 2026-12-23 |

Full extraction: `docs/Evidence/IO-FAIDX-001-Evidence.md`.

### 1.2 Key Evidence Points

1. `.fai` = NAME LENGTH OFFSET LINEBASES LINEWIDTH (+ QUALOFFSET for FASTQ), TAB separated, one line per record, in file order - faidx.5, faidx.c `fai_save`.
2. OFFSET is the zero-based byte offset of the first base (after the header line's newline); LINEWIDTH counts the line terminator bytes, so CRLF gives LINEBASES + 2 - faidx.5 + worked example.
3. NAME = text of the header up to the first whitespace - faidx.5.
4. Only the last line of a record may be shorter; a longer later line is an error - faidx.5, faidx.c.
5. Fetch position of 0-based base `p`: `OFFSET + p / LINEBASES * LINEWIDTH + p % LINEBASES` - faidx.c `fai_retrieve`.
6. Region strings are 1-based inclusive; `name`, `name:a-b`, `name:a`, `name:a-`, `name:-b`, thousands commas, `{name}` quoting - hts.c / hts.h.
7. Out-of-range ends are clamped; a start beyond the end gives an empty sequence; unknown name fails; start > end is rejected - faidx.c `fai_get_val`, hts.c.
8. Reverse complement uses the IUPAC table of samtools `comp_base`, keeps case, `U -> A`, other bytes unchanged - samtools faidx.c.

### 1.3 Documented Corner Cases

CRLF files; differing widths between records; uneven last line; last line exactly full; no final newline; blank lines between records; empty record (mid: omitted; last: refused); duplicate names (first wins); header with description / tab; 200-char name; single-line sequence; ambiguity of `chr1` vs `chr1:100-200` (braces). Details: Evidence "Documented Corner Cases".

### 1.4 Known Failure Modes / Pitfalls

1. Counting `\r` as a base: LINEBASES must count only graphic bytes - faidx.c (`isgraph`).
2. Using LINEBASES where LINEWIDTH belongs in the seek formula (the C code names the two the other way round, `line_blen`/`line_len`) - faidx.c; the oracle fixes the column order.
3. Treating `name:start` as a single base (bcftools `ONE_COORD` convention) instead of "to the end" (samtools convention) - hts.h.
4. Off-by-one between 1-based inclusive region and 0-based half-open internals - hts.h.
5. Silently accepting a record with ragged lines (would give wrong offsets for later bases) - faidx.c.

---

## 2. Canonical Methods Under Test

Proposed public API (`src/Seqeron/Algorithms/Seqeron.Genomics.IO/IndexedFasta.cs`, namespace `Seqeron.Genomics.IO`):

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `BuildIndex(string fastaText)` / `BuildIndex(Stream)` -> `IReadOnlyList<FaiEntry>` | `IndexedFasta` | **Canonical** | the htslib `fai_build_core` state machine on bytes; FASTA and FASTQ; throws `FormatException` for refused inputs. Does not reuse `FastaParser` (it has no byte offsets and drops line structure) |
| `WriteFai(IEnumerable<FaiEntry>)` -> `string` / `WriteFai(TextWriter, ...)` | `IndexedFasta` | **Canonical** | TAB / LF text, 5 or 6 columns |
| `ReadFai(string)` / `ReadFai(TextReader)` -> `IReadOnlyList<FaiEntry>` | `IndexedFasta` | **Canonical** | `FormatException` on malformed lines |
| `Fetch(string name, long start, long end, bool reverseComplement = false)` | `IndexedFasta` (instance over `Stream` + entries) | **Canonical** | 1-based inclusive; clamped; `KeyNotFoundException` for unknown name |
| `Fetch(string region, bool reverseComplement = false)` | `IndexedFasta` | **Canonical** | region grammar of `hts_parse_region` (samtools convention) |
| region parser | `IndexedFasta` | **Internal** (private) | ambiguity / braces / commas; tested through `Fetch(region)` |
| `FaiEntry(string Name, long Length, long Offset, int LineBases, int LineWidth, long? QualOffset)` | record | **Internal** | value record; equality tested through the others |
| reverse complement | `SequenceExtensions.ReverseComplementKeepingCase` (canonical, B01) | **Delegate** | reused per DUP_MAP section 8; 1-2 tests prove delegation and the samtools table (M8) |

Reuse check (DUP_MAP.md): the canonical reverse complement is `SequenceExtensions` (`ReverseComplementKeepingCase`, IUPAC, case kept, non-IUPAC unchanged); `FastaParser` parses text only and stays untouched. No other `.fai` / indexed-FASTA code exists on the branch (grep `faidx|\.fai` in src/ empty at the time of writing).

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | For every indexed record, `Fetch(name, 1, Length)` equals the record's sequence with line breaks (LF or CRLF) removed | Yes | faidx.c `fai_retrieve`; oracle full-sequence fetch |
| INV-2 | `Fetch(name,a,b)` equals `Substring(a-1, b-a+1)` of the unwrapped sequence for 1 <= a <= b <= Length | Yes | hts.h 1-based inclusive; oracle |
| INV-3 | `Fetch(name,a,b,true)` equals `RevComp(Fetch(name,a,b))` | Yes | samtools faidx.c `write_output` |
| INV-4 | Reverse complement is an involution on the IUPAC letters (not on non-IUPAC letters, which are fixed points, and `U`, which maps to `A`) | Yes | samtools `comp_base` table |
| INV-5 | `ReadFai(WriteFai(x))` equals `x` | Yes | faidx.c `fai_save` / `fai_load` |
| INV-6 | For a valid index, `LineWidth - LineBases` is the terminator length (1 for LF, 2 for CRLF) for every record with at least one full line | Yes | faidx.5 |
| INV-7 | Sum of `Length` equals the count of graphic bytes of all sequence lines | Yes | faidx.c `seq_len += cl` |
| INV-8 | `Offset` of record k+1 is greater than `Offset` of record k + the byte size of record k (offsets strictly increase, file order kept) | Yes | faidx.5 "sorted according to this column" ("typically") |
| INV-9 | Output length of `Fetch` never exceeds `end - start + 1` and is `max(0, min(end, Length) - start + 1)` | Yes | faidx.c `fai_get_val` |
| INV-10 | `BuildIndex` is a pure function of the bytes (same text -> equal list) | Yes | determinism |

---

## 4. Test Cases

Oracle file: `OracleData.ReadRows("samtools_faidx_oracle.jsonl")` (rows `row="case"`, key `id`; `fetches[]` hold region, rc, status, seq). Class files: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/IndexedFasta_BuildIndex_Tests.cs`, `IndexedFasta_Fai_Tests.cs` (Write/Read), `IndexedFasta_Fetch_Tests.cs`.

### 4.1 MUST Tests (Required - every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | faidx.5 example, LF | index of the man-page FASTA | `one 66 5 30 31`, `two 28 98 14 15` | faidx.5 EXAMPLE; oracle `faidx5_example_lf` |
| M2 | faidx.5 example, CRLF | same with CRLF | `one 66 6 30 32`, `two 28 103 14 16` | faidx.5 EXAMPLE; oracle `faidx5_example_crlf` |
| M3 | uneven last line, description | `basic_uneven_last` | `chr1 23 19 10 11`, `chr2 15 51 10 11`; NAME has no description | Evidence hand computation; oracle |
| M4 | last line exactly full; no final newline; single-line 80 bases | oracle rows `last_line_full`, `no_final_newline`, `single_line` | `s 20 3 10 11`; `e 14 3 10 11`; `one 80 5 80 81` | oracle; faidx.c point 6 |
| M5 | long name + tab/space description | 200-char name | `x*200 10 237 8 9`, `short 2 278 2 3` | oracle `long_name`; faidx.5 NAME rule |
| M6 | blank lines between records / at EOF | ignored | `a 6 3 4 5`, `b 2 15 2 3` | oracle `blank_lines_between`; faidx.c point 5 |
| M7 | refused inputs | `err_width_longer`, `err_width_short_in_middle`, `err_blank_line_inside`, `err_no_header`, `err_empty_file`, `err_header_only`, `empty_sequence_last` | `FormatException` for each | oracle status `error`; faidx.c points 4,5,7,8 |
| M8 | empty record in the middle | `empty_sequence_mid` | list has `a`, `b` only (2 entries) | oracle; faidx.c point 7; ASSUMPTION A3 |
| M9 | duplicate names | `duplicate_names` | one entry `d 4 3 4 5`; fetch returns first record `AAAA` | samtools-faidx.1; oracle |
| M10 | FASTQ index | `fastq_basic` | `r1 10 6 10 11 19`, `r2 3 34 3 4 40`, six columns in `WriteFai` | faidx.5; oracle |
| M11 | WriteFai bytes | `WriteFai(BuildIndex(x))` equals the oracle `fai` text for every ok FASTA/FASTQ case | byte-equal (TAB, LF, trailing LF) | faidx.c `fai_save`; oracle `fai` |
| M12 | ReadFai round-trip | `ReadFai(oracle fai)` then `WriteFai` | text unchanged; entries equal `BuildIndex` result | faidx.c `fai_load`; INV-5 |
| M13 | Fetch equals oracle (forward) | every ok non-rc fetch row of the cases `basic_uneven_last`, `last_line_full`, `crlf`, `case_iupac`, `long_name`, `no_final_newline`, `single_line`, `blank_lines_between`, `faidx5_example_*` whose region is of the form `name` or `name:a-b` with 1<=a<=b | sequence equals oracle `seq` (covers line-boundary crossings `chr1:10-11`, `chr1:5-15`, single bases `chr1:1-1`, last base `chr1:23-23`, whole sequence) | faidx.c `fai_retrieve`; oracle |
| M14 | Clamping and empty | `chr1:20-100` -> `TACG`; `chr1:24-30` -> empty string; `s:19-25` -> `GT` | equal oracle | faidx.c `fai_get_val`; oracle |
| M15 | Unknown name / start > end | `chrX`, `chrX:1-5`, `chr1:5-3` | `KeyNotFoundException` for unknown names, `ArgumentException` for start > end (oracle status `error`) | faidx.c point 12; hts.c `*beg >= *end` |
| M16 | Region grammar | `chr1:5` -> to end `ACGTACGTACGTACGTACG`; `chr1:-5` -> `ACGTA`; `chr1:5-` -> to end; `chr1:1,0-1,5` -> `CGTACG`; `{chr1}:2-4` -> `CGT` | equal oracle (samtools CLI rows) | hts.c / hts.h; oracle |
| M17 | Ambiguous name | `ambiguous_names`: `chr1:100-200` -> `FormatException`; `{chr1:100-200}` -> `TTTTGGGG`; `{chr1}:100-200` -> empty (start beyond 8); `chr1` -> `ACGTACGT` | equal oracle | hts.c ambiguity branch; faidx.h |
| M18 | Reverse complement table | `revcomp_table` fetch with rc | equal oracle `.../rc` seq (the whole 55-character string is read from the oracle file; it starts `.*-zxqpoljifeZXQPOLJIFErwbsynkmdhvaa`) | samtools faidx.c `comp_base`; oracle |
| M19 | Reverse complement of regions | every ok rc fetch row of M13's cases | equal oracle (`chr1:1-1/rc` -> `T`, `chr2:1-15` rc -> `GTTTTCCGGGGAAAA`, `m:1-4` rc -> `acgt` ...) | samtools; INV-3 |
| M20 | Case, N, IUPAC preserved | `case_iupac` forward fetch | `acgtNNNNnnACGTRYKMSWbdhvBDHVu` | oracle |
| M21 | CRLF never leaks | fetch of `crlf` rows has no `\r`; LineWidth = LineBases + 2 | equal oracle | faidx.c (`isgraph`); INV-6 |
| M23 | `.fai` of BGZF input | five BGZF oracle cases | equal samtools `.fai` | faidx.c `fai_build3_core`; oracle `bgzf` rows |
| M24 | `.gzi` build / read / write | same cases | bytes equal samtools; entries `3, 16, 29, 39` for `split_records` | bgzf.c `bgzf_index_dump_hfile`; oracle |
| M25 | Fetch from BGZF, with and without `.gzi` | block-crossing regions | equal samtools | bgzf.c `bgzf_useek`; oracle |
| M26 | plain gzip | `plain_gzip` | refused, message names bgzip | faidx.c; oracle `gzip` row |
| M27 | coordinate limit | start at / above `HTS_POS_MAX` | empty / `ArgumentException` | hts.h; samtools 1.19.2 |
| M22 | null / empty arguments | `BuildIndex(null)`, `Fetch(null,...)`, `ReadFai(null)` | `ArgumentNullException` | .NET convention in sibling IO classes (ASSUMPTION A1) |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | `ReadFai` malformed | line with 4 columns, non-numeric column, 5-column line inside a 6-column (FASTQ) index (the format is that of the first line: there is no format argument) | `FormatException` | faidx.c point 13 |
| S2 | `ReadFai` whitespace | `a\t\t4\t3\t4\t5\n` (doubled TAB) | one entry `a 4 3 4 5` | faidx.c `fai_read` (`sscanf`); samtools 1.19 fetches with that index |
| S3 | Fetch on truncated file | index claims more bases than the stream has | `InvalidDataException` | `fai_retrieve` "unexpected end of file" |
| S4 | Start 0 / negative start | `chr1:0-5`, `Fetch("chr1",0,5)` | `ArgumentOutOfRangeException` | ASSUMPTION A2 (deviation from tool quirk) |
| S5 | FASTQ fetch | `r1:3-7` -> `GTACG` via sequence offsets | equal oracle | oracle `fastq_basic` |
| S6 | bgzip case | `.fai` of `bgzf_basic` equals that of the text; text-stream Fetch uses it | equal oracle rows | oracle |
| S7 | INV-1..INV-3 on all oracle cases | substring law over every (a,b) of a 23-base record | equal | invariants |
| S8 | Mixed `>` / `@` | `>a`, `AC`, blank line, `@b` FASTQ record (the blank line matters: a `@` line directly after a sequence line is read as sequence) | `FormatException` | faidx.c point 8 |
| S9 | Stream reuse | two successive fetches give independent results | equal | determinism |
| S10 | UTF-8 byte offsets | non-ASCII header: `>\u00e9 x` / `>b` | `\u00e9 4 6 4 5`, `b 2 14 2 3` | faidx.5 OFFSET in bytes; samtools 1.19.2 |
| S11 | Six-column line in a FASTA index | first line 5 columns, a later one 6 | accepted, sixth column ignored | faidx.c `fai_read` (`sscanf` reads 4 for FASTA); samtools 1.19.2 |
| S12 | `hts_parse_decimal` number forms | `s:1e1`, `s:2-0.005k`, `s:1k`, `s:`, `s:-0` | equal samtools 1.19.2 | hts.c |
| S13 | Malformed range text | `chr1:2-3x`, `chr1:abc`, `chr1:5-abc`, `{chr1` | `FormatException` | hts.c `hts_parse_region` |
| S14 | malformed `.gzi` | short, impossible count, out of range, descending | `InvalidDataException` | bgzf.c `bgzf_index_load_hfile` |
| S15 | sparse `.gzi` | no entries for a multi-block file | equal samtools | deviation 5 of the algorithm doc |
| S16 | partial reads | one byte per `Read` | equal samtools | Stream contract |
| S17 | BGZF errors | `.gzi` for plain text, truncated block, index past end | typed exceptions | bgzf.c, faidx.c |
| S18 | NUL in name | `>a\0x` then `>a` | `a 4 5 4 5` | samtools 1.19.2 |
| S19 | non-UTF-8 name | bytes 0x80, 0x81 | `FormatException` | ASSUMPTION A8 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | 100 kb synthetic | seeded sequence, width 60 and 61 (CRLF), hand-derived offsets | `Offset`, `Length` match arithmetic; windows equal substrings | seeded |
| C2 | Whitespace-only lines inside sequence | spaces are not bases (`isgraph`) | LENGTH counts graphic bytes only; LINEWIDTH counts all bytes | faidx.c point 3; `>a\nAC GT\nAC GT\nA\n` -> `a 9 3 4 6` (hand computation, confirmed with samtools 1.19 on 2026-12-23) |
| C3 | Width differs between records | record A width 4, record B width 7 | both indexed | faidx.5 |
| C4 | Name with colon | `HLA-DRB1*12:17`-style name present in index | `name` fetch works, `name:1-3` splits at the last colon | hts.c point 5 (hand-built) |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

New unit. No existing test file touches `.fai` or indexed FASTA (grep `faidx|\.fai` in tests/ and src/ at the time of writing). `FastaParser_*_Tests.cs` cover text parsing only and stay unchanged.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M27, S1-S19, C1-C4 | ✅ Covered | written in U4 (red), green in U5; S10-S13 added in U5; M23-M27, S14-S19 in the independent review (red first) |

### 5.3 Consolidation Plan

- **Canonical files:** `Unit/IO/IndexedFasta_BuildIndex_Tests.cs` (M1-M10, M22, S8, C2, C3), `Unit/IO/IndexedFasta_Fai_Tests.cs` (M11, M12, S1, S2), `Unit/IO/IndexedFasta_Fetch_Tests.cs` (M13-M21, S3-S7, S9, C1, C4).
- **Review addition:** `Unit/IO/IndexedFasta_Bgzf_Tests.cs` (M23-M27, S14-S19).
- **Remove:** nothing.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| IndexedFasta_BuildIndex_Tests.cs | build/refusals | 25 test cases |
| IndexedFasta_Fai_Tests.cs | write/read | 11 test cases |
| IndexedFasta_Fetch_Tests.cs | region fetch + rc | 40 test cases |
| IndexedFasta_Bgzf_Tests.cs | BGZF, .gzi, limits | 34 test cases |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | all | ❌ | U4 tests, U5 `IndexedFasta.cs` | ✅ Done |

**Total items:** 1
**✅ Done:** 1 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

All M, S and C rows are covered; 0 failing, 0 skipped (targeted filter `FullyQualifiedName~IndexedFasta_`: TOTAL passed).
In addition (not a committed test) a seeded differential run in U5 compared `BuildIndex` with `samtools faidx` / `fqidx` 1.19.2 on 4000 random small inputs (2852 indexed, 1148 refused) and `Fetch(region)` on 738 regions: no difference outside the ASSUMPTION A2 region starts (`name:0`, `name:0-N`, `name:-`).

---

## 6. Assumption Register

**Total assumptions:** 5 used by tests (A1-A5; the Evidence file also lists A6, A7, which influence no test row)

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | C# API names, `ArgumentNullException` for null (the sources define no C# API) | M22, section 2 |
| A2 | start < 1 rejected (htslib 1.19 returns an empty sequence for `chr:0-N` and `chr:-`, and the whole sequence for `chr:0`) | S4 |
| A3 | empty middle record omitted / empty last record refused, mirroring htslib 1.19 and the bundled 1.24 | M7, M8 |
| A8 | names that are not UTF-8 are refused | S19 |
| A4 | beyond-the-end gives empty string without exception (tool exit 0) | M14 |

---

## 7. Open Questions / Decisions

1. Exact exception types for refused regions are our choice (`FormatException` for malformed index/region syntax, `KeyNotFoundException` unknown name, `ArgumentException` for start > end, `ArgumentOutOfRangeException` for start < 1); the oracle only fixes success vs failure.
2. If the owner prefers permissive indexing of empty records (index them with LENGTH 0) instead of mirroring samtools (A3), M7/M8 change; the default here is byte-compatibility with samtools.
3. BGZF support (`.gzi` block seek) is part of the unit since the independent review (bgzf.c).
4. MCP binding (U7): done with workspace handles (`fasta_build_index`, `fasta_fetch_region`).
