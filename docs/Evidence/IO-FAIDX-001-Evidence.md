# Evidence Artifact: IO-FAIDX-001

**Test Unit ID:** IO-FAIDX-001
**Algorithm:** Indexed FASTA random access: `.fai` index build / write / read and 1-based region fetch (samtools faidx, htslib faidx)
**Date Collected:** 2026-12-23

Scope note: research-grade, alpha, not for clinical or diagnostic use. There is no primary paper for the `.fai` format; the authority is the htslib specification text (faidx.5), the htslib reference source and the samtools tool itself (ranks 2 and 3). The SAM specification (SAMv1.tex, opened) contains no `.fai` definition; it only fixes the 1-based coordinate convention of `@SQ SN/LN` which faidx.5 cross-references.

---

## Online Sources

### htslib `faidx.5` - "faidx - Fasta index file" (format specification man page, htslib 1.19)

**URL:** https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.5
**Retrieved by:** curl (client name `Seqeron-review/1.0`) from raw.githubusercontent.com
**Accessed:** 2026-12-23
**Authority rank:** 2 (official specification of the format by its maintainers)

**Key Extracted Points:**

1. **Columns (verbatim table):** "NAME Name of this reference sequence; LENGTH Total length of this reference sequence, in bases; OFFSET Offset in the FASTA/FASTQ file of this sequence's first base; LINEBASES The number of bases on each line; LINEWIDTH The number of bytes in each line, including the newline; QUALOFFSET Offset of sequence's first quality within the FASTQ file". Five TAB-delimited columns for FASTA, six for FASTQ.
2. **OFFSET:** "in bytes starting from zero, of the first base of this reference sequence, i.e., of the character following the newline at the end of the header line".
3. **LINEBASES / LINEWIDTH:** "the number of bases in each of the sequence lines that form the body of this reference sequence, apart from the final line which may be shorter"; LINEWIDTH counts bytes "thus differing from LINEBASES in that it also counts the bytes forming the line terminator".
4. **NAME rule:** "The samtools implementation uses the first word of the '>' header line text (i.e., up to the first whitespace character, having skipped any initial whitespace after the '>') as the NAME column."
5. **Well-formedness:** "all of its sequence lines must be the same length, apart from the final sequence line which may be shorter. (While this sequence line length must be the same within each sequence, it may vary between different reference sequences in the same FASTA file.)" and "the newline characters present must be consistent, at least within each reference sequence" (LF or CRLF).
6. **Published worked example (verbatim):** FASTA `>one` (66 bases as 30+30+6 on 3 lines) and `>two another chromosome` (28 bases as 14+14). LF: `one 66 5 30 31` / `two 28 98 14 15`. CRLF: `one 66 6 30 32` / `two 28 103 14 16`.
7. **FASTQ:** six columns; "Quality lines must be wrapped at the same length as the corresponding sequence lines." QUALOFFSET is "the first character following the newline at the end of the '+' line".
8. NAME and LENGTH "contain the same data as would appear in the SN and LN fields of a SAM @SQ header".

### samtools `samtools-faidx.1` (man page, samtools 1.19)

**URL:** https://raw.githubusercontent.com/samtools/samtools/1.19/doc/samtools-faidx.1
**Retrieved by:** curl (`Seqeron-review/1.0`), raw.githubusercontent.com
**Accessed:** 2026-12-23
**Authority rank:** 2 (official tool documentation)

**Key Extracted Points:**

1. "If no region is specified, faidx will index the file and create <ref.fasta>.fai on the disk. If regions are specified, the subsequences will be retrieved and printed to stdout in the FASTA format."
2. "The input file can be compressed in the BGZF format." `--gzi-idx FILE`: "compressed file index (used with .gz files)". (The `.gzi` is a BGZF block index, outside this unit's text-FASTA scope; offsets in `.fai` stay uncompressed-stream offsets: oracle row `bgzf_basic`.)
3. "The sequences in the input file should all have different names. If they do not, indexing will emit a warning about duplicate sequences and retrieval will only produce subsequences from the first sequence with the duplicated name."
4. `-n INT`: line wrapping length of the output, "If zero, this means do not line wrap. Defaults to the line length in the input file."
5. `-i, --reverse-complement`: "Output the sequence as the reverse complement. When this option is used, '/rc' will be appended to the sequence names." (`--mark-strand` changes that suffix.)
6. `-r`: "Read regions from a file. Format is chr:from-to, one per line."
7. FASTQ ("`--fastq`", `samtools fqidx`): extracted subsequences in FASTQ.

### htslib `faidx.h` - public API documentation (htslib 1.19)

**URL:** https://raw.githubusercontent.com/samtools/htslib/1.19/htslib/faidx.h
**Retrieved by:** curl, raw.githubusercontent.com
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation header, documentation comments)

**Key Extracted Points:**

1. Column definition for FASTA: "line length: number of bases per line (excluding `\n`)"; "binary line length: number of bytes, including `\n`"; "offset: number of bytes to skip to get to the first base from the beginning of the file, including the length of the sequence description string (`>chr ..\n`)".
2. `fai_fetch(fai, reg, &len)`: "Region in the format "chr2:20,000-30,000"; len = -2 if seq not present, -1 general error". "To work around ambiguous parsing issues, eg both "chr1" and "chr1:100-200" are reference names, quote using curly braces. Thus "{chr1}:100-200" and "{chr1:100-200}" disambiguate the above example."
3. `faidx_fetch_seq(fai, name, p_beg_i, p_end_i)`: positions are "(zero-based)" with an inclusive end; `fai_parse_region` returns "beg (0 based)" and "end ... one past last of the region (0 based)".
4. `fai_adjust_region`: "adjusts the values of beg and end if they fall outside the boundaries of the sequence. If beg > end, it will be set to end."
5. `faidx_seq_len64` returns "-1 if not present".

### htslib `faidx.c` (reference implementation, tag 1.19) - `fai_build_core`, `fai_retrieve`, `fai_save`, `fai_get_val`

**URL:** https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.c
**Retrieved by:** curl, raw.githubusercontent.com
**Accessed:** 2026-12-23
**Authority rank:** 3 (original tool source)

**Key Extracted Points (read from the opened source):**

1. **Index line layout** (`fai_save`): `name \t len \t seq_offset \t line_blen \t line_len [\t qual_offset]` where, in the C variable naming, `line_blen` = bases per line (written as column 4) and `line_len` = bytes per line (column 5); six columns only for FASTQ.
2. **Name** (`IN_NAME`): leading whitespace skipped, then characters up to the first whitespace form the name; the rest of the header line is skipped; `seq_offset = bgzf_utell` right after the header line's `\n`.
3. **Line scan** (`IN_SEQ`): for each sequence line, `ll` counts every byte read plus the terminating newline (so `\r` is counted in the byte width), `cl` counts only `isgraph` bytes (so `\r`, space and tab are not bases); `seq_len += cl`. First line sets `line_len = ll`, `char_len = cl`.
4. **Uneven lines:** a later line with `ll > line_len` -> error "Different line length in sequence '%s'" (index refused). A line with `ll < line_len` ends the record (state OUT_READ); any further sequence line is then "Format error, unexpected X". Hence only the last line may be shorter.
5. **Blank lines:** in OUT_READ a `\n` (or `\r\n`) is skipped; a bare `\r` not followed by `\n` is a format error. A blank line between records or at EOF is accepted; a blank line inside a record ends it and the next sequence line is an error.
6. **No newline at EOF:** the last line is still counted (`ll++` after the loop), the index is written; the fetch of the last bases works.
7. **Empty record:** `read_done` is set only when a sequence line is seen. At the next `>` the previous record is inserted only if `read_done`; an empty record in the middle is therefore silently absent from the index, and an empty LAST record (or an empty file, or a header-only file) makes the build fail (`goto fail`). Confirmed by the oracle on htslib 1.19 and on the htslib bundled with pysam 1.24.
8. **Mixed formats** `>` after `@` and vice versa: error. Characters other than `>`/`@`/newline outside a record (e.g. text before the first header): "Format error, unexpected ...".
9. **Duplicates** (`fai_insert_index`): "Ignoring duplicate sequence" warning; the first record is kept, the later one is dropped from the index.
10. **Retrieval** (`fai_retrieve`): seek to `offset + beg / line_blen * line_len + beg % line_blen` (`line_blen` = bases per line, `line_len` = bytes per line in the C naming), then read bytes and keep only `isgraph` bytes until `end - beg` bases are collected; fails with "unexpected end of file" if the file is shorter than the index claims.
11. **Clamping** (`fai_get_val`): `if (beg >= len) beg = len; if (end >= len) end = len; if (beg > end) beg = end;` -> a region starting after the sequence end yields an empty sequence (not an error), a region extending past the end is truncated.
12. **Lookup failure:** unknown name -> "Reference %s not found in FASTA file, returning empty sequence", `len = -2`.
13. **fai reader** (`fai_load3_format`): name = text up to the first whitespace; `sscanf` of four (FASTA) or five (FASTQ) unsigned integers; otherwise "Could not understand FASTA index"; a 4-number line read as FASTQ -> "Possibly this is a FASTA index".

### htslib `hts.c` - `hts_parse_region` / `hts_parse_decimal` and `hts.h` documentation (tag 1.19)

**URL:** https://raw.githubusercontent.com/samtools/htslib/1.19/hts.c and https://raw.githubusercontent.com/samtools/htslib/1.19/htslib/hts.h
**Retrieved by:** curl, raw.githubusercontent.com
**Accessed:** 2026-12-23
**Authority rank:** 3

**Key Extracted Points:**

1. "the supplied string expects 1 based inclusive coordinates, but the returned coordinates start from 0 and are half open".
2. Without `HTS_PARSE_LIST`, commas inside numbers are ignored (`1,234,567` = 1234567) - `HTS_PARSE_THOUSANDS_SEP` is forced on.
3. Without `HTS_PARSE_ONE_COORD` (the samtools convention used by faidx): `X:100` = `X:100-<end of chromosome>`. The code also accepts `X:-100` as `X:1-100` ("interpret chr:-100 as chr:1-100") and `X:100-` as `X:100-<end>` (`if (*end == 0) *end = HTS_POS_MAX`).
4. No colon -> whole sequence. Name containing a colon: the whole string is first tried as a name; if it is a name AND the part before the last colon is also a name, "Range is ambiguous. Use {%s} or {%.*s}%s instead" (error). Curly braces quote the name: `{chr1}:100-200`, `{chr1:100-200}`.
5. The name part is split at the LAST colon (`hts_memrchr`), so names such as `HLA-DRB1*12:17` work if they are in the index.
6. `if (*beg >= *end) return NULL;` -> a region with start > end is rejected (oracle: `chr1:5-3` -> samtools reports the region as not found, exit non-zero).
7. `Coordinates must be > 0` error exists, but only on a branch that `chr:0-N` does not reach: the oracle shows samtools 1.19 returns an EMPTY sequence with the warning "Zero length sequence" for `chr1:0-5` (behaviour of the tool, not a documented contract; see ASSUMPTION A2).

### samtools `faidx.c` (tool source, tag 1.19) - output writing, `-i` reverse complement

**URL:** https://raw.githubusercontent.com/samtools/samtools/1.19/faidx.c
**Retrieved by:** curl, raw.githubusercontent.com
**Accessed:** 2026-12-23
**Authority rank:** 3

**Key Extracted Points:**

1. **Header:** `>` + the region string exactly as typed + (`/rc` when `-i`, default). Sequence lines wrapped at the given width (`-n`), default the file's own line length (`fai_line_length` = LINEBASES), 0/negative-undefined -> no wrap.
2. **Complement table** (`comp_base[256]`): `A<->T, C<->G, U->A, B<->V, D<->H, K<->M, R<->Y, S->S, W->W, N->N`, each letter in both cases with its case kept (`a->t`, `n->n` ...); every other byte (including `E F I J L O P Q X Z`, digits, `-`, `*`, `.`) maps to itself. The reverse complement reverses the already-fetched sequence and complements each base (`reverse_complement`, i<=j loop).
3. For `-i` on a zero-length sequence nothing is reversed.
4. Warnings on stderr (exit status 0): "Truncated sequence" (region extends past the end), "Zero length sequence" (region wholly past the end or degenerate).
5. FASTQ (`-f`): quality is reversed (not complemented) with `-i`.

### pysam 0.24.1 (htslib-based Python binding; PyPI)

**URL:** https://pypi.org/project/pysam/ (package installed; `pysam.FastaFile.fetch`, `pysam.faidx`)
**Retrieved by:** pip (already installed in the sandbox), version recorded by the oracle
**Accessed:** 2026-12-23
**Authority rank:** 3 (independent binding to the same C library, bundled samtools 1.24)

**Key Extracted Points:**

1. `FastaFile.fetch(reference, start, end)` is 0-based half-open; `fetch(region=...)` parses the region string with htslib. The oracle requires pysam and the samtools CLI to return identical sequences for every region pysam can parse, and the `.fai` built by `pysam.faidx` (bundled newer samtools/htslib) to be byte-identical to the apt samtools 1.19 `.fai` for every FASTA case (`fai_pysam_agrees` is true for all of them).
2. pysam's region parser deviates from the samtools CLI for `chr:5`, `chr:-5`, `chr:5-`, `{name}` and comma-grouped numbers (rows with `pysam_agrees` false in the oracle): for those the samtools CLI row is the reference.

### SAM specification SAMv1.tex (hts-specs master)

**URL:** https://raw.githubusercontent.com/samtools/hts-specs/master/SAMv1.tex
**Retrieved by:** curl, raw.githubusercontent.com
**Accessed:** 2026-12-23
**Authority rank:** 1 (standard)

**Key Extracted Points:** opened and searched: it contains no definition of the `.fai` file (no occurrence of "fai" as an index format); it only fixes that positions are 1-based and that `@SQ SN/LN` hold the name and length (the `.fai` NAME/LENGTH columns equal them per faidx.5). Nothing in it is used beyond that coordinate convention.

### Unreachable / not used

- en.wikipedia.org, ncbi.nlm.nih.gov, europepmc (blocked by the network policy). No GitHub-hosted htslib `docs/` pages beyond the files above were needed.
- None for BGZF / `.gzi` (sourced below, 2026-12-23 review).

### htslib `bgzf.c`, `bgzip.c`, `hts.h` (tag 1.19) - BGZF, `.gzi`, coordinate limit (added by the independent review)

**URL:** https://raw.githubusercontent.com/samtools/htslib/1.19/bgzf.c (also `bgzip.c`, `htslib/bgzf.h`, `htslib/hts.h`)
**Retrieved by:** curl (`Seqeron-review/1.0`), raw.githubusercontent.com
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation)

**Key Extracted Points:**

1. `bgzf_index_dump_hfile`: writes `noffs - 1` as uint64, then for entries 1..noffs-1 `caddr`, `uaddr` as uint64 (little-endian; `ed_is_big` swaps). `bgzf_index_load_hfile` restores entry 0 as (0, 0).
2. `bgzf_read_block`: empty blocks are skipped (`if (count) break;`) before `bgzf_index_add_block`, so only non-empty blocks are listed.
3. `bgzf_useek`: binary search for the last entry with `uaddr <= uoffset`, seek to its `caddr`, read the block, `offset = uoffset - uaddr`; an offset past the block is an error.
4. `faidx.c fai_build3_core`: a compressed input gets a `.gzi` next to the `.fai`; a plain-gzip input fails with "Cannot index files compressed with gzip, please use bgzip". `fai_load3_core`: a BGZF file needs the `.gzi` (created when missing).
5. `hts.h`: `#define HTS_POS_MAX ((((int64_t)INT_MAX)<<32)|INT_MAX)` = 9223372034707292159. `hts.c`: the default end is `HTS_POS_MAX` and `if (*beg >= *end) return NULL`, so a larger open-ended start is refused (confirmed with samtools 1.19.2: `s:9223372034707292159` exit 0, `...160` exit 1). `push_digit` is `10 * i + digit` without an overflow check.
6. `bgzf.c check_header`: a BGZF block is gzip with FEXTRA whose subfield at offset 12 is `BC`.

**Oracle (rows `bgzf`, `gzip` of `samtools_faidx_oracle.jsonl.gz`):** five BGZF files (records split across blocks, empty and leading empty blocks, no EOF block, FASTQ, a `bgzip` multi-block file) with the `.fai`, `.gzi` (equal to the `bgzip -r` output) and fetched regions of samtools 1.19.2, and the refusal of a plain gzip file. Independent differential run (not committed): 1200 random BGZF files, `.fai` and `.gzi` byte-identical and 12000 regions equal.

---

## Documented Corner Cases and Failure Modes

### From faidx.5

1. **CRLF files:** LINEWIDTH is LINEBASES + 2 (`one 66 6 30 32`); OFFSET shifts by the extra `\r` in each header line (6 instead of 5).
2. **Per-record line width:** may differ between records, must be uniform within one record except the last line.
3. **NAME = first word:** description after the first whitespace is dropped from the index.

### From htslib faidx.c / hts.c

1. **Uneven line widths inside one record (later line longer)** -> index refused ("Different line length").
2. **Short line followed by another sequence line, or a blank line inside a record** -> index refused ("Format error, unexpected").
3. **Text before the first `>`; zero-byte file; header-only file; empty LAST record** -> index refused.
4. **Empty record in the middle** -> omitted from the index (silent).
5. **Duplicate names** -> first kept, later ignored with a warning.
6. **Region wholly beyond the sequence** -> empty result (not an error); **region crossing the end** -> truncated.
7. **Unknown sequence name** -> failure (`len = -2`).
8. **start > end** -> region rejected.
9. **`name:start` (no end)** -> to the end of the sequence; **`name:-end`** -> from 1; **`name:start-`** -> to the end; **thousands commas** allowed.
10. **Ambiguous name vs. range** -> error unless quoted with `{}`.
11. **No final newline** -> still indexed and fetchable.
12. **Reverse complement keeps case and passes unknown letters through; `U` becomes `A`.**

---

## Test Datasets

### Dataset: `samtools_faidx_oracle.jsonl.gz` (generated here)

**Source:** tools/review/oracles/B27/iofaidx_oracle.py running `samtools faidx` / `samtools fqidx` 1.19.2 (htslib 1.19; Ubuntu package) on 23 constructed inputs, cross-checked against pysam 0.24.1 (bundled samtools 1.24). Committed: `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Samtools/samtools_faidx_oracle.jsonl.gz` (3.3 KB; no third-party or patient data; byte-reproducible - the script was run twice and the outputs compared).

| Row id | What it exercises | Oracle `.fai` |
|--------|-------------------|---------------|
| `basic_uneven_last` | width 10, last line 3 bases, description on title | `chr1 23 19 10 11` / `chr2 15 51 10 11` |
| `last_line_full` | length multiple of the width | `s 20 3 10 11` |
| `crlf` | CRLF | `c1 23 10 10 12` / `c2 4 44 4 6` |
| `faidx5_example_lf` / `_crlf` | the published faidx.5 example | `one 66 5 30 31`, `two 28 98 14 15` / `one 66 6 30 32`, `two 28 103 14 16` (equal to the man page) |
| `empty_sequence_mid` | empty record between two others | `a 4 3 4 5` / `b 4 18 4 5` (no `empty` line) |
| `empty_sequence_last`, `err_header_only`, `err_empty_file`, `err_no_header`, `err_width_longer`, `err_width_short_in_middle`, `err_blank_line_inside` | refused inputs | status `error` |
| `case_iupac` | lower case, N, IUPAC | `m 29 3 10 11` |
| `revcomp_table` | every letter once, for `-i` | `t 55 3 55 56` |
| `long_name` | 200-char name + tab/space description | `x*200 10 237 8 9` / `short 2 278 2 3` |
| `no_final_newline`, `single_line`, `duplicate_names`, `blank_lines_between`, `ambiguous_names` | corner cases above | see file |
| `fastq_basic` | `samtools fqidx` | `r1 10 6 10 11 19` / `r2 3 34 3 4 40` |
| `bgzf_basic` | BGZF copy of `basic_uneven_last` | identical `.fai`; `.gzi` of 8 bytes |

Every fetch row stores region string, `rc` flag, status, the printed header and the unwrapped sequence. Expected values for the tests are read from this file at test run time (no copy in the test source except the faidx.5 example and hand computations).

### Dataset: hand computation of OFFSET/LINEBASES/LINEWIDTH (written out)

`>chr1 first record\n` is 19 bytes (`>chr1 first record` = 18 characters + `\n`) so OFFSET = 19; chr1 sequence lines `ACGTACGTAC\n` are 11 bytes -> three lines (10+10+3 bases) = 11+11+4 = 26 bytes -> next header `>chr2\n` starts at 45 (6 bytes) -> chr2 OFFSET = 45 + 6 = 51; LINEBASES 10, LINEWIDTH 11, LENGTH 23 and 15. This reproduces the oracle row `chr1 23 19 10 11`, `chr2 15 51 10 11` without any tool.

---

## Assumptions

1. **ASSUMPTION A1: API surface** - `IndexedFasta`, `FaiEntry`, method names and overloads are this project's own design (no standard prescribes a C# API). Semantics are fixed by the sources above; names are not.
2. **ASSUMPTION A2: region start 0 and other non-positive starts** - htslib 1.19 returns an empty sequence with a warning for `chr:0-N` (an accident of `beg = -1` pass-through, contradicting its own "Coordinates must be > 0" message). We reject start < 1 with `ArgumentOutOfRangeException` (deliberate, documented deviation; the tool's own message states the intended contract).
3. **ASSUMPTION A3: empty record handling** - the library mirrors htslib 1.19 (and the newer bundled 1.24): an empty record in the middle is not indexed, an empty last record fails. This is the behaviour of the reference tool, not a documented specification statement; it is kept to stay byte-compatible with `.fai` files that samtools writes.
4. **ASSUMPTION A4: region beyond the end** - samtools returns an empty sequence (exit 0, warning); this unit returns an empty string for a start beyond the end and truncates a crossing end (same, from `fai_get_val`). No exception, because the tool does not fail; a warning channel is not part of the API.
5. **A5 (retired)** - BGZF/`.gzi` random access was first left out; the independent review implemented it from `bgzf.c`.

8. **ASSUMPTION A8: non-UTF-8 names** - htslib treats names as bytes. A .NET `string` cannot hold invalid UTF-8 unchanged (two such names would collapse into one), so `BuildIndex` refuses them. A NUL byte ends a name, as for a C string.
6. **ASSUMPTION A6: `--mark-strand` variants** (`sign`, `custom`) and `-r` region files are CLI conveniences; the API offers a boolean reverse-complement flag and a string/coordinate fetch. The header suffix `/rc` is the CLI's presentation concern, not the library's.
7. **ASSUMPTION A7: very long sequences** - the `.fai` integers are unsigned 64-bit (LENGTH, OFFSET) and 32-bit (LINEBASES, LINEWIDTH) per `sscanf` formats in `fai_load3_format`; the library uses `long`/`int` and rejects larger values.

---

## Recommendations for Test Coverage

1. **MUST Test:** `.fai` columns of the faidx.5 worked example, LF and CRLF - Evidence: faidx.5 EXAMPLE (verbatim), oracle rows `faidx5_example_lf/_crlf`.
2. **MUST Test:** uneven last line / full last line / no final newline / single line / description + tab in the title / 200-character name - Evidence: faidx.5 points 3-4, faidx.c points 2-3 and 6, oracle rows.
3. **MUST Test:** refusal of inconsistent line widths, blank line inside a record, data before the first header, empty input, header-only input, empty last record - Evidence: faidx.c points 4-5, 7-8, oracle `err_*` rows.
4. **MUST Test:** empty record in the middle is absent from the index - Evidence: faidx.c point 7 + oracle `empty_sequence_mid` (ASSUMPTION A3 for policy).
5. **MUST Test:** `Fetch(name,start,end)` equals the oracle sequence for regions crossing line ends, single bases, whole sequence, last base, CRLF files - Evidence: faidx.c `fai_retrieve`, oracle fetch rows.
6. **MUST Test:** clamping: end beyond length truncates, start beyond length yields empty, unknown name fails, start > end fails - Evidence: faidx.c `fai_get_val`, hts.c `*beg >= *end`, oracle rows.
7. **MUST Test:** region string grammar: `name`, `name:start-end`, `name:start`, `name:start-`, `name:-end`, thousands commas, `{name}:a-b`, ambiguity error - Evidence: hts.c / hts.h, oracle rows.
8. **MUST Test:** reverse complement of a fetched region equals the oracle `-i` output for every letter of the complement table, case preserved - Evidence: samtools faidx.c `comp_base`, oracle `revcomp_table`.
9. **MUST Test:** `WriteFai` then `ReadFai` round-trips; written text equals the oracle `.fai` byte for byte (LF terminators, TAB separators) - Evidence: faidx.c `fai_save`, `fai_load`.
10. **MUST Test:** FASTQ index has six columns with the oracle QUALOFFSET values - Evidence: faidx.5, `fastq_basic`.
11. **SHOULD Test:** duplicate names: first record kept - Evidence: samtools-faidx.1, faidx.c point 9.
12. **SHOULD Test:** `ReadFai` rejects malformed lines (fewer than 5 columns for FASTA, non-numeric) - Evidence: faidx.c point 13.
13. **SHOULD Test:** `Fetch` on an index whose length exceeds the real file fails (truncated file) - Evidence: `fai_retrieve` "unexpected end of file".
14. **COULD Test:** index of a 100 kb synthetic sequence at width 60/61 matches hand-derived offsets; property: fetching every window of the oracle sequence equals the substring.
15. **COULD Test:** `chr:0-5` documented deviation (reject) - Evidence: ASSUMPTION A2.

---

## References

1. htslib faidx.5, "Fasta index file". https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.5
2. samtools-faidx(1), samtools 1.19. https://raw.githubusercontent.com/samtools/samtools/1.19/doc/samtools-faidx.1
3. htslib faidx.h (1.19). https://raw.githubusercontent.com/samtools/htslib/1.19/htslib/faidx.h
4. htslib faidx.c (1.19). https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.c
5. htslib hts.c / hts.h (1.19), `hts_parse_region`. https://raw.githubusercontent.com/samtools/htslib/1.19/hts.c
6. samtools faidx.c (1.19). https://raw.githubusercontent.com/samtools/samtools/1.19/faidx.c
7. Sequence Alignment/Map Format Specification (SAMv1). https://raw.githubusercontent.com/samtools/hts-specs/master/SAMv1.tex
8. pysam 0.24.1. https://pypi.org/project/pysam/

---

## Change History

- **2026-12-23**: Initial documentation (B27, U1/U2).
- **2026-12-23**: Independent review (U8): BGZF / `.gzi` added; `HTS_POS_MAX`, NUL and non-UTF-8 names.
