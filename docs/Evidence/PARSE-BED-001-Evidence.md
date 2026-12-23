# PARSE-BED-001: BED File Parsing — Evidence Document

**Test Unit ID:** PARSE-BED-001  
**Created:** 2026-02-05  
**Algorithm Group:** FileIO  
**Status:** Complete

---

## 1. Primary Sources

### 1.1 UCSC Genome Browser BED Format Specification (Authoritative)
**Source:** https://genome.ucsc.edu/FAQ/FAQformat.html#format1

#### Key Specifications:
1. **Columns**: BED has 3 required fields and 9 optional fields (12 total)
2. **Required Fields (BED3)**:
   - `chrom`: Chromosome/scaffold name (e.g., chr3, chrY)
   - `chromStart`: Start position (0-based)
   - `chromEnd`: End position (not included in display)
3. **Optional Fields (BED4-BED12)**:
   - `name`: Feature name
   - `score`: Score 0-1000 (used for grayscale display)
   - `strand`: "+" or "-" or "."
   - `thickStart`: Start of thick region (e.g., start codon)
   - `thickEnd`: End of thick region (e.g., stop codon)
   - `itemRgb`: RGB color (R,G,B format)
   - `blockCount`: Number of blocks (exons)
   - `blockSizes`: Comma-separated list of block sizes
   - `blockStarts`: Comma-separated list of block starts (relative to chromStart)

#### Coordinate System (Critical):
- **chromStart**: 0-based (first base is 0)
- **chromEnd**: 1-based, non-inclusive
- Example: "chr1:1-100" in browser = chromStart=0, chromEnd=100 spans bases 0-99
- **Zero-length features**: chromStart == chromEnd (used for insertions)

#### Block Constraints (BED12):
- First blockStart must be 0
- Final blockStart + final blockSize must equal chromEnd - chromStart
- Blocks may not overlap

#### Header Lines:
- Lines starting with "track " are track headers
- Lines starting with "browser " are browser control lines
- Lines starting with "#" are comments
- Headers only valid in custom tracks, not for bedToBigBed conversion

### 1.2 Wikipedia BED Format Article
**Source:** https://en.wikipedia.org/wiki/BED_(file_format)

#### Additional Specifications:
- Tab separation recommended for compatibility
- Space separation also allowed
- All rows in a file must have same number of columns
- Formal specification published 2021 by GA4GH (BEDv1.pdf)

### 1.3 BEDTools Manual (Usage Reference)
**Source:** Quinlan & Hall (2010), BEDTools Manual v4

#### Interval Operations:
- **Merge**: Combine overlapping intervals
- **Intersect**: Find overlapping regions between two BED files
- **Subtract**: Remove overlapping regions
- **Complement**: Find regions not covered

---

## 2. Test Data from Sources

### 2.1 UCSC Example - BED12 with blocks
```
chr22 1000 5000 cloneA 960 + 1000 5000 0 2 567,488, 0,3512
chr22 2000 6000 cloneB 900 - 2000 6000 0 2 433,399, 0,3601
```

### 2.2 UCSC Example - BED9 with RGB colors
```
chr7    127471196  127472363  Pos1  0  +  127471196  127472363  255,0,0
chr7    127475864  127477031  Neg1  0  -  127475864  127477031  0,0,255
```

### 2.3 Edge Case: Zero-length insertion
```
chr1    0    0    insertion_before_first_base
```
Per UCSC: "chromStart=0, chromEnd=0 to represent an insertion before the first nucleotide"

---

## 3. Documented Corner Cases

### 3.1 Coordinate System Issues
| Case | chromStart | chromEnd | Interpretation |
|------|------------|----------|----------------|
| First 100 bases | 0 | 100 | Bases 0-99 (100 bases) |
| Single base at pos 1 | 0 | 1 | Base 0 only |
| Insertion point | 5 | 5 | Zero-length, insertion at position 5 |

### 3.2 Score Clamping
- UCSC: "A score between 0 and 1000"
- Scores outside this range should be clamped

### 3.3 Block Validation (BED12)
- blockCount must match number of items in blockSizes and blockStarts
- First blockStart must be 0
- Blocks must not overlap
- Sum of last blockStart + last blockSize must equal feature length

### 3.4 Strand Values
- Valid: "+", "-", "."
- "." indicates no strand or strand unknown

### 3.5 Delimiter Handling
- Tab-separated preferred
- Space-separated allowed but may cause issues with names containing spaces

---

## 4. Known Failure Modes

1. **Invalid coordinates**: chromStart > chromEnd (except zero-length)
2. **Non-numeric coordinates**: Characters in coordinate fields
3. **Insufficient columns**: Fewer than 3 columns
4. **Block mismatch**: blockCount doesn't match actual block arrays
5. **Block overflow**: blockStarts[n] + blockSizes[n] exceeds feature length
6. **Invalid strand**: Characters other than +, -, .

---

## 5. Established Testing Methodologies

### 5.1 From BEDTools Test Suite
- Round-trip parsing (parse → write → parse)
- Interval arithmetic correctness
- Edge case coverage for zero-length features
- Chromosome name normalization

### 5.2 From UCSC Browser
- Header line skipping
- Track/browser line handling
- Comment line filtering

---

## 6. Implementation Notes

### Validation Rules Enforced (per UCSC FAQ)
| Rule | Source Quote | Implementation |
|------|-------------|----------------|
| chromStart ≤ chromEnd | "chromStart and chromEnd can be identical, creating a feature of length 0" | `ParseLine` returns null if chromStart > chromEnd |
| Score range [0, 1000] | "A score between 0 and 1000" | `Math.Clamp(s, 0, 1000)` |
| Strand values | "Either '.' (=no strand) or '+' or '-'" | Only +/-/. accepted |
| Column consistency | "The number of fields per line must be consistent" | Auto mode enforces first-line column count |
| First blockStart = 0 | "the first blockStart value must be 0" | Rejects lines where blockStarts[0] ≠ 0 |
| Final block reaches end | "final blockStart position plus the final blockSize value must equal chromEnd" | Rejects lines where last block doesn't reach feature end |
| No block overlap | "Blocks may not overlap" | Rejects lines where blockStarts[i] < blockStarts[i-1] + blockSizes[i-1] |
| blockCount matches arrays | "number of items in this list should correspond to blockCount" | Rejects lines where array lengths ≠ blockCount |

---

## 7. Deviations and Assumptions

See section 9 (B20 review, 2026-12-22). The earlier "None" was not accurate: the parser accepted negative coordinates,
ignored an explicit `BedFormat`, did not validate strand/thick/itemRgb/block lists, compared chromosome names
case-insensitively, and the interval operations differed from bedtools (F12-F20 below).

## 8. References

1. Kent WJ, et al. (2002). "The Human Genome Browser at UCSC". Genome Research. 12(6): 996–1006. doi:10.1101/gr.229102
2. UCSC Genome Browser FAQ - Data File Formats. https://genome.ucsc.edu/FAQ/FAQformat.html
3. Quinlan AR, Hall IM (2010). BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics. 26(6): 841-842.
4. GA4GH BED v1.0 Specification (2021). https://samtools.github.io/hts-specs/BEDv1.pdf
5. Wikipedia - BED (file format). https://en.wikipedia.org/wiki/BED_(file_format)
6. GA4GH BEDv1, `BEDv1.tex`, https://raw.githubusercontent.com/samtools/hts-specs/master/BEDv1.tex (opened 2026-12-22).
7. UCSC kent `src/lib/basicBed.c` (`loadAndValidateBedOpts`), https://raw.githubusercontent.com/ucscGenomeBrowser/kent/master/src/lib/basicBed.c (opened 2026-12-22); `bedToBigBed` binary, hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64 (run 2026-12-22).
8. bedtools 2.31.1 (Debian/Ubuntu package), run 2026-12-22.

---

## 9. B20 review addendum (2026-12-22) — oracle runs

Sources opened: BEDv1.tex (full text: field table, coordinates, display attributes, blocks, sorting, whitespace, track
files); UCSC FAQ `FAQformat.html#format1` (fetched); kent `basicBed.c` `loadAndValidateBedOpts` (read); `bedToBigBed`
(run as a black-box validator: `bedToBigBed -type=bedN in.bed chrom.sizes out.bb`, chr1 size 100000); bedtools
2.31.1 (run); Biopython 1.89 `Seq.reverse_complement`.

### 9.1 bedToBigBed accept/reject (type, line → result)

| type | line (tabs shown as →) | result |
|---|---|---|
| bed3 | `chr1→-5→10` | REJECT "Unsigned integer may not begin with minus sign" |
| bed3 | `chr1→+5→10` | REJECT "Expecting number field 2" |
| bed3 | `chr1→→0→10` | ACCEPT (`[ \t]+` separator) |
| bed6 | `chr1→0→10 n 0 +` | ACCEPT (mixed separators) |
| bed6 | `chr1→0→10` | REJECT "Expecting 6 words … got 3" |
| bed6 | score 5000 / -1 / `.` / 5.5 | REJECT (score range / not an integer) |
| bed6 | strand `x`, `++` | REJECT "Expecting + or - or . in strand" |
| bed8 | thick 150/120 | REJECT "thickStart after thickEnd" |
| bed8 | thick 50/150, 100/250 (feature 100-200) | REJECT "out of range" |
| bed8 | thick 0/0 | ACCEPT |
| bed9 | itemRgb `256,0,0` / `255,0` / `red` | REJECT |
| bed9 | itemRgb `0`, `255,0,0,` | ACCEPT |
| bed12 | itemRgb `1,2,3,4`, `16711680` | ACCEPT |
| bed12 | blockSizes `-5,90` / `10,,90` / `10,abc`; blockCount 0 / `x`; blockStarts `+0`; `10,0` + `0,100` | REJECT |
| bed12 | `10,90,` + `0,10,`; `50,50` + `0,50`; `10,0,90` + `0,10,10`; space-separated UCSC example | ACCEPT |
| bed6+4 | narrowPeak `chr1 9356 9456 . 0 . 182 5.0945 -1 50` | ACCEPT (bed10 / bed8 REJECT) |
| bed3+3 | `chr1 10 20 x 5000 q` | ACCEPT (fields 4-6 custom) |

### 9.2 bedtools 2.31.1

- `merge` on `0-10, 10-20, 25-30`: default `0 20 / 25 30`; `-d -1` `0 10 / 10 20 / 25 30`; `-d 4` `0 20 / 25 30`; `-d 5` `0 30`.
- `merge -s -c 6 -o distinct` on `0-10 +, 5-20 -, 8-30 +, 25-40 -, 31-35 +`: `0 30 + / 5 20 - / 25 40 - / 31 35 +`; with `-d 2`: `0 35 + / 5 20 - / 25 40 -`. `.`-strand records are dropped by `-s`; BED3 input with `-s` gives no output.
- `merge` of two BED12 records `chr1 100 200 …` and `chr1 150 300 …`: `chr1 100 300` (BED3).
- `sort | merge` of `chr1 0 10, Chr1 5 20, chr1 15 30`: `Chr1 5 20 / chr1 0 10 / chr1 15 30`; `intersect chr1:0-10 × CHR1:5-8`: nothing.
- `intersect -a A -b B` with A = `0-10 a 5 +, 20-30 b 6 -, 40-50 c 7 .`, B = `5-25 x -, 28-29 w +, 45-48 z .`: `5 10 a 5 + / 20 25 b 6 - / 28 29 b 6 - / 45 48 c 7 .`; `-s`: `20 25 b 6 -`; `subtract`: `0 5 a / 25 28 b / 29 30 b / 40 45 c / 48 50 c`.
- `intersect -a "chr1 10 30" -b "chr1 20 40 B2 9 -"`: `chr1 20 30` (A's fields only).
- `slop -s -l 50 -r 5`: `100-200 +` → `50 205`; `100-200 -` → `95 250`; `10-20 +` → `0 25`.
- `getfasta -s` on `ACGTacgtNNRYacgT`, [2,14): `-` → `gtRYNNacgtAC` (= Biopython reverse_complement), `+` → `GTacgtNNRYac`.
- Zero-length convention (kept as a documented difference): `merge` of `25-30` and `30-30` → `25 31`; `intersect` of `0-10` with `10-10` → `10 10`.
- `sort` order equals `LC_ALL=C sort -k1,1 -k2,2n -k3,3n` for chromosomes `chra, chr_, chrA, chr10, chr2, chr1`: `chr1, chr10, chr2, chrA, chr_, chra`.

## 10. Audit R1-WP6 (A1-17, A1-21a)

### 10.1 64-bit coordinates

bedtools 2.31.1 on `chr1 3000000000 5000000000` and `chr1 4000000000 9223372036854775807` keeps both values (`merge` gives `chr1 3000000000 9223372036854775807`); `9223372036854775808` and `18446744073709551615` are rejected. Differential run (150 random file pairs, offsets 0 to 2^63-10000; merge -d -1/0/7, merge -s, intersect, intersect -s, subtract, slop -s; 1,200 comparisons, 0 differences). `intersect` was run with `-sorted` (its binned index does not return on such positions); `subtract` was compared after removing the common offset because bedtools 2.31.1 prints corrupted (32-bit wrapped) coordinates for it there.

### 10.2 bigBed

Sources: kent `src/lib/bigBed.c` (`bigBedIntervalQuery`), `bbiRead.c`, `cirTree.c`, `bPlusTree.c`, `utils/bigBedToBed`. Oracles: UCSC `bedToBigBed` v2.10 / `bigBedToBed` / `bigBedInfo` binaries. Differential run: 81 files (71,630 items; BED3, BED3+2, BED6, BED6+4, BED9, BED12; 1-200 chromosomes; `-blockSize` 2/4/256, `-itemsPerSlot` 1/3/512, with and without `-unc`), whole-file output, autoSql, records and 3,240 region queries equal to `bigBedToBed`, 0 differences. A field-by-field byte-swapped (big-endian) copy gives identical `bigBedToBed` output and is read identically.

## 11. Audit R2-WP3 (A2-12, A2-13)

- Zero-length widening: bedtools 2.31.1 (run; source `Record.cpp` `adjustZeroLength`). `merge` of `10-20, 20-20, 30-40` gives `10 21 / 30 40`; of `0-0, 1-5, 50-50` gives `-1 5 / 50 50`; `intersect` of those A records with `15-25` gives `15 20 / 20 20`, swapped `15 20 / 19 21`; `subtract` gives `10 15 / 30 40`, swapped `21 25`. Differential: 250 random inputs each for merge (-d -1/0/1/3), merge -s, intersect, intersect -s, subtract, 0 differences.
- Strict score: `bedToBigBed` v2.10 rejects `1001, -1, 1.5, ., abc, +5, 1e2`, empty, `2147483648`, ` 5`; accepts `0, 1000, 007, -0, -00, 0000000001000`.
- bigBed summaries: kent `bigBedSummary`, `bigBedNamedItems`, `bigBedInfo` and pyBigWig 0.3.30; kent `bbiRead.c` (`bbiSummaryArray`), `rangeTree.c`. 8 seeds x 1,000 summaries (all types, zoom and item paths, compressed and not, up to 60,000 items) and 40 name queries per file, 0 differences; pyBigWig header summary equal.
- autoSql: AutoSql grammar (kent `asParse.c`), `basicBed.c` `loadAndValidateBed`; `bedToBigBed -as` on 2,400 random rows, 0 differences in accept/reject.

## 12. Audit R2-WP4 (A2-15): bigBed writing

Sources: kent `bedToBigBed.c`, `bbiWrite.c`, `bPlusTree.c`, `cirTree.c`, `rangeTree.c`, `basicBed.c` (raw.githubusercontent.com). Oracle: `tools/review/oracles/B20/writers_crosscheck.py bigbed` (UCSC `bedToBigBed` v2.10, `bigBedToBed`, `bigBedInfo`, pyBigWig 0.3.30): 43 cases (BED3-BED15 and BED6+4 with autoSql, 1-300 chromosomes, 1-100,000 items, zero-length and nested items, `-blockSize` 2-256, `-itemsPerSlot` 1-512, `-extraIndex`), every `-unc` file byte-identical; compressed files equal in `bigBedInfo`, `bigBedToBed`, pyBigWig entries and zoom records. Kent defects found: BED15 `expScores` truncated to the first value; zoom reduction `int` wrap (1999999500 -> 3705030704).

## 13. Audit R3-WP2 (A3-3, A3-4, A3-5): bedToBigBed input and options

Sources: kent `utils/bedToBigBed/bedToBigBed.c` (v2.10), `lib/linefile.c` (`lineFileNext`, `lineFileNextReal`, `lineFileChopNext`, `lineFileChopCharNext`, `lineFileRemoveInitialCustomTrackLines`), `lib/common.c` (`chopByWhite`, `chopByChar`, `startsWithWord`), `lib/bbiWrite.c`, `lib/basicBed.c` (`BED_ALLOW_1BP_OVERLAP`), `lib/twoBit.c` (`twoBitChromHash`), `lib/bbiAlias.c` (raw.githubusercontent.com). Oracle: `tools/review/oracles/B20/writers_crosscheck.py bedinput bigbed` with `LC_ALL=C`: 495 input cases (260 accepted by `bedToBigBed`, all `-unc` outputs byte-identical; 235 rejected, all rejected by the writer) over `-tab`, `-sort`, `-type`, `-allow1bpOverlap`, `-sizesIs2Bit` (both versions and byte orders), `-sizesIsChromAliasBb`; the 43 bigBed cases of section 12 stay byte-identical; 0 differences.

Observed `bedToBigBed` behaviour: without `-tab` `chr1 0 10 <TAB>` is BED3 and a trailing tab after a name is ignored; with `-tab` the empty fourth column gives BED4; empty input fails without `-type` and gives an empty bigBed with it; track lines fail in the second pass; a data line with leading white space aborts the zoom pass (assertion); in tab mode a later CR of a mixed file stays in the last column.

## Audit R3-WP4 (bigBed input)

Opened: kent `bedToBigBed.c` (`writeBlocks`), `basicBed.c` (`loadAndValidateBedExt`, `BED_FIX_SCORE`), `linefile.c`
(`getDecompressor`, `lineFileDecompress`, `getFileNameFromHdrSig`). `bedToBigBed` 2.10 run on the inputs:
suffix decides decompression; `gzip -dc` fails on truncation and trailing data, not on zero padding; a two-entry zip
fails; `-fixScores` leaves a last-column score unchanged and writes 0 over a custom column 5. .NET 10 `GZipStream`
returns 169 bytes of a truncated 10,000-byte member without error and ignores trailing data.
`writers_crosscheck.py bedinput`: 571 cases (306 accepted, 265 rejected by the binary), 0 differences.

## Truncated input (B20 R3-WP5, F131-F133)

`bgzip` output (FEXTRA field) was rejected as corrupt; a zlib bigBed block cut short was returned as partial data.
