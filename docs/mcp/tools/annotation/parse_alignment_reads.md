# parse_alignment_reads

Parse BED / BEDPE / SAM / ELAND / ELANDMULTI / ELANDEXPORT / BOWTIE / BAM / BAMPE (SAM text or binary BAM) into call_peaks intervals (MACS3 `-f` parsers).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `parse_alignment_reads` |
| **Method ID** | `EpigeneticsAnalyzer.ParseBedReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Parses the text formats of MACS3 3.1.0 `Parser.py` (`BEDParser`, `BEDPEParser`, `SAMParser`, `ELANDResultParser`, `ELANDMultiParser`, `ELANDExportParser`, `BowtieParser`) and the paired-end rule of `-f BAMPE` on SAM text: leading `track`/`browser`/`#` lines are skipped; BED uses the start as the 5' end of a `+` (or strand-less) read and the end for `-`; SAM drops reads with flag bits 2820 and unpaired-in-pair reads, and a reverse read's 5' end is POS-1 plus the M/D/N/X/= lengths of its CIGAR; BEDPE yields fragments with the mean fragment length as the tag size. Checked against `macs3 callpeak -f BED/BEDPE/SAM` peaks and `tag size` on six simulated inputs. Documented deviations: empty lines are ignored (MACS3 crashes on interior blank lines) and a BED row with end <= start is a format error. MACS3 3.1.0 `SAMParser` raises `TypeError` on every reverse-strand read; the reverse-strand SAM rule is therefore checked through `samtools view -b` and `macs3 -f BAM`, which share the flag filter and 5' end rule. 

Added formats (`format` values): `ELAND` keeps the unique codes `U0`/`U1`/`U2` (5' end `pos-1` for `F`, `pos+len-1` for `R`, `.fa` cut); `ELANDMULTI` keeps lines whose `x:y:z` hit counts add to at most 1 and whose single hit is `chrom.fa:posSTRANDm`; `ELANDEXPORT` takes chromosome = field 10, position = field 12, strand = field 13, read = field 8 (alignment lines have more than 12 fields and a position); `BOWTIE` takes `+` offset / `-` offset + length. For these four the tag size is the mean sequence length of the first 10 lines whose length is positive (MACS3 `tsize()`, which counts unaligned ELAND lines too). `BAMPE` reads SAM text with the `_bam_load_petrack` rule: the single-read flag filter of SAM (so only the first mate of a proper pair is kept), fragment = `[min(POS, PNEXT) - 1, + |TLEN|)`, reference names kept as they are; the tag size is the mean fragment length. Checked against `macs3 callpeak -f ELAND/ELANDEXPORT/BOWTIE/BAMPE` (peaks, tag size, `filterdup` 5' ends) on eight simulated inputs (BAMPE through `samtools view -b`). MACS3 3.1.0 defects not copied: `ELANDMULTI` raises `TypeError` on every line with 4 or more fields (the oracle runs its BED parser on the file the documented format denotes), `BOWTIE` aborts on a reference name containing `.fa` and on a file with fewer than 10 lines (the `.fa` suffix is cut here, as in the other parsers), and `BAMPE` stores garbage fragments such as `(-1,-1)` for single-end reads and `TLEN 0` records (a format error here). `BAM` and `BAMPE` also read a **binary BAM file** given as base64 in `bamBase64` (decoded by `BamReader`, `IO/BamReader.cs`, whose records equal `samtools view -h` on 57 BAM files): `BAM` is `macs3 callpeak -f BAM` (`_bam_load_fwtrack`: flag filter 2820 and the paired-read rules, records with reference `*` (`refID = -1`) dropped, a minus-strand read's 5' end is `pos` plus the `M D N = X` reference length, reference names kept as they are (the SAM text parser cuts `.fa`), reads without sequence kept; the tag size is `BAMParser.tsize`: the mean `l_seq` of the first 10 records of the file whether kept or not, so unmapped records at the top count), and `BAMPE` is the `_bam_load_petrack` rule above. Checked against `macs3 callpeak -f BAM / BAMPE` (peaks, tag size, totals, `filterdup` 5' ends) on seven BAM files made by `samtools view -b` and `macs3 hmmratac -f BAMPE` (see `call_hmmratac`).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.PeakCalling.Parsers.cs#L40](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PeakCalling.Parsers.cs#L40)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `text` | string | No (default "") | File text (in the given format; for BAMPE without `bamBase64` the SAM text of a paired-end BAM); ignored for BAM and for BAMPE with `bamBase64` |
| `format` | string | No (default "BED") | Format: BED, BEDPE, SAM, ELAND, ELANDMULTI, ELANDEXPORT, BOWTIE, BAM (binary, needs `bamBase64`) or BAMPE (SAM text, or binary with `bamBase64`) |
| `bamBase64` | string | No | The BAM file bytes as base64 (formats BAM and BAMPE) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `reads[]` | object | `chromosome`, `start`, `end`, `reverseStrand` - ready for `call_peaks` |
| `tagSize` | integer | Tag size MACS3 derives from the file |
| `pairedEnd` | boolean | true for BEDPE and BAMPE (fragments): pass as `pairedEnd` to `call_peaks` |
| `count` | integer | Number of intervals |

## Errors

| Code | Message |
|------|---------|
| 1001 | text is empty or has no reads; BAM without `bamBase64` |
| 1003 | Malformed line, strand, BAM bytes or unknown format |

## Examples

### Example: Two BED reads, one per strand

```json
{"tool": "parse_alignment_reads", "arguments": {"text": "chr1\t100\t136\tr1\t0\t+\nchr1\t300\t340\tr2\t0\t-\n", "format": "BED"}}
```

**Response:**
```json
{"reads": [{"chromosome": "chr1", "start": 100, "end": 136, "reverseStrand": false}, {"chromosome": "chr1", "start": 300, "end": 340, "reverseStrand": true}], "tagSize": 38, "pairedEnd": false, "count": 2}
```
