# parse_alignment_reads

Parse BED / BEDPE / SAM text into call_peaks intervals (MACS3 parsers).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `parse_alignment_reads` |
| **Method ID** | `EpigeneticsAnalyzer.ParseBedReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Parses the three text formats of MACS3 3.1.0 `Parser.py` (`BEDParser`, `BEDPEParser`, `SAMParser`): leading `track`/`browser`/`#` lines are skipped; BED uses the start as the 5' end of a `+` (or strand-less) read and the end for `-`; SAM drops reads with flag bits 2820 and unpaired-in-pair reads, and a reverse read's 5' end is POS-1 plus the M/D/N/X/= lengths of its CIGAR; BEDPE yields fragments with the mean fragment length as the tag size. Checked against `macs3 callpeak -f BED/BEDPE/SAM` peaks and `tag size` on six simulated inputs. Documented deviations: empty lines are ignored (MACS3 crashes on interior blank lines) and a BED row with end <= start is a format error. MACS3 3.1.0 `SAMParser` raises `TypeError` on every reverse-strand read; the reverse-strand SAM rule is therefore checked through `samtools view -b` and `macs3 -f BAM`, which share the flag filter and 5' end rule. Binary BAM is out of scope.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.PeakCalling.Parsers.cs#L40](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PeakCalling.Parsers.cs#L40)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `text` | string | Yes | File text (BED, BEDPE or SAM) |
| `format` | string | No (default "BED") | Format: BED, BEDPE or SAM |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `reads[]` | object | `chromosome`, `start`, `end`, `reverseStrand` - ready for `call_peaks` |
| `tagSize` | integer | Tag size MACS3 derives from the file |
| `pairedEnd` | boolean | true for BEDPE (fragments): pass as `pairedEnd` to `call_peaks` |
| `count` | integer | Number of intervals |

## Errors

| Code | Message |
|------|---------|
| 1001 | text is empty or has no reads |
| 1003 | Malformed line, strand or unknown format |

## Examples

### Example: Two BED reads, one per strand

```json
{"tool": "parse_alignment_reads", "arguments": {"text": "chr1\t100\t136\tr1\t0\t+\nchr1\t300\t340\tr2\t0\t-\n", "format": "BED"}}
```

**Response:**
```json
{"reads": [{"chromosome": "chr1", "start": 100, "end": 136, "reverseStrand": false}, {"chromosome": "chr1", "start": 300, "end": 340, "reverseStrand": true}], "tagSize": 38, "pairedEnd": false, "count": 2}
```
