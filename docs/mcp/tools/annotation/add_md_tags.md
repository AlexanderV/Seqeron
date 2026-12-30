# add_md_tags

samtools calmd: MD:Z tags.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `add_md_tags` |
| **Method ID** | `EpigeneticsAnalyzer.AddMdTags` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

samtools calmd: the MD:Z tag of every mapped SAM record computed from the reference (htslib bam_fillmd1_core): matches are counted between the read base and the upper-cased reference base ('=' in the read always matches, N never does), a mismatch writes the count so far and the reference base, a deletion writes the count, '^' and the deleted bases; insertions and soft clips are skipped. An existing MD tag is replaced (the tag is appended as the last field), NM is not touched; header lines, unmapped records and records with CIGAR * pass unchanged. A mapped record whose reference is not given is an error.

The tags equal those of `samtools calmd` on the three SAM corpora of the macs3 callvar oracle (deletions, soft clips, lower-case and IUPAC reference bases, N), `macs3_callvar_oracle.jsonl.gz`. `call_variants_in_peaks` runs the same step when it is given `references`.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.CallVariants.cs#L432](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.CallVariants.cs#L432)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samLines` | array | Yes | SAM lines (header lines allowed) |
| `references` | array | Yes | Reference sequences (name as in RNAME, sequence of the whole reference) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `lines` | string[] | The SAM lines with the MD:Z tag of every mapped record |

## Errors

| Code | Message |
|------|---------|
| 1003 | A mapped record names a reference that is not given |
| 1003 | A reference needs a name and a sequence |
| 1003 | Duplicate reference name |

## Examples

### Example 1: Mismatch and deletion; an existing tag is replaced

**Request:**
```json
{"samLines": ["@HD\tVN:1.6", "r\t0\tc\t1\t60\t4M\t*\t0\t0\tACGA\tIIII\tMD:Z:9", "d\t0\tc\t1\t60\t2M2D2M\t*\t0\t0\tACAC\tIIII"], "references": [{"name": "c", "sequence": "ACGTACGT"}]}
```

**Response:**
```json
{"lines": ["@HD\tVN:1.6", "r\t0\tc\t1\t60\t4M\t*\t0\t0\tACGA\tIIII\tMD:Z:3T0", "d\t0\tc\t1\t60\t2M2D2M\t*\t0\t0\tACAC\tIIII\tMD:Z:2^GT2"]}
```

## Performance

- **Time Complexity:** O(L) per record

## See Also

- [call_variants_in_peaks](call_variants_in_peaks.md)
- [call_peaks](call_peaks.md)
