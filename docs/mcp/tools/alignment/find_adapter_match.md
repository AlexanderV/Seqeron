# find_adapter_match

Finds the best-matching adapter in one read without trimming (cutadapt MultipleAdapters.match_to): highest score, then fewest errors, then the first adapter; the match carries the adapter index, read/adapter coordinates, score and errors. Adapter notation, error rate (-e 0.1), minimum overlap (-O 3), indels and wildcards as in trim_adapters; null match = no adapter fits.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `find_adapter_match` |
| **Method ID** | `SequenceAssembler.FindAdapterMatch` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds the best-matching adapter in one read without trimming (cutadapt MultipleAdapters.match_to): highest score, then fewest errors, then the first adapter; the match carries the adapter index, read/adapter coordinates, score and errors. Adapter notation, error rate (-e 0.1), minimum overlap (-O 3), indels and wildcards as in trim_adapters; null match = no adapter fits.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AdapterTrimming.cs#L337](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AdapterTrimming.cs#L337)
- Algorithm: [Quality Trimming](../../../algorithms/Assembly/Quality_Trimming.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `read` | string | Yes | The read sequence. |
| `adapters` | array | Yes | Adapters {sequence, type (back\|front\|anywhere\|noninternal_back\|noninternal_front\|anchored_back\|anchored_front, default back), errorRate?, minOverlap?, rightmost?}. |
| `errorRate` | number | No | Maximum error rate (cutadapt -e, default 0.1). |
| `minOverlap` | integer | No | Minimum overlap between read and adapter (cutadapt -O, default 3, >= 1). |
| `indels` | boolean | No | Allow insertions and deletions (default true). |
| `adapterWildcards` | boolean | No | Interpret IUPAC codes in the adapters (default true). |
| `readWildcards` | boolean | No | Interpret IUPAC codes in the reads (default false). |
| `cutadaptAdapters` | array | No | cutadapt option strings '-a SPEC', '-g SPEC' or '-b SPEC' as in trim_adapters; appended after 'adapters'. |
| `adapterFiles` | array | No | FASTA texts for the 'file:' notation: {path, content}. |
| `kmerHeuristic` | boolean | No | cutadapt's k-mer pre-filter (default true = the real tool: a read in which none of the required adapter k-mers occurs is not aligned; it also skips a few alignable reads, e.g. a read lying completely inside a -b adapter). false = plain aligner. (default: true) |
| `adapterIndex` | boolean | No | cutadapt's adapter index for two or more anchored 5' (or 3') adapters without wildcards and with at most 3 errors (default true, as the tool; false = --no-index). It changes results: the score is the number of matching bases and an affix that two adapters claim equally well is not matched. |
| `cutadapt44Index` | boolean | No | Build the index as cutadapt 4.4 does (only above five anchored adapters, at most 2 errors, an ambiguous affix goes to the first adapter). Default false. |
| `cutadapt44Scoring` | boolean | No | Match as cutadapt 4.4 does: leading adapter deletions cost an error but no score, and with errorRate >= 1 the k-mer pre-filter lets through reads that 5.x skips. Default false (cutadapt 5.x). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `match` | object | The best adapter match (adapterIndex, type, removed5Prime, readStart, readStop, adapterStart, adapterStop, score, errors, parts?) or null when no adapter fits. |

## Errors

| Code | Message |
|------|---------|
| 4001 | read is null |
| 4001 | adapters is null |
| 4002 | unknown adapter type, malformed cutadapt notation, empty or non-IUPAC adapter, minOverlap < 1 or errorRate < 0 |

## Examples

### Example 1: Full adapter occurrence

**Tool Call:**
```json
{
  "tool": "find_adapter_match",
  "arguments": {"read": "ACGTACGTAGATCGGAAGAGC", "adapters": [{"sequence": "AGATCGGAAGAGC"}]}
}
```

**Response:**
```json
{
  "match": {
    "adapterIndex": 0,
    "type": "Back",
    "removed5Prime": false,
    "readStart": 8,
    "readStop": 21,
    "adapterStart": 0,
    "adapterStop": 13,
    "score": 13,
    "errors": 0
  }
}
```

### Example 2: No match

**Tool Call:**
```json
{
  "tool": "find_adapter_match",
  "arguments": {"read": "CCCCCCCCCC", "adapters": [{"sequence": "AGATCGGAAGAGC"}]}
}
```

**Response:**
```json
{}
```

## References

- Martin M (2011) EMBnet.journal 17:10, cutadapt (Aligner.locate, MultipleAdapters.match_to).
- [trim_adapters](trim_adapters.md)
