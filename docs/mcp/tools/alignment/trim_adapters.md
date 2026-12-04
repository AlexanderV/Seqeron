# trim_adapters

cutadapt adapter removal (src/cutadapt _align.pyx Aligner.locate, adapters.py, modifiers.py AdapterCutter): every adapter is aligned semi-globally to the read (mismatches + indels, IUPAC N/R/Y... in the adapter, partial occurrences of >= minOverlap adapter bases at the allowed end, error rate = errors / aligned adapter length <= errorRate), the best adapter (highest score, then fewest errors, then first) is removed, up to 'times' rounds. Types: back (-a: adapter + following sequence removed), front (-g: adapter + preceding), anywhere (-b), noninternal_back (-a ADAPTERX), noninternal_front (-g XADAPTER), anchored_back (-a ADAPTER$), anchored_front (-g ^ADAPTER). Defaults -e 0.1, -O 3, --times 1. Not implemented: linked adapters, --revcomp, --action retain/mask/lowercase/crop.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `trim_adapters` |
| **Method ID** | `SequenceAssembler.TrimAdapters` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

cutadapt adapter removal (src/cutadapt _align.pyx Aligner.locate, adapters.py, modifiers.py AdapterCutter): every adapter is aligned semi-globally to the read (mismatches + indels, IUPAC N/R/Y... in the adapter, partial occurrences of >= minOverlap adapter bases at the allowed end, error rate = errors / aligned adapter length <= errorRate), the best adapter (highest score, then fewest errors, then first) is removed, up to 'times' rounds. Types: back (-a: adapter + following sequence removed), front (-g: adapter + preceding), anywhere (-b), noninternal_back (-a ADAPTERX), noninternal_front (-g XADAPTER), anchored_back (-a ADAPTER$), anchored_front (-g ^ADAPTER). Defaults -e 0.1, -O 3, --times 1. Not implemented: linked adapters, --revcomp, --action retain/mask/lowercase/crop.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AdapterTrimming.cs#L162](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AdapterTrimming.cs#L162)
- Algorithm: [Quality Trimming](../../../algorithms/Assembly/Quality_Trimming.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | string[] | Yes | Read sequences. |
| `adapters` | object[] | Yes | Adapters `{sequence, type?, errorRate?, minOverlap?, rightmost?}`; type = back (default) / front / anywhere / noninternal_back / noninternal_front / anchored_back / anchored_front. Only the best match per round is removed. |
| `errorRate` | number | No | Maximum error rate (cutadapt -e); a value >= 1 is a number of errors converted per adapter to a rate. (default: 0.1) |
| `minOverlap` | integer | No | Minimum overlap (cutadapt -O, >= 1); ignored for anchored adapters. (default: 3) |
| `times` | integer | No | Maximum removal rounds per read (cutadapt --times). (default: 1) |
| `indels` | boolean | No | Allow insertions/deletions (false = --no-indels). (default: true) |
| `adapterWildcards` | boolean | No | IUPAC codes in the adapters (false = cutadapt -N). (default: true) |
| `readWildcards` | boolean | No | IUPAC codes in the reads (--match-read-wildcards). (default: false) |
| `action` | string | No | `trim` (default) or `none` (report only). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `reads[].sequence` | string | Read after adapter removal (input case kept). |
| `reads[].matches[]` | object | `adapterIndex`, `type`, `removed5Prime`, `readStart`/`readStop` (aligned read interval in the round's read), `adapterStart`/`adapterStop`, `score` (+1/-1/-2), `errors`. |
| `readsWithAdapter` | integer | Reads with at least one match. |

## Errors

| Code | Message |
|------|---------|
| 4001 | reads is null / adapters is null |
| 4002 | unknown adapter type / action, empty or non-IUPAC adapter, minOverlap < 1, times < 1 or errorRate < 0 |

## Examples

### Example 1: Regular 3' adapter (cutadapt guide, -a ADAPTER -N)

**Tool Call:**
```json
{
  "tool": "trim_adapters",
  "arguments": {
    "reads": [
      "mysequen",
      "mysequenceADAP",
      "mysequenceADAPTER",
      "mysequenceADAPTERsomethingelse",
      "ADAPTERsomething"
    ],
    "adapters": [
      {
        "sequence": "ADAPTER",
        "type": "back"
      }
    ],
    "adapterWildcards": false
  }
}
```

**Response:**
```json
{
  "reads": [
    {
      "sequence": "mysequen",
      "matches": []
    },
    {
      "sequence": "mysequence",
      "matches": [
        {
          "adapterIndex": 0,
          "type": "Back",
          "removed5Prime": false,
          "readStart": 10,
          "readStop": 14,
          "adapterStart": 0,
          "adapterStop": 4,
          "score": 4,
          "errors": 0
        }
      ]
    },
    {
      "sequence": "mysequence",
      "matches": [
        {
          "adapterIndex": 0,
          "type": "Back",
          "removed5Prime": false,
          "readStart": 10,
          "readStop": 17,
          "adapterStart": 0,
          "adapterStop": 7,
          "score": 7,
          "errors": 0
        }
      ]
    },
    {
      "sequence": "mysequence",
      "matches": [
        {
          "adapterIndex": 0,
          "type": "Back",
          "removed5Prime": false,
          "readStart": 10,
          "readStop": 17,
          "adapterStart": 0,
          "adapterStop": 7,
          "score": 7,
          "errors": 0
        }
      ]
    },
    {
      "sequence": "",
      "matches": [
        {
          "adapterIndex": 0,
          "type": "Back",
          "removed5Prime": false,
          "readStart": 0,
          "readStop": 7,
          "adapterStart": 0,
          "adapterStop": 7,
          "score": 7,
          "errors": 0
        }
      ]
    }
  ],
  "readsWithAdapter": 4
}
```

### Example 2: Anchored 5' adapter repeated, --times 5 (cutadapt guide)

**Tool Call:**
```json
{
  "tool": "trim_adapters",
  "arguments": {
    "reads": [
      "ADAPTERADAPTERADAPTERmysequence"
    ],
    "adapters": [
      {
        "sequence": "ADAPTER",
        "type": "anchored_front"
      }
    ],
    "times": 5,
    "adapterWildcards": false
  }
}
```

**Response:**
```json
{
  "reads": [
    {
      "sequence": "mysequence",
      "matches": [
        {
          "adapterIndex": 0,
          "type": "AnchoredFront",
          "removed5Prime": true,
          "readStart": 0,
          "readStop": 7,
          "adapterStart": 0,
          "adapterStop": 7,
          "score": 7,
          "errors": 0
        },
        {
          "adapterIndex": 0,
          "type": "AnchoredFront",
          "removed5Prime": true,
          "readStart": 0,
          "readStop": 7,
          "adapterStart": 0,
          "adapterStop": 7,
          "score": 7,
          "errors": 0
        },
        {
          "adapterIndex": 0,
          "type": "AnchoredFront",
          "removed5Prime": true,
          "readStart": 0,
          "readStop": 7,
          "adapterStart": 0,
          "adapterStop": 7,
          "score": 7,
          "errors": 0
        }
      ]
    }
  ],
  "readsWithAdapter": 1
}
```

## References

- cutadapt `src/cutadapt/_align.pyx`, `adapters.py`, `modifiers.py`, `parser.py`, `cli.py`, `doc/guide.rst` (read as text). Oracle: `tools/review/oracles/B10/adapter_trim_oracle.py`.
- [quality_trim_reads](quality_trim_reads.md)
