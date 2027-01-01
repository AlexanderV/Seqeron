# trim_adapters

cutadapt adapter removal (src/cutadapt _align.pyx Aligner.locate, adapters.py, modifiers.py AdapterCutter): every adapter is aligned semi-globally to the read (mismatches + indels, IUPAC N/R/Y... in the adapter, partial occurrences of >= minOverlap adapter bases at the allowed end, error rate = errors / aligned adapter length <= errorRate), the best adapter (highest score, then fewest errors, then first) is removed, up to 'times' rounds. Types: back (-a: adapter + following sequence removed), front (-g: adapter + preceding), anywhere (-b), noninternal_back (-a ADAPTERX), noninternal_front (-g XADAPTER), anchored_back (-a ADAPTER$), anchored_front (-g ^ADAPTER). Defaults -e 0.1, -O 3, --times 1. Also: cutadapt notation strings (cutadaptAdapters, e.g. '-a ^FIRST...SECOND;optional', '-g name=ACGT;e=0.2;noindels', '-a file:adapters.fasta' resolved against adapterFiles) incl. linked adapters, revcomp (--revcomp: search the reverse complement too, higher total score wins), action trim|retain|mask|lowercase|crop|none. Not part of the adapter cutter (separate cutadapt filters): --discard-trimmed/--discard-untrimmed (= keep reads whose Matches is empty/non-empty), -m/-M, --max-n, demultiplexing, paired-end: all in trim_read_pairs.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `trim_adapters` |
| **Method ID** | `SequenceAssembler.TrimAdapters` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

cutadapt adapter removal (src/cutadapt _align.pyx Aligner.locate, adapters.py, modifiers.py AdapterCutter): every adapter is aligned semi-globally to the read (mismatches + indels, IUPAC N/R/Y... in the adapter, partial occurrences of >= minOverlap adapter bases at the allowed end, error rate = errors / aligned adapter length <= errorRate), the best adapter (highest score, then fewest errors, then first) is removed, up to 'times' rounds. Types: back (-a: adapter + following sequence removed), front (-g: adapter + preceding), anywhere (-b), noninternal_back (-a ADAPTERX), noninternal_front (-g XADAPTER), anchored_back (-a ADAPTER$), anchored_front (-g ^ADAPTER). Defaults -e 0.1, -O 3, --times 1. Also: cutadapt notation strings (cutadaptAdapters, e.g. '-a ^FIRST...SECOND;optional', '-g name=ACGT;e=0.2;noindels', '-a file:adapters.fasta' resolved against adapterFiles) incl. linked adapters, revcomp (--revcomp: search the reverse complement too, higher total score wins), action trim|retain|mask|lowercase|crop|none. Not part of the adapter cutter (separate cutadapt filters): --discard-trimmed/--discard-untrimmed (= keep reads whose Matches is empty/non-empty), -m/-M, --max-n, demultiplexing, paired-end: all in trim_read_pairs.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AdapterTrimming.cs#L212](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AdapterTrimming.cs#L212)
- Algorithm: [Quality Trimming](../../../algorithms/Assembly/Quality_Trimming.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | string[] | Yes | Read sequences. |
| `adapters` | object[] | Yes | Adapters `{sequence, type?, errorRate?, minOverlap?, rightmost?, name?, indels?, anywhere?}` (may be empty when `cutadaptAdapters` is given); type = back (default) / front / anywhere / noninternal_back / noninternal_front / anchored_back / anchored_front. Only the best match per round is removed. |
| `errorRate` | number | No | Maximum error rate (cutadapt -e); a value >= 1 is a number of errors converted per adapter to a rate. (default: 0.1) |
| `minOverlap` | integer | No | Minimum overlap (cutadapt -O, >= 1); ignored for anchored adapters. (default: 3) |
| `times` | integer | No | Maximum removal rounds per read (cutadapt --times). (default: 1) |
| `indels` | boolean | No | Allow insertions/deletions (false = --no-indels). (default: true) |
| `adapterWildcards` | boolean | No | IUPAC codes in the adapters (false = cutadapt -N). (default: true) |
| `readWildcards` | boolean | No | IUPAC codes in the reads (--match-read-wildcards). (default: false) |
| `action` | string | No | cutadapt `--action`: `trim` (default), `retain`, `mask`, `lowercase`, `crop` or `none` (report only). `retain`/`crop` need `times` = 1; `crop` is rejected when a linked adapter matches. |
| `cutadaptAdapters` | string[] | No | cutadapt option strings `-a SPEC` / `-g SPEC` / `-b SPEC`; SPEC = `[name=]ADAPTER[;e=..;o=..;indels\|noindels;anywhere;rightmost;required\|optional]`, linked `ADAPTER1...ADAPTER2` (`-a`: only anchored/non-internal parts required, `-g`: both), `...ADAPTER`, `ADAPTER...`, `X{n}`, `file:NAME`, `^file:NAME`, `file$:NAME`. |
| `adapterFiles` | object[] | No | `{path, content}` FASTA texts for the `file:` notation (`path` = the NAME after `file:`; no file-system access). |
| `revcomp` | boolean | No | cutadapt `--revcomp`: search the read and its reverse complement; the higher total score wins (ties: original). (default: false) |
| `kmerHeuristic` | boolean | No | cutadapt's k-mer pre-filter (`kmer_heuristic.py`; default true = the real tool, verified against cutadapt 4.4). It skips an adapter when none of its required k-mers occurs at the required read position, which also rejects a few alignable reads (a read lying completely inside a `-b` adapter; a 5' insertion shifting the second chunk out of its window). false = plain aligner. (default: true) |
| `adapterIndex` | boolean | No | cutadapt's adapter index for two or more anchored 5' (or 3') adapters without wildcards and with at most 3 errors (default true, as the tool; false = --no-index). It changes results: the score is the number of matching bases, an affix that two adapters claim equally well is not trimmed, indexed adapters are searched last. |
| `cutadapt44Index` | boolean | No | Build the index as cutadapt 4.4 does (only above five anchored adapters, at most 2 errors, an ambiguous affix goes to the first adapter). Default false. |
| `cutadapt44Scoring` | boolean | No | Match as cutadapt 4.4 does: leading adapter deletions cost an error but no score, and with errorRate >= 1 the k-mer pre-filter lets through reads that 5.x skips. Default false (cutadapt 5.x). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `reads[].sequence` | string | Read after the action (input case kept except `lowercase`); derived from the reverse complement when `reverseComplemented`. |
| `reads[].reverseComplemented` | boolean | `--revcomp` chose the reverse-complemented read. |
| `reads[].matches[]` | object | `adapterIndex`, `type`, `removed5Prime`, `readStart`/`readStop` (aligned read interval in the round's read), `adapterStart`/`adapterStop`, `score` (+1/-1/-2), `errors`; a linked adapter reports `type` `Linked` (read interval = cutadapt `retained_adapter_interval`, score/errors summed) and `parts[]` = the 5' and/or 3' match (3' coordinates are relative to the read after 5' removal). |
| `readsWithAdapter` | integer | Reads with at least one match. |
| `reverseComplementedReads` | integer | Reads for which the reverse complement was used. |

## Errors

| Code | Message |
|------|---------|
| 4001 | reads is null / adapters is null |
| 4002 | unknown adapter type / action, malformed cutadapt notation (unknown/duplicate parameter, restriction, brace repeat, anchored min_overlap, `-b` linked, missing adapterFiles entry), retain/crop with times > 1, empty or non-IUPAC adapter, minOverlap < 1, times < 1 or errorRate < 0 |

## Examples

### Example 1: Regular 3' adapter (cutadapt guide, -a ADAPTER -N)

**Tool Call:**
```json
{
  "tool": "trim_adapters",
  "arguments": {
    "reads": ["mysequen", "mysequenceADAP", "mysequenceADAPTER", "mysequenceADAPTERsomethingelse", "ADAPTERsomething"],
    "adapters": [{"sequence": "ADAPTER", "type": "back"}],
    "adapterWildcards": false
  }
}
```

**Response:**
```json
{
  "reads": [
    {"sequence": "mysequen", "matches": [], "reverseComplemented": false},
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
      ],
      "reverseComplemented": false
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
      ],
      "reverseComplemented": false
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
      ],
      "reverseComplemented": false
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
      ],
      "reverseComplemented": false
    }
  ],
  "readsWithAdapter": 4,
  "reverseComplementedReads": 0
}
```

### Example 2: Anchored 5' adapter repeated, --times 5 (cutadapt guide)

**Tool Call:**
```json
{
  "tool": "trim_adapters",
  "arguments": {
    "reads": ["ADAPTERADAPTERADAPTERmysequence"],
    "adapters": [{"sequence": "ADAPTER", "type": "anchored_front"}],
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
      ],
      "reverseComplemented": false
    }
  ],
  "readsWithAdapter": 1,
  "reverseComplementedReads": 0
}
```

## References

- cutadapt `src/cutadapt/_align.pyx`, `adapters.py`, `modifiers.py`, `parser.py`, `cli.py`, `doc/guide.rst` (read as text). Oracle: `tools/review/oracles/B10/adapter_trim_oracle.py`.
- [quality_trim_reads](quality_trim_reads.md)
