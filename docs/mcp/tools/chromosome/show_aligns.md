# show_aligns

MUMmer 4.0.1 show-aligns: the pairwise alignments of one (reference id, query id) record of a delta file as text. Each alignment prints '-- BEGIN alignment [ +1 sR - eR | +1 sQ - eQ ]' (frames +1..+3 / -1..-3), then blocks of the reference line, the query line and the mark line under them with a position prefix and position markers every markerWidth columns. Nucmer: '^' marks a mismatch or an indel ('.' is the gap symbol); promer: the amino acid of the frame is repeated where both agree, '+' marks a similar pair (matrix score > 0 in BLOSUM45/62/80 by matrixType), amino-acid sequences are the six-frame translation (esttrans table). Sequences are lower-cased FASTA records (id = header up to the first space or tab). screenWidth defaults to 60 (non-terminal stdout), must exceed 12; sortByReference / sortByQuery order the alignments by the delta start coordinate; colorize emits ANSI colours for nucleotide bases.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `show_aligns` |
| **Method ID** | `GenomeAssemblyAnalyzer.ShowAligns` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

MUMmer 4.0.1 show-aligns: the pairwise alignments of one (reference id, query id) record of a delta file as text. Each alignment prints '-- BEGIN alignment [ +1 sR - eR | +1 sQ - eQ ]' (frames +1..+3 / -1..-3), then blocks of the reference line, the query line and the mark line under them with a position prefix and position markers every markerWidth columns. Nucmer: '^' marks a mismatch or an indel ('.' is the gap symbol); promer: the amino acid of the frame is repeated where both agree, '+' marks a similar pair (matrix score > 0 in BLOSUM45/62/80 by matrixType), amino-acid sequences are the six-frame translation (esttrans table). Sequences are lower-cased FASTA records (id = header up to the first space or tab). screenWidth defaults to 60 (non-terminal stdout), must exceed 12; sortByReference / sortByQuery order the alignments by the delta start coordinate; colorize emits ANSI colours for nucleotide bases.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ShowCoords.cs#L1242](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ShowCoords.cs#L1242)
- Algorithm: [Assembly Comparison](../../../algorithms/Assembly/Assembly_Comparison.md) section 6.8

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `deltaText` | string | No | Delta file text (NUCMER or PROMER). (default: ) |
| `referenceId` | string | No | Reference sequence id of the delta record. (default: ) |
| `queryId` | string | No | Query sequence id of the delta record. (default: ) |
| `reference` | array | No | Reference sequences (id, DNA). (default: ) |
| `query` | array | No | Query sequences (id, DNA). (default: ) |
| `sortByQuery` | boolean | No | -q: sort alignments by the query start coordinate. (default: false) |
| `sortByReference` | boolean | No | -r: sort alignments by the reference start coordinate. (default: false) |
| `screenWidth` | integer | No | -w: screen width (> 12; default 60). |
| `markerWidth` | integer | No | -m: space between markers (default 10, 0 disables). (default: 10) |
| `colorize` | boolean | No | -c: colour bases with ANSI escape codes. (default: false) |
| `matrixType` | integer | No | -x: scoring matrix of the promer similarity marks: 1 BLOSUM45, 2 BLOSUM62 (default), 3 BLOSUM80. (default: 2) |
| `mummer323Layout` | boolean | No | Print the layout of the MUMmer 3.23 binary: 11-character id column, no position markers, an extra blank line before the END line, screen width must exceed 11, and for a PROMER delta the match line is printed between the reference and the query line (default false = 4.0.1). (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The stdout of show-aligns. |
| `warnings` | array | The stderr warnings (invalid width or matrix, both -r and -q). |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (empty or malformed delta text, option out of range such as minIdentity outside 0..100 or a negative minLength, unknown reference / query id, a sequence shorter than the delta walks) |

## References

- [GenomeAssemblyAnalyzer.ShowAligns](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ShowCoords.cs#L1242)
- Sources: mummer4 v4.0.1 `src/tigr/show-coords.cc`, `src/tigr/show-aligns.cc`, `src/tigr/delta.cc`, `src/tigr/tigrinc.cc`, `src/tigr/translate.cc`, `include/mummer/translate.hh`, `include/mummer/sw_alignscore.hh`; oracle `tools/review/oracles/B10/show_coords_oracle.py` (206 show-coords and 160 show-aligns documents).
