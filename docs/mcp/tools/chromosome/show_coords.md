# show_coords

MUMmer 4.0.1 show-coords of a delta file text (the output of nucmer_align_assemblies / promer_align_assemblies through format_delta / the delta field): the human-readable coordinate list with [S1] [E1] | [S2] [E2] | [LEN 1] [LEN 2] | [% IDY] (promer: [% SIM] [% STP]) columns and, per switch, -b brief (merges overlapping alignments regardless of strand, no identity columns), -B btab, -c coverage, -d frame columns (always for promer), -H no header, -I minimum identity, -k knock out PROmer alignments overlapping another frame by > 50 % (promer only), -l sequence lengths, -L minimum alignment length, -o overlap tags [IDENTITY] [CONTAINED] [CONTAINS] [BEGIN] [END], -q / -r sort by query / reference, -g / -G longest ascending subset (deprecated; ties use the glibc rand() with randomSeed), -T tab-delimited, -w overlap warnings. Identity is capped at 99.99 unless exactly 100, printed with %.2f. Promer rows show the delta (nucleotide) coordinates exactly as 4.0.1 does, because its translation to amino-acid positions is computed in locals only; aminoAcidCoordinates = true prints the amino-acid positions (extension). Returns the stdout text, the printed rows (frames +1..+3 / -1..-3, tags) and the stderr warnings of conflicting switches.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `show_coords` |
| **Method ID** | `GenomeAssemblyAnalyzer.ShowCoords` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

MUMmer 4.0.1 show-coords of a delta file text (the output of nucmer_align_assemblies / promer_align_assemblies through format_delta / the delta field): the human-readable coordinate list with [S1] [E1] | [S2] [E2] | [LEN 1] [LEN 2] | [% IDY] (promer: [% SIM] [% STP]) columns and, per switch, -b brief (merges overlapping alignments regardless of strand, no identity columns), -B btab, -c coverage, -d frame columns (always for promer), -H no header, -I minimum identity, -k knock out PROmer alignments overlapping another frame by > 50 % (promer only), -l sequence lengths, -L minimum alignment length, -o overlap tags [IDENTITY] [CONTAINED] [CONTAINS] [BEGIN] [END], -q / -r sort by query / reference, -g / -G longest ascending subset (deprecated; ties use the glibc rand() with randomSeed), -T tab-delimited, -w overlap warnings. Identity is capped at 99.99 unless exactly 100, printed with %.2f. Promer rows show the delta (nucleotide) coordinates exactly as 4.0.1 does, because its translation to amino-acid positions is computed in locals only; aminoAcidCoordinates = true prints the amino-acid positions (extension). Returns the stdout text, the printed rows (frames +1..+3 / -1..-3, tags) and the stderr warnings of conflicting switches.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ShowCoords.cs#L197](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ShowCoords.cs#L197)
- Algorithm: [Assembly Comparison](../../../algorithms/Assembly/Assembly_Comparison.md) section 6.8

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `deltaText` | string | No | Delta file text: 'refPath queryPath', 'NUCMER' or 'PROMER', then '>ref query lenR lenQ' records with alignments (sR eR sQ eQ errors simErrors nonAlphas, delta values, closing 0). (default: ) |
| `brief` | boolean | No | -b: merge overlapping alignments regardless of match direction or frame; no identity information. (default: false) |
| `btab` | boolean | No | -B: btab output (other display switches ignored). (default: false) |
| `coverage` | boolean | No | -c: coverage columns. (default: false) |
| `direction` | boolean | No | -d: frame columns (promer always). (default: false) |
| `noHeader` | boolean | No | -H: omit the header. (default: false) |
| `minIdentity` | number | No | -I: minimum percent identity to display, 0..100. (default: 0) |
| `knockout` | boolean | No | -k: knock out overlapping alignments of another frame (promer only). (default: false) |
| `sequenceLengths` | boolean | No | -l: sequence length columns. (default: false) |
| `minLength` | integer | No | -L: minimum alignment length on both sequences. (default: 0) |
| `annotateOverlaps` | boolean | No | -o: annotate maximal alignments (overlaps of reference and query ends). (default: false) |
| `sortByQuery` | boolean | No | -q: sort by query id and coordinates. (default: false) |
| `sortByReference` | boolean | No | -r: sort by reference id and coordinates. (default: false) |
| `las` | boolean | No | -g: longest-ascending-subset filter (requires -r or -q, else -r is used). (default: false) |
| `weightedLas` | boolean | No | -G: weighted longest-ascending-subset filter (implies -g). (default: false) |
| `tabular` | boolean | No | -T: tab-delimited output. (default: false) |
| `showWarnings` | boolean | No | -w: overlap warnings (hidden option; ignored when annotateOverlaps). (default: false) |
| `btabDate` | string | No | Date text of the btab lines (MUMmer prints today as '%b %d %Y'); default today. |
| `randomSeed` | integer | No | Seed of the C rand() that breaks ties of -g / -G (default 1). (default: 1) |
| `aminoAcidCoordinates` | boolean | No | Print promer coordinates in amino acids ((s+2)/3, e/3 of the forward-strand coordinates); not what 4.0.1 prints. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The stdout of show-coords. |
| `rows` | array | Printed rows in output order: reference/query start, end and span, identity, similarity, stop (percent), sequence lengths, coverage, signed frames, ids and the overlap tag. |
| `warnings` | array | The stderr warnings of conflicting switches, in order. |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (empty or malformed delta text, option out of range such as minIdentity outside 0..100 or a negative minLength, unknown reference / query id, a sequence shorter than the delta walks) |

## References

- [GenomeAssemblyAnalyzer.ShowCoords](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ShowCoords.cs#L197)
- Sources: mummer4 v4.0.1 `src/tigr/show-coords.cc`, `src/tigr/show-aligns.cc`, `src/tigr/delta.cc`, `src/tigr/tigrinc.cc`, `src/tigr/translate.cc`, `include/mummer/translate.hh`, `include/mummer/sw_alignscore.hh`; oracle `tools/review/oracles/B10/show_coords_oracle.py` (206 show-coords and 160 show-aligns documents).
