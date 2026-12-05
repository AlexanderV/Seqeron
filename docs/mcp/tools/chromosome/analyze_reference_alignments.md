# analyze_reference_alignments

QUAST reference-based analysis (ca_utils/analyze_contigs.py, analyze_misassemblies.py, best_set_selection.py) of caller-supplied alignments of an assembly to a reference, e.g. from nucmer/minimap2: alignment filtering (--min-alignment, --min-identity), best-set selection, misassembly classification (relocation, translocation, inversion, local, scaffold gap), aligned blocks, NA50/NGA50/LA50/LGA50, genome fraction and duplication ratio. Alignment coordinates are QUAST coords (1-based inclusive; contigStart > contigEnd = reverse strand; identity in (0, 100]). Unlike evaluate_assembly_reference no alignment is computed here.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `analyze_reference_alignments` |
| **Method ID** | `GenomeAssemblyAnalyzer.AnalyzeReferenceAlignments` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ReferenceMisassembly.cs#L226](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ReferenceMisassembly.cs#L226)
- Algorithm: [Assembly_Comparison.md](../../../algorithms/Assembly/Assembly_Comparison.md) section 6.3 (QUAST reference-based evaluation)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | array | Yes | Reference sequences (id, sequence). |
| `assembly` | array | Yes | Assembly contigs/scaffolds (id, sequence). |
| `alignments` | array | Yes | Alignments {reference, contig, referenceStart, referenceEnd, contigStart, contigEnd, identity}. |
| `extensiveMisassemblySize` | integer | No | QUAST --extensive-mis-size. (default: 1000) |
| `localMisassemblySize` | integer | No | QUAST --local-mis-size. (default: 200) |
| `scaffoldGapMaxSize` | integer | No | QUAST --scaffold-gap-max-size. (default: 10000) |
| `minAlignment` | integer | No | QUAST --min-alignment. (default: 65) |
| `minIdentity` | number | No | QUAST --min-identity in percent. (default: 95.0) |
| `circularReference` | boolean | No | Treat references as circular (QUAST prokaryote default). (default: True) |
| `strictNA` | boolean | No | QUAST --strict-NA: local misassemblies also break aligned blocks. (default: False) |
| `unalignedPartSize` | integer | No | QUAST `--unaligned-part-size` (`qconfig.unaligned_part_size`, default 500): a contig with an unaligned non-N part of at least this length is partially unaligned. |
| `unalignedMisassemblyThreshold` | number | No | QUAST `unaligned_mis_threshold` (default 0.5, in [0, 1]): a misassembled contig aligned below this fraction counts as unaligned, not misassembled. |
| `nsBreakThreshold` | integer | No | QUAST `Ns_break_threshold` (default 10): an N run of at least this length is a scaffold gap. |
| `ambiguityUsage` | string | No | QUAST --ambiguity-usage none|one|all. (default: one) |
| `ambiguityScore` | number | No | QUAST --ambiguity-score in [0, 1]. (default: 0.99) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `relocations / translocations / inversions` | integer | Extensive misassembly counts. |
| `localMisassemblies` | integer | Local misassemblies (indels/gaps within the local size). |
| `scaffoldGapsExtensive / scaffoldGapsLocal` | integer | Scaffold-gap (>= 10 N) inconsistencies. |
| `alignedBlockLengths` | array<integer> | Lengths of the aligned blocks. |
| `nA50 / lA50 / nGA50 / lGA50` | integer | NA50/LA50 (relative to the assembly) and NGA50/LGA50 (relative to the reference). |
| `genomeFraction / duplicationRatio` | number | Percent of the reference covered; aligned assembly bases / aligned reference bases. |
| `...` |  | Further QUAST counters (unaligned and ambiguous contigs, aligned bases, genome size). |

## Errors

| Code | Message |
|------|---------|
| 1004 | a size threshold is negative, ambiguityScore outside [0, 1], or ambiguityUsage not none/one/all |
| 1014 | null argument, duplicate ids, an alignment naming an unknown reference/contig or outside the sequences, a reference start after its end, or an identity outside (0, 100] |

## Examples

### Example 1

```json
{"tool": "analyze_reference_alignments", "arguments": {"reference": [{"id": "r", "sequence": "A x 20000"}], "assembly": [{"id": "c", "sequence": "A x 3000"}], "alignments": [{"reference": "r", "contig": "c", "referenceStart": 1, "referenceEnd": 1500, "contigStart": 1, "contigEnd": 1500, "identity": 100}, {"reference": "r", "contig": "c", "referenceStart": 6501, "referenceEnd": 8000, "contigStart": 1501, "contigEnd": 3000, "identity": 100}], "circularReference": false}}
```

The contig's two halves align 5000 reference bases apart: 1 relocation, NA50 1500, NGA50 0, genome fraction 15 % (sequences abbreviated).
