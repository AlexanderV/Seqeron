# evaluate_assembly_reference

QUAST reference-based assembly evaluation: misassembly classes, NA50/NGA50, genome fraction, duplication ratio.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `evaluate_assembly_reference` |
| **Method ID** | `GenomeAssemblyAnalyzer.AnalyzeReferenceAlignments` |
| **Version** | 1.1.0 |
| **Stability** | Stable |

## Description

Port of ablab/quast `analyze_contigs.py` / `analyze_misassemblies.py` / `best_set_selection.py` / `aligned_stats.py`. Alignments are those of the nucmer pipeline of the assembly against the reference including anchor extension, as QUAST always runs it (real block identity, `GenomeAssemblyAnalyzer.FindReferenceAlignments`; `extend: false` = explicit no-extension mode with MUM-cluster blocks of identity 100) unless `alignments` are supplied in QUAST coordinates (1-based; `contigStart > contigEnd` = reverse strand). Consecutive alignments of a contig are classified: translocation (different reference sequences), relocation (|inconsistency| > `extensiveMisassemblySize`), inversion (different strands), local misassembly, or a scaffold-gap size error (>= 10 N, |inconsistency| <= `scaffoldGapMaxSize`; not a misassembly). Aligned blocks (contigs cut at extensive misassemblies) give NA50/LA50 (against the assembly length) and NGA50/LGA50 (against the reference length); 0 = not reached (QUAST `None`). Defaults are `quast_libs/qconfig.py`.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.ReferenceMisassembly.cs#L226](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ReferenceMisassembly.cs#L226)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | array | Yes | Reference sequences `{ id, sequence }`. |
| `assembly` | array | Yes | Contigs/scaffolds `{ id, sequence }`. |
| `alignments` | array | No | `{ reference, contig, referenceStart, referenceEnd, contigStart, contigEnd, identity }`; omitted = nucmer-model blocks. |
| `extensiveMisassemblySize` | integer | No | QUAST `--extensive-mis-size` (default 1000). |
| `localMisassemblySize` | integer | No | QUAST `--local-mis-size` (default 200). |
| `scaffoldGapMaxSize` | integer | No | QUAST `--scaffold-gap-max-size` (default 10000). |
| `minAlignment` | integer | No | QUAST `--min-alignment` (default 65). |
| `minIdentity` | number | No | QUAST `--min-identity` percent (default 95). |
| `circularReference` | boolean | No | Circular references (QUAST prokaryote default true). |
| `strictNA` | boolean | No | QUAST `--strict-NA`. |
| `unalignedPartSize` | integer | No | QUAST `--unaligned-part-size` (`qconfig.unaligned_part_size`, default 500): a contig with an unaligned non-N part of at least this length is partially unaligned. |
| `unalignedMisassemblyThreshold` | number | No | QUAST `unaligned_mis_threshold` (default 0.5, in [0, 1]): a misassembled contig aligned below this fraction counts as unaligned, not misassembled. |
| `nsBreakThreshold` | integer | No | QUAST `Ns_break_threshold` (default 10): an N run of at least this length is a scaffold gap. |
| `extend` | boolean | No | Use the full nucmer pipeline with anchor extension (`nucmer_align_assemblies`) so every alignment carries its real identity and `minIdentity` is effective (default true, as QUAST <= 4.x runs nucmer with extension (QUAST >= 5 uses minimap2; both give real identity); false = `nucmer --noextend` mode, MUM-cluster blocks with identity 100). Ignored when `alignments` are supplied. |
| `ambiguityUsage` | string | No | QUAST --ambiguity-usage none|one|all (default one): contigs with several equally good alignments/sets are skipped (none), use only the best one/set (one) or all of them with the extra aligned bases counted (all). Above 100 alignments per contig QUAST skips the ambiguity check unless all. |
| `ambiguityScore` | number | No | QUAST --ambiguity-score in [0, 1] (default 0.99): alignments scoring at least this fraction of the best are equally good. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `relocations`, `translocations`, `inversions` | integer | Extensive misassembly classes. |
| `localMisassemblies` | integer | Local misassemblies. |
| `scaffoldGapsExtensive`, `scaffoldGapsLocal` | integer | Scaffold-gap size errors. |
| `scaffoldRelocations`, `scaffoldTranslocations`, `scaffoldInversions` | integer | Extensive misassemblies whose gap is an N run. |
| `misassembledContigs`, `misassembledContigsLength`, `misassemblyInternalOverlap` | integer | QUAST contig-level counts. |
| `unalignedContigs`, `partiallyUnalignedContigs`, `unalignedBases`, `ambiguousContigs` | integer | Unaligned / ambiguous statistics. |
| `alignedBlockLengths[]` | array | Aligned block lengths, descending. |
| `alignedAssemblyBases`, `alignedReferenceBases`, `genomeSize` | integer | Aligned bases and reference length without N. |
| `genomeFraction` | number | Percent. |
| `duplicationRatio` | number | QUAST duplication ratio. |
| `nA50`, `lA50`, `nGA50`, `lGA50` | integer | Aligned-block N50/L50 and NGA50/LGA50. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Reference cannot be null / Assembly cannot be null / Size thresholds must be non-negative |

## Example

Reference 20 000 bp, contig 3000 bp, alignments `1-1500 -> 1-1500` and `6501-8000 -> 1501-3000`, `circularReference` false: `relocations` 1, `alignedBlockLengths` [1500, 1500], `nA50` 1500, `genomeFraction` 15, `duplicationRatio` 1.
