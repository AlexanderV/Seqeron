# annotate_svs

Annotate structural variants with overlapping genes/exons and a coarse functional impact.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `annotate_svs` |
| **Method ID** | `StructuralVariantAnalyzer.AnnotateSVs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

For each structural variant (both breakends of a translocation), evaluates every gene model as one transcript
with the Ensembl VEP (release 115) structural-variant predicates and reports the overlapped genes and exons
(`GENE:exonN`, numbered in transcript order): transcript_ablation / amplification, feature_truncation /
elongation, frameshift, inframe_deletion, start_lost, stop_lost, coding_sequence, 5' / 3' UTR,
non_coding_transcript_exon, intron, polypyrimidine tract, upstream / downstream (5 kb) and intergenic terms.
VEP does not report splice donor / acceptor terms for structural variants. The variant's `start..end` is the
affected interval (VCF symbolic records: POS + 1 to END). `functionalImpact` is the IMPACT of the most severe
term. `isPathogenic` is always `false` and `populationFrequency` 0: neither is assessed.

## Core Documentation Reference

- Source: [StructuralVariantAnalyzer.cs#L1262](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.cs#L1262)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | array | Yes | Structural variants `{ id, chromosome, start, end, type, length, quality, supportingReads, insertedSequence? }` |
| `genes` | array | Yes | Gene models `{ geneId, chromosome, start, end, exons[], strand? (+), cdsStart?, cdsEnd?, cdsPhase?, cdsStartNotFound?, cdsEndNotFound?, biotype?, matureMirnaRegions? }`; without CDS bounds the gene is non-coding |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `annotations` | array | Per-SV `{ svId, affectedGenes[], affectedExons[], functionalImpact, populationFrequency, isPathogenic, consequences[] }` |

## Errors

| Code | Message |
|------|---------|
| 1001 | variants cannot be null |
| 1001 | genes cannot be null |

## Examples

### Example 1: Deletion hitting an exon (HIGH)

**Response:**
```json
{ "annotations": [ { "svId": "sv1", "affectedGenes": ["GENE1"], "affectedExons": ["GENE1:exon1"], "functionalImpact": "HIGH", "isPathogenic": false, "consequences": ["TranscriptAblation"] } ] }
```

### Example 2: No gene overlap (intergenic)

**Response:**
```json
{ "annotations": [ { "svId": "sv1", "affectedGenes": [], "affectedExons": [], "functionalImpact": "MODIFIER", "isPathogenic": false } ] }
```

## Performance

- **Time Complexity:** O(v · g) with early chromosome filtering
- **Space Complexity:** O(g)

## See Also

- [genotype_sv](genotype_sv.md) - Genotype an SV from read counts
- [filter_svs](filter_svs.md) - Filter SVs by quality/size
- [merge_overlapping_svs](merge_overlapping_svs.md) - Merge overlapping SV calls
