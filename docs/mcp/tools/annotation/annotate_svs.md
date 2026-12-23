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

For each structural variant (both breakends of a translocation), finds the genes and exons (`GENE:exonN`,
1-based) it overlaps and assigns Ensembl VEP structural-variant consequence terms; `functionalImpact` is the
IMPACT of the most severe term, `HIGH` (transcript_ablation / amplification, feature_truncation / elongation,
splice donor / acceptor) or `MODIFIER` (coding_sequence_variant, intron_variant, intergenic_variant). Genes are
taken as single transcripts and, having no strand, as forward-strand for donor/acceptor naming.
`isPathogenic` is always `false` and `populationFrequency` 0: neither is assessed.

## Core Documentation Reference

- Source: [StructuralVariantAnalyzer.cs#L1262](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.cs#L1262)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | array | Yes | Structural variants `{ id, chromosome, start, end, type, length, quality, supportingReads, insertedSequence? }` |
| `genes` | array | Yes | Gene models `{ geneId, chromosome, start, end, exons[] }` |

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
