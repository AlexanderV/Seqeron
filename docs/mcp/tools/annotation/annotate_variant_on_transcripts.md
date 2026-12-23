# annotate_variant_on_transcripts

VEP-like annotation of a single variant against one or more transcript models.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `annotate_variant_on_transcripts` |
| **Method ID** | `VariantAnnotator.AnnotateVariant` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

VEP-like annotation (Ensembl VEP consequence rules): consequence, impact, codon/AA change for one variant against transcripts, both strands. SIFT/PolyPhen/CADD are not computed (null). `referenceSequence` starts at `sequenceStart` (default 1); without it coding substitutions are `CodingSequenceVariant`.

## Core Documentation Reference

- Source: [VariantAnnotator.cs#L262](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/VariantAnnotator.cs#L262)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variant` | object | Yes | `{ chromosome, position, reference, alternate, type, quality?, id? }` (1-based position) |
| `transcripts` | array | Yes | Transcript models `{ transcriptId, geneId, geneName, chromosome, start, end, strand, exons[], codingExons[], cdsStart?, cdsEnd?, cdsPhase?, cdsStartNotFound?, cdsEndNotFound?, biotype?, matureMirnaRegions? }` (min 1). `biotype` `nonsense_mediated_decay` adds NMD_transcript_variant; `miRNA` with `matureMirnaRegions` (genomic intervals) gives mature_miRNA_variant. `cdsStart`/`cdsEnd` must lie in exons (or both be null); `cdsPhase` is the GFF3 phase of the first CDS segment in transcript order |
| `referenceSequence` | string | No | Reference sequence used for codon/AA change prediction |
| `populationFrequencies` | object | No | Map of population frequency labels to values |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `annotations` | array | Per-transcript `{ variant, transcriptId, geneId, geneName, consequence, impact, codonChange?, aminoAcidChange?, proteinPosition?, cdsPosition?, siftScore?, polyphenScore?, ... }` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Variant cannot be null |
| 1001 | Variant chromosome / reference / alternate cannot be empty |
| 1001 | Transcripts cannot be null or empty |
| 1002 | Unknown variant type |
| 1001 | Reference allele does not match referenceSequence (as `bcftools norm -c e`) |


## Performance

- **Time Complexity:** O(t · e) — transcripts times exons, with early chromosome/window filtering
- **Space Complexity:** O(t)

## See Also

- [classify_variant](classify_variant.md) - Classify a (ref, alt) allele pair
- [impact_level](impact_level.md) - Map a consequence to its impact level
- [predict_pathogenicity](predict_pathogenicity.md) - ACMG-like pathogenicity prediction
