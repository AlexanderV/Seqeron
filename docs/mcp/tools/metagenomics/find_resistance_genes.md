# find_resistance_genes

Search genes for antibiotic-resistance markers.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `find_resistance_genes` |
| **Method ID** | `MetagenomicsAnalyzer.FindResistanceGenes` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Supply exactly one database:

- `resistanceDatabase` — exact marker motifs; a hit is a complete, difference-free occurrence on either strand
  (identity 1). Several motifs per gene are all reported.
- `referenceGenes` — ResFinder acquired-gene search of nucleotide contigs (`FindAntibioticResistanceGenes`):
  the `blastn` megablast alignment (all HSPs with E-value <= 10) followed by the cgecore `Blaster` selection.
- `proteinModels` — CARD RGI protein homolog model on protein queries
  (`FindResistanceGenesByProteinHomology`): `blastp` with default settings (as RGI); every HSP is classified Perfect,
  Strict (bit score >= the model cut-off) or Loose, and all HSPs of the best category per query are reported.
- `rgiModels` — CARD RGI models (`FindResistanceGenesByProteinModels` / `FindResistanceGenesByRrnaModels`): protein
  homolog, protein variant (only HSPs carrying a curated SNP) and protein overexpression models on protein queries, or
  rRNA gene variant models (`blastn`, DUST, 95 % identity) on nucleotide contigs; the two cannot be mixed in one call.
  Best category per query and model type (rRNA: per model, as RGI files its results); `includeNudge` is
  `--include_nudge`.

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.Resistance.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.Resistance.cs)
- Algorithm: [Antibiotic_Resistance_Detection.md](../../../algorithms/Metagenomics/Antibiotic_Resistance_Detection.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genes` | GeneInput[] | Yes | Queries: nucleotide, or protein with `proteinModels` / protein `rgiModels`. |
| `resistanceDatabase` | `{ motif, name, antibioticClass }`[] | one of four | Exact markers. |
| `referenceGenes` | `{ geneId, sequence, name, antibioticClass }`[] | one of four | Resistance genes. |
| `proteinModels` | `{ id, proteinSequence, name, antibioticClass, bitScoreCutoff }`[] | one of four | Protein models. |
| `rgiModels` | `{ modelType, id, sequence, name, antibioticClass, bitScoreCutoff, snps?, dnaSequence?, isPartial? }`[] | one of four | `modelType`: `protein_homolog`, `protein_variant`, `protein_overexpression`, `rrna_gene_variant`. Variant/overexpression/rRNA models without `snps` are ignored (as RGI). |
| `identityThreshold` | number | No (0.90) | `referenceGenes` only. |
| `coverageThreshold` | number | No (0.60) | `referenceGenes` only. |
| `wordSize` | integer | No (28) | `referenceGenes` only; shorter genes cannot be hit. |
| `allowedOverlap` | integer | No (30) | `referenceGenes` only. |
| `includeLoose` | boolean | No (false) | `proteinModels` and `rgiModels`. |
| `includeNudge` | boolean | No (false) | `rgiModels` only. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[].geneId` | string | Query id. |
| `items[].resistanceGene` | string | Matched entry name. |
| `items[].antibioticClass` | string | Antibiotic class. |
| `items[].identity` | number | Identical columns / alignment columns (0–1). |
| `items[].coverage` | number or null | Fraction of the reference covered. |
| `items[].queryStart`, `queryEnd`, `referenceStart`, `referenceEnd` | or null | `referenceGenes` hits (nucleotides) and `proteinModels` / `rgiModels` HSPs, 1-based inclusive. |
| `items[].reverseStrand` | or null | `referenceGenes` hits. |
| `items[].referenceId` | string or null | Reference gene / model id. |
| `items[].category`, `bitScore`, `eValue` | or null | `proteinModels` and `rgiModels` hits. |
| `items[].modelType`, `mutation`, `nudged` | or null | `rgiModels` hits; `mutation` is the curated SNP (e.g. S83L). |

## Errors

Not exactly one database, an unknown `modelType` or unreadable SNP, rRNA mixed with protein models, a duplicate motif, a threshold outside [0, 1], `wordSize` < 1 or `allowedOverlap` < 0.

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): `identityThreshold`, `coverageThreshold`, `wordSize`, `allowedOverlap` without `referenceGenes`; `includeLoose` without `proteinModels` / `rgiModels`; `includeNudge` without `rgiModels`.

## Example

**User Prompt:**
> Does gene `AAACGTACGT` carry a beta-lactam resistance motif (`CGTACGT`)?

**Response:**
```json
{ "items": [ { "geneId": "g1", "resistanceGene": "blaX-like", "antibioticClass": "beta-lactam", "identity": 1.0 } ] }
```

Identity = 7 identical columns / 7 alignment columns = 1.

## References

- [MetagenomicsAnalyzer.Resistance.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.Resistance.cs)
- Zankari E. et al. (2012) J. Antimicrob. Chemother. 67:2640 (ResFinder).

## See Also

- [find_resistance_genes_in_contigs](find_resistance_genes_in_contigs.md)
- [predict_functions](predict_functions.md)
