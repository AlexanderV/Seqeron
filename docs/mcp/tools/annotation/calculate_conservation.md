# calculate_conservation

Compute phyloP (LRT, -log10 p, negative = accelerated), phastCons (posterior probability) and GERP (rejected substitutions) scores from aligned columns under an HKY85 neutral model. neutralTree is required.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `calculate_conservation` |
| **Method ID** | `VariantAnnotator.CalculateConservation` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

phyloP tests a free tree scale against the neutral tree; GERP is L x (1 - scale) with scale in [0, 3] and at least
three species; phastCons is the posterior of the conserved state of a two-state phylo-HMM run over consecutive
positions. Gaps and N are missing data.

## Core Documentation Reference

- Source: [VariantAnnotator.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/VariantAnnotator.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `positions` | array | Yes | `{ chromosome, position, speciesAlleles }` (one character per species) |
| `neutralTree` | string | Yes | Newick tree, branch lengths in substitutions per site |
| `species` | array | No | Leaf names in the order of the alleles (default: tree order) |
| `baseFrequencies` | array | No | A, C, G, T frequencies (default 0.25 each) |
| `kappa` | number | No | HKY85 transition/transversion rate ratio (default 1) |
| `expectedLength` | number | No | phastCons expected element length (default 45) |
| `targetCoverage` | number | No | phastCons expected coverage (default 0.3) |
| `rho` | number | No | phastCons conserved-tree scale (default 0.3) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scores` | array | Per-position `{ chromosome, position, phyloP, phastCons, gerp, conservedSpeciesCount }` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Positions cannot be null or empty |

## Examples

### Example

Column `AAAAA` with tree `((hg:0.1,mm:0.3):0.05,(dog:0.2,cow:0.15):0.06,chk:0.8);` has GERP equal to the total
branch length 1.66 (no observed substitution) and a positive phyloP.

## Performance

- **Time Complexity:** O(p · k) — positions times species per position
- **Space Complexity:** O(p)

## See Also

- [find_conserved_elements](find_conserved_elements.md) - Runs of high PhastCons positions
- [predict_pathogenicity](predict_pathogenicity.md) - Uses conservation among ACMG evidence
