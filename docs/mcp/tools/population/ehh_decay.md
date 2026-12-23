# ehh_decay

Extended haplotype homozygosity (EHH) decay from a core SNP, with missing alleles.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `ehh_decay` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateEhhDecay` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

For the chromosomes with `coreAllele` at `coreIndex`, returns EHH (Sabeti et al. 2002) at every marker: 1 at the core and, moving away in both directions, the probability that two core-carrying chromosomes are identical over the window between the core and the marker (Σ C(n_h,2) / C(n,2) over the haplotypes h). Characters of `missingAlleles` (default `.` and `?`) are missing calls: `assume_shared` (default; scikit-allel `ihs`/`ihh01_scan`) keeps a pair sharing across a marker where either chromosome is missing and keeps all pairs of the core allele in the denominator; `exclude_chromosome` (rehh `calc_ehh`/`update_hap`) removes a chromosome from its haplotype group at the marker where it is missing, so the denominator shrinks (a group of one chromosome is never removed, as in rehh). A chromosome whose core allele is missing is not used. Values are null where fewer than two chromosomes remain; every value is null except the core when fewer than two chromosomes carry the allele. Without missing alleles both treatments equal scikit-allel `ehh_decay`. Reference agreement: assume_shared 4493 iHS values vs scikit-allel max |Δ| 4.4e-16; exclude_chromosome 644,452 EHH values vs rehh 3.2.3 max |Δ| 5e-16 (rehh's loop mishandles a haplotype group that is missing entirely at one marker; that group removal is implemented as documented in `update_hap`).

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs) (`CalculateEhhDecay`)
- Algorithm doc: [Integrated_Haplotype_Score.md](../../../algorithms/Population_Genetics/Integrated_Haplotype_Score.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `haplotypes` | string[] | Yes | One phased haplotype per chromosome, equal length |
| `coreIndex` | integer | Yes | Core marker |
| `coreAllele` | string | Yes | One character, e.g. `"1"` |
| `missingAlleleHandling` | string | No | `assume_shared` (default) or `exclude_chromosome` |
| `missingAlleles` | string | No | Missing characters (default `".?"`) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `carriers` | integer | Chromosomes carrying the core allele |
| `ehh` | (number \| null)[] | EHH per marker |

## Errors

| Code | Message |
|------|---------|
| 1001 | coreAllele must be a single character; unknown missingAlleleHandling; haplotypes of unequal length; core index outside the haplotypes. |

## Examples

### Example 1: `1.1`, `111`, `101`, `111`

assume_shared: 4 of the 6 pairs stay compatible → `ehh = [1, 0.6667, 0.6667]`. exclude_chromosome: `1.1` leaves its group, 111/101/111 remain → `[1, 0.3333, 0.3333]` (rehh `calc_ehh`: 1, 0.3333333, 0.3333333).

```json
{ "tool": "ehh_decay", "arguments": { "haplotypes": ["1.1","111","101","111"], "coreIndex": 0, "coreAllele": "1", "missingAlleleHandling": "exclude_chromosome" } }
```

## Performance

- **Time Complexity:** O(n·L) (assume_shared with a missing allele: O(n²·L))
- **Space Complexity:** O(n²) worst case

## References

- Sabeti, P. C. et al. 2002. Detecting recent positive selection in the human genome from haplotype structure. *Nature* 419:832–837.
- Miles, A. et al. scikit-allel `ihs`, `ehh_decay`; Gautier, M. and Vitalis, R. 2012. rehh. *Bioinformatics* 28:1176–1177.

## See Also

- [ihs_from_haplotypes](ihs_from_haplotypes.md), [integrated_haplotype_score](integrated_haplotype_score.md)
