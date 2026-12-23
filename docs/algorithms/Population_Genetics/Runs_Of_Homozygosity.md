# Runs of Homozygosity (ROH) and Genomic Inbreeding (F_ROH)

| Field | Value |
|-------|-------|
| Algorithm Group | PopGen |
| Test Unit ID | POP-ROH-001 |
| Related Projects | Seqeron.Genomics.Population |
| Implementation Status | Reference (verified against PLINK 1.90b7.2 and detectRUNS) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

A run of homozygosity (ROH) is a stretch of a chromosome over which an individual is homozygous at (nearly) every marker. `FindROH` detects runs with the scanning-window algorithm of PLINK `--homozyg` [2]; `FindROHConsecutive` with the window-free consecutive-runs method [3]; `CalculateInbreedingFromROH` turns runs into F_ROH [1].

## 2. Scientific / Formal Basis

### 2.1 F_ROH

McQuillan et al. [1]: F_ROH = ΣL_ROH / L_AUTO, where ΣL_ROH is the total length of an individual's autosomal ROH above a minimum length and L_AUTO the length of the autosomal genome covered by SNPs, excluding centromeres (2,673,768 kb in their data; it exceeds the `Int32` range).

### 2.2 PLINK scanning window (`FindROH`)

Per chromosome, SNPs in position order [2][4]:

1. A window of W = `windowSnps` consecutive SNPs slides one SNP at a time. A window is a *hit* when it has ≤ `windowMaxHeterozygotes` heterozygous and ≤ `windowMaxMissing` missing calls. With fewer than W SNPs there is no window and no ROH.
2. A SNP is eligible when (hit windows containing it) / D ≥ `windowThreshold`, where D is the number of windows covering it.
3. Consecutive eligible SNPs form a segment. It is cut where neighbouring SNPs are more than `maxGap` apart. With `maxHeterozygotes` set (`--homozyg-het`) it is also cut before each heterozygote that would exceed the limit (the next piece starts at that heterozygote; with limit 0 the heterozygote is skipped).
4. A segment is reported when SNP count ≥ `minSnps`, length = End − Start + 1 ≥ `minLength`, and length ≤ `maxBpPerSnp` × SNP count. A failing segment is dropped, not trimmed.

**PLINK end-of-chromosome behaviour (reproduced).** When a chromosome has fewer than 2W − 1 SNPs, PLINK's D for SNPs from index n − W + 1 (0-based) is min(n − i, W), larger than their true coverage. Example: exactly 50 homozygous SNPs with the defaults give a run over SNPs 30–49 only. Observed with PLINK 1.90b7.2.

### 2.3 Consecutive runs (`FindROHConsecutive`)

Rules of `consecutiveRUNS.run` (detectRUNS) [3]: a run starts at a homozygous SNP and takes the following SNPs; it ends before the heterozygote that exceeds `maxHeterozygotes` (maxOppRun) or the missing call that exceeds `maxMissing` (maxMissRun; that SNP belongs to no run), or where the distance to the previous SNP is ≥ `maxGap`. Tolerated heterozygous/missing calls at the end of a run are part of it. Kept when SNP count ≥ `minSnps` and End − Start ≥ `minLength`.

### 2.4 Invariants

| ID | Invariant |
|----|-----------|
| INV-01 | Every run has SnpCount ≥ minSnps and satisfies the length (and, for `FindROH`, density) bounds |
| INV-02 | Runs are disjoint and emitted in ascending Start order |
| INV-03 | `maxHeterozygotes`, when set, bounds the heterozygotes of every run |
| INV-04 | 0 ≤ F_ROH ≤ 1 for disjoint autosomal runs within L_AUTO |

## 3. Contract

### 3.1 Parameters

| Name | `FindROH` default | `FindROHConsecutive` default | PLINK flag |
|------|------|------|------|
| `minSnps` (≥ 1) | 100 | 100 | `--homozyg-snp` |
| `minLength` bp | 1,000,000 | 1,000,000 | `--homozyg-kb` |
| `maxHeterozygotes` | null (unlimited) | 0 | `--homozyg-het` |
| `maxGap` bp | 1,000,000 | 1,000,000 | `--homozyg-gap` |
| `windowSnps` (≥ 1) | 50 | – | `--homozyg-window-snp` |
| `windowMaxHeterozygotes` | 1 | – | `--homozyg-window-het` |
| `windowMaxMissing` | 5 | – | `--homozyg-window-missing` |
| `windowThreshold` (0, 1] | 0.05 | – | `--homozyg-window-threshold` |
| `maxBpPerSnp` (≥ 1) | 50,000 | – | `--homozyg-density` |
| `maxMissing` | – | 0 | – |

`genotypes`: `(Position, Genotype)` of one chromosome of one individual, any order; 0/2 homozygous, 1 heterozygous, negative missing; a code above 2 throws `ArgumentException` (when enumerated). Argument thresholds are validated eagerly (`ArgumentNullException`, `ArgumentOutOfRangeException`). PLINK analyses autosomes only by default; pass autosomes for F_ROH. PLINK advises LD pruning and MAF filtering of the input (not done here).

### 3.2 Output

`(Start, End, SnpCount)`: positions of the first and last SNP of each run.

`CalculateInbreedingFromROH(rohSegments, long genomeLength)`: Σ(End − Start) / genomeLength; `NaN` when genomeLength ≤ 0; `ArgumentException` for End < Start. Passing run positions gives the PLINK 1.07 length (`subtract-1-from-lengths`); pass `End + 1` for PLINK 1.9 `KB`.

## 4. Complexity

`FindROH` and `FindROHConsecutive`: O(n log n) (sort) + O(n) scan, O(n) memory. F_ROH: O(m).

## 5. Implementation Notes

[PopulationGeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs), region *Inbreeding*. Implemented from the PLINK documentation [2][4] and black-box comparison with the binaries; no GPL source was used. Differential check (2026-12-23): 9,000 random chromosomes with random parameters and 200 with default parameters against PLINK 1.90b7.2, and 3,000 against detectRUNS `consecutiveRUNS.run`, all runs identical.

Not covered (PLINK features outside the unit): cross-sample ROH pools (`--homozyg group`), the optional `extend` modifier.

## 6. Example

```csharp
var snps = Enumerable.Range(0, 100).Select(i => (i * 20_000, 0)).ToList();
var runs = PopulationGeneticsAnalyzer.FindROH(snps).ToList();
// (Start: 0, End: 1_980_000, SnpCount: 100)

double fRoh = PopulationGeneticsAnalyzer.CalculateInbreedingFromROH(
    runs.Select(r => (r.Start, r.End)), 2_673_768_000L);
```

- Tests: [PopulationGeneticsAnalyzer_FindROH_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Population/PopulationGeneticsAnalyzer_FindROH_Tests.cs)
- Evidence: [POP-ROH-001-Evidence.md](../../../docs/Evidence/POP-ROH-001-Evidence.md)

## 7. References

1. McQuillan R, et al. (2008). Runs of homozygosity in European populations. Am J Hum Genet 83:359-372. https://pmc.ncbi.nlm.nih.gov/articles/PMC2556426/
2. PLINK 1.9 documentation, Runs of homozygosity: https://www.cog-genomics.org/plink/1.9/ibd ; Chang CC et al. (2015) GigaScience 4:7.
3. Marras G, et al. (2015). Anim Genet 46:110-121; detectRUNS (CRAN).
4. Meyermans R, et al. (2020). How to study runs of homozygosity using PLINK? BMC Genomics 21:94. https://doi.org/10.1186/s12864-020-6463-x
