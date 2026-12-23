# Test Specification: CHROM-HOR-001

**Test Unit ID:** CHROM-HOR-001
**Area:** Chromosome
**Algorithm:** Higher-Order Repeat (HOR) Detection
**Status:** Reviewed 2026-12 (campaign B19)
**Last Updated:** 2026-12-23

## 1. Evidence

| # | Source | Confirms |
|---|--------|----------|
| 1 | McNulty & Sullivan 2018, PMC6121732 | HOR definition: "where the next monomer shows nearly total sequence identity to the first monomer in the HOR"; 97-100 % between copies, 50-70 % within |
| 2 | Rosandić et al. 2024, PMC11050224 | divergence between copies below 5 % |
| 3 | T2T-CHM13v2.0 with the T2T censat track, CC0 | real arrays |

## 2. Method

`DetectHigherOrderRepeat(string sequence, int monomerLength = 171)`

- Source: `src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.AlphaSatellite.cs`
- Tests: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_HigherOrderRepeat_Tests.cs`

## 3. Contract

- Alpha satellite is cut at its monomer boundaries; other sequence, or `monomerLength` ≠ 171, into fixed pieces.
- Period = most frequent distance to the next monomer with ≥ 95 % identity, if at least half of the eligible monomers recur.
- `HasHigherOrderStructure` ⇔ period ≥ 2; copy number = ⌊monomers / period⌋.
- `PeriodSupport` = fraction of eligible monomers whose next copy is exactly one period away.

## 4. Test groups

| Group | Expected | Basis |
|-------|----------|-------|
| 13 CHM13 arrays | published period (2, 5, 6, 8, 12, 15, 16, 18, 20, 34), unit length, support | oracle script |
| Monomeric array (chr5) | no HOR | censat annotation |
| Reverse complement with a flank | same period | contract |
| 3-monomer unit with one monomer deleted | period 3, support 17/20 | hand-derived |
| Synthetic units A,B,C and A,B with exact copies | period, copy number, identities | hand-derived |
| Identical monomers; unrelated monomers; empty; one monomer; partial tail; `monomerLength` 0 | contract values | contract |
