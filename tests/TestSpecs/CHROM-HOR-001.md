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

## 5. All HORs, nested repeats and variants (2026-12-23)

`AnnotateHigherOrderRepeats(sequence, typeSimilarityPercent, maxUnitMonomers, reference)`, `FindHigherOrderRepeatCopies(annotation, repeat)`

- Source: `src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.HigherOrderRepeats.cs`,
  `src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/LouvainCommunities.cs`
- Tests: `ChromosomeAnalyzer_HigherOrderRepeatAnnotation_Tests.cs`, `Unit/Infrastructure/LouvainCommunities_Find_Tests.cs`

| Group | Expected | Basis |
|-------|----------|-------|
| 15 CHM13 arrays | threshold, number of types, unit length, repeats, score | `hor_mining_oracle.py` (networkx, edlib) |
| Default reference against a caller's reference | monomers start at AATCTGCAAG, the start of the published template; with `reference` at its own start | HiCAT `AlphaSat.fa` |
| Monomeric and diverged arrays | no HOR | same script |
| chr15 cascading 15-mer, 17.9 kb | 6 canonical copies, the 11-mer and the 4-mer variant | Glunčić et al. 2024, Fig. S3 |
| Repeat inside some or most units | HOR found; nested repeat reported; canonical unit written out | Gao et al. 2023, eq. 2-4; hand-derived |
| Deletion, duplication, foreign monomer, long insertion, two HORs, reverse strand | positions on the unit | hand-derived |
| Parameters, empty input, exceptions | contract | contract |
| Louvain: karate club, ring of 30 cliques | Q ≈ 0.42; cliques joined in pairs, Q = 0.888 | Blondel et al. 2008 |
