# TestSpec: POP-LD-001 - Linkage Disequilibrium

## Test Unit Information
- **ID:** POP-LD-001
- **Area:** Population Genetics (PopGen)
- **Status:** Complete
- **Evidence:** [POP-LD-001.md](../../docs/Evidence/POP-LD-001.md)

## Methods Under Test

| Method | Class | Type |
|--------|-------|------|
| `CalculateLD(var1, var2, genotypes, distance)` | PopulationGeneticsAnalyzer | Canonical |
| `FindHaplotypeBlocks(variants, options)` | PopulationGeneticsAnalyzer | Canonical |

## Cases (`PopulationGeneticsAnalyzer_LinkageDisequilibrium_Tests.cs`)

| ID | Case | Source |
|----|------|--------|
| M1 | D, D', r2, haplotype r2 on three fixture pairs with missing calls | PLINK `--r2`, `--r2 dprime d` |
| M2 | Perfect LD: D = 0.25 | PLINK `--ld` |
| M3 | Independent design: all zero | definition |
| M4 | Monomorphic / empty / nothing typed at both: NaN | scikit-allel, PLINK |
| M5 | Only double heterozygotes: phased solution | PLINK `--r2 dprime d` |
| M6 | Pairwise deletion of missing calls; genotype above 2 throws; ids and distance kept | contract |
| M7 | Fixture blocks and haplotype frequencies (input order reversed) | PLINK `--blocks`, `haplo.em` |
| M8 | Confidence bounds, not point estimates (6 vs 18 individuals) | PLINK `--blocks` |
| M9 | 20 kb / 30 kb limits for 2 / 3 variants | PLINK `--blocks` |
| M10 | Unlinked variant separates blocks; fewer than 2 variants | PLINK `--blocks` |
| M11 | MaxSpan, MinMaf options; invalid input throws | contract |
| M12 | chrX: hemizygous males, founders only; autosomal non-founders excluded | PLINK `--blocks no-pheno-req` |
| M13 | chrX haplotype frequencies with hemizygotes; flag-length validation | PLINK `--ld`, contract |
| M14 | Two-root cubic with D = 0 at the maximum (`FindHaplotypeBlocks_CubicWithTwoRoots_MatchesPlink`, 12 variants x 45 founders, seed 1155 of the 3000-set cross-check) | PLINK 1.90b7.2 `--blocks no-pheno-req`; `em_phase_hethet` / `haploview_blocks_classify` of plink_ld.c |

The MCP tools are covered by `LinkageDisequilibriumTests` and `HaplotypeBlocksTests`.

## Last Updated
2026-12-23
