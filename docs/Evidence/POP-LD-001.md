# Evidence: POP-LD-001 - Linkage Disequilibrium

## Test Unit
- **ID:** POP-LD-001
- **Area:** Population Genetics (PopGen)
- **Methods:** CalculateLD, FindHaplotypeBlocks

## Sources opened (2026-12-23)

| Source | What it establishes |
|--------|---------------------|
| PLINK 1.9 documentation, https://www.cog-genomics.org/plink/1.9/ld | `--r2` = squared allele-count correlation; `dprime` switches r2 and D' to the maximum-likelihood solution of the haplotype cubic; `--blocks` = Haploview's reading of Gabriel et al. with 90% D' intervals, strong LD 0.70/0.98, recombination < 0.90, fraction > 0.95, MAF 0.05, 200 kb, 20 kb / 30 kb limits, inclusive lower bound on the outermost pair |
| PLINK 1.07 `blox.cpp`, https://sources.debian.org/src/plink/1.07%2Bdfsg-5/blox.cpp | The Haploview procedure: D' likelihood grid and tail bounds, small-block lower bounds 0.80 / 0.50 / 0.50, informative minima 1 / 3 / 6, longest-first greedy selection |
| PLINK 1.9 `plink_ld.c`, https://raw.githubusercontent.com/chrchang/plink-ng/master/1.9/plink_ld.c | Tie order of equal-span candidates; `--blocks` follows Haploview (read for behaviour, no code copied) |

Gabriel et al. (2002) itself (Science, paywalled) was not opened; the block definition is taken from the two
implementations above, which are its reference implementations.

## Reference values

Tools: PLINK v1.90b7.2, haplo.stats 1.9.5.1, scikit-allel 1.3.13. The 60 x 11 genotype fixture is in the test file.

| Pair | D | abs D' | r2 (`--r2`) | r2 haplotype |
|------|---|--------|-------------|--------------|
| s0, s1 | -0.224074 | 1 | 1 | 1 |
| s0, s5 | -0.0360861 | 0.183912 | 0.0422102 | 0.0276443 |
| s5, s7 | 0.201995 | 0.958746 | 0.924211 | 0.919195 |

`--blocks` on the fixture: s0-s4, s5-s7, s9-s10. `haplo.em`: block 1 = 10000 0.35, 01010 0.3333333,
10111 0.3166667; block 2 = 010 0.3583333, 000 0.3330596, 101 0.291363 (others below 0.01).

Other sourced cases: identical genotypes 0,0,1,1,2,2 give no block with 6 individuals and one with 18 or more;
2-variant blocks span at most 20000 bp and 3-variant blocks 30000 bp; only double heterozygotes give r2 = 1,
D' = 1, D = -0.25; a monomorphic variant is undefined (scikit-allel `nan`; PLINK `--ld` refuses).

## Founders and chromosome X (B16 A23)

PLINK 1.9 `plink_ld.c` (`haploview_blocks`): founders only, `--haploid` fix sets heterozygous male X calls to
missing, homozygous male calls count one haplotype. Cross-check against PLINK 1.90b7.2 `--blocks no-pheno-req` on
3000 simulated data sets (1500 chrX with males and non-founders, 1500 autosomal; 2879 blocks): 3000 identical after
round 2 (2999 before). The one differing autosomal set (generator seed 1155, variants s2 and s4: genotype table
[[0,0,0],[0,2,9],[0,6,27]], 45 founders) was traced to the following proven cause. The likelihood cubic has two roots,
x = 0 (D' = 1, `plink --ld` "Solution #1") and the maximum x = h/2, where D = 0 exactly (log-likelihood -58.5774
against -58.8399 at x = 0). At D = 0 the sign of D in `haploview_blocks_classify` is rounding noise
(`(freq11 + best_sol) - freqx1 * freq1x` = -1.1e-16 in PLINK's frequency arithmetic), and the sign selects the orientation of
the D' grid: flipped, the pair's one-sided bounds are (3, 96), not flipped (0, 42). This implementation solved the cubic in
counts and tested D with different rounding, so it took the other orientation; with (0, 42) the pair counted as
uninformative instead of showing recombination and the 7-variant candidate block was rejected (PLINK accepts it).
Fix: `TryEstimateTwoLocus` now follows `em_phase_hethet` of PLINK 1.9 plink_ld.c step by step (frequency-scale cubic,
`cubic_real_roots` tolerances 2^-30 / 2^-35, root filtering and clamping to [0, h/2N], boundary fallback, first of equal
likelihoods wins) and `DPrimeConfidenceBounds` the arithmetic of `haploview_blocks_classify` (flip when D < 0.0 in that
arithmetic, grid from `quantile * (0.01 * dMax) + f1x * fx1`). Test `FindHaplotypeBlocks_CubicWithTwoRoots_MatchesPlink`
locks the seed-1155 data set. chrX two-variant haplotype frequencies (450 blocks) equal `plink --ld` within 5e-7.

## Defects of the previous implementation

- `D = Cov(genotypes)/2` then `|D| / D_max` clamped to 1: for genotypes 0,0,1,1,2,2 at both loci D = 1/3 exceeds
  D_max = 0.25; for (0,0),(0,1),(1,1),(1,2),(2,2),(2,0) it gave D' = 0.3333, PLINK 0.243209.
- Blocks were runs of adjacent pairs with r2 >= 0.7, not the Gabriel definition; identical genotypes in 6
  individuals formed a block that PLINK rejects.
- `Haplotypes` was always empty; monomorphic input returned 0; genotype values were not validated; unequal
  genotype lists were silently truncated.

## Last Updated
2026-12-23
