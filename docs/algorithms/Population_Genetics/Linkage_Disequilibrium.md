# Linkage Disequilibrium and Haplotype Blocks

| Field | Value |
|-------|-------|
| Algorithm Group | Population Genetics |
| Test Unit ID | POP-LD-001 |
| Implementation Status | Implemented |
| Last Reviewed | 2026-12-23 |

## 1. Overview

`PopulationGeneticsAnalyzer.CalculateLD` computes pairwise linkage disequilibrium (LD) between two biallelic
variants from unphased diploid genotypes: `D`, `|D'|`, the haplotype `r^2` and the genotype-count `r^2`.
`FindHaplotypeBlocks` calls haplotype blocks by the D' confidence-interval definition of Gabriel et al. (2002)
in the form implemented by Haploview and PLINK 1.9 `--blocks`, and reports EM haplotype frequencies per block.

## 2. Formal Basis

### 2.1 Quantities

With haplotype frequency `p_AB` and allele frequencies `p_A`, `p_B` (`q = 1 - p`):

- `D = p_AB - p_A p_B`
- `D' = D / D_max`, `D_max = min(p_A q_B, q_A p_B)` if `D >= 0`, else `min(p_A p_B, q_A q_B)` (Lewontin 1964)
- `r^2 = D^2 / (p_A q_A p_B q_B)` (Hill and Robertson 1968)

### 2.2 Unphased genotypes

The phase of every genotype combination is known except the double heterozygote. With `h` double heterozygotes,
`x` of them in the `AB/ab` phase, and `n11, n12, n21, n22` the certain haplotype counts, the likelihood
stationary points solve the cubic `x (P + Q) = h P`, `P = (n11 + x)(n22 + x)`,
`Q = (n12 + h - x)(n21 + h - x)` (Hill 1974; Gaunt, Rodriguez and Day 2007). The root (or end of `[0, h]`)
of largest likelihood gives `p_AB`. The solution follows PLINK 1.9 `em_phase_hethet` step by step (frequency-scale cubic,
real roots by `cubic_real_roots` with tolerances 2^-30 / 2^-35, roots outside `[0, h/2N]` dropped or clamped, the two
boundary points when no root is left, the first of equal likelihoods wins), because at degenerate data (a D of exactly 0,
repeated roots) the choice, and the rounding-level sign of D that orients the D' grid, decide block membership.

`RSquared` is instead the squared Pearson correlation of the allele counts 0/1/2, which needs no phasing
(Rogers and Huff 2009; PLINK `--r2`; scikit-allel `rogers_huff_r`). It equals the haplotype `r^2` in
expectation under random mating, not sample by sample. `D = Cov/2` is **not** used: it assumes Hardy-Weinberg
proportions and can exceed `D_max`.

### 2.3 D' confidence bounds

The likelihood of `D'` is evaluated at 0, 0.01, ..., 1 with the allele frequencies fixed (at 1 the zero
haplotype frequency is floored at 1e-10) and normalised to sum 1. The lower bound is one grid step below the
first value where the cumulative likelihood from 0 exceeds 0.05; the upper bound is one step above the
corresponding value counted from 1 (Wall and Pritchard 2003; Haploview).

### 2.4 Block definition

1. Variants with minor allele frequency below `MinMaf` (0.05) are ignored.
2. A pair is in **strong LD** when `low > 0.70` and `high >= 0.98`; shows **recombination** when
   `high < 0.90`; otherwise it is uninformative.
3. Candidate blocks are variant ranges (within `MaxSpan`, 200 kb) whose outermost pair has `low >= 0.70`
   (the Haploview inclusive quirk) and `high >= 0.98`.
4. Candidates are processed longest first; one whose first or last variant already lies in an accepted block is
   skipped.
5. A candidate is accepted when enough pairs are informative and `strong / (strong + recombination) > 0.95`:

| Variants | Strong lower bound | Informative pairs needed | Largest span |
|----------|--------------------|--------------------------|--------------|
| 2 | > 0.80 | 1 | 20 kb |
| 3 | > 0.50 | 3 | 30 kb |
| 4 | > 0.50 | 6 | MaxSpan |
| 5 or more | > 0.70 | 6 | MaxSpan |

### 2.5 Haplotype frequencies

EM of Excoffier and Slatkin (1995), from equal frequencies of every compatible haplotype. Above 2^20 compatible
haplotype pairs, loci are inserted one at a time and vanishing haplotypes dropped (progressive insertion, as in
haplo.stats); that path is a search heuristic and may end in a local maximum, as any EM may.

## 3. Contract

| Input | Meaning |
|-------|---------|
| `genotypes` / `Genotypes` | Count of one (the same) allele per individual: 0, 1, 2; negative = missing; above 2 throws `ArgumentOutOfRangeException` |
| `distance` | Copied to the result |
| `options` | `HaplotypeBlockOptions`: `MinMaf` 0.05, `StrongLowCi` 0.70, `StrongHighCi` 0.98, `RecombinationHighCi` 0.90, `InformativeFraction` 0.95, `MaxSpan` 200000, `LimitSmallBlockSpan` true, `MinHaplotypeFrequency` 0.01, `Founders` null (all), `ChromosomeX` false, `Males` null (required with `ChromosomeX`; flag lists of another length throw) |

| Output | Meaning |
|--------|---------|
| `D`, `DPrime`, `HaplotypeRSquared` | Maximum-likelihood values; `D` is signed (counted alleles), `DPrime` is `abs(D')` |
| `RSquared` | Genotype-count correlation squared |
| `HaplotypeBlock.Start/End/Variants` | Positions of the outer variants; ids of the variants that passed the MAF filter |
| `HaplotypeBlock.Haplotypes` | `(string, frequency)`, one `0`/`1` character per variant (`1` = counted allele), most frequent first |

Assumptions: `CalculateLD` expects unrelated individuals and autosomal variants. One chromosome per call, the same
individual order in every genotype list (lists of different length throw). Missing calls are deleted pairwise for
LD; in the haplotype EM a missing call is compatible with either allele.

`FindHaplotypeBlocks` as PLINK `--blocks` and Haploview: with `Founders`, only founders are used (MAF, D' intervals
and haplotype EM). With `ChromosomeX` (non-pseudoautosomal X) males are hemizygous: a heterozygous male call is set to
missing, a homozygous one is one haplotype in the D' haplotype counts and in the EM, and each male counts once in the
minor allele frequency. PLINK also drops samples without a phenotype unless `no-pheno-req`; no phenotype exists here.

A monomorphic variant, or no individual typed at both, gives `NaN` for all four statistics (the MCP tool returns
`null`). `RSquared` alone is `NaN` when a variant is polymorphic only through heterozygotes in every individual.

## 4. Complexity

| Operation | Time | Space |
|-----------|------|-------|
| `CalculateLD` | O(n) | O(1) |
| Block search, `m` variants, `w` within `MaxSpan` | O(m w (n + 101)) for the pairs, plus O(k^2) for each candidate of fewer than 5 variants | O(m w) |
| Haplotype EM | O(iterations x compatible pairs) | O(haplotypes) |

## 5. Verification

- 7368 random variant pairs (missing calls included): `DPrime`, `HaplotypeRSquared` equal PLINK 1.9 `--r2 dprime`
  and `RSquared` equals `--r2`, to the six printed digits.
- 4000 random data sets (5768 blocks): block membership identical to PLINK 1.9 `--blocks` at the default
  informative fraction.
- 150 blocks: haplotype frequencies equal `haplo.stats::haplo.em` within 2e-7.
- Founders and chromosome X: 3000 simulated data sets (2879 blocks), PLINK 1.9 `--blocks no-pheno-req`: all 1500
  chrX sets and all 1500 autosomal sets identical (1499 before the `em_phase_hethet` port: the difference was a pair
  with a two-root cubic and D = 0 whose rounding-level sign orients the D' grid, see the POP-LD-001 Evidence).
  450 chrX two-variant haplotype frequencies equal `plink --ld` within 5e-7.

PLINK 1.9 differs from Haploview when `InformativeFraction` is changed (for 3 and 4 variants PLINK counts strong
pairs only, without requiring the informative minimum); this implementation follows Haploview.

## 6. Location

[PopulationGeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs);
tests in [PopulationGeneticsAnalyzer_LinkageDisequilibrium_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Population/PopulationGeneticsAnalyzer_LinkageDisequilibrium_Tests.cs);
[Evidence](../../Evidence/POP-LD-001.md); [TestSpec](../../../tests/TestSpecs/POP-LD-001.md).

## 7. References

1. Lewontin, R. C. 1964. Genetics 49(1):49-67.
2. Hill, W. G., and A. Robertson. 1968. Theor. Appl. Genet. 38:226-231.
3. Hill, W. G. 1974. Heredity 33:229-239.
4. Excoffier, L., and M. Slatkin. 1995. Mol. Biol. Evol. 12:921-927.
5. Gabriel, S. B., et al. 2002. Science 296:2225-2229.
6. Wall, J. D., and J. K. Pritchard. 2003. Am. J. Hum. Genet. 73:502-515.
7. Gaunt, T. R., S. Rodriguez, and I. N. Day. 2007. BMC Bioinformatics 8:428.
8. Rogers, A. R., and C. Huff. 2009. Genetics 182:839-844.
9. PLINK 1.9 LD documentation: https://www.cog-genomics.org/plink/1.9/ld
10. PLINK 1.07 `blox.cpp` (port of Haploview `FindBlocks.java`): https://sources.debian.org/src/plink/1.07%2Bdfsg-5/blox.cpp
