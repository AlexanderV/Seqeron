# Allele Frequency

| Field | Value |
|-------|-------|
| Algorithm Group | Population Genetics |
| Test Unit ID | POP-FREQ-001 |
| Related Projects | N/A |
| Implementation Status | N/A |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Allele frequency measures the relative abundance of an allele at one genetic locus within a population.[1][2] In the biallelic diploid case documented here, the frequencies are obtained by counting the allele copies contributed by homozygous and heterozygous genotypes.[1][4] This file also covers minor allele frequency (MAF), defined as the smaller of the two allele frequencies, and the repository helper that filters variants by an inclusive MAF interval.[2][5] The repository implementation provides deterministic algebraic summaries rather than a heuristic or probabilistic model.[5][6][7]

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Allele frequency, also called gene frequency, is a basic population-genetics quantity used to describe genetic variation at a locus.[1][2] For a diploid biallelic locus, the two allele frequencies summarize how often each allele copy appears across all sampled chromosomes.[1] Minor allele frequency is often used to distinguish balanced polymorphisms from rare or nearly fixed variants in downstream analyses.[2]

### 2.2 Core Model

For genotype counts $n_{AA}$, $n_{Aa}$, and $n_{aa}$ in a diploid population, the allele frequencies are:[1][4]

$$
p = \frac{2n_{AA} + n_{Aa}}{2(n_{AA} + n_{Aa} + n_{aa})}
$$

$$
q = \frac{2n_{aa} + n_{Aa}}{2(n_{AA} + n_{Aa} + n_{aa})}
$$

The minor allele frequency is the smaller of the two allele frequencies:[2]

$$
MAF = \min(p, q) = \min(f, 1 - f)
$$

The original document also recorded the common population-genetics convention that variants with $MAF \ge 0.05$ are often treated as common and those with $MAF < 0.05$ as rarer variants.[2]

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | $p + q = 1$ for any non-empty biallelic diploid sample | Every sampled chromosome copy is counted as either the first or the second allele.[1][4] |
| INV-02 | $0 \le p \le 1$ and $0 \le q \le 1$ | Each frequency is a count divided by the total allele count.[1][2] |
| INV-03 | $0 \le MAF \le 0.5$ | `MAF` is defined as the smaller of two complementary frequencies.[2][5] |
| INV-04 | Major-allele copies plus minor-allele copies equals the total allele count | Diploid allele accounting counts two alleles per individual.[1][4] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `[CalculateAlleleFrequencies] homozygousMajor` | `int` | required | Count of major-major genotypes | Must be non-negative; negative input throws `ArgumentOutOfRangeException`.[5][6][7] |
| `[CalculateAlleleFrequencies] heterozygous` | `int` | required | Count of heterozygous genotypes | Must be non-negative; negative input throws `ArgumentOutOfRangeException`.[5][6][7] |
| `[CalculateAlleleFrequencies] homozygousMinor` | `int` | required | Count of minor-minor genotypes | Must be non-negative; negative input throws `ArgumentOutOfRangeException`.[5][6][7] |
| `[CalculateMAF] genotypes` | `IEnumerable<int>` | required | Diploid genotype codes | `0 = hom ref`, `1 = het`, `2 = hom alt`; negative = missing (excluded);[8][10] `> 2` throws `ArgumentOutOfRangeException`.
| `[CalculateAlleleFrequencies(calls)] / [CalculateMultiallelicMAF] genotypeCalls` | `IEnumerable<IReadOnlyList<int>>` | required | Per-individual allele indices (VCF `GT`), any ploidy | Negative index = missing allele, excluded.[8] |
| `[CalculateMultiallelicMAF] definition` | `MinorAlleleDefinition` | `SecondMostCommon` | `SecondMostCommon`[3] or `NonMajor`[11] | Identical at biallelic loci. | |
| `[FilterByMAF] variants` | `IEnumerable<Variant>` | required | Variants to test against the MAF interval | Each `AlleleFrequency` must be in `[0, 1]` (otherwise `ArgumentOutOfRangeException` on enumeration); `NaN` (unknown) is not kept. |
| `[FilterByMAF] minMAF` | `double` | `0.01` | Lower inclusive MAF threshold | Inclusive, with PLINK's relative tolerance `2^-44`.[9] `NaN`, or `minMAF > maxMAF`, throws `ArgumentException`. |
| `[FilterByMAF] maxMAF` | `double` | `0.5` | Upper inclusive MAF threshold | Inclusive, with the same tolerance.[9] |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `[CalculateAlleleFrequencies] MajorFreq` | `double` | Frequency of the allele counted by `2 * homozygousMajor + heterozygous`.[1][7] |
| `[CalculateAlleleFrequencies] MinorFreq` | `double` | Frequency of the allele counted by `2 * homozygousMinor + heterozygous`.[1][7] |
| `[CalculateMAF] return value` | `double` | Minor allele frequency in the range `[0, 0.5]` for the documented genotype encoding.[2][5][7] |
| `[FilterByMAF] return value` | `IEnumerable<Variant>` | Lazy sequence of variants whose computed `MAF = min(AlleleFrequency, 1 - AlleleFrequency)` lies inside `[minMAF, maxMAF]`.[5][7] |

### 3.3 Preconditions and Validation

`CalculateAlleleFrequencies(int, int, int)` rejects negative genotype counts with `ArgumentOutOfRangeException`. When no allele is observed (all counts zero; empty or all-missing genotypes) the frequency is undefined and `NaN` is returned, as scikit-allel 1.3.13 `to_frequencies` returns `nan` and PLINK `--freq` writes `NA`;[8][10] the multi-allelic frequency overload returns an empty list. The MCP tools return `null` for these cases. `FilterByMAF` validates its bounds eagerly, preserves input order, and does not recompute allele frequency from genotype calls.

## 4. Algorithm

### 4.1 High-Level Steps

1. For `CalculateAlleleFrequencies`, validate that all three genotype counts are non-negative.
2. Compute the total number of allele copies as `2 * (homozygousMajor + heterozygous + homozygousMinor)`.
3. Return `(NaN, NaN)` when that total is zero; otherwise divide the counted major and minor allele copies by the total (64-bit counts).
4. For `CalculateMAF`, stream the genotypes, skip missing (negative) calls, and return `min(alt, 2N - alt) / 2N` (folded on integer counts, so the complement is exact).
5. For `FilterByMAF`, compute `min(AlleleFrequency, 1 - AlleleFrequency)` for each input `Variant` and yield only the records inside the inclusive threshold interval.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

The repository uses the genotype coding documented in both the current source and the tests: `0 = homozygous reference`, `1 = heterozygous`, and `2 = homozygous alternate`.[5][6][7] `FilterByMAF` does not inspect genotype calls; it treats `Variant.AlleleFrequency` as the source value and converts that stored allele frequency to `MAF` with `min(f, 1 - f)`.[7]

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `CalculateAlleleFrequencies` | `O(1)` | `O(1)` | Constant-time arithmetic on three counts.[5][7] |
| `CalculateMAF` | `O(n)` | `O(1)` | Single streaming pass. |
| `CalculateAlleleFrequencies(calls)` / `CalculateMultiallelicMAF` | `O(c + k log k)` | `O(k)` | `c` allele copies, `k` distinct alleles. |
| `FilterByMAF` | `O(n)` | `O(1)` incremental | Iterator over the input sequence; output size depends on the number of retained variants.[5][7] |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [PopulationGeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)

- `PopulationGeneticsAnalyzer.CalculateAlleleFrequencies(int, int, int)`: Validates non-negative counts and returns a `(MajorFreq, MinorFreq)` tuple.
- `PopulationGeneticsAnalyzer.CalculateMAF(IEnumerable<int>)`: Computes `MAF` from genotype-coded alternate-allele counts.
- `PopulationGeneticsAnalyzer.FilterByMAF(IEnumerable<PopulationGeneticsAnalyzer.Variant>, double, double)`: Lazily filters `Variant` records by an inclusive MAF interval.
- `PopulationGeneticsAnalyzer.CalculateAlleleFrequencies(IEnumerable<IReadOnlyList<int>>)`: Per-allele-index frequencies (multi-allelic, any ploidy).
- `PopulationGeneticsAnalyzer.CalculateMultiallelicMAF(..., MinorAlleleDefinition)`: MAF at multi-allelic loci.
- `PopulationGeneticsAnalyzer.Variant`: Stores the `AlleleFrequency` value consumed by `FilterByMAF`.

### 5.2 Current Behavior

`CalculateAlleleFrequencies(int, int, int)` returns `(p, q)` for the alleles the caller labelled major and minor; it does not re-order them. `FilterByMAF` is lazy and preserves input order.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Biallelic diploid allele-frequency calculation from genotype counts using `2n_hom + n_het` allele accounting.[1][4][7]
- Minor allele frequency as `min(f, 1 - f)`.[2][5][7]

**Intentionally simplified:** none. Genotype-string parsing (VCF `GT`) belongs to the VCF parser; `FilterByMAF` filters on `Variant.AlleleFrequency` by design (a record with one alternate allele is biallelic).

**Not implemented:** none for this unit.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Zero genotype counts in `CalculateAlleleFrequencies` | Returns `(NaN, NaN)` | Allele number 0: undefined.[8] |
| All homozygous major | Returns `(1.0, 0.0)` | All allele copies belong to the first allele.[5][6] |
| All homozygous minor | Returns `(0.0, 1.0)` | All allele copies belong to the second allele.[5][6] |
| All heterozygous | Returns `(0.5, 0.5)` | Each individual contributes one copy of each allele.[5][6] |
| Empty or all-missing genotypes in `CalculateMAF` | Returns `NaN` | Allele number 0: undefined.[8][10] |
| Monomorphic genotype list | Returns `0` for `MAF` | A fixed locus has no minor allele frequency.[2][5][6] |
| Empty variant list in `FilterByMAF` | Returns an empty sequence | The iterator simply yields no results.[5][6][7] |

### 6.2 Limitations

The genotype-count and dosage methods are diploid biallelic; use the genotype-call overloads for multi-allelic loci or other ploidies.

## 7. Examples and Related Material

### 7.1 Worked Example

Using the four-o'clock plant example from the original document and the cited genotype-frequency reference, a population with `49` `AA`, `42` `Aa`, and `9` `aa` individuals has `200` total allele copies, `140` copies of `A`, and `60` copies of `a`.[4][6]

$$
p(A) = \frac{2 \times 49 + 42}{200} = \frac{140}{200} = 0.70
$$

$$
q(a) = \frac{2 \times 9 + 42}{200} = \frac{60}{200} = 0.30
$$

So the minor allele frequency is `0.30`.[2][4]

### 7.2 Applications and Use Cases

Minor allele frequency is commonly used to distinguish more common from rarer variants, to filter loci before downstream association analyses, and to summarize per-locus diversity in population datasets.[2][4]

## 8. References

1. Gillespie, J. H. 2004. Population Genetics: A Concise Guide. 2nd ed. Johns Hopkins University Press.
2. Wikipedia contributors. Allele frequency. https://en.wikipedia.org/wiki/Allele_frequency
3. Wikipedia contributors. Minor allele frequency. https://en.wikipedia.org/wiki/Minor_allele_frequency
4. Wikipedia contributors. Genotype frequency. https://en.wikipedia.org/wiki/Genotype_frequency
5. [POP-FREQ-001.md](../../../tests/TestSpecs/POP-FREQ-001.md)
6. [PopulationGeneticsAnalyzer_AlleleFrequency_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Population/PopulationGeneticsAnalyzer_AlleleFrequency_Tests.cs)
7. [PopulationGeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)
8. scikit-allel 1.3.13, `AlleleCountsArray.to_frequencies` / `GenotypeArray.count_alleles` (run 2026-12-23).
9. PLINK 1.9 `plink_filter.c` `enforce_minor_allele_thresholds`, `plink_common.h` `SMALL_EPSILON`. https://github.com/chrchang/plink-ng
10. PLINK 1.9 `--freq` / `--maf` (Debian binary, run 2026-12-23).
11. PLINK 2 `plink2_help.cc`, `--maf [freq] [mode]`. https://github.com/chrchang/plink-ng
