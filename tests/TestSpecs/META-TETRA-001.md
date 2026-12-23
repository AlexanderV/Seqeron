# Test Specification: META-TETRA-001

**Test Unit ID:** META-TETRA-001
**Area:** Metagenomics
**Algorithm:** TETRA Tetranucleotide Z-score Signature
**Status:** ☑ Validated — review B17 (2026-12-23), State FIXED (strand-junction words)
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

| # | Source |
|---|--------|
| 1 | Teeling H, Waldmann J, Lombardot T, Bauer M, Glöckner FO (2004). *TETRA: a web-service and a stand-alone program …* BMC Bioinformatics 5:163 (open-access PMC529438) — method, reverse-complement extension, Pearson comparison. |
| 2 | Teeling H et al. (2004). *Application of tetranucleotide frequencies for the assignment of genomic fragments.* Environ Microbiol 6(9):938–947 — the explicit z-score equations. |
| 3 | Schbath S (1995/1997) — variance approximation for overlapping-word counts under a maximal-order Markov model. |
| 4 | Corroborating verbatim equations: BMC Genomics 2019 12864-019-6119-x; PLoS One 0008113 (genomic-signature literature). |

## 2. Canonical Method(s)

`CalculateTetranucleotideZScores(string)`, `TetranucleotideZScoreCorrelation(string, string)`

- **Source file:** `src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs`
- **Test fixture:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_TetranucleotideZScore_Tests.cs`
- **Canonical building blocks:** `KmerAnalyzer.CountKmers` (ACGT only), `KmerAnalyzer.GenerateAllKmers(4)`,
  `DnaSequence.GetReverseComplementString`, `StatisticsHelper.PearsonCorrelation`.
- **MCP:** no tool exposes the signature; `bin_contigs` uses it through `BinContigs`.

## 3. Formulas

N(·) = overlapping occurrences on the sequence plus those on its reverse complement, each strand counted
separately (pyani `tetra.py`); words with a non-ACGT symbol are not counted.

- Expected count: **E(n1n2n3n4) = N(n1n2n3)·N(n2n3n4) / N(n2n3)**
- Variance (Schbath): **var = E · [N(n2n3) − N(n1n2n3)]·[N(n2n3) − N(n2n3n4)] / N(n2n3)²**
- Z-score: **Z = (N(n1n2n3n4) − E) / √var**, for all 256 words
- Comparison: **Pearson r** of the two aligned 256-component z-vectors.

## 4. Contract / Invariants

- Correlation ∈ [−1, 1]; identical non-constant signatures → 1; constant signature → 0 (not NaN).
- z(ACGT) = √6 for `ACGTACGTTCGA` (E = 8/3, var = 8/27).
- z(w) = z(reverse-complement(w)) for all 256 words.
- N(n2n3)=0 or var≤0 → z=0. Null/empty/no run of 4 ACGT bases → all-zero 256-map.
- Contigs joined with `N` pool their counts; contig orientation does not matter.

## 5. Reference oracle (`tools/review/oracles/B17/tetra_oracle.py`, 300 random pairs with N/IUPAC/lowercase)

- Library vs the formula (per-strand counting): max |Δz| = 0, max |Δr| = 7e-16.
- A parametrised port equals pyani 0.2.12 and master exactly (max |Δz| = 0).
- pyani deviates from the formula: only observed words are scored; zero variance gives 1/N(n2n3)²; the last
  tetranucleotide window of each strand is not counted. Library vs pyani as is: max |Δr| = 0.42 (short
  inputs), 0.004 for inputs of at least 5 kb. These are not reproduced.

## 6. Test Map (fixture → spec)

| Test | Asserts |
|------|---------|
| M-Z1 | z(ACGT)=√6 (hand-derived) |
| M-Z2 | 256-component signature, keyed by 4-mers |
| M-Z3 | absent middle dinucleotide → z=0 |
| M-Z4 | null/empty/single-base → all-zero |
| M-Z5 | case ignored |
| M-Z6 | self-correlation = 1.0 |
| M-Z7 | similar > dissimilar |
| M-Z8 | correlation symmetric |
| M-Z9 | strand symmetry z(w)=z(rc(w)) |
| M-Z10 | no word across the strand junction |
| M-Z11 | oracle z-scores and correlation |
| M-Z12 | N-joined contigs independent of contig orientation |
| S-Z1 | correlation vs empty = 0 |
