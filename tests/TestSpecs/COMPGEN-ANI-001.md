# Test Specification: COMPGEN-ANI-001

**Test Unit ID:** COMPGEN-ANI-001
**Area:** Comparative
**Algorithm:** Average Nucleotide Identity (ANI), ANIb (Goris et al. 2007)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

Sources: Goris et al. 2007 (definition, cut-offs, reciprocal search); pyani 0.2.12 `anib.py` (fragments, blastn
command line, filter, mean of BLAST identity); NCBI BLAST+ source and 2.12.0 binary (search behaviour, oracle).
Details: `docs/Evidence/COMPGEN-ANI-001-Evidence.md`.

## 2. Canonical Methods Under Test

| Method | Class | Type |
|--------|-------|------|
| `CalculateANI` | ComparativeGenomics | Canonical (one-way ANIb; `gapped: false` = ungapped BLASTN) |
| `CalculateAniForContigs` | ComparativeGenomics | Canonical (multi-record genomes) |
| `CalculateReciprocalAni` | ComparativeGenomics | Canonical (mean of both directions) |

## 3. Invariants

| ID | Invariant |
|----|-----------|
| INV-1 | ANI in [0, 1] |
| INV-2 | Identical seedable sequences give 1.0 |
| INV-3 | Only matches with identity/fragment > 0.30 and aligned fraction >= 0.70 contribute |
| INV-4 | Trailing remainder is a fragment |
| INV-5 | No qualifying match, null or empty input gives 0 |
| INV-6 | Both strands searched |
| INV-7 | Reciprocal ANI is symmetric and equals the mean of both directions |

## 4. Test Cases

Canonical file: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ComparativeGenomics_CalculateANI_Tests.cs`.
Expected values are BLAST+ 2.12.0 results under pyani's command line and filter.

| ID | Case | Expected |
|----|------|----------|
| M1 | identical | 1.0 |
| M2 | substitution every 20 nt | 969/1020 |
| M3 | reverse-complement reference | 1.0 |
| M4 | unrelated | 0 |
| M5 | no 11-mer seed | 0 |
| M6 | one inserted base | (1020/1021 + 1)/2 |
| M7 | three deleted bases, gapped / ungapped | (1017/1020 + 1)/2 ; 1.0 |
| M8 | trailing 500 nt fragment | 0.975 |
| M9 | 816/1020 aligned | 1.0 |
| M10 | 612 and 704 of 1020 aligned | 0 |
| M11 | N runs in reference or query | 1000/1020 |
| M12 | IUPAC codes (N-N, N-base, R-T) | 1014/1020 |
| M13 | minIdentity | fragment dropped from mean |
| M14 | lower case, U | 1.0 |
| M15 | contigs | (672/700 + 787/820 + 307/320)/3 |
| M16 | diverged genomes with indels (3 rate sets) | 0.89577, 0.79200, 0.94012; ungapped 0 |
| M17 | null/empty records, null lists | 0 / throws |
| M18 | fragmentLength 0; query too short to seed | throws; 0 |
| R1 | reciprocal of a genome and its duplication | 1.0, 0.975, mean 0.9875 (symmetric) |
| R2 | reciprocal null/empty, fragmentLength 0 | 0 / throws |

Fuzz, property, metamorphic, algebraic and combinatorial ANI tests use sequences long enough to seed.

## 5. Assumption Register

No assumption on the definition. Engine residual versus NCBI's binary: see the algorithm document, section 5.3.
