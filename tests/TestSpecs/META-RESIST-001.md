# Test Specification: META-RESIST-001

**Test Unit ID:** META-RESIST-001
**Area:** Metagenomics
**Algorithm:** Antibiotic Resistance Gene Detection (ResFinder acquired-gene search; CARD RGI protein homolog model)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Zankari et al. (2012), JAC 67(11):2640–2644 (ResFinder) | 1 | https://academic.oup.com/jac/article/67/11/2640/707208 | 2026-06-13 |
| 2 | genomicepidemiology/resfinder (reference impl. defaults) | 3 | https://github.com/genomicepidemiology/resfinder | 2026-06-13 |
| 3 | Pipeline validation, Sci Rep (2023) 13 | 1 | https://www.nature.com/articles/s41598-023-42154-6 | 2026-06-13 |
| 4 | Benchmarking AMR-gene ID methods, JAC (2016) 71(9):2484 | 1 | https://academic.oup.com/jac/article/71/9/2484/2238319 | 2026-06-13 |
| 5 | Li H (2018), On the definition of sequence identity | 3 | https://lh3.github.io/2018/11/25/on-the-definition-of-sequence-identity | 2026-06-13 |
| 6 | CARD RGI (McMaster) | 5 | https://card.mcmaster.ca/analyze/rgi | 2026-06-13 |

Reference code (authoritative for the rules below): `cgecore` 2.0.1 `blaster.py`, ResFinder 4.7.3, arpcard/rgi `HomologModel.py`; values from `tools/review/oracles/B17/resistance_oracle.py`.

---

## 2. Canonical Methods Under Test

| Method | Type |
|--------|------|
| `FindAntibioticResistanceGenes` | ResFinder search |
| `FindResistanceGenesByProteinHomology` | RGI homolog model |
| `FindResistanceGenes` | exact markers, delegates to `FindAntibioticResistanceGenes` |

## 3. Invariants

| ID | Invariant |
|----|-----------|
| INV-1 | identity in [0, 1]; coverage of an unsplit hit in [0, 1] |
| INV-2 | a hit is reported only if identity and coverage reach the thresholds |
| INV-3 | hits of one contig overlapping by >= allowedOverlap compete on identity x coverage |
| INV-4 | exact full-length match: identity 1, coverage 1, on either strand |
| INV-5 | defaults 0.90 / 0.60 / word 28 / overlap 30 |

## 4. Test Cases

| ID | Case | Expected |
|----|------|----------|
| M1 | two genes on one contig, one reverse strand | both, sourced coordinates |
| M2 | 3-bp deletion | gapped hit, identity = coverage = 0.975 |
| M3 | contig edge 70 % / 50 % | reported / rejected by the 0.60 floor |
| M4 | gene split by an insertion | two pieces, combined coverage 1 |
| M5 | overlapping alleles | best identity only |
| M6 | identity threshold, lower case | sourced |
| M7 | gene shorter than the word size | no hit; hit with smaller word |
| M8 | RGI Perfect / flanked Perfect / Strict / Loose | default `blastp` bit scores (170.244 / 171.4 / 154.451 / 66.6254) |
| M9 | Loose hidden by default; best category only | RGI `results()` |
| M9b | Two HSPs of one model are both reported (154.836 and 78.9518 bits, coordinates) | RGI `HomologModel.py`, BLAST+ 2.12 |
| S1 | invalid arguments, empty / all-N contig | exceptions / empty |

## 5. Test Files

- `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_FindAntibioticResistanceGenes_Tests.cs` (canonical)
- `FindResistanceGenes_*` in `MetagenomicsAnalyzerTests.cs`; Fuzzing / Properties / Metamorphic / Combinatorial metagenomics fixtures
- `tests/Seqeron/Seqeron.Mcp.Metagenomics.Tests/FindResistanceGenesTests.cs`
