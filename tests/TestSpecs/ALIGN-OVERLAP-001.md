# Test Specification: ALIGN-OVERLAP-001

**Test Unit ID:** ALIGN-OVERLAP-001
**Area:** Assembly (Alignment project)
**Algorithm:** Overlap alignment (ends-free affine-gap) and EMBOSS nucleotide matrices
**Status:** ☑ Documented (inventory of existing tests; no new test code)
**Algorithm page:** [Overlap_Alignment.md](../../docs/algorithms/Assembly/Overlap_Alignment.md)

---

## 1. Implementation

`OverlapAlignment`, `EmbossSubstitutionMatrices` (Seqeron.Genomics.Alignment).

## 2. Test inventory

| Test class | Covers |
|------------|--------|
| `SequenceAssembler_GappedOverlap_Tests` | SuffixPrefix / AllEndsFree modes, ABySS and EDNAFULL scoring, merger |
| `SequenceAssembler_EmbossMatrices_Tests` | EDNAFULL / EDNAMAT / EDNASIMPLE data and parser |
| `BlastStatistics_EdnaFull_ExactValues_R2WP6_Tests` | EDNAFULL exact values |
| `SequenceAssembler_NonAsciiFold_R2WP2_Tests` | ASCII-only case folding |
| `SequenceAssembler_NonAsciiFold_R4WP3_Tests` | ASCII-only case folding (further sites) |

## 3. Open items

Direct oracles for helpers reached only through pipelines: audit item A22-10 (`ASSEMBLY-COMPLETE-001`).
