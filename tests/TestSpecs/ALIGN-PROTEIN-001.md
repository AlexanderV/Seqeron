# Test Specification: ALIGN-PROTEIN-001

**Test Unit ID:** ALIGN-PROTEIN-001
**Area:** Assembly (Alignment project)
**Algorithm:** Protein local alignment and BLAST+ statistics components
**Status:** ☑ Documented (inventory of existing tests; no new test code)
**Algorithm page:** [Protein_Alignment_And_BLAST_Statistics.md](../../docs/algorithms/Assembly/Protein_Alignment_And_BLAST_Statistics.md)

---

## 1. Implementation

`ProteinAligner`, `BlastStatistics`, `BlastSumStatistics`, `BlastUngappedKarlin`, `BlastSeg`, `BlastCompositionAdjustment`, `BlastCompositionRedo`, `BlastProteinExtension` (Seqeron.Genomics.Alignment).

## 2. Test inventory

| Test class | Covers |
|------------|--------|
| `BlastStatistics_Tests` | Karlin-Altschul bit score / E-value / length adjustment |
| `GenomeAssemblyAnalyzer_ProteinCompleteness_Tests` | ProteinAligner and BLOSUM62 statistics through the marker search |
| `GenomeAssemblyAnalyzer_ProteinComposition_Tests` | composition-based statistics, SEG, redo |
| `GenomeAssemblyAnalyzer_ProteinSumStatistics_Tests` | sum statistics and HSP linking |
| `GenomeAssemblyAnalyzer_ProteinXDrop_Tests` | two-hit X-drop pipeline (with `_Seeding_` and `_Cutoff_` classes) |
| `MiniprotNasw_Blosum62Delegation_R10WP1_Tests` | BLOSUM62 delegation to ProteinAligner |

## 3. Open items

Direct oracles for helpers reached only through pipelines: audit item A22-10 (`ASSEMBLY-COMPLETE-001`).
