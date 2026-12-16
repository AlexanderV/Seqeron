# Protein Alignment and BLAST+ Statistics Components

| Field | Value |
|-------|-------|
| Algorithm Group | Assembly (protein marker completeness, miniprot mapping) |
| Test Unit ID | ALIGN-PROTEIN-001 (spec: `tests/TestSpecs/ALIGN-PROTEIN-001.md`) |
| Implementation | `Seqeron.Genomics.Alignment/ProteinAligner.cs`, `BlastStatistics.cs`, `BlastSumStatistics.cs`, `BlastUngappedKarlin.cs`, `BlastSeg.cs`, `BlastCompositionAdjustment.cs` (+ `BlastCompositionData.cs`), `BlastCompositionRedo.cs`, `BlastProteinExtension.cs` |
| MCP tools | `protein_local_align`, `blast_evalue`, `blast_karlin_p_to_e` (components also back the Chromosome protein-completeness tools) |
| Related pages | [Assembly Completeness](Assembly_Completeness.md) |

## 1. Overview

The Alignment project carries the NCBI BLAST+ building blocks used by the translated protein marker search
(`tblastn`-like) and the BUSCO-style completeness tools of `Seqeron.Genomics.Chromosome`. Each component is a
port of named functions of the NCBI C++ toolkit `src/algo/blast/core`.

## 2. Components

| Class | Role | NCBI source functions |
|-------|------|-----------------------|
| `ProteinAligner` | Exhaustive local protein alignment (Smith-Waterman-Gotoh), NCBI BLOSUM62 (order `ARNDCQEGHILKMFPSTWYVBZX*`); gap of length k costs `open + k·extend` (defaults 11 / 1); returns raw score, 0-based inclusive coordinates, identities, positives, columns | `blast_stat.c` BLOSUM62 data |
| `BlastStatistics` | Karlin-Altschul bit score and E-value, length adjustment, tabulated blastn gapped parameters (odd-score rule), BLOSUM62 gapped parameters and Spouge finite-size E-value | `BLAST_ComputeLengthAdjustment`, `Blast_GetNuclAlphaBeta`, `blastn_values_*`, `blosum62_values` |
| `BlastSumStatistics` | HSP sum statistics for linked HSP sets: `GapDecayDivisor`, `SumP`, `UnevenGapSumE`, `SmallGapSumE`, `LargeGapSumE`, `KarlinPtoE` (E = -ln(1-p)), `LnFactorial`, uneven-gap linking (tblastn defaults: decay 0.1, gap size 40, overlap 9) | `blast_stat.c`, `ncbi_math.c`, `link_hsps.c` |
| `BlastUngappedKarlin` | Query-specific ungapped lambda, K, H from the query composition against the Robinson-Robinson background (sets the ungapped X-drop and the gap trigger) | `Blast_ScoreBlkKbpUngappedCalc`, `Blast_KarlinBlkUngappedCalc` |
| `BlastSeg` | SEG low-complexity filter for protein (kappa subject filter: window 10, locut 1.8, hicut 2.1; masked residues become X) | `blast_seg.c` |
| `BlastCompositionAdjustment` / `BlastCompositionData` | Composition-based score-matrix adjustment (`-comp_based_stats` 1, 2, 3), BLOSUM62 only, NCBIstdaa alphabet | `composition_adjustment.c`, `compo_mode_condition.c`, `optimize_target_freq.c`, `nlm_linear_algebra.c` |
| `BlastCompositionRedo` | tblastn traceback under composition-based statistics (200-residue windows, contained-HSP reaping) | `blast_kappa.c`, `redo_alignment.c` |
| `BlastProteinExtension` | tblastn HSP pipeline per frame: two-hit ungapped X-drop, preliminary gapped X-drop, containment, traceback, parameter derivation | `aa_ungapped.c`, `blast_gapalign.c`, `blast_traceback.c`, `blast_parameters.c` |

## 3. Behavioural contract

- `ProteinAligner.LocalAlignAffine` with empty input returns the all-zero alignment with coordinates -1; negative gap costs throw `ArgumentOutOfRangeException`.
- The E-value of an odd raw score under a 2/-3-family blastn system is that of the next lower even score (NCBI rule).
- Scoring systems outside the NCBI table throw `ArgumentException` (no lambda/K solving for nucleotides).

## 4. Validation

Oracles are the NCBI C sources transcribed independently and real BLAST+ outputs (blastn 2.12, tblastn
raw-score/E-value probes) recorded in `docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md`. Tests:
`BlastStatistics_Tests`, `GenomeAssemblyAnalyzer_ProteinCompleteness_Tests`, `GenomeAssemblyAnalyzer_ProteinComposition_Tests`,
`GenomeAssemblyAnalyzer_ProteinSumStatistics_Tests`, `GenomeAssemblyAnalyzer_ProteinXDrop_Tests` (+ `_Seeding_`, `_Cutoff_`),
`MiniprotNasw_Blosum62Delegation_R10WP1_Tests`; fuzzers `AssemblyProteinCompletenessFuzzTests`, `AssemblyProteinCompositionFuzzTests`.

## 5. Known gaps

Several helpers (`UnevenGapSumE`, `SmallGapSumE`, `LargeGapSumE`, `LnFactorial`, `CalcLambda`, `MatrixEntropy`,
`ReapContained`, `RedoOneMatch`, ...) are currently exercised only through the tblastn pipeline tests; direct
oracles are tracked as audit item A22-10.
