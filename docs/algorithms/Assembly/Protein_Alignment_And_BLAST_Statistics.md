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
| `BlastSeg` | SEG low-complexity filter for protein (kappa subject filter: window 10, locut 1.8, hicut 2.1; masked residues become X). Default: all left-trim segments are kept; `SegCompatibility.BlastPlus` (`MaskSequence`, `BlastCompositionRedo.Settings.SegCompatibility`) drops those that the BLAST+ binary loses | `blast_seg.c` |
| `BlastCompositionAdjustment` / `BlastCompositionData` | Composition-based score-matrix adjustment (`-comp_based_stats` 1, 2, 3), BLOSUM62 only, NCBIstdaa alphabet | `composition_adjustment.c`, `compo_mode_condition.c`, `optimize_target_freq.c`, `nlm_linear_algebra.c` |
| `BlastCompositionRedo` | tblastn traceback under composition-based statistics (200-residue windows, contained-HSP reaping) | `blast_kappa.c`, `redo_alignment.c` |
| `BlastTranslatedSearch` | The one tblastn pipeline: six-frame translation (real and 2-bit packed), neighbourhood / compressed word lookup, per-subject preliminary search, sum-statistics reap, composition redo or traceback, E-values; used by its `-subject -dbsize` search and, with `-db` statistics, by the protein marker search | `blast_engine.c`, `blast_traceback.c`, `blast_kappa.c` |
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

## 5. Direct oracles and known gaps

The public helpers are checked directly against independent restatements of the NCBI C text (corpora under `TestData/Assembly`, scripts in
`tools/review/oracles/B10/`):

| Helper | Oracle | Result |
|---|---|---|
| `UnevenGapSumE`, `SmallGapSumE`, `LargeGapSumE`, `SumP`, `KarlinPtoE`, `LnFactorial`, composition helpers | `blast_helpers_oracle.py` (`blast_stat.c`, `ncbi_math.c`, `composition_adjustment.c`) | 1e-8 / 1e-6 relative, matrices cell for cell |
| `BlastSumStatistics.LinkUnevenGap` | `link_uneven_oracle.py` (`link_hsps.c` `s_BlastUnevenGapLinkHSPs` and its helpers) | 150 HSP lists (1939 HSPs; 862 in linked sets of 2-6), E-values (1e-6) and set sizes equal |
| `BlastCompositionRedo.RedoOneMatch` | `redo_one_match_oracle.py` (`redo_alignment.c`, `blast_kappa.c`, `ALIGN_EX`; matrix from `cbs_matrix_oracle.py`, SEG from `segmasker`) | 120 subjects, windows, containment, distinct ends, near-identical test, SEG, adjusted-matrix x-drop traceback: coordinates, scaled score, rule and edit script equal |
| the three `*GapSumE` against the real program | `tblastn_gapsume_real_oracle.py` (installed BLAST+ 2.12.0 `tblastn -outfmt 5`) | linked-set E-values reproduced to 2e-5 (XML precision) |

Which sum-statistics function the real program applies (NCBI source: `blast_parameters.c`, `link_hsps.c`): a gapped `-sum_stats true` search links with
`UnevenGapSumE` (gap decay rate 0.1, windows 50 x 50); an `-ungapped` search (max intron length 0) links with the smaller of
`SmallGapSumE / gap_prob` and `LargeGapSumE / (1 - gap_prob)` (gap_prob = gap decay rate = 0.5, window 50, subject length `len/3 - ladj/3`, query
length `qlen - ladj`). Both small and large linking occur in the real table. For the uneven path `BLAST_LinkHsps` receives the translated frame length
of the last traceback HSP (`stat_length`), divided by 3 once more; the test accepts the three possible frame lengths because they give the same integer
for almost every contig length.

`RedoOneMatch` constant: the text of `s_TestNearIdentical` opened here (master) has `kMinFractionNearIdentical = 0.95`, the installed 2.12.0 behaves as 0.96
(see the comment in `BlastCompositionRedo.cs`); the direct corpus keeps only subjects where both values give the same alignments (3 of 123 generated
subjects differ and were dropped).

Remaining gap: the individual-HSP Spouge E-values of single HSPs are checked against tblastn in `BlastStatistics_Tests`, not in the table above
(linked sets only).

## Word sizes 5 to 7 and BLAST+ releases

`BlastTranslatedSearch.Options` and `BlastProteinSearch.Options` take `WordSize` 3, 5, 6 or 7 and `WordRules`
(`BlastLongWordRules`, lookup in `BlastCompressedWords`). `Current` (default, BLAST+ 2.16.0 and later): word sizes 5 and 6
use the 15-letter compressed alphabet, 7 the 10-letter one, default `-threshold` 19.3 / 21 / 20.25. `BlastPlus212`: word
size 5 indexes the ordinary BLOSUM62 words, and an unset threshold is the program default (blastp 11, tblastn 13). The
`tblastn-fast` / `blastp-fast` tasks are word size 6, T = 21 in 2.12.0 and word size 5, T = 20 in 2.16.0: set `WordSize`
and the threshold to get either. Oracle `tools/review/oracles/B10/blast_long_words_oracle.py`.

## Statistics of a `-subject` search (F4303)

`BlastTranslatedSearch.Search` treats the subjects as one database, as `tblastn -subject` does (database-scan mode of
`seqsrc_multiseq.cpp`; `BLAST_GapAlignSetUp`):

- the word (ungapped) cut-off and the linking cut-off are computed once per query, for max(shortest non-empty subject, 10)
  nucleotides / 3; a short subject therefore lowers the cut-offs for all subjects;
- the length adjustment of the linked E-values counts every subject as a database sequence; the database length is
  `-dbsize` / 3;
- the E-value of an HSP uses the length of its own translated frame.

The protein marker search has `-db` statistics (cut-off length 3). Oracle
`tools/review/oracles/B10/tblastn_subject_set_oracle.py` (BLAST+ 2.12.0).

## Residue alphabet of the BLAST+ searches (F4300-F4302)

`BlastProteinSearch`, `BlastTranslatedSearch`, `BlastProteinExtension`, the composition redo and the protein marker search
share one code and score table: the 28 NCBIstdaa letters of `BlastProteinExtension.Codes` and the toolkit BLOSUM62
(`sm_blosum62`, `BlastScoreBlkProteinMatrixLoad`). `ProteinAligner` (the public BLOSUM62 aligner over the 24 labels, J / U /
O read as X) is not a BLAST+ search and is unchanged.

| Letter | Score | Query composition (ungapped Karlin block) | "Positives" |
|---|---|---|---|
| J | own row (J-I, J-L 3; J-M 2; J-V 2) | counted | only when identical |
| U | as C | counted (C row) | as C (U-C positive, not identical) |
| O | as X (-1); BLAST+ replaces a query O by X and warns | not counted | only when identical |
| B, Z, `*` | own rows | counted | score > 0 or identical |
| X | -1 | not counted | only when identical |
| other symbols | read as X | not counted | as X |

Identities compare the letters. Composition-based statistics count U as C and skip J and O
(`Blast_ReadAaComposition`). Oracle `tools/review/oracles/B10/blast_special_residues_oracle.py` (BLAST+ 2.12.0).
