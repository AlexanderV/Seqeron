# B10 R3-WP11 hand-off: composition-based statistics (`tblastn -comp_based_stats 2`) - not started

**Status (R16-WP1): superseded.** Composition-based statistics (`-comp_based_stats 1/2/3`) were ported in R3-WP12 (B10.md F470-F477, default `Mode2`) and verified against real tblastn. The "not started" text below is the R3-WP11 state and is kept as history.

Status after R3-WP11: the X-drop pipeline (`BlastProteinExtension`, `GenomeAssemblyAnalyzer.ProteinMarkers`) reproduces the
`-comp_based_stats 0` HSP lists of tblastn 2.12.0 (150/150, 130/130, 109/110 identical full lists, sum statistics on and off;
110/110 on the biased corpus at -evalue 1 and 0.001) and is the default `extension`. Composition-based statistics (CBS) were
NOT ported in this WP (time budget 120 min: the numerical port needs more than the 55 min that were left after the two open
mechanisms, the default flip, tests and docs); no `CompositionBasedStatistics` option exists (no half-implemented option).

## What the reference tool does (corpus `tblastn_cbs_oracle.jsonl.gz`, keys cbs0..cbs3, 110 composition-biased cases)
- cbs1 / cbs2 / cbs3 lists differ from cbs0 in coordinates in 97 / 101 / 101 of 110 cases and in coordinates or scores in 110 / 110
  (944 HSPs at mode 0, 258 / 263 / 263 at modes 1 / 2 / 3): every mode re-scores and re-aligns, most weak HSPs vanish.
- cbs2 (tblastn default) and cbs3 are identical in all 110 cases of this corpus (coordinates and scores: mode 3 forces the matrix adjustment that mode 2 chooses
  conditionally, so here every case takes the adjusted-matrix path), cbs1 equals cbs2 in coordinates in 28 / 110. tblastn's default for a
  plain user is cbs2 - hence the default `Mode2` only after >= 95 % of the corpus cases agree.
- With mode 2/3 the preliminary stage uses `prelim_evalue = 5 x evalue` (`BlastHitSavingParametersUpdate`: `cbs_stretch`) and
  the cut-off score `BLAST_SpougeEtoS(5 x evalue, m, 3, db)` (the constant subject length 3 of F460 applies to it too; verify
  with the `-evalue` bisection of `tools/review/oracles/B10`-style experiments).

## Port plan (C sources are text in the session scratch `ncbi/`, raw.githubusercontent.com ncbi-cxx-toolkit-public master `src/algo/blast/core/`)
1. `blast_kappa.c`: `Blast_RedoAlignmentCore` -> `s_RedoOneAlignment` / `Kappa_RedoAlignmentCore` (subject-window composition,
   `s_MatchingSequenceInitialize`, per-HSP re-alignment with the adjusted matrix and the re-scaled X-drop, `s_HitlistEvaluateAndPurge`,
   `s_ClassifyAlignments` / compo_heap) - the stage-driver, about 2500 lines.
2. `composition_adjustment.c`: `Blast_AdjustScores`, `Blast_ChooseMatrixAdjustRule` (`compo_mode_condition`), `Blast_CompositionBasedStats`
   (mode 1: lambda rescale with the 20x20 matrix, `Blast_ApplyPseudocounts` 0, `Blast_ReadAaComposition`), `Blast_CompositionMatrixAdj`.
3. `optimize_target_freq.c` (`Blast_OptimizeTargetFrequencies`, Newton on the Lagrange system) + `nlm_linear_algebra.c` (LU/Cholesky solver):
   verify each against numpy/scipy (`scipy.optimize`, `numpy.linalg.solve`) on random compositions (stage-by-stage numbers into the Evidence).
4. `matrix_frequency_data.c` / `composition_constants.h`: BLOSUM62 joint frequencies (`BLOSUM62_JOINT_PROBS`) and background (`Robinson`)
   tables - parse from the text, assert row sums.
5. `unified_pvalues.c`: `Blast_UnifiedPValue` (check in `blast_kappa.c` which modes call it for the adjusted E-values).
6. End to end: `tblastn_cbs_oracle.jsonl.gz` cbs1, cbs2, cbs3 (full list identity, scores, E-values); option
   `CompositionBasedStatistics { None, Mode1, Mode2, Mode3 }` on `FindProteinMarkerHits` / `AssessProteinCompleteness` + MCP
   `compositionBasedStatistics`; default `Mode2` only if >= 95 % identical lists against the default tblastn runs (cbs2).
Helper scripts of the WP (not committed): a corpus comparison harness that prints our list next to the oracle list per case and
the `-evalue` bisection (`tblastn` run per `-evalue`, appearance threshold) that exposed F460.
