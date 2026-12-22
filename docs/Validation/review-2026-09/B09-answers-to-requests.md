# B09: answers to the requests addressed to B09 (WP112h2)

Written by B09 on MAIN (`claude/busy-sagan-8ztcyb`) after merging `origin/master` (tip `45394c2f`, 315 commits) into MAIN (merge commit `@MERGE@`). Every request found on master that names B09
(`B10-to-B09-requests.md`, `B11-to-others-requests.md`, the "to B09" sections of B01-B07, B11, B13 and the `B10-R19*` hand-off files) is answered below; details in `B09.md`, sections "WP112h2" and the F-entries named here.
Nothing is deferred; nothing is open for B09.

| Request (from) | Answer | Commit | Test |
|---|---|---|---|
| B10 item 1: ASCII-only fold in Alignment | Done (WP97, F388); no `ToUpperInvariant` on sequence characters remains in `Seqeron.Genomics.Alignment` | `c6c839204` | `Alignment_NonAsciiFold_WP97_Tests`, `SequenceAligner_NonAsciiFold_WP97_Tests` |
| B10 item 2: `OverlapAlignment` vs ends-free semi-global | Decision with evidence: not folded (different models) | `6e1e275b8` | `OverlapAlignment_VersusSemiGlobal_WP97_Tests` |
| B10 item 3: `BuildConsensus` / `ComputeConsensus` | One Biopython consensus column rule; decision evidence | `b52d296ce` | `ConsensusRules_BuildVersusComputeVersusSummaryInfo_WP97_Tests` |
| B10 item 4: quality / barrier variant of `SemiGlobalAlignAffine` | Decision with evidence: not added; re-read in WP112h against master code (`--ignore-quals`); in WP112h2 the two pin tests select `ReadPlacementOptions.ExhaustiveSearch = true` because master (R21b) made the Bowtie 2 heuristic the default of `AlignRead` | `743c1077d`, WP112h2 commit | `BowtieDp_VersusSemiGlobalAffine_WP97_Tests`, `BowtieDp_IgnoreQuals_VersusSemiGlobalAffine_WP112h_Tests` |
| B10 item 5: BLOSUM62 copies, protein Smith-Waterman | Copies derived from the canonical matrix where cell-equal; inventory test; differential evidence | `c38a5387f`, `447e271c5` | `Blosum62_CopiesInventory_WP97_Tests`, `ProteinAligner_VersusSequenceAlignerLocal_WP97_Tests` |
| B10 item 6: stale docRef anchors | Done with `scripts/docs/sync_assembly_docref.py`; after this merge 38 more anchors rewritten, `--check` 0 drifted | `f6bdff613`, WP112h2 commit | `sync_assembly_docref.py --check` |
| B10 item 7: `ApproximateMatcher` / `SequenceAligner` folds | Done by WP97 (0 `ToUpperInvariant` remain in both files) | `c6c839204` | `Alignment_NonAsciiFold_WP97_Tests`, `SequenceAligner_NonAsciiFold_WP97_Tests` |
| B10 item 8: `ChromosomeAnalyzer` folds | Done now: the 10 `ToUpperInvariant` sites use `SequenceCase.ToUpperAscii` | WP112h2 commit | `ChromosomeAnalyzer_NonAsciiFold_WP112h2_Tests` (8 sites x lower-case equality and inert non-ASCII letters, telomere repeat refused; the old fold was not observable at these sites, the tests pin the contract) |
| B11 request 2: `GenomicAnalyzer.FindOpenReadingFrames` onto the canonical ORF engine / `GeneticCode` | Already done before the request was written, re-verified after the merge: `GenomicAnalyzer.cs` has no `FindOrfsInFrame`, `StopCodons` or private `IsStopCodon`; scanning is `OrfScanner`, stops are `GeneticCode.IsStopCodon` (F21-F26, B09.md) | `a6662c0a0` | `GenomicAnalyzer_FindOpenReadingFrames_OrfFinderCli_Tests` (23), `..._Oracle_Tests`, `Translator.FindOrfs` getorf oracle |
| B02: `GenomicAnalyzer` `StopCodons = {TAA, TAG, TGA}` and private `IsStopCodon` | Same commit; the line numbers of the request (:428, :521) are from before it. The literal `TAA, TAG, TGA` in `EmbossCodonUsage.cs` is the column order of the species-summary format, not a stop set: kept. `GenomeAnnotator.CpatDefaultStopCodons` is a CPAT parameter default (B11 file): left | `a6662c0a0` | as above |
| B04: `GenomicAnalyzer.FindPalindromes` -> `RepeatFinder.FindPalindromes` | Done (F27) | `8056783e1` | `GenomicAnalyzer_FindPalindromes_Tests` |
| B04: `GenomicAnalyzer.FindTandemRepeats` -> `RepeatFinder.FindMicrosatellites`; `Tandem_Repeat_Detection.md` pointer | Done (F35, F37) | `e0218cef0` | `GenomicAnalyzer_TandemRepeat_Tests` |
| B05: `FindMotif` -> `MotifFinder.FindExactMotif`; `FindCommonRegions` linear (matching statistics); `AnchorBasedAligner` chaining and comments | Done (F18-F20, F16, F5) | `9e16022c7`, `879326754`, `114ab66e7` | `GenomicAnalyzer_FindCommonRegion_Tests`, `AnchorBasedAligner_Tests` |
| B06: `CalculateSimilarity` -> `KmerAnalyzer.JaccardSimilarity`, `GetKmers` removed | Done (F32) | `5bd3db563` | `GenomicAnalyzer_CalculateSimilarity_Tests` |
| B13 -> B10 question; B10 hand-offs R19c/e/f, R20a/c, R22c, R23a, R3-WP11 | Read: no request to B09 | - | - |

New registrations made by this merge (not requests): B09.md "WP152" scope list (duplicates `show_tiling` x2 servers, B10 `LibstdcxxSort` copy, `OracleData` / `TestDataResource`, B10 R16-R23 ports against B09 ports, `NucmerOptions` names). QUEUE.md rows R16-R18 that arrived from master collide with older ids; the master rows were renumbered R22-R24 and the references in B04 / B05 / B06 follow.
