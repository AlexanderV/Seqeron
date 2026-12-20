# B10 → B09 task list (cross-batch requests addressed to the Alignment batch)

Source: `docs/Validation/review-2026-09/B10.md` "Cross-batch dedup requests" and DUP_MAP §23. B10 does not edit `Alignment/SequenceAligner.cs`
(B09-owned, batch not finished). Each item below is small and verified against the B10 code at branch `claude/stoic-maxwell-0olr2z`
(HEAD at the time of writing: see `git log`). Apply under the normal B09 rules (sourced, oracle-checked, tests, targeted tier) and answer with a
"Post-completion"/B09.md line so B10 can drop the matching Leftovers entry.

1. **ASCII folds (defect, 12 call sites, updated 2026-12-05).** `Alignment/SequenceAligner.cs` lines 86, 87, 115, 116, 298, 299, 564, 565, 718, 719, 821, 822 call `ToUpperInvariant` on sequence characters:
   `'ſ'` (U+017F) upper-cases to `S` and matches IUPAC/DNA `S`; the Kelvin sign U+212A lower-cases to `k`. Replace by `SequenceCase.ToUpperAscii`
   (and the additive `SequenceCase.ToLowerAscii`, both in `Core`). B10 did the same at all its sites (R2-WP2, F273) with one test per site
   (`SequenceAssembler_NonAsciiFold_R2WP2_Tests`, pattern to copy).
2. **Overlap aligner (duplicate DP, optional fold).** `SequenceAligner` has only the FITTING semi-global (`SemiGlobalAlign*`, ~731–830). B10 added
   `Alignment/OverlapAlignment.cs` (Gotoh affine, `SuffixPrefix` = ABySS, `AllEndsFree` = EMBOSS merger; EDNAFULL; IUPAC-aware; oracle-checked
   6000/6000 EMBOSS port, Biopython 5076/5079, ABySS 5959/6000). Decide: fold it into `SequenceAligner` (then B10 deletes its copy and calls yours)
   or keep it as the shared overlap aligner and make `SequenceAligner` call it. `OverlapAlignment.IupacMask` and the EDNAFULL score are public (additive).
3. **`SequenceAligner.BuildConsensus` (~1411) semantics.** Gaps vote, ACGT-only, tie prefers nucleotide, unsourced. B10's canonical
   `SequenceAssembler.ComputeConsensus(rows, threshold, ambiguous, requireMultiple, ignoreCase)` is the Biopython `dumb_consensus` rule
   (verified vs Biopython 1.85, oracle). Consider delegating (B05 `MotifFinder.GenerateDumbConsensus` already does).
4. **Quality/barrier variant of `SemiGlobalAlignAffine` (optional).** B10's gapped read placement (`SequenceAssembler.GappedPlacement.cs`, Bowtie 2 model: per-base
   quality mismatch penalty, `--gbar` gap barrier, local mode, second-best by cell exclusion) could share your DP if it gains those options. Not required.
5. **Protein aligner / BLOSUM62 (information).** The Alignment project has no protein-matrix aligner; B10 added `Alignment/ProteinAligner.cs` (BLOSUM62 SW-Gotoh, gap 11+k,
   verified vs Biopython and real tblastn 2.12.0 on 120 cases) and `BlastStatistics` BLOSUM62/Spouge. If B09 wants a protein alignment API, reuse it. Copies of the BLOSUM62
   matrix elsewhere (Analysis `MotifFinder.AlignmentConsensus.cs`, Oncology `MhcflurryAffinityPredictor.cs`, Metagenomics) are listed in DUP_MAP §23.
6. **Stale docRef anchors (docs, 15 tools).** `docs/mcp/tools/alignment/{find_with_edits, damerau_alignment, find_with_mismatches, global_align,
   find_edit_end_positions, frequent_kmers_with_mismatches, frequent_kmers_with_mismatches_and_revcomp, alignment_statistics, format_alignment,
   damerau_levenshtein_distance, semi_global_align, multiple_align, find_best_match, local_align, edit_alignment}.mcp.json`: the `#L` anchor no longer contains the method.
   Use `scripts/docs/sync_assembly_docref.py` (B10 script, reuses `sync_moltools_docref.py`) as the model: `--check` reports drift, `--fix` rewrites.

## R16-WP1 additions (2026-12-16, verified at HEAD; B10 does not edit these files)

7. **`Alignment/ApproximateMatcher.cs` ASCII folds (defect, 12 call sites).** Lines 62, 63, 151, 152, 225, 226, 251, 252, 298, 299, 1093, 1094 call
   `ToUpperInvariant` on sequence characters (same class as item 1: U+017F reads as `S`, U+212A Kelvin sign). Replace with `SequenceCase.ToUpperAscii`; one differential test per site.
8. **`Chromosome/ChromosomeAnalyzer.cs` folds (chromosome batch, 10 sites).** Lines 432, 442, 576, 767, 828, 889, 1085, 1166, 1320, 1378: `ToUpperInvariant` on sequences, same fix.

