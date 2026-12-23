# B23 handoff (paused by the owner, 2026-12-23)

Companion of `B23.md` (findings, worklists, test results). Everything a new session needs that is not in that report. "scratchpad" below means the scratch directory of the paused session; it is gone when its container is replaced, so the sources are listed for a new download.

## Where things are
- **Shared branch `claude/stoic-maxwell-0olr2z`:** everything up to WP19 (F1–F96), solution build 0 errors, targeted tier green (numbers in `B23.md`, "Test results"). Full fast tier was last run at the end of round 1; it is due once after the last package of round 2.
- **`claude/stoic-maxwell-0olr2z-wip-B23`:** the same state plus ONE commit with the unfinished WP20 (below). Not on the shared branch, because the test project was never built with it and it has no tests.

## Resume here
1. WP20 (A2-6), rest of the work: next section. 2. WP25, WP21, WP22, WP23, WP24, one fresh subagent each, one after the other. 3. Per package: merge the shared branch, `dotnet build Seqeron.sln`, targeted tier, push without force. 4. Full fast tier once.
5. Audit round 3 with a fresh read-only auditor (questions below), repeat until nothing is DOABLE. 6. One duplication sweep (A2-44 and everything the packages reported). 7. Final audit. 8. Heavy tier exactly once, with the new tests below.
9. Close the report (`## Leftovers`, Heavy-tier, Duplication removed, Simplifications, provenance), "5-5 debt" row and "Finished batches" entry in `QUEUE.md`.

## WP20: state at the pause
Take the commit with `git cherry-pick -n origin/claude/stoic-maxwell-0olr2z-wip-B23` (the tip is the WP20 commit).

Finished and compared: `OncologyAnalyzer.StarFusionPredict.cs` (`ReadStarChimericJunctions`, `PredictStarFusionCandidates`, `GetFusionGeneSpans`) against the unmodified Perl scripts from the junction file to the final table: 40 generated cases, 4 631 lines, 56 421 values, 0 differences.
FusionAnnotator and BLAST were not run (annotation, similar pairs and similar regions are random input); for the old 14/15-column format the generator pads the lines to 21 columns for the map script only; rows that tie in the original's random hash order are sorted by gene.

Written, not checked:
- **F98:** the original `score_fusion` halves every splice type except `ONLY_REF_SPLICE`; the library could not express `NO_JUNCTION_READS_IDENTIFIED` and scored spanning-only candidates twice as high (J = 0, S = 7: Perl 3.5, old formula 7). Fix: optional last parameter `FusionCandidate.NoJunctionReadsIdentified`. None of the 52 final fusions of the 40 cases is of this type.
- 20-column lines, skipped lines, format errors, argument checks, contig ends. No existing test was run after the edits in `OncologyAnalyzer.Fusions.cs` and `OncologyAnalyzer.FusionTranscripts.cs`; the test project was not built with `StarFusionPredictOracle.cs` (it compiled in a scratch project with the repository's analyzers).

Missing, in this order:
1. Large comparison (8 x 250 cases from number 1000). Check that spanning-only fusions reach the final table; otherwise give the generator more of them with S >= 5.
2. Stored oracle: 40 cases gave 397 kB (limit 600 kB). Generate twice, compare the bytes, store as `TestData/Oncology/starfusion_predict_oracle.txt.gz`, add the `EmbeddedResource` line in the test csproj next to `starfusion_table_oracle.tsv.gz`.
3. `Unit/Oncology/OncologyAnalyzer_StarFusionPredict_Tests.cs`: every item of `StarFusionPredictOracle.Compare()`, tests for the unchecked points, F98 first against the old formula (must fail).
4. Build, targeted tests.
5. Documents: `Fusion_Gene_Detection.md` sections 2.5, 5.1 to 5.4 (remove "Grouping of reads into candidates" from "Not implemented"), README in `TestData/Oncology`, TestSpec and Evidence of ONCO-FUSION-001. Deviations to document: `chr1` and `1` are one contig; 14, 15 and 20 columns are accepted (the original drops them silently);
   a breakpoint within 14 bases of a contig start gives an empty dinucleotide (the original aborts); for duplicate symbols the last gene of the annotation counts; gene models follow `BuildFusionGeneAnnotation`.
6. One mutant round (about 30), then F97 and F98 into `B23.md` and A2-6 closed.

Sources: STAR-Fusion b200123, FusionFilter acc3b31, ctat-genome-lib-builder c1efb86; `AnnotFilterRule.pm` as described in the README of `TestData/Oncology`; `apt install libset-intervaltree-perl libjson-xs-perl libcarp-assert-perl samtools`.
Generator: `python3 gen_starfusion_predict.py <STAR-Fusion> <FusionFilter> <ctat-genome-lib-builder> <AnnotFilterRule.pm> <out.gz> <first case> <count>` (40 cases in 11 s). The driver of the comparison without the test project is in the WIP commit under `tools/review/oracles/B23/wp20/`.

## Work packages still to do
### WP25: loose ends of the fusion side (A2-46, A2-47)
- A2-46: `GetRetainedProteinDomains` takes the sense of a partner from the breakpoint side; Arriba (`annotate_protein_domains.cpp`) from the predicted strand. Make the public function able to do what the original does (additive parameter or overload; choose the default by the source) and let the output table and the function share it.
- A2-47: stored cases or hand-made cases with values of the original for: only one 5' isoform is tried when there is no 3' isoform; the `Exonic` check before the site. If no valid input can show the difference, prove it and simplify the code.
- Rerun the generators `eml4_alk` and `pfam` after the change of harness13.cpp (`N` becomes `?`) and compare.
About 40 minutes.

### WP21: SelectRank as SigProfilerExtractor returns it (A2-21, A2-25 to A2-28, A2-33, A2-41)
Reference: SigProfilerExtractor 1.6.1 in scratchpad/sig2/src (sigpro.py:872-1145, subroutines.py), SigProfilerAssignment for the refit.
- A2-21: return, additively, for every rank the consensus signatures and the per-sample exposures of the original matrix (reference order: signatures by total mutations, descending), and make the solution of the selected rank easy to reach. Nothing is to be recomputed.
- A2-25: optional explicit cutoff; same validation as `check_matrix_normalization` (subroutines.py:205-226). A2-26: clamp to the number of samples. A2-27: round cluster silhouettes to 3 decimals (NumPy rounding) before mean and minimum.
- A2-28: samples without mutations as in the reference; the result must still tell the caller which column belongs to which sample. A2-33: capacity and tolerance checks. A2-41: expose the reference's relative reconstruction error under a clear name, and state in the documentation what the existing property means.
Oracle: the real functions (`decipher_signatures` with a fixed set of factorisations, then the lines of sigpro.py up to `stabVsRError`), incl. zero samples, fewer samples than ranks, manual cutoffs. Files: Signatures.cs, tests, NMF document, ONCO-SIG-002 TestSpec/Evidence.

### WP22: from variants to a classified sample (A2-22 to A2-24, A2-29 to A2-32, A2-34, A2-42)
- A2-22: build the 96-channel catalog from (contig, position, ref, alt) and a reference sequence callback, by the rules of SigProfilerMatrixGenerator (skip or count: N bases, reference mismatch, contig ends, adjacent substitutions that it treats as doublets, multi-allelic, lower case); report what was skipped and why.
  Check first which variant and genome types the repository already has and reuse them. Oracle: the real generator code on random variants.
- A2-23: overloads so that the documented chain compiles without conversion. A2-24: label-keyed vector conversion both ways and label-keyed entry points where they help; a small reader for the tab-separated COSMIC / `.SBS96` layout from lines given by the caller, unless one exists.
- A2-29, A2-30, A2-31, A2-32: validation and immutable tables as listed (one shared finiteness check). For A2-32 look at what deconstructSigs does with missing columns and follow it.
- A2-34: aliases for older COSMIC labels, with the source of each mapping (v2 numbering vs SBS numbering is not one to one: only map what a source states). A2-42: bootstrap overload for real-valued catalogs, total truncated as MSA and SigProfiler do.
Files: Signatures.cs, new OncologyAnalyzer.SignatureCatalogs.cs, tests, documents of ONCO-SIG-001 and -004.

### WP23: remaining resampling schemes and sigminer fit options (A2-35, A2-36, A2-40 a and b)
- A2-35: MSA `run_NNLS.py:20-71` (scratchpad/sig003): `poisson` (cell x Poisson(1); choose a name that cannot be confused with the existing Poisson(d_k)), `bootstrap_residuals`, `classic`, `multinomial_weight`; for the NumPy streams also the legacy bounded-integer draw, `choice` and `shuffle` with exact stream position.
- A2-36: sigminer (scratchpad/wp14/dl/sig): `rel_threshold`, `auto_reduce` (sig_fit.R:487-520), `likelihood` and `lrt` (sig_fit_refit.R:140-290). Not `SA`.
- A2-40 a, b: tests for `MersenneTwister19937.FromState` (state exported from R and NumPy) and the argument checks of `NumPyDistributions`.
Oracles: the real Python and R code (see wp14 for how it was run). Files: SignatureBootstrapStatistics.cs, NumPyRandom.cs, tests, bootstrap document, ONCO-SIG-003 TestSpec/Evidence.

### WP24: signature documents and the chained test (A2-39, A2-40 c and d)
After WP21 to WP23. One test that runs variants -> catalog -> normalisation -> extraction and rank -> matching -> refit -> bootstrap -> classification with expected values from the reference tools run in the same order; replace the unsourced monotonicity assertion of the SelectRank tests by what the reference guarantees;
correct the listed statements in Mutational_Process_Classification.md and the ONCO-SIG-002 report; decide on the optional presence rule from bootstrap intervals (source needed). Then read all five signature documents once against the code and correct what is wrong.

Rows of the worklist they close are in `B23.md`, "Audit worklist (round 2)". A2-44 belongs to the duplication sweep.

Reference sources to download again: Arriba v2.5.1 (02bfd7d), deconstructSigs (master), sigminer (master), SigProfilerExtractor 1.6.1 with SigProfilerAssignment and SigProfilerMatrixGenerator (pip), MSA (`run_NNLS.py`). What was used and how it was run: README in `TestData/Oncology`, Evidence files of the units.

## Rules for the subagents (learned in this batch)
- One package at a time, planned for 45 to 75 minutes, order: comparison with the executed original, stored cases, tests, documents, at most one mutant round. The subagent does not commit and does not edit `B23.md`. Findings are numbered on from F99.
- Existing public signatures and defaults stay unless the default is the defect. If a worklist item turns out to be wrong, say so with evidence instead of changing code. Oracles come from executing the original; one that could not be executed is named as such.
- `dotnet test` always ends with `-- NUnit.AssemblySelectLimit=1000000` (F56).
- In the test project `Throws.ArgumentException` binds to Verify; use `Assert.Throws<T>(() => ...)`. Analyzer rules that broke builds: S1121, S3398, S3878, S3236, S127, S3427.
- The solution build takes about 17 minutes with a second build running, the test project about 6, the full fast tier 1.65 hours. Run them detached and look every minute.
- A separate `git worktree` for merging, building and testing keeps the lead's checks apart from the subagent's edits. Tests that look for files of the repository need the real tree, not a copied `bin`.

## Questions for the auditor (round 3)
Look for, and give file:line and a concrete repro or quotation for each item:
1. behaviour that differs from the cited reference (spot-check the ports against the reference source: STAR-Fusion clone scratchpad/sf, Arriba scratchpad/arrsrc/repo/source, deconstructSigs scratchpad/dsrc, SigProfilerExtractor via pip site-packages); prefer inputs the
   existing oracles did not cover (read the generators in TestData/Oncology to see what they never generate);
2. every remaining "not implemented", "simplified", "limitation", "deviation", "caller-supplied", "BLOCKED" statement in code comments and docs: is it still true, justified, and really impossible to do?
3. public API: validation, null handling, documented exceptions, overflow, extreme or empty input, thread safety of cached state, order dependence, determinism;
4. duplicated algorithms inside the owned files or against the rest of src/ (canonical helper exists?);
5. tests: public methods or branches without a test, assertions that only restate the code, oracle files without provenance; use mutation-style reasoning;
6. docs that contradict the code (defaults, stage order, names), broken links.
Return a table: id A2-n | item | file:line | evidence | DOABLE or BLOCKED (with what was tried) | hours | severity. DOABLE includes anything that can be done with reachable sources; do not pad the list with taste or style items; say explicitly which areas you checked and found clean,
and what you did not check. You may run small programs and existing tests (dotnet test on the already built test project with --no-build and a narrow filter, ending in `-- NUnit.AssemblySelectLimit=1000000`), no command longer than about a minute.
7. README's auditor rules: grep owned code + report for TODO, FIXME, deferred, follow-up, optional, not implemented, simplif, approximat, out of scope, LIMITED, left for, future, could, should, not yet; grep every other `B*.md` and QUEUE.md for requests addressed to B23;
   check that every F-entry has a matching fix and test. Be adversarial: when in doubt → DOABLE.

## Heavy tier
Add property-based (Properties/OncologyArribaProperties.cs, OncologySignatureProperties.cs), fuzz (Fuzzing/OncologyArribaFuzzTests.cs, OncologyFusionTranscriptFuzzTests.cs, OncologySignatureGreedyFuzzTests.cs) and metamorphic
(Metamorphic/OncologyArribaMetamorphicTests.cs) tests for the behaviour B23 added. Candidate invariants (check each against the reference source before asserting it):
- filters: monotone (never revive a discarded event unless the stage is a recover stage; recover stages never discard), idempotent where the reference is, returned count = remaining events, independent of event order where the reference
  does not depend on it, contig renaming and coordinate translation invariance; parsers never throw anything but the documented exceptions on arbitrary text; null -> ArgumentNullException.
- ParseArribaGenomicBreakpoints / ParseArribaBlacklistItem: chr-prefix invariance; swapping the two sides of a genomic breakpoint gives the same support.
- FilterArribaMismappers: threshold monotone in the identity cut-off; IsArribaHomolog symmetric only if the source says so.
- ResolveFusionTranscripts: mirror symmetry (reverse-complement the genome and flip strands -> same transcripts, sites, frames); GFF3 and GTF forms of a model agree; translation invariance.
- GetRetainedProteinDomains: percentages in [0,100], union rule, 5' and 3' complementary at the same breakpoint.
- FitSignaturesGreedy: weights >= 0, sum + unknown = 1, catalog-scale invariance of the counts overload; NormalizeToTrinucleotideFrequencies: exome-to-genome then genome-to-exome is the identity up to scale.
- ExtractSignatures / SelectRank: determinism, objective non-increasing, columns sum to 1, sample permutation permutes exposures.
- MatchToReferenceSignatures oneToOne: distinct references, total cosine >= the greedy distinct assignment.
- NumPy streams: chunking invariance, same seed same stream.
