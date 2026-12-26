# B23, audit round 5 (read-only, HEAD f38b0584)

**Result: 6 rows, all DOABLE, about 7 to 9 hours in total.** I found no wrong number in the ported algorithms. The one wrong output is a name prefix (A5-1). Nothing in the repository was changed, and `git status` was empty at the end.

Paths used below:
- SRC = `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology`
- DOC = `docs/algorithms/Oncology`
- UT = `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology`
- SPA = `the session scratchpad/sig2/src/SigProfilerAssignment`
- Scratch = `the session scratchpad/audit5`

## Items

| id | item | file:line | evidence | DOABLE / BLOCKED | hours | severity |
|---|---|---|---|---|---|---|
| A5-1 | **DBS, ID and CN signatures get `SBS96…` names, and the documents say their rules are missing although they work.** `GetLabelledSignatures()` always names signatures `SBS96A`, `SBS96B`, whatever the channels. | SRC/OncologyAnalyzer.SignatureCatalogs.cs:908-911 (`LabelSignatures`); DOC/Mutational_Signature_Fitting.md:259; B23.md:225 | **Names:** I ran the labelled chain with the COSMIC v3.6 DBS (78), ID (83) and CN (48) files. It works end to end, but all three print `SBS96A = 84.94% DBS1 + …`. The reference uses `DBS78`, `ID83`, `CNV48`, `SV32` (`decomposition.py:802-811`).<br>**Rules:** the unmodified `spa_analyze()` on 312 new cases (78/83/48 channels) gives 0 differences in 889 decompositions and in 2 325 sample assignments per stage (de novo, decomposed, `cosmic_fit`). The 300-case run was repeated with our default options, with the same result. The reference only drops SBS1/SBS5 as background and the connected groups there; ours go by name, so they never match.<br>**Fix:** prefix by channel count, 2-3 stored cases, corrected text. | DOABLE | 1-1.5 | wrong result (label only) + document + test gap |
| A5-2 | **No path from a `RunArriba` event to `ResolveFusionTranscripts` / `FusionCdna` / `GetRetainedProteinDomains`, and the coordinates differ by one without warning.** `ArribaFusionEvent.Breakpoint1/2` are 0-based and have no XML comment. `FusionGenomicBreakpoint.Position` is "1-based … (Arriba `breakpoint1/2`)". | SRC/OncologyAnalyzer.ArribaFilters.cs:85-90; SRC/OncologyAnalyzer.FusionTranscripts.cs:39 | **Effect:** I passed the 0-based value in 1 241 synthetic cases. No exception was thrown; the cDNA was different in 911, the reading frame in 215 and the site in 207.<br>**Work left to the caller:** 5'/3' order, both strands, the +1 and the transcribed segments. The library adds the +1 internally (`ArribaOutput.cs:426`), and the only full conversion is test code (`At`, `AlignedBlocks` in UT/OncologyAnalyzer_ArribaOutput_Tests.cs:122-215). The only hint is a code comment in DOC/Fusion_Gene_Detection.md:672.<br>**Fix:** an overload for `ArribaFusionEvent`/`ArribaOutputRow`, as F179 did for `MatchKnownFusions`, plus XML comments. | DOABLE | 2 | missing feature (a caller can get a wrong result unnoticed) |
| A5-3 | **Probabilities per mutation type and sample are missing.** The reference writes them by default (`export_probabilities=True`), for both the de novo and the decomposed signatures. | DOC/Mutational_Signature_Fitting.md:259-260; B23.md:225 ("Not ported", no reason) | `probabilities()` (`decompose_subroutines.py:1694-1719`) is `W[c,k]·H[k,s] / (W·H)[c,s]`, NaN where the reconstruction is 0. `SignatureAssignment` already holds W and H. `probabilities_per_mutation` (1723-1783) only joins this to the variants by context. No such function exists in `src`. | DOABLE | 1.5-2 | missing feature |
| A5-4 | **`cosmic_fit` is called "not ported", but `AssignSignatures` with the references is `cosmic_fit`.** | DOC/Mutational_Signature_Fitting.md:259-260; B23.md:225; SRC/OncologyAnalyzer.SignatureDecomposition.cs:74-78 | **Equality:** SBS96, 700 new cases, about 1 790 samples against the unmodified `cosmic_fit`: 0 differences.<br>**Still missing:** (a) correct text and a stored case; (b) a labelled overload of `AssignSignatures`, the entry point most people need, and of `DecomposeSignatures`; (c) `ExcludedSignatures` is silently ignored by `AssignSignatures`: excluding `SBS27` still assigned 100 mutations to it. The XML comment mentions only `DecomposeSignatures`; the reference excludes in `cosmic_fit` as well.<br>**Optional in the same work:** the subgroup table (`decomposition.py:393-451`), for example the artefact signatures. | DOABLE | 1-1.5 | missing feature / document |
| A5-5 | **"DBS / ID / SBS-1536 catalogues: out of scope" has no reason.** | DOC/SBS96_Trinucleotide_Context_Catalog.md:221; `docs/Validation/reports/ONCO-SIG-001.md:135` | DBS, ID, CN and SV are registered as proposed units ONCO-SIGDBS-001, -SIGID-001, -SIGCN-001 and -SIGSV-001 (`ALGORITHMS_CHECKLIST_V2.md:306-309`), so naming them is enough. The 1 536 channels and `collapse_to_SBS96` (default True) belong to no unit. The five-base window is already read, and the collapse is a group-by on the label. | DOABLE | 0.1 text; 1.5-2 for SBS-1536 with collapse | document / missing feature (low) |
| A5-6 | **One TestSpec sentence contradicts the code, and one report lacks F179.** | `tests/TestSpecs/ONCO-FUSION-002.md:190`; end of `docs/Validation/reports/ONCO-FUSION-002.md` | The TestSpec says "an intergenic partner has no designation". Code, test (`BCR::?`) and algorithm document write `?`. The report ends at A2-4. | DOABLE | 0.1 | document |

**Your question on `RefitExposures` and `BootstrapExposureReplicates` without a labelled overload:** not worth a row. `ToChannelVector` converts in one call. If you add the overloads of A5-4, these two could go along.

## New duplication candidates (not in audits 3 and 4)
- Private `DotProduct` in `OncologyAnalyzer.AberrantExpression.Autoencoder.cs:269` and `Dot` in `MetagenomicsAnalyzer.LengthBias.cs:292`, against `StatisticsHelper.DotProduct`. Neither file is B23's, and I did not check that results stay equal to the last bit.
- `+1` and orientation of Arriba events: `At`/`AlignedBlocks` in the tests and `DomainsOf` in `ArribaOutput.cs`. This disappears with A5-2.

## Checked and found clean

**New generator runs against executed, unmodified originals**

| Part | Size | Result |
|---|---|---|
| SigProfilerAssignment 1.1.6, SBS96 | 700 cases, 5 468 decompositions, 5 373 sample assignments | 7 decompositions and 9 de novo assignments flagged; 0 in the decomposed refit and in `cosmic_fit` |
| NNDSVD, 4 variants | 400 matrices | 0 differences in the 191 full-rank floored ones |
| AGFusion cDNA | 17 390 isoform pairs (3 026 outside, 35 where AGFusion itself fails) | 0 differences beyond the documented exon-edge rule |

- **The flagged SigProfilerAssignment cases:** all the assignments and four of the decompositions come from exactly dependent columns that my generator builds on purpose. The other three decompositions have the same signatures and percentages; one error value differs by at most 6e-8.
- **The NNDSVD differences** fall only in the classes the document already names (zeros, near-equal singular values, rank deficiency).

**Read line by line against the C++ source, no difference**
- `ArribaFindFusions` (with `annotate_alignment`), `ArribaRecover`, `ArribaGenomicSupport`, `ArribaMismappers`, `ArribaFusionTranscript`, `ArribaOutput`, `ArribaProteinDomains`.

**Code after round 4**
- `SignatureDecomposition`, `NmfInitialization`, `SingularValueDecomposition`, the labelled overloads, `FusionCdna` and `MatchKnownFusions` for Arriba were read; only the points in the table came up.
- `SamRecordStream`: every consumer in Oncology, Annotation, IO and the MCP Parsers tools enumerates once.
- A gene without a name gives the documented `ArgumentException`.

**Fixes against their tests, by mutation reasoning**
- 22 sampled: F73-F77, F80-F82, F90, F94, F95, F98-F100, F104, F105, F107, F115-F117, F120, F124. For each, a test would fail if the fix were undone.

**SigProfilerExtractor options that no document names**
- Only `export_probabilities` (A5-3), `collapse_to_SBS96` and `context_type` (A5-5) matter. The rest are input, output or speed, or exist under another name.
- The default NMF stop rule is sufficient: against 60 000 iterations without tolerance the worst signature cosine was 0.999996 (5 KL cases, rank 2 to 6).

**API, documents and requests**
- Percent or fraction is stated at every signature result I looked at. The only 0-/1-based mismatch between functions used together is A5-2.
- ONCO-SIG-003 and ONCO-FUSION-002: Evidence and reports read in full, TestSpecs mostly. Only A5-6 came up.
- 88 relative links in the B23 documents: none broken. The README word search gave only A5-1 and A5-3 to A5-5.
- The requests to B23 that I found in other `B*.md` files and `QUEUE.md` are done. BAM input belongs to IO-BAM-001 (B27).

**For the consolidation, not a B23 row:** `ALGORITHMS_CHECKLIST_V2.md:4311-4313` still says NMF and COSMIC fitting are not implemented, and `:4431-4437` calls read extraction out of scope.

## Not checked
- SV signatures with 32 channels: no SV reference file is on disk, and the reference stopped on my invented labels. The source takes the same branch as DBS, ID and CN.
- NMF stop rule for the Frobenius objective and rank 7: my run hit its time limit.
- F-entries from F58 to F138 beyond the 22 sampled. No mutant was executed.
- Evidence and reports of the other five units in full.
- No repository tests were run, only my own programs against the built Debug assemblies.
- A4-7 and A3-15 were left out as instructed.

The generators and comparison programs are in the scratch folder, under `spa`, `nnd`, `agf`, `api`, `dbs` and `tol`. `spa/gen_other.py` with `spa/h2` can supply the stored cases for A5-1, and `spa/gen.py` those for A5-4.
