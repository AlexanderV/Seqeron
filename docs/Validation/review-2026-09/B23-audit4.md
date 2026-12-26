# B23 completeness audit, round 4

**Result:** 13 items, all DOABLE, none BLOCKED. One is a silent wrong result, and it comes from the shared SAM reader. All generator comparisons of the B23 ports agree with the originals, apart from three cases already accepted in Fusion_Gene_Detection.md 5.4 row 11.

I changed nothing in the repository (`git status` is empty) and ran no repository tests. My probes are in `the session scratchpad/audit4`.

The hours are for an agent. Basis: the commit times of WP29 to WP31 (18 to 51 min per package of several items). They leave out the shared build and full tier.

Path prefixes:
- SRC = `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology`
- UT = `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology`
- DOC = `docs/algorithms/Oncology`
- SPEC = `tests/TestSpecs`
- REP = `docs/Validation/reports`
- S = `the session scratchpad`

## Items, by severity

| id | item | file:line | evidence | DOABLE / BLOCKED | hours | severity |
|---|---|---|---|---|---|---|
| A4-1 | Using a `ReadSam` result twice silently loses records. `RunArriba` followed by `GetArribaSupportingAlignments` or `QuantifyArribaVirusExpression` on the same tuple gives wrong counts without an error. | `src/Seqeron/Algorithms/Seqeron.Genomics.IO/SequenceIO.Sam.cs:198-227` | Repro `S/audit4/c2`: 1 supporting alignment on the second use, 64 with a fresh reader. The iterator runs over the shared `TextReader`, so a second enumeration yields only the captured first line. The repository's own test avoids this with `records.ToArray()` (helper `Sam` in `UT/OncologyAnalyzer_FusionScripts_Tests.cs`). | DOABLE: throw on the second enumeration, or materialise the records. Add a chain test and a sentence in Fusion_Gene_Detection.md. The file is outside Oncology, so check ownership or send a request. | 0.15 | wrong result |
| A4-2 | The last step of SigProfilerExtractor is missing: decomposing de novo signatures into several references, and refitting the samples with add/remove penalties. | DOC/Mutational_Signature_Extraction_NMF.md:121, 345-349 | `S/sig2/src/SigProfilerExtractor/sigpro.py:1238-1258` calls `spa_analyze(decompose_fit_option=True, denovo_refit_option=True, nnls_add_penalty…, nnls_remove_penalty…, initial_remove_penalty…)`. The code is in `SigProfilerAssignment/decompose_subroutines.py:299, 999` and `single_sample.py:231, 481, 849`. Of the refit code only `fit_signatures_pool` is ported (`SRC/OncologyAnalyzer.Signatures.cs:2829`). "Not implemented" names only the COSMIC profiles. | DOABLE: the caller supplies the references, so no COSMIC licence is needed. At minimum, list it as not implemented. | 0.8 (document only: 0.05) | missing feature |
| A4-3 | Two options of SigProfilerExtractor have no counterpart in `SelectRank` and are mentioned nowhere: `nmf_init` = `nndsvd`, `nndsvda`, `nndsvdar`, `nndsvd_min`, and `clustering_distance="correlation"`. | `SRC/OncologyAnalyzer.Signatures.cs:1866` | `sigpro.py:352, 364, 419`; `nndsvd.py`. No hit for "nndsvd" in the NMF document or `OncologyAnalyzer.Signature*.cs`. The defaults (`random`, `cosine`) are the ported ones, so default results are not affected. | DOABLE | 0.4 | missing feature |
| A4-4 | The catalog built from variants does not fit the next steps. `Sbs96CatalogBuild.Catalog` is `IReadOnlyDictionary<string,int>`. | `SRC/OncologyAnalyzer.SignatureCatalogs.cs:102, 530, 611`; `SRC/OncologyAnalyzer.Signatures.cs:967, 1866, 3004, 3806` | A compile probe fails: `FitSignatures` with labels wants `double`. `FitSignaturesGreedy` takes labelled counts but unlabelled signatures. `SelectRank`, `ExtractSignatures`, `BootstrapExposures` and `MatchToReferenceSignatures` have no labelled form. The chain test converts by hand (`UT/OncologyAnalyzer_SignatureChainOracle_Tests.cs:125`). "Needs no conversion" (`DOC/SBS96_Trinucleotide_Context_Catalog.md:185`, `DOC/Mutational_Signature_Fitting.md:152`) holds only via normalisation. | DOABLE | 0.4 | missing feature |
| A4-5 | `MatchKnownFusions` accepts only `FusionCall`. A caller with `ArribaOutputRow` or `ArribaFusionEvent` has to build one. | `SRC/OncologyAnalyzer.Fusions.cs:1896` | There is only this overload. Workaround: `ArribaOptions.Tags = GetBundledArribaKnownFusionLines()`; Known_Fusion_Database_Lookup.md does not mention this use. | DOABLE | 0.15 | missing feature (small) |
| A4-6 | STAR-Fusion's abridged table per cell is missing. | `SRC/OncologyAnalyzer.StarFusionOutput.cs:125, 142` | `S/sf/STAR-Fusion`, about line 789, runs `column_exclusions.pl … JunctionReads,SpanningFrags` on the `samples_deconvolved` table. `WriteStarFusionOutputByCell` has no such option, and `DOC/Fusion_Gene_Detection.md:577` does not say so. | DOABLE | 0.1 | missing feature (small) |
| A4-7 | The fuzz and property tests of the seven units use none of the functions added since round 2. | `tests/Seqeron/Seqeron.Genomics.Tests/Fuzzing/`, `…/Properties/OncologyProperties.cs` | A grep for `RunArriba`, `WriteStarFusionOutput`, `PredictStarFusion*`, `AnnotateFusion`, `ReadStarChimericJunctions`, `LoadProteinDomains`, `SelectRank` and others hits only `Unit/Oncology`. My probe (`S/audit4/fz`, 13 entry points, about 3 000 mutated inputs each) found no undocumented exception, so this is a gap and not a defect. | DOABLE: the probe can be adapted. | 0.2 | test gap |
| A4-8 | The chain test for signatures does not check `SampleFits` (WP31). | `UT/OncologyAnalyzer_SignatureChainOracle_Tests.cs` | `SampleFits` occurs only in `OncologyAnalyzer_SigProfilerSolutions_Tests.cs:136-148, 312`. The values themselves are covered there. | DOABLE | 0.05 | test gap (low) |
| A4-9 | Five reports stop at an older state. | REP/ONCO-FUSION-001.md (line 158 and the end), ONCO-FUSION-003.md, ONCO-SIG-001.md, ONCO-SIG-003.md, ONCO-SIG-004.md | Newest package named: WP16 in FUSION-001, WP5 in FUSION-003, none in the three SIG reports. `RunArriba`, `PredictStarFusion*`, `ResolveFusionTranscripts`, `ReadSignatureMatrix` and `RefitExposures` do not occur. FUSION-001:158 still says that the Arriba filters "are available as separate methods (F42–F54)". ONCO-SIG-002.md is current to WP31. | DOABLE | 0.3 | document |
| A4-10 | The TestSpec of ONCO-SIG-002 states replaced facts as current. | SPEC/ONCO-SIG-002.md:206-207, 273, 276-281 | "deconstructSigs' iterative greedy heuristic … is NOT reproduced", but `FitSignaturesGreedy` is the port (section 4.5 of the same file). "KL/Poisson variant not implemented" and rank selection "out of scope", but both exist (`SelectRank`, default `KullbackLeibler`). | DOABLE | 0.1 | document |
| A4-11 | The simplification list in B23.md contradicts F139. | `docs/Validation/review-2026-09/B23.md:557` (also 185) | It still lists "last term of the mismatch filter in double instead of long double (F48, no decision differs in 3 421 evaluations)". F139 (line 246) found differences and fixed them. | DOABLE (your file, marked interim) | 0.05 | document |
| A4-12 | Two statements in Fusion_Gene_Detection.md describe the state before `RunArriba`, and one Arriba script is not listed. | DOC/Fusion_Gene_Detection.md:8, section 6.2 (about line 601), table at 461-467 | "Genome-bound filters via caller predicates" and "needs genomic geometry/fragment coordinates supplied by the caller" apply only to the single functions and `DetectFusions`. `run_arriba_on_prealigned_bam.sh` (`S/arrsrc/repo/scripts`) is not in the script table. It needs STAR, so one line "not ported" is enough. | DOABLE | 0.1 | document |
| A4-13 | Six paths to test files lack `Unit/Oncology/`. | SPEC/ONCO-SIG-001.md:123; ONCO-SIG-002.md:145, 266, 351; ONCO-SIG-003.md:141; ONCO-SIG-004.md:114 | For example `tests/Seqeron/Seqeron.Genomics.Tests/OncologyAnalyzer_FitSignatures_Tests.cs` does not exist at that place. | DOABLE | 0.05 | document |

**Total:** about 2.9 hours.

## Duplication candidates for the sweep
These are additions to the list in B23-audit3.md. I did not prove that the results are the same, so check that before merging.
- Complement switch in `ArribaNonTemplateBases` (`SRC/OncologyAnalyzer.ArribaScripts.cs`) and `SequenceExtensions.GetComplementBase`.
- Codon loop with `X` for ambiguous codons in `SRC/OncologyAnalyzer.StarFusionCodingEffect.cs:173` and the Core translator.
- The end or reference length from a CIGAR in `SRC/OncologyAnalyzer.ArribaScripts.cs:207, 342` and `Core.Cigar`.
- White-space regular expressions declared more than once in the fusion files.
- `RelativeEntropy` and `MeanOfDefined` in `SRC/OncologyAnalyzer.Signatures.cs` and `StatisticsHelper`.

## Checked and found clean

**Compared with the executed originals, using new inputs**

| Part | Cases | Differences |
|---|---|---|
| NumPy distributions (Generator and RandomState) | 6 000 | 0 |
| NumPy `SeedSequence` with entropy up to 300 bits, spawn keys and nested spawns; PCG64, PCG64DXSM, MT19937 (NumPy 2.5.3) | 3 000 | 0 |
| Mixture model with k-means++ (scikit-learn 1.10) | 4 600 | 0 labels, 0 cutoffs |
| FusionAnnotator | 1 500 | 3: `chr9` and `9` for one gene, accepted in Fusion_Gene_Detection.md 5.4 row 11 |
| Coding effect | 600 | 0 |
| Arriba scripts and STAR-Fusion per-cell table | 399 | 0 |
| STAR-Fusion from junction file to table, with options the repository generators never use | 250 (508 rows) | 0 in candidates and tables |

In 14 of the 250 STAR-Fusion cases an intermediate score in the debug dump differs. The original's dumped value is stale there and is not printed in any table.

**Read against the source**
- `ArribaPipeline.cs`, `ArribaCoverage.cs`, `ArribaScripts.cs` and `estimate_expected_fusions` in `ArribaFilters.cs`.
- Arriba's distance constants of 400 kb and more, which the 3-kb generator genomes cannot reach. Values and comparison directions are equal.
- `StarFusionAnnotation.cs`, `StarFusionOutput.cs`, `StarFusionCodingEffect.cs`, `StarFusionPredict.cs` 1-420 and `FusionTranscripts.cs` 1-800.
- `NumPyDistributions.cs`, `SignatureNormalizationCutoff.cs`, the WP31 part of `Signatures.cs` and most of `SignatureCatalogs.cs`.

**Other checks**
- Chaining: FASTA, GTF and SAM to `RunArriba`, table, exon numbers, VCF and `VcfParser` works without conversions, apart from A4-1. For STAR-Fusion the caller only writes the callback for the reference sequence.
- Malformed input: every refusal in the fuzz probe came from the library's own checks with its own message.
- Documents: the eight algorithm documents and the reports, Evidence files and TestSpecs of the seven units have no broken links. Method names that no longer exist occur only in historical notes.
- Keyword search in the owned source: nothing open.
- Requests from other batches: I found none open. The two still marked open elsewhere are done in the code: `Core.Cigar` (B20.md:875) and the translate loop (B02.md:596, where translation now goes through `GeneticCode`).
- F139 to F158 are named in the Evidence files, and all but F149 also in a TestSpec. F159 to F168 are covered under "WP31" in the ONCO-SIG-002 files, without F-numbers.

## Not checked
- `ArribaFindFusions.cs`, `ArribaRecover.cs`, `ArribaGenomicSupport.cs`, the mismapper code, `ArribaFusionTranscript.cs` and `ArribaOutput.cs` from line 190, line by line. I compared only constants and parts. The stored whole-program cases cover them, but I did not rerun those.
- F58 to F138: I did not check fix and test one by one.
- Evidence files in full (searched only). TestSpecs ONCO-FUSION-001 to 003 and ONCO-SIG-004 were read in large part. Reports ONCO-SIG-002 to 004 were read in part.
- The bodies of the existing fuzz, property and metamorphic tests. I looked only at which functions they call.
- Options of SigProfilerExtractor other than those in A4-2 and A4-3.
- AGFusion's cDNA output: `FusionTranscriptPair` seems not to return the fused cDNA (5' part plus 3' part). I found no `model.py` on disk to confirm that AGFusion writes it, so it is not an item.
- Two edge cases seen in the code but not run: `ReadPfamDomainTable` counts a trailing empty field that Perl's `split` drops, and `ArribaVirusExpressionOptions` checks only `KmerLength` for its range.
