# B23 completeness audit, round 3, part a (fusion side)

Audited at cb2a3fcc. Nothing in the repository was changed (`git status` is empty). Scratch files are in `the scratchpad of the session`.

**Result:** 13 items, all DOABLE, none BLOCKED. Four of them give a wrong result: A3-1 to A3-4.

- Paths without a directory are in `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/`, with the prefix `OncologyAnalyzer.` left out.
- `FGD` = `docs/algorithms/Oncology/Fusion_Gene_Detection.md`, `FBA` = `Fusion_Breakpoint_Analysis.md` in the same folder.
- Hours are rough guesses, not measurements. The 10-minute test build and the oracle regeneration are included.

## Table

| id | item | file:line | evidence | class | hours | severity |
|---|---|---|---|---|---|---|
| A3-1 | The last step of the mismatch filter differs from Arriba. The F48 claim that every decision matches is wrong. | `ArribaReadFilters.cs:879-882` (comment "matches to within double rounding"); `FGD:298-299`; `docs/Evidence/ONCO-FUSION-001-Evidence.md:338`; `B23.md:189, 481` | See note 1. | DOABLE, fix proven | 0.5-1 with a stored long-read case | wrong result (extreme input) |
| A3-2 | One transcript id at two loci more than 3 Mb apart. Arriba drops such transcripts ("non-unique or unreasonably large"). `BuildFusionGeneAnnotation` applies the limit to genes only, although the comment says "genes/transcripts". | `FusionTranscripts.cs:20-21`, `:545-553` | `both.sh shared -X 1`. Original: site1 `intron`, transcript_id1 `.`. C#: `CDS/splice-site`, `A1`. Arriba also shrinks or removes the gene of the last removed exon only; reproduce or document that. Adapt FGD deviation row 11 (`:477`) and `FBA:228`. No generator makes loci over 3 Mb. | DOABLE | 1-1.5 | wrong result |
| A3-3 | `HasPrematureStop` is true for the natural stop codon at the end of the ORF. | `Fusions.cs:2033` ("before the end of the chimeric ORF"), `:2163-2187`; `FBA:117, 217` ("before the ORF end") | 5' `ATGAAA`, 3' `GATTAA`, junction 6/0 gives `MKD`, `HasPrematureStop = True`. Ensembl CDS strings contain the stop, so every ordinary in-frame fusion is flagged. Tests lock it in: `OncologyAnalyzer_AnalyzeBreakpoint_Tests.cs:271-274` (terminal TAA expects true), `OncologyAnalyzer_FusionBiopythonCrossCheck_Tests.cs:26`, `OncologyProperties.cs:6454`. Comments at `AnalyzeBreakpoint_Tests.cs:203, 215` equate the flag with Arriba's `stop-codon`, which is `Effect`. Fix the code, or rename and redocument the flag. | DOABLE | 0.5 | wrong result against its own contract |
| A3-4 | GTF from StringTie (`gene_id "MSTRG.1"; … ref_gene_name "TP53"`, no `gene_name`): the gene symbol is lost. | `FusionTranscripts.cs:575-578` (exact key `gene_name`) | Arriba searches the substring `gene_name "` (`annotation.cpp:118`), so `ref_gene_name` matches. `both2.sh stringtie -X 1 -I 1`: original `A B`, C# `MSTRG.A MSTRG.B`. Lookups by symbol (known fusions, blacklist, domains, tags) should then miss as well (from reading, not run). By its regex, `gtf_to_exon_gene_records.pl:28` of STAR-Fusion matches the same way. Not documented. | DOABLE | 0.5 | wrong result for that input |
| A3-5 | Undocumented exceptions and unchecked values in the public API | `StarFusionPredict.cs:96, 205 ff.`; `Fusions.cs:709 ff.`; `ArribaBlacklist.cs:282-313` | See note 2. | DOABLE | 0.5-1 | wrong result / test gap (minor) |
| A3-6 | The `annots` column has no source in the library, so the annotation filter (on by default) applies only its name and breakpoint rules in the end-to-end path. | `FGD:240` (caller-supplied) | The FusionAnnotator sources are on disk (`<STAR-Fusion checkout>/fa/FusionAnnotator`, `sf/cgl/util/build_fusion_annot_db_index.pl`). INTER/INTRACHROMOSOMAL and NEIGHBORS need gene spans only. The CTAT fusion library is a public file (`sf/00__README.txt`). | DOABLE | 2-4 | missing feature |
| A3-7 | No writer for `fusion_predictions.tsv` (Arriba has `WriteArribaOutput`). The number formats exist only in tests, written twice. | tests `StarFusionPredictOracle.cs:14, 144 ff.`, `OncologyAnalyzer_StarFusionTable_Tests.cs:70` | `grep TextWriter` over the owned files finds only `ArribaOutput.cs:151`. Moving the formatter into the library also removes the duplicate. | DOABLE | 0.5-1 | missing feature |
| A3-8 | "Not implemented … VCF conversion" | `FGD:246` | `convert_fusions_to_vcf.sh` has 89 lines and needs only output columns and reference bases that `ArribaRun` already has. Leaving out `draw_fusions.R` (1 416 lines of plotting) is reasonable. `annotate_exon_numbers.sh` (66 lines), `quantify_virus_expression.sh` (118) and `extract_fusion-supporting_alignments.sh` (56) are mentioned nowhere. | DOABLE | 1-2; the others a row each or a port | missing feature |
| A3-9 | STAR-Fusion `--examine_coding_effect` is mentioned nowhere. | FGD "Not implemented" | `sf/STAR-Fusion:225, 342`; `sf/fa/util/fusion_to_coding_region_effect.pl` (258 lines) and `FusionCodingEffect.pm` are on disk. Port it, or add a row pointing to `ResolveFusionTranscripts`. | DOABLE | 0.1 row, 2 port | missing feature / document |
| A3-10 | Arriba option `-G` (GTF feature and attribute names) has no counterpart in `ArribaOptions` and is not documented. | `ArribaPipeline.cs:25 ff.` | `parse_gtf_features` in `annotation.cpp`; grep finds nothing in code or documents. | DOABLE | 0.1 row, 0.5 code | missing feature |
| A3-11 | Wrong option letters in XML comments | `ArribaReadFilters.cs:739` `-z` (is `-V`); `ArribaFilters.cs:230` `-m` (is `-M`); `ArribaCoverage.cs:412` `-I` (is `-Z`); `ArribaRecover.cs:17` `-q` (is `-Q`) | Checked against `options.cpp`; all other letters are right. | DOABLE | 0.1 | document |
| A3-12 | Stale statements that contradict the code | see note 3 | see note 3 | DOABLE | 0.3 | document |
| A3-13 | `B23.md` is not up to date. | `docs/Validation/review-2026-09/B23.md:3, 20, 469-483` | The owned-files list lacks `ArribaAnnotation`, `ArribaFindFusions`, `ArribaChimericReads`, `ArribaPipeline`, `ArribaOutput`, `ArribaFusionTranscript`, `StarFusionPredict`. Line 20 lists rows as open that are done. "Duplication removed" and "Simplifications kept" are marked interim and lack the WP15-WP27 content. Done requests still look open in `B02.md:596` (closed at `:1119`), `B20.md:875, 891, 1064` and `QUEUE.md:575`. | DOABLE (lead) | 0.3 | document |

### Note 1: evidence for A3-1

- **Cause:** the original computes `1 - pow(1 - g/P, C)` in 80-bit long double. For g/P below 2^-65 the base is exactly 1, so the read is kept, even when C overflows to infinity. The C# form gives 1 in that case and discards the read.
- **Fuzz:** the unmodified program ran against `RunArriba` with `harness18` and read lengths 77-300 (the repository generator stops at 76). In 700 cases with 3 744 632 values, 37 cases and 589 values differ. 31 of those cases use the default `-V`. The first difference is always at stage `mismatches`, and it reaches the read counts, e-values and rows of `fusions.tsv`.
- **Other direction:** one case (L=63, 23 mismatches) is discarded by the original and kept by C#.
- **Relevance:** with the default `-V`, C has to overflow, which takes about 126 or more mismatches at L=300. STAR's own mismatch limit (10 by default) excludes such reads. With `-V 0`, a read of 65 bases with 26 mismatches is enough, and a whole high-confidence event is lost (`both.sh mm -V 0`).
- **Fix, tested in a scratch copy:** `x = Math.Round(x * 2^64) / 2^64; if (x == 0) return false;` before the `expm1`/`log1p` line. The same 700 cases then show 0 differences.

### Note 2: probes for A3-5

- `ReadStarChimericJunctions([null])`, `PredictStarFusionCandidates([default], …)` and a null element in `JunctionReadIds` for `DetectFusions` each throw `NullReferenceException`. Sibling functions throw `ArgumentException` ("A line is null").
- `DetectFusions` accepts a null gene symbol and reports `--ALK`; `MatchKnownFusions` then throws for that call.
- NaN `MinFfpm`, NaN `MinAltPctJunction`, negative `MaxPromiscuity`, negative `TotalRnaSeqFragments` and negative thresholds are accepted silently. `ArribaOptions` and `StarFusionPredictOptions` do check their ranges.
- `AnalyzeBreakpoint` with undefined site values (99/77) returns `InFrame`.
- `MatchesArribaBlacklistItem` accepts `whichBreakpoint` 3 or 7 (documented "1 or 2"). It is the only public method here without a direct test.

### Note 3: stale statements for A3-12

- `FGD:461`: the known-fusion list is "to be embedded after the Mitelman terms of use are checked". It is embedded (`GetBundledArribaKnownFusionLines`). `FGD:279` (row 20) and `ArribaBlacklist.cs:8` also call it caller-supplied.
- `docs/Evidence/ONCO-FUSION-002-Evidence.md:86-89, 100-104` and `tests/TestSpecs/ONCO-FUSION-002.md:171, 177`: "lists are NOT bundled", "does not bundle Mitelman". This contradicts F57 (`GetBundledMitelmanFusions`).
- `tests/TestSpecs/ONCO-FUSION-001.md:194, 202` and Assumption 1 of the ONCO-FUSION-001 evidence (`:197-202`): read extraction is "not implemented here". `ReadArribaChimericAlignments`, `RunArriba` and `PredictStarFusionCandidates` do it.

## Duplications for the sweep (not checked against Core)

- `ArribaReverseComplement` (`ArribaReadFilters.cs:742`) and `ArribaComplement` (`ArribaFilters.cs:366`) against `SequenceExtensions`
- `NormalizeContig` (`FusionTranscripts.cs:371`) against `NormalizeChromosomeName` and `StripChrPrefix` (`CopyNumberPloidy.cs:747, 2724`)
- `ArribaBinomialCoefficient` (`ArribaReadFilters.cs:824`) against `PanGenomeAnalyzer.SizeEstimators.cs:772`. The unsigned wrap is deliberate, so it probably stays.
- Interval helpers: `MergeAdjacent` (`FusionTranscripts.cs:400`) against the `MergeOverlapping` of `BedParser` and `GffParser`; also `Overlap` (`FusionTranscripts.cs:1347`, `StarFusionPredict.cs:568`), the overlap test of `BlastFilter` in `Fusions.cs`, and `ArribaOverlappingFraction` (`ArribaBlacklist.cs:256`)
- `ReadStarBlocks` (`StarFusionPredict.cs:311`), its own CIGAR reader because of STAR's `p`, against `Core.Cigar`
- `Fusions.cs`: the list of exempt annotation tags twice (`AnnotFreePassTags`, `RtFreePassRegex`); `PerlFixed` (`:1526`)
- Tests: two writers of the STAR-Fusion table (A3-7)
- Other batches: CIGAR parsers in `EpigeneticsAnalyzer.BisulfiteExtraction.cs:415` and `StructuralVariantAnalyzer.SplitReads.cs:42`

## Checked and clean

**Executed against the unmodified originals**
- **Arriba, whole program:** long reads, IUPAC codes and high error rates give 0 differences once A3-1 is fixed.
- **Arriba, hand-made inputs, all equal:**
  - GTF: CRLF, missing or empty `gene_name`, `;` inside quotes, comments, short or bad lines, no strand, no `chr`, extra contigs, reversed order, CDS before exon, versioned ids, GENCODE special transcripts, gene over 3 Mb
  - SAM and FASTA: CIGAR `P`, `=`/`X`, `0D`, `D` next to `I`, `H`; QC-fail, duplicate and secondary flags; FASTA with CRLF
- **STAR-Fusion filters** (wider generator): 1 000 cases, 3 554 rows, 0 differences.
- **STAR-Fusion from `Chimeric.out.junction` to the final table** (wider generator: 14-25 genes, up to 40 reads per breakpoint, up to 12 alignments per read): 783 cases, 685 244 lines, 4 665 final rows, 0 differences.

**Not items**
- C# reads GTF attributes without quotes or with two spaces, where Arriba stops.
- With a repeated `gene_name` key, C# joins the values and Arriba takes the first one. I know of no real annotation that does this.
- Self-fusions are compared without case (documented as INV-1).

**Read and probed**
- Stage order of `RunArriba` and the option defaults and ranges are right.
- Null and empty inputs outside A3-5, huge counts, and read-only bundled data behave as documented. `DetectFusions` gives the same result from 12 parallel calls. I found no mutable static state.

**Documents and requests**
- No broken link in the fusion documents. The TestData README names every oracle and generator file.
- Every fusion F-entry from F58 to F138 describes a fix and a test. All requests to B23 from other batches are done.
- The README word search finds only legitimate uses. Apart from the F48 statement in A3-1, I found no wrong reason among the decided rows.

## Not checked

- Read only in part, or covered only by the fuzz: `ArribaFindFusions.cs` 1-120 and 470-end, `ArribaFilters.cs`, `ArribaCoverage.cs` 330-end, `ArribaRecover.cs`, `ArribaGenomicSupport.cs`, `ArribaMismappers.cs`, `ArribaOutput.cs`, `ArribaFusionTranscript.cs`, `FusionTranscripts.cs` 1150-end.
- AGFusion oracles were not run with new seeds.
- SEQ `*` and compressed input were not run.
- I ran no repository test, because the lead's tier was using the machine.
- Speed and memory on real data sizes, and the content of the bundled lists against the release files.

# B23 audit round 3, part b (signature side) — read-only, no repository file touched

Scope audited: `OncologyAnalyzer.Signatures.cs` (without the B25 region from :4234), `.SignatureCatalogs.cs`, `.SignatureBootstrapStatistics.cs`, `.SignatureSetSelection.cs`, `.SigminerFits.cs`, `.SignatureNormalizationCutoff.cs`, Infrastructure `MersenneTwister19937` / `NumPyBitGenerators` / `NumPyDistributions` / `NumPyRandom` / `NumPyReductions`, their tests + oracle generators, the four algorithm documents, and the B23/QUEUE/other-batch report text for ONCO-SIG-001..004.

## Findings

| id | item | file:line | evidence | DOABLE / BLOCKED | hours | severity |
|----|------|-----------|----------|------------------|-------|----------|
| A3-51 | Per-sample statistics of the **final per-rank solution** (`*_Samples_stats.txt`: Total Mutations, Cosine Similarity, L1 Norm, L1_Norm_%, L2 Norm, KL Divergence, Correlation) are not exposed; `RankSolution` carries only `SampleRelativeL2Errors` (= `L2_Norm_%`). (The candidate handed to me — confirmed.) | `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs:1610-1625` (`RankSolution`), `:1656-1663` (`ReplicateFit`) | Reference computes all eight columns per sample for each rank's solution in `calculate_similarities` (`scratchpad/sig2/src/SigProfilerExtractor/subroutines.py:808-852`) and writes them to `<mtype>_S<i>_Samples_stats.txt` in `export_information` (same file, `:1540-1541`); `stabVsRError` consumes them (`:1838-1853`). The port's `RelativeErrors` returns only the rounded `L2_Norm_%` + matrix Frobenius%; `MeasureReplicate`/`ReplicateFit` computes L1, L1%, L2, L2%, KL, correlation **but for the replicate matrix W·H, not for the solution S·E against the original V**, and no cosine at all (the reference's `replicate_diagnostics` drops Total Mutations and Cosine Similarity via `iloc[:, 2:]`, `subroutines.py:396-407`). The stored oracle already ran the reference and threw the columns away: `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Oncology/sigprofiler_selectrank_oracle.py:137` keeps `loop[8]["L2_Norm_%"].tolist()` only; nothing in `B23.md` (F103, F134) or `Mutational_Signature_Extraction_NMF.md` §3.2/§5.3 says the other columns were considered. | DOABLE — all the arithmetic exists (`MeasureReplicate` per-sample loop + `CosineSimilarity`, the same 3/5-decimal roundings); the generator needs the whole frame instead of one column, and the existing 900/1200-case oracle re-runs | 2 | missing feature |
| A3-52 | The per-rank summary columns that `stabVsRError` reports (`all_stats`: Mean/Maximum Sample L1%, Maximum Sample L2%, Mean/Maximum KL Divergence, Mean/Maximum cosine distance, Mean/Minimum Correlation) are not exposed either — `RankStability` has only `MedianSampleRelativeL2Error` ("Mean Sample L2%") and `RelativeFrobeniusError`. | `OncologyAnalyzer.Signatures.cs:1578-1586` | `subroutines.py:1838-1853` builds all ten from the per-sample frame; the document's output table (`docs/algorithms/Oncology/Mutational_Signature_Extraction_NMF.md:205-210`) lists only the three the port has | DOABLE — one derivation from A3-51's per-sample rows (0.25 h if A3-51 lands first; listed separately only because it is a second output contract) | 1 | missing feature |
| A3-53 | `CosineSimilarity` documents `<returns>Cosine similarity in [0, 1]</returns>` but returns NaN for finite non-negative input once the squares overflow, and NaN for NaN input (no finiteness validation here, unlike `FitSignatures`/`MatchToReferenceSignatures`, which call `RequireFiniteSignatures`). | `OncologyAnalyzer.Signatures.cs:193-208` (doc), `:209-240` (code) | Probe run against the built Debug DLLs: `CosineSimilarity([1e200,1e200],[1e200,1e200]) = NaN`, `CosineSimilarity([NaN,1],[1,2]) = NaN`, `CosineSimilarity([1,-1],[1,2]) = -0.316…` (reference `cos_sim` returns 0.0 for a zero-**sum** vector, `subroutines.py:781`; equivalent for non-negative input, which is the documented domain). NumPy overflows to nan the same way, so the value is reference-faithful and only the documented range/exception list is wrong | DOABLE — either state NaN in `<returns>`/`<remarks>` for non-finite or overflowing input, or validate finiteness (the scaled formula would deviate from `cos_sim`, so documenting is the reference-faithful fix) | 0.5 | document |

No other DOABLE item found. Rows already decided in `B23.md` were re-checked against their reasons; I found no wrong reason (details below).

## Checked and found clean

1. **Reference provenance of the oracle.** `sig2/src/SigProfilerExtractor/{subroutines,sigpro,nmf_cpu}.py` are byte-identical to the independently unpacked `sigprofilerextractor-1.6.1-py3-none-any.whl` (extracted into a fresh directory, 0 diff lines) — the "unmodified 1.6.1" claim of the ONCO-SIG-002 report holds, including the upstream guards (`silhouette_stability` raising, non-finite W/H `FloatingPointError`). `torch` is genuinely absent, so deviation 1 (factorisations not bit-identical) stays BLOCKED for the right reason.
2. **`NumPyRandom.Shuffle` stream parity** (the one claim in the owned Infrastructure code I could falsify cheaply): verified empirically against numpy 2.5.3 — `default_rng(seed).shuffle` and `RandomState(seed).shuffle` both match masked rejection over the raw 32-bit words for n = 5/10/13/96 and three seeds, and both differ from Lemire multiplication in every case, i.e. the XML comment is right and the port is not using the wrong bounded-integer algorithm.
3. **Replicate pipeline vs reference**: `prepare_replicate` (resample → floor 1e-4 → normalise), `normalize_samples` (gmm / 100X / log2 / manual cutoff, strict `>` comparison, `100 × channels` floor on the GMM cutoff), `denormalize_samples` (`round` = banker's in both), `pnmf` column normalisation of W into H — all match the port.
4. **Consensus clustering**: 50 restarts with strict `<` on the unrounded mean silhouette, at most 11 reclusterings (`result == avg` / count == 10), cluster silhouettes rounded to 3 decimals in `decipher_signatures`, means/SEM per cluster (`scipy.stats.sem`, ddof = 1) — match.
5. **`stabVsRError` walk**: sort by (avgStability desc, Total Signatures asc) on the 2-decimal values the reference reads back from its CSV, `mean_l2` is a **median** (the document says so explicitly), rank-sum on the two per-sample L2% lists, exome threshold 1.0, `allow_stability_drop` — match; `ChooseRank`'s two declared out-of-range deviations are locked by tests.
6. **`ReplicateFit` ↔ `*_NMF_Convergence_Information.txt`** column mapping (F134) is exactly `replicate_diagnostics`' `iloc[:, 2:]` + iterations.
7. **`runs = 1`**: rank ≥ 2 is rejected with a precise `ArgumentException` (reference raises `ValueError` in `silhouette_stability`); rank 1 gives stability 1.0 and NaN standard errors, as `scipy.stats.sem(ddof=1)` does. Probe-verified.
8. **Mutable static state (F117 class of defect)**: `DefaultBootstrapPValueThresholds` is a compiler-synthesised `<>z__ReadOnlyArray` (not castable to `double[]`, probe-verified), `Exome/GenomeTrinucleotideCounts` are `ReadOnlyDictionary`, `SignatureLabelAliases` is frozen — nothing a caller can mutate.
9. **Public-API validation spot checks** (probe): `BootstrapExposures` rejects `replicates ≤ 0` and confidence outside (0,1); `MatchToReferenceSignatures` validates shape *and* finiteness; all-zero catalog → zero exposures, cosine 0; `ReadSignatureMatrix` tolerates duplicate column names (no reference rule against it); `NumPyRandom.Choice(probabilities)` cannot run off its cumulative array because it divides by the sum, as numpy does.
10. **Duplication sweep inside the owned files and against `src/`**: `SamplePoisson`/`SampleBinomial` delegate to `NumPyDistributions`; `Percentile` → `StatisticsHelper.SampleQuantileType7`; rank-sum p-value → `StatisticsHelper.TwoSidedNormalPValue`; `ClusterStandardErrors` → `StatisticsHelper.RSampleVariance`; one canonical NNLS (`Signatures.cs:420`, `internal`, now also `ImmuneAnalyzer`'s). No second Poisson/binomial/quantile/normal-tail/NNLS copy in the owned files. The two declared private copies (R `hclust` average linkage, A2-37; the LAP solver) keep their stated reasons (R tie order; SciPy tie order locked by 40 000 random matrices).
11. **Keyword sweep** (TODO, FIXME, deferred, follow-up, optional, not implemented, simplif, approximat, out of scope, LIMITED, left for, future, could, should, not yet) over the six owned Oncology files and the five Infrastructure files: six hits, all of them the words "optional"/"should" in ordinary prose; no leftover marker.
12. **F-entry audit (F58 onward)**: every number F1–F138 is accounted for in `B23.md` (F1/F2/F18/F41/F53/F55/F56/F57/F114 live in combined entries or section headings rather than `- **Fnn**` bullets). Only F103 and F104 have no test named in their own block, and the 900-case `sigProfilerExtractor` oracle of the same report explicitly covers "the samples kept, the ranks evaluated, 27 371 exposures, the stabilities, 9 911 L2 errors".
13. **Cross-batch requests addressed to B23** in every other `B*.md` and `QUEUE.md`: B02 Fusions translate loop (closed 2026-12-22), B19 `TwoSidedNormalPValue` (done), B24/B25 `Percentile` (done), B26 "keep the NNLS signature" (honoured). The only still-open one is **B20's `ArribaReadFilters.ParseCigar` → `Core.Cigar`**, which is fusion side (part a). No open signature-side request.
14. **Oracle provenance**: every signature oracle generator carries a header naming the tool version, exactly which pieces are stand-ins and the record layout (`msa_bootstrap_oracle.py`, `sigminer_fits_oracle.R`, `sigprofiler_selectrank_oracle.py`, `signature_chain_oracle.{py,R}`); tests are oracle- or property-driven, not restatements (sampled `OncologyAnalyzer_SignatureLeftovers_Tests.cs`, `_SelectRank_Tests.cs` names/assertions). Every public method of the owned files is referenced by at least one test file.
15. **Documents vs code**: the NMF parameter table matches every `Default*` constant (10 000 / 1e-10 / 42 / 20 runs / 0.80 / 0.20 / 1.0 / GaussianMixture / Frobenius vs KL), the bootstrap document matches 1000 / 0.95 / 42, greedy cutoff 0.06, `DefaultSignatureContributionCutoff` 0.06; §7.3's `OncologyAnalyzer_SigProfilerSolutions_Tests.cs` exists (436 lines) — no broken link.
16. **Remaining "not implemented" statements judged**: embedded COSMIC profiles — correctly BLOCKED (licence, A1-21); MSA Gaussian noise — accurate, it is MSA's data **simulator**, `BOOTSTRAP_METHODS` has exactly the six ported values (`run_NNLS.py:16`); sigminer `method = "SA"` — reason stands (simulated annealing on the objective `SumConstrainedLeastSquares` solves exactly); sigminer rounding (deviation 9) — the oracle neutralises `round()`, but `sig_fit.R:467,468,690` round only returned values, the `auto_reduce`/stepwise decisions compare unrounded `sim`/`expo`, so the deviation is sound; Bayesian credible intervals — out of unit.

## Not checked

- **No test was run** (the lead's tier was running): only one standalone probe program against the copied Debug DLLs, in `scratchpad/audit3b/probe`.
- Fusion-side files and units (part a), and the B25 methods inside `Signatures.cs` (`CalculateExpressionZScore`, `IdentifyOutlierGenes`, `CalculateSignatureScore`).
- `OncologyAnalyzer.SignatureNormalizationCutoff.cs` line-by-line against scikit-learn 1.10 `GaussianMixture`/`kmeans_plusplus` (only the reference's `get_normalization_cutoff` loop was re-read; no numeric re-run).
- Bit-level re-verification of `NumPyDistributions` (Poisson/binomial rejection branches, the legacy 13680/13860 Stirling constants) and `NumPyBitGenerators` against the numpy C sources — accepted on the existing oracle.
- The fuzz/property test files (`OncologySignature*FuzzTests.cs`) were not read; `docs/Evidence/ONCO-SIG-00*`, `docs/Validation/reports/ONCO-SIG-00*` and `tests/TestSpecs/ONCO-SIG-00*` were keyword-grepped, not read in full.
- The on-disk MSA and sigminer copies were not diffed against upstream (only SigProfilerExtractor could be checked against its wheel locally; no web request was made, per instruction).
- No mutation testing of my own — WP24's recorded four surviving mutants were taken as given.
- Fractional catalog + `resample: true` in `SelectRank` (the reference's `BootstrapCancerGenomes` would need an integer `n`; the generator never produces that combination) — noted, not pursued, because the reference cannot run it.
