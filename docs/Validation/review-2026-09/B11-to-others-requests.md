# B11 → other owners: task list (cross-batch requests from the Annotation / Splicing batch)

Source: `B11.md` "Cross-batch dedup requests" and Leftovers. B11 edits only its own files, so everything below belongs to another owner and is
written as a work package (not as a B11 limitation). Format follows `B10-to-B09-requests.md`: apply under the normal rules of the owning batch
(sourced, oracle-checked, tests, targeted tier) and answer with a "Post-completion" line in that batch's report so B11 can drop the entry.
State at writing: branch `claude/stoic-maxwell-0olr2z`, HEAD 42e07480e.

## To B20 (IO) — DONE 2026-12-21 (done by B11 itself with owner authorisation, F70; `GffParser` spec-complete, `GenomeAnnotator.ParseGff3/ToGff3` thin adapters, private copy deleted; see B20.md "Done by B11")
1. `src/Seqeron/Algorithms/Seqeron.Genomics.IO/GffParser.cs` duplicates the line parsing/escaping of `GenomeAnnotator.ParseGff3/ToGff3` and deviates from GFF3 v1.26:
   `:118` accepts 8- and 10-column lines; `:132` invalid score → null; `:135/:138` strand/phase unvalidated, phase parsed with the current culture; `:184` values trimmed,
   no multi-value lists; no `##FASTA` stop (`:86-110`); start > end accepted; `EscapeGff` (`:464`) does not encode control characters nor the seqid allowed set.
   Repros: `B11.md` "Cross-batch dedup requests" (B20 bullet; `ctg1 . gene 1 100 . + . ID=c<TAB>ID=evil` → record `ID=c`).
   Acceptance: IO exposes a public spec-complete line parser + encoder; `GenomeAnnotator.ParseGff3/ToGff3` become thin adapters (B11 then deletes its copy; Annotation references IO,
   IO cannot reference Annotation). Contract to keep: `GenomeAnnotator_GFF3_Tests` (94 cases) and oracle gt gff3validator, 528/528 features (`docs/Evidence/ANNOT-GFF-001-Evidence.md`).

## To B09 (Analysis/Alignment) — ORF engine — OPEN until the merge (see note)
> Note 2026-12-21: B09 reports this was done on its own branch in commit `a6662c0a0` (GENOMIC-ORF-001), which is not yet merged into this branch (`FindOpenReadingFrames` shares `OrfScanner.FindRegions` with `Translator.FindOrfs`; `GeneticCode.IsStopCodon`). `GenomeAnnotator.FindOrfs` here already delegates to `Translator.FindOrfs` (`GenomeAnnotator.cs:209`). Keep this item open until the merge and B09's "Post-completion" reply.
2. `GenomicAnalyzer.FindOpenReadingFrames` (`Seqeron.Genomics.Analysis/GenomicAnalyzer.cs:456`, core `:462`) is a separate ORF finder with its own semantics. The canonical engine is
   `Translator.FindOrfs` (getorf semantics; `GenomeAnnotator.FindOrfs` delegates to it, 66,000 cases vs getorf/Biopython, 0 mismatches). Delegate (or document and test the intended difference),
   MCP `find_open_reading_frames` (`AnalysisTools.cs:728`) stays a delegate. Also the B02 request: hard-coded stop codons (`GenomicAnalyzer.cs` ~413, ~506) → `GeneticCode.Standard.IsStopCodon`.

## To B13 (miRNA) — DONE 2026-12-21 (B13 F53; ridge option added, private fitter deleted)
3. `MiRnaAnalyzer.cs:3499` `FitRidgeLogisticRegression` is a second logistic Newton/IRLS fitter. `StatisticsHelper.FitLogisticRegressionIrls` (R `glm.fit` port, F57) reaches the same MLE at lambda = 0.
   Reuse requires adding a ridge option to the shared fitter (additive, `StatisticsHelper` is shared): then delete the private fitter. Not bit-identical in start values / stop rule: re-lock B13 expectations.

## To the orchestrator (docs/roll-ups not owned by B11) — only the `.github` / `.claude` part is left (B11 may not write there)
Done by B11 (owner-authorised "do everything that remains", 2026-12-21): tool counts in `README.md` (483 -> 621), `docs/mcp/README.md` (header 621; Annotation 131, Alignment 79, Chromosome 69, MolTools 59 from the generator's count of `docs/mcp/tools/*`), `docs/mcp/MCP_STATUS.md` (header and roll-up 621; ledger rows added for `abyss_contiguity_stats`, `abyss_distance_est`, `find_pattern_occurrences`, `find_sites_custom_enzyme`, `restriction_digest_custom_enzyme`), `scripts/skills/gen-catalog.py` `EXPECTED_COUNTS` (alignment 79, annotation 131, total 621); `gen-catalog.py` run: 621 tools, `.claude/skills/*/_generated/*` and `docs/skills/_generated/*` already fresh (no diff). `wiki/concepts/promoter-detection.md` was already rewritten for the paired sigma70 scan (F7/F48); its `source_commit` is refreshed with the wiki pass.
4. LEFT for the owner of `.github` (paste as given). `.github/skills/bio-annotation/reference/tool-map.md:194` replace the `maxent_score` row by:
   `| `maxent_score` | A | MaxEntScan score5/score3 (bit-exact vs maxentpy; F19/F21) | `SpliceSitePredictor.CalculateMaxEntScore` |`
   Same file, add rows (section 1 after `coding_potential`, section 5 after `find_tandem_repeats`'s table, section 8 after `find_branch_points`):
   - `| `fickett_score` | A | Fickett TESTCODE coding statistic (whole sequence) | `GenomeAnnotator.CalculateFickettScore` |`
   - `| `fickett_scan` | A | Windowed Fickett TESTCODE (EMBOSS tcode) | `GenomeAnnotator.ScanFickettScore` |`
   - `| `cpat_coding_probability` | A | CPAT logistic coding probability (built-in human / mouse / fly models or user model) | `GenomeAnnotator.PredictCodingProbability`, `GenomeAnnotator.PredictBestCodingOrf` |`
   - `| `cpat_train` | A | Train a CPAT model from caller-supplied sequences | `GenomeAnnotator.CpatModel.Train` |`
   - `| `pooled_rscu` | A | Pooled relative synonymous codon usage over many CDSs | `GenomeAnnotator.GetCodonUsage` |`
   - `| `classify_repeat` | A | Classify a repeat against a library, both strands (RepeatMasker convention) | `GenomeAnnotator.ClassifyRepeat` |`
   - `| `annotate_repeats_with_library` | A | Annotate repeats against a user-supplied Dfam-RepeatMasker.lib / Dfam EMBL (nothing bundled) | `RepeatLibraryAnnotator.AnnotateRepeats` |`
   - `| `find_acceptor_branch_point` | A | Best branch point upstream of an acceptor AG (human yUnAy) | `SpliceSitePredictor.FindAcceptorBranchPoint` |`
   U12 text in tool-map.md / SKILL.md: replace any "consensus match" wording by "IAOD-trained U12-vs-U2 log-likelihood model (F63; defaults donor > 7.0, branch > 0.75 bits)".
5. LEFT for the owner of `.github` / `.claude`: run `python3 scripts/skills/sync-github-skills.py` after item 4 (it writes under `.github` and `.claude`, so B11 did not run it). `gen-catalog.py` itself is up to date.

## To the owner (decisions only the owner can make; not defects, not blocked by another batch)
6. Licence (RESOLVED 2026-12-21 by clean-room models, owner decision): Prodigal `-p meta` and CPAT's prebuilt Human tables are no longer needed. B11 F66 ships `CpatModel.BuiltIn("human")` (trained by the library on GENCODE v50; held-out AUC 0.9849 vs CPAT 0.9851, cutoff 0.38966 derived from our data) and B11 F67 ships `StartSelection.Metagenomic` / `PredictGenesMetagenomic` with 49 models trained on RefSeq genomes (held-out stop-match F1 0.9459 vs `prodigal -p meta` 0.9426, start+stop 0.8519 vs 0.8398); the GPL tables/code are used only as test oracles, never copied. No satellite library was needed (`B11-gpl-satellite-handoff.md` was not written). Dfam DECIDED (B11 F69, owner decision 2026-12-21): not embedded (too large); the user passes the path of a local `Dfam-RepeatMasker.lib` / Dfam EMBL and `RepeatLibraryAnnotator` / MCP `annotate_repeats_with_library` annotate against it (nothing downloaded by library code; measured against blastn, a Smith-Waterman oracle and, since F73 (2026-12-22), real RepeatMasker 4.1.9: precision 99 %, recall 83-84 % of RepeatMasker's masked bases, not equivalent; owner can re-run it with the Docker image in `tools/repeatmasker-oracle/`, image build not verified here, no Docker daemon). Still open for the owner: RepeatMasker's own matrices (OSL-2.1 data, scope), (CPAT mouse and fly models: shipped by F68 with the same pipeline, held-out AUC 0.9849 vs 0.9850 and 0.9895 vs 0.9864; zebrafish measured, AUC 0.9449 vs 0.9549, outside the 0.01 criterion, not shipped).
   Same class as the B13 licence request.
7. DECIDED (owner, 2026-12-24): keep the default `Balanced`; `Strict` remains available through the preset and the explicit thresholds. U12 operating point (F63): default donor > 7.0 and branch > 0.75 bits is the cross-validation point (sensitivity 94.0%, 2 FP / 30,000). Raw donor×acceptor scans keep decoys (HBB: 12 pairs);
   the stricter donor > 9 / branch > 6 setting gives 78.9% sensitivity. Choose default or leave as is (the thresholds are already caller-overridable).

## Update 2026-12-22 (B10, B15: leftover re-check; informational, no action needed)
- B10: `ProteinProfileHmmFuzzTests.AllUnknownResiduesQuery_NeutralFiniteScore_NoNaN` passes on the current branch head; the earlier failure (expected -32.27239, got -29.48738 for all-'O') predates your F1388/F1389 test update ('O'->K, 'U'->C per Easel create_amino and hmmsearch 3.4). Nothing to fix. Please drop the earlier note.
- MolTools owner: `SiteOfTheLongestPermittedLength_96000nt_FinishesQuickly` is load noise only (96 000 nt about 1.2-1.4 s isolated, linear scaling 24k/48k/96k/192k = 0.4/0.63/1.3/2.7 s). The 5 s limit can stay.
