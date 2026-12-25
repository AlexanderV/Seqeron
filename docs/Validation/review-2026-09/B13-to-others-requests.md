# B13 → other owners: task list (cross-batch requests from the MiRNA batch)

Source: `B13.md` "Cross-batch dedup requests" and Leftovers. B13 edits only its own files (plus small caller switches in finished batches),
so everything below belongs to another owner and is written as a work package, not as a B13 limitation. Format follows
`B10-to-B09-requests.md` / `B11-to-others-requests.md`: apply under the normal rules of the owning batch (sourced, oracle-checked, tests,
targeted tier) and answer with a "Post-completion" line in that batch's report so B13 can drop the entry. State at writing:
branch `claude/stoic-maxwell-0olr2z`, 2026-12-15; line numbers are from that head (re-grep before editing).

Already done by B13 in finished batches (no action): B07 `NtthalDimer.ReverseString` and its two `PrimerDesigner.cs` callers → `SequenceExtensions.ReverseSequence`
(B07.md "Post-completion changes", targeted tier 1496/0). B12's windowed RNAplfold (F28) is consumed by B13 F50 (nothing left to do there).

## To B12 (RNA structure) — `Analysis/RnaSecondaryStructure*.cs`

1. **[DONE 2026-12-20: B12 F39 `CalculateWindowMfe`, consumed by B13 F51]** **Public all-window MFE read-out (performance, ~60×).** B13's default pre-miRNA detector `MiRnaAnalyzer.FindPreMiRnaHairpins` (`MiRnaAnalyzer.cs` ~2563,
   `FindPreMiRnaHairpinsByMfe` ~2772) folds every window of length `minLen..maxLen` starting at each position independently with
   `CalculateMfeStructure` (≈ 20 ms per 55–120-nt window; ~3000 windows ≈ 1 min for a 150-nt input even with PLINQ at `:2793`).
   The MFE of every window starting at `i` is a read-out of ONE O(W³) fill of the Zuker V/WM tables for `[i, i+Wmax)` (the tables of the shorter windows
   are sub-problems of the longer one; the exterior loop of window `[i,j]` is the only per-window part). Request: an additive public method, e.g.
   `CalculateMfeForWindows(string sequence, int minLength, int maxLength, int minLoopSize = 3, double temperature = 310.15)` returning for every start `i` and every
   length `L` the window's MFE and (on demand) structure, equal to `CalculateMfeStructure(sequence.Substring(i, L))` for every window.
   Acceptance: exact equality with the per-window canonical fold on ≥ 1000 random windows (incl. windows at both ends, N/T input) and ViennaRNA `RNA.fold` on the same
   windows within the existing RNA-STRUCT-001 tolerance; speed-up measured. B13 then replaces the per-window loop (and drops PLINQ, keeping `useConsecutiveScreen` as a
   documented option); B13 follow-up WP is prepared (see B13.md "Resume plan").
2. **[DONE 2026-12-20: B12 WP-I `CalculateLoopEnergy`, consumed by B13 F51]** **Public positional interior/bulge loop evaluator (removes the last duplicated logic in B13).** `MiRnaAnalyzer.DuplexLoopEnergy` (`MiRnaAnalyzer.cs:610`, used at `:576` and `:742`)
   evaluates a loop between two helix pairs of a two-strand duplex through the public char-based kernels (`CalculateInternalLoopEnergy`, `CalculateBulgeLoopEnergy`) and carries a
   4-line copy of the NNDB 1-nt-bulge state count (degeneracy: number of identical bases next to the bulged base) that `TurnerModel.InteriorTerm` (`RnaSecondaryStructure.cs:~1352`) also contains.
   Request: expose the state count (e.g. make `CalculateBulgeLoopEnergy`'s `numStates` optional: `null` = derive from the neighbouring bases, as the MFE recursion does) or a public
   `CalculateLoopEnergy(string seq, int i, int j, int p, int q)` positional evaluator. Acceptance: bit-identical to `InteriorTerm` on all loop shapes (1×0 … 6×6, special-C bulge, GGUC); B13 then deletes its copy
   (its tests `Fold_OneNtBulge_*`, `OneNtCBulge_*` pin the values: F31 / RL1).
3. **[CLOSED 2026-12-22: answered by B12 df404c71e, no action]** **(information, optional)** `CalculateWindowedUnpairedProbabilities` equals ViennaRNA's default-parameter `pfl_fold_up` only to max |Δp| 0.25 on 1228 random cases (median log10 0.05) because the library uses NNDB-precision
   Turner tables (B13 F50). Isolating the cause (default parameter-file rounding vs the 2015 Vienna version) would close the residual vs TargetScan's `_lunp`.

3b. **[DONE 2026-12-23: already fixed by `c6623eb9` (B12 audit iteration 3); MCP and new-overload cases added in `f2cf361c`. Found by B13 WP7 2026-12-22]** **`minLoopSize` overflow.** `RnaSecondaryStructure.CalculateMfeStructure("ACGU...", int.MaxValue)` throws `IndexOutOfRangeException`: the bounds `minLoopSize + 2` (early return, `CalculateMfe` / `CalculateMfeStructure`) and `minLoopSize + 1` (`HasPairablePositions`, DP loops) overflow (`ClampMinLoop` only clamps from below). Request: clamp from above too (e.g. to the sequence length; no pair is possible either way), and check `CalculateWindowMfe` and the RNA MCP tools that forward `minLoopSize`. B13 clamps before its own calls (F57), so nothing in B13 depends on it.
3c. **[DONE 2026-12-23: `517c4ccf`, `f2cf361c`, `6c6e9022` — update 2026-12-25: `Turner1999` now loads the bundled ViennaRNA `rna_turner1999.par` (ViennaRNA licence) and matches ViennaRNA 1999; see B12.md. Approved by the owner 2026-12-23; B13 F59 gap measurement: Se / Sp 82 / 80 % vs 93 / 98 % on the authors training sets, caused by the Turner-2004 ensemble]** **Turner 1999 mode of the free-energy / enthalpy model (`TurnerModel`, `Turner2004Parameters`, `RnaSecondaryStructure*.cs`).** The microPred features `dS`, `dS/L` (and the unported NEFE / Diff / zG ... features trained on ViennaRNA 1.6.4) were produced with Turner 1999 free energies and enthalpies. B13 ported dF exactly (1973/1973) and dS with the library's Turner 2004 model: Pearson 0.929 with the package dS, median relative difference 10 %, dS/L Pearson 0.39 (`MiRnaAnalyzer.CalculateMicroPredEntropy`). ViennaRNA 2.8 with `params_load_RNA_Turner1999()` reaches 0.985 on dS (still biased by -121 cal/(mol K): UNAfold's enthalpy tables differ) and reproduces the shipped RNAfold structure for 636/691 hairpins (energy of the shipped structure equal for 653/691).
    Needed only if a closer reproduction of the package is wanted: (a) a Turner 1999 parameter set (free energies from NNDB `rna_1999_*` pages, which list dG only; enthalpies are not on NNDB 1999 and the UNAfold *.DH tables are RPI academic-licence code/data and MUST NOT be used), (b) the 1999 loop rules (ViennaRNA's `rna_turner1999.par` model is the available reference) and (c) a model selector on `CalculateMfeStructure` / `CalculateFreeEnergy`. Estimated 3-5 days in B12's files; B13 will consume it by passing the model to `ComputeMicroPredStructureFeatures` / `ComputeMicroPredFeatures`. Acceptance oracle now available (F59): the authors' supplementary training table (`pre-miRNAs-21-features.xls`, `pseudo-hairpins-21-features.xls`, `other-ncRNAs-21-features.xls` on http://www.cs.ox.ac.uk/people/manohara.rukshan.batuwita/microPred.htm; Se / Sp 93.2 / 97.7 % through the bundled model, 82 / 80 % with the Turner 2004 library) and ViennaRNA 2.8 `params_load_RNA_Turner1999()` (reproduces dQ, Diversity, NEFE to 0.1-0.2 %). No action is needed for the current port. Second observation for B12 (found by F59, not changed): `CalculateFreeEnergy` of the ViennaRNA 2.8 MFE structure of `GCAUCCGGGUUGAGGUAGUAGGUUGUAUGGUUUAGAGUUACACCCUGGGAGUUAACUGUACAACCUUCUAGCUUUCCUUGGAGC` (`((.((((((..(((.(((.(((((((((((((..((.(..((...))..).))))))))))))))).))).)))..))))))))`) is -30.25 vs ViennaRNA -31.60 (1.35 kcal/mol; same-structure energy model difference, pair (42,46) P 0.07 vs 0.45).

## To B16 (Phylogenetics / PopGen) — `Phylogenetics/PhylogeneticAnalyzer.cs`

4. **[DONE 2026-12-21 by B13 itself in B16's file, B13 F52; B16.md "Post-completion changes"]** **`ParseNewick` rejects interior whitespace.** `PhylogeneticAnalyzer.cs:677` (`ParseNewick`, ~720 first-character check): `"(A:1, (B:2,C:3):1);"` throws `FormatException`; Biopython 1.88 (`Phylo.read(..., "newick")`)
   reads it (3 leaves) and the PHYLIP Newick format allows blanks between tokens and multi-line trees. All TargetScan tree files contain blanks/newlines, so callers must strip them first
   (B13 bundles single-line trees to avoid it). Acceptance: whitespace (space/tab/CR/LF) allowed between all tokens (not inside unquoted labels), quoted labels keep their blanks, trees from `Tree.generic.txt` /
   `Tree.bin_*.txt` of TargetScan 7 parse unchanged; tests for each rule + the Biopython oracle on 50 random trees. B13 follow-up: none (its bundled trees stay valid).

4b. **[DONE 2026-12-22 by B13 itself in B16's file, B13 F56; B16.md "Post-completion changes"] (found by B13 WP6)** **`ParseNewick` silently reads a malformed branch length as 0.** `PhylogeneticAnalyzer.ParseNumber` returns 0 when `double.TryParse` fails, so `"(A:1.2.3,B:e);"` and `"(A:,B);"` parse with both lengths 0 instead of failing. Acceptance: a `:` followed by a non-number throws `FormatException` (check what existing B16 tests expect for an empty length first).

## To B15 (Disorder / Epigenetics) — DONE 2026-12-21 (B15.md Post-completion) — `Analysis/DisorderPredictor.cs`

5. **[DONE by B13 in the owning file, verified 2026-12-23]** `DisorderPredictor.cs:794` private `Reverse(string)` is a copy of the canonical `SequenceExtensions.ReverseSequence` (Core, public, null-guarded; added by B13 as the shared reverse).
   Caller switch, no behaviour change; run the DISORDER targeted tier.

## To B26 (Oncology neoantigen / MHC) — items 6 DONE 2026-12-21 (B26.md Post-completion), item 7 DECIDED 2026-12-21: keep (B26.md) — `Oncology/MhcflurryAffinityPredictor.cs`, `Oncology/ImmuneAnalyzer.cs`

6. **[DONE by B13 in the owning file, verified 2026-12-23]** `MhcflurryAffinityPredictor.cs:484` private `Sigmoid(double)` equals the new canonical `StatisticsHelper.Sigmoid` (Infrastructure, additive, tested against scipy `expit`). Caller switch, bit-identical for all x.
7. `ImmuneAnalyzer.SolveLinearSystem` (`:1466`, Gaussian elimination, general matrix) vs the new canonical `StatisticsHelper.SolveSymmetricPositiveDefinite` (Cholesky, SPD only, throws/NaN for non-SPD):
   adoption only if the NNLS normal equations are SPD for every caller and a singular system is acceptable to fail loudly — a behaviour decision for B26; leave as is if not.

## To the orchestrator — items 8–10 and 12 DONE 2026-12-21 (owner approval, commit e2e32fa3b); item 11 (wiki re-ingest) DONE (f208c18b9; re-ingested again in WP4 2026-12-22)

8. **Apply `B13-orchestrator-handoff.patch`** (verified: `git apply --check` clean; with it applied `LimitationPolicy*` + MiRna context++ tests 115/0): retires the stale `MIRNA-CLEAVAGE-001` entry of
   `Core/LimitationPolicy.cs` (the 3p span is now taken on the opposite arm of the fold, F27; the method no longer calls `LimitationPolicy.Enforce`), rewrites the `MIRNA-TARGET-001` text (TA/SPS/SA are computed;
   only PCT evidence and ORF sequence can still be omitted), updates `LimitationPolicy_Strict_Tests` (id list, "Nine" → "Eight") and `docs/Validation/LIMITATIONS.md` (rows + the Permissive list).
9. **Regenerate catalogs:** `python3 scripts/skills/gen-catalog.py` and `python3 scripts/skills/sync-github-skills.py` for the 26 new and 4 changed Annotation MCP tools
   (`B13.md` "Cross-batch dedup requests" lists the names; `find_pre_mirna_hairpins`, `find_mirna_target_sites`, `generate_seed_variants`, `site_accessibility` changed contracts) and `docs/skills/_generated/*`.
   The `.claude/skills` copies must stay byte-identical to the `.github` mirrors, so the following text edits go through the orchestrator's sync:
   `seqeron-mirna/SKILL.md` (~101, 111–118), `reference/pipelines.md` (~58–62 PCT sigmoid "caller-supplied", ~77 `includeWobble` "reserved", ~111 "simplified consecutive-pairing, bulges not detected"),
   `reference/tool-map.md` (~36 `includeWobble`, ~38/42/57/59), `bio-rigor/reference/envelope.md:39`, `seqeron-rna-structure/SKILL.md` (mentions the pre-miRNA tool), `wiki/sources/limitations.md:54`.
10. **ALGORITHMS_CHECKLIST_V2.md rows (orchestrator-only file):** `ScoreTargetSite(site)` (~5143) no longer exists (site `Score` is the TargetScan 5.0 context score, F37); MIRNA-CLEAVAGE-001 row (~5799)
    "3p linear-geometry approximation" is obsolete (F27–F30); the "[ ] Supplementary pairing" row (~1832): `TargetSiteType.Supplementary` was removed (F45), 3′-supplementary pairing is a Grimson/TargetScan context term (ported, F37);
    `REVIEW_PROVENANCE.md:144-149` still shows 6 B13 units as not reviewed.
11. **[CLOSED: wiki re-ingest done f208c18b9]** **Wiki re-ingest** (stale pages whose `sources:` changed): `wiki/concepts/pre-mirna-hairpin-detection.md`, `wiki/concepts/mirna-target-site-prediction.md`, `wiki/sources/mirna-*-evidence.md`, `wiki/sources/mirna-*-report.md`
    (AGENTS.md staleness rule).
12. **Owner decision:** licence of bundled model/parameter data — Triplet-SVM (Xue 2005; package and mirror state no licence) and MiPred (Jiang 2007; none stated): only numeric parameters are bundled, headers carry source URL + SHA-256;
    TargetScan tables are free for research with citation (cited). Veto = delete `MiRnaAnalyzer.TripletSvmModel.cs` / `MiRnaAnalyzer.MiPredModel.cs` and the two classifiers' MCP tools.
