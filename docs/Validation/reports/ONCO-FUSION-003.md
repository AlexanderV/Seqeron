# Validation Report: ONCO-FUSION-003 — Fusion Breakpoint Analysis (reading-frame consequence + fusion protein prediction)

- **Validated:** 2026-06-16   **Area:** Oncology
- **Canonical method(s):** `OncologyAnalyzer.AnalyzeBreakpoint(FusionBreakpoint)`, `OncologyAnalyzer.PredictFusionProtein(FusionBreakpoint, (string,string))`; reuses `IsInFrame` (ONCO-FUSION-001).
- **Stage A verdict:** PASS-WITH-NOTES
- **Stage B verdict:** PASS-WITH-NOTES
- **End-state:** ✅ CLEAN (defects found were fully fixed this session)
- **Current state:** the section "Rounds 2 to 5 of the B23 review" at the end. The text in between has the verdicts and line numbers of 2026-06-16.

## Stage A — Description

### Sources opened & what they confirm (retrieved this session)
- **Arriba output spec** (https://github.com/suhrig/arriba/wiki/05-Output-files, WebFetch 2026-06-16): `reading_frame ∈ {in-frame, out-of-frame, stop-codon, .}`, and it "states whether the gene at the 3' end of the fusion is fused in-frame or out-of-frame" — i.e. the call is about the **3' gene's reading frame**. `site1/site2 ∈ {5'UTR, 3'UTR, UTR, CDS, exon, intron, intergenic}`. Confirms the repo's `BreakpointSite` enum, `BreakpointFrameStatus` enum, and `NotPredicted` (= `.`) semantics.
- **AGFusion model.py** (https://raw.githubusercontent.com/murphycj/AGFusion/master/agfusion/model.py, WebFetch 2026-06-16): verbatim — `cds_5prime = transcript1.coding_sequence[0:junction5]`; `cds_3prime = transcript2.coding_sequence[junction3:]`; `seq = cds_5prime + cds_3prime`; frame rule `if len5%3==0 and len3%3==0: in-frame elif round(frac5+frac3,2)==1.0: in-frame (with mutation) else: out-of-frame`; out-of-frame trims `cds[0:3*(len//3)]` before `translate()`; both paths truncate at `protein_seq[0:find("*")]`. Confirmed that `junction3` is the **coding-base offset** where the 3' suffix begins (computed by `_fetch_transcript_cds`), and the frame test uses `len(cds_3prime)%3`.
- **Codon table** (https://en.wikipedia.org/wiki/DNA_and_RNA_codon_tables, WebFetch 2026-06-16): ATG→M, AAA→K, GAT→D, GGT→G, AAG→K; TAA/TAG/TGA are stop. All hand-computed peptides confirmed.
- **In-frame definition** (search + Wikipedia "Reading frame"): in-frame fusion = downstream ORF joined so the reading frame is preserved and the 3' protein domains (e.g. kinase domain) are produced intact.

### Formula check
- Site classification (Arriba): correct.
- Frame rule: repo uses `(fivePrimeCodingBases − threePrimeStartPhase) mod 3 == 0` (Genomics England exon-phase rule, ONCO-FUSION-001). This is the **Arriba two-way** model — "is the 3' gene read in its native frame" — which is the correct functional notion of in-frame. Verified hand-derivation: 5' contributes `b` bases (chimeric phase `b mod 3`); 3' suffix's first base is at native phase `p`; native-frame reading requires `b ≡ p (mod 3)`. Matches `IsInFrame`.
- Protein prediction: chimeric = 5' prefix ++ 3' suffix, translate, truncate at first stop, trim to whole codons — matches AGFusion exactly.

### Independent cross-check (numbers)
Python recomputation of the worked vectors vs both AGFusion's three-way rule and the repo's `IsInFrame`:

| Vector | chimeric | AGFusion(len5,len3) | repo IsInFrame(b,p) | peptide |
|--------|----------|---------------------|---------------------|---------|
| M8 `ATGAAA`+`GATGGT` (b6,p0) | `ATGAAAGATGGT` | in-frame | InFrame | MKDG |
| M9 `ATGAAA`+`GATTAAGGT` (b6,p0) | `ATGAAAGATTAAGGT` | in-frame | InFrame | MKD (stop at TAA) |
| M10 `ATGA`+`AAGGT` (b4,p0) | `ATGAAAGGT` | **in-frame (with mutation)** | **OutOfFrame** | MKG |
| M11 `ATGAA`+`GATGGT` (b5,p0) | `ATGAAGATGGT` | out-of-frame | OutOfFrame | MKM (trim to 9) |

### Findings / divergences (Stage A)
- **DEFECT-A1 (fixed):** the Evidence dataset table (line 107) and TestSpec M10 row labelled the M10 vector (`ATGA`+`AAGGT`, phase 0) as **in-frame**, citing AGFusion's "in-frame (with mutation)" complement rule (`4%3=1, 5%3=2; 1+2=3`). But the implementation models the **Arriba two-way** in/out call (3' gene native frame), under which `(4−0)%3=1 ≠ 0` → **out-of-frame**, which is the biologically correct functional call (the 3' gene is read frameshifted, so its domains are not preserved). The Evidence conflated AGFusion's *three-way ORF-continuity* class with the repo's *two-way 3'-gene-frame* model. Corrected the Evidence table, added a MODEL note explaining the Arriba-vs-AGFusion distinction, and fixed the TestSpec M10 row (+ added M10b for the genuine in-frame mid-codon case).

The underlying biology/maths is correct; only the M10 narrative label was wrong → PASS-WITH-NOTES.

## Stage B — Implementation

### Code path reviewed
`OncologyAnalyzer.cs` lines 3464–3480 (`IsInFrame`), 3785–3804 (`AnalyzeBreakpoint`), 3832–3890 (`PredictFusionProtein`), 3676–3766 (enums/records).

### Formula realised correctly?
- `AnalyzeBreakpoint`: frame call only when both sites `Cds`, else `NotPredicted`; otherwise `IsInFrame` → In/OutOfFrame. Correct (Arriba `.`).
- `PredictFusionProtein`: `cds5 = fivePrimeCds[0:junction5]`, `cds3 = threePrimeCds[junction3:]`, concat, translate via validated `GeneticCode.Standard`, break at first stop (`HasPrematureStop`), trim to whole codons (`translatableLength = len − len%3`). Matches AGFusion. All hand-computed peptides (MKDG, MKD, MKG, MKM, MK) reproduced.
- Validation: negative/over-range offsets → `ArgumentOutOfRangeException`; null CDS → `ArgumentNullException`; phase outside {0,1,2} → `ArgumentOutOfRangeException` (via `IsInFrame`).

### Variant/delegate consistency
`AnalyzeBreakpoint` and `PredictFusionProtein` both route the frame call through `IsInFrame`; consistent.

### Test quality audit (HARD gate)
- **DEFECT-B1 (fixed):** test `PredictFusionProtein_MidCodonJunction_InFramePeptide` (M10) was **green-washed** — its name and comment claimed "in-frame (1+2 complement)" but it deliberately **omitted the `Effect` assertion**, the one load-bearing claim, precisely because asserting `InFrame` would fail (impl returns `OutOfFrame`) and asserting `OutOfFrame` would contradict its own narrative. A test that dodges the disputed assertion to stay green is a defect. **Fix:** renamed to `PredictFusionProtein_MidCodonJunctionPhaseMismatch_OutOfFrame`, now asserts `Effect == OutOfFrame` with sourced reasoning; added a new honest in-frame mid-codon case `PredictFusionProtein_MidCodonJunctionPhaseMatch_InFrame` (b4, p1, suffix `AAGGT` from `TAAGGT`, `(4−1)%3=0` → InFrame, MKG) so the in-frame-with-non-zero-phase protein path is covered without weakening anything.
- Other tests assert exact sourced values (peptides, enum values, exceptions); cover both methods, all four `BreakpointFrameStatus` outcomes (InFrame/OutOfFrame/NotPredicted via AnalyzeBreakpoint; premature-stop flag via PredictFusionProtein), phases 0/1/2, premature stop, empty 3' suffix, null/out-of-range/invalid-phase. No tolerances, no skips, no inequality-where-exact.
- **Honest green:** full unfiltered suite `Failed: 0, Passed: 6649`; `dotnet build` 0 errors (4 pre-existing warnings in unrelated files, none in changed files).

### Findings / defects
Both defects (A1 narrative, B1 green-washed test) were completely fixed this session. The algorithm code was already correct (Arriba model); no code change was needed — the fixes were to the wrong narrative and the dodging test.

## Verdict & follow-ups
- **Stage A:** PASS-WITH-NOTES (M10 label corrected; Arriba-vs-AGFusion model documented).
- **Stage B:** PASS-WITH-NOTES (green-washed M10 test fixed; in-frame mid-codon coverage added).
- **End-state:** ✅ CLEAN — algorithm fully functional; all defects fixed; full suite green.
- **Test-quality gate:** PASS (after fix). One green-washed test found and corrected; coverage extended; full unfiltered suite green.

## Round-1 audit update (2026-12, B23 F19-F21 + WP5 A1-12/A1-13)
The statements above ("frame call only when both sites are Cds", "otherwise NotPredicted", "no code change was needed") are superseded:
- F19: a frame is predicted through intron/exon/5'UTR 3' sites; 5' 3'UTR = stop-codon; 3'UTR 3' = out-of-frame (shared `ClassifyJunctionFrame`).
- F20: `PredictFusionProtein` phase = offset mod 3; `StopCodon` effect; `InFrameWithMutation`.
- F21: AGFusion no-stop `[0:-1]` slice deviation documented.
- WP5 (executed Arriba): extra rules - < 3 upstream coding bases → out-of-frame; non-CDS 5' without coding base → `.`; retained 5' stop codon → stop-codon (`FivePrimeStopCodonRetained`); < 3 retained 3' coding bases → out-of-frame (`ThreePrimeCodingBases`); intergenic 3' gene retained → phase rule. 98.6 % of the executed vectors reproduced, the rest sequence dependent (peptide path). Biopython cross-check of `IsInFrame`/`PredictFusionProtein`: identical on 150 random CDS pairs.

## Rounds 2 to 5 of the B23 review (2026-12-24 to 2026-12-26)

Finding numbers refer to `docs/Validation/review-2026-09/B23.md`, which has the numbers of cases and mutants of every package.

| Added or corrected | Findings | Evidence: executed originals against the library |
|---|---|---|
| `BuildFusionGeneAnnotation` and `ResolveFusionTranscripts`: sites, coding bases, phase and CDS from gene models instead of numbers of the caller | F61–F65 (WP13) | Compiled Arriba: 17 000 reported and 112 325 comparable isoform pairs, EML4/ALK of Ensembl 116 with 44 138 pairs, 0 differences; AGFusion 1.5.0: location classes and coding potential of 33 565 + 127 916 pairs equal |
| `LoadProteinDomains`, `GetRetainedProteinDomains`, `AnnotateRetainedProteinDomains` | F66 (WP13), F100 (WP25), F155 (WP30) | 170 Pfam entries of 14 genes, 3 000 pairs of breakpoints; by the predicted strand in 3 300 whole runs, 0 differences |
| Transcript bounds and exons of the gene itself when genes share a transcript identifier; unknown bases keep the frame | F90 (WP17), F94, F95 (WP19) | Values of the original functions; both fail on the library of before |
| Transcribed strand of each breakpoint, 3' isoform without a 5' isoform | F128, F129 (WP26) | 120 000 fusions with given strands, 0 differences in sites, isoforms, frame and domains |
| `HasPrematureStop` does not count the stop codon at the end of the CDS; removal of transcripts above 3 Mb | F140, F143 (WP28) | Whole runs of WP28 for F140; F143 is a correction of the definition |
| Exons that repeat or overlap, whole transcript identifiers | F152, F153, F156 (WP30) | 460 irregular annotations, 1 779 983 values, 0 differences |
| cDNA of the fusion transcript (`FusionCdna`), which AGFusion writes for every pair of isoforms | F174 (WP33) | AGFusion 1.5.0: 186 426 pairs of isoforms, 165 645 of them with both breakpoints inside the transcripts, all equal but for the junction base below |
| `ResolveFusionTranscripts` and `GetRetainedProteinDomains` for the events and rows of `RunArriba`; 0-based or 1-based stated for every position | F186–F189 (WP35) | Whole runs of Arriba: sites and senses in 1 370 lines, isoforms in 1 217 and domains in 809 without a difference; AGFusion 1.5.0 on the same lines: 3 617 cDNAs equal but for the junction base below |
| Translation up to the last base of the 3' isoform; an `IndexedFasta` as reference (unknown contig, contig that ends within the first codon) | F195, F196 (WP37) | Compiled Arriba with the corrected driver: site, frame and peptide of 190 492 isoform pairs with transcribed 3' bases and the reported isoforms, frames and domains of 39 000 events are equal; before, 10 225 pairs and 109 events differed. Whole runs of Arriba, 32 615 lines: 0 of the 221 comparable peptides differ (18 before) |

- Documented deviations (`Fusion_Breakpoint_Analysis.md` 5.3): AGFusion cuts the last residue of a protein without stop codon (F21) and drops the base at the junction when it is the outer base of a segment, in the CDS (F64) and in the cDNA (F174); where filters discarded split reads, `ResolveFusionTranscripts` differs from the output file, which `GetArribaOutputRows` gives (F128).
- Without a reference sequence the frame comes from the annotation alone and differed from Arriba in 237 of 12 297 pairs of EML4–ALK.
- **Verdict after round 5:** Stage A ✅, Stage B ✅ for the scope above.
