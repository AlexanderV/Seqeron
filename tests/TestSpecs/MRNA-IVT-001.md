# Test Specification: MRNA-IVT-001

**Test Unit ID:** MRNA-IVT-001
**Area:** MolTools (mRNA construct design)
**Algorithm:** In-vitro-transcription template design — T7 promoter placement, premature-termination signals, linearisation-site selection
**Status:** ☐ In Progress (phases U1-U3: sources, oracle, spec; no code yet)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use.

---

## 1. Evidence Summary

Evidence file: `docs/Evidence/MRNA-IVT-001-Evidence.md` (evidence points are cited below as `Ev-<source>#<point>`).
Oracle: `tools/review/oracles/B32/mrna_ivt_template_oracle.py` -> `TestData/Biopython/mrna_ivt_template_oracle.jsonl.gz` (Biopython 1.89 `Bio.Restriction`, ViennaRNA 2.8.0, RefSeq NC_001604.1), loaded through `Helpers/OracleData`. The embedded-resource line must be added to `Seqeron.Genomics.Tests.csproj` in phase U4.

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | RefSeq NC_001604.1 phage T7 genome (cites Dunn & Studier 1983 J Mol Biol 166:477) | 1 | https://www.ncbi.nlm.nih.gov/nuccore/NC_001604.1 | 2026-12-23 |
| 2 | Macdonald, Zhou, McAllister 1993 J Mol Biol 232:1030 (abstract) | 1 | https://doi.org/10.1006/jmbi.1993.1458 | 2026-12-23 |
| 3 | Macdonald, Durbin, Dunn, McAllister 1994 J Mol Biol 238 (abstract) | 1 | https://doi.org/10.1006/jmbi.1994.1277 | 2026-12-23 |
| 4 | Cazenave & Uhlenbeck 1994 PNAS 91:6972 | 1 | https://doi.org/10.1073/pnas.91.15.6972 | 2026-12-23 |
| 5 | Nacheva & Berzal-Herranz 2003 Eur J Biochem 270 | 1 | https://doi.org/10.1046/j.1432-1033.2003.03510.x | 2026-12-23 |
| 6 | Gholamalipour et al. 2018 NAR 46:9253 | 1 | https://doi.org/10.1093/nar/gky896 | 2026-12-23 |
| 7 | Mu, Greenwald, Ahmad, Hur 2018 NAR 46:5239 | 1 | https://doi.org/10.1093/nar/gky177 | 2026-12-23 |
| 8 | Milligan et al. 1987 NAR 15:8783 (abstract) | 1 | https://doi.org/10.1093/nar/15.21.8783 | 2026-12-23 |
| 9 | NEB RNA Synthesis Brochure | 2 | https://www.neb.com/en/-/media/nebus/files/brochures/rna_synthesis_brochure.pdf | 2026-12-23 |
| 10 | Grier et al. 2016 Mol Ther Nucleic Acids 5:e306 | 1 | https://doi.org/10.1038/mtna.2016.21 | 2026-12-23 |
| 11 | Repo `rebase_enzymes.tsv` (REBASE via Biopython 1.88) / Biopython 1.89 Bio.Restriction | 3 | `src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/Resources/rebase_enzymes.tsv`; https://biopython.org | 2026-12-23 |

### 1.2 Key Evidence Points

1. The T7 promoter consensus spans -17..+6 (23 bp), +1 is the first RNA nucleotide — RefSeq record (src 1). The 18-nt core `TAATACGACTCACTATAG` (-17..+1) ends in the +1 G; the 23-mer `TAATACGACTCACTATAGGGAGA` equals phi6.5, phi9, phi10, phi13, phi17, phiOR and the column-wise majority of all 17 annotated promoters (oracle).
2. Premature termination needs a stable stem-loop followed by a run of U (Tφ: stem + six U + terminal G); a stem-loop without U-tract does not terminate; U-rich runs terminate inefficiently, A- or C-rich do not; an interrupted six-U run `UUUUCUUG` terminates without a stem-loop (src 2, 3).
3. A run-off RNA with 3'-end self-complementarity is extended by RNA-templated synthesis, even through marginally stable primed templates; one template nucleotide can change the outcome (src 4, 5, 6).
4. dsRNA by-product arises at the duplexed template end; restriction digestion increases it, a 3' overhang (KpnI) most (src 7). NEB: linearise with an enzyme giving blunt or 5' overhang; Type IIS (BspQI, SapI) gives no extra 3' nucleotides; put a BspQI site immediately after the poly(A) (src 9); the terminal site must be unique (src 10).
5. Run-off geometry: run-off end = top cut - ovhg (Biopython convention) — Evidence "Derivation" (hand computation, confirmed by oracle).

### 1.3 Documented Corner Cases

- Run-off 3' heterogeneity of ±1 nt cannot be designed away (src 8).
- A site inside the insert or inside the poly(A) truncates the transcript (src 9, 10).
- A site close to the end of the molecule is found only in circular mode (Biopython linear drop rule; oracle T8 BsaI).

### 1.4 Known Failure Modes / Pitfalls

1. A-tract, C-tract: not termination signals (src 2).
2. dA-tract in the template: EC slippage changes the U count (src 2) — advisory only.
3. Forward-oriented BspQI/SapI site right after the poly(A) adds 11 non-poly(A) bases (oracle T3); the site must be in reverse orientation with one spacer base (oracle T1).

---

## 2. Canonical Methods Under Test (proposed API, file `MolTools/MrnaIvtTemplate.cs`, namespace `Seqeron.Genomics.MolTools`)

All summaries state "research-grade, alpha, not for clinical or diagnostic use". Sequences are DNA strings (top / coding strand of the template, 5'->3', A/C/G/T, case-insensitive); coordinates are 0-based on that strand.

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `const string T7PromoterCore = "TAATACGACTCACTATAG"`, `T7PromoterConsensus = "TAATACGACTCACTATAGGGAGA"`, `const int T7PromoterPlusOneOffset = 17` | MrnaIvtTemplate | Canonical | constants with XML-doc citations (src 1) |
| `IReadOnlyList<T7PromoterHit> FindT7PromoterCores(string template, int maxMismatches = 0)` (additive; 17-nt upstream part `T7PromoterUpstream`, +1 = G or A recorded in `T7PromoterHit.PlusOneBase`, mismatches 0..17 counted in -17..-1) | MrnaIvtTemplate | Canonical | used by `AnalyzeTemplate` and the circular `AssessLinearization` |
| `IReadOnlyList<T7PromoterHit> FindT7Promoters(string template, int maxMismatches = 0)`; `record T7PromoterHit(int Start, int TranscriptionStart, bool IsForwardStrand, string Matched, int Mismatches)` | MrnaIvtTemplate | Canonical | matches the 18-nt core on both strands; for the reverse strand `Start` is the forward-strand index of the first base of the reverse-complement core and `TranscriptionStart` the forward-strand index of its +1 (so the transcript runs towards lower indices) |
| `IReadOnlyList<IvtTerminationSignal> FindTerminationSignals(string transcribedStrand, IvtTerminationOptions? options = null)`; `enum IvtTerminationKind { StemLoopUTract, InterruptedUTract, UracilRun }`; `record IvtTerminationSignal(IvtTerminationKind Kind, int Start, int End, double? StemFreeEnergy)` | MrnaIvtTemplate | Canonical | stem-loop via `RnaSecondaryStructure` (canonical, not re-implemented); `IvtTerminationOptions(MinUracilRun = 6, MinStemPairs, MaxStemEnergy, MaxGapToUTract)` — thresholds ASSUMPTIONS A1-A3, exposed as parameters |
| `LinearizationAssessment AssessLinearization(string plasmid, int polyAEnd, string enzymeName, bool circular = true)`; `enum LinearizationStatus { Eligible, NoSite, MultipleSites, SiteInsideTranscript, TruncatesPolyA }`; `record LinearizationAssessment(string Enzyme, LinearizationStatus Status, int SiteCount, int? RunOffEnd, int? ExtraBases, OverhangType Overhang, bool IsTypeIIS, bool Dsrna3PrimeOverhangRisk)` | MrnaIvtTemplate | Canonical | site finding delegates to `RestrictionAnalyzer.FindSites` (never re-implemented); run-off end = reverse-strand cut of the site that is left of the cut (see Evidence derivation) |
| `IReadOnlyList<LinearizationAssessment> FindLinearizationSites(string plasmid, int polyAEnd, bool circular = true, IEnumerable<string>? enzymeNames = null)` | MrnaIvtTemplate | Canonical | default panel = `RestrictionAnalyzer.RebaseEnzymes`; returns Eligible ones ordered by ExtraBases = 0 first, then blunt/5' before 3' overhang, then name (ASSUMPTION A5) |
| `int ThreePrimeSelfComplementarityStem(string transcript, int window = 20)` | MrnaIvtTemplate | Canonical (advisory) | longest 3'-terminal stem that can pair inside the 3' window; ASSUMPTION A4 |
| `IvtTemplateReport AnalyzeTemplate(string plasmid, int polyAEnd, bool circular = true)` | MrnaIvtTemplate | Delegate | aggregates the four results above; no logic of its own beyond composition |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | `T7PromoterCore` has length 18, equals `T7PromoterConsensus[..18]`, and its last base is G at offset `T7PromoterPlusOneOffset` (= 17) | Yes | RefSeq record, oracle meta |
| INV-8 | `FindT7PromoterCores` hits satisfy `TranscriptionStart = Start + 17` (forward), `PlusOneBase` in {G, A}, `Mismatches` = differences in -17..-1 to `T7PromoterUpstream` (= `T7PromoterCore[..17]`); for every template of the oracle it equals `FindT7Promoters` | Yes | RefSeq NC_001604.1 (+1 = G in 15, A in 2 of 17); TriLink CleanCap AG insert; Imburgio 2000 |
| INV-2 | Every promoter hit satisfies `TranscriptionStart = Start + 17` (forward strand) and `Matched` has ≤ `maxMismatches` differences to the core | Yes | RefSeq convention |
| INV-3 | The site list used by the design equals Biopython `Enzyme.search` for the same enzyme (linear and circular) | Yes | oracle `sites` |
| INV-4 | `RunOffEnd = (top cut count) - ovhg`; `ExtraBases = RunOffEnd - polyAEnd`; `Status = Eligible` iff exactly one site (circular), site outside the transcript and `ExtraBases >= 0` | Yes | Evidence derivation; NEB, Grier |
| INV-5 | Reverse-complementing the whole plasmid (and mapping `polyAEnd`) leaves the set of eligible enzymes and their `ExtraBases` unchanged | Yes | strand symmetry of double-stranded DNA |
| INV-6 | Poly(A) (A-run) and C-run never produce a termination signal | Yes | Macdonald 1993 |
| INV-7 | Output is deterministic and ordered | Yes | definition |

---

## 4. Test Cases

Oracle row names refer to `mrna_ivt_template_oracle.jsonl.gz` (`kind` in brackets). `Ev:` cites the Evidence file.

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Promoter constants | `T7PromoterCore`, `T7PromoterConsensus` equal oracle `meta.core_18mer` / `consensus_m17_p6`; core ends in G at offset 17 | equal; INV-1 | Ev-RefSeq#1,#3 (oracle meta) |
| M2 | Promoter found in each oracle template | each of the 8 `restriction_template` rows | one hit, `Start` 0, `TranscriptionStart` 17, forward strand, 0 mismatches, base at +1 = G | Ev-RefSeq#2 (+1 is first RNA nt) |
| M3 | RefSeq promoter windows, exact | 17 `t7_promoter_refseq` windows searched with core | exactly 7 hit at 0 mismatches (phi1.1B, 6.5, 9, 10, 13, 17, OR); 12 with ≤ 1 mismatch (phi1.1A, 1.3, 1.5, 1.6, 4.3 added); 14 with ≤ 2 | oracle t7_promoter_refseq (count from the script output) |
| M4 | Promoter on the reverse strand | reverse complement of a template | hit with `IsForwardStrand = false`, `TranscriptionStart` = forward index of the complement of +1 | double-strand symmetry; Ev-RefSeq#1 |
| M5 | Tφ terminator flagged | oracle `tphi_refseq.window50` | one `StemLoopUTract` signal whose end is the terminal G / U-run [43,49); stem free energy ≤ the oracle MFE tolerance (-22.8, ViennaRNA; C# Turner energy compared with tolerance 3 kcal/mol stated, since two implementations differ) | Ev-Macdonald1994#1; oracle |
| M6 | Stem-loop without U-tract not flagged | oracle `tphi_without_u_tract` (MFE -22.1) and `tphi_hairpin_only` (-21.7) | no `StemLoopUTract` signal | Ev-Macdonald1993#1 ("Stem-loop structures that lack a 3' U-tract fail to terminate"), Ev-Macdonald1994#2 |
| M7 | A and C homopolymers are not signals | oracle `polyA40`, `polyC12`, `polyG8`; and an mRNA tail A120 | no signal | Ev-Macdonald1993#3 ("not A- or C-rich"); INV-6 |
| M8 | U-rich run flagged | oracle `polyU8` | one `UracilRun` covering [0,8) | Ev-Macdonald1993#3; A1 (min run 6, default) |
| M9 | PTH-type motif | oracle `pth_motif_UUUUCUUG` | one `InterruptedUTract` covering the `TTTTCTTG` at [10,18) | Ev-Macdonald1994#3 |
| M10 | Site finding equals Biopython | for the 8 oracle templates and every enzyme in `sites` (linear and circular) | `RestrictionAnalyzer` positions (top-strand cuts, +1 as Biopython 1-based) equal oracle lists; T8 BsaI: found circular, not linear | INV-3; Ev-Biopython#2 |
| M11 | Unique-site rule | T2 (BspQI x2 at Biopython 192, 381) | BspQI and SapI `MultipleSites`, not eligible; T7: EcoRI unique but `SiteInsideTranscript`/`TruncatesPolyA` (extra -164), BspQI eligible | Ev-NEB#1; Ev-Grier#1; oracle unique_cutters_circular |
| M12 | Scarless Type IIS | T1 (and T7, T8) BspQI and SapI | `Eligible`, `ExtraBases = 0`, `RunOffEnd = polyAEnd`, `IsTypeIIS` | Ev-NEB#2,#3; oracle (T1 376/376) |
| M13 | Forward-oriented Type IIS adds 11 bases | T3 BspQI, SapI | `Eligible` but `ExtraBases = 11` (RunOffEnd 387, polyAEnd 376) | derivation + oracle T3 |
| M14 | Overhang classes and extra bases | T4 KpnI, T5 EcoRI, T6 SmaI | KpnI: 3' overhang, extra 1, `Dsrna3PrimeOverhangRisk = true`; EcoRI: 5', extra 5; SmaI: blunt, extra 3 | Ev-Mu#2; Ev-NEB#2; derivation; oracle |
| M15 | Ranking | candidates of T1 | all `ExtraBases = 0` enzymes (BspQI, SapI, LguI, Bst6I, EarI ... exactly the oracle set with extra 0 whose site lies after the poly(A)) precede enzymes with extra > 0; within extra 0, non-3' before 3' | A5 (documented ASSUMPTION; set membership is oracle-derived) |
| M16 | Input contract | null / empty plasmid, `polyAEnd` outside [0, length], unknown enzyme, non-ACGT characters, negative `maxMismatches` | `ArgumentNullException` / `ArgumentException` / `ArgumentOutOfRangeException` as the neighbouring MolTools classes (`RestrictionAnalyzer`, `PrimerDesigner`) | contract (no source needed beyond the neighbours) |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Circular vs linear | T8, BsaI | `circular: true` Eligible with site count 1; `circular: false` NoSite (Biopython linear drop rule) | oracle T8 |
| S2 | No downstream site | plasmid with no enzyme site at all in the supplied panel | empty candidate list, report carries a message; no exception | NEB#1 requires linearisation |
| S3 | Strand symmetry | INV-5 on T1, T3, T4 | same eligible set and extras | double-strand symmetry |
| S9 | AG-initiated templates (defect found by MRNA-ASSEMBLE-001) | BNT162b2 start `TAATACGACTCACTATA`+`AG`+...+`ATG` (records OR134577.1/PP544446.1), CleanCap AG insert `TAATACGACTCACTATAAGGCCACC` | `FindT7PromoterCores(template, 0)`: one forward hit, 0 mismatches, `TranscriptionStart` 17, `PlusOneBase` A, `+1+2 = AG`; reverse complement: one reverse hit with the same +1; `FindT7Promoters(.., 0)` stays empty (needs 1 mismatch; backward compatible); C/T at +1 not reported; RefSeq windows: `PlusOneBase` A exactly for phiOL, phi2.5; `AnalyzeTemplate`/`AssessLinearization` (circular, forward and reverse complement) find the promoter and measure extra bases from the A at +1 (same numbers as the GG sibling plasmid); MCP `mrna_ivt_find_promoters(plus_one_purine: true)` | TriLink insert (MRNA-TAIL-CAP-001 Ev S1); RefSeq; Kuzmine 2003; Imburgio 2000 |
| S4 | Promoter-less template | no promoter | empty hit list, report warns | Ev-RefSeq |
| S5 | Variant promoters | phi1.5 window with `maxMismatches = 1` finds, with 0 does not; mismatch count 1 | as oracle windows | oracle |
| S6 | 3'-end self-complementarity advisory | transcript ending in a sequence that can fold a 3-bp stem with a 4-nt loop | stem ≥ 3 reported; non-complementary tail reports 0 | Gholamalipour (2-3 bp stem, 4-nt loop); A4 |
| S7 | Report composition | `AnalyzeTemplate` on T1 | equals the individual calls (delegation) | delegate smoke |
| S8 | Case-insensitivity and 'U' rejected in DNA input | lower-case template equals upper-case | identical result | contract |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | dA-tract slippage advisory | template with A-run in the template strand = U-run in the RNA | `UracilRun` raised for ≥ 6 U in the transcript | Macdonald 1993#4 (advisory) |
| C2 | Determinism | repeated call, shuffled enzyme name order | identical ordered output | INV-7 |
| C3 | Large template | 20 kb random template, runtime bounded | completes, no exception | robustness |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No existing tests for IVT template design (`MrnaIvtTemplate` does not exist). Sibling files: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/CodonOptimizer_*_Tests.cs`; the planned file is `Unit/MolTools/MrnaIvtTemplate_Tests.cs` (one file per canonical method group; the class follows the `<Class>_<Method>_Tests` rule: `MrnaIvtTemplate_FindT7Promoters_Tests.cs`, `..._FindTerminationSignals_Tests.cs`, `..._FindLinearizationSites_Tests.cs`).

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M16, S1-S8, C1-C3 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical files:** the three files above. **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `MrnaIvtTemplate_FindT7Promoters_Tests.cs` | Canonical | filled in U4 |
| `MrnaIvtTemplate_FindTerminationSignals_Tests.cs` | Canonical | filled in U4 |
| `MrnaIvtTemplate_FindLinearizationSites_Tests.cs` | Canonical | filled in U4 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1-27 | M1-M16, S1-S8, C1-C3 | ❌ Missing | to be implemented in U4 | pending |

**Total items:** 27
**✅ Done:** 0 | **⛔ Blocked:** 0 | **Remaining:** 27 (filled in U4/U5)

### 5.6 Post-Implementation Coverage

(filled after U5)

---

## 6. Assumption Register

**Total assumptions:** 5 (tests marked "A#" are the only ones that depend on them; the MUST tests M3-M7, M9-M14 do not)

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | Minimum U-run length for a U-rich flag = 6 (both characterised terminators have six U; no published minimum); configurable | M8, C1 |
| A2 | "Stable stem-loop" threshold (minimum stem pairs / maximum free energy) — not published; default is set below the Tφ anchor (15 bp, -22.8 kcal/mol) and exposed; MUST tests use only the Tφ positive control and hairpin-without-U negative controls, which hold for any sensible default | M5, M6 |
| A3 | Maximum gap between stem and U-tract — not published | M5 |
| A4 | 3'-end self-complementarity: ≥ 3 bp stem flagged as advisory (Gholamalipour: 2-3 bp stems suffice) — no quantitative threshold published | S6 |
| A5 | Candidate ordering (extra = 0 first, blunt/5' before 3', then name) | M15 |

Also recorded in the Evidence file (6 items; item 6 = Dunn & Studier 1983 full text not opened).

---

## 7. Open Questions / Decisions

1. **Orientation of the RNA 3' end for 3' overhangs.** A 3' overhang on the promoter-proximal fragment leaves the template strand shorter than the coding strand; the oracle-confirmed formula `run-off = top cut - ovhg` gives extra 1 for KpnI (not 5). Phase U5 must reproduce this; Mu 2018 observed the largest dsRNA for this end type.
2. **mRNA with an internal EcoRI-like site is `TruncatesPolyA`/`SiteInsideTranscript`** — the status choice between the two follows RunOffEnd < polyAEnd (INV-4); both are non-eligible.
3. **No MCP tool before U5 design review** — the capability (`AnalyzeTemplate`) is a model-callable tool in `Seqeron.Mcp.MolTools` (U7).
4. The default `IvtTerminationOptions` stem thresholds (A2/A3) need an explicit owner decision or a sourced value; until then the report must label stem-loop findings "ASSUMPTION-thresholded".
