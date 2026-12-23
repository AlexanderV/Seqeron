# Test Specification: MRNA-ASSEMBLE-001

**Test Unit ID:** MRNA-ASSEMBLE-001
**Area:** mRNA construct design (integration unit; class placed in the Annotation module, see section 2)
**Algorithm:** Full mRNA construct assembly from a planned epitope list: cap analogue + 5'UTR + (signal peptide) + epitope string joined by linkers (+ MITD) + stop + 3'UTR + poly(A) tail; round-trip translation check; restriction / start / linearisation / UTR / GC / immunostimulation / junction screens; optional modified-nucleoside fraction
**Status:** ✅ Complete (U1-U8: sources, oracle, spec, tests, implementation, independent check U8g; 166 unit tests + 10 MCP tests)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23 (U8g)

Research-grade, alpha, not for clinical or diagnostic use. Evidence: `docs/Evidence/MRNA-ASSEMBLE-001-Evidence.md` (rules R1-R13, datasets D1-D4, assumptions A1-A8). Oracle: `tools/review/oracles/B32/mrna_assemble_oracle.py` -> `tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaAssemble/mrna_assemble_oracle.jsonl.gz` (embedded; load with `Helpers/OracleData.ReadRows("mrna_assemble_oracle.jsonl")`; row kinds `bnt162b2_reference`, `worked_example` x 5, `negative_controls`, `junction_count_formula`, `enzyme_sites`). The oracle is an independent Python / Biopython 1.89 re-assembly; no expected value is taken from C# output.

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| S1 | WHO INN 11889 (BNT162b2): element table (cap 1-2, 5'UTR 3-54, sig 55-102, S 103-3879 with stops 3874-3879, 3'UTR 3880-4174, poly(A) 4175-4284) and full sequence | 2 | https://berthub.eu/articles/11889.doc | 2026-12-23 |
| S2 | GenBank PP544446.1 / OR134577.1 (BNT162b2 plasmid records; independent origin) | 2 | https://www.ncbi.nlm.nih.gov/nuccore/PP544446.1 | 2026-12-23 |
| S3 | Nature (2026) individualized neoantigen mRNA vaccine, Methods (27-mers, up to ten per string, Gly/Ser 30-nt linkers, SEC + MITD, ARCA, UTR/tail) | 1 | https://doi.org/10.1038/s41586-025-10004-2 | 2026-12-23 |
| S4 | Sahin 2017 Nature 547:222; Kranz 2016 Nature 534:396 (abstracts only; Methods paywalled, no sequence taken) | 1 | https://doi.org/10.1038/nature23003 ; https://doi.org/10.1038/nature18300 | 2026-12-23 |
| S5 | Schubert & Kohlbacher 2016 Genome Med 8:9 (N-1 spacers, spacer length 0 legal, junction windows, Fig. 2 example) | 1 | https://doi.org/10.1186/s13073-016-0263-6 | 2026-12-23 |
| S6 | Biopython 1.89 `translate(cds=True)`, standard table, `Bio.Restriction` (reference implementation, executed) | 3 | https://pypi.org/project/biopython/1.89/ | 2026-12-23 |
| S7 | UniProtKB P06725, P03485, P00750 | 1 | https://rest.uniprot.org/uniprotkb/P06725.txt | 2026-12-23 |
| U | Unit Evidence files MRNA-LINKER / SIGNAL / TAIL-CAP / IVT / UTR / IMMUNOSTIM / MODNUC / CODON-STRUCT (inherited element rules) | per file | docs/Evidence/ | 2026-12-23 |

### 1.2 Key Evidence Points

1. The published BNT162b2 mRNA is `cap | leader A + 5'UTR (52) | CDS (3 825, two tandem stops TGATGA) | 3'UTR (295) | poly(A) A30-GCAUAUGACU-A70 (110)`; the transcript (document positions 2..4284) has 4 283 nt and the assembly of the published parts reproduces it exactly. - S1
2. An independent plasmid record has the same T7 core - `A` - 5'UTR - CDS - 3'UTR order and agrees with the assembled prefix in 4 184 of 4 185 positions (the exception is an IUPAC `K`). - S2
3. A polyepitope string-of-beads protein is `signal - e1 - L - e2 - ... - eN - MITD` with N-1 linkers (empty legal); 27-mer cassettes, up to ten per string, 10-residue Gly/Ser linkers. - S3, S5
4. Translation of the CDS must give exactly the planned protein; Biopython's CDS contract (one terminal stop, ATG-type start, multiple of three) fixes the failure messages. - S6, gap item 74
5. The IVT template with a reverse type IIS site one non-A nucleotide after the poly(A) is cut so that the run-off ends exactly at the poly(A) end; the enzyme must cut once. - MRNA-IVT-001, S6
6. Junction windows are the k-mers of `e_i + L_i + e_{i+1}` spanning a junction; their count is `max(0,L+S+R-k+1) - max(0,L-k+1) - max(0,R-k+1)`. - S5, MRNA-LINKER-001

### 1.3 Documented Corner Cases

1. Two tandem stops (`TGATGA`) are the published ending; Biopython `cds=True` rejects it (Evidence corner case 1). 2. `TTG` is a Biopython start but not an ATG. 3. Leader nucleotide is outside the 5'UTR element (corner case 4). 4. N = 1: no linker, no junction. 5. Spacer length 0 (empty / "None"). 6. A junction window can equal a planned epitope (W4). 7. Back-translation can create a restriction site (W4 EcoRI); fixed-element sites (XhoI in the BNT162b2 3'UTR, SpeI in its 5'UTR) cannot be recoded. 8. AG-initiated templates are invisible to `MrnaIvtTemplate.FindT7Promoters` at 0 mismatches (cross-unit observation, Evidence corner case 5).

### 1.4 Known Failure Modes / Pitfalls

1. Assembling `5'UTR + CDS` without the leader nucleotide gives a transcript starting `GAAUAAAC`, incompatible with the AG cap (S1 pt 9).
2. Silent repair: a CDS that does not translate to the plan must be an Error, not be "fixed" by re-translation. (R7)
3. Reordering epitopes after the junction screen would invalidate it: the order is fixed before assembly (R13).
4. Treating a modified-nucleoside fraction as a sequence change: the fraction is recorded and passed to the immunostimulation profile; the sequence stays A/C/G/U. (R12)

---

## 2. Canonical Methods Under Test (proposed API)

**Placement (architecture):** `src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MrnaConstructAssembler.cs`, **namespace `Seqeron.Genomics.Annotation`** (not MolTools: the class uses `MrnaUtrDesign` (Annotation); Annotation references MolTools and MolTools references neither Annotation nor Alignment, so a MolTools placement is a project cycle; architecture rule 22 fixes namespace = assembly). Tests: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/MrnaConstructAssembler_<Method>_Tests.cs`. MCP tools go to `Seqeron.Mcp.MolTools` (which already references Annotation, like `MolToolsTools.MrnaUtrImmunostim.cs`): `mrna_construct_assemble`, `mrna_construct_verify_round_trip`, `mrna_construct_junction_screen`.

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `MrnaConstruct Assemble(IReadOnlyList<string> epitopes, MrnaConstructOptions? options = null)` | `MrnaConstructAssembler` | **Canonical** | R1-R13. `MrnaConstructOptions`: `Linkers` (N-1, null = `UniformLinker`, default `GGGGSGGGGS`, A3), `SignalPeptide` (null = none; library: tPA, IgKappa, SEC), `AddMitd` (default true), `FivePrimeUtr` / `ThreePrimeUtr` (`UtrElement`; default BNT162b2 library elements), `Cap` (`CapAnalogue`; default `MrnaTailCap.Bnt162b2Analogue`), `PolyATail` (RNA; default `MrnaTailCap.BuildBnt162b2PolyATail()`), `StopCodons` (default `["TGA"]`, A4), `CodonMode` (`Optimizer` default, `JointStructure`, `Supplied`), `SuppliedCds`, `CodonTable` (default `CodonOptimizer.Human`), `JointLambda`, `ForbiddenEnzymes` (cloning enzymes), `LinearizationEnzyme` (default `BspQI`, A5), `LinearizationSpacer` (default `C`), `ModifiedUridineFraction` + optional `ModifiedNucleoside` (default none, 0.0), `JunctionK` (default `[9]`, A7), `GcWindow` / `GcMin` / `GcMax` (50 / 0.30 / 0.70, A2), `Orderer` (`IEpitopeOrderer?`, null = given order, A8). Returns `MrnaConstruct`: `PlannedProtein`, used epitope order, `EpitopeSpans` / `LinkerSpans` (protein, 0-based end-exclusive), `StartMethionineAdded`, `Cds`, `Leader`, `TranscriptRna` / `TranscriptDna`, `Layout` (nt spans of leader, 5'UTR, CDS, 3'UTR, poly(A) and inside the CDS: signal, each epitope, each linker, MITD, stops), `Template`, `PolyAEndInTemplate`, `RoundTrip`, `Cap` (`CapStartAnalysis`), `Tail` (`PolyATailReport`), `Linearization` (`LinearizationAssessment`), `FivePrimeUtr` (`FivePrimeUtrReport`), `Immunostim` (`ImmunostimReport`), `Gc`, `Junctions`, `Sites`, `ModifiedUridineFraction`, `Modifications`, `Issues` (`MrnaIssue`), `IsValid` (no Error). |
| `RoundTripReport VerifyRoundTrip(string cds, string plannedProtein, IReadOnlyList<(int Start, int End)>? epitopeSpans = null)` | `MrnaConstructAssembler` | **Canonical** | R4, R7. `Translator.Translate`; fields `TranslatedToStop`, `TranslatedFull`, `Matches`, `StartsWithAtg`, `StopCodonCount`, `InternalStopIndex`, `FrameOk`, `RecoveredEpitopes`, issue codes `NOT_MULTIPLE_OF_THREE`, `NO_START_ATG`, `INTERNAL_STOP`, `NO_TERMINAL_STOP`, `PROTEIN_MISMATCH`. |
| `IReadOnlyList<JunctionKmer> ScreenJunctions(IReadOnlyList<string> epitopes, IReadOnlyList<string> linkers, IEnumerable<int> ks)` | `MrnaConstructAssembler` | **Canonical** | R9, report only; `JunctionKmer(Junction, Start, K, Peptide, InPlannedEpitope)`; uses `MrnaLinkerLibrary.GetJunctionKmers`. |
| `GcReport AnalyzeGc(string cds, int window, double min, double max)` | `MrnaConstructAssembler` | Canonical (thin) | R11; global GC, min / max window GC (window larger than the CDS: the whole CDS is one window), breach flag. |
| `IEpitopeOrderer.Order(IReadOnlyList<string>)` -> permutation | interface | Canonical (contract) | R13, extension point for MRNA-EPITOPE-ORDER-001; identity by default. |
| `MrnaLinkerLibrary.Join / GetJunctionKmers`, `MrnaSignal.Insert`, `MrnaTailCap.*`, `MrnaIvtTemplate.AssessLinearization`, `MrnaUtrDesign.AnalyzeFivePrimeUtr`, `MrnaImmunostim.Analyze`, `MrnaModifiedNucleosides.Substitute`, `CodonOptimizer.OptimizeSequence / EvaluateGcContent`, `RestrictionAnalyzer.FindSites`, `Translator.Translate`, `MrnaCodonStructure.Design` | their classes | Delegate | Smoke only (M13/S-tests prove the assembler passes the right inputs and attaches the unmodified report); each is tested in its own unit. |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | **Round trip:** `Translator.Translate(Cds, toFirstStop)` = `PlannedProtein` exactly, and `Translate(Cds)` = `PlannedProtein + "*" x StopCodons`; epitopes cut from the translation at `EpitopeSpans` equal the planned epitopes in the used order. | Yes | Gap item 74; S6 pt 3; oracle `translateToStop` |
| INV-2 | `Cds` begins `ATG`, is a multiple of three, has length `3|P| + 3 x stops`, ends with only stop codons and contains no earlier in-frame stop. | Yes | R4; S1 pt 4; S6 pt 1 |
| INV-3 | `Transcript = Leader + 5'UTR + Cds + 3'UTR + PolyA`; `Layout` spans are contiguous, start at 0, end at `Transcript.Length`; BNT162b2 parts give 4 283 nt = WHO positions 2..4284. | Yes | R5; S1 |
| INV-4 | `Leader + 5'UTR` starts with the cap analogue's required initiator and `Leader` is the shortest such prefix of the initiator (empty, 1 or 2 nt). | Yes | R3; S1 pt 9; S3 pt 3 |
| INV-5 | `Template = T7(17) + TranscriptDna + spacer + reverse-complement(site)`; the T7 core occurs exactly once forward and not reverse; `PolyAEndInTemplate = 17 + Transcript.Length`. | Yes | R6; oracle `template`, `t7Count`, `t7CountReverse` |
| INV-6 | The linearisation enzyme has exactly one site in `Template` and `AssessLinearization(Template, PolyAEndInTemplate, enzyme, circular: false)` is `Eligible` with 0 extra bases (type IIS default). | Yes | R6; oracle `linearization` |
| INV-7 | No site of any `ForbiddenEnzymes` entry nor of the linearisation enzyme (both strands) in the insert (transcript) of a designed CDS; a site in a fixed element is an Error issue (name, 0-based position), never silently kept. | Yes | R8; oracle `enzymeCountsInsert`, `xhoSiteInUtr3`, `speSiteInUtr5` |
| INV-8 | `Leader + 5'UTR` has no ATG (uORF-free) for every library 5'UTR; an inserted upstream AUG is reported in `FivePrimeUtr.UpstreamAugs`. | Yes | R10; MRNA-UTR-001; oracle `upstreamAtgInLeaderAndUtr5` |
| INV-9 | `Immunostim` equals `MrnaImmunostim.Analyze(TranscriptRna, {ModifiedUridineFraction, IsCapped = Cap != None})`; `ModifiedUridineFraction` equals the option; `Modifications` count = round-half-away(f x parent-base count) when a nucleoside is given. | Yes | R12; MRNA-IMMUNOSTIM-001, MRNA-MODNUC-001 |
| INV-10 | Junction screen counts equal `max(0,L+S+R-k+1) - max(0,L-k+1) - max(0,R-k+1)` per junction; N = 1 gives none; the screen never changes the construct. | Yes | R9; oracle `junction_count_formula` |
| INV-11 | Determinism: same input -> identical `MrnaConstruct` (sequences, spans, issue codes in order). | Yes | design |
| INV-12 | The assembler never reorders: with `Orderer = null` the used order is the given order; with an orderer the used order is its (validated) permutation and INV-1 holds for that order. | Yes | R13 (A8) |
| INV-13 | `IsValid` iff no issue has severity Error. | Yes | `MrnaIssue` contract of MRNA-TAIL-CAP-001 |

---

## 4. Test Cases

Test classes (one file per method): `MrnaConstructAssembler_Assemble_Tests.cs` (M1-M12, M14-M16, S1-S5, C1-C3), `MrnaConstructAssembler_VerifyRoundTrip_Tests.cs` (M3-M5), `MrnaConstructAssembler_ScreenJunctions_Tests.cs` (M12-M13), `MrnaConstructAssembler_AnalyzeGc_Tests.cs` (S2), plus `MrnaConstruct_Oracle_Tests` reading the corpus. Worked examples: W1 `schubert_dataset_a_tpa_mitd`, W2 `cassette_27mers_sec_mitd_arca`, W3 `single_epitope_two_stops`, W4 `no_spacer_junction_recreates_epitope`, WB `bnt162b2_supplied_cds`.

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | BNT162b2 reproduction | Supplied CDS (WHO, signal + S, two stops), BNT162b2 5'UTR / 3'UTR / tail / AG cap | `TranscriptDna` equals the oracle `transcriptDna` (4 283 nt); `Layout`: leader [0,1), 5'UTR [1,53), CDS [53,3878), 3'UTR [3878,4173), poly(A) [4173,4283); `Leader = "A"`; `Cds` ends `TGATGA` | S1 pt 1-8, D1, R3, R5 |
| M2 | Planned protein and spans (W1) | Epitopes KLLEEVLLL / ALADGVQKV / SVASTTTGV, spacers HDH / HH, tPA + MITD | `PlannedProtein` = oracle (109 aa) = tPA + `KLLEEVLLLHDHALADGVQKVHHSVASTTTGV` + MITD; epitope spans [22,31) [34,43) [45,54); linker spans [31,34) [43,45) | S5 Fig. 2, S3 pt 2, D2 W1, R1 |
| M3 | Round trip on every worked example | `VerifyRoundTrip` and `Assemble` for W1-W4, WB (Optimizer and Supplied modes) | `Translate(Cds, toFirstStop)` = oracle `translateToStop` = `PlannedProtein`; full translation = protein + `*` per stop; `Matches`, recovered epitopes = input in order | Gap item 74, S6 pt 3, INV-1 |
| M4 | Failure detection (D3) | Supplied CDS corrupted: non-synonymous codon 2; internal `TAA` at codon 5; `GTG` first codon; one nucleotide deleted; terminal stop removed | `PROTEIN_MISMATCH` (`MELVAAGGSKR` vs `MKLVAAGGSKR`); `INTERNAL_STOP` at codon index 4, to-stop protein `MKLV`; `NO_START_ATG`; `NOT_MULTIPLE_OF_THREE` (length 35); `NO_TERMINAL_STOP`; each `IsValid = false`; Biopython's refusal for the same input recorded in the corpus | S6 pt 1, D3 |
| M5 | Synonymous change keeps the round trip | Codon 2 AAA -> AAG | `Matches`, no issue | D3 |
| M6 | CDS shape | W1-W3 | CDS begins `ATG`, length 330 / 549 / 264 (= 3|P| + 3 x stops; W3 has two stops), no in-frame stop before the terminal run | R4, S1 pt 4, D2 |
| M7 | Leader rule | BNT162b2 5'UTR + AG cap; HBA1 5'UTR + ARCA (`G`); a 5'UTR already starting `AG` | Leader `A`; `G`; empty; transcript starts with the initiator in each case; `Cap.IsCompatible` | R3, S1 pt 9, S3 pt 3, MRNA-TAIL-CAP-001 |
| M8 | Template geometry | W1, W2, WB | `Template` equals oracle; length 813 / 843 / 4 308; `PolyAEndInTemplate` 805 / 835 / 4 300; T7 core once forward, none reverse | R6, D1, D2 |
| M9 | Unique linearisation site, scarless | BspQI and SapI on W1, W2, WB templates | one site each; `Eligible`, extra bases 0; run-off end equals the poly(A) end (oracle top cut 802 / ovhg -3 for W1, 4 297 for WB) | R6, S6 pt 4, MRNA-IVT-001 |
| M10 | Forbidden sites | (a) BNT162b2 UTRs with `ForbiddenEnzymes = [XhoI, SpeI]`; (b) W4 with `[EcoRI]` in Optimizer mode; (c) `[BsaI, EcoRI, HindIII]` on W1 | (a) Error `SITE_IN_FIXED_ELEMENT`: XhoI in 3'UTR at 0, SpeI in 5'UTR at 6; (b) the designed CDS has no EcoRI site (the arbitrary back-translation has one; the oracle shows count 1 for the back-translation); (c) no issue, oracle counts 0 | R8, S1 pt 8, oracle |
| M11 | uORF-free 5'UTR | All five library 5'UTRs; a 5'UTR with an inserted ATG | no upstream AUG; with the insertion `FivePrime.UpstreamAugs` non-empty and a Warning/Error issue; Kozak context of W1 `GCCACCAUGGA`, of W2 `CCCACCAUGAG` | R10, MRNA-UTR-001, oracle `kozakContext` |
| M12 | Junction counts (formula) | `ScreenJunctions` for the 24 oracle formula cases, plus W1 (21 windows at k = 9), W2 (36), W4 (16) | counts equal the oracle; `Start` indices as in the oracle rows (W1 first window `LLEEVLLLH` at 23) | S5, R9, D4 |
| M13 | Junction flag and N = 1 | W4 k = 9 and k = 8; W3 | window `FGHIKLMNP` (P index 26) flagged `InPlannedEpitope`; k = 8: `FGHIKLMN`, `GHIKLMNP` flagged; W3: no junctions; the flag never changes `Cds` or `IsValid` | D2 W4, W3, R9 |
| M14 | Reports attached | W1 (f = 0), WB (f = 1) | `Immunostim` equals `MrnaImmunostim.Analyze` on `TranscriptRna` with the options; `Cap.IsCompatible`; `Tail` equals `MrnaTailCap.AnalyzeTail(BNT162b2 tail)`; `ModifiedUridineFraction` 0.0 / 1.0 recorded | R12, S1 pt 7, S3 pt 4 |
| M15 | Independent record agreement | assembled `T7 + leader + 5'UTR + CDS + 3'UTR[0..290)` vs corpus `recordExcerpt` (PP544446.1) | Hamming distance 1 at index 1604 (assembled `T`, record IUPAC `K`) | S2 pt 1 |
| M16 | Argument contracts | empty epitope list; linker count != N-1; residue outside the 20; unknown enzyme / `Supplied` without CDS; supplied CDS not translating to the plan; fraction NaN or outside [0,1]; `JunctionK` < 1; empty stop list | `ArgumentException` / `ArgumentOutOfRangeException` / `ArgumentNullException` as documented (no partial result) | R1, MRNA-LINKER-001 / MRNA-IMMUNOSTIM-001 contracts |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Start Met | No signal, epitope list starting with a non-M residue; and starting with M | `M` prepended, `StartMethionineAdded = true`, protein `M + payload`; no prepend when the first epitope starts with M | A1 |
| S2 | GC report | W1 CDS GC 0.4667, windows [0.36, 0.60] at 50; WB [0.38, 0.66]; bounds [0.40, 0.60] -> Warning with breach flag; a window longer than the CDS | values equal the oracle (tolerance 1e-12); breach is a Warning only | A2, oracle |
| S3 | Tandem stops | `StopCodons = [TGA, TGA]` vs `[TGA]`; mixed `[TAA]` | `Cds` ends `TGATGA` / `TGA` / `TAA`; protein unchanged; non-stop codon in the list -> `ArgumentException` | S1 pt 4, A4 |
| S4 | Linker spellings | `"None"`, `""`, per-junction list, uniform linker | same protein for equal effective linkers; "None" and "" identical | MRNA-LINKER-001 |
| S5 | Determinism and designed CDS | Optimizer mode twice; W1 and W2 | identical result; translation equals the oracle protein; no stop, ATG start | INV-11, R4 |
| S6 | Epitope-order extension point | `IEpitopeOrderer` reversing / rotating the list; identity; invalid permutation (duplicate index, wrong length) | used order = permutation, protein / spans / junction counts consistent, INV-1 holds; invalid -> `ArgumentException`; null = given order | R13, A8 |
| S7 | Signal variants | tPA, IgKappa, SEC, none; with and without MITD | protein = signal + payload [+ MITD] per `MrnaSignal.Insert`; spans shift by the signal length | MRNA-SIGNAL-001 |
| S8 | Cap variants | ARCA, CleanCap AG, BNT162b2 analogue, trinucleotide `CG` with a UTR starting with C | leader per R3; pyrimidine-first analogue keeps the `LOW_CAPPING_PYRIMIDINE_FIRST` Warning in `Cap.Issues` | MRNA-TAIL-CAP-001 |
| S9 | Linearisation of another type IIS enzyme | BsaI / SapI / BsmBI placement (spacer rule A5) | exactly one site, `AssessLinearization` result attached; extra bases > 0 -> Warning with the number | A5, MRNA-IVT-001 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Non-type-IIS linearisation | EcoRI placed after the tail | extra bases 5, Warning (MRNA-IVT-001 row T5 geometry) | A5 |
| C2 | Joint codon/structure path | short protein, `CodonMode = JointStructure` | round trip holds; CDS length within `MrnaCodonStructure.MaxDesignLength`, longer -> documented refusal | MRNA-CODON-STRUCT-001 |
| C3 | Metamorphic | permuting epitopes together with their linkers permutes spans identically; adding a copy of the same epitope at the end changes only the end of the protein | spans / protein as predicted | R1 |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- At U3 no tests existed. Final state: six unit test files under `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/` (the oracle row loader `MrnaConstructAssembler_OracleRows.cs` holds no tests) and `tests/Seqeron/Seqeron.Mcp.MolTools.Tests/MrnaConstructAssemblerToolsTests.cs`. The csproj placeholder `Compile Remove="Unit\MolTools\MrnaAssem*.cs"` does not affect the Annotation placement.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M16, S1-S9, C1-C3 | ❌ Missing at U3 -> ✅ Covered | new unit; every ID has at least one test, see 5.6 |

### 5.3 Consolidation Plan

- **Canonical files:** `MrnaConstructAssembler_Assemble_Tests.cs`, `MrnaConstructAssembler_VerifyRoundTrip_Tests.cs`, `MrnaConstructAssembler_ScreenJunctions_Tests.cs`, `MrnaConstructAssembler_AnalyzeGc_Tests.cs`, `MrnaConstructAssembler_Oracle_Tests.cs`. **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `MrnaConstructAssembler_Assemble_Tests.cs` | Canonical | 96 (94 at U5 + 2 U8g) |
| `MrnaConstructAssembler_VerifyRoundTrip_Tests.cs` | Canonical | 15 |
| `MrnaConstructAssembler_ScreenJunctions_Tests.cs` | Canonical | 23 |
| `MrnaConstructAssembler_AnalyzeGc_Tests.cs` | Canonical | 17 (13 at U5 + 4 U8g) |
| `MrnaConstructAssembler_Oracle_Tests.cs` | Differential (oracle corpus) | 12 |
| `MrnaConstructAssembler_Stability_Tests.cs` | Opt-in Stability slot | 3 |
| `MrnaConstructAssemblerToolsTests.cs` (Mcp.MolTools.Tests) | MCP layer, 4 tools | 10 |

Unit total 166 (NUnit, `--filter FullyQualifiedName~MrnaConstructAssembler`, all pass; the longest, the dsRNA-fold case on the 4 283-nt BNT162b2 transcript, takes several minutes on a loaded machine). Added by the independent check U8g: `NonAsciiLookAlike_IsRejectedAndQuotedAsWritten`, `AssessStability_ShortCds_FailsBeforeTheImmunostimFold`, `AnalyzeGc_EqualsTheCanonicalWindowedGcContent` x4.

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 2 | M2 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 3 | M3 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 4 | M4 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 5 | M5 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 6 | M6 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 7 | M7 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 8 | M8 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 9 | M9 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 10 | M10 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 11 | M11 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 12 | M12 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 13 | M13 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 14 | M14 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 15 | M15 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 16 | M16 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 17 | S1 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 18 | S2 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 19 | S3 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 20 | S4 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 21 | S5 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 22 | S6 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 23 | S7 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 24 | S8 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 25 | S9 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 26 | C1 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 27 | C2 | ❌ Missing | Implemented (U4/U5) | ✅ Done |
| 28 | C3 | ❌ Missing | Implemented (U4/U5) | ✅ Done |

**Total items:** 28
**✅ Done:** 28 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ | Assemble_Bnt162b2Parts_ReproducesWhoTranscriptAndOffsets |
| M2 | ✅ | Assemble_SchubertDatasetA_PlannedProteinAndSpans |
| M3 | ✅ | Assemble_Supplied_RoundTripEqualsOracleTranslation, Assemble_Designed_RoundTripEqualsOracleProtein, VerifyRoundTrip_ValidCds_MatchesWithoutIssue (+3) |
| M4 | ✅ | VerifyRoundTrip_NonSynonymousCodon_IsProteinMismatch, VerifyRoundTrip_InternalStop_ReportedAtCodonIndex, VerifyRoundTrip_NonAtgStart_IsNoStartAtg (+2) |
| M5 | ✅ | VerifyRoundTrip_SynonymousSwap_StillMatches |
| M6 | ✅ | Assemble_CdsShape_LengthStartAndNoEarlyStop |
| M7 | ✅ | Assemble_LeaderRule_ShortestPrefixOfTheInitiator |
| M8 | ✅ | Assemble_Template_Geometry |
| M9 | ✅ | Assemble_Linearization_UniqueTypeIisSiteGivesScarlessRunOff |
| M10 | ✅ | Assemble_ForbiddenSitesInFixedUtrs_AreErrorsNamingElementAndPosition, Assemble_ForbiddenEnzymesWithNoSite_ProduceNoSiteIssue, Assemble_DesignedCds_AvoidsForbiddenSiteTheArbitraryBackTranslationHas |
| M11 | ✅ | Assemble_LibraryFivePrimeUtrs_AreUorfFree, Assemble_InsertedUpstreamAtg_IsReported, Assemble_KozakContext_EqualsOracle |
| M12 | ✅ | ScreenJunctions_FormulaCases_MatchTheOracleCounts, ScreenJunctions_HandAnchors, ScreenJunctions_WorkedExamples_WindowsEqualTheOracle (+3) |
| M13 | ✅ | Assemble_SingleEpitope_HasNoLinkerAndNoJunction, ScreenJunctions_W4_WindowRecreatingAnEpitopeIsFlagged, ScreenJunctions_W4_K8_TwoWindowsAreFlagged (+2) |
| M14 | ✅ | Assemble_W1_ReportsAreTheDelegatesOwnOutput, Assemble_Bnt162b2WithFullModification_RecordsFractionAndPassesItOn |
| M15 | ✅ | Assemble_Bnt162b2Prefix_AgreesWithGenBankRecordExceptOneIupacPosition |
| M16 | ✅ | Assemble_NullEpitopes_Throws, Assemble_SuppliedCdsThatDoesNotTranslateToThePlan_Throws (+ argument-contract cases) |
| S1 | ✅ | Assemble_NoSignal_PrependsStartMethionineOnlyWhenNeeded |
| S2 | ✅ | AnalyzeGc_WorkedExamples_EqualTheOracle, AnalyzeGc_Bnt162b2Cds_MatchesPublishedSequenceStatistics, AnalyzeGc_BreachFlag_FollowsTheBounds (+1) |
| S3 | ✅ | Assemble_StopCodonOption_DeterminesTheTerminalRun |
| S4 | ✅ | Assemble_LinkerSpellings_GiveTheSameProteinWhenEffectiveLinkersAreEqual |
| S5 | ✅ | Assemble_Designed_IsDeterministic |
| S6 | ✅ | Assemble_Orderer_UsesThePermutationAndKeepsTheRoundTrip |
| S7 | ✅ | Assemble_SignalVariants_ProteinAndSpansFollowMrnaSignal |
| S8 | ✅ | Assemble_PyrimidineFirstTrinucleotide_KeepsCappingWarning, Assemble_CapVariants_LeaderFollowsTheRequiredInitiator |
| S9 | ✅ | Assemble_OtherTypeIisEnzyme_OneSiteAndExtraBasesWarning |
| C1 | ✅ | Assemble_EcoRiAfterTail_FiveExtraBasesAndWarning |
| C2 | ✅ | Assemble_JointStructure_ShortProteinRoundTripsAndLongOneIsRefused |
| C3 | ✅ | Assemble_Metamorphic_PermutationAndAppendLawsHold |
| U8g | ✅ | NonAsciiLookAlike_IsRejectedAndQuotedAsWritten (F1), AssessStability_ShortCds_FailsBeforeTheImmunostimFold (F2), AnalyzeGc_EqualsTheCanonicalWindowedGcContent (F3) |

---

## 6. Assumption Register

**Total assumptions:** 8 (MUST tests that depend on an assumption: M6/M7 use A4 only through an explicit option; M10(b) uses A5 only for the default enzyme, whose geometry is oracle-confirmed; all expected values are oracle values or hand computations)

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | Start methionine is prepended when the planned protein does not start with M and no signal is used (reported) | S1 |
| A2 | GC window 50 nt, bounds 0.30..0.70, report-only; defaults enclose the published BNT162b2 CDS (0.38..0.66) | S2 |
| A3 | Default uniform linker `GGGGSGGGGS` ((GGGGS)2): S3 states only "glycine/serine linkers (30 bp long)" | M2 uses the oracle's explicit linkers; W2 uses A3 |
| A4 | Default stop = one `TGA`; tandem stops are an option | S3 |
| A5 | Default linearisation BspQI with spacer `C`; spacer rule for other type IIS enzymes; "site directly after the tail" for non-type IIS; always verified by `AssessLinearization` | M9, S9, C1 |
| A6 | Arbitrary deterministic codon source in the oracle (first codon alphabetically) is a test input only | M3, M8-M10 |
| A7 | Junction k list default `[9]` (report only; binding prediction out of scope) | M12, M13 |
| A8 | `IEpitopeOrderer` as the MRNA-EPITOPE-ORDER-001 extension point | S6, INV-12 |

Also recorded in the Evidence file (same eight items).

---

## 7. Open Questions / Decisions

1. **Placement.** The class lives in `Seqeron.Genomics.Annotation` (project-cycle argument, section 2); the MCP tools live in `Seqeron.Mcp.MolTools`. The csproj `Compile Remove` placeholder for `Unit\MolTools\MrnaAssem*.cs` should be removed by whoever lands the first assembler test.
2. **Cross-unit observation (MRNA-IVT-001) - resolved upstream, judged in U8g.** `FindT7Promoters(template, 0)` requires `+1 = G`; AG-initiated templates (BNT162b2, CleanCap AG) have `+1 = A`. The IVT owner merged `FindT7PromoterCores` (17-nt upstream part, +1 purine) and `AssessLinearization` / `AnalyzeTemplate` now use it. The assembler keeps the 17-nt core of `MrnaTailCap` (= `MrnaIvtTemplate.T7PromoterUpstream`) for its one-promoter check and the linear `AssessLinearization` for the geometry: both are already correct for AG starts, `AnalyzeTemplate` would add only termination-signal warnings (scope extension), and `FindT7PromoterCores` would turn a pyrimidine +1 (uncapped, custom 5'UTR) into a missing-promoter Error although `MrnaTailCap.AnalyzeTranscriptionStart` classifies it as the Warning `START_NOT_PURINE`. Not switched.
3. **MRNA-STABILITY-001** (`MrnaStability`): the report slot `Stability` is filled by `MrnaStability.AssessStability` only when `MrnaConstructOptions.AssessStability` is set (default off; a second cubic fold). Tests: `MrnaConstructAssembler_Stability_Tests.cs` (default null, hand sizes, differential against the unit). No stability number is produced by this unit itself.
4. **MRNA-EPITOPE-ORDER-001 WAITS on NEO-RANK-001 (B31).** The assembler takes the order as input; `IEpitopeOrderer` is the only coupling point.
5. **Epitope validity:** only the 20 standard amino acids (as `MrnaLinkerLibrary`); selenocysteine / `X` are refused.
6. **Heuristic scope:** no scoring of immunogenicity, no cleavage prediction, no expression prediction; every issue code is a rule check with its Evidence row.
