# Test Specification: MRNA-TAIL-CAP-001

**Test Unit ID:** MRNA-TAIL-CAP-001
**Area:** MolTools (mRNA construct design)
**Algorithm:** 5' cap compatibility and poly(A) tail design (`MrnaTailCap`)
**Status:** ☑ Implemented (U5 green; U3 TestSpec written before any code; research-grade, alpha, not for clinical or diagnostic use)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

Full extraction, retrieval route and unreachable sources: `docs/Evidence/MRNA-TAIL-CAP-001-Evidence.md` (entries S1..S13).

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| S1 | TriLink CleanCap Reagent AG insert N-7113 (template rule `5' AG 3'`, figure) | 3 | https://www.trilinkbiotech.com/media/productattach/n/7/n7113_insert_v3.pdf | 2026-12-23 |
| S2 | Sikorski 2020 NAR (cap0/cap1/cap2, m7GpppN(m)pG, capping efficiencies) | 1 | https://doi.org/10.1093/nar/gkaa032 | 2026-12-23 |
| S3 | Golojuch 2025 Nat Commun (AG with A-inserted T7 class III φ6.5) | 1 | https://doi.org/10.1038/s41467-025-64257-6 | 2026-12-23 |
| S4 | Henderson 2021 Curr Protoc (CleanCap AG 94 % cap 1; abstract) | 1 | https://doi.org/10.1002/cpz1.39 | 2026-12-23 |
| S5 | BioNTech BNT162b2 3.2.S.1.2 (UK FOI 22-1116): cap analog, 5'-UTR nt 1..53, A30L70 nt 4159..4268 | 2 | https://assets.publishing.service.gov.uk/media/65e702542f2b3bd5107cd85f/FOI_22-1116_-_attachment.pdf | 2026-12-23 |
| S6 | EP 3 167 059 B1 (A30L70, linker GCATATGACT, position/length embodiments, open end) | 2 | https://data.epo.org/publication-server/rest/v1.2/patents/EP3167059NWB1/document.html | 2026-12-23 |
| S7 | Trepotec 2019 RNA (segmented tails, spacers, recombination, PABP 12 A) | 1 | https://doi.org/10.1261/rna.069286.118 | 2026-12-23 |
| S8 | Holtkamp 2006 Blood (A120; unmasked end; abstract) | 1 | https://doi.org/10.1182/blood-2006-04-015024 | 2026-12-23 |
| S9 | Imburgio 2000 Biochemistry (purine requirement, C/U shift to +2, GGG slippage; abstract) | 1 | https://doi.org/10.1021/bi000365w | 2026-12-23 |
| S10 | Kuzmine 2003 JBC (AG template starts predominantly at +2 G; abstract) | 1 | https://doi.org/10.1074/jbc.M208405200 | 2026-12-23 |
| S11 | Grudzien-Nogalska 2007 RNA / Kuhn 2010 Gene Ther (ARCA orientation, G first nucleotide) | 1 | https://doi.org/10.1261/rna.701307 | 2026-12-23 |
| S12 | NCBI nuccore OR134577.1 and PP544446.1 (T7 promoter, AG, 53-nt UTR to ATG) | 2 | https://www.ncbi.nlm.nih.gov/nuccore/OR134577.1 | 2026-12-23 |
| S13 | berthub.eu reverse-engineering article; Stanford (Fire lab) assemblies README (A30(GCATATGACT)A70) | 5 / 4 | https://berthub.eu/articles/posts/reverse-engineering-source-code-of-the-biontech-pfizer-vaccine/ | 2026-12-23 |

### 1.2 Key Evidence Points

1. Cap0 = m7GpppN, Cap1 = m7GpppNm, Cap2 = m7GpppN1mN2m — S2.
2. T7 class III promoter `TAATACGACTCACTATA`; CleanCap AG requires initiating sequence 5' AG 3' at +1 +2 — S1, S3.
3. ARCA (m2 7,3'-O GpppG, Cap0) initiates from G; needs G as the first transcribed nucleotide — S2, S11.
4. Trinucleotide m7GpppN(m)pG: first nucleotide N, second G; capping 80-90 % for purine N, 54-60 % for C/U — S2.
5. T7 needs a purine at +1 (C/U shift to +2 with GTP); +1 GGG gives poly(G) slippage; AG templates start mostly at +2 G — S9, S10.
6. BNT162b2: Cap1 analog `m2 7,3'-O Gppp(m1 2'-O)ApG`, 5'-UTR = nucleotides 1..53 from the transcript's first nucleotide, tail A30L70 = 110 nt — S5.
7. Linker `GCAUAUGACU` (2G 2C 3U 3A) between A30 and A70; stabilises the poly(dA:dT) cassette in E. coli (3-4 % instability vs 50-60 %) without changing translation — S6.
8. Segmented tail: ≥ 2 segments of 40-60 A with spacers of 1-24 nt; A120 recombines in > 50 % of clones; 2x60_6 < 20 %; single G spacer 0 % — S7.
9. PABP binds ≥ 12 A — S7. A120 is the reference tail length — S8, S6. Open (unmasked) 3' end is translated better — S8, S6.

### 1.3 Documented Corner Cases

See Evidence "Documented Corner Cases": GG start with CleanCap AG; pyrimidine first nucleotide; C/U at +1; AG start without AG cap; GGG slippage; masked end; A-initial spacer merging with the segment; single-nucleotide spacers.

### 1.4 Known Failure Modes / Pitfalls

1. A sequence-only analysis cannot know the designer's segmentation when a spacer begins or ends with A (Evidence corner case 3) — S7.
2. Capping efficiency also depends on template and RNA secondary structure (S1 footnote); the library gives compatibility and warnings, not efficiencies.
3. The 40-60 A segment definition (S7) and the A30L70 design (S6) disagree; the library does not treat either as an error.

---

## 2. Canonical Methods Under Test

Proposed API (file `src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaTailCap.cs`, namespace `Seqeron.Genomics.MolTools`, `public static class MrnaTailCap`; XML docs cite the sources and state "research-grade, alpha, not for clinical or diagnostic use"):

```csharp
public enum CapType { None, Cap0, Cap1, Cap2 }
public enum IssueSeverity { Info, Warning, Error }

public sealed record CapAnalogue(string Name, string Notation, CapType CapType,
                                 string RequiredInitiator,   // coding-strand DNA alphabet, e.g. "AG", "G"
                                 char FirstNucleotide);       // 'A','C','G','T' of the first transcribed nucleotide
public sealed record MrnaIssue(string Code, IssueSeverity Severity, string Message);

public sealed record CapStartAnalysis(int PromoterIndex /* 0-based, -1 none */, string Initiator,
    string RequiredInitiator, CapType CapType, bool IsCompatible /* no Error issue */, IReadOnlyList<MrnaIssue> Issues);

public sealed record PolyAElement(int Start /* 1-based */, int Length, string Sequence);
public sealed record PolyATailReport(int Length, IReadOnlyList<int> ARuns, int LongestARun,
    IReadOnlyList<PolyAElement> NonAElements, bool HasOpenThreePrimeEnd, IReadOnlyList<MrnaIssue> Issues);
public sealed record TailCapTemplateReport(CapStartAnalysis Start, PolyATailReport Tail);

public static class MrnaTailCap
{
    public const string T7Promoter = "TAATACGACTCACTATA";
    public const string Bnt162b2Linker = "GCAUAUGACU";
    public static CapAnalogue Arca { get; }               // Cap0, "G"
    public static CapAnalogue CleanCapAG { get; }         // Cap1, "AG"
    public static CapAnalogue CleanCapAG3OMe { get; }     // Cap1, "AG"
    public static CapAnalogue Bnt162b2Analogue { get; }   // Cap1, "AG"
    public static CapAnalogue Trinucleotide(char firstNucleotide, bool with2OMe); // Cap0/Cap1, initiator N+"G"

    public static CapStartAnalysis AnalyzeTranscriptionStart(string templateCodingStrand, CapAnalogue? analogue);

    public static string BuildPolyATail(int length);                                            // An (RNA)
    public static string BuildSegmentedPolyATail(IReadOnlyList<int> segmentLengths, IReadOnlyList<string> spacers); // spacers.Count == segments-1, or 1 (reused)
    public static string BuildBnt162b2PolyATail();                                              // A30 + linker + A70
    public static string ToCodingStrandDna(string tailRna);                                     // U -> T
    public static string ToTemplateStrandDna(string tailRna);                                   // reverse complement (poly(T) read 5'->3')

    public static PolyATailReport AnalyzeTail(string tail);                                     // T accepted as U, case-insensitive
    public static TailCapTemplateReport AnalyzeTemplate(string templateCodingStrand, CapAnalogue? analogue, int tailLength);
}
```

Issue codes (strings, stable): `NO_T7_PROMOTER` (Error), `START_TOO_SHORT` (Error), `INITIATOR_MISMATCH` (Error), `START_NOT_PURINE`, `START_AG_WITHOUT_AG_CAP`, `START_GGG_SLIPPAGE`, `LOW_CAPPING_PYRIMIDINE_FIRST` (Warning); `EMPTY_TAIL`, `INVALID_CHARACTER` (Error); `LONGEST_A_RUN_BELOW_12`, `LONGEST_A_RUN_ABOVE_70`, `MASKED_3_PRIME_END`, `NON_A_ELEMENT_OUTSIDE_21_80`, `NON_A_ELEMENT_PRECEDED_BY_FEWER_THAN_20_A`, `NON_A_ELEMENT_FOLLOWED_BY_FEWER_THAN_20_A` (Warning); `LENGTH_BELOW_120` (Info). Rules are in the Evidence file, "What the library should compute", B and D.

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `AnalyzeTranscriptionStart` | MrnaTailCap | Canonical | cap/initiator compatibility; promoter `TAATACGACTCACTATA` |
| `CapAnalogue` statics, `Trinucleotide` | MrnaTailCap | Canonical | cap type, required initiator |
| `BuildPolyATail`, `BuildSegmentedPolyATail`, `BuildBnt162b2PolyATail` | MrnaTailCap | Canonical | tail builder |
| `ToCodingStrandDna`, `ToTemplateStrandDna` | MrnaTailCap | Canonical | poly(T) template encoding |
| `AnalyzeTail` | MrnaTailCap | Canonical | length, segmentation, diagnostics |
| `AnalyzeTemplate` | MrnaTailCap | Canonical | start + tail on a template (`tailLength` from caller, ASSUMPTION A3) |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | `Build*PolyATail(...).Length` = sum of segment lengths + sum of spacer lengths | Yes | construction; S7 (2) (126, 132, 121), S5 (4) (110) |
| INV-2 | `ToCodingStrandDna(t)` has no `U`; reverse complement of `ToTemplateStrandDna(t)` equals `ToCodingStrandDna(t)`; lengths equal | Yes | Watson-Crick complementarity; oracle (Biopython) |
| INV-3 | `Analyze(Build(...))` `Length` equals the built length; every A lies in exactly one entry of `ARuns` (their sum is the A count; A inside an element, e.g. the three A of the linker, are runs of their own) and `NonAElements` are disjoint and cover every non-A position exactly once | Yes | definition of the report |
| INV-4 | `IsCompatible` is true iff no issue has Severity Error | Yes | API contract |
| INV-5 | Input case and `T`/`U` spelling do not change any report (except the reported strings in upper case) | Yes | contract; S2 (T7 promoter written in DNA) |
| INV-6 | Linker `GCAUAUGACU` has composition 2G 2C 3U 3A and no run of 4 A | Yes | S6 (5), [0026] |
| INV-7 | Analogue required initiator = `FirstNucleotide` + `G` for trinucleotides; `G` alone for ARCA | Yes | S2 (3), S11 |
| INV-8 | The first promoter occurrence defines +1; text before it is ignored | Yes | contract (**ASSUMPTION A-API**, no source defines multi-promoter templates; listed in 6) |

---

## 4. Test Cases

Oracle corpus: `TestData/MrnaTailCap/mrna_tail_cap_oracle.jsonl.gz` via `OracleData.ReadRows("mrna_tail_cap_oracle.jsonl")` (37 rows: 16 `start`, 7 `tail_build`, 14 `tail_analyze`; row ids s1..s14, t1..t14, `record-*`, `bnt162b2-A30L70`, `trepotec-*`). Expected values in rows are from the oracle script (Biopython, parsed records, rule re-implementation) — never from the C# code.

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Analogue cap types | `Arca.CapType`, `CleanCapAG`, `CleanCapAG3OMe`, `Bnt162b2Analogue`, `Trinucleotide('A', true/false)` | Cap0, Cap1, Cap1, Cap1, Cap1/Cap0; ARCA notation `m2 7,3'-O GpppG`; required initiators G, AG, AG, AG, AG | S2 (1, 3), S1 (1), S5 (1), S11 |
| M2 | CleanCap AG start | `P+"AGGCCACC"` | initiator `AG`, compatible, Cap1, no issues (s1) | S1 (2) |
| M3 | CleanCap AG on standard GGG start | `P+"GGGCCACC"` | `INITIATOR_MISMATCH`, `START_GGG_SLIPPAGE`, not compatible (s2) | S1 (2), S5 (2), S9 |
| M4 | ARCA +1 rule | `GGGCCACC` compatible (+ GGG slippage warning); `GGACCACC` compatible no issue; `AGGCCACC` `INITIATOR_MISMATCH` (s3, s12, s4) | as listed; Cap0 | S11, S2 (2) |
| M5 | Published template | the two `record-*` rows (OR134577.1, PP544446.1 excerpt) with `Bnt162b2Analogue` | promoter index 0, initiator `AG`, compatible, no issues; the excerpt's +1..before ATG is 53 nt (`utrLength`) | S12, S5 (3) |
| M6 | Start warnings without cap | s5 (GGG), s6 (CGG), s7 (AGG) with `null` analogue | `START_GGG_SLIPPAGE`; `START_NOT_PURINE`; `START_AG_WITHOUT_AG_CAP`; all compatible; cap type None | S9, S10 |
| M7 | Pyrimidine first nucleotide | s8 `P+"TGGCCACC"`, `Trinucleotide('T', true)` | compatible, `LOW_CAPPING_PYRIMIDINE_FIRST` | S2 (4) |
| M8 | Start errors and promoter search | s9 no promoter, s10 `P+"A"`, s11 lower case, s13 GG trinucleotide, s14 prefix before promoter | `NO_T7_PROMOTER` (index -1); `START_TOO_SHORT`; case-insensitive, compatible; compatible; promoter index 4 | S1 (2) (promoter definition); handling per INV-5, INV-8 |
| M9 | BNT162b2 tail | `BuildBnt162b2PolyATail()` equals oracle row `bnt162b2-A30L70` (A30 + `GCAUAUGACU` + A70, 110 nt); `Bnt162b2Linker` composition | exact string; length 110 = 4268-4159+1 | S6 (5), S5 (4), S13 |
| M10 | Segmented formats | `BuildSegmentedPolyATail` for `[120]`, `[60,60]+AUGCAU`, `[40,40,40]+AUGCAU` (one spacer reused), `[60,60]+C/G/U` equals the `trepotec-*` rows | lengths 120, 126, 132, 121 and exact strings | S7 (2) |
| M11 | Template encoding | `ToCodingStrandDna`/`ToTemplateStrandDna` of A30L70 and of the `trepotec-*` rows | coding strand has T for U; template strand = `T70 AGTCATATGC T30` for A30L70 and equals the oracle `templateStrandDna` | Watson-Crick; Biopython oracle; hand computation in Evidence |
| M12 | Tail analysis, BNT162b2 | t1 (and t8 with T) | length 110, longest A 70, one element at 31 length 10 `GCAUAUGACU`, open end, issues = [`LENGTH_BELOW_120` (Info)] | S6 (3, 5), S5 (4) |
| M13 | Tail analysis, homopolymers | t2 A120, t11 A100, t3 A64, t4 A5 | issue sets as in the corpus (`LONGEST_A_RUN_ABOVE_70`, `LENGTH_BELOW_120`, `LONGEST_A_RUN_BELOW_12`) | S6 (2), S7 (3, 4), S8, A1 |
| M14 | Masked end | t5 `A30 L A70 GCUAGC` | `MASKED_3_PRIME_END`, `HasOpenThreePrimeEnd == false`, element at 111 outside 21..80, followed by 0 A | S8, S6 [0034]-[0035] |
| M15 | Linker position / flank rules | t9 (A10 L A100), t10 (A85 L A25), t13 (A40 L A10), t14 (two linkers), t12 (A60 + `AUGCAU` + A60) | issue sets and element positions exactly as in the corpus rows | S6 [0020]-[0022], [0026]; A2; Evidence corner case 3 |
| M16 | Invalid input | t6 empty, t7 `XYZ`; builder with length 0, negative segment, empty segment list, spacer count not in {1, segments-1}, spacer with invalid characters; `null` arguments | tail report `EMPTY_TAIL` / `INVALID_CHARACTER`; `ArgumentOutOfRangeException` / `ArgumentException` / `ArgumentNullException` | input contract; S7 (2) segment definition |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Round trip | `AnalyzeTail(BuildSegmentedPolyATail([60,60],["G"]))` | `Length` 121, element `G` at 61 flagged preceded 60, followed 60 (no flank warning) | INV-3; S7 (3) |
| S2 | Template | `AnalyzeTemplate(P + "AGG..." + tail, CleanCapAG, 110)`; template whose last nucleotide is not A | Start compatible, Tail A30L70 report; masked-end warning for the non-A end | S6 [0034]; A3 |
| S3 | Length info | `LENGTH_BELOW_120` present for A30L70, absent for A120 (A120 gets only the A>70 warning) | | S8 |
| S4 | Invariants INV-2/INV-3 on every oracle `tail_build` row | reverse complement of template strand = coding strand; run/element coverage | | construction |
| S5 | Trinucleotide initiators | `Trinucleotide('G', false)` initiator `GG` Cap0; `'C'` low-capping warning; invalid nucleotide -> `ArgumentException` | | S2 (3, 4) |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Data-driven sweep | iterate all oracle rows once, assert every `issues` set equal | all 37 rows pass | duplicates M2..M15 by design as a corpus guard |
| C2 | Monotonicity | increasing the leading A run of `A_n L A70` from 1 to 25 removes `NON_A_ELEMENT_PRECEDED_BY_FEWER_THAN_20_A` exactly at n = 20 and `OUTSIDE_21_80` at n = 20 | threshold at 20 | S6 [0020]-[0021] |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- New unit: `grep -ril "MrnaTailCap\|polyA\|cap0\|cap1" tests/` finds no test for this API; the proposed file is `tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaTailCap_Tests.cs` (the checklist row names `CapAndPolyATail_Tests.cs (proposed)`; the repo convention `<Class>_<Method>_Tests.cs` is followed: `MrnaTailCap_AnalyzeTranscriptionStart_Tests.cs`, `MrnaTailCap_PolyATail_Tests.cs`).
- The embedded-resource line `TestData\MrnaTailCap\*.jsonl.gz` must be added to `Seqeron.Genomics.Tests.csproj` in phase U4 (the csproj embeds corpora explicitly).

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1..M16, S1..S5, C1..C2 | ❌ Missing | no code yet (red phase) |

### 5.3 Consolidation Plan

- **Canonical files:** `Unit/MolTools/MrnaTailCap_AnalyzeTranscriptionStart_Tests.cs` (M1..M8, S5), `Unit/MolTools/MrnaTailCap_PolyATail_Tests.cs` (M9..M16, S1..S4, C1..C2).
- **Remove:** nothing.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `MrnaTailCap_AnalyzeTranscriptionStart_Tests.cs` | start validation, analogues | to be filled in U4 |
| `MrnaTailCap_PolyATail_Tests.cs` | builder, encoding, analysis | to be filled in U4 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1-23 | M1..M16, S1..S5, C1..C2 | ❌ | write in U4 | pending |

**Total items:** 23
**✅ Done:** 0 | **⛔ Blocked:** 0 | **Remaining:** 23 (filled by U4/U5)

### 5.6 Post-Implementation Coverage

To be completed after U5.

---

## 6. Assumption Register

**Total assumptions:** 4

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | `LONGEST_A_RUN_ABOVE_70`: threshold 70 is the longest contiguous A tract reported stable in the opened sources; the true boundary between 70 and 120 is not measured there (Evidence A1) | M13, t2, t9, t10, t11 |
| A2 | The non-A element must lie wholly inside positions 21..80 (reading of EP3167059 [0020]) (Evidence A2) | M15 |
| A3 | `AnalyzeTemplate` takes the tail length from the caller; no automatic tail delimiting (Evidence A3) | S2 |
| A-API | First promoter occurrence defines +1 (INV-8); `AnalyzeTail` classifies a spacer's A as part of the neighbouring A run | M8 (s14), M15 (t12) |

## 7. Open Questions / Decisions

1. Phosphorothioate ARCAs (beta-S-ARCA, S11) and Cap2 analogues are described in the sources but excluded from v1 (no template-rule difference from ARCA beyond the +1 G; no sourced start-validation behaviour); revisit with MRNA-ASSEMBLE-001.
2. The "AU" and "GG" CleanCap reagents appear in S1 only as product names; the generic `Trinucleotide(N, 2'-O-Me)` follows S2 (m7GpppN(m)pG, second nucleotide G), and `Trinucleotide('T', true)` is the `UG` initiator. No capping percentages other than those in S1/S2/S4 are asserted.
3. A bundle with the MRNA-IVT-001 unit (linearization site, T7 terminator, restriction-site screen, `AarI`/type IIS open-end design) is expected: this unit only reports the open 3' end of the supplied template.
4. MCP tools (U7): `mrna_cap_start_check`, `mrna_polya_build`, `mrna_polya_analyze` (read-only), in the server that hosts the other MolTools mRNA tools (decided by the batch lead).
