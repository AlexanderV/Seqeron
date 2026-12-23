# Test Specification: MRNA-UTR-001

**Test Unit ID:** MRNA-UTR-001
**Area:** MolTools (mRNA construct design)
**Algorithm:** 5'UTR / 3'UTR design - published UTR library, Kozak context, upstream-AUG / uORF scan, miRNA target-site screen, 5'UTR structure check
**Status:** ☐ In Progress
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use.

Evidence: `docs/Evidence/MRNA-UTR-001-Evidence.md` (sources E1-E17, datasets D1-D5, assumptions A1-A7).
Oracle: `tools/review/oracles/B32/mrna_utr_oracle.py` -> `tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaUtr/mrna_utr_oracle.jsonl.gz` (loaded through `Helpers/OracleData`; row kinds `element`, `alignment`, `crosscheck`, `utr5_scan`, `utr3_aug`, `synthetic_scan`, `kozak_case`, `structure`, `mirna`, `mirna_sites`, `mirna_design`, `fact`, `meta`).

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| E1 | Kozak 1987, NAR 15:8125 (abstract) | 1 | https://doi.org/10.1093/nar/15.20.8125 | 2026-12-23 |
| E2 | Kozak 1991, J Cell Biol 115:887 (abstract) | 1 | https://doi.org/10.1083/jcb.115.4.887 | 2026-12-23 |
| E3 | Kozak 1997, EMBO J 16:2482 (abstract) | 1 | https://doi.org/10.1093/emboj/16.9.2482 | 2026-12-23 |
| E4 | Noderer 2014, Mol Syst Biol 10:748 (full text) | 1 | https://doi.org/10.15252/msb.20145136 | 2026-12-23 |
| E5 | Johnstone 2016, EMBO J 35:706 (full text) | 1 | https://doi.org/10.15252/embj.201592759 | 2026-12-23 |
| E6 | Calvo 2009, PNAS 106:7507 (abstract) | 1 | https://doi.org/10.1073/pnas.0810916106 | 2026-12-23 |
| E7 | Kozak 1986, PNAS 83:2850 (abstract) | 1 | https://doi.org/10.1073/pnas.83.9.2850 | 2026-12-23 |
| E8 | Babendure 2006, RNA 12:851 (abstract) | 1 | https://doi.org/10.1261/rna.2309906 | 2026-12-23 |
| E9 | WHO INN 11889, BNT162b2 sequence document | 2 | https://berthub.eu/articles/11889.doc | 2026-12-23 |
| E10 | Moderna mRNA-1273 3.2.S.1.2 Structure (UK FOI 22/1004) | 2 | https://assets.publishing.service.gov.uk/media/659e8576e96df5000df843c2/FOI_22-1004_PDF_attachment___2_.pdf | 2026-12-23 |
| E11 | GenBank PP544446.1, PP544445.1 | 2 | https://www.ncbi.nlm.nih.gov/nuccore/PP544446.1 | 2026-12-23 |
| E12 | Xia 2021, Vaccines 9:734 | 2 | https://doi.org/10.3390/vaccines9070734 | 2026-12-23 |
| E13 | Orlandini von Niessen 2019, Mol Ther 27:824 | 1 | https://doi.org/10.1016/j.ymthe.2018.12.011 | 2026-12-23 |
| E14 | RefSeq NM_000558.5, NM_000517.6, NM_000518.5, NM_001130.6; NC_012920.1 | 1 | https://www.ncbi.nlm.nih.gov/nuccore/NM_000558.5 | 2026-12-23 |
| E15 | miRBase mature.fa; Brown 2006 Nat Med 12:585 (abstract); Jain 2018 Nucleic Acid Ther 28:285 | 1 | https://mirbase.org/download/mature.fa ; https://doi.org/10.1038/nm1398 ; https://doi.org/10.1089/nat.2018.0734 | 2026-12-23 |
| E17 | ViennaRNA 2.8.0 `RNA.fold` (reference implementation) | 3 | https://www.tbi.univie.ac.at/RNA/ | 2026-12-23 |

### 1.2 Key Evidence Points

1. Vertebrate consensus GCC GCCA/GCCAUGG; purine at -3 in 97% of mRNAs; upstream AUG = any AUG before the CDS start - E1.
2. G at +4 augments recognition; the context does not generally extend beyond +4 - E3. Rule of thumb: efficient start = -3R and +4G; neither = weakest class - E4.
3. uORF = AUG..stop closed before the CDS AUG; oORF = start upstream, stop downstream of the CDS AUG; Calvo: out-of-frame start codon - E5, E6.
4. A hairpin of about -50 kcal/mol blocks scanning (85-95% loss), -30 kcal/mol at the AUG does not; near the cap efficiency falls abruptly between -25 and -35 - E7, E8.
5. BNT162b2 UTRs: 5'UTR 52 nt (alpha-globin derived, optimised Kozak), 3'UTR 295 nt = AES segment 136 nt + mtRNR1 segment 139 nt - E9, E11, E12, E13, E14.
6. mRNA-1273 UTRs: 5'UTR 56 nt (Warren 2010 derived, GC-rich near the start), 3'UTR 116 nt (HBA1 derived, two stop codons added, one AUG removed) - E10.
7. miRNA detargeting = perfectly complementary sites for miR-122 / miR-142 in the 3'UTR - E15.

### 1.3 Documented Corner Cases

Upstream AUG in or out of frame both count (E1); closed uORF vs overlapping oORF (E5); +4G/+5U exception (E3, E4); mRNA-1273 3'UTR 116 vs 119 nt (E10); plasmid records end 5 nt before the WHO 3'UTR end (E11); AES segment has two substitutions (E12, E14).

### 1.4 Known Failure Modes / Pitfalls

1. Treating the rule-of-thumb class as a quantitative efficiency - E4 pt 3 (cooperativity; PWM supplement unreachable, BLOCKED).
2. Applying hairpin thresholds measured on single designed hairpins to a whole-window MFE - Evidence A5.
3. Using the natural HBB 3'UTR as if it were the hBg element of Holtkamp 2006 / Orlandini 2019 (their fragment is not opened) - Evidence BLOCKED table.

---

## 2. Canonical Methods Under Test (proposed API)

New file `src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaUtrDesign.cs`, namespace `Seqeron.Genomics.MolTools`. XML summaries state "research-grade, alpha, not for clinical or diagnostic use" and cite the sources. Sequences accepted in either alphabet (T = U) and any case (`SequenceCase.ToUpperRna`); library sequences are exposed in the DNA alphabet.

```csharp
public enum UtrPart { FivePrime, ThreePrime }

/// 0-based, end-exclusive span inside an element, with the identity to the natural gene (E14).
public sealed record UtrSegment(string Name, int Start, int End, string Reference, int Identities, int AlignedLength);

public sealed record UtrElement(
    string Id,                       // "BNT162b2_5UTR", "BNT162b2_3UTR", "mRNA-1273_5UTR", "mRNA-1273_3UTR", "HBA1_5UTR", ... (Dataset D1)
    UtrPart Part,
    string Sequence,                 // DNA alphabet, exactly the oracle row
    string Source,                   // citation + coordinates, non-empty
    IReadOnlyList<UtrSegment> Segments);

public enum KozakStrength { Weak, Adequate, Strong }                    // neither / one of / both of -3R and +4G (A1)
public sealed record KozakContext(
    int AugIndex,                    // 0-based index of the A of the AUG
    string Context,                  // -6..-1 + AUG + +4,+5, '-' for positions that do not exist (A2); RNA alphabet
    char? MinusThree, char? PlusFour,
    KozakStrength Strength,
    int ConsensusMatches,            // -6..-1 vs GCCRCC plus +4 = G, 0..7 (Kozak 1987)
    int NodererMotifMatches);        // -6..-1 vs RYMRMV, +4 = G, +5 = C, 0..8 (Noderer 2014)

public enum UpstreamAugKind { UpstreamOrf, OverlappingOrf, InFrameExtension }       // A3
public sealed record UpstreamAug(
    int Start,                       // 0-based index of the AUG in the 5'UTR
    int Frame,                       // (utrLength - Start) mod 3; 0 = in frame with the CDS
    int? StopEnd,                    // 0-based end-exclusive of the first in-frame stop in UTR+CDS; null = none
    UpstreamAugKind Kind,
    KozakContext Context);

public enum StructureRisk { Low, TransitionBand, High, Blocking }
public sealed record FivePrimeStructureCheck(
    double MfeUtr, string DotBracketUtr,
    double MfeWithCdsHead, string DotBracketWithCdsHead, int CdsHeadLength,
    StructureRisk Risk);             // classified from the more stable of the two MFEs

public sealed record FivePrimeUtrReport(
    string Utr, KozakContext Kozak, IReadOnlyList<UpstreamAug> UpstreamAugs, FivePrimeStructureCheck Structure);

public sealed record MiRnaSiteScreen(string MiRnaName, IReadOnlyList<MiRnaAnalyzer.TargetSite> Sites);

public static class MrnaUtrDesign
{
    public static IReadOnlyList<UtrElement> Library { get; }
    public static UtrElement? Find(string id);                                              // case-insensitive, null if absent

    public static KozakContext ScoreKozak(string sequence, int augIndex);                   // AUG must be at augIndex
    public static KozakContext ScoreKozak(string fivePrimeUtr, string cds);                 // AUG = first codon of cds; context spans the junction
    public static IReadOnlyList<UpstreamAug> FindUpstreamAugs(string fivePrimeUtr, string cds);
    public static StructureRisk ClassifyStructureEnergy(double mfeKcalPerMol);
    public static FivePrimeStructureCheck CheckFivePrimeStructure(string fivePrimeUtr, string cds, int cdsHeadLength = 30);
    public static FivePrimeUtrReport AnalyzeFivePrimeUtr(string fivePrimeUtr, string cds);

    public static IReadOnlyList<MiRnaSiteScreen> ScreenMiRnaSites(string threePrimeUtr, IReadOnlyList<MiRnaAnalyzer.MiRna> miRnas, double minScore = 0.0);
    public static string DesignTargetSites(MiRnaAnalyzer.MiRna miRna, int copies, string spacer = "");   // reverse complement of the mature miRNA x copies (Jain 2018), joined by spacer; RNA alphabet
}
```

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `Library`, `Find` | MrnaUtrDesign | Canonical | oracle rows D1, segments E14 |
| `ScoreKozak` (both) | MrnaUtrDesign | Canonical | E1, E3, E4 |
| `FindUpstreamAugs` | MrnaUtrDesign | Canonical | E1, E5, E6 |
| `ClassifyStructureEnergy`, `CheckFivePrimeStructure`, `AnalyzeFivePrimeUtr` | MrnaUtrDesign | Canonical (fold itself Delegate: `RnaSecondaryStructure.CalculateMfeStructure`) | E7, E8, E17 |
| `ScreenMiRnaSites` | MrnaUtrDesign | Delegate | `MiRnaAnalyzer.FindTargetSites`; 1-2 tests prove delegation (the site logic is covered by the MiRnaAnalyzer tests) |
| `DesignTargetSites` | MrnaUtrDesign | Canonical | E15 (Jain 2018) |

Thresholds of `ClassifyStructureEnergy` (E7, E8, A5, A7): `Blocking` if MFE <= -50.0; `High` if -50.0 < MFE <= -35.0; `TransitionBand` if -35.0 < MFE <= -25.0; `Low` if MFE > -25.0.

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Every `Library` sequence equals the oracle row of the same id; alphabet ACGT only; non-empty `Source` | Yes | E9, E10, E14, D1 |
| INV-2 | Every `UtrSegment` lies inside its element (0 <= Start < End <= length), `Identities <= AlignedLength == End - Start` | Yes | E14 |
| INV-3 | `FindUpstreamAugs` returns exactly the AUG triplets of the 5'UTR (count = occurrences of AUG in the UTR, overlapping occurrences counted), in increasing `Start` | Yes | E1 pt 4 |
| INV-4 | `Frame == (len(UTR) - Start) mod 3`; `Kind == UpstreamOrf` iff the first in-frame stop ends at or before len(UTR); else `InFrameExtension` iff Frame == 0, else `OverlappingOrf` | Yes | E5 pt 2, E6 pt 1, A3 |
| INV-5 | `Strength` is `Strong` iff MinusThree in {A,G} and PlusFour == G; `Adequate` iff exactly one holds; else `Weak` | Yes | E4 pt 2, A1 |
| INV-6 | 0 <= ConsensusMatches <= 7; 0 <= NodererMotifMatches <= 8; a perfect GCCACC-AUG-G context has 7 and 7 | Yes | E1, E4 |
| INV-7 | T and U, upper and lower case give identical results | Yes | repository convention (no biology source) |
| INV-8 | `ScreenMiRnaSites` returns exactly `MiRnaAnalyzer.FindTargetSites` for each miRNA, in input order | Yes | delegation (reuse rule) |
| INV-9 | `DesignTargetSites(m, n, s)` has length n*len(m) + (n-1)*len(s), and contains the reverse complement of the whole mature miRNA n times | Yes | E15 (Jain 2018) |
| INV-10 | `ClassifyStructureEnergy` is monotone: a lower MFE never gives a lower risk class | Yes | E7, E8 |

---

## 4. Test Cases

Oracle rows are read through `Helpers/OracleData.ReadRows("mrna_utr_oracle.jsonl")`; expected values are the rows (independent script), the hand computations of Evidence D2/D3, or the published numbers cited per row.

### 4.1 MUST Tests (Required - every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | BNT162b2 UTRs | `Find("BNT162b2_5UTR")` / `Find("BNT162b2_3UTR")` | equal oracle rows (52 nt `GAATAAAC...CCACC`; 295 nt); `Part` correct | E9, E11, D1 |
| M2 | BNT162b2 vs GenBank | oracle `crosscheck` rows PP544446.1 / PP544445.1: 5'UTR equal, first 290 nt of 3'UTR equal | library 5'UTR and the 290-nt prefix of the library 3'UTR equal the records' flanks | E11 |
| M3 | AES / mtRNR1 segments | segments of `BNT162b2_3UTR` | AES [6,142) 136 nt, 134/136 identities vs NM_001130.6; mtRNR1 [142,281) 139 nt, 139/139 vs NC_012920.1 | E9 pt 1, E12 pt 3, E13 pt 1, E14 pt 2 |
| M4 | mRNA-1273 UTRs | `Find("mRNA-1273_5UTR")` / `("mRNA-1273_3UTR")` | equal oracle rows (56 nt, 116 nt); 3'UTR starts `TAATAG`, contains no ATG | E10 pts 1-4 |
| M5 | Globin UTRs | HBA1, HBA2, HBB 5'/3'UTR | equal oracle rows; lengths 37/111, 37/110, 50/134; HBA1 5'UTR == HBA2 5'UTR; HBA1 3'UTR has one ATG at index 18, HBB at 76 | E12 pt 1, E14 pts 1, 3 |
| M6 | Library hygiene | every element: ACGT only, non-empty Source, unique Id; `Find` is case-insensitive, unknown id null; no element for the BLOCKED items (hBg of Holtkamp/Orlandini, 2hBg) | holds; `Library.Count == 10` (5 five-prime + 5 three-prime) | INV-1, Evidence BLOCKED table |
| M7 | No upstream AUG in library leaders | `FindUpstreamAugs(5'UTR, real CDS head)` for the five library 5'UTRs | empty | E12 pt 4, E14 pt 3, oracle `utr5_scan` |
| M8 | Upstream AUG scan (hand computed) | the five synthetic cases S1-S5 of Evidence D2 | S1 none; S2 one AUG at 2, frame 2, StopEnd 11, UpstreamOrf; S3 AUG at 1, frame 0, StopEnd null, InFrameExtension; S4 AUG at 2, frame 2, null, OverlappingOrf; S5 AUG at 0 (frame 2, null, OverlappingOrf) and at 5 (frame 0, StopEnd 11, UpstreamOrf) | E1 pt 4, E5 pt 2, E6 pt 1, D2 |
| M9 | Kozak class on real starts | `ScoreKozak(5'UTR, cds)` for the five library leaders with their native CDS | BNT162b2 and mRNA-1273: A at -3, U at +4, Adequate, ConsensusMatches 6, Noderer 6; HBA1, HBA2, HBB: A, G, Strong, 6, 6 | E3 pt 1, E4 pt 2, oracle `utr5_scan` |
| M10 | Kozak match counts | the eight `kozak_case` rows of Evidence D3 (including truncated contexts) | class, ConsensusMatches, NodererMotifMatches equal the rows; `GCCACCAUGG` = Strong 7/7 | E1 pt 1, E4 pt 1, D3 |
| M11 | Kozak context string | `Context` for `GCCACCAUGG` is `GCCACCAUGG` (-6..-1,AUG,+4; +5 = '-'); for `CCAUGG` it is `----CC` + `AUG` + `G-` | exact strings | A2, D3 |
| M12 | miRNA design (perfect sites) | `DesignTargetSites` for miR-122-5p, miR-142-3p, miR-142-5p, miR-21-5p, miR-34a-5p (miRBase sequences from the oracle rows), 1 copy, flanked by `GCGCGC`/`CGCGCG` by the test | equals the oracle `mirna_design` UTR; `ScreenMiRnaSites` returns 8mer (nt 1 = U: 122, 142-3p, 21, 34a) and 7mer-m8 (142-5p, nt 1 = C) at the oracle Start/End | E15, D5 |
| M13 | miRNA screen of library 3'UTRs | `ScreenMiRnaSites` over the five 3'UTRs with the five miRNAs | equals oracle `mirna_sites`: no site for miR-122-5p, miR-142-3p, miR-142-5p; one 7mer-A1 of miR-21-5p at 237..243 in `BNT162b2_3UTR`; none otherwise | E15, D5 |
| M14 | Delegation | `ScreenMiRnaSites(utr, {m})[0].Sites` sequence-equals `MiRnaAnalyzer.FindTargetSites(utr, m, 0)` on a UTR with an 8mer, a 7mer-A1 and a 6mer | equal | INV-8 |
| M15 | Structure vs ViennaRNA | `CheckFivePrimeStructure` for BNT162b2, mRNA-1273, HBA1, HBB leaders (CDS head 30 nt) | `MfeUtr` and `MfeWithCdsHead` within 3.0 kcal/mol of the oracle `structure` rows (-9.2/-17.4, -2.8/-13.5, -10.2/-19.1, -10.1/-19.5); all `Risk == Low`; dot-bracket valid and same length | E17, D4; tolerance as in MRNA-IVT-001 M5 (two Turner implementations) |
| M16 | Structure thresholds | `ClassifyStructureEnergy` at -24.9, -25.0, -34.9, -35.0, -49.9, -50.0, -50.1 and at 0 | Low, TransitionBand, TransitionBand, High, High, Blocking, Blocking; Low | E7 pt 1, E8 pt 2, A7 |
| M17 | Input validation | null / empty UTR where not allowed, empty CDS, CDS shorter than 3 or not starting with AUG, characters outside ACGTU, `augIndex` not at an AUG, `copies < 1`, null miRNA list | `ArgumentException` / `ArgumentNullException` / `ArgumentOutOfRangeException` as documented; empty 5'UTR is valid (no upstream AUG) | repository convention; E1 (an AUG must exist to score) |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Alphabet and case | M8 / M10 inputs as DNA lower case | identical results | INV-7 |
| S2 | AUG at index 0 and overlapping AUGs | `AUGAUG` 5'UTR | two AUGs at 0 and 3 (INV-3 overlapping counted) | E1 pt 4 |
| S3 | CDS with an immediate stop | CDS `AUGUAA`, UTR with in-frame AUG | StopEnd after the CDS stop; InFrameExtension | E5 |
| S4 | WHO vs plasmid | oracle `crosscheck`: `second_stop == "TGA"`, `utr5_equals_who`, `utr3_prefix_len_equal == 290` | holds | E11 |
| S5 | HBA1 -> mRNA-1273 AUG removal | oracle alignment row: 108/110 identities; `HBA1_3UTR` has an ATG that `mRNA-1273_3UTR` lacks | holds | E10 pt 2, E14 |
| S6 | Report composition | `AnalyzeFivePrimeUtr` = the pieces of `ScoreKozak`, `FindUpstreamAugs`, `CheckFivePrimeStructure` | equal | INV |
| S7 | DesignTargetSites with spacer and copies | 3 copies, spacer `AAAA` | length and content per INV-9; screen finds 3 sites | E15 |
| S8 | Immutability | `Library` and result lists read-only; repeated calls equal | holds | design |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Frame arithmetic under prefixing | prepend `3k` non-AUG, non-stop nt to a 5'UTR | frames and kinds unchanged, starts shifted by 3k | INV-4 |
| C2 | Strength monotone in matches | for the oracle `kozak_case` rows, Strong implies ConsensusMatches >= 3 given -3 and +4 are counted | holds | INV-5/6 |
| C3 | INV-10 sweep | grid of MFE values | monotone risk | INV-10 |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No tests for 5'/3'UTR design exist; the unit is new. Neighbours: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/` (MrnaSignal, MrnaIvtTemplate). Delegates are tested elsewhere: `MiRnaAnalyzer` site finder in `Unit/Annotation`, `RnaSecondaryStructure` in `Unit/Analysis`.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| Library (M1-M6, S4, S5) | ❌ Missing | new |
| Upstream AUG (M7, M8, S2, S3, C1) | ❌ Missing | new |
| Kozak (M9-M11, C2) | ❌ Missing | new |
| miRNA screen (M12-M14, S7) | ❌ Missing | delegate; site logic covered by MiRnaAnalyzer tests |
| Structure (M15, M16, C3) | ❌ Missing | delegate fold |
| Validation / invariants (M17, S1, S6, S8) | ❌ Missing | new |

### 5.3 Consolidation Plan

- **Canonical files:** `Unit/MolTools/MrnaUtrDesign_Library_Tests.cs` (M1-M6, S4, S5), `MrnaUtrDesign_UpstreamAug_Tests.cs` (M7, M8, S2, S3, C1), `MrnaUtrDesign_Kozak_Tests.cs` (M9-M11, C2), `MrnaUtrDesign_MiRnaScreen_Tests.cs` (M12-M14, S7), `MrnaUtrDesign_Structure_Tests.cs` (M15, M16, S6, C3), validation M17/S1/S8 in the file of the method concerned; shared oracle reader `MrnaUtrDesign_OracleRows.cs` (same pattern as `MrnaIvtTemplate_OracleRows.cs`).
- **Remove:** nothing.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| MrnaUtrDesign_Library_Tests.cs | M1-M6, S4, S5 | to be filled in U4 |
| MrnaUtrDesign_UpstreamAug_Tests.cs | M7, M8, S2, S3, C1 | to be filled in U4 |
| MrnaUtrDesign_Kozak_Tests.cs | M9-M11, C2 | to be filled in U4 |
| MrnaUtrDesign_MiRnaScreen_Tests.cs | M12-M14, S7 | to be filled in U4 |
| MrnaUtrDesign_Structure_Tests.cs | M15, M16, S6, C3 | to be filled in U4 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1-6 | all rows of §5.2 | ❌ | to be written in U4 (red), made green in U5 | ☐ open |

**Total items:** 6
**✅ Done:** 0 | **⛔ Blocked:** 0 | **Remaining:** 6 (the unit is at phase U3; no code yet)

### 5.6 Post-Implementation Coverage

To be completed after U5.

---

## 6. Assumption Register

**Total assumptions:** 7 (Evidence A1-A7); none of the MUST rows rests only on an assumption, but the following carry one:

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | Labels strong/adequate/weak for the -3R/+4G rule-of-thumb classes | M9, M10, INV-5 |
| A2 | A context position before the 5' end is a non-match and shown as '-' | M10, M11 |
| A3 | `InFrameExtension` label for an in-frame upstream AUG with no stop before the CDS | M8, INV-4 |
| A4 | Number of detargeting copies and the spacer are caller inputs (not sourced) | M12, S7 |
| A5 | Whole-window MFE used as a proxy for the hairpin energies of E7/E8 | M15, M16 |
| A6 | 30 nt of CDS in the second structure window | M15 |
| A7 | Threshold boundaries inclusive on the more stable side (-25, -35, -50 belong to the more severe class) | M16 |

---

## 7. Open Questions / Decisions

1. BLOCKED, owner hand-off if wanted: Noderer 2014 Supplementary Table S1 (numeric mono-/dinucleotide PWM) would allow a quantitative Kozak score; Orlandini 2019 supplement and Jain 2018 Table S1 would give the paper's own hBg / miRts sequences. Neither is needed for the rule-based unit.
2. Whether the library should also expose the vaccine poly(A) / cap (E9 pt 1): out of scope here, they belong to MRNA-TAIL-CAP-001 (already in the branch).
3. MCP exposure (phase U7) of `AnalyzeFivePrimeUtr` and `ScreenMiRnaSites` in `Seqeron.Mcp.MolTools`: decided in U7.
