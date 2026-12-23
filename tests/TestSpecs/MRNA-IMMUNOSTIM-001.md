# Test Specification: MRNA-IMMUNOSTIM-001

**Test Unit ID:** MRNA-IMMUNOSTIM-001
**Area:** MolTools (mRNA construct design)
**Algorithm:** Innate-immune-sensing risk profile of an IVT mRNA sequence — TLR7/8 ssRNA stimulatory motifs, unmodified-uridine content versus nucleoside modification, RIG-I / MDA5 dsRNA risk from the folded sequence (long uninterrupted helix, 5'-end panhandle, 3'-end self-priming), CpG content
**Status:** ☐ In Progress (phases U1-U3: sources, oracle, spec; no code yet)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use.

---

## 1. Evidence Summary

Evidence file: `docs/Evidence/MRNA-IMMUNOSTIM-001-Evidence.md` (cited below as `Ev-<source>`; `D1..D8` = its hand computations).
Oracle: `tools/review/oracles/B32/mrna_immunostim_oracle.py` -> `TestData/MrnaImmunostim/mrna_immunostim_oracle.jsonl.gz` (36 rows, kinds `motif`, `fold`, `cpg`; ViennaRNA 2.8.0 `RNA.fold`, Python regex, NCBI OR134577.1 / NC_001604.1), loaded through `Helpers/OracleData`. The `EmbeddedResource` line is already in `Seqeron.Genomics.Tests.csproj`.

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Heil et al. 2004 Science 303:1526 (abstract; RNA40 20-mer from two open documents) | 1 (sequence: 4) | https://doi.org/10.1126/science.1093620 | 2026-12-23 |
| 2 | Diebold et al. 2004 Science 303:1529 (abstract) | 1 | https://doi.org/10.1126/science.1093616 | 2026-12-23 |
| 3 | Hornung et al. 2005 Nat Med 11:263 (abstract; 9-mer from three secondary quotations) | 1 (sequence: 4) | https://doi.org/10.1038/nm1191 | 2026-12-23 |
| 4 | Judge et al. 2005 Nat Biotechnol 23:457 (secondary quotation only) | 4 | via https://doi.org/10.1186/1471-2172-10-40 and PMC5362589 | 2026-12-23 |
| 5 | Forsbach et al. 2008 J Immunol 180:3729 (abstract only; motifs unreachable) | 1 | https://doi.org/10.4049/jimmunol.180.6.3729 | 2026-12-23 |
| 6 | Tanji 2015 NSMB 22:109; Krüger 2015 EMBO Rep 16:1656 | 1 | https://doi.org/10.1038/nsmb.2943 ; https://doi.org/10.15252/embr.201540861 | 2026-12-23 |
| 7 | Karikó et al. 2005 Immunity 23:165 (abstract) | 1 | https://doi.org/10.1016/j.immuni.2005.06.008 | 2026-12-23 |
| 8 | Karikó et al. 2008 Mol Ther 16:1833 (abstract) | 1 | https://doi.org/10.1038/mt.2008.200 | 2026-12-23 |
| 9 | Karikó et al. 2011 NAR 39:e142 (full text) | 1 | https://doi.org/10.1093/nar/gkr695 | 2026-12-23 |
| 10 | Baiersdörfer et al. 2019 Mol Ther Nucleic Acids 15:26 (full text) | 1 | https://doi.org/10.1016/j.omtn.2019.02.018 | 2026-12-23 |
| 11 | Mu, Greenwald, Ahmad, Hur 2018 NAR 46:5239 (full text) | 1 | https://doi.org/10.1093/nar/gky177 | 2026-12-23 |
| 12 | Gholamalipour, Karunanayake Mudiyanselage, Martin 2018 NAR 46:9253 (full text) | 1 | https://doi.org/10.1093/nar/gky896 | 2026-12-23 |
| 13 | Hornung et al. 2006 Science 314:994; Schlee et al. 2009 Immunity 31:25 (abstracts) | 1 | https://doi.org/10.1126/science.1132505 ; https://doi.org/10.1016/j.immuni.2009.05.008 | 2026-12-23 |
| 14 | Krieg et al. 1995 Nature 374:546; Hemmi et al. 2000 Nature 408:740 (abstracts) | 1 | https://doi.org/10.1038/374546a0 ; https://doi.org/10.1038/35047123 | 2026-12-23 |
| 15 | ViennaRNA 2.8.0 (oracle) / repo `RnaSecondaryStructure` (reused) | 3 | https://doi.org/10.1186/1748-7188-6-26 | 2026-12-23 |

### 1.2 Key Evidence Points

1. Single-stranded RNA is a ligand of TLR7 (mouse) and TLR8 (human); GU-rich HIV-1 oligonucleotides (RNA40 = `GCCCGUCUGUUGUGUGACUC`) stimulate — Ev-Heil#1,#2; Ev-Diebold#1.
2. A specific 9-mer `GUCCUUCAA` on a siRNA sense strand controls TLR7-dependent IFN-α induction, "independent of GU content" — Ev-Hornung#1,#2,#3. `UGU` / `UGUGU` are immunostimulatory motifs in siRNA — Ev-Judge (secondary).
3. Incorporating m5C, m6A, m5U, s2U or pseudouridine ablates TLR3/7/8 activity of RNA; only unmodified mRNA was immunogenic in vivo — Ev-Karikó2005, Ev-Karikó2008. U-containing IVT mRNA keeps a TLR7-dependent IFN-α response after dsRNA removal, which 1-methylpseudouridine mRNA lacks — Ev-Baiersdörfer#3, Ev-Karikó2011#3.
4. IVT RNA contains dsRNA by-products from self-complementary 3' extension, RNA-primed transcription and antisense transcription; contaminants incl. dsRNA drive residual immune activation — Ev-Karikó2011#1-#3; Ev-Baiersdörfer#1; Ev-Mu#2. T7 self-primed 3' extension happens through hairpins "with a 2–3 base pair stem and a 4-base loop" — Ev-Gholamalipour.
5. RIG-I senses the 5'ppp duplex end; MDA5 senses long (> ~0.5-1 kb) dsRNA by length — Ev-Mu#1. 5'ppp detection is abrogated by capping or nucleoside modification; it needs base pairing of the 5'-triphosphate nucleoside (short blunt duplex) and is impaired by a 3' overhang — Ev-Hornung2006, Ev-Schlee2009.
6. Assay/removal facts about dsRNA length: cellulose removes dsRNA > 30 bp, J2/K1 antibodies detect ≥ 40 bp — Ev-Baiersdörfer#2, Ev-Karikó2011#4.
7. Nucleoside modification lowers the amount of dsRNA by-product but not the activity of dsRNA that exists — Ev-Mu#3.
8. CpG motif activity (unmethylated CpG flanked by two 5' purines and two 3' pyrimidines; TLR9) is a property of DNA — Ev-Krieg, Ev-Hemmi.

### 1.3 Documented Corner Cases

- GU content is not the Hornung criterion (Ev-Hornung#3): motif hits and G+U fraction are separate outputs.
- Modification lowers by-product formation, not existing dsRNA activity: the modified fraction must not scale the dsRNA channel (Ev-Mu#3).
- Single-stranded 5'ppp RNA does not activate RIG-I; the 5' nucleoside must be paired; a 3' overhang at that end impairs it (Ev-Schlee2009).
- The antisense by-product (Mu 2018) arises at the promoter-less template end and is invisible in the RNA sequence; it is out of scope here (MRNA-IVT-001 covers the template end).
- Partial modification fractions have no source for the motif channel; only f = 1 (all U replaced) is treated as suppression (A8).

### 1.4 Known Failure Modes / Pitfalls

1. Treating G+U fraction as the TLR7 criterion contradicts Hornung 2005.
2. Applying TLR9/CpG to RNA is unsupported by the sources (Krieg, Hemmi are DNA studies).
3. Reading a length cut-off (30/40/500 bp) as a validated immune-activation threshold is wrong: they are assay, removal and MDA5 length-scale facts (A3).
4. The repository MFE is a Turner-2004 re-implementation; a 4 kb transcript can fold differently from ViennaRNA (A9).

### 1.5 BLOCKED / not implemented parts (declared, with what was tried; Ev "Unreachable")

- **Forsbach 2008 TLR8 motif sequences** (and UR/URR as a quantitative criterion): full text unreachable (journals.aai.org 403, no PMC copy); the abstract names no sequence. Not implemented; listed in `docs/Validation/LIMITATIONS.md` proposal at U5.
- **Primary full texts of Heil, Hornung, Judge, Karikó 2005/2008** unreachable: motif strings rest on secondary quotations (A1).

---

## 2. Canonical Methods Under Test (proposed API, file `MolTools/MrnaImmunostim.cs`, `public static class MrnaImmunostim`, namespace `Seqeron.Genomics.MolTools`)

All XML summaries state "research-grade, alpha, not for clinical or diagnostic use". The transcript is given as RNA or DNA coding strand (T = U), A/C/G/U/T, case-insensitive; coordinates are 0-based; a character outside ACGUT throws `ArgumentException`; null throws `ArgumentNullException`; empty is valid (all counts zero).

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `const string Rna40 = "GCCCGUCUGUUGUGUGACUC"`, `HornungMotif = "GUCCUUCAA"`, `JudgeMotifLong = "UGUGU"`, `JudgeMotifShort = "UGU"` | MrnaImmunostim | Canonical | constants with XML-doc citations (Ev-Heil, Ev-Hornung, Ev-Judge) |
| `IReadOnlyList<ImmunostimMotifHit> FindStimulatoryMotifs(string transcript)`; `record ImmunostimMotifHit(string Motif, string Source, int Start, int Length)` | MrnaImmunostim | Canonical | exact, overlapping, ordered by `Start` then `Length` descending (INV-3) |
| `UridineProfile ProfileUridines(string transcript, double modifiedUridineFraction = 0.0)`; `record UridineProfile(int Length, int Uridines, double UridineFraction, double UnmodifiedUridines, double GuFraction, bool Tlr78SsRnaChannelActive)` | MrnaImmunostim | Canonical | `UnmodifiedUridines = Uridines × (1 − f)`; channel active iff `Uridines > 0` and `f < 1` (D8, A8) |
| `DsRnaProfile AnalyzeDsRna(string transcript)`; `record DsRnaProfile(string Structure, int LongestUninterruptedHelix, int LongestHelixStart, int ThreePrimeTerminalHelix, int FivePrimePartner, int FivePrimeThreePrimeOverhang, double PairedFraction)` | MrnaImmunostim | Canonical | structure from `RnaSecondaryStructure` MFE (reuse); helix = maximal run of stacked pairs (A4) |
| `CpgProfile AnalyzeCpg(string transcript)`; `record CpgProfile(int CgCount, double? ObservedExpected, IReadOnlyList<int> KriegHexamerStarts, bool Tlr9RelevantToRna)` | MrnaImmunostim | Canonical | `Tlr9RelevantToRna` is always false (A6); o/e = CG·L/(C·G), `null` when C or G is 0; delegate to the repo's CpG o/e if the signature fits (DUP_MAP at U5) |
| `ImmunostimReport Analyze(string transcript, ImmunostimOptions? options = null)`; `record ImmunostimOptions(double ModifiedUridineFraction = 0.0, bool IsCapped = false)`; `record ImmunostimReport(motifs, uridines, dsRna, cpg, bool RigI5pppRisk, bool ThreePrimeExtensionHazard, bool HelixAtLeast30, bool HelixAtLeast40, bool HelixAtLeast500, ImmunostimRisk Risk, IReadOnlyList<string> Notes)`; `enum ImmunostimRisk { Low, Elevated, High }` | MrnaImmunostim | Delegate | composition of the four profiles and the rules of §3; `Notes` always carry the research-grade statement and the "antisense by-product not modelled" note |

`IsCapped` defaults to false (a raw T7 transcript has 5'ppp); capping is decided by MRNA-TAIL-CAP-001 and passed in.

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Motif hits are exactly the (overlapping) occurrences of the four constants; `Start + Length ≤ n`; the substring at each hit equals the motif (U/T-normalised) | Yes | oracle `motif` rows; D1-D3 |
| INV-2 | Results are unchanged by case and by T↔U substitution of the input | Yes | definition (DNA coding strand = RNA copy) |
| INV-3 | Hits are ordered by `Start` ascending, `Length` descending | Yes | definition |
| INV-4 | `UnmodifiedUridines = Uridines × (1 − f)`, non-increasing in f; f = 1 → 0 and channel inactive; f = 0 → equals `Uridines` | Yes | D8; Karikó 2005/2008 |
| INV-5 | `Tlr78SsRnaChannelActive` iff `Uridines > 0 ∧ f < 1` and does not depend on f for the dsRNA metrics: `AnalyzeDsRna` takes no f | Yes | Mu 2018#3; A8 |
| INV-6 | `LongestUninterruptedHelix` = longest run of consecutive stacked pairs (i,j),(i+1,j−1),… in `Structure`; ≥ 0; ≤ ⌊n/2⌋; 0 iff no pair | Yes | A4; oracle `fold` |
| INV-7 | `ThreePrimeTerminalHelix > 0` iff the last nucleotide is paired; it is the length of the stack containing that pair | Yes | oracle `threePrimeHelix`; D5 |
| INV-8 | `FivePrimeThreePrimeOverhang = n − 1 − FivePrimePartner` if nt 0 is paired, else −1 | Yes | Schlee 2009; D6 |
| INV-9 | `RigI5pppRisk = !IsCapped ∧ FivePrimePartner ≥ 0 ∧ overhang = 0`; modification does not change it unless f = 1 is declared (see M7) | Yes | Hornung 2006, Schlee 2009 |
| INV-10 | `ThreePrimeExtensionHazard = ThreePrimeTerminalHelix ≥ 2` | Yes | Gholamalipour 2018 (2–3 bp stem); A10 |
| INV-11 | `HelixAtLeast30/40/500` are `LongestUninterruptedHelix ≥ 30/40/500`; monotone: ≥500 ⇒ ≥40 ⇒ ≥30 | Yes | A3 |
| INV-12 | CpG: `CgCount` = number of "CG" in the DNA-sense sequence; every `KriegHexamerStarts` entry is an RRCGYY start; `Tlr9RelevantToRna = false`; changing CpG content never changes `Risk` | Yes | Krieg 1995, Hemmi 2000; A6 |
| INV-13 | `Risk` = High if `RigI5pppRisk ∨ HelixAtLeast500`; else Elevated if (`Tlr78SsRnaChannelActive ∧ motif count > 0`) ∨ `HelixAtLeast40` ∨ `ThreePrimeExtensionHazard`; else Low | Yes (rule is ASSUMPTION A7) | **ASSUMPTION A7** |
| INV-14 | Output is deterministic; empty input gives all-zero profile, `Risk = Low` | Yes | definition |

---

## 4. Test Cases

Oracle row ids refer to `mrna_immunostim_oracle.jsonl.gz` (each id has a `motif`, a `fold` and a `cpg` row). `Ev:` cites the Evidence file. Where the C# MFE of a designed case could differ from ViennaRNA (A9) the expectation is the exact designed structure (D4-D6), confirmed by the oracle.

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Constants | `Rna40`, `HornungMotif`, `JudgeMotifLong`, `JudgeMotifShort` equal the sequences printed in Evidence (RNA40 20 nt, 9 nt, 5 nt, 3 nt); RNA40 has G+U fraction 0.65 and U fraction 0.35 | equal | Ev-Heil#2,#4; Ev-Hornung#2; Ev-Judge; D3 |
| M2 | Overlapping motifs | `UGUGUGU` | UGUGU at 0 and 2; UGU at 0, 2, 4 (oracle `ugugu-overlap`) | D1; Ev-Judge (A1) |
| M3 | Hornung 9-mer | `A×10 + GUCCUUCAA + A×10` | one hit `GUCCUUCAA` at 10, length 9; no other motif | D2; Ev-Hornung#2 |
| M4 | RNA40 reference | RNA40 itself | RNA40 at 0; UGU at 7, 10, 12; UGUGU at 10; oracle `rna40-ref` | D3; Ev-Heil#2 |
| M5 | Alphabet invariance | DNA-alphabet and lower-case versions of M2-M4 inputs | identical hits (INV-2) | oracle rows normalise T→U |
| M6 | Uridine counts | oracle rows `bnt162b2-transcript` (U 794, fraction 0.1895, UGUGU ×7, UGU ×63, GUCCUUCAA ×0, RNA40 ×0), `poly-U-30` (U 30), `poly-A-100` (0) | exact counts | oracle `motif` rows (Python regex) |
| M7 | Modification scaling | `ProfileUridines` with f = 0, 0.25, 1 on the BNT transcript; `Analyze` with f = 1 | unmodified U = 794, 595.5, 0; channel active, active, inactive; f = 1 removes the ssRNA-channel contribution to `Risk`; dsRNA metrics identical for all f | D8; Ev-Karikó2005, 2008, Baiersdörfer#3; INV-4/5 |
| M8 | dsRNA reference — designed stem | `hairpin-stem40-loopGAAA` | `LongestUninterruptedHelix = 40`, `ThreePrimeTerminalHelix = 40`, `FivePrimePartner = 83`, overhang 0, structure starts with 40 `(`; HelixAtLeast30/40 true, 500 false | D4; oracle fold (ViennaRNA 2.8.0) |
| M9 | No pairing | `poly-A-100`, `poly-U-30`, `hornung9-in-context`, `ugugu-overlap` | helix 0, 3' helix 0, 5' partner −1, overhang −1, paired fraction 0 | oracle fold; A–A, U–U cannot pair |
| M10 | 3'-terminal self-priming | `three-prime-hairpin-GCCC-AAAA-GGGC` | `ThreePrimeTerminalHelix = 4`, `ThreePrimeExtensionHazard = true`; poly-A → false | D5; Ev-Gholamalipour (2–3 bp stem, 4-nt loop) |
| M11 | RIG-I 5'ppp rule | `panhandle-blunt` uncapped / capped; `panhandle-3p-overhang2` uncapped; `poly-A-100` uncapped | blunt+uncapped → `RigI5pppRisk` true, partner 35, overhang 0; capped → false; overhang 2 → false; unpaired 5' end → false | D6; Ev-Hornung2006, Ev-Schlee2009; INV-9 |
| M12 | T7 Tφ window | `t7-tphi-50nt` | longest helix ≥ 15 and equal to the C# structure's own run; MFE −22.8 kcal/mol within the repo MFE tolerance of 3 kcal/mol (the tolerance as in MRNA-IVT-001 M5) | oracle fold; Ev (MRNA-IVT-001) |
| M13 | CpG | `cpg-krieg` (3 CG at 2, 8, 14; RRCGYY starts 0, 6, 12; o/e 2.25), `bnt162b2-transcript` (CG 226, o/e 0.688, RRCGYY ×15), `poly-A-100` (0, o/e null), `Tlr9RelevantToRna` false everywhere, CpG does not change `Risk` | exact | D7; oracle cpg rows; Ev-Krieg, Hemmi |
| M14 | Decision table (A7) | combinations: (uncapped panhandle) → High; (M3 input, f = 0) → Elevated; (M3 input, f = 1) → Low; stem-40 uncapped (5' end pairs the last nt, blunt) → High; stem-40 capped (helix 40, no motif) → Elevated; poly-A → Low; empty → Low | as INV-13 | A7 (explicit assumption, documented rule) |
| M15 | Input contract | null; character `X`/digit; f < 0, f > 1, NaN; empty string | `ArgumentNullException`; `ArgumentException`; `ArgumentOutOfRangeException`; valid zero profile | repo MolTools convention; INV-14 |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | BNT162b2 transcript structure | `bnt162b2-transcript` 4190 nt | `Analyze` completes; helix within **±10 bp of the oracle's 14** (A9, tolerance fixed here before any run) and the A32 tail is unpaired (`ThreePrimeTerminalHelix` = 0) | differential, not exact |
| S2 | Stem-length sweep | stems 5, 10, 20, 30, 40 with GAAA loop | helix = stem; flags: ≥30 true from 30; ≥40 true from 40 | D4 construction |
| S3 | Mutation breaks the run | stem-40 with a central mismatch (mutate one base of the 3' arm to a non-pairing base) | `LongestUninterruptedHelix` ≤ 40 − 1 and equals the longer remaining arm run in the C# structure; a bulge ends the run (A4) | A4 (definition test) |
| S4 | Delegation | `Analyze` equals the four individual calls for one transcript | equal | delegate smoke |
| S5 | GU content is not the criterion | `poly-U-30` (GU fraction 1.0, no motif) vs M3 input (9-mer, low GU fraction 4/29) | motif hits only for M3; Elevated only for M3 when f = 0 (poly-U-30: channel active but no motif and no helix → Low) | Ev-Hornung#3 |
| S6 | Partial modification does not flip the motif channel | f = 0.99 | channel active (A8) | A8 |
| S7 | Determinism | repeated calls | identical | INV-14 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Monotonicity in f | f from 0 to 1 in steps of 0.1 | `UnmodifiedUridines` non-increasing | INV-4 |
| C2 | Extending a perfect stem never decreases the helix | stems n and n+1 | non-decreasing | construction |
| C3 | Long poly(A) tails | A30, A110 appended to M8 input | helix and 5' partner unchanged except `n`-dependent overhang rules (documented) | INV-8 |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No existing tests (`MrnaImmunostim` does not exist). `tests/Seqeron/Seqeron.Genomics.Tests/Seqeron.Genomics.Tests.csproj` already carries `<Compile Remove="Unit\MolTools\MrnaImmuno*.cs">` (placeholder of the unit) — U4 must lift that exclusion for the new files. Sibling: `Unit/MolTools/MrnaIvtTemplate_*_Tests.cs`.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M15, S1-S7, C1-C3 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical files:** `MrnaImmunostim_FindStimulatoryMotifs_Tests.cs` (M1-M5, S5), `MrnaImmunostim_ProfileUridines_Tests.cs` (M6-M7, S6, C1), `MrnaImmunostim_AnalyzeDsRna_Tests.cs` (M8-M12, S1-S3, C2-C3), `MrnaImmunostim_AnalyzeCpg_Tests.cs` (M13), `MrnaImmunostim_Analyze_Tests.cs` (M14-M15, S4, S7), plus `MrnaImmunostim_OracleRows.cs` (loader of the corpus, like `MrnaIvtTemplate_OracleRows.cs`). **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `MrnaImmunostim_FindStimulatoryMotifs_Tests.cs` | Canonical | filled in U4 |
| `MrnaImmunostim_ProfileUridines_Tests.cs` | Canonical | filled in U4 |
| `MrnaImmunostim_AnalyzeDsRna_Tests.cs` | Canonical | filled in U4 |
| `MrnaImmunostim_AnalyzeCpg_Tests.cs` | Canonical | filled in U4 |
| `MrnaImmunostim_Analyze_Tests.cs` | Delegate + decision table | filled in U4 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1-25 | M1-M15, S1-S7, C1-C3 | ❌ Missing | to be implemented in U4 | pending |

**Total items:** 25
**✅ Done:** 0 | **⛔ Blocked:** 0 | **Remaining:** 25 (filled in U4/U5)

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| (after U5) | | |

---

## 6. Assumption Register

**Total assumptions:** 10 (all declared in the Evidence; zero is the goal, each is labelled in the API docs)

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | Judge 2005 motifs UGU / UGUGU: secondary quotations only; exact-substring behaviour only | M1, M2, M4, M6 |
| A2 | Forsbach TLR8 motifs and UR/URR not implemented (BLOCKED / no definition of R) | §1.5 |
| A3 | 30 / 40 / 500 bp are assay/removal/length-scale facts, not validated immune cut-offs | M8, INV-11, S2 |
| A4 | "Uninterrupted helix" = maximal run of stacked pairs of the MFE structure (lower bound for dsRNA length) | INV-6, M8, S3 |
| A5 | No uridine-count threshold (Gantier 2010 "≥ 4 U" is rank 4 and not used) | M6, M7 |
| A6 | CpG is informational and DNA-only; never changes `Risk` | INV-12, M13 |
| A7 | Aggregate Low/Elevated/High is a transparent decision table, not a validated score | INV-13, M14 |
| A8 | Modified fraction is a caller input; only f = 1 suppresses the TLR7/8 channel | INV-4/5, M7, S6 |
| A9 | Repo MFE vs ViennaRNA may differ on long sequences; exact oracle equality only for designed cases; tolerance ±10 bp helix / 3 kcal/mol MFE fixed before the first run | M12, S1 |
| A10 | `ThreePrimeExtensionHazard` uses "≥ 2 bp" from the "2–3 bp stem" statement; loop ≥ 4 is guaranteed by the MFE hairpin rules, not checked separately | INV-10, M10 |

---

## 7. Open Questions / Decisions

1. Forsbach 2008 TLR8 motif sequences: needs the paper full text (owner's machine / institutional access); until then not implemented (LIMITATIONS proposal at U5).
2. Primary-text confirmation of the Hornung 9-mer and Judge UGU/UGUGU strings (three/two secondary quotations only) — hand-off item for the owner.
3. `ImmunostimOptions.IsCapped` and `ModifiedUridineFraction` are supplied by MRNA-TAIL-CAP-001 and MRNA-MODNUC-001; MRNA-ASSEMBLE-001 will wire them. The antisense (promoter-less end) dsRNA by-product is a template property assessed by MRNA-IVT-001 (`Dsrna3PrimeOverhangRisk`), not here.
4. MCP tool (U7): one read-only tool `mrna_immunostim_profile` in the MolTools server; proposed, built in U7.
