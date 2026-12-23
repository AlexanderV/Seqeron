# mRNA Innate-Immune-Sensing Risk Profile

| Field | Value |
|-------|-------|
| Algorithm Group | MolTools / mRNA construct design |
| Test Unit ID | MRNA-IMMUNOSTIM-001 |
| Related Projects | Seqeron.Genomics.MolTools, Seqeron.Mcp.MolTools |
| Implementation Status | Simplified |
| Last Reviewed | 2026-12-23 |

Research-grade, alpha, not for clinical or diagnostic use.

## 1. Overview

`MrnaImmunostim` profiles the innate-immune-sensing liabilities of an in-vitro-transcribed mRNA sequence: occurrences of the published TLR7/8 stimulatory RNA motifs, the unmodified-uridine content against a declared nucleoside-modification fraction, the dsRNA hazards of the minimum-free-energy fold (long uninterrupted helix for MDA5, a paired blunt 5' end for RIG-I, a 3' self-priming hairpin), and CpG content. The motif, uridine and CpG parts are exact rule evaluations; the dsRNA part reuses `RnaSecondaryStructure.CalculateMfeStructure`; the aggregate Low/Elevated/High class is a transparent decision table, not a validated score.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Single-stranded RNA is a ligand of TLR7 (mouse) and TLR8 (human); the GU-rich HIV-1 oligonucleotide RNA40 stimulates [Heil 2004; Diebold 2004]. A 9-mer GUCCUUCAA on an siRNA sense strand controls TLR7-dependent IFN-alpha induction independently of GU content [Hornung 2005]; UGU / UGUGU are reported immunostimulatory siRNA motifs [Judge 2005, secondary quotation]. Incorporating pseudouridine, m5C, m6A, m5U or s2U ablates TLR3/7/8 activity of RNA [Kariko 2005, 2008]. IVT RNA carries dsRNA by-products (self-complementary 3' extension, RNA-primed transcription, antisense transcription) [Kariko 2011; Baiersdorfer 2019]; T7 self-primed extension proceeds through hairpins with a 2-3 bp stem and a 4-nt loop [Gholamalipour 2018]. RIG-I senses a 5' triphosphate on a base-paired blunt duplex end, abrogated by capping or nucleoside modification and impaired by a 3' overhang [Hornung 2006; Schlee 2009]; MDA5 senses long dsRNA (> about 0.5-1 kb) [Mu 2018]. Nucleoside modification lowers the amount of dsRNA by-product but not the activity of dsRNA that exists [Mu 2018]. CpG motif activity (unmethylated CpG flanked by two 5' purines and two 3' pyrimidines, TLR9) is a property of DNA [Krieg 1995; Hemmi 2000].

### 2.2 Core Model

- Motifs: exact, overlapping occurrences of RNA40 (`GCCCGUCUGUUGUGUGACUC`), `GUCCUUCAA`, `UGUGU`, `UGU`.
- Unmodified uridines = U x (1 - f), f in [0, 1]; the TLR7/8 ssRNA channel is active iff U > 0 and f < 1.
- Helix = maximal run of stacked pairs (i,j), (i+1,j-1), ... of the MFE structure; longest helix, helix containing the last nucleotide, partner of nucleotide 0 and the 3' overhang n - 1 - partner.
- CpG: CG count, o/e = CG x L / (C x G) [Gardiner-Garden and Frommer 1987], hexamers RRCGYY [Krieg 1995].
- Flags: RigI5pppRisk = uncapped, f < 1, nucleotide 0 paired, overhang 0; ThreePrimeExtensionHazard = last-nucleotide helix >= 2; HelixAtLeast30/40/500.
- Risk: High if RigI5pppRisk or helix >= 500; else Elevated if (channel active and a motif) or helix >= 40 or ThreePrimeExtensionHazard; else Low.

### 2.3 Modeling Assumptions (Optional)

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | UGU / UGUGU / 9-mer strings rest on secondary quotations (A1) | Exact-substring behaviour only; primary text unverified |
| ASM-02 | 30 / 40 / 500 bp are assay, removal and MDA5 length-scale facts, not validated immune cut-offs (A3) | Flags are not thresholds of activation |
| ASM-03 | The uninterrupted helix of the MFE structure lower-bounds the dsRNA length (A4) | An alternative fold can contain a longer helix |
| ASM-04 | No uridine-count threshold is used (A5) | Counts are reported only |
| ASM-05 | CpG is informational and DNA-only, never changes the risk (A6) | None for RNA output |
| ASM-06 | The aggregate class is a decision table (A7) | Not a validated score |
| ASM-07 | f is a caller input; only f = 1 suppresses the TLR7/8 channel and RIG-I 5'ppp (A8) | Partial modification keeps the channel active |
| ASM-08 | The repository MFE (Turner 2004) can differ from ViennaRNA on long sequences (A9) | Helix metrics of long transcripts are approximate |
| ASM-09 | A 3' helix of at least 2 bp is a self-priming hazard (A10) | The 4-nt loop is guaranteed by the fold, not rechecked |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Hits are exactly the overlapping occurrences of the four constants, `Start + Length <= n` | Definition, oracle regex |
| INV-02 | T/U and case do not change any result | DNA coding strand = RNA copy |
| INV-03 | Hits ordered by Start ascending, Length descending | Definition |
| INV-04 | UnmodifiedUridines = Uridines x (1 - f), non-increasing in f | Karikó 2005, 2008 |
| INV-05 | The channel flag depends only on U and f; `AnalyzeDsRna` takes no f | Mu 2018 |
| INV-06 | 0 <= helix <= n/2, equals the longest stacked run of `Structure` | Definition |
| INV-07 | ThreePrimeTerminalHelix > 0 iff the last nucleotide is paired | Definition |
| INV-08 | Overhang = n - 1 - partner if nucleotide 0 is paired, else -1 | Schlee 2009 |
| INV-09 | RigI5pppRisk as in 2.2 | Hornung 2006, Schlee 2009 |
| INV-10 | ThreePrimeExtensionHazard = ThreePrimeTerminalHelix >= 2 | Gholamalipour 2018 |
| INV-11 | HelixAtLeast500 implies 40 implies 30 | Thresholds |
| INV-12 | Tlr9RelevantToRna is false; CpG never changes Risk | Krieg 1995, Hemmi 2000 |
| INV-13 | Risk follows the decision table | ASM-06 |
| INV-14 | Deterministic; empty input gives the all-zero profile and Risk Low | Definition |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `transcript` | string | required | RNA or DNA coding strand | ACGUT any case, empty allowed |
| `modifiedUridineFraction` | double | 0.0 | fraction of U replaced by a modified nucleoside | 0..1, not NaN |
| `IsCapped` (option) | bool | false | transcript carries a 5' cap | decided by the caller |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Motifs` | list | `Motif`, `Source`, 0-based `Start`, `Length` |
| `Uridines` | record | Length, Uridines, UridineFraction, UnmodifiedUridines, GuFraction, Tlr78SsRnaChannelActive |
| `DsRna` | record | Structure (dot-bracket), longest helix and its 0-based start (-1 without a pair), 3'-terminal helix, 5' partner, 3' overhang, paired fraction |
| `Cpg` | record | CgCount, ObservedExpected (null if no C or G), KriegHexamerStarts, Tlr9RelevantToRna (false) |
| flags and `Risk` | bool / enum | RigI5pppRisk, ThreePrimeExtensionHazard, HelixAtLeast30/40/500, Low / Elevated / High |
| `Notes` | list | research-grade statement and the not-modelled caveats |

### 3.3 Preconditions and Validation

Null transcript: `ArgumentNullException`; character outside ACGUT: `ArgumentException`; f outside [0, 1] or NaN: `ArgumentOutOfRangeException`. Empty transcript is valid.

## 4. Algorithm

### 4.1 High-Level Steps

1. Normalise (upper case, T to U) and validate.
2. Find motif occurrences; count uridines; compute CpG values.
3. Fold with `RnaSecondaryStructure.CalculateMfeStructure`, derive the helix runs from the base pairs.
4. Evaluate the flags and the decision table.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures (Optional)

Motif strings and sources are listed in the class remarks; the decision table is ASM-06; the 2 bp 3' stem is ASM-09.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Motifs, uridines, CpG | O(n) | O(n) | |
| dsRNA | cubic in n (Zuker fold) | quadratic | dominates for kilobase transcripts |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MrnaImmunostim.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaImmunostim.cs)

- `FindStimulatoryMotifs`, `ProfileUridines`, `AnalyzeDsRna`, `AnalyzeCpg`: the four profiles.
- `Analyze(transcript, ImmunostimOptions?)`: composition, flags and risk class.

### 5.2 Current Behavior

CpG o/e is repeated locally (`EpigeneticsAnalyzer.CalculateCpGObservedExpected` is in Annotation, which references MolTools; it also returns 0 where this method returns null). The antisense by-product at the template end is a template property (MRNA-IVT-001) and is not modelled.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- RNA40, the Hornung 9-mer, UGUGU and UGU as exact motifs; U x (1 - f); the 5'ppp RIG-I conditions (uncapped, paired, blunt); the CpG hexamer RRCGYY and the o/e formula.

**Intentionally simplified:**

- dsRNA length: the longest uninterrupted helix of one MFE structure; **consequence:** a lower bound, and long transcripts can fold differently from ViennaRNA (helix within 10 bp, MFE within 3 kcal/mol on the tested cases).
- Aggregate risk: decision table; **consequence:** not a validated score.

**Not implemented:**

- Forsbach 2008 TLR8 motifs and UR/URR (full text unreachable), a uridine-count threshold, the antisense by-product; **users should rely on:** the motif and helix outputs and `MRNA-IVT-001` template checks.

### 5.4 Deviations and Assumptions (Optional)

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | f = 1 also suppresses RigI5pppRisk | Assumption | follows Hornung 2006 (modification abrogates 5'ppp detection) | accepted | ASM-07 |
| 2 | CpG o/e local copy | Deviation | project direction prevents reuse | accepted | none |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty transcript | all-zero profile, Risk Low, partner and overhang -1 | INV-14 |
| `UGUGUGU` | UGUGU at 0 and 2, UGU at 0, 2, 4 | overlapping occurrences |
| No C or G | o/e is null | undefined ratio |
| poly(U) | channel active, no motif, Risk Low | GU content is not the Hornung criterion |

### 6.2 Limitations

Research use only. Motif strings rest partly on secondary quotations; the fold is a single MFE structure; the helix thresholds are length-scale facts; a transcript of several kb takes a cubic-time fold.

## 7. Examples and Related Material (Optional)

### 7.1 Worked Example

```csharp
ImmunostimReport r = MrnaImmunostim.Analyze("AAAAAAAAAAGUCCUUCAAAAAAAAAAA", new ImmunostimOptions(ModifiedUridineFraction: 0.0, IsCapped: true));
// r.Motifs has one GUCCUUCAA hit at 10; the ssRNA channel is active, so r.Risk == ImmunostimRisk.Elevated
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [FindStimulatoryMotifs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaImmunostim_FindStimulatoryMotifs_Tests.cs), [ProfileUridines](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaImmunostim_ProfileUridines_Tests.cs), [AnalyzeDsRna](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaImmunostim_AnalyzeDsRna_Tests.cs), [AnalyzeCpg](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaImmunostim_AnalyzeCpg_Tests.cs), [Analyze](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaImmunostim_Analyze_Tests.cs) - cover INV-01..INV-14
- Evidence: [MRNA-IMMUNOSTIM-001-Evidence.md](../../Evidence/MRNA-IMMUNOSTIM-001-Evidence.md)
- Related algorithms: [Mrna_Utr_Design](Mrna_Utr_Design.md)

## 8. References

1. Heil F et al. 2004. Species-specific recognition of single-stranded RNA via Toll-like receptor 7 and 8. Science 303:1526. https://doi.org/10.1126/science.1093620
2. Diebold SS et al. 2004. Innate antiviral responses by means of TLR7-mediated recognition of single-stranded RNA. Science 303:1529. https://doi.org/10.1126/science.1093616
3. Hornung V et al. 2005. Sequence-specific potent induction of IFN-alpha by short interfering RNA in plasmacytoid dendritic cells through TLR7. Nat Med 11:263. https://doi.org/10.1038/nm1191
4. Judge AD et al. 2005. Sequence-dependent stimulation of the mammalian innate immune response by synthetic siRNA. Nat Biotechnol 23:457 (secondary quotation only).
5. Kariko K et al. 2005. Suppression of RNA recognition by Toll-like receptors: the impact of nucleoside modification and the evolutionary origin of RNA. Immunity 23:165. https://doi.org/10.1016/j.immuni.2005.06.008
6. Kariko K et al. 2008. Incorporation of pseudouridine into mRNA yields superior nonimmunogenic vector with increased translational capacity and biological stability. Mol Ther 16:1833. https://doi.org/10.1038/mt.2008.200
7. Kariko K et al. 2011. Generating the optimal mRNA for therapy: HPLC purification eliminates immune activation and improves translation of nucleoside-modified, protein-encoding mRNA. Nucleic Acids Res 39:e142. https://doi.org/10.1093/nar/gkr695
8. Baiersdorfer M et al. 2019. A facile method for the removal of dsRNA contaminant from in vitro-transcribed mRNA. Mol Ther Nucleic Acids 15:26. https://doi.org/10.1016/j.omtn.2019.02.018
9. Mu X, Greenwald E, Ahmad S, Hur S. 2018. An origin of the immunogenicity of in vitro transcribed RNA. Nucleic Acids Res 46:5239. https://doi.org/10.1093/nar/gky177
10. Gholamalipour Y, Karunanayake Mudiyanselage A, Martin CT. 2018. 3' end additions by T7 RNA polymerase are RNA self-templated, distributive and diverse in character. Nucleic Acids Res 46:9253. https://doi.org/10.1093/nar/gky896
11. Hornung V et al. 2006. 5'-Triphosphate RNA is the ligand for RIG-I. Science 314:994. https://doi.org/10.1126/science.1132505
12. Schlee M et al. 2009. Recognition of 5' triphosphate by RIG-I helicase requires short blunt double-stranded RNA as contained in panhandle of negative-strand virus. Immunity 31:25. https://doi.org/10.1016/j.immuni.2009.05.008
13. Krieg AM et al. 1995. CpG motifs in bacterial DNA trigger direct B-cell activation. Nature 374:546. https://doi.org/10.1038/374546a0
14. Hemmi H et al. 2000. A Toll-like receptor recognizes bacterial DNA. Nature 408:740. https://doi.org/10.1038/35047123
15. Gardiner-Garden M, Frommer M. 1987. CpG islands in vertebrate genomes. J Mol Biol 196:261. https://doi.org/10.1016/0022-2836(87)90689-9
16. Lorenz R et al. 2011. ViennaRNA Package 2.0. Algorithms Mol Biol 6:26. https://doi.org/10.1186/1748-7188-6-26
