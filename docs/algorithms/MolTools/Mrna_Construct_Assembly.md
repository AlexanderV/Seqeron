# mRNA Construct Assembly

| Field | Value |
|-------|-------|
| Algorithm Group | MolTools / mRNA construct design |
| Test Unit ID | MRNA-ASSEMBLE-001 |
| Related Projects | Seqeron.Genomics.Annotation (hosts the class and namespace), Seqeron.Mcp.MolTools |
| Implementation Status | Simplified |
| Last Reviewed | 2026-12-23 |

Research-grade, alpha, not for clinical or diagnostic use.

## 1. Overview

`MrnaConstructAssembler` assembles the complete mRNA of a polyepitope (string-of-beads) vaccine construct from a planned epitope list: leader nucleotide(s) required by the cap analogue, 5'UTR, optional signal peptide, epitopes joined by N-1 linkers, optional MITD, terminal stop codon(s), 3'UTR and poly(A) tail, plus the T7 IVT template with a unique scarless type IIS linearisation site. The assembly is specification-driven and deterministic: it only composes the validated units of the mRNA family (linker library, signal/MITD, cap and tail, IVT template, UTR design, immunostimulation profile, modified nucleosides, codon optimiser, joint codon/structure design, restriction analyser, translator) and adds the integration-level checks: the round-trip translation of the CDS against the planned protein, a restriction-site screen of the transcript, the GC window report and the junction neo-epitope windows. The published BNT162b2 element table (WHO INN 11889) is reproduced exactly (4 283 nt = positions 2..4284). No immunogenicity, cleavage or expression prediction is made.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Individualized neoantigen mRNA vaccines encode up to ten 27-mer neoantigen cassettes joined by 10-residue glycine/serine linkers between an N-terminal secretory signal (SEC) and a C-terminal MHC class I trafficking domain (MITD); the mRNA carries an ARCA-type cap, UTRs and a poly(A) tail [Nature 2026]. A spacer between epitopes may have length zero, and the neo-epitopes created by a junction are the k-mer windows of `e_i + spacer + e_(i+1)` that span it [Schubert 2016]. The licensed BNT162b2 mRNA is `cap | 5'UTR (52) | CDS (3 825, two tandem stops TGATGA) | 3'UTR (295) | poly(A) A30-GCAUAUGACU-A70 (110)`, its transcript starts with the leader nucleotide `A` that, with the first 5'UTR nucleotide `G`, forms the `AG` initiator of the cap analogue [WHO INN 11889]. An independent plasmid record (GenBank PP544446.1) agrees with the assembled prefix in 4 184 of 4 185 positions (one IUPAC `K`).

### 2.2 Core Model

The rules are R1-R13 of the Evidence file.

- R1 planned protein `P = signal + e1 + L1 + ... + eN + MITD`; N epitopes need N-1 linkers (empty or "None" legal).
- R2 `P` starts with Met; without a signal peptide `M` is prepended unless the first epitope starts with M (ASM-01).
- R3 leader: the shortest prefix of the cap's required initiator `X` such that `leader + 5'UTR` starts with `X` (BNT162b2: `A`; HBA1 + ARCA: `G`; UTR already starting with `X`: empty). The cap atom is not a transcript nucleotide.
- R4 `CDS = codons(P) + stops`, begins ATG, length `3|P| + 3 x stops`, no in-frame stop before the terminal stop run; designed codons by `CodonOptimizer` (forbidden sites removed by synonymous recoding only), by `MrnaCodonStructure.Design`, or a supplied CDS (validated, never repaired).
- R5 `Transcript = leader + 5'UTR + CDS + 3'UTR + poly(A)`; offsets are cumulative sums.
- R6 `Template = T7 core (TAATACGACTCACTATA) + transcript + spacer + reverse-complement(site)`; the type IIS enzyme cuts so that the run-off ends at the poly(A) end (run-off end = top cut - ovhg); the site is unique in the template.
- R7 round trip: `Translate(CDS, to first stop) = P`, `Translate(CDS) = P + "*" x stops`, ATG start, frame, terminal stop; failures are Error issues.
- R8 restriction screen on the transcript (both strands, linear, Biopython counting) for the caller's cloning enzymes and the linearisation enzyme; a site in a fixed element or supplied CDS is an Error naming element and 0-based position.
- R9 junction windows `max(0,L+S+R-k+1) - max(0,L-k+1) - max(0,R-k+1)` per junction and k, each flagged when the peptide also occurs inside a planned epitope; report only.
- R10 no AUG in `leader + 5'UTR`; Kozak context of the CDS AUG (`MrnaUtrDesign`).
- R11 GC: global and sliding-window minimum / maximum against caller bounds; a breach is a Warning.
- R12 attached reports and the modified fraction `f` in [0, 1] (count = round-half-away(f x parent bases)); the sequence stays A/C/G/U.
- R13 the epitope order is an input; `IEpitopeOrderer` is the extension point of MRNA-EPITOPE-ORDER-001.

### 2.3 Modeling Assumptions (Optional)

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Start Met is prepended when no signal peptide is used and the first epitope does not start with M (A1) | The reported protein differs from the bare epitope string by one residue; `StartMethionineAdded` says so |
| ASM-02 | GC window 50 nt, bounds 0.30..0.70, report only (A2) | The published CDS (0.38..0.66) is enclosed; other applications may need other bounds |
| ASM-03 | Default linker (GGGGS)2: the source states only "glycine/serine linkers (30 bp long)" (A3) | The linker sequence is a convention |
| ASM-04 | Default stop is one TGA; tandem stops are an option (A4) | BNT162b2 uses two (`TGATGA`) |
| ASM-05 | Linearisation default BspQI with spacer C; spacer search and "site directly after the tail" for non-type-IIS enzymes (A5) | Always verified by `AssessLinearization`; extra bases > 0 is a Warning with the number |
| ASM-06 | The arbitrary back-translation of the oracle is a test input only (A6) | No claim about expression |
| ASM-07 | Junction k default 9 (A7) | Binding needs a predictor (out of scope) |
| ASM-08 | `IEpitopeOrderer` is the only coupling to epitope ordering (A8) | The assembler never reorders |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `Translate(Cds, to first stop) = PlannedProtein`; epitopes cut at `EpitopeSpans` equal the planned epitopes in the used order | R4, R7 |
| INV-02 | `Cds` begins ATG, has length `3|P| + 3 x stops` and no stop before the terminal run | R4 |
| INV-03 | Layout spans are contiguous from 0 to the transcript length; BNT162b2 parts give 4 283 nt | R5 |
| INV-04 | `Leader + 5'UTR` starts with the required initiator; the leader is the shortest such prefix | R3 |
| INV-05 | `Template = T7 + transcript + spacer + rc(site)`, T7 core once forward and nowhere reverse, `PolyAEndInTemplate = 17 + |transcript|` | R6 |
| INV-06 | The linearisation enzyme has one site in the template; type IIS default is Eligible with 0 extra bases | R6 |
| INV-07 | No site of a forbidden enzyme or of the linearisation enzyme in the insert of a designed CDS; a fixed-element site is an Error | R8 |
| INV-08 | `Leader + 5'UTR` has no ATG for every library 5'UTR; an inserted AUG appears in `FivePrimeUtr.UpstreamAugs` | R10 |
| INV-09 | `Immunostim` equals `MrnaImmunostim.Analyze(TranscriptRna, {f, capped})`; `Modifications` count = round-half-away(f x parent bases) | R12 |
| INV-10 | Junction counts follow the formula of R9; N = 1 has none; the screen never changes the construct | R9 |
| INV-11 | Same input gives the identical construct | deterministic composition |
| INV-12 | With no orderer the used order is the given order; an orderer's permutation is validated | R13 |
| INV-13 | `IsValid` iff no issue has severity Error | `MrnaIssue` contract |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `epitopes` | list of string | required | planned epitopes in construct order | non-empty list; the 20 standard residues |
| `Linkers` / `UniformLinker` | list / string | `UniformLinker` = GGGGSGGGGS | N-1 linkers; "None" or "" = no spacer | count N-1 |
| `SignalPeptide`, `AddMitd` | `SignalElement?`, bool | none, true | signal peptide and MITD | 20 standard residues |
| `FivePrimeUtr`, `ThreePrimeUtr` | `UtrElement?` | BNT162b2 elements | UTRs | correct `UtrPart` |
| `Cap`, `PolyATail` | `CapAnalogue?`, string | BNT162b2 analogue (AG), A30-GCAUAUGACU-A70 | cap (null = uncapped) and tail | tail A/C/G/U/T |
| `StopCodons` | list | `["TGA"]` | terminal stop run | each TAA, TAG or TGA, non-empty |
| `CodonMode`, `SuppliedCds`, `CodonTable`, `JointLambda` | enum, string, table, double | Optimizer, null, Human, 0 | codon source | supplied: ATG start, translates to the plan, no stop codons |
| `ForbiddenEnzymes` | list | empty | cloning enzymes | REBASE names |
| `LinearizationEnzyme`, `LinearizationSpacer` | string | BspQI, C | IVT linearisation | known enzyme; spacer ACGT |
| `ModifiedUridineFraction`, `ModifiedNucleoside` | double, enum? | 0, none | modified-nucleoside fraction and kind | f in [0, 1] |
| `JunctionK` | list | `[9]` | junction window sizes | each >= 1 |
| `GcWindow`, `GcMin`, `GcMax` | int, double, double | 50, 0.30, 0.70 | GC report | window >= 1, min <= max |
| `AssessStability` | bool | false | fill `Stability` (MRNA-STABILITY-001) | none |
| `Orderer` | `IEpitopeOrderer?` | null | epitope order extension point | permutation of 0..N-1 |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `MrnaConstruct` | record | `PlannedProtein`, `UsedOrder`, `EpitopeSpans` / `LinkerSpans` (protein, 0-based end-exclusive), `StartMethionineAdded`, `Cds`, `Leader`, `TranscriptRna` / `TranscriptDna`, `Layout` (nt spans), `Template`, `PolyAEndInTemplate`, `RoundTrip`, `Cap`, `Tail`, `Linearization`, `FivePrimeUtr`, `Immunostim`, `Gc`, `Junctions`, `Sites`, `Stability` (opt-in), `ModifiedUridineFraction`, `Modifications`, `Issues`, `IsValid` |
| `RoundTripReport` | record | `TranslatedToStop`, `TranslatedFull`, `Matches`, `StartsWithAtg`, `StopCodonCount`, `InternalStopIndex`, `FrameOk`, `RecoveredEpitopes`, `Issues`, `IsValid` |
| `JunctionKmer` | record | `Junction`, `Start`, `K`, `Peptide`, `InPlannedEpitope` |
| `GcReport` | record | `GlobalGc`, `MinWindowGc`, `MaxWindowGc`, `Breach` |

Issue codes: `NOT_MULTIPLE_OF_THREE`, `NO_START_ATG`, `INTERNAL_STOP`, `NO_TERMINAL_STOP`, `PROTEIN_MISMATCH`, `SITE_IN_FIXED_ELEMENT`, `SITE_IN_DESIGNED_CDS`, `LINEARIZATION_NOT_ELIGIBLE` (Error), `LINEARIZATION_EXTRA_BASES`, `UPSTREAM_AUG`, `GC_OUT_OF_RANGE` (Warning), `T7_PROMOTER_COUNT` (Error), and the Error issues of the cap and tail reports.

### 3.3 Preconditions and Validation

Null arguments throw `ArgumentNullException`. An empty epitope list, a residue outside the 20, a linker count other than N-1, an unknown enzyme, an invalid stop codon, `CodonMode.Supplied` without a CDS or a supplied CDS that does not translate to the plan, an invalid orderer permutation, a coding sequence over `MrnaCodonStructure.MaxDesignLength` in the joint mode, or a span outside the planned protein throw `ArgumentException`. A modified fraction outside [0, 1] or NaN, a junction k below 1, a non-positive GC window and `AssessStability` with a coding sequence shorter than 14 nt (checked before the immunostimulation fold) throw `ArgumentOutOfRangeException`. Input is upper-cased (ASCII only: U+017F is rejected, not read as S) with U read as T for DNA fields. Coordinates are 0-based, end-exclusive.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate options; resolve the epitope order (given, or the validated permutation of the orderer).
2. Join epitopes and linkers (`MrnaLinkerLibrary.Join`), add signal and MITD (`MrnaSignal.Insert`), prepend Met if needed: planned protein and spans.
3. CDS: validate the supplied CDS, or design codons (`CodonOptimizer.OptimizeSequence` with the forbidden and linearisation sites as `avoidSites`, or `MrnaCodonStructure.Design`), then append the stop run.
4. Leader from the cap initiator, transcript and layout.
5. Round trip (`VerifyRoundTrip`), restriction screen of the transcript, template and linearisation (`AssessLinearization`, spacer search for other enzymes), cap start analysis, tail analysis, 5'UTR analysis, GC report, immunostimulation, optional modified-nucleoside positions, junction windows.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures (Optional)

Linearisation placement: type IIS enzymes get the reverse-complement site after a non-A spacer (default `C`, then 0..12 repeats of the filler until `AssessLinearization` reports Eligible with 0 extra bases); other enzymes get the site directly after the tail (EcoRI: 5 extra bases, Warning). Site counting equals Biopython `search` (both strands, a window once, linear). Element names in site issues: leader, 5'UTR, designed CDS or supplied CDS, 3'UTR, poly(A) tail.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Assembly | dominated by the dsRNA fold of the immunostimulation profile (cubic in the transcript) | O(n) | n = transcript length; the joint mode adds the quadratic lattice of `MrnaCodonStructure` |
| Junction screen | O(N x k x (L + S + R)) | O(output) | |
| GC report | O(n w) | O(n) | `GcSkewCalculator.CalculateWindowedGcContent` (step 1) |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MrnaConstructAssembler.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MrnaConstructAssembler.cs)

- `MrnaConstructAssembler.Assemble`: the full construct (R1-R13).
- `VerifyRoundTrip`: translation check of a CDS against a plan (R4, R7).
- `ScreenJunctions`: junction neo-epitope windows (R9), payload coordinates.
- `AnalyzeGc`: GC report (R11).
- `IEpitopeOrderer`, `CodonMode`, `MrnaConstructOptions`: extension point and options.

### 5.2 Current Behavior

The class lives in the Annotation assembly and namespace `Seqeron.Genomics.Annotation` because it uses `MrnaUtrDesign` (Annotation) and Annotation references MolTools, not the reverse; no existing code is edited. It never repairs: a supplied CDS that does not translate to the plan is refused, a designed CDS is verified after the fact and a failure is an Error issue. The 17-nt T7 core of `MrnaTailCap` (equal to `MrnaIvtTemplate.T7PromoterUpstream`) is used for the single-promoter check of the template, as `MrnaTailCap.AnalyzeTranscriptionStart` does; the linearisation is assessed by `MrnaIvtTemplate.AssessLinearization` (which finds AG-initiated templates since the `FindT7PromoterCores` fix, U8g judgement: `FindT7PromoterCores` is not used for the count because it drops a +1 that is not a purine, which `AnalyzeTranscriptionStart` reports as a Warning and this unit must not turn into an Error). The 18-nt core of `FindT7Promoters` (+1 = G) is not used. `Assemble(...).Junctions` carry protein coordinates (signal included), `ScreenJunctions` payload coordinates. `MrnaConstruct.Stability` holds the `StabilityReport` of MRNA-STABILITY-001 only when `MrnaConstructOptions.AssessStability` is set (it costs a second cubic fold of the transcript); the CDS side is the CDS with its stops, the 5' side leader + 5'UTR, the 3' side 3'UTR + poly(A).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- The BNT162b2 element table and sequence (transcript 4 283 nt = WHO positions 2..4284); the Biopython 1.89 translation and restriction-site counts; the Schubert and Kohlbacher junction windows and count formula; the SEC / MITD / glycine-serine architecture of the Nature 2026 Methods.

**Intentionally simplified:**

- Linker sequence (GGGGS)2 and the other defaults of ASM-01..ASM-08 are conventions; **consequence:** the caller should state what the design needs.
- A designed CDS uses the codon optimiser, not an expression model; **consequence:** no claim about protein yield.
- Joint codon/structure design does not take restriction sites into account; **consequence:** the sites are removed afterwards by synonymous recoding and the structure optimum may be lost.

**Not implemented:**

- Immunogenicity, MHC-binding, cleavage and expression prediction; **users should rely on:** the MHC predictors and expression assays.
- Epitope ordering (MRNA-EPITOPE-ORDER-001 waits on NEO-RANK-001); **users should rely on:** the caller's order or an `IEpitopeOrderer`.
- Selenocysteine and `X` residues; **users should rely on:** the 20 standard residues.

### 5.4 Deviations and Assumptions (Optional)

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Hosting assembly | Deviation | Class in Annotation, not MolTools | accepted | Avoids a project cycle |
| 2 | AG-initiated templates and `FindT7Promoters` | Observation | `AnalyzeTemplate` reports no promoter for AG starts | open | MRNA-IVT-001 owner decides; the assembler uses the 17-nt core |
| 3 | Biopython `cds=True` rejects TGATGA | Deviation | The unit accepts a terminal run of stop codons | accepted | WHO INN 11889 ends TGATGA |
| 4 | Stability slot | Assumption | opt-in (`AssessStability`, default off) because of the second fold; slices as in 5.2 | accepted | no composite score is added |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| N = 1 | no linker, no junction | R1, R9 |
| Spacer "None" or "" | spacer length 0, same protein | Schubert 2016 |
| Window equals a planned epitope (no spacer) | reported with `InPlannedEpitope`, construct unchanged | R9 |
| TTG start | `NO_START_ATG` although Biopython accepts it | R4 |
| TGATGA ending | valid, `StopCodonCount` 2 | WHO INN 11889 |
| Site in a fixed UTR or supplied CDS | Error `SITE_IN_FIXED_ELEMENT` with element and 0-based position | R8 |
| GC window longer than the CDS | the whole CDS is one window | R11 |
| UTR already starting with the initiator | empty leader | R3 |

### 6.2 Limitations

Heuristic scope only: every issue code is a rule check, not a prediction. Defaults are assumptions (section 2.3). The dsRNA fold of the immunostimulation profile makes assembly of a full-length mRNA take seconds to minutes. The joint design is limited to 4 000 nt of coding sequence. Results are not validated for any clinical or diagnostic use.

## 7. Examples and Related Material (Optional)

### 7.1 Worked Example

```csharp
var c = MrnaConstructAssembler.Assemble(
    ["KLLEEVLLL", "ALADGVQKV", "SVASTTTGV"],
    new MrnaConstructOptions { Linkers = ["HDH", "HH"], SignalPeptide = MrnaSignal.Tpa });
// c.PlannedProtein.Length == 109, c.Cds.Length == 330, c.Leader == "A", c.Template.Length == 813
// c.Junctions.Count == 21 (k = 9), c.RoundTrip.Matches, c.IsValid
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [Assemble](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/MrnaConstructAssembler_Assemble_Tests.cs), [VerifyRoundTrip](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/MrnaConstructAssembler_VerifyRoundTrip_Tests.cs), [ScreenJunctions](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/MrnaConstructAssembler_ScreenJunctions_Tests.cs), [AnalyzeGc](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/MrnaConstructAssembler_AnalyzeGc_Tests.cs), [Oracle](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/MrnaConstructAssembler_Oracle_Tests.cs), [Stability](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/MrnaConstructAssembler_Stability_Tests.cs)
- Evidence: [MRNA-ASSEMBLE-001-Evidence.md](../../Evidence/MRNA-ASSEMBLE-001-Evidence.md); TestSpec: [MRNA-ASSEMBLE-001.md](../../../tests/TestSpecs/MRNA-ASSEMBLE-001.md); oracle: [mrna_assemble_oracle.py](../../../tools/review/oracles/B32/mrna_assemble_oracle.py)
- Related algorithms: [Mrna_Epitope_Linker_Library](Mrna_Epitope_Linker_Library.md), [Mrna_Signal_Peptide_MITD](Mrna_Signal_Peptide_MITD.md), [Mrna_Cap_And_PolyA_Tail](Mrna_Cap_And_PolyA_Tail.md), [Mrna_IVT_Template_Design](Mrna_IVT_Template_Design.md), [Mrna_Utr_Design](Mrna_Utr_Design.md), [Mrna_Immunostim](Mrna_Immunostim.md), [Mrna_Modified_Nucleosides](Mrna_Modified_Nucleosides.md), [Mrna_Codon_Structure_Joint_Design](Mrna_Codon_Structure_Joint_Design.md), [Mrna_Stability](Mrna_Stability.md)

## 8. References

1. WHO. INN Proposed List, document 11889 (tozinameran): element table and sequence. https://berthub.eu/articles/11889.doc
2. GenBank PP544446.1, vector BNT162b2 clone Vacc_Batch_FP9359 (Raoult 2024). https://www.ncbi.nlm.nih.gov/nuccore/PP544446.1
3. Nature. 2026. Individualized mRNA vaccines evoke durable T cell immunity in adjuvant TNBC, Methods. https://doi.org/10.1038/s41586-025-10004-2
4. Schubert B, Kohlbacher O. 2016. Designing string-of-beads vaccines with optimal spacers. Genome Med 8:9. https://doi.org/10.1186/s13073-016-0263-6
5. Sahin U et al. 2017. Personalized RNA mutanome vaccines mobilize poly-specific therapeutic immunity against cancer. Nature 547:222. https://doi.org/10.1038/nature23003
6. Cock PJA et al. 2009. Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics 25:1422 (version 1.89 used as reference implementation). https://pypi.org/project/biopython/1.89/
7. UniProtKB P06725, P03485, P00750. https://rest.uniprot.org/uniprotkb/P00750.txt
