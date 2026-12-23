# mRNA 5'UTR / 3'UTR Design

| Field | Value |
|-------|-------|
| Algorithm Group | MolTools / mRNA construct design |
| Test Unit ID | MRNA-UTR-001 |
| Related Projects | Seqeron.Genomics.Annotation (hosts the class and namespace), Seqeron.Mcp.MolTools |
| Implementation Status | Simplified |
| Last Reviewed | 2026-12-23 |

Research-grade, alpha, not for clinical or diagnostic use.

## 1. Overview

`MrnaUtrDesign` supplies a library of ten published UTR sequences (the BNT162b2 and mRNA-1273 vaccine UTRs and the human alpha-/beta-globin UTRs), scores the Kozak context of a start codon, lists every AUG in a 5'UTR with its frame and uORF/oORF kind, checks 5'UTR secondary structure against the energies known to impede scanning, screens a 3'UTR for miRNA target sites and designs perfectly complementary detargeting sites. The rules are specification-driven (published consensus motifs and thresholds); the fold and the site finder are delegated to `RnaSecondaryStructure` and `MiRnaAnalyzer`. The numeric Noderer 2014 position weight matrix is not available (BLOCKED) so the Kozak output is a rule-of-thumb class plus motif match counts, not a quantitative efficiency.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Scanning 40S subunits start at the first AUG in a good context: the vertebrate consensus is GCCGCCA/GCCAUGG, a purine at -3 occurs in 97% of vertebrate mRNAs, and any upstream AUG (in or out of frame) can divert initiation [Kozak 1987]. A G at +4 augments recognition and the context does not generally extend beyond +4 [Kozak 1997]. A uORF is an AUG..stop closed before the CDS start; an oORF starts upstream and ends downstream of the CDS AUG, out-of-frame starts being the strongly repressive case [Johnstone 2016; Calvo 2009]. A hairpin of about -50 kcal/mol blocks scanning (85-95% loss), -30 kcal/mol at the AUG does not, and near the cap efficiency falls abruptly between -25 and -35 kcal/mol [Kozak 1986; Babendure 2006]. Vaccine UTRs: BNT162b2 5'UTR 52 nt (alpha-globin derived, optimised Kozak), 3'UTR 295 nt = AES segment 136 nt + mtRNR1 segment 139 nt; mRNA-1273 5'UTR 56 nt and 3'UTR 116 nt (HBA1 derived, one AUG removed, stop codons added) [WHO INN 11889; Moderna 3.2.S.1.2; Xia 2021; Orlandini von Niessen 2019]. miRNA detargeting uses perfectly complementary sites (miR-122, miR-142) in the 3'UTR [Brown 2006; Jain 2018].

### 2.2 Core Model

- Context string: positions -6..-1, AUG, +4, +5 (11 characters; '-' where the sequence has no such position).
- Rule-of-thumb class [Noderer 2014]: Strong = purine (A/G) at -3 and G at +4; Adequate = exactly one; Weak = neither.
- Consensus matches: -6..-1 against GCCRCC plus +4 = G (0..7) [Kozak 1987]. Noderer motif matches: -6..-1 against RYMRMV, +4 = G, +5 = C (0..8) [Noderer 2014].
- Upstream AUG: every AUG triplet of the 5'UTR (overlapping counted); frame = (UTR length - start) mod 3; first in-frame stop codon read through UTR + CDS; `UpstreamOrf` iff that stop ends within the UTR, else `InFrameExtension` for frame 0 and `OverlappingOrf` otherwise.
- Structure risk from the more stable of the UTR-only and UTR + 30 nt CDS MFE: Blocking <= -50, High (-50, -35], TransitionBand (-35, -25], Low > -25 kcal/mol.
- Detargeting site = reverse complement of the whole mature miRNA, repeated `copies` times, joined by a spacer.

### 2.3 Modeling Assumptions (Optional)

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Strong/Adequate/Weak labels for the -3R/+4G classes (A1) | Labels are a convention; no efficiency is implied (Noderer 2014 shows cooperativity) |
| ASM-02 | A context position before the 5' end is a non-match, shown as '-' (A2) | Short leaders score lower than a hypothetical longer one |
| ASM-03 | `InFrameExtension` label for an in-frame upstream AUG without a stop before the CDS (A3) | Such an AUG produces an N-terminally extended protein rather than an uORF |
| ASM-04 | Copies and spacer of a detargeting design are caller choices (A4) | No sourced optimum exists |
| ASM-05 | Whole-window MFE is a proxy for the single-hairpin energies of Kozak 1986 / Babendure 2006 (A5) | Over- or under-calls multi-hairpin windows |
| ASM-06 | 30 nt of CDS in the second window (A6) | The ribosome-footprint scale is only approximated |
| ASM-07 | Threshold boundaries (-25, -35, -50) belong to the more severe class (A7) | Sources give ranges, not these cut points |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Every library sequence equals the opened source record (ACGT only, non-empty Source) | Sequences are transcribed from WHO INN 11889, Moderna 3.2.S.1.2 and RefSeq |
| INV-02 | Segments lie inside their element, `AlignedLength == End - Start`, `Identities <= AlignedLength` | Local alignment against NM_001130.6 / NC_012920.1 / NM_000558.5 |
| INV-03 | `FindUpstreamAugs` returns exactly the AUG triplets of the UTR in increasing start | Kozak 1987: any upstream AUG |
| INV-04 | Frame and kind follow section 2.2 | Johnstone 2016; Calvo 2009 |
| INV-05 | Strength is a function of -3 and +4 only | Noderer 2014 rule of thumb |
| INV-06 | 0 <= ConsensusMatches <= 7, 0 <= NodererMotifMatches <= 8 | Motif lengths |
| INV-07 | T/U and case do not change any result | Repository convention |
| INV-08 | `ScreenMiRnaSites` equals `MiRnaAnalyzer.FindTargetSites` per miRNA in input order | Delegation |
| INV-09 | `DesignTargetSites` has length n*len(m) + (n-1)*len(spacer) | Jain 2018 |
| INV-10 | `ClassifyStructureEnergy` is monotone in the MFE | Section 2.2 |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `fivePrimeUtr` | string | required | 5'UTR | ACGTU any case; empty allowed |
| `cds` | string | required | CDS (or its head) | starts with AUG, >= 3 nt, ACGTU |
| `sequence`, `augIndex` | string, int | required | sequence and 0-based index of the A of an AUG | AUG must be at the index |
| `cdsHeadLength` | int | 30 | CDS nt folded together with the UTR | >= 0, clipped to the CDS length |
| `threePrimeUtr`, `miRnas`, `minScore` | string, list, double | 0.0 | screen inputs | non-null |
| `miRna`, `copies`, `spacer` | MiRna, int, string | "" | detargeting design | copies >= 1; spacer ACGTU |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Library`, `Find` | `UtrElement` | Id, Part, DNA sequence, Source, Segments (0-based, end-exclusive) |
| `KozakContext` | record | AugIndex, 11-char Context, MinusThree, PlusFour, Strength, ConsensusMatches, NodererMotifMatches |
| `UpstreamAug` | record | Start, Frame, StopEnd (0-based end-exclusive in UTR + CDS, null = none), Kind, Context |
| `FivePrimeStructureCheck` | record | MFE and dot-bracket of both windows (kcal/mol), CdsHeadLength, Risk |
| `MiRnaSiteScreen` | record | miRNA name and its `MiRnaAnalyzer.TargetSite` list |
| `DesignTargetSites` | string | RNA alphabet |

### 3.3 Preconditions and Validation

Null arguments throw `ArgumentNullException`; empty sequence/CDS, a CDS that does not start with AUG, a character outside ACGTU, an index without AUG or a bad spacer throw `ArgumentException`; an index outside the sequence, `copies < 1` or a negative head length throw `ArgumentOutOfRangeException`. Input is upper-cased with T read as U.

## 4. Algorithm

### 4.1 High-Level Steps

1. Normalise and validate the input.
2. Kozak: cut the 11-character context, read -3/+4/+5, count matches, derive the class.
3. Upstream AUGs: scan the UTR for AUG, walk codons through UTR + CDS to the first stop, classify.
4. Structure: fold UTR and UTR + CDS head with `RnaSecondaryStructure.CalculateMfeStructure`; classify the lower MFE.
5. miRNA: delegate to `MiRnaAnalyzer.FindTargetSites`; design = reverse complement x copies.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures (Optional)

Thresholds -50 / -35 / -25 kcal/mol: [Kozak 1986], [Babendure 2006]; cut points are ASM-07. Motifs GCCRCC+G [Kozak 1987], RYMRMV+GC [Noderer 2014].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Kozak | O(1) after normalisation | O(n) | |
| Upstream AUGs | O(a * n) | O(n) | a = number of AUGs |
| Structure | cubic in the window (Zuker) | quadratic | windows are UTR (+30 nt) |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MrnaUtrDesign.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MrnaUtrDesign.cs)

- `MrnaUtrDesign.Library`, `Find`: published elements.
- `ScoreKozak`, `FindUpstreamAugs`, `CheckFivePrimeStructure`, `ClassifyStructureEnergy`, `AnalyzeFivePrimeUtr`: 5'UTR analysis.
- `ScreenMiRnaSites`, `DesignTargetSites`: 3'UTR detargeting.

### 5.2 Current Behavior

The file lives in the Annotation assembly and namespace `Seqeron.Genomics.Annotation`: `MiRnaAnalyzer` is in Annotation and Annotation references MolTools, so a MolTools-assembly class could not use it without a project cycle (and architecture rule 22 ties namespace to assembly). No existing code is edited.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Library sequences, segment coordinates and identities of the opened records; the GCCRCC and RYMRMV motifs; the -3R/+4G rule; uORF/oORF definitions; the Kozak 1986 / Babendure 2006 energy anchors (-50 blocks, -30 does not, -25..-35 transition).

**Intentionally simplified:**

- Kozak strength: a three-class rule of thumb instead of the Noderer 2014 position weight matrix; **consequence:** no quantitative efficiency.
- Structure: whole-window MFE as proxy for hairpin energies; **consequence:** cut points are ASM-05 / ASM-07.

**Not implemented:**

- Noderer 2014 Supplementary Table S1 PWM, Forsbach 2008 motifs, the hBg / 2hBg 3'UTR elements of Holtkamp 2006 / Orlandini 2019, miRNA site fragments of Jain 2018; **users should rely on:** the rule-based class and caller-supplied sequences (sources unreachable, BLOCKED).

### 5.4 Deviations and Assumptions (Optional)

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Threshold cut points | Assumption | Risk class boundaries | accepted | ASM-05, ASM-07 |
| 2 | Hosting assembly | Deviation | Class in the Annotation assembly/namespace, not MolTools | accepted | Avoids a project cycle |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty 5'UTR | valid; Context `------AUG..`, no upstream AUG | ASM-02 |
| AUG within 6 nt of the 5' end | missing positions '-' and non-matches | ASM-02 |
| `AUGAUG` | AUG at 0 and 3 | overlapping counted (INV-03) |
| CDS shorter than the head | head clipped | ASM-06 |

### 6.2 Limitations

Rule-based, not quantitative; whole-window MFE is a proxy; only ten elements, the hBg 3'UTR of Orlandini 2019 is not included; miRNA screening reports all `MiRnaAnalyzer` site classes including offset 6mers; results depend on the Turner 2004 implementation (within 3 kcal/mol of ViennaRNA 2.8.0 on the library leaders).

## 7. Examples and Related Material (Optional)

### 7.1 Worked Example

```csharp
UtrElement u5 = MrnaUtrDesign.Find("BNT162b2_5UTR")!;
FivePrimeUtrReport rep = MrnaUtrDesign.AnalyzeFivePrimeUtr(u5.Sequence, "AUGUUCGUGUUC");
// rep.Kozak.Strength == KozakStrength.Adequate (A at -3, U at +4), rep.UpstreamAugs is empty
string site = MrnaUtrDesign.DesignTargetSites(MiRnaAnalyzer.CreateMiRna("hsa-miR-122-5p", "UGGAGUGUGACAAUGGUGUUUG"), 1);
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [MrnaUtrDesign_Library_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaUtrDesign_Library_Tests.cs), [Kozak](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaUtrDesign_Kozak_Tests.cs), [UpstreamAug](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaUtrDesign_UpstreamAug_Tests.cs), [MiRnaScreen](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaUtrDesign_MiRnaScreen_Tests.cs), [Structure](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaUtrDesign_Structure_Tests.cs) - cover INV-01..INV-10
- Evidence: [MRNA-UTR-001-Evidence.md](../../Evidence/MRNA-UTR-001-Evidence.md)
- Related algorithms: [Mrna_Signal_Peptide_MITD](Mrna_Signal_Peptide_MITD.md)

## 8. References

1. Kozak M. 1987. An analysis of 5'-noncoding sequences from 699 vertebrate messenger RNAs. Nucleic Acids Res 15:8125. https://doi.org/10.1093/nar/15.20.8125
2. Kozak M. 1997. Recognition of AUG and alternative initiator codons is augmented by G in position +4 but is not generally affected by the nucleotides in positions +5 and +6. EMBO J 16:2482. https://doi.org/10.1093/emboj/16.9.2482
3. Kozak M. 1986. Influences of mRNA secondary structure on initiation by eukaryotic ribosomes. PNAS 83:2850. https://doi.org/10.1073/pnas.83.9.2850
4. Babendure JR et al. 2006. Control of mammalian translation by mRNA structure near caps. RNA 12:851. https://doi.org/10.1261/rna.2309906
5. Noderer WL et al. 2014. Quantitative analysis of mammalian translation initiation sites by FACS-seq. Mol Syst Biol 10:748. https://doi.org/10.15252/msb.20145136
6. Johnstone TG et al. 2016. Upstream ORFs are prevalent translational repressors in vertebrates. EMBO J 35:706. https://doi.org/10.15252/embj.201592759
7. Calvo SE et al. 2009. Upstream open reading frames cause widespread reduction of protein expression. PNAS 106:7507. https://doi.org/10.1073/pnas.0810916106
8. Xia X. 2021. Detailed dissection and critical evaluation of the Pfizer/BioNTech and Moderna mRNA vaccines. Vaccines 9:734. https://doi.org/10.3390/vaccines9070734
9. Orlandini von Niessen AG et al. 2019. Improving mRNA-based therapeutic gene delivery by expression-augmenting 3' UTRs. Mol Ther 27:824. https://doi.org/10.1016/j.ymthe.2018.12.011
10. Brown BD et al. 2006. Endogenous microRNA regulation suppresses transgene expression in hematopoietic lineages. Nat Med 12:585. https://doi.org/10.1038/nm1398
11. Jain R et al. 2018. MicroRNAs enable mRNA therapeutics to selectively program cancer cells. Nucleic Acid Ther 28:285. https://doi.org/10.1089/nat.2018.0734
12. WHO INN 11889 (tozinameran) sequence document. https://berthub.eu/articles/11889.doc
13. Moderna mRNA-1273 3.2.S.1.2 Structure (UK FOI 22/1004). https://assets.publishing.service.gov.uk/media/659e8576e96df5000df843c2/FOI_22-1004_PDF_attachment___2_.pdf
