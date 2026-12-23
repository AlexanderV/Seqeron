# mRNA 5' Cap Compatibility and Poly(A) Tail Design

| Field | Value |
|-------|-------|
| Algorithm Group | MolTools / mRNA construct design |
| Test Unit ID | MRNA-TAIL-CAP-001 |
| Related Projects | Seqeron.Genomics.MolTools, Seqeron.Mcp.MolTools |
| Implementation Status | Reference |
| Last Reviewed | 2026-12-23 |

Research-grade, alpha, not for clinical or diagnostic use.

## 1. Overview

A co-transcriptional cap analogue only works if the in-vitro-transcription (IVT) template starts with the initiating nucleotides the analogue pairs with, and the poly(A) tail encoded in the plasmid must be both stable in E. coli and functional in the cell. This unit (a) checks the transcription start of a template against a cap analogue, and (b) builds and diagnoses poly(A) tails (homopolymer, segmented, BNT162b2 A30-linker-A70). It is a rule-based check from published design rules; it does not predict capping efficiency.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Cap0 = m7GpppN, Cap1 = m7GpppNm, Cap2 = m7GpppN1mN2m [2]. The CleanCap AG trinucleotide requires the template to start 5' AG 3' after the T7 class III promoter TAATACGACTCACTATA [1]; the ARCA dinucleotide initiates from G [2][11]. T7 RNA polymerase needs a purine at +1 and slips on GGG [9]; AG-start templates initiate predominantly at +2 G [10]. The BNT162b2 drug substance uses a Cap1 analogue with an AG initiator, a 53-nt 5'-UTR and the 110-nt tail A30-GCAUAUGACU-A70 [5][6][12]. Segmented tails with spacers reduce plasmid recombination (A120 recombines in more than 50 % of clones; 2x60 with a 6-nt spacer below 20 %) without changing translation [7]; an A120 reference length and an unmasked 3' end are recommended [8][6].

### 2.2 Core Model

Start check: first promoter occurrence defines +1; initiator = +1+2. Errors: no promoter, fewer than two nucleotides after it, initiator not matching the analogue (ARCA: +1 = G; AG analogues: AG; trinucleotide N: N + G). Warnings: C/T at +1 without analogue, AG start without AG analogue, +1..+3 = GGG, analogue with pyrimidine first nucleotide (capping 54-60 % against 80-90 %) [2][9][10].

Tail analysis: A runs; non-A element = maximal stretch starting and ending in a non-A with no run of 4 or more A inside [6, [0026]]. Warnings: longest A run below 12 (PABP) [7] or above 70 (ASM-01); 3' end not A [8][6]; element not wholly inside positions 21..80 (ASM-02) or flanked by fewer than 20 A [6, [0020]-[0022]]. Info: length below 120 [8].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | A contiguous A run above 70 is flagged; the sources show 70 stable and 120 unstable but no boundary in between. | Advisory warning may be too early or late. |
| ASM-02 | "Element located within positions 21 to 80" [6] means the whole element lies in 21..80. | Elements straddling the border are flagged. |
| ASM-03 | `AnalyzeTemplate` takes the tail length from the caller; no automatic tail delimiting. | Wrong length analyses the wrong region. |
| ASM-04 | First promoter occurrence defines +1; a spacer's A merges with the neighbouring A run in a sequence-only analysis. | Designer's segmentation is not recoverable from sequence. |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Built length = sum of segments + sum of spacers (110, 120, 121, 126, 132 in the sources). | Construction [7][5] |
| INV-02 | Reverse complement of the template strand equals the coding strand; no U in DNA output. | Watson-Crick pairing |
| INV-03 | Every A lies in exactly one A run; non-A elements are disjoint and cover every non-A position. | Definition of the report |
| INV-04 | `IsCompatible` iff no Error issue. | API contract |
| INV-05 | Case and T/U spelling do not change a report. | API contract |
| INV-06 | Linker GCAUAUGACU has 2 G, 2 C, 3 U, 3 A and no 4-A run. | [6] |
| INV-07 | Required initiator is N + G for a trinucleotide, G for ARCA. | [2][11] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| templateCodingStrand | string | required | IVT template, coding strand | not null; U read as T |
| analogue | `CapAnalogue?` | required | `Arca`, `CleanCapAG`, `CleanCapAG3OMe`, `Bnt162b2Analogue`, `Trinucleotide(N, with2OMe)` or null | |
| tail | string | required | poly(A) tail | not null; T read as U |
| segmentLengths, spacers | lists | required | segmented tail | each segment >= 1; spacers = segments-1 or 1 |
| tailLength | int | required | tail region at the 3' end of a template | 1..template length |

### 3.2 Output / Return Value

`CapStartAnalysis` (promoter index 0-based or -1, initiator, required initiator, cap type, compatible flag, issues), `PolyATailReport` (length, A runs, longest run, non-A elements with 1-based start, open 3' end, issues), `TailCapTemplateReport` (both). Issue codes are stable strings with severity Info, Warning or Error.

### 3.3 Preconditions and Validation

Null arguments: `ArgumentNullException`. Builder with length or segment below 1: `ArgumentOutOfRangeException`; empty segment list, wrong spacer count, empty or non-ACGU spacer, invalid trinucleotide nucleotide: `ArgumentException`. Analysis of invalid input is reported as an Error issue (`NO_T7_PROMOTER`, `START_TOO_SHORT`, `EMPTY_TAIL`, `INVALID_CHARACTER`), not thrown.

## 4. Algorithm

### 4.1 High-Level Steps

1. Normalise (upper case, U to T for templates, T to U for tails).
2. Start check: locate the promoter, read +1+2, apply the error and warning rules.
3. Tail: scan A runs, group non-A positions separated by at most 3 A into elements, apply the window and flank rules.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| AnalyzeTranscriptionStart | O(n) | O(n) | n = template length |
| AnalyzeTail, builders | O(n) | O(n) | n = tail length |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MrnaTailCap.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaTailCap.cs)

- `MrnaTailCap.AnalyzeTranscriptionStart`, `Trinucleotide` and the analogue statics, `BuildPolyATail`, `BuildSegmentedPolyATail`, `BuildBnt162b2PolyATail`, `ToCodingStrandDna`, `ToTemplateStrandDna`, `AnalyzeTail`, `AnalyzeTemplate`

MCP tools: `mrna_cap_start_check`, `mrna_polya_build`, `mrna_polya_analyze`.

### 5.2 Current Behavior

Each issue code is reported once per report even if several elements trigger it. Elements are reported in upper-case RNA spelling.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Template rules of CleanCap AG and ARCA [1][2][11]; purine and GGG rules [9][10]; BNT162b2 tail and linker [5][6]; Trepotec formats [7]; flank and window rules [6].

**Intentionally simplified:**

- No capping-efficiency prediction (depends on template and RNA structure [1]); **consequence:** compatibility and warnings only.
- Phosphorothioate ARCAs and Cap2 analogues are not modelled; **consequence:** use a trinucleotide or ARCA of the same initiator.

**Not implemented:**

- Automatic delimiting of a tail inside a template (ASM-03); **users should rely on:** the known tail length.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| CleanCap AG on `GGG` start | `INITIATOR_MISMATCH` + `START_GGG_SLIPPAGE` | [1][9] |
| Spacer beginning/ending in A (Trepotec NsiI `AUGCAU`) | A joins the neighbouring run; element `UGCAU` at 62 | ASM-04 [7] |
| Tail with non-A end | `MASKED_3_PRIME_END`, open end false | [8][6] |
| Two promoters | First defines +1 | ASM-04 |

### 6.2 Limitations

The 40-60 A segment definition [7] and the A30L70 design [6] disagree; neither is an error. Thresholds 70 and 21..80 are advisory (ASM-01, ASM-02).

## 7. Examples and Related Material

### 7.1 Worked Example

```csharp
var a = MrnaTailCap.AnalyzeTranscriptionStart("TAATACGACTCACTATAAGGCCACC", MrnaTailCap.CleanCapAG); // initiator AG, compatible
var tail = MrnaTailCap.BuildBnt162b2PolyATail();            // A30 GCAUAUGACU A70, 110 nt
var rep = MrnaTailCap.AnalyzeTail(tail);                    // one element at 31, issues: LENGTH_BELOW_120 (Info)
string template = MrnaTailCap.ToTemplateStrandDna(tail);    // T70 AGTCATATGC T30
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [MrnaTailCap_AnalyzeTranscriptionStart_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaTailCap_AnalyzeTranscriptionStart_Tests.cs), [MrnaTailCap_PolyATail_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaTailCap_PolyATail_Tests.cs) cover INV-01 to INV-07
- Evidence: [MRNA-TAIL-CAP-001-Evidence.md](../../Evidence/MRNA-TAIL-CAP-001-Evidence.md)
- Related: [Mrna_Signal_Peptide_MITD](Mrna_Signal_Peptide_MITD.md)

## 8. References

1. TriLink CleanCap Reagent AG insert N-7113. https://www.trilinkbiotech.com/media/productattach/n/7/n7113_insert_v3.pdf
2. Sikorski PJ et al. 2020. NAR 48:1607. https://doi.org/10.1093/nar/gkaa032
3. Golojuch S et al. 2025. Nat Commun. https://doi.org/10.1038/s41467-025-64257-6
4. Henderson JM et al. 2021. Curr Protoc 1:e39. https://doi.org/10.1002/cpz1.39
5. BioNTech BNT162b2 3.2.S.1.2 (UK FOI 22-1116). https://assets.publishing.service.gov.uk/media/65e702542f2b3bd5107cd85f/FOI_22-1116_-_attachment.pdf
6. EP 3 167 059 B1, Stabilization of poly(A) sequence encoding DNA sequences. https://data.epo.org/publication-server/rest/v1.2/patents/EP3167059NWB1/document.html
7. Trepotec Z et al. 2019. RNA 25:507. https://doi.org/10.1261/rna.069286.118
8. Holtkamp S et al. 2006. Blood 108:4009. https://doi.org/10.1182/blood-2006-04-015024
9. Imburgio D et al. 2000. Biochemistry 39:10419. https://doi.org/10.1021/bi000365w
10. Kuzmine I et al. 2003. JBC 278:2819. https://doi.org/10.1074/jbc.M208405200
11. Grudzien-Nogalska E et al. 2007. RNA 13:1745. https://doi.org/10.1261/rna.701307
12. NCBI nuccore OR134577.1, PP544446.1. https://www.ncbi.nlm.nih.gov/nuccore/OR134577.1
