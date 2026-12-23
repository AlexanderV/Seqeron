# Fusion Breakpoint Analysis

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-FUSION-003 |
| Related Projects | Seqeron.Genomics.Oncology, Seqeron.Genomics.Core |
| Implementation Status | Framework |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Fusion Breakpoint Analysis classifies a gene-fusion junction and predicts the chimeric protein product. Given the breakpoint site categories on each partner and the coding-frame quantities at the junction, `AnalyzeBreakpoint` reports whether the junction joins two coding regions and whether it preserves the reading frame; `PredictFusionProtein` assembles the chimeric coding sequence (5' partner CDS up to the breakpoint, joined to the 3' partner CDS from the breakpoint), translates it with the standard genetic code, and truncates the peptide at the first stop codon. The behavior is specification-driven (Arriba output schema) and reference-implementation-driven (AGFusion); it is deterministic. Partner CDS sequences and breakpoint offsets are caller-supplied (the library bundles no genome/transcript annotation), so the unit is a Framework algorithm.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A gene fusion joins parts of two genes at a breakpoint. The clinical consequence depends on (a) where each breakpoint falls in its partner — coding sequence (CDS), UTR, intron, exon, or intergenic — and (b) whether the junction keeps the 3' partner's codons in phase with the 5' partner's reading frame. Arriba reports the breakpoint location per partner in its `site1`/`site2` columns and the junction frame in its `reading_frame` column [1]. AGFusion predicts the cDNA/CDS/protein product for each isoform combination and labels the functional effect (in-frame / out-of-frame) [2].

### 2.2 Core Model

**Site categories.** Each breakpoint is one of `5'UTR`, `3'UTR`, `UTR`, `CDS`, `exon`, `intron`, `intergenic` [1].

**Reading-frame call (Arriba `reading_frame`).** Arriba states that "a dot (`.`) indicates that the peptide sequence cannot be predicted, for example, because the transcript sequence could not be determined or because the breakpoint of the 5' gene does not overlap a coding region", and `stop-codon` means "there is a stop codon prior to the fusion junction" [1]. In `get_fusion_peptide_sequence` / `is_in_frame` (`annotate_protein_domains.cpp`) this gives: 5' breakpoint in the 5'UTR or intergenic → `.`; 5' breakpoint in the 3'UTR → `stop-codon`; 3' breakpoint in the 3'UTR or intergenic → no residue translated in the 3' CDS frame → `out-of-frame`; any other combination (CDS, exon, intron, UTR) is classified by frame. A frame call is therefore NOT restricted to CDS-to-CDS junctions. The same table drives `DetectFusions` (ONCO-FUSION-001), so both report one value.

**Executed Arriba oracle (B23 WP5, A1-12).** The Arriba C++ (`annotation.cpp` GTF loader, `output_fusions.cpp`, `annotate_protein_domains.cpp`, compiled with g++ against a stub `sam.h`) was run on 14 500 synthetic fusions of 24 genes (both strands, 4-7 exons, UTRs, introns; CDS/5'UTR/3'UTR/intron/intergenic on either partner; non-coding bases without `T` so that no stop codon appears outside the CDS). Findings beyond the earlier read-only table: (a) fewer than 3 upstream coding bases (no complete upper-case 5' codon) are `out-of-frame` even when the phase matches; (b) a non-CDS 5' breakpoint with no coding base upstream is `.`; (c) when the transcribed 5' bases contain the whole stop codon (5' intron/exon after the CDS end, or an intergenic breakpoint downstream of the 5' gene) the call is `stop-codon`, an intergenic 5' breakpoint upstream of the gene has no transcript (`.`); (d) the 3' side needs a complete in-frame codon (stop codon is not upper case): fewer than 3 retained 3' coding bases → `out-of-frame`; (e) a 3' intergenic breakpoint upstream of the 3' gene (gene fully retained) is not always out-of-frame - it follows the phase rule; (f) Arriba translates through retained intronic/intergenic bases, which shift the frame, so `ThreePrimeStartPhase` is defined as the phase of the first retained 3' base extended over those bases minus the retained non-coding 5' bases. With these rules 98.6 % of 10 500 fusions (3 seeds, both strands) are reproduced; the rest is sequence dependent (junction-spanning stop codon, 5' breakpoint inside the stop codon, stop codon split by a retained intron, < 1 retained 3' codon at the transcript end, stop codons inside retained non-coding bases) and is only available from the peptide (`ClassifyFusionPeptide`, 100 % of the vectors).

**Reading-frame rule.** Reading frames are read as triplets of nucleotides [3]. The 3' partner stays in phase iff the coding bases the 5' partner contributes up to the breakpoint, minus the 3' partner's coding-start phase, is a multiple of three:

```
in-frame  ⟺  (fivePrimeCodingBases − threePrimeStartPhase) mod 3 == 0
```

This is the codon-phase form of AGFusion's check that the chimeric CDS keeps the junction at a codon boundary [2].

**Chimeric CDS and protein (AGFusion).** With the 5' CDS prefix to the breakpoint and the 3' CDS suffix from the breakpoint [2]:

```
cds_5prime = transcript1.coding_sequence[0 : junction5]
cds_3prime = transcript2.coding_sequence[junction3 : ]
chimeric    = cds_5prime + cds_3prime
protein     = translate(chimeric); protein = protein[0 : protein.find("*")]
```

The effect itself is derived by AGFusion from the lengths of the two pieces: in-frame iff both are whole codons, "in-frame (with mutation)" iff their fractional codons sum to 1 (a codon spans the junction), else out-of-frame. For a 3' CDS of whole codons this equals `(len5 + len3) mod 3 == 0`, i.e. the phase rule with phase = `offset mod 3`. Worked check (AGFusion `model.py` logic run with Biopython `translate`): 5' CDS `ATGAAAGGGCCC`, 3' CDS `AAAGATTGGTAA`, (j5=6, j3=3) → `ATGAAAGATTGGTAA` in-frame, `MKDW*` → `MKDW`; (7,4) in-frame (with mutation) `MKDW`; (7,3) out-of-frame, 15 bases `MKGLV`.

For an out-of-frame junction AGFusion trims the chimeric CDS to a whole number of codons before translating (`chimeric[0 : 3*(len//3)]`), so the 3' partner is read in its shifted frame [2]. Translation uses the standard genetic code, NCBI Table 1 [3] (UAA/UAG/UGA = stop).

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | 5' site 5'UTR → NotPredicted (intergenic too unless `FivePrimeStopCodonRetained`); 5' site 3'UTR or stop codon retained → StopCodon; non-CDS 5' site without coding base → NotPredicted; < 3 upstream coding bases → OutOfFrame; 3' site 3'UTR, intergenic without `ThreePrimeCodingBases ≥ 3`, or `ThreePrimeCodingBases < 3` → OutOfFrame; otherwise the codon-phase rule | Arriba `reading_frame` semantics [1], executed Arriba oracle (`OncologyAnalyzer_ArribaFrameOracle_Tests`) |
| INV-02 | InFrame ⟺ `(fivePrimeCodingBases − threePrimeStartPhase) mod 3 == 0` | Triplet reading frame [3]; AGFusion frame rule [2] |
| INV-03 | The predicted peptide contains no internal stop; translation ends at the first stop codon | AGFusion `protein[0:find("*")]` [2] |
| INV-06 | `Effect = StopCodon` iff the first stop codon has ≥ 2 of its bases in the 5' prefix | Arriba `is_in_frame` stop before the junction marker [1] |
| INV-04 | ChimericCds = 5' CDS prefix (length `junction5`) ++ 3' CDS suffix (from `junction3`) | AGFusion concatenation [2] |
| INV-05 | An out-of-frame chimeric CDS is trimmed to whole codons before translation | AGFusion out-of-frame branch [2] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| fusion | FusionBreakpoint | required | Partners, per-partner site categories, and codon-frame quantities (+ optional `FivePrimeStopCodonRetained`, `ThreePrimeCodingBases` = -1 unknown) | FivePrimeCodingBases ≥ 0; ThreePrimeStartPhase ∈ {0,1,2} for a frame call |
| transcripts | (string FivePrimeCds, string ThreePrimeCds) | required | Full partner CDS sequences (DNA, A/C/G/T) | non-null; offsets in range of their CDS |

The breakpoint offsets are taken from `fusion`: the 5' prefix length is `FivePrimeCodingBases`, the 3' suffix start is `ThreePrimeStartPhase`. In `PredictFusionProtein` that value is a 0-based offset into the 3' CDS (any value in `[0, len]`); the frame uses its codon phase `offset mod 3`.

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| BreakpointAnalysis.BreakpointInCoding | bool | True iff both breakpoints are CDS |
| BreakpointAnalysis.FrameStatus | BreakpointFrameStatus | InFrame / OutOfFrame / StopCodon / NotPredicted |
| FusionProteinPrediction.ChimericCds | string | 5' CDS prefix ++ 3' CDS suffix (uppercased DNA) |
| FusionProteinPrediction.Peptide | string | Translated peptide, truncated at first stop codon |
| FusionProteinPrediction.Effect | BreakpointFrameStatus | InFrame / OutOfFrame / StopCodon |
| FusionProteinPrediction.InFrameWithMutation | bool | AGFusion `in-frame (with mutation)`: in-frame and a codon spans the junction |
| FusionProteinPrediction.HasPrematureStop | bool | True iff a stop codon was reached before the ORF end |

### 3.3 Preconditions and Validation

Inputs are case-normalized to uppercase DNA. CDS strings must be non-null (`ArgumentNullException`). Offsets must be within their CDS for the protein prediction (`ArgumentOutOfRangeException`); `AnalyzeBreakpoint` throws on invalid frame quantities (negative count, phase ∉ {0,1,2}) only when both breakpoints are CDS (delegating to `IsInFrame`); for a non-CDS junction invalid/absent quantities give NotPredicted. Translation is 0-based, frame 0, codons read 5'→3' in triplets; a trailing partial codon is not translated.

## 4. Algorithm

### 4.1 High-Level Steps

1. `AnalyzeBreakpoint`: apply the Arriba site table (INV-01), else the codon-phase rule.
2. `PredictFusionProtein`: take the 5' CDS prefix `[0:junction5]` and the 3' CDS suffix `[junction3:]`; concatenate.
3. Determine the frame effect (in-frame / out-of-frame) by the codon-phase rule (phase = 3' offset mod 3).
4. Translate the chimeric CDS codon-by-codon with the standard genetic code, stopping at the first stop codon; report the peptide and a premature-stop flag.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- Site categories follow Arriba `site1`/`site2` values [1].
- The genetic code is the shared `Seqeron.Genomics.Core.GeneticCode.Standard` (NCBI Table 1); the codon table is not duplicated here.
- `CodonLength = 3` (triplet reading frame) [3].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| AnalyzeBreakpoint | O(1) | O(1) | constant-time site/frame checks |
| PredictFusionProtein | O(n) | O(n) | n = chimeric CDS length; one pass over codons |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.Fusions.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Fusions.cs)

- `OncologyAnalyzer.AnalyzeBreakpoint(FusionBreakpoint)`: site categories + junction reading-frame consequence.
- `OncologyAnalyzer.PredictFusionProtein(FusionBreakpoint, (string, string))`: chimeric CDS, translation, first-stop truncation.
- Reuses `OncologyAnalyzer.IsInFrame(int, int)` (ONCO-FUSION-001) and `Seqeron.Genomics.Core.GeneticCode.Standard.Translate`.

### 5.2 Current Behavior

The repository has no genome/GTF/transcript database, so partner CDS sequences and breakpoint offsets are passed in directly rather than resolved from an annotation as AGFusion does. The concatenation, frame rule, translation, and first-stop truncation match AGFusion exactly; only the source of the inputs differs (an API-shape decision, no output change). No substring search is performed (the chimeric CDS is built by slice/concat), so the repository suffix tree is not applicable.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Site categories from the Arriba `site1`/`site2` vocabulary [1].
- Arriba `reading_frame` site table (`.` / `stop-codon` / `out-of-frame` / frame rule), shared with `DetectFusions` [1].
- Codon-phase in-frame rule `(b − p) mod 3 == 0` [2][3].
- Chimeric CDS = 5' prefix ++ 3' suffix; translate; truncate at first stop; out-of-frame trims to whole codons [2].

**Intentionally deviating:**

- AGFusion's `protein_seq[0:protein_seq.find("*")]` evaluates `find` = −1 when no stop exists and so drops the last residue (`ATGAAAGATGGT` → AGFusion "MKD", Biopython `translate()` = "MKDG"). This is a slicing defect of the reference, not a modelled behaviour: the full peptide is returned and `HasPrematureStop = false`.
- AGFusion's "in-frame (with mutation)" is the `InFrameWithMutation` flag (Effect stays `InFrame`).

**Not implemented:**

- Transcript/isoform resolution from a genome annotation, Pfam domain architecture, and the assembled `fusion_transcript`/`peptide_sequence` glyphs (`|`, lowercase, `___`); **users should rely on:** AGFusion / Arriba for full isoform-aware visualization.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| 5' breakpoint in 5'UTR/intergenic | FrameStatus = NotPredicted | Arriba `reading_frame = .` [1] |
| 5' breakpoint in 3'UTR | StopCodon | Arriba `stop-codon` [1] |
| 3' breakpoint in 3'UTR/intergenic (no retained gene) | OutOfFrame | no 3' residue in frame [1] |
| 5' intron/exon/intergenic with `FivePrimeStopCodonRetained` | StopCodon | executed Arriba |
| < 3 upstream coding bases / < 3 retained 3' coding bases | OutOfFrame | executed Arriba (no complete upper-case codon) |
| non-CDS 5' site, 0 coding bases upstream | NotPredicted | executed Arriba |
| Stop codon with ≥ 2 bases in the 5' prefix | Effect = StopCodon | Arriba `is_in_frame` [1] |
| Premature stop in chimeric ORF | Peptide truncated, HasPrematureStop = true | AGFusion `protein[0:find("*")]` [2] |
| Out-of-frame junction | CDS trimmed to whole codons; 3' read shifted | AGFusion out-of-frame branch [2] |
| Empty 3' CDS suffix | Peptide from 5' prefix only | Concatenation with empty suffix [2] |
| 3' offset ≥ 3 in `PredictFusionProtein` | frame from `offset mod 3` | AGFusion piece-length rule |
| ThreePrimeStartPhase ∉ {0,1,2} in `AnalyzeBreakpoint` (CDS::CDS) | ArgumentOutOfRangeException via IsInFrame | Phase is a codon offset (0,1,2) |

### 6.2 Limitations

No isoform/annotation resolution, no protein-domain annotation, no read-level transcript assembly, and no handling of non-template insertions at the junction. Arriba additionally resolves the frame from transcript isoforms and breaks ties across isoforms; here the caller supplies one coding-base count and phase. Frame is determined solely from the supplied coding-base count and phase; if those are wrong the call is wrong (the documented pitfall is using gene-level rather than CDS-level lengths).

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var bp = new OncologyAnalyzer.FusionBreakpoint(
    "EML4", "ALK",
    OncologyAnalyzer.BreakpointSite.Cds, OncologyAnalyzer.BreakpointSite.Cds,
    FivePrimeCodingBases: 6, ThreePrimeStartPhase: 0);

var analysis = OncologyAnalyzer.AnalyzeBreakpoint(bp);          // FrameStatus = InFrame
var protein  = OncologyAnalyzer.PredictFusionProtein(bp, ("ATGAAA", "GATGGT"));
// protein.ChimericCds = "ATGAAAGATGGT"; protein.Peptide = "MKDG"; Effect = InFrame
```

**Numerical walk-through:** chimeric `ATGAAAGATGGT` → codons ATG(M) AAA(K) GAT(D) GGT(G) → `MKDG`. With 3' CDS `GATTAAGGT`: chimeric `ATGAAAGATTAAGGT` → ATG(M) AAA(K) GAT(D) TAA(stop) → peptide `MKD`, HasPrematureStop = true.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_AnalyzeBreakpoint_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_AnalyzeBreakpoint_Tests.cs) — covers INV-01..INV-05
- Evidence: [ONCO-FUSION-003-Evidence.md](../../../docs/Evidence/ONCO-FUSION-003-Evidence.md)
- Related algorithms: [Fusion_Gene_Detection](Fusion_Gene_Detection.md), [Known_Fusion_Database_Lookup](Known_Fusion_Database_Lookup.md)

## 8. References

1. Uhrig S, Ellermann J, Walther T, et al. 2021. Accurate and efficient detection of gene fusions from RNA sequencing data. *Genome Research* 31(3):448–460. https://doi.org/10.1101/gr.257246.119 (output schema: https://github.com/suhrig/arriba/wiki/05-Output-files).
2. Murphy C, Elemento O. 2016. AGFusion: annotate and visualize gene fusions. *bioRxiv* 080903. https://doi.org/10.1101/080903 (source: https://raw.githubusercontent.com/murphycj/AGFusion/master/agfusion/model.py).
3. Badger JH, Olsen GJ. 1999. CRITICA: Coding Region Identification Tool Invoking Comparative Analysis. *Mol Biol Evol* 16(4):512–524. https://doi.org/10.1093/oxfordjournals.molbev.a026133 (via https://en.wikipedia.org/wiki/Reading_frame).
</content>

## Review 2026-12 (B23 WP5)
- A1-12: Arriba executed (see 'Executed Arriba oracle' above); `FusionBreakpoint`/`FusionCandidate` gained optional `FivePrimeStopCodonRetained`, `ThreePrimeCodingBases`; `ClassifyJunctionFrame` rules extended.
- A1-13: `IsInFrame` / `PredictFusionProtein` cross-checked against Biopython (`Seq.translate(table=1, to_stop=True)`; independent translation-tail in-frame test) on 150 random CDS pairs / offsets / phases: identical (F21 no-stop deviation locked: Biopython keeps `MKDG`, AGFusion gives `MKD`).
