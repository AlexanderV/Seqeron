# mRNA In-Vitro-Transcription Template Design

| Field | Value |
|-------|-------|
| Algorithm Group | MolTools / mRNA construct design |
| Test Unit ID | MRNA-IVT-001 |
| Related Projects | Seqeron.Genomics.MolTools, Seqeron.Mcp.MolTools |
| Implementation Status | Reference |
| Last Reviewed | 2026-12-23 |

Research-grade, alpha, not for clinical or diagnostic use.

## 1. Overview

A plasmid used as template for T7 in-vitro transcription must carry a T7 promoter, give a run-off transcript that ends exactly at the poly(A) tract, and contain no premature-termination signal. This unit finds the promoter, flags termination signals and 3'-end self-complementarity, and ranks the restriction enzymes that linearise the plasmid right after the poly(A) (unique site, no extra 3' bases). Site finding is delegated to `RestrictionAnalyzer` and stem energies to `RnaSecondaryStructure`.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

The T7 class III promoter spans -17..+6; +1 is the first RNA nucleotide, a G in 15 and an A in 2 (phiOL, phi2.5) of the 17 annotated promoters of phage T7 (RefSeq NC_001604.1) [1]; AG-initiated templates (TriLink CleanCap AG, BNT162b2) use promoter TAATACGACTCACTATA, then +1 = A, +2 = G. T7 RNA polymerase terminates at a stem-loop followed by a run of U (Tphi: stem plus six U and a terminal G) and at the interrupted run UUUUCUUG without a stem-loop; stem-loops lacking the U tract and A- or C-rich runs do not terminate [2][3]. A run-off RNA with 3'-end self-complementarity is extended by RNA-templated synthesis [4][5][6]. Linearisation should use an enzyme giving a blunt or 5' overhang end; Type IIS enzymes (BspQI, SapI) in reverse orientation after the poly(A) leave no extra 3' bases; the terminal site must be unique [8][9]; a 3' overhang increases dsRNA by-product most [7].

### 2.2 Core Model

Run-off geometry (hand derivation, confirmed by the Biopython oracle): with the top-strand cut after c bases and Biopython ovhg = forward offset - reverse offset (negative 5' overhang, positive 3' overhang), the template strand ends after c - ovhg bases; extra bases = c - ovhg - polyAEnd. EcoRI directly after the poly(A): 5; KpnI: 1; SmaI: 3; BspQI forward after the poly(A): 11; BspQI reverse one base after the poly(A): 0.

Circular plasmids (U8 F-IVT-1): when a promoter is found, positions are measured from +1 around the circle (poly(A) end and run-off end modulo the length), so a transcript that passes the origin is handled: a site between +1 and the poly(A) end is inside the transcript wherever the origin lies, and a site beyond the poly(A) end is reached after the origin when it lies upstream of +1 (extra bases = bases to the end of the numbering + the run-off position). Without a promoter, or for linear molecules, the supplied numbering is used. For a plasmid whose only promoter is on the reverse strand, `polyAEnd` is the first index of the poly(T) tract on the supplied strand (the boundary after the tract in the transcript direction).

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Minimum U run for a U-rich flag = 6 (both characterised terminators have six U); parameter. | U-rich advisory fires too early or late. |
| ASM-02 | Stem-loop threshold (default 6 bp, -10 kcal/mol) is below the Tphi anchor (15 bp, -22.8 kcal/mol ViennaRNA); parameter. | Marginal stems are called or missed. |
| ASM-03 | Maximum gap between the stem's 3' arm and the U tract = 10 nt; parameter. | Distant U tracts are called or missed. |
| ASM-04 | 3'-end stem of at least 2 bp with a loop of at least 3 nt is reported (advisory). | Measured length only; no hard error. |
| ASM-05 | Candidate order: extra = 0 first, blunt/5' before 3' overhang, then extra, then name. | Different ranking for equal-quality enzymes. |
| ASM-06 | Transcription direction = strand of the sole T7 promoter (forward when none or both). | Wrong poly(A) end orientation. |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | The core has 18 nt, equals the first 18 nt of the consensus and ends in the +1 G at offset 17. | RefSeq [1] |
| INV-02 | A forward hit has TranscriptionStart = Start + 17; matches differ from the core in at most maxMismatches positions. | Definition |
| INV-03 | Site counts equal Biopython `Enzyme.search` (linear and circular). | Delegation to RestrictionAnalyzer |
| INV-04 | Eligible iff exactly one site and run-off end at or after the poly(A) end. | [8][9] |
| INV-05 | Reverse-complementing the plasmid (with the poly(A) end mapped) leaves eligible enzymes and extra bases unchanged. | Strand symmetry |
| INV-06 | Poly(A) and C-runs never give a termination signal. | [2] |
| INV-07 | Output is deterministic and ordered. | Definition |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| template, plasmid, transcript | string | required | DNA, A/C/G/T, case-insensitive | not null or empty; U rejected |
| maxMismatches | int | 0 | Promoter mismatches | 0..18 |
| options | `IvtTerminationOptions?` | defaults | MinUracilRun 6, MinStemPairs 6, MaxStemEnergy -10, MaxGapToUTract 10 | |
| polyAEnd | int | required | Exclusive 0-based poly(A) end | 0..length |
| enzymeName / enzymeNames | string / list | required / all REBASE | Enzyme(s) | known REBASE name |
| circular | bool | true | Topology | |

### 3.2 Output / Return Value

`T7PromoterHit`, `IvtTerminationSignal` (kind, 0-based start, exclusive end, stem energy), `LinearizationAssessment` (status Eligible, NoSite, MultipleSites, SiteInsideTranscript, TruncatesPolyA; site count; run-off end; extra bases; overhang; Type IIS; dsRNA risk), `IvtTemplateReport` (promoters, termination signals, 3' stem, eligible enzymes, warnings).

### 3.3 Preconditions and Validation

Null: `ArgumentNullException`; empty, non-ACGT (including U) or unknown enzyme: `ArgumentException`; polyAEnd or maxMismatches or window out of range: `ArgumentOutOfRangeException`.

## 4. Algorithm

### 4.1 High-Level Steps

1. Promoters: slide the 18-nt core (+1 = G) over both strands, count mismatches (`FindT7Promoters`); or slide the conserved 17-nt upstream part `TAATACGACTCACTATA`, count mismatches in -17..-1 only and record the +1 base, G or A (`FindT7PromoterCores`; used by `AnalyzeTemplate` and the circular `AssessLinearization`, so AG-initiated templates are found with 0 mismatches).
2. Termination: PTH motif TTTTCTTG; for each U run of at least the minimum length fold the 60-nt window ending one base after it (`RnaSecondaryStructure.CalculateMfeStructure`), take the largest helix of at least MinStemPairs whose 3' arm lies within the gap limit, accept if the helix's minimum free energy is at most MaxStemEnergy; otherwise report a U-rich run.
3. Linearisation: orient the plasmid in transcript direction; for each enzyme find sites (one per window, forward record preferred as Biopython does), compute run-off end and extra bases, classify the status.
4. Rank eligible enzymes (ASM-05).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| FindT7Promoters | O(n) | O(hits) | 18 comparisons per position |
| FindT7PromoterCores | O(n) | O(hits) | 17 comparisons + the +1 base per position |
| FindTerminationSignals | O(n + r * 60^3) | O(60^2) | r = number of U runs |
| FindLinearizationSites | O(e * n) | O(n) | e = panel size |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MrnaIvtTemplate.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaIvtTemplate.cs)

- `FindT7Promoters`, `FindT7PromoterCores`, `FindTerminationSignals`, `ThreePrimeSelfComplementarityStem`, `AssessLinearization`, `FindLinearizationSites`, `AnalyzeTemplate`

MCP tools: `mrna_ivt_find_promoters`, `mrna_ivt_termination_signals`, `mrna_ivt_assess_linearization`, `mrna_ivt_linearization_sites`, `mrna_ivt_three_prime_stem`, `mrna_ivt_template_check`.

### 5.2 Current Behavior

Signals are ordered by start. A U run inside a Tphi-type or PTH-type signal is not reported twice. The report's warnings state a missing promoter or a missing eligible enzyme instead of throwing.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Promoter consensus and +1 convention [1]; Tphi, PTH and negative controls [2][3]; run-off geometry and unique-site rule [8][9][10]; 3' overhang risk [7]; site positions equal to Biopython 1.89 [11].

**Intentionally simplified:**

- Stem-loop call uses the minimum-free-energy fold of a 60-nt window; **consequence:** very long or alternative stems may be missed; thresholds are assumptions (ASM-02, ASM-03).
- Stem free energy is the Seqeron Turner 2004 energy of the helix span, which differs from ViennaRNA by under 3 kcal/mol on Tphi.

**Not implemented:**

- Run-off 3' heterogeneity of +-1 nt [Milligan 1987] and dA-tract slippage by sequence; **users should rely on:** experimental sizing.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Two BspQI sites | `MultipleSites` | [8][9] |
| EcoRI inside the insert | `SiteInsideTranscript`, negative extra | Run-off before the poly(A) |
| Site near the molecule end | Found circular, not linear | Biopython linear drop rule [11] |
| Transcript passes the origin of a circular plasmid | Extra bases counted from the poly(A) end across the origin; site after +1 inside the transcript | U8 F-IVT-1 |
| Promoter only on the reverse strand | Transcript runs to lower indices; plasmid is mirrored | ASM-06 |

### 6.2 Limitations

Thresholds of the stem-loop call are not published; the report labels them assumptions. No modified-base or Type IIB two-cut modelling beyond site counts.

## 7. Examples and Related Material

### 7.1 Worked Example

```csharp
var hits = MrnaIvtTemplate.FindT7Promoters(plasmid);                 // TranscriptionStart = Start + 17
var ag = MrnaIvtTemplate.FindT7PromoterCores(plasmid);               // also AG-initiated templates; ag[0].PlusOneBase is 'G' or 'A'
var cands = MrnaIvtTemplate.FindLinearizationSites(plasmid, polyAEnd); // BspQI/SapI reverse after the poly(A): ExtraBases = 0
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [MrnaIvtTemplate_FindT7Promoters_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaIvtTemplate_FindT7Promoters_Tests.cs), [MrnaIvtTemplate_FindTerminationSignals_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaIvtTemplate_FindTerminationSignals_Tests.cs), [MrnaIvtTemplate_FindLinearizationSites_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaIvtTemplate_FindLinearizationSites_Tests.cs) cover INV-01 to INV-07
- Evidence: [MRNA-IVT-001-Evidence.md](../../Evidence/MRNA-IVT-001-Evidence.md)
- Related: [Mrna_Cap_And_PolyA_Tail](Mrna_Cap_And_PolyA_Tail.md), [Restriction_Site_Detection](Restriction_Site_Detection.md)

## 8. References

1. NCBI RefSeq NC_001604.1, Enterobacteria phage T7 (Dunn and Studier 1983, J Mol Biol 166:477). https://www.ncbi.nlm.nih.gov/nuccore/NC_001604.1
2. Macdonald LE, Zhou Y, McAllister WT. 1993. J Mol Biol 232:1030. https://doi.org/10.1006/jmbi.1993.1458
3. Macdonald LE, Durbin RK, Dunn JJ, McAllister WT. 1994. J Mol Biol 238. https://doi.org/10.1006/jmbi.1994.1277
4. Cazenave C, Uhlenbeck OC. 1994. PNAS 91:6972. https://doi.org/10.1073/pnas.91.15.6972
5. Nacheva GA, Berzal-Herranz A. 2003. Eur J Biochem 270. https://doi.org/10.1046/j.1432-1033.2003.03510.x
6. Gholamalipour Y et al. 2018. NAR 46:9253. https://doi.org/10.1093/nar/gky896
7. Mu X, Greenwald E, Ahmad S, Hur S. 2018. NAR 46:5239. https://doi.org/10.1093/nar/gky177
8. NEB RNA Synthesis Brochure. https://www.neb.com/en/-/media/nebus/files/brochures/rna_synthesis_brochure.pdf
9. Grier AE et al. 2016. Mol Ther Nucleic Acids 5:e306. https://doi.org/10.1038/mtna.2016.21
10. Milligan JF et al. 1987. NAR 15:8783. https://doi.org/10.1093/nar/15.21.8783
11. Biopython 1.89 Bio.Restriction; REBASE table `Resources/rebase_enzymes.tsv`. https://biopython.org
