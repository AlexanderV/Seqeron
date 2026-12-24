# Telomere Analysis

| Field | Value |
|-------|-------|
| Algorithm Group | Chromosome Analysis |
| Test Unit ID | CHROM-TELO-001 |
| Related Projects | N/A |
| Implementation Status | Port of `seqtk telo`, with extensions (5.2) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Telomere analysis detects telomeric repeat tracts at chromosome ends and provides a separate helper for converting qPCR T/S ratios into approximate telomere length. In this repository, `AnalyzeTelomeres` is a port of Heng Li's `seqtk telo` maximal-scoring-segment scan:[6] it scans the 5' and 3' ends of a supplied sequence for motif-rotation hits, reports end-specific tract lengths and repeat purities, and flags critically short telomeres based on configurable thresholds, and can count variant units (`variantRepeats`); `FindInterstitialTelomericRepeats` finds arrays away from the ends. `EstimateTelomereLengthFromTSRatio` applies the proportional T/S-ratio relationship described in the cited qPCR literature.[3] The sequence-based detection is heuristic and end-focused, so it is appropriate for approximate repeat-end assessment rather than complete telomere biology inference.[1][2]

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A telomere is a repetitive DNA structure at a chromosome end that protects chromosome termini from degradation and fusion.[1] The existing repository documentation records the following background facts.[1][2]

| Feature | Value |
|---------|-------|
| Vertebrate canonical repeat | `TTAGGG` |
| Reverse complement at the 5' end | `CCCTAA` |
| Repeat unit length | 6 bp |
| Human telomere length at birth | 5,000–15,000 bp |

The documented chromosome-end orientation is:

| End | Repeat Sequence | Direction |
|-----|-----------------|-----------|
| 5' end | `CCCTAA` | Toward the chromosome interior |
| 3' end | `TTAGGG` | Toward the chromosome terminus |

The original document also records several organism-specific telomeric repeat patterns.[1][4]

| Organism | Repeat | Notes |
|----------|--------|-------|
| Vertebrates | `TTAGGG` | Conserved across vertebrates |
| Arabidopsis | `TTTAGGG` | 7-bp repeat |
| Tetrahymena | `TTGGGG` | Discovery organism for a canonical telomere repeat |
| S. cerevisiae | Variable | Irregular repeat pattern |

The existing repository documentation further states a normal human range of 5,000–15,000 bp, a critical threshold around 3,000 bp, and an association between short telomeres and aging or disease risk.[5]

### 2.2 Core Model

The sequence-based model is that telomeric repeats occur at chromosome ends. Following `seqtk telo`,[6] every k-mer (k = motif length) equal to any rotation of the expected end motif is a hit; scanning inward from each terminus, each scored position adds `+1` for a hit and `-penalty` otherwise, the tract ends at the position of maximal cumulative score, and the scan stops once the score falls more than `maxDrop` below the maximum (X-drop). Using rotations makes detection independent of the repeat phase at the terminus. For qPCR data, the repository uses the proportional T/S-ratio model described by Cawthon (2002):

```text
estimatedLength = referenceLength * (tsRatio / referenceRatio)
```

TRF lengths contain a subtelomeric part, so a calibration against TRF has an intercept: `estimatedLength = intercept + slope * tsRatio`. NHANES 1999-2002 publishes `3274 + 2413 * (T/S)`, measured on IMR90 fibroblast DNA at different population doublings, and warns that the coefficients hold only for the same reference DNA and protocol.[7]

Interstitial telomeric repeats are arrays of the unit away from the chromosome ends. `FindInterstitialTelomericRepeats` scores k-mers as above over the whole sequence, separately for each strand, and reports all maximal scoring segments[8] with at least `minRepeats` exact units (default 4, as teloscope[9]) that do not overlap a terminal tract.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Canonical telomeric repeats are concentrated within `searchLength` bases of the sequence ends. | End scanning can underestimate or miss telomeres that extend deeper into the sequence or are absent from the provided ends. |
| ASM-02 | The supplied repeat unit matches the organism being analyzed. | End-specific length and purity estimates become unreliable because the comparison uses the wrong motif. |
| ASM-03 | The measured T/S ratio is proportional to average telomere length for the assay context. | `EstimateTelomereLengthFromTSRatio` returns a scaled value that may not correspond to actual telomere length. |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `0 <= TelomereLength5Prime, TelomereLength3Prime <= min(searchLength, n)`. | Lengths are `maxPos + 1` (5') / `n - maxPos` (3') inside the scanned window, `0` when the maximal score is `<= 0`. |
| INV-02 | `0 <= RepeatPurity <= 1`; for a non-empty tract `RepeatPurity > 1/(1+penalty)`. | Purity = hits / scored positions in the tract; the tract's score `hits - penalty*misses` is `> 0`. |
| INV-03 | `Has5PrimeTelomere` and `Has3PrimeTelomere` are derived from the measured lengths and `minTelomereLength`. | The public method compares each measured length to the threshold after scanning. |
| INV-04 | The T/S helper returns a non-negative result and follows `referenceLength * tsRatio / referenceRatio`. | The implementation is a direct proportional calculation. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `[AnalyzeTelomeres] chromosomeName` | `string` | required | Chromosome identifier copied into the result. | Preserved verbatim in `TelomereResult.Chromosome`. |
| `[AnalyzeTelomeres] sequence` | `string` | required | DNA sequence whose ends are scanned for telomeric repeats. | Empty or `null` input returns no telomeres. |
| `[AnalyzeTelomeres] telomereRepeat` | `string` | `"TTAGGG"` | Repeat unit used for the 3' scan. | The 5' scan uses its reverse complement; must be non-empty A/C/G/T (case-insensitive), else `ArgumentException`. |
| `[AnalyzeTelomeres] searchLength` | `int` | `10000` | Maximum distance from each chromosome end to inspect. | Effective scan length is `min(searchLength, sequence.Length)` on each end. |
| `[AnalyzeTelomeres] minTelomereLength` | `int` | `300` | Minimum measured repeat length required for `Has*Telomere` to be true; default of teloscope `--min-block-length`.[9] | Applied independently to the 5' and 3' ends. |
| `[AnalyzeTelomeres] criticalLength` | `int` | `3000` | Threshold of the `IsCriticallyShort` flag: telomeres below 3 kb are the "short telomeres" of HT Q-FISH studies of human blood.[13] | Applied to every measured tract (length > 0), also below `minTelomereLength`. |
| `[AnalyzeTelomeres] penalty` | `int` | `1` | Score for a non-hit position is `-penalty` (seqtk `-p`). | Sign ignored, as in seqtk. |
| `[AnalyzeTelomeres] maxDrop` | `int` | `2000` | X-drop: stop scanning when the score falls more than this below the maximum (seqtk `-d`). | `>= 0` |
| `[AnalyzeTelomeres] variantRepeats` | `IReadOnlyCollection<string>?` | `null` | Variant units that count as hits, e.g. `HumanTelomereVariantRepeats` (TCAGGG, TGAGGG, TTGGGG).[10] | A/C/G/T, as long as `telomereRepeat`. |
| `[EstimateTelomereLengthFromTSRatio] tsRatio` | `double` | required | Observed T/S ratio. | Finite, `>= 0`. |
| `[EstimateTelomereLengthFromTSRatio] referenceRatio` | `double` | required | T/S ratio of the reference DNA (1 when the ratios are relative to it). | Finite, `> 0`. |
| `[EstimateTelomereLengthFromTSRatio] referenceLength` | `double` | required | Telomere length measured for the reference DNA, in bp. | Finite, `> 0`. |
| `[EstimateTelomereLengthFromCalibration] tsRatio, slope, intercept` | `double` | required | Linear calibration of the assay. | Finite; `tsRatio >= 0`, `slope > 0`. |
| `[FindInterstitialTelomericRepeats] minRepeats` | `int` | `4` | Minimum number of exact units. | `>= 1` |
| `[FindInterstitialTelomericRepeats] penalty` | `int` | `1` | As in `AnalyzeTelomeres`. | `>= 1` |
| `[EstimateCellDivisionsFromTelomereLength] currentLength, birthLength, lossPerDivision` | `int` | required, `15000`, `50` | Lengths in bp and mean loss in bp per division. | `>= 0`, `> 0`, `> 0` |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `TelomereResult.Chromosome` | `string` | Chromosome name passed to the method. |
| `TelomereResult.Has5PrimeTelomere` | `bool` | Whether the measured 5' repeat tract reaches `minTelomereLength`. |
| `TelomereResult.TelomereLength5Prime` | `int` | Measured 5' tract length in bases. |
| `TelomereResult.Has3PrimeTelomere` | `bool` | Whether the measured 3' repeat tract reaches `minTelomereLength`. |
| `TelomereResult.TelomereLength3Prime` | `int` | Measured 3' tract length in bases. |
| `TelomereResult.RepeatPurity5Prime` | `double` | Hits / scored positions of the 5' tract. |
| `TelomereResult.RepeatPurity3Prime` | `double` | Hits / scored positions of the 3' tract. |
| `TelomereResult.IsCriticallyShort` | `bool` | Whether a measured tract (length > 0) at either end is shorter than `criticalLength`. |
| `EstimatedLength` | `double` | Base-pair estimate returned by the two T/S methods. |
| `InterstitialTelomericRepeat` | record | `Start`, `End` (exclusive), `Strand` ('+' for the unit as given), `RepeatCount` (exact units), `Purity` (hits / k-mers). |

### 3.3 Preconditions and Validation

`AnalyzeTelomeres` uppercases the input sequence and repeat motif, computes the reverse complement of the repeat for the 5' end, and scans only the configured end windows. Any base other than A/C/G/T resets the rolling k-mer (no hit for the next k−1 positions) without stopping the scan. When the sequence is shorter than the repeat length, both end lengths remain zero. Out-of-range arguments of the length and division estimates throw `ArgumentOutOfRangeException`.

## 4. Algorithm

### 4.1 High-Level Steps

1. Return a no-telomere result for empty or `null` input.
2. Uppercase the sequence and repeat unit and compute the reverse complement of the repeat.
3. Build the hit sets: all rotations of the reverse-complement motif (5') and of the motif (3').
4. 5' end: for i = 0.. within the window, the k-mer ending at i is a hit if it is in the 5' set; from i ≥ k add `+1`/`-penalty`; track the maximum score and its position; stop when `max − score > maxDrop`. Length = `maxPos + 1` if the maximum is > 0.
5. 3' end: the same from i = n−1 downward (k-mer starting at i, scoring from n − i ≥ k), never entering an accepted 5' tract; length = `n − maxPos`.
6. Purity = hits / scored positions within each tract; `Has*Telomere` = length ≥ `minTelomereLength` (and > 0).
7. Mark the result as critically short when a measured tract is shorter than `criticalLength`.
8. For qPCR data, compute `referenceLength * tsRatio / referenceRatio`.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

The documented sequence-orientation rules are:

| End | Expected Repeat |
|-----|-----------------|
| 5' end | Reverse complement of `telomereRepeat` |
| 3' end | `telomereRepeat` |

The qPCR helper uses the proportional T/S-ratio formula from Section 2.2.[3]

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `AnalyzeTelomeres` | `O(n)` | `O(1)` | `n = min(searchLength, sequence.Length)` for the scanned end windows in the original documentation. |
| `EstimateTelomereLengthFromTSRatio` | `O(1)` | `O(1)` | Direct arithmetic. |
| `FindInterstitialTelomericRepeats` | `O(n)` | `O(hits)` | Ruzzo-Tompa; 100 Mb of random DNA in about 4 s. |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ChromosomeAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs)

- `ChromosomeAnalyzer.AnalyzeTelomeres(...)`: scans both ends for repeat tracts and returns `TelomereResult`.
- `ChromosomeAnalyzer.EstimateTelomereLengthFromTSRatio(...)`: converts a T/S ratio to a base-pair estimate.
- `ChromosomeAnalyzer.EstimateTelomereLengthFromCalibration(...)`: the same with a linear calibration.
- `ChromosomeAnalyzer.FindInterstitialTelomericRepeats(...)`: arrays away from the ends ([ChromosomeAnalyzer.InterstitialTelomeres.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.InterstitialTelomeres.cs)).
- `ChromosomeAnalyzer.EstimateCellDivisionsFromTelomereLength(...)`: `max(0, (birthLength - currentLength) / lossPerDivision)`. About 50 bp are lost per generation in cultured human fibroblasts;[11] 15 kb is the upper end of the 5-15 kb at birth.

### 5.2 Current Behavior

The implementation is a line-by-line port of `stk_telo` (seqtk 1.5-r133), including its scoring offsets (5' positions scored from i ≥ k, so a single 5' unit yields no tract, while one 3' unit yields 6). Lengths are base-resolution and may include a terminal partial unit. Seqeron extensions: the `searchLength` window, presence gated by tract length (`minTelomereLength`) instead of seqtk's min score (also 300 by default), and the purity statistic. `IsCriticallyShort` is true when a measured tract is below `criticalLength`, also when it is too short to count as a present telomere: the shortest telomere decides.[12] A sequence without any tract (also an empty one) gives false, because it may not reach the chromosome end; a unit that ends a sequence by chance counts as a tract. `criticalLength` is a convention of human studies, not a limit of function: half of the telomeres that had fused in human fibroblasts had no canonical repeat left at the fusion point, and the longest had 12.8.[14] Set it for other species and tissues.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Vertebrate-style `TTAGGG`/`CCCTAA` orientation at chromosome ends is modeled explicitly.[1][2]
- The T/S-ratio helper uses the proportional relationship `referenceLength * (tsRatio / referenceRatio)`.[3]

**Set by the caller (the defaults are those of seqtk telo, for human sequence):**

- Variant units count as misses unless `variantRepeats` is given; proximal tracts rich in them are then shorter or cut.
- A tract longer than `searchLength` is reported with that length; raise the value for long telomeres (mouse). Arrays away from the ends: `FindInterstitialTelomericRepeats`.
- `telomereRepeat`, `minTelomereLength` and `criticalLength` must suit the species. Tracts of irregular repeats, as in budding yeast (TG1-3), have no fixed unit and are not found.

**Not implemented:**

- Comparison of a T/S estimate with a reference population by age.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty sequence | Returns no telomeres, not critically short. | No tract is measured. |
| Tract below `minTelomereLength` | `Has*Telomere = false`, length reported, `IsCriticallyShort = true` if below `criticalLength`. | See 5.2. |
| Sequence shorter than the repeat unit | Returns zero-length telomeres. | The internal repeat matcher exits immediately when the region is shorter than the repeat. |
| No telomeric repeats | Returns zero lengths and `Has*Telomere = false`. | No position reaches a positive score. |
| Divergent repeats | Sporadic non-motif units lower purity (e.g. every 10th unit TTAGGA over 200 units: length 1194, purity 1075/1189); a tract made only of a non-motif hexamer (TTAGGA×200) is not detected. | Values from `seqtk telo`. |
| Terminal partial repeat | Detected with base-resolution length (A×1000+(TTAGGG)×200+`TTAG` → 1204). | Motif rotations are phase-independent. |
| Custom repeat motif | Uses the supplied motif and its reverse complement. | The repeat string is a public parameter. |

### 6.2 Limitations

The repository implementation is an end-focused repeat scanner. It does not model telomere-associated proteins or organism-specific defaults beyond the caller-supplied repeat motif. The T/S methods do not validate assay quality; their coefficients must come from the assay.

## 7. Examples and Related Material

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ChromosomeAnalyzer_Telomere_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_Telomere_Tests.cs) — covers `INV-01`, `INV-02`, `INV-03`, `INV-04`
- Test specification: [CHROM-TELO-001.md](../../../tests/TestSpecs/CHROM-TELO-001.md)
- Related algorithms: [Centromere_Analysis.md](Centromere_Analysis.md)

## 8. References

1. Wikipedia contributors. 2026. Telomere. Wikipedia. https://en.wikipedia.org/wiki/Telomere
2. Meyne J, Ratliff RL, Moyzis RK. 1989. Conservation of the human telomere sequence (TTAGGG)n among vertebrates. Proceedings of the National Academy of Sciences. N/A
3. Cawthon RM. 2002. Telomere measurement by quantitative PCR. Nucleic Acids Research. doi:10.1093/nar/30.10.e47
4. Blackburn EH, Gall JG. 1978. A tandemly repeated sequence at the termini of the extrachromosomal ribosomal RNA genes in Tetrahymena. Journal of Molecular Biology. N/A
5. Rossiello et al. 2022. N/A. Nature Cell Biology. N/A
6. Li H. seqtk 1.5-r133, `stk_telo` (seqtk.c). https://github.com/lh3/seqtk (source: https://raw.githubusercontent.com/lh3/seqtk/master/seqtk.c)
7. NHANES 1999-2000 data documentation, TELO_A, Analytic Notes. https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/1999/DataFiles/TELO_A.htm
8. Ruzzo WL, Tompa M. 1999. A linear time algorithm for finding all maximal scoring subsequences. ISMB 7:234-241.
9. teloscope (vgl-hub, MIT). https://github.com/vgl-hub/teloscope (docs/algorithm.md)
10. Baird DM, Jeffreys AJ, Royle NJ. 1995. Mechanisms underlying telomere repeat turnover, revealed by hypervariable variant repeat distribution patterns in the human Xp/Yp telomere. EMBO J 14:5433-5443.
11. Levy MZ, Allsopp RC, Futcher AB, Greider CW, Harley CB. 1992. Telomere end-replication problem and cell aging. J Mol Biol 225:951-960.
12. Hemann MT, Strong MA, Hao LY, Greider CW. 2001. The shortest telomere, not average telomere length, is critical for cell viability and chromosome stability. Cell 107:67-77.
13. Sanchez-Vazquez R, Guío-Carrión A, Zapatero-Gaviria A, Martínez P, Blasco MA. 2021. Shorter telomere lengths in patients with severe COVID-19 disease. Aging 13:1-15. doi:10.18632/aging.202463
14. Capper R, et al. 2007. The nature of telomere fusion and a definition of the critical telomere length in human cells. Genes Dev 21:2495-2508. doi:10.1101/gad.439107
