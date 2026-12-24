# TestSpec: CHROM-TELO-001

## Test Unit Information
- **ID:** CHROM-TELO-001
- **Title:** Telomere Analysis
- **Area:** Chromosome
- **Created:** 2026-02-01
- **Status:** Complete

---

## Methods Under Test

### Canonical Methods
| Method | Class | Type | Test Depth |
|--------|-------|------|------------|
| `AnalyzeTelomeres(chrName, seq, repeat, ...)` | ChromosomeAnalyzer | Canonical | Deep |
| `EstimateTelomereLengthFromTSRatio(tsRatio, ...)` | ChromosomeAnalyzer | Canonical | Deep |
| `EstimateTelomereLengthFromCalibration(tsRatio, slope, intercept)` | ChromosomeAnalyzer | Canonical | Deep |
| `FindInterstitialTelomericRepeats(seq, repeat, ...)` | ChromosomeAnalyzer | Canonical | Deep |
| `EstimateCellDivisionsFromTelomereLength(current, birth, loss)` | ChromosomeAnalyzer | Helper | Basic (ChromosomeAnalyzerTests) |

### Constants
| Constant | Value | Description |
|----------|-------|-------------|
| `HumanTelomereRepeat` | "TTAGGG" | Default vertebrate repeat |

---

## Test Categories

### MUST Tests (Required for DoD)

#### AnalyzeTelomeres

| ID | Test Name | Description | Source |
|----|-----------|-------------|--------|
| M1 | 3PrimeTelomere_Detected | TTAGGG repeats at 3' end detected | Wikipedia, Meyne (1989) |
| M2 | 5PrimeTelomere_Detected | CCCTAA repeats at 5' end detected | Wikipedia |
| M3 | BothEnds_BothDetected | Telomeres at both ends detected independently | Wikipedia |
| M4 | EmptySequence_NoTelomere | Empty string returns no telomere, not critically short | Edge case |
| M5 | NoRepeats_NoTelomere | Random sequence returns no telomere | Edge case |
| M6 | CriticallyShort_Flagged | Telomere below critical threshold flagged | Wikipedia |
| M7 | Length_MatchesRepeatCount | Measured length = repeats × 6 | Algorithm definition |
| M8 | Purity_HighForPerfectRepeats | Perfect repeats → purity > 0.95 | Algorithm definition |
| M9 | MinThreshold_Respected | Telomere below min threshold → HasTelomere = false, but critically short | API contract; Hemann (2001) |
| M9b | AnalyzeTelomeres_DefaultThreshold_Is300 | 300 bp present, 299 bp not | teloscope `--min-block-length` |

#### EstimateTelomereLengthFromTSRatio

| ID | Test Name | Description | Source |
|----|-----------|-------------|--------|
| M10 | Ratio1_ReturnsReference | T/S=1.0 → returns reference length | Cawthon (2002) |
| M13 | ZeroRatio_ReturnsZero | T/S = 0 → length = 0 | Edge case |
| M14 | LinearProportionality | length = refLen × (ratio / refRatio); covers higher ratio → longer, lower ratio → shorter | Cawthon (2002) |
| M15 | InvalidInput_Throws | Non-finite or negative ratio, non-positive reference | Domain of the formula |
| M16 | Calibration_NhanesFormula | T/S 0, 1, 1.5 → 3274, 5687, 6893.5 bp | NHANES TELO_A |

#### FindInterstitialTelomericRepeats

| ID | Test Name | Description | Source |
|----|-----------|-------------|--------|
| M17 | MatchesOracle | Three mixed sequences: both strands, variants, N, wrong orientation at an end | telo_interstitial_oracle.py |
| M18 | ReverseComplement_MirrorsArrays | Same arrays with swapped strands | Symmetry |
| M19 | ThresholdsAndArguments | minRepeats, all-telomere sequence, self-complementary unit, invalid arguments | API contract |

---

### SHOULD Tests (High Value)

| ID | Test Name | Description | Source |
|----|-----------|-------------|--------|
| S1 | CustomRepeat_Detected | Non-default repeat (e.g., TTTAGGG) works | Species variation |
| S2 | CaseInsensitive_Works | Lowercase sequence handled correctly | Robustness |
| S3 | DivergentRepeats_LowerPurity | Every-10th-unit TTAGGA over 200 units → length 1194, purity 1075/1189 | seqtk telo |
| S6 | NonMotifHexamerTract_NotDetected | TTAGGA×200 → no tract | seqtk telo |
| S7 | TerminalPartialRepeat_MatchesSeqtkTelo | Tract ending in partial unit: 3' 1204, 5' 1202 (F1 regression) | seqtk telo |
| S8 | AmbiguousBaseInsideTract_MatchesSeqtkTelo | N inside tract → 1201, purity 1190/1196 | seqtk telo |
| S9 | SingleUnit_SeqtkScoringOffsets | 1 unit: 3' → 6, 5' → 0; 2 units 5' → 12 | seqtk telo |
| S10 | InvalidMotif_Throws | Empty / non-ACGT motif → ArgumentException | seqtk asserts ACGT motif |
| S11 | ProximalVariantRepeats_CountOnlyWhenRequested | 3' 123 → 240 bp with TCAGGG, TGAGGG, TTGGGG | telo_interstitial_oracle.py |
| S4 | LongTelomere_FullyMeasured | Very long telomere (>10kb) measured correctly | Boundary |
| S5 | SearchLength_Limits | Only searches within searchLength from ends | API contract |

---

### COULD Tests (Nice to Have)

| ID | Test Name | Description | Source |
|----|-----------|-------------|--------|
| C1 | ChromosomeName_PreservedInResult | Name passed through to result | API contract |
| C2 | VertebrateRepeats_AllSupported | TTAGGG works for mouse, Xenopus, etc. | Wikipedia table |
| C3 | VeryShortSequence_HandledGracefully | Sequence < repeat length → no crash | Edge case |

---

## Test Invariants

### AnalyzeTelomeres Invariants
1. `TelomereLength5Prime >= 0`
2. `TelomereLength3Prime >= 0`
3. `0 <= RepeatPurity5Prime <= 1`
4. `0 <= RepeatPurity3Prime <= 1`
5. `Has5PrimeTelomere == (TelomereLength5Prime >= minTelomereLength)`
6. `Has3PrimeTelomere == (TelomereLength3Prime >= minTelomereLength)`
7. `IsCriticallyShort == (0 < length < criticalLength)` at either end

### EstimateTelomereLengthFromTSRatio Invariants
1. `result >= 0` when `tsRatio >= 0`
2. `result = referenceLength * tsRatio / referenceRatio`

---

## Test Data

### Standard Test Sequences
```
3' Telomere: new string('A', 1000) + string.Concat(Enumerable.Repeat("TTAGGG", 200))
5' Telomere: string.Concat(Enumerable.Repeat("CCCTAA", 200)) + new string('A', 1000)
Both ends: [CCCTAA×200] + [A×1000] + [TTAGGG×200]
No telomere: new string('A', 1000)
Empty: ""
```

### T/S Ratio Test Cases
| tsRatio | refRatio | refLength | Expected |
|---------|----------|-----------|----------|
| 1.5 | 1.0 | 7000 | 10500 |
| 0.5 | 1.0 | 7000 | 3500 |
| 2.0 | 1.0 | 7000 | 14000 |
| 1.0 | 1.0 | 7000 | 7000 |
| 0.0 | 1.0 | 7000 | 0 |

---

## Audit Results

### Canonical Test File
- **File:** ChromosomeAnalyzer_Telomere_Tests.cs
- **Coverage:** All MUST, SHOULD, and COULD tests implemented
- **Duplicates:** M11 and M12 removed (exact duplicates of M14 test cases)
- **Strengthened:** S2 (Lowercase/MixedCase now assert exact length + purity), S1 (CustomRepeat now asserts exact length + purity), M5 (NoRepeats now asserts lengths = 0), Invariants (now check both 5' and 3' consistency)
- **Added:** S3 (DivergentRepeats_LowerPurity), S4 (LongTelomere_FullyMeasured), S5 (SearchLength_Limits)

---

## Deviations and Assumptions

- **2026-09 review:** `AnalyzeTelomeres` now ports `seqtk telo` (H. Li, seqtk.c `stk_telo`); lengths are base-resolution (not multiples of the unit) and verified against the compiled seqtk on 66 sequences.

Otherwise none — implementation and tests verified against external sources:
- **Telomere repeat (TTAGGG):** Wikipedia telomere sequences table; Meyne et al. (1989)
- **5'/3' orientation:** Wikipedia chromosome structure; CCCTAA at 5' end confirmed via `GetReverseComplementString`
- **T/S ratio formula:** Cawthon (2002) — proportionality relationship `length = refLen × (tsRatio / refRatio)`
- **Species repeats:** Wikipedia (Arabidopsis TTTAGGG, Tetrahymena TTGGGG, Bombyx mori TTAGG)
- **Defaults:** `minTelomereLength` 300 (teloscope), `criticalLength` 3000 (short telomeres in HT Q-FISH studies of human blood); sources in the [evidence file](../../docs/Evidence/CHROM-TELO-001-Evidence.md). The reference ratio and length of the T/S estimate have no default; the MCP tool rejects a call with neither `referenceLength` nor a calibration.
