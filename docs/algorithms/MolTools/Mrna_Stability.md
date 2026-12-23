# mRNA Stability and Translation-Efficiency Descriptors (DegScore, SUP / AUP)

| Field | Value |
|-------|-------|
| Algorithm Group | MolTools / mRNA construct design |
| Test Unit ID | MRNA-STABILITY-001 |
| Related Projects | Seqeron.Genomics.MolTools, Seqeron.Mcp.MolTools |
| Implementation Status | Simplified (structures from the repository Turner 2004 engine, not EternaFold; no 5'UTR ribosome-load model) |
| Last Reviewed | 2026-12-23 |

Research-grade, alpha, not for clinical or diagnostic use.

## 1. Overview

A structure-based, research-grade estimate of how fast an in-vitro-transcribed mRNA degrades by hydrolysis, and of descriptors that bear on its translation. It reproduces three published models: the DegScore 2.1 per-nucleotide ridge-regression score and its calibrated in-solution half-life (Leppek 2022 [1]; code of [3]), the sum / average of unpaired probabilities SUP / AUP of the McCaskill ensemble with the first-order cleavage-rate model (Wayment-Steele 2021 [2]), and the translation descriptors AUP_init,14 and CAI [2]. The numbers are in-solution values for unmodified RNA; they are descriptors for ranking designs, not predictors of in-cell half-life or protein yield for a single construct.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Hydrolysis of the RNA backbone is a first-order, in-line process that needs a flexible, unpaired nucleotide, so structured regions protect and the overall rate scales with the number of unpaired nucleotides [2]. Leppek et al. measured in-line hydrolysis of thousands of RNAs (In-line-seq) and fitted DegScore, then validated it on the in-solution half-lives of 24 Nluc coding-sequence designs (Spearman R = -0.66, not significantly different from SUP, R = -0.62, or dG(MFE), R = -0.50) [1].

### 2.2 Core Model

**DegScore 2.1 [1][3].** For nucleotide i, with window offsets o = -12..+12 (zero rows beyond either end, no wrap-around): `s(i) = 1.122 + sum_o ( c[o, nt(i+o)] + c[o, loop(i+o)] )`, where nt in (A, U, G, C), loop in (H, E, I, M, B, S) and `c` is the table of 250 ridge coefficients (index (o+12)*10 + feature). `DegScore = sum_{i=start}^{end-1} s(i)`; `k_deg = 0.002170959651184987 * DegScore + 0.05220886935630193` (hours^-1); `half-life = ln 2 / k_deg` (hours). `mask_U` sets s(i) = 0 at every U (pseudouridine mimic; the intercept at that position is removed as well).

**Loop types [3].** bpRNA-style assignment from the dot-bracket: paired = S; unpaired runs decided left to right: outside every pair = E; closed by its own pair = H; the two partners differ by one (`partner(i-1) - 1 == partner(j+1)`) = B; `)` followed by `(` = M; otherwise I (both strands) if the span between the partners is unpaired, else M.

**SUP / AUP [2].** `p_unpaired(i) = 1 - sum_j p(i:j)` from the base-pair probabilities of the McCaskill partition function; `SUP = sum_i p_unpaired(i)`; `AUP = SUP / N` (eq. 4-6). `AUP_init,14` is the mean `p_unpaired` over the first 14 CDS nucleotides evaluated in the ensemble of the whole construct (UTR context).

**Cleavage rate [2].** `k = k_unpaired * N * AUP` (eq. 7), `half-life = ln 2 / k`. Table 1 of [2] prints six conditions (5 and 37 C, pH 7.4-9.4, 0-14 mM Mg2+); `k_unpaired = k_deg / (N * AUP)` is derived from each printed row (3.1875e-10 min^-1 nt^-1 for the cold chain; the 12 000-nt SAM row gives the same constant).

**CAI [2].** Geometric mean of the relative codon usage (Sharp and Li 1987 [5]); computed by `CodonOptimizer.CalculateCAI`.

### 2.3 Modeling Assumptions (Optional)

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | The half-life is that of accelerated hydrolysis in solution of unmodified RNA (DegScore training data, [1]) | Not an in-cell half-life: nucleases, deadenylation, translation-coupled decay are absent; higher ribosome load correlates with shorter in-cell half-life [1] |
| ASM-02 | Uridine modification is represented only by the published all-U zero mask [1] | Other modifications (m1Psi, m5C, 5moU) are not modelled |
| ASM-03 | Equilibrium base-pair probabilities of the Turner 2004 model describe the unpaired state | Co-transcriptional folding, proteins and kinetic traps are ignored |
| ASM-04 | Translation efficiency is reported as separate descriptors (CAI, AUP_init,14, GC); no weighting exists in the sources | No composite score or low/medium/high class is offered |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `AssignLoopTypes(s)` has the length of `s`; position i is `S` iff `s[i] != '.'` | [3] |
| INV-02 | `PerPosition[i] = 1.122 + sum over the window of the nucleotide and loop coefficients` | [3], hand rows D1/D2 of the Evidence |
| INV-03 | `Score = sum PerPosition[start..end)`; the range never changes `PerPosition` | `start_ind/end_ind` of [3] |
| INV-04 | `maskUridines`: `PerPosition[i] = 0` iff the nucleotide is U | [1] Methods |
| INV-05 | `k_deg = m*Score + b`, `half-life = ln 2 / k_deg` (+infinity if k_deg is not positive) | [3] |
| INV-06 | Case and T/U do not change any result | repository convention |
| INV-07 | `0 <= p_unpaired <= 1`, `SUP = sum p_unpaired`, `AUP = SUP / N`; open chain: AUP = 1 | [2] eq. 4-6 |
| INV-08 | `SUP = N - 2 * sum_{i<j} P(i,j)` | each pair removes two unpaired probabilities |
| INV-09 | `k = k_unpaired * N * AUP` is linear in N and AUP; `HalfLifeFromRate` strictly decreasing | [2] eq. 7 |
| INV-10 | `AUP_init,14` equals the mean of the profile over the window | definition [2] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `sequence` / `construct` / `cds` | string | required | RNA or DNA coding strand | A, C, G, U, T, any case; other symbols throw |
| `structure` | string | MFE of the engine | dot-bracket | only `( ) .`, balanced, same length as the sequence |
| `maskUridines` | bool | false | zero the score at every U | |
| `startIndex`, `endIndex` | int, int? | 0, N | summed range, 0-based, end exclusive | 0 <= start <= end <= N |
| `cdsStart`, `window` | int | -, 14 | AUP_init window | window inside the construct (no clipping) |
| `length`, `aup`, `kUnpairedPerNtPerMin` | int, double, double | - | cleavage-rate arguments | length >= 0, 0 <= aup <= 1, k >= 0 |
| `utr5`, `utr3` | string? | none | UTRs of `AssessStability` | as `sequence` |
| `table` | CodonUsageTable | required | host codon usage for CAI | |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `DegScoreResult.PerPosition` | IReadOnlyList<double> | one score per nucleotide |
| `DegScoreResult.Score`, `EstimatedKDegPerHour`, `EstimatedHalfLifeHours` | double | range sum; in-solution rate and half-life |
| `DegScoreResult.LoopTypes`, `Structure`, `UridinesMasked` | string, string, bool | inputs of the arithmetic |
| `UnpairedProfile.PUnpaired`, `Sup`, `Aup` | list, double, double | equilibrium unpaired probabilities, sum and mean |
| `UnpairedProfile.EnsembleFreeEnergy`, `MfeFreeEnergy`, `MfeStructure` | double, double, string | kcal/mol and structure of the engine |
| `TranslationDescriptors.Cai`, `AupInit14`, `GcFraction`, `CodonCount` | double, double, double, int | descriptors, no composite |
| `CleavageCondition` | record | Table 1 row: T, pH, Mg2+, derived `KUnpairedPerNtPerMin` |
| `StabilityReport.Limitations` | IReadOnlyList<string> | what the numbers are not |

### 3.3 Preconditions and Validation

`null` throws `ArgumentNullException` (the MCP wrappers report `ArgumentException`). A symbol outside A, C, G, U, T (the reference silently scores it zero), a structure character other than `( ) .`, an unbalanced structure and a length mismatch throw `ArgumentException`. A range outside `0 <= start <= end <= N`, an AUP window outside the construct, `length < 0`, `aup` outside [0, 1] or `k < 0` throw `ArgumentOutOfRangeException`. An empty sequence is valid (empty result, AUP 0). Sequences above 46 340 nt are rejected by the folding engine.

## 4. Algorithm

### 4.1 High-Level Steps

1. Normalise the sequence (upper case, T to U), validate the alphabet.
2. DegScore: take the structure (given, or the engine MFE), assign loop types, evaluate the 25-offset window per nucleotide, apply the U mask if requested, sum over the range, map to k_deg and half-life.
3. SUP / AUP: run the McCaskill partition function of `RnaSecondaryStructure`, read `UnpairedProbabilities`, sum and average.
4. AUP_init,14: fold the whole construct and average the profile over the CDS window.
5. Cleavage rate: `k_unpaired * N * AUP`; half-life `ln 2 / k`.
6. `AssessStability`: fold 5'UTR + CDS + 3'UTR once for the profile and the structure, sum DegScore over the CDS range, read AUP_init,14 as the mean of the first 14 CDS values of that same construct profile (no second fold), add CAI, GC and the limitation notes. `EstimateTranslationDescriptors` folds 5'UTR + CDS + 3'UTR (the authors evaluate AUP_init,14 in the presence of the UTRs); a CDS shorter than 14 nt is rejected.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures (Optional)

The coefficient table, intercept 1.122, m and b are transcribed from `DegScore.py` of [3] and verified bitwise against the committed oracle row. The Table 1 conditions are in `MrnaStability.PublishedConditions`.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `AssignLoopTypes`, `CalculateDegScore` (given structure) | O(25 N) | O(N) | |
| `CalculateUnpairedProfile`, `CalculateAupInit`, `AssessStability` | O(N^3) | O(N^2) | McCaskill engine: 1000 nt about 9 s, 2000 nt about 85 s, 5000 nt about 20 min on the reference machine |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MrnaStability.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaStability.cs)

- `MrnaStability.AssignLoopTypes`, `CalculateDegScore` (two overloads): DegScore with a given or an MFE structure.
- `MrnaStability.CalculateUnpairedProfile`, `CalculateAupInit`: SUP, AUP, AUP_init,14.
- `MrnaStability.EstimateCleavageRatePerMinute`, `HalfLifeFromRate`, `PublishedConditions`: eq. 7 and Table 1.
- `MrnaStability.EstimateTranslationDescriptors`, `AssessStability`: descriptors and the composite report.

### 5.2 Current Behavior

Folding is delegated to `RnaSecondaryStructure.CalculateMfeStructure` and `CalculatePartitionFunction`; CAI to `CodonOptimizer.CalculateCAI` (no re-implementation). `AssessStability` reuses the MFE structure of the construct fold for DegScore.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- DegScore 2.1 arithmetic, loop assignment, `mask_U`, `start_ind/end_ind`, k_deg and half-life mapping: identical to the original code on 20 shipped unit tests (plain and masked), the README example and 24 construct structures (tolerance 1e-9).
- SUP, AUP, AUP_init,14, eq. 7 and Table 1 half-lives (within the rounding of the printed rates).

**Intentionally simplified:**

- Structure engine: the repository Turner 2004 (NNDB) engine instead of EternaFold (the tool default) or ViennaRNA's default parameter file; **consequence:** ensemble values differ from ViennaRNA 2.8.0 (see 5.4); the DegScore arithmetic is exact for any given structure.
- Non-ACGUT symbols and non-nested structures throw instead of being scored zero.

**Not implemented:**

- 5'UTR ribosome-load / translation-efficiency models (Cao 2021 random forest, Optimus 5-Prime CNN); **users should rely on:** the descriptors only; no open parameter set exists.
- Condition-specific k_unpaired beyond the six printed rows; low/medium/high risk classes (no published cut-offs); in-cell half-life.

### 5.4 Deviations and Assumptions (Optional)

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | NNDB model vs ViennaRNA default parameter file | Deviation | AUP differs from ViennaRNA 2.8.0 by up to 0.022 (100-mers) and 0.0104 (621-nt CDS), AUP_init,14 by up to 0.109 (14-nt window, 883-nt construct, Spearman 0.967), ensemble dG by up to 2.0 (100-mers) and 3.7 kcal/mol (883 nt) | accepted; request to the RNA engine batch for a ViennaRNA-default parameter mode | the documented residual of the engine (RNA-PARTITION-001 Evidence section 9): 0.1-rounded stacks, 26 interior mismatches, TerminalAU 0.50 vs 0.45, NNDB-only terms (1-nt bulge degeneracy, special-C bulge, special GU closure, all-C loops, GGUC/CUGG) |
| 2 | Alphabet and structure strictness | Assumption | Reference zero-scores unknown symbols | accepted | ASM of the Evidence |
| 3 | Non-positive rate | Assumption | half-life +infinity | accepted | no source behaviour |
| 4 | AUP window not clipped | Assumption | `ArgumentOutOfRangeException` | accepted | no source |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Positions within 12 nt of an end | missing neighbours contribute zero | [3] |
| All-U sequence, all unpaired, masked | Score 0, k = b, half-life ln 2 / b = 13.28 h | [3] mask_U |
| Open chain (no pair possible) | p_unpaired = 1, AUP = 1 | eq. 4-6 |
| Empty sequence | empty result, AUP 0 | convention |

### 6.2 Limitations

In-solution half-life of unmodified RNA only; not an in-cell or in-vivo half-life. DegScore, SUP and dG(MFE) are descriptors; their published correlations with half-life are not significantly different [1]. The engine is O(N^3): multi-kilobase constructs take minutes. A 5'UTR ribosome-load model is not available. Proposed `LIMITATIONS.md` entry: "MRNA-STABILITY-001: in-solution half-life of unmodified RNA (DegScore 2.1) with Turner-2004/NNDB structures; EternaFold not reproduced; 5'UTR ribosome-load models blocked (no open parameter set). Ensemble values (AUP, SUP, dG) come from the NNDB Turner-2004 engine, not from ViennaRNA's default parameter file that the source authors used, and agree with it only within the documented engine residual: |dAUP| <= 0.022 (100-mers) and 0.0104 (621-nt CDS, Spearman 0.998), |dAUP_init,14| <= 0.109 (883-nt construct, Spearman 0.967), |dG| <= 2.04 (100-mers; up to 3.15 for 621 nt and 3.7 for 883 nt), DegScore of the sequence-only path within 4.13 % (21 of 24 constructs within 1 %). The tests therefore use the B12 residual bounds (0.05, 0.15, 3.04 kcal/mol, 5 %), not the pre-registered 2e-3 / 0.05 kcal/mol / 3 %; DegScore arithmetic is exact (1e-9) for any given structure."

## 7. Examples and Related Material (Optional)

### 7.1 Worked Example

```csharp
var r = MrnaStability.CalculateDegScore("GGGUUUCCC", "(((...)))");
// r.LoopTypes == "SSSHHHSSS"; r.PerPosition[0] == 0.17, r.Score == 3.883, r.EstimatedHalfLifeHours == 11.4308
var masked = MrnaStability.CalculateDegScore("GGGUUUCCC", "(((...)))", maskUridines: true); // Score 2.038
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [MrnaStability_DegScore_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaStability_DegScore_Tests.cs), [MrnaStability_Unpaired_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaStability_Unpaired_Tests.cs), [MrnaStability_Translation_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaStability_Translation_Tests.cs)
- Evidence: [MRNA-STABILITY-001-Evidence.md](../../Evidence/MRNA-STABILITY-001-Evidence.md); TestSpec [MRNA-STABILITY-001.md](../../../tests/TestSpecs/MRNA-STABILITY-001.md)
- Related algorithms: [RNA_Partition_Function](../RnaStructure/RNA_Partition_Function.md), [Mrna_Modified_Nucleosides](Mrna_Modified_Nucleosides.md)

## 8. References

1. Leppek K, Byeon GW, Kladwang W, et al. 2022. Combinatorial optimization of mRNA structure, stability, and translation for RNA-based therapeutics. Nat Commun 13:1536. https://doi.org/10.1038/s41467-022-28776-w
2. Wayment-Steele HK, Kim DS, Choe CA, et al. 2021. Theoretical basis for stabilizing messenger RNA through secondary structure design. Nucleic Acids Res 49:10604. https://doi.org/10.1093/nar/gkab764
3. Wayment-Steele H, Kim DS. 2022. DegScore (eternagame/DegScore, MIT). https://doi.org/10.5281/zenodo.7130659
4. Lorenz R, Bernhart SH, et al. 2011. ViennaRNA Package 2.0. Algorithms Mol Biol 6:26. https://doi.org/10.1186/1748-7188-6-26
5. Sharp PM, Li WH. 1987. The codon adaptation index. Nucleic Acids Res 15:1281. https://doi.org/10.1093/nar/15.3.1281
