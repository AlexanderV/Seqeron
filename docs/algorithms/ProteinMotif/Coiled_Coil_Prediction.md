# Coiled-Coil Prediction (COILS)

| Field | Value |
|-------|-------|
| Algorithm Group | ProteinMotif |
| Test Unit ID | PROTMOTIF-CC-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Coiled coils are bundles of α-helices wound around one another. Their sequence shows a repeat of seven residues, `abcdefg`, with mostly hydrophobic residues at **a** and **d** and hydrophilic residues elsewhere. COILS [1][2] slides a window over the protein, scores how well its residues fit the residue frequencies of known coiled coils at the seven positions, and converts the score to the probability that a residue is in a coiled coil. The implementation gives the same numbers as `ncoils` [3], the C program by Russell and Lupas.

Until 2026-12 this method was a heuristic (the fraction of a/d positions holding I, L or V). It was replaced because the COILS matrices and score distributions are available.

## 2. Scientific / Formal Basis

### 2.1 Core Model

- `f(x, p)`: frequency of residue `x` at heptad position `p` of coiled coils, relative to its frequency in GenBank (20 × 7 matrix, MTIDK or MTK).
- `w(p)`: 1 for every position; with core weighting 2.5 for a and d, so that a + d weigh as much as b + c + e + f + g.
- **Window score** (window of `W` residues in a register that gives residue `j` position `p(j)`): the weighted geometric mean `exp( Σ w(p(j)) · ln f(x_j, p(j)) / Σ w(p(j)) )`.
- **Residue score** `S`: the highest score of the windows containing the residue; its heptad position is the one in that window.
- **Probability**: `P(S) = G_cc(S) / (r · G_g(S) + G_cc(S))`. `G_cc` and `G_g` are normal densities fitted to the residue scores of coiled-coil and globular proteins; `r` is the assumed ratio of globular to coiled-coil residues.

### 2.2 Score distributions

Mean / standard deviation, from the ncoils data files [3]:

| Matrix | W | Weighted a/d | Coiled coil | Globular | r |
|---|---|---|---|---|---|
| MTIDK | 14 | no | 1.82 / 0.28 | 0.95 / 0.26 | 20 |
| MTIDK | 21 | no | 1.74 / 0.23 | 0.86 / 0.21 | 25 |
| MTIDK | 28 | no | 1.69 / 0.18 | 0.80 / 0.18 | 30 |
| MTIDK | 14 | yes | 1.89 / 0.30 | 1.04 / 0.27 | 20 |
| MTIDK | 21 | yes | 1.79 / 0.24 | 0.92 / 0.22 | 25 |
| MTIDK | 28 | yes | 1.74 / 0.20 | 0.86 / 0.18 | 30 |
| MTK | 14 | no | 1.79 / 0.30 | 0.94 / 0.29 | 20 |
| MTK | 21 | no | 1.70 / 0.25 | 0.83 / 0.24 | 25 |
| MTK | 28 | no | 1.63 / 0.22 | 0.77 / 0.20 | 30 |
| MTK | 14 | yes | 1.88 / 0.34 | 1.00 / 0.33 | 20 |
| MTK | 21 | yes | 1.76 / 0.28 | 0.86 / 0.26 | 25 |
| MTK | 28 | yes | 1.70 / 0.24 | 0.79 / 0.23 | 30 |

There is no published distribution for other window lengths, so they are rejected.

### 2.3 Which registers are scored

The 1991 paper describes seven registers per window (196 scores per residue with a 28-residue window), and EMBOSS `pepcoil` [4] does that. `ncoils` scores each window only in the register that starts at position a. The published distributions fit the second rule: over 60 E. coli proteins of known structure the mean residue score (MTIDK, W 21) is 0.856 with the ncoils rule and 0.935 with all registers; the published globular mean is 0.86. The same holds for all 12 settings. The ncoils rule is therefore the default, and `ScoreAllRegisters` selects the other one.

Consequence of the default rule: up to six residues at the C-terminal end of a coil that reaches the end of the protein (and at the N-terminal end of one that starts it) can be missed. For GCN4 it reports residues 236-277, with all registers 231-281.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Probabilities are in [0, 1]. | Ratio of non-negative densities. |
| INV-02 | Regions are the maximal runs of scored residues with `P ≥ threshold`; they are disjoint, non-adjacent and in sequence order. | Definition. |
| INV-03 | In a sequence of the 20 standard residues every region is at least one window long. | All residues of a window score at least the window's score, and P increases with S. |
| INV-04 | Sequences shorter than the window have no regions. | No window exists. |
| INV-05 | Adding residues to either end, or scoring all registers, never lowers a residue's score. | The maximum is taken over a superset of windows. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description |
|------|------|---------|-------------|
| `proteinSequence` | `string` | required | Case-insensitive; null or empty gives no result |
| `windowSize` / `WindowSize` | `int` | 28 | 14, 21 or 28; other values throw `ArgumentOutOfRangeException` |
| `threshold` / `Threshold` | `double` | 0.5 | Lowest probability of a coiled-coil residue (inclusive); NaN throws |
| `Matrix` | `CoiledCoilMatrix` | `Mtidk` | `Mtidk` (ncoils `new.mat`) or `Mtk` (the 1991 matrix, `old.mat`) |
| `WeightCorePositions` | `bool` | false | Weight 2.5 for a and d (ncoils `-w`) |
| `ScoreAllRegisters` | `bool` | false | Score every window in all seven registers (§2.3) |

### 3.2 Output / Return Value

- `PredictCoiledCoils`: `(Start, End, Score)`, 0-based inclusive; `Score` is the highest **probability** in the region.
- `PredictCoiledCoilProfile`: for every residue `Position`, `HeptadPosition` (`a`-`g`, or `x` when unscored), `Score` and `Probability`.

## 4. Algorithm

1. Look up the log-frequency row of every residue; other letters have none.
2. For every window (and register), compute the weighted geometric mean over the residues that have a row, and raise the score of each of these residues if it is higher. The first window wins a tie.
3. Convert each residue score to a probability.
4. Report the maximal runs with `P ≥ threshold`.

| Operation | Time | Space |
|-----------|------|-------|
| Default | O(n · W) | O(n) |
| All registers | O(7 · n · W) | O(n) |

## 5. Implementation Notes

**Implementation location:** [ProteinMotifFinder.CoiledCoils.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.CoiledCoils.cs)

- `PredictCoiledCoils(sequence, windowSize, threshold)`, `PredictCoiledCoils(sequence, options)`, `PredictCoiledCoilProfile(sequence, options)`.
- The normal density is `StatisticsHelper.NormalPDF`.
- MCP tools: `predict_coiled_coils`, `coiled_coil_profile`.

### 5.1 Differences from the reference programs

| Program | Difference | Effect |
|---|---|---|
| `ncoils` | Uses `float`; a window product can underflow to 0. Seen only for windows made of Trp and Pro. | None on probabilities (they are 0 either way) |
| `ncoils` | Default window 21; here 28, as in the paper and `pepcoil`. | Set `windowSize` to 21 to match a plain `ncoils` run |
| `pepcoil` | MTK distributions 1.63 / 0.24 and 0.77 / 0.20; here 1.63 / 0.22 and 0.77 / 0.20 (`old.mat`). | Slightly different probabilities for equal scores |
| `pepcoil` | A zero frequency makes the window score 0; here, as in ncoils, it counts as the smallest non-zero entry. | Low scores of windows with Trp or Pro |
| `pepcoil` | Also scores a window that runs one residue past the end of the sequence. | Not reproduced |
| `pepcoil` | Accepts windows of 7-28 residues but always uses the 28-residue distributions. | Other lengths are rejected here |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Behaviour |
|------|-----------|
| null / empty | Empty result |
| Shorter than the window | No regions; profile scores 0, position `x` |
| Letter outside the 20 amino acids (X, B, Z, U, `*`) | Left out of the window mean, unscored, splits a region (as ncoils) |
| Zero frequency (MTK: Trp, Pro) | Counts as 0.008, the smallest non-zero entry |

### 6.2 Limitations

- **Hydrophilic low-complexity sequence.** Five of the seven positions are hydrophilic, so poly-Glu, poly-Lys and poly-Gln get P = 1.00, 0.99 and 0.99 without weighting and 0.03, 0.05 and 0.0004 with it. Run both; a region that needs the unweighted scan is suspect.
- **False positives.** Share of 300 E. coli proteins of known structure without a UniProt coiled-coil annotation that get at least one region (MTIDK, unweighted): W 28 5 %, W 21 9 %, W 14 17 %; with all registers 10 %, 16 % and 29 %. Some of them may contain real short coiled coils.
- Tuned on parallel two-stranded coils. Oligomeric state, orientation and partner are not predicted.

## 7. Example

```csharp
var zipper = "RMKQLEDKVEELLSKNYHLENEVARLKKLVGER"; // GCN4 residues 249-281
var regions = ProteinMotifFinder.PredictCoiledCoils(zipper);        // (1, 28, 0.99998)
var profile = ProteinMotifFinder.PredictCoiledCoilProfile(zipper);  // profile[1]: 'a', S = 1.758, P = 1.000
```

- Tests: [ProteinMotifFinder_PredictCoiledCoils_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ProteinMotifFinder_PredictCoiledCoils_Tests.cs)
- Evidence: [PROTMOTIF-CC-001-Evidence.md](../../../docs/Evidence/PROTMOTIF-CC-001-Evidence.md)
- Oracle: [coiled_coil_ncoils_oracle.py](../../../tools/review/oracles/B14/coiled_coil_ncoils_oracle.py)
- Related: [Transmembrane Helix Prediction](../ProteinMotif/Transmembrane_Helix_Prediction.md)

## 8. References

1. Lupas A, Van Dyke M, Stock J. 1991. Predicting coiled coils from protein sequences. Science 252(5009):1162–1164. https://doi.org/10.1126/science.252.5009.1162
2. Lupas A. 1996. Prediction and analysis of coiled-coil structures. Methods Enzymol 266:513–525.
3. Russell RB, Lupas AN. ncoils (2002 release). http://deb.debian.org/debian/pool/main/c/coils/coils_2002.orig.tar.gz
4. EMBOSS 6.6.0 pepcoil. https://emboss.sourceforge.net/emboss/apps/pepcoil.html
