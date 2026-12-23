# Transmembrane Helix Prediction (Kyte-Doolittle Hydropathy, TopPred)

| Field | Value |
|-------|-------|
| Algorithm Group | ProteinMotif |
| Test Unit ID | PROTMOTIF-TM-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Predicts transmembrane α-helices in a protein sequence using the Kyte-Doolittle hydropathy method [1]. The mean hydropathy is computed over a sliding window of residues; contiguous windows whose mean exceeds a threshold are reported as candidate membrane-spanning segments. A second method, TopPred [5], separates neighbouring helices and predicts which loops are cytoplasmic (§4.4). The Kyte-Doolittle method is a deterministic heuristic (a hydropathy filter), not a probabilistic model; it is the classical, fully-specified alternative to hidden-Markov membrane predictors and is appropriate for fast, transparent screening of single-pass and multi-pass membrane proteins.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Membrane-spanning α-helices are built from stretches of hydrophobic residues that integrate into the hydrophobic interior of the lipid bilayer. A single α-helix needs ≈18–21 residues to cross the ≈30 Å bilayer (each residue rises ≈1.5 Å along the helix axis) [4]. Kyte and Doolittle assigned each amino acid a hydropathy value and showed that averaging these values over a sliding window reveals such hydrophobic stretches as peaks [1].

### 2.2 Core Model

Each residue *r* has a hydropathy value *h(r)* on the Kyte-Doolittle scale [1][3]:

```
I 4.5  V 4.2  L 3.8  F 2.8  C 2.5  M 1.9  A 1.8  G -0.4  T -0.7  S -0.8
W -0.9 Y -1.3 P -1.6 H -3.2 E -3.5 Q -3.5 D -3.5 N -3.5  K -3.9  R -4.5
```

For a window of width *w* starting at position *i*, the profile value is the **arithmetic mean** of the per-residue values in the window [2][4]:

```
P(i) = (1/w) · Σ_{j=i}^{i+w-1} h(s[j])
```

Kyte and Doolittle found a span of 19 residues to separate membrane-spanning from soluble segments best, and conclude: "when the hydropathy of a given 19-residue segment averages greater than +1.6 there is a high probability that it will be one of the sequences in a membrane-bound protein that spans the membrane" ([1], p. 119). A maximal run of consecutive windows with *P(i) > T* is reported as one segment.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Every reported segment's peak score > *T*. | A segment is, by construction, a run of windows each with `P(i) > T`; the peak is the max of those. |
| INV-02 | `0 ≤ Start ≤ End ≤ length−1`. | `Start` is the first above-threshold window's first residue; `End` is the last covered residue (`lastProfileIndex + windowSize − 1`), clamped to `length−1`. |
| INV-03 | A uniform run of one residue (length ≥ *w*) gives `P(i) = h(r)` everywhere. | The mean of *w* identical values is that value [1]. |
| INV-04 | Null / empty / shorter-than-window input yields no segments. | No window can be formed below *w* residues. |

### 2.5 Comparison with Related Methods (Optional)

| Aspect | Kyte-Doolittle hydropathy | TopPred | TMHMM (HMM) |
|--------|---------------------------|---------|-------------|
| Model type | Sliding-window filter | Trapezoid window, positive-inside rule | Probabilistic hidden-Markov model |
| Parameters | Fully published [1] | Fully published [5] | Trained; under a restricted licence, not included here |
| Topology (in/out) | Not predicted | Predicted | Predicted |

Measured with the oracle script on UniProtKB (2026-12-23; a helix counts as found when a predicted segment shares at least 9 residues with it; TopPred defaults, best topology):

| Data set | Measure | Kyte-Doolittle | TopPred |
|---|---|---|---|
| 500 *E. coli* membrane proteins, 3377 helices | helices found | 78 % | 86 % |
| | proteins with every helix found one to one | 15 % | 44 % |
| | N-terminus on the annotated side (477 known) | – | 72 % |
| 331 human proteins with experimental helices, 2222 helices | helices found | 72 % | 84 % |
| | proteins with every helix found one to one | 10 % | 30 % |
| | N-terminus on the annotated side (312 known) | – | 53 % |
| 488 human cytosolic proteins without helices | proteins with a predicted segment | 18 % | 43 % certain, 68 % certain or putative |

TopPred is therefore a method for proteins already known to lie in the membrane; its orientation is close to chance on the human set. UniProt helix positions are partly predictions themselves.

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `proteinSequence` | `string` | required | Amino-acid sequence, one-letter codes | case-insensitive; non-standard residues (X/B/Z/*) score 0 |
| `windowSize` | `int` | 19 | Sliding-window width [2] | must be > 0 and ≤ sequence length to yield output |
| `threshold` | `double` | 1.6 | Mean-hydropathy cutoff [2] | any real value |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Start` | `int` | 0-based inclusive index of the first residue of the segment |
| `End` | `int` | 0-based inclusive index of the last residue covered by an above-threshold window (`lastProfileIndex + windowSize − 1`, clamped to `length−1`) |
| `Score` | `double` | Peak (maximum) window mean within the segment |

### 3.3 Preconditions and Validation

Input is uppercased internally (case-insensitive). 0-based, inclusive coordinates. Null, empty, non-positive `windowSize`, or sequences shorter than `windowSize` yield an empty sequence (no exception). Non-standard residues add 0 to the sum and stay in the divisor, which is always the window size.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate input; uppercase the sequence.
2. Compute the sliding-window hydropathy profile `P(i)` (arithmetic mean over each window).
3. Scan the profile; open a region at the first `P(i) > T`, track the peak, close it when `P(i) ≤ T`. Scale values have one decimal, so a mean can equal *T* exactly; a tolerance of 1e-9 keeps rounding error from deciding such windows.
4. Report a closed region as a segment if its residue span ≥ the minimum helix length; map the closing window index to a residue `End`.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures (Optional)

- Kyte-Doolittle scale (20 values) — §2.2, from [1][3].
- Default window = 19, threshold = 1.6 [2].
- Minimum reported helix span = the window width (19), reflecting the ≈18–21 residues needed to span the bilayer [4]. For a window of 19 or more any region passes; for a narrower window the run of windows must cover 19 residues.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Profile + scan | O(n·w) | O(n) | n = sequence length, w = window; scan is O(n) over the profile |

### 4.4 TopPred (`PredictMembraneTopology`)

von Heijne (1992) [5], as implemented by TopPred 1.10 [6]:

1. Score every full window (default 21 residues): weights rise 1…5, stay 6 over the 11-residue core, fall 5…1, divided by their sum 96; GES scale [7].
2. Take local maxima above 0.6, highest first; drop a peak whose segment lies fewer than 2 residues from a kept one. A score of at least 1.0 is certain, a lower one putative.
3. Build every topology with all certain and any subset of the putative segments (up to 10 putative ones).
4. Count Lys + Arg in each loop, including the 5-residue window flanks of its neighbouring segments. Loops longer than 60 residues do not count. Add 1 to the first loop for the N-terminal amino group: always for eukaryotes, otherwise only when residue 2 is not K, R, L, F or I (initiator Met cleaved).
5. The bias is the sum over loops 1, 3, 5, … minus the sum over loops 2, 4, …. The topology with the largest absolute bias ranks first; ties go to the more probable set of segments. The more positive side is cytoplasmic.

Two further indicators are reported but do not affect the ranking: the composition difference of long loops [8] and the charge difference across the first segment [9].

Deliberate differences from the TopPred 1.10 program:

| Item | TopPred 1.10 | Here |
|---|---|---|
| Number of topologies | Keeps 16; a later one replaces the weakest kept one even when it is weaker (wrong set for 17 of the 38 test proteins with more than 16) | All, ranked |
| Orientation label | Adds the N-terminal charge a second time, so it can contradict its own loop labels (19 of 1893 test proteins) | Sign of the bias |
| Skipped putative segment at a chain end | Leaves out the K/R of its outer 5 residues | Counted |
| Charge difference across the first segment | Window after the segment shifted by one residue | Symmetric |
| Letters outside the 20 residues | Deleted before scoring, coordinates shift | Score 0, coordinates kept |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ProteinMotifFinder.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs), [ProteinMotifFinder.MembraneTopology.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.MembraneTopology.cs)

- `ProteinMotifFinder.PredictTransmembraneHelices(string, int, double)`: returns `(int Start, int End, double Score)` tuples for predicted segments.
- `ProteinMotifFinder.PredictMembraneTopology(string, MembraneTopologyOptions?)`: TopPred segments and ranked topologies.
- `SequenceStatistics.CalculateHydrophobicityProfile(string, int, double)`: the sliding-window arithmetic mean.

### 5.2 Current Behavior

The method computes the full profile then performs a single linear scan to delimit threshold-crossing runs. No search/matching over a text is involved (it is a numeric window scan, not occurrence enumeration), so the repository suffix tree is not applicable. The divisor is always the window size, as in Biopython `protein_scale`, so a window with non-standard residues scores lower instead of being averaged over fewer residues.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Kyte-Doolittle hydropathy scale values (all 20 residues) [1][3].
- Sliding-window arithmetic-mean profile [2][4].
- Default window 19 and threshold "greater than 1.6" [1].
- TopPred, except for the differences listed in §4.4 [5][6].

**Intentionally simplified:**

- Segment-to-residue boundary mapping: the source defines the window run, not exact residue boundaries; **consequence:** the reported `End` is the last residue actually covered by an above-threshold window, `lastProfileIndex + windowSize − 1` (clamped) — i.e. the union of all passing windows' residue spans (§5.4). It does not change which windows pass detection.

**Not implemented:**

- Trained predictors (TMHMM, Phobius, DeepTMHMM): their models are distributed under restricted licences.

### 5.4 Deviations and Assumptions (Optional)

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | `End = lastProfileIndex + windowSize − 1` (clamped) | Assumption | Affects reported segment end coordinate only | accepted | Last residue covered by an above-threshold window (union of passing windows' spans); detection (which windows pass) is unchanged |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| null / empty | empty result | no window possible |
| length < window | empty result | no window possible |
| `windowSize ≤ 0` | empty result | guarded invalid input |
| all-hydrophilic | no segments | every window mean < threshold |
| window mean exactly equal to the threshold | not detected | "greater than +1.6" [1] |
| non-standard residue in window | scores 0, divisor unchanged | Biopython `protein_scale` at the window centre [4] |

### 6.2 Limitations

A hydropathy filter detects hydrophobic stretches; it does not distinguish true membrane helices from signal peptides or hydrophobic cores of soluble proteins, and may merge or split closely-spaced helices depending on window/threshold. Results are sensitive to the chosen window and threshold; defaults follow Kyte & Doolittle [2].

## 7. Examples and Related Material (Optional)

### 7.1 Worked Example

**API usage example:**

```csharp
var segments = ProteinMotifFinder.PredictTransmembraneHelices(
    new string('D', 10) + new string('L', 20) + new string('D', 10));
// → one segment: (Start: 5, End: 34, Score: 3.8)
```

**Numerical walk-through:** For `D×10 L×20 D×10` (window 19, threshold 1.6): the profile has 22 points; window means rise above 1.6 first at profile index 5 and last at index 16; any all-Leu window has mean 3.8 (peak). The last passing window (start 16) covers residues 16..34, so the single run maps to residues (5, 34).

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ProteinMotifFinder_PredictTransmembraneHelices_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ProteinMotifFinder_PredictTransmembraneHelices_Tests.cs) — covers `INV-01`–`INV-04`
- Tests: [ProteinMotifFinder_PredictMembraneTopology_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ProteinMotifFinder_PredictMembraneTopology_Tests.cs) — TopPred values
- Evidence: [PROTMOTIF-TM-001-Evidence.md](../../../docs/Evidence/PROTMOTIF-TM-001-Evidence.md)

## 8. References

1. Kyte J, Doolittle RF. 1982. A simple method for displaying the hydropathic character of a protein. *Journal of Molecular Biology* 157(1):105-132. https://doi.org/10.1016/0022-2836(82)90515-0
2. Davidson College, Department of Biology — Genomics Project. Kyte-Doolittle background. https://gcat.davidson.edu/DGPB/kd/kyte-doolittle-background.htm
3. QIAGEN CLC Genomics Workbench manual — Hydrophobicity scales. https://resources.qiagenbioinformatics.com/manuals/clcgenomicsworkbench/650/Hydrophobicity_scales.html
4. Biopython — Bio.SeqUtils.ProtParam (`protein_scale`, `gravy`). https://github.com/biopython/biopython/blob/master/Bio/SeqUtils/ProtParam.py
5. von Heijne G. 1992. Membrane protein structure prediction. Hydrophobicity analysis and the positive-inside rule. *Journal of Molecular Biology* 225(2):487-494. https://doi.org/10.1016/0022-2836(92)90934-C
6. TopPred 1.10 (Deveaud E, Schuerer K, Institut Pasteur; Ubuntu package `toppred` 1.10-10); Claros MG, von Heijne G. 1994. TopPred II. *CABIOS* 10:685-686.
7. Engelman DM, Steitz TA, Goldman A. 1986. *Annual Review of Biophysics and Biophysical Chemistry* 15:321-353 (GES scale).
8. Nakashima H, Nishikawa K. 1992. *FEBS Letters* 303:141-146.
9. Hartmann E, Rapoport TA, Lodish HF. 1989. *PNAS* 86:5786-5790.
