# MoRF (Molecular Recognition Feature) Prediction

| Field | Value |
|-------|-------|
| Algorithm Group | ProteinPred |
| Test Unit ID | DISORDER-MORF-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Dip heuristic (declared substitute) + ANCHOR2 (published method, licensed tables) |
| Last Reviewed | 2026-12-22 |

## 1. Overview

A Molecular Recognition Feature (MoRF) is a short protein segment, located **within** a longer
intrinsically disordered region, that undergoes a disorder-to-order transition upon binding a partner
protein [1][2]. In a per-residue disorder prediction profile a MoRF appears as a downward "dip" — a short
stretch of relative **order** flanked by disorder [3]. `PredictMoRFs` detects these dips: maximal runs of
residues whose disorder score falls below the 0.5 order/disorder threshold [3], whose length lies in the
10–70 residue band [1], and which are flanked by predicted disorder on both sides [1][3]. It is an
evidence-driven heuristic annotator over amino-acid composition, not a trained machine-learning predictor.

`PredictAnchor2` / `PredictMoRFsAnchor2` implement the published ANCHOR2 method (IUPred2A, Mészáros,
Erdős & Dosztányi 2018 [6]): a per-residue probability of belonging to a disordered binding region,
regions = maximal runs with probability > 0.5 [6]. Its parameter tables are ELTE property under the
IUPred2A academic licence (no redistribution), so callers load them from their own IUPred2A
installation (`DisorderPredictor.Iupred2aParameters.LoadFromDirectory`). See §2.6.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Intrinsically disordered regions (IDRs) lack stable tertiary structure in isolation. A subset of IDRs
contains short interaction-prone elements that fold upon binding. Mohan et al. (2006) named these
Molecular Recognition Features (MoRFs) and classified them by bound-state secondary structure into
α-MoRFs (α-helix), β-MoRFs (β-strand), and ι-MoRFs (irregular) [1]. They are "relatively short
(10-70 residues), loosely structured protein regions" within "longer, largely disordered sequences" [1].

### 2.2 Core Model

Let `d(i) ∈ [0,1]` be the per-residue disorder score (higher = more disordered), computed by
`PredictDisorder` from the normalized TOP-IDP scale [4]. A residue is predicted **ordered** when
`d(i) < 0.5` and **disordered** when `d(i) ≥ 0.5` [3]. A MoRF (dip) is a maximal interval `[s, e]` with:

1. `d(i) < 0.5` for all `i ∈ [s, e]` (the ordered dip) [3];
2. `10 ≤ (e − s + 1) ≤ 70` (Mohan length band) [1];
3. `d(s−1) ≥ 0.5` and `d(e+1) ≥ 0.5` (embedded within disorder; flanked on both sides) [1][3].

The reported score is the dip depth below the threshold, normalized to `[0,1]`:

`score = (0.5 − mean_{i∈[s,e]} d(i)) / 0.5`, clamped to `[0,1]`.

Because every `d(i) < 0.5` inside the dip, `mean d(i) ∈ [0, 0.5)` and `score ∈ (0, 1]` — a deeper dip
(more ordered) scores higher. The 0.5 divisor is the maximum possible depth, so the normalization is a
direct derivation from the 0.5 threshold [3], not a tuned constant.

### 2.3 Why the dip heuristic is a declared substitute

The dip definition of Cheng/Oldfield [3] and Oldfield et al. [5] is applied to **PONDR® VL-XT**
profiles. Mohan et al. 2006 (Methods, "Disorder prediction", full text opened at
ccs.neu.edu/home/radivojac/papers/mohan_jmolbiol_2006.pdf) states VL-XT "integrates three feed forward
neural networks" (VL1 + XT) smoothed with a 9-residue window; MoRFs "are often predicted to occur in
ordered regions flanked by long predictions of disorder", and this "forms the basis for the α-MoRF
predictor". The VL-XT network weights and the α-MoRF-Pred discriminant are proprietary (PONDR,
Molecular Kinetics) and not obtainable, so the dip is evaluated on the in-library TOP-IDP profile
(Campen 2008 [4]) instead. Mohan 2006 also notes that this heuristic "is clearly not generally
applicable" (many MoRFs are predicted disordered); ANCHOR2 (§2.6) covers that case.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `0 ≤ Start ≤ End < len(sequence)` | Coordinates taken from valid residue indices |
| INV-02 | `minLength ≤ (End − Start + 1) ≤ maxLength` | Length filter on each dip [1] |
| INV-03 | Each MoRF is flanked by `d ≥ 0.5` on both immediate sides (within disorder) | Flank check [1][3] |
| INV-04 | Reported MoRFs are non-overlapping and ordered by `Start` | Maximal disjoint runs scanned left→right |
| INV-05 | `0 ≤ Score ≤ 1`, monotone in dip depth | Clamped normalization by the 0.5 threshold [3] |

### 2.6 ANCHOR2 (IUPred2A) — `PredictAnchor2`, `PredictMoRFsAnchor2`

IUPred2 long [7]: for residue k, E_k = Σ_aa P[s_k, aa]·f_aa over the composition of residues 2–100
positions away on each side; averaged over ±10 (truncated); mapped to a disorder probability with the
IUPred2A histogram (E ≤ min+2·step → 1, ≥ max−2·step → 0, else bin ⌊(E−min)/step⌋).

ANCHOR2 [6]: `S_k = (E_gain,k(w1) − E_gain,0) × (I_k(w2) − I_0)` where E_gain = (ANCHOR2-matrix energy
with the local composition, residues 2–41 away) − (energy with the globular interface composition),
smoothed twice over ±5, and I_k = IUPred2 long averaged over ±30. Reference-code details (IUPred2A
`iupred2a_lib.anchor2`, identical in IUPred3): sign −1 when E_gain < E_gain,0 and I < I_0; correction
`a/(I − I_0) + E_gain,0` when I > I_0 − a/E_gain,0 and E_gain < 0; calibration
`1/(1 + e^(−22.97968·(S − 0.0116)))`; w1 = 41, w2 = 30, a = 0.0013, E_gain,0 = 0.26, I_0 = 0.43.
Binding residues: probability > 0.5 ("0.5 cutoff", [6] Table 2). No region-length filter is published
(`minLength` default 1); region `Score` = mean probability.

Cross-check: on TP53 (P04637, 393 aa) with the real tables, C# = `iupred2a_lib.py` (max |Δ| < 1e-12) and
= live iupred2a.elte.hu server output to its 4-decimal rounding (max |Δ| 5.0e-5 for both IUPred2 and
ANCHOR2); regions (1-based) 1–94, 295–315, 318–392. The older stand-alone `iupred2a.py` parameter set
(w1 = 25, a = 0.18, E_gain,0 = −0.19, I_0 = 0.26) differs from the server by up to 0.279 and is not used.
Unit tests use synthetic tables (exact-arithmetic formulas) with oracle values from the unmodified
reference `iupred2a_lib.py`.

### 2.5 Comparison with Related Methods (Optional)

| Aspect | This dip heuristic | ANCHOR2 (`PredictAnchor2`) / MoRFchibi |
|--------|--------------------|------------------------------------------|
| Input features | Single composition scale (TOP-IDP) | Pairwise-energy model (ANCHOR2) / CNN ensemble (MoRFchibi 2.0, `PredictMoRFchibi`, caller-supplied MC2 weights) |
| Output | Dip coordinates + depth score | Per-residue MoRF propensity |
| Accuracy | Coarse first-pass | Substantially higher [1] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| sequence | string | required | Protein sequence | Case-insensitive; non-standard chars contribute 0 propensity |
| minLength | int | 10 | Minimum MoRF length | Residues; Mohan band lower bound [1] |
| maxLength | int | 70 | Maximum MoRF length | Residues; Mohan band upper bound [1] |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| Start | int | 0-based inclusive start of the dip |
| End | int | 0-based inclusive end of the dip |
| Score | double | Dip depth normalized to [0,1] (deeper order = higher) |

### 3.3 Preconditions and Validation

`null` or empty input returns an empty sequence. Input is upper-cased internally. Indexing is 0-based,
inclusive on both ends. Residues outside the 20 standard amino acids contribute 0 disorder propensity via
`PredictDisorder`. No exceptions are thrown for valid string input.

## 4. Algorithm

### 4.1 High-Level Steps

1. Compute per-residue disorder scores via `PredictDisorder` (normalized TOP-IDP) [4].
2. Scan left→right for maximal runs where `d(i) < 0.5` (ordered dips) [3].
3. Discard runs whose length is outside `[minLength, maxLength]` [1].
4. Discard runs not flanked by `d ≥ 0.5` on both immediate sides (not embedded in disorder) [1][3].
5. Emit each surviving dip with score `(0.5 − mean d) / 0.5`, ordered by start.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures (Optional)

| Constant | Value | Source |
|----------|-------|--------|
| Order/disorder threshold | 0.5 | Cheng/Oldfield PMC2570644 [3] |
| MoRF length band | 10–70 residues | Mohan et al. 2006 [1] |
| Per-residue scores | normalized TOP-IDP scale | Campen et al. 2008 [4] |

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `PredictMoRFs` | O(n·w) | O(n) | `n` = length, `w` = disorder window (21); the dip scan itself is O(n) |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)

- `DisorderPredictor.PredictMoRFs(string, int, int)`: detects dip-in-disorder MoRFs.
- `DisorderPredictor.PredictDisorder(...)`: supplies the per-residue disorder profile consumed above.
- `DisorderPredictor.PredictIupred2Long(string, Iupred2aParameters)`: IUPred2 long disorder probability.
- `DisorderPredictor.PredictAnchor2(string, Iupred2aParameters)`: ANCHOR2 per-residue probability.
- `DisorderPredictor.PredictMoRFsAnchor2(string, Iupred2aParameters, int minLength = 1)`: ANCHOR2 regions (> 0.5).
- `DisorderPredictor.Iupred2aParameters.Load(...)` / `.LoadFromDirectory(dir)`: user-supplied licensed tables.

### 5.2 Current Behavior

The dip scan operates on the per-residue scores already produced by `PredictDisorder`; it does not
re-window. The MoRF dip is defined against the **0.5** order/disorder threshold from the MoRF literature
[3], which is independent of the TOP-IDP decision cutoff (0.542) `PredictDisorder` uses for general IDR
calling — the two thresholds serve different purposes. No substring/pattern search is involved, so the
repository suffix tree is **not applicable** to this unit.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- MoRF = short region of order ("dip", `d < 0.5`) within a longer region of disorder [3].
- Length band 10–70 residues [1].
- Embedding requirement: flanked by predicted disorder on both sides [1][3].

**Declared substitutes (dip heuristic only; published alternative = ANCHOR2):**

- Disorder profile: TOP-IDP instead of the proprietary PONDR VL-XT networks the dip definition was
  developed on (§2.3). Exact α-MoRF-Pred flank/run parameters and discriminant are likewise unavailable;
  **consequence:** the flank rule uses "≥1 disordered residue on each immediate side".
- Score model: dip depth below the 0.5 threshold rather than a trained propensity; **consequence:** scores
  rank dips by relative order, not calibrated binding probability.

**Not implemented:**

- MoRF subtype classification (α/β/ι); **users should rely on:** structural data.
- Bundled trained weights: MoRFchibi 2.0 is implemented (`PredictMoRFchibi`, equal to the MC2 PyTorch reference to
  4.8e-7) but reads the four `MM*.cnn` files and the `Stuff/*.tsv` tables of the caller's clone of NawarMalhis/MC2
  (the repository has no licence); ANCHOR2 is implemented (`PredictAnchor2`) given the user's licensed IUPred2A tables.

### 5.4 Deviations and Assumptions (Optional)

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Flank length detail | Assumption | Boundary residue inclusion at dip edges | accepted | Oldfield 2005 Methods paywalled; threshold 0.5 and 10–70 band are source-traceable |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Fully ordered sequence | No MoRFs | No surrounding disorder to embed a dip [3] |
| Fully disordered sequence | No MoRFs | No ordered dip exists [3] |
| Dip < 10 or > 70 residues | Not reported | Outside Mohan length band [1] |
| Dip at sequence terminus | Not reported | Not flanked by disorder on both sides [1][3] |
| null / empty / very short | Empty result | Cannot contain a 10-residue embedded dip |

### 6.2 Limitations

Single-scale composition heuristic: it cannot match trained predictors, does not assign MoRF subtype, and
its boundaries depend on the disorder-window smoothing in `PredictDisorder`. Suitable for coarse first-pass
annotation and education, not clinical or publication-grade MoRF calling.

## 7. Examples and Related Material (Optional)

### 7.1 Worked Example

**API usage example:**

```csharp
// 25 disordered P + 30 ordered L + 25 disordered P → one MoRF (dip) inside the IDR.
string seq = new string('P', 25) + new string('L', 30) + new string('P', 25);
var morfs = DisorderPredictor.PredictMoRFs(seq).ToList();
// morfs[0] == (Start: 29, End: 50, Score: ~0.2759)
```

**Numerical / biological walk-through:**

For the sequence above, the smoothed disorder profile dips below 0.5 over residues 29–50 (length 22, within
10–70). Mean disorder over the dip ≈ 0.362033, so the score = (0.5 − 0.362033) / 0.5 ≈ 0.275934. Replacing
the L core with the more order-promoting I (TOP-IDP −0.486) deepens the dip (mean ≈ 0.300196,
score ≈ 0.399608), confirming score monotonicity in dip depth (INV-05).

### 7.3 Related Tests, Evidence, or Documents

- Tests: [DisorderPredictor_MoRF_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_MoRF_Tests.cs) — covers `INV-01`–`INV-05`
- Tests: [DisorderPredictor_Anchor2_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_Anchor2_Tests.cs) — IUPred2 long / ANCHOR2 vs reference `iupred2a_lib.py`
- Evidence: [DISORDER-MORF-001-Evidence.md](../../../docs/Evidence/DISORDER-MORF-001-Evidence.md)
- Related algorithms: [Disorder_Prediction](./Disorder_Prediction.md)

## 8. References

1. Mohan A, Oldfield CJ, Radivojac P, Vacic V, Cortese MS, Dunker AK, Uversky VN. 2006. Analysis of molecular recognition features (MoRFs). J Mol Biol 362(5):1043–1059. https://doi.org/10.1016/j.jmb.2006.07.087 (PMID 16935303)
2. Wikipedia contributors. Molecular recognition feature. https://en.wikipedia.org/wiki/Molecular_recognition_feature (accessed 2026-06-14)
3. Cheng Y, Oldfield CJ, Meng J, Romero P, Uversky VN, Dunker AK. Mining α-helix-forming molecular recognition features with cross species sequence alignments. Biochemistry. https://pmc.ncbi.nlm.nih.gov/articles/PMC2570644/
4. Campen A, Williams RM, Brown CJ, Meng J, Uversky VN, Dunker AK. 2008. TOP-IDP-Scale: A New Amino Acid Scale Measuring Propensity for Intrinsic Disorder. Protein Pept Lett 15(9):956–963. https://pmc.ncbi.nlm.nih.gov/articles/PMC2676888/
5. Oldfield CJ, Cheng Y, Cortese MS, Romero P, Uversky VN, Dunker AK. 2005. Coupled folding and binding with α-helix-forming molecular recognition elements. Biochemistry 44(37):12454–12470. https://pubmed.ncbi.nlm.nih.gov/16156658/
6. Mészáros B, Erdős G, Dosztányi Z. 2018. IUPred2A: context-dependent prediction of protein disorder as a function of redox state and protein binding. Nucleic Acids Res 46(W1):W329–W337. https://doi.org/10.1093/nar/gky384 ; reference code github.com/doszilab/iupred2a (`iupred2a/iupred2a_lib.py`, academic licence).
7. Dosztányi Z, Csizmók V, Tompa P, Simon I. 2005. The pairwise energy content estimated from amino acid composition discriminates between folded and intrinsically unstructured proteins. J Mol Biol 347:827–839.

## MCP exposure

`PredictAnchor2` / `PredictMoRFsAnchor2` are the MCP tools `predict_anchor2` / `predict_morfs_anchor2` (caller-supplied IUPred2A tables).
