# Low-Complexity Region Detection (SEG)

| Field | Value |
|-------|-------|
| Algorithm Group | ProteinPred |
| Test Unit ID | DISORDER-LC-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Complete |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Low-complexity regions (LCRs) in proteins are segments of strongly biased residue composition — homopolymers, short-period repeats, and compositionally skewed mosaics — that are frequent in intrinsically disordered proteins and break the statistical assumptions of sequence-comparison tools [1]. This unit detects LCRs with the SEG algorithm of Wootton & Federhen (1993): a window slides over the sequence, its compositional complexity (Shannon entropy, bits per residue) triggers (K1) and extends (K2) a raw segment, and the raw segment is trimmed to the sub-segment of minimal compositional probability P0 [1][3][4]. The result is segment-identical to the original `seg` program [5].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

SEG measures local complexity from "an information measure of the complexity state vector, which reflects residue composition appearing on a sliding window, with no regard of the patterns or periodicity of sequence repetitiveness" [3][4]. The detector ignores the physicochemical identity of the residues; only their counts within the window matter.

### 2.2 Core Model

For a window of length `L`, let `nᵢ` be the count of residue type `i` and `pᵢ = nᵢ / L`. The window complexity is the Shannon entropy of the composition, in bits per residue [1][3]:

> H = − Σᵢ pᵢ · log₂(pᵢ)

This is exactly what the NCBI BLAST reference implementation computes in `s_Entropy`: it sums over the composition state vector, normalizes counts by the window length, and converts to base-2 via `NCBIMATH_LN2` [3]. The maximum value for the 20-letter amino-acid alphabet is `log₂(20) ≈ 4.322` bits/residue; a window of a single residue type has `H = 0` [4].

The detector applies three parameters [3][4]: trigger window length `W`, trigger complexity `K1`, extension complexity `K2`. A window with `H <= K1` triggers; the raw segment is the contig of windows with `H <= K2` around it. The raw segment is then reduced to the sub-segment minimising the natural log of the compositional-state probability [1][3][5]:

> ln P0 = ln Omega(state) + ln Phi(composition) - L ln 20

(`Omega` = `L! / prod n_i!`, `Phi` = number of compositions with the same state vector, `20! / prod r_k!`).

### 2.3 Modeling Assumptions (Optional)

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Composition entropy alone captures "low complexity" | periodic but compositionally rich repeats (high entropy) are not flagged — by design [3] |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Each segment satisfies 0 ≤ Start ≤ End < n (0-based inclusive) | spans are built from in-range window indices |
| INV-02 | Reported segments are ordered and non-overlapping (adjacent segments stay separate) | `mergesegs` merges overlapping segments only [5] |
| INV-03 | A window of `L` identical residues has H = 0 ≤ K1 (always triggers) | single-type composition ⇒ `p=1`, `−1·log₂1 = 0` [3] |
| INV-04 | A window of `W` distinct residues has H = log₂(W) > K2 for default W=12 | log₂12 ≈ 3.585 > 2.5 [4] |
| INV-05 | Every reported segment has length ≥ `minLength` | minimum-length post-filter |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| sequence | string | required | Protein sequence | ASCII case-insensitive |
| triggerWindow | int | 12 | Window length W | >= 1 |
| triggerThreshold | double | 2.2 | Trigger complexity K1 (bits/residue) | |
| extensionThreshold | double | 2.5 | Extension complexity K2 (bits/residue) | raised to K1 when smaller, as in `seg` [5] |
| minLength | int | 1 | Report only segments at least this long (repository filter) | |
| options (overload) | SegOptions | `SegOptions.NcbiSeg` | window, K1, K2, `MaxTrim` (`-t`), `MaxNonStandardResidues`, `MinHighComplexityLength` (`-m`), `MergeOverlaps` (`-o` when false), `Compatibility`; replaces triggerWindow/K1/K2 | validated on call |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| Start | int | 0-based inclusive start of the segment |
| End | int | 0-based inclusive end of the segment |
| Complexity | double | Shannon entropy (bits/residue) of the whole segment: the `complexity=` value of the `seg -l` header (Wootton & Federhen); replaces the former unsourced `Type` label `"X-rich"` (audit R5-A3) |

### 3.3 Preconditions and Validation

`null` raises `ArgumentNullException`, `triggerWindow < 1` `ArgumentOutOfRangeException`. A sequence shorter than W yields no segments. Residues other than the 20 amino acids (X, B, Z, U, O, J, `*`, any other character) keep their position and do not enter the composition; a window holding only such residues has H = 0. Windows of the whole input holding `-` are not evaluated [5]. The `seg` FASTA reader deletes characters outside its alphabet (`ACDEFGHIKLMNPQRSTVWY BUXZ * -`); here they are treated as X so that coordinates refer to the input.

## 4. Algorithm

### 4.1 High-Level Steps

1. Compute the window entropy `H` for every window position [5].
2. Scan left to right; at a position with `H <= K1`, extend left (not past the previous segment's limit) and right while `H <= K2`.
3. Trim: over all sub-segments at most `maxtrim` = 100 residues shorter than the raw segment, keep the first one (longest first, leftmost) of minimal ln P0.
4. If the triggering window lies wholly left of the trimmed segment, run the same procedure on the left remainder.
5. Continue after `min(raw end, trimmed end + half window)`.
6. Merge overlapping segments; apply `minLength`; label.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Scan | O(n·20) | O(n) | incremental window composition |
| Trim | O(t·L) window shifts per raw segment of length L | O(20) | t <= 100 |

## 5. Implementation Notes

### 5.1 Location and Entry Points

- [DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs): `PredictLowComplexityRegions` (encoding, `minLength`, `Type` label).
- [BlastSeg.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/BlastSeg.cs): the canonical SEG core. `FindSegmentsNcbiSeg(codes, window, locut, hicut, maxTrim)` = original `seg`; `FindSegments` = NCBI BLAST+ `blast_seg.c` (maxtrim 50, at most 2 non-standard residues per window, no merging).

### 5.2 Current Behavior

A statistic over window compositions, not a substring search, so the repository suffix tree is not applicable.

### 5.3 Conformance to Theory / Spec

Implemented: trigger, extension, P0 trim, left recursion and merging of `seg.c`/`genwin.c` [5]. Checked numerically against the compiled `ncbi-seg` 0.0.20000620: 8000 random sequences (default and non-default W, K1, K2, maxtrim, non-standard residues) and one 82,857-residue sequence, no mismatch; 300 of the cases are locked in the test suite. The program's options `-t` (maxtrim), `-m` (minimum high-complexity length) and `-o` (overlapping segments) are exposed by the overload `PredictLowComplexityRegions(sequence, SegOptions, minLength)` (core `BlastSeg.FindSegments(codes, options)`; `SegOptions.NcbiSeg` = the settings of `seg`): the same 300 sequences were run with `-o` (100 runs) and `-m 1/5/20/50` (200 merge runs) and are locked in `ncbi_seg_options_oracle.tsv`, no mismatch. `ProteinMotifFinder.FindLowComplexityRegions(string, SegOptions)` (MCP `find_protein_low_complexity_regions`) is the other entry point of the same algorithm (BLAST+ defaults, entropy per region instead of a type label).

### 5.4 Deviations and Assumptions

| # | Item | Type | Notes |
|---|------|------|-------|
| 1 | `"X-rich"`/`"X/Y-rich"` label removed (audit R5-A3, F176) | Resolved | the unsourced dominant-residue label is replaced by the sourced `Complexity` (entropy printed by `seg`) |
| 2 | Characters outside the `seg` alphabet are kept as X | Input handling | `seg` deletes them, which would shift coordinates |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Sequence shorter than W / empty | empty | no full window |
| Window of W distinct residues | not triggered | H = log2 W = 3.585 > K1 |
| Homopolymer >= W | one segment over the run | H = 0 |
| All X, length >= W | one segment | empty composition, H = 0 [5] |

### 6.2 Limitations

Detects compositionally biased regions; periodic repeats of many residue types are not flagged. No probability or E-value output.

## 7. Examples and Related Material (Optional)

### 7.1 Worked Example

**API usage example:**

```csharp
var regions = DisorderPredictor.PredictLowComplexityRegions(new string('Q', 26)).ToList();
// regions == [ (0, 25, 0.0) ]: every 12-window has entropy 0 <= 2.2; Complexity = 0 bits (seg: complexity=0.00)
```

**Numerical walk-through:**

For `AAACCCDDDEEE` (L=12, four types ×3): pᵢ = 0.25 each; H = 2.0 bits <= K1 (2.2) ⇒ the window triggers; with K1 = 0.5 it does not. Human p53 (P04637) gives one segment, residues 63-89 (1-based).

### 7.3 Related Tests, Evidence, or Documents

- Tests: [DisorderPredictor_LowComplexity_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_LowComplexity_Tests.cs) — covers `INV-01`–`INV-05`
- Evidence: [DISORDER-LC-001-Evidence.md](../../../docs/Evidence/DISORDER-LC-001-Evidence.md)
- Related algorithms: [Disorder_Prediction](Disorder_Prediction.md)

### 7.4 fLPS compositional bias (the binomial counterpart of SEG; audit R6-A2, F204)

`DisorderPredictor.DetectCompositionalBias` / `DetectCompositionalBiasFasta` / `FormatCompositionalBias` (MCP `predict_compositional_bias_flps`) port `fLPS.c` of Harrison (2017, BMC Bioinformatics 18:476; BSD-3, github.com/pmharrison/flps): windows of 15-500 residues (`-m`, `-M`) scanned in steps of three from the longest to the shortest keep, per residue, the windows whose count reaches the precomputed binomial threshold (P < 1e-3 against the background composition); overlapping windows are refined residue by residue (the inner filter), overlapping SINGLE-residue low-probability subsequences of different residues are merged into MULTIPLE-residue ones (trim, extension, joint binomial P-value) and the WHOLE-sequence counts are tested (`-s` restricts to SINGLE). Backgrounds: SCOP domains (default), equal 0.05, or a user composition (threshold table recomputed). P-values use fLPS's own six-digit log10 n! table, and the threshold tables of `tables.h` (not reproducible from the composition: 474 / 168 cells differ by one) are embedded (`Resources/Flps`, BSD-3 notice). Output formats short, long (sum log P, 15-residue core, N / C-terminal context) and masked (80-column FASTA, X for the biased residues) reproduce the program text, including `%.3e`.

Conformance: byte-identical to the unmodified `fLPS.c` (gcc -O2, glibc 2.39) on 130 sequences x 17 option sets (`flps_oracle.txt.gz`, 30 real yeast proteins + 100 seeded random) and on about 5,500 further yeast proteins per option set during the audit; the package's published example outputs are reproduced up to the order of equal P-values (macOS qsort). Documented differences: (1) fLPS indexes its [1001][21] threshold table with the length of a stored region, which exceeds 1000 for a long merged region (undefined behaviour; about 6% of yeast proteins under the default options): such windows use thresholds computed with `calculate_threshold_table`'s own procedure; (2) the long format prints no stale residue at the C-terminal context when the LPS ends exactly 10 residues before the C terminus (the program reads one character past the sequence); (3) the sort of equal P-values is a stable merge sort (glibc `qsort`); (4) a non-positive P-value threshold is rejected.

## 8. References

- Harrison PM (2017) fLPS: Fast discovery of compositional biases for the protein universe. BMC Bioinformatics 18:476, doi:10.1186/s12859-017-1906-3; source `fLPS.c`, `tables.h` (BSD-3) at https://github.com/pmharrison/flps (codeload tarball), section 7.4.

1. Wootton J.C., Federhen S. 1993. Statistics of local complexity in amino acid sequences and sequence databases. Computers & Chemistry 17(2):149–163. https://doi.org/10.1016/0097-8485(93)85006-X
2. Wootton J.C., Federhen S. 1996. Analysis of compositionally biased regions in sequence databases. Methods in Enzymology 266:554–571. https://doi.org/10.1016/S0076-6879(96)66035-2
3. NCBI C++ Toolkit. `blast_seg.c` (SEG reference implementation; `kSegWindow=12`, `kSegLocut=2.2`, `kSegHicut=2.5`; `s_Entropy`). https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blast__seg_8c.html
4. SEG program help (GCG/Weizmann mirror) and `ncbi-seg` manpage. https://bip.weizmann.ac.il/education/materials/gcg/seg.html ; https://manpages.ubuntu.com/manpages/focal/man1/ncbi-seg.1.html
5. `seg.c` / `genwin.c`, source of the Debian/Ubuntu package `ncbi-seg` 0.0.20000620. http://archive.ubuntu.com/ubuntu/pool/universe/n/ncbi-seg/

- Related algorithm: [Low_Complexity_Region_Detection.md](../ProteinMotif/Low_Complexity_Region_Detection.md) (the protein-motif domain page for the same SEG method).
