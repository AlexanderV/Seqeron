# Low-Complexity Region Detection (SEG)

| Field | Value |
|-------|-------|
| Algorithm Group | ProteinMotif |
| Test Unit ID | PROTMOTIF-LC-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Low-complexity regions (LCRs) are protein segments with strongly biased residue composition — homopolymers, short-period repeats, and compositionally skewed mosaics — which break the statistical assumptions of sequence-comparison tools. The SEG algorithm of Wootton & Federhen (1993) detects them by sliding a fixed-length window along the sequence and measuring local compositional complexity in bits per residue [1][2]. It first collects raw segments of low-entropy windows and then cuts each raw segment back to its least probable subsequence [2][3]. The implementation reports the regions that NCBI `segmasker` masks.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

About half of SWISS-PROT entries contain at least one nonrandomly low-complexity segment [1]. SEG measures local complexity "based on an information measure of the complexity state vector, which reflects residue composition appearing on a sliding window, with no regard of the patterns or periodicity of sequence repetitiveness" [6].

### 2.2 Core Model

For a window of length `L` containing residue counts `n₁…n_k` (Σnᵢ = L), let pᵢ = nᵢ/L. The SEG local complexity, measured in bits per residue, is the Shannon entropy of the composition [2][3][5]:

> K = −Σᵢ pᵢ·log₂(pᵢ)

K ranges from 0 (a homopolymer window) to log₂(N) for an alphabet of size N; for the 20 amino acids the maximum is log₂(20) ≈ 4.322 bits/residue [2]. This is the bits/residue form of "equation (3) of Wootton & Federhen (1993)" referenced by the SEG specification [2]; the NCBI reference implementation computes it in `s_Entropy` (Shannon entropy of the count vector normalized to bits) [3], and the SeqComplex `ce` routine encodes the identical formula `ce -= (n/tot)·log₂(n/tot)` [4].

Detection has two stages [2][3]:

1. **Raw segments.** A window with K ≤ K1 (trigger, locut) starts a segment. The segment is extended in both directions over the neighbouring windows with K ≤ K2 (extension, hicut).
2. **Optimisation.** Each raw segment is reduced to the subsequence with the lowest probability P₀ of its complexity state (equation 5 of the 1993 paper, equation 3 of the 1996 paper):

> P₀ = Ω·F / 20^L, with Ω = L! / Πᵢ nᵢ! and F = 20! / Π_c r_c!

Ω is the number of sequences with the given composition, F the number of compositions with the same sorted count vector, and r_c the number of residue types that occur c times (absent types included). Fewer than `maxtrim` residues are removed. If the trigger window lies in the part trimmed off the left, that part is searched again. Overlapping segments are merged.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | 0 ≤ K ≤ log₂(20) for amino-acid windows | Shannon entropy of an N-symbol distribution is bounded by log₂N; N=20 [2] |
| INV-02 | A homopolymer window has K = 0 | a single symbol has p=1, −1·log₂1 = 0 [4][5] |
| INV-03 | Every region lies inside the residues covered by windows with K ≤ K2, and regions exist exactly when some window has K ≤ K1 | stage 1; stage 2 only trims, and never to nothing [3] |
| INV-04 | Regions are 0-based inclusive, lie within the sequence and do not overlap | overlapping segments are merged |
| INV-05 | Output is deterministic, ordered by Start | single left-to-right scan |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| proteinSequence | string | required | protein sequence | case-insensitive; null/empty → no regions |
| windowSize | int | 12 | sliding-window length W [2][3] | must be > 0 (else `ArgumentOutOfRangeException`) |
| triggerComplexity | double | 2.2 | trigger cutoff K1, bits/residue [2][3] | not NaN; a negative value acts as 0 [3] (with `SegOptions.NcbiSeg` it finds nothing, as `ncbi-seg`) |
| extensionComplexity | double | 2.5 | extension cutoff K2, bits/residue [2][3] | not NaN; a value below K1 is raised to K1 [3] |

The overload `FindLowComplexityRegions(string, SegOptions)` takes every setting:

| Property | Default | `NcbiSeg` preset | Description |
|----------|---------|------------------|-------------|
| Window, Locut, Hicut | 12, 2.2, 2.5 | same | W, K1, K2 as above |
| MaxTrim | 50 [3] | 100 [2] | `seg -t`: fewer than this many residues are trimmed; 0 or 1 keeps the raw segment |
| MaxNonStandardResidues | 2 [3] | no limit (`null`) [2] | limit on non-standard residues in an evaluated window |
| MinHighComplexityLength | 0 | 0 | `seg -m`: shorter high-complexity segments, also at the ends, join the adjacent regions |
| MergeOverlaps | true | true | false = `seg -o`: every segment is returned, and `-m` has no effect |
| Compatibility | None | NcbiSeg | the program to reproduce where they disagree (section 5.4); `BlastPlus` = `segmasker` |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| Start | int | 0-based inclusive start residue of the region |
| End | int | 0-based inclusive end residue of the region |
| Complexity | double | Shannon entropy (bits/residue) of the composition of the whole region, as printed by `seg -l`; it can exceed K2 for a long region |

### 3.3 Preconditions and Validation

`windowSize ≤ 0` and NaN cut-offs throw `ArgumentOutOfRangeException` at the call. Null, empty, or sequences shorter than `windowSize` yield an empty result. Input is case-insensitive. Only the 20 standard residues enter a composition. A window with more than two other symbols (B, J, O, U, X, Z, `*`, `-`, anything else) is not evaluated (`maxbogus = 2` [3]).

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate the arguments; return empty for sequences shorter than the window.
2. Compute the entropy of every window.
3. For each trigger window (K ≤ K1), extend left and right while K ≤ K2 to get the raw segment.
4. Trim the raw segment to the subsequence with the lowest ln P₀. On a tie the longest subsequence wins, then the leftmost.
5. If the trigger window lies in the left trim, run steps 2–4 on that left part.
6. Continue after the raw segment, or after the part of it that the trimmed segment covers.
7. Merge overlapping segments and compute the entropy of each region.

### 4.2 Decision Rules, Scoring, Reference Tables

| Parameter | Value | Source |
|-----------|-------|--------|
| Window W | 12 | NCBI SEG man page; `blast_seg.c` `kSegWindow = 12` [2][3] |
| Trigger K1 (locut) | 2.2 bits | man page; `kSegLocut = 2.2` [2][3] |
| Extension K2 (hicut) | 2.5 bits | man page; `kSegHicut = 2.5` [2][3] |
| Trim limit | 50 residues | `sparamsp->maxtrim = 50` [3] (the stand-alone `seg` uses 100 [2]) |
| Non-standard residues per window | at most 2 | `sparamsp->maxbogus = 2` [3] |
| Max complexity (20 aa) | log₂(20) = 4.322 | man page [2] |

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| FindLowComplexityRegions | O(n + 50·Σm) | O(n) | n = sequence length, m = length of each raw segment; the window state is updated in place |

A suffix tree was **not** used: the operation is a single linear scan computing a per-window numeric score, not an exact substring/occurrence search, so the repository suffix tree does not apply (see "Reuse existing infrastructure").

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ProteinMotifFinder.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs)

- `ProteinMotifFinder.FindLowComplexityRegions(string, int, double, double)`: public SEG entry point; returns `(Start, End, Complexity)` regions.
- `ProteinMotifFinder.FindLowComplexityRegions(string, SegOptions)`: the same with all settings; `SegOptions.NcbiSeg` is the stand-alone `seg` program.
- `BlastSeg.FindSegments(byte[], SegOptions)` (`Seqeron.Genomics.Alignment`): the segmentation and the merge stage, a port of `blast_seg.c` shared with the composition-based statistics of the protein aligner.
- `ProteinMotifFinder.CalculateSegComplexity(ReadOnlySpan<char>)`: entropy of a region, through `SequenceComplexity.ShannonEntropyBits`.

### 5.2 Current Behavior

The sequence is encoded as NCBIstdaa, then segmented and merged by `BlastSeg.FindSegments`. The method adds the region entropy.

### 5.3 Conformance to Theory / Spec

Compared with the reference programs (`tools/review/oracles/B14/low_complexity_seg_oracle.py`):

| Data | `segmasker` 2.12.0 | `ncbi-seg` |
|------|--------------------|------------|
| Human prion protein, the example of `seg.doc` | identical | identical |
| 2213 human and *E. coli* proteins, default parameters | identical (`blast_seg.c` compiled; 1494 of them also with the binary) | 1493 of 1494 identical |
| 5200 random biased sequences, 8 windows, 8 cut-off pairs | 59 differ, all by one list defect of `blast_seg.c` (see 5.4) | long raw segments and X-rich sequences differ |

With the options (same script, modes `seg` and `masker`):

| Settings | Reference | Data | Differences |
|----------|-----------|------|-------------|
| `SegOptions.NcbiSeg`, merged and `-o` | `ncbi-seg -l` | 2222 proteins + 5900 random cases (700 of them with X, B, Z, U or `-`) | 0 |
| `SegOptions.NcbiSeg`, merged | `ncbi-seg -l` | 8000 further random cases | 0 |
| `NcbiSeg` with eight pairs of `-t` (0–300) and `-m` (0–45) | `ncbi-seg -t -m` | 19 422 runs | 0 |
| `Compatibility = BlastPlus`, not merged | `segmasker` | 2222 proteins + 9200 random cases | 0 |

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Notes |
|---|------|------|--------|-------|
| 1 | Several segments in the left trim | Deviation from `blast_seg.c`, conforms to `seg.c` | `segmasker` drops some segments | `s_SegSeq` sets `leftsegs->next = *segs`, which cuts off the rest of the list when the recursion found more than one segment; `seg.c` appends the whole list. With that line corrected, `blast_seg.c` gives identical regions in all 5200 cases. Example: `PPQQQQPQPQQIYIIGKGKGMKKKG` + 20 L, 0-based 0–10 is missing from `segmasker` and present in `ncbi-seg`. `Compatibility = BlastPlus` reproduces the loss |
| 2 | `maxtrim = 50`, `maxbogus = 2` | Choice between the two programs | raw segments longer than 50 residues, or windows rich in X | BLAST+ settings; `seg.c` has a trim limit of 100 residues and no limit on non-standard residues. When `seg.c` merges a segment with one that ends inside it, it takes the smaller end; this method keeps the larger one, as `blast_seg.c` does (the one protein that differs from `ncbi-seg`). `SegOptions.NcbiSeg` gives the `seg.c` behaviour, with its entropy arithmetic and its rule that a window with `-` is not evaluated |
| 3 | Letters J and O | Deviation from `seg.c` | coordinates | `seg` deletes them while reading, so its positions shift; here they count as non-standard residues |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| null / empty sequence | empty result | nothing to window |
| length < windowSize | empty result | no complete trigger window [2] |
| windowSize ≤ 0, NaN cut-off | `ArgumentOutOfRangeException` | invalid argument |
| homopolymer tract | single region, complexity 0 | INV-02 |
| fully diverse sequence | empty result | every window K > K2 [2] |
| lowercase input | detected (upper-cased) | case-insensitive |

### 6.2 Limitations

SEG ignores periodicity and patterns: a short-period repeat is judged by its composition only (`ACACAC…` has 1 bit/residue, like `AAACCC`) [6].

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
// Detect poly-Q low-complexity tract with SEG defaults (W=12, K1=2.2, K2=2.5).
var regions = ProteinMotifFinder
    .FindLowComplexityRegions("MKLPRDST" + new string('Q', 20) + "MKLPRDST")
    .ToList();
// -> one region (8, 27, 0.0): exactly the Q tract.
```

**Published example (`seg.doc`, human prion protein):** `seg` reports 50–94, 113–135, 188–201 and 237–252 (1-based). The method returns the same regions 0-based, (49, 93), (112, 134), (187, 200), (236, 251), with complexities 1.9214, 2.4669, 2.2608 and 2.5 bits/residue.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ProteinMotifFinder_FindLowComplexityRegions_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ProteinMotifFinder_FindLowComplexityRegions_Tests.cs) — covers `INV-01`…`INV-05`
- Evidence: [PROTMOTIF-LC-001-Evidence.md](../../../docs/Evidence/PROTMOTIF-LC-001-Evidence.md)
- Related algorithms: [Coiled_Coil_Prediction](Coiled_Coil_Prediction.md)

## 8. References

1. Wootton JC, Federhen S. 1993. Statistics of local complexity in amino acid sequences and sequence databases. Computers & Chemistry 17(2):149–163. https://doi.org/10.1016/0097-8485(93)85006-X
2. NCBI. SEG program source and manual (`seg.c`, `genwin.c`, `seg.doc`), Ubuntu source package `ncbi-seg` 0.0.20000620. http://archive.ubuntu.com/ubuntu/pool/universe/n/ncbi-seg/ncbi-seg_0.0.20000620.orig.tar.gz
3. NCBI C++ Toolkit. `blast_seg.c`. https://raw.githubusercontent.com/ncbi/ncbi-cxx-toolkit-public/main/src/algo/blast/core/blast_seg.c
4. Caballero J. SeqComplex (`SeqComplex.pm`, subs `cwf`, `ce`, `log_k`). https://github.com/caballero/SeqComplex
5. Mier P, et al. 2006. Novel/Shannon-entropy complexity (−Σ pᵢ log pᵢ). Bioinformatics 22(24):2980. https://academic.oup.com/bioinformatics/article/22/24/2980/208627
6. Pei J, Grishin NV. 2005. A new algorithm for detecting low-complexity regions in protein sequences. Bioinformatics 21(2):160–166. https://academic.oup.com/bioinformatics/article/21/2/160/187330
7. Wootton JC, Federhen S. 1996. Analysis of compositionally biased regions in sequence databases. Methods in Enzymology 266:554–571. (Equation 3 as cited in `blast_seg.c`; paper not opened.)

- Related algorithm: [Low_Complexity_Region_Detection.md](../ProteinPred/Low_Complexity_Region_Detection.md) (`DisorderPredictor.PredictLowComplexityRegions`: the same SEG core with the settings of the `ncbi-seg` program, plus a composition type for each segment).
