# Test Specification: PROTMOTIF-LC-001

**Test Unit ID:** PROTMOTIF-LC-001
**Area:** ProteinMotif
**Algorithm:** Low-Complexity Region Detection (SEG, Wootton & Federhen 1993/1996)
**Status:** ☑ Complete
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

| # | Source | Used for |
|---|--------|----------|
| 1 | NCBI `blast_seg.c` (C++ Toolkit, main branch) | algorithm, defaults, `maxtrim`, `maxbogus`, cut-off normalisation |
| 2 | `seg.c`, `genwin.c`, `seg.doc` (Ubuntu source package `ncbi-seg` 0.0.20000620) | original program, published prion example |
| 3 | `segmasker` 2.12.0 and `ncbi-seg` binaries | expected regions (`tools/review/oracles/B14/low_complexity_seg_oracle.py table`) |
| 4 | Wootton & Federhen (1993), (1996) | equations, as cited in sources 1 and 2; papers not opened |

Details: [PROTMOTIF-LC-001-Evidence.md](../../docs/Evidence/PROTMOTIF-LC-001-Evidence.md).

## 2. Methods Under Test

| Method | Class | Type |
|--------|-------|------|
| `FindLowComplexityRegions(string, int, double, double)` | ProteinMotifFinder | canonical |
| `FindLowComplexityRegions(string, SegOptions)` | ProteinMotifFinder | canonical, all settings |
| `FindSegments(byte[], SegOptions)`, `MaskSequence(byte[], int, int, SegCompatibility)` | BlastSeg (Alignment, batch B10) | delegate: the segmentation; the tblastn subject filter |
| `ShannonEntropyBits(IReadOnlyList<int>)` | SequenceComplexity (internal) | delegate: the region entropy |

## 3. Invariants

| ID | Invariant |
|----|-----------|
| INV-1 | Region complexity is the entropy of the region composition, in [0, log₂20] |
| INV-2 | A homopolymer tract has complexity 0 |
| INV-3 | Regions lie inside the windows with K ≤ K2 and exist exactly when a window has K ≤ K1 |
| INV-4 | Regions are 0-based inclusive, inside the sequence, ordered, not overlapping |
| INV-5 | Deterministic |

Residue coverage is **not** monotone in K1 or K2: a longer raw segment can have a different optimum. Both programs on `SHETEVRSDNSCQDGQCGQNGDQPDNYWNHVMMSN`: (11,25) at 2.2/2.5, (7,22) at 2.6/2.9.

## 4. Test Cases

Unit tests: `ProteinMotifFinder_FindLowComplexityRegions_Tests.cs`. Regions are 0-based inclusive.

| ID | Input (defaults unless given) | Expected | Source |
|----|-------------------------------|----------|--------|
| M1 | human prion protein | (49,93) 1.9214, (112,134) 2.4669, (187,200) 2.2608, (236,251) 2.5 | `seg.doc`; both programs |
| M2 | Q20, A12, P20 between two diverse 12-mers | the tract only, complexity 0 | both programs |
| M3 | G14 + 12 distinct + S14 | (0,13), (26,39) | both programs |
| M4 | 12 distinct + A10 W2 N14 | (11,37) 1.2800 | both programs |
| M5 | A11C; A6C6 | (0,10) 0; (0,11) 1 | both programs |
| M6 | `AAACCCDDEEFF` (2.2925 bits) | none: between K1 and K2 | both programs |
| M7 | the 20 residues once | none | both programs |
| M8 | defaults = 12, 2.2, 2.5 | equal output | `seg.doc`, `blast_seg.c` |
| M9 | `AACCDEFG`, W 8, K1 2.5 / 2.49 | (0,3) / none: cut-off is inclusive | both programs |
| M10 | `MKLA` S9 `DEFGHIK`, 7 0 0 | (4,12) | `seg.doc` homopolymer settings |
| M11 | `PPQQQQPQPQQIYIIGKGKGMKKKG` L20 | (0,10), (15,24), (25,44) | `ncbi-seg`; `segmasker` loses (0,10) |
| N1 | two / three X in a Q window; X20 | (0,11) / none / none | `segmasker` |
| E1 | null, empty, 11 residues | none | `seg.c`: window > length |
| E2 | window 0, NaN cut-offs | `ArgumentOutOfRangeException` at the call | contract |
| E3 | K1 < 0; K2 < K1 | as 0; as K1 | `s_SegParametersCheck` |
| E4 | lower-case input | same regions | `genwin.c` |

Options (`low_complexity_seg_oracle.py options`):

| ID | Settings | Expected | Source |
|----|----------|----------|--------|
| O1 | defaults; `NcbiSeg` on the prion protein | equal to the parameter overload; M1 regions | `seg.doc`; both programs |
| O2 | `-m 31`, `-m 36` on the prion protein | (49,134) 3.17, (187,200) 2.26, (236,252) 2.68; (49,134), (187,252) | `ncbi-seg` |
| O3 | `-m 12`, `-m 13` on Q20 between 12-mers | (12,31); (0,43) | `ncbi-seg` |
| O4 | `-o` on the prion protein, also with `-m 36` | M1 regions and (187,192) | `ncbi-seg`, `segmasker` list |
| O5 | trim limit 50 / 100 / 0, 104-residue raw segment | (0,41),(42,103) / (0,58),(59,103) / (0,103) | `segmasker`; `ncbi-seg -t` |
| O6 | no limit on X; gap in a Q window | (0,11); none for `NcbiSeg` | `ncbi-seg` |
| O7 | A5C5, 10 1.0 1.0 | (0,9) for `NcbiSeg`, none for `BlastPlus` | both programs |
| O8 | nested segments, W 7 | (5,38) for `NcbiSeg`, (2,38) else | `ncbi-seg`; `segmasker` list |
| O9 | two left-trim cases, `BlastPlus` | (0,10) missing | `segmasker` |
| O10 | `MaskSequence`, `BlastPlus` | 0–10 not masked | `segmasker` 10 1.8 2.1 |
| E5 | invalid settings | exceptions at the call | contract |

Other suites: `ProteinMotifProperties` (INV-1, 3, 4, 5 on random sequences against an independent window scan; a hit stays a hit at higher K1), `ProteinMotifMetamorphicTests` (prepended flank, higher K1 on isolated runs), `ProteinMotifCombinatorialTests` (3 windows × 3 triggers, exact `segmasker` region), `ProteinLowComplexityFuzzTests`, MCP `FindProteinLowComplexityRegionsTests`.

## 5. Change History

- **2026-06-14:** first version. It specified the raw window run as the region and the minimum window entropy as its complexity.
- **2026-12-23 (review 2026-09, B14):** the optimisation stage of SEG is implemented. Regions and complexities are locked to the reference programs. The former expectations (poly-Q 6–37, overlapping regions 0–20 and 20–39, 0.4138 for A11B) described stage 1 only and were replaced.
- **2026-12-23 (B14, audit WP4):** `SegOptions` added (`-t`, `-m`, `-o`, limit on non-standard residues, exact `segmasker` and `seg` behaviour); O1–O10, E5. Defaults unchanged.
