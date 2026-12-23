# Test Specification: PROTMOTIF-CC-001

**Test Unit ID:** PROTMOTIF-CC-001
**Area:** ProteinMotif
**Algorithm:** Coiled-Coil Prediction (COILS)
**Status:** ☑ Complete
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

| # | Source | Authority Rank |
|---|--------|---------------|
| 1 | Lupas A, Van Dyke M, Stock J (1991), Science 252:1162–1164 (quoted; full text not reachable) | 1 |
| 2 | ncoils 2002, Russell & Lupas: source, `new.mat`, `old.mat`, README example, binary | 3 |
| 3 | EMBOSS 6.6.0 pepcoil: source, `Epepcoil.dat`, manual example, binary | 3 |

Details and numbers: [PROTMOTIF-CC-001-Evidence.md](../../docs/Evidence/PROTMOTIF-CC-001-Evidence.md).

## 2. Canonical Methods Under Test

| Method | Notes |
|--------|-------|
| `ProteinMotifFinder.PredictCoiledCoils(sequence, windowSize, threshold)` | MTIDK, unweighted |
| `ProteinMotifFinder.PredictCoiledCoils(sequence, CoiledCoilOptions)` | All settings |
| `ProteinMotifFinder.PredictCoiledCoilProfile(sequence, CoiledCoilOptions?)` | Score, probability and heptad position per residue |

## 3. Invariants

INV-01 to INV-05 of [Coiled_Coil_Prediction.md](../../docs/algorithms/ProteinMotif/Coiled_Coil_Prediction.md) §2.4.

## 4. Test Cases

File `Unit/Analysis/ProteinMotifFinder_PredictCoiledCoils_Tests.cs`.

| ID | Test Case | Expected Outcome | Source |
|----|-----------|------------------|--------|
| M1 | Seryl-tRNA synthetase, window 21 | (29, 56), (65, 99); 63 residues | ncoils README |
| M2 | GCN4, MTK, all registers | (232, 280); score 1.910 at residue 249 | pepcoil manual |
| M3 | GCN4 zipper, 12 settings | Highest score, highest P, frame string | ncoils output |
| M4 | GCN4 zipper, residues 1, 2, 30, 33 | Score and P | ncoils output |
| M5 | GCN4, both register rules | (235, 276); (230, 280) | ncoils output; port |
| M6 | (LEALEKK)₅ | Geometric mean of seven matrix entries | Closed form |
| M7 | (LEALEKK)₅ weighted | Weighted geometric mean | Closed form |
| M8 | Poly-Ala | P from the two normal densities, 0.0013828818 | Closed form |
| M9 | Poly-E, poly-K, poly-Q | Regions only without weighting | Matrix values, port |
| M10 | (LAALAAA)₅ | P 0.5712 (window 28); none (window 21) | Port |
| M11 | Trp/Pro with MTK | Zero entries count as 0.008 | `read_matrix.c` |
| S1 | Gly tail; two coils | (0, 34); (0, 34) and (75, 109) | Port |
| S2 | Threshold inclusive | P = threshold is kept | `ncoils.c` |
| S3 | X inside the zipper | (1, 13), (15, 28); X unscored | ncoils output |
| S4 | null, empty, shorter than the window, lowercase | Empty; empty; unscored; same as uppercase | Contract |
| S5 | Window not 14/21/28, NaN threshold, unknown matrix, null options | Documented exceptions | Contract |

Other tiers: `Combinatorial/ProteinMotifCombinatorialTests` (window × threshold × length; window × threshold on poly-Q), `Mutation/ProteinMotifFinderMutationTests`, `Fuzzing/ProteinCoiledCoilFuzzTests`, `Properties/ProteinMotifProperties`, `Metamorphic/ProteinMotifMetamorphicTests`, MCP `PredictCoiledCoilsTests`.

## 5. Change History

- **2026-06-14**: a/d occupancy heuristic (11 cases).
- **2026-12-23**: COILS replaces the heuristic; the occupancy cases and their expected values were removed with it, because no source defines that score.

## 6. Assumption Register

None.
