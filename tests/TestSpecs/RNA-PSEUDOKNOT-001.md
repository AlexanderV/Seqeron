# Test Specification: RNA-PSEUDOKNOT-001

**Test Unit ID:** RNA-PSEUDOKNOT-001
**Area:** RnaStructure
**Algorithm:** Pseudoknot Detection (crossing base pairs)
**Status:** ☐ In Progress
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-11-25

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Antczak et al. (2018), *Bioinformatics* 34(8):1304–1312 | 1 | https://academic.oup.com/bioinformatics/article/34/8/1304/4721780 | 2026-06-14 |
| 2 | Smit et al. (2008), *RNA* 14(3):410–416 | 1 | https://rnajournal.cshlp.org/content/14/3/410 | 2026-06-14 |
| 3 | biotite.structure.pseudoknots (reference impl.) | 3 | https://www.biotite-python.org/latest/apidoc/biotite.structure.pseudoknots.html | 2026-06-14 |
| 4 | Pseudoknot — Wikipedia (cites Rivas & Eddy 1999) | 4 | https://en.wikipedia.org/wiki/Pseudoknot | 2026-06-14 |

### 1.2 Key Evidence Points

1. Two base pairs (i,j) and (k,l) **cross** (form a pseudoknot) iff **i < k < j < l** — Antczak (2018) [§ crossing/conflict]; biotite; restated symmetrically.
2. **Nested** pairs (i < k < l < j) do not cross — Antczak (2018); Wikipedia "not well nested".
3. **Disjoint** pairs (j < k) do not cross — derived from overlap requirement.
4. A pseudoknot requires ≥ 2 base pairs that cross — Smit (2008) (removal requires crossing pairs).

### 1.3 Documented Corner Cases

- Nested containment is not a pseudoknot (Antczak 2018).
- Disjoint pairs are not a pseudoknot.
- < 2 pairs cannot cross → no pseudoknot (derived).

### 1.4 Known Failure Modes / Pitfalls

1. Treating pair endpoints as ordered (Position1<Position2) without normalizing — would misclassify pairs stored as (close,open). Must min/max before the crossing test — biotite (positions interleave on open/close).

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `DetectPseudoknots(IReadOnlyList<BasePair>)` | RnaSecondaryStructure | Canonical | Returns one `Pseudoknot` per crossing pair-of-pairs. |
| `AssignPseudoknotOrders(IReadOnlyList<BasePair>)` | RnaSecondaryStructure | Canonical (orders) | biotite/Smit iterated maximum nested subset; ties → 5'-most opening kept. MCP `pseudoknot_orders`. |
| `MinimumPseudoknotLayers(IReadOnlyList<BasePair>)` / `AssignMinimumPseudoknotLayers(...)` | RnaSecondaryStructure | Canonical (exact layer count / assignment) | Exact chromatic number of the crossing graph: no crossing 1, bipartite 2 (poly), else exact DSATUR-style B&B with clique lower bound (NP-complete k >= 4, Unger 1988). MCP `pseudoknot_orders` fields `minimumLayers`, `minimumLayerAssignment`. `AssignPseudoknotOrders` semantics unchanged (upper bound). |
| `ToDotBracket(int, IEnumerable<(int,int)>)` | RnaSecondaryStructure | Canonical (renderer) | = ViennaRNA `vrna_db_from_ptable`; used by every structure-returning method. |
| `ToDotBracketByPseudoknotOrder(int, IReadOnlyList<BasePair>)` | RnaSecondaryStructure | Variant | Antczak DBL families by order. |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Every reported pseudoknot's two crossing pairs satisfy i < k < j < l (with i<j, k<l after normalization). | Yes | Antczak (2018) crossing condition |
| INV-2 | Nested pairs (i<k<l<j) produce no pseudoknot. | Yes | Antczak (2018); Wikipedia |
| INV-3 | Disjoint pairs (j<k) produce no pseudoknot. | Yes | overlap requirement |
| INV-4 | Fewer than two base pairs → empty result. | Yes | derived from crossing definition |
| INV-5 | Detection is deterministic and order-independent over the same pair set. | Yes | pure combinatorial scan |
| INV-6 | Pairs of equal pseudoknot order never cross; order 0 is a maximum nested subset. | Yes | biotite / Smit (2008) |
| INV-8 | `MinimumPseudoknotLayers` = chromatic number of the crossing graph (independent brute force n <= 9, python-sat exact on 2,000 random sets up to 28 pairs); each layer nested; never above the `AssignPseudoknotOrders` layer count. | Yes | Antczak (2018) minimum decomposition; Garey et al. (1980); Unger (1988) |
| INV-7 | `ParseDotBracket(ToDotBracket(P))` = P (and the same for the order rendering). | Yes | ViennaRNA ptable ↔ db |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | H-type crossing | Pairs (0,2)+(1,3) (`([)]`) | exactly 1 pseudoknot; its CrossingPairs are those 2 pairs | Antczak (2018) i<k<j<l, `([)]` example |
| M2 | Nested control | Pairs (0,5)+(1,4) | 0 pseudoknots | Antczak nested i<k<l<j; Wikipedia |
| M3 | Disjoint control | Pairs (0,2)+(3,5) | 0 pseudoknots | overlap requirement |
| M4 | Endpoint normalization | Pair stored as (2,0)+(3,1) | exactly 1 pseudoknot (same as M1) | biotite open/close min-max |
| M5 | Reported coordinates | (0,2)+(1,3) | result has Start1=0,End1=2,Start2=1,End2=3 | crossing definition |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Empty input | empty list | 0 pseudoknots | INV-4 |
| S2 | Single pair | one pair | 0 pseudoknots | INV-4 |
| S3 | Mixed set | nested+crossing+disjoint together | only the crossing relations reported | INV-1..3 |
| S4 | Order independence | shuffle input order | identical detected set | INV-5 |
| S5 | Multi-crossing reporting | `([{)]}` pairs (0,3)+(1,4)+(2,5) all mutually cross | exactly 3 pseudoknots, one per pairwise crossing {(0,3,1,4),(0,3,2,5),(1,4,2,5)} | Antczak (2018) crossing condition applied pairwise; documented separate-reporting contract (Assumption 2) |

### 4.2a B12 review additions (2026-11-25)

| ID | Test Case | Expected Outcome | Evidence |
|----|-----------|------------------|----------|
| O1 | `ToDotBracket` fixtures (H-type, 3-way, biotite example, kissing hairpins, 4 families, closing-first storage, no pairs) | `([)]`, `([{)]}`, `(([))]`, `((..[[.)).((]].....)).`, `([[{).].(<}.])>`, `(.[[[.).]]].`, `.....`; parse round-trips | `RNA.db_from_ptable` |
| O2 | 30 vs 31 mutually crossing pairs | 30 families used; 31 throws (ViennaRNA drops) | `vrna_db_from_ptable` limit |
| O3 | invalid input to renderer / orders | self pair, negative, ≥ length, shared position, duplicate → `ArgumentException`; null → `ArgumentNullException` | pair-table contract |
| O4 | orders fixtures | biotite example `[0,0,1]` / `(([))]`; H-type `[0,1]`; 3-way `[0,1,2]`; kissing `[0,0,1,1,0,0]`; larger 3' helix `[1,0,0,0]` / `[.(((.].)))`; 4-layer case `[0,1,1,2,0,3]` | biotite docstring; exhaustive brute force |
| O5 | 300 seeded random sets | every layer nested; order-0 size = brute-force maximum; DBL parses back | INV-6, INV-7 |
| O6 | MCP `pseudoknot_orders` | biotite example + larger 3' helix | as O4/O1 |
| O7 | Minimum layers (`RnaSecondaryStructure_MinimumPseudoknotLayers_Tests.cs`) | fast paths 0/1/2; k mutually crossing chords = k (3..8); C5 = 3; F21 counterexample (0,4),(1,12),(2,6),(3,10),(8,13),(9,14): 3 layers vs 4 orders; 400 random sets = brute force; 10 sets of 60 pairs valid and <= orders; invalid input throws | independent brute force; python-sat |
| O8 | MCP `pseudoknot_orders` `minimumLayers` / `minimumLayerAssignment` | F21 counterexample 3 (orders 4); H-type 2; empty 0 | O7 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Property — every result crosses | random pair sets | every reported pair-of-pairs satisfies i<k<j<l | INV-1, O(n²) property test |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- `DetectPseudoknots` exists in `src/.../RnaSecondaryStructure.cs` (region "Pseudoknot Detection"). No dedicated test file existed before this unit.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1 | ❌ Missing | new |
| M2 | ❌ Missing | new |
| M3 | ❌ Missing | new |
| M4 | ❌ Missing | new |
| M5 | ❌ Missing | new |
| S1 | ❌ Missing | new |
| S2 | ❌ Missing | new |
| S3 | ❌ Missing | new |
| S4 | ❌ Missing | new |
| C1 | ❌ Missing | new |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/RnaSecondaryStructure_DetectPseudoknots_Tests.cs` — all cases above.
- **Remove:** none (no prior pseudoknot tests).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `RnaSecondaryStructure_DetectPseudoknots_Tests.cs` | canonical | 12 |
| `RnaSecondaryStructure_MinimumPseudoknotLayers_Tests.cs` | exact minimum layers | 6 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | implemented | ✅ Done |
| 2 | M2 | ❌ Missing | implemented | ✅ Done |
| 3 | M3 | ❌ Missing | implemented | ✅ Done |
| 4 | M4 | ❌ Missing | implemented | ✅ Done |
| 5 | M5 | ❌ Missing | implemented | ✅ Done |
| 6 | S1 | ❌ Missing | implemented | ✅ Done |
| 7 | S2 | ❌ Missing | implemented | ✅ Done |
| 8 | S3 | ❌ Missing | implemented | ✅ Done |
| 9 | S4 | ❌ Missing | implemented | ✅ Done |
| 10 | C1 | ❌ Missing | implemented | ✅ Done |

**Total items:** 10
**✅ Done:** 10 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ | implemented |
| M2 | ✅ | implemented |
| M3 | ✅ | implemented |
| M4 | ✅ | implemented |
| M5 | ✅ | implemented |
| S1 | ✅ | implemented |
| S2 | ✅ | implemented |
| S3 | ✅ | implemented |
| S4 | ✅ | implemented |
| C1 | ✅ | implemented |

---

## 6. Assumption Register

**Total assumptions:** 2

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Fewer than two pairs → empty result (derived from crossing definition). | INV-4, S1, S2 |
| 2 | Each crossing pair-of-pairs reported as one Pseudoknot (layer grouping = `AssignPseudoknotOrders`). | M1, M5, output shape |

---

## 7. Open Questions / Decisions

1. ~~Higher-order grouping / DBL order assignment out of scope~~ — implemented 2026-11-25 (B12): `AssignPseudoknotOrders` (biotite/Smit) + `ToDotBracketByPseudoknotOrder`; renderer `ToDotBracket` = ViennaRNA `vrna_db_from_ptable`. The order count is an upper bound on Antczak's minimum; the exact minimum (circle-graph colouring) is `MinimumPseudoknotLayers` (round 1 A4, 2026-12-03; Evidence B12 section).
