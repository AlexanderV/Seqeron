# Evidence Artifact: RNA-PSEUDOKNOT-001

**Test Unit ID:** RNA-PSEUDOKNOT-001
**Algorithm:** Pseudoknot Detection (crossing base pairs)
**Date Collected:** 2026-06-14

---

## Online Sources

### Antczak et al. (2018) — "New algorithms to represent complex pseudoknotted RNA structures in dot-bracket notation"

**URL:** https://academic.oup.com/bioinformatics/article/34/8/1304/4721780
**Accessed:** 2026-06-14
**Authority rank:** 1 (peer-reviewed paper, *Bioinformatics*)
**Retrieved how:** WebSearch "Antczak 2018 RNA pseudoknot order dot-bracket crossing base pairs definition" → WebFetch of the Oxford Academic article URL above.

**Key Extracted Points:**

1. **Crossing/conflict definition (verbatim from retrieved text):** Two base pairs are crossed/conflicted when "for any pair (*i, i'*) there exists another one, (*j, j'*), such that *i < j < i' < j'*." (Renaming to this unit's symbols: pairs (i,j) and (k,l) cross when **i < k < j < l**.)
2. **Pseudoknot order:** defined as "a minimum number of base pair set decompositions resulting in a nested structure." If removing one double-stranded region leaves a structure without conflicts, that pseudoknot has order 1.
3. **Dot-bracket-letter (DBL) notation by region order:** order 0 → `( )`, order 1 → `[ ]`, order 2 → `{ }`, order 3 → `< >`, orders 4–8 → letters `A/a`,`B/b`,`C/c`,`D/d`,`E/e`. H-type pseudoknot encoded `( [ ) ]`.

### Smit & Knight et al. (2008) — "From knotted to nested RNA structures: a variety of computational methods for pseudoknot removal"

**URL:** https://rnajournal.cshlp.org/content/14/3/410
**Accessed:** 2026-06-14
**Authority rank:** 1 (peer-reviewed paper, *RNA*)
**Retrieved how:** WebSearch "Smit 2008 RNA pseudoknot detection dynamic programming from knotted to nested" → result block from rnajournal.cshlp.org.

**Key Extracted Points:**

1. **Pseudoknot presence requires crossing pairs:** pseudoknotted structures contain base pairs that cannot be drawn without crossing; obtaining a nested (pseudoknot-free) structure requires disregarding some base pairs of the knotted structure.
2. This algorithm family (pseudoknot removal / order assignment) is the origin of the reference-implementation approach used by biotite (see below).

### biotite.structure.pseudoknots (reference implementation)

**URL:** https://www.biotite-python.org/latest/apidoc/biotite.structure.pseudoknots.html
**Accessed:** 2026-06-14
**Authority rank:** 3 (reference implementation in an established library)
**Retrieved how:** WebSearch result → WebFetch of the biotite API page above.

**Key Extracted Points:**

1. **Crossing condition:** base pairs are "crossing/knotted when they cannot be arranged in a purely nested (non-crossing) configuration"; pairs conflict when their positions interleave (one pair's open lies inside the other pair while its close lies outside).
2. **Order assignment / layering:** pseudoknot order = "the minimum number of base pair set decompositions resulting in a nested structure"; nested pairs receive order 0, knotted pairs receive order 1+ (algorithm by Smit et al.).

### Wikipedia — "Pseudoknot"

**URL:** https://en.wikipedia.org/wiki/Pseudoknot
**Accessed:** 2026-06-14 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 4 (cites primaries Rivas & Eddy 1999; Antczak et al. 2018)
**Retrieved how:** WebFetch of the Wikipedia article URL above.

**Key Extracted Points:**

1. **Qualitative definition (verbatim):** "A pseudoknot is a nucleic acid secondary structure containing at least two stem-loop structures in which half of one stem is intercalated between the two halves of another stem."
2. **Non-nested wording (verbatim):** "The base pairing in pseudoknots is not well nested; that is, base pairs occur that 'overlap' one another in sequence position."
3. **Cited primaries:** Rivas E, Eddy SR (1999) dynamic-programming algorithm for pseudoknots; Antczak et al. (2018) dot-bracket representation.

---

## Documented Corner Cases and Failure Modes

### From Antczak et al. (2018) / biotite

1. **Nested pairs are NOT pseudoknots:** a pair fully contained in another (i < k < l < j) is nested → no pseudoknot.
2. **Disjoint pairs are NOT pseudoknots:** non-overlapping ranges (j < k) are side-by-side → no pseudoknot.
3. **A pseudoknot needs ≥ 2 base pairs:** an empty pair set or a single pair can never cross → no pseudoknot.

### From Smit & Knight (2008)

1. **Order direction is symmetric:** crossing is a relation between two pairs; which pair is "the pseudoknot" is a labeling choice for removal/order, but the *presence* of a crossing is symmetric.

---

## Test Datasets

### Dataset: H-type pseudoknot (Antczak 2018 §DBL example "( [ ) ]")

**Source:** Antczak et al. (2018), DBL example — the minimal H-type pseudoknot `([)]`.

Sequence positions (0-based) and the two base pairs of `([)]`:

| Symbol index | 0 | 1 | 2 | 3 |
|--------------|---|---|---|---|
| DBL          | ( | [ | ) | ] |

| Pair | open | close |
|------|------|-------|
| P1 `(...)` | 0 | 2 |
| P2 `[...]` | 1 | 3 |

Check i<k<j<l with (i,j)=(0,2), (k,l)=(1,3): 0 < 1 < 2 < 3 → **crossing → exactly one pseudoknot detected.**

### Dataset: Nested pairs (negative control)

**Source:** Wikipedia "not well nested" wording; Antczak nested condition i<k<l<j.

Pairs (0,5) and (1,4): 0 < 1 < 4 < 5 → fully nested → **no pseudoknot.**

### Dataset: Disjoint pairs (negative control)

Pairs (0,2) and (3,5): ranges [0,2] and [3,5] do not overlap → **no pseudoknot.**

---

## Assumptions

1. **ASSUMPTION: Empty / single-pair input returns no pseudoknots.** Not stated as an explicit corner case in the sources, but follows directly from the crossing definition: a pseudoknot requires two pairs that cross, so fewer than two pairs cannot produce one. Treated as a derived (not invented) consequence, not a free parameter.
2. **Each crossing pair-of-pairs is reported as one Pseudoknot result.** The sources define *crossing as a binary relation between two base pairs*; `DetectPseudoknots` reports that relation. Grouping into layers (pseudoknot orders) is `AssignPseudoknotOrders` (§B12 review below) — formerly listed as Not Implemented.

---

## Recommendations for Test Coverage

1. **MUST Test:** H-type `([)]` pairs (0,2)+(1,3) → exactly one pseudoknot whose crossing pairs are those two. — Evidence: Antczak (2018) crossing condition i<k<j<l and `([)]` example.
2. **MUST Test:** Nested pairs (0,5)+(1,4) → zero pseudoknots. — Evidence: Antczak nested condition i<k<l<j; Wikipedia "not well nested".
3. **MUST Test:** Disjoint pairs (0,2)+(3,5) → zero pseudoknots. — Evidence: crossing requires range overlap.
4. **MUST Test:** Pair endpoints stored in either order (Position1>Position2) are normalized via min/max before the crossing test. — Evidence: crossing is defined on open<close positions.
5. **SHOULD Test:** Single pair and empty input → zero pseudoknots. — Rationale: derived corner case (≥2 pairs needed).
6. **SHOULD Test:** Determinism / order independence — same input set always yields the same pseudoknots. — Rationale: invariant for a pure combinatorial scan.
7. **COULD Test:** Property test — for random pair sets, every reported pseudoknot's two pairs satisfy i<k<j<l (O(n²) invariant). — Rationale: O(n²) unit requires a property-based invariant test.

---

## B12 review (2026-11-25) — orders, bracket families, oracle cross-check

**Sources opened.**
- ViennaRNA 2.7.2 PyPI sdist, `src/ViennaRNA/structures/structure_dotbracket.c` — `vrna_db_from_ptable`: families `"([{<ABCDEFGHIJKLMNOPQRSTUVWXYZ"` / `")]}>abc…z"`; `while (recheck)` passes over i = 1..n: an opening pair whose partner exceeds the top of the pass stack sets `recheck` and is skipped, otherwise it is pushed and written with the current family; a closing position equal to the stack top removes the pair from the table; `bracket_count >= 30` → warning "Not enough bracket types … Skipping remaining base pairs!". Returns NULL when the pair table is inconsistent. `structure_pairtable.c` — `vrna_pt_pk_remove` = `MEA()` over the pairs with p = 1, γ = 2.
- biotite `src/biotite/structure/pseudoknots.py` (raw.githubusercontent.com, main): docstring quoted in the algorithm doc §2.2a; example "ABCbac" pairs (0,4),(1,3),(2,5) → `pseudoknots` = `[[0 0 1]]`, `dot_bracket` = `(([))]`; all optimal solutions returned. (The module itself could not be executed here: installing biotite / running the downloaded module was refused by the environment, so its docstring example is the locked value and the procedure was re-derived as an exhaustive brute force.)
- Antczak et al. 2018 (WebSearch snippets): orders encoded `[]`, `{}`, `<>`, then letters; algorithms FCFS, EG, DP and hybrid (HYB "combines maximizing nested base pairs and minimizing the highest pseudoknot order").
- Garey, Johnson, Miller & Papadimitriou (1980) SIAM J. Algebraic Discrete Methods 1(2):216–227, doi 10.1137/0601025: colouring circle graphs is NP-complete (minimum order = chromatic number of the crossing graph).

**Stage A.** Crossing definition i < k < j < l confirmed (Antczak 2018; Rivas & Eddy 1999 via Wikipedia; biotite "positions interleave"). The previous "Not implemented: order assignment" was a doable simplification (biotite procedure + ViennaRNA renderer are published code) → implemented. biotite's docstring calls its iterated maximum the "minimum number of decompositions"; that is not exact: exhaustive search over 3,000 random sets of 2–9 pairs finds 139 where it needs one layer more than the chromatic number, e.g. (0,4),(1,12),(2,6),(3,10),(8,13),(9,14): 4 vs 3. Documented as an upper bound (exact minimum now implemented: round 1 A4 below); exact minimum = NP-complete colouring, and it conflicts with the maximum-order-0 criterion (Antczak's HYB trades the two off).

**Stage B / oracle (scratchpad `pkh/oracle.py`, 5,800 pair sets: 4,000 random sets of 0–10 pairs, 1,500 stem-structured sets of 1–8 helices on 20–120 nt, 300 dense sets of 50–300 pairs on 200–600 nt).**

| Check | Result |
|---|---|
| `DetectPseudoknots` vs brute-force i<k<j<l list (either storage orientation) | 5,800/5,800 identical |
| `ToDotBracket` vs `RNA.db_from_ptable` (ViennaRNA 2.7.2) | 5,787/5,787 identical; the other 13 need > 30 families: ViennaRNA drops pairs, ours throws (13/13 confirmed > 30 passes) |
| `ParseDotBracket(ToDotBracket(P)) = P` | 5,787/5,787 |
| `AssignPseudoknotOrders` vs exhaustive brute force (max-cardinality nested subset per layer, ties → lexicographically greatest by opening) | 4,000/4,000 identical |
| order-0 size vs independent Nussinov-over-given-pairs DP | 5,800/5,800 |
| order-0 size vs ViennaRNA `vrna_db_pk_remove` (MEA) | equal 5,177; MEA smaller 623 (e.g. `((.)(.))..` → `(...(.))..` drops a pair); never larger |
| every layer nested; DBL string = order families | 5,800/5,800 |

Fixtures (RNA.db_from_ptable): `([)]`; `([{)]}`; biotite `(([))]`; kissing hairpins `((..[[.)).((]].....)).`; 4 families `([[{).].(<}.])>`; larger 3' helix `(.[[[.).]]].` (orders `[1,0,0,0]`, DBL `[.(((.].))).`); 30 mutually crossing pairs use all 30 families, 31 → ViennaRNA leaves positions 30 and 61 unpaired.

## References

1. Antczak M, Popenda M, Zok T, Zurkowski M, Adamiak RW, Szachniuk M (2018). New algorithms to represent complex pseudoknotted RNA structures in dot-bracket notation. *Bioinformatics* 34(8):1304–1312. https://academic.oup.com/bioinformatics/article/34/8/1304/4721780
2. Smit S, Rother K, Heringa J, Knight R (2008). From knotted to nested RNA structures: a variety of computational methods for pseudoknot removal. *RNA* 14(3):410–416. https://rnajournal.cshlp.org/content/14/3/410
3. biotite.structure.pseudoknots — Biotite documentation. https://www.biotite-python.org/latest/apidoc/biotite.structure.pseudoknots.html (accessed 2026-06-14)
4. Pseudoknot — Wikipedia (citing Rivas & Eddy 1999; Antczak et al. 2018). https://en.wikipedia.org/wiki/Pseudoknot (accessed 2026-06-14)

---

## Round 1 A4 — exact minimum layer count (2026-12-03)

- **Sources verified (WebSearch; wikipedia/ncbi blocked).** Garey, Johnson, Miller & Papadimitriou 1980 (SIAM J. Alg. Disc. Meth. 1(2):216): colouring circular-arc/circle graphs is NP-complete when k is part of the input; 2-colourability is the polynomial bipartite test. Unger 1988 ("On the k-colouring of circle-graphs", STACS 88, LNCS 294, Springer): k-colouring circle graphs is NP-complete for every fixed k >= 4. Unger 1992 (STACS 92 "The complexity of colouring circle graphs") claimed a polynomial 3-colouring algorithm, but "On 3-Coloring Circle Graphs" (GD 2023 / JGAA, Bachmann et al.) publishes a counterexample to its step (1) and treats 3-colouring as open. Hence the only sourced polynomial paths are 0/1 layers (no crossing) and 2 layers (bipartite); k = 3 and above use the exact search.
- **Implementation.** `MinimumPseudoknotLayers` / `AssignMinimumPseudoknotLayers` (`RnaSecondaryStructure.PseudoknotLayers.cs`): crossing graph with bitset adjacency, connected components, bipartite fast path, otherwise DSATUR upper bound + greedy clique lower bound + exact k-colouring decision (forward-checking domains, MRV, clique pre-coloured, fresh-colour symmetry breaking) for k = lower..upper-1. Exponential worst case; random dense chord sets of 200-300 pairs with a clique/chromatic gap can take minutes (observed on 10 random sets (two each of 30/60/120/200/300 pairs): 7 solved in < 50 ms, the three 200/300-pair sets with a clique/chromatic gap exceeded 20 s; random 60-pair sets x10 and the 2,000-set oracle run (<= 28 pairs) took < 1 s in total), typical RNA structures are instant. `AssignPseudoknotOrders` is unchanged.
- **Oracle.** python-sat (Glucose4) exact k-colouring of the networkx crossing graph on 2,000 random pair sets (2-28 pairs, either orientation): C# minimum = oracle 2,000/2,000; layer assignment valid (no crossing inside a layer, uses exactly k layers) 2,000/2,000; layer count <= `AssignPseudoknotOrders` count always, iterated maximum uses more layers on 522/2,000. Independent in-test brute force over all colour assignments (n <= 9): 400/400. F21 counterexample: 3 (orders 4).

## Change History

- **2026-06-14**: Initial documentation.
- **2026-11-25**: B12 review — pseudoknot orders (biotite/Smit) and ViennaRNA `vrna_db_from_ptable` renderer implemented; oracle cross-check above; invalid-input contracts.
- **2026-12-03**: Round 1 A4 — exact minimum pseudoknot layers (`MinimumPseudoknotLayers`), MCP `minimumLayers`.
