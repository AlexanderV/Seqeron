# Evidence Artifact: COMPGEN-REVERSAL-001

**Test Unit ID:** COMPGEN-REVERSAL-001
**Algorithm:** Reversal Distance (exact: signed Hannenhalli–Pevzner; unsigned branch and bound)
**Date Collected:** 2026-06-14

---

## Online Sources

### Bafna V, Pevzner PA (1998). Sorting by Transpositions. SIAM J. Discrete Math. 11(2):224–240.

**URL:** https://www.ic.unicamp.br/~meidanis/courses/mo640/2008s2/textos/Bafna-Pevzner-1998.pdf
**Accessed:** 2026-06-14
**Retrieved by:** WebSearch "Bafna Pevzner sorting by reversals breakpoint distance lower bound" → fetched the PDF (binary), then extracted text with `pdftotext`.
**Authority rank:** 1 (peer-reviewed paper)

**Key Extracted Points:**

1. **Breakpoint definition (verbatim, §2):** "For all 0 ≤ i ≤ n, the pair (π_i, π_{i+1}) is a breakpoint if π_{i+1} ≠ π_i + 1." The permutation is considered extended.
2. **Identity has zero breakpoints (verbatim):** "Observe that the identity permutation is the only permutation with 0 breakpoints, and therefore, sorting a permutation corresponds to decreasing the number of breakpoints."
3. **Operation/breakpoint lower bound principle (verbatim, for transpositions):** "a transposition can decrease the number of breakpoints by at most 3, implying a trivial lower bound of d(π) ≥ #breakpoints / 3." The same construction yields the reversal bound d(π) ≥ #breakpoints / 2 (a reversal cuts two adjacencies — see Hunter Lecture 16 below).
4. **b(π) notation:** the number of breakpoints of π; sorting reduces b(π) to 0.

---

### Hunter College CS, Computational Biology — Lecture 16: Genome rearrangements, sorting by reversals.

**URL:** https://www.cs.hunter.cuny.edu/~saad/courses/compbio/lectures/lecture16.pdf
**Accessed:** 2026-06-14
**Retrieved by:** WebSearch "sorting by reversals breakpoint at most 2 lower bound lecture notes" → fetched the PDF (binary), then extracted text with `pdftotext`.
**Authority rank:** 2 (course material from established curriculum, restating primary results of Bafna–Pevzner / Hannenhalli–Pevzner)

**Key Extracted Points:**

1. **Extended permutation (verbatim):** "We define the extended version of α as the following signed permutation: (α(0), α(1), …, α(n), α(n+1)) = (0, α(1), …, α(n), n+1)."
2. **Breakpoint definition (verbatim, signed):** "If (x, y) appear in (extended) α but neither (x, y) nor (−y, −x) appear in (extended) β, then (x, y) is a breakpoint of α with respect to β."
3. **Worked example (verbatim, exact numbers):** "α = (−2, −3, +1, +6, −5, −4) and β = (+1, +2, +3, +4, +5, +6). Then the extended versions … are (0, −2, −3, +1, +6, −5, −4, +7) … The breakpoints of α with respect to β are: (0, −2), (−2, −3), (−3, +1), (+1, +6), (+6, −5), (−4, +7). Note that (−5, −4) is not a breakpoint since (4, 5) appears in β." → **b(α) = 6** in the signed model.
4. **Reversal removes at most two breakpoints (verbatim):** "a reversal ρ = [i, j] can reduce the number of breakpoints by at most two since it separates between α(i−1) and α(i) and between α(j) and α(j+1) … b(α) − b(αρ) ≤ 2."
5. **Lower bound (verbatim derivation):** "b(α) − b(αρ_1 … ρ_t) ≤ 2t. But b(αρ_1 … ρ_t) = b(β) = 0. Therefore b(α) ≤ 2t. But d(α) ≥ t; therefore, d(α) ≥ b(α)/2. This lower bound is not very tight."
6. **Reversal distance is symmetric (verbatim):** "d_β(α) = d_α(β)"; β can be taken as the identity without loss of generality.

---

### Hübotter J (2020). On Sorting by Reversals (survey). + search-result confirmations.

**URL:** https://jonhue.github.io/min-sbr/paper.pdf
**Accessed:** 2026-06-14
**Retrieved by:** WebSearch "reversal distance breakpoint lower bound signed permutation worked example" and "unsigned permutation breakpoint definition reversal distance lower bound" → URL surfaced; the PDF body was compressed and not text-extractable, but the search-engine summaries (corroborating multiple independent results) confirmed the unsigned statement below.
**Authority rank:** 4 (survey citing primaries; used only to corroborate the unsigned variant, which is also derivable from Bafna–Pevzner §2)

**Key Extracted Points:**

1. **Unsigned breakpoint (verbatim from corroborating search results):** "An unsigned reversal breakpoint exists between a pair of consecutive elements (π_i, π_{i+1}) if |π_{i+1} − π_i| ≠ 1, for 0 ≤ i ≤ n." This is the unsigned specialization of Bafna–Pevzner §2 (drop the +1 direction, use |Δ|).
2. **Unsigned lower bound (verbatim from corroborating search results):** "A reversal can eliminate at most two breakpoints, which implies b(π)/2 ≤ d_r(π)."

---

### Bergeron A, Mixtacki J, Stoye J (2009). The Inversion Distance Problem. In *Mathematics of Evolution and Phylogeny* (course chapter).

**URL:** https://gi.cebitec.uni-bielefeld.de/_media/teaching/2018winter/cg/inversionbergeron.pdf
**Accessed:** 2026-06-14
**Retrieved by:** WebSearch "unsigned permutation breakpoint definition reversal distance lower bound Pevzner" → fetched PDF (binary), extracted text with `pdftotext`.
**Authority rank:** 1 (textbook chapter)

**Key Extracted Points:**

1. **Adjacency vs breakpoint (verbatim):** "P1 has two adjacencies, −2 · −1 and 6 · 7. All other points of P1 are breakpoints." (Confirms: consecutive elements that are NOT a consecutive pair form a breakpoint; the rest are adjacencies.)
2. **Breakpoint graph attribution (verbatim):** "Bafna and Pevzner [2] extended the breakpoint graph to signed [permutations]. The most common version of the breakpoint graph is based on an unsigned [permutation]."

---

## Documented Corner Cases and Failure Modes

### From Bafna & Pevzner (1998)

1. **Identity permutation:** the only permutation with 0 breakpoints ⇒ distance 0.
2. **Lower bound is not exact:** "a permutation with few breakpoints may be more distant from the identity permutation than one with more breakpoints" — the breakpoint bound is a *lower bound*, not the true reversal distance.

### From Hunter Lecture 16

1. **A reversal that removes two breakpoints need not make progress:** "a reversal ρ that decreases the number of breakpoints by two is not necessarily one that makes progress" — confirms the bound is loose; exact distance needs the cycle/hurdle refinement (Hannenhalli–Pevzner).

---

## Revision 2026-12-23: exact distance

The 2026-06-14 sections above support the breakpoint lower bound, which is no longer what the method returns
(`CalculateReversalDistanceLowerBound` keeps it). Sources opened for the exact distance:

- Bergeron, Mixtacki & Stoye, "The inversion distance problem" (reference 4 below; full text): elementary
  intervals and cycles, components (Definition 10.10, Algorithm 2), tree T_P, Theorem 10.24 `d = n − c + t`
  (their permutation runs 0…n), Theorem 10.25 (value of t), worked values d(P1) = 5 and d(P2) = 16 − 6 + 3 = 13;
  "the signed version ... is polynomial", unsigned NP-hard (Caprara 1997).
- GRIMM 2.01 source (Tesler; https://mathweb.ucsd.edu/~gptesler/grimm/DIST/GRIMM-2.01.tar.gz), `unsigned.c`:
  unsigned distance by sign assignment, strips of three or more canonically signed (Hannenhalli & Pevzner 1996,
  "To cut … or not to cut"). Used as a reference program only; no code copied (GPL v2).

### Test datasets (reference values)

| Input (target = identity) | Model | d | Reference |
|---|---|---|---|
| [2,3,1,6,5,4] | unsigned | 3 (bound 2) | GRIMM `-L -u`; breadth-first search |
| Gollan γ12 = [3,1,5,2,7,4,9,6,11,8,12,10] | unsigned | 11 = n − 1 | GRIMM `data/gollan12.txt` |
| [−2,−3,1,6,−5,−4] | signed | 4 | GRIMM `-L` |
| [−2,−1,4,3,5,−8,6,7] | signed | 5 | chapter §10.2; GRIMM |
| [−3,1,2,4,6,5,7,−15,−13,−14,−12,−10,−11,−9,8] | signed | 13 | chapter Theorem 10.25; GRIMM |
| [2,1] | signed | 3 | breadth-first search; GRIMM |
| [17,19,18,20,21,1,3,5,4,6,2,7,8,9,11,13,12,14,10,15,16] | signed | 16 | Hannenhalli–Pevzner fortress (c = 10, h = 3, all super); GRIMM says 15 and fails to build a scenario |

### Cross-checks

Breadth-first search over all reversals: signed n ≤ 7 all and n = 8 sampled; unsigned n ≤ 9 all and n = 10
sampled: no difference. Hurdle/fortress definitions (independent script) on 20,000 signed orders: no difference.
GRIMM 2.01: unsigned 900 orders (n = 11–20) no difference; signed differences only on fortresses.

## References

1. Bafna V, Pevzner PA (1998). Sorting by Transpositions. *SIAM Journal on Discrete Mathematics* 11(2):224–240. https://www.ic.unicamp.br/~meidanis/courses/mo640/2008s2/textos/Bafna-Pevzner-1998.pdf
2. Hunter College Computational Biology — Lecture 16: Genome rearrangements, sorting by reversals. https://www.cs.hunter.cuny.edu/~saad/courses/compbio/lectures/lecture16.pdf
3. Hübotter J (2020). On Sorting by Reversals. https://jonhue.github.io/min-sbr/paper.pdf
4. Bergeron A, Mixtacki J, Stoye J (2009). The Inversion Distance Problem. https://gi.cebitec.uni-bielefeld.de/_media/teaching/2018winter/cg/inversionbergeron.pdf

---

## Change History

- **2026-06-14**: Initial documentation.
- **2026-12-23**: Exact signed and unsigned distance (review B18, F31).

---

## Revision 2026-12-25: circular genomes and signed sorting scenarios

**Sources opened:** Bergeron, Mixtacki & Stoye, "The inversion distance problem" (URL above, full text): Theorem
10.21 (an oriented elementary inversion of maximal score creates no unoriented component), Propositions 10.17–10.19
(cutting and merging components), Definition 10.23 and Theorems 10.24–10.25 with their constructive proofs (optimal
cover). GRIMM 2.01 `-C` (black box). Meidanis, Walter & Dias 2000 (circular = linear after fixing a gene) was not
opened; the reduction was confirmed numerically.

**Reference comparisons:** breadth-first search over all reversals on circles modulo rotation and reflection
(signed n ≤ 8: 10,321,920 orders at n = 8; unsigned n ≤ 9): 0 differences. Breadth-first search on linear signed
orders n ≤ 8: 0 differences, with every scenario replayed (length = distance, each step lowers it by one). GRIMM
2.01 `-C`: 3,000 signed (n = 8–80) and 900 unsigned (n = 11–18) orders, 0 differences.

---

## Revision 2026-12-25: cycle bound and unsigned sorting scenarios

**Source opened:** Caprara, Lancia & Ng, "Sorting permutations by reversals through branch-and-price", INFORMS J.
Comput. 13(3), 2001, https://users.dimi.uniud.it/~giuseppe.lancia/drawings/IJOC_bpsbr_copia.pdf (full text read
with `pdftotext`): breakpoint graph and `d ≥ b − c` (Theorem 1), LP (1)–(4) over alternating cycles, B&P over the
signs of the singletons (Figure 3), surrogate-cycle LP (5)–(7) / (9) with the same value (Theorems 3, 4), pricing
as a lightest directed cycle (Theorem 5), worst case against the LP over true cycles 3/4 with the family
π = (3m 3m−3 … 3 1 2 4 5 … 3m−2 3m−1), value m/2 (Theorem 7). The DIMACS 1999 paper was not opened.

**Implemented:** LP (5)–(7) (the published bound of the 2001 paper), pricing by shortest paths (the duals of the
inequality form are non-negative). Not implemented: the diving and greedy heuristics (they only find upper bounds).
The unsigned scenario sorts the optimal signing with the signed method.

**Reference comparisons:** scipy `linprog` over all surrogate cycles (3,922 random orders, n = 3–14): equal
values; brute-force maximum cycle number (2,980 orders, n ≤ 11): floor of the value equal. Breadth-first search
(unsigned, linear and circular, all orders n ≤ 9): distances equal, scenarios of exactly that length replayed to
the target, root bound never above the distance. Previous solver (no cycle bound) on 6,000 orders with n = 10–40:
identical distances. GRIMM was not used for this revision.
