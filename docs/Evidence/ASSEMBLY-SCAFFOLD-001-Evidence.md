# Evidence Artifact: ASSEMBLY-SCAFFOLD-001

**Test Unit ID:** ASSEMBLY-SCAFFOLD-001
**Algorithm:** Scaffolding (joining ordered contigs into scaffolds with N-gaps)
**Date Collected:** 2026-06-13

---

## Online Sources

### Jackman et al., ABySS 2.0 — "Scaffolding a genome sequence assembly using ABySS"

**URL:** http://sjackman.ca/abyss-scaffold-paper/
**Accessed:** 2026-06-13 (retrieved via WebFetch of the paper page)
**Authority rank:** 1 (peer-reviewed; ABySS 2.0 published in Genome Research 2017, 27:768–777)

**Key Extracted Points:**

1. **Scaffold construction:** Verbatim — "The sequences of the vertices in a path are concatenated, interspersed with gaps represented by a run of the character N, whose length corresponds to the estimate of the distance between those two contigs." This defines the canonical scaffold = concatenation of ordered contigs separated by runs of `N`.
2. **Gap length = distance estimate:** The number of `N` characters between two contigs equals the estimated distance between them.
3. **Distance estimation:** Verbatim — "A maximum likelihood estimator is used to estimate the distance between the two contigs from the alignments of the paired reads to the contigs." (The estimator is upstream; this unit consumes a supplied gap estimate.)
4. **Negative estimate = overlap:** Verbatim — "It is possible that the distance estimate is negative, indicating that the two contigs should in fact overlap. If such an overlap is indeed found in the contig overlap graph, the two contigs are merged." (When overlap cannot be resolved, no positive run of `N` corresponds to a negative estimate.)

### NCBI AGP Specification v2.1 — gap representation in scaffolds

**URL:** https://www.ncbi.nlm.nih.gov/assembly/agp/AGP_Specification/
**Accessed:** 2026-06-13 (retrieved via WebFetch)
**Authority rank:** 2 (official NCBI/INSDC file-format specification)

**Key Extracted Points:**

1. **Gap component type:** Gaps are represented with component type `N` (gap with specified size) or `U` (gap of unknown size).
2. **Gap length must be positive:** Verbatim — "Gap lengths must be positive. Negative gaps and gap lines with zero length are not valid."
3. **Unknown / negative gap default:** Verbatim — "For negative gaps, or gaps of unknown size, use U as the component_type and 100 as the gap size, since 100 is the GenBank/EMBL/DDBJ standard for gaps of unknown size." This fixes the placeholder gap length at **100** when the estimate is non-positive.

### Sahlin et al. (2012) — "Improved gap size estimation for scaffolding algorithms"

**URL:** https://academic.oup.com/bioinformatics/article/28/17/2215/246308
**Accessed:** 2026-06-13 (retrieved via WebFetch)
**Authority rank:** 1 (peer-reviewed, Bioinformatics 28(17):2215–2222)

**Key Extracted Points:**

1. **Gap definition:** Verbatim — "The (unknown) distance between c1 and c2 is given by d." The gap is the unknown distance `d` between two contigs in a scaffold.
2. **Negative gap = overlap, and is common:** Verbatim — "The negative gap case frequently occurs since a de Brujin-based assembler splits its contigs at a given node in the de Bruijn graph that leaves an overlap (negative gap) of one k-mer length." Confirms a non-positive gap is a real, expected input class.

### Pop, Kosack & Salzberg (2004) — "Hierarchical Scaffolding With Bambus" (via Wikipedia primary citation)

**URL:** https://en.wikipedia.org/wiki/Scaffolding_(bioinformatics)
**Accessed:** 2026-06-13 (retrieved via WebFetch; used for the primary citation, not as authority itself) · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 4 (Wikipedia) → primary: Genome Research 14(1):149–159

**Key Extracted Points:**

1. **Scaffolding definition:** "Link together a non-contiguous series of genomic sequences into a scaffold, consisting of sequences separated by gaps of known length." Scaffolding orders and orients contigs.
2. **Greedy linkage:** Bambus "joins together contigs with the most links first" — the canonical greedy scaffolder follows the strongest links; here links are supplied pre-ordered.

---

### B10 review (2026-11-25) — sources opened and reference numbers

**Huson, Reinert & Myers (2002), "The greedy path-merging algorithm for contig scaffolding", J. ACM 49(5):603–615.**
PDF opened in full: https://publications.mpi-cbg.de/Huson_2002_6349.pdf (rank 1).
- §2.1: each contig gives two nodes (its ends) joined by a contig edge; a mate-edge joins ends of two
  contigs and "induces a relative orientation and approximate distance"; "l(e) may be negative, which
  indicates that the two contigs should overlap by approximately −l(e) base pairs". Weight = evidence (§2, §2.2).
- Algorithm 5.1: "Select all contig edges. for each mate-edge e in descending order of weight: … if P1 ≠ P2
  and we can merge P1 and P2 …"; invariant "every node is adjacent to at most two selected edges";
  merging that interleaves paths ("zipper", Algorithm 5.2) and the happy/unhappy test need σ(e).

**ABySS `MergePaths/MergeContigs.cpp`** (raw.githubusercontent.com/bcgsc/abyss/master, read): `mergeContigs`
asserts d < 0, overlap = −d, takes the last −d bases of the merged sequence and the first −d bases of the
next contig, `createConsensus` (equal ignoring case; N yields to the other base; IUPAC subset → OR; else
fail); on success collapses the overlap; else a gapped `alignOverlap`, else appends `'n'` + contig.

**SSPACE-Basic** (raw.githubusercontent.com/nsoranzo/sspace_basic/master, `SSPACE_Basic.pl`
`mergeContigs`, `bin/PairingAndScaffolding.pl` `computeLayout`, read): `reverseComplement($seq) if
($orient eq "r")`; negative estimate → overlap search (≥ −n 15) and merge, otherwise a single `n`;
positive → `"N" x distance`; ratio rule `-a 0.7` between the two best links, `-k 5` minimum links;
"Reverse all contigs if the whole scaffold is a reverse complement".

**Python oracle** (independent; Biopython 1.8x `Seq.reverse_complement`). Rule: links sorted by
descending weight (stable); link (c1,o1)→(c2,o2) joins end exit(c1) = 3′ if `+` else 5′ and entry(c2)
= 5′ if `+` else 3′; selected iff both ends free and c1, c2 on different paths; each path read from a
terminal, keep the reading with more forward contigs (tie: lowest-index contig forward); gaps: d > 0 →
d N; d < 0 and the −d bases (since the last gap) agree (case-insensitive, N wildcard) → collapse;
otherwise 100 N (AGP). Scaffolds ordered by lowest contig index.

| Case | contigs | links (c1,c2,gap[,rev1,rev2,weight]) | Oracle = C# |
|---|---|---|---|
| link into lower index | AA, TT | (1,0,2) | `TTNNAA` (old code: `AA`,`TT` — link lost) |
| predecessor of contig 0 | AA, CC, GG | (2,0,1),(0,1,1) | `GGNAANCC` (old: `AANCC`,`GG`) |
| second successor of a joined end | AA, CC, GG | (1,0,1),(1,2,1) | `CCNAA`, `GG` (old: `AA`,`CCNGG`) |
| heavier wins | AAAA, CCCC, GGGG | (0,1,2,w1),(0,2,3,w5) | `AAAANNNGGGG`, `CCCC` |
| cycle | AA, CC, GG | (2,0,1),(0,1,1),(1,2,1) | `GGNAANCC` |
| orientation 0+ 1- | AACG, TTGC | (0,1,3,F,T) | `AACGNNNGCAA` |
| orientation 0- 1+ | AACG, TTGC | (0,1,3,T,F) | `GCAANNNAACG` |
| orientation 0- 1- | AACG, TTGC | (0,1,3,T,T) | `TTGCNNNAACG` |
| oriented chain | ACCA, GGTT, CATG | (0,1,2,F,T),(1,2,4,T,F) | `ACCANNAACCNNNNCATG` |
| inconsistent orientation | ACCA, GGTT, CATG | (0,1,2,F,T),(1,2,4,F,F) | `ACCANNAACC`, `CATG` |
| overlap agrees | ACGTAC, TACGGA | (0,1,−3) | `ACGTACGGA` |
| overlap with N | ACGTNC, TACGGA | (0,1,−3) | `ACGTACGGA` |
| overlap disagrees | ACGTAC, TTCGGA | (0,1,−3) | `ACGTAC`+100N+`TTCGGA` |
| overlap on RC | GGATCC, TTTGG | (0,1,−2,F,T) | `GGATCCAAA` |
| overlap then gap | AAACG, CGTTT, GGGG | (0,1,−2),(1,2,3) | `AAACGTTTNNNGGGG` |
| singleton ordering | AAA, CCC, GGG | (2,1,4) | `AAA`, `GGGNNNNCCC` |
| MCP example | AAAA, CCCC, GGTT | (0,1,2),(0,2,3,F,T,w4) | `AAAANNNAACC`, `CCCC` |

Differential run: 5000 random cases (3000 unconstrained: 1–7 contigs over ACGT/N incl. empty, up to 3n
links with out-of-range/self indices, gaps in {0, −6..−1, 1..9}, random orientations, weights 1–4;
2000 genome-derived: 2–6 overlapping pieces, random RC and shuffling, gaps −o / mismatched −o / 0..5)
— C# `Scaffold` = oracle in **5000/5000** (600 cases fully collapse into one gap-free scaffold).
Oracle (verbatim):

<details><summary>scaffold_oracle.py</summary>

```python
"""Independent oracle for ASSEMBLY-SCAFFOLD-001.
Greedy (Huson, Reinert & Myers 2002, Alg. 5.1, end-to-end merges; Bambus 'most links first'):
mate-edges in descending weight (stable on input order); an edge joins two contig END nodes;
accepted iff both end nodes still have no selected mate-edge and they lie in different selected
paths. Paths are reverse-complemented with Biopython. Negative distance d: ABySS MergeContigs
(the -d bases of the tail must agree, N matching anything) -> collapse; otherwise AGP 'U' 100.
"""
from Bio.Seq import Seq

UNKNOWN = 100

def rc(s): return str(Seq(s).reverse_complement())

def scaffold(contigs, links, gap='N'):
    n = len(contigs)
    # link = (c1, c2, gap, rev1, rev2, weight)
    L = [l if len(l) == 6 else (l[0], l[1], l[2], False, False, 1) for l in links]
    order = sorted(range(len(L)), key=lambda i: -L[i][5])
    partner = {}  # (contig,'L'/'R') -> ((contig,end), gap)
    comp = list(range(n))
    def find(x):
        while comp[x] != x: x = comp[x]
        return x
    for i in order:
        c1, c2, g, r1, r2, w = L[i]
        if not (0 <= c1 < n and 0 <= c2 < n) or c1 == c2: continue
        a = (c1, 'L' if r1 else 'R'); b = (c2, 'R' if r2 else 'L')
        if a in partner or b in partner: continue
        if find(c1) == find(c2): continue
        partner[a] = (b, g); partner[b] = (a, g); comp[find(c1)] = find(c2)
    groups = {}
    for c in range(n): groups.setdefault(find(c), []).append(c)
    out = []
    for members in groups.values():
        # terminal: contig with a free end; walk from it with free end on the left
        def walk(start):
            path = []; c = start
            o = '+' if (c, 'L') not in partner else '-'
            g = None
            while True:
                path.append((c, o, g))
                ex = (c, 'R' if o == '+' else 'L')
                if ex not in partner: break
                (nc, ne), g = partner[ex]
                c, o = nc, ('+' if ne == 'L' else '-')
            return path
        terms = [c for c in members if (c, 'L') not in partner or (c, 'R') not in partner]
        cands = [walk(t) for t in terms]
        lo = min(members)
        def key(p):
            fwd = sum(1 for (_, o, _) in p if o == '+')
            lo_fwd = any(c == lo and o == '+' for (c, o, _) in p)
            return (-fwd, 0 if lo_fwd else 1)
        best = min(cands, key=key)
        s = ''; since = 0
        for (c, o, g) in best:
            seq = contigs[c] if o == '+' else rc(contigs[c])
            if g is None:
                s = seq; since = len(seq); continue
            if g > 0:
                s += gap * g + seq; since = len(seq); continue
            ov = -g if g < 0 else 0
            if g < 0 and ov <= since and ov <= len(seq) and all(
                    x.upper() == y.upper() or x.upper() == 'N' or y.upper() == 'N'
                    for x, y in zip(s[len(s)-ov:], seq[:ov])):
                tail = s[len(s)-ov:]
                merged = ''.join(y if x.upper() == 'N' else x for x, y in zip(tail, seq[:ov]))
                s = s[:len(s)-ov] + merged + seq[ov:]; since = since - ov + len(seq)
            else:
                s += gap * UNKNOWN + seq; since = len(seq)
        out.append((lo, s))
    return [s for _, s in sorted(out)]
```
</details>

## Documented Corner Cases and Failure Modes

### From NCBI AGP Specification

1. **Zero-length gap:** Not valid as a gap line; a scaffold gap must have a positive length. A zero estimate therefore cannot map to "0 N"; it falls into the unknown-gap default (100).
2. **Negative gap:** Not valid as a positive run; mapped to the unknown-size default (100 N) unless overlap is resolved.

### From Jackman et al. (2017)

1. **Negative distance estimate:** Indicates contigs should overlap; if overlap is not found/resolved, a positive `N` run does not represent it.

---

## Test Datasets

### Dataset: Constructed scaffold from ordered contigs with a positive gap

**Source:** Jackman et al. (2017) scaffold construction rule (concatenate path contigs interspersed with a run of `N` of length = distance estimate).

| Parameter | Value |
|-----------|-------|
| contigs | `["ACGT", "TTGG", "CCAA"]` |
| links | `[(0,1,3), (1,2,2)]` |
| gapCharacter | `N` (default) |
| Expected scaffold | `ACGT` + `NNN` + `TTGG` + `NN` + `CCAA` = `ACGTNNNTTGGNNCCAA` |
| Expected length | 4 + 3 + 4 + 2 + 4 = 17 |
| Expected scaffold count | 1 |

### Dataset: Non-positive (negative) gap → unknown-gap default

**Source:** NCBI AGP Specification v2.1 (100 = GenBank/EMBL/DDBJ unknown-gap length); Jackman et al. (2017) (negative = overlap, here unresolved).

| Parameter | Value |
|-----------|-------|
| contigs | `["AAAA", "TTTT"]` |
| links | `[(0,1,-5)]` |
| Expected gap run | 100 × `N` |
| Expected scaffold | `AAAA` + (`N`×100) + `TTTT` |
| Expected length | 4 + 100 + 4 = 108 |

---

## Assumptions

1. **ASSUMPTION: Unresolved-overlap placeholder uses the AGP unknown-gap length (100).** Jackman et al. (2017) merge contigs when a negative estimate's overlap is *found*; this unit does not perform overlap resolution, so a non-positive estimate is emitted as a gap of unknown size. The chosen length (100 `N`) is the GenBank/EMBL/DDBJ standard for unknown-size gaps per the NCBI AGP Specification, so the constant itself is source-backed; the decision to fall back to it (rather than resolve the overlap) is the scoping assumption. This does not invent a numeric value.

---

## Recommendations for Test Coverage

1. **MUST Test:** Ordered contigs with positive gaps concatenate into a single scaffold with exact `N` runs (`ACGTNNNTTGGNNCCAA`). — Evidence: Jackman et al. (2017) scaffold construction.
2. **MUST Test:** A positive gap of size *g* emits exactly *g* gap characters; scaffold length = Σ|contig| + Σ gap. — Evidence: Jackman et al. (2017) ("length corresponds to the estimate").
3. **MUST Test:** A non-positive (zero / negative) estimate emits exactly 100 gap characters. — Evidence: NCBI AGP Specification v2.1.
4. **MUST Test:** A custom gap character is used verbatim instead of `N`. — Evidence: gap is "a run of the character N" → parameterized fill character.
5. **MUST Test:** Each contig appears in at most one scaffold; a link to an already-placed contig is skipped. — Evidence: scaffold = a path of distinct contigs (Bambus/ABySS path model).
6. **MUST Test:** Contigs with no links each become their own single-contig scaffold. — Evidence: scaffold is a path; an unlinked contig is a length-1 path.
7. **SHOULD Test:** Out-of-range / self link indices are ignored. — Rationale: malformed link robustness; indices reference contig positions.
8. **SHOULD Test:** Null `contigs` / null `links` throw `ArgumentNullException`. — Rationale: sibling input-validation convention (`MergeContigs`).
9. **COULD Test:** Empty contig list returns an empty result. — Rationale: trivial identity (no contigs → no scaffolds).

---

## References

1. Jackman SD, Vandervalk BP, Mohamadi H, Chu J, Yeo S, Hammond SA, Jahesh G, Khan H, Coombe L, Warren RL, Birol I (2017). ABySS 2.0: resource-efficient assembly of large genomes using a Bloom filter. *Genome Research* 27:768–777. https://genome.cshlp.org/content/27/5/768 (scaffold-construction text retrieved from http://sjackman.ca/abyss-scaffold-paper/)
2. NCBI (National Center for Biotechnology Information). AGP Specification v2.1 — Accessioned Golden Path file format. https://www.ncbi.nlm.nih.gov/assembly/agp/AGP_Specification/
3. Sahlin K, Street N, Lundeberg J, Arvestad L (2012). Improved gap size estimation for scaffolding algorithms. *Bioinformatics* 28(17):2215–2222. https://academic.oup.com/bioinformatics/article/28/17/2215/246308
4. Pop M, Kosack DS, Salzberg SL (2004). Hierarchical Scaffolding With Bambus. *Genome Research* 14(1):149–159. (Primary citation located via https://en.wikipedia.org/wiki/Scaffolding_(bioinformatics))

---

## Change History

- **2026-11-25** (B10 review): greedy path merging (Huson et al. 2002), orientation, weights, overlap
  collapse (ABySS MergeContigs); sources, oracle and reference table added above. The earlier
  "unresolved-overlap placeholder" assumption is narrowed to overlaps that are not confirmed.
- **2026-06-13**: Initial documentation.

## R1-WP1 addendum (2026-11-25): ASCII fold (A15-7)

Sources opened: `docs/Evidence/ASSEMBLY-CONSENSUS-001-Evidence.md` (Biopython 1.85 `dumb_consensus`, EMBOSS `cons`/`merger`, ABySS `createConsensus` already cited), B01 F21 / B02 `Infrastructure/SequenceCase.ToUpperAscii` XML remarks (U+017F must stay invalid; EMBOSS pepstats skips it). Reference numbers: the expected values in `SequenceAssembler_AsciiFold_Tests` are hand-derived from those rules (quality 2/11 vs 3/11 for the merger case; 2/3 vs threshold 0.7 for the consensus case); the refactor itself was checked by a differential test (old vs new, 20,000 random alignments for `GenerateDumbConsensus`; bit-identical outputs).

**R1-WP2 (2026-11-25, A5-6):** `Scaffold` rejects a link index outside [0, contigs.Count) (`ArgumentOutOfRangeException`), a self-link and a null contig (`ArgumentException`) instead of silently dropping/blanking them; no external source prescribes silent dropping (Huson et al. 2002 mate-edges join two distinct contigs), tests updated accordingly (`Scaffold_OutOfRangeLink_Throws`, `Scaffold_SelfLink_Throws`).

## R1-WP4 addendum (2026-11-25): `unknownGapLength` (A5-4a)

AGP v2.1 (already cited): gaps of unknown size use component type `U` with length 100; ABySS (`abyss-scaffold` output) and SSPACE separate contigs of unknown distance by a single `n`/`N`. `Scaffold(..., unknownGapLength = 100)` (both overloads, `SequenceAssembler.DefaultUnknownGapLength`; MCP `scaffold_contigs.unknownGapLength`; < 1 throws). Reference numbers (`scaffold_oracle.py` with `UNKNOWN` = 1 / 7 / 100): contigs `ACGTAC, TTCGGA, GGGCCC`, links `(0,1,0), (1,2,-4)` (zero gap; disagreeing overlap) -> `ACGTAC`+`N`x u +`TTCGGA`+`N`x u+`GGGCCC` for u = 1, 7, 100; `ACGTAC, TTCGGA, CGGATT`, links `(0,1,3), (1,2,-4)` -> `ACGTACNNNTTCGGATT` for every u (collapsed overlap and positive gap unchanged).

Harness: `tools/review/oracles/B10/wp4_oracle.py OUT.json 1500 SEED` writes cases with the expected values; a small console project (project references to Seqeron.Genomics.Alignment/Chromosome, scratch only) runs the C# side on the same JSON and `compare_wp4.py` compares. Seeds 20261125, 7, 8, 9, 10, 11, 12 (~7125 cases each: 1500 DBG, 375 CORRECT, 1500 STATS/GAPS, 1500 auN/auNG, 1500 BWA trim, 750 scaffold): all identical.

## R1-WP11 addendum (2026-12-03): gap-size estimators (A5-5)

### Sources opened
- Huson, Reinert & Myers 2002, J. ACM 49:603-615, PDF https://publications.mpi-cbg.de/Huson_2002_6349.pdf (read, §2.1-2.2): mate-edge length `l(e) := m - (l(Bi) - p1(f)) - p1(g)` with p1 = positions 1..l(B) of the 5' end (Fig. 2); bundling: "greedily choosing a median-length mate-edge e in M, then determining all mate-edges e' in M whose length l(e') is within 3 sigma(e) of l(e), and then, finally, bundling all of these with e. We repeat this construction on the remaining edges"; bundle `l(e) := p/q`, `sigma(e) := 1/sqrt(q)`, `p := sum l(ei)/sigma(ei)^2`, `q := sum 1/sigma(ei)^2`, `w(e) := sum w(ei)`. (This paper has no truncation-aware mean estimator; the truncation model is Sahlin's.)
- Sahlin et al. 2012, Bioinformatics 28:2215: the full text (OUP, PMC, Europe PMC) could not be fetched (Cloudflare 403 / not in PMC); the model was reconstructed from the authors' own implementation, which is what the paper's estimator is distributed as: BESST 2.2.8 sdist (PyPI) `BESST/CreateGraph.py` (`GiveScoreOnEdges`: `data_observation = (n*mean_ins - sum(obs))/n` = naive gap, ML only `if 2*std_dev_ins_size < len1 and 2*std_dev_ins_size < len2`; `PosDirCalculatorPE`: obs = distance from the read's outer end to the contig end facing the gap) and mathstats 0.2.6.5 `normaldist/truncatedskewed/param_est.py` (`GapEstimator`, `funcDGeneral`, `CalcMLvaluesOfdGeneral`: bisection on `func_of_d(d) = d + A(d) sigma^2 > naive_gap` in `[int(-c1-c2) + int(max(mean-2 sigma, 2 r)), int(mean + 2 sigma - 2 r)]` to 0.1). Files were read, not executed (GPL-3; the C# code is an independent derivation). The paper's abstract (WebSearch): "a model for the distribution of reads that span a gap and derive the maximum likelihood equation for the gap length".
- Derivation (checked against the code): X = o1 + o2 + d ~ N(mu, sigma^2); o has density N(o+d) w(o)/G(d), w(o) = #{(o1,o2): r<=o1<=c1, r<=o2<=c2, o1+o2=o}, i.e. piecewise linear with knots 2r-1, cmin+r, cmax+r, cmin+cmax+1 (matches the erf terms of `funcDGeneral`: plateau factor `c_min - r + 1`). `dlogL/dd = 0` <=> `mu - mean(o) = d + sigma^2 G'(d)/G(d)`; `G'(d) = -[Phi(b+d)-Phi(a+d)] + [Phi(e+d)-Phi(c+d)]`.

### Oracle (`tools/review/oracles/B10/gap_estimator_oracle.py`, `python3 -I`)
`score_root` (scipy `integrate.quad` of G, G' + `brentq` in GapEst's bracket), `besst_ml` (literal transcription of `funcDGeneral`/`CalcMLvaluesOfdGeneral`), `huson_bundle`. 6 seeds x 500 random cases (mu 200-3000, sigma 5-15 %, r 36-150, contigs 2 sigma..6000, mean(o) random): `besst_ml` vs `score_root` max 0.049 bp on ~2750 in-bracket cases (BESST stops at 0.1); C# `EstimateGapSize` (closed-form G, G', bisection to 1e-9, `StatisticsHelper.NormalCDFAccurate`) vs BESST <= 0.11 and vs the exact root <= 1e-3 on all 3000 cases (the 250 cases whose root is outside the bracket agree with BESST's bracket end). The existing `StatisticsHelper.Erf` (A&S 7.1.26, 1.5e-7) gave deviations up to 0.1 bp from the exact root, hence the new additive `ErfAccurate` (series A&S 7.1.6, 1e-16). Hand values: mu 1000, sigma 100, r 100, contigs 1e5, d 300: G = mu - d - 199, G' = -1 => mean(o) = 719.96008 (naive 280.04); bundling {100,105,200 (s10), 98 (s20,w2)} -> (102, 6.6667, 4), (200, 10, 1).

### Not implemented (declared)

**[Status (R16-WP1): the pieces named below that carry an F-number (F320, F321, F330) are implemented; the list is the R1-WP11 state.]**

GapEst's variance of the estimate (`stddev_given_d`, implemented in R2-WP7, F320), BESST's log-normal insert-size estimator (implemented in R2-WP7, F321; BESST's log-normal *gap* estimator landed in F330), per-pair coordinate handling from alignments (the caller supplies o = o1 + o2), (interleaving and transitive reduction were added in R1-WP15, see below). `Scaffold` keeps its input contract (a finished integer `gapSize` per link); `MateEdge.ToScaffoldLink` bridges bundles to links.

## R1-WP15 addendum (2026-12-03): interleaving merge (A5-1) and transitive reduction (A5-3)

### Sources opened
Huson, Reinert & Myers 2002, J. ACM 49:603-615, PDF https://publications.mpi-cbg.de/Huson_2002_6349.pdf (fetched with a neutral User-Agent, `pdftotext`, read in full §2.3-§6). Verbatim points used:
- §2.3: transitive reduction of long mate-edges: alternating path P = (m1, b1, ..., mk) from v to w beginning and ending with a mate-edge; `l(P) = sum l(mi) + sum l(bi)`, `sigma(P) = sqrt(sum sigma(mi)^2)`; e is reduced onto P if `|l(e) - l(P)| <= C * max{sigma(e), sigma(P)}`, C typically 3; "removing e from the graph and incrementing the weight of every mate-edge mi in P by w(e)"; "branch-and-bound enumeration of all reduction paths containing up to 5 mate-edges", restricted to biconnected components (pure pruning). Order of edges / choice among several paths: not specified (here: longest edge first, first path in depth-first order).
- §3: e is happy w.r.t. ordering phi if (a) `phi(v') <= phi(v)` and `|phi(w) - phi(v) - m(e)| <= 3 sigma(e)` and `phi(w) <= phi(w')`, or (b) the mirror image; else unhappy.
- §5: phi_C along a chain (contig edge lengths, mate-edge lengths); H(C)/U(C) = total weight of happy/unhappy mate-edges with both nodes incident to C; Algorithm 5.1: for each mate-edge e in descending weight, P1 != P2 and merge possible (Alg. 5.2) and `H(P) - (H(P1)+H(P2)) >= U(P) - (U(P1)+U(P2))` -> replace. Algorithm 5.2 / Fig. 3: P1 is "zippered" into P2 to the right then to the left; edges inferred along the way; fails "if the positioning of the active contig implies that it must overlap with some contig in P2 by a significant amount, but no such alignment (of sufficiently high quality) exists". The paper gives no numeric definition of "significant"/"sufficiently high quality" -> sequence-confirmed adjacent overlaps (same agreement rule as the existing overlap collapse) are used; Section 6 (combinatorial constraints for ambiguous placement) not implemented (placement is determined by the guide's distance).
Not reproducible from the paper: its figures carry no numbers, so hand examples below are derived from the definitions.

### Oracle (`tools/review/oracles/B10/scaffold_zipper_oracle.py`)
Independent port (selected paths as absolute-coordinate lists, free-end test by position; the C# keeps end-node partner arrays). Differential run C# `Scaffold(..., transitiveReduction)` and `TransitiveReduceLinks` vs oracle on random link sets (genome-derived contigs with overlaps/RC, 70 % true-geometry links with noise +-3, rest random gaps incl. int.MinValue, sigma in {0, 0.5, 1, 2, 5}, weights 1-4, reduction flag random): 4 x 5000 cases (seeds 2026, 7, 11, 2026 again after the final rule), scaffolds identical 20000/20000 and reduced link lists identical 20000/20000; the sigma changes the scaffold in 2228/5000 cases of seed 7 (so the zipper path is exercised) and ~1250/3000 cases reduce at least one edge. One oracle bug found and fixed on the way (end-to-end join measured from the path's maximal extent instead of the end of contig a; differs only for non-monotone layouts).
Hand cases (A,B,C = 10 x A/C/G): `(0,2,30,w5)`+`(0,1,5,w3,sigma1)` -> `A N5 B N15 C` (zipper; gap 30-5-10 = 15); without sigma `[A N30 C, B]`; add two B->C links (40, 50, w2, sigma1): unhappy 4 > happy 3 -> rejected `[A N30 C, B]`; `(0,2,12,w5)`+`(0,1,5,w3,sigma1)`: B (15..25) overlaps C (22..32) without agreement -> rejected, with B tail = C head (`CCCCCCCGGG`) -> `A N5 CCCCCCCGGGGGGGGGG`; reduction: `0->1 5, 1->2 5, 0->2 20` (contig 1 length 10): 5+10+5 = 20 -> removed, weights +w; `0->2 40` kept; sigma(e)=1, sigma(P)=sqrt(50): `|36-30| <= 3*7.07` removed.

### Decisions
- The happy/unhappy gain test is part of Algorithm 5.1 itself, so it applies to every sigma > 0 guide; sigma = 0 links never take part (no behaviour change without sigma; flag off by default).
- A guide implying more overlap than either contig is rejected (cannot be laid out); found by the fuzz test (int.MinValue gap produced a 2^31-N run).

## R1-WP16 addendum (2026-12-03): SSPACE read-pair links (A5-2)

### Sources actually opened (text, not executed)
- Boetzer M, Henkel CV, Jansen HJ, Butler D, Pirovano W. 2011. Scaffolding pre-assembled contigs using SSPACE. Bioinformatics 27(4):578-579 (abstract-level description: contig pairing from read pairs, `-k` minimum links, `-a` maximum link ratio between the two best contig pairs).
- SSPACE-Basic v2.0 source, `raw.githubusercontent.com/nsoranzo/sspace_basic/master`: `SSPACE_Basic.pl` (options `-k` default 5, `-a` default 0.7, `-z` minimum contig length, `-x`; `min_allowed = -(insert_stdev * insert_size)`; `mergeContigs`), `bin/PairingAndScaffolding.pl` (`pairContigs`, `getDistance`, `StoreResults`, `readBowtieOneThread/MultThread` duplicate filter `count{seq1:seq2}`/`count{revcomp}`, `determineRepeats`, `establishLink`, `estimateLinksPerGap`, `buildScaffolds`, `computeLayout`, `getChain`), `bin/ExtendOrFormatContigs.pl` (`-z`: contigs with length >= z kept).
- Rules read from the loops: pair distance `d = insert - ((len(A) - start(A)) + start(B))` kept iff `d >= min_allowed`; four strand cases (A-> <-B: fA->fB; A-> ->B: fA->rB with B reversed; <-A ->B: fB->fA; <-A <-B: rB->fA), mirror counted; orientation letters swap start/end (`R` for mate 1, `F` for mate 2); `determineRepeats`: partners with links >= k, one orientation per partner contig, `ct < 2`; both partners linked to each other (>= k) -> `establishLink` x2; else repeat iff `ratio2 >= a || ratio1 >= a || first ne second` (ratio1 = `sprintf("%.2f", links2/links1)`, ratio2 = links-per-space ratio, `estimateLinksPerGap`), removal of all links of the end (`>=`), else removal of all but the best; removed pairs deleted in both directions (including `pair{b}{a}`); `computeLayout`: scan stops at the first failing partner, `ratio <= a` keeps the best of two unlinked candidates (`<=`, versus `>=` in `determineRepeats`), linked candidates are both appended; chain gap `m = int(mean)` (truncation).
- Not obtainable / not done: Perl was not executed (sandbox rule: no third-party source execution); transcription is therefore verified against the C# only, plus hand-derived cases.

### Oracle (`tools/review/oracles/B10/sspace_links_oracle.py`)
Line-by-line Python transcription (nodes as the script's `f<n>`/`r<n>` strings and `pair[a][b]` dictionaries; C# uses node ids and sorted arrays). Perl hash order is undefined; ties broken by (contig number, f before r) in both. Generators: random placements (random contigs, strands, four orientations, k 1-4, a in {0, .3, .5, .7, 1}, -z) and genome-simulated pairs (oriented contigs with gaps, FR fragments with N(insert, 10 %), mates on either side). C# harness `BuildScaffoldLinks` vs oracle chains (converted to links): seeds 2026, 7, 99, 12345 x 5000 cases = 20 000/20 000 identical (~28 000 links; branch coverage seed 2026: establishLink 457, repeat removal by ratio1 / ratio2 / best-partner disagreement 73 + 160 + 410 + 201 + 98 + 27 + 49, best-partner kept 478, layout ratio test 467 (keep best 134)). The "two linked candidates in layout" branch is not reached by random data (determineRepeats' `establishLink` removes the competing partner first); it is transcribed 1:1.
Hand cases (insert 300, error 0.25, reads of 50, contigs 1000; oracle agrees): 5 pairs at distance 100 -> link (0,1,100,w5); distances 100,100,100,100,103 (mean 100.6) -> gap 100 (int truncation); 4 pairs -> nothing at k = 5, link at k = 4; distance -80 -> rejected (min -75), kept with error 0.3; A end with partners 1 (10 links, d 50) and 2 (8 links, d 100): 0.8 >= 0.7 -> no links; with 5 links at d 50: 0.5 / density 5/250 over 10/250 = 0.5 -> kept best (10 links), at `-a 0.5` -> repeat (>=); contig 2 of length 60 (6 links at d 150 -> 6/60 = 0.1 > 10/250): best-links != best-density -> repeat; establishLink chain 0 -> 1 (6 links, d 20) -> 2 (7 links, d 60) with a competing 0 -> 2 (6 links) removed.

### Decisions
- API: `ReadPairPlacement` records the placement as `Start` (0-based leftmost) + `Length` + strand (Bowtie/SAM style) instead of the bare `(contig, pos, strand)` of the work-package sketch: SSPACE's distance uses the read's outer end, which needs the length.
- `BuildScaffoldLinks` returns the links of SSPACE's chains (computeLayout) rather than the filtered edge set, because the layout contains the second `-a` test; `Scaffold` reproduces the chains (disjoint paths). `StdDev` stays 0 unless requested (SSPACE uses no sigma; sigma > 0 would route links through Huson's gain test).
- Perl auto-vivification and hash-order ties: not modelled / deterministic tie-break (see Scaffolding.md section 5.7).

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

New wrappers `mate_edge_length` (`MateEdgeLength`) and `transitive_reduce_links` (`TransitiveReduceLinks`) expose the Huson, Reinert & Myers 2002 section 2.1 / 2.3 steps that `scaffold_contigs` / `bundle_mate_edges` already use internally. Asserted values: l(e) = m - (l(B) - p1(f)) - p1(g): 300-(1000-900)-50 = 150, 300-(1000-100)-60 = -660; the transitive reduction of 0->1 (5), 1->2 (5), 0->2 (20, weight 3) with contig lengths 10,10,10 and sigma 1 removes 0->2 (5 + 10 + 5 = 20) and gives weight 4 to the path links.

## R1-WP27b addendum (2026-12-04): end-to-end read pairs to links (A2-6a)

Sources actually opened (text, `raw.githubusercontent.com/nsoranzo/sspace_basic/master`): `SSPACE_Basic.pl` line 820 `bowtie -p $threads -v $gaps -m 1 bowtieoutput/$bowtieout --suppress 6,7 -f $singlereads --quiet --refidx` (unique alignments only: `-m 1` suppresses every read with more than one valid alignment; mismatch-only `-v`), `bin/PairingAndScaffolding.pl` `readBowtieOneThread` (a pair is used only when two consecutive output lines carry the same read name, i.e. both mates mapped; `count{seq1:seq2}` / reverse-complement duplicate filter; `pairContigs` follows).
Implementation: `PlaceReadPairs` + `BuildScaffoldLinksFromPairs` (new `SequenceAssembler.ReadPairs.cs`): each mate is placed on every contig with the Bowtie 2 model of `AlignRead` (one seed index per contig, reused for all mates); unique = exactly one contig with a valid alignment and no second-best alignment on it; both mates required; placements (reference footprint, mate bases on the contig's forward strand) go to `BuildScaffoldLinks` unchanged.
Oracle `tools/review/oracles/B10/readpairs_oracle.py`: independent of the C# (random genome with duplicated 60-mer, contigs cut and randomly reverse-complemented, FR fragments N(m, 0.1 m), 0-6 substitutions per mate, exact duplicate fragments; brute-force Hamming scan of both strands of every contig with <= 4 substitutions = Bowtie 2 `--mp 6`, `--score-min L,-0.6,-0.6` at L = 40 -> floor(24.6) = 24; `-m 1` uniqueness; duplicate filter on `seq1:seq2`; then `sspace_links_oracle.run`). 34 cases embedded (`TestData/Assembly/readpairs_links_oracle.jsonl.gz`, 22 with at least one link; 6 degenerate cuts skipped): C# identical in 34/34.
Decisions: mapper = Bowtie 2 score model, not Bowtie 1 `-v` (documented deviation, same alignment set for a zero-edit `ScoreMin`); `uniqueOnly = false` opt-out (best score, lower contig on ties); placement options overload (`ReadPlacementOptions`) available on the C# API, MCP exposes the default end-to-end model only. Pebble/Rock Band: not implemented (see ASSEMBLY-DBG-001 Evidence addendum).

## R2-WP4 addendum (2026-12-04): Huson §6 combinatorial constraints (A19-15, F291)

Source actually opened: Huson, Reinert & Myers 2002, Bioinformatics 18 Suppl 1:S182 — the cached full text (`huson/h.txt` in the scratchpad), section 6 and the Fig. 4 captions. What §6 defines: when the guiding edge's σ is high and P2's contigs are small it is unclear between which two contigs of P2 the active contig goes; (a)/(b) a mate-edge c between the active contig and a contig of P2 puts it before/after that contig; (c)/(d) "using ordering information of some third path P3": mate-edges c and d connecting to the same third path P3 put it before/after; implementation hint: number the paths (each node labelled with its path), two-colour each path for parity. The figure drawings themselves are not in the extracted text; the captions and prose define the rules and nothing else (no scoring, no tie-break, no window) — those are interpretation (below).
Implementation (`SequenceAssembler.ScaffoldConstraints.cs`, `Scaffold(..., combinatorialConstraints)`): direct constraints (a)/(b) from every unselected link between the active path and P2; third-path constraints (c)/(d): c = active contig a — Y in P3, d = X in P2 — Z in P3, `a<Y, Y<=Z, Z<X => a<X` and `X<Z, Z<=Y, Y<a => X<a`, with the path numbering (union-find root, P3 must differ from P1 and P2) and the parity check (both edges must read P3 in one orientation, else no constraint). Interpretation (documented): the constraints choose among the placements of P1 within the guide's 3 sigma window (the §3 tolerance): maximise satisfied minus violated link weight (third-path pairs: min of both weights), ties to the exact distance, then smaller shift; a placement moved off the exact distance must fit into a gap (>= 1 base between neighbours of different paths). No constraint or sigma = 0 -> the exact distance (no behaviour change; default off).
Oracle `tools/review/oracles/B10/scaffold_huson6_oracle.py` (independent: brute force over every integer shift, explicit Algorithm 5.1 joins, own overlap-agreement test): 400 random link graphs (P2 chain 2-5, P3 chain 2-4, single active contig, 1-5 constraint links in random directions, sigma 6-40) embedded as `TestData/Assembly/scaffold_huson6_oracle.jsonl.gz`; scaffold strings identical in 400/400, and the constraints change the result in 61/400 (without the option the baseline column matches 400/400).
**[Status (R16-WP1): history line of R2-WP4 (F291); later rounds may have closed parts of this list, check the F-entries in B10.md before relying on it.]** Not modelled: reversed contigs in the oracle scenarios (forward-forward links only; the C# parity check is exercised by the unit logic, not by oracle rows), several active contigs zippered one at a time with their own constraint windows (the whole P1 moves rigidly by one shift), propagation of sigma to inferred edges.

## R2-WP7 addendum (2026-12-04): BESST stddev_given_d, library insert-size estimator, ABySS chomp-`n` retry (A19-16, F320-F322)

**Sources actually opened (read as text, nothing built or run; neutral User-Agent):** `mathstats` 0.2.6.5 sdist from files.pythonhosted.org (`mathstats/normaldist/truncatedskewed/param_est.py`: `stddev_given_d`, `mean_given_d`, `a1..a3`, `b1..b3`, `g_d1..g_d3`, `GapEstimator_reinforced`, `tr_sk_std_dev`; `normaldist/normal.py`: `MaxObsDistr`), BESST 2.2.8 sdist (`BESST/libmetrics.py`: `AdjustInsertsizeDist`, `get_metrics`, `getdistr`; `BESST/CreateGraph.py` raw.githubusercontent.com master: `GiveScoreOnEdges` uses `tr_sk_std_dev` as the expected σ of an edge, switches to the log-normal gap estimator when `param.lognormal`), ABySS `MergePaths/MergeContigs.cpp` and `Common/StringUtil.h` (`chomp`) from raw.githubusercontent.com (`bcgsc/abyss` master). The Sahlin et al. 2014 BMC Bioinformatics supplement (`1471-2105-15-281-s1.pdf`) is named in the source docstrings but was not fetched: the variance formula `b/g − (a/g)²` is read from the code, and independently re-derived (moments of X = o + d under `N(μ, σ²)·w/G`).

**(a) `stddev_given_d`** -> `SequenceAssembler.GapObservationStdDev`, `GapEstimate.StdDevGivenGap`. Closed-form centred moments of the three linear pieces of w(o) (u = x − μ: `∫N`, `∫uN`, `∫u²N`, `∫u³N` from Φ/φ), BESST's integration limits (clamp at μ + 5σ) and its 0-for-negative/NaN rule. Oracle `besst_estimators_oracle.py`: literal transcription of `stddev_given_d` (with the source's Decimal fallback for overflow) + scipy `quad` of the piecewise weight, 240 random cases (μ 200..5000, σ 5-20 % of μ, r 36..150, contigs ≥ 2σ, d from −c_min/2 to μ + 2σ − 2r; degenerate draws without normal mass — lower integration limit above μ + 3σ or support ending below μ − 3σ — are excluded): `quad` vs transcription max relative 1.8e-8 on the 218 cases where the source's closed form is numerically intact; in the other 22 the source's un-centred antiderivatives lose precision or overflow (σ/μ small: `exp((μ² + x²)/2σ²)` products of 1e±300) and disagree with quadrature by > 1e-6 — the C# value is checked against quadrature on all 240 (≤ 1e-7 relative) and against the transcription on the 218. Hand: μ 1000, σ 100, r 100, contigs 1e5, d 300 -> 97.98703174800 (quad) / 97.98703174827 (transcription). Example from the GapEst oracle: μ 200, σ 30, r 100, contigs 1917/3688, ML gap −72.789 -> 27.5796.

**(b) `EstimateInsertSize`** (`SequenceAssembler.BesstEstimators.cs`): tail trimming `k = 1.5·MaxObsDistr(n, 0.95)` until stable; contig-length weights `1/max(S_i − (i−1)N_i, 10000)` (≤ 1000 longest contigs; table shift and stale subtraction of the source kept); adjusted mean / population sd / skewness; median; windowed mode (window sizes 1, 6, …, 101, median of the 21 modes); log-normal decision `skew_adj > 0.5 ∧ ln(median) > ln(mode)`, μ = ln(median), σ = √(ln(median) − ln(mode)). Oracle: literal transcription of `get_metrics` / `getdistr` / `MaxObsDistr`, 220 random samples (60-160 normal / log-normal / contaminated inserts, 5-40 contigs; 53 take the log-normal branch): C# matches on retained count, unadjusted mean/sd/skewness (1e-9), adjusted mean/sd (1e-7), skewness (1e-6), median, mode and the decision (all 220). Deviations: BESST exits for ≤ 1000 observations -> `minObservations` (default 1000); a mode of 0 (Python `log(0)` raises) is treated as "not log-normal"; without contigs the weights are 1. Not ported: the BAM parsing and the `-m/-s` shortcut, the contamination estimate (`get_contamination_metrics`), `find_bimodality`.

**(c) chomp-`n` retry** (`Scaffold(…, chompTrailingN = true)`): ABySS `mergeContigs` loop `do { ao = tail(seq, overlap); o = createConsensus(ao, bo); if (!o.empty()) { merge; return } } while (chomp(seq, 'n'))`, then the alignment fallback on the last `ao` (the chomped characters stay removed) and the `n` + contig else-branch (here `unknownGapLength` gap characters). Only lower-case `n` is chomped (`chomp(seq, 'n')`). Oracle `scaffold_chomp_oracle.py` (imports the earlier line-by-line ABySS ports): 240 two-contig joins (trailing 1-4 `n`, upper-case `N`, unrelated, mutated overlap, no trailing n); exact-collapse / unknown-gap rows identical in all, alignment-path rows (16 + 14) agree except the known ABySS heuristic gap-extension differences (≥ 80 % asserted). Hand: AAAACCCCGGGGnn + CCCCGGGGTTTT, overlap 8 -> AAAACCCCGGGGTTTT (without the retry: 100 N gap).

**Remaining (DOABLE, not done here):** BESST's log-normal *gap* estimator `log_normal_param_est.GapEstimator` (consumer of the log-normal parameters of (b)). **[superseded by later entries: `EstimateGapSizeLogNormal` landed in F330]**


## R2-WP8 addendum (2026-12-04): BESST log-normal gap estimator (A19-16 remainder, F330)

**Sources actually opened (read as text, nothing built or run; neutral User-Agent):** `mathstats` 0.2.6.5 sdist (copy fetched in R2-WP7 from files.pythonhosted.org): `mathstats/log_normal_param_est.py` in full (`calc_log_norm`, `calc_g_prim_d`/`g_prim_d`, `calc_gd`/`gd`, `GapEstimator`, `get_d_ML_Newton_Raphson`, `get_d_ML_linear_search`), `mathstats/normaldist/normal.py` (`erf` = `math.erf`); BESST 2.2.8 `BESST/MakeScaffolds.py` (line 426) and `BESST/order_contigs.py` (line 306): `lnpe.GapEstimator(param.lognormal_mean, param.lognormal_sigma, param.read_len, samples, c1_len, c2_len=c2_len)` with the default method "NR", `libmetrics.py` (log-normal parameters, F321).

**Implemented:** `SequenceAssembler.EstimateGapSizeLogNormal(μ, σ, r, c1, c2, observations, method, stepSize)` (+ `InsertSizeEstimate` overload, `LogNormalGapMethod`), `SequenceAssembler.BesstLogNormal.cs`, `FdlibmErf.cs` (fdlibm `erf`, transcribed from the Go port of `s_erf.c`; `StatisticsHelper.ErfAccurate` is 1e-16-accurate but not libm-rounded, which moves the root because g(d) is a ~1e-8 difference of terms ~1e2). Quirks kept (listed in the method remarks and Scaffolding.md 5.5.2). Deviations: the source's `import matplotlib.pyplot` (plot only) is dropped; Python exceptions (ZeroDivisionError, math domain error, OverflowError) become `InvalidOperationException` / `ArgumentOutOfRangeException`; a NaN iterate (endless loop in the source) throws; the source sorts the caller's list in place (a copy here); `StdDevGivenGap` is NaN because mathstats defines no `stddev_given_d` for the log-normal case; `NaiveGap` = e^{μ+σ²/2} − mean(o) is ours (BESST has no naive value on this path).

**Oracle:** `tools/review/oracles/B10/besst_lognormal_oracle.py` (literal transcription of the source; 320 random cases: μ = ln(300..5000), σ 0.05-0.6, r 50-150, contigs 200-2e5, 1-40 observations, 240 NR + 80 linear; 16 raise in Python; cross-check of g against `scipy.integrate.quad` of the trapezoid weight times the log-normal density on 453 (case, d) pairs: ratio 0.9908-1.0000, i.e. the source's integer break points / ½-weights, quirk 1). 25 cases are flagged `stable = false` (1-ulp jitter of `erf` on 3 % of calls, or a 1-ulp change of μ/σ, moves the source's own root by > 1e-6 relative or toggles its zero division) and are only sanity-checked; the fdlibm `erf` of the port differs from CPython `math.erf` by 1 ulp on 574 of 20000 random arguments (platform libm), which is why bit-exactness is not claimed. Hand value: μ = ln 1000, σ 0.2, r 100, contigs 1e5, o = 700, 750, 800, 850, 900 -> NR 238.72506404986152, linear 229.69511117447522.

## R4-WP3 addendum (2026-12-05): `FdlibmErf` moved to `StatisticsHelper.ErfFdlibm` (A21-15, F490)

The Sun fdlibm `s_erf.c` erf used by the BESST log-normal estimator (`LnErf`) now lives next to `StatisticsHelper.Erf`/`ErfAccurate` (additive `ErfFdlibm`; `Alignment/FdlibmErf.cs` deleted, code unchanged). Reference: CPython `math.erf` (C library erf), 25 values (0 .. 7, negatives, 1e-300, 0.84375 and 1.25 branch edges) in `StatisticsHelper_ErfFdlibm_Tests` at 4e-16; oracle `tools/review/oracles/B10/statshelper_erf_fdlibm_oracle.py`. The BESST bit-parity tests (`~Besst`) pass unchanged.


## R4-WP8 addendum (2026-12-05): Huson biconnected pruning (A21-30, F544)

**Sources opened:** Huson, Reinert & Myers 2002, J ACM 49:603, section 2.3 (cached full text, `huson/h.txt`): "A simple branch-and-bound enumeration of all reduction paths containing up to 5 mate-edges works well for our purposes, and is sufficiently fast, if we first compute the set of biconnected components of the graph and then only consider paths that stay within the same component, as two nodes must be in the same component to admit a reduction." Hopcroft & Tarjan 1973, "Algorithm 447: efficient algorithms for graph manipulation", CACM 16:372 (depth-first numbering, low-point test `low(w) >= num(v)`, stack of edges).

**Implementation.** `TransitiveReduceLinks` computes the blocks of the contig-mate-pair graph once (`BiconnectedEdgeBlocks`: iterative Hopcroft-Tarjan on the multigraph whose nodes are contig ends and whose edges are the contig edges and the mate-edges; edges identified by index so parallel edges work, a self-loop gets block -1) and follows a path edge (mate-edge or contig edge) only when it lies in the block of the edge being reduced. The paper's justification is exact: a reduction path P closes a simple cycle with the reduced edge e, and every edge of a simple cycle lies in one block. Hence the pruning cannot change the result - it only cuts the search (the doc states "does not change the result"; the property test checks that). `TransitiveReduceLinksCore(..., biconnectedPruning, out pathExtensions)` exposes the switch and the number of explored path extensions for the tests.

**Oracle** `tools/review/oracles/B10/huson_biconnected_oracle.py` (recursive transcription; blocks cross-checked on every graph against the definition "two edges share a block iff a simple cycle contains both", brute force; the reduction is run with and without the block restriction and the two outputs are asserted equal before a row is written): 400 random link graphs (3-8 contigs, 3-16 links, 75 % true-geometry gaps, sigma in {0, 0.5, 1, 2, 5}, weights 1-4, self-links and reversed ends): reduced lists (links, gaps, orientations, weights) identical to C# on **400/400** with pruning and without it; the reduction removes at least one link in 205 graphs; the pruned search explores fewer path extensions in 162 of 400 graphs and never more; the extension counts are identical to C# in all 400 (`TestData/Assembly/scaffold_huson_biconnected_oracle.jsonl.gz`). A second property test in C# (400 random graphs, seed 20261206) asserts pruned == unpruned. The oracle caught one transcription slip while building: the weight added to the path is `w(e)` at the time of the reduction (it may already have grown), not the input weight.

Differs from the current reduction exactly where the paper's pruning applies = nowhere in the output (proved above and tested); it differs in the search effort only.

## R4-WP7b/d addendum (2026-12-05): Pebble gap jumps and libraries

The `-scaffolding` gap jumps (`shortReadPairs.c` `pushNeighbours` `force_jumps`, `graph.c` `appendGap`), the second / mate-pair (shadow) libraries and the same-strand orientation (manual 4.1.2) of Velvet Pebble are ported (F560-F562); sources, oracle numbers and residuals are in ASSEMBLY-DBG-001-Evidence.md (R4-WP7b/c/d addendum). The contig-level SSPACE scaffolding of this unit is unchanged. Gap length: `max(distance - L/2 - L'/2, 10)` N (manual 4.2.1: gaps below 10 bp are 10 N).


## R4-WP11b (A21-44): the "Not implemented: EM estimators" claim removed

**Sources actually opened (read as text, nothing built or run; neutral User-Agent):** `mathstats` 0.2.6.5 sdist (`mathstats/normaldist/normal.py`, `normaldist/truncatedskewed/param_est.py`, `log_normal_param_est.py`, `generate_data.py`) and the BESST 2.2.8 sdist from files.pythonhosted.org (all `*.py`, `README.md`). A case-insensitive search for `EM`, `expectation maximi[sz]ation`, `mixture`, `gaussian mixture`, `GMM` over the package sources found nothing: GapEst/BESST estimate the gap by maximum likelihood of the observed insert sizes with a numeric root (`funcDGeneral`/`CalcMLvaluesOfdGeneral`, `score_root`) and the library parameters by outlier-trimmed moments / log-normal moments (`libmetrics.py`, `log_normal_param_est.py`), not by an EM iteration. The only "EM" hits in the repository are the INVAR ctDNA estimator (ONCO-MRD-001) and ADMIXTURE (population), unrelated to scaffolding. The sentence therefore named no tool or algorithm of this unit with a source, so it was removed from `Scaffolding.md` (§ Not implemented) rather than implemented; no code or test changes.

## R16-WP7 addendum (A23-4): ABySS 2.3.7 real-binary parity (DistanceEst, abyss-fac, MergeContigs, abyss-scaffold)

**Oracle (real binaries, nothing built or downloaded):** apt `abyss` 2.3.7-2ubuntu3 (`/usr/lib/abyss/DistanceEst`, `abyss-fixmate`, `abyss-scaffold`, `MergeContigs`, `abyss-fac`), apt `bwa` 0.7.17-7 (`mem -S -P`) and `bowtie2` 2.5.2-1 (`--local`) for the alignments, `samtools` 1.19.2. Source read as text only (bcgsc/abyss tag 2.3.7, raw files, neutral User-Agent): `DistanceEst/DistanceEst.cpp`, `DistanceEst/MLE.cpp`, `Common/PMF.h`, `Common/Histogram.h`, `Common/Histogram.cpp`, `Common/SAM.h`, `Common/Estimate.h`, `MergePaths/MergeContigs.cpp`, `Common/ContigNode.h` (`abyss-fac` source is not in the tag's tree under the names tried; its behaviour was fixed by experiments on the binary, below).

**Finding: the port had no ABySS DistanceEst.** `EstimateGapSize` is the GapEst / BESST model (Sahlin et al. 2012, normal insert distribution, closed-form truncation weight), whereas ABySS `DistanceEst` estimates with an *empirical* fragment-size PMF, a triangle-with-flat-top window of the two contig lengths, an integer theta search and a Hann-smoothed log-likelihood (plus `--mean` / `--median`), and clamps/cleans the library histogram. The two models give different gaps on the same pairs, so the docs' repeated "ABySS DistanceEst" mentions had no real-tool check behind them. Implemented as an additive API (`SequenceAssembler.EstimateAbyssDistances`, `FormatAbyssDistances`, `ParseAbyssHistogram`; file `SequenceAssembler.AbyssDistanceEst.cs`); `EstimateGapSize` is unchanged (it is the BESST estimator and keeps its BESST oracles).

**Corpus 1 (`abyss_distanceest_real_oracle.jsonl.gz`, 11 libraries x 8 option sets = 88 real runs):** random genomes cut into 3-6 contigs (gaps -40..250 or mean*0.4, 30% reversed), paired reads (mean/sd 300/20 .. 800/80 forward-reverse and 2500/250 reverse-forward mate pairs, read length 75-150, 0-3% substitutions), mapped by bwa mem (even cases) or bowtie2 --local (odd cases), `abyss-fixmate -h`, `sort -snk3 -k4` as in abyss-pe; option sets `-n 1`, `-s 500 -n 3`, `--mean`, `--median`, `-l 10/25/40`, `-q 0/30/60`, forced `--fr`/`--rf` (the wrong orientation empties the histogram: the original goes on with a NaN PMF and prints only the seed lines, reproduced), `--mind/--maxd`. The C# output equals the real stdout byte for byte on all 88 runs (distance, pairs, sd to one decimal).

**Corpus 2 (`abyss_fac_real_oracle.jsonl.gz`, 60 sets x 10 option sets = 600 real runs):** million-base contigs are stored as `[unit, repeat]` segments; ties at exactly half of the sum, sums above 2^24 (the original evaluates `ceil(p * sum)` in single precision), N / IUPAC / lower-case residues, masked ends, chastity comments. Findings recorded as behaviour (port API `CalculateAbyssContiguity`, additive; `CalculateStats` stays QUAST-based): abyss-fac's N50 is the smallest length whose *ascending* cumulative length reaches ceil(50% of the sum) (`Histogram::n50 = weightedPercentile(0.5)`), so {10, 5, 5} gives N50 5 / L50 3 where QUAST gives 10; L50 counts all sequences >= N50; lengths count only ACGT (either case); `--trim-masked` trims lower-case residues from both ends (hypothesis checked on 1200 random strings); a comment `N:Y:...` is dropped by the default chastity filter; `-s` also decides which sequences enter every statistic but `n`.

**Corpus 3 (`abyss_mergecontigs_real_oracle.jsonl.gz`, 400 real runs):** paths `c0 mN c1 [mN c2]` merged by the real `MergeContigs` (no adjacency file: every edge to the ambiguous node carries distance -(k-1)); k 11-31; the head window of the next contig is exact / substituted (1-2) / IUPAC / N / lower-case / indel / garbage, the previous contig may end in n, nn, nnn, N, Nn; 25% of the contigs are placed reversed; 101 runs end in the "does not match" warning (unknown-size gap `n`). The first comparison, the generic `Scaffold` (collapse of a -d window), matched **83 of 400** (317 differ). Causes found by reading `MergeContigs.cpp` and diffing outputs: (1) the ambiguous node is lower-case `n` for m < k, so `createConsensus` lower-cases every base of the next contig that overlapped it (a negative or zero gap leaves a lower-case run of m bases) while the port emitted upper case; (2) the retry `chomp(seq, 'n')` first eats the ambiguous node's own `n`, i.e. ABySS slides a fixed k-1 window across the node and so tries ever longer real overlaps, whereas the port only chomped `n` of the contig itself on a -d window; (3) `alignOverlap` runs on the k-1 window, not on the -d window; (4) `reverseComplement` keeps the case (the port's Core complement upper-cases, so a reversed contig ending in lower-case `n` changed the merge); (5) the output direction of a path is the direction of its links (the port picked the reading with more forward contigs); (6) a zero gap is a lower-cased k-1 window, not an unknown-size gap. Fix: opt-in `Scaffold(..., abyssKmer: k)` = a literal port of `mergeContigs` / `createConsensus` / `alignOverlap` / `Backtrack` / `isMatch` / `ambiguityOr|And|IsSubset` / `chomp`, with the libstdc++ introsort order of equal scores (the `N` wildcard makes ties common); case-keeping reverse complement; reading direction along the links. Result: **400 / 400 byte-equal** (all k, windows, chomp and alignment fallbacks, reversed contigs, 3-contig chains). Gap mapping: path `mN` <=> link gap d = m - (k-1); positive d = d `N`. The default stays the generic collapse (documented AGP-style output); it is the same as ABySS only when the -d window agrees exactly and the case is ignored.

**abyss-scaffold + MergeContigs pipeline (corpus 1):** `DistanceEst -k -s 2k -n 3` -> `abyss-scaffold -k -s 2k -n 3 --min-gap {50, -(k-2)}` -> `MergeContigs` on the 6 libraries that give edges; real behaviour learned: path N-count = max(d, min-gap) + k - 1 (a gap below `--min-gap` is raised to it, default 50), an edge with d < -(k-1) is dropped, d = 0 prints no N and lower-cases the first k-1 bases of the next contig; the merged scaffolds equal the port's DistanceEst -> links (`.dist` edge u -> v: neighbour sense XOR seed sense, one link per mirror pair, weight = pairs, gap max(d, min-gap)) -> `Scaffold(abyssKmer: k)` after upper-casing and strand-normalising (abyss-scaffold names the path in its own direction; the masks are locked by corpus 3).

**[Superseded (R16-WP19): `abyss-fixmate` (F1745-F1746), the ABYSS assembler (R19f) and `PathOverlap` (F1940) landed; `MergePaths`, `PathConsensus` and the branching-graph `abyss-scaffold` modes stay open (see the later "Not covered" lines).]** **Not covered (remaining DOABLE):** `PathOverlap` / `PathConsensus` / `MergePaths` and branching-graph behaviour of abyss-scaffold (`--complex`, `--SS`, `-n A-B:S` search), `abyss-fixmate` and the `ABYSS` k-mer assembler as a second de Bruijn oracle.

## R16-WP8 addendum (A23-8): SSPACE-Basic 2.1.1 real-binary parity

**Oracle (real binaries, apt only):** `sspace` 2.1.1+dfsg-7 (installed with `apt-get install sspace bowtie`, distro packages only), `bowtie` 1.3.1-3 (SSPACE's mapper, `bowtie -v 0 -m 1`). Source read as text from the installed package: `/usr/share/sspace/SSPACE_Basic_v2.0.pl` (`mergeContigs`, chunk 50, `-n`, `$max_count_trim` 10) and `bin/PairingAndScaffolding.pl` (`pairContigs`, `getDistance`, `min_allowed`, the `bowtie` call at line 821).

**Corpus (`sspace_real_oracle.jsonl.gz`, 20 libraries x 4 option sets = 80 real runs):** random genome, 2-5 contigs (gaps 20-300, 30% stored reversed), error-free FR libraries (insert 300-800, read length 75-125) and RF mate pairs (insert 2000), 260-680 pairs stored as (position, insert, swap) and regenerated; options `-k 5 -a 0.7`, `-k 2`, `-k 3 -a 0.3`, `-k 2 -z 1000`; frozen: `.final.evidence`, `.final.scaffolds.fasta`, `.summaryfile.txt`.

**Findings.** (1) Links: with the default Bowtie 2 placement the port differs from SSPACE on 69 of 80 runs (case 0: 44 links / gap 129 against the real 42 / 128: Bowtie 2's end-to-end model also places reads with mismatches, Bowtie 1 `-v 0` does not; the real count equals the number of uniquely, exactly placed spanning pairs, 42, checked independently by brute force). With `ReadPlacementOptions.Bowtie1Exact` (`ScoreMin = C,0,0`, added) the link sets (orientation, link count, gap) are identical on **80 / 80** runs after mapping SSPACE's renumbering under `-z`. (2) Scaffold sequences: SSPACE merges contigs on a *sequence* overlap and ignores the numeric estimate when it is ≤ 0 (the generic port collapse trusted the estimate: case 2 had an estimate of -2, SSPACE found no ≥ 15 base overlap and wrote one `n`; the port collapsed 2 bases, 2504 against 2507 bases). Implemented as opt-in `Scaffold(..., sspaceMinOverlap: n)` (a port of `mergeContigs`: word = last 50 bases of the previous contig, shortened from the left to `-n` then from the right up to 10 times, found within the first 50 bases of the next contig and starting within its first 10 bases, overlap written in lower case, else `n`; greedy offset preference of `^\S{0,10}word`; last case-insensitive occurrence in the placed sequence). Result: **78 / 78 byte-equal scaffolds** (strand-independent; `-z` short contigs are absent from SSPACE's scaffolds file, the port reports them as singletons and the test removes them).

**Defaults and decisions.** Both SSPACE behaviours are opt-in (`Bowtie1Exact`, `sspaceMinOverlap`); the library defaults keep the documented Bowtie 2 model and the generic collapse. Flipping `BuildScaffoldLinksFromPairs`'s default placement to `Bowtie1Exact` would make the function equal to the tool it names on 80/80 runs (against 11/80 now); the existing tests that lock the Bowtie 2 default (`SequenceAssembler_ReadPairLinks_Tests`, MCP `ReadPairsMultiKTests`) were not rerun with such a flip, hence left to the lead.

**[Superseded (R16-WP19): contig extension `-x 1` (F1780-F1781), `-g > 0` (F1782), several libraries and library order (F1785), repeat edges (F1786) landed in R19f; see B10.md F1780-F1788.]** **Not covered (remaining DOABLE):** SSPACE contig extension (`-x 1`, `-m/-o/-r/-t`, needs reads that overhang contig ends), several libraries and library order, `-g > 0` (Bowtie `-v` mismatches), repeat edges (`-a` in branching graphs with real ratio decisions beyond the 2-3 contig chains used), `.summaryfile` insert-size statistics.

## R19f addendum: SSPACE-Basic 2.1.1 beyond single-library chains; ABySS 2.3.7 abyss-fixmate

**Oracle (real binaries, apt only):** `sspace` 2.1.1+dfsg-7 with `bowtie` 1.3.1-3 (SSPACE's mapper and the extension's filter), `abyss` 2.3.7-2ubuntu3 (`/usr/lib/abyss/abyss-fixmate`). Source opened and read as text: `/usr/share/sspace/SSPACE_Basic_v2.0.pl`, `bin/ExtendOrFormatContigs.pl` (`ExtendContigs`, `getUnmappedReads`, `doExtension`, `deleteData`, `FormatContigs`), `bin/readLibFiles.pl` (`generateInputFiles`, `readUnpairedFile`), `bin/PairingAndScaffolding.pl` (`processContig`, `mapReadsWithBowtie`, `readBowtieOneThread`, `StoreResults`, `pairContigs`, `printResultsPairing`, `determineRepeats`, `computeLayout`); bcgsc/abyss tag 2.3.7 raw files `ParseAligns/abyss-fixmate.cc`, `Common/SAM.h`, `Common/Histogram.h` (neutral User-Agent). Nothing built or downloaded; no third-party code executed beyond the distro binaries.

**Corpora (frozen real runs, `tools/review/oracles/B10/sspace_features_real_oracle.py`):** `sspace_ext_real_oracle.jsonl.gz` (28 genomes x 4 option sets of `-m -o -r -t -z` = 112 runs, 0 / 0.3 / 1 % read errors, 108 runs with an extended contig, 65 with `-t > 0`, 28 with `-x 1 -z > 0`), `sspace_gap_real_oracle.jsonl.gz` (24 x 4 = 96 runs, `-g 1..3`, 1-3 % substitutions, `-x 0` and `-x 1`), `sspace_multi_real_oracle.jsonl.gz` (30 x 3 = 90 runs, 2-3 libraries FR 300 / FR 900 / RF 2500, `-k -a -z`), `sspace_repeat_real_oracle.jsonl.gz` (24 x 4 = 96 runs, one repeat contig between 2-3 unique flank pairs, `-k 2/3/5`, `-a 0.2..1.0`, 56 runs with "repeated edges" > 0, PCR-duplicate pairs in 1/3 of the libraries), `sspace_edge_real_oracle.jsonl.gz` (28 x 4 = 112 runs, contigs of 1.7-4.5 kb (longer than `2*(insert*(1+error)+200)+100`), an edge sequence repeated in the middle of its own contig in 75 % of the cases). Genomes, contig cuts and reads are regenerated from (position, insert, swap) + sparse substitution lists; frozen: `.extendedcontigs.fasta`, `.final.scaffolds.fasta`, `.final.evidence`, `.summaryfile.txt`. Corpus of `abyss-fixmate`: `abyss_fixmate_real_oracle.jsonl.gz` (60 generated SAM files x 4 option sets `[]`, `--qname`, `--all`, `-l N`, each with `-h -s -c` = 240 runs).

**Findings.**
- **F1780 (defect: not implemented, fixed).** SSPACE contig extension (`-x 1`; `-m -o -r -t`, `-g`, `-u`). New `ExtendContigsSspace` (+ `SspaceExtensionOptions`, `SspaceExtendedContig`): sequence and header of every `.extendedcontigs.fasta` record equal the real file on 160 of 160 runs (112 + the 48 `-x 1` runs of the `-g` corpus), as are "unmapped reads used for contig extension" and "contigs extended".
- **F1781 (real-binary behaviours reproduced).** (a) A contig with `-t > 0` is trimmed on both ends even when it does not grow (65 runs with `-t`; e.g. an 80-base contig becomes 70 bases and is reported as `contig2|size70|read0|cov0.00`); (b) with `-x 1 -z > 0` SSPACE scaffolds the filtered ORIGINAL contigs (`FormatContigs` reads the global input file, the extended file is only an output; 28 runs); (c) the header counter is 1-based (the first record is the empty line before the first header) and `seed:` is the contig's own name; (d) a tie at the top of a position stops the consensus, ties below the top do not matter; (e) positions beyond `2*min(contig, longest read)` that carry a single base are skipped, not terminating, by the Perl loop (transcribed from the source; no run of the corpora isolates it).
- **F1782 (defect, fixed).** `-g > 0` was not modelled (the repository placement is the Bowtie 2 score model or whole-read exact matches). New `PlaceReadPairsSspace(..., maxMismatches)` is an exhaustive Hamming search over both strands (no gaps, no qualities, a window with a non-ACGT reference character is never valid) with Bowtie 1's `-m 1` (suppress when more than one valid alignment, a palindromic read counts twice). The measured gap of the older path on the `-g` corpus: `Bowtie1Exact` placement differs from the real scaffolds on 17 of the 48 `-x 0` runs (it can only do `-v 0`); the new path equals all 96 runs (links, scaffolds and counters). The extension's mapping filter uses the same mapper (`-g` also changes which reads extend).
- **F1783 (defect, fixed).** SSPACE maps to the contig EDGES only (`processContig`: contigs longer than `2*(insert*(1+error)+200)+100` are replaced by their first and last `insert*(1+error)+200` bases joined by `NNN`, offsets of the far edge are re-based by `StoreResults`). The whole-contig placement of `PlaceReadPairs` judges uniqueness on the whole contig and counts the middle: on the 112 edge runs the `Bowtie1Exact` placement + `BuildScaffoldLinks` + `Scaffold(sspaceMinOverlap)` differs from the real scaffolds on 54 (a repeat shared by a contig edge and its own middle suppresses the edge reads of the whole-contig mapper, while SSPACE's edge-only index keeps them). The new path equals the real scaffolds and summary counters on all 112 edge runs. The floating-point re-basing of `StoreResults` (non-integral `insert*(1+error)+200`) is transcribed (`ReadPairPlacement.Shift1/2`, applied in `BuildScaffoldLinks`) but not exercised: every library of the corpora gives an integral edge length.
- **F1784 (defect, fixed).** Pairs with an `N` in either mate are dropped by `readLibFiles.pl` before mapping (the port counted them); the duplicate-pair filter compares the reads AS SEQUENCED (`seq1:seq2` or its reverse complement; after `StoreResults` reverse-complements a `-` read, the original read), and runs before the same-contig test (so a same-contig pair can hide an identical later pair). `BuildScaffoldLinks` now dedupes before the same-contig `continue` (PCR-duplicate pairs in 1/3 of the `repeat`/`multi`/`edge` libraries).
- **F1785 (defect, fixed).** Several libraries: library by library, the scaffold fasta of one library (seed contig = the longest contig of the scaffold, written forward; scaffolds ordered by seed) is the contig file of the next; a repeated library name is skipped. New `RunSspace` (+ `SspaceLibrary`, `SspaceOptions`, `SspaceResult`): 90 runs (2-3 libraries) equal the real `.final.scaffolds.fasta` (strand-independent) and the per-library summary counters. MCP `sspace_scaffold`.
- **F1786 (confirmed, no defect).** Repeat edges and `-a` decisions on branching graphs: `BuildScaffoldLinks` (`determineRepeats`, `establishLink`, `estimateLinksPerGap`, `computeLayout`) equals the real scaffolds on all 96 runs (56 with repeated edges; `-k 2/3/5`, `-a 0.2-1.0`). Hash-order ties (equal link counts or mean gaps) remain a declared deviation (lowest contig index); none of the 96 runs contains one.
- **F1787 (defect, fixed).** The `.summaryfile.txt` read-pair statistics were not computed. New `BuildScaffoldLinksWithStatistics` / `SspacePairingStatistics`: assembled pairs, satisfied / unsatisfied pairs inside one contig and across contigs, illogical pairs, the pairs the insert-size statistics rest on, mean (integer part) and median insert size (first size whose cumulative count reaches `floor(n/2)`), plus "single reads found on contigs" and "pairs used / total pairs": equal to the real summary on every run of the five corpora.
- **F1788.** MCP: `build_scaffold_links_from_pairs.placement = "sspace"` + `maxMismatches`; new `sspace_scaffold` (extension, several libraries, statistics) and `abyss_fixmate`; docs `docs/mcp/tools/alignment/{sspace_scaffold,abyss_fixmate}.{md,mcp.json}`, `build_scaffold_links_from_pairs` updated.
- **F1745 (defect: not implemented, fixed).** `abyss-fixmate`. New `AbyssFixMate` (+ `AbyssFixMateOptions`, `AbyssFixMateResult`, `FormatAbyssFixMateHistogram`): mate fields (`SAMRecord::fixMate`), CIGAR-extrapolated fragment size, minimum mapping quality of different-contig pairs, unmapped mates taking their mate's position, histogram, `-s` file, `-c` wiggle coverage, `-l`, `--qname`, `--all`, counters: stdout, `-s`, `-h`, `-c` and counters equal the real binary on 240 of 240 runs (mateless alignments of `--all` are in the binary's hash order and are compared as a set). MCP `abyss_fixmate`; its histogram is the input of `abyss_distance_est` (F1370).
- **F1746 (real-binary behaviour reproduced).** `isize` of an unaligned mate is computed with the mate's pre-assignment position (`pos = -1` + 1 base: an unaligned mate of a read at 10 gets `isize 10`, flag 69 / 137); a majority of FF pairs makes the binary exit 1 after writing its files (`AbyssFixMateResult.Error`).

**Defaults:** nothing flipped. `BuildScaffoldLinksFromPairs` still defaults to the Bowtie 2 model (hand-off R19e task 3); the SSPACE behaviours are selected by `placement: "sspace"` / `RunSspace`.

**[Superseded (R23a, F2140-F2147): the ABySS items of this list landed.]** **[Superseded in part (R16-WP19): `PathOverlap` landed in F1940 (next section); the rest of this list is current.]** **Not covered (remaining DOABLE, see `B10-R19f-handoff.md`):** ABySS `PathOverlap`, `MergePaths`, `PathConsensus`, branching-graph `abyss-scaffold` (`--complex`, `--SS`, `-n A-B:S`), ABYSS-level `PopBubbles` / `abyss-filtergraph`; SSPACE `-T` multi-thread bowtie output order (not exercised), TAB-file libraries, `-p` dot output.

## R20c addendum: ABySS 2.3.7 `PathOverlap` (F1940)

**Sources opened (reading only, nothing compiled or run):** abyss tag 2.3.7 `PathOverlap/PathOverlap.cpp` (734 lines: `readPaths`, `makeSeedMap`, `findOverlaps`, `trimOverlaps`, `addPathOverlapEdges`, `assembleOverlappingPaths`, `mergePaths`, `IsPathOverlap`), `Graph/ContigGraphAlgorithms.h` (`assemble_if`, `merge`, `copy_out_edges`, `addProp`, `contiguous_out`, `IsPalindrome`, `IsPositive`), `Graph/ContigGraph.h` (`add_edge`, `clear_out_edges`, `clear_vertex`, `remove_vertex`, `in_degree`), `Graph/DirectedGraph.h`, `Graph/AdjIO.h` (`read_adj`), `Common/ContigPath.h`, `Common/ContigNode.h`, `Common/ContigID.h` (`createContigName`), `Common/ContigProperties.h` (`get(edge_bundle ...)`: an ambiguous node has no edge property, a missing edge asserts).

**Oracle.** Real `/usr/lib/abyss/PathOverlap` 2.3.7 (apt `abyss 2.3.7-2ubuntu3`), `-k25 --overlap | --assemble [--SS] | --trim -r FILE ADJ PATH`; 960 runs frozen in `abyss_pathoverlap_real_oracle.jsonl.gz` (3 further generated cases aborted in the binary and are not frozen). Written paths and the `-g` graph (ADJ text) compared on 240 `overlap` (`--overlap` writes no paths: they are cleared before the output), 240 `assemble` (140 with merged paths), 240 `assemble --SS` (92 merged), 240 `trim` (239 with removed contigs, 235 with changed paths).

**F1940 (feature, done) `PathOverlap`.** All 960 runs equal (paths in order, `-r` repeat contigs, the `-g` ADJ graph byte for byte: path vertices after the contigs in index order, edge order, `[d=...]` only for non-default distances). Real behaviours reproduced: `--overlap` and `--assemble` abort with `no edge a -> b` when a path is not a walk of the graph (also for a path that is never part of an overlap, because `merge` calls `addProp`); `--overlap` writes no paths (the paths are cleared before the output; only the graph is written); `--trim` aborts only for the paths that remain after trimming; merged paths take the id of the last input path plus one; `IsPathOverlap` needs both vertices to be path vertices; in `--assemble` the loop over vertices ends at the vertex count before the merges.
**[Superseded (R23a, F2140-F2147): `MergePaths`, `PathConsensus`, `PopBubbles`, `abyss-filtergraph` and the branching-graph `abyss-scaffold` landed; only the other graph formats of `PathOverlap` remain.]** **Not done (DOABLE):** `MergePaths`, `PathConsensus`, branching-graph `abyss-scaffold`, ABYSS-level `PopBubbles` / `abyss-filtergraph`, the other graph formats of `PathOverlap` - see `docs/Validation/review-2026-09/B10-R20c-handoff.md`.

## R21b addendum (F1520-F1529): the placement default of `BuildScaffoldLinksFromPairs` is the Bowtie 2 heuristic

`PlaceReadPairs` / `BuildScaffoldLinksFromPairs` use `ReadPlacementOptions.EndToEnd`, which since R21b searches with Bowtie 2's seed-extension heuristic (details and numbers: `ASSEMBLY-COVER-001-Evidence.md` R21b). On the 34 R1-WP27b cases the links of 15 cases change; `readpairs_links_real_oracle` (real bowtie2 2.5.2 placements on the multi-contig index, `-m 1` = no `XS:i`, then the SSPACE transcription of `sspace_links_oracle.py`) equals the default in 34/34, and the previous corpus is the explicit `ReadPlacementOptions.Exhaustive` test. SSPACE-faithful routes unchanged: `Bowtie1Exact` (exhaustive by construction), `PlaceReadPairsSspace`, MCP `placement = sspace | bowtie1-exact` (real sspace 2.1.1 corpora 80/80, 96/96, 112/112 unchanged); MCP `placement = bowtie2-exhaustive` is the former default.


## R23a addendum: ABySS 2.3.7 `MergePaths`, `PathConsensus`, `PopBubbles`, branching-graph `abyss-scaffold`, `abyss-filtergraph` and the pipeline stage by stage (F2140-F2147)

**Sources opened (reading only, nothing compiled or run; User-Agent `Seqeron-review/1.0`):** abyss tag 2.3.7 `MergePaths/MergePaths.cpp` (1545 lines: `findRepeats`, `removeRepeats`, `addOverlapEdge`, `findPathOverlaps`, `mergePaths`, `mergePath`, `extendPaths`, `identifySubsumedPaths`, `removeSubsumedPaths`, `addMissingEdges`, `removeTransitiveEdges`, `removeSmallOverlaps`, `assemblePathGraph`, `readPaths`, `buildPathGraph`, `alignCoordinates`, `buildConsensus`, `alignAtSeed`, `alignAmbiguous`, `alignOne`, `align`, `findPivot`), `MergePaths/PathConsensus.cpp` (1022: `readPaths`, `outputNewContig`, `createConsensus`, `mergeContigs`, `alignPair`, `alignMulti`, `fillGap`, `main`), `PopBubbles/PopBubbles.cpp` (730), `Scaffold/scaffold.cc` (1186), `FilterGraph/FilterGraph.cc` (850; the file is not `FilterGraph/abyss-filtergraph.cc`: `FilterGraph/Makefile.am` names `FilterGraph.cc`), `Graph/GraphAlgorithms.h`, `Graph/Assemble.h`, `Graph/DepthFirstSearch.h`, `Graph/ConstrainedSearch.h`, `Graph/ContigGraph.h`, `Graph/DirectedGraph.h`, `Graph/ContigGraphAlgorithms.h`, `Graph/PopBubbles.h`, `Graph/AdjIO.h`, `Graph/DotIO.h`, `Graph/DistIO.h`, `Graph/GraphIO.h`, `Graph/GraphUtil.h`, `Align/alignGlobal.cc` / `.h`, `Common/ContigPath.h`, `ContigNode.h`, `ContigID.h`, `ContigProperties.h`, `Estimate.h`, `Histogram.h`, `StringUtil.h`, `Sequence.h` / `.cpp`.

**Oracles.** Real `/usr/lib/abyss/{MergePaths,PathConsensus,PopBubbles,abyss-scaffold,abyss-filtergraph}` and `abyss-pe` of apt `abyss 2.3.7-2ubuntu3` (`OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1`): `tools/review/oracles/B10/abyss_{mergepaths,pathconsensus,popbubbles,scaffold,filtergraph,pipeline}_real_oracle.py`, frozen corpora `TestData/Assembly/abyss_*_real_oracle.jsonl.gz` through `OracleData`. Inputs are synthetic where `abyss-pe` gives none (11 of 14 paired libraries have an empty `x-4.path1`): LEN / PATH files for MergePaths (genome walks with tandem repeats, N gaps, reverse-complemented pieces, cycles), sequence-consistent graphs with FASTA for PathConsensus / PopBubbles / filtergraph (flanks, bubbles, indels, decoys, exact (k-1)-overlaps of both strands), distance-estimate graphs (forks, repeats, bubbles, tips, transitive edges, two-cycles, invalid edges) for abyss-scaffold. Runs that abort in the binary are not frozen (MergePaths 49 of 1049, abyss-scaffold 2 of 702, the others 0).

| Tool | Real runs compared | Equal | Compared outputs |
|------|-------------------|-------|------------------|
| MergePaths | 1000 (500 `--greedy`, 500 `--no-greedy`; 181 `-g`, 494 `-s`, 520 `-G`) | 1000 | `-o` file, stdout, statistics line (stderr), dot graph |
| PathConsensus | 700 (`-p`, `-a`, `-d`, 231 `-g`; 467 consensus contigs, 35 rows with 3+ paths, 21 warnings) | 700 | `-o`, `-s`, stderr, `-g` |
| PopBubbles | 800 (273 `--scaffold`, 431 `-g`, `-a -b -p -c`, `--SS`, `--bubble-graph`) | 800 | stdout, `-g`, `-v` summary |
| abyss-scaffold | 700 (245 `--complex`, 104 `--SS`, 223 `-n` ranges, 142 `-s` ranges, 220 `--line`, 133 dot inputs, 93 warnings) | 700 | paths, stderr, `-g` dot |
| abyss-filtergraph | 700 (546 change the graph; 311 FASTA, 166 `-i`, 132 `-r`, 274 `--assemble`) | 700 | `-g` graph, stdout |
| `abyss-pe` stage by stage | 80 libraries (44 generated paired + the 36 libraries of the R19e corpus) x 8 stages | 80 | filtergraph, PopBubbles, MergePaths (27 non-empty), PathOverlap (2 modes), PathConsensus (2 runs), abyss-scaffold (16 non-empty) |

**Findings.**
- **F2140 (not implemented, fixed): `MergePaths`.** New `AbyssMergePaths` (path overlap graph, `--greedy`, `-s`, `-G`, `-g`; `remove_transitive_edges`, `assembleDFS` and the path `align` are shared code in `SequenceAssembler.AbyssGraphAlgorithms.cs` and `SequenceAssembler.AbyssMergePaths.cs`). **F2141 (real behaviours reproduced):** the depth-first search of `assembleDFS` colours per contig (both senses share a colour); `removeSubsumedPaths` advances past erased ids; a path aligned to itself skips the trivial pivot; a gap that stands for a run of contigs is filled by `alignCoordinates` / `buildConsensus` with the size rules of the source. **F2142:** the contiguity statistics line (`printContiguityStats`) reuses `CalculateAbyssContiguity` (refactored to `CalculateAbyssContiguityFromLengths`, no new statistic code).
- **F2143 (not implemented, fixed): `PathConsensus`.** New `AbyssPathConsensus`; `constrainedSearch` is shared. Real behaviour: for more than two alternatives `align(seqs)` is the progressive pairwise alignment of `alignGlobal.h` whose match count is `min(0, ...)` = 0, so those gaps resolve only with `-p 0` (the DIALIGN-TX multiple aligner that `main` initialises is never called, so nothing of it needs porting); `createConsensus` of this file does not merge ambiguity codes (unlike MergeContigs); a mismatching overlap prints the `warning: the head of ...` text and appends `n` + the contig.
- **F2144 (not implemented, fixed): `PopBubbles`.** New `AbyssPopBubbles`; `discoverBubbles` / `isBubble` / `longestPath` are shared with abyss-scaffold. Real behaviours: the identity combines the global alignment of the trimmed branches with the overlap lengths; `std::sort` by decreasing coverage is stable below 16 branches (the port keeps the input order of equal coverage, tested up to 8 branches); the summary counters count every bubble twice (both strands).
- **F2145 (not implemented, fixed): branching `abyss-scaffold`.** New `AbyssScaffold` with the optimiser. Real behaviours: `-s A-B` is evaluated on `round(cbrt(10)^i)` with the compile-time constant `cbrt(10) = 2.154434690031884` (glibc's run-time value is one ulp lower and turns `s = 10` into 9: the rows with an `-s A-B` search differed until this constant was used); the statistics minimum length is the START of `-s`; the scaffold-length histogram clears all removed flags so every contig not in a path (also those removed as short) is counted; complementary edges are added before the invalid-edge check (`warning: Removed N invalid edges.`).
- **F2146 (not implemented, fixed): `abyss-filtergraph`.** New `AbyssFilterGraph` (shim removal, islands, tips, length, coverage, `-i`, `-r`, FASTA edge check, `--assemble`). Real behaviour: `-C` is `not1(CoverageLessThan)` and therefore also clears vertices that are already removed or ignored.
- **F2147 (explanation of the open item): the 4 of 36 libraries whose final unitigs differ from the ABYSS stage 1** (cases 4, 8, 14 and 27 of `abyss_assembler_real_oracle`) are explained by `abyss-filtergraph` shim removal (`x-1` -> `x-2`, graph changed in all 4) followed by `MergeContigs`; PopBubbles pops nothing in any of the 80 libraries (`x-2.path` empty), so it is not the cause (the earlier hand-off assumed it was).

**Duplication removed / avoided:** the contiguity statistics reuse `CalculateAbyssContiguity` (one shared core `AbyssContiguityOf`); the graph model is `PoGraph` of the PathOverlap port (now implements the shared `IAbyssGraph`, with `RemoveEdge` added) and `ScGraph` (distance-estimate edge property) implements the same interface, so `depthFirstSearch`, `assembleDFS`, transitive edges, `constrainedSearch` and bubble discovery exist once; the NW aligner is shared by PathConsensus and PopBubbles; `ReverseComplementKeepCase`, `AbyssAmbiguityOr` / `AbyssAmbiguityToBitmask` of the MergeContigs port are reused.

**Not done / limitations (each with the reason):** `AdjList`, `Overlap`, `SimpleGraph` (the stage tests feed the real files); `MergeContigs` as a whole-graph tool (F1372 spells paths only); `abyss-scaffold` FASTA / GFA / ASQG / SAM graph inputs and `--db`; graph formats other than ADJ (and dot for MergePaths / abyss-scaffold) of the other tools; verbose output; `MergePaths -j > 1` (edge insertion order depends on thread scheduling; the oracle runs `-j1`); PopBubbles with more than 16 branches (libstdc++ `std::sort` is unstable there; the port keeps the input order of equal coverage); `removeSubsumedPaths` reads `end()->first` of the `std::map` when the last erased id is the last element (undefined behaviour in the binary; treated as no match, no corpus row differs). No default flipped.

## R24c addendum (F2260-F2261, F2280, F2285)

Sources: apt `sspace` 2.1.1+dfsg-7 (`SSPACE_Basic_v2.0.pl`, `bin/ExtendOrFormatContigs.pl`, read as text) with apt `bowtie` 1.3.1; apt `abyss` 2.3.7 `PopBubbles`; apt `bowtie2` 2.5.2.

- **F2260.** `BuildScaffoldLinksFromPairs` default = the SSPACE mapping step (was the Bowtie 2 heuristic: 69/80 runs differ). Real `.final.evidence` equal on 80/80 (`sspace_real_oracle`) and 64/64 (`sspace_default_links_real_oracle`, 16 cases x 4 option sets: `-g` 0-2, `-z 300`, reads with N, mismatch rate 0-2 %). Bowtie 2 stays the explicit mode `ReadPlacementOptions.EndToEnd` (case 0: 44 links against 42).
- **F2261.** `-z` removes contigs before the mapping (`ExtendOrFormatContigs.pl` `FormatContigs`), so they take no part in `-m 1`; mapping first and filtering the pairs afterwards gives other links on the new corpus. The former MCP `sspace` placement filtered afterwards.
- **F2280.** `PopBubbles` orders branches with `std::sort`; above 16 branches a stable sort differs on ties. 80 real graphs (17-120 branches, `abyss_popbubbles_real_oracle.py many`) equal.
- **F2285.** `b10-binaries-handoff/compare-driver`: passes read name, qualities and `--ignore-quals` to `AlignRead`; local run of the bowtie2 stage with apt bowtie2 2.5.2: 600/600 reads equal (POS, strand, CIGAR, AS, XS, MAPQ) in each of end-to-end, local, end-to-end `--ignore-quals`.

## R25a addendum: ABySS 2.3.7 `AdjList`, `MergeContigs`, `abyss-map`, `Overlap`, `SimpleGraph`, graph formats and `abyss-pe` (F2300-F2306)

Binaries: apt `abyss` 2.3.7-2ubuntu3 (`/usr/bin/abyss-pe`, `/usr/lib/abyss/*`), run as root with `OMPI_ALLOW_RUN_AS_ROOT`. Source read as text only, raw files of tag 2.3.7: `Assembly/{DBG,SequenceCollection,AssembleAlgorithm,LoadAlgorithm,BubbleAlgorithm,ErodeAlgorithm,TrimAlgorithm}.h`, `ABYSS/abyss.cc`, `Common/{Kmer,city,SuffixArray,ContigProperties,Estimate,ContigNode}`, `AdjList/AdjList.cpp`, `MergePaths/MergeContigs.cpp`, `Map/map.cc`, `FMIndex/FMIndex.h`, `Overlap/Overlap.cpp`, `SimpleGraph/SimpleGraph.cpp`, `DistanceEst/DistanceEst.cpp`, `DataLayer/{FastaReader.cpp,FastaIndex.h}`, `Graph/{GraphIO,AdjIO,DotIO,GfaIO,AsqgIO,SAMIO,FastaIO,DistIO,ContigGraph,ContigGraphAlgorithms}.h`; the google sparsehash 2.0.3 headers of the apt package `libsparsehash-dev`; `/usr/bin/abyss-pe` itself.

Reference numbers (real binary = port unless noted):

| Oracle rows | Result |
|-------------|--------|
| `ABYSS` contig file `x-1.fa`, 64 libraries (ids, lengths, k-mer coverage, order, orientation) | 64 / 64 byte-equal |
| `abyss-pe`, 64 + 120 libraries, all output files | 184 / 184 equal (140 succeed, 44 abort in both) |
| `AdjList` (6 formats, k 5-31, m, SS, IUPAC) | 181 equal, 39 abort in both |
| `abyss-todot` (6 inputs x 7 outputs) | 238 equal, 22 abort in both |
| `MergeContigs` | 204 equal, 30 abort in both |
| `abyss-map` | 160 / 160 |
| `Overlap` (dist and dot estimates) | 240 / 240 |
| `SimpleGraph` | 233 equal, 7 abort in both |
| `abyss-scaffold` with GFA1 / GFA2 / ASQG / SAM / FASTA / dot graph inputs | 136 equal, 24 abort in both |

Observed binary behaviour (all reproduced): `abyss-pe` without `np=`/`B=` but with explicit goals runs the serial `ABYSS`; with `np=1` it runs `ABYSS-P` (different contig order, not compared). `DistanceEst` writes nothing for a single contig. `graph=asqg` fails (`MergeContigs: unrecognized option '--asqg'`).

## R25b addendum: SSPACE TAB libraries, evidence, `-p`, `-T` (F2350-F2353)

Sources opened (text of apt sspace 2.1.1+dfsg-7): `SSPACE_Basic.pl`, `bin/readLibFiles.pl`, `bin/ExtendOrFormatContigs.pl`, `bin/PairingAndScaffolding.pl` (`parseTabFile`, `parseEvidenceFile`, `updateContigs`, `pairContigs`, `readBowtieMultThread`), `dotlib/DotLib.pm`.

Oracle: `tools/review/oracles/B10/sspace_tab_real_oracle.py` (real sspace 2.1.1 + bowtie 1.3.1), frozen `TestData/Assembly/sspace_tab_real_oracle.jsonl.gz`: 150 runs (50 cases, 1-3 libraries, TAB and read libraries, orientations FR/RF/FF/RR, `-k 1-5`, `-a 0.3-0.9`, `-n 10-40`, `-T 2/4`, `-p 1`, `-x 1`). Port: final scaffolds, `.final.evidence`, `.dot` and the nine "READ PAIRS STATS" numbers per library equal on 150/150. `-T`: 96 further real runs of read libraries with `-T 2`/`-T 4` give the same files as `-T 1`.

## R27c addendum: `abyss-pe` libraries, mate pairs, FASTQ, `long=`, `np=1`, statistics (F2580-F2585)

Sources read as text (raw files of bcgsc/abyss tag 2.3.7): `DataLayer/FastaReader.cpp`, `Map/map.cc`, `Graph/{todot.cc,GraphIO.h,ContigGraph.h,DotIO.h,SAMIO.h}`, `Common/{Estimate.h,SAM.h,Alignment.h}`, `DistanceEst/DistanceEst.cpp`, `Scaffold/longseqdist.cpp`, `Parallel/{NetworkSequenceCollection,MessageBuffer,CommLayer}.cpp`, `Assembly/{DBG,BranchGroup,BubbleAlgorithm,TrimAlgorithm,LoadAlgorithm}.h`, `ABYSS/abyss.cc`; `/usr/bin/abyss-pe`, `/usr/lib/abyss/abyss-tabtomd`.

| Oracle | Runs | Result |
|--------|------|--------|
| `abyss_pe_libs_real_oracle.py` (several libraries, mate pairs, FASTQ; seeds 2700000-2700119) | 120 (6 fail) | every file equal, failures throw; 40 frozen |
| the same with `long` (seeds 2800000-2800099) | 100 (9 fail) | every file equal; 19 frozen |
| `abyss_p_np1_real_oracle.py` (seeds 2900000-2900399) | 400 | contigs, bubbles, histogram equal; 24 differ from `ABYSS`; 44 frozen |
| R25a corpus with `np=1` added (frozen 78) | 78 | real `np=1` differs from serial in 1 (seed 2500028, unitig order) |

Observed: a mate-pair-only library with the default `N=15-20` makes real `abyss-pe` fail (`DistanceEst: invalid option: -n15-20`). A library named `b` or `lr` collides with the make variable of that name.

## R28a: abyss-pe B=, cs=, aligner=kaligner / bwamem (F2620-F2627)

Sources opened (read as text only): ABySS tag 2.3.7 `bin/abyss-pe` (installed), `RResolver/{RResolverShort,RAlgorithmsShort,BloomFilters,Contigs,SequenceTree,RUtils}.cpp`, `KAligner/{KAligner,Aligner}.cpp`, `Aligner.h`, `ParseAligns/ParseAligns.cpp`, `Consensus/Consensus.cpp`, `Graph/{ContigGraphAlgorithms,ContigGraph,DirectedGraph}.h`; `btllib` 1.4.10 (`libbtllib-dev` headers, `src/btllib/bloom_filter.cpp`); the `abyss-bwamem` wrapper script.

Reference numbers (apt abyss 2.3.7-2ubuntu3): rresolver 200 / 200 random graphs equal (194 modified); pipelines `B=` 121 equal + 29 failing in both of 150; `cs=1` 40 / 40; `kaligner` 38 + 2 failing in both of 40; `bwamem` 24 / 24. Oracle `tools/review/oracles/B10/abyss_r28a_real_oracle.py`.

Observed limits of the reference: `cs=1` cannot scaffold when `Consensus` writes contigs out of id order (`DistanceEst: error: input must be sorted`); with `db=` real `DistanceEst --dot` stopped with `SQL error: incomplete input` on one library and succeeded on another (data dependent; `db=` is not ported).

## R29a: abyss-pe K= without B, aligners, B= with j>1 (F2660-F2667)

Sources opened (read as text only): ABySS tag 2.3.7 `PairedDBG/*`, `ABYSS/abyss.cc`, `Assembly/{DBG,LoadAlgorithm,BubbleAlgorithm,AdjacencyAlgorithm,AssembleAlgorithm,AssemblyAlgorithms,DotWriter,SplitAlgorithm}.h`, `Parallel/*`, `AdjList/AdjList.cpp`, `Graph/DotIO.h`; the installed wrappers `/usr/lib/abyss/abyss-{bwa,bwamem,bwasw,bowtie,bowtie2,dida}`; BWA v0.7.17 `bwtaln.c bwtgap.c bwase.c bwaseqio.c bwt.c`; Bowtie 2 v2.5.2 `bt2_idx.cpp aligner_sw_driver.cpp`.

Reference numbers (apt abyss 2.3.7-2ubuntu3, bwa 0.7.17-r1188, bowtie2 2.5.2):

| Comparison | Result |
|------------|--------|
| pipeline `K=` serial (seeds 1000, 3000) | 92 runs equal, 13 fail in both |
| pipeline `K=` `np=1` (seed 2000) | 50 equal, 10 fail in both |
| pipeline `aligner=bwa` (seeds 5000, 7000) | 61 equal, 4 fail in both |
| pipeline `aligner=bowtie2` (seeds 5000, 7000, wrapper command repaired by a PATH shim) | 97 equal, 3 fail in both |
| pipeline `bwamem` / `map-ssq` (seed 5000) | 30 / 30 and 24 / 24 |
| pipeline `bwasw` (seed 5000) | 24 / 24 fail in both |
| `bwa aln` + `samse` records, several contigs | 7230 + 5537 + 6659 records equal |
| `bowtie2 --local` records, several contigs | 17500 + 6659 + 10732 records equal |

Defects of the existing Bowtie 2 port found by these comparisons:
- suffix array sentinel ordered before the bases (Bowtie 2: after): with equally good hits near the end of the reference the other one was picked, end-to-end and local. Repro: 237 bp reference, two one-mismatch hits (POS 16, 141), real 16 / port 141; 284 of 1514 reads on a 5824 bp contig set.
- several sequences: DP windows not framed per sequence and "seen diagonal" keys without the sequence index (only reachable through `AbyssBowtie2`).

Not reproducible: `B=` with `j>1` (4 different files in 4 runs of `abyss-bloom-dbg -j4`). Not ported: `db=`, `aligner=bowtie`; not installable: `aligner=dida` (`which dida-wrapper` empty, `apt-cache search --names-only dida` finds no such package).
Oracle `tools/review/oracles/B10/abyss_r29a_real_oracle.py`, corpus `TestData/Assembly/abyss_r29a_real_oracle.jsonl.gz`.

## R31a: abyss-pe aligner=bowtie and db= (F2740-F2741)

Sources opened (read as text only, raw.githubusercontent.com, neutral User-Agent): Bowtie tag v1.3.1 `ebwt_search.cpp`, `ebwt_search_backtrack.h`, `ebwt_search_util.h`, `ebwt.h`, `search_seeded_phase{1,2,3,4}.c`, `pat.cpp`, `random_source.h`, `qual.cpp`, `alphabet.cpp`, `hit.h`, `sam.cpp`; ABySS tag 2.3.7 `DataBase/DB.{h,cc}`, `ABYSS/abyss.cc`, `Assembly/*Algorithm*.h`, `Common/InsOrderedMap.h`, `Common/Histogram.h`, `Parallel/{parallelAbyss,NetworkSequenceCollection}.cpp`, `AdjList/AdjList.cpp`, `Graph/GraphUtil.h`, `MergePaths/{MergeContigs,MergePaths,PathConsensus}.cpp`, `Map/map.cc`, `ParseAligns/abyss-fixmate.cc`, `DistanceEst/DistanceEst.cpp`, `SimpleGraph/SimpleGraph.cpp`, `PathOverlap/PathOverlap.cpp`, `Scaffold/scaffold.cc`; the installed `/usr/bin/abyss-pe` and `/usr/lib/abyss/abyss-bowtie`. The Debian `bowtie-align-s-debug --verbose` trace located the mirror-index layout.

Binaries: apt abyss 2.3.7-2ubuntu3, bowtie 1.3.1-3; the database is read with python `sqlite3`.

| Comparison | Result |
|------------|--------|
| `bowtie -S` records, several contigs, `-n` 0-3, `-l`, `-e`, `--maxbts`, `--nomaqround`, `--seed` (corpora of up to 300 runs, 53,527 records; 450 further runs on unused seeds) | all records equal |
| `db=` rows: default, `ss`, `np=1`, `K`, `K np=1`, `B`, `map-ssq`, `cs=1`, several libraries, `long=` (development corpus) | all rows of all tables equal; real failures fail |
| `db=` with `kaligner` / `bowtie` | fail in both |
| `aligner=bowtie` pipelines, one and several libraries | every output file equal; real failures fail |
| second corpus on seeds never used in development (about 450 pipeline runs) | equal after the fix below |

Defects found by the comparisons: the mirror index of Bowtie 1 reverses every unambiguous stretch in place, not the joined text (27 of 26,439 records differed; debug ftab range 617-632 versus 616-632); with `--SS --kc` the k-mers deleted by `--kc` were counted in `EdgesGenerated` (2 unseen runs; mode `ss-kc` added to the frozen corpus).

Oracle `tools/review/oracles/B10/abyss_bowtie_db_real_oracle.py`, corpus `TestData/Assembly/abyss_bowtie_db_real_oracle.jsonl.gz`.

## R32c: bwa bwasw and abyss-pe aligner=bwasw (F2880-F2882)

Sources opened (read as text only, raw.githubusercontent.com): BWA v0.7.17 `bwtsw2.h bwtsw2_core.c bwtsw2_aux.c bwtsw2_chain.c bwtsw2_main.c bwtsw2_pair.c bwt_lite.{c,h} bntseq.c ksw.c ksort.h khash.h`; the installed `/usr/lib/abyss/abyss-bwasw`.

Binaries: apt bwa 0.7.17-7 (0.7.17-r1188), abyss 2.3.7-2ubuntu3.

| Comparison | Result |
|------------|--------|
| `bwa bwasw`, seed 1 (300 cases: random / tandem / duplicated / many contigs, single and paired, all options) | 300 / 300, 7817 lines equal |
| `bwa bwasw`, seed 2 (250 cases) | 250 / 250, 6456 lines equal |
| frozen corpus (seed 1, 90 cases, 2536 lines; 12 with the files of `bwa index`) | equal |
| `abyss-pe aligner=bwasw` with shifted interleaving (40 runs: 33 succeed, 7 fail) | frozen: 6 successful and 2 failing runs, every output file equal |

Oracles `tools/review/oracles/B10/bwa_sw_real_oracle.py`, `abyss_bwasw_real_oracle.py`; corpora `TestData/Assembly/{bwa_sw_real_oracle,abyss_bwasw_real_oracle}.jsonl.gz`.

## F6104 / F6105 - `abyss-pe xtip=1` and `SimpleGraph --max-cost` (B10 P32)

Missing before: `abyss-pe` passes `-t` 2k to `abyss-filtergraph` when `xtip` is set (make file `fgopt`), and `SimpleGraph --max-cost` (also reachable by `SIMPLEGRAPH_OPTIONS`) was the constant 100000.
Oracle: apt abyss 2.3.7. `--max-cost` 0 / 1 / 3 / 10 changes the real output on 215 / 184 / 117 / 5 of the 233 `simplegraph` rows of the R25a corpus; 100 changes none. It is read as `unsigned` (-1 = 4294967295).
`abyss_pe_xtip_maxcost_real_oracle.py`: 51 generated pipelines whose real output changes with `xtip=1` (12, two of them abort) or `--max-cost` 0-4 (39): every output file equal. Frozen: 4 + 4 pipelines and 33 SimpleGraph rows.

## B10 P35: ABySS 2.3.7 `abyss-sealer` and `abyss-fatoagp` (abyss-pe goals `seal-scaffolds`, `scaftigs`)

Sources read as text: `Sealer/sealer.cc`, `Konnector/konnector.h`, `DBGBloom.h`, `DBGBloomAlgorithms.h`, `Bloom/Bloom.h`, `BloomFilter.h`, `CascadingBloomFilter.h`, `ConcurrentBloomFilter.h`, `Graph/BidirectionalBFS.h`, `ConstrainedBidiBFSVisitor.h`, `AllPathsSearch.h`, `HashGraph.h`, `Common/Kmer.cpp`, `MemUtils.h`, `Align/alignGlobal.cc`, `DataLayer/FastaReader.cpp` (tag 2.3.7), the installed `abyss-pe` make file and the Perl script `/usr/lib/abyss/abyss-fatoagp`.

Oracle (installed apt abyss 2.3.7 binaries; scripts `tools/review/oracles/B10/abyss_sealer_real_oracle.py`, `abyss_goals_real_oracle.py`):

| Comparison | Runs | Result |
|---|---|---|
| `abyss-sealer -j1`, mixed options (k lists, -b 2000 B to 1M, -L -G -F -P -M -m -C -B -s -q -f -e --mask --lower --no-trim-masked --no-chastity, -i filters), seed 7 | 600 | all 7 output files equal |
| same, variant-dense genomes with -P 3..100000 | 300 | equal (286 two-path, 265 closes over 3+ paths) |
| same, genomes up to 3 kb, seed 99 | 400 | equal |
| `abyss-fatoagp` | 400 | AGP and contig FASTA equal |
| `abyss-pe ... scaftigs seal-scaffolds SEALER_OPTIONS=.. FATOAGP_OPTIONS=..` | 100 | scaftigs, AGP, sealed scaffolds, merged, log, flanks equal |

Committed corpora: `abyss_sealer_real_oracle.jsonl.gz` (110 sealer runs, 24 `abyss-bloom build` files), `abyss_goals_real_oracle.jsonl.gz` (150 script runs, 24 pipeline runs). The trace column `mem_usage` (the binary's estimate from hash-table sizes) is reproduced, so `-s` aborts the same searches.

Binary behaviour observed: `-P nolimit` and `-n` abort with `std::bad_alloc`; `-b` below 2000 bytes ends with SIGFPE (lock window 0); lower-case ends are trimmed although `--help` calls no-trim the default; without gaps the log prints `-nan%`.

## B10 P40: `abyss-pe` with single-end reads only, goals and `*_OPTIONS` (apt abyss 2.3.7)

Oracle: `tools/review/oracles/B10/abyss_pe_goals_options_real_oracle.py` (real `abyss-pe`, `j=1`, Bloom and single-process `ABYSS` modes; every written file and the exit status compared).

| Runs | Content | Result |
|------|---------|--------|
| 2000 (seed 5000000) and 2000 (seed 7000000) | se only, se + mp, pe, pe + mp; goals default/unitigs/contigs/scaffolds; 0-3 stage options, `NAME_de`, `SCAFFOLD_DE_S/N`, `long=` | equal after the fixes below |
| 3000 (seed 8000000, `--single`) | exactly one stage option per run, with the run without it | equal |

Found by the comparison and fixed: extra `-10.dot` with se only and `long=`; `/1` of a CASAVA read name missing with `--no-chastity`; empty graph after `POPBUBBLES_OPTIONS=-c` rejected; `DistanceEst` abort with `--all` and one contig not reproduced.

Options that changed no file of the real pipeline on these inputs (equality then shows only that they are accepted): `abyss-fac --trim-masked`, `filtergraph --assemble` / `--shim`, `MergePaths -G` / `--greedy`, `Overlap --no-merge-repeat` / `--no-scaffold`, `PathConsensus -d`, `rresolver -f`, `abyss-scaffold --complex` / `--line` / `--max-gap`, `SCAFFOLD_DE_OPTIONS=--maxd`. Their effect is covered, where at all, by the per-stage oracles.

Frozen: `abyss_pe_goals_options_real_oracle.jsonl.gz` (61 runs: the smallest effective run of every option and each goal / input mode). MCP example: `abyss-pe name=x k=21 j=1 B=100k se=se.fa FAC_OPTIONS=-t0` on 14 reads of a 90 bp genome gives one 90 bp unitig (`>0 90 280 read:s1`), equal in the tool.
