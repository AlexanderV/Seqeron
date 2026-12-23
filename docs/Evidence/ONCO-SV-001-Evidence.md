# Evidence Artifact: ONCO-SV-001

**Test Unit ID:** ONCO-SV-001
**Algorithm:** Somatic Complex Rearrangement Classification (Chromothripsis Inference)
**Date Collected:** 2026-06-15

---

## Online Sources

### Korbel & Campbell (2013) — "Criteria for Inference of Chromothripsis in Cancer Genomes", Cell 152:1226–1236

**URL:** https://pubmed.ncbi.nlm.nih.gov/23498933/ (PMID 23498933); full criteria discussed in the open review PMC3861665 (below)
**Accessed:** 2026-06-15
**Authority rank:** 1 (peer-reviewed primary paper)

**Retrieved via:** WebSearch query `"Korbel Campbell 2013 criteria hallmarks chromothripsis Cell"` → returned the Cell article and citing reviews; the criteria content was extracted by fetching the open-access review PMC3861665 (Zhang et al. 2013, "Chromothripsis and beyond"), which enumerates the Korbel & Campbell hallmark criteria verbatim.

**Key Extracted Points:**

1. **Six hallmark criteria:** (A) clustering of breakpoints; (B) regularity of oscillating copy-number states; (C) interspersed regions of retained / lost heterozygosity; (D) prevalence of rearrangements affecting a specific haplotype; (E) randomness of DNA fragment order and fragment joins; (F) ability to walk the derivative chromosome (invariant alternation between head and tail sequences).
2. **Clustering test (criterion A):** "the null hypothesis of random breakpoints predicts that the distance between breakpoints should be distributed exponentially." (verbatim, via PMC3861665) — i.e. clustering is inferred when observed inter-breakpoint distances deviate from the exponential null toward many short distances.
3. **Oscillating copy-number states (criterion B):** chromothripsis shows "an alternating copy number profile" with the "hallmark two copy number states observed in chromothripsis" (verbatim, via PMC3861665). The CN profile oscillates between (canonically) two states rather than showing progressively rising amplification levels.
4. **Heterozygosity (criterion C):** interspersed retention and loss of heterozygosity along the affected region (verified from SNP-array / sequencing genotype information).
5. **Clustering necessary-but-not-sufficient:** clustering alone is "necessary but not sufficient" for a chromothripsis diagnosis (PMC3861665).

### Zhang et al. (2013), "Chromothripsis and beyond", Genes Dev 27:2513–2530 (PMC3861665)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC3861665/
**Accessed:** 2026-06-15
**Authority rank:** 1 (peer-reviewed review citing primaries)

**Retrieved via:** WebFetch of https://pmc.ncbi.nlm.nih.gov/articles/PMC3861665/ with a prompt requesting the exact CN-switch threshold and clustering test.

**Key Extracted Points:**

1. **First-pass operational threshold (examples given by this review, which cites Magrangeas et al. 2011):** "a common sense approach was to adopt operational definitions that would require, say, 10, 20, or 50 oscillating copy number changes" for first-pass screening (verbatim). The lowest of these examples, **10 oscillating copy-number changes**, is used for the screen. It is an illustration, not a calibrated cutoff.
2. **Two-state hallmark:** the canonical chromothripsis signature is an alternating profile between **two** copy-number states (loss and retention), contrasting with gradual models that produce multiple amplified levels.
3. **Exponential null for breakpoints:** "The degree of clustering can be assessed by simple statistical methods because the null hypothesis of random breakpoints predicts that the distance between breakpoints should be distributed exponentially."

### Cortés-Ciriano et al. (2020) — "Comprehensive analysis of chromothripsis in 2,658 human cancers using whole-genome sequencing", Nature Genetics 52:331–341

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC7058534/ (PMCID PMC7058534); DOI 10.1038/s41588-019-0576-7
**Accessed:** 2026-06-15
**Authority rank:** 1 (peer-reviewed primary, PCAWG pan-cancer)

**Retrieved via:** WebSearch query `Cortes-Ciriano 2020 ... 2,658 cancer genomes copy number oscillating states`, then WebFetch of PMC7058534 requesting the exact high/low-confidence segment-count and SV-count thresholds.

**Key Extracted Points:**

1. **High-confidence call:** chromothripsis high-confidence calls "display oscillations between two states in at least seven adjacent segments" (verbatim). → **≥ 7 adjacent oscillating segments**.
2. **Low-confidence call:** low-confidence calls "involve between four and six segments" (verbatim). → **4–6 adjacent oscillating segments**.
3. **Canonical event:** "more than 60% of the CN segments in the affected region oscillated between two states" (verbatim) characterises canonical (two-state) chromothripsis.
4. **Minimum SV burden:** focal events "comprising fewer than six SVs" were excluded → a practical minimum of **6 clustered intrachromosomal SVs**.
5. **Multi-state caveat:** "a considerable fraction of the events involves multiple chromosomes as well as additional structural alterations"; canonical profiles oscillate between two CN states but real events may show more.

### Cortés-Ciriano et al. (2020) — Supplementary Note (added 2026-12-23)

**URL:** Supplementary Information PDF of https://doi.org/10.1038/s41588-019-0576-7 (static-content.springer.com, HTTP 200)
**Authority rank:** 1

1. §1.1: graph of interleaved SVs (overlapping, not nested); largest connected component per chromosome; chromosome Y excluded; fragment
   joins, chromosomal enrichment (binomial, mappability-corrected) and exponential-distribution tests; "The P values from these three
   tests were corrected using the FDR method. The level of significance was set to q ≤ 0.2"; the LOH criterion was not used for calling.
2. §1.2: criteria (i), (ii), (iii) for high confidence and the criterion for low confidence (table in the algorithm document, §2.2).
3. §1.3: visual inspection removed 165 high-confidence events (8.5 %) and 136 low-confidence calls (10.4 %).
4. §1.6: regions joined by ≥ 2 interchromosomal SVs within ±10 kb are one event, transitively.
5. §1.7: canonical ≥ 60 % of segments between two states; timing relative to polyploidization. §2: the walk "is not used in practice".

### Reference code (read and run, not stored)

- **ShatterSeek** @3b3f4cddb23ff06a5d14d2ab5633d184e4f8d122 (`R/shatterseek.R`, `R/function_criteria.R`), run in R 4.3.3 with
  `tools/review/oracles/B25/sv_shatterseek_oracle.R`. Four defects of that code are listed in the algorithm document §5.4. The oracle
  patches the two that affect region content and recomputes the enrichment / exponential p-values with `binom.test` / `ks.test`.
- **gGnome** `chromoplexy()` (`R/eventCallers.R`), run with `tools/review/oracles/B25/sv_gGnome_chromoplexy_oracle.R`.

**Cross-checks (2026-12-23), one-off, C# against the original programs:**

| Comparison | Result |
|---|---|
| 60 random tumours + ShatterSeek example tumour DO17373 (167 region rows): region, SV counts, join counts, segments, two-state run, joins / enrichment / exponential p-values | equal except: (a) DO17373 chr21 has 436 segments here, 438 in ShatterSeek, whose input holds two equal neighbours that are merged here (run length 70 in both); (b) in 5 rows ShatterSeek gives no run length because the region has < 4 segments, and this code gives 2 or 3 (below every tier) |
| DO17373 calls | events {2, 3} and {21, X}, all high confidence, as in the ShatterSeek tutorial |
| 60 random junction sets against gGnome `chromoplexy()` (28 with a chain) | identical |
| 1,100 random inputs of the three tests against R | equal; `ks.test` limit-distribution values within 4e-5 (R stops the series at 1e-6), confirmed with `scipy.special.kolmogorov` |
| Share of random (exponential) breakpoint sets with CV > 1, 5,000 sets of 10 / 20 / 50 gaps | 26 % / 32 % / 37 %; with the test p < 0.05 added 0.1 % / 0.2 % / 0.2 % |

### gGnome `tic()` (added 2026-12-23)

@dc85a563c53052448601ce04f681d9bd3b64c516, `R/eventCallers.R`, run with `tools/review/oracles/B25/sv_gGnome_tic_oracle.R`. The function defaults
(max.insert 5e5, min.cushion 1e6, min.span 1e6, max.small 1e4) are used; the roxygen text states others (cushion 5e5, small 5e4).
480 random junction sets with planted chains and cycles (283 events, 70 cycles; limits 0, 1, 500,000 / 500,001 bp, 999,999 / 1,000,000 bp;
120 sets with min.length 4): junctions, path or cycle, inserted segments and chromosome counts identical in all sets except 23 with two breakends
at one base in '+', '-' input order, and those where gGnome stops with an error because no walk reaches min.length (empty result here).
The direction of the segments and the order of the junctions are not compared (hand-derived in the unit tests).

### gGnome `amp()` (added 2026-12-23)

Same commit, run with `tools/review/oracles/B25/sv_gGnome_amp_oracle.R` on the 15 cell-line graphs that ship with the package and on six copies of
each with randomly changed copy numbers: 105 graphs, 454 clusters (27 BFB, 8 tyfonas, 157 dm, 2 cpxdm, 260 nos); class, segments, junctions
and all counts identical, with and without `mark.nos`. The 26 / 31 junction limits are reached rarely there; the unit-test graphs
at both sides of each limit were also run through the original and agree. Function default jcn.thresh is 8 (its help text says 9).

### gGnome `simple()` and the methods text of Hadi et al. (added 2026-12-23)

**Opened:** PMC7912537 (NCBI BioC API; without STAR Methods) and the preprint bioRxiv 836296v2 (PDF, supplementary methods). Same gGnome commit.

1. Preprint: inversions and inverted duplications are "pairs of overlapping, oppositely oriented, INV-like junctions of the same JCN as well as
   equal left and right vertex CN, with no third junction or a loose end interfering"; translocations "single or reciprocal pairs of TRA-like
   junctions connecting two different reference chromosomes that are not connected by any other junctions".
2. Cross-check with `tools/review/oracles/B25/sv_gGnome_simple_oracle.R`: 16 cell-line graphs of the package and 172 random genomes with
   planted events. Inversions (114) and inverted duplications (100) identical, except 13 pairs that start at one base (the program lists each
   under both classes). Single translocations identical. Reciprocal pairs: the unmodified program finds none; with its
   translocation block replaced by a restatement of the text (same author) the calls agree. One of the 16 cell lines has such a pair.

### gGnome `del()` and `dup()`, fishHook (added 2026-12-23)

**Opened:** the same gGnome commit and preprint; github.com/mskilab-org/fishHook @c9c8587 (GPL-2), installed and run unmodified.

0. Imielinski, Guo & Meyerson 2017 (Cell 168:460, PMC5564321, opened 2026-12-23 via NCBI BioC JSON): Gamma-Poisson regression of per-interval counts on eligible territory width and covariates, P(Y ≥ y) with shape θ. gGnome's `del()`/`dup()` use the Poisson form (`nb = FALSE`), which this code follows.
1. Preprint: the background is "fishHook as a Poisson model on a per sample basis"; the code calls `score(nb = FALSE)`.
2. Oracle `sv_gGnome_simple_oracle.R`, modes `del`, `dup` (events) and `delw`, `dupw` (windows).
3. All 6,226 windows of one cell line: counts and p-values identical (seed 42), once the chromosomes are in the program's order (those with
   other junctions by name, then the rest).
4. 16 cell-line graphs and 172 random genomes: 969 simple deletions, 210 rigma, 1,188 simple duplications, 264 pyrgo reported here. All identical to the program
   except 10 genomes (12 simple events) where the program stops early because no candidate junction is left.
5. 34 small tables at both sides of each limit: identical, except the two with one short junction (same early stop). These are the unit-test values.

### Setton et al. (2023) and gGnome `qrp()` (added 2026-12-23)

**Opened:** PMC10482687 (NCBI BioC API), Nature 621:129–137; the same gGnome commit. **Authority rank:** 1.

1. "Gap segments were defined as short genomic segments joining reference-consecutive break ends, each belonging to distinct junctions and
   occurring on opposite strands"; "(+) polarity corresponded to a gap segment with junctions directly attached to it"; "Short (less than 1 Mbp)".
2. "A reciprocal pair (rPair) is a special case of a cyclic reciprocal cluster that contains two gap segments of either orientation. rDups,
   rDels and rDelDups each contain two (+) gap segments, two (−) gap segments and one (+) and one (−) gap segment, respectively."
3. Oracle `sv_gGnome_simple_oracle.R`, mode `qrp`, all three pairing modes: 16 cell-line graphs and 172 random genomes. 182 of 188 identical. The other six:
   a duplication around fully nested junctions, dropped by the program (2 cell lines, 1 random genome), and strict mode in a genome without
   any strict link (3 random genomes). Each was traced to its cause; the code of the program explains both.
4. 27 small tables at both sides of each limit: identical except one table for each of these two causes.

### Baca et al. (2013) — ChainFinder, Cell 153:666–677 (added 2026-12-23)

**Opened:** publisher PDF with the Extended Experimental Procedures (ars.els-cdn.com, supplementary file 8, 57 pages) and the author
manuscript PMC3690918 (NCBI BioC API). **Authority rank:** 1. Formulas read from the page images (Figures 2B, S2C, S2E).

1. "P_XY = 1 − (1 − 2μ_local)^L"; "μ_local = μ_global ρ"; ρ: "dividing the genome into 1Mb windows and counting the number of tumors with
   one or more breaks within a given window"; neighbours "within 1Mb of each other".
2. Neighbours are linked when P is rejected "with control of the false-discovery rate at 10⁻²".
3. Bridges: breakpoint "within 8 SNP probes of the boundary"; ends "not fused to each other"; reads "point towards" the deletion.
4. Cycles: "tests the pairwise products of all P_XY values within a cycle … with control of the family-wise error rate (FWER; [Holm, 1979]) at 10⁻²".
5. Competing bridges: share no breakpoint; the overlap "must demonstrate a consistently lower copy number"; the combination with the most breakpoints;
   "If multiple optimal interpretations exist, only bridges that are included in all of these interpretations are kept."
6. Chain: "a 'chain' with two or more other rearrangements"; "Chromoplectic chains of five or more rearrangements".
7. Genes: "at least partially within a deletion bridge in the chain or within 10 kb of a copy-neutral rearrangement in the chain".

**Program:** not obtainable (broadinstitute.org/cancer/cga/chainfinder answers 403; the archive host is outside the session network). Oracle:
`tools/review/oracles/B25/sv_chainfinder_oracle.py`, written from the text by the same author as the C#, but with a different algorithm
(all cycles and all compatible bridge sets enumerated; networkx, statsmodels, mpmath). 4,500 random tumours (32,371 cycles, 16,496 accepted;
27,287 pairs; 3,580 candidate bridges, 2,906 competing): chains, linked pairs and bridges identical, P within 7e-16. This confirms
the search and the arithmetic, not the reading of the open points (algorithm document §5.5).

### Not reachable

Korbel & Campbell 2013 full text (publisher answers HTTP 403). The K&C criteria are quoted from the review above and from [2].

---

## Documented Corner Cases and Failure Modes

### From Korbel & Campbell 2013 / PMC3861665

1. **Clustering necessary but not sufficient:** a cluster of breakpoints alone does not establish chromothripsis; the oscillating-CN and randomness criteria must also hold. A profile with clustered breakpoints but progressively rising CN (>2 ascending states, gradual amplification) is NOT chromothripsis (it suggests BFB / progressive amplification).
2. **Too few segments:** fewer than the screening minimum of oscillating CN changes / adjacent oscillating segments cannot be called chromothripsis (insufficient evidence).

### From Cortés-Ciriano 2020

1. **Confidence tiers:** 4–6 oscillating segments → low-confidence; ≥7 → high-confidence. Below 4 → not called.
2. **Focal-SV minimum:** events with <6 SVs are excluded from chromothripsis calling.

---

## Test Datasets

### Dataset: Korbel & Campbell screening threshold (oscillating CN changes)

**Source:** Korbel & Campbell 2013 via PMC3861665; first-pass cutoff: PMC3861665 itself.

| Parameter | Value |
|-----------|-------|
| Minimum oscillating CN changes (first-pass screen) | 10 |
| Canonical number of CN states | 2 |
| Breakpoint clustering null | exponential inter-breakpoint distances |

### Dataset: Cortés-Ciriano 2020 segment / SV thresholds

**Source:** Cortés-Ciriano et al. 2020, Nat Genet 52:331–341 (PMC7058534).

| Parameter | Value |
|-----------|-------|
| High-confidence adjacent oscillating segments | ≥ 7 |
| Low-confidence adjacent oscillating segments | 4–6 |
| Fraction of segments oscillating between two states (canonical) | > 60% |
| Minimum clustered intrachromosomal SVs | 6 |

### Dataset: Hand-constructed two-state oscillating CN profile (worked example)

**Source:** Derived from criterion B (two-state oscillation) + the ≥10 oscillation screen (Korbel & Campbell 2013 / PMC3861665).

| Profile (per-segment integer CN) | Oscillation count | States | Expected |
|-----------|-------|--------|----------|
| 2,1,2,1,2,1,2,1,2,1,2 (11 segments) | 10 | {1,2} (2 states) | Chromothripsis (10 ≥ 10, 2 states) |
| 2,1,2,1,2,1 (6 segments) | 5 | {1,2} | NotComplex (5 < 10) |
| 1,2,3,1,2,3,1,2,3,1,2 (staircase) | 10 changes, longest two-state run 2 | {1,2,3} | NotComplex (no run of ≥ 4 two-state segments, the lowest published tier) |
| 2,3,4,5,6,7 (monotone rising) | 5 changes, longest two-state run 2 | 6 states | NotComplex (progressive amplification, not 2-state oscillation) |

---

## Assumptions

1. **Screen only:** `OscillationCount` counts copy-number changes between neighbouring segments (first-pass screen, ≥ 10). The confidence
   tier uses the longest run of contiguous segments alternating between two states, as in Cortés-Ciriano et al. (corrected 2026-12-23;
   the change count was used before).
2. The former assumption "clustered = CV > 1" is withdrawn: 26–37 % of random breakpoint sets exceed it. The Kolmogorov–Smirnov test
   against the exponential null decides, CV gives the direction.
3. Choices not stated in the sources are listed in the algorithm document §5.4.

---

## Recommendations for Test Coverage

1. **MUST Test:** Two-state oscillating profile with exactly 10 transitions → classified Chromothripsis. — Evidence: Korbel & Campbell 2013 criterion B + ≥10 first-pass screen (PMC3861665).
2. **MUST Test:** Profile with 5 transitions → NotComplex (below 10 screen). — Evidence: PMC3861665.
3. **MUST Test:** Monotone rising CN (no reversals, >3 states) → NotComplex even if many segments. — Evidence: two-state hallmark, criterion B.
4. **MUST Test:** Oscillation counting matches per-segment state-transition count on hand inputs. — Evidence: PMC3861665 / Korbel & Campbell.
5. **MUST Test:** SV burden below 6 → not eligible for chromothripsis (focal exclusion). — Evidence: Cortés-Ciriano 2020.
6. **SHOULD Test:** Confidence tier ≥7 oscillating segments → high vs 4–6 → low. — Rationale: Cortés-Ciriano 2020 tiering.
7. **SHOULD Test:** Breakpoint clustering (p < 0.05 and CV > 1) flagged, regular spacing (CV≈0) not flagged. — Rationale: exponential null (Korbel & Campbell).
8. **COULD Test:** Empty / null / single-segment inputs handled with explicit validation. — Rationale: API robustness.

---

## References

1. Korbel JO, Campbell PJ. (2013). Criteria for Inference of Chromothripsis in Cancer Genomes. Cell 152(6):1226–1236. https://doi.org/10.1016/j.cell.2013.02.023 (PMID 23498933)
2. Cortés-Ciriano I, Lee JJ-K, Xi R, et al. (2020). Comprehensive analysis of chromothripsis in 2,658 human cancers using whole-genome sequencing. Nature Genetics 52:331–341. https://doi.org/10.1038/s41588-019-0576-7 (PMCID PMC7058534)
3. Magrangeas F, Avet-Loiseau H, Munshi NC, Minvielle S. (2011). Chromothripsis identifies a rare and aggressive entity among newly diagnosed multiple myeloma patients. Blood 118(3):675–678. https://doi.org/10.1182/blood-2011-03-344069 (PMC3142904; opened 2026-12-23: describes 10 cases, gives no copy-number-change threshold)
4. Zhang C-Z et al. 2013. Chromothripsis and beyond: rapid genome evolution from complex chromosomal rearrangements. Genes & Development 27:2513–2530. https://pmc.ncbi.nlm.nih.gov/articles/PMC3861665/ (review stating the Korbel & Campbell criteria)

---

## Change History

- **2026-06-15**: Initial documentation (ONCO-SV-001).
- **2026-12-23**: ChainFinder (Baca et al. 2013) added.
- **2026-12-23**: Review campaign B25: Supplementary Note, ShatterSeek and gGnome added; cross-checks; citation of PMC3861665 corrected (was "Maher & Wilson").
