# Metabolic Pathway Enrichment (Over-Representation Analysis)

| Field | Value |
|-------|-------|
| Algorithm Group | Metagenomics |
| Test Unit ID | META-PATHWAY-001 |
| Related Projects | Seqeron.Genomics.Metagenomics |
| Implementation Status | Framework |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Pathway over-representation analysis (ORA) tests whether a query gene set (e.g. predicted or
differential genes from a metagenome) contains more members of a given metabolic pathway than would be
expected by chance, given a background gene universe. For each caller-supplied pathway it returns the
right-tail hypergeometric p-value P(X ≥ overlap). This is an exact (non-heuristic, non-randomized)
probability computed from the hypergeometric distribution [1][2]. Pathway-to-gene definitions are NOT
hard-coded — KEGG/MetaCyc are large curated databases — so the caller supplies the pathway membership
and the implementation supplies the statistics; this is a *Framework* algorithm.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Functional annotation assigns genes to pathways/terms (GO, KEGG, MetaCyc). ORA then asks, per pathway,
whether the query is enriched for that pathway relative to a background distribution, ranking pathways
by significance [1].

### 2.2 Core Model

The number of query genes falling in a pathway follows a hypergeometric distribution (sampling without
replacement). With N = background size, M = pathway size, n = query size, x = overlap, the
over-representation (upper-tail) p-value is [1][2]:

```
P(X ≥ x) = 1 − Σ_{i=0}^{x−1}  C(M,i) · C(N−M, n−i) / C(N, n)
```

The hypergeometric is preferred over the binomial because it models sampling without replacement, which
is more accurate for finite gene universes [1].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Genes are drawn uniformly at random from the background without replacement | p-values mis-calibrated if genes are not exchangeable (e.g. length/expression bias) |
| ASM-02 | Background universe is the correct reference set | A wrong/over-broad background inflates or deflates significance |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | 0 ≤ p-value ≤ 1 | It is a probability; result is clamped to [0, 1] [1] |
| INV-02 | x = 0 ⇒ p-value = 1 | Empty upper sum: 1 − 0 = 1 [2] |
| INV-03 | M = 0 or n = 0 ⇒ P(X ≥ x) = 0 for x ≥ 1 | X = 0 surely (SciPy `hypergeom.sf`, R `phyper`) |
| INV-04 | P(X ≥ x) is invariant under swapping M ↔ n | Symmetry of the hypergeometric distribution |
| INV-05 | Pathways returned ascending by p-value | Significance ranking [1] |

### 2.5 Comparison with Related Methods

| Aspect | Hypergeometric ORA | GSEA (rank-based) |
|--------|--------------------|-------------------|
| Input | Discrete query set + background | Full ranked gene list |
| Threshold dependence | Requires a query cut-off | Threshold-free |
| Test | Exact hypergeometric tail | Enrichment-score permutation |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| queryGenes | IEnumerable&lt;string&gt; | required | Genes of interest | de-duplicated (ordinal); genes outside the background are discarded |
| pathwayDatabase | IReadOnlyDictionary&lt;string, IReadOnlyCollection&lt;string&gt;&gt; | required | Pathway id → member genes (caller-supplied) | each value de-duplicated |
| backgroundGenes | IEnumerable&lt;string&gt;? | null | Background universe | if null/empty → union of pathway members |
| options | PathwayEnrichmentOptions? | null | MinPathwaySize (0), MaxPathwaySize (unlimited), RestrictBackgroundToAnnotated (false), CorrectOverAllPathways (false) | see §5.2 |
| x, bigN, bigM, n | int | required (HypergeometricUpperTail) | overlap, N, M, n | integers |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| Pathway | string | Pathway id |
| Overlap | int | Query genes in the pathway (x) |
| PathwaySize | int | Pathway members within the background (M) |
| QuerySize | int | Distinct query genes within the background (n) |
| BackgroundSize | int | Background universe size (N) |
| PValue | double | Right-tail hypergeometric P(X ≥ Overlap) |
| AdjustedPValue | double | adjusted p-value (`options.PAdjustMethod`, default Benjamini-Hochberg); 1 for an untested (zero-overlap) pathway |
| QValue | double | Storey q-value over the same tests; 1 for an untested pathway, NaN when π0 cannot be estimated |

### 3.3 Preconditions and Validation

`queryGenes` and `pathwayDatabase` null → `ArgumentNullException`. Empty pathway database → empty list.
Gene matching is ordinal, case-sensitive. Query and pathway genes outside the background are discarded.
`HypergeometricUpperTail` returns 1 when x is not above the smallest possible count (so for x ≤ 0), 0 when
x > min(n, M), and throws `ArgumentOutOfRangeException` for negative counts or M, n > N.

## 4. Algorithm

### 4.1 High-Level Steps

1. Build the background set (defaulting to the union of pathway members when none supplied) and the
   distinct query genes within it.
2. For each pathway: intersect its members with the background (M), count overlap with the query (x).
3. Compute P(X ≥ x) via `HypergeometricUpperTail`.
4. Adjust the p-values of the pathways with x > 0 (`p.adjust`, default Benjamini-Hochberg), compute their q-values
   (π0 × Benjamini-Hochberg); sort ascending by p-value.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

The tail is computed by the canonical `StatisticsHelper.HypergeometricUpperTail` (Loader saddle-point pmf
for one term, neighbour ratios for the rest); the adjustment by `StatisticsHelper.AdjustPValues` and the
q-values by `StatisticsHelper.StoreyQValues`. `options.Pi0Method`: `FixedLambda` (default) is clusterProfiler's
`qvalue(p, lambda = 0.05)` (enrichit 0.2.8 `calculate_qvalue`, including q = 0 / 1 for all p = 0 / 1); `Smoother`
and `Bootstrap` are `qvalue::pi0est` of qvalue 2.15.0, which stops (q = NaN) when the largest p-value is below 0.95
and uses π0 = 1 for a non-positive estimate (oracle `tools/review/oracles/B17/multiple_testing_oracle.py`).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| FindPathwayEnrichment | O(P · (M̄ + x̄)) + O(P log P) sort | O(N) | P pathways; M̄ avg members; x̄ avg query size |
| HypergeometricUpperTail | O(min(n, M) − x) at most | O(1) | terms follow by ratio from the first |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MetagenomicsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs)

- `MetagenomicsAnalyzer.FindPathwayEnrichment(queryGenes, pathwayDatabase, backgroundGenes?, options?)`: per-pathway ORA, BH-adjusted, sorted by p-value.
- `MetagenomicsAnalyzer.HypergeometricUpperTail(x, bigN, bigM, n)`: core right-tail probability P(X ≥ x).

### 5.2 Current Behavior

Query and pathway genes are intersected with the background, so n, M and the overlap are measured in the
sampled universe [3][4][5]. A supplied background is used as given (GO::TermFinder, GOATOOLS, GSEApy);
`RestrictBackgroundToAnnotated` reproduces the clusterProfiler default `intersect(annotated, universe)` [3].
Benjamini-Hochberg runs over the pathways that share a gene with the query (clusterProfiler [3]);
`CorrectOverAllPathways` includes all reported pathways (GOATOOLS [4]). Size limits act on M before the
correction; clusterProfiler's defaults are 10 and 500, here there are none unless given.
With the matching options the rows equal enrichit 0.2.8 `ora_gson`
(`tools/review/oracles/B17/pathway_enrichment_oracle.py`). This is not a substring/pattern-search
task, so the repository suffix tree is **not applicable** (operations are set membership and arithmetic).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- The right-tail hypergeometric p-value `P(X ≥ x) = 1 − Σ_{i=0}^{x−1} C(M,i)·C(N−M,n−i)/C(N,n)` [1][2].
- Sampling without replacement (hypergeometric, not binomial) [1].
- Per-pathway p-values ranked ascending [1].
- Discarding of query genes outside the background [3][4][5].
- Benjamini-Hochberg adjustment [3][6].

**Intentionally simplified:**

- Default background = union of pathway members when none is supplied; **consequence:** the user must
  pass an explicit background for a genome-wide N (the cited sources require a caller-defined background).

**Not implemented:**

- Built-in KEGG/MetaCyc pathway definitions; **users should rely on:** supplying pathway membership.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Default background union | Assumption | Changes N when no background passed | accepted | ASM-02; tested in S1 |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Overlap x = 0 | p-value = 1.0 | Empty upper sum (INV-02) [2] |
| M = 0 or n = 0, x ≥ 1 (direct call) | p-value = 0 | X = 0 surely (INV-03) |
| No query gene in the background | every p-value = 1 | x = 0 |
| Empty pathway database | empty result list | Nothing to test |
| Null query or database | ArgumentNullException | Contract |
| Duplicate query genes | counted once | Set semantics |

### 6.2 Limitations

No built-in pathway databases; `FindPathwayEnrichment` assumes gene exchangeability (for length or other
selection bias use `FindPathwayEnrichmentLengthBiased`, §7). Not a search algorithm — suffix tree not applicable.

## 7. Examples and Related Material

### 7.1 Worked Example

**Numerical walk-through (PNNL §8.2 [2]):** N = 8000 background genes, a gene set of M = 400, a query of
n = 100, overlap x = 20. `HypergeometricUpperTail(20, 8000, 400, 100)` = 7.884747×10⁻⁸ ≈ 7.88×10⁻⁸,
matching the published value.

**API usage example:**

```csharp
var query = new[] { "g1", "g2", "g3" };
var pathways = new Dictionary<string, IReadOnlyCollection<string>>
{
    ["P1"] = new[] { "g1", "g2", "g3", "g4", "g5" }
};
var background = new[] { "g1","g2","g3","g4","g5","g6","g7","g8","g9","g10" };
var results = MetagenomicsAnalyzer.FindPathwayEnrichment(query, pathways, background);
// results[0].PValue == HypergeometricUpperTail(3, 10, 5, 3) == 1.0/12
```

### 7.2 Applications and Use Cases

- **Metabolic capability profiling:** identify which pathways are over-represented among the genes a
  metagenome encodes, relative to a reference gene universe.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [MetagenomicsAnalyzer_FindPathwayEnrichment_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_FindPathwayEnrichment_Tests.cs) — covers `INV-01`..`INV-05`
- Evidence: [META-PATHWAY-001-Evidence.md](../../../docs/Evidence/META-PATHWAY-001-Evidence.md)
- Related algorithms: [Functional_Prediction](./Functional_Prediction.md)

## 8. References

Length-bias correction (§9): 7. Young MD, Wakefield MJ, Smyth GK, Oshlack A. 2010. *Genome Biology* 11:R14.
8. goseq 1.54.0 `R/{nullp,makespline,goseq}.R`; mgcv 1.9-1 `src/mgcv.c`, `R/{smooth.r,mgcv.r,gam.fit3.r}`;
BiasedUrn 2.0.11.


1. Boyle EI, Weng S, Gollub J, Jin H, Botstein D, Cherry JM, Sherlock G. 2004. GO::TermFinder — open
   source software for accessing Gene Ontology information and finding significantly enriched Gene
   Ontology terms associated with a list of genes. *Bioinformatics* 20(18):3710–3715.
   https://pmc.ncbi.nlm.nih.gov/articles/PMC3037731/ (DOI: 10.1093/bioinformatics/bth456)
2. PNNL Computational Mass Spectrometry. Proteomics Data Analysis in R/Bioconductor, §8.2
   Over-Representation Analysis. https://pnnl-comp-mass-spec.github.io/proteomics-data-analysis-tutorial/ora.html
3. Yu G. enrichit 0.2.8 (CRAN), `R/ora_gson.R`, `src/enrichit.cpp` — the ORA engine of clusterProfiler `enricher`.
4. GOATOOLS 1.6.11 `goatools/go_enrichment.py`; GSEApy 1.3.2 `gseapy/stats.py`.
5. Sherlock G. GO-TermFinder 0.86 `lib/GO/TermFinder.pm` (CPAN): genes outside a supplied population are discarded.
6. Benjamini Y, Hochberg Y. 1995. Controlling the false discovery rate. *J R Stat Soc B* 57:289-300 (as
   implemented by R `p.adjust(method="BH")` and SciPy `false_discovery_control`).

## 9. Length-Bias Correction (GOseq)

When the chance that a gene is selected depends on its length (RNA-seq and read-count based analyses), the
hypergeometric test favours pathways of long genes [7]. `FindPathwayEnrichmentLengthBiased(selectedGenes,
pathwayDatabase, geneLengths, options?)` ports `goseq(nullp(...), gene2cat = ...)` [8]:

1. **Probability weighting function** (`FitProbabilityWeightingFunction`, goseq `nullp`): a cubic regression spline
   with 6 knots at quantiles of the distinct lengths, fitted to the 0/1 selection indicator by penalised least squares
   under Fritsch-Carlson monotonicity constraints. The direction is the sign of the difference of the selection counts
   in the shortest and longest tenth; a decreasing trend is fitted on `1e10 − length`, an increasing one is anchored
   with an extra point (0, 0). The smoothing parameter is that of the unconstrained binomial GAM (mgcv UBRE, Newton
   search). Weights below 0.001 are shifted up to that floor.
2. Genes of unknown length (NaN) get the weight of the median-length gene. Genes in no pathway are removed unless
   `UseGenesWithoutCategory`.
3. **Test** per pathway (`options.Method`): `Wallenius` (default) - Wallenius noncentral hypergeometric distribution
   with odds w̄_in·(N−M)/(Σw − M·w̄_in), computed exactly by `StatisticsHelper.WalleniusHypergeometricProbabilities`;
   `Sampling` - weighted sampling without replacement, p = (count + 1)/(replicates + 1); `Hypergeometric`.
4. `PValue` = P(X ≥ x), `UnderRepresentedPValue` = P(X ≤ x), `AdjustedPValue` over all reported pathways (default BH).

**Agreement with the reference** (`tools/review/oracles/B17/goseq_oracle.R`, goseq 1.54.0, 400 random universes,
two seeds): weights within 3·10⁻⁵ relative, Wallenius p-values within 3·10⁻⁶, hypergeometric within 2·10⁻¹⁵,
sampling within 3.8 standard errors, **when goseq's one call of `mgcv::pcls` is replaced by the exact
`quadprog::solve.QP`** on the same matrices.

**Deviations from the unmodified package:**

- `mgcv::pcls` is not exact here: for a decreasing trend goseq starts it at the knot positions (about 10¹⁰) and it can
  return a solution with a much larger penalised residual than the optimum (also seen in a few increasing cases).
  In the same 400 universes 42 weight functions differ from the unmodified package by more than 0.1 % (p-values by up
  to 0.2). This port returns the optimum of the stated problem.
- A constant response (no gene or every gene selected) gives a constant weight function; goseq's solve then returns
  rounding noise around it, and it can fail with "Invalid value for odds".
- `Sampling` uses .NET's seeded generator, not R's.
- `goseq` also adds GO term names; not applicable to caller-supplied pathways. Length databases
  (`geneLenDataBase`) are not bundled: the caller supplies lengths.
