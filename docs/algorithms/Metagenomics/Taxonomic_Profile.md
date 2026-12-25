# Taxonomic Profile Generation

| Field | Value |
|-------|-------|
| Algorithm Group | Metagenomics |
| Test Unit ID | META-PROF-001 |
| Related Projects | N/A |
| Implementation Status | Reference |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Taxonomic profiling aggregates read-level classifications into a community-level summary of taxon abundance. In metagenomics, this converts per-read labels into a sample profile that can be interpreted biologically and summarized with diversity indices. The repository implementation generates abundance maps for selected taxonomic ranks and computes Shannon and Simpson diversity from species-level abundances. It reports all seven standard ranks by name, and per-taxon clade counts keyed by lineage (and taxon id) as Kraken / MetaPhlAn reports do.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Taxonomic profiling summarizes the composition of a microbial community by aggregating classifications over taxonomic ranks. This kind of profile is a common downstream representation in metagenomics because it translates large numbers of read-level assignments into interpretable abundance distributions and diversity summaries (Segata et al., 2012).

### 2.2 Core Model

For a taxon $i$ with count $c_i$, relative abundance is computed as:

$$
abundance_i = \frac{c_i}{\sum_{j=1}^{n} c_j}
$$

where the denominator excludes reads treated as unclassified by the profiling workflow.

The repository then computes species-level Shannon diversity (Shannon, 1948):

$$
H = -\sum_{i=1}^{S} p_i \ln(p_i)
$$

and Simpson concentration (Simpson, 1949):

$$
D = \sum_{i=1}^{S} p_i^2
$$

from the species-abundance map. Because the diversity helpers renormalise by the map's sum, $p_i = c_i / \sum_{species} c$ — i.e. diversity is computed on the species-level count table (reads that carry a species), exactly as scikit-bio `alpha.shannon` (natural log) and `alpha.dominance` on those counts (cross-checked 2026-09-28, scikit-bio 0.7.4: counts [5,3,2] → H = 1.0296530140645737, λ = 0.38). The value reported as `SimpsonDiversity` is Simpson's concentration λ, not Gini–Simpson 1 − λ.

**Denominator convention.** Relative abundances divide by classified reads (MetaPhlAn/Bracken-style relative abundance), not by total reads as in a Kraken report (`100·clade_count/total_seqs`, kraken2 `src/reports.cc`). The profile itself does not redistribute reads resolved only to a higher rank, so its lower-rank maps have clade-rooted (Kraken-report-like) semantics and may sum to less than 1; `EstimateBrackenAbundance` (section 5.4) does the Bracken re-estimation.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `TotalReads` equals the number of input classification records | The method materializes the full input and counts it before filtering |
| INV-02 | `ClassifiedReads` excludes records whose `Kingdom` is `Unclassified` or empty | Those records are filtered before abundance maps are built |
| INV-03 | `KingdomAbundance` sums to `1` when `ClassifiedReads > 0`; lower-rank maps do so only when every retained read has that rank populated | Each stored map divides retained rank counts by `classifiedReads`, but empty phylum/genus/species values are skipped before counting |
| INV-04 | Shannon and Simpson diversity are computed only from species-level abundances | The implementation passes `SpeciesAbundance.Values` into the diversity helpers |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `classifications` | `IEnumerable<TaxonomicClassification>` | required | Per-read taxonomic assignments to aggregate into a profile | Reads with `Kingdom == "Unclassified"` or empty kingdom are excluded from abundance denominators |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `KingdomAbundance` | `IReadOnlyDictionary<string, double>` | Relative abundances by kingdom |
| `PhylumAbundance` | `IReadOnlyDictionary<string, double>` | Relative abundances by phylum |
| `ClassAbundance`, `OrderAbundance`, `FamilyAbundance` | `IReadOnlyDictionary<string, double>` | Relative abundances by class, order, family |
| `Clades` | `IReadOnlyList<CladeAbundance>` | One row per distinct taxon and rank: `Rank`, `Name`, `Lineage` (MetaPhlAn `k__…\|p__…` form), `TaxonId` (with a taxonomy), `ReadCount`, `Abundance` |
| `GenusAbundance` | `IReadOnlyDictionary<string, double>` | Relative abundances by genus |
| `SpeciesAbundance` | `IReadOnlyDictionary<string, double>` | Relative abundances by species |
| `ShannonDiversity` | `double` | Shannon diversity computed from species abundances |
| `SimpsonDiversity` | `double` | Simpson concentration computed from species abundances |
| `TotalReads` | `int` | Total number of input classification records |
| `ClassifiedReads` | `int` | Number of records retained after the unclassified filter |

### 3.3 Preconditions and Validation

Empty input returns a profile with `TotalReads = 0`, `ClassifiedReads = 0`, empty abundance maps, and zero diversity metrics. Records whose `Kingdom` is `Unclassified` or empty are excluded entirely from abundance denominators. Empty phylum, genus, and species values are excluded from their rank-specific maps even for otherwise classified reads.

## 4. Algorithm

### 4.1 High-Level Steps

1. Materialize the input classifications and count them as `TotalReads`.
2. Filter out records whose kingdom is `Unclassified` or empty.
3. Count classified reads by each of the seven standard ranks (by name), and by distinct taxon (lineage, plus taxon id when a taxonomy is supplied).
4. Convert each rank count dictionary into relative abundances using `ClassifiedReads` as the denominator.
5. Compute Shannon and Simpson diversity from the species-abundance values.
6. Return the aggregated `TaxonomicProfile` record.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

The implementation stores seven name-keyed abundance maps and the `Clades` list. Empty rank strings are skipped. To avoid division by zero, the code uses `1` as an internal denominator when `ClassifiedReads = 0`, but the corresponding count dictionaries are empty in that case, so the emitted abundance maps remain empty.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `GenerateTaxonomicProfile` | `O(n)` | `O(t)` | `n` = number of classifications, `t` = number of unique taxa retained across stored ranks |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MetagenomicsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs)

- `MetagenomicsAnalyzer.GenerateTaxonomicProfile(IEnumerable<TaxonomicClassification>)`: Aggregates read-level classifications into a `TaxonomicProfile`; clades keyed by lineage.
- `MetagenomicsAnalyzer.GenerateTaxonomicProfile(IEnumerable<TaxonomicClassification>, TaxonomyTree)`: the same, clades keyed by taxon id (ranks taken from the taxonomy).
- MCP `taxonomic_profile` (optional `taxonomy`).

### 5.2 Current Behavior

The current implementation filters reads on the `Kingdom` field only and then aggregates the seven standard ranks. Species diversity is computed over the distinct species clades, so homonymous species are not merged. Because empty lower-rank values are skipped before counting but the denominator remains `ClassifiedReads`, lower-rank abundance maps can sum to less than `1` when some retained reads are missing that rank. Diversity metrics are computed exclusively from species-level abundances, and Shannon uses the natural logarithm through the shared helper method.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Relative abundance as count divided by the total number of retained classified reads.
- Shannon diversity from species-level proportions.
- Simpson concentration from species-level proportions.

**Intentionally simplified:**

- Diversity is computed only at the species level; **consequence:** the API does not expose analogous diversity metrics for higher taxonomic ranks.

**Not implemented:**

- (none)

### 5.4 Bracken re-estimation

Lu et al. 2017 (PeerJ Comput. Sci. 3:e104), ported from jenniferlu717/Bracken:

1. `BuildBrackenKmerDistribution(references, database, taxonomy, k, readLength)` (`kmer2read_distr` + `generate_kmer_distribution.py`): every read-length window of every reference is classified as Kraken would, giving P(node | genome). `ParseBrackenKmerDistribution` reads an existing `databaseNmers.kmer_distrib` file.
2. `EstimateBrackenAbundance(directReads, taxonomy, distribution, level = "S", threshold = 10)` (`est_abundance.py`): level taxa with fewer than `threshold` clade reads are dropped; reads at each higher node t are split over the genomes G below the level with P(G | t) ∝ P(t | G)·P(G), P(G) ∝ G's direct reads / P(G | G); shares are summed to the level. `level: null` is `--estimate`. It returns the abundance table and the re-estimated report.

`directReads` are the reads assigned to each taxon id, e.g. `classifications.Where(c => c.MatchedKmers > 0).GroupBy(c => c.TaxonId)`.

Behaviour reproduced from the reference: a node deeper than the level whose lineage has no node of the level is assigned to the preceding level taxon in report order; sibling order is clade reads descending, then taxon id (Kraken does not define the tie order). Upstream `-e` with an explicit `-t` crashes (string comparison); here both work together.

Cross-check (`tools/review/oracles/B17/bracken_oracle.py`, unmodified upstream programs): 150 databases (24705 distribution records), 1079 estimations (3830 rows, 16860 report lines): 0 mismatches; 121 inputs on which the script fails also fail here. MCP tools: `build_bracken_distribution`, `estimate_bracken_abundance`.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty input | `TotalReads = 0`, `ClassifiedReads = 0`, empty abundance maps, zero diversity | Early return through empty count dictionaries and zero diversity helpers |
| All reads unclassified | `ClassifiedReads = 0`, empty abundance maps, zero diversity | All records are removed by the kingdom filter |
| Single species after filtering | `ShannonDiversity = 0`, `SimpsonDiversity = 1` | One-category species distribution |
| Same name at the same rank in two lineages | Summed in the name-keyed maps, separate rows in `Clades` | Kraken / Bracken report per taxon id |
| Missing phylum, genus, or species values | Missing rank is excluded from that rank's abundance map, so that map can sum to less than `1` | Empty keys are filtered before each map is materialized while the denominator remains `ClassifiedReads` |

### 6.2 Limitations

The profile is only as informative as the upstream classifications. It computes diversity only from species-level abundances rather than exposing diversity summaries for every rank. Intermediate (non-standard) ranks are not reported. The clade counts and lineage rows equal KrakenTools `make_kreport.py` / `kreport2mpa.py` on 150 random taxonomies with homonyms (8124 clades, 0 mismatches; `tools/review/oracles/B17/profile_oracle.py`). The profile's classified/unclassified split depends on the `Kingdom` field produced upstream by `ClassifyReads`.

## 7. Examples and Related Material

- [META-PROF-001](../../../tests/TestSpecs/META-PROF-001.md) documents the repository's taxonomic profile test specification.
- [Taxonomic_Classification.md](./Taxonomic_Classification.md) documents the upstream read-classification algorithm.
- [Alpha_Diversity.md](./Alpha_Diversity.md) documents the diversity metrics reused here.
- [Beta_Diversity.md](./Beta_Diversity.md) documents pairwise between-sample diversity metrics.

## 8. References

1. Shannon, C. E. 1948. A Mathematical Theory of Communication. Bell System Technical Journal.
2. Simpson, E. H. 1949. Measurement of Diversity. Nature.
3. Segata, N., et al. 2012. Metagenomic microbial community profiling using unique clade-specific marker genes. Nature Methods. doi:10.1038/nmeth.2066.
4. Wood, D. E., Lu, J., Langmead, B. kraken2 `src/reports.cc` (report percentage = clade reads / total sequences; rank codes D = superkingdom/domain, K = kingdom). https://raw.githubusercontent.com/DerrickWood/kraken2/master/src/reports.cc
5. scikit-bio 0.7.4 `skbio/diversity/alpha/_base.py` (`shannon`, `dominance`). https://raw.githubusercontent.com/scikit-bio/scikit-bio/main/skbio/diversity/alpha/_base.py
6. Wikipedia contributors. Metagenomics. Wikipedia. https://en.wikipedia.org/wiki/Metagenomics
