---
name: bio-phylo-popgen
description: >-
  Build phylogenetic trees and compute population-genetics statistics with
  Seqeron (MCP tools OR the C# API). Phylogenetics: distance matrices
  (p-distance / Jukes-Cantor / Kimura-2P / Hamming), tree construction
  (Neighbor-Joining, UPGMA), Newick parse/serialize, tree stats (depth, length,
  leaves, node depths, MRCA, patristic + rooted/unrooted Robinson-Foulds distance),
  bootstrap support (Felsenstein, transfer/TBE + transfer index), consensus trees
  (strict / majority-rule / extended). Population genetics: allele/genotype
  frequencies (biallelic and multi-allelic), minor allele frequency (MAF) + MAF
  filtering, Hardy-Weinberg equilibrium (chi-square, exact, X-linked,
  multi-allelic), Fst / F-statistics (Wright, Hudson, Weir-Cockerham, Nei Gst),
  nucleotide diversity (π), Watterson's θ, Tajima's D, observed/expected
  heterozygosity, linkage disequilibrium (D'/r²) + haplotype blocks, runs of
  homozygosity / inbreeding, selection scans (iHS, nSL, iHH12, XP-EHH, Rsb,
  EHH), ancestry (supervised + unsupervised ADMIXTURE). Triggers: "build a tree", "make a
  phylogeny / dendrogram from these sequences", "neighbor-joining / UPGMA tree",
  "distance matrix", "compute Fst", "test Hardy-Weinberg / HWE", "nucleotide
  diversity of this population", "Tajima's D", "linkage disequilibrium", "MAF
  filter". Servers: phylogenetics + population.
allowed-tools: Read, Bash, Grep, Glob
---

# bio-phylo-popgen — phylogeny + population genetics

Routing + orchestration skill for the **Phylogenetics** (18) and **Population** (37) servers = **55 tools**.
It picks the right tool for a tree-building or popgen question and gives a **dual-mode** recipe
(MCP tool calls **and** the equivalent `Seqeron.Genomics` C# `Method ID`s).

- **Rigor is delegated.** Parse-with-a-tool, envelope, provenance, cross-check, units/0-based
  coordinates, and the alpha / not-for-clinical-use caveat are owned by **`bio-rigor`** — it applies
  here by default; do not restate its rules.
- **Don't know the tool name?** Use **`seqeron-discovery`**
  (`python3 scripts/skills/find-tool.py <kw> --server phylogenetics|population`) — never guess.
- **Point, don't duplicate.** Full I/O schemas live in `docs/mcp/tools/{phylogenetics,population}/*.md`;
  algorithm invariants in `docs/algorithms/{Phylogenetics,Population_Genetics}/*.md`. This skill
  links, it does not copy.

## Decision guide — which tool for which question

| Question | Tool ([MCP] / `Method ID`) |
|---|---|
| Build a tree **from aligned sequences** (distance + NJ/UPGMA in one step) | `build_phylogenetic_tree` / `PhylogeneticAnalyzer.BuildTree` |
| Build a tree **from a precomputed distance matrix** | `build_tree_from_matrix` / `PhylogeneticAnalyzer.BuildTreeFromMatrix` |
| Pairwise **distance matrix** of aligned seqs | `distance_matrix` / `PhylogeneticAnalyzer.CalculateDistanceMatrix` |
| Evolutionary **distance between two** aligned seqs | `pairwise_distance` / `PhylogeneticAnalyzer.CalculatePairwiseDistance` |
| **Serialize / parse** Newick | `to_newick` / `.ToNewick` · `parse_newick` / `.ParseNewick` |
| Tree **stats** (height / total length / leaves) | `tree_depth` `.GetTreeDepth` · `tree_length` `.CalculateTreeLength` · `tree_leaves` `.GetLeaves` · per-node depth (Bio.Phylo `depths()`) `node_depths` `.GetNodeDepths` |
| **MRCA** / path length between taxa | `mrca` `.FindMRCA` · `patristic_distance` `.PatristicDistance` |
| **Compare two trees** (topology distance) | rooted `robinson_foulds_distance` `.RobinsonFouldsDistance` · unrooted + normalized `unrooted_robinson_foulds_distance` `.CalculateUnrootedRobinsonFoulds` / `.CalculateNormalizedUnrootedRobinsonFoulds` |
| **Clade support** (resampling) | `bootstrap_support` `.Bootstrap` (Felsenstein or TBE, codon blocks) · `transfer_bootstrap_support` `.TransferBootstrapSupport` (TBE from replicate trees you supply) · `transfer_bootstrap_statistics` `.TransferBootstrapStatistics` (booster average transfer distance per branch + transfer index per taxon) |
| **Consensus tree** of replicate / candidate trees (strict, majority-rule p, extended) | `consensus_tree` `.ConsensusTree` |
| **Allele frequencies** from genotype counts · **any number of alleles** | `allele_frequencies` `.CalculateAlleleFrequencies(AA,Aa,aa)` · `multiallelic_allele_frequencies` `.CalculateAlleleFrequencies(calls)` |
| **MAF** from a genotype vector · **multi-allelic MAF** · **filter** variants by MAF | `minor_allele_frequency` `.CalculateMAF` · `multiallelic_minor_allele_frequency` `.CalculateMultiallelicMAF` · `filter_variants_by_maf` `.FilterByMAF` |
| **Observed heterozygosity** from individuals' genotypes | `observed_heterozygosity` / `.CalculateObservedHeterozygosity` |
| **Hardy-Weinberg** equilibrium (biallelic · X-linked · multi-allelic) | `hardy_weinberg_test` `.TestHardyWeinberg` · `hardy_weinberg_x_test` `.TestHardyWeinbergXLinked` · `hardy_weinberg_multiallelic_test` `.TestHardyWeinbergMultiallelic` |
| **Fst** (two pops) · **F-statistics** (Fis/Fit/Fst) · **pairwise Fst matrix** | `fst` `.CalculateFst` · `f_statistics` `.CalculateFStatistics` · `pairwise_fst` `.CalculatePairwiseFst` |
| **Fst for ≥2 pops from genotypes** (Weir & Cockerham, multi-allelic) · **Nei Gst / G'st / Jost D** | `weir_cockerham_fst` `.CalculateWeirCockerham` · `nei_gst` `.CalculateNeiGst` |
| **Nucleotide diversity π** · **Watterson's θ** · all diversity stats in one pass | `nucleotide_diversity` `.CalculateNucleotideDiversity` · `wattersons_theta` `.CalculateWattersonTheta` · `diversity_statistics` `.CalculateDiversityStatistics` |
| **Tajima's D** (neutrality) | `tajimas_d` / `.TestTajimasD` (`.CalculateTajimasD`) |
| **Linkage disequilibrium** (D'/r²) · **haplotype blocks** | `linkage_disequilibrium` `.CalculateLD` · `haplotype_blocks` `.FindHaplotypeBlocks` |
| **Runs of homozygosity** · **inbreeding F_ROH** | `runs_of_homozygosity` `.FindROH` / `.FindROHConsecutive` · `inbreeding_from_roh` `.CalculateInbreedingFromROH` |
| **iHS** from phased haplotypes · from EHH curves · unphased · **standardize** · **window scan** | `ihs_from_haplotypes` `.CalculateIHS(haplotypes…)` · `integrated_haplotype_score` `.CalculateIHS(ehh0,ehh1,…)` · `ihs_unphased` `.CalculateUnphasedIHS` · `standardize_ihs` `.StandardizeIHS` · `scan_ihs_windows` `.ScanForSelection(scores…)` |
| **EHH** · **EHH decay** · **nSL** · **iHH12** | `ehh` `.CalculateEhh` · `ehh_decay` `.CalculateEhhDecay` · `nsl_from_haplotypes` `.CalculateNsl` · `ihh12_from_haplotypes` `.CalculateIhh12` |
| **Cross-population** scans (XP-EHH, Rsb) · **rehh** scan | `xpehh_scan` `.ScanXpEhh` · `rehh_cross_population` `.CompareRehhPopulations` · `rehh_scan` `.ScanRehh` |
| **Region-level selection signals** from precomputed statistics | `scan_selection_signals` / `.ScanForSelection(regions…)` |
| **Ancestry** proportions: reference panel · no panel | `estimate_ancestry` `.EstimateAncestry` / `.EstimateAncestryBootstrap` · `estimate_ancestry_unsupervised` `.EstimateAncestryUnsupervised` / `.EstimateAncestrySupervised` (`populationLabels`) / `.CrossValidateAncestry` (choose K) |

Rule of thumb: **UPGMA** → rooted, ultrametric (assumes a molecular clock); **Neighbor-Joining** → unrooted,
no clock assumption (prefer for real divergence data). Distance model: `Hamming`/`PDistance` for closely
related seqs; `JukesCantor`/`Kimura2Parameter` correct for multiple hits but are saturated at
`p ≥ 0.75` (MCP: `distance: null`, `status: "saturated"`; no comparable site: `"undefined"`; C#: +∞ / NaN). Default distance model is `JukesCantor`, default tree method is `UPGMA`. `U` is read as `T`.

**Undefined results are not zero.** MCP returns `null` (C#: `NaN`) when a statistic is undefined: all-zero genotype
counts (`allele_frequencies`), no called genotype (MAF, observed heterozygosity), Tajima's D with `n < 4` or `S = 0`,
monomorphic LD pairs, Fst without variation. A non-finite *input* (NaN/∞ frequency, count, bound) now **throws** an
error with the documented message instead of being silently accepted.

## Canonical dual-mode pipelines

Method IDs on the `PopulationGeneticsAnalyzer` / `PhylogeneticAnalyzer` classes. Full param/return
schemas are in the linked per-tool docs — do not guess parameters.

### (a) Aligned sequences → distance matrix → NJ/UPGMA tree → Newick + stats
1. **[MCP]** `build_phylogenetic_tree`(sequences={name→alignedSeq}, distanceMethod=`JukesCantor`, treeMethod=`NeighborJoining`) → `newick`, `taxa`, `distanceMatrix`, `method`.
2. **[MCP]** `tree_length`(newick) + `tree_depth`(newick) + `tree_leaves`(newick) → tree summary.
- **[C# API]** `PhylogeneticAnalyzer.BuildTree(sequences, distanceMethod, treeMethod)` → `.CalculateTreeLength / .GetTreeDepth / .GetLeaves`.
- **Cross-check:** run `distance_matrix`(alignedSequences, method) independently and confirm it equals the `distanceMatrix` echoed by `build_phylogenetic_tree`; or feed that matrix to `build_tree_from_matrix` and compare the Newick.
```
Provenance
1) build_phylogenetic_tree(distanceMethod=JukesCantor, treeMethod=NeighborJoining) → newick, distanceMatrix
2) tree_length/tree_depth/tree_leaves(newick) → stats
Cross-check: distance_matrix(same method) == echoed distanceMatrix.
Envelope: none guarded. Caveat: alpha — validate before any decision use.
```

### (b) Genotype counts → allele/genotype frequencies → Hardy-Weinberg test
1. **[MCP]** `allele_frequencies`(homozygousMajor, heterozygous, homozygousMinor) → `majorFreq p`, `minorFreq q` (both `null` when all counts are zero).
2. **[MCP]** `hardy_weinberg_test`(variantId, observedHomozygousMajor, observedHeterozygous, observedHomozygousMinor, significanceLevel=0.05, `method`=`chisquare`|`exact`|`midp`) → `expectedHomozygousMajor/expectedHeterozygous/expectedHomozygousMinor`, `chiSquare`, `pValue`, `inEquilibrium`.
   `exact` is Wigginton et al. 2005 (as PLINK `--hardy`); prefer it for small counts or rare alleles.
3. **X-chromosome:** `hardy_weinberg_x_test`(maleA, maleB, femaleAA, femaleAB, femaleBB, method=`exact`|`midp`|`chisquare`) — Graffelman & Weir 2016; the null includes equal allele frequencies in males and females.
4. **More than two alleles:** `hardy_weinberg_multiallelic_test`(genotypeCounts lower-triangular, optional `maleAlleleCounts` for X, `method`=`exact` (Louis & Dempster full enumeration) | `montecarlo` (Guo & Thompson; `permutations`, `seed`)); `maxTables` bounds the exact enumeration (≤ 2e8, plus a 2e9-step budget for very many alleles); Monte Carlo needs `permutations × (2N + k) ≤ 1e9` (lower `permutations` above about 5000 individuals).
- **[C# API]** `.CalculateAlleleFrequencies(nAA,nAa,naa)` → `.TestHardyWeinberg(id,AA,Aa,aa,alpha,method)` · `.TestHardyWeinbergXLinked` · `.TestHardyWeinbergMultiallelic`.
- **Cross-check:** HWE-expected `2pqn` should use the same `p` from step 1; for `chisquare` `inEquilibrium` ⇔ `pValue ≥ α` (1 df χ²); the exact P-value is never smaller than the exact probability of the observed table.

### (c) Populations → Fst / F-statistics
1. **[MCP]** `fst`(population1=[{alleleFreq,sampleSize}…], population2=[…], `estimator`=`wright`|`hudson`) → `fst` (ratio of sums over loci; `null` when undefined). `hudson` is the sample-size-corrected estimator (Bhatia et al. 2013).
2. **[MCP]** (optional) `f_statistics`(pop1Name, pop2Name, variantData=[{hetObs1,n1,hetObs2,n2,alleleFreq1,alleleFreq2}…], `estimator`=`wright`|`weir_cockerham`) → `Fis`, `Fit`, `Fst`. Impossible heterozygote counts (not an integer count consistent with the frequency) are an error.
3. **≥2 populations, multi-allelic, from genotypes:** `weir_cockerham_fst`(loci → populations → `[allele1, allele2]`) → θ (Fst), F (Fit), f (Fis), per-locus a/b/c components; `nei_gst` (`estimator`=`neichesser`|`allelesampling`) → Ho, Hs, Ht, Dst, Gst, G'st (Hedrick), Jost D. Haploid data: `haploid=true` with genotypes `[allele]` (`.CalculateWeirCockerhamHaploid` / `.CalculateNeiGstHaploid`).
4. `pairwise_fst` → symmetric matrix over a set of populations (same `estimator`).
- **[C# API]** `.CalculateFst(pop1,pop2,estimator)` · `.CalculateFStatistics(...)` · `.CalculatePairwiseFst(...)` · `.CalculateWeirCockerham` · `.CalculateNeiGst`.
- Per-locus counts must match between the two populations (error 1001 otherwise). Fst=0 panmixia, 1 fixed difference.

### (d) Aligned population sample → nucleotide diversity / Tajima's D (neutrality)
1. **[MCP]** `diversity_statistics`(sequences=[aligned…], `missingData`=`complete_deletion`|`available_case`) → `nucleotideDiversity π`, `wattersonTheta`, `tajimasD`, `segregatingSites S`, `sampleSize n`, expected heterozygosity (biased and unbiased) — one pass.
   - `complete_deletion` (default): a column with a gap, N or ambiguity code in *any* sequence is dropped (ape/pegas default); `analyzedSites` is the number kept.
   - `available_case`: every column is kept with its observed alleles — π as pixy (differing / compared pairs, Korunes & Samuk 2021), θ and D as Bailey, Stevison & Samuk 2025 (no P-value).
   - `heterozygosityObserved` is always `null` for haploid sequences; use `observed_heterozygosity` on individuals' genotypes (`[[0,1],[1,1],…]`, negative allele = missing).
- **[C# API]** `.CalculateDiversityStatistics(sequences, MissingDataHandling)` · `.CalculateObservedHeterozygosity(calls)`.
- **Cross-check / split path:** `nucleotide_diversity` (π only, same `missingData`) and `wattersons_theta`(S,n,L); then `tajimas_d`(averagePairwiseDifferences=k̂=π·L, segregatingSites=S, sampleSize=n) — Tajima's D takes **k̂ (NOT per-site)**. D<0 excess rare variants (expansion/purifying); D>0 deficit (balancing/contraction). **`tajimasD` is `null` (C#: NaN) when `n < 4` or `S = 0`** (the variance is zero), not 0.

### (e) Genotype data → MAF filtering / linkage disequilibrium / blocks
1. **[MCP]** `minor_allele_frequency`(genotypes=[0/1/2…], negative = missing) → `maf` ∈ [0,0.5] (`null` with no called genotype); for several alleles `multiallelic_allele_frequencies`(genotypeCalls) → one frequency per allele index and `multiallelic_minor_allele_frequency`(genotypeCalls, definition=`second_most_common`|`non_major`); `filter_variants_by_maf`(variants, minMAF=0.01, maxMAF=0.5) → variants passing (filters on stored `alleleFrequency`, does NOT recompute; PLINK bound tolerance).
2. **[MCP]** `linkage_disequilibrium`(variant1Id, variant2Id, genotypes=[{geno1,geno2}…], distance) → `d`, `dPrime`, `haplotypeRSquared` from **maximum-likelihood (EM) haplotype frequencies** of the unphased genotypes, and `rSquared` = squared allele-count correlation (PLINK `--r2`); monomorphic/no-data values are `null`, not 0.
3. **[MCP]** `haplotype_blocks`(variants=[{variantId, position, genotypes}…], minMaf, strongLowCi, strongHighCi, recombinationHighCi, informativeFraction, maxSpan, founders, chromosomeX, males…) → blocks by the D′ confidence-interval rule of **Gabriel et al. 2002** (as Haploview / PLINK `--blocks`) with EM haplotype frequencies per block.
- **[C# API]** `.CalculateMAF(genotypes)` · `.CalculateMultiallelicMAF` · `.FilterByMAF(variants,min,max)` · `.CalculateLD(...)` · `.FindHaplotypeBlocks(variants, options)`.

### (f) Phased haplotypes → selection scans
1. **iHS:** `ihs_from_haplotypes`(haplotypes, positions, coreIndex, …) → unstandardized `ln(iHH_ancestral / iHH_derived)` (Voight 2006 sign), `derivedAlleleFrequency`; collect it over many SNPs and call `standardize_ihs`(scores=[{unstandardized, derivedAlleleFrequency}…], binCount) for the frequency-bin standardization, then `scan_ihs_windows`(standardizedScores, windowSize=50, extremeThreshold=2) for the proportion of |iHS|>2 per window. `ihs_unphased` takes genotype strings (0/1/2) instead.
2. **Haplotype structure:** `ehh`(haplotypes) for one window, `ehh_decay`(haplotypes, coreIndex, coreAllele) for the decay curve, `nsl_from_haplotypes`, `ihh12_from_haplotypes` (soft sweeps).
3. **Between populations:** `xpehh_scan`(haplotypes1, haplotypes2, positions, method=`scikit_allel`|`selscan`) or `rehh_cross_population`(…, statistic=`rsb`|`xpehh`); `rehh_scan` for per-marker iHH/iES/inES.
4. Missing alleles (`.` and `?` by default) follow `missingAlleleHandling`: `assume_shared` (scikit-allel) or `exclude_chromosome` (rehh). Undefined values are `null`.
5. `integrated_haplotype_score` is the low-level variant taking **precomputed EHH curves**; `scan_selection_signals` combines Tajima's D / Fst / iHS you computed per region (P-values: two-sided normal tail for D and iHS, `null` for Fst).

### (g) Genotypes → ancestry / ROH
- `estimate_ancestry`(individuals, referencePops, algorithm=`block`|`em`, bootstrapReplicates) — supervised ADMIXTURE (binomial maximum likelihood, block-bootstrap standard errors on request; every individual needs one genotype per panel SNP); `estimate_ancestry_unsupervised`(individuals, populations=K, seed, …) — joint estimation of proportions and K ancestral allele-frequency vectors (a seed-dependent local maximum; labels `K1..Kk` are arbitrary). `populationLabels` = ADMIXTURE `--supervised` (labelled individuals fixed, frequencies estimated from all); `crossValidationFolds`=5 reports the `--cv` error (compare K = 1, 2, …, take the minimum); `lambda`/`epsilon` = penalized estimation (`-l`/`-e`, also on `estimate_ancestry`).
- `runs_of_homozygosity`(genotypes=[{position, genotype}…], method=`plink`|`consecutive`, …) — PLINK `--homozyg` scanning window (default) or the detectRUNS consecutive-runs method; `inbreeding_from_roh`(rohSegments, genomeLength) → F_ROH = Σ(end−start)/L_AUTO (`null` for a non-positive length).

## End-to-end grounded example (extends `docs/mcp/README.md`)

**Task.** Four aligned orthologs `A,B,C,D` (equal length). (1) Build an NJ tree, (2) report total tree
length + leaf branch lengths, (3) test whether the sample departs from neutrality, (4) corroborate the
distances independently.

Tool / `Method ID` chain (MCP names; C# path in parentheses):
1. `build_phylogenetic_tree`(sequences={A,B,C,D}, distanceMethod="JukesCantor", treeMethod="NeighborJoining")
   → `newick`, `distanceMatrix`, `taxa`. (`PhylogeneticAnalyzer.BuildTree`)
2. `tree_length`(newick) → total branch length; `tree_leaves`(newick) → per-taxon branch lengths.
   (`.CalculateTreeLength`, `.GetLeaves`)
3. `diversity_statistics`(sequences=[A,B,C,D]) → `π`, `wattersonTheta`, `tajimasD`, `S`, `n`.
   (`.CalculateDiversityStatistics`)
4. Cross-check: `distance_matrix`(alignedSequences, method="JukesCantor") must equal the `distanceMatrix`
   echoed in step 1. (`.CalculateDistanceMatrix`)

Expected-shape output (values illustrative; **compute them with the tools, do not eyeball**):
```
| tree_method | leaves | tree_length | pi     | wattersonTheta | tajimasD | S |
|-------------|-------:|------------:|-------:|---------------:|---------:|--:|
| NJ          |      4 |        …    |   …    |       …        |    …     | … |

Provenance
1) build_phylogenetic_tree(distanceMethod=JukesCantor, treeMethod=NeighborJoining) → newick, distanceMatrix
2) tree_length(newick), tree_leaves(newick) → branch lengths
3) diversity_statistics([A,B,C,D]) → pi, wattersonTheta, tajimasD, S, n
Cross-check: distance_matrix(JukesCantor) == echoed distanceMatrix.
Envelope: none guarded (Phylogenetics + Population tools within contract).
Caveat: alpha software; not for clinical use — independently validate before relying on any result.
```

## Reference

- **Full domain tool index (all 52, generated — do NOT hand-edit):** [`_generated/tools.md`](_generated/tools.md)
  (produced by `scripts/skills/gen-catalog.py`; if absent, run `seqeron-discovery`).
- **Fuller recipes + parameter/model guidance:** [`reference/pipelines.md`](reference/pipelines.md)
- **Tool map (all 52 by sub-task, one-liners + Method ID):** [`reference/tool-map.md`](reference/tool-map.md)
- **Algorithm background (invariants/formulas — link, don't copy):**
  [`docs/algorithms/Phylogenetics/Tree_Construction.md`](../../../docs/algorithms/Phylogenetics/Tree_Construction.md) ·
  [`Distance_Matrix.md`](../../../docs/algorithms/Phylogenetics/Distance_Matrix.md) ·
  [`Newick_Format.md`](../../../docs/algorithms/Phylogenetics/Newick_Format.md) ·
  [`Tree_Statistics.md`](../../../docs/algorithms/Phylogenetics/Tree_Statistics.md) ·
  [`Tree_Comparison.md`](../../../docs/algorithms/Phylogenetics/Tree_Comparison.md) ·
  [`Bootstrap_Analysis.md`](../../../docs/algorithms/Phylogenetics/Bootstrap_Analysis.md) ·
  [`Population_Genetics/Diversity_Statistics.md`](../../../docs/algorithms/Population_Genetics/Diversity_Statistics.md) ·
  [`F_Statistics.md`](../../../docs/algorithms/Population_Genetics/F_Statistics.md) ·
  [`Hardy_Weinberg_Test.md`](../../../docs/algorithms/Population_Genetics/Hardy_Weinberg_Test.md) ·
  [`Allele_Frequency.md`](../../../docs/algorithms/Population_Genetics/Allele_Frequency.md) ·
  [`Linkage_Disequilibrium.md`](../../../docs/algorithms/Population_Genetics/Linkage_Disequilibrium.md)
- **Cross-cutting:** [`bio-rigor`](../bio-rigor/SKILL.md) (rigor guardrail) · [`seqeron-discovery`](../seqeron-discovery/SKILL.md) (tool lookup).
