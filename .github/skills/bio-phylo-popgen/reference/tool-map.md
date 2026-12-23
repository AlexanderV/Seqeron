# bio-phylo-popgen tool map (52 tools)

Grouped by sub-task. Each row: **[MCP] tool** · `Method ID` · one-line purpose. Open the linked
per-tool doc for the full I/O schema — do not guess parameters.
Servers: **Phylogenetics** (15), **Population** (37).

All phylogenetics Method IDs are on `PhylogeneticAnalyzer`; all population Method IDs on
`PopulationGeneticsAnalyzer` (abbreviated `.Method` below).

## Phylogenetics — distances

| Tool | Method ID | Purpose |
|---|---|---|
| [`pairwise_distance`](../../../../docs/mcp/tools/phylogenetics/pairwise_distance.md) | `.CalculatePairwiseDistance` | Evolutionary distance between two aligned seqs (Hamming / PDistance / JukesCantor / Kimura2Parameter). |
| [`distance_matrix`](../../../../docs/mcp/tools/phylogenetics/distance_matrix.md) | `.CalculateDistanceMatrix` | Symmetric `n×n` distance matrix for aligned seqs; diagonal zero; JC69/K2P may return +Inf at saturation. |

## Phylogenetics — tree construction

| Tool | Method ID | Purpose |
|---|---|---|
| [`build_phylogenetic_tree`](../../../../docs/mcp/tools/phylogenetics/build_phylogenetic_tree.md) | `.BuildTree` | From aligned sequences: distance model + UPGMA/NJ → Newick, taxa, matrix, method. |
| [`build_tree_from_matrix`](../../../../docs/mcp/tools/phylogenetics/build_tree_from_matrix.md) | `.BuildTreeFromMatrix` | From a precomputed symmetric distance matrix + taxa → UPGMA/NJ Newick. |

## Phylogenetics — Newick I/O

| Tool | Method ID | Purpose |
|---|---|---|
| [`to_newick`](../../../../docs/mcp/tools/phylogenetics/to_newick.md) | `.ToNewick` | Serialize a tree to canonical Newick format. |
| [`parse_newick`](../../../../docs/mcp/tools/phylogenetics/parse_newick.md) | `.ParseNewick` | Parse a Newick string → structural summary. |

## Phylogenetics — tree statistics

| Tool | Method ID | Purpose |
|---|---|---|
| [`tree_depth`](../../../../docs/mcp/tools/phylogenetics/tree_depth.md) | `.GetTreeDepth` | Tree height: max edges from root to any leaf. |
| [`tree_length`](../../../../docs/mcp/tools/phylogenetics/tree_length.md) | `.CalculateTreeLength` | Sum of all branch lengths. |
| [`tree_leaves`](../../../../docs/mcp/tools/phylogenetics/tree_leaves.md) | `.GetLeaves` | Enumerate leaf (taxon) nodes with branch lengths. |
| [`node_depths`](../../../../docs/mcp/tools/phylogenetics/node_depths.md) | `.GetNodeDepths` | Depth of every node (branch-length or unit), as Bio.Phylo `depths()`. |
| [`mrca`](../../../../docs/mcp/tools/phylogenetics/mrca.md) | `.FindMRCA` | Most Recent Common Ancestor of two taxa (rooted tree). |
| [`patristic_distance`](../../../../docs/mcp/tools/phylogenetics/patristic_distance.md) | `.PatristicDistance` | Sum of branch lengths along the path between two taxa. |

## Phylogenetics — tree comparison & support

| Tool | Method ID | Purpose |
|---|---|---|
| [`robinson_foulds_distance`](../../../../docs/mcp/tools/phylogenetics/robinson_foulds_distance.md) | `.RobinsonFouldsDistance` | Symmetric clade-difference (topology) distance between two rooted trees. |
| [`unrooted_robinson_foulds_distance`](../../../../docs/mcp/tools/phylogenetics/unrooted_robinson_foulds_distance.md) | `.CalculateUnrootedRobinsonFoulds` / `.CalculateNormalizedUnrootedRobinsonFoulds` | Unrooted (bipartition) RF distance and RF/(2n−6). |
| [`bootstrap_support`](../../../../docs/mcp/tools/phylogenetics/bootstrap_support.md) | `.Bootstrap` | Bootstrap support for branches (Felsenstein or transfer/TBE; codon blocks). |
| [`transfer_bootstrap_support`](../../../../docs/mcp/tools/phylogenetics/transfer_bootstrap_support.md) | `.TransferBootstrapSupport` | Transfer bootstrap expectation of a reference tree from supplied replicate trees. |
| [`transfer_bootstrap_statistics`](../../../../docs/mcp/tools/phylogenetics/transfer_bootstrap_statistics.md) | `.TransferBootstrapStatistics` | booster auxiliary outputs: average transfer distance per branch, transfer index per taxon. |
| [`consensus_tree`](../../../../docs/mcp/tools/phylogenetics/consensus_tree.md) | `.ConsensusTree` | Strict / majority-rule (p) / extended majority-rule consensus of a set of trees. |

## Population — allele / genotype frequencies

| Tool | Method ID | Purpose |
|---|---|---|
| [`allele_frequencies`](../../../../docs/mcp/tools/population/allele_frequencies.md) | `.CalculateAlleleFrequencies` | Major/minor allele freqs (p,q) from AA/Aa/aa genotype counts. |
| [`multiallelic_allele_frequencies`](../../../../docs/mcp/tools/population/multiallelic_allele_frequencies.md) | `.CalculateAlleleFrequencies(calls)` | Frequency of every allele from per-individual genotype calls (any ploidy). |
| [`minor_allele_frequency`](../../../../docs/mcp/tools/population/minor_allele_frequency.md) | `.CalculateMAF` | Folded MAF ∈ [0,0.5] from a 0/1/2 genotype vector. |
| [`multiallelic_minor_allele_frequency`](../../../../docs/mcp/tools/population/multiallelic_minor_allele_frequency.md) | `.CalculateMultiallelicMAF` | MAF of a multi-allelic locus (second most common or non-major). |
| [`observed_heterozygosity`](../../../../docs/mcp/tools/population/observed_heterozygosity.md) | `.CalculateObservedHeterozygosity` | Fraction of genotyped individuals that are heterozygous. |
| [`filter_variants_by_maf`](../../../../docs/mcp/tools/population/filter_variants_by_maf.md) | `.FilterByMAF` | Keep variants whose stored `alleleFrequency`-derived MAF is in `[minMAF,maxMAF]`. |

## Population — Hardy-Weinberg

| Tool | Method ID | Purpose |
|---|---|---|
| [`hardy_weinberg_test`](../../../../docs/mcp/tools/population/hardy_weinberg_test.md) | `.TestHardyWeinberg` | HWE test from AA/Aa/aa: χ² (1 df, default) or exact / mid-p (Wigginton 2005); `inEquilibrium` iff pValue ≥ α. |
| [`hardy_weinberg_x_test`](../../../../docs/mcp/tools/population/hardy_weinberg_x_test.md) | `.TestHardyWeinbergXLinked` | X-chromosomal HWE from male hemizygote and female genotype counts (Graffelman & Weir 2016). |
| [`hardy_weinberg_multiallelic_test`](../../../../docs/mcp/tools/population/hardy_weinberg_multiallelic_test.md) | `.TestHardyWeinbergMultiallelic` | Exact (enumeration) or Monte Carlo HWE test for any number of alleles; autosomal or X. |

## Population — differentiation (F-statistics)

| Tool | Method ID | Purpose |
|---|---|---|
| [`fst`](../../../../docs/mcp/tools/population/fst.md) | `.CalculateFst` | Fst between two populations (Wright or Hudson estimator; per-locus `{alleleFreq,sampleSize}`). |
| [`f_statistics`](../../../../docs/mcp/tools/population/f_statistics.md) | `.CalculateFStatistics` | Fis / Fit / Fst between two populations (Wright or Weir & Cockerham). |
| [`pairwise_fst`](../../../../docs/mcp/tools/population/pairwise_fst.md) | `.CalculatePairwiseFst` | Symmetric pairwise Fst matrix for a set of populations. |
| [`weir_cockerham_fst`](../../../../docs/mcp/tools/population/weir_cockerham_fst.md) | `.CalculateWeirCockerham` | W&C θ/F/f for ≥ 2 populations and multi-allelic loci from genotypes. |
| [`nei_gst`](../../../../docs/mcp/tools/population/nei_gst.md) | `.CalculateNeiGst` | Ho/Hs/Ht/Dst, Nei Gst, Hedrick G'st, Jost D (Nei & Chesser or allele-sampling). |

## Population — diversity & neutrality

| Tool | Method ID | Purpose |
|---|---|---|
| [`nucleotide_diversity`](../../../../docs/mcp/tools/population/nucleotide_diversity.md) | `.CalculateNucleotideDiversity` | π: average per-site pairwise differences over aligned seqs (`missingData`: complete_deletion / available_case). |
| [`wattersons_theta`](../../../../docs/mcp/tools/population/wattersons_theta.md) | `.CalculateWattersonTheta` | Watterson's θ from segregating sites S, sample size n, length L. |
| [`tajimas_d`](../../../../docs/mcp/tools/population/tajimas_d.md) | `.TestTajimasD` | Tajima's D + P-values from k̂ (NOT per-site), S, n; `null` for S = 0 or n < 4. |
| [`diversity_statistics`](../../../../docs/mcp/tools/population/diversity_statistics.md) | `.CalculateDiversityStatistics` | One pass: π, θ, Tajima's D, S, n, expected heterozygosity (observed is `null` for haploid sequences). |

## Population — linkage & haplotypes

| Tool | Method ID | Purpose |
|---|---|---|
| [`linkage_disequilibrium`](../../../../docs/mcp/tools/population/linkage_disequilibrium.md) | `.CalculateLD` | D, D', haplotype r² (ML haplotype frequencies) and allele-count r² from 0/1/2 genotype pairs. |
| [`haplotype_blocks`](../../../../docs/mcp/tools/population/haplotype_blocks.md) | `.FindHaplotypeBlocks` | Haplotype blocks (Gabriel et al. D' confidence intervals). |
| [`runs_of_homozygosity`](../../../../docs/mcp/tools/population/runs_of_homozygosity.md) | `.FindROH` / `.FindROHConsecutive` | Runs of homozygosity from per-SNP genotype calls (PLINK window or detectRUNS consecutive). |
| [`inbreeding_from_roh`](../../../../docs/mcp/tools/population/inbreeding_from_roh.md) | `.CalculateInbreedingFromROH` | Genomic inbreeding coefficient F_ROH from ROH segments. |

## Population — selection scans

| Tool | Method ID | Purpose |
|---|---|---|
| [`ihs_from_haplotypes`](../../../../docs/mcp/tools/population/ihs_from_haplotypes.md) | `.CalculateIHS(haplotypes…)` | Unstandardized iHS at a focal SNP from phased haplotypes (Voight 2006). |
| [`standardize_ihs`](../../../../docs/mcp/tools/population/standardize_ihs.md) | `.StandardizeIHS` | Frequency-bin standardization of iHS values. |
| [`scan_ihs_windows`](../../../../docs/mcp/tools/population/scan_ihs_windows.md) | `.ScanForSelection(scores…)` | Proportion of |iHS| > threshold per window of SNPs. |
| [`integrated_haplotype_score`](../../../../docs/mcp/tools/population/integrated_haplotype_score.md) | `.CalculateIHS(ehh0, ehh1, positions)` | iHS from precomputed EHH curves. |
| [`ihs_unphased`](../../../../docs/mcp/tools/population/ihs_unphased.md) | `.CalculateUnphasedIHS` | Unphased iHS from multilocus genotypes (selscan). |
| [`ehh`](../../../../docs/mcp/tools/population/ehh.md) | `.CalculateEhh` | EHH of a set of extended haplotypes. |
| [`ehh_decay`](../../../../docs/mcp/tools/population/ehh_decay.md) | `.CalculateEhhDecay` | EHH decay from a core SNP in both directions. |
| [`nsl_from_haplotypes`](../../../../docs/mcp/tools/population/nsl_from_haplotypes.md) | `.CalculateNsl` | nSL (number of segregating sites by length). |
| [`ihh12_from_haplotypes`](../../../../docs/mcp/tools/population/ihh12_from_haplotypes.md) | `.CalculateIhh12` | iHH12 for soft sweeps. |
| [`xpehh_scan`](../../../../docs/mcp/tools/population/xpehh_scan.md) | `.ScanXpEhh` | XP-EHH between two populations (scikit-allel or selscan definition). |
| [`rehh_scan`](../../../../docs/mcp/tools/population/rehh_scan.md) | `.ScanRehh` | rehh `scan_hh`: iHH, iES, inES and standardized iHS per marker. |
| [`rehh_cross_population`](../../../../docs/mcp/tools/population/rehh_cross_population.md) | `.CompareRehhPopulations` | Rsb / XP-EHH of two rehh scans with P-values. |
| [`scan_selection_signals`](../../../../docs/mcp/tools/population/scan_selection_signals.md) | `.ScanForSelection(regions, thresholds)` | Scan regions for selection using Tajima's D / Fst / iHS thresholds. |

> `integrated_haplotype_score` and `scan_selection_signals` consume **precomputed** curves / per-region
> statistics; confirm you have those inputs before calling.

## Population — ancestry

| Tool | Method ID | Purpose |
|---|---|---|
| [`estimate_ancestry`](../../../../docs/mcp/tools/population/estimate_ancestry.md) | `.EstimateAncestry` / `.EstimateAncestryBootstrap` | Ancestry proportions vs fixed reference populations (supervised ADMIXTURE, optional bootstrap SE). |
| [`estimate_ancestry_unsupervised`](../../../../docs/mcp/tools/population/estimate_ancestry_unsupervised.md) | `.EstimateAncestryUnsupervised` | Joint proportions and K ancestral allele frequencies. |

## Envelope

None of these 52 tools are among the 9 `LimitationPolicy`-guarded units
([`docs/Validation/LIMITATIONS.md`](../../../../docs/Validation/LIMITATIONS.md)) — no `MinimumMode` gate
applies to a normal phylo/popgen call. If a task chains into a guarded unit elsewhere, `bio-rigor`'s
envelope rule takes over: stop on a `SeqeronLimitationException` rather than forcing output.
