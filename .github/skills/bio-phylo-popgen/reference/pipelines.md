# bio-phylo-popgen — fuller recipes & parameter guidance

Progressive-disclosure detail for `SKILL.md`. Rigor rules (parse-with-a-tool, envelope, provenance,
cross-check, 0-based coords, alpha caveat) come from **`bio-rigor`** — not repeated here. Full I/O
schemas live in `docs/mcp/tools/{phylogenetics,population}/*.md`; formulas in
`docs/algorithms/{Phylogenetics,Population_Genetics}/*.md`.

## Distance models (phylogenetics) — pick deliberately

`pairwise_distance`, `distance_matrix`, and `build_phylogenetic_tree` all take a `method`/`distanceMethod`
in `{PDistance, JukesCantor, Kimura2Parameter, Hamming}` (default **`JukesCantor`**):

| Model | Meaning | Use when |
|---|---|---|
| `Hamming` | raw count of differing sites | already-aligned, closely related; want a raw count |
| `PDistance` | proportion of differing sites = differences / comparable sites | quick uncorrected divergence |
| `JukesCantor` (JC69) | `d = −3/4·ln(1 − 4p/3)`; corrects for multiple hits | standard nucleotide correction |
| `Kimura2Parameter` (K80) | separates transitions (S) from transversions (V) | ts/tv bias matters |

- **Saturation:** `JukesCantor` and `Kimura2Parameter` return **`+Infinity`** (C#; MCP `null` + `status: "saturated"`) when
  divergence is too high (`p ≥ 0.75` for JC69). If a matrix contains `+Inf`, tree construction is unreliable — fall back to
  `PDistance`/`Hamming` or report the saturated pairs.
- Gaps (`-`) and non-standard/ambiguous bases are **skipped per pair** (pairwise deletion, default) or per alignment
  (`completeDeletion=true`: only columns determined in every sequence, as ape `dist.dna`); case is ignored and **`U` is read as `T`**.
  `gammaShape` (> 0) gives gamma-distributed site rates for JC69/K80; `variance=true` also returns the delta-method sampling variance.
- All sequences must be the **same length (aligned)** for `distance_matrix` / `build_phylogenetic_tree`
  (error 1002 otherwise). Align first with **`bio-alignment`** (`multiple_align`).

## Tree method — UPGMA vs Neighbor-Joining

`treeMethod` ∈ `{UPGMA, NeighborJoining}` (default **`UPGMA`**):

- **UPGMA** — rooted, ultrametric, strictly bifurcating. Assumes a **molecular clock** (equal rates).
  Fine for a quick dendrogram or clock-like data; misleading when lineages evolve at different rates.
- **Neighbor-Joining** (Saitou & Nei 1987) — **unrooted**; the central node is a trifurcation of the last
  three OTUs. No clock assumption — the safer default for real divergence data. Root it externally
  (e.g. with an outgroup) if you need a rooted tree.

`build_phylogenetic_tree` does distance + tree in one call. Use `build_tree_from_matrix` when you already
have a matrix (e.g. from an external tool or a Wikipedia worked example) — supply `taxa` in matrix order
and a **square symmetric** matrix; sizes must match (errors 1001/1002).

## Tree stats & comparison

- `tree_length` = Σ branch lengths (total tree length). `tree_depth` = max **edges** root→leaf (a count,
  not a distance). `tree_leaves` = taxon nodes with their terminal branch lengths.
- `patristic_distance`(taxonA, taxonB) = Σ branch lengths along the unique path (a real distance);
  `mrca`(taxonA, taxonB) = their most recent common ancestor node. Both need a **rooted** tree.
- `robinson_foulds_distance`(tree1, tree2) = symmetric clade-difference between two **rooted** trees;
  0 ⇒ identical topology. `unrooted_robinson_foulds_distance`(tree1, tree2) compares **bipartitions** (root placement ignored;
  needs ≥ 3 leaves) and also returns `normalizedDistance = RF/(2n−6)`. Both fail on different leaf sets or repeated leaf names.
  Use them to compare an NJ tree vs a UPGMA tree (UPGMA is rooted, NJ unrooted — prefer the unrooted form), or a bootstrap
  replicate vs the reference.
- `bootstrap_support` gives per-branch resampling support (report the replicate count): `supportType` Felsenstein (proportion of
  replicates containing the branch; clades for UPGMA, bipartitions for NJ) or `TransferBootstrapExpectation` (Lemoine 2018,
  more informative for deep branches); `blockSize=3` resamples whole codons; `seed` (default 42) makes results repeat; `completeDeletion`/`gammaShape` (also on `build_phylogenetic_tree`) set the distance options; at most 10000 replicates.
  `transfer_bootstrap_support`(referenceTree, replicateTrees) gives TBE from replicate trees you generated elsewhere; `transfer_bootstrap_statistics` adds booster's average transfer distance per branch and the transfer index per taxon (percent; `null` unless a branch has p ≥ ⌈1/`distanceCutoff`+1⌉ in every replicate). `consensus_tree`(trees, method=`Strict`|`MajorityRule`|`ExtendedMajorityRule`, p, rooted) builds the consensus of replicate or candidate trees (default: splits, rooted next to the first leaf; keys name the side without it); `node_depths`(newick) gives the depth of every node as Bio.Phylo `depths()`.
- Newick round-trips: `to_newick`(tree) ⇄ `parse_newick`(newick). Newick strings end with `;`.

## Population genetics — inputs & conventions

- **Genotype encoding is `0/1/2`** everywhere (0 = hom-ref, 1 = het, 2 = hom-alt) for
  `minor_allele_frequency` and `linkage_disequilibrium` (`{geno1,geno2}` pairs). `allele_frequencies`
  and `hardy_weinberg_test` take **genotype counts** (n(AA), n(Aa), n(aa)) instead.
- **Allele frequencies:** p = (2·nAA + nAa)/(2N), q = (2·naa + nAa)/(2N), p + q = 1; **all-zero counts → both `null`** (C#: NaN,
  as scikit-allel and PLINK `--freq`; not 0). Several alleles: `multiallelic_allele_frequencies` (genotype calls of allele
  indices, any ploidy, negative = missing).
- **MAF** is folded: `min(altFreq, 1−altFreq)` ∈ [0, 0.5]; `null` without a called genotype. `multiallelic_minor_allele_frequency`:
  `second_most_common` (dbSNP) or `non_major` (PLINK 2). `filter_variants_by_maf` filters on the stored
  `alleleFrequency` field and **does not recompute** frequencies from genotypes — make sure that field is
  populated. Both bounds are inclusive; input order preserved.
- **Observed heterozygosity** = fraction of genotyped individuals with ≥ 2 distinct alleles (`observed_heterozygosity`); a call with a
  missing allele is excluded. `diversity_statistics` cannot give it (haploid sequences → `null`).
- **Hardy-Weinberg:** `hardy_weinberg_test` default `method=chisquare` is a χ² goodness-of-fit with **1 df** vs expected
  `p²n, 2pqn, q²n`; `exact` / `midp` are the Wigginton et al. 2005 exact test (PLINK `--hardy`); `inEquilibrium` iff
  `pValue ≥ significanceLevel` (default 0.05). The X-linked test (`hardy_weinberg_x_test`, exact default, 2-df χ² option) and the
  multi-allelic test (`hardy_weinberg_multiallelic_test`: full enumeration or Monte Carlo) take the genotype layouts in their schemas.
  Invalid input (negative counts, α outside (0,1), non-finite values) is an error with the documented message.

## Diversity & neutrality — the k̂ trap

- `diversity_statistics` computes π, Watterson's θ, Tajima's D, S, n, and expected heterozygosity
  in **one pass** from aligned sequences — prefer it when you want the whole panel. Only A/C/G/T (`U` = `T`) and digit allele
  codes are data; by default (`missingData=complete_deletion`) a column with a gap/N/ambiguity code in any sequence is dropped.
  `missingData=available_case` keeps every column and uses the observed alleles per column (pixy π; Bailey et al. 2025 θ and D;
  the response reports `analyzedSites`, `totalComparisons`, `missingComparisons`).
- If you compute Tajima's D from parts, **`tajimas_d` expects k̂ = average pairwise differences (NOT
  per-site)**. `nucleotide_diversity` returns per-site π ∈ [0,1]; convert with **k̂ = π · L** (L = alignment
  length) before feeding `tajimas_d`. This is the single most common mistake in this domain.
- `D = (k̂ − S/a₁) / √(var)`, a₁ = Σ_{i=1}^{n−1} 1/i. **Undefined (`null`; C#: NaN) when S = 0 or n < 4** (the variance is zero), not 0;
  the tool also returns the normal and beta-distribution P-values (Tajima 1989).
  **Sign:** D<0 ⇒ excess rare variants (population expansion / purifying selection); D>0 ⇒ deficit of rare
  variants (balancing selection / population contraction).
- Watterson's θ = S / (a₁·L). π and θ estimate the same quantity under neutrality — their divergence is
  what Tajima's D measures; report both.

## Differentiation (Fst)

- `fst`(pop1, pop2) — Wright's variance-based `Fst = σ²_S / (p̄(1−p̄))`, ratio of sums over loci (`estimator=wright`, plug-in). Each
  population is a list of per-variant `{alleleFreq, sampleSize}`; the two lists **must have the same per-locus count**
  (error 1001). `estimator=hudson` is the sample-size-corrected estimator (Bhatia et al. 2013). Undefined (no variation / no
  data) → `null`, never 0. Fst = 0 panmixia, 1 fixed difference. Frequencies outside [0,1] or non-finite are an error.
- `f_statistics` adds **Fis** and **Fit** to Fst (needs heterozygote counts that are possible for the frequency;
  `estimator=weir_cockerham` for Weir & Cockerham 1984). `pairwise_fst` → symmetric matrix; the diagonal is 0.
- `weir_cockerham_fst`(loci) — W&C θ/F/f for **≥ 2 populations and multi-allelic** loci from diploid genotypes `[allele1, allele2]`
  (variance components a, b, c; hierfstat `wc`, scikit-allel `weir_cockerham_fst`); `nei_gst`(loci, estimator=`neichesser`|`allelesampling`)
  gives Ho, Hs, Ht, Dst, Gst, Hedrick G'st, Jost D (hierfstat `basic.stats`, mmod).

## Linkage & haplotypes

- `linkage_disequilibrium` — from per-individual `{geno1,geno2}` (0/1/2, negative = missing; unphased): **D** and **|D′|** (and
  `haplotypeRSquared`) from **maximum-likelihood haplotype frequencies** (EM over the double heterozygotes); **`rSquared`** is the
  squared allele-count correlation (PLINK `--r2`). Identical vectors ⇒ r²=D'=1; independent design ⇒ 0. A monomorphic variant or no data
  gives `null` (undefined), not 0. `distance` (bp between variants) is echoed unchanged.
- `haplotype_blocks` — **Gabriel et al. 2002** blocks (D′ confidence-interval definition: strong LD if CI lower ≥ 0.70 and upper ≥ 0.98,
  recombination if upper < 0.90; a block needs > 95 % strong pairs; max span 200 kb, 2- and 3-variant blocks capped at 20/30 kb), as Haploview and
  PLINK `--blocks`, with EM haplotype frequencies per block. All options are tool parameters; `founders` limits to founder individuals, and
  `chromosomeX` + `males` treat males as hemizygous. Variants must be of one chromosome.
- `runs_of_homozygosity` — `method=plink` (default; PLINK `--homozyg` scanning window: `windowSnps`, `windowMaxHeterozygotes`, `windowMaxMissing`,
  `windowThreshold`, `maxBpPerSnp`) or `method=consecutive` (detectRUNS consecutive runs: `maxHeterozygotes`, `maxMissing`; default 0 each) → ROH
  segments → `inbreeding_from_roh`(rohSegments, genomeLength = SNP-covered autosomal length) → F_ROH (`null` for a non-positive length).

## Selection scans & ancestry

- `ihs_from_haplotypes`(haplotypes, positions, coreIndex) — Voight 2006 / scikit-allel / rehh: trapezoid integration of EHH down to `minEhh`
  (0.05), gap rescaling beyond `gapScale` (20 kb) and a null result beyond `maxGap` (200 kb), `minMaf` 0.05, optional genetic-map positions, optional `isAccessible` mask (scikit-allel `is_accessible`: marker distances become the accessible fraction of each gap and `gapScale` is not applied; also on `xpehh_scan`, scikit_allel method).
  Returns the *unstandardized* `ln(iHH_ancestral/iHH_derived)`; standardize across many SNPs with `standardize_ihs` (frequency bins) and summarize
  with `scan_ihs_windows`. Missing alleles: `missingAlleleHandling` (`assume_shared` / `exclude_chromosome`).
- `ihs_unphased` (selscan `--unphased`), `nsl_from_haplotypes` (Ferrer-Admetlla 2014; no EHH cutoff; `convention` scikit_allel or selscan with `positions`), `ihh12_from_haplotypes`
  (Torres 2018; no missing alleles), `ehh` / `ehh_decay` (Sabeti 2002), `xpehh_scan` (two definitions), `rehh_scan` / `rehh_cross_population` (Rsb, XP-EHH).
- `integrated_haplotype_score`(ehh0, ehh1, positions) — iHS from **precomputed EHH curves**, not raw haplotypes; invalid curves are an error.
- `scan_selection_signals`(regions, thresholds) — combines Tajima's D / Fst / iHS **already computed per region**; supply those statistics, this does
  not derive them.
- `estimate_ancestry` — proportions vs **fixed reference populations** you supply (maximum likelihood; frequencies outside [0,1], panels of different
  length or an individual without informative genotype are errors); `estimate_ancestry_unsupervised` needs no panel (K ancestral populations).

## Cross-checking playbook (satisfy `bio-rigor` rule 4)

| Result | Independent corroboration |
|---|---|
| `build_phylogenetic_tree` matrix | equals `distance_matrix`(same method) on the same aligned seqs |
| NJ vs UPGMA tree | `robinson_foulds_distance` = 0 ⇒ same topology; >0 ⇒ methods disagree (report) |
| `diversity_statistics` Tajima's D | recompute via `nucleotide_diversity`→k̂=π·L + `wattersons_theta` + `tajimas_d` |
| `allele_frequencies` p,q | p+q must equal 1; consistent with HWE expected `2pqn` |
| `fst` between two pops | pooled p̄ heterozygosity sanity: Fst ∈ [0,1]; identical pops ⇒ 0; `wright` vs `hudson` should agree for large samples |
| `hardy_weinberg_test` `chisquare` | rerun with `method=exact` — they should agree for large counts, and disagree (trust exact) for small ones |
| MAF | `min(altFreq, 1−altFreq)` ≤ 0.5; consistent with `allele_frequencies.minorFreq` |

## Units & coordinates (report explicitly)

- Distances are **model-specific** (Hamming = a count; PDistance/JC69/K2P = per-site, may be `+Inf`).
  `tree_length`/`patristic_distance` are in the same distance units; `tree_depth` is an **edge count**; Robinson-Foulds distances are
  counts of clades/splits (`normalizedDistance` is a fraction).
- π, θ (per site), MAF, Fst, D', r², heterozygosity are **fractions**; Hamming distance and S are **counts**;
  Tajima's D is a dimensionless statistic. Do not mix scales.
- Genotype counts vs genotype vectors are different input shapes — see "inputs & conventions" above.

## Envelope note

The Phylogenetics/Population tools used here are **not** among the 9 `LimitationPolicy`-guarded units
([`docs/Validation/LIMITATIONS.md`](../../../../docs/Validation/LIMITATIONS.md) — guarded units are
PARSE-FASTQ, CHROM-CENT, DISORDER-REGION, MIRNA-*, ONCO-MHC, ONCO-IMMUNE, META-BIN, PROBE-DESIGN,
RNA-STRUCT), so no `MinimumMode` gate applies to a normal phylo/popgen call. If a task chains into a
guarded unit elsewhere, `bio-rigor`'s envelope rule takes over — stop on a `SeqeronLimitationException`
rather than forcing output.
