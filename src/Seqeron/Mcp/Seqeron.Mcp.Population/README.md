# Seqeron.Mcp.Population

MCP server — **Population genetics: allele frequencies, diversity, Hardy-Weinberg, Fst, LD, selection scans, ancestry, ROH.**

Exposes **37 tools** — the same validated `Seqeron.Genomics` algorithms as the C# API, callable over
MCP. Every tool carries an explicit JSON input/output schema and a Schema+Binding test, with a
per-tool doc under [`docs/mcp/tools/population/`](../../../../docs/mcp/tools/population). Rollout status:
[`docs/mcp/MCP_STATUS.md`](../../../../docs/mcp/MCP_STATUS.md).

## Run

```bash
dotnet run --project Seqeron.Mcp.Population
```

Register it in any MCP client as a stdio server (`command: dotnet`, `args: ["run","--project","Seqeron.Mcp.Population"]`). New to MCP? The [hub guide](../../../../docs/mcp/README.md) lists all 11 servers and how to wire them up.

## Tools (37)

| Tool | Description |
|------|-------------|
| `allele_frequencies` | Calculate major and minor allele frequencies from diploid genotype counts (homozygous-major, heterozygous, homozygous-minor). |
| `diversity_statistics` | Compute π, Watterson's θ, Tajima's D, segregating sites and expected heterozygosity (biased and unbiased) from aligned sequences. |
| `ehh` | Extended haplotype homozygosity (EHH; |
| `ehh_decay` | Extended haplotype homozygosity (EHH) of the chromosomes carrying coreAllele at the core marker, at every marker moving away in both directions (1 at the core; |
| `estimate_ancestry` | Estimate per-individual ancestry proportions against fixed reference allele frequencies (supervised/projection ADMIXTURE): maximum likelihood of the binomial admixture model, optionally with block-bootstrap standard errors. |
| `estimate_ancestry_unsupervised` | Unsupervised ADMIXTURE: joint maximum-likelihood estimation of the ancestry proportions of every individual and the allele frequencies of K ancestral populations (block relaxation with quasi-Newton acceleration), optionally with block-bo… |
| `f_statistics` | Compute F-statistics (Fis, Fit, Fst) between two populations from per-variant heterozygote counts, diploid sample sizes and allele frequencies: Wright's heterozygosity ratios (default, plug-in) or the Weir & Cockerham (1984) estimators. |
| `filter_variants_by_maf` | Filter variants whose minor allele frequency lies within [minMAF, maxMAF]. |
| `fst` | Compute Fst between two populations from per-variant allele frequencies and numbers of diploid individuals: Wright's variance ratio (default, plug-in) or the sample-size-corrected Hudson estimator (Bhatia et al. |
| `haplotype_blocks` | Haplotype blocks by the D' confidence-interval definition of Gabriel et al. |
| `hardy_weinberg_multiallelic_test` | Exact Hardy-Weinberg test for a marker with any number of alleles, from lower-triangular genotype counts: full enumeration (Louis & Dempster 1987, default) or Monte Carlo permutation (Guo & Thompson 1992). |
| `hardy_weinberg_test` | Test Hardy-Weinberg equilibrium for a biallelic variant from observed AA/Aa/aa counts: chi-square goodness-of-fit (1 df, default) or the exact test of Wigginton et al. |
| `hardy_weinberg_x_test` | Test Hardy-Weinberg equilibrium of a biallelic X-chromosomal marker from male hemizygote counts (A, B) and female genotype counts (AA, AB, BB): exact test of Graffelman & Weir (2016) (default, or mid-p), or the chi-square test (2 df). |
| `ihh12_from_haplotypes` | Integrated EHH of the two most frequent haplotypes merged (iHH12; |
| `ihs_from_haplotypes` | Unstandardized iHS = ln(iHH_ancestral / iHH_derived) (Voight et al. |
| `ihs_unphased` | Unphased iHS from multilocus genotypes (selscan --ihs --unphased; |
| `inbreeding_from_roh` | Estimate the genomic inbreeding coefficient F_ROH = Σ(end − start) / genomeLength (McQuillan et al. |
| `integrated_haplotype_score` | Compute integrated haplotype score iHS = ln(iHH₁ / iHH₀) (derived over ancestral; |
| `linkage_disequilibrium` | Pairwise linkage disequilibrium from unphased diploid genotypes (0/1/2, negative = missing). |
| `minor_allele_frequency` | Compute minor allele frequency (MAF) from a vector of diploid genotypes encoded as 0 (hom-ref), 1 (het), or 2 (hom-alt); |
| `multiallelic_allele_frequencies` | Frequency of every allele at one locus (any number of alleles, any ploidy) from per-individual genotype calls, as scikit-allel count_alleles().to_frequencies(). |
| `multiallelic_minor_allele_frequency` | Minor allele frequency of a multi-allelic locus from per-individual genotype calls (see multiallelic_allele_frequencies): the second most common allele (default) or all non-major alleles (PLINK 2 'nonmajor'). |
| `nei_gst` | Gene diversities Ho, Hs, Ht, Dst and Nei's Gst = (Ht - Hs)/Ht for two or more populations and multi-allelic loci, with Hedrick's standardized G'st and Jost's D from the same Hs, Ht. |
| `nsl_from_haplotypes` | Number of segregating sites by length (nSL; |
| `nucleotide_diversity` | Compute nucleotide diversity π — average pairwise differences per analysed site of an aligned set of equal-length sequences. |
| `observed_heterozygosity` | Observed heterozygosity of one locus: the fraction of genotyped individuals carrying at least two different alleles (scikit-allel heterozygosity_observed). |
| `pairwise_fst` | Compute pairwise Fst (wright or hudson, see the fst tool) for a set of populations; |
| `rehh_cross_population` | Rsb (inES; |
| `rehh_scan` | Per-marker integrated EHH of both core alleles, iES (EHHS integral) and inES (normalised EHHS integral) as R rehh scan_hh (Gautier & Vitalis 2012; |
| `runs_of_homozygosity` | Identify runs of homozygosity (ROH) on one chromosome from per-SNP genotype calls: PLINK --homozyg scanning window (default) or the consecutive-runs method (detectRUNS). |
| `scan_ihs_windows` | Genome scan of standardized iHS values in consecutive non-overlapping windows of SNPs, reporting per window the proportion of SNPs with \|iHS\| above the threshold (Voight et al. |
| `scan_selection_signals` | Scan genomic regions for selection signals using Tajima's D, Fst, and iHS thresholds. |
| `standardize_ihs` | Standardize unstandardized iHS values within equal-width derived-allele-frequency bins: (x - bin mean) / bin sample SD (Voight et al. |
| `tajimas_d` | Compute Tajima's D (Tajima 1989) and its normal and beta-distribution P-values from average pairwise differences k̂, segregating sites S and sample size n. |
| `wattersons_theta` | Compute Watterson's θ per site, S / (a₁·L), from segregating site count, sample size and analysed length. |
| `weir_cockerham_fst` | Weir & Cockerham (1984) estimators theta (Fst), F (Fit) and f (Fis) from diploid genotypes of two or more populations at loci with any number of alleles: variance components a, b, c per allele, summed over alleles and loci (hierfstat wc,… |
| `xpehh_scan` | Unstandardized cross-population EHH ln(iHH1/iHH2) at every marker (Sabeti et al. |
