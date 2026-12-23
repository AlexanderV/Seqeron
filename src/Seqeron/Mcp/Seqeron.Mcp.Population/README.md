# Seqeron.Mcp.Population

MCP server — **Population genetics: allele frequencies, diversity, Fst, LD, selection scans, ROH.**

Exposes **20 tools** — the same validated `Seqeron.Genomics` algorithms as the C# API, callable over
MCP. Every tool carries an explicit JSON input/output schema and a Schema+Binding test, with a
per-tool doc under [`docs/mcp/tools/population/`](../../../../docs/mcp/tools/population). Rollout status:
[`docs/mcp/MCP_STATUS.md`](../../../../docs/mcp/MCP_STATUS.md).

## Run

```bash
dotnet run --project Seqeron.Mcp.Population
```

Register it in any MCP client as a stdio server (`command: dotnet`, `args: ["run","--project","Seqeron.Mcp.Population"]`). New to MCP? The [hub guide](../../../../docs/mcp/README.md) lists all 11 servers and how to wire them up.

## Tools (20)

| Tool | Description |
|------|-------------|
| `allele_frequencies` | Calculate major and minor allele frequencies from diploid genotype counts (homozygous-major, heterozygous, homozygous-minor). |
| `diversity_statistics` | Compute combined diversity statistics (π, Watterson's θ, Tajima's D, segregating sites, biased/unbiased expected heterozygosity) from aligned se… |
| `ehh_decay` | Extended haplotype homozygosity (EHH) of the chromosomes carrying a core allele, at every marker away from the core; missing alleles as scikit-allel (assume_shared) or rehh (exclude_chromosome). |
| `estimate_ancestry` | Supervised ADMIXTURE: ancestry proportions against fixed reference frequencies, optionally with block-bootstrap standard errors. |
| `estimate_ancestry_unsupervised` | Unsupervised ADMIXTURE: joint ancestry proportions and ancestral allele frequencies. |
| `f_statistics` | Compute Wright's F-statistics (Fis, Fit, Fst) between two populations from per-variant heterozygosities and allele frequencies. |
| `filter_variants_by_maf` | Filter variants whose minor allele frequency lies within [minMAF, maxMAF]. |
| `fst` | Compute Wright's variance-based Fst between two populations from per-variant allele frequencies and sample sizes (Wright 1965). |
| `haplotype_blocks` | Haplotype blocks by the D' confidence-interval definition of Gabriel et al. (2002), as in Haploview / PLINK --blocks. |
| `hardy_weinberg_multiallelic_test` | Exact (or Monte Carlo) Hardy-Weinberg test for any number of alleles, autosomal or X-chromosomal. |
| `hardy_weinberg_test` | Test Hardy-Weinberg equilibrium for a biallelic variant from observed AA/Aa/aa counts: chi-square goodness-of-fit (1 df, default) or the exact test of Wigginton et al. (2005), optionally mid-p. |
| `hardy_weinberg_x_test` | Test Hardy-Weinberg equilibrium of a biallelic X-chromosomal marker from male A/B and female AA/AB/BB counts: exact test of Graffelman & Weir (2016), mid-p or chi-square. |
| `inbreeding_from_roh` | Estimate the genomic inbreeding coefficient F_ROH as Σ(ROH lengths) / genomeLength. |
| `ihs_from_haplotypes` | Unstandardized iHS = ln(iHH_A / iHH_D) (Voight 2006) at a focal SNP from phased haplotype strings, with Voight edge/gap/MAF rules and missing alleles as scikit-allel or rehh. |
| `ihs_unphased` | Unphased iHS from multilocus genotypes (selscan MLG: genotype-string groups, ln(iHH2/ciHH2) / -ln(iHH0/ciHH0)). |
| `nsl_from_haplotypes` | nSL at a focal SNP from phased haplotypes (scikit-allel `nsl`: mean shared suffix length, ln(SL_derived/SL_ancestral)). |
| `ihh12_from_haplotypes` | iHH12: integrated EHH of the two most frequent haplotypes merged (selscan `--ihh12`). |
| `xpehh_scan` | XP-EHH ln(iHH1/iHH2) at every marker between two populations, as scikit-allel `xpehh` or selscan `--xpehh`. |
| `rehh_scan` | rehh `scan_hh`: iHH of both core alleles, iES, inES and standardised iHS per marker, phased or unphased. |
| `rehh_cross_population` | Rsb (inES) or XP-EHH (iES) of two rehh scans, merged by position and standardised, with p-values (rehh `ines2rsb` / `ies2xpehh`). |
| `integrated_haplotype_score` | Compute integrated haplotype score iHS = ln(iHH₁ / iHH₀) (derived over ancestral; selscan / scikit-allel sign) by trapezoidal integration of precomputed EHH curves over genomic positions. Null when an integrated area is zero; invalid curves are an error. |
| `linkage_disequilibrium` | Pairwise linkage disequilibrium (D, D', r²) between two variants from unphased diploid genotypes (0/1/2). |
| `minor_allele_frequency` | Compute minor allele frequency (MAF) from a vector of diploid genotypes encoded as 0 (hom-ref), 1 (het), or 2 (hom-alt). |
| `nei_gst` | Nei & Chesser (1983) gene diversities Ho, Hs, Ht, Dst and Nei's Gst for any number of populations and alleles, with Hedrick's G'st and Jost's D (hierfstat basic.stats; mmod). |
| `nucleotide_diversity` | Compute nucleotide diversity π — average pairwise per-site differences across an aligned set of equal-length sequences. |
| `pairwise_fst` | Compute pairwise Fst for a set of populations; |
| `runs_of_homozygosity` | Identify runs of homozygosity (ROH) from per-SNP genotype calls (0/1/2) using minimum SNP count, minimum length, and maximum heterozygote… |
| `scan_selection_signals` | Scan genomic regions for selection signals using Tajima's D, Fst, and iHS thresholds. pValue is the two-sided normal tail 2Φ(−|z|) for TajimasD and (standardized) iHS, and null for Fst (a bare Fst has no sourced null distribution). |
| `tajimas_d` | Compute Tajima's D (Tajima 1989) from average pairwise differences k̂, segregating sites S, and sample size n, with normal and beta P-values (null when S = 0 or n < 4). |
| `wattersons_theta` | Compute Watterson's θ estimator from segregating site count, sample size, and sequence length. |
| `weir_cockerham_fst` | Weir & Cockerham (1984) theta (Fst), F (Fit) and f (Fis) from genotypes of two or more populations at multi-allelic loci (hierfstat wc, scikit-allel). |
