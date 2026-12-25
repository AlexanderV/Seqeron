# bin_contigs

Cluster contigs into metagenome-assembled genomes (MAGs).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `bin_contigs` |
| **Method ID** | `MetagenomicsAnalyzer.BinContigs` |
| **Version** | 2.3.0 |
| **Stability** | Stable |

## Description

`algorithm` selects the binner: `metabat2` (default), `concoct` or `maxbin2`.

`maxbin2` (Wu et al. 2016), port of MaxBin 2.2.7 (`run_MaxBin.pl` and its core program): seed contigs are chosen from
the single-copy marker-gene hits of `markerDomtblout`, an EM algorithm assigns every contig by tetranucleotide distance
and Poisson abundance probability, bins with a median marker number above 1 are binned again (at most 5 levels), bins
below 100 kb are dissolved and the rest numbered by abundance. MaxBin predicts the proteins with FragGeneScan (GPL, not
ported) and searches its `marker.hmm` with `hmmsearch --domtblout --cut_tc`; run those (or another gene caller, which
can change the seeds) and pass the table, or pass `markerHmm` (the contents of `marker.hmm`) with `markerProteins` and
the tool runs the `hmmsearch` step itself (`FindMaxBinMarkerHits`). `maxBinBins` carries abundance and marker completeness per bin.

`concoct` (Alneberg et al. 2014), port of CONCOCT 1.1.0: canonical k-mer composition with pseudo-counts and log
transform, normalised log coverage plus total coverage, PCA keeping 90 % of the variance and a variational Bayesian
Gaussian mixture (400 components at the start). Contigs not longer than `lengthThreshold` (1000) are `tooShort`,
long contigs without coverage (when others have it) are `unbinned`; `binId` is `bin.<cluster id>`. Coverage comes from
`coverage` / `depths` or `depthFile` (means).

MetaBAT 2 (Kang et al. 2019), port of `metabat2` 2.15. The number of bins comes from the data: tetranucleotide
frequencies and per-sample depths; contigs of at least `minContig` bp form the graph, 1000 bp to `minContig` can be
recruited with at least 3 samples. Besides the bins the tool returns the contigs of `metabat2 --unbinned`'s files:
`unbinned`, `tooShort` (< 1000 bp) and `lowDepth`.

`completeness` and `contamination` are always null here: they need marker genes (`estimate_bin_quality`; library
`AssignBinQuality`).

With `kmerDatabase` and `taxonomy`, `predictedTaxonomy` is filled: every contig is classified with the Kraken
algorithm and the bin takes the weighted-LCA vote of BAT (von Meijenfeldt et al. 2019) over its contigs, weighted
by their k-mers on the winning path; a taxon needs more than `taxonomySupport` (0.3) of the vote weight.
A database built with `build_kmer_database(minimizerLength=…)` holds Kraken 2 minimizers: pass the same `k`,
`minimizerLength` and seed parameters. Keys whose length is not `k` (`minimizerLength`) are rejected.
CONCOCT's preprocessing scripts are the tools `cut_up_contigs` and `merge_cutup_clustering`.

**Breaking change (2.0.0):** `algorithm`, `numBins` and `expectedGenomeSize` were removed with the k-means binner
and the length / GC-spread proxies; `minBinSize` now defaults to 200000.

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigs` | ContigInput[] | Yes | `{ contigId, sequence, coverage?, depths?, depthVariances? }`; without `depthFile` each needs `coverage` or `depths`. |
| `minBinSize` | integer | No | Minimum reported bin length in bp (default 200000, `-s`). |
| `minContig` | integer | No | Minimum contig length (default 2500, >= 1500, `-m`). |
| `seed` | integer | No | Random seed (default 1). |
| `depthFile` | string | No | Content of a `jgi_summarize_bam_contig_depths` table (`-a`); replaces contig depths. |
| `depthFileMeanOnly` | boolean | No | Table is `contigName depth*` (`--cvExt`). |
| `kmerDatabase` | `{ kmer, taxonId }`[] | No | Database for `predictedTaxonomy` (with `taxonomy`). |
| `taxonomy` | TaxonNodeInput[] | No | Taxonomy of `kmerDatabase`. |
| `k` | integer | No | k-mer length of `kmerDatabase` (default 31; 35 with `minimizerLength`). |
| `minimizerLength` | integer | No | `kmerDatabase` is a Kraken 2 minimizer database with this l. |
| `minimizerSpaces` / `spacedSeedTemplate` | integer / string | No | Spaced seed of the minimizer database (default 7 spaces). |
| `minimumHitGroups` | integer | No | Minimizer database: `--minimum-hit-groups` (default 2). |
| `taxonomySupport` | number | No | BAT `f`, [0, 1) (default 0.3). |
| `algorithm` | string | No | `metabat2` (default), `concoct` or `maxbin2`. |
| `markerDomtblout` | string | maxbin2 (or `markerHmm`) | `hmmsearch --domtblout` table of the marker genes against proteins named `<contig>_<start>_<end>_<+\|->`. |
| `markerHmm` | string | No | `maxbin2`: contents of `marker.hmm` / `bacar_marker.hmm` (HMMER3 ASCII), with `markerProteins`. |
| `markerProteins` | `{ geneId, proteinSequence }`[] | No | Predicted proteins named `<contig>_<start>_<end>_<+\|->`. |
| `markerTrustedCutoffs` | boolean | No | `true` (default): `--cut_tc`; `false`: `-E 1e-3` (40-gene set; set `maxbin.markerCount` 40). |
| `maxbin` | object | No | `maxbin2` only: `{ minContigLength=1000, maxIterations=50, probabilityThreshold=0.5, minBinSize=100000, markerCount=107 }`. |
| `concoct` | object | No | `concoct` only: `{ clusters=400, kmerLength=4, lengthThreshold=1000, readLength=100, totalPercentagePca=90, iterations=500, noCoverageNormalization, noTotalCoverage }`; the `seed` parameter is used. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[].binId` | string | Bin id (`bin.1`, `bin.2`, …). |
| `items[].contigIds` | string[] | Member contig ids. |
| `items[].totalLength` | number | Total bin length in bp. |
| `items[].gcContent` | number | Mean within-bin GC fraction [0,1]. |
| `items[].coverage` | number | Mean within-bin depth. |
| `items[].completeness` | number or null | Null (no marker genes). |
| `items[].contamination` | number or null | Null (no marker genes). |
| `items[].predictedTaxonomy` | string | Lineage (`;`-separated, conflicting lineages joined by ` \| `); empty without a database or hits. |
| `unbinned` | string[] | Contigs in no bin. |
| `tooShort` | string[] | Contigs shorter than 1000 bp. |
| `lowDepth` | string[] | Contigs rejected for their depth. |
| `maxBinBins` | object[] or null | `maxbin2`: `{ binId, abundance[], markerCompleteness, genomeSize, gcPercent }`. |

## Errors

A contig without coverage/depths (and no `depthFile`), duplicate contig ids, unequal sample counts, a negative or
non-finite depth, a malformed depth file, an out-of-range option, both or neither marker input (`maxbin2`), or a
database key of the wrong length. Empty input returns empty lists.

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): `minimizerSpaces`, `spacedSeedTemplate` without `minimizerLength`; `spacedSeedTemplate` with a non-default `minimizerSpaces`; `minimumHitGroups` without `minimizerLength`; `k` or `taxonomySupport` without `kmerDatabase`; `depthFileMeanOnly` without `depthFile`; `minBinSize`, `minContig` or contig `depthVariances` with algorithm concoct / maxbin2; `seed` with maxbin2; `concoct.seed` contradicting `seed`; a contig with both `coverage` and `depths` (without `depthFile`, which replaces both).

## Example

**User Prompt:**
> Bin this 200 kb contig (coverage 5) and this 999 bp one.

**Response:**
```json
{
  "items": [
    { "binId": "bin.1", "contigIds": ["long"], "totalLength": 200000, "gcContent": 0.5, "coverage": 5.0, "completeness": null, "contamination": null, "predictedTaxonomy": "" }
  ],
  "unbinned": [], "tooShort": ["short"], "lowDepth": []
}
```

## References

- [MetagenomicsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs) — `BinContigs`
- [MetagenomicsAnalyzer.MetaBat2.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.MetaBat2.cs) — `BinContigsMetaBat2`
- [MetagenomicsAnalyzer.Concoct.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.Concoct.cs) — `BinContigsConcoct`
- [MetagenomicsAnalyzer.MaxBin.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.MaxBin.cs) — `BinContigsMaxBin`
- Alneberg J. et al. (2014) Nat Methods 11:1144 (CONCOCT).
- Wu Y.-W., Simmons B.A., Singer S.W. (2016) Bioinformatics 32:605 (MaxBin 2.0).
- Teeling H. et al. (2004) BMC Bioinformatics 5:163 (TETRA); Kang D.D. et al. (2019) PeerJ 7:e7359 (MetaBAT 2).

## See Also

- [taxonomic_profile](taxonomic_profile.md)
- [predict_functions](predict_functions.md)
