# bin_contigs

Cluster contigs into metagenome-assembled genomes (MAGs).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `bin_contigs` |
| **Method ID** | `MetagenomicsAnalyzer.BinContigs` |
| **Version** | 1.2.0 |
| **Stability** | Stable |

## Description

Two binners, chosen by `algorithm`:

- **`kmeans`** (default): repository k-means over GC content, coverage scaled by the maximum, and the TETRA
  z-score tetranucleotide signature (Teeling et al. 2004; distance `(1 - r) / 2`, strand independent).
  At most `numBins` bins; seeds are spread over the GC-sorted contigs, so the result is reproducible.
- **`metabat2`**: MetaBAT 2 (Kang et al. 2019), port of `metabat2` 2.15. The number of bins comes from the
  data. Contigs of at least `minContig` bp form the graph; 1000 bp to `minContig` can be recruited when there
  are at least 3 samples. Unbinned contigs appear in no bin.

For each bin of at least `minBinSize` bp it reports:

- **completeness** `= min(totalLength / expectedGenomeSize x 100, 100)` (length proxy)
- **contamination** `= min(stddev(GC) / 0.5 x 100, 100)` (within-bin GC spread proxy)
- mean GC content, mean coverage, and member contig ids.

Neither quality field is a CheckM marker-gene estimate (see `EstimateBinQualityFromMarkers`).

With `kmerDatabase` and `taxonomy`, `predictedTaxonomy` is filled: every contig is classified with the Kraken
algorithm and the bin takes the weighted-LCA vote of BAT (von Meijenfeldt et al. 2019) over its contigs, weighted
by their k-mers on the winning path; a taxon needs more than `taxonomySupport` (0.3) of the vote weight.

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigs` | ContigInput[] | Yes | `{ contigId, sequence, coverage, depths?, depthVariances? }` entries. |
| `numBins` | integer | No | kmeans: maximum bins / k (default 10). |
| `minBinSize` | number | No | Minimum reported bin length in bp (default 500000). |
| `expectedGenomeSize` | number | No | Expected genome size in bp (default 4000000). |
| `algorithm` | string | No | `kmeans` (default) or `metabat2`. |
| `minContig` | integer | No | metabat2: minimum contig length (default 2500, >= 1500). |
| `seed` | integer | No | metabat2: random seed (default 1). |
| `kmerDatabase` | `{ kmer, taxonId }`[] | No | Database for `predictedTaxonomy` (with `taxonomy`). |
| `taxonomy` | TaxonNodeInput[] | No | Taxonomy of `kmerDatabase`. |
| `k` | integer | No | k-mer length of `kmerDatabase` (default 31). |
| `taxonomySupport` | number | No | BAT `f`, [0, 1) (default 0.3). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[].binId` | string | Bin id (`bin.1`, `bin.2`, …). |
| `items[].contigIds` | string[] | Member contig ids. |
| `items[].totalLength` | number | Total bin length in bp. |
| `items[].gcContent` | number | Mean within-bin GC fraction [0,1]. |
| `items[].coverage` | number | Mean within-bin coverage. |
| `items[].completeness` | number | Completeness percentage. |
| `items[].contamination` | number | Contamination percentage. |
| `items[].predictedTaxonomy` | string | Lineage (`;`-separated, conflicting lineages joined by ` \| `); empty without a database or hits. |

## Errors

Empty input or all-below-`minBinSize` returns an empty list. An unknown `algorithm`, `numBins < 1`,
`expectedGenomeSize <= 0`, a negative or non-finite coverage/depth, and (metabat2) duplicate contig ids or
unequal sample counts are errors.

## Example

**User Prompt:**
> Bin these 10 contigs (200 kb each, ~50% GC, coverage 15) into a single MAG.

With `numBins = 1`, `minBinSize = 100000`:

**Response:**
```json
{
  "items": [
    { "binId": "bin.1", "totalLength": 2000000, "gcContent": 0.5, "coverage": 15.0, "completeness": 50.0, "contamination": 0.0, "predictedTaxonomy": "" }
  ]
}
```

Completeness = 2 Mb / 4 Mb × 100 = 50 %; uniform GC → contamination 0.

## References

- [MetagenomicsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs) — `BinContigs`
- [MetagenomicsAnalyzer.MetaBat2.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.MetaBat2.cs) — `BinContigsMetaBat2`
- Teeling H. et al. (2004) BMC Bioinformatics 5:163 (TETRA); Kang D.D. et al. (2019) PeerJ 7:e7359 (MetaBAT 2).

## See Also

- [taxonomic_profile](taxonomic_profile.md)
- [predict_functions](predict_functions.md)
