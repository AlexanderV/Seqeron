# bin_contigs

Cluster contigs into metagenome-assembled genomes (MAGs).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `bin_contigs` |
| **Method ID** | `MetagenomicsAnalyzer.BinContigs` |
| **Version** | 2.0.0 |
| **Stability** | Stable |

## Description

MetaBAT 2 (Kang et al. 2019), port of `metabat2` 2.15. The number of bins comes from the data: tetranucleotide
frequencies and per-sample depths; contigs of at least `minContig` bp form the graph, 1000 bp to `minContig` can be
recruited with at least 3 samples. Besides the bins the tool returns the contigs of `metabat2 --unbinned`'s files:
`unbinned`, `tooShort` (< 1000 bp) and `lowDepth`.

`completeness` and `contamination` are always null here: they need marker genes (`estimate_bin_quality`; library
`AssignBinQuality`).

With `kmerDatabase` and `taxonomy`, `predictedTaxonomy` is filled: every contig is classified with the Kraken
algorithm and the bin takes the weighted-LCA vote of BAT (von Meijenfeldt et al. 2019) over its contigs, weighted
by their k-mers on the winning path; a taxon needs more than `taxonomySupport` (0.3) of the vote weight.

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
| `k` | integer | No | k-mer length of `kmerDatabase` (default 31). |
| `taxonomySupport` | number | No | BAT `f`, [0, 1) (default 0.3). |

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

## Errors

A contig without coverage/depths (and no `depthFile`), duplicate contig ids, unequal sample counts, a negative or
non-finite depth, a malformed depth file, or an out-of-range option. Empty input returns empty lists.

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
- Teeling H. et al. (2004) BMC Bioinformatics 5:163 (TETRA); Kang D.D. et al. (2019) PeerJ 7:e7359 (MetaBAT 2).

## See Also

- [taxonomic_profile](taxonomic_profile.md)
- [predict_functions](predict_functions.md)
