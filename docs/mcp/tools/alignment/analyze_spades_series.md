# analyze_spades_series

Per-edge abundance profiles across a series of samples, as the SeriesAnalysis stage of SPAdes 3.15.5 (`spades.py --meta --series-analysis <yaml>`): the reads are assembled up to the graph on which pair information is counted and every canonical edge (and every fragmentSize piece) gets, per sample, the winsorised mean of the multiplicities of its k-mers (none when fewer than 70 % of its k-mers have a profile). Returns edges_sqn (FASTA), edges_mpl and edge_fragments_mpl (lines 'id length a1 ... an '). The profiles are either the .kmm / .bpr files of SPAdes' kmer_multiplicity_counter (base64) or per-sample k-mer counts combined by its rules. Verified file for file against spades-core. In memory and single-threaded.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `analyze_spades_series` |
| **Method ID** | `SequenceAssembler.AnalyzeSpadesSeries` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SpadesSeriesAnalysis.cs#L291](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SpadesSeriesAnalysis.cs#L291)
- Algorithm: [De Bruijn graph assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Reads of the assembled sample: consecutive mates (read 2i, read 2i + 1) of one paired library unless libraries gives readIndices. |
| `profileK` | integer | Yes | k of the multiplicity index (2..128; independent of the assembly k). |
| `minLength` | integer | Yes | min_len of the config: shorter edges and trailing pieces are skipped. |
| `fragmentSize` | integer | Yes | frag_size of the config (> 0). |
| `sampleKmerCounts` | array | No | One object per sample {kmer: count} (both strands are added up). Give this or kmmBase64 + bprBase64. |
| `kmmBase64` | string | No | <kmer_mult>.kmm, base64. |
| `bprBase64` | string | No | <kmer_mult>.bpr, base64. |
| `sampleCount` | integer | No | sample_cnt of the config; required with kmmBase64. |
| `minSamples` | integer | No | kmer_multiplicity_counter -s with sampleKmerCounts (default 1): samples that must hold a k-mer. |
| `minMultiplicity` | integer | No | kmer_multiplicity_counter -m with sampleKmerCounts (default 5): a k-mer of a single sample needs a larger count. |
| `libraries` | array | No | Paired-end libraries {insertSize, insertSizeDeviation?, orientation?, readIndices?, type?}; omitted = one FR library of consecutive mates. |
| `kSizes` | array | No | Strictly increasing odd k sizes of the assembly; omitted = the choice of spades.py for the mode. |
| `mode` | string | No | spades.py assembly mode: meta (default), default, sc, isolate, plasmid or rnaviral. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `edgesFasta` | string | `edges_sqn`: every canonical edge as `>NODE_<edge id>_length_<bases>`. |
| `edgeProfiles` | string | `edges_mpl`: `id length a1 ... an ` per edge with a profile. |
| `edgeFragmentProfiles` | string | `edge_fragments_mpl`: the same per `fragmentSize` piece (`id_SUBSTR(from,to)`). |
| `profiledKmers` | integer | Number of k-mers in the multiplicity index. |

## Errors

| Code | Message |
|------|---------|
| 4001 | No reads, neither or both profile sources, an index file that does not fit profileK / sampleCount, fragmentSize <= 0, invalid k sizes or libraries |

## Examples

### Two samples

**Input**

```json
{"reads": ["ACGT... (mate 1)", "... (mate 2)"], "profileK": 31, "minLength": 100, "fragmentSize": 1000, "sampleKmerCounts": [{"ACGTACGTACGTACGTACGTACGTACGTACG": 12}, {"ACGTACGTACGTACGTACGTACGTACGTACG": 40}]}
```

**Output**

```json
{"edgesFasta": ">NODE_3_length_1520\n...", "edgeProfiles": "3 1520 11.9 40.2 \n", "edgeFragmentProfiles": "3_SUBSTR(0,1000) 1000 12 40.1 \n...", "profiledKmers": 20480}
```
