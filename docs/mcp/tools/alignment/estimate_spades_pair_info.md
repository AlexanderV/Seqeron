# estimate_spades_pair_info

SPAdes `PairInfoCount` stage: insert size estimation and the raw paired index of the final assembly graph (Bankevich et al. 2012, J Comput Biol 19:455; ablab/spades v3.15.5).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `estimate_spades_pair_info` |
| **Method ID** | `SequenceAssembler.AssembleDeBruijnSpadesPairInfo` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Runs the k iteration of `assemble_de_bruijn_spades` (same defaults; the contigs are SPAdes' `before_rr.fasta`) and then the `late_pair_info_count` stage (`projects/spades/pair_info_count.cpp`) for every paired-end library:

1. **Mapping.** Both mates of every pair are mapped on the edges of the final graph (after the mismatch correction) by the `BasicSequenceMapper`: k-mer index of all edges (both strands), substitution through the k-mer map of the glued bulges, threading along the edge. Library orientation (`fr`, `rf`, `ff`, `rr`) is applied first so that both mates lie on one strand.
2. **Insert size** (`InsertSizeCounter`, `insert_size_refiner.hpp`). Only pairs whose mates lie on one edge of length >= `max(minEdgeLengthForInsertSize, Nx(graph, 50))` (N50 of the edge lengths of both strands) count; the insert size is `start2 - start1 + |read2|` (start = mapped start - read start), positive values enter the histogram, the others are counted as negative. `mean`/`deviation` = two 5-sigma crops (around the median with 1.4826 x MAD, then around the mean), `median`/`mad` of the histogram cropped to median +- 5 x 1.4826 x MAD, `leftQuantile`/`rightQuantile` = the 80 % interval of that cropped histogram, `distribution` = the cropped histogram. A library without a counted pair or with a median below k + 2 is not usable (SPAdes: "Unable to estimate insert size", the later stages skip it).
3. **Raw paired index** (`LatePairedIndexFiller`, `DEFilter`). For every pair of mapped edges (e1, e2) the point `(read distance + end2 - start1 + mapped1.start - mapped2.end)` with weight 1 when more than `rawFilterThreshold` read pairs link (e1, e2) (counted through the pair and its conjugate (conj e2, conj e1)), `read distance` = `PairedRead::distance()` = the truncated mean insert size minus `|read2|` (R13-WP1, F1000: the `- |read2|` was missing, every raw distance was too large by the read length), rounding to `min(maxDistanceCoefficient x deviation x roundingCoefficient, roundingThreshold)` (0 by default: none). Every point is stored with its conjugate point `(conj e2, conj e1)` at `d - length(e1) + length(e2)`; a self-conjugate pair gets the weight twice.

Verified (R10-WP13, F920-F924): the insert size block of `final.lib_data` (mean, deviation, median, MAD, quantiles, the whole histogram) and the count of "paired reads aligned to long edges" of real spades 3.15.5 (apt) on 14 generated assemblies (15 libraries: fr, rf, ff; one or two libraries; 6 frozen in the test corpus), and an independent Python transcription (`spades_pairinfo_oracle.py`) incl. the raw index on 20 assemblies.

**Deviations:** the `DEFilter` is the reference's 2-bit counting Bloom filter (3 XXH3 hashes of the edge ids, 12 cells per estimated edge pair), so a pair seen once or twice is kept exactly when the reference's filter over-counts it by a hash collision; that needs the port's edge ids to equal the reference ids (id + 3, `ID_BIAS`), which holds when the reference's final ids are compacted (3, 5, 7, ...) and is open otherwise (F1403); `distinctEdgePairs` is the `hll<24>` estimate of `spades.log` ("Edge pairs"); reads shorter than k are mapped by SPAdes with BWA-mem (`ChooseProperMapper`), which is not ported (`ArgumentException`). **Not part of the tool:** the clustering of the raw points (`DistanceEstimation`, tool `estimate_spades_distances`), repeat resolution (`PathExtend`).

**Mate-pairs (`--mp`) and contig libraries (R19a, F1430-F1479).** `type: mate-pairs` is a `--mp` library: its reads do not build the graph (no k-mer counting, read length, coverage model or mismatch correction) and are mapped by the BWA-mem mapper of SPAdes (`BWAReadMapper`: `bwa mem` 0.7.17 `mem_align1` over the canonical edges, primary regions longer than k as k-mer ranges; one `lrand48` value per aligned read as in the `spades-core` process); a paired-end library of reads shorter than k is mapped the same way. The raw index, unique-edge storages and extenders are those of `hq-mate-pairs`. `contigLibraries` (`--trusted-contigs`): the contigs are split at runs of 10 N (other non-ACGT characters become A), their (k+1)-mers join the graph of every k with coverage 0, they are mapped on the final graph (`HybridLibrariesAligning`: `GappedPathExtractorForTrustedContigs`, `TryCloseGap` within 70 bases, gapped paths) and PathExtend adds the `TrustedContigsExtensionChooser` extender before the paired-end ones, the long-read unique-edge storage (length 500, variation 0.5) and the long-read scaffolding extender (`estimate_spades_paths`; `estimate_spades_pair_info` returns the mapped `contigLibraries`). Verified against real `spades.py` 3.15.5 on 214 `--trusted-contigs` rows and 90 `--mp` rows (before_rr, contigs, scaffolds, insert sizes, unique-edge storages) and `bwa mem` 0.7.17 on 6,900 reads (`tools/review/oracles/B10/{spades_longlib_real,spades_mp_bwa_real,bwa_mem_real_oracle}.py`). `untrusted-contigs`, `--pacbio`, `--nanopore`, `--sanger` libraries (the BWA-based `GAligner`) are not supported; neither is `mode: sc` with a contig library.

**Long reads and untrusted contigs (R26a, F2400-F2449).** `contigLibraries` of type `pacbio`, `nanopore`, `sanger` (the sequences are the reads) or `untrusted-contigs` are aligned by the SPAdes `GAligner`, close gaps of the graph before the paired-read mapping (consensus of at least two long reads, or the first contig sequence) and drive the long-read extenders; the returned `contigLibraries` paths carry their alignment count as `weight`. Real `spades.py` 3.15.5 equal on generated runs; see the De Bruijn assembly algorithm page.

**RNA mode (B10 R34c, F3450-F3459).** `mode: rna` is `spades.py --rna` (rnaSPAdes): `mda_mode.info` + `rna_mode.info`, k list from the read length, no BayesHammer; the dedicated tool `assemble_spades_rna` returns the gene / isoform names, the filtered transcript sets and takes `--ss`.

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input reads of all libraries; reads of no library are unpaired. As SPAdes, every read is cut to its longest stretch of A/C/G/T. |
| `kSizes` | array<integer> \| null | Yes | Strictly increasing odd k sizes (each >= 3), e.g. `[21, 33]`; null = `-k auto` (see `assemble_de_bruijn_spades`). |
| `libraries` | array<object> | Yes | Paired-end libraries `{insertSize, insertSizeDeviation?, orientation? (fr default\|rf\|ff\|rr), readIndices? (flat mate pairs; omitted = consecutive mates of the whole read list), type? (`paired-end` default\|`hq-mate-pairs`\|`mate-pairs`)}`. |
| `coverageBound` | number | No | Detected erroneous-connection coverage bound; omitted = fitted per k. |
| `meanCoverage` | number | No | Detected mean coverage; omitted = the model's mean. |
| `careful` | boolean | No | SPAdes `--careful` configuration (default false). |
| `correctMismatches` | boolean | No | `correct_mismatches` (default true): MismatchCorrection after the last k. |
| `driverIterationSettings` | boolean | No | `spades.py` per-k configuration (default true): gap closer only for the last k and k >= 55, mismatch correction only for the last k. |
| `kmerIndexEdgeOrder` | boolean | No | Number the initial edges like `spades-core` 3.15.5 (default true): id `2*i`, `i` = position in the list built by iterating the k-mer index (segment `XXH3_64bits(packed words) * segments >> 64`, inside a segment ascending by the packed words), the larger strand of every pair first, perfect loops last; the (coverage, id) tie order of the tip clipper then matches the real binary. false = the earlier port numbering (pairs by sorted sequence). |
| `kmerIndexSegments` | integer | No | Number of k-mer index segments used with `kmerIndexEdgeOrder` (default 10 = 10 x threads of `spades -t 1`; 160 for the default 16 threads). |
| `gapCloserEnabled` | boolean | No | `gap_closer_enable` (default true). |
| `minEdgeLengthForInsertSize` | integer | No | `min_edge_length_for_is_count` (default 0; 900 for `--meta`). |
| `rawFilterThreshold` | integer | No | `de.raw_filter_threshold` (default 2; 0 = no filtering). |
| `maxDistanceCoefficient` | number | No | `de.max_distance_coeff` (default 2.0). |
| `roundingCoefficient` | number | No | `de.rounding_coeff` (default 0.5). |
| `roundingThreshold` | number | No | `de.rounding_threshold` (default 0 = no rounding). |
| `mode` | string | No | spades.py assembly mode: default (omitted), sc (--sc, MDA single-cell: mda_mode.info simplification / pe / de parameters, k list stays 21,33,55 under kSizes omitted; with careful: careful_mda_mode.info) or isolate (--isolate: isolate_mode.info = careful_mode.info; rejects careful = true like spades.py; no BayesHammer). The preset switches are added to the explicit parameters (a flag is OR-ed, a parameter still at its SPAdes default takes the preset value). plasmid (--plasmid, plasmidSPAdes): the plasmid k list (21,33,55,77, or 21,33,55,77,99,127 for reads of at least 150 bases), the chromosome-removal stage after the simplification of the last k and the plasmid rules of repeat resolution; contigs are those of the extrachromosomal part only. meta (--meta, metaSPAdes, for metagenomes): mda_mode.info + meta_mode.info, k list 21,33,55, no k-mer coverage model, preliminary and main simplification, two-step repeat resolution (the first-phase contigs guide the second) and, with qualities/bayesHammer, the singleton k-mer filter; needs exactly one paired-end library (optionally one PacBio or Nanopore library) and rejects careful and coverageCutoff like spades.py. rna (--rna, rnaSPAdes, for RNA-Seq): mda_mode.info + rna_mode.info, k list from the read length (about one third and one half of it), no BayesHammer, poly-A/T removers, RNA simplification and isoform-resolving multi-path repeat resolution; contigs are the transcripts; takes paired-end and unpaired reads and trusted / untrusted contigs, PacBio, Nanopore and fl-rna sequences, rejects careful and mate pairs. assemble_spades_rna also returns gene / isoform names, the filtered sets and takes --ss. |
| `coverageCutoff` | string | No | spades.py `--cov-cutoff`: `off` (default, omitted), `auto` (the low threshold of the k-mer coverage model) or a positive coverage value; overrides `useCoverageThreshold` / `coverageThreshold`. |
| `contigLibraries` | array<object> | No | Contig and long-read libraries of spades.py {contigs, type? (trusted-contigs default; untrusted-contigs, pacbio, nanopore, sanger)}: --trusted-contigs / --untrusted-contigs / --pacbio / --nanopore / --sanger (contigs = the sequences, also for long reads). Contigs are split at runs of 10 N (other non-ACGT characters become A). Trusted contigs join the graph of every k and are mapped on the final graph. The other kinds are aligned by the SPAdes GAligner (BWA-mem seeds, chains, graph gap filling) before the paired-read mapping; gaps of the graph are closed with the first contig sequence (untrusted) or a partial-order-alignment consensus of at least two reads (long reads), and their alignment paths drive a long-read extender and a long-read scaffolding extender. With mode sc (scaffolding_mode old) no long-read scaffolding runs. spades.py needs at least one unpaired, paired-end or high-quality mate-pair read library besides them. In mode rna the type fl-rna (--fl-rna) is accepted as well, sanger is refused, and every sequence library drives the RNA long-read extender. |

## Output Schema

| Field | Description |
|-------|-------------|
| `assembly` | `contigs`, `totalReads`, `assembledReads`, `n50`, `longestContig`, `totalLength` (the graph's edges, SPAdes `before_rr.fasta`). |
| `edges` | Both strands of every edge: `id`, `conjugate`, `sequence`, `length` (k-mers), `coverage`. |
| `minEdgeLengthForEstimation` | The edge length bound of the insert size estimation. |
| `libraries` | Per library: `library`, `usable`, `insertSize` {`mean`, `deviation`, `median`, `medianAbsoluteDeviation`, `leftQuantile`, `rightQuantile`, `distributionInsertSizes`, `distributionCounts`}, `totalPairs`, `mappedPairs`, `negativePairs`, `distinctEdgePairs`, `rawIndex` [{`first`, `second`, `distance`, `weight`}] (edge ids of `edges`). |
| `contigLibraries` | Only with `contigLibraries` in the input: per contig library `library` (index after the paired libraries), `type`, `paths` {`edges`, `gaps` (gap before each edge, 0 for adjacent edges), `gapSequences`} - the contigs mapped on the final graph. | | Contig and long-read libraries of spades.py {contigs, type? (trusted-contigs default; untrusted-contigs, pacbio, nanopore, sanger)}: --trusted-contigs / --untrusted-contigs / --pacbio / --nanopore / --sanger (contigs = the sequences, also for long reads). Contigs are split at runs of 10 N (other non-ACGT characters become A). Trusted contigs join the graph of every k and are mapped on the final graph. The other kinds are aligned by the SPAdes GAligner (BWA-mem seeds, chains, graph gap filling) before the paired-read mapping; gaps of the graph are closed with the first contig sequence (untrusted) or a partial-order-alignment consensus of at least two reads (long reads), and their alignment paths drive a long-read extender and a long-read scaffolding extender. With mode sc (scaffolding_mode old) no long-read scaffolding runs. spades.py needs at least one unpaired, paired-end or high-quality mate-pair read library besides them. In mode rna the type fl-rna (--fl-rna) is accepted as well, sanger is refused, and every sequence library drives the RNA long-read extender. |

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: libraries is null, unknown `mode`, invalid `coverageCutoff`; ArgumentOutOfRangeException: `kSizes` null and reads of 21 bases or fewer (no k of `-k auto`); NotSupportedException (paths): a dataset whose only reads belong to `mate-pairs` (`--mp`) libraries (`spades.py`: "you should specify at least one unpaired, paired-end, or high-quality mate-pairs library!", R22b F1842); a library orientation other than fr, rf, ff, rr; an odd number of `readIndices`; reads shorter than k (BWA-mem mapper not ported) |
| — | ArgumentOutOfRangeException: even or < 3 k, library insert size <= 0, a read index out of range, negative options |

## Examples

1500-base random genome, 300-base fragments every 3 bases, 100-base mates (`fr`), `kSizes = [21]`, one library `{insertSize: 300}`: one edge per strand, `minEdgeLengthForEstimation = 1479`, insert size mean 300, deviation 0, median 300, all pairs mapped (test `PairInfo_UniformInsertSize_EstimatesTheInsertSizeExactly`).
