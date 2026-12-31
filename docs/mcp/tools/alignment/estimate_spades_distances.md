# estimate_spades_distances

SPAdes `DistanceEstimation` stage: clustered and scaffolding paired indices of the final assembly graph (Bankevich et al. 2012, J Comput Biol 19:455; ablab/spades v3.15.5).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `estimate_spades_distances` |
| **Method ID** | `SequenceAssembler.AssembleDeBruijnSpadesDistances` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Runs `estimate_spades_pair_info` (same defaults) and then the `distance_estimation` stage (`projects/spades/distance_estimation.cpp`) for every usable paired-end library (insert size estimated):

1. **Graph distances** (`GraphDistanceFinder`, `PathProcessor`). For an edge pair (e1, e2) the lengths of the paths from the end of e1 to the start of e2 (+ `length(e1)`) found by a bounded Dijkstra / DFS (upper bound `round(mean) + size_t(deviation) - k - 2`, lower bound `gap + k + 2 - l1 - l2 - delta` with `gap = insert - 2 x read length`; 3000 vertices, 3000 recursive calls, 5 visits per vertex after 500 calls); a pair of an edge with itself also has the distance 0.
2. **Clustering** (`DistanceEstimator`). Every raw point of the pair goes to the nearest path length within `size_t(maxDistanceCoefficient x deviation)` (equal distances: half each); path lengths inside `[min - max_distance, max + max_distance]` of the raw points stay with the collected weight (possibly 0); equal distances are clustered (`linkageDistanceCoefficient` 0). Every index starts with `(e, e, 0, 0)` for every edge (`GraphPack::InitRRIndices`).
3. **Filter / refine** (`PairInfoWeightChecker`, `RefinePairedInfo`). Points lighter than `clusteredFilterThreshold` (2) are removed together with their conjugate points; intersecting clusters are merged when a symmetric point exists.
4. **Improver** (`PairInfoImprover`, twice). `RemoveContradictional`: for edges of at least `maxRepeatLength` the lighter of two points (e, e1, p1), (e, e2, p2) that no path of the right length can join is removed (with `mode: meta` `maxRepeatLength` is unbounded unless given, so nothing is removed, as `distance_estimation.cpp` does for metagenomic pipelines); `FillMissing`: the unique common part of the paths towards the second edge of a point (`SplitPathConstructor`, `GetCommonPathsEnd`) gives the intermediate points with the weight of the point they come from (added unless a cluster of the index intersects).
5. **Scaffolding index** (`SmoothingDistanceEstimator`, `cluster_info`). For the edge pairs without any connecting path the right-extended histogram (`ExtendRightDFS`) is split by `DataDivider` (`smoothingThreshold`), weighted by the library's insert size distribution (`WeightDEWrapper`), smoothed per cluster with an FFT low-pass (`PeakFinder`: baseline `smoothingPercentage`, `smoothingCutoff` lowest frequencies) and the heaviest peak of each cluster (> 0.5 of the heaviest) is kept.

Points and weights are 32-bit floats compared with the 4-ULP `math::eq` of SPAdes. Verified (R13-WP1, F1000-F1019): `spades.log` counters of real spades 3.15.5 - "library index size" before / after the clustered and the scaffolding filter, "Paired info stats: missing / contradictional", "Creating extender; library index size" - and the saved clustered / scaffolding indices (`--checkpoints all`) on 32 generated assemblies (repeat, gap, insert-size and 8000+ edge modes; 0 - 0.2 % read errors), and an independent Python transcription (`spades_de_oracle.py`) on 40 random graphs (loops, parallel and self-conjugate edges, edges of 8000+).

**Fidelity:** edge ids are the reference ids (k-mer index order; vertices made by the simplification included), FillMissing runs over the sixteen vertex chunks of one thread, amb_de is available as `ambiguousPairInfoFilter` (off in every shipped configuration); remaining deviation: equal-distance equal-coverage edges of PathProcessor are ordered by edge id (visible only past the 3000-call limit). **Not part of the tool:** repeat resolution (`PathExtend`: `estimate_spades_paths`), `prelim_gapcloser`.

**Mate-pairs (`--mp`) and contig libraries (R19a, F1430-F1479).** `type: mate-pairs` is a `--mp` library: its reads do not build the graph (no k-mer counting, read length, coverage model or mismatch correction) and are mapped by the BWA-mem mapper of SPAdes (`BWAReadMapper`: `bwa mem` 0.7.17 `mem_align1` over the canonical edges, primary regions longer than k as k-mer ranges; one `lrand48` value per aligned read as in the `spades-core` process); a paired-end library of reads shorter than k is mapped the same way. The raw index, unique-edge storages and extenders are those of `hq-mate-pairs`. `contigLibraries` (`--trusted-contigs`): the contigs are split at runs of 10 N (other non-ACGT characters become A), their (k+1)-mers join the graph of every k with coverage 0, they are mapped on the final graph (`HybridLibrariesAligning`: `GappedPathExtractorForTrustedContigs`, `TryCloseGap` within 70 bases, gapped paths) and PathExtend adds the `TrustedContigsExtensionChooser` extender before the paired-end ones, the long-read unique-edge storage (length 500, variation 0.5) and the long-read scaffolding extender (`estimate_spades_paths`; `estimate_spades_pair_info` returns the mapped `contigLibraries`). Verified against real `spades.py` 3.15.5 on 214 `--trusted-contigs` rows and 90 `--mp` rows (before_rr, contigs, scaffolds, insert sizes, unique-edge storages) and `bwa mem` 0.7.17 on 6,900 reads (`tools/review/oracles/B10/{spades_longlib_real,spades_mp_bwa_real,bwa_mem_real_oracle}.py`). `untrusted-contigs`, `--pacbio`, `--nanopore`, `--sanger` libraries (the BWA-based `GAligner`) are not supported; neither is `mode: sc` with a contig library.

**Long reads and untrusted contigs (R26a, F2400-F2449).** `contigLibraries` of type `pacbio`, `nanopore`, `sanger` (the sequences are the reads) or `untrusted-contigs` are aligned by the SPAdes `GAligner`, close gaps of the graph before the paired-read mapping (consensus of at least two long reads, or the first contig sequence) and drive the long-read extenders; the returned `contigLibraries` paths carry their alignment count as `weight`. Real `spades.py` 3.15.5 equal on generated runs; see the De Bruijn assembly algorithm page.

**RNA mode (B10 R34c, F3450-F3459).** `mode: rna` is `spades.py --rna` (rnaSPAdes): `mda_mode.info` + `rna_mode.info`, k list from the read length, no BayesHammer; the dedicated tool `assemble_spades_rna` returns the gene / isoform names, the filtered transcript sets and takes `--ss`.

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input reads of all libraries; reads of no library are unpaired. As SPAdes, every read is cut to its longest stretch of A/C/G/T. |
| `kSizes` | array<integer> \| null | Yes | Strictly increasing odd k sizes (each >= 3), e.g. `[21, 33]`; null = `-k auto` (see `assemble_de_bruijn_spades`). As spades.py, a k not smaller than the read length is also dropped from an explicit list (none left = empty result; driverIterationSettings false or mode rna keep the list). |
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
| `clusteredFilterThreshold` | number | No | `de.clustered_filter_threshold` (default 2.0): lighter clustered points are removed. |
| `linkageDistanceCoefficient` | number | No | `de.linkage_distance_coeff` (default 0.0): distances closer than `size_t(coeff x deviation)` form one cluster. |
| `maxRepeatLength` | integer | No | `max_repeat_length`: edges at least that long take part in `RemoveContradictional`. Omitted = 8000; with `mode: meta` unbounded. |
| `scaffoldingIndex` | boolean | No | `pe_params cluster_info` (default true): also fill the scaffolding index. |
| `improvePairedInfo` | boolean | No | Run the `PairInfoImprover` (default true). |
| `smoothingThreshold` | integer | No | `ade.threshold` (default 80): maximal distance between two points of a scaffolding cluster. |
| `smoothingDeltaCoefficient` | number | No | `ade.delta_coeff` (default 0.4). |
| `smoothingPercentage` | number | No | `ade.percentage` (default 0.01). |
| `smoothingCutoff` | integer | No | `ade.cutoff` (default 3): lowest Fourier frequencies kept. |
| `smoothingMinPeakPoints` | integer | No | `ade.min_peak_points` (default 3). |
| `mode` | string | No | spades.py assembly mode: default (omitted), sc (--sc, MDA single-cell: mda_mode.info simplification / pe / de parameters, k list stays 21,33,55 under kSizes omitted; with careful: careful_mda_mode.info) or isolate (--isolate: isolate_mode.info = careful_mode.info; rejects careful = true like spades.py; no BayesHammer). The preset switches are added to the explicit parameters (a flag is OR-ed, a parameter still at its SPAdes default takes the preset value). plasmid (--plasmid, plasmidSPAdes): the plasmid k list (21,33,55,77, or 21,33,55,77,99,127 for reads of at least 150 bases), the chromosome-removal stage after the simplification of the last k and the plasmid rules of repeat resolution; contigs are those of the extrachromosomal part only. meta (--meta, metaSPAdes, for metagenomes): mda_mode.info + meta_mode.info, k list 21,33,55, no k-mer coverage model, preliminary and main simplification, two-step repeat resolution (the first-phase contigs guide the second) and, with qualities/bayesHammer, the singleton k-mer filter; needs exactly one paired-end library and takes at most one further library of any kind (mate pairs, single reads, trusted / untrusted contigs, Sanger, PacBio or Nanopore); rejects careful and coverageCutoff like spades.py. rna (--rna, rnaSPAdes, for RNA-Seq): mda_mode.info + rna_mode.info, k list from the read length (about one third and one half of it), no BayesHammer, poly-A/T removers, RNA simplification and isoform-resolving multi-path repeat resolution; contigs are the transcripts; takes paired-end and unpaired reads and trusted / untrusted contigs, PacBio, Nanopore and fl-rna sequences, rejects careful and mate pairs. assemble_spades_rna also returns gene / isoform names, the filtered sets and takes --ss. rnaviral (--rnaviral, viral genomes from RNA-Seq): the meta configuration with rnaviral_mode.info, k list from the read length plus 21 and 33, no BayesHammer, single reads used; rejects careful and coverageCutoff. truseq (--truseq, TruSeq/moleculo barcodes): moleculo_mode.info, k list 21,33,45,55 (77, 99, 127 by read length), no BayesHammer; the result of the assembly stages (the spades.py 3.15.5 post-processing cannot run). metaplasmid / metaviral (--metaplasmid, --metaviral): the meta configuration with the plasmid k list, then repeated removal of low-coverage edges with repeat resolution; the result holds the circular (metaviral also linear and linear-with-repeat) sequences; one paired-end library. large-genome (--large-genome): the assembly of default; BayesHammer also filters singleton k-mers. large-genome (--large-genome): the assembly of default; BayesHammer also filters singleton k-mers. |
| `coverageCutoff` | string | No | spades.py `--cov-cutoff`: `off` (default, omitted), `auto` (the low threshold of the k-mer coverage model) or a positive coverage value; overrides `useCoverageThreshold` / `coverageThreshold`. |
| `contigLibraries` | array<object> | No | Contig and long-read libraries of spades.py {contigs, type? (trusted-contigs default; untrusted-contigs, pacbio, nanopore, sanger)}: --trusted-contigs / --untrusted-contigs / --pacbio / --nanopore / --sanger (contigs = the sequences, also for long reads). Contigs are split at runs of 10 N (other non-ACGT characters become A). Trusted contigs join the graph of every k and are mapped on the final graph. The other kinds are aligned by the SPAdes GAligner (BWA-mem seeds, chains, graph gap filling) before the paired-read mapping; gaps of the graph are closed with the first contig sequence (untrusted) or a partial-order-alignment consensus of at least two reads (long reads), and their alignment paths drive a long-read extender and a long-read scaffolding extender. With mode sc (scaffolding_mode old) no long-read scaffolding runs. spades.py needs at least one unpaired, paired-end or high-quality mate-pair read library besides them. In mode rna the type fl-rna (--fl-rna) is accepted as well, sanger is refused, and every sequence library drives the RNA long-read extender. |
| `ambiguousPairInfoFilter` | boolean | No | amb_de.enabled (off in every shipped SPAdes configuration; default false): AmbiguousPairInfoChecker. A clustered or scaffolding point between sides of simple bulges (two haplotypes) is kept when the direct weights exceed the crossed ones, whatever its own weight. |
| `ambiguousHaplomeThreshold` | number | No | amb_de.haplom_threshold (default 500): an edge belongs to one haplotype when its coverage is below 1.5 times this; only with ambiguousPairInfoFilter. |
| `readCovThreshold` | integer | No | spades.py --read-cov-threshold (default 0 = off): the graph of every k is built only from the reads whose median (k+1)-mer multiplicity (counting quotient filter over reads and reverse complements) is at least this; each mate is judged on its own. |

## Output Schema

| Field | Description |
|-------|-------------|
| `pairInfo` | The `estimate_spades_pair_info` result: `assembly`, `edges`, `minEdgeLengthForEstimation`, `libraries`. |
| `libraries` | Per usable library: `library`, `clustered` / `scaffolding` [{`first`, `second`, `distance`, `weight`, `variance`}] (both orientations of every pair, edge ids of `pairInfo.edges`), `clusteredIndexSizeBeforeFilter`, `clusteredIndexSizeAfterFilter`, `scaffoldingIndexSizeBeforeFilter`, `scaffoldingIndexSizeAfterFilter`, `improverStats` [{`missing`, `contradictional`}] (two passes), `clusteredIndexSize`. |

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: "Invalid kmer coverage histogram", as SPAdes (`CHECK_FATAL_ERROR` in `kmer_coverage_model.cpp`): in a k iteration no (k+1)-mer occurs more than 10 times (default, isolate, plasmid and careful runs, with any `coverageCutoff`; not `mode` sc / meta / rna), unless both `coverageBound` and `meanCoverage` replace the model and no coverage cut-off is used |
| — | ArgumentException: libraries is null, unknown `mode`, invalid `coverageCutoff`; ArgumentOutOfRangeException: `kSizes` null and reads of 21 bases or fewer (no k of `-k auto`); NotSupportedException (paths): a dataset whose only reads belong to `mate-pairs` (`--mp`) libraries (`spades.py`: "you should specify at least one unpaired, paired-end, or high-quality mate-pairs library!", R22b F1842); a library orientation other than fr, rf, ff, rr; an odd number of `readIndices`; a library whose insert size + deviation does not exceed k + 2 (SPAdes aborts) |
| — | ArgumentOutOfRangeException: even or < 3 k, library insert size <= 0, a read index out of range, negative options |
