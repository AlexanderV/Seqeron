# estimate_spades_paths

SPAdes `RepeatResolution` stage (PathExtend / exSPAnder): contigs and scaffolds of paired-end libraries on top of the DistanceEstimation indices (Prjibelski et al. 2014, Bioinformatics 30:i293 / Bankevich et al. 2012; ablab/spades v3.15.5).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `estimate_spades_paths` |
| **Method ID** | `SequenceAssembler.AssembleDeBruijnSpadesPathExtend` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

**Dataset-YAML libraries (B10 P30, F5900-).** `contigLibraries[].type` also takes `tslr` (long reads mapped like short reads, gaps closed by the POA consensus of at least two reads, a long-read extender and scaffolder; with BayesHammer the reads are corrected too, `qualities` = their FASTQ qualities) and `path-extend-contigs` (mapped for repeat resolution only: an extender after the paired-end ones, no scaffolder, no gap closing; refused with BayesHammer, as `spades.py` needs FASTA for it). Both are refused in mode rna. Merged reads (`mergedReadIndices`) are accepted for every paired-library type and for `single` libraries.

## Description

Runs `estimate_spades_distances` (same defaults) and then the repeat resolution of `spades.py` in its default (`base`, `scaffolding_mode old_pe_2015`) mode for paired-end libraries:

1. **Set-up** (`launcher.cpp`, `extenders_logic.cpp`, `launch_support.cpp`). Library coverage = `total_nucls / sum(total_nucls) x average coverage` (Sigma coverage x length / Sigma length of the edges); no unique-edge storage for paired-end only data (`NeedsUniqueEdgeStorage`); extenders in order: one `SimpleExtender` per library (`PathCoverWeightCounter` over the clustered index, `SimpleExtensionChooser`), one `ScaffoldingPathExtender` per library (scaffolding index, `ScaffoldingExtensionChooser`), one loop-resolving `SimpleExtender` per library (`investigate_short_loops`); seeds = canonical edges, longest first.
2. **Growth** (`CompositeExtender`). Every seed not yet covered is grown to the right, then (its conjugate) to the left, up to 10 rounds; the first extender that extends the path wins. `SimpleExtender`: the single best extension after excluding trivial / bulge path edges, edges without ideal paired info and edges whose info is ambiguous between all candidates (`single_threshold` 0.1, `weight_threshold` 0.5, `priority_coeff` 1.5); tandem two-loops and short loops (paired-info cycle count), insert-size cycles are cut (`InsertSizeLoopDetector`). `ScaffoldingPathExtender`: a unique tip candidate with paired points to the path end, the gap fixed by `CompositeGapAnalyzer` (SSW local alignment of the flanks, then Hamming overlap, artificial gap 10 / must-overlap bound `-3 x deviation`).
3. **Finalisation** (`PathExtendResolver`, `PathPolisher`, `LoopTraverser`). `Deduplicate` (sub-paths, `max_path_diff` = largest right insert size quantile), `OverlapRemover` (start / end overlaps, repeated instances cut), interstrand-bulge ends removed, uncovered edges added, gaps between non-adjacent edges closed by shortest-path search (`DijkstraGapCloser`: unique path, common prefix + gap, or a long bridge edge), tandem repeats between two path ends joined (`LoopTraverser`, N-stretch of 100), finalised again.
4. **Output** (`ScaffoldSequenceMaker`, `ScaffoldBreaker`). `scaffolds` = paths with N-filled gaps (`scaffolds.fasta`); `contigs` = scaffolds broken where the overlap after trimming is below 0 (`break_gaps`), deduplicated (`contigs.fasta`).

Verified (R14, F1120-F1159): the final `contigs.fasta` and `scaffolds.fasta` of real spades 3.15.5 (`--only-assembler`) on 56 generated assemblies (repeat, coverage-gap, insert-size / orientation, long-edge modes; 1 - 2 libraries; k 21 - 33, 1 - 2 k values; 0 - 0.2 % read errors), and an independent Python transcription (`spades_pe_oracle.py`, `spades_ssw_oracle.py`) on 40 random graphs.

**Mate-pair libraries (R15c, F1280-F1288).** A library of `type` `hq-mate-pairs` (`--hqmp`; needs a paired-end library as well) changes the stages as SPAdes does: its raw paired index is neither filtered nor rounded, `DistanceEstimation` and the gap closer skip it, its reads build the graph and count in the library coverage and in `max_path_diff` / `max_polisher_gap`. The launcher then fills the unique-edge storages (`ScaffoldingUniqueEdgeAnalyzer`: edges of at least `max(2000, largest mate-pair insert size)` whose coverage lies strictly within median x (1 +- 0.5) of the long edges, x (1 +- 50) when the coverage of the long edges is not uniform, `CoverageUniformityAnalyzer`; then the series of decreasing lengths, step 300 down to 500) and adds, after the paired-end extenders, one mate-pair `ScaffoldingPathExtender` per library and storage (`ExtensionChooser2015`: from the last unique edge of the path the next unique edge that at least 2 pairs of the raw index connect within `[length - IS_max, length + max(5 x deviation, IS_max)]`; edges that are connected in the graph within twice the unique length count double; the continuation must be unique within the relative cutoff 2.0 and the best one in the backward direction as well; gap = median distance - length, at least `k + 10`, no gap joiner) with `UsedUniqueStorage` (a unique edge is used by one path), and the `MatePairGapCloser` in the path polisher. Verified: final `contigs.fasta`, `scaffolds.fasta` and the unique-edge storage counters of real spades 3.15.5 on 113 of 114 generated assemblies (the 114th differs before repeat resolution, F1286), independent Python transcription on 30 random graphs. `mate-pairs` (`--mp`, BWA-mem in SPAdes) and a mate-pair library without a paired-end library are not supported.

**Fidelity:** edge ids are the reference ids, so ties resolved by id follow them; remaining deviations: the moleculo pipeline is not part of the stage (RNA mode and its strand-specific selection: see below); the SIMD passes of SSW are replaced by their scalar equivalent.

**Single-cell mode, coordinated coverage (R22b, F1840-F1848).** `mode: sc` selects `scaffolding_mode old` and `uneven_depth` (`mda_mode.info`): hq-mate-pair libraries add no extender, trusted-contig libraries keep only the long-read extender (no unique-edge storage, no long-read scaffolding), and the paired-end extender uses the coverage of the path (`CoverageAwareIdealInfoProvider`) instead of the library coverage; 100 of 100 generated real `--sc` runs with an hq-mate-pair library and 100 of 100 with a trusted-contig library are equal (before `uneven_depth` was ported 92 and 99 were). `useCoordinatedCoverage` (default false, `pe_params.info use_coordinated_coverage`) appends the coordinated-coverage extender of library 0: real spades changes the contigs on 59 of 220 generated repeat rows, the port equals the real output on 105 of them. `--mp` libraries alone are rejected like `spades.py` does. The polisher gap is at least 10000 when a contig library exists. `-t 16` against `-t 1` (110 rows): the improver counters are equal; one row differs in the raw-pair filter (open).

**Mate-pairs (`--mp`) and contig libraries (R19a, F1430-F1479).** `type: mate-pairs` is a `--mp` library: its reads do not build the graph (no k-mer counting, read length, coverage model or mismatch correction) and are mapped by the BWA-mem mapper of SPAdes (`BWAReadMapper`: `bwa mem` 0.7.17 `mem_align1` over the canonical edges, primary regions longer than k as k-mer ranges; one `lrand48` value per aligned read as in the `spades-core` process); a paired-end library of reads shorter than k is mapped the same way. The raw index, unique-edge storages and extenders are those of `hq-mate-pairs`. `contigLibraries` (`--trusted-contigs`): the contigs are split at runs of 10 N (other non-ACGT characters become A), their (k+1)-mers join the graph of every k with coverage 0, they are mapped on the final graph (`HybridLibrariesAligning`: `GappedPathExtractorForTrustedContigs`, `TryCloseGap` within 70 bases, gapped paths) and PathExtend adds the `TrustedContigsExtensionChooser` extender before the paired-end ones, the long-read unique-edge storage (length 500, variation 0.5) and the long-read scaffolding extender (`estimate_spades_paths`; `estimate_spades_pair_info` returns the mapped `contigLibraries`). Verified against real `spades.py` 3.15.5 on 214 `--trusted-contigs` rows and 90 `--mp` rows (before_rr, contigs, scaffolds, insert sizes, unique-edge storages) and `bwa mem` 0.7.17 on 6,900 reads (`tools/review/oracles/B10/{spades_longlib_real,spades_mp_bwa_real,bwa_mem_real_oracle}.py`). `untrusted-contigs`, `--pacbio`, `--nanopore`, `--sanger` libraries (the BWA-based `GAligner`) are not supported; neither is `mode: sc` with a contig library.

**Long reads and untrusted contigs (R26a, F2400-F2449).** `contigLibraries` of type `pacbio`, `nanopore`, `sanger` (the sequences are the reads) or `untrusted-contigs` are aligned by the SPAdes `GAligner`, close gaps of the graph before the paired-read mapping (consensus of at least two long reads, or the first contig sequence) and drive the long-read extenders; the returned `contigLibraries` paths carry their alignment count as `weight`. Real `spades.py` 3.15.5 equal on generated runs; see the De Bruijn assembly algorithm page.

**Unpaired reads (B10 R24b, F2220).** `libraries: []` is `spades.py -s`: the single-read paths of the final graph extend the seeds (`contigs.fasta`, `scaffolds.fasta`). With a paired-end library the reads of no pair belong to it (`-1 -2 -s`).

**RNA mode (B10 R34c, F3450-F3459).** `mode: rna` is `spades.py --rna` (rnaSPAdes): `mda_mode.info` + `rna_mode.info`, k list from the read length, no BayesHammer; the dedicated tool `assemble_spades_rna` returns the gene / isoform names, the filtered transcript sets and takes `--ss`.

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input reads of all libraries; reads of no library are unpaired (-s). As SPAdes, every read is cut to its longest stretch of A/C/G/T. |
| `kSizes` | array<integer> \| null | Yes | Strictly increasing odd k sizes (each >= 3), e.g. `[21, 33]`; null = `-k auto` (see `assemble_de_bruijn_spades`). As spades.py, a k not smaller than the read length is also dropped from an explicit list (none left = empty result; driverIterationSettings false or mode rna keep the list). |
| `libraries` | array<object> | Yes | Paired libraries {insertSize, insertSizeDeviation?, orientation? (fr default\\|rf\\|ff\\|rr), readIndices? (flat mate pairs; omitted = consecutive mates of the whole read list, an even number of reads), type? (`paired-end` default\\|`hq-mate-pairs`)}. |
| `coverageBound` | number | No | Detected erroneous-connection coverage bound; omitted = fitted by the k-mer coverage model per k. |
| `meanCoverage` | number | No | Detected mean coverage; omitted = the model's mean. |
| `careful` | boolean | No | SPAdes --careful configuration (default false). |
| `correctMismatches` | boolean | No | correct_mismatches (default true): MismatchCorrection after the last k. |
| `driverIterationSettings` | boolean | No | driver_iteration_settings (default true = spades.py). |
| `kmerIndexEdgeOrder` | boolean | No | Number the initial edges like `spades-core` 3.15.5 (default true): id `2*i`, `i` = position in the list built by iterating the k-mer index (segment `XXH3_64bits(packed words) * segments >> 64`, inside a segment ascending by the packed words), the larger strand of every pair first, perfect loops last; the (coverage, id) tie order of the tip clipper then matches the real binary. false = the earlier port numbering (pairs by sorted sequence). |
| `kmerIndexSegments` | integer | No | Number of k-mer index segments used with `kmerIndexEdgeOrder` (default 10 = 10 x threads of `spades -t 1`; 160 for the default 16 threads). |
| `gapCloserEnabled` | boolean | No | gap_closer_enable (default true). |
| `scaffolding` | boolean | No | use_scaffolder + scaffolder.enabled (default true): scaffolding extender and loop traversal (stretches of N can still come from the loop resolver and the polisher). |
| `singleThreshold` | number | No | extension_options.single_threshold (default 0.1). |
| `weightThreshold` | number | No | extension_options.weight_threshold (default 0.5). |
| `priorityCoefficient` | number | No | extension_options.priority_coeff (default 1.5). |
| `normalizeWeight` | boolean | No | normalize_weight (default true). |
| `clusterThreshold` | number | No | scaffolder.cl_threshold (default 0). |
| `varianceCoefficient` | number | No | scaffolder.var_coeff (default 3.0). |
| `useCoordinatedCoverage` | boolean | No | pe_params.info use_coordinated_coverage (default false): appends the coordinated-coverage extender of library 0 after all other extenders (real spades 3.15.5 changes the output on 59 of 220 generated repeat rows). |
| `coordinatedCoverageMaxEdgeLength` | integer | No | coordinated_coverage.max_edge_length_repeat (default 300). |
| `coordinatedCoverageDelta` | number | No | coordinated_coverage.delta (default 0.5). |
| `coordinatedCoverageMinPathLength` | integer | No | coordinated_coverage.min_path_len (default 1000). |
| `useLocalAlignmentGapJoiner` | boolean | No | scaffolder.use_la_gap_joiner (default true). |
| `minGapScore` | number | No | scaffolder.min_gap_score (default 0.7). |
| `maxCanOverlap` | number | No | scaffolder.max_can_overlap (default 1.0). |
| `shortOverlap` | integer | No | scaffolder.short_overlap (default 6). |
| `artificialGap` | integer | No | scaffolder.artificial_gap (default 10). |
| `overlapRemoval` | boolean | No | overlap_removal.enabled (default true). |
| `avoidReverseComplementConnections` | boolean | No | avoid_rc_connections (default true). |
| `loopTraversal` | boolean | No | loop traversal (default true; needs scaffolding). |
| `maxPolisherGap` | integer | No | Upper bound of the gaps the polisher closes; omitted = the largest right insert size quantile (of the mate-pair libraries as well). |
| `uniqueLengthUpperBound` | integer | No | `scaffolding2015.unique_length_upper_bound` (default 2000): minimal length of the main unique-edge storage (mate-pair libraries only; raised to the largest mean insert size of the hq-mate-pair libraries). |
| `uniqueLengthLowerBound` | integer | No | `scaffolding2015.unique_length_lower_bound` (default 500): the shortest storage of the series of decreasing lengths. |
| `uniqueLengthStep` | integer | No | `scaffolding2015.unique_length_step` (default 300). |
| `uniqueCoverageVariation` | number | No | `uniqueness_analyser.unique_coverage_variation` (default 0.5). |
| `uniquenessAnalyser` | boolean | No | `uniqueness_analyser.enabled` (default true). |
| `nonuniformCoverageVariation` | number | No | `uniqueness_analyser.nonuniform_coverage_variation` (default 50). |
| `uniformityFractionThreshold` | number | No | `uniqueness_analyser.uniformity_fraction_threshold` (default 0.8). |
| `relativeWeightCutoff` | number | No | `scaffolding2015.relative_weight_cutoff` (default 2.0). |
| `graphConnectivityMaxEdges` | integer | No | `scaffolding2015.graph_connectivity_max_edges` (default 200000). |
| `mode` | string | No | spades.py assembly mode: default (omitted), sc (--sc, MDA single-cell: mda_mode.info simplification / pe / de parameters, k list stays 21,33,55 under kSizes omitted; with careful: careful_mda_mode.info) or isolate (--isolate: isolate_mode.info = careful_mode.info; rejects careful = true like spades.py; no BayesHammer). The preset switches are added to the explicit parameters (a flag is OR-ed, a parameter still at its SPAdes default takes the preset value). plasmid (--plasmid, plasmidSPAdes): the plasmid k list (21,33,55,77, or 21,33,55,77,99,127 for reads of at least 150 bases), the chromosome-removal stage after the simplification of the last k and the plasmid rules of repeat resolution; contigs are those of the extrachromosomal part only. meta (--meta, metaSPAdes, for metagenomes): mda_mode.info + meta_mode.info, k list 21,33,55, no k-mer coverage model, preliminary and main simplification, two-step repeat resolution (the first-phase contigs guide the second) and, with qualities/bayesHammer, the singleton k-mer filter; needs exactly one paired-end library and takes at most one further library of any kind (mate pairs, single reads, trusted / untrusted contigs, Sanger, PacBio or Nanopore); rejects careful and coverageCutoff like spades.py. rna (--rna, rnaSPAdes, for RNA-Seq): mda_mode.info + rna_mode.info, k list from the read length (about one third and one half of it), no BayesHammer, poly-A/T removers, RNA simplification and isoform-resolving multi-path repeat resolution; contigs are the transcripts; takes paired-end and unpaired reads and trusted / untrusted contigs, PacBio, Nanopore and fl-rna sequences, rejects careful and mate pairs. assemble_spades_rna also returns gene / isoform names, the filtered sets and takes --ss. rnaviral (--rnaviral, viral genomes from RNA-Seq): the meta configuration with rnaviral_mode.info, k list from the read length plus 21 and 33, no BayesHammer, single reads used; rejects careful and coverageCutoff. truseq (--truseq, TruSeq/moleculo barcodes): moleculo_mode.info, k list 21,33,45,55 (77, 99, 127 by read length), no BayesHammer; the result of the assembly stages (the spades.py 3.15.5 post-processing cannot run). metaplasmid / metaviral (--metaplasmid, --metaviral): the meta configuration with the plasmid k list, then repeated removal of low-coverage edges with repeat resolution; the result holds the circular (metaviral also linear and linear-with-repeat) sequences; one paired-end library. large-genome (--large-genome): the assembly of default; BayesHammer also filters singleton k-mers. |
| `coverageCutoff` | string | No | spades.py `--cov-cutoff`: `off` (default, omitted), `auto` (the low threshold of the k-mer coverage model) or a positive coverage value; overrides `useCoverageThreshold` / `coverageThreshold`. |
| `disableRepeatResolution` | boolean | No | spades.py `--disable-rr` (`rr_enable false`): no pair info, distance estimation or path extension; the contigs are `before_rr.fasta` (the canonical simplified graph edges, one single-edge path each, edge id order), there are no scaffolds. Default false. |
| `contigLibraries` | array<object> | No | Contig and long-read libraries of spades.py {contigs, type? (trusted-contigs default; untrusted-contigs, pacbio, nanopore, sanger, tslr, path-extend-contigs)}: --trusted-contigs / --untrusted-contigs / --pacbio / --nanopore / --sanger (contigs = the sequences, also for long reads). Contigs are split at runs of 10 N (other non-ACGT characters become A). Trusted contigs join the graph of every k and are mapped on the final graph. The other kinds are aligned by the SPAdes GAligner (BWA-mem seeds, chains, graph gap filling) before the paired-read mapping; gaps of the graph are closed with the first contig sequence (untrusted) or a partial-order-alignment consensus of at least two reads (long reads), and their alignment paths drive a long-read extender and a long-read scaffolding extender. With mode sc (scaffolding_mode old) no long-read scaffolding runs. spades.py needs at least one unpaired, paired-end or high-quality mate-pair read library besides them. In mode rna the type fl-rna (--fl-rna) is accepted as well, sanger is refused, and every sequence library drives the RNA long-read extender. |
| `ambiguousPairInfoFilter` | boolean | No | amb_de.enabled (off in every shipped SPAdes configuration; default false): AmbiguousPairInfoChecker. A clustered or scaffolding point between sides of simple bulges (two haplotypes) is kept when the direct weights exceed the crossed ones, whatever its own weight. |
| `ambiguousHaplomeThreshold` | number | No | amb_de.haplom_threshold (default 500): an edge belongs to one haplotype when its coverage is below 1.5 times this; only with ambiguousPairInfoFilter. |
| `scaffoldGraph` | boolean | No | scaffold_graph construct + output (off in every shipped SPAdes configuration; default false): also return scaffold_graph.data and scaffold_graph_single.dot; contigs and scaffolds do not change. |
| `systemNloptStopRule` | boolean | No | x-tolerance test of the k-mer coverage model fit: true (default) = NLopt 2.7.1 as linked by the Debian/Ubuntu spades 3.15.5 build; false = the NLopt bundled with the SPAdes sources. On flat likelihoods the fitted coverage bound can differ. |
| `keepPreliminarySettings` | boolean | No | mode meta only (default true = spades.py 3.15.5): when the first of the two repeat resolutions has no usable library (no insert size estimate, no PacBio / Nanopore reads), RepeatResolution returns before restoring pe_params and the second one runs with prelim_pe (scaffolding_mode old, no overlap removal, no coordinated coverage); false = the second one always runs with the meta pe.params. |
| `readCovThreshold` | integer | No | spades.py --read-cov-threshold (default 0 = off): the graph of every k is built only from the reads whose median (k+1)-mer multiplicity (counting quotient filter over reads and reverse complements) is at least this; each mate is judged on its own. |

## Output Schema

| Field | Description |
|-------|-------------|
| `edges` | Both strands of every edge of the final graph: `id`, `conjugate`, `sequence`, `length`, `coverage`. |
| `scaffolds` | Final paths (`scaffolds.fasta`), longest first: `edges` (ids), `gaps` (gap before each edge; 0 for adjacent edges), `sequence` (N-filled gaps), `coverage`. |
| `contigs` | Scaffolds broken at gaps and deduplicated (`contigs.fasta`), longest first; same fields. |
| `uniqueEdgeStorages` | Mate-pair stage: the unique-edge storages in the order SPAdes creates them (main, then the decreasing lengths): `minLength` and the unique edge ids (both strands). Empty without a mate-pair library. |
| `scaffoldGraphData`, `scaffoldGraphDot` | With `scaffoldGraph`: the text of `K<k>/path_extend/scaffold_graph.data` and `scaffold_graph_single.dot` (real `spades-core` files, byte for byte on the R30a rows); null otherwise. |
| `scaffolds[].componentId`, `scaffolds[].name` (same for `contigs`) | `mode: plasmid` only: the connected component of the path in the final graph (0 = the largest) and the SPAdes header `NODE_i_length_L_cov_C_component_N`; omitted otherwise. |
| `chromosomeCoverage` | `mode: plasmid` only: the median coverage of the edges longer than 1000 that the chromosome-removal stage used (0 = no such edge); omitted otherwise. |
| `scaffolds[].componentId`, `scaffolds[].name` (same for `contigs`) | `mode: plasmid` only: the connected component of the path in the final graph (0 = the largest) and the SPAdes header `NODE_i_length_L_cov_C_component_N`; omitted otherwise. |
| `chromosomeCoverage` | `mode: plasmid` only: the median coverage of the edges longer than 1000 that the chromosome-removal stage used (0 = no such edge); omitted otherwise. |

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: "Invalid kmer coverage histogram", as SPAdes (`CHECK_FATAL_ERROR` in `kmer_coverage_model.cpp`): in a k iteration no (k+1)-mer occurs more than 10 times (default, isolate, plasmid and careful runs, with any `coverageCutoff`; not `mode` sc / meta / rna), unless both `coverageBound` and `meanCoverage` replace the model and no coverage cut-off is used |
| — | ArgumentException: libraries is null, unknown `mode`, invalid `coverageCutoff`; ArgumentOutOfRangeException: `kSizes` null and reads of 21 bases or fewer (no k of `-k auto`); also ArgumentException (paths): a dataset whose only reads belong to `mate-pairs` (`--mp`) libraries (`spades.py`: "you should specify at least one unpaired, paired-end, or high-quality mate-pairs library!", R22b F1842); a library orientation other than fr, rf, ff, rr; an odd number of `readIndices`; a library whose insert size + deviation does not exceed k + 2 (SPAdes aborts) |
| — | ArgumentOutOfRangeException: even or < 3 k, library insert size <= 0, a read index out of range |

## Source

- Algorithm source: [SequenceAssembler.AssembleDeBruijnSpadesPathExtend](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SpadesPathExtend.cs#L701)
- Test spec: `tests/TestSpecs/ASSEMBLY-DBG-001.md`
