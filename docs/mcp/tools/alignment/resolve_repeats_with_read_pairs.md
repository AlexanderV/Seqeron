# resolve_repeats_with_read_pairs

Velvet Pebble read-pair repeat resolution on the de Bruijn graph (Zerbino, Birney et al. 2009; Velvet 1.2.10 `shortReadPairs.c`, `scaffold.c`, `readCoherentGraph.c`).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `resolve_repeats_with_read_pairs` |
| **Method ID** | `SequenceAssembler.ResolveRepeatsWithReadPairs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Nodes are the unitigs of the double-stranded k-mer graph of all reads; unique nodes follow `isUniqueSolexa` (length > 50 k-mers, coverage against `expectedCoverage` = Velvet `-exp_cov`). Both mates of every pair are placed on the nodes; read-pair connections (distance and variance from the insert size) are kept when they have at least `minPairCount` pairs (`-min_pair_count`) and at least `pairedExpFraction` (`-paired_exp_fraction`) of the expected count. From every unique node (and its twin) the nodes within insert distance are explored, the unique consistent path through repeat nodes is absorbed and the next unique node is merged, joining unique nodes through the repeat; repeated to convergence. Pairs are FR (read 1 forward, read 2 on the opposite strand); `insertLength` is the fragment length (`-ins_length`). Single-read connections (`projectFromSingleRead`, `singleReadConnections`, always on in Velvet), `-scaffolding` gap jumps (`scaffolding`: a node without a clear path is joined to its opposite node of smaller |id| through `max(estimated gap, 10)` N), a second library (`pairs2`, `insertLength2`, `insertStdDev2`; Velvet categories, 1 + number of libraries Pebble rounds), mate-pair (shadow) libraries (`matePair[2]` = `-shortMatePaired[2]`) and circularised same-strand libraries (`sameStrand[2]`: the first read of each pair is reverse-complemented, Velvet manual 4.1.2) are modelled; `cleanGraph` / `coverageCutoff` run Velvet's pre-resolution cleaning (the DBG unit's tip clipping, Tour Bus, `clipTipsHard`, `-cov_cutoff`). Node graph (R9-WP1): the whole stage runs on Velvet's node graph as `shortReadPairs.c` / `scaffold.c` / `run2.c` do - the read-order graph with per-node read starts, the connection splay trees turned into lists once per round and updated in place (`recenterNode`, `recenterLocalScaffold`, `absorbExtensionInScaffold`, `adjustShortReads`), `correctGraphLocally` on the live graph, gap markers (N), renumbered nodes, dubious reads (reads on nodes removed by `-cov_cutoff` are skipped and their pairs detached), `-cov_cutoff auto` (`autoCoverageCutoff`), contigs = nodes of at least k k-mers (`exportLongNodeSequences`). Long reads (R10-WP16, `longReads`): the node graph carries their passage markers, Rock Band and Pebble's `projectFromLongRead` / `concatenateLongReads` / `adjustLongReads` act on them (30 + 30 real `velvetg` assemblies identical). `-coverage_mask` (`coverageMask`) and the `velveth` hash length (`velvethHashLength`) are modelled. Reference sequences (R13, `references`; 98 + 14 + 28 + 37 real `velvetg` assemblies identical, `Roadmaps` and `PreGraph` files byte for byte), paired long reads (`longPairs`), `-max_coverage` and `-conserveLong` are modelled on the node graph. Velvet 1.2.10 has no `max_gap` parameter.

Defaults are those of `velvetg` 1.2.10 (R24a): every parameter left out behaves as the option left off the `velvetg` command line, with `expectedCoverage` omitted meaning `-exp_cov auto`. Contigs therefore keep lower-case letters where no read position covers them.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Pebble.cs#L114](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Pebble.cs#L114)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md) (section 5.3.2; R4-WP13: read-start annotation, `-ins_length` estimation, `-exp_cov auto`, `correctGraphLocally`)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `pairs` | array<object> | Yes | Read pairs `{read1, read2}` as sequenced (FR). |
| `k` | integer | Yes | k-mer size (>= 2, odd recommended). |
| `insertLength` | number | No | Fragment length >= 0 (`-ins_length`; 0 runs as velvetg); omitted = estimated per Pebble round from pairs whose reads lie on one node (`estimateLibraryInsertLength`). |
| `insertStdDev` | number | No | Insert length standard deviation >= 0; omitted = insert/10 for a given insert length, the estimated deviation for an estimated one. Given without `insertLength` it is kept for a library that cannot be estimated (`run2.c`). |
| `expectedCoverage` | number | No | Expected k-mer coverage of unique regions > 0 (`-exp_cov`); omitted = `-exp_cov auto` (length-weighted median node coverage, `estimated_cov`). |
| `minPairCount` | integer | No | `-min_pair_count` (default 5). |
| `pairedExpFraction` | number | No | `-paired_exp_fraction` (default 0.1). |
| `minContigLength` | integer | No | Contigs shorter than this are dropped (default 0). |
| `extraReads` | array<string> | No | Additional unpaired reads contributing to the graph. |
| `singleReadConnections` | boolean | No | Single-read (direct) connections, `projectFromSingleRead` (default true). |
| `scaffolding` | boolean | No | `-scaffolding` (default true): N gap jumps. |
| `matePair` | boolean | No | Library 1 is a mate-pair (shadow) library, `-shortMatePaired yes` (default false). |
| `sameStrand` | boolean | No | Library 1 reads are same-strand (circularisation): the first read of each pair is reverse-complemented (default false = FR). |
| `pairs2` | array<object> | No | Second library read pairs (`-shortPaired2`). |
| `insertLength2` | number | No | Second library fragment length >= 0 (`-ins_length2`); omitted = estimated. |
| `insertStdDev2` | number | No | Second library standard deviation >= 0 (`-ins_length2_sd`); omitted = insert/10 or the estimated deviation. |
| `matePair2` | boolean | No | Second library is a mate-pair library (`-shortMatePaired2 yes`). |
| `sameStrand2` | boolean | No | Second library reads are same-strand (circularisation), see sameStrand (default false). |
| `cleanGraph` | boolean | No | Velvet's graph cleaning before Pebble (tip clipping, Tour Bus, `clipTipsHard`). Default true: `velvetg` always does this; false = the raw unitig graph. |
| `coverageCutoff` | number | No | `-cov_cutoff`. Omitted = not given (no removal, except that `-exp_cov auto` implies `-cov_cutoff auto`); 0 = no removal. |
| `localCorrection` | boolean | No | Run `correctGraphLocally` (local tip clipping / Tour Bus that handicap nodes of the marked area) before every Pebble step (default true = Velvet). |
| `autoCoverageCutoff` | boolean | No | `-cov_cutoff auto` when `coverageCutoff` is omitted. Omitted = as `velvetg`: on exactly when `expectedCoverage` is omitted; false = never. |
| `coverageMask` | integer | No | `-coverage_mask`: regions of a contig covered by fewer read positions are lower case. Default 1 as `velvetg`; 0 = off (all upper case). |
| `velvethHashLength` | boolean | No | The hash length `velveth` uses (`run.c`): k above 31 -> 31, even k -> k-1 (default true since R21a, as `velveth` always does; false = k as given, an even k is then an error). |
| `longReads` | array<string> | No | Reads declared `velveth -long` (node graph, odd k): unpaired long reads tracked as passage markers (no coverage, no read start); `readCoherentGraph` (Rock Band) bridges unique nodes with them and Pebble projects their single-read connections (`projectFromLongRead`) and hands their markers on (`concatenateLongReads`, `adjustLongReads`). Numbered after the pair reads and `extraReads`. |
| `longMultCutoff` | integer | No | `-long_mult_cutoff` (default 2). |
| `longCoverageCutoff` | number | No | `-long_cov_cutoff` (negative = off, default): nodes with long-read coverage per k-mer (integer quotient) below it are removed. |
| `references` | array<string> | No | Reference sequences (`velveth -reference`; node graph, odd k): reads that map once onto a reference are annotated against it (`splayTable.c` `computeClearHSPs` / `findOrInsertOccurenceInSplayTable`), the reference stretches up to the last read-annotated position stay in the graph as nodes with passage markers whatever their coverage (pre-markers `preGraph.c` / `concatenatedPreGraph.c`, reference mappings and node masks `graphReConstruction.c`), the cut-offs spare nodes that carry a reference marker (`hasReferenceMarker`, `terminalReferenceMarker`), Tour Bus does not merge two parallel reference paths (`pathContainsReference`), `removeLowArcs` and `removeLowCoverageReferenceNodes` (`run2.c`) act on the cut-off. A character other than A, C, G, T is an N: the k-mers around an N run are not hashed. |
| `longPairs` | array<object> | No | Paired long reads {read1, read2} (`velveth -longPaired`; node graph), numbered after `longReads`: Pebble projects the mates of their markers (`projectFromLongRead`, insert length `longInsertLength`) and the library adds one Pebble round (`pairedCategories`). |
| `longInsertLength` | number | No | `-ins_length_long` (sign not checked, as velvetg); omitted = estimated from the long pairs that lie on one node. |
| `longInsertStdDev` | number | No | `-ins_length_long_sd` (sign not checked, as velvetg); omitted = insert / 10 or the estimated deviation. |
| `maxCoverage` | number | No | `-max_coverage` (>= 0; omitted = off): nodes whose coverage per k-mer (integer quotient) is above it are removed after the low-coverage removals (`removeHighCoverageNodes`). |
| `conserveLong` | boolean | No | `-conserveLong yes` (default false): the pre-graph tips are not clipped (`clipTips_pg`) and `clipTipsHard` keeps every node that carries a passage marker. |
| `kMax` | integer | No | Multi-k driver `velveth DIR m,M,s` (`run.c`; F1191): with `kMax` set, `k` is the first hash length m and every k = m, m + step, ... below `kMax` (exclusive, at most 32) is assembled on its own as `velvetg` does on `DIR_k` (even m decremented, m above 31 reduced to 31); node graph only. Contigs / counts of the result are those of the last hash length, `hashLengths` holds every one. Omitted = the single k. |
| `kStep` | integer | No | Step s of the multi-k driver (needs `kMax`): default 2, a non-positive step is replaced by 2, an odd one incremented. |
| `runReport` | boolean | No | `velvetg -exportFiltered yes` and `-unused_reads yes` (F1192; node graph only, not with `kMax`): the result carries `report` with the sequences of the nodes the low- / high-coverage cut-offs removed (`lowCoverageContigs.fa`, `highCoverageContigs.fa`; nodes longer than the minimum contig k-mer length, gaps as N, node orientation) and the read usage (`usedReadCount` of the "using u/n reads" line, the 1-based ids of `UnusedReads.fa`). Default false. |
| `emulatePackagedVelvetgUnguardedRead` | boolean | No | The packaged velvetg 1.2.10 binary (F1190): `cleanUpRedundancy` indexes `slowToFastMapping[finish - 1]` without the published `finish != 0` guard and reads the malloc header at index -1 for a slow node that is empty at the front (reads starting with an `A^k` stretch, F1068). Default true (the real binary); false = the published guarded text. |
| `maxBranchLength` | integer | No | `-max_branch_length` (default 100, >= 0): longest bubble branch in bases that Tour Bus compares, in the pre-cleaning (`correctGraph`) and in `correctGraphLocally`. |
| `maxDivergence` | number | No | `-max_divergence` (default 0.2, 0..1): maximum divergence rate between two merged bubble branches (both Tour Bus passes). |
| `maxGapCount` | integer | No | `-max_gap_count` (default 3, >= 0): maximum number of gaps in the alignment of two merged bubble branches (both Tour Bus passes). |
| `strandSpecific` | boolean | No | `velveth -strand_specific` (F1250; node graph only): no k-mer is canonicalised (`splayTable.c`, `double_strand = false`), the second read of every pair is hashed as its reverse complement under the negated id, the reference k-mer table and velvetg's node k-mer table keep the strand as written. Default false. |
| `samLines` | array | No | `velveth -sam` input (F1251; node graph only, needs `references` and `referenceNames`): the lines of a SAM file read as `readSAMFile` does (names with /1 /2 from the flags, 0x10 records reverse-complemented, pairing by name, CIGAR-walked `M` lines that let a read pick among several reference occurrences of a k-mer). The SAM reads are the first reads and library 1 (its pairs when `samPaired`; `insertLength` / `insertStdDev` apply); `pairs` must then be empty. |
| `bamBase64` | string | No | `velveth -bam` input (F1251): the BAM file as base64, read as `readBAMFile` does; see `samLines` (not both). |
| `referenceNames` | array | No | FASTA header lines of the `-reference` file (with or without the leading '>'): the names (or `name:start-finish`, start > finish = reverse strand) the SAM / BAM reference names are matched against, in the order of `references`; also the coordinate table of `contig-alignments.psa`. |
| `samPaired` | boolean | No | The SAM / BAM file is declared `-shortPaired` (default false = `-short`): consecutive records with /1 /2 flags and one name form a pair; a member whose neighbour has another name is demoted to a single read. |
| `emulatePackagedMappingOverlap` | boolean | No | Reproduce the packaged velveth 1.2.10 (F1251): its `addMapping` writes `snprintf(buffer, ..., "%sM...", buffer, ...)` onto its own source and glibc keeps only the LAST `M` line of a read; default false = the published text, which accumulates the `M` lines of all CIGAR operations / merged records. |
| `exportFiles` | boolean | No | velvetg output files (F1252; node graph only, needs `runReport`; `Graph2` needs `cleanGraph`): the report also carries the texts of `stats.txt`, `LastGraph`, `Graph2`, `velvet_asm.afg` (`-amos_file yes`) and, with `references` and `referenceNames`, `contig-alignments.psa` (`-alignments yes`), byte for byte as velvetg writes them. Default false. |
| `readFiles` | array<object> | No | velveth read files (F1483, F1651; node graph; replaces pairs / extraReads / SAM / BAM): the command-line files in order, each `{contentBase64, format (fasta, fastq, raw, raw.gz, auto = -fmtAuto: plain, gzip or bzip2 FastA / FastQ; gzip content of fasta / fastq is detected), category (0 = -short, 1 = -shortPaired, 2 = -short2, 3 = -shortPaired2, 4 = -long, 5 = -longPaired, 6 = -reference), mateBase64 (the right file of -separate; omitted = -interleaved)}`; read as readFastXFile / readFastXPair / readRawFile / readRawGZFile do. With categories 0 and 1 only the reads become the first reads and category 1 forms library 1; with any other category the files are the whole read set in command-line order (F1652; pairs, extraReads, longReads, longPairs, references, pairs2 must be empty): short reads (1 = library 1, 3 = library 2), long reads (5 = the -longPaired library: longInsertLength / longInsertStdDev), leading -reference files as references; a -reference file behind another read stops velveth (it hashes only the sequences before it, exit 0): the sequences from there on are not hashed but velvetg still threads them through the graph, as the real programs do (F1990; 110 + 110 real rows equal). A -short2 read or the lone last read of an odd -shortPaired2 run belongs to library 2 without a mate (F1993). |
| `emulatePackagedFixedBuffers` | boolean | No | Reproduce the fixed buffers of the packaged velveth 1.2.10 (F1482; SAM / BAM input): a SAM record line of 4999 or more characters makes it die with SIGSEGV (`fgets(line, 5000)`), a BAM read or CIGAR text of 5000 or more makes it abort (`previous_seq[5000]`, `cigar[5000]`); true throws `InvalidOperationException`; default false = no limit. |
| `emulatePackagedBzip2ForkFlush` | boolean | No | Reproduce the bzip2 fork flush of the packaged velveth 1.2.10 (F1650; readFiles with a bzip2 format auto file): velveth opens the bzip2 file through a forked child that flushes its copy of the stdio buffer of the Sequences file once more, so the last (written bytes mod 4096) bytes appear twice; velvetg then reads the longer / duplicated reads, or stops with "Irregular sequence file" (InvalidOperationException) when the copy starts inside a header line. Default false = every read once. |
| `createBinary` | boolean | No | velveth -create_binary (needs readFiles): the result also carries the binary CnyUnifiedSeq file (base64, time stamp 0) and its .names text that velveth writes instead of Sequences (N is stored as A). Default false. |
| `velvetCleanup` | string | No | velvetg -clean / -very_clean (needs exportFiles): "none" (default), "clean" (LastGraph is not returned, as velvetg removes Roadmaps and LastGraph) or "veryClean" (also no Graph2; Sequences, Graph2 and Graph are removed). Contigs and stats.txt do not change. |

## Output Schema

`contigs` (strand-canonical, longest first), `contigCount`, `longestContig`, `totalLength`. With `kMax` (multi-k driver) `hashLengths`: one `{k, contigs, contigCount, longestContig, totalLength}` per hash length in velveth's order (the other members describe the last one). With `runReport`: `report` = `{readCount, usedReadCount, unusedReadIds, lowCoverageContigs, highCoverageContigs}`.
| `binarySequences` | object | With createBinary: `{cnyUnifiedSeqBase64, names}` as `velveth -create_binary` writes them. |


## Errors

| Code | Message |
|------|---------|
| - | ArgumentException: pairs is null |
| - | ArgumentException: `kStep` without `kMax` |
| - | ArgumentException: `runReport` with `kMax` |
| - | ArgumentException: `samLines` / `bamBase64` with a non-empty `pairs`; both of them; `exportFiles` without `runReport` |
| - | ArgumentOutOfRangeException: `kMax` not above the first hash length (velveth: hashLengthMin < hashLengthMax is required) |
| - | ArgumentOutOfRangeException: an even k with `velvethHashLength = false`; `longPairs` without long reads is allowed (they are the long reads) |
| - | ArgumentOutOfRangeException: k < 2, a given expectedCoverage <= 0, a negative insertLength / insertStdDev / insertLength2 / insertStdDev2, negative minPairCount / pairedExpFraction / minContigLength / coverageCutoff / maxCoverage / maxBranchLength / maxGapCount, maxDivergence outside [0, 1], a given longInsertLength / longInsertStdDev <= 0 |

## Examples

A genome `A-R-B-spacer-C-R-D` with a 40 bp repeat R, 30 bp FR pairs from 200 +- 15 bp fragments, k = 15: the unitigs (A, B+spacer+C, D, R) become one contig through the repeat plus the repeat (test `Binding_DelegatesToCore_AndJoinsThroughRepeat`; oracles `tools/review/oracles/B10/pebble_oracle.py` and `pebble_ext_oracle.py`). A coverage hole bridged only by pairs gives `left + N...N + right` with `max(gap, 10)` N (test `Binding_SecondLibraryAndOptions_DelegateToCore_AndJumpMakesAGap`).
