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

Nodes are the unitigs of the double-stranded k-mer graph of all reads; unique nodes follow `isUniqueSolexa` (length > 50 k-mers, coverage against `expectedCoverage` = Velvet `-exp_cov`). Both mates of every pair are placed on the nodes; read-pair connections (distance and variance from the insert size) are kept when they have at least `minPairCount` pairs (`-min_pair_count`) and at least `pairedExpFraction` (`-paired_exp_fraction`) of the expected count. From every unique node (and its twin) the nodes within insert distance are explored, the unique consistent path through repeat nodes is absorbed and the next unique node is merged, joining unique nodes through the repeat; repeated to convergence. Pairs are FR (read 1 forward, read 2 on the opposite strand); `insertLength` is the fragment length (`-ins_length`). Single-read connections (`projectFromSingleRead`, `singleReadConnections`, always on in Velvet), `-scaffolding` gap jumps (`scaffolding`: a node without a clear path is joined to its opposite node of smaller |id| through `max(estimated gap, 10)` N), a second library (`pairs2`, `insertLength2`, `insertStdDev2`; Velvet categories, 1 + number of libraries Pebble rounds), mate-pair (shadow) libraries (`matePair[2]` = `-shortMatePaired[2]`) and circularised same-strand libraries (`sameStrand[2]`: the first read of each pair is reverse-complemented, Velvet manual 4.1.2) are modelled; `cleanGraph` / `coverageCutoff` run Velvet's pre-resolution cleaning (the DBG unit's tip clipping, Tour Bus, `clipTipsHard`, `-cov_cutoff`). Not modelled: `correctGraphLocally` (needs the explicit node/arc graph, R4-WP8b), dubious reads (reads on removed nodes simply no longer map), the incremental local-scaffold recentering, long reads (see `resolve_repeats_with_long_reads`); Velvet 1.2.10 has no `max_gap` parameter.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Pebble.cs#L101](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Pebble.cs#L101)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md) (section 5.3.2; R4-WP13: read-start annotation, `-ins_length` estimation, `-exp_cov auto`, `correctGraphLocally`)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `pairs` | array<object> | Yes | Read pairs {read1, read2} as sequenced (FR). |
| `k` | integer | Yes | k-mer size (>= 2, odd recommended). |
| `insertLength` | number | No | Fragment (insert) length > 0 (Velvet -ins_length); omitted = estimated by Velvet's estimateLibraryInsertLength from the pairs whose reads lie on one node (re-estimated at every Pebble round). |
| `insertStdDev` | number | No | Insert length standard deviation > 0 (Velvet -ins_length_sd); omitted = insert/10 for a given insert length, the estimated deviation for an estimated one. |
| `expectedCoverage` | number | No | Expected k-mer coverage of unique regions > 0 (Velvet -exp_cov); omitted = Velvet '-exp_cov auto' (length-weighted median node coverage, estimated_cov). |
| `minPairCount` | integer | No | Velvet -min_pair_count (default 5). |
| `pairedExpFraction` | number | No | Velvet -paired_exp_fraction (default 0.1). |
| `minContigLength` | integer | No | Contigs shorter than this are dropped (default 0). |
| `extraReads` | array<string> | No | Optional additional unpaired reads that contribute to the graph. |
| `singleReadConnections` | boolean | No | Single-read (direct) connections, Velvet projectFromSingleRead (default true = Velvet). |
| `scaffolding` | boolean | No | Velvet -scaffolding (default true): gap jumps with N. |
| `matePair` | boolean | No | Library 1 is a mate-pair (shadow) library, Velvet -shortMatePaired yes (default false). |
| `sameStrand` | boolean | No | Library 1 reads are same-strand (circularisation): the first read of each pair is reverse-complemented (Velvet manual 4.1.2; default false = FR). (default: false) |
| `pairs2` | array<object> | No | Optional second library (Velvet -shortPaired2): read pairs {read1, read2}. |
| `insertLength2` | number | No | Second library fragment length > 0 (Velvet -ins_length2); omitted = estimated. |
| `insertStdDev2` | number | No | Second library fragment length standard deviation > 0 (Velvet -ins_length2_sd); omitted = insert/10 or the estimated deviation. |
| `matePair2` | boolean | No | Second library is a mate-pair (shadow) library, Velvet -shortMatePaired2 yes (default false). |
| `sameStrand2` | boolean | No | Second library reads are same-strand (circularisation), see sameStrand (default false). |
| `cleanGraph` | boolean | No | Run Velvet's graph cleaning first (tip clipping, correctGraph = Tour Bus, clipTipsHard; default false = raw unitig graph). (default: false) |
| `coverageCutoff` | number | No | Velvet -cov_cutoff (0 = off): nodes with total k-mer coverage / length below it are removed before Pebble. (default: 0) |
| `localCorrection` | boolean | No | Velvet runs correctGraphLocally (local tip clipping and Tour Bus that handicap nodes of the marked area) before every Pebble step (default true = Velvet; false = the earlier behaviour). |
| `velvetNodeGraph` | boolean | No | Run Pebble on Velvet's node graph (R9-WP1): the read-order graph with per-node read starts, the connection list built once per round and kept up to date while nodes are absorbed (recenterNode, absorbExtensionInScaffold), gap markers, renumbered nodes, dubious reads; true or omitted = the node graph (the only model since R21a); false throws: the earlier unitig-string model was retired. |
| `autoCoverageCutoff` | boolean | No | Velvet '-cov_cutoff auto' (cut-off = estimated coverage / 2) when coverageCutoff is 0 (default false). |
| `coverageMask` | integer | No | Velvet -coverage_mask (graphStats.c exportLongNodeSequence): on the node graph, regions of a contig covered by fewer than this many read positions (short-read markers of the node and its twin, long-read markers) are returned in lower case. Velvet's own default is 1; here 0 = off (default), contigs stay upper case. |
| `velvethHashLength` | boolean | No | Use the hash length velveth really uses (run.c): k above 31 is reduced to 31 and an even k is decremented, so the node graph exists for every k. Default true since R21a (velveth always does this); false = k as given (an even k is then an error). (default: true) |
| `longReads` | array<string> | No | Reads declared velveth -long (Velvet node graph only, odd k): unpaired long reads tracked as passage markers (no coverage, no read starts); readCoherentGraph (Rock Band) bridges unique nodes with them and Pebble projects their single-read connections. Numbered after the pair reads and extraReads. |
| `longMultCutoff` | integer | No | Velvet -long_mult_cutoff (default 2): number of long reads that must connect two unique nodes. |
| `longCoverageCutoff` | number | No | Velvet -long_cov_cutoff (negative = off, default): nodes with long-read coverage per k-mer (integer quotient) below it are removed. (default: -1) |
| `references` | array<string> | No | Reference sequences (velveth -reference; Velvet node graph only, odd k): the reads that map onto a reference once are annotated against it (splayTable.c), the reference stretches up to the last read-annotated position stay in the graph with passage markers whatever their read coverage, the cut-offs spare nodes that carry a reference marker, Tour Bus does not merge two parallel reference paths, removeLowArcs / removeLowCoverageReferenceNodes (run2.c) act when the cut-off is given. Non-ACGT characters are N runs that hide the k-mers around them from the reads. |
| `longPairs` | array<object> | No | Paired long reads {read1, read2} (velveth -longPaired; node graph only), numbered after longReads: Pebble projects the mates of their markers (projectFromLongRead) with the insert length longInsertLength; the library adds one Pebble round. |
| `longInsertLength` | number | No | Velvet -ins_length_long (> 0); omitted = estimated from the long pairs that lie on one node. |
| `longInsertStdDev` | number | No | Velvet -ins_length_long_sd (> 0); omitted = insert/10 or the estimated deviation. |
| `maxCoverage` | number | No | Velvet -max_coverage (>= 0; omitted = off): nodes whose coverage per k-mer (integer quotient) is above it are removed after the low-coverage removals (removeHighCoverageNodes). |
| `conserveLong` | boolean | No | Velvet -conserveLong yes (default false): the pre-graph tips are not clipped and clipTipsHard keeps every node that carries a passage marker (long read or reference). |
| `kMax` | integer | No | Multi-k driver `velveth DIR m,M,s` (run.c): with kMax set, k is the first hash length m and every k = m, m + step, ... below kMax (exclusive, at most 32) is assembled on its own as velvetg does on DIR_k; an even m is decremented, m above 31 is reduced to 31; node graph only. Contigs / counts of the result are those of the last hash length, the HashLengths list holds every one. Omitted = the single k (default). |
| `kStep` | integer | No | Step s of the multi-k driver (needs kMax): default 2, a non-positive step is replaced by 2 and an odd one incremented (run.c). |
| `runReport` | boolean | No | velvetg -exportFiltered yes and -unused_reads yes (F1192; node graph only, not with kMax): the result carries a report with the sequences of the nodes the low- / high-coverage cut-offs removed (lowCoverageContigs.fa, highCoverageContigs.fa; nodes longer than the minimum contig k-mer length, gaps as N, node orientation) and the read usage (usedReadCount of the 'using u/n reads' line, the 1-based ids of UnusedReads.fa). Default false. (default: false) |
| `emulatePackagedVelvetgUnguardedRead` | boolean | No | Reproduce the packaged velvetg 1.2.10 binary (F1190): its cleanUpRedundancy indexes slowToFastMapping[finish - 1] without the `finish != 0` guard of the published sources and reads the malloc header at index -1 for a slow node that is empty at the front (reads starting with an A^k stretch). Default false = the published guarded text. Node graph only. (default: false) |
| `strandSpecific` | boolean | No | velveth -strand_specific (F1250; node graph only): no k-mer is canonicalised, the second read of every pair is hashed as its reverse complement (splayTable.c double_strand = false), the reference k-mer table and velvetg's node k-mer table keep the strand as written. Default false. (default: false) |
| `samLines` | array<string> | No | velveth -sam input (F1251; node graph only, needs references and referenceNames): the lines of a SAM file, read as readSAMFile does (names with /1 /2 from the flags, reverse-complemented 0x10 records, pairing by name, CIGAR-walked M lines). The SAM reads become the first reads and library 1 (its pairs when samPaired; insertLength / insertStdDev apply); pairs must then be empty. |
| `bamBase64` | string | No | velveth -bam input (F1251): the BAM file as base64, read as readBAMFile does; see samLines (not both). |
| `referenceNames` | array<string> | No | FASTA header lines of the -reference file (with or without the leading '>'): the names (or name:start-finish) the SAM / BAM reference names are matched against; the M lines carry the 1-based position of the header (same order as references). |
| `samPaired` | boolean | No | The SAM / BAM file is declared -shortPaired (default false = -short): consecutive records with /1 /2 flags and one name form a pair. |
| `exportFiles` | boolean | No | velvetg output files (F1252; node graph only, cleaned graph for Graph2; needs runReport): the report also carries the texts of stats.txt, LastGraph, Graph2, velvet_asm.afg (-amos_file yes) and, with references and referenceNames, contig-alignments.psa (-alignments yes), byte for byte as velvetg writes them. Default false. (default: false) |
| `emulatePackagedMappingOverlap` | boolean | No | Reproduce the packaged velveth 1.2.10 (F1251): its addMapping writes snprintf(buffer, ..., "%sM...", buffer, ...) onto its own source and glibc keeps only the LAST M line of a read; default false = the published text, which accumulates the M lines of all CIGAR operations / merged records. (default: false) |
| `readFiles` | array<object> | No | velveth read files (F1483; node graph only; replaces pairs / extraReads / SAM / BAM): the files of the command line in order, each {contentBase64, format (fasta \| fastq \| raw \| raw.gz \| auto = -fmtAuto: plain, gzip or bzip2 FastA / FastQ; fasta / fastq cover .gz as well, gzip content is detected), category (0 = -short, 1 = -shortPaired, 2 = -short2, 3 = -shortPaired2, 4 = -long, 5 = -longPaired, 6 = -reference; F1651), mateBase64 (the right file of -separate; omitted = -interleaved)}. Read as readFastXFile / readFastXPair / readRawFile / readRawGZFile do (kseq parser, velvetifySequence: upper case, N for anything but ACGT). With categories 0 and 1 only, the reads become the first reads and category 1 forms library 1 (insertLength / insertStdDev apply). With any other category the files are the whole read set in command-line order (F1652; pairs, extraReads, longReads, longPairs, references, pairs2 must be empty): short reads (category 1 = library 1, 3 = library 2), long reads (5 = the -longPaired library, longInsertLength / longInsertStdDev), leading -reference files as references; a -reference file behind another read stops velveth (it hashes only the sequences before it, exit 0): the sequences from there on are not hashed but velvetg still threads them through the graph, as the real programs do (F1990; 110 + 110 real rows equal). A -short2 read or the lone last read of an odd -shortPaired2 run belongs to library 2 without a mate (F1993). |
| `emulatePackagedFixedBuffers` | boolean | No | Reproduce the fixed buffers of the packaged velveth 1.2.10 (F1482; SAM / BAM input): readSAMFile's fgets(line, 5000) splits a record line of 4999 or more characters and the real velveth dies with SIGSEGV; readBAMFile's previous_seq[5000] / cigar[5000] make it abort for a read or CIGAR text of 5000 or more. true throws InvalidOperationException there; default false = no limit. (default: false) |
| `emulatePackagedBzip2ForkFlush` | boolean | No | Reproduce the bzip2 fork flush of the packaged velveth 1.2.10 (F1650; readFiles with a bzip2 format auto file): velveth opens the bzip2 file through a forked child that flushes its copy of the stdio buffer of the Sequences file once more, so the last (written bytes mod 4096) bytes appear twice; velvetg then reads the longer / duplicated reads, or stops with "Irregular sequence file" (InvalidOperationException) when the copy starts inside a header line. Default false = every read once. (default: false) |

## Output Schema

`contigs` (strand-canonical, longest first), `contigCount`, `longestContig`, `totalLength`.

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException: pairs is null |
| - | ArgumentOutOfRangeException: k < 2, a given insertLength / insertStdDev / expectedCoverage <= 0, a given insertLength2 / insertStdDev2 <= 0, negative minPairCount / pairedExpFraction / minContigLength / coverageCutoff |

## Examples

A genome `A-R-B-spacer-C-R-D` with a 40 bp repeat R, 30 bp FR pairs from 200 +- 15 bp fragments, k = 15: the unitigs (A, B+spacer+C, D, R) become one contig through the repeat plus the repeat (test `Binding_DelegatesToCore_AndJoinsThroughRepeat`; oracles `tools/review/oracles/B10/pebble_oracle.py` and `pebble_ext_oracle.py`). A coverage hole bridged only by pairs gives `left + N...N + right` with `max(gap, 10)` N (test `Binding_SecondLibraryAndOptions_DelegateToCore_AndJumpMakesAGap`).
