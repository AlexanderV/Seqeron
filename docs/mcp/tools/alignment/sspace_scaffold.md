# sspace_scaffold

SSPACE-Basic 2.1.1 as a whole (SSPACE_Basic_v2.0.pl, bin/ExtendOrFormatContigs.pl, readLibFiles.pl, PairingAndScaffolding.pl; verified against the real sspace + bowtie 1.3.1 on >= 80 runs per feature; TAB libraries, evidence and dot graph on 150 runs). A library may be a TAB library (tabFile = lines 'contig1 start1 end1 contig2 start2 end2', tab separated; start > end = reverse strand): no mapping and no duplicate filter, only reads within insert*(1+error)+200 of a contig end pair, positions are carried onto the scaffolds of the earlier libraries; not combinable with minContigLength. -T (threads) changes no result and has no parameter. Contigs are upper-cased; with extend (-x 1) the reads that bowtie -v maxMismatches (-g) does not align to the contigs (pairs with an N dropped, both strands stored) extend every contig of >= 16 bases and >= extensionMinOverlap (-m) to the right and, on the reverse complement, to the left: for each overlap length from the longest read - 1 down to -m the reads starting with the contig end vote for their overhang bases; the consensus runs while a position has >= extensionMinReads (-o) votes and its best base beats the second and holds >= extensionMinBaseRatio (-r) of the votes; the extension is kept when a read carrying it lies on the new end; when stuck the contig is trimmed one base up to maxTrim (-t) times (the trimmed bases stay trimmed). With minContigLength (-z) > 0 SSPACE scaffolds the filtered ORIGINAL contigs, not the extended ones. Then every library in turn: both mates are mapped with bowtie -v maxMismatches -m 1 onto the first and last insert*(1+error)+200 bases of the contigs (contigs longer than twice that + 100 are cut to those edges), a pair counts when both mates are unique (duplicate pairs once), links / repeat decisions (-k, -a) / layout are build_scaffold_links, the contigs of a link chain are merged as scaffold_contigs sspaceMinOverlap (-n) does, and the scaffolds (seed contig = longest first) are the contigs of the next library. Returns the final scaffolds, the extended-contig records and counters, and per library the mapping counters, the read-pair statistics of the SSPACE summary file (satisfied / unsatisfied pairs, mean and median insert size from the pairs inside one contig) and the links.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `sspace_scaffold` |
| **Method ID** | `SequenceAssembler.RunSspace` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Contigs are upper-cased. With `extend` (`-x 1`) the reads that `bowtie -v maxMismatches` does not align to the contigs (a pair with an `N` in either mate is dropped; both strands are stored) extend every contig of at least 16 bases and `extensionMinOverlap` to the right and, on the reverse complement, to the left: for each overlap length from the longest read minus one down to `-m` the reads that start with the contig end vote for the bases of their overhang; the consensus runs while a position has at least `extensionMinReads` votes and its best base beats the second one and holds at least `extensionMinBaseRatio` of the votes; the new bases are kept when a read that carries them lies on the new end (those reads are then removed); when nothing more is found the contig is trimmed by one base, up to `extensionMaxTrim` times, and the trimmed bases stay trimmed (also on contigs that did not grow). With `minContigLength` > 0 SSPACE filters the original contigs and scaffolds those, not the extended ones (reproduced).

Then each library: both mates are mapped with `bowtie -v maxMismatches -m 1` onto the first and last `insert*(1+error)+200` bases of the contigs (a contig longer than twice that + 100 is cut to those edges joined by `NNN`; reads from its middle never map and uniqueness is judged on the edges), a pair counts when both mates are unique, duplicate pairs (same `seq1:seq2` or its reverse complement) once; the links, `-k` / `-a` repeat decisions and chain layout are those of [build_scaffold_links](build_scaffold_links.md); the chains are merged as [scaffold_contigs](scaffold_contigs.md) `sspaceMinOverlap` does. Where the Perl script depends on hash order (equal link counts or gaps) the lower contig index is taken.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SspacePipeline.cs#L77](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SspacePipeline.cs#L77), [SequenceAssembler.SspaceExtend.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SspaceExtend.cs), [SequenceAssembler.SspaceMapping.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SspaceMapping.cs)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.12)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigs` | array<string> | Yes | Contig sequences (non-empty). |
| `libraries` | array<object> | Yes | Libraries in library-file order: {name, pairs[{read1, read2}], insertSize, insertSizeError (0-1), orientation FR\|RF\|FF\|RR}. |
| `extend` | boolean | No | SSPACE -x 1: extend the contigs with the unmapped reads first (default false). |
| `extensionMinOverlap` | integer | No | SSPACE -m: minimum overlap with the contig end during the consensus (10-50, default 32). (default: 32) |
| `extensionMinReads` | integer | No | SSPACE -o: minimum number of reads to call a base (>= 1, default 20). (default: 20) |
| `extensionMinBaseRatio` | number | No | SSPACE -r: minimum base ratio (0-1, default 0.9). (default: 0.9) |
| `extensionMaxTrim` | integer | No | SSPACE -t: bases trimmed from a contig end when it cannot be extended (default 0). |
| `maxMismatches` | integer | No | SSPACE -g: mismatches allowed in the Bowtie mapping, extension and pairing (0-3, default 0). (default: 0) |
| `minContigLength` | integer | No | SSPACE -z: minimum contig length used for scaffolding (default 0). |
| `minLinks` | integer | No | SSPACE -k: minimum number of links (>= 1, default 5). (default: 5) |
| `maxLinkRatio` | number | No | SSPACE -a: maximum link ratio in [0, 1] (default 0.7). |
| `minContigOverlap` | integer | No | SSPACE -n: minimum overlap to merge two joined contigs (default 15). |
| `unpairedReads` | array<string> | No | SSPACE -u: unpaired reads for the extension (optional). |
| `contigNames` | array | No | Names of the contigs (first word of their FASTA headers) used in TAB files; default contig0, contig1, ... |
| `dotGraph` | boolean | No | SSPACE -p 1: also return the .dot graph of the final scaffolds (changes no result). (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scaffolds` | array<string> | Final scaffolds (`.final.scaffolds.fasta`), seed contig (longest) first; overlaps lower case, unknown gaps `n`, estimated gaps `N`. |
| `extendedContigs` | array<object> | `.extendedcontigs.fasta` records `{header, sequence, reads, coverage, extended}` (null without `extend`). |
| `unmappedReads` | integer | Reads used for the extension (null without `extend`). |
| `contigsWithN` | integer | Contigs containing N/X. |
| `contigsExtended` | integer | Contigs that grew. |
| `libraries` | array<object> | Per library: `library`, `readsAligned`, `pairsFound`, `pairsUsed`, the satisfied / unsatisfied pair counters of the SSPACE summary file, `insertSizePairs`, `meanInsertSize`, `medianInsertSize` and the `links`. |
| `evidence` | string | The text of `.final.evidence`. |
| `dotGraph` | string | With dotGraph: the `-p 1` .dot graph. |


## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: contigs or libraries null, a library without name or pairs, orientation not FR/RF/FF/RR |
| — | ArgumentOutOfRangeException: extensionMinOverlap outside 10-50, extensionMinReads < 1, extensionMinBaseRatio outside [0, 1], maxMismatches outside 0-3, insertSize <= 0, insertSizeError outside [0, 1] |

## Examples

Case 0 of the extension corpus (5 contigs of a 6.1-kb genome, 760 pairs, FR, insert 500): `extend = true`, `extensionMinOverlap = 20`, `extensionMinReads = 10`, `extensionMinBaseRatio = 1.0`, `extensionMaxTrim = 5`, `minLinks = 2`, `minContigLength = 200` returns the extended contigs `extcontig1|size1397|read256|cov18.57|seed:contig0`, `contig2|size70|read0|cov0.00|seed:contig1` (an unextended contig is still trimmed by `-t` on both ends), `extcontig3|size1629|...`, `extcontig4|size1513|...`, `contig5|size1702|...`, and, because `-z` > 0 makes SSPACE scaffold the filtered original contigs, scaffolds of 1712, 732, 511 and 442 bases; the real `sspace -x 1 -m 20 -o 10 -r 1.0 -t 5 -k 2 -z 200` gives the same (tests `ExtendContigsSspace_MatchesRealExtendedContigs`, `RunSspace_Extension_MatchesRealFinalScaffolds_AndStatistics`).
