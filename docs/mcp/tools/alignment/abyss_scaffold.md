# abyss_scaffold

ABySS 2.3.7 abyss-scaffold on branching distance-estimate graphs (--complex, --SS, -n A-B:S, -s A-B, --grid / --line); paths, standard error and `-g` graph equal the real binary on 700 generated graphs and 80 abyss-pe libraries.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_scaffold` |
| **Method ID** | `SequenceAssembler.AbyssScaffold` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of `abyss-scaffold` (`Scaffold/scaffold.cc`, `Graph/ContigGraphAlgorithms.h`, `Graph/PopBubbles.h`, `Graph/GraphAlgorithms.h`, `Graph/AdjIO.h`, `Graph/DotIO.h`, `Common/Estimate.h`, ABySS 2.3.7). `inputs` are the graph files in command-line order: the first defines the contigs (`.fai`, ADJ, dot, GFA, ASQG, FASTA or a SAM header), the others add edges (`DistanceEst` `.dist` files or dot files with `d= e= n=` edge properties; parallel edges keep the better estimate). Missing complementary edges are added; edges whose overlap exceeds either contig are removed with a warning. For one `(n, s)`: `filterGraph` (contigs shorter than `s` cleared, edges with fewer than `n` pairs removed), `removeCycles` (two-cycles), `resolveForks` (edges of the original graph between two successors of a fork), `pruneTips`, `removeRepeats` (vertices spanning a transitive edge whose neighbours are unrelated), transitive edges (`--complex`: every edge with an alternative path, by `constrainedSearch`), `pruneTips`, `popBubbles` (a bubble becomes an edge of its longest-branch length), `removeWeakEdges` (fewer pairs than both neighbouring edges), `--max-gap`, then `assembleDFS` (`--SS`: forward vertices only); the paths are sorted and written with a gap node `max(d, minGap) + k - 1` N between contigs whose estimate has a standard deviation (none for an exact overlap). `-n A-B:S` / `-s A-B` evaluate the grid (`s` on a cube-root-of-10 ladder rounded to one figure) or the line search and keep the parameters with the largest scaffold N50; the table of rows, `Best scaffold N50 is ...` and the final statistics are in `stderr`. The `-g` graph is the dot graph of the final graph.

Verified against apt abyss 2.3.7 on 700 generated branching graphs (forks, repeats, bubbles, tips, transitive edges, two-cycles, invalid edges, missing complements; 245 `--complex`, 104 `--SS`, 223 `-n` ranges, 142 `-s` ranges, 220 `--line`, 133 dot inputs, 77 with two distance files, 93 with warnings): paths, standard error and graph byte for byte; and on the `abyss-scaffold` step (`-s100-5000 -n15-20`) of 80 `abyss-pe` libraries (R23a, F2145). FASTA, GFA1 / GFA2, ASQG, SAM-header and dot graph inputs that declare the contigs are read too (R25a: 136 runs equal, 24 runs the binary aborts on fail); an overlap edge of GFA / ASQG carries its distance as standard deviation, as `read_gfa` builds it. Not ported: `--db`, verbose output.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssScaffold.cs#L46](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssScaffold.cs#L46)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.15)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `inputs` | array<string> | Yes | Graph files in command-line order: the contigs (.fai or ADJ), then distance-estimate files (.dist or dot). |
| `k` | integer | Yes | -k k-mer size. |
| `minPairs` | integer | No | -n minimum number of pairs (or the start of -n A-B:S; default 0). (default: 0) |
| `minPairsEnd` | integer | No | -n A-B:S: the end B (default: no range). |
| `minPairsStep` | integer | No | -n A-B:S: the step S (default 1). |
| `seedLength` | integer | No | -s minimum contig length (or the start of -s A-B; default 1000). (default: 1000) |
| `seedLengthEnd` | integer | No | -s A-B: the end B (default: no range). |
| `lineSearch` | boolean | No | --line: line search instead of the default grid search. (default: false) |
| `genomeSize` | integer | No | -G expected genome size for NG50 / LG50 (default 0). |
| `minGap` | integer | No | --min-gap minimum scaffold gap length to output (default 50). |
| `maxGap` | integer | No | --max-gap maximum scaffold gap length (default -1: none). |
| `complex` | boolean | No | --complex: remove complex transitive edges. (default: false) |
| `strandSpecific` | boolean | No | --SS: expect contigs to be oriented correctly. (default: false) |
| `writeGraph` | boolean | No | -g: also return the final graph in dot format. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `paths` | array<object> | Scaffold paths `{id, path}`. |
| `stderr` | string | Warning, contiguity table, search summary. |
| `minPairs` | integer | The `n` used. |
| `seedLength` | integer | The `s` used. |
| `graph` | string | The `-g` dot graph (empty unless requested). |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException / InvalidOperationException: null input, invalid option, unknown contig name or an input the real binary aborts on |

## Change History

- **R23a (F2145)**: new tool.
