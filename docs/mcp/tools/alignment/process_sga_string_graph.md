# process_sga_string_graph

By default the whole of sga assemble 0.10.15 on an SGA string graph given as records (exact-mode containment removal, simplify, 10 trim rounds below 300 bp, 3 smoothing rounds, contig-N ids; fullAssemble=false, exactMode=false, simplify=false, smoothingRounds=0 keeps only the containment primitives). Loads the graph from ASQG records (vertices with sequences, overlaps with match intervals) as SGUtil::loadASQG does (twin edge pairs, containment edges, super repeats above maxEdges, SGDuplicateVisitor) and runs SGA's containment visitors (jts/sga master SGVisitors.cpp, SGAlgorithms.cpp, StringGraph/RemovalAlgorithm.cpp): removeIdentical = SGIdenticalRemoveVisitor (a contained vertex with an identical-sequence containment neighbour is deleted without remodelling); removeContained = while (hasContainment) SGContainRemoveVisitor: for each contained vertex, unless the graph has transitive edges (hasTransitive) or is in exact mode, the edges the neighbours need once the vertex is gone are added first (remodelVertexForExcision: computeRequiredOverlaps = findPotentialOverlaps through the deleted vertex's edges with the error rate checked on the sequences + eliminateReachableEdges with isOverlapTransitive/inferTransitiveOverlap, shortest edge first), then the vertex and its edges are deleted. errorRate is rounded to single precision as SGA stores it. Vertices are visited in the bucket order of SGA's sparse_hash_map (hashOrder = true, default; hashOrder = false: ascending id order, the earlier convention). Returns the remaining vertices with their adjacency lists in SGA order. simplify = true adds sga assemble's Bigraph::simplify step after the small-repeat resolution (every unbranched chain of vertices is merged into one: Bigraph::merge, Vertex::merge appends or prepends the Edge::getLabel of the end vertex and adds its coverage, Edge::join / extend move the end vertex's other edges onto the merged vertex with Match::inverseTranslate, vertices visited in id order); the vertex sequences and coverages (uint16, 1 per read) of the result are then the contigs, and the containment flag must be clear (removeContained = true). smoothingRounds > 0 adds the SGSmoothingVisitor rounds of sga assemble --bubble (after the first simplify, followed by a second simplify; from every vertex with several edges in a direction the breadth-first SGSearch::findVariantWalks looks for 2-10 walks that rejoin at one vertex within 5000 bases and can be removed cleanly, the walk with the highest internal coverage is kept, the others are removed when their gap-aligned interior stays within maxBubbleDivergence / maxBubbleGapDivergence / maxBubbleIndelLength (cumulative gap length); removed bubbles are counted as simple (2 walks) or complex); the default thresholds are the doubles of SGA's float literals 0.05f / 0.01f, so a gap fraction of exactly 0.01 is rejected. The interiors of the walks are aligned with SGA's aln_stdaln (Thirdparty/stdaln.c: banded global alignment, BLAST DNA parameters, band 50) in SGA's string orientation (an antisense walk is spelled right to left). variantsFasta is the text of the -variants.fa file of sga assemble --bubble: per removed bubble (numbered variant-N over all rounds) the kept walk as ">variant-N/0 length" and every removed walk as ">variant-N/i IGD:<gap fraction> ITD:<difference fraction> MID: <gap length> InternalCigar:<stdaln CIGAR> length" with the full walk sequence in 80-column lines (figures printed as C++ ostream doubles, 6 significant digits); empty when smoothingRounds is 0 or no bubble was removed.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `process_sga_string_graph` |
| **Method ID** | `SequenceAssembler.ProcessSgaStringGraph` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

By default the whole of sga assemble 0.10.15 on an SGA string graph given as records (exact-mode containment removal, simplify, 10 trim rounds below 300 bp, 3 smoothing rounds, contig-N ids; fullAssemble=false, exactMode=false, simplify=false, smoothingRounds=0 keeps only the containment primitives). Loads the graph from ASQG records (vertices with sequences, overlaps with match intervals) as SGUtil::loadASQG does (twin edge pairs, containment edges, super repeats above maxEdges, SGDuplicateVisitor) and runs SGA's containment visitors (jts/sga master SGVisitors.cpp, SGAlgorithms.cpp, StringGraph/RemovalAlgorithm.cpp): removeIdentical = SGIdenticalRemoveVisitor (a contained vertex with an identical-sequence containment neighbour is deleted without remodelling); removeContained = while (hasContainment) SGContainRemoveVisitor: for each contained vertex, unless the graph has transitive edges (hasTransitive) or is in exact mode, the edges the neighbours need once the vertex is gone are added first (remodelVertexForExcision: computeRequiredOverlaps = findPotentialOverlaps through the deleted vertex's edges with the error rate checked on the sequences + eliminateReachableEdges with isOverlapTransitive/inferTransitiveOverlap, shortest edge first), then the vertex and its edges are deleted. errorRate is rounded to single precision as SGA stores it. Vertices are visited in the bucket order of SGA's sparse_hash_map (hashOrder = true, default; hashOrder = false: ascending id order, the earlier convention). Returns the remaining vertices with their adjacency lists in SGA order. simplify = true adds sga assemble's Bigraph::simplify step after the small-repeat resolution (every unbranched chain of vertices is merged into one: Bigraph::merge, Vertex::merge appends or prepends the Edge::getLabel of the end vertex and adds its coverage, Edge::join / extend move the end vertex's other edges onto the merged vertex with Match::inverseTranslate, vertices visited in id order); the vertex sequences and coverages (uint16, 1 per read) of the result are then the contigs, and the containment flag must be clear (removeContained = true). smoothingRounds > 0 adds the SGSmoothingVisitor rounds of sga assemble --bubble (after the first simplify, followed by a second simplify; from every vertex with several edges in a direction the breadth-first SGSearch::findVariantWalks looks for 2-10 walks that rejoin at one vertex within 5000 bases and can be removed cleanly, the walk with the highest internal coverage is kept, the others are removed when their gap-aligned interior stays within maxBubbleDivergence / maxBubbleGapDivergence / maxBubbleIndelLength (cumulative gap length); removed bubbles are counted as simple (2 walks) or complex); the default thresholds are the doubles of SGA's float literals 0.05f / 0.01f, so a gap fraction of exactly 0.01 is rejected. The interiors of the walks are aligned with SGA's aln_stdaln (Thirdparty/stdaln.c: banded global alignment, BLAST DNA parameters, band 50) in SGA's string orientation (an antisense walk is spelled right to left). variantsFasta is the text of the -variants.fa file of sga assemble --bubble: per removed bubble (numbered variant-N over all rounds) the kept walk as ">variant-N/0 length" and every removed walk as ">variant-N/i IGD:<gap fraction> ITD:<difference fraction> MID: <gap length> InternalCigar:<stdaln CIGAR> length" with the full walk sequence in 80-column lines (figures printed as C++ ostream doubles, 6 significant digits); empty when smoothingRounds is 0 or no bubble was removed.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.StringGraphRemodel.cs#L117](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.StringGraphRemodel.cs#L117)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `vertices` | array | Yes | Vertices {id, sequence, substringContained} (unique ids). |
| `overlaps` | array | Yes | Overlaps {id1, id2, start1, end1, length1, start2, end2, length2, isReverse, numDiffs} in file order (match intervals inclusive, 0-based). |
| `errorRate` | number | No | ASQG header ER: error rate (single-precision rounded). |
| `minOverlap` | integer | No | ASQG header OL: minimum overlap used when remodelling. |
| `hasTransitive` | boolean | No | ASQG header HT: the overlap set still holds transitive edges (no remodelling). |
| `exactMode` | boolean | No | No remodelling of the neighbours of removed contained reads (default true, sga assemble 0.10.15). (default: true) |
| `loadMinOverlap` | integer | No | loadASQG -m: overlaps with a smaller match are not loaded. |
| `maxEdges` | integer | No | --max-edges (default 128): super-repeat threshold. |
| `removeIdentical` | boolean | No | Run SGIdenticalRemoveVisitor first (default false). |
| `removeContained` | boolean | No | Run the SGContainRemoveVisitor rounds (default true). |
| `simplify` | boolean | No | sga assemble Bigraph::simplify: merge unbranched chains into single vertices (default true; always run with fullAssemble). (default: true) |
| `smoothingRounds` | integer | No | sga assemble --bubble: SGSmoothingVisitor rounds after the first simplify (implies simplify; default 3 as sga assemble, 0 = off). (default: 3) |
| `maxBubbleDivergence` | number | No | -d maximum fraction of differing alignment columns between a removed and the kept walk (default 0.05f). (default: 0.05) |
| `maxBubbleGapDivergence` | number | No | -g maximum fraction of gap columns (default 0.01f). (default: 0.01) |
| `maxBubbleIndelLength` | integer | No | --max-indel maximum cumulative gap length (default 20). (default: 20) |
| `hashOrder` | boolean | No | Keep the vertices in the bucket order of SGA's google::sparse_hash_map (default true, the order of the real program: visitor order, which vertex absorbs which in simplify, result order); false = ascending id order (the earlier convention). (default: true) |
| `fullAssemble` | boolean | No | Run the whole sga assemble step order: containment rounds, simplify, trim rounds, simplify, smoothing, simplify, rename contig-N (default true). false together with exactMode=false, simplify=false, smoothingRounds=0 gives the containment-only graph primitive. (default: true) |
| `trimRounds` | integer | No | -x trim rounds with fullAssemble (default 10). (default: 10) |
| `trimLength` | integer | No | -l: branches and islands shorter than this are trimmed with fullAssemble (default 300, as the real program). (default: 300) |
| `transitiveReduction` | boolean | No | sga assemble --transitive-reduction (default false): Myers' reduction (fuzz 10) after the containment rounds; sorts the adjacency lists by edge length and clears the TE flag. Needs a graph without containments (keep removeContained). (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `vertices` | array | Remaining vertices {id, contained, edges[{to, antisense, reverseComplement, matchStart, matchEnd, seqLength}]} in SGA hash-table order (`hashOrder = false`: ascending id order), edges in SGA adjacency order. |
| `hasContainment` | boolean | The graph's containment flag at the end. |
| `containRounds` | integer | Rounds of SGContainRemoveVisitor. |
| `identicalRemoved` | integer | Vertices removed by SGIdenticalRemoveVisitor. |
| `containedRemoved` | integer | Vertices removed by SGContainRemoveVisitor. |
| `duplicateEdgesRemoved` | integer | Edges removed by SGDuplicateVisitor at load. |
| `simpleBubblesRemoved` | integer | SGSmoothingVisitor: bubbles of two walks removed over all rounds. |
| `complexBubblesRemoved` | integer | SGSmoothingVisitor: bubbles of 3-10 walks removed. |
| `variantsFasta` | string | Text of the `-variants.fa` file of `sga assemble --bubble` (`variant-N/0` kept walk, `variant-N/i IGD:.. ITD:.. MID: .. InternalCigar:..` removed walks); empty when nothing was removed. |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null vertices or overlaps, duplicate vertex ids, an invalid match coordinate); the message names the parameter |

## References

- SGA `SGVisitors.cpp` (`SGContainRemoveVisitor`, `SGIdenticalRemoveVisitor`, `SGDuplicateVisitor`), `SGAlgorithms.cpp` (`remodelVertexForExcision`, `inferTransitiveOverlap`, `isOverlapTransitive`), `StringGraph/RemovalAlgorithm.cpp`; oracle `tools/review/oracles/B10/sga_remodel_oracle.py` (150 graphs).
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
