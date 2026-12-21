# process_sga_asqg

Reads ASQG text as SGUtil::loadASQG does (jts/sga master SGUtil.cpp, SQG/ASQG.cpp, SQG.h): lines HT (header tags OL minimum overlap, ER error rate, CN containment, TE transitive; no TE tag = transitive edges assumed, with SGA's warning), VT id sequence [SS:i:1] and ED followed by the overlap 'id1 id2 start1 end1 length1 start2 end2 length2 isReverse numDiffs' as one tab field; an unknown or too short record, a header after a vertex, a vertex after an edge, an edge before any vertex, an incomplete record or a malformed tag aborts SGA and is an error here. The graph is then processed as process_sga_string_graph does (twin edges, super repeats above maxEdges, SGDuplicateVisitor, optional SGIdenticalRemoveVisitor, SGContainRemoveVisitor rounds with remodelling) and written as Bigraph::writeASQG does: header 'HT VN:i:1 ER:f: OL:i: CN:i: TE:i:' (C++ float output, 6 significant digits), VT records in id order, ED records per vertex in adjacency order, canonical direction only (id1 <= id2), a containment once, numDiffs -1. resolveSmallRepeatLength > 0 adds sga assemble's --resolve-small step (SGSmallRepeatResolveVisitor: the shortest edge X->Y of a vertex with 2-10 edges in a direction is deleted with its twin when Y has a longer edge in the twin's direction and both length gaps exceed the value; repeated until nothing changes). simplify = true adds sga assemble's Bigraph::simplify step after the small-repeat resolution (every unbranched chain of vertices is merged into one: Bigraph::merge, Vertex::merge appends or prepends the Edge::getLabel of the end vertex and adds its coverage, Edge::join / extend move the end vertex's other edges onto the merged vertex with Match::inverseTranslate, vertices visited in id order); the vertex sequences and coverages (uint16, 1 per read) of the result are then the contigs, and the containment flag must be clear (removeContained = true). smoothingRounds > 0 adds the SGSmoothingVisitor rounds of sga assemble --bubble (after the first simplify, followed by a second simplify; from every vertex with several edges in a direction the breadth-first SGSearch::findVariantWalks looks for 2-10 walks that rejoin at one vertex within 5000 bases and can be removed cleanly, the walk with the highest internal coverage is kept, the others are removed when their gap-aligned interior stays within maxBubbleDivergence / maxBubbleGapDivergence / maxBubbleIndelLength (cumulative gap length); removed bubbles are counted as simple (2 walks) or complex); the default thresholds are the doubles of SGA's float literals 0.05f / 0.01f, so a gap fraction of exactly 0.01 is rejected. The interiors of the walks are aligned with SGA's aln_stdaln (Thirdparty/stdaln.c: banded global alignment, BLAST DNA parameters, band 50) in SGA's string orientation (an antisense walk is spelled right to left). variantsFasta is the text of the -variants.fa file of sga assemble --bubble: per removed bubble (numbered variant-N over all rounds) the kept walk as ">variant-N/0 length" and every removed walk as ">variant-N/i IGD:<gap fraction> ITD:<difference fraction> MID: <gap length> InternalCigar:<stdaln CIGAR> length" with the full walk sequence in 80-column lines (figures printed as C++ ostream doubles, 6 significant digits); empty when smoothingRounds is 0 or no bubble was removed.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `process_sga_asqg` |
| **Method ID** | `SequenceAssembler.ProcessSgaAsqg` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Reads ASQG text as SGUtil::loadASQG does (jts/sga master SGUtil.cpp, SQG/ASQG.cpp, SQG.h): lines HT (header tags OL minimum overlap, ER error rate, CN containment, TE transitive; no TE tag = transitive edges assumed, with SGA's warning), VT id sequence [SS:i:1] and ED followed by the overlap 'id1 id2 start1 end1 length1 start2 end2 length2 isReverse numDiffs' as one tab field; an unknown or too short record, a header after a vertex, a vertex after an edge, an edge before any vertex, an incomplete record or a malformed tag aborts SGA and is an error here. The graph is then processed as process_sga_string_graph does (twin edges, super repeats above maxEdges, SGDuplicateVisitor, optional SGIdenticalRemoveVisitor, SGContainRemoveVisitor rounds with remodelling) and written as Bigraph::writeASQG does: header 'HT VN:i:1 ER:f: OL:i: CN:i: TE:i:' (C++ float output, 6 significant digits), VT records in id order, ED records per vertex in adjacency order, canonical direction only (id1 <= id2), a containment once, numDiffs -1. resolveSmallRepeatLength > 0 adds sga assemble's --resolve-small step (SGSmallRepeatResolveVisitor: the shortest edge X->Y of a vertex with 2-10 edges in a direction is deleted with its twin when Y has a longer edge in the twin's direction and both length gaps exceed the value; repeated until nothing changes). simplify = true adds sga assemble's Bigraph::simplify step after the small-repeat resolution (every unbranched chain of vertices is merged into one: Bigraph::merge, Vertex::merge appends or prepends the Edge::getLabel of the end vertex and adds its coverage, Edge::join / extend move the end vertex's other edges onto the merged vertex with Match::inverseTranslate, vertices visited in id order); the vertex sequences and coverages (uint16, 1 per read) of the result are then the contigs, and the containment flag must be clear (removeContained = true). smoothingRounds > 0 adds the SGSmoothingVisitor rounds of sga assemble --bubble (after the first simplify, followed by a second simplify; from every vertex with several edges in a direction the breadth-first SGSearch::findVariantWalks looks for 2-10 walks that rejoin at one vertex within 5000 bases and can be removed cleanly, the walk with the highest internal coverage is kept, the others are removed when their gap-aligned interior stays within maxBubbleDivergence / maxBubbleGapDivergence / maxBubbleIndelLength (cumulative gap length); removed bubbles are counted as simple (2 walks) or complex); the default thresholds are the doubles of SGA's float literals 0.05f / 0.01f, so a gap fraction of exactly 0.01 is rejected. The interiors of the walks are aligned with SGA's aln_stdaln (Thirdparty/stdaln.c: banded global alignment, BLAST DNA parameters, band 50) in SGA's string orientation (an antisense walk is spelled right to left). variantsFasta is the text of the -variants.fa file of sga assemble --bubble: per removed bubble (numbered variant-N over all rounds) the kept walk as ">variant-N/0 length" and every removed walk as ">variant-N/i IGD:<gap fraction> ITD:<difference fraction> MID: <gap length> InternalCigar:<stdaln CIGAR> length" with the full walk sequence in 80-column lines (figures printed as C++ ostream doubles, 6 significant digits); empty when smoothingRounds is 0 or no bubble was removed.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Asqg.cs#L171](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Asqg.cs#L171)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `asqg` | string | No | ASQG file text (tab-separated records). (default: ) |
| `minOverlap` | integer | No | loadASQG -m: overlaps with a smaller match are not loaded (default 0). (default: 0) |
| `maxEdges` | integer | No | --max-edges (default 128): super-repeat threshold. (default: 128) |
| `exactMode` | boolean | No | sga assemble --exact: no remodelling. (default: false) |
| `removeIdentical` | boolean | No | Run SGIdenticalRemoveVisitor first (default false). (default: false) |
| `removeContained` | boolean | No | Run the SGContainRemoveVisitor rounds (default true). (default: true) |
| `resolveSmallRepeatLength` | integer | No | sga assemble --resolve-small: when positive, SGSmallRepeatResolveVisitor(minDiff = this value) runs repeatedly after the containment rounds on length-sorted adjacency lists (default 0 = off). (default: 0) |
| `simplify` | boolean | No | sga assemble Bigraph::simplify: merge unbranched chains into single vertices (default false). (default: false) |
| `smoothingRounds` | integer | No | sga assemble --bubble: SGSmoothingVisitor rounds after the first simplify (implies simplify; default 0 = off, SGA default 3). (default: 0) |
| `maxBubbleDivergence` | number | No | -d maximum fraction of differing alignment columns between a removed and the kept walk (default 0.05f). (default: 0.05) |
| `maxBubbleGapDivergence` | number | No | -g maximum fraction of gap columns (default 0.01f). (default: 0.01) |
| `maxBubbleIndelLength` | integer | No | --max-indel maximum cumulative gap length (default 20). (default: 20) |
| `hashOrder` | boolean | No | Keep the vertices in the bucket order of SGA's google::sparse_hash_map (default true, the order of the real program: visitor order, which vertex absorbs which in simplify, result order); false = ascending id order (the earlier convention). (default: true) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `graph` | object | The processed graph as `process_sga_string_graph` returns it (vertices with adjacency lists, containment flag, rounds, removal counts, bubble counts and `variantsFasta`, the `-variants.fa` text). |
| `asqg` | string | The graph as `Bigraph::writeASQG` writes it. |
| `warnings` | array | The loader warnings (no `TE` tag). |

## Errors

| Code | Message |
|------|---------|
| 4001 | Empty or malformed ASQG text (unknown or short record, misplaced record, incomplete record, bad tag or overlap) |

## References

- [SequenceAssembler.ProcessSgaAsqg](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Asqg.cs#L171)
- Sources: jts/sga master `src/StringGraph/SGUtil.cpp`, `src/SQG/ASQG.cpp`, `src/SQG/SQG.h`, `src/Bigraph/Bigraph.cpp` (`writeASQG`), `src/Bigraph/Edge.cpp`, `src/Util/Match.cpp`; oracle `tools/review/oracles/B10/sga_asqg_oracle.py` (130 graphs, 11 rejected files).
