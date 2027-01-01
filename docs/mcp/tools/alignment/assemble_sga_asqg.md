# assemble_sga_asqg

The whole of sga assemble 0.10.15 (SGA/assemble.cpp assemble()) on ASQG text from sga overlap: loadASQG (-m, --max-edges), the containment rounds (--exact is the 0.10.15 default: no remodelling), the optional --transitive-reduction (transitiveReduction), Bigraph::simplify, trimRounds (-x, default 10) rounds of SGTrimVisitor(-l trimLength, default 300), the optional --resolve-small step, simplify, smoothingRounds (-b, default 3) rounds of SGSmoothingVisitor and a last simplify, Bigraph::renameVertices("contig-") and SGFastaVisitor (">id length 0", then the sequence). sga assemble has no SGContigVisitor: the contigs are the merged vertices; SGWalk is used by the smoothing visitor only. With hashOrder (default true) the vertices are kept in the bucket order of google::sparse_hash_map<string, Vertex*, std::hash<string>> (sparsehashtable.h: 32 initial buckets, quadratic probing, 80 % enlarge threshold, tombstones kept until the next rehash, clear() keeps the bucket count; std::hash<string> = libstdc++ _Hash_bytes with seed 0xc70f6907), so every visitor, simplify (which vertex absorbs which, hence the strand of a contig), sweepVertices, renameVertices and the contig output follow the order of the real program: contigs.fa, variants.fa and graph.asqg are byte-equal to the real sga 0.10.15 on 23 generated assemblies (ASQG from sga overlap; 60/60 contigs and graph files on the wider run). hashOrder = false keeps ascending id order (earlier convention of process_sga_asqg), which gives the same contig set but not necessarily the real order or strand. assemble_string_graph (layout sga, the default) runs this route from reads (sga preprocess + sga overlap first); this tool is the same route on an ASQG graph you supply.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `assemble_sga_asqg` |
| **Method ID** | `SequenceAssembler.AssembleSgaAsqg` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The whole of sga assemble 0.10.15 (SGA/assemble.cpp assemble()) on ASQG text from sga overlap: loadASQG (-m, --max-edges), the containment rounds (--exact is the 0.10.15 default: no remodelling), the optional --transitive-reduction (transitiveReduction), Bigraph::simplify, trimRounds (-x, default 10) rounds of SGTrimVisitor(-l trimLength, default 300), the optional --resolve-small step, simplify, smoothingRounds (-b, default 3) rounds of SGSmoothingVisitor and a last simplify, Bigraph::renameVertices("contig-") and SGFastaVisitor (">id length 0", then the sequence). sga assemble has no SGContigVisitor: the contigs are the merged vertices; SGWalk is used by the smoothing visitor only. With hashOrder (default true) the vertices are kept in the bucket order of google::sparse_hash_map<string, Vertex*, std::hash<string>> (sparsehashtable.h: 32 initial buckets, quadratic probing, 80 % enlarge threshold, tombstones kept until the next rehash, clear() keeps the bucket count; std::hash<string> = libstdc++ _Hash_bytes with seed 0xc70f6907), so every visitor, simplify (which vertex absorbs which, hence the strand of a contig), sweepVertices, renameVertices and the contig output follow the order of the real program: contigs.fa, variants.fa and graph.asqg are byte-equal to the real sga 0.10.15 on 23 generated assemblies (ASQG from sga overlap; 60/60 contigs and graph files on the wider run). hashOrder = false keeps ascending id order (earlier convention of process_sga_asqg), which gives the same contig set but not necessarily the real order or strand. assemble_string_graph (layout sga, the default) runs this route from reads (sga preprocess + sga overlap first); this tool is the same route on an ASQG graph you supply.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Asqg.cs#L212](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Asqg.cs#L212)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `asqg` | string | Yes | ASQG file text (sga overlap output, tab-separated records). |
| `minOverlap` | integer | No | sga assemble -m: overlaps with a smaller match are not loaded (default 0). (default: 0) |
| `maxEdges` | integer | No | --max-edges (default 128): super-repeat threshold. (default: 128) |
| `exactMode` | boolean | No | --exact (0.10.15 default true): containment removal without remodelling. (default: true) |
| `trimRounds` | integer | No | -x number of SGTrimVisitor rounds (default 10). (default: 10) |
| `trimLength` | integer | No | -l minimum branch length of the trim visitor (default 300). (default: 300) |
| `smoothingRounds` | integer | No | -b SGSmoothingVisitor rounds (default 3). (default: 3) |
| `maxBubbleDivergence` | number | No | -d maximum fraction of differing alignment columns of a removed bubble branch (default 0.05f). (default: 0.05) |
| `maxBubbleGapDivergence` | number | No | -g maximum fraction of gap columns (default 0.01f). (default: 0.01) |
| `maxBubbleIndelLength` | integer | No | --max-indel maximum cumulative gap length (default 20). (default: 20) |
| `resolveSmallRepeatLength` | integer | No | -r --resolve-small (default -1 = off; a positive value enables SGSmallRepeatResolveVisitor). (default: -1) |
| `hashOrder` | boolean | No | Model the vertex hash order of the real program (default true); false = ascending id order. (default: true) |
| `transitiveReduction` | boolean | No | sga assemble --transitive-reduction (default false): Myers' reduction (fuzz 10) after the containment rounds; sorts the adjacency lists by edge length first (which --resolve-small then sees) and clears the TE flag. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `contigs` | array | The contigs (`id`, `sequence`, `coverage`) in the order of `-contigs.fa`. |
| `contigsFasta` | string | Text of `-contigs.fa` (`>id length 0` and the sequence per contig, `SGFastaVisitor`). |
| `variantsFasta` | string | Text of `-variants.fa` (as `process_sga_asqg`; empty when `smoothingRounds` is 0 or no bubble was removed). |
| `graphAsqg` | string | The final graph as `Bigraph::writeASQG` writes it (`-graph.asqg`). |
| `warnings` | array | The loader warnings (no `TE` tag). |

## Errors

| Code | Message |
|------|---------|
| 4001 | Empty or malformed ASQG text (unknown or short record, misplaced record, incomplete record, bad tag or overlap) |

## References

- [SequenceAssembler.AssembleSgaAsqg](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Asqg.cs#L212)
- Sources: jts/sga v0.10.15 `src/SGA/assemble.cpp`, `src/StringGraph/SGVisitors.cpp` (`SGFastaVisitor`, `SGTrimVisitor`), `src/Bigraph/Bigraph.cpp` (`simplify`, `merge`, `renameVertices`, `sweepVertices`), `src/Bigraph/Bigraph.h` + `src/Util/HashMap.h` (`SparseHashMap<VertexID, Vertex*, StringHasher>`); sparsehash `sparsehashtable.h`, `hashtable-common.h`; libstdc++ `hash_bytes.cc`. Oracles `tools/review/oracles/B10/sga_hash_table_oracle.py` (table transcription, g++ 13 `std::hash<string>` constants) and `sga_assemble_real_oracle.py` (real sga 0.10.15, 23 assemblies byte-equal).
