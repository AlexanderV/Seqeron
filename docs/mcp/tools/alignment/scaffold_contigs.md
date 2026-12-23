# scaffold_contigs

Order and orient contigs into scaffolds from paired-end links with the greedy path-merging rule (Huson, Reinert & Myers 2002): links in descending weight, a link used only if both contig ends it joins are free and it closes no cycle. Positive gapSize -> that many gapCharacter; negative gapSize -> the -gapSize overlap is collapsed when its bases agree (N matches anything), else (and for 0) a gap of unknown size: `unknownGapLength` gap characters (default 100 = AGP v2.1; 1 = the single `n` of ABySS/SSPACE). A link with `stdDev` > 0 can also interleave (zipper) two paths (Algorithm 5.2) under the happy/unhappy test, and `transitiveReduction` applies §2.3 first.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `scaffold_contigs` |
| **Method ID** | `SequenceAssembler.Scaffold` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Order and orient contigs into scaffolds from paired-end links with the greedy path-merging rule (Huson, Reinert & Myers 2002): links in descending weight, a link used only if both contig ends it joins are free and it closes no cycle. Positive gapSize -> that many gapCharacter; negative gapSize -> the -gapSize overlap is collapsed when its bases agree (N matches anything), else (and for 0) the AGP unknown gap of 100. A link whose `stdDev` (σ of the distance estimate) is positive may hit the interior of a selected path: Algorithm 5.2 interleaves the two paths by the link's distance (failing when contigs of the two paths would overlap without agreeing sequence), kept only if the weight of newly happy links (correct orientation, |distance error| <= 3σ) is at least the weight of newly unhappy ones (Algorithm 5.1); without `stdDev` such a link is a conflict. `transitiveReduction` removes links implied by a path of up to 5 links within 3σ (§2.3) before merging.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L2520](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L2520)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigs` | array<string> | Yes | Contig sequences. |
| `links` | array<object> | Yes | Links `{contig1, contig2, gapSize, contig1Reversed?, contig2Reversed?, weight?, stdDev?}`: contig2 (reverse-complemented if contig2Reversed) follows contig1 (reverse-complemented if contig1Reversed) after gapSize characters (negative = overlap); weight = supporting mate pairs, >= 1 (default 1); stdDev = σ of the distance estimate, finite and >= 0 (default 0 = unknown: end-to-end joins only). |
| `gapCharacter` | string | No | Single-character gap filler (e.g. "N"). (default: N) |
| `unknownGapLength` | integer | No | Number of gap characters for a gap of unknown size (zero estimate, or a negative estimate whose overlap is not found); >= 1, default 100 (NCBI AGP v2.1); 1 = ABySS/SSPACE single n. (default: 100) |
| `transitiveReduction` | boolean | No | Apply Huson et al. 2002 §2.3 transitive reduction to the links (using `stdDev`) before path merging. (default: false) |
| `alignOverlaps` | boolean | No | For a negative gap whose overlap does not agree exactly, try the ABySS gapped overlap alignment (5/-4/-12/-4) before emitting the unknown-size gap. (default: true) |
| `minAlignedOverlap` | integer | No | Minimum matching columns of the gapped overlap alignment (ABySS `minOverlap`). (default: 20) |
| `minAlignedIdentity` | number | No | Minimum identity matches/columns of the gapped overlap alignment (ABySS `minIdentity`). (default: 0.9) |
| `combinatorialConstraints` | boolean | No | Huson et al. 2002 §6 combinatorial constraints (default false): when a link with stdDev > 0 guides the merge of two paths, the placement of the active path is chosen within the 3σ window of the guide's distance so that unselected mate-edges to the target path (active contig before/after contig X, Fig. 4 a-b) and mate-edge pairs through a third path (Fig. 4 c-d; orientation parity checked) are satisfied; the guide's exact distance wins ties and when there is no constraint. |
| `chompTrailingN` | boolean | No | ABySS MergeContigs: when the exact collapse of a negative gap fails and the placed tail ends in a lower-case n, remove that character and retry (default true). |
| `abyssKmer` | integer | No | k-mer size of an ABySS assembly (>= 2). When given, every join is spelled exactly as ABySS 2.3.7 MergeContigs spells the path `A mN B` with m = gap + k - 1 (k-1 merge window, createConsensus, chomp-n retry, alignOverlap fallback, else one `n`; the bases that overlap the lower-case ambiguous node come out lower case; paths are read in the direction of their links). Default null = the generic -d window collapse. |
| `sspaceMinOverlap` | integer | No | SSPACE -n minimum overlap (>= 1; the tool's default is 15). When given, every join is spelled as SSPACE-Basic's mergeContigs: a positive estimate is that many N; for an estimate <= 0 the number is ignored and the last 50 bases of the previous contig are searched in the first 50 bases of the next one (shortened from the left down to this many bases, then up to ten times from the right); a hit within the first ten bases merges the contigs on it (overlap in lower case), otherwise one n joins them. Cannot be combined with abyssKmer. Default null = the generic -d window collapse. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scaffolds` | array<string> | The assembled scaffolds, one string per scaffold. |

## Errors

| Code | Message |
|------|---------|
| 1013 | gapCharacter must be exactly one character |
| — | ArgumentOutOfRangeException: a link weight < 1, a link stdDev negative / NaN / infinite, or a link contig index outside [0, contigs.Length) |
| — | ArgumentException: contigs is null or contains a null contig, or a link joins a contig to itself |

## Examples

### Example 1: One link

**Tool Call:**
```json
{
  "tool": "scaffold_contigs",
  "arguments": {
    "contigs": [
      "AAA",
      "GGG"
    ],
    "links": [
      {
        "contig1": 0,
        "contig2": 1,
        "gapSize": 3
      }
    ],
    "gapCharacter": "N"
  }
}
```

**Response:**
```json
{
  "scaffolds": [
    "AAANNNGGG"
  ]
}
```

### Example 2: No links

**Tool Call:**
```json
{
  "tool": "scaffold_contigs",
  "arguments": {
    "contigs": [
      "AAA",
      "GGG"
    ],
    "links": [],
    "gapCharacter": "N"
  }
}
```

**Response:**
```json
{
  "scaffolds": [
    "AAA",
    "GGG"
  ]
}
```

### Example 3: Orientation, weight and overlap

**Tool Call:**
```json
{
  "tool": "scaffold_contigs",
  "arguments": {
    "contigs": ["AAAA", "CCCC", "GGTT"],
    "links": [
      { "contig1": 0, "contig2": 1, "gapSize": 2 },
      { "contig1": 0, "contig2": 2, "gapSize": 3, "contig2Reversed": true, "weight": 4 }
    ]
  }
}
```

**Response:**
```json
{
  "scaffolds": ["AAAANNNAACC", "CCCC"]
}
```

The weight-4 link is taken first and joins the 3' end of contig 0 to contig 2 read reverse-complemented (`AACC`); the 0 -> 1 link then needs the same (already joined) end and is rejected, so contig 1 is a singleton. With `contigs = ["TACGGA", "ACGTAC"]` and a link `{1, 0, -3}`, the 3-base overlap `TAC` agrees and is collapsed: `ACGTACGGA`.

### Example 4: Interleaving merge (stdDev)

**Tool Call:**
```json
{
  "tool": "scaffold_contigs",
  "arguments": {
    "contigs": ["AAAAAAAAAA", "CCCCCCCCCC", "GGGGGGGGGG"],
    "links": [
      { "contig1": 0, "contig2": 2, "gapSize": 30, "weight": 5 },
      { "contig1": 0, "contig2": 1, "gapSize": 5, "weight": 3, "stdDev": 1 }
    ]
  }
}
```

**Response:**
```json
{
  "scaffolds": ["AAAAAAAAAANNNNNCCCCCCCCCCNNNNNNNNNNNNNNNGGGGGGGGGG"]
}
```

The 0 -> 2 link joins contigs 0 and 2 (30 N). The 0 -> 1 link carries σ = 1 and hits the interior of that path, so contig 1 is interleaved between them (gap 5), shrinking the 0-2 gap to 30 - 5 - 10 = 15. Without `stdDev` the link is a conflict and contig 1 is a singleton scaffold. Reference: `tools/review/oracles/B10/scaffold_zipper_oracle.py`.

## Worked Example

Link 0 -> 1 with gapSize 3 places contig[1] after contig[0] separated by three `N`s: `AAA` + `NNN` + `GGG`. Algorithm and sources: [Scaffolding.md](../../../algorithms/Extended_Assembly/Scaffolding.md).

## References

- Algorithm source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L2520](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L2520)
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
