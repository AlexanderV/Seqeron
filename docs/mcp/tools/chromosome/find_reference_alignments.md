# find_reference_alignments

Alignments of an assembly to a reference in QUAST coordinates (1-based inclusive; contigStart > contigEnd = reverse strand), the first half of evaluate_assembly_reference. Default (extend = true): the full nucmer pipeline (MUM clusters of >= minBlockSize with anchor extension, quast_4.6.3 align_contigs.py:75-89), every alignment carries its real percent identity; extend = false = nucmer --noextend MUM-cluster blocks, which get the 'identity' value (default 100). Feed the result to analyze_reference_alignments.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_reference_alignments` |
| **Method ID** | `GenomeAssemblyAnalyzer.FindReferenceAlignments` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Alignments of an assembly to a reference in QUAST coordinates (1-based inclusive; contigStart > contigEnd = reverse strand), the first half of evaluate_assembly_reference. Default (extend = true): the full nucmer pipeline (MUM clusters of >= minBlockSize with anchor extension, quast_4.6.3 align_contigs.py:75-89), every alignment carries its real percent identity; extend = false = nucmer --noextend MUM-cluster blocks, which get the 'identity' value (default 100). Feed the result to analyze_reference_alignments.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ReferenceMisassembly.cs#L221](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ReferenceMisassembly.cs#L221)
- Algorithm: [Assembly Comparison](../../../algorithms/Assembly/Assembly_Comparison.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | array | Yes | Reference sequences. |
| `assembly` | array | Yes | Assembly contigs/scaffolds. |
| `minBlockSize` | integer | No | Minimum alignment-cluster length (nucmer --mincluster, default 65). |
| `kmerSize` | integer | No | Minimum exact-match (MUM) length (nucmer --minmatch, default 20). |
| `identity` | number | No | Identity in (0, 100] assigned to MUM-cluster blocks when extend = false (default 100); ignored with extend = true. |
| `extend` | boolean | No | Use the nucmer anchor extension (real identity; default true). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | Alignments {reference, contig, referenceStart, referenceEnd, contigStart, contigEnd, identity} in QUAST coordinates. |

Alignments computed with `extend = true` carry their nucmer `delta` (indel positions); pass them unchanged to `analyze_reference_alignments` to obtain the QUAST mismatch / indel counts.

## Errors

| Code | Message |
|------|---------|
| 4001 | reference or assembly is null |
| 4002 | identity outside (0, 100] |

## Examples

### Example 1: Substring alignment

**Tool Call:**
```json
{
  "tool": "find_reference_alignments",
  "arguments": {
    "reference": [
      {
        "id": "chr",
        "sequence": "TTTCCTCATGCAATTCAAAACCATGTCCGTAATGTAGGCGAAATAGTAAACCATTTTACGGAGGATACCAAATTCCTCCTTATTCAGGACCTAACCTGAGGTAAACCAGGTCTCTCCGCCCCCTTATAAAAGCTGTTGCACCTAGCCAAGTTCAACGGCAGCTGCAATGGAAATAGGCAATGACGGATATATATTAAAAAGTGTTTTAAGATACATTGAGGCCCGTTCGTGCTCCTCGCCCTGAAGCATTGCTTTGTGAAGAGGGACTTCAGCCAATAGACCTGCATACCGGCTCATTCTTCATGTGCAACCTAGGGAGAATGTGTACATACGCTCTTACTGCGGTCGCGTCTAATAATATACATTTGCTTCGTTGACTAGCAACCCAGGGCTATAGCTATTCCCCCCGCGGCCCACCCAGTATTCCTAACGGAGCATAAATCCCACCCGAACTAAGTTTGTCGAACCTTGGTCCAAGATCGGGACTCGGTCTCCAGGTAAGACGGGCTCATTCATAAACGTTACTAAGGGGTATAATCTTCTATTTGTGGGTGGGAACACTTAGTAGACTTGCAATCCAATTACAGCAGTCTTGTGCGC"
      }
    ],
    "assembly": [
      {
        "id": "ctg",
        "sequence": "GTAAACCAGGTCTCTCCGCCCCCTTATAAAAGCTGTTGCACCTAGCCAAGTTCAACGGCAGCTGCAATGGAAATAGGCAATGACGGATATATATTAAAAAGTGTTTTAAGATACATTGAGGCCCGTTCGTGCTCCTCGCCCTGAAGCATTGCTTTGTGAAGAGGGACTTCAGCCAATAGACCTGCATACCGGCTCATTCTTCATGTGCAACCTAGGGAGAATGTGTACATACGCTCTTACTGCGGTCGCGTCTAATAATATACATTTGCTTCGTTGACTAGCAACCCAGGGCTATAGCTA"
      }
    ]
  }
}
```

**Response:**
```json
{
  "items": [
    {
      "reference": "chr",
      "contig": "ctg",
      "referenceStart": 101,
      "referenceEnd": 400,
      "contigStart": 1,
      "contigEnd": 300,
      "identity": 100,
      "delta": []
    }
  ]
}
```

## References

- QUAST 4.6.3 align_contigs.py:75-89 (nucmer with extension); Kurtz et al. (2004) Genome Biol 5:R12 (MUMmer).
- [analyze_reference_alignments](analyze_reference_alignments.md)
- [evaluate_assembly_reference](evaluate_assembly_reference.md)
