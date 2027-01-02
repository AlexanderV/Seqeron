# evaluate_assembly_metaquast

metaQUAST with supplied references (metaquast.py -R): the references are combined (sequence names <reference>_<sequence>) and the assembly is evaluated against the combined reference (interspecies translocations, possibly misassembled contigs / possible misassemblies, ambiguity usage all), contigs are partitioned by the references they align to, every reference is evaluated with its own contigs, and the contigs aligned nowhere are listed; also the reference-by-reference interspecies-translocation matrix. Alignments are computed with the nucmer pipeline (combined run: all maximal matches, --maxmatch, so that sequence shared between genomes aligns to each) unless supplied (reference = combined sequence name; the per-reference runs then reuse them, like --reuse-combined-alignments). Defaults of metaquast: min identity 90, min contig 500, other QUAST thresholds as evaluate_assembly_reference. The reference search and download of metaQUAST (used only without -R) is not part of this tool.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `evaluate_assembly_metaquast` |
| **Method ID** | `GenomeAssemblyAnalyzer.AnalyzeAssemblyAgainstReferences` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

metaQUAST with supplied references (metaquast.py -R): the references are combined (sequence names <reference>_<sequence>) and the assembly is evaluated against the combined reference (interspecies translocations, possibly misassembled contigs / possible misassemblies, ambiguity usage all), contigs are partitioned by the references they align to, every reference is evaluated with its own contigs, and the contigs aligned nowhere are listed; also the reference-by-reference interspecies-translocation matrix. Alignments are computed with the nucmer pipeline (combined run: all maximal matches, --maxmatch, so that sequence shared between genomes aligns to each) unless supplied (reference = combined sequence name; the per-reference runs then reuse them, like --reuse-combined-alignments). Defaults of metaquast: min identity 90, min contig 500, other QUAST thresholds as evaluate_assembly_reference. The reference search and download of metaQUAST (used only without -R) is not part of this tool.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.MetaQuast.cs#L71](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.MetaQuast.cs#L71)
- Algorithm: [Assembly Comparison](../../../algorithms/Assembly/Assembly_Comparison.md) (section 6.10)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `references` | array | Yes | Reference genomes {name, sequences: [{id, sequence}]}; names unique. |
| `assembly` | array | Yes | Assembly contigs/scaffolds. |
| `alignments` | array | No | Optional alignments to the combined reference {reference: '<name>_<sequence id>', contig, referenceStart, referenceEnd, contigStart, contigEnd, identity}; omitted = nucmer alignments. |
| `uniqueMapping` | boolean | No | QUAST --unique-mapping: do not use all alignments of ambiguously mapped contigs in the combined run (then ambiguityUsage applies). |
| `minIdentity` | number | No | QUAST `--min-identity` in percent, in [80, 100] (metaQUAST default 90). |
| `minContig` | integer | No | QUAST --min-contig (default 500). |
| `minAlignment` | integer | No | QUAST --min-alignment (default 65). |
| `extensiveMisassemblySize` | integer | No | QUAST `--extensive-mis-size` (default 1000); must be at least `localMisassemblySize` (and 200, the fragmented-max-indent). |
| `localMisassemblySize` | integer | No | QUAST `--local-mis-size` (default 200); above 5 and at most `extensiveMisassemblySize`. |
| `scaffoldGapMaxSize` | integer | No | QUAST --scaffold-gap-max-size (default 10000). |
| `unalignedPartSize` | integer | No | QUAST --unaligned-part-size (default 500). |
| `ambiguityUsage` | string | No | QUAST --ambiguity-usage none\|one\|all of the per-reference runs (and of the combined run with uniqueMapping); default one. |
| `circularReference` | boolean | No | Treat references as circular (QUAST prokaryote default true). |
| `strictNA` | boolean | No | QUAST --strict-NA. |
| `fragmented` | boolean | No | QUAST --fragmented: a translocation between sequences of the SAME genome near their ends is no misassembly. |
| `extend` | boolean | No | Use the nucmer anchor extension (real identity; default true) when alignments are computed. |
| `ambiguityScore` | number | No | QUAST --ambiguity-score in [0.8, 1] (default 0.99). As in metaQUAST, giving it (any value) sets the ambiguity usage to all in the combined and the per-reference runs, also with uniqueMapping. |
| `keepAmbiguityUsage` | boolean | No | Non-QUAST mode: a given ambiguityScore does not change ambiguityUsage (default false). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `references` | array | Reference names, sorted. |
| `sequenceNames` | array | {combinedName, reference, id} of the combined reference. |
| `combined` | object | Combined-reference report: the fields of evaluate_assembly_reference plus interspeciesTranslocations, scaffoldInterspeciesTranslocations, potentiallyMisassembledContigs, possibleMisassemblies. |
| `perReference` | array | {name, contigIds, report (null when no contig aligned), combinedCounts} per reference. |
| `interspeciesTranslocationsByPair` | array | Matrix in references order. |
| `intergenomicMisassembliesByReference` | array | Matrix row sum plus possible misassemblies. |
| `notAlignedContigIds` | array | Contigs without a used alignment to any reference. |

## Errors

| Code | Message |
|------|---------|
| 1004 | an option outside QUAST bounds (minIdentity [80, 100], ambiguityScore [0.8, 1], localMisassemblySize above 5 and at most extensiveMisassemblySize, fragmentedMaxIndent in [0, extensiveMisassemblySize]), a negative size threshold, or ambiguityUsage not none/one/all |
| 4001 | references or assembly is null |
| 4002 | no reference, a reference without name or sequences, duplicate names, or an alignment naming an unknown sequence |

## Examples

### Example 1: A chimeric contig of two genomes

**Tool Call:**
```json
{
  "tool": "evaluate_assembly_metaquast",
  "arguments": {
    "references": [
      {
        "name": "g1",
        "sequences": [
          {
            "id": "chr",
            "sequence": "TGCCTGGTACATCCGCGAAATGCAGTCAAACCAGGCACTAGTCAATATTCAACATTTGAATGCCAAACTATACCTGTTTAGCCGTGTGTACCCACCTCACCTGACTATCTTGGGACCCCTAAGCTGGCGTCAGTGTTCATTCTCTGACTTTAACTTGGCTACCTCATACGACTCAGCTAACGCGTATAGAGTAGTGCAAGTGCTCGCAAAGGGGACATAACGGGCTTTGGCCAGACGGGGGGGAAGGCTAGCGTTTCACAGGACTTATAATTAAAAGTTTGACATTGTCGACGCCGGTTACCCAAAGGCCCGCCGATAAAAGCACGGCACGACACTCCGTCGAGTTGTTGTGCAATCGTTTCTGCAGAAGGGCGCATTATCATCTCAATCCTGTCTTGGTATGCGCCAGTATATTGCTCTTACTAACCGAAGAGTGGGGCACAATTAATCACTTAAACTCCCATCCAACAAATGAGGACGGTATTGCGTAAATTTGCGAGATCGCCTCCTCAACGCCTAGGCATCGTGTAATCGAAGAGTGGCCGAGCCACCTGGCGCTAGTTGATAGATTAATAAGACAGCCCTTTAGAGCCCTGTCTCCACGATGATCGAAAATCTGCGCTTTCTAGTGACCTGTATCTCATTGACCCACGGTTCGCCTATGCGTAGTCTTGACACCCTTCTCGCAGTCTTCAAAGGGCCTTACTTTTAGTGACTTAATTCCATCAAATTGAGACCAAGACCGGCTCGTTGTGGGCTGTTGATATAGAAAAACCACAGTATTGCAACGGGTGACGTAA"
          }
        ]
      },
      {
        "name": "g2",
        "sequences": [
          {
            "id": "chr",
            "sequence": "AAGCCCAATAAACCACTCTGACTGGCCGAATAGGGATATAGGCAACGACATGTGCGGCGACCCTTGCGACAGTGACGCTTTCGCCGTTGCCTAAACCTATTTGAAGGAGTCTAGCAGCCGCAGTAAGGCACAATACCTCGTCCGTGTTACCAGACCAAACAAGACGTCCTCTTCAATGTTTAAATGACCCTCTCGTCATAAAACCTTTCTACTATGTGTTCCGCAAGAATCAACAACTACAATGGCGCGTCGTGAATAACGCGACGGCTGAGACGAACGGCGCGTGAATGAAGCGCTTAAACAGCTCAGGAGCCAGTCCCCTACGTCGCATATCCTGGCCACTGGAGGTGAAGCGAATGGTATCGATACGTAGGAGGTGTGCCTTCGTAGGCTGTTTCTCAGGACGCCCAACTATTCTTTCCAATCCTACATCTGTTTCTTGCGTCGTAGCGGGACCCTCCATTGTTACTTATTAGGTTCTCGTTATGTCTCATAATCTCAGTGCTGGTGTGATAAGCAAACCACCCTACTGGCACGAAGTTCACAGAAGTGAGATTATGTCTCGTTTGGCAGTCTTGATGCTCGGGGGACACTTCTTTAAGCTCGGTGTGGTGGGCACGACCCTGGACGCGCGACGAAGCTAAGTTTGCAGTAATTAACCGACATCTTTGTGAACCGACCCACATTTGACGGTACGCTACCGCAACGGTATGTGTTAATGGAACAGACTTGCTTATGTGGACGTTGTATAGGGATATTACGTTACGCGTTAACCGATACATACTGGTTTCTCTCCAGTG"
          }
        ]
      }
    ],
    "assembly": [
      {
        "id": "chimera",
        "sequence": "CTGACTATCTTGGGACCCCTAAGCTGGCGTCAGTGTTCATTCTCTGACTTTAACTTGGCTACCTCATACGACTCAGCTAACGCGTATAGAGTAGTGCAAGTGCTCGCAAAGGGGACATAACGGGCTTTGGCCAGACGGGGGGGAAGGCTAGCGTTTCACAGGACTTATAATTAAAAGTTTGACATTGTCGACGCCGGTTACCCAAAGGCCCGCCGATAAAAGCACGGCACGACACTCCGTCGAGTTGTTGTGCAATCGTTTCTGCAGAAGGGCGCATTATCATCTCAATCCTGTCTTGGTATGCGCCAGTATATTGCTCTTACTAACCGAAGAGTGGGGCACAATTAATCACTTAAACTCCCATCCAACAAATGAGGACGGTATTGCGTAAATTTGCGAGAAACCTTTCTACTATGTGTTCCGCAAGAATCAACAACTACAATGGCGCGTCGTGAATAACGCGACGGCTGAGACGAACGGCGCGTGAATGAAGCGCTTAAACAGCTCAGGAGCCAGTCCCCTACGTCGCATATCCTGGCCACTGGAGGTGAAGCGAATGGTATCGATACGTAGGAGGTGTGCCTTCGTAGGCTGTTTCTCAGGACGCCCAACTATTCTTTCCAATCCTACATCTGTTTCTTGCGTCGTAGCGGGACCCTCCATTGTTACTTATTAGGTTCTCGTTATGTCTCATAATCTCAGTGCTGGTGTGATAAGCAAACCACCCTACTGGCACGAAGTTCACAGAAGTGAGATTATGTCTCGTTTGGCAGTCTTGATGCTCGGGGGACACTTCTTTA"
      }
    ]
  }
}
```

**Response:**
```json
{
  "references": ["g1", "g2"],
  "sequenceNames": [
    {"combinedName": "g1_chr", "reference": "g1", "id": "chr"},
    {"combinedName": "g2_chr", "reference": "g2", "id": "chr"}
  ],
  "combined": {
    "relocations": 0,
    "translocations": 0,
    "inversions": 0,
    "localMisassemblies": 0,
    "scaffoldGapsExtensive": 0,
    "scaffoldGapsLocal": 0,
    "scaffoldRelocations": 0,
    "scaffoldTranslocations": 0,
    "scaffoldInversions": 0,
    "misassembledContigs": 1,
    "misassembledContigsLength": 800,
    "misassemblyInternalOverlap": 0,
    "unalignedContigs": 0,
    "partiallyUnalignedContigs": 0,
    "unalignedBases": 0,
    "ambiguousContigs": 0,
    "alignedBlockLengths": [401, 399],
    "alignedAssemblyBases": 800,
    "alignedReferenceBases": 800,
    "genomeSize": 1600,
    "genomeFraction": 50,
    "duplicationRatio": 1,
    "nA50": 401,
    "lA50": 1,
    "ngA50": 399,
    "lgA50": 2,
    "ambiguousContigsLength": 0,
    "ambiguousExtraBases": 0,
    "mismatches": 0,
    "insertedBases": 0,
    "deletedBases": 0,
    "indelLengths": [],
    "editCountsAvailable": true,
    "mismatchesPer100Kbp": 0,
    "indelsPer100Kbp": 0,
    "uncalledBases": 0,
    "nsPer100Kbp": 0,
    "fragmentedMisassemblies": 0,
    "matchedStructuralVariations": 0,
    "possibleTransposableElements": 0,
    "featuresFull": 0,
    "featuresPartial": 0,
    "featuresTotal": 0,
    "misassemblyEvents": [{"contig": "chimera", "type": "interspecies translocation", "start": 401, "end": 402, "note": ""}],
    "interspeciesTranslocations": 1,
    "scaffoldInterspeciesTranslocations": 0,
    "potentiallyMisassembledContigs": 0,
    "possibleMisassemblies": 0,
    "extensiveMisassemblies": 1,
    "indels": 0,
    "indelsLength": 0,
    "shortIndels": 0,
    "longIndels": 0,
    "featuresCovered": 0,
    "misassembliesGff": "chimera\tQUAST\tpossible_assembly_error\t401\t402\t.\t.\t.\tName=Extensive misassembly;type=interspecies translocation\n"
  },
  "perReference": [
    {
      "name": "g1",
      "contigIds": ["chimera"],
      "report": {
        "relocations": 0,
        "translocations": 0,
        "inversions": 0,
        "localMisassemblies": 0,
        "scaffoldGapsExtensive": 0,
        "scaffoldGapsLocal": 0,
        "scaffoldRelocations": 0,
        "scaffoldTranslocations": 0,
        "scaffoldInversions": 0,
        "misassembledContigs": 0,
        "misassembledContigsLength": 0,
        "misassemblyInternalOverlap": 0,
        "unalignedContigs": 0,
        "partiallyUnalignedContigs": 0,
        "unalignedBases": 0,
        "ambiguousContigs": 0,
        "alignedBlockLengths": [401],
        "alignedAssemblyBases": 401,
        "alignedReferenceBases": 401,
        "genomeSize": 800,
        "genomeFraction": 50.125,
        "duplicationRatio": 1,
        "nA50": 401,
        "lA50": 1,
        "ngA50": 401,
        "lgA50": 1,
        "ambiguousContigsLength": 0,
        "ambiguousExtraBases": 0,
        "mismatches": 0,
        "insertedBases": 0,
        "deletedBases": 0,
        "indelLengths": [],
        "editCountsAvailable": true,
        "mismatchesPer100Kbp": 0,
        "indelsPer100Kbp": 0,
        "uncalledBases": 0,
        "nsPer100Kbp": 0,
        "fragmentedMisassemblies": 0,
        "matchedStructuralVariations": 0,
        "possibleTransposableElements": 0,
        "featuresFull": 0,
        "featuresPartial": 0,
        "featuresTotal": 0,
        "misassemblyEvents": [],
        "interspeciesTranslocations": 0,
        "scaffoldInterspeciesTranslocations": 0,
        "potentiallyMisassembledContigs": 0,
        "possibleMisassemblies": 0,
        "extensiveMisassemblies": 0,
        "indels": 0,
        "indelsLength": 0,
        "shortIndels": 0,
        "longIndels": 0,
        "featuresCovered": 0,
        "misassembliesGff": ""
      },
      "combinedCounts": {
        "reference": "g1",
        "relocations": 0,
        "translocations": 0,
        "inversions": 0,
        "interspeciesTranslocations": 1,
        "localMisassemblies": 0,
        "possibleMisassemblies": 0,
        "potentiallyMisassembledContigs": 0,
        "scaffoldGapsExtensive": 0,
        "scaffoldGapsLocal": 0,
        "fragmentedMisassemblies": 0,
        "extensiveMisassemblies": 1
      }
    },
    {
      "name": "g2",
      "contigIds": ["chimera"],
      "report": {
        "relocations": 0,
        "translocations": 0,
        "inversions": 0,
        "localMisassemblies": 0,
        "scaffoldGapsExtensive": 0,
        "scaffoldGapsLocal": 0,
        "scaffoldRelocations": 0,
        "scaffoldTranslocations": 0,
        "scaffoldInversions": 0,
        "misassembledContigs": 0,
        "misassembledContigsLength": 0,
        "misassemblyInternalOverlap": 0,
        "unalignedContigs": 0,
        "partiallyUnalignedContigs": 0,
        "unalignedBases": 0,
        "ambiguousContigs": 0,
        "alignedBlockLengths": [400],
        "alignedAssemblyBases": 400,
        "alignedReferenceBases": 400,
        "genomeSize": 800,
        "genomeFraction": 50,
        "duplicationRatio": 1,
        "nA50": 400,
        "lA50": 1,
        "ngA50": 400,
        "lgA50": 1,
        "ambiguousContigsLength": 0,
        "ambiguousExtraBases": 0,
        "mismatches": 0,
        "insertedBases": 0,
        "deletedBases": 0,
        "indelLengths": [],
        "editCountsAvailable": true,
        "mismatchesPer100Kbp": 0,
        "indelsPer100Kbp": 0,
        "uncalledBases": 0,
        "nsPer100Kbp": 0,
        "fragmentedMisassemblies": 0,
        "matchedStructuralVariations": 0,
        "possibleTransposableElements": 0,
        "featuresFull": 0,
        "featuresPartial": 0,
        "featuresTotal": 0,
        "misassemblyEvents": [],
        "interspeciesTranslocations": 0,
        "scaffoldInterspeciesTranslocations": 0,
        "potentiallyMisassembledContigs": 0,
        "possibleMisassemblies": 0,
        "extensiveMisassemblies": 0,
        "indels": 0,
        "indelsLength": 0,
        "shortIndels": 0,
        "longIndels": 0,
        "featuresCovered": 0,
        "misassembliesGff": ""
      },
      "combinedCounts": {
        "reference": "g2",
        "relocations": 0,
        "translocations": 0,
        "inversions": 0,
        "interspeciesTranslocations": 1,
        "localMisassemblies": 0,
        "possibleMisassemblies": 0,
        "potentiallyMisassembledContigs": 0,
        "scaffoldGapsExtensive": 0,
        "scaffoldGapsLocal": 0,
        "fragmentedMisassemblies": 0,
        "extensiveMisassemblies": 1
      }
    }
  ],
  "interspeciesTranslocationsByPair": [[0, 1], [1, 0]],
  "intergenomicMisassembliesByReference": [1, 1],
  "notAlignedContigIds": []
}
```

The contig is g1 bases 101-500 followed by g2 bases 201-600: one interspecies translocation between the two references.

## References

- QUAST `metaquast.py`, `quast_libs/metautils.py`, `ca_utils/analyze_misassemblies.py`; Mikheenko et al. (2016) Bioinformatics 32:1088-1090 (metaQUAST).
- [evaluate_assembly_reference](evaluate_assembly_reference.md)
