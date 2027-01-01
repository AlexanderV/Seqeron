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
| `minIdentity` | number | No | QUAST --min-identity in percent (metaQUAST default 90). |
| `minContig` | integer | No | QUAST --min-contig (default 500). |
| `minAlignment` | integer | No | QUAST --min-alignment (default 65). |
| `extensiveMisassemblySize` | integer | No | QUAST --extensive-mis-size (default 1000). |
| `localMisassemblySize` | integer | No | QUAST --local-mis-size (default 200). |
| `scaffoldGapMaxSize` | integer | No | QUAST --scaffold-gap-max-size (default 10000). |
| `unalignedPartSize` | integer | No | QUAST --unaligned-part-size (default 500). |
| `ambiguityUsage` | string | No | QUAST --ambiguity-usage none\|one\|all of the per-reference runs (and of the combined run with uniqueMapping); default one. |
| `circularReference` | boolean | No | Treat references as circular (QUAST prokaryote default true). |
| `strictNA` | boolean | No | QUAST --strict-NA. |
| `fragmented` | boolean | No | QUAST --fragmented: a translocation between sequences of the SAME genome near their ends is no misassembly. |
| `extend` | boolean | No | Use the nucmer anchor extension (real identity; default true) when alignments are computed. |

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
      { "name": "g1", "sequences": [ { "id": "chr", "sequence": "<4000-base random sequence>" } ] },
      { "name": "g2", "sequences": [ { "id": "chr", "sequence": "<another 4000-base random sequence>" } ] }
    ],
    "assembly": [ { "id": "chimera", "sequence": "<g1 bases 501..2000 followed by g2 bases 1001..2500>" } ]
  }
}
```

**Result:**
combined.interspeciesTranslocations 1; perReference contigIds ["chimera"] for both; interspeciesTranslocationsByPair [[0,1],[1,0]]

## References

- QUAST `metaquast.py`, `quast_libs/metautils.py`, `ca_utils/analyze_misassemblies.py`; Mikheenko et al. (2016) Bioinformatics 32:1088-1090 (metaQUAST).
- [evaluate_assembly_reference](evaluate_assembly_reference.md)
