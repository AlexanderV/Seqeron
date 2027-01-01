# analyze_reference_alignments

QUAST reference-based analysis (ca_utils/analyze_contigs.py, analyze_misassemblies.py, best_set_selection.py) of caller-supplied alignments of an assembly to a reference, e.g. from nucmer/minimap2: alignment filtering (--min-alignment, --min-identity), best-set selection, misassembly classification (relocation, translocation, inversion, local, scaffold gap), aligned blocks, NA50/NGA50/LA50/LGA50, genome fraction and duplication ratio. Alignment coordinates are QUAST coords (1-based inclusive; contigStart > contigEnd = reverse strand; identity in (0, 100]). Unlike evaluate_assembly_reference no alignment is computed here.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `analyze_reference_alignments` |
| **Method ID** | `GenomeAssemblyAnalyzer.AnalyzeReferenceAlignments` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ReferenceMisassembly.cs#L305](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ReferenceMisassembly.cs#L305)
- Algorithm: [Assembly_Comparison.md](../../../algorithms/Assembly/Assembly_Comparison.md) section 6.3 (QUAST reference-based evaluation)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | array | Yes | Reference sequences (id, sequence). |
| `assembly` | array | Yes | Assembly contigs/scaffolds (id, sequence). |
| `alignments` | array | Yes | Alignments {reference, contig, referenceStart, referenceEnd, contigStart, contigEnd, identity}. |
| `extensiveMisassemblySize` | integer | No | QUAST --extensive-mis-size. (default: 1000) |
| `localMisassemblySize` | integer | No | QUAST --local-mis-size. (default: 200) |
| `scaffoldGapMaxSize` | integer | No | QUAST --scaffold-gap-max-size. (default: 10000) |
| `minAlignment` | integer | No | QUAST --min-alignment. (default: 65) |
| `minIdentity` | number | No | QUAST --min-identity in percent. (default: 95.0) |
| `circularReference` | boolean | No | Treat references as circular (QUAST prokaryote default). (default: True) |
| `strictNA` | boolean | No | QUAST --strict-NA: local misassemblies also break aligned blocks. (default: False) |
| `unalignedPartSize` | integer | No | QUAST `--unaligned-part-size` (`qconfig.unaligned_part_size`, default 500): a contig with an unaligned non-N part of at least this length is partially unaligned. |
| `unalignedMisassemblyThreshold` | number | No | QUAST `unaligned_mis_threshold` (default 0.5, in [0, 1]): a misassembled contig aligned below this fraction counts as unaligned, not misassembled. |
| `nsBreakThreshold` | integer | No | QUAST `Ns_break_threshold` (default 10): an N run of at least this length is a scaffold gap. |
| `ambiguityUsage` | string | No | QUAST --ambiguity-usage none\|one\|all. (default: one) |
| `ambiguityScore` | number | No | QUAST --ambiguity-score in [0, 1]. (default: 0.99) |
| `large` | boolean | No | QUAST `--large` (QUAST-LG preset, `qconfig.large_genome`): extensive size 7000 (`LARGE_EXTENSIVE_MIS_THRESHOLD`), min alignment 500 (`LARGE_MIN_ALIGNMENT`), min contig 3000 (`LARGE_MIN_CONTIG`), linear references (`prokaryote = False`) and the possible-transposable-element rule (`detect_potential_mge`); a parameter given a non-default value overrides the preset. |
| `minContig` | integer | No | QUAST `--min-contig`: contigs shorter than this are dropped before the analysis (default 0 = none; QUAST 500, large 3000). |
| `fragmented` | boolean | No | QUAST `--fragmented`: the reference may be fragmented; a translocation whose alignments lie within `fragmentedMaxIndent` of the fragment ends is no misassembly (counted in `fragmentedMisassemblies` when both border gaps are 0; disables `circularReference`). |
| `fragmentedMaxIndent` | integer | No | QUAST `--fragmented-max-indent` (default 200); in [0, `extensiveMisassemblySize`]. |
| `svBed` | string | No | QUAST `--sv-bed`: text of a tab-separated `chr1 start1 end1 chr2 start2 end2 type` file; extensive misassemblies matching a variation (confidence interval 100, 250 for `QuastDEL`) are counted in `matchedStructuralVariations`. |
| `features` | string | No | QUAST `-g/--features`: text of a GFF / BED / TXT feature file; the report gets `featuresFull` / `featuresPartial` / `featuresTotal` (genome_analyzer.py). |
| `featureType` | string | No | Feature type to take from a GFF features file (default all). |
| `featureFormat` | string | No | auto (QUAST detection: TXT then GFF), gff, bed or txt. |
| `featureMinOverlap` | integer | No | QUAST `min_gene_overlap` (default 100): minimum overlap of a partially covered feature. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `relocations / translocations / inversions` | integer | Extensive misassembly counts. |
| `localMisassemblies` | integer | Local misassemblies (indels/gaps within the local size). |
| `scaffoldGapsExtensive / scaffoldGapsLocal` | integer | Scaffold-gap (>= 10 N) inconsistencies. |
| `alignedBlockLengths` | array<integer> | Lengths of the aligned blocks. |
| `nA50 / lA50 / nGA50 / lGA50` | integer | NA50/LA50 (relative to the assembly) and NGA50/LGA50 (relative to the reference). |
| `mismatches` | integer | QUAST `# mismatches`: substitutions from the cs strings of the used alignments (decoded from the nucmer delta as show-snps does) plus mismatches of local-misassembly stretches. |
| `insertedBases, deletedBases` | integer | Total inserted / deleted bases (QUAST "Insertions" / "Deletions"). |
| `indelLengths[]` | array | Length of every indel event (consecutive single-base delta entries form one indel); `indels` = count (`# indels`), `indelsLength` (`Indels length`), `shortIndels` (`# indels (<= 5 bp)`), `longIndels` (`# indels (> 5 bp)`). |
| `editCountsAvailable` | boolean | True when every used alignment carried a delta (always with computed alignments). |
| `mismatchesPer100Kbp, indelsPer100Kbp` | number | QUAST `# mismatches per 100 kbp` / `# indels per 100 kbp` = count x 100000 / aligned assembly bases (0 if nothing aligned). |
| `uncalledBases, nsPer100Kbp` | number | QUAST `# N's` and `# N's per 100 kbp` of the analysed contigs. |
| `fragmentedMisassemblies, matchedStructuralVariations, possibleTransposableElements` | integer | QUAST `# misassemblies caused by fragmented reference`, `# possible misassemblies matched with SV`, `# possible TEs`. |
| `featuresFull, featuresPartial, featuresTotal` | integer | Genomic features completely / partially covered, and loaded. |
| `misassemblyEvents[], misassembliesGff` | array / string | Extensive misassemblies (contig, type, start, end, note) and their QUAST GFF3 lines. |
| `genomeFraction / duplicationRatio` | number | Percent of the reference covered; aligned assembly bases / aligned reference bases. |
| `...` |  | Further QUAST counters (unaligned and ambiguous contigs, aligned bases, genome size). |

## Errors

| Code | Message |
|------|---------|
| 1004 | a size threshold is negative, ambiguityScore outside [0, 1], or ambiguityUsage not none/one/all |
| 1014 | null argument, duplicate ids, an alignment naming an unknown reference/contig or outside the sequences, a reference start after its end, or an identity outside (0, 100] |

## Examples

### Example 1

```json
{"tool": "analyze_reference_alignments", "arguments": {"reference": [{"id": "r", "sequence": "A x 20000"}], "assembly": [{"id": "c", "sequence": "A x 3000"}], "alignments": [{"reference": "r", "contig": "c", "referenceStart": 1, "referenceEnd": 1500, "contigStart": 1, "contigEnd": 1500, "identity": 100}, {"reference": "r", "contig": "c", "referenceStart": 6501, "referenceEnd": 8000, "contigStart": 1501, "contigEnd": 3000, "identity": 100}], "circularReference": false}}
```

The contig's two halves align 5000 reference bases apart: 1 relocation, NA50 1500, NGA50 0, genome fraction 15 % (sequences abbreviated).
