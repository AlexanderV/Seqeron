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

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ReferenceMisassembly.cs#L316](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ReferenceMisassembly.cs#L316)
- Algorithm: [Assembly_Comparison.md](../../../algorithms/Assembly/Assembly_Comparison.md) section 6.3 (QUAST reference-based evaluation)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | array | Yes | Reference sequences (id, sequence). |
| `assembly` | array | Yes | Assembly contigs/scaffolds (id, sequence). |
| `alignments` | array | Yes | Alignments {reference, contig, referenceStart, referenceEnd, contigStart, contigEnd, identity}. |
| `extensiveMisassemblySize` | integer | No | QUAST `--extensive-mis-size` (default 1000; 7000 with `large`); must be at least `localMisassemblySize` and `fragmentedMaxIndent`. |
| `localMisassemblySize` | integer | No | QUAST `--local-mis-size` (default 200); above 5 and at most `extensiveMisassemblySize`. |
| `scaffoldGapMaxSize` | integer | No | QUAST --scaffold-gap-max-size. (default: 10000) |
| `minAlignment` | integer | No | QUAST `--min-alignment` (default 65; 500 with `large`). |
| `minIdentity` | number | No | QUAST `--min-identity` in percent, in [80, 100] (default 95). |
| `circularReference` | boolean | No | Treat references as circular (QUAST prokaryote default). (default: True) |
| `strictNA` | boolean | No | QUAST --strict-NA: local misassemblies also break aligned blocks. (default: False) |
| `unalignedPartSize` | integer | No | QUAST `--unaligned-part-size` (`qconfig.unaligned_part_size`, default 500): a contig with an unaligned non-N part of at least this length is partially unaligned. |
| `unalignedMisassemblyThreshold` | number | No | QUAST `unaligned_mis_threshold` (default 0.5, in [0, 1]): a misassembled contig aligned below this fraction counts as unaligned, not misassembled. |
| `nsBreakThreshold` | integer | No | QUAST `Ns_break_threshold` (default 10): an N run of at least this length is a scaffold gap. |
| `ambiguityUsage` | string | No | QUAST `--ambiguity-usage` none, one or all (default one; all whenever `ambiguityScore` is given): contigs with several equally good alignments/sets are skipped, use only the best, or use all of them. |
| `ambiguityScore` | number | No | QUAST `--ambiguity-score` in [0.8, 1] (default 0.99). As in QUAST (options_parser.py), giving it, with any value, sets the ambiguity usage to all (see `keepAmbiguityUsage`). |
| `large` | boolean | No | QUAST `--large` (QUAST-LG preset, `qconfig.large_genome`): extensive size 7000 (`LARGE_EXTENSIVE_MIS_THRESHOLD`), min alignment 500 (`LARGE_MIN_ALIGNMENT`), min contig 3000 (`LARGE_MIN_CONTIG`), linear references (`prokaryote = False`) and the possible-transposable-element rule (`detect_potential_mge`); a parameter that is given overrides the preset. |
| `minContig` | integer | No | QUAST `--min-contig`: contigs shorter than this are dropped before the analysis (default 0 = none, 3000 with `large`; QUAST 500). |
| `fragmented` | boolean | No | QUAST `--fragmented`: the reference may be fragmented; a translocation whose alignments lie within `fragmentedMaxIndent` of the fragment ends is no misassembly (counted in `fragmentedMisassemblies` when both border gaps are 0; disables `circularReference`). |
| `fragmentedMaxIndent` | integer | No | QUAST `--fragmented-max-indent` (default 200); in [0, `extensiveMisassemblySize`]. |
| `svBed` | string | No | QUAST `--sv-bed`: text of a tab-separated `chr1 start1 end1 chr2 start2 end2 type` file; extensive misassemblies matching a variation (confidence interval 100, 250 for `QuastDEL`) are counted in `matchedStructuralVariations`. |
| `features` | string | No | QUAST `-g/--features`: text of a GFF / BED / TXT feature file; the report gets `featuresFull` / `featuresPartial` / `featuresTotal` (genome_analyzer.py). |
| `featureType` | string | No | Feature type to take from a GFF features file (default all). |
| `featureFormat` | string | No | auto (QUAST detection: TXT then GFF), gff, bed or txt. |
| `featureMinOverlap` | integer | No | QUAST `min_gene_overlap` (default 100): minimum overlap of a partially covered feature. |
| `keepAmbiguityUsage` | boolean | No | Non-QUAST mode: a given `ambiguityScore` leaves `ambiguityUsage` as requested (default false = QUAST). |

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
| 1004 | an option outside QUAST bounds (minIdentity [80, 100], ambiguityScore [0.8, 1], localMisassemblySize above 5 and at most extensiveMisassemblySize, fragmentedMaxIndent in [0, extensiveMisassemblySize]), a negative size threshold, or ambiguityUsage not none/one/all |
| 1014 | null argument, duplicate ids, an alignment naming an unknown reference/contig or outside the sequences, a reference start after its end, or an identity outside (0, 100] |

## Examples

### Example 1: Relocation

**Tool Call:**
```json
{
  "tool": "analyze_reference_alignments",
  "arguments": {
    "reference": [
      {
        "id": "r",
        "sequence": "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
      }
    ],
    "assembly": [
      {
        "id": "c",
        "sequence": "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
      }
    ],
    "alignments": [
      {
        "reference": "r",
        "contig": "c",
        "referenceStart": 1,
        "referenceEnd": 300,
        "contigStart": 1,
        "contigEnd": 300,
        "identity": 100
      },
      {
        "reference": "r",
        "contig": "c",
        "referenceStart": 1601,
        "referenceEnd": 1900,
        "contigStart": 301,
        "contigEnd": 600,
        "identity": 100
      }
    ],
    "circularReference": false
  }
}
```

**Response:**
```json
{
  "relocations": 1,
  "translocations": 0,
  "inversions": 0,
  "localMisassemblies": 0,
  "scaffoldGapsExtensive": 0,
  "scaffoldGapsLocal": 0,
  "scaffoldRelocations": 0,
  "scaffoldTranslocations": 0,
  "scaffoldInversions": 0,
  "misassembledContigs": 1,
  "misassembledContigsLength": 600,
  "misassemblyInternalOverlap": 0,
  "unalignedContigs": 0,
  "partiallyUnalignedContigs": 0,
  "unalignedBases": 0,
  "ambiguousContigs": 0,
  "alignedBlockLengths": [300, 300],
  "alignedAssemblyBases": 600,
  "alignedReferenceBases": 600,
  "genomeSize": 4000,
  "genomeFraction": 15,
  "duplicationRatio": 1,
  "nA50": 300,
  "lA50": 1,
  "ngA50": 0,
  "lgA50": 0,
  "ambiguousContigsLength": 0,
  "ambiguousExtraBases": 0,
  "mismatches": 0,
  "insertedBases": 0,
  "deletedBases": 0,
  "indelLengths": [],
  "editCountsAvailable": false,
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
  "misassemblyEvents": [{"contig": "c", "type": "relocation", "start": 300, "end": 301, "note": "inconsistency is 1300"}],
  "interspeciesTranslocations": 0,
  "scaffoldInterspeciesTranslocations": 0,
  "potentiallyMisassembledContigs": 0,
  "possibleMisassemblies": 0,
  "extensiveMisassemblies": 1,
  "indels": 0,
  "indelsLength": 0,
  "shortIndels": 0,
  "longIndels": 0,
  "featuresCovered": 0,
  "misassembliesGff": "c\tQUAST\tpossible_assembly_error\t300\t301\t.\t.\t.\tName=Extensive misassembly;type=relocation;Note=inconsistency is 1300\n"
}
```

The contig's two halves align 1300 reference bases apart: 1 relocation, NA50 300, NGA50 0, genome fraction 15 %.

