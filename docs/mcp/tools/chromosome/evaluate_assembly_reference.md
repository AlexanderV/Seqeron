# evaluate_assembly_reference

QUAST reference-based assembly evaluation: misassembly classes, NA50/NGA50, genome fraction, duplication ratio.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `evaluate_assembly_reference` |
| **Method ID** | `GenomeAssemblyAnalyzer.AnalyzeReferenceAlignments` |
| **Version** | 1.1.0 |
| **Stability** | Stable |

## Description

Port of ablab/quast `analyze_contigs.py` / `analyze_misassemblies.py` / `best_set_selection.py` / `aligned_stats.py`. Alignments are those of the nucmer pipeline of the assembly against the reference including anchor extension, as QUAST always runs it (real block identity, `GenomeAssemblyAnalyzer.FindReferenceAlignments`; `extend: false` = explicit no-extension mode with MUM-cluster blocks of identity 100) unless `alignments` are supplied in QUAST coordinates (1-based; `contigStart > contigEnd` = reverse strand). Consecutive alignments of a contig are classified: translocation (different reference sequences), relocation (|inconsistency| > `extensiveMisassemblySize`), inversion (different strands), local misassembly, or a scaffold-gap size error (>= 10 N, |inconsistency| <= `scaffoldGapMaxSize`; not a misassembly). Aligned blocks (contigs cut at extensive misassemblies) give NA50/LA50 (against the assembly length) and NGA50/LGA50 (against the reference length); 0 = not reached (QUAST `None`). Defaults are `quast_libs/qconfig.py`.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.ReferenceMisassembly.cs#L316](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ReferenceMisassembly.cs#L316)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | array | Yes | Reference sequences `{ id, sequence }`. |
| `assembly` | array | Yes | Contigs/scaffolds `{ id, sequence }`. |
| `alignments` | array | No | `{ reference, contig, referenceStart, referenceEnd, contigStart, contigEnd, identity }`; omitted = nucmer-model blocks. |
| `extensiveMisassemblySize` | integer | No | QUAST `--extensive-mis-size` (default 1000; 7000 with `large`); must be at least `localMisassemblySize` and `fragmentedMaxIndent`. |
| `localMisassemblySize` | integer | No | QUAST `--local-mis-size` (default 200); above 5 and at most `extensiveMisassemblySize`. |
| `scaffoldGapMaxSize` | integer | No | QUAST `--scaffold-gap-max-size` (default 10000). |
| `minAlignment` | integer | No | QUAST `--min-alignment` (default 65; 500 with `large`). |
| `minIdentity` | number | No | QUAST `--min-identity` in percent, in [80, 100] (default 95). |
| `circularReference` | boolean | No | Circular references (QUAST prokaryote default true). |
| `strictNA` | boolean | No | QUAST `--strict-NA`. |
| `unalignedPartSize` | integer | No | QUAST `--unaligned-part-size` (`qconfig.unaligned_part_size`, default 500): a contig with an unaligned non-N part of at least this length is partially unaligned. |
| `unalignedMisassemblyThreshold` | number | No | QUAST `unaligned_mis_threshold` (default 0.5, in [0, 1]): a misassembled contig aligned below this fraction counts as unaligned, not misassembled. |
| `nsBreakThreshold` | integer | No | QUAST `Ns_break_threshold` (default 10): an N run of at least this length is a scaffold gap. |
| `extend` | boolean | No | Use the full nucmer pipeline with anchor extension (`nucmer_align_assemblies`) so every alignment carries its real identity and `minIdentity` is effective (default true, as QUAST <= 4.x runs nucmer with extension (QUAST >= 5 uses minimap2; both give real identity); false = `nucmer --noextend` mode, MUM-cluster blocks with identity 100). Ignored when `alignments` are supplied. |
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
| `relocations`, `translocations`, `inversions` | integer | Extensive misassembly classes. |
| `localMisassemblies` | integer | Local misassemblies. |
| `scaffoldGapsExtensive`, `scaffoldGapsLocal` | integer | Scaffold-gap size errors. |
| `scaffoldRelocations`, `scaffoldTranslocations`, `scaffoldInversions` | integer | Extensive misassemblies whose gap is an N run. |
| `misassembledContigs`, `misassembledContigsLength`, `misassemblyInternalOverlap` | integer | QUAST contig-level counts. |
| `unalignedContigs`, `partiallyUnalignedContigs`, `unalignedBases`, `ambiguousContigs` | integer | Unaligned / ambiguous statistics. |
| `alignedBlockLengths[]` | array | Aligned block lengths, descending. |
| `alignedAssemblyBases`, `alignedReferenceBases`, `genomeSize` | integer | Aligned bases and reference length without N. |
| `genomeFraction` | number | Percent. |
| `duplicationRatio` | number | QUAST duplication ratio. |
| `nA50`, `lA50`, `nGA50`, `lGA50` | integer | Aligned-block N50/L50 and NGA50/LGA50. |
| `mismatches` | integer | QUAST `# mismatches`: substitutions from the cs strings of the used alignments (decoded from the nucmer delta as show-snps does) plus mismatches of local-misassembly stretches. |
| `insertedBases, deletedBases` | integer | Total inserted / deleted bases (QUAST "Insertions" / "Deletions"). |
| `indelLengths[]` | array | Length of every indel event (consecutive single-base delta entries form one indel); `indels` = count (`# indels`), `indelsLength` (`Indels length`), `shortIndels` (`# indels (<= 5 bp)`), `longIndels` (`# indels (> 5 bp)`). |
| `editCountsAvailable` | boolean | True when every used alignment carried a delta (always with computed alignments). |
| `mismatchesPer100Kbp, indelsPer100Kbp` | number | QUAST `# mismatches per 100 kbp` / `# indels per 100 kbp` = count x 100000 / aligned assembly bases (0 if nothing aligned). |
| `uncalledBases, nsPer100Kbp` | number | QUAST `# N's` and `# N's per 100 kbp` of the analysed contigs. |
| `fragmentedMisassemblies, matchedStructuralVariations, possibleTransposableElements` | integer | QUAST `# misassemblies caused by fragmented reference`, `# possible misassemblies matched with SV`, `# possible TEs`. |
| `featuresFull, featuresPartial, featuresTotal` | integer | Genomic features completely / partially covered, and loaded. |
| `misassemblyEvents[], misassembliesGff` | array / string | Extensive misassemblies (contig, type, start, end, note) and their QUAST GFF3 lines. |

## Errors

| Code | Message |
|------|---------|
| 1004 | an option outside QUAST bounds (minIdentity [80, 100], ambiguityScore [0.8, 1], localMisassemblySize above 5 and at most extensiveMisassemblySize, fragmentedMaxIndent in [0, extensiveMisassemblySize]), a negative size threshold, or ambiguityUsage not none/one/all |
| 1001 | Reference cannot be null / Assembly cannot be null / Size thresholds must be non-negative |

## Example

Reference 20 000 bp, contig 3000 bp, alignments `1-1500 -> 1-1500` and `6501-8000 -> 1501-3000`, `circularReference` false: `relocations` 1, `alignedBlockLengths` [1500, 1500], `nA50` 1500, `genomeFraction` 15, `duplicationRatio` 1.
