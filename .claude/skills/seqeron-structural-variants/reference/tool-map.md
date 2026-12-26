# seqeron-structural-variants — tool map (all 13)

Server: **annotation**. One backing class: `StructuralVariantAnalyzer.*`.
This skill is **not** in `domain-map.json`, so it has **no** generated `_generated/tools.md` —
**this curated map is the index.** Verify schemas in `docs/mcp/tools/annotation/<tool>.md`.

> Coordinates: positions are genomic; SV `Start/End` and probe/breakpoint positions follow the tool
> docs (confirm 0- vs 1-based per doc). Copy number is an integer per segment
> (`round(2·2^meanLogR)`, not capped). Genotype qualities (GQ) cap at 200. Always confirm exact I/O in
> the tool doc.

## Paired-end (discordant) evidence

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `find_discordant_pairs` | `StructuralVariantAnalyzer.FindDiscordantPairs` | Flag read pairs inconsistent with the library: interchromosomal (translocation), insert size outside `mean ± 3·sd` (del/ins), non-FR orientation (inv/dup), or above the optional `maxInsertSize`. Concordant FR pairs excluded. O(n). | `find_discordant_pairs.md` |
| `cluster_discordant_pairs` | `StructuralVariantAnalyzer.ClusterDiscordantPairs` | BreakDancerMax region linking over the discordant pairs (window `clusterDistance`, ≥ `minSupport` pairs); SV type = majority signature, `quality` = BreakDancer score. | `cluster_discordant_pairs.md` |

## Split-read evidence + breakpoint

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `detect_svs` | `StructuralVariantAnalyzer.DetectSVs` | BreakDancerMax on ALL read pairs of one or several libraries: score against the concordant background, per-library (or per-BAM) support and copy number, allele frequency; optional MAPQ filter and translocation-only mode. | `detect_svs.md` |
| `find_split_reads` | `StructuralVariantAnalyzer.FindSplitReads` | Parse CIGAR soft-clips (`S`) ≥ `minClipLength`; emit alignment start, junction coordinate, clip side, clip length, clipped sequence. | `find_split_reads.md` |
| `cluster_split_reads` | `StructuralVariantAnalyzer.ClusterSplitReads` | Group split reads by chromosome, clip side and junction (gap ≤ `clusterDistance`); breakpoint per cluster ≥ `minSupport`; position = mean junction, quality = supporting reads. | `cluster_split_reads.md` |
| `call_structural_variants` | `StructuralVariantAnalyzer.CallStructuralVariants` | DELLY 2.8.5 short-read calling of one sample: paired-end clusters merged with assembled split-read calls, genotyped (GT/PL/GQ, DR/DV/RR/RV), calls with < 2 variant observations dropped. Needs SEQ + mate fields. | `call_structural_variants.md` |
| `find_split_read_breakpoints` | `StructuralVariantAnalyzer.FindSplitReadBreakpoints` | DELLY split-read method: typed two-sided breakpoints (DEL/DUP/INV/INS/TRA) from primary + supplementary alignment records; quality = mean MAPQ. With `referenceSequences` (and record `sequence`): DELLY consensus assembly, base-exact calls + `assemblies[]`, quality = median MAPQ. | `find_split_read_breakpoints.md` |
| `assemble_breakpoint_sequence` | `StructuralVariantAnalyzer.AssembleBreakpointSequence` | Overlap-layout-consensus of the clipped sequences (`minOverlap`); longest contig, `null` without sequences. | `assemble_breakpoint_sequence.md` |
| `find_microhomology` | `StructuralVariantAnalyzer.FindMicrohomology` | Longest (≤ `maxLength`) sequence that is both a suffix of `leftFlank` and a prefix of `rightFlank`; case-insensitive, upper-cased result. MMBIR/MMEJ signature. | `find_microhomology.md` |

## Read-depth copy number

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `segment_copy_number` | `StructuralVariantAnalyzer.SegmentCopyNumber` | Circular binary segmentation (DNAcopy `segment()` port, hybrid p-values, seeded; optional weights). Reports span, mean logR, `copyNumber = round(2·2^meanLogR)` by default, or CNVkit `call -m clonal` for `ploidy` / `purity` / `sampleSex` / `maleReference` / `diploidParXGenome` (purity < 1 rescales logR and BAF), mirrored-median BAF, probeCount. No segment is dropped. | `segment_copy_number.md` |
| `identify_cnvs` | `StructuralVariantAnalyzer.IdentifyCNVs` | Segments with copyNumber ≠ `normalCopyNumber` → **Deletion** (below) / **Duplication** (above); optional `minLength` (default 0); with `ploidy` / `sampleSex` the baseline is the expected copy number per chromosome. id `CNV1…`, length `End − Start + 1`, quality = supportingReads = probeCount. | `identify_cnvs.md` |

## SV post-processing

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `genotype_sv` | `StructuralVariantAnalyzer.GenotypeSV` | SVTyper `bayes_gt` genotype from `refReads` / `altReads`; GQ ≤ 200; `./.` only when both are 0 (`totalReads` is informational, optional). | `genotype_sv.md` |
| `filter_svs` | `StructuralVariantAnalyzer.FilterSVs` | Keep SVs with quality ≥ `minQuality` and support ≥ `minSupport` (both 0 = off by default: scales differ between callers) and length in `[minLength, maxLength]` (translocations exempt). | `filter_svs.md` |
| `merge_overlapping_svs` | `StructuralVariantAnalyzer.MergeOverlappingSVs` | Same type and chromosome(s), reciprocal overlap ≥ `overlapFraction` (0, 1]; translocations within `maxBreakendDistance`, breakend order ignored. Union span, first id, summed support, max quality; `length` as in the median-start member. | `merge_overlapping_svs.md` |
| `annotate_svs` | `StructuralVariantAnalyzer.AnnotateSVs` | Overlapped genes and exons (`GENE:exonN`), VEP structural-variant consequence terms; `functionalImpact` = VEP IMPACT (HIGH / MODIFIER). `isPathogenic` is always false (not assessed), `populationFrequency` 0. | `annotate_svs.md` |

## Envelope

- **No guarded unit.** `docs/Validation/LIMITATIONS.md` has **no** SV/CNV row; Test-Unit IDs
  `SV-DETECT-001`, `SV-BREAKPOINT-001`, `SV-CNV-001` do not appear there. Nothing throws a
  `SeqeronLimitationException` — do not fabricate a STOP rule. Model floors: split-read calls are
  re-aligned against the reference only when `find_split_read_breakpoints` gets `referenceSequences`
  (`assemble_breakpoint_sequence` is overlap-layout-consensus of the clipped sequences);
  CNV calling is CBS with no purity model. See
  [`docs/Validation/LIMITATIONS.md`](../../../../docs/Validation/LIMITATIONS.md) and the envelope
  note in [`../SKILL.md`](../SKILL.md).

## Not a tool here (route elsewhere)

- **Tumor allele-specific / major-minor copy number, ASCAT purity-ploidy, LOH/HRD, clonal structure**
  → [`seqeron-oncology`](../../seqeron-oncology/SKILL.md) (C#-API only). `segment_copy_number` here is
  single-copy-number, germline-diploid, no purity model.
- **Chromosome-arm / whole-chromosome amplification-deletion, aneuploidy (trisomy/monosomy), karyotype,
  band-scale rearrangements** → [`bio-chromosome`](../../bio-chromosome/SKILL.md). CNVs here are focal
  segment-level, not arm-scale ploidy.
- **SNP / indel calling (base-level ref-vs-query variants), VEP-like effect, ACMG classification**
  → [`bio-annotation`](../../bio-annotation/SKILL.md). This skill is large rearrangements from read
  signatures, not base-resolution variant calling.
