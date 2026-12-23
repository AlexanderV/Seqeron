# bio-chromosome — tool map (47 curated tools; full index: `_generated/tools.md`)

Server: **chromosome**. Two backing classes: `ChromosomeAnalyzer.*` (cytogenetics / SV / telomere /
ploidy) and `GenomeAssemblyAnalyzer.*` (assembly QC / contiguity / gaps / completeness).
Verify schemas in `docs/mcp/tools/chromosome/<tool>.md`. GC-skew & replication-origin are on the
**analysis** server (see `bio-annotation`) — listed at the bottom for convenience.

> Coordinates: 0-based. `end` is **inclusive** for gaps, contigs, suspicious regions and depth bins, **exclusive** for bands,
> heterochromatin, centromeres and telomeric repeats. Depth-bin positions are `position / binSize`. Always confirm in the tool doc.

## Karyotype / ploidy / aneuploidy

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `analyze_karyotype` | `ChromosomeAnalyzer.AnalyzeKaryotype` | Group autosomes by base name, flag ISCN aneuploidy vs `expectedPloidyLevel` from descriptors. | `analyze_karyotype.md` |
| `detect_aneuploidy` | `ChromosomeAnalyzer.DetectAneuploidy` | Per-bin `logRatio`/`copyNumber`/`unroundedCopyNumber` from depth samples + genome median. | `detect_aneuploidy.md` |
| `identify_whole_chromosome_aneuploidy` | `ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy` | Dominant per-chromosome CN ≠ expected (2, or `expectedCopyNumbers`) covering ≥ `minFraction` → ISCN aneuploidy. | `identify_whole_chromosome_aneuploidy.md` |
| `identify_arm_level_aneuploidy` | `ChromosomeAnalyzer.IdentifyArmLevelAneuploidy` | Longest joined altered segment per arm and chromosome: ≥ 80 % gain/loss, ≥ 20 % partial (Taylor 2018). | `identify_arm_level_aneuploidy.md` |
| `detect_ploidy` | `ChromosomeAnalyzer.DetectPloidy` | Genome-wide `ploidy = round(median/expectedDiploidDepth × 2)`, clamped [1,8]. | `detect_ploidy.md` |
| `estimate_ploidy_from_segmented_depth` | `ChromosomeAnalyzer.EstimatePloidyFromSegmentedDepth` | Mean and per-bin copy numbers from segmented depth without a diploid reference depth (Ginkgo). | `estimate_ploidy_from_segmented_depth.md` |
| `calculate_bin_gc_content` | `ChromosomeAnalyzer.CalculateBinGcContent` | GC fraction of the depth bins → `binGcContent` of `detect_aneuploidy`. | `calculate_bin_gc_content.md` |

## Centromere / arm / bands / heterochromatin

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `analyze_centromere` | `ChromosomeAnalyzer.AnalyzeCentromere` | Largest region of the most abundant tandem repeat (monomer 100-200 bp) → centromere `start`/`end` + Levan type. | `analyze_centromere.md` |
| `find_centromere_candidates` | `ChromosomeAnalyzer.FindCentromereCandidates` | All candidate regions of a genome, ranked by the abundance of their tandem repeat; any species. | `find_centromere_candidates.md` |
| `arm_ratio` | `ChromosomeAnalyzer.CalculateArmRatio` | `p=centromerePos`, `q=len-pos`, `armRatio=q/p`. | `arm_ratio.md` |
| `classify_chromosome_by_arm_ratio` | `ChromosomeAnalyzer.ClassifyChromosomeByArmRatio` | long/short ratio → Metacentric…Acrocentric/Telocentric. | `classify_chromosome_by_arm_ratio.md` |
| `predict_g_bands` | `ChromosomeAnalyzer.PredictGBands` | Local vs regional GC windows → gpos100/75/50/25, gneg, acen; numbered from the given centromere. | `predict_g_bands.md` |
| `find_heterochromatin_regions` | `ChromosomeAnalyzer.FindHeterochromatinRegions` | Satellite and telomere DNA → regions named by repeat family. | `find_heterochromatin_regions.md` |

## Alpha satellite (human centromere repeats)

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `detect_alpha_satellite` | `ChromosomeAnalyzer.DetectAlphaSatellite` | Is the sequence alpha satellite? Monomer coverage and identity, AT, CENP-B boxes. | `detect_alpha_satellite.md` |
| `decompose_alpha_satellite` | `ChromosomeAnalyzer.DecomposeAlphaSatellite` | Array → monomers with strand, closest class consensus and identity. | `decompose_alpha_satellite.md` |
| `find_cenp_b_boxes` | `ChromosomeAnalyzer.FindCenpBBoxes` | 17-bp CENP-B boxes on both strands. | `find_cenp_b_boxes.md` |
| `detect_higher_order_repeat` | `ChromosomeAnalyzer.DetectHigherOrderRepeat` | Dominant HOR period of an array. | `detect_higher_order_repeat.md` |
| `annotate_higher_order_repeats` | `ChromosomeAnalyzer.AnnotateHigherOrderRepeats` | Every HOR of an array, nested and cascading ones included. | `annotate_higher_order_repeats.md` |
| `find_higher_order_repeat_copies` | `ChromosomeAnalyzer.FindHigherOrderRepeatCopies` | Copies of one HOR and how each differs from the canonical unit. | `find_higher_order_repeat_copies.md` |
| `assign_suprachromosomal_family` | `ChromosomeAnalyzer.AssignSuprachromosomalFamily` | Family SF1-SF17, SF01, SF02 of an array. | `assign_suprachromosomal_family.md` |

## Telomere

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `analyze_telomeres` | `ChromosomeAnalyzer.AnalyzeTelomeres` | Scan both ends for TTAGGG/CCCTAA tracts → present? length? critically short? | `analyze_telomeres.md` |
| `find_interstitial_telomeric_repeats` | `ChromosomeAnalyzer.FindInterstitialTelomericRepeats` | Telomere-repeat arrays away from the ends, both strands. | `find_interstitial_telomeric_repeats.md` |
| `estimate_telomere_length_from_ts_ratio` | `ChromosomeAnalyzer.EstimateTelomereLengthFromTSRatio` | qPCR T/S ratio → length via reference scaling. | `estimate_telomere_length_from_ts_ratio.md` |
| `estimate_cell_divisions_from_telomere_length` | `ChromosomeAnalyzer.EstimateCellDivisionsFromTelomereLength` | Replicative divisions from telomere shortening. | `estimate_cell_divisions_from_telomere_length.md` |

## Synteny / structural rearrangements

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `find_synteny_blocks` | `ChromosomeAnalyzer.FindSyntenyBlocks` | Ortholog pairs → collinear blocks (≥ `minGenes`, `maxGap` Mb) + strand. | `find_synteny_blocks.md` |
| `find_collinear_blocks` | `ChromosomeAnalyzer.FindCollinearBlocks` | MCScanX blocks between two genomes: score, E-value, gene pairs; gaps counted in genes. | `find_collinear_blocks.md` |
| `find_collinear_blocks_within_genome` | `ChromosomeAnalyzer.FindCollinearBlocksWithinGenome` | MCScanX blocks inside one genome: duplicated segments. | `find_collinear_blocks_within_genome.md` |
| `align_collinear_blocks` | `ChromosomeAnalyzer.AlignCollinearBlocks` | All blocks beside every gene → duplication depth. | `align_collinear_blocks.md` |
| `find_tandem_pairs` | `ChromosomeAnalyzer.FindTandemPairs` | Homologous pairs that are direct neighbours. | `find_tandem_pairs.md` |
| `detect_rearrangements` | `ChromosomeAnalyzer.DetectRearrangements` | Blocks of all chromosomes → inversion / translocation / duplication / deletion / insertion regions (SyRI model). | `detect_rearrangements.md` |
| `find_syntenic_blocks_assemblies` | `GenomeAssemblyAnalyzer.FindSyntenicBlocks` | K-mer-anchored collinear blocks between two assemblies (≥ `minBlockSize`), orientation flags. | `find_syntenic_blocks_assemblies.md` |

## Assembly QC — contiguity / gaps / completeness

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `assembly_statistics` | `GenomeAssemblyAnalyzer.CalculateStatistics` | N50/L50, N90/L90, GC, largest/mean/median, gap counts/lengths. | `assembly_statistics.md` |
| `nx_statistics` | `GenomeAssemblyAnalyzer.CalculateNx` | Nx/Lx at one `threshold%` from **descending-sorted lengths + totalLength**. | `nx_statistics.md` |
| `nx_curve` | `GenomeAssemblyAnalyzer.CalculateNxCurve` | Nx/Lx across thresholds (default deciles 10…90). | `nx_curve.md` |
| `au_n` | `GenomeAssemblyAnalyzer.CalculateAuN` | Threshold-free contiguity `auN = Σlᵢ²/Σlᵢ`. | `au_n.md` |
| `length_distribution` | `GenomeAssemblyAnalyzer.CalculateLengthDistribution` | Bucket lengths into size bins. | `length_distribution.md` |
| `find_gaps` | `GenomeAssemblyAnalyzer.FindGaps` | Maximal N-runs ≥ `minGapLength` → `[start,end]` + length class. | `find_gaps.md` |
| `gap_distribution` | `GenomeAssemblyAnalyzer.AnalyzeGapDistribution` | Gap count, mean/median/max, per-type counts. | `gap_distribution.md` |
| `extract_contigs` | `GenomeAssemblyAnalyzer.ExtractContigs` | Split scaffolds at N-runs → `{id}_contig{n}` ≥ `minContigLength`. | `extract_contigs.md` |
| `analyze_scaffolds` | `GenomeAssemblyAnalyzer.AnalyzeScaffolds` | Scaffold→contig breakdown with gap runs ≥ `minGapLength`. | `analyze_scaffolds.md` |
| `assess_completeness` | `GenomeAssemblyAnalyzer.AssessCompleteness` | Marker-gene (BUSCO-like) complete/duplicated/fragmented/missing. | `assess_completeness.md` |
| `estimate_completeness_from_kmers` | `GenomeAssemblyAnalyzer.EstimateCompletenessFromKmers` | K-mer spectrum → completeness / coverage peak (auto if `expectedCoverage=0`). | `estimate_completeness_from_kmers.md` |
| `local_quality` | `GenomeAssemblyAnalyzer.CalculateLocalQuality` | Per-window GC / N-count / 4-mer linguistic complexity. | `local_quality.md` |
| `find_suspicious_regions` | `GenomeAssemblyAnalyzer.FindSuspiciousRegions` | Windows with GC deviating > `gcDeviation` from global or low complexity. | `find_suspicious_regions.md` |
| `find_tandem_repeats` | `GenomeAssemblyAnalyzer.FindTandemRepeats` | Tandem arrays (unit `minUnitLength`–`maxUnitLength`, ≥ `minCopies`) + purity. | `find_tandem_repeats.md` |
| `find_repetitive_regions` | `GenomeAssemblyAnalyzer.FindRepetitiveRegions` | K-mers recurring ≥ `minCopies`, merged within `windowSize`. | `find_repetitive_regions.md` |
| `repeat_content` | `GenomeAssemblyAnalyzer.CalculateRepeatContent` | Total repeat bp × 100 / genomeLength, grouped by `repeatClass`. | `repeat_content.md` |
| `compare_assemblies` | `GenomeAssemblyAnalyzer.CompareAssemblies` | Shared-k-mer fractions + identity proxy (structural counts reported 0). | `compare_assemblies.md` |

## Off-server (analysis) — GC-skew & replication origin (use via `bio-annotation`)

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `gc_skew` | `GcSkewCalculator.CalculateGcSkew` | (G−C)/(G+C) skew. | `docs/mcp/tools/analysis/gc_skew.md` |
| `cumulative_gc_skew` | `GcSkewCalculator.CalculateCumulativeGcSkew` | Running cumulative skew (min→origin, max→terminus). | `docs/mcp/tools/analysis/cumulative_gc_skew.md` |
| `windowed_gc_skew` | `GcSkewCalculator.CalculateWindowedGcSkew` | Sliding-window skew profile. | `docs/mcp/tools/analysis/windowed_gc_skew.md` |
| `predict_replication_origin` | `GcSkewCalculator.PredictReplicationOrigin` | Origin/terminus from cumulative-skew extrema. | `docs/mcp/tools/analysis/predict_replication_origin.md` |
