# show_tiling

Analyze karyotype from chromosome data; reports total/autosome counts, sex chromosomes, ploidy and aneuploidy abnormalities (ISCN nomenclature).")]
    public static SourceCa.Karyotype AnalyzeKaryotype(
        [Description("Chromosomes (name, length, isSexChromosome).")] IReadOnlyList<ChromosomeInput> chromosomes,
        [Description("Expected ploidy level (default 2).")] int expectedPloidyLevel = 2)
    {
        if (chromosomes is null)
            throw new ArgumentException("Chromosomes cannot be null", nameof(chromosomes));
        if (expectedPloidyLevel <= 0)
            throw new ArgumentException("Expected ploidy level must be positive", nameof(expectedPloidyLevel));

        var tuples = chromosomes.Select(c => (c.Name, c.Length, c.IsSexChromosome));
        return SourceCa.AnalyzeKaryotype(tuples, expectedPloidyLevel);
    }

    [McpServerTool(Name = "detect_ploidy", Title = "Ploidy — Detect from depth", ReadOnly = true)]
    [Description("Detect ploidy level from normalized read depth values; returns ploidy and confidence.")]
    public static PloidyResult DetectPloidy(
        [Description("Normalized read depths.")] IReadOnlyList<double> normalizedDepths,
        [Description("Expected diploid depth (default 1.0).")] double expectedDiploidDepth = 1.0)
    {
        if (normalizedDepths is null)
            throw new ArgumentException("Normalized depths cannot be null", nameof(normalizedDepths));
        if (expectedDiploidDepth <= 0)
            throw new ArgumentException("Expected diploid depth must be positive", nameof(expectedDiploidDepth));

        var (ploidy, confidence) = SourceCa.DetectPloidy(normalizedDepths, expectedDiploidDepth);
        return new PloidyResult(ploidy, confidence);
    }

    [McpServerTool(Name = "analyze_telomeres", Title = "Telomeres — Analyze ends", ReadOnly = true)]
    [Description("Analyze 5'/3' telomere repeat tracts on a chromosome sequence; reports lengths, repeat purity, and whether critically short.")]
    public static SourceCa.TelomereResult AnalyzeTelomeres(
        [Description("Chromosome name.")] string chromosomeName,
        [Description("Chromosome sequence.")] string sequence,
        [Description("Telomere repeat unit (default TTAGGG, vertebrate).")] string telomereRepeat = "TTAGGG",
        [Description("End-region search length in bp (default 10000).")] int searchLength = 10000,
        [Description("Minimum length to call a telomere present (default 500).")] int minTelomereLength = 500,
        [Description("Critical telomere shortening threshold (default 3000).")] int criticalLength = 3000)
    {
        if (string.IsNullOrEmpty(chromosomeName))
            throw new ArgumentException("Chromosome name cannot be null or empty", nameof(chromosomeName));
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (string.IsNullOrEmpty(telomereRepeat))
            throw new ArgumentException("Telomere repeat cannot be null or empty", nameof(telomereRepeat));
        if (searchLength <= 0)
            throw new ArgumentException("Search length must be positive", nameof(searchLength));

        return SourceCa.AnalyzeTelomeres(chromosomeName, sequence, telomereRepeat, searchLength, minTelomereLength, criticalLength);
    }

    [McpServerTool(Name = "estimate_telomere_length_from_ts_ratio", Title = "Telomeres — Length from qPCR T/S ratio", ReadOnly = true)]
    [Description("Estimate telomere length in bp from a qPCR Telomere/Single-copy gene (T/S) ratio against a reference.")]
    public static TelomereLengthEstimate EstimateTelomereLengthFromTsRatio(
        [Description("Sample T/S ratio.")] double tsRatio,
        [Description("Reference T/S ratio (default 1.0).")] double referenceRatio = 1.0,
        [Description("Telomere length corresponding to reference ratio in bp (default 7000).")] double referenceLength = 7000)
    {
        if (referenceRatio <= 0)
            throw new ArgumentException("Reference ratio must be positive", nameof(referenceRatio));
        if (referenceLength <= 0)
            throw new ArgumentException("Reference length must be positive", nameof(referenceLength));

        return new(SourceCa.EstimateTelomereLengthFromTSRatio(tsRatio, referenceRatio, referenceLength));
    }

    [McpServerTool(Name = "analyze_centromere", Title = "Centromere — Analyze", ReadOnly = true)]
    [Description("Locate the centromere region by alpha-satellite-like repeat content and classify its type per Levan et al. (1964).")]
    public static SourceCa.CentromereResult AnalyzeCentromere(
        [Description("Chromosome name.")] string chromosomeName,
        [Description("Chromosome sequence.")] string sequence,
        [Description("Scan window size in bp (default 100000).")] int windowSize = 100000,
        [Description("Minimum alpha-satellite-like content (default 0.3).")] double minAlphaSatelliteContent = 0.3)
    {
        if (string.IsNullOrEmpty(chromosomeName))
            throw new ArgumentException("Chromosome name cannot be null or empty", nameof(chromosomeName));
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (windowSize is <= 0)
            throw new ArgumentException("Window size must be positive", nameof(windowSize));
        if (minAlphaSatelliteContent is < 0 or > 1)
            throw new ArgumentException("Minimum alpha-satellite content must be in [0, 1]", nameof(minAlphaSatelliteContent));

        return SourceCa.AnalyzeCentromere(chromosomeName, sequence, windowSize, minAlphaSatelliteContent);
    }

    [McpServerTool(Name = "predict_g_bands", Title = "Cytogenetic — Predict G-bands", ReadOnly = true)]
    [Description("Predict cytogenetic G-band pattern from sequence GC content (gpos100/gpos50/gneg, simplified).")]
    public static CytogeneticBandsResult PredictGBands(
        [Description("Chromosome name.")] string chromosomeName,
        [Description("Chromosome sequence.")] string sequence,
        [Description("Band size in bp (default 5,000,000).")] int bandSize = 5000000,
        [Description("GC threshold for dark band (default 0.37).")] double darkBandGcThreshold = 0.37,
        [Description("GC threshold for light band (default 0.45).")] double lightBandGcThreshold = 0.45)
    {
        if (string.IsNullOrEmpty(chromosomeName))
            throw new ArgumentException("Chromosome name cannot be null or empty", nameof(chromosomeName));
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (bandSize <= 0)
            throw new ArgumentException("Band size must be positive", nameof(bandSize));

        return new(SourceCa.PredictGBands(chromosomeName, sequence, bandSize, darkBandGcThreshold, lightBandGcThreshold).ToList());
    }

    [McpServerTool(Name = "find_heterochromatin_regions", Title = "Heterochromatin — Find regions", ReadOnly = true)]
    [Description("Identify heterochromatin regions by k-mer repeat content; classifies as Telomeric, Centromeric, or Constitutive.")]
    public static HeterochromatinRegionsResult FindHeterochromatinRegions(
        [Description("Chromosome sequence.")] string sequence,
        [Description("Window size in bp (default 100000).")] int windowSize = 100000,
        [Description("Minimum repeat content fraction (default 0.5).")] double minRepeatContent = 0.5)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (windowSize <= 0)
            throw new ArgumentException("Window size must be positive", nameof(windowSize));

        return new(SourceCa.FindHeterochromatinRegions(sequence, windowSize, minRepeatContent)
            .Select(r => new HeterochromatinRegion(r.Start, r.End, r.Type))
            .ToList());
    }

    [McpServerTool(Name = "find_synteny_blocks", Title = "Synteny — From orthologs", ReadOnly = true)]
    [Description("Identify collinear synteny blocks between two genomes from a list of ortholog gene pairs.")]
    public static SyntenyBlocksResult FindSyntenyBlocks(
        [Description("Ortholog gene pairs across the two genomes.")] IReadOnlyList<OrthologPair> orthologPairs,
        [Description("Minimum genes per block (default 3).")] int minGenes = 3,
        [Description("Maximum gap between consecutive genes in Mb (default 10).")] int maxGap = 10)
    {
        if (orthologPairs is null)
            throw new ArgumentException("Ortholog pairs cannot be null", nameof(orthologPairs));
        if (minGenes <= 0)
            throw new ArgumentException("Minimum genes must be positive", nameof(minGenes));

        var tuples = orthologPairs.Select(p =>
            (p.Chr1, p.Start1, p.End1, p.Gene1, p.Chr2, p.Start2, p.End2, p.Gene2));
        return new(SourceCa.FindSyntenyBlocks(tuples, minGenes, maxGap).ToList());
    }

    [McpServerTool(Name = "detect_rearrangements", Title = "Rearrangements — Detect from synteny", ReadOnly = true)]
    [Description("Detect chromosomal rearrangements (inversions, translocations, deletions, duplications) from synteny blocks.")]
    public static RearrangementsResult DetectRearrangements(
        [Description("Synteny blocks (typically from find_synteny_blocks).")] IReadOnlyList<SourceCa.SyntenyBlock> syntenyBlocks)
    {
        if (syntenyBlocks is null)
            throw new ArgumentException("Synteny blocks cannot be null", nameof(syntenyBlocks));

        return new(SourceCa.DetectRearrangements(syntenyBlocks).ToList());
    }

    [McpServerTool(Name = "detect_aneuploidy", Title = "Aneuploidy — Detect from depth", ReadOnly = true)]
    [Description("Detect copy-number states from binned read-depth data; reports per-bin copy number, log2 ratio and confidence.")]
    public static CopyNumberStatesResult DetectAneuploidy(
        [Description("Read-depth samples per chromosome position.")] IReadOnlyList<DepthSample> depthData,
        [Description("Genome-wide median depth.")] double medianDepth,
        [Description("Bin size in bp (default 1,000,000).")] int binSize = 1000000)
    {
        if (depthData is null)
            throw new ArgumentException("Depth data cannot be null", nameof(depthData));
        if (medianDepth <= 0)
            throw new ArgumentException("Median depth must be positive", nameof(medianDepth));
        if (binSize <= 0)
            throw new ArgumentException("Bin size must be positive", nameof(binSize));

        var tuples = depthData.Select(d => (d.Chromosome, d.Position, d.Depth));
        return new(SourceCa.DetectAneuploidy(tuples, medianDepth, binSize).ToList());
    }

    [McpServerTool(Name = "identify_whole_chromosome_aneuploidy", Title = "Aneuploidy — Whole-chromosome", ReadOnly = true)]
    [Description("Identify whole-chromosome aneuploidies (Monosomy/Trisomy/Tetrasomy/etc.) from per-bin copy-number states.")]
    public static WholeChromosomeAneuploidiesResult IdentifyWholeChromosomeAneuploidy(
        [Description("Per-bin copy-number states.")] IReadOnlyList<SourceCa.CopyNumberState> copyNumberStates,
        [Description("Minimum dominant fraction (default 0.8).")] double minFraction = 0.8)
    {
        if (copyNumberStates is null)
            throw new ArgumentException("Copy-number states cannot be null", nameof(copyNumberStates));
        if (minFraction is <= 0 or > 1)
            throw new ArgumentException("Minimum fraction must be in (0, 1]", nameof(minFraction));

        return new(SourceCa.IdentifyWholeChromosomeAneuploidy(copyNumberStates, minFraction)
            .Select(a => new WholeChromosomeAneuploidy(a.Chromosome, a.CopyNumber, a.Type))
            .ToList());
    }

    [McpServerTool(Name = "arm_ratio", Title = "Chromosome — p/q arm ratio", ReadOnly = true)]
    [Description("Compute chromosome arm ratio (p/q) from centromere position and total length.")]
    public static ArmRatioResult ArmRatio(
        [Description("Centromere position in bp.")] int centromerePosition,
        [Description("Total chromosome length in bp.")] int chromosomeLength)
    {
        if (centromerePosition <= 0)
            throw new ArgumentException("Centromere position must be positive", nameof(centromerePosition));
        if (chromosomeLength <= 0)
            throw new ArgumentException("Chromosome length must be positive", nameof(chromosomeLength));
        if (centromerePosition >= chromosomeLength)
            throw new ArgumentException("Centromere position must be less than chromosome length", nameof(centromerePosition));

        return new(SourceCa.CalculateArmRatio(centromerePosition, chromosomeLength));
    }

    [McpServerTool(Name = "classify_chromosome_by_arm_ratio", Title = "Chromosome — Classify by arm ratio", ReadOnly = true)]
    [Description("Classify a chromosome (Metacentric/Submetacentric/Acrocentric/Telocentric) from its p/q arm ratio per Levan et al. (1964).")]
    public static ChromosomeClassification ClassifyChromosomeByArmRatio(
        [Description("Arm ratio (p/q or q/p; normalized internally).")] double armRatio)
    {
        if (double.IsNaN(armRatio) || double.IsInfinity(armRatio))
            throw new ArgumentException("Arm ratio must be a finite number", nameof(armRatio));

        return new(SourceCa.ClassifyChromosomeByArmRatio(armRatio));
    }

    [McpServerTool(Name = "estimate_cell_divisions_from_telomere_length", Title = "Telomeres — Estimate cell divisions", ReadOnly = true)]
    [Description("Estimate the number of cell divisions from current telomere length given birth length and per-division loss rate.")]
    public static CellDivisionsEstimate EstimateCellDivisionsFromTelomereLength(
        [Description("Current telomere length in bp.")] int currentLength,
        [Description("Birth telomere length in bp (default 15000).")] int birthLength = 15000,
        [Description("Telomere loss per division in bp (default 50).")] int lossPerDivision = 50)
    {
        if (currentLength < 0)
            throw new ArgumentException("Current length cannot be negative", nameof(currentLength));
        if (birthLength <= 0)
            throw new ArgumentException("Birth length must be positive", nameof(birthLength));
        if (lossPerDivision <= 0)
            throw new ArgumentException("Loss per division must be positive", nameof(lossPerDivision));

        return new(SourceCa.EstimateCellDivisionsFromTelomereLength(currentLength, birthLength, lossPerDivision));
    }

    #endregion

    #region GenomeAssemblyAnalyzer tools

    [McpServerTool(Name = "assembly_statistics", Title = "Assembly — Statistics (N50, L50, GC, gaps)", ReadOnly = true)]
    [Description("Compute comprehensive assembly statistics: total length, N50/L50/N90/L90 (QUAST N50.py), largest/smallest, mean and sample median length, GC fraction = (G+C)/(A+C+G+T) with N/IUPAC codes excluded (QUAST GC_content), and gap (N-run) metrics. nonAcgtAsGap (default true, QUAST correct_seq): every symbol other than A/C/G/T (IUPAC codes, U, ...) is an N, i.e. a gap symbol; false = only N/n is a gap.")]
    public static SourceGa.AssemblyStatistics AssemblyStatistics(
        [Description("Assembled sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("QUAST correct_seq: treat every non-ACGT symbol as N (gap). Default true; false = only N/n.")] bool nonAcgtAsGap = true)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));

        return SourceGa.CalculateStatistics(sequences.Select(s => (s.Id, s.Sequence)), nonAcgtAsGap);
    }

    [McpServerTool(Name = "nx_statistics", Title = "Assembly — Nx/Lx (single threshold)", ReadOnly = true)]
    [Description("Compute Nx and Lx for a single threshold given pre-sorted (descending) sequence lengths and total length (QUAST NG50_and_LG50). Passing a genome size as totalLength gives NGx/LGx; 0/0 when it is never reached. Unsorted or negative lengths are rejected.")]
    public static SourceGa.NxStatistics NxStatistics(
        [Description("Lengths sorted descending.")] IReadOnlyList<int> sortedLengths,
        [Description("Sum of all lengths.")] long totalLength,
        [Description("Threshold percent (e.g. 50 for N50).")] int threshold)
    {
        if (sortedLengths is null)
            throw new ArgumentException("Sorted lengths cannot be null", nameof(sortedLengths));
        if (totalLength < 0)
            throw new ArgumentException("Total length cannot be negative", nameof(totalLength));
        if (threshold is < 0 or > 100)
            throw new ArgumentException("Threshold must be in [0, 100]", nameof(threshold));

        return SourceGa.CalculateNx(sortedLengths, totalLength, threshold);
    }

    [McpServerTool(Name = "nx_curve", Title = "Assembly — Nx curve", ReadOnly = true)]
    [Description("Compute Nx/Lx for multiple thresholds (default 10..90 step 10).")]
    public static NxStatisticsListResult NxCurve(
        [Description("Sequence lengths.")] IReadOnlyList<int> lengths,
        [Description("Thresholds (empty → 10..90 step 10).")] int[]? thresholds = null)
    {
        if (lengths is null)
            throw new ArgumentException("Lengths cannot be null", nameof(lengths));

        return new(SourceGa.CalculateNxCurve(lengths, thresholds ?? System.Array.Empty<int>()).ToList());
    }

    [McpServerTool(Name = "au_n", Title = "Assembly — auN (area under Nx curve)", ReadOnly = true)]
    [Description("Compute auN (area under Nx curve) — a length-weighted contiguity metric robust to outliers: Σ L² / Σ L. With genomeSize it is auNG (Li 2020; QUAST au_metric with reference_length): Σ L² / genomeSize.")]
    public static AuNResult AuN(
        [Description("Sequence lengths.")] IReadOnlyList<int> lengths,
        [Description("Optional reference / estimated genome size (> 0) for auNG; omitted = auN (divide by the assembly length).")] long? genomeSize = null)
    {
        if (lengths is null)
            throw new ArgumentException("Lengths cannot be null", nameof(lengths));
        if (genomeSize is <= 0)
            throw new ArgumentException("Genome size must be positive", nameof(genomeSize));

        return new(genomeSize is { } g ? SourceGa.CalculateAuN(lengths, g) : SourceGa.CalculateAuN(lengths));
    }

    [McpServerTool(Name = "find_gaps", Title = "Assembly — Find gaps (N runs)", ReadOnly = true)]
    [Description("Find gaps (maximal N/n runs) in assembled sequences; returns 0-based start, inclusive end, length and the AGP v2.1 column-5 component type agpComponentType (U = unknown size, length exactly 100 per column 6b; N = specified size otherwise; AGP 7b gap type / 8b linkage are not derivable from a FASTA). Default minGapLength 1 reports every gap run; 10 is the NCBI assembly-gap convention. nonAcgtAsGap (default true, QUAST correct_seq / seqtk gap): IUPAC codes and every other non-ACGT symbol are gap symbols like N; false = only N/n.")]
    public static GapsResult FindGaps(
        [Description("Assembled sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("Minimum gap length (default 1).")] int minGapLength = 1,
        [Description("QUAST correct_seq: treat every non-ACGT symbol as N (gap). Default true; false = only N/n.")] bool nonAcgtAsGap = true)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        if (minGapLength <= 0)
            throw new ArgumentException("Minimum gap length must be positive", nameof(minGapLength));

        return new(SourceGa.FindGaps(sequences.Select(s => (s.Id, s.Sequence)), minGapLength, nonAcgtAsGap).ToList());
    }

    [McpServerTool(Name = "gap_distribution", Title = "Assembly — Gap distribution", ReadOnly = true)]
    [Description("Summarize a list of gaps: count, mean, sample median (mean of the two central values for an even count), max length, and counts by AGP component type (N specified size / U unknown size = length 100).")]
    public static GapDistributionResult GapDistribution(
        [Description("Gaps (typically from find_gaps).")] IReadOnlyList<SourceGa.GapInfo> gaps)
    {
        if (gaps is null)
            throw new ArgumentException("Gaps cannot be null", nameof(gaps));

        var (count, mean, median, max, types) = SourceGa.AnalyzeGapDistribution(gaps);
        return new GapDistributionResult(count, mean, median, max, types.ToDictionary(kv => kv.Key, kv => kv.Value));
    }

    [McpServerTool(Name = "analyze_scaffolds", Title = "Assembly — Scaffold structure", ReadOnly = true)]
    [Description("Decompose scaffolds into contigs and gaps (QUAST split_by_ns): the scaffold is cut at N-runs of length >= minGapLength (default 10, NCBI/QUAST); shorter N-runs stay inside contigs, so contigLength + gapLength = totalLength. nonAcgtAsGap (default true, QUAST correct_seq): every non-ACGT symbol counts as N; false = N/n only. Returns per-scaffold contig list, gap list (with the AGP v2.1 component type N/U), and length totals.")]
    public static ScaffoldStructuresResult AnalyzeScaffolds(
        [Description("Scaffolds (id, sequence).")] IReadOnlyList<NamedSequence> scaffolds,
        [Description("Minimum N-run length that splits contigs (default 10).")] int minGapLength = SourceGa.DefaultScaffoldGapMinLength,
        [Description("QUAST correct_seq: treat every non-ACGT symbol as N (gap). Default true; false = only N/n.")] bool nonAcgtAsGap = true)
    {
        if (scaffolds is null)
            throw new ArgumentException("Scaffolds cannot be null", nameof(scaffolds));
        if (minGapLength <= 0)
            throw new ArgumentException("Minimum gap length must be positive", nameof(minGapLength));

        return new(SourceGa.AnalyzeScaffolds(scaffolds.Select(s => (s.Id, s.Sequence)), minGapLength, nonAcgtAsGap)
            .Select(ss => new ScaffoldStructureItem(
                ss.ScaffoldId,
                ss.Contigs.Select(c => new ScaffoldContig(c.ContigId, c.Start, c.End)).ToList(),
                ss.Gaps,
                ss.TotalLength,
                ss.ContigLength,
                ss.GapLength))
            .ToList());
    }

    [McpServerTool(Name = "extract_contigs", Title = "Assembly — Extract contigs", ReadOnly = true)]
    [Description("Extract contigs from scaffolds (QUAST broken scaffolds: split_by_ns + --min-contig): cut at N-runs of length >= minGapLength (default 10; 1 cuts at every N), shorter N-runs stay inside contigs; keep contigs of length >= minContigLength. nonAcgtAsGap (default true, QUAST correct_seq): every non-ACGT symbol counts as N; false = N/n only.")]
    public static NamedSequencesResult ExtractContigs(
        [Description("Scaffolds (id, sequence).")] IReadOnlyList<NamedSequence> scaffolds,
        [Description("Minimum contig length (default 500 = QUAST --min-contig; 0 keeps every piece).")] int minContigLength = SourceGa.DefaultMinContigLength,
        [Description("Minimum N-run length that splits contigs (default 10).")] int minGapLength = SourceGa.DefaultScaffoldGapMinLength,
        [Description("QUAST correct_seq: treat every non-ACGT symbol as N (gap). Default true; false = only N/n.")] bool nonAcgtAsGap = true)
    {
        if (scaffolds is null)
            throw new ArgumentException("Scaffolds cannot be null", nameof(scaffolds));
        if (minContigLength < 0)
            throw new ArgumentException("Minimum contig length cannot be negative", nameof(minContigLength));
        if (minGapLength <= 0)
            throw new ArgumentException("Minimum gap length must be positive", nameof(minGapLength));

        return new(SourceGa.ExtractContigs(scaffolds.Select(s => (s.Id, s.Sequence)), minContigLength, minGapLength, nonAcgtAsGap)
            .Select(c => new NamedSequence(c.Id, c.Sequence))
            .ToList());
    }

    [McpServerTool(Name = "assess_completeness", Title = "Assembly — BUSCO-like completeness", ReadOnly = true)]
    [Description("Assess assembly completeness with nucleotide marker genes (BUSCO-like): both-strand seeded local alignment (exact seed word, default 28 = megablast, 11 = blastn task; BLAST blastn scoring), optional Karlin-Altschul E-value cut-off (NCBI blastn gapped parameters), compleasm classification into complete single-copy / duplicated / fragmented / missing; BUSCO percentages over n and C:S:D:F:M notation.")]
    public static SourceGa.CompletenessResult AssessCompleteness(
        [Description("Assembled sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Marker genes (geneId, nucleotide sequence).")] IReadOnlyList<NamedSequence> markerGenes,
        [Description("Identity threshold in [0, 1] (compleasm min_identity; default 0.9).")] double identityThreshold = 0.9,
        [Description("Aligned-fraction threshold for a complete hit in [0, 1] (compleasm min_complete; default 0.9).")] double coverageThreshold = 0.9,
        [Description("Aligned fraction that makes a hit valid regardless of identity, in [0, 1] (compleasm min_length_percent; default 0.6).")] double minLengthFraction = SourceGa.DefaultMarkerMinLengthFraction,
        [Description("Exact seed word length (default 28 = BLAST+ megablast; 11 = BLAST+ blastn task); at least 4, no upper limit.")] int seedWordSize = SourceGa.MarkerSeedWordSize,
        [Description("Optional Karlin-Altschul E-value cut-off (> 0): marker hits with a larger E-value are ignored (BLAST+ blastn default 10; BUSCO tblastn 1e-3). Omit for no filter.")] double? maxEValue = null)
    {
        // Argument validation (null, [0, 1] fractions, seed size, E-value) is the library's (ArgumentNullException / ArgumentOutOfRangeException).
        ArgumentNullException.ThrowIfNull(assembly);
        ArgumentNullException.ThrowIfNull(markerGenes);

        return SourceGa.AssessCompleteness(
            assembly.Select(s => (s.Id, s.Sequence)),
            markerGenes.Select(s => (s.Id, s.Sequence)),
            identityThreshold,
            coverageThreshold,
            minLengthFraction,
            seedWordSize,
            maxEValue);
    }

    [McpServerTool(Name = "estimate_completeness_from_kmers", Title = "Assembly — k-mer completeness, QV, error rate, genome size", ReadOnly = true)]
    [Description("From a read k-mer count spectrum: Merqury solid threshold, GenomeScope read error rate 1-(1-E/T)^(1/k) and genome size (T-E)/peak; with an assembly also Merqury k-mer completeness and QV.")]
    public static KmerCompletenessResult EstimateCompletenessFromKmers(
        [Description("Read k-mer spectrum (kmer, count): each k-mer once, one length k, count >= 1; canonical when an assembly is given and canonical = true.")] IReadOnlyList<KmerCount> kmerSpectrum,
        [Description("Expected (homozygous peak) coverage; 0 = detect the histogram peak above the solid threshold.")] int expectedCoverage = 0,
        [Description("Optional assembly sequences (id, sequence) for Merqury completeness and QV.")] IReadOnlyList<NamedSequence>? assembly = null,
        [Description("Count assembly k-mers canonically, as meryl (default true).")] bool canonical = true)
    {
        if (kmerSpectrum is null)
            throw new ArgumentException("K-mer spectrum cannot be null", nameof(kmerSpectrum));
        if (expectedCoverage < 0)
            throw new ArgumentException("Expected coverage cannot be negative", nameof(expectedCoverage));

        var e = SourceGa.EstimateCompletenessFromKmers(
            kmerSpectrum.Select(k => (k.Kmer, k.Count)),
            assembly?.Select(s => (s.Id, s.Sequence)),
            expectedCoverage,
            canonical);
        static double? Finite(double x) => double.IsFinite(x) ? x : null;
        return new KmerCompletenessResult(
            Finite(e.Completeness),
            e.ErrorRate,
            e.EstimatedGenomeSize,
            e.K,
            e.SolidThreshold,
            e.PeakCoverage,
            e.TotalKmers,
            e.ErrorKmers,
            e.SolidKmers,
            assembly is null ? null : e.AssemblySolidKmers,
            assembly is null ? null : e.AssemblyKmers,
            assembly is null ? null : e.AssemblyOnlyKmers,
            Finite(e.AssemblyErrorRate),
            Finite(e.QualityValue));
    }

    [McpServerTool(Name = "find_repetitive_regions", Title = "Assembly — Find repetitive regions", ReadOnly = true)]
    [Description("Identify repetitive regions with the NCBI WindowMasker k-mer-count model: window score = mean count of the window's k-mers (pooled over all sequences, both strands by default; windows with non-ACGT bases are skipped); default thresholds = the WindowMasker percentile set -th 90,99,99.5,99.8 of the input count distribution (T_low/T_extend/T_threshold/T_high); explicit count mode (minCopies/extendCopies): score >= minCopies triggers masking, score < extendCopies closes a region. Optional WindowMasker percentile thresholds (T_threshold/T_extend/T_low/T_high from the pooled count distribution), T_low/T_high unit-score cut-offs, the interval merge pass and discontiguous (spaced) units via a 1/0 pattern.")]
    public static RepetitiveRegionsResult FindRepetitiveRegions(
        [Description("Sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("K-mer size (default 15).")] int kmerSize = 15,
        [Description("T_threshold as a count (>= 1): explicit fixed-count mode. Default null = the WindowMasker default percentile set -th 90,99,99.5,99.8 (win_mask_config.cpp) of the input's own count distribution (T_low/T_extend/T_threshold/T_high); a count (minCopies or extendCopies) switches to raw counts without T_low/T_high.")] int? minCopies = null,
        [Description("Window size in bases (>= unit span). Default null = unit span + 4 (NCBI seq_masker.cpp:119 window_size = UnitSize() + 4; 19 for k = 15; pattern length + 4 with a pattern).")] int? windowSize = null,
        [Description("Count k-mers on both strands (WindowMasker default true).")] bool bothStrands = true,
        [Description("T_extend as a count: window score below which a region closes (1..minCopies; default = minCopies in count mode). Giving it selects count mode.")] int? extendCopies = null,
        [Description("T_threshold as a percentile (0,100] of the pooled unit-count distribution (WindowMasker -t_thres_pct, default 99.5); replaces minCopies.")] double? thresholdPercentile = null,
        [Description("T_extend as a percentile (0,100] (WindowMasker -t_extend_pct, default 99); replaces extendCopies.")] double? extendPercentile = null,
        [Description("T_low count: a unit counted 0 or fewer times than this scores useMinCount (default (T_low+1)/2).")] int? lowCount = null,
        [Description("T_low as a percentile (0,100] (WindowMasker -t_low_pct, default 90); exclusive with lowCount.")] double? lowPercentile = null,
        [Description("T_high count: a unit counted more often scores useMaxCount (default T_high).")] int? highCount = null,
        [Description("T_high as a percentile (0,100] (WindowMasker -t_high_pct, default 99.8); exclusive with highCount.")] double? highPercentile = null,
        [Description("Score of a unit counted below T_low (WindowMasker -set_t_low; default (T_low+1)/2).")] int? useMinCount = null,
        [Description("Score of a unit counted above T_high (WindowMasker -set_t_high; default T_high).")] int? useMaxCount = null,
        [Description("Run the WindowMasker merge pass (CSeqMasker merge_pass; default false).")] bool mergePass = false,
        [Description("Merge pass merge_cutoff_score (default 50): neighbours are merged when the masked+gap+masked average unit score reaches it.")] int mergeCutoffScore = 50,
        [Description("Merge pass abs_merge_cutoff_dist (default 8): intervals this close are merged unconditionally.")] int absMergeCutoffDistance = 8,
        [Description("Merge pass mean_merge_cutoff_dist (default 50): intervals farther apart are never merged by score.")] int meanMergeCutoffDistance = 50,
        [Description("Merge pass merge_unit_step (default 1, 1..255).")] int mergeUnitStep = 1,
        [Description("Discontiguous unit mask, e.g. '1101' (1 = base used, 0 = skipped; NCBI CSeqMaskerWindowPattern with inverted bits): unit size = number of 1s, window unit span = mask length; kmerSize is then ignored (default none = contiguous k-mers). With the merge pass and mergeUnitStep > 1 an interval near the sequence end can make the toolkit's pattern window loop forever: this is reported as an error.")] string? pattern = null,
        [Description("windowmasker -ustat: a precomputed unit-counts file as text (ascii or oascii format, e.g. from windowmasker_counts or the real windowmasker -mk_counts). The sequences are masked with the table's counts instead of their own: kmerSize/bothStrands are ignored (unit size from the table), T_threshold/T_extend/T_low/T_high default to the table's header (-t_thres/-t_extend = minCopies/extendCopies, -t_high = highCount, -t_low = lowCount drops ascii units below it, -set_t_low/-set_t_high = useMinCount/useMaxCount); percentile options are rejected. Default null = count the input itself.")] string? countsText = null,
        [Description("Like countsText for any format as base64 of the file bytes (binary / obinary included); exclusive with countsText.")] string? countsBase64 = null)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        if (kmerSize <= 0 && pattern is null)
            throw new ArgumentException("K-mer size must be positive", nameof(kmerSize));
        if (minCopies <= 0)
            throw new ArgumentException("Minimum copies must be positive", nameof(minCopies));
        if (windowSize <= 0)
            throw new ArgumentException("Window size must be positive", nameof(windowSize));

        var counts = ParseCountsInput(countsText, countsBase64);
        bool anyOption = thresholdPercentile is not null || extendPercentile is not null || lowCount is not null
            || lowPercentile is not null || highCount is not null || highPercentile is not null
            || useMinCount is not null || useMaxCount is not null || mergePass || pattern is not null;
        SourceGa.WindowMaskerOptions? options = anyOption
            ? new SourceGa.WindowMaskerOptions
            {
                ThresholdPercentile = thresholdPercentile,
                ExtendPercentile = extendPercentile,
                TLow = lowCount,
                LowPercentile = lowPercentile,
                THigh = highCount,
                HighPercentile = highPercentile,
                UseMinCount = useMinCount,
                UseMaxCount = useMaxCount,
                MergePass = mergePass,
                MergeCutoffScore = mergeCutoffScore,
                AbsMergeCutoffDistance = absMergeCutoffDistance,
                MeanMergeCutoffDistance = meanMergeCutoffDistance,
                MergeUnitStep = mergeUnitStep,
                Pattern = pattern,
            }
            : null;

        return new(SourceGa.FindRepetitiveRegions(
                sequences.Select(s => (s.Id, s.Sequence)), kmerSize, minCopies, windowSize, bothStrands, extendCopies, options, counts)
            .Select(r => new RepetitiveRegion(r.SequenceId, r.Start, r.End, r.Copies))
            .ToList());
    }

    [McpServerTool(Name = "find_tandem_repeats", Title = "Assembly — Find tandem repeats", ReadOnly = true)]
    [Description("Find approximate tandem repeats with Tandem Repeats Finder (Benson 1999; trf file Match Mismatch Delta PM PI Minscore MaxPeriod, recommended 2 7 7 80 10 50 500, MaxPeriod = maxUnitLength): TRF consensus pattern, copy number and fraction of matches between adjacent copies per repeat. Defaults are TRF's own: periods 1..500, no copy-number filter. minCopies is an opt-in Seqeron filter (TRF itself reports >= ~1.9 copies; 0 = TRF's own output).")]
    public static TandemRepeatsResult FindTandemRepeats(
        [Description("Sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("Minimum unit length (default 1: TRF finds periods from 1).")] int minUnitLength = 1,
        [Description("TRF MaxPeriod: maximum unit length (default 500, the MaxPeriod of TRF's recommended 2 7 7 80 10 50 500; <= 2000).")] int maxUnitLength = 500,
        [Description("Minimum copy number, an opt-in Seqeron filter on top of TRF (default 0: no filter, TRF's own output; TRF reports down to ~1.9 copies).")] int minCopies = 0,
        [Description("TRF Minscore: minimum alignment score (default 50).")] int minScore = 50,
        [Description("TRF Match: match weight (default 2).")] int match = 2,
        [Description("TRF Mismatch: mismatch penalty, given positive (default 7).")] int mismatch = 7,
        [Description("TRF Delta: indel penalty, given positive (default 7).")] int indel = 7,
        [Description("TRF PM: matching probability in percent, 80 or 75 (default 80).")] int matchProbability = 80,
        [Description("TRF PI: indel probability in percent, 1..100 (default 10).")] int indelProbability = 10,
        [Description("Report overlapping / redundant repeats too (TRF -r; default false = redundancy eliminated).")] bool keepRedundant = false)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        if (minUnitLength <= 0)
            throw new ArgumentException("Minimum unit length must be positive", nameof(minUnitLength));
        if (maxUnitLength < minUnitLength)
            throw new ArgumentException("Maximum unit length must be >= minimum unit length", nameof(maxUnitLength));
        if (minCopies < 0)
            throw new ArgumentException("Minimum copies cannot be negative", nameof(minCopies));
        if (minScore <= 0)
            throw new ArgumentException("Minimum score must be positive", nameof(minScore));
        if (match <= 0)
            throw new ArgumentException("Match weight must be positive", nameof(match));
        if (mismatch <= 0)
            throw new ArgumentException("Mismatch penalty must be positive", nameof(mismatch));
        if (indel <= 0)
            throw new ArgumentException("Indel penalty must be positive", nameof(indel));
        if (matchProbability is not (80 or 75))
            throw new ArgumentException("Matching probability must be 80 or 75", nameof(matchProbability));
        if (indelProbability is < 1 or > 100)
            throw new ArgumentException("Indel probability must be 1..100", nameof(indelProbability));

        var trf = new TrfParameters
        {
            MatchWeight = match,
            MismatchPenalty = mismatch,
            IndelPenalty = indel,
            MatchProbability = matchProbability,
            IndelProbability = indelProbability,
            MinScore = minScore,
            MaxPeriod = maxUnitLength,
            EliminateRedundancy = !keepRedundant,
        };
        return new(SourceGa.FindTandemRepeats(
                sequences.Select(s => (s.Id, s.Sequence)), minUnitLength, maxUnitLength, minCopies, minScore, trf)
            .Select(r => new TandemRepeat(r.SequenceId, r.Start, r.End, r.Unit, r.Copies, r.Purity))
            .ToList());
    }

    [McpServerTool(Name = "repeat_content", Title = "Assembly — Repeat content from annotations", ReadOnly = true)]
    [Description("Compute RepeatMasker-style repeat content from annotations: bases covered (each base counted once, overlaps not double counted; an overlap is credited to the annotation first in RepeatMasker order: start ascending, end descending, input order), percentage of the genome and per-class lengths.")]
    public static RepeatContentResult RepeatContent(
        [Description("Repeat annotations.")] IReadOnlyList<SourceGa.RepeatAnnotation> repeats,
        [Description("Genome length in bp.")] long genomeLength,
        [Description("Count a class with a trailing '?' under the class without it (RepeatMasker ProcessRepeats; default false).")] bool groupUncertainClasses = false)
    {
        if (repeats is null)
            throw new ArgumentException("Repeats cannot be null", nameof(repeats));
        if (genomeLength <= 0)
            throw new ArgumentException("Genome length must be positive", nameof(genomeLength));

        var (total, percent, classLens) = SourceGa.CalculateRepeatContent(repeats, genomeLength, groupUncertainClasses);
        return new RepeatContentResult(total, percent, classLens.ToDictionary(kv => kv.Key, kv => kv.Value));
    }

    [McpServerTool(Name = "compare_assemblies", Title = "Assembly — Compare two assemblies", ReadOnly = true)]
    [Description("Compare two assemblies by exact canonical k-mer sets (Mash model): shared/distinct k-mers, containment of each in the other, Jaccard index and Mash distance D = -ln(2J/(1+J))/k. Alignment-free: no aligned bases or breakpoints.")]
    public static SourceGa.AssemblyComparison CompareAssemblies(
        [Description("Assembly 1 sequences.")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences.")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Name for assembly 1 (default Assembly1).")] string name1 = "Assembly1",
        [Description("Name for assembly 2 (default Assembly2).")] string name2 = "Assembly2",
        [Description("K-mer size (default 21).")] int kmerSize = 21)
    {
        ArgumentNullException.ThrowIfNull(assembly1);
        ArgumentNullException.ThrowIfNull(assembly2);

        return SourceGa.CompareAssemblies(
            assembly1.Select(s => (s.Id, s.Sequence)),
            assembly2.Select(s => (s.Id, s.Sequence)),
            name1, name2, kmerSize);
    }

    [McpServerTool(Name = "find_syntenic_blocks_assemblies", Title = "Assembly — Syntenic blocks (nucmer MUM clusters)", ReadOnly = true)]
    [Description("Find syntenic blocks between two assemblies as nucmer does: maximal unique matches (MUMs, assembly 1 = reference) clustered by the MUMmer mgaps algorithm on both strands; flags inverted blocks. Coordinates 0-based inclusive.")]
    public static SyntenicBlocksResult FindSyntenicBlocksAssemblies(
        [Description("Assembly 1 sequences.")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences.")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Minimum summed anchor length of a block (nucmer -c; default 65).")] int minBlockSize = 65,
        [Description("Minimum MUM length (nucmer -l; default 20).")] int kmerSize = 20,
        [Description("Maximum gap between clustered anchors (nucmer -g; default 90).")] int maxGap = 90,
        [Description("Diagonal separation factor (nucmer -d; default 0.12).")] double diagonalFactor = 0.12,
        [Description("Fixed diagonal difference between clustered anchors (nucmer -D; default 5).")] int diagonalDifference = 5,
        [Description("MUMs unique in both assemblies (nucmer --mum) instead of the reference only (--mumreference, default).")] bool uniqueInBoth = false)
    {
        ArgumentNullException.ThrowIfNull(assembly1);
        ArgumentNullException.ThrowIfNull(assembly2);

        return new(SourceGa.FindSyntenicBlocks(
                assembly1.Select(s => (s.Id, s.Sequence)),
                assembly2.Select(s => (s.Id, s.Sequence)),
                minBlockSize, kmerSize, maxGap, diagonalFactor, diagonalDifference, uniqueInBoth)
            .Select(b => new SyntenicBlockItem(b.Seq1, b.Start1, b.End1, b.Seq2, b.Start2, b.End2, b.IsInverted))
            .ToList());
    }

    // ===== WP24 (A13-3 / A13-4): nucmer anchor extension and delta-filter =====

    [McpServerTool(Name = "nucmer_align_assemblies", Title = "Assembly — nucmer alignments (anchor extension, delta records)", ReadOnly = true)]
    [Description("MUMmer 4 nucmer alignment of assembly 2 (query) against assembly 1 (reference): MUM anchors, mgaps clusters, then postnuc anchor extension (anti-diagonal affine-gap aligner, match +3 / mismatch -7 / gap open -10 / extend -7, break length -b 200) producing delta alignment records with real block identity, similarity, error counts and delta-encoded indels. Coordinates 1-based inclusive; queryStart > queryEnd = reverse strand. Defaults of nucmer: -l 20, -c 65, -g 90, -d 0.12, -D 5, -b 200, extension on. maxMatch = nucmer --maxmatch (all maximal exact matches regardless of uniqueness; conflicts with uniqueInBoth). samFormat = 'short' / 'long' (nucmer --sam-short / --sam-long) also returns the SAM text of printSAMAlignments (flag 0x10 reverse, 0x800 hard-clipped secondary alignments, MAPQ 30 or 10, CIGAR from the delta, NM tag; long adds SEQ and the MD tag) in the sam field.")]
    public static NucmerAlignmentsResult NucmerAlignAssemblies(
        [Description("Assembly 1 sequences (reference).")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences (query).")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Minimum exact match length (nucmer -l; default 20).")] int minMatch = 20,
        [Description("Minimum cluster length (nucmer -c; default 65).")] int minCluster = 65,
        [Description("Maximum gap between clustered anchors (nucmer -g; default 90).")] int maxGap = 90,
        [Description("Diagonal separation factor (nucmer -d; default 0.12).")] double diagonalFactor = 0.12,
        [Description("Fixed diagonal difference (nucmer -D; default 5).")] int diagonalDifference = 5,
        [Description("Extension break length (nucmer -b; 1..10000, default 200).")] int breakLength = 200,
        [Description("Extend alignments off the clusters (false = nucmer --noextend).")] bool extend = true,
        [Description("Optimise alignment ends (false = nucmer --nooptimize: extensions reaching a sequence end stop there).")] bool optimize = true,
        [Description("Remove shadowed clusters (false = nucmer --nosimplify).")] bool simplify = true,
        [Description("Minimum alignment length after extension (nucmer -L; default 0).")] int minAlignment = 0,
        [Description("Banded dynamic programming (nucmer --banded).")] bool banded = false,
        [Description("Anchors unique in both sequences (nucmer --mum) instead of the reference only (--mumreference, default).")] bool uniqueInBoth = false,
        [Description("Use only the forward strand of the query sequences (nucmer -f/--forward); conflicts with reverseOnly.")] bool forwardOnly = false,
        [Description("Use only the reverse complement of the query sequences (nucmer -r/--reverse); conflicts with forwardOnly.")] bool reverseOnly = false,
        [Description("All maximal exact matches regardless of uniqueness (nucmer --maxmatch); conflicts with uniqueInBoth.")] bool maxMatch = false,
        [Description("SAM output: 'none' (default), 'short' (nucmer --sam-short) or 'long' (--sam-long: SEQ and MD tag); the text is returned in the sam field.")] string samFormat = "none",
        [Description("Version written in the @PG line of the SAM header (default 4.0.0).")] string samProgramVersion = "4.0.0",
        [Description("false (default) = MUMmer 4.0.1 isShadowedCluster (backwards scan never visits the first alignment); true = MUMmer 3.23 behaviour (scan includes it).")] bool shadowScanIncludesFirstAlignment = false)
    {
        ArgumentNullException.ThrowIfNull(assembly1);
        ArgumentNullException.ThrowIfNull(assembly2);
        string sam = samFormat?.Trim().ToLowerInvariant() ?? "none";
        if (sam is not ("none" or "short" or "long"))
            throw new ArgumentException("samFormat must be 'none', 'short' or 'long'", nameof(samFormat));
        if (maxMatch && uniqueInBoth)
            throw new ArgumentException("maxMatch and uniqueInBoth conflict (nucmer: --maxmatch conflicts with --mum)", nameof(maxMatch));
        if (forwardOnly && reverseOnly)
            throw new ArgumentException("forwardOnly and reverseOnly conflict (nucmer: -r conflicts with -f)", nameof(reverseOnly));

        var opts = new SourceGa.NucmerOptions
        {
            MinMatch = minMatch, MinCluster = minCluster, MaxGap = maxGap, DiagonalFactor = diagonalFactor,
            DiagonalDifference = diagonalDifference, BreakLength = breakLength, Extend = extend, Optimize = optimize,
            Simplify = simplify, MinAlignment = minAlignment, Banded = banded, UniqueInBoth = uniqueInBoth,
            ForwardOnly = forwardOnly, ReverseOnly = reverseOnly, MaxMatch = maxMatch,
            ShadowScanIncludesFirstAlignment = shadowScanIncludesFirstAlignment,
        };
        var reference = assembly1.Select(s => (s.Id, s.Sequence)).ToList();
        var query = assembly2.Select(s => (s.Id, s.Sequence)).ToList();
        if (sam == "none")
            return new(SourceGa.NucmerAlign(reference, query, opts));

        // the SAM writer applies its own -L filter and counts the unfiltered alignments for MAPQ: align unfiltered, filter the records as the delta writer
        var all = SourceGa.NucmerAlign(reference, query, opts with { MinAlignment = 0 });
        var items = all.Where(a => !(Math.Abs(a.ReferenceEnd - a.ReferenceStart) + 1 < minAlignment && Math.Abs(a.QueryEnd - a.QueryStart) + 1 < minAlignment)).ToList();
        return new(items, SourceGa.FormatNucmerSam(all, reference, query, sam == "long", minAlignment, samProgramVersion ?? "4.0.0"));
    }

    [McpServerTool(Name = "delta_filter_alignments", Title = "Assembly — delta-filter (MUMmer alignment filtering)", ReadOnly = true)]
    [Description("MUMmer delta-filter on nucmer alignment records (as returned by nucmer_align_assemblies): -i minimum identity, -l minimum length, -u minimum uniqueness, then -q query LIS / -r reference LIS / -g global LIS / -m many-to-many / -1 one-to-one (order of operations -i -l -u -q -r -g -m -1), -o maximum overlap, -e epsilon. LIS scores are length x identity^2; with epsilon < 0 one of several equally good repeats is picked with the glibc rand() sequence of srand(1), as delta-filter does.")]
    public static NucmerAlignmentsResult DeltaFilterAlignments(
        [Description("Alignments {reference, query, referenceLength, queryLength, referenceStart, referenceEnd, queryStart, queryEnd, errors, similarityErrors, nonAlphas, delta}.")] IReadOnlyList<SourceGa.NucmerAlignment> alignments,
        [Description("Minimum identity percent (-i; default 0 = off).")] double minIdentity = 0,
        [Description("Minimum alignment length (-l; default 0 = off).")] int minLength = 0,
        [Description("Minimum uniqueness percent (-u; default 0 = off).")] double minUnique = 0,
        [Description("Query-based LIS (-q).")] bool queryLis = false,
        [Description("Reference-based LIS (-r).")] bool referenceLis = false,
        [Description("Global LIS, no rearrangements (-g).")] bool globalLis = false,
        [Description("Many-to-many = union of -r and -q (-m).")] bool manyToMany = false,
        [Description("One-to-one = intersection of -r and -q (-1).")] bool oneToOne = false,
        [Description("Maximum overlap percent for -q/-r (-o; default 100).")] double maxOverlap = 100.0,
        [Description("Epsilon percent: keep repeats within this percent of the best (-e; default -1 = pick one).")] double epsilon = -1.0)
    {
        if (alignments is null)
            throw new ArgumentException("Alignments cannot be null", nameof(alignments));
        if (minIdentity < 0 || minIdentity > 100)
            throw new ArgumentException("Minimum identity must be within [0, 100]", nameof(minIdentity));
        if (minLength < 0)
            throw new ArgumentException("Minimum length must be non-negative", nameof(minLength));
        if (minUnique < 0 || minUnique > 100)
            throw new ArgumentException("Minimum uniqueness must be within [0, 100]", nameof(minUnique));
        if (maxOverlap < 0 || maxOverlap > 100)
            throw new ArgumentException("Maximum overlap must be within [0, 100]", nameof(maxOverlap));

        return new(SourceGa.DeltaFilter(alignments, new SourceGa.DeltaFilterOptions
        {
            MinIdentity = minIdentity, MinLength = minLength, MinUnique = minUnique, QueryLis = queryLis,
            ReferenceLis = referenceLis, GlobalLis = globalLis, ManyToMany = manyToMany, OneToOne = oneToOne,
            MaxOverlap = maxOverlap, Epsilon = epsilon,
        }));
    }

    // ===== WP25 (A13-5 / A13-6): dnadiff statistics and Mash sketch comparison =====

    [McpServerTool(Name = "dnadiff_assemblies", Title = "Assembly — dnadiff statistics (aligned bases, identity, SNPs, rearrangements)", ReadOnly = true)]
    [Description("MUMmer 4 dnadiff report of assembly 2 (query) against assembly 1 (reference): nucmer alignments filtered 1-to-1 (delta-filter -1) and M-to-M (-m); aligned sequences/bases and percent, alignment counts, lengths and weighted AvgIdentity (show-coords), breakpoints, relocations (JMP), translocations (SEQ), inversions (INV), insertions and tandem insertions (show-diff), TotalSNPs / TotalIndels and good (buffer >= 20) ones with per-base-pair counts (show-snps -rlTHC), plus the show-diff feature rows and unaligned records. reportText = true also returns the text of dnadiff's .report file (MakeReport layout of dnadiff.pl, SNP pair rows in a fixed order) in the reportText field.")]
    public static SourceGa.DnadiffReport DnadiffAssemblies(
        [Description("Assembly 1 sequences (reference).")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences (query).")] IReadOnlyList<NamedSequence> assembly2,
        [Description("nucmer minimum exact match length (-l; default 20).")] int minMatch = 20,
        [Description("nucmer minimum cluster length (-c; default 65).")] int minCluster = 65,
        [Description("nucmer maximum gap between clustered anchors (-g; default 90).")] int maxGap = 90,
        [Description("Buffer from alignment ends / neighbouring variants for a SNP or indel to count as good (dnadiff SNPBuff; default 20).")] int goodVariantBuffer = 20,
        [Description("Also return the dnadiff .report text in the reportText field (default false).")] bool reportText = false,
        [Description("First word of the delta header line of the report text (nucmer's reference file argument; default 'reference').")] string referenceName = "reference",
        [Description("Second word of the delta header line of the report text (default 'query').")] string queryName = "query",
        [Description("Report text only: use the MUMmer 3.23 dnadiff layout (every average and percentage with two decimals instead of four; default false = MUMmer 4).")] bool mummer323Format = false)
    {
        if (assembly1 is null)
            throw new ArgumentException("Assembly 1 cannot be null", nameof(assembly1));
        if (assembly2 is null)
            throw new ArgumentException("Assembly 2 cannot be null", nameof(assembly2));
        if (minMatch <= 0 || minCluster <= 0)
            throw new ArgumentException("minMatch and minCluster must be positive");
        if (maxGap < 0)
            throw new ArgumentException("maxGap must be non-negative", nameof(maxGap));
        if (goodVariantBuffer < 0)
            throw new ArgumentException("goodVariantBuffer must be non-negative", nameof(goodVariantBuffer));

        var report = SourceGa.Dnadiff(
            assembly1.Select(s => (s.Id, s.Sequence)),
            assembly2.Select(s => (s.Id, s.Sequence)),
            new SourceGa.DnadiffOptions
            {
                Nucmer = new SourceGa.NucmerOptions { MinMatch = minMatch, MinCluster = minCluster, MaxGap = maxGap },
                GoodVariantBuffer = goodVariantBuffer,
            });
        return reportText ? report with { ReportText = SourceGa.FormatDnadiffReport(report, referenceName ?? "reference", queryName ?? "query", mummer323Format) } : report;
    }

    [McpServerTool(Name = "compare_assemblies_minhash", Title = "Assembly — Mash sketch comparison (bottom-s MinHash)", ReadOnly = true)]
    [Description("Mash bottom-s MinHash comparison of two assemblies (mash sketch -s + mash dist): canonical k-mers of all contigs, MurmurHash3_x64_128 (seed 42; h1 for k >= 17, low 32 bits otherwise), the s smallest distinct hashes; shared hashes x of the merged s, Jaccard estimate x/s, Mash distance D = -ln(2j/(1+j))/k and the Mash p-value. Opt-in estimator; compare_assemblies stays the exact k-mer comparison.")]
    public static SourceGa.AssemblySketchComparison CompareAssembliesMinHash(
        [Description("Assembly 1 sequences.")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences.")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Name for assembly 1 (default Assembly1).")] string name1 = "Assembly1",
        [Description("Name for assembly 2 (default Assembly2).")] string name2 = "Assembly2",
        [Description("K-mer size, 1..32 (Mash default 21).")] int kmerSize = 21,
        [Description("Sketch size s (Mash default 1000).")] int sketchSize = 1000,
        [Description("MurmurHash3 seed (Mash default 42).")] uint seed = 42)
    {
        if (assembly1 is null)
            throw new ArgumentException("Assembly 1 cannot be null", nameof(assembly1));
        if (assembly2 is null)
            throw new ArgumentException("Assembly 2 cannot be null", nameof(assembly2));
        if (kmerSize < 1 || kmerSize > 32)
            throw new ArgumentException("K-mer size must be between 1 and 32", nameof(kmerSize));
        if (sketchSize < 1)
            throw new ArgumentException("Sketch size must be positive", nameof(sketchSize));

        return SourceGa.CompareAssembliesMinHash(
            assembly1.Select(s => (s.Id, s.Sequence)),
            assembly2.Select(s => (s.Id, s.Sequence)),
            name1, name2, kmerSize, sketchSize, seed);
    }

    // ===== R4-WP6 (A21-27a): MUMmer show-snps =====

    [McpServerTool(Name = "show_snps_assemblies", Title = "Assembly — MUMmer show-snps (SNPs and indels from the nucmer delta)", ReadOnly = true)]
    [Description("MUMmer 4 show-snps of the nucmer alignments of assembly 2 (query) to assembly 1 (reference): every substitution (IUPAC-compatible differences and N are no SNP), deletion (query column '.') and insertion (reference column '.') of the delta-encoded alignments with positions, [BUFF] (distance to the nearest neighbouring event / alignment end in the sorted sequence), [DIST] (distance to the sequence ends), [R]/[Q] multiple-coverage counters, frames and optional context; flags -C -I -q -x -l -T -H as show-snps. Alignments are computed with the nucmer pipeline (anchor extension) unless supplied as nucmer_align_assemblies records or as a delta file text (deltaText); a PROMER delta text gives the amino acid substitutions of the translated frames ([P1] / [P2] are the nucleotide positions of the codon start, [SUB] the amino acids, [FRM] 1..3 / -1..-3; no IUPAC rule), equal to the MUMmer 3.23 show-snps on the real promer corpus. Returns the typed records and the show-snps text.")]
    public static ShowSnpsResult ShowSnpsAssemblies(
        [Description("Assembly 1 sequences (reference).")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences (query).")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Optional nucmer alignment records (as returned by nucmer_align_assemblies / delta_filter_alignments); omitted = nucmer alignments of the two assemblies.")] IReadOnlyList<SourceGa.NucmerAlignment>? alignments = null,
        [Description("-C: only SNPs of unique alignment regions ([R] = [Q] = 0), no [R]/[Q] columns.")] bool omitAmbiguous = false,
        [Description("-I: do not report indels.")] bool omitIndels = false,
        [Description("-q: sort by query id and position ([BUFF] on the query); default sorts by reference (-r).")] bool sortByQuery = false,
        [Description("-x: characters of surrounding context (default 0).")] int context = 0,
        [Description("-l: print sequence lengths in the text.")] bool showLength = false,
        [Description("-T: tab-delimited text.")] bool tabular = false,
        [Description("-H: no header in the text.")] bool noHeader = false,
        [Description("nucmer minimum exact match length (-l; default 20) when alignments are computed.")] int minMatch = 20,
        [Description("nucmer minimum cluster length (-c; default 65).")] int minCluster = 65,
        [Description("nucmer maximum gap between clustered anchors (-g; default 90).")] int maxGap = 90,
        [Description("Optional delta file text (NUCMER or PROMER, e.g. the delta of nucmer_align_assemblies / promer_align_assemblies): the alignments are read from it, alignments / minMatch / minCluster / maxGap are ignored, and the text header carries its two paths. A PROMER delta gives amino acid SNPs.")] string? deltaText = null)
    {
        if (assembly1 is null)
            throw new ArgumentException("Assembly 1 cannot be null", nameof(assembly1));
        if (assembly2 is null)
            throw new ArgumentException("Assembly 2 cannot be null", nameof(assembly2));
        if (context < 0)
            throw new ArgumentException("context must be non-negative", nameof(context));
        if (minMatch <= 0 || minCluster <= 0)
            throw new ArgumentException("minMatch and minCluster must be positive");
        if (maxGap < 0)
            throw new ArgumentException("maxGap must be non-negative", nameof(maxGap));

        var refs = assembly1.Select(s => (s.Id, s.Sequence)).ToList();
        var qry = assembly2.Select(s => (s.Id, s.Sequence)).ToList();
        var options = new SourceGa.ShowSnpsOptions
        {
            OmitAmbiguous = omitAmbiguous, OmitIndels = omitIndels, SortByQuery = sortByQuery, Context = context,
            ShowLength = showLength, Tabular = tabular, NoHeader = noHeader,
        };
        if (!string.IsNullOrWhiteSpace(deltaText))
        {
            try
            {
                var (deltaSnps, deltaTextOut) = SourceGa.ShowSnpsOfDelta(SourceGa.ParseDeltaFile(deltaText), refs, qry, options);
                return new ShowSnpsResult(deltaSnps.ToList(), deltaTextOut);
            }
            catch (FormatException e)
            {
                throw new ArgumentException(e.Message, nameof(deltaText), e);
            }
        }

        IReadOnlyList<SourceGa.NucmerAlignment> alns = alignments
            ?? SourceGa.NucmerAlign(refs, qry, new SourceGa.NucmerOptions { MinMatch = minMatch, MinCluster = minCluster, MaxGap = maxGap });
        var snps = SourceGa.ShowSnps(alns, refs, qry, options);
        return new ShowSnpsResult(snps.ToList(), SourceGa.FormatShowSnps(snps, options, "reference", "query"));
    }

    [McpServerTool(Name = "evaluate_assembly_reference", Title = "Assembly — QUAST reference evaluation (misassemblies, NA50/NGA50)", ReadOnly = true)]
    [Description("QUAST reference-based evaluation of an assembly: extensive misassemblies (relocation, translocation, inversion), local misassemblies, scaffold-gap errors, aligned blocks with NA50/NGA50/LA50/LGA50, genome fraction and duplication ratio. Alignments are computed with the nucmer pipeline incl. anchor extension (real block identity; extend=false = MUM-cluster blocks with identity 100) unless supplied as QUAST coords (1-based; contigStart > contigEnd = reverse strand). Defaults of quast_libs/qconfig.py: extensive 1000, local 200, scaffold gap 10000, min alignment 65, min identity 95, circular reference, ambiguity usage one, ambiguity score 0.99, unaligned part size 500, unaligned misassembly threshold 0.5, Ns break threshold 10.")]
    public static SourceGa.ReferenceMisassemblyReport EvaluateAssemblyReference(
        [Description("Reference sequences.")] IReadOnlyList<NamedSequence> reference,
        [Description("Assembly contigs/scaffolds.")] IReadOnlyList<NamedSequence> assembly,
        [Description("Optional alignments {reference, contig, referenceStart, referenceEnd, contigStart, contigEnd, identity}; omitted = nucmer alignments (extend).")] IReadOnlyList<SourceGa.ReferenceAlignment>? alignments = null,
        [Description("QUAST --extensive-mis-size (default 1000).")] int extensiveMisassemblySize = 1000,
        [Description("QUAST --local-mis-size (default 200).")] int localMisassemblySize = 200,
        [Description("QUAST --scaffold-gap-max-size (default 10000).")] int scaffoldGapMaxSize = 10000,
        [Description("QUAST --min-alignment (default 65).")] int minAlignment = 65,
        [Description("QUAST --min-identity in percent (default 95).")] double minIdentity = 95.0,
        [Description("Treat references as circular (QUAST prokaryote default true).")] bool circularReference = true,
        [Description("QUAST --strict-NA: local misassemblies also break aligned blocks.")] bool strictNA = false,
        [Description("QUAST --unaligned-part-size (qconfig.unaligned_part_size, default 500): a contig with an unaligned (non-N) part of at least this length is partially unaligned.")] int unalignedPartSize = 500,
        [Description("QUAST unaligned_mis_threshold (qconfig, default 0.5): a misassembled contig aligned below this fraction counts as unaligned, not misassembled; in [0, 1].")] double unalignedMisassemblyThreshold = 0.5,
        [Description("QUAST Ns_break_threshold (qconfig, default 10): an N run of at least this length is a scaffold gap.")] int nsBreakThreshold = 10,
        [Description("Use the full nucmer pipeline with anchor extension for the alignments (real block identity, so minIdentity is effective); default true (QUAST <= 4.x runs nucmer with extension, QUAST >= 5 uses minimap2: both give real identity); false = nucmer --noextend mode, MUM-cluster blocks with identity 100. Ignored when alignments are supplied.")] bool extend = true,
        [Description("QUAST --ambiguity-usage none|one|all (default one): contigs with several equally good alignments/sets are skipped (none), use only the best one/set (one) or all of them with the extra aligned bases counted (all). Above 100 alignments per contig QUAST skips the ambiguity check unless all.")] string ambiguityUsage = "one",
        [Description("QUAST --ambiguity-score in [0, 1] (default 0.99): alignments scoring at least this fraction of the best are equally good.")] double ambiguityScore = 0.99,
        [Description("QUAST --large (QUAST-LG preset): extensive size 7000, min alignment 500, min contig 3000, linear references, possible-transposable-element rule; every parameter given a non-default value overrides the preset.")] bool large = false,
        [Description("QUAST --min-contig: contigs shorter than this are dropped before the analysis (default 0 = none; QUAST 500, large 3000).")] int minContig = 0,
        [Description("QUAST --fragmented: the reference may be fragmented; a translocation whose alignments lie within fragmentedMaxIndent of the fragment ends is no misassembly (disables circularReference).")] bool fragmented = false,
        [Description("QUAST --fragmented-max-indent (default 200); in [0, extensiveMisassemblySize].")] int fragmentedMaxIndent = 200,
        [Description("QUAST --sv-bed: text of a tab-separated 'chr1 start1 end1 chr2 start2 end2 type' file of known structural variations; matching extensive misassemblies are counted as matched structural variations.")] string? svBed = null,
        [Description("QUAST -g/--features: text of a GFF / BED / TXT file with reference features whose coverage by the aligned blocks is reported (complete / partial).")] string? features = null,
        [Description("Feature type to take from a GFF features file (QUAST --features type:file; default all).")] string featureType = "all",
        [Description("Features file format: auto (QUAST detection: TXT then GFF), gff, bed, txt.")] string featureFormat = "auto",
        [Description("QUAST min_gene_overlap (default 100): minimum overlap for a partially covered feature.")] int featureMinOverlap = 100)
    {
        // Null, size-threshold and [0, 1] range validation is the library's (ArgumentNullException / ArgumentOutOfRangeException).
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(assembly);
        var options = BuildQuastOptions(extensiveMisassemblySize, localMisassemblySize, scaffoldGapMaxSize, minAlignment, minIdentity,
            circularReference, strictNA, ambiguityUsage, ambiguityScore, unalignedPartSize, unalignedMisassemblyThreshold, nsBreakThreshold,
            large, minContig, fragmented, fragmentedMaxIndent, svBed, features, featureType, featureFormat, featureMinOverlap);
        var refs = reference.Select(s => (s.Id, s.Sequence)).ToList();
        var asm = assembly.Select(s => (s.Id, s.Sequence)).ToList();
        return alignments is null
            ? SourceGa.AnalyzeAssemblyAgainstReference(refs, asm, options, extend)
            : SourceGa.AnalyzeReferenceAlignments(refs, asm, alignments, options);
    }

    [McpServerTool(Name = "analyze_reference_alignments", Title = "Assembly — QUAST analysis of supplied alignments", ReadOnly = true)]
    [Description("QUAST reference-based analysis (ca_utils/analyze_contigs.py, analyze_misassemblies.py, best_set_selection.py) of caller-supplied alignments of an assembly to a reference, e.g. from nucmer/minimap2: alignment filtering (--min-alignment, --min-identity), best-set selection, misassembly classification (relocation, translocation, inversion, local, scaffold gap), aligned blocks, NA50/NGA50/LA50/LGA50, genome fraction and duplication ratio. Alignment coordinates are QUAST coords (1-based inclusive; contigStart > contigEnd = reverse strand; identity in (0, 100]). Unlike evaluate_assembly_reference no alignment is computed here.")]
    public static SourceGa.ReferenceMisassemblyReport AnalyzeReferenceAlignments(
        [Description("Reference sequences.")] IReadOnlyList<NamedSequence> reference,
        [Description("Assembly contigs/scaffolds.")] IReadOnlyList<NamedSequence> assembly,
        [Description("Alignments {reference, contig, referenceStart, referenceEnd, contigStart, contigEnd, identity}.")] IReadOnlyList<SourceGa.ReferenceAlignment> alignments,
        [Description("QUAST --extensive-mis-size (default 1000).")] int extensiveMisassemblySize = 1000,
        [Description("QUAST --local-mis-size (default 200).")] int localMisassemblySize = 200,
        [Description("QUAST --scaffold-gap-max-size (default 10000).")] int scaffoldGapMaxSize = 10000,
        [Description("QUAST --min-alignment (default 65).")] int minAlignment = 65,
        [Description("QUAST --min-identity in percent (default 95).")] double minIdentity = 95.0,
        [Description("Treat references as circular (QUAST prokaryote default true).")] bool circularReference = true,
        [Description("QUAST --strict-NA: local misassemblies also break aligned blocks.")] bool strictNA = false,
        [Description("QUAST --unaligned-part-size (qconfig.unaligned_part_size, default 500): a contig with an unaligned (non-N) part of at least this length is partially unaligned.")] int unalignedPartSize = 500,
        [Description("QUAST unaligned_mis_threshold (qconfig, default 0.5): a misassembled contig aligned below this fraction counts as unaligned, not misassembled; in [0, 1].")] double unalignedMisassemblyThreshold = 0.5,
        [Description("QUAST Ns_break_threshold (qconfig, default 10): an N run of at least this length is a scaffold gap.")] int nsBreakThreshold = 10,
        [Description("QUAST --ambiguity-usage none|one|all (default one).")] string ambiguityUsage = "one",
        [Description("QUAST --ambiguity-score in [0, 1] (default 0.99).")] double ambiguityScore = 0.99,
        [Description("QUAST --large preset (extensive size 7000, min alignment 500, min contig 3000, linear references, possible-transposable-element rule); non-default parameters override it.")] bool large = false,
        [Description("QUAST --min-contig (default 0 = none).")] int minContig = 0,
        [Description("QUAST --fragmented (disables circularReference).")] bool fragmented = false,
        [Description("QUAST --fragmented-max-indent (default 200).")] int fragmentedMaxIndent = 200,
        [Description("QUAST --sv-bed file text ('chr1 start1 end1 chr2 start2 end2 type' per line).")] string? svBed = null,
        [Description("QUAST --features file text (GFF / BED / TXT).")] string? features = null,
        [Description("Feature type of a GFF features file (default all).")] string featureType = "all",
        [Description("Features file format: auto, gff, bed, txt.")] string featureFormat = "auto",
        [Description("QUAST min_gene_overlap (default 100).")] int featureMinOverlap = 100)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(assembly);
        ArgumentNullException.ThrowIfNull(alignments);
        var options = BuildQuastOptions(extensiveMisassemblySize, localMisassemblySize, scaffoldGapMaxSize, minAlignment, minIdentity,
            circularReference, strictNA, ambiguityUsage, ambiguityScore, unalignedPartSize, unalignedMisassemblyThreshold, nsBreakThreshold,
            large, minContig, fragmented, fragmentedMaxIndent, svBed, features, featureType, featureFormat, featureMinOverlap);
        return SourceGa.AnalyzeReferenceAlignments(
            reference.Select(s => (s.Id, s.Sequence)).ToList(), assembly.Select(s => (s.Id, s.Sequence)).ToList(), alignments, options);
    }

    [McpServerTool(Name = "find_reference_alignments", Title = "Assembly — nucmer alignments to a reference (QUAST coordinates)", ReadOnly = true)]
    [Description("Alignments of an assembly to a reference in QUAST coordinates (1-based inclusive; contigStart > contigEnd = reverse strand), the first half of evaluate_assembly_reference. Default (extend = true): the full nucmer pipeline (MUM clusters of >= minBlockSize with anchor extension, quast_4.6.3 align_contigs.py:75-89), every alignment carries its real percent identity; extend = false = nucmer --noextend MUM-cluster blocks, which get the 'identity' value (default 100). Feed the result to analyze_reference_alignments.")]
    public static ReferenceAlignmentsResult FindReferenceAlignments(
        [Description("Reference sequences.")] IReadOnlyList<NamedSequence> reference,
        [Description("Assembly contigs/scaffolds.")] IReadOnlyList<NamedSequence> assembly,
        [Description("Minimum alignment-cluster length (nucmer --mincluster, default 65).")] int minBlockSize = 65,
        [Description("Minimum exact-match (MUM) length (nucmer --minmatch, default 20).")] int kmerSize = 20,
        [Description("Identity in (0, 100] assigned to MUM-cluster blocks when extend = false (default 100); ignored with extend = true.")] double identity = 100.0,
        [Description("Use the nucmer anchor extension (real identity; default true).")] bool extend = true)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(assembly);
        return new(SourceGa.FindReferenceAlignments(
            reference.Select(s => (s.Id, s.Sequence)).ToList(), assembly.Select(s => (s.Id, s.Sequence)).ToList(),
            minBlockSize, kmerSize, identity, extend).ToList());
    }

    [McpServerTool(Name = "parse_busco_score_cutoffs", Title = "Assembly — parse a BUSCO scores_cutoff file", ReadOnly = true)]
    [Description("Parses the text of a BUSCO scores_cutoff file (one 'busco_id score' pair per line, blank lines skipped; a later line for the same id wins). Input of assess_profile_completeness (which takes the same text).")]
    public static BuscoScoreCutoffsResult ParseBuscoScoreCutoffs(
        [Description("File content.")] string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        return new(SourceGa.ParseBuscoScoreCutoffs(text).Select(kv => new BuscoScoreCutoff(kv.Key, kv.Value)).ToList());
    }

    [McpServerTool(Name = "parse_busco_length_cutoffs", Title = "Assembly — parse a BUSCO odb10 lengths_cutoff file", ReadOnly = true)]
    [Description("Parses the text of a BUSCO odb10 lengths_cutoff file ('busco_id ? sd length' per line): column 3 is the standard deviation (0 becomes 1, BUSCO _load_length) and column 4 the mean length. Input of assess_profile_completeness (which takes the same text).")]
    public static BuscoLengthCutoffsResult ParseBuscoLengthCutoffs(
        [Description("File content.")] string text,
        [Description("'odb10' (default: columns id ? sd length) or 'odb12.2' (columns id median scaled_MAD; meanLength = median, sigma = scaled MAD, no 0 -> 1 replacement).")] string datasetVersion = "odb10")
    {
        ArgumentNullException.ThrowIfNull(text);
        var parsed = ResolveBuscoVersion(datasetVersion) == SourceGa.BuscoDatasetVersion.Odb12_2
            ? SourceGa.ParseBuscoLengthCutoffsOdb12_2(text) : SourceGa.ParseBuscoLengthCutoffs(text);
        return new(parsed.Select(kv => new BuscoLengthCutoff(kv.Key, kv.Value.MeanLength, kv.Value.Sigma)).ToList());
    }

    [McpServerTool(Name = "agp_component_type_of", Title = "Assembly — AGP gap component type of a gap length", ReadOnly = true)]
    [Description("AGP v2.1 column-5 component type of a gap of the given length: 'U' (gap of unknown size) for exactly 100 (NCBI AGP specification, column 6b), 'N' (specified size) otherwise.")]
    public static AgpComponentTypeResult AgpComponentTypeOf(
        [Description("Gap length in bases.")] int length)
        => new(SourceGa.AgpComponentTypeOf(length), SourceGa.IsAgpUnknownSizeLength(length));

    private static SourceGa.QuastOptions BuildQuastOptions(
        int extensiveMisassemblySize, int localMisassemblySize, int scaffoldGapMaxSize, int minAlignment, double minIdentity,
        bool circularReference, bool strictNA, string ambiguityUsage, double ambiguityScore,
        int unalignedPartSize = 500, double unalignedMisassemblyThreshold = 0.5, int nsBreakThreshold = 10,
        bool large = false, int minContig = 0, bool fragmented = false, int fragmentedMaxIndent = 200,
        string? svBed = null, string? features = null, string featureType = "all", string featureFormat = "auto", int featureMinOverlap = 100)
    {
        if (!Enum.TryParse<SourceGa.QuastAmbiguityUsage>(ambiguityUsage, ignoreCase: true, out var usage) || !Enum.IsDefined(usage))
            throw new ArgumentException("Ambiguity usage must be none, one or all", nameof(ambiguityUsage));
        if (!Enum.TryParse<SourceGa.QuastFeatureFormat>(featureFormat, ignoreCase: true, out var format) || !Enum.IsDefined(format))
            throw new ArgumentException("Feature format must be auto, gff, bed or txt", nameof(featureFormat));
        // --large: the QUAST-LG preset supplies the values of the three options it changes while the caller left them at the standard default
        var preset = large ? SourceGa.QuastOptions.Large : new SourceGa.QuastOptions();
        return new SourceGa.QuastOptions
        {
            ExtensiveMisassemblySize = extensiveMisassemblySize != 1000 ? extensiveMisassemblySize : preset.ExtensiveMisassemblySize,
            LocalMisassemblySize = localMisassemblySize,
            ScaffoldGapMaxSize = scaffoldGapMaxSize,
            MinAlignment = minAlignment != 65 ? minAlignment : preset.MinAlignment,
            MinIdentity = minIdentity,
            CircularReference = !large && circularReference,
            StrictNA = strictNA,
            AmbiguityUsage = usage,
            AmbiguityScore = ambiguityScore,
            UnalignedPartSize = unalignedPartSize,
            UnalignedMisassemblyThreshold = unalignedMisassemblyThreshold,
            NsBreakThreshold = nsBreakThreshold,
            MinContig = minContig != 0 ? minContig : preset.MinContig,
            LargeGenome = large,
            FragmentedReference = fragmented,
            FragmentedMaxIndent = fragmentedMaxIndent,
            StructuralVariations = svBed is null ? null : SourceGa.ParseStructuralVariationsBed(svBed),
            Features = features is null ? null : SourceGa.ParseQuastFeatures(features, featureType, format),
            FeatureMinOverlap = featureMinOverlap,
        };
    }

    [McpServerTool(Name = "local_quality", Title = "Assembly — Local quality windows", ReadOnly = true)]
    [Description("Compute per-window local composition metrics (GC fraction, N count, linguistic complexity). Windows start at 0, step, 2*step, ...; the last window is truncated at the sequence end; position is the 0-based window start.")]
    public static LocalQualityResult LocalQuality(
        [Description("Sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("Window size (default 1000).")] int windowSize = 1000,
        [Description("Step between window starts (default windowSize/2).")] int? stepSize = null)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        if (windowSize <= 0)
            throw new ArgumentException("Window size must be positive", nameof(windowSize));
        if (stepSize is <= 0)
            throw new ArgumentException("Step size must be positive", nameof(stepSize));

        return new(SourceGa.CalculateLocalQuality(sequences.Select(s => (s.Id, s.Sequence)), windowSize, stepSize)
            .Select(q => new LocalQualityWindow(q.SequenceId, q.Position, q.WindowSize, q.GcContent, q.NCount, q.Complexity))
            .ToList());
    }

    [McpServerTool(Name = "find_suspicious_regions", Title = "Assembly — Suspicious regions (sequence-only screen)", ReadOnly = true)]
    [Description("Sequence-only screen (not a misassembly caller): regions with N-rich windows, windows whose GC deviates from the pooled assembly GC, or SDUST low-complexity intervals (Morgulis 2006). Reports the measured value of each criterion, no composite score. No published value defines "suspicious" GC or N content, so gcDeviation / maxNFraction / windowSize are caller parameters with unsourced convenience defaults; only the DUST level 2.0 (dustmasker -level 20) is sourced.")]
    public static SuspiciousRegionsResult FindSuspiciousRegions(
        [Description("Sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("Allowed |window GC - pooled GC| as a fraction (default 0.15: an unsourced convenience default, not a published rule — set it for your data).")] double gcDeviation = 0.15,
        [Description("DUST score threshold (default 2.0 = dustmasker level 20).")] double dustThreshold = 2.0,
        [Description("Maximum N fraction per window (default 0.1: an unsourced convenience default, not a published rule).")] double maxNFraction = 0.1,
        [Description("GC/N window size (default 500: an unsourced convenience default).")] int windowSize = 500,
        [Description("Step between window starts (default windowSize/2).")] int? stepSize = null)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        if (stepSize is <= 0)
            throw new ArgumentException("Step size must be positive", nameof(stepSize));

        return new(SourceGa.FindSuspiciousRegions(sequences.Select(s => (s.Id, s.Sequence)), gcDeviation, dustThreshold, maxNFraction, windowSize, stepSize)
            .Select(r => new SuspiciousRegion(r.SequenceId, r.Start, r.End, r.Reason, r.MaxGcDeviation, r.MaxNFraction, r.MaxDustScore))
            .ToList());
    }

    [McpServerTool(Name = "length_distribution", Title = "Assembly — Length distribution", ReadOnly = true)]
    [Description("Bucket sequence lengths into half-open bins [previous bound, bound) plus an overflow bucket (default bounds 100..1,000,000); bounds must be strictly increasing.")]
    public static LengthDistributionResult LengthDistribution(
        [Description("Sequence lengths.")] IReadOnlyList<int> lengths,
        [Description("Bin upper bounds (empty → defaults).")] int[]? bins = null)
    {
        if (lengths is null)
            throw new ArgumentException("Lengths cannot be null", nameof(lengths));

        var dist = SourceGa.CalculateLengthDistribution(lengths, bins ?? System.Array.Empty<int>());
        return new LengthDistributionResult(dist.ToDictionary(kv => kv.Key, kv => kv.Value));
    }


    [McpServerTool(Name = "find_marker_hits", Title = "Assembly — Marker gene hits (BLAST-like local alignments)", ReadOnly = true)]
    [Description("Lists the local alignments of one nucleotide marker gene to an assembly, on both strands (the hit table behind assess_completeness): every exact seed word of length min(seedWordSize, marker length) shared by the marker (or its reverse complement) and a sequence gives a diagonal; diagonal clusters are aligned with an affine-gap local alignment (BLAST blastn scoring +2/-3, gap 5 + 2k). Each hit has 0-based inclusive sequence and marker coordinates, identity, aligned fraction of the marker, BLAST bit score and Karlin-Altschul E-value (search space = marker length x total assembly length); maxEValue discards larger E-values. Reverse-strand hits keep forward-strand sequence coordinates.")]
    public static MarkerHitsResult FindMarkerHits(
        [Description("Marker nucleotide sequence (non-empty).")] string markerSequence,
        [Description("Assembled sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Exact seed word length (default 28 = BLAST+ megablast; 11 = blastn task); at least 4.")] int seedWordSize = SourceGa.MarkerSeedWordSize,
        [Description("Optional Karlin-Altschul E-value cut-off (> 0): hits with a larger E-value are dropped. Omit for no filter.")] double? maxEValue = null)
    {
        if (markerSequence is null)
            throw new ArgumentException("Marker sequence cannot be null", nameof(markerSequence));
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        if (seedWordSize < SourceGa.MinMarkerSeedWordSize)
            throw new ArgumentException($"Seed word size must be at least {SourceGa.MinMarkerSeedWordSize}", nameof(seedWordSize));
        if (maxEValue is { } e && !(e > 0))
            throw new ArgumentException("E-value cut-off must be positive", nameof(maxEValue));

        return new(SourceGa.FindMarkerHits(markerSequence, assembly.Select(s => (s.Id, s.Sequence)), seedWordSize, maxEValue));
    }

    private static Seqeron.Genomics.Core.GeneticCode ResolveGeneticCode(int tableNumber)
    {
        if (!Seqeron.Genomics.Core.GeneticCode.SupportedTableNumbers.Contains(tableNumber))
            throw new ArgumentOutOfRangeException(nameof(tableNumber), tableNumber,
                $"Unknown NCBI genetic code table. Supported: {string.Join(", ", Seqeron.Genomics.Core.GeneticCode.SupportedTableNumbers)}.");
        return Seqeron.Genomics.Core.GeneticCode.GetByTableNumber(tableNumber);
    }

    private static SourceGa.ProteinExtension ResolveProteinExtension(string? extension)
    {
        if (string.IsNullOrWhiteSpace(extension))
            return SourceGa.ProteinExtension.BlastXDrop;
        if (Enum.TryParse<SourceGa.ProteinExtension>(extension.Trim(), ignoreCase: true, out var mode)
            && Enum.IsDefined(mode))
            return mode;
        throw new ArgumentException($"Unknown extension '{extension}'. Supported: {string.Join(", ", Enum.GetNames<SourceGa.ProteinExtension>())}.", nameof(extension));
    }

    private static SourceGa.CompositionBasedStatistics? ResolveCompositionBasedStatistics(string? value)
    {
        if (string.IsNullOrWhiteSpace(value))
            return null;
        string v = value.Trim();
        if (v.Length == 1 && v[0] is >= '0' and <= '3')
            return (SourceGa.CompositionBasedStatistics)(v[0] - '0');
        if (Enum.TryParse<SourceGa.CompositionBasedStatistics>(v, ignoreCase: true, out var mode) && Enum.IsDefined(mode))
            return mode;
        throw new ArgumentException($"Unknown compositionBasedStatistics '{value}'. Supported: none, mode1, mode2, mode3 (or 0-3).", nameof(value));
    }

    [McpServerTool(Name = "find_protein_marker_hits", Title = "Assembly — Protein marker hits (tblastn-like translated search)", ReadOnly = true)]
    [Description("Lists the local alignments of one protein marker to the six-frame translation of an assembly (tblastn): BLAST+ neighbourhood-word seeding (word 3, BLOSUM62 threshold T 13, two-hit window 40), HSP extension by the NCBI BLAST+ protein pipeline (two-hit ungapped X-drop, preliminary gapped X-drop 15 bits, traceback X-drop 25 bits, interval-tree containment; extension = exhaustive selects one BLOSUM62 affine-gap (11 + k) Smith-Waterman per triggered diagonal cluster), NCBI BLOSUM62 11/1 Karlin-Altschul bit score and E-value (n = total assembly length / 3, N = sequences; with sumStatistics (default true, tblastn -sum_stats) the BLAST_LinkHsps sum-statistics E-value: n = floor(frameLength/3), divided by the gap-decay factor 0.9, and HSPs on one strand of a sequence are linked into a sum E-value). Hits have 0-based inclusive forward-strand nucleotide coordinates, 0-based marker (residue) coordinates, identity and aligned fraction of the marker; the strand is - for frames -1..-3. maxEValue (default 1e-3, BUSCO tblastn) discards larger E-values.")]
    public static MarkerHitsResult FindProteinMarkerHits(
        [Description("Marker protein sequence (amino-acid letters, non-empty).")] string markerSequence,
        [Description("Assembled nucleotide sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Neighbourhood word score threshold T (BLAST+ tblastn default 13); at least 1.")] int neighborhoodThreshold = SourceGa.ProteinNeighborhoodThreshold,
        [Description("Two-hit window in residues (BLAST+ default 40); 0 = one-hit seeding.")] int twoHitWindow = SourceGa.ProteinTwoHitWindow,
        [Description("E-value cut-off (> 0; default 1e-3 as BUSCO tblastn; BLAST+ default 10). Omit the cut-off with a very large value.")] double maxEValue = SourceGa.DefaultProteinMaxEValue,
        [Description("NCBI genetic code (translation table) number of the six-frame translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange.")] int geneticCode = 1,
        [Description("tblastn -sum_stats (default true, as tblastn 2.12 and later): E-values use BLAST_LinkHsps sum statistics, so even a single HSP is evaluated with n = floor(frameLength/3) and the gap-decay divisor 0.9 (E ≈ Spouge(raw, m, n)/0.9); false = the plain per-HSP Spouge E-value without HSP linking (pre-F370 behaviour).")] bool sumStatistics = true,
        [Description("HSP extension engine: "blastXDrop" (default; the NCBI BLAST+ pipeline: two-hit ungapped X-drop ceil(7 ln2/lambda_u) from the marker's own composition (16 for a standard composition), preliminary gapped X-drop 38 with its E-value reaping, traceback X-drop 64, common-endpoint purge, containment; reproduces tblastn -comp_based_stats 0 HSP lists, weak HSPs included: identical full lists in 150/150, 130/130 and 109/110 corpus cases; falls back to exhaustive for twoHitWindow 0) or "exhaustive" (cluster-wise Smith-Waterman-Gotoh, any T/window). Case-insensitive.")] string extension = "blastXDrop",
        [Description("tblastn -comp_based_stats: "none" (0, plain BLOSUM62), "mode1" (1, composition-based statistics: the matrix is rescaled to the lambda of the pair composition), "mode2" (2, conditional compositional score matrix adjustment; default, as tblastn, with the blastXDrop extension) or "mode3" (3, unconditional adjustment); case-insensitive, also 0-3. Modes 1-3 realign every HSP from its gapped start with the adjusted matrix (x32 scaled integers, SEG-filtered subject window, kappa realignment), modes 2/3 use 5 x the E-value for the preliminary cut-off; reproduce the tblastn 2.12 HSP lists, scores and E-values of 110 composition-biased and 160 unbiased/near-identical cases. Omitted = mode2 with extension blastXDrop, none with exhaustive; an explicit mode1-3 needs blastXDrop.")] string? compositionBasedStatistics = null)
    {
        if (markerSequence is null)
            throw new ArgumentException("Marker sequence cannot be null", nameof(markerSequence));
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        if (neighborhoodThreshold < 1)
            throw new ArgumentException("Neighborhood threshold must be at least 1", nameof(neighborhoodThreshold));
        if (twoHitWindow < 0)
            throw new ArgumentException("Two-hit window must be non-negative", nameof(twoHitWindow));
        if (!(maxEValue > 0))
            throw new ArgumentException("E-value cut-off must be positive", nameof(maxEValue));

        return new(SourceGa.FindProteinMarkerHits(markerSequence, assembly.Select(s => (s.Id, s.Sequence)),
            neighborhoodThreshold, twoHitWindow, maxEValue, ResolveGeneticCode(geneticCode), sumStatistics, ResolveProteinExtension(extension),
            ResolveCompositionBasedStatistics(compositionBasedStatistics)));
    }

    [McpServerTool(Name = "assess_protein_completeness", Title = "Assembly — BUSCO-like completeness with protein markers (translated search)", ReadOnly = true)]
    [Description("Assess assembly completeness with protein marker genes searched in the six-frame translation of the assembly (tblastn-style: neighbourhood-word two-hit seeding, BLOSUM62 11/1 local alignment, Karlin-Altschul E-value cut-off default 1e-3 as BUSCO tblastn; sumStatistics default true = tblastn -sum_stats sum-statistics E-values) and classify each marker with the compleasm rules (identity 0.4 protein default) into complete single-copy / duplicated / fragmented / missing; BUSCO percentages and C:S:D:F:M notation.")]
    public static SourceGa.CompletenessResult AssessProteinCompleteness(
        [Description("Assembled nucleotide sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Marker proteins (geneId, amino-acid sequence).")] IReadOnlyList<NamedSequence> markerProteins,
        [Description("Identity threshold in [0, 1] (compleasm min_identity; protein default 0.4).")] double identityThreshold = SourceGa.DefaultProteinIdentityThreshold,
        [Description("Aligned-fraction threshold for a complete hit in [0, 1] (compleasm min_complete; default 0.9).")] double coverageThreshold = 0.9,
        [Description("Aligned fraction that makes a hit valid regardless of identity, in [0, 1] (compleasm min_length_percent; default 0.6).")] double minLengthFraction = SourceGa.DefaultMarkerMinLengthFraction,
        [Description("Neighbourhood word score threshold T (default 13); at least 1.")] int neighborhoodThreshold = SourceGa.ProteinNeighborhoodThreshold,
        [Description("Two-hit window in residues (default 40); 0 = one-hit.")] int twoHitWindow = SourceGa.ProteinTwoHitWindow,
        [Description("E-value cut-off (> 0; default 1e-3).")] double maxEValue = SourceGa.DefaultProteinMaxEValue,
        [Description("NCBI genetic code (translation table) number of the six-frame translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange.")] int geneticCode = 1,
        [Description("tblastn -sum_stats (default true, as tblastn 2.12 and later): E-values use BLAST_LinkHsps sum statistics, so even a single HSP is evaluated with n = floor(frameLength/3) and the gap-decay divisor 0.9 (E ≈ Spouge(raw, m, n)/0.9); false = the plain per-HSP Spouge E-value without HSP linking (pre-F370 behaviour).")] bool sumStatistics = true,
        [Description("HSP extension engine: "blastXDrop" (default; the NCBI BLAST+ pipeline: two-hit ungapped X-drop ceil(7 ln2/lambda_u) from the marker's own composition (16 for a standard composition), preliminary gapped X-drop 38 with its E-value reaping, traceback X-drop 64, common-endpoint purge, containment; reproduces tblastn -comp_based_stats 0 HSP lists, weak HSPs included: identical full lists in 150/150, 130/130 and 109/110 corpus cases; falls back to exhaustive for twoHitWindow 0) or "exhaustive" (cluster-wise Smith-Waterman-Gotoh, any T/window). Case-insensitive.")] string extension = "blastXDrop",
        [Description("tblastn -comp_based_stats: "none" (0, plain BLOSUM62), "mode1" (1, composition-based statistics: the matrix is rescaled to the lambda of the pair composition), "mode2" (2, conditional compositional score matrix adjustment; default, as tblastn, with the blastXDrop extension) or "mode3" (3, unconditional adjustment); case-insensitive, also 0-3. Modes 1-3 realign every HSP from its gapped start with the adjusted matrix (x32 scaled integers, SEG-filtered subject window, kappa realignment), modes 2/3 use 5 x the E-value for the preliminary cut-off; reproduce the tblastn 2.12 HSP lists, scores and E-values of 110 composition-biased and 160 unbiased/near-identical cases. Omitted = mode2 with extension blastXDrop, none with exhaustive; an explicit mode1-3 needs blastXDrop.")] string? compositionBasedStatistics = null)
    {
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        if (markerProteins is null)
            throw new ArgumentException("Marker proteins cannot be null", nameof(markerProteins));
        if (identityThreshold is < 0 or > 1 || double.IsNaN(identityThreshold))
            throw new ArgumentException("Identity threshold must be in [0, 1]", nameof(identityThreshold));
        if (coverageThreshold is < 0 or > 1 || double.IsNaN(coverageThreshold))
            throw new ArgumentException("Coverage threshold must be in [0, 1]", nameof(coverageThreshold));
        if (minLengthFraction is < 0 or > 1 || double.IsNaN(minLengthFraction))
            throw new ArgumentException("Minimum length fraction must be in [0, 1]", nameof(minLengthFraction));
        if (neighborhoodThreshold < 1)
            throw new ArgumentException("Neighborhood threshold must be at least 1", nameof(neighborhoodThreshold));
        if (twoHitWindow < 0)
            throw new ArgumentException("Two-hit window must be non-negative", nameof(twoHitWindow));
        if (!(maxEValue > 0))
            throw new ArgumentException("E-value cut-off must be positive", nameof(maxEValue));

        return SourceGa.AssessProteinCompleteness(
            assembly.Select(s => (s.Id, s.Sequence)),
            markerProteins.Select(s => (s.Id, s.Sequence)),
            identityThreshold, coverageThreshold, minLengthFraction, neighborhoodThreshold, twoHitWindow, maxEValue, ResolveGeneticCode(geneticCode), sumStatistics,
            ResolveProteinExtension(extension), ResolveCompositionBasedStatistics(compositionBasedStatistics));
    }

    // ---- Profile-HMM (BUSCO-style) completeness (B10 R1-WP22b, A11-1) ----
    [McpServerTool(Name = "assess_profile_completeness", Title = "Assembly — BUSCO-style completeness with profile HMMs", ReadOnly = true)]
    [Description("Assess assembly completeness with BUSCO profile HMMs (HMMER3 text, one model per entry; the id is the BUSCO id): every profile is searched with the Plan7 hmmsearch-parity pipeline (the hmmsearch filter cascade MSV / bias filter / Viterbi / Forward with the F1 0.02, F2 1e-3, F3 1e-5 defaults, null2-corrected sequence score, domain envelopes with HMM coordinates from the optimal-accuracy alignment) against the stop-delimited ORF segments of the six-frame translation of the assembly (BUSCO's default genome mode instead maps the lineage proteins to the genome with miniprot and searches the translated hits: assess_busco_genome_completeness), and classified by a port of BUSCO 6.1.0 hmmer.py with the length rule of datasetVersion (odb10 default: score >= scores_cutoff, matched HMM length vs mean +/- 2 sigma of lengths_cutoff: complete / very large / fragment; odb12: matched length >= 0.8 x profile length; odb12.2: target length window from the median and scaled MAD; then duplicate removal, 0.85 x best-score filter): single-copy, duplicated, fragmented, missing; BUSCO percentages and C:S:D:F:M notation.")]
    public static SourceGa.CompletenessResult AssessProfileCompleteness(
        [Description("Assembled nucleotide sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Profile HMMs: id = BUSCO id, sequence = HMMER3 text of the model.")] IReadOnlyList<NamedSequence> profiles,
        [Description("BUSCO scores_cutoff file content: one 'id score' per line.")] string scoresCutoff,
        [Description("BUSCO lengths_cutoff file content: odb10 'id ? sd length', odb12.2 'id median scaled_MAD' per line; ignored (may be empty) for datasetVersion odb12.")] string lengthsCutoff,
        [Description("Shortest ORF segment searched in residues (default 1 = all).")] int minOrfLength = 1,
        [Description("NCBI genetic code (translation table) number of the six-frame translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange.")] int geneticCode = 1,
        [Description("BUSCO 6.1.0 length rule: 'odb10' (default; zeta of the matched HMM length), 'odb12' (legacy, no lengths_cutoff: complete iff matched HMM length >= 0.8 x profile length) or 'odb12.2' (target length within [min(0.9 med, med - min(25, 2 smad), 0.8 profile length), 1.5 med]).")] string datasetVersion = "odb10",
        [Description("Apply the hmmsearch filter cascade (MSV, bias filter, Viterbi, Forward; default true = hmmsearch default; false = --max).")] bool hmmerFilters = true,
        [Description("hmmsearch --F1: MSV stage P-value threshold (default 0.02).")] double f1 = 0.02,
        [Description("hmmsearch --F2: Viterbi stage P-value threshold (default 0.001).")] double f2 = 1e-3,
        [Description("hmmsearch --F3: Forward stage P-value threshold (default 1e-5).")] double f3 = 1e-5,
        [Description("Use the biased-composition filter HMM (default true; false = hmmsearch --nobias).")] bool biasFilter = true)
    {
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        if (profiles is null)
            throw new ArgumentException("Profiles cannot be null", nameof(profiles));
        if (scoresCutoff is null)
            throw new ArgumentException("Scores cutoff cannot be null", nameof(scoresCutoff));
        var version = ResolveBuscoVersion(datasetVersion);
        if (lengthsCutoff is null && version != SourceGa.BuscoDatasetVersion.Odb12)
            throw new ArgumentException("Lengths cutoff cannot be null", nameof(lengthsCutoff));
        if (minOrfLength < 1)
            throw new ArgumentException("Minimum ORF length must be at least 1", nameof(minOrfLength));
        if (!(f1 >= 0 && f2 >= 0 && f3 >= 0))
            throw new ArgumentException("F1, F2 and F3 must be non-negative", nameof(f1));

        return SourceGa.AssessProfileCompleteness(
            assembly.Select(s => (s.Id, s.Sequence)),
            profiles.Select(s => (s.Id, s.Sequence)),
            scoresCutoff, lengthsCutoff, minOrfLength, ResolveGeneticCode(geneticCode), version,
            new Seqeron.Genomics.Analysis.Plan7ProfileHmm.Plan7SearchOptions(hmmerFilters, f1, f2, f3, biasFilter));
    }

    // ---- BUSCO genome mode, default eukaryote (Miniprot) pipeline (B10 R10-WP5, A22-1) ----
    [McpServerTool(Name = "assess_busco_genome_completeness", Title = "Assembly — BUSCO genome mode (Miniprot pipeline)", ReadOnly = true)]
    [Description("BUSCO genome-mode completeness with BUSCO's default eukaryote pipeline (BUSCO >= 5.7: Miniprot; no species training): the lineage reference proteins (refseq_db.faa; ids '<busco id>_<n>...') are mapped to the assembly with the miniprot port (sketch index, chaining, region refinement, nasw alignment; command line 'miniprot --trans -u -I --outs 0.95 --gff': maximum intron from the genome size, hits scoring >= 0.95 x the best kept), the hits are grouped by BUSCO id and a hit overlapping a better hit of its group by > 80 % is dropped (MiniprotAlignRunner.parse_output), the translated protein of every hit (##STA) is searched with that BUSCO's profile HMM (hmmsearch parity: filter cascade, null2, E-value over the BUSCO's proteins), and the domain tables go through BUSCO's hmmer.py (length rule of datasetVersion, duplicate removal, 0.85 x best-score filter), GenomeAnalysis.validate_output (exon-level overlap resolution between different BUSCOs with trimming) and the miniprot branch of consolidate_busco_lists (copies without internal stop preferred). Returns the counts (single-copy, duplicated, fragmented, missing, C:S:D:F:M percentages), per-BUSCO calls with gene ids contig:start-end, the genes, the percentage of Complete BUSCOs with internal stops and the average identity. stopCodonSource 'busco' (default) reproduces BUSCO's stop_codon_count, which reads PAF column 17 (da:i:, distance to the start codon) instead of st:i:; 'miniprot' uses the in-frame stop count.")]
    public static SourceGa.BuscoGenomeReport AssessBuscoGenomeCompleteness(
        [Description("Assembled nucleotide sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Lineage reference proteins (refseq_db.faa): id '<busco id>_<n>[:...]' (the BUSCO id is the text before the first '_'), sequence = amino acids.")] IReadOnlyList<NamedSequence> refseqProteins,
        [Description("Profile HMMs: id = BUSCO id, sequence = HMMER3 text of the model.")] IReadOnlyList<NamedSequence> profiles,
        [Description("BUSCO scores_cutoff file content: one 'id score' per line.")] string scoresCutoff,
        [Description("BUSCO lengths_cutoff file content: odb10 'id ? sd length', odb12.2 'id median scaled_MAD' per line; ignored (may be empty) for datasetVersion odb12.")] string lengthsCutoff,
        [Description("BUSCO 6.1.0 length rule: 'odb10' (default), 'odb12' (legacy, matched HMM length >= 0.8 x profile length) or 'odb12.2' (target length window from median and scaled MAD).")] string datasetVersion = "odb10",
        [Description("Source of the per-hit stop-codon count: 'busco' (default, verbatim BUSCO: PAF column 17) or 'miniprot' (in-frame stops, st:i:).")] string stopCodonSource = "busco",
        [Description("Apply the hmmsearch filter cascade (default true; false = --max).")] bool hmmerFilters = true,
        [Description("miniprot -k: k-mer size of the index (default 6).")] int miniprotKmer = 6,
        [Description("miniprot -L: minimum ORF length to index, in codons (default 30).")] int miniprotMinOrfLength = 30)
    {
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        if (refseqProteins is null)
            throw new ArgumentException("Reference proteins cannot be null", nameof(refseqProteins));
        if (profiles is null)
            throw new ArgumentException("Profiles cannot be null", nameof(profiles));
        if (scoresCutoff is null)
            throw new ArgumentException("Scores cutoff cannot be null", nameof(scoresCutoff));
        var version = ResolveBuscoVersion(datasetVersion);
        if (lengthsCutoff is null && version != SourceGa.BuscoDatasetVersion.Odb12)
            throw new ArgumentException("Lengths cutoff cannot be null", nameof(lengthsCutoff));
        var source = (stopCodonSource ?? "busco").Trim().ToLowerInvariant() switch
        {
            "busco" => SourceGa.BuscoStopCodonSource.BuscoColumn17,
            "miniprot" => SourceGa.BuscoStopCodonSource.InFrameStops,
            _ => throw new ArgumentException("stopCodonSource must be 'busco' or 'miniprot'", nameof(stopCodonSource)),
        };
        var options = new SourceGa.BuscoGenomeOptions
        {
            DatasetVersion = version,
            StopCodonSource = source,
            MiniprotIndex = new SourceGa.MiniprotIndexOptions { Kmer = miniprotKmer, MinAaLength = miniprotMinOrfLength },
            Filters = hmmerFilters ? null : Seqeron.Genomics.Analysis.Plan7ProfileHmm.Plan7SearchOptions.Max,
        };
        return SourceGa.AssessBuscoGenomeCompleteness(
            assembly.Select(s => (s.Id, s.Sequence)), refseqProteins.Select(s => (s.Id, s.Sequence)), profiles.Select(s => (s.Id, s.Sequence)),
            scoresCutoff, lengthsCutoff, options);
    }

    private static SourceGa.BuscoRelease ResolveBuscoRelease(string? name) => (name ?? "busco6").Trim().ToLowerInvariant() switch
    {
        "busco6" or "6" or "6.1.0" => SourceGa.BuscoRelease.Busco6,
        "busco5" or "5" or "5.5.0" => SourceGa.BuscoRelease.Busco5,
        _ => throw new ArgumentException("release must be 'busco6' or 'busco5'", nameof(name)),
    };

    private static SourceGa.BuscoDatasetVersion ResolveBuscoVersion(string? name) => (name ?? "odb10").Trim().ToLowerInvariant() switch
    {
        "odb10" => SourceGa.BuscoDatasetVersion.Odb10,
        "odb12" => SourceGa.BuscoDatasetVersion.Odb12,
        "odb12.2" or "odb12_2" => SourceGa.BuscoDatasetVersion.Odb12_2,
        _ => throw new ArgumentException("datasetVersion must be 'odb10', 'odb12' or 'odb12.2'", nameof(name)),
    };

    // ---- GenomeScope 2.0 k-mer spectrum fit (B10 R1-WP23, A11-4) ----
    [McpServerTool(Name = "fit_genomescope_model", Title = "Assembly — GenomeScope 2.0 k-mer spectrum model fit", ReadOnly = true)]
    [Description("Fit the GenomeScope 2.0 negative-binomial mixture (ploidy 1-6, topology 0 = default or the restricted genotype-class models of -t: 1 for ploidy 1-3, 1-2 for 4, 1-5 for 5, 1-16 for 6, -1 = try all topologies of the ploidy and keep the better; optimizer 'minpack' (default: port of MINPACK lmdif with the clamped bounds of minpack.lm nlsLM, factor 0.1, maxiter 200, as GenomeScope runs it) or 'boundedLm' (the former default: the library's bounded Levenberg-Marquardt); transformExp = GenomeScope --transform_exp t: the fit target is the transformed histogram x^t*y, default 1) to a k-mer count histogram and report haploid genome size, heterozygosity (sum of the het rates), repeat length and fraction, unique length, per-base sequencing error rate, k-mer coverage, over-dispersion and model amplitude. The last histogram row is dropped as the overflow bin (as genomescope.R) unless dropOverflowBin = false. Fails when no model converges.")]
    public static GenomeScopeFitResult FitGenomeScopeModel(
        [Description("k-mer histogram (coverage, frequency), ascending coverage from 1 (jellyfish histo / kmc_tools histogram).")] IReadOnlyList<KmerHistogramBin> histogram,
        [Description("k-mer length (>= 1).")] int k,
        [Description("Ploidy 1-6 (default 2).")] int ploidy = 2,
        [Description("Ignore k-mers above this coverage; -1 = no limit (GenomeScope --max_kmercov).")] int maxKmerCoverage = -1,
        [Description("Initial k-mer coverage; -1 = detect (GenomeScope --kmercov).")] double initialKmerCoverage = -1,
        [Description("Drop the last histogram row (overflow bin), as genomescope.R (default true).")] bool dropOverflowBin = true,
        [Description("GenomeScope -t topology: 0 (default), 1..max of the ploidy (ploidy 1-3: 1; 4: 2; 5: 5; 6: 16) or -1 to fit all topologies of the ploidy and keep the best.")] int topology = 0,
        [Description("Optimiser: 'minpack' (default; MINPACK lmdif as R's nlsLM: clamped bounds, forward-difference Jacobian, factor 0.1, maxiter 200) or 'boundedLm' (the library's bounded Levenberg-Marquardt, the default before R10-WP2).")] string optimizer = "minpack",
        [Description("GenomeScope --transform_exp: the model is fitted to x^transformExp * y vs x (default 1; integer in [-10, 10]).")] int transformExp = 1)
    {
        if (histogram is null)
            throw new ArgumentException("Histogram cannot be null", nameof(histogram));
        if (transformExp is < -10 or > 10)
            throw new ArgumentException("transformExp must be within [-10, 10]", nameof(transformExp));
        if (k < 1)
            throw new ArgumentException("k must be at least 1", nameof(k));
        if (ploidy is < 1 or > 6)
            throw new ArgumentException("Ploidy must be between 1 and 6", nameof(ploidy));

        var f = SourceGa.FitGenomeScopeModel(
            histogram.Select(b => (b.Coverage, b.Frequency)), k, ploidy, maxKmerCoverage, initialKmerCoverage, dropOverflowBin, topology,
            optimizer?.Trim().ToLowerInvariant() switch
            {
                "boundedlm" or "bounded-lm" => SourceGa.GenomeScopeOptimizer.BoundedLevenbergMarquardt,
                "minpack" or "nlslm" or "default" or null => SourceGa.GenomeScopeOptimizer.Minpack,
                _ => throw new ArgumentException("optimizer must be 'boundedLm' or 'minpack'", nameof(optimizer)),
            },
            transformExp)
            ?? throw new InvalidOperationException("GenomeScope model did not converge");
        return new GenomeScopeFitResult(
            f.Ploidy, f.K, f.Repetitiveness, f.Heterozygosities, f.Heterozygosity, f.KmerCoverage, f.KmerCoverageStdErr,
            f.Bias, f.ModelLength, f.GenomeSize, f.RepeatLength, f.UniqueLength,
            f.GenomeSize > 0 ? f.RepeatLength / f.GenomeSize : 0.0, f.ErrorRate, f.ErrorKmers, f.TotalKmers, f.Deviance, f.Round, f.Topology);
    }

    // ---- Spliced protein-to-genome alignment (B10 R1-WP23, A11-3b) ----
    [McpServerTool(Name = "find_spliced_protein_hits", Title = "Assembly — Spliced protein-to-genome alignment (miniprot model)", ReadOnly = true)]
    [Description("Aligns one protein marker to an assembly with splicing (miniprot model): tblastn-style seed hits (E-value <= seedMaxEValue) define genomic windows on either strand; the window is aligned by a local spliced dynamic programme with BLOSUM62 matches (search = miniprot instead runs miniprot's own mp_align: anchor-gap global DP and X-drop 5'/3' extension of the nasw kernel, ranked by dp_max, with optional --spsc splice scores), affine protein gaps (11 + k), codon deletions, frameshifts (23) and introns in phase 0, 1 and 2 (intron open 29 + donor/acceptor penalties by signal: GT..AG 0, GT weak context 8, GC donor 15, AT..AC 21, other 30). Returns per locus the exon list (0-based inclusive contig coordinates and marker residue ranges), the intron signals (e.g. GT-AG), score, identity and marker coverage, and the miniprot stop accounting: stopCodons (n_stop, in-frame stop codons in match columns, deleted codons and joined codons of split residues; > 0 = frame-disrupted / pseudogene-like), exonStopCodons (per exon), distStop (dist_stop: nucleotides from the alignment end to the nearest in-frame stop downstream within the window, -1 none) and terminalStop (the stop_codon feature: the 3 nt after the last exon, present when the alignment reaches the marker end and the next codon is a stop, else null). compleasm ignores stops, so they do not change the completeness classification.")]
    public static SplicedProteinHitsResult FindSplicedProteinHits(
        [Description("Marker protein sequence (amino-acid letters, non-empty).")] string markerSequence,
        [Description("Assembled nucleotide sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Minimum intron length (default 30; at least 4).")] int minIntron = SourceGa.DefaultSplicedMinIntron,
        [Description("Maximum intron length for window sizing (default 10000; at least minIntron).")] int maxIntron = SourceGa.DefaultSplicedMaxIntron,
        [Description("E-value cut-off of the seed hits (> 0; default 1e-3).")] double seedMaxEValue = SourceGa.DefaultProteinMaxEValue,
        [Description("NCBI genetic code (translation table) number of the spliced codon scoring and seed translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange.")] int geneticCode = 1,
        [Description("Search layer: 'seeds' (default; tblastn-style seeds) or 'miniprot' (miniprot's own sketch index, anchor chaining, region refinement and alignment window; seedMaxEValue and maxIntron are then unused, miniprotMaxIntron applies).")] string search = "seeds",
        [Description("miniprot -k: k-mer size of the index (default 6; miniprot search only).")] int miniprotKmer = 6,
        [Description("miniprot -M: modimizer bits, sample rate 1/2^M (default 1; miniprot search only).")] int miniprotModBit = 1,
        [Description("miniprot -b: bits per block (default 8; miniprot search only).")] int miniprotBlockBits = 8,
        [Description("miniprot -L: minimum ORF length to index, in codons (default 30; miniprot search only).")] int miniprotMinOrfLength = 30,
        [Description("miniprot -G: maximum intron size (default 200000; miniprot search only).")] int miniprotMaxIntron = 200000,
        [Description("miniprot -l: k-mer size of the refinement round (default 5; miniprot search only).")] int miniprotKmer2 = 5,
        [Description("miniprot --outs: output hits must score at least this fraction of the best (default 0.99; miniprot search only).")] double miniprotOutSimilarity = 0.99,
        [Description("miniprot -O: gap open of the alignment kernel (default 11; miniprot search only).")] int miniprotGapOpen = 11,
        [Description("miniprot -E: gap extension (default 1; miniprot search only).")] int miniprotGapExtend = 1,
        [Description("miniprot -J: intron open penalty (default 29, +10 with spliceScores unless given; miniprot search only).")] int? miniprotIntronOpen = null,
        [Description("miniprot --J2: intron open penalty of the 5'/3' end re-extension (default 19; miniprot search only).")] int? miniprotIntronOpenEnd = null,
        [Description("miniprot -F: frameshift penalty, also the stop-codon score of the matrix (default 23; miniprot search only).")] int miniprotFrameshift = 23,
        [Description("miniprot --xdrop: X-drop of the 5'/3' extensions (default 100; miniprot search only).")] int miniprotXDrop = 100,
        [Description("miniprot -B: bonus for an extension that reaches the protein end (default 5; miniprot search only).")] int miniprotEndBonus = 5,
        [Description("miniprot -j: splice-signal model, 0 none, 1 generic (default), 2 mammal (miniprot search only).")] int miniprotSpliceModel = 1,
        [Description("miniprot --spsc: external splice-site scores (contig, 0-based position, strand '+'/'-', type 'D'/'A', score); null = none (miniprot search only).")] IReadOnlyList<SpliceSiteScore>? spliceScores = null,
        [Description("miniprot -S: no splicing (non-spliced chaining, no pre-chaining; -G 1000 -e 1000 -J 10000 --J2 10000). A miniprotMaxIntron other than 200000 and an explicit miniprotIntronOpen / miniprotIntronOpenEnd override it as options after -S do (miniprot search only).")] bool miniprotNoSplicing = false,
        [Description("miniprot --dbg-aflt: debugging flag of mp_align, no seed filter and one global DP over the whole region instead of patching the gaps between anchors (miniprot search only).")] bool miniprotDebugAlignFilterOff = false)
    {
        if (markerSequence is null)
            throw new ArgumentException("Marker sequence cannot be null", nameof(markerSequence));
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        if (minIntron < 4)
            throw new ArgumentException("Minimum intron length must be at least 4", nameof(minIntron));
        if (maxIntron < minIntron)
            throw new ArgumentException("Maximum intron length cannot be below the minimum", nameof(maxIntron));
        if (!(seedMaxEValue > 0))
            throw new ArgumentException("Seed E-value cut-off must be positive", nameof(seedMaxEValue));

        var mode = ResolveSplicedSearch(search);
        var code = ResolveGeneticCode(geneticCode);
        if (mode == SourceGa.SplicedSearch.Seeds)
            return new(SourceGa.FindSplicedProteinHits(markerSequence, assembly.Select(s => (s.Id, s.Sequence)),
                minIntron, maxIntron, seedMaxEValue, geneticCode: code));
        return new(SourceGa.FindSplicedProteinHits(markerSequence, assembly.Select(s => (s.Id, s.Sequence)), minIntron, maxIntron, seedMaxEValue,
            geneticCode: code, search: mode,
            miniprotIndex: new SourceGa.MiniprotIndexOptions { Kmer = miniprotKmer, ModBit = miniprotModBit, BlockBits = miniprotBlockBits, MinAaLength = miniprotMinOrfLength, GeneticCode = code },
            miniprotMap: (miniprotNoSplicing ? SourceGa.MiniprotMapOptions.NoSplicing() : new SourceGa.MiniprotMapOptions()) with
            {
                MaxIntron = miniprotNoSplicing && miniprotMaxIntron == 200000 ? 1000 : miniprotMaxIntron, Kmer2 = miniprotKmer2, OutSimilarity = (float)miniprotOutSimilarity,
                GapOpen = miniprotGapOpen, GapExtend = miniprotGapExtend,
                IntronOpen = miniprotIntronOpen ?? (miniprotNoSplicing ? 10000 : 29), IntronOpenEnd = miniprotIntronOpenEnd ?? (miniprotNoSplicing ? 10000 : 19),
                KeepIntronOpen = miniprotNoSplicing || miniprotIntronOpen is not null || miniprotIntronOpenEnd is not null, FrameShift = miniprotFrameshift, XDrop = miniprotXDrop,
                DebugAlignFilterOff = miniprotDebugAlignFilterOff,
                EndBonus = miniprotEndBonus, SpliceModel = miniprotSpliceModel,
                SpliceScores = spliceScores?.Select(x => new SourceGa.MiniprotSpliceScore(x.Contig, x.Position, string.IsNullOrEmpty(x.Strand) ? '+' : x.Strand[0],
                    string.IsNullOrEmpty(x.Type) ? 'D' : char.ToUpperInvariant(x.Type[0]), x.Score)).ToList(),
            }));
    }

    private static SourceGa.SplicedSearch ResolveSplicedSearch(string? search) => (search ?? "seeds").Trim().ToLowerInvariant() switch
    {
        "seeds" => SourceGa.SplicedSearch.Seeds,
        "miniprot" => SourceGa.SplicedSearch.Miniprot,
        _ => throw new ArgumentException("Search must be 'seeds' or 'miniprot'", nameof(search)),
    };

    // ---- miniprot search layer (B10 R4-WP10b) ----
    [McpServerTool(Name = "map_miniprot_protein", Title = "Assembly — miniprot index, seeds, chains, regions and alignment windows", ReadOnly = true)]
    [Description("miniprot's search layer for one protein (lh3/miniprot mp_idx_build / mp_map up to mp_align): the assembly is sketched by clean ORFs (stop-free stretches of at least minOrfLength codons per frame, reduced 13-letter alphabet, k-mer k, hash, modimizer sample 1/2^M) into blocks of 2^blockBits nt on both strands; the protein's sampled k-mers are looked up with the box-plot occurrence cut-off, chained at block level (pre-chain) and base level (mp_chain), turned into regions (mp_reg_gen_from_block, mp_set_parent, mp_select_sub -p/-N), refined (re-sketch of the genomic stretch at k = kmer2 and re-chaining) and given the extension window that mp_align aligns. Returns the index size, the query sketch size, the occurrence cut-off, anchor and chain counts and the regions (contig, strand, 0-based half-open contig span, protein span, chain score, anchors, primary/secondary parent) with their alignment windows. Use find_spliced_protein_hits with search = miniprot for the full alignment.")]
    public static MiniprotMappingResult MapMiniprotProtein(
        [Description("Protein sequence (amino-acid letters, non-empty).")] string protein,
        [Description("Assembled nucleotide sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("k-mer size of the index, -k (default 6, 1..7).")] int kmer = 6,
        [Description("Modimizer bits, -M: sample rate 1/2^M (default 1).")] int modBit = 1,
        [Description("Bits per block, -b (default 8).")] int blockBits = 8,
        [Description("Minimum ORF length to index in codons, -L (default 30).")] int minOrfLength = 30,
        [Description("Maximum intron size, -G (default 200000).")] int maxIntron = 200000,
        [Description("k-mer size of the refinement round, -l (default 5).")] int kmer2 = 5,
        [Description("Spliced chaining (default true; false = --no-splice).")] bool spliced = true,
        [Description("Block-level pre-chaining (default true; false = --no-pre-chain).")] bool preChain = true,
        [Description("NCBI genetic code (translation table) number, default 1 = Standard (miniprot -T).")] int geneticCode = 1)
    {
        if (protein is null)
            throw new ArgumentException("Protein cannot be null", nameof(protein));
        if (string.IsNullOrWhiteSpace(protein))
            throw new ArgumentException("Protein cannot be empty", nameof(protein));
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        var code = ResolveGeneticCode(geneticCode);
        var mi = SourceGa.BuildMiniprotIndex(assembly.Select(s => (s.Id, s.Sequence)),
            new SourceGa.MiniprotIndexOptions { Kmer = kmer, ModBit = modBit, BlockBits = blockBits, MinAaLength = minOrfLength, GeneticCode = code });
        var map = SourceGa.MapMiniprotProtein(mi, protein.Trim().ToUpperInvariant(),
            new SourceGa.MiniprotMapOptions { MaxIntron = maxIntron, Kmer2 = kmer2, Spliced = spliced, PreChain = preChain });
        var regions = new List<MiniprotRegionItem>();
        for (int i = 0; i < map.Regions.Count; i++)
        {
            var r = map.Regions[i];
            var w = map.Windows[i];
            int contig = r.Vid >> 1;
            bool rev = (r.Vid & 1) != 0;
            int len = mi.ContigLength(contig);
            long wStart = 0, wEnd = 0;
            if (w.Aligned)
            {
                wStart = rev ? len - w.End : w.Start;
                wEnd = rev ? len - w.Start : w.End;
            }
            regions.Add(new MiniprotRegionItem(mi.ContigId(contig), rev ? '-' : '+',
                rev ? len - r.TargetEnd : r.TargetStart, rev ? len - r.TargetStart : r.TargetEnd, r.QueryStart, r.QueryEnd, r.ChainScore,
                r.UngappedChainScore, r.Count, r.Parent, r.SubCount,
                w.Aligned, wStart, wEnd));
        }
        return new(mi.BlockCount, mi.PairCount, map.Sketch.Count, map.MaxOccurrence, map.Anchors.Count, map.PreChained.Count, map.Chains.Count, regions);
    }

    [McpServerTool(Name = "assess_spliced_protein_completeness", Title = "Assembly — BUSCO-like completeness with spliced protein alignment (miniprot model)", ReadOnly = true)]
    [Description("Assess assembly completeness with protein marker genes aligned with splicing (see find_spliced_protein_hits): each marker is classified with the compleasm rules (identity 0.4 protein default) into complete single-copy / duplicated / fragmented / missing; a gene with introns is one complete hit instead of several fragments. BUSCO percentages and C:S:D:F:M notation.")]
    public static SourceGa.CompletenessResult AssessSplicedProteinCompleteness(
        [Description("Assembled nucleotide sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Marker proteins (geneId, amino-acid sequence).")] IReadOnlyList<NamedSequence> markerProteins,
        [Description("Identity threshold in [0, 1] (compleasm min_identity; protein default 0.4).")] double identityThreshold = SourceGa.DefaultProteinIdentityThreshold,
        [Description("Aligned-fraction threshold for a complete hit in [0, 1] (compleasm min_complete; default 0.9).")] double coverageThreshold = 0.9,
        [Description("Aligned fraction that makes a hit valid regardless of identity, in [0, 1] (compleasm min_length_percent; default 0.6).")] double minLengthFraction = SourceGa.DefaultMarkerMinLengthFraction,
        [Description("Minimum intron length (default 30; at least 4).")] int minIntron = SourceGa.DefaultSplicedMinIntron,
        [Description("Maximum intron length for window sizing (default 10000).")] int maxIntron = SourceGa.DefaultSplicedMaxIntron,
        [Description("E-value cut-off of the seed hits (> 0; default 1e-3).")] double seedMaxEValue = SourceGa.DefaultProteinMaxEValue,
        [Description("NCBI genetic code (translation table) number of the spliced codon scoring and seed translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange.")] int geneticCode = 1)
    {
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        if (markerProteins is null)
            throw new ArgumentException("Marker proteins cannot be null", nameof(markerProteins));
        if (identityThreshold is < 0 or > 1 || double.IsNaN(identityThreshold))
            throw new ArgumentException("Identity threshold must be in [0, 1]", nameof(identityThreshold));
        if (coverageThreshold is < 0 or > 1 || double.IsNaN(coverageThreshold))
            throw new ArgumentException("Coverage threshold must be in [0, 1]", nameof(coverageThreshold));
        if (minLengthFraction is < 0 or > 1 || double.IsNaN(minLengthFraction))
            throw new ArgumentException("Minimum length fraction must be in [0, 1]", nameof(minLengthFraction));
        if (minIntron < 4)
            throw new ArgumentException("Minimum intron length must be at least 4", nameof(minIntron));
        if (maxIntron < minIntron)
            throw new ArgumentException("Maximum intron length cannot be below the minimum", nameof(maxIntron));
        if (!(seedMaxEValue > 0))
            throw new ArgumentException("Seed E-value cut-off must be positive", nameof(seedMaxEValue));

        return SourceGa.AssessSplicedProteinCompleteness(
            assembly.Select(s => (s.Id, s.Sequence)),
            markerProteins.Select(s => (s.Id, s.Sequence)),
            identityThreshold, coverageThreshold, minLengthFraction, minIntron, maxIntron, seedMaxEValue, ResolveGeneticCode(geneticCode));
    }

    private static SourceGa.WindowMaskerCounts? ParseCountsInput(string? text, string? base64)
    {
        if (text is not null && base64 is not null)
            throw new ArgumentException("Give countsText or countsBase64, not both.");
        try
        {
            if (text is not null) return SourceGa.ParseWindowMaskerCounts(text);
            if (base64 is not null) return SourceGa.ParseWindowMaskerCounts(Convert.FromBase64String(base64));
        }
        catch (Exception e) when (e is FormatException or InvalidDataException)
        {
            throw new ArgumentException("Invalid WindowMasker counts file: " + e.Message);
        }

        return null;
    }

    private static WindowMaskerCountsResult CountsResult(SourceGa.WindowMaskerCounts c, string format, int smemMb)
    {
        var fmt = format.ToLowerInvariant() switch
        {
            "ascii" => SourceGa.WindowMaskerCountsFormat.Ascii,
            "binary" => SourceGa.WindowMaskerCountsFormat.Binary,
            "oascii" => SourceGa.WindowMaskerCountsFormat.OAscii,
            "obinary" => SourceGa.WindowMaskerCountsFormat.OBinary,
            _ => throw new ArgumentException("format must be ascii, binary, oascii or obinary", nameof(format)),
        };
        if (smemMb < 1)
            throw new ArgumentException("smem must be >= 1", nameof(smemMb));
        bool text = fmt is SourceGa.WindowMaskerCountsFormat.Ascii or SourceGa.WindowMaskerCountsFormat.OAscii;
        var bytes = c.ToBytes(fmt, smemMb);
        return new WindowMaskerCountsResult(format.ToLowerInvariant(), c.UnitSize, c.TLow, c.TExtend, c.TThreshold, c.THigh, c.UnitCount,
            text ? System.Text.Encoding.ASCII.GetString(bytes) : null, text ? null : Convert.ToBase64String(bytes));
    }

    [McpServerTool(Name = "windowmasker_counts", Title = "Assembly — WindowMasker unit counts (mk_counts)", ReadOnly = true)]
    [Description("NCBI WindowMasker unit-counts database of a genome (windowmasker -mk_counts): counts every canonical unit (both strands pooled; windows with non-ACGT bases skipped), derives t_low / t_extend / t_threshold / t_high from the distribution percentiles (-th 90,99,99.5,99.8) and writes the file in -sformat ascii (text), oascii (text hash table, -smem), binary or obinary (base64 of the bytes). Output is byte-identical to the BLAST+ 2.12.0 windowmasker. Feed ascii/oascii text to find_repetitive_regions(countsText) (windowmasker -ustat) to mask other sequences with the genome's counts. -checkdup (log-only warnings in the toolkit) and -mem do not change the counts. The toolkit has no discontiguous-pattern counts.")]
    public static WindowMaskerCountsResult WindowMaskerCounts(
        [Description("The genome (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("Unit size 1..16 (-unit). Default null/0 = from the genome size: the largest k <= 15 with genomeSize / 4^k >= 5, plus one.")] int? unitSize = null,
        [Description("Genome size for the unit-size rule (-genome_size); default null = total length of the sequences.")] long? genomeSize = null,
        [Description("-t_low: store only units counted at least this often (0/null = derive from the 90th percentile in a second pass).")] int? lowCount = null,
        [Description("-t_high: cap of the stored counts (0/null = derive from the 99.8th percentile). With lowCount also given a single pass is made.")] int? highCount = null,
        [Description("Output format -sformat: ascii (default), oascii, binary, obinary.")] string format = "ascii",
        [Description("-smem for oascii/obinary: target size in MB of the hash table (default 512).")] int smemMb = 512,
        [Description("-meta: note written as the ##note: header line.")] string? metadata = null,
        [Description("Percentile of t_low (default 90).")] double lowPercentile = 90.0,
        [Description("Percentile of t_extend (default 99).")] double extendPercentile = 99.0,
        [Description("Percentile of t_threshold (default 99.5).")] double thresholdPercentile = 99.5,
        [Description("Percentile of t_high (default 99.8).")] double highPercentile = 99.8)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        SourceGa.WindowMaskerCounts counts;
        try
        {
            counts = SourceGa.GenerateWindowMaskerCounts(sequences.Select(s => (s.Id, s.Sequence)), unitSize, genomeSize, lowCount, highCount,
                [lowPercentile, extendPercentile, thresholdPercentile, highPercentile], metadata);
        }
        catch (ArgumentOutOfRangeException e)
        {
            throw new ArgumentException(e.Message, e.ParamName);
        }

        return CountsResult(counts, format, smemMb);
    }

    [McpServerTool(Name = "convert_windowmasker_counts", Title = "Assembly — Convert WindowMasker counts (convert)", ReadOnly = true)]
    [Description("windowmasker -convert: reads a WindowMasker unit-counts file (ascii or oascii text, or any format as base64) and rewrites it in another -sformat (ascii, oascii with -smem, binary, obinary base64) with the same units, counts and t_low / t_extend / t_threshold / t_high; the note of the input is kept unless metadata is given and the ascii statistics comments are not carried over. Byte-identical to the BLAST+ 2.12.0 windowmasker -convert (the converter always writes the obinary cache bit array).")]
    public static WindowMaskerCountsResult ConvertWindowMaskerCounts(
        [Description("Counts file as text (ascii or oascii).")] string? countsText = null,
        [Description("Counts file as base64 of its bytes (any format); exclusive with countsText.")] string? countsBase64 = null,
        [Description("Output format -sformat: ascii (default), oascii, binary, obinary.")] string format = "ascii",
        [Description("-smem for oascii/obinary (default 512).")] int smemMb = 512,
        [Description("-meta replacing the input's note.")] string? metadata = null)
    {
        var counts = ParseCountsInput(countsText, countsBase64)
            ?? throw new ArgumentException("countsText or countsBase64 is required.");
        return CountsResult(SourceGa.ConvertWindowMaskerCounts(counts, metadata), format, smemMb);
    }

    [McpServerTool(Name = "window_masker_thresholds", Title = "Assembly — WindowMasker count-database thresholds", ReadOnly = true)]
    [Description("NCBI WindowMasker thresholds T_low / T_extend / T_threshold / T_high from percentiles of the pooled unit-count distribution of the sequences (windowmasker -mk_counts; defaults -th 90,99,99.5,99.8; units counted on both strands, counts above 500 pooled): threshold j is the smallest count whose cumulative share of distinct units reaches percentile j. useMinCount = (T_low+1)/2 is the default score of a rare unit. These are the values find_repetitive_regions derives when given percentiles. With a discontiguous pattern the units are the pattern units and kmerSize is ignored.")]
    public static SourceGa.WindowMaskerThresholds WindowMaskerThresholds(
        [Description("Sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("K-mer size (default 15; >= 1; ignored with a pattern).")] int kmerSize = 15,
        [Description("T_low percentile (0,100] (default 90).")] double lowPercentile = 90.0,
        [Description("T_extend percentile (0,100] (default 99).")] double extendPercentile = 99.0,
        [Description("T_threshold percentile (0,100] (default 99.5).")] double thresholdPercentile = 99.5,
        [Description("T_high percentile (0,100] (default 99.8).")] double highPercentile = 99.8,
        [Description("Discontiguous unit mask, e.g. '1101' (default none = contiguous k-mers).")] string? pattern = null)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        if (kmerSize <= 0 && pattern is null)
            throw new ArgumentException("K-mer size must be positive", nameof(kmerSize));

        return SourceGa.ComputeWindowMaskerThresholds(
            sequences.Select(s => (s.Id, s.Sequence)), kmerSize, lowPercentile, extendPercentile, thresholdPercentile, highPercentile, pattern);
    }

    [McpServerTool(Name = "filter_by_length", Title = "Assembly — Filter sequences by length", ReadOnly = true)]
    [Description("Keeps, in input order, the sequences with minLength <= length <= maxLength (both bounds inclusive, as QUAST --min-contig and seqkit seq -m/-M); length counts every character, N included. A minimum above the maximum yields nothing.")]
    public static NamedSequencesResult FilterByLength(
        [Description("Sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("Minimum length, inclusive (default 0).")] int minLength = 0,
        [Description("Maximum length, inclusive (default int.MaxValue).")] int maxLength = int.MaxValue)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));

        return new(SourceGa.FilterByLength(sequences.Select(s => (s.Id, s.Sequence)), minLength, maxLength)
            .Select(s => new NamedSequence(s.Id, s.Sequence))
            .ToList());
    }

    [McpServerTool(Name = "sort_by_length", Title = "Assembly — Sort sequences by length", ReadOnly = true)]
    [Description("Sorts sequences by length, descending by default; stable (equal lengths keep their input order).")]
    public static NamedSequencesResult SortByLength(
        [Description("Sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("Longest first (default true); false = shortest first.")] bool descending = true)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));

        return new(SourceGa.SortByLength(sequences.Select(s => (s.Id, s.Sequence)), descending)
            .Select(s => new NamedSequence(s.Id, s.Sequence))
            .ToList());
    }

    [McpServerTool(Name = "format_agp", Title = "Assembly — AGP v2.1 text from scaffolds", ReadOnly = true)]
    [Description("Writes the scaffold structure of analyze_scaffolds as an NCBI AGP v2.1 file (tab-separated, 1-based inclusive): per scaffold the parts in order, components of type W (WGS contig, component id {scaffold}_contig{n}, component 1..length, orientation +) and gaps of type N (specified size) or U (unknown size: exactly 100 N) with the caller-supplied gap type (column 7b), linkage (8b) and linkage evidence (9b). The AGP specification defines no defaults for 7b/8b/9b and a FASTA carries no linkage evidence, so they are required. gapType: scaffold, contig, centromere, short_arm, heterochromatin, telomere, repeat, contamination. Valid combinations (NCBI 'Describing breaks and continuity'): scaffold/contamination with linkage true; contig and the biological types with false; repeat either. linkageEvidence: na (exactly when linkage is false), paired-ends, align_genus, align_xgenus, align_trnscpt, within_clone, clone_contig, map, pcr, proximity_ligation, strobe, unspecified (contamination), several joined with ';'. A scaffold starting or ending with a gap is refused unless the gap type is biological (centromere, short_arm, heterochromatin, telomere); an empty scaffold is refused.")]
    public static AgpTextResult FormatAgp(
        [Description("Scaffolds (id, sequence).")] IReadOnlyList<NamedSequence> scaffolds,
        [Description("AGP column 7b of every gap line: scaffold, contig, centromere, short_arm, heterochromatin, telomere, repeat or contamination.")] string gapType,
        [Description("AGP column 8b: evidence of linkage across the gaps (true = yes, false = no).")] bool linkage,
        [Description("AGP column 9b: linkage evidence (na when linkage is false), several joined with ';'.")] string linkageEvidence,
        [Description("Minimum N-run length that is a gap (default 10).")] int minGapLength = SourceGa.DefaultScaffoldGapMinLength,
        [Description("QUAST correct_seq: treat every non-ACGT symbol as N (default true); false = only N/n.")] bool nonAcgtAsGap = true,
        [Description("Start with the '##agp-version 2.1' pragma line (default true).")] bool includeVersionPragma = true)
    {
        if (scaffolds is null)
            throw new ArgumentException("Scaffolds cannot be null", nameof(scaffolds));
        if (gapType is null)
            throw new ArgumentException("Gap type cannot be null", nameof(gapType));
        if (linkageEvidence is null)
            throw new ArgumentException("Linkage evidence cannot be null", nameof(linkageEvidence));
        if (minGapLength <= 0)
            throw new ArgumentException("Minimum gap length must be positive", nameof(minGapLength));

        var structures = SourceGa.AnalyzeScaffolds(scaffolds.Select(s => (s.Id, s.Sequence)), minGapLength, nonAcgtAsGap).ToList();
        return new(SourceGa.FormatAgp(structures, gapType, linkage, linkageEvidence, includeVersionPragma), structures.Count);
    }

    // ===== R3-WP4b (A20-19): tools for public library APIs that had none =====

    [McpServerTool(Name = "format_delta", Title = "Assembly — nucmer delta file text (FormatDelta)", ReadOnly = true)]
    [Description("Writes nucmer alignment records (as returned by nucmer_align_assemblies / delta_filter_alignments) as a MUMmer delta file: line 1 'referencePath queryPath', line 2 'NUCMER', then per reference/query sequence pair a '>reference query referenceLength queryLength' header followed, per alignment, by 'sR eR sQ eQ errors similarityErrors nonAlphas' and the delta values (indel positions, one per line) closed by 0. Coordinates are 1-based inclusive; queryStart > queryEnd = reverse strand. The file layout of MUMmer 4 nucmer/delta-filter output (show-coords, show-snps and dnadiff read it).")]
    public static DeltaTextResult FormatDelta(
        [Description("Alignments {reference, query, referenceLength, queryLength, referenceStart, referenceEnd, queryStart, queryEnd, errors, similarityErrors, nonAlphas, delta}.")] IReadOnlyList<SourceGa.NucmerAlignment> alignments,
        [Description("Path written on line 1 for the reference (default reference.fa).")] string referencePath = "reference.fa",
        [Description("Path written on line 1 for the query (default query.fa).")] string queryPath = "query.fa")
    {
        if (alignments is null)
            throw new ArgumentException("Alignments cannot be null", nameof(alignments));
        return new(SourceGa.FormatDelta(alignments, referencePath, queryPath));
    }

    // ===== R4-WP11c (A21-39): promer (protein MUMmer) =====

    private static SourceGa.PromerOptions PromerOptionsOf(int minMatch, int minCluster, int maxGap, double diagonalFactor, int breakLength, int matrix,
        int maskLength, bool uniqueInBoth, bool maxMatch, bool extend, bool optimize)
    {
        if (maxMatch && uniqueInBoth)
            throw new ArgumentException("maxMatch and uniqueInBoth conflict (promer: multiple matching algorithms selected)", nameof(maxMatch));
        return new SourceGa.PromerOptions
        {
            MinMatch = minMatch, MinCluster = minCluster, MaxGap = maxGap, DiagonalFactor = diagonalFactor, BreakLength = breakLength,
            Matrix = matrix, MaskLength = maskLength, UniqueInBoth = uniqueInBoth, MaxMatch = maxMatch, Extend = extend, Optimize = optimize,
        };
    }

    [McpServerTool(Name = "promer_align_assemblies", Title = "Assembly — promer alignments (six-frame protein MUMmer, PROMER delta)", ReadOnly = true)]
    [Description("MUMmer 4 promer alignment of assembly 2 (query) against assembly 1 (reference) in amino-acid space: both DNA inputs are translated in all six frames and masked (prepro), anchors come from the protein mummer match finder (-mumreference by default, -l 6 amino acids), clustered by mgaps (-l 20 -s 30 -f .11, fixed diagonal difference 5), then extended by postpro with a BLOSUM matrix (-x 1 BLOSUM45, 2 BLOSUM62, 3 BLOSUM80; gap open -10, extend -1; break length -b 60 amino acids). Returns the PROMER delta records and the delta file text. Coordinates are DNA, 1-based inclusive; start > end marks a reverse-strand frame of either sequence; delta values count amino acids (1 step = 3 nucleotides); referenceFrame/queryFrame are +1..+3 / -1..-3 as show-coords recovers them. Defaults of promer: -l 6, -c 20, -g 30, -d .11, -b 60, -x 2, -m 8, extension and optimisation on. maxMatch = --maxmatch, uniqueInBoth = --mum (they conflict).")]
    public static PromerAlignmentsResult PromerAlignAssemblies(
        [Description("Assembly 1 sequences (reference).")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences (query).")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Minimum length of a single match in amino acids (promer -l; default 6; at least 2).")] int minMatch = 6,
        [Description("Minimum cluster length in amino acids (promer -c; default 20).")] int minCluster = 20,
        [Description("Maximum gap between adjacent matches of a cluster in amino acids (promer -g; default 30).")] int maxGap = 30,
        [Description("Diagonal difference separation factor (promer -d; default 0.11).")] double diagonalFactor = 0.11,
        [Description("Extension break length in amino acids (promer -b; 1..10000, default 60).")] int breakLength = 60,
        [Description("Alignment matrix: 1 BLOSUM45, 2 BLOSUM62 (default), 3 BLOSUM80 (promer -x; MUMmer's own BLOSUM80 table).")] int matrix = 2,
        [Description("Maximum bookend masking length in amino acids (promer -m; default 8).")] int maskLength = 8,
        [Description("Anchors unique in both the reference and the query frame (promer --mum) instead of the reference only (--mumreference, default).")] bool uniqueInBoth = false,
        [Description("All maximal exact matches regardless of uniqueness (promer --maxmatch); conflicts with uniqueInBoth.")] bool maxMatch = false,
        [Description("Extend alignments off the clusters (false = promer --noextend).")] bool extend = true,
        [Description("Optimise alignment ends (false = promer --nooptimize).")] bool optimize = true,
        [Description("Reference path written on line 1 of the delta text (default reference.fa).")] string referencePath = "reference.fa",
        [Description("Query path written on line 1 of the delta text (default query.fa).")] string queryPath = "query.fa")
    {
        ArgumentNullException.ThrowIfNull(assembly1);
        ArgumentNullException.ThrowIfNull(assembly2);
        var opts = PromerOptionsOf(minMatch, minCluster, maxGap, diagonalFactor, breakLength, matrix, maskLength, uniqueInBoth, maxMatch, extend, optimize);
        var items = SourceGa.PromerAlign(assembly1.Select(s => (s.Id, s.Sequence)).ToList(), assembly2.Select(s => (s.Id, s.Sequence)).ToList(), opts);
        return new(items, SourceGa.FormatPromerDelta(items, referencePath, queryPath));
    }

    [McpServerTool(Name = "promer_clusters_assemblies", Title = "Assembly — promer match clusters (mgaps in amino-acid space, .cluster file)", ReadOnly = true)]
    [Description("The cluster half of MUMmer 4 promer (promer --nodelta, postpro -d): the mgaps clusters of protein matches between the six-frame translations of assembly 2 (query) and assembly 1 (reference), split per reference record and frame pair and sorted by first reference start, as the .cluster file lists them. Items give the amino-acid matches (1-based starts in the frame translation); clusterText is the .cluster file text (DNA starts, lengths x 3, gaps). Frames are +1..+3 / -1..-3. Same options and defaults as promer_align_assemblies.")]
    public static PromerClustersResult PromerClustersAssemblies(
        [Description("Assembly 1 sequences (reference).")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences (query).")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Minimum length of a single match in amino acids (promer -l; default 6; at least 2).")] int minMatch = 6,
        [Description("Minimum cluster length in amino acids (promer -c; default 20).")] int minCluster = 20,
        [Description("Maximum gap between adjacent matches of a cluster in amino acids (promer -g; default 30).")] int maxGap = 30,
        [Description("Diagonal difference separation factor (promer -d; default 0.11).")] double diagonalFactor = 0.11,
        [Description("Maximum bookend masking length in amino acids (promer -m; default 8).")] int maskLength = 8,
        [Description("Anchors unique in both the reference and the query frame (promer --mum).")] bool uniqueInBoth = false,
        [Description("All maximal exact matches regardless of uniqueness (promer --maxmatch); conflicts with uniqueInBoth.")] bool maxMatch = false,
        [Description("Reference path written on line 1 of the cluster text (default reference.fa).")] string referencePath = "reference.fa",
        [Description("Query path written on line 1 of the cluster text (default query.fa).")] string queryPath = "query.fa")
    {
        ArgumentNullException.ThrowIfNull(assembly1);
        ArgumentNullException.ThrowIfNull(assembly2);
        var opts = PromerOptionsOf(minMatch, minCluster, maxGap, diagonalFactor, 60, 2, maskLength, uniqueInBoth, maxMatch, true, true);
        var items = SourceGa.FindPromerClusters(assembly1.Select(s => (s.Id, s.Sequence)).ToList(), assembly2.Select(s => (s.Id, s.Sequence)).ToList(), opts);
        return new(items, SourceGa.FormatPromerClusters(items, referencePath, queryPath));
    }

    [McpServerTool(Name = "promer_anchors_assemblies", Title = "Assembly — promer protein match finder (mummer over six-frame translations)", ReadOnly = true)]
    [Description("The protein mummer run of MUMmer 4 promer: maximal exact matches of at least minMatch amino acids between the masked six-frame translation of assembly 1 (reference, all frames of all records concatenated; 1-based start in that text) and every frame of assembly 2 (query, frame 1..6, 4..6 = reverse strand; 1-based start in the masked frame). Match types: unique in the reference (--mumreference, default), unique in both (--mum) or all maximal matches (--maxmatch).")]
    public static PromerAnchorsResult PromerAnchorsAssemblies(
        [Description("Assembly 1 sequences (reference).")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences (query).")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Minimum length of a single match in amino acids (promer -l; default 6; at least 2).")] int minMatch = 6,
        [Description("Maximum bookend masking length in amino acids (promer -m; default 8).")] int maskLength = 8,
        [Description("Anchors unique in both the reference and the query frame (promer --mum).")] bool uniqueInBoth = false,
        [Description("All maximal exact matches regardless of uniqueness (promer --maxmatch); conflicts with uniqueInBoth.")] bool maxMatch = false)
    {
        ArgumentNullException.ThrowIfNull(assembly1);
        ArgumentNullException.ThrowIfNull(assembly2);
        var opts = PromerOptionsOf(minMatch, 20, 30, 0.11, 60, 2, maskLength, uniqueInBoth, maxMatch, true, true);
        return new(SourceGa.FindPromerAnchors(assembly1.Select(s => (s.Id, s.Sequence)).ToList(), assembly2.Select(s => (s.Id, s.Sequence)).ToList(), opts));
    }

    [McpServerTool(Name = "promer_prepro", Title = "Assembly — promer prepro (six-frame translation and bookend masking)", ReadOnly = true)]
    [Description("Stage 1 of MUMmer 4 promer (prepro -r / -q): every record translated in all six frames (translate.cc esttrans algorithm, IUPAC-aware codon table) and masked: a terminator (X for the reference, O for a query) is appended, in a query every X becomes O, every stop becomes J and a stretch of at most maskLength residues between two stops is overwritten by the mask character. A reference gets one header '>allcontigs <fileName>' and all frames concatenated; a query gets a '>id.frame' record per frame; sequence lines hold 60 characters.")]
    public static PromerPreproResult PromerPrepro(
        [Description("Sequences (id, DNA).")] IReadOnlyList<NamedSequence> sequences,
        [Description("true = reference mode (prepro -r), false = query mode (prepro -q).")] bool isReference = true,
        [Description("Maximum bookend masking length in amino acids (promer -m; default 8).")] int maskLength = 8,
        [Description("File name written in the reference header (default reference).")] string fileName = "reference")
    {
        ArgumentNullException.ThrowIfNull(sequences);
        if (maskLength < 0)
            throw new ArgumentException("Mask length must be non-negative", nameof(maskLength));
        return new(SourceGa.FormatPromerPrepro(sequences.Select(s => (s.Id, s.Sequence)).ToList(), isReference, maskLength, fileName ?? "reference"));
    }

    // ===== R7-WP3: MUMmer show-coords / show-aligns =====

    [McpServerTool(Name = "show_coords", Title = "Assembly — show-coords of a nucmer/promer delta file", ReadOnly = true)]
    [Description("MUMmer 4.0.1 show-coords of a delta file text (the output of nucmer_align_assemblies / promer_align_assemblies through format_delta / the delta field): the human-readable coordinate list with [S1] [E1] | [S2] [E2] | [LEN 1] [LEN 2] | [% IDY] (promer: [% SIM] [% STP]) columns and, per switch, -b brief (merges overlapping alignments regardless of strand, no identity columns), -B btab, -c coverage, -d frame columns (always for promer), -H no header, -I minimum identity, -k knock out PROmer alignments overlapping another frame by > 50 % (promer only), -l sequence lengths, -L minimum alignment length, -o overlap tags [IDENTITY] [CONTAINED] [CONTAINS] [BEGIN] [END], -q / -r sort by query / reference, -g / -G longest ascending subset (deprecated; ties use the glibc rand() with randomSeed), -T tab-delimited, -w overlap warnings. Identity is capped at 99.99 unless exactly 100, printed with %.2f. Promer rows show the delta (nucleotide) coordinates exactly as 4.0.1 does, because its translation to amino-acid positions is computed in locals only; aminoAcidCoordinates = true prints the amino-acid positions (extension). Returns the stdout text, the printed rows (frames +1..+3 / -1..-3, tags) and the stderr warnings of conflicting switches.")]
    public static ShowCoordsToolResult ShowCoords(
        [Description("Delta file text: 'refPath queryPath', 'NUCMER' or 'PROMER', then '>ref query lenR lenQ' records with alignments (sR eR sQ eQ errors simErrors nonAlphas, delta values, closing 0).")] string deltaText,
        [Description("-b: merge overlapping alignments regardless of match direction or frame; no identity information.")] bool brief = false,
        [Description("-B: btab output (other display switches ignored).")] bool btab = false,
        [Description("-c: coverage columns.")] bool coverage = false,
        [Description("-d: frame columns (promer always).")] bool direction = false,
        [Description("-H: omit the header.")] bool noHeader = false,
        [Description("-I: minimum percent identity to display, 0..100.")] double minIdentity = 0,
        [Description("-k: knock out overlapping alignments of another frame (promer only).")] bool knockout = false,
        [Description("-l: sequence length columns.")] bool sequenceLengths = false,
        [Description("-L: minimum alignment length on both sequences.")] long minLength = 0,
        [Description("-o: annotate maximal alignments (overlaps of reference and query ends).")] bool annotateOverlaps = false,
        [Description("-q: sort by query id and coordinates.")] bool sortByQuery = false,
        [Description("-r: sort by reference id and coordinates.")] bool sortByReference = false,
        [Description("-g: longest-ascending-subset filter (requires -r or -q, else -r is used).")] bool las = false,
        [Description("-G: weighted longest-ascending-subset filter (implies -g).")] bool weightedLas = false,
        [Description("-T: tab-delimited output.")] bool tabular = false,
        [Description("-w: overlap warnings (hidden option; ignored when annotateOverlaps).")] bool showWarnings = false,
        [Description("Date text of the btab lines (MUMmer prints today as '%b %d %Y'); default today.")] string? btabDate = null,
        [Description("Seed of the C rand() that breaks ties of -g / -G (default 1).")] uint randomSeed = 1,
        [Description("Print promer coordinates in amino acids ((s+2)/3, e/3 of the forward-strand coordinates); not what 4.0.1 prints.")] bool aminoAcidCoordinates = false)
    {
        if (string.IsNullOrWhiteSpace(deltaText))
            throw new ArgumentException("Delta text cannot be empty", nameof(deltaText));
        SourceGa.ShowCoordsResult r;
        try
        {
            r = SourceGa.ShowCoords(deltaText, new SourceGa.ShowCoordsOptions
            {
                Brief = brief, Btab = btab, Coverage = coverage, Direction = direction, NoHeader = noHeader, MinIdentity = minIdentity, Knockout = knockout,
                SequenceLengths = sequenceLengths, MinLength = minLength, AnnotateOverlaps = annotateOverlaps, SortByQuery = sortByQuery,
                SortByReference = sortByReference, Las = las, WeightedLas = weightedLas, Tabular = tabular, ShowWarnings = showWarnings,
                BtabDate = btabDate, RandomSeed = randomSeed, AminoAcidCoordinates = aminoAcidCoordinates,
            });
        }
        catch (Exception e) when (e is FormatException or InvalidDataException)
        {
            throw new ArgumentException(e.Message, nameof(deltaText), e);
        }

        return new(r.Text, r.Rows.Select(x => new ShowCoordsRowItem(x.ReferenceStart, x.ReferenceEnd, x.QueryStart, x.QueryEnd, x.ReferenceSpan, x.QuerySpan,
            x.Identity, x.Similarity, x.Stop, x.ReferenceLength, x.QueryLength, x.ReferenceCoverage, x.QueryCoverage, x.ReferenceFrame, x.QueryFrame,
            x.Reference, x.Query, x.Tags)).ToList(), r.Warnings);
    }

    [McpServerTool(Name = "show_aligns", Title = "Assembly — show-aligns of a nucmer/promer delta file", ReadOnly = true)]
    [Description("MUMmer 4.0.1 show-aligns: the pairwise alignments of one (reference id, query id) record of a delta file as text. Each alignment prints '-- BEGIN alignment [ +1 sR - eR | +1 sQ - eQ ]' (frames +1..+3 / -1..-3), then blocks of the reference line, the query line and the mark line under them with a position prefix and position markers every markerWidth columns. Nucmer: '^' marks a mismatch or an indel ('.' is the gap symbol); promer: the amino acid of the frame is repeated where both agree, '+' marks a similar pair (matrix score > 0 in BLOSUM45/62/80 by matrixType), amino-acid sequences are the six-frame translation (esttrans table). Sequences are lower-cased FASTA records (id = header up to the first space or tab). screenWidth defaults to 60 (non-terminal stdout), must exceed 12; sortByReference / sortByQuery order the alignments by the delta start coordinate; colorize emits ANSI colours for nucleotide bases.")]
    public static ShowAlignsToolResult ShowAligns(
        [Description("Delta file text (NUCMER or PROMER).")] string deltaText,
        [Description("Reference sequence id of the delta record.")] string referenceId,
        [Description("Query sequence id of the delta record.")] string queryId,
        [Description("Reference sequences (id, DNA).")] IReadOnlyList<NamedSequence> reference,
        [Description("Query sequences (id, DNA).")] IReadOnlyList<NamedSequence> query,
        [Description("-q: sort alignments by the query start coordinate.")] bool sortByQuery = false,
        [Description("-r: sort alignments by the reference start coordinate.")] bool sortByReference = false,
        [Description("-w: screen width (> 12; default 60).")] int? screenWidth = null,
        [Description("-m: space between markers (default 10, 0 disables).")] int markerWidth = 10,
        [Description("-c: colour bases with ANSI escape codes.")] bool colorize = false,
        [Description("-x: scoring matrix of the promer similarity marks: 1 BLOSUM45, 2 BLOSUM62 (default), 3 BLOSUM80.")] int matrixType = 2,
        [Description("Print the layout of the MUMmer 3.23 binary: 11-character id column, no position markers, an extra blank line before the END line, screen width must exceed 11 (default false = 4.0.1).")] bool mummer323Layout = false)
    {
        if (string.IsNullOrWhiteSpace(deltaText))
            throw new ArgumentException("Delta text cannot be empty", nameof(deltaText));
        if (reference is null)
            throw new ArgumentException("Reference cannot be null", nameof(reference));
        if (query is null)
            throw new ArgumentException("Query cannot be null", nameof(query));
        try
        {
            var r = SourceGa.ShowAligns(deltaText, referenceId, queryId, reference.Select(s => (s.Id, s.Sequence)).ToList(), query.Select(s => (s.Id, s.Sequence)).ToList(),
                new SourceGa.ShowAlignsOptions
                {
                    SortByQuery = sortByQuery, SortByReference = sortByReference, ScreenWidth = screenWidth, MarkerWidth = markerWidth, Colorize = colorize, MatrixType = matrixType, Mummer323Layout = mummer323Layout,
                });
            return new(r.Text, r.Warnings);
        }
        catch (Exception e) when (e is FormatException or InvalidDataException)
        {
            throw new ArgumentException(e.Message, nameof(deltaText), e);
        }
    }

    // ===== R20b: MUMmer show-tiling =====

    [McpServerTool(Name = "show_tiling", Title = "Assembly — show-tiling of a nucmer/promer delta file", ReadOnly = true)]
    [Description("MUMmer show-tiling: predicts the tiling path of the query contigs of a delta file on the reference sequences. The alignments of a contig are clustered per reference and strand (longest consistent subset, -g maximum gap), the reference with the best clustered coverage and identity wins when it passes -v (minimum coverage: nucmer sum of the alignments, promer extent of the syntenic region), -V (coverage difference to the runner-up) and -i (identity), the whole contig is projected on the reference (start = S1 - (Q1 - 1); the tile may overhang the reference ends) and overlapping tiles are resolved into one path (-c circular reference allows tiles that span the origin). Output columns: start in ref, end in ref, gap to the next tile, contig length, coverage, identity, orientation, id; printAlignments (-a) lists the tiled alignment regions, xml (-x) the contig-link XML. Also returned: the TIGR contig list (-t), the unusable contigs' alignments (-u) and, when query sequences are given, the 60-column pseudo molecule (-p). Defaults (nucmer / promer): -g 1000 / -1, -i 90 / 55, -v 95 / 50, -V 10 / 30, -l 1. The implementation is a port of show-tiling.cc (v4.0.1 text) fitted to the MUMmer 3.23 binary on 9,620 real runs; -R places repeats with the glibc rand() seeded by randomSeed (the binary seeds with the time).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `show_tiling` |
| **Method ID** | `GenomeAssemblyAnalyzer.ShowTiling` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Analyze karyotype from chromosome data; reports total/autosome counts, sex chromosomes, ploidy and aneuploidy abnormalities (ISCN nomenclature).")]
    public static SourceCa.Karyotype AnalyzeKaryotype(
        [Description("Chromosomes (name, length, isSexChromosome).")] IReadOnlyList<ChromosomeInput> chromosomes,
        [Description("Expected ploidy level (default 2).")] int expectedPloidyLevel = 2)
    {
        if (chromosomes is null)
            throw new ArgumentException("Chromosomes cannot be null", nameof(chromosomes));
        if (expectedPloidyLevel <= 0)
            throw new ArgumentException("Expected ploidy level must be positive", nameof(expectedPloidyLevel));

        var tuples = chromosomes.Select(c => (c.Name, c.Length, c.IsSexChromosome));
        return SourceCa.AnalyzeKaryotype(tuples, expectedPloidyLevel);
    }

    [McpServerTool(Name = "detect_ploidy", Title = "Ploidy — Detect from depth", ReadOnly = true)]
    [Description("Detect ploidy level from normalized read depth values; returns ploidy and confidence.")]
    public static PloidyResult DetectPloidy(
        [Description("Normalized read depths.")] IReadOnlyList<double> normalizedDepths,
        [Description("Expected diploid depth (default 1.0).")] double expectedDiploidDepth = 1.0)
    {
        if (normalizedDepths is null)
            throw new ArgumentException("Normalized depths cannot be null", nameof(normalizedDepths));
        if (expectedDiploidDepth <= 0)
            throw new ArgumentException("Expected diploid depth must be positive", nameof(expectedDiploidDepth));

        var (ploidy, confidence) = SourceCa.DetectPloidy(normalizedDepths, expectedDiploidDepth);
        return new PloidyResult(ploidy, confidence);
    }

    [McpServerTool(Name = "analyze_telomeres", Title = "Telomeres — Analyze ends", ReadOnly = true)]
    [Description("Analyze 5'/3' telomere repeat tracts on a chromosome sequence; reports lengths, repeat purity, and whether critically short.")]
    public static SourceCa.TelomereResult AnalyzeTelomeres(
        [Description("Chromosome name.")] string chromosomeName,
        [Description("Chromosome sequence.")] string sequence,
        [Description("Telomere repeat unit (default TTAGGG, vertebrate).")] string telomereRepeat = "TTAGGG",
        [Description("End-region search length in bp (default 10000).")] int searchLength = 10000,
        [Description("Minimum length to call a telomere present (default 500).")] int minTelomereLength = 500,
        [Description("Critical telomere shortening threshold (default 3000).")] int criticalLength = 3000)
    {
        if (string.IsNullOrEmpty(chromosomeName))
            throw new ArgumentException("Chromosome name cannot be null or empty", nameof(chromosomeName));
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (string.IsNullOrEmpty(telomereRepeat))
            throw new ArgumentException("Telomere repeat cannot be null or empty", nameof(telomereRepeat));
        if (searchLength <= 0)
            throw new ArgumentException("Search length must be positive", nameof(searchLength));

        return SourceCa.AnalyzeTelomeres(chromosomeName, sequence, telomereRepeat, searchLength, minTelomereLength, criticalLength);
    }

    [McpServerTool(Name = "estimate_telomere_length_from_ts_ratio", Title = "Telomeres — Length from qPCR T/S ratio", ReadOnly = true)]
    [Description("Estimate telomere length in bp from a qPCR Telomere/Single-copy gene (T/S) ratio against a reference.")]
    public static TelomereLengthEstimate EstimateTelomereLengthFromTsRatio(
        [Description("Sample T/S ratio.")] double tsRatio,
        [Description("Reference T/S ratio (default 1.0).")] double referenceRatio = 1.0,
        [Description("Telomere length corresponding to reference ratio in bp (default 7000).")] double referenceLength = 7000)
    {
        if (referenceRatio <= 0)
            throw new ArgumentException("Reference ratio must be positive", nameof(referenceRatio));
        if (referenceLength <= 0)
            throw new ArgumentException("Reference length must be positive", nameof(referenceLength));

        return new(SourceCa.EstimateTelomereLengthFromTSRatio(tsRatio, referenceRatio, referenceLength));
    }

    [McpServerTool(Name = "analyze_centromere", Title = "Centromere — Analyze", ReadOnly = true)]
    [Description("Locate the centromere region by alpha-satellite-like repeat content and classify its type per Levan et al. (1964).")]
    public static SourceCa.CentromereResult AnalyzeCentromere(
        [Description("Chromosome name.")] string chromosomeName,
        [Description("Chromosome sequence.")] string sequence,
        [Description("Scan window size in bp (default 100000).")] int windowSize = 100000,
        [Description("Minimum alpha-satellite-like content (default 0.3).")] double minAlphaSatelliteContent = 0.3)
    {
        if (string.IsNullOrEmpty(chromosomeName))
            throw new ArgumentException("Chromosome name cannot be null or empty", nameof(chromosomeName));
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (windowSize is <= 0)
            throw new ArgumentException("Window size must be positive", nameof(windowSize));
        if (minAlphaSatelliteContent is < 0 or > 1)
            throw new ArgumentException("Minimum alpha-satellite content must be in [0, 1]", nameof(minAlphaSatelliteContent));

        return SourceCa.AnalyzeCentromere(chromosomeName, sequence, windowSize, minAlphaSatelliteContent);
    }

    [McpServerTool(Name = "predict_g_bands", Title = "Cytogenetic — Predict G-bands", ReadOnly = true)]
    [Description("Predict cytogenetic G-band pattern from sequence GC content (gpos100/gpos50/gneg, simplified).")]
    public static CytogeneticBandsResult PredictGBands(
        [Description("Chromosome name.")] string chromosomeName,
        [Description("Chromosome sequence.")] string sequence,
        [Description("Band size in bp (default 5,000,000).")] int bandSize = 5000000,
        [Description("GC threshold for dark band (default 0.37).")] double darkBandGcThreshold = 0.37,
        [Description("GC threshold for light band (default 0.45).")] double lightBandGcThreshold = 0.45)
    {
        if (string.IsNullOrEmpty(chromosomeName))
            throw new ArgumentException("Chromosome name cannot be null or empty", nameof(chromosomeName));
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (bandSize <= 0)
            throw new ArgumentException("Band size must be positive", nameof(bandSize));

        return new(SourceCa.PredictGBands(chromosomeName, sequence, bandSize, darkBandGcThreshold, lightBandGcThreshold).ToList());
    }

    [McpServerTool(Name = "find_heterochromatin_regions", Title = "Heterochromatin — Find regions", ReadOnly = true)]
    [Description("Identify heterochromatin regions by k-mer repeat content; classifies as Telomeric, Centromeric, or Constitutive.")]
    public static HeterochromatinRegionsResult FindHeterochromatinRegions(
        [Description("Chromosome sequence.")] string sequence,
        [Description("Window size in bp (default 100000).")] int windowSize = 100000,
        [Description("Minimum repeat content fraction (default 0.5).")] double minRepeatContent = 0.5)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (windowSize <= 0)
            throw new ArgumentException("Window size must be positive", nameof(windowSize));

        return new(SourceCa.FindHeterochromatinRegions(sequence, windowSize, minRepeatContent)
            .Select(r => new HeterochromatinRegion(r.Start, r.End, r.Type))
            .ToList());
    }

    [McpServerTool(Name = "find_synteny_blocks", Title = "Synteny — From orthologs", ReadOnly = true)]
    [Description("Identify collinear synteny blocks between two genomes from a list of ortholog gene pairs.")]
    public static SyntenyBlocksResult FindSyntenyBlocks(
        [Description("Ortholog gene pairs across the two genomes.")] IReadOnlyList<OrthologPair> orthologPairs,
        [Description("Minimum genes per block (default 3).")] int minGenes = 3,
        [Description("Maximum gap between consecutive genes in Mb (default 10).")] int maxGap = 10)
    {
        if (orthologPairs is null)
            throw new ArgumentException("Ortholog pairs cannot be null", nameof(orthologPairs));
        if (minGenes <= 0)
            throw new ArgumentException("Minimum genes must be positive", nameof(minGenes));

        var tuples = orthologPairs.Select(p =>
            (p.Chr1, p.Start1, p.End1, p.Gene1, p.Chr2, p.Start2, p.End2, p.Gene2));
        return new(SourceCa.FindSyntenyBlocks(tuples, minGenes, maxGap).ToList());
    }

    [McpServerTool(Name = "detect_rearrangements", Title = "Rearrangements — Detect from synteny", ReadOnly = true)]
    [Description("Detect chromosomal rearrangements (inversions, translocations, deletions, duplications) from synteny blocks.")]
    public static RearrangementsResult DetectRearrangements(
        [Description("Synteny blocks (typically from find_synteny_blocks).")] IReadOnlyList<SourceCa.SyntenyBlock> syntenyBlocks)
    {
        if (syntenyBlocks is null)
            throw new ArgumentException("Synteny blocks cannot be null", nameof(syntenyBlocks));

        return new(SourceCa.DetectRearrangements(syntenyBlocks).ToList());
    }

    [McpServerTool(Name = "detect_aneuploidy", Title = "Aneuploidy — Detect from depth", ReadOnly = true)]
    [Description("Detect copy-number states from binned read-depth data; reports per-bin copy number, log2 ratio and confidence.")]
    public static CopyNumberStatesResult DetectAneuploidy(
        [Description("Read-depth samples per chromosome position.")] IReadOnlyList<DepthSample> depthData,
        [Description("Genome-wide median depth.")] double medianDepth,
        [Description("Bin size in bp (default 1,000,000).")] int binSize = 1000000)
    {
        if (depthData is null)
            throw new ArgumentException("Depth data cannot be null", nameof(depthData));
        if (medianDepth <= 0)
            throw new ArgumentException("Median depth must be positive", nameof(medianDepth));
        if (binSize <= 0)
            throw new ArgumentException("Bin size must be positive", nameof(binSize));

        var tuples = depthData.Select(d => (d.Chromosome, d.Position, d.Depth));
        return new(SourceCa.DetectAneuploidy(tuples, medianDepth, binSize).ToList());
    }

    [McpServerTool(Name = "identify_whole_chromosome_aneuploidy", Title = "Aneuploidy — Whole-chromosome", ReadOnly = true)]
    [Description("Identify whole-chromosome aneuploidies (Monosomy/Trisomy/Tetrasomy/etc.) from per-bin copy-number states.")]
    public static WholeChromosomeAneuploidiesResult IdentifyWholeChromosomeAneuploidy(
        [Description("Per-bin copy-number states.")] IReadOnlyList<SourceCa.CopyNumberState> copyNumberStates,
        [Description("Minimum dominant fraction (default 0.8).")] double minFraction = 0.8)
    {
        if (copyNumberStates is null)
            throw new ArgumentException("Copy-number states cannot be null", nameof(copyNumberStates));
        if (minFraction is <= 0 or > 1)
            throw new ArgumentException("Minimum fraction must be in (0, 1]", nameof(minFraction));

        return new(SourceCa.IdentifyWholeChromosomeAneuploidy(copyNumberStates, minFraction)
            .Select(a => new WholeChromosomeAneuploidy(a.Chromosome, a.CopyNumber, a.Type))
            .ToList());
    }

    [McpServerTool(Name = "arm_ratio", Title = "Chromosome — p/q arm ratio", ReadOnly = true)]
    [Description("Compute chromosome arm ratio (p/q) from centromere position and total length.")]
    public static ArmRatioResult ArmRatio(
        [Description("Centromere position in bp.")] int centromerePosition,
        [Description("Total chromosome length in bp.")] int chromosomeLength)
    {
        if (centromerePosition <= 0)
            throw new ArgumentException("Centromere position must be positive", nameof(centromerePosition));
        if (chromosomeLength <= 0)
            throw new ArgumentException("Chromosome length must be positive", nameof(chromosomeLength));
        if (centromerePosition >= chromosomeLength)
            throw new ArgumentException("Centromere position must be less than chromosome length", nameof(centromerePosition));

        return new(SourceCa.CalculateArmRatio(centromerePosition, chromosomeLength));
    }

    [McpServerTool(Name = "classify_chromosome_by_arm_ratio", Title = "Chromosome — Classify by arm ratio", ReadOnly = true)]
    [Description("Classify a chromosome (Metacentric/Submetacentric/Acrocentric/Telocentric) from its p/q arm ratio per Levan et al. (1964).")]
    public static ChromosomeClassification ClassifyChromosomeByArmRatio(
        [Description("Arm ratio (p/q or q/p; normalized internally).")] double armRatio)
    {
        if (double.IsNaN(armRatio) || double.IsInfinity(armRatio))
            throw new ArgumentException("Arm ratio must be a finite number", nameof(armRatio));

        return new(SourceCa.ClassifyChromosomeByArmRatio(armRatio));
    }

    [McpServerTool(Name = "estimate_cell_divisions_from_telomere_length", Title = "Telomeres — Estimate cell divisions", ReadOnly = true)]
    [Description("Estimate the number of cell divisions from current telomere length given birth length and per-division loss rate.")]
    public static CellDivisionsEstimate EstimateCellDivisionsFromTelomereLength(
        [Description("Current telomere length in bp.")] int currentLength,
        [Description("Birth telomere length in bp (default 15000).")] int birthLength = 15000,
        [Description("Telomere loss per division in bp (default 50).")] int lossPerDivision = 50)
    {
        if (currentLength < 0)
            throw new ArgumentException("Current length cannot be negative", nameof(currentLength));
        if (birthLength <= 0)
            throw new ArgumentException("Birth length must be positive", nameof(birthLength));
        if (lossPerDivision <= 0)
            throw new ArgumentException("Loss per division must be positive", nameof(lossPerDivision));

        return new(SourceCa.EstimateCellDivisionsFromTelomereLength(currentLength, birthLength, lossPerDivision));
    }

    #endregion

    #region GenomeAssemblyAnalyzer tools

    [McpServerTool(Name = "assembly_statistics", Title = "Assembly — Statistics (N50, L50, GC, gaps)", ReadOnly = true)]
    [Description("Compute comprehensive assembly statistics: total length, N50/L50/N90/L90 (QUAST N50.py), largest/smallest, mean and sample median length, GC fraction = (G+C)/(A+C+G+T) with N/IUPAC codes excluded (QUAST GC_content), and gap (N-run) metrics. nonAcgtAsGap (default true, QUAST correct_seq): every symbol other than A/C/G/T (IUPAC codes, U, ...) is an N, i.e. a gap symbol; false = only N/n is a gap.")]
    public static SourceGa.AssemblyStatistics AssemblyStatistics(
        [Description("Assembled sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("QUAST correct_seq: treat every non-ACGT symbol as N (gap). Default true; false = only N/n.")] bool nonAcgtAsGap = true)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));

        return SourceGa.CalculateStatistics(sequences.Select(s => (s.Id, s.Sequence)), nonAcgtAsGap);
    }

    [McpServerTool(Name = "nx_statistics", Title = "Assembly — Nx/Lx (single threshold)", ReadOnly = true)]
    [Description("Compute Nx and Lx for a single threshold given pre-sorted (descending) sequence lengths and total length (QUAST NG50_and_LG50). Passing a genome size as totalLength gives NGx/LGx; 0/0 when it is never reached. Unsorted or negative lengths are rejected.")]
    public static SourceGa.NxStatistics NxStatistics(
        [Description("Lengths sorted descending.")] IReadOnlyList<int> sortedLengths,
        [Description("Sum of all lengths.")] long totalLength,
        [Description("Threshold percent (e.g. 50 for N50).")] int threshold)
    {
        if (sortedLengths is null)
            throw new ArgumentException("Sorted lengths cannot be null", nameof(sortedLengths));
        if (totalLength < 0)
            throw new ArgumentException("Total length cannot be negative", nameof(totalLength));
        if (threshold is < 0 or > 100)
            throw new ArgumentException("Threshold must be in [0, 100]", nameof(threshold));

        return SourceGa.CalculateNx(sortedLengths, totalLength, threshold);
    }

    [McpServerTool(Name = "nx_curve", Title = "Assembly — Nx curve", ReadOnly = true)]
    [Description("Compute Nx/Lx for multiple thresholds (default 10..90 step 10).")]
    public static NxStatisticsListResult NxCurve(
        [Description("Sequence lengths.")] IReadOnlyList<int> lengths,
        [Description("Thresholds (empty → 10..90 step 10).")] int[]? thresholds = null)
    {
        if (lengths is null)
            throw new ArgumentException("Lengths cannot be null", nameof(lengths));

        return new(SourceGa.CalculateNxCurve(lengths, thresholds ?? System.Array.Empty<int>()).ToList());
    }

    [McpServerTool(Name = "au_n", Title = "Assembly — auN (area under Nx curve)", ReadOnly = true)]
    [Description("Compute auN (area under Nx curve) — a length-weighted contiguity metric robust to outliers: Σ L² / Σ L. With genomeSize it is auNG (Li 2020; QUAST au_metric with reference_length): Σ L² / genomeSize.")]
    public static AuNResult AuN(
        [Description("Sequence lengths.")] IReadOnlyList<int> lengths,
        [Description("Optional reference / estimated genome size (> 0) for auNG; omitted = auN (divide by the assembly length).")] long? genomeSize = null)
    {
        if (lengths is null)
            throw new ArgumentException("Lengths cannot be null", nameof(lengths));
        if (genomeSize is <= 0)
            throw new ArgumentException("Genome size must be positive", nameof(genomeSize));

        return new(genomeSize is { } g ? SourceGa.CalculateAuN(lengths, g) : SourceGa.CalculateAuN(lengths));
    }

    [McpServerTool(Name = "find_gaps", Title = "Assembly — Find gaps (N runs)", ReadOnly = true)]
    [Description("Find gaps (maximal N/n runs) in assembled sequences; returns 0-based start, inclusive end, length and the AGP v2.1 column-5 component type agpComponentType (U = unknown size, length exactly 100 per column 6b; N = specified size otherwise; AGP 7b gap type / 8b linkage are not derivable from a FASTA). Default minGapLength 1 reports every gap run; 10 is the NCBI assembly-gap convention. nonAcgtAsGap (default true, QUAST correct_seq / seqtk gap): IUPAC codes and every other non-ACGT symbol are gap symbols like N; false = only N/n.")]
    public static GapsResult FindGaps(
        [Description("Assembled sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("Minimum gap length (default 1).")] int minGapLength = 1,
        [Description("QUAST correct_seq: treat every non-ACGT symbol as N (gap). Default true; false = only N/n.")] bool nonAcgtAsGap = true)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        if (minGapLength <= 0)
            throw new ArgumentException("Minimum gap length must be positive", nameof(minGapLength));

        return new(SourceGa.FindGaps(sequences.Select(s => (s.Id, s.Sequence)), minGapLength, nonAcgtAsGap).ToList());
    }

    [McpServerTool(Name = "gap_distribution", Title = "Assembly — Gap distribution", ReadOnly = true)]
    [Description("Summarize a list of gaps: count, mean, sample median (mean of the two central values for an even count), max length, and counts by AGP component type (N specified size / U unknown size = length 100).")]
    public static GapDistributionResult GapDistribution(
        [Description("Gaps (typically from find_gaps).")] IReadOnlyList<SourceGa.GapInfo> gaps)
    {
        if (gaps is null)
            throw new ArgumentException("Gaps cannot be null", nameof(gaps));

        var (count, mean, median, max, types) = SourceGa.AnalyzeGapDistribution(gaps);
        return new GapDistributionResult(count, mean, median, max, types.ToDictionary(kv => kv.Key, kv => kv.Value));
    }

    [McpServerTool(Name = "analyze_scaffolds", Title = "Assembly — Scaffold structure", ReadOnly = true)]
    [Description("Decompose scaffolds into contigs and gaps (QUAST split_by_ns): the scaffold is cut at N-runs of length >= minGapLength (default 10, NCBI/QUAST); shorter N-runs stay inside contigs, so contigLength + gapLength = totalLength. nonAcgtAsGap (default true, QUAST correct_seq): every non-ACGT symbol counts as N; false = N/n only. Returns per-scaffold contig list, gap list (with the AGP v2.1 component type N/U), and length totals.")]
    public static ScaffoldStructuresResult AnalyzeScaffolds(
        [Description("Scaffolds (id, sequence).")] IReadOnlyList<NamedSequence> scaffolds,
        [Description("Minimum N-run length that splits contigs (default 10).")] int minGapLength = SourceGa.DefaultScaffoldGapMinLength,
        [Description("QUAST correct_seq: treat every non-ACGT symbol as N (gap). Default true; false = only N/n.")] bool nonAcgtAsGap = true)
    {
        if (scaffolds is null)
            throw new ArgumentException("Scaffolds cannot be null", nameof(scaffolds));
        if (minGapLength <= 0)
            throw new ArgumentException("Minimum gap length must be positive", nameof(minGapLength));

        return new(SourceGa.AnalyzeScaffolds(scaffolds.Select(s => (s.Id, s.Sequence)), minGapLength, nonAcgtAsGap)
            .Select(ss => new ScaffoldStructureItem(
                ss.ScaffoldId,
                ss.Contigs.Select(c => new ScaffoldContig(c.ContigId, c.Start, c.End)).ToList(),
                ss.Gaps,
                ss.TotalLength,
                ss.ContigLength,
                ss.GapLength))
            .ToList());
    }

    [McpServerTool(Name = "extract_contigs", Title = "Assembly — Extract contigs", ReadOnly = true)]
    [Description("Extract contigs from scaffolds (QUAST broken scaffolds: split_by_ns + --min-contig): cut at N-runs of length >= minGapLength (default 10; 1 cuts at every N), shorter N-runs stay inside contigs; keep contigs of length >= minContigLength. nonAcgtAsGap (default true, QUAST correct_seq): every non-ACGT symbol counts as N; false = N/n only.")]
    public static NamedSequencesResult ExtractContigs(
        [Description("Scaffolds (id, sequence).")] IReadOnlyList<NamedSequence> scaffolds,
        [Description("Minimum contig length (default 500 = QUAST --min-contig; 0 keeps every piece).")] int minContigLength = SourceGa.DefaultMinContigLength,
        [Description("Minimum N-run length that splits contigs (default 10).")] int minGapLength = SourceGa.DefaultScaffoldGapMinLength,
        [Description("QUAST correct_seq: treat every non-ACGT symbol as N (gap). Default true; false = only N/n.")] bool nonAcgtAsGap = true)
    {
        if (scaffolds is null)
            throw new ArgumentException("Scaffolds cannot be null", nameof(scaffolds));
        if (minContigLength < 0)
            throw new ArgumentException("Minimum contig length cannot be negative", nameof(minContigLength));
        if (minGapLength <= 0)
            throw new ArgumentException("Minimum gap length must be positive", nameof(minGapLength));

        return new(SourceGa.ExtractContigs(scaffolds.Select(s => (s.Id, s.Sequence)), minContigLength, minGapLength, nonAcgtAsGap)
            .Select(c => new NamedSequence(c.Id, c.Sequence))
            .ToList());
    }

    [McpServerTool(Name = "assess_completeness", Title = "Assembly — BUSCO-like completeness", ReadOnly = true)]
    [Description("Assess assembly completeness with nucleotide marker genes (BUSCO-like): both-strand seeded local alignment (exact seed word, default 28 = megablast, 11 = blastn task; BLAST blastn scoring), optional Karlin-Altschul E-value cut-off (NCBI blastn gapped parameters), compleasm classification into complete single-copy / duplicated / fragmented / missing; BUSCO percentages over n and C:S:D:F:M notation.")]
    public static SourceGa.CompletenessResult AssessCompleteness(
        [Description("Assembled sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Marker genes (geneId, nucleotide sequence).")] IReadOnlyList<NamedSequence> markerGenes,
        [Description("Identity threshold in [0, 1] (compleasm min_identity; default 0.9).")] double identityThreshold = 0.9,
        [Description("Aligned-fraction threshold for a complete hit in [0, 1] (compleasm min_complete; default 0.9).")] double coverageThreshold = 0.9,
        [Description("Aligned fraction that makes a hit valid regardless of identity, in [0, 1] (compleasm min_length_percent; default 0.6).")] double minLengthFraction = SourceGa.DefaultMarkerMinLengthFraction,
        [Description("Exact seed word length (default 28 = BLAST+ megablast; 11 = BLAST+ blastn task); at least 4, no upper limit.")] int seedWordSize = SourceGa.MarkerSeedWordSize,
        [Description("Optional Karlin-Altschul E-value cut-off (> 0): marker hits with a larger E-value are ignored (BLAST+ blastn default 10; BUSCO tblastn 1e-3). Omit for no filter.")] double? maxEValue = null)
    {
        // Argument validation (null, [0, 1] fractions, seed size, E-value) is the library's (ArgumentNullException / ArgumentOutOfRangeException).
        ArgumentNullException.ThrowIfNull(assembly);
        ArgumentNullException.ThrowIfNull(markerGenes);

        return SourceGa.AssessCompleteness(
            assembly.Select(s => (s.Id, s.Sequence)),
            markerGenes.Select(s => (s.Id, s.Sequence)),
            identityThreshold,
            coverageThreshold,
            minLengthFraction,
            seedWordSize,
            maxEValue);
    }

    [McpServerTool(Name = "estimate_completeness_from_kmers", Title = "Assembly — k-mer completeness, QV, error rate, genome size", ReadOnly = true)]
    [Description("From a read k-mer count spectrum: Merqury solid threshold, GenomeScope read error rate 1-(1-E/T)^(1/k) and genome size (T-E)/peak; with an assembly also Merqury k-mer completeness and QV.")]
    public static KmerCompletenessResult EstimateCompletenessFromKmers(
        [Description("Read k-mer spectrum (kmer, count): each k-mer once, one length k, count >= 1; canonical when an assembly is given and canonical = true.")] IReadOnlyList<KmerCount> kmerSpectrum,
        [Description("Expected (homozygous peak) coverage; 0 = detect the histogram peak above the solid threshold.")] int expectedCoverage = 0,
        [Description("Optional assembly sequences (id, sequence) for Merqury completeness and QV.")] IReadOnlyList<NamedSequence>? assembly = null,
        [Description("Count assembly k-mers canonically, as meryl (default true).")] bool canonical = true)
    {
        if (kmerSpectrum is null)
            throw new ArgumentException("K-mer spectrum cannot be null", nameof(kmerSpectrum));
        if (expectedCoverage < 0)
            throw new ArgumentException("Expected coverage cannot be negative", nameof(expectedCoverage));

        var e = SourceGa.EstimateCompletenessFromKmers(
            kmerSpectrum.Select(k => (k.Kmer, k.Count)),
            assembly?.Select(s => (s.Id, s.Sequence)),
            expectedCoverage,
            canonical);
        static double? Finite(double x) => double.IsFinite(x) ? x : null;
        return new KmerCompletenessResult(
            Finite(e.Completeness),
            e.ErrorRate,
            e.EstimatedGenomeSize,
            e.K,
            e.SolidThreshold,
            e.PeakCoverage,
            e.TotalKmers,
            e.ErrorKmers,
            e.SolidKmers,
            assembly is null ? null : e.AssemblySolidKmers,
            assembly is null ? null : e.AssemblyKmers,
            assembly is null ? null : e.AssemblyOnlyKmers,
            Finite(e.AssemblyErrorRate),
            Finite(e.QualityValue));
    }

    [McpServerTool(Name = "find_repetitive_regions", Title = "Assembly — Find repetitive regions", ReadOnly = true)]
    [Description("Identify repetitive regions with the NCBI WindowMasker k-mer-count model: window score = mean count of the window's k-mers (pooled over all sequences, both strands by default; windows with non-ACGT bases are skipped); default thresholds = the WindowMasker percentile set -th 90,99,99.5,99.8 of the input count distribution (T_low/T_extend/T_threshold/T_high); explicit count mode (minCopies/extendCopies): score >= minCopies triggers masking, score < extendCopies closes a region. Optional WindowMasker percentile thresholds (T_threshold/T_extend/T_low/T_high from the pooled count distribution), T_low/T_high unit-score cut-offs, the interval merge pass and discontiguous (spaced) units via a 1/0 pattern.")]
    public static RepetitiveRegionsResult FindRepetitiveRegions(
        [Description("Sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("K-mer size (default 15).")] int kmerSize = 15,
        [Description("T_threshold as a count (>= 1): explicit fixed-count mode. Default null = the WindowMasker default percentile set -th 90,99,99.5,99.8 (win_mask_config.cpp) of the input's own count distribution (T_low/T_extend/T_threshold/T_high); a count (minCopies or extendCopies) switches to raw counts without T_low/T_high.")] int? minCopies = null,
        [Description("Window size in bases (>= unit span). Default null = unit span + 4 (NCBI seq_masker.cpp:119 window_size = UnitSize() + 4; 19 for k = 15; pattern length + 4 with a pattern).")] int? windowSize = null,
        [Description("Count k-mers on both strands (WindowMasker default true).")] bool bothStrands = true,
        [Description("T_extend as a count: window score below which a region closes (1..minCopies; default = minCopies in count mode). Giving it selects count mode.")] int? extendCopies = null,
        [Description("T_threshold as a percentile (0,100] of the pooled unit-count distribution (WindowMasker -t_thres_pct, default 99.5); replaces minCopies.")] double? thresholdPercentile = null,
        [Description("T_extend as a percentile (0,100] (WindowMasker -t_extend_pct, default 99); replaces extendCopies.")] double? extendPercentile = null,
        [Description("T_low count: a unit counted 0 or fewer times than this scores useMinCount (default (T_low+1)/2).")] int? lowCount = null,
        [Description("T_low as a percentile (0,100] (WindowMasker -t_low_pct, default 90); exclusive with lowCount.")] double? lowPercentile = null,
        [Description("T_high count: a unit counted more often scores useMaxCount (default T_high).")] int? highCount = null,
        [Description("T_high as a percentile (0,100] (WindowMasker -t_high_pct, default 99.8); exclusive with highCount.")] double? highPercentile = null,
        [Description("Score of a unit counted below T_low (WindowMasker -set_t_low; default (T_low+1)/2).")] int? useMinCount = null,
        [Description("Score of a unit counted above T_high (WindowMasker -set_t_high; default T_high).")] int? useMaxCount = null,
        [Description("Run the WindowMasker merge pass (CSeqMasker merge_pass; default false).")] bool mergePass = false,
        [Description("Merge pass merge_cutoff_score (default 50): neighbours are merged when the masked+gap+masked average unit score reaches it.")] int mergeCutoffScore = 50,
        [Description("Merge pass abs_merge_cutoff_dist (default 8): intervals this close are merged unconditionally.")] int absMergeCutoffDistance = 8,
        [Description("Merge pass mean_merge_cutoff_dist (default 50): intervals farther apart are never merged by score.")] int meanMergeCutoffDistance = 50,
        [Description("Merge pass merge_unit_step (default 1, 1..255).")] int mergeUnitStep = 1,
        [Description("Discontiguous unit mask, e.g. '1101' (1 = base used, 0 = skipped; NCBI CSeqMaskerWindowPattern with inverted bits): unit size = number of 1s, window unit span = mask length; kmerSize is then ignored (default none = contiguous k-mers). With the merge pass and mergeUnitStep > 1 an interval near the sequence end can make the toolkit's pattern window loop forever: this is reported as an error.")] string? pattern = null,
        [Description("windowmasker -ustat: a precomputed unit-counts file as text (ascii or oascii format, e.g. from windowmasker_counts or the real windowmasker -mk_counts). The sequences are masked with the table's counts instead of their own: kmerSize/bothStrands are ignored (unit size from the table), T_threshold/T_extend/T_low/T_high default to the table's header (-t_thres/-t_extend = minCopies/extendCopies, -t_high = highCount, -t_low = lowCount drops ascii units below it, -set_t_low/-set_t_high = useMinCount/useMaxCount); percentile options are rejected. Default null = count the input itself.")] string? countsText = null,
        [Description("Like countsText for any format as base64 of the file bytes (binary / obinary included); exclusive with countsText.")] string? countsBase64 = null)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        if (kmerSize <= 0 && pattern is null)
            throw new ArgumentException("K-mer size must be positive", nameof(kmerSize));
        if (minCopies <= 0)
            throw new ArgumentException("Minimum copies must be positive", nameof(minCopies));
        if (windowSize <= 0)
            throw new ArgumentException("Window size must be positive", nameof(windowSize));

        var counts = ParseCountsInput(countsText, countsBase64);
        bool anyOption = thresholdPercentile is not null || extendPercentile is not null || lowCount is not null
            || lowPercentile is not null || highCount is not null || highPercentile is not null
            || useMinCount is not null || useMaxCount is not null || mergePass || pattern is not null;
        SourceGa.WindowMaskerOptions? options = anyOption
            ? new SourceGa.WindowMaskerOptions
            {
                ThresholdPercentile = thresholdPercentile,
                ExtendPercentile = extendPercentile,
                TLow = lowCount,
                LowPercentile = lowPercentile,
                THigh = highCount,
                HighPercentile = highPercentile,
                UseMinCount = useMinCount,
                UseMaxCount = useMaxCount,
                MergePass = mergePass,
                MergeCutoffScore = mergeCutoffScore,
                AbsMergeCutoffDistance = absMergeCutoffDistance,
                MeanMergeCutoffDistance = meanMergeCutoffDistance,
                MergeUnitStep = mergeUnitStep,
                Pattern = pattern,
            }
            : null;

        return new(SourceGa.FindRepetitiveRegions(
                sequences.Select(s => (s.Id, s.Sequence)), kmerSize, minCopies, windowSize, bothStrands, extendCopies, options, counts)
            .Select(r => new RepetitiveRegion(r.SequenceId, r.Start, r.End, r.Copies))
            .ToList());
    }

    [McpServerTool(Name = "find_tandem_repeats", Title = "Assembly — Find tandem repeats", ReadOnly = true)]
    [Description("Find approximate tandem repeats with Tandem Repeats Finder (Benson 1999; trf file Match Mismatch Delta PM PI Minscore MaxPeriod, recommended 2 7 7 80 10 50 500, MaxPeriod = maxUnitLength): TRF consensus pattern, copy number and fraction of matches between adjacent copies per repeat. Defaults are TRF's own: periods 1..500, no copy-number filter. minCopies is an opt-in Seqeron filter (TRF itself reports >= ~1.9 copies; 0 = TRF's own output).")]
    public static TandemRepeatsResult FindTandemRepeats(
        [Description("Sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("Minimum unit length (default 1: TRF finds periods from 1).")] int minUnitLength = 1,
        [Description("TRF MaxPeriod: maximum unit length (default 500, the MaxPeriod of TRF's recommended 2 7 7 80 10 50 500; <= 2000).")] int maxUnitLength = 500,
        [Description("Minimum copy number, an opt-in Seqeron filter on top of TRF (default 0: no filter, TRF's own output; TRF reports down to ~1.9 copies).")] int minCopies = 0,
        [Description("TRF Minscore: minimum alignment score (default 50).")] int minScore = 50,
        [Description("TRF Match: match weight (default 2).")] int match = 2,
        [Description("TRF Mismatch: mismatch penalty, given positive (default 7).")] int mismatch = 7,
        [Description("TRF Delta: indel penalty, given positive (default 7).")] int indel = 7,
        [Description("TRF PM: matching probability in percent, 80 or 75 (default 80).")] int matchProbability = 80,
        [Description("TRF PI: indel probability in percent, 1..100 (default 10).")] int indelProbability = 10,
        [Description("Report overlapping / redundant repeats too (TRF -r; default false = redundancy eliminated).")] bool keepRedundant = false)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        if (minUnitLength <= 0)
            throw new ArgumentException("Minimum unit length must be positive", nameof(minUnitLength));
        if (maxUnitLength < minUnitLength)
            throw new ArgumentException("Maximum unit length must be >= minimum unit length", nameof(maxUnitLength));
        if (minCopies < 0)
            throw new ArgumentException("Minimum copies cannot be negative", nameof(minCopies));
        if (minScore <= 0)
            throw new ArgumentException("Minimum score must be positive", nameof(minScore));
        if (match <= 0)
            throw new ArgumentException("Match weight must be positive", nameof(match));
        if (mismatch <= 0)
            throw new ArgumentException("Mismatch penalty must be positive", nameof(mismatch));
        if (indel <= 0)
            throw new ArgumentException("Indel penalty must be positive", nameof(indel));
        if (matchProbability is not (80 or 75))
            throw new ArgumentException("Matching probability must be 80 or 75", nameof(matchProbability));
        if (indelProbability is < 1 or > 100)
            throw new ArgumentException("Indel probability must be 1..100", nameof(indelProbability));

        var trf = new TrfParameters
        {
            MatchWeight = match,
            MismatchPenalty = mismatch,
            IndelPenalty = indel,
            MatchProbability = matchProbability,
            IndelProbability = indelProbability,
            MinScore = minScore,
            MaxPeriod = maxUnitLength,
            EliminateRedundancy = !keepRedundant,
        };
        return new(SourceGa.FindTandemRepeats(
                sequences.Select(s => (s.Id, s.Sequence)), minUnitLength, maxUnitLength, minCopies, minScore, trf)
            .Select(r => new TandemRepeat(r.SequenceId, r.Start, r.End, r.Unit, r.Copies, r.Purity))
            .ToList());
    }

    [McpServerTool(Name = "repeat_content", Title = "Assembly — Repeat content from annotations", ReadOnly = true)]
    [Description("Compute RepeatMasker-style repeat content from annotations: bases covered (each base counted once, overlaps not double counted; an overlap is credited to the annotation first in RepeatMasker order: start ascending, end descending, input order), percentage of the genome and per-class lengths.")]
    public static RepeatContentResult RepeatContent(
        [Description("Repeat annotations.")] IReadOnlyList<SourceGa.RepeatAnnotation> repeats,
        [Description("Genome length in bp.")] long genomeLength,
        [Description("Count a class with a trailing '?' under the class without it (RepeatMasker ProcessRepeats; default false).")] bool groupUncertainClasses = false)
    {
        if (repeats is null)
            throw new ArgumentException("Repeats cannot be null", nameof(repeats));
        if (genomeLength <= 0)
            throw new ArgumentException("Genome length must be positive", nameof(genomeLength));

        var (total, percent, classLens) = SourceGa.CalculateRepeatContent(repeats, genomeLength, groupUncertainClasses);
        return new RepeatContentResult(total, percent, classLens.ToDictionary(kv => kv.Key, kv => kv.Value));
    }

    [McpServerTool(Name = "compare_assemblies", Title = "Assembly — Compare two assemblies", ReadOnly = true)]
    [Description("Compare two assemblies by exact canonical k-mer sets (Mash model): shared/distinct k-mers, containment of each in the other, Jaccard index and Mash distance D = -ln(2J/(1+J))/k. Alignment-free: no aligned bases or breakpoints.")]
    public static SourceGa.AssemblyComparison CompareAssemblies(
        [Description("Assembly 1 sequences.")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences.")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Name for assembly 1 (default Assembly1).")] string name1 = "Assembly1",
        [Description("Name for assembly 2 (default Assembly2).")] string name2 = "Assembly2",
        [Description("K-mer size (default 21).")] int kmerSize = 21)
    {
        ArgumentNullException.ThrowIfNull(assembly1);
        ArgumentNullException.ThrowIfNull(assembly2);

        return SourceGa.CompareAssemblies(
            assembly1.Select(s => (s.Id, s.Sequence)),
            assembly2.Select(s => (s.Id, s.Sequence)),
            name1, name2, kmerSize);
    }

    [McpServerTool(Name = "find_syntenic_blocks_assemblies", Title = "Assembly — Syntenic blocks (nucmer MUM clusters)", ReadOnly = true)]
    [Description("Find syntenic blocks between two assemblies as nucmer does: maximal unique matches (MUMs, assembly 1 = reference) clustered by the MUMmer mgaps algorithm on both strands; flags inverted blocks. Coordinates 0-based inclusive.")]
    public static SyntenicBlocksResult FindSyntenicBlocksAssemblies(
        [Description("Assembly 1 sequences.")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences.")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Minimum summed anchor length of a block (nucmer -c; default 65).")] int minBlockSize = 65,
        [Description("Minimum MUM length (nucmer -l; default 20).")] int kmerSize = 20,
        [Description("Maximum gap between clustered anchors (nucmer -g; default 90).")] int maxGap = 90,
        [Description("Diagonal separation factor (nucmer -d; default 0.12).")] double diagonalFactor = 0.12,
        [Description("Fixed diagonal difference between clustered anchors (nucmer -D; default 5).")] int diagonalDifference = 5,
        [Description("MUMs unique in both assemblies (nucmer --mum) instead of the reference only (--mumreference, default).")] bool uniqueInBoth = false)
    {
        ArgumentNullException.ThrowIfNull(assembly1);
        ArgumentNullException.ThrowIfNull(assembly2);

        return new(SourceGa.FindSyntenicBlocks(
                assembly1.Select(s => (s.Id, s.Sequence)),
                assembly2.Select(s => (s.Id, s.Sequence)),
                minBlockSize, kmerSize, maxGap, diagonalFactor, diagonalDifference, uniqueInBoth)
            .Select(b => new SyntenicBlockItem(b.Seq1, b.Start1, b.End1, b.Seq2, b.Start2, b.End2, b.IsInverted))
            .ToList());
    }

    // ===== WP24 (A13-3 / A13-4): nucmer anchor extension and delta-filter =====

    [McpServerTool(Name = "nucmer_align_assemblies", Title = "Assembly — nucmer alignments (anchor extension, delta records)", ReadOnly = true)]
    [Description("MUMmer 4 nucmer alignment of assembly 2 (query) against assembly 1 (reference): MUM anchors, mgaps clusters, then postnuc anchor extension (anti-diagonal affine-gap aligner, match +3 / mismatch -7 / gap open -10 / extend -7, break length -b 200) producing delta alignment records with real block identity, similarity, error counts and delta-encoded indels. Coordinates 1-based inclusive; queryStart > queryEnd = reverse strand. Defaults of nucmer: -l 20, -c 65, -g 90, -d 0.12, -D 5, -b 200, extension on. maxMatch = nucmer --maxmatch (all maximal exact matches regardless of uniqueness; conflicts with uniqueInBoth). samFormat = 'short' / 'long' (nucmer --sam-short / --sam-long) also returns the SAM text of printSAMAlignments (flag 0x10 reverse, 0x800 hard-clipped secondary alignments, MAPQ 30 or 10, CIGAR from the delta, NM tag; long adds SEQ and the MD tag) in the sam field.")]
    public static NucmerAlignmentsResult NucmerAlignAssemblies(
        [Description("Assembly 1 sequences (reference).")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences (query).")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Minimum exact match length (nucmer -l; default 20).")] int minMatch = 20,
        [Description("Minimum cluster length (nucmer -c; default 65).")] int minCluster = 65,
        [Description("Maximum gap between clustered anchors (nucmer -g; default 90).")] int maxGap = 90,
        [Description("Diagonal separation factor (nucmer -d; default 0.12).")] double diagonalFactor = 0.12,
        [Description("Fixed diagonal difference (nucmer -D; default 5).")] int diagonalDifference = 5,
        [Description("Extension break length (nucmer -b; 1..10000, default 200).")] int breakLength = 200,
        [Description("Extend alignments off the clusters (false = nucmer --noextend).")] bool extend = true,
        [Description("Optimise alignment ends (false = nucmer --nooptimize: extensions reaching a sequence end stop there).")] bool optimize = true,
        [Description("Remove shadowed clusters (false = nucmer --nosimplify).")] bool simplify = true,
        [Description("Minimum alignment length after extension (nucmer -L; default 0).")] int minAlignment = 0,
        [Description("Banded dynamic programming (nucmer --banded).")] bool banded = false,
        [Description("Anchors unique in both sequences (nucmer --mum) instead of the reference only (--mumreference, default).")] bool uniqueInBoth = false,
        [Description("Use only the forward strand of the query sequences (nucmer -f/--forward); conflicts with reverseOnly.")] bool forwardOnly = false,
        [Description("Use only the reverse complement of the query sequences (nucmer -r/--reverse); conflicts with forwardOnly.")] bool reverseOnly = false,
        [Description("All maximal exact matches regardless of uniqueness (nucmer --maxmatch); conflicts with uniqueInBoth.")] bool maxMatch = false,
        [Description("SAM output: 'none' (default), 'short' (nucmer --sam-short) or 'long' (--sam-long: SEQ and MD tag); the text is returned in the sam field.")] string samFormat = "none",
        [Description("Version written in the @PG line of the SAM header (default 4.0.0).")] string samProgramVersion = "4.0.0",
        [Description("false (default) = MUMmer 4.0.1 isShadowedCluster (backwards scan never visits the first alignment); true = MUMmer 3.23 behaviour (scan includes it).")] bool shadowScanIncludesFirstAlignment = false)
    {
        ArgumentNullException.ThrowIfNull(assembly1);
        ArgumentNullException.ThrowIfNull(assembly2);
        string sam = samFormat?.Trim().ToLowerInvariant() ?? "none";
        if (sam is not ("none" or "short" or "long"))
            throw new ArgumentException("samFormat must be 'none', 'short' or 'long'", nameof(samFormat));
        if (maxMatch && uniqueInBoth)
            throw new ArgumentException("maxMatch and uniqueInBoth conflict (nucmer: --maxmatch conflicts with --mum)", nameof(maxMatch));
        if (forwardOnly && reverseOnly)
            throw new ArgumentException("forwardOnly and reverseOnly conflict (nucmer: -r conflicts with -f)", nameof(reverseOnly));

        var opts = new SourceGa.NucmerOptions
        {
            MinMatch = minMatch, MinCluster = minCluster, MaxGap = maxGap, DiagonalFactor = diagonalFactor,
            DiagonalDifference = diagonalDifference, BreakLength = breakLength, Extend = extend, Optimize = optimize,
            Simplify = simplify, MinAlignment = minAlignment, Banded = banded, UniqueInBoth = uniqueInBoth,
            ForwardOnly = forwardOnly, ReverseOnly = reverseOnly, MaxMatch = maxMatch,
            ShadowScanIncludesFirstAlignment = shadowScanIncludesFirstAlignment,
        };
        var reference = assembly1.Select(s => (s.Id, s.Sequence)).ToList();
        var query = assembly2.Select(s => (s.Id, s.Sequence)).ToList();
        if (sam == "none")
            return new(SourceGa.NucmerAlign(reference, query, opts));

        // the SAM writer applies its own -L filter and counts the unfiltered alignments for MAPQ: align unfiltered, filter the records as the delta writer
        var all = SourceGa.NucmerAlign(reference, query, opts with { MinAlignment = 0 });
        var items = all.Where(a => !(Math.Abs(a.ReferenceEnd - a.ReferenceStart) + 1 < minAlignment && Math.Abs(a.QueryEnd - a.QueryStart) + 1 < minAlignment)).ToList();
        return new(items, SourceGa.FormatNucmerSam(all, reference, query, sam == "long", minAlignment, samProgramVersion ?? "4.0.0"));
    }

    [McpServerTool(Name = "delta_filter_alignments", Title = "Assembly — delta-filter (MUMmer alignment filtering)", ReadOnly = true)]
    [Description("MUMmer delta-filter on nucmer alignment records (as returned by nucmer_align_assemblies): -i minimum identity, -l minimum length, -u minimum uniqueness, then -q query LIS / -r reference LIS / -g global LIS / -m many-to-many / -1 one-to-one (order of operations -i -l -u -q -r -g -m -1), -o maximum overlap, -e epsilon. LIS scores are length x identity^2; with epsilon < 0 one of several equally good repeats is picked with the glibc rand() sequence of srand(1), as delta-filter does.")]
    public static NucmerAlignmentsResult DeltaFilterAlignments(
        [Description("Alignments {reference, query, referenceLength, queryLength, referenceStart, referenceEnd, queryStart, queryEnd, errors, similarityErrors, nonAlphas, delta}.")] IReadOnlyList<SourceGa.NucmerAlignment> alignments,
        [Description("Minimum identity percent (-i; default 0 = off).")] double minIdentity = 0,
        [Description("Minimum alignment length (-l; default 0 = off).")] int minLength = 0,
        [Description("Minimum uniqueness percent (-u; default 0 = off).")] double minUnique = 0,
        [Description("Query-based LIS (-q).")] bool queryLis = false,
        [Description("Reference-based LIS (-r).")] bool referenceLis = false,
        [Description("Global LIS, no rearrangements (-g).")] bool globalLis = false,
        [Description("Many-to-many = union of -r and -q (-m).")] bool manyToMany = false,
        [Description("One-to-one = intersection of -r and -q (-1).")] bool oneToOne = false,
        [Description("Maximum overlap percent for -q/-r (-o; default 100).")] double maxOverlap = 100.0,
        [Description("Epsilon percent: keep repeats within this percent of the best (-e; default -1 = pick one).")] double epsilon = -1.0)
    {
        if (alignments is null)
            throw new ArgumentException("Alignments cannot be null", nameof(alignments));
        if (minIdentity < 0 || minIdentity > 100)
            throw new ArgumentException("Minimum identity must be within [0, 100]", nameof(minIdentity));
        if (minLength < 0)
            throw new ArgumentException("Minimum length must be non-negative", nameof(minLength));
        if (minUnique < 0 || minUnique > 100)
            throw new ArgumentException("Minimum uniqueness must be within [0, 100]", nameof(minUnique));
        if (maxOverlap < 0 || maxOverlap > 100)
            throw new ArgumentException("Maximum overlap must be within [0, 100]", nameof(maxOverlap));

        return new(SourceGa.DeltaFilter(alignments, new SourceGa.DeltaFilterOptions
        {
            MinIdentity = minIdentity, MinLength = minLength, MinUnique = minUnique, QueryLis = queryLis,
            ReferenceLis = referenceLis, GlobalLis = globalLis, ManyToMany = manyToMany, OneToOne = oneToOne,
            MaxOverlap = maxOverlap, Epsilon = epsilon,
        }));
    }

    // ===== WP25 (A13-5 / A13-6): dnadiff statistics and Mash sketch comparison =====

    [McpServerTool(Name = "dnadiff_assemblies", Title = "Assembly — dnadiff statistics (aligned bases, identity, SNPs, rearrangements)", ReadOnly = true)]
    [Description("MUMmer 4 dnadiff report of assembly 2 (query) against assembly 1 (reference): nucmer alignments filtered 1-to-1 (delta-filter -1) and M-to-M (-m); aligned sequences/bases and percent, alignment counts, lengths and weighted AvgIdentity (show-coords), breakpoints, relocations (JMP), translocations (SEQ), inversions (INV), insertions and tandem insertions (show-diff), TotalSNPs / TotalIndels and good (buffer >= 20) ones with per-base-pair counts (show-snps -rlTHC), plus the show-diff feature rows and unaligned records. reportText = true also returns the text of dnadiff's .report file (MakeReport layout of dnadiff.pl, SNP pair rows in a fixed order) in the reportText field.")]
    public static SourceGa.DnadiffReport DnadiffAssemblies(
        [Description("Assembly 1 sequences (reference).")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences (query).")] IReadOnlyList<NamedSequence> assembly2,
        [Description("nucmer minimum exact match length (-l; default 20).")] int minMatch = 20,
        [Description("nucmer minimum cluster length (-c; default 65).")] int minCluster = 65,
        [Description("nucmer maximum gap between clustered anchors (-g; default 90).")] int maxGap = 90,
        [Description("Buffer from alignment ends / neighbouring variants for a SNP or indel to count as good (dnadiff SNPBuff; default 20).")] int goodVariantBuffer = 20,
        [Description("Also return the dnadiff .report text in the reportText field (default false).")] bool reportText = false,
        [Description("First word of the delta header line of the report text (nucmer's reference file argument; default 'reference').")] string referenceName = "reference",
        [Description("Second word of the delta header line of the report text (default 'query').")] string queryName = "query",
        [Description("Report text only: use the MUMmer 3.23 dnadiff layout (every average and percentage with two decimals instead of four; default false = MUMmer 4).")] bool mummer323Format = false)
    {
        if (assembly1 is null)
            throw new ArgumentException("Assembly 1 cannot be null", nameof(assembly1));
        if (assembly2 is null)
            throw new ArgumentException("Assembly 2 cannot be null", nameof(assembly2));
        if (minMatch <= 0 || minCluster <= 0)
            throw new ArgumentException("minMatch and minCluster must be positive");
        if (maxGap < 0)
            throw new ArgumentException("maxGap must be non-negative", nameof(maxGap));
        if (goodVariantBuffer < 0)
            throw new ArgumentException("goodVariantBuffer must be non-negative", nameof(goodVariantBuffer));

        var report = SourceGa.Dnadiff(
            assembly1.Select(s => (s.Id, s.Sequence)),
            assembly2.Select(s => (s.Id, s.Sequence)),
            new SourceGa.DnadiffOptions
            {
                Nucmer = new SourceGa.NucmerOptions { MinMatch = minMatch, MinCluster = minCluster, MaxGap = maxGap },
                GoodVariantBuffer = goodVariantBuffer,
            });
        return reportText ? report with { ReportText = SourceGa.FormatDnadiffReport(report, referenceName ?? "reference", queryName ?? "query", mummer323Format) } : report;
    }

    [McpServerTool(Name = "compare_assemblies_minhash", Title = "Assembly — Mash sketch comparison (bottom-s MinHash)", ReadOnly = true)]
    [Description("Mash bottom-s MinHash comparison of two assemblies (mash sketch -s + mash dist): canonical k-mers of all contigs, MurmurHash3_x64_128 (seed 42; h1 for k >= 17, low 32 bits otherwise), the s smallest distinct hashes; shared hashes x of the merged s, Jaccard estimate x/s, Mash distance D = -ln(2j/(1+j))/k and the Mash p-value. Opt-in estimator; compare_assemblies stays the exact k-mer comparison.")]
    public static SourceGa.AssemblySketchComparison CompareAssembliesMinHash(
        [Description("Assembly 1 sequences.")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences.")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Name for assembly 1 (default Assembly1).")] string name1 = "Assembly1",
        [Description("Name for assembly 2 (default Assembly2).")] string name2 = "Assembly2",
        [Description("K-mer size, 1..32 (Mash default 21).")] int kmerSize = 21,
        [Description("Sketch size s (Mash default 1000).")] int sketchSize = 1000,
        [Description("MurmurHash3 seed (Mash default 42).")] uint seed = 42)
    {
        if (assembly1 is null)
            throw new ArgumentException("Assembly 1 cannot be null", nameof(assembly1));
        if (assembly2 is null)
            throw new ArgumentException("Assembly 2 cannot be null", nameof(assembly2));
        if (kmerSize < 1 || kmerSize > 32)
            throw new ArgumentException("K-mer size must be between 1 and 32", nameof(kmerSize));
        if (sketchSize < 1)
            throw new ArgumentException("Sketch size must be positive", nameof(sketchSize));

        return SourceGa.CompareAssembliesMinHash(
            assembly1.Select(s => (s.Id, s.Sequence)),
            assembly2.Select(s => (s.Id, s.Sequence)),
            name1, name2, kmerSize, sketchSize, seed);
    }

    // ===== R4-WP6 (A21-27a): MUMmer show-snps =====

    [McpServerTool(Name = "show_snps_assemblies", Title = "Assembly — MUMmer show-snps (SNPs and indels from the nucmer delta)", ReadOnly = true)]
    [Description("MUMmer 4 show-snps of the nucmer alignments of assembly 2 (query) to assembly 1 (reference): every substitution (IUPAC-compatible differences and N are no SNP), deletion (query column '.') and insertion (reference column '.') of the delta-encoded alignments with positions, [BUFF] (distance to the nearest neighbouring event / alignment end in the sorted sequence), [DIST] (distance to the sequence ends), [R]/[Q] multiple-coverage counters, frames and optional context; flags -C -I -q -x -l -T -H as show-snps. Alignments are computed with the nucmer pipeline (anchor extension) unless supplied as nucmer_align_assemblies records or as a delta file text (deltaText); a PROMER delta text gives the amino acid substitutions of the translated frames ([P1] / [P2] are the nucleotide positions of the codon start, [SUB] the amino acids, [FRM] 1..3 / -1..-3; no IUPAC rule), equal to the MUMmer 3.23 show-snps on the real promer corpus. Returns the typed records and the show-snps text.")]
    public static ShowSnpsResult ShowSnpsAssemblies(
        [Description("Assembly 1 sequences (reference).")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences (query).")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Optional nucmer alignment records (as returned by nucmer_align_assemblies / delta_filter_alignments); omitted = nucmer alignments of the two assemblies.")] IReadOnlyList<SourceGa.NucmerAlignment>? alignments = null,
        [Description("-C: only SNPs of unique alignment regions ([R] = [Q] = 0), no [R]/[Q] columns.")] bool omitAmbiguous = false,
        [Description("-I: do not report indels.")] bool omitIndels = false,
        [Description("-q: sort by query id and position ([BUFF] on the query); default sorts by reference (-r).")] bool sortByQuery = false,
        [Description("-x: characters of surrounding context (default 0).")] int context = 0,
        [Description("-l: print sequence lengths in the text.")] bool showLength = false,
        [Description("-T: tab-delimited text.")] bool tabular = false,
        [Description("-H: no header in the text.")] bool noHeader = false,
        [Description("nucmer minimum exact match length (-l; default 20) when alignments are computed.")] int minMatch = 20,
        [Description("nucmer minimum cluster length (-c; default 65).")] int minCluster = 65,
        [Description("nucmer maximum gap between clustered anchors (-g; default 90).")] int maxGap = 90,
        [Description("Optional delta file text (NUCMER or PROMER, e.g. the delta of nucmer_align_assemblies / promer_align_assemblies): the alignments are read from it, alignments / minMatch / minCluster / maxGap are ignored, and the text header carries its two paths. A PROMER delta gives amino acid SNPs.")] string? deltaText = null)
    {
        if (assembly1 is null)
            throw new ArgumentException("Assembly 1 cannot be null", nameof(assembly1));
        if (assembly2 is null)
            throw new ArgumentException("Assembly 2 cannot be null", nameof(assembly2));
        if (context < 0)
            throw new ArgumentException("context must be non-negative", nameof(context));
        if (minMatch <= 0 || minCluster <= 0)
            throw new ArgumentException("minMatch and minCluster must be positive");
        if (maxGap < 0)
            throw new ArgumentException("maxGap must be non-negative", nameof(maxGap));

        var refs = assembly1.Select(s => (s.Id, s.Sequence)).ToList();
        var qry = assembly2.Select(s => (s.Id, s.Sequence)).ToList();
        var options = new SourceGa.ShowSnpsOptions
        {
            OmitAmbiguous = omitAmbiguous, OmitIndels = omitIndels, SortByQuery = sortByQuery, Context = context,
            ShowLength = showLength, Tabular = tabular, NoHeader = noHeader,
        };
        if (!string.IsNullOrWhiteSpace(deltaText))
        {
            try
            {
                var (deltaSnps, deltaTextOut) = SourceGa.ShowSnpsOfDelta(SourceGa.ParseDeltaFile(deltaText), refs, qry, options);
                return new ShowSnpsResult(deltaSnps.ToList(), deltaTextOut);
            }
            catch (FormatException e)
            {
                throw new ArgumentException(e.Message, nameof(deltaText), e);
            }
        }

        IReadOnlyList<SourceGa.NucmerAlignment> alns = alignments
            ?? SourceGa.NucmerAlign(refs, qry, new SourceGa.NucmerOptions { MinMatch = minMatch, MinCluster = minCluster, MaxGap = maxGap });
        var snps = SourceGa.ShowSnps(alns, refs, qry, options);
        return new ShowSnpsResult(snps.ToList(), SourceGa.FormatShowSnps(snps, options, "reference", "query"));
    }

    [McpServerTool(Name = "evaluate_assembly_reference", Title = "Assembly — QUAST reference evaluation (misassemblies, NA50/NGA50)", ReadOnly = true)]
    [Description("QUAST reference-based evaluation of an assembly: extensive misassemblies (relocation, translocation, inversion), local misassemblies, scaffold-gap errors, aligned blocks with NA50/NGA50/LA50/LGA50, genome fraction and duplication ratio. Alignments are computed with the nucmer pipeline incl. anchor extension (real block identity; extend=false = MUM-cluster blocks with identity 100) unless supplied as QUAST coords (1-based; contigStart > contigEnd = reverse strand). Defaults of quast_libs/qconfig.py: extensive 1000, local 200, scaffold gap 10000, min alignment 65, min identity 95, circular reference, ambiguity usage one, ambiguity score 0.99, unaligned part size 500, unaligned misassembly threshold 0.5, Ns break threshold 10.")]
    public static SourceGa.ReferenceMisassemblyReport EvaluateAssemblyReference(
        [Description("Reference sequences.")] IReadOnlyList<NamedSequence> reference,
        [Description("Assembly contigs/scaffolds.")] IReadOnlyList<NamedSequence> assembly,
        [Description("Optional alignments {reference, contig, referenceStart, referenceEnd, contigStart, contigEnd, identity}; omitted = nucmer alignments (extend).")] IReadOnlyList<SourceGa.ReferenceAlignment>? alignments = null,
        [Description("QUAST --extensive-mis-size (default 1000).")] int extensiveMisassemblySize = 1000,
        [Description("QUAST --local-mis-size (default 200).")] int localMisassemblySize = 200,
        [Description("QUAST --scaffold-gap-max-size (default 10000).")] int scaffoldGapMaxSize = 10000,
        [Description("QUAST --min-alignment (default 65).")] int minAlignment = 65,
        [Description("QUAST --min-identity in percent (default 95).")] double minIdentity = 95.0,
        [Description("Treat references as circular (QUAST prokaryote default true).")] bool circularReference = true,
        [Description("QUAST --strict-NA: local misassemblies also break aligned blocks.")] bool strictNA = false,
        [Description("QUAST --unaligned-part-size (qconfig.unaligned_part_size, default 500): a contig with an unaligned (non-N) part of at least this length is partially unaligned.")] int unalignedPartSize = 500,
        [Description("QUAST unaligned_mis_threshold (qconfig, default 0.5): a misassembled contig aligned below this fraction counts as unaligned, not misassembled; in [0, 1].")] double unalignedMisassemblyThreshold = 0.5,
        [Description("QUAST Ns_break_threshold (qconfig, default 10): an N run of at least this length is a scaffold gap.")] int nsBreakThreshold = 10,
        [Description("Use the full nucmer pipeline with anchor extension for the alignments (real block identity, so minIdentity is effective); default true (QUAST <= 4.x runs nucmer with extension, QUAST >= 5 uses minimap2: both give real identity); false = nucmer --noextend mode, MUM-cluster blocks with identity 100. Ignored when alignments are supplied.")] bool extend = true,
        [Description("QUAST --ambiguity-usage none|one|all (default one): contigs with several equally good alignments/sets are skipped (none), use only the best one/set (one) or all of them with the extra aligned bases counted (all). Above 100 alignments per contig QUAST skips the ambiguity check unless all.")] string ambiguityUsage = "one",
        [Description("QUAST --ambiguity-score in [0, 1] (default 0.99): alignments scoring at least this fraction of the best are equally good.")] double ambiguityScore = 0.99,
        [Description("QUAST --large (QUAST-LG preset): extensive size 7000, min alignment 500, min contig 3000, linear references, possible-transposable-element rule; every parameter given a non-default value overrides the preset.")] bool large = false,
        [Description("QUAST --min-contig: contigs shorter than this are dropped before the analysis (default 0 = none; QUAST 500, large 3000).")] int minContig = 0,
        [Description("QUAST --fragmented: the reference may be fragmented; a translocation whose alignments lie within fragmentedMaxIndent of the fragment ends is no misassembly (disables circularReference).")] bool fragmented = false,
        [Description("QUAST --fragmented-max-indent (default 200); in [0, extensiveMisassemblySize].")] int fragmentedMaxIndent = 200,
        [Description("QUAST --sv-bed: text of a tab-separated 'chr1 start1 end1 chr2 start2 end2 type' file of known structural variations; matching extensive misassemblies are counted as matched structural variations.")] string? svBed = null,
        [Description("QUAST -g/--features: text of a GFF / BED / TXT file with reference features whose coverage by the aligned blocks is reported (complete / partial).")] string? features = null,
        [Description("Feature type to take from a GFF features file (QUAST --features type:file; default all).")] string featureType = "all",
        [Description("Features file format: auto (QUAST detection: TXT then GFF), gff, bed, txt.")] string featureFormat = "auto",
        [Description("QUAST min_gene_overlap (default 100): minimum overlap for a partially covered feature.")] int featureMinOverlap = 100)
    {
        // Null, size-threshold and [0, 1] range validation is the library's (ArgumentNullException / ArgumentOutOfRangeException).
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(assembly);
        var options = BuildQuastOptions(extensiveMisassemblySize, localMisassemblySize, scaffoldGapMaxSize, minAlignment, minIdentity,
            circularReference, strictNA, ambiguityUsage, ambiguityScore, unalignedPartSize, unalignedMisassemblyThreshold, nsBreakThreshold,
            large, minContig, fragmented, fragmentedMaxIndent, svBed, features, featureType, featureFormat, featureMinOverlap);
        var refs = reference.Select(s => (s.Id, s.Sequence)).ToList();
        var asm = assembly.Select(s => (s.Id, s.Sequence)).ToList();
        return alignments is null
            ? SourceGa.AnalyzeAssemblyAgainstReference(refs, asm, options, extend)
            : SourceGa.AnalyzeReferenceAlignments(refs, asm, alignments, options);
    }

    [McpServerTool(Name = "analyze_reference_alignments", Title = "Assembly — QUAST analysis of supplied alignments", ReadOnly = true)]
    [Description("QUAST reference-based analysis (ca_utils/analyze_contigs.py, analyze_misassemblies.py, best_set_selection.py) of caller-supplied alignments of an assembly to a reference, e.g. from nucmer/minimap2: alignment filtering (--min-alignment, --min-identity), best-set selection, misassembly classification (relocation, translocation, inversion, local, scaffold gap), aligned blocks, NA50/NGA50/LA50/LGA50, genome fraction and duplication ratio. Alignment coordinates are QUAST coords (1-based inclusive; contigStart > contigEnd = reverse strand; identity in (0, 100]). Unlike evaluate_assembly_reference no alignment is computed here.")]
    public static SourceGa.ReferenceMisassemblyReport AnalyzeReferenceAlignments(
        [Description("Reference sequences.")] IReadOnlyList<NamedSequence> reference,
        [Description("Assembly contigs/scaffolds.")] IReadOnlyList<NamedSequence> assembly,
        [Description("Alignments {reference, contig, referenceStart, referenceEnd, contigStart, contigEnd, identity}.")] IReadOnlyList<SourceGa.ReferenceAlignment> alignments,
        [Description("QUAST --extensive-mis-size (default 1000).")] int extensiveMisassemblySize = 1000,
        [Description("QUAST --local-mis-size (default 200).")] int localMisassemblySize = 200,
        [Description("QUAST --scaffold-gap-max-size (default 10000).")] int scaffoldGapMaxSize = 10000,
        [Description("QUAST --min-alignment (default 65).")] int minAlignment = 65,
        [Description("QUAST --min-identity in percent (default 95).")] double minIdentity = 95.0,
        [Description("Treat references as circular (QUAST prokaryote default true).")] bool circularReference = true,
        [Description("QUAST --strict-NA: local misassemblies also break aligned blocks.")] bool strictNA = false,
        [Description("QUAST --unaligned-part-size (qconfig.unaligned_part_size, default 500): a contig with an unaligned (non-N) part of at least this length is partially unaligned.")] int unalignedPartSize = 500,
        [Description("QUAST unaligned_mis_threshold (qconfig, default 0.5): a misassembled contig aligned below this fraction counts as unaligned, not misassembled; in [0, 1].")] double unalignedMisassemblyThreshold = 0.5,
        [Description("QUAST Ns_break_threshold (qconfig, default 10): an N run of at least this length is a scaffold gap.")] int nsBreakThreshold = 10,
        [Description("QUAST --ambiguity-usage none|one|all (default one).")] string ambiguityUsage = "one",
        [Description("QUAST --ambiguity-score in [0, 1] (default 0.99).")] double ambiguityScore = 0.99,
        [Description("QUAST --large preset (extensive size 7000, min alignment 500, min contig 3000, linear references, possible-transposable-element rule); non-default parameters override it.")] bool large = false,
        [Description("QUAST --min-contig (default 0 = none).")] int minContig = 0,
        [Description("QUAST --fragmented (disables circularReference).")] bool fragmented = false,
        [Description("QUAST --fragmented-max-indent (default 200).")] int fragmentedMaxIndent = 200,
        [Description("QUAST --sv-bed file text ('chr1 start1 end1 chr2 start2 end2 type' per line).")] string? svBed = null,
        [Description("QUAST --features file text (GFF / BED / TXT).")] string? features = null,
        [Description("Feature type of a GFF features file (default all).")] string featureType = "all",
        [Description("Features file format: auto, gff, bed, txt.")] string featureFormat = "auto",
        [Description("QUAST min_gene_overlap (default 100).")] int featureMinOverlap = 100)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(assembly);
        ArgumentNullException.ThrowIfNull(alignments);
        var options = BuildQuastOptions(extensiveMisassemblySize, localMisassemblySize, scaffoldGapMaxSize, minAlignment, minIdentity,
            circularReference, strictNA, ambiguityUsage, ambiguityScore, unalignedPartSize, unalignedMisassemblyThreshold, nsBreakThreshold,
            large, minContig, fragmented, fragmentedMaxIndent, svBed, features, featureType, featureFormat, featureMinOverlap);
        return SourceGa.AnalyzeReferenceAlignments(
            reference.Select(s => (s.Id, s.Sequence)).ToList(), assembly.Select(s => (s.Id, s.Sequence)).ToList(), alignments, options);
    }

    [McpServerTool(Name = "find_reference_alignments", Title = "Assembly — nucmer alignments to a reference (QUAST coordinates)", ReadOnly = true)]
    [Description("Alignments of an assembly to a reference in QUAST coordinates (1-based inclusive; contigStart > contigEnd = reverse strand), the first half of evaluate_assembly_reference. Default (extend = true): the full nucmer pipeline (MUM clusters of >= minBlockSize with anchor extension, quast_4.6.3 align_contigs.py:75-89), every alignment carries its real percent identity; extend = false = nucmer --noextend MUM-cluster blocks, which get the 'identity' value (default 100). Feed the result to analyze_reference_alignments.")]
    public static ReferenceAlignmentsResult FindReferenceAlignments(
        [Description("Reference sequences.")] IReadOnlyList<NamedSequence> reference,
        [Description("Assembly contigs/scaffolds.")] IReadOnlyList<NamedSequence> assembly,
        [Description("Minimum alignment-cluster length (nucmer --mincluster, default 65).")] int minBlockSize = 65,
        [Description("Minimum exact-match (MUM) length (nucmer --minmatch, default 20).")] int kmerSize = 20,
        [Description("Identity in (0, 100] assigned to MUM-cluster blocks when extend = false (default 100); ignored with extend = true.")] double identity = 100.0,
        [Description("Use the nucmer anchor extension (real identity; default true).")] bool extend = true)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(assembly);
        return new(SourceGa.FindReferenceAlignments(
            reference.Select(s => (s.Id, s.Sequence)).ToList(), assembly.Select(s => (s.Id, s.Sequence)).ToList(),
            minBlockSize, kmerSize, identity, extend).ToList());
    }

    [McpServerTool(Name = "parse_busco_score_cutoffs", Title = "Assembly — parse a BUSCO scores_cutoff file", ReadOnly = true)]
    [Description("Parses the text of a BUSCO scores_cutoff file (one 'busco_id score' pair per line, blank lines skipped; a later line for the same id wins). Input of assess_profile_completeness (which takes the same text).")]
    public static BuscoScoreCutoffsResult ParseBuscoScoreCutoffs(
        [Description("File content.")] string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        return new(SourceGa.ParseBuscoScoreCutoffs(text).Select(kv => new BuscoScoreCutoff(kv.Key, kv.Value)).ToList());
    }

    [McpServerTool(Name = "parse_busco_length_cutoffs", Title = "Assembly — parse a BUSCO odb10 lengths_cutoff file", ReadOnly = true)]
    [Description("Parses the text of a BUSCO odb10 lengths_cutoff file ('busco_id ? sd length' per line): column 3 is the standard deviation (0 becomes 1, BUSCO _load_length) and column 4 the mean length. Input of assess_profile_completeness (which takes the same text).")]
    public static BuscoLengthCutoffsResult ParseBuscoLengthCutoffs(
        [Description("File content.")] string text,
        [Description("'odb10' (default: columns id ? sd length) or 'odb12.2' (columns id median scaled_MAD; meanLength = median, sigma = scaled MAD, no 0 -> 1 replacement).")] string datasetVersion = "odb10")
    {
        ArgumentNullException.ThrowIfNull(text);
        var parsed = ResolveBuscoVersion(datasetVersion) == SourceGa.BuscoDatasetVersion.Odb12_2
            ? SourceGa.ParseBuscoLengthCutoffsOdb12_2(text) : SourceGa.ParseBuscoLengthCutoffs(text);
        return new(parsed.Select(kv => new BuscoLengthCutoff(kv.Key, kv.Value.MeanLength, kv.Value.Sigma)).ToList());
    }

    [McpServerTool(Name = "agp_component_type_of", Title = "Assembly — AGP gap component type of a gap length", ReadOnly = true)]
    [Description("AGP v2.1 column-5 component type of a gap of the given length: 'U' (gap of unknown size) for exactly 100 (NCBI AGP specification, column 6b), 'N' (specified size) otherwise.")]
    public static AgpComponentTypeResult AgpComponentTypeOf(
        [Description("Gap length in bases.")] int length)
        => new(SourceGa.AgpComponentTypeOf(length), SourceGa.IsAgpUnknownSizeLength(length));

    private static SourceGa.QuastOptions BuildQuastOptions(
        int extensiveMisassemblySize, int localMisassemblySize, int scaffoldGapMaxSize, int minAlignment, double minIdentity,
        bool circularReference, bool strictNA, string ambiguityUsage, double ambiguityScore,
        int unalignedPartSize = 500, double unalignedMisassemblyThreshold = 0.5, int nsBreakThreshold = 10,
        bool large = false, int minContig = 0, bool fragmented = false, int fragmentedMaxIndent = 200,
        string? svBed = null, string? features = null, string featureType = "all", string featureFormat = "auto", int featureMinOverlap = 100)
    {
        if (!Enum.TryParse<SourceGa.QuastAmbiguityUsage>(ambiguityUsage, ignoreCase: true, out var usage) || !Enum.IsDefined(usage))
            throw new ArgumentException("Ambiguity usage must be none, one or all", nameof(ambiguityUsage));
        if (!Enum.TryParse<SourceGa.QuastFeatureFormat>(featureFormat, ignoreCase: true, out var format) || !Enum.IsDefined(format))
            throw new ArgumentException("Feature format must be auto, gff, bed or txt", nameof(featureFormat));
        // --large: the QUAST-LG preset supplies the values of the three options it changes while the caller left them at the standard default
        var preset = large ? SourceGa.QuastOptions.Large : new SourceGa.QuastOptions();
        return new SourceGa.QuastOptions
        {
            ExtensiveMisassemblySize = extensiveMisassemblySize != 1000 ? extensiveMisassemblySize : preset.ExtensiveMisassemblySize,
            LocalMisassemblySize = localMisassemblySize,
            ScaffoldGapMaxSize = scaffoldGapMaxSize,
            MinAlignment = minAlignment != 65 ? minAlignment : preset.MinAlignment,
            MinIdentity = minIdentity,
            CircularReference = !large && circularReference,
            StrictNA = strictNA,
            AmbiguityUsage = usage,
            AmbiguityScore = ambiguityScore,
            UnalignedPartSize = unalignedPartSize,
            UnalignedMisassemblyThreshold = unalignedMisassemblyThreshold,
            NsBreakThreshold = nsBreakThreshold,
            MinContig = minContig != 0 ? minContig : preset.MinContig,
            LargeGenome = large,
            FragmentedReference = fragmented,
            FragmentedMaxIndent = fragmentedMaxIndent,
            StructuralVariations = svBed is null ? null : SourceGa.ParseStructuralVariationsBed(svBed),
            Features = features is null ? null : SourceGa.ParseQuastFeatures(features, featureType, format),
            FeatureMinOverlap = featureMinOverlap,
        };
    }

    [McpServerTool(Name = "local_quality", Title = "Assembly — Local quality windows", ReadOnly = true)]
    [Description("Compute per-window local composition metrics (GC fraction, N count, linguistic complexity). Windows start at 0, step, 2*step, ...; the last window is truncated at the sequence end; position is the 0-based window start.")]
    public static LocalQualityResult LocalQuality(
        [Description("Sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("Window size (default 1000).")] int windowSize = 1000,
        [Description("Step between window starts (default windowSize/2).")] int? stepSize = null)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        if (windowSize <= 0)
            throw new ArgumentException("Window size must be positive", nameof(windowSize));
        if (stepSize is <= 0)
            throw new ArgumentException("Step size must be positive", nameof(stepSize));

        return new(SourceGa.CalculateLocalQuality(sequences.Select(s => (s.Id, s.Sequence)), windowSize, stepSize)
            .Select(q => new LocalQualityWindow(q.SequenceId, q.Position, q.WindowSize, q.GcContent, q.NCount, q.Complexity))
            .ToList());
    }

    [McpServerTool(Name = "find_suspicious_regions", Title = "Assembly — Suspicious regions (sequence-only screen)", ReadOnly = true)]
    [Description("Sequence-only screen (not a misassembly caller): regions with N-rich windows, windows whose GC deviates from the pooled assembly GC, or SDUST low-complexity intervals (Morgulis 2006). Reports the measured value of each criterion, no composite score. No published value defines "suspicious" GC or N content, so gcDeviation / maxNFraction / windowSize are caller parameters with unsourced convenience defaults; only the DUST level 2.0 (dustmasker -level 20) is sourced.")]
    public static SuspiciousRegionsResult FindSuspiciousRegions(
        [Description("Sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("Allowed |window GC - pooled GC| as a fraction (default 0.15: an unsourced convenience default, not a published rule — set it for your data).")] double gcDeviation = 0.15,
        [Description("DUST score threshold (default 2.0 = dustmasker level 20).")] double dustThreshold = 2.0,
        [Description("Maximum N fraction per window (default 0.1: an unsourced convenience default, not a published rule).")] double maxNFraction = 0.1,
        [Description("GC/N window size (default 500: an unsourced convenience default).")] int windowSize = 500,
        [Description("Step between window starts (default windowSize/2).")] int? stepSize = null)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        if (stepSize is <= 0)
            throw new ArgumentException("Step size must be positive", nameof(stepSize));

        return new(SourceGa.FindSuspiciousRegions(sequences.Select(s => (s.Id, s.Sequence)), gcDeviation, dustThreshold, maxNFraction, windowSize, stepSize)
            .Select(r => new SuspiciousRegion(r.SequenceId, r.Start, r.End, r.Reason, r.MaxGcDeviation, r.MaxNFraction, r.MaxDustScore))
            .ToList());
    }

    [McpServerTool(Name = "length_distribution", Title = "Assembly — Length distribution", ReadOnly = true)]
    [Description("Bucket sequence lengths into half-open bins [previous bound, bound) plus an overflow bucket (default bounds 100..1,000,000); bounds must be strictly increasing.")]
    public static LengthDistributionResult LengthDistribution(
        [Description("Sequence lengths.")] IReadOnlyList<int> lengths,
        [Description("Bin upper bounds (empty → defaults).")] int[]? bins = null)
    {
        if (lengths is null)
            throw new ArgumentException("Lengths cannot be null", nameof(lengths));

        var dist = SourceGa.CalculateLengthDistribution(lengths, bins ?? System.Array.Empty<int>());
        return new LengthDistributionResult(dist.ToDictionary(kv => kv.Key, kv => kv.Value));
    }


    [McpServerTool(Name = "find_marker_hits", Title = "Assembly — Marker gene hits (BLAST-like local alignments)", ReadOnly = true)]
    [Description("Lists the local alignments of one nucleotide marker gene to an assembly, on both strands (the hit table behind assess_completeness): every exact seed word of length min(seedWordSize, marker length) shared by the marker (or its reverse complement) and a sequence gives a diagonal; diagonal clusters are aligned with an affine-gap local alignment (BLAST blastn scoring +2/-3, gap 5 + 2k). Each hit has 0-based inclusive sequence and marker coordinates, identity, aligned fraction of the marker, BLAST bit score and Karlin-Altschul E-value (search space = marker length x total assembly length); maxEValue discards larger E-values. Reverse-strand hits keep forward-strand sequence coordinates.")]
    public static MarkerHitsResult FindMarkerHits(
        [Description("Marker nucleotide sequence (non-empty).")] string markerSequence,
        [Description("Assembled sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Exact seed word length (default 28 = BLAST+ megablast; 11 = blastn task); at least 4.")] int seedWordSize = SourceGa.MarkerSeedWordSize,
        [Description("Optional Karlin-Altschul E-value cut-off (> 0): hits with a larger E-value are dropped. Omit for no filter.")] double? maxEValue = null)
    {
        if (markerSequence is null)
            throw new ArgumentException("Marker sequence cannot be null", nameof(markerSequence));
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        if (seedWordSize < SourceGa.MinMarkerSeedWordSize)
            throw new ArgumentException($"Seed word size must be at least {SourceGa.MinMarkerSeedWordSize}", nameof(seedWordSize));
        if (maxEValue is { } e && !(e > 0))
            throw new ArgumentException("E-value cut-off must be positive", nameof(maxEValue));

        return new(SourceGa.FindMarkerHits(markerSequence, assembly.Select(s => (s.Id, s.Sequence)), seedWordSize, maxEValue));
    }

    private static Seqeron.Genomics.Core.GeneticCode ResolveGeneticCode(int tableNumber)
    {
        if (!Seqeron.Genomics.Core.GeneticCode.SupportedTableNumbers.Contains(tableNumber))
            throw new ArgumentOutOfRangeException(nameof(tableNumber), tableNumber,
                $"Unknown NCBI genetic code table. Supported: {string.Join(", ", Seqeron.Genomics.Core.GeneticCode.SupportedTableNumbers)}.");
        return Seqeron.Genomics.Core.GeneticCode.GetByTableNumber(tableNumber);
    }

    private static SourceGa.ProteinExtension ResolveProteinExtension(string? extension)
    {
        if (string.IsNullOrWhiteSpace(extension))
            return SourceGa.ProteinExtension.BlastXDrop;
        if (Enum.TryParse<SourceGa.ProteinExtension>(extension.Trim(), ignoreCase: true, out var mode)
            && Enum.IsDefined(mode))
            return mode;
        throw new ArgumentException($"Unknown extension '{extension}'. Supported: {string.Join(", ", Enum.GetNames<SourceGa.ProteinExtension>())}.", nameof(extension));
    }

    private static SourceGa.CompositionBasedStatistics? ResolveCompositionBasedStatistics(string? value)
    {
        if (string.IsNullOrWhiteSpace(value))
            return null;
        string v = value.Trim();
        if (v.Length == 1 && v[0] is >= '0' and <= '3')
            return (SourceGa.CompositionBasedStatistics)(v[0] - '0');
        if (Enum.TryParse<SourceGa.CompositionBasedStatistics>(v, ignoreCase: true, out var mode) && Enum.IsDefined(mode))
            return mode;
        throw new ArgumentException($"Unknown compositionBasedStatistics '{value}'. Supported: none, mode1, mode2, mode3 (or 0-3).", nameof(value));
    }

    [McpServerTool(Name = "find_protein_marker_hits", Title = "Assembly — Protein marker hits (tblastn-like translated search)", ReadOnly = true)]
    [Description("Lists the local alignments of one protein marker to the six-frame translation of an assembly (tblastn): BLAST+ neighbourhood-word seeding (word 3, BLOSUM62 threshold T 13, two-hit window 40), HSP extension by the NCBI BLAST+ protein pipeline (two-hit ungapped X-drop, preliminary gapped X-drop 15 bits, traceback X-drop 25 bits, interval-tree containment; extension = exhaustive selects one BLOSUM62 affine-gap (11 + k) Smith-Waterman per triggered diagonal cluster), NCBI BLOSUM62 11/1 Karlin-Altschul bit score and E-value (n = total assembly length / 3, N = sequences; with sumStatistics (default true, tblastn -sum_stats) the BLAST_LinkHsps sum-statistics E-value: n = floor(frameLength/3), divided by the gap-decay factor 0.9, and HSPs on one strand of a sequence are linked into a sum E-value). Hits have 0-based inclusive forward-strand nucleotide coordinates, 0-based marker (residue) coordinates, identity and aligned fraction of the marker; the strand is - for frames -1..-3. maxEValue (default 1e-3, BUSCO tblastn) discards larger E-values.")]
    public static MarkerHitsResult FindProteinMarkerHits(
        [Description("Marker protein sequence (amino-acid letters, non-empty).")] string markerSequence,
        [Description("Assembled nucleotide sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Neighbourhood word score threshold T (BLAST+ tblastn default 13); at least 1.")] int neighborhoodThreshold = SourceGa.ProteinNeighborhoodThreshold,
        [Description("Two-hit window in residues (BLAST+ default 40); 0 = one-hit seeding.")] int twoHitWindow = SourceGa.ProteinTwoHitWindow,
        [Description("E-value cut-off (> 0; default 1e-3 as BUSCO tblastn; BLAST+ default 10). Omit the cut-off with a very large value.")] double maxEValue = SourceGa.DefaultProteinMaxEValue,
        [Description("NCBI genetic code (translation table) number of the six-frame translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange.")] int geneticCode = 1,
        [Description("tblastn -sum_stats (default true, as tblastn 2.12 and later): E-values use BLAST_LinkHsps sum statistics, so even a single HSP is evaluated with n = floor(frameLength/3) and the gap-decay divisor 0.9 (E ≈ Spouge(raw, m, n)/0.9); false = the plain per-HSP Spouge E-value without HSP linking (pre-F370 behaviour).")] bool sumStatistics = true,
        [Description("HSP extension engine: "blastXDrop" (default; the NCBI BLAST+ pipeline: two-hit ungapped X-drop ceil(7 ln2/lambda_u) from the marker's own composition (16 for a standard composition), preliminary gapped X-drop 38 with its E-value reaping, traceback X-drop 64, common-endpoint purge, containment; reproduces tblastn -comp_based_stats 0 HSP lists, weak HSPs included: identical full lists in 150/150, 130/130 and 109/110 corpus cases; falls back to exhaustive for twoHitWindow 0) or "exhaustive" (cluster-wise Smith-Waterman-Gotoh, any T/window). Case-insensitive.")] string extension = "blastXDrop",
        [Description("tblastn -comp_based_stats: "none" (0, plain BLOSUM62), "mode1" (1, composition-based statistics: the matrix is rescaled to the lambda of the pair composition), "mode2" (2, conditional compositional score matrix adjustment; default, as tblastn, with the blastXDrop extension) or "mode3" (3, unconditional adjustment); case-insensitive, also 0-3. Modes 1-3 realign every HSP from its gapped start with the adjusted matrix (x32 scaled integers, SEG-filtered subject window, kappa realignment), modes 2/3 use 5 x the E-value for the preliminary cut-off; reproduce the tblastn 2.12 HSP lists, scores and E-values of 110 composition-biased and 160 unbiased/near-identical cases. Omitted = mode2 with extension blastXDrop, none with exhaustive; an explicit mode1-3 needs blastXDrop.")] string? compositionBasedStatistics = null)
    {
        if (markerSequence is null)
            throw new ArgumentException("Marker sequence cannot be null", nameof(markerSequence));
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        if (neighborhoodThreshold < 1)
            throw new ArgumentException("Neighborhood threshold must be at least 1", nameof(neighborhoodThreshold));
        if (twoHitWindow < 0)
            throw new ArgumentException("Two-hit window must be non-negative", nameof(twoHitWindow));
        if (!(maxEValue > 0))
            throw new ArgumentException("E-value cut-off must be positive", nameof(maxEValue));

        return new(SourceGa.FindProteinMarkerHits(markerSequence, assembly.Select(s => (s.Id, s.Sequence)),
            neighborhoodThreshold, twoHitWindow, maxEValue, ResolveGeneticCode(geneticCode), sumStatistics, ResolveProteinExtension(extension),
            ResolveCompositionBasedStatistics(compositionBasedStatistics)));
    }

    [McpServerTool(Name = "assess_protein_completeness", Title = "Assembly — BUSCO-like completeness with protein markers (translated search)", ReadOnly = true)]
    [Description("Assess assembly completeness with protein marker genes searched in the six-frame translation of the assembly (tblastn-style: neighbourhood-word two-hit seeding, BLOSUM62 11/1 local alignment, Karlin-Altschul E-value cut-off default 1e-3 as BUSCO tblastn; sumStatistics default true = tblastn -sum_stats sum-statistics E-values) and classify each marker with the compleasm rules (identity 0.4 protein default) into complete single-copy / duplicated / fragmented / missing; BUSCO percentages and C:S:D:F:M notation.")]
    public static SourceGa.CompletenessResult AssessProteinCompleteness(
        [Description("Assembled nucleotide sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Marker proteins (geneId, amino-acid sequence).")] IReadOnlyList<NamedSequence> markerProteins,
        [Description("Identity threshold in [0, 1] (compleasm min_identity; protein default 0.4).")] double identityThreshold = SourceGa.DefaultProteinIdentityThreshold,
        [Description("Aligned-fraction threshold for a complete hit in [0, 1] (compleasm min_complete; default 0.9).")] double coverageThreshold = 0.9,
        [Description("Aligned fraction that makes a hit valid regardless of identity, in [0, 1] (compleasm min_length_percent; default 0.6).")] double minLengthFraction = SourceGa.DefaultMarkerMinLengthFraction,
        [Description("Neighbourhood word score threshold T (default 13); at least 1.")] int neighborhoodThreshold = SourceGa.ProteinNeighborhoodThreshold,
        [Description("Two-hit window in residues (default 40); 0 = one-hit.")] int twoHitWindow = SourceGa.ProteinTwoHitWindow,
        [Description("E-value cut-off (> 0; default 1e-3).")] double maxEValue = SourceGa.DefaultProteinMaxEValue,
        [Description("NCBI genetic code (translation table) number of the six-frame translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange.")] int geneticCode = 1,
        [Description("tblastn -sum_stats (default true, as tblastn 2.12 and later): E-values use BLAST_LinkHsps sum statistics, so even a single HSP is evaluated with n = floor(frameLength/3) and the gap-decay divisor 0.9 (E ≈ Spouge(raw, m, n)/0.9); false = the plain per-HSP Spouge E-value without HSP linking (pre-F370 behaviour).")] bool sumStatistics = true,
        [Description("HSP extension engine: "blastXDrop" (default; the NCBI BLAST+ pipeline: two-hit ungapped X-drop ceil(7 ln2/lambda_u) from the marker's own composition (16 for a standard composition), preliminary gapped X-drop 38 with its E-value reaping, traceback X-drop 64, common-endpoint purge, containment; reproduces tblastn -comp_based_stats 0 HSP lists, weak HSPs included: identical full lists in 150/150, 130/130 and 109/110 corpus cases; falls back to exhaustive for twoHitWindow 0) or "exhaustive" (cluster-wise Smith-Waterman-Gotoh, any T/window). Case-insensitive.")] string extension = "blastXDrop",
        [Description("tblastn -comp_based_stats: "none" (0, plain BLOSUM62), "mode1" (1, composition-based statistics: the matrix is rescaled to the lambda of the pair composition), "mode2" (2, conditional compositional score matrix adjustment; default, as tblastn, with the blastXDrop extension) or "mode3" (3, unconditional adjustment); case-insensitive, also 0-3. Modes 1-3 realign every HSP from its gapped start with the adjusted matrix (x32 scaled integers, SEG-filtered subject window, kappa realignment), modes 2/3 use 5 x the E-value for the preliminary cut-off; reproduce the tblastn 2.12 HSP lists, scores and E-values of 110 composition-biased and 160 unbiased/near-identical cases. Omitted = mode2 with extension blastXDrop, none with exhaustive; an explicit mode1-3 needs blastXDrop.")] string? compositionBasedStatistics = null)
    {
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        if (markerProteins is null)
            throw new ArgumentException("Marker proteins cannot be null", nameof(markerProteins));
        if (identityThreshold is < 0 or > 1 || double.IsNaN(identityThreshold))
            throw new ArgumentException("Identity threshold must be in [0, 1]", nameof(identityThreshold));
        if (coverageThreshold is < 0 or > 1 || double.IsNaN(coverageThreshold))
            throw new ArgumentException("Coverage threshold must be in [0, 1]", nameof(coverageThreshold));
        if (minLengthFraction is < 0 or > 1 || double.IsNaN(minLengthFraction))
            throw new ArgumentException("Minimum length fraction must be in [0, 1]", nameof(minLengthFraction));
        if (neighborhoodThreshold < 1)
            throw new ArgumentException("Neighborhood threshold must be at least 1", nameof(neighborhoodThreshold));
        if (twoHitWindow < 0)
            throw new ArgumentException("Two-hit window must be non-negative", nameof(twoHitWindow));
        if (!(maxEValue > 0))
            throw new ArgumentException("E-value cut-off must be positive", nameof(maxEValue));

        return SourceGa.AssessProteinCompleteness(
            assembly.Select(s => (s.Id, s.Sequence)),
            markerProteins.Select(s => (s.Id, s.Sequence)),
            identityThreshold, coverageThreshold, minLengthFraction, neighborhoodThreshold, twoHitWindow, maxEValue, ResolveGeneticCode(geneticCode), sumStatistics,
            ResolveProteinExtension(extension), ResolveCompositionBasedStatistics(compositionBasedStatistics));
    }

    // ---- Profile-HMM (BUSCO-style) completeness (B10 R1-WP22b, A11-1) ----
    [McpServerTool(Name = "assess_profile_completeness", Title = "Assembly — BUSCO-style completeness with profile HMMs", ReadOnly = true)]
    [Description("Assess assembly completeness with BUSCO profile HMMs (HMMER3 text, one model per entry; the id is the BUSCO id): every profile is searched with the Plan7 hmmsearch-parity pipeline (the hmmsearch filter cascade MSV / bias filter / Viterbi / Forward with the F1 0.02, F2 1e-3, F3 1e-5 defaults, null2-corrected sequence score, domain envelopes with HMM coordinates from the optimal-accuracy alignment) against the stop-delimited ORF segments of the six-frame translation of the assembly (BUSCO's default genome mode instead maps the lineage proteins to the genome with miniprot and searches the translated hits: assess_busco_genome_completeness), and classified by a port of BUSCO 6.1.0 hmmer.py with the length rule of datasetVersion (odb10 default: score >= scores_cutoff, matched HMM length vs mean +/- 2 sigma of lengths_cutoff: complete / very large / fragment; odb12: matched length >= 0.8 x profile length; odb12.2: target length window from the median and scaled MAD; then duplicate removal, 0.85 x best-score filter): single-copy, duplicated, fragmented, missing; BUSCO percentages and C:S:D:F:M notation.")]
    public static SourceGa.CompletenessResult AssessProfileCompleteness(
        [Description("Assembled nucleotide sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Profile HMMs: id = BUSCO id, sequence = HMMER3 text of the model.")] IReadOnlyList<NamedSequence> profiles,
        [Description("BUSCO scores_cutoff file content: one 'id score' per line.")] string scoresCutoff,
        [Description("BUSCO lengths_cutoff file content: odb10 'id ? sd length', odb12.2 'id median scaled_MAD' per line; ignored (may be empty) for datasetVersion odb12.")] string lengthsCutoff,
        [Description("Shortest ORF segment searched in residues (default 1 = all).")] int minOrfLength = 1,
        [Description("NCBI genetic code (translation table) number of the six-frame translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange.")] int geneticCode = 1,
        [Description("BUSCO 6.1.0 length rule: 'odb10' (default; zeta of the matched HMM length), 'odb12' (legacy, no lengths_cutoff: complete iff matched HMM length >= 0.8 x profile length) or 'odb12.2' (target length within [min(0.9 med, med - min(25, 2 smad), 0.8 profile length), 1.5 med]).")] string datasetVersion = "odb10",
        [Description("Apply the hmmsearch filter cascade (MSV, bias filter, Viterbi, Forward; default true = hmmsearch default; false = --max).")] bool hmmerFilters = true,
        [Description("hmmsearch --F1: MSV stage P-value threshold (default 0.02).")] double f1 = 0.02,
        [Description("hmmsearch --F2: Viterbi stage P-value threshold (default 0.001).")] double f2 = 1e-3,
        [Description("hmmsearch --F3: Forward stage P-value threshold (default 1e-5).")] double f3 = 1e-5,
        [Description("Use the biased-composition filter HMM (default true; false = hmmsearch --nobias).")] bool biasFilter = true)
    {
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        if (profiles is null)
            throw new ArgumentException("Profiles cannot be null", nameof(profiles));
        if (scoresCutoff is null)
            throw new ArgumentException("Scores cutoff cannot be null", nameof(scoresCutoff));
        var version = ResolveBuscoVersion(datasetVersion);
        if (lengthsCutoff is null && version != SourceGa.BuscoDatasetVersion.Odb12)
            throw new ArgumentException("Lengths cutoff cannot be null", nameof(lengthsCutoff));
        if (minOrfLength < 1)
            throw new ArgumentException("Minimum ORF length must be at least 1", nameof(minOrfLength));
        if (!(f1 >= 0 && f2 >= 0 && f3 >= 0))
            throw new ArgumentException("F1, F2 and F3 must be non-negative", nameof(f1));

        return SourceGa.AssessProfileCompleteness(
            assembly.Select(s => (s.Id, s.Sequence)),
            profiles.Select(s => (s.Id, s.Sequence)),
            scoresCutoff, lengthsCutoff, minOrfLength, ResolveGeneticCode(geneticCode), version,
            new Seqeron.Genomics.Analysis.Plan7ProfileHmm.Plan7SearchOptions(hmmerFilters, f1, f2, f3, biasFilter));
    }

    // ---- BUSCO genome mode, default eukaryote (Miniprot) pipeline (B10 R10-WP5, A22-1) ----
    [McpServerTool(Name = "assess_busco_genome_completeness", Title = "Assembly — BUSCO genome mode (Miniprot pipeline)", ReadOnly = true)]
    [Description("BUSCO genome-mode completeness with BUSCO's default eukaryote pipeline (BUSCO >= 5.7: Miniprot; no species training): the lineage reference proteins (refseq_db.faa; ids '<busco id>_<n>...') are mapped to the assembly with the miniprot port (sketch index, chaining, region refinement, nasw alignment; command line 'miniprot --trans -u -I --outs 0.95 --gff': maximum intron from the genome size, hits scoring >= 0.95 x the best kept), the hits are grouped by BUSCO id and a hit overlapping a better hit of its group by > 80 % is dropped (MiniprotAlignRunner.parse_output), the translated protein of every hit (##STA) is searched with that BUSCO's profile HMM (hmmsearch parity: filter cascade, null2, E-value over the BUSCO's proteins), and the domain tables go through BUSCO's hmmer.py (length rule of datasetVersion, duplicate removal, 0.85 x best-score filter), GenomeAnalysis.validate_output (exon-level overlap resolution between different BUSCOs with trimming) and the miniprot branch of consolidate_busco_lists (copies without internal stop preferred). Returns the counts (single-copy, duplicated, fragmented, missing, C:S:D:F:M percentages), per-BUSCO calls with gene ids contig:start-end, the genes, the percentage of Complete BUSCOs with internal stops and the average identity. stopCodonSource 'busco' (default) reproduces BUSCO's stop_codon_count, which reads PAF column 17 (da:i:, distance to the start codon) instead of st:i:; 'miniprot' uses the in-frame stop count.")]
    public static SourceGa.BuscoGenomeReport AssessBuscoGenomeCompleteness(
        [Description("Assembled nucleotide sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Lineage reference proteins (refseq_db.faa): id '<busco id>_<n>[:...]' (the BUSCO id is the text before the first '_'), sequence = amino acids.")] IReadOnlyList<NamedSequence> refseqProteins,
        [Description("Profile HMMs: id = BUSCO id, sequence = HMMER3 text of the model.")] IReadOnlyList<NamedSequence> profiles,
        [Description("BUSCO scores_cutoff file content: one 'id score' per line.")] string scoresCutoff,
        [Description("BUSCO lengths_cutoff file content: odb10 'id ? sd length', odb12.2 'id median scaled_MAD' per line; ignored (may be empty) for datasetVersion odb12.")] string lengthsCutoff,
        [Description("BUSCO 6.1.0 length rule: 'odb10' (default), 'odb12' (legacy, matched HMM length >= 0.8 x profile length) or 'odb12.2' (target length window from median and scaled MAD).")] string datasetVersion = "odb10",
        [Description("Source of the per-hit stop-codon count: 'busco' (default, verbatim BUSCO: PAF column 17) or 'miniprot' (in-frame stops, st:i:).")] string stopCodonSource = "busco",
        [Description("Apply the hmmsearch filter cascade (default true; false = --max).")] bool hmmerFilters = true,
        [Description("miniprot -k: k-mer size of the index (default 6).")] int miniprotKmer = 6,
        [Description("miniprot -L: minimum ORF length to index, in codons (default 30).")] int miniprotMinOrfLength = 30)
    {
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        if (refseqProteins is null)
            throw new ArgumentException("Reference proteins cannot be null", nameof(refseqProteins));
        if (profiles is null)
            throw new ArgumentException("Profiles cannot be null", nameof(profiles));
        if (scoresCutoff is null)
            throw new ArgumentException("Scores cutoff cannot be null", nameof(scoresCutoff));
        var version = ResolveBuscoVersion(datasetVersion);
        if (lengthsCutoff is null && version != SourceGa.BuscoDatasetVersion.Odb12)
            throw new ArgumentException("Lengths cutoff cannot be null", nameof(lengthsCutoff));
        var source = (stopCodonSource ?? "busco").Trim().ToLowerInvariant() switch
        {
            "busco" => SourceGa.BuscoStopCodonSource.BuscoColumn17,
            "miniprot" => SourceGa.BuscoStopCodonSource.InFrameStops,
            _ => throw new ArgumentException("stopCodonSource must be 'busco' or 'miniprot'", nameof(stopCodonSource)),
        };
        var options = new SourceGa.BuscoGenomeOptions
        {
            DatasetVersion = version,
            StopCodonSource = source,
            MiniprotIndex = new SourceGa.MiniprotIndexOptions { Kmer = miniprotKmer, MinAaLength = miniprotMinOrfLength },
            Filters = hmmerFilters ? null : Seqeron.Genomics.Analysis.Plan7ProfileHmm.Plan7SearchOptions.Max,
        };
        return SourceGa.AssessBuscoGenomeCompleteness(
            assembly.Select(s => (s.Id, s.Sequence)), refseqProteins.Select(s => (s.Id, s.Sequence)), profiles.Select(s => (s.Id, s.Sequence)),
            scoresCutoff, lengthsCutoff, options);
    }

    private static SourceGa.BuscoRelease ResolveBuscoRelease(string? name) => (name ?? "busco6").Trim().ToLowerInvariant() switch
    {
        "busco6" or "6" or "6.1.0" => SourceGa.BuscoRelease.Busco6,
        "busco5" or "5" or "5.5.0" => SourceGa.BuscoRelease.Busco5,
        _ => throw new ArgumentException("release must be 'busco6' or 'busco5'", nameof(name)),
    };

    private static SourceGa.BuscoDatasetVersion ResolveBuscoVersion(string? name) => (name ?? "odb10").Trim().ToLowerInvariant() switch
    {
        "odb10" => SourceGa.BuscoDatasetVersion.Odb10,
        "odb12" => SourceGa.BuscoDatasetVersion.Odb12,
        "odb12.2" or "odb12_2" => SourceGa.BuscoDatasetVersion.Odb12_2,
        _ => throw new ArgumentException("datasetVersion must be 'odb10', 'odb12' or 'odb12.2'", nameof(name)),
    };

    // ---- GenomeScope 2.0 k-mer spectrum fit (B10 R1-WP23, A11-4) ----
    [McpServerTool(Name = "fit_genomescope_model", Title = "Assembly — GenomeScope 2.0 k-mer spectrum model fit", ReadOnly = true)]
    [Description("Fit the GenomeScope 2.0 negative-binomial mixture (ploidy 1-6, topology 0 = default or the restricted genotype-class models of -t: 1 for ploidy 1-3, 1-2 for 4, 1-5 for 5, 1-16 for 6, -1 = try all topologies of the ploidy and keep the better; optimizer 'minpack' (default: port of MINPACK lmdif with the clamped bounds of minpack.lm nlsLM, factor 0.1, maxiter 200, as GenomeScope runs it) or 'boundedLm' (the former default: the library's bounded Levenberg-Marquardt); transformExp = GenomeScope --transform_exp t: the fit target is the transformed histogram x^t*y, default 1) to a k-mer count histogram and report haploid genome size, heterozygosity (sum of the het rates), repeat length and fraction, unique length, per-base sequencing error rate, k-mer coverage, over-dispersion and model amplitude. The last histogram row is dropped as the overflow bin (as genomescope.R) unless dropOverflowBin = false. Fails when no model converges.")]
    public static GenomeScopeFitResult FitGenomeScopeModel(
        [Description("k-mer histogram (coverage, frequency), ascending coverage from 1 (jellyfish histo / kmc_tools histogram).")] IReadOnlyList<KmerHistogramBin> histogram,
        [Description("k-mer length (>= 1).")] int k,
        [Description("Ploidy 1-6 (default 2).")] int ploidy = 2,
        [Description("Ignore k-mers above this coverage; -1 = no limit (GenomeScope --max_kmercov).")] int maxKmerCoverage = -1,
        [Description("Initial k-mer coverage; -1 = detect (GenomeScope --kmercov).")] double initialKmerCoverage = -1,
        [Description("Drop the last histogram row (overflow bin), as genomescope.R (default true).")] bool dropOverflowBin = true,
        [Description("GenomeScope -t topology: 0 (default), 1..max of the ploidy (ploidy 1-3: 1; 4: 2; 5: 5; 6: 16) or -1 to fit all topologies of the ploidy and keep the best.")] int topology = 0,
        [Description("Optimiser: 'minpack' (default; MINPACK lmdif as R's nlsLM: clamped bounds, forward-difference Jacobian, factor 0.1, maxiter 200) or 'boundedLm' (the library's bounded Levenberg-Marquardt, the default before R10-WP2).")] string optimizer = "minpack",
        [Description("GenomeScope --transform_exp: the model is fitted to x^transformExp * y vs x (default 1; integer in [-10, 10]).")] int transformExp = 1)
    {
        if (histogram is null)
            throw new ArgumentException("Histogram cannot be null", nameof(histogram));
        if (transformExp is < -10 or > 10)
            throw new ArgumentException("transformExp must be within [-10, 10]", nameof(transformExp));
        if (k < 1)
            throw new ArgumentException("k must be at least 1", nameof(k));
        if (ploidy is < 1 or > 6)
            throw new ArgumentException("Ploidy must be between 1 and 6", nameof(ploidy));

        var f = SourceGa.FitGenomeScopeModel(
            histogram.Select(b => (b.Coverage, b.Frequency)), k, ploidy, maxKmerCoverage, initialKmerCoverage, dropOverflowBin, topology,
            optimizer?.Trim().ToLowerInvariant() switch
            {
                "boundedlm" or "bounded-lm" => SourceGa.GenomeScopeOptimizer.BoundedLevenbergMarquardt,
                "minpack" or "nlslm" or "default" or null => SourceGa.GenomeScopeOptimizer.Minpack,
                _ => throw new ArgumentException("optimizer must be 'boundedLm' or 'minpack'", nameof(optimizer)),
            },
            transformExp)
            ?? throw new InvalidOperationException("GenomeScope model did not converge");
        return new GenomeScopeFitResult(
            f.Ploidy, f.K, f.Repetitiveness, f.Heterozygosities, f.Heterozygosity, f.KmerCoverage, f.KmerCoverageStdErr,
            f.Bias, f.ModelLength, f.GenomeSize, f.RepeatLength, f.UniqueLength,
            f.GenomeSize > 0 ? f.RepeatLength / f.GenomeSize : 0.0, f.ErrorRate, f.ErrorKmers, f.TotalKmers, f.Deviance, f.Round, f.Topology);
    }

    // ---- Spliced protein-to-genome alignment (B10 R1-WP23, A11-3b) ----
    [McpServerTool(Name = "find_spliced_protein_hits", Title = "Assembly — Spliced protein-to-genome alignment (miniprot model)", ReadOnly = true)]
    [Description("Aligns one protein marker to an assembly with splicing (miniprot model): tblastn-style seed hits (E-value <= seedMaxEValue) define genomic windows on either strand; the window is aligned by a local spliced dynamic programme with BLOSUM62 matches (search = miniprot instead runs miniprot's own mp_align: anchor-gap global DP and X-drop 5'/3' extension of the nasw kernel, ranked by dp_max, with optional --spsc splice scores), affine protein gaps (11 + k), codon deletions, frameshifts (23) and introns in phase 0, 1 and 2 (intron open 29 + donor/acceptor penalties by signal: GT..AG 0, GT weak context 8, GC donor 15, AT..AC 21, other 30). Returns per locus the exon list (0-based inclusive contig coordinates and marker residue ranges), the intron signals (e.g. GT-AG), score, identity and marker coverage, and the miniprot stop accounting: stopCodons (n_stop, in-frame stop codons in match columns, deleted codons and joined codons of split residues; > 0 = frame-disrupted / pseudogene-like), exonStopCodons (per exon), distStop (dist_stop: nucleotides from the alignment end to the nearest in-frame stop downstream within the window, -1 none) and terminalStop (the stop_codon feature: the 3 nt after the last exon, present when the alignment reaches the marker end and the next codon is a stop, else null). compleasm ignores stops, so they do not change the completeness classification.")]
    public static SplicedProteinHitsResult FindSplicedProteinHits(
        [Description("Marker protein sequence (amino-acid letters, non-empty).")] string markerSequence,
        [Description("Assembled nucleotide sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Minimum intron length (default 30; at least 4).")] int minIntron = SourceGa.DefaultSplicedMinIntron,
        [Description("Maximum intron length for window sizing (default 10000; at least minIntron).")] int maxIntron = SourceGa.DefaultSplicedMaxIntron,
        [Description("E-value cut-off of the seed hits (> 0; default 1e-3).")] double seedMaxEValue = SourceGa.DefaultProteinMaxEValue,
        [Description("NCBI genetic code (translation table) number of the spliced codon scoring and seed translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange.")] int geneticCode = 1,
        [Description("Search layer: 'seeds' (default; tblastn-style seeds) or 'miniprot' (miniprot's own sketch index, anchor chaining, region refinement and alignment window; seedMaxEValue and maxIntron are then unused, miniprotMaxIntron applies).")] string search = "seeds",
        [Description("miniprot -k: k-mer size of the index (default 6; miniprot search only).")] int miniprotKmer = 6,
        [Description("miniprot -M: modimizer bits, sample rate 1/2^M (default 1; miniprot search only).")] int miniprotModBit = 1,
        [Description("miniprot -b: bits per block (default 8; miniprot search only).")] int miniprotBlockBits = 8,
        [Description("miniprot -L: minimum ORF length to index, in codons (default 30; miniprot search only).")] int miniprotMinOrfLength = 30,
        [Description("miniprot -G: maximum intron size (default 200000; miniprot search only).")] int miniprotMaxIntron = 200000,
        [Description("miniprot -l: k-mer size of the refinement round (default 5; miniprot search only).")] int miniprotKmer2 = 5,
        [Description("miniprot --outs: output hits must score at least this fraction of the best (default 0.99; miniprot search only).")] double miniprotOutSimilarity = 0.99,
        [Description("miniprot -O: gap open of the alignment kernel (default 11; miniprot search only).")] int miniprotGapOpen = 11,
        [Description("miniprot -E: gap extension (default 1; miniprot search only).")] int miniprotGapExtend = 1,
        [Description("miniprot -J: intron open penalty (default 29, +10 with spliceScores unless given; miniprot search only).")] int? miniprotIntronOpen = null,
        [Description("miniprot --J2: intron open penalty of the 5'/3' end re-extension (default 19; miniprot search only).")] int? miniprotIntronOpenEnd = null,
        [Description("miniprot -F: frameshift penalty, also the stop-codon score of the matrix (default 23; miniprot search only).")] int miniprotFrameshift = 23,
        [Description("miniprot --xdrop: X-drop of the 5'/3' extensions (default 100; miniprot search only).")] int miniprotXDrop = 100,
        [Description("miniprot -B: bonus for an extension that reaches the protein end (default 5; miniprot search only).")] int miniprotEndBonus = 5,
        [Description("miniprot -j: splice-signal model, 0 none, 1 generic (default), 2 mammal (miniprot search only).")] int miniprotSpliceModel = 1,
        [Description("miniprot --spsc: external splice-site scores (contig, 0-based position, strand '+'/'-', type 'D'/'A', score); null = none (miniprot search only).")] IReadOnlyList<SpliceSiteScore>? spliceScores = null,
        [Description("miniprot -S: no splicing (non-spliced chaining, no pre-chaining; -G 1000 -e 1000 -J 10000 --J2 10000). A miniprotMaxIntron other than 200000 and an explicit miniprotIntronOpen / miniprotIntronOpenEnd override it as options after -S do (miniprot search only).")] bool miniprotNoSplicing = false,
        [Description("miniprot --dbg-aflt: debugging flag of mp_align, no seed filter and one global DP over the whole region instead of patching the gaps between anchors (miniprot search only).")] bool miniprotDebugAlignFilterOff = false)
    {
        if (markerSequence is null)
            throw new ArgumentException("Marker sequence cannot be null", nameof(markerSequence));
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        if (minIntron < 4)
            throw new ArgumentException("Minimum intron length must be at least 4", nameof(minIntron));
        if (maxIntron < minIntron)
            throw new ArgumentException("Maximum intron length cannot be below the minimum", nameof(maxIntron));
        if (!(seedMaxEValue > 0))
            throw new ArgumentException("Seed E-value cut-off must be positive", nameof(seedMaxEValue));

        var mode = ResolveSplicedSearch(search);
        var code = ResolveGeneticCode(geneticCode);
        if (mode == SourceGa.SplicedSearch.Seeds)
            return new(SourceGa.FindSplicedProteinHits(markerSequence, assembly.Select(s => (s.Id, s.Sequence)),
                minIntron, maxIntron, seedMaxEValue, geneticCode: code));
        return new(SourceGa.FindSplicedProteinHits(markerSequence, assembly.Select(s => (s.Id, s.Sequence)), minIntron, maxIntron, seedMaxEValue,
            geneticCode: code, search: mode,
            miniprotIndex: new SourceGa.MiniprotIndexOptions { Kmer = miniprotKmer, ModBit = miniprotModBit, BlockBits = miniprotBlockBits, MinAaLength = miniprotMinOrfLength, GeneticCode = code },
            miniprotMap: (miniprotNoSplicing ? SourceGa.MiniprotMapOptions.NoSplicing() : new SourceGa.MiniprotMapOptions()) with
            {
                MaxIntron = miniprotNoSplicing && miniprotMaxIntron == 200000 ? 1000 : miniprotMaxIntron, Kmer2 = miniprotKmer2, OutSimilarity = (float)miniprotOutSimilarity,
                GapOpen = miniprotGapOpen, GapExtend = miniprotGapExtend,
                IntronOpen = miniprotIntronOpen ?? (miniprotNoSplicing ? 10000 : 29), IntronOpenEnd = miniprotIntronOpenEnd ?? (miniprotNoSplicing ? 10000 : 19),
                KeepIntronOpen = miniprotNoSplicing || miniprotIntronOpen is not null || miniprotIntronOpenEnd is not null, FrameShift = miniprotFrameshift, XDrop = miniprotXDrop,
                DebugAlignFilterOff = miniprotDebugAlignFilterOff,
                EndBonus = miniprotEndBonus, SpliceModel = miniprotSpliceModel,
                SpliceScores = spliceScores?.Select(x => new SourceGa.MiniprotSpliceScore(x.Contig, x.Position, string.IsNullOrEmpty(x.Strand) ? '+' : x.Strand[0],
                    string.IsNullOrEmpty(x.Type) ? 'D' : char.ToUpperInvariant(x.Type[0]), x.Score)).ToList(),
            }));
    }

    private static SourceGa.SplicedSearch ResolveSplicedSearch(string? search) => (search ?? "seeds").Trim().ToLowerInvariant() switch
    {
        "seeds" => SourceGa.SplicedSearch.Seeds,
        "miniprot" => SourceGa.SplicedSearch.Miniprot,
        _ => throw new ArgumentException("Search must be 'seeds' or 'miniprot'", nameof(search)),
    };

    // ---- miniprot search layer (B10 R4-WP10b) ----
    [McpServerTool(Name = "map_miniprot_protein", Title = "Assembly — miniprot index, seeds, chains, regions and alignment windows", ReadOnly = true)]
    [Description("miniprot's search layer for one protein (lh3/miniprot mp_idx_build / mp_map up to mp_align): the assembly is sketched by clean ORFs (stop-free stretches of at least minOrfLength codons per frame, reduced 13-letter alphabet, k-mer k, hash, modimizer sample 1/2^M) into blocks of 2^blockBits nt on both strands; the protein's sampled k-mers are looked up with the box-plot occurrence cut-off, chained at block level (pre-chain) and base level (mp_chain), turned into regions (mp_reg_gen_from_block, mp_set_parent, mp_select_sub -p/-N), refined (re-sketch of the genomic stretch at k = kmer2 and re-chaining) and given the extension window that mp_align aligns. Returns the index size, the query sketch size, the occurrence cut-off, anchor and chain counts and the regions (contig, strand, 0-based half-open contig span, protein span, chain score, anchors, primary/secondary parent) with their alignment windows. Use find_spliced_protein_hits with search = miniprot for the full alignment.")]
    public static MiniprotMappingResult MapMiniprotProtein(
        [Description("Protein sequence (amino-acid letters, non-empty).")] string protein,
        [Description("Assembled nucleotide sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("k-mer size of the index, -k (default 6, 1..7).")] int kmer = 6,
        [Description("Modimizer bits, -M: sample rate 1/2^M (default 1).")] int modBit = 1,
        [Description("Bits per block, -b (default 8).")] int blockBits = 8,
        [Description("Minimum ORF length to index in codons, -L (default 30).")] int minOrfLength = 30,
        [Description("Maximum intron size, -G (default 200000).")] int maxIntron = 200000,
        [Description("k-mer size of the refinement round, -l (default 5).")] int kmer2 = 5,
        [Description("Spliced chaining (default true; false = --no-splice).")] bool spliced = true,
        [Description("Block-level pre-chaining (default true; false = --no-pre-chain).")] bool preChain = true,
        [Description("NCBI genetic code (translation table) number, default 1 = Standard (miniprot -T).")] int geneticCode = 1)
    {
        if (protein is null)
            throw new ArgumentException("Protein cannot be null", nameof(protein));
        if (string.IsNullOrWhiteSpace(protein))
            throw new ArgumentException("Protein cannot be empty", nameof(protein));
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        var code = ResolveGeneticCode(geneticCode);
        var mi = SourceGa.BuildMiniprotIndex(assembly.Select(s => (s.Id, s.Sequence)),
            new SourceGa.MiniprotIndexOptions { Kmer = kmer, ModBit = modBit, BlockBits = blockBits, MinAaLength = minOrfLength, GeneticCode = code });
        var map = SourceGa.MapMiniprotProtein(mi, protein.Trim().ToUpperInvariant(),
            new SourceGa.MiniprotMapOptions { MaxIntron = maxIntron, Kmer2 = kmer2, Spliced = spliced, PreChain = preChain });
        var regions = new List<MiniprotRegionItem>();
        for (int i = 0; i < map.Regions.Count; i++)
        {
            var r = map.Regions[i];
            var w = map.Windows[i];
            int contig = r.Vid >> 1;
            bool rev = (r.Vid & 1) != 0;
            int len = mi.ContigLength(contig);
            long wStart = 0, wEnd = 0;
            if (w.Aligned)
            {
                wStart = rev ? len - w.End : w.Start;
                wEnd = rev ? len - w.Start : w.End;
            }
            regions.Add(new MiniprotRegionItem(mi.ContigId(contig), rev ? '-' : '+',
                rev ? len - r.TargetEnd : r.TargetStart, rev ? len - r.TargetStart : r.TargetEnd, r.QueryStart, r.QueryEnd, r.ChainScore,
                r.UngappedChainScore, r.Count, r.Parent, r.SubCount,
                w.Aligned, wStart, wEnd));
        }
        return new(mi.BlockCount, mi.PairCount, map.Sketch.Count, map.MaxOccurrence, map.Anchors.Count, map.PreChained.Count, map.Chains.Count, regions);
    }

    [McpServerTool(Name = "assess_spliced_protein_completeness", Title = "Assembly — BUSCO-like completeness with spliced protein alignment (miniprot model)", ReadOnly = true)]
    [Description("Assess assembly completeness with protein marker genes aligned with splicing (see find_spliced_protein_hits): each marker is classified with the compleasm rules (identity 0.4 protein default) into complete single-copy / duplicated / fragmented / missing; a gene with introns is one complete hit instead of several fragments. BUSCO percentages and C:S:D:F:M notation.")]
    public static SourceGa.CompletenessResult AssessSplicedProteinCompleteness(
        [Description("Assembled nucleotide sequences (id, sequence).")] IReadOnlyList<NamedSequence> assembly,
        [Description("Marker proteins (geneId, amino-acid sequence).")] IReadOnlyList<NamedSequence> markerProteins,
        [Description("Identity threshold in [0, 1] (compleasm min_identity; protein default 0.4).")] double identityThreshold = SourceGa.DefaultProteinIdentityThreshold,
        [Description("Aligned-fraction threshold for a complete hit in [0, 1] (compleasm min_complete; default 0.9).")] double coverageThreshold = 0.9,
        [Description("Aligned fraction that makes a hit valid regardless of identity, in [0, 1] (compleasm min_length_percent; default 0.6).")] double minLengthFraction = SourceGa.DefaultMarkerMinLengthFraction,
        [Description("Minimum intron length (default 30; at least 4).")] int minIntron = SourceGa.DefaultSplicedMinIntron,
        [Description("Maximum intron length for window sizing (default 10000).")] int maxIntron = SourceGa.DefaultSplicedMaxIntron,
        [Description("E-value cut-off of the seed hits (> 0; default 1e-3).")] double seedMaxEValue = SourceGa.DefaultProteinMaxEValue,
        [Description("NCBI genetic code (translation table) number of the spliced codon scoring and seed translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange.")] int geneticCode = 1)
    {
        if (assembly is null)
            throw new ArgumentException("Assembly cannot be null", nameof(assembly));
        if (markerProteins is null)
            throw new ArgumentException("Marker proteins cannot be null", nameof(markerProteins));
        if (identityThreshold is < 0 or > 1 || double.IsNaN(identityThreshold))
            throw new ArgumentException("Identity threshold must be in [0, 1]", nameof(identityThreshold));
        if (coverageThreshold is < 0 or > 1 || double.IsNaN(coverageThreshold))
            throw new ArgumentException("Coverage threshold must be in [0, 1]", nameof(coverageThreshold));
        if (minLengthFraction is < 0 or > 1 || double.IsNaN(minLengthFraction))
            throw new ArgumentException("Minimum length fraction must be in [0, 1]", nameof(minLengthFraction));
        if (minIntron < 4)
            throw new ArgumentException("Minimum intron length must be at least 4", nameof(minIntron));
        if (maxIntron < minIntron)
            throw new ArgumentException("Maximum intron length cannot be below the minimum", nameof(maxIntron));
        if (!(seedMaxEValue > 0))
            throw new ArgumentException("Seed E-value cut-off must be positive", nameof(seedMaxEValue));

        return SourceGa.AssessSplicedProteinCompleteness(
            assembly.Select(s => (s.Id, s.Sequence)),
            markerProteins.Select(s => (s.Id, s.Sequence)),
            identityThreshold, coverageThreshold, minLengthFraction, minIntron, maxIntron, seedMaxEValue, ResolveGeneticCode(geneticCode));
    }

    private static SourceGa.WindowMaskerCounts? ParseCountsInput(string? text, string? base64)
    {
        if (text is not null && base64 is not null)
            throw new ArgumentException("Give countsText or countsBase64, not both.");
        try
        {
            if (text is not null) return SourceGa.ParseWindowMaskerCounts(text);
            if (base64 is not null) return SourceGa.ParseWindowMaskerCounts(Convert.FromBase64String(base64));
        }
        catch (Exception e) when (e is FormatException or InvalidDataException)
        {
            throw new ArgumentException("Invalid WindowMasker counts file: " + e.Message);
        }

        return null;
    }

    private static WindowMaskerCountsResult CountsResult(SourceGa.WindowMaskerCounts c, string format, int smemMb)
    {
        var fmt = format.ToLowerInvariant() switch
        {
            "ascii" => SourceGa.WindowMaskerCountsFormat.Ascii,
            "binary" => SourceGa.WindowMaskerCountsFormat.Binary,
            "oascii" => SourceGa.WindowMaskerCountsFormat.OAscii,
            "obinary" => SourceGa.WindowMaskerCountsFormat.OBinary,
            _ => throw new ArgumentException("format must be ascii, binary, oascii or obinary", nameof(format)),
        };
        if (smemMb < 1)
            throw new ArgumentException("smem must be >= 1", nameof(smemMb));
        bool text = fmt is SourceGa.WindowMaskerCountsFormat.Ascii or SourceGa.WindowMaskerCountsFormat.OAscii;
        var bytes = c.ToBytes(fmt, smemMb);
        return new WindowMaskerCountsResult(format.ToLowerInvariant(), c.UnitSize, c.TLow, c.TExtend, c.TThreshold, c.THigh, c.UnitCount,
            text ? System.Text.Encoding.ASCII.GetString(bytes) : null, text ? null : Convert.ToBase64String(bytes));
    }

    [McpServerTool(Name = "windowmasker_counts", Title = "Assembly — WindowMasker unit counts (mk_counts)", ReadOnly = true)]
    [Description("NCBI WindowMasker unit-counts database of a genome (windowmasker -mk_counts): counts every canonical unit (both strands pooled; windows with non-ACGT bases skipped), derives t_low / t_extend / t_threshold / t_high from the distribution percentiles (-th 90,99,99.5,99.8) and writes the file in -sformat ascii (text), oascii (text hash table, -smem), binary or obinary (base64 of the bytes). Output is byte-identical to the BLAST+ 2.12.0 windowmasker. Feed ascii/oascii text to find_repetitive_regions(countsText) (windowmasker -ustat) to mask other sequences with the genome's counts. -checkdup (log-only warnings in the toolkit) and -mem do not change the counts. The toolkit has no discontiguous-pattern counts.")]
    public static WindowMaskerCountsResult WindowMaskerCounts(
        [Description("The genome (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("Unit size 1..16 (-unit). Default null/0 = from the genome size: the largest k <= 15 with genomeSize / 4^k >= 5, plus one.")] int? unitSize = null,
        [Description("Genome size for the unit-size rule (-genome_size); default null = total length of the sequences.")] long? genomeSize = null,
        [Description("-t_low: store only units counted at least this often (0/null = derive from the 90th percentile in a second pass).")] int? lowCount = null,
        [Description("-t_high: cap of the stored counts (0/null = derive from the 99.8th percentile). With lowCount also given a single pass is made.")] int? highCount = null,
        [Description("Output format -sformat: ascii (default), oascii, binary, obinary.")] string format = "ascii",
        [Description("-smem for oascii/obinary: target size in MB of the hash table (default 512).")] int smemMb = 512,
        [Description("-meta: note written as the ##note: header line.")] string? metadata = null,
        [Description("Percentile of t_low (default 90).")] double lowPercentile = 90.0,
        [Description("Percentile of t_extend (default 99).")] double extendPercentile = 99.0,
        [Description("Percentile of t_threshold (default 99.5).")] double thresholdPercentile = 99.5,
        [Description("Percentile of t_high (default 99.8).")] double highPercentile = 99.8)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        SourceGa.WindowMaskerCounts counts;
        try
        {
            counts = SourceGa.GenerateWindowMaskerCounts(sequences.Select(s => (s.Id, s.Sequence)), unitSize, genomeSize, lowCount, highCount,
                [lowPercentile, extendPercentile, thresholdPercentile, highPercentile], metadata);
        }
        catch (ArgumentOutOfRangeException e)
        {
            throw new ArgumentException(e.Message, e.ParamName);
        }

        return CountsResult(counts, format, smemMb);
    }

    [McpServerTool(Name = "convert_windowmasker_counts", Title = "Assembly — Convert WindowMasker counts (convert)", ReadOnly = true)]
    [Description("windowmasker -convert: reads a WindowMasker unit-counts file (ascii or oascii text, or any format as base64) and rewrites it in another -sformat (ascii, oascii with -smem, binary, obinary base64) with the same units, counts and t_low / t_extend / t_threshold / t_high; the note of the input is kept unless metadata is given and the ascii statistics comments are not carried over. Byte-identical to the BLAST+ 2.12.0 windowmasker -convert (the converter always writes the obinary cache bit array).")]
    public static WindowMaskerCountsResult ConvertWindowMaskerCounts(
        [Description("Counts file as text (ascii or oascii).")] string? countsText = null,
        [Description("Counts file as base64 of its bytes (any format); exclusive with countsText.")] string? countsBase64 = null,
        [Description("Output format -sformat: ascii (default), oascii, binary, obinary.")] string format = "ascii",
        [Description("-smem for oascii/obinary (default 512).")] int smemMb = 512,
        [Description("-meta replacing the input's note.")] string? metadata = null)
    {
        var counts = ParseCountsInput(countsText, countsBase64)
            ?? throw new ArgumentException("countsText or countsBase64 is required.");
        return CountsResult(SourceGa.ConvertWindowMaskerCounts(counts, metadata), format, smemMb);
    }

    [McpServerTool(Name = "window_masker_thresholds", Title = "Assembly — WindowMasker count-database thresholds", ReadOnly = true)]
    [Description("NCBI WindowMasker thresholds T_low / T_extend / T_threshold / T_high from percentiles of the pooled unit-count distribution of the sequences (windowmasker -mk_counts; defaults -th 90,99,99.5,99.8; units counted on both strands, counts above 500 pooled): threshold j is the smallest count whose cumulative share of distinct units reaches percentile j. useMinCount = (T_low+1)/2 is the default score of a rare unit. These are the values find_repetitive_regions derives when given percentiles. With a discontiguous pattern the units are the pattern units and kmerSize is ignored.")]
    public static SourceGa.WindowMaskerThresholds WindowMaskerThresholds(
        [Description("Sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("K-mer size (default 15; >= 1; ignored with a pattern).")] int kmerSize = 15,
        [Description("T_low percentile (0,100] (default 90).")] double lowPercentile = 90.0,
        [Description("T_extend percentile (0,100] (default 99).")] double extendPercentile = 99.0,
        [Description("T_threshold percentile (0,100] (default 99.5).")] double thresholdPercentile = 99.5,
        [Description("T_high percentile (0,100] (default 99.8).")] double highPercentile = 99.8,
        [Description("Discontiguous unit mask, e.g. '1101' (default none = contiguous k-mers).")] string? pattern = null)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        if (kmerSize <= 0 && pattern is null)
            throw new ArgumentException("K-mer size must be positive", nameof(kmerSize));

        return SourceGa.ComputeWindowMaskerThresholds(
            sequences.Select(s => (s.Id, s.Sequence)), kmerSize, lowPercentile, extendPercentile, thresholdPercentile, highPercentile, pattern);
    }

    [McpServerTool(Name = "filter_by_length", Title = "Assembly — Filter sequences by length", ReadOnly = true)]
    [Description("Keeps, in input order, the sequences with minLength <= length <= maxLength (both bounds inclusive, as QUAST --min-contig and seqkit seq -m/-M); length counts every character, N included. A minimum above the maximum yields nothing.")]
    public static NamedSequencesResult FilterByLength(
        [Description("Sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("Minimum length, inclusive (default 0).")] int minLength = 0,
        [Description("Maximum length, inclusive (default int.MaxValue).")] int maxLength = int.MaxValue)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));

        return new(SourceGa.FilterByLength(sequences.Select(s => (s.Id, s.Sequence)), minLength, maxLength)
            .Select(s => new NamedSequence(s.Id, s.Sequence))
            .ToList());
    }

    [McpServerTool(Name = "sort_by_length", Title = "Assembly — Sort sequences by length", ReadOnly = true)]
    [Description("Sorts sequences by length, descending by default; stable (equal lengths keep their input order).")]
    public static NamedSequencesResult SortByLength(
        [Description("Sequences (id, sequence).")] IReadOnlyList<NamedSequence> sequences,
        [Description("Longest first (default true); false = shortest first.")] bool descending = true)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));

        return new(SourceGa.SortByLength(sequences.Select(s => (s.Id, s.Sequence)), descending)
            .Select(s => new NamedSequence(s.Id, s.Sequence))
            .ToList());
    }

    [McpServerTool(Name = "format_agp", Title = "Assembly — AGP v2.1 text from scaffolds", ReadOnly = true)]
    [Description("Writes the scaffold structure of analyze_scaffolds as an NCBI AGP v2.1 file (tab-separated, 1-based inclusive): per scaffold the parts in order, components of type W (WGS contig, component id {scaffold}_contig{n}, component 1..length, orientation +) and gaps of type N (specified size) or U (unknown size: exactly 100 N) with the caller-supplied gap type (column 7b), linkage (8b) and linkage evidence (9b). The AGP specification defines no defaults for 7b/8b/9b and a FASTA carries no linkage evidence, so they are required. gapType: scaffold, contig, centromere, short_arm, heterochromatin, telomere, repeat, contamination. Valid combinations (NCBI 'Describing breaks and continuity'): scaffold/contamination with linkage true; contig and the biological types with false; repeat either. linkageEvidence: na (exactly when linkage is false), paired-ends, align_genus, align_xgenus, align_trnscpt, within_clone, clone_contig, map, pcr, proximity_ligation, strobe, unspecified (contamination), several joined with ';'. A scaffold starting or ending with a gap is refused unless the gap type is biological (centromere, short_arm, heterochromatin, telomere); an empty scaffold is refused.")]
    public static AgpTextResult FormatAgp(
        [Description("Scaffolds (id, sequence).")] IReadOnlyList<NamedSequence> scaffolds,
        [Description("AGP column 7b of every gap line: scaffold, contig, centromere, short_arm, heterochromatin, telomere, repeat or contamination.")] string gapType,
        [Description("AGP column 8b: evidence of linkage across the gaps (true = yes, false = no).")] bool linkage,
        [Description("AGP column 9b: linkage evidence (na when linkage is false), several joined with ';'.")] string linkageEvidence,
        [Description("Minimum N-run length that is a gap (default 10).")] int minGapLength = SourceGa.DefaultScaffoldGapMinLength,
        [Description("QUAST correct_seq: treat every non-ACGT symbol as N (default true); false = only N/n.")] bool nonAcgtAsGap = true,
        [Description("Start with the '##agp-version 2.1' pragma line (default true).")] bool includeVersionPragma = true)
    {
        if (scaffolds is null)
            throw new ArgumentException("Scaffolds cannot be null", nameof(scaffolds));
        if (gapType is null)
            throw new ArgumentException("Gap type cannot be null", nameof(gapType));
        if (linkageEvidence is null)
            throw new ArgumentException("Linkage evidence cannot be null", nameof(linkageEvidence));
        if (minGapLength <= 0)
            throw new ArgumentException("Minimum gap length must be positive", nameof(minGapLength));

        var structures = SourceGa.AnalyzeScaffolds(scaffolds.Select(s => (s.Id, s.Sequence)), minGapLength, nonAcgtAsGap).ToList();
        return new(SourceGa.FormatAgp(structures, gapType, linkage, linkageEvidence, includeVersionPragma), structures.Count);
    }

    // ===== R3-WP4b (A20-19): tools for public library APIs that had none =====

    [McpServerTool(Name = "format_delta", Title = "Assembly — nucmer delta file text (FormatDelta)", ReadOnly = true)]
    [Description("Writes nucmer alignment records (as returned by nucmer_align_assemblies / delta_filter_alignments) as a MUMmer delta file: line 1 'referencePath queryPath', line 2 'NUCMER', then per reference/query sequence pair a '>reference query referenceLength queryLength' header followed, per alignment, by 'sR eR sQ eQ errors similarityErrors nonAlphas' and the delta values (indel positions, one per line) closed by 0. Coordinates are 1-based inclusive; queryStart > queryEnd = reverse strand. The file layout of MUMmer 4 nucmer/delta-filter output (show-coords, show-snps and dnadiff read it).")]
    public static DeltaTextResult FormatDelta(
        [Description("Alignments {reference, query, referenceLength, queryLength, referenceStart, referenceEnd, queryStart, queryEnd, errors, similarityErrors, nonAlphas, delta}.")] IReadOnlyList<SourceGa.NucmerAlignment> alignments,
        [Description("Path written on line 1 for the reference (default reference.fa).")] string referencePath = "reference.fa",
        [Description("Path written on line 1 for the query (default query.fa).")] string queryPath = "query.fa")
    {
        if (alignments is null)
            throw new ArgumentException("Alignments cannot be null", nameof(alignments));
        return new(SourceGa.FormatDelta(alignments, referencePath, queryPath));
    }

    // ===== R4-WP11c (A21-39): promer (protein MUMmer) =====

    private static SourceGa.PromerOptions PromerOptionsOf(int minMatch, int minCluster, int maxGap, double diagonalFactor, int breakLength, int matrix,
        int maskLength, bool uniqueInBoth, bool maxMatch, bool extend, bool optimize)
    {
        if (maxMatch && uniqueInBoth)
            throw new ArgumentException("maxMatch and uniqueInBoth conflict (promer: multiple matching algorithms selected)", nameof(maxMatch));
        return new SourceGa.PromerOptions
        {
            MinMatch = minMatch, MinCluster = minCluster, MaxGap = maxGap, DiagonalFactor = diagonalFactor, BreakLength = breakLength,
            Matrix = matrix, MaskLength = maskLength, UniqueInBoth = uniqueInBoth, MaxMatch = maxMatch, Extend = extend, Optimize = optimize,
        };
    }

    [McpServerTool(Name = "promer_align_assemblies", Title = "Assembly — promer alignments (six-frame protein MUMmer, PROMER delta)", ReadOnly = true)]
    [Description("MUMmer 4 promer alignment of assembly 2 (query) against assembly 1 (reference) in amino-acid space: both DNA inputs are translated in all six frames and masked (prepro), anchors come from the protein mummer match finder (-mumreference by default, -l 6 amino acids), clustered by mgaps (-l 20 -s 30 -f .11, fixed diagonal difference 5), then extended by postpro with a BLOSUM matrix (-x 1 BLOSUM45, 2 BLOSUM62, 3 BLOSUM80; gap open -10, extend -1; break length -b 60 amino acids). Returns the PROMER delta records and the delta file text. Coordinates are DNA, 1-based inclusive; start > end marks a reverse-strand frame of either sequence; delta values count amino acids (1 step = 3 nucleotides); referenceFrame/queryFrame are +1..+3 / -1..-3 as show-coords recovers them. Defaults of promer: -l 6, -c 20, -g 30, -d .11, -b 60, -x 2, -m 8, extension and optimisation on. maxMatch = --maxmatch, uniqueInBoth = --mum (they conflict).")]
    public static PromerAlignmentsResult PromerAlignAssemblies(
        [Description("Assembly 1 sequences (reference).")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences (query).")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Minimum length of a single match in amino acids (promer -l; default 6; at least 2).")] int minMatch = 6,
        [Description("Minimum cluster length in amino acids (promer -c; default 20).")] int minCluster = 20,
        [Description("Maximum gap between adjacent matches of a cluster in amino acids (promer -g; default 30).")] int maxGap = 30,
        [Description("Diagonal difference separation factor (promer -d; default 0.11).")] double diagonalFactor = 0.11,
        [Description("Extension break length in amino acids (promer -b; 1..10000, default 60).")] int breakLength = 60,
        [Description("Alignment matrix: 1 BLOSUM45, 2 BLOSUM62 (default), 3 BLOSUM80 (promer -x; MUMmer's own BLOSUM80 table).")] int matrix = 2,
        [Description("Maximum bookend masking length in amino acids (promer -m; default 8).")] int maskLength = 8,
        [Description("Anchors unique in both the reference and the query frame (promer --mum) instead of the reference only (--mumreference, default).")] bool uniqueInBoth = false,
        [Description("All maximal exact matches regardless of uniqueness (promer --maxmatch); conflicts with uniqueInBoth.")] bool maxMatch = false,
        [Description("Extend alignments off the clusters (false = promer --noextend).")] bool extend = true,
        [Description("Optimise alignment ends (false = promer --nooptimize).")] bool optimize = true,
        [Description("Reference path written on line 1 of the delta text (default reference.fa).")] string referencePath = "reference.fa",
        [Description("Query path written on line 1 of the delta text (default query.fa).")] string queryPath = "query.fa")
    {
        ArgumentNullException.ThrowIfNull(assembly1);
        ArgumentNullException.ThrowIfNull(assembly2);
        var opts = PromerOptionsOf(minMatch, minCluster, maxGap, diagonalFactor, breakLength, matrix, maskLength, uniqueInBoth, maxMatch, extend, optimize);
        var items = SourceGa.PromerAlign(assembly1.Select(s => (s.Id, s.Sequence)).ToList(), assembly2.Select(s => (s.Id, s.Sequence)).ToList(), opts);
        return new(items, SourceGa.FormatPromerDelta(items, referencePath, queryPath));
    }

    [McpServerTool(Name = "promer_clusters_assemblies", Title = "Assembly — promer match clusters (mgaps in amino-acid space, .cluster file)", ReadOnly = true)]
    [Description("The cluster half of MUMmer 4 promer (promer --nodelta, postpro -d): the mgaps clusters of protein matches between the six-frame translations of assembly 2 (query) and assembly 1 (reference), split per reference record and frame pair and sorted by first reference start, as the .cluster file lists them. Items give the amino-acid matches (1-based starts in the frame translation); clusterText is the .cluster file text (DNA starts, lengths x 3, gaps). Frames are +1..+3 / -1..-3. Same options and defaults as promer_align_assemblies.")]
    public static PromerClustersResult PromerClustersAssemblies(
        [Description("Assembly 1 sequences (reference).")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences (query).")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Minimum length of a single match in amino acids (promer -l; default 6; at least 2).")] int minMatch = 6,
        [Description("Minimum cluster length in amino acids (promer -c; default 20).")] int minCluster = 20,
        [Description("Maximum gap between adjacent matches of a cluster in amino acids (promer -g; default 30).")] int maxGap = 30,
        [Description("Diagonal difference separation factor (promer -d; default 0.11).")] double diagonalFactor = 0.11,
        [Description("Maximum bookend masking length in amino acids (promer -m; default 8).")] int maskLength = 8,
        [Description("Anchors unique in both the reference and the query frame (promer --mum).")] bool uniqueInBoth = false,
        [Description("All maximal exact matches regardless of uniqueness (promer --maxmatch); conflicts with uniqueInBoth.")] bool maxMatch = false,
        [Description("Reference path written on line 1 of the cluster text (default reference.fa).")] string referencePath = "reference.fa",
        [Description("Query path written on line 1 of the cluster text (default query.fa).")] string queryPath = "query.fa")
    {
        ArgumentNullException.ThrowIfNull(assembly1);
        ArgumentNullException.ThrowIfNull(assembly2);
        var opts = PromerOptionsOf(minMatch, minCluster, maxGap, diagonalFactor, 60, 2, maskLength, uniqueInBoth, maxMatch, true, true);
        var items = SourceGa.FindPromerClusters(assembly1.Select(s => (s.Id, s.Sequence)).ToList(), assembly2.Select(s => (s.Id, s.Sequence)).ToList(), opts);
        return new(items, SourceGa.FormatPromerClusters(items, referencePath, queryPath));
    }

    [McpServerTool(Name = "promer_anchors_assemblies", Title = "Assembly — promer protein match finder (mummer over six-frame translations)", ReadOnly = true)]
    [Description("The protein mummer run of MUMmer 4 promer: maximal exact matches of at least minMatch amino acids between the masked six-frame translation of assembly 1 (reference, all frames of all records concatenated; 1-based start in that text) and every frame of assembly 2 (query, frame 1..6, 4..6 = reverse strand; 1-based start in the masked frame). Match types: unique in the reference (--mumreference, default), unique in both (--mum) or all maximal matches (--maxmatch).")]
    public static PromerAnchorsResult PromerAnchorsAssemblies(
        [Description("Assembly 1 sequences (reference).")] IReadOnlyList<NamedSequence> assembly1,
        [Description("Assembly 2 sequences (query).")] IReadOnlyList<NamedSequence> assembly2,
        [Description("Minimum length of a single match in amino acids (promer -l; default 6; at least 2).")] int minMatch = 6,
        [Description("Maximum bookend masking length in amino acids (promer -m; default 8).")] int maskLength = 8,
        [Description("Anchors unique in both the reference and the query frame (promer --mum).")] bool uniqueInBoth = false,
        [Description("All maximal exact matches regardless of uniqueness (promer --maxmatch); conflicts with uniqueInBoth.")] bool maxMatch = false)
    {
        ArgumentNullException.ThrowIfNull(assembly1);
        ArgumentNullException.ThrowIfNull(assembly2);
        var opts = PromerOptionsOf(minMatch, 20, 30, 0.11, 60, 2, maskLength, uniqueInBoth, maxMatch, true, true);
        return new(SourceGa.FindPromerAnchors(assembly1.Select(s => (s.Id, s.Sequence)).ToList(), assembly2.Select(s => (s.Id, s.Sequence)).ToList(), opts));
    }

    [McpServerTool(Name = "promer_prepro", Title = "Assembly — promer prepro (six-frame translation and bookend masking)", ReadOnly = true)]
    [Description("Stage 1 of MUMmer 4 promer (prepro -r / -q): every record translated in all six frames (translate.cc esttrans algorithm, IUPAC-aware codon table) and masked: a terminator (X for the reference, O for a query) is appended, in a query every X becomes O, every stop becomes J and a stretch of at most maskLength residues between two stops is overwritten by the mask character. A reference gets one header '>allcontigs <fileName>' and all frames concatenated; a query gets a '>id.frame' record per frame; sequence lines hold 60 characters.")]
    public static PromerPreproResult PromerPrepro(
        [Description("Sequences (id, DNA).")] IReadOnlyList<NamedSequence> sequences,
        [Description("true = reference mode (prepro -r), false = query mode (prepro -q).")] bool isReference = true,
        [Description("Maximum bookend masking length in amino acids (promer -m; default 8).")] int maskLength = 8,
        [Description("File name written in the reference header (default reference).")] string fileName = "reference")
    {
        ArgumentNullException.ThrowIfNull(sequences);
        if (maskLength < 0)
            throw new ArgumentException("Mask length must be non-negative", nameof(maskLength));
        return new(SourceGa.FormatPromerPrepro(sequences.Select(s => (s.Id, s.Sequence)).ToList(), isReference, maskLength, fileName ?? "reference"));
    }

    // ===== R7-WP3: MUMmer show-coords / show-aligns =====

    [McpServerTool(Name = "show_coords", Title = "Assembly — show-coords of a nucmer/promer delta file", ReadOnly = true)]
    [Description("MUMmer 4.0.1 show-coords of a delta file text (the output of nucmer_align_assemblies / promer_align_assemblies through format_delta / the delta field): the human-readable coordinate list with [S1] [E1] | [S2] [E2] | [LEN 1] [LEN 2] | [% IDY] (promer: [% SIM] [% STP]) columns and, per switch, -b brief (merges overlapping alignments regardless of strand, no identity columns), -B btab, -c coverage, -d frame columns (always for promer), -H no header, -I minimum identity, -k knock out PROmer alignments overlapping another frame by > 50 % (promer only), -l sequence lengths, -L minimum alignment length, -o overlap tags [IDENTITY] [CONTAINED] [CONTAINS] [BEGIN] [END], -q / -r sort by query / reference, -g / -G longest ascending subset (deprecated; ties use the glibc rand() with randomSeed), -T tab-delimited, -w overlap warnings. Identity is capped at 99.99 unless exactly 100, printed with %.2f. Promer rows show the delta (nucleotide) coordinates exactly as 4.0.1 does, because its translation to amino-acid positions is computed in locals only; aminoAcidCoordinates = true prints the amino-acid positions (extension). Returns the stdout text, the printed rows (frames +1..+3 / -1..-3, tags) and the stderr warnings of conflicting switches.")]
    public static ShowCoordsToolResult ShowCoords(
        [Description("Delta file text: 'refPath queryPath', 'NUCMER' or 'PROMER', then '>ref query lenR lenQ' records with alignments (sR eR sQ eQ errors simErrors nonAlphas, delta values, closing 0).")] string deltaText,
        [Description("-b: merge overlapping alignments regardless of match direction or frame; no identity information.")] bool brief = false,
        [Description("-B: btab output (other display switches ignored).")] bool btab = false,
        [Description("-c: coverage columns.")] bool coverage = false,
        [Description("-d: frame columns (promer always).")] bool direction = false,
        [Description("-H: omit the header.")] bool noHeader = false,
        [Description("-I: minimum percent identity to display, 0..100.")] double minIdentity = 0,
        [Description("-k: knock out overlapping alignments of another frame (promer only).")] bool knockout = false,
        [Description("-l: sequence length columns.")] bool sequenceLengths = false,
        [Description("-L: minimum alignment length on both sequences.")] long minLength = 0,
        [Description("-o: annotate maximal alignments (overlaps of reference and query ends).")] bool annotateOverlaps = false,
        [Description("-q: sort by query id and coordinates.")] bool sortByQuery = false,
        [Description("-r: sort by reference id and coordinates.")] bool sortByReference = false,
        [Description("-g: longest-ascending-subset filter (requires -r or -q, else -r is used).")] bool las = false,
        [Description("-G: weighted longest-ascending-subset filter (implies -g).")] bool weightedLas = false,
        [Description("-T: tab-delimited output.")] bool tabular = false,
        [Description("-w: overlap warnings (hidden option; ignored when annotateOverlaps).")] bool showWarnings = false,
        [Description("Date text of the btab lines (MUMmer prints today as '%b %d %Y'); default today.")] string? btabDate = null,
        [Description("Seed of the C rand() that breaks ties of -g / -G (default 1).")] uint randomSeed = 1,
        [Description("Print promer coordinates in amino acids ((s+2)/3, e/3 of the forward-strand coordinates); not what 4.0.1 prints.")] bool aminoAcidCoordinates = false)
    {
        if (string.IsNullOrWhiteSpace(deltaText))
            throw new ArgumentException("Delta text cannot be empty", nameof(deltaText));
        SourceGa.ShowCoordsResult r;
        try
        {
            r = SourceGa.ShowCoords(deltaText, new SourceGa.ShowCoordsOptions
            {
                Brief = brief, Btab = btab, Coverage = coverage, Direction = direction, NoHeader = noHeader, MinIdentity = minIdentity, Knockout = knockout,
                SequenceLengths = sequenceLengths, MinLength = minLength, AnnotateOverlaps = annotateOverlaps, SortByQuery = sortByQuery,
                SortByReference = sortByReference, Las = las, WeightedLas = weightedLas, Tabular = tabular, ShowWarnings = showWarnings,
                BtabDate = btabDate, RandomSeed = randomSeed, AminoAcidCoordinates = aminoAcidCoordinates,
            });
        }
        catch (Exception e) when (e is FormatException or InvalidDataException)
        {
            throw new ArgumentException(e.Message, nameof(deltaText), e);
        }

        return new(r.Text, r.Rows.Select(x => new ShowCoordsRowItem(x.ReferenceStart, x.ReferenceEnd, x.QueryStart, x.QueryEnd, x.ReferenceSpan, x.QuerySpan,
            x.Identity, x.Similarity, x.Stop, x.ReferenceLength, x.QueryLength, x.ReferenceCoverage, x.QueryCoverage, x.ReferenceFrame, x.QueryFrame,
            x.Reference, x.Query, x.Tags)).ToList(), r.Warnings);
    }

    [McpServerTool(Name = "show_aligns", Title = "Assembly — show-aligns of a nucmer/promer delta file", ReadOnly = true)]
    [Description("MUMmer 4.0.1 show-aligns: the pairwise alignments of one (reference id, query id) record of a delta file as text. Each alignment prints '-- BEGIN alignment [ +1 sR - eR | +1 sQ - eQ ]' (frames +1..+3 / -1..-3), then blocks of the reference line, the query line and the mark line under them with a position prefix and position markers every markerWidth columns. Nucmer: '^' marks a mismatch or an indel ('.' is the gap symbol); promer: the amino acid of the frame is repeated where both agree, '+' marks a similar pair (matrix score > 0 in BLOSUM45/62/80 by matrixType), amino-acid sequences are the six-frame translation (esttrans table). Sequences are lower-cased FASTA records (id = header up to the first space or tab). screenWidth defaults to 60 (non-terminal stdout), must exceed 12; sortByReference / sortByQuery order the alignments by the delta start coordinate; colorize emits ANSI colours for nucleotide bases.")]
    public static ShowAlignsToolResult ShowAligns(
        [Description("Delta file text (NUCMER or PROMER).")] string deltaText,
        [Description("Reference sequence id of the delta record.")] string referenceId,
        [Description("Query sequence id of the delta record.")] string queryId,
        [Description("Reference sequences (id, DNA).")] IReadOnlyList<NamedSequence> reference,
        [Description("Query sequences (id, DNA).")] IReadOnlyList<NamedSequence> query,
        [Description("-q: sort alignments by the query start coordinate.")] bool sortByQuery = false,
        [Description("-r: sort alignments by the reference start coordinate.")] bool sortByReference = false,
        [Description("-w: screen width (> 12; default 60).")] int? screenWidth = null,
        [Description("-m: space between markers (default 10, 0 disables).")] int markerWidth = 10,
        [Description("-c: colour bases with ANSI escape codes.")] bool colorize = false,
        [Description("-x: scoring matrix of the promer similarity marks: 1 BLOSUM45, 2 BLOSUM62 (default), 3 BLOSUM80.")] int matrixType = 2,
        [Description("Print the layout of the MUMmer 3.23 binary: 11-character id column, no position markers, an extra blank line before the END line, screen width must exceed 11 (default false = 4.0.1).")] bool mummer323Layout = false)
    {
        if (string.IsNullOrWhiteSpace(deltaText))
            throw new ArgumentException("Delta text cannot be empty", nameof(deltaText));
        if (reference is null)
            throw new ArgumentException("Reference cannot be null", nameof(reference));
        if (query is null)
            throw new ArgumentException("Query cannot be null", nameof(query));
        try
        {
            var r = SourceGa.ShowAligns(deltaText, referenceId, queryId, reference.Select(s => (s.Id, s.Sequence)).ToList(), query.Select(s => (s.Id, s.Sequence)).ToList(),
                new SourceGa.ShowAlignsOptions
                {
                    SortByQuery = sortByQuery, SortByReference = sortByReference, ScreenWidth = screenWidth, MarkerWidth = markerWidth, Colorize = colorize, MatrixType = matrixType, Mummer323Layout = mummer323Layout,
                });
            return new(r.Text, r.Warnings);
        }
        catch (Exception e) when (e is FormatException or InvalidDataException)
        {
            throw new ArgumentException(e.Message, nameof(deltaText), e);
        }
    }

    // ===== R20b: MUMmer show-tiling =====

    [McpServerTool(Name = "show_tiling", Title = "Assembly — show-tiling of a nucmer/promer delta file", ReadOnly = true)]
    [Description("MUMmer show-tiling: predicts the tiling path of the query contigs of a delta file on the reference sequences. The alignments of a contig are clustered per reference and strand (longest consistent subset, -g maximum gap), the reference with the best clustered coverage and identity wins when it passes -v (minimum coverage: nucmer sum of the alignments, promer extent of the syntenic region), -V (coverage difference to the runner-up) and -i (identity), the whole contig is projected on the reference (start = S1 - (Q1 - 1); the tile may overhang the reference ends) and overlapping tiles are resolved into one path (-c circular reference allows tiles that span the origin). Output columns: start in ref, end in ref, gap to the next tile, contig length, coverage, identity, orientation, id; printAlignments (-a) lists the tiled alignment regions, xml (-x) the contig-link XML. Also returned: the TIGR contig list (-t), the unusable contigs' alignments (-u) and, when query sequences are given, the 60-column pseudo molecule (-p). Defaults (nucmer / promer): -g 1000 / -1, -i 90 / 55, -v 95 / 50, -V 10 / 30, -l 1. The implementation is a port of show-tiling.cc (v4.0.1 text) fitted to the MUMmer 3.23 binary on 9,620 real runs; -R places repeats with the glibc rand() seeded by randomSeed (the binary seeds with the time).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ShowTiling.cs#L394](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ShowTiling.cs#L394)
- Algorithm: [Assembly Comparison](../../../algorithms/Assembly/Assembly_Comparison.md) section 6.9

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `deltaText` | string | Yes | Delta file text (NUCMER or PROMER): 'refPath queryPath', the data type, then '>ref query lenR lenQ' records. |
| `query` | array | No | Query contigs (id, DNA) for the pseudo molecule (-p); omitted = no pseudo molecule. |
| `printAlignments` | boolean | No | -a: print the alignment regions of the tiled contigs instead of the tiling path. (default: false) |
| `circular` | boolean | No | -c: the references are circular; tiled contigs may span the origin. (default: false) |
| `xml` | boolean | No | -x: print the XML contig-linking information (lower priority than printAlignments). (default: false) |
| `maxGap` | integer | No | -g: maximum gap between clustered alignments, -1 = infinity (nucmer default 1000, promer -1). |
| `minIdentity` | number | No | -i: minimum percent identity to tile, 0..100 (nucmer 90, promer 55). |
| `minContigLength` | integer | No | -l: minimum contig length to report (>= -1; default 1). (default: 1) |
| `minCoverage` | number | No | -v: minimum contig coverage to tile, 0..100 (nucmer 95, promer 50). |
| `minCoverageDifference` | number | No | -V: minimum coverage difference between clusters, 0..100 (nucmer 10, promer 30). |
| `randomSeed` | integer | No | -R: place repetitive contigs in a random copy location with the glibc rand() seeded by this value (implies -V 0); omitted = deterministic. |
| `xmlDate` | string | No | DATE of the -x output (ctime layout 'Mon Dec 21 15:43:06 2026'); default now. |
| `commandLine` | string | No | PARAMETERS of the -x output (the argv of the binary); default reconstructed from the options. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The stdout of show-tiling: the tiling path (`>ref N bases`, then start, end, gap, length, coverage, identity, orientation, id per contig), the `-a` alignment lines or the `-x` XML. |
| `tiles` | array | The placed contigs in output order (reference, reference length, query, start, end, gap, length, coverage, identity, orientation). |
| `contigList` | string | The `-t` file: `##REF N LEN bases, 00000000 checksum.` and `#ID(offset) [] LEN bases, 00000000 checksum. {1 LEN} <START END>` lines. |
| `unusable` | string | The `-u` file: the alignment lines of the contigs that were not tiled (identity below `-i`, coverage below `-v`, ambiguous repeats). |
| `pseudoMolecule` | string or null | The `-p` file: `>pseudo_used_REF` and the 60-column pseudo molecule; null when no query sequences were given. |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (empty or malformed delta text, a percentage outside [0, 100], a size below -1, malformed xmlDate, a tiled contig missing from the query sequences) |

## Example

A delta of four contigs of a 1930-bp reference (real `nucmer` 3.23 output); `qchim` has two alignments (a chimeric contig) and is placed by its larger one:

```
>r0 1930 bases
1	865	-340	865	100.00	98.84	+	q0
526	1025	101	500	100.00	100.00	+	qchim
1127	1460	-90	334	100.00	98.51	+	q2
1371	1930	0	560	100.00	100.00	+	q3
```

Identical to the output of the MUMmer 3.23 `show-tiling` on the same delta (the frozen real runs are replayed by `GenomeAssemblyAnalyzer_PromerToolsReal_R19c_Tests`: 9620 + 15540 runs).

## References

- [GenomeAssemblyAnalyzer.ShowTiling](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ShowTiling.cs#L394)
- Sources: mummer4 v4.0.1 `src/tigr/show-tiling.cc`, `src/tigr/delta.cc` (text only, nothing built or run); behaviour verified against the apt MUMmer 3.23 `show-tiling`; oracles `tools/review/oracles/B10/mummer_r19c_real_oracle.py`, `mummer_r20b_random_oracle.py`.
