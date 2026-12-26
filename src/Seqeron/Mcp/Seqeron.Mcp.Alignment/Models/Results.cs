namespace Seqeron.Mcp.Alignment.Tools;

// ================================
// SequenceAligner DTOs
// ================================

/// <summary>Pairwise alignment result.</summary>
public record AlignmentResultDto(
    string AlignedSequence1,
    string AlignedSequence2,
    int Score,
    string AlignmentType,
    int StartPosition1,
    int StartPosition2,
    int EndPosition1,
    int EndPosition2);

/// <summary>Alignment summary statistics.</summary>
public record AlignmentStatisticsDto(
    int Matches,
    int Mismatches,
    int Gaps,
    int AlignmentLength,
    double Identity,
    double Similarity,
    double GapPercent);

/// <summary>BLAST-style formatted alignment text.</summary>
public record FormatAlignmentResult(string Formatted);

/// <summary>Multiple sequence alignment result.</summary>
public record MultipleAlignmentResultDto(
    string[] AlignedSequences,
    string Consensus,
    int TotalScore);

// ================================
// ApproximateMatcher DTOs
// ================================

/// <summary>Single approximate match record.</summary>
public record ApproximateMatchDto(
    int Position,
    string MatchedSequence,
    int Distance,
    int[] MismatchPositions,
    string MismatchType);

/// <summary>Container for approximate match collections.</summary>
public record ApproximateMatchListResult(ApproximateMatchDto[] Items);

/// <summary>Best (minimum distance) approximate match, or null.</summary>
public record FindBestMatchResult(ApproximateMatchDto? Match);

/// <summary>One Sellers end position with the minimum edit distance of a substring ending there.</summary>
public record EditEndPositionItem(int EndPosition, int Distance);

/// <summary>Container for Sellers end positions (increasing end position).</summary>
public record EditEndPositionsResult(EditEndPositionItem[] Items);

/// <summary>Unit-cost (Levenshtein) alignment path in edlib's convention.</summary>
public record EditAlignmentDto(
    int Distance,
    string Operations,
    string Cigar,
    string StandardCigar,
    string AlignedQuery,
    string AlignedTarget,
    int[] SubstitutionPositions,
    bool HasIndels);

/// <summary>Damerau–Levenshtein (unrestricted) or optimal string alignment distance.</summary>
public record DamerauDistanceResult(int Distance, string Variant);

/// <summary>One step of a Damerau edit script (kind: match, substitution, insertion, deletion, transposition).</summary>
public record DamerauOperationDto(string Kind, int SourcePosition, int SourceLength, int TargetPosition, int TargetLength, int Cost);

/// <summary>Transposition-aware (Lowrance–Wagner) edit script from sequence1 to sequence2.</summary>
public record DamerauAlignmentDto(int Distance, string Variant, string Script, int TranspositionCount, DamerauOperationDto[] Operations);

/// <summary>Frequent k-mer item.</summary>
public record FrequentKmerItem(string Kmer, int Count);

/// <summary>Container for frequent k-mer results.</summary>
public record FrequentKmersResult(FrequentKmerItem[] Items);

// ================================
// SequenceAssembler DTOs
// ================================

/// <summary>Genome assembly result with N50 and totals.</summary>
public record AssemblyResultDto(
    string[] Contigs,
    int TotalReads,
    int AssembledReads,
    double N50,
    int LongestContig,
    long TotalLength);

/// <summary>A paired library of the SPAdes tools (<c>--pe1-ins</c>, <c>--pe1-fr</c>): insert size, deviation, orientation (fr, rf, ff, rr), explicit mate indices (flat [mate1, mate2, ...]; omitted = consecutive mates of the reads)
/// and the library type: <c>paired-end</c> (default) or <c>hq-mate-pairs</c> (<c>--hqmp1-*</c>: raw unfiltered paired index, mate-pair scaffolding in PathExtend) or
/// <c>mate-pairs</c> (<c>--mp1-*</c>), or <c>single</c> (<c>--s1</c>, <c>--s2</c>, ...: <c>ReadIndices</c> lists the unpaired reads of this library of its own; the other fields are ignored; paired libraries then need <c>ReadIndices</c>).
/// <c>SeparateSingleReads</c>: the reads of no library are a library of their own (<c>--s1</c>) instead of the single reads of this paired-end library (<c>-s</c>).</summary>
public record SpadesLibraryInput(double InsertSize = 0.0, double InsertSizeDeviation = 0.0, string Orientation = "fr", int[]? ReadIndices = null, string Type = "paired-end", bool SeparateSingleReads = false);

/// <summary>An edge of the final SPAdes graph (both strands are listed, <c>Conjugate</c> is the id of the reverse-complement edge, <c>Length</c> in k-mers).</summary>
public record SpadesGraphEdgeDto(int Id, int Conjugate, string Sequence, int Length, double Coverage);

/// <summary>Insert size estimate of a library (<c>final.lib_data</c>): the cropped histogram is given as parallel arrays (insert size, number of pairs).</summary>
public record SpadesInsertSizeDto(
    double Mean, double Deviation, double Median, double MedianAbsoluteDeviation, double LeftQuantile, double RightQuantile,
    int[] DistributionInsertSizes, long[] DistributionCounts);

/// <summary>A raw paired-info point between two edges of the final graph.</summary>
public record SpadesRawPairedPointDto(int First, int Second, int Distance, double Weight);

/// <summary>PairInfoCount result of one library.</summary>
public record SpadesLibraryPairInfoDto(
    int Library, bool Usable, SpadesInsertSizeDto? InsertSize, long TotalPairs, long MappedPairs, long NegativePairs, long DistinctEdgePairs,
    SpadesRawPairedPointDto[] RawIndex);

/// <summary>SPAdes PairInfoCount: the assembly graph's contigs and edges plus the insert size estimate and raw paired index of every library.</summary>
public record SpadesPairInfoResultDto(
    AssemblyResultDto Assembly, SpadesGraphEdgeDto[] Edges, int MinEdgeLengthForEstimation, SpadesLibraryPairInfoDto[] Libraries)
{
    /// <summary>The contig and long-read libraries as paths on the final graph; null without such a library.</summary>
    public SpadesContigLibraryPathsDto[]? ContigLibraries { get; init; }
}

/// <summary>A contig or long-read library of <c>spades.py</c>: the sequences and the kind (<c>trusted-contigs</c> default, <c>untrusted-contigs</c>, <c>pacbio</c>, <c>nanopore</c>, <c>sanger</c>).</summary>
public record SpadesContigLibraryInput(string[] Contigs, string? Type = "trusted-contigs");

/// <summary>A contig mapped on the final graph: edge ids, the gap before each edge (0 for adjacent edges) and the filling sequence of a gap (<c>Gap::gap_seq</c>) or null.</summary>
public record SpadesContigPathDto(int[] Edges, int[] Gaps, string?[] GapSequences)
{
    /// <summary>Weight of the path: 1 for a trusted contig path, otherwise the number of alignments with these edges.</summary>
    public long Weight { get; init; } = 1;
}

/// <summary>The paths of one contig library (library index = after the paired libraries).</summary>
public record SpadesContigLibraryPathsDto(int Library, string Type, SpadesContigPathDto[] Paths);

/// <summary>A point of a clustered paired-info index (<c>omnigraph::de::Point</c>): distance between the starts of the two edges, weight, variance.</summary>
public record SpadesClusteredPointDto(int First, int Second, double Distance, double Weight, double Variance);

/// <summary>"Paired info stats: missing = M; contradictional = C" of one <c>PairInfoImprover</c> pass.</summary>
public record SpadesImproverStatsDto(int Missing, int Contradictional);

/// <summary>DistanceEstimation result of one library: clustered index (after filter, refine and improver), scaffolding index, the spades.log "library index size" counters.</summary>
public record SpadesLibraryDistancesDto(
    int Library, SpadesClusteredPointDto[] Clustered, SpadesClusteredPointDto[] Scaffolding,
    int ClusteredIndexSizeBeforeFilter, int ClusteredIndexSizeAfterFilter, int ScaffoldingIndexSizeBeforeFilter, int ScaffoldingIndexSizeAfterFilter,
    SpadesImproverStatsDto[] ImproverStats, int ClusteredIndexSize);

/// <summary>SPAdes DistanceEstimation: the PairInfoCount result and the clustered / scaffolding indices of every usable library.</summary>
public record SpadesDistanceEstimationResultDto(SpadesPairInfoResultDto PairInfo, SpadesLibraryDistancesDto[] Libraries);

/// <summary>A path of the PathExtend result: edge ids, gap before each edge, scaffold sequence, mean coverage.</summary>
public record SpadesPathExtendPathDto(int[] Edges, int[] Gaps, string Sequence, double Coverage)
{
    /// <summary>mode plasmid: the connected component of the path (0 = the largest); omitted otherwise.</summary>
    [System.Text.Json.Serialization.JsonIgnore(Condition = System.Text.Json.Serialization.JsonIgnoreCondition.WhenWritingNull)]
    public int? ComponentId { get; init; }

    /// <summary>mode plasmid: the SPAdes contig / scaffold header; omitted otherwise.</summary>
    [System.Text.Json.Serialization.JsonIgnore(Condition = System.Text.Json.Serialization.JsonIgnoreCondition.WhenWritingNull)]
    public string? Name { get; init; }
}

/// <summary>SPAdes RepeatResolution (PathExtend): the graph edges, the scaffolds (scaffolds.fasta) and the contigs (contigs.fasta = scaffolds broken at gaps);
/// with the scaffold graph switched on, the text of <c>scaffold_graph.data</c> and <c>scaffold_graph_single.dot</c>.</summary>
public record SpadesPathExtendResultDto(SpadesGraphEdgeDto[] Edges, SpadesPathExtendPathDto[] Scaffolds, SpadesPathExtendPathDto[] Contigs, SpadesUniqueEdgeStorageDto[]? UniqueEdgeStorages = null, string? ScaffoldGraphData = null, string? ScaffoldGraphDot = null)
{
    /// <summary>mode plasmid: the chromosome coverage found by the chromosome-removal stage (0 = no edge longer than 1000); omitted otherwise.</summary>
    [System.Text.Json.Serialization.JsonIgnore(Condition = System.Text.Json.Serialization.JsonIgnoreCondition.WhenWritingNull)]
    public double? ChromosomeCoverage { get; init; }
}

/// <summary>A unique-edge storage of the mate-pair stage of PathExtend: the length cutoff and the unique edges (ids of <see cref="SpadesGraphEdgeDto"/>, both strands).</summary>
public record SpadesUniqueEdgeStorageDto(int MinLength, int[] Edges);

/// <summary>SPAdes k-mer coverage model fit (GenomicInfo: ec_bound, estimated_mean, trusted_bound) with the histogram it was fitted on.</summary>
public record SpadesCoverageFitDto(
    bool Fitted,
    bool Converged,
    double EcBound,
    double TrustedBound,
    double EstimatedMean,
    int LowThreshold,
    long GenomeSize,
    double MeanCoverage,
    double SdCoverage,
    long[] Histogram);

/// <summary>BayesHammer read-correction result (SPAdes hammer): corrected pairs, single reads (surviving mates of dropped partners first), pair indices and the counters of the last iteration.</summary>
public record BayesHammerResultDto(
    string[] LeftReads,
    string[] RightReads,
    string[] SingleReads,
    int[] PairIndices,
    int IndexedKmers,
    int SolidKmers,
    int NonReadCenters,
    int ExpansionIterations,
    long ChangedReads,
    long ChangedNucleotides,
    long UncorrectedNucleotides,
    long TotalNucleotides,
    int Iterations,
    BayesHammerLibraryResultDto[]? Libraries = null,
    BayesHammerFastqDto? Fastq = null);

/// <summary>One input library of correct_reads_bayes_hammer: paired mate arrays (same order) and/or unpaired reads, each with optional Phred quality strings.</summary>
public record BayesHammerLibraryInput(
    string[]? LeftReads = null, string?[]? LeftQualities = null, string[]? RightReads = null, string?[]? RightQualities = null,
    string[]? SingleReads = null, string?[]? SingleQualities = null);

/// <summary>Corrected reads of one input library (same order as the input libraries).</summary>
public record BayesHammerLibraryResultDto(string[] LeftReads, string[] RightReads, string[] SingleReads, int[] PairIndices, BayesHammerFastqDto? Fastq = null);

/// <summary>The corrected FASTQ records as spades-hammer writes them: N-padded reads with their quality lines.</summary>
public record BayesHammerFastqDto(string[] LeftReads, string[] LeftQualities, string[] RightReads, string[] RightQualities, string[] SingleReads, string[] SingleQualities);

/// <summary>String-graph assembly result: contigs, statistics and the sizes of the pipeline stages. With layout "sga" the contigs are in <c>-contigs.fa</c> order on the SGA strand, <c>ContigIds</c> are the <c>contig-N</c> names and <c>VariantsFasta</c> is <c>-variants.fa</c>; "compact-unitig" leaves them null.</summary>
public record StringGraphResultDto(
    string[] Contigs,
    int TotalReads,
    int AssembledReads,
    double N50,
    int LongestContig,
    long TotalLength,
    int ContainedReads,
    int OverlapEdges,
    int EdgesAfterReduction,
    int TipReads,
    int Bubbles,
    int BubbleReads,
    int Unitigs,
    int ComplexBubbles = 0,
    int SmallRepeatEdges = 0,
    int SuperRepeatReads = 0,
    int DuplicateEdges = 0,
    string? InputStats = null,
    string? FinalStats = null,
    string? Layout = null,
    string[]? ContigIds = null,
    string? VariantsFasta = null);

/// <summary>A pair of read indices (identical or reverse-complement-identical reads).</summary>
public record ReadPairIndexDto(int Read, int Other);

/// <summary>SGA FM-index overlap step (<c>find_overlaps_fm_index</c>): overlaps, containment flags, identical read pairs.</summary>
public record FmOverlapResultDto(
    OverlapDto[] Overlaps, bool[] IsSubstring, ReadPairIndexDto[] Identical, bool[] ContainedReads, int[] SearchAborted);

/// <summary>SGA <c>SGGraphStatsVisitor</c> statistics (<c>string_graph_stats</c>); <c>Summary</c> is SGA's printf line.</summary>
public record StringGraphStatsDto(
    int Vertices, int Edges, int Islands, int Tips, int Monobranch, int Dibranch, int Simple, long SumEdgeLength, string Summary);

/// <summary>One scaffolding level of <c>assemble_idba_ud</c> (<c>scaffold.fa</c>, <c>scaffold-level-N.fa</c>): the scaffolds, the library's insert-size estimate (null mean/sd when the library was rejected) and the live edges.</summary>
public record IdbaScaffoldLevelDto(string[] Scaffolds, double? LibraryMean, double? LibraryStdDev, int Edges);

/// <summary><c>assemble_idba_ud</c> result: <c>contig.fa</c> and, with <c>scaffold</c>, every scaffold level (<c>FinalScaffolds</c> = the last level).</summary>
public record IdbaUdResultDto(AssemblyResultDto Assembly, IdbaScaffoldLevelDto[] ScaffoldLevels, string[] FinalScaffolds);

/// <summary>An ASQG vertex (<c>VT</c> record) for <c>process_sga_string_graph</c>.</summary>
public record SgaVertexInputDto(string Id, string Sequence, bool SubstringContained = false);

/// <summary>An ASQG overlap (<c>ED</c> record): match interval (inclusive) and read length of both reads, orientation, differences.</summary>
public record SgaOverlapInputDto(
    string Id1, string Id2, int Start1, int End1, int Length1, int Start2, int End2, int Length2, bool IsReverse, int NumDiffs = -1);

/// <summary>An edge of a processed SGA string graph, as seen from its start vertex.</summary>
public record SgaEdgeDto(string To, bool Antisense, bool ReverseComplement, int MatchStart, int MatchEnd, int SeqLength);

/// <summary>A vertex of a processed SGA string graph with its adjacency list.</summary>
public record SgaVertexDto(string Id, bool Contained, SgaEdgeDto[] Edges, string Sequence = "", int Coverage = 1);

/// <summary><c>process_sga_string_graph</c> result.</summary>
public record SgaGraphResultDto(
    SgaVertexDto[] Vertices, bool HasContainment, int ContainRounds, int IdenticalRemoved, int ContainedRemoved, int DuplicateEdgesRemoved,
    int SimpleBubblesRemoved = 0, int ComplexBubblesRemoved = 0, string VariantsFasta = "");

/// <summary><c>sga_filter_reads</c> input read.</summary>
public record SgaFilterReadInputDto(string Id, string Sequence);

/// <summary><c>sga_filter_reads</c> verdict of one read (<c>failure</c>: none, kmer, duplicate, homopolymer or lowComplexity).</summary>
public record SgaFilterReadDto(string Id, int Rank, bool Passed, string Failure);

/// <summary><c>sga_filter_reads</c> result: the verdicts, the counts of <c>QCPostProcess</c> and the two FASTA outputs of <c>sga filter</c>.</summary>
public record SgaFilterResultDto(
    SgaFilterReadDto[] Reads, int Kept, int Discarded, int FailedKmer, int FailedDuplicate, int FailedHomopolymer, int FailedLowComplexity, string PassFasta, string DiscardFasta);

/// <summary><c>process_sga_asqg</c> result: the processed graph, its ASQG text (<c>Bigraph::writeASQG</c>) and the loader warnings.</summary>
public record SgaAsqgRunDto(SgaGraphResultDto Graph, string Asqg, string[] Warnings);

/// <summary>A contig of <c>assemble_sga_asqg</c> (a vertex of the final graph, in <c>-contigs.fa</c> order).</summary>
public record SgaContigDto(string Id, string Sequence, int Coverage);

/// <summary><c>assemble_sga_asqg</c> result: the contigs in the order of <c>-contigs.fa</c>, that file's text, the <c>-variants.fa</c> text, the final graph's ASQG text and the loader warnings.</summary>
public record SgaAssembleDto(SgaContigDto[] Contigs, string ContigsFasta, string VariantsFasta, string GraphAsqg, string[] Warnings);

/// <summary>Pairwise read overlap.</summary>
public record OverlapDto(
    int ReadIndex1,
    int ReadIndex2,
    int OverlapLength,
    int Position1,
    int Position2);

/// <summary>Container for overlap collections.</summary>
public record OverlapListResult(OverlapDto[] Items);

/// <summary>Suffix-prefix overlap descriptor.</summary>
public record FindOverlapInfo(int Length, int Position1, int Position2);

/// <summary>find_overlap result wrapper (null if no qualifying overlap).</summary>
public record FindOverlapResult(FindOverlapInfo? Overlap);

/// <summary>Sequence identity ratio in [0,1].</summary>
public record IdentityResult(double Identity);

/// <summary>Merged contig result.</summary>
public record MergedContigResult(string Merged);

/// <summary>Scaffold strings result.</summary>
public record ScaffoldsResult(string[] Scaffolds);

/// <summary>Gap-size estimate (GapEst maximum likelihood, Sahlin et al. 2012) with the naive truncation-ignoring estimate.</summary>
public record GapEstimateResult(double Gap, double NaiveGap, int Observations, bool UsedMaximumLikelihood, double? StdDevGivenGap = null);

public record InsertSizeResult(
    double Mean, double StdDev, double Skewness, double UnadjustedMean, double UnadjustedStdDev, double UnadjustedSkewness,
    double Median, double Mode, bool LogNormal, double LogNormalMu, double LogNormalSigma, int Observations, int Retained);

/// <summary>Mate-edge: estimated distance, its standard deviation and the supporting mate-pair weight.</summary>
public record MateEdgeDto(double Length, double StdDev, int Weight = 1);

/// <summary>Bundled mate-edges (Huson et al. 2002 §2.2), in the order the bundles are formed.</summary>
public record MateEdgeBundlesResult(MateEdgeDto[] Bundles);

/// <summary>A gapped suffix/prefix overlap (affine-gap overlap alignment; ABySS <c>alignOverlap</c>).</summary>
public record GappedOverlapDto(
    int ReadIndex1, int ReadIndex2, int Position1, int Length1, int Length2,
    int Columns, int Matches, double Score, double Identity, string AlignedRead1, string AlignedRead2);

/// <summary>Result of <c>find_overlap_gapped</c>: the overlap, or null when none qualifies.</summary>
public record FindOverlapGappedResult(GappedOverlapDto? Overlap);

/// <summary>All gapped overlaps between read pairs, read i ascending then read j ascending.</summary>
public record GappedOverlapListResult(GappedOverlapDto[] Overlaps);

/// <summary>Both mates of a read pair aligned to contigs (0-based leftmost start on the contig's forward strand).</summary>
public record ReadPairPlacementDto(
    int Contig1, int Start1, int Length1, bool Reverse1,
    int Contig2, int Start2, int Length2, bool Reverse2,
    string? Read1 = null, string? Read2 = null);

/// <summary>One read pair (mate 1, mate 2) as sequenced.</summary>
public record ReadPairDto(string Read1, string Read2);

/// <summary>One read file of a <c>velveth</c> command line (R16-WP15, F1483): the file (base64; gzip content is detected), its format flag (fasta, fastq, raw, raw.gz, auto), the category flag in force (0 = -short, 1 = -shortPaired) and the right mate file of <c>-separate</c> (omitted = <c>-interleaved</c>).</summary>
public record VelvetReadFileDto(string ContentBase64, string? Format = null, int Category = 0, string? MateBase64 = null);

/// <summary>SSPACE-style scaffolding links built from read pairs; feed them to <c>scaffold_contigs</c>.</summary>
public record ScaffoldLinksResult(ContigLinkInput[] Links);

/// <summary>Contigs after Velvet Pebble read-pair repeat resolution (strand-canonical, longest first).</summary>
/// <summary>One hash length of the multi-k driver (<c>velveth DIR m,M,s</c>): the contigs velvetg gives on <c>DIR_k</c>.</summary>
public record RepeatResolutionHashLength(int K, string[] Contigs, int ContigCount, int LongestContig, long TotalLength);

/// <summary>Repeat-resolution contigs; <paramref name="HashLengths"/> is set only by the multi-k driver (then the other members describe the last hash length).</summary>
public record RepeatResolutionResult(string[] Contigs, int ContigCount, int LongestContig, long TotalLength, RepeatResolutionHashLength[]? HashLengths = null, VelvetRunReportDto? Report = null)
{
    /// <summary>The files of <c>velveth -create_binary</c> (with createBinary).</summary>
    public VelvetBinaryFilesDto? BinarySequences { get; init; }
}

/// <summary><c>CnyUnifiedSeq</c> (base64) and <c>CnyUnifiedSeq.names</c>.</summary>
public record VelvetBinaryFilesDto(string CnyUnifiedSeqBase64, string Names);

/// <summary>The export-only outputs of velvetg (<c>-exportFiltered yes</c>, <c>-unused_reads yes</c>) of a Velvet node-graph run (F1192): the sequences of the nodes removed by the low- and high-coverage cut-offs and the read usage (1-based read ids in Velvet's order: references, short reads, long reads).</summary>
public record VelvetRunReportDto(int ReadCount, int UsedReadCount, int[] UnusedReadIds, string[] LowCoverageContigs, string[] HighCoverageContigs,
    string? StatsText = null, string? LastGraphText = null, string? Graph2Text = null, string? AmosText = null, string? AlignmentsText = null);

/// <summary>Per-base coverage depth array.</summary>
public record CoverageResult(int[] Coverage);

/// <summary>Consensus sequence result.</summary>
public record ConsensusResult(string Consensus);

/// <summary>Quality-trimmed reads result.</summary>
public record TrimmedReadsResult(string[] Trimmed, string[] Qualities, int PhredOffset);

/// <summary>Error-corrected reads result.</summary>
public record CorrectedReadsResult(string[] Corrected);

/// <summary>One read returned by Quake q-mer correction.</summary>
public record QuakeReadResult(int Index, string Sequence, string Quality, string Status);

/// <summary>Quake q-mer error-correction result.</summary>
public record QuakeCorrectionResult(QuakeReadResult[] Reads, double Cutoff, int TrustedKmers, double[]? AtCutoffs = null);

/// <summary>One canonical q-mer and its quality-weighted count.</summary>
public record QmerCountItem(string Kmer, double Count);

/// <summary>Quake q-mer counts (canonical k-mer, weighted count), ordered by k-mer.</summary>
public record QmerCountsResult(QmerCountItem[] Items, int Distinct);

/// <summary>Fitted Quake coverage model (cov_model_qmer.r) and the trusted / untrusted cut-off.</summary>
public record QuakeCutoffResult(
    double Cutoff, double ZetaP, double ErrorProbability, double ErrorShape, double ErrorScale,
    double Mean, double Variance, double NegativeLogLikelihood, double[]? AtCutoffs = null);

/// <summary>Half-open interval [Start, Stop) of the bases kept by the cutadapt quality trim ((0, 0) when nothing survives).</summary>
public record QualityTrimIndexResult(int Start, int Stop);

/// <summary>Cut index of a single-end trimmer (<c>nextseq_trim_index</c>, <c>poly_a_trim_index</c>).</summary>
public record TrimIndexResult(int Index);

/// <summary>One adapter of <c>trim_adapters</c>: sequence, placement type and optional per-adapter overrides.</summary>
public record AdapterInput(string Sequence, string Type = "back", double? ErrorRate = null, int? MinOverlap = null, bool Rightmost = false,
    string? Name = null, bool? Indels = null, bool Anywhere = false);

/// <summary>FASTA text for the cutadapt <c>file:</c> notation of <c>trim_adapters</c>: <c>Path</c> is the name written after <c>file:</c>.</summary>
public record AdapterFileInput(string Path, string Content);

/// <summary>One adapter match (cutadapt SingleMatch): aligned read interval [ReadStart, ReadStop), adapter interval [AdapterStart, AdapterStop), score, errors.</summary>
public record AdapterMatchDto(int AdapterIndex, string Type, bool Removed5Prime, int ReadStart, int ReadStop, int AdapterStart, int AdapterStop, int Score, int Errors,
    AdapterMatchDto[]? Parts = null);

/// <summary>A read after adapter removal with the matches of the rounds that found an adapter.</summary>
public record AdapterTrimmedReadDto(string Sequence, AdapterMatchDto[] Matches, bool ReverseComplemented = false);

/// <summary>Result of <c>trim_adapters</c>: one entry per input read plus the number of reads with at least one match.</summary>
public record TrimAdaptersResult(AdapterTrimmedReadDto[] Reads, int ReadsWithAdapter, int ReverseComplementedReads = 0);

/// <summary>A node of a de Bruijn graph with its successors (out-adjacency list entry; repeated successors = multiedges).</summary>
public record DeBruijnNodeDto(string Node, string[] Successors);

/// <summary>Out-adjacency list of a de Bruijn graph.</summary>
public record DeBruijnGraphResult(DeBruijnNodeDto[] Graph);

/// <summary>Maximal non-branching paths, each a node list (first node = start, last = end).</summary>
public record NonBranchingPathsResult(string[][] Paths);

/// <summary>Musket k-mer multiplicity histogram (element m = number of k-mers occurring m times).</summary>
public record KmerHistogramResult(long[] Histogram);

/// <summary>Trusted k-mer cut-off (Musket valley estimate, >= 3).</summary>
public record KmerCutoffResult(int Cutoff);

/// <summary>Mate-edge length l(e) of one mate pair.</summary>
public record MateEdgeLengthResult(double Length);

/// <summary>Bowtie 2 MAPQ (0..42) and the minimum valid end-to-end score L,-0.6,-0.6 of the read length.</summary>
public record BowtieMapqResult(int Mapq, int MinScore);

/// <summary>Bowtie 2 minimum valid alignment score (<c>--score-min</c> evaluated at the read length, truncated toward zero).</summary>
public record BowtieMinScoreResult(int MinScore);

/// <summary>Primary alignment of one read (<c>align_read</c>); <c>Aligned = false</c> when no alignment reaches the minimum score.</summary>
public record AlignReadResult(
    bool Aligned, int Position, int ReferenceEnd, bool Reverse, string? Cigar, int Score, int? SecondBestScore, int Mapq, int Matches);

/// <summary>One SAM record of <c>align_read_multi</c> (Bowtie 2 2.5.2 field semantics: AS, XS, MAPQ, XM, XO, XG, NM, MD:Z, ZS).</summary>
public record ReportedAlignmentDto(
    int Position, int ReferenceEnd, bool Reverse, string Cigar, int Score, int? SecondBestScore, int Mapq, int Matches, bool IsPrimary, int SamFlag,
    int Mismatches, int GapOpens, int GapExtensions, int EditDistance, string MdZ, long ReadSeed, int ReferenceNs = 0);

/// <summary>All records Bowtie 2 reports for one read (<c>align_read_multi</c>); <c>Aligned = false</c> with an empty list when the read has no valid alignment.</summary>
public record AlignReadMultiResult(bool Aligned, ReportedAlignmentDto[] Alignments);

/// <summary>One mate of <c>align_read_pair</c>: alignment, XS (best unchosen score), pair MAPQ, SAM TLEN and FLAG.</summary>
public record AlignReadPairMateDto(
    int Position, int ReferenceEnd, bool Reverse, string Cigar, int Score, int? SecondBestScore, int Mapq, int TemplateLength, int SamFlag);

/// <summary>Result of <c>align_read_pair</c>: kind concordant / discordant / unpaired; <c>Aligned = false</c> when nothing aligns.</summary>
public record AlignReadPairResult(
    bool Aligned, string? Kind, AlignReadPairMateDto? Mate1, AlignReadPairMateDto? Mate2, int? PairScore, int? SecondBestPairScore, PairReportedAlignmentDto[]? Records = null);

/// <summary>One SAM record of a pair under <c>-k</c> / <c>-a</c> (<c>align_read_pair</c> <c>records</c>; Bowtie 2 2.5.2 semantics, see <c>SequenceAssembler.PairReportedAlignment</c>).</summary>
public record PairReportedAlignmentDto(
    int Mate, int Position, int ReferenceEnd, bool Reverse, string Cigar, int Score, int? SecondBestScore, int? MateScore, int Mapq, int TemplateLength, int SamFlag, int MatePosition,
    string Kind, bool IsPrimary, int Mismatches, int GapOpens, int GapExtensions, int EditDistance, string MdZ, int ReferenceNs, long ReadSeed);

/// <summary>Read pairs with both mates placed on the contigs (reference footprint, mate bases on the contig's forward strand).</summary>
public record ReadPairPlacementsResult(ReadPairPlacementDto[] Placements);

/// <summary>Dovetail edge of a string graph: a suffix of <c>From</c> overlaps a prefix of <c>To</c>; <c>Overhang</c> = bases of <c>To</c> beyond the overlap.</summary>
public record StringGraphEdgeDto(int From, int To, int Overhang, int Overlap);

/// <summary>String-graph edges.</summary>
public record StringGraphEdgesResult(StringGraphEdgeDto[] Edges);

/// <summary>Outcome of the SGA graph clean-up (<c>clean_string_graph</c>).</summary>
public record StringGraphCleanupDto(
    bool[] RemovedReads, StringGraphEdgeDto[] Edges, int SuperRepeatReads, int TipReads, int SmallRepeatEdges,
    int Bubbles, int ComplexBubbles, int BubbleReads, int DuplicateEdges = 0, string? InputStats = null, string? FinalStats = null);

/// <summary>BESST <c>stddev_given_d</c>.</summary>
public record GapObservationStdDevResult(double StdDev);

// ================================
// Input DTOs
// ================================

/// <summary>
/// Scaffolding link: Contig1 (reverse-complemented when Contig1Reversed) is followed by Contig2
/// (reverse-complemented when Contig2Reversed) after GapSize characters (negative = overlap);
/// Weight = number of supporting mate pairs (≥ 1); StdDev = standard deviation σ of the distance
/// estimate (0 = unknown: end-to-end joins only; σ &gt; 0 enables the interleaving merge and the happy/unhappy test).
/// </summary>
public record ContigLinkInput(
    int Contig1,
    int Contig2,
    int GapSize,
    bool Contig1Reversed = false,
    bool Contig2Reversed = false,
    int Weight = 1,
    double StdDev = 0);

/// <summary>Read with sequence and matching Phred+33 quality string.</summary>
public record QualityReadInput(string Sequence, string Quality);

public record FindAdapterMatchResult(AdapterMatchDto? Match);

/// <summary>A sequencing read for <c>trim_read_pairs</c>: name, bases and optional Phred+base quality characters (null = FASTA).</summary>
public record SequencingReadDto(string Name, string Sequence, string? Quality = null);

/// <summary>Read counts of <c>trim_read_pairs</c> (pairs for paired input), as the read_counts of cutadapt's JSON report.</summary>
public record TrimReadPairsCounts(int Input, int Output, int WithAdapter1, int WithAdapter2, int TooShort, int TooLong, int TooManyN,
    int TooManyExpectedErrors, int DiscardedTrimmed, int DiscardedUntrimmed, int TooHighAverageErrorRate = 0, int CasavaFiltered = 0);

/// <summary>Surviving reads of <c>trim_read_pairs</c>: <c>Reads1</c> (read 1, or the interleaved output for interleaved input), <c>Reads2</c> (read 2; null for single-end or interleaved input) and the counts.</summary>
public record TrimReadPairsResult(SequencingReadDto[] Reads1, SequencingReadDto[]? Reads2, TrimReadPairsCounts Counts,
    CutadaptFileDto[]? Files = null, string? InfoText = null, string? RestText = null, string? WildcardText = null, string? ReportText = null, string? PairedInfoText = null);

/// <summary>One file cutadapt would write (demultiplexing and side outputs of <c>trim_read_pairs</c>): its name and records.</summary>
public record CutadaptFileDto(string Path, SequencingReadDto[] Reads);

public record ProteinLocalAlignResult(int Score, int QueryStart, int QueryEnd, int SubjectStart, int SubjectEnd,
    int Identities, int Positives, int Columns, double Identity);

public record BlastEvalueResult(double Lambda, double K, double H, double Alpha, double Beta,
    double BitScore, int LengthAdjustment, double EValue, double? SpougeEValue);

public record KarlinPToEResult(double EValue);

/// <summary>A fragment-size histogram bin of an ABySS library (<c>abyss-fixmate -h</c>).</summary>
public record AbyssHistogramBin(int Size, int Count);

/// <summary>A fixmate'd SAM alignment as read by ABySS <c>DistanceEst</c>.</summary>
public record AbyssAlignmentInput(int Contig, int Position, int Flag, int MapQ, string Cigar, int MateContig, int InsertSize);

/// <summary>One neighbour estimate of a <c>DistanceEst</c> line.</summary>
public record AbyssDistanceEdgeDto(int Contig, bool Reverse, int Distance, int Pairs, double StdDev);

/// <summary>The <c>.dist</c> line of a seed contig (forward-strand estimates, then reverse-strand estimates after the semicolon).</summary>
public record AbyssDistanceRecordDto(int Contig, AbyssDistanceEdgeDto[] ForwardStrand, AbyssDistanceEdgeDto[] ReverseStrand);

/// <summary>ABySS <c>DistanceEst</c> result: structured records and the exact <c>--dist</c> text.</summary>
public record AbyssDistanceEstResult(AbyssDistanceRecordDto[] Records, string Dist);

/// <summary>ABySS <c>abyss-fac</c> contiguity row (single-precision N50 rule, ACGT-only lengths).</summary>
public record AbyssContiguityResult(
    int Count, int CountAtLeastMin, int L50, int Min, int N75, int N50, int N25, int ESize, int Max, long Sum, int? LG50, int? NG50, string Text);

/// <summary>One SSPACE library (R19f): name, read pairs as sequenced, insert size, error fraction, orientation FR/RF/FF/RR.</summary>
public record SspaceLibraryDto(string Name, ReadPairDto[]? Pairs, double InsertSize, double InsertSizeError, string Orientation = "FR", string? TabFile = null);

/// <summary>One record of SSPACE's <c>.extendedcontigs.fasta</c>.</summary>
public record SspaceExtendedContigDto(string Header, string Sequence, int Reads, double Coverage, bool Extended);

/// <summary>Per-library "READ PAIRS STATS" of the SSPACE summary file with the mapping counters.</summary>
public record SspaceLibraryStatsDto(
    string Library, int ReadsAligned, int PairsFound, int PairsUsed, int SatisfiedWithinContigs, int UnsatisfiedDistanceWithinContigs, int IllogicalWithinContigs,
    int SatisfiedAcrossContigs, int UnsatisfiedAcrossContigs, int InsertSizePairs, double MeanInsertSize, double MedianInsertSize, ContigLinkInput[] Links);

/// <summary>SSPACE-Basic as a whole: final scaffolds, the extension step (null without extend) and the per-library statistics.</summary>
public record SspaceResultDto(
    string[] Scaffolds, SspaceExtendedContigDto[]? ExtendedContigs, int? UnmappedReads, int? ContigsWithN, int? ContigsExtended, SspaceLibraryStatsDto[] Libraries,
    string? Evidence = null, string? DotGraph = null);

/// <summary>Counters of <c>abyss-fixmate</c> (its standard-error report).</summary>
public record AbyssFixMateStatsDto(int Mateless, int Unaligned, int Singleton, int Fr, int Rf, int Ff, int Different, int Total);

/// <summary>Result of <c>abyss_fixmate</c> (R19f): stdout lines, the properly paired records, the fragment-size histogram (bins and <c>abyss-fixmate -h</c> text), the physical coverage and the counters; <c>Error</c> is set where the binary exits with status 1.</summary>
public record AbyssFixMateResultDto(
    string[] Output, string[] Same, AbyssHistogramBin[] Histogram, string HistogramText, string[] Coverage, AbyssFixMateStatsDto Stats, string? Error);

/// <summary>One path written by <c>abyss_path_overlap</c> (id and the space-separated nodes).</summary>
public record AbyssPathDto(string Id, string Path);

/// <summary>Result of <c>abyss_path_overlap</c> (R20c): the written paths, the contigs removed by <c>trim</c> and the number of trim rounds.</summary>
public record AbyssPathOverlapResultDto(AbyssPathDto[] Paths, string[] RepeatContigs, int OverlapRounds, string Graph);

/// <summary>Result of <c>abyss_merge_paths</c> (R23a): the merged paths (<c>-o</c> file), standard output, the contiguity statistics line (standard error) and the <c>-g</c> graph.</summary>
public record AbyssMergePathsResultDto(AbyssPathDto[] Paths, string Stdout, string Stats, string Graph);

/// <summary>Result of <c>abyss_path_consensus</c> (R23a): the <c>-o</c> file, the <c>-s</c> consensus FASTA, standard error (warnings and the six counters) and the <c>-g</c> graph.</summary>
public record AbyssPathConsensusResultDto(string OutPath, string ConsensusFasta, string Stderr, string Graph);

/// <summary>Result of <c>abyss_pop_bubbles</c> (R23a): standard output, the popped contigs, the bubble counters and the <c>-g</c> graph.</summary>
public record AbyssPopBubblesResultDto(string Stdout, string[] Popped, int Bubbles, int PoppedBubbles, int Scaffolded, int Complex, int TooLong, int TooMany, int Dissimilar, string Graph);

/// <summary>Result of <c>abyss_scaffold</c> (R23a): the scaffold paths, standard error (warning, contiguity table, search), the used <c>n</c> / <c>s</c> and the <c>-g</c> dot graph.</summary>
public record AbyssScaffoldResultDto(AbyssPathDto[] Paths, string Stderr, int MinPairs, int SeedLength, string Graph);

/// <summary>Result of <c>abyss_filter_graph</c> (R23a): the filtered graph (ADJ) and the assembled paths (standard output).</summary>
public record AbyssFilterGraphResultDto(string Graph, string Stdout);

