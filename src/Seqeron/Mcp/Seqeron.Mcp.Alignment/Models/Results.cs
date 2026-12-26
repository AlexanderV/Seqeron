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
    int EndPosition2,
    double ExactScore = 0,
    string? Formatted = null,
    [property: System.Text.Json.Serialization.JsonIgnore(Condition = System.Text.Json.Serialization.JsonIgnoreCondition.WhenWritingNull)]
    AlignmentSignificanceDto? Significance = null);

/// <summary>The statistical significance of a local alignment score (BLAST+ statistics, <c>significance</c> option of the local tools).</summary>
/// <param name="BitScore">(lambda S - ln K) / ln 2.</param>
/// <param name="EValue">Expected number of chance alignments with at least this score in the search space.</param>
/// <param name="PValue">1 - exp(-E).</param>
/// <param name="Method">SpougeFiniteSizeCorrection (protein matrices, as BLAST+) or LengthAdjustedKarlinAltschul (nucleotides).</param>
/// <param name="Lambda">Karlin-Altschul lambda of the scoring system.</param>
/// <param name="K">Karlin-Altschul K.</param>
/// <param name="H">Relative entropy H.</param>
/// <param name="LengthAdjustment">Edge-effect length adjustment (0 with the finite-size correction).</param>
/// <param name="SearchSpace">Effective search space.</param>
public record AlignmentSignificanceDto(double BitScore, double EValue, double PValue, string Method, double Lambda, double K, double H, int LengthAdjustment, double SearchSpace);

/// <summary>Shuffle Z-score of a local alignment score (<c>local_align_zscore</c>).</summary>
/// <param name="Score">The best local score of the pair.</param>
/// <param name="Mean">Mean of the best local scores of the shuffles of sequence2.</param>
/// <param name="StandardDeviation">Sample standard deviation of the shuffled scores.</param>
/// <param name="ZScore">(Score - Mean) / StandardDeviation (0 when every shuffled score is equal).</param>
/// <param name="Shuffles">Number of shuffles.</param>
/// <param name="Seed">Seed of the shuffles.</param>
public record AlignmentZScoreResult(int Score, double Mean, double StandardDeviation, double ZScore, int Shuffles, int Seed);

/// <summary>One HSP of <c>blastp_significance</c>.</summary>
/// <param name="SubjectId">Subject identifier.</param>
/// <param name="QueryStart">1-based first query residue.</param>
/// <param name="QueryEnd">1-based last query residue.</param>
/// <param name="SubjectStart">1-based first subject residue.</param>
/// <param name="SubjectEnd">1-based last subject residue.</param>
/// <param name="Score">Raw score as blastp prints it.</param>
/// <param name="BitScore">Bit score.</param>
/// <param name="EValue">E-value.</param>
/// <param name="Identities">Identical aligned pairs.</param>
/// <param name="Positives">Positive-scoring aligned pairs.</param>
/// <param name="Columns">Alignment length.</param>
public record BlastpHspDto(string SubjectId, int QueryStart, int QueryEnd, int SubjectStart, int SubjectEnd, int Score, double BitScore, double EValue, int Identities, int Positives, int Columns);

/// <summary>One reported HSP of a FASTA / <c>-subject</c> run of <c>blastp_significance</c> with the identifiers of its subject.</summary>
/// <param name="HitId"><c>Hit_id</c> as the XML report prints it.</param>
/// <param name="HitDef"><c>Hit_def</c>.</param>
/// <param name="HitAccession"><c>Hit_accession</c>.</param>
/// <param name="Hsp">The HSP (query coordinates of the whole query, also under <c>-query_loc</c>; <c>SubjectId</c> repeats <c>HitId</c>).</param>
public record BlastpHitDto(string HitId, string HitDef, string HitAccession, BlastpHspDto Hsp);

/// <summary>The result of one query of <c>blastp_significance</c> (<c>Iteration_query-ID</c>, <c>-def</c>, <c>-len</c>) with its HSPs in report order.</summary>
/// <param name="QueryId"><c>Iteration_query-ID</c>.</param>
/// <param name="QueryDef"><c>Iteration_query-def</c>.</param>
/// <param name="QueryLength"><c>Iteration_query-len</c> (the searched range under <c>-query_loc</c>).</param>
/// <param name="Hits">The HSPs.</param>
/// <param name="Undefined">True when the program's answer for this query is undefined (unified p-values: the last query of a run; <c>Hits</c> is then empty and means nothing).</param>
public record BlastpIterationDto(string QueryId, string QueryDef, int QueryLength, BlastpHitDto[] Hits, bool Undefined = false);

/// <summary>Result of <c>blastp_significance</c>: the HSPs blastp reports under one -comp_based_stats mode. <c>Iterations</c> (FASTA input, <c>-subject</c>, <c>-query_loc</c>, <c>-parse_deflines</c>) holds one entry per query; <c>Hsps</c> then lists the HSPs of all queries.</summary>
public record BlastpSignificanceResult(BlastpHspDto[] Hsps, int Count, int CompositionBasedStatistics, double EValueThreshold, int GapOpen, int GapExtend, long DatabaseLength, string Matrix = "BLOSUM62", bool Ungapped = false, BlastpIterationDto[]? Iterations = null, bool UnifiedPValues = false);

/// <summary>One HSP of <c>tblastn_sum_statistics</c>: the E-value of its linked set and the size of that set (0: dropped by the pre-link E-value filter).</summary>
/// <param name="EValue">E-value (-1 marks an HSP dropped by the pre-link filter).</param>
/// <param name="SetSize">Number of HSPs of the set.</param>
public record LinkedHspDto(double EValue, int SetSize);

/// <summary>Result of <c>tblastn_sum_statistics</c>.</summary>
public record SumStatisticsResult(LinkedHspDto[] Hsps, int LinkedSets, int GapOpen, int GapExtend);

/// <summary>List of alignments (local Waterman–Eggert top-N, local / global co-optimal enumeration), in the order found.</summary>
public record LocalAlignmentListResult(AlignmentResultDto[] Alignments, int Count);

/// <summary>Alignment summary statistics.</summary>
public record AlignmentStatisticsDto(
    int Matches,
    int Mismatches,
    int Gaps,
    int AlignmentLength,
    double Identity,
    double Similarity,
    double GapPercent,
    int Positives = 0,
    int GapOpens = 0,
    int BlastPositives = 0,
    int BlastIdentityPercent = 0,
    int BlastPositivesPercent = 0,
    int BlastGapPercent = 0,
    string BlastPident = "",
    string BlastReport = "");

/// <summary>BLAST-style formatted alignment text.</summary>
public record FormatAlignmentResult(string Formatted);

/// <summary>An alignment file: its text, the format written and the dialect (tool whose layout it reproduces).</summary>
public record WriteAlignmentResult(string Text, string Format, string Dialect);

/// <summary>Text of a coordinate-format file (write) or the JSON of the parsed alignments (parse), its format and the number of alignments.</summary>
/// <summary>A binary Bio.Align file (bigBed / bigMaf / bigPsl): the bytes as base64.</summary>
public record BigAlignmentResult(string Base64, string Format, int ByteLength, int Count);

/// <summary>The alignments, chromosomes and autoSQL declaration read from a bigBed / bigMaf / bigPsl file.</summary>
public record BigAlignmentParseResult(string AlignmentsJson, string TargetsJson, string DeclarationJson, string Format, int Count);

/// <summary>The T-Coffee evaluation of an alignment (score_ascii).</summary>
public record TCoffeeEvaluateResult(int AlignmentScore, int[] SequenceScores, int[] ColumnScores, int[][] ResidueScores, string ScoreAscii);

public record CoordinateAlignmentResult(string Text, string Format, int Count, string? MetadataJson = null, string? TargetsJson = null, string[]? Warnings = null);

/// <summary>ClustalW 2.1 command: the files the program wrote (name to text), what it printed to the error stream (warnings of the command line and of the run, one text each) and what it printed to the output stream (every command, the alignment commands included: banner, sequence list, progress text, tree statistics, bootstrap seed, names of the files created).</summary>
public record ClustalWCommandResultDto(
    Dictionary<string, string> Files,
    string[] Messages,
    string Stdout = "");

/// <summary>The result of one run of the <c>mafft</c> script: return code, standard output (the alignment in the requested format), standard error (messages of the script and the programs it runs) and the files the run wrote.</summary>
public record MafftCommandResultDto(
    int ExitCode,
    string Stdout,
    string Stderr,
    Dictionary<string, string> Files);

/// <summary>ProbCons 1.12 alignment: rows in output order, the input index of each row, the guide tree the program prints and the optional column annotation.</summary>
public record ProbConsResultDto(
    string[] AlignedSequences,
    string Consensus,
    int TotalScore,
    double ExactTotalScore,
    int[] Order,
    string GuideTree,
    int[]? Annotation);

/// <summary>ProbCons 1.12 command: exit code, standard output, standard error, and the files the program wrote (name to text).</summary>
public record ProbConsCommandResultDto(
    int ExitCode,
    string Stdout,
    string Stderr,
    Dictionary<string, string> Files);

/// <summary>POA 2.0 command: exit code, standard output, standard error, and the files the program wrote (name to text).</summary>
public record PoaCommandResultDto(
    int ExitCode,
    string Stdout,
    string Stderr,
    Dictionary<string, string> Files);

/// <summary>Multiple sequence alignment result.</summary>
public record MultipleAlignmentResultDto(
    string[] AlignedSequences,
    string Consensus,
    int TotalScore,
    double ExactTotalScore = 0,
    string? Formatted = null);

/// <summary>MAFFT 7.505 run (<c>multiple_align_mafft</c>): the alignment and the standard error of the program (progress, strategy; empty with quiet).</summary>
public record MafftRunResultDto(
    string[] AlignedSequences,
    string Consensus,
    int TotalScore,
    double ExactTotalScore,
    string StandardError,
    string? Formatted = null,
    string? TreeFile = null,
    string? DistanceFile = null,
    int[]? InputIndex = null,
    string[]? GroupLabels = null);

/// <summary>MUSCLE 3.8 run: the alignment and the files the program can write (-tree1, -tree2, -distmx1, -distmx2, -computeweights).</summary>
public record MuscleRunResultDto(
    string[] AlignedSequences,
    string Consensus,
    int TotalScore,
    double ExactTotalScore,
    string[] Names,
    int[] OutputOrder,
    string? Tree1,
    string? Tree2,
    string? DistanceMatrix1,
    string? DistanceMatrix2,
    string? WeightsFile,
    bool ReferenceBehaviourUndefined = false);

/// <summary>Result of a MUSCLE 3.8 command line on alignments: rows (profile, refine, refinew, sw), a score (spscore, ppscore) or a tree (maketree).</summary>
public record MuscleCommandResultDto(
    string[] AlignedSequences,
    double? Score,
    string? Tree);

/// <summary>Exact sum-of-pairs multiple alignment with the size of the problem solved (heuristic seed bound, lattice and visited cells).</summary>
public record ExactMultipleAlignmentResultDto(
    string[] AlignedSequences,
    string Consensus,
    int TotalScore,
    int LowerBound,
    long LatticeCells,
    long VisitedCells,
    long StateValues,
    double ExactTotalScore = 0,
    int ScoreScale = 1);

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
public record SpadesPathExtendPathDto(int[] Edges, int[] Gaps, string Sequence, double Coverage);

/// <summary>SPAdes RepeatResolution (PathExtend): the graph edges, the scaffolds (scaffolds.fasta) and the contigs (contigs.fasta = scaffolds broken at gaps);
/// with the scaffold graph switched on, the text of <c>scaffold_graph.data</c> and <c>scaffold_graph_single.dot</c>.</summary>
public record SpadesPathExtendResultDto(SpadesGraphEdgeDto[] Edges, SpadesPathExtendPathDto[] Scaffolds, SpadesPathExtendPathDto[] Contigs, SpadesUniqueEdgeStorageDto[]? UniqueEdgeStorages = null, string? ScaffoldGraphData = null, string? ScaffoldGraphDot = null);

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

/// <summary>What an external structure aligner wrote for one pair of structures (input of <c>multiple_align_tcoffee</c>): the method (<c>TMalign_pair</c> or <c>mustang_pair</c>), the input indices of the two sequences in the order the program calls the aligner, and the output text (TMalign: its standard output, only the last four lines matter; mustang: the content of results.afasta).</summary>
public record StructureAlignerOutputInput(string Method, int First, int Second, string Output);

/// <summary>Read with sequence and matching Phred+33 quality string.</summary>
public record QualityReadInput(string Sequence, string Quality);

// =========================
// Ported program stages (ClustalW 2.1 pairwise, T-Coffee 13.41 library / tree, sum of pairs)
// ================================

/// <summary>ClustalW 2.1 pairwise stage: the local alignment, ClustalW's percent identity and guide-tree distance.</summary>
public record ClustalWPairwiseAlignResult(
    int Score, int Identities, double PercentIdentity, double Distance, int ClustalWScore,
    string AlignedSequence1, string AlignedSequence2, int Start1, int End1, int Start2, int End2);

/// <summary>ClustalW 2.1 fast (k-tuple, -QUICKTREE) pairwise stage.</summary>
public record ClustalWQuickPairwiseAlignResult(int FragmentScore, double Score, double Distance, bool Aligned, bool PartialAlignment);

/// <summary>A pair of aligned rows.</summary>
public record AlignedPairResult(string RowA, string RowB);

/// <summary>One local alignment of the T-Coffee lalign stage (rows, 0-based starts, score).</summary>
public record TCoffeeLocalAlignmentItem(string RowA, string RowB, int StartA, int StartB, int Score);

/// <summary>Result of <c>tcoffee_lalign_top_alignments</c>.</summary>
public record TCoffeeLocalAlignmentsResult(TCoffeeLocalAlignmentItem[] Alignments, int Count);

/// <summary>One primary-library entry: residue PosA of sequence SeqA with residue PosB of sequence SeqB (0-based), weight 10 x percent identity, times added.</summary>
public record TCoffeeLibraryEntryItem(int SeqA, int PosA, int SeqB, int PosB, int Weight, int Count);

/// <summary>Result of <c>tcoffee_primary_library</c>.</summary>
public record TCoffeePrimaryLibraryResult(TCoffeeLibraryEntryItem[] Entries, int Count);

/// <summary>Guide tree of T-Coffee: Newick text (leaf labels = names or s0, s1, ...) and the leaf indices left to right (the merge order is the post-order of the tree).</summary>
public record TCoffeeGuideTreeResult(string Newick, int[] LeafOrder);

/// <summary>Result of <c>clustalw_guide_tree</c>: the text of the ClustalW guide-tree (.dnd) file and the number of sequences.</summary>
public record ClustalWGuideTreeResult(string Tree, int Sequences);

/// <summary>Pairwise k-tuple similarity matrix of T-Coffee's guide-tree stage (percent x 100 as the program stores it).</summary>
public record TCoffeeKtupSimilarityResult(int[][] Similarity);

/// <summary>Sum-of-pairs score of a multiple alignment.</summary>
public record SumOfPairsScoreResult(double Score, string GapModel, string Scoring);

/// <summary>One pairwise alignment reported by supermatcher / needleall: the rows, the residues of each sequence before (Offset) and after (Offend) the aligned part, and the single-precision score.</summary>
public record PairAlignmentItem(string Name1, string Name2, string AlignedSequence1, string AlignedSequence2, int Offset1, int Offset2, int Offend1, int Offend2, double Score);

/// <summary>Result of <c>supermatcher_align</c> / <c>needleall_align</c>: the alignments in the order the program writes them, the error-file text and what the program prints to its standard error (supermatcher: <c>Error: no kmers found</c> when -wordlen exceeds every target).</summary>
public record EmbossProgramAlignResult(PairAlignmentItem[] Alignments, int Count, string ErrorText, string? Formatted = null, string StandardError = "");

/// <summary>Result of <c>ksw2_extend</c>: the fields of ksw_extz_t and the CIGAR.</summary>
public record Ksw2ExtendResult(int Max, bool ZDropped, int MaxQ, int MaxT, int Mqe, int MqeT, int Mte, int MteQ, int Score, bool ReachEnd, string Cigar);

/// <summary>A conflict line of <c>merger</c> (positions 1-based; '.' = gap).</summary>
public record MergerConflictDto(int PositionA, string BaseA, int PositionB, string BaseB, string Using);

/// <summary>Result of <c>merger</c>: the merged sequence, the score, the unaligned head lengths, the aligned region and the conflicts.</summary>
public record MergerResultDto(
    string MergedSequence, double Score, int StartA, int StartB, string AlignedA, string AlignedB, MergerConflictDto[] Conflicts, string[] Warnings,
    [property: System.Text.Json.Serialization.JsonIgnore(Condition = System.Text.Json.Serialization.JsonIgnoreCondition.WhenWritingNull)] string? Alignment = null);

/// <summary>An anchor of <c>minimap2_chains</c>: the target, the strand, the 0-based positions of the last base of the seed on the target and on the query (reverse strand: on the reverse-complemented query) and the seed length.</summary>
public record Minimap2AnchorDto(int Target, string Strand, int TargetEnd, int QueryEnd, int Span);

/// <summary>A chain of <c>minimap2_chains</c>: its score, target, strand and anchors.</summary>
public record Minimap2ChainDto(int Score, int Target, string Strand, Minimap2AnchorDto[] Anchors);

/// <summary>A hit of <c>minimap2_chains</c> in <c>paf</c> mode: the fields of a PAF line without <c>-c</c> (query / target span, estimated matches and block length, mapping quality, the tags tp P / S, cm, s1, s2, dv) and its anchors.</summary>
public record Minimap2HitDto(
    int Id, int Parent, bool Primary, int Target, string Strand, int QueryStart, int QueryEnd, int TargetStart, int TargetEnd, int MatchLength, int BlockLength, int MapQ,
    int Score, int SecondaryScore, int AnchorCount, double? Divergence, Minimap2AnchorDto[] Anchors);

/// <summary>Result of <c>minimap2_chains</c>: the chains ordered by the position of their first anchor, the number of seed hits they were built from and - in <c>paf</c> mode - the hits in the order of the PAF output.</summary>
public record Minimap2ChainsResult(Minimap2ChainDto[] Chains, int SeedCount, Minimap2HitDto[]? Hits = null, int RepeatLength = 0, int MidOcc = 0, string? Paf = null);

/// <summary>Result of <c>minimap2_map</c>: what the program writes to the standard output (PAF or SAM text), to the standard error (the <c>[M::...]</c> log at the default verbosity included) and to the file of <c>-o</c>, its exit status and the index files of <c>-d</c> (file name to the base64 of the <c>.mmi</c> bytes).</summary>
public record Minimap2MapResult(string Output, string StandardError, int ExitCode, Dictionary<string, string>? Files = null, Dictionary<string, string>? IndexFiles = null);

/// <summary>A segment of <c>dotmatcher</c>: 1-based inclusive positions on both sequences.</summary>
public record DotMatcherSegmentDto(int Start1, int Start2, int End1, int End2);

/// <summary>Result of <c>dotmatcher</c>: the segments in drawing order.</summary>
public record DotMatcherResult(DotMatcherSegmentDto[] Segments);

/// <summary>One alignment found by <c>pairwise_aligner</c>: the printed rows, the block coordinates (target, query), the score and the Biopython text.</summary>
public record PairwiseAlignmentDto(string AlignedSequence1, string AlignedSequence2, long[][] Coordinates, double Score, string Text);

/// <summary>The result of <c>pairwise_aligner</c> (Bio.Align.PairwiseAligner): the optimal score, the algorithm Biopython selects, its warnings and the optimal alignments.</summary>
public record PairwiseAlignerResult(double Score, string Algorithm, string[] Warnings, int Count, PairwiseAlignmentDto[] Alignments);

/// <summary>The counts of an alignment (Bio.Align AlignmentCounts): aligned letters, identities, mismatches, positives and the gaps by side and direction, with the scores when a scoring was given.</summary>
public record AlignmentCountsResult(
    long Aligned, long Identities, long Mismatches, long? Positives,
    long Gaps, long OpenGaps, long ExtendGaps, long LeftGaps, long InternalGaps, long RightGaps,
    long OpenLeftInsertions, long ExtendLeftInsertions, long OpenLeftDeletions, long ExtendLeftDeletions,
    long OpenInternalInsertions, long ExtendInternalInsertions, long OpenInternalDeletions, long ExtendInternalDeletions,
    long OpenRightInsertions, long ExtendRightInsertions, long OpenRightDeletions, long ExtendRightDeletions,
    double? GapScore, double? SubstitutionScore, double? Score, string Text);

/// <summary>The result of <c>alignment_operation</c>: the operation and its value as JSON (an alignment as {sequences, coordinates, attrs}, a list, a string or a number), and the text for the pretty print.</summary>
public record AlignmentOperationResult(string Operation, string ResultJson, string? Text = null);

/// <summary>One alignment of <c>codon_aligner</c>: the vertices of the path (target = residues, query = nucleotides; a frame shift adds two vertices with the same residue position).</summary>
public record CodonAlignmentDto(long[][] Coordinates);

/// <summary>The result of <c>codon_aligner</c> (Bio.Align.CodonAligner): the optimal score and the alignments in the order of the iterator of Biopython.</summary>
public record CodonAlignerResult(double Score, int Count, CodonAlignmentDto[] Alignments);

/// <summary>The result of <c>multiple_seq_alignment</c> (the legacy Bio.Align.MultipleSeqAlignment): the operation, its value as JSON (an alignment as {records, annotations, column_annotations}, a record, a string, a number, a matrix) and the text of <c>str(alignment)</c> when the value is an alignment; for <c>format</c> also the Python warnings of the write (<c>BiopythonWarning: ...</c>, in the order Biopython raised them: data loss of the FASTQ writers, over-long INSDC lines, feature keys outside the standard ...).</summary>
public record MultipleSeqAlignmentResult(string Operation, string ResultJson, string? Text = null, IReadOnlyList<string>? Warnings = null);

/// <summary>The result of <c>parse_alignment_text</c>: the format, the number of alignments, the alignments as JSON ({records, annotations, column_annotations, operations}) and, for NEXUS, the Bio.Nexus object (ntax, nchar, datatype, taxlabels, charlabels, matrix, charsets, taxsets, trees, unknown_blocks).</summary>
public record TextAlignmentResult(string Format, int Count, string AlignmentsJson, string? NexusJson = null);

/// <summary>One result of <c>parasail_score</c> (parasail 1.3.4 score API): score, the end coordinates and, when asked, the statistics, the tables and the last row / column.</summary>
public record ParasailScoreItem(
    int Score, int EndQuery, int EndReference, int? Matches, int? Similar, int? Length,
    int[][]? ScoreTable, int[][]? MatchesTable, int[][]? SimilarTable, int[][]? LengthTable,
    int[]? ScoreRow, int[]? ScoreColumn, int[]? MatchesRow, int[]? MatchesColumn, int[]? SimilarRow, int[]? SimilarColumn, int[]? LengthRow, int[]? LengthColumn);

/// <summary>The results of <c>parasail_score</c>: the function that ran and one item per reference, in order.</summary>
public record ParasailScoreResult(string Function, int Count, ParasailScoreItem[] Results);

/// <summary>One alignment of <c>parasail_align</c>: the score part, the saturation flag of a vector function and, for a <c>_trace</c> function, the CIGAR with its begin coordinates, the three rows of the traceback, the text of parasail_traceback_generic and the flags of the cells.</summary>
public record ParasailAlignItem(
    ParasailScoreItem Scores, bool Saturated, string? Cigar, int? BeginQuery, int? BeginReference,
    string? AlignedQuery, string? Comparison, string? AlignedReference, string? Text, int[][]? TraceTable);

/// <summary>The results of <c>parasail_align</c>: the full name of the function and one item per reference, in order.</summary>
public record ParasailAlignResult(string Function, int Count, ParasailAlignItem[] Results);

/// <summary>parasail_aligner: exit code, standard output, standard error, and the files the program wrote (name to text).</summary>
public record ParasailAlignerCommandResultDto(int ExitCode, string Stdout, string Stderr, Dictionary<string, string> Files);

/// <summary>One reference of <c>parasail_ssw</c>: a <c>parasail_result_ssw_t</c>, or <c>Found</c> = false where parasail returns NULL.</summary>
public record ParasailSswItem(bool Found, int? Score, int? ReferenceBegin, int? ReferenceEnd, int? ReadBegin, int? ReadEnd, string? Cigar, long[]? CigarValues);

public record ParasailSswToolResult(int Count, ParasailSswItem[] Results);

public record ParasailStatsCommandResultDto(int ExitCode, string Stdout, string Stderr);

/// <summary>The result of <c>banded_align</c>: the alignment, the diagonals j - i of the band that was computed, whether the banded optimum is proven to be the full optimum (exact mode), the rounds and the number of band cells filled.</summary>
public record BandedAlignResult(AlignmentResultDto Alignment, int DiagonalLow, int DiagonalHigh, bool? Proven, int Rounds, long Cells);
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

/// <summary>One pair of the posterior file of <c>contrafold_predict</c> (<c>posteriors</c>): the 1-based positions and the posterior probability as the program prints it (six significant digits).</summary>
public record ContrafoldPairDto(int Left, int Right, double Probability);

/// <summary>The result of <c>contrafold_predict</c>: the mode, the exact text of the program (the standard output for <c>mea</c>, the output file for <c>posteriors</c>), the filtered sequence, the parenthesised structure (<c>mea</c> only) and the pairs (<c>posteriors</c> only).</summary>
public record ContrafoldPredictResultDto(string Mode, string Output, string Sequence, string? Structure, ContrafoldPairDto[]? Pairs);

/// <summary>PRSS shuffle statistics of the FASTA package (ssearch36 / prss36): the Smith-Waterman score of the pair, the extreme-value fit of the shuffled scores and the printed lines. With <c>reportOptions</c> the members <c>Report</c> (the standard output of the program), <c>ReportErrors</c> (its standard error) and <c>ReportExitCode</c> carry the printed report and the scalar members are empty; <c>ReportFiles</c> holds the text of the files that <c>-O</c> and <c>-m F</c> wrote.</summary>
public record FastaShuffleSignificanceResult(int Score, int QueryLength, int LibraryLength, int Shuffles, double Lambda, double K, double ZScore, double BitScore, double EValue, string Matrix, int GapOpen, int GapExtend, int Seed, string StatisticsLine, string ScoreLine, string Branch, int ZStatistics, int ShuffleWindow,
    bool Nucleotide = false, string? ParametersLine = null, double? Composition = null, double? Entropy = null, FastaShuffleHitDto[]? Hits = null,
    FastaShuffleLibraryDto? Library = null, string? Report = null, string? ReportErrors = null, int? ReportExitCode = null, Dictionary<string, string>? ReportFiles = null);

/// <summary>The part of a <c>fasta_shuffle_significance</c> result that exists only for a library of several sequences (the library is given as FASTA text): the lines the program prints between <c>Library:</c> and <c>Algorithm:</c>, the second estimate of <c>-z 21</c> and above, the sampling counts and every score of the library in the order of the program. The scalar members of the result describe the best score.</summary>
public record FastaShuffleLibraryDto(string[] Block, string? SecondStatisticsLine, string? SecondBranch, long SampledFrom, int SampledOf, long SampledTo, double ECutoff, long ListEntries, int Listed, FastaShuffleLibraryHitDto[] Hits);

/// <summary>One score of the library: the title and the length n1 of the library sequence and the numbers of the program's score line (<c>SecondEValue</c> is the <c>E2()</c> column of <c>-z 21</c> and above); <c>Listed</c> is true for the scores the program lists (E-value below -E).</summary>
public record FastaShuffleLibraryHitDto(string Name, int Length, string Strand, int Score, double ZScore, double BitScore, double EValue, double? SecondEValue, string ScoreLine, double? Composition, double? Entropy, bool Listed);

/// <summary>One compared strand of a <c>fasta_shuffle_significance</c> run: <c>Strand</c> is <c>forward</c> or <c>reverse</c> (the reverse complement of the query, printed as <c>rev-comp s-w opt</c>), the others are the numbers of the program's score line.</summary>
public record FastaShuffleHitDto(string Strand, int Score, double ZScore, double BitScore, double EValue, string ScoreLine, double? Composition, double? Entropy);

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


/// <summary>Accuracy of a multiple alignment against a reference alignment (<c>msa_accuracy</c>): counts of columns and residue pairs and the scores (null where the denominator is zero).</summary>
public record MsaAccuracyResultDto(
    int SequenceCount, int ReferenceLength, int TestLength, long SharedHomologies, long ReferenceHomologies, long TestHomologies, long ReferenceAlignedColumns, long TestAlignedColumns,
    long ReferenceSingletonColumns, long TestSingletonColumns, long ReferenceUnalignedResidues, long TestUnalignedResidues, long CorrectColumns, long ExactlyCorrectColumns,
    double? SumOfPairs, double? Modeler, double? Spfn, double? Spfp, double? TotalColumn, double? ExactTotalColumn, double? CompressionNaive, double? Compression);

/// <summary>Result of <c>bali_score</c> 3.01: SP, TC, whether the core blocks of the reference were used and the program's standard output.</summary>
public record BaliScoreResultDto(double? SumOfPairs, double TotalColumn, bool CoreBlocks, string Stdout);

/// <summary>Result of <c>bali_score</c> 4.0: the column score, the core blocks and the program's standard output.</summary>
public record BaliColumnScoreResultDto(double ColumnScore, Seqeron.Genomics.Alignment.BaliScoreBlock[] Blocks, string Stdout);
