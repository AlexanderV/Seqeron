namespace Seqeron.Mcp.Analysis.Tools;

// ================================
// KmerAnalyzer Results
// ================================

/// <summary>k-mer count map (k-mer → occurrence count).</summary>
public record KmerCountsResult(Dictionary<string, int> Counts);

/// <summary>
/// k-mer frequency-of-frequencies spectrum; <paramref name="Histogram"/> holds the jellyfish-histo rows when any
/// histo option (low/high/increment/full) was given, otherwise null.
/// </summary>
public record KmerSpectrumResult(Dictionary<int, int> Spectrum, KmerHistogramRow[]? Histogram = null);

/// <summary>One jellyfish <c>histo</c> row: bucket label (low end point) and number of distinct k-mers in it.</summary>
public record KmerHistogramRow(long Bin, long Frequency);

/// <summary>List of k-mers.</summary>
public record KmerListResult(string[] Kmers);

/// <summary>Normalized k-mer frequencies.</summary>
public record KmerFrequenciesResult(Dictionary<string, double> Frequencies);

/// <summary>Euclidean distance between two k-mer frequency vectors.</summary>
public record KmerDistanceResult(double Distance);

/// <summary>
/// Result of <c>kmer_d2_statistics</c>: raw D2* / D2S, the dissimilarities d2* / d2S, the Markov orders used and each
/// sequence's BIC for orders 0..min(k−1, 10) (index = order).
/// </summary>
public record KmerD2StatisticsResult(
    double D2Star,
    double D2Shepherd,
    double D2StarDistance,
    double D2ShepherdDistance,
    int MarkovOrder1,
    int MarkovOrder2,
    double[] Bic1,
    double[] Bic2);

/// <summary>
/// k-mer Jaccard index (fraction in [0,1]) and the Mash distance derived from it — exact, or estimated from Mash
/// MinHash sketches when <c>sketchSize</c> &gt; 0 (then <c>SharedHashes</c>/<c>SketchDenominator</c> = Mash "x/s" and
/// <c>PValue</c> = Mash p-value; null in exact mode) — plus the exact containment indices |A∩B|/|A| and |A∩B|/|B|.
/// With <c>scaled</c> &gt; 0 every value comes from sourmash FracMinHash sketches: <c>SharedHashes</c> = |A∩B|,
/// <c>SketchDenominator</c> = |A∪B|, the containments are sourmash <c>contained_by</c> (bias-corrected) and
/// <c>MaxContainment</c> = <c>max_containment</c> (null otherwise); with <c>trackAbundance</c>, <c>AngularSimilarity</c> =
/// sourmash <c>angular_similarity</c> and <c>WeightedContainmentSeq1InSeq2</c> / <c>WeightedContainmentSeq2InSeq1</c> =
/// sourmash <c>contained_by_weighted</c> (Σ_{h∈A∩B} a_h / Σ_{h∈A} a_h; null otherwise).
/// </summary>
public record KmerJaccardResult(
    double Jaccard,
    double MashDistance,
    double ContainmentSeq1InSeq2 = 0,
    double ContainmentSeq2InSeq1 = 0,
    int? SharedHashes = null,
    int? SketchDenominator = null,
    double? PValue = null,
    double? MaxContainment = null,
    double? AngularSimilarity = null,
    double? WeightedContainmentSeq1InSeq2 = null,
    double? WeightedContainmentSeq2InSeq1 = null);

/// <summary>A maximal run of consecutive qualifying window starts (0-based, both ends inclusive).</summary>
public record ClumpWindowRunItem(int FirstWindowStart, int LastWindowStart);

/// <summary>An (L, t)-clump k-mer, its leftmost qualifying window start and its maximal window runs.</summary>
public record KmerClumpItem(string Kmer, int FirstWindowStart, ClumpWindowRunItem[] WindowRuns);

/// <summary>Result of <c>find_clump_windows</c>.</summary>
public record KmerClumpWindowsResult(KmerClumpItem[] Clumps);

/// <summary>k-mers paired with their occurrence count.</summary>
public record KmerCountItem(string Kmer, int Count);

/// <summary>Result of <c>kmers_with_min_count</c>.</summary>
public record KmersWithMinCountResult(KmerCountItem[] Items);

/// <summary>Positions of all (overlapping) k-mer occurrences.</summary>
public record KmerPositionsResult(int[] Positions);

/// <summary>Aggregate k-mer statistics.</summary>
public record AnalyzeKmersResult(
    int TotalKmers,
    int UniqueKmers,
    int MaxCount,
    int MinCount,
    double AverageCount,
    double Entropy)
{
    /// <summary>Number of distinct k-mers (Jellyfish "Distinct"); same value as <see cref="UniqueKmers"/>.</summary>
    public int DistinctKmers { get; init; }

    /// <summary>Number of k-mers occurring exactly once (Jellyfish "Unique").</summary>
    public int SingletonKmers { get; init; }
}

// ================================
// SequenceStatistics Results
// ================================

/// <summary>Sliding-window double-valued profile.</summary>
public record DoubleProfileResult(double[] Values);

/// <summary>Dinucleotide frequency map.</summary>
public record DinucleotideFrequenciesResult(Dictionary<string, double> Frequencies);

/// <summary>Observed/expected dinucleotide ratios.</summary>
public record DinucleotideRatiosResult(Dictionary<string, double> Ratios)
{
    /// <summary>Karlin representation class per returned dinucleotide (UnderRepresented / Normal /
    /// OverRepresented); null (omitted from the JSON) unless <c>includeRepresentation</c> is set.</summary>
    [System.Text.Json.Serialization.JsonIgnore(Condition = System.Text.Json.Serialization.JsonIgnoreCondition.WhenWritingNull)]
    public Dictionary<string, string>? Representation { get; init; }
}

/// <summary>Codon frequency map.</summary>
public record CodonFrequenciesResult(Dictionary<string, double> Frequencies);

/// <summary>Per-window Chou-Fasman propensities.</summary>
public record ChouFasmanItem(double Helix, double Sheet, double Turn);

/// <summary>Result of <c>predict_chou_fasman</c>.</summary>
public record PredictChouFasmanResult(ChouFasmanItem[] Items);

/// <summary>Result of <c>chou_fasman_assign</c>: one state code per residue (H helix, E strand, T turn, C coil).</summary>
public record ChouFasmanAssignResult(string Assignment);

// ================================
// GenomicAnalyzer Results
// ================================

/// <summary>A repeated region with all its occurrence positions.</summary>
public record RepeatItem(string Sequence, int[] Positions, int Length, int Count);

/// <summary>Result of <c>find_repeats</c>.</summary>
public record FindRepeatsResult(RepeatItem[] Items);

/// <summary>A consecutive tandem repeat.</summary>
public record TandemRepeatItem(string Unit, int Position, int Repetitions, int TotalLength);

/// <summary>Result of <c>find_tandem_repeats</c>.</summary>
public record FindTandemRepeatsResult(TandemRepeatItem[] Items);

/// <summary>Positions of motif occurrences.</summary>
public record MotifPositionsResult(int[] Positions);

/// <summary>Map of motif → matching positions for hits with at least one match.</summary>
public record FindKnownMotifsResult(Dictionary<string, int[]> Matches);

/// <summary>A common region between two sequences.</summary>
public record CommonRegionItem(string Sequence, int PositionInFirst, int PositionInSecond, int Length);

/// <summary>Result of <c>find_common_regions</c>.</summary>
public record FindCommonRegionsResult(CommonRegionItem[] Items);

/// <summary>An open reading frame.</summary>
public record OrfItem(
    string Sequence,
    int Position,
    int Frame,
    bool IsReverseComplement,
    int Length,
    int CodonCount);

/// <summary>Result of <c>find_open_reading_frames</c>.</summary>
public record FindOpenReadingFramesResult(OrfItem[] Items);

// ================================
// RepeatFinder Results
// ================================

/// <summary>A microsatellite (STR) hit.</summary>
public record MicrosatelliteItem(
    int Position,
    string RepeatUnit,
    int RepeatCount,
    int TotalLength,
    string RepeatType);

/// <summary>A MISA compound microsatellite (types c / c*).</summary>
public record CompoundMicrosatelliteItem(
    int Start,
    int End,
    int Length,
    string Type,
    string Notation,
    MicrosatelliteItem[] Components);

/// <summary>Result of <c>find_microsatellites</c>.</summary>
public record FindMicrosatellitesResult(MicrosatelliteItem[] Items)
{
    /// <summary>MISA compound microsatellites (only when <c>maxCompoundInterruption</c> ≥ 0; otherwise null).</summary>
    public CompoundMicrosatelliteItem[]? Compounds { get; init; }
}

/// <summary>An inverted repeat candidate (potential hairpin).</summary>
public record InvertedRepeatItem(
    int LeftArmStart,
    int RightArmStart,
    int ArmLength,
    int LoopLength,
    string LeftArm,
    string RightArm,
    string Loop,
    bool CanFormHairpin,
    int TotalLength)
{
    /// <summary>Mismatched pairs inside the stem (0 unless <c>maxMismatches</c> &gt; 0).</summary>
    public int Mismatches { get; init; }
}

/// <summary>Result of <c>find_inverted_repeats</c>.</summary>
public record FindInvertedRepeatsResult(InvertedRepeatItem[] Items);

/// <summary>A direct repeat (two identical occurrences with a spacer).</summary>
public record DirectRepeatItem(
    int FirstPosition,
    int SecondPosition,
    string RepeatSequence,
    int Length,
    int Spacing);

/// <summary>Result of <c>find_direct_repeats</c>.</summary>
public record FindDirectRepeatsResult(DirectRepeatItem[] Items);

/// <summary>A palindrome (sequence equal to its reverse complement).</summary>
public record PalindromeItem(int Position, string Sequence, int Length);

/// <summary>Result of <c>find_palindromes</c>.</summary>
public record FindPalindromesResult(PalindromeItem[] Items);

/// <summary>Aggregate statistics across all microsatellites.</summary>
public record TandemRepeatSummaryResult(
    int TotalRepeats,
    int TotalRepeatBases,
    double PercentageOfSequence,
    int MononucleotideRepeats,
    int DinucleotideRepeats,
    int TrinucleotideRepeats,
    int TetranucleotideRepeats,
    MicrosatelliteItem? LongestRepeat,
    string? MostFrequentUnit)
{
    /// <summary>Count of pentanucleotide (5 bp unit) STRs.</summary>
    public int PentanucleotideRepeats { get; init; }

    /// <summary>Count of hexanucleotide (6 bp unit) STRs.</summary>
    public int HexanucleotideRepeats { get; init; }

    /// <summary>STR count per searched unit size in bp (1-6, or every size of misaDefinition, incl. sizes above 6); sums to TotalRepeats (misa.pl .statistics "Distribution to different repeat type classes").</summary>
    public Dictionary<int, int>? CountsByUnitLength { get; init; }

    /// <summary>STR counts per MISA repeat-type class (rotations + reverse complement, e.g. "AC/GT").</summary>
    public Dictionary<string, int>? CanonicalMotifCounts { get; init; }

    /// <summary>STR counts per Krait standard motif (only when <c>standardMotifLevel</c> is 0-4; otherwise null).</summary>
    public Dictionary<string, int>? StandardMotifCounts { get; init; }
}

/// <summary>An EMBOSS einverted scored inverted repeat (0-based inclusive arm coordinates).</summary>
public record ScoredInvertedRepeatItem(
    int LeftArmStart,
    int LeftArmEnd,
    int RightArmStart,
    int RightArmEnd,
    int Score,
    int Matches,
    int Mismatches,
    int Gaps,
    string LeftArmAlignment,
    string MatchLine,
    string RightArmAlignment,
    int LeftArmLength,
    int RightArmLength,
    int LoopLength,
    double PercentMatches);

/// <summary>Result of <c>find_inverted_repeats_scored</c>.</summary>
public record FindInvertedRepeatsScoredResult(ScoredInvertedRepeatItem[] Items);

/// <summary>A maximal reverse-complement repeat pair.</summary>
public record ReverseComplementRepeatItem(
    int FirstPosition,
    int SecondPosition,
    string RepeatSequence,
    string SecondSequence,
    int Length,
    int Spacing);

/// <summary>Result of <c>find_reverse_complement_repeats</c>.</summary>
public record FindReverseComplementRepeatsResult(ReverseComplementRepeatItem[] Items);

/// <summary>A maximal k-mismatch direct repeat.</summary>
public record ApproximateDirectRepeatItem(
    int FirstPosition,
    int SecondPosition,
    int Length,
    int Mismatches,
    int Spacing,
    string FirstCopy,
    string SecondCopy);

/// <summary>Result of <c>find_approximate_direct_repeats</c>.</summary>
public record FindApproximateDirectRepeatsResult(ApproximateDirectRepeatItem[] Items);

/// <summary>A maximal degenerate (k-differences / k-mismatches) repeat.</summary>
public record DegenerateRepeatItem(
    int FirstPosition,
    int FirstLength,
    int SecondPosition,
    int SecondLength,
    int Distance,
    int Spacing,
    string FirstCopy,
    string SecondCopy,
    bool IsReverseComplement);

/// <summary>Result of <c>find_degenerate_repeats</c>.</summary>
public record FindDegenerateRepeatsResult(DegenerateRepeatItem[] Items);

/// <summary>A supermaximal repeat with all its occurrences.</summary>
public record SupermaximalRepeatItem(string Sequence, int Length, int[] Positions);

/// <summary>Result of <c>find_supermaximal_repeats</c>.</summary>
public record FindSupermaximalRepeatsResult(SupermaximalRepeatItem[] Items);

/// <summary>A Tandem Repeats Finder row (0-based start; TRF .dat columns).</summary>
public record ApproximateTandemRepeatItem(
    int Start,
    int SpanLength,
    int Period,
    int ConsensusSize,
    string Consensus,
    double CopyNumber,
    double PercentMatches,
    double PercentIndels,
    int AlignmentScore)
{
    /// <summary>Percentage of A in the repeat.</summary>
    public double PercentA { get; init; }

    /// <summary>Percentage of C in the repeat.</summary>
    public double PercentC { get; init; }

    /// <summary>Percentage of G in the repeat.</summary>
    public double PercentG { get; init; }

    /// <summary>Percentage of T in the repeat.</summary>
    public double PercentT { get; init; }

    /// <summary>Shannon entropy (bits) over A/C/G/T only.</summary>
    public double Entropy { get; init; }

    /// <summary>TRF's entropy column (denominator = all non-gap symbols).</summary>
    public double EntropyTrf { get; init; }

    /// <summary>Final alignment row of the repeat.</summary>
    public string? AlignedSequence { get; init; }

    /// <summary>Final alignment row of the consensus copies.</summary>
    public string? AlignedConsensus { get; init; }

    /// <summary>Left flank (only when flankLength &gt; 0).</summary>
    public string? LeftFlank { get; init; }

    /// <summary>Right flank (only when flankLength &gt; 0).</summary>
    public string? RightFlank { get; init; }

    /// <summary>Matching column pairs between adjacent copies (numerator of PercentMatches).</summary>
    public int CopyMatches { get; init; }

    /// <summary>Mismatching column pairs between adjacent copies.</summary>
    public int CopyMismatches { get; init; }

    /// <summary>Indel columns between adjacent copies (numerator of PercentIndels).</summary>
    public int CopyIndels { get; init; }

    /// <summary>1-based report rank before MaxPeriod filtering / redundancy elimination (TRF OUTPUTcount; TRF row order).</summary>
    public int OutputIndex { get; init; }

    /// <summary>Alignments reported for the whole sequence before MaxPeriod filtering / redundancy elimination (TRF final OUTPUTcount).</summary>
    public int OutputCount { get; init; }

    /// <summary>0-based position at which the candidate was detected (TRF alignment page "Found at i:" = this + 1).</summary>
    public int DetectionPosition { get; init; }

    /// <summary>Candidate distance at detection (TRF "original size"; 0 = not set).</summary>
    public int DetectionDistance { get; init; }
}

/// <summary>One TRF HTML page: TRF's file name and the page content.</summary>
public record TrfHtmlPageItem(string FileName, string Html);

/// <summary>Result of <c>find_approximate_tandem_repeats</c>.</summary>
public record FindApproximateTandemRepeatsResult(ApproximateTandemRepeatItem[] Items)
{
    /// <summary>TRF .dat (format 'dat') or -ngs (format 'ngs') text; null for 'json' / 'html'.</summary>
    public string? Formatted { get; init; }

    /// <summary>TRF repeat-table HTML pages (format 'html'); null otherwise.</summary>
    public TrfHtmlPageItem[]? HtmlPages { get; init; }

    /// <summary>TRF alignment pages (<c>.N.txt.html</c>, the targets of the table links; format 'html'); null otherwise.</summary>
    public TrfHtmlPageItem[]? AlignmentPages { get; init; }
}

/// <summary>Result of <c>mask_approximate_tandem_repeats</c>.</summary>
public record MaskApproximateTandemRepeatsResult(string Masked);

/// <summary>Result of <c>tandem_repeat_bernoulli_statistics</c>.</summary>
public record TandemRepeatBernoulliStatisticsResult(
    int Period,
    int AdjacentCopyPairs,
    int BernoulliTrials,
    int Matches,
    int Mismatches,
    int Indels,
    double MatchProbability,
    double IndelProbability,
    double PercentMatches,
    double PercentIndels,
    double ExpectedMatches,
    bool MeetsExpectedMatchProbability);

/// <summary>Result of <c>standardize_repeat_motif</c>.</summary>
public record StandardizeRepeatMotifResult(string CanonicalClass, string StandardMotif, int Level);

// ================================
// MotifFinder Results
// ================================

/// <summary>A motif match (position, matched substring, pattern, score).</summary>
public record MotifMatchItem(int Position, string MatchedSequence, string Pattern, double Score);

/// <summary>Result of <c>find_degenerate_motif</c>.</summary>
public record FindDegenerateMotifResult(MotifMatchItem[] Items);

/// <summary>PWM input: jagged 4×L matrix (rows A,C,G,T) and length L.</summary>
public record PwmInput(double[][] Matrix, int Length);

/// <summary>Result of <c>create_pwm</c>: log-odds 4×L matrix plus consensus and score bounds.</summary>
public record PwmResult(double[][] Matrix, int Length, string Consensus, double MaxScore, double MinScore);

/// <summary>Result of <c>scan_with_pwm</c>.</summary>
public record ScanWithPwmResult(MotifMatchItem[] Items);

/// <summary>Result of <c>generate_consensus</c>.</summary>
public record ConsensusResult(string Consensus);

/// <summary>A discovered (overrepresented) k-mer motif.</summary>
public record DiscoveredMotifItem(string Sequence, int Count, int[] Positions, double Enrichment);

/// <summary>Result of <c>discover_motifs</c>.</summary>
public record DiscoverMotifsResult(DiscoveredMotifItem[] Items);

/// <summary>A motif shared between sequences.</summary>
public record SharedMotifItem(string Sequence, int[] SequenceIndices, double Prevalence);

/// <summary>Result of <c>find_shared_motifs</c>.</summary>
public record FindSharedMotifsResult(SharedMotifItem[] Items);

/// <summary>A regulatory element occurrence.</summary>
public record RegulatoryElementItem(string Name, int Position, string Sequence, string Pattern, string Description);

/// <summary>Result of <c>find_regulatory_elements</c>.</summary>
public record FindRegulatoryElementsResult(RegulatoryElementItem[] Items);

/// <summary>A both-strand PWM hit (Biopython <c>search(both=True)</c> coordinates in <c>BiopythonPosition</c>).</summary>
public record PwmStrandMatchItem(int Position, int BiopythonPosition, string Strand, string MatchedSequence, string Pattern, double Score);

/// <summary>Result of <c>scan_with_pwm_both_strands</c>.</summary>
public record ScanWithPwmBothStrandsResult(PwmStrandMatchItem[] Items);

/// <summary>Result of <c>pwm_score_thresholds</c>: score-distribution grid and derived thresholds.</summary>
public record PwmScoreThresholdsResult(
    double MinScore,
    double Step,
    int PointCount,
    double MeanScore,
    double ThresholdFpr,
    double ThresholdFnr,
    double ThresholdBalanced,
    double BalancedFalsePositiveRate,
    double ThresholdPatser);

/// <summary>Result of <c>pwm_score_pvalue</c>: score threshold and its exact p-value P(S &gt;= Score).</summary>
/// <param name="Score">The requested score, or the computed threshold; null when no word score qualifies (ScoreAboveMaximum).</param>
/// <param name="ScoreAboveMaximum">True when even the best word has P(S &gt;= max) &gt; pValue (threshold above the maximum, p-value 0).</param>
/// <param name="PValue">P(S &gt;= Score); the conservative upper bound when IsExact is false.</param>
/// <param name="PValueLowerBound">Certified lower bound.</param>
/// <param name="PValueUpperBound">Certified upper bound.</param>
/// <param name="IsExact">True when the p-value is exact.</param>
/// <param name="Granularity">Scale g of the integer-rounded matrix that resolved it (0 = decided without rounding).</param>
public record PwmScorePValueResult(
    double? Score,
    bool ScoreAboveMaximum,
    double PValue,
    double PValueLowerBound,
    double PValueUpperBound,
    bool IsExact,
    double Granularity);

/// <summary>A promoter-element weight-matrix hit.</summary>
public record PromoterMatrixHitItem(string Name, string MatrixId, int Position, string Strand, string Sequence, double Score, double Threshold);

/// <summary>Result of <c>find_promoter_elements_by_matrix</c>.</summary>
public record FindPromoterElementsByMatrixResult(PromoterMatrixHitItem[] Items);

/// <summary>Result of <c>create_alphabet_pwm</c>: K×L log-odds (rows in alphabet order; null = −∞) and summary statistics.</summary>
public record AlphabetPwmResult(
    string Alphabet,
    double?[][] Matrix,
    int Length,
    string Consensus,
    string Anticonsensus,
    double? MaxScore,
    double? MinScore,
    double Mean,
    double Std);

/// <summary>Result of <c>scan_with_alphabet_pwm</c>: every window score (null when not finite), NaN windows, and hits.</summary>
public record ScanWithAlphabetPwmResult(
    string Consensus,
    int Length,
    double?[] Scores,
    int[] InvalidWindows,
    MotifMatchItem[] Hits);

/// <summary>A paired σ70 −35/−10 consensus candidate.</summary>
public record Sigma70CandidateItem(
    string Strand,
    int Minus35Start,
    string Minus35,
    int Minus10Start,
    string Minus10,
    int Spacer,
    int Mismatches35,
    int Mismatches10,
    int TotalMismatches,
    int SpacerDeviation);

/// <summary>Result of <c>find_sigma70_promoters</c>.</summary>
public record FindSigma70PromotersResult(Sigma70CandidateItem[] Items);

/// <summary>Promoter Calculator v1.0 minimum-ΔG configuration of one TSS.</summary>
public record Sigma70PredictionItem(
    string Strand,
    int Tss,
    string PromoterSequence,
    string Up,
    string Minus35,
    string Spacer,
    string Minus10,
    string Discriminator,
    string Itr,
    int UpStart,
    int Minus35Start,
    int SpacerStart,
    int Minus10Start,
    int DiscriminatorStart,
    double DeltaGTotal,
    double DeltaG10,
    double DeltaG35,
    double DeltaGDiscriminator,
    double DeltaGItr,
    double DeltaGExtended10,
    double DeltaGSpacer,
    double DeltaGUp,
    double DeltaGBind,
    double TranscriptionRate);

/// <summary>Result of <c>predict_sigma70_promoters</c>: per-TSS predictions and the overall lowest-ΔG one.</summary>
public record PredictSigma70PromotersResult(Sigma70PredictionItem[] Items, Sigma70PredictionItem? Best);

/// <summary>A strand-annotated regulatory element occurrence.</summary>
public record StrandedRegulatoryElementItem(string Name, int Position, string Sequence, string Pattern, string Description, string Strand);

/// <summary>Result of <c>find_regulatory_elements_both_strands</c>.</summary>
public record FindRegulatoryElementsBothStrandsResult(StrandedRegulatoryElementItem[] Items);

/// <summary>A k-mer (or reverse-complement pair) scored by RSAT oligo-analysis occurrence statistics.</summary>
public record OligoMotifItem(
    string Sequence,
    string? ReverseComplement,
    int Count,
    int[] Positions,
    double ExpectedFrequency,
    double ExpectedOccurrences,
    double? Ratio,
    double OccurrenceProbability,
    double OccurrenceEValue,
    double OccurrenceSignificance)
{
    /// <summary>Sequence index of each position (0 = <c>sequence</c>); RSAT-option runs only.</summary>
    public int[]? SequenceIndices { get; init; }

    /// <summary>Discarded overlapping windows (<c>-noov</c>, RSAT <c>ovl_occ</c>); RSAT-option runs only.</summary>
    public int? Overlaps { get; init; }

    /// <summary>occ / total occurrences (RSAT <c>obs_freq</c>); RSAT-option runs only.</summary>
    public double? ObservedFrequency { get; init; }

    /// <summary>RSAT <c>exp_var</c> (with zscore or a calibration).</summary>
    public double? ExpectedVariance { get; init; }

    /// <summary>RSAT <c>ovlp</c> overlap coefficient (with zscore).</summary>
    public double? OverlapCoefficient { get; init; }

    /// <summary>RSAT z-score (occ − exp_occ)/√exp_var (with zscore; null when the variance is ≤ 0).</summary>
    public double? ZScore { get; init; }

    /// <summary>Distribution behind occ_P: Binomial, Poisson or NegativeBinomial; RSAT-option runs only.</summary>
    public string? FittedDistribution { get; init; }

    /// <summary>Best lexicon segmentation "prefix|suffix" (background 'lexicon').</summary>
    public string? LexiconSegmentation { get; init; }
}

/// <summary>Result of <c>oligo_analysis</c>.</summary>
public record OligoAnalysisResultDto(
    OligoMotifItem[] Motifs,
    int OligoLength,
    string Strands,
    bool CountOverlapping,
    long TotalOccurrences,
    int TestedPatterns,
    double? PossibleOligos)
{
    /// <summary>Number of analysed sequences; RSAT-option runs only.</summary>
    public int? SequenceCount { get; init; }

    /// <summary>Degenerate-word mode ('none', 'oneN', 'onedeg'); RSAT-option runs only.</summary>
    public string? Degenerate { get; init; }

    /// <summary>Sequence type ('protein' or 'other', RSAT -seqtype); null for DNA.</summary>
    public string? SequenceType { get; init; }

    /// <summary>RSAT alphabet_size (20 for protein, number of distinct residues for other); null for DNA.</summary>
    public int? AlphabetSize { get; init; }
}

/// <summary>A spaced dyad (or reverse-complement pair) scored by RSAT dyad-analysis.</summary>
public record DyadItem(
    string Pattern,
    string FirstMonad,
    int Spacing,
    string SecondMonad,
    string? ReverseComplement,
    int Occurrences,
    int Overlaps,
    int[] SequenceIndices,
    int[] Positions,
    double ObservedFrequency,
    double? ExpectedFrequency,
    double? ExpectedOccurrences,
    double? ExpectedVariance,
    double OverlapCoefficient,
    double? ZScore,
    double Ratio,
    double? OccurrenceProbability,
    double? OccurrenceEValue,
    double? OccurrenceSignificance,
    bool IsDirectRepeat,
    bool IsReversePalindrome,
    bool ExpectedFromMonads);

/// <summary>Per-spacing positions and counts of <c>dyad_analysis</c>.</summary>
public record DyadSpacingItem(int Spacing, long PossiblePositions, long Occurrences, long Overlaps);

/// <summary>Result of <c>dyad_analysis</c>.</summary>
public record DyadAnalysisResultDto(
    DyadItem[] Dyads,
    int MonadLength,
    int MinSpacing,
    int MaxSpacing,
    string DyadType,
    string Strands,
    bool CountOverlapping,
    int SequenceCount,
    long MonadOccurrences,
    DyadSpacingItem[] Spacings,
    int TestedPatterns,
    double? PossibleDyads);

/// <summary>A k-mer (or pair) scored by RSAT oligo-analysis matching-sequence statistics.</summary>
public record SharedMotifSignificanceItem(
    string Sequence,
    string? ReverseComplement,
    int[] SequenceIndices,
    double Prevalence,
    double ExpectedFrequency,
    double ExpectedMatchingSequences,
    double MatchingSequenceProbability,
    double? MatchingSequenceEValue,
    double? MatchingSequenceSignificance);

/// <summary>Result of <c>shared_motifs_significance</c>.</summary>
public record SharedMotifSignificanceResult(
    SharedMotifSignificanceItem[] Motifs,
    int OligoLength,
    string Strands,
    int SequenceCount,
    long PossiblePositions,
    double? PossibleOligos)
{
    /// <summary>Degenerate-word mode ('oneN' or 'onedeg', RSAT -oneN / -onedeg); null for plain words.</summary>
    public string? Degenerate { get; init; }
}

// ================================
// ProteinMotifFinder Results
// ================================

/// <summary>A protein motif match.</summary>
public record ProteinMotifMatchItem(
    int Start,
    int End,
    string Sequence,
    string MotifName,
    string Pattern,
    double Score,
    double EValue);

/// <summary>Result of <c>find_protein_motifs</c>, <c>find_motif_by_pattern</c>, and <c>find_motif_by_prosite</c>.</summary>
public record FindProteinMotifsResult(ProteinMotifMatchItem[] Items);

/// <summary>A hit of <c>scan_prosite_database</c>; <c>Start</c> and <c>End</c> are 0-based inclusive.</summary>
public record PrositeDatabaseHitItem(
    int Start,
    int End,
    string Sequence,
    string Accession,
    string Id,
    string Description,
    string Documentation,
    bool SkipFlag,
    double Score,
    double EValue)
{
    /// <summary>ps_scan <c>-b</c>: <c>(0)</c> or <c>(-1)</c> from the mini-profile of the pattern; <c>null</c> without evaluation.</summary>
    public string? LevelTag { get; init; }
}

/// <summary>
/// A profile hit of <c>scan_prosite_database</c>; <c>Start</c> and <c>End</c> are 0-based inclusive, profile positions 1-based.
/// </summary>
public record PrositeProfileHitItem(
    int Start,
    int End,
    string Sequence,
    string Accession,
    string Id,
    string Description,
    string Documentation,
    bool SkipFlag,
    int RawScore,
    double? NormalizedScore,
    int Level,
    string LevelTag,
    int ProfileStart,
    int ProfileEnd,
    string Alignment);

/// <summary>
/// Result of <c>scan_prosite_database</c>: hits in file order of the entries, and what was scanned. <c>ProfilesNotScanned</c>
/// counts the profiles left out by <c>scanProfiles=false</c> or <c>skipFrequent</c>.
/// </summary>
public record ScanPrositeDatabaseResult(
    int EntriesRead,
    int PatternsScanned,
    int FrequentPatternsSkipped,
    int ProfilesNotScanned,
    PrositeDatabaseHitItem[] Hits,
    int ProfilesScanned,
    PrositeProfileHitItem[] ProfileHits);

/// <summary>
/// A match of <c>scan_prosite_profile</c>; <c>Start</c> and <c>End</c> are 0-based inclusive, profile positions 1-based.
/// <c>Level</c> is the highest cut-off level reached, <c>null</c> when the match reaches none (possible with <c>rawCutOff</c>).
/// </summary>
public record PrositeProfileMatchItem(
    int Start,
    int End,
    string Sequence,
    int RawScore,
    double? NormalizedScore,
    int? Level,
    string LevelText,
    int ProfileStart,
    int ProfileEnd,
    string Alignment);

/// <summary>Result of <c>scan_prosite_profile</c>: the profile that was read and its matches by position.</summary>
public record ScanPrositeProfileResult(
    string Accession,
    string Id,
    string Description,
    int ProfileLength,
    bool Circular,
    PrositeProfileMatchItem[] Matches);

/// <summary>Result of <c>prosite_to_regex</c>.</summary>
public record PrositeRegexResult(string Regex);

/// <summary>Result of <c>prosite_expected_matches</c>.</summary>
public record PrositeExpectedMatchesResult(double ExpectedMatches);

/// <summary>Signal-peptide cleavage-site prediction (von Heijne 1986 weight-matrix method).</summary>
public record SignalPeptideResult(
    bool Found,
    int CleavagePosition,
    double Score,
    string SignalSequence,
    string WindowSequence,
    bool IsLikelySignalPeptide);

/// <summary>An accepted cleavage site; <c>CleavagePosition</c> is the 1-based first mature residue.</summary>
public record SignalPeptideCleavageSiteItem(int CleavagePosition, double Score, string SignalSequence, string WindowSequence);

/// <summary>Result of <c>find_signal_peptide_cleavage_sites</c>, best site first.</summary>
public record FindSignalPeptideCleavageSitesResult(SignalPeptideCleavageSiteItem[] Items);

/// <summary>A scored region (start, end, score) — used for TM helices and coiled-coils.</summary>
public record RegionScoreItem(int Start, int End, double Score)
{
    /// <summary>TopPred segments only: the score reaches the certain cutoff.</summary>
    public bool? IsCertain { get; init; }

    /// <summary>TopPred segments only: 1 for a certain segment, else (score − putative) / (certain − putative).</summary>
    public double? Probability { get; init; }
}

/// <summary>
/// Result of <c>predict_transmembrane_helices</c>: predicted segments and, with the TopPred method only, the ranked
/// topologies (null with Kyte-Doolittle).
/// </summary>
public record PredictTransmembraneHelicesResult(RegionScoreItem[] Items, MembraneTopologyItem[]? Topologies = null)
{
    /// <summary>TopPred only: number of topologies found, of which <see cref="Topologies"/> holds the best.</summary>
    public int? TopologyCount { get; init; }

    /// <summary>TopPred only: true when <see cref="Topologies"/> leaves some out.</summary>
    public bool? TopologiesTruncated { get; init; }
}

/// <summary>One TopPred topology; <c>NTerminus</c> is Cytoplasmic, Extracytoplasmic or Undecided.</summary>
public record MembraneTopologyItem(
    RegionScoreItem[] Segments,
    MembraneLoopItem[] Loops,
    int ChargeBias,
    string NTerminus,
    double CytExtDifference,
    int NTerminalChargeDifference,
    double Probability);

/// <summary>A loop of a TopPred topology: 0-based inclusive span, its Lys+Arg count and membrane side.</summary>
public record MembraneLoopItem(int Start, int End, int LysArgCount, string Side)
{
    /// <summary>Composition distance to cytoplasmic minus distance to extracytoplasmic domains; negative = cytoplasmic.</summary>
    public double CytExtDistance { get; init; }
}

/// <summary>Result of <c>predict_coiled_coils</c>.</summary>
public record PredictCoiledCoilsResult(RegionScoreItem[] Items);

/// <summary>COILS values of one residue; <c>HeptadPosition</c> is a-g, or x when no window scores the residue.</summary>
public record CoiledCoilResidueItem(int Position, string HeptadPosition, double Score, double Probability);

/// <summary>Result of <c>coiled_coil_profile</c>: one item per residue.</summary>
public record CoiledCoilProfileResult(CoiledCoilResidueItem[] Items);

/// <summary>A protein low-complexity region (SEG): 0-based inclusive span and minimum window complexity in bits/residue.</summary>
public record ProteinLowComplexityItem(int Start, int End, double Complexity);

/// <summary>Result of <c>find_protein_low_complexity_regions</c>.</summary>
public record FindProteinLowComplexityRegionsResult(ProteinLowComplexityItem[] Items);

/// <summary>A protein domain hit.</summary>
public record ProteinDomainItem(
    string Name,
    string Accession,
    int Start,
    int End,
    double Score,
    string Description);

/// <summary>Result of <c>find_protein_domains</c>.</summary>
public record FindProteinDomainsResult(ProteinDomainItem[] Items);

/// <summary>A profile-HMM domain hit: 0-based inclusive envelope, domain bit score and independent E-value.</summary>
public record ProteinDomainHmmItem(
    string Name,
    string Accession,
    int Start,
    int End,
    double Score,
    double EValue,
    string Description);

/// <summary>Result of <c>find_protein_domains_hmm</c>.</summary>
public record FindProteinDomainsHmmResult(ProteinDomainHmmItem[] Items);

/// <summary>A target sequence of <c>hmmsearch</c>.</summary>
public record HmmSearchTargetInput(string Name, string Sequence);

/// <summary>Result of <c>hmmsearch</c>: one item per profile, in file order.</summary>
public record HmmSearchToolResult(HmmSearchProfileItem[] Profiles);

/// <summary>Search result of one profile with the search-space sizes behind its E-values.</summary>
public record HmmSearchProfileItem(
    string Name,
    string Accession,
    string Description,
    int Length,
    double Z,
    double DomZ,
    HmmSearchHitItem[] Hits);

/// <summary>A reported sequence; <c>UnreportedDomains</c> counts the domains below the domain threshold.</summary>
public record HmmSearchHitItem(
    string Name,
    double EValue,
    double Score,
    double Bias,
    bool Included,
    HmmSearchDomainItem[] Domains,
    int UnreportedDomains);

/// <summary>A reported domain; all coordinates are 1-based inclusive, as HMMER prints them.</summary>
public record HmmSearchDomainItem(
    int EnvelopeFrom,
    int EnvelopeTo,
    int AlignmentFrom,
    int AlignmentTo,
    int HmmFrom,
    int HmmTo,
    double Score,
    double Bias,
    double ConditionalEValue,
    double IndependentEValue,
    bool Included,
    string StatePath,
    string AlignedTarget);

/// <summary>Result of <c>hmmalign</c>: the profile and one item per input sequence, in input order.</summary>
public record HmmAlignToolResult(
    string Name,
    string Accession,
    string Description,
    int Length,
    HmmAlignItem[] Sequences);

/// <summary>A sequence of <c>hmmalign</c>; <c>Alignment</c> is null when no path of the profile can emit the sequence.</summary>
public record HmmAlignItem(string Name, HmmAlignment? Alignment);

/// <summary>Whole-sequence alignment to the profile; all coordinates are 1-based inclusive.</summary>
public record HmmAlignment(
    int AlignmentStart,
    int AlignmentEnd,
    int HmmFrom,
    int HmmTo,
    string StatePath,
    string AlignedTarget,
    string PosteriorProbabilities,
    string MatchColumns);

// ================================
// SequenceComplexity Results
// ================================

/// <summary>Sliding-window complexity point.</summary>
public record ComplexityPointItem(
    int Position,
    double ShannonEntropy,
    double LinguisticComplexity,
    int WindowStart,
    int WindowEnd);

/// <summary>Result of <c>windowed_complexity</c>.</summary>
public record WindowedComplexityResult(ComplexityPointItem[] Items);

/// <summary>A low-complexity DNA region (entropy-based).</summary>
public record DnaLowComplexityItem(int Start, int End, int Length, double MinEntropy, string Sequence);

/// <summary>Result of <c>find_low_complexity_regions</c> (DNA).</summary>
public record FindLowComplexityRegionsResult(DnaLowComplexityItem[] Items);

/// <summary>Result of <c>dust_score</c>.</summary>
public record DustScoreResult(double Score);

/// <summary>Result of <c>mask_low_complexity</c>.</summary>
public record MaskLowComplexityResult(string Masked);

/// <summary>Result of <c>compression_ratio</c>.</summary>
public record CompressionRatioResult(double Ratio);

/// <summary>A 0-based half-open [Start, End) low-complexity interval.</summary>
public record ComplexityIntervalItem(int Start, int End, int Length);

/// <summary>Result of <c>find_low_complexity_intervals</c>.</summary>
public record FindLowComplexityIntervalsResult(ComplexityIntervalItem[] Items);

/// <summary>Result of <c>longdust_score</c>: S_L(x) and the number of k-mer positions l(x).</summary>
public record LongdustScoreResult(double Score, int KmerPositions);

/// <summary>Result of <c>find_longdust_regions</c>.</summary>
public record FindLongdustRegionsResult(ComplexityIntervalItem[] Items);

/// <summary>Result of <c>lempel_ziv_complexity</c>.</summary>
public record LempelZivComplexityResult(int Complexity, double Normalized);

// ================================
// ComparativeGenomics Results
// ================================

/// <summary>Gene input for comparative analyses.</summary>
public record GeneInput(string Id, string GenomeId, int Start, int End, char Strand, string? Sequence = null);

/// <summary>A syntenic block between two genomes; <c>Identity</c> is the mean identity of its anchor ortholog pairs, null when no identities were given.</summary>
public record SyntenicBlockItem(
    string Genome1Id,
    int Start1,
    int End1,
    string Genome2Id,
    int Start2,
    int End2,
    bool IsInverted,
    int GeneCount,
    double? Identity,
    double Score = 0,
    double EValue = 0);

/// <summary>Result of <c>find_syntenic_blocks</c>.</summary>
public record FindSyntenicBlocksResult(SyntenicBlockItem[] Items, string? Visualization = null);

/// <summary>A synteny anchor: genome-1 gene id and genome-2 gene id.</summary>
public record GenePairInput(string Gene1Id, string Gene2Id);

/// <summary>An ortholog pair supplied to <c>compare_genomes</c>.</summary>
public record OrthologPairInput(
    string Gene1Id, string Gene2Id, double? Identity = null, double? Coverage = null, int? AlignmentLength = null);

/// <summary>Result of <c>find_paralogs</c>.</summary>
public record FindParalogsResult(OrthologPairItem[] Items);

/// <summary>A homology hit (one HSP, or the combined HSPs) of one query / subject pair (BLAST-tabular style values);
/// QueryStart / SubjectStart are 0-based.</summary>
public record HomologyHitItem(
    string QueryId,
    string SubjectId,
    double BitScore,
    double EValue,
    int QueryLength,
    int SubjectLength,
    int QueryMatchSpan,
    int SubjectMatchSpan,
    int QueryMatchLength,
    int SubjectMatchLength,
    int Identities,
    int AlignmentColumns,
    int? QueryStart = null,
    int? SubjectStart = null);

/// <summary>Result of <c>search_homology_hits</c>.</summary>
public record SearchHomologyHitsResult(HomologyHitItem[] Items);

/// <summary>A member of an InParanoid group.</summary>
public record InParalogItem(string GeneId, double Confidence);

/// <summary>An InParanoid ortholog group: seed pair, its score and the in-paralogs of both species.</summary>
public record InParanoidGroupItem(
    int Score, string SeedA, string SeedB, InParalogItem[] MembersA, InParalogItem[] MembersB);

/// <summary>Result of <c>find_inparanoid_groups</c>.</summary>
public record FindInParanoidGroupsResult(InParanoidGroupItem[] Items);

/// <summary>An ortholog gene pair.</summary>
public record OrthologPairItem(
    string Gene1Id,
    string Gene2Id,
    double Identity,
    double Coverage,
    int AlignmentLength);

/// <summary>Result of <c>find_orthologs</c>.</summary>
public record FindOrthologsResult(OrthologPairItem[] Items);

/// <summary>Result of <c>find_reciprocal_best_hits</c>.</summary>
public record FindReciprocalBestHitsResult(OrthologPairItem[] Items);

/// <summary>A genome rearrangement event (type as string: Inversion, Translocation, Transposition, Fusion, Fission, Deletion, Insertion).</summary>
public record RearrangementEventItem(
    string Type,
    string GenomeId,
    int Position,
    int Length,
    string? TargetPosition);

/// <summary>Result of <c>detect_rearrangements</c>.</summary>
public record DetectRearrangementsResult(RearrangementEventItem[] Items, double BreakpointDistance = 0);

/// <summary>A gene of an intermediate genome of a DCJ scenario: genome-2 gene id and strand ("+" or "-").</summary>
public record DcjGeneItem(string GeneId, string Strand);

/// <summary>A chromosome of an intermediate genome of a DCJ scenario.</summary>
public record DcjChromosomeItem(DcjGeneItem[] Genes, bool IsCircular);

/// <summary>
/// One DCJ operation: type (Inversion, Translocation, Fusion, Fission, Circularization, Linearization, Excision,
/// Integration, CircularFusion, CircularFission, and with indels Deletion, Insertion), adjacencies / telomeres cut and
/// joined, the genome after it, and the genes removed or added by a Deletion / Insertion (else null).
/// </summary>
public record DcjOperationItem(
    string Type, string[] Cut, string[] Joined, DcjChromosomeItem[] Genome, DcjGeneItem[]? Segment = null);

/// <summary>Result of <c>dcj_distance</c>; <c>Scenario</c> is null unless requested.</summary>
public record DcjDistanceResult(int Distance, DcjOperationItem[]? Scenario = null);

/// <summary>Result of <c>compare_genomes</c>.</summary>
public record CompareGenomesResult(
    SyntenicBlockItem[] SyntenicBlocks,
    OrthologPairItem[] Orthologs,
    RearrangementEventItem[] Rearrangements,
    double OverallSynteny,
    int ConservedGenes,
    int GenomeSpecificGenes1,
    int GenomeSpecificGenes2);

/// <summary>Conservation of one gene; <c>Searches</c> are ProteinVsProteins, GeneVsGenome, ProteinVsGenome.</summary>
public record GeneConservationItem(string GeneId, bool Conserved, string[] Searches);

/// <summary>Result of <c>find_conserved_genes</c>.</summary>
public record FindConservedGenesResult(GeneConservationItem[] Items, int ConservedGenes);

/// <summary>
/// One reversal of a sorting scenario: 0-based inclusive positions of the inverted segment (on a circular genome it
/// wraps when <c>End &lt; Start</c>) and the gene order after it (signed ids for a signed genome).
/// </summary>
public record ReversalItem(int Start, int End, int[] Genome);

/// <summary>
/// Result of <c>reversal_distance</c>; <c>Scenario</c> is null unless requested, the bounds are null unless
/// <c>boundsOnly</c> (then <c>Distance</c> is the upper bound).
/// </summary>
public record ReversalDistanceResult(
    int Distance,
    ReversalItem[]? Scenario = null,
    int? LowerBound = null,
    int? UpperBound = null,
    bool? IsExact = null,
    int? BreakpointLowerBound = null);

/// <summary>Result of <c>find_conserved_clusters</c>: each cluster is a list of ortholog-group IDs.</summary>
public record FindConservedClustersResult(string[][] Clusters);

/// <summary>Result of <c>calculate_ani</c>.</summary>
public record AniResult(double Ani);

/// <summary>A dot-plot match coordinate.</summary>
public record DotPlotPoint(int X, int Y);

/// <summary>A diagonal segment of a windowed-score dot plot (0-based start pair and length).</summary>
public record DotPlotSegmentItem(int X, int Y, int Length);

/// <summary>Result of <c>generate_dot_plot</c>; <c>Segments</c> is set only in the windowed-score mode.</summary>
public record GenerateDotPlotResult(DotPlotPoint[] Points, DotPlotSegmentItem[]? Segments = null);

// ================================
// DisorderPredictor Results
// ================================

/// <summary>Per-residue disorder prediction.</summary>
public record DisorderResiduePredictionItem(int Position, char Residue, double DisorderScore, bool IsDisordered);

/// <summary>Contiguous disordered region.</summary>
public record DisorderRegionItem(int Start, int End, double MeanScore, string RegionType, double ScoreMargin = 0, string Flavor = "");

/// <summary>Result of <c>predict_disorder</c>.</summary>
public record PredictDisorderResult(
    string Sequence,
    DisorderResiduePredictionItem[] ResiduePredictions,
    DisorderRegionItem[] DisorderedRegions,
    double OverallDisorderContent,
    double MeanDisorderScore);

/// <summary>SEG low-complexity region item; <c>Complexity</c> = Shannon entropy (bits/residue) of the whole segment (the <c>complexity=</c> value of the seg header).</summary>
public record SegRegionItem(int Start, int End, double Complexity);

/// <summary>Result of <c>predict_low_complexity_seg</c>.</summary>
public record PredictLowComplexitySegResult(SegRegionItem[] Items);

/// <summary>Predicted MoRF (Molecular Recognition Feature) item.</summary>
public record MorfItem(int Start, int End, double Score);

/// <summary>Result of <c>predict_morfs</c>.</summary>
public record PredictMorfsResult(MorfItem[] Items);

/// <summary>Result of <c>classify_disorder_flavor</c>.</summary>
public record ClassifyDisorderFlavorResult(string Flavor);

/// <summary>A residue span, 0-based inclusive.</summary>
public record DisorderSpanItem(int Start, int End);

/// <summary>MobiDB-lite disorder-flavor sub-region.</summary>
public record DisorderFlavorSubregionItem(int Start, int End, string Flavor);

/// <summary>Result of <c>disorder_flavor_subregions</c>.</summary>
public record DisorderFlavorSubregionsResult(DisorderSpanItem[] DisorderedRegions, DisorderFlavorSubregionItem[] Subregions);

/// <summary>Per-residue scores (<c>predict_iupred2_long</c>, <c>predict_anchor2</c>).</summary>
public record ResidueScoresResult(double[] Scores);

/// <summary>Per-residue metapredict scores and the published default disorder threshold of the network generation.</summary>
public record MetapredictResult(double[] Scores, double DefaultThreshold);

/// <summary>Result of <c>predict_disorder_domains</c>: the decomposed scores, the smoothed score behind the boundaries, the disordered regions and folded domains (0-based, half-open) and the threshold used.</summary>
public record DisorderDomainsToolResult(double[] Scores, double[] SmoothedScores, DisorderSpanItem[] Disordered, DisorderSpanItem[] Folded, double Threshold);

/// <summary>Result of <c>predict_plddt</c>: per-residue values and the scale they are on ("pLDDT 0-100", "pLDDT fraction 0-1" or "disorder score 0-1").</summary>
public record PlddtResult(double[] Scores, string Scale);

/// <summary>Result of <c>predict_foldindex</c>: the window, the FoldIndex of the window centred on each residue (null where the window does not fit) and the unfolded regions (runs of negative values; 0-based, half-open).</summary>
public record FoldIndexToolResult(int Window, double?[] Scores, DisorderSpanItem[] Unfolded);

/// <summary>One compositional-bias region of <c>predict_compositional_bias_flps</c> (fLPS row; 1-based inclusive positions of the analysed residues).</summary>
public record CompositionalBiasRegionItem(
    int Start, int End, int ResidueCount, double Log10PValue, double PValue, string Signature, double SumLog10PValue,
    int CoreStart, int CoreEnd, string Core, string NTermContext, string Sequence, string CTermContext);

/// <summary>fLPS result of one sequence: SINGLE, MULTIPLE and WHOLE biases.</summary>
public record CompositionalBiasSequenceItem(
    string Name, int Length, CompositionalBiasRegionItem[] Single, CompositionalBiasRegionItem[] Multiple, CompositionalBiasRegionItem[] Whole);

/// <summary>Result of <c>predict_compositional_bias_flps</c>: the sequences and the text fLPS would print for them in the chosen format.</summary>
public record CompositionalBiasToolResult(CompositionalBiasSequenceItem[] Sequences, string Output);

/// <summary>Result of <c>predict_isunstruct</c>: per-residue probability of being unstructured, the 'P' (tag pattern) flags and the program's state call (probability above 0.5).</summary>
public record IsUnstructToolResult(double[] Probabilities, bool[] InPattern, bool[] Unstructured);

/// <summary>One DynaMine prediction: the type name, the window of the model used and the per-residue values.</summary>
public record DynaMineTrackItem(string Type, int Window, double[] Values);

/// <summary>Result of <c>predict_dynamine</c>: one track per requested prediction type.</summary>
public record DynaMineToolResult(DynaMineTrackItem[] Tracks);

/// <summary>Result of <c>predict_ronn</c>: per-residue probability of disorder, the call (score rounded to two decimals above 0.5) and the disordered regions (0-based, half-open).</summary>
public record RonnToolResult(double[] Scores, bool[] Disordered, DisorderSpanItem[] Regions);

/// <summary>Result of <c>predict_metapredict_all</c>: the five outputs of metapredict <c>predict_all</c> (pLDDT as 0-1 fractions).</summary>
public record MetapredictAllToolResult(double[] PlddtV1, double[] PlddtV2, double[] DisorderV1, double[] DisorderV2, double[] DisorderV3);

/// <summary>Result of <c>percent_disorder</c>: the percentage (0-100, 3 decimals), the threshold used and the mode.</summary>
public record PercentDisorderToolResult(double Percent, double Threshold, string Mode);

/// <summary>One record of a metapredict FASTA batch: the header, the converted sequence and the per-residue values.</summary>
public record MetapredictFastaItem(string Header, string Sequence, double[] Scores);

/// <summary>Result of <c>predict_disorder_metapredict_fasta</c> / <c>predict_plddt_fasta</c>: the records in file order and the scale of the values.</summary>
public record MetapredictFastaResult(MetapredictFastaItem[] Records, string Scale);

/// <summary>Result of <c>predict_espritz</c>: per-residue ESpritz scores, the MobiDB-lite threshold of the flavour and the states (score above the threshold).</summary>
public record EspritzResult(string Flavor, double[] Scores, double Threshold, bool[] States);

/// <summary>Result of <c>predict_efoldmine</c>: per-residue early-folding probability, the threshold of the reference and the calls (probability at or above the threshold).</summary>
public record EFoldMineToolResult(double[] Scores, double Threshold, bool[] EarlyFolding);

/// <summary>Result of <c>predict_psipred_single</c>: the states (C / H / E) and the three class probabilities per residue.</summary>
public record PsipredToolResult(string Sequence, string States, double[] Coil, double[] Helix, double[] Strand);

/// <summary>Result of <c>predict_disopred3</c>: the DISOPRED 3.1 components and final disorder / protein-binding calls per residue (see <c>DisorderPredictor.Disopred3Result</c>).</summary>
public record Disopred3ToolResult(string Sequence, double[] Disopred2Score, double[] Disopred2SmoothedScore, bool[] Disopred2Disordered, double[] NeuralNetworkScore,
    int[] NearestNeighbourScore, double[] DisorderScore, bool[] Disordered, double?[] ProteinBindingScore, string ProteinBindingStates);

/// <summary>Result of <c>predict_iupred2_glob</c> / <c>predict_iupred3_glob</c>: scores and globular domains (0-based inclusive).</summary>
public record IupredGlobToolResult(double[] Scores, DisorderSpanItem[] Domains);

/// <summary>Result of <c>predict_iupred3_redox</c>: redox (reduced-state) profile and redox-sensitive regions.</summary>
public record IupredRedoxToolResult(double[] RedoxScores, DisorderSpanItem[] Regions);

/// <summary>Result of <c>predict_disembl</c>.</summary>
public record DisEmblToolResult(double[] HotLoops, double[] Remark465);

/// <summary>Result of <c>predict_mobidb_lite_consensus</c>.</summary>
public record MobiDbLiteConsensusToolResult(
    double[] Agreement, int PredictorsUsed, string States, DisorderSpanItem[] Regions, DisorderFlavorSubregionItem[] Subregions);

/// <summary>Result of <c>disorder_propensity</c>.</summary>
public record DisorderPropensityResult(double Propensity);

/// <summary>Result of <c>is_disorder_promoting</c>.</summary>
public record IsDisorderPromotingResult(bool Result);

// ================================
// GcSkewCalculator Results
// ================================

/// <summary>Result of <c>gc_skew</c>.</summary>
public record GcSkewResult(double GcSkew);

/// <summary>Result of <c>at_skew</c>.</summary>
public record AtSkewResult(double AtSkew);

/// <summary>A windowed GC skew point.</summary>
public record GcSkewPointItem(int Position, double GcSkew, int WindowStart, int WindowEnd);

/// <summary>Result of <c>windowed_gc_skew</c>.</summary>
public record WindowedGcSkewResult(GcSkewPointItem[] Items);

/// <summary>A cumulative GC skew point.</summary>
public record CumulativeGcSkewPointItem(int Position, double GcSkew, double CumulativeGcSkew);

/// <summary>Result of <c>cumulative_gc_skew</c>.</summary>
public record CumulativeGcSkewResult(CumulativeGcSkewPointItem[] Items);

/// <summary>A windowed GC content point.</summary>
public record GcContentPointItem(int Position, double GcContent, int WindowStart, int WindowEnd);

/// <summary>Result of <c>predict_replication_origin</c>.</summary>
public record PredictReplicationOriginResult(
    int PredictedOrigin,
    int PredictedTerminus,
    double OriginSkew,
    double TerminusSkew,
    bool IsSignificant)
{
    /// <summary>All prefix indices minimizing the cumulative skew (Rosalind BA1F answer), ascending.</summary>
    public int[] OriginPositions { get; init; } = [];

    /// <summary>All prefix indices maximizing the cumulative skew, ascending.</summary>
    public int[] TerminusPositions { get; init; } = [];

    /// <summary>SkewIT Skew Index (when <c>skewIndexWindow</c> is given); null when not requested or
    /// when SkewIT's skewi.py reports no value for the sequence.</summary>
    public double? SkewIndex { get; init; }
}

/// <summary>Result of <c>analyze_gc_content</c>.</summary>
public record AnalyzeGcContentResult(
    double OverallGcContent,
    double OverallGcSkew,
    double OverallAtSkew,
    double GcContentVariance,
    double GcSkewVariance,
    GcSkewPointItem[] WindowedGcSkew,
    GcContentPointItem[] WindowedGcContent,
    int SequenceLength);

// ================================
// RnaSecondaryStructure Results
// ================================

/// <summary>RNA base pair (renamed to avoid colliding with source <c>BasePair</c> nested record).</summary>
public record BasePairItem(int Position1, int Position2, char Base1, char Base2, string Type);

/// <summary>Bare base-pair coordinate (used by <c>parse_dot_bracket</c>).</summary>
public record BasePairCoord(int Position1, int Position2);

/// <summary>RNA stem (helix region).</summary>
public record StemItem(
    int Start5Prime,
    int End5Prime,
    int Start3Prime,
    int End3Prime,
    int Length,
    BasePairItem[] BasePairs,
    double FreeEnergy);

/// <summary>RNA loop region.</summary>
public record LoopItem(string Type, int Start, int End, int Size, string Sequence);

/// <summary>RNA stem-loop (hairpin) item.</summary>
public record StemLoopItem(
    int Start,
    int End,
    StemItem Stem,
    LoopItem Loop,
    double TotalFreeEnergy,
    string DotBracketNotation);

/// <summary>RNA pseudoknot item.</summary>
public record PseudoknotItem(int Start1, int End1, int Start2, int End2, BasePairItem[] CrossingPairs);

/// <summary>Result of <c>can_pair</c>.</summary>
public record CanPairResult(bool Result);

/// <summary>Result of <c>base_pair_type</c>; <c>Type</c> is null if bases cannot pair.</summary>
public record BasePairTypeResult(string? Type);

/// <summary>Result of <c>rna_complement_base</c>.</summary>
public record RnaComplementBaseResult(char Complement);

/// <summary>Result of <c>find_stem_loops</c>.</summary>
public record FindStemLoopsResult(StemLoopItem[] Items);

/// <summary>Result of <c>stem_energy</c>.</summary>
public record StemEnergyResult(double Energy);

/// <summary>Result of <c>terminal_mismatch_energy</c>.</summary>
public record TerminalMismatchEnergyResult(double Energy);

/// <summary>Result of <c>dangling_end_energy</c>.</summary>
public record DanglingEndEnergyResult(double Energy);

/// <summary>Result of <c>hairpin_loop_energy</c>.</summary>
public record HairpinLoopEnergyResult(double Energy);

/// <summary>Result of <c>internal_loop_energy</c>.</summary>
public record InternalLoopEnergyResult(double Energy);

/// <summary>Result of <c>bulge_loop_energy</c>.</summary>
public record BulgeLoopEnergyResult(double Energy);

/// <summary>Result of <c>multibranch_loop_energy</c>.</summary>
public record MultibranchLoopEnergyResult(double Energy);

/// <summary>Result of <c>flush_coaxial_stacking</c>.</summary>
public record FlushCoaxialStackingResult(double Energy);

/// <summary>Result of <c>mismatch_coaxial_stacking</c>.</summary>
public record MismatchCoaxialStackingResult(double Energy);

/// <summary>Result of <c>minimum_free_energy</c>.</summary>
public record MinimumFreeEnergyResult(double Mfe);

/// <summary>Result of <c>rna_structure_energy</c>: free energy of the given structure (kcal/mol).</summary>
public record RnaStructureEnergyResult(double Energy);

/// <summary>Result of <c>rna_mfe_structure</c>: MFE dot-bracket, base pairs and free energy (kcal/mol).</summary>
public record RnaMfeStructureResult(
    string Sequence,
    string DotBracket,
    BasePairItem[] BasePairs,
    double MinimumFreeEnergy);

/// <summary>
/// Result of <c>rna_pseudoknot_structure</c>: dot-bracket (crossing helices on further bracket families), base pairs,
/// free energy (kcal/mol, pknotsRG pseudoknot terms over Turner 2004) and whether a pseudoknot is present.
/// </summary>
public record RnaPseudoknotStructureResult(
    string Sequence,
    string DotBracket,
    BasePairItem[] BasePairs,
    double FreeEnergy,
    bool HasPseudoknot);

/// <summary>One base-pair probability of <c>rna_partition_function</c> (0-based positions, Position1 &lt; Position2).</summary>
public record PairProbabilityItem(int Position1, int Position2, double Probability);

/// <summary>
/// Result of <c>rna_partition_function</c>. <c>PartitionFunction</c> is null when Z exceeds the double range (use
/// <c>LogPartitionFunction</c>, always finite).
/// </summary>
public record RnaPartitionFunctionResult(
    double? PartitionFunction,
    double LogPartitionFunction,
    double EnsembleFreeEnergy,
    PairProbabilityItem[] BasePairProbabilities,
    double[] UnpairedProbabilities,
    string MfeStructure,
    double MfeFreeEnergy,
    double MfeProbability,
    double EnsembleDiversity,
    string CentroidStructure,
    double Temperature);

/// <summary>
/// Result of <c>rna_region_accessibility</c>: <c>UnpairedProbability</c> = Z_open/Z, <c>OpeningEnergy</c> = −RT ln P (kcal/mol;
/// null when P is 0).
/// </summary>
public record RnaRegionAccessibilityResult(
    int WindowStart,
    int WindowEnd,
    int WindowLength,
    double UnpairedProbability,
    double? OpeningEnergy,
    double Temperature);

/// <summary>
/// Result of <c>rna_windowed_accessibility</c> (RNAplfold): <c>UnpairedProbabilities[y][u − 1]</c> is the window-averaged probability that
/// the u-nucleotide region ending at 0-based position y is unpaired (null where u &gt; y + 1); <c>WindowSize</c> / <c>MaxBasePairSpan</c>
/// are the effective (clamped) W and L.
/// </summary>
public record RnaWindowedAccessibilityResult(
    int WindowSize,
    int MaxBasePairSpan,
    int MaxUnpairedLength,
    double Temperature,
    double?[][] UnpairedProbabilities,
    PairProbabilityItem[] BasePairProbabilities);

/// <summary>Result of <c>predict_rna_structure</c>.</summary>
public record PredictRnaStructureResult(
    string Sequence,
    string DotBracket,
    BasePairItem[] BasePairs,
    StemLoopItem[] StemLoops,
    PseudoknotItem[] Pseudoknots,
    double MinimumFreeEnergy);

/// <summary>Result of <c>detect_pseudoknots</c>.</summary>
public record DetectPseudoknotsResult(PseudoknotItem[] Items);

/// <summary>Result of <c>pseudoknot_orders</c>: per-pair pseudoknot order (index-aligned with the input),
/// the dot-bracket-letter string by order, and the ViennaRNA <c>vrna_db_from_ptable</c> rendering.</summary>
public record PseudoknotOrdersResult(int[] Orders, string OrderDotBracket, string DotBracket, int MinimumLayers, int[] MinimumLayerAssignment);

/// <summary>Result of <c>parse_dot_bracket</c>.</summary>
public record ParseDotBracketResult(BasePairCoord[] Pairs);

/// <summary>Result of <c>validate_dot_bracket</c>.</summary>
public record ValidateDotBracketResult(bool Result);

/// <summary>Result of <c>rna_to_dot_bracket</c>.</summary>
public record RnaToDotBracketResult(string DotBracket);

/// <summary>Result of <c>rna_structure_probability</c>.</summary>
public record RnaStructureProbabilityResult(double Probability);

/// <summary>Result of <c>generate_random_rna</c>.</summary>
public record GenerateRandomRnaResult(string Sequence);

/// <summary>Inverted-repeat item for RNA structure (antiparallel complementary regions).</summary>
public record FindRnaInvertedRepeatsItem(int Start1, int End1, int Start2, int End2, int Length);

/// <summary>Result of <c>find_rna_inverted_repeats</c>.</summary>
public record FindRnaInvertedRepeatsResult(FindRnaInvertedRepeatsItem[] Items);

/// <summary>One window of <c>rna_window_mfe</c>: 0-based start, length and the window's MFE (kcal/mol).</summary>
public record RnaWindowMfeItem(int Start, int Length, double FreeEnergy);

/// <summary>Result of <c>rna_window_mfe</c>; <c>Truncated</c> is true when more windows exist beyond <c>maxWindows</c>.</summary>
public record RnaWindowMfeResult(RnaWindowMfeItem[] Windows, bool Truncated);

/// <summary>Result of <c>rna_loop_energy</c>: free energy (kcal/mol) of the degree-2 loop closed by the given pair.</summary>
public record RnaLoopEnergyResult(double Energy);
