using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

/// <summary>
/// Provides algorithms for structural variant detection and analysis.
/// </summary>
public static class StructuralVariantAnalyzer
{
    #region Constants

    // Default anomaly cutoff in units of insert-size standard deviation. A read pair is flagged
    // discordant-by-span when its insert size falls outside mean ± cutoff·sd.
    // Source: BreakDancer README (-c, default 3); Fan et al. 2014 (Curr Protoc Bioinformatics) "3 s.d.".
    private const double DefaultInsertSizeCutoffSd = 3.0;

    // Default minimum number of supporting read pairs required to report an SV.
    // Source: BreakDancer README (-r minimum number of read pairs to establish a connection, default 2).
    private const int DefaultMinSupport = 2;

    // BreakDancerMax defaults (genome/breakdancer, src/lib/common/Options.cpp): -s minimum length of an
    // anchoring region (7), -x maximum haploid sequence coverage of a region (1000), -y output score (30).
    private const int DefaultMinRegionLength = 7;
    private const double MaxRegionSequenceCoverage = 1000;
    private const int DefaultMinScore = 30;
    private const int MaxScore = 99;
    private const double MinLogFisherPValue = -99; // BreakDancer LZERO
    private const int MinDerivedWindow = 50;       // BamConfig: max(window, 50)

    // SURVIVOR merge: two breakends describe the same event when they are within 1000 bp.
    private const int DefaultBreakendMergeDistance = 1000;

    // SVTyper (Chiang et al. 2015) bayes_gt: probability of an alternate-supporting read for the genotypes
    // 0/0, 0/1, 1/1; duplications are non-destructive and use their own vector. GQ is capped at 200.
    private static readonly double[] AltReadProbability = { 1e-3, 0.5, 0.9 };
    private static readonly double[] AltReadProbabilityDuplication = { 1e-2, 0.2, 1.0 / 3.0 };
    private const double MaxGenotypeQuality = 200;

    // Default position tolerance (bases) within which split-read junctions are clustered into one
    // breakpoint. Source: ClipCrop (Suzuki et al. 2011) — breakpoints are "clustered within 5-base
    // differences"; mapping imprecision spreads a single breakpoint across nearby positions.
    private const int DefaultBreakpointClusterTolerance = 5;

    // Default minimum number of supporting split reads required to report a breakpoint.
    // Source: SoftSearch (Hart et al. 2013) — "A putative breakpoint is defined when there is at
    // least x soft-clipped reads beginning at position y"; the configurable minimum, set here to 2
    // to match the sibling read-pair support default (BreakDancer -r = 2).
    private const int DefaultBreakpointMinSupport = 2;

    // Diploid copy-number baseline (reference ploidy). CNVkit converts a log2 ratio to absolute copy
    // number as CN = ploidy · 2^log2; for a diploid genome "the absolute copy number is calculated as
    // 2 * 2^(log2 value)". Source: CNVkit calling docs / cnvlib/call.py `_log2_ratio_to_absolute_pure`.
    private const int DiploidPloidy = 2;

    // Default read-depth window size (positions per window). Read depth is summarised over
    // non-overlapping fixed-size windows. Yoon et al. (2009) used 100-bp windows; the size is a
    // parameter and 100 is the literature default. Source: Yoon et al. 2009, Genome Research 19(9).
    private const int DefaultCnvWindowSize = 100;

    #endregion

    #region Records and Types

    /// <summary>
    /// Types of structural variants.
    /// </summary>
    public enum SVType
    {
        Deletion,
        Duplication,
        Inversion,
        Insertion,
        Translocation,
        ComplexRearrangement,
        CopyNumberVariation
    }

    /// <summary>
    /// Represents a structural variant.
    /// </summary>
    public readonly record struct StructuralVariant(
        string Id,
        string Chromosome,
        int Start,
        int End,
        SVType Type,
        int Length,
        double Quality,
        int SupportingReads,
        string? InsertedSequence)
    {
        /// <summary>
        /// Chromosome of the second breakend (where <see cref="End"/> lies) of an interchromosomal event;
        /// <see langword="null"/> when both ends are on <see cref="Chromosome"/>.
        /// </summary>
        public string? Chromosome2 { get; init; }

        /// <summary>
        /// Paired-end size estimate of BreakDancer (output column 8): mean |insert size| of the supporting
        /// pairs minus the library mean (negative for insertions); <see langword="null"/> when the call was
        /// not made from read pairs.
        /// </summary>
        public int? SizeEstimate { get; init; }
    }

    /// <summary>
    /// One paired-end library for multi-library SV detection (a BreakDancer library entry).
    /// </summary>
    public readonly record struct PairedEndLibrary(
        IEnumerable<(string ReadId, string Chr1, int Pos1, char Strand1, string Chr2, int Pos2, char Strand2, int InsertSize)> ReadPairs,
        int MeanInsertSize,
        int InsertSizeStdDev,
        bool MatePair = false);

    /// <summary>
    /// Represents a breakpoint.
    /// </summary>
    public readonly record struct Breakpoint(
        string Chromosome1,
        int Position1,
        char Strand1,
        string Chromosome2,
        int Position2,
        char Strand2,
        int SupportingReads,
        double Quality);

    /// <summary>
    /// Represents copy number segment.
    /// </summary>
    public readonly record struct CopyNumberSegment(
        string Chromosome,
        int Start,
        int End,
        double LogRatio,
        int CopyNumber,
        double BAlleleFrequency,
        int ProbeCount);

    /// <summary>
    /// Represents a read pair signature.
    /// </summary>
    public readonly record struct ReadPairSignature(
        string ReadId,
        string Chromosome1,
        int Position1,
        char Strand1,
        string Chromosome2,
        int Position2,
        char Strand2,
        int InsertSize,
        bool IsDiscordant);

    /// <summary>
    /// Represents a split read.
    /// </summary>
    public readonly record struct SplitRead(
        string ReadId,
        string Chromosome,
        int PrimaryPosition,
        int SupplementaryPosition,
        int ClipLength,
        string ClippedSequence);

    /// <summary>
    /// Represents SV annotation.
    /// </summary>
    public readonly record struct SVAnnotation(
        string SVId,
        IReadOnlyList<string> AffectedGenes,
        IReadOnlyList<string> AffectedExons,
        string FunctionalImpact,
        double PopulationFrequency,
        bool IsPathogenic)
    {
        private readonly IReadOnlyList<VariantAnnotator.ConsequenceType>? _consequences;

        /// <summary>Sequence Ontology consequences (VEP terms) over all genes, most severe first.</summary>
        public IReadOnlyList<VariantAnnotator.ConsequenceType> Consequences
        {
            get => _consequences ?? Array.Empty<VariantAnnotator.ConsequenceType>();
            init => _consequences = value;
        }
    }

    #endregion

    #region Read Pair Analysis

    /// <summary>
    /// Identifies discordant (anomalous) read pairs from paired-end mappings.
    /// </summary>
    /// <remarks>
    /// The pair classes are those of BreakDancerMax (Chen et al. 2009; <c>IlluminaPEReadClassifier</c>):
    /// interchromosomal mapping, both mates on the same strand, everted (reverse-forward) mates, or
    /// forward-reverse mates whose |insert size| lies outside mean ± <paramref name="cutoffSd"/>·sd. The two
    /// mates may be given in either order; they are ordered by coordinate before the orientation is read.
    /// </remarks>
    /// <param name="readPairs">Mapped read pairs (mate coordinates, strands, signed or absolute insert size).</param>
    /// <param name="expectedInsertSize">Mean library insert size.</param>
    /// <param name="insertSizeStdDev">Library insert-size standard deviation.</param>
    /// <param name="cutoffSd">Anomaly cutoff in units of standard deviation (BreakDancer -c, default 3).</param>
    /// <param name="maxInsertSize">Upper bound above which a pair is returned even when inside the cutoff.</param>
    /// <param name="matePairLibrary">
    /// True for an outward-facing (mate-pair) library: both strands are inverted before classification, so that
    /// reverse-forward is the concordant orientation (DELLY, Rausch et al. 2012: signatures are relative to
    /// the default library orientation).
    /// </param>
    public static IEnumerable<ReadPairSignature> FindDiscordantPairs(
        IEnumerable<(string ReadId, string Chr1, int Pos1, char Strand1, string Chr2, int Pos2, char Strand2, int InsertSize)> readPairs,
        int expectedInsertSize = 400,
        int insertSizeStdDev = 50,
        double cutoffSd = DefaultInsertSizeCutoffSd,
        int maxInsertSize = 10000,
        bool matePairLibrary = false)
    {
        ArgumentNullException.ThrowIfNull(readPairs);
        return FindDiscordantPairsCore(readPairs, expectedInsertSize, insertSizeStdDev, cutoffSd, maxInsertSize, matePairLibrary);
    }

    private static IEnumerable<ReadPairSignature> FindDiscordantPairsCore(
        IEnumerable<(string ReadId, string Chr1, int Pos1, char Strand1, string Chr2, int Pos2, char Strand2, int InsertSize)> readPairs,
        int expectedInsertSize,
        int insertSizeStdDev,
        double cutoffSd,
        int maxInsertSize,
        bool matePairLibrary)
    {
        foreach (var (readId, chr1, pos1, strand1, chr2, pos2, strand2, insertSize) in readPairs)
        {
            var pair = new ReadPairSignature(readId, chr1, pos1, strand1, chr2, pos2, strand2, insertSize, IsDiscordant: true);
            bool anomalous = Signature(pair, expectedInsertSize, insertSizeStdDev, cutoffSd, matePairLibrary).HasValue;

            if (anomalous || Math.Abs((long)insertSize) > maxInsertSize)
                yield return pair;
        }
    }

    /// <summary>
    /// Orders the two mates of a pair by (chromosome, position); at equal coordinates the forward mate is first.
    /// </summary>
    private static (string Chr1, int Pos1, char Strand1, string Chr2, int Pos2, char Strand2) OrderMates(ReadPairSignature p)
    {
        int c = string.CompareOrdinal(p.Chromosome1, p.Chromosome2);
        if (c == 0)
            c = p.Position1.CompareTo(p.Position2);
        bool swap = c > 0 || (c == 0 && p.Strand1 == '-' && p.Strand2 == '+');

        return swap
            ? (p.Chromosome2, p.Position2, p.Strand2, p.Chromosome1, p.Position1, p.Strand1)
            : (p.Chromosome1, p.Position1, p.Strand1, p.Chromosome2, p.Position2, p.Strand2);
    }

    /// <summary>The anomalous signature of a pair, or null when the pair is concordant.</summary>
    private static SVType? Signature(
        ReadPairSignature pair, int expectedInsertSize, int insertSizeStdDev, double cutoffSd, bool matePairLibrary)
    {
        var m = OrderMates(pair);

        // Interchromosomal: linking signature (Medvedev et al. 2009; BreakDancer ARP_CTX).
        if (m.Chr1 != m.Chr2)
            return SVType.Translocation;

        // Same-strand mates (BreakDancer ARP_FF / ARP_RR): inversion.
        if (m.Strand1 == m.Strand2)
            return SVType.Inversion;

        // Everted relative to the library orientation: leftmost mate reversed for a forward-reverse
        // library (BreakDancer ARP_RF) → tandem-duplication signature (DELLY, LUMPY, Manta).
        char libraryLeftStrand = matePairLibrary ? '-' : '+';
        if (m.Strand1 != libraryLeftStrand)
            return SVType.Duplication;

        long span = Math.Abs((long)pair.InsertSize);
        if (span > expectedInsertSize + cutoffSd * insertSizeStdDev)
            return SVType.Deletion;       // BreakDancer ARP_LARGE_INSERT
        if (span < expectedInsertSize - cutoffSd * insertSizeStdDev)
            return SVType.Insertion;      // BreakDancer ARP_SMALL_INSERT

        return null;
    }

    /// <summary>
    /// Classifies a read-pair signature into a structural-variant type using the paired-end mapping (PEM)
    /// signatures of Medvedev, Stanciu &amp; Brudno (2009), in the decision order of BreakDancerMax.
    /// </summary>
    /// <remarks>
    /// <list type="number">
    /// <item>mates on different chromosomes → <see cref="SVType.Translocation"/>;</item>
    /// <item>same strand → <see cref="SVType.Inversion"/>;</item>
    /// <item>everted (leftmost mate on the '−' strand for a forward-reverse library) → <see cref="SVType.Duplication"/>;</item>
    /// <item>|insert size| &gt; mean + c·sd → <see cref="SVType.Deletion"/>;</item>
    /// <item>|insert size| &lt; mean − c·sd → <see cref="SVType.Insertion"/>;</item>
    /// <item>otherwise (concordant; e.g. a pair returned only because of the maximum-insert guard) →
    /// <see cref="SVType.ComplexRearrangement"/>.</item>
    /// </list>
    /// The result does not depend on which mate is listed first.
    /// </remarks>
    /// <param name="pair">A read-pair signature (typically one flagged by <see cref="FindDiscordantPairs"/>).</param>
    /// <param name="expectedInsertSize">Mean library insert size.</param>
    /// <param name="insertSizeStdDev">Library insert-size standard deviation.</param>
    /// <param name="cutoffSd">Anomaly cutoff in units of standard deviation (default 3).</param>
    /// <param name="matePairLibrary">True for an outward-facing (mate-pair) library.</param>
    public static SVType ClassifySV(
        ReadPairSignature pair,
        int expectedInsertSize = 400,
        int insertSizeStdDev = 50,
        double cutoffSd = DefaultInsertSizeCutoffSd,
        bool matePairLibrary = false) =>
        Signature(pair, expectedInsertSize, insertSizeStdDev, cutoffSd, matePairLibrary)
        ?? SVType.ComplexRearrangement;

    /// <summary>
    /// Detects structural variants from the paired-end mappings of one library with the BreakDancerMax
    /// algorithm (Chen et al. 2009). This is the canonical SV-detection entry point.
    /// </summary>
    /// <remarks>
    /// Port of BreakDancerMax (genome/breakdancer: <c>BreakDancer.cpp</c>, <c>ReadRegionData.cpp</c>,
    /// <c>SvBuilder.cpp</c>, <c>BamSummary.cpp</c>):
    /// <list type="number">
    /// <item>both mates of every anomalous pair are sorted by position and cut into regions where the gap to
    /// the previous anomalous read exceeds the window d; a region shorter than <paramref name="minRegionLength"/>
    /// + 1 bases (or above 1000x coverage) is discarded;</item>
    /// <item>two regions (or one region with itself) joined by at least <paramref name="minSupport"/> pairs
    /// give a candidate; its type is the majority signature, which must itself have that support;</item>
    /// <item>the score is Q = min(99, round(−10·log10 P(X &gt; k))), X ~ Poisson(λ), λ = (total region size) ×
    /// (reads of that signature in the library / covered reference length); candidates with
    /// Q ≤ <paramref name="minScore"/> are not reported.</item>
    /// </list>
    /// Positions are the input coordinates: Start/End are the facing edges of the two regions (the breakpoints
    /// lie within them), Length is |size estimate| for deletions and insertions, End − Start for duplications and
    /// inversions and 0 for translocations. Mapping qualities are not part of the input, so the caller filters
    /// reads (BreakDancer -q 35); the whole read set is analysed in one pass (BreakDancer flushes every
    /// -b 100 regions to save memory).
    /// </remarks>
    /// <param name="readPairs">All mapped read pairs of the library, concordant ones included (they set the background).</param>
    /// <param name="expectedInsertSize">Mean library insert size.</param>
    /// <param name="insertSizeStdDev">Library insert-size standard deviation.</param>
    /// <param name="cutoffSd">Anomaly cutoff in units of standard deviation (-c, default 3).</param>
    /// <param name="clusterDistance">
    /// Window d. When null, BreakDancer's value: max(mean − 2·readLength, 50), lowered to (covered reference
    /// length / number of insert-size-anomalous reads), or to 50 when there are none.
    /// </param>
    /// <param name="minSupport">Minimum supporting read pairs (-r, default 2).</param>
    /// <param name="minScore">Only calls with a score above this are reported (-y, default 30); negative keeps all.</param>
    /// <param name="readLength">Read length, used for the window, coverage filter and coordinate padding; 0 if unknown.</param>
    /// <param name="coveredReferenceLength">
    /// Length of reference covered by the library. When null it is derived as BreakDancer does: the sum over
    /// chromosomes of the distance between the first and last read. Supply it when the input is a subset.
    /// </param>
    /// <param name="minRegionLength">Minimum region length (-s, default 7).</param>
    /// <param name="matePairLibrary">True for an outward-facing (mate-pair) library.</param>
    public static IEnumerable<StructuralVariant> DetectSVs(
        IEnumerable<(string ReadId, string Chr1, int Pos1, char Strand1, string Chr2, int Pos2, char Strand2, int InsertSize)> readPairs,
        int expectedInsertSize = 400,
        int insertSizeStdDev = 50,
        double cutoffSd = DefaultInsertSizeCutoffSd,
        int? clusterDistance = null,
        int minSupport = DefaultMinSupport,
        int minScore = DefaultMinScore,
        int readLength = 0,
        long? coveredReferenceLength = null,
        int minRegionLength = DefaultMinRegionLength,
        bool matePairLibrary = false)
    {
        ArgumentNullException.ThrowIfNull(readPairs);

        return DetectSVs(
            new[] { new PairedEndLibrary(readPairs, expectedInsertSize, insertSizeStdDev, matePairLibrary) },
            cutoffSd, clusterDistance, minSupport, minScore, readLength, coveredReferenceLength, minRegionLength);
    }

    /// <summary>
    /// BreakDancerMax detection over several libraries analysed jointly: each library has its own insert-size
    /// cutoffs and background, and the per-library Poisson log P-values are added (or combined with Fisher's
    /// method when <paramref name="useFisher"/>).
    /// </summary>
    /// <param name="libraries">Libraries (read pairs with their insert-size statistics).</param>
    /// <param name="cutoffSd">Anomaly cutoff in units of standard deviation.</param>
    /// <param name="clusterDistance">Window d; null derives it as BreakDancer does.</param>
    /// <param name="minSupport">Minimum supporting read pairs.</param>
    /// <param name="minScore">Only calls with a score above this are reported; negative keeps all.</param>
    /// <param name="readLength">Read length; 0 if unknown.</param>
    /// <param name="coveredReferenceLength">Covered reference length; null derives it (maximum over libraries).</param>
    /// <param name="minRegionLength">Minimum anchoring-region length.</param>
    /// <param name="useFisher">Combine the libraries' P-values with Fisher's method.</param>
    public static IEnumerable<StructuralVariant> DetectSVs(
        IReadOnlyList<PairedEndLibrary> libraries,
        double cutoffSd = DefaultInsertSizeCutoffSd,
        int? clusterDistance = null,
        int minSupport = DefaultMinSupport,
        int minScore = DefaultMinScore,
        int readLength = 0,
        long? coveredReferenceLength = null,
        int minRegionLength = DefaultMinRegionLength,
        bool useFisher = false)
    {
        ArgumentNullException.ThrowIfNull(libraries);
        ArgumentOutOfRangeException.ThrowIfNegative(readLength);

        var anomalous = new List<AnomalousPair>();
        var stats = new LibraryStatistics[libraries.Count];
        long derivedLength = 0;

        for (int lib = 0; lib < libraries.Count; lib++)
        {
            var library = libraries[lib];
            if (library.ReadPairs is null)
                throw new ArgumentException("A library has no read pairs.", nameof(libraries));
            stats[lib] = new LibraryStatistics(library.MeanInsertSize);
            var span = new Dictionary<string, (int Min, int Max)>(StringComparer.Ordinal);

            foreach (var (readId, chr1, pos1, strand1, chr2, pos2, strand2, insertSize) in library.ReadPairs)
            {
                Cover(span, chr1, pos1);
                Cover(span, chr2, pos2);

                var pair = new ReadPairSignature(readId, chr1, pos1, strand1, chr2, pos2, strand2, insertSize, true);
                var signature = Signature(pair, library.MeanInsertSize, library.InsertSizeStdDev, cutoffSd, library.MatePair);
                if (signature is { } type)
                {
                    anomalous.Add(new AnomalousPair(pair, type, lib));
                    stats[lib].ReadsByType[(int)type] += 2; // both mates are reads of this class
                }
            }

            derivedLength = Math.Max(derivedLength, span.Values.Sum(v => (long)v.Max - v.Min));
        }

        long covered = Math.Max(1, coveredReferenceLength ?? derivedLength);
        int window = clusterDistance ?? DeriveWindow(libraries, stats, covered, readLength);

        return BreakDancerCalls(anomalous, stats, covered, window, minSupport, minScore, readLength, minRegionLength, useFisher);

        static void Cover(Dictionary<string, (int Min, int Max)> span, string chromosome, int position)
        {
            span[chromosome] = span.TryGetValue(chromosome, out var v)
                ? (Math.Min(v.Min, position), Math.Max(v.Max, position))
                : (position, position);
        }
    }

    /// <summary>
    /// Clusters discordant read pairs into SV candidates with the BreakDancerMax region-linking algorithm
    /// (see <see cref="DetectSVs(IEnumerable{ValueTuple{string, string, int, char, string, int, char, int}}, int, int, double, int?, int, int, int, long?, int, bool)"/>).
    /// </summary>
    /// <remarks>
    /// Pairs that are concordant for the given library statistics are ignored. Because only discordant pairs
    /// are supplied, the Poisson background of the score is known only if
    /// <paramref name="coveredReferenceLength"/> is given (otherwise it is derived from these pairs, which
    /// understates the score); therefore no score filter is applied unless <paramref name="minScore"/> ≥ 0.
    /// </remarks>
    public static IEnumerable<StructuralVariant> ClusterDiscordantPairs(
        IEnumerable<ReadPairSignature> discordantPairs,
        int clusterDistance = 500,
        int minSupport = DefaultMinSupport,
        int expectedInsertSize = 400,
        int insertSizeStdDev = 50,
        double cutoffSd = DefaultInsertSizeCutoffSd,
        int minScore = -1,
        int readLength = 0,
        long? coveredReferenceLength = null,
        int minRegionLength = DefaultMinRegionLength,
        bool matePairLibrary = false)
    {
        ArgumentNullException.ThrowIfNull(discordantPairs);
        ArgumentOutOfRangeException.ThrowIfNegative(readLength);

        var libraries = new[]
        {
            new PairedEndLibrary(
                discordantPairs.Select(p => (p.ReadId, p.Chromosome1, p.Position1, p.Strand1,
                    p.Chromosome2, p.Position2, p.Strand2, p.InsertSize)),
                expectedInsertSize, insertSizeStdDev, matePairLibrary)
        };

        return DetectSVs(libraries, cutoffSd, clusterDistance, minSupport, minScore, readLength,
            coveredReferenceLength, minRegionLength);
    }

    private readonly record struct AnomalousPair(ReadPairSignature Pair, SVType Type, int Library);

    private sealed class LibraryStatistics(int meanInsertSize)
    {
        public int MeanInsertSize { get; } = meanInsertSize;

        /// <summary>Number of anomalous reads (two per pair) per <see cref="SVType"/>.</summary>
        public long[] ReadsByType { get; } = new long[Enum.GetValues<SVType>().Length];
    }

    private sealed record Region(string Chromosome, int Start, int End, List<int> PairIndices);

    // Tie order of the majority signature: BreakDancer's ReadFlag enumeration
    // (ARP_FF, ARP_LARGE_INSERT, ARP_SMALL_INSERT, ARP_RF, …, ARP_CTX); max_element takes the first maximum.
    private static readonly SVType[] SignatureOrder =
        { SVType.Inversion, SVType.Deletion, SVType.Insertion, SVType.Duplication, SVType.Translocation };

    private static int DeriveWindow(
        IReadOnlyList<PairedEndLibrary> libraries, LibraryStatistics[] stats, long covered, int readLength)
    {
        long window = 100_000_000;
        foreach (var library in libraries)
            window = Math.Min(window, library.MeanInsertSize - 2L * readLength);
        window = Math.Max(window, MinDerivedWindow);

        foreach (var library in stats)
        {
            long discrepant = library.ReadsByType[(int)SVType.Deletion] + library.ReadsByType[(int)SVType.Insertion];
            window = Math.Min(window, discrepant > 0 ? covered / discrepant : MinDerivedWindow);
        }

        return (int)window;
    }

    private static IEnumerable<StructuralVariant> BreakDancerCalls(
        List<AnomalousPair> pairs,
        LibraryStatistics[] stats,
        long covered,
        int window,
        int minSupport,
        int minScore,
        int readLength,
        int minRegionLength,
        bool useFisher)
    {
        // 1. Regions: maximal runs of anomalous reads whose consecutive gap is at most the window.
        var reads = pairs
            .SelectMany((p, i) => new[]
            {
                (Chromosome: p.Pair.Chromosome1, Position: p.Pair.Position1, Pair: i),
                (Chromosome: p.Pair.Chromosome2, Position: p.Pair.Position2, Pair: i)
            })
            .OrderBy(r => r.Chromosome, StringComparer.Ordinal)
            .ThenBy(r => r.Position)
            .ToList();

        var regions = new List<Region>();
        var linked = new List<int>[pairs.Count]; // regions holding each pair's two reads

        int first = 0;
        for (int i = 1; i <= reads.Count; i++)
        {
            if (i < reads.Count && reads[i].Chromosome == reads[i - 1].Chromosome &&
                (long)reads[i].Position - reads[i - 1].Position <= window)
                continue;

            int count = i - first;
            int start = reads[first].Position;
            int end = reads[i - 1].Position;
            double coverage = (double)(count - 1) * readLength /
                              ((double)end - start + 1 + (count > 1 ? readLength : 0));

            if ((long)end - start > minRegionLength && coverage < MaxRegionSequenceCoverage)
            {
                var indices = new List<int>(count);
                for (int j = first; j < i; j++)
                {
                    indices.Add(reads[j].Pair);
                    (linked[reads[j].Pair] ??= new List<int>(2)).Add(regions.Count);
                }

                // BreakDancer keeps a region's reads only when there are at least minSupport of them.
                if (count < minSupport)
                    indices.Clear();
                regions.Add(new Region(reads[first].Chromosome, start, end, indices));
            }
            else
            {
                // Rejected region: its pairs can no longer link to a region seen before.
                for (int j = first; j < i; j++)
                    linked[reads[j].Pair] = null!;
            }

            first = i;
        }

        // 2. Graph of regions, edge weight = number of pairs joining them.
        var graph = new SortedDictionary<int, SortedDictionary<int, int>>();
        foreach (var link in linked)
        {
            if (link is not { Count: 2 })
                continue;

            AddEdge(link[0], link[1]);
            if (link[0] != link[1])
                AddEdge(link[1], link[0]);
        }

        void AddEdge(int from, int to)
        {
            if (!graph.TryGetValue(from, out var edges))
                graph[from] = edges = new SortedDictionary<int, int>();
            edges[to] = edges.GetValueOrDefault(to) + 1;
        }

        // 3. Traverse connected regions (BreakDancer::build_connection) and report candidates.
        int id = 1;
        foreach (int node in graph.Keys.ToList())
        {
            if (!graph.ContainsKey(node))
                continue;

            var tails = new List<int> { node };
            while (tails.Count > 0)
            {
                var next = new List<int>();
                foreach (int tail in tails)
                {
                    if (!graph.TryGetValue(tail, out var edges))
                        continue;

                    foreach (var (other, links) in edges.ToList())
                    {
                        edges.Remove(other);
                        if (links < minSupport)
                            continue;

                        if (other != tail && graph.TryGetValue(other, out var back))
                            back.Remove(tail);
                        next.Add(other);

                        var call = CallConnection(Math.Min(tail, other), Math.Max(tail, other));
                        if (call is { } sv)
                            yield return sv with { Id = $"SV{id++}" };
                    }

                    graph.Remove(tail);
                }

                tails = next;
            }
        }

        StructuralVariant? CallConnection(int a, int b)
        {
            var members = a == b ? new[] { regions[a] } : new[] { regions[a], regions[b] };

            // Pairs whose two reads are both in these regions.
            var seen = new HashSet<int>();
            var support = new List<int>();
            foreach (int index in members.SelectMany(r => r.PairIndices))
            {
                if (!seen.Add(index))
                    support.Add(index);
            }

            var paired = support.ToHashSet();
            foreach (var region in members)
                region.PairIndices.RemoveAll(paired.Contains);

            if (support.Count < minSupport)
                return null;

            var byType = support.ToLookup(i => pairs[i].Type);
            SVType type = SignatureOrder[0];
            foreach (var candidate in SignatureOrder)
            {
                if (byType[candidate].Count() > byType[type].Count())
                    type = candidate;
            }

            int typeCount = byType[type].Count();
            if (typeCount < minSupport)
                return null;

            var perLibrary = byType[type]
                .GroupBy(i => pairs[i].Library)
                .OrderBy(g => g.Key)
                .Select(g => (Library: stats[g.Key], Pairs: g.Count(),
                    Span: g.Sum(i => Math.Abs((long)pairs[i].Pair.InsertSize))))
                .ToList();

            int totalRegionSize = members.Sum(r => r.End - r.Start + 1);
            int score = ConnectionScore(totalRegionSize, type, perLibrary.Select(l => (l.Library, l.Pairs)).ToList(), covered, useFisher);
            if (score <= minScore)
                return null;

            double difference = perLibrary.Sum(l => l.Span - (double)l.Pairs * l.Library.MeanInsertSize);
            int sizeEstimate = (int)(difference / typeCount + 0.5);

            var (position1, position2) = Coordinates(type, members);
            bool interchromosomal = members[0].Chromosome != members[^1].Chromosome;

            return new StructuralVariant(
                Id: "",
                Chromosome: members[0].Chromosome,
                Start: position1,
                End: position2,
                Type: type,
                Length: type switch
                {
                    SVType.Translocation => 0,
                    SVType.Deletion or SVType.Insertion => Math.Abs(sizeEstimate),
                    _ => Math.Abs(position2 - position1)
                },
                Quality: score,
                SupportingReads: typeCount,
                InsertedSequence: null)
            {
                Chromosome2 = interchromosomal ? members[^1].Chromosome : null,
                SizeEstimate = sizeEstimate
            };
        }

        // SvBuilder::SvBuilder coordinate rules (without the +1 of BreakDancer's 1-based output).
        (int, int) Coordinates(SVType type, Region[] members)
        {
            int padding = readLength > 0 ? readLength - 5 : 0;
            var (left, right) = (members[0], members[^1]);
            int position1 = left.Start;
            int position2 = left.End;

            if (members.Length == 2)
            {
                switch (type)
                {
                    case SVType.Duplication:
                        position2 = right.End + padding;
                        break;
                    case SVType.Inversion:
                        position1 = left.End;
                        position2 = right.End + padding;
                        break;
                    default:
                        position1 = left.End;
                        position2 = right.Start;
                        break;
                }
            }

            // "Extra padding to the start coordinates" (BreakDancer::process_sv), except for everted pairs.
            if (type != SVType.Duplication && (long)position1 + padding < position2)
                position1 += padding;

            return (position1, position2);
        }
    }

    /// <summary>BreakDancer <c>ComputeProbScore</c>: the Phred-scaled Poisson probability of the support.</summary>
    private static int ConnectionScore(
        int totalRegionSize,
        SVType type,
        IReadOnlyList<(LibraryStatistics Library, int Pairs)> libraries,
        long covered,
        bool useFisher)
    {
        double logP = 0;
        foreach (var (library, count) in libraries)
        {
            double lambda = Math.Max(1e-10, totalRegionSize * ((double)library.ReadsByType[(int)type] / covered));
            // P(X > k) for X ~ Poisson(lambda) is the regularised lower incomplete gamma P(k + 1, lambda).
            logP += Math.Log(StatisticsHelper.RegularizedGammaP(count + 1, lambda));
        }

        if (useFisher && logP < 0)
        {
            // Chi-square survival with 2n degrees of freedom at −2·logP is Q(n, −logP).
            double fisher = StatisticsHelper.RegularizedGammaQ(libraries.Count, -logP);
            logP = fisher > Math.Exp(MinLogFisherPValue) ? Math.Log(fisher) : MinLogFisherPValue;
        }

        double phred = -10 * logP / Math.Log(10);
        return phred > MaxScore ? MaxScore : (int)(phred + 0.5);
    }

    #endregion

    #region Split Read Analysis

    /// <summary>
    /// Identifies split reads from soft-clipped alignments.
    /// </summary>
    public static IEnumerable<SplitRead> FindSplitReads(
        IEnumerable<(string ReadId, string Chromosome, int Position, string Cigar, string Sequence)> alignments,
        int minClipLength = 20)
    {
        foreach (var (readId, chromosome, position, cigar, sequence) in alignments)
        {
            var clips = ParseSoftClips(cigar);

            foreach (var (_, clipLen, isLeft) in clips)
            {
                if (clipLen >= minClipLength)
                {
                    int clipStart = isLeft ? 0 : sequence.Length - clipLen;
                    string clippedSeq = sequence.Substring(clipStart, clipLen);

                    int suppPos = isLeft ? position : position + GetAlignedLength(cigar);

                    yield return new SplitRead(
                        ReadId: readId,
                        Chromosome: chromosome,
                        PrimaryPosition: position,
                        SupplementaryPosition: suppPos,
                        ClipLength: clipLen,
                        ClippedSequence: clippedSeq);
                }
            }
        }
    }

    private static List<(int Position, int Length, bool IsLeft)> ParseSoftClips(string cigar)
    {
        var clips = new List<(int, int, bool)>();
        int pos = 0;
        int numStart = 0;

        for (int i = 0; i < cigar.Length; i++)
        {
            if (char.IsDigit(cigar[i]))
            {
                if (numStart < 0)
                    numStart = i;
            }
            else
            {
                if (numStart >= 0)
                {
                    int len = int.Parse(cigar.Substring(numStart, i - numStart));

                    if (cigar[i] == 'S')
                    {
                        clips.Add((pos, len, pos == 0));
                    }
                    else if (cigar[i] == 'M' || cigar[i] == 'D' || cigar[i] == 'N')
                    {
                        pos += len;
                    }
                }
                numStart = -1;
            }
        }

        return clips;
    }

    private static int GetAlignedLength(string cigar)
    {
        int length = 0;
        int numStart = -1;

        for (int i = 0; i < cigar.Length; i++)
        {
            if (char.IsDigit(cigar[i]))
            {
                if (numStart < 0)
                    numStart = i;
            }
            else
            {
                if (numStart >= 0)
                {
                    int len = int.Parse(cigar.Substring(numStart, i - numStart));
                    if (cigar[i] == 'M' || cigar[i] == 'D' || cigar[i] == 'N')
                    {
                        length += len;
                    }
                }
                numStart = -1;
            }
        }

        return length;
    }

    /// <summary>
    /// Clusters split reads to identify breakpoints.
    /// </summary>
    public static IEnumerable<Breakpoint> ClusterSplitReads(
        IEnumerable<SplitRead> splitReads,
        int clusterDistance = 10,
        int minSupport = 2)
    {
        var reads = splitReads.OrderBy(r => r.Chromosome).ThenBy(r => r.PrimaryPosition).ToList();

        if (reads.Count == 0)
            yield break;

        var clusters = new List<List<SplitRead>>();
        var currentCluster = new List<SplitRead> { reads[0] };

        for (int i = 1; i < reads.Count; i++)
        {
            var prev = reads[i - 1];
            var curr = reads[i];

            bool sameCluster = prev.Chromosome == curr.Chromosome &&
                               Math.Abs(curr.PrimaryPosition - prev.PrimaryPosition) <= clusterDistance;

            if (sameCluster)
            {
                currentCluster.Add(curr);
            }
            else
            {
                if (currentCluster.Count >= minSupport)
                {
                    clusters.Add(currentCluster);
                }
                currentCluster = new List<SplitRead> { curr };
            }
        }

        if (currentCluster.Count >= minSupport)
        {
            clusters.Add(currentCluster);
        }

        foreach (var cluster in clusters)
        {
            int pos = (int)cluster.Average(r => r.PrimaryPosition);
            int suppPos = (int)cluster.Average(r => r.SupplementaryPosition);

            yield return new Breakpoint(
                Chromosome1: cluster[0].Chromosome,
                Position1: pos,
                Strand1: '+',
                Chromosome2: cluster[0].Chromosome,
                Position2: suppPos,
                Strand2: '-',
                SupportingReads: cluster.Count,
                Quality: Math.Min(cluster.Count * 15.0, 100.0));
        }
    }

    /// <summary>
    /// Detects structural-variant breakpoints from split (soft-clipped) reads. Each split read
    /// contributes its aligned/clipped junction coordinate (the single-base breakpoint, i.e. the
    /// "marginal point between a clipped sequence and matched sequence" of Suzuki et al. 2011);
    /// reads on the same chromosome whose junctions agree within <paramref name="clusterTolerance"/>
    /// are grouped, and a breakpoint is reported for every group meeting <paramref name="minSupport"/>.
    /// This is the canonical breakpoint-detection entry point.
    /// </summary>
    /// <remarks>
    /// Method (source-traceable):
    /// <list type="number">
    /// <item>The per-read breakpoint coordinate is <see cref="SplitRead.SupplementaryPosition"/>, the
    /// junction between aligned and clipped portions (ClipCrop, Suzuki et al. 2011; single-base
    /// resolution per Tattini et al. 2015).</item>
    /// <item>Junctions are sorted by chromosome then position and split into clusters whenever the gap
    /// to the previous junction exceeds <paramref name="clusterTolerance"/> or the chromosome changes
    /// (ClipCrop "clustered within 5-base differences"; SAM POS is per-contig).</item>
    /// <item>A cluster is reported only when it contains at least <paramref name="minSupport"/> reads,
    /// and its support count is the cluster size (SoftSearch, Hart et al. 2013: "at least x
    /// soft-clipped reads beginning at position y").</item>
    /// </list>
    /// The reported coordinate is the rounded mean of the member junctions (ASSUMPTION A1: the sources
    /// fix the junction and the tolerance window but not the summary statistic; the mean stays inside
    /// the same ≤ tolerance neighbourhood and does not change cluster membership or support).
    /// </remarks>
    /// <param name="splitReads">Split reads, each carrying its anchored position and junction coordinate.</param>
    /// <param name="clusterTolerance">Maximum junction-position gap (bases) to keep adjacent reads in one breakpoint (ClipCrop, default 5).</param>
    /// <param name="minSupport">Minimum supporting split reads to report a breakpoint (SoftSearch, default 2).</param>
    /// <exception cref="ArgumentNullException"><paramref name="splitReads"/> is null.</exception>
    public static IEnumerable<Breakpoint> FindBreakpoints(
        IEnumerable<SplitRead> splitReads,
        int clusterTolerance = DefaultBreakpointClusterTolerance,
        int minSupport = DefaultBreakpointMinSupport)
    {
        ArgumentNullException.ThrowIfNull(splitReads);

        return FindBreakpointsIterator(splitReads, clusterTolerance, minSupport);
    }

    private static IEnumerable<Breakpoint> FindBreakpointsIterator(
        IEnumerable<SplitRead> splitReads,
        int clusterTolerance,
        int minSupport)
    {
        // Sort by chromosome then by the junction coordinate so a single linear scan can group
        // adjacent junctions (ClipCrop: breakpoints are "sorted and clustered").
        var reads = splitReads
            .OrderBy(r => r.Chromosome, StringComparer.Ordinal)
            .ThenBy(r => r.SupplementaryPosition)
            .ToList();

        if (reads.Count == 0)
            yield break;

        var currentCluster = new List<SplitRead> { reads[0] };

        for (int i = 1; i < reads.Count; i++)
        {
            var prev = reads[i - 1];
            var curr = reads[i];

            // Same breakpoint iff same chromosome and junction within the tolerance window.
            // The gap is computed in 64-bit width: junctions are reference coordinates that
            // may span the full Int32 range, and an Int32 subtraction (or Math.Abs of
            // int.MinValue) would overflow and throw on extreme/opposite-sign coordinates.
            bool sameCluster =
                prev.Chromosome == curr.Chromosome &&
                Math.Abs((long)curr.SupplementaryPosition - prev.SupplementaryPosition) <= clusterTolerance;

            if (sameCluster)
            {
                currentCluster.Add(curr);
            }
            else
            {
                if (currentCluster.Count >= minSupport)
                    yield return CreateBreakpoint(currentCluster);

                currentCluster = new List<SplitRead> { curr };
            }
        }

        if (currentCluster.Count >= minSupport)
            yield return CreateBreakpoint(currentCluster);
    }

    private static Breakpoint CreateBreakpoint(List<SplitRead> cluster)
    {
        // Reported coordinate = rounded mean of member junctions (ASSUMPTION A1; sub-tolerance only).
        int position = (int)Math.Round(cluster.Average(r => (double)r.SupplementaryPosition));

        return new Breakpoint(
            Chromosome1: cluster[0].Chromosome,
            Position1: position,
            Strand1: '+',
            Chromosome2: cluster[0].Chromosome,
            Position2: position,
            Strand2: '-',
            SupportingReads: cluster.Count,
            Quality: Math.Min(cluster.Count * 15.0, 100.0));
    }

    /// <summary>
    /// Refines a candidate breakpoint region to its consensus single-base junction using the split
    /// reads whose junction falls inside the region. Returns the most frequently observed junction
    /// coordinate (the mode; ties broken by the rounded mean of the modal coordinates), or
    /// <see langword="null"/> when no split read supports the region.
    /// </summary>
    /// <remarks>
    /// Source-traceable: the breakpoint is the aligned/clipped junction (Suzuki et al. 2011); the
    /// junction shared by the most reads is the best single-base estimate (SoftSearch, Hart et al.
    /// 2013: a breakpoint is the position where soft-clipped reads accumulate). The region bounds are
    /// inclusive.
    /// </remarks>
    /// <param name="chromosome">Chromosome of the candidate region.</param>
    /// <param name="regionStart">Inclusive start of the candidate region (reference coordinate).</param>
    /// <param name="regionEnd">Inclusive end of the candidate region (reference coordinate).</param>
    /// <param name="splitReads">Split reads to draw junction support from.</param>
    /// <returns>The consensus junction coordinate, or null if no read's junction lies in the region.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="splitReads"/> is null.</exception>
    public static int? RefineBreakpoint(
        string chromosome,
        int regionStart,
        int regionEnd,
        IEnumerable<SplitRead> splitReads)
    {
        ArgumentNullException.ThrowIfNull(splitReads);

        var junctions = splitReads
            .Where(r => r.Chromosome == chromosome &&
                        r.SupplementaryPosition >= regionStart &&
                        r.SupplementaryPosition <= regionEnd)
            .Select(r => r.SupplementaryPosition)
            .ToList();

        if (junctions.Count == 0)
            return null;

        // Consensus = the junction supported by the most reads (mode). The position where clipped
        // reads accumulate is the breakpoint (SoftSearch, Hart et al. 2013).
        int maxCount = junctions
            .GroupBy(p => p)
            .Max(g => g.Count());

        var modalPositions = junctions
            .GroupBy(p => p)
            .Where(g => g.Count() == maxCount)
            .Select(g => g.Key)
            .ToList();

        // Single mode → that coordinate; tie → rounded mean of the tied modal coordinates (they are
        // already within the same support neighbourhood).
        return modalPositions.Count == 1
            ? modalPositions[0]
            : (int)Math.Round(modalPositions.Average(p => (double)p));
    }

    #endregion

    #region Copy Number Analysis

    /// <summary>
    /// Segments copy number data using circular binary segmentation-like approach.
    /// </summary>
    public static IEnumerable<CopyNumberSegment> SegmentCopyNumber(
        IEnumerable<(string Chromosome, int Position, double LogRatio, double BAF)> probes,
        double changeThreshold = 0.3,
        int minProbes = 5)
    {
        var probeList = probes.OrderBy(p => p.Chromosome).ThenBy(p => p.Position).ToList();

        if (probeList.Count == 0)
            yield break;

        var currentChrom = probeList[0].Chromosome;
        int segStart = probeList[0].Position;
        var segmentProbes = new List<(int Position, double LogRatio, double BAF)>
        {
            (probeList[0].Position, probeList[0].LogRatio, probeList[0].BAF)
        };

        for (int i = 1; i < probeList.Count; i++)
        {
            var probe = probeList[i];

            bool newSegment = probe.Chromosome != currentChrom;

            if (!newSegment && segmentProbes.Count >= minProbes)
            {
                double currentMean = segmentProbes.Average(p => p.LogRatio);
                if (Math.Abs(probe.LogRatio - currentMean) > changeThreshold)
                {
                    newSegment = true;
                }
            }

            if (newSegment)
            {
                if (segmentProbes.Count >= minProbes)
                {
                    yield return CreateSegment(currentChrom, segStart, segmentProbes);
                }

                currentChrom = probe.Chromosome;
                segStart = probe.Position;
                segmentProbes.Clear();
            }

            segmentProbes.Add((probe.Position, probe.LogRatio, probe.BAF));
        }

        if (segmentProbes.Count >= minProbes)
        {
            yield return CreateSegment(currentChrom, segStart, segmentProbes);
        }
    }

    private static CopyNumberSegment CreateSegment(
        string chromosome,
        int start,
        List<(int Position, double LogRatio, double BAF)> probes)
    {
        double meanLogR = probes.Average(p => p.LogRatio);
        double meanBAF = probes.Average(p => p.BAF);

        // Estimate copy number from log ratio (assuming diploid baseline)
        int copyNumber = (int)Math.Round(2 * Math.Pow(2, meanLogR));
        copyNumber = Math.Max(0, Math.Min(copyNumber, 10));

        return new CopyNumberSegment(
            Chromosome: chromosome,
            Start: start,
            End: probes[^1].Position,
            LogRatio: meanLogR,
            CopyNumber: copyNumber,
            BAlleleFrequency: meanBAF,
            ProbeCount: probes.Count);
    }

    /// <summary>
    /// Identifies copy number variants from segments.
    /// </summary>
    public static IEnumerable<StructuralVariant> IdentifyCNVs(
        IEnumerable<CopyNumberSegment> segments,
        int normalCopyNumber = 2,
        int minLength = 10000)
    {
        int id = 1;

        foreach (var segment in segments)
        {
            if (segment.CopyNumber == normalCopyNumber)
                continue;

            if (segment.End - segment.Start < minLength)
                continue;

            SVType type = segment.CopyNumber < normalCopyNumber
                ? SVType.Deletion
                : SVType.Duplication;

            yield return new StructuralVariant(
                Id: $"CNV{id++}",
                Chromosome: segment.Chromosome,
                Start: segment.Start,
                End: segment.End,
                Type: type,
                Length: segment.End - segment.Start,
                Quality: Math.Abs(segment.LogRatio) * 50,
                SupportingReads: segment.ProbeCount,
                InsertedSequence: null);
        }
    }

    #endregion

    #region Read-Depth CNV Detection (SV-CNV-001)

    /// <summary>
    /// Detects copy-number variation from per-position read depth using the read-depth-of-coverage
    /// model. The depth track is summarised into non-overlapping windows of
    /// <paramref name="windowSize"/> positions; each window's mean read depth is converted to a
    /// log2 ratio against a reference depth and then to an integer copy number. This is the canonical
    /// CNV entry point.
    /// </summary>
    /// <remarks>
    /// Source-traceable method:
    /// <list type="number">
    /// <item>Read depth is "counting the number of mapped reads in [fixed-size] windows" and is a
    /// quantitative measure of copy number — there is "a linear relationship between coverage and
    /// copy number" (Yoon et al. 2009, Genome Research 19(9):1586–1592). A trailing partial window
    /// is dropped so every reported window has exactly <paramref name="windowSize"/> positions.</item>
    /// <item>The reference (diploid baseline) depth is, when not supplied, the overall median of the
    /// non-zero window means, mirroring the overall median <c>m</c> of the Yoon GC-correction
    /// equation <c>r' = r·m/m_GC</c> (ASSUMPTION A1).</item>
    /// <item>The log2 ratio is <c>log2(windowMeanRD / referenceRD)</c> and the integer copy number is
    /// <c>round(ploidy · 2^log2)</c> — CNVkit <c>_log2_ratio_to_absolute_pure</c>: <c>n = r·2^v</c>;
    /// for a diploid genome "the absolute copy number is calculated as 2 * 2^(log2 value)".</item>
    /// <item>A window with zero read depth has an undefined ratio (<c>log2 0 = −∞</c>) and is reported
    /// as a no-call (excluded), not a finite call (Yoon RD = read count; CNVkit treats unusable
    /// signal as a no-call). Copy number is clamped to be non-negative (CNVkit <c>max(0, n)</c>).</item>
    /// </list>
    /// </remarks>
    /// <param name="depthData">Per-position read depth (mapped read count) along one contig, 0-based.</param>
    /// <param name="windowSize">Number of positions per non-overlapping window (Yoon et al. used 100).</param>
    /// <param name="referenceDepth">
    /// Reference (copy-number-neutral) mean read depth used as the log2 anchor. When
    /// <see langword="null"/>, the overall median of non-zero window means is used (ASSUMPTION A1).
    /// </param>
    /// <param name="chromosome">Contig label recorded on each emitted segment.</param>
    /// <returns>One <see cref="CopyNumberSegment"/> per full, non-zero-depth window, in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="depthData"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="windowSize"/> is not positive.</exception>
    public static IEnumerable<CopyNumberSegment> DetectCNV(
        IReadOnlyList<int> depthData,
        int windowSize = DefaultCnvWindowSize,
        double? referenceDepth = null,
        string chromosome = "chr1")
    {
        ArgumentNullException.ThrowIfNull(depthData);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(windowSize);

        return DetectCnvIterator(depthData, windowSize, referenceDepth, chromosome);
    }

    private static IEnumerable<CopyNumberSegment> DetectCnvIterator(
        IReadOnlyList<int> depthData,
        int windowSize,
        double? referenceDepth,
        string chromosome)
    {
        int windowCount = depthData.Count / windowSize;
        if (windowCount == 0)
            yield break;

        // Mean read depth per non-overlapping full window (Yoon et al. 2009: read counts per window).
        var windowMeans = new double[windowCount];
        for (int w = 0; w < windowCount; w++)
        {
            long sum = 0;
            int baseIndex = w * windowSize;
            for (int j = 0; j < windowSize; j++)
                sum += depthData[baseIndex + j];
            windowMeans[w] = (double)sum / windowSize;
        }

        // Reference depth: explicit value, or the overall median of non-zero window means
        // (Yoon overall-median baseline m; ASSUMPTION A1). A zero/absent reference means no call.
        double reference = referenceDepth ?? OverallMedianNonZero(windowMeans);
        if (reference <= 0)
            yield break;

        for (int w = 0; w < windowCount; w++)
        {
            double meanRd = windowMeans[w];

            // Zero-depth window: log2(0) is undefined (−∞) → no-call, not a finite call
            // (Yoon RD = read count; CNVkit no-call for unusable signal).
            if (meanRd <= 0)
                continue;

            double logRatio = Math.Log2(meanRd / reference);
            int copyNumber = LogRatioToCopyNumber(logRatio);

            yield return new CopyNumberSegment(
                Chromosome: chromosome,
                Start: w * windowSize,
                End: w * windowSize + windowSize - 1,
                LogRatio: logRatio,
                CopyNumber: copyNumber,
                BAlleleFrequency: double.NaN, // BAF requires allele-specific data, not provided here.
                ProbeCount: windowSize);
        }
    }

    /// <summary>
    /// Converts a sequence of per-window log2 ratios into copy-number segments, merging maximal runs
    /// of consecutive windows that share the same integer copy number. This is the segmentation
    /// variant of read-depth CNV calling: it consumes log2 ratios directly (e.g. from an external
    /// reference profile) rather than raw depth.
    /// </summary>
    /// <remarks>
    /// Each log2 ratio is converted with the same rule as <see cref="DetectCNV"/>
    /// (<c>CN = round(2 · 2^log2)</c>, CNVkit <c>_log2_ratio_to_absolute_pure</c>); adjacent windows
    /// with equal copy number are merged into one segment whose <see cref="CopyNumberSegment.LogRatio"/>
    /// is the mean of its members and whose <see cref="CopyNumberSegment.ProbeCount"/> is the number of
    /// merged windows. NaN log2 ratios are dropped (no-call). Coordinates are window indices.
    /// </remarks>
    /// <param name="logRatios">Per-window log2 ratios (window i covers coordinate i).</param>
    /// <param name="chromosome">Contig label recorded on each emitted segment.</param>
    /// <returns>Merged copy-number segments in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="logRatios"/> is null.</exception>
    public static IEnumerable<CopyNumberSegment> SegmentCopyNumber(
        IEnumerable<double> logRatios,
        string chromosome = "chr1")
    {
        ArgumentNullException.ThrowIfNull(logRatios);

        return SegmentCopyNumberIterator(logRatios, chromosome);
    }

    private static IEnumerable<CopyNumberSegment> SegmentCopyNumberIterator(
        IEnumerable<double> logRatios,
        string chromosome)
    {
        int index = 0;
        int? runCopyNumber = null;
        int runStart = 0;
        var runLogRatios = new List<double>();

        foreach (double logRatio in logRatios)
        {
            int position = index++;

            // NaN ratio → no usable signal → no-call window; it breaks the current run.
            if (double.IsNaN(logRatio))
            {
                if (runCopyNumber.HasValue)
                {
                    yield return BuildSegment(chromosome, runStart, position - 1, runLogRatios, runCopyNumber.Value);
                    runCopyNumber = null;
                    runLogRatios = new List<double>();
                }
                continue;
            }

            int copyNumber = LogRatioToCopyNumber(logRatio);

            if (runCopyNumber == copyNumber)
            {
                runLogRatios.Add(logRatio);
            }
            else
            {
                if (runCopyNumber.HasValue)
                    yield return BuildSegment(chromosome, runStart, position - 1, runLogRatios, runCopyNumber.Value);

                runCopyNumber = copyNumber;
                runStart = position;
                runLogRatios = new List<double> { logRatio };
            }
        }

        if (runCopyNumber.HasValue)
            yield return BuildSegment(chromosome, runStart, index - 1, runLogRatios, runCopyNumber.Value);
    }

    private static CopyNumberSegment BuildSegment(
        string chromosome, int start, int end, List<double> logRatios, int copyNumber) =>
        new(
            Chromosome: chromosome,
            Start: start,
            End: end,
            LogRatio: logRatios.Average(),
            CopyNumber: copyNumber,
            BAlleleFrequency: double.NaN,
            ProbeCount: logRatios.Count);

    /// <summary>
    /// Converts a log2 ratio to an integer copy number for a diploid genome:
    /// <c>round(ploidy · 2^log2)</c>, clamped to be non-negative.
    /// </summary>
    /// <remarks>
    /// CNVkit <c>_log2_ratio_to_absolute_pure</c>: <c>n = r · 2^v</c> (here r = ploidy = 2), rounded to
    /// the nearest integer; copy number is physically ≥ 0 (CNVkit <c>max(0, n)</c>). CNVkit's
    /// <c>do_call</c> rounds with NumPy's <c>ndarray.round()</c>, which uses round-half-to-even
    /// (banker's rounding: numpy.round(0.5)=0, numpy.round(2.5)=2), so the conversion here uses
    /// <see cref="MidpointRounding.ToEven"/> to match the reference implementation exactly at
    /// half-integer copy numbers.
    /// </remarks>
    private static int LogRatioToCopyNumber(double logRatio)
    {
        double copies = DiploidPloidy * Math.Pow(2, logRatio);
        int rounded = (int)Math.Round(copies, MidpointRounding.ToEven);
        return Math.Max(0, rounded);
    }

    /// <summary>
    /// Returns the median of the strictly positive (non-zero) values, or 0 when none are positive.
    /// </summary>
    /// <remarks>
    /// The reference baseline is the overall median <c>m</c> of windows (Yoon et al. 2009 GC-correction
    /// equation); zero-depth windows are no-calls and excluded from the baseline.
    /// </remarks>
    private static double OverallMedianNonZero(IReadOnlyList<double> values)
    {
        var positive = values.Where(v => v > 0).OrderBy(v => v).ToList();
        if (positive.Count == 0)
            return 0;

        int mid = positive.Count / 2;
        return positive.Count % 2 == 1
            ? positive[mid]
            : (positive[mid - 1] + positive[mid]) / 2.0;
    }

    #endregion

    #region SV Merging and Filtering

    /// <summary>
    /// Merges calls that describe the same event: same type and chromosome(s), with a reciprocal overlap of at
    /// least <paramref name="overlapFraction"/> (bedtools <c>intersect -f F -r</c>), or — for translocations,
    /// which have no interval — with both breakends within <paramref name="maxBreakendDistance"/> (SURVIVOR).
    /// </summary>
    /// <remarks>
    /// Calls are processed by position; each joins the first group whose seed (first member) it matches, else
    /// starts a group. Coordinates are closed intervals. The merged call keeps the seed's Id, spans the union,
    /// sums the supporting reads and takes the highest quality; a merged insertion keeps the largest length.
    /// </remarks>
    public static IEnumerable<StructuralVariant> MergeOverlappingSVs(
        IEnumerable<StructuralVariant> variants,
        double overlapFraction = 0.5,
        int maxBreakendDistance = DefaultBreakendMergeDistance)
    {
        ArgumentNullException.ThrowIfNull(variants);
        return MergeOverlappingSVsIterator(variants, overlapFraction, maxBreakendDistance);
    }

    private static IEnumerable<StructuralVariant> MergeOverlappingSVsIterator(
        IEnumerable<StructuralVariant> variants, double overlapFraction, int maxBreakendDistance)
    {
        var ordered = variants
            .OrderBy(v => v.Chromosome, StringComparer.Ordinal)
            .ThenBy(v => v.Start)
            .ThenBy(v => v.End);

        var groups = new List<(StructuralVariant Seed, StructuralVariant Merged)>();
        var open = new Dictionary<(string, string?, SVType), List<int>>();

        foreach (var sv in ordered)
        {
            var key = (sv.Chromosome, sv.Chromosome2, sv.Type);
            if (!open.TryGetValue(key, out var indices))
                open[key] = indices = new List<int>();

            int match = indices.FindIndex(i => SameEvent(groups[i].Seed, sv, overlapFraction, maxBreakendDistance));
            if (match < 0)
            {
                indices.Add(groups.Count);
                groups.Add((sv, sv));
                continue;
            }

            var (seed, merged) = groups[indices[match]];
            int start = Math.Min(merged.Start, sv.Start);
            int end = Math.Max(merged.End, sv.End);
            groups[indices[match]] = (seed, merged with
            {
                Start = start,
                End = end,
                Length = merged.Type switch
                {
                    SVType.Translocation => 0,
                    SVType.Insertion => Math.Max(merged.Length, sv.Length),
                    _ => end - start
                },
                Quality = Math.Max(merged.Quality, sv.Quality),
                SupportingReads = merged.SupportingReads + sv.SupportingReads,
                InsertedSequence = merged.InsertedSequence ?? sv.InsertedSequence
            });
        }

        foreach (var group in groups)
            yield return group.Merged;
    }

    private static bool SameEvent(StructuralVariant a, StructuralVariant b, double fraction, int breakendDistance)
    {
        if (a.Type == SVType.Translocation)
        {
            return Math.Abs((long)a.Start - b.Start) <= breakendDistance &&
                   Math.Abs((long)a.End - b.End) <= breakendDistance;
        }

        long overlap = Math.Min((long)a.End, b.End) - Math.Max((long)a.Start, b.Start) + 1;
        if (overlap <= 0)
            return false;

        return overlap >= fraction * ((long)a.End - a.Start + 1) &&
               overlap >= fraction * ((long)b.End - b.Start + 1);
    }

    /// <summary>
    /// Filters structural variants by quality, support and length. Translocations have no length and are not
    /// subjected to the length bounds (SURVIVOR <c>filter</c> does not assess the size of TRA/BND calls).
    /// </summary>
    public static IEnumerable<StructuralVariant> FilterSVs(
        IEnumerable<StructuralVariant> variants,
        double minQuality = 20,
        int minSupport = 2,
        int minLength = 50,
        int maxLength = 100_000_000)
    {
        ArgumentNullException.ThrowIfNull(variants);
        return variants.Where(v =>
            v.Quality >= minQuality &&
            v.SupportingReads >= minSupport &&
            (v.Type == SVType.Translocation || (v.Length >= minLength && v.Length <= maxLength)));
    }

    #endregion

    #region SV Annotation

    /// <summary>
    /// Annotates structural variants with the genes and exons they affect, with the Ensembl VEP
    /// structural-variant consequence terms and their IMPACT ratings.
    /// </summary>
    /// <remarks>
    /// Each gene is treated as one transcript with the given exons (coordinates inclusive). Terms follow the
    /// predicates of ensembl-variation <c>VariationEffect.pm</c> / <c>Constants.pm</c> (release 112):
    /// <list type="bullet">
    /// <item>deletion / duplication covering the whole gene → transcript_ablation / transcript_amplification;</item>
    /// <item>deletion removing exonic sequence otherwise → feature_truncation; a duplication or insertion lying
    /// wholly inside the gene and touching an exon → feature_elongation; a translocation breakend inside the
    /// gene → feature_truncation (chromosome_breakpoint);</item>
    /// <item>the two intronic bases at an internal exon boundary inside the event → splice_donor/acceptor_variant
    /// (deletions and duplications; donor/acceptor assume the forward strand as no strand is given);</item>
    /// <item>other overlaps → coding_sequence_variant (exonic) or intron_variant;</item>
    /// <item>no gene overlapped → intergenic_variant.</item>
    /// </list>
    /// FunctionalImpact is the IMPACT of the most severe term (HIGH / MODIFIER). IMPACT is not a clinical
    /// classification: pathogenicity (ACMG/ClinGen, Riggs et al. 2020) needs dosage-sensitivity and population
    /// data that are not inputs, so IsPathogenic is always false and PopulationFrequency 0 (not assessed).
    /// </remarks>
    public static IEnumerable<SVAnnotation> AnnotateSVs(
        IEnumerable<StructuralVariant> variants,
        IEnumerable<(string GeneId, string Chromosome, int Start, int End, IReadOnlyList<(int Start, int End)> Exons)> genes)
    {
        ArgumentNullException.ThrowIfNull(variants);
        ArgumentNullException.ThrowIfNull(genes);
        return AnnotateSVsIterator(variants, genes);
    }

    private static IEnumerable<SVAnnotation> AnnotateSVsIterator(
        IEnumerable<StructuralVariant> variants,
        IEnumerable<(string GeneId, string Chromosome, int Start, int End, IReadOnlyList<(int Start, int End)> Exons)> genes)
    {
        var geneList = genes.ToList();

        foreach (var sv in variants)
        {
            var affectedGenes = new List<string>();
            var affectedExons = new List<string>();
            var consequences = new HashSet<VariantAnnotator.ConsequenceType>();

            // An interchromosomal event consists of two breakends; every other event is one interval.
            var intervals = Breakends(sv);

            foreach (var gene in geneList)
            {
                var exons = gene.Exons ?? Array.Empty<(int Start, int End)>();
                bool hit = false;

                foreach (var (chromosome, start, end) in intervals)
                {
                    if (gene.Chromosome != chromosome || start > gene.End || end < gene.Start)
                        continue;

                    hit = true;
                    bool exonic = false;
                    for (int i = 0; i < exons.Count; i++)
                    {
                        if (start <= exons[i].End && end >= exons[i].Start)
                        {
                            exonic = true;
                            string name = $"{gene.GeneId}:exon{i + 1}";
                            if (!affectedExons.Contains(name))
                                affectedExons.Add(name);
                        }
                    }

                    AddGeneConsequences(sv.Type, start, end, gene.Start, gene.End, exons, exonic, consequences);
                }

                if (hit)
                    affectedGenes.Add(gene.GeneId);
            }

            if (affectedGenes.Count == 0)
                consequences.Add(VariantAnnotator.ConsequenceType.IntergenicVariant);

            var ordered = consequences.OrderBy(VariantAnnotator.GetConsequenceRank).ToList();

            yield return new SVAnnotation(
                SVId: sv.Id,
                AffectedGenes: affectedGenes,
                AffectedExons: affectedExons,
                FunctionalImpact: VariantAnnotator.GetImpactLevel(ordered[0]).ToString().ToUpperInvariant(),
                PopulationFrequency: 0, // not assessed: no population database
                IsPathogenic: false)    // not assessed: overlap does not determine pathogenicity
            {
                Consequences = ordered
            };
        }
    }

    /// <summary>The two breakends of a translocation, otherwise the variant's interval.</summary>
    private static (string Chromosome, int Start, int End)[] Breakends(StructuralVariant sv)
    {
        if (sv.Type != SVType.Translocation && sv.Chromosome2 is null)
            return new[] { (sv.Chromosome, sv.Start, sv.End) };

        return new[]
        {
            (sv.Chromosome, sv.Start, sv.Start),
            (sv.Chromosome2 ?? sv.Chromosome, sv.End, sv.End)
        };
    }

    private static void AddGeneConsequences(
        SVType type,
        int start,
        int end,
        int geneStart,
        int geneEnd,
        IReadOnlyList<(int Start, int End)> exons,
        bool exonic,
        HashSet<VariantAnnotator.ConsequenceType> consequences)
    {
        bool completeOverlap = start <= geneStart && end >= geneEnd;
        bool within = start >= geneStart && end <= geneEnd;
        var before = consequences.Count;

        if (type == SVType.Deletion && completeOverlap)
        {
            consequences.Add(VariantAnnotator.ConsequenceType.TranscriptAblation);
            return;
        }

        if (type == SVType.Duplication && completeOverlap)
        {
            consequences.Add(VariantAnnotator.ConsequenceType.TranscriptAmplification);
            return;
        }

        bool truncation = (type == SVType.Deletion && exonic) || type == SVType.Translocation;
        bool elongation = type is SVType.Duplication or SVType.Insertion && within && exonic;
        if (truncation)
            consequences.Add(VariantAnnotator.ConsequenceType.FeatureTruncation);
        if (elongation)
            consequences.Add(VariantAnnotator.ConsequenceType.FeatureElongation);

        bool intronic = false;
        if (exons.Count > 1)
        {
            var sorted = exons.OrderBy(e => e.Start).ToList();
            for (int i = 0; i + 1 < sorted.Count; i++)
            {
                int intronStart = sorted[i].End + 1;
                int intronEnd = sorted[i + 1].Start - 1;
                if (intronEnd < intronStart)
                    continue;

                intronic |= start <= intronEnd && end >= intronStart;

                if (type is SVType.Deletion or SVType.Duplication)
                {
                    if (start <= intronStart + 1 && end >= intronStart)
                        consequences.Add(VariantAnnotator.ConsequenceType.SpliceDonorVariant);
                    if (start <= intronEnd && end >= intronEnd - 1)
                        consequences.Add(VariantAnnotator.ConsequenceType.SpliceAcceptorVariant);
                }
            }
        }

        if (exonic && !truncation && !elongation)
            consequences.Add(VariantAnnotator.ConsequenceType.CodingSequenceVariant);
        if (intronic || (!exonic && consequences.Count == before))
            consequences.Add(VariantAnnotator.ConsequenceType.IntronVariant);
    }

    #endregion

    #region SV Genotyping

    /// <summary>
    /// Genotypes a structural variant from reference- and alternate-supporting read counts with the Bayesian
    /// genotyper of SVTyper (Chiang et al. 2015, <c>bayes_gt</c>).
    /// </summary>
    /// <remarks>
    /// For genotype g in {0/0, 0/1, 1/1}: log10 L(g) = log10 C(n, alt) + alt·log10 p_g + ref·log10(1 − p_g),
    /// n = ref + alt, p = (0.001, 0.5, 0.9), or (0.01, 0.2, 1/3) for duplications. The genotype is the most
    /// likely one and the quality is GQ = min(200, ⌊10·(log10 L(best) − log10 L(second))⌋).
    /// </remarks>
    /// <param name="sv">The variant (its type selects the duplication model).</param>
    /// <param name="refReads">Reads supporting the reference allele.</param>
    /// <param name="altReads">Reads supporting the variant allele.</param>
    /// <param name="totalReads">Reads at the locus; 0 gives "./.". Uninformative reads do not enter the likelihood.</param>
    /// <returns>Genotype ("0/0", "0/1", "1/1" or "./.") and genotype quality.</returns>
    /// <exception cref="ArgumentOutOfRangeException">A read count is negative.</exception>
    public static (string Genotype, double Quality) GenotypeSV(
        StructuralVariant sv,
        int refReads,
        int altReads,
        int totalReads)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(refReads);
        ArgumentOutOfRangeException.ThrowIfNegative(altReads);
        ArgumentOutOfRangeException.ThrowIfNegative(totalReads);

        if (totalReads == 0 || (long)refReads + altReads == 0)
            return ("./.", 0);

        var probabilities = sv.Type == SVType.Duplication ? AltReadProbabilityDuplication : AltReadProbability;

        // The binomial coefficient is common to the three genotypes, so it cancels in the ranking and in GQ.
        var logLikelihoods = probabilities
            .Select(p => altReads * Math.Log10(p) + refReads * Math.Log10(1 - p))
            .ToArray();

        int best = 0;
        for (int i = 1; i < logLikelihoods.Length; i++)
        {
            if (logLikelihoods[i] > logLikelihoods[best])
                best = i;
        }

        double second = logLikelihoods.Where((_, i) => i != best).Max();
        double quality = Math.Floor(Math.Min(10 * (logLikelihoods[best] - second), MaxGenotypeQuality));
        string genotype = best switch { 0 => "0/0", 1 => "0/1", _ => "1/1" };

        return (genotype, quality);
    }

    #endregion

    #region Breakpoint Assembly

    /// <summary>
    /// Assembles breakpoint junction sequence from split reads.
    /// </summary>
    public static string? AssembleBreakpointSequence(
        IEnumerable<SplitRead> splitReads,
        int minOverlap = 10)
    {
        var reads = splitReads.OrderBy(r => r.ClipLength).ToList();

        if (reads.Count == 0)
            return null;

        // Simple assembly: use longest clipped sequence
        var longest = reads.MaxBy(r => r.ClipLength);
        return longest.ClippedSequence;
    }

    /// <summary>
    /// Identifies microhomology at breakpoint junctions.
    /// </summary>
    public static (int MicrohomologyLength, string Sequence) FindMicrohomology(
        string leftFlank,
        string rightFlank,
        int maxLength = 20)
    {
        if (string.IsNullOrEmpty(leftFlank) || string.IsNullOrEmpty(rightFlank))
            return (0, "");

        leftFlank = leftFlank.ToUpperInvariant();
        rightFlank = rightFlank.ToUpperInvariant();

        int maxMH = Math.Min(maxLength, Math.Min(leftFlank.Length, rightFlank.Length));

        for (int len = maxMH; len >= 1; len--)
        {
            string leftEnd = leftFlank.Substring(leftFlank.Length - len);
            string rightStart = rightFlank.Substring(0, len);

            if (leftEnd == rightStart)
            {
                return (len, leftEnd);
            }
        }

        return (0, "");
    }

    #endregion
}
