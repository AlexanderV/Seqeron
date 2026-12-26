using Seqeron.Genomics.Core;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

/// <summary>
/// Provides algorithms for structural variant detection and analysis.
/// </summary>
public static partial class StructuralVariantAnalyzer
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

    // -q: minimum mapping quality; a read is used only when its quality is greater than this.
    private const int DefaultMinMappingQuality = 35;

    // Read density BreakDancer substitutes for a library without any properly paired read (-a).
    private const float EmptyLibraryDensity = 0.000001f;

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

    // Lowest mean mappability of a window that is still corrected: "Regions with extremely low mapability (<25%) were
    // filtered out to prevent overcorrection" (Miller et al. 2011, ReadDepth; rd.mapCorrect minMapability = 0.25).
    private const double DefaultMinMappability = 0.25;

    // log2 ratio CNVkit assigns to a bin without any coverage (cnvlib/params.py NULL_LOG2_COVERAGE).
    private const double ZeroCoverageLog2Ratio = -20.0;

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

        private readonly LibrarySupportList? _libraries;

        /// <summary>
        /// Per-library (or per-BAM) support and copy number of a paired-end call (BreakDancer columns
        /// <c>num_Reads_lib</c> and the copy-number columns), ordered by name; <see langword="null"/> when the call
        /// was not made from read pairs.
        /// </summary>
        public IReadOnlyList<LibrarySupport>? Libraries
        {
            get => _libraries;
            init => _libraries = value is null ? null : new LibrarySupportList(value);
        }

        /// <summary>
        /// BreakDancer allele frequency (<c>-h</c>): 1 − (mean copy number over the libraries with proper reads
        /// between the two regions) / 2, not clamped to [0, 1]; <see langword="null"/> when there is no such read, for
        /// a call from a single region and for translocations.
        /// </summary>
        public double? AlleleFrequency { get; init; }
    }

    /// <summary>Support and copy number of one library (or BAM file) in a paired-end call.</summary>
    /// <param name="Library">Library name, or the BAM file name when libraries are grouped by BAM file.</param>
    /// <param name="SupportingPairs">Supporting read pairs of the reported signature (0: only copy number).</param>
    /// <param name="CopyNumber">
    /// Copy number between the two regions from properly paired reads, 2 × reads / (read density × length);
    /// <see langword="null"/> (BreakDancer "NA") when there is no such read and for translocations.
    /// </param>
    public readonly record struct LibrarySupport(string Library, int SupportingPairs, double? CopyNumber);

    /// <summary>A list with value equality, so that <see cref="StructuralVariant"/> keeps record equality.</summary>
    private sealed class LibrarySupportList(IReadOnlyList<LibrarySupport> items)
        : IReadOnlyList<LibrarySupport>, IEquatable<LibrarySupportList>
    {
        private readonly LibrarySupport[] _items = items.ToArray();

        public LibrarySupport this[int index] => _items[index];
        public int Count => _items.Length;
        public IEnumerator<LibrarySupport> GetEnumerator() => ((IEnumerable<LibrarySupport>)_items).GetEnumerator();
        System.Collections.IEnumerator System.Collections.IEnumerable.GetEnumerator() => _items.GetEnumerator();
        public bool Equals(LibrarySupportList? other) => other is not null && _items.AsSpan().SequenceEqual(other._items);
        public override bool Equals(object? obj) => Equals(obj as LibrarySupportList);

        public override int GetHashCode()
        {
            var hash = new HashCode();
            foreach (var item in _items)
                hash.Add(item);
            return hash.ToHashCode();
        }

        public override string ToString() => "[" + string.Join(", ", _items) + "]";
    }

    /// <summary>
    /// One paired-end library for multi-library SV detection (a BreakDancer library entry).
    /// </summary>
    public readonly record struct PairedEndLibrary(
        IEnumerable<(string ReadId, string Chr1, int Pos1, char Strand1, string Chr2, int Pos2, char Strand2, int InsertSize)> ReadPairs,
        int MeanInsertSize,
        int InsertSizeStdDev,
        bool MatePair = false)
    {
        /// <summary>Library name (BreakDancer <c>lib</c>); "lib1", "lib2", … by position when null. Unique.</summary>
        public string? Name { get; init; }

        /// <summary>
        /// BAM file (or sample) holding the library. Libraries with the same value are reported together unless
        /// <c>perLibraryCopyNumber</c> is set; null means the library is a file of its own.
        /// </summary>
        public string? BamFile { get; init; }

        /// <summary>
        /// Mapping quality of both mates, one entry per element of <see cref="ReadPairs"/> in the same order
        /// (BreakDancer: the <c>AM</c> tag when present, otherwise MAPQ); null applies no quality filter.
        /// </summary>
        public IReadOnlyList<(int Mapq1, int Mapq2)>? MappingQualities { get; init; }

        /// <summary>Per-library override of <c>minMappingQuality</c> (BreakDancer configuration <c>map:</c>).</summary>
        public int? MinMappingQuality { get; init; }
    }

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
        double Quality)
    {
        /// <summary>
        /// Structural-variant type implied by the two breakend orientations; <see langword="null"/> for a
        /// one-sided junction (soft-clip clusters carry no partner).
        /// </summary>
        public SVType? Type { get; init; }

        /// <summary>Mean inserted-sequence length of a split-read insertion call, otherwise <see langword="null"/>.</summary>
        public int? InsertionLength { get; init; }
    }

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
        int ProbeCount)
    {
        /// <summary>
        /// DNAcopy <c>segments.p()</c> estimate of the change point at the right end of the segment; null for the
        /// last segment of a chromosome and when <see cref="CircularBinarySegmentation.Options.PValues"/> is not set.
        /// </summary>
        public SegmentChangePoint? ChangePoint { get; init; }
    }

    /// <summary>Change point between a segment and the next one of its chromosome (DNAcopy <c>segments.p()</c>).</summary>
    /// <param name="Statistic">Maximal binary-segmentation statistic (<c>bstat</c>); NaN when undefined.</param>
    /// <param name="PValue">Approximate tail probability (<c>pval</c>); NaN when undefined.</param>
    /// <param name="LowerPosition">
    /// Lower confidence limit (<c>lcl</c>): position of the last probe of the left segment.
    /// </param>
    /// <param name="UpperPosition">Upper confidence limit (<c>ucl</c>), as <paramref name="LowerPosition"/>.</param>
    public readonly record struct SegmentChangePoint(double Statistic, double PValue, int LowerPosition, int UpperPosition);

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
        string ClippedSequence)
    {
        /// <summary>Which end of the aligned segment was clipped.</summary>
        public ClipSide ClipSide { get; init; }
    }

    /// <summary>Side of an alignment that carries the soft clip (ClipCrop's L- and R-breakpoints).</summary>
    public enum ClipSide
    {
        /// <summary>Not recorded.</summary>
        Unknown,

        /// <summary>Leading clip: the aligned segment starts at the junction.</summary>
        Left,

        /// <summary>Trailing clip: the aligned segment ends at the junction.</summary>
        Right
    }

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
    /// <param name="maxInsertSize">
    /// Optional caller policy: a pair whose |insert size| exceeds it is returned even when inside the cutoff (its
    /// <see cref="ClassifySV"/> is then <see cref="SVType.ComplexRearrangement"/>). Off (null) by default: the
    /// library cutoff mean ± c·sd is BreakDancer's only span criterion, and BreakDancer's <c>-m</c> (maximum SV size,
    /// default 1000000000) does the opposite — it discards such reads — so no value is sourced for an override.
    /// </param>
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
        int? maxInsertSize = null,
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
        int? maxInsertSize,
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
    /// inversions and 0 for translocations. The whole read set is analysed in one pass (BreakDancer flushes every
    /// -b 100 regions to save memory).
    /// <para>
    /// With <paramref name="mappingQualities"/>, each mate whose quality is not greater than
    /// <paramref name="minMappingQuality"/> is ignored (BreakDancer -q); without them the caller filters the reads.
    /// </para>
    /// <para>
    /// Each call carries <see cref="StructuralVariant.Libraries"/> (supporting pairs and copy number) and
    /// <see cref="StructuralVariant.AlleleFrequency"/>. Copy number counts the reads of concordant pairs lying
    /// between the two regions; the read density is (such reads of the library) / (covered reference length).
    /// </para>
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
    /// <param name="mappingQualities">Mapping quality of both mates, one entry per read pair; null applies no filter.</param>
    /// <param name="minMappingQuality">A mate is used only if its quality is greater than this (-q, default 35).</param>
    /// <param name="transchromosomalOnly">Analyse only pairs with mates on different chromosomes (-t).</param>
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
        bool matePairLibrary = false,
        IReadOnlyList<(int Mapq1, int Mapq2)>? mappingQualities = null,
        int minMappingQuality = DefaultMinMappingQuality,
        bool transchromosomalOnly = false)
    {
        ArgumentNullException.ThrowIfNull(readPairs);

        var library = new PairedEndLibrary(readPairs, expectedInsertSize, insertSizeStdDev, matePairLibrary)
        {
            MappingQualities = mappingQualities
        };
        return DetectSVs(
            new[] { library }, cutoffSd, clusterDistance, minSupport, minScore, readLength, coveredReferenceLength,
            minRegionLength, useFisher: false, minMappingQuality, transchromosomalOnly);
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
    /// <param name="minMappingQuality">
    /// A mate of a library with <see cref="PairedEndLibrary.MappingQualities"/> is used only if its quality is greater
    /// than this (-q, default 35), unless the library sets <see cref="PairedEndLibrary.MinMappingQuality"/>.
    /// </param>
    /// <param name="transchromosomalOnly">
    /// Analyse only pairs with mates on different chromosomes (-t). As in BreakDancer the window is then 50 unless
    /// <paramref name="clusterDistance"/> is given.
    /// </param>
    /// <param name="perLibraryCopyNumber">
    /// Report support and copy number per library (-a) instead of per <see cref="PairedEndLibrary.BamFile"/>.
    /// </param>
    /// <exception cref="ArgumentException">
    /// A library has no read pairs, two libraries have the same name, or the number of mapping qualities differs from
    /// the number of read pairs.
    /// </exception>
    public static IEnumerable<StructuralVariant> DetectSVs(
        IReadOnlyList<PairedEndLibrary> libraries,
        double cutoffSd = DefaultInsertSizeCutoffSd,
        int? clusterDistance = null,
        int minSupport = DefaultMinSupport,
        int minScore = DefaultMinScore,
        int readLength = 0,
        long? coveredReferenceLength = null,
        int minRegionLength = DefaultMinRegionLength,
        bool useFisher = false,
        int minMappingQuality = DefaultMinMappingQuality,
        bool transchromosomalOnly = false,
        bool perLibraryCopyNumber = false)
    {
        ArgumentNullException.ThrowIfNull(libraries);
        ArgumentOutOfRangeException.ThrowIfNegative(readLength);

        var anomalous = new List<AnomalousPair>();
        var proper = new List<ProperRead>(); // reads of concordant pairs: the copy-number evidence
        var stats = new LibraryStatistics[libraries.Count];
        var names = new HashSet<string>(StringComparer.Ordinal);
        var groupOfLibrary = new string[libraries.Count];
        var spans = new Dictionary<string, Dictionary<string, (int Min, int Max)>>(StringComparer.Ordinal);
        var fileOfLibrary = new string[libraries.Count];

        for (int lib = 0; lib < libraries.Count; lib++)
        {
            var library = libraries[lib];
            if (library.ReadPairs is null)
                throw new ArgumentException("A library has no read pairs.", nameof(libraries));
            string name = library.Name ?? $"lib{lib + 1}";
            if (!names.Add(name))
                throw new ArgumentException($"Two libraries are named '{name}'.", nameof(libraries));
            fileOfLibrary[lib] = library.BamFile ?? name;
            groupOfLibrary[lib] = perLibraryCopyNumber ? name : fileOfLibrary[lib];
        }

        string[] groups = groupOfLibrary.Distinct(StringComparer.Ordinal).Order(StringComparer.Ordinal).ToArray();
        var groupIndex = groupOfLibrary.Select(g => Array.BinarySearch(groups, g, StringComparer.Ordinal)).ToArray();
        var properReads = new long[groups.Length];

        for (int lib = 0; lib < libraries.Count; lib++)
        {
            var library = libraries[lib];
            stats[lib] = new LibraryStatistics(library.MeanInsertSize);
            var qualities = library.MappingQualities;
            int threshold = library.MinMappingQuality ?? minMappingQuality;
            if (!spans.TryGetValue(fileOfLibrary[lib], out var span))
                spans[fileOfLibrary[lib]] = span = new Dictionary<string, (int Min, int Max)>(StringComparer.Ordinal);

            int index = 0;
            foreach (var (readId, chr1, pos1, strand1, chr2, pos2, strand2, insertSize) in library.ReadPairs)
            {
                // The covered length is measured over all reads, before any filter (BamSummary).
                Cover(span, chr1, pos1);
                Cover(span, chr2, pos2);

                bool use1 = true, use2 = true;
                if (qualities is not null)
                {
                    if (index >= qualities.Count)
                        throw new ArgumentException("A library has fewer mapping qualities than read pairs.", nameof(libraries));
                    (use1, use2) = (qualities[index].Mapq1 > threshold, qualities[index].Mapq2 > threshold);
                }

                index++;
                if ((!use1 && !use2) || (transchromosomalOnly && chr1 == chr2))
                    continue;

                var pair = new ReadPairSignature(readId, chr1, pos1, strand1, chr2, pos2, strand2, insertSize, true);
                var signature = Signature(pair, library.MeanInsertSize, library.InsertSizeStdDev, cutoffSd, library.MatePair);
                if (signature is { } type)
                {
                    anomalous.Add(new AnomalousPair(pair, type, lib, use1, use2));
                    stats[lib].ReadsByType[(int)type] += (use1 ? 1 : 0) + (use2 ? 1 : 0); // each mate is a read of this class
                }
                else
                {
                    if (use1)
                        AddProper(chr1, pos1, strand1, lib);
                    if (use2)
                        AddProper(chr2, pos2, strand2, lib);
                }
            }

            if (qualities is not null && qualities.Count != index)
                throw new ArgumentException("A library has more mapping qualities than read pairs.", nameof(libraries));
        }

        long derivedLength = spans.Values
            .Select(span => span.Values.Sum(v => (long)v.Max - v.Min))
            .DefaultIfEmpty()
            .Max();
        long covered = Math.Max(1, coveredReferenceLength ?? derivedLength);
        int window = clusterDistance ?? DeriveWindow(libraries, stats, covered, readLength);
        var densities = properReads
            .Select(n => perLibraryCopyNumber && n == 0 ? EmptyLibraryDensity : (float)n / covered)
            .ToArray();
        var depth = new ReadDepth(groups, groupIndex, densities, proper);

        return BreakDancerCalls(anomalous, stats, depth, covered, window, minSupport, minScore, readLength,
            minRegionLength, useFisher);

        void AddProper(string chromosome, int position, char strand, int lib)
        {
            proper.Add(new ProperRead(chromosome, position, strand == '-', groupIndex[lib]));
            properReads[groupIndex[lib]]++;
        }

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
    /// <paramref name="clusterDistance"/> is BreakDancer's window d and, when null (default), is derived as in
    /// <c>DetectSVs</c>: max(mean − 2·readLength, 50), lowered to (covered reference length / number of
    /// insert-size-anomalous reads), or to 50 when there are none. Pass <paramref name="coveredReferenceLength"/>
    /// for the genome-wide density.
    /// </remarks>
    public static IEnumerable<StructuralVariant> ClusterDiscordantPairs(
        IEnumerable<ReadPairSignature> discordantPairs,
        int? clusterDistance = null,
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

    private readonly record struct AnomalousPair(
        ReadPairSignature Pair, SVType Type, int Library, bool UseMate1, bool UseMate2);

    /// <summary>A read of a concordant pair; <c>Group</c> is its library or BAM file.</summary>
    private readonly record struct ProperRead(string Chromosome, int Position, bool Reverse, int Group);

    private sealed record ReadDepth(string[] Groups, int[] GroupOfLibrary, float[] Densities, List<ProperRead> Reads);

    private sealed class LibraryStatistics(int meanInsertSize)
    {
        public int MeanInsertSize { get; } = meanInsertSize;

        /// <summary>Number of anomalous reads (two per pair) per <see cref="SVType"/>.</summary>
        public long[] ReadsByType { get; } = new long[Enum.GetValues<SVType>().Length];
    }

    /// <summary>
    /// An anchoring region with the proper reads per group inside it (between its first and last anomalous read)
    /// and after it, up to the next region (BreakDancer <c>_read_count_FR_map</c> / <c>_read_count_ROI_map</c>).
    /// </summary>
    private sealed record Region(string Chromosome, int Start, int End, List<int> PairIndices)
    {
        public int[] Inside { get; init; } = Array.Empty<int>();
        public int[] After { get; init; } = Array.Empty<int>();
    }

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
        ReadDepth depth,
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
                (Chromosome: p.Pair.Chromosome1, Position: p.Pair.Position1, Reverse: p.Pair.Strand1 == '-', Pair: i, Use: p.UseMate1),
                (Chromosome: p.Pair.Chromosome2, Position: p.Pair.Position2, Reverse: p.Pair.Strand2 == '-', Pair: i, Use: p.UseMate2)
            })
            .Where(r => r.Use)
            .OrderBy(r => r.Chromosome, StringComparer.Ordinal)
            .ThenBy(r => r.Position)
            .ThenBy(r => r.Reverse)
            .ToList();

        // Coordinate order of a sorted BAM and of BreakDancer's BamMerger: position, then forward before reverse.
        var properByPosition = depth.Reads
            .OrderBy(r => r.Chromosome, StringComparer.Ordinal)
            .ThenBy(r => r.Position)
            .ThenBy(r => r.Reverse)
            .ToList();

        var regions = new List<Region>();
        var linked = new List<int>[pairs.Count]; // regions holding each pair's two reads
        int groupCount = depth.Groups.Length;
        var sinceRegionStart = new int[groupCount]; // proper reads since the current region's first read
        var sinceLastRead = new int[groupCount];    // proper reads since the last anomalous read
        int nextProper = 0;

        int first = 0;
        for (int i = 1; i <= reads.Count; i++)
        {
            CountProperReadsBefore(reads[i - 1].Chromosome, reads[i - 1].Position, reads[i - 1].Reverse);
            Array.Clear(sinceLastRead);

            if (i < reads.Count && reads[i].Chromosome == reads[i - 1].Chromosome &&
                (long)reads[i].Position - reads[i - 1].Position <= window)
                continue;

            // The region ends here: proper reads up to the next anomalous read lie after it.
            if (i < reads.Count)
                CountProperReadsBefore(reads[i].Chromosome, reads[i].Position, reads[i].Reverse);
            else
                CountProperReadsBefore(null, 0, false);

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
                regions.Add(new Region(reads[first].Chromosome, start, end, indices)
                {
                    Inside = sinceRegionStart.Zip(sinceLastRead, (all, after) => all - after).ToArray(),
                    After = sinceLastRead.ToArray()
                });
            }
            else
            {
                // Rejected region: its pairs can no longer link to a region seen before, and its proper reads
                // belong to the gap after that region.
                for (int j = first; j < i; j++)
                    linked[reads[j].Pair] = null!;
                if (regions.Count > 0)
                {
                    for (int g = 0; g < groupCount; g++)
                        regions[^1].After[g] += sinceRegionStart[g];
                }
            }

            Array.Clear(sinceRegionStart);
            Array.Clear(sinceLastRead);
            first = i;
        }

        // Prefix sums of the proper reads inside and after the regions.
        var prefix = new long[regions.Count + 1][];
        prefix[0] = new long[groupCount];
        for (int r = 0; r < regions.Count; r++)
            prefix[r + 1] = prefix[r].Select((sum, g) => sum + regions[r].Inside[g] + regions[r].After[g]).ToArray();

        // Counts the proper reads that precede an anomalous read in coordinate order (all of them for null).
        void CountProperReadsBefore(string? chromosome, int position, bool reverse)
        {
            while (nextProper < properByPosition.Count)
            {
                var read = properByPosition[nextProper];
                if (chromosome is not null)
                {
                    int c = string.CompareOrdinal(read.Chromosome, chromosome);
                    if (c == 0)
                        c = read.Position.CompareTo(position);
                    if (c > 0 || (c == 0 && (read.Reverse || !reverse)))
                        return;
                }

                sinceRegionStart[read.Group]++;
                sinceLastRead[read.Group]++;
                nextProper++;
            }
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

            var supportByGroup = new int[groupCount];
            foreach (int i in byType[type])
                supportByGroup[depth.GroupOfLibrary[pairs[i].Library]]++;

            double difference = perLibrary.Sum(l => l.Span - (double)l.Pairs * l.Library.MeanInsertSize);
            int sizeEstimate = (int)(difference / typeCount + 0.5);

            var (position1, position2) = Coordinates(type, members);
            bool interchromosomal = members[0].Chromosome != members[^1].Chromosome;

            // SvBuilder::compute_copy_number: proper reads after region a, inside the regions between and after
            // them, over the unpadded distance. BreakDancer prints no copy number for translocations.
            var copyNumbers = new float?[groupCount];
            double? alleleFrequency = null;
            int length = position2 - position1;
            if (a != b && !interchromosomal && length > 0) // interchromosomal: no meaningful distance
            {
                float sum = 0;
                int counted = 0;
                for (int g = 0; g < groupCount; g++)
                {
                    long between = prefix[b][g] - prefix[a][g] - regions[a].Inside[g];
                    if (between == 0)
                        continue;
                    float copyNumber = between / (depth.Densities[g] * length) * 2.0f;
                    copyNumbers[g] = copyNumber;
                    sum += copyNumber;
                    counted++;
                }

                if (counted > 0)
                    alleleFrequency = 1 - sum / (2.0f * counted);
            }

            var libraryColumns = Enumerable.Range(0, groupCount)
                .Where(g => supportByGroup[g] > 0 || copyNumbers[g] is not null)
                .Select(g => new LibrarySupport(depth.Groups[g], supportByGroup[g], copyNumbers[g]))
                .ToList();

            position1 = PadStart(type, position1, position2);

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
                SizeEstimate = sizeEstimate,
                Libraries = libraryColumns,
                AlleleFrequency = alleleFrequency
            };
        }

        // "Extra padding to the start coordinates" (BreakDancer::process_sv), except for everted pairs.
        int PadStart(SVType type, int position1, int position2)
        {
            int padding = readLength > 0 ? readLength - 5 : 0;
            return type != SVType.Duplication && (long)position1 + padding < position2 ? position1 + padding : position1;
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

    #region Copy Number Analysis

    /// <summary>
    /// Segments copy-number probe data with circular binary segmentation (CBS; Olshen et al. 2004, Venkatraman &amp;
    /// Olshen 2007) as DNAcopy <c>segment()</c> does, and converts each segment to an integer copy number.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Probes are ordered by chromosome (ordinal) and position (DNAcopy <c>CNA()</c>); probes with a non-finite log
    /// ratio are ignored, as in <c>segment()</c>. Segmentation is <see cref="CircularBinarySegmentation"/> with all
    /// chromosomes on one random number stream, so the change points are those of
    /// <c>set.seed(options.Seed); segment(CNA(...))</c>.
    /// </para>
    /// <para>
    /// A segment spans from its first to its last probe position (<c>loc.start</c>, <c>loc.end</c>); its log ratio is
    /// the (weighted) mean, its copy number <c>round(2 · 2^log2)</c> (CNVkit <c>call</c>, pure sample), its BAF the
    /// median of the probe BAFs mirrored to the side of their median (CNVkit <c>baf_by_ranges</c> /
    /// <c>_mirrored_baf</c>; NaN when no probe has a BAF). Pass heterozygous-site BAFs or NaN.
    /// </para>
    /// </remarks>
    /// <param name="probes">Probes (chromosome, position, log2 ratio, B-allele frequency).</param>
    /// <param name="options">
    /// CBS parameters; defaults are those of DNAcopy <c>segment()</c>. With
    /// <see cref="CircularBinarySegmentation.Options.PValues"/> each change point also gets the
    /// <c>segments.p()</c> p-value and confidence limits. Binary data are not copy numbers: segment them with
    /// <see cref="CircularBinarySegmentation.SegmentChromosomes"/>.
    /// </param>
    /// <param name="weights">Optional positive probe weights in the order of <paramref name="probes"/> (weighted CBS).</param>
    /// <returns>Segments ordered by chromosome and position.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="probes"/> is null.</exception>
    /// <exception cref="ArgumentException">The number of weights differs from the number of probes, or a weight is not positive.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A CBS parameter is outside its range.</exception>
    public static IEnumerable<CopyNumberSegment> SegmentCopyNumber(
        IEnumerable<(string Chromosome, int Position, double LogRatio, double BAF)> probes,
        CircularBinarySegmentation.Options? options = null,
        IReadOnlyList<double>? weights = null)
    {
        ArgumentNullException.ThrowIfNull(probes);
        if (options?.DataType == CircularBinarySegmentation.ProbeDataType.Binary)
            throw new ArgumentException("Copy number and BAF are undefined for binary data.", nameof(options));

        var all = probes.ToList();
        if (weights is not null && weights.Count != all.Count)
            throw new ArgumentException("There must be one weight per probe.", nameof(weights));

        var chromosomes = Enumerable.Range(0, all.Count)
            .Where(i => double.IsFinite(all[i].LogRatio))
            .OrderBy(i => all[i].Chromosome, StringComparer.Ordinal)
            .ThenBy(i => all[i].Position)
            .GroupBy(i => all[i].Chromosome, StringComparer.Ordinal)
            .Select(g => g.ToArray())
            .ToList();

        var values = chromosomes.Select(c => (IReadOnlyList<double>)c.Select(i => all[i].LogRatio).ToArray()).ToList();
        var probeWeights = weights is null
            ? null
            : chromosomes.Select(c => (IReadOnlyList<double>)c.Select(i => weights[i]).ToArray()).ToList();

        var segmentation = CircularBinarySegmentation.SegmentChromosomes(values, probeWeights, options);

        var result = new List<CopyNumberSegment>();
        for (int c = 0; c < chromosomes.Count; c++)
        {
            var indices = chromosomes[c];
            foreach (var segment in segmentation[c])
            {
                var first = all[indices[segment.Start]];
                var last = all[indices[segment.Start + segment.Count - 1]];
                var bafs = indices.Skip(segment.Start).Take(segment.Count)
                    .Select(i => all[i].BAF)
                    .Where(double.IsFinite)
                    .ToArray();

                result.Add(new CopyNumberSegment(
                    Chromosome: first.Chromosome,
                    Start: first.Position,
                    End: last.Position,
                    LogRatio: segment.Mean,
                    CopyNumber: LogRatioToCopyNumber(segment.Mean),
                    BAlleleFrequency: MirroredBafMedian(bafs),
                    ProbeCount: segment.Count)
                {
                    ChangePoint = segment.ChangePoint is { } point
                        ? new SegmentChangePoint(point.Statistic, point.PValue,
                            all[indices[point.LowerIndex]].Position, all[indices[point.UpperIndex]].Position)
                        : null
                });
            }
        }

        return result;
    }

    // CNVkit _mirrored_baf + nanmedian: mirror every BAF to the side of 0.5 on which their median lies.
    private static double MirroredBafMedian(double[] bafs)
    {
        if (bafs.Length == 0)
            return double.NaN;

        double side = StatisticsHelper.Median(bafs) > 0.5 ? 1 : -1;
        return StatisticsHelper.Median(Array.ConvertAll(bafs, v => 0.5 + side * Math.Abs(v - 0.5)));
    }

    /// <summary>
    /// Identifies copy number variants from segments: a segment whose copy number differs from the expected one
    /// is a deletion (below) or duplication (above), as in CNVkit <c>export vcf</c>.
    /// </summary>
    /// <remarks>
    /// Segment coordinates are closed, so the length is <c>End − Start + 1</c>; <paramref name="minLength"/> is a
    /// reporting filter, off by default (CNVkit <c>export vcf</c> emits every non-neutral segment whatever its
    /// size). No published per-call quality exists for this rule: <c>Quality</c> and
    /// <c>SupportingReads</c> are the number of probes (bins) of the segment.
    /// </remarks>
    public static IEnumerable<StructuralVariant> IdentifyCNVs(
        IEnumerable<CopyNumberSegment> segments,
        int normalCopyNumber = 2,
        int minLength = 0)
    {
        return BuildCnvs(segments, _ => normalCopyNumber, minLength);
    }

    private static IEnumerable<StructuralVariant> BuildCnvs(
        IEnumerable<CopyNumberSegment> segments,
        Func<CopyNumberSegment, double> expectedCopyNumber,
        int minLength)
    {
        int id = 1;

        foreach (var segment in segments)
        {
            double expected = expectedCopyNumber(segment);
            if (segment.CopyNumber == expected)
                continue;

            int length = segment.End - segment.Start + 1;
            if (length < minLength)
                continue;

            SVType type = segment.CopyNumber < expected
                ? SVType.Deletion
                : SVType.Duplication;

            yield return new StructuralVariant(
                Id: $"CNV{id++}",
                Chromosome: segment.Chromosome,
                Start: segment.Start,
                End: segment.End,
                Type: type,
                Length: length,
                Quality: segment.ProbeCount,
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
    /// <item>With <paramref name="mappability"/>, a window's mappability is the mean of its positions (NaN =
    /// unknown, skipped) and its mean depth is multiplied by the inverse of it (Miller et al. 2011, ReadDepth, PLoS ONE
    /// 6(1):e16327; <c>rd.mapCorrect</c>). A window below <paramref name="minMappability"/>, with mappability 0 or
    /// without any known value is not reported and takes no part in the GC correction or the reference depth. This
    /// runs before the GC correction.</item>
    /// <item>A window without any read has copy number 0 (read count ∝ copy number) and is reported with the log2
    /// sentinel −20 that CNVkit assigns to zero-coverage bins (<c>params.NULL_LOG2_COVERAGE</c>).</item>
    /// </list>
    /// </remarks>
    /// <param name="depthData">Per-position read depth (mapped read count) along one contig, 0-based.</param>
    /// <param name="windowSize">Number of positions per non-overlapping window (Yoon et al. used 100).</param>
    /// <param name="referenceDepth">
    /// Reference (copy-number-neutral) mean read depth used as the log2 anchor. When
    /// <see langword="null"/>, the overall median of non-zero window means is used (ASSUMPTION A1).
    /// </param>
    /// <param name="chromosome">Contig label recorded on each emitted segment.</param>
    /// <param name="referenceSequence">Optional reference bases for the same positions; applies the GC correction
    /// <c>r_i' = r_i · m / m_GC</c> of Yoon et al. 2009 to the window depths before the log2 ratio.</param>
    /// <param name="mappability">Optional per-position mappability in [0, 1] (NaN = unknown) for the same positions.
    /// A supplied <paramref name="referenceDepth"/> is then the depth of a fully mappable window.</param>
    /// <param name="minMappability">Windows with a lower mean mappability are not reported (ReadDepth: 0.25; its
    /// README example uses the stricter 0.75). Used only with <paramref name="mappability"/>.</param>
    /// <returns>One <see cref="CopyNumberSegment"/> per full window that passes the mappability filter, in input order;
    /// none when the reference depth is 0.
    /// Copy numbers assume a pure diploid sample; use <see cref="CallCopyNumbers"/> for purity, ploidy and sex.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="depthData"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="windowSize"/> is not positive, <paramref name="referenceDepth"/> is negative, NaN or infinite, a
    /// depth is negative (a read count cannot be), or a mappability or <paramref name="minMappability"/> is outside [0, 1].
    /// </exception>
    /// <exception cref="ArgumentException"><paramref name="referenceSequence"/> or <paramref name="mappability"/> does
    /// not have the length of <paramref name="depthData"/>.</exception>
    public static IEnumerable<CopyNumberSegment> DetectCNV(
        IReadOnlyList<int> depthData,
        int windowSize = DefaultCnvWindowSize,
        double? referenceDepth = null,
        string chromosome = "chr1",
        string? referenceSequence = null,
        IReadOnlyList<double>? mappability = null,
        double minMappability = DefaultMinMappability)
    {
        ArgumentNullException.ThrowIfNull(depthData);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(windowSize);
        if (referenceDepth is { } supplied && !double.IsFinite(supplied))
            throw new ArgumentOutOfRangeException(nameof(referenceDepth), supplied, "The reference depth must be finite.");
        if (referenceDepth < 0)
            throw new ArgumentOutOfRangeException(nameof(referenceDepth), referenceDepth, "The reference depth must not be negative.");

        for (int i = 0; i < depthData.Count; i++)
        {
            if (depthData[i] < 0)
                throw new ArgumentOutOfRangeException(nameof(depthData), depthData[i], $"Read depth at position {i} is negative.");
        }

        if (referenceSequence is not null && referenceSequence.Length != depthData.Count)
            throw new ArgumentException("The reference sequence must cover the same positions as the depth data.", nameof(referenceSequence));

        if (!(minMappability >= 0 && minMappability <= 1))
            throw new ArgumentOutOfRangeException(nameof(minMappability), minMappability, "The minimum mappability must be in [0, 1].");

        if (mappability is not null)
        {
            if (mappability.Count != depthData.Count)
                throw new ArgumentException("The mappability must cover the same positions as the depth data.", nameof(mappability));

            for (int i = 0; i < mappability.Count; i++)
            {
                if (mappability[i] < 0 || mappability[i] > 1)
                    throw new ArgumentOutOfRangeException(nameof(mappability), mappability[i], $"Mappability at position {i} is outside [0, 1].");
            }
        }

        return DetectCnvIterator(depthData, windowSize, referenceDepth, chromosome, referenceSequence, mappability, minMappability);
    }

    private static IEnumerable<CopyNumberSegment> DetectCnvIterator(
        IReadOnlyList<int> depthData,
        int windowSize,
        double? referenceDepth,
        string chromosome,
        string? referenceSequence,
        IReadOnlyList<double>? mappability,
        double minMappability)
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

        // Mappability first (ReadDepth order); a filtered window is NaN from here on.
        if (mappability is not null)
            CorrectMappability(windowMeans, mappability, windowSize, minMappability);

        if (referenceSequence is not null)
            CorrectGcBias(windowMeans, referenceSequence, windowSize);

        // Reference depth: explicit value, or the overall median of non-zero window means
        // (Yoon overall-median baseline m; ASSUMPTION A1). A zero/absent reference means no call.
        double reference = referenceDepth ?? OverallMedianNonZero(windowMeans);
        if (reference <= 0)
            yield break;

        for (int w = 0; w < windowCount; w++)
        {
            double meanRd = windowMeans[w];
            if (double.IsNaN(meanRd))
                continue;

            // No read in the window: CNVkit's zero-coverage sentinel instead of log2(0) = −∞.
            double logRatio = meanRd > 0 ? Math.Log2(meanRd / reference) : ZeroCoverageLog2Ratio;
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
    /// Mappability correction of ReadDepth (Miller et al. 2011, <c>doMapCorrect</c>): <c>r_i' = r_i / M_i</c> with
    /// <c>M_i</c> the mean of the known per-position values of window i. Windows with <c>M_i</c> below the minimum, 0
    /// or unknown become NaN.
    /// </summary>
    private static void CorrectMappability(
        double[] windowMeans, IReadOnlyList<double> mappability, int windowSize, double minMappability)
    {
        for (int w = 0; w < windowMeans.Length; w++)
        {
            double sum = 0;
            int known = 0;
            for (int j = w * windowSize; j < (w + 1) * windowSize; j++)
            {
                if (double.IsNaN(mappability[j]))
                    continue;
                sum += mappability[j];
                known++;
            }

            double mean = known > 0 ? sum / known : 0;
            windowMeans[w] = mean > 0 && mean >= minMappability ? windowMeans[w] / mean : double.NaN;
        }
    }

    /// <summary>
    /// GC correction of Yoon et al. (2009): <c>r_i' = r_i · m / m_GC</c>, with <c>m</c> the overall median of all
    /// windows and <c>m_GC</c> the median of the windows with the same G+C percentage (rounded to the nearest
    /// integer, halves up, the 1 % classes of CNVnator <c>HisMaker::correctGC</c>) as window i. A window without A/C/G/T,
    /// or in a G+C class whose median is 0, is left unchanged; a window already filtered (NaN) is ignored.
    /// </summary>
    private static void CorrectGcBias(double[] windowMeans, string referenceSequence, int windowSize)
    {
        var usable = windowMeans.Where(v => !double.IsNaN(v)).ToArray();
        if (usable.Length == 0)
            return;
        double overall = StatisticsHelper.Median(usable);
        if (overall <= 0)
            return;

        var classes = Enumerable.Range(0, windowMeans.Length)
            .Select(w => (Window: w, Counts: referenceSequence.AsSpan(w * windowSize, windowSize).CountGcAndValidNucleotides()))
            .Where(x => x.Counts.ValidCount > 0 && !double.IsNaN(windowMeans[x.Window]))
            .GroupBy(
                x => (int)Math.Round(100.0 * x.Counts.GcCount / x.Counts.ValidCount, MidpointRounding.AwayFromZero),
                x => x.Window);

        foreach (var windows in classes)
        {
            var members = windows.ToArray();
            double classMedian = StatisticsHelper.Median(members.Select(w => windowMeans[w]).ToArray());
            if (classMedian <= 0)
                continue;

            foreach (int w in members)
                windowMeans[w] *= overall / classMedian;
        }
    }

    /// <summary>
    /// Calls an integer copy number per window from log2 ratios and merges runs of consecutive windows with the
    /// same copy number — CNVkit <c>call</c> followed by its <c>cn</c> segment filter (<c>segfilters.py</c>,
    /// <c>squash_by_groups</c>). This is not a change-point method; to segment noisy ratios use the probe overload
    /// (circular binary segmentation).
    /// </summary>
    /// <remarks>
    /// Each log2 ratio is converted with the same rule as <see cref="DetectCNV"/> (<c>CN = round(2 · 2^log2)</c>);
    /// a merged segment's <see cref="CopyNumberSegment.LogRatio"/> is the mean of its members and its
    /// <see cref="CopyNumberSegment.ProbeCount"/> their number. A NaN ratio is a no-call: it is dropped and ends
    /// the run. Coordinates are window indices.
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
    /// <see cref="CopyNumberMath.Log2RatioToAbsolute(double, double)"/> (CNVkit <c>_log2_ratio_to_absolute_pure</c>),
    /// rounded half-to-even as CNVkit's NumPy <c>round()</c> (numpy.round(0.5)=0, numpy.round(2.5)=2); huge values
    /// saturate at <see cref="int.MaxValue"/>.
    /// </remarks>
    private static int LogRatioToCopyNumber(double logRatio)
    {
        double copies = CopyNumberMath.Log2RatioToAbsolute(logRatio, DiploidPloidy);
        return Math.Max(0, (int)Math.Round(copies, MidpointRounding.ToEven));
    }

    /// <summary>
    /// Returns the median of the strictly positive values, or 0 when none are positive (the overall median
    /// <c>m</c> of Yoon et al. 2009 over the covered windows).
    /// </summary>
    private static double OverallMedianNonZero(IReadOnlyList<double> values)
    {
        var positive = values.Where(v => v > 0).ToArray();
        return positive.Length == 0 ? 0 : StatisticsHelper.Median(positive);
    }

    #endregion

    #region SV Merging and Filtering

    /// <summary>
    /// Merges calls that describe the same event: same type and chromosome(s), with a reciprocal overlap of at
    /// least <paramref name="overlapFraction"/> (bedtools <c>intersect -f F -r</c>), or — for translocations,
    /// which have no interval — with both breakends within <paramref name="maxBreakendDistance"/> (SURVIVOR).
    /// </summary>
    /// <remarks>
    /// <para>
    /// Calls are processed by position; each joins the first group whose seed (first member) it matches, else
    /// starts a group. Coordinates are closed intervals. A translocation is one adjacency whichever of its two
    /// breakends is listed first (VCF 4.3 §5.4, mate breakends), so chrA/chrB and chrB/chrA calls are compared
    /// in one orientation. The merged call keeps the seed's Id and orientation, spans the union of the
    /// intervals, sums the supporting reads and takes the highest quality.
    /// </para>
    /// <para>
    /// The merged length keeps the meaning it has in the group's representative, the member with the median
    /// start (the record SURVIVOR <c>merge</c> takes <c>SVLEN</c> from): a length derived from the coordinates
    /// (<c>End − Start + 1</c> or <c>End − Start</c>) is recomputed over the union in the same convention; an
    /// independent size (a paired-end size estimate, an inserted length, or any insertion length) is the
    /// representative's, together with its <see cref="StructuralVariant.SizeEstimate"/>.
    /// </para>
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="overlapFraction"/> is not in (0, 1] (the range of bedtools <c>-f</c>), or
    /// <paramref name="maxBreakendDistance"/> is negative.
    /// </exception>
    public static IEnumerable<StructuralVariant> MergeOverlappingSVs(
        IEnumerable<StructuralVariant> variants,
        double overlapFraction = 0.5,
        int maxBreakendDistance = DefaultBreakendMergeDistance)
    {
        ArgumentNullException.ThrowIfNull(variants);
        if (!(overlapFraction > 0 && overlapFraction <= 1))
            throw new ArgumentOutOfRangeException(nameof(overlapFraction), overlapFraction, "Must be in (0, 1].");
        ArgumentOutOfRangeException.ThrowIfNegative(maxBreakendDistance);
        return MergeOverlappingSVsIterator(variants, overlapFraction, maxBreakendDistance);
    }

    private static IEnumerable<StructuralVariant> MergeOverlappingSVsIterator(
        IEnumerable<StructuralVariant> variants, double overlapFraction, int maxBreakendDistance)
    {
        var ordered = variants
            .Select(v => (Call: v, Key: CanonicalOrientation(v)))
            .OrderBy(v => v.Key.Chromosome, StringComparer.Ordinal)
            .ThenBy(v => v.Key.Start)
            .ThenBy(v => v.Key.End);

        // Members are stored in their original form; the seed's canonical form is used for matching.
        var groups = new List<(StructuralVariant Seed, List<(StructuralVariant Call, StructuralVariant Key)> Members)>();
        var open = new Dictionary<(string, string?, SVType), List<int>>();

        foreach (var (call, sv) in ordered)
        {
            var key = (sv.Chromosome, sv.Chromosome2, sv.Type);
            if (!open.TryGetValue(key, out var indices))
                open[key] = indices = new List<int>();

            int match = indices.FindIndex(i => SameEvent(groups[i].Seed, sv, overlapFraction, maxBreakendDistance));
            if (match < 0)
            {
                indices.Add(groups.Count);
                groups.Add((sv, new() { (call, sv) }));
                continue;
            }

            groups[indices[match]].Members.Add((call, sv));
        }

        foreach (var group in groups)
            yield return MergeGroup(group.Members);
    }

    // A translocation listed as (chrB, chrA) is the adjacency (chrA, chrB): order its breakends.
    private static StructuralVariant CanonicalOrientation(StructuralVariant sv)
    {
        if (sv.Type != SVType.Translocation)
            return sv;

        int order = string.CompareOrdinal(sv.Chromosome, sv.Chromosome2 ?? sv.Chromosome);
        if (order < 0 || (order == 0 && sv.Start <= sv.End))
            return sv;

        return sv with
        {
            Chromosome = sv.Chromosome2 ?? sv.Chromosome,
            Start = sv.End,
            End = sv.Start,
            Chromosome2 = sv.Chromosome2 is null ? null : sv.Chromosome
        };
    }

    private static StructuralVariant MergeGroup(List<(StructuralVariant Call, StructuralVariant Key)> members)
    {
        var seed = members[0].Call;
        if (members.Count == 1)
            return seed;

        var seedKey = members[0].Key;
        var representative = members[members.Count / 2].Call;
        bool translocation = seed.Type == SVType.Translocation;

        // Breakend coordinates of a translocation are not an interval: keep the seed's.
        int start = translocation ? seedKey.Start : members.Min(m => m.Key.Start);
        int end = translocation ? seedKey.End : members.Max(m => m.Key.End);

        var merged = seedKey with
        {
            Start = start,
            End = end,
            Length = translocation ? 0 : MergedLength(representative, start, end),
            SizeEstimate = representative.SizeEstimate,
            Quality = members.Max(m => m.Call.Quality),
            SupportingReads = members.Sum(m => m.Call.SupportingReads),
            // An insertion's sequence goes with its length (representative); otherwise the first one seen.
            InsertedSequence = (seed.Type == SVType.Insertion ? representative.InsertedSequence : null)
                ?? members.Select(m => m.Call.InsertedSequence).FirstOrDefault(s => s is not null)
        };

        // Report a translocation in the seed's own orientation.
        return translocation && seedKey != seed
            ? merged with { Chromosome = seed.Chromosome, Chromosome2 = seed.Chromosome2, Start = merged.End, End = merged.Start }
            : merged;
    }

    // Length of a merged interval in the representative's convention (see MergeOverlappingSVs).
    private static int MergedLength(StructuralVariant representative, int start, int end)
    {
        // A paired-end deletion's Length is its size estimate even if it happens to equal the region-edge distance.
        bool independent = representative.Type == SVType.Insertion
            || (representative.Type == SVType.Deletion && representative.SizeEstimate is not null);
        long offset = representative.Length - ((long)representative.End - representative.Start);
        return !independent && offset is 0 or 1 ? (int)((long)end - start + offset) : representative.Length;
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
    /// <remarks>
    /// <c>Quality</c> and <c>SupportingReads</c> are on the scale of the producing method (BreakDancer score and
    /// read pairs for paired-end calls, read counts for split reads, probe or window counts for copy-number
    /// calls), so no single cutoff applies to all of them: both filters are off by default and the caller sets
    /// them for the input at hand (BreakDancer's own <c>-y</c>/<c>-r</c> cutoffs are applied by
    /// <c>DetectSVs</c>). The default <paramref name="minLength"/> of 50 bp is the operational boundary between
    /// indels and structural variants (Alkan, Coe &amp; Eichler 2011, Nat. Rev. Genet. 12:363).
    /// <paramref name="maxLength"/> is unbounded by default: structural variants have no upper size limit (whole
    /// chromosome arms), and size limits of callers (SURVIVOR <c>filter</c>: "Max SV size (-1 to disable)") are
    /// user choices.
    /// </remarks>
    public static IEnumerable<StructuralVariant> FilterSVs(
        IEnumerable<StructuralVariant> variants,
        double minQuality = 0,
        int minSupport = 0,
        int minLength = 50,
        int maxLength = int.MaxValue)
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
    /// Annotates structural variants with the transcripts and exons they affect, with the Ensembl VEP
    /// structural-variant consequence terms and their IMPACT ratings.
    /// </summary>
    /// <remarks>
    /// Terms follow the predicates of ensembl-variation release/115 for structural variants, evaluated by the
    /// transcript geometry of <see cref="VariantAnnotator"/> (strand, exons, CDS):
    /// <list type="bullet">
    /// <item>deletion / duplication covering the whole transcript → transcript_ablation /
    /// transcript_amplification; any other variant covering it → coding_transcript_variant or
    /// non_coding_transcript_variant;</item>
    /// <item>deletion reaching exonic sequence → feature_truncation; duplication or insertion inside the
    /// transcript → feature_elongation; a translocation breakend inside it → feature_truncation;</item>
    /// <item>coding overlaps → frameshift / inframe_deletion (deletion inside one exon), start_lost, stop_lost
    /// (deletion), coding_sequence_variant; 5' / 3' UTR, non_coding_transcript_exon, intron and polypyrimidine
    /// tract terms;</item>
    /// <item>within 5 kb → upstream / downstream_gene_variant; no transcript within reach → intergenic_variant.</item>
    /// </list>
    /// VEP does not report splice donor / acceptor terms for structural variants, and neither does this method.
    /// The variant's <c>Start..End</c> is the affected closed reference interval (VCF symbolic records:
    /// POS + 1 to END). Affected genes and exons are those overlapped (exons numbered in transcript order).
    /// FunctionalImpact is the IMPACT of the most severe term. IMPACT is not a clinical classification:
    /// pathogenicity (ACMG/ClinGen, Riggs et al. 2020) needs dosage-sensitivity and population data that are not
    /// inputs, so IsPathogenic is always false and PopulationFrequency 0 (not assessed).
    /// </remarks>
    /// <exception cref="ArgumentException">A transcript has inconsistent CDS bounds.</exception>
    public static IEnumerable<SVAnnotation> AnnotateSVs(
        IEnumerable<StructuralVariant> variants,
        IEnumerable<VariantAnnotator.Transcript> transcripts)
    {
        ArgumentNullException.ThrowIfNull(variants);
        ArgumentNullException.ThrowIfNull(transcripts);
        return AnnotateSVsIterator(variants, transcripts);
    }

    /// <summary>
    /// Annotates structural variants against gene models that give exons only. Without strand and CDS each gene
    /// is a forward-strand transcript without translation (as VEP reads exon-only models): exon overlaps are
    /// non_coding_transcript_exon_variant. Use the <see cref="VariantAnnotator.Transcript"/> overload for coding,
    /// UTR and strand-dependent terms.
    /// </summary>
    public static IEnumerable<SVAnnotation> AnnotateSVs(
        IEnumerable<StructuralVariant> variants,
        IEnumerable<(string GeneId, string Chromosome, int Start, int End, IReadOnlyList<(int Start, int End)> Exons)> genes)
    {
        ArgumentNullException.ThrowIfNull(variants);
        ArgumentNullException.ThrowIfNull(genes);
        return AnnotateSVsIterator(variants, genes.Select(g => new VariantAnnotator.Transcript(
            g.GeneId, g.GeneId, g.GeneId, g.Chromosome, g.Start, g.End, '+',
            g.Exons ?? Array.Empty<(int Start, int End)>(), Array.Empty<(int Start, int End)>(), null, null)));
    }

    private static IEnumerable<SVAnnotation> AnnotateSVsIterator(
        IEnumerable<StructuralVariant> variants,
        IEnumerable<VariantAnnotator.Transcript> transcripts)
    {
        var models = transcripts.ToList();

        foreach (var sv in variants)
        {
            var affectedGenes = new List<string>();
            var affectedExons = new List<string>();
            var consequences = new HashSet<VariantAnnotator.ConsequenceType>();
            var kind = StructuralClassOf(sv);

            // An interchromosomal event consists of two breakends; every other event is one interval.
            var intervals = Breakends(sv);

            foreach (var transcript in models)
            {
                var exons = (transcript.Exons is { Count: > 0 } ? transcript.Exons : transcript.CodingExons ?? [])
                    .OrderBy(e => e.Start)
                    .ToList();

                foreach (var (chromosome, start, end) in intervals)
                {
                    if (transcript.Chromosome != chromosome)
                        continue;

                    var terms = VariantAnnotator.EvaluateStructural(transcript, kind, start, end);
                    if (terms[0] == VariantAnnotator.ConsequenceType.IntergenicVariant)
                        continue;
                    consequences.UnionWith(terms);

                    if (start > transcript.End || end < transcript.Start)
                        continue;
                    if (!affectedGenes.Contains(transcript.GeneId))
                        affectedGenes.Add(transcript.GeneId);

                    for (int i = 0; i < exons.Count; i++)
                    {
                        if (start > exons[i].End || end < exons[i].Start)
                            continue;
                        int number = transcript.Strand == '-' ? exons.Count - i : i + 1;
                        string name = $"{transcript.GeneId}:exon{number}";
                        if (!affectedExons.Contains(name))
                            affectedExons.Add(name);
                    }
                }
            }

            if (consequences.Count == 0)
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

    // ensembl-variation SV classes; a translocation is evaluated at each breakend (chromosome_breakpoint).
    private static VariantAnnotator.StructuralClass StructuralClassOf(StructuralVariant sv) =>
        sv.Type == SVType.Translocation || sv.Chromosome2 is not null
            ? VariantAnnotator.StructuralClass.Breakend
            : sv.Type switch
            {
                SVType.Deletion => VariantAnnotator.StructuralClass.Deletion,
                SVType.Duplication => VariantAnnotator.StructuralClass.Duplication,
                SVType.Insertion => VariantAnnotator.StructuralClass.Insertion,
                _ => VariantAnnotator.StructuralClass.Other
            };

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
    /// <param name="totalReads">Depth at the locus (SVTyper's <c>DP</c>); informational and not used. SVTyper
    /// genotypes from the reference and alternate counts alone and reports "./." only when both are zero.</param>
    /// <returns>Genotype ("0/0", "0/1", "1/1" or "./.") and genotype quality.</returns>
    /// <exception cref="ArgumentOutOfRangeException">A read count is negative.</exception>
    public static (string Genotype, double Quality) GenotypeSV(
        StructuralVariant sv,
        int refReads,
        int altReads,
        int totalReads = 0)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(refReads);
        ArgumentOutOfRangeException.ThrowIfNegative(altReads);
        ArgumentOutOfRangeException.ThrowIfNegative(totalReads);

        if ((long)refReads + altReads == 0)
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
}
