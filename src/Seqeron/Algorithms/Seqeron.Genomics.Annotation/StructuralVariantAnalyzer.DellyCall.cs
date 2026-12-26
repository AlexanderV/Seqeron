using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Annotation;

// Whole short-read germline SV calling of one sample (SV-BREAKPOINT-001): port of DELLY 2.8.5 `delly sr`
// (dellytools/delly, BSD-3-Clause, Copyright (c) 2012- European Molecular Biology Laboratory): util.h getLibraryParams,
// shortpe.h scanPEandSR (paired ends) and mergeSort, cluster.h, coverage.h annotateCoverage, bolog.h _computeGLs and
// modvcf.h vcfOutput. The split-read stage and assembly are those of AssembleSplitReadBreakpoints.
public static partial class StructuralVariantAnalyzer
{
    #region Constants

    // delly.h defaults.
    private const int DellyMinTranslocationQuality = 20;  // -r
    private const int DellyMadCutoff = 9;                 // -s
    private const int DellyMadNormalCutoff = 5;
    private const int DellyMinGenotypingQuality = 5;      // -u (never below 5)
    private const int DellyMaxGenotypingReads = 250;      // -a
    private const int DellyGenotypeQualityCap = 25;
    private const int DellyMinLibraryObservations = 1000;
    private const int DellyMaxLibraryObservations = 1_000_000;
    private const int DellyMaxAlignmentsScreened = 10_000_000;
    private const int DellyMergeSearchWindow = 500;
    private const double DellySmallestLog10Likelihood = -1000;

    private const int SamPaired = 0x1;
    private const int SamMateUnmapped = 0x8;
    private const int SamMateReverse = 0x20;
    private const int SamSecondInPair = 0x80;

    #endregion

    #region Results and options

    /// <summary>
    /// Insert-size statistics of a sample as DELLY estimates them: median read length, and median and median
    /// absolute deviation of |TLEN| of the pairs on one chromosome. Median 0 means no usable paired-end library.
    /// </summary>
    public readonly record struct DellyLibrary(int ReadLength, int MedianInsertSize, int InsertSizeMad);

    /// <summary>One record of DELLY's VCF output for one sample.</summary>
    /// <param name="Breakpoint">
    /// Position1 is VCF POS. Position2 is DELLY's second coordinate: the end of an intrachromosomal event (base
    /// after a precise deletion; VCF INFO/END is <paramref name="End"/>) or POS2 of a translocation. SupportingReads
    /// is PE + SR and Quality the VCF QUAL (sum of the mapping qualities of the supporting pairs and reads, at most
    /// 10000).
    /// </param>
    /// <param name="Precise">True when a split-read consensus gave the coordinates (PRECISE).</param>
    /// <param name="End">VCF INFO/END (POS for a translocation).</param>
    /// <param name="Filter">"PASS" or "LowQual" (fewer than 3 (translocation 5) pairs and reads of median MAPQ 20).</param>
    /// <param name="PairedEndSupport">INFO/PE.</param>
    /// <param name="PairedEndMapQuality">INFO/MAPQ, median mapping quality of the pairs.</param>
    /// <param name="SplitReadSupport">INFO/SR, assembled reads (0 when imprecise).</param>
    /// <param name="SplitReadMapQuality">INFO/SRMAPQ.</param>
    /// <param name="ConfidenceIntervalPosition">INFO/CIPOS.</param>
    /// <param name="ConfidenceIntervalEnd">INFO/CIEND.</param>
    /// <param name="InsertionLength">INFO/INSLEN (precise calls).</param>
    /// <param name="HomologyLength">INFO/HOMLEN (0 when not reported).</param>
    /// <param name="AlignmentQuality">INFO/SRQ, identity of the consensus flanks (0 when imprecise).</param>
    /// <param name="Consensus">INFO/CONSENSUS (precise calls).</param>
    /// <param name="ConsensusBreakpoint">INFO/CONSBP.</param>
    /// <param name="ReferenceAllele">VCF REF.</param>
    /// <param name="AlternateAllele">VCF ALT (sequence, symbolic or breakend notation).</param>
    /// <param name="Genotype">FORMAT/GT: "0/0", "0/1", "1/1" or "./.".</param>
    /// <param name="PhredLikelihoods">FORMAT/PL for 0/0, 0/1, 1/1; null when there is no genotype.</param>
    /// <param name="GenotypeQuality">FORMAT/GQ.</param>
    /// <param name="GenotypeFilter">FORMAT/FT: "LowQual" below GQ 15.</param>
    /// <param name="ReferencePairs">FORMAT/DR.</param>
    /// <param name="VariantPairs">FORMAT/DV.</param>
    /// <param name="ReferenceJunctionReads">FORMAT/RR.</param>
    /// <param name="VariantJunctionReads">FORMAT/RV.</param>
    /// <param name="LeftReadCount">FORMAT/RCL, read depth left of the event.</param>
    /// <param name="ReadCount">FORMAT/RC, read depth of the event (bases up to 1000 bp, else fragments).</param>
    /// <param name="RightReadCount">FORMAT/RCR.</param>
    /// <param name="CopyNumber">FORMAT/RDCN, round(2·RC / (RCL + RCR)); -1 without flanking depth.</param>
    public sealed record DellyStructuralVariant(
        Breakpoint Breakpoint,
        bool Precise,
        int End,
        string Filter,
        int PairedEndSupport,
        int PairedEndMapQuality,
        int SplitReadSupport,
        int SplitReadMapQuality,
        (int Low, int High) ConfidenceIntervalPosition,
        (int Low, int High) ConfidenceIntervalEnd,
        int InsertionLength,
        int HomologyLength,
        double AlignmentQuality,
        string? Consensus,
        int ConsensusBreakpoint,
        string ReferenceAllele,
        string AlternateAllele,
        string Genotype,
        IReadOnlyList<int>? PhredLikelihoods,
        int GenotypeQuality,
        string GenotypeFilter,
        int ReferencePairs,
        int VariantPairs,
        int ReferenceJunctionReads,
        int VariantJunctionReads,
        int LeftReadCount,
        int ReadCount,
        int RightReadCount,
        int CopyNumber);

    /// <summary>A call before genotyping (DELLY <c>StructuralVariantRecord</c>).</summary>
    private sealed class DellyRecord
    {
        public int Chromosome, Start, Chromosome2, End, SvClass;
        public int PeSupport, PeMapQuality, SrSupport, SrMapQuality, InsertLength, HomologyLength, ConsensusBreakpoint;
        public int CiPosLow, CiPosHigh, CiEndLow, CiEndHigh;
        public long QualitySum;
        public float AlignmentQuality;
        public bool Precise;
        public string Consensus = "";
        public string? ReferenceAllele, AlternateAllele;

        /// <summary>StructuralVariantRecord::operator&lt;.</summary>
        public static int Compare(DellyRecord a, DellyRecord b)
        {
            int c = (a.Chromosome, a.Start, a.Chromosome2, a.End).CompareTo((b.Chromosome, b.Start, b.Chromosome2, b.End));
            if (c != 0) return c;
            c = (b.PeSupport, b.SrSupport, a.SvClass, a.InsertLength).CompareTo((a.PeSupport, a.SrSupport, b.SvClass, b.InsertLength));
            if (c != 0) return c;
            c = (b.QualitySum, b.SrMapQuality).CompareTo((a.QualitySum, a.SrMapQuality));
            return c != 0 ? c : string.CompareOrdinal(a.Consensus, b.Consensus);
        }
    }

    /// <summary>An abnormally mapped read pair (cluster.h <c>BamAlignRecord</c>), seen from its second read.</summary>
    private readonly record struct DellyPair(
        int Chromosome, int Position, int MateChromosome, int MatePosition, int Length, int MateLength,
        int Median, int Mad, int MaxNormal, int Flag, int Quality);

    #endregion

    #region Entry point

    /// <summary>
    /// Germline structural-variant calls of one sample from short reads as DELLY 2.8.5 makes them (<c>delly sr</c>
    /// with default options): paired-end clusters and assembled split-read breakpoints are merged, each call is
    /// genotyped from junction reads, spanning pairs and read depth, and calls with fewer than two variant-supporting
    /// reads or pairs after genotyping are dropped.
    /// </summary>
    /// <remarks>
    /// <list type="number">
    /// <item>Library: median read length, insert-size median and MAD of at least 1000 pairs on one chromosome
    /// (fewer pairs or a mostly non-FR library: split reads only).</item>
    /// <item>Paired ends: discordant pairs (orientation, chromosome, or a deletion insert above
    /// max(median + 9·MAD, 2·read length, 500)) are clustered into cliques of at least two pairs.</item>
    /// <item>Split reads: <see cref="AssembleSplitReadBreakpoints"/>. A split-read call inside the confidence
    /// interval of a paired-end call of its type replaces its coordinates and makes it precise; the others are added.
    /// </item>
    /// <item>Genotyping: reads over the breakpoints are matched to reference and variant probes by edit distance,
    /// spanning pairs are counted, genotype likelihoods come from the junction reads (precise) or pairs
    /// (imprecise). Every second reference observation is dropped (reference bias).</item>
    /// </list>
    /// Not ported: several samples, sex-aware ploidy (every locus is diploid, <c>--sex none</c>), exclude regions,
    /// genotyping of given sites (<c>-v</c>) and the SUBTYPE (repeat / mobile element) annotation.
    /// </remarks>
    /// <param name="alignments">All SAM records of the sample (with SEQ, RNEXT, PNEXT, TLEN) in any order; records
    /// are processed in coordinate order.</param>
    /// <param name="referenceSequences">Reference sequence per chromosome name of the records.</param>
    /// <param name="chromosomeOrder">Reference order (@SQ); unlisted chromosomes follow in ordinal order.</param>
    /// <param name="library">Library statistics to use instead of estimating them.</param>
    /// <returns>Calls in DELLY's output order.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">
    /// A CIGAR is invalid, a record lies on a chromosome without a reference sequence or beyond its end, or there are
    /// fewer than 1000 reads to estimate the read length and no <paramref name="library"/> is given.
    /// </exception>
    public static IReadOnlyList<DellyStructuralVariant> CallStructuralVariants(
        IEnumerable<SequenceIO.SamRecord> alignments,
        IReadOnlyDictionary<string, string> referenceSequences,
        IReadOnlyList<string>? chromosomeOrder = null,
        DellyLibrary? library = null)
    {
        ArgumentNullException.ThrowIfNull(alignments);
        ArgumentNullException.ThrowIfNull(referenceSequences);
        if (library is { } given && (given.ReadLength <= 0 || given.MedianInsertSize < 0 || given.InsertSizeMad < 0))
            throw new ArgumentOutOfRangeException(nameof(library),
                "The read length must be positive and the insert-size statistics non-negative.");

        var all = alignments.Where(r => r.ReferenceName != "*" && r.Position > 0).ToList();
        var names = (chromosomeOrder ?? Array.Empty<string>())
            .Concat(all.Select(r => r.ReferenceName).OrderBy(n => n, StringComparer.Ordinal))
            .Distinct(StringComparer.Ordinal)
            .ToList();
        var index = names.Select((n, i) => (n, i)).ToDictionary(x => x.n, x => x.i, StringComparer.Ordinal);
        // Coordinate order, as in a sorted BAM (ties keep the input order).
        all = all.OrderBy(r => index[r.ReferenceName]).ThenBy(r => r.Position).ToList();

        var statistics = library ?? EstimateLibrary(all);

        var (srRecords, _, references, _) = AssembleSplitReadRecords(all, referenceSequences,
            DellyMinClipLength, DellyMinReferenceSeparation, DellyMaxReadSeparation, DellyMinCliqueSize,
            DellyMinMappingQuality, DellyMaxReadsPerBreakpoint, names);
        foreach (var record in all)
        {
            int chromosome = index[record.ReferenceName];
            if (references[chromosome] is null)
            {
                if (!referenceSequences.TryGetValue(record.ReferenceName, out var sequence) || sequence is null)
                    throw new ArgumentException(
                        $"No reference sequence for chromosome '{record.ReferenceName}'.", nameof(referenceSequences));
                references[chromosome] = sequence.ToUpperInvariant();
            }

            if (record.Position > references[chromosome].Length)
                throw new ArgumentException(
                    $"Read '{record.ReadName}' starts beyond the end of chromosome '{record.ReferenceName}'.",
                    nameof(alignments));
        }

        var calls = ClusterPairs(ScanDiscordantPairs(all, index, statistics), statistics);
        MergePairedAndSplit(calls, srRecords);
        calls.Sort(DellyRecord.Compare);

        return Genotype(calls, all, index, names, references, statistics);
    }

    #endregion

    #region Library statistics (util.h getLibraryParams)

    private static DellyLibrary EstimateLibrary(List<SequenceIO.SamRecord> records)
    {
        var readLengths = new List<int>();
        var inserts = new List<int>();
        int screened = 0, forwardReverse = 0, otherOrientation = 0;
        foreach (var record in records)
        {
            if ((record.Flag & (SamSecondInPair | SamSecondary | SamQcFail | SamDuplicate | SamSupplementary | SamUnmapped)) != 0)
                continue;
            if (screened > DellyMaxAlignmentsScreened ||
                (readLengths.Count >= DellyMaxLibraryObservations && inserts.Count == 0) ||
                inserts.Count >= DellyMaxLibraryObservations)
                break;
            screened++;
            if (readLengths.Count < DellyMaxLibraryObservations)
                readLengths.Add(QueryLength(record));
            if ((record.Flag & SamPaired) != 0 && (record.Flag & SamMateUnmapped) == 0 &&
                (record.MateReferenceName == "=" || record.MateReferenceName == record.ReferenceName) &&
                inserts.Count < DellyMaxLibraryObservations)
            {
                inserts.Add(Math.Abs(record.TemplateLength));
                if (PairType(record, record.Position, record.MatePosition) == 2) forwardReverse++;
                else otherOrientation++;
            }
        }

        if (readLengths.Count < DellyMinLibraryObservations)
            throw new ArgumentException(
                $"Fewer than {DellyMinLibraryObservations} reads: the library cannot be estimated (DELLY stops too); give the library statistics.",
                nameof(records));

        readLengths.Sort();
        int readLength = readLengths[readLengths.Count / 2];
        if (inserts.Count < DellyMinLibraryObservations)
            return new DellyLibrary(readLength, 0, 0);

        inserts.Sort();
        int median = inserts[inserts.Count / 2];
        var deviations = inserts.Select(i => Math.Abs(i - median)).Order().ToList();
        if (median < 50 || median > 100_000 || forwardReverse < otherOrientation)
            return new DellyLibrary(readLength, 0, 0);
        return new DellyLibrary(readLength, median, deviations[deviations.Count / 2]);
    }

    /// <summary>The thresholds DELLY derives from the library.</summary>
    private readonly record struct DellyCutoffs(int Median, int Mad, int MinNormal, int MaxNormal, int MaxInsert)
    {
        public static DellyCutoffs Of(DellyLibrary library)
        {
            int median = library.MedianInsertSize, mad = library.InsertSizeMad;
            if (median == 0)
                return default;
            return new DellyCutoffs(median, mad,
                Math.Max(0, median - DellyMadNormalCutoff * mad),
                median + DellyMadNormalCutoff * mad,
                Math.Max(Math.Max(median + DellyMadCutoff * mad, 2 * library.ReadLength), 500));
        }
    }

    private static int QueryLength(SequenceIO.SamRecord record) =>
        string.IsNullOrEmpty(record.Sequence) || record.Sequence == "*" ? 0 : record.Sequence.Length;

    /// <summary>tags.h <c>getSVType</c>: 0 both forward, 1 both reverse, 2 inward, 3 outward.</summary>
    private static int PairType(SequenceIO.SamRecord record, int position, int matePosition)
    {
        bool reverse = (record.Flag & SamReverse) != 0, mateReverse = (record.Flag & SamMateReverse) != 0;
        if (reverse == mateReverse)
            return reverse ? 1 : 0;
        bool inward = reverse ? position > matePosition : position < matePosition;
        return inward ? 2 : 3;
    }

    /// <summary>tags.h <c>_isizeMappingPos</c>: the structural-variant class a pair indicates, or -1.</summary>
    private static int DiscordantClass(
        SequenceIO.SamRecord record, int chromosome, int mateChromosome, int maxInsert)
    {
        int type = PairType(record, record.Position, record.MatePosition);
        if (chromosome != mateChromosome)
        {
            if (type <= 1)
                return DellyTranslocation + type;
            bool reverse = (record.Flag & SamReverse) != 0;
            return DellyTranslocation + (chromosome > mateChromosome == !reverse ? 2 : 3);
        }

        if (record.Position == record.MatePosition)
            return -1;
        return type switch
        {
            0 => 0,
            1 => 1,
            2 => maxInsert > Math.Abs(record.TemplateLength) ? -1 : DellyDeletion,
            _ => Math.Abs(record.Position - record.MatePosition) < 100 ? -1 : DellyDuplication
        };
    }

    private static int AlignedLength(IEnumerable<(char Op, int Length)> operations) =>
        operations.Where(o => o.Op is 'M' or '=' or 'X' or 'D' or 'N').Sum(o => o.Length);

    private static int MateChromosome(SequenceIO.SamRecord record, Dictionary<string, int> index)
    {
        string name = record.MateReferenceName == "=" ? record.ReferenceName : record.MateReferenceName;
        return index.TryGetValue(name, out int mate) ? mate : -1;
    }

    #endregion

    #region Paired-end calls (shortpe.h scanPEandSR, cluster.h)

    private static List<DellyPair>[] ScanDiscordantPairs(
        List<SequenceIO.SamRecord> records, Dictionary<string, int> index, DellyLibrary library)
    {
        var pairs = Enumerable.Range(0, DellyClassCount).Select(_ => new List<DellyPair>()).ToArray();
        var cutoffs = DellyCutoffs.Of(library);
        if (cutoffs.Median == 0)
            return pairs;

        // First read of a pair: (name, chromosome, position, mate chromosome, mate position) -> (MAPQ, length).
        var intra = new Dictionary<(string, int, int, int, int), (int Quality, int Length)>();
        var inter = new Dictionary<(string, int, int, int, int), (int Quality, int Length)>();
        var sameStart = new HashSet<string>(StringComparer.Ordinal);
        int current = -1, lastPosition = 0;
        foreach (var record in records)
        {
            int chromosome = index[record.ReferenceName];
            if (chromosome != current)
            {
                current = chromosome;
                intra.Clear();
                sameStart.Clear();
                lastPosition = 0;
            }

            if ((record.Flag & (SamQcFail | SamDuplicate | SamUnmapped)) != 0 || record.MappingQuality < DellyMinMappingQuality)
                continue;
            if ((record.Flag & SamPaired) == 0 || (record.Flag & (SamSecondary | SamSupplementary | SamMateUnmapped)) != 0)
                continue;
            int mate = MateChromosome(record, index);
            if (mate < 0 || record.MatePosition <= 0)
                continue;
            bool translocation = chromosome != mate;
            if (translocation && record.MappingQuality < DellyMinTranslocationQuality)
                continue;
            int svClass = DiscordantClass(record, chromosome, mate, cutoffs.MaxInsert);
            if (svClass == -1)
                continue;

            int position = record.Position - 1, matePosition = record.MatePosition - 1;
            if (position > lastPosition)
            {
                sameStart.Clear();
                lastPosition = position;
            }

            int length = AlignedLength(ParseCigarOperations(record.Cigar));
            bool first = chromosome == mate
                ? position < matePosition || (position == matePosition && !sameStart.Contains(record.ReadName))
                : chromosome < mate;
            var map = translocation ? inter : intra;
            if (first)
            {
                if (chromosome == mate && position == matePosition)
                    sameStart.Add(record.ReadName);
                map[(record.ReadName, chromosome, position, mate, matePosition)] = (record.MappingQuality, length);
            }
            else if (map.Remove((record.ReadName, mate, matePosition, chromosome, position), out var other))
            {
                pairs[svClass].Add(new DellyPair(chromosome, position, mate, matePosition, length, other.Length,
                    cutoffs.Median, cutoffs.Mad, cutoffs.MaxNormal, record.Flag,
                    Math.Min(other.Quality, record.MappingQuality)));
            }
        }

        return pairs;
    }

    private static List<DellyRecord> ClusterPairs(List<DellyPair>[] pairs, DellyLibrary library)
    {
        var result = new List<DellyRecord>();
        int variability = Math.Max(DellyCutoffs.Of(library).MaxNormal, library.ReadLength);
        for (int svClass = 0; svClass < DellyClassCount; svClass++)
        {
            var sorted = pairs[svClass];
            if (sorted.Count == 0)
                continue;
            sorted.Sort(ComparePairs);
            ClusterPairClass(sorted, svClass, variability, result);
        }

        return result;
    }

    private static int ComparePairs(DellyPair a, DellyPair b)
    {
        int c = a.Chromosome == a.MateChromosome
            ? (Math.Min(a.Position, a.MatePosition), Math.Max(a.Position, a.MatePosition), a.MaxNormal)
                .CompareTo((Math.Min(b.Position, b.MatePosition), Math.Max(b.Position, b.MatePosition), b.MaxNormal))
            : (a.Position, a.MatePosition, a.MaxNormal).CompareTo((b.Position, b.MatePosition, b.MaxNormal));
        if (c != 0) return c;
        return (a.Chromosome, a.MateChromosome, a.Position, a.Flag, b.Quality, a.Length, a.MateLength)
            .CompareTo((b.Chromosome, b.MateChromosome, b.Position, b.Flag, a.Quality, b.Length, b.MateLength));
    }

    private static int PairMin(DellyPair p, int svClass) =>
        svClass >= DellyTranslocation ? p.Position : Math.Min(p.Position, p.MatePosition);

    private static int PairMax(DellyPair p, int svClass) =>
        svClass >= DellyTranslocation ? p.MatePosition : Math.Max(p.Position, p.MatePosition);

    private static void ClusterPairClass(List<DellyPair> pairs, int svClass, int variability, List<DellyRecord> result)
    {
        var component = new int[pairs.Count];
        int componentCount = 0;
        var edges = new SortedDictionary<int, List<(long Weight, int Source, int Target)>>();
        int lastConnected = 0, lastConnectedStart = 0;
        for (int i = 0; i < pairs.Count; i++)
        {
            if (i > lastConnected && edges.Count > 0)
            {
                SearchPairCliques(pairs, edges, svClass, result);
                lastConnectedStart = lastConnected;
                edges.Clear();
            }

            var a = pairs[i];
            int min = PairMin(a, svClass), max = PairMax(a, svClass);
            for (int j = i + 1; j < pairs.Count; j++)
            {
                var b = pairs[j];
                if (Math.Abs((long)PairMin(b, svClass) + b.Length - min) > variability)
                    break;
                if (a.MateChromosome != b.MateChromosome)
                    continue;
                int otherMin = PairMin(b, svClass), otherMax = PairMax(b, svClass);
                if (PairsDisagree(min, max, a.Length, a.MaxNormal, otherMin, otherMax, b.Length, b.MaxNormal, svClass))
                    continue;

                lastConnected = Math.Max(lastConnected, j);
                int id;
                if (component[i] == 0)
                {
                    if (component[j] == 0)
                    {
                        id = component[i] = component[j] = ++componentCount;
                        edges[id] = new();
                    }
                    else
                    {
                        id = component[i] = component[j];
                    }
                }
                else if (component[j] == 0)
                {
                    id = component[j] = component[i];
                }
                else if (component[i] == component[j])
                {
                    id = component[i];
                }
                else
                {
                    id = Math.Min(component[i], component[j]);
                    int other = Math.Max(component[i], component[j]);
                    for (int k = lastConnectedStart; k <= lastConnected; k++)
                    {
                        if (component[k] == other)
                            component[k] = id;
                    }

                    edges[id].AddRange(edges[other]);
                    edges.Remove(other);
                }

                if (edges[id].Count < DellyGraphPruning)
                {
                    long spread = Math.Abs((long)(otherMin - min) - (otherMax - max));
                    long weight = (long)Math.Log2(Math.Abs(spread - Math.Abs(a.Median - b.Median)) + 1);
                    edges[id].Add((weight, i, j));
                }
            }
        }

        if (edges.Count > 0)
            SearchPairCliques(pairs, edges, svClass, result);
    }

    /// <summary>tags.h <c>_pairsDisagree</c>: the two pairs cannot stem from one event.</summary>
    private static bool PairsDisagree(
        int min1, int max1, int length1, int normal1, int min2, int max2, int length2, int normal2, int svClass)
    {
        bool lower = max2 < max1;
        // Allowed spread of the second coordinate, taken from the pair that lies further out.
        bool SecondSide(int whenLower, int whenHigher) =>
            lower ? max1 + length1 - max2 > whenLower : max2 + length2 - max1 > whenHigher;

        if (svClass >= DellyTranslocation)
        {
            int orientation = svClass - DellyTranslocation;
            if (orientation % 2 == 0)
            {
                return min2 + length2 - min1 > normal1 ||
                       (orientation >= 2 ? SecondSide(normal1, normal2) : SecondSide(normal2, normal1));
            }

            return min2 + length2 - min1 > normal2 ||
                   (orientation >= 2 ? SecondSide(normal2, normal1) : SecondSide(normal1, normal2));
        }

        return svClass switch
        {
            0 => min2 + length2 - min1 > normal1 || SecondSide(normal2, normal1),
            1 => min2 + length2 - min1 > normal2 || SecondSide(normal1, normal2),
            DellyDeletion => min2 + length2 - min1 > normal1 || SecondSide(normal1, normal2) || max1 < min2 || max2 < min1,
            DellyDuplication => min2 + length2 - min1 > normal2 || SecondSide(normal2, normal1),
            _ => false
        };
    }

    /// <summary>cluster.h <c>_searchCliques</c> for read pairs: one clique per component from its lightest edge.</summary>
    private static void SearchPairCliques(
        List<DellyPair> pairs, SortedDictionary<int, List<(long Weight, int Source, int Target)>> components,
        int svClass, List<DellyRecord> result)
    {
        foreach (var edges in components.Values)
        {
            edges.Sort();
            var seed = pairs[edges[0].Source];
            var (start, end, wiggle) = InitialClique(seed, svClass);
            if (seed.Chromosome == seed.MateChromosome && start >= end)
                continue;

            var clique = new List<int> { edges[0].Source };
            var members = new HashSet<int> { edges[0].Source };
            var incompatible = new HashSet<int>();
            bool grown = true;
            while (grown)
            {
                grown = false;
                foreach (var (_, source, target) in edges)
                {
                    int v;
                    if (!members.Contains(source) && members.Contains(target)) v = source;
                    else if (members.Contains(source) && !members.Contains(target)) v = target;
                    else continue;
                    if (incompatible.Contains(v))
                        continue;
                    if (UpdateClique(pairs[v], ref start, ref end, ref wiggle, svClass))
                    {
                        members.Add(v);
                        clique.Add(v);
                        grown = true;
                        break;
                    }

                    incompatible.Add(v);
                }
            }

            // _svSizeCheck of paired-end calls.
            int minimumSize = svClass switch { 0 or 1 or DellyDeletion => 300, DellyDuplication => 100, _ => int.MinValue };
            if (clique.Count < DellyMinCliqueSize || (long)end - start < minimumSize)
                continue;

            var qualities = clique.Select(v => pairs[v].Quality).Order().ToList();
            int interval = Math.Max(Math.Abs(wiggle), 50);
            int shift = svClass >= DellyTranslocation ? 1 : 0;
            result.Add(new DellyRecord
            {
                Chromosome = seed.Chromosome,
                Chromosome2 = seed.MateChromosome,
                Start = start + shift,
                End = end + shift,
                SvClass = svClass,
                PeSupport = clique.Count,
                PeMapQuality = qualities[qualities.Count / 2],
                QualitySum = qualities.Sum(q => (long)q),
                CiPosLow = -interval,
                CiPosHigh = interval,
                CiEndLow = -interval,
                CiEndHigh = interval
            });
        }
    }

    private static (int Start, int End, int Wiggle) InitialClique(DellyPair p, int svClass)
    {
        if (svClass >= DellyTranslocation)
        {
            // 3to3 joins the two read ends, 5to5 the two read starts, 3to5 and 5to3 one of each.
            int orientation = svClass - DellyTranslocation;
            int start = orientation % 2 == 0 ? p.Position + p.Length : p.Position;
            bool mateEnd = orientation is 0 or 3;
            return (start, mateEnd ? p.MatePosition + p.MateLength : p.MatePosition, p.MaxNormal);
        }

        return svClass switch
        {
            0 => (p.MatePosition + p.MateLength, p.Position + p.Length, p.MaxNormal - Math.Max(p.Length, p.MateLength)),
            1 => (p.MatePosition, p.Position, p.MaxNormal - Math.Max(p.Length, p.MateLength)),
            DellyDeletion => (p.MatePosition + p.MateLength, p.Position, -p.MaxNormal),
            _ => (p.MatePosition, p.Position + p.Length, p.MaxNormal)
        };
    }

    /// <summary>cluster.h <c>_updateClique</c>: add a pair when the joint breakpoint bounds stay consistent.</summary>
    private static bool UpdateClique(DellyPair p, ref int start, ref int end, ref int wiggle, int svClass)
    {
        int newStart, newEnd, newWiggle;
        if (svClass >= DellyTranslocation)
        {
            int orientation = svClass - DellyTranslocation;
            newWiggle = wiggle;
            if (orientation % 2 == 0)
            {
                newStart = Math.Max(start, p.Position + p.Length);
                newWiggle -= newStart - start;
            }
            else
            {
                newStart = Math.Min(start, p.Position);
                newWiggle -= start - newStart;
            }

            // The second bound grows for 3to3 and 5to3, shrinks for 5to5 and 3to5.
            if (orientation is 0 or 3)
            {
                newEnd = Math.Max(end, p.MatePosition + p.MateLength);
                newWiggle -= newEnd - end;
            }
            else
            {
                newEnd = Math.Min(end, p.MatePosition);
                newWiggle -= end - newEnd;
            }

            if (newWiggle <= 0)
                return false;
        }
        else if (svClass <= 1)
        {
            int change;
            if (svClass == 0)
            {
                newStart = Math.Max(start, p.MatePosition + p.MateLength);
                newEnd = Math.Max(end, p.Position + p.Length);
                newWiggle = Math.Min(p.MaxNormal - (newStart - p.MatePosition), p.MaxNormal - (newEnd - p.Position));
                change = wiggle - Math.Max(newStart - start, newEnd - end);
            }
            else
            {
                newStart = Math.Min(start, p.MatePosition);
                newEnd = Math.Min(end, p.Position);
                newWiggle = Math.Min(p.MaxNormal - (p.MatePosition + p.MateLength - newStart),
                    p.MaxNormal - (p.Position + p.Length - newEnd));
                change = wiggle - Math.Max(start - newStart, end - newEnd);
            }

            newWiggle = Math.Min(newWiggle, change);
            if (newStart >= newEnd || newWiggle < 0)
                return false;
        }
        else if (svClass == DellyDeletion)
        {
            newStart = Math.Max(start, p.MatePosition + p.MateLength);
            newEnd = Math.Min(end, p.Position);
            newWiggle = p.Position + p.Length - p.MatePosition - p.MaxNormal - (newEnd - newStart);
            newWiggle = Math.Max(newWiggle, wiggle + (end - start) - (newEnd - newStart));
            if (newStart >= newEnd || newWiggle > 0)
                return false;
        }
        else
        {
            newStart = Math.Min(start, p.MatePosition);
            newEnd = Math.Max(end, p.Position + p.Length);
            newWiggle = p.Position - (p.MatePosition + p.MateLength) + p.MaxNormal - (newEnd - newStart);
            newWiggle = Math.Min(newWiggle, wiggle - ((newEnd - newStart) - (end - start)));
            if (newStart >= newEnd || newWiggle < 0)
                return false;
        }

        (start, end, wiggle) = (newStart, newEnd, newWiggle);
        return true;
    }

    #endregion

    #region Merging (shortpe.h mergeSort)

    /// <summary>
    /// Merges assembled split-read calls into the paired-end calls: a split-read call within both confidence
    /// intervals of an imprecise call of its class refines it, otherwise it is appended.
    /// </summary>
    private static void MergePairedAndSplit(List<DellyRecord> calls, List<SrRecord> splitRecords)
    {
        calls.Sort(DellyRecord.Compare);
        var survivors = RemovePreciseDuplicates(splitRecords, out var sorted);
        var unique = new HashSet<SrRecord>(survivors, ReferenceEqualityComparer.Instance);

        for (int svClass = 0; svClass <= DellyClassCount; svClass++)
        {
            foreach (var split in sorted)
            {
                if (split.SvClass != svClass || split.Assembled is not { } assembled)
                    continue;

                var key = new DellyRecord
                {
                    Chromosome = split.Chromosome, Chromosome2 = split.Chromosome,
                    Start = Math.Max(0, split.Start - DellyMergeSearchWindow), End = split.End, SvClass = -1
                };
                // std::lower_bound (augmented records move in place, so the list may be slightly unsorted).
                int low = 0, count = calls.Count;
                while (count > 0)
                {
                    int half = count / 2;
                    if (DellyRecord.Compare(calls[low + half], key) < 0)
                    {
                        low += half + 1;
                        count -= half + 1;
                    }
                    else
                    {
                        count = half;
                    }
                }

                bool exists = false;
                for (int k = low; k < calls.Count && Math.Abs(calls[k].Start - split.Start) < DellyMergeSearchWindow; k++)
                {
                    var call = calls[k];
                    if (call.SvClass != svClass || call.Precise || split.Chromosome != call.Chromosome ||
                        split.Chromosome2 != call.Chromosome2)
                        continue;
                    if (call.Start + call.CiPosLow < split.Start && split.Start < call.Start + call.CiPosHigh &&
                        call.End + call.CiEndLow < split.End && split.End < call.End + call.CiEndHigh)
                    {
                        exists = true;
                        call.Start = split.Start;
                        call.End = split.End;
                        Refine(call, split, assembled);
                        call.QualitySum += split.QualitySum;
                    }
                }

                if (!exists && unique.Contains(split))
                {
                    var added = new DellyRecord
                    {
                        Chromosome = split.Chromosome, Chromosome2 = split.Chromosome2,
                        Start = split.Start, End = split.End, SvClass = svClass, QualitySum = split.QualitySum,
                        ReferenceAllele = assembled.ReferenceAllele, AlternateAllele = assembled.AlternateAllele
                    };
                    Refine(added, split, assembled);
                    calls.Add(added);
                    calls.Sort(DellyRecord.Compare);
                }
            }
        }

        static void Refine(DellyRecord call, SrRecord split, AssembledBreakpoint assembled)
        {
            call.CiPosLow = call.CiEndLow = -assembled.ConfidenceInterval;
            call.CiPosHigh = call.CiEndHigh = assembled.ConfidenceInterval;
            call.SrMapQuality = split.MedianQuality;
            call.SrSupport = split.Support;
            call.InsertLength = assembled.InsertionLength;
            call.HomologyLength = assembled.HomologyLength;
            call.AlignmentQuality = (float)assembled.AlignmentQuality;
            call.Precise = true;
            call.Consensus = assembled.Consensus;
            call.ConsensusBreakpoint = assembled.ConsensusBreakpoint;
        }
    }

    #endregion

    #region Genotyping (coverage.h annotateCoverage)

    private sealed class DellyCounts
    {
        public readonly List<int> ReferencePairs = new(), VariantPairs = new(), ReferenceReads = new(), VariantReads = new();
        public int ReferenceReadsSeen, ReferencePairsSeen, Left, Middle, Right;
    }

    private sealed record DellyProbe(
        int RegionStart, int Breakpoint, int HomologyLeft, int HomologyRight, int Call, bool Second,
        string Variant, string Reference);

    private static List<DellyProbe>[] GenerateProbes(List<DellyRecord> calls, string[] references)
    {
        var probes = references.Select(_ => new List<DellyProbe>()).ToArray();
        for (int i = 0; i < calls.Count; i++)
        {
            var call = calls[i];
            if (!call.Precise)
                continue;
            if (SplitAlign(call.SvClass, call.Start, call.End, call.Consensus, call.InsertLength,
                    references[call.Chromosome], references[call.Chromosome2]) is not { } aligned)
                continue;
            var (_, reference, _, split) = aligned;

            for (int side = 0; side < 2; side++)
            {
                bool second = side == 1;
                int consensusAt = second ? split.ConsensusEnd : split.ConsensusStart;
                int cutStart = consensusAt - split.HomologyLeft - DellyMinFlankSize;
                int cutEnd = consensusAt + split.HomologyRight + DellyMinFlankSize;

                // coverage.h _cutRefStart / _cutRefEnd: which end of the reference gap belongs to this breakend.
                bool fiveToThree = call.SvClass == DellyDuplication || call.SvClass == DellyTranslocation + 3;
                int referenceAt = second != fiveToThree ? split.ReferenceEnd : split.ReferenceStart;
                int referenceStart = referenceAt - (split.HomologyLeft + DellyMinFlankSize);
                int referenceEnd = referenceAt + split.HomologyRight + DellyMinFlankSize;

                int chromosome = second ? call.Chromosome2 : call.Chromosome;
                int breakpoint = second ? call.End : call.Start;
                probes[chromosome].Add(new DellyProbe(
                    Math.Max(0, breakpoint - DellyMinFlankSize), breakpoint, split.HomologyLeft, split.HomologyRight,
                    i, second,
                    Cut(call.Consensus, cutStart, cutEnd), Cut(reference, referenceStart, referenceEnd)));
            }
        }

        return probes.Select(p => p.OrderBy(x => x.Breakpoint).ToList()).ToArray();

        static string Cut(string s, int from, int to)
        {
            from = Math.Clamp(from, 0, s.Length);
            return s[from..Math.Clamp(to, from, s.Length)];
        }
    }

    /// <summary>coverage.h <c>_editDistanceHW</c>: score above 0.7 means the read supports the probe.</summary>
    private static (double Score, int Distance) ProbeScore(string probe, string read)
    {
        int distance = SplitReadConsensusAlignment.InfixEditDistance(probe, read);
        return ((1.0 - DellyMinFlankIdentity) * probe.Length / (distance + 1), distance);
    }

    /// <summary>coverage.h <c>_editDistGenoQual</c>.</summary>
    private static int ReadGenotypeQuality(int referenceDistance, int variantDistance, int mappingQuality)
    {
        double weight = Math.Log10(DellyMinFlankIdentity / (1.0 - DellyMinFlankIdentity));
        double exponent = Math.Min(4.0, Math.Abs(referenceDistance - variantDistance) * weight);
        int quality = Math.Min((int)(10.0 * Math.Log10(1.0 + Math.Pow(10.0, exponent))), DellyGenotypeQualityCap);
        return Math.Min(quality, mappingQuality);
    }

    private static List<DellyStructuralVariant> Genotype(
        List<DellyRecord> calls, List<SequenceIO.SamRecord> records, Dictionary<string, int> index,
        List<string> names, string[] references, DellyLibrary library)
    {
        var counts = calls.Select(_ => new DellyCounts()).ToArray();
        if (calls.Count > 0)
            CountSupport(calls, counts, records, index, references, library);

        var result = new List<DellyStructuralVariant>();
        for (int i = 0; i < calls.Count; i++)
        {
            var call = calls[i];
            var count = counts[i];
            // modvcf.h: in discovery mode, calls with fewer than 2 variant observations are dropped.
            if ((call.SrSupport == 0 && call.PeSupport == 0) ||
                count.VariantPairs.Count + count.VariantReads.Count < 2)
                continue;
            result.Add(ToOutput(call, count, names, references));
        }

        return result;
    }

    private static void CountSupport(
        List<DellyRecord> calls, DellyCounts[] counts, List<SequenceIO.SamRecord> records,
        Dictionary<string, int> index, string[] references, DellyLibrary library)
    {
        var cutoffs = DellyCutoffs.Of(library);
        var probes = GenerateProbes(calls, references);
        var withCalls = new bool[references.Length];
        foreach (var call in calls)
        {
            withCalls[call.Chromosome] = true;
            withCalls[call.Chromosome2] = true;
        }

        // Mates on other chromosomes: (name, chromosome, position, mate chromosome, mate position) -> (clipped, MAPQ).
        var farMates = new Dictionary<(string, int, int, int, int), (bool Clipped, int Quality)>();
        var byChromosome = records.GroupBy(r => index[r.ReferenceName]).ToDictionary(g => g.Key, g => g.ToList());

        for (int chromosome = 0; chromosome < references.Length; chromosome++)
        {
            if (!withCalls[chromosome] || !byChromosome.TryGetValue(chromosome, out var reads))
                continue;
            int length = references[chromosome].Length;
            var fragments = new int[length];
            var bases = new int[length];
            var chromosomeProbes = probes[chromosome];
            var occupied = new bool[length];
            foreach (var probe in chromosomeProbes)
            {
                for (int k = probe.RegionStart; k < Math.Min(probe.Breakpoint + DellyMinFlankSize, length); k++)
                    occupied[k] = true;
            }

            var spanning = new List<(int Position, int SvClass, int Call, int OtherChromosome, int OtherPosition)>();
            for (int i = 0; i < calls.Count; i++)
            {
                var call = calls[i];
                if (call.PeSupport == 0)
                    continue;
                if (call.Chromosome == chromosome && call.Start < length)
                    spanning.Add((call.Start, call.SvClass, i, call.Chromosome2, call.End));
                if (call.Chromosome2 == chromosome && call.End < length)
                    spanning.Add((call.End, call.SvClass, i, call.Chromosome, call.Start));
            }

            spanning = spanning.OrderBy(s => s.Position).ToList();
            var isSpanPoint = new bool[length];
            foreach (var point in spanning)
                isSpanPoint[point.Position] = true;

            var nearMates = new Dictionary<(string, int, int, int, int), (bool Clipped, int Quality)>();
            var sameStart = new HashSet<string>(StringComparer.Ordinal);
            int lastPosition = 0;
            foreach (var record in reads)
            {
                if ((record.Flag & (SamSecondary | SamQcFail | SamDuplicate | SamSupplementary | SamUnmapped | SamMateUnmapped)) != 0 ||
                    record.MappingQuality < DellyMinGenotypingQuality)
                    continue;

                int position = record.Position - 1;
                int queryLength = QueryLength(record);
                var operations = ParseCigarOperations(record.Cigar);
                int referenceOffset = 0, leadingClip = 0;
                bool softClip = false, clipped = false;
                for (int k = 0; k < operations.Count; k++)
                {
                    var (op, size) = operations[k];
                    switch (op)
                    {
                        case 'M':
                            for (int b = 0; b < size; b++, referenceOffset++)
                            {
                                if (position + referenceOffset < length && bases[position + referenceOffset] < ushort.MaxValue - 1)
                                    bases[position + referenceOffset]++;
                            }

                            break;
                        case 'D' or 'N':
                            referenceOffset += size;
                            break;
                        case 'S':
                            softClip = clipped = true;
                            if (k == 0) leadingClip = size;
                            break;
                        case 'H':
                            clipped = true;
                            break;
                    }
                }

                if (queryLength >= 2 * DellyMinFlankSize)
                    CountJunctionRead(record, position, queryLength, leadingClip, softClip, clipped);

                int mate = MateChromosome(record, index);
                if ((record.Flag & SamPaired) == 0 || mate < 0 || !withCalls[mate])
                    continue;
                CountPair(record, position, queryLength, operations, softClip, mate);
            }

            // Read depth left of, inside and right of every call that starts here.
            for (int i = 0; i < calls.Count; i++)
            {
                var call = calls[i];
                if (call.Chromosome != chromosome)
                    continue;
                bool pointLike = call.SvClass >= DellyTranslocation || call.SvClass == DellyInsertion;
                int half = pointLike ? 500 : (call.End - call.Start) / 2;
                bool small = pointLike || call.End - call.Start <= DellyIndelSize;
                var depth = small ? bases : fragments;
                counts[i].Left = Sum(depth, Math.Max(call.Start - half, 0), call.Start);
                counts[i].Middle = pointLike
                    ? Sum(depth, Math.Max(call.Start - half, 0), call.Start + half)
                    : Sum(depth, call.Start, call.End);
                counts[i].Right = pointLike
                    ? Sum(depth, call.Start, call.Start + half)
                    : Sum(depth, call.End, call.End + half);
            }

            void CountJunctionRead(
                SequenceIO.SamRecord record, int position, int queryLength, int leadingClip, bool softClip, bool clipped)
            {
                int begin = Math.Max(0, position - leadingClip);
                bool near = false;
                for (int k = begin; k < position + queryLength && k < length && !near; k++)
                    near = occupied[k];
                if (!near)
                    return;

                int low = 0, high = chromosomeProbes.Count;
                while (low < high)
                {
                    int middle = (low + high) / 2;
                    if (chromosomeProbes[middle].Breakpoint < begin) low = middle + 1;
                    else high = middle;
                }

                for (int p = low; p < chromosomeProbes.Count && position + queryLength >= chromosomeProbes[p].Breakpoint; p++)
                {
                    var probe = chromosomeProbes[p];
                    var count = counts[probe.Call];
                    if (count.ReferenceReads.Count + count.VariantReads.Count >= DellyMaxGenotypingReads)
                        continue;
                    bool spans = !clipped &&
                                 position + DellyMinFlankSize + probe.HomologyLeft <= probe.Breakpoint &&
                                 position + queryLength >= probe.Breakpoint + DellyMinFlankSize + probe.HomologyRight;
                    if (!softClip && !spans)
                        continue;

                    string sequence = record.Sequence.ToUpperInvariant();
                    int svClass = calls[probe.Call].SvClass;
                    // split.h _adjustOrientation.
                    bool reverse = svClass is 0 or DellyTranslocation ? probe.Second
                        : svClass is 1 or DellyTranslocation + 1 && !probe.Second;
                    if (reverse)
                        sequence = DnaSequence.GetReverseComplementString(sequence);

                    var (variantScore, variantDistance) = ProbeScore(probe.Variant, sequence);
                    var (referenceScore, referenceDistance) = ProbeScore(probe.Reference, sequence);
                    if (referenceScore <= 0.7 && variantScore <= 0.7)
                        continue;
                    int quality = ReadGenotypeQuality(referenceDistance, variantDistance, record.MappingQuality);
                    if (referenceScore > variantScore)
                    {
                        if (++count.ReferenceReadsSeen % 2 == 1)
                            count.ReferenceReads.Add(quality);
                    }
                    else
                    {
                        count.VariantReads.Add(quality);
                    }
                }
            }

            void CountPair(
                SequenceIO.SamRecord record, int position, int queryLength, List<(char Op, int Length)> operations,
                bool softClip, int mate)
            {
                int matePosition = record.MatePosition - 1;
                if (position > lastPosition)
                {
                    sameStart.Clear();
                    lastPosition = position;
                }

                bool first = chromosome == mate
                    ? position < matePosition || (position == matePosition && !sameStart.Contains(record.ReadName))
                    : chromosome < mate;
                var mates = chromosome == mate ? nearMates : farMates;
                if (first)
                {
                    if (chromosome == mate && position == matePosition)
                        sameStart.Add(record.ReadName);
                    mates[(record.ReadName, chromosome, position, mate, matePosition)] = (softClip, record.MappingQuality);
                    return;
                }

                if (!mates.Remove((record.ReadName, mate, matePosition, chromosome, position), out var other))
                    return;
                int quality = Math.Min(other.Quality, record.MappingQuality);
                bool pairClipped = other.Clipped || softClip;
                if (quality < DellyMinGenotypingQuality)
                    return;

                if (chromosome == mate)
                {
                    int midPoint = position + AlignedLength(operations) / 2;
                    if (midPoint < length && fragments[midPoint] < ushort.MaxValue - 1)
                        fragments[midPoint]++;
                }

                int outer = position < matePosition
                    ? matePosition + queryLength - position
                    : position + queryLength - matePosition;
                if (cutoffs.Median == 0)
                    return;

                int type = PairType(record, record.Position, record.MatePosition);
                bool normalSize = outer >= cutoffs.MinNormal && outer <= cutoffs.MaxNormal;
                if (!pairClipped && type == 2 && normalSize && chromosome == mate)
                {
                    // A proper pair spans the breakpoints inside its central 80 %.
                    int span = (int)(0.8 * outer);
                    int start = Math.Min(position, matePosition) + (outer - span) / 2;
                    if (AnySpanPoint(start, start + span))
                    {
                        for (int s = FirstSpanPoint(start); s < spanning.Count && start + span >= spanning[s].Position; s++)
                        {
                            var count = counts[spanning[s].Call];
                            if (++count.ReferencePairsSeen % 2 == 1)
                                count.ReferencePairs.Add(quality);
                        }
                    }
                }

                if (type != 2 || !normalSize || chromosome != mate)
                {
                    int svClass = DiscordantClass(record, chromosome, mate, cutoffs.MaxInsert);
                    if (svClass == -1)
                        return;
                    bool reverse = (record.Flag & SamReverse) != 0;
                    int begin = reverse ? Math.Max(0, position + queryLength - cutoffs.MaxNormal) : position;
                    int end = Math.Min(reverse ? position + queryLength : position + cutoffs.MaxNormal, length);
                    if (!AnySpanPoint(begin, end))
                        return;
                    for (int s = FirstSpanPoint(begin); s < spanning.Count && end >= spanning[s].Position; s++)
                    {
                        var point = spanning[s];
                        if (svClass == point.SvClass && mate == point.OtherChromosome &&
                            Math.Abs(matePosition - point.OtherPosition) < cutoffs.MaxNormal)
                            counts[point.Call].VariantPairs.Add(quality);
                    }
                }
            }

            bool AnySpanPoint(int from, int to)
            {
                for (int k = Math.Max(0, from); k < to && k < length; k++)
                {
                    if (isSpanPoint[k])
                        return true;
                }

                return false;
            }

            int FirstSpanPoint(int position)
            {
                int low = 0, high = spanning.Count;
                while (low < high)
                {
                    int middle = (low + high) / 2;
                    if (spanning[middle].Position < position) low = middle + 1;
                    else high = middle;
                }

                return low;
            }
        }

        static int Sum(int[] depth, int from, int to)
        {
            int sum = 0;
            for (int k = Math.Max(0, from); k < Math.Min(to, depth.Length); k++)
                sum += depth[k];
            return sum;
        }
    }

    #endregion

    #region Genotype likelihoods and output (bolog.h, modvcf.h)

    /// <summary>
    /// bolog.h <c>_computeGLs</c> of a diploid locus: genotype, PL (0/0, 0/1, 1/1) and GQ from the qualities of the
    /// reference and variant observations.
    /// </summary>
    private static (string Genotype, int[]? PhredLikelihoods, int Quality) DellyGenotype(
        List<int> reference, List<int> variant)
    {
        static double Probability(int phred) => Math.Pow(10, -(phred / 10.0));

        double homVariant = 0, het = 0, homReference = 0;
        foreach (int quality in reference)
        {
            double p = Probability(quality);
            homVariant += Math.Log10(p);
            het += Math.Log10(p + (1 - p));
            homReference += Math.Log10(1 - p);
        }

        foreach (int quality in variant)
        {
            double p = Probability(quality);
            homVariant += Math.Log10(1 - p);
            het += Math.Log10((1 - p) + p);
            homReference += Math.Log10(p);
        }

        int depth = reference.Count + variant.Count;
        het += -depth * Math.Log10(2);

        double[] likelihoods = { homVariant, het, homReference };
        int best = 0;
        for (int g = 1; g <= 2; g++)
        {
            if (likelihoods[g] >= likelihoods[best])
                best = g;
        }

        double top = likelihoods[best];
        for (int g = 0; g <= 2; g++)
            likelihoods[g] = Math.Max(likelihoods[g] - top, DellySmallestLog10Likelihood);

        var rounded = likelihoods.Select(l => (int)Math.Round(-10 * l, MidpointRounding.AwayFromZero)).ToArray();
        if (depth == 0 || rounded.Sum() <= 0)
            return ("./.", null, 0);

        double sum = Probability(rounded[0]) + Probability(rounded[1]) + Probability(rounded[2]);
        double error = Math.Max(Math.Log10(1 - 1 / sum), DellySmallestLog10Likelihood);
        int genotypeQuality = (int)Math.Round(-10 * error, MidpointRounding.AwayFromZero);

        // VCF PL order 0/0, 0/1, 1/1, computed from the single-precision GL as DELLY does.
        var phred = new[] { likelihoods[2], likelihoods[1], likelihoods[0] }
            .Select(l => (int)Math.Max(0f, MathF.Round(-10.0f * (float)l, MidpointRounding.AwayFromZero)))
            .ToArray();
        return (best switch { 0 => "1/1", 1 => "0/1", _ => "0/0" }, phred, genotypeQuality);
    }

    private static DellyStructuralVariant ToOutput(
        DellyRecord call, DellyCounts count, List<string> names, string[] references)
    {
        string chromosome = references[call.Chromosome];
        bool translocation = call.SvClass >= DellyTranslocation;
        int position = Math.Max(0, call.Start - 1) + 1;
        int end = Math.Min(Math.Max(1, call.End), references[call.Chromosome2].Length);
        int orientation = translocation ? call.SvClass - DellyTranslocation : call.SvClass;

        // coverage.h: calls without exact alleles get the anchor base and a symbolic / breakend ALT.
        string reference = call.ReferenceAllele
            ?? chromosome.Substring(Math.Clamp(call.Start - 1, 0, chromosome.Length - 1), 1);
        string alternate;
        if (call.AlternateAllele is { } exact)
        {
            alternate = exact;
        }
        else if (translocation)
        {
            string mate = $"{names[call.Chromosome2]}:{call.End}";
            alternate = orientation switch
            {
                0 => $"{reference}]{mate}]",
                1 => $"[{mate}[{reference}",
                2 => $"{reference}[{mate}[",
                _ => $"]{mate}]{reference}"
            };
        }
        else
        {
            alternate = call.SvClass switch
            {
                DellyDeletion => "<DEL>",
                DellyDuplication => "<DUP>",
                DellyInsertion => "<INS>",
                _ => "<INV>"
            };
        }

        int vcfEnd = position;
        if (!translocation)
            vcfEnd = alternate.StartsWith('<') ? Math.Max(end, position) : position - 1 + reference.Length;

        int homology = call.Precise ? call.HomologyLength : 0;
        if (!translocation)
        {
            int referenceHomology = ReferenceHomology(chromosome, call.Start, Math.Min(call.End, chromosome.Length),
                call.SvClass == DellyInsertion, call.AlternateAllele);
            if (referenceHomology > 0)
                homology = referenceHomology;
        }

        var (genotype, phred, quality) = call.Precise
            ? DellyGenotype(count.ReferenceReads, count.VariantReads)
            : DellyGenotype(count.ReferencePairs, count.VariantPairs);

        int minimum = call.Chromosome == call.Chromosome2 ? 3 : 5;
        bool lowQuality = (call.PeSupport < minimum || call.PeMapQuality < 20) &&
                          (call.SrSupport < minimum || call.SrMapQuality < 20);

        var (strand1, strand2) = (translocation ? call.SvClass - DellyTranslocation : call.SvClass) switch
        {
            0 => ('+', '+'),
            1 => ('-', '-'),
            2 when translocation => ('+', '-'),
            3 when translocation => ('-', '+'),
            DellyDuplication => ('-', '+'),
            _ => ('+', '-')
        };
        var breakpoint = new Breakpoint(names[call.Chromosome], position, strand1, names[call.Chromosome2], end, strand2,
            call.PeSupport + call.SrSupport, Math.Clamp(call.QualitySum, 0, 10_000))
        {
            Type = call.SvClass switch
            {
                DellyDeletion => SVType.Deletion,
                DellyDuplication => SVType.Duplication,
                DellyInsertion => SVType.Insertion,
                >= DellyTranslocation => SVType.Translocation,
                _ => SVType.Inversion
            },
            InsertionLength = call.SvClass == DellyInsertion ? call.InsertLength : null
        };

        int flanks = count.Left + count.Right;
        return new DellyStructuralVariant(
            breakpoint,
            call.Precise,
            vcfEnd,
            lowQuality ? "LowQual" : "PASS",
            call.PeSupport,
            call.PeMapQuality,
            call.SrSupport,
            call.SrMapQuality,
            (call.CiPosLow, call.CiPosHigh),
            (call.CiEndLow, call.CiEndHigh),
            call.InsertLength,
            homology,
            call.AlignmentQuality,
            call.Precise ? call.Consensus : null,
            call.ConsensusBreakpoint,
            reference,
            alternate,
            genotype,
            phred,
            quality,
            quality < 15 ? "LowQual" : "PASS",
            count.ReferencePairs.Count,
            count.VariantPairs.Count,
            count.ReferenceReads.Count,
            count.VariantReads.Count,
            count.Left,
            count.Middle,
            count.Right,
            flanks > 0
                ? (int)Math.Round(2.0 * count.Middle / flanks, MidpointRounding.AwayFromZero)
                : -1);
    }

    #endregion
}
