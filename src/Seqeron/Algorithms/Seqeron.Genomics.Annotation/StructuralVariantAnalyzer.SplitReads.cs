namespace Seqeron.Genomics.Annotation;

// Split-read analysis (SV-BREAKPOINT-001): soft-clip extraction, one-sided junction clustering,
// two-sided split-read breakpoints (DELLY), junction assembly and microhomology.
public static partial class StructuralVariantAnalyzer
{
    #region Constants

    // DELLY 2.8.5 `delly call` defaults (dellytools/delly src/delly.h): -c minimum clipping length,
    // -m minimum reference separation, -n maximum read separation, -z minimum clique size, -q minimum
    // mapping quality; graph pruning -j. Insertion/intra-chromosomal SVs smaller than 15 are dropped
    // (_svSizeCheck), and a breakpoint clique never spans more than 1000 bp.
    private const int DellyMinClipLength = 25;
    private const int DellyMinReferenceSeparation = 25;
    private const int DellyMaxReadSeparation = 40;
    private const int DellyMinCliqueSize = 2;
    private const int DellyMinMappingQuality = 1;
    private const int DellyGraphPruning = 1000;
    private const int DellyMinSplitReadSvSize = 15;
    private const int DellyMaxBreakpointOffset = 1000;

    // SAM FLAG bits (SAMv1 §1.4).
    private const int SamUnmapped = 0x4;
    private const int SamReverse = 0x10;
    private const int SamFirstOfPair = 0x40;
    private const int SamSecondary = 0x100;
    private const int SamQcFail = 0x200;
    private const int SamDuplicate = 0x400;
    private const int SamSupplementary = 0x800;

    #endregion

    #region CIGAR

    /// <summary>
    /// Parses a SAM CIGAR string (SAMv1 §1.4.6). "*" (and null/empty) gives no operations.
    /// </summary>
    /// <exception cref="ArgumentException">
    /// Unknown operation, missing length, or a clip that is not at an end of the alignment
    /// (H may only be first/last; S may only have H between itself and an end).
    /// </exception>
    private static List<(char Op, int Length)> ParseCigarOperations(string? cigar)
    {
        var operations = new List<(char Op, int Length)>();
        if (string.IsNullOrEmpty(cigar) || cigar == "*")
            return operations;

        long length = 0;
        bool hasLength = false;
        foreach (char c in cigar)
        {
            if (char.IsAsciiDigit(c))
            {
                length = length * 10 + (c - '0');
                hasLength = true;
                if (length > int.MaxValue)
                    throw InvalidCigar(cigar);
                continue;
            }

            if (!hasLength || !"MIDNSHP=X".Contains(c))
                throw InvalidCigar(cigar);
            operations.Add((c, (int)length));
            length = 0;
            hasLength = false;
        }

        if (hasLength)
            throw InvalidCigar(cigar);

        int first = 0, last = operations.Count - 1;
        if (first <= last && operations[first].Op == 'H') first++;
        if (first <= last && operations[last].Op == 'H') last--;
        if (first <= last && operations[first].Op == 'S') first++;
        if (first <= last && operations[last].Op == 'S') last--;
        for (int i = first; i <= last; i++)
        {
            if (operations[i].Op is 'H' or 'S')
                throw InvalidCigar(cigar);
        }

        return operations;

        static ArgumentException InvalidCigar(string value) => new($"Invalid CIGAR '{value}'.");
    }

    private static bool ConsumesReference(char op) => op is 'M' or 'D' or 'N' or '=' or 'X';

    private static bool ConsumesQuery(char op) => op is 'M' or 'I' or 'S' or '=' or 'X';

    private static bool IsAligned(char op) => op is 'M' or 'I' or 'D' or 'N' or '=' or 'X';

    #endregion

    #region Split Read Analysis

    /// <summary>
    /// Identifies split reads from soft-clipped alignments: one <see cref="SplitRead"/> per soft clip of at
    /// least <paramref name="minClipLength"/> bases.
    /// </summary>
    /// <remarks>
    /// CIGAR semantics follow SAMv1: M, D, N, = and X consume the reference; soft-clipped bases are present in
    /// SEQ, hard-clipped bases are not. <see cref="SplitRead.SupplementaryPosition"/> is the reference coordinate
    /// of the junction, the first reference base to the right of the cut: POS for a left clip, POS + aligned
    /// reference length for a right clip. When SEQ is "*" or empty the clipped sequence is empty.
    /// </remarks>
    /// <param name="alignments">Mapped reads (POS 1-based, CIGAR, SEQ); CIGAR "*" yields nothing.</param>
    /// <param name="minClipLength">
    /// Minimum soft-clip length, inclusive. Default 20: samblaster's <c>--minClipSize</c> (Faust &amp; Hall 2014;
    /// samblaster.cpp 0.1.26), also the <c>min_clip:20</c> split-read setting of LUMPY's <c>lumpyexpress</c> 0.3.1.
    /// Other tools differ (the DELLY stage of <see cref="FindSplitReadBreakpoints"/> requires more than 25).
    /// </param>
    /// <exception cref="ArgumentNullException"><paramref name="alignments"/> is null.</exception>
    /// <exception cref="ArgumentException">A CIGAR is invalid or does not match the SEQ length.</exception>
    public static IEnumerable<SplitRead> FindSplitReads(
        IEnumerable<(string ReadId, string Chromosome, int Position, string Cigar, string Sequence)> alignments,
        int minClipLength = 20)
    {
        ArgumentNullException.ThrowIfNull(alignments);
        return FindSplitReadsIterator(alignments, minClipLength);
    }

    private static IEnumerable<SplitRead> FindSplitReadsIterator(
        IEnumerable<(string ReadId, string Chromosome, int Position, string Cigar, string Sequence)> alignments,
        int minClipLength)
    {
        foreach (var (readId, chromosome, position, cigar, sequence) in alignments)
        {
            var operations = ParseCigarOperations(cigar);
            if (operations.Count == 0)
                continue;

            long referenceLength = operations.Where(o => ConsumesReference(o.Op)).Sum(o => (long)o.Length);
            bool hasSequence = HasSequence(readId, cigar, sequence, operations);

            bool aligned = false;
            foreach (var (op, length) in operations)
            {
                aligned |= IsAligned(op);
                if (op != 'S' || length < minClipLength)
                    continue;

                var side = aligned ? ClipSide.Right : ClipSide.Left;
                string clipped = "";
                if (hasSequence)
                    clipped = side == ClipSide.Left ? sequence[..length] : sequence[^length..];

                yield return new SplitRead(
                    ReadId: readId,
                    Chromosome: chromosome,
                    PrimaryPosition: position,
                    SupplementaryPosition: side == ClipSide.Left ? position : (int)(position + referenceLength),
                    ClipLength: length,
                    ClippedSequence: clipped)
                {
                    ClipSide = side
                };
            }
        }
    }

    /// <summary>
    /// True when SEQ is present; SAMv1 requires its length to equal the query length of the CIGAR.
    /// </summary>
    private static bool HasSequence(
        string readId, string cigar, string? sequence, List<(char Op, int Length)> operations)
    {
        if (string.IsNullOrEmpty(sequence) || sequence == "*")
            return false;

        long queryLength = operations.Where(o => ConsumesQuery(o.Op)).Sum(o => (long)o.Length);
        if (sequence.Length != queryLength)
            throw new ArgumentException(
                $"Read '{readId}': SEQ length {sequence.Length} differs from the query length {queryLength} of CIGAR '{cigar}'.");

        return true;
    }

    /// <summary>
    /// Clusters split reads into breakpoints with <see cref="FindBreakpoints"/> (same junction clustering and
    /// defaults).
    /// </summary>
    /// <param name="splitReads">Split reads.</param>
    /// <param name="clusterDistance">Maximum gap between adjacent junctions (default 5, ClipCrop).</param>
    /// <param name="minSupport">Minimum supporting reads (default 2).</param>
    /// <exception cref="ArgumentNullException"><paramref name="splitReads"/> is null.</exception>
    public static IEnumerable<Breakpoint> ClusterSplitReads(
        IEnumerable<SplitRead> splitReads,
        int clusterDistance = DefaultBreakpointClusterTolerance,
        int minSupport = DefaultBreakpointMinSupport) =>
        FindBreakpoints(splitReads, clusterDistance, minSupport);

    /// <summary>
    /// Detects one-sided breakpoints (junctions) from split (soft-clipped) reads. Each split read
    /// contributes its aligned/clipped junction coordinate (the single-base breakpoint, i.e. the
    /// "marginal point between a clipped sequence and matched sequence" of Suzuki et al. 2011);
    /// reads on the same chromosome, clipped on the same side, whose junctions agree within
    /// <paramref name="clusterTolerance"/> are grouped, and a breakpoint is reported for every group
    /// meeting <paramref name="minSupport"/>.
    /// </summary>
    /// <remarks>
    /// Method (source-traceable):
    /// <list type="number">
    /// <item>The per-read breakpoint coordinate is <see cref="SplitRead.SupplementaryPosition"/>, the
    /// junction between aligned and clipped portions (ClipCrop, Suzuki et al. 2011).</item>
    /// <item>Left- and right-clipped reads are never combined (SoftSearch, Hart et al. 2013: "combined if the
    /// left/right orientation is in the same direction"; ClipCrop L-/R-breakpoints). Within a chromosome and
    /// side, junctions are sorted and split where the gap to the previous junction exceeds
    /// <paramref name="clusterTolerance"/> (ClipCrop "clustered within 5-base differences").</item>
    /// <item>A cluster is reported only when it contains at least <paramref name="minSupport"/> reads
    /// (SoftSearch: "at least x soft-clipped reads beginning at position y").</item>
    /// </list>
    /// The reported coordinate is the mean of the member junctions rounded half up, as ClipCrop 0.1.7 reports a
    /// cluster (<c>cluster_breaks.js</c>: <c>Math.floor(sum/num + 0.5)</c>); DELLY likewise averages the members of
    /// a split-read cluster. <see cref="RefineBreakpoint"/> instead returns the most frequent junction. Position2 repeats Position1: clipped reads alone do not locate the
    /// partner breakend (use <see cref="FindSplitReadBreakpoints"/> with the split alignments for that).
    /// Strand1 is '+' when the aligned segment lies left of the junction (right clip) and '-' when it lies right
    /// of it (left clip); reads of unknown side give '+'. Strand2 is the opposite strand by convention.
    /// Quality is the number of supporting reads (no probability model is defined for clip counts).
    /// </remarks>
    /// <param name="splitReads">Split reads, each carrying its junction coordinate and clip side.</param>
    /// <param name="clusterTolerance">Maximum junction-position gap (bases) between adjacent reads of one breakpoint (ClipCrop, default 5).</param>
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
        foreach (var cluster in ClusterJunctions(splitReads, clusterTolerance))
        {
            if (cluster.Count >= minSupport)
                yield return CreateBreakpoint(cluster);
        }
    }

    /// <summary>
    /// Single-linkage clusters of junctions per (chromosome, clip side), in chromosome/side/position order.
    /// </summary>
    private static IEnumerable<List<SplitRead>> ClusterJunctions(IEnumerable<SplitRead> splitReads, int tolerance)
    {
        var reads = splitReads
            .OrderBy(r => r.Chromosome, StringComparer.Ordinal)
            .ThenBy(r => r.ClipSide)
            .ThenBy(r => r.SupplementaryPosition)
            .ToList();

        var cluster = new List<SplitRead>();
        foreach (var read in reads)
        {
            if (cluster.Count > 0)
            {
                var previous = cluster[^1];
                // 64-bit gap: coordinates may span the full Int32 range.
                bool same = previous.Chromosome == read.Chromosome &&
                            previous.ClipSide == read.ClipSide &&
                            Math.Abs((long)read.SupplementaryPosition - previous.SupplementaryPosition) <= tolerance;
                if (!same)
                {
                    yield return cluster;
                    cluster = new List<SplitRead>();
                }
            }

            cluster.Add(read);
        }

        if (cluster.Count > 0)
            yield return cluster;
    }

    private static Breakpoint CreateBreakpoint(List<SplitRead> cluster)
    {
        int position = RoundHalfUp(cluster.Average(r => (double)r.SupplementaryPosition));
        bool leftClip = cluster[0].ClipSide == ClipSide.Left;

        return new Breakpoint(
            Chromosome1: cluster[0].Chromosome,
            Position1: position,
            Strand1: leftClip ? '-' : '+',
            Chromosome2: cluster[0].Chromosome,
            Position2: position,
            Strand2: leftClip ? '+' : '-',
            SupportingReads: cluster.Count,
            Quality: cluster.Count);
    }

    /// <summary>
    /// Refines a candidate breakpoint region to a single-base junction: the junctions inside the region are
    /// clustered as in <see cref="FindBreakpoints"/>, the best-supported cluster is chosen (ties: the leftmost
    /// junction) and its most frequent junction is returned (several equally frequent ones: their rounded mean);
    /// <see langword="null"/> when no split read supports the region. The region bounds are inclusive.
    /// </summary>
    /// <remarks>
    /// The breakpoint is the position where clipped reads accumulate (SoftSearch, Hart et al. 2013); reads more
    /// than the ClipCrop tolerance apart, or clipped on opposite sides, support different breakpoints and are
    /// never averaged together.
    /// </remarks>
    /// <param name="chromosome">Chromosome of the candidate region.</param>
    /// <param name="regionStart">Inclusive start of the candidate region (reference coordinate).</param>
    /// <param name="regionEnd">Inclusive end of the candidate region (reference coordinate).</param>
    /// <param name="splitReads">Split reads to draw junction support from.</param>
    /// <param name="clusterTolerance">Maximum junction gap within one breakpoint (default 5).</param>
    /// <exception cref="ArgumentNullException"><paramref name="splitReads"/> is null.</exception>
    public static int? RefineBreakpoint(
        string chromosome,
        int regionStart,
        int regionEnd,
        IEnumerable<SplitRead> splitReads,
        int clusterTolerance = DefaultBreakpointClusterTolerance)
    {
        ArgumentNullException.ThrowIfNull(splitReads);

        var inRegion = splitReads.Where(r => r.Chromosome == chromosome &&
                                             r.SupplementaryPosition >= regionStart &&
                                             r.SupplementaryPosition <= regionEnd);

        var best = ClusterJunctions(inRegion, clusterTolerance)
            .OrderByDescending(c => c.Count)
            .ThenBy(c => c[0].SupplementaryPosition)
            .FirstOrDefault();

        if (best is null)
            return null;

        var groups = best.GroupBy(r => r.SupplementaryPosition).ToList();
        int maxCount = groups.Max(g => g.Count());
        return (int)Math.Round(groups.Where(g => g.Count() == maxCount).Average(g => (double)g.Key));
    }

    private static int RoundHalfUp(double value) => (int)Math.Floor(value + 0.5);

    #endregion

    #region Two-sided split-read breakpoints (DELLY)

    private readonly record struct Junction(
        int SequencePosition, int ReferenceIndex, int ReferencePosition, bool LeftClipped, int ReadStart,
        bool Forward, int MappingQuality);

    private readonly record struct SplitRecord(
        int Chromosome, int Position, int Chromosome2, int Position2, int ReadStart, int SequenceStart,
        int Quality, int InsertLength, int Read);

    // DELLY structural-variant classes (src/tags.h): 0 = 3to3 and 1 = 5to5 inversion, 2 deletion,
    // 3 duplication, 4 insertion, 5..8 translocation (3to3, 5to5, 3to5, 5to3).
    private const int DellyDeletion = 2;
    private const int DellyDuplication = 3;
    private const int DellyInsertion = 4;
    private const int DellyTranslocation = 5;
    private const int DellyClassCount = 9;

    /// <summary>
    /// Detects two-sided breakpoints from split alignments with the short-read split-read method of DELLY
    /// (Rausch et al. 2012; dellytools/delly 2.8.5 <c>shortpe.h</c>, <c>junction.h</c>, <c>cluster.h</c>).
    /// </summary>
    /// <remarks>
    /// <list type="number">
    /// <item>Every alignment record of a read (primary, supplementary, secondary) yields junctions: soft or hard
    /// clips longer than <paramref name="minClipLength"/> and both ends of CIGAR deletions/insertions longer than
    /// <paramref name="minReferenceSeparation"/>, each with its offset in the original read.</item>
    /// <item>The junctions of one read, ordered by read offset, are paired; their clip sides and strands give the
    /// class (deletion, duplication, inversion, insertion, translocation).</item>
    /// <item>Records of one class are clustered (graph of compatible breakpoints, one clique per connected
    /// component); a clique needs <paramref name="minSupport"/> different templates. Positions are the integer
    /// means over the clique. Intra-chromosomal events shorter than 15 bp are dropped.</item>
    /// </list>
    /// Coordinates follow DELLY/VCF: a breakend is the 1-based position of the base to its left (POS = last base
    /// before a deletion, END = last deleted base). Strand '+' means the joined segment lies left of the breakend
    /// (3'), '-' right of it (5'). For translocations Chromosome1 is the later chromosome in the order.
    /// <see cref="Breakpoint.Quality"/> is DELLY's SRMAPQ (mean mapping quality of the clique) and
    /// <see cref="Breakpoint.SupportingReads"/> its split-read support. Duplicate, QC-failed and unmapped records
    /// are ignored. Consensus assembly and base-exact re-alignment against the reference are done by
    /// <see cref="AssembleSplitReadBreakpoints"/>.
    /// One deliberate difference: a clip is "leading" when no aligned base precedes it, so a leading H followed by
    /// S is not mistaken for a trailing clip.
    /// </remarks>
    /// <param name="alignments">SAM records of one or more samples.</param>
    /// <param name="minClipLength">Clips must be longer than this (-c, 25).</param>
    /// <param name="minReferenceSeparation">CIGAR indels and event sizes must exceed this (-m, 25).</param>
    /// <param name="maxReadSeparation">Maximum read-offset gap between paired junctions and base breakpoint wobble (-n, 40).</param>
    /// <param name="minSupport">Minimum supporting templates (-z, 2; values below 2 act as 2, as in DELLY).</param>
    /// <param name="minMappingQuality">Records below this MAPQ are ignored (-q, 1).</param>
    /// <param name="chromosomeOrder">
    /// Reference order (the @SQ order of the header); chromosomes not listed follow in ordinal order.
    /// </param>
    /// <exception cref="ArgumentNullException"><paramref name="alignments"/> is null.</exception>
    /// <exception cref="ArgumentException">A CIGAR is invalid.</exception>
    public static IReadOnlyList<Breakpoint> FindSplitReadBreakpoints(
        IEnumerable<SequenceIO.SamRecord> alignments,
        int minClipLength = DellyMinClipLength,
        int minReferenceSeparation = DellyMinReferenceSeparation,
        int maxReadSeparation = DellyMaxReadSeparation,
        int minSupport = DellyMinCliqueSize,
        int minMappingQuality = DellyMinMappingQuality,
        IReadOnlyList<string>? chromosomeOrder = null)
    {
        ArgumentNullException.ThrowIfNull(alignments);
        var (calls, chromosomeIndex, _) = DetectSplitReadCalls(alignments, minClipLength, minReferenceSeparation,
            maxReadSeparation, minSupport, minMappingQuality, chromosomeOrder);

        return calls
            .Select(c => c.Breakpoint)
            .OrderBy(b => chromosomeIndex[b.Chromosome1])
            .ThenBy(b => b.Position1)
            .ThenBy(b => chromosomeIndex[b.Chromosome2])
            .ThenBy(b => b.Position2)
            .ToList();
    }

    /// <summary>One clustered split-read breakpoint with the data the consensus stage needs.</summary>
    private sealed record SplitReadCall(
        Breakpoint Breakpoint, int SvClass, int Chromosome, int Chromosome2, int Start, int End, int InsertLength,
        long QualitySum, int CliqueSize, List<(int Record, int Read, int ReadStart)> Reads);

    /// <summary>The records used by the split-read stage, the chromosome order and the read ids.</summary>
    private readonly record struct SplitReadInput(
        List<SequenceIO.SamRecord> Records, List<string> Chromosomes, Dictionary<string, int> Templates)
    {
        // Ids 3t (first of pair) and 3t+1 (second / unpaired): consecutive only within a template.
        public int ReadId(SequenceIO.SamRecord record) =>
            3 * Templates[record.ReadName] + ((record.Flag & SamFirstOfPair) != 0 ? 0 : 1);
    }

    private static (List<SplitReadCall> Calls, Dictionary<string, int> ChromosomeIndex, SplitReadInput Input)
        DetectSplitReadCalls(
            IEnumerable<SequenceIO.SamRecord> alignments, int minClipLength, int minReferenceSeparation,
            int maxReadSeparation, int minSupport, int minMappingQuality, IReadOnlyList<string>? chromosomeOrder)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(minClipLength);
        ArgumentOutOfRangeException.ThrowIfNegative(minReferenceSeparation);
        ArgumentOutOfRangeException.ThrowIfNegative(maxReadSeparation);
        minSupport = Math.Max(minSupport, DellyMinCliqueSize);

        var records = alignments
            .Where(r => (r.Flag & (SamUnmapped | SamQcFail | SamDuplicate)) == 0 &&
                        r.MappingQuality >= minMappingQuality &&
                        r.ReferenceName != "*" && r.Position > 0)
            .ToList();

        var names = (chromosomeOrder ?? Array.Empty<string>())
            .Concat(records.Select(r => r.ReferenceName).OrderBy(n => n, StringComparer.Ordinal))
            .Distinct(StringComparer.Ordinal)
            .ToList();
        var chromosomeIndex = names.Select((n, i) => (n, i)).ToDictionary(x => x.n, x => x.i, StringComparer.Ordinal);

        // Reads (template name, first/other mate) numbered so that the two mates of a template are adjacent.
        var input = new SplitReadInput(records, names, new Dictionary<string, int>(StringComparer.Ordinal));
        var junctions = new SortedDictionary<int, List<Junction>>();
        foreach (var record in records)
        {
            input.Templates.TryAdd(record.ReadName, input.Templates.Count);
            int read = input.ReadId(record);
            if (!junctions.TryGetValue(read, out var list))
                junctions[read] = list = new List<Junction>();
            AddJunctions(record, chromosomeIndex[record.ReferenceName], minClipLength, minReferenceSeparation, list);
        }

        var candidates = Enumerable.Range(0, DellyClassCount).Select(_ => new List<SplitRecord>()).ToArray();
        foreach (var (read, list) in junctions)
        {
            if (list.Count < 2)
                continue;
            list.Sort((a, b) =>
                (a.SequencePosition, a.ReferenceIndex, a.ReferencePosition, a.LeftClipped, a.ReadStart, a.Forward, a.MappingQuality)
                .CompareTo((b.SequencePosition, b.ReferenceIndex, b.ReferencePosition, b.LeftClipped, b.ReadStart, b.Forward, b.MappingQuality)));
            SelectIntraChromosomal(read, list, minReferenceSeparation, maxReadSeparation, candidates);
            SelectTranslocations(read, list, maxReadSeparation, candidates);
        }

        var result = new List<SplitReadCall>();
        for (int svClass = 0; svClass < DellyClassCount; svClass++)
        {
            var sorted = candidates[svClass];
            sorted.Sort((a, b) =>
                (a.Chromosome, a.Position, a.Chromosome2, a.Position2, a.ReadStart, a.SequenceStart, a.InsertLength, a.Quality, a.Read)
                .CompareTo((b.Chromosome, b.Position, b.Chromosome2, b.Position2, b.ReadStart, b.SequenceStart, b.InsertLength, b.Quality, b.Read)));
            ClusterSplitRecords(sorted, svClass, maxReadSeparation, minSupport, names, result);
        }

        return (result, chromosomeIndex, input);
    }

    /// <summary>Junctions of one alignment record (DELLY <c>scanPEandSR</c> CIGAR walk and <c>_insertJunction</c>).</summary>
    private static void AddJunctions(
        SequenceIO.SamRecord record, int referenceIndex, int minClipLength, int minReferenceSeparation,
        List<Junction> junctions)
    {
        var operations = ParseCigarOperations(record.Cigar);

        // Length of the original read: query bases present plus hard-clipped ones.
        long readLength = operations.Where(o => ConsumesQuery(o.Op) || o.Op == 'H').Sum(o => (long)o.Length);
        bool forward = (record.Flag & SamReverse) == 0;
        int start = record.Position - 1;
        int readStart = (record.Flag & (SamSecondary | SamSupplementary)) == 0 ? start : -1;

        int referencePosition = start;
        int sequencePosition = 0;
        bool aligned = false;

        void Add(int offset, bool leftClipped) => junctions.Add(new Junction(
            forward ? offset : (int)(readLength - offset), referenceIndex, referencePosition, leftClipped,
            readStart, forward, record.MappingQuality));

        foreach (var (op, length) in operations)
        {
            aligned |= IsAligned(op);
            switch (op)
            {
                case 'M' or '=' or 'X':
                    sequencePosition += length;
                    referencePosition += length;
                    break;
                case 'D':
                    if (length > minReferenceSeparation) Add(sequencePosition, false);
                    referencePosition += length;
                    if (length > minReferenceSeparation) Add(sequencePosition, true);
                    break;
                case 'I':
                    if (length > minReferenceSeparation) Add(sequencePosition, false);
                    sequencePosition += length;
                    if (length > minReferenceSeparation) Add(sequencePosition, true);
                    break;
                case 'S' or 'H':
                    int offset = aligned ? sequencePosition : sequencePosition + length;
                    sequencePosition += length;
                    if (length > minClipLength) Add(offset, !aligned);
                    break;
                case 'N':
                    referencePosition += length;
                    break;
            }
        }
    }

    /// <summary>DELLY <c>selectDeletions / selectDuplications / selectInversions / selectInsertions</c>.</summary>
    private static void SelectIntraChromosomal(
        int read, List<Junction> list, int minReferenceSeparation, int maxReadSeparation, List<SplitRecord>[] candidates)
    {
        int readStart = ReadStartOf(list);

        SplitRecord Record(Junction lower, Junction upper, int insertLength) => new(
            lower.ReferenceIndex, lower.ReferencePosition, upper.ReferenceIndex, upper.ReferencePosition, readStart,
            Math.Min(lower.SequencePosition, upper.SequencePosition),
            (lower.MappingQuality + upper.MappingQuality) / 2, insertLength, read);

        for (int i = 0; i < list.Count; i++)
        {
            bool deletionDone = false, insertionDone = false;
            for (int j = i + 1; j < list.Count; j++)
            {
                var (a, b) = (list[i], list[j]);
                if (a.ReferenceIndex != b.ReferenceIndex)
                    continue;

                int readGap = b.SequencePosition - a.SequencePosition; // sorted, non-negative
                int referenceGap = b.ReferencePosition - a.ReferencePosition;
                bool inReadWindow = readGap <= maxReadSeparation;
                var (low, high) = a.ReferencePosition <= b.ReferencePosition ? (a, b) : (b, a);
                int separation = Math.Abs(readGap);
                bool sameStrand = a.Forward == b.Forward;
                bool opposingClips = a.LeftClipped != b.LeftClipped;

                if (!sameStrand)
                {
                    // Inversion: opposite strands, agreeing clips.
                    if (inReadWindow && !opposingClips && Math.Abs(referenceGap) > minReferenceSeparation)
                        candidates[a.LeftClipped ? 1 : 0].Add(Record(low, high, separation));
                    continue;
                }

                if (!opposingClips)
                    continue;

                // Deletion: the reference gap must exceed the read gap.
                if (inReadWindow && !deletionDone)
                {
                    int deleted = 0;
                    if (a.Forward)
                    {
                        if (!a.LeftClipped)
                            deleted = referenceGap >= 0 ? referenceGap - readGap : 0;
                        else
                            deleted = referenceGap >= 0 ? 0 : -referenceGap + readGap;
                    }
                    else
                    {
                        if (a.LeftClipped)
                            deleted = referenceGap >= 0 ? 0 : -referenceGap - readGap;
                        else
                            deleted = referenceGap >= 0 ? referenceGap + readGap : 0;
                    }

                    if (deleted > minReferenceSeparation)
                    {
                        if (!low.LeftClipped && high.LeftClipped)
                            candidates[DellyDeletion].Add(Record(low, high, separation));
                        deletionDone = true; // only the first split, to avoid ambiguities
                    }
                }

                // Duplication: the left breakend is left-clipped.
                if (inReadWindow && Math.Abs(referenceGap) > minReferenceSeparation && low.LeftClipped && !high.LeftClipped)
                    candidates[DellyDuplication].Add(Record(low, high, separation));

                // Insertion: small reference footprint, large separation in the read.
                if (!insertionDone && Math.Abs(referenceGap) < maxReadSeparation)
                {
                    int inserted = 0;
                    if (a.Forward && !a.LeftClipped)
                        inserted = readGap - referenceGap;
                    else if (!a.Forward && a.LeftClipped)
                        inserted = readGap + referenceGap;

                    if (inserted > minReferenceSeparation && inserted <= Math.Max(a.SequencePosition, b.SequencePosition))
                    {
                        candidates[DellyInsertion].Add(Record(low, high, inserted));
                        insertionDone = true;
                    }
                }
            }
        }
    }

    /// <summary>DELLY <c>selectTranslocations</c>: the record lists the later chromosome first.</summary>
    private static void SelectTranslocations(int read, List<Junction> list, int maxReadSeparation, List<SplitRecord>[] candidates)
    {
        int readStart = ReadStartOf(list);
        for (int i = 0; i < list.Count; i++)
        {
            for (int j = i + 1; j < list.Count; j++)
            {
                if (list[j].SequencePosition - list[i].SequencePosition > maxReadSeparation)
                    break;
                if (list[j].ReferenceIndex == list[i].ReferenceIndex)
                    continue;

                var (lower, higher) = list[i].ReferenceIndex < list[j].ReferenceIndex ? (list[i], list[j]) : (list[j], list[i]);
                bool sameStrand = lower.Forward == higher.Forward;
                if (sameStrand == (lower.LeftClipped == higher.LeftClipped))
                    continue;

                // 3to3, 5to5 (opposing strands) / 3to5, 5to3 (same strand).
                int orientation = lower.LeftClipped ? 1 : 0;
                if (sameStrand)
                    orientation = lower.LeftClipped ? 2 : 3;
                candidates[DellyTranslocation + orientation].Add(new SplitRecord(
                    higher.ReferenceIndex, higher.ReferencePosition, lower.ReferenceIndex, lower.ReferencePosition,
                    readStart, Math.Min(list[i].SequencePosition, list[j].SequencePosition),
                    (list[i].MappingQuality + list[j].MappingQuality) / 2,
                    Math.Abs(list[j].SequencePosition - list[i].SequencePosition), read));
            }
        }
    }

    private static int ReadStartOf(List<Junction> list)
    {
        foreach (var junction in list)
        {
            if (junction.ReadStart != -1)
                return junction.ReadStart;
        }

        return -1;
    }

    /// <summary>DELLY <c>cluster</c> for split-read records of one class (sorted).</summary>
    private static void ClusterSplitRecords(
        List<SplitRecord> records, int svClass, int maxReadSeparation, int minSupport,
        IReadOnlyList<string> names, List<SplitReadCall> result)
    {
        bool translocation = svClass >= DellyTranslocation;
        var component = new int[records.Count];
        int componentCount = 0;
        var edges = new SortedDictionary<int, List<(long Weight, int Source, int Target)>>();

        int lo = 0;
        while (lo < records.Count)
        {
            int hi = lo;
            while (hi < records.Count && records[hi].Chromosome == records[lo].Chromosome)
                hi++;

            int lastConnected = lo;
            int lastConnectedStart = lo;
            for (int i = lo; i < hi; i++)
            {
                if (i > lastConnected && edges.Count > 0)
                {
                    SearchCliques(records, edges, svClass, maxReadSeparation, minSupport, names, result);
                    lastConnectedStart = lastConnected;
                    edges.Clear();
                }

                long variability = Variability(records[i], svClass, maxReadSeparation);
                for (int j = i + 1; j < hi; j++)
                {
                    if ((long)records[j].Position - records[i].Position > variability)
                        break;
                    if (svClass == DellyInsertion && Math.Abs((long)records[j].InsertLength - records[i].InsertLength) > variability)
                        continue;
                    if (translocation && records[j].Chromosome2 != records[i].Chromosome2)
                        continue;
                    if (Math.Abs((long)records[j].Position2 - records[i].Position2) >= variability)
                        continue;

                    lastConnected = Math.Max(lastConnected, j);

                    int index;
                    if (component[i] == 0)
                    {
                        if (component[j] == 0)
                        {
                            index = ++componentCount;
                            component[i] = component[j] = index;
                            edges[index] = new();
                        }
                        else
                        {
                            index = component[i] = component[j];
                        }
                    }
                    else if (component[j] == 0)
                    {
                        index = component[j] = component[i];
                    }
                    else if (component[i] == component[j])
                    {
                        index = component[i];
                    }
                    else
                    {
                        index = Math.Min(component[i], component[j]);
                        int other = Math.Max(component[i], component[j]);
                        for (int k = lastConnectedStart; k <= lastConnected; k++)
                        {
                            if (component[k] == other)
                                component[k] = index;
                        }

                        edges[index].AddRange(edges[other]);
                        edges.Remove(other);
                    }

                    if (edges[index].Count < DellyGraphPruning)
                    {
                        long weight = Math.Abs((long)records[j].Position2 - records[i].Position2) +
                                      Math.Abs((long)records[j].Position - records[i].Position);
                        edges[index].Add((weight, i, j));
                    }
                }
            }

            if (edges.Count > 0)
            {
                SearchCliques(records, edges, svClass, maxReadSeparation, minSupport, names, result);
                edges.Clear();
            }

            Array.Clear(component);
            lo = hi;
        }
    }

    /// <summary>Allowed breakpoint spread: the read separation, up to 10 % of the event size, at most 1000 bp.</summary>
    private static long Variability(SplitRecord record, int svClass, int maxReadSeparation)
    {
        if (svClass >= DellyTranslocation)
            return 2L * maxReadSeparation;

        long size = svClass == DellyInsertion ? record.InsertLength : (long)record.Position2 - record.Position;
        long variability = Math.Max(maxReadSeparation, (long)Math.Abs(0.1 * size));
        return Math.Min(variability, DellyMaxBreakpointOffset);
    }

    /// <summary>DELLY <c>_searchCliques</c>: grow one clique per component from its lightest edge.</summary>
    private static void SearchCliques(
        List<SplitRecord> records,
        SortedDictionary<int, List<(long Weight, int Source, int Target)>> components,
        int svClass, int maxReadSeparation, int minSupport,
        IReadOnlyList<string> names, List<SplitReadCall> result)
    {
        bool translocation = svClass >= DellyTranslocation;
        foreach (var edges in components.Values)
        {
            edges.Sort();

            var seed = records[edges[0].Source];
            var clique = new HashSet<int> { edges[0].Source };
            var incompatible = new HashSet<int>();
            var reads = new SortedSet<int> { seed.Read };
            long position = seed.Position, position2 = seed.Position2, quality = seed.Quality, inserted = seed.InsertLength;
            int low = seed.Position, high = seed.Position, endLow = seed.Position2, endHigh = seed.Position2;
            long wiggle = Variability(seed, svClass, maxReadSeparation);

            bool grown = true;
            while (grown)
            {
                grown = false;
                foreach (var (_, source, target) in edges)
                {
                    int v;
                    if (!clique.Contains(source) && clique.Contains(target)) v = source;
                    else if (clique.Contains(source) && !clique.Contains(target)) v = target;
                    else continue;

                    var candidate = records[v];
                    if (incompatible.Contains(v) || reads.Contains(candidate.Read))
                        continue;

                    int newLow = Math.Min(candidate.Position, low), newHigh = Math.Max(candidate.Position, high);
                    int newEndLow = Math.Min(candidate.Position2, endLow), newEndHigh = Math.Max(candidate.Position2, endHigh);
                    if ((long)newHigh - newLow < wiggle && (long)newEndHigh - newEndLow < wiggle &&
                        (!translocation || candidate.Chromosome2 == seed.Chromosome2))
                    {
                        clique.Add(v);
                        reads.Add(candidate.Read);
                        (low, high, endLow, endHigh) = (newLow, newHigh, newEndLow, newEndHigh);
                        position += candidate.Position;
                        position2 += candidate.Position2;
                        quality += candidate.Quality;
                        inserted += candidate.InsertLength;
                        grown = true;
                        break;
                    }

                    incompatible.Add(v);
                }
            }

            // Both mates of a template count once.
            int support = reads.Count(r => !(r % 3 == 1 && reads.Contains(r - 1)));
            if (support < minSupport)
                continue;

            int start = (int)(position / clique.Count);
            int end = (int)(position2 / clique.Count);
            int insertLength = (int)(inserted / clique.Count);
            long size = svClass == DellyInsertion ? insertLength : (long)end - start;
            if (!translocation && size < DellyMinSplitReadSvSize)
                continue;

            var (strand1, strand2) = (translocation ? svClass - DellyTranslocation : svClass) switch
            {
                0 => ('+', '+'),
                1 => ('-', '-'),
                2 when translocation => ('+', '-'), // 3to5
                3 when translocation => ('-', '+'), // 5to3
                DellyDeletion => ('+', '-'),
                DellyDuplication => ('-', '+'),
                _ => ('+', '-')                     // insertion
            };

            var breakpoint = new Breakpoint(
                Chromosome1: names[seed.Chromosome],
                Position1: start,
                Strand1: strand1,
                Chromosome2: names[seed.Chromosome2],
                Position2: end,
                Strand2: strand2,
                SupportingReads: support,
                Quality: (double)(quality / clique.Count))
            {
                Type = svClass switch
                {
                    DellyDeletion => SVType.Deletion,
                    DellyDuplication => SVType.Duplication,
                    DellyInsertion => SVType.Insertion,
                    >= DellyTranslocation => SVType.Translocation,
                    _ => SVType.Inversion
                },
                InsertionLength = svClass == DellyInsertion ? insertLength : null
            };

            // Reads kept for assembly: the clique's reads, the second mate of a doubly present template dropped.
            var members = clique
                .Where(v => !(records[v].Read % 3 == 1 && reads.Contains(records[v].Read - 1)))
                .Select(v => (v, records[v].Read, records[v].ReadStart))
                .ToList();
            result.Add(new SplitReadCall(breakpoint, svClass, seed.Chromosome, seed.Chromosome2, start, end,
                insertLength, quality, clique.Count, members));
        }
    }

    #endregion

    #region Breakpoint Assembly

    /// <summary>
    /// Assembles the junction sequence from the clipped sequences of the split reads of one breakpoint (the
    /// CREST approach: assemble the soft-clipped fragments, Wang et al. 2011) with the library's overlap-layout-
    /// consensus assembler (<see cref="SequenceAssembler.AssembleOLC(IReadOnlyList{string}, SequenceAssembler.AssemblyParameters?)"/>):
    /// contained clips are placed inside longer ones, clips overlapping by at least <paramref name="minOverlap"/>
    /// bases (identity ≥ 0.9) are chained, and each column is the majority base ('N' on ties). Returns the
    /// longest contig, or <see langword="null"/> when there is no clipped sequence. Pass the reads of one
    /// junction (one chromosome, one clip side).
    /// </summary>
    /// <remarks>
    /// The default <paramref name="minOverlap"/> of 10 is a library choice, not a published value: a given 10-base
    /// overlap arises by chance with probability 4⁻¹⁰ ≈ 10⁻⁶ under equal base frequencies, and soft clips of short
    /// reads are often shorter than the overlap cutoffs of general-purpose assemblers (CAP3 <c>-o</c>, used by CREST,
    /// defaults to tens of bases). Raise it for long clips.
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="splitReads"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minOverlap"/> is below 1.</exception>
    public static string? AssembleBreakpointSequence(
        IEnumerable<SplitRead> splitReads,
        int minOverlap = 10)
    {
        ArgumentNullException.ThrowIfNull(splitReads);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(minOverlap);

        var fragments = splitReads
            .Select(r => r.ClippedSequence)
            .Where(s => !string.IsNullOrEmpty(s))
            .ToList();
        if (fragments.Count == 0)
            return null;

        var assembly = SequenceAssembler.AssembleOLC(
            fragments,
            new SequenceAssembler.AssemblyParameters(MinOverlap: minOverlap, MinContigLength: 1));

        return assembly.Contigs.MaxBy(c => c.Length);
    }

    /// <summary>
    /// Identifies microhomology at a breakpoint junction: the longest suffix of <paramref name="leftFlank"/>
    /// (up to <paramref name="maxLength"/> bases) that is also a prefix of <paramref name="rightFlank"/>, i.e. the
    /// bases that both sides of the junction can claim. Case-insensitive; the result is upper-case. By default the
    /// search is bounded only by the flank lengths: a cap below the true homology length would report a shorter
    /// chance overlap or none.
    /// </summary>
    public static (int MicrohomologyLength, string Sequence) FindMicrohomology(
        string leftFlank,
        string rightFlank,
        int maxLength = int.MaxValue)
    {
        if (string.IsNullOrEmpty(leftFlank) || string.IsNullOrEmpty(rightFlank) || maxLength < 1)
            return (0, "");

        var overlap = SequenceAssembler.FindOverlap(leftFlank, rightFlank[..Math.Min(maxLength, rightFlank.Length)],
            minOverlap: 1, minIdentity: 1.0);

        return overlap is { } o
            ? (o.length, rightFlank[..o.length].ToUpperInvariant())
            : (0, "");
    }

    #endregion
}
