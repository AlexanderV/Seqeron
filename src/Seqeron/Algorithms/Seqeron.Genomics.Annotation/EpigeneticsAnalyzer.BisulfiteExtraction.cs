using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-BISULF-001 — the post-alignment stages of Bismark's methylation extractor around the per-read call:
// M-bias trimming (--ignore*), paired-end overlap handling (--no_overlap), the M-bias table and a per-call base
// quality filter (methylKit processBismarkAln minqual).
public static partial class EpigeneticsAnalyzer
{
    #region Types

    /// <summary>A read pair from one DNA fragment, both mates aligned to the forward reference.</summary>
    /// <param name="Read1">First mate. Its <see cref="BisulfiteRead.ReverseStrand"/> and <see cref="BisulfiteRead.ComplementaryStrand"/> define the fragment's strand (Bismark OT/OB/CTOT/CTOB).</param>
    /// <param name="Read2">Second mate, read from the other end of the fragment; it must carry the same two strand flags.</param>
    public readonly record struct BisulfiteReadPair(BisulfiteRead Read1, BisulfiteRead Read2);

    /// <summary>
    /// Options of the post-alignment extraction stages. The defaults are Bismark's: no trimming, overlapping mates counted once,
    /// no base quality filter.
    /// </summary>
    public sealed record BisulfiteCallingOptions
    {
        /// <summary>Bases ignored at the 5' end of read 1 or of a single-end read (Bismark <c>--ignore</c>).</summary>
        public int IgnoreFivePrime { get; init; }

        /// <summary>Bases ignored at the 3' end of read 1 or of a single-end read (Bismark <c>--ignore_3prime</c>).</summary>
        public int IgnoreThreePrime { get; init; }

        /// <summary>Bases ignored at the 5' end of read 2 (Bismark <c>--ignore_r2</c>; paired-end only).</summary>
        public int IgnoreFivePrimeRead2 { get; init; }

        /// <summary>Bases ignored at the 3' end of read 2 (Bismark <c>--ignore_3prime_r2</c>; paired-end only).</summary>
        public int IgnoreThreePrimeRead2 { get; init; }

        /// <summary>
        /// <c>false</c> (default, Bismark <c>--no_overlap</c>): positions of read 2 covered by read 1 are not counted again.
        /// <c>true</c>: Bismark <c>--include_overlap</c> (paired-end only).
        /// </summary>
        public bool IncludeOverlap { get; init; }

        /// <summary>
        /// Minimum Phred base quality of a call (a call is kept when quality ≥ this value; methylKit <c>processBismarkAln</c>
        /// <c>minqual</c>, whose default is 20). 0 (default) = no filter, as <c>bismark_methylation_extractor</c>.
        /// </summary>
        public int MinBaseQuality { get; init; }

        // SLAM-seq (BisulfiteGenome.Slam): the calls are those of Bismark's methylation_call_slam (T that stayed T = unmethylated 'z', T read as C = methylated 'Z', always CpG), set by the genome-based entry points.
        internal bool Slam { get; init; }
    }

    /// <summary>One cell of the M-bias table: the calls of one context at one read position.</summary>
    /// <param name="ReadNumber">1 (read 1 or single-end) or 2.</param>
    /// <param name="Context">Cytosine context.</param>
    /// <param name="Position">1-based position in the trimmed read, counted from its 5' end in sequencing direction (Bismark <c>M-bias.txt</c>).</param>
    /// <param name="Methylated">Methylated calls.</param>
    /// <param name="Unmethylated">Unmethylated calls.</param>
    public readonly record struct MBiasPosition(int ReadNumber, MethylationType Context, int Position, int Methylated, int Unmethylated)
    {
        /// <summary>Methylated + unmethylated calls.</summary>
        public int Coverage => Methylated + Unmethylated;

        /// <summary>Methylated / coverage as a fraction, or <c>null</c> without coverage.</summary>
        public double? MethylationLevel => Coverage == 0 ? null : (double)Methylated / Coverage;
    }

    private readonly record struct ReadCall(int Position, bool Reverse, MethylationType Type, bool Methylated, int ReadNumber, int ReadPosition);

    #endregion

    #region Calling with extraction options

    /// <summary>
    /// <see cref="CalculateMethylationFromBisulfite(string,IEnumerable{BisulfiteRead},IReadOnlySet{MethylationType})"/> for single-end reads
    /// with Bismark's M-bias trimming and a base quality filter.
    /// </summary>
    /// <param name="referenceSequence">Forward reference.</param>
    /// <param name="bisulfiteReads">Aligned single-end reads.</param>
    /// <param name="contexts">Contexts to report; <c>null</c> = CpG, CHG and CHH.</param>
    /// <param name="options">Trimming and quality options; the read-2 and overlap options are rejected for single-end input, as Bismark does.</param>
    /// <remarks>A read that is not longer than a trim is skipped entirely (Bismark).</remarks>
    /// <exception cref="ArgumentNullException">Reads or options are null.</exception>
    /// <exception cref="ArgumentException">A read is invalid, or a paired-end option is set.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A trim or quality value is negative.</exception>
    public static IEnumerable<MethylationSite> CalculateMethylationFromBisulfite(
        string referenceSequence,
        IEnumerable<BisulfiteRead> bisulfiteReads,
        IReadOnlySet<MethylationType>? contexts,
        BisulfiteCallingOptions options)
    {
        ArgumentNullException.ThrowIfNull(bisulfiteReads);
        ValidateCallingOptions(options, paired: false);
        if (string.IsNullOrEmpty(referenceSequence))
            return Array.Empty<MethylationSite>();

        return ToSites(referenceSequence, Tally(SingleEndCalls(referenceSequence, bisulfiteReads, options), contexts ?? AllCytosineContexts));
    }

    /// <summary>
    /// Calls methylation from paired-end reads like <c>bismark_methylation_extractor -p</c>: per-mate M-bias trimming and, by default,
    /// <c>--no_overlap</c> (positions of read 2 covered by the trimmed read 1 are not counted a second time).
    /// </summary>
    /// <param name="referenceSequence">Forward reference.</param>
    /// <param name="readPairs">Aligned read pairs.</param>
    /// <param name="options">Extraction options; <c>null</c> = Bismark defaults.</param>
    /// <param name="contexts">Contexts to report; <c>null</c> = CpG, CHG and CHH.</param>
    /// <remarks>
    /// <para>
    /// Overlap rule of Bismark v0.24.2: when read 1 runs left to right in sequencing direction (OT, CTOB), the calls of read 2 at or
    /// left of the last reference position of the trimmed read 1 are dropped; when read 1 runs right to left (OB, CTOT), the calls of
    /// read 2 at or right of its first position are dropped. When a trim would leave nothing of read 1, read 1 contributes no
    /// call but its remaining extent still masks read 2, as in the script.
    /// </para>
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="readPairs"/> is null.</exception>
    /// <exception cref="ArgumentException">A read is invalid or the mates disagree on the fragment strand.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A trim or quality value is negative.</exception>
    public static IEnumerable<MethylationSite> CalculateMethylationFromBisulfitePairs(
        string referenceSequence,
        IEnumerable<BisulfiteReadPair> readPairs,
        BisulfiteCallingOptions? options = null,
        IReadOnlySet<MethylationType>? contexts = null)
    {
        ArgumentNullException.ThrowIfNull(readPairs);
        options ??= new BisulfiteCallingOptions();
        ValidateCallingOptions(options, paired: true);
        if (string.IsNullOrEmpty(referenceSequence))
            return Array.Empty<MethylationSite>();

        return ToSites(referenceSequence, Tally(PairedEndCalls(referenceSequence, readPairs, options), contexts ?? AllCytosineContexts));
    }

    /// <summary>
    /// The M-bias table of single-end reads (Bismark <c>M-bias.txt</c>): methylated and unmethylated calls per context and per position
    /// of the trimmed read, counted from the read's 5' end in sequencing direction.
    /// </summary>
    /// <returns>For each context (CpG, CHG, CHH) one row per position 1 … longest position with a call.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="bisulfiteReads"/> is null.</exception>
    public static IReadOnlyList<MBiasPosition> ComputeMBias(
        string referenceSequence,
        IEnumerable<BisulfiteRead> bisulfiteReads,
        BisulfiteCallingOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(bisulfiteReads);
        options ??= new BisulfiteCallingOptions();
        ValidateCallingOptions(options, paired: false);
        return string.IsNullOrEmpty(referenceSequence)
            ? Array.Empty<MBiasPosition>()
            : MBiasTable(SingleEndCalls(referenceSequence, bisulfiteReads, options));
    }

    /// <summary>The M-bias table of read pairs, read 1 and read 2 separately; see <see cref="ComputeMBias"/>.</summary>
    /// <exception cref="ArgumentNullException"><paramref name="readPairs"/> is null.</exception>
    public static IReadOnlyList<MBiasPosition> ComputeMBiasPairs(
        string referenceSequence,
        IEnumerable<BisulfiteReadPair> readPairs,
        BisulfiteCallingOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(readPairs);
        options ??= new BisulfiteCallingOptions();
        ValidateCallingOptions(options, paired: true);
        return string.IsNullOrEmpty(referenceSequence)
            ? Array.Empty<MBiasPosition>()
            : MBiasTable(PairedEndCalls(referenceSequence, readPairs, options));
    }

    #endregion

    #region Extraction core

    private static void ValidateCallingOptions(BisulfiteCallingOptions options, bool paired)
    {
        ArgumentNullException.ThrowIfNull(options);
        ArgumentOutOfRangeException.ThrowIfNegative(options.IgnoreFivePrime);
        ArgumentOutOfRangeException.ThrowIfNegative(options.IgnoreThreePrime);
        ArgumentOutOfRangeException.ThrowIfNegative(options.IgnoreFivePrimeRead2);
        ArgumentOutOfRangeException.ThrowIfNegative(options.IgnoreThreePrimeRead2);
        ArgumentOutOfRangeException.ThrowIfNegative(options.MinBaseQuality);
        if (!paired && (options.IgnoreFivePrimeRead2 > 0 || options.IgnoreThreePrimeRead2 > 0 || options.IncludeOverlap))
            throw new ArgumentException("The read-2 trims and IncludeOverlap apply to paired-end input only.", nameof(options));
    }

    // Top/bottom context of every reference position (null where the position carries no classifiable cytosine).
    private static (MethylationType?[] Top, MethylationType?[] Bottom) CytosineContexts(string reference, bool slam = false)
    {
        var top = new MethylationType?[reference.Length];
        var bottom = new MethylationType?[reference.Length];
        for (int i = 0; i < reference.Length; i++)
        {
            if (slam)
            {
                // methylation_call_slam: the call sits on the T of the forward strand / the A of the reverse strand and has no context (reported as CpG)
                char b = SequenceCase.ToUpperAscii(reference[i]);
                top[i] = b == 'T' ? MethylationType.CpG : null;
                bottom[i] = b == 'A' ? MethylationType.CpG : null;
                continue;
            }

            top[i] = GetMethylationContext(reference, i, reverseStrand: false);
            bottom[i] = GetMethylationContext(reference, i, reverseStrand: true);
        }
        return (top, bottom);
    }

    private static IEnumerable<ReadCall> SingleEndCalls(string reference, IEnumerable<BisulfiteRead> reads, BisulfiteCallingOptions options)
    {
        var contexts = CytosineContexts(reference, options.Slam);
        foreach (var read in reads)
        {
            foreach (var call in SingleReadCalls(reference, contexts, read, options))
                yield return call;
        }
    }

    // The calls of one single-end read in sequencing order (the order the extractor writes them), after the M-bias trims. extractorSoftClipShift reproduces the script's start adjustment for --ignore
    // (see ExtractorSoftClipShift) in the positions; the aggregating pipelines (CalculateMethylationFromBisulfite) keep the true positions.
    private static IEnumerable<ReadCall> SingleReadCalls(
        string reference, (MethylationType?[] Top, MethylationType?[] Bottom) contexts, BisulfiteRead read, BisulfiteCallingOptions options, bool extractorSoftClipShift = false)
    {
        ValidateRead(read, options, "reads");
        var kept = TrimmedExtent(read.Sequence.Length, options.IgnoreFivePrime, options.IgnoreThreePrime);
        if (!kept.Emits)
            return [];
        bool rightToLeft = read.ReverseStrand ^ read.ComplementaryStrand;
        var calls = read.Cigar is null
            ? CallsOfRead(contexts, read, rightToLeft, kept.From, kept.To, 1, options.MinBaseQuality)
            : CallsOfGappedRead(reference, read, rightToLeft, kept.From, kept.To, 1, options.MinBaseQuality, options.Slam);
        if (!extractorSoftClipShift)
            return calls;
        // single-end: the 3' shift of a '-' read is skipped when 5' bases are ignored as well
        int front = options.IgnoreFivePrime;
        if (rightToLeft)
            front = options.IgnoreFivePrime == 0 ? options.IgnoreThreePrime : 0;
        int shift = ExtractorSoftClipShift(read.Cigar, front);
        return shift == 0 ? calls : calls.Select(c => c with { Position = c.Position + shift });
    }

    // bismark_methylation_extractor advances the start of a read by the number of bases removed from the front of the composite CIGAR as if every one of them (soft clips included) lay on the genome:
    // `$start += $ignore + $D_count + $N_count - $I_count`. A soft clip consumes no genomic base, so for local alignments the script's positions are too large by the number of soft-clipped
    // bases among the removed ones. This is that excess: the number of S operations the loop `shift`s as its final operation (after skipping D and N) in `front` iterations.
    private static int ExtractorSoftClipShift(string? cigar, int front)
    {
        if (cigar is null || front <= 0)
            return 0;
        var ops = new Queue<char>();
        foreach (System.Text.RegularExpressions.Match m in System.Text.RegularExpressions.Regex.Matches(cigar, "([0-9]+)([A-Z=])"))
            for (int i = 0; i < int.Parse(m.Groups[1].Value, System.Globalization.CultureInfo.InvariantCulture); i++)
                ops.Enqueue(m.Groups[2].Value[0]);
        int soft = 0;
        for (int i = 0; i < front && ops.Count > 0; i++)
        {
            char op = ops.Dequeue();
            while (op == 'D' && ops.Count > 0)
                op = ops.Dequeue();
            while (op == 'N' && ops.Count > 0)
                op = ops.Dequeue();
            if (op == 'S')
                soft++;
        }

        return soft;
    }

    private static IEnumerable<ReadCall> PairedEndCalls(string reference, IEnumerable<BisulfiteReadPair> pairs, BisulfiteCallingOptions options)
    {
        var contexts = CytosineContexts(reference, options.Slam);
        foreach (var pair in pairs)
        {
            foreach (var call in PairCalls(reference, contexts, pair, options))
                yield return call;
        }
    }

    // The calls of one read pair: read 1 then read 2, read 2 without the positions read 1 covers (unless IncludeOverlap).
    private static IEnumerable<ReadCall> PairCalls(
        string reference, (MethylationType?[] Top, MethylationType?[] Bottom) contexts, BisulfiteReadPair pair, BisulfiteCallingOptions options, bool extractorSoftClipShift = false)
    {
        var (read1, read2) = pair;
        ValidatePair(read1, read2, options, "pairs");

        // Read 1 is sequenced right-to-left (forward coordinates) for OB and CTOT fragments; read 2 the other way round.
        bool rightToLeft = read1.ReverseStrand ^ read1.ComplementaryStrand;
        var first = TrimmedExtent(read1.Sequence.Length, options.IgnoreFivePrime, options.IgnoreThreePrime);
        // the script's front-of-CIGAR start shifts (ExtractorSoftClipShift): read 1 loses its 3' bases at the front on a '-' pair, its 5' bases on a '+' pair; read 2 the other way round
        int shift1 = 0, shift2 = 0;
        if (extractorSoftClipShift)
        {
            shift1 = ExtractorSoftClipShift(read1.Cigar, rightToLeft ? options.IgnoreThreePrime : options.IgnoreFivePrime);
            shift2 = ExtractorSoftClipShift(read2.Cigar, rightToLeft ? options.IgnoreFivePrimeRead2 : options.IgnoreThreePrimeRead2);
        }
        if (first.Emits)
        {
            foreach (var call in MateCalls(reference, contexts, read1, rightToLeft, first.From, first.To, 1, options.MinBaseQuality, options.Slam))
                yield return call with { Position = call.Position + shift1 };
        }

        var second = TrimmedExtent(read2.Sequence.Length, options.IgnoreFivePrimeRead2, options.IgnoreThreePrimeRead2);
        if (!second.Emits)
            yield break;

        // Forward-reference extent of the trimmed read 1 (first.From/To are sequencing-order indices): the lowest and highest aligned (M) position of the bases kept
        // (bismark_methylation_extractor: end_read_1 = start + number of M/D positions - 1 of the trimmed CIGAR).
        var (low, high) = KeptExtent(read1, rightToLeft, first.From, first.To);
        low += shift1;
        high += shift1;
        foreach (var call in MateCalls(reference, contexts, read2, !rightToLeft, second.From, second.To, 2, options.MinBaseQuality, options.Slam))
        {
            var shifted = call with { Position = call.Position + shift2 };
            if (!options.IncludeOverlap && (rightToLeft ? shifted.Position >= low : shifted.Position <= high))
                continue;
            yield return shifted;
        }
    }

    private static IEnumerable<ReadCall> MateCalls(
        string reference, (MethylationType?[] Top, MethylationType?[] Bottom) contexts, BisulfiteRead read, bool rightToLeft, int from, int to, int readNumber, int minQuality, bool slam) =>
        read.Cigar is null
            ? CallsOfRead(contexts, read, rightToLeft, from, to, readNumber, minQuality)
            : CallsOfGappedRead(reference, read, rightToLeft, from, to, readNumber, minQuality, slam);

    // Lowest and highest reference position of the aligned bases (sequencing cycles from..to-1) of a mate; for a trimmed-to-nothing mate (from >= to) the extent of the whole mate.
    private static (long Low, long High) KeptExtent(BisulfiteRead read, bool rightToLeft, int from, int to)
    {
        int length = read.Sequence.Length;
        var refPos = read.Cigar is null ? null : AlignedReferencePositions(read);
        long low = long.MaxValue, high = long.MinValue;
        for (int cycle = from; cycle < to; cycle++)
        {
            int i = rightToLeft ? length - 1 - cycle : cycle;
            long p = refPos is null ? (long)read.StartPosition + i : refPos[i];
            if (p < 0)
                continue;
            low = Math.Min(low, p);
            high = Math.Max(high, p);
        }
        return low > high ? (read.StartPosition, read.StartPosition + length - 1L) : (low, high);
    }

    // Reference position of every read base (-1 for an inserted or soft-clipped base) of a read with a CIGAR.
    private static int[] AlignedReferencePositions(BisulfiteRead read)
    {
        var ops = ParseCigar(read.Cigar!, read.Sequence.Length, nameof(read));
        var refPos = new int[read.Sequence.Length];
        long r = read.StartPosition;
        int q = 0;
        foreach (var (count, op) in ops)
        {
            for (int k = 0; k < count; k++)
            {
                switch (op)
                {
                    case 'M':
                        refPos[q++] = (int)r++;
                        break;
                    case 'I':
                    case 'S':
                        refPos[q++] = -1;
                        break;
                    default: // 'D'
                        r++;
                        break;
                }
            }
        }
        return refPos;
    }

    private static void ValidateRead(BisulfiteRead read, BisulfiteCallingOptions options, string parameterName)
    {
        if (read.Sequence is null)
            throw new ArgumentException("A bisulfite read has a null sequence.", parameterName);
        if (read.Qualities is { } q && q.Length != read.Sequence.Length)
            throw new ArgumentException("A read's quality string must have the length of its sequence.", parameterName);
        if (read.Cigar is not null)
            ParseCigar(read.Cigar, read.Sequence.Length, parameterName);
        if (options.MinBaseQuality > 0 && read.Qualities is null)
            throw new ArgumentException("MinBaseQuality needs the base qualities of every read.", parameterName);
    }

    private static void ValidatePair(BisulfiteRead read1, BisulfiteRead read2, BisulfiteCallingOptions options, string parameterName)
    {
        ValidateRead(read1, options, parameterName);
        ValidateRead(read2, options, parameterName);
        if (read1.ReverseStrand != read2.ReverseStrand || read1.ComplementaryStrand != read2.ComplementaryStrand)
            throw new ArgumentException("The mates of a pair must carry the same fragment strand flags.", parameterName);
    }

    // [From, To) in sequencing order. Bismark applies the 5' trim, then the 3' trim; a trim that would leave nothing drops the
    // read's calls (Emits = false) and leaves the extent as it was before that trim.
    private static (int From, int To, bool Emits) TrimmedExtent(int length, int fivePrime, int threePrime)
    {
        if (fivePrime > 0 && length <= fivePrime)
            return (0, length, false);
        if (threePrime > 0 && length - fivePrime <= threePrime)
            return (fivePrime, length, false);
        return (fivePrime, length - threePrime, true);
    }

    private static IEnumerable<ReadCall> CallsOfRead(
        (MethylationType?[] Top, MethylationType?[] Bottom) contexts,
        BisulfiteRead read,
        bool rightToLeft,
        int from,
        int to,
        int readNumber,
        int minQuality)
    {
        int n = contexts.Top.Length;
        int length = read.Sequence.Length;
        var perStrand = read.ReverseStrand ? contexts.Bottom : contexts.Top;
        char methylatedBase = read.ReverseStrand ? 'G' : 'C';
        char convertedBase = read.ReverseStrand ? 'A' : 'T';

        for (int cycle = from; cycle < to; cycle++)
        {
            int i = rightToLeft ? length - 1 - cycle : cycle;
            long p = (long)read.StartPosition + i;
            if (p < 0 || p >= n || perStrand[p] is not { } context)
                continue;

            char b = SequenceCase.ToUpperAscii(read.Sequence[i]);
            if (b != methylatedBase && b != convertedBase)
                continue;
            if (minQuality > 0 && read.Qualities![i] - 33 < minQuality)
                continue;

            yield return new ReadCall((int)p, read.ReverseStrand, context, b == methylatedBase, readNumber, cycle - from + 1);
        }
    }

    // A gapped read (CIGAR): the call rule of CallsOfRead on the read-aligned pseudo-genome Bismark builds for the context
    // (flank of 2 reference bases, reference bases for M, 'X' for I/S, nothing for D).
    private static IEnumerable<ReadCall> CallsOfGappedRead(
        string reference, BisulfiteRead read, bool rightToLeft, int from, int to, int readNumber, int minQuality, bool slam = false)
    {
        var ops = ParseCigar(read.Cigar!, read.Sequence.Length, nameof(read));
        int length = read.Sequence.Length;
        // the pseudo-genome of the SAM writer (flank of 2, 'X' for I / S, nothing for D), see ExtractAlignedGenomic
        var pseudo = ExtractAlignedGenomic(reference, read.StartPosition, ops.Select(o => new CigarOperation(o.Count, o.Op)).ToList());
        var refPos = pseudo.ReferencePositions;
        string genomic = pseudo.Left + pseudo.Aligned + pseudo.Right;

        char methylatedBase = read.ReverseStrand ? 'G' : 'C';
        char convertedBase = read.ReverseStrand ? 'A' : 'T';
        for (int cycle = from; cycle < to; cycle++)
        {
            int i = rightToLeft ? length - 1 - cycle : cycle;
            if (refPos[i] < 0)
                continue;
            if (PseudoGenomeContext(genomic, i + 2, read.ReverseStrand, slam) is not { } context)
                continue;
            char b = SequenceCase.ToUpperAscii(read.Sequence[i]);
            if (b != methylatedBase && b != convertedBase)
                continue;
            if (minQuality > 0 && read.Qualities![i] - 33 < minQuality)
                continue;
            yield return new ReadCall(refPos[i], read.ReverseStrand, context, b == methylatedBase, readNumber, cycle - from + 1);
        }
    }

    // The context of the cytosine at index p of the read-aligned pseudo-genome (the C of the forward strand, the G of a reverse-strand read), by the classifier of the SAM writer's methylation_call;
    // an unknown context (N / X next to the cytosine) is not called.
    private static MethylationType? PseudoGenomeContext(string genomic, int p, bool reverseStrand, bool slam = false)
    {
        if (slam)
        {
            char slamBase = reverseStrand ? 'A' : 'T'; // methylation_call_slam has no context: every call is reported as CpG
            return genomic[p] == slamBase ? MethylationType.CpG : null;
        }

        if (genomic[p] != (reverseStrand ? 'G' : 'C'))
            return null;

        var context = reverseStrand
            ? BismarkContextOf(genomic[p - 1], genomic[p - 2], 'C')
            : BismarkContextOf(genomic[p + 1], genomic[p + 2], 'G');
        return context switch
        {
            BismarkContext.CpG => MethylationType.CpG,
            BismarkContext.CHG => MethylationType.CHG,
            BismarkContext.CHH => MethylationType.CHH,
            _ => null,
        };
    }

    // Bismark's gapped-read subset of the SAMv1 CIGAR: the grammar and length limits are Core.Cigar's; only M, I, D and S, every length positive, an M present and the query-consuming
    // operations covering the read.
    private static List<(int Count, char Op)> ParseCigar(string cigar, int readLength, string parameterName)
    {
        if (!Cigar.TryParse(cigar, out var parsed, out _)
            || parsed.Count == 0
            || parsed.Any(o => o.Length == 0 || o.Operation is not ('M' or 'I' or 'D' or 'S')))
            throw new ArgumentException($"The CIGAR '{cigar}' is not a sequence of positive-length M, I, D and S operations.", parameterName);
        if (Cigar.QueryLength(parsed) != readLength || !parsed.Any(o => o.Operation == 'M'))
            throw new ArgumentException($"The CIGAR '{cigar}' must contain an M operation and cover the {readLength} bases of the read.", parameterName);
        return parsed.Select(o => (o.Length, o.Operation)).ToList();
    }

    /// <summary>
    /// Tallies calls per cytosine and context; covered cytosines only, ascending by position. A cytosine has one context in every ungapped read, so it yields one entry;
    /// only reads with a CIGAR can classify the same cytosine differently (Bismark's read-aligned context next to an indel), and then the calls stay in separate
    /// entries, as in Bismark's per-context output files.
    /// </summary>
    private static List<CallCount> Tally(IEnumerable<ReadCall> calls, IReadOnlySet<MethylationType> contexts)
    {
        var tally = new Dictionary<(int Position, bool Reverse, MethylationType Type), (int Methylated, int Total)>();
        foreach (var call in calls)
        {
            if (!contexts.Contains(call.Type))
                continue;
            var key = (call.Position, call.Reverse, call.Type);
            tally.TryGetValue(key, out var t);
            tally[key] = (t.Methylated + (call.Methylated ? 1 : 0), t.Total + 1);
        }

        return tally
            .OrderBy(kv => kv.Key.Position)
            .ThenBy(kv => kv.Key.Type)
            .Select(kv => new CallCount(kv.Key.Position, kv.Key.Reverse, kv.Key.Type, kv.Value.Methylated, kv.Value.Total))
            .ToList();
    }

    private static List<MethylationSite> ToSites(string reference, List<CallCount> counts) =>
        counts.Select(c => new MethylationSite(
            Position: c.Position,
            Type: c.Type,
            Context: ContextString(reference, c.Position, c.Reverse),
            MethylationLevel: (double)c.Methylated / c.Total,
            Coverage: c.Total,
            ReverseStrand: c.Reverse)).ToList();

    private static List<MBiasPosition> MBiasTable(IEnumerable<ReadCall> calls)
    {
        var table = new Dictionary<(int Read, MethylationType Context, int Position), (int Methylated, int Unmethylated)>();
        var longest = new int[3];
        foreach (var call in calls)
        {
            var key = (call.ReadNumber, call.Type, call.ReadPosition);
            table.TryGetValue(key, out var t);
            table[key] = call.Methylated ? (t.Methylated + 1, t.Unmethylated) : (t.Methylated, t.Unmethylated + 1);
            longest[call.ReadNumber] = Math.Max(longest[call.ReadNumber], call.ReadPosition);
        }

        var rows = new List<MBiasPosition>();
        for (int read = 1; read <= 2; read++)
        {
            foreach (var context in new[] { MethylationType.CpG, MethylationType.CHG, MethylationType.CHH })
            {
                for (int position = 1; position <= longest[read]; position++)
                {
                    table.TryGetValue((read, context, position), out var t);
                    rows.Add(new MBiasPosition(read, context, position, t.Methylated, t.Unmethylated));
                }
            }
        }
        return rows;
    }

    #endregion
}
