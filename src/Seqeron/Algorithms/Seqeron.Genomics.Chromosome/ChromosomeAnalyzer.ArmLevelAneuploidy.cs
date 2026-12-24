namespace Seqeron.Genomics.Chromosome;

public static partial class ChromosomeAnalyzer
{
    /// <summary>
    /// Gain or loss of a chromosome arm or a whole chromosome, complete or partial.
    /// </summary>
    /// <param name="Chromosome">Chromosome name.</param>
    /// <param name="Region">"p", "q" or "whole".</param>
    /// <param name="Type">"Gain" or "Loss" of the region, "PartialGain" or "PartialLoss" of a part of it.</param>
    /// <param name="Start">Start of the altered segment (0-based, inclusive).</param>
    /// <param name="End">End of the altered segment (inclusive).</param>
    /// <param name="CopyNumber">Copy number of most altered bases of the segment; the lowest one on a tie.</param>
    /// <param name="Fraction">Length of the segment / length of the region, both counted in bases with a state.</param>
    public readonly record struct ArmLevelAneuploidy(
        string Chromosome,
        string Region,
        string Type,
        int Start,
        int End,
        int CopyNumber,
        double Fraction);

    /// <summary>
    /// Reports gains and losses of chromosome arms and whole chromosomes, and partial ones, by the arm-calling rule of
    /// Taylor et al. 2018 (Cancer Cell 33:676, STAR Methods).
    /// </summary>
    /// <remarks>
    /// <para>In each region (p arm, q arm, whole chromosome) and for each direction, states above (below) the expected copy
    /// number are joined to the longest segment that starts and ends with such a state and has at most
    /// <paramref name="maxInterruption"/> of its length without the alteration. The region is gained or lost when this segment
    /// covers at least <paramref name="armFraction"/> of it, and has a partial gain or loss from
    /// <paramref name="partialFraction"/> on (the class "other" of the paper). Smaller segments are not reported. A partial gain
    /// and a partial loss can occur in one region. The number of "Gain" and "Loss" events of p and q arms, without the p arms of
    /// acrocentric chromosomes, is the aneuploidy score of the paper.</para>
    /// <para>The paper replaces the fraction of a tumour by the mean of its cluster in a Gaussian mixture over all tumours of a
    /// type; one sample has no such cohort, so its own fraction is used. On the published segments of 10,522 TCGA tumours
    /// 95.7 % of 410,358 arm calls are the same (docs/Evidence/CHROM-ANEU-001-Evidence.md).</para>
    /// <para>Lengths count only bases with a state, so assembly gaps change nothing. A region without any state gives no
    /// event.</para>
    /// </remarks>
    /// <param name="copyNumberStates">States of bins or segments, which must not overlap, for example from
    /// <see cref="DetectAneuploidy"/>. Empty → no events.</param>
    /// <param name="centromeres">Centromere of each chromosome, 0-based with exclusive end, for example the <c>acen</c> bands of
    /// UCSC <c>cytoBand</c>. The p arm lies before it and the q arm after it; the centromere itself belongs to no region. A
    /// chromosome that is missing here is assessed as a whole only.</param>
    /// <param name="expectedPloidyLevel">Normal copies of a chromosome: the ploidy of the sample, rounded (≥ 1).</param>
    /// <param name="expectedCopyNumbers">Normal copies of chromosomes that differ, e.g. chrX = 1 and chrY = 1 for a male.</param>
    /// <param name="armFraction">Smallest fraction of a complete gain or loss, in (0, 1].</param>
    /// <param name="partialFraction">Smallest fraction of a partial gain or loss, in (0, <paramref name="armFraction"/>].</param>
    /// <param name="maxInterruption">Largest share of a joined segment without the alteration, in [0, 1).</param>
    /// <returns>The events in the order of the input chromosomes; per chromosome p, q, whole, and gain before loss.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="copyNumberStates"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A fraction or <paramref name="expectedPloidyLevel"/> is out of
    /// range.</exception>
    /// <exception cref="ArgumentException">A state has a negative copy number or position, ends before it starts or overlaps
    /// another one, an expected copy number is negative, or a centromere ends before it starts.</exception>
    public static IReadOnlyList<ArmLevelAneuploidy> IdentifyArmLevelAneuploidy(
        IEnumerable<CopyNumberState> copyNumberStates,
        IReadOnlyDictionary<string, (int Start, int End)>? centromeres = null,
        int expectedPloidyLevel = 2,
        IReadOnlyDictionary<string, int>? expectedCopyNumbers = null,
        double armFraction = 0.8,
        double partialFraction = 0.2,
        double maxInterruption = 0.2)
    {
        ArgumentNullException.ThrowIfNull(copyNumberStates);
        ArgumentOutOfRangeException.ThrowIfLessThan(expectedPloidyLevel, 1);
        ValidateExpectedCopyNumbers(expectedCopyNumbers);
        if (!(armFraction > 0 && armFraction <= 1))
            throw new ArgumentOutOfRangeException(nameof(armFraction), armFraction, "The fraction must be in (0, 1].");
        if (!(partialFraction > 0 && partialFraction <= armFraction))
            throw new ArgumentOutOfRangeException(nameof(partialFraction), partialFraction, "The fraction must be positive and at most armFraction.");
        if (!(maxInterruption >= 0 && maxInterruption < 1))
            throw new ArgumentOutOfRangeException(nameof(maxInterruption), maxInterruption, "The share must be in [0, 1).");
        if (centromeres is not null && centromeres.Values.Any(c => c.Start < 0 || c.End < c.Start))
            throw new ArgumentException("A centromere must start at 0 or later and not end before it starts.", nameof(centromeres));

        var events = new List<ArmLevelAneuploidy>();
        foreach (var chromosome in copyNumberStates.GroupBy(s => s.Chromosome))
        {
            var states = chromosome.OrderBy(s => s.Start).ToList();
            ValidateStates(states);
            int expected = ExpectedCopies(chromosome.Key, expectedPloidyLevel, expectedCopyNumbers);

            foreach (var (region, pieces) in SplitIntoRegions(chromosome.Key, states, centromeres))
            {
                if (pieces.Count == 0)
                    continue;

                AddEvent(region, pieces, "Gain", copies => copies > expected);
                AddEvent(region, pieces, "Loss", copies => copies < expected);
            }

            void AddEvent(string region, List<StatePiece> pieces, string direction, Func<int, bool> isAltered)
            {
                var (first, last) = FindLongestJoinedSegment(pieces, isAltered, (decimal)maxInterruption);
                if (first < 0)
                    return;

                double fraction = (pieces[last].OffsetEnd - pieces[first].Offset) / (double)pieces[^1].OffsetEnd;
                if (fraction < partialFraction)
                    return;

                int copyNumber = pieces.Skip(first).Take(last - first + 1)
                    .Where(p => isAltered(p.CopyNumber))
                    .GroupBy(p => p.CopyNumber)
                    .OrderByDescending(g => g.Sum(p => p.Length)).ThenBy(g => g.Key)
                    .First().Key;
                events.Add(new ArmLevelAneuploidy(
                    chromosome.Key, region, fraction >= armFraction ? direction : "Partial" + direction,
                    (int)pieces[first].Start, (int)(pieces[last].Start + pieces[last].Length - 1), copyNumber, fraction));
            }
        }

        return events;
    }

    /// <summary>The part of a state inside a region; <paramref name="Offset"/> counts the bases with a state before it.</summary>
    private readonly record struct StatePiece(long Start, long Length, long Offset, int CopyNumber)
    {
        public long OffsetEnd => Offset + Length;
    }

    private static void ValidateStates(List<CopyNumberState> copyNumberStates)
    {
        for (int i = 0; i < copyNumberStates.Count; i++)
        {
            var state = copyNumberStates[i];
            if (state.CopyNumber < 0 || state.Start < 0 || state.End < state.Start)
                throw new ArgumentException($"Invalid state {state.Chromosome}:{state.Start}-{state.End} with copy number {state.CopyNumber}.", nameof(copyNumberStates));
            if (i > 0 && state.Start <= copyNumberStates[i - 1].End)
                throw new ArgumentException($"The states of {state.Chromosome} overlap at {state.Start}.", nameof(copyNumberStates));
        }
    }

    private static IEnumerable<(string Region, List<StatePiece> Pieces)> SplitIntoRegions(
        string chromosome, List<CopyNumberState> states, IReadOnlyDictionary<string, (int Start, int End)>? centromeres)
    {
        const long end = long.MaxValue;
        if (centromeres is null || !centromeres.TryGetValue(chromosome, out var centromere))
        {
            yield return ("whole", Clip(states, (0, end)));
            yield break;
        }

        yield return ("p", Clip(states, (0, centromere.Start)));
        yield return ("q", Clip(states, (centromere.End, end)));
        yield return ("whole", Clip(states, (0, centromere.Start), (centromere.End, end)));
    }

    private static List<StatePiece> Clip(List<CopyNumberState> states, params (long Start, long End)[] intervals)
    {
        var pieces = new List<StatePiece>();
        long offset = 0;
        foreach (var state in states)
        {
            foreach (var (start, end) in intervals)
            {
                long from = Math.Max(state.Start, start);
                long length = Math.Min(state.End + 1L, end) - from;
                if (length <= 0)
                    continue;

                pieces.Add(new StatePiece(from, length, offset, state.CopyNumber));
                offset += length;
            }
        }

        return pieces;
    }

    /// <summary>
    /// First and last piece of the longest segment between two altered pieces with at most <paramref name="maxInterruption"/> of
    /// its length unaltered, the first one on a tie; (-1, -1) when no piece is altered.
    /// </summary>
    private static (int First, int Last) FindLongestJoinedSegment(
        List<StatePiece> pieces, Func<int, bool> isAltered, decimal maxInterruption)
    {
        // A base scores maxInterruption when altered and maxInterruption − 1 otherwise: a segment is valid when its sum is ≥ 0.
        // Widest valid pair in linear time: compare the lowest sum before any later start with the highest sum at any later end.
        int[] altered = Enumerable.Range(0, pieces.Count).Where(i => isAltered(pieces[i].CopyNumber)).ToArray();
        if (altered.Length == 0)
            return (-1, -1);

        var lowestBefore = new decimal[altered.Length];
        var highestAfter = new decimal[altered.Length];
        decimal sum = 0;
        long previousEnd = 0;
        for (int i = 0; i < altered.Length; i++)
        {
            var piece = pieces[altered[i]];
            sum += (maxInterruption - 1) * (piece.Offset - previousEnd);
            lowestBefore[i] = i == 0 ? sum : Math.Min(sum, lowestBefore[i - 1]);
            sum += maxInterruption * piece.Length;
            highestAfter[i] = sum;
            previousEnd = piece.OffsetEnd;
        }

        for (int i = altered.Length - 2; i >= 0; i--)
            highestAfter[i] = Math.Max(highestAfter[i], highestAfter[i + 1]);

        var best = (First: altered[0], Last: altered[0]);
        long bestLength = 0;
        for (int first = 0, last = 0; first < altered.Length && last < altered.Length;)
        {
            if (highestAfter[last] >= lowestBefore[first])
            {
                long length = pieces[altered[last]].OffsetEnd - pieces[altered[first]].Offset;
                if (length > bestLength)
                    (best, bestLength) = ((altered[first], altered[last]), length);
                last++;
            }
            else
            {
                first++;
            }
        }

        return best;
    }
}
