namespace SuffixTree.Esa;

/// <summary>
/// A seed (work package S3.5, ADR-006 section 4): a <b>supermaximal exact match</b> (SMEM) of a query against the text, that is a substring of the query that occurs in the text and that no longer substring of the query that occurs
/// contains (Li's definition; the same set as the rule on the matching statistics, "the right end of the match of start <c>i</c> exceeds that of start <c>i - 1</c>"), or, with re-seeding, a match that covers the middle of a long seed.
/// <para><b>Coordinates</b> are those of ADR-006 section 15.1: <see cref="QueryStart"/> is the start on the strand that was searched (the query, or its reverse complement) and <see cref="ForwardQueryStart"/> the start of the same
/// letters on the query as it is. The text positions are <b>not</b> in the seed: <c>[Lo, Hi]</c> is the interval of the suffix array of the occurrences, and <see cref="MatchingStatistics.Locate"/> reads the positions of it, on the
/// forward strand of the text, as many as the caller asks for. A seed whose <see cref="Count"/> is above <c>SeedOptions.MaxOccurrences</c> is reported with its count and the empty interval <c>[0, -1]</c>: it has no positions
/// (<see cref="HasPositions"/> is false).</para>
/// </summary>
/// <param name="Strand">The strand that was searched.</param>
/// <param name="QueryStart">The start in the query of the strand searched, 0-based, plus the query offset of a stream.</param>
/// <param name="Length">The length of the seed, at least <c>SeedOptions.MinLength</c>.</param>
/// <param name="Count">The number of occurrences of the seed in the text (the true number, whatever the maximum).</param>
/// <param name="Lo">The first rank of the suffix-array interval of the occurrences (0 when the positions are withheld).</param>
/// <param name="Hi">The last rank of the interval (-1 when the positions are withheld).</param>
/// <param name="IsReseed">True when the seed comes from re-seeding (see <c>SeedOptions.ReseedFactor</c>) and not from the first pass.</param>
public readonly record struct Seed(Strand Strand, long QueryStart, long Length, long Count, long Lo, long Hi, bool IsReseed)
{
    /// <summary>True when the interval <c>[Lo, Hi]</c> is not empty, so that <see cref="MatchingStatistics.Locate"/> lists the positions: always but for a seed above <c>SeedOptions.MaxOccurrences</c>.</summary>
    public bool HasPositions => Hi >= Lo;

    /// <summary>The start of the seed on the query as it is: <see cref="QueryStart"/> on the forward strand, <c>L - (q' + len)</c> on the reverse strand.</summary>
    /// <param name="queryLength">The length <c>L</c> of the whole query (a stream does not know it before <c>Finish</c>; subtract its query offset from <see cref="QueryStart"/> first).</param>
    /// <returns>The forward start.</returns>
    public long ForwardQueryStart(long queryLength) => Strand == Strand.Forward ? QueryStart : queryLength - (QueryStart + Length);
}

/// <summary>
/// Receives the seeds of a query (work package S3.5): a <b>struct</b> sink passed by reference to a generic member, so that the JIT specialises it and a call costs what its body costs and allocates nothing. <b>The order:</b> the
/// seeds of the first pass of one strand come by ascending query start; the re-seeds of a seed come (by ascending start) when the walk has decided the start at its middle; with <see cref="StrandMode.Both"/> all the seeds of the
/// forward strand come first, then all those of the reverse strand. <b>How a caller bounds the memory of an answer:</b> the finder keeps nothing of the answer (no list of seeds, no positions), so the answer takes what the sink
/// keeps; positions are read only by <see cref="MatchingStatistics.Locate"/>, a page at a time into a span of the caller's size.
/// </summary>
public interface ISeedSink
{
    /// <summary>One seed.</summary>
    /// <param name="seed">The seed.</param>
    void Add(in Seed seed);
}
