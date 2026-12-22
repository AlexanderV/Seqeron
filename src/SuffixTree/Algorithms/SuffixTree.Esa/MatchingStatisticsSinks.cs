namespace SuffixTree.Esa;

/// <summary>
/// Receives the matching statistics of a query (work package S3.4): for every query start, in ascending order, the length of the longest prefix of the query from that start that occurs in the text and the suffix-array interval of that
/// prefix. <b>The interval:</b> <c>[lo, hi]</c> are ranks of the suffix array (<see cref="MatchingStatistics.Locate"/> reads the text positions through them, lazily); <c>hi - lo + 1</c> is the number of occurrences; rank 0 (the empty suffix) is never
/// inside the interval of a non-empty match. <b>A match of length 0</b> (the letter does not occur in the text) is reported as <c>(queryStart, 0, 0, -1)</c>: count 0, an empty interval. A sink is a <b>struct</b> passed by reference to a generic member,
/// which the JIT specialises: a call of <see cref="Add"/> costs what the body costs and allocates nothing. <b>How a caller bounds the memory of an answer:</b> the walk keeps O(1) beyond the sink (the locus of the match, no array that grows with the
/// query or with the number of matches), so the answer takes what the sink keeps (a summing or a counting sink keeps none; a sink that writes into a span the caller owns keeps what the span holds); positions are never listed by the walk.
/// </summary>
public interface IMatchingStatisticsSink
{
    /// <summary>The matching statistic of one query start.</summary>
    /// <param name="queryStart">The start in the query (on the strand searched), 0-based, plus the query offset of a stream.</param>
    /// <param name="length">The length of the longest prefix of the query from that start that occurs in the text (0 when the letter does not).</param>
    /// <param name="lo">The first rank of the suffix-array interval of that prefix (0 for an empty match).</param>
    /// <param name="hi">The last rank of the interval (-1 for an empty match: count 0).</param>
    void Add(long queryStart, long length, long lo, long hi);
}

/// <summary>
/// One matching statistic of a query on a strand (work package S3.4, ADR-006 section 15.1): <see cref="QueryStart"/> is the position on the strand that was searched (the reverse complement of the query for <see cref="Strand.Reverse"/>) and
/// <see cref="ForwardQueryStart"/> the start of the same interval on the forward strand, <c>L - (q' + len)</c> for the reverse strand, where <c>L</c> is the length of the query (an empty match at <c>q'</c> gives <c>L - q'</c>).
/// </summary>
/// <param name="Strand">The strand searched.</param>
/// <param name="QueryStart">The start in the query of the strand searched.</param>
/// <param name="ForwardQueryStart">The start of the matched interval of the query on the forward strand.</param>
/// <param name="Length">The length of the match (0 when the letter does not occur).</param>
/// <param name="Lo">The first rank of the suffix-array interval (0 for an empty match).</param>
/// <param name="Hi">The last rank of the interval (-1 for an empty match).</param>
public readonly record struct StrandMatchingStatistic(Strand Strand, long QueryStart, long ForwardQueryStart, long Length, long Lo, long Hi)
{
    /// <summary>The number of occurrences of the match in the text, <c>Hi - Lo + 1</c> (0 for an empty match).</summary>
    public long Count => Hi - Lo + 1;
}

/// <summary>
/// Receives the matching statistics of a query on the strands of a mode (work package S3.4): a struct sink of <see cref="StrandMatchingStatistic"/>; the order is the events of the forward strand, then those of the reverse strand, each by ascending
/// query start. How a caller bounds the memory of an answer: see <see cref="IMatchingStatisticsSink"/>.
/// </summary>
public interface IStrandMatchingStatisticsSink
{
    /// <summary>One matching statistic.</summary>
    /// <param name="value">The statistic.</param>
    void Add(in StrandMatchingStatistic value);
}
