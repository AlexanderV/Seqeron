namespace SuffixTree.Esa;

/// <summary>
/// Receives the matches of a walk (work package S3.3): the 64-bit copies of MEM, MUM and the anchors hand every match to a <b>struct</b> sink, so that nothing grows with the number of matches unless the sink makes it grow. A sink is
/// passed by reference to a generic member (<c>where TSink : struct, IMatchSink</c>), which the JIT specialises: a call of <see cref="Add"/> costs what the body costs and allocates nothing. <b>How a caller bounds the memory of an
/// answer with many matches:</b> the sink is the caller's, so the answer takes the memory that the sink keeps (a counting or checksum sink keeps none); the walk itself buffers the hits of one query start in the default order
/// (<see cref="MatchOrder.TextPosition"/>: at most <see cref="WideMatching.MaxSortedHitsPerStart"/> hits, refused by name above it), nothing in <see cref="MatchOrder.SuffixArray"/>, and the candidates of MUM
/// <see cref="MumUniqueness.Both"/> (24 bytes each, one per reference-unique match of the whole query); a larger minimum length lowers every one of them.
/// </summary>
public interface IMatchSink
{
    /// <summary>One match: <c>text[textPosition .. textPosition + length)</c> equals <c>query[queryPosition .. queryPosition + length)</c>.</summary>
    /// <param name="textPosition">The start in the text, 0-based.</param>
    /// <param name="queryPosition">The start in the query (on the strand searched), 0-based, plus the query offset of a stream.</param>
    /// <param name="length">The length of the match.</param>
    void Add(long textPosition, long queryPosition, long length);
}

/// <summary>Receives the matches of a query on the strands of a mode (work package S3.3): a struct sink of <see cref="StrandMatch"/>; the order is the forward matches, then the reverse ones, each in the order of the walk. How a caller bounds memory: see <see cref="IMatchSink"/>.</summary>
public interface IStrandMatchSink
{
    /// <summary>One match.</summary>
    /// <param name="match">The match.</param>
    void Add(in StrandMatch match);
}

/// <summary>
/// Receives the longest common substrings of the text and a query (work package S3.3): for each end in the query at which a longest common substring ends, in the order of the ends, one <see cref="QueryOccurrence"/> and then
/// <see cref="TextOccurrence"/> for each of its occurrences in the text in suffix-array order. Nothing is buffered by the walk, so a caller bounds the memory of the answer by what the sink keeps.
/// </summary>
public interface ILcsSink
{
    /// <summary>An occurrence of a longest common substring in the query.</summary>
    /// <param name="queryPosition">Its start in the query.</param>
    /// <param name="length">Its length (the same for every call of one walk).</param>
    /// <param name="textOccurrences">The number of <see cref="TextOccurrence"/> calls that follow.</param>
    void QueryOccurrence(long queryPosition, long length, long textOccurrences);

    /// <summary>An occurrence of the substring of the last <see cref="QueryOccurrence"/> in the text.</summary>
    /// <param name="textPosition">Its start in the text, 0-based.</param>
    void TextOccurrence(long textPosition);
}

/// <summary>A match with 64-bit fields, the element of the lists that the convenience members of <see cref="WideMatching"/> return for small answers.</summary>
/// <param name="PositionInText">The start in the text.</param>
/// <param name="PositionInQuery">The start in the query.</param>
/// <param name="Length">The length.</param>
public readonly record struct WideMatch(long PositionInText, long PositionInQuery, long Length);

/// <summary>The order in which the matches of one query start are handed to the sink; the starts themselves are always in ascending order.</summary>
public enum MatchOrder
{
    /// <summary>Ascending text position within a start: the order of the 32-bit members. The hits of one start are buffered and sorted (at most <see cref="WideMatching.MaxSortedHitsPerStart"/>: a start with more hits is refused by name).</summary>
    TextPosition = 0,

    /// <summary>The order in which the leaves are visited (suffix-array order, grouped by the depth at which the match leaves the path): no buffer, no limit on the number of hits of a start.</summary>
    SuffixArray = 1,
}

/// <summary>What a <see cref="MatchStream"/> computes.</summary>
public enum MatchKind
{
    /// <summary>The maximal exact matches (MEM, MUMmer <c>-maxmatch</c>).</summary>
    MaximalExact = 0,

    /// <summary>The maximal unique matches (MUM): <see cref="MumUniqueness.Both"/> emits at <see cref="MatchStream.Finish{TSink}"/>, <see cref="MumUniqueness.Reference"/> as the matches are decided.</summary>
    MaximalUnique = 1,

    /// <summary>The exact-match anchors (one match per maximal run of matching statistics of at least the minimum length, at its first peak).</summary>
    Anchors = 2,

    /// <summary>The first longest common substring of the text and the whole query: one match, emitted at <see cref="MatchStream.Finish{TSink}"/> (none when no letter is shared).</summary>
    LongestCommonSubstring = 3,
}
