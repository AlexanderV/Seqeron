namespace SuffixTree.Esa;

/// <summary>
/// A maximal match (a MEM or a MUM) of a query against a collection, with its document (work package S3.7). The walk is that of the whole separated text, so <see cref="Document"/> and <see cref="Offset"/> only say where the text interval lies:
/// a MEM is maximal in the whole text, which for a separated text is maximal inside its document, and a MUM is unique in the whole collection. The coordinates are those of <see cref="StrandMatch"/>: <see cref="QueryStart"/> is on the strand that
/// was searched and <see cref="ForwardQueryStart"/> is the forward coordinate <c>L - (QueryStart + Length)</c> of a reverse match.
/// </summary>
/// <param name="Strand">The strand of the match.</param>
/// <param name="Document">The document that holds the text interval.</param>
/// <param name="Offset">The offset in the document of the first letter of the text interval (on the forward strand for both strands).</param>
/// <param name="QueryStart">The start in the query, on the strand that was searched.</param>
/// <param name="ForwardQueryStart">The start in the query on its forward strand.</param>
/// <param name="Length">The length of the match.</param>
public readonly record struct CollectionMatch(Strand Strand, long Document, long Offset, long QueryStart, long ForwardQueryStart, long Length);

/// <summary>
/// Receives the matches of <see cref="CollectionIndex.FindMaximalExactMatches{TSink}"/> and <see cref="CollectionIndex.FindMaximalUniqueMatches{TSink}"/>: a struct sink, called once per match, in the order of the walk (the forward strand, then the reverse
/// strand, each by query start and then, for the MEM in <see cref="MatchOrder.TextPosition"/>, by text position). How a caller bounds the memory of an answer: the walk keeps O(1) beyond the sink (<see cref="IMatchSink"/>), so the memory is what the sink keeps.
/// </summary>
public interface ICollectionMatchSink
{
    /// <summary>One match.</summary>
    /// <param name="match">The match.</param>
    void Add(in CollectionMatch match);
}
