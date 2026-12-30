namespace SuffixTree.Esa;

/// <summary>
/// An anchor for <see cref="MatchChaining"/> (work package S3.9, ADR-006 O-S3-6): one exact match between a reference document and a query, the input of the clustering of MUMmer's <c>mgaps</c>. A maximal exact match or a maximal unique
/// match of <see cref="CollectionIndex"/> becomes an anchor with <see cref="Of(in CollectionMatch)"/>, a match of <see cref="StrandSearch"/> with <see cref="Of(long, in StrandMatch)"/>. All numbers are 64-bit.
/// </summary>
/// <param name="DocumentId">The reference document that holds the match (the documents of a call are told apart by this number only).</param>
/// <param name="ReferenceOffset">The offset of the first letter of the match in its document, on the forward strand, at least 0.</param>
/// <param name="QueryOffset">The offset of the first letter of the match in the query <b>on the strand that was searched</b> (for a <see cref="Strand.Reverse"/> match, on the reverse complement of the query), at least 0.</param>
/// <param name="Length">The length of the match, at least 1.</param>
/// <param name="Strand">The strand of the query on which the match was found.</param>
public readonly record struct Anchor(long DocumentId, long ReferenceOffset, long QueryOffset, long Length, Strand Strand)
{
    /// <summary>The anchor of a match of a collection (a MEM or a MUM of <see cref="CollectionIndex"/>).</summary>
    /// <param name="match">The match.</param>
    /// <returns>The anchor with the document, the offset in it, the query start on the strand searched and the length of <paramref name="match"/>.</returns>
    public static Anchor Of(in CollectionMatch match) => new(match.Document, match.Offset, match.QueryStart, match.Length, match.Strand);

    /// <summary>The anchor of a match of a single text (<see cref="StrandSearch"/>), for the document number that the caller gives it.</summary>
    /// <param name="documentId">The number of the document that is the text.</param>
    /// <param name="match">The match.</param>
    /// <returns>The anchor with <paramref name="documentId"/>, the text start, the query start on the strand searched and the length of <paramref name="match"/>.</returns>
    public static Anchor Of(long documentId, in StrandMatch match) => new(documentId, match.TextStart, match.QueryStart, match.Length, match.Strand);
}
