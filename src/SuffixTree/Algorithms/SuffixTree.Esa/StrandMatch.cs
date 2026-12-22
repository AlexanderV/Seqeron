namespace SuffixTree.Esa;

/// <summary>
/// A maximal match of a query against the text on a strand (work package S3.2, ADR-006 section 2.3; <c>mummer</c> without <c>-c</c> and <c>NucmerAnchor</c> report the same numbers). <see cref="TextStart"/> is the start on the
/// forward strand of the text. <see cref="QueryStart"/> is the start <b>on the strand that was searched</b>: for a reverse match the walk runs over the reverse complement of the query, and this is the position on it.
/// <see cref="ForwardQueryStart"/> is the position on the query as it is, <c>L - (QueryStart + Length)</c> for a reverse match (<c>L</c> the length of the query) and <see cref="QueryStart"/> for a forward match.
/// Positions are 64-bit from the start; <see cref="Length"/> is an <see cref="int"/> (a match of a query that is at most 2^31 - 1 symbols long).
/// </summary>
/// <param name="Strand">The strand on which the match was found.</param>
/// <param name="TextStart">The start of the match on the forward strand of the text.</param>
/// <param name="QueryStart">The start of the match on the strand searched (the query, or its reverse complement).</param>
/// <param name="Length">The length of the match.</param>
/// <param name="ForwardQueryStart">The start of the match on the query as it is.</param>
public readonly record struct StrandMatch(Strand Strand, long TextStart, long QueryStart, int Length, long ForwardQueryStart);
