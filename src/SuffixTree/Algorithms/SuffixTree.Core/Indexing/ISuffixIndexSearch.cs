using System;
using System.Collections.Generic;

namespace SuffixTree.Indexing;

/// <summary>
/// Pattern-level search over an index at 64 bits (work package S2.6, ADR-005 section 3.2): the calls that <see cref="ISuffixTreeSearch"/> offers with <see cref="int"/> results, with <see cref="long"/> counts and positions, so that a text of more
/// than 2^31 symbols can be searched without a locus loop. The members are additive: the <see cref="int"/> API of the existing interfaces is unchanged and its members keep their names, because a <c>long</c> return type cannot overload the
/// <c>int</c> one. Every member answers the same question as the corresponding walk over <see cref="ISuffixIndex"/> (<see cref="ISuffixIndex.TryExtendRight(in IndexLocus, ReadOnlySpan{char}, out IndexLocus)"/> from <see cref="ISuffixIndex.Root"/>,
/// <see cref="ISuffixIndex.Count"/>, <see cref="ISuffixIndex.Locate"/>), with no more state than the pattern. Implementations are safe for concurrent readers; a call on a disposed index throws <see cref="ObjectDisposedException"/>.
/// </summary>
/// <remarks>
/// The pattern is a sequence of UTF-16 code units; a code unit that does not occur in the text (any code unit above 255 for an engine that holds bytes) makes the pattern absent: count 0, nothing found. The empty pattern is
/// the root: <see cref="LongCount"/> is <see cref="ISuffixIndex.TextLength"/> (as <see cref="ISuffixTreeSearch.CountOccurrences(string)"/> counts it), <see cref="TryFind"/> returns <see cref="ISuffixIndex.Root"/>, and the positions are
/// all <c>n</c> start positions of the text in engine order.
/// </remarks>
public interface ISuffixIndexSearch : ISuffixIndex
{
    /// <summary>The number of start positions of <paramref name="pattern"/> in the text (overlapping occurrences included); 0 when it does not occur.</summary>
    /// <param name="pattern">The pattern; a <see cref="string"/> converts to it implicitly (a null string is the empty pattern).</param>
    /// <returns>The count, at 64 bits; the empty pattern counts <see cref="ISuffixIndex.TextLength"/>.</returns>
    long LongCount(ReadOnlySpan<char> pattern);

    /// <summary>The locus of <paramref name="pattern"/>: the same as <c>TryExtendRight(Root, pattern, out locus)</c>.</summary>
    /// <param name="pattern">The pattern.</param>
    /// <param name="locus">The locus of the pattern (its <see cref="IndexLocus.Length"/> is the length of the pattern) when it occurs; the default locus otherwise.</param>
    /// <returns>True when the pattern occurs in the text (the empty pattern always does).</returns>
    bool TryFind(ReadOnlySpan<char> pattern, out IndexLocus locus);

    /// <summary>
    /// Lazy, paged locate of a pattern: writes up to <paramref name="positions"/>.Length start positions of <paramref name="pattern"/>, after skipping the first <paramref name="skip"/> of them in engine order
    /// (suffix-array engines: suffix-array order, not ascending), and returns the number written. Paging with growing <paramref name="skip"/> enumerates every position exactly once.
    /// </summary>
    /// <param name="pattern">The pattern.</param>
    /// <param name="skip">How many positions to skip; may exceed 2^31.</param>
    /// <param name="positions">Receives the positions.</param>
    /// <returns>The number of positions written (at most <paramref name="positions"/>.Length, an <see cref="int"/> by the length of a span); 0 when the pattern does not occur or <paramref name="skip"/> is at or beyond the count.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="skip"/> is negative (also when the pattern does not occur).</exception>
    int Locate(ReadOnlySpan<char> pattern, long skip, Span<long> positions);

    /// <summary>
    /// Every start position of <paramref name="pattern"/>, lazily, in engine order (suffix-array engines: suffix-array order, not ascending): the list is never materialised, so a pattern with more than 2^31 occurrences can be
    /// consumed, or abandoned after a few. The pattern is resolved when the method is called (an absent pattern is an empty sequence); the positions are read as the sequence is enumerated.
    /// </summary>
    /// <param name="pattern">The pattern.</param>
    /// <returns>The sequence; it can be enumerated more than once and gives the same positions each time.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="pattern"/> is null (at the call, not at the first step).</exception>
    IEnumerable<long> EnumerateOccurrences(string pattern);
}
