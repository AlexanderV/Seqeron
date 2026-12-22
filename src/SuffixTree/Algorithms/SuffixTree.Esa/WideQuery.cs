using System.Runtime.CompilerServices;

namespace SuffixTree.Esa;

/// <summary>
/// The query as the walks of the 64-bit copies read it (work package S3.3): symbols by index, in the numbering of the walk (a whole query is numbered from 0; a chunk of a stream continues the numbering of the chunks before it).
/// A struct, so that the walks are specialised: a span, the reverse complement of a span read on the fly (no reverse-complement string), or the chunk of a stream.
/// </summary>
internal interface IQuery
{
    /// <summary>The index after the last symbol that is available now.</summary>
    long Length { get; }

    /// <summary>The symbol at <paramref name="index"/>.</summary>
    int At(long index);

    /// <summary>
    /// Tells the query that <c>query[start .. start + length)</c> equals <c>text[occurrence .. occurrence + length)</c>: a stream does not keep the symbols of a match in flight, it reads them from the text (the
    /// walk calls this before it reads any symbol that lies before the current chunk); a span ignores it.
    /// </summary>
    void Matched(long start, long occurrence, long length);
}

/// <summary>A query that is a span (at most 2^31 - 1 symbols).</summary>
internal readonly ref struct SpanQuery : IQuery
{
    private readonly ReadOnlySpan<char> _span;

    /// <summary>A query over <paramref name="span"/>.</summary>
    internal SpanQuery(ReadOnlySpan<char> span) => _span = span;

    /// <inheritdoc />
    public long Length => _span.Length;

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int At(long index) => _span[(int)index];

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Matched(long start, long occurrence, long length)
    {
    }
}

/// <summary>The reverse complement of a span, read on the fly: <c>At(i)</c> is the complement of <c>span[L - 1 - i]</c>. Every letter has a complement (the caller checked), so a read cannot fail.</summary>
internal readonly ref struct ReverseComplementQuery : IQuery
{
    private readonly ReadOnlySpan<char> _span;
    private readonly StrandAlphabet _alphabet;

    /// <summary>The reverse complement of <paramref name="span"/> under <paramref name="alphabet"/>.</summary>
    internal ReverseComplementQuery(ReadOnlySpan<char> span, StrandAlphabet alphabet)
    {
        _span = span;
        _alphabet = alphabet;
    }

    /// <inheritdoc />
    public long Length => _span.Length;

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int At(long index) => _alphabet.Complement(_span[(int)(_span.Length - 1 - index)]);

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Matched(long start, long occurrence, long length)
    {
    }
}

/// <summary>
/// The chunk of a stream: the symbols from <see cref="Base"/> to <see cref="Length"/> are the chunk, the symbols before it that a walk still reads are the matched part of the query, which equals the text at an occurrence of the
/// match (<see cref="Matched"/>), so a match in flight of any length costs no memory.
/// </summary>
internal ref struct StreamQuery<TNode, TNav> : IQuery
    where TNav : struct, IWideNavigator<TNode>
{
    private readonly ReadOnlySpan<char> _chunk;
    private readonly long _base;
    private readonly TNav _nav;
    private long _matchStart;
    private long _matchOccurrence;
    private long _matchLength;

    /// <summary>The chunk that starts at the query index <paramref name="start"/>.</summary>
    internal StreamQuery(TNav nav, ReadOnlySpan<char> chunk, long start)
    {
        _nav = nav;
        _chunk = chunk;
        _base = start;
        _matchLength = 0;
        _matchStart = 0;
        _matchOccurrence = 0;
    }

    /// <summary>The query index of the first symbol of the chunk.</summary>
    internal readonly long Base => _base;

    /// <inheritdoc />
    public readonly long Length => _base + _chunk.Length;

    /// <inheritdoc />
    public readonly int At(long index)
    {
        if (index >= _base) return _chunk[(int)(index - _base)];
        if (index >= _matchStart && index < _matchStart + _matchLength) return _nav.TextAt(_matchOccurrence + (index - _matchStart));
        throw new InvalidOperationException($"the walk read the query at {index}, before the chunk that starts at {_base} and outside the part of the query that equals the text ({_matchStart} .. {_matchStart + _matchLength})");
    }

    /// <inheritdoc />
    public void Matched(long start, long occurrence, long length)
    {
        _matchStart = start;
        _matchOccurrence = occurrence;
        _matchLength = length;
    }
}
