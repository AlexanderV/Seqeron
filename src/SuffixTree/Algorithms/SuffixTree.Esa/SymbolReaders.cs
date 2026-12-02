namespace SuffixTree.Esa;

/// <summary>Storage width of a prepared symbol sequence.</summary>
internal enum SymbolWidth : byte
{
    /// <summary>One byte per symbol (alphabet of at most 256 symbols after the dense remap).</summary>
    Byte,

    /// <summary>Two bytes per symbol (alphabet of up to 65,536 UTF-16 code units).</summary>
    UShort,

    /// <summary>Four bytes per symbol (reduced strings of the SA-IS recursion, integer alphabets).</summary>
    Int,
}

/// <summary>
/// Read access to a sequence of non-negative integer symbols. Implementations are (ref) structs so that the generic kernels are
/// specialised by the JIT per width and the call is inlined (ADR-002 section 2 item 2); there is no virtual dispatch.
/// </summary>
internal interface ISymbolReader
{
    /// <summary>Number of symbols.</summary>
    int Length { get; }

    /// <summary>The symbol at <paramref name="index"/> (0-based, bounds-checked by the underlying span).</summary>
    int this[int index] { get; }
}

/// <summary>Symbols stored as bytes.</summary>
internal readonly ref struct ByteSymbols(ReadOnlySpan<byte> data) : ISymbolReader
{
    private readonly ReadOnlySpan<byte> _data = data;

    public int Length => _data.Length;

    public int this[int index] => _data[index];
}

/// <summary>Symbols stored as 16-bit unsigned integers.</summary>
internal readonly ref struct UShortSymbols(ReadOnlySpan<ushort> data) : ISymbolReader
{
    private readonly ReadOnlySpan<ushort> _data = data;

    public int Length => _data.Length;

    public int this[int index] => _data[index];
}

/// <summary>Symbols stored as 32-bit integers.</summary>
internal readonly ref struct IntSymbols(ReadOnlySpan<int> data) : ISymbolReader
{
    private readonly ReadOnlySpan<int> _data = data;

    public int Length => _data.Length;

    public int this[int index] => _data[index];
}

/// <summary>Symbols stored in an index-typed buffer (the reduced strings of the SA-IS recursion live in the suffix-array buffer itself).</summary>
internal readonly ref struct IndexSymbols<TIdx>(ReadOnlySpan<TIdx> data) : ISymbolReader
    where TIdx : unmanaged, System.Numerics.IBinaryInteger<TIdx>
{
    private readonly ReadOnlySpan<TIdx> _data = data;

    public int Length => _data.Length;

    public int this[int index] => int.CreateChecked(_data[index]);
}

/// <summary>
/// The symbols of a packed text (<see cref="External.PackedTextFormat"/>: <c>b</c> bits per symbol, a big-endian bit stream, 64 zero bytes of padding) over the bytes of the payload, in safe code: the reader of the reference kernels and of the tests (work package S2.9). A read at or beyond the
/// length is an <see cref="IndexOutOfRangeException"/>, though the padding is inside the span (a padding symbol is not a symbol of the text).
/// </summary>
internal readonly ref struct PackedTextSymbols : ISymbolReader
{
    private readonly ReadOnlySpan<byte> _payload;
    private readonly int _length;
    private readonly int _bits;

    /// <summary>The <paramref name="length"/> symbols of <paramref name="bits"/> bits in <paramref name="payload"/> (data and padding).</summary>
    internal PackedTextSymbols(ReadOnlySpan<byte> payload, int length, int bits)
    {
        _payload = payload;
        _length = length;
        _bits = bits;
    }

    /// <inheritdoc />
    public int Length => _length;

    /// <inheritdoc />
    public int this[int index]
    {
        get
        {
            if ((uint)index >= (uint)_length) ThrowOutside(index);
            long bit = (long)index * _bits;
            int at = (int)(bit >> 3);
            int window = (_payload[at] << 8) | _payload[at + 1];
            return (window >> (16 - _bits - (int)(bit & 7))) & ((1 << _bits) - 1);
        }
    }

    private void ThrowOutside(int index)
#pragma warning disable CA2201, S112 // the contract of ISymbolReader: a read outside the symbols is the IndexOutOfRangeException of the span readers
        => throw new IndexOutOfRangeException($"the packed text has {_length} symbols, position {index} was read");
#pragma warning restore CA2201, S112
}
