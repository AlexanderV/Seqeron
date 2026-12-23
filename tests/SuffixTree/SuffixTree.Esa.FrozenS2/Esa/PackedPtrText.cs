using System.Buffers.Binary;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SuffixTree.Esa;

/// <summary>
/// The dense symbols of a packed text (<see cref="External.PackedTextFormat"/>: <c>b</c> bits per symbol, a big-endian bit stream, 64 zero bytes of padding) for the pointer kernels of SA-IS (work package S2.9, ADR-005 section 4): <see cref="IPtrText"/> over the bytes of a
/// <see cref="Buf{T}"/>. One read is a 16-bit load, a byte swap, a shift and a mask (the symbol lies inside two bytes at any bit offset for <c>b &lt;= 8</c>); in the checked build the load is bounds-checked against the payload. SA-IS reads the text of level 0 in two sequential
/// passes (counting and classification) and then works on the typed bytes, so the cost of this reader is two passes, not the random reads of the induction.
/// </summary>
internal readonly struct PackedPtrText : IPtrText
{
    private readonly Buf<byte> _data;
    private readonly int _bits;
    private readonly int _mask;

    /// <summary>The symbols of <paramref name="length"/> symbols of <paramref name="bits"/> bits in <paramref name="data"/> (the payload with its padding).</summary>
    internal PackedPtrText(Buf<byte> data, int length, int bits)
    {
        _data = data;
        Length = length;
        _bits = bits;
        _mask = (1 << bits) - 1;
    }

    /// <inheritdoc />
    public int Length { get; }

    /// <inheritdoc />
    public int this[int index]
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get
        {
            long bit = (long)index * _bits;
            int window = BinaryPrimitives.ReverseEndianness(_data.ReadUnaligned<ushort>((int)(bit >> 3)));
            return (window >> (16 - _bits - (int)(bit & 7))) & _mask;
        }
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Prefetch(int index) => _data.Prefetch((int)(((long)index * _bits) >> 3));
}

/// <summary>
/// A packed text for the LCP kernels (work package S2.9): the same payload as <see cref="PackedPtrText"/>, read in 64-bit windows (the eight bytes from the byte of the symbol, shifted by the bit offset, and the carry from the ninth, as <c>MappedTextReader</c> does).
/// A window holds <see cref="Width"/> = <c>64 / b</c> symbols; the number of leading equal symbols of two windows is one XOR and one leading-zero count. Every window at a position inside the text lies inside the payload (the 64 bytes of padding).
/// </summary>
internal readonly struct PackedLcpText : ILcpText
{
    private const int HeadSymbols = 8;

    private readonly Buf<byte> _data;
    private readonly int _bits;

    /// <summary>The symbols of <paramref name="length"/> symbols of <paramref name="bits"/> bits in <paramref name="data"/> (the payload with its padding).</summary>
    internal PackedLcpText(Buf<byte> data, int length, int bits)
    {
        _data = data;
        Length = length;
        _bits = bits;
        Width = 64 / bits;
    }

    /// <summary>Number of symbols.</summary>
    internal int Length { get; }

    /// <inheritdoc />
    public int Width { get; }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Prefetch(int index) => _data.Prefetch((int)(((long)index * _bits) >> 3));

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Same(int a, int b) => Symbol(a) == Symbol(b);

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int EqualPrefix(int a, int b)
    {
        ulong x = Window(a) ^ Window(b);
        if (x == 0) return Width;
        int matched = BitOperations.LeadingZeroCount(x) / _bits;
        return matched < Width ? matched : Width; // at 3 bits the 64th bit is no symbol: a difference there is a match of all 21
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int CommonPrefix(int a, int b, int max)
    {
        int i = 0;
        int head = max < HeadSymbols ? max : HeadSymbols;
        while (i < head)
        {
            if (Symbol(a + i) != Symbol(b + i)) return i;
            i++;
        }
        int width = Width;
        while (i + width <= max)
        {
            ulong x = Window(a + i) ^ Window(b + i);
            if (x != 0)
            {
                int matched = BitOperations.LeadingZeroCount(x) / _bits;
                if (matched < width) return i + matched;
            }
            i += width;
        }
        while (i < max && Symbol(a + i) == Symbol(b + i)) i++;
        return i;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private int Symbol(int index)
    {
        long bit = (long)index * _bits;
        int window = BinaryPrimitives.ReverseEndianness(_data.ReadUnaligned<ushort>((int)(bit >> 3)));
        return (window >> (16 - _bits - (int)(bit & 7))) & ((1 << _bits) - 1);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private ulong Window(int index)
    {
        long bit = (long)index * _bits;
        int q = (int)(bit >> 3);
        int s = (int)(bit & 7);
        ulong w = BinaryPrimitives.ReverseEndianness(_data.ReadUnaligned<ulong>(q));
        return s == 0 ? w : (w << s) | ((ulong)_data[q + 8] >> (8 - s));
    }
}
