using System.Buffers.Binary;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SuffixTree.Esa;

/// <summary>
/// EXPERIMENT of work package S2.9, part 2 (ADR-005 section 4.4, under the stopping rule of PROCESS.md; pre-registered in PROGRESS-S2.md before it was timed): the kernels of a text of three or four letters (2 bits per symbol) with the width as a constant instead
/// of a field, and the typed text of SA-IS in four bits per position. <see cref="TwoBit"/> selects it for the Bench (the arm <c>P2</c>); the arm <c>P1</c> is the generic packed reader of part 1.
/// </summary>
internal static class PackedKernels
{
    /// <summary>True: a packed text of 2 bits per symbol is read by <see cref="Packed2PtrText"/> and <see cref="Packed2LcpText"/> and SA-IS keeps symbol and type in a nibble (<see cref="PackedNibbles"/>); false: the generic reader and <see cref="PackedBytes"/>.</summary>
    internal static bool TwoBit { get; set; }
}

/// <summary>The symbols of a packed text of 2 bits per symbol: one byte load and a shift (a symbol never straddles a byte).</summary>
internal readonly struct Packed2PtrText(Buf<byte> data, int length) : IPtrText
{
    /// <inheritdoc />
    public int Length { get; } = length;

    /// <inheritdoc />
    public int this[int index]
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => (data[index >> 2] >> (6 - ((index & 3) << 1))) & 3;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Prefetch(int index) => data.Prefetch(index >> 2);
}

/// <summary>Symbol and S/L type of a position in four bits (<c>(symbol &lt;&lt; 1) | isS</c> in a nibble, the even position in the low one): half the footprint of <see cref="PackedBytes"/> for the random reads of the induction passes.</summary>
internal readonly struct PackedNibbles(Buf<byte> nibbles) : ITypedText
{
    /// <summary>Alphabets of at most this many symbols fit the nibble (two bits of symbol, one of type).</summary>
    internal const int Limit = 4;

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Get(int i, out int symbol, out int isS)
    {
        int v = (nibbles[i >> 1] >> ((i & 1) << 2)) & 15;
        symbol = v >> 1;
        isS = v & 1;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int Symbol(int i) => ((nibbles[i >> 1] >> ((i & 1) << 2)) & 15) >> 1;

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int IsS(int i) => (nibbles[i >> 1] >> ((i & 1) << 2)) & 1;

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Same(int x, int y) => (((nibbles[x >> 1] >> ((x & 1) << 2)) ^ (nibbles[y >> 1] >> ((y & 1) << 2))) & 15) == 0;

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Prefetch(int i) => nibbles.Prefetch(i >> 1);
}

/// <summary>Writes the nibbles (a read-modify-write of the byte that holds the position and its neighbour).</summary>
internal readonly struct NibbleSink(Buf<byte> nibbles) : ITypeSink
{
    /// <inheritdoc />
    public void SetSentinel(int n) => Put(n, 1);

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Set(int i, int symbol, int isS) => Put(i, (symbol << 1) | isS);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private void Put(int i, int value)
    {
        int shift = (i & 1) << 2;
        nibbles[i >> 1] = (byte)((nibbles[i >> 1] & (0xF0 >> shift)) | (value << shift));
    }
}

/// <summary>A packed text of 2 bits per symbol for the LCP kernels: <see cref="PackedLcpText"/> with the width as a constant (a window holds 32 symbols).</summary>
internal readonly struct Packed2LcpText(Buf<byte> data) : ILcpText
{
    private const int HeadSymbols = 8;

    /// <inheritdoc />
    public int Width => 32;

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Prefetch(int index) => data.Prefetch(index >> 2);

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Same(int a, int b) => Symbol(a) == Symbol(b);

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int EqualPrefix(int a, int b)
    {
        ulong x = Window(a) ^ Window(b);
        return x == 0 ? 32 : BitOperations.LeadingZeroCount(x) >> 1;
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
        while (i + 32 <= max)
        {
            ulong x = Window(a + i) ^ Window(b + i);
            if (x != 0) return i + (BitOperations.LeadingZeroCount(x) >> 1);
            i += 32;
        }
        while (i < max && Symbol(a + i) == Symbol(b + i)) i++;
        return i;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private int Symbol(int index) => (data[index >> 2] >> (6 - ((index & 3) << 1))) & 3;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private ulong Window(int index)
    {
        int q = index >> 2;
        int s = (index & 3) << 1;
        ulong w = BinaryPrimitives.ReverseEndianness(data.ReadUnaligned<ulong>(q));
        return s == 0 ? w : (w << s) | ((ulong)data[q + 8] >> (8 - s));
    }
}
