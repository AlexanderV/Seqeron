using System.Runtime.InteropServices;

namespace SuffixTree.Esa.External;

/// <summary>
/// A tuple of the distribution of the structure pass (work package S2.8): <c>Low</c> is the place of the key inside its chunk (a position of the text for the first distribution, a rank for the second), <c>A</c> and <c>B</c> are two numbers up to
/// the length of the text. The first distribution carries <c>(position, Phi, rank)</c> (the predecessor of the suffix in the suffix array and its own rank), the second <c>(rank, LCP, next rank)</c> (the LCP value that the Phi pass computed and
/// the rank of the suffix that follows in the text, which is what the PSI array stores). A tuple of a text of at most <see cref="PassTuple4.MaxText"/> symbols takes 12 bytes, a longer one 14.
/// </summary>
internal interface IPassTuple<TSelf>
    where TSelf : unmanaged, IPassTuple<TSelf>
{
    /// <summary>The tuple of a key at place <paramref name="low"/> of its chunk, with the numbers <paramref name="a"/> and <paramref name="b"/> (each at most the length of the text, which the tuple of the stage was chosen for).</summary>
    static abstract TSelf Make(uint low, ulong a, ulong b);

    /// <summary>The place of the key inside its chunk.</summary>
    uint Low { get; }

    /// <summary>The first number.</summary>
    ulong A { get; }

    /// <summary>The second number.</summary>
    ulong B { get; }
}

/// <summary>The tuple of a text of up to 2^32 - 4 symbols (4-byte positions): three 32-bit numbers, 12 bytes.</summary>
[StructLayout(LayoutKind.Sequential, Pack = 1)]
internal readonly struct PassTuple4 : IPassTuple<PassTuple4>
{
    private readonly uint _low;
    private readonly uint _a;
    private readonly uint _b;

    private PassTuple4(uint low, uint a, uint b)
    {
        _low = low;
        _a = a;
        _b = b;
    }

    /// <summary>The longest text of this tuple: the numbers are at most n, and a 4-byte position holds up to 2^32 - 4 symbols.</summary>
    internal static long MaxText => IndexLimits.MaxContainer4;

    public uint Low => _low;

    public ulong A => _a;

    public ulong B => _b;

    public static PassTuple4 Make(uint low, ulong a, ulong b) => new(low, checked((uint)a), checked((uint)b));
}

/// <summary>The tuple of a text of up to 2^40 - 4 symbols (5-byte positions): a 32-bit place in the chunk and two 40-bit numbers, 14 bytes.</summary>
[StructLayout(LayoutKind.Sequential, Pack = 1)]
internal readonly struct PassTuple5 : IPassTuple<PassTuple5>
{
    private readonly uint _low;
    private readonly uint _aLow;
    private readonly byte _aHigh;
    private readonly uint _bLow;
    private readonly byte _bHigh;

    private PassTuple5(uint low, ulong a, ulong b)
    {
        _low = low;
        _aLow = checked((uint)(a & uint.MaxValue));
        _aHigh = checked((byte)(a >> 32));
        _bLow = checked((uint)(b & uint.MaxValue));
        _bHigh = checked((byte)(b >> 32));
    }

    /// <summary>The longest text of this tuple: a 40-bit number, the limit of a container of 5-byte positions.</summary>
    internal static long MaxText => IndexLimits.MaxContainer5;

    public uint Low => _low;

    public ulong A => _aLow | ((ulong)_aHigh << 32);

    public ulong B => _bLow | ((ulong)_bHigh << 32);

    public static PassTuple5 Make(uint low, ulong a, ulong b) => new(low, a, b);
}

/// <summary>
/// The cut of the keys <c>0 .. n</c> into chunks of <c>R</c> consecutive keys: <c>key / R</c>, with the multiplication of <see cref="ChunkDivider"/> where the key fits 32 bits (it runs once per suffix array entry and a 64-bit division costs 25 - 90
/// cycles) and the division where it does not (a text above 2^32 - 1 symbols, which no builder writes).
/// </summary>
internal readonly struct ChunkMap
{
    private readonly long _chunkLength;
    private readonly ChunkDivider _divide;
    private readonly bool _small;

    /// <param name="largestKey">The largest key (the length of the text).</param>
    /// <param name="chunkLength">R, at least 1.</param>
    internal ChunkMap(long largestKey, long chunkLength)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(largestKey);
        ArgumentOutOfRangeException.ThrowIfLessThan(chunkLength, 1);
        _chunkLength = chunkLength;
        _small = largestKey <= uint.MaxValue;
        _divide = new ChunkDivider(chunkLength);
    }

    /// <summary>The chunk of <paramref name="key"/>.</summary>
    internal long ChunkOf(long key) => _small ? _divide.Of(checked((uint)key)) : key / _chunkLength;
}

/// <summary>Small helpers of the structure pass.</summary>
internal static class StructureTuples
{
    /// <summary>The bit of <paramref name="index"/> in a bitmap of 64-bit words: <c>1 &lt;&lt; (index mod 64)</c>.</summary>
    internal static ulong Bit(long index) => 1UL << (int)(index & 63);
}
