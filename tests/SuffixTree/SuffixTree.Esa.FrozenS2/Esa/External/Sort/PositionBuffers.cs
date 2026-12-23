using System.Collections.Concurrent;
using System.Numerics;

namespace SuffixTree.Esa.External;

/// <summary>
/// The arrays that the position writers of one sort (PH2 / PH3) rent: the write buffer of every child of a partition step (up to 64 of them, 64 KB each, per worker) and the chunk that a scan reads. Work package S2.14b: they came from
/// <c>ArrayPool&lt;uint&gt;.Shared</c>, which keeps 32 arrays of a size per core at most; a partition step of four workers has 4 x 45 children above 10^9 symbols (4 x 64 above 3 x 10^9), the surplus arrays that the writers gave back were dropped to the
/// garbage, and the runtime's generation 0 budget of this machine class (250 MB) kept them in resident pages: PH3 allocated 9 MB at 10^9 symbols and 62 MB at 1.5 x 10^9, the peak of RssAnon of the whole build moved from PH4 to PH3 (181 MB against 167), and
/// the garbage grows with the number of partition steps. A pool of the sort holds every array that it ever made until the sort ends: the arrays made are those that were in use at one time (the number of workers times the fan-out, whatever n), each
/// is used again by the next step and the next worker, and <see cref="Clear"/> gives them up. Lengths are the powers of two from <see cref="MinLength"/> (the lengths of <c>ArrayPool</c>, which the writers' growth steps were written for); a request above
/// <see cref="MaxPooledLength"/> is made exactly and not kept.
/// </summary>
internal sealed class PositionBuffers
{
    /// <summary>The shortest array that is made (16 positions).</summary>
    internal const int MinLength = 16;

    /// <summary>The longest array that is kept (4 Mi positions, 16 MB): a write buffer is 16 K positions at the default.</summary>
    internal const int MaxPooledLength = 1 << 22;

    private readonly ConcurrentStack<uint[]>[] _free = Make();
    private long _created;
    private long _rented;
    private long _outstanding;
    private long _peakOutstanding;

    private static ConcurrentStack<uint[]>[] Make()
    {
        var stacks = new ConcurrentStack<uint[]>[BitOperations.Log2(MaxPooledLength) - BitOperations.Log2(MinLength) + 1];
        for (int i = 0; i < stacks.Length; i++) stacks[i] = new ConcurrentStack<uint[]>();
        return stacks;
    }

    /// <summary>Arrays that were made (not taken from the pool): at most the number that were in use at one time, for every size.</summary>
    internal long Created => Interlocked.Read(ref _created);

    /// <summary>Calls of <see cref="Rent"/>.</summary>
    internal long Rented => Interlocked.Read(ref _rented);

    /// <summary>Arrays rented and not yet returned.</summary>
    internal long Outstanding => Interlocked.Read(ref _outstanding);

    /// <summary>The largest <see cref="Outstanding"/> that was ever reached.</summary>
    internal long PeakOutstanding => Interlocked.Read(ref _peakOutstanding);

    /// <summary>Arrays that the pool holds now.</summary>
    internal long Retained => _free.Sum(s => (long)s.Count);

    /// <summary>An array of at least <paramref name="minimumLength"/> positions: the next power of two, at least <see cref="MinLength"/>, taken from the pool when it holds one; above <see cref="MaxPooledLength"/> exactly the length asked for. Its content is undefined.</summary>
    internal uint[] Rent(int minimumLength)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(minimumLength);
        Interlocked.Increment(ref _rented);
        uint[]? array = null;
        int length = minimumLength;
        if (minimumLength <= MaxPooledLength)
        {
            length = (int)BitOperations.RoundUpToPowerOf2((uint)Math.Max(minimumLength, MinLength));
            _free[Index(length)].TryPop(out array);
        }
        if (array is null)
        {
            array = new uint[length];
            Interlocked.Increment(ref _created);
        }
        long now = Interlocked.Increment(ref _outstanding);
        Atomic.RaiseTo(ref _peakOutstanding, now);
        return array;
    }

    /// <summary>Gives an array back (it must not be used afterwards); an array of a length that the pool does not keep is dropped.</summary>
    internal void Return(uint[] array)
    {
        ArgumentNullException.ThrowIfNull(array);
        Interlocked.Decrement(ref _outstanding);
        int length = array.Length;
        if (length < MinLength || length > MaxPooledLength || !BitOperations.IsPow2(length)) return;
        _free[Index(length)].Push(array);
    }

    /// <summary>Gives up every array that the pool holds (the end of the sort).</summary>
    internal void Clear()
    {
        foreach (ConcurrentStack<uint[]> s in _free) s.Clear();
    }

    private static int Index(int length) => BitOperations.Log2((uint)length) - BitOperations.Log2(MinLength);
}
