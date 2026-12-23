namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// Mersenne Twister MT19937 word generator (Matsumoto and Nishimura 1998, <c>mt19937ar.c</c>): the 624-word state,
/// its recurrence and the tempering, without any policy for turning words into numbers. NumPy, R and Python share this
/// core and differ only in how they seed the state and convert the words; see <see cref="NumPyRandom"/>.
/// </summary>
public sealed class MersenneTwister19937
{
    /// <summary>Number of 32-bit words of state.</summary>
    public const int StateLength = 624;

    private const int M = 397;
    private const uint MatrixA = 0x9908b0df;
    private const uint UpperMask = 0x80000000;
    private const uint LowerMask = 0x7fffffff;
    private readonly uint[] _key;
    private int _position;

    private MersenneTwister19937(uint[] key, int position)
    {
        _key = key;
        _position = position;
    }

    /// <summary>
    /// Seeds with <c>init_genrand(seed)</c> (Knuth's LCG 1812433253). NumPy <c>np.random.seed(int)</c> uses this seeding.
    /// </summary>
    public static MersenneTwister19937 FromSeed(uint seed) => new(InitGenrand(seed), StateLength);

    /// <summary>
    /// Starts from an explicit 624-word state. <paramref name="position"/> is the index of the next word to temper;
    /// at <see cref="StateLength"/> the state is regenerated first.
    /// </summary>
    /// <exception cref="ArgumentException">The state does not have 624 words.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="position"/> is outside [0, 624].</exception>
    public static MersenneTwister19937 FromState(ReadOnlySpan<uint> state, int position = StateLength)
    {
        if (state.Length != StateLength)
        {
            throw new ArgumentException($"The state must have {StateLength} words (got {state.Length}).", nameof(state));
        }

        ArgumentOutOfRangeException.ThrowIfNegative(position);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(position, StateLength);
        return new MersenneTwister19937(state.ToArray(), position);
    }

    /// <summary>The next tempered 32-bit word (<c>genrand_int32</c>).</summary>
    public uint NextUInt32()
    {
        if (_position == StateLength)
        {
            Regenerate();
        }

        uint y = _key[_position++];
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c5680u;
        y ^= (y << 15) & 0xefc60000u;
        y ^= y >> 18;
        return y;
    }

    private static uint[] InitGenrand(uint seed)
    {
        var mt = new uint[StateLength];
        mt[0] = seed;
        for (int i = 1; i < StateLength; i++)
        {
            mt[i] = unchecked((1812433253u * (mt[i - 1] ^ (mt[i - 1] >> 30))) + (uint)i);
        }

        return mt;
    }

    private void Regenerate()
    {
        uint[] mt = _key;
        int i = 0;
        for (; i < StateLength - M; i++)
        {
            mt[i] = mt[i + M] ^ Twist(mt[i], mt[i + 1]);
        }

        for (; i < StateLength - 1; i++)
        {
            mt[i] = mt[i + M - StateLength] ^ Twist(mt[i], mt[i + 1]);
        }

        mt[StateLength - 1] = mt[M - 1] ^ Twist(mt[StateLength - 1], mt[0]);
        _position = 0;
    }

    private static uint Twist(uint upper, uint lower)
    {
        uint y = (upper & UpperMask) | (lower & LowerMask);
        return (y >> 1) ^ ((y & 1u) != 0 ? MatrixA : 0u);
    }
}
