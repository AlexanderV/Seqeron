namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// CPython's <c>random.Random</c> Mersenne Twister (<c>Modules/_randommodule.c</c> and <c>Lib/random.py</c>, 3.13): the integer
/// seeding of <c>random.seed(a)</c> (<c>init_by_array</c> over the 32-bit words of <c>abs(a)</c>), <c>getrandbits(k)</c> for
/// <c>k</c> up to 32 and <c>random.shuffle</c>. It shares the <see cref="MersenneTwister19937"/> word generator with NumPy and R and
/// differs from them in the seeding and in how words become numbers. Example: <c>seed(1)</c> then <c>shuffle(list(range(10)))</c>
/// gives <c>[6, 8, 9, 7, 5, 3, 0, 4, 1, 2]</c>.
/// </summary>
public sealed class PythonRandom
{
    private readonly MersenneTwister19937 _twister;

    /// <summary><c>random.seed(seed)</c> for an integer seed (the sign is dropped, as Python does).</summary>
    public PythonRandom(long seed)
    {
        ulong magnitude = seed < 0 ? (ulong)(-(seed + 1)) + 1UL : (ulong)seed;
        var key = new List<uint> { (uint)(magnitude & 0xffffffffu) };
        if (magnitude >> 32 != 0)
        {
            key.Add((uint)(magnitude >> 32));
        }

        _twister = MersenneTwister19937.FromState(InitByArray(key.ToArray()), MersenneTwister19937.StateLength);
    }

    /// <summary><c>getrandbits(k)</c> for 1 ≤ k ≤ 32: the top <paramref name="bits"/> bits of the next word.</summary>
    public uint GetRandBits(int bits)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(bits, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(bits, 32);
        return _twister.NextUInt32() >> (32 - bits);
    }

    /// <summary><c>_randbelow(n)</c> (<c>_randbelow_with_getrandbits</c>): rejection over <c>n.bit_length()</c> bits; n must fit 32 bits.</summary>
    public uint RandBelow(uint n)
    {
        ArgumentOutOfRangeException.ThrowIfZero(n);
        int bits = 32 - System.Numerics.BitOperations.LeadingZeroCount(n);
        uint r = GetRandBits(bits);
        while (r >= n)
        {
            r = GetRandBits(bits);
        }

        return r;
    }

    /// <summary><c>random.shuffle(x)</c> in place: <c>for i in reversed(range(1, len(x))): j = _randbelow(i + 1); swap</c>.</summary>
    public void Shuffle<T>(IList<T> values)
    {
        ArgumentNullException.ThrowIfNull(values);
        for (int i = values.Count - 1; i >= 1; i--)
        {
            int j = (int)RandBelow((uint)(i + 1));
            (values[i], values[j]) = (values[j], values[i]);
        }
    }

    // mt19937ar.c init_genrand(19650218) followed by init_by_array(key).
    private static uint[] InitByArray(uint[] key)
    {
        const int n = MersenneTwister19937.StateLength;
        var mt = new uint[n];
        mt[0] = 19650218u;
        for (int i = 1; i < n; i++)
        {
            mt[i] = unchecked((1812433253u * (mt[i - 1] ^ (mt[i - 1] >> 30))) + (uint)i);
        }

        int a = 1;
        int b = 0;
        for (int k = Math.Max(n, key.Length); k > 0; k--)
        {
            mt[a] = unchecked((mt[a] ^ ((mt[a - 1] ^ (mt[a - 1] >> 30)) * 1664525u)) + key[b] + (uint)b);
            a++;
            b++;
            if (a >= n)
            {
                mt[0] = mt[n - 1];
                a = 1;
            }

            if (b >= key.Length)
            {
                b = 0;
            }
        }

        for (int k = n - 1; k > 0; k--)
        {
            mt[a] = unchecked((mt[a] ^ ((mt[a - 1] ^ (mt[a - 1] >> 30)) * 1566083941u)) - (uint)a);
            a++;
            if (a >= n)
            {
                mt[0] = mt[n - 1];
                a = 1;
            }
        }

#pragma warning disable S4143 // the C code overwrites word 0 again on purpose (MSB is 1, assuring a non-zero initial state)
        mt[0] = 0x80000000u;
#pragma warning restore S4143
        return mt;
    }
}
