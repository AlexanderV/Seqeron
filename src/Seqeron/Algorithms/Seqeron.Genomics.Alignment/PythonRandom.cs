using System.Numerics;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The generator behind Python's <c>random</c> module (CPython 3.13, <c>Modules/_randommodule.c</c> and <c>Lib/random.py</c>): the 32-bit Mersenne Twister MT19937 seeded by <c>random.seed(int)</c> (<c>init_by_array</c> over the
/// 32-bit words of the absolute value), <c>getrandbits</c>, <c>randrange</c> and <c>randint</c> with the rejection loop of <c>_randbelow_with_getrandbits</c>. <c>Bio.Nexus.Nexus.bootstrap</c> draws from the global
/// generator, so a call that is to give the same matrix as Biopython needs the same state (B09 WP108, F401, R15-7a).
/// </summary>
public sealed class PythonRandom
{
    private const int N = 624;
    private const int M = 397;
    private readonly uint[] _state = new uint[N];
    private int _index = N + 1;

    /// <summary>A generator in the state of <c>random.seed(seed)</c> for an integer seed.</summary>
    /// <param name="seed">The seed (the sign is ignored, as in Python).</param>
    public PythonRandom(BigInteger seed) => Seed(seed);

    /// <summary><c>random.seed(seed)</c> for an integer.</summary>
    /// <param name="seed">The seed.</param>
    public void Seed(BigInteger seed)
    {
        var magnitude = BigInteger.Abs(seed);
        var key = new List<uint>();
        if (magnitude.IsZero)
        {
            key.Add(0);
        }
        else
        {
            while (!magnitude.IsZero)
            {
                key.Add((uint)(magnitude & uint.MaxValue));
                magnitude >>= 32;
            }
        }

        InitByArray(key);
    }

    private void InitGenrand(uint s)
    {
        _state[0] = s;
        for (int i = 1; i < N; i++)
            _state[i] = unchecked((1812433253u * (_state[i - 1] ^ (_state[i - 1] >> 30))) + (uint)i);
        _index = N;
    }

    private void InitByArray(List<uint> key)
    {
        InitGenrand(19650218u);
        int i = 1, j = 0;
        for (int k = Math.Max(N, key.Count); k > 0; k--)
        {
            _state[i] = unchecked((_state[i] ^ ((_state[i - 1] ^ (_state[i - 1] >> 30)) * 1664525u)) + key[j] + (uint)j);
            i++;
            j++;
            if (i >= N)
            {
                _state[0] = _state[N - 1];
                i = 1;
            }

            if (j >= key.Count)
                j = 0;
        }

        for (int k = N - 1; k > 0; k--)
        {
            _state[i] = unchecked((_state[i] ^ ((_state[i - 1] ^ (_state[i - 1] >> 30)) * 1566083941u)) - (uint)i);
            i++;
            if (i >= N)
            {
                _state[0] = _state[N - 1];
                i = 1;
            }
        }

        _state[0] = 0x80000000u;
    }

    private uint NextUInt32()
    {
        if (_index >= N)
        {
            for (int kk = 0; kk < N; kk++)
            {
                uint y = (_state[kk] & 0x80000000u) | (_state[(kk + 1) % N] & 0x7fffffffu);
                _state[kk] = _state[(kk + M) % N] ^ (y >> 1) ^ ((y & 1u) != 0 ? 0x9908b0dfu : 0u);
            }

            _index = 0;
        }

        uint x = _state[_index++];
        x ^= x >> 11;
        x ^= (x << 7) & 0x9d2c5680u;
        x ^= (x << 15) & 0xefc60000u;
        x ^= x >> 18;
        return x;
    }

    /// <summary><c>random.getrandbits(k)</c>: a non-negative integer of at most <paramref name="k"/> bits (the 32-bit words fill the result from the least significant end).</summary>
    /// <param name="k">The number of bits (0 gives 0).</param>
    /// <returns>The integer.</returns>
    public BigInteger GetRandBits(int k)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(k);
        if (k <= 32)
            return k == 0 ? BigInteger.Zero : NextUInt32() >> (32 - k);
        BigInteger result = BigInteger.Zero;
        for (int shift = 0; k > 0; k -= 32, shift += 32)
        {
            uint r = NextUInt32();
            if (k < 32)
                r >>= 32 - k;
            result |= (BigInteger)r << shift;
        }

        return result;
    }

    private BigInteger RandBelow(BigInteger n)
    {
        if (n.IsZero)
            return BigInteger.Zero;
        int k = (int)n.GetBitLength();
        var r = GetRandBits(k);
        while (r >= n)
            r = GetRandBits(k);
        return r;
    }

    /// <summary><c>random.randrange(start, stop)</c>.</summary>
    /// <param name="start">The first value.</param>
    /// <param name="stop">The end (exclusive).</param>
    /// <returns>A value of <c>[start, stop)</c>.</returns>
    /// <exception cref="ArgumentException"><c>ValueError</c>: the range is empty.</exception>
    public BigInteger RandRange(BigInteger start, BigInteger stop)
    {
        var width = stop - start;
        if (width.Sign <= 0)
            throw new ArgumentException($"empty range in randrange({start}, {stop})");
        return start + RandBelow(width);
    }

    /// <summary><c>random.randint(a, b)</c>.</summary>
    /// <param name="a">The lowest value.</param>
    /// <param name="b">The highest value (inclusive).</param>
    /// <returns>A value of <c>[a, b]</c>.</returns>
    public BigInteger RandInt(BigInteger a, BigInteger b) => RandRange(a, b + 1);
}
