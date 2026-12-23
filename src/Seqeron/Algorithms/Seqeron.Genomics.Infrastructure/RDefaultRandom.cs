namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// R's default random number generator (R <c>src/main/RNG.c</c>, <c>random.c</c>): Mersenne-Twister seeded as
/// <c>set.seed(seed)</c> does, with the R ≥ 3.6 <c>sample.kind = "Rejection"</c> integer draws. Used by ports of R
/// reference implementations that call <c>set.seed</c> + <c>sample</c> (e.g. BMIQ calibration), so that they pick the
/// same elements as R. E.g. <c>set.seed(42); sample(5, 10, TRUE)</c> = 1 5 1 1 2 4 2 2 1 4.
/// </summary>
public sealed class RDefaultRandom
{
    private const int N = 624;
    private const int M = 397;
    private const uint MatrixA = 0x9908b0df;
    private const uint UpperMask = 0x80000000;
    private const uint LowerMask = 0x7fffffff;
    private const double TwoTo32Inverse = 2.3283064365386963e-10;
    private const double I2To32M1 = 2.328306437080797e-10;
    private readonly uint[] _mt = new uint[N];
    private int _mti;

    /// <summary>R <c>set.seed(seed)</c> with the default generator.</summary>
    /// <param name="seed">The seed.</param>
    public RDefaultRandom(int seed)
    {
        uint s = unchecked((uint)seed);
        for (int j = 0; j < 50; j++)
        {
            s = unchecked((69069u * s) + 1u);
        }

        s = unchecked((69069u * s) + 1u); // dummy[0] (mti), overwritten by FixupSeeds
        for (int j = 0; j < N; j++)
        {
            s = unchecked((69069u * s) + 1u);
            _mt[j] = s;
        }

        _mti = N;
    }

    /// <summary>R <c>unif_rand()</c>: a uniform deviate in (0, 1).</summary>
    public double NextUniform()
    {
        double v = NextWord() * TwoTo32Inverse;
        if (v <= 0.0)
        {
            return 0.5 * I2To32M1;
        }

        return 1.0 - v <= 0.0 ? 1.0 - (0.5 * I2To32M1) : v;
    }

    /// <summary>R <c>norm_rand()</c> with the default kind "Inversion": a standard normal deviate from two uniform ones.</summary>
    public double NextNormal()
    {
        const double Big = 134217728; // 2^27
        double u = Math.Floor(Big * NextUniform()) + NextUniform();
        return StatisticsHelper.NormalQuantile(u / Big);
    }

    /// <summary>R <c>R_unif_index(n)</c> (rejection sampling): an index in [0, n); 0 when n ≤ 0.</summary>
    /// <param name="n">Exclusive upper bound.</param>
    public int NextIndex(int n)
    {
        if (n <= 0)
        {
            return 0;
        }

        int bits = (int)Math.Ceiling(Math.Log2(n));
        long candidate;
        do
        {
            long v = 0;
            for (int k = 0; k <= bits; k += 16)
            {
                int chunk = (int)Math.Floor(NextUniform() * 65536);
                v = (65536 * v) + chunk;
            }

            candidate = v & ((1L << bits) - 1);
        }
        while (n <= candidate);

        return (int)candidate;
    }

    /// <summary>
    /// R <c>sample.int(n, k)</c> without replacement, equal probabilities, n ≤ 1e7 (<c>do_sample</c>): x = 0..n−1; k times
    /// <c>j = R_unif_index(n); y[i] = x[j]; x[j] = x[--n]</c>.
    /// </summary>
    /// <param name="n">Population size.</param>
    /// <param name="k">Number of draws, 0 ≤ k ≤ n.</param>
    /// <returns>0-based indices in draw order.</returns>
    /// <exception cref="ArgumentOutOfRangeException">n is negative or k is outside [0, n].</exception>
    public int[] SampleWithoutReplacement(int n, int k)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(n);
        ArgumentOutOfRangeException.ThrowIfNegative(k);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(k, n);

        var x = new int[n];
        for (int i = 0; i < n; i++)
        {
            x[i] = i;
        }

        var y = new int[k];
        for (int i = 0; i < k; i++)
        {
            int j = NextIndex(n);
            y[i] = x[j];
            x[j] = x[--n];
        }

        return y;
    }

    // MT_genrand (Matsumoto & Nishimura 1998), as in R RNG.c.
    private uint NextWord()
    {
        uint y;
        if (_mti >= N)
        {
            int kk;
            for (kk = 0; kk < N - M; kk++)
            {
                y = (_mt[kk] & UpperMask) | (_mt[kk + 1] & LowerMask);
                _mt[kk] = _mt[kk + M] ^ (y >> 1) ^ ((y & 1u) != 0 ? MatrixA : 0u);
            }

            for (; kk < N - 1; kk++)
            {
                y = (_mt[kk] & UpperMask) | (_mt[kk + 1] & LowerMask);
                _mt[kk] = _mt[kk + (M - N)] ^ (y >> 1) ^ ((y & 1u) != 0 ? MatrixA : 0u);
            }

            y = (_mt[N - 1] & UpperMask) | (_mt[0] & LowerMask);
            _mt[N - 1] = _mt[M - 1] ^ (y >> 1) ^ ((y & 1u) != 0 ? MatrixA : 0u);
            _mti = 0;
        }

        y = _mt[_mti++];
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c5680;
        y ^= (y << 15) & 0xefc60000;
        y ^= y >> 18;
        return y;
    }
}
