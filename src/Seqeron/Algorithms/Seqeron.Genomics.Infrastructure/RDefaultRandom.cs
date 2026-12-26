namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// R's default random number generator (R <c>src/main/RNG.c</c>, <c>random.c</c>): Mersenne-Twister seeded as
/// <c>set.seed(seed)</c> does (LCG seeding; the twist and tempering are the shared <see cref="MersenneTwister19937"/>), with the R ≥ 3.6 <c>sample.kind = "Rejection"</c> integer draws. Used by ports of R
/// reference implementations that call <c>set.seed</c> + <c>sample</c> (e.g. BMIQ calibration), so that they pick the
/// same elements as R. E.g. <c>set.seed(42); sample(5, 10, TRUE)</c> = 1 5 1 1 2 4 2 2 1 4.
/// </summary>
public sealed class RDefaultRandom
{
    private const int N = MersenneTwister19937.StateLength;
    private const double TwoTo32Inverse = 2.3283064365386963e-10;
    private const double I2To32M1 = 2.328306437080797e-10;
    private readonly MersenneTwister19937 _twister;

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
        var state = new uint[N];
        for (int j = 0; j < N; j++)
        {
            s = unchecked((69069u * s) + 1u);
            state[j] = s;
        }

        // FixupSeeds sets dummy[0] = 624, so the first draw regenerates the state (position N).
        _twister = MersenneTwister19937.FromState(state, N);
    }

    /// <summary>R <c>unif_rand()</c>: a uniform deviate in (0, 1).</summary>
    public double NextUniform()
    {
        double v = _twister.NextUInt32() * TwoTo32Inverse;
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
}
