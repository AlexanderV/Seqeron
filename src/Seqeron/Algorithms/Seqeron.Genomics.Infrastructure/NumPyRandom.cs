namespace Seqeron.Genomics.Infrastructure;

/// <summary>Random stream of a seeded sampler. The NumPy streams give the numbers NumPy gives for the same seed.</summary>
public enum RandomStream
{
    /// <summary><see cref="System.Random"/> with the given seed.</summary>
    DotNet = 0,

    /// <summary><c>np.random.default_rng(seed)</c>, i.e. <c>Generator(PCG64(seed))</c>.</summary>
    NumPyPcg64 = 1,

    /// <summary><c>np.random.Generator(np.random.PCG64DXSM(seed))</c>; SigProfilerExtractor uses this generator.</summary>
    NumPyPcg64Dxsm = 2,

    /// <summary><c>np.random.RandomState(seed)</c> / <c>np.random.seed(seed)</c> (MT19937, legacy samplers); MSA uses it.</summary>
    NumPyRandomState = 3,
}

/// <summary>
/// A seeded NumPy random number source: <c>np.random.Generator</c> over PCG64 or PCG64DXSM, or the legacy
/// <c>np.random.RandomState</c> over MT19937. Methods draw from one stream in call order, as in NumPy (checked against
/// NumPy 2.5.3). Example: <c>default_rng(42).random()</c> = 0.7739560485559633.
/// </summary>
public sealed class NumPyRandom
{
    private readonly NumPyBitGenerator _bits;
    private readonly bool _legacy;
    private readonly Func<double> _uniform;

    private NumPyRandom(NumPyBitGenerator bits, bool legacy)
    {
        _bits = bits;
        _legacy = legacy;
        _uniform = bits.NextDouble;
    }

    /// <summary><c>np.random.Generator(bits)</c>.</summary>
    public static NumPyRandom Generator(NumPyBitGenerator bits)
    {
        ArgumentNullException.ThrowIfNull(bits);
        return new NumPyRandom(bits, legacy: false);
    }

    /// <summary><c>np.random.RandomState(seed)</c>, the state <c>np.random.seed(seed)</c> sets.</summary>
    public static NumPyRandom RandomState(uint seed) => new(new NumPyMt19937(seed), legacy: true);

    /// <summary><c>np.random.RandomState(MT19937(seed))</c>.</summary>
    public static NumPyRandom RandomState(NumPySeedSequence seed) => new(new NumPyMt19937(seed), legacy: true);

    /// <summary>The NumPy source <paramref name="stream"/> names, seeded with <paramref name="seed"/>.</summary>
    /// <exception cref="ArgumentOutOfRangeException">
    /// The seed is negative (NumPy rejects it) or <paramref name="stream"/> is not a NumPy stream.
    /// </exception>
    public static NumPyRandom Create(RandomStream stream, int seed)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(seed);
        return stream == RandomStream.NumPyRandomState ? RandomState((uint)seed) : Create(stream, new NumPySeedSequence(seed));
    }

    /// <summary>The NumPy source <paramref name="stream"/> names, seeded from a seed sequence.</summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="stream"/> is not a NumPy stream.</exception>
    public static NumPyRandom Create(RandomStream stream, NumPySeedSequence seed) => stream switch
    {
        RandomStream.NumPyPcg64 => Generator(new NumPyPcg64(seed)),
        RandomStream.NumPyPcg64Dxsm => Generator(new NumPyPcg64(seed, dxsm: true)),
        RandomStream.NumPyRandomState => RandomState(seed),
        _ => throw new ArgumentOutOfRangeException(nameof(stream), stream, "Not a NumPy random stream."),
    };

    /// <summary><c>random()</c> / <c>random_sample()</c>: a uniform double in [0, 1).</summary>
    public double NextDouble() => _bits.NextDouble();

    /// <summary>
    /// <c>RandomState.shuffle(x)</c> of a one-dimensional array, in place: Fisher–Yates from the end, each swap partner drawn by
    /// <c>random_interval(i)</c> (32-bit words masked to the next power of two minus one, rejected while above <c>i</c>).
    /// Only the legacy <c>RandomState</c> sources shuffle this way.
    /// </summary>
    /// <exception cref="NotSupportedException">The source is a <c>Generator</c> (its shuffle uses another bounded-integer routine).</exception>
    public void Shuffle<T>(T[] values)
    {
        ArgumentNullException.ThrowIfNull(values);
        if (!_legacy)
        {
            throw new NotSupportedException("Shuffle follows RandomState.shuffle; create the source with RandomState().");
        }

        for (int i = values.Length - 1; i >= 1; i--)
        {
            uint mask = (uint)i;
            mask |= mask >> 1;
            mask |= mask >> 2;
            mask |= mask >> 4;
            mask |= mask >> 8;
            mask |= mask >> 16;
            uint j;
            do
            {
                j = _bits.NextUInt32() & mask;
            }
            while (j > (uint)i);

            if (j != i)
            {
                (values[i], values[j]) = (values[j], values[i]);
            }
        }
    }

    /// <summary><c>binomial(n, p)</c>.</summary>
    public long Binomial(long n, double p) => NumPyDistributions.Binomial(n, p, _uniform, _legacy);

    /// <summary><c>poisson(lam)</c>.</summary>
    public long Poisson(double lambda) => NumPyDistributions.Poisson(lambda, _uniform);

    /// <summary><c>multinomial(n, pvals)</c>.</summary>
    public long[] Multinomial(long n, IReadOnlyList<double> probabilities)
    {
        ArgumentNullException.ThrowIfNull(probabilities);
        var counts = new long[probabilities.Count];
        NumPyDistributions.Multinomial(n, probabilities as double[] ?? probabilities.ToArray(), counts, _uniform, _legacy);
        return counts;
    }

    /// <summary>
    /// <c>choice(len(p), p=p)</c>: an index drawn with the given probabilities, by a search of one uniform in their
    /// normalised cumulative sum.
    /// </summary>
    /// <exception cref="ArgumentException">No probabilities, a negative or NaN one, or a sum that is not 1.</exception>
    public int Choice(IReadOnlyList<double> probabilities)
    {
        ArgumentNullException.ThrowIfNull(probabilities);
        var cumulative = new double[probabilities.Count];
        double sum = 0.0;
        for (int i = 0; i < cumulative.Length; i++)
        {
            if (!(probabilities[i] >= 0.0))
            {
                throw new ArgumentException("Probabilities must be non-negative.", nameof(probabilities));
            }

            sum += probabilities[i];
            cumulative[i] = sum;
        }

        if (!(Math.Abs(sum - 1.0) <= 1.4901161193847656e-08)) // sqrt(eps), as NumPy
        {
            throw new ArgumentException("Probabilities must sum to 1.", nameof(probabilities));
        }

        double target = NextDouble();
        int index = 0;
        while (cumulative[index] / sum <= target)
        {
            index++;
        }

        return index;
    }
}
