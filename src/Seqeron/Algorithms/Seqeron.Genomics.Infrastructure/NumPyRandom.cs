using System.Numerics;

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
    /// <c>shuffle(x)</c> of a one-dimensional array, in place: Fisher–Yates from the end, each swap partner drawn by
    /// <c>random_interval(i)</c> (32-bit words masked to the next power of two minus one,
    /// rejected while above <c>i</c>). <c>RandomState.shuffle</c> and <c>Generator.shuffle</c> of NumPy 2.5.3 both do this
    /// (checked against <c>default_rng(seed).shuffle</c> for PCG64 and <c>RandomState(seed).shuffle</c> for MT19937).
    /// </summary>
    public void Shuffle<T>(T[] values)
    {
        ArgumentNullException.ThrowIfNull(values);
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

    /// <summary>
    /// <c>RandomState.standard_gamma(shape)</c> (<c>legacy_standard_gamma</c>: Marsaglia–Tsang for shape above 1, the
    /// Ahrens–Dieter style rejection loop below 1, exponential at 1, with the polar normal of <c>legacy_gauss</c>).
    /// </summary>
    /// <exception cref="NotSupportedException">The source is a <c>Generator</c> (it draws gammas another way).</exception>
    public double StandardGamma(double shape)
    {
        RequireLegacy();
        if (shape == 1.0)
        {
            return LegacyStandardExponential();
        }

        if (shape == 0.0)
        {
            return 0.0;
        }

        if (shape < 1.0)
        {
            while (true)
            {
                double u = NextDouble();
                double v = LegacyStandardExponential();
                if (u <= 1.0 - shape)
                {
                    double x = Math.Pow(u, 1.0 / shape);
                    if (x <= v)
                    {
                        return x;
                    }
                }
                else
                {
                    double y = -Math.Log((1.0 - u) / shape);
                    double x = Math.Pow(1.0 - shape + (shape * y), 1.0 / shape);
                    if (x <= v + y)
                    {
                        return x;
                    }
                }
            }
        }

        double b = shape - (1.0 / 3.0);
        double c = 1.0 / Math.Sqrt(9.0 * b);
        while (true)
        {
            double x;
            double v;
            do
            {
                x = LegacyGauss();
                v = 1.0 + (c * x);
            }
            while (v <= 0.0);

            v = v * v * v;
            double u = NextDouble();
            if (u < 1.0 - (0.0331 * (x * x) * (x * x)))
            {
                return b * v;
            }

            if (Math.Log(u) < (0.5 * x * x) + (b * (1.0 - v + Math.Log(v))))
            {
                return b * v;
            }
        }
    }

    /// <summary><c>RandomState.gamma(shape, scale)</c>.</summary>
    public double Gamma(double shape, double scale) => scale * StandardGamma(shape);

    /// <summary>
    /// <c>RandomState.dirichlet(alpha)</c>: one gamma draw per component in order, normalised by the reciprocal of their
    /// sum (<c>val * (1 / acc)</c>), as the legacy sampler does.
    /// </summary>
    /// <exception cref="ArgumentException">An alpha is not positive.</exception>
    /// <exception cref="NotSupportedException">The source is a <c>Generator</c>.</exception>
    public double[] Dirichlet(IReadOnlyList<double> alpha)
    {
        ArgumentNullException.ThrowIfNull(alpha);
        RequireLegacy();
        var values = new double[alpha.Count];
        double accumulated = 0.0;
        for (int j = 0; j < values.Length; j++)
        {
            if (!(alpha[j] > 0.0))
            {
                throw new ArgumentException("alpha must be positive.", nameof(alpha));
            }

            values[j] = StandardGamma(alpha[j]);
            accumulated += values[j];
        }

        double reciprocal = 1.0 / accumulated;
        for (int j = 0; j < values.Length; j++)
        {
            values[j] *= reciprocal;
        }

        return values;
    }

    private double? _cachedGauss;

    private void RequireLegacy()
    {
        if (!_legacy)
        {
            throw new NotSupportedException("The legacy gamma sampler belongs to RandomState; create the source with RandomState().");
        }
    }

    private double LegacyStandardExponential() => -Math.Log(1.0 - NextDouble());

    private double LegacyGauss()
    {
        if (_cachedGauss is { } cached)
        {
            _cachedGauss = null;
            return cached;
        }

        double x1;
        double x2;
        double r2;
        do
        {
            x1 = (2.0 * NextDouble()) - 1.0;
            x2 = (2.0 * NextDouble()) - 1.0;
            r2 = (x1 * x1) + (x2 * x2);
        }
        while (r2 >= 1.0 || r2 == 0.0);

        double f = Math.Sqrt(-2.0 * Math.Log(r2) / r2);
        _cachedGauss = f * x1;
        return f * x2;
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
    /// <c>Generator.integers(0, high)</c> / <c>RandomState.randint(0, high)</c> with 64-bit integers: a uniform integer in
    /// [0, <paramref name="high"/>). <c>Generator</c> multiplies and rejects (Lemire 2019), <c>RandomState</c> masks and
    /// rejects; both take 32-bit words while <c>high</c> ≤ 2³² and nothing at all for <c>high</c> = 1.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="high"/> is below 1.</exception>
    public long NextInteger(long high)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(high, 1);
        ulong range = (ulong)high - 1; // inclusive
        if (range == 0)
        {
            return 0;
        }

        if (range == uint.MaxValue)
        {
            return _bits.NextUInt32();
        }

        return (long)(_legacy ? BoundedByMask(range) : BoundedByMultiplication(range));
    }

    /// <summary><c>choice(n, size=count)</c>: <paramref name="count"/> indices below n, drawn uniformly with replacement.</summary>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="n"/> is below 1 or <paramref name="count"/> is negative.
    /// </exception>
    public int[] Choice(int n, int count)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(n, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(count);
        var indices = new int[count];
        for (int i = 0; i < count; i++)
        {
            indices[i] = (int)NextInteger(n);
        }

        return indices;
    }

    // buffered_bounded_masked_uint32 / bounded_masked_uint64.
    private ulong BoundedByMask(ulong range)
    {
        ulong mask = ulong.MaxValue >> BitOperations.LeadingZeroCount(range);
        ulong value;
        do
        {
            value = (range <= uint.MaxValue ? _bits.NextUInt32() : _bits.NextUInt64()) & mask;
        }
        while (value > range);

        return value;
    }

    // buffered_bounded_lemire_uint32 / bounded_lemire_uint64: the high word of draw × size, unless the low word is
    // among the first 2^w mod size values, which would favour some results.
    private ulong BoundedByMultiplication(ulong range)
    {
        ulong size = range + 1;
        if (range < uint.MaxValue)
        {
            uint size32 = (uint)size;
            uint threshold32 = unchecked(0u - size32) % size32;
            ulong product32;
            do
            {
                product32 = _bits.NextUInt32() * size;
            }
            while ((uint)product32 < threshold32);

            return product32 >> 32;
        }

        ulong threshold = unchecked(0ul - size) % size;
        ulong low;
        ulong high;
        do
        {
            high = Math.BigMul(_bits.NextUInt64(), size, out low);
        }
        while (low < threshold);

        return high;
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
