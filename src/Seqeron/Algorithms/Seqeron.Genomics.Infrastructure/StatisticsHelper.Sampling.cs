namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    /// <summary>A standard normal deviate (Box &amp; Muller 1958) drawn from <paramref name="random"/>.</summary>
    /// <exception cref="ArgumentNullException"><paramref name="random"/> is null.</exception>
    public static double NextStandardNormal(Random random)
    {
        ArgumentNullException.ThrowIfNull(random);
        double u = 1.0 - random.NextDouble(); // (0, 1]
        return Math.Sqrt(-2.0 * Math.Log(u)) * Math.Cos(2.0 * Math.PI * random.NextDouble());
    }

    /// <summary>
    /// A Gamma(<paramref name="shape"/>, 1) deviate by the squeeze method of Marsaglia &amp; Tsang (2000, ACM Trans.
    /// Math. Softw. 26:363); for shape &lt; 1, Gamma(shape + 1)·U^(1/shape) (their §8).
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="random"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The shape is not finite and positive.</exception>
    public static double NextGamma(Random random, double shape)
    {
        ArgumentNullException.ThrowIfNull(random);
        if (!(shape > 0) || !double.IsFinite(shape))
            throw new ArgumentOutOfRangeException(nameof(shape), shape, "The shape must be finite and positive.");
        if (shape < 1)
            return NextGamma(random, shape + 1) * Math.Pow(1.0 - random.NextDouble(), 1.0 / shape);

        double d = shape - 1.0 / 3.0, c = 1.0 / Math.Sqrt(9.0 * d);
        while (true)
        {
            double x = NextStandardNormal(random);
            double v = 1.0 + c * x;
            if (v <= 0)
                continue;
            v = v * v * v;
            double u = 1.0 - random.NextDouble();
            if (u < 1.0 - 0.0331 * x * x * x * x || Math.Log(u) < 0.5 * x * x + d * (1.0 - v + Math.Log(v)))
                return d * v;
        }
    }
}
