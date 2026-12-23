using System;
using System.Collections.Generic;
using System.Linq;

namespace Seqeron.Genomics.Infrastructure
{
    /// <summary>
    /// Least-squares regression with a natural cubic spline: cubic between the knots, linear beyond the outer ones.
    /// </summary>
    /// <remarks>
    /// Basis of Hastie, Tibshirani &amp; Friedman, "The Elements of Statistical Learning", equations 5.4 and 5.5: with knots
    /// ξ₁ &lt; … &lt; ξ_K, N₁ = 1, N₂ = x and N_{k+2} = d_k − d_{K−1}, d_k(x) = ((x − ξ_k)₊³ − (x − ξ_K)₊³)/(ξ_K − ξ_k). The outer
    /// knots are the smallest and the largest x and the K − 2 inner ones equally spaced quantiles of x, so the fit equals that of
    /// R <c>lm(y ~ ns(x, df = K − 1))</c>.
    /// </remarks>
    public sealed class NaturalCubicSpline
    {
        private readonly double _origin;
        private readonly double _scale;
        private readonly double[] _knots; // on the scale (x − origin)/scale
        private readonly double[] _coefficients;

        private NaturalCubicSpline(double origin, double scale, double[] knots, double[] coefficients) =>
            (_origin, _scale, _knots, _coefficients) = (origin, scale, knots, coefficients);

        /// <summary>Number of coefficients, the constant included.</summary>
        public int DegreesOfFreedom => _coefficients.Length;

        /// <summary>Fits the spline.</summary>
        /// <param name="x">Positions, in any order.</param>
        /// <param name="y">Values.</param>
        /// <param name="degreesOfFreedom">Number of knots, which is also the number of coefficients; at least 1 (a constant).
        /// Fewer are used where x has fewer distinct values, or so many equal ones that knots coincide.</param>
        /// <exception cref="ArgumentException">Lists that are empty or of different lengths, or a value that is not finite.</exception>
        public static NaturalCubicSpline Fit(IReadOnlyList<double> x, IReadOnlyList<double> y, int degreesOfFreedom)
        {
            ArgumentNullException.ThrowIfNull(x);
            ArgumentNullException.ThrowIfNull(y);
            ArgumentOutOfRangeException.ThrowIfNegativeOrZero(degreesOfFreedom);
            if (x.Count == 0 || x.Count != y.Count)
                throw new ArgumentException("x and y must have the same length, at least 1.", nameof(x));
            if (x.Concat(y).Any(v => !double.IsFinite(v)))
                throw new ArgumentException("All values must be finite.", nameof(x));

            double low = x.Min(), range = x.Max() - low;
            int count = Math.Min(degreesOfFreedom, x.Distinct().Count());
            if (count == 1) return new NaturalCubicSpline(low, 1, [0], [y.Average()]);

            double[] scaled = x.Select(v => (v - low) / range).ToArray();
            double[] knots = Enumerable.Range(0, count)
                .Select(k => StatisticsHelper.SampleQuantileType7(scaled, k / (count - 1.0))).Distinct().ToArray();

            double[][] basis = scaled.Select(v => Basis(v, knots)).ToArray();
            var normal = new double[knots.Length, knots.Length];
            var right = new double[knots.Length];
            for (int a = 0; a < knots.Length; a++)
            {
                right[a] = basis.Select((row, i) => row[a] * y[i]).Sum();
                for (int b = 0; b < knots.Length; b++) normal[a, b] = basis.Sum(row => row[a] * row[b]);
            }

            return new NaturalCubicSpline(low, range, knots, StatisticsHelper.SolveSymmetricPositiveDefinite(normal, right));
        }

        /// <summary>Value of the spline at a position inside or outside the range of the data.</summary>
        public double Evaluate(double x) =>
            Basis((x - _origin) / _scale, _knots).Zip(_coefficients, (term, coefficient) => term * coefficient).Sum();

        private static double[] Basis(double x, double[] knots)
        {
            var terms = new double[knots.Length];
            terms[0] = 1;
            if (knots.Length > 1) terms[1] = x;
            for (int k = 2; k < knots.Length; k++) terms[k] = Bend(knots[k - 2]) - Bend(knots[^2]);
            return terms;

            double Bend(double knot) => (Cube(x - knot) - Cube(x - knots[^1])) / (knots[^1] - knot);
            static double Cube(double value) => value > 0 ? value * value * value : 0;
        }
    }
}
