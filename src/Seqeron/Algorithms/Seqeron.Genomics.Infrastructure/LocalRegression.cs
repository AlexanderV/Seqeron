using System;
using System.Collections.Generic;
using System.Linq;

namespace Seqeron.Genomics.Infrastructure
{
    /// <summary>
    /// Local quadratic regression of one variable with the tricube kernel and a nearest-neighbour bandwidth (Cleveland 1979;
    /// Loader 1999, "Local Regression and Likelihood"), as the defaults of the R package locfit.
    /// </summary>
    /// <remarks>
    /// The local fits are made at the vertices of an adaptive grid (Loader, chapter 11): the range of x is halved until no cell is
    /// longer than 0.8 times the smaller bandwidth of its two ends. Between the vertices the curve is the cubic Hermite
    /// interpolation of the fitted values and slopes. Outside the range it continues as the global weighted quadratic fit plus a
    /// linear continuation of the difference between the two. Written from the published descriptions; the grid and the
    /// continuation were confirmed on the output of locfit 1.5-9.8, whose code was not used.
    /// </remarks>
    public sealed class LocalRegression
    {
        private const double CellPerBandwidth = 0.8;

        private readonly Quadratic _global;
        // Local fits to the residuals of the global one, ordered by position; empty when all x are equal.
        private readonly List<Vertex> _vertices = [];

        private LocalRegression(Quadratic global) => _global = global;

        private readonly record struct Vertex(double X, double Value, double Slope, double Bandwidth);

        /// <summary>Fits the curve.</summary>
        /// <param name="x">Positions, in any order.</param>
        /// <param name="y">Values.</param>
        /// <param name="weights">Prior weights of the points, positive.</param>
        /// <param name="span">Fraction of the points inside the bandwidth, in (0, 1].</param>
        /// <returns>The curve, or null when a bandwidth is 0: too few points, or too many of them at one position.</returns>
        /// <exception cref="ArgumentException">Lists that are empty or of different lengths, a value that is not finite, or a
        /// weight that is not positive.</exception>
        public static LocalRegression? Fit(
            IReadOnlyList<double> x, IReadOnlyList<double> y, IReadOnlyList<double> weights, double span = 0.7)
        {
            ArgumentNullException.ThrowIfNull(x);
            ArgumentNullException.ThrowIfNull(y);
            ArgumentNullException.ThrowIfNull(weights);
            if (x.Count == 0 || y.Count != x.Count || weights.Count != x.Count)
                throw new ArgumentException("x, y and the weights must have the same length, at least 1.", nameof(x));
            if (x.Concat(y).Concat(weights).Any(v => !double.IsFinite(v)) || weights.Any(w => w <= 0))
                throw new ArgumentException("All values must be finite and the weights positive.", nameof(x));
            if (!(span > 0 && span <= 1))
                throw new ArgumentOutOfRangeException(nameof(span), span, "The span must be in (0, 1].");

            double low = x.Min(), high = x.Max();
            var global = Quadratic.Fit(x, y, weights, low, high - low);
            var curve = new LocalRegression(global);
            if (low == high) return curve;

            const double Rounding = 1e-9;
            int neighbours = Math.Max(1, (int)(span * x.Count + Rounding));
            double[] residuals = x.Select((position, i) => y[i] - global.Value(position)).ToArray();

            Vertex FitAt(double position)
            {
                double[] distances = x.Select(v => Math.Abs(v - position)).ToArray();
                double bandwidth = distances.Order().ElementAt(neighbours - 1);
                double[] local = distances
                    .Select((d, i) => d < bandwidth ? weights[i] * Math.Pow(1 - Math.Pow(d / bandwidth, 3), 3) : 0).ToArray();
                var fit = Quadratic.Fit(x, residuals, local, position, bandwidth);
                return new Vertex(position, fit.Value(position), fit.Slope(position), bandwidth);
            }

            Vertex first = FitAt(low), last = FitAt(high);
            curve._vertices.Add(first);
            var pending = new Stack<(Vertex From, Vertex To)>([(first, last)]);
            while (pending.TryPop(out var cell))
            {
                double bandwidth = Math.Min(cell.From.Bandwidth, cell.To.Bandwidth);
                if (bandwidth == 0) return null; // the cells at this end would be halved for ever
                double middle = cell.From.X + (cell.To.X - cell.From.X) / 2;
                if (cell.To.X - cell.From.X <= CellPerBandwidth * bandwidth || middle <= cell.From.X || middle >= cell.To.X)
                {
                    curve._vertices.Add(cell.To);
                    continue;
                }

                Vertex centre = FitAt(middle);
                pending.Push((centre, cell.To));
                pending.Push((cell.From, centre));
            }

            return curve;
        }

        /// <summary>Value of the curve at a position inside or outside the range of the data.</summary>
        public double Evaluate(double x)
        {
            if (_vertices.Count == 0) return _global.Value(x);
            Vertex first = _vertices[0], last = _vertices[^1];
            if (x <= first.X) return _global.Value(x) + first.Value + (x - first.X) * first.Slope;
            if (x >= last.X) return _global.Value(x) + last.Value + (x - last.X) * last.Slope;

            int right = _vertices.FindIndex(v => v.X >= x);
            Vertex a = _vertices[right - 1], b = _vertices[right];
            double length = b.X - a.X, t = (x - a.X) / length;
            return _global.Value(x)
                   + (1 + 2 * t) * (1 - t) * (1 - t) * a.Value + t * (1 - t) * (1 - t) * length * a.Slope
                   + t * t * (3 - 2 * t) * b.Value + t * t * (t - 1) * length * b.Slope;
        }

        // c0 + c1·(u − a1) + c2·((u − a2)(u − a1) − b) with u = (x − origin)/scale: a weighted least-squares fit in polynomials that
        // are orthogonal on the points, so that a term the points do not determine can be left out.
        private readonly record struct Quadratic(
            double Origin, double Scale, double C0, double C1, double C2, double A1, double A2, double B)
        {
            public double Value(double x)
            {
                double u = (x - Origin) / Scale;
                return C0 + C1 * (u - A1) + C2 * ((u - A2) * (u - A1) - B);
            }

            public double Slope(double x)
            {
                double u = (x - Origin) / Scale;
                return (C1 + C2 * (2 * u - A1 - A2)) / Scale;
            }

            public static Quadratic Fit(
                IReadOnlyList<double> x, IReadOnlyList<double> y, IReadOnlyList<double> weights, double origin, double scale)
            {
                const double Negligible = 1e-14; // squared length of a term relative to that of the power of u
                if (scale == 0) scale = 1;
                var constant = new Quadratic(origin, scale, 0, 0, 0, 0, 0, 0);
                double total = weights.Sum();
                if (!(total > 0)) return constant;

                double[] u = x.Select(v => (v - origin) / scale).ToArray();
                double Mean(Func<int, double> value)
                {
                    double sum = 0;
                    for (int i = 0; i < u.Length; i++)
                    {
                        if (weights[i] > 0) sum += weights[i] * value(i);
                    }

                    return sum / total;
                }

                double c0 = Mean(i => y[i]), a1 = Mean(i => u[i]);
                constant = constant with { C0 = c0 };
                double linear = Mean(i => (u[i] - a1) * (u[i] - a1));
                if (!(linear > Negligible * Mean(i => u[i] * u[i]))) return constant;

                double c1 = Mean(i => (y[i] - c0) * (u[i] - a1)) / linear;
                double a2 = Mean(i => u[i] * (u[i] - a1) * (u[i] - a1)) / linear;
                double Second(int i) => (u[i] - a2) * (u[i] - a1) - linear;
                var line = constant with { C1 = c1, A1 = a1 };
                double quadratic = Mean(i => Second(i) * Second(i));
                if (!(quadratic > Negligible * Mean(i => Math.Pow(u[i], 4)))) return line;

                double c2 = Mean(i => (y[i] - c0 - c1 * (u[i] - a1)) * Second(i)) / quadratic;
                return line with { C2 = c2, A2 = a2, B = linear };
            }
        }
    }
}
