namespace Seqeron.Genomics.Infrastructure;

/// <summary>How <see cref="StatisticsHelper.SavitzkyGolayFilter"/> treats the points whose window does not fit in the series.</summary>
public enum SavitzkyGolayEdgeMode
{
    /// <summary>
    /// <c>scipy.signal.savgol_filter(mode='interp')</c>: the first and last <c>half</c> points are evaluated from one polynomial
    /// fitted to the first / last full window. Needs a symmetric window and a series at least one window long.
    /// </summary>
    Interp,

    /// <summary>
    /// TISEAN 2.1 <c>sav_gol</c>: the first <c>before</c> and last <c>after</c> points are copied unchanged for
    /// <c>derivative = 0</c> and set to 0 for <c>derivative &gt; 0</c>.
    /// </summary>
    CopyEnds,
}

public static partial class StatisticsHelper
{
    /// <summary>
    /// Weights of the Savitzky–Golay least-squares polynomial fit (Savitzky &amp; Golay 1964, <i>Anal. Chem.</i> 36:1627): the
    /// polynomial of degree <paramref name="order"/> fitted by least squares to the points at offsets −<paramref name="before"/> …
    /// +<paramref name="after"/> (unit spacing); the result gives the <paramref name="derivative"/>-th derivative of that
    /// polynomial at offset <paramref name="position"/> as a linear combination of the window values (index 0 = offset
    /// −<paramref name="before"/>). With <c>position = 0</c> these are the <c>scipy.signal.savgol_coeffs</c> weights reversed
    /// (convolution order) for a symmetric window. Solved from the normal equations with <see cref="SolveLinearSystem"/>.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A bound or the order is negative, or the window has no more than <paramref name="order"/> points.</exception>
    public static double[] SavitzkyGolayWeights(int before, int after, int order, int derivative = 0, double position = 0)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(before);
        ArgumentOutOfRangeException.ThrowIfNegative(after);
        ArgumentOutOfRangeException.ThrowIfNegative(order);
        ArgumentOutOfRangeException.ThrowIfNegative(derivative);
        int width = before + after + 1;
        if (width <= order)
            throw new ArgumentOutOfRangeException(nameof(order), order, "The polynomial order must be smaller than the window width (underdetermined fit).");
        var weights = new double[width];
        if (derivative > order)
            return weights; // the derivative of a polynomial of lower degree vanishes (scipy returns zeros)

        // Fit in the scaled variable v = u / scale (|v| ≤ 1) for a well-conditioned normal matrix; p(u) = Σ b_p v^p.
        double scale = Math.Max(1, Math.Max(before, after));
        int terms = order + 1;
        var normal = new double[terms, terms];
        for (int i = 0; i < terms; i++)
            for (int j = 0; j < terms; j++)
            {
                double sum = 0;
                for (int k = -before; k <= after; k++)
                    sum += Math.Pow(k / scale, i + j);
                normal[i, j] = sum;
            }

        // d-th derivative at u*: Σ_{p≥d} b_p · p!/(p−d)! · v*^(p−d) / scale^d  =  c · b with b = N⁻¹ Vᵀ y, N symmetric,
        // so the weights are w_k = (N⁻¹ c) · (1, v_k, v_k², …).
        double vStar = position / scale;
        var c = new double[terms];
        for (int p = derivative; p < terms; p++)
        {
            double falling = 1;
            for (int m = 0; m < derivative; m++) falling *= p - m;
            c[p] = falling * Math.Pow(vStar, p - derivative) / Math.Pow(scale, derivative);
        }

        double[] y = SolveLinearSystem(normal, c);
        for (int j = 0; j < width; j++)
        {
            double v = (j - before) / scale;
            double sum = 0;
            for (int p = 0; p < terms; p++)
                sum += y[p] * Math.Pow(v, p);
            weights[j] = sum;
        }
        return weights;
    }

    /// <summary>
    /// Savitzky–Golay filter (smoothing for <paramref name="derivative"/> = 0, derivative of the local polynomial otherwise,
    /// unit spacing) over the window [i − <paramref name="before"/>, i + <paramref name="after"/>]; <paramref name="mode"/> decides
    /// the points whose window does not fit. <see cref="SavitzkyGolayEdgeMode.Interp"/> = <c>scipy.signal.savgol_filter</c>
    /// default (<c>before = after = window / 2</c>); <see cref="SavitzkyGolayEdgeMode.CopyEnds"/> = TISEAN <c>sav_gol</c>.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="x"/> is null.</exception>
    /// <exception cref="ArgumentException">Interp mode with an asymmetric window, or a series shorter than the window.</exception>
    public static double[] SavitzkyGolayFilter(double[] x, int before, int after, int order, int derivative = 0,
        SavitzkyGolayEdgeMode mode = SavitzkyGolayEdgeMode.Interp)
    {
        ArgumentNullException.ThrowIfNull(x);
        double[] centre = SavitzkyGolayWeights(before, after, order, derivative);
        int n = x.Length;
        int width = before + after + 1;
        var y = new double[n];

        if (mode == SavitzkyGolayEdgeMode.Interp)
        {
            if (before != after)
                throw new ArgumentException("Interp mode needs a symmetric window (before = after).", nameof(after));
            if (n < width)
                throw new ArgumentException(
                    $"The series has {n} points, fewer than the window of {width} (scipy: 'window_length must be less than or equal to the size of x').", nameof(x));
            for (int i = before; i < n - after; i++)
                y[i] = Dot(centre, x, i - before);
            for (int i = 0; i < before; i++)
            {
                y[i] = Dot(SavitzkyGolayWeights(before, after, order, derivative, i - before), x, 0);
                y[n - 1 - i] = Dot(SavitzkyGolayWeights(before, after, order, derivative, after - i), x, n - width);
            }
            return y;
        }

        for (int i = 0; i < before && i < n; i++)
            y[i] = derivative == 0 ? x[i] : 0.0;
        for (int i = before; i < n - after; i++)
            y[i] = Dot(centre, x, i - before);
        for (int i = Math.Max(n - after, 0); i < n; i++)
            y[i] = derivative == 0 ? x[i] : 0.0;
        return y;
    }

    private static double Dot(double[] weights, double[] x, int offset)
    {
        double sum = 0;
        for (int k = 0; k < weights.Length; k++)
            sum += weights[k] * x[offset + k];
        return sum;
    }
}
