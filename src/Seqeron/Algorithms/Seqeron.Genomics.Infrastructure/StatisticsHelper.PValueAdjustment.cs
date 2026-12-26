namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    /// <summary>
    /// Adjusted p-values for multiple testing; equals R <c>p.adjust(p, method)</c>.
    /// </summary>
    /// <remarks>
    /// With m hypotheses and p₍₁₎ ≤ … ≤ p₍ₘ₎, the adjusted value is the smallest level at which the procedure rejects:
    /// <list type="bullet">
    /// <item>Bonferroni: min(1, m·p).</item>
    /// <item>Holm (1979), step-down: max over j ≤ i of (m − j + 1)·p₍ⱼ₎, at most 1.</item>
    /// <item>Hochberg (1988), step-up: min over j ≥ i of (m − j + 1)·p₍ⱼ₎.</item>
    /// <item>Hommel (1988): closed testing with Simes' test of every intersection hypothesis.</item>
    /// <item>Benjamini &amp; Hochberg (1995): min over j ≥ i of m·p₍ⱼ₎/j, at most 1.</item>
    /// <item>Benjamini &amp; Yekutieli (2001): the same with m replaced by m·(1 + 1/2 + … + 1/m).</item>
    /// </list>
    /// A NaN marks a hypothesis that was not tested: it stays NaN and is not counted in m.
    /// </remarks>
    /// <param name="pValues">p-values in [0, 1].</param>
    /// <param name="method">The procedure.</param>
    /// <returns>Adjusted p-values in the order of <paramref name="pValues"/>.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="pValues"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A p-value is outside [0, 1], or the method is unknown.</exception>
    public static double[] AdjustPValues(IReadOnlyList<double> pValues, PAdjustMethod method)
    {
        ArgumentNullException.ThrowIfNull(pValues);
        if (!Enum.IsDefined(method))
            throw new ArgumentOutOfRangeException(nameof(method), method, "Unknown adjustment method.");

        var result = new double[pValues.Count];
        var positions = new List<int>(pValues.Count);
        for (int i = 0; i < pValues.Count; i++)
        {
            double p = pValues[i];
            result[i] = p;
            if (double.IsNaN(p))
                continue;
            if (p < 0.0 || p > 1.0)
                throw new ArgumentOutOfRangeException(nameof(pValues), p, "p-values must be in [0, 1].");
            positions.Add(i);
        }

        int m = positions.Count;
        if (m <= 1 || method == PAdjustMethod.None)
            return result;

        int[] index = positions.ToArray();
        double[] ascending = Array.ConvertAll(index, i => pValues[i]);
        Array.Sort(ascending, index);

        double[] adjusted = method switch
        {
            PAdjustMethod.Bonferroni => Array.ConvertAll(ascending, p => Math.Min(1.0, m * p)),
            PAdjustMethod.Holm => StepDownHolm(ascending),
            PAdjustMethod.Hochberg => StepUp(ascending, rank => m - rank + 1),
            PAdjustMethod.Hommel => ClosedSimes(ascending),
            PAdjustMethod.BenjaminiHochberg => StepUp(ascending, rank => (double)m / rank),
            _ => StepUpUnderDependence(ascending)
        };

        for (int k = 0; k < m; k++)
            result[index[k]] = adjusted[k];
        return result;
    }

    private static double[] StepDownHolm(double[] ascending)
    {
        int m = ascending.Length;
        var adjusted = new double[m];
        double largest = 0.0;
        for (int k = 0; k < m; k++)
        {
            largest = Math.Max(largest, (m - k) * ascending[k]);
            adjusted[k] = Math.Min(1.0, largest);
        }
        return adjusted;
    }

    // Running minimum from the largest p-value of factor(rank)·p, ranks starting at 1.
    private static double[] StepUp(double[] ascending, Func<int, double> factor)
    {
        var adjusted = new double[ascending.Length];
        double smallest = 1.0;
        for (int k = ascending.Length - 1; k >= 0; k--)
        {
            smallest = Math.Min(smallest, factor(k + 1) * ascending[k]);
            adjusted[k] = smallest;
        }
        return adjusted;
    }

    private static double[] StepUpUnderDependence(double[] ascending)
    {
        int m = ascending.Length;
        double harmonic = 0.0;
        for (int k = 1; k <= m; k++)
            harmonic += 1.0 / k;
        return StepUp(ascending, rank => harmonic * m / rank);
    }

    // Closed testing (Marcus et al. 1976) with Simes' (1986) test, i.e. Hommel's procedure. A hypothesis is rejected when every
    // intersection that contains it is, so its adjusted value is the largest Simes p-value over those intersections. Simes'
    // p-value increases with each member, so for size s the worst set holding p₍ᵢ₎ is p₍ᵢ₎ with the s − 1 largest others
    // (the s largest if p₍ᵢ₎ is one of them), and its value is min(s·min(p₍ᵢ₎, p₍ₘ₋ₛ₊₁₎), min over r = 2…s of s·p₍ₘ₋ₛ₊ᵣ₎/r).
    private static double[] ClosedSimes(double[] ascending)
    {
        int m = ascending.Length;
        var adjusted = (double[])ascending.Clone(); // size 1
        for (int size = 2; size <= m; size++)
        {
            int first = m - size; // index of the smallest of the `size` largest
            double others = double.PositiveInfinity;
            for (int r = 2; r <= size; r++)
                others = Math.Min(others, size * ascending[first + r - 1] / r);
            for (int k = 0; k < m; k++)
            {
                double value = Math.Min(size * ascending[Math.Min(k, first)], others);
                if (value > adjusted[k])
                    adjusted[k] = value;
            }
        }
        return adjusted;
    }
}
