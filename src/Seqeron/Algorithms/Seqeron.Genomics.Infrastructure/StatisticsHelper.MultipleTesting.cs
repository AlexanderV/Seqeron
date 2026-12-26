namespace Seqeron.Genomics.Infrastructure;

/// <summary>P-value adjustment methods of R <c>stats::p.adjust</c>.</summary>
public enum PAdjustMethod
{
    /// <summary>Holm (1979) step-down family-wise error rate.</summary>
    Holm,
    /// <summary>Hochberg (1988) step-up family-wise error rate.</summary>
    Hochberg,
    /// <summary>Hommel (1988) family-wise error rate.</summary>
    Hommel,
    /// <summary>Bonferroni family-wise error rate.</summary>
    Bonferroni,
    /// <summary>Benjamini–Hochberg (1995) false discovery rate (R <c>"BH"</c> and its alias <c>"fdr"</c>).</summary>
    BenjaminiHochberg,
    /// <summary>Benjamini–Yekutieli (2001) false discovery rate under dependence.</summary>
    BenjaminiYekutieli,
    /// <summary>No adjustment.</summary>
    None
}

public static partial class StatisticsHelper
{
    /// <summary>
    /// Two-sided mid-p value of the 2×2 table [[a, b], [c, d]] under the central hypergeometric distribution
    /// (methylKit <c>midPval</c>): 2·min(P(X &lt; a) + ½P(X = a), P(X &gt; a) + ½P(X = a)).
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A cell is negative.</exception>
    public static double FisherMidPValue(long a, long b, long c, long d)
    {
        if (a < 0 || b < 0 || c < 0 || d < 0)
            throw new ArgumentOutOfRangeException(nameof(a), "Contingency-table cells must be non-negative.");
        long row1 = a + b, row2 = c + d, col1 = a + c;
        long lo = Math.Max(0, col1 - row2), hi = Math.Min(row1, col1);
        double half = 0.5 * FisherTableProbability(a, b, c, d);
        double left = half, right = half;
        for (long x = a - 1; x >= lo; x--)
        {
            double term = FisherTableProbability(x, row1 - x, col1 - x, row2 - (col1 - x));
            left += term;
            if (term < 1e-18 * left && x < (double)row1 * col1 / Math.Max(1, row1 + row2)) break; // past the mode: negligible
        }
        for (long x = a + 1; x <= hi; x++)
        {
            double term = FisherTableProbability(x, row1 - x, col1 - x, row2 - (col1 - x));
            right += term;
            if (term < 1e-18 * right && x > (double)row1 * col1 / Math.Max(1, row1 + row2)) break;
        }
        return Math.Min(1.0, 2.0 * Math.Min(left, right));
    }
}
