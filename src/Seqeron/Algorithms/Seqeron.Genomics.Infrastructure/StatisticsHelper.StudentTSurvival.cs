namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    /// <summary>
    /// Upper tail P(T &gt; t) of Student's t distribution (R <c>pt(t, df, lower.tail = FALSE)</c>): half of the two-sided tail
    /// I_{ν/(ν+t²)}(ν/2, ½) for t ≥ 0 (no cancellation in the far tail, unlike 1 − <see cref="StudentTCdf"/>), 1 − that for t &lt; 0.
    /// Added for fastseg's log tail probability (<see cref="FastSegmentation"/>).
    /// </summary>
    /// <param name="t">The quantile (±∞ allowed).</param>
    /// <param name="degreesOfFreedom">ν &gt; 0 (finite; non-integer allowed).</param>
    /// <exception cref="ArgumentOutOfRangeException">ν is not a finite positive number, or t is NaN.</exception>
    public static double StudentTSurvival(double t, double degreesOfFreedom)
    {
        if (double.IsNaN(t))
            throw new ArgumentOutOfRangeException(nameof(t), t, "t must not be NaN.");
        ValidateBetaShape(degreesOfFreedom, nameof(degreesOfFreedom));
        double halfTail = 0.5 * StudentTTwoSidedTail(t, degreesOfFreedom);
        return t < 0.0 ? 1.0 - halfTail : halfTail;
    }
}
