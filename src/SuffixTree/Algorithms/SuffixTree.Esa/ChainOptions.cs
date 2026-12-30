using System.Globalization;

namespace SuffixTree.Esa;

/// <summary>
/// The options of <see cref="MatchChaining"/> (work package S3.9): the thresholds of <c>mgaps</c> as <c>nucmer</c> sets them (<c>-c</c> 65, <c>-g</c> 90, <c>-d</c> 0.12, <c>-D</c> 5) and the state budget. An instance is immutable.
/// </summary>
public sealed class ChainOptions
{
    /// <summary>The options: the defaults are those of <c>nucmer</c>.</summary>
    /// <param name="minClusterLength">The least total length of the matches of a cluster that is reported (nucmer <c>-c</c> / mgaps <c>-l</c>, default 65), at least 1. The total is that of the lengths <b>before</b> the overlaps are cut, as in <c>mgaps</c>.</param>
    /// <param name="maxGap">The largest gap along the query between the end of a match and the start of the next that still joins them (nucmer <c>-g</c> / mgaps <c>-s</c>, default 90), at least 0.</param>
    /// <param name="diagonalFactor">The factor of the gap in the largest difference of diagonals that still joins two matches (nucmer <c>-d</c> / mgaps <c>-d</c>, default 0.12), finite and at least 0.</param>
    /// <param name="diagonalDifference">The fixed part of the largest difference of diagonals (nucmer <c>-D</c> / mgaps <c>-f</c>, default 5), at least 0. Two matches are joined when their diagonals differ by at most <c>max(diagonalDifference, diagonalFactor x gap)</c>.</param>
    /// <param name="stateBudgetBytes">The most bytes of state that a call may take beyond the anchors it is given and the clusters it hands over (see <see cref="MatchChaining.StateBytes"/>), at least 1; a call that needs more is refused by name. The default holds A1 (a peak of at most 320 MB at 10^7 anchors).</param>
    /// <exception cref="ArgumentOutOfRangeException">An argument is outside its range; <see cref="ArgumentException.ParamName"/> names it.</exception>
    public ChainOptions(
        long minClusterLength = 65,
        long maxGap = 90,
        double diagonalFactor = 0.12,
        long diagonalDifference = 5,
        long stateBudgetBytes = MatchChaining.DefaultStateBudgetBytes)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(minClusterLength, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(maxGap);
        if (!double.IsFinite(diagonalFactor) || diagonalFactor < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(diagonalFactor), diagonalFactor.ToString("R", CultureInfo.InvariantCulture), "The diagonal factor must be finite and at least 0.");
        }

        ArgumentOutOfRangeException.ThrowIfNegative(diagonalDifference);
        ArgumentOutOfRangeException.ThrowIfLessThan(stateBudgetBytes, 1);
        MinClusterLength = minClusterLength;
        MaxGap = maxGap;
        DiagonalFactor = diagonalFactor;
        DiagonalDifference = diagonalDifference;
        StateBudgetBytes = stateBudgetBytes;
    }

    /// <summary>The least total length of the matches of a reported cluster.</summary>
    public long MinClusterLength { get; }

    /// <summary>The largest gap along the query that still joins two matches.</summary>
    public long MaxGap { get; }

    /// <summary>The factor of the gap in the largest difference of diagonals.</summary>
    public double DiagonalFactor { get; }

    /// <summary>The fixed part of the largest difference of diagonals.</summary>
    public long DiagonalDifference { get; }

    /// <summary>The most bytes of state that a call may take.</summary>
    public long StateBudgetBytes { get; }
}
