using System.Numerics;

namespace Seqeron.Genomics.Infrastructure;

/// <summary>Binary search in ascending sequences.</summary>
public static class SortedSearch
{
    /// <summary>
    /// Index of the first entry that is not below <paramref name="value"/>, which is also the number of entries below it
    /// (<c>std::lower_bound</c>, Python <c>bisect_left</c>).
    /// </summary>
    /// <param name="sorted">Values in ascending order, equal ones allowed.</param>
    public static int LowerBound<T>(ReadOnlySpan<T> sorted, T value) where T : IComparisonOperators<T, T, bool>
    {
        int low = 0, high = sorted.Length;
        while (low < high)
        {
            int middle = low + (high - low) / 2;
            if (sorted[middle] < value)
                low = middle + 1;
            else
                high = middle;
        }

        return low;
    }
}
