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

    /// <summary>
    /// The same in the keys of a <see cref="SortedList{TKey, TValue}"/> with the default order: index of the first entry whose key is not below <paramref name="key"/>, or its number of entries (<c>std::map::lower_bound</c>).
    /// </summary>
    /// <param name="sorted">A list that uses the default comparer.</param>
    /// <param name="key">The key to look for.</param>
    /// <exception cref="ArgumentNullException"><paramref name="sorted"/> is null.</exception>
    public static int LowerBound<TKey, TValue>(SortedList<TKey, TValue> sorted, TKey key) where TKey : notnull, IComparisonOperators<TKey, TKey, bool>
    {
        ArgumentNullException.ThrowIfNull(sorted);
        int low = 0, high = sorted.Count;
        while (low < high)
        {
            int middle = low + (high - low) / 2;
            if (sorted.GetKeyAtIndex(middle) < key)
                low = middle + 1;
            else
                high = middle;
        }

        return low;
    }
}
