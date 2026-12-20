namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The merge sort behind glibc's <c>qsort</c> (<c>stdlib/msort.c</c>, <c>msort_with_tmp</c>; glibc 2.39 keeps it, the introsort of the 2.37-development line was reverted before the release). C programs that
/// sort with a comparator that is not a strict weak order (Velvet's <c>compareRefCoords</c> under <c>-strand_specific</c> never answers "less" for a strand mismatch) get exactly this order from the real
/// binary; LINQ <c>OrderBy</c> and <see cref="Array.Sort{T}(T[], Comparison{T})"/> give another one. Elements larger than 32 bytes are sorted through pointers in glibc, which merges the same way.
/// </summary>
internal static class GlibcMergeSort
{
    /// <summary><c>qsort(array, n, size, cmp)</c> on <paramref name="array"/>: halves of ⌊n/2⌋ and n − ⌊n/2⌋ elements sorted recursively, merged taking the left element while <c>cmp(left, right) &lt;= 0</c>.</summary>
    internal static void Sort<T>(T[] array, Comparison<T> compare)
    {
        ArgumentNullException.ThrowIfNull(array);
        ArgumentNullException.ThrowIfNull(compare);
        if (array.Length < 2)
            return;
        Msort(array, 0, array.Length, new T[array.Length], compare);
    }

    private static void Msort<T>(T[] b, int start, int n, T[] tmp, Comparison<T> compare)
    {
        if (n <= 1)
            return;
        int n1 = n / 2, n2 = n - n1;
        int b1 = start, b2 = start + n1;
        Msort(b, b1, n1, tmp, compare);
        Msort(b, b2, n2, tmp, compare);
        int t = 0;
        while (n1 > 0 && n2 > 0)
        {
            if (compare(b[b1], b[b2]) <= 0)
            {
                tmp[t++] = b[b1++];
                n1--;
            }
            else
            {
                tmp[t++] = b[b2++];
                n2--;
            }
        }

        if (n1 > 0)
            Array.Copy(b, b1, tmp, t, n1);
        Array.Copy(tmp, 0, b, start, n - n2);
    }
}
