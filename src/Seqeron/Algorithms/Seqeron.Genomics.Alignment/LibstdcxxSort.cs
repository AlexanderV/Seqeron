namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The single shared port of libstdc++ <c>std::sort</c> (<c>bits/stl_algo.h</c>). C++ programs whose output depends on the order of equal keys
/// (IDBA, SGA, BayesHammer, MUMmer <c>postnuc</c>/<c>postpro</c>/<c>delta-filter</c>/<c>show-diff</c>/<c>show-coords</c>, SPAdes) get that order from this
/// deterministic introsort; LINQ <c>OrderBy</c> and <see cref="List{T}.Sort(Comparison{T})"/> give a different one.
/// </summary>
internal static class LibstdcxxSort
{
    /// <summary>libstdc++ <c>std::sort</c> (<c>bits/stl_algo.h</c>: introsort with median-of-three pivot, heap-sort fallback at depth 2·⌊lg n⌋, final insertion sort), so that ties order as in a gcc build.</summary>
    internal static void Sort<T>(List<T> a, Func<T, T, bool> comp)
    {
        int n = a.Count;
        if (n < 2)
            return;
        int lg = 0;
        for (int m = n; m > 1; m >>= 1)
            lg++;
        IntroSortLoop(a, 0, n, 2 * lg, comp);
        FinalInsertionSort(a, 0, n, comp);
    }

    private static void IntroSortLoop<T>(List<T> a, int first, int last, int depth, Func<T, T, bool> comp)
    {
        while (last - first > 16)
        {
            if (depth == 0)
            {
                HeapSort(a, first, last, comp);
                return;
            }

            depth--;
            int mid = first + (last - first) / 2;
            MedianToFirst(a, first, first + 1, mid, last - 1, comp);
            int lo = first + 1, hi = last;
            int cut;
            while (true)
            {
                while (comp(a[lo], a[first])) lo++;
                hi--;
                while (comp(a[first], a[hi])) hi--;
                if (lo >= hi) { cut = lo; break; }
                (a[lo], a[hi]) = (a[hi], a[lo]);
                lo++;
            }

            IntroSortLoop(a, cut, last, depth, comp);
            last = cut;
        }
    }

    private static void MedianToFirst<T>(List<T> a, int result, int x, int y, int z, Func<T, T, bool> comp)
    {
        if (comp(a[x], a[y]))
        {
            if (comp(a[y], a[z])) (a[result], a[y]) = (a[y], a[result]);
            else if (comp(a[x], a[z])) (a[result], a[z]) = (a[z], a[result]);
            else (a[result], a[x]) = (a[x], a[result]);
        }
        else if (comp(a[x], a[z])) (a[result], a[x]) = (a[x], a[result]);
        else if (comp(a[y], a[z])) (a[result], a[z]) = (a[z], a[result]);
        else (a[result], a[y]) = (a[y], a[result]);
    }

    private static void FinalInsertionSort<T>(List<T> a, int first, int last, Func<T, T, bool> comp)
    {
        if (last - first > 16)
        {
            InsertionSort(a, first, first + 16, comp);
            for (int i = first + 16; i < last; i++)
                UnguardedLinearInsert(a, i, comp);
        }
        else
            InsertionSort(a, first, last, comp);
    }

    private static void InsertionSort<T>(List<T> a, int first, int last, Func<T, T, bool> comp)
    {
        for (int i = first + 1; i < last; i++)
        {
            if (comp(a[i], a[first]))
            {
                T v = a[i];
                for (int j = i; j > first; j--)
                    a[j] = a[j - 1];
                a[first] = v;
            }
            else
                UnguardedLinearInsert(a, i, comp);
        }
    }

    private static void UnguardedLinearInsert<T>(List<T> a, int last, Func<T, T, bool> comp)
    {
        T v = a[last];
        int next = last - 1;
        while (comp(v, a[next]))
        {
            a[last] = a[next];
            last = next;
            next--;
        }

        a[last] = v;
    }

    private static void HeapSort<T>(List<T> a, int first, int last, Func<T, T, bool> comp)
    {
        int n = last - first;
        if (n >= 2)
        {
            int parent = (n - 2) / 2;
            while (true)
            {
                AdjustHeap(a, first, parent, n, a[first + parent], comp);
                if (parent == 0) break;
                parent--;
            }
        }

        while (last - first > 1)
        {
            last--;
            T v = a[last];
            a[last] = a[first];
            AdjustHeap(a, first, 0, last - first, v, comp);
        }
    }

    private static void AdjustHeap<T>(List<T> a, int first, int hole, int n, T value, Func<T, T, bool> comp)
    {
        int top = hole, second = hole;
        while (second < (n - 1) / 2)
        {
            second = 2 * (second + 1);
            if (comp(a[first + second], a[first + second - 1])) second--;
            a[first + hole] = a[first + second];
            hole = second;
        }

        if ((n & 1) == 0 && second == (n - 2) / 2)
        {
            second = 2 * (second + 1);
            a[first + hole] = a[first + second - 1];
            hole = second - 1;
        }

        int parent = (hole - 1) / 2;
        while (hole > top && comp(a[first + parent], value))
        {
            a[first + hole] = a[first + parent];
            hole = parent;
            parent = (hole - 1) / 2;
        }

        a[first + hole] = value;
    }
}
