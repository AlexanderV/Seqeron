using System.Runtime.InteropServices;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The single shared port of the libstdc++ algorithms whose order of equal keys the reference programs depend on: <c>std::sort</c> (<c>bits/stl_algo.h</c>) and <c>std::push_heap</c> /
/// <c>std::pop_heap</c> (<c>bits/stl_heap.h</c>, hence <c>std::priority_queue</c>). C++ programs whose output depends on that order (IDBA, SGA, BayesHammer, MUMmer
/// <c>postnuc</c>/<c>postpro</c>/<c>delta-filter</c>/<c>show-diff</c>/<c>show-coords</c>, SPAdes, ABySS, Musket, MetaBAT) get it from here; LINQ <c>OrderBy</c>,
/// <see cref="List{T}.Sort(Comparison{T})"/> and <see cref="PriorityQueue{TElement, TPriority}"/> give a different one.
/// </summary>
internal static class LibstdcxxSort
{
    /// <summary>libstdc++ <c>std::sort</c> (introsort with median-of-three pivot, heap-sort fallback at depth 2·⌊lg n⌋, final insertion sort), so that ties order as in a gcc build.</summary>
    internal static void Sort<T>(List<T> a, Func<T, T, bool> comp) => Sort(CollectionsMarshal.AsSpan(a), comp);

    /// <inheritdoc cref="Sort{T}(List{T}, Func{T, T, bool})"/>
    internal static void Sort<T>(Span<T> a, Func<T, T, bool> comp)
    {
        int n = a.Length;
        if (n < 2)
            return;
        int lg = 0;
        for (int m = n; m > 1; m >>= 1)
            lg++;
        IntroSortLoop(a, 0, n, 2 * lg, comp);
        FinalInsertionSort(a, 0, n, comp);
    }

    /// <summary><c>std::push_heap</c>: the last element of <paramref name="heap"/> rises into the heap that the elements before it form (<paramref name="less"/> = the lower priority comes first).</summary>
    internal static void PushHeap<T>(List<T> heap, Func<T, T, bool> less)
    {
        var a = CollectionsMarshal.AsSpan(heap);
        PushHole(a, a.Length - 1, 0, a[^1], less);
    }

    /// <summary><c>std::pop_heap</c>: the top moves to the last position and the elements before it form a heap again; the caller removes it (<c>pop_back</c>).</summary>
    internal static void PopHeap<T>(List<T> heap, Func<T, T, bool> less)
    {
        var a = CollectionsMarshal.AsSpan(heap);
        if (a.Length < 2)
            return;
        T value = a[^1];
        a[^1] = a[0];
        AdjustHeap(a[..^1], 0, value, less);
    }

    private static void IntroSortLoop<T>(Span<T> a, int first, int last, int depth, Func<T, T, bool> comp)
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

    private static void MedianToFirst<T>(Span<T> a, int result, int x, int y, int z, Func<T, T, bool> comp)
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

    private static void FinalInsertionSort<T>(Span<T> a, int first, int last, Func<T, T, bool> comp)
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

    private static void InsertionSort<T>(Span<T> a, int first, int last, Func<T, T, bool> comp)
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

    private static void UnguardedLinearInsert<T>(Span<T> a, int last, Func<T, T, bool> comp)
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

    private static void HeapSort<T>(Span<T> a, int first, int last, Func<T, T, bool> comp)
    {
        var heap = a[first..last];
        for (int parent = (heap.Length - 2) / 2; parent >= 0; parent--)
            AdjustHeap(heap, parent, heap[parent], comp);

        for (int length = heap.Length - 1; length > 0; length--)
        {
            T v = heap[length];
            heap[length] = heap[0];
            AdjustHeap(heap[..length], 0, v, comp);
        }
    }

    /// <summary><c>__adjust_heap</c>: the hole sinks along the larger children to a leaf, then <paramref name="value"/> rises from there.</summary>
    private static void AdjustHeap<T>(Span<T> a, int hole, T value, Func<T, T, bool> comp)
    {
        int n = a.Length, top = hole, second = hole;
        while (second < (n - 1) / 2)
        {
            second = 2 * (second + 1);
            if (comp(a[second], a[second - 1])) second--;
            a[hole] = a[second];
            hole = second;
        }

        if ((n & 1) == 0 && second == (n - 2) / 2)
        {
            second = 2 * (second + 1);
            a[hole] = a[second - 1];
            hole = second - 1;
        }

        PushHole(a, hole, top, value, comp);
    }

    /// <summary><c>__push_heap</c>: <paramref name="value"/> rises from the hole, not above <paramref name="top"/>.</summary>
    private static void PushHole<T>(Span<T> a, int hole, int top, T value, Func<T, T, bool> comp)
    {
        int parent = (hole - 1) / 2;
        while (hole > top && comp(a[parent], value))
        {
            a[hole] = a[parent];
            hole = parent;
            parent = (hole - 1) / 2;
        }

        a[hole] = value;
    }
}
