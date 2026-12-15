namespace SuffixTree.Esa.External;

/// <summary>
/// A bound on the managed garbage that the distribution of the builder (PH4) and of the Structure level leaves behind when it has more chunks than the append can keep files open for (work package S2.14, requirement A1 of ADR-005: RssAnon at most 320 MB at every n).
/// The append of a flush allocates nothing while the chunk files fit <see cref="DistScratch{T}.MaxOpenWriters"/> handles (a text of up to 5.1 x 10^8 symbols at R = 8 M); above it a flush that has to open its file makes the handle, 64 bytes, and the runtime of a machine
/// with a large cache gives generation 0 a budget of 250 MB, which a build of 3 x 10^9 symbols (1.8 million flushes in PH4, twice that in the Structure level) would fill with 100 MB or more before the first collection. The managed garbage of such a miss is
/// therefore counted here: every <see cref="CollectEveryBytes"/> of managed allocation since the last collection that the runtime made or this class forced, the next miss collects the heap and decommits what it frees (<see cref="CollectAndDecommit"/>:
/// a heap whose live data is a few thousand objects, a few milliseconds each, about sixty in a build of 3 x 10^9 symbols). A collection that the runtime made by itself, as it does on a machine with a small budget, moves the baseline, so that nothing is forced
/// where the runtime already keeps the garbage down. S2.14b: the first version collected generation 0 every 8 MB, which leaves the regions that it empties committed and put the committed heap 26 MB above its live data through the whole of PH4 above 5.1 x 10^8 symbols.
/// The bound is code, not a setting of the runtime (<c>GCgen0size</c> is the setting of the process, which a library does not own).
/// </summary>
internal sealed class GarbageBound
{
    /// <summary>The managed allocation after which the next miss collects: 2 MB, about 32,000 handles (the garbage that is in the resident pages when the collection runs).</summary>
    internal const long CollectEveryBytes = 2L << 20;

    /// <summary>The managed memory that callers have abandoned (<see cref="Abandon"/>) after which the heap is collected: 8 MB.</summary>
    internal const long CollectAfterAbandonedBytes = 8L << 20;

    /// <summary>The bound of the builder and of the Structure level: counts the allocation and the collections of the process.</summary>
    internal static GarbageBound Shared { get; } = new(() => GC.GetTotalAllocatedBytes(false), () => GC.CollectionCount(0), CollectAndDecommit);

    /// <summary>
    /// The collection that the bound forces: blocking, compacting, of every generation, and <see cref="GCCollectionMode.Aggressive"/> (the memory of the regions that it empties is decommitted at once). The live data of a distribution is a few thousand objects, so it takes
    /// a few milliseconds; a collection of generation 0 is as short but leaves the emptied regions committed (34.5 MB committed for a heap of 10 MB through the whole of PH4 of a build of 10^9 symbols, 8.6 MB with this one).
    /// </summary>
    internal static void CollectAndDecommit() => GC.Collect(2, GCCollectionMode.Aggressive, blocking: true, compacting: true);

    private readonly Func<long> _allocated;
    private readonly Func<int> _collections;
    private readonly Action _collect;
    private readonly object _gate = new();
    private long _baseline = -1;
    private int _seen;

    /// <param name="allocated">Bytes the process has allocated so far (<c>GC.GetTotalAllocatedBytes(false)</c>).</param>
    /// <param name="collections">Collections of generation 0 so far (<c>GC.CollectionCount(0)</c>).</param>
    /// <param name="collect">Collects the heap.</param>
    internal GarbageBound(Func<long> allocated, Func<int> collections, Action collect)
    {
        ArgumentNullException.ThrowIfNull(allocated);
        ArgumentNullException.ThrowIfNull(collections);
        ArgumentNullException.ThrowIfNull(collect);
        _allocated = allocated;
        _collections = collections;
        _collect = collect;
    }

    /// <summary>Called by a caller that has just dropped managed arrays of about <paramref name="bytes"/> (S2.16b: the arrays of the in-RAM suffix sort of PH1). Work package S2.16b: the accounting only; the effect follows in the next commit.</summary>
    internal void Abandon(long bytes)
    {
        lock (_gate) { _ = bytes; } // the accounting commit: the call exists and does nothing yet
    }

    /// <summary>Collections that this instance forced.</summary>
    internal long Forced { get; private set; }

    /// <summary>Called by a miss of the handle cache: collects when <see cref="CollectEveryBytes"/> bytes were allocated since the last collection, whoever made it.</summary>
    internal void Poll()
    {
        lock (_gate)
        {
            long allocated = _allocated();
            int collections = _collections();
            if (_baseline < 0 || collections != _seen)
            {
                _baseline = allocated;
                _seen = collections;
                return;
            }
            if (allocated - _baseline < CollectEveryBytes) return;
            _collect(); // under the lock: the tasks that wait for it are stopped by the collection as well
            Forced++;
            _baseline = _allocated();
            _seen = _collections();
        }
    }
}
