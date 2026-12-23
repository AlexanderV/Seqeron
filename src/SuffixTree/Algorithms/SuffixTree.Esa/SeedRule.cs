using System.Globalization;
using System.Runtime.CompilerServices;

namespace SuffixTree.Esa;

/// <summary>One seed of the first pass as re-seeding remembers it: the query interval <c>[Start, End)</c> (with the offset of a stream) and one occurrence of it in the text, so that its letters are read from the text.</summary>
internal readonly record struct SeedSpan(long Start, long End, long Position);

/// <summary>A re-seed whose middle the walk has not decided yet: the middle, the occurrences a re-seed needs, and the two seeds whose letters cover the query from the window start to the middle (the second may be the first).</summary>
internal readonly record struct SeedPending(long Middle, long MinOccurrences, SeedSpan First, SeedSpan Second);

/// <summary>The first two pending middles, on the stack with the state (a read rarely has more).</summary>
[InlineArray(2)]
internal struct SeedRingSlots
{
    internal SeedPending Element;
}

/// <summary>The seeds that re-seeding still needs: at most one that ends at or before the least middle that can still come, and at most two that reach beyond it (greedy cover, see <see cref="SeedRule"/>), so four slots are enough.</summary>
[InlineArray(4)]
internal struct SeedCover
{
    internal SeedSpan Element;
}

/// <summary>
/// The state of the seed rule of one strand between the events of the walk: the right end of the previous start, and for re-seeding the covering seeds (four slots) and the middles that the walk has not reached yet (a ring of one entry per long
/// seed still waiting, the first two here and more on the heap, the one part that grows, up to <see cref="SeedFinder.MaxPendingReseeds"/>). Nothing of the answer is kept.
/// </summary>
internal struct SeedState
{
    internal readonly long MinLength;
    internal readonly long MaxOccurrences;

    /// <summary>The length from which a seed is re-seeded; <see cref="long.MaxValue"/> with re-seeding off.</summary>
    internal readonly long SplitLength;

    internal readonly bool Reseeds;
    internal readonly Strand Strand;
    internal long PreviousEnd;
    internal SeedCover Cover;
    internal int Covered;
    internal SeedRingSlots Slots;

    /// <summary>The ring once it has grown beyond the slots; null before.</summary>
    internal SeedPending[]? Pending;

    internal int PendingHead;
    internal int PendingCount;

    internal SeedState(SeedOptions options, Strand strand)
    {
        MinLength = options.MinLength;
        MaxOccurrences = options.MaxOccurrences;
        Reseeds = options.ReseedFactor > 0;
        SplitLength = Reseeds ? (long)((options.MinLength * options.ReseedFactor) + 0.499) : long.MaxValue;
        Strand = strand;
    }
}

/// <summary>
/// The navigator of the walk with a minimum number of occurrences (work package S3.5): a child whose interval holds fewer ranks is refused, so that the one loop of <see cref="MsEngine"/> computes, for every start, the longest prefix
/// of the query that occurs at least that many times (an edge below a node has the interval of the node, and the suffix link of a match that occurs <c>m</c> times gives a match that occurs at least <c>m</c> times).
/// Not a readonly struct, so that the calls of the inner navigator do not copy it.
/// </summary>
internal struct MinOccurrenceNavigator<TNav>(TNav inner, long minimum) : IMsNavigator
    where TNav : struct, IMsNavigator
{
    private TNav _inner = inner;

    public long TextLength
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _inner.TextLength;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int TextAt(long position) => _inner.TextAt(position);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryChild(in MsLocus node, int key, out MsLocus child)
    {
        if (_inner.TryChild(in node, key, out child) && child.Hi - child.Lo + 1 >= minimum) return true;
        child = default;
        return false;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Link(in MsLocus node, long t, out MsLocus target) => _inner.Link(in node, t, out target);
}

/// <summary>
/// The window of the query that a re-seed walks, read from the text (a seed's letters equal the text at its occurrence): <c>first</c> covers from the window start to beyond the start of <c>second</c>, <c>second</c> beyond the middle and
/// <c>last</c> (the latest seed, which starts at or before the middle) to the end of the window.
/// </summary>
internal struct SeedWindowQuery<TNav>(TNav navigator, SeedSpan first, SeedSpan second, SeedSpan last) : IQuery
    where TNav : struct, IMsNavigator
{
    private TNav _navigator = navigator;

    public readonly long Length => last.End;

    public int At(long index)
    {
        SeedSpan span = last;
        if (index < first.End) span = first;
        else if (index < second.End) span = second;
        return _navigator.TextAt(span.Position + (index - span.Start));
    }

    public readonly void Matched(long start, long occurrence, long length)
    {
    }
}

/// <summary>The rule of the second pass over the events of the window walk: the matches that cover the middle, that no match before them contains and that are long enough.</summary>
internal ref struct ReseedSink<TSink>(long middle, long minLength, long maxOccurrences, Strand strand, TSink user) : IMatchingStatisticsSink
    where TSink : struct, ISeedSink, allows ref struct
{
    private long _previousEnd;

    internal TSink User = user;

    public void Add(long queryStart, long length, long lo, long hi)
    {
        long end = queryStart + length;
        if (length >= minLength && end > _previousEnd && queryStart <= middle && end > middle) SeedRule.Emit(maxOccurrences, strand, ref User, queryStart, length, lo, hi, true);
        _previousEnd = end;
    }
}

/// <summary>
/// The SMEM rule and re-seeding over the events of the matching statistics (work package S3.5). <b>The SMEM rule</b> of O-S3-5: the start <c>i</c> gives a seed when <c>ms[i] &gt;= MinLength</c> and <c>i + ms[i]</c> exceeds the right end of the
/// start <c>i - 1</c> (the right ends never decrease, so one number is kept). <b>Re-seeding</b> (bwa-mem, <c>bwamem.c</c>, <c>mem_collect_intv</c>): the matches that cover the middle <c>x</c> of a long seed with more occurrences than it lie inside
/// seeds that cover <c>x</c>, so when the walk has decided the start <c>x</c> (all seeds that cover it are known) the same loop runs over the window of the query that those seeds span, read from the text. The finder keeps of the seeds a
/// <b>greedy cover</b>: a new seed replaces the last one kept when it starts at or before the end of the one before that, so at most two kept seeds hold any one point; seeds that end before the least middle that can still come are
/// dropped but the last of them, which starts before every match that covers that middle. The window starts at that seed (or at the first that reaches beyond the middle, when there is a gap before it) and ends at the end of the latest seed.
/// </summary>
internal static class SeedRule
{
    /// <summary>One event of the walk: the start, the length of its match and the interval.</summary>
    internal static void Step<TNav, TSink>(ref SeedState state, in TNav navigator, EsaIndex index, long start, long length, long lo, long hi, ref TSink sink)
        where TNav : struct, IMsNavigator
        where TSink : struct, ISeedSink, allows ref struct
    {
        long end = start + length;
        if (length >= state.MinLength && end > state.PreviousEnd)
        {
            Emit(state.MaxOccurrences, state.Strand, ref sink, start, length, lo, hi, false);
            if (state.Reseeds) Remember(ref state, index, start, end, lo, hi);
        }

        state.PreviousEnd = end;
        while (state.PendingCount > 0 && Ring(ref state)[state.PendingHead].Middle == start) Reseed(ref state, in navigator, ref sink);
    }

    /// <summary>Hands a seed to the sink: the positions are withheld above the maximum (the count stays).</summary>
    internal static void Emit<TSink>(long maxOccurrences, Strand strand, ref TSink sink, long start, long length, long lo, long hi, bool reseed)
        where TSink : struct, ISeedSink, allows ref struct
    {
        long count = hi - lo + 1;
        if (count > maxOccurrences)
        {
            lo = 0;
            hi = -1;
        }

        sink.Add(new Seed(strand, start, length, count, lo, hi, reseed));
    }

    /// <summary>Keeps the seed in the cover, drops what no later middle needs and records its own middle when it is to be re-seeded.</summary>
    private static void Remember(ref SeedState state, EsaIndex index, long start, long end, long lo, long hi)
    {
        long position = index.Sa[lo];
        if (index.IsMapped && (ulong)position >= (ulong)index.TextLength) throw new InvalidDataException($"the suffix array holds {position} at rank {lo}, which is no position of a text of {index.TextLength} symbols: the file is damaged");
        var span = new SeedSpan(start, end, position);
        int covered = state.Covered;
        if (covered >= 2 && start <= state.Cover[covered - 2].End) state.Cover[covered - 1] = span;
        else state.Cover[state.Covered++] = span;

        // no middle that can still come lies before start + SplitLength / 2
        long floor = start + (state.SplitLength >> 1);
        while (state.Covered >= 2 && state.Cover[1].End <= floor)
        {
            for (int i = 1; i < state.Covered; i++) state.Cover[i - 1] = state.Cover[i];
            state.Covered--;
        }

        long count = hi - lo + 1;
        if (end - start < state.SplitLength || count > SeedFinder.ReseedSplitWidth) return;
        long middle = start + ((end - start) >> 1);
        int at = 0;
        while (state.Cover[at].End <= middle) at++;
        SeedSpan second = state.Cover[at];
        SeedSpan first = at > 0 && second.Start <= state.Cover[at - 1].End ? state.Cover[at - 1] : second;
        Push(ref state, new SeedPending(middle, count + 1, first, second));
    }

    /// <summary>The ring of the pending middles: the two slots of the state until a third waits, then an array.</summary>
    private static Span<SeedPending> Ring(ref SeedState state)
    {
        if (state.Pending is { } grown) return grown;
        return state.Slots;
    }

    private static void Push(ref SeedState state, in SeedPending pending)
    {
        Span<SeedPending> ring = Ring(ref state);
        if (state.PendingCount == ring.Length)
        {
            if (ring.Length >= SeedFinder.MaxPendingReseeds)
            {
                throw new NotSupportedException($"Re-seeding has more than {SeedFinder.MaxPendingReseeds.ToString(CultureInfo.InvariantCulture)} long seeds whose middle the walk has not reached (SeedFinder.MaxPendingReseeds): " +
                    "this query repeats a very long stretch of the text. Ask with ReseedFactor = 0 (no re-seeding) or with a MinLength that is above the length of the repeat.");
            }

            var larger = new SeedPending[ring.Length * 2];
            for (int i = 0; i < ring.Length; i++) larger[i] = ring[(state.PendingHead + i) % ring.Length];
            state.Pending = larger;
            ring = larger;
            state.PendingHead = 0;
        }

        ring[(state.PendingHead + state.PendingCount) % ring.Length] = pending;
        state.PendingCount++;
    }

    /// <summary>The second pass for the oldest pending middle, which the walk has just decided: the same loop over the window of the query, with the higher minimum number of occurrences.</summary>
    private static void Reseed<TNav, TSink>(ref SeedState state, in TNav navigator, ref TSink sink)
        where TNav : struct, IMsNavigator
        where TSink : struct, ISeedSink, allows ref struct
    {
        Span<SeedPending> ring = Ring(ref state);
        SeedPending pending = ring[state.PendingHead];
        state.PendingHead = (state.PendingHead + 1) % ring.Length;
        state.PendingCount--;
        var walk = new MinOccurrenceNavigator<TNav>(navigator, pending.MinOccurrences);
        var window = new SeedWindowQuery<TNav>(navigator, pending.First, pending.Second, state.Cover[state.Covered - 1]);
        MsState from = MsState.Begin(walk.TextLength, 0);
        from.Start = pending.First.Start;
        var filter = new ReseedSink<TSink>(pending.Middle, state.MinLength, state.MaxOccurrences, state.Strand, sink);
        MsEngine.Run(ref walk, ref from, ref window, true, ref filter);
        sink = filter.User;
    }
}
