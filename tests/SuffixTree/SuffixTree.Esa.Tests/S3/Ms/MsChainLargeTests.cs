using SuffixTree.Esa.Tests.Large;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>
/// S3.4, the cells that judge the narrowings of the walk above 2^31 (registered row R9; category <c>Large</c>, explicit): the one loop over the closed-form tree of <c>a^n</c> (<see cref="MsChainNavigator"/>), a minute a cell. <c>TheDeepStream</c>: a match
/// in flight of 2^31 + 10 symbols (depth, length and interval above 2^31); <c>TheFarStart</c>: a query whose first 2^31 + 5 starts are empty matches and whose next starts are above 2^31 (the starts, the offset, the symbols consumed).
/// </summary>
[TestFixture]
[Category("Large")]
[Explicit(ExplicitReason)]
public class MsChainLargeTests : LargeFixtureBase
{
    private const long TwoTo31 = 1L << 31;
    private const int Chunk = 1 << 20;

    [Test]
    public void TheDeepStream_ChainOfA_At2e31Plus10()
    {
        long n = TwoTo31 + 10;
        var events = new List<MsEvent>();
        var sink = new MsStopAfterSink(events, 3);
        using MatchingStatisticsStream stream = MatchingStatisticsStream.CreateOver(new MsChainNavigator(n), null, Strand.Forward, null, 0);
        var buffer = new char[Chunk];
        Array.Fill(buffer, 'a');
        try
        {
            for (long from = 0; from < n; from += Chunk) stream.Feed(buffer.AsSpan(0, (int)Math.Min(Chunk, n - from)), ref sink);
            Assert.That(events, Is.Empty, "every start is undecided while the match reaches the end of what was fed");
            Assert.That(stream.Consumed, Is.EqualTo(n));
            stream.Feed("b", ref sink);
            Assert.Fail("the sink stops the walk after three events");
        }
        catch (StopTheWalkException)
        {
        }

        TestContext.Out.WriteLine($"S34-REPORT definition=chain-deep n={n} first={string.Join(' ', events)}");
        Assert.That(events, Is.EqualTo(new[] { new MsEvent(0, n, n, n), new MsEvent(1, n - 1, n - 1, n), new MsEvent(2, n - 2, n - 2, n) }));
    }

    [Test]
    public void TheFarStart_ChainOfA_QueryStartsAbove2e31()
    {
        const long n = 10;
        long empty = TwoTo31 + 5;
        var tail = new List<MsEvent>();
        var sink = new FarSink(tail, TwoTo31 + 2);
        using MatchingStatisticsStream stream = MatchingStatisticsStream.CreateOver(new MsChainNavigator(n), null, Strand.Forward, null, 7);
        var buffer = new char[Chunk];
        Array.Fill(buffer, 'b');
        for (long from = 0; from < empty; from += Chunk) stream.Feed(buffer.AsSpan(0, (int)Math.Min(Chunk, empty - from)), ref sink);
        stream.Feed("aaab", ref sink);
        stream.Finish(ref sink);
        TestContext.Out.WriteLine($"S34-REPORT definition=chain-far offset=7 starts={sink.Count} consumed={stream.Consumed} tail={string.Join(' ', tail)}");
        Assert.That(stream.Consumed, Is.EqualTo(empty + 4));
        Assert.That(sink.Count, Is.EqualTo(empty + 4), "one event per start");
        long first = 7 + empty;
        Assert.That(tail.TakeLast(4), Is.EqualTo(new[] { new MsEvent(first, 3, 3, n), new MsEvent(first + 1, 2, 2, n), new MsEvent(first + 2, 1, 1, n), new MsEvent(first + 3, 0, 0, -1) }));
        Assert.That(tail.TakeLast(4).Select(e => e.QueryStart).Min(), Is.GreaterThan(TwoTo31));
    }

    /// <summary>Counts the events and keeps those whose start is at or above a bound.</summary>
    private sealed class FarSinkState
    {
        internal long Count;
    }

    private readonly struct FarSink(List<MsEvent> kept, long keepFrom) : IMatchingStatisticsSink
    {
        private readonly FarSinkState _state = new();

        internal long Count => _state.Count;

        public void Add(long queryStart, long length, long lo, long hi)
        {
            _state.Count++;
            if (queryStart >= keepFrom + 7) kept.Add(new MsEvent(queryStart, length, lo, hi));
        }
    }
}
