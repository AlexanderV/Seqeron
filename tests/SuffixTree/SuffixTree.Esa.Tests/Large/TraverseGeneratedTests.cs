using System.Diagnostics;
using System.Globalization;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.Tree;

namespace SuffixTree.Esa.Tests.Large;

/// <summary>The sources of the 64-bit traversal over the generated sections of a closed-form text: no build, no container, no memory at any n.</summary>
internal sealed record TraverseSources(PosSource Sa, IWideCells Cells, ILetters Letters, long N);

/// <summary>Builds <see cref="TraverseSources"/> of a closed form; <c>fast</c> uses the readers of <see cref="PowerReaders"/> for <c>a^n</c> (a few instructions a read), every other form the general generated readers (60 - 100 ns a read).</summary>
internal static class TraverseRig
{
    internal static TraverseSources Of(ClosedFormText f, bool fast)
    {
        long n = f.Length;
        if (fast && f is PowerOfA)
        {
            var cells = new WideCells<CheckedAccess, PowerReaders.Child, PowerReaders.Lcp>(new PowerReaders.Child(n), new PowerReaders.Lcp(n), GenDescent.Lcp64(f), tagged: false, n);
            return new TraverseSources(PosSource.Of(new PowerReaders.Sa(n)), cells, new GenLetters(f), n);
        }

        IWideCells general = new WideCells<CheckedAccess, PosGen<W5>, PosGen<W8>>(new PosGen<W5>(f, GenSection.ChildPacked), new PosGen<W8>(f, GenSection.LcpBase), GenDescent.Lcp64(f), tagged: false, n);
        return new TraverseSources(PosSource.Of(new PosGen<W5>(f, GenSection.Sa)), general, new GenLetters(f), n);
    }
}

/// <summary>The numbers of a whole tree, counted without storing an event (the traversal of 4 x 10^9 nodes cannot hash lines).</summary>
internal sealed class CountingLongVisitor(long textLength) : IWideTreeVisitor
{
    internal long Nodes, Leaves, Internal, Deepest, EdgeSum, Enters, Exits;

    public void VisitNode(long startIndex, long endIndex, long leafCount, long childCount, long depth)
    {
        Nodes++;
        if (endIndex == -1)
        {
            Leaves++;
            EdgeSum += textLength - startIndex + 1;
            return;
        }

        Internal++;
        EdgeSum += endIndex - startIndex;
        long stringDepth = depth + (endIndex - startIndex);
        if (stringDepth > Deepest) Deepest = stringDepth;
    }

    public void EnterBranch(int key) => Enters++;

    public void ExitBranch() => Exits++;

    internal (long, long, long, long, long, long, long) Summary => (Nodes, Leaves, Internal, Deepest, EdgeSum, Enters, Exits);
}

/// <summary>The walk by the children of the long navigator over generated sources: the oracle of the 64-bit traversal at any n. A stack of the pending siblings (the children are pushed in reverse, so that the first child is walked first and a chain whose deep child is the last holds a few entries).</summary>
internal static class GeneratedWalk
{
    private struct ReverseSink(List<EsaNode64> into) : IChildSink
    {
        public readonly void Add(in EsaNode64 child) => into.Add(child);
    }

    internal static (long Nodes, long Leaves, long Internal, long Deepest, long EdgeSum, long PeakStack) Run(TraverseSources s)
    {
        var nav = new EsaNavigator64(s.N, s.Sa, s.Cells, s.Letters, () => throw new NotSupportedException("the walk does not need the pack"), mapped: true);
        var stack = new Stack<EsaNode64>();
        stack.Push(nav.Root);
        var kids = new List<EsaNode64>(64);
        long nodes = 0, leaves = 0, internalNodes = 0, deepest = 0, edges = 0, peak = 1;
        while (stack.Count > 0)
        {
            EsaNode64 node = stack.Pop();
            nodes++;
            edges += node.EdgeLength;
            if (node.IsLeaf)
            {
                leaves++;
                continue;
            }

            internalNodes++;
            if (node.Depth > deepest) deepest = node.Depth;
            kids.Clear();
            var sink = new ReverseSink(kids);
            nav.Children(in node, ref sink);
            for (int i = kids.Count - 1; i >= 0; i--) stack.Push(kids[i]);
            if (stack.Count > peak) peak = stack.Count;
        }

        return (nodes, leaves, internalNodes, deepest, edges, peak);
    }
}

/// <summary>
/// Work package S2.18, row T3, the small half (the default set): the 64-bit traversal over the generated readers of the closed forms <c>a^n</c>, <c>(ab)^m</c> and <c>(a^k b)*</c>, at sizes where the text can also be built, equals the closed form, the walk by the
/// children of the long navigator, and the 32-bit traversal of the index that is built from the same text (the sequence of events, hashed).
/// </summary>
[TestFixture]
public class TraverseGeneratedSelfTests
{
    internal static IEnumerable<ClosedFormText> Forms()
    {
        foreach (long n in new long[] { 1, 2, 3, 4, 5, 10, 31, 100, 1000, 4097 }) yield return new PowerOfA(n);
        foreach (long m in new long[] { 1, 2, 3, 8, 50, 700, 2000 }) yield return PeriodicAkB.AbRepeat(m);
        foreach ((long n, long k) in new[] { (7L, 2L), (50L, 3L), (500L, 7L), (999L, 30L), (3000L, 100L), (4000L, 1000L), (1500L, 2000L), (5000L, 63L) }) yield return new PeriodicAkB(n, k);
    }

    [Test]
    public void TheGeneratedTraversal_EqualsTheClosedForm_TheWalk_AndTheNarrowTraversalOfTheBuiltIndex()
    {
        int cells = 0;
        long nodes = 0;
        foreach (ClosedFormText f in Forms())
            foreach (bool fast in new[] { false, true })
            {
                if (fast && f is not PowerOfA) continue;
                TraverseSources s = TraverseRig.Of(f, fast);
                var stats = new EventStats(f.Length);
                WideTraversalReport report = WideTraversal.Run(s.N, s.Sa, s.Cells, s.Letters, mapped: true, new LongStatsVisitor(stats));
                (long wNodes, long wLeaves, long wInternal, long wDeepest, long wEdges, _) = GeneratedWalk.Run(s);
                string context = $"{f.Name} ({(fast ? "fast" : "general")} readers)";

                Assert.That(stats.Nodes, Is.EqualTo(f.NodeCount), $"{context}: nodes = the closed form");
                Assert.That(stats.Leaves, Is.EqualTo(f.Length + 1), $"{context}: leaves");
                Assert.That(stats.Internal, Is.EqualTo(f.InternalCount + 1), $"{context}: internal nodes with the root");
                Assert.That(stats.Deepest, Is.EqualTo(f.LrsDepth), $"{context}: the deepest internal node");
                Assert.That((stats.Nodes, stats.Leaves, stats.Internal, stats.Deepest, stats.EdgeSum), Is.EqualTo((wNodes, wLeaves, wInternal, wDeepest, wEdges)), $"{context}: the walk by the children");
                Assert.That(report.Leaves, Is.EqualTo(stats.Leaves));
                Assert.That(report.InternalNodes, Is.EqualTo(stats.Internal));

                string text = new([.. Enumerable.Range(0, (int)f.Length).Select(i => f.CharAt(i))]);
                var narrow = new EventStats(f.Length);
                EsaIndex.Build(text).Traverse(new IntStatsVisitor(narrow));
                Assert.That(stats.Sha256, Is.EqualTo(narrow.Sha256), $"{context}: the sequence of events is that of the 32-bit traversal of the built index");
                cells++;
                nodes += stats.Nodes;
            }

        TestContext.Out.WriteLine($"T3 (small): {cells} generated cells, {nodes:N0} nodes, the traversal equals the closed form, the walk and the 32-bit traversal of the built text");
        Assert.That(cells, Is.GreaterThanOrEqualTo(30));
    }

    [Test]
    public void ThePeakStackOfTheGeneratedChains_IsSmall()
    {
        foreach (ClosedFormText f in new ClosedFormText[] { new PowerOfA(100_000), PeriodicAkB.AbRepeat(50_000), new PeriodicAkB(100_000, 1000) })
        {
            TraverseSources s = TraverseRig.Of(f, true);
            WideTraversalReport report = WideTraversal.Run(s.N, s.Sa, s.Cells, s.Letters, true, new CountingLongVisitor(s.N));
            TestContext.Out.WriteLine($"T14: {f.Name}: {report.PeakOpenFrames} open frames");
            Assert.That(report.PeakOpenFrames, Is.LessThanOrEqualTo(f is PeriodicAkB { Period: > 2 } ? 2_000 : 4), f.Name);
        }
    }
}

/// <summary>
/// Work package S2.18, row T3, the large half (category <c>LargeTraverse</c>, explicit, NOT part of <c>Category=Large</c>: each cell is a pass over 4 x 10^9 or more generated nodes, minutes to an hour): the 64-bit traversal over the generated sections of
/// <c>a^n</c> at 2^31 + 10 and 2^32 + 10, of <c>(ab)^m</c> and of <c>(a^1000 b)*</c> at 2^31 + 10 symbols. No build and no container: the suffix array, the child table, the LCP array and the text are closed forms read through
/// <see cref="PosGen{TWidth}"/> (or <see cref="PowerReaders"/> for <c>a^n</c>). The counts are the closed form's and the walk's (the walk by the children of the long navigator over the same sources, a stack of the pending siblings).
/// Run by hand: <c>dotnet test ... --filter Category=LargeTraverse</c>.
/// </summary>
[TestFixture]
[Category("LargeTraverse")]
[Explicit("Heavy: minutes to an hour per cell over 4 x 10^9 generated nodes; run with --filter Category=LargeTraverse (see tests/SuffixTree/SuffixTree.Esa.Tests/Large/README.md)")]
public class TraverseGeneratedLargeTests : LargeFixtureBase
{
    private const long TwoTo31 = 1L << 31;
    private const long TwoTo32 = 1L << 32;

    private static void Cell(ClosedFormText f, bool fast, bool walk)
    {
        TraverseSources s = TraverseRig.Of(f, fast);
        var counts = new CountingLongVisitor(s.N);
        var clock = Stopwatch.StartNew();
        WideTraversalReport report = WideTraversal.Run(s.N, s.Sa, s.Cells, s.Letters, mapped: true, counts);
        double traverseSeconds = clock.Elapsed.TotalSeconds;
        string head = string.Create(CultureInfo.InvariantCulture, $"T3 {f.Name}: traversal {counts.Nodes:N0} nodes, {counts.Leaves:N0} leaves, {counts.Internal:N0} internal, deepest {counts.Deepest:N0}, edge sum {counts.EdgeSum:N0}, peak open frames {report.PeakOpenFrames}, ranks scanned {report.ScannedRanks:N0}, {traverseSeconds:F0} s");
        TestContext.Out.WriteLine(head);
        TestContext.Progress.WriteLine(head);

        Assert.That(counts.Nodes, Is.EqualTo(f.NodeCount), "nodes = the closed form");
        Assert.That(counts.Leaves, Is.EqualTo(f.Length + 1), "leaves = n + 1");
        Assert.That(counts.Internal, Is.EqualTo(f.InternalCount + 1), "internal nodes with the root");
        Assert.That(counts.Deepest, Is.EqualTo(f.LrsDepth), "the deepest internal node = the longest repeated substring");
        Assert.That(counts.Enters, Is.EqualTo(counts.Nodes - 1));
        Assert.That(counts.Exits, Is.EqualTo(counts.Enters));
        if (!walk) return;

        clock.Restart();
        (long nodes, long leaves, long internalNodes, long deepest, long edges, long peak) = GeneratedWalk.Run(s);
        string tail = string.Create(CultureInfo.InvariantCulture, $"T3 {f.Name}: walk by the children {nodes:N0} nodes, {leaves:N0} leaves, {internalNodes:N0} internal, deepest {deepest:N0}, edge sum {edges:N0}, peak stack {peak}, {clock.Elapsed.TotalSeconds:F0} s");
        TestContext.Out.WriteLine(tail);
        TestContext.Progress.WriteLine(tail);
        Assert.That((nodes, leaves, internalNodes, deepest, edges), Is.EqualTo((counts.Nodes, counts.Leaves, counts.Internal, counts.Deepest, counts.EdgeSum)), "the walk by the children equals the traversal");
    }

    [Test]
    public void PowerOfA_AtTwoTo31Plus10() => Cell(new PowerOfA(TwoTo31 + 10), fast: true, walk: true);

    [Test]
    public void PowerOfA_AtTwoTo32Plus10() => Cell(new PowerOfA(TwoTo32 + 10), fast: true, walk: true);

    [Test]
    public void AbRepeat_AtTwoTo31Plus10() => Cell(new PeriodicAkB(TwoTo31 + 10, 1), fast: false, walk: true);

    [Test]
    public void PeriodicA1000B_AtTwoTo31Plus10() => Cell(new PeriodicAkB(TwoTo31 + 10, 1000), fast: false, walk: true);
}
