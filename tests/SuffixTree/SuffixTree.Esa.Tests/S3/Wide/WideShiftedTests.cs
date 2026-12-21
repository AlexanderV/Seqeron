namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>A navigator that presents every text position of an index shifted by a constant above 2^32 (a text position, a leaf, an occurrence), so that the default stage reaches the part of the engine that holds a text position wider than 32 bits.</summary>
internal readonly struct ShiftedNavigator(NarrowWideNavigator inner, long shift) : IWideNavigator<EsaNode>
{
    private struct Collect(List<long> list) : ILeafVisitor
    {
        public readonly void Leaf(long position) => list.Add(position);
    }

    public EsaNode Root => inner.Root;

    public EsaNode NullNode => inner.NullNode;

    public bool IsNull(EsaNode node) => inner.IsNull(node);

    public bool IsRoot(EsaNode node) => inner.IsRoot(node);

    public int TextAt(long position) => inner.TextAt(position - shift);

    public int GetEdgeSymbol(EsaNode node, long offset) => inner.GetEdgeSymbol(node, offset);

    public long LengthOf(EsaNode node) => inner.LengthOf(node);

    public EsaNode GetSuffixLink(EsaNode node) => inner.GetSuffixLink(node);

    public bool TryGetChild(EsaNode node, int key, out EsaNode child) => inner.TryGetChild(node, key, out child);

    public void GetChildren(EsaNode node, List<EsaNode> children) => inner.GetChildren(node, children);

    public void VisitLeaves<TVisitor>(EsaNode node, ref TVisitor visitor)
        where TVisitor : struct, ILeafVisitor
    {
        var leaves = new List<long>();
        var collect = new Collect(leaves);
        inner.VisitLeaves(node, ref collect);
        foreach (long p in leaves) visitor.Leaf(p + shift);
    }

    public long FindAnyLeafPosition(EsaNode node) => inner.FindAnyLeafPosition(node) is var p && p >= 0 ? p + shift : p;

    public long OccurrenceOf(EsaNode node) => inner.OccurrenceOf(node) + shift;

    public long LeafCount(EsaNode node) => inner.LeafCount(node);
}

/// <summary>
/// S3.3, registered row R7 (the narrowing mutants): the engine over a navigator whose positions are above 2^33 gives the answers of the `int` code shifted by that constant: MEM in both orders, MUM, the anchors and the longest common
/// substring, one call and chunks. A text position that is held in an `int` anywhere in the engine fails here in the default stage, where the `Large` fixtures need minutes.
/// </summary>
[TestFixture]
public class WideShiftedTests
{
    private const long Shift = (1L << 33) + 7;

    private static List<WideMatch> Shifted(List<WideMatch> l) => [.. l.Select(m => m with { PositionInText = m.PositionInText + Shift })];

    [Test]
    public void TheEngine_OverPositionsAboveTwoToThe33_EqualsTheIntCodeShifted()
    {
        var tallies = new Tallies();
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, 800, 80, 70))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            var nav = new ShiftedNavigator(WideNavigators.Narrow(tree.Index), Shift);
            ReadOnlySpan<char> q = c.Query;

            var mem = new ListSink([]);
            WideEngine.Mem<EsaNode, ShiftedNavigator, SpanQuery, ListSink>(ref nav, new SpanQuery(q), c.MinLength, MatchOrder.TextPosition, ref mem);
            Tally t = tallies.Of("shifted-mem");
            t.Count(1, 1, mem.List.Count);
            if (WideRun.Diff(Shifted(WideRun.IntMem(tree, c.Query, c.MinLength)), mem.List) is { } d1) t.Differ($"{c}: {d1}");

            foreach (MumUniqueness u in new[] { MumUniqueness.Both, MumUniqueness.Reference })
            {
                var mum = new ListSink([]);
                WideEngine.Mum<EsaNode, ShiftedNavigator, SpanQuery, ListSink>(ref nav, new SpanQuery(q), c.MinLength, u, ref mum);
                Tally tm = tallies.Of("shifted-mum");
                tm.Count(1, 1, mum.List.Count);
                if (WideRun.Diff(Shifted(WideRun.IntMum(tree, c.Query, c.MinLength, u)), mum.List) is { } d2) tm.Differ($"{c} {u}: {d2}");
            }

            var anchors = new ListSink([]);
            WideEngine.Anchors<EsaNode, ShiftedNavigator, SpanQuery, ListSink>(ref nav, new SpanQuery(q), c.MinLength, ref anchors);
            Tally ta = tallies.Of("shifted-anchors");
            ta.Count(1, 1, anchors.List.Count);
            if (WideRun.Diff(Shifted(WideRun.IntAnchors(tree, c.Query, c.MinLength)), anchors.List) is { } d3) ta.Differ($"{c}: {d3}");

            LcsSummary first = WideEngine.LcsFirst<EsaNode, ShiftedNavigator, SpanQuery>(ref nav, new SpanQuery(q));
            (string s, int inText, int inOther) = tree.LongestCommonSubstringInfo(c.Query);
            Tally tl = tallies.Of("shifted-lcs");
            tl.Count(1, 1, 3);
            if (first.Length != s.Length || (s.Length > 0 && (first.TextPosition != inText + Shift || first.QueryStart != inOther))) tl.Differ($"{c}: {first} against ({s.Length}, {inOther}, {inText} + shift)");
            var lcs = new LcsListSink([], []);
            if (first.Length > 0) WideEngine.LcsOccurrences<EsaNode, ShiftedNavigator, SpanQuery, LcsListSink>(ref nav, new SpanQuery(q), first.Length, ref lcs);
            List<(long Query, List<long> Text)> expected = WideRun.IntLcsEnds(tree, c.Query);
            bool ok = lcs.Ends.Count == expected.Count;
            for (int i = 0; ok && i < expected.Count; i++)
            {
                List<long> text = [.. lcs.Texts[i]];
                text.Sort();
                ok = lcs.Ends[i].Query == expected[i].Query && text.SequenceEqual(expected[i].Text.Select(p => p + Shift));
            }

            if (!ok) tl.Differ($"{c}: the occurrences of the longest common substrings");
        }

        tallies.Report("default", "shifted");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
    }

    [Test]
    public void TheStream_OverPositionsAboveTwoToThe33_ReadsTheMatchedPartFromTheShiftedText()
    {
        var tallies = new Tallies();
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, 400, 80, 70))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            foreach (int size in new[] { 1, 4, 9, 64 })
            {
                var nav = new ShiftedNavigator(WideNavigators.Narrow(tree.Index), Shift);
                foreach ((MatchKind kind, string name) in new[] { (MatchKind.MaximalExact, "mem"), (MatchKind.MaximalUnique, "mum"), (MatchKind.Anchors, "anchors") })
                {
                    var sink = new ListSink([]);
                    using MatchStream stream = MatchStream.CreateOver<EsaNode, ShiftedNavigator>(nav, null, kind, c.MinLength, MumUniqueness.Reference, MatchOrder.TextPosition, Strand.Forward, null, 0);
                    for (int from = 0; from < c.Query.Length; from += size) stream.Feed(c.Query.AsSpan(from, Math.Min(size, c.Query.Length - from)), ref sink);
                    stream.Finish(ref sink);
                    List<WideMatch> expected = kind switch
                    {
                        MatchKind.MaximalExact => WideRun.IntMem(tree, c.Query, c.MinLength),
                        MatchKind.MaximalUnique => WideRun.IntMum(tree, c.Query, c.MinLength, MumUniqueness.Reference),
                        _ => WideRun.IntAnchors(tree, c.Query, c.MinLength),
                    };
                    Tally t = tallies.Of("shifted-stream-" + name);
                    t.Count(1, 1, expected.Count);
                    if (WideRun.Diff(Shifted(expected), sink.List) is { } d) t.Differ($"{c} chunk={size}: {d}");
                }
            }
        }

        tallies.Report("default", "shifted");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
    }
}
