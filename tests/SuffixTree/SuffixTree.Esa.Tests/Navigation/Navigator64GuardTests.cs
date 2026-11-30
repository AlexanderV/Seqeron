using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.Navigation;

/// <summary>
/// Work package S2.5c, the long navigator (<see cref="EsaNavigator64"/>) over cells and a suffix array that the test owns: the children of a leaf, the number of children handed out, and every consistency check of the child table at
/// its limit (mutants N01, N07, N08, N11 - N16 of <c>make_s25_mutants.py</c>; a boundary-only mutant is killed only by a test that passes the guard at exactly the limit). The tables are scripted: the first l-index of an interval, the next
/// l-index after one, the depth at an l-index; an unscripted read is a failure of the test.
/// </summary>
[TestFixture]
public class Navigator64GuardTests
{
    private sealed class Letters(string text) : ILetters
    {
        public int At(long position) => text[(int)position];
    }

    private sealed class Sa(long[] values) : PosSource
    {
        internal override long Count => values.Length;

        internal override long this[long index] => values[index];
    }

    /// <summary>A child table that says what the test says.</summary>
    private sealed class ScriptedCells : IWideCells
    {
        private readonly Dictionary<(long, long, bool), long> _first = [];
        private readonly Dictionary<(long, long), long> _next = [];
        private readonly Dictionary<long, long> _depth = [];

        internal ScriptedCells First(long lb, long rb, bool lastChild, long answer)
        {
            _first[(lb, rb, lastChild)] = answer;
            return this;
        }

        internal ScriptedCells Next(long k, long rb, long answer)
        {
            _next[(k, rb)] = answer;
            return this;
        }

        internal ScriptedCells Depth(long k, long answer)
        {
            _depth[k] = answer;
            return this;
        }

        public long First(long lb, long rb, bool lastChild) => _first.TryGetValue((lb, rb, lastChild), out long v) ? v : throw new InvalidOperationException($"First({lb}, {rb}, {lastChild}) is not scripted");

        public long Next(long k, long rb) => _next.TryGetValue((k, rb), out long v) ? v : throw new InvalidOperationException($"Next({k}, {rb}) is not scripted");

        public long Depth(long first) => _depth.TryGetValue(first, out long v) ? v : throw new InvalidOperationException($"Depth({first}) is not scripted");
    }

    private const string Text = "abcabcabca"; // n = 10; the suffix array is made up (the test never builds the tree of this text)

    private static EsaNavigator64 Navigator(long[] sa, ScriptedCells cells) => new(Text.Length, new Sa(sa), cells, new Letters(Text), () => throw new NotSupportedException("no pack"), mapped: true);

    private static long[] SaOf(params long[] ranks) => ranks;

    private static readonly EsaNode64 Root = new(0, 5, 0, 0, 10, true);

    // ------------------------------------------------------------------------------------------ the answers over an index

    public static IEnumerable<string> Texts()
    {
        yield return "mississippi";
        yield return "abracadabraabracadabra";
        yield return "aaaaaaaaaaaa";
        yield return "banana";
        yield return "a";
        yield return StringFamilies.RandomDna(50, 31);
    }

    [Test]
    public void ALeaf_HasNoChild_ForAnyKey_AndNoChildrenToCount([ValueSource(nameof(Texts))] string text)
    {
        EsaIndex index = EsaIndex.Build(text);
        var nav = new EsaNavigator64(index);
        EsaNavigator shortNav = index.CreateNavigator();
        int leaves = 0;
        foreach (EsaNode leaf in SuffixLinkChecks.AllNodes(shortNav, text).Select(t => t.Node).Where(n => n.IsLeaf))
        {
            EsaNode64 leaf64 = EsaNode64.Of(leaf);
            foreach (int key in text.Distinct().Select(ch => (int)ch).Append(-1))
            {
                Assert.That(nav.TryChild(leaf64, key, out EsaNode64 child), Is.False, $"'{text}' leaf {leaf} key {key}");
                Assert.That(child, Is.EqualTo(EsaNode64.Null));
            }
            var sink = new CountSink();
            Assert.That(nav.Children(leaf64, ref sink), Is.Zero, $"'{text}' leaf {leaf}");
            Assert.That(sink.Count, Is.Zero);
            leaves++;
        }
        Assert.That(leaves, Is.GreaterThan(0));
    }

    [Test]
    public void TheNumberOfChildren_IsTheNumberOfChildrenHandedOut_AndEqualsThatOfTheShortNavigator([ValueSource(nameof(Texts))] string text)
    {
        EsaIndex index = EsaIndex.Build(text);
        var nav = new EsaNavigator64(index);
        EsaNavigator shortNav = index.CreateNavigator();
        var kids = new List<EsaNode>();
        var all = new List<EsaNode> { shortNav.Root };
        all.AddRange(SuffixLinkChecks.AllNodes(shortNav, text).Select(t => t.Node));
        foreach (EsaNode node in all)
        {
            shortNav.GetChildren(node, kids);
            var list = new List<EsaNode64>();
            var sink = new ListSink(list);
            int count = nav.Children(EsaNode64.Of(node), ref sink);
            Assert.That(count, Is.EqualTo(kids.Count), $"'{text}' children of {node}");
            Assert.That(list, Is.EqualTo(kids.Select(k => EsaNode64.Of(k))), $"'{text}' children of {node}");
            var counter = new CountSink();
            Assert.That(nav.Children(EsaNode64.Of(node), ref counter), Is.EqualTo(kids.Count));
            Assert.That(counter.Count, Is.EqualTo(kids.Count), "the sink saw every child once");
            foreach (EsaNode kid in kids)
            {
                Assert.That(nav.TryChild(EsaNode64.Of(node), text.Length > kid.Pos + node.Depth ? text[kid.Pos + node.Depth] : -1, out EsaNode64 found), Is.True, $"'{text}' child {kid} of {node}");
                Assert.That(found, Is.EqualTo(EsaNode64.Of(kid)));
            }
        }
    }

    // ------------------------------------------------------------------------------------------ the guards of the child table, at their limits

    [Test]
    public void AChildWhoseFirstLIndexIsItsOwnLeftBound_IsRefused()
    {
        // the root [0..5] has the children [0..2] and [3..5]; the table says that the first l-index of [0..2] is 0 (it must be above the left bound)
        var cells = new ScriptedCells().First(0, 5, true, 3).Next(3, 5, -1).First(0, 2, false, 0).Depth(0, 2).First(3, 5, true, 4).Depth(4, 3);
        EsaNavigator64 nav = Navigator(SaOf(0, 3, 6, 1, 4, 7, 2, 5, 8, 9, 10), cells);
        var sink = new CountSink();
        Assert.That(() => nav.Children(Root, ref sink), Throws.TypeOf<InvalidDataException>());
        Assert.That(() => nav.TryChild(Root, 'a', out _), Throws.TypeOf<InvalidDataException>());
    }

    [Test]
    public void AChildWhoseDepthIsTheDepthOfItsParent_IsRefused()
    {
        var cells = new ScriptedCells().First(0, 5, true, 3).Next(3, 5, -1).First(0, 2, false, 1).Depth(1, 0).First(3, 5, true, 4).Depth(4, 3);
        EsaNavigator64 nav = Navigator(SaOf(0, 3, 6, 1, 4, 7, 2, 5, 8, 9, 10), cells);
        var sink = new CountSink();
        Assert.That(() => nav.Children(Root, ref sink), Throws.TypeOf<InvalidDataException>(), "an edge of length 0");
    }

    [Test]
    public void ALeafWhoseSuffixIsAsLongAsTheDepthOfItsParent_IsRefused()
    {
        // the node [0..1] of depth 4 has two leaves; the first one holds the suffix at position 7: 10 - 7 + 1 = 4 symbols, the depth of the parent: no edge
        var parent = new EsaNode64(0, 1, 4, 2, 3, true);
        var cells = new ScriptedCells().First(0, 1, true, 1).Next(1, 1, -1);
        EsaNavigator64 nav = Navigator(SaOf(7, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0), cells);
        var sink = new CountSink();
        Assert.That(() => nav.Children(parent, ref sink), Throws.TypeOf<InvalidDataException>());
        // one more symbol and it is a leaf
        EsaNavigator64 ok = Navigator(SaOf(6, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0), cells);
        var okSink = new CountSink();
        Assert.That(ok.Children(parent, ref okSink), Is.EqualTo(2));
    }

    [Test]
    public void ABoundaryEqualToThePreviousOne_IsRefused_EvenWhenTheKeyIsNotThere()
    {
        // the table says that the first boundary of the root is rank 0 itself; the first child would start at 0 and end at -1. A key below every symbol (the terminator) is answered "no child" by the walk
        // as soon as it has read the first symbol, but the table is damaged and the walk says so before it reads any symbol
        var cells = new ScriptedCells().First(0, 5, true, 0).Next(0, 5, -1);
        EsaNavigator64 nav = Navigator(SaOf(0, 3, 6, 1, 4, 7, 2, 5, 8, 9, 10), cells);
        Assert.That(() => nav.TryChild(Root, -1, out _), Throws.TypeOf<InvalidDataException>());
    }

    [Test]
    public void ABoundaryOneAboveTheRightBound_IsRefused_EvenWhenTheFirstChildIsTheOneThatWasAskedFor()
    {
        // the first boundary is 6 for the interval [0..5]: the first child would be [0..5] and look right (its own l-index is scripted), the table is damaged
        long[] sa = SaOf(0, 3, 6, 1, 4, 7, 2, 5, 8, 9, 10);
        var cells = new ScriptedCells().First(0, 5, true, 6).Next(6, 5, -1).First(0, 5, false, 2).Depth(2, 1);
        EsaNavigator64 nav = Navigator(sa, cells);
        int key = Text[(int)sa[0]]; // the symbol of the first child at depth 0
        Assert.That(() => nav.TryChild(Root, key, out _), Throws.TypeOf<InvalidDataException>());
    }

    [Test]
    public void ABoundaryAtTheRightBound_IsAccepted_TheLastChildIsTheLeafAtTheRightBound()
    {
        // the control of the two tests above: the boundary may be the right bound itself (the last child is then a single rank)
        long[] sa = SaOf(0, 3, 6, 1, 4, 7, 2, 5, 8, 9, 10);
        var cells = new ScriptedCells().First(0, 5, true, 5).Next(5, 5, -1).First(0, 4, false, 2).Depth(2, 1);
        EsaNavigator64 nav = Navigator(sa, cells);
        var list = new List<EsaNode64>();
        var sink = new ListSink(list);
        Assert.That(nav.Children(Root, ref sink), Is.EqualTo(2));
        Assert.That(list[0].Lb, Is.EqualTo(0));
        Assert.That(list[0].Rb, Is.EqualTo(4));
        Assert.That(list[1].Lb, Is.EqualTo(5));
        Assert.That(list[1].Rb, Is.EqualTo(5));
    }
}
