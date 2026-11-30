using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Fuzz;
using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Esa.Tests.Views;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.Navigation;

/// <summary>
/// Work package S2.5c, two gaps of the audit of S2.5: the navigator of the generic algorithms over an index that the 32-bit navigator does not serve (<see cref="EsaNavigatorWide"/>: the leaves of a node and the first leaf of the root,
/// mutants A04, A06, A07) and the left extension of a locus (<see cref="EsaSuffixIndex.TryExtendLeft"/>, mutants X06, X07), which the tests of S2.5 compared with the same operation of the index in memory, that is, with the same code.
/// Here the navigator is compared with the 32-bit navigator of S1 and the extension with the definition (the rank interval of the longer string by a scan of the suffix array, its depth bound by a scan of the LCP array).
/// </summary>
[TestFixture]
public unsafe class WideNavigatorGapTests
{
    public static IEnumerable<string> Texts()
    {
        yield return "mississippi";
        yield return "abracadabraabracadabra";
        yield return "aaaaaaaaaaaa";
        yield return "ababababab";
        yield return "banana";
        yield return StringFamilies.RandomDna(60, 41);
        string block = StringFamilies.RandomDna(8, 42);
        yield return StringFamilies.RandomDna(14, 43) + block + StringFamilies.RandomDna(9, 44) + block + new string('A', 11);
    }

    private static List<EsaNode> Nodes(EsaIndex index, string text)
    {
        EsaNavigator nav = index.CreateNavigator();
        var all = new List<EsaNode> { nav.Root };
        all.AddRange(SuffixLinkChecks.AllNodes(nav, text).Select(t => t.Node));
        return all;
    }

    // ------------------------------------------------------------------------------------------ EsaNavigatorWide

    [Test]
    public void TheLeavesOfEveryNode_AndTheFirstLeafOfTheRoot_AreThoseOfTheShortNavigator([ValueSource(nameof(Texts))] string text)
    {
        EsaIndex index = EsaIndex.Build(text);
        EsaNavigator shortNav = index.CreateNavigator();
        var wide = new EsaNavigatorWide(index);
        foreach (EsaNode node in Nodes(index, text))
        {
            var expected = new List<int>();
            shortNav.CollectLeaves(node, 0, expected);
            var actual = new List<int>();
            wide.CollectLeaves(node, 0, actual);
            Assert.That(actual, Is.EqualTo(expected), $"'{text}' leaves of {node}");
            Assert.That(wide.FindAnyLeafPosition(node, 0), Is.EqualTo(shortNav.FindAnyLeafPosition(node, 0)), $"'{text}' first leaf of {node}");
        }
        var all = new List<int>();
        wide.CollectLeaves(wide.Root, 0, all);
        Assert.That(all.Order(), Is.EqualTo(Enumerable.Range(0, text.Length)), "the leaves of the root are every position of the text once, and the empty suffix is none of them");
    }

    [Test]
    public void ASuffixArrayEntryThatIsNoPosition_IsRefused_NotHandedToTheGenericAlgorithms([Values(0, 1, 2)] int valueKind)
    {
        const string text = "mississippimississippi";
        int n = text.Length;
        int alt = valueKind switch { 0 => n, 1 => n + 1, _ => int.MaxValue }; // n is the empty suffix: no leaf holds it
        EsaIndex index = EsaIndex.Build(text);
        var wide = new EsaNavigatorWide(index);
        int[] sa = index.SuffixArray;
        for (int rank = 1; rank <= n; rank++)
        {
            int truth = sa[rank];
            sa[rank] = alt;
            try
            {
                Assert.That(() => wide.CollectLeaves(wide.Root, 0, new List<int>()), Throws.TypeOf<InvalidDataException>(), $"SA[{rank}] = {alt}");
                if (rank == 1) Assert.That(() => wide.FindAnyLeafPosition(wide.Root, 0), Throws.TypeOf<InvalidDataException>(), "the first leaf");
            }
            finally
            {
                sa[rank] = truth;
            }
        }
    }

    // ------------------------------------------------------------------------------------------ TryExtendLeft

    [Test]
    public void TheLeftExtension_OfEveryNode_ByEverySymbol_IsTheLocusOfTheLongerString([ValueSource(nameof(Texts))] string text)
    {
        EsaIndex index = EsaIndex.Build(text);
        var idx = new EsaSuffixIndex(index);
        int n = text.Length;
        int[] sa = index.SuffixArray;
        int[] lcp = index.Lcp.ToArray();
        int extended = 0;
        foreach (IndexLocus node in WideNavigationTests.Nodes(idx).Where(x => x.Length >= 1 && x.Length <= n - sa[x.Lo]))
        {
            string label = text.Substring(sa[node.Lo], (int)node.Length);
            foreach (char c in text.Distinct().Append('z'))
            {
                string longer = c + label;
                int lo = -1, hi = -1;
                for (int rank = 1; rank <= n; rank++)
                {
                    if (string.CompareOrdinal(text, sa[rank], longer, 0, longer.Length) != 0 || sa[rank] + longer.Length > n) continue;
                    if (lo < 0) lo = rank;
                    hi = rank;
                }
                bool found = idx.TryExtendLeft(node, c, out IndexLocus result);
                Assert.That(found, Is.EqualTo(lo >= 0), $"'{text}' {node} extended by '{c}'");
                if (lo < 0) continue;
                long aux = lo == hi ? n - sa[lo] + 1 : lcp[(lo + 1)..(hi + 1)].Min();
                Assert.That(result, Is.EqualTo(new IndexLocus(lo, hi, node.Length + 1, aux)), $"'{text}' {node} extended by '{c}': '{longer}'");
                extended++;
            }
        }
        Assert.That(extended, Is.GreaterThan(0));
    }

    // ------------------------------------------------------------------------------------------ which navigator serves an index

    [Test]
    public void AnIndexWhoseSuffixArrayHas4ByteEntriesAndWhoseChildTableHasBridgedCells_IsNotServedByTheShortNavigator()
    {
        // the selection is made once per index (EsaIndex.IsNarrow): the 32-bit forms must all be there. A table of cells that the 32-bit members cannot read (here: 5-byte cells over a suffix array of 4-byte entries, which no container
        // holds and a set of views can) is not narrow; the clause is the one that a text whose child table alone is wide would need
        const string text = "mississippimississippi";
        LcpChildCase c = LcpChildCase.Of(text);
        using ViewImage w4 = ViewImage.Of(c, 4, LcpKind.U32);
        using ViewImage w5 = ViewImage.Of(c, 5, LcpKind.U32);
        byte[] packed = new byte[PackedTextFormat.TotalBytes(c.N, c.Bits)];
        PackedTextFormat.PackInto(c.Symbols, c.Bits, packed);
        using var textImage = new GuardedImage(packed, flush: true);
        var reader = MappedTextReader.FromMemory(textImage.Data, packed.Length, c.N, c.Bits);
        EsaText etext = EsaText.FromPacked(reader, [.. text.Distinct().Order()], c.N);
        CompactLcp lcp = CompactLcp.FromMapped(LcpKind.U32, c.N + 1, w4.LcpBasePointer, (uint*)w4.PairsPointer, w4.Pairs.Count, isChecked: true);
        SaView sa = SaView.FromMapped(w4.SaPointer, c.N + 1, 4, true);
        ChildTable narrowChild = ChildTable.FromMapped(new MappedChild((int*)w4.ChildPointer, c.N + 1, lcp, true, false));
        ChildTable bridgedChild = ChildTable.FromMapped(MappedChild.FromMappedWide(w5.ChildPointer, c.N + 1, 5, lcp, true, false));
        var search = new MappedSearch(WideSearcher.Create(new WideSections(true, 4, LcpKind.U32, false, w4.SaPointer, w4.ChildPointer, w4.LcpBasePointer, lcp, textImage.Data, c.Bits, c.N)), lcp, c.Bits);
        EsaIndex narrow = EsaIndex.FromViews(etext, sa, lcp, narrowChild, c.Index.Statistics, search, null);
        EsaIndex bridged = EsaIndex.FromViews(etext, sa, lcp, bridgedChild, c.Index.Statistics, search, null);
        Assert.That(narrow.IsNarrow, Is.True, "4-byte entries everywhere");
        Assert.That(bridged.IsNarrow, Is.False, "a child table that the 32-bit members bridge");
    }
}
