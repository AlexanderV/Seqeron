using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.Navigation;

/// <summary>
/// Work package S2.5c, the long kernel of the navigation pack (<see cref="EsaNavigationPack.SuffixLink(in EsaNode64)"/>, <see cref="EsaNavigationPack.Parent"/>, <see cref="EsaNavigationPack.Lcp"/>, <see cref="EsaNavigationPack.Lca"/>,
/// <see cref="EsaNavigationPack.Psi"/>) against independent oracles, and every guard of it at its limit. The mutant audit of S2.5 found that the tests of the pack compared a container with the index in memory, and both run the same long
/// kernel, so a mutant of the kernel was seen by nothing (mutants P01 - P08 and P70 - P80 were not run, P20 - P25, P30, P32, P35, P81, P82, P84, P85 and the limits of the guards survived). Here the oracles are the 32-bit kernel of S1 (the
/// link and the parent of every node of the tree, found through the navigator) and the definitions (Psi, Lcp, Lca by scans of the arrays), and the pack is made over sources (<see cref="EsaNavigationPack.FromSources"/>) whose arrays and
/// ranges the test owns, so that one entry of PSI, of the suffix array or one border of the ranges can be set to the value at the limit of a guard.
/// </summary>
[TestFixture]
public class LongKernelTests
{
    /// <summary>An array of longs as a source.</summary>
    private sealed class LongSource(long[] values) : PosSource
    {
        internal override long Count => values.Length;

        internal override long this[long index] => values[index];
    }

    /// <summary>The ranges of an LCP array by scans (the definition of the queries); with <paramref name="forced"/> the borders of every <c>Borders</c> call are the ones that the test says (a damaged pyramid).</summary>
    private sealed class BruteRanges(long[] lcp, (long Left, long Right, long LeftValue, long RightValue)? forced = null) : ILcpRanges
    {
        public long Length => lcp.Length;

        public int Fanout => 32;

        public long LevelBytes => 0;

        public long ValueAt(long rank) => lcp[rank];

        public long Min(long lo, long hi)
        {
            long m = long.MaxValue;
            for (long j = lo; j <= hi; j++) m = Math.Min(m, lcp[j]);
            return m;
        }

        public long PrevLess(long pos, long bound)
        {
            for (long j = Math.Min(pos, lcp.Length - 1); j >= 0; j--)
            {
                if (lcp[j] < bound) return j;
            }
            return -1;
        }

        public long NextLess(long pos, long bound)
        {
            for (long j = Math.Max(pos, 0); j < lcp.Length; j++)
            {
                if (lcp[j] < bound) return j;
            }
            return lcp.Length;
        }

        public void Borders(long a, long b, long t, out long left, out long right, out long leftValue, out long rightValue)
        {
            if (forced is { } f)
            {
                (left, right, leftValue, rightValue) = (f.Left, f.Right, f.LeftValue, f.RightValue);
                return;
            }
            left = PrevLess(a, t);
            right = NextLess(b + 1, t);
            leftValue = left >= 0 ? lcp[left] : -1;
            rightValue = right < lcp.Length ? lcp[right] : -1;
        }

        public void Dispose()
        {
        }
    }

    /// <summary>A text with its index in memory and the arrays of the pack as longs.</summary>
    private sealed class Model
    {
        internal Model(string text)
        {
            Text = text;
            Index = EsaIndex.Build(text);
            N = text.Length;
            int[] sa = Index.SuffixArray;
            Sa = [.. sa.Select(x => (long)x)];
            var isa = new int[N + 1];
            for (int rank = 0; rank <= N; rank++) isa[sa[rank]] = rank;
            Psi = new long[N + 1];
            for (int rank = 0; rank <= N; rank++) Psi[rank] = sa[rank] >= N ? 0 : isa[sa[rank] + 1];
            Lcp = [.. Index.Lcp.ToArray().Select(x => (long)x)];
        }

        internal string Text { get; }

        internal EsaIndex Index { get; }

        internal int N { get; }

        internal long[] Sa { get; }

        internal long[] Psi { get; }

        internal long[] Lcp { get; }

        /// <summary>The pack over (copies of) the arrays; the arrays given replace the true ones.</summary>
        internal EsaNavigationPack Pack(bool mapped, bool verify, ILcpRanges? ranges = null, long[]? sa = null, long[]? psi = null) =>
            EsaNavigationPack.FromSources(N, new LongSource(sa ?? Sa), new LongSource(psi ?? Psi), ranges ?? new BruteRanges(Lcp), mapped, verify);

        /// <summary>Every node of the tree below the root, with the root first, as the 32-bit navigator hands them out.</summary>
        internal List<EsaNode> Nodes()
        {
            EsaNavigator nav = Index.CreateNavigator();
            var all = new List<EsaNode> { nav.Root };
            all.AddRange(SuffixLinkChecks.AllNodes(nav, Text).Select(t => t.Node));
            return all;
        }
    }

    /// <summary>A sweep over a text of a few symbols may have nothing to sweep (a text of one symbol has no internal node); a longer text must.</summary>
    private static void AssertSwept(int swept, string text)
    {
        if (text.Length >= 6) Assert.That(swept, Is.GreaterThan(0), $"'{text}': the sweep did not run");
    }

    public static IEnumerable<string> Texts()
    {
        yield return "mississippi";
        yield return "abracadabraabracadabra";
        yield return "aaaaaaaaaaaa";
        yield return "ababababab";
        yield return "banana";
        yield return "a";
        yield return StringFamilies.RandomDna(40, 11);
        yield return "abbabbabaabbabbabaabbabbabaab";
        string block = StringFamilies.RandomDna(8, 12);
        yield return StringFamilies.RandomDna(14, 13) + block + StringFamilies.RandomDna(9, 14) + block + new string('A', 11);
    }

    /// <summary>The three kinds of pack over sources: not mapped (a test's own arrays), mapped with PSI trusted, mapped with PSI verified against the suffix array.</summary>
    public static IEnumerable<(bool Mapped, bool Verify)> Kinds()
    {
        yield return (false, false);
        yield return (true, false);
        yield return (true, true);
    }

    // ------------------------------------------------------------------------------------------ the oracles

    [Test]
    public void TheLongSuffixLink_OfEveryNodeAndLeaf_IsTheLinkOfTheShortKernel([ValueSource(nameof(Texts))] string text, [ValueSource(nameof(Kinds))] (bool Mapped, bool Verify) kind)
    {
        var m = new Model(text);
        EsaNavigationPack pack = m.Pack(kind.Mapped, kind.Verify);
        foreach (EsaNode node in m.Nodes())
        {
            EsaNode64 expected = EsaNode64.Of(m.Index.Navigation.SuffixLink(node));
            Assert.That(pack.SuffixLink(EsaNode64.Of(node)), Is.EqualTo(expected), $"'{text}' link of {node}");
        }
        Assert.Throws<ArgumentException>(() => pack.SuffixLink(EsaNode64.Null));
    }

    [Test]
    public void TheLongParent_OfEveryChild_IsTheNodeThatHasItAsAChild([ValueSource(nameof(Texts))] string text)
    {
        var m = new Model(text);
        EsaNavigationPack pack = m.Pack(mapped: true, verify: true);
        EsaNavigator nav = m.Index.CreateNavigator();
        var kids = new List<EsaNode>();
        int checkedChildren = 0;
        foreach (EsaNode parent in m.Nodes().Where(node => !node.IsLeaf))
        {
            nav.GetChildren(parent, kids);
            foreach (EsaNode child in kids)
            {
                Assert.That(pack.Parent(EsaNode64.Of(child)), Is.EqualTo(EsaNode64.Of(parent)), $"'{text}' parent of {child}");
                checkedChildren++;
            }
        }
        Assert.That(checkedChildren, Is.GreaterThan(0));
        Assert.Throws<ArgumentException>(() => pack.Parent(pack.Root64), "the root has no parent");
        Assert.Throws<ArgumentException>(() => pack.Parent(EsaNode64.Null));
    }

    [Test]
    public void TheLcpAndTheLca_OfEveryPairOfRanks_AreTheDefinition([ValueSource(nameof(Texts))] string text)
    {
        var m = new Model(text);
        EsaNavigationPack pack = m.Pack(mapped: true, verify: true);
        long n = m.N;
        for (long a = 0; a <= n; a++)
        {
            for (long b = 0; b <= n; b++)
            {
                long lo = Math.Min(a, b), hi = Math.Max(a, b);
                long expectedLcp = a == b ? n - m.Sa[a] : m.Lcp[(int)(lo + 1)..(int)(hi + 1)].Min();
                Assert.That(pack.Lcp(a, b), Is.EqualTo(expectedLcp), $"'{text}' Lcp({a}, {b})");
                (long, long, long) expectedLca;
                if (n == 0) expectedLca = (0, 0, 0);
                else if (a == b) expectedLca = (a, a, n - m.Sa[a] + 1);
                else if (expectedLcp == 0) expectedLca = (0, n, 0);
                else
                {
                    long left = lo;
                    while (m.Lcp[left] >= expectedLcp) left--;
                    long right = hi + 1;
                    while (right <= n && m.Lcp[right] >= expectedLcp) right++;
                    expectedLca = (left, right - 1, expectedLcp);
                }
                Assert.That(pack.Lca(a, b), Is.EqualTo(expectedLca), $"'{text}' Lca({a}, {b})");
            }
        }
    }

    [Test]
    public void TheLcaOfTheEmptyText_IsTheRootAndItsLcpIsZero()
    {
        var m = new Model(string.Empty);
        foreach (EsaNavigationPack pack in new[] { m.Pack(mapped: true, verify: true), m.Index.Navigation })
        {
            Assert.That(pack.Lca(0, 0), Is.EqualTo((0L, 0L, 0L)));
            Assert.That(pack.Lcp(0, 0), Is.EqualTo(0L));
        }
    }

    [Test]
    public void ThePsi_OfEveryRank_IsTheDefinition_FromTheSectionAndFromTheInverseSuffixArray([ValueSource(nameof(Texts))] string text)
    {
        var m = new Model(text);
        EsaNavigationPack memory = m.Index.Navigation; // no PSI section: ISA[SA[rank] + 1]
        EsaNavigationPack sections = m.Pack(mapped: true, verify: true);
        for (long rank = 0; rank <= m.N; rank++)
        {
            Assert.That(memory.Psi(rank, "the test"), Is.EqualTo(m.Psi[rank]), $"'{text}' Psi({rank}) from the inverse suffix array");
            Assert.That(sections.Psi(rank, "the test"), Is.EqualTo(m.Psi[rank]), $"'{text}' Psi({rank}) from the section");
        }
        Assert.That(memory.Psi(0, "the test"), Is.Zero, "the empty suffix has no successor: PSI of rank 0 is 0, and the suffix array holds n there");
        Assert.Throws<ArgumentOutOfRangeException>(() => memory.Psi(m.N + 1, "the test"), "a rank above n of an index in memory is the caller's error");
        Assert.Throws<InvalidDataException>(() => sections.Psi(m.N + 1, "the test"), "a rank above n of a container is damage");
    }

    [Test]
    public void APackOverSources_IsLinkable_AndHasNoInverseSuffixArrayToBuild()
    {
        var m = new Model("mississippi");
        EsaNavigationPack pack = m.Pack(mapped: true, verify: true);
        Assert.That(pack.IsLinkable, Is.True, "the long kernel links whatever the pack holds");
        Assert.That(pack.UsesPsi, Is.True);
    }

    // ------------------------------------------------------------------------------------------ the damaged PSI

    private static IEnumerable<EsaNode> InternalNodesWithALink(Model m) => m.Nodes().Where(node => node.Lb < node.Rb && node.Depth >= 2);

    [Test]
    public void APsiEntryThatIsNotTheRankOfTheNextSuffix_OfTheLeftOrTheRightBound_IsRefused_WhenVerified([ValueSource(nameof(Texts))] string text)
    {
        var m = new Model(text);
        long[] psi = (long[])m.Psi.Clone();
        EsaNavigationPack pack = m.Pack(mapped: true, verify: true, psi: psi);
        int swept = 0;
        foreach (EsaNode node in InternalNodesWithALink(m))
        {
            EsaNode64 node64 = EsaNode64.Of(node);
            foreach (long bound in new[] { node.Lb, node.Rb })
            {
                long truth = psi[bound];
                for (long alt = 0; alt <= m.N; alt++)
                {
                    if (alt == truth) continue;
                    psi[bound] = alt;
                    try
                    {
                        Assert.That(() => pack.SuffixLink(node64), Throws.TypeOf<InvalidDataException>(), $"'{text}' PSI[{bound}] = {alt} instead of {truth}, node {node}");
                    }
                    finally
                    {
                        psi[bound] = truth;
                    }
                    swept++;
                }
            }
        }
        AssertSwept(swept, text);
    }

    [Test]
    public void APsiRankThatIsNotTheRankOfTheNextSuffix_OfALeaf_IsRefused_WhenVerified([ValueSource(nameof(Texts))] string text)
    {
        var m = new Model(text);
        long[] psi = (long[])m.Psi.Clone();
        EsaNavigationPack pack = m.Pack(mapped: true, verify: true, psi: psi);
        int swept = 0;
        foreach (EsaNode leaf in m.Nodes().Where(node => node.IsLeaf && node.Pos < m.N))
        {
            EsaNode64 leaf64 = EsaNode64.Of(leaf);
            long truth = psi[leaf.Lb];
            for (long alt = 0; alt <= m.N; alt++)
            {
                if (alt == truth) continue;
                psi[leaf.Lb] = alt;
                try
                {
                    Assert.That(() => pack.SuffixLink(leaf64), Throws.TypeOf<InvalidDataException>(), $"'{text}' PSI[{leaf.Lb}] = {alt} instead of {truth}, leaf {leaf}");
                }
                finally
                {
                    psi[leaf.Lb] = truth;
                }
                swept++;
            }
        }
        AssertSwept(swept, text);
    }

    [Test]
    public void APsiEntryAboveN_IsRefusedAsDamage_VerifiedOrNot([ValueSource(nameof(Texts))] string text, [Values(false, true)] bool verify)
    {
        var m = new Model(text);
        long[] psi = (long[])m.Psi.Clone();
        EsaNavigationPack pack = m.Pack(mapped: true, verify, psi: psi);
        int swept = 0;
        foreach (EsaNode node in m.Nodes().Where(node => node.Lb >= 0 && node.Depth >= 2 && (node.IsLeaf ? node.Pos < m.N : node.Lb < node.Rb)))
        {
            EsaNode64 node64 = EsaNode64.Of(node);
            foreach (long bound in node.IsLeaf ? new[] { node.Lb } : new[] { node.Lb, node.Rb })
            {
                long truth = psi[bound];
                foreach (long alt in new[] { m.N + 1L, m.N + 2L, (1L << 40) + 5, long.MaxValue })
                {
                    psi[bound] = alt;
                    try
                    {
                        Assert.That(() => pack.SuffixLink(node64), Throws.TypeOf<InvalidDataException>(), $"'{text}' PSI[{bound}] = {alt}, node {node}, verify {verify}");
                    }
                    finally
                    {
                        psi[bound] = truth;
                    }
                    swept++;
                }
            }
        }
        AssertSwept(swept, text);
    }

    [Test]
    public void APsiPairThatDescendsByOne_IsRefused_EvenWhenPsiIsNotVerified([ValueSource(nameof(Texts))] string text)
    {
        var m = new Model(text);
        long[] psi = (long[])m.Psi.Clone();
        EsaNavigationPack pack = m.Pack(mapped: true, verify: false, psi: psi);
        int swept = 0;
        foreach (EsaNode node in InternalNodesWithALink(m).Where(node => psi[node.Lb] >= 1))
        {
            long truth = psi[node.Rb];
            psi[node.Rb] = psi[node.Lb] - 1; // the right end one below the left end: the interval of the pyramid would be empty
            try
            {
                Assert.That(() => pack.SuffixLink(EsaNode64.Of(node)), Throws.TypeOf<InvalidDataException>(), $"'{text}' node {node}");
            }
            finally
            {
                psi[node.Rb] = truth;
            }
            swept++;
        }
        AssertSwept(swept, text);
    }

    // ------------------------------------------------------------------------------------------ the damaged pyramid and suffix array, the guards at their limits

    [Test]
    public void TheBordersOfThePyramid_AreCheckedAtTheirLimits_AParentDepthOfTAndALeftBorderOfMinusOneAreDamage()
    {
        var m = new Model("mississippi");
        EsaNode node = InternalNodesWithALink(m).First(x => x.Depth >= 3);
        EsaNode64 node64 = EsaNode64.Of(node);
        long t = node.Depth - 1;
        long a = m.Psi[node.Lb], b = m.Psi[node.Rb];
        new BruteRanges(m.Lcp).Borders(a, b, t, out long left, out long right, out long leftValue, out long rightValue);
        // the control: the borders as they are give the link
        EsaNode64 link = m.Pack(true, true, new BruteRanges(m.Lcp, (left, right, leftValue, rightValue))).SuffixLink(node64);
        Assert.That(link, Is.EqualTo(EsaNode64.Of(m.Index.Navigation.SuffixLink(node))));
        // a parent depth that is not below the depth of the target has no edge above the target: the walks of the generic algorithms would not advance
        Assert.That(() => m.Pack(true, false, new BruteRanges(m.Lcp, (left, right, t, rightValue))).SuffixLink(node64), Throws.TypeOf<InvalidDataException>(), "parent depth == t");
        Assert.That(() => m.Pack(true, false, new BruteRanges(m.Lcp, (left, right, leftValue, t))).SuffixLink(node64), Throws.TypeOf<InvalidDataException>(), "parent depth == t from the right border");
        Assert.That(() => m.Pack(true, false, new BruteRanges(m.Lcp, (left, right, t + 1, rightValue))).SuffixLink(node64), Throws.TypeOf<InvalidDataException>(), "parent depth == t + 1");
        // a left border of -1 (no entry below t on the left) cannot be: LCP[0] is 0 and t is at least 1
        Assert.That(() => m.Pack(true, false, new BruteRanges(m.Lcp, (-1, right, -1, 0))).SuffixLink(node64), Throws.TypeOf<InvalidDataException>(), "left == -1");
        Assert.That(() => m.Pack(true, false, new BruteRanges(m.Lcp, (m.N + 1, right, 0, 0))).SuffixLink(node64), Throws.TypeOf<InvalidDataException>(), "left == n + 1");
    }

    [Test]
    public void ATargetPositionAboveN_IsRefused_NotHandedOutAsThePositionOfTheLink([ValueSource(nameof(Texts))] string text)
    {
        var m = new Model(text);
        long[] sa = (long[])m.Sa.Clone();
        EsaNavigationPack truthPack = m.Pack(mapped: true, verify: false);
        EsaNavigationPack pack = m.Pack(mapped: true, verify: false, sa: sa); // PSI is not verified, so the suffix array is read only for the target
        int swept = 0;
        foreach (EsaNode node in InternalNodesWithALink(m))
        {
            long target = truthPack.SuffixLink(EsaNode64.Of(node)).Lb;
            long truth = sa[target];
            foreach (long alt in new[] { m.N + 1L, m.N + 2L, (1L << 33) + 7 })
            {
                sa[target] = alt;
                try
                {
                    Assert.That(() => pack.SuffixLink(EsaNode64.Of(node)), Throws.TypeOf<InvalidDataException>(), $"'{text}' SA[{target}] = {alt}, node {node}");
                }
                finally
                {
                    sa[target] = truth;
                }
                swept++;
            }
        }
        AssertSwept(swept, text);
    }

    [Test]
    public void TheLeafOfTheEmptySuffix_LinksToTheRoot_InEveryKindOfPack([ValueSource(nameof(Texts))] string text, [ValueSource(nameof(Kinds))] (bool Mapped, bool Verify) kind)
    {
        var m = new Model(text);
        EsaNavigationPack pack = m.Pack(kind.Mapped, kind.Verify);
        var terminator = new EsaNode64(0, 0, 1, 0, m.N, false);
        Assert.That(pack.SuffixLink(terminator), Is.EqualTo(pack.Root64), "the leaf that holds the terminator only has the root as its link");
        Assert.That(pack.SuffixLink(pack.Root64), Is.EqualTo(pack.Root64));
    }

    [Test]
    public void TheGuardOfTheInverseSuffixArray_AppliesToAContainerOnly_ANotMappedPackAboveTheLimitIsNotTheContainersRefusal()
    {
        long n = EsaNavigationPack.PackHeapLimit + 1;
        EsaNavigationPack own = EsaNavigationPack.FromSources(n, PosSource.Of(new Large.PowerReaders.Sa(n)), null, new BruteRanges([0]), mapped: false);
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => own.Isa(1, "TheMember"))!;
        Assert.That(e.Message, Does.Contain("made over sources").And.Not.Contain("PackHeapLimit"), "an index in memory is not limited by the heap limit of the containers");
        EsaNavigationPack mapped = EsaNavigationPack.FromSources(n, PosSource.Of(new Large.PowerReaders.Sa(n)), null, new BruteRanges([0]), mapped: true);
        e = Assert.Throws<NotSupportedException>(() => mapped.Isa(1, "TheMember"))!;
        Assert.That(e.Message, Does.Contain("PackHeapLimit = 268435456"));
    }
}
