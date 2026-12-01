using SuffixTree.Esa.External;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.Large;

/// <summary>
/// Work package S2.5, the navigation side over a container at the boundaries of the stored width (ADR-005 section 3.7 layer 2; category <c>Large</c>, explicit): the sparse shell of <c>a^n</c> with PSI and the persisted RMQ pyramid (the real
/// ends of every section, the closed-form levels of the pyramid, and a window around the rank 2^31 or n / 2; the middle is a hole), opened through <see cref="EsaIndex.FromFile"/> and read through the long contract at
/// n = 2^31 - 2, 2^31 - 1, 2^31, 2^31 + 10 and 2^32 - 4 (the last of the 4-byte width) in both access modes. <c>a^n</c> has n - 1 internal nodes <c>a^k</c> = <c>[k..n]</c> in a chain: the link and the parent of <c>a^k</c> are <c>a^(k-1)</c>
/// (the root for k = 1), the Lcp of the ranks i and j is min(i, j), their Lca is <c>a^min(i, j)</c>, and the children of <c>a^k</c> are the leaf of the suffix <c>a^k</c> and <c>a^(k+1)</c>. Written before the engine: against the engine of S2.4
/// (a pack that scans all LCP entries to build its pyramid and holds a 32-bit inverse suffix array) the navigation is red; the 32-bit surface that cannot hold the numbers refuses by name.
/// </summary>
[TestFixture]
[Category("Large")]
[Explicit(ExplicitReason)]
public class NavigationSparseLargeTests : LargeFixtureBase
{
    private const long TwoTo31 = 1L << 31;
    private const long TwoTo32 = 1L << 32;

    internal static readonly long[] Boundaries = [TwoTo31 - 2, TwoTo31 - 1, TwoTo31, TwoTo31 + 10, TwoTo32 - 4];

    private static readonly EsaAccessMode[] Modes = [EsaAccessMode.Checked, EsaAccessMode.Trusted];

    public static IEnumerable<object[]> Cases() => Boundaries.SelectMany(n => Modes.Select(m => new object[] { n, m }));

    private static EsaOpenOptions At(EsaAccessMode access) => new() { Validation = EsaValidationLevel.Header, Access = access };

    /// <summary>The rank around which the shell has real entries besides its ends: 2^31 where the text reaches it, else the middle.</summary>
    private static long WindowOf(long n) => n >= TwoTo31 + 100 ? TwoTo31 : n / 2;

    /// <summary>The shell of <c>a^n</c> with PSI and RMQ: real ends of 4096 ranks, the window of <see cref="WindowOf"/> (40 ranks on either side), the closed-form levels around all of them.</summary>
    private string Shell(long n)
    {
        ClosedFormText f = new PowerOfA(n);
        SparseSpec spec = SparseSpec.For(f, psi: true, rmq: true);
        SparseLayout layout = SparseContainer.Plan(spec);
        long window = WindowOf(n);
        var patches = new List<SparsePatch>(SparseContainer.EndPatches(f, layout, 4096));
        patches.AddRange(SparseContainer.WindowPatches(f, layout, window - 40, window + 40));
        patches.AddRange(SparseContainer.RmqPatches(f, layout, (0, 4095), (n - 4095, n), (window - 40, window + 40)));
        return WriteContainer("nav", spec, patches);
    }

    /// <summary>The ranks whose nodes the tests look at: the start, the end and the window.</summary>
    private static long[] Ks(long n)
    {
        long w = WindowOf(n);
        return [.. new long[] { 1, 2, 3, 40, 4000, w - 20, w - 1, w, w + 1, w + 20, n - 4000, n - 40, n - 3, n - 2, n - 1 }.Where(k => k >= 1 && k <= n - 1).Distinct().Order()];
    }

    private static IndexLocus Ak(long n, long k) => new(k, n, k, k);

    [TestCaseSource(nameof(Cases))]
    public void TheSuffixLink_OfTheNodeAk_IsTheNodeAkMinus1_AcrossTheBoundary_WithNoHeap(long n, EsaAccessMode access)
    {
        using SesaFile file = SesaFile.Open(Shell(n), At(access));
        EsaIndex index = EsaIndex.FromFile(file);
        var idx = new EsaSuffixIndex(index);
        foreach (long k in Ks(n))
        {
            Assert.That(idx.TrySuffixLink(Ak(n, k), out IndexLocus link), Is.True, $"a^{k}");
            Assert.That(link, Is.EqualTo(k == 1 ? idx.Root : Ak(n, k - 1)), $"the link of a^{k}");
        }
        Assert.That(index.Navigation.PayloadBytes, Is.EqualTo(0), "PSI and RMQ are read where they lie: no inverse suffix array, no pyramid in memory");
        Assert.That(idx.TrySuffixLink(idx.Root, out _), Is.False);
        Assert.That(idx.TrySuffixLink(new IndexLocus(n, n, n + 1, n + 1), out _), Is.False, "a leaf has no link in the contract");
    }

    [TestCaseSource(nameof(Cases))]
    public void TheParent_OfTheNodeAk_IsTheNodeAkMinus1_AcrossTheBoundary(long n, EsaAccessMode access)
    {
        using SesaFile file = SesaFile.Open(Shell(n), At(access));
        var idx = new EsaSuffixIndex(EsaIndex.FromFile(file));
        foreach (long k in Ks(n))
        {
            Assert.That(idx.TryParent(Ak(n, k), out IndexLocus parent), Is.True, $"a^{k}");
            Assert.That(parent, Is.EqualTo(k == 1 ? idx.Root : Ak(n, k - 1)), $"the parent of a^{k}");
        }
        Assert.That(idx.TryParent(idx.Root, out _), Is.False);
    }

    [TestCaseSource(nameof(Cases))]
    public void TheLcpAndTheLca_OfRanks_AcrossTheBoundary_AreTheMinimumOfTheTwo(long n, EsaAccessMode access)
    {
        using SesaFile file = SesaFile.Open(Shell(n), At(access));
        var idx = new EsaSuffixIndex(EsaIndex.FromFile(file));
        long[] ranks = [.. Ks(n).Append(n).Distinct().Order()];
        foreach (long i in ranks)
        {
            foreach (long j in ranks.Where(x => x >= i))
            {
                long m = Math.Min(i, j);
                Assert.That(idx.Lcp(i, j), Is.EqualTo(m), $"Lcp({i}, {j})");
                Assert.That(idx.Lcp(j, i), Is.EqualTo(m), $"Lcp({j}, {i})");
                IndexLocus lca = idx.Lca(i, j);
                if (i == j) Assert.That(lca, Is.EqualTo(new IndexLocus(i, i, i + 1, i + 1)), $"Lca({i}, {i}): the leaf, its depth counts the terminator");
                else Assert.That(lca, Is.EqualTo(m == 0 ? idx.Root : Ak(n, m)), $"Lca({i}, {j})");
            }
        }
    }

    [TestCaseSource(nameof(Cases))]
    public void TheChildren_OfTheNodeAk_AreTheLeafOfItsSuffixAndTheNextNode_AcrossTheBoundary(long n, EsaAccessMode access)
    {
        using SesaFile file = SesaFile.Open(Shell(n), At(access));
        var idx = new EsaSuffixIndex(EsaIndex.FromFile(file));
        var children = new IndexLocus[4];
        foreach (long k in Ks(n))
        {
            Assert.That(idx.GetChildren(Ak(n, k), children), Is.EqualTo(2), $"a^{k}");
            Assert.That(children[0], Is.EqualTo(new IndexLocus(k, k, k + 1, k + 1)), $"the leaf of the suffix a^{k}");
            Assert.That(children[1], Is.EqualTo(k + 1 <= n - 1 ? Ak(n, k + 1) : new IndexLocus(n, n, n + 1, n + 1)), $"the second child of a^{k}");
            Assert.That(idx.TryChild(Ak(n, k), 'a', out IndexLocus next), Is.True);
            Assert.That(next, Is.EqualTo(children[1]));
            Assert.That(idx.TryChild(Ak(n, k), -1, out IndexLocus leaf), Is.True, "the terminator is the first key");
            Assert.That(leaf, Is.EqualTo(children[0]));
        }
    }

    [TestCaseSource(nameof(Cases))]
    public void TheInverseSuffixArray_AboveThePackHeapLimit_IsUnsupportedByName_NotAnOutOfMemoryError(long n, EsaAccessMode access)
    {
        using SesaFile file = SesaFile.Open(Shell(n), At(access));
        var idx = new EsaSuffixIndex(EsaIndex.FromFile(file));
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => idx.RankOf(5))!;
        Assert.That(e.Message, Does.Contain("RankOf").And.Contain(EsaNavigationPack.PackHeapLimit.ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Contain("ISA"));
        NotSupportedException e2 = Assert.Throws<NotSupportedException>(() => idx.TryExtendLeft(Ak(n, 3), 'a', out _))!;
        Assert.That(e2.Message, Does.Contain("TryExtendLeft").And.Contain(EsaNavigationPack.PackHeapLimit.ToString(System.Globalization.CultureInfo.InvariantCulture)));
        Assert.That(idx.TryExtendLeft(idx.Root, 'a', out IndexLocus a), Is.True, "the empty string extends to a symbol on the right: no inverse suffix array needed");
        Assert.That(a, Is.EqualTo(Ak(n, 1)));
        Assert.That(idx.Lcp(7, 9), Is.EqualTo(7), "Lcp and Lca need no inverse suffix array");
    }

    /// <summary>The capability matrix at the boundary of the heap array: at 2^28 symbols RankOf and ExtendLeft are degraded (the array is built on first use), at 2^28 + 1 they are unsupported with a note; the suffix link follows PSI.</summary>
    [TestCase(EsaNavigationPack.PackHeapLimit, true, false)]
    [TestCase(EsaNavigationPack.PackHeapLimit + 1, true, true)]
    [TestCase(EsaNavigationPack.PackHeapLimit, false, false)]
    [TestCase(EsaNavigationPack.PackHeapLimit + 1, false, true)]
    public void TheCapabilityMatrix_ChangesAtPackHeapLimit(long n, bool psi, bool aboveTheLimit)
    {
        ClosedFormText f = new PowerOfA(n);
        SparseSpec spec = SparseSpec.For(f, psi: psi);
        SparseLayout layout = SparseContainer.Plan(spec);
        string path = WriteContainer("limit", spec, SparseContainer.EndPatches(f, layout, 64));
        using SesaFile file = SesaFile.Open(path, At(EsaAccessMode.Checked));
        EsaIndex index = EsaIndex.FromFile(file);
        var idx = new EsaSuffixIndex(index);
        IndexSupport isaOperation = aboveTheLimit ? IndexSupport.Unsupported : IndexSupport.Degraded;
        Assert.That(idx.Support(IndexOperation.ExtendLeft), Is.EqualTo(isaOperation));
        Assert.That(idx.Support(IndexOperation.InverseSuffixArrayAccess), Is.EqualTo(isaOperation));
        Assert.That(idx.Support(IndexOperation.SuffixLink), Is.EqualTo(aboveTheLimit && !psi ? IndexSupport.Unsupported : IndexSupport.Degraded));
        foreach (IndexOperation operation in new[] { IndexOperation.Parent, IndexOperation.Lcp, IndexOperation.Lca })
            Assert.That(idx.Support(operation), Is.EqualTo(IndexSupport.Degraded), $"{operation}: the pyramid is built or read from RMQ at any size");
        foreach (IndexOperation operation in new[] { IndexOperation.Count, IndexOperation.ExtendRight, IndexOperation.Child, IndexOperation.SuffixArrayAccess })
            Assert.That(idx.Support(operation), Is.EqualTo(IndexSupport.Native));
        if (aboveTheLimit) Assert.That(idx.SupportNote(IndexOperation.ExtendLeft), Does.Contain("268435456"));
        Assert.That(idx.SupportNote(IndexOperation.SuffixLink), aboveTheLimit && !psi ? Does.Contain("PSI") : Is.Not.Null.Or.Null);
        // the 32-bit navigator needs the suffix link: PSI in place, or the heap array (work package S2.5c: the mutants P43, P44, P45 and V05 of the audit were killed by no test)
        if (aboveTheLimit && !psi)
        {
            NotSupportedException refused = Assert.Throws<NotSupportedException>(() => index.CreateNavigator())!;
            Assert.That(refused.Message, Does.Contain("PSI").And.Contain("PackHeapLimit"), "above the limit and without PSI the navigator that links is refused by name");
        }
        else if (aboveTheLimit)
        {
            Assert.That(index.CreateNavigator().Root.Rb, Is.EqualTo((int)Math.Min(n, int.MaxValue)), "above the limit with PSI the navigator is made: PSI is read in place, the heap array is not needed");
            Assert.That(index.Navigation.UsesPsi, Is.True);
            Assert.That(index.Navigation.IsaBuilt, Is.False);
        }
        else if (!psi)
        {
            // at exactly the limit the heap array is built (1 GB) from the suffix array, whose entries here are the ends and zeros: it is not a permutation, and the scatter says so (not "needs PSI or the inverse suffix array")
            Assert.Throws<InvalidDataException>(() => index.CreateNavigator());
        }
    }

    /// <summary>
    /// S2.6, first commit (the mutant o36_09 of the second pass of the verification of S2.5, which survived every test including the sparse ones): the policy of the 32-bit pack,
    /// <c>viaPsi = psi != null &amp;&amp; (n &gt;= InPlaceFrom || n &gt; PackHeapLimit)</c>, at the limit of the heap array. For every <c>InPlaceFrom</c> up to <c>PackHeapLimit</c> (the default 2^25 is one) the first clause is already true at 2^28 symbols, so the
    /// boundary of the second clause decides only when the internal option <c>NavigationInPlaceFrom</c> is set ABOVE 2^28: a container of exactly 2^28 symbols then builds the heap array (the scatter of the shell, which is not a permutation,
    /// is refused as damaged: <see cref="InvalidDataException"/>; the 1 GB array is allocated and filled before it), a container of 2^28 + 1 symbols reads PSI in place whatever the option says (the array is not allowed above the limit), and the
    /// first clause at its own boundary (<c>n == InPlaceFrom</c> reads PSI, <c>n == InPlaceFrom - 1</c> does not). The shell is a sparse file: nothing dense is written.
    /// </summary>
    [TestCase(EsaNavigationPack.PackHeapLimit, EsaNavigationPack.PackHeapLimit, true)]
    [TestCase(EsaNavigationPack.PackHeapLimit, EsaNavigationPack.PackHeapLimit + 1, false)]
    [TestCase(EsaNavigationPack.PackHeapLimit, 2 * EsaNavigationPack.PackHeapLimit, false)]
    [TestCase(EsaNavigationPack.PackHeapLimit - 1, EsaNavigationPack.PackHeapLimit, false)]
    [TestCase(EsaNavigationPack.PackHeapLimit + 1, 2 * EsaNavigationPack.PackHeapLimit, true)]
    [TestCase(EsaNavigationPack.PackHeapLimit + 1, EsaNavigationPack.PackHeapLimit + 2, true)]
    public void ThePolicyOfThePack_AtThePackHeapLimit_WithAnInPlaceLimitAboveIt(long n, long inPlaceFrom, bool readsPsiInPlace)
    {
        using SesaFile file = SesaFile.Open(Shell(n), new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Checked, NavigationInPlaceFrom = inPlaceFrom });
        EsaIndex index = EsaIndex.FromFile(file);
        if (readsPsiInPlace)
        {
            Assert.That(index.Navigation.UsesPsi, Is.True, $"n = {n}, InPlaceFrom = {inPlaceFrom}: PSI is read where it lies");
            Assert.That(index.Navigation.IsaBuilt, Is.False, "no heap array");
        }
        else
        {
            Assert.Throws<InvalidDataException>(() => _ = index.Navigation, $"n = {n}, InPlaceFrom = {inPlaceFrom}: the heap array is built (and the scatter of the shell refuses it); PSI is not read");
        }
    }

    /// <summary>The generic algorithms are 32-bit: over a text above 2^31 - 1 symbols they are refused by name (their 64-bit copies are stage S3's), before anything is read.</summary>
    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 - 4)]
    public void TheGenericAlgorithms_OverATextAbove2To31_AreRefusedByName(long n)
    {
        using SesaFile file = SesaFile.Open(Shell(n), At(EsaAccessMode.Checked));
        EsaIndex index = EsaIndex.FromFile(file);
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => index.FindMaximalExactMatches("aaaa", 2))!;
        Assert.That(e.Message, Does.Contain("MEM").And.Contain("S3"));
        Assert.Throws<NotSupportedException>(() => index.FindExactMatchAnchors("aaaa", 2));
        Assert.Throws<NotSupportedException>(() => index.LongestCommonSubstring("aaaa"));
        Assert.Throws<NotSupportedException>(() => index.CreateNavigator());
    }
}
