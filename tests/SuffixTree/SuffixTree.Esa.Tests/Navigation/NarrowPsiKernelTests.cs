using System.Buffers.Binary;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.Navigation;

/// <summary>
/// Work package S2.5c, the 32-bit kernel of the navigation pack over a container whose PSI is read in place (<c>SuffixLinkViaPsi</c>, <c>LeafLinkViaPsi</c>, the vetting of the suffix array entries in <see cref="EsaNavigator"/>): the code
/// that the audit of S2.5 added last (the mutants P50 - P62, Q01 - Q04, V01 - V07 of <c>make_s25_mutants.py</c> were never run). The container is one array of memory that the test owns and pins: the reader maps it as it would map a file,
/// the pack reads PSI and the suffix array where they lie, and the test writes the damage into the same bytes between two calls (one container for the whole sweep, no file per damaged entry). Every entry that the kernels read is set to
/// every value in <c>0..n</c> and to the values above it: <b>Checked</b> mode refuses each as <see cref="InvalidDataException"/> (PSI must be the rank of the next suffix), both modes refuse a value outside <c>0..n</c>.
/// </summary>
[TestFixture]
public unsafe class NarrowPsiKernelTests
{
    /// <summary>A container image in pinned memory, opened at the header level, with the pack set to read PSI in place from the first symbol on.</summary>
    private sealed class Pinned : IDisposable
    {
        private readonly byte[] _memory;

        internal Pinned(byte[] image, EsaAccessMode access, bool inPlace = true)
        {
            _memory = GC.AllocateUninitializedArray<byte>(image.Length, pinned: true);
            image.CopyTo(_memory, 0);
            byte* p = (byte*)Unsafe.AsPointer(ref MemoryMarshal.GetArrayDataReference(_memory));
            File = SesaFile.FromMemory(p, image.Length, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = access, NavigationInPlaceFrom = inPlace ? 0 : EsaNavigationPack.InPlaceFrom });
            Index = EsaIndex.FromFile(File);
            var oracle = SesaOracle.FromBytes(image);
            Sa = oracle.Get(SesaFormat.KindSa).Offset;
            Psi = oracle.Sections.Any(s => s.Kind == SesaFormat.KindPsi) ? oracle.Get(SesaFormat.KindPsi).Offset : -1;
        }

        internal SesaFile File { get; }

        internal EsaIndex Index { get; }

        /// <summary>The offset of the suffix array.</summary>
        internal long Sa { get; }

        /// <summary>The offset of PSI (-1: none).</summary>
        internal long Psi { get; }

        internal uint ReadSa(long rank) => BinaryPrimitives.ReadUInt32LittleEndian(_memory.AsSpan((int)(Sa + (4 * rank))));

        internal void WriteSa(long rank, uint value) => BinaryPrimitives.WriteUInt32LittleEndian(_memory.AsSpan((int)(Sa + (4 * rank))), value);

        internal uint ReadPsi(long rank) => BinaryPrimitives.ReadUInt32LittleEndian(_memory.AsSpan((int)(Psi + (4 * rank))));

        internal void WritePsi(long rank, uint value) => BinaryPrimitives.WriteUInt32LittleEndian(_memory.AsSpan((int)(Psi + (4 * rank))), value);

        public void Dispose() => File.Dispose();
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
        yield return StringFamilies.RandomDna(40, 21);
        string block = StringFamilies.RandomDna(8, 22);
        yield return StringFamilies.RandomDna(14, 23) + block + StringFamilies.RandomDna(9, 24) + block + new string('A', 11);
    }

    private static readonly EsaAccessMode[] Modes = [EsaAccessMode.Checked, EsaAccessMode.Trusted];

    private static byte[] Image(string text, bool psi, bool rmq = false, int fanout = 32) => SesaTestFile.Image(LcpChildCase.Of(text), psi, rmq: rmq, fanout: fanout);

    private static List<EsaNode> Nodes(EsaIndex memory, string text)
    {
        EsaNavigator nav = memory.CreateNavigator();
        var all = new List<EsaNode> { nav.Root };
        all.AddRange(SuffixLinkChecks.AllNodes(nav, text).Select(t => t.Node));
        return all;
    }

    // ------------------------------------------------------------------------------------------ the answers

    [Test]
    public void TheLinkOfEveryNodeAndLeaf_ThatReadsPsiInPlace_IsTheLinkOfTheInverseSuffixArrayPack([ValueSource(nameof(Texts))] string text, [ValueSource(nameof(Modes))] EsaAccessMode access, [Values(false, true)] bool rmq)
    {
        EsaIndex memory = EsaIndex.Build(text);
        using var c = new Pinned(Image(text, psi: true, rmq: rmq), access);
        EsaNavigationPack pack = c.Index.Navigation;
        Assert.That(pack.LinksViaPsi, Is.True, "PSI is read in place from the first symbol on");
        Assert.That(pack.UsesPsi, Is.True);
        Assert.That(pack.IsaBuilt, Is.False, "no inverse suffix array on the heap");
        foreach (EsaNode node in Nodes(memory, text))
        {
            Assert.That(pack.SuffixLink(node), Is.EqualTo(memory.Navigation.SuffixLink(node)), $"'{text}' {access} link of {node}");
        }
        Assert.That(pack.IsaBuilt, Is.False, "the links did not build it");
    }

    [Test]
    public void TheNavigator_OfAContainerThatReadsPsiInPlace_VetsTheSuffixArray_AndOneThatBuildsTheArrayDoesNot([Values(false, true)] bool inPlace)
    {
        using var c = new Pinned(Image("mississippi", psi: true), EsaAccessMode.Checked, inPlace);
        Assert.That(c.Index.Navigation.LinksViaPsi, Is.EqualTo(inPlace));
        Assert.That(c.Index.Navigation.IsaBuilt, Is.EqualTo(!inPlace), "below the limit the pack builds the inverse suffix array, and the permutation check of its scatter vets the suffix array");
    }

    [Test]
    public void ARmqSectionOfAnotherFanout_IsReadWithItsOwnFanout([ValueSource(nameof(Texts))] string text, [Values(2, 4, 8, 64)] int fanout, [ValueSource(nameof(Modes))] EsaAccessMode access)
    {
        EsaIndex memory = EsaIndex.Build(text);
        var wide = new EsaSuffixIndex(memory);
        using var c = new Pinned(Image(text, psi: true, rmq: true, fanout: fanout), access);
        EsaNavigationPack pack = c.Index.Navigation;
        Assert.That(pack.Pyramid.Fanout, Is.EqualTo(fanout), "the pack takes the fanout of the section, it does not build one of its own");
        Assert.That(pack.PayloadBytes, Is.EqualTo(0), "the levels are read where they lie");
        var w = new EsaSuffixIndex(c.Index);
        foreach (IndexLocus node in WideNavigationTests.Nodes(wide))
        {
            Assert.That(w.TrySuffixLink(node, out IndexLocus link), Is.EqualTo(wide.TrySuffixLink(node, out IndexLocus expected)), $"fanout {fanout} TrySuffixLink {node}");
            Assert.That(link, Is.EqualTo(expected), $"fanout {fanout} link of {node}");
            Assert.That(w.TryParent(node, out IndexLocus parent), Is.EqualTo(wide.TryParent(node, out IndexLocus expectedParent)), $"fanout {fanout} TryParent {node}");
            Assert.That(parent, Is.EqualTo(expectedParent));
        }
        int step = Math.Max(1, text.Length / 12);
        for (long a = 0; a <= text.Length; a += step)
        {
            for (long b = 0; b <= text.Length; b += step)
            {
                Assert.That(w.Lcp(a, b), Is.EqualTo(wide.Lcp(a, b)), $"fanout {fanout} Lcp({a}, {b})");
                Assert.That(w.Lca(a, b), Is.EqualTo(wide.Lca(a, b)), $"fanout {fanout} Lca({a}, {b})");
            }
        }
    }

    // ------------------------------------------------------------------------------------------ the damaged PSI

    private static IEnumerable<EsaNode> InternalNodes(EsaIndex memory, string text) => Nodes(memory, text).Where(node => node.Lb < node.Rb && node.Depth >= 2);

    [Test]
    public void APsiEntryThatIsNotTheRankOfTheNextSuffix_IsRefused_InCheckedMode([ValueSource(nameof(Texts))] string text)
    {
        EsaIndex memory = EsaIndex.Build(text);
        using var c = new Pinned(Image(text, psi: true), EsaAccessMode.Checked);
        EsaNavigationPack pack = c.Index.Navigation;
        int n = text.Length;
        int swept = 0;
        foreach (EsaNode node in InternalNodes(memory, text))
        {
            foreach (int bound in new[] { node.Lb, node.Rb })
            {
                uint truth = c.ReadPsi(bound);
                for (uint alt = 0; alt <= (uint)n; alt++)
                {
                    if (alt == truth) continue;
                    c.WritePsi(bound, alt);
                    try
                    {
                        Assert.That(() => pack.SuffixLink(node), Throws.TypeOf<InvalidDataException>(), $"'{text}' PSI[{bound}] = {alt} instead of {truth}, node {node}");
                    }
                    finally
                    {
                        c.WritePsi(bound, truth);
                    }
                    swept++;
                }
            }
        }
        AssertSwept(swept, text);
    }

    [Test]
    public void APsiRankThatIsNotTheRankOfTheNextSuffix_OfALeaf_IsRefused_InCheckedMode([ValueSource(nameof(Texts))] string text)
    {
        EsaIndex memory = EsaIndex.Build(text);
        using var c = new Pinned(Image(text, psi: true), EsaAccessMode.Checked);
        EsaNavigationPack pack = c.Index.Navigation;
        int n = text.Length;
        int swept = 0;
        foreach (EsaNode leaf in Nodes(memory, text).Where(node => node.IsLeaf && node.Pos < n))
        {
            uint truth = c.ReadPsi(leaf.Lb);
            for (uint alt = 0; alt <= (uint)n; alt++)
            {
                if (alt == truth) continue;
                c.WritePsi(leaf.Lb, alt);
                try
                {
                    Assert.That(() => pack.SuffixLink(leaf), Throws.TypeOf<InvalidDataException>(), $"'{text}' PSI[{leaf.Lb}] = {alt} instead of {truth}, leaf {leaf}");
                }
                finally
                {
                    c.WritePsi(leaf.Lb, truth);
                }
                swept++;
            }
        }
        AssertSwept(swept, text);
    }

    [Test]
    public void APsiEntryOutside0ToN_IsRefusedAsDamage_InBothModes([ValueSource(nameof(Texts))] string text, [ValueSource(nameof(Modes))] EsaAccessMode access)
    {
        EsaIndex memory = EsaIndex.Build(text);
        using var c = new Pinned(Image(text, psi: true), access);
        EsaNavigationPack pack = c.Index.Navigation;
        uint n = (uint)text.Length;
        int swept = 0;
        foreach (EsaNode node in Nodes(memory, text).Where(x => x.Lb >= 0 && x.Depth >= 2 && (x.IsLeaf ? x.Pos < n : x.Lb < x.Rb)))
        {
            foreach (int bound in node.IsLeaf ? new[] { node.Lb } : new[] { node.Lb, node.Rb })
            {
                uint truth = c.ReadPsi(bound);
                foreach (uint alt in new[] { n + 1, n + 2, 0x7FFF_FFFFu, 0x8000_0000u, uint.MaxValue })
                {
                    c.WritePsi(bound, alt);
                    try
                    {
                        Assert.That(() => pack.SuffixLink(node), Throws.TypeOf<InvalidDataException>(), $"'{text}' {access} PSI[{bound}] = {alt}, node {node}");
                    }
                    finally
                    {
                        c.WritePsi(bound, truth);
                    }
                    swept++;
                }
            }
        }
        AssertSwept(swept, text);
    }

    [Test]
    public void APsiPairThatDescendsByOne_IsRefused_InTrustedModeToo([ValueSource(nameof(Texts))] string text)
    {
        EsaIndex memory = EsaIndex.Build(text);
        using var c = new Pinned(Image(text, psi: true), EsaAccessMode.Trusted);
        EsaNavigationPack pack = c.Index.Navigation;
        int swept = 0;
        foreach (EsaNode node in InternalNodes(memory, text).Where(x => c.ReadPsi(x.Lb) >= 1))
        {
            uint truth = c.ReadPsi(node.Rb);
            c.WritePsi(node.Rb, c.ReadPsi(node.Lb) - 1);
            try
            {
                Assert.That(() => pack.SuffixLink(node), Throws.TypeOf<InvalidDataException>(), $"'{text}' node {node}");
            }
            finally
            {
                c.WritePsi(node.Rb, truth);
            }
            swept++;
        }
        AssertSwept(swept, text);
    }

    [Test]
    public void ATargetSuffixArrayEntryOutside0ToN_IsRefused_InBothModes([ValueSource(nameof(Texts))] string text, [ValueSource(nameof(Modes))] EsaAccessMode access)
    {
        EsaIndex memory = EsaIndex.Build(text);
        using var c = new Pinned(Image(text, psi: true), access);
        EsaNavigationPack pack = c.Index.Navigation;
        uint n = (uint)text.Length;
        int swept = 0;
        foreach (EsaNode node in InternalNodes(memory, text))
        {
            int target = memory.Navigation.SuffixLink(node).Lb; // the rank whose suffix array entry becomes the position of the link
            uint truth = c.ReadSa(target);
            foreach (uint alt in new[] { n + 1, 0x7FFF_FFFFu, uint.MaxValue })
            {
                c.WriteSa(target, alt);
                try
                {
                    Assert.That(() => pack.SuffixLink(node), Throws.TypeOf<InvalidDataException>(), $"'{text}' {access} SA[{target}] = {alt}, node {node}");
                }
                finally
                {
                    c.WriteSa(target, truth);
                }
                swept++;
            }
        }
        AssertSwept(swept, text);
    }

    [Test]
    public void ANodeWhoseBoundsAreOutsideTheText_IsRefused_NotReadAtItsBounds([ValueSource(nameof(Modes))] EsaAccessMode access)
    {
        const string text = "mississippimississippi";
        using var c = new Pinned(Image(text, psi: true), access);
        EsaNavigationPack pack = c.Index.Navigation;
        int n = text.Length;
        Assert.That(() => pack.SuffixLink(new EsaNode(2, n + 1, 4, 1, 3, true)), Throws.TypeOf<InvalidDataException>(), "the right bound one above n");
        Assert.That(() => pack.SuffixLink(new EsaNode(2, n + 7, 4, 1, 3, true)), Throws.TypeOf<InvalidDataException>(), "the right bound above n");
        Assert.That(() => pack.SuffixLink(new EsaNode(n + 1, n + 2, 4, 1, 3, true)), Throws.TypeOf<InvalidDataException>(), "both bounds above n");
        Assert.That(() => pack.SuffixLink(new EsaNode(n + 1, n + 1, 4, 1, 3, true)), Throws.TypeOf<InvalidDataException>(), "a leaf one above n");
    }

    // ------------------------------------------------------------------------------------------ the inverse suffix array of a container that has no PSI

    [Test]
    public void ASuffixArrayThatIsNotAPermutation_IsRefusedWhenThePackScattersTheInverseSuffixArray([ValueSource(nameof(Modes))] EsaAccessMode access, [Values(0, 1, 2)] int damage)
    {
        const string text = "mississippimississippi";
        int n = text.Length;
        using var c = new Pinned(Image(text, psi: false), access);
        uint at3 = c.ReadSa(3);
        switch (damage)
        {
            case 0: c.WriteSa(4, at3); break;            // a position twice
            case 1: c.WriteSa(5, (uint)n + 1); break;    // the position one above the last rank: an index one past the array
            default: c.WriteSa(6, uint.MaxValue); break; // far above
        }
        Assert.That(() => _ = c.Index.Navigation, Throws.TypeOf<InvalidDataException>(), $"damage {damage}: the entries of a container are untrusted, the scatter checks each");
    }

    // ------------------------------------------------------------------------------------------ the vetting of the suffix array in the navigator

    [Test]
    public void AChildWhoseSuffixPositionIsOutsideTheText_IsRefused_WhenPsiIsReadInPlace([ValueSource(nameof(Modes))] EsaAccessMode access, [Values(0, 1, 2)] int valueKind)
    {
        const string text = "mississippimississippi";
        EsaIndex memory = EsaIndex.Build(text);
        int n = text.Length;
        uint alt = valueKind switch { 0 => (uint)n + 1, 1 => 0x7FFF_FFFFu, _ => uint.MaxValue };
        using var c = new Pinned(Image(text, psi: true), access);
        EsaNavigator nav = c.Index.CreateNavigator();
        EsaNavigator good = memory.CreateNavigator();
        var kids = new List<EsaNode>();
        int swept = 0;
        foreach (EsaNode parent in Nodes(memory, text).Where(x => !x.IsLeaf))
        {
            good.GetChildren(parent, kids);
            foreach (EsaNode child in kids.ToArray().Where(k => !k.IsLeaf))
            {
                uint truth = c.ReadSa(child.Lb);
                c.WriteSa(child.Lb, alt);
                try
                {
                    var found = new List<EsaNode>();
                    Assert.That(() => nav.GetChildren(parent, found), Throws.TypeOf<InvalidDataException>(), $"SA[{child.Lb}] = {alt}: the first suffix of an internal child of {parent}");
                }
                finally
                {
                    c.WriteSa(child.Lb, truth);
                }
                swept++;
            }
        }
        AssertSwept(swept, text);
    }

    [Test]
    public void AChildThatIsALeafWhoseSuffixPositionIsOutsideTheText_IsRefused([ValueSource(nameof(Modes))] EsaAccessMode access, [Values(0, 1)] int valueKind)
    {
        const string text = "mississippimississippi";
        EsaIndex memory = EsaIndex.Build(text);
        int n = text.Length;
        uint alt = valueKind == 0 ? (uint)n + 1 : uint.MaxValue;
        using var c = new Pinned(Image(text, psi: true), access);
        EsaNavigator nav = c.Index.CreateNavigator();
        EsaNavigator good = memory.CreateNavigator();
        var kids = new List<EsaNode>();
        int swept = 0;
        foreach (EsaNode parent in Nodes(memory, text).Where(x => !x.IsLeaf))
        {
            good.GetChildren(parent, kids);
            foreach (EsaNode leaf in kids.ToArray().Where(k => k.IsLeaf))
            {
                uint truth = c.ReadSa(leaf.Lb);
                c.WriteSa(leaf.Lb, alt);
                try
                {
                    Assert.That(() => nav.GetChildren(parent, new List<EsaNode>()), Throws.TypeOf<InvalidDataException>(), $"SA[{leaf.Lb}] = {alt}: a leaf of {parent}");
                }
                finally
                {
                    c.WriteSa(leaf.Lb, truth);
                }
                swept++;
            }
        }
        AssertSwept(swept, text);
    }

    [Test]
    public void ALeafListThatHoldsAPositionOutsideTheText_IsRefused_WhenPsiIsReadInPlace([ValueSource(nameof(Modes))] EsaAccessMode access, [Values(0, 1, 2)] int valueKind)
    {
        const string text = "mississippimississippi";
        EsaIndex memory = EsaIndex.Build(text);
        int n = text.Length;
        uint alt = valueKind switch { 0 => (uint)n, 1 => (uint)n + 1, _ => uint.MaxValue }; // n is the empty suffix: no leaf holds it
        using var c = new Pinned(Image(text, psi: true), access);
        EsaNavigator nav = c.Index.CreateNavigator();
        // the control: the leaves of the root are every position of the text once
        var all = new List<int>();
        nav.CollectLeaves(nav.Root, 0, all);
        Assert.That(all.Order(), Is.EqualTo(Enumerable.Range(0, n)));
        for (int rank = 1; rank <= n; rank++)
        {
            uint truth = c.ReadSa(rank);
            c.WriteSa(rank, alt);
            try
            {
                Assert.That(() => nav.CollectLeaves(nav.Root, 0, new List<int>()), Throws.TypeOf<InvalidDataException>(), $"SA[{rank}] = {alt}");
            }
            finally
            {
                c.WriteSa(rank, truth);
            }
        }
        _ = memory;
    }

    [Test]
    public void TheFirstLeafPosition_OfTheRoot_IsRefused_WhenItIsOutsideTheText([ValueSource(nameof(Modes))] EsaAccessMode access, [Values(0, 1, 2)] int valueKind)
    {
        const string text = "mississippimississippi";
        int n = text.Length;
        uint alt = valueKind switch { 0 => (uint)n, 1 => (uint)n + 1, _ => uint.MaxValue };
        using var c = new Pinned(Image(text, psi: true), access);
        EsaNavigator nav = c.Index.CreateNavigator();
        uint truth = c.ReadSa(1);
        Assert.That(nav.FindAnyLeafPosition(nav.Root, 0), Is.EqualTo((int)truth));
        c.WriteSa(1, alt);
        Assert.That(() => nav.FindAnyLeafPosition(nav.Root, 0), Throws.TypeOf<InvalidDataException>(), $"SA[1] = {alt}");
    }
}
