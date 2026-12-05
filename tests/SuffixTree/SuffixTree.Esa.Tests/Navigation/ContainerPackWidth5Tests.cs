using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.Navigation;

/// <summary>
/// Work package S2.7: the navigation pack from a container of 5-byte positions (ADR-005 section 3.3: PSI and the persisted RMQ pyramid are read in place; the 5-byte rows of the matrix). The container is the 4-byte container of the tests re-encoded
/// by <see cref="Sesa5Encoder"/>, opened so that the pack reads PSI and the pyramid where they lie (<c>NavigationInPlaceFrom</c> 0): every node of the small texts has the suffix link, the parent, the <c>Lcp</c> and the <c>Lca</c> of the index in
/// memory, with no heap behind them; a damaged entry (an entry with a bit above 2^32 is not the position that has the same low 32 bits) is refused as damage, never read as the position it aliases.
/// </summary>
[TestFixture]
public class ContainerPackWidth5Tests
{
    private static readonly EsaAccessMode[] Modes = [EsaAccessMode.Checked, EsaAccessMode.Trusted];

    public static IEnumerable<string> Texts()
    {
        yield return "mississippi";
        yield return "abracadabraabracadabra";
        yield return new string('a', 40);
        yield return "abababababababababababababababababababab";
        yield return "banana";
        yield return "a";
        yield return StringFamilies.Random(400, 4, 0x75A);
        yield return StringFamilies.Random(250, 20, 0x75B);
        yield return Width5Texts.WithOverflow(300, 4, 0x75C, 150);
    }

    private static (SesaFile File, EsaIndex Index) Open(TempDir dir, byte[] image, EsaAccessMode access, long inPlaceFrom = 0)
    {
        string path = dir.File("c-" + Guid.NewGuid().ToString("N") + ".sesa");
        File.WriteAllBytes(path, image);
        SesaFile file = SesaFile.Open(path, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = access, NavigationInPlaceFrom = inPlaceFrom });
        return (file, EsaIndex.FromFile(file));
    }

    private static byte[] Image5(string text, bool psi, bool rmq) => Sesa5Encoder.Encode(SesaTestFile.Image(LcpChildCase.Of(text), psi, codec: ChildCodec.Packed, rmq: rmq));

    [Test]
    public void TheContainerOfWidth5_WithPsiAndRmq_AnswersEveryNavigationOperationAsTheMemoryIndexDoes_AndHoldsNoHeap([ValueSource(nameof(Texts))] string text, [ValueSource(nameof(Modes))] EsaAccessMode access)
    {
        using var dir = new TempDir();
        (SesaFile file, EsaIndex index) = Open(dir, Image5(text, psi: true, rmq: true), access);
        using (file)
        {
            var w = new EsaSuffixIndex(index);
            var m = new EsaSuffixIndex(EsaIndex.Build(text));
            foreach (IndexLocus node in WideNavigationTests.Nodes(m))
            {
                Assert.That(w.TrySuffixLink(node, out IndexLocus link), Is.EqualTo(m.TrySuffixLink(node, out IndexLocus expected)), $"TrySuffixLink {node}");
                Assert.That(link, Is.EqualTo(expected), $"link of {node}");
                Assert.That(w.TryParent(node, out IndexLocus parent), Is.EqualTo(m.TryParent(node, out IndexLocus expectedParent)), $"TryParent {node}");
                Assert.That(parent, Is.EqualTo(expectedParent), $"parent of {node}");
            }
            int step = Math.Max(1, text.Length / 30);
            for (long a = 0; a <= text.Length; a += step)
            {
                for (long b = 0; b <= text.Length; b += step)
                {
                    Assert.That(w.Lcp(a, b), Is.EqualTo(m.Lcp(a, b)), $"Lcp({a}, {b})");
                    Assert.That(w.Lca(a, b), Is.EqualTo(m.Lca(a, b)), $"Lca({a}, {b})");
                }
            }
            Assert.That(index.Navigation.PayloadBytes, Is.EqualTo(0), "no heap ISA and no heap pyramid: PSI and RMQ are read where they lie, at 5 bytes an entry");
            WideNavigationTests.CompareAll("container of width 5 with PSI and RMQ", m, w, text);
        }
    }

    [Test]
    public void TheContainerOfWidth5_WithNeitherPsiNorRmq_BuildsWhatItLacks_AndAnswersAsTheMemoryIndexDoes([ValueSource(nameof(Texts))] string text, [Values(false, true)] bool psi, [Values(false, true)] bool rmq)
    {
        if (psi && rmq) Assert.Pass("the container with both is the test above");
        using var dir = new TempDir();
        (SesaFile file, EsaIndex index) = Open(dir, Image5(text, psi, rmq), EsaAccessMode.Checked);
        using (file)
        {
            var w = new EsaSuffixIndex(index);
            var m = new EsaSuffixIndex(EsaIndex.Build(text));
            WideNavigationTests.CompareAll($"container of width 5, psi={psi} rmq={rmq}", m, w, text);
        }
    }

    [TestCase(SesaFormat.KindPsi)]
    public void EveryEntryWithABitAbove2To32_OfPsi_IsDamage_NotThePositionItAliases(int kind)
    {
        // (an RMQ entry that is wrong is seen by the Structure level, which compares every level with the LCP array: SesaWidth5StructureTests; the walk through a level believes it, as it believes an LCP value)
        // every entry of the section is raised by 2^32: the low 32 bits are the valid ranks, so a reader that narrows to 32 bits would answer as if nothing were wrong
        const string text = "mississippimississippi";
        using var dir = new TempDir();
        byte[] image = Image5(text, psi: true, rmq: true);
        OracleSection section = SesaOracle.FromBytes(image).Get(kind);
        for (long index = 0; index < section.Count; index++)
        {
            ulong value = Sesa5Image.Pos40At(image, section.Offset, index) + (1UL << 32);
            for (int j = 0; j < 5; j++) image[section.Offset + (5 * index) + j] = (byte)(value >> (8 * j));
        }
        SesaTestFile.Reseal(image);
        (SesaFile file, EsaIndex idx) = Open(dir, image, EsaAccessMode.Checked);
        using (file)
        {
            var w = new EsaSuffixIndex(idx);
            var m = new EsaSuffixIndex(EsaIndex.Build(text));
            Assert.That(() =>
            {
                foreach (IndexLocus node in WideNavigationTests.Nodes(m))
                {
                    w.TrySuffixLink(node, out _);
                    w.TryParent(node, out _);
                }
                for (long a = 0; a <= text.Length; a++)
                    for (long b = a; b <= text.Length; b++) w.Lca(a, b);
            }, Throws.TypeOf<InvalidDataException>(), $"kind {kind}");
        }
    }
}
