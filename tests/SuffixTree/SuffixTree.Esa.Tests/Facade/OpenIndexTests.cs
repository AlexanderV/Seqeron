using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.Contract;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Indexing;
using SuffixTree.Persistent;

namespace SuffixTree.Esa.Tests.Facade;

/// <summary>
/// The long entry <see cref="SuffixIndexFactory.OpenIndex"/> (work package S2.6, ADR-005 section 3.2) on containers that the 32-bit entry opens as well: below the limit of the 32-bit surface the two entries give the same tree, the options are
/// honoured, the kinds of file are told apart as <see cref="SuffixIndexFactory.Open"/> tells them, and the errors are the errors of the other entries. The containers above the limit are the explicit tests of
/// <c>OpenIndexLargeTests</c>.
/// </summary>
[TestFixture]
public class OpenIndexTests
{
    private static string[] Texts =>
    [
        "", "a", "banana", "mississippi", "abracadabra", "aaaaaaaaaaaa", "abababababab",
        StringFamilies.Random(300, 3, 0x0E1), StringFamilies.Fibonacci(500), StringFamilies.RandomDna(2000, 0x0E2),
    ];

    [TestCaseSource(nameof(Texts))]
    public void ATreeFromOpenIndex_IsTheTreeOfOpen_InEveryAnswerOfTheFacade(string text)
    {
        using var dir = new TempDir();
        string path = SesaTestFile.Write(dir, text);
        using EsaSuffixTree viaOpen = (EsaSuffixTree)SuffixIndexFactory.Open(path);
        using EsaSuffixTree viaIndex = SuffixIndexFactory.OpenIndex(path);
        using EsaSuffixTree memory = EsaSuffixTree.Build(text);
        FacadeChecks.CheckEverything(viaIndex, global::SuffixTree.SuffixTree.Build(text), null, text, 0x5E5, "OpenIndex");
        Assert.That(viaIndex.TextLength, Is.EqualTo(viaOpen.TextLength));
        Assert.That(viaIndex.NodeCount, Is.EqualTo(viaOpen.NodeCount));
        Assert.That(viaIndex.NodeCountLong, Is.EqualTo(viaOpen.NodeCountLong), "the 64-bit node count of the same container");
        Assert.That(viaIndex.NodeCountLong, Is.EqualTo(memory.NodeCountLong), "and of the tree built in memory");
        Assert.That(viaIndex.NodeCountLong, Is.EqualTo((long)viaIndex.NodeCount));
        Assert.That(viaIndex.Engine, Is.EqualTo(viaOpen.Engine));
        Assert.That(viaIndex.Root, Is.EqualTo(viaOpen.Root));
        Assert.That(viaIndex.LongestRepeatedSubstring(), Is.EqualTo(memory.LongestRepeatedSubstring()));
        foreach (string pattern in new[] { string.Empty, "a", "an", "ana", "mississippi", "zz" })
        {
            Assert.That(viaIndex.LongCount(pattern), Is.EqualTo(viaOpen.CountOccurrences(pattern)), pattern);
            Assert.That(viaIndex.CountOccurrences(pattern), Is.EqualTo(viaOpen.CountOccurrences(pattern)), pattern);
            Assert.That(viaIndex.FindAllOccurrences(pattern), Is.EqualTo(viaOpen.FindAllOccurrences(pattern)), pattern);
        }
    }

    [Test]
    public void TheOptionsAreHonoured_ValidationLevelAndAccessMode()
    {
        using var dir = new TempDir();
        byte[] image = SesaTestFile.Image(LcpChildCase.Of("abracadabra"));
        Section(image, out long saOffset);
        // two ranks name the same text position: a sealed damage that only the Structure level sees
        System.Buffers.Binary.BinaryPrimitives.WriteInt32LittleEndian(image.AsSpan((int)saOffset + 12), System.Buffers.Binary.BinaryPrimitives.ReadInt32LittleEndian(image.AsSpan((int)saOffset + 16)));
        SesaTestFile.Reseal(image);
        string path = dir.File("damaged.sesa");
        File.WriteAllBytes(path, image);
        Assert.That(() => SuffixIndexFactory.OpenIndex(path, new EsaOpenOptions { Validation = EsaValidationLevel.Structure }), Throws.TypeOf<InvalidDataException>(), "the level of the options is the level of the open");
        Assert.That(() => SuffixIndexFactory.OpenIndex(path, new EsaOpenOptions { Validation = EsaValidationLevel.Sections }).Dispose(), Throws.Nothing, "a sealed damage passes the Sections level");
        using EsaSuffixTree header = SuffixIndexFactory.OpenIndex(path);
        Assert.That(header.TextLength, Is.EqualTo(11));
        using EsaSuffixTree trusted = SuffixIndexFactory.OpenIndex(path, new EsaOpenOptions { Access = EsaAccessMode.Trusted });
        Assert.That(trusted.LongCount("a"), Is.EqualTo(5), "Trusted access answers the counts of the damaged file that do not read the damage");
        using EsaSuffixTree sha = SuffixIndexFactory.OpenIndex(SesaTestFile.Write(dir, "banana", "ok.sesa"), new EsaOpenOptions { Validation = EsaValidationLevel.Structure, VerifyTextSha256 = true });
        Assert.That(sha.LongCount("an"), Is.EqualTo(2));
    }

    private static void Section(byte[] image, out long saOffset) => saOffset = SesaTestFile.Section(image, SesaFormat.KindSa).Offset;

    [Test]
    public void TheArgumentsAndTheMissingFile_AreTheErrorsOfTheOtherEntries()
    {
        Assert.That(() => SuffixIndexFactory.OpenIndex(null!), Throws.TypeOf<ArgumentNullException>().With.Property("ParamName").EqualTo("path"));
        Assert.That(() => SuffixIndexFactory.OpenIndex(string.Empty), Throws.TypeOf<ArgumentException>().With.Property("ParamName").EqualTo("path"));
        using var dir = new TempDir();
        string missing = dir.File("missing.sesa");
        Type viaOpen = Assert.Catch(() => SuffixIndexFactory.Open(missing))!.GetType();
        Assert.That(() => SuffixIndexFactory.OpenIndex(missing), Throws.TypeOf(viaOpen));
    }

    [Test]
    public void AV6File_IsNotServedByTheLongEntry_AndSaysWhichEntryServesIt()
    {
        using var dir = new TempDir();
        string path = dir.File("v6.idx");
        using (PersistentSuffixTree v6 = PersistentSuffixTreeFactory.CreatePersistent(new StringTextSource("banana"), path)) Assert.That(v6.CountOccurrences("an"), Is.EqualTo(2));
        ISuffixTree opened = SuffixIndexFactory.Open(path);
        try
        {
            Assert.That(opened.CountOccurrences("an"), Is.EqualTo(2), "the dispatcher opens it");
        }
        finally
        {
            ((IDisposable)opened).Dispose();
        }
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => SuffixIndexFactory.OpenIndex(path))!;
        Assert.That(e.Message, Does.Contain("v6").And.Contain("SuffixIndexFactory.Open"));
    }

    [Test]
    public void AFileOfNeitherKind_IsInvalidData_AsTheDispatcherSaysIt()
    {
        using var dir = new TempDir();
        string path = dir.File("junk.bin");
        File.WriteAllBytes(path, Enumerable.Range(0, 5000).Select(i => (byte)(i * 31)).ToArray());
        InvalidDataException viaOpen = Assert.Throws<InvalidDataException>(() => SuffixIndexFactory.Open(path))!;
        InvalidDataException e = Assert.Throws<InvalidDataException>(() => SuffixIndexFactory.OpenIndex(path))!;
        Assert.That(e.Message, Is.EqualTo(viaOpen.Message));
        File.WriteAllBytes(path, [1, 2, 3]);
        Assert.That(() => SuffixIndexFactory.OpenIndex(path), Throws.TypeOf<InvalidDataException>());
        // the first four bytes of the magic and not the eight: no kind (the kind is told by the eight bytes)
        byte[] almost = new byte[5000];
        SesaFormat.Magic[..4].CopyTo(almost);
        File.WriteAllBytes(path, almost);
        Assert.That(Assert.Throws<InvalidDataException>(() => SuffixIndexFactory.OpenIndex(path))!.Message, Is.EqualTo("unknown suffix index kind"));
        Assert.That(Assert.Throws<InvalidDataException>(() => SuffixIndexFactory.Open(path))!.Message, Is.EqualTo("unknown suffix index kind"));
    }

    [Test]
    public void ADisposedTreeOfOpenIndex_RefusesEveryCall_AndTheMappingIsReleased()
    {
        using var dir = new TempDir();
        string path = SesaTestFile.Write(dir, "mississippi");
        EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path);
        Assert.That(tree.LongCount("ss"), Is.EqualTo(2));
        tree.Dispose();
        tree.Dispose();
        Assert.That(() => tree.LongCount("ss"), Throws.TypeOf<ObjectDisposedException>());
        Assert.That(() => tree.CountOccurrences("ss"), Throws.TypeOf<ObjectDisposedException>());
        File.Delete(path);
        Assert.That(File.Exists(path), Is.False);
    }

    /// <summary>The sample "A container of any size: the long API" of the README, line by line, over a container of 23 symbols with three occurrences (its comments are what the calls return).</summary>
    [Test]
    public void TheReadmeSampleOfTheLongApi_RunsAsWritten()
    {
        using var dir = new TempDir();
        string path = SesaTestFile.Write(dir, "GATTACAxGATTACAyGATTACA");
        using EsaSuffixTree big = SuffixIndexFactory.OpenIndex(path);   // any container the reader holds, above 2^31 symbols too (Open refuses it above IndexLimits.MaxFacadeText)
        long count = big.LongCount("GATTACA");                                    // a 64-bit count; the empty pattern counts the text length
        Span<long> page = stackalloc long[16];
        int got = big.Locate("GATTACA", skip: 0, page);                           // up to 16 positions in suffix-array order; add got to skip for the next page, a skip above 2^31 is fine
        long[] firstThree = big.EnumerateOccurrences("GATTACA").Take(3).ToArray(); // lazy: the list of a pattern with 3 x 10^9 occurrences is never built
        bool found = big.TryFind("GATTACA", out IndexLocus locus);                // the locus of the pattern: walk on with TryExtendRight, TryChild, TrySuffixLink
        Assert.That(count, Is.EqualTo(3));
        Assert.That(got, Is.EqualTo(3));
        Assert.That(page[..got].ToArray().Order(), Is.EqualTo(new long[] { 0, 8, 16 }));
        Assert.That(firstThree.Order(), Is.EqualTo(new long[] { 0, 8, 16 }));
        Assert.That(found, Is.True);
        Assert.That(big.Count(locus), Is.EqualTo(3));
        Assert.That(big.LongCount(string.Empty), Is.EqualTo(23));
        Assert.That(big.TryExtendRight(locus, 'x', out IndexLocus next), Is.True, "walk on with TryExtendRight");
        Assert.That(big.Count(next), Is.EqualTo(1));
    }

    [Test]
    public void TheLongEntry_HasTheSameLimitAsTheContainerFormat_AndTheFacadeEntryHasTheTable()
    {
        // the guards without a container of that size (the containers of the limits are in OpenIndexLargeTests): the 32-bit entry's guard is MaxFacadeText, the long entry has none of its own
        Assert.DoesNotThrow(() => EsaSuffixTree.EnsureTextLength(IndexLimits.MaxFacadeText));
        Assert.Throws<NotSupportedException>(() => EsaSuffixTree.EnsureTextLength(IndexLimits.MaxFacadeText + 1));
    }
}
