using System.Buffers.Binary;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>
/// S3.4, the decision of row R7 (RMQ): a container that was built resumable has no RMQ section (<see cref="EsaBuildOptions.IncludeRmq"/> refuses <see cref="EsaBuildOptions.Resume"/>), so that <c>ms[]</c> over it above the stated n is
/// <c>Unsupported</c>; <see cref="EsaRmqWriter.AddRmqSection"/> gives it the section afterwards. The oracle of the bytes is the container that the builder writes with <c>IncludeRmq</c> (the file is equal byte for byte), the section is the one that the
/// definition says (<see cref="SesaTestFile.RmqBytes"/>), and a container that the writer refuses, or that a crash interrupted, ends as it was or as the finished container.
/// </summary>
[TestFixture]
[HangLimit(120)]
public class MsRmqWriterTests
{
    public static IEnumerable<TestCaseData> Texts()
    {
        yield return new TestCaseData("a").SetArgDisplayNames("a (one LCP level of one entry)");
        yield return new TestCaseData("ab").SetArgDisplayNames("ab");
        yield return new TestCaseData("aaaa").SetArgDisplayNames("aaaa");
        yield return new TestCaseData("banana").SetArgDisplayNames("banana");
        yield return new TestCaseData("mississippi").SetArgDisplayNames("mississippi");
        yield return new TestCaseData(StringFamilies.RandomDna(31, 1)).SetArgDisplayNames("dna 31 (32 LCP entries: one block)");
        yield return new TestCaseData(StringFamilies.RandomDna(32, 2)).SetArgDisplayNames("dna 32 (33 entries: two blocks)");
        yield return new TestCaseData(StringFamilies.RandomDna(33, 3)).SetArgDisplayNames("dna 33");
        yield return new TestCaseData(StringFamilies.RandomDna(1_023, 4)).SetArgDisplayNames("dna 1023 (1,024 entries: 32 blocks, one level above)");
        yield return new TestCaseData(StringFamilies.RandomDna(1_024, 5)).SetArgDisplayNames("dna 1024 (33 blocks: a partial group above)");
        yield return new TestCaseData(StringFamilies.RandomDna(1_025, 6)).SetArgDisplayNames("dna 1025");
        yield return new TestCaseData(StringFamilies.RandomDna(5_000, 7)).SetArgDisplayNames("dna 5000");
        yield return new TestCaseData(StringFamilies.RandomDna(32_767, 8)).SetArgDisplayNames("dna 32767 (32,768 entries: 1,024 blocks, 32 above, 1)");
        yield return new TestCaseData(StringFamilies.RandomDna(32_768, 9)).SetArgDisplayNames("dna 32768 (a partial group at the third level)");
        yield return new TestCaseData(StringFamilies.RandomDna(100_000, 10)).SetArgDisplayNames("dna 100000 (four levels)");
        yield return new TestCaseData(StringFamilies.RandomProtein(20_000, 11)).SetArgDisplayNames("protein 20000 (a larger alphabet)");
        yield return new TestCaseData(new string('a', 3_000)).SetArgDisplayNames("a^3000 (escapes of the 8-bit LCP array)");
        yield return new TestCaseData(new string('a', 70_000)).SetArgDisplayNames("a^70000 (a 32-bit LCP array, no escapes)");
        yield return new TestCaseData(new string('a', 200_000)).SetArgDisplayNames("a^200000 (most entries reach 65,535: a 32-bit LCP array)");
        string a = StringFamilies.RandomDna(5_000, 12);
        yield return new TestCaseData(a + a[1_000..4_000] + StringFamilies.RandomDna(100, 13)).SetArgDisplayNames("dna with a repeat of 3,000 (escapes, an overflow list)");
        string b = StringFamilies.RandomDna(80_000, 14);
        yield return new TestCaseData(b + b[..70_000]).SetArgDisplayNames("dna with a repeat of 70,000 (16-bit escapes or 32-bit entries)");
        string period = StringFamilies.RandomDna(7, 15);
        yield return new TestCaseData(WithRepeat(60_000, 400, 16)).SetArgDisplayNames("dna 60000 with a repeat of 400 (8-bit entries with an overflow list)");
        yield return new TestCaseData(WithRepeat(500_000, 70_000, 17)).SetArgDisplayNames("dna 500000 with a repeat of 70,000 (16-bit entries with an overflow list)");
        yield return new TestCaseData(string.Concat(Enumerable.Repeat(period, 9_000))).SetArgDisplayNames("(period of 7)^9000");
        yield return new TestCaseData(string.Concat(Enumerable.Repeat("ab", 20_000))).SetArgDisplayNames("(ab)^20000");
    }

    /// <summary>A random text of <paramref name="n"/> symbols in which a piece of <paramref name="repeat"/> symbols occurs twice (a few entries of the LCP array reach 255 or 65,535 and are escaped).</summary>
    private static string WithRepeat(int n, int repeat, ulong seed)
    {
        string a = StringFamilies.RandomDna(n, seed);
        return a[..(n / 2)] + a[1_000..(1_000 + repeat)] + a[(n / 2)..];
    }

    private static string Build(TempDir dir, string text, string name, bool rmq)
    {
        string input = SesaRun.WriteInput(dir, text, name + ".txt");
        string outDir = dir.Sub("out-" + name);
        Directory.CreateDirectory(outDir);
        string target = Path.Combine(outDir, name + ".sesa");
        _ = SesaBuilder.Build(input, target, new SesaBuildOptions { Threads = 2, Fsync = false, MeasureRss = false, IncludeRmq = rmq });
        return target;
    }

    private static long[] Lengths(EsaSuffixTree tree, string query)
    {
        var lengths = new long[query.Length];
        MatchingStatistics.Fill(tree, query, lengths);
        return lengths;
    }

    private static string QueryOf(string text)
    {
        // pieces of the text with a changed letter in each, and the text reversed: matches that end, restart and run through the end of the text
        var q = new System.Text.StringBuilder();
        int piece = Math.Max(1, text.Length / 7);
        for (int from = 0; from < text.Length; from += piece)
        {
            string s = text.Substring(from, Math.Min(piece, text.Length - from));
            q.Append(s).Append(s.Length > 3 ? s[1] == 'x' ? 'y' : 'x' : 'x').Append(s.Length > 2 ? s[1..] : s);
        }

        q.Append(text.Reverse().ToArray());
        return q.ToString();
    }

    [TestCaseSource(nameof(Texts))]
    public void AddedSection_IsTheSectionOfTheBuilderWithIncludeRmq_ByteForByte(string text)
    {
        using var dir = new TempDir();
        string with = Build(dir, text, "with", rmq: true);
        string without = Build(dir, text, "without", rmq: false);
        long written = EsaRmqWriter.AddRmqSection(without, fsync: text.Length % 2 == 0);
        Assert.That(written, Is.EqualTo(RmqWriter.LengthFor(text.Length + 1)), "the bytes of the section");
        Assert.That(File.ReadAllBytes(without), Is.EqualTo(File.ReadAllBytes(with)), "the file of a container built without the section and given it is the file that the builder writes with it");
        Assert.That(File.Exists(without + ".header.bak"), Is.False, "the copy of the old page is gone once the new one is written");
    }

    [TestCaseSource(nameof(Texts))]
    public void AddedSection_IsThePyramidOfTheDefinition_AndTheContainerOpensAtEveryLevel_AndAnswersLikeTheIndexInMemory(string text)
    {
        using var dir = new TempDir();
        string path = Build(dir, text, "t", rmq: false);
        _ = EsaRmqWriter.AddRmqSection(path, fsync: false);
        SesaOracle f = SesaOracle.Read(path);
        byte[] expected = SesaTestFile.RmqBytes(EsaIndex.Build(text).Lcp.ToArray(), SesaFormat.RmqFanout);
        OracleSection s = f.Get(SesaFormat.KindRmq);
        Assert.That((s.Flags, s.Count, s.ElemWidth, s.Codec, s.Param0, s.Param1, s.Length), Is.EqualTo((SesaFormat.FlagHasCrc, (long)expected.Length / 4, 4, 1, (long)SesaFormat.RmqFanout, 0L, (long)expected.Length)), "optional, a CRC, 4-byte entries, codec 1, PARAM0 the fanout");
        Assert.That(f.Payload(s), Is.EqualTo(expected), "the levels of the definition");
        Assert.That(s.Crc, Is.EqualTo(SesaOracle.Crc32cBitwise(expected)), "its CRC-32C");
        f.AssertConforms("with the added RMQ", psiExpected: true);
        string query = QueryOf(text);
        using EsaSuffixTree memory = EsaSuffixTree.Build(text);
        long[] want = Lengths(memory, query);
        foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Header, EsaValidationLevel.Sections, EsaValidationLevel.Structure })
        {
            using EsaSuffixTree tree = SesaTestFile.Open(path, level, EsaAccessMode.Checked, sha: true);
            Assert.That(tree.NodeCount, Is.EqualTo(memory.NodeCount), $"{level}");
            Assert.That(tree.LongestRepeatedSubstring(), Is.EqualTo(memory.LongestRepeatedSubstring()), $"{level}");
            Assert.That(Lengths(tree, query), Is.EqualTo(want), $"{level}: the matching statistics over the container with the added section");
        }
    }

    [Test]
    public void AnOverflowListOfMoreThanOneBlockOfPairs_IsReadBlock_By_Block_AndTheSectionIsTheBuilders()
    {
        // 16 * escapes <= n puts the 8-bit array with an overflow list in charge: more than 65,536 pairs (the block of the cursor) need a repeat of more than 66,000 symbols in a text of more than 1,048,576
        using var dir = new TempDir();
        string text = WithRepeat(1_200_000, 70_000, 18);
        string with = Build(dir, text, "with", rmq: true);
        string without = Build(dir, text, "without", rmq: false);
        SesaOracle o = SesaOracle.Read(without);
        Assert.That(o.Get(SesaFormat.KindLcp).Codec, Is.EqualTo(1), "an 8-bit array");
        Assert.That(o.Get(SesaFormat.KindLcpOverflow).Count, Is.GreaterThan(65_536), "more pairs than one block of the cursor");
        Assert.That(EsaRmqWriter.AddRmqSection(without, fsync: false), Is.EqualTo(RmqWriter.LengthFor(text.Length + 1)));
        Assert.That(File.ReadAllBytes(without), Is.EqualTo(File.ReadAllBytes(with)));
    }

    [Test]
    public void TheTexts_CoverEveryWidthOfTheLcpArray_WithAndWithoutAnOverflowList_AndEveryDepthOfThePyramid()
    {
        var seen = new HashSet<string>();
        var depths = new HashSet<int>();
        foreach (TestCaseData t in Texts())
        {
            var text = (string)t.Arguments[0]!;
            LcpChildCase c = LcpChildCase.Of(text);
            seen.Add($"{c.Lcp.Kind}{(c.Lcp.OverflowCount > 0 ? "+overflow" : string.Empty)}");
            int depth = 0;
            for (long size = text.Length + 1; size > 1; size = (size + SesaFormat.RmqFanout - 1) / SesaFormat.RmqFanout) depth++;
            depths.Add(depth);
        }

        Assert.That(seen, Is.SupersetOf(new[] { "U8", "U8+overflow", "U16", "U16+overflow", "U32" }), string.Join(", ", seen));
        Assert.That(depths, Is.SupersetOf(new[] { 1, 2, 3, 4 }), "pyramids of one to four levels");
    }

    [Test]
    public void ASecondCall_AndAContainerBuiltWithTheSection_AreNotChanged_AndReturnZero()
    {
        using var dir = new TempDir();
        string text = StringFamilies.RandomDna(4_000, 21);
        string built = Build(dir, text, "built", rmq: true);
        byte[] before = File.ReadAllBytes(built);
        Assert.That(EsaRmqWriter.AddRmqSection(built), Is.Zero, "the section is there");
        Assert.That(File.ReadAllBytes(built), Is.EqualTo(before));
        string added = Build(dir, text, "added", rmq: false);
        Assert.That(EsaRmqWriter.AddRmqSection(added), Is.EqualTo(RmqWriter.LengthFor(text.Length + 1)));
        Assert.That(EsaRmqWriter.AddRmqSection(added), Is.Zero, "a second call finds the section");
        Assert.That(File.ReadAllBytes(added), Is.EqualTo(before), "and the file is the one of the build with the section");
    }

    [Test]
    public void AContainerBuiltWithoutPsi_GetsTheSectionToo()
    {
        using var dir = new TempDir();
        string text = StringFamilies.RandomDna(6_000, 22);
        string input = SesaRun.WriteInput(dir, text);
        string without = dir.File("nopsi.sesa"), with = dir.File("nopsi-rmq.sesa");
        _ = SesaBuilder.Build(input, without, new SesaBuildOptions { Threads = 2, Fsync = false, MeasureRss = false, IncludePsi = false });
        _ = SesaBuilder.Build(input, with, new SesaBuildOptions { Threads = 2, Fsync = false, MeasureRss = false, IncludePsi = false, IncludeRmq = true });
        _ = EsaRmqWriter.AddRmqSection(without);
        Assert.That(File.ReadAllBytes(without), Is.EqualTo(File.ReadAllBytes(with)));
    }

    [Test]
    public void AContainerOfAResumableBuild_GetsTheSection_AndIsOpenedAndQueriedAsAfterTheOption()
    {
        using var dir = new TempDir();
        string text = StringFamilies.RandomDna(30_000, 23);
        string input = SesaRun.WriteInput(dir, text);
        string scratch = dir.Sub("scratch");
        Directory.CreateDirectory(scratch);
        string path = dir.File("resumable.sesa");
        _ = EsaIndexBuilder.Build(IIndexInput.FromTextFile(input), path, new EsaBuildOptions { Threads = 2, Resume = true, Fsync = false, ScratchDirectory = scratch });
        Assert.That(SesaOracle.Read(path).Find(SesaFormat.KindRmq), Is.Null, "a resumable build does not record the section");
        long written = EsaRmqWriter.AddRmqSection(path);
        Assert.That(written, Is.EqualTo(RmqWriter.LengthFor(text.Length + 1)));
        SesaOracle f = SesaOracle.Read(path);
        Assert.That(f.Payload(SesaFormat.KindRmq), Is.EqualTo(SesaTestFile.RmqBytes(EsaIndex.Build(text).Lcp.ToArray(), SesaFormat.RmqFanout)));
        string query = QueryOf(text);
        using EsaSuffixTree memory = EsaSuffixTree.Build(text);
        using EsaSuffixTree tree = SesaTestFile.Open(path, EsaValidationLevel.Structure, EsaAccessMode.Checked, sha: true);
        Assert.That(Lengths(tree, query), Is.EqualTo(Lengths(memory, query)));
        Assert.That(tree.Index.NavigationSections().Rmq, Is.Not.Null, "the navigation sections of the container have the pyramid");
    }

    [Test]
    public void NotAContainer_Truncated_DamagedHeader_MissingFile_AreRefusedByName_AndTheFileIsNotTouched()
    {
        using var dir = new TempDir();
        string junk = dir.File("junk.bin");
        File.WriteAllBytes(junk, Enumerable.Range(0, 9_000).Select(i => (byte)(i * 31)).ToArray());
        byte[] before = File.ReadAllBytes(junk);
        InvalidDataException e = Assert.Throws<InvalidDataException>(() => EsaRmqWriter.AddRmqSection(junk))!;
        Assert.That(e.Message, Does.Contain("magic"));
        Assert.That(File.ReadAllBytes(junk), Is.EqualTo(before));

        string small = dir.File("small.bin");
        File.WriteAllBytes(small, new byte[100]);
        Assert.That(Assert.Throws<InvalidDataException>(() => EsaRmqWriter.AddRmqSection(small))!.Message, Does.Contain("truncated"));

        string path = Build(dir, StringFamilies.RandomDna(2_000, 24), "damaged", rmq: false);
        byte[] image = File.ReadAllBytes(path);
        image[20] ^= 0x10; // TEXT_LEN, under the header CRC-32C
        File.WriteAllBytes(path, image);
        Assert.That(Assert.Throws<InvalidDataException>(() => EsaRmqWriter.AddRmqSection(path))!.Message, Does.Contain("CRC-32C"));
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(image));

        Assert.Throws<FileNotFoundException>(() => EsaRmqWriter.AddRmqSection(dir.File("nothing.sesa")));
        Assert.Throws<ArgumentException>(() => EsaRmqWriter.AddRmqSection(string.Empty));
        Assert.Throws<ArgumentNullException>(() => EsaRmqWriter.AddRmqSection(null!));
    }

    [Test]
    public void AContainerOf5BytePositions_AndOneWithA64BitLcp_AreRefusedByName_AndTheFileIsNotTouched()
    {
        using var dir = new TempDir();
        string text = StringFamilies.RandomDna(3_000, 25);
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(text));
        string wide = dir.File("wide5.sesa");
        File.WriteAllBytes(wide, Sesa5Encoder.Encode(image));
        byte[] before = File.ReadAllBytes(wide);
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => EsaRmqWriter.AddRmqSection(wide))!;
        Assert.That(e.Message, Does.Contain("5-byte positions"));
        Assert.That(File.ReadAllBytes(wide), Is.EqualTo(before));

        byte[] patched = (byte[])image.Clone();
        OracleSection lcp = SesaOracle.FromBytes(image).Get(SesaFormat.KindLcp);
        BinaryPrimitives.WriteInt32LittleEndian(patched.AsSpan(128 + (64 * lcp.Index) + 36), SesaFormat.LcpCodecU64);
        BinaryPrimitives.WriteUInt16LittleEndian(patched.AsSpan(10), SesaFormat.VersionMinor11);
        SesaTestFile.ResealHeader(patched);
        string u64 = dir.File("u64.sesa");
        File.WriteAllBytes(u64, patched);
        Assert.That(Assert.Throws<NotSupportedException>(() => EsaRmqWriter.AddRmqSection(u64))!.Message, Does.Contain("64-bit LCP"));
        Assert.That(File.ReadAllBytes(u64), Is.EqualTo(patched));
    }

    [Test]
    public void ATableWithoutRoom_AndAPageThatTheWriterWouldNotReproduce_AreRefused_AndTheFileIsNotTouched()
    {
        using var dir = new TempDir();
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(StringFamilies.RandomDna(2_000, 26)));
        SesaOracle o = SesaOracle.FromBytes(image);
        var header = new SesaHeader { TextLength = o.TextLen, NodeCount = o.NodeCount, FileSize = o.FileSize, LrsDepth = o.LrsDepth, LrsRank = o.LrsRank, PosWidth = o.PosWidth, Sigma = o.Sigma, TextSha256 = o.TextSha256, BuildFlags = o.BuildFlags };
        List<SesaSection> sections = [.. o.Sections.Select(s => new SesaSection(s.Kind, s.Flags, s.Offset, s.Length, s.Count, s.ElemWidth, s.Codec, s.Param0, s.Param1, s.Crc))];
        while (sections.Count < SesaFormat.MaxSections) sections.Add(new SesaSection(100 + sections.Count, 0, o.FileSize, 0, 0, 0, 0, 0, 0, 0));
        byte[] full = (byte[])image.Clone();
        SesaFormat.EncodeHeaderPage(header, sections, withMagic: true).CopyTo(full, 0);
        string path = dir.File("full.sesa");
        File.WriteAllBytes(path, full);
        Assert.That(Assert.Throws<NotSupportedException>(() => EsaRmqWriter.AddRmqSection(path))!.Message, Does.Contain("no room"));
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(full));

        byte[] later = (byte[])image.Clone();
        BinaryPrimitives.WriteUInt16LittleEndian(later.AsSpan(10), 7); // a later minor version: the page is not what this writer writes for it
        SesaTestFile.ResealHeader(later);
        string laterPath = dir.File("later.sesa");
        File.WriteAllBytes(laterPath, later);
        Assert.That(Assert.Throws<InvalidDataException>(() => EsaRmqWriter.AddRmqSection(laterPath))!.Message, Does.Contain("reproduces"));
        Assert.That(File.ReadAllBytes(laterPath), Is.EqualTo(later));
    }

    [Test]
    public void AnOverflowListThatDoesNotMatchTheEscapes_IsInvalidData_AndTheFileEndsAsItWas()
    {
        using var dir = new TempDir();
        string text = WithRepeat(60_000, 400, 32);
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(text));
        OracleSection overflow = SesaOracle.FromBytes(image).Get(SesaFormat.KindLcpOverflow);
        BinaryPrimitives.WriteUInt32LittleEndian(image.AsSpan((int)overflow.Offset + (8 * 3)), BinaryPrimitives.ReadUInt32LittleEndian(image.AsSpan((int)overflow.Offset + (8 * 3))) + 5);
        SesaTestFile.Reseal(image);
        string path = dir.File("badoverflow.sesa");
        File.WriteAllBytes(path, image);
        Assert.That(Assert.Throws<InvalidDataException>(() => EsaRmqWriter.AddRmqSection(path))!.Message, Does.Contain("overflow"));
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(image), "what the call appended is cut off again");
        Assert.That(File.Exists(path + ".header.bak"), Is.False);
    }

    [Test]
    public void ACancelledCall_LeavesTheContainerAsItWas()
    {
        using var dir = new TempDir();
        string path = Build(dir, StringFamilies.RandomDna(9_000, 27), "cancel", rmq: false);
        byte[] before = File.ReadAllBytes(path);
        using var source = new CancellationTokenSource();
        source.Cancel();
        Assert.Throws<OperationCanceledException>(() => EsaRmqWriter.AddRmqSection(path, cancellation: source.Token));
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(before));
        Assert.That(File.Exists(path + ".header.bak"), Is.False);
        Assert.That(EsaRmqWriter.AddRmqSection(path), Is.GreaterThan(0), "and the next call does its work");
    }

    [Test]
    public void ACrashAfterTheDataAndBeforeTheHeader_IsRepairedByTheNextCall()
    {
        using var dir = new TempDir();
        string text = StringFamilies.RandomDna(12_000, 28);
        string with = Build(dir, text, "with", rmq: true);
        string path = Build(dir, text, "crash", rmq: false);
        byte[] old = File.ReadAllBytes(path);
        byte[] garbage = new byte[10_000];
        new Random(5).NextBytes(garbage);
        File.WriteAllBytes(path, [.. old, .. garbage]); // the data of an interrupted call: past FILE_SIZE, the old page
        Assert.That(EsaRmqWriter.AddRmqSection(path), Is.GreaterThan(0));
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(File.ReadAllBytes(with)));
    }

    [Test]
    public void ACrashInTheWriteOfTheHeaderPage_IsPutBackFromTheCopy_AndTheCallIsFinished()
    {
        using var dir = new TempDir();
        string text = StringFamilies.RandomDna(12_000, 29);
        string with = Build(dir, text, "with", rmq: true);
        string path = Build(dir, text, "torn", rmq: false);
        byte[] old = File.ReadAllBytes(path);
        byte[] done = File.ReadAllBytes(with);
        // the data are in the file, the page is the start of the new one and the rest of the old one (the write was torn: the table and the CRC-32C do not agree), the copy of the old page is beside it
        byte[] torn = (byte[])done.Clone();
        old.AsSpan(300, SesaFormat.PageBytes - 300).CopyTo(torn.AsSpan(300));
        Assert.That(torn.AsSpan(0, SesaFormat.PageBytes).SequenceEqual(done.AsSpan(0, SesaFormat.PageBytes)), Is.False, "the page is torn");
        File.WriteAllBytes(path, torn);
        File.WriteAllBytes(path + ".header.bak", old[..SesaFormat.PageBytes]);
        Assert.That(EsaRmqWriter.AddRmqSection(path), Is.GreaterThan(0));
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(done));
        Assert.That(File.Exists(path + ".header.bak"), Is.False);
    }

    [Test]
    public void ACrashAfterTheHeaderAndBeforeTheCopyIsDeleted_LeavesTheFinishedContainer_AndTheNextCallDeletesTheCopy()
    {
        using var dir = new TempDir();
        string text = StringFamilies.RandomDna(12_000, 30);
        string with = Build(dir, text, "with", rmq: true);
        string path = Build(dir, text, "late", rmq: false);
        byte[] old = File.ReadAllBytes(path);
        File.Copy(with, path, overwrite: true);
        File.WriteAllBytes(path + ".header.bak", old[..SesaFormat.PageBytes]);
        Assert.That(EsaRmqWriter.AddRmqSection(path), Is.Zero, "the section is there");
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(File.ReadAllBytes(with)));
        Assert.That(File.Exists(path + ".header.bak"), Is.False);
    }

    [Test]
    public void AContainerOfTheEmptyText_HasNoLevelToWrite_ReturnsZero_AndIsNotChanged()
    {
        using var dir = new TempDir();
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(string.Empty));
        string path = dir.File("empty.sesa");
        File.WriteAllBytes(path, image);
        Assert.That(EsaRmqWriter.AddRmqSection(path), Is.Zero);
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(image));
    }

    public static IEnumerable<TestCaseData> DamagedTables()
    {
        yield return new TestCaseData("lcp-count", "LCP section has").SetArgDisplayNames("the LCP entry has one entry too many");
        yield return new TestCaseData("lcp-width", "ELEM_WIDTH").SetArgDisplayNames("the LCP entry has a width that its codec does not have");
        yield return new TestCaseData("lcp-length", "LENGTH").SetArgDisplayNames("the LCP entry has a length that is not COUNT * ELEM_WIDTH");
        yield return new TestCaseData("lcp-codec", "LCP codec").SetArgDisplayNames("an LCP codec that does not exist");
        yield return new TestCaseData("inside-the-page", "lies outside").SetArgDisplayNames("a section that starts inside the header page");
        yield return new TestCaseData("past-the-end", "lies outside").SetArgDisplayNames("the last section ends past FILE_SIZE");
        yield return new TestCaseData("size-beyond", "the last section ends").SetArgDisplayNames("FILE_SIZE is past the end of the last section");
        yield return new TestCaseData("unmatched-pair", "does not match the escapes").SetArgDisplayNames("a pair of the overflow list that no escape asks for");
        yield return new TestCaseData("unmatched-first", "has no pair in the overflow list").SetArgDisplayNames("a pair of the overflow list that no escape asks for, in front of the others");
        yield return new TestCaseData("one-byte-short", "FILE_SIZE is").SetArgDisplayNames("the file is one byte shorter than FILE_SIZE");
        yield return new TestCaseData("major-version", "major version").SetArgDisplayNames("a major version that this writer does not read");
    }

    private static void Damage(string name, byte[] image, SesaOracle o)
    {
        switch (name)
        {
            case "lcp-count": Bump(image, o, SesaFormat.KindLcp, 24, 1); break;
            case "lcp-width": Bump(image, o, SesaFormat.KindLcp, 32, 1); break;
            case "lcp-length": Bump(image, o, SesaFormat.KindLcp, 16, -1); break;
            case "lcp-codec": SetCodec(image, o, 9); break;
            case "inside-the-page": Bump(image, o, SesaFormat.KindAlphabet, 8, 100 - (int)o.Get(SesaFormat.KindAlphabet).Offset); break;
            case "past-the-end": Bump(image, o, o.Sections.OrderBy(x => x.Offset).Last().Kind, 16, 10); break;
            case "size-beyond": BinaryPrimitives.WriteInt64LittleEndian(image.AsSpan(32), BinaryPrimitives.ReadInt64LittleEndian(image.AsSpan(32)) + 64); break;
            case "unmatched-pair": RemoveLastEscape(image, o); break;
            case "unmatched-first": RemoveFirstEscape(image, o); break;
            case "one-byte-short": break;
            case "major-version": BinaryPrimitives.WriteUInt16LittleEndian(image.AsSpan(8), 2); break;
            default: throw new ArgumentOutOfRangeException(nameof(name), name, "no such damage");
        }
    }

    private static void Bump(byte[] image, SesaOracle o, int kind, int field, int by)
    {
        int at = 128 + (64 * o.Get(kind).Index) + field;
        if (field is 32 or 36) BinaryPrimitives.WriteInt32LittleEndian(image.AsSpan(at), BinaryPrimitives.ReadInt32LittleEndian(image.AsSpan(at)) + by);
        else BinaryPrimitives.WriteInt64LittleEndian(image.AsSpan(at), BinaryPrimitives.ReadInt64LittleEndian(image.AsSpan(at)) + by);
    }

    private static void SetCodec(byte[] image, SesaOracle o, int codec) => BinaryPrimitives.WriteInt32LittleEndian(image.AsSpan(128 + (64 * o.Get(SesaFormat.KindLcp).Index) + 36), codec);

    /// <summary>The first escape of the base array becomes a small value: the first pair of the overflow list is in front of the pair that the next escape asks for.</summary>
    private static void RemoveFirstEscape(byte[] image, SesaOracle o)
    {
        OracleSection lcp = o.Get(SesaFormat.KindLcp);
        Assert.That(lcp.Codec, Is.EqualTo(1), "an 8-bit array with escapes");
        for (long i = lcp.Offset; i < lcp.Offset + lcp.Length; i++)
        {
            if (image[i] != byte.MaxValue) continue;
            image[i] = 7;
            return;
        }

        Assert.Fail("no escape in the base array");
    }

    /// <summary>The last escape of the base array becomes a small value: the last pair of the overflow list is asked for by no entry.</summary>
    private static void RemoveLastEscape(byte[] image, SesaOracle o)
    {
        OracleSection lcp = o.Get(SesaFormat.KindLcp);
        Assert.That(lcp.Codec, Is.EqualTo(1), "an 8-bit array with escapes");
        for (long i = lcp.Offset + lcp.Length - 1; i >= lcp.Offset; i--)
        {
            if (image[i] != byte.MaxValue) continue;
            image[i] = 7;
            return;
        }

        Assert.Fail("no escape in the base array");
    }

    [TestCaseSource(nameof(DamagedTables))]
    public void ADamagedSectionTable_IsInvalidData_ByName_AndTheFileIsNotTouched(string name, string fragment)
    {
        using var dir = new TempDir();
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(WithRepeat(60_000, 400, 40)));
        if (name == "size-beyond") image = [.. image, .. new byte[64]];
        if (name == "one-byte-short") image = image[..^1];
        Damage(name, image, SesaOracle.FromBytes(image));
        if (name is "unmatched-pair" or "unmatched-first") SesaTestFile.Reseal(image);
        else SesaTestFile.ResealHeader(image);
        string path = dir.File(name + ".sesa");
        File.WriteAllBytes(path, image);
        Exception? e = Assert.Catch(() => EsaRmqWriter.AddRmqSection(path));
        Assert.That(e, name == "lcp-codec" ? Is.InstanceOf<NotSupportedException>().Or.InstanceOf<InvalidDataException>() : Is.InstanceOf<InvalidDataException>(), name);
        Assert.That(e!.Message, Does.Contain(fragment), name);
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(image), $"{name}: what a refused call appended is cut off again");
        Assert.That(File.Exists(path + ".header.bak"), Is.False);
    }

    [Test]
    public void ATornPageWithACopyThatIsNotAPage_IsRefusedByName_AndNothingIsDeleted()
    {
        using var dir = new TempDir();
        string path = Build(dir, StringFamilies.RandomDna(4_000, 41), "shortcopy", rmq: false);
        byte[] image = File.ReadAllBytes(path);
        image.AsSpan(0, 8).Clear();
        File.WriteAllBytes(path, image);
        File.WriteAllBytes(path + ".header.bak", new byte[100]);
        Assert.That(Assert.Throws<InvalidDataException>(() => EsaRmqWriter.AddRmqSection(path))!.Message, Does.Contain("header.bak"));
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(image));
        Assert.That(File.ReadAllBytes(path + ".header.bak"), Has.Length.EqualTo(100), "the copy is left as it is");
    }

    [Test]
    public void ARestoredPage_IsOnTheDiskBeforeTheCopyIsDeleted_EvenWhenTheCallIsThenCancelled()
    {
        using var dir = new TempDir();
        string text = StringFamilies.RandomDna(12_000, 42);
        string with = Build(dir, text, "with", rmq: true);
        string path = Build(dir, text, "torn-cancel", rmq: false);
        byte[] old = File.ReadAllBytes(path);
        byte[] torn = File.ReadAllBytes(with);
        old.AsSpan(300, SesaFormat.PageBytes - 300).CopyTo(torn.AsSpan(300));
        File.WriteAllBytes(path, torn);
        File.WriteAllBytes(path + ".header.bak", old[..SesaFormat.PageBytes]);
        using var source = new CancellationTokenSource();
        source.Cancel();
        Assert.Throws<OperationCanceledException>(() => EsaRmqWriter.AddRmqSection(path, cancellation: source.Token));
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(old), "the old page is back and the appended data are cut off: the container is the container that it was");
        Assert.That(File.Exists(path + ".header.bak"), Is.False);
    }

    /// <summary>A copy of the old page that describes ANOTHER container (an interrupted call, then the file at the path was built again and its header page was damaged) must not be put back: putting it back would describe this file by the
    /// sections of the other one and cut the file to the other's size.</summary>
    [TestCase(5_000, 20_000)]
    [TestCase(5_000, 5_000)]
    [TestCase(20_000, 5_000)]
    public void ACopyThatDescribesAnotherContainer_IsNotPutBack_AndNothingIsChanged(int firstLength, int secondLength)
    {
        using var dir = new TempDir();
        string first = Build(dir, StringFamilies.RandomDna(firstLength, 50), "first", rmq: false);
        string path = Build(dir, StringFamilies.RandomDna(secondLength, 51), "second", rmq: false);
        byte[] copy = File.ReadAllBytes(first)[..SesaFormat.PageBytes];
        File.WriteAllBytes(path + ".header.bak", copy);
        byte[] image = File.ReadAllBytes(path);
        image[120] ^= 1; // one bit of the header page: its CRC-32C no longer agrees
        File.WriteAllBytes(path, image);
        Assert.That(Assert.Throws<InvalidDataException>(() => EsaRmqWriter.AddRmqSection(path))!.Message, Does.Contain("header.bak"));
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(image), "nothing is written and nothing is cut off");
        Assert.That(File.ReadAllBytes(path + ".header.bak"), Is.EqualTo(copy), "the copy is left as it is");
    }

    [Test]
    public void AHeaderThatIsDamagedWithoutACopy_IsNotPutBack_AndIsRefusedByName()
    {
        using var dir = new TempDir();
        string path = Build(dir, StringFamilies.RandomDna(3_000, 31), "nocopy", rmq: false);
        byte[] image = File.ReadAllBytes(path);
        image.AsSpan(0, 8).Clear();
        File.WriteAllBytes(path, image);
        Assert.That(Assert.Throws<InvalidDataException>(() => EsaRmqWriter.AddRmqSection(path))!.Message, Does.Contain("magic"));
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(image));
    }
}
