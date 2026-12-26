using System.Buffers.Binary;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.S3.CollectionQueries;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.DerivedSections;

/// <summary>
/// Work package S3.8, row R8: the conventions and the edge cases of the three sections, each a named test: r = 1, 2, 3; empty documents; the widths at 2^k - 1, 2^k and 2^k + 1; the rank of a separator and the sentinel rank; the lengths at the words and the blocks of the rank
/// structures; a legacy container; the <c>ParamName</c> of every argument; the parts of the messages; a disposed tree before any other refusal; the subsets of the sections; the writers (idempotent, cancelled, interrupted); concurrent readers.
/// </summary>
[TestFixture]
public class DerivedSectionEdgeTests
{
    private static readonly string[] Known = ["AB", string.Empty, "C", "BAB"];

    private static readonly string[] Patterns = ["A", "AC", "ACG", "CG", "C", "B", "AB", "BAB", "GT", "T"];

    private static void CheckMemory(string[] docs, char sep, string where)
    {
        var tally = new Tally();
        DerivedSectionTests.CheckInMemory(tally, docs, sep, 0, Patterns, where);
        Assert.That(tally.Differences, Is.Zero, tally.First);
    }

    private static string Path(TempDir dir, byte[] image)
    {
        string path = dir.File("e" + Guid.NewGuid().ToString("N")[..10] + ".sesa");
        File.WriteAllBytes(path, image);
        return path;
    }

    [Test]
    public void OneDocument_HasAllThreeSections_AtOneBit() => CheckMemory(["ACGTACG"], '#', "r = 1");

    [Test]
    public void TwoDocuments_HaveOneBitAnEntry() => CheckMemory(["ACG", "CGT"], 'N', "r = 2");

    [Test]
    public void ThreeDocuments_HaveTwoBitsAnEntry() => CheckMemory(["ACG", "CGT", "GTA"], 'R', "r = 3");

    [Test]
    public void EmptyDocuments_InEveryPlace_AreCovered()
    {
        CheckMemory([string.Empty, "ACGT", "AC"], '#', "empty first");
        CheckMemory(["ACGT", string.Empty, "AC"], 'Y', "empty middle");
        CheckMemory(["ACGT", "AC", string.Empty], '#', "empty last");
        CheckMemory([string.Empty, string.Empty, string.Empty, "A", string.Empty], 'S', "empty around one letter");
    }

    [Test]
    public void AllDocumentsEmpty_GiveSectionsOfSeparatorsOnly()
    {
        foreach (int r in new[] { 1, 2, 3, 4, 9 })
        {
            string[] docs = [.. Enumerable.Repeat(string.Empty, r)];
            using MemoryDerived m = MemoryDerived.Of(docs, '#', DerivedKinds.All);
            long n = m.Layout.Text.Length;
            Assert.That(n, Is.EqualTo(r - 1), $"r = {r}: the text is the {r - 1} separators");
            int w = PackedOracle.ArrayWidth(r);
            int[] sa = DerivedOracle.SuffixArray(m.Layout.Text);
            for (int rank = 0; rank <= n; rank++) Assert.That(PackedOracle.Get(m.ArrayPayload!, w, rank), Is.EqualTo(DerivedOracle.Rank(m.Layout, sa[rank]) - 1), $"r = {r}, rank {rank}");
            for (long p = 0; p < n; p++) Assert.That(m.Map.DocumentOf(p), Is.EqualTo(-1L), $"r = {r}: position {p} is a separator");
        }
    }

    [Test]
    public void TheWidths_AtPowersOfTwoMinusOneAndPlusOne_AreRight()
    {
        for (int k = 1; k <= 6; k++)
        {
            foreach (int r in new[] { (1 << k) - 1, 1 << k, (1 << k) + 1 })
            {
                if (r < 1) continue;
                Assert.That(DerivedLayout.ArrayWidth(r), Is.EqualTo(r <= 2 ? 1 : k + (r > (1 << k) ? 1 : 0)), $"DOCARRAY at r = {r}");
                Assert.That(DerivedLayout.CountWidth(r), Is.EqualTo(r < (1 << k) ? k : k + 1), $"DOCCOUNT at r = {r}");
                CheckMemory(DerivedCases.OfCount(r, k), CollectionStreams.SeparatorOf(r), $"r = {r}");
            }
        }
    }

    [Test]
    public void ASeparatorRank_AndTheSentinelRank_StoreTheDocumentThatTheSeparatorEnds()
    {
        using MemoryDerived m = MemoryDerived.Of(Known, '#', CollectionSections.DocArray);
        int[] sa = DerivedOracle.SuffixArray(m.Layout.Text);
        Assert.That(sa, Is.EqualTo(new[] { 9, 2, 5, 3, 7, 0, 8, 1, 6, 4 }), "the suffix array of AB##C#BAB with the sentinel first");
        long[] stored = [.. Enumerable.Range(0, 10).Select(i => PackedOracle.Get(m.ArrayPayload!, 2, i))];
        Assert.That(stored, Is.EqualTo(new long[] { 3, 0, 2, 1, 3, 0, 3, 0, 3, 2 }));
        Assert.That(stored[0], Is.EqualTo(3), "the sentinel rank: the last document");
        Assert.That(stored[1], Is.EqualTo(0), "the separator at 2 ends document 0");
        Assert.That(stored[3], Is.EqualTo(1), "the separator at 3 ends the empty document 1");
        Assert.That(stored[2], Is.EqualTo(2), "the separator at 5 ends document 2");
        // a listing never meets such a rank: a pattern holds no separator, and a pattern whose reverse complement holds it has no hit
        long[] listed = new long[8];
        Assert.That(m.Index.ListDocuments("A", StrandMode.Forward, StrandAlphabet.Dna, 0, listed), Is.EqualTo(2));
        Assert.That(listed.Take(2).Order(), Is.EqualTo(new long[] { 0, 3 }));
    }

    [Test]
    public void TheLengthsAtTheWordsAndTheBlocks_AreCovered()
    {
        foreach (int length in new[] { 63, 64, 65, 127, 128, 129, 511, 512, 513, 1023, 1024, 1025, 1535, 1536, 1537 })
        {
            string[] docs = DerivedCases.OfTextLength(length);
            using MemoryDerived m = MemoryDerived.Of(docs, '#', CollectionSections.DocBits | CollectionSections.DocArray);
            Assert.That(m.Layout.Text.Length, Is.EqualTo(length));
            Assert.That(m.BitsPayload!.Length, Is.EqualTo(64 * ((length + 2 + 511) / 512) + 4 * (((length + 2 + 511) / 512) + 1)), $"the length of DOCBITS at n = {length}");
            Assert.That(m.BitsPayload, Is.EqualTo(DerivedOracle.DocBits(m.Layout)));
            for (long p = 0; p < length; p++)
            {
                bool has = CollectionsByDefinition.TryDocumentOf(m.Layout, p, out int document, out long offset);
                Assert.That(m.Map.DocumentOf(p, out long o), Is.EqualTo(has ? document : -1), $"n = {length}, position {p}");
                Assert.That(o, Is.EqualTo(has ? offset : -1L));
            }
        }
    }

    [Test]
    public void ALegacyContainer_IsRefusedByTheWriters_ByName()
    {
        using var dir = new TempDir();
        string path = Path(dir, CollectionSupport.Build(dir, Known, null, tag: "l").Container);
        byte[] before = File.ReadAllBytes(path);
        foreach (Func<string, long> write in new Func<string, long>[] { p => EsaDerivedSections.AddDocArraySection(p, false), p => EsaDerivedSections.AddDocCountSection(p, false), p => EsaDerivedSections.AddDocBitsSection(p, false) })
        {
            NotSupportedException e = Assert.Throws<NotSupportedException>(() => write(path))!;
            Assert.That(e.Message, Does.Contain("FastaOptions.Separator").And.Contain("separat"));
        }

        Assert.That(File.ReadAllBytes(path), Is.EqualTo(before), "the container is as it was");
        using EsaSuffixTree tree = CollectionSupport.Open(path);
        CollectionIndex index = CollectionIndex.Open(tree);
        Assert.That((index.IsLegacy, index.Sections, index.Documents.HasDocBits), Is.EqualTo((true, CollectionSections.None, false)));
    }

    [Test]
    public void TheWriters_RefuseABadPath_ByParamName()
    {
        using var dir = new TempDir();
        Assert.That(Assert.Throws<ArgumentNullException>(() => EsaDerivedSections.AddDocArraySection(null!))!.ParamName, Is.EqualTo("path"));
        Assert.That(Assert.Throws<ArgumentException>(() => EsaDerivedSections.AddDocCountSection(string.Empty))!.ParamName, Is.EqualTo("path"));
        Assert.That(Assert.Throws<ArgumentException>(() => EsaDerivedSections.AddDocBitsSection(string.Empty))!.ParamName, Is.EqualTo("path"));
        Assert.Throws<FileNotFoundException>(() => EsaDerivedSections.AddDocArraySection(dir.File("none.sesa")));
        string junk = dir.File("junk.sesa");
        File.WriteAllBytes(junk, new byte[5000]);
        Assert.That(Assert.Throws<InvalidDataException>(() => EsaDerivedSections.AddDocBitsSection(junk))!.Message, Does.Contain("not a SESA container").Or.Contain("magic"));
        File.WriteAllBytes(junk, new byte[100]);
        Assert.Throws<InvalidDataException>(() => EsaDerivedSections.AddDocArraySection(junk));
    }

    [Test]
    public void TheStatedLimits_RefuseArgumentsOutOfRange_ByParamName()
    {
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => EsaDerivedSections.DocArrayBuildBytes(-1))!.ParamName, Is.EqualTo("textLength"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => EsaDerivedSections.DocCountBuildBytes(-1, 1))!.ParamName, Is.EqualTo("textLength"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => EsaDerivedSections.DocCountBuildBytes(10, 0))!.ParamName, Is.EqualTo("documents"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => EsaDerivedSections.MaxDocCountBuildDocuments(-1))!.ParamName, Is.EqualTo("textLength"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => EsaDerivedSections.MaxDocCountBuildDocuments(10, 0))!.ParamName, Is.EqualTo("budgetBytes"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => EsaDerivedSections.MaxDocArrayTextLength(-5))!.ParamName, Is.EqualTo("budgetBytes"));
        using var dir = new TempDir();
        string path = Path(dir, CollectionSupport.Build(dir, Known, '#', tag: "b").Container);
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => EsaDerivedSections.AddDocArraySection(path, false, budgetBytes: 0))!.ParamName, Is.EqualTo("budgetBytes"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => EsaDerivedSections.AddDocCountSection(path, false, budgetBytes: -1))!.ParamName, Is.EqualTo("budgetBytes"));
        Assert.That(EsaDerivedSections.DocArrayBuildBytes(0), Is.EqualTo(StartsBitVector.BytesFor(0)), "an empty text is accepted");
        Assert.That(EsaDerivedSections.MaxDocCountBuildDocuments(long.MaxValue / 4), Is.Zero, "a text that no budget holds");
    }

    [Test]
    public void TheRoomOfTheHeaderPage_IsChecked_ForEachSectionThatIsAdded()
    {
        EsaDerivedSections.CheckRoom(sections: 60, adding: 2);
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => EsaDerivedSections.CheckRoom(sections: 62, adding: 1))!;
        Assert.That(e.Message, Does.Contain("62").And.Contain("DOCARRAY").Or.Contain("section"));
        Assert.Throws<NotSupportedException>(() => EsaDerivedSections.CheckRoom(sections: 61, adding: 2));
    }

    [Test]
    public void AContainerOfFiveBytePositions_IsRefusedByTheWriters_ByName()
    {
        using var dir = new TempDir();
        CollectionLayout layout = CollectionSupport.Layout(Known);
        var text = IngestBuild.FromText(dir, System.Text.Encoding.Latin1.GetBytes(layout.Text), SesaRun.Tiny(2), "w5");
        string path = Path(dir, Sesa5Encoder.Encode(text.Container));
        foreach (Func<string, long> write in new Func<string, long>[] { p => EsaDerivedSections.AddDocArraySection(p, false), p => EsaDerivedSections.AddDocCountSection(p, false), p => EsaDerivedSections.AddDocBitsSection(p, false) })
        {
            Assert.That(Assert.Throws<NotSupportedException>(() => write(path))!.Message, Does.Contain("5-byte"));
        }
    }

    [Test]
    public void ADisposedTree_IsRefusedAsDisposed_BeforeAnyOtherRefusal_InEveryNewMember()
    {
        using var dir = new TempDir();
        IngestBuild.Built built = DerivedBuild.Of(dir, Known, '#', DerivedKinds.All, tag: "d");
        EsaSuffixTree tree = CollectionSupport.Open(built.Target);
        CollectionIndex index = CollectionIndex.Open(tree);
        DocumentMap map = index.Documents;
        Assert.That(index.Sections, Is.EqualTo(DerivedKinds.All));
        tree.Dispose();
        Assert.Throws<ObjectDisposedException>(() => index.ListDocuments(string.Empty, StrandMode.Forward, StrandAlphabet.Dna, -1, new long[2]), "the empty pattern and a negative skip are not looked at first");
        Assert.Throws<ObjectDisposedException>(() => index.ListDocuments("A#", (StrandMode)9, null!, 0, new long[2]));
        Assert.Throws<ObjectDisposedException>(() => index.CountDocuments(string.Empty, StrandMode.Forward, StrandAlphabet.Dna));
        Assert.Throws<ObjectDisposedException>(() => index.CountDocuments("AC", (StrandMode)9, StrandAlphabet.Dna));
        Assert.Throws<ObjectDisposedException>(() => index.PrepareCounting());
        Assert.Throws<ObjectDisposedException>(() => map.DocumentOf(-5));
        Assert.Throws<ObjectDisposedException>(() => map.DocumentOf(long.MaxValue, out _));
        Assert.Throws<ObjectDisposedException>(() => map.DocumentOf(0));
        Assert.That(index.Sections, Is.EqualTo(DerivedKinds.All), "a property that is a field does not throw");
        Assert.That(map.HasDocBits, Is.True);
    }

    [Test]
    public void ASectionThatIsThere_WhileTheOthersAreNot_IsReadAlone()
    {
        using var dir = new TempDir();
        CollectionLayout layout = CollectionSupport.Layout(Known);
        foreach (CollectionSections kinds in DerivedKinds.Subsets)
        {
            IngestBuild.Built built = DerivedBuild.Of(dir, Known, '#', kinds, tag: "s" + (int)kinds);
            using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
            CollectionIndex index = CollectionIndex.Open(tree);
            Assert.That(index.Sections, Is.EqualTo(kinds));
            Assert.That(index.Documents.HasDocBits, Is.EqualTo((kinds & CollectionSections.DocBits) != 0));
            var tally = new Tally();
            CollectionChecks.ListingAndCounting(tally, index, layout, Patterns, 0, kinds.ToString());
            CollectionChecks.CountAndLocate(tally, index, layout, Patterns, 0, kinds.ToString());
            Assert.That(tally.Differences, Is.Zero, tally.First);
        }
    }

    [Test]
    public void TheCountOfADocCountSection_NeedsNoBudget()
    {
        using var dir = new TempDir();
        string[] docs = [new string('A', 600), "ACGTACGT", "CGT"];
        IngestBuild.Built with = DerivedBuild.Of(dir, docs, '#', CollectionSections.DocCount, tag: "w");
        IngestBuild.Built without = DerivedBuild.Of(dir, docs, '#', CollectionSections.None, tag: "o");
        using EsaSuffixTree a = CollectionSupport.Open(with.Target), b = CollectionSupport.Open(without.Target);
        CollectionIndex stored = CollectionIndex.Open(a, countingBudgetBytes: 1), onDemand = CollectionIndex.Open(b, countingBudgetBytes: 1);
        Assert.That(stored.CountDocuments("CGT", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(2), "through the stored counts, a budget of one byte is no obstacle");
        stored.PrepareCounting(); // nothing to build
        NotSupportedException refused = Assert.Throws<NotSupportedException>(() => onDemand.CountDocuments("CGT", StrandMode.Forward, StrandAlphabet.Dna))!;
        Assert.That(refused.Message, Does.Contain("ListDocuments"), "without the section the pass of S3.7 is refused at that budget, by name");
        long before = GC.GetAllocatedBytesForCurrentThread();
        stored.PrepareCounting();
        Assert.That(GC.GetAllocatedBytesForCurrentThread() - before, Is.LessThan(2048), "PrepareCounting with the section runs no pass");
    }

    [Test]
    public void ADocumentOf_AtTheStartsAndTheSeparators_ThroughDocBits_IsRight()
    {
        using MemoryDerived m = MemoryDerived.Of(["ACG", string.Empty, "T", "CCAT", "G"], 'W', CollectionSections.DocBits);
        CollectionLayout layout = m.Layout;
        foreach (long start in layout.Starts)
        {
            foreach (long p in new[] { start - 1, start, start + 1 })
            {
                if (p < 0 || p >= layout.Text.Length) continue;
                bool has = CollectionsByDefinition.TryDocumentOf(layout, p, out int document, out long offset);
                Assert.That(m.Map.DocumentOf(p, out long o), Is.EqualTo(has ? document : -1L), $"position {p} beside the start {start}");
                Assert.That(o, Is.EqualTo(has ? offset : -1L));
            }
        }

        Assert.That(m.Map.DocumentOf(layout.Text.Length - 1), Is.EqualTo(4L), "the last letter belongs to the last document, which has no separator after it");
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => m.Map.DocumentOf(layout.Text.Length))!.ParamName, Is.EqualTo("position"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => m.Map.DocumentOf(-1))!.ParamName, Is.EqualTo("position"));
    }

    [Test]
    public void TheWriters_AreIdempotent_AndCancellable_AndLeaveNothingBehind()
    {
        using var dir = new TempDir();
        string path = Path(dir, CollectionSupport.Build(dir, Known, '#', tag: "i").Container);
        byte[] plain = File.ReadAllBytes(path);
        using var cancelled = new CancellationTokenSource();
        cancelled.Cancel();
        Assert.Throws<OperationCanceledException>(() => EsaDerivedSections.AddDocArraySection(path, false, cancellation: cancelled.Token));
        Assert.Throws<OperationCanceledException>(() => EsaDerivedSections.AddDocCountSection(path, false, cancellation: cancelled.Token));
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(plain), "a cancelled call leaves the container as it was");
        Assert.That(Directory.EnumerateFiles(dir.Path).Select(System.IO.Path.GetFileName).Where(f => f!.StartsWith("e", StringComparison.Ordinal) || f.Contains(".bak") || f.Contains(".stage")).Count(), Is.EqualTo(1), "and no copy of the header page and no staging file");
        long first = EsaDerivedSections.AddDocBitsSection(path, false);
        Assert.That(first, Is.EqualTo(72 + 0));
        byte[] once = File.ReadAllBytes(path);
        Assert.That(EsaDerivedSections.AddDocBitsSection(path, false), Is.Zero, "a second call writes nothing");
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(once));
        Assert.That(once.Length, Is.GreaterThan(plain.Length));
        Assert.That(once.AsSpan(0, plain.Length).Length, Is.EqualTo(plain.Length));
    }

    [Test]
    public void AnInterruptedWrite_IsRepairedByTheNextCall()
    {
        using var dir = new TempDir();
        byte[] plain = CollectionSupport.Build(dir, Known, '#', tag: "r").Container;
        string expectedPath = Path(dir, plain);
        _ = EsaDerivedSections.AddDocArraySection(expectedPath, false);
        byte[] expected = File.ReadAllBytes(expectedPath);

        // the crash: the section is appended, the new header page is half written (the first bytes are not a page), the copy of the old page is beside the container
        string crashed = Path(dir, expected);
        byte[] damaged = File.ReadAllBytes(crashed);
        Array.Clear(damaged, 0, 64);
        File.WriteAllBytes(crashed, damaged);
        File.WriteAllBytes(crashed + ".header.bak", plain.AsSpan(0, 4096).ToArray());
        Assert.That(EsaDerivedSections.AddDocArraySection(crashed, false), Is.GreaterThan(0), "the next call puts the old page back, cuts the data of the interrupted call off and writes the section again");
        Assert.That(File.ReadAllBytes(crashed), Is.EqualTo(expected));
        Assert.That(File.Exists(crashed + ".header.bak"), Is.False);

        // a copy of the page of another container is not put back
        string other = Path(dir, CollectionSupport.Build(dir, ["GG", "TT"], '#', tag: "o").Container);
        byte[] damagedOther = File.ReadAllBytes(other);
        Array.Clear(damagedOther, 0, 64);
        File.WriteAllBytes(other, damagedOther);
        File.WriteAllBytes(other + ".header.bak", plain.AsSpan(0, 4096).ToArray());
        Assert.Throws<InvalidDataException>(() => EsaDerivedSections.AddDocArraySection(other, false));
        Assert.That(File.ReadAllBytes(other), Is.EqualTo(damagedOther), "nothing is changed");
    }

    [Test]
    public void ConcurrentReaders_OverOneIndexWithAllThreeSections_GiveTheSingleThreadedAnswers()
    {
        using var dir = new TempDir();
        string[] docs = [.. Enumerable.Range(0, 40).Select(k => string.Concat(Enumerable.Repeat("ACGTTGCAAC"[(k % 7)..], 6)))];
        IngestBuild.Built built = DerivedBuild.Of(dir, docs, '#', DerivedKinds.All, tag: "c");
        using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
        CollectionIndex index = CollectionIndex.Open(tree);
        string[] patterns = ["AC", "CGT", "TTG", "GCAA", "ACGTT", "CAAC", "A"];
        long[] counts = [.. patterns.Select(p => index.CountDocuments(p, StrandMode.Both, StrandAlphabet.Dna))];
        long[][] listed = [.. patterns.Select(p => DerivedCompare.ListAll(index, p, StrandMode.Both, StrandAlphabet.Dna, 5).ToArray())];
        long[] positions = [.. Enumerable.Range(0, (int)index.Documents.TextLength).Select(p => index.Documents.DocumentOf(p))];
        var failures = new List<string>();
        Parallel.For(0, 4, new ParallelOptions { MaxDegreeOfParallelism = 4 }, t =>
        {
            for (int round = 0; round < 60; round++)
            {
                int i = (round + t) % patterns.Length;
                if (index.CountDocuments(patterns[i], StrandMode.Both, StrandAlphabet.Dna) != counts[i]) lock (failures) failures.Add($"count {patterns[i]}");
                if (!DerivedCompare.ListAll(index, patterns[i], StrandMode.Both, StrandAlphabet.Dna, 3).SequenceEqual(listed[i])) lock (failures) failures.Add($"listing {patterns[i]}");
                int p = (round * 37 + t) % positions.Length;
                if (index.Documents.DocumentOf(p) != positions[p]) lock (failures) failures.Add($"position {p}");
            }
        });
        Assert.That(failures, Is.Empty);
    }

    [Test]
    public void AnEntryThatLies_IsRefusedAtOpen_ByName_AtTheHeaderLevel()
    {
        using var dir = new TempDir();
        foreach (CollectionSections one in DerivedKinds.Singles())
        {
            byte[] image = DerivedBuild.Of(dir, Known, '#', one, tag: "l" + (int)one).Container;
            OracleSection s = SesaOracle.FromBytes(image).Get(DerivedKinds.KindOf(one));
            BinaryPrimitives.WriteInt64LittleEndian(image.AsSpan(128 + (64 * s.Index) + 24), s.Count + 1000); // COUNT says more entries than the payload holds
            SesaTestFile.ResealHeader(image);
            string path = Path(dir, image);
            using EsaSuffixTree tree = CollectionSupport.Open(path, EsaValidationLevel.Header); // the Header level does not look at an entry of this kind
            InvalidDataException e = Assert.Throws<InvalidDataException>(() => CollectionIndex.Open(tree))!;
            Assert.That(e.Message, Does.Contain(DerivedKinds.NameOf(DerivedKinds.KindOf(one))), $"{one}: refused by name when a reader attaches it, never read past its mapping");
        }
    }

    [Test]
    public void AStoredCountAboveR_IsDamage_AtTheReader()
    {
        using var dir = new TempDir();
        IngestBuild.Built built = DerivedBuild.Of(dir, Known, '#', CollectionSections.DocCount, tag: "x");
        byte[] image = built.Container;
        OracleSection s = SesaOracle.FromBytes(image).Get(DerivedKinds.DocCount);
        image[(int)s.Offset + 2] |= 0xE0; // the entry 7 (bits 21 to 23: the first l-index of the interval of "B", which held 2) becomes 7, above r = 4
        string path = Path(dir, image); // the CRC of the section no longer matches: the Header level opens it all the same
        using EsaSuffixTree tree = CollectionSupport.Open(path, EsaValidationLevel.Header);
        CollectionIndex index = CollectionIndex.Open(tree);
        InvalidDataException e = Assert.Throws<InvalidDataException>(() => index.CountDocuments("B", StrandMode.Forward, StrandAlphabet.Dna))!;
        Assert.That(e.Message, Does.Contain("DOCCOUNT"));
    }

    [Test]
    public void ARunThatNestsDeeperThanTheStack_IsRefusedByName_AndLeavesTheContainerAndNothingElse()
    {
        using var dir = new TempDir();
        string[] docs = [new string('A', 3_000), "ACGT"];
        string path = Path(dir, CollectionSupport.Build(dir, docs, '#', tag: "n").Container);
        byte[] before = File.ReadAllBytes(path);
        long text = SesaOracle.FromBytes(before).TextLen;
        long exact = EsaDerivedSections.DocCountBuildBytes(text, docs.Length); // a budget that leaves the least stack: 1,024 levels
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => EsaDerivedSections.AddDocCountSection(path, false, budgetBytes: exact))!;
        Assert.That(e.Message, Does.Contain("nest").And.Contain("1024"));
        Assert.That(File.ReadAllBytes(path), Is.EqualTo(before), "the container is as it was");
        Assert.That(Directory.EnumerateFiles(dir.Path, "*", SearchOption.TopDirectoryOnly).Where(f => f.Contains(".stage") || f.Contains(".bak")), Is.Empty, "no staging file, no copy of the header page");
        Assert.That(EsaDerivedSections.AddDocCountSection(path, false, budgetBytes: exact + (32 * 4_000)), Is.GreaterThan(0), "with room for the stack the same collection is counted");
    }

    [Test]
    public void ACollectionOfOneDocument_BuiltWithTheOptionsThroughThePublicBuilder_HasTheSections()
    {
        using var dir = new TempDir();
        string input = dir.File("one.fa"), target = dir.File("one.sesa"), scratch = dir.Sub("s");
        Directory.CreateDirectory(scratch);
        File.WriteAllBytes(input, CollectionSupport.Fasta(["ACGTACGTTGCA"]));
        _ = EsaIndexBuilder.Build(IIndexInput.FromFasta(input, new FastaOptions { Separator = '#' }), target, new EsaBuildOptions { IncludeDocArray = true, IncludeDocCount = true, IncludeDocBits = true, Fsync = false, ScratchDirectory = scratch });
        using EsaSuffixTree tree = CollectionSupport.Open(target);
        CollectionIndex index = CollectionIndex.Open(tree);
        Assert.That(index.Sections, Is.EqualTo(DerivedKinds.All));
        Assert.That(index.CountDocuments("ACG", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(1));
        Assert.That(index.Documents.DocumentOf(5, out long offset), Is.Zero);
        Assert.That(offset, Is.EqualTo(5));
        SesaOracle o = SesaOracle.FromBytes(File.ReadAllBytes(target));
        Assert.That((o.Get(DerivedKinds.DocArray).Param0, o.Get(DerivedKinds.DocCount).Param0), Is.EqualTo((1L, 1L)), "one document: one bit an entry in both");
    }

    [Test]
    public void TheMessages_OfTheRefusals_NameTheirParts()
    {
        using var dir = new TempDir();
        string path = Path(dir, CollectionSupport.Build(dir, Known, null, tag: "m").Container);
        NotSupportedException legacy = Assert.Throws<NotSupportedException>(() => EsaDerivedSections.AddDocCountSection(path, false))!;
        Assert.That(legacy.Message, Does.Contain("COLLECTION").Or.Contain("separat"));
        Assert.That(legacy.Message, Does.Contain("FastaOptions.Separator"));
        string separated = Path(dir, CollectionSupport.Build(dir, Known, '#', tag: "n").Container);
        NotSupportedException budget = Assert.Throws<NotSupportedException>(() => EsaDerivedSections.AddDocCountSection(separated, false, budgetBytes: 100))!;
        string m = budget.Message;
        Assert.That(m, Does.Contain("4 documents").And.Contain("9 letters").And.Contain("100").And.Contain("ListDocuments"));
        Assert.That(m, Does.Contain(EsaDerivedSections.DocCountBuildBytes(9, 4).ToString(System.Globalization.CultureInfo.InvariantCulture)));
    }
}
