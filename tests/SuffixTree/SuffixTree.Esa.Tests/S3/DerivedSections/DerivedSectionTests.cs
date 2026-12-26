extern alias FrozenS2;

using System.Buffers.Binary;
using System.Security.Cryptography;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;
using SuffixTree.Esa.Tests.S3.CollectionQueries;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Indexing;
using Frozen = FrozenS2::SuffixTree.Esa.FrozenS2.FrozenS2Reader;

namespace SuffixTree.Esa.Tests.S3.DerivedSections;

/// <summary>
/// Work package S3.8, rows R2, R5, R6 and R17: the derived sections <c>DOCARRAY</c> (kind 17), <c>DOCCOUNT</c> (18) and <c>DOCBITS</c> (19). The bytes of each are pinned from a hand computation and equal an independent encoder; a container built without the
/// options is byte for byte the container of the S3.7 head; the frozen S2 reader opens a container with each section and with all three; the answers of a collection are identical with and without the sections; the largest r of each build is stated and
/// refused by name beyond it; the builder and the writers write the same bytes.
/// </summary>
[TestFixture]
public class DerivedSectionTests
{
    private static readonly string[] Known = ["AB", string.Empty, "C", "BAB"];

    private static string HeadHashes => Path.Combine(CorpusManifest.RepositoryRoot(), "docs", "refactoring", "suffix-tree-upgrade", "analysis", "s3", "s38", "results", "s37_head_hashes.tsv");

    [Test]
    public void GoldenBytes_OfEachSection()
    {
        // hand computation (ADR-006 6 as registered for S3.8): AB, (empty), C, BAB with '#': the text is AB##C#BAB (n = 9), r = 4, the starts 0, 3, 4, 6, the suffix array 9 2 5 3 7 0 8 1 6 4
        // DOCARRAY, 2 bits an entry: Rank(SA[rank]) - 1 = 3 0 2 1 3 0 3 0 3 2, the entries 0 .. 9 from bit 0 up: 0x000B3363 little endian, then the zero word
        // DOCCOUNT, 3 bits an entry: the intervals "#" (first l-index 2, one colour: the separators), "AB" (5, two documents) and "B" (7, two documents): entries 1 at 2, 2 at 5, 2 at 7: 0x00410040, then the zero word
        // DOCBITS: the bits 0, 3, 4, 6 of the first word (0x59), 64 bytes of words, the counts 0 and 4
        using var dir = new TempDir();
        IngestBuild.Built built = DerivedBuild.Of(dir, Known, '#', DerivedKinds.All, tag: "g");
        SesaOracle o = SesaOracle.FromBytes(built.Container);
        Assert.That(Convert.ToHexString(o.Payload(o.Get(DerivedKinds.DocArray))), Is.EqualTo("63330B0000000000" + "0000000000000000"), "DOCARRAY");
        Assert.That(Convert.ToHexString(o.Payload(o.Get(DerivedKinds.DocCount))), Is.EqualTo("4000410000000000" + "0000000000000000"), "DOCCOUNT");
        Assert.That(Convert.ToHexString(o.Payload(o.Get(DerivedKinds.DocBits))), Is.EqualTo("59" + new string('0', 126) + "0000000004000000"), "DOCBITS");
        foreach (OracleSection s in DerivedKinds.Singles().Select(k => o.Get(DerivedKinds.KindOf(k))))
        {
            Assert.That(s.Crc, Is.EqualTo(SesaOracle.Crc32cBitwise(o.Payload(s))), $"the CRC-32C of section {s.Kind} by the definition");
            Assert.That(s.Offset % 64, Is.Zero, $"section {s.Kind} is 64-byte aligned");
            Assert.That((s.Flags, s.Codec, s.ElemWidth, s.Reserved), Is.EqualTo((2, 1, 0, 0u)), $"section {s.Kind}: HAS_CRC, codec 1, no element width, nothing reserved");
        }

        OracleSection a = o.Get(DerivedKinds.DocArray), c = o.Get(DerivedKinds.DocCount), b = o.Get(DerivedKinds.DocBits);
        Assert.That((a.Count, a.Length, a.Param0, a.Param1), Is.EqualTo((10L, 16L, 2L, 4L)), "the DOCARRAY entry: n + 1 ranks, 16 bytes, 2 bits an entry, 4 documents");
        Assert.That((c.Count, c.Length, c.Param0, c.Param1), Is.EqualTo((10L, 16L, 3L, 4L)), "the DOCCOUNT entry: n + 1 entries, 16 bytes, 3 bits an entry, 4 documents");
        Assert.That((b.Count, b.Length, b.Param0, b.Param1), Is.EqualTo((4L, 72L, 512L, 0L)), "the DOCBITS entry: 4 starts, one block of 64 bytes and two counts, 512 bits a block");
        Assert.That(o.Sections.Select(s => s.Kind).TakeLast(3), Is.EqualTo(new[] { 17, 18, 19 }), "the three sections follow the others, in the order of their kinds");
        Assert.That(o.Sections.Max(s => s.Offset), Is.EqualTo(b.Offset), "DOCBITS is the last section of the file");
        Assert.That(o.FileSize, Is.EqualTo(b.Offset + b.Length), "FILE_SIZE is the end of the last section");
        Assert.That(o.VersionMinor, Is.EqualTo(2), "format 1.2");
        Assert.That(o.HeaderCrc, Is.EqualTo(o.ExpectedHeaderCrc()));

        // the layout arithmetic of the rows, against the independent encoders, over the widths and the lengths that matter
        int compared = 0;
        foreach (int r in new[] { 1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 32, 33 })
        {
            string[] docs = DerivedCases.OfCount(r, r);
            if (docs.All(d => d.Length == 0)) docs[0] = "A";
            IngestBuild.Built x = DerivedBuild.Of(dir, docs, '#', DerivedKinds.All, v: r, tag: "w" + r);
            CollectionLayout layout = CollectionSupport.Layout(docs);
            _ = DerivedBuild.CompareSections(x.Container, layout, DerivedOracle.SuffixArray(layout.Text), DerivedKinds.All, $"r = {r}");
            Assert.That(PackedOracle.ArrayWidth(r), Is.EqualTo(r <= 2 ? 1 : (int)Math.Ceiling(Math.Log2(r))), $"the width of DOCARRAY at r = {r}");
            Assert.That(DerivedLayout.ArrayWidth(r), Is.EqualTo(PackedOracle.ArrayWidth(r)), $"the product's width of DOCARRAY at r = {r}");
            Assert.That(DerivedLayout.CountWidth(r), Is.EqualTo(PackedOracle.CountWidth(r)), $"the product's width of DOCCOUNT at r = {r}");
            compared++;
        }

        foreach (int length in new[] { 62, 63, 64, 65, 510, 511, 512, 513, 1022, 1023, 1024, 1025 })
        {
            string[] docs = DerivedCases.OfTextLength(length);
            IngestBuild.Built x = DerivedBuild.Of(dir, docs, '#', DerivedKinds.All, v: length, tag: "t" + length);
            CollectionLayout layout = CollectionSupport.Layout(docs);
            Assert.That(layout.Text.Length, Is.EqualTo(length), "the generator gives a text of the length asked for");
            _ = DerivedBuild.CompareSections(x.Container, layout, DerivedOracle.SuffixArray(layout.Text), DerivedKinds.All, $"n = {length}");
            Assert.That(DerivedLayout.BitsLength(length), Is.EqualTo(DerivedOracle.DocBits(layout).Length), $"the length of DOCBITS at n = {length}");
            compared++;
        }

        Assert.That(compared, Is.EqualTo(26));
    }

    [Test]
    public void ContainersWithoutTheOptions_AreByteForByteUnchanged()
    {
        // the first 250 of the 1,000 builds of the registered comparison (the Exhaustive twin does all of them): the sha256 of the container of the S3.7 head (made in a second worktree by HeadHashCases and kept in analysis/s3/s38/results)
        string[] lines = File.ReadAllLines(HeadHashes);
        Assert.That(lines, Has.Length.EqualTo(HeadHashCases.Count), "the file of the hashes of the S3.7 head has one line for each build");
        CompareHashes(lines, 250);
        using var dir = new TempDir();
        foreach ((string[] docs, char sep, _, _, long index) in DerivedCases.Stream(S3Seeds.Default, 6))
        {
            // asking for nothing is the same container as not asking
            byte[] without = CollectionSupport.Build(dir, docs, sep, v: (int)index, tag: "a" + index).Container;
            byte[] none = DerivedBuild.Of(dir, docs, sep, CollectionSections.None, v: (int)index, tag: "b" + index).Container;
            Assert.That(Convert.ToHexString(SHA256.HashData(none)), Is.EqualTo(Convert.ToHexString(SHA256.HashData(without))), $"collection {index}");
            Assert.That(SesaOracle.FromBytes(none).Find(DerivedKinds.DocArray), Is.Null);
            Assert.That(SesaOracle.FromBytes(none).Find(DerivedKinds.DocCount), Is.Null);
            Assert.That(SesaOracle.FromBytes(none).Find(DerivedKinds.DocBits), Is.Null);
        }
    }

    internal static void CompareHashes(string[] lines, int count)
    {
        var hashes = new string[count];
        Parallel.For(0, count, new ParallelOptions { MaxDegreeOfParallelism = 4 }, i =>
        {
            using var dir = new TempDir();
            hashes[i] = HeadHashCases.Hash(dir, i);
        });
        for (int i = 0; i < count; i++) Assert.That(hashes[i], Is.EqualTo(lines[i].Split('\t')[1]), $"build {i} of the comparison with the S3.7 head");
    }

    [Test]
    public void FrozenS2Reader_OpensThem()
    {
        using var dir = new TempDir();
        int made = 0;
        foreach ((string[] docs, char sep, int kind, _, long index) in DerivedCases.Stream(S3Seeds.Default, 9))
        {
            string first = docs.FirstOrDefault(d => d.Length > 0) ?? "A";
            string[] patterns = ["A", "AC", "ACG", "T", first[..Math.Min(3, first.Length)], "GGG", "NA", "C"];
            foreach (CollectionSections kinds in new[] { CollectionSections.None, CollectionSections.DocArray, CollectionSections.DocCount, CollectionSections.DocBits, DerivedKinds.All })
            {
                IngestBuild.Built built = DerivedBuild.Of(dir, docs, sep, kinds, v: (int)index, tag: $"f{index}-{(int)kinds}");
                long n;
                long[] expected;
                using (EsaSuffixTree tree = CollectionSupport.Open(built.Target, EsaValidationLevel.Structure))
                {
                    n = ((ISuffixIndex)tree).TextLength;
                    expected = [.. patterns.Select(p => tree.LongCount(p))];
                    Assert.That(CollectionIndex.Open(tree).Sections, Is.EqualTo(kinds), "the S3.7 reader opens it and says which sections it holds");
                }

                foreach (int level in new[] { 0, 1, 2 })
                {
                    (long length, long[] counts) = Frozen.Open(built.Target, level, patterns);
                    Assert.That(length, Is.EqualTo(n), $"collection {index}, sections {kinds}: the frozen reader at level {level} sees the text of the container");
                    Assert.That(counts, Is.EqualTo(expected), $"collection {index}, sections {kinds}: the frozen reader at level {level} answers the patterns as the S3.7 reader does");
                }

                made++;
                File.Delete(built.Target);
            }

            _ = kind;
        }

        Assert.That(made, Is.EqualTo(45));
        TestContext.Out.WriteLine($"S38-FROZEN containers={made} levels=3 frozen-refusals=0");
    }

    [Test]
    public void TheWriters_InAnyOrder_WriteTheSameSections()
    {
        // the container is appended to, so the order of the calls is the order of the sections in the file: the payloads, the CRCs and the entries (the offsets and the order of the table apart) are those of the builder
        using var dir = new TempDir();
        int[][] orders = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
        int checkedOrders = 0;
        foreach ((string[] docs, char sep, _, _, long index) in DerivedCases.Stream(S3Seeds.Default + 11, 20).Where(c => c.Docs.Any(d => d.Length > 0)).Take(3))
        {
            SesaOracle reference = SesaOracle.FromBytes(DerivedBuild.Of(dir, docs, sep, DerivedKinds.All, v: (int)index, tag: $"r{index}").Container);
            foreach (int[] order in orders)
            {
                IngestBuild.Built plain = DerivedBuild.Of(dir, docs, sep, CollectionSections.None, v: (int)index, tag: $"x{index}-{string.Concat(order)}");
                foreach (int which in order)
                {
                    _ = which switch
                    {
                        0 => EsaDerivedSections.AddDocArraySection(plain.Target, fsync: false),
                        1 => EsaDerivedSections.AddDocCountSection(plain.Target, fsync: false),
                        _ => EsaDerivedSections.AddDocBitsSection(plain.Target, fsync: false),
                    };
                }

                SesaOracle made = SesaOracle.FromBytes(File.ReadAllBytes(plain.Target));
                foreach (int kind in new[] { DerivedKinds.DocArray, DerivedKinds.DocCount, DerivedKinds.DocBits })
                {
                    OracleSection a = reference.Get(kind), b = made.Get(kind);
                    Assert.That(made.Payload(b), Is.EqualTo(reference.Payload(a)), $"collection {index}, order {string.Concat(order)}: the payload of section {kind}");
                    Assert.That((b.Flags, b.Length, b.Count, b.ElemWidth, b.Codec, b.Param0, b.Param1, b.Crc), Is.EqualTo((a.Flags, a.Length, a.Count, a.ElemWidth, a.Codec, a.Param0, a.Param1, a.Crc)), $"the entry of section {kind}");
                }

                using EsaSuffixTree tree = CollectionSupport.Open(plain.Target);
                Assert.That(CollectionIndex.Open(tree).Sections, Is.EqualTo(DerivedKinds.All));
                checkedOrders++;
            }
        }

        Assert.That(checkedOrders, Is.EqualTo(18));
    }

    [Test]
    public void TheVersionWord_IsOneTwo_ForEverySubset_AndASectionOf12_NeedsIt()
    {
        using var dir = new TempDir();
        foreach (CollectionSections kinds in DerivedKinds.Subsets)
        {
            byte[] image = DerivedBuild.Of(dir, Known, '#', kinds, tag: "v" + (int)kinds).Container;
            Assert.That(SesaOracle.FromBytes(image).VersionMinor, Is.EqualTo(2), $"{kinds}: format 1.2");
            foreach (ushort minor in new ushort[] { 0, 1 })
            {
                byte[] bad = (byte[])image.Clone();
                BinaryPrimitives.WriteUInt16LittleEndian(bad.AsSpan(10), minor);
                SesaTestFile.ResealHeader(bad);
                InvalidDataException e = Assert.Throws<InvalidDataException>(() => Open(dir, bad, EsaValidationLevel.Header))!;
                Assert.That(e.Message, Does.Contain("1.2"), $"{kinds} with the word 1.{minor}");
            }

            BinaryPrimitives.WriteUInt16LittleEndian(image.AsSpan(10), 3);
            SesaTestFile.ResealHeader(image);
            Open(dir, image, EsaValidationLevel.Structure).Dispose(); // a later minor is opened as the major version says
        }

        // a container without the options says what the S3.7 head says
        Assert.That(SesaOracle.FromBytes(DerivedBuild.Of(dir, Known, '#', CollectionSections.None, tag: "n").Container).VersionMinor, Is.EqualTo(2), "COLLECTION alone: 1.2");
        Assert.That(SesaOracle.FromBytes(DerivedBuild.Of(dir, Known, null, CollectionSections.None, tag: "l").Container).VersionMinor, Is.EqualTo(1), "a record table and no separator: 1.1");
    }

    private static string Scratch(TempDir dir)
    {
        string path = dir.Sub("scratch");
        Directory.CreateDirectory(path);
        return path;
    }

    private static EsaSuffixTree Open(TempDir dir, byte[] image, EsaValidationLevel level)
    {
        string path = dir.File("x" + Guid.NewGuid().ToString("N")[..8] + ".sesa");
        File.WriteAllBytes(path, image);
        return CollectionSupport.Open(path, level);
    }

    [Test]
    public void ABeyondTheStatedR_IsRefusedByName()
    {
        // the stated figures: the bytes of each build and the largest r, from the arithmetic of the rows (the bit vector of the starts is 0.133 bytes a letter, a document costs 8 bytes of the counting pass, the stack at least 1,024 levels of 32 bytes)
        foreach (long n in new long[] { 0, 1, 1_000, 10_000_000, 100_000_000, 500_000_000 })
        {
            long vector = StartsBitVector.BytesFor(n);
            Assert.That(EsaDerivedSections.DocArrayBuildBytes(n), Is.EqualTo(vector), $"DocArrayBuildBytes({n})");
            foreach (long r in new long[] { 1, 24, 1_000, 100_000, 1_048_575, 33_000_000 })
            {
                Assert.That(EsaDerivedSections.DocCountBuildBytes(n, r), Is.EqualTo(vector + (8 * (r + 1)) + (32 * 1024)), $"DocCountBuildBytes({n}, {r})");
            }

            long max = EsaDerivedSections.MaxDocCountBuildDocuments(n);
            Assert.That(EsaDerivedSections.DocCountBuildBytes(n, max), Is.LessThanOrEqualTo(EsaDerivedSections.DefaultBuildBudgetBytes), $"the largest r at n = {n} fits the budget");
            Assert.That(EsaDerivedSections.DocCountBuildBytes(n, max + 1), Is.GreaterThan(EsaDerivedSections.DefaultBuildBudgetBytes), $"and one more does not");
            long cap = EsaDerivedSections.MaxDocArrayTextLength();
            Assert.That(EsaDerivedSections.DocArrayBuildBytes(cap), Is.LessThanOrEqualTo(EsaDerivedSections.DefaultBuildBudgetBytes), "the longest text of DOCARRAY fits the budget");
            Assert.That(EsaDerivedSections.DocArrayBuildBytes(cap + 1), Is.GreaterThan(EsaDerivedSections.DefaultBuildBudgetBytes), "and one more letter does not");
        }

        Assert.That(EsaDerivedSections.MaxDocCountBuildDocuments(100_000_000), Is.EqualTo(33_335_742), "the largest r of the DOCCOUNT build at 10^8 letters, as the rows state it");
        Assert.That(EsaDerivedSections.MaxDocCountBuildDocuments(500_000_000), Is.EqualTo(26_695_117), "and at 5 x 10^8 letters");
        Assert.That(EsaDerivedSections.MaxDocuments, Is.EqualTo(4_294_967_294L), "the passes number the documents with 32 bits");
        Assert.That(EsaDerivedSections.MaxDocArrayTextLength(), Is.EqualTo(2_108_235_199L), "the longest text whose DOCARRAY the budget lets a build make");
        Assert.That(EsaDerivedSections.MaxDocCountBuildDocuments(10_000_000, 1), Is.Zero, "a budget that holds not even one document gives 0");

        // refused by name, before any allocation of the pass: a budget of exactly the bytes is accepted, one byte less is refused
        using var dir = new TempDir();
        var rng = new SplitMix64(0x5338_0099UL);
        string Letters(int count) => string.Create(count, rng, static (span, g) => { for (int i = 0; i < span.Length; i++) span[i] = "ACGT"[g.NextInt(4)]; });
        string[] docs = [Letters(500_000), Letters(500_000)];
        string input = dir.File("big.fa"), plainTarget = dir.File("plain.sesa");
        File.WriteAllBytes(input, CollectionSupport.Fasta(docs));
        _ = EsaIndexBuilder.Build(IIndexInput.FromFasta(input, new FastaOptions { Separator = '#' }), plainTarget, new EsaBuildOptions { Fsync = false, ScratchDirectory = Scratch(dir) });
        byte[] plainBytes = File.ReadAllBytes(plainTarget);
        long text = SesaOracle.FromBytes(plainBytes).TextLen;
        long needArray = EsaDerivedSections.DocArrayBuildBytes(text), needCount = EsaDerivedSections.DocCountBuildBytes(text, docs.Length);
        string copy = dir.File("copy.sesa");
        File.Copy(plainTarget, copy);
        long before = GC.GetAllocatedBytesForCurrentThread();
        NotSupportedException refused = Assert.Throws<NotSupportedException>(() => EsaDerivedSections.AddDocArraySection(copy, fsync: false, budgetBytes: needArray - 1))!;
        long allocated = GC.GetAllocatedBytesForCurrentThread() - before;
        Assert.That(allocated, Is.LessThan(needArray / 2), "the refusal comes before the bit vector of the pass is allocated");
        Assert.That(refused.Message, Does.Contain(text.ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Contain(needArray.ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Contain((needArray - 1).ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Contain("DOCBITS"), "names n, the bytes, the budget and the way out");
        Assert.That(File.ReadAllBytes(copy), Is.EqualTo(plainBytes), "a refused call leaves the container as it was");
        Assert.That(File.Exists(copy + ".header.bak"), Is.False);
        Assert.That(EsaDerivedSections.AddDocArraySection(copy, fsync: false, budgetBytes: needArray), Is.GreaterThan(0), "a budget of exactly the bytes is accepted");

        before = GC.GetAllocatedBytesForCurrentThread();
        refused = Assert.Throws<NotSupportedException>(() => EsaDerivedSections.AddDocCountSection(copy, fsync: false, budgetBytes: needCount - 1))!;
        allocated = GC.GetAllocatedBytesForCurrentThread() - before;
        Assert.That(allocated, Is.LessThan(needCount / 2), "the refusal comes before the arrays of the counting pass are allocated");
        string message = refused.Message;
        Assert.That(message, Does.Contain($"{docs.Length} documents").And.Contain(text.ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Contain(needCount.ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Contain(EsaDerivedSections.MaxDocCountBuildDocuments(text, needCount - 1).ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Contain("ListDocuments"), "names r, n, the bytes, the largest r and the way out");
        Assert.That(EsaDerivedSections.AddDocCountSection(copy, fsync: false, budgetBytes: needCount), Is.GreaterThan(0), "a budget of exactly the bytes is accepted");
        Assert.That(EsaDerivedSections.AddDocBitsSection(copy, fsync: false), Is.GreaterThan(0), "DOCBITS has no budget: it holds 4 bytes a 512 letters");
        using EsaSuffixTree tree = CollectionSupport.Open(copy);
        Assert.That(CollectionIndex.Open(tree).Sections, Is.EqualTo(DerivedKinds.All));
    }

    [Test]
    public void DocArray_DocCount_DocBits_EqualTheOracle()
    {
        const int cases = 120;
        var tally = new Tally();
        int collections = 0, containers = 0;
        foreach ((string[] docs, char sep, int kind, string[] patterns, long index) in DerivedCases.Stream(S3Seeds.Default, cases))
        {
            collections++;
            CheckInMemory(tally, docs, sep, kind, patterns, $"case {index}", index);
        }

        foreach ((string name, string[] docs) in DerivedCases.Shapes())
        {
            collections++;
            CheckInMemory(tally, docs, '#', 0, ["A", "AC", "ACG", "CG", "T", "AAA", "ACGACG"], name);
        }

        foreach (int r in new[] { 1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 32, 33, 63, 64, 65 })
        {
            collections++;
            string[] docs = DerivedCases.OfCount(r, r);
            CheckInMemory(tally, docs, CollectionStreams.SeparatorOf(r), 0, ["A", "AC", "ACG", "CGT", "G"], $"r = {r}");
        }

        foreach (int length in new[] { 63, 64, 65, 511, 512, 513, 1023, 1024, 1025 })
        {
            collections++;
            CheckInMemory(tally, DerivedCases.OfTextLength(length), 'N', 0, ["A", "AC", "CG", "CGC", "AAAA"], $"n = {length}");
        }

        // containers built by the head's builder WITH (the seven subsets in turn) and WITHOUT the options, four at a time
        using var dir = new TempDir();
        var chosen = DerivedCases.Stream(S3Seeds.Default + 5, 70).Where(c => c.Docs.Any(d => d.Length > 0)).Take(28).ToList();
        var gate = new object();
        Parallel.For(0, chosen.Count, new ParallelOptions { MaxDegreeOfParallelism = 4 }, i =>
        {
            (string[] docs, char sep, int kind, string[] patterns, long index) = chosen[i];
            var local = new Tally();
            CollectionSections kinds = DerivedKinds.Subsets[i % 7];
            IngestBuild.Built with = DerivedBuild.Of(dir, docs, sep, kinds, v: (int)index, tag: $"w{i}");
            IngestBuild.Built without = DerivedBuild.Of(dir, docs, sep, CollectionSections.None, v: (int)index, tag: $"o{i}");
            CollectionLayout layout = CollectionSupport.Layout(docs, sep);
            _ = DerivedBuild.CompareSections(with.Container, layout, DerivedOracle.SuffixArray(layout.Text), kinds, $"container {i}");
            using (EsaSuffixTree a = CollectionSupport.Open(with.Target))
            using (EsaSuffixTree b = CollectionSupport.Open(without.Target))
            {
                CollectionIndex ia = CollectionIndex.Open(a), ib = CollectionIndex.Open(b);
                if (ia.Sections != kinds || ib.Sections != CollectionSections.None) local.Differ($"container {i}: the sections {ia.Sections} / {ib.Sections} are not {kinds} / None");
                DerivedCompare.SameAnswers(local, ia, ib, patterns, kind, $"container {i}");
                DerivedCompare.SameMaps(local, ia.Documents, ib.Documents, $"container {i}");
                CollectionChecks.ListingAndCounting(local, ia, layout, patterns, kind, $"container {i} [oracle]");
            }

            lock (gate)
            {
                tally.Count(local.Texts, local.Queries, local.Positions);
                for (long k = 0; k < local.Differences; k++) tally.Differ(local.First ?? "a difference");
                containers++;
            }
        });

        TestContext.Out.WriteLine($"S38-REPORT definition=SectionsEqualTheOracle stage=default collections={collections} containers={containers} values={tally.Positions} differences={tally.Differences}");
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(collections, Is.GreaterThanOrEqualTo(cases));
        Assert.That(containers, Is.EqualTo(28));
    }

    /// <summary>One collection in memory: the three sections made by the passes of the product, compared with the oracles entry by entry, and the answers of an index that reads them compared with an index that does not and with the oracle.</summary>
    internal static void CheckInMemory(Tally tally, string[] docs, char sep, int kind, string[] patterns, string where, long caseIndex = 0)
    {
        using MemoryDerived with = MemoryDerived.Of(docs, sep, DerivedKinds.All);
        using MemoryCollection without = MemoryCollection.Of(docs, sep);
        CollectionLayout layout = with.Layout;
        long n = layout.Text.Length, r = layout.Count;
        int[] sa = DerivedOracle.SuffixArray(layout.Text);
        tally.Count(docs.Length, patterns.Length, n);
        long[] expected = DerivedOracle.DocArray(layout, sa);
        int wa = PackedOracle.ArrayWidth(r), wc = PackedOracle.CountWidth(r);
        if (with.ArrayPayload!.Length != ((((n + 1) * wa) + 63) / 64 * 8) + 8) tally.Differ($"{where}: DOCARRAY has {with.ArrayPayload.Length} bytes");
        for (int rank = 0; rank <= n; rank++)
        {
            if (PackedOracle.Get(with.ArrayPayload, wa, rank) != expected[rank]) tally.Differ($"{where}: DOCARRAY[{rank}] = {PackedOracle.Get(with.ArrayPayload, wa, rank)}, expected {expected[rank]}");
        }

        long[] counts = DerivedBuild.OnDemandCounts(layout, n);
        for (int i = 0; i <= n; i++)
        {
            if (PackedOracle.Get(with.CountPayload!, wc, i) != counts[i]) tally.Differ($"{where}: DOCCOUNT[{i}] = {PackedOracle.Get(with.CountPayload!, wc, i)}, the pass of S3.7 stores {counts[i]}");
        }

        if (!with.BitsPayload!.AsSpan().SequenceEqual(DerivedOracle.DocBits(layout))) tally.Differ($"{where}: DOCBITS differs from the independent encoder");
        tally.Count(0, 0, (2 * (n + 1)) + with.BitsPayload!.Length);
        for (long p = 0; p < n; p++)
        {
            bool has = CollectionsByDefinition.TryDocumentOf(layout, p, out int document, out long offset);
            long got = with.Map.DocumentOf(p, out long gotOffset);
            if ((got, gotOffset) != (has ? (document, offset) : (-1, -1)) || with.Map.DocumentOf(p) != (has ? document : -1)) tally.Differ($"{where}: DocumentOf({p}) = ({got}, {gotOffset}) through DOCBITS");
        }

        tally.Count(0, 0, 2 * n);
        if (with.Index.Sections != DerivedKinds.All || !with.Map.HasDocBits || without.Index.Sections != CollectionSections.None || without.Index.Documents.HasDocBits) tally.Differ($"{where}: the sections are not reported as present / absent");
        DerivedCompare.SameAnswers(tally, with.Index, without.Index, patterns, kind, where);
        DerivedCompare.SameMaps(tally, with.Map, without.Index.Documents, where);
        CollectionChecks.ListingAndCounting(tally, with.Index, layout, patterns, kind, where + " [oracle]");
        CollectionChecks.CountAndLocate(tally, with.Index, layout, patterns, kind, where + " [oracle]");
        List<string> queries = CollectionChecks.QueriesOf(docs, CollectionAlphabets.Letters(kind), CollectionAlphabets.OracleOf(kind), new SplitMix64(0x5338_5000UL + (ulong)caseIndex));
        queries.AddRange(CollectionStreams.SeparatorQueries(docs, sep, kind));
        CollectionChecks.Walks(tally, with.Index, layout, queries, kind, caseIndex, where + " [walks]"); // the walks locate their hits through the map: through DOCBITS here
    }

    [Test]
    public void TheBuilderAndTheWriters_WriteTheSameBytes()
    {
        using var dir = new TempDir();
        int compared = 0;
        foreach ((string[] docs, char sep, _, _, long index) in DerivedCases.Stream(S3Seeds.Default + 9, 40).Where(c => c.Docs.Any(d => d.Length > 0)).Take(5))
        {
            foreach (CollectionSections kinds in DerivedKinds.Subsets)
            {
                IngestBuild.Built viaBuilder = DerivedBuild.Of(dir, docs, sep, kinds, v: (int)index, tag: $"b{index}-{(int)kinds}");
                IngestBuild.Built plain = DerivedBuild.Of(dir, docs, sep, CollectionSections.None, v: (int)index, tag: $"p{index}-{(int)kinds}");
                long written = 0;
                if ((kinds & CollectionSections.DocArray) != 0) written += EsaDerivedSections.AddDocArraySection(plain.Target, fsync: false);
                if ((kinds & CollectionSections.DocCount) != 0) written += EsaDerivedSections.AddDocCountSection(plain.Target, fsync: false);
                if ((kinds & CollectionSections.DocBits) != 0) written += EsaDerivedSections.AddDocBitsSection(plain.Target, fsync: false);
                Assert.That(File.ReadAllBytes(plain.Target), Is.EqualTo(viaBuilder.Container), $"collection {index}, {kinds}: the writers called in the order of the kinds write the bytes of the builder");
                Assert.That(written, Is.GreaterThan(0));
                Assert.That(File.Exists(plain.Target + ".header.bak"), Is.False, "the copy of the old header page is removed");
                Assert.That(Directory.EnumerateFiles(Path.GetDirectoryName(plain.Target)!).Select(Path.GetFileName), Is.EqualTo(new[] { Path.GetFileName(plain.Target) }), "no staging file is left beside the container");

                // a second call of a writer whose section is there writes nothing
                if ((kinds & CollectionSections.DocArray) != 0) Assert.That(EsaDerivedSections.AddDocArraySection(plain.Target, fsync: false), Is.Zero, "DOCARRAY is there");
                if ((kinds & CollectionSections.DocCount) != 0) Assert.That(EsaDerivedSections.AddDocCountSection(plain.Target, fsync: false), Is.Zero, "DOCCOUNT is there");
                if ((kinds & CollectionSections.DocBits) != 0) Assert.That(EsaDerivedSections.AddDocBitsSection(plain.Target, fsync: false), Is.Zero, "DOCBITS is there");
                Assert.That(File.ReadAllBytes(plain.Target), Is.EqualTo(viaBuilder.Container), "and the container is what it was");
                compared++;
            }
        }

        Assert.That(compared, Is.EqualTo(35));
    }

    [Test]
    public void AFailedDerivedBuild_LeavesTheTargetAndNothingElse()
    {
        using var dir = new TempDir();
        string input = dir.File("in.fa");
        File.WriteAllBytes(input, CollectionSupport.Fasta(Known));
        string target = dir.File("index.sesa");
        byte[] previous = [1, 2, 3, 4, 5];
        File.WriteAllBytes(target, previous);

        // a legacy input (no separator): refused by name, the options named
        ArgumentException legacy = Assert.Throws<ArgumentException>(() => EsaIndexBuilder.Build(IIndexInput.FromFasta(input, new FastaOptions()), target, new EsaBuildOptions { IncludeDocArray = true, Fsync = false }))!;
        Assert.That(legacy.ParamName, Is.EqualTo("options"));
        Assert.That(legacy.Message, Does.Contain("FastaOptions.Separator").And.Contain("DOCARRAY"));
        foreach (EsaBuildOptions o in new[] { new EsaBuildOptions { IncludeDocCount = true }, new EsaBuildOptions { IncludeDocBits = true } })
        {
            Assert.That(Assert.Throws<ArgumentException>(() => EsaIndexBuilder.Build(IIndexInput.FromFasta(input, new FastaOptions()), target, o))!.ParamName, Is.EqualTo("options"));
        }

        // a text file (no documents at all) and a stream are no collections
        string text = dir.File("t.txt");
        File.WriteAllText(text, "ACGTACGT");
        Assert.That(Assert.Throws<ArgumentException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(text), target, new EsaBuildOptions { IncludeDocBits = true }))!.ParamName, Is.EqualTo("options"));

        // Resume cannot be combined with a derived section
        ArgumentException resume = Assert.Throws<ArgumentException>(() => EsaIndexBuilder.Build(IIndexInput.FromFasta(input, new FastaOptions { Separator = '#' }), target, new EsaBuildOptions { IncludeDocCount = true, Resume = true }))!;
        Assert.That(resume.ParamName, Is.EqualTo("options"));
        Assert.That(resume.Message, Does.Contain("Resume"));

        Assert.That(File.ReadAllBytes(target), Is.EqualTo(previous), "the target is what it was");
        Assert.That(Directory.EnumerateFileSystemEntries(dir.Path).Select(Path.GetFileName).Order(), Is.EqualTo(new[] { "in.fa", "index.sesa", "t.txt" }), "no lock, temporary file, staging file or scratch directory is left");

        // the same options on a separated input build the container with the sections, through the public builder
        EsaBuildResult result = EsaIndexBuilder.Build(IIndexInput.FromFasta(input, new FastaOptions { Separator = '#' }), target, new EsaBuildOptions { IncludeDocArray = true, IncludeDocCount = true, IncludeDocBits = true, Fsync = false, ScratchDirectory = Scratch(dir) });
        Assert.That(result.FormatMinor, Is.EqualTo(2));
        Assert.That(result.ContainerBytes, Is.EqualTo(new FileInfo(target).Length), "the result describes the container that was published, the sections included");
        using EsaSuffixTree tree = CollectionSupport.Open(target);
        Assert.That(CollectionIndex.Open(tree).Sections, Is.EqualTo(DerivedKinds.All));
    }

    [Test]
    public void ASectionWithoutACollection_IsDamage_NamedAtTheSectionsLevel()
    {
        using var dir = new TempDir();
        foreach (CollectionSections one in DerivedKinds.Singles())
        {
            byte[] image = DerivedBuild.Of(dir, Known, '#', one, tag: "c" + (int)one).Container;
            OracleSection collection = SesaOracle.FromBytes(image).Get(16);
            BinaryPrimitives.WriteInt32LittleEndian(image.AsSpan(128 + (64 * collection.Index)), 99); // COLLECTION becomes a section of an unknown kind
            SesaTestFile.Reseal(image);
            InvalidDataException e = Assert.Throws<InvalidDataException>(() => Open(dir, image, EsaValidationLevel.Sections).Dispose())!;
            Assert.That(e.Message, Does.Contain(DerivedKinds.NameOf(DerivedKinds.KindOf(one))).And.Contain("COLLECTION"), $"{one}");
        }
    }
}
