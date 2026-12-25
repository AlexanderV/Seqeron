using System.Globalization;
using System.Runtime.InteropServices;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.CollectionQueries;

/// <summary>
/// Work package S3.7, rows R4 (c) and A1: what the on-demand structures cost is stated (<see cref="CollectionIndex.CountingBytes"/>, <see cref="CollectionIndex.MaxCountingDocuments"/>) and a collection beyond it is refused BY NAME, with the numbers and the
/// way out, before the structure allocates anything: never an out-of-memory.
/// </summary>
[TestFixture]
public class CollectionLimitsTests
{
    private static string[] RandomDocuments(int count, int maxLength, ulong seed)
    {
        var rng = new SplitMix64(seed);
        return [.. Enumerable.Range(0, count).Select(_ => S3Random.Word(rng, "ACGT", 1 + rng.NextInt(maxLength)))];
    }

    [Test]
    public void ABeyondTheStatedR_IsRefusedByName()
    {
        string[] docs = RandomDocuments(300, 40, 0x5337_1001UL);
        CollectionLayout layout = CollectionsByDefinition.Build(docs, '#');
        long n = layout.Text.Length, r = docs.Length;
        long need = CollectionIndex.CountingBytes(n, r);
        using (MemoryCollection fits = MemoryCollection.Of(docs, '#', need))
        {
            fits.Index.PrepareCounting();
            Assert.That(fits.Index.CountDocuments("ACG", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(CollectionsByDefinition.CountDocuments(layout, "ACG", OracleStrandMode.Forward, OracleAlphabet.Dna)), "a budget of exactly CountingBytes is enough");
        }

        using MemoryCollection tight = MemoryCollection.Of(docs, '#', need - 1);
        long largest = CollectionIndex.MaxCountingDocuments(n, need - 1);
        Assert.That(largest, Is.LessThan(r));
        foreach (Action call in new Action[] { () => tight.Index.PrepareCounting(), () => tight.Index.CountDocuments("ACG", StrandMode.Forward, StrandAlphabet.Dna), () => tight.Index.CountDocuments("ACG", StrandMode.Both, StrandAlphabet.Dna) })
        {
            NotSupportedException e = Assert.Throws<NotSupportedException>(() => call())!;
            foreach (long value in new[] { n, r, need, need - 1, largest }) Assert.That(e.Message, Does.Contain(value.ToString(CultureInfo.InvariantCulture)), $"the message names {value}: {e.Message}");
            Assert.That(e.Message, Does.Contain("ListDocuments"), "the way out");
        }

        Assert.Throws<NotSupportedException>(() => tight.Index.PrepareCounting(), "the refusal is repeated: nothing was half built");
        long listed = tight.Index.ListDocuments("ACG", StrandMode.Forward, StrandAlphabet.Dna, 0, new long[r]);
        Assert.That(listed, Is.EqualTo(CollectionsByDefinition.ListDocuments(layout, "ACG", OracleStrandMode.Forward, OracleAlphabet.Dna).Count), "listing does not need the pass");
        long found = tight.Index.LongCount("ACG", StrandMode.Forward, StrandAlphabet.Dna);
        Assert.That(found, Is.GreaterThan(0));
    }

    [Test]
    public void TheRefusal_ComesBeforeTheAllocationOfThePass()
    {
        var rng = new SplitMix64(0x5337_1002UL);
        string[] docs = [.. Enumerable.Range(0, 2000).Select(_ => S3Random.Word(rng, "ACGT", 400 + rng.NextInt(200)))];
        using MemoryCollection tight = MemoryCollection.Of(docs, '#', 4_096);
        tight.Index.LongCount("ACG", StrandMode.Both, StrandAlphabet.Dna);
        Assert.Throws<NotSupportedException>(() => tight.Index.PrepareCounting());
        GC.Collect();
        long before = GC.GetAllocatedBytesForCurrentThread();
        for (int i = 0; i < 10; i++) Assert.Throws<NotSupportedException>(() => tight.Index.PrepareCounting());
        long perCall = (GC.GetAllocatedBytesForCurrentThread() - before) / 10;
        long pass = CollectionIndex.CountingBytes(tight.Layout.Text.Length, docs.Length);
        Assert.That(pass, Is.GreaterThan(1_000_000), "the pass would take more than a megabyte");
        Assert.That(perCall, Is.LessThan(50_000), "a refusal allocates its exception and its message, not the arrays of the pass");
    }

    [Test]
    public void ATextWhoseOpenRepeatsNestDeeperThanTheBudgetHolds_IsRefusedByName()
    {
        string[] docs = [new string('A', 4000), "ACGT"];
        long n = CollectionsByDefinition.Build(docs, '#').Text.Length;
        long fixedBytes = CollectionIndex.CountingBytes(n, docs.Length);
        using (MemoryCollection roomy = MemoryCollection.Of(docs, '#', fixedBytes + (4_100L * 32)))
        {
            roomy.Index.PrepareCounting();
            Assert.That(roomy.Index.CountDocuments("AAAA", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(1));
        }

        using MemoryCollection cramped = MemoryCollection.Of(docs, '#', fixedBytes + 640);
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => cramped.Index.PrepareCounting())!;
        Assert.That(e.Message, Does.Contain("nest").And.Contain("ListDocuments"), e.Message);
    }

    [Test]
    public void TheStackOfAPass_IsWhatTheBudgetLeavesAfterItsArrays_ButAtLeast1024Frames()
    {
        // 2,000 documents, one of 4,000 equal letters: its repeats nest about 4,000 levels deep, and the arrays of a pass over 2,000 documents are large beside the stack
        var deep = new List<string> { new('A', 4000) };
        for (int i = 0; i < 1999; i++) deep.Add("CGT");
        CollectionLayout deepLayout = CollectionsByDefinition.Build(deep, '#');
        long n = deepLayout.Text.Length, r = deep.Count;
        long countingNeed = CollectionIndex.CountingBytes(n, r);
        long kCommonNeed = StartsBitVector.BytesFor(n) + (3 * (r + 1) * 8);
        using (MemoryCollection roomy = MemoryCollection.Of(deep, '#', countingNeed + (4_100L * 32)))
        {
            roomy.Index.PrepareCounting();
            Assert.That(roomy.Index.CountDocuments("AAAA", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(1));
        }

        using (MemoryCollection roomy = MemoryCollection.Of(deep, '#', kCommonNeed + (4_100L * 32)))
        {
            Assert.That(roomy.Index.KCommon().Length(1), Is.EqualTo(4000));
        }

        using MemoryCollection cramped = MemoryCollection.Of(deep, '#', countingNeed + (3_000L * 32));
        NotSupportedException counting = Assert.Throws<NotSupportedException>(() => cramped.Index.PrepareCounting())!;
        Assert.That(counting.Message, Does.Contain("nest").And.Contain("3000"), "the stack is what the budget leaves after the arrays: 3,000 frames");
        using MemoryCollection crampedK = MemoryCollection.Of(deep, '#', kCommonNeed + (3_000L * 32));
        NotSupportedException kCommon = Assert.Throws<NotSupportedException>(() => crampedK.Index.KCommon())!;
        Assert.That(kCommon.Message, Does.Contain("nest").And.Contain("3000"), kCommon.Message);

        // a budget of exactly the arrays leaves no frame, and 1,024 frames are always there: a text that nests 600 levels is counted
        var shallow = new List<string> { new('A', 600), "ACGT", "CCAA" };
        CollectionLayout shallowLayout = CollectionsByDefinition.Build(shallow, '#');
        using MemoryCollection exact = MemoryCollection.Of(shallow, '#', CollectionIndex.CountingBytes(shallowLayout.Text.Length, shallow.Count));
        exact.Index.PrepareCounting();
        Assert.That(exact.Index.CountDocuments("AA", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(CollectionsByDefinition.CountDocuments(shallowLayout, "AA", OracleStrandMode.Forward, OracleAlphabet.Dna)));
        using MemoryCollection exactK = MemoryCollection.Of(shallow, '#', StartsBitVector.BytesFor(shallowLayout.Text.Length) + (3 * (shallow.Count + 1) * 8));
        Assert.That(exactK.Index.KCommon().Length(1), Is.EqualTo(600));
    }

    [Test]
    public void ARefusalOfThePassOnTheThreadOfItsOwn_IsReturnedAtOnce_AndRepeated()
    {
        // 70,000 letters: the pass reads on a thread of its own (65,536 symbols and more); the repeats nest 70,000 levels deep, the budget leaves 1,024 frames: the pass is refused with the reader still running ahead
        string[] docs = [new string('A', 70_000), "ACGT"];
        long n = CollectionsByDefinition.Build(docs, '#').Text.Length;
        using MemoryCollection cramped = MemoryCollection.Of(docs, '#', CollectionIndex.CountingBytes(n, docs.Length) + 640);
        for (int attempt = 0; attempt < 3; attempt++)
        {
            NotSupportedException e = Assert.Throws<NotSupportedException>(() => cramped.Index.PrepareCounting())!;
            Assert.That(e.Message, Does.Contain("nest").And.Contain("1024"), e.Message);
        }

        using MemoryCollection crampedK = MemoryCollection.Of(docs, '#', StartsBitVector.BytesFor(n) + (3 * (docs.Length + 1) * 8) + 640);
        for (int attempt = 0; attempt < 3; attempt++) Assert.Throws<NotSupportedException>(() => crampedK.Index.KCommon());
    }

    [Test]
    public void ListingBeyondTheStatedR_IsRefusedByName_BeforeItTouchesTheText()
    {
        long r = CollectionIndex.MaxListedDocuments + 1;
        Assert.That(CollectionIndex.MaxListedDocuments, Is.EqualTo(8_388_608));
        using EsaSuffixTree owner = EsaSuffixTree.Build("ACGT");
        using var table = new SparseDocumentTable(owner, r);
        var index = new CollectionIndex(owner, table.Map, CollectionIndex.DefaultCountingBudgetBytes);
        var documents = new long[4];
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => index.ListDocuments("A", StrandMode.Forward, StrandAlphabet.Dna, 0, documents))!;
        Assert.That(e.Message, Does.Contain(r.ToString(CultureInfo.InvariantCulture)).And.Contain("8388608").And.Contain("CountDocuments"), e.Message);
    }

    [Test]
    public void KCommon_IsRefusedByName_BeyondItsBudget_AndWorksAtExactlyIt()
    {
        string[] docs = RandomDocuments(50, 30, 0x5337_1003UL);
        CollectionLayout layout = CollectionsByDefinition.Build(docs, '#');
        long n = layout.Text.Length, r = docs.Length;
        long need = StartsBitVector.BytesFor(n) + (3 * (r + 1) * 8);
        using (MemoryCollection fits = MemoryCollection.Of(docs, '#', need))
        {
            Assert.That(fits.Index.KCommon().Documents, Is.EqualTo(r), "a budget of exactly the bytes of the pass is enough");
        }

        using MemoryCollection tight = MemoryCollection.Of(docs, '#', need - 1);
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => tight.Index.KCommon())!;
        foreach (long value in new[] { n, r, need, need - 1 }) Assert.That(e.Message, Does.Contain(value.ToString(CultureInfo.InvariantCulture)), $"the message names {value}: {e.Message}");
        Assert.That(e.Message, Does.Contain("split"), "the way out");
    }

    [Test]
    public void ListingAtTheStatedLimit_IsAccepted()
    {
        long r = CollectionIndex.MaxListedDocuments;
        using EsaSuffixTree owner = EsaSuffixTree.Build("ACGT");
        using var table = new SparseDocumentTable(owner, r);
        var index = new CollectionIndex(owner, table.Map, CollectionIndex.DefaultCountingBudgetBytes);
        var documents = new long[4];
        Assert.That(index.ListDocuments("A", StrandMode.Forward, StrandAlphabet.Dna, 0, documents), Is.EqualTo(1), "a collection of exactly 2^23 documents is listed");
        Assert.That(documents[0], Is.EqualTo(0));

        // more than 4,194,304 documents: the lookups go through the map's own search (no locator); position 1 of the text is the separator after document 0 (starts 0, 2, 4, ...), which no hit can be: the map gives it no document
        InvalidDataException listing = Assert.Throws<InvalidDataException>(() => index.ListDocuments("C", StrandMode.Forward, StrandAlphabet.Dna, 0, documents))!;
        Assert.That(listing.Message, Does.Contain("text position 1 is not a letter of a document").And.Contain("damaged"), "the map says document -1 for a separator position: " + listing.Message);
        Assert.Throws<InvalidDataException>(() => index.Locate("C", StrandMode.Forward, StrandAlphabet.Dna, 0, new CollectionHit[2]));
    }

    [Test]
    public void BeyondTheStatedLimit_TheCountOfDocumentsIsRefusedWhereItNeedsAListing_AndNotWhereItDoesNot()
    {
        long r = CollectionIndex.MaxListedDocuments + 1;
        using EsaSuffixTree owner = EsaSuffixTree.Build("ACGT");
        using (var table = new SparseDocumentTable(owner, r, null))
        {
            var legacy = new CollectionIndex(owner, table.Map, CollectionIndex.DefaultCountingBudgetBytes);
            NotSupportedException e = Assert.Throws<NotSupportedException>(() => legacy.CountDocuments("A", StrandMode.Forward, StrandAlphabet.Dna))!;
            Assert.That(e.Message, Does.Contain(r.ToString(CultureInfo.InvariantCulture)).And.Contain("8388608"), "a legacy collection counts its documents by a listing: " + e.Message);
        }

        using var separated = new SparseDocumentTable(owner, r);
        var index = new CollectionIndex(owner, separated.Map, CollectionIndex.DefaultCountingBudgetBytes);
        Assert.That(index.CountDocuments("A", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(1), "the stored count is read: no listing, no refusal");
        Assert.That(index.CountDocuments("AC", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(1));
        Assert.That(index.CountDocuments("GT", StrandMode.Reverse, StrandAlphabet.Dna), Is.EqualTo(1), "the reverse strand of GT is AC");
        Assert.That(index.CountDocuments("ACGT", StrandMode.Both, StrandAlphabet.Dna), Is.EqualTo(1), "a palindrome: one interval on both strands, one document");
        NotSupportedException union = Assert.Throws<NotSupportedException>(() => index.CountDocuments("AC", StrandMode.Both, StrandAlphabet.Dna))!;
        Assert.That(union.Message, Does.Contain(r.ToString(CultureInfo.InvariantCulture)).And.Contain("8388608"), "the union of two strands needs a listing: " + union.Message);
    }

    [Test]
    public void AShortReadOfTheTextInTheStrings_IsRefusedByName_AsADamagedFile()
    {
        using EsaSuffixTree owner = EsaSuffixTree.Build("ACGT");
        using var table = new SparseDocumentTable(owner, 1_000);
        var index = new CollectionIndex(owner, table.Map, CollectionIndex.DefaultCountingBudgetBytes);
        KCommonSubstrings k = index.KCommon();
        Assert.That(k.Length(1), Is.EqualTo(1));
        InvalidDataException e = Assert.Throws<InvalidDataException>(() => k.Substrings(1))!;
        Assert.That(e.Message, Does.Contain("damaged").And.Contain("1 were needed"), e.Message);
    }

    [TestCase(new uint[] { 0, 3, 3, 5 }, 7L, "the starts of 1 and 2 are equal")]
    [TestCase(new uint[] { 0, 4, 2, 6 }, 8L, "the starts go back")]
    [TestCase(new uint[] { 0, 4, 9 }, 8L, "a start past the end")]
    public void StartsThatDoNotIncreaseStrictlyOrLieInTheText_AreRefusedByName_ByTheCountingPassAndTheKCommonPass(uint[] starts, long textLength, string why)
    {
        using EsaSuffixTree owner = EsaSuffixTree.Build("ACGTACGTAC");
        using var table = new SparseDocumentTable(owner, starts, textLength);
        var index = new CollectionIndex(owner, table.Map, CollectionIndex.DefaultCountingBudgetBytes);
        InvalidDataException counting = Assert.Throws<InvalidDataException>(() => index.PrepareCounting(), why)!;
        Assert.That(counting.Message, Does.Contain("increase strictly").And.Contain("damaged"), counting.Message);
        InvalidDataException kCommon = Assert.Throws<InvalidDataException>(() => index.KCommon(), why)!;
        Assert.That(kCommon.Message, Does.Contain("damaged"), "the lengths of the documents are read first, and the map refuses starts that are not in order itself: " + kCommon.Message);
    }

    [Test]
    public void StartsThatIncreaseStrictly_AndEndAtTheText_AreAccepted()
    {
        using EsaSuffixTree owner = EsaSuffixTree.Build("ACGTACGTAC");
        foreach ((uint[] starts, long textLength) in new[] { (new uint[] { 0 }, 10L), (new uint[] { 0, 5 }, 10L), (new uint[] { 0, 4, 8 }, 10L), (new uint[] { 0, 4, 10 }, 10L) })
        {
            using var table = new SparseDocumentTable(owner, starts, textLength);
            var index = new CollectionIndex(owner, table.Map, CollectionIndex.DefaultCountingBudgetBytes);
            Assert.DoesNotThrow(() => index.PrepareCounting(), string.Join(',', starts));
        }
    }

    /// <summary>A record table of <c>r</c> one-letter documents (starts 0, 2, 4, ...) and no names, in native memory: the table that a collection of that many documents has, with no text behind it.</summary>
    private sealed unsafe class SparseDocumentTable : IDisposable
    {
        private readonly nint _block;

        internal SparseDocumentTable(EsaSuffixTree owner, long r, char? separator = '#')
            : this(owner, [.. Enumerable.Range(0, checked((int)r)).Select(k => (uint)(2L * k))], (2 * r) - 1, separator)
        {
        }

        /// <summary>A table with the given starts (any, damaged ones too) over a text of <paramref name="textLength"/> letters.</summary>
        internal SparseDocumentTable(EsaSuffixTree owner, uint[] starts, long textLength, char? separator = '#')
        {
            int width = 4;
            long r = starts.Length;
            long length = width * ((2 * r) + 1);
            _block = Marshal.AllocHGlobal((nint)length);
            var bytes = new Span<byte>((void*)_block, (int)length);
            bytes.Clear();
            for (int k = 0; k < starts.Length; k++) System.Buffers.Binary.BinaryPrimitives.WriteUInt32LittleEndian(bytes[(k * width)..], starts[k]);
            var entry = new SesaSection(14, SesaFormat.FlagHasCrc, 0, length, r, width, 1, 0, 0, 0);
            Map = new DocumentMap(owner, DocMapReader.Create((byte*)_block, entry, textLength, width), separator);
        }

        internal DocumentMap Map { get; }

        public void Dispose() => Marshal.FreeHGlobal(_block);
    }
}
