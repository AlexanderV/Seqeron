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
        Assert.Throws<NotSupportedException>(() => index.CountDocuments("A", StrandMode.Both, StrandAlphabet.Dna), "a legacy-style count by listing is the same limit; the pass has its own");
    }

    /// <summary>A record table of <c>r</c> one-letter documents (starts 0, 2, 4, ...) and no names, in native memory: the table that a collection of that many documents has, with no text behind it.</summary>
    private sealed unsafe class SparseDocumentTable : IDisposable
    {
        private readonly nint _block;

        internal SparseDocumentTable(EsaSuffixTree owner, long r)
        {
            int width = 4;
            long length = width * ((2 * r) + 1);
            _block = Marshal.AllocHGlobal((nint)length);
            var bytes = new Span<byte>((void*)_block, (int)length);
            bytes.Clear();
            for (long k = 0; k < r; k++) System.Buffers.Binary.BinaryPrimitives.WriteUInt32LittleEndian(bytes[(int)(k * width)..], (uint)(2 * k));
            var entry = new SesaSection(14, SesaFormat.FlagHasCrc, 0, length, r, width, 1, 0, 0, 0);
            Map = new DocumentMap(owner, DocMapReader.Create((byte*)_block, entry, (2 * r) - 1, width), '#');
        }

        internal DocumentMap Map { get; }

        public void Dispose() => Marshal.FreeHGlobal(_block);
    }
}
