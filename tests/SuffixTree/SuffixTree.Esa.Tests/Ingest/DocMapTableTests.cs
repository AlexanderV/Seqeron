using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>
/// The writer of the record table (work package S2.11, ADR-005 section 7.2): the payload is the layout of the independent oracle byte for byte, its length and CRC are those of the payload, the table is written through buffers of a fixed size (O(1) anonymous memory whatever
/// the number of records: test (j) of the brief, on the writer's own counters), the scratch is on the account of the build's ledger and is gone with the table.
/// </summary>
[TestFixture]
public sealed class DocMapTableTests
{
    private static byte[] B(string s) => Encoding.UTF8.GetBytes(s);

    private static (byte[] Payload, DocMapTable Table) Make(TempDir dir, IoCounters? counters, IReadOnlyList<(byte[] Name, long Start)> records, long textLength, int buffer = DocMapTable.DefaultBufferBytes)
    {
        var table = new DocMapTable(dir.Sub("t"), counters, buffer);
        foreach ((byte[] name, long start) in records) table.Add(name, start);
        table.Complete(textLength);
        var ms = new MemoryStream();
        table.Stream(bytes => ms.Write(bytes));
        return (ms.ToArray(), table);
    }

    private static List<FastaRecord> Records(IReadOnlyList<(byte[] Name, long Start)> records, long textLength)
        => [.. records.Select((r, i) => new FastaRecord(r.Name, r.Start, (i + 1 < records.Count ? records[i + 1].Start : textLength) - r.Start))];

    public static IEnumerable<TestCaseData> Tables()
    {
        yield return new TestCaseData(new (byte[], long)[] { (B("only"), 0L) }, 10L).SetName("one record");
        yield return new TestCaseData(new (byte[], long)[] { (B("a"), 0L), (B("b c"), 3L), (B(""), 3L), (B("séquence ✓ \U0001F9EC"), 9L), (B("last"), 12L) }, 12L).SetName("empty names and records, UTF-8");
        yield return new TestCaseData(new (byte[], long)[] { (B(""), 0L) }, 0L).SetName("one empty record of an empty text");
        yield return new TestCaseData(new (byte[], long)[] { (B("a"), 0L), (B("b"), 0L), (B("c"), 0L) }, 0L).SetName("records of an empty text");
        yield return new TestCaseData(Enumerable.Range(0, 300).Select(i => (B($"contig_{i}"), (long)(i * 5))).ToArray(), 1500L).SetName("300 records");
    }

    [TestCaseSource(nameof(Tables))]
    public void ThePayload_IsTheLayoutOfTheOracle_ItsLengthAndItsCrcAreThePayloads(IReadOnlyList<(byte[] Name, long Start)> records, long textLength)
    {
        foreach (int buffer in new[] { DocMapTable.DefaultBufferBytes, 16, 7, 1 })
        {
            using var dir = new TempDir();
            (byte[] payload, DocMapTable table) = Make(dir, null, records, textLength, buffer);
            using (table)
            {
                byte[] expected = DocMapOracle.Encode(Records(records, textLength));
                Assert.That(payload, Is.EqualTo(expected), $"buffer {buffer}");
                Assert.That(table.PayloadLength, Is.EqualTo(expected.Length));
                Assert.That(table.Crc, Is.EqualTo(SesaOracle.Crc32cBitwise(expected)));
                Assert.That((table.Count, table.NamesBytes), Is.EqualTo(((long)records.Count, records.Sum(r => (long)r.Name.Length))));
            }
        }
    }

    [Test]
    public void Stream_HandsTheBytesOutInPiecesOfAtMostTheBuffer_AndCanBeCalledAgain()
    {
        using var dir = new TempDir();
        var records = Enumerable.Range(0, 50).Select(i => (B($"name{i}"), (long)i)).ToArray();
        (byte[] first, DocMapTable table) = Make(dir, null, records, 60, 64);
        using (table)
        {
            int largest = 0;
            var second = new MemoryStream();
            table.Stream(bytes =>
            {
                largest = Math.Max(largest, bytes.Length);
                second.Write(bytes);
            });
            Assert.That(largest, Is.LessThanOrEqualTo(64));
            Assert.That(second.ToArray(), Is.EqualTo(first), "the payload is the same every time (the CRC pass and the write pass)");
        }
    }

    [Test]
    public void AStartThatDecreases_IsRefused_AtTheAdd()
    {
        using var dir = new TempDir();
        using var table = new DocMapTable(dir.Sub("t"));
        table.Add(B("a"), 5);
        table.Add(B("b"), 5);
        Assert.Throws<InvalidOperationException>(() => table.Add(B("c"), 4));
    }

    [Test]
    public void AFirstStartThatIsNotZero_AndALastStartPastTheText_AreRefused_AtTheComplete()
    {
        using var dir = new TempDir();
        using (var table = new DocMapTable(dir.Sub("t1")))
        {
            table.Add(B("a"), 1);
            Assert.Throws<InvalidOperationException>(() => table.Complete(10), "the first record starts at 0");
        }
        using (var table = new DocMapTable(dir.Sub("t2")))
        {
            table.Add(B("a"), 0);
            table.Add(B("b"), 11);
            Assert.Throws<InvalidOperationException>(() => table.Complete(10), "no record starts past the end of the text");
        }
        using (var table = new DocMapTable(dir.Sub("t3")))
        {
            Assert.Throws<InvalidOperationException>(() => table.Complete(0), "a table of no record is no table");
        }
    }

    [Test]
    public void AStartThatDoesNotFitFourBytes_IsNotSupported_AndTheCompleteIsOnceOnly()
    {
        using var dir = new TempDir();
        using var table = new DocMapTable(dir.Sub("t"));
        table.Add(B("a"), 0);
        Assert.DoesNotThrow(() => table.Add(B("last position of a container of 4-byte positions"), IndexLimits.MaxContainer4), "the largest position that the builder writes is accepted");
        Assert.Throws<NotSupportedException>(() => table.Add(B("b"), IndexLimits.MaxContainer4 + 1), "the builder writes 4-byte positions");
        Assert.Throws<InvalidOperationException>(() => table.Complete(IndexLimits.MaxContainer4 - 1), "a start past the end of the text");
        table.Complete(IndexLimits.MaxContainer4);
        Assert.Throws<InvalidOperationException>(() => table.Add(B("c"), IndexLimits.MaxContainer4), "the table is closed: a record that would be in order is refused too");
        Assert.Throws<InvalidOperationException>(() => table.Complete(IndexLimits.MaxContainer4));
    }

    [Test]
    public void TheBytesHeld_AndTheAllocation_DoNotGrowWithTheNumberOfRecords_AMillionRecordsIsNotSixtyMegabytes()
    {
        using var dir = new TempDir();
        var counters = new IoCounters();
        using var table = new DocMapTable(dir.Sub("t"), counters);
        byte[] name = Encoding.ASCII.GetBytes("a_contig_name_of_twenty");
        for (int i = 0; i < 10; i++) table.Add(name, i);
        long held10 = table.HeldBytes;
        long before = GC.GetAllocatedBytesForCurrentThread();
        for (int i = 10; i < 1_000_000; i++) table.Add(name, i);
        long allocated = GC.GetAllocatedBytesForCurrentThread() - before;
        Assert.That(table.HeldBytes, Is.EqualTo(held10), "the buffers are the same after a million records as after ten");
        Assert.That(table.HeldBytes, Is.EqualTo(4L * DocMapTable.DefaultBufferBytes), "three write buffers and a read buffer, of the default size");
        Assert.That(allocated, Is.LessThan(32 * 1024), "no object for a record, whatever the number");
        Assert.That(table.Count, Is.EqualTo(1_000_000));
        long names = 1_000_000L * name.Length;
        table.Complete(1_000_000);
        Assert.That(table.NamesBytes, Is.EqualTo(names));
        Assert.That(table.PayloadLength, Is.EqualTo(DocMapOracle.Length(1_000_000, names, 4)));
        Assert.That(table.ScratchBytes, Is.EqualTo((4L * 1_000_000) + (4L * 1_000_001) + names), "the scratch is the starts, the offsets of the names and the names");
        Assert.That(counters.ScratchLiveBytes, Is.EqualTo(table.ScratchBytes), "and it is on the ledger");
        Assert.That(counters.ScratchPeakBytes, Is.GreaterThanOrEqualTo(table.ScratchBytes));
    }

    [Test]
    public void TheDispose_RemovesTheFiles_AndTakesTheirBytesOffTheLedger_AlsoAfterAFailure_AndTwice()
    {
        using var dir = new TempDir();
        var counters = new IoCounters();
        string scratch = dir.Sub("t");
        var table = new DocMapTable(scratch, counters, 32);
        for (int i = 0; i < 100; i++) table.Add(B($"n{i}"), i);
        Assert.That(counters.ScratchLiveBytes, Is.GreaterThan(0));
        Assert.That(Directory.GetFiles(scratch), Is.Not.Empty);
        table.Dispose();
        table.Dispose();
        Assert.That(counters.ScratchLiveBytes, Is.Zero);
        Assert.That(Directory.Exists(scratch) ? Directory.GetFiles(scratch) : [], Is.Empty);

        var failed = new DocMapTable(dir.Sub("f"), counters, 32);
        failed.Add(B("a"), 0);
        Assert.Throws<InvalidOperationException>(() => failed.Add(B("b"), -1));
        failed.Dispose();
        Assert.That(counters.ScratchLiveBytes, Is.Zero);
        Assert.That(Directory.Exists(dir.Sub("f")) ? Directory.GetFiles(dir.Sub("f")) : [], Is.Empty);
    }

    [Test]
    public void TheDefaults_ArePinned_AndTheConstructorRefusesWhatIsNotAScratchDirectoryOrABuffer()
    {
        Assert.That(DocMapTable.DefaultBufferBytes, Is.EqualTo(64 * 1024));
        using var dir = new TempDir();
        Assert.Throws<ArgumentNullException>(() => _ = new DocMapTable(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => _ = new DocMapTable(dir.Sub("t"), null, 0));
    }

    [Test]
    public void ANameOfTheLimit_IsKept_AndTheWholeNamesAreInOrder()
    {
        using var dir = new TempDir();
        byte[] big = Enumerable.Repeat((byte)'n', 1 << 20).ToArray();
        (IReadOnlyList<(byte[] Name, long Start)> records, long n) = (new (byte[], long)[] { (B("x"), 0L), (big, 1L), (B("y"), 2L) }, 3L);
        (byte[] payload, DocMapTable table) = Make(dir, null, records, n, 4096);
        using (table) Assert.That(payload, Is.EqualTo(DocMapOracle.Encode(Records(records, n))));
    }
}
