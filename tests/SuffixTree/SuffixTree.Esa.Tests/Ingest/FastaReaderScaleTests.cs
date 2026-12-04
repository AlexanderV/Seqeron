using System.Text;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>
/// The reader at scale (test (b) and the memory bound of the brief): a FASTA of 10^6 records, read in pieces of 1 MiB and of odd sizes, makes no managed object that grows with the input (no string, no per-record allocation), holds a number of bytes that does not depend on
/// the number of records, and gives the starts and the lengths that the construction says.
/// </summary>
[TestFixture]
public sealed class FastaReaderScaleTests
{
    /// <summary>A FASTA of <paramref name="records"/> records: record i has the name <c>r{i}</c> and 1 + i % 5 letters of ACGT, in lines of 3 with LF or CRLF alternating.</summary>
    private static byte[] Make(int records, out long letters)
    {
        var ms = new MemoryStream(records * 16);
        long total = 0;
        for (int i = 0; i < records; i++)
        {
            string eol = (i & 1) == 0 ? "\n" : "\r\n";
            ms.Write(Encoding.ASCII.GetBytes($">r{i}{eol}"));
            int length = 1 + (i % 5);
            for (int j = 0; j < length; j += 3)
            {
                int take = Math.Min(3, length - j);
                ms.Write(Encoding.ASCII.GetBytes(string.Concat(Enumerable.Range(j, take).Select(k => "ACGT"[(i + k) % 4])) + eol));
            }
            total += length;
        }
        letters = total;
        return ms.ToArray();
    }

    [Test]
    public void AFastaOfAMillionRecords_GivesTheRecordsTheStartsAndTheLengthsOfItsConstruction()
    {
        byte[] file = Make(1_000_000, out long letters);
        var sink = new CountingSink();
        var reader = new FastaReader(new FastaOptions(), sink);
        for (int at = 0; at < file.Length; at += 1 << 20) reader.Feed(file.AsSpan(at, Math.Min(1 << 20, file.Length - at)));
        reader.Finish();
        Assert.That((sink.Records, sink.LetterBytes, reader.Records, reader.Letters), Is.EqualTo((1_000_000L, letters, 1_000_000L, letters)));
        Assert.That(sink.LastStart, Is.EqualTo(letters - (1 + (999_999 % 5))), "the start of the last record");
        long expectedNames = Enumerable.Range(0, 1_000_000).Sum(i => (long)(1 + i.ToString(System.Globalization.CultureInfo.InvariantCulture).Length));
        Assert.That(sink.NameBytes, Is.EqualTo(expectedNames), "the bytes of the names");
    }

    [TestCase(1 << 20)]
    [TestCase(4093)]
    [TestCase(7)]
    public void TheBytesHeld_AndTheBytesAllocated_DoNotGrowWithTheNumberOfRecords(int piece)
    {
        byte[] small = Make(20_000, out _);
        byte[] big = Make(200_000, out _);
        (long heldSmall, long allocSmall) = Measure(small, piece);
        (long heldBig, long allocBig) = Measure(big, piece);
        Assert.That(heldBig, Is.EqualTo(heldSmall), "the buffers held do not grow with the records");
        Assert.That(heldBig, Is.LessThan(4L << 20), "and are a few MiB at most");
        Assert.That(allocBig - allocSmall, Is.LessThan(64 * 1024), $"ten times the records and the allocation is the same within 64 KB (small {allocSmall}, big {allocBig}): no string and no object for a record");
    }

    private static (long Held, long Allocated) Measure(byte[] file, int piece)
    {
        var sink = new CountingSink();
        var reader = new FastaReader(new FastaOptions(), sink);
        long before = GC.GetAllocatedBytesForCurrentThread();
        for (int at = 0; at < file.Length; at += piece) reader.Feed(file.AsSpan(at, Math.Min(piece, file.Length - at)));
        reader.Finish();
        long allocated = GC.GetAllocatedBytesForCurrentThread() - before;
        return (reader.HeldBytes, allocated);
    }

    [Test]
    public void TheNamesBuffer_GrowsToTheLongestName_AndNoFurther()
    {
        var sink = new CountingSink();
        var reader = new FastaReader(new FastaOptions(), sink);
        reader.Feed(Encoding.ASCII.GetBytes(">a\nACGT\n"));
        long short1 = reader.HeldBytes;
        reader.Feed([.. Encoding.ASCII.GetBytes(">"), .. Enumerable.Repeat((byte)'x', 5000), .. Encoding.ASCII.GetBytes("\nAC\n")]);
        long afterLong = reader.HeldBytes;
        for (int i = 0; i < 1000; i++) reader.Feed(Encoding.ASCII.GetBytes(">short\nAC\n"));
        Assert.That(reader.HeldBytes, Is.EqualTo(afterLong), "a long name made the buffer; short names after it do not change it");
        Assert.That(afterLong, Is.GreaterThanOrEqualTo(short1));
        Assert.That(afterLong - short1, Is.LessThan(64 * 1024), "the buffer is the name's size, not the limit's: a name of 5,000 bytes does not allocate 1 MiB");
    }

    [Test]
    public void ALargeFileOfOneRecord_IsReadWithoutALineLimit_AndTheLettersAreTheCleanedBytes()
    {
        var line = new byte[100_000];
        Array.Fill(line, (byte)'c');
        byte[] file = [.. Encoding.ASCII.GetBytes(">big\n"), .. line, .. "\n"u8, .. line, .. "\r\n"u8];
        FastaParse p = FastaRun.Parse(file, new FastaOptions(), 8192);
        Assert.That(p.Error, Is.Null);
        Assert.That(p.Text, Has.Length.EqualTo(200_000));
        Assert.That(p.Text.All(b => b == (byte)'C'), Is.True);
    }
}
