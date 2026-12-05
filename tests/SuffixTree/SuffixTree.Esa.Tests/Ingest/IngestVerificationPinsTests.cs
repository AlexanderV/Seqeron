using System.Text;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>
/// Pins for three single-site mutants of the orchestrator's verification of S2.11 that the tests of the package did not kill (each test below is red against its mutant and green on the code): the first byte of the padding of a width-5 DOCMAP
/// section (the check took "a non-zero byte after the first"), a name that ends one byte past the name area (the check took "two bytes past"; a loop over the records stopped at the next record, whose start is then after its end),
/// and the reader that has failed or finished (a second <c>Finish</c> and a <c>Finish</c> after a failure must do nothing).
/// </summary>
[TestFixture]
public sealed unsafe class IngestVerificationPinsTests
{
    private static byte[] B(string s) => Encoding.UTF8.GetBytes(s);

    private static (byte[] Payload, SesaSection Entry) Make(IReadOnlyList<FastaRecord> records, int w = 4)
    {
        byte[] payload = DocMapOracle.Encode(records, w);
        long names = records.Sum(r => (long)r.Name.Length);
        return (payload, new SesaSection(SesaFormat.KindDocMap, SesaFormat.FlagHasCrc, 4096, payload.Length, records.Count, w, 1, names, 0, 0));
    }

    [Test]
    public void AtWidth5_EachOfTheThreeBytesOfPadding_MustBeZero_TheFirstToo()
    {
        (byte[] payload, SesaSection entry) = Make([new(B("a"), 0, 3), new(B("bc"), 3, 4)], 5);
        fixed (byte* p = payload)
        {
            Assert.DoesNotThrow(DocMapReader.Create(p, entry, 7, 5).Verify, "the table as it is written");
            for (int k = 1; k <= 3; k++)
            {
                payload[^k] = 0x80;
                Assert.Throws<InvalidDataException>(DocMapReader.Create(p, entry, 7, 5).Verify, $"padding byte {3 - k} of 0..2 is not zero");
                payload[^k] = 0;
            }
            Assert.DoesNotThrow(DocMapReader.Create(p, entry, 7, 5).Verify, "the table again, restored");
        }
    }

    [Test]
    public void ANameThatEndsOneByteBeyondTheArea_IsDamage_AtEveryRecord_OnTheAccessorItself()
    {
        // the table: names "alpha", "", "béta" (5 bytes), "last": the area has 14 bytes and the offsets are 0 5 5 10 14; the end of record i is the offset i + 1, set here to 15 (the area plus one) and the record read alone: a loop over all
        // the records would be stopped by the next record, whose start is then after its end, and would not show that this record's own check lets the byte through
        List<FastaRecord> table = [new(B("alpha"), 0, 12), new(B(""), 12, 0), new(B("béta"), 12, 8), new(B("last"), 20, 4)];
        long r = table.Count;
        for (int record = 0; record < table.Count; record++)
        {
            (byte[] payload, SesaSection entry) = Make(table);
            BitConverter.TryWriteBytes(payload.AsSpan((int)(4 * (r + record + 1))), 15u);
            fixed (byte* p = payload)
            {
                DocMapReader reader = DocMapReader.Create(p, entry, 24, 4);
                Assert.Throws<InvalidDataException>(() => reader.NameBytes(record), $"the name of record {record} ends one byte past the area");
                Assert.Throws<InvalidDataException>(() => reader.Name(record), $"the name of record {record} (as a string)");
            }
        }
    }

    [Test]
    public void AReaderThatHasFailed_ReportsItsFailureOnce_AndAReaderThatHasFinished_RecordsNothingMore()
    {
        var failedSink = new RecordingSink();
        var failed = new FastaReader(new FastaOptions(), failedSink);
        Assert.That(failed.Feed(Encoding.Latin1.GetBytes(">a\nAC\r")), Is.True, "a CR that ends a piece waits for its LF");
        Assert.Throws<InvalidDataException>(() => failed.Feed(Encoding.Latin1.GetBytes("X")), "a CR that no LF follows");
        Assert.DoesNotThrow(failed.Finish, "the failure was reported by Feed; Finish after it reports nothing more");
        Assert.Throws<InvalidOperationException>(() => failed.Feed(Encoding.Latin1.GetBytes("A")), "a reader that has failed reads no more");

        var sink = new RecordingSink();
        var done = new FastaReader(new FastaOptions(), sink);
        done.Feed(Encoding.Latin1.GetBytes(">only"));
        done.Finish();
        done.Finish();
        Assert.That(sink.RecordCalls, Is.EqualTo(1), "the name of the last header is complete once: a second Finish records nothing");
    }
}
