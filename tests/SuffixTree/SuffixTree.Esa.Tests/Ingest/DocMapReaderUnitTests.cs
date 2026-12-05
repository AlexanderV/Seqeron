using System.Text;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>
/// The reader of the DOCMAP section over payloads that the tests write by hand (work package S2.11): the entry checks one field at a time (what the Sections level calls), the accessors against a table that is damaged in a way no level has seen (the reader bounds its own reads),
/// the checks of the Structure level one by one, and the layout at width 5 with numbers above 2^32.
/// </summary>
[TestFixture]
public sealed unsafe class DocMapReaderUnitTests
{
    private static byte[] B(string s) => Encoding.UTF8.GetBytes(s);

    private static (byte[] Payload, SesaSection Entry) Make(IReadOnlyList<FastaRecord> records, int w = 4)
    {
        byte[] payload = DocMapOracle.Encode(records, w);
        long names = records.Sum(r => (long)r.Name.Length);
        return (payload, new SesaSection(SesaFormat.KindDocMap, SesaFormat.FlagHasCrc, 4096, payload.Length, records.Count, w, 1, names, 0, 0));
    }

    private static List<FastaRecord> Table() => [new(B("alpha"), 0, 12), new(B(""), 12, 0), new(B("béta"), 12, 8), new(B("last"), 20, 4)];

    // the reader keeps a pointer into the payload: a `fixed` that ends at the return would let a collection move the array under it, so the reader gets a copy on the pinned object heap, which the fixture keeps alive until the test ends
    private readonly List<byte[]> _pinned = [];

    [TearDown]
    public void ReleaseThePinnedPayloads() => _pinned.Clear();

    private DocMapReader Reader(byte[] payload, SesaSection entry, long textLength, int w = 4)
    {
        byte[] pinned = GC.AllocateUninitializedArray<byte>(payload.Length, pinned: true);
        payload.CopyTo(pinned, 0);
        _pinned.Add(pinned);
        fixed (byte* p = pinned) return DocMapReader.Create(p, entry, textLength, w);
    }

    // ------------------------------------------------------------------------------------------------ the entry, field by field

    [Test]
    public void TheEntryOfAGoodTable_IsAccepted_AtBothWidths()
    {
        foreach (int w in new[] { 4, 5 })
        {
            (byte[] _, SesaSection entry) = Make(Table(), w);
            Assert.DoesNotThrow(() => DocMapReader.CheckEntry(entry, w), $"width {w}");
        }
    }

    private static readonly string[] s_badEntries =
    [
        "no CRC", "REQUIRED", "count 0", "count 0 and a length that agrees", "count 1 more", "count 1 less", "count huge", "count wraps the length", "count negative", "width 5", "width 0", "codec 0", "codec 2",
        "param0 1 more", "param0 1 less", "param0 negative", "param0 above the length", "param1 1", "length 1 more", "length 1 less", "length 0",
    ];

    private static SesaSection Damage(string name, SesaSection e) => name switch
    {
        "no CRC" => e with { Flags = 0 },
        "REQUIRED" => e with { Flags = SesaFormat.FlagHasCrc | SesaFormat.FlagRequired },
        "count 0" => e with { Count = 0 },
        "count 0 and a length that agrees" => e with { Count = 0, Param0 = 0, Length = 4 }, // one offset of the names and nothing else: the arithmetic of the length alone accepts it
        "count 1 more" => e with { Count = e.Count + 1 },
        "count 1 less" => e with { Count = e.Count - 1 },
        "count huge" => e with { Count = long.MaxValue / 2 },
        "count wraps the length" => e with { Count = e.Count + (1L << 61) }, // 4 (2 (r + 2^61) + 1) is 4 (2 r + 1) modulo 2^64: the arithmetic of the length alone would accept it
        "count negative" => e with { Count = -3 },
        "width 5" => e with { ElemWidth = 5 },
        "width 0" => e with { ElemWidth = 0 },
        "codec 0" => e with { Codec = 0 },
        "codec 2" => e with { Codec = 2 },
        "param0 1 more" => e with { Param0 = e.Param0 + 1 },
        "param0 1 less" => e with { Param0 = e.Param0 - 1 },
        "param0 negative" => e with { Param0 = -1 },
        "param0 above the length" => e with { Param0 = e.Length + 1 },
        "param1 1" => e with { Param1 = 1 },
        "length 1 more" => e with { Length = e.Length + 1 },
        "length 1 less" => e with { Length = e.Length - 1 },
        "length 0" => e with { Length = 0 },
        _ => throw new ArgumentOutOfRangeException(nameof(name), name, "a damage that is not in the table"),
    };

    public static IEnumerable<TestCaseData> BadEntries() => s_badEntries.Select(n => new TestCaseData(n).SetName($"entry__{n}"));

    [TestCaseSource(nameof(BadEntries))]
    public void AnEntry_ThatIsNotARecordTable_IsRefusedAsDamage(string name)
    {
        (byte[] _, SesaSection entry) = Make(Table());
        InvalidDataException e = Assert.Throws<InvalidDataException>(() => DocMapReader.CheckEntry(Damage(name, entry), 4), name)!;
        if (name == "param0 above the length") Assert.That(e.Message, Does.Contain("PARAM0"), "the field that is wrong is named, not the length that follows from it");
        if (name == "count huge") Assert.That(e.Message, Does.Contain("COUNT"), name);
        if (name == "count 0 and a length that agrees") Assert.That(e.Message, Does.Contain("at least one record"));
    }

    [Test]
    public void AnEntryAtWidth5_NeedsItsThreeBytesOfPaddingInTheLength_AndAWidth4EntryDoesNot()
    {
        (byte[] _, SesaSection five) = Make(Table(), 5);
        Assert.Throws<InvalidDataException>(() => DocMapReader.CheckEntry(five with { Length = five.Length - 3 }, 5), "no padding in the length");
        (byte[] _, SesaSection four) = Make(Table(), 4);
        Assert.Throws<InvalidDataException>(() => DocMapReader.CheckEntry(four with { Length = four.Length + 3 }, 4), "padding where there is none");
        Assert.Throws<InvalidDataException>(() => DocMapReader.CheckEntry(four, 5), "a width-4 table in a container of width 5");
    }

    // ------------------------------------------------------------------------------------------------ the accessors bound their own reads

    [Test]
    public void TheAccessors_ReadAGoodTable()
    {
        List<FastaRecord> table = Table();
        (byte[] payload, SesaSection entry) = Make(table);
        DocMapReader reader = Reader(payload, entry, 24);
        Assert.That((reader.Count, reader.TextLength), Is.EqualTo((4L, 24L)));
        for (int i = 0; i < table.Count; i++) Assert.That((reader.Name(i), reader.Start(i), reader.Length(i)), Is.EqualTo((table[i].NameText, table[i].Start, table[i].Length)), $"record {i}");
        Assert.DoesNotThrow(reader.Verify);
    }

    [Test]
    public void LengthOfARecord_WhoseStartIsAfterTheNext_IsDamage_NotANegativeLength()
    {
        List<FastaRecord> table = Table();
        (byte[] payload, SesaSection entry) = Make(table);
        payload[4 * 1] = 30; // START[1] = 30, START[2] = 12
        DocMapReader reader = Reader(payload, entry, 24);
        Assert.Throws<InvalidDataException>(() => reader.Length(1));
        payload[4 * 1] = 12;
        payload[4 * 3] = 99; // the last start is after the end of the text
        DocMapReader last = Reader(payload, entry, 24);
        Assert.Throws<InvalidDataException>(() => last.Length(3), "the last record, to the end of the text");
    }

    [Test]
    public void ANameWhoseOffsetsAreOutsideTheNameArea_IsDamage_NeverARead()
    {
        List<FastaRecord> table = Table();
        long r = table.Count;
        foreach ((string what, int index, uint value) in new[] { ("a name that ends past the area", 2, 1000u), ("a name that ends before it starts", 2, 0u), ("the last offset past the area", 4, 99u), ("a name longer than the limit", 3, 0xFFFFFFFFu), ("a name that starts past the area", 1, 500u) })
        {
            (byte[] payload, SesaSection entry) = Make(table);
            BitConverter.TryWriteBytes(payload.AsSpan((int)(4 * (r + index))), value);
            DocMapReader reader = Reader(payload, entry, 24);
            Assert.Throws<InvalidDataException>(() => { for (int i = 0; i < r; i++) _ = reader.NameBytes(i); }, what);
        }
    }

    [Test]
    public void ANameOfTheLimit_IsReadWhole_ButNotOneByteMore()
    {
        var big = new FastaRecord(Enumerable.Repeat((byte)'n', FastaReader.MaxNameBytes).ToArray(), 0, 1);
        (byte[] payload, SesaSection entry) = Make([big]);
        Assert.That(Reader(payload, entry, 1).NameBytes(0).Length, Is.EqualTo(FastaReader.MaxNameBytes));
        var bigger = new FastaRecord(Enumerable.Repeat((byte)'n', FastaReader.MaxNameBytes + 1).ToArray(), 0, 1);
        (byte[] payload2, SesaSection entry2) = Make([bigger]);
        DocMapReader reader = Reader(payload2, entry2, 1);
        Assert.Throws<InvalidDataException>(() => reader.NameBytes(0));
        Assert.Throws<InvalidDataException>(reader.Verify);
    }

    [Test]
    public void TheIndex_IsCheckedOnEveryAccessor()
    {
        (byte[] payload, SesaSection entry) = Make(Table());
        DocMapReader reader = Reader(payload, entry, 24);
        foreach (long bad in new[] { -1L, 4L, 5L, long.MaxValue })
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => reader.Start(bad));
            Assert.Throws<ArgumentOutOfRangeException>(() => reader.Length(bad));
            Assert.Throws<ArgumentOutOfRangeException>(() => reader.NameBytes(bad));
            Assert.Throws<ArgumentOutOfRangeException>(() => reader.Name(bad));
        }
        Assert.DoesNotThrow(() => reader.Start(3));
    }

    // ------------------------------------------------------------------------------------------------ the checks of the Structure level, one by one

    public static IEnumerable<TestCaseData> StructureDamage()
    {
        // the table of Table(): r = 4, starts 0 12 12 20, text 24; name offsets 0 5 5 10 14 (the name of record 2 is "b" + "é" (2 bytes) + "ta": 5 bytes)
        yield return new TestCaseData("the first start is not 0", 0, 1u, 24L);
        yield return new TestCaseData("a start decreases", 3, 11u, 24L);
        yield return new TestCaseData("the last start is the end of the text plus one", 3, 25u, 24L);
        yield return new TestCaseData("the last start is past the text", 3, 24u, 23L);
        yield return new TestCaseData("the first offset of the names is not 0", 4, 1u, 24L);
        yield return new TestCaseData("the offsets of the names decrease", 6, 2u, 24L);
        yield return new TestCaseData("the last offset is less than the size of the area", 8, 13u, 24L);
        yield return new TestCaseData("the last offset is more than the size of the area", 8, 15u, 24L);
    }

    [TestCaseSource(nameof(StructureDamage))]
    public void TheStructureLevel_RefusesEachDamage(string name, int number, uint value, long textLength)
    {
        (byte[] payload, SesaSection entry) = Make(Table());
        BitConverter.TryWriteBytes(payload.AsSpan(4 * number), value);
        DocMapReader reader = Reader(payload, entry, textLength);
        Assert.Throws<InvalidDataException>(reader.Verify, name);
    }

    [Test]
    public void TheStructureLevel_AcceptsAStartEqualToTheEndOfTheText_AndEqualStarts()
    {
        (byte[] payload, SesaSection entry) = Make([new(B("a"), 0, 0), new(B("b"), 0, 24), new(B("c"), 24, 0)]);
        Assert.DoesNotThrow(Reader(payload, entry, 24).Verify);
    }

    [Test]
    public void TheStructureLevel_RefusesANameThatIsNotUtf8_AtTheFirstAndTheLastRecord()
    {
        foreach (int record in new[] { 0, 3 })
        {
            List<FastaRecord> table = Table();
            (byte[] payload, SesaSection entry) = Make(table);
            long areaAt = 4 * ((2 * table.Count) + 1);
            long nameAt = areaAt + table.Take(record).Sum(r => (long)r.Name.Length);
            payload[nameAt] = 0xFF;
            Assert.Throws<InvalidDataException>(Reader(payload, entry, 24).Verify, $"record {record}");
        }
    }

    // ------------------------------------------------------------------------------------------------ width 5, numbers above 2^32

    [Test]
    public void AtWidth5_TheNumbersAreFiveBytes_AboveTwoToThe32_AndTheMaskKeepsTheFortiethBit()
    {
        long big = (1L << 32) + 12345, bigger = (1L << 39) + 7, textLength = (1L << 40) - 1;
        var records = new List<FastaRecord> { new(B("one"), 0, big), new(B("two"), big, bigger - big), new(B(""), bigger, textLength - bigger) };
        (byte[] payload, SesaSection entry) = Make(records, 5);
        DocMapReader reader = Reader(payload, entry, textLength, 5);
        for (int i = 0; i < records.Count; i++) Assert.That((reader.Start(i), reader.Length(i), reader.Name(i)), Is.EqualTo((records[i].Start, records[i].Length, records[i].NameText)), $"record {i}");
        reader.Verify();
        // the load of eight bytes at START[0] reaches into START[1], which is not zero: the mask keeps the five bytes of the number (Start(0) = 0 above); a first start that is not zero is refused
        payload[0] = 1;
        Assert.Throws<InvalidDataException>(Reader(payload, entry, textLength, 5).Verify);
    }
}
