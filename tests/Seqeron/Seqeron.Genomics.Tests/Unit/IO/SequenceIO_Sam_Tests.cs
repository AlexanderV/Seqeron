using NUnit.Framework;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests;

/// <summary>
/// SequenceIO SAM (B20 F73). Expected values: SAMv1 specification (hts-specs SAMv1.tex §1) and pysam 0.24.1 / htslib.
/// </summary>
[TestFixture]
public class SequenceIO_Sam_Tests
{
    private const string Header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ref\tLN:45\n@CO\tfree\ttext\n";

    private const string First = "r001\t99\tref\t7\t30\t8M2I4M1D3M\t=\t37\t39\tTTAGATAAAGGATACTG\t*";

    private const string Second =
        "r001\t147\tref\t37\t30\t9M\t=\t7\t-39\tCAGCGGCAT\t*\tNM:i:1\tXB:B:c,1,-2\tXF:f:.5\tXZ:Z:a b\tXH:H:1AE3\tXA:A:Q";

    private const string Text = Header + First + "\n" + Second + "\n";

    [Test]
    public void ReadSam_ReturnsHeaderAllMandatoryFieldsAndTypedTags()
    {
        var (header, lazy) = SequenceIO.ReadSam(new StringReader(Text));
        var records = lazy.ToList();

        Assert.That(header.Lines.Select(l => l.RecordType), Is.EqualTo(new[] { "HD", "SQ", "CO" }));
        Assert.That(header.Lines[0]["SO"], Is.EqualTo("coordinate"));
        Assert.That(header.Lines[2].Comment, Is.EqualTo("free\ttext"));
        Assert.That(header.GetReferenceSequences(), Is.EqualTo(new[] { ("ref", 45) }));

        var second = records[1];
        Assert.Multiple(() =>
        {
            Assert.That(second.MateReferenceName, Is.EqualTo("="));
            Assert.That(second.ResolvedMateReferenceName, Is.EqualTo("ref"));
            Assert.That(second.MatePosition, Is.EqualTo(7));
            Assert.That(second.TemplateLength, Is.EqualTo(-39));
            Assert.That(second.Tags.Select(t => t.Name), Is.EqualTo(new[] { "NM", "XB", "XF", "XZ", "XH", "XA" }));
            Assert.That(second.GetTag("NM")!.Value.GetValue(), Is.EqualTo(1L));
            Assert.That(second.GetTag("XB")!.Value.GetValue(), Is.EqualTo(new sbyte[] { 1, -2 }));
            Assert.That(second.GetTag("XF")!.Value.GetValue(), Is.EqualTo(0.5f));
            Assert.That(second.GetTag("XZ")!.Value.GetValue(), Is.EqualTo("a b"));
            Assert.That(second.GetTag("XH")!.Value.GetValue(), Is.EqualTo(new byte[] { 0x1a, 0xe3 }));
            Assert.That(second.GetTag("XA")!.Value.GetValue(), Is.EqualTo('Q'));
            Assert.That(second.GetTag("ZZ"), Is.Null);
        });
    }

    /// <summary>The records come from the reader while they are enumerated, so a second enumeration would find the rest of the file only: nothing or, for <c>ReadSam</c>, the first record.</summary>
    [Test]
    public void ReadSamAndParseSam_SecondEnumeration_ThrowsInsteadOfLosingRecords()
    {
        var (_, read) = SequenceIO.ReadSam(new StringReader(Text));
        IEnumerable<SequenceIO.SamRecord> parsed = SequenceIO.ParseSam(new StringReader(Text));
        var (_, none) = SequenceIO.ReadSam(new StringReader(Header));
        foreach (var (records, count) in new[] { (read, 2), (parsed, 2), (none, 0) })
        {
            Assert.That(records.Count(), Is.EqualTo(count));
            var error = Assert.Throws<InvalidOperationException>(() => records.Count());
            Assert.That(error!.Message, Does.Contain("read once from the reader").And.Contain("ToList()"));
        }

        // Any() has taken the first record out of the reader
        var (_, begun) = SequenceIO.ReadSam(new StringReader(Text));
        Assert.That(begun.Any());
        Assert.Throws<InvalidOperationException>(() => begun.ToList());

        IEnumerable<SequenceIO.SamRecord> fromText = SequenceIO.ParseSamString(Text);
        List<SequenceIO.SamRecord> first = fromText.ToList();
        Assert.That(first, Has.Count.EqualTo(2));
        Assert.That(fromText, Is.EqualTo(first), "the text can be read again");
    }

    [Test]
    public void ToSam_RoundTripsTheText()
    {
        var (header, records) = SequenceIO.ReadSam(new StringReader(Text));
        var list = records.ToList();

        Assert.That(SequenceIO.ToSam(list, header), Is.EqualTo(Text));
        Assert.That(SequenceIO.FormatSamLine(list[1]), Is.EqualTo(Second));
        Assert.That(SequenceIO.ParseSamString(Text), Is.EqualTo(list), "value equality includes the tags");
    }

    [Test]
    public void SamRecord_Defaults_AreUnavailableMateAndNoTags()
    {
        var record = new SequenceIO.SamRecord("r", 4, "*", 0, 0, "*", "*", "*");

        Assert.That(SequenceIO.FormatSamLine(record), Is.EqualTo("r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*"));
        Assert.Throws<FormatException>(() => SequenceIO.FormatSamLine(record with { Sequence = "AC GT" }));
    }

    private static string Line(int field, string value)
    {
        var fields = new[] { "r", "0", "ref", "1", "0", "4M", "*", "0", "0", "ACGT", "IIII" };
        fields[field] = value;
        return Header + string.Join('\t', fields) + "\n";
    }

    [TestCase(0, "")]
    [TestCase(0, "a@b")]
    [TestCase(1, "x")]
    [TestCase(1, "65536")]
    [TestCase(1, "-1")]
    [TestCase(2, "chr9")]           // not in @SQ (htslib would turn the read into an unmapped one)
    [TestCase(3, "-1")]
    [TestCase(3, "2147483648")]
    [TestCase(4, "256")]
    [TestCase(5, "3M")]             // htslib: CIGAR and query sequence are of different length
    [TestCase(5, "4Q")]
    [TestCase(5, "M")]
    [TestCase(5, "")]
    [TestCase(5, "2M1H2M")]
    [TestCase(5, "2M1S2M")]
    [TestCase(6, "chr9")]
    [TestCase(9, "AC1T")]
    [TestCase(9, "*")]              // QUAL without SEQ
    [TestCase(10, "III")]           // htslib: SEQ and QUAL are of different length
    public void ParseSam_MalformedField_ThrowsInsteadOfSkipping(int field, string value)
    {
        var error = Assert.Throws<FormatException>(() => SequenceIO.ParseSamString(Line(field, value)).ToList());
        Assert.That(error!.Message, Does.Contain("line 4"));
    }

    [TestCase("NM:i:x")]
    [TestCase("NM:i:4294967296")]
    [TestCase("XA:A:ab")]
    [TestCase("XF:f:abc")]
    [TestCase("XH:H:1AE")]
    [TestCase("XB:B:c,200")]
    [TestCase("XB:B:x,1")]
    [TestCase("XB:B:i,1,")]
    [TestCase("X:i:1")]
    [TestCase("1X:i:1")]
    [TestCase("XX:q:1")]
    [TestCase("XXi1")]
    [TestCase("NM:i:1\tNM:i:2")]
    public void ParseSam_MalformedTag_Throws(string tags) =>
        Assert.Throws<FormatException>(
            () => SequenceIO.ParseSamString(Header + First + "\t" + tags + "\n").ToList());

    [TestCase("r\t0\tref\t1\t0\t4M\t*\t0\t0\tACGT\n")]   // ten fields
    [TestCase(First + "\n\n" + First + "\n")]
    [TestCase(First + "\n@CO\tlate\n")]
    [TestCase("@SQ\tSN:a\n")]
    [TestCase("@SQ\tLN:5\n")]
    [TestCase("@SQ\tSN:a\tLN:0\n")]
    [TestCase("@SQ\tSN:a\tLN:5\n@SQ\tSN:a\tLN:5\n")]
    [TestCase("@SQ\tSN:a\tLN:5\tfoo\n")]
    [TestCase("@SQ SN:a LN:5\n")]
    [TestCase("@SQ\tSN:a\tLN:5\n@HD\tVN:1.6\n")]
    [TestCase("@HD\tSO:unknown\n")]
    [TestCase("@RG\tSM:a\n")]
    [TestCase("@PG\tID:a\n@PG\tID:a\n")]
    [TestCase("@XX\tab:c\n")]
    public void ParseSam_MalformedStructure_Throws(string text) =>
        Assert.Throws<FormatException>(() => SequenceIO.ParseSamString(text).ToList());

    [Test]
    public void ParseSam_WithoutHeader_AcceptsAnyReferenceName()
    {
        var record = SequenceIO.ParseSamString("r\t0\tchr9\t1\t0\t4M\t*\t0\t0\tACGT\tIIII").Single();

        Assert.That(record.ReferenceName, Is.EqualTo("chr9"));
    }
}
