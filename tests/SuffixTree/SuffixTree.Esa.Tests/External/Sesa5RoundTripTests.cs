using System.Buffers.Binary;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.7: the 4 -> 5 round trip of ADR-005 section 6 and the writer of the version word. A container of POS_WIDTH 4 goes to POS_WIDTH 5 (<see cref="Sesa5Encoder"/>) and back (<see cref="Sesa4Decoder"/>) and is the container it was, byte for byte,
/// for every container that the builder writes (the packed child table: the tagged codec has no 5-byte form, so a tagged container comes back as the packed twin of itself, which is what the builder writes for the text with the packed codec); the
/// way there is idempotent from its image; and the header page of the writer (<see cref="SesaFormat.EncodeHeaderPage"/>) says 1.0 for a container that needs nothing of 1.1 and 1.1 for one that does (POS_WIDTH 5, LCP codec 4, a section of kind 14 or 15).
/// </summary>
[TestFixture]
public class Sesa5RoundTripTests
{
    private static readonly string WithOverflow = Width5Texts.WithOverflow(700, 4, 9, 400);

    public static IEnumerable<TestCaseData> Corpus()
    {
        var texts = new List<(string Name, string Text)>
        {
            ("empty", string.Empty), ("one", "a"), ("ab", "ab"), ("banana", "banana"), ("mississippi", "mississippi"), ("abracadabra", "abracadabra"), ("a40", new string('a', 40)),
            ("ababab", "abababababab"), ("random", StringFamilies.Random(500, 3, 5)), ("dna", StringFamilies.RandomDna(3000, 0x44)), ("overflow", WithOverflow), ("protein", StringFamilies.RandomProtein(2000, 3)),
        };
        foreach ((string name, string text) in texts)
            foreach (bool psi in new[] { true, false })
                foreach (bool rmq in text.Length == 0 ? new[] { false } : new[] { false, true })
                    yield return new TestCaseData(text, psi, rmq).SetArgDisplayNames(name, $"psi={psi}", $"rmq={rmq}");
    }

    private static byte[] Built(string text, bool psi, bool rmq, ChildCodec codec)
    {
        using var dir = new TempDir();
        string input = SesaRun.WriteInput(dir, text);
        string target = dir.File("out.sesa");
        SesaBuilder.Build(input, target, SesaRun.Tiny(3, psi: psi) with { ChildCodec = codec, IncludeRmq = rmq });
        return File.ReadAllBytes(target);
    }

    private static void AssertSame(byte[] actual, byte[] expected, string what)
    {
        if (actual.AsSpan().SequenceEqual(expected)) return;
        int at = 0;
        while (at < Math.Min(actual.Length, expected.Length) && actual[at] == expected[at]) at++;
        Assert.Fail($"{what}: {actual.Length} bytes against {expected.Length}, the first difference at byte {at}");
    }

    [TestCaseSource(nameof(Corpus))]
    public void ThePackedContainerOfTheBuilder_GoesTo5AndBack_AndIsTheSameBytes(string text, bool psi, bool rmq)
    {
        byte[] four = Built(text, psi, rmq, ChildCodec.Packed);
        byte[] five = Sesa5Encoder.Encode(four);
        SesaOracle o5 = SesaOracle.FromBytes(five);
        Assert.That((o5.VersionMinor, o5.PosWidth), Is.EqualTo((1, 5)));
        byte[] back = Sesa4Decoder.Decode(five);
        AssertSame(back, four, "4 -> 5 -> 4");
        AssertSame(Sesa5Encoder.Encode(back), five, "5 -> 4 -> 5 (the way there is a function of the container)");
        // the writer of the test images and the builder agree on the container, so the way back also gives the image of the test writer
        AssertSame(Sesa4Decoder.Decode(Sesa5Encoder.Encode(SesaTestFile.Image(LcpChildCase.Of(text), psi, codec: ChildCodec.Packed, rmq: rmq))), four, "the image of the tests, 4 -> 5 -> 4");
    }

    [TestCaseSource(nameof(Corpus))]
    public void TheTaggedContainerOfTheBuilder_ComesBackAsItsPackedTwin(string text, bool psi, bool rmq)
    {
        byte[] tagged = Built(text, psi, rmq, ChildCodec.Tagged);
        byte[] back = Sesa4Decoder.Decode(Sesa5Encoder.Encode(tagged));
        AssertSame(back, Built(text, psi, rmq, ChildCodec.Packed), "tagged -> 5 -> 4 is the container that the builder writes with the packed codec");
        Assert.That(SesaOracle.FromBytes(back).Get(SesaFormat.KindChild).Codec, Is.EqualTo(SesaFormat.ChildCodecPacked));
    }

    [Test]
    public void TheWayBack_RefusesWhatDoesNotFit4Bytes_AndWhatIsNotAContainerOfWidth5()
    {
        byte[] five = Sesa5Encoder.Encode(SesaTestFile.Image(LcpChildCase.Of("mississippi")));
        Assert.Throws<InvalidDataException>(() => Sesa4Decoder.Decode(SesaTestFile.Image(LcpChildCase.Of("mississippi"))), "a container of width 4");
        // a position of 2^32 does not go back
        byte[] big = (byte[])five.Clone();
        OracleSection sa = SesaOracle.FromBytes(big).Get(SesaFormat.KindSa);
        big[sa.Offset + (5 * 3) + 4] = 1;
        SesaTestFile.Reseal(big);
        Assert.Throws<OverflowException>(() => Sesa4Decoder.Decode(big));
        byte[] wide = Sesa5Encoder.Encode(SesaTestFile.Image(LcpChildCase.Of("mississippi")), wideLcp: true);
        Assert.Throws<InvalidDataException>(() => Sesa4Decoder.Decode(wide), "an LCP array of codec 4 has no form in a container of version 1.0");
        // with the codec kept, the container is a 1.1 container of width 4 that comes back to width 5 and the same queries
        byte[] kept = Sesa4Decoder.Decode(wide, keepWideLcp: true);
        Assert.That((SesaOracle.FromBytes(kept).VersionMinor, SesaOracle.FromBytes(kept).PosWidth), Is.EqualTo((1, 4)));
    }

    // ------------------------------------------------------------------------------------------------ the version word of the writer

    private static byte[] Page(int posWidth, params (int Kind, int Codec)[] sections)
    {
        var header = new SesaHeader { TextLength = 0, NodeCount = 1, FileSize = 4096 + (64 * sections.Length), PosWidth = posWidth };
        SesaSection[] table = [.. sections.Select((s, i) => new SesaSection(s.Kind, SesaFormat.FlagHasCrc, 4096 + (64 * i), 64, 1, 4, s.Codec, 0, 0, 0))];
        return SesaFormat.EncodeHeaderPage(header, table, withMagic: true);
    }

    private static (int Major, int Minor) Version(byte[] page) => (BinaryPrimitives.ReadUInt16LittleEndian(page.AsSpan(8)), BinaryPrimitives.ReadUInt16LittleEndian(page.AsSpan(10)));

    [TestCase(4, 1, 0)]
    [TestCase(4, 2, 0)]
    [TestCase(4, 3, 0)]
    [TestCase(4, 4, 1)]
    [TestCase(5, 1, 1)]
    [TestCase(5, 2, 1)]
    [TestCase(5, 3, 1)]
    [TestCase(5, 4, 1)]
    public void TheHeaderOfTheWriter_SaysVersion11_WhenTheContainerNeedsIt_AndVersion10Otherwise(int posWidth, int lcpCodec, int minor)
    {
        byte[] page = Page(posWidth, (SesaFormat.KindText, 4), (SesaFormat.KindLcp, lcpCodec));
        Assert.That(Version(page), Is.EqualTo((1, minor)));
        Assert.That(SesaOracle.FromBytes(page).HeaderCrc, Is.EqualTo(SesaOracle.FromBytes(page).ExpectedHeaderCrc()), "the header CRC covers the version word the writer chose");
    }

    [TestCase(14)]
    [TestCase(15)]
    public void TheHeaderOfTheWriter_SaysVersion11_ForASectionDefinedBy11(int kind)
    {
        Assert.That(Version(Page(4, (SesaFormat.KindLcp, 1), (kind, 1))), Is.EqualTo((1, 1)));
        Assert.That(Version(Page(4, (SesaFormat.KindLcp, 1), (SesaFormat.KindRmq, 1), (SesaFormat.KindPsi, 1), (SesaFormat.KindBuildInfo, 1))), Is.EqualTo((1, 0)), "the sections of 1.0 (PSI, RMQ, BUILD_INFO) are not features of 1.1");
    }

    [Test]
    public void TheHeaderOfTheWriter_WithNoLcpSection_AtWidth4_IsVersion10()
    {
        Assert.That(Version(Page(4)), Is.EqualTo((1, 0)));
        Assert.That(Version(Page(5)), Is.EqualTo((1, 1)));
    }

    [Test]
    public void TheBuilder_WritesVersion10_ForEveryContainerThatFitsFourBytes()
    {
        foreach (string text in new[] { "banana", WithOverflow, string.Empty })
            foreach (ChildCodec codec in new[] { ChildCodec.Tagged, ChildCodec.Packed })
            {
                SesaOracle o = SesaOracle.FromBytes(Built(text, true, text.Length > 0, codec));
                Assert.That((o.VersionMajor, o.VersionMinor, o.PosWidth), Is.EqualTo((1, 0, 4)), $"{text.Length} symbols, {codec}");
            }
    }
}
