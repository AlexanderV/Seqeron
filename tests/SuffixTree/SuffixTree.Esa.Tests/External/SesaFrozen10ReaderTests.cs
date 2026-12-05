using System.Buffers.Binary;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External.Frozen;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.7, the compatibility of the two directions (ADR-005 section 6, "Migration test plan"): the frozen copy of the header reader of the S1 head (<see cref="Sesa10HeaderReader"/>) is the reader of format 1.0 as it was written.
/// (1) It refuses a container of format 1.1 that uses a feature of 1.1, by the message that it had (the damage message at the width, <c>POS_WIDTH is 5: 4 or 8</c>, and the "not supported" of an LCP codec it does not know): the golden refusal.
/// (2) The reader of 1.1 reads every container of format 1.0 as the 1.0 reader does: the same facts for a valid one, and for a header page with one byte flipped and sealed (the CRC made to fit) the same verdict, every one of the 8,192 flips
/// of every image, with the one difference that is the point of 1.1 (a header that says 1.1 and uses no feature of it).
/// </summary>
[TestFixture]
public unsafe class SesaFrozen10ReaderTests
{
    private static readonly string WithOverflowText = Width5Texts.Overflow1800;

    private static byte[] Image4(string text, bool psi = true, bool rmq = false, ChildCodec codec = ChildCodec.Packed) => SesaTestFile.Image(LcpChildCase.Of(text), psi, codec: codec, rmq: rmq);

    private static (string Outcome, string Message) Frozen(byte[] image)
    {
        fixed (byte* p = image)
        {
            try
            {
                Sesa10HeaderReader.Parse(p, image.Length);
                return ("ok", string.Empty);
            }
            catch (Exception e)
            {
                return (e.GetType().Name, e.Message);
            }
        }
    }

    private static (string Outcome, string Message) Current(byte[] image)
    {
        fixed (byte* p = image)
        {
            try
            {
                SesaHeaderReader.Parse(p, image.Length);
                return ("ok", string.Empty);
            }
            catch (Exception e)
            {
                return (e.GetType().Name, e.Message);
            }
        }
    }

    // ------------------------------------------------------------------------------------------------ the golden refusal

    [Test]
    public void TheReaderOf10_ReadsAContainerOf10_AndThe11Reader_ReadsItTheSame()
    {
        foreach (byte[] image in new[] { Image4("mississippi"), Image4("banana", psi: false), Image4(WithOverflowText, rmq: true), Image4("abracadabra", codec: ChildCodec.Tagged), Image4(string.Empty) })
        {
            Assert.That(Frozen(image).Outcome, Is.EqualTo("ok"), "the control: the frozen reader works");
            fixed (byte* p = image)
            {
                Frozen10Parsed old = Sesa10HeaderReader.Parse(p, image.Length);
                SesaParsed now = SesaHeaderReader.Parse(p, image.Length);
                Assert.That((now.Header.TextLength, now.Header.NodeCount, now.Header.FileSize, now.Header.LrsDepth, now.Header.LrsRank, now.Header.PosWidth, now.Header.Sigma, now.Header.BuildFlags),
                    Is.EqualTo((old.Header.TextLength, old.Header.NodeCount, old.Header.FileSize, old.Header.LrsDepth, old.Header.LrsRank, old.Header.PosWidth, old.Header.Sigma, old.Header.BuildFlags)));
                Assert.That(now.Sections.Select(s => (s.Kind, s.Flags, s.Offset, s.Length, s.Count, s.ElemWidth, s.Codec, s.Param0, s.Param1, s.Crc)),
                    Is.EqualTo(old.Sections.Select(s => (s.Kind, s.Flags, s.Offset, s.Length, s.Count, s.ElemWidth, s.Codec, s.Param0, s.Param1, s.Crc))));
                Assert.That((now.LcpKind, now.Bits, new string(now.Letters), now.Counts64, now.HeaderCrc), Is.EqualTo((old.LcpKind, old.Bits, new string(old.Letters), old.Counts64, old.HeaderCrc)));
            }
        }
    }

    [TestCase("a")]
    [TestCase("banana")]
    [TestCase("mississippi")]
    public void AContainerOfWidth5_IsRefusedByTheReaderOf10_AsDamageAtTheWidth_AndOpenedByThe11Reader(string text)
    {
        foreach (bool rmq in new[] { false, true })
        {
            byte[] image5 = Sesa5Encoder.Encode(Image4(text, rmq: rmq));
            (string outcome, string message) = Frozen(image5);
            Assert.That((outcome, message), Is.EqualTo((nameof(InvalidDataException), "POS_WIDTH is 5: 4 or 8")), "the golden refusal of the 1.0 reader: after the header CRC and FILE_SIZE have passed, at the width");
            Assert.That(Current(image5).Outcome, Is.EqualTo("ok"));
        }
    }

    [Test]
    public void TheLcpCodec4_AtWidth4_IsRefusedByTheReaderOf10_AsNotSupported_AndOpenedByThe11Reader()
    {
        byte[] wide4 = Sesa4Decoder.Decode(Sesa5Encoder.Encode(Image4(WithOverflowText), wideLcp: true), keepWideLcp: true);
        (string outcome, string message) = Frozen(wide4);
        Assert.That(outcome, Is.EqualTo(nameof(NotSupportedException)));
        Assert.That(message, Is.EqualTo("LCP codec 4 is not supported (1: 8-bit, 2: 16-bit, 3: 32-bit entries)"));
        Assert.That(Current(wide4).Outcome, Is.EqualTo("ok"));
    }

    [Test]
    public void AContainerOfFormat11_ThatUsesNoFeature_IsOpenedByTheReaderOf10_AndRefusedByThe11Reader()
    {
        // the 1.0 reader looks at the major version only: this is why a 1.1 header over a 1.0 body is damage for the 1.1 reader (a writer that says 1.1 owes a feature)
        byte[] image = Image4("mississippi");
        BinaryPrimitives.WriteUInt16LittleEndian(image.AsSpan(10), 1);
        SesaTestFile.ResealHeader(image);
        Assert.That(Frozen(image).Outcome, Is.EqualTo("ok"));
        Assert.That(Current(image).Outcome, Is.EqualTo(nameof(InvalidDataException)));
    }

    // ------------------------------------------------------------------------------------------------ 1.0 is read as before

    private static IEnumerable<byte[]> Images() =>
    [
        Image4("mississippi"),
        Image4(WithOverflowText, rmq: true),
        Image4("abracadabra", psi: false, codec: ChildCodec.Tagged),
        Image4(string.Empty),
    ];

    [Test]
    [CancelAfter(300_000)]
    public void EverySealedFlipOfTheHeaderPage_OfAContainerOf10_HasTheVerdictOfTheReaderOf10()
    {
        int compared = 0;
        var differences = new List<string>();
        foreach (byte[] original in Images())
        {
            foreach (byte mask in new byte[] { 0x01, 0xFF })
            {
                for (int i = 0; i < SesaFormat.PageBytes; i++)
                {
                    byte[] image = (byte[])original.Clone();
                    image[i] ^= mask;
                    int count = BinaryPrimitives.ReadInt32LittleEndian(image.AsSpan(48));
                    if (count is >= 0 and <= 62) SesaTestFile.ResealHeader(image); // the CRC is made to fit: the checks behind it see the flip (a count that no table has is refused before the CRC by both readers)
                    (string oldOutcome, string oldMessage) = Frozen(image);
                    (string newOutcome, string newMessage) = Current(image);
                    compared++;
                    if (oldOutcome == newOutcome) continue;
                    differences.Add($"byte {i} xor {mask:X2}: 1.0 reader {oldOutcome} ({oldMessage}), 1.1 reader {newOutcome} ({newMessage})");
                }
            }
        }
        TestContext.Out.WriteLine($"{compared} flips compared, {differences.Count} differences");
        Assert.That(compared, Is.EqualTo(Images().Count() * 8_192));
        // the one difference of 1.1: the minor of the version word flipped to 1 (a header that says 1.1 and uses nothing of it) is damage; every other verdict is the verdict of the reader of 1.0, byte for byte of the header page
        Assert.That(differences.Count, Is.EqualTo(Images().Count()), string.Join("\n", differences));
        Assert.That(differences, Has.All.StartWith("byte 10 xor 01: 1.0 reader ok"), string.Join("\n", differences));
    }
}
