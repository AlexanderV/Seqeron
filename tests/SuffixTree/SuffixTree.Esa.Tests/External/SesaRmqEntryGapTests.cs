using System.Buffers.Binary;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.5c, the entry of the RMQ section at the limits of its checks (mutants F01 - F13 of <c>make_s25_mutants.py</c>, which were never run): a fanout of 1 and one of 2048 are outside the range of 2 to 1024 that the reader
/// accepts (a fanout of 2048 with an entry that is consistent in every other field is the case that only the range check refuses), the LENGTH of the entry is the entries times their width (and, at width 5, 3 bytes of padding), and two
/// entries of kind 9 are refused by the header reader (so that the entry that the pack checks is the only one: the mutant that takes the first instead of the last of two is equivalent).
/// </summary>
[TestFixture]
public class SesaRmqEntryGapTests
{
    private const string Text = "mississippimississippiabracadabra";

    private static EsaIndex OpenAtHeader(TempDir dir, byte[] image, EsaAccessMode access, out SesaFile file)
    {
        string path = dir.File("c-" + Guid.NewGuid().ToString("N") + ".sesa");
        File.WriteAllBytes(path, image);
        file = SesaFile.Open(path, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = access });
        return EsaIndex.FromFile(file);
    }

    [TestCase(2048, true)]
    [TestCase(4096, true)]
    [TestCase(1024, false)]
    [TestCase(2, false)]
    public void AFanoutAbove1024_IsRefused_EvenWhenTheEntryIsConsistentInEveryOtherField(int fanout, bool refused)
    {
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(Text), psi: true, rmq: true, fanout: fanout);
        using var dir = new TempDir();
        foreach (EsaAccessMode access in new[] { EsaAccessMode.Checked, EsaAccessMode.Trusted })
        {
            EsaIndex index = OpenAtHeader(dir, image, access, out SesaFile file);
            using (file)
            {
                if (refused) Assert.That(() => _ = index.Navigation, Throws.TypeOf<InvalidDataException>().With.Message.Contain("fanout"), $"fanout {fanout}, {access}");
                else Assert.That(index.Navigation.Pyramid.Fanout, Is.EqualTo(fanout), $"fanout {fanout}, {access}");
            }
        }
        if (refused) Assert.That(() => SesaTestFile.OpenImage(dir, image, EsaValidationLevel.Sections, name: "sections.sesa"), Throws.TypeOf<InvalidDataException>().With.Message.Contain("RMQ"));
    }

    [TestCase(0L)]
    [TestCase(1L)]
    [TestCase(-3L)]
    public void AFanoutBelow2_IsRefusedAsDamage_NotAsAnArgumentError(long fanout)
    {
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(Text), psi: true, rmq: true);
        SesaOracle oracle = SesaOracle.FromBytes(image);
        int entry = 128 + (64 * oracle.Get(SesaFormat.KindRmq).Index);
        BinaryPrimitives.WriteInt64LittleEndian(image.AsSpan(entry + 40), fanout);
        SesaTestFile.ResealHeader(image);
        using var dir = new TempDir();
        foreach (EsaAccessMode access in new[] { EsaAccessMode.Checked, EsaAccessMode.Trusted })
        {
            EsaIndex index = OpenAtHeader(dir, image, access, out SesaFile file);
            using (file) Assert.That(() => _ = index.Navigation, Throws.TypeOf<InvalidDataException>(), $"fanout {fanout}, {access}");
        }
    }

    [TestCase(-4L)]
    [TestCase(-1L)]
    [TestCase(1L)]
    [TestCase(4L)]
    [TestCase(64L)]
    public void ALengthThatIsNotTheEntriesTimesTheirWidth_IsRefused_ByTheNavigationPack(long delta)
    {
        // the RMQ section is the last of the file and the header reader wants FILE_SIZE to be the end of the last section, so the damage that reaches the pack is a LENGTH that is wrong together with the FILE_SIZE (the file cut or padded to fit it)
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(Text), psi: true, rmq: true, fanout: 4);
        SesaOracle oracle = SesaOracle.FromBytes(image);
        OracleSection rmq = oracle.Get(SesaFormat.KindRmq);
        Assert.That(rmq.Offset + rmq.Length, Is.EqualTo(image.Length), "the RMQ section is the last one");
        int entry = 128 + (64 * rmq.Index);
        Array.Resize(ref image, image.Length + (int)delta);
        BinaryPrimitives.WriteInt64LittleEndian(image.AsSpan(entry + 16), rmq.Length + delta);
        BinaryPrimitives.WriteInt64LittleEndian(image.AsSpan(32), image.Length);
        SesaTestFile.ResealHeader(image);
        using var dir = new TempDir();
        foreach (EsaAccessMode access in new[] { EsaAccessMode.Checked, EsaAccessMode.Trusted })
        {
            EsaIndex index = OpenAtHeader(dir, image, access, out SesaFile file); // the header level accepts it: the layout is consistent
            using (file) Assert.That(() => _ = index.Navigation, Throws.TypeOf<InvalidDataException>().With.Message.Contain("RMQ"), $"LENGTH {rmq.Length + delta} instead of {rmq.Length}, {access}");
        }
    }

    [Test]
    public void TwoEntriesOfKind9_AreRefusedByTheHeaderReader_SoThereIsNeverMoreThanOneToChoose()
    {
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(Text), psi: true, rmq: true);
        SesaOracle oracle = SesaOracle.FromBytes(image);
        int entry = 128 + (64 * oracle.Get(SesaFormat.KindPsi).Index);
        BinaryPrimitives.WriteInt32LittleEndian(image.AsSpan(entry), SesaFormat.KindRmq);
        SesaTestFile.ResealHeader(image);
        using var dir = new TempDir();
        Assert.That(() => SesaTestFile.OpenImage(dir, image, EsaValidationLevel.Header), Throws.TypeOf<InvalidDataException>().With.Message.Contain("twice"));
    }
}
