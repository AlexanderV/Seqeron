using System.Buffers.Binary;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// The values of the RMQ section at the Structure level (work package S2.5c; the open item of S2.5b, "RMQ level values are not checked by the Structure level", and the nine sealed damages of level values of the corpus of S2.5 that
/// changed an answer and raised no exception). The entry of the section is checked at the Sections level (S2.5b); the values are the block minima of the LCP array, which the Structure level has just verified against the text, so the
/// level recomputes them (one pass over the LCP array and over the section) and refuses a container whose level is not what its definition says. A damage that is sealed (the checksum of the section and of the header recomputed) is invisible
/// to the Sections level, as every sealed damage of a section's values is, so that level is not asserted to refuse it.
/// </summary>
[TestFixture]
public class SesaRmqValuesTests
{
    private const string Text = "mississippimississippiabracadabra";

    private static IEnumerable<uint> Alternatives(uint truth)
    {
        yield return truth + 1;
        if (truth > 0) yield return truth - 1;
        if (truth > 1) yield return 0;
        yield return 0x7FFF_FFFF;
    }

    [Test]
    public void EveryEntryOfEveryLevel_Damaged_AndSealed_IsRefusedAtTheStructureLevel([Values(2, 4, 32)] int fanout, [Values(EsaAccessMode.Checked, EsaAccessMode.Trusted)] EsaAccessMode access)
    {
        byte[] good = SesaTestFile.Image(LcpChildCase.Of(Text), psi: true, rmq: true, fanout: fanout);
        OracleSection rmq = SesaTestFile.Section(good, SesaFormat.KindRmq);
        int entries = (int)(rmq.Length / 4);
        Assert.That(entries, Is.GreaterThan(0));
        using var dir = new TempDir();
        using (SesaTestFile.OpenImage(dir, good, EsaValidationLevel.Structure, access, sha: true, name: "good.sesa")) { }
        int refused = 0;
        for (int e = 0; e < entries; e++)
        {
            uint truth = BinaryPrimitives.ReadUInt32LittleEndian(good.AsSpan((int)rmq.Offset + (4 * e)));
            foreach (uint alt in Alternatives(truth))
            {
                byte[] image = (byte[])good.Clone();
                BinaryPrimitives.WriteUInt32LittleEndian(image.AsSpan((int)rmq.Offset + (4 * e)), alt);
                SesaTestFile.Reseal(image);
                using (SesaTestFile.OpenImage(dir, image, EsaValidationLevel.Sections, access, name: "sections.sesa")) { } // the values are not what the Sections level looks at
                Assert.That(() => SesaTestFile.OpenImage(dir, image, EsaValidationLevel.Structure, access, sha: true, name: "structure.sesa"), Throws.TypeOf<InvalidDataException>().With.Message.Contain("RMQ"),
                    $"fanout {fanout}: entry {e} of {entries} is {alt} instead of {truth}");
                refused++;
            }
        }
        Assert.That(refused, Is.GreaterThanOrEqualTo(entries * 2));
    }

    [Test]
    public void AContainerWithoutTheSection_AndOneWhoseSectionIsRight_AreAcceptedAtTheStructureLevel([Values(false, true)] bool rmq, [Values(2, 32)] int fanout)
    {
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(Text), psi: true, rmq: rmq, fanout: fanout);
        using var dir = new TempDir();
        using EsaSuffixTree tree = SesaTestFile.OpenImage(dir, image, EsaValidationLevel.Structure, EsaAccessMode.Checked, sha: true);
        Assert.That(tree.Contains("ssipp"), Is.True);
    }

    [Test]
    public void TheBuilderWithTheOption_WritesALevelThatTheStructureLevelAccepts_AlsoForALongRepeat()
    {
        // an LCP array of 8 bits with escapes: the levels of its blocks come from the overflow list (the writer) and from the verified LCP (the verifier)
        string unit = StringFamilies.RandomDna(300, 77);
        var sb = new System.Text.StringBuilder();
        for (int copy = 0; copy < 60; copy++)
        {
            sb.Append(StringFamilies.RandomDna(400, 2_000 + (ulong)copy));
            sb.Append(unit);
        }
        using var dir = new TempDir();
        string input = SesaRun.WriteInput(dir, sb.ToString());
        string outDir = dir.Sub("out");
        Directory.CreateDirectory(outDir);
        string target = Path.Combine(outDir, "t.sesa");
        _ = SesaBuilder.Build(input, target, new SesaBuildOptions { Threads = 2, Fsync = false, MeasureRss = false, IncludeRmq = true, IncludePsi = true });
        using EsaSuffixTree tree = SesaTestFile.Open(target, EsaValidationLevel.Structure, EsaAccessMode.Checked, sha: true);
        Assert.That(tree.Contains(unit[10..90]), Is.True);
    }
}
