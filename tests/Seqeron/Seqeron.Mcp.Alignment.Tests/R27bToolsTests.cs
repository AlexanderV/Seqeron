using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R27b (F2550-F2557): the added <c>trim_read_pairs</c> parameters. Values follow cutadapt 5.2 modifiers.py / predicates.py / cli.py.</summary>
[TestFixture]
public class R27bToolsTests
{
    [Test]
    public void TrimReadPairs_NewOptions_ReachThePipeline()
    {
        var reads1 = new SequencingReadDto[]
        {
            new("a 1:N:0 length=8_x", "ACGTACGT", "IIIIIII "),
            new("b 1:Y:0 length=8_x", "ACGTACGT", "IIIIIIII"),
            new("c 1:N:0 length=8_x", "ACGTACGT", "++++++++"),
        };
        var reads2 = new SequencingReadDto[]
        {
            new("a 2:N:0", "ACGTACGT", "IIIIIIII"),
            new("b 2:N:0", "ACGTACGT", "IIIIIIII"),
            new("c 2:N:0", "ACGTACGT", "IIIIIIII"),
        };
        var res = AlignmentTools.TrimReadPairs(reads1, reads2, lengthTag: "length=", stripSuffix: new[] { "_x" }, zeroCap: true, discardCasava: true,
            length2: 3, infoFile: true, infoFilePaired: true, maxLength: "8", report: "minimal");
        // --length-tag runs before --strip-suffix: no word boundary after "8" in "length=8_x", so only "length=" is replaced (real cutadapt 4.4)
        // zero-cap turns ' ' (Phred -1) into '!' (Phred 0): read a then has expected errors 1.0007 / 8 = 0.125
        var filtered = AlignmentTools.TrimReadPairs(reads1, reads2, zeroCap: true, maxAverageErrorRate: 0.05);
        Assert.Multiple(() =>
        {
            Assert.That(res.Reads1.Select(r => r.Name), Is.EqualTo(new[] { "a 1:N:0 length=88", "c 1:N:0 length=88" }));
            Assert.That(res.Reads1[0].Quality, Is.EqualTo("IIIIIII!"));
            Assert.That(res.Reads2![0].Sequence, Is.EqualTo("ACG"));
            Assert.That(res.Counts.CasavaFiltered, Is.EqualTo(1));
            Assert.That(res.PairedInfoText, Does.StartWith("a 2:N:0\t-1\tACG\tIII\n"));
            Assert.That(filtered.Counts.TooHighAverageErrorRate, Is.EqualTo(2));
            Assert.That(filtered.Reads1.Single().Name, Is.EqualTo("b 1:Y:0 length=8_x"));
        });
    }

    [Test]
    public void TrimReadPairs_Crop_IsAccepted()
    {
        var res = AlignmentTools.TrimReadPairs(new SequencingReadDto[] { new("r", "TTTTGATTACATTTT") }, adapters1: new[] { "-a GATTACA" }, action: "crop");
        Assert.That(res.Reads1[0].Sequence, Is.EqualTo("GATTACA"));
    }
}
