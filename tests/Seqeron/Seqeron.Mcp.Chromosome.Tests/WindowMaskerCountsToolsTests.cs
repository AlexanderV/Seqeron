using System.Security.Cryptography;
using System.Text;
using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R4-WP4 (A21-2 remainder, A21-31): <c>windowmasker_counts</c> (windowmasker -mk_counts), <c>convert_windowmasker_counts</c>
/// (-convert) and the <c>countsText</c> / <c>countsBase64</c> source of <c>find_repetitive_regions</c> (-ustat). The expected
/// values are the output of the installed BLAST+ 2.12.0 windowmasker (hand case AACGTTAACGTTGGCC, -unit 3: units AAC and
/// ACG counted 4 times, t_low = t_extend = t_threshold = t_high = 4; the full ascii file has sha-256 ca0033d0...51b15).
/// </summary>
[TestFixture]
public class WindowMaskerCountsToolsTests
{
    private static readonly List<NamedSequence> Tiny = [new("a", "AACGTTAACGTTGGCC")];

    private static string Sha(string s) => Convert.ToHexString(SHA256.HashData(Encoding.ASCII.GetBytes(s))).ToLowerInvariant();

    [Test]
    public void WindowMaskerCounts_Ascii_IsWindowMaskerFile()
    {
        var r = ChromosomeTools.WindowMaskerCounts(Tiny, unitSize: 3);
        Assert.Multiple(() =>
        {
            Assert.That((r.Format, r.UnitSize, r.TLow, r.TExtend, r.TThreshold, r.THigh, r.UnitCount), Is.EqualTo(("ascii", 3, 4, 4, 4, 4, 2)));
            Assert.That(Sha(r.Text!), Is.EqualTo("ca0033d081ea9fa09c0e6af23ed200bb8010fc19b99c4c9f90e56e9722151b15"));
            Assert.That(r.Base64, Is.Null);
        });
    }

    [Test]
    public void WindowMaskerCounts_BinaryFormats_AreBase64_AndConvertRoundTrips()
    {
        var bin = ChromosomeTools.WindowMaskerCounts(Tiny, unitSize: 3, format: "obinary");
        Assert.That(bin.Text, Is.Null);
        var back = ChromosomeTools.ConvertWindowMaskerCounts(countsBase64: bin.Base64, format: "ascii");
        var ascii = ChromosomeTools.WindowMaskerCounts(Tiny, unitSize: 3).Text!;
        // the converter writes no statistics comments; the units, header and parameters are the same
        Assert.That(back.Text, Does.StartWith(ascii[..ascii.IndexOf("\n\n", StringComparison.Ordinal)]));
        Assert.That(back.Text, Does.Contain(">t_threshold 4"));
        var oascii = ChromosomeTools.ConvertWindowMaskerCounts(countsText: ascii, format: "oascii", smemMb: 512);
        Assert.That(oascii.Text, Does.StartWith("##windowmasker-statistics-format-version:oascii 1.0.0"));
    }

    [Test]
    public void WindowMaskerCounts_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.WindowMaskerCounts(null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.WindowMaskerCounts(Tiny, unitSize: 3, format: "zip"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.WindowMaskerCounts(Tiny, unitSize: 17));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.WindowMaskerCounts(Tiny, unitSize: 3, smemMb: 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ConvertWindowMaskerCounts());
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ConvertWindowMaskerCounts(countsText: "x", countsBase64: "eA=="));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ConvertWindowMaskerCounts(countsText: "garbage"));
    }

    [Test]
    public void FindRepetitiveRegions_CountsText_MasksWithTheGenomeTable()
    {
        var rnd = new Random(5);
        string Rand(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rnd.Next(4)]).ToArray());
        string family = Rand(150);
        var genome = new List<NamedSequence> { new("g", Rand(600) + family + Rand(600) + family + Rand(600) + family + Rand(600) + family + Rand(300)) };
        var counts = ChromosomeTools.WindowMaskerCounts(genome, unitSize: 8);
        var query = new List<NamedSequence> { new("q", Rand(300) + family + Rand(300)) };
        var viaTable = ChromosomeTools.FindRepetitiveRegions(query, countsText: counts.Text);
        var viaBase64 = ChromosomeTools.FindRepetitiveRegions(query,
            countsBase64: ChromosomeTools.WindowMaskerCounts(genome, unitSize: 8, format: "obinary").Base64);
        Assert.Multiple(() =>
        {
            Assert.That(viaTable.Items, Is.Not.Empty);
            Assert.That(viaBase64.Items, Is.EqualTo(viaTable.Items));
            Assert.Throws<ArgumentException>(() => ChromosomeTools.FindRepetitiveRegions(query, countsText: counts.Text, countsBase64: "eA=="));
            Assert.Throws<ArgumentException>(() => ChromosomeTools.FindRepetitiveRegions(query, countsText: counts.Text, thresholdPercentile: 99));
        });
    }
}
