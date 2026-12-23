using Seqeron.Genomics.Alignment;
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R25c (F2370-F2389): <c>bwa_mem</c> delegates to <see cref="BwaMemIndex"/> (compared with the real <c>bwa mem</c> 0.7.17 in the Genomics tests).</summary>
[TestFixture]
public class BwaMemToolTests
{
    private static readonly string Genome = MakeGenome(3000, 11);

    private static string MakeGenome(int n, int seed)
    {
        var random = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[random.Next(4)]).ToArray());
    }

    private static string ReverseComplement(string s) => new(s.Reverse().Select(c => "TGCA"["ACGT".IndexOf(c)]).ToArray());

    [Test]
    public void SingleEnd_ReturnsTheLibraryRecords()
    {
        string read = string.Concat(Genome.AsSpan(100, 40), Genome.AsSpan(141, 40));   // 1-base deletion
        var result = AlignmentTools.BwaMem(new[] { "g" }, new[] { Genome }, new[] { read });
        var expected = new BwaMemIndex(new[] { "g" }, new[] { Genome }).AlignSingleEnd(new[] { new BwaMemRead("read1", read) })[0];

        Assert.Multiple(() =>
        {
            Assert.That(result.Header, Is.EqualTo(new[] { "@SQ\tSN:g\tLN:3000" }));
            Assert.That(result.InsertSizes, Is.Null);
            Assert.That(result.Records.Select(r => r.Sam), Is.EqualTo(expected.Select(r => r.ToSamLine())));
            Assert.That((result.Records[0].Position, result.Records[0].Cigar, result.Records[0].EditDistance), Is.EqualTo((101L, "40M1D40M", 1)));
        });
    }

    [Test]
    public void PairedEnd_FlagsMatesAndInsertSizes()
    {
        var first = new List<string>();
        var second = new List<string>();
        for (int i = 0; i < 20; i++)
        {
            string fragment = Genome.Substring(50 + i * 100, 300);
            first.Add(fragment[..80]);
            second.Add(ReverseComplement(fragment[^80..]));
        }

        var result = AlignmentTools.BwaMem(new[] { "g" }, new[] { Genome }, first.ToArray(), second.ToArray(), matchScore: 2, readGroupLine: "@RG\\tID:x");

        Assert.Multiple(() =>
        {
            Assert.That(result.Records.Select(r => r.Flag).Distinct(), Is.EquivalentTo(new[] { 99, 147 }));
            Assert.That((result.Records[0].Mate, result.Records[0].TemplateLength, result.Records[0].AlignmentScore), Is.EqualTo((1, 300L, 160)));
            Assert.That(result.InsertSizes!.Single(s => !s.Failed).Mean, Is.EqualTo(299.0));   // mem_infer_dir: distance between the two 5' ends = fragment - 1
            Assert.That(result.Records[0].Sam, Does.Contain("\tRG:Z:x"));
        });
    }

    [Test]
    public void InvalidInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AlignmentTools.BwaMem(new[] { "g" }, new[] { Genome }, new[] { "ACGT" }, new[] { "ACGT", "ACGT" }));
            Assert.Throws<ArgumentException>(() => AlignmentTools.BwaMem(new[] { "g" }, new[] { Genome }, new[] { "" }));
            Assert.Throws<ArgumentException>(() => AlignmentTools.BwaMem(new[] { "g" }, new[] { Genome }, new[] { "ACGT" }, readType: "illumina"));
        });
    }
}
