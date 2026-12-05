using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R4-WP11a (A21-38): the Quake <c>--int</c> / <c>--gc</c> options of <c>error_correct_reads_quake</c>, <c>count_qmers</c> and
/// <c>estimate_quake_cutoff</c> delegate to the library (oracle tools/review/oracles/B10/quake_gc_int_oracle.py).
/// </summary>
[TestFixture]
public class QuakeGcIntToolsTests
{
    private static (string[] reads, string[] quals) Reads()
    {
        const string genome = "GATTACCAGTCAGGCTAATCGGATCCGTAATGCCTAGGATCCAGTTGACCATGGCATTCGAGCTA";
        var reads = new List<string>();
        for (int c = 0; c < 12; c++)
            for (int st = 0; st + 40 <= genome.Length; st += 5)
                reads.Add(genome.Substring(st, 40));
        char[] bad = genome.Substring(10, 40).ToCharArray();
        bad[18] = bad[18] == 'A' ? 'C' : 'A';
        reads.Add(new string(bad));
        return (reads.ToArray(), reads.Select(r => new string('D', r.Length)).ToArray());
    }

    [Test]
    public void CountQmers_IntegerCounts_DelegatesToCountKmersQuake()
    {
        var r = AlignmentTools.CountQmers(["ACGTACGT"], ["!!!!!!!!"], 3, integerCounts: true);
        var lib = SequenceAssembler.CountKmersQuake(["ACGTACGT"], 3);
        Assert.That(r.Items.Select(i => (i.Kmer, (long)i.Count)), Is.EqualTo(lib.OrderBy(kv => kv.Key, StringComparer.Ordinal).Select(kv => (kv.Key, kv.Value))));
        Assert.That(r.Items.Single(i => i.Kmer == "ACG").Count, Is.EqualTo(4.0), "qualities are ignored");
    }

    [Test]
    public void ErrorCorrectReadsQuake_AtCutoffsAndIntegerCounts_DelegateToCore()
    {
        var (reads, quals) = Reads();
        var perAt = AlignmentTools.ErrorCorrectReadsQuake(reads, quals, 8, learnErrorModel: false, atCutoffs: Enumerable.Repeat(3.0, 9).ToArray());
        var scalar = AlignmentTools.ErrorCorrectReadsQuake(reads, quals, 8, cutoff: 3, learnErrorModel: false);
        Assert.That(perAt.AtCutoffs, Is.EqualTo(Enumerable.Repeat(3.0, 9)));
        Assert.That(perAt.TrustedKmers, Is.EqualTo(scalar.TrustedKmers));
        Assert.That(perAt.Reads.Select(x => x.Sequence), Is.EqualTo(scalar.Reads.Select(x => x.Sequence)));

        var integer = AlignmentTools.ErrorCorrectReadsQuake(reads, quals, 8, cutoff: 3, learnErrorModel: false, integerCounts: true);
        var lib = SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, 8, new SequenceAssembler.QuakeOptions { Cutoff = 3, LearnErrorModel = false, IntegerCounts = true });
        Assert.That(integer.TrustedKmers, Is.EqualTo(lib.TrustedKmers));
        Assert.That(integer.AtCutoffs, Is.Null);
        Assert.Throws<ArgumentException>(() => AlignmentTools.ErrorCorrectReadsQuake(reads, quals, 8, integerCounts: true, atCutoffs: Enumerable.Repeat(3.0, 9).ToArray()));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ErrorCorrectReadsQuake(reads, quals, 8, atCutoffs: [1.0, 2.0]));
    }

    [Test]
    public void EstimateQuakeCutoff_IntegerCounts_MatchesLibrary_AndGcMode_ReturnsAtCutoffs()
    {
        // two-component integer histogram (errors at 1-3, true peak near 30)
        var rng = new Random(3);
        var counts = new List<double>();
        for (int i = 0; i < 4000; i++) counts.Add(Math.Max(1, Math.Ceiling(Math.Pow(rng.NextDouble(), -1 / 2.5))));
        for (int i = 0; i < 4000; i++) counts.Add(Math.Max(1, Math.Round(30 + 5 * (rng.NextDouble() + rng.NextDouble() + rng.NextDouble() - 1.5) * 2)));
        var arr = counts.ToArray();
        var lib = SequenceAssembler.EstimateQuakeCutoffInteger(arr);
        var tool = AlignmentTools.EstimateQuakeCutoff(arr, integerCounts: true);
        Assert.That(tool.Cutoff, Is.EqualTo(lib.Cutoff));
        Assert.That(tool.NegativeLogLikelihood, Is.EqualTo(lib.NegativeLogLikelihood));
        Assert.That(tool.AtCutoffs, Is.Null);

        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateQuakeCutoff(arr, integerCounts: true, kmers: arr.Select(_ => "ACGTACG").ToArray()));
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateQuakeCutoff(arr, kmers: ["ACGTACG"]));
        // an empty AT bin fails like Quake's R run
        Assert.Throws<InvalidOperationException>(() => AlignmentTools.EstimateQuakeCutoff([5, 6, 7], kmers: ["AAAAAAA", "AAAAAAC", "AAAAACC"]));
    }
}
