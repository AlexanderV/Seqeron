using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// ASSEMBLY-SCAFFOLD-001 R16-WP7 (A23-4): <c>abyss_distance_est</c> and <c>abyss_contiguity_stats</c> delegate to
/// <c>SequenceAssembler.EstimateAbyssDistances</c> / <c>CalculateAbyssContiguity</c>. Expected values are the stdout of the real
/// apt abyss 2.3.7 binaries (<c>DistanceEst</c>, <c>abyss-fac</c>) on the same inputs.
/// </summary>
[TestFixture]
public class AbyssToolsTests
{
    private static readonly AbyssHistogramBin[] Hist =
    {
            new(290, 1),
            new(291, 2),
            new(292, 3),
            new(293, 5),
            new(294, 8),
            new(295, 12),
            new(296, 16),
            new(297, 20),
            new(298, 25),
            new(299, 28),
            new(300, 30),
            new(301, 28),
            new(302, 25),
            new(303, 20),
            new(304, 16),
            new(305, 12),
            new(306, 8),
            new(307, 5),
            new(308, 3),
            new(309, 2),
            new(310, 1)
    };

    private static readonly AbyssAlignmentInput[] Reads =
    {
            new(0, 900, 97, 60, "100M", 1, -730),
            new(1, 70, 145, 60, "100M", 0, 730),
            new(0, 910, 97, 60, "100M", 1, -734),
            new(1, 76, 145, 60, "100M", 0, 734),
            new(0, 880, 97, 60, "100M", 1, -740),
            new(1, 40, 145, 60, "100M", 0, 740),
            new(0, 930, 97, 60, "100M", 1, -738),
            new(1, 92, 145, 60, "100M", 0, 738),
            new(0, 890, 97, 60, "100M", 1, -727),
            new(1, 63, 145, 60, "100M", 0, 727),
            new(0, 870, 97, 60, "100M", 1, -738),
            new(1, 32, 145, 60, "100M", 0, 738)
    };

    [Test]
    public void AbyssDistanceEst_Binding_MatchesRealDistanceEst_Mle()
    {
        // real: DistanceEst -k 21 -s 100 -n 3 ex.hist ex.sam  ->  "0 1+,35,6,1.5 ;\n1 ; 0+,35,6,1.5\n"
        var r = AlignmentTools.AbyssDistanceEst(new[] { 1000, 1000 }, Hist, Reads, 21, 100, 3);
        Assert.That(r.Dist, Is.EqualTo("0 1+,35,6,1.5 ;\n1 ; 0+,35,6,1.5\n"));
        Assert.That(r.Records, Has.Length.EqualTo(2));
        Assert.That(r.Records[0].ForwardStrand[0], Is.EqualTo(new AbyssDistanceEdgeDto(1, false, 35, 6, r.Records[0].ForwardStrand[0].StdDev)));
        Assert.That(r.Records[0].ForwardStrand[0].StdDev, Is.EqualTo(1.5).Within(0.05));
    }

    [Test]
    public void AbyssDistanceEst_Median_MatchesRealDistanceEst()
    {
        // real: DistanceEst ... --median  ->  "0 1+,38,5,1.7 ;\n1 ; 0+,38,5,1.7\n"
        var r = AlignmentTools.AbyssDistanceEst(new[] { 1000, 1000 }, Hist, Reads, 21, 100, 3, method: "median");
        Assert.That(r.Dist, Is.EqualTo("0 1+,38,5,1.7 ;\n1 ; 0+,38,5,1.7\n"));
    }

    [Test]
    public void AbyssDistanceEst_ContigNames_AreUsedInTheDistText()
    {
        var r = AlignmentTools.AbyssDistanceEst(new[] { 1000, 1000 }, Hist, Reads, 21, 100, 3, contigNames: new[] { "ctgA", "ctgB" });
        Assert.That(r.Dist, Is.EqualTo("ctgA ctgB+,35,6,1.5 ;\nctgB ; ctgA+,35,6,1.5\n"));
    }

    [Test]
    public void AbyssDistanceEst_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssDistanceEst(null!, Hist, Reads, 21, 100, 3));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssDistanceEst(new[] { 1000, 1000 }, null!, Reads, 21, 100, 3));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssDistanceEst(new[] { 1000, 1000 }, Hist, Reads, 21, 100, 3, method: "median2"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssDistanceEst(new[] { 1000, 1000 }, Hist, Reads, 21, 100, 3, orientation: "xx"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AbyssDistanceEst(new[] { 1000, 1000 }, Hist, Reads, 0, 100, 3));
    }

    [Test]
    public void AbyssContiguityStats_Binding_MatchesRealAbyssFac()
    {
        // real: abyss-fac -s 1 on contigs of 10, 5 and 5 bases -> "3 3 3 5 5 5 10 7 10 20"
        var r = AlignmentTools.AbyssContiguityStats(new[] { new string('A', 10), new string('C', 5), new string('G', 5) }, minLength: 1);
        Assert.Multiple(() =>
        {
            Assert.That((r.Count, r.CountAtLeastMin, r.L50, r.Min, r.N75, r.N50, r.N25, r.ESize, r.Max, r.Sum), Is.EqualTo((3, 3, 3, 5, 5, 5, 10, 7, 10, 20L)));
            Assert.That(r.LG50, Is.Null);
            Assert.That(r.Text, Does.EndWith("3\t3\t3\t5\t5\t5\t10\t7\t10\t20\t-\n"));
        });
    }

    [Test]
    public void AbyssContiguityStats_GenomeSizeChastityAndMasking()
    {
        var seqs = new[] { "ACGTACGTAC", "ACGT", "nnACGTnn" };
        var r = AlignmentTools.AbyssContiguityStats(seqs, minLength: 1, genomeSize: 20, trimMasked: true, comments: new string?[] { null, "1:Y:0", null });
        Assert.That(r.Count, Is.EqualTo(2), "the 1:Y record is dropped");
        Assert.That(r.Sum, Is.EqualTo(14));
        Assert.That(r.NG50, Is.Not.Null);
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssContiguityStats(seqs, comments: new string?[] { null }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssContiguityStats(null!));
    }

    [Test]
    public void ScaffoldContigs_AbyssKmer_SpellsTheNegativeGapLikeMergeContigs()
    {
        // contigs overlap by 5 bases; path "A 15N B" with k = 21 (m = gap + k - 1 = 15): the 15 bases of B that overlapped the ambiguous node come out lower case.
        string genome = "ACGTTGCAAGCTTAGGCATCGATTCGGATCCATGCAATGGCTAGCTTACGGATCAAGCTTGCCGATAC";
        string a = genome[..40], b = genome[35..];
        var link = new ContigLinkInput(0, 1, -5);
        var r = AlignmentTools.ScaffoldContigs(new[] { a, b }, new[] { link }, "N", 1, abyssKmer: 21);
        Assert.That(r.Scaffolds, Has.Length.EqualTo(1));
        Assert.That(r.Scaffolds[0].ToUpperInvariant(), Is.EqualTo(genome));
        Assert.That(r.Scaffolds[0][35..40], Is.EqualTo(genome[35..40]));
        Assert.That(r.Scaffolds[0][40..55], Is.EqualTo(genome[40..55].ToLowerInvariant()));
        Assert.That(r.Scaffolds[0][55..], Is.EqualTo(genome[55..]));
    }

    [Test]
    public void ScaffoldContigs_SspaceMinOverlap_MergesOnTheFoundOverlap_AndRejectsBothRules()
    {
        string genome = "ACGTTGCAAGCTTAGGCATCGATTCGGATCCATGCAATGGCTAGCTTACGGATCAAGCTTGCCGATAC";
        string a = genome[..40], b = genome[20..];                    // 20 bases overlap, the estimate (-3) is ignored by SSPACE
        var link = new ContigLinkInput(0, 1, -3);
        var r = AlignmentTools.ScaffoldContigs(new[] { a, b }, new[] { link }, "N", 1, sspaceMinOverlap: 15);
        Assert.That(r.Scaffolds[0].ToUpperInvariant(), Is.EqualTo(genome));
        Assert.That(r.Scaffolds[0][20..40], Is.EqualTo(genome[20..40].ToLowerInvariant()));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ScaffoldContigs(new[] { a, b }, new[] { link }, "N", 1, abyssKmer: 21, sspaceMinOverlap: 15));
    }

    [Test]
    public void BuildScaffoldLinksFromPairs_Placement_Bowtie1Exact_MatchesSspaceCounting_AndRejectsUnknownModels()
    {
        var rng = new Random(77);
        string g = new(Enumerable.Range(0, 1500).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string Rc(string x) => new(x.Reverse().Select(c => "TGCA"["ACGT".IndexOf(c)]).ToArray());
        var contigs = new[] { g[..600], g[700..] };
        var pairs = Enumerable.Range(0, 21).Select(i => { string f = g.Substring(400 + 5 * i, 400); return new ReadPairDto(f[..100], Rc(f)[..100]); }).ToArray();
        // SSPACE: insert 400, error 0.25 -> every pair spans the 100-base gap: link weight 21, gap = 400 - ((600 - start1) + (start2')) averaged
        var r = AlignmentTools.BuildScaffoldLinksFromPairs(contigs, pairs, 400, 0, 5, 0.7, "FR", 0, 0.25, placement: "bowtie1-exact");
        Assert.That(r.Links, Has.Length.EqualTo(1));
        Assert.That((r.Links[0].Contig1, r.Links[0].Contig2, r.Links[0].Weight), Is.EqualTo((0, 1, 21)));
        Assert.That(r.Links[0].GapSize, Is.InRange(95, 105));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BuildScaffoldLinksFromPairs(contigs, pairs, 400, 0, 5, 0.7, "FR", 0, 0.25, placement: "bowtie9"));
    }
}
