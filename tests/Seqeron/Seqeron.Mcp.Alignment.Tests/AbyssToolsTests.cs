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

    [Test]
    public void AbyssFixMate_Binding_MatchesRealAbyssFixmate()
    {
        // real abyss-fixmate -h h -s same in.sam: histogram "347 1", same file = the proper pair with the 3S47M reverse read
        var r = AlignmentTools.AbyssFixMate(new[]
        {
            "@SQ\tSN:c1\tLN:1000", "@SQ\tSN:c2\tLN:900",
            "q1/1\t0\tc1\t100\t30\t50M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tNM:i:0", "q1/2\t16\tc1\t400\t40\t3S47M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
            "q2/1\t0\tc1\t100\t30\t50M\t*\t0\t0\tAC\tII", "q2/2\t16\tc2\t300\t20\t50M\t*\t0\t0\tAC\tII",
            "q3/1\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII", "q3/2\t0\tc2\t10\t20\t50M\t*\t0\t0\tAC\tII",
        });
        Assert.That(r.HistogramText, Is.EqualTo("347\t1\n"));
        Assert.That(r.Output, Is.EqualTo(new[] { "@SQ\tSN:c1\tLN:1000", "@SQ\tSN:c2\tLN:900", "*\t97\tc1\t100\t20\t50M\tc2\t300\t250\t*\t*", "*\t145\tc2\t300\t20\t50M\tc1\t100\t-250\t*\t*" }));
        Assert.That(r.Same, Is.EqualTo(new[] { "@SQ\tSN:c1\tLN:1000", "@SQ\tSN:c2\tLN:900", "*\t99\tc1\t100\t30\t50M\t=\t400\t347\t*\t*", "*\t147\tc1\t400\t40\t3S47M\t=\t100\t-347\t*\t*" }));
        Assert.That((r.Stats.Singleton, r.Stats.Fr, r.Stats.Different, r.Stats.Total), Is.EqualTo((1, 1, 1, 3)));
        Assert.That(r.Error, Is.Null);
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssFixMate(null!));
    }

    [Test]
    public void SspaceScaffold_Binding_ExtendsAndScaffoldsLikeRunSspace_AndRejectsBadInput()
    {
        var rng = new Random(5);
        string g = new(Enumerable.Range(0, 1800).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string Rc(string x) => new(x.Reverse().Select(c => "TGCA"["ACGT".IndexOf(c)]).ToArray());
        var contigs = new[] { g[..600], g[640..1300] };
        var pairs = Enumerable.Range(0, 160).Select(i => { string f = g.Substring(rng.Next(0, 1400), 300); return new ReadPairDto(f[..80], Rc(f)[..80]); }).ToArray();
        var lib = new SspaceLibraryDto("lib1", pairs, 300, 0.25);
        var r = AlignmentTools.SspaceScaffold(contigs, new[] { lib }, extend: true, extensionMinOverlap: 20, extensionMinReads: 3, minLinks: 2);
        Assert.That(r.ExtendedContigs, Has.Length.EqualTo(2));
        Assert.That(r.ExtendedContigs![0].Extended, Is.True);
        Assert.That(r.ExtendedContigs[0].Header, Does.StartWith("extcontig1|size"));
        Assert.That(r.Libraries, Has.Length.EqualTo(1));
        Assert.That(r.Libraries[0].Library, Is.EqualTo("lib1"));
        var direct = Seqeron.Genomics.Alignment.SequenceAssembler.RunSspace(contigs, new[] { new Seqeron.Genomics.Alignment.SspaceLibrary("lib1", pairs.Select(p => (p.Read1, p.Read2)).ToList(), 300, 0.25) },
            new Seqeron.Genomics.Alignment.SspaceOptions(true, new Seqeron.Genomics.Alignment.SspaceExtensionOptions(20, 3), 0, 0, 2));
        Assert.That(r.Scaffolds, Is.EqualTo(direct.Scaffolds));
        Assert.Throws<ArgumentException>(() => AlignmentTools.SspaceScaffold(contigs, new[] { new SspaceLibraryDto("l", pairs, 300, 0.25, "XX") }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.SspaceScaffold(null!, new[] { lib }));
    }

    [Test]
    public void BuildScaffoldLinksFromPairs_PlacementSspace_UsesTheEdgeMappingAndMismatches()
    {
        var rng = new Random(78);
        string g = new(Enumerable.Range(0, 1500).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string Rc(string x) => new(x.Reverse().Select(c => "TGCA"["ACGT".IndexOf(c)]).ToArray());
        var contigs = new[] { g[..600], g[700..] };
        var pairs = Enumerable.Range(0, 21).Select(i => { string f = g.Substring(400 + 5 * i, 400); string a = f[..100]; return new ReadPairDto(i % 3 == 0 ? a[..50] + (a[50] == 'A' ? 'C' : 'A') + a[51..] : a, Rc(f)[..100]); }).ToArray();
        var exact = AlignmentTools.BuildScaffoldLinksFromPairs(contigs, pairs, 400, 0, 5, 0.7, "FR", 0, 0.25, placement: "sspace");
        var mm1 = AlignmentTools.BuildScaffoldLinksFromPairs(contigs, pairs, 400, 0, 5, 0.7, "FR", 0, 0.25, placement: "sspace", maxMismatches: 1);
        Assert.That(exact.Links.Single().Weight, Is.EqualTo(14));   // the 7 pairs with a mismatching mate 1 do not map with -v 0
        Assert.That(mm1.Links.Single().Weight, Is.EqualTo(21));
    }
}
