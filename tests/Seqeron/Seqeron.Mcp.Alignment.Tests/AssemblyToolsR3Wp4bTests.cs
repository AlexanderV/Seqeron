using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R3-WP4b (A20-19): MCP tools for library APIs that had none (<c>align_read</c>, <c>place_read_pairs</c>, <c>clean_string_graph</c>,
/// <c>transitive_reduce_string_graph</c>, <c>gap_observation_std_dev</c>, <c>bowtie_min_score</c>), the <c>maxContigs</c> option of
/// <c>estimate_insert_size</c> and the <c>assemble_de_bruijn</c> signature without the meaningless overlap parameters.
/// </summary>
[TestFixture]
public class AssemblyToolsR3Wp4bTests
{
    // seeded random 120-mer (python random.seed(7)); read = ref[30..60)
    private const string Ref = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGAC";
    private const string Read = "GCACGAAACTTGTTGGCCCAGTGTGAATCG";
    private const string ReadRc = "CGATTCACACTGGGCCAACAAGTTTCGTGC";
    private const string ReadMm = "GCACGAAACTTGTTGACCCAGTGTGAATCG";

    [TestCase(50, null, -30)]      // (long)(-0.6 + -0.6 * 50) = -30
    [TestCase(30, null, -18)]
    [TestCase(100, null, -60)]
    [TestCase(100, "G,20,8", 56)]  // (long)(20 + 8 ln 100)
    [TestCase(100, "S,0,-2", -20)] // (long)(0 - 2 sqrt 100)
    [TestCase(100, "C,-5,0", -5)]
    public void BowtieMinScore_MatchesTheScoreMinFunction(int readLength, string? scoreMin, int expected) =>
        Assert.That(AlignmentTools.BowtieMinScore(readLength, scoreMin).MinScore, Is.EqualTo(expected));

    [Test]
    public void BowtieMinScore_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.BowtieMinScore(-1));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BowtieMinScore(10, "X,1,1"));
    }

    [Test]
    public void AlignRead_ExactForwardRead_IsPlacedWithPerfectScore()
    {
        var r = AlignmentTools.AlignRead(Ref, Read);
        Assert.Multiple(() =>
        {
            Assert.That(r.Aligned, Is.True);
            Assert.That((r.Position, r.ReferenceEnd, r.Reverse, r.Cigar, r.Score, r.Matches), Is.EqualTo((30, 60, false, "30M", 0, 30)));
            Assert.That(r.SecondBestScore, Is.Null);
            Assert.That(r.Mapq, Is.EqualTo(42));
        });
    }

    [Test]
    public void AlignRead_ReverseComplementRead_IsPlacedOnTheReverseStrand_AndNorcDisablesIt()
    {
        var r = AlignmentTools.AlignRead(Ref, ReadRc);
        Assert.That((r.Aligned, r.Position, r.Reverse, r.Cigar, r.Score), Is.EqualTo((true, 30, true, "30M", 0)));
        Assert.That(AlignmentTools.AlignRead(Ref, ReadRc, includeReverseComplement: false).Aligned, Is.False);
    }

    [Test]
    public void AlignRead_OneMismatch_CostsTheMaximumMismatchPenaltyAndTheMapqTier()
    {
        // no qualities: Phred 40 -> --mp 6; minimum score (long)(-0.6 - 0.6 * 30) = -18; unique, bestOver = 12 >= 0.6 * 18 -> MAPQ 24 (unique.h)
        var r = AlignmentTools.AlignRead(Ref, ReadMm);
        Assert.That((r.Position, r.Cigar, r.Score, r.Matches, r.Mapq), Is.EqualTo((30, "30M", -6, 29, 24)));
    }

    [Test]
    public void AlignRead_UnalignableRead_ReportsNotAligned_AndNullsThrow()
    {
        Assert.That(AlignmentTools.AlignRead(Ref, new string('T', 30)).Aligned, Is.False);
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignRead(null!, Read));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignRead(Ref, Read, placementMode: "ungapped"));
    }

    [Test]
    public void PlaceReadPairs_PlacesBothMatesAndDropsUnplacedPairs()
    {
        var pairs = new[] { new ReadPairDto(Read, "CCATCGTTTTAGAGCCCTATCCCGGATTGCA"), new ReadPairDto(Read, ReadRc.Substring(0, 5)) };
        var mate2 = ReadRc;   // second mate placed on the reverse strand
        var r = AlignmentTools.PlaceReadPairs(new[] { Ref }, new[] { new ReadPairDto(Read, mate2), pairs[0] });
        Assert.That(r.Placements, Has.Length.EqualTo(1));
        var p = r.Placements[0];
        Assert.That((p.Contig1, p.Start1, p.Length1, p.Reverse1, p.Contig2, p.Start2, p.Length2, p.Reverse2),
            Is.EqualTo((0, 30, 30, false, 0, 30, 30, true)));
        Assert.That(p.Read1, Is.EqualTo(Read));
        Assert.That(p.Read2, Is.EqualTo(Read), "mate bases are reported on the contig's forward strand");
    }

    [Test]
    public void PlaceReadPairs_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.PlaceReadPairs(null!, Array.Empty<ReadPairDto>()));
        Assert.Throws<ArgumentException>(() => AlignmentTools.PlaceReadPairs(new[] { Ref }, null!));
    }

    [Test]
    public void TransitiveReduceStringGraph_RemovesTheEdgeSpannedByAPath()
    {
        // Myers 2005 Algorithm 1: 0->1 (10), 1->2 (10), 0->2 (20): 10 + 10 <= 20 + fuzz, so 0->2 is transitive.
        var edges = new[] { new StringGraphEdgeDto(0, 1, 10, 30), new StringGraphEdgeDto(1, 2, 10, 30), new StringGraphEdgeDto(0, 2, 20, 20) };
        var r = AlignmentTools.TransitiveReduceStringGraph(edges, 3, fuzz: 0);
        Assert.That(r.Edges.Select(e => (e.From, e.To)), Is.EqualTo(new[] { (0, 1), (1, 2) }));
    }

    [Test]
    public void TransitiveReduceStringGraph_DoubleStranded_RemovesTheTwinToo()
    {
        // reads 0,1,2 (nodes 2r / 2r+1); 0->2 transitive via 0->1->2, twin edge 5->0^... = (2^1 -> 0^1) = (5 -> 1)... use explicit twins
        var edges = new[]
        {
            new StringGraphEdgeDto(0, 2, 10, 30), new StringGraphEdgeDto(3, 1, 10, 30),   // read0 -> read1 and its twin
            new StringGraphEdgeDto(2, 4, 10, 30), new StringGraphEdgeDto(5, 3, 10, 30),   // read1 -> read2 and its twin
            new StringGraphEdgeDto(0, 4, 20, 20), new StringGraphEdgeDto(5, 1, 20, 20),   // read0 -> read2 and its twin
        };
        var r = AlignmentTools.TransitiveReduceStringGraph(edges, 6, fuzz: 0, doubleStranded: true);
        Assert.That(r.Edges.Select(e => (e.From, e.To)), Is.EquivalentTo(new[] { (0, 2), (3, 1), (2, 4), (5, 3) }));
    }

    [Test]
    public void TransitiveReduceStringGraph_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.TransitiveReduceStringGraph(null!, 3));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.TransitiveReduceStringGraph(new[] { new StringGraphEdgeDto(0, 7, 1, 1) }, 3));
    }

    [Test]
    public void CleanStringGraph_NoCleaningOptions_KeepsTheLinearChain()
    {
        // three single-strand 10-mers overlapping by 5; tip trimming, bubble removal and the edge cap are off in effect
        var reads = new[] { "ACGTACGGTC", "CGGTCAATTG", "AATTGCCATA" };
        var edges = new[] { new StringGraphEdgeDto(0, 1, 5, 5), new StringGraphEdgeDto(1, 2, 5, 5) };
        var r = AlignmentTools.CleanStringGraph(reads, edges, new[] { 1, 1, 1 }, doubleStranded: false, minTipLength: 0, bubbleRounds: 0);
        Assert.Multiple(() =>
        {
            Assert.That(r.RemovedReads, Is.EqualTo(new[] { false, false, false }));
            Assert.That(r.Edges.Select(e => (e.From, e.To, e.Overhang, e.Overlap)), Is.EqualTo(new[] { (0, 1, 5, 5), (1, 2, 5, 5) }));
            Assert.That((r.SuperRepeatReads, r.TipReads, r.SmallRepeatEdges, r.Bubbles, r.ComplexBubbles, r.BubbleReads), Is.EqualTo((0, 0, 0, 0, 0, 0)));
        });
    }

    [Test]
    public void CleanStringGraph_EdgeCap_MakesTheHubASuperRepeat()
    {
        // SGA createEdgesFromOverlap: an edge is admitted while both reads have at most maxEdges (= 2) edges, so read 0 takes 3 and the 4th
        // overlap is dropped: reads 0 and 4 become super repeats and every edge of a super repeat is deleted.
        var reads = new[] { "ACGTACGGTC", "CGGTCAATTG", "CGGTCAATTA", "CGGTCAATTC", "CGGTCAATTT" };
        var edges = new[] { new StringGraphEdgeDto(0, 1, 5, 5), new StringGraphEdgeDto(0, 2, 5, 5), new StringGraphEdgeDto(0, 3, 5, 5), new StringGraphEdgeDto(0, 4, 5, 5) };
        var r = AlignmentTools.CleanStringGraph(reads, edges, new[] { 1, 1, 1, 1, 1 }, doubleStranded: false, minTipLength: 0, bubbleRounds: 0, maxEdges: 2);
        Assert.That(r.SuperRepeatReads, Is.EqualTo(2));   // read 0 and read 4
        Assert.That(r.Edges, Is.Empty);                    // every edge of a super repeat is deleted
    }

    [Test]
    public void CleanStringGraph_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.CleanStringGraph(null!, Array.Empty<StringGraphEdgeDto>(), new[] { 1 }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.CleanStringGraph(new[] { "A" }, null!, new[] { 1 }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.CleanStringGraph(new[] { "A" }, Array.Empty<StringGraphEdgeDto>(), null!));
        Assert.Throws<ArgumentException>(() => AlignmentTools.CleanStringGraph(new[] { "A" }, Array.Empty<StringGraphEdgeDto>(), new[] { 1 }, doubleStranded: true));
    }

    [Test]
    public void GapObservationStdDev_LongContigs_MatchesTheBesstOracle()
    {
        // scipy quad of the three pieces and the literal BESST stddev_given_d transcription: 97.987031748 (sd of the untruncated N would be 100)
        var r = AlignmentTools.GapObservationStdDev(1000, 100, 100, 100_000, 100_000, 300);
        Assert.That(r.StdDev, Is.EqualTo(97.98703174800137).Within(1e-7));
    }

    [Test]
    public void GapObservationStdDev_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.GapObservationStdDev(0, 100, 100, 1000, 1000, 0));
        Assert.Throws<ArgumentException>(() => AlignmentTools.GapObservationStdDev(1000, 100, 100, 50, 1000, 0));
    }

    [Test]
    public void EstimateInsertSize_MaxContigs_LimitsTheContigsUsedForTheBiasWeights()
    {
        // Oracle besst_estimators_oracle.py (getdistr transcription, the [:1000] slice parameterised): 150 inserts 300..449,
        // contigs 100000, 100000, 50000. maxContigs 1000 (BESST) mean 374.5226002994449, sd 43.300306747845006;
        // maxContigs 1 (only the longest contig) mean 374.51881946018347, sd 43.30030710970153; median 376, mode 396 in both.
        var ins = Enumerable.Range(0, 150).Select(i => 300 + i).ToArray();
        var contigs = new[] { 100000, 100000, 50000 };
        var def = AlignmentTools.EstimateInsertSize(ins, contigs, 30);
        var one = AlignmentTools.EstimateInsertSize(ins, contigs, 30, maxContigs: 1);
        Assert.Multiple(() =>
        {
            Assert.That(def.Mean, Is.EqualTo(374.5226002994449).Within(1e-7));
            Assert.That(def.StdDev, Is.EqualTo(43.300306747845006).Within(1e-7));
            Assert.That(one.Mean, Is.EqualTo(374.51881946018347).Within(1e-7));
            Assert.That(one.StdDev, Is.EqualTo(43.30030710970153).Within(1e-7));
            Assert.That((def.Median, def.Mode, one.Median, one.Mode), Is.EqualTo((376, 396, 376, 396)));
        });
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.EstimateInsertSize(ins, contigs, 30, maxContigs: 0));
    }

    [Test]
    public void AssembleDeBruijn_HasNoOverlapParameters()
    {
        var parameters = typeof(AlignmentTools).GetMethod(nameof(AlignmentTools.AssembleDeBruijn))!.GetParameters().Select(p => p.Name).ToArray();
        Assert.That(parameters, Does.Not.Contain("minOverlap"));
        Assert.That(parameters, Does.Not.Contain("minIdentity"));
        Assert.That(parameters, Does.Contain("kmerSize"));
    }
}
