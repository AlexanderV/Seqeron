using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

[TestFixture]
public class AssembleStringGraphTests
{
    // R3-WP2 (A20-2): minTipLength defaults to SGA's 300; these toy reads are far below that scale, so the tests select 0 (= off) explicitly.
    // Same genome / read as AssembleOlc A1-1: the string graph joins the opposite-strand read by default.
    [Test]
    public void AssembleStringGraph_DefaultIsDoubleStranded_AndDelegatesToTheCore()
    {
        var reads = new[] { "ATGGCGTGCA", "TCGGAACTTGCA" };
        var both = AlignmentTools.AssembleStringGraph(reads, 4, 1.0, 1, minTipLength: 0, layout: "compact-unitig");
        var single = AlignmentTools.AssembleStringGraph(reads, 4, 1.0, 1, includeReverseComplement: false, minTipLength: 0);
        Assert.Multiple(() =>
        {
            Assert.That(both.Contigs, Is.EqualTo(new[] { "ATGGCGTGCAAGTTCCGA" }));
            Assert.That(both.Unitigs, Is.EqualTo(1));
            Assert.That(both.AssembledReads, Is.EqualTo(2));
            Assert.That(single.Contigs, Has.Length.EqualTo(2));
        });
    }

    [Test]
    public void AssembleStringGraph_ReportsTransitiveReduction()
    {
        // 6 reads of 10 at step 2 from a 20-mer: edges beyond the next read are transitive.
        string g = "ACGTTGCAAGGCTCAGTACC";
        var reads = Enumerable.Range(0, 6).Select(i => g.Substring(i * 2, 10)).ToArray();
        var r = AlignmentTools.AssembleStringGraph(reads, 4, 1.0, 1, includeReverseComplement: false, minTipLength: 0);
        Assert.Multiple(() =>
        {
            Assert.That(r.Contigs, Is.EqualTo(new[] { g }));
            Assert.That(r.EdgesAfterReduction, Is.EqualTo(5));
            Assert.That(r.OverlapEdges, Is.GreaterThan(5));
        });
    }

    [Test]
    public void AssembleStringGraph_ScoringOptionsWithoutIndels_Throw()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleStringGraph(new[] { "ACGT" }, matchScore: 3));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleStringGraph(new[] { "ACGT" }, fuzz: -1));
    }

    [Test]
    public void AssembleStringGraph_NullReads_GivesEmptyResult()
    {
        var r = AlignmentTools.AssembleStringGraph(null!);
        Assert.That(r.Contigs, Is.Empty);
    }

    [Test]
    public void AssembleStringGraph_NewSgaOptions_AreValidated_AndDefaultsKeepTheOutput()
    {
        string g = "ACGTTGCAAGGCTCAGTACC";
        var reads = Enumerable.Range(0, 6).Select(i => g.Substring(i * 2, 10)).ToArray();
        var plain = AlignmentTools.AssembleStringGraph(reads, 4, 1.0, 1, includeReverseComplement: false, minTipLength: 0);
        var explicitDefaults = AlignmentTools.AssembleStringGraph(reads, 4, 1.0, 1, includeReverseComplement: false, minTipLength: 0,
            cumulativeIndelLength: true, maxBubbleWalks: 10, maxBubbleDistance: 5000, smallRepeatResolveLength: 0, maxEdges: 128);
        Assert.Multiple(() =>
        {
            Assert.That(explicitDefaults with { Contigs = plain.Contigs }, Is.EqualTo(plain));
            Assert.That(explicitDefaults.Contigs, Is.EqualTo(plain.Contigs));
            Assert.That(plain.ComplexBubbles, Is.EqualTo(0));
            Assert.That(plain.SmallRepeatEdges, Is.EqualTo(0));
            Assert.That(plain.SuperRepeatReads, Is.EqualTo(0));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleStringGraph(reads, maxEdges: -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleStringGraph(reads, maxBubbleWalks: -1));
        });
    }

    [Test]
    public void AssembleStringGraph_EdgeCapOne_MarksSuperRepeatsAndSplitsTheAssembly()
    {
        string g = "ACGTTGCAAGGCTCAGTACC";
        var reads = Enumerable.Range(0, 6).Select(i => g.Substring(i * 2, 10)).ToArray();
        var capped = AlignmentTools.AssembleStringGraph(reads, 4, 1.0, 1, includeReverseComplement: false, maxEdges: 0);
        Assert.Multiple(() =>
        {
            Assert.That(capped.SuperRepeatReads, Is.GreaterThan(0), "SGA --max-edges: reads above the cap become super repeats");
            Assert.That(capped.Contigs, Is.Not.EqualTo(new[] { g }));
        });
    }

    // R16-WP16 (F1503-F1504): the default layout is the real SGA pipeline. Seven 100-base reads of a 400-base genome (one on the opposite strand), real sga 0.10.15
    // (preprocess -p 0, index, overlap -m 45, assemble -m 45): one contig-0 of 400 bases, equal to the genome.
    private static readonly string[] SgaReads =
    {
        "AGACTTTCAAAGATATGCTGGGTAGAGGTCGAGGTTATTATTTGTTACCAATTCTCATTGTGTTTCGGAACTTGCGTTTTAGGTATGTCTTAGTGACTCT",
        "GGGAATCACCATTCCTTATTAGGAACGGATCGAGGACTGCCTTGGTATTTAGAGTCACTAAGACATACCTAAAACGCAAGTTCCGAAACACAATGAGAAT",
        "AAATACCAAGGCAGTCCTCGATCCGTTCCTAATAAGGAATGGTGATTCCCTGTCATACCAATCTACCCCCTGTTATGCGCGTTTGTCGTTAGACCAATGT",
        "TGTCATACCAATCTACCCCCTGTTATGCGCGTTTGTCGTTAGACCAATGTCAGCGCAGCGGCAGATCAAGCAGGAGGCGGAATGTAAACAGAAGGTATGC",
        "CAGCGCAGCGGCAGATCAAGCAGGAGGCGGAATGTAAACAGAAGGTATGCTTAGGTGGATAGGGAGTGAGCAACAAACGGATCGTTTCTCCCATGCCAAG",
        "TTAGGTGGATAGGGAGTGAGCAACAAACGGATCGTTTCTCCCATGCCAAGTTGGCACAGGGAACTACCTGCGGCGGTTTGCCTCTAGTACAGGGCAACGA",
        "TTGGCACAGGGAACTACCTGCGGCGGTTTGCCTCTAGTACAGGGCAACGATTCAACTGGGACCGGGGCTCATTGCACGCCAAAGAGGCCCCAGTAATGGA",
    };

    private const string SgaGenome = "AGACTTTCAAAGATATGCTGGGTAGAGGTCGAGGTTATTATTTGTTACCAATTCTCATTGTGTTTCGGAACTTGCGTTTTAGGTATGTCTTAGTGACTCTAAATACCAAGGCAGTCCTCGATCCGTTCCTAATAAGGAATGGTGATTCCCTGTCATACCAATCTACCCCCTGTTATGCGCGTTTGTCGTTAGACCAATGTCAGCGCAGCGGCAGATCAAGCAGGAGGCGGAATGTAAACAGAAGGTATGCTTAGGTGGATAGGGAGTGAGCAACAAACGGATCGTTTCTCCCATGCCAAGTTGGCACAGGGAACTACCTGCGGCGGTTTGCCTCTAGTACAGGGCAACGATTCAACTGGGACCGGGGCTCATTGCACGCCAAAGAGGCCCCAGTAATGGA";

    [Test]
    public void AssembleStringGraph_DefaultLayoutIsSga_ReturnsContigIdsAndVariantsLikeTheRealProgram()
    {
        var r = AlignmentTools.AssembleStringGraph(SgaReads);
        Assert.Multiple(() =>
        {
            Assert.That(r.Layout, Is.EqualTo("sga"));
            Assert.That(r.Contigs, Is.EqualTo(new[] { SgaGenome }));
            Assert.That(r.ContigIds, Is.EqualTo(new[] { "contig-0" }));
            Assert.That(r.VariantsFasta, Is.EqualTo(string.Empty));
            Assert.That(r.Unitigs, Is.EqualTo(1));
            Assert.That(r.TotalReads, Is.EqualTo(7));
            Assert.That(r.AssembledReads, Is.EqualTo(7));
        });

        var compact = AlignmentTools.AssembleStringGraph(SgaReads, layout: "compact-unitig", minTipLength: 0);
        Assert.Multiple(() =>
        {
            Assert.That(compact.Layout, Is.EqualTo("compact-unitig"));
            Assert.That(compact.ContigIds, Is.Null);
            Assert.That(compact.VariantsFasta, Is.Null);
            Assert.That(compact.Contigs, Has.Length.EqualTo(1));
        });
    }

    [Test]
    public void AssembleStringGraph_SingleStrandAndGapped_AreCompactUnitig_ExplicitSgaThrows_BadLayoutThrows()
    {
        Assert.That(AlignmentTools.AssembleStringGraph(SgaReads, includeReverseComplement: false, minTipLength: 0).Layout, Is.EqualTo("compact-unitig"));
        Assert.That(AlignmentTools.AssembleStringGraph(SgaReads, minOverlap: 30, minIdentity: 0.95, allowIndels: true, minTipLength: 0).Layout, Is.EqualTo("compact-unitig"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleStringGraph(SgaReads, includeReverseComplement: false, layout: "sga"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleStringGraph(SgaReads, allowIndels: true, layout: "sga"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleStringGraph(SgaReads, layout: "bwt"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleStringGraph(SgaReads, fuzz: 5), "fuzz has no sga assemble switch");
        Assert.That(AlignmentTools.AssembleStringGraph(SgaReads, fuzz: 5, layout: "compact-unitig", minTipLength: 0).Layout, Is.EqualTo("compact-unitig"));
    }

    [Test]
    public void AssembleStringGraph_SgaLayout_ReadIdsAreTheHashKeys()
    {
        var ids = SgaReads.Select((_, i) => "read/" + i).ToArray();
        var named = AlignmentTools.AssembleStringGraph(SgaReads, readIds: ids);
        Assert.That(named.Contigs, Has.Length.EqualTo(1));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleStringGraph(SgaReads, readIds: ids.Take(2).ToArray()));
    }
}
