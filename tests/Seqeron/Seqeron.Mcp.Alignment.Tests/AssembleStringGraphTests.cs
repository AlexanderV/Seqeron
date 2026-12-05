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
        var both = AlignmentTools.AssembleStringGraph(reads, 4, 1.0, 1, minTipLength: 0);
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
}
