using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class FindAcceptorBranchPointTests
{
    // GGGG + CUAAC (branch A at 7, perfect yUnAy) + 20 U (polypyrimidine tract) + CAG (terminal G at 31):
    // distance AG - branch = 24, inside the 18-40 nt window of Gao et al. (2008).
    private const string Seq = "GGGG" + "CUAAC" + "UUUUUUUUUUUUUUUUUUUU" + "CAG";

    [Test]
    public void FindAcceptorBranchPoint_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.FindAcceptorBranchPoint(Seq, 31));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindAcceptorBranchPoint("", 31));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindAcceptorBranchPoint(null!, 31));
    }

    [Test]
    public void FindAcceptorBranchPoint_PerfectConsensus_PinnedValues()
    {
        var r = AnnotationTools.FindAcceptorBranchPoint(Seq, 31);
        Assert.Multiple(() =>
        {
            Assert.That(r.Found, Is.True);
            Assert.That(r.BranchPointPosition, Is.EqualTo(7));
            Assert.That(r.DistanceFromAg, Is.EqualTo(24));
            Assert.That(r.Motif, Is.EqualTo("CUAAC"));
            Assert.That(r.Score, Is.EqualTo(1.0));
            Assert.That(r.PolypyrimidineTractFraction, Is.EqualTo(1.0));
        });
    }

    [Test]
    public void FindAcceptorBranchPoint_EqualsLibrary_DnaInputAndMinScore()
    {
        foreach (var (seq, ag, min) in new[] { (Seq, 31, 0.5), (Seq.Replace('U', 'T'), 31, 0.5), (Seq, 31, 1.01), (Seq, 30, 0.0), (Seq, 5, 0.5) })
        {
            var tool = AnnotationTools.FindAcceptorBranchPoint(seq, ag, min);
            var lib = global::Seqeron.Genomics.Annotation.SpliceSitePredictor.FindAcceptorBranchPoint(seq, ag, min);
            Assert.That((tool.Found, tool.BranchPointPosition, tool.DistanceFromAg, tool.Motif, tool.Score, tool.PolypyrimidineTractFraction),
                Is.EqualTo((lib.Found, lib.BranchPointPosition, lib.DistanceFromAg, lib.Motif, lib.Score, lib.PolypyrimidineTractFraction)),
                $"ag={ag} min={min}");
        }
    }

    [Test]
    public void FindAcceptorBranchPoint_OutOfRangeAg_NotFound()
    {
        // Library contract: AG position outside the sequence (or <= 0) -> Found = false, no exception.
        var r = AnnotationTools.FindAcceptorBranchPoint(Seq, Seq.Length);
        Assert.Multiple(() =>
        {
            Assert.That(r.Found, Is.False);
            Assert.That(r.BranchPointPosition, Is.EqualTo(-1));
            Assert.That(r.Motif, Is.Empty);
        });
    }
}
