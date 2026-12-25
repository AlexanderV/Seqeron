using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.FindPathwayEnrichment. Values: R p.adjust and StoreyLab/qvalue 2.15.0
// (tools/review/oracles/B17/multiple_testing_oracle.py fixed).
[TestFixture]
public class FindPathwayEnrichmentTests
{
    private static readonly string[] Genes = Enumerable.Range(0, 20).Select(i => $"g{i}").ToArray();

    private static PathwayInput[] Pathways() => new PathwayInput[]
    {
        new("A", Genes[0..4]), new("B", Genes[2..9]), new("C", Genes[8..14]), new("D", Genes[14..20])
    };

    [Test]
    public void FindPathwayEnrichment_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MetagenomicsTools.FindPathwayEnrichment(Array.Empty<string>(), Array.Empty<PathwayInput>()));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindPathwayEnrichment(Genes, Pathways(), pAdjustMethod: "x"));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindPathwayEnrichment(Genes, Pathways(), pi0Method: "x"));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindPathwayEnrichment(
            Genes, new PathwayInput[] { new("A", Genes), new("A", Genes) }));
    }

    [Test]
    public void FindPathwayEnrichment_Binding_InvokesSuccessfully()
    {
        var r = MetagenomicsTools.FindPathwayEnrichment(Genes[0..5], Pathways(), Genes, pAdjustMethod: "bonferroni").Items;

        Assert.Multiple(() =>
        {
            Assert.That(r.Select(i => i.Pathway), Is.EqualTo(new[] { "A", "B", "C", "D" }));
            Assert.That(r[0].AdjustedPValue, Is.EqualTo(0.0020639834881320965).Within(1e-12));
            Assert.That(r[1].AdjustedPValue, Is.EqualTo(0.4135706914344688).Within(1e-12));
            Assert.That(r[0].QValue, Is.EqualTo(0.0010863070990168929).Within(1e-12));
            Assert.That(r[2].QValue, Is.EqualTo(1));
        });
        var smoother = MetagenomicsTools.FindPathwayEnrichment(Genes[0..5], Pathways(), Genes, pi0Method: "smoother").Items;
        Assert.That(smoother[0].QValue, Is.Null, "qvalue cannot run its smoother when every p-value is below 0.95.");
    }
}
