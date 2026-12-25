using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.FindPathwayEnrichmentLengthBiased. Values: goseq 1.54.0 on the universe below.
[TestFixture]
public class FindLengthBiasedPathwayEnrichmentTests
{
    private static int Length(int i) => 200 + 25 * (i * 73 % 200);

    private static GeneLengthInput[] Universe() =>
        Enumerable.Range(0, 200).Select(i => new GeneLengthInput($"g{i:000}", Length(i))).ToArray();

    private static string[] Selected() => Enumerable.Range(0, 200)
        .Where(i => i * 29 % 101 < 5 + Length(i) / 80.0).Select(i => $"g{i:000}").ToArray();

    private static PathwayInput[] Pathways()
    {
        string[] Where(Func<int, bool> keep) => Enumerable.Range(0, 200).Where(keep).Select(i => $"g{i:000}").ToArray();
        return new PathwayInput[]
        {
            new("long", Where(i => Length(i) >= 4000 && i % 3 == 0)),
            new("short", Where(i => Length(i) < 1500 && i % 2 == 0)),
            new("mixed", Where(i => i % 11 == 0))
        };
    }

    [Test]
    public void FindLengthBiasedPathwayEnrichment_Schema_ValidatesCorrectly()
    {
        var universe = Universe();
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindLengthBiasedPathwayEnrichment(
            Selected(), Pathways(), universe, method: "x"));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindLengthBiasedPathwayEnrichment(
            Selected(), Pathways(), universe, pAdjustMethod: "x"));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindLengthBiasedPathwayEnrichment(
            Selected(), Pathways(), universe.Append(universe[0]).ToArray()));
    }

    [Test]
    public void FindLengthBiasedPathwayEnrichment_Binding_InvokesSuccessfully()
    {
        var r = MetagenomicsTools.FindLengthBiasedPathwayEnrichment(
            Selected(), Pathways(), Universe(), useGenesWithoutCategory: true).Items;

        Assert.Multiple(() =>
        {
            Assert.That(r.Select(i => i.Pathway), Is.EqualTo(new[] { "long", "mixed", "short" }));
            Assert.That(r.Select(i => i.Overlap), Is.EqualTo(new[] { 10, 3, 3 }));
            Assert.That(r[0].PValue, Is.EqualTo(0.387042644488).Within(1e-7));
            Assert.That(r[0].UnderRepresentedPValue, Is.EqualTo(0.793163907632).Within(1e-7));
            Assert.That(r[0].AdjustedPValue, Is.EqualTo(0.874699743911).Within(1e-7));
        });
    }
}
