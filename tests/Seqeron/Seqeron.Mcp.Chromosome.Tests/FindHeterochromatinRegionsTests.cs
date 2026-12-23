using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>Tests for <c>find_heterochromatin_regions</c>: delegation to ChromosomeAnalyzer.FindHeterochromatinRegions.</summary>
[TestFixture]
public class FindHeterochromatinRegionsTests
{
    private static string Rep(string u, int n) => string.Concat(Enumerable.Repeat(u, n));

    [Test]
    public void FindHeterochromatinRegions_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindHeterochromatinRegions(""));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindHeterochromatinRegions(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindHeterochromatinRegions("ACGT", minRepeatLength: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindHeterochromatinRegions("ACGT", maxGap: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindHeterochromatinRegions("ACGT", minUnclassifiedLength: 0));
    }

    [Test]
    public void FindHeterochromatinRegions_Binding_InvokesSuccessfully()
    {
        // Exact copies of the 170-bp satellite 3 reference (CATTC)34.
        var result = ChromosomeTools.FindHeterochromatinRegions(Rep("CATTC", 680));

        var region = result.Items.Single();
        Assert.That((region.Start, region.End, region.Type, region.RepeatLength), Is.EqualTo((0, 3400, "HumanSatellite3", 3400)));

        // Default minimum: 2000 bases in copies.
        Assert.That(ChromosomeTools.FindHeterochromatinRegions(Rep("CATTC", 408)).Items, Has.Count.EqualTo(1));
        Assert.That(ChromosomeTools.FindHeterochromatinRegions(Rep("CATTC", 374)).Items, Is.Empty);
    }

    [Test]
    public void FindHeterochromatinRegions_UnknownRepeat_OnlyOnRequest()
    {
        string array = Rep("ACGGTACCATTGACGTCCGA", 60); // 20 bp x 60

        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeTools.FindHeterochromatinRegions(array).Items, Is.Empty);
            Assert.That(ChromosomeTools.FindHeterochromatinRegions(array, minUnclassifiedLength: 1000).Items.Single().Type,
                Is.EqualTo("UnclassifiedTandemRepeat"));
        });
    }
}
