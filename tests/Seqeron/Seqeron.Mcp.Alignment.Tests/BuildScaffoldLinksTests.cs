using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// Tests for <c>build_scaffold_links</c> (SSPACE-Basic read-pair links, Boetzer et al. 2011). Oracle:
/// tools/review/oracles/B10/sspace_links_oracle.py (hand case: 6 FR pairs, distance 100).
/// </summary>
[TestFixture]
public class BuildScaffoldLinksTests
{
    private static ReadPairPlacementDto[] Pairs(int n, int dist = 100)
        => Enumerable.Repeat(new ReadPairPlacementDto(0, 900, 50, false, 1, (200 - dist) - 50, 50, true), n).ToArray();

    [Test]
    public void BuildScaffoldLinks_Binding_DelegatesToSspaceLinkBuilder()
    {
        var r = AlignmentTools.BuildScaffoldLinks(new[] { 1000, 1000 }, Pairs(6), 300, 30, insertSizeError: 0.25);

        Assert.That(r.Links, Is.EqualTo(new[] { new ContigLinkInput(0, 1, 100, false, false, 6, 0) }));
    }

    [Test]
    public void BuildScaffoldLinks_Options_AreForwarded()
    {
        var below = AlignmentTools.BuildScaffoldLinks(new[] { 1000, 1000 }, Pairs(4), 300, 30, insertSizeError: 0.25);
        var k4 = AlignmentTools.BuildScaffoldLinks(new[] { 1000, 1000 }, Pairs(4), 300, 30, minLinks: 4, insertSizeError: 0.25);
        var sd = AlignmentTools.BuildScaffoldLinks(new[] { 1000, 1000 }, Pairs(9), 300, 30, orientation: "fr", insertSizeError: 0.25, reportStdDev: true);

        Assert.That(below.Links, Is.Empty);
        Assert.That(k4.Links, Has.Length.EqualTo(1));
        Assert.That(sd.Links[0].StdDev, Is.EqualTo(10.0).Within(1e-12));
    }

    [Test]
    public void BuildScaffoldLinks_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.BuildScaffoldLinks(null!, Pairs(5), 300, 30));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BuildScaffoldLinks(new[] { 1000, 1000 }, null!, 300, 30));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BuildScaffoldLinks(new[] { 1000, 1000 }, Pairs(5), 300, 30, orientation: "XX"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BuildScaffoldLinks(new[] { 1000, 1000 }, Pairs(5), 300, 30, orientation: "10"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.BuildScaffoldLinks(new[] { 1000, 1000 }, Pairs(5), 0, 30));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.BuildScaffoldLinks(new[] { 1000, 1000 }, Pairs(5), 300, 30, minLinks: 0));
    }
}
