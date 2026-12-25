using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>find_syntenic_blocks</c> MCP tool.
/// Expected values from the MCScanX reference program (7 collinear anchors: score=350,
/// e_value=4.6e-06; 6 anchors are not significant at E_VALUE 1e-5), NOT the wrapper output.
/// </summary>
[TestFixture]
public class FindSyntenicBlocksTests
{
    private static GeneInput[] Genome(string prefix, string genomeId) =>
        Enumerable.Range(0, 7)
            .Select(i => new GeneInput($"{prefix}{i}", genomeId, i * 100, i * 100 + 50, '+'))
            .ToArray();

    [Test]
    public void FindSyntenicBlocks_Schema_ValidatesCorrectly()
    {
        var g1 = Genome("g", "genome1");
        var g2 = Genome("h", "genome2");
        var map = Enumerable.Range(0, 7).ToDictionary(i => $"g{i}", i => $"h{i}");
        Assert.DoesNotThrow(() => AnalysisTools.FindSyntenicBlocks(g1, g2, map));
    }

    [Test]
    public void FindSyntenicBlocks_Binding_InvokesSuccessfully()
    {
        var genome1 = Genome("g", "genome1");
        var genome2 = Genome("h", "genome2");
        var map = Enumerable.Range(0, 7).ToDictionary(i => $"g{i}", i => $"h{i}");

        // gi -> hi (identical order) -> one forward block of 7.
        var blocks = AnalysisTools.FindSyntenicBlocks(genome1, genome2, map).Items;
        Assert.Multiple(() =>
        {
            Assert.That(blocks, Has.Length.EqualTo(1));
            Assert.That(blocks[0].GeneCount, Is.EqualTo(7));
            Assert.That(blocks[0].IsInverted, Is.False);
            Assert.That(blocks[0].Score, Is.EqualTo(350));
            Assert.That(blocks[0].Identity, Is.Null);
            Assert.That(blocks[0].EValue, Is.EqualTo(4.6e-06).Within(0.05e-06));
        });
    }

    [Test]
    public void FindSyntenicBlocks_EValueCutoff_IsForwarded()
    {
        var genome1 = Genome("g", "genome1").Take(6).ToArray();
        var genome2 = Genome("h", "genome2").Take(6).ToArray();
        var map = Enumerable.Range(0, 6).ToDictionary(i => $"g{i}", i => $"h{i}");

        Assert.Multiple(() =>
        {
            // MCScanX: 6 anchors have e_value 0.00015.
            Assert.That(AnalysisTools.FindSyntenicBlocks(genome1, genome2, map).Items, Is.Empty);
            Assert.That(AnalysisTools.FindSyntenicBlocks(genome1, genome2, map, maxEValue: 1e-3).Items,
                Has.Length.EqualTo(1));
        });
    }
}
