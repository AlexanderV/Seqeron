using System.Text.Json;
using ModelContextProtocol;
using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;
using SourceCa = Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// Tests for <c>identify_arm_level_aneuploidy</c>. Values from tools/review/oracles/B19/aneu_arm_oracle.py ('isochromosome').
/// </summary>
[TestFixture]
public class IdentifyArmLevelAneuploidyTests
{
    private static List<SourceCa.CopyNumberState> Isochromosome() =>
        Enumerable.Range(0, 20).Select(i => new SourceCa.CopyNumberState("chr17", i * 10, i * 10 + 9, i < 10 ? 1 : 3, 0, 0)).ToList();

    [Test]
    public void IdentifyArmLevelAneuploidy_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => ChromosomeTools.IdentifyArmLevelAneuploidy([]));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.IdentifyArmLevelAneuploidy(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.IdentifyArmLevelAneuploidy([], armFraction: 0));
    }

    [Test]
    public void IdentifyArmLevelAneuploidy_Binding_InvokesSuccessfully()
    {
        var centromeres = JsonSerializer.Deserialize<Dictionary<string, CentromereInterval>>(
            """{"chr17":{"start":100,"end":100}}""", McpJsonUtilities.DefaultOptions);

        var events = ChromosomeTools.IdentifyArmLevelAneuploidy(Isochromosome(), centromeres).Items;
        var triploid = ChromosomeTools.IdentifyArmLevelAneuploidy(Isochromosome(), centromeres, expectedPloidyLevel: 3).Items;
        var strict = ChromosomeTools.IdentifyArmLevelAneuploidy(Isochromosome(), partialFraction: 0.6,
            expectedCopyNumbers: new() { ["chr17"] = 1 }).Items;

        Assert.Multiple(() =>
        {
            Assert.That(events.Select(e => (e.Region, e.Type, e.Start, e.End, e.CopyNumber, e.Fraction)), Is.EqualTo(new[]
            {
                ("p", "Loss", 0, 99, 1, 1.0), ("q", "Gain", 100, 199, 3, 1.0),
                ("whole", "PartialGain", 100, 199, 3, 0.5), ("whole", "PartialLoss", 0, 99, 1, 0.5),
            }));
            Assert.That(triploid.Select(e => (e.Region, e.Type)), Is.EqualTo(new[] { ("p", "Loss"), ("whole", "PartialLoss") }));
            Assert.That(strict, Is.Empty);
        });
    }
}
