using System.Reflection;
using System.Text.Json;
using ModelContextProtocol;
using ModelContextProtocol.Server;
using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// Tests for <c>detect_aneuploidy</c>. ChromosomeAnalyzer.DetectAneuploidy
/// bins depth by position; per bin: logRatio = log2(mean/median), copyNumber = round(2^logRatio * 2).
/// A bin at exactly the median depth gives logRatio 0 and copyNumber 2.
/// </summary>
[TestFixture]
public class DetectAneuploidyTests
{
    [Test]
    public void DetectAneuploidy_Schema_ValidatesCorrectly()
    {
        var depth = new List<DepthSample> { new("chr1", 0, 30.0) };
        Assert.DoesNotThrow(() => ChromosomeTools.DetectAneuploidy(depth, 30.0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DetectAneuploidy(null!, 30.0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DetectAneuploidy(depth, 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DetectAneuploidy(depth, 30.0, binSize: 0));
    }

    [Test]
    public void DetectAneuploidy_Binding_InvokesSuccessfully()
    {
        // All positions in bin 0, depth == median 30 -> diploid.
        var depth = new List<DepthSample>();
        for (int p = 0; p < 5; p++) depth.Add(new DepthSample("chr1", p, 30.0));

        var result = ChromosomeTools.DetectAneuploidy(depth, 30.0, 1000000);

        Assert.That(result.Items, Has.Count.EqualTo(1));
        var s = result.Items[0];
        Assert.Multiple(() =>
        {
            Assert.That(s.Chromosome, Is.EqualTo("chr1"));
            Assert.That(s.Start, Is.EqualTo(0));
            Assert.That(s.End, Is.EqualTo(999999));
            Assert.That(s.CopyNumber, Is.EqualTo(2));
            Assert.That(s.LogRatio, Is.EqualTo(0.0).Within(1e-9));
            Assert.That(s.UnroundedCopyNumber, Is.EqualTo(2.0).Within(1e-9));
        });
    }

    [Test]
    public void DetectAneuploidy_PloidyPurityAndCap_AreForwarded()
    {
        // Male, 30 % aneuploid cells; values from CNVkit 0.9.14 (tools/review/oracles/B19/aneu_cnvkit_oracle.py).
        var depth = new List<DepthSample> { new("chr2", 0, 33.0), new("chrX", 0, 19.5), new("chr3", 0, 300.0) };
        var male = new Dictionary<string, int> { ["chrX"] = 1, ["chrY"] = 1 };

        var mosaic = ChromosomeTools.DetectAneuploidy(depth, 30.0, purity: 0.3, expectedCopyNumbers: male, maxCopyNumber: 5);
        var triploid = ChromosomeTools.DetectAneuploidy([new("chr1", 0, 40.0)], 30.0, ploidy: 3);

        Assert.Multiple(() =>
        {
            Assert.That(mosaic.Items.Select(s => s.CopyNumber), Is.EqualTo(new[] { 3, 2, 5 }));
            Assert.That(triploid.Items.Single().CopyNumber, Is.EqualTo(4));
        });
    }

    [Test]
    public void DetectAneuploidy_ZeroDepthBin_SurvivesJsonRoundTripIntoIdentify()
    {
        // log2(0) = -Infinity has no JSON number; it used to fail the whole tool response.
        var result = ChromosomeTools.DetectAneuploidy([new("chr21", 0, 0.0)], 30.0);

        string json = JsonSerializer.Serialize(result, McpJsonUtilities.DefaultOptions);
        var back = JsonSerializer.Deserialize<CopyNumberStatesResult>(json, McpJsonUtilities.DefaultOptions)!;

        Assert.Multiple(() =>
        {
            Assert.That(json, Does.Contain("\"logRatio\":\"-Infinity\""));
            Assert.That(back.Items, Is.EqualTo(result.Items));
            Assert.That(ChromosomeTools.IdentifyWholeChromosomeAneuploidy(back.Items).Items.Single().Type, Is.EqualTo("Nullisomy"));
        });
    }

    [Test]
    public void DetectAneuploidy_GcContent_IsForwarded()
    {
        // 40 bins of two copies whose depth is a step function of GC: the correction must make them equal.
        var depth = Enumerable.Range(0, 40).Select(i => new DepthSample("chr1", i * 1000, i % 2 == 0 ? 30.0 : 48.0)).ToList();
        var gc = new Dictionary<string, IReadOnlyList<double>> { ["chr1"] = Enumerable.Range(0, 40).Select(i => i % 2 == 0 ? 0.4 : 0.6).ToList() };

        var raw = ChromosomeTools.DetectAneuploidy(depth, 39.0, 1000);
        var corrected = ChromosomeTools.DetectAneuploidy(depth, 39.0, 1000, binGcContent: gc, gcSpan: 0.4);

        Assert.Multiple(() =>
        {
            Assert.That(raw.Items.Select(s => s.LogRatio).Distinct().Count(), Is.EqualTo(2));
            Assert.That(corrected.Items.Max(s => Math.Abs(s.LogRatio)), Is.LessThan(1e-9));
            Assert.That(() => ChromosomeTools.DetectAneuploidy(depth, 39.0, 1000, binGcContent: gc), Throws.ArgumentException,
                "the default span covers 2 bins");
        });
    }

    [Test]
    public void DetectAneuploidy_GcContentNaN_IsReadableFromJson()
    {
        var gc = JsonSerializer.Deserialize<Dictionary<string, IReadOnlyList<double>>>(
            """{"chr1":[0.41,"NaN"]}""", McpJsonUtilities.DefaultOptions)!;

        Assert.That(gc["chr1"], Is.EqualTo(new[] { 0.41, double.NaN }));
    }

    [TestCase("detect_aneuploidy")]
    [TestCase("identify_whole_chromosome_aneuploidy")]
    [TestCase("identify_arm_level_aneuploidy")]
    [TestCase("detect_ploidy")]
    [TestCase("analyze_telomeres")]
    [TestCase("estimate_telomere_length_from_ts_ratio")]
    [TestCase("find_synteny_blocks")]
    [TestCase("detect_rearrangements")]
    public void ToolDoc_MatchesAdvertisedSchema(string tool)
    {
        var dir = new DirectoryInfo(TestContext.CurrentContext.TestDirectory);
        while (dir is not null && !File.Exists(Path.Combine(dir.FullName, "Seqeron.sln")))
            dir = dir.Parent;
        using var doc = JsonDocument.Parse(File.ReadAllText(
            Path.Combine(dir!.FullName, "docs", "mcp", "tools", "chromosome", tool + ".mcp.json")));

        var method = typeof(ChromosomeTools).GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Single(m => m.GetCustomAttribute<McpServerToolAttribute>()?.Name == tool);
        var advertised = McpServerTool.Create(method, target: null, new McpServerToolCreateOptions { Name = tool })
            .ProtocolTool.InputSchema;

        Assert.Multiple(() =>
        {
            Assert.That(doc.RootElement.GetProperty("inputSchema").GetProperty("properties").EnumerateObject().Select(p => p.Name),
                Is.EqualTo(advertised.GetProperty("properties").EnumerateObject().Select(p => p.Name)));
            Assert.That(doc.RootElement.GetProperty("description").GetString(),
                Is.EqualTo(method.GetCustomAttribute<System.ComponentModel.DescriptionAttribute>()!.Description));
        });
    }
}
