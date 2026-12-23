using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>Tests for <c>predict_g_bands</c>: delegation to ChromosomeAnalyzer.PredictGBands and argument checks.</summary>
[TestFixture]
public class PredictGBandsTests
{
    private static string Rep(string u, int n) => string.Concat(Enumerable.Repeat(u, n));

    [Test]
    public void PredictGBands_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.PredictGBands("1", ""));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.PredictGBands("", "ACGT"));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.PredictGBands("1", "ACGT", step: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.PredictGBands("1", "ACGT", centromereStart: 5));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.PredictGBands("1", "ACGT", centromereEnd: 2));
        Assert.That(ChromosomeTools.PredictGBands("1", "ACGT").Items, Is.Empty);
    }

    // The example of docs/mcp/tools/chromosome/predict_g_bands.md. Windows 4 and 12, step 2: on each arm the local window has
    // the lower GC content on the AT side.
    [Test]
    public void PredictGBands_Binding_InvokesSuccessfully()
    {
        string sequence = Rep("AT", 5) + Rep("GC", 5) + "NNNN" + Rep("GC", 5) + Rep("AT", 5);

        var result = ChromosomeTools.PredictGBands("1", sequence, 20, 24, localWindow: 4, regionalWindow: 12, step: 2);

        Assert.That(result.Items.Select(b => (b.Start, b.End, b.Name, b.Stain)), Is.EqualTo(new[]
        {
            (0, 4, "1p3", "gneg"), (4, 10, "1p2", "gpos100"), (10, 20, "1p1", "gneg"),
            (20, 24, "1cen", "acen"),
            (24, 34, "1q1", "gneg"), (34, 40, "1q2", "gpos100"), (40, 44, "1q3", "gneg")
        }));
        Assert.That(JsonSerializer.Serialize(result), Does.Contain("\"GcContent\":\"NaN\""), "a centromere of N has no GC content");
    }
}
