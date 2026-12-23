using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Tests.Contracts;

namespace Seqeron.Mcp.Population.Tests;

/// <summary>
/// Real-server (stdio) contract of Seqeron.Mcp.Population: start-up, tools/list, tools/call and the
/// JSON form of undefined / overflowing statistics.
/// </summary>
[TestFixture]
public sealed class StdioServerContractTests : StdioServerContractTestsBase
{
    protected override string ServerAssemblyName => "Seqeron.Mcp.Population";

    protected override string DocsFolder => "population";

    [Test]
    public async Task HardyWeinberg_ResultNamesDoNotCollide_AndCarryTheCounts()
    {
        // Ford's scarlet tiger moth counts; p = (2*1469 + 138) / (2*1612), expected AA = p^2 * n.
        var r = await CallAsync("hardy_weinberg_test", new
        {
            variantId = "FORD_MOTH",
            observedHomozygousMajor = 1469,
            observedHeterozygous = 138,
            observedHomozygousMinor = 5,
        });

        Assert.Multiple(() =>
        {
            Assert.That(r.GetProperty("observedHomozygousMajor").GetInt32(), Is.EqualTo(1469));
            Assert.That(r.GetProperty("observedHeterozygous").GetInt32(), Is.EqualTo(138));
            Assert.That(r.GetProperty("observedHomozygousMinor").GetInt32(), Is.EqualTo(5));
            Assert.That(r.GetProperty("expectedHomozygousMajor").GetDouble(), Is.EqualTo(1467.3970).Within(1e-3));
            Assert.That(r.GetProperty("expectedHeterozygous").GetDouble(), Is.EqualTo(141.2060).Within(1e-3));
            Assert.That(r.GetProperty("expectedHomozygousMinor").GetDouble(), Is.EqualTo(3.3970).Within(1e-3));
        });
    }

    [Test]
    public async Task UndefinedStatistics_AreExplicitNulls()
    {
        var freq = await CallAsync("allele_frequencies", new { homozygousMajor = 0, heterozygous = 0, homozygousMinor = 0 });
        var roh = await CallAsync("inbreeding_from_roh", new { rohSegments = Array.Empty<object>(), genomeLength = 0 });
        var ld = await CallAsync("linkage_disequilibrium", new
        {
            variant1Id = "a",
            variant2Id = "b",
            genotypes = Array.Empty<object>(),
            distance = 1,
        });
        var fst = await CallAsync("fst", new { population1 = Array.Empty<object>(), population2 = Array.Empty<object>() });

        Assert.Multiple(() =>
        {
            Assert.That(freq.GetProperty("majorFreq").ValueKind, Is.EqualTo(JsonValueKind.Null));
            Assert.That(freq.GetProperty("minorFreq").ValueKind, Is.EqualTo(JsonValueKind.Null));
            Assert.That(roh.GetProperty("inbreedingCoefficient").ValueKind, Is.EqualTo(JsonValueKind.Null));
            Assert.That(ld.GetProperty("dPrime").ValueKind, Is.EqualTo(JsonValueKind.Null));
            Assert.That(ld.GetProperty("rSquared").ValueKind, Is.EqualTo(JsonValueKind.Null));
            Assert.That(fst.GetProperty("fst").ValueKind, Is.EqualTo(JsonValueKind.Null));
        });
    }

    [Test]
    public async Task DocumentedErrorMessages_ReachTheClient()
    {
        // Wrapper argument check, library argument check and library range check.
        var estimator = await CallForErrorAsync("fst", new
        {
            population1 = new[] { new { alleleFreq = 0.5, sampleSize = 10 } },
            population2 = new[] { new { alleleFreq = 0.5, sampleSize = 10 } },
            estimator = "nei",
        });
        var counts = await CallForErrorAsync("allele_frequencies",
            new { homozygousMajor = -1, heterozygous = 0, homozygousMinor = 0 });
        var hets = await CallForErrorAsync("f_statistics", new
        {
            pop1Name = "a",
            pop2Name = "b",
            variantData = new[] { new { hetObs1 = 1, n1 = 1000, hetObs2 = 0, n2 = 10, alleleFreq1 = 0.0, alleleFreq2 = 0.0 } },
        });

        Assert.Multiple(() =>
        {
            Assert.That(estimator, Does.Contain("Unknown estimator 'nei': expected wright or hudson."));
            Assert.That(counts, Does.Contain("Genotype count cannot be negative."));
            Assert.That(hets, Does.Contain("Observed heterozygote count is impossible"));
        });
    }

    [Test]
    public async Task TajimasD_OverflowingStatistic_IsNullNotASerializationError()
    {
        var r = await CallAsync("tajimas_d", new { averagePairwiseDifferences = 1e308, segregatingSites = 1, sampleSize = 4 });

        Assert.That(r.GetProperty("tajimasD").ValueKind, Is.EqualTo(JsonValueKind.Null));
    }
}
