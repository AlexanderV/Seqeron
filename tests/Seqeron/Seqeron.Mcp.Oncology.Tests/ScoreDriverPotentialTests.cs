// MCP-ONCO-001 - MCP tool `score_driver_potential` (delegates to OncologyAnalyzer.ScoreDriverPotential(IEnumerable<GeneMutation>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S169 / D169 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-DRIVER-001 - docs/Evidence/ONCO-DRIVER-001-Evidence.md, tests/TestSpecs/ONCO-DRIVER-001.md
// Source: Vogelstein et al. (2013), Cancer Genome Landscapes, Science 339(6127):1546-1558 - the 20/20 rule: an oncogene has >20% of its mutations at recurrent missense positions, a tumour suppressor >20% truncating (inactivating) mutations; https://doi.org/10.1126/science.1235122
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ScoreDriverPotentialTests
{
    #region score_driver_potential

    // S169 - schema: the mutation list is required and non-empty.
    [Test]
    public void ScoreDriverPotential_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ScoreDriverPotential(
            new[] { new GeneMutationItem("IDH1", 132, "Missense") }));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ScoreDriverPotential(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.ScoreDriverPotential(Array.Empty<GeneMutationItem>()));
        });
    }

    // D169 - ONCO-DRIVER-001 M8/M9: the driver score is the larger of the two 20/20-rule fractions, so the
    // all-recurrent IDH1 set scores 1.00 and the dispersed truncating set 0.80.
    [Test]
    public void ScoreDriverPotential_Binding_InvokesSuccessfully()
    {
        var recurrent = Enumerable.Range(0, 10)
            .Select(_ => new GeneMutationItem("IDH1", 132, "Missense")).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.ScoreDriverPotential(recurrent).DriverScore,
                Is.EqualTo(1.00).Within(1e-10),
                "ONCO-DRIVER-001 M8: recurrent-missense fraction 1.00 (Vogelstein et al. 2013)");
            Assert.That(OncologyTools.ScoreDriverPotential(DispersedTruncating()).DriverScore,
                Is.EqualTo(0.80).Within(1e-10),
                "ONCO-DRIVER-001 M9: truncating fraction 0.80 (Vogelstein et al. 2013)");
        });
    }

    // ONCO-DRIVER-001 M2 dataset: 5 nonsense + 2 frameshift + 1 splice site + 2 missense -> 8/10 truncating.
    private static GeneMutationItem[] DispersedTruncating() =>
    [
        new("TP53", 10, "Nonsense"), new("TP53", 20, "Nonsense"), new("TP53", 30, "Nonsense"),
        new("TP53", 40, "Nonsense"), new("TP53", 50, "Nonsense"),
        new("TP53", 60, "Frameshift"), new("TP53", 70, "Frameshift"),
        new("TP53", 80, "SpliceSite"),
        new("TP53", 90, "Missense"), new("TP53", 100, "Missense"),
    ];

    #endregion
}
