// MCP-ONCO-001 - MCP tool `clone_shannon_diversity` (delegates to OncologyAnalyzer.CalculateCloneShannonDiversity(IReadOnlyList<double>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S053 / D053 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HETERO-001 - docs/Evidence/ONCO-HETERO-001-Evidence.md, tests/TestSpecs/ONCO-HETERO-001.md
// Source: Martinez et al. (2017), Sci Rep 7:3248 - Shannon diversity of the clone frequencies; https://pmc.ncbi.nlm.nih.gov/articles/PMC5468233/
// Source: scipy.stats.entropy run as the independent oracle of ONCO-HETERO-001 M14 (bit-exact doubles); Shannon (1948), A Mathematical Theory of Communication
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class CloneShannonDiversityTests
{
    #region clone_shannon_diversity

    // S053 - schema: the clone-fraction list is required, fractions are non-negative and at least one
    // must be positive (a zero vector has no distribution).
    [Test]
    public void CloneShannonDiversity_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CloneShannonDiversity(new[] { 0.6, 0.3, 0.1 }));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CloneShannonDiversity(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.CloneShannonDiversity(new[] { -0.1, 1.1 }));
            Assert.Throws<ArgumentException>(() => OncologyTools.CloneShannonDiversity(new[] { 0.0, 0.0 }));
        });
    }

    // D053 - ONCO-HETERO-001 M14 (oracle: scipy.stats.entropy): H = -sum p ln p over the normalised clone
    // frequencies. Unnormalised input is normalised first, and a zero frequency contributes nothing.
    [Test]
    public void CloneShannonDiversity_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.CloneShannonDiversity(new[] { 0.6, 0.3, 0.1 }).ShannonDiversity,
                Is.EqualTo(0.8979457248567798).Within(1e-12), "ONCO-HETERO-001 M14 (scipy.stats.entropy)");
            Assert.That(OncologyTools.CloneShannonDiversity(new[] { 0.45, 0.35, 0.15, 0.05 }).ShannonDiversity,
                Is.EqualTo(1.161120818283116).Within(1e-12), "ONCO-HETERO-001 M14");
            Assert.That(OncologyTools.CloneShannonDiversity(new[] { 0.7, 0.0, 0.3 }).ShannonDiversity,
                Is.EqualTo(0.6108643020548935).Within(1e-12),
                "ONCO-HETERO-001 M14: a zero-frequency clone contributes nothing");
            Assert.That(OncologyTools.CloneShannonDiversity(new[] { 0.2, 0.1, 0.05 }).ShannonDiversity,
                Is.EqualTo(0.9556998911125343).Within(1e-12),
                "ONCO-HETERO-001 M14: unnormalised frequencies are normalised first");
            Assert.That(OncologyTools.CloneShannonDiversity(new[] { 0.25, 0.25, 0.25, 0.25 }).ShannonDiversity,
                Is.EqualTo(1.3862943611198906).Within(1e-12), "ONCO-HETERO-001 M14: ln 4 for four equal clones");
            Assert.That(OncologyTools.CloneShannonDiversity(new[] { 1.0 }).ShannonDiversity,
                Is.EqualTo(0.0).Within(1e-12), "ONCO-HETERO-001 M14 / M7: a single clone has H = 0");
        });
    }

    #endregion
}
