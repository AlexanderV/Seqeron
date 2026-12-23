// MCP-ONCO-001 - MCP tool `summarize_ccf_cluster` (delegates to OncologyAnalyzer.SummarizeCcfCluster(IReadOnlyList<IReadOnlyList<double>>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S181 / D181 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PHYLO-001 - docs/Evidence/ONCO-PHYLO-001-Evidence.md, tests/TestSpecs/ONCO-PHYLO-001.md
// Source: Popic et al. (2015), LICHeE, Genome Biology 16:91 (lichee.jar PHYNode.recomputeCentroidAndStdDev) - a cluster's per-sample centroid is the mean of its members' CCFs and its spread the population standard deviation; https://doi.org/10.1186/s13059-015-0647-8
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class SummarizeCcfClusterTests
{
    #region summarize_ccf_cluster

    // S181 - schema: the member list is required, must not be empty and every member must have the same
    // number of samples.
    [Test]
    public void SummarizeCcfCluster_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.SummarizeCcfCluster(Members()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.SummarizeCcfCluster(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.SummarizeCcfCluster(
                Array.Empty<double[]>()), "a cluster has at least one member");
            Assert.Throws<ArgumentException>(() => OncologyTools.SummarizeCcfCluster(
                new[] { new[] { 0.5, 0.5 }, new[] { 0.5 } }),
                "every member must carry one CCF per sample");
        });
    }

    // D181 - LICHeE recomputeCentroidAndStdDev over three members with per-sample CCFs (0.90, 0.30), (1.00, 0.20)
    // and (0.80, 0.40): the centroids are the per-sample means 0.90 and 0.30, and the spreads are the population
    // standard deviations sqrt(((0.01 + 0.01 + 0.00)) / 3) = 0.0816496580927726 in both samples.
    [Test]
    public void SummarizeCcfCluster_Binding_InvokesSuccessfully()
    {
        var summary = OncologyTools.SummarizeCcfCluster(Members());

        Assert.Multiple(() =>
        {
            Assert.That(summary.Centroid, Is.EqualTo(new[] { 0.90, 0.30 }).Within(1e-12),
                "LICHeE: the centroid is the per-sample mean of the member CCFs (Popic et al. 2015)");
            Assert.That(summary.StandardDeviation,
                Is.EqualTo(new[] { 0.0816496580927726, 0.0816496580927726 }).Within(1e-12),
                "LICHeE: the per-sample population standard deviation sqrt(0.02/3)");
            Assert.That(summary.MemberCount, Is.EqualTo(3), "three members");
        });
    }

    private static double[][] Members() =>
    [
        [0.90, 0.30], [1.00, 0.20], [0.80, 0.40],
    ];

    #endregion
}
