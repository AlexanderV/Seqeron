// MCP-ONCO-001 - MCP tool `cluster_ccf_values` (delegates to OncologyAnalyzer.ClusterCcfValues(IReadOnlyList<double>, int | int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S054 / D054 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CCF-001 - docs/Evidence/ONCO-CCF-001-Evidence.md, tests/TestSpecs/ONCO-CCF-001.md
// Source: Lloyd's k-means on a one-dimensional CCF distribution, as used for subclonal clustering by Tarabichi et al. (2021), Nature Methods (subclonal reconstruction guide); the two-cluster partition of the ONCO-CCF-001 dataset is a hand derivation reproduced in the unit Evidence; https://pmc.ncbi.nlm.nih.gov/articles/PMC7867630/
//
// NOTE (U5): the argument-domain assertions use Assert.Catch<ArgumentException>, not Assert.Throws. The
// backing unit raises ArgumentOutOfRangeException - an ArgumentException - wherever a value is out of its
// documented range, and the tool delegates without re-wrapping it (no logic of its own); NUnit's
// Assert.Throws demands the exact type, Assert.Catch accepts the documented type or a derived one.
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ClusterCcfValuesTests
{
    #region cluster_ccf_values

    // S054 - schema: the CCF list is required, the cluster count is at least 1 and at most the number of
    // values, and the min/max form requires minClusters <= maxClusters.
    [Test]
    public void ClusterCcfValues_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClusterCcfValues(Ccfs(), clusterCount: 2));
        Assert.DoesNotThrow(() => OncologyTools.ClusterCcfValues(Ccfs(), minClusters: 1, maxClusters: 3));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ClusterCcfValues(null!, clusterCount: 2));
            Assert.Catch<ArgumentException>(() => OncologyTools.ClusterCcfValues(Ccfs(), clusterCount: 0));
            Assert.Catch<ArgumentException>(() => OncologyTools.ClusterCcfValues(Ccfs(), clusterCount: 7),
                "there cannot be more clusters than CCF values");
            Assert.Catch<ArgumentException>(() => OncologyTools.ClusterCcfValues(Ccfs(), minClusters: 3, maxClusters: 2));
        });
    }

    // D054 - ONCO-CCF-001 derived Lloyd k=2 dataset: {1.0, 0.98, 0.96, 0.50, 0.48, 0.52} splits into a
    // clonal cluster with centroid (1.0 + 0.98 + 0.96)/3 = 0.98 and a subclonal cluster with centroid
    // (0.50 + 0.48 + 0.52)/3 = 0.50; indices 3, 4 and 5 fall in the low cluster.
    [Test]
    public void ClusterCcfValues_Binding_InvokesSuccessfully()
    {
        var clustering = OncologyTools.ClusterCcfValues(Ccfs(), clusterCount: 2);

        Assert.Multiple(() =>
        {
            Assert.That(clustering.Centroids.OrderBy(c => c), Is.EqualTo(new[] { 0.50, 0.98 }).Within(1e-10),
                "ONCO-CCF-001: the two cluster means of the derived k=2 dataset");
            var low = clustering.Centroids
                .Select((c, i) => (c, i))
                .OrderBy(t => t.c)
                .First().i;
            Assert.That(clustering.Assignments.Select((a, i) => (a, i)).Where(t => t.a == low).Select(t => t.i),
                Is.EqualTo(new[] { 3, 4, 5 }),
                "ONCO-CCF-001: the last three values form the subclonal cluster");
            Assert.That(clustering.Centroids[clustering.ClonalClusterIndex], Is.EqualTo(0.98).Within(1e-10),
                "ONCO-CCF-001: the clonal cluster is the one with the highest centroid");
        });
    }

    private static double[] Ccfs() => [1.0, 0.98, 0.96, 0.50, 0.48, 0.52];

    #endregion
}
