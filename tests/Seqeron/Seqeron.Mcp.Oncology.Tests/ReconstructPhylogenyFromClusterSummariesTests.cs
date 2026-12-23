// MCP-ONCO-001 - MCP tool `reconstruct_phylogeny_from_cluster_summaries` (delegates to OncologyAnalyzer.ReconstructPhylogenyFromClusterSummaries(IReadOnlyList<CcfClusterSummary>, double, bool); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (naming rule 7: a phylogeny travels as JSON in, JSON out)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S166 / D166 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PHYLO-001 - docs/Evidence/ONCO-PHYLO-001-Evidence.md (F42-F44), tests/TestSpecs/ONCO-PHYLO-001.md (t02150 fixture)
// Source: LICHeE (github.com/viq854/lichee master 26c2a70) PHYNetwork.getAAFErrorMargin / checkAndAddEdge /
//   fixNetwork and LineageEngine.buildLineage steps 4-6, with the per-cluster error margins taken from the
//   member standard deviations; https://github.com/viq854/lichee
// Source: Popic V et al. (2015), Genome Biology 16:91 (LICHeE);
//   https://doi.org/10.1186/s13059-015-0647-8
// The topology, tree count and error score below are the output of the ORIGINAL LICHeE classes
// (LICHeE/release/lichee.jar on OpenJDK 21) driven over the same cluster summaries (ONCO-PHYLO-001 t02150
// fixture, VAF_MAX = 1, VAF_ERROR_MARGIN = e), not a run of this library.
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
public sealed class ReconstructPhylogenyFromClusterSummariesTests
{
    #region reconstruct_phylogeny_from_cluster_summaries

    // S166 - schema: the cluster summaries are required, every cluster carries one CCF and one standard
    // deviation per sample, all clusters share the sample count, the member count is at least 1 and the
    // tolerance is a non-negative finite margin.
    [Test]
    public void ReconstructPhylogenyFromClusterSummaries_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ReconstructPhylogenyFromClusterSummaries(T02150(), tolerance: 0.0));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ReconstructPhylogenyFromClusterSummaries(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.ReconstructPhylogenyFromClusterSummaries(
                [new CcfClusterSummaryItem(1, [0.5], [0.0], 0)]),
                "a cluster has at least one member mutation");
            Assert.Catch<ArgumentException>(() => OncologyTools.ReconstructPhylogenyFromClusterSummaries(
                [new CcfClusterSummaryItem(1, [0.5, 0.5], [0.0], 2)]),
                "one standard deviation per sample");
            Assert.Catch<ArgumentException>(() => OncologyTools.ReconstructPhylogenyFromClusterSummaries(
                T02150(), tolerance: -0.1),
                "the LICHeE error margin is non-negative");
        });
    }

    // D166 - ONCO-PHYLO-001 t02150 at e = 0 (lichee.jar with per-cluster margins): the default constraint
    // network admits no tree, so the complete network is used, 2 valid trees are enumerated, the top tree
    // attaches clusters 1, 2 and 3 directly to the normal root and its error score is 0.
    [Test]
    public void ReconstructPhylogenyFromClusterSummaries_Binding_InvokesSuccessfully()
    {
        var phylogeny = OncologyTools.ReconstructPhylogenyFromClusterSummaries(T02150(), tolerance: 0.0);

        Assert.Multiple(() =>
        {
            Assert.That(phylogeny.UsedCompleteNetwork, Is.True,
                "ONCO-PHYLO-001 t02150: LICHeE falls back to the complete network (ALL_EDGES) here");
            Assert.That(phylogeny.ValidTreeCount, Is.EqualTo(2),
                "ONCO-PHYLO-001 t02150: lichee.jar reports 2 valid trees at e = 0");
            Assert.That(phylogeny.ErrorScore, Is.EqualTo(0.0),
                "ONCO-PHYLO-001 t02150: every sum rule holds without the margin (PHYTree.computeErrorScore)");
            Assert.That(phylogeny.Edges.Select(e => (e.ParentId, e.ChildId)), Is.EquivalentTo(new[]
            {
                (phylogeny.RootId, 1), (phylogeny.RootId, 2), (phylogeny.RootId, 3),
            }),
                "ONCO-PHYLO-001 t02150: the top tree of lichee.jar attaches all three clusters to the root");
        });
    }

    // D166 / ONCO-PHYLO-001 F44: at the library's documented default margin (LICHeE's e = 0.1, i.e.
    // lichee.jar -e 0.1) the same clusters give the default network, a single valid tree root -> 2 -> {1, 3}
    // and an error score of 0.016000000000000014.
    [Test]
    public void ReconstructPhylogenyFromClusterSummaries_Binding_DefaultLicheeMargin()
    {
        var phylogeny = OncologyTools.ReconstructPhylogenyFromClusterSummaries(T02150());

        Assert.Multiple(() =>
        {
            Assert.That(phylogeny.UsedCompleteNetwork, Is.False,
                "ONCO-PHYLO-001 F44: at e = 0.1 the default constraint network already admits a tree");
            Assert.That(phylogeny.ValidTreeCount, Is.EqualTo(1),
                "ONCO-PHYLO-001 F44: lichee.jar -e 0.1 reports one valid tree");
            Assert.That(phylogeny.ErrorScore, Is.EqualTo(0.016000000000000014),
                "ONCO-PHYLO-001 F44: the LICHeE error score of that tree (lichee.jar -e 0.1)");
            Assert.That(phylogeny.Edges.Select(e => (e.ParentId, e.ChildId)), Is.EquivalentTo(new[]
            {
                (phylogeny.RootId, 2), (2, 1), (2, 3),
            }),
                "ONCO-PHYLO-001 F44: root -> 2 -> {1, 3} (lichee.jar -e 0.1)");
        });
    }

    // D166 / ONCO-PHYLO-001: the per-cluster error margins come from the member standard deviations, which
    // LICHeE recomputes with a population SD (divisor n) - cluster 1 of this fixture has centroid 0.3748 and
    // SD 0.09695854784391114 in sample 0, which is what the summaries below carry.
    [Test]
    public void ReconstructPhylogenyFromClusterSummaries_Binding_SummariesCarryTheLicheeCentroidAndSd()
    {
        var clusters = T02150();

        Assert.Multiple(() =>
        {
            Assert.That(clusters[0].CcfPerSample[0], Is.EqualTo(0.3748),
                "ONCO-PHYLO-001: centroid of cluster 1 in sample 0 (LICHeE recomputeCentroidAndStdDev)");
            Assert.That(clusters[0].StdDevPerSample[0], Is.EqualTo(0.09695854784391114),
                "ONCO-PHYLO-001: population SD of cluster 1 in sample 0 (LICHeE recomputeCentroidAndStdDev)");
        });
    }

    // ONCO-PHYLO-001 t02150 (2 samples): the LICHeE centroids and population standard deviations of the three
    // clusters, as Cluster.recomputeCentroidAndStdDev computes them from the member CCF rows
    //   cluster 1: {0.32, 0.292, 0.394, 0.556, 0.312} in sample 0, absent from sample 1
    //   cluster 2: {0.539, 0.505, 0.57} and {0.447, 0.469, 0.422}
    //   cluster 3: absent from sample 0, {0.409, 0.515} in sample 1
    private static CcfClusterSummaryItem[] T02150() =>
    [
        new(1, [0.3748, 0.0], [0.09695854784391114, 0.0], 5),
        new(2, [0.5379999999999999, 0.44599999999999995], [0.02654555832275271, 0.01920069443188622], 3),
        new(3, [0.0, 0.46199999999999997], [0.0, 0.053], 2),  // population SD of {0.409, 0.515}
    ];

    #endregion
}
