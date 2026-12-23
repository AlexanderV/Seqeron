// MCP-ONCO-001 - MCP tool `reconstruct_phylogeny` (delegates to OncologyAnalyzer.ReconstructPhylogeny(IReadOnlyList<CcfCluster>, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S166 / D166 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PHYLO-001 - docs/Evidence/ONCO-PHYLO-001-Evidence.md, tests/TestSpecs/ONCO-PHYLO-001.md
// Source: Popic et al. (2015), LICHeE, Genome Biology 16:91 - the ancestry (Eq. 2) and sum (Eq. 5) constraints on CCF clusters; https://doi.org/10.1186/s13059-015-0647-8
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
public sealed class ReconstructPhylogenyTests
{
    #region reconstruct_phylogeny

    // S166 - schema: the cluster list is required, every cluster carries one CCF per sample, cluster ids
    // are distinct and the tolerance is non-negative.
    [Test]
    public void ReconstructPhylogeny_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ReconstructPhylogeny(SingleSampleClusters()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ReconstructPhylogeny(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.ReconstructPhylogeny(new[]
            {
                new CcfClusterItem(1, [1.0, 1.0]),
                new CcfClusterItem(2, [0.6]),
            }), "every cluster must have the same number of samples");
            Assert.Catch<ArgumentException>(() => OncologyTools.ReconstructPhylogeny(new[]
            {
                new CcfClusterItem(1, [1.0]),
                new CcfClusterItem(1, [0.6]),
            }), "cluster ids are distinct");
            Assert.Catch<ArgumentException>(() => OncologyTools.ReconstructPhylogeny(SingleSampleClusters(), tolerance: -0.1));
        });
    }

    // D166 - ONCO-PHYLO-001 M1: one sample with CCFs A = 1.0, B = 0.6, C = 0.3. B and C fit under A because
    // 0.6 + 0.3 <= 1.0 (LICHeE sum rule, Eq. 5) and each is below A (ancestry rule, Eq. 2), so the top tree
    // is Normal -> A, A -> B, A -> C.
    [Test]
    public void ReconstructPhylogeny_Binding_InvokesSuccessfully()
    {
        var phylogeny = OncologyTools.ReconstructPhylogeny(SingleSampleClusters());
        var edges = phylogeny.Edges.Select(e => (e.ParentId, e.ChildId)).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(phylogeny.SampleCount, Is.EqualTo(1), "one CCF per cluster, one sample");
            Assert.That(edges, Has.Length.EqualTo(3), "ONCO-PHYLO-001 M1: Normal -> A, A -> B, A -> C");
            Assert.That(edges, Does.Contain((phylogeny.RootId, 1)),
                "ONCO-PHYLO-001 M1: the normal node is the parent of the trunk cluster A (Popic 2015)");
            Assert.That(edges, Does.Contain((1, 2)), "ONCO-PHYLO-001 M1: A -> B (0.6 <= 1.0, Eq. 2)");
            Assert.That(edges, Does.Contain((1, 3)), "ONCO-PHYLO-001 M1: A -> C (0.6 + 0.3 <= 1.0, Eq. 5)");
        });
    }

    // ONCO-PHYLO-001 M1 dataset: cluster 1 = A, 2 = B, 3 = C.
    private static CcfClusterItem[] SingleSampleClusters() =>
    [
        new(1, [1.0]), new(2, [0.6]), new(3, [0.3]),
    ];

    #endregion
}
