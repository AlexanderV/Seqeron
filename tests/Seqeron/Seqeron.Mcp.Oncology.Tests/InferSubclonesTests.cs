// MCP-ONCO-001 - MCP tool `infer_subclones` (delegates to OncologyAnalyzer.InferSubclones(CcfClustering); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (naming rule 7: a CCF clustering travels as JSON in, JSON out)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S137 / D137 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HETERO-001 - docs/Evidence/ONCO-HETERO-001-Evidence.md, tests/TestSpecs/ONCO-HETERO-001.md M8, M8b, S6
// Source: Martinez P et al. (2017), Sci Rep 7:3248 - the clonal richness of a tumour is the number of
//   occupied CCF clusters, the support of the clone-frequency distribution behind the Shannon index;
//   https://doi.org/10.1038/s41598-017-03409-1
// Source: Liu & Zhang (2017) richness convention, as recorded in ONCO-HETERO-001: an empty cluster does not
//   count as a clone.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class InferSubclonesTests
{
    #region infer_subclones

    // S137 - schema: the clustering is required, must carry at least one centroid and one assignment, every
    // assignment must index a centroid, and the clonal-cluster index must be one of the clusters.
    [Test]
    public void InferSubclones_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.InferSubclones(ThreeSeparatedClusters()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.InferSubclones(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.InferSubclones(
                new CcfClusteringItem([], [], 0)),
                "ONCO-HETERO-001 S6: a clustering with no centroid and no assignment is invalid");
            Assert.Throws<ArgumentException>(() => OncologyTools.InferSubclones(
                new CcfClusteringItem([0.2, 0.9], [0, 2], 1)),
                "an assignment must index one of the centroids");
            Assert.Throws<ArgumentException>(() => OncologyTools.InferSubclones(
                new CcfClusteringItem([0.2, 0.9], [0, 1], 5)),
                "the clonal cluster must be one of the clusters");
        });
    }

    // D137 - ONCO-HETERO-001 M8: three well-separated CCFs clustered into three occupied clusters give a
    // clonal richness of 3 (Martinez et al. 2017; Liu & Zhang 2017).
    [Test]
    public void InferSubclones_Binding_InvokesSuccessfully()
    {
        Assert.That(OncologyTools.InferSubclones(ThreeSeparatedClusters()).SubcloneCount, Is.EqualTo(3),
            "ONCO-HETERO-001 M8: three distinct CCF clusters, each with one mutation, are richness 3 " +
            "(Martinez et al. 2017)");
    }

    // D137 / ONCO-HETERO-001 M8b: one cluster is a monoclonal tumour, richness 1.
    [Test]
    public void InferSubclones_Binding_SingleClusterIsMonoclonal()
    {
        Assert.That(OncologyTools.InferSubclones(new CcfClusteringItem([0.22], [0, 0, 0], 0)).SubcloneCount,
            Is.EqualTo(1),
            "ONCO-HETERO-001 M8b: one occupied cluster is one clone (Martinez et al. 2017)");
    }

    // D137 / ONCO-HETERO-001: richness counts OCCUPIED clusters, so a centroid to which no mutation is
    // assigned is not a clone.
    [Test]
    public void InferSubclones_Binding_EmptyClusterIsNotAClone()
    {
        Assert.That(OncologyTools.InferSubclones(new CcfClusteringItem([0.2, 0.5, 0.9], [0, 0, 2], 2)).SubcloneCount,
            Is.EqualTo(2),
            "ONCO-HETERO-001: the middle cluster holds no mutation, so the richness is 2 (Liu & Zhang 2017)");
    }

    // ONCO-HETERO-001 M8 dataset: CCFs 0.20, 0.50 and 0.90, one mutation per cluster.
    private static CcfClusteringItem ThreeSeparatedClusters() =>
        new([0.20, 0.50, 0.90], [0, 1, 2], 2);

    #endregion
}
