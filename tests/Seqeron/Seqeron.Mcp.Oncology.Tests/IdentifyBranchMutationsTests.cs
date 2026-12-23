// MCP-ONCO-001 - MCP tool `identify_branch_mutations` (delegates to OncologyAnalyzer.IdentifyBranchMutations(ClonalPhylogeny); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (naming rule 7: a phylogeny travels as JSON in, JSON out)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S130 / D130 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PHYLO-001 - docs/Evidence/ONCO-PHYLO-001-Evidence.md, tests/TestSpecs/ONCO-PHYLO-001.md M4, M5 (and B24 F19)
// Source: Werner HMJ et al. (2017), Sci Rep 7:44991 - "alterations that are in the trunk of the tree must be
//   present in all cells of the tumour", so every cluster off the trunk is subclonal (a branch);
//   https://doi.org/10.1038/srep44991
// Source: Popic V et al. (2015), Genome Biology 16:91 (LICHeE), the tree whose trunk and branches these are;
//   https://doi.org/10.1186/s13059-015-0647-8
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IdentifyBranchMutationsTests
{
    private const int RootId = 0;

    #region identify_branch_mutations

    // S130 - schema: the phylogeny is required, every cluster must carry one CCF per sample in [0, 1], the
    // sample count must match, and every edge must name clusters of the tree.
    [Test]
    public void IdentifyBranchMutations_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IdentifyBranchMutations(BranchingTree()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IdentifyBranchMutations(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.IdentifyBranchMutations(
                new ClonalPhylogenyItem(RootId, [new CcfClusterItem(1, [1.5, 1.0])],
                    [new ClonalEdgeItem(RootId, 1)], 2)),
                "a cancer cell fraction above 1 is invalid");
            Assert.Throws<ArgumentException>(() => OncologyTools.IdentifyBranchMutations(
                new ClonalPhylogenyItem(RootId, [new CcfClusterItem(1, [1.0, 1.0])],
                    [new ClonalEdgeItem(RootId, 1)], 3)),
                "the declared sample count must match the clusters");
            Assert.Throws<ArgumentException>(() => OncologyTools.IdentifyBranchMutations(
                new ClonalPhylogenyItem(RootId, [new CcfClusterItem(1, [1.0, 1.0])],
                    [new ClonalEdgeItem(RootId, 9)], 2)),
                "an edge may only name clusters of the tree");
        });
    }

    // D130 - ONCO-PHYLO-001 M5 (Werner et al. 2017; Popic et al. 2015): in the branching tree
    // root -> 1 (CCF 1.0 in both samples) -> {2 (0.6, 0.0), 3 (0.0, 0.7)} the trunk is cluster 1 and the
    // branches are the two subclones 2 and 3, reported in input order.
    [Test]
    public void IdentifyBranchMutations_Binding_InvokesSuccessfully()
    {
        Assert.That(OncologyTools.IdentifyBranchMutations(BranchingTree()).ClusterIds,
            Is.EqualTo(new[] { 2, 3 }),
            "ONCO-PHYLO-001 M5: the two subclones off the clonal ancestor are the branches " +
            "(Werner et al. 2017; Popic et al. 2015)");
    }

    // D130 / ONCO-PHYLO-001 (B24 F19): the rule is the cancer cell fraction, not the tree shape - in the
    // single-child chain root -> 1 (1.0) -> 2 (0.5) -> 3 (0.25) only cluster 1 is clonal, so 2 and 3 are
    // branches even though neither has a sibling.
    [Test]
    public void IdentifyBranchMutations_Binding_SubclonalChainHasOnlyOneTrunkCluster()
    {
        var chain = new ClonalPhylogenyItem(
            RootId,
            [new CcfClusterItem(1, [1.0, 1.0]), new CcfClusterItem(2, [0.5, 0.5]), new CcfClusterItem(3, [0.25, 0.25])],
            [new ClonalEdgeItem(RootId, 1), new ClonalEdgeItem(1, 2), new ClonalEdgeItem(2, 3)],
            2);

        Assert.That(OncologyTools.IdentifyBranchMutations(chain).ClusterIds, Is.EqualTo(new[] { 2, 3 }),
            "ONCO-PHYLO-001 (B24 F19): cells carrying only cluster 1 lack cluster 2, so 2 and 3 are " +
            "subclonal (Werner et al. 2017)");
    }

    // ONCO-PHYLO-001 M4 / M5 dataset: root -> 1 -> {2, 3} over two samples.
    private static ClonalPhylogenyItem BranchingTree() =>
        new(
            RootId,
            [new CcfClusterItem(1, [1.0, 1.0]), new CcfClusterItem(2, [0.6, 0.0]), new CcfClusterItem(3, [0.0, 0.7])],
            [new ClonalEdgeItem(RootId, 1), new ClonalEdgeItem(1, 2), new ClonalEdgeItem(1, 3)],
            2);

    #endregion
}
