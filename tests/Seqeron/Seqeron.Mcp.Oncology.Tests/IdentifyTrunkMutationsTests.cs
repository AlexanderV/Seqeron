// MCP-ONCO-001 - MCP tool `identify_trunk_mutations` (delegates to OncologyAnalyzer.IdentifyTrunkMutations(ClonalPhylogeny); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S132 / D132 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PHYLO-001 - docs/Evidence/ONCO-PHYLO-001-Evidence.md, tests/TestSpecs/ONCO-PHYLO-001.md
// Source: Popic et al. (2015), LICHeE, Genome Biology 16:91 - the ancestry (Eq. 2) and sum (Eq. 5) constraints on CCF clusters; https://doi.org/10.1186/s13059-015-0647-8
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IdentifyTrunkMutationsTests
{
    #region identify_trunk_mutations

    // S132 - schema: the phylogeny is fed back as JSON (INV-10) and must be a well-formed tree.
    [Test]
    public void IdentifyTrunkMutations_Schema_ValidatesCorrectly()
    {
        var phylogeny = OncologyTools.ReconstructPhylogeny(BranchingClusters());

        Assert.DoesNotThrow(() => OncologyTools.IdentifyTrunkMutations(phylogeny));
        Assert.Throws<ArgumentNullException>(() => OncologyTools.IdentifyTrunkMutations(null!));
    }

    // D132 - ONCO-PHYLO-001 M4 over the M2 tree (two samples, A = [1,1] trunk, B = [0.6,0], C = [0,0.7]):
    // the trunk is {A}, i.e. cluster id 1, and B and C are siblings on branches (M5).
    [Test]
    public void IdentifyTrunkMutations_Binding_InvokesSuccessfully()
    {
        var phylogeny = OncologyTools.ReconstructPhylogeny(BranchingClusters());

        Assert.That(OncologyTools.IdentifyTrunkMutations(phylogeny).ClusterIds, Is.EqualTo(new[] { 1 }),
            "ONCO-PHYLO-001 M4: the single-child chain from the normal node is the trunk {A} (Popic 2015)");
    }

    // ONCO-PHYLO-001 M2 dataset: A is present in both samples, B and C are private to one sample each.
    private static CcfClusterItem[] BranchingClusters() =>
    [
        new(1, [1.0, 1.0]), new(2, [0.6, 0.0]), new(3, [0.0, 0.7]),
    ];

    #endregion
}
