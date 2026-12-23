using NUnit.Framework;
using Seqeron.Mcp.Phylogenetics.Tools;

namespace Seqeron.Mcp.Phylogenetics.Tests;

/// <summary>
/// consensus_tree (ape 5.7.1 <c>consensus</c>, PHYLIP CONSENSE), node_depths (Biopython <c>Tree.depths()</c>) and
/// transfer_bootstrap_statistics (<c>booster -a tbe -S -d 0.5</c>). Expected values are the programs' output on exactly these trees.
/// </summary>
[TestFixture]
public class ConsensusDepthsAndTransferStatisticsTests
{
    private static readonly string[] SetB =
    {
        "(((A,B),C),(D,(E,F)));", "(((A,B),C),(D,(E,F)));", "(((A,B),D),(C,(E,F)));", "((A,C),B,(D,(E,F)));", "((A,E),(B,C),(D,F));"
    };

    [Test]
    public void Schema_ValidatesCorrectly()
    {
        Assert.Catch<ArgumentException>(() => PhylogeneticsTools.ConsensusTree(null!));
        Assert.Throws<ArgumentException>(() => PhylogeneticsTools.ConsensusTree([]));
        Assert.Throws<ArgumentException>(() => PhylogeneticsTools.ConsensusTree(SetB, method: "median"));
        Assert.Throws<ArgumentOutOfRangeException>(() => PhylogeneticsTools.ConsensusTree(SetB, p: 0.3));
        Assert.Throws<ArgumentException>(() => PhylogeneticsTools.ConsensusTree(["((A,B),C);", "((A,B),D);"]));
        Assert.Throws<ArgumentException>(() => PhylogeneticsTools.TransferBootstrapStatistics("(A,(B,C));", []));
        Assert.Throws<ArgumentOutOfRangeException>(() => PhylogeneticsTools.TransferBootstrapStatistics("(A,(B,C));", ["(A,(B,C));"], 0));
    }

    [Test]
    public void ConsensusTree_Binding()
    {
        var majority = PhylogeneticsTools.ConsensusTree(SetB, rooted: true);
        var strict = PhylogeneticsTools.ConsensusTree(SetB, method: "Strict", rooted: true);
        var extended = PhylogeneticsTools.ConsensusTree(SetB, method: "ExtendedMajorityRule", rooted: true);
        var p07 = PhylogeneticsTools.ConsensusTree(SetB, p: 0.7, rooted: true);

        Assert.Multiple(() =>
        {
            Assert.That(majority.Newick, Is.EqualTo("((A,B)0.6,C,(D,(E,F)0.8)0.6);"));
            Assert.That(majority.Clades.ToDictionary(c => c.Clade, c => c.Support),
                Is.EqualTo(new Dictionary<string, double> { ["E|F"] = 0.8, ["A|B"] = 0.6, ["D|E|F"] = 0.6 }));
            Assert.That(strict.Newick, Is.EqualTo("(A,B,C,D,E,F);"));
            Assert.That(extended.Newick, Is.EqualTo("(((A,B)0.6,C)0.4,(D,(E,F)0.8)0.6);"));
            Assert.That(p07.Newick, Is.EqualTo("(A,B,C,D,(E,F)0.8);"));
            Assert.That(PhylogeneticsTools.ConsensusTree(SetB).Newick, Is.EqualTo("(A,B,(C,(D,(E,F)0.8)0.6)0.6);")); // unrooted: rooted at A
        });
    }

    [Test]
    public void NodeDepths_Binding()
    {
        const string tree = "((A:1,B:2.5)X:0.5,(C:3,(D:1.25,E:0.75)Y:2)Z:1.5):0.25;";
        var lengths = PhylogeneticsTools.NodeDepths(tree);
        var units = PhylogeneticsTools.NodeDepths(tree, unitBranchLengths: true);

        Assert.Multiple(() =>
        {
            Assert.That(lengths.Nodes.Select(n => n.Depth), Is.EqualTo(new double?[] { 0.25, 0.75, 1.75, 3.25, 1.75, 4.75, 3.75, 5.0, 4.5 }));
            Assert.That(units.Nodes.Select(n => n.Depth), Is.EqualTo(new double?[] { 0.25, 1.25, 2.25, 2.25, 1.25, 2.25, 2.25, 3.25, 3.25 }));
            Assert.That(lengths.Nodes.Select(n => n.Name), Is.EqualTo(new[] { "", "X", "A", "B", "Z", "C", "Y", "D", "E" }));
            Assert.That(lengths.Nodes.Select(n => n.Parent), Is.EqualTo(new[] { -1, 0, 1, 1, 0, 4, 4, 6, 6 }));
            Assert.That(lengths.Nodes.Where(n => n.IsLeaf).Select(n => n.Name), Is.EqualTo(new[] { "A", "B", "C", "D", "E" }));
        });
        Assert.Throws<FormatException>(() => PhylogeneticsTools.NodeDepths("((A,B"));
    }

    [Test]
    public void TransferBootstrapStatistics_Binding()
    {
        var result = PhylogeneticsTools.TransferBootstrapStatistics(
            "(t3,(t0,t4),(((t6,t7),t2),(t1,(t5,t8))));",
            [
                "(t8,(t0,t7),(((t3,t4),t2),(t6,(t5,t1))));",
                "(t5,(t0,t3),(((t7,t6),t2),(t8,(t4,t1))));",
                "(t0,(t6,t4),(((t2,t7),t5),(t1,(t3,t8))));"
            ],
            distanceCutoff: 0.5);

        var index = result.Taxa.ToDictionary(t => t.Taxon, t => t.TransferIndex!.Value);
        Assert.Multiple(() =>
        {
            Assert.That(result.Branches.Select(b => (b.Depth, Math.Round(b.AverageTransferDistance, 6))).OrderBy(b => b),
                Is.EqualTo(new[] { (2, 0.666667), (2, 1.0), (2, 1.0), (3, 1.0), (3, 1.333333), (3, 1.666667) }));
            Assert.That(index["t6"], Is.EqualTo(100.0 / 3).Within(1e-6));
            Assert.That(index["t0"], Is.EqualTo(100.0 / 6).Within(1e-6));
            Assert.That(index["t3"], Is.EqualTo(0).Within(1e-12));
        });

        // Default cutoff 0.3 needs p >= 5: no such branch here, so the index is undefined (null in JSON).
        var undefined = PhylogeneticsTools.TransferBootstrapStatistics("(t3,(t0,t4),(((t6,t7),t2),(t1,(t5,t8))));", ["(t3,(t0,t4),(((t6,t7),t2),(t1,(t5,t8))));"]);
        Assert.That(undefined.Taxa.Select(t => t.TransferIndex), Has.All.Null);
    }
}
