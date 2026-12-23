using NUnit.Framework;
using Seqeron.Mcp.Phylogenetics.Tools;

namespace Seqeron.Mcp.Phylogenetics.Tests;

/// <summary>
/// unrooted_robinson_foulds_distance (bipartitions, RF / (2n - 6)) and transfer_bootstrap_support
/// (Lemoine et al. 2018). Expected values are split counts worked by hand from the definitions.
/// </summary>
[TestFixture]
public class UnrootedRobinsonFouldsAndTransferTests
{
    private const string Reference = "((A,B),(C,D),(E,F));";

    [Test]
    public void Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => PhylogeneticsTools.UnrootedRobinsonFouldsDistance("(A,B);", "(A,B);"));
        Assert.Throws<ArgumentException>(() => PhylogeneticsTools.UnrootedRobinsonFouldsDistance("(A,B,C);", "(A,B,D);"));
        Assert.Throws<ArgumentException>(() => PhylogeneticsTools.TransferBootstrapSupport(Reference, []));
        Assert.Catch<ArgumentException>(() => PhylogeneticsTools.TransferBootstrapSupport(Reference, null!));
        Assert.Throws<ArgumentException>(() => PhylogeneticsTools.TransferBootstrapSupport(Reference, ["(A,B,C);"]));
    }

    [Test]
    public void UnrootedRobinsonFoulds_Binding()
    {
        var disjoint = PhylogeneticsTools.UnrootedRobinsonFouldsDistance("((A,B),(C,D),E);", "((A,C),(B,D),E);");
        var rerooted = PhylogeneticsTools.UnrootedRobinsonFouldsDistance("((A,B),(C,(D,E)));", "(A,B,(C,(D,E)));");
        var three = PhylogeneticsTools.UnrootedRobinsonFouldsDistance("(A,B,C);", "((A,B),C);");

        Assert.Multiple(() =>
        {
            Assert.That((disjoint.Distance, disjoint.NormalizedDistance), Is.EqualTo((4, 1.0)));
            Assert.That((rerooted.Distance, rerooted.NormalizedDistance), Is.EqualTo((0, 0.0)));
            Assert.That((three.Distance, three.NormalizedDistance), Is.EqualTo((0, 0.0)));
        });
    }

    [Test]
    public void TransferBootstrapSupport_Binding()
    {
        var items = PhylogeneticsTools.TransferBootstrapSupport(
            Reference, [Reference, "((A,C),(B,D),(E,F));"]).Items;

        // AB and CD: one taxon move in the second replicate (phi = 1 = p - 1); EF occurs in both.
        Assert.That(items.Select(i => i.Support).OrderBy(s => s), Is.EqualTo(new[] { 0.5, 0.5, 1.0 }));
    }
}
